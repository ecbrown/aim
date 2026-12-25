/*
 * aim_dd.c -- double-double arithmetic, Boys function, Hermite recursions and sliced GEMM (implements aim_dd.h)
 *
 * ISO C17, `fma` the only extension of precision. Every file-scope name starts with aim_dd_ (AIM_DD_ for macros, which
 * are undefined again at the end of the file) because the hosted build concatenates all sources into one translation
 * unit. No allocation except in the *_create functions; no mutable static state.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_dd.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

/* The error-free transformations need every binary64 operation rounded to binary64 (no x87 extended registers). */
#if defined(FLT_EVAL_METHOD) && FLT_EVAL_METHOD != 0 && FLT_EVAL_METHOD != -1
#  error "aim_dd.c needs FLT_EVAL_METHOD == 0 (binary64 operations evaluated in binary64)"
#endif

/* ============================================================================================================== */
/* basic arithmetic                                                                                                */
/* ============================================================================================================== */

/* Fast2Sum (Dekker): exact for |a| >= |b| or a == 0; s + e = a + b. */
static inline void aim_dd_quick_two_sum(double a, double b, double *s, double *e)
{
    const double sum = a + b;
    *e = b - (sum - a);
    *s = sum;
}

AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_from_double(double a)
{
    aim_dd r;
    r.hi = a;
    r.lo = 0.0;
    return r;
}

AIM_INTERNAL AIM_MAYBE_UNUSED double aim_dd_to_double(aim_dd a) { return a.hi + a.lo; }

AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_neg(aim_dd a)
{
    aim_dd r;
    r.hi = -a.hi;
    r.lo = -a.lo;
    return r;
}

/* The double-word algorithms below follow Joldes, Muller, Popescu, "Tight and rigorous error bounds for basic building
 * blocks of double-word arithmetic", ACM TOMS 44 (2017). u = 2^-53, u^2 = 1.23e-32; the worst relative errors measured
 * against MPFR (4e5 random operand pairs spanning 60 binary orders) are quoted with each. The contract of aim_dd.h is
 * 4e-31 = 32 u^2.
 *
 * x + y, the accurate addition (a two_sum of the hi parts and of the lo parts, two renormalisations): correct also
 * under cancellation; measured worst 1.8 u^2. */
AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_add(aim_dd a, aim_dd b)
{
    double sh, sl, th, tl, vh, vl, zh, zl;
    aim_dd_two_sum(a.hi, b.hi, &sh, &sl);
    aim_dd_two_sum(a.lo, b.lo, &th, &tl);
    aim_dd_quick_two_sum(sh, sl + th, &vh, &vl);
    aim_dd_quick_two_sum(vh, tl + vl, &zh, &zl);
    aim_dd r;
    r.hi = zh;
    r.lo = zl;
    return r;
}

AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_sub(aim_dd a, aim_dd b) { return aim_dd_add(a, aim_dd_neg(b)); }

/* x * y: the exact product of the hi parts by fma and the cross terms by fma; measured worst 2.1 u^2. */
AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_mul(aim_dd a, aim_dd b)
{
    double ch, cl1, zh, zl;
    aim_dd_two_prod(a.hi, b.hi, &ch, &cl1);
    const double tl0 = a.lo * b.lo;
    const double tl1 = fma(a.hi, b.lo, tl0);
    const double cl2 = fma(a.lo, b.hi, tl1);
    aim_dd_quick_two_sum(ch, cl1 + cl2, &zh, &zl);
    aim_dd r;
    r.hi = zh;
    r.lo = zl;
    return r;
}

/* a * b, b a double; measured worst 1.0 u^2. */
AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_mul_d(aim_dd a, double b)
{
    double ch, cl1, zh, zl;
    aim_dd_two_prod(a.hi, b, &ch, &cl1);
    aim_dd_quick_two_sum(ch, fma(a.lo, b, cl1), &zh, &zl);
    aim_dd r;
    r.hi = zh;
    r.lo = zl;
    return r;
}

/* a + b, b a double; measured worst 1.0 u^2. */
AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_add_d(aim_dd a, double b)
{
    double sh, sl, zh, zl;
    aim_dd_two_sum(a.hi, b, &sh, &sl);
    aim_dd_quick_two_sum(sh, a.lo + sl, &zh, &zl);
    aim_dd r;
    r.hi = zh;
    r.lo = zl;
    return r;
}

/* a / b, b a double: the quotient q1 of the leading parts, the remainder a - q1 b formed with the exact product, and
 * its quotient q2. */
static aim_dd aim_dd_div_d(aim_dd a, double b)
{
    const double q1 = a.hi / b;
    double p, e, zh, zl;
    aim_dd_two_prod(q1, b, &p, &e);
    const double r = ((a.hi - p) - e) + a.lo; /* a.hi - p is exact: p is within a few ulp of a.hi */
    aim_dd_quick_two_sum(q1, r / b, &zh, &zl);
    aim_dd q;
    q.hi = zh;
    q.lo = zl;
    return q;
}

/* a / b: quotient th of the leading parts, remainder a - th b with the double-word product th b and exact
 * differences, correction tl = remainder / b.hi; measured worst 3.1 u^2. */
AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_div(aim_dd a, aim_dd b)
{
    const double th = a.hi / b.hi;
    aim_dd tb = aim_dd_mul_d(b, th);
    double ph, pl;
    aim_dd_two_sum(a.hi, -tb.hi, &ph, &pl);
    const double delta = ((pl - tb.lo) + a.lo) + ph;
    double zh, zl;
    aim_dd_quick_two_sum(th, delta / b.hi, &zh, &zl);
    aim_dd q;
    q.hi = zh;
    q.lo = zl;
    return q;
}

/* sqrt(a) for a >= 0: s = sqrt(a.hi) in binary64, the residual a - s^2 from the exact square, one Newton correction
 * r / (2 s); measured worst 2.6 u^2. sqrt(0) = {0, 0}; a negative or NaN argument returns NaN. */
AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_sqrt(aim_dd a)
{
    aim_dd q;
    if (!(a.hi > 0.0)) {
        if (a.hi == 0.0) {
            q.hi = 0.0;
            q.lo = 0.0;
        } else {
            q.hi = NAN;
            q.lo = NAN;
        }
        return q;
    }
    const double s = sqrt(a.hi);
    double p, e, zh, zl;
    aim_dd_two_prod(s, s, &p, &e);
    const double r = ((a.hi - p) - e) + a.lo;
    aim_dd_quick_two_sum(s, r / (2.0 * s), &zh, &zl);
    q.hi = zh;
    q.lo = zl;
    return q;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_dd_cmp(aim_dd a, aim_dd b)
{
    const aim_dd d = aim_dd_sub(a, b);
    return (int32_t)(d.hi > 0.0) - (int32_t)(d.hi < 0.0);
}

AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_pi(void)
{
    aim_dd r;
    r.hi = 0x1.921fb54442d18p+1;
    r.lo = 0x1.1a62633145c07p-53;
    return r;
}

/* ============================================================================================================== */
/* exp                                                                                                             */
/* ============================================================================================================== */

/* 1/j! for j = 2 .. 11 as (hi, lo): the Taylor coefficients of exp(s) - 1 (from an MPFR program at 800 bits). */
static const aim_dd aim_dd_inv_fact[10] = {
    {0x1p-1, 0x0p+0},
    {0x1.5555555555555p-3, 0x1.5555555555555p-57},
    {0x1.5555555555555p-5, 0x1.5555555555555p-59},
    {0x1.1111111111111p-7, 0x1.1111111111111p-63},
    {0x1.6c16c16c16c17p-10, -0x1.f49f49f49f49fp-65},
    {0x1.a01a01a01a01ap-13, 0x1.a01a01a01a01ap-73},
    {0x1.a01a01a01a01ap-16, 0x1.a01a01a01a01ap-76},
    {0x1.71de3a556c734p-19, -0x1.c154f8ddc6cp-73},
    {0x1.27e4fb7789f5cp-22, 0x1.cbbc05b4fa99ap-76},
    {0x1.ae64567f544e4p-26, -0x1.c062e06d1f209p-80},
};

/* exp(x) = 2^k exp(r), r = x - k ln 2 with ln 2 = c1 + c2 + c3 (c1 has 40 bits, so that k c1 is exact for |k| < 2^12;
 * the three pieces carry ln 2 to 150 bits, the reduction error is far below 2^-106). Then r / 256 goes through the
 * Taylor series of expm1 (|r / 256| <= 1.36e-3; the terms through s^11/11! leave a relative truncation error of 6e-41)
 * and eight doublings s <- s (s + 2), which keep the relative accuracy of expm1 (an error of s is not amplified), and
 * exp = 1 + s. Measured worst relative error 2.2 u^2 (2.7e-32) for results in the normal range (contract 1e-29). For
 * x < -745.2 the result is {0, 0}; the part below 2^-1022 is subnormal and only hi is meaningful (the lo part underflows
 * gradually from about 1e-275 on, i.e. x < -633). */
AIM_INTERNAL AIM_MAYBE_UNUSED aim_dd aim_dd_exp(aim_dd x)
{
    aim_dd res;
    if (!(x.hi == x.hi) || !(x.lo == x.lo)) {
        res.hi = NAN;
        res.lo = NAN;
        return res;
    }
    if (x.hi < -745.2) {
        res.hi = 0.0;
        res.lo = 0.0;
        return res;
    }
    if (x.hi > 709.9) {
        res.hi = HUGE_VAL;
        res.lo = 0.0;
        return res;
    }
    const double kd = floor(x.hi * 0x1.71547652b82fep+0 + 0.5);
    aim_dd red = aim_dd_add_d(x, -(kd * 0x1.62e42fefa2p-1));
    double p2, e2;
    aim_dd_two_prod(kd, 0x1.9ef35793c7673p-41, &p2, &e2);
    aim_dd t;
    t.hi = -p2;
    t.lo = -e2;
    red = aim_dd_add(red, t);
    red = aim_dd_add_d(red, -(kd * 0x1.f97b57a079a19p-103));
    aim_dd s;
    s.hi = red.hi * 0x1p-8;
    s.lo = red.lo * 0x1p-8;
    /* expm1(s) = s (1 + s (1/2 + s (1/6 + ...))) by Horner */
    aim_dd q = aim_dd_inv_fact[9];
    for (int j = 8; j >= 0; --j) q = aim_dd_add(aim_dd_mul(q, s), aim_dd_inv_fact[j]);
    q = aim_dd_add_d(aim_dd_mul(q, s), 1.0);
    s = aim_dd_mul(q, s);
    for (int j = 0; j < 8; ++j) s = aim_dd_mul(s, aim_dd_add_d(s, 2.0));
    s = aim_dd_add_d(s, 1.0);
    const int k = (int)kd;
    /* scalbn, not ldexp: the ldexp of NetBSD 10 returns 0 for a value that rounds up to the smallest subnormal */
    res.hi = scalbn(s.hi, k);
    res.lo = scalbn(s.lo, k);
    return res;
}

/* ============================================================================================================== */
/* the Boys function                                                                                               */
/* ============================================================================================================== */

/* Smallest integer T_a[n] with Gamma(n + 1/2, T) / Gamma(n + 1/2) <= 1e-33 for T >= T_a[n] (from an MPFR program,
 * mpfr_gamma_inc): above it the closed asymptotic form of F_n, which drops exactly that tail, is exact to 1e-33
 * relative; below it (T_a[n_max] for a call to n_max, the largest of its orders) the series is used. */
static const double aim_dd_boys_switch[AIM_DD_BOYS_NMAX + 1] = {
    74.0,  79.0,  83.0,  86.0,  90.0,  93.0,  96.0,  99.0,  102.0, 104.0, 107.0, 110.0, 112.0, 115.0, 117.0,
    119.0, 122.0, 124.0, 126.0, 129.0, 131.0, 133.0, 135.0, 137.0, 139.0, 142.0, 144.0, 146.0, 148.0, 150.0,
    152.0, 154.0, 156.0, 158.0, 160.0, 162.0, 164.0, 166.0, 168.0, 169.0, 171.0};

/* F_n(T) = int_0^1 t^(2n) exp(-T t^2) dt for n = 0 .. n_max.
 * Series (T < T_a[n_max]): F_n = exp(-T) sum_k (2T)^k / ((2n + 1)(2n + 3) ... (2n + 2k + 1)), all terms positive (no
 * cancellation), summed for the top order n_max until the terms are past their maximum and below 1e-35 of the sum,
 * then F_{n-1} = (2T F_n + exp(-T)) / (2n - 1) downwards, which does not amplify errors. Worst case about 320 terms
 * (n_max = 40, T = 171); measured worst relative error 3e-31 (n = 37, T = 1072), contract 1e-28.
 * Asymptotic form (T >= T_a[n_max]): F_0 = sqrt(pi / T) / 2, F_n = (2n - 1) F_{n-1} / (2T), error 1e-33 plus 40 u^2.
 * For T = 0 the series gives exactly 1/(2n + 1) (rounded to DD). Entries below 1e-308 (n = 40 for T above 3.6e8)
 * underflow. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_dd_boys(int32_t n_max, aim_dd T, aim_dd *F)
{
    if (n_max < 0 || n_max > AIM_DD_BOYS_NMAX || !F) return AIM_ERR_ARG;
    if (!isfinite(T.hi) || !isfinite(T.lo) || T.hi < 0.0) return AIM_ERR_RANGE;
    aim_dd two_T;
    two_T.hi = 2.0 * T.hi;
    two_T.lo = 2.0 * T.lo;
    if (T.hi >= aim_dd_boys_switch[n_max]) {
        const aim_dd root = aim_dd_sqrt(aim_dd_div(aim_dd_pi(), T)); /* sqrt(pi / T) */
        F[0].hi = 0.5 * root.hi;
        F[0].lo = 0.5 * root.lo;
        if (n_max >= 1) {
            const aim_dd inv_2T = aim_dd_div(aim_dd_from_double(1.0), two_T);
            for (int32_t n = 1; n <= n_max; ++n) F[n] = aim_dd_mul(aim_dd_mul_d(F[n - 1], (double)(2 * n - 1)), inv_2T);
        }
        return AIM_OK;
    }
    aim_dd term = aim_dd_div_d(aim_dd_from_double(1.0), (double)(2 * n_max + 1));
    aim_dd sum = term;
    for (int32_t k = 1; k < 4000; ++k) {
        const double m = (double)(2 * n_max + 2 * k + 1);
        term = aim_dd_div_d(aim_dd_mul(term, two_T), m);
        sum = aim_dd_add(sum, term);
        if (term.hi <= 1e-35 * sum.hi && m > two_T.hi) break;
    }
    aim_dd neg_T;
    neg_T.hi = -T.hi;
    neg_T.lo = -T.lo;
    const aim_dd em = aim_dd_exp(neg_T);
    F[n_max] = aim_dd_mul(em, sum);
    for (int32_t n = n_max; n >= 1; --n)
        F[n - 1] = aim_dd_div_d(aim_dd_add(aim_dd_mul(two_T, F[n]), em), (double)(2 * n - 1));
    return AIM_OK;
}

/* ============================================================================================================== */
/* Hermite R tensors                                                                                               */
/* ============================================================================================================== */

/* The scratch of the recursion below is three layers of the largest shell block, (L - s + 1)(s + 1)(s + 2)/2 entries for
 * the shell s: 180 entries at L = 11, 225 at 12, 3900 at the maximum L = 35. Orders up to 12 (the engine uses 10) fit in
 * 3 x 256 entries = 12 KB of stack; larger ones use 3 x 3900 entries = 187 KB on the heap, allocated for those orders only. */
#define AIM_DD_LAYER_SMALL 256
#define AIM_DD_LAYER_MAX 3900

static int32_t aim_dd_layer_need(int32_t L)
{
    int32_t need = L + 1;
    for (int32_t s = 1; s <= L; ++s) {
        const int32_t c = (L - s + 1) * ((s + 1) * (s + 2) / 2);
        need = (c > need) ? c : need;
    }
    return need;
}

/* R^0_{tuv}, t + u + v <= L, from R^n_{000} = seed[n], n = 0 .. L, and R^n_{t+1,u,v} = t R^{n+1}_{t-1,u,v} +
 * X R^{n+1}_{t,u,v} (the same for u and v), in the tetrahedral layout of aim_tuv_idx. The recursion runs shell by
 * shell (total order s): shell s for n = 0 .. L - s needs the shells s - 1 and s - 2 at n + 1, so three shells live
 * at a time, in scratch[0 .. 3 cap) (no allocation). Entry (n, c) of a shell sits at n * (s + 1)(s + 2)/2 + c,
 * c = rem (rem + 1)/2 + v with rem = u + v, which is aim_tuv_idx minus the offset of the shell. */
static int32_t aim_dd_hermite_R_run(
    int32_t L, const aim_dd X[3], const aim_dd *seed, aim_dd *R0, aim_dd *scratch, int32_t cap)
{
    aim_dd *layer[3];
    layer[0] = scratch;
    layer[1] = scratch + cap;
    layer[2] = scratch + 2 * (size_t)cap;
    for (int32_t n = 0; n <= L; ++n) layer[0][n] = seed[n];
    R0[0] = seed[0];
    for (int32_t s = 1; s <= L; ++s) {
        const int32_t ntri = (s + 1) * (s + 2) / 2, ntri1 = s * (s + 1) / 2, ntri2 = (s - 1) * s / 2;
        if ((int64_t)(L - s + 1) * ntri > cap) return AIM_ERR_ARG;
        aim_dd *cur = layer[s % 3];
        const aim_dd *p1 = layer[(s - 1) % 3];
        const aim_dd *p2 = layer[(s + 1) % 3]; /* (s - 2) mod 3 */
        aim_dd *out = R0 + (s * (s + 1) * (s + 2)) / 6;
        for (int32_t rem = 0; rem <= s; ++rem) {
            const int32_t t = s - rem;
            for (int32_t v = 0; v <= rem; ++v) {
                const int32_t u = rem - v;
                const int32_t c = rem * (rem + 1) / 2 + v;
                int32_t axis, cnt, c1, c2;
                if (t > 0) {
                    axis = 0;
                    cnt = t - 1;
                    c1 = c;
                    c2 = c;
                } else if (u > 0) {
                    axis = 1;
                    cnt = u - 1;
                    c1 = (rem - 1) * rem / 2 + v;
                    c2 = (rem >= 2) ? (rem - 2) * (rem - 1) / 2 + v : 0;
                } else {
                    axis = 2;
                    cnt = v - 1;
                    c1 = (rem - 1) * rem / 2 + (v - 1);
                    c2 = (rem >= 2) ? (rem - 2) * (rem - 1) / 2 + (v - 2) : 0;
                }
                const aim_dd Xa = X[axis];
                for (int32_t n = 0; n <= L - s; ++n) {
                    aim_dd val = aim_dd_mul(Xa, p1[(n + 1) * ntri1 + c1]);
                    if (cnt > 0) val = aim_dd_add(val, aim_dd_mul_d(p2[(n + 1) * ntri2 + c2], (double)cnt));
                    cur[n * ntri + c] = val;
                }
                out[c] = cur[c];
            }
        }
    }
    return AIM_OK;
}

static int32_t aim_dd_hermite_R_small(int32_t L, const aim_dd X[3], const aim_dd *seed, aim_dd *R0)
{
    aim_dd scratch[3 * AIM_DD_LAYER_SMALL];
    return aim_dd_hermite_R_run(L, X, seed, R0, scratch, AIM_DD_LAYER_SMALL);
}

/* orders above the small frame: the 187 KB of layers live on the heap, not on the stack of a worker thread (secondary threads have as little
 * as 512 KB of stack on some systems); one allocation costs 0.1 us against the 25 us of the recursion */
static int32_t aim_dd_hermite_R_large(int32_t L, const aim_dd X[3], const aim_dd *seed, aim_dd *R0)
{
    aim_dd *scratch = (aim_dd *)malloc(3u * (size_t)AIM_DD_LAYER_MAX * sizeof(aim_dd));
    if (!scratch) return AIM_ERR_NOMEM;
    const int32_t rc = aim_dd_hermite_R_run(L, X, seed, R0, scratch, AIM_DD_LAYER_MAX);
    free(scratch);
    return rc;
}

static int32_t aim_dd_hermite_R(int32_t L, const aim_dd X[3], const aim_dd *seed, aim_dd *R0)
{
    const int32_t need = aim_dd_layer_need(L);
    if (need <= AIM_DD_LAYER_SMALL) return aim_dd_hermite_R_small(L, X, seed, R0);
    if (need <= AIM_DD_LAYER_MAX) return aim_dd_hermite_R_large(L, X, seed, R0);
    return AIM_ERR_ARG;
}

/* The Hermite R tensors of one Gaussian product (aim_dd.h). The seeds are formed in DD from the Boys function of aim_dd_boys;
 * the |r|-kernel seed s_0 has the sign of aim_4c_pair_primitive_radial_ext, + (pi / p^2) ((2T + 1) F_0 + exp(-T)) (the
 * comment of aim_dd.h has the opposite sign, which would make K(0) = int exp(-p r^2) |r| d3r = 2 pi / p^2 negative and
 * break s_1 = 2 p ds_0/dT; the test checks the identity R^k_{t+2,u,v} + R^k_{t,u+2,v} + R^k_{t,u,v+2} = 2 R^c_{tuv}).
 *
 * Accuracy: relative to the largest entry of the same total order, worst over a grid of p = 0.04 .. 1.2e8 and T = 0 .. 4000
 * (including X = 0) against MPFR: 1e-30 at order 6, 5e-29 at 10 (the engine uses l_c <= 9, l_k <= 10), 2e-28 at 12, 1e-27 at
 * 14, 5e-27 at 16, then 3e-26 at 18, 9e-26 at 20, 3e-24 at 24, 1e-22 at 28 and 1.3e-20 at the maximum 34 / 35. The three-term recursion amplifies
 * rounding by about 10 per two orders (the same relative amplification as in double precision, 2e3 at order 10); with
 * MPFR-exact seeds as input the DD recursion gives the same error, so it is the conditioning of the recursion and not the
 * seeds. The 1e-26 of aim_dd.h therefore holds for l_c <= 16 and l_k <= 17 only. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_dd_pair_radial(
    aim_dd p, const aim_dd P[3], const double xyz[3], int32_t l_c, int32_t l_k, aim_dd *rc, aim_dd *rk)
{
    if (!P || !xyz || !rc || l_c < 0 || (l_k >= 0 && !rk)) return AIM_ERR_ARG;
    if (l_c > AIM_MAX_LPAIR + 1 || l_k > AIM_MAX_LPAIR + 2) return AIM_ERR_ARG;
    const int32_t nmax = (l_k > l_c) ? l_k : l_c;
    if (nmax > AIM_DD_BOYS_NMAX) return AIM_ERR_ARG;
    if (!isfinite(p.hi) || !isfinite(p.lo) || !(p.hi > 0.0)) return AIM_ERR_RANGE;
    aim_dd X[3];
    for (int k = 0; k < 3; ++k) {
        if (!isfinite(P[k].hi) || !isfinite(P[k].lo) || !isfinite(xyz[k])) return AIM_ERR_RANGE;
        X[k] = aim_dd_add_d(P[k], -xyz[k]);
    }
    const aim_dd r2 = aim_dd_add(aim_dd_add(aim_dd_mul(X[0], X[0]), aim_dd_mul(X[1], X[1])), aim_dd_mul(X[2], X[2]));
    const aim_dd T = aim_dd_mul(p, r2);
    aim_dd F[AIM_DD_BOYS_NMAX + 1], seed[AIM_DD_BOYS_NMAX + 1];
    int32_t rc_status = aim_dd_boys(nmax, T, F);
    if (rc_status != AIM_OK) return rc_status;
    const aim_dd m2p = aim_dd_mul_d(p, -2.0);
    /* Coulomb seeds s_n = (2 pi / p) (-2 p)^n F_n */
    aim_dd coef = aim_dd_div(aim_dd_mul_d(aim_dd_pi(), 2.0), p);
    for (int32_t n = 0; n <= l_c; ++n) {
        seed[n] = aim_dd_mul(coef, F[n]);
        coef = aim_dd_mul(coef, m2p);
    }
    rc_status = aim_dd_hermite_R(l_c, X, seed, rc);
    if (rc_status != AIM_OK) return rc_status;
    const int32_t nc = (l_c + 1) * (l_c + 2) * (l_c + 3) / 6;
    for (int32_t i = 0; i < nc; ++i)
        if (!isfinite(rc[i].hi) || !isfinite(rc[i].lo)) return AIM_ERR_RANGE;
    if (l_k < 0) return AIM_OK;
    /* |r|-kernel seeds: s_0 = (pi / p^2) ((2 T + 1) F_0 + exp(-T)) (the sign of aim_4c_pair_primitive_radial_ext:
     * s_0 = K(X = 0) = int exp(-p r^2) |r| d3r = 2 pi / p^2 at T = 0, and s_1 = 2 p ds_0/dT), and for n >= 1
     * s_n = -(pi / p^2) (-2 p)^n (F_{n-1} - F_n) */
    aim_dd neg_T;
    neg_T.hi = -T.hi;
    neg_T.lo = -T.lo;
    const aim_dd em = aim_dd_exp(neg_T);
    coef = aim_dd_div(aim_dd_pi(), aim_dd_mul(p, p));
    aim_dd h = aim_dd_mul(aim_dd_add_d(aim_dd_mul_d(T, 2.0), 1.0), F[0]);
    h = aim_dd_add(h, em);
    seed[0] = aim_dd_mul(coef, h);
    for (int32_t n = 1; n <= l_k; ++n) {
        coef = aim_dd_mul(coef, m2p);
        seed[n] = aim_dd_neg(aim_dd_mul(coef, aim_dd_sub(F[n - 1], F[n])));
    }
    rc_status = aim_dd_hermite_R(l_k, X, seed, rk);
    if (rc_status != AIM_OK) return rc_status;
    const int32_t nk = (l_k + 1) * (l_k + 2) * (l_k + 3) / 6;
    for (int32_t i = 0; i < nk; ++i)
        if (!isfinite(rk[i].hi) || !isfinite(rk[i].lo)) return AIM_ERR_RANGE;
    return AIM_OK;
}

/* ============================================================================================================== */
/* McMurchie-Davidson 1D Hermite coefficients                                                                       */
/* ============================================================================================================== */

AIM_INTERNAL AIM_MAYBE_UNUSED void aim_dd_md_1d_gen(
    int32_t la, int32_t lb, aim_dd p, aim_dd PA, aim_dd PB, aim_dd kab, aim_dd *E)
{
    if (la < 0 || lb < 0 || la > AIM_MAX_PRIM_L + 4 || lb > AIM_MAX_PRIM_L + 4 || !E) return;
    const int32_t nj = lb + 1, nt = la + lb + 2;
    const size_t total = (size_t)(la + 1) * (size_t)nj * (size_t)nt;
    for (size_t i = 0; i < total; ++i) {
        E[i].hi = 0.0;
        E[i].lo = 0.0;
    }
    E[0] = kab;
    const aim_dd inv_2p = aim_dd_div(aim_dd_from_double(1.0), aim_dd_mul_d(p, 2.0));
    for (int32_t i = 0; i < la; ++i) {
        const aim_dd *s = E + (size_t)i * (size_t)nj * (size_t)nt;
        aim_dd *d = E + (size_t)(i + 1) * (size_t)nj * (size_t)nt;
        for (int32_t t = 0; t <= i + 1; ++t) {
            aim_dd val = aim_dd_add(aim_dd_mul(PA, s[t]), aim_dd_mul_d(s[t + 1], (double)(t + 1)));
            if (t > 0) val = aim_dd_add(val, aim_dd_mul(inv_2p, s[t - 1]));
            d[t] = val;
        }
    }
    for (int32_t i = 0; i <= la; ++i) {
        for (int32_t j = 0; j < lb; ++j) {
            const aim_dd *s = E + ((size_t)i * (size_t)nj + (size_t)j) * (size_t)nt;
            aim_dd *d = E + ((size_t)i * (size_t)nj + (size_t)(j + 1)) * (size_t)nt;
            for (int32_t t = 0; t <= i + j + 1; ++t) {
                aim_dd val = aim_dd_add(aim_dd_mul(PB, s[t]), aim_dd_mul_d(s[t + 1], (double)(t + 1)));
                if (t > 0) val = aim_dd_add(val, aim_dd_mul(inv_2p, s[t - 1]));
                d[t] = val;
            }
        }
    }
}

/* ============================================================================================================== */
/* sliced GEMM                                                                                                     */
/* ============================================================================================================== */

/*
 * The scheme (Ozaki, Ogita, Oishi, Rump, Numer. Algorithms 59 (2012) 95; here with integer slices and exact power-of-
 * two scales). A matrix X with a scale per line (a line is a row of op(A), or a column of op(B), i.e. the dimension
 * that is not summed over) is written
 *
 *     X_line,k = 2^e_line * ( a_1,k 2^-beta + a_2,k 2^-2beta + ... + a_S,k 2^-S beta ) + (truncation),
 *
 * with e_line from frexp of the largest |x| of the line (so |x / 2^e| < 1), and integers a_p,k (stored as doubles)
 * produced by round-to-nearest of the running residual scaled by 2^beta: |a_1| <= 2^beta, |a_p| <= 2^(beta-1) for
 * p >= 2, and the truncation is at most 2^(e - S beta - 1) per element. For a DD element the residual is carried as
 * a (hi, lo) pair renormalised by two_sum after each slice, so nothing is lost. The product of two slices through a
 * plain DGEMM is
 *     (a_p b_q)(i, j) = sum_k a_p,ik b_q,kj,   an integer,
 * and the claim is that it is computed EXACTLY. Proof: |a_p,ik b_q,kj| <= 2^(2 beta), so every partial sum of the k
 * terms in any order (also with fma) is an integer of absolute value <= k 2^(2 beta) <= 2^(ceil(log2 k) + 2 beta)
 * <= 2^51 by the choice of beta below, and every integer of absolute value <= 2^53 is a binary64 number: no
 * rounding occurs in any order of accumulation. The condition of aim_dd.h, 2 beta + 2 + ceil(log2 k) <= 53, is the
 * choice
 *     beta = floor((51 - ceil(log2 k)) / 2),
 * so the bound of the sum is 2^51, which leaves two bits (a factor of four) in reserve. We use the reserve to sum
 * all products of one anti-diagonal d = p + q - 2 into one buffer by DGEMM with beta = 1 (accumulation): with the
 * bounds above the product p, q is at most c_p c_q 2^51 with c_1 = 1 and c_p = 1/2 for p >= 2, so the sum over an
 * anti-diagonal stays below 2^53 as long as the weights sum to at most 4 (units of 1/4: at most 16); this is checked
 * at run time and a diagonal that would exceed it is flushed in several groups. The group is converted to DD as
 * G * 2^(-(d + 2) beta) (an exact scaling) and added from the smallest diagonal (largest d) to the largest, with an
 * exact two_sum and a renormalisation; the line scales 2^(e_i + e_j) are applied once at the end.
 *
 * Which diagonals are computed (aim_dd_gemm): d < d_drop with d_drop = max(ceil((106 + ceil(log2 k)) / beta), S_A, S_B), S_X
 * the number of nonempty slices of operand X, and, when both operands were created with data and max_slices = 0, at least
 * ceil((106 + ceil(log2 k) + X_A + X_B) / beta) with X = S beta - (bits of an element: 106 for DD data, 53 for double
 * data), the number of bits the window holds beyond one element; slice pairs of which one slice is zero are skipped.
 * A skipped diagonal is at most k 2^-(d beta) of 2^(e_i + e_j) per pair.
 *
 * Accuracy. With the operand windows S_A, S_B (slices actually filled) the result satisfies
 *   |C_ij - exact_ij| <= 2^(e_i - S_A beta - 1) sum_k |b_kj| + 2^(e_j - S_B beta - 1) sum_k |a_ik|
 *                        + (skipped diagonals) + 4 d_drop 2^-106 sum_k |a_ik| |b_kj|,
 * and the skipped diagonals are below 2^-100 2^(e_i + e_j) (explicit slice counts: the bound is relative to the scale of
 * the pair of lines), or below 2^-100 of every nonzero term of the sum (both operands sized by the kit: componentwise, at
 * most 1e-28 sum_k |a_ik| |b_kj|, provided the windows hold every element). max_slices = 0 sizes an operand from the
 * data it is created with: at least the 106 bits (DD) or 53 bits (double) of aim_dd.h, and as many slices (up to
 * AIM_DD_AUTO_SLICES) as hold every element of the matrix to its lowest set bit or to 100 bits (a double matrix:
 * exactly). An operand created without data (hi == NULL) has the default window only, and a larger max_slices must then
 * be given for matrices whose lines span more than S beta - 106 bits (14 bits, 4 decades, with the 6 slices of 20 bits).
 * The cost grows with the slices used: the number of DGEMMs is the number of slice pairs with d < d_drop (15 for 6 x 3
 * slices at beta = 20, 18 for 6 x 4, 20 for 6 x 5 with explicit counts; 23 for 6 x 4 when both are sized by the kit).
 */

#define AIM_DD_MAX_SLICES 64
#define AIM_DD_AUTO_SLICES 12
#define AIM_DD_MAGIC 0x1.8p52 /* 1.5 * 2^52: (t + MAGIC) - MAGIC is the nearest integer to t for |t| < 2^51 */

struct aim_dd_operand {
    int32_t rows, cols, inner, axis, beta, nslice, used, has_lo, nlines;
    int32_t sized; /* created with data and max_slices == 0: the kit sized the window from the data, and a product of two such operands is rigorous */
    int32_t prec;  /* bits per element of the current content: 106 with a lo part, 53 without */
    int32_t *expo;  /* nlines: e_line (x = y 2^e, |y| < 1); 0 for a zero line */
    int32_t *nz;    /* nslice: slice p holds a nonzero integer */
    double *line_v; /* nlines: scratch (largest |x| of the line, then the factor 2^-e) */
    double *rowbuf; /* 2 cols: the running residual (hi, lo) of one row while it is sliced */
    double *slice;  /* nslice * rows * cols integers */
};

struct aim_dd_gemm_ws {
    int64_t max_mn;
    double *G; /* one slice-product matrix (the diagonal sums) */
};

static int32_t aim_dd_ceil_log2(int64_t v)
{
    int32_t c = 0;
    while (c < 62 && ((int64_t)1 << c) < v) ++c;
    return c;
}

/* the exponent of the lowest set bit of x != 0: |x| = M 2^lsb with M odd */
static int32_t aim_dd_lsb(double x)
{
    int e = 0;
    const double m = frexp(fabs(x), &e); /* |x| = m 2^e, 0.5 <= m < 1: m 2^53 is an integer */
    uint64_t M = (uint64_t)ldexp(m, 53);
    int32_t tz = 0;
    while (!(M & 1u)) {
        M >>= 1;
        ++tz;
    }
    return (int32_t)e - 53 + tz;
}

/* pass 1 of (re)slicing: the largest |hi + lo| of every line, its binary exponent e (|x| < 2^e) in op->expo and the exact
 * factor 2^-e in op->line_v; AIM_ERR_RANGE (nothing changed) for a non-finite element */
static int32_t aim_dd_operand_scales(aim_dd_operand *op, const double *hi, const double *lo)
{
    const int32_t rows = op->rows, cols = op->cols, nl = op->nlines;
    double *mx = op->line_v;
    for (int32_t l = 0; l < nl; ++l) mx[l] = 0.0;
    double finite_sum = 0.0;
    for (int32_t i = 0; i < rows; ++i) {
        const double *hr = hi + (size_t)i * (size_t)cols;
        const double *lr = lo ? lo + (size_t)i * (size_t)cols : NULL;
        if (op->axis == 0) {
            double m = 0.0;
            for (int32_t j = 0; j < cols; ++j) {
                const double x = lr ? hr[j] + lr[j] : hr[j];
                finite_sum += x - x;
                const double ax = fabs(x);
                m = (ax > m) ? ax : m;
            }
            mx[i] = m;
        } else {
            for (int32_t j = 0; j < cols; ++j) {
                const double x = lr ? hr[j] + lr[j] : hr[j];
                finite_sum += x - x;
                const double ax = fabs(x);
                mx[j] = (ax > mx[j]) ? ax : mx[j];
            }
        }
    }
    if (!(finite_sum == 0.0)) return AIM_ERR_RANGE;
    for (int32_t l = 0; l < nl; ++l) {
        int e = 0;
        if (mx[l] > 0.0) {
            (void)frexp(mx[l], &e);
            if (e < -1000) e = -1000; /* lines below 2^-1000 are sliced against 2^-1000: only their top slices are empty */
        }
        op->expo[l] = (int32_t)e;
        mx[l] = ldexp(1.0, -e); /* the exact factor 2^-e (2^-1024 is a subnormal power of two) */
    }
    return AIM_OK;
}

/* the number of slices that hold every element of the matrix, to its lowest set bit or to 100 significant bits (relative
 * accuracy 2^-100 = 8e-31 per element, enough for the 1e-28 of the contract) whichever is fewer bits, against the window
 * 2^(e - S beta) of its line (scales must be current) */
static int32_t aim_dd_operand_needed(const aim_dd_operand *op, const double *hi, const double *lo)
{
    const int32_t rows = op->rows, cols = op->cols;
    int32_t need = 1;
    for (int32_t i = 0; i < rows; ++i) {
        for (int32_t j = 0; j < cols; ++j) {
            const size_t id = (size_t)i * (size_t)cols + (size_t)j;
            const double h = hi[id], l = lo ? lo[id] : 0.0;
            if (h == 0.0 && l == 0.0) continue;
            int32_t lsb = INT32_MAX;
            if (h != 0.0) lsb = aim_dd_lsb(h);
            if (l != 0.0) {
                const int32_t t = aim_dd_lsb(l);
                lsb = (t < lsb) ? t : lsb;
            }
            const int32_t top = (h != 0.0) ? (int32_t)ilogb(h) : (int32_t)ilogb(l); /* |x| in [2^top, 2^(top+1)) */
            if (lsb < top - 99) lsb = top - 99;
            const int32_t depth = op->expo[(op->axis == 0) ? i : j] - lsb; /* bits below 2^e that must be held */
            const int32_t s = (depth + op->beta - 1) / op->beta;
            need = (s > need) ? s : need;
        }
    }
    return need;
}

/* pass 2: the integer slices (scales must be current). Row by row: the running residual of the row (hi, lo) lives in
 * op->rowbuf and slice p of the whole row is cut before slice p + 1, so that the elements of a row are independent
 * of each other in the inner loops (a slice chain of one element is serial: a nearest integer, an exact difference and
 * a two_sum). (t + MAGIC) - MAGIC is the nearest integer of t, |t| <= 2^beta. */
static void aim_dd_operand_cut(aim_dd_operand *op, const double *hi, const double *lo)
{
    const int32_t rows = op->rows, cols = op->cols;
    const size_t stride = (size_t)rows * (size_t)cols;
    const double scale_beta = ldexp(1.0, op->beta);
    const double *sfac = op->line_v;
    double *uh = op->rowbuf, *ul = op->rowbuf + cols;
    int32_t seen[AIM_DD_MAX_SLICES];
    for (int32_t p = 0; p < op->nslice; ++p) seen[p] = 0;
    for (int32_t i = 0; i < rows; ++i) {
        const double *hr = hi + (size_t)i * (size_t)cols;
        const double *lr = lo ? lo + (size_t)i * (size_t)cols : NULL;
        if (lr) {
            for (int32_t j = 0; j < cols; ++j) {
                const double sf = (op->axis == 0) ? sfac[i] : sfac[j];
                double h, l;
                aim_dd_two_sum(hr[j], lr[j], &h, &l);
                uh[j] = h * sf;
                ul[j] = l * sf;
            }
        } else {
            for (int32_t j = 0; j < cols; ++j) uh[j] = hr[j] * ((op->axis == 0) ? sfac[i] : sfac[j]);
        }
        double *dst = op->slice + (size_t)i * (size_t)cols;
        for (int32_t p = 0; p < op->nslice; ++p, dst += stride) {
            int32_t any = 0;
            if (lr) {
                for (int32_t j = 0; j < cols; ++j) {
                    const double h = uh[j] * scale_beta, l = ul[j] * scale_beta;
                    const double a = (h + AIM_DD_MAGIC) - AIM_DD_MAGIC;
                    dst[j] = a;
                    any |= (a != 0.0);
                    aim_dd_two_sum(h - a, l, &uh[j], &ul[j]);
                }
            } else {
                for (int32_t j = 0; j < cols; ++j) {
                    const double h = uh[j] * scale_beta;
                    const double a = (h + AIM_DD_MAGIC) - AIM_DD_MAGIC;
                    dst[j] = a;
                    any |= (a != 0.0);
                    uh[j] = h - a;
                }
            }
            seen[p] |= any;
        }
    }
    op->used = 0;
    for (int32_t p = 0; p < op->nslice; ++p) {
        op->nz[p] = seen[p];
        if (seen[p]) op->used = p + 1;
    }
    op->prec = lo ? 106 : 53;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_dd_operand_create(
    aim_dd_operand **out, int32_t rows, int32_t cols, int32_t inner, int32_t scale_axis, int32_t max_slices,
    const double *hi, const double *lo)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (rows < 1 || cols < 1 || inner < 1 || max_slices < 0 || max_slices > AIM_DD_MAX_SLICES) return AIM_ERR_ARG;
    if ((scale_axis != 0 && scale_axis != 1) || (scale_axis == 0 ? inner != cols : inner != rows)) return AIM_ERR_ARG;
    /* beta = floor((51 - ceil(log2 inner)) / 2), i.e. 2 beta + 2 + ceil(log2 inner) <= 53: the proof that the slice
     * products are exact is the block comment above (partial sums are integers of magnitude <= inner 2^(2 beta) <= 2^51) */
    const int32_t beta = (51 - aim_dd_ceil_log2((int64_t)inner)) / 2;
    if (beta < 1) return AIM_ERR_ARG;
    /* hi == NULL makes the operand empty (the zero matrix) and sized for DD data, to be filled by operand_update */
    const int has_lo = (lo != NULL) || (hi == NULL);
    int32_t nslice = max_slices;
    if (nslice == 0) {
        const int32_t bits = has_lo ? 106 : 53;
        nslice = (bits + beta - 1) / beta;
    }
    const size_t stride = (size_t)rows * (size_t)cols;
    if (stride / (size_t)rows != (size_t)cols) return AIM_ERR_NOMEM;
    const int32_t nlines = (scale_axis == 0) ? rows : cols;
    aim_dd_operand *op = (aim_dd_operand *)calloc(1, sizeof(*op));
    if (!op) return AIM_ERR_NOMEM;
    op->rows = rows;
    op->cols = cols;
    op->inner = inner;
    op->axis = scale_axis;
    op->beta = beta;
    op->has_lo = has_lo;
    op->sized = (max_slices == 0 && hi != NULL);
    op->prec = has_lo ? 106 : 53;
    op->nlines = nlines;
    op->expo = (int32_t *)calloc((size_t)nlines, sizeof(int32_t));
    op->line_v = (double *)calloc((size_t)nlines, sizeof(double));
    op->rowbuf = (double *)calloc(2 * (size_t)cols, sizeof(double));
    if (!op->expo || !op->line_v || !op->rowbuf) {
        aim_dd_operand_free(op);
        return AIM_ERR_NOMEM;
    }
    if (hi) {
        const int32_t rc = aim_dd_operand_scales(op, hi, lo);
        if (rc != AIM_OK) {
            aim_dd_operand_free(op);
            return rc;
        }
        if (max_slices == 0) { /* hold every element exactly if the data needs more than the default window */
            int32_t need = aim_dd_operand_needed(op, hi, lo);
            if (need > AIM_DD_AUTO_SLICES) need = AIM_DD_AUTO_SLICES;
            if (need > nslice) nslice = need;
        }
    }
    if (stride > SIZE_MAX / sizeof(double) / (size_t)nslice) {
        aim_dd_operand_free(op);
        return AIM_ERR_NOMEM;
    }
    op->nslice = nslice;
    op->nz = (int32_t *)calloc((size_t)nslice, sizeof(int32_t));
    op->slice = (double *)calloc(stride * (size_t)nslice, sizeof(double));
    if (!op->nz || !op->slice) {
        aim_dd_operand_free(op);
        return AIM_ERR_NOMEM;
    }
    if (hi) aim_dd_operand_cut(op, hi, lo);
    *out = op;
    return AIM_OK;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_dd_operand_update(aim_dd_operand *op, const double *hi, const double *lo)
{
    if (!op || !hi) return AIM_ERR_ARG;
    /* DD data cannot be held by the slices of an operand made for a double matrix unless max_slices covered it */
    if (lo && !op->has_lo && op->nslice < (106 + op->beta - 1) / op->beta) return AIM_ERR_ARG;
    const int32_t rc = aim_dd_operand_scales(op, hi, lo);
    if (rc != AIM_OK) return rc;
    aim_dd_operand_cut(op, hi, lo);
    return AIM_OK;
}

AIM_INTERNAL AIM_MAYBE_UNUSED size_t aim_dd_operand_bytes(const aim_dd_operand *op)
{
    if (!op) return 0u;
    return sizeof(*op) + (size_t)op->nslice * (size_t)op->rows * (size_t)op->cols * sizeof(double) +
           ((size_t)op->nlines + (size_t)op->nslice) * sizeof(int32_t) + ((size_t)op->nlines + 2u * (size_t)op->cols) * sizeof(double);
}

AIM_INTERNAL AIM_MAYBE_UNUSED void aim_dd_operand_free(aim_dd_operand *op)
{
    if (!op) return;
    free(op->expo);
    free(op->nz);
    free(op->line_v);
    free(op->rowbuf);
    free(op->slice);
    free(op);
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_dd_gemm_ws_create(aim_dd_gemm_ws **out, int64_t max_mn)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (max_mn < 1 || (uint64_t)max_mn > SIZE_MAX / sizeof(double)) return AIM_ERR_ARG;
    aim_dd_gemm_ws *ws = (aim_dd_gemm_ws *)calloc(1, sizeof(*ws));
    if (!ws) return AIM_ERR_NOMEM;
    ws->max_mn = max_mn;
    ws->G = (double *)calloc((size_t)max_mn, sizeof(double));
    if (!ws->G) {
        free(ws);
        return AIM_ERR_NOMEM;
    }
    *out = ws;
    return AIM_OK;
}

AIM_INTERNAL AIM_MAYBE_UNUSED void aim_dd_gemm_ws_free(aim_dd_gemm_ws *ws)
{
    if (!ws) return;
    free(ws->G);
    free(ws);
}

/* hi, lo += g * f for every element; the first call of a product initialises hi, lo */
static void aim_dd_acc_first(size_t mn, const double *G, double f, double *hi, double *lo)
{
    for (size_t i = 0; i < mn; ++i) {
        hi[i] = G[i] * f;
        lo[i] = 0.0;
    }
}

static void aim_dd_acc_add(size_t mn, const double *G, double f, double *hi, double *lo)
{
    for (size_t i = 0; i < mn; ++i) {
        double s, e, zh, zl;
        aim_dd_two_sum(hi[i], G[i] * f, &s, &e);
        aim_dd_quick_two_sum(s, e + lo[i], &zh, &zl);
        hi[i] = zh;
        lo[i] = zl;
    }
}

/* the line scales 2^(e_i + e_j) of the product: the exact factors 2^e_i and 2^e_j when all exponents are moderate, a
 * single ldexp per element otherwise; returns AIM_ERR_RANGE when a result is not finite */
static int32_t aim_dd_scale_result(
    int32_t m, int32_t n, const int32_t *ea, const int32_t *eb, double *G, double *hi, double *lo)
{
    int moderate = 1;
    for (int32_t i = 0; i < m; ++i) moderate &= (ea[i] >= -900 && ea[i] <= 900);
    for (int32_t j = 0; j < n; ++j) moderate &= (eb[j] >= -900 && eb[j] <= 900);
    double bad = 0.0;
    if (moderate) {
        for (int32_t j = 0; j < n; ++j) G[j] = ldexp(1.0, eb[j]);
        for (int32_t i = 0; i < m; ++i) {
            const double ra = ldexp(1.0, ea[i]);
            double *h = hi + (size_t)i * (size_t)n, *l = lo + (size_t)i * (size_t)n;
            for (int32_t j = 0; j < n; ++j) {
                h[j] = (h[j] * ra) * G[j];
                l[j] = (l[j] * ra) * G[j];
                bad += (h[j] - h[j]) + (l[j] - l[j]);
            }
        }
    } else {
        for (int32_t i = 0; i < m; ++i) {
            double *h = hi + (size_t)i * (size_t)n, *l = lo + (size_t)i * (size_t)n;
            for (int32_t j = 0; j < n; ++j) {
                h[j] = ldexp(h[j], (int)(ea[i] + eb[j]));
                l[j] = ldexp(l[j], (int)(ea[i] + eb[j]));
                bad += (h[j] - h[j]) + (l[j] - l[j]);
            }
        }
    }
    return (bad == 0.0) ? AIM_OK : AIM_ERR_RANGE;
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_dd_gemm(
    aim_dd_gemm_ws *ws, int32_t trans_a, int32_t trans_b, int32_t m, int32_t n, int32_t k,
    const aim_dd_operand *A, const aim_dd_operand *B, double *C_hi, double *C_lo)
{
    if (!ws || !A || !B || (trans_a != 0 && trans_a != 1) || (trans_b != 0 && trans_b != 1) || m < 0 || n < 0 || k < 1)
        return AIM_ERR_ARG;
    if (m == 0 || n == 0) return AIM_OK;
    if (!C_hi || !C_lo) return AIM_ERR_ARG;
    /* op(A) is m x k, scaled per row of op(A); op(B) is k x n, scaled per column of op(B) */
    if (A->inner != k || B->inner != k || A->beta != B->beta) return AIM_ERR_ARG;
    if (trans_a == 0 ? (A->rows != m || A->cols != k || A->axis != 0) : (A->rows != k || A->cols != m || A->axis != 1))
        return AIM_ERR_ARG;
    if (trans_b == 0 ? (B->rows != k || B->cols != n || B->axis != 1) : (B->rows != n || B->cols != k || B->axis != 0))
        return AIM_ERR_ARG;
    const size_t mn = (size_t)m * (size_t)n;
    if (mn > (size_t)ws->max_mn) return AIM_ERR_NOMEM; /* the workspace was made for a smaller product */
    const int32_t beta = A->beta;
    const int32_t nu_a = A->used, nu_b = B->used;
    /* The anti-diagonals d = p + q - 2 kept. The product of slices p, q is at most k 2^-(d beta) of the scale of the pair of
     * lines, so a DD result (106 bits, plus the bits of the k-term sum) needs d beta below 106 + ceil(log2 k) relative to that
     * scale, and at least as many diagonals as either operand has slices. That bounds the error by 2^-100 of the scale
     * (the largest products of the pair of lines) for every element. A bound relative to the sum of the magnitudes of the
     * terms of the element (aim_dd.h) also needs the terms that are small against the scale: an element whose largest
     * terms lie D_A + D_B bits below the scale needs D_A + D_B more bits, D_X being what the window of operand X holds
     * beyond the bits of its elements. This is done when both operands were sized by the kit (created with data and
     * max_slices == 0): then the windows follow the data and the budget follows the windows. With explicit slice counts, or
     * an operand created empty (default window), the caller has chosen the cost, and the bound is relative to the scale of
     * the lines. */
    const int32_t lk = aim_dd_ceil_log2((int64_t)k);
    int32_t d_drop = (106 + lk + beta - 1) / beta;
    if (nu_a > d_drop) d_drop = nu_a;
    if (nu_b > d_drop) d_drop = nu_b;
    if (A->sized && B->sized) {
        const int32_t xa = (nu_a * beta > A->prec) ? nu_a * beta - A->prec : 0;
        const int32_t xb = (nu_b * beta > B->prec) ? nu_b * beta - B->prec : 0;
        const int32_t rigorous = (106 + lk + xa + xb + beta - 1) / beta;
        if (rigorous > d_drop) d_drop = rigorous;
    }
    if (d_drop > nu_a + nu_b - 1) d_drop = nu_a + nu_b - 1;
    int32_t d_top = nu_a + nu_b - 2;
    if (d_top > d_drop - 1) d_top = d_drop - 1;
    const size_t stride_a = (size_t)A->rows * (size_t)A->cols, stride_b = (size_t)B->rows * (size_t)B->cols;
    int have = 0;
    for (int32_t d = d_top; d >= 0; --d) {
        if ((d + 2) * beta > 1000) continue; /* below 2^-1000 of the scale of the lines: beyond any DD result */
        const double f = ldexp(1.0, -(d + 2) * beta);
        int32_t units = 0, pending = 0;
        for (int32_t p = (d + 2 - nu_b > 1 ? d + 2 - nu_b : 1); p <= nu_a && p <= d + 1; ++p) {
            const int32_t q = d + 2 - p;
            if (!A->nz[p - 1] || !B->nz[q - 1]) continue;
            const int32_t w = (p == 1 ? 2 : 1) * (q == 1 ? 2 : 1); /* bound of |a b| in units of 2^(2 beta - 2) */
            if (pending && units + w > 16) {                        /* the group would exceed 2^53 / (k 2^(2 beta - 2)) */
                if (have) aim_dd_acc_add(mn, ws->G, f, C_hi, C_lo);
                else aim_dd_acc_first(mn, ws->G, f, C_hi, C_lo);
                have = 1;
                pending = 0;
                units = 0;
            }
            const int32_t rc = aim_dgemm(
                trans_a, trans_b, m, n, k, 1.0, A->slice + (size_t)(p - 1) * stride_a,
                B->slice + (size_t)(q - 1) * stride_b, pending ? 1.0 : 0.0, ws->G);
            if (rc != AIM_OK) return rc;
            pending = 1;
            units += w;
        }
        if (pending) {
            if (have) aim_dd_acc_add(mn, ws->G, f, C_hi, C_lo);
            else aim_dd_acc_first(mn, ws->G, f, C_hi, C_lo);
            have = 1;
        }
    }
    if (!have) {
        for (size_t i = 0; i < mn; ++i) {
            C_hi[i] = 0.0;
            C_lo[i] = 0.0;
        }
        return AIM_OK;
    }
    return aim_dd_scale_result(m, n, A->expo, B->expo, ws->G, C_hi, C_lo);
}

#undef AIM_DD_LAYER_MAX
#undef AIM_DD_LAYER_SMALL
#undef AIM_DD_MAX_SLICES
#undef AIM_DD_AUTO_SLICES
#undef AIM_DD_MAGIC
