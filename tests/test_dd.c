/*
 * test_dd.c -- the double-double kit (src/aim_dd.c): error-free transformations, DD arithmetic, exp, the Boys function,
 * the Hermite R tensors of a Gaussian product (Coulomb and |r| kernel), the McMurchie-Davidson 1D coefficients and the
 * sliced GEMM. The tables of reference values (exp, Boys, pair_radial, md_1d_gen and sampled GEMM entries) come from an
 * independent program that evaluates the same mathematical definitions with MPFR at 640 bits (a scratch generator
 * outside the tree); they are embedded as (hi, lo) hexadecimal-float pairs, hi = RN(v), lo = RN(v - hi). Nothing in
 * this file uses extended precision: identities, exactly representable cases and a scalar DD reference built from the
 * kit's own operations check the rest. The error-free transformations are checked against the other transformation
 * (Dekker's product through Veltkamp splits, Fast2Sum), so that a compiler that contracts or reassociates the
 * arithmetic is caught.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_dd.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- reporting ---------------------------------------------------------------------------------------------------- */
static int t_failures;

static void t_pass(const char *name, int ok)
{
    printf("%s: %s\n", ok ? "PASS" : "FAIL", name);
    if (!ok) ++t_failures;
}

static void t_bound(const char *name, double worst, double bound)
{
    const int ok = (worst <= bound);
    printf("%s: %s (worst %.3e, bound %.1e)\n", ok ? "PASS" : "FAIL", name, worst, bound);
    if (!ok) ++t_failures;
}

/* a failing sub-check names its expression and line */
#define T_CHECK(ok, expr)                                                          \
    do {                                                                           \
        if (!(expr)) {                                                             \
            printf("      check failed: %s (line %d)\n", #expr, __LINE__);         \
            (ok) = 0;                                                              \
        }                                                                          \
    } while (0)

/* ---- deterministic random numbers --------------------------------------------------------------------------------- */
static uint64_t t_state = 0x9E3779B97F4A7C15ull;

static uint64_t t_rnd64(void)
{
    t_state ^= t_state >> 12;
    t_state ^= t_state << 25;
    t_state ^= t_state >> 27;
    return t_state * 0x2545F4914F6CDD1Dull;
}

static double t_rnd01(void) { return (double)(t_rnd64() >> 11) * 0x1p-53; }

/* a normalised DD number with |value| in [2^emin, 2^(emax + 1)) */
static aim_dd t_rnd_dd(int emin, int emax, int allow_neg)
{
    const int e = emin + (int)(t_rnd64() % (uint64_t)(emax - emin + 1));
    double hi = ldexp(1.0 + t_rnd01(), e), lo = ldexp(t_rnd01() - 0.5, e - 52);
    if (allow_neg && (t_rnd64() & 1u)) {
        hi = -hi;
        lo = -lo;
    }
    aim_dd r;
    aim_dd_two_sum(hi, lo, &r.hi, &r.lo);
    return r;
}

static aim_dd t_dd(double hi, double lo)
{
    aim_dd r;
    r.hi = hi;
    r.lo = lo;
    return r;
}

/* |got - ref| / |ref| (|got - ref| when ref is zero); the difference is formed in DD */
static double t_rel(aim_dd got, aim_dd ref)
{
    const aim_dd d = aim_dd_sub(got, ref);
    const double a = fabs(ref.hi);
    return (a > 0.0) ? fabs(d.hi) / a : fabs(d.hi);
}

static double t_abs_err(aim_dd got, aim_dd ref) { return fabs(aim_dd_sub(got, ref).hi); }

/* ---- 1. error-free transformations ------------------------------------------------------------------------------- */
/* Veltkamp split and Dekker's product error: no fma, exact when nothing overflows or underflows */
static void t_split(double a, double *hi, double *lo)
{
    const double c = 134217729.0 * a; /* 2^27 + 1 */
    *hi = c - (c - a);
    *lo = a - *hi;
}

static double t_dekker_err(double a, double b, double p)
{
    double ah, al, bh, bl;
    t_split(a, &ah, &al);
    t_split(b, &bh, &bl);
    return (((ah * bh - p) + ah * bl) + al * bh) + al * bl;
}

static double t_rnd_double(int emax)
{
    double v = ldexp(1.0 + t_rnd01(), (int)(t_rnd64() % (uint64_t)(2 * emax + 1)) - emax);
    return (t_rnd64() & 1u) ? -v : v;
}

static void t_one_sum(double a, double b, long *bad)
{
    double s, e;
    aim_dd_two_sum(a, b, &s, &e);
    /* Fast2Sum (exact for |a| >= |b|) is the other transformation */
    const double hi_op = (fabs(a) >= fabs(b)) ? a : b, lo_op = (fabs(a) >= fabs(b)) ? b : a;
    const double s2 = hi_op + lo_op, e2 = lo_op - (s2 - hi_op);
    if (s != a + b || s != s2 || e != e2) ++*bad;
    if (s != 0.0 && !(fabs(e) <= ldexp(1.0, ilogb(s) - 53))) ++*bad; /* |e| <= ulp(s) / 2 */
}

static void t_one_prod(double a, double b, long *bad)
{
    double p, e;
    aim_dd_two_prod(a, b, &p, &e);
    if (p != a * b || e != t_dekker_err(a, b, p)) ++*bad;
}

static void test_error_free(void)
{
    long bad_sum = 0, bad_prod = 0, count = 0;
    for (int it = 0; it < 300000; ++it) {
        const double a = t_rnd_double(400), b = t_rnd_double(400);
        t_one_sum(a, b, &bad_sum);
        t_one_sum(a, -a * (1.0 + ldexp(t_rnd01(), -50)), &bad_sum);   /* near cancellation */
        t_one_sum(a, ldexp(b, -(int)(t_rnd64() % 80)), &bad_sum);     /* very different magnitudes */
        t_one_prod(a, b, &bad_prod);
        t_one_prod(a, t_rnd_double(40), &bad_prod);
        count += 3;
    }
    /* extreme and special operands */
    static const double ex[] = {0.0, 1.0, -1.0, 0x1p-1022, 0x1p-1074, 0x1.fffffffffffffp+1023, 1.0 + 0x1p-52, 1.0 - 0x1p-53,
                                0x1p+27 + 1.0, 134217729.0, 0x1p+52, 0x1.fffffffffffffp+0, 3.0, 0x1p-500, 0x1p+500, 1e300, 1e-300,
                                0x1.5555555555555p-2};
    for (size_t i = 0; i < sizeof(ex) / sizeof(ex[0]); ++i)
        for (size_t j = 0; j < sizeof(ex) / sizeof(ex[0]); ++j) {
            if (fabs(ex[i] + ex[j]) < 1e308) t_one_sum(ex[i], ex[j], &bad_sum);
            t_one_sum(ex[i], -ex[j], &bad_sum);
            /* products with 2^-900 <= |p| <= 2^900 and no overflow of the splits */
            const double p = fabs(ex[i] * ex[j]);
            if (p > 0x1p-900 && p < 0x1p+900 && fabs(ex[i]) < 0x1p+990 && fabs(ex[j]) < 0x1p+990) t_one_prod(ex[i], ex[j], &bad_prod);
            count += 2;
        }
    /* subnormal operands: the sum of two subnormals is exact */
    for (int i = 1; i < 2000; ++i) t_one_sum(ldexp((double)i, -1074), ldexp((double)(3 * i + 1), -1074), &bad_sum);
    printf("      (%ld pairs checked)\n", count);
    t_pass("two_sum equals Fast2Sum, s = fl(a + b), |e| <= ulp(s)/2 (random, cancellation, spread, extreme)", bad_sum == 0);
    t_pass("two_prod equals Dekker's product of Veltkamp splits (random and extreme)", bad_prod == 0);
}

/* ---- 2. DD arithmetic -------------------------------------------------------------------------------------------- */
static int t_eq(aim_dd a, aim_dd b) { return a.hi == b.hi && a.lo == b.lo; }

static void test_arith_exact(void)
{
    int ok = 1;
    /* sums and products that are exactly representable as (hi, lo): the result must be exact */
    T_CHECK(ok, t_eq(aim_dd_add(t_dd(1.0, 0x1p-60), t_dd(0x1p-70, 0.0)), t_dd(1.0, 0x1p-60 + 0x1p-70)));
    T_CHECK(ok, t_eq(aim_dd_sub(t_dd(1.0, 0x1p-60), t_dd(1.0, 0x1p-61)), t_dd(0x1p-61, 0.0)));
    T_CHECK(ok, t_eq(aim_dd_add(t_dd(1.0, 0x1p-80), t_dd(-1.0, 0.0)), t_dd(0x1p-80, 0.0))); /* cancellation to the lo part */
    T_CHECK(ok, t_eq(aim_dd_add(t_dd(0x1p+60, 3.0), t_dd(-0x1p+60, 4.0)), t_dd(7.0, 0.0)));
    /* the cross terms are added in double, so a product that is not a sum of exactly representable pieces is accurate to
     * 4 u^2 = 4.9e-32 but not exact: (1 + 2^-60)(1 - 2^-60) = 1 - 2^-120, (1 + 2^-53)^2 = 1 + 2^-52 + 2^-106 */
    T_CHECK(ok, t_rel(aim_dd_mul(t_dd(1.0, 0x1p-60), t_dd(1.0, -0x1p-60)), t_dd(1.0, -0x1p-120)) <= 4.9e-32);
    T_CHECK(ok, t_rel(aim_dd_mul(t_dd(1.0, 0x1p-53), t_dd(1.0, 0x1p-53)), t_dd(1.0 + 0x1p-52, 0x1p-106)) <= 4.9e-32);
    T_CHECK(ok, t_eq(aim_dd_mul(t_dd(0x1p+60, 3.0), t_dd(0x1p+40 + 1.0, 0.0)), t_dd(0x1p+100 + 0x1p+60, 3.0 * 0x1p+40 + 3.0)));
    T_CHECK(ok, t_eq(aim_dd_mul_d(t_dd(0x1p+60, 3.0), 5.0), t_dd(5.0 * 0x1p+60, 15.0)));
    T_CHECK(ok, t_eq(aim_dd_mul_d(t_dd(1.0, 0x1p-70), 0x1p-3), t_dd(0x1p-3, 0x1p-73)));
    T_CHECK(ok, t_eq(aim_dd_add_d(t_dd(1.0, 0x1p-70), 0x1p-80), t_dd(1.0, 0x1p-70 + 0x1p-80)));
    T_CHECK(ok, t_eq(aim_dd_add_d(t_dd(1.0, 0.0), -1.0), t_dd(0.0, 0.0)));
    T_CHECK(ok, t_eq(aim_dd_div(t_dd(1.0, 0x1p-60), t_dd(1.0, 0x1p-60)), t_dd(1.0, 0.0)));
    T_CHECK(ok, t_eq(aim_dd_div(t_dd(3.0, 0.0), t_dd(3.0, 0.0)), t_dd(1.0, 0.0)));
    T_CHECK(ok, t_eq(aim_dd_div(t_dd(1.0, 0.0), t_dd(4.0, 0.0)), t_dd(0.25, 0.0)));
    T_CHECK(ok, t_eq(aim_dd_div(t_dd(0x1p+60, 3.0), t_dd(4.0, 0.0)), t_dd(0x1p+58, 0.75)));
    T_CHECK(ok, t_eq(aim_dd_sqrt(t_dd(4.0, 0.0)), t_dd(2.0, 0.0)));
    T_CHECK(ok, t_eq(aim_dd_sqrt(t_dd(1.0 + 0x1p-29, 0x1p-60)), t_dd(1.0 + 0x1p-30, 0.0))); /* (1 + 2^-30)^2 */
    T_CHECK(ok, t_eq(aim_dd_sqrt(t_dd(0.0, 0.0)), t_dd(0.0, 0.0)));
    T_CHECK(ok, t_eq(aim_dd_neg(t_dd(1.0, 0x1p-60)), t_dd(-1.0, -0x1p-60)));
    T_CHECK(ok, t_eq(aim_dd_from_double(0.1), t_dd(0.1, 0.0)));
    T_CHECK(ok, (aim_dd_to_double(t_dd(1.0, 0x1p-60)) == 1.0) && (aim_dd_to_double(t_dd(1.0, 0x1p-53)) == 1.0));
    {
        const aim_dd nan = aim_dd_sqrt(t_dd(-1.0, 0.0));
        T_CHECK(ok, (nan.hi != nan.hi));
    }
    T_CHECK(ok, aim_dd_cmp(t_dd(1.0, 0x1p-80), t_dd(1.0, 0.0)) == 1);
    T_CHECK(ok, aim_dd_cmp(t_dd(1.0, 0.0), t_dd(1.0, 0x1p-80)) == -1);
    T_CHECK(ok, aim_dd_cmp(t_dd(1.0, 0x1p-80), t_dd(1.0, 0x1p-80)) == 0);
    T_CHECK(ok, aim_dd_cmp(t_dd(-2.0, 0.0), t_dd(1.0, 0.0)) == -1);
    T_CHECK(ok, aim_dd_cmp(t_dd(0.0, 0.0), t_dd(0.0, 0.0)) == 0);
    t_pass("DD add, sub, mul, mul_d, add_d, div, sqrt, neg, cmp: exactly representable results are exact", ok);
    /* pi and 1/3 against the reference pairs of the generator (hi = RN, lo = RN of the rest) */
    const aim_dd pi = aim_dd_pi();
    t_pass("aim_dd_pi = (0x1.921fb54442d18p+1, 0x1.1a62633145c07p-53)", pi.hi == 0x1.921fb54442d18p+1 && pi.lo == 0x1.1a62633145c07p-53);
    t_bound("1/3 = div(1, 3) against (0x1.5555555555555p-2, 0x1.5555555555555p-56)",
            t_rel(aim_dd_div(t_dd(1.0, 0.0), t_dd(3.0, 0.0)), t_dd(0x1.5555555555555p-2, 0x1.5555555555555p-56)), 4e-31);
    t_bound("sqrt(2) squared", t_rel(aim_dd_mul(aim_dd_sqrt(t_dd(2.0, 0.0)), aim_dd_sqrt(t_dd(2.0, 0.0))), t_dd(2.0, 0.0)), 4e-31);
}

static void test_arith_identities(void)
{
    double w_muldiv = 0, w_sqrt = 0, w_addsub = 0, w_adddsub = 0, w_muld = 0, w_one = 0, w_distrib = 0, w_comm = 0;
    long cmp_bad = 0, zero_bad = 0;
    for (int it = 0; it < 200000; ++it) {
        const aim_dd a = t_rnd_dd(-40, 40, 1), b = t_rnd_dd(-40, 40, 1);
        /* (a b) / b = a */
        double e = t_rel(aim_dd_div(aim_dd_mul(a, b), b), a);
        if (e > w_muldiv) w_muldiv = e;
        /* a / a = 1 and a - a = 0 */
        e = t_rel(aim_dd_div(a, a), t_dd(1.0, 0.0));
        if (e > w_one) w_one = e;
        if (aim_dd_sub(a, a).hi != 0.0 || aim_dd_add(a, aim_dd_neg(a)).hi != 0.0) ++zero_bad;
        /* sqrt(x)^2 = x */
        aim_dd x = (a.hi < 0.0) ? aim_dd_neg(a) : a;
        const aim_dd s = aim_dd_sqrt(x);
        e = t_rel(aim_dd_mul(s, s), x);
        if (e > w_sqrt) w_sqrt = e;
        /* (a + b) - b = a, for comparable magnitudes (the error is relative to the larger operand) */
        const aim_dd c = t_rnd_dd(-3, 3, 1), d = t_rnd_dd(-3, 3, 1);
        const aim_dd r = aim_dd_sub(aim_dd_add(c, d), d);
        e = fabs(aim_dd_sub(r, c).hi) / ((fabs(c.hi) > fabs(d.hi)) ? fabs(c.hi) : fabs(d.hi));
        if (e > w_addsub) w_addsub = e;
        /* (a + d) - d = a with a double d, and (a d) / d */
        const double dd = ldexp(1.0 + t_rnd01(), (int)(t_rnd64() % 7) - 3) * ((t_rnd64() & 1u) ? 1.0 : -1.0);
        const aim_dd r2 = aim_dd_add_d(aim_dd_add_d(c, dd), -dd);
        e = fabs(aim_dd_sub(r2, c).hi) / ((fabs(c.hi) > fabs(dd)) ? fabs(c.hi) : fabs(dd));
        if (e > w_adddsub) w_adddsub = e;
        e = t_rel(aim_dd_div(aim_dd_mul_d(a, dd), t_dd(dd, 0.0)), a);
        if (e > w_muld) w_muld = e;
        /* a b = b a bitwise, and a (b + c) against a b + a c */
        if (!t_eq(aim_dd_add(a, b), aim_dd_add(b, a))) ++zero_bad;
        e = t_rel(aim_dd_mul(a, b), aim_dd_mul(b, a));
        if (e > w_comm) w_comm = e;
        e = fabs(aim_dd_sub(aim_dd_mul(c, aim_dd_add(d, a)), aim_dd_add(aim_dd_mul(c, d), aim_dd_mul(c, a))).hi) /
            (fabs(aim_dd_mul(c, a).hi) + fabs(aim_dd_mul(c, d).hi));
        if (e > w_distrib) w_distrib = e;
        /* comparison is antisymmetric and agrees with the sign of the difference */
        if (aim_dd_cmp(a, b) != -aim_dd_cmp(b, a) || aim_dd_cmp(a, a) != 0) ++cmp_bad;
    }
    t_bound("(a b) / b = a", w_muldiv, 4e-31);
    t_bound("a / a = 1", w_one, 4e-31);
    t_bound("sqrt(x)^2 = x", w_sqrt, 4e-31);
    t_bound("(a + b) - b = a (comparable magnitudes, relative to the larger operand)", w_addsub, 4e-31);
    t_bound("(a + d) - d = a with a double d", w_adddsub, 4e-31);
    t_bound("(a d) / d = a with a double d", w_muld, 4e-31);
    t_bound("c (d + a) = c d + c a (relative to the sum of the magnitudes)", w_distrib, 4e-31);
    t_bound("a b = b a (the two cross terms are added in the other order)", w_comm, 1e-31);
    t_pass("a - a = 0 exactly, a + b = b + a bitwise", zero_bad == 0);
    t_pass("cmp is antisymmetric and cmp(a, a) = 0", cmp_bad == 0);
}

/* ---- 3. exp ------------------------------------------------------------------------------------------------------- */
/* x (hi, lo) and exp(x) as (hi, lo) */
typedef struct {
    double x_hi, x_lo, r_hi, r_lo;
} t_exp_case;

static const t_exp_case t_exp[] = {
    {-0x1.748p+9, 0x0p+0, 0x0.0000000000001p-1022, -0x0p+0},
    {-0x1.5ep+9, 0x0p+0, 0x1.14f2b0fb9307fp-1010, 0x0.00000000000acp-1022},
    {-0x1.45p+9, 0x0p+0, 0x1.300ff6c7c2e28p-938, 0x1.3149289268fd6p-992},
    {-0x1.2c4p+9, 0x0p+0, 0x1.94f535b837056p-867, 0x1.00de3b6c2cc9ep-925},
    {-0x1.f44p+8, 0x0p+0, 0x1.39634f3ad26dp-722, 0x1.7357b4980ced4p-781},
    {-0x1.902p+8, 0x0p+0, 0x1.ac0da786a3dap-578, 0x1.1d81f6f117137p-632},
    {-0x1.2c1999999999ap+8, 0x0p+0, 0x1.08846d46b03bap-433, -0x1.fa945d64670a4p-488},
    {-0x1.9166666666666p+7, 0x0p+0, 0x1.5df96da4b1b37p-290, 0x1.753151e1409b2p-345},
    {-0x1.900a3d70a3d71p+6, 0x0p+0, 0x1.a487fb63d9f88p-145, 0x1.755ff994e2271p-200},
    {-0x1.94p+5, 0x0p+0, 0x1.1ad9f47f3722ap-73, 0x1.d3923940905f6p-129},
    {-0x1.44ccccccccccdp+4, 0x0p+0, 0x1.a3b8dc86d1c8fp-30, -0x1.cf0670db78b9cp-84},
    {-0x1.4p+3, 0x0p+0, 0x1.7cd79b5647c9bp-15, -0x1.8e936e2abd9dep-69},
    {-0x1.6p+2, 0x0p+0, 0x1.0bd4a5aca7728p-8, 0x1.d41147f900b29p-62},
    {-0x1p+1, 0x0p+0, 0x1.152aaa3bf81ccp-3, -0x1.809224547b4bfp-57},
    {-0x1p+0, 0x0p+0, 0x1.78b56362cef38p-2, -0x1.ca8a4270fadf5p-57},
    {-0x1p-1, 0x0p+0, 0x1.368b2fc6f960ap-1, -0x1.85314b9559e64p-61},
    {-0x1.0624dd2f1a9fcp-10, 0x0p+0, 0x1.ff7cfe56f1a9ep-1, -0x1.1719f90b09522p-55},
    {-0x1.b7cdfd9d7bdbbp-34, 0x0p+0, 0x1.ffffffff2419p-1, 0x1.31714b6a191dcp-57},
    {0x1.b7cdfd9d7bdbbp-34, 0x0p+0, 0x1.000000006df38p+0, -0x1.3112d8e5e6d4cp-57},
    {0x1.0624dd2f1a9fcp-10, 0x0p+0, 0x1.0041919b7ee34p+0, -0x1.8bc2a4c3c7051p-55},
    {0x1.999999999999ap-4, 0x0p+0, 0x1.1aec7b35a00d4p+0, -0x1.77d498b0e382ap-54},
    {0x1p-1, 0x0p+0, 0x1.a61298e1e069cp+0, -0x1.b4690082a4906p-55},
    {0x1.62e42fefa39efp-1, 0x0p+0, 0x1p+1, -0x1.abc9e3b39803fp-55},
    {0x1p+0, 0x0p+0, 0x1.5bf0a8b145769p+1, 0x1.4d57ee2b1013ap-53},
    {0x1p+1, 0x0p+0, 0x1.d8e64b8d4ddaep+2, -0x1.9e62e22efca4cp-53},
    {0x1.6p+2, 0x0p+0, 0x1.e96244f21bbf6p+7, 0x1.298c834010b39p-48},
    {0x1.4p+3, 0x0p+0, 0x1.5829dcf95056p+14, -0x1.83e055cfea4bbp-40},
    {0x1.44ccccccccccdp+4, 0x0p+0, 0x1.3848660139d52p+29, -0x1.04b2a8bdeb467p-25},
    {0x1.94p+5, 0x0p+0, 0x1.cf65319c5751ap+72, 0x1.b230f55d4584p+17},
    {0x1.900a3d70a3d71p+6, 0x0p+0, 0x1.37ae97afb308p+144, -0x1.c46f27cd24d99p+89},
    {0x1.9166666666666p+7, 0x0p+0, 0x1.7684d679aec43p+289, -0x1.43bdb7a853665p+235},
    {0x1.2c1999999999ap+8, 0x0p+0, 0x1.ef839024b01d7p+432, -0x1.f8f598492969ep+378},
    {0x1.902p+8, 0x0p+0, 0x1.32346fd32e977p+577, -0x1.3c1a7d6835c8ap+521},
    {0x1.f44p+8, 0x0p+0, 0x1.a23df509d4747p+721, 0x1.22af295e1b3fep+667},
    {0x1.2c4p+9, 0x0p+0, 0x1.43ab129a8811ap+866, 0x1.f41fcee55e536p+812},
    {0x1.45p+9, 0x0p+0, 0x1.af11c8c4dd193p+937, -0x1.008e4af8d23c8p+882},
    {0x1.5ep+9, 0x0p+0, 0x1.d945df4f8ec8ep+1009, 0x1.183392684a46ep+954},
    {0x1.628p+9, 0x0p+0, 0x1.d422d2be5dc9bp+1022, -0x1.916aa7a2c8d07p+967},
    {0x1.edd2f1a9fbe77p+6, 0x1.2p-50, 0x1.1428e1cbc0148p+178, -0x1.11c48e65996dep+122},
    {-0x1.2ap+5, -0x1.8p-52, 0x1.3278bcd70e97fp-54, 0x1.407244f8f41c4p-109},
    {0x1.5555555555555p-2, 0x1.5555555555555p-56, 0x1.6546db1ba2d13p+0, 0x1.0a7f6c6f27f69p-56},
    {-0x1.2c5999999999ap+9, 0x1.9p-47, 0x1.4b8d2b952e18ep-867, -0x1.0c531cc31b789p-923},
    {0x1.6p+6, 0x1p-48, 0x1.f1056dc7bf24cp+126, 0x1.38df274d4e623p+72},
    {-0x1.79ca10c924223p-67, 0x1p-120, 0x1p+0, -0x1.79ca10c924222p-67},
};

static void test_exp(void)
{
    double worst = 0.0;
    int status_ok = 1;
    const size_t n = sizeof(t_exp) / sizeof(t_exp[0]);
    for (size_t i = 0; i < n; ++i) {
        const aim_dd got = aim_dd_exp(t_dd(t_exp[i].x_hi, t_exp[i].x_lo)), ref = t_dd(t_exp[i].r_hi, t_exp[i].r_lo);
        if (fabs(ref.hi) >= 1e-270) {
            const double e = t_rel(got, ref);
            if (e > worst) worst = e;
        } else if (t_abs_err(got, ref) > 4.0 * 0x1p-1074 + 1e-29 * fabs(ref.hi)) { /* the lo part is subnormal here */
            status_ok = 0;
        }
    }
    printf("      (%zu reference values of exp(x), x from -745 to 709)\n", n);
    t_bound("exp(x) against the reference table (results >= 1e-270)", worst, 1e-29);
    t_pass("exp(x) near the bottom of the range agrees with the subnormal reference to a few units of 2^-1074", status_ok);
    t_pass("exp(0) = 1 exactly", t_eq(aim_dd_exp(t_dd(0.0, 0.0)), t_dd(1.0, 0.0)));
    t_pass("exp(x) = {0, 0} below -745.2", t_eq(aim_dd_exp(t_dd(-745.3, 0.0)), t_dd(0.0, 0.0)) && t_eq(aim_dd_exp(t_dd(-1e4, 0.0)), t_dd(0.0, 0.0)));
    {
        const aim_dd lo = aim_dd_exp(t_dd(-745.0, 0.0)), h = aim_dd_exp(t_dd(709.0, 0.0));
        t_pass("exp(-745) is the smallest subnormal and exp(709) is finite", lo.hi > 0.0 && lo.hi < 1e-322 && isfinite(h.hi) && h.hi > 8e307);
    }
    /* exp(a + b) = exp(a) exp(b) for doubles a, b with the sum formed exactly, and exp(-x) exp(x) = 1 */
    double w_sum = 0.0, w_inv = 0.0;
    for (int it = 0; it < 20000; ++it) {
        const double a = (t_rnd01() - 0.5) * 600.0, b = (t_rnd01() - 0.5) * 100.0;
        double s, e;
        aim_dd_two_sum(a, b, &s, &e);
        const aim_dd lhs = aim_dd_exp(t_dd(s, e)), rhs = aim_dd_mul(aim_dd_exp(t_dd(a, 0.0)), aim_dd_exp(t_dd(b, 0.0)));
        const double err = t_rel(lhs, rhs);
        if (err > w_sum) w_sum = err;
        const aim_dd x = t_rnd_dd(-20, 8, 0);
        const double err2 = t_rel(aim_dd_mul(aim_dd_exp(aim_dd_neg(x)), aim_dd_exp(x)), t_dd(1.0, 0.0));
        if (err2 > w_inv) w_inv = err2;
    }
    t_bound("exp(a + b) = exp(a) exp(b) (a + b exact)", w_sum, 3.2e-29);
    t_bound("exp(-x) exp(x) = 1", w_inv, 2.2e-29);
}

/* ---- 4. Boys ------------------------------------------------------------------------------------------------------ */
typedef struct {
    int n, nmax;
    double T_hi, T_lo, F_hi, F_lo;
} t_boys_case;

static const t_boys_case t_boys[] = { /* n, n_max of the call, T, F_n(T) */
    {0, 0, 0x0p+0, 0x0p+0, 0x1p+0, 0x0p+0},
    {0, 0, 0x1.5798ee2308c3ap-27, 0x0p+0, 0x1.ffffffe35dec3p-1, -0x1.b3f2e8ea93deep-55},
    {0, 0, 0x1.0624dd2f1a9fcp-10, 0x0p+0, 0x1.ffd4528b4220ap-1, -0x1.277e9d55b1296p-55},
    {0, 0, 0x1.999999999999ap-4, 0x0p+0, 0x1.ef6ef1bbed0a7p-1, 0x1.cec6e0c431d8p-55},
    {0, 0, 0x1p+0, 0x0p+0, 0x1.7e5fbb9495fb8p-1, 0x1.54eb33490ea1cp-55},
    {0, 0, 0x1.4p+2, 0x0p+0, 0x1.95359b919b6cdp-2, -0x1.e6f0c0e761dbcp-56},
    {0, 0, 0x1.4p+3, 0x0p+0, 0x1.1ef92c040fbd8p-2, 0x1.ffc1d90518a9cp-56},
    {0, 0, 0x1.ep+4, 0x0p+0, 0x1.4b5eee37a9705p-3, -0x1.7ce63dcdff8c3p-61},
    {0, 0, 0x1.fp+5, 0x0p+0, 0x1.cd0234c6ed296p-4, 0x1.e4d498c1ad26cp-60},
    {0, 0, 0x1.9p+6, 0x0p+0, 0x1.6affa0e2a5922p-4, 0x1.fb02f374d77e3p-60},
    {0, 0, 0x1.f4p+8, 0x0p+0, 0x1.44acff687ff2fp-5, -0x1.f9dd3ff8e2477p-60},
    {0, 0, 0x1.388p+13, 0x0p+0, 0x1.22661a4eeadb5p-7, -0x1.9d973d3c2067ep-63},
    {0, 0, 0x1.7d784p+26, 0x0p+0, 0x1.73b5e43c0de58p-14, 0x1.86a97268e1053p-69},
    {0, 0, 0x1.ep+5, 0x0p+0, 0x1.d4a10d6eee4ap-4, -0x1.440d4e477ece7p-59},
    {0, 0, 0x1.26p+6, 0x0p+0, 0x1.a768fcacf71fbp-4, -0x1.7a4722cc6f87p-58},
    {0, 0, 0x1.28p+6, 0x0p+0, 0x1.a5fa2c7fb1db2p-4, 0x1.455c27a0d0329p-58},
    {0, 0, 0x1.2cp+6, 0x0p+0, 0x1.a327952601703p-4, 0x1.c88c33916e7b8p-60},
    {0, 0, 0x1.9p+7, 0x0p+0, 0x1.00adc1991b8d1p-4, 0x1.144c20d322e3ap-58},
    {1, 1, 0x0p+0, 0x0p+0, 0x1.5555555555555p-2, 0x1.5555555555555p-56},
    {1, 1, 0x1.5798ee2308c3ap-27, 0x0p+0, 0x1.55555532f93d8p-2, 0x1.c5ad3b5636347p-56},
    {1, 1, 0x1.0624dd2f1a9fcp-10, 0x0p+0, 0x1.5520ec5a4fddp-2, -0x1.121c3882fd828p-57},
    {1, 1, 0x1.999999999999ap-4, 0x0p+0, 0x1.4190f13207642p-2, -0x1.651eca030e215p-56},
    {1, 1, 0x1p+0, 0x0p+0, 0x1.840a13c65d039p-3, -0x1.c391e0d595333p-59},
    {1, 1, 0x1.4p+2, 0x0p+0, 0x1.3ea5d61479accp-5, -0x1.06f74a6ff5b78p-59},
    {1, 1, 0x1.4p+3, 0x0p+0, 0x1.cb153ba521abbp-7, -0x1.b8e91d65899a2p-61},
    {1, 1, 0x1.ep+4, 0x0p+0, 0x1.6176536e91b93p-9, -0x1.2c150db73d7a9p-63},
    {1, 1, 0x1.fp+5, 0x0p+0, 0x1.dbe13ebcd3c7ap-11, -0x1.244dd5f3cf957p-67},
    {1, 1, 0x1.9p+6, 0x0p+0, 0x1.d0a35d4b115eep-12, 0x1.e853cf0319468p-67},
    {1, 1, 0x1.f4p+8, 0x0p+0, 0x1.4c77ce3df3a8ep-15, 0x1.543ef9e9b5b36p-71},
    {1, 1, 0x1.388p+13, 0x0p+0, 0x1.dbca19e6783p-22, 0x1.f40c17907c2fap-77},
    {1, 1, 0x1.7d784p+26, 0x0p+0, 0x1.f2e6c291f30e8p-42, 0x1.038c1d759ce8ap-96},
    {1, 1, 0x1.ep+5, 0x0p+0, 0x1.f3defd43204efp-11, -0x1.e2305396964c5p-66},
    {1, 1, 0x1.3ap+6, 0x0p+0, 0x1.4e06ad3633d9ap-11, 0x1.bc5c79ddd7961p-67},
    {1, 1, 0x1.3cp+6, 0x0p+0, 0x1.4adc26fa3586ep-11, -0x1.97ff9aa363ab6p-65},
    {1, 1, 0x1.4p+6, 0x0p+0, 0x1.44acff687ff2fp-11, -0x1.f9dd3ff8e2477p-66},
    {1, 1, 0x1.9p+7, 0x0p+0, 0x1.488c7cecf010cp-13, -0x1.13b7fde37db94p-68},
    {5, 5, 0x0p+0, 0x0p+0, 0x1.745d1745d1746p-4, -0x1.745d1745d1746p-59},
    {5, 5, 0x1.5798ee2308c3ap-27, 0x0p+0, 0x1.745d1710f501p-4, -0x1.bab7564b46236p-58},
    {5, 5, 0x1.0624dd2f1a9fcp-10, 0x0p+0, 0x1.740c775632e1fp-4, -0x1.389c3a236e65ap-58},
    {5, 5, 0x1.999999999999ap-4, 0x0p+0, 0x1.562e97bba7e47p-4, 0x1.7885d7b5f1d28p-58},
    {5, 5, 0x1p+0, 0x0p+0, 0x1.427a1ab64ce2ap-5, 0x1.ff2408bc162a1p-59},
    {5, 5, 0x1.4p+2, 0x0p+0, 0x1.cd1337baebe57p-10, -0x1.5a1fca9b9f7dep-67},
    {5, 5, 0x1.4p+3, 0x0p+0, 0x1.4b62ffcbcfa4bp-14, -0x1.821930ccf2fa6p-71},
    {5, 5, 0x1.ep+4, 0x0p+0, 0x1.a644ff1092fd8p-23, -0x1.42ee3b5e34597p-79},
    {5, 5, 0x1.fp+5, 0x0p+0, 0x1.f2a26e2fbd12ap-29, -0x1.99e32e4744d6fp-84},
    {5, 5, 0x1.9p+6, 0x0p+0, 0x1.1fc1e9297e58dp-32, 0x1.d6b3c8ddde489p-86},
    {5, 5, 0x1.f4p+8, 0x0p+0, 0x1.5159c276d5cbfp-45, -0x1.01fd46c2d0467p-99},
    {5, 5, 0x1.388p+13, 0x0p+0, 0x1.8b7da8279ec61p-69, 0x1.e2df6840e9dd7p-123},
    {5, 5, 0x1.7d784p+26, 0x0p+0, 0x1.7587d1bd333f6p-142, 0x1.ef874d78e1827p-199},
    {5, 5, 0x1.ep+5, 0x0p+0, 0x1.2a96f2c2611f7p-28, 0x1.1e721b3fb877ep-84},
    {5, 5, 0x1.72p+6, 0x0p+0, 0x1.b9d25c992fd4ap-32, -0x1.8b7058facae62p-86},
    {5, 5, 0x1.74p+6, 0x0p+0, 0x1.acea06263b59bp-32, -0x1.827dcbb0ba86ap-86},
    {5, 5, 0x1.78p+6, 0x0p+0, 0x1.9469525052ce6p-32, 0x1.fe6393ad38bfdp-88},
    {5, 5, 0x1.9p+7, 0x0p+0, 0x1.96f35482ef987p-38, -0x1.38dc7aa67adbep-93},
    {10, 10, 0x0p+0, 0x0p+0, 0x1.8618618618618p-5, 0x1.8618618618618p-59},
    {10, 10, 0x1.5798ee2308c3ap-27, 0x0p+0, 0x1.8618614a56d3fp-5, 0x1.f58cde8c14bd2p-60},
    {10, 10, 0x1.0624dd2f1a9fcp-10, 0x0p+0, 0x1.85bd3e0b5a79cp-5, 0x1.ea2d5d4fc8622p-59},
    {10, 10, 0x1.999999999999ap-4, 0x0p+0, 0x1.64111c0c24732p-5, -0x1.f06fb22513b12p-59},
    {10, 10, 0x1p+0, 0x0p+0, 0x1.3a211f5ec06bap-6, -0x1.4fa0636499bcdp-62},
    {10, 10, 0x1.4p+2, 0x0p+0, 0x1.1ee64818fad2bp-11, -0x1.c2ab5b73590ffp-69},
    {10, 10, 0x1.4p+3, 0x0p+0, 0x1.1fd7b54b1ef5bp-17, 0x1.35358bf1f6b8bp-71},
    {10, 10, 0x1.ep+4, 0x0p+0, 0x1.81436bd1893e1p-33, 0x1.47cc531fdb278p-87},
    {10, 10, 0x1.fp+5, 0x0p+0, 0x1.8225daf5a99a5p-44, 0x1.448375f936223p-99},
    {10, 10, 0x1.9p+6, 0x0p+0, 0x1.46a52f84d8883p-51, 0x1.7969d467c5744p-105},
    {10, 10, 0x1.f4p+8, 0x0p+0, 0x1.f5ed809c2b5fep-76, 0x1.c6b0b28374e45p-131},
    {10, 10, 0x1.388p+13, 0x0p+0, 0x1.81a278974860cp-121, 0x1.98803f87bbb85p-178},
    {10, 10, 0x1.7d784p+26, 0x0p+0, 0x1.0cbf856129881p-260, -0x1.da8a24ee12d4dp-315},
    {10, 10, 0x1.ep+5, 0x0p+0, 0x1.106d024fa656fp-43, -0x1.af54c0e7952f1p-98},
    {10, 10, 0x1.aap+6, 0x0p+0, 0x1.513cb8dffc73cp-52, 0x1.e68de2ce1b2d5p-106},
    {10, 10, 0x1.acp+6, 0x0p+0, 0x1.410d8f2304597p-52, -0x1.ac67af9d70cfep-106},
    {10, 10, 0x1.bp+6, 0x0p+0, 0x1.232d495844a3bp-52, 0x1.fc2b02ca3017ep-107},
    {10, 10, 0x1.9p+7, 0x0p+0, 0x1.cdf236fd92036p-62, -0x1.512295e570828p-122},
    {20, 20, 0x0p+0, 0x0p+0, 0x1.8f9c18f9c18fap-6, -0x1.f3831f3831f38p-61},
    {20, 20, 0x1.5798ee2308c3ap-27, 0x0p+0, 0x1.8f9c18b9d4bcap-6, 0x1.5075a9becaef3p-63},
    {20, 20, 0x1.0624dd2f1a9fcp-10, 0x0p+0, 0x1.8f3a9a298449p-6, 0x1.bf487dd5c983p-62},
    {20, 20, 0x1.999999999999ap-4, 0x0p+0, 0x1.6b4569989d47ap-6, -0x1.81308994fcad3p-61},
    {20, 20, 0x1p+0, 0x0p+0, 0x1.34538c325bf93p-7, 0x1.da88f2b7463f5p-62},
    {20, 20, 0x1.4p+2, 0x0p+0, 0x1.bf5b7c2b4bd13p-13, 0x1.b5a2cbb06654bp-68},
    {20, 20, 0x1.4p+3, 0x0p+0, 0x1.0e3359a6cc8a9p-19, 0x1.d016d32c103b1p-75},
    {20, 20, 0x1.ep+4, 0x0p+0, 0x1.35d09bd455005p-43, -0x1.b8f60bede1c07p-98},
    {20, 20, 0x1.fp+5, 0x0p+0, 0x1.cc48a1d9637a1p-65, -0x1.ed83e184d2ffbp-120},
    {20, 20, 0x1.9p+6, 0x0p+0, 0x1.a249aca569e13p-79, -0x1.a8deec7deb497p-133},
    {20, 20, 0x1.f4p+8, 0x0p+0, 0x1.140ec6af4c206p-126, 0x1.af43b0fa887bp-180},
    {20, 20, 0x1.388p+13, 0x0p+0, 0x1.6c614b5caee4cp-215, 0x1.4baa1c44db597p-269},
    {20, 20, 0x1.7d784p+26, 0x0p+0, 0x1.1482fae1e7674p-487, -0x1.78431e5194288p-542},
    {20, 20, 0x1.ep+5, 0x0p+0, 0x1.c2bd0bf0a5d34p-64, 0x1.7c1dd9baaeed2p-122},
    {20, 20, 0x1.05p+7, 0x0p+0, 0x1.c8c5aee7991a6p-87, -0x1.8402bae4bff8cp-141},
    {20, 20, 0x1.06p+7, 0x0p+0, 0x1.a654e4ae4e157p-87, 0x1.abc1065a033c6p-141},
    {20, 20, 0x1.08p+7, 0x0p+0, 0x1.695e2e3fae2f2p-87, -0x1.e4e4c5ef04578p-141},
    {20, 20, 0x1.9p+7, 0x0p+0, 0x1.27c62d9882455p-99, -0x1.2e9ed65dc3ba2p-153},
    {40, 40, 0x0p+0, 0x0p+0, 0x1.948b0fcd6e9ep-7, 0x1.948b0fcd6e9ep-61},
    {40, 40, 0x1.5798ee2308c3ap-27, 0x0p+0, 0x1.948b0f8b324b2p-7, 0x1.80ff7ec8ec3bbp-64},
    {40, 40, 0x1.0624dd2f1a9fcp-10, 0x0p+0, 0x1.94260b2236d39p-7, 0x1.dea9f2e2d7ee1p-63},
    {40, 40, 0x1.999999999999ap-4, 0x0p+0, 0x1.6eee1152ad42fp-7, -0x1.b5f1ab76b340cp-61},
    {40, 40, 0x1p+0, 0x0p+0, 0x1.30fdbe50e1be2p-8, 0x1.f5cd1975240bcp-64},
    {40, 40, 0x1.4p+2, 0x0p+0, 0x1.8c85eb3d47292p-14, -0x1.c07577dbad354p-69},
    {40, 40, 0x1.4p+3, 0x0p+0, 0x1.8b88395ac1737p-21, 0x1.0eb4ec146a5b9p-75},
    {40, 40, 0x1.ep+4, 0x0p+0, 0x1.0db038626c2a2p-48, -0x1.b131e4902eb1ep-102},
    {40, 40, 0x1.fp+5, 0x0p+0, 0x1.457c29e02366fp-86, 0x1.d435bed7fcc76p-145},
    {40, 40, 0x1.9p+6, 0x0p+0, 0x1.55e40b63bdbddp-114, -0x1.d071343f95faap-168},
    {40, 40, 0x1.f4p+8, 0x0p+0, 0x1.4cfb9a3a9b5e3p-208, -0x1.1ff7f127769a9p-263},
    {40, 40, 0x1.388p+13, 0x0p+0, 0x1.444e93d1bf849p-383, -0x1.77855a1110247p-437},
    {40, 40, 0x1.7d784p+26, 0x0p+0, 0x1.23ce48a4a061bp-921, 0x1.06ff3e9700a91p-976},
    {40, 40, 0x1.ep+5, 0x0p+0, 0x1.328782bb05bcap-84, -0x1.548c46dc7dce7p-140},
    {40, 40, 0x1.2cp+7, 0x0p+0, 0x1.a78e749f4d8c3p-138, 0x1.8cfe39d2dfb94p-193},
    {40, 40, 0x1.54p+7, 0x0p+0, 0x1.54e8336797926p-145, -0x1.a144b04b7b03p-199},
    {40, 40, 0x1.56p+7, 0x0p+0, 0x1.0cd4043eb7ep-145, -0x1.f580804a24cb1p-199},
    {40, 40, 0x1.58p+7, 0x0p+0, 0x1.a890e2f539305p-146, -0x1.cfd225ca282fp-201},
    {40, 40, 0x1.9p+7, 0x0p+0, 0x1.e381b0d53123dp-155, 0x1.8b8ac089d548p-213},
    {40, 40, 0x1.2cp+8, 0x0p+0, 0x1.2b7fe910abcf5p-178, -0x1.03a6414e85182p-232},
    {0, 0, 0x1.d1a94a2p+39, 0x0p+0, 0x1.dbca19e6783p-21, 0x1.f40c17907c2fap-76},
    {1, 1, 0x1.d1a94a2p+39, 0x0p+0, 0x1.059169cba49b6p-61, 0x1.39f13767e276p-115},
    {5, 5, 0x1.d1a94a2p+39, 0x0p+0, 0x1.60ca24d29f822p-215, -0x1.2d45624d72173p-269},
    {10, 10, 0x1.d1a94a2p+39, 0x0p+0, 0x1.7694896814a9fp-400, 0x1.d7c6e1aa003d1p-455},
    {20, 20, 0x1.d1a94a2p+39, 0x0p+0, 0x1.a3aa1ccecd491p-760, -0x1.d18d886d387b4p-816},
    {0, 40, 0x1.8p+1, 0x0p+0, 0x1.023951b248d32p-1, 0x1.de2d83d7ab159p-56},
    {1, 40, 0x1.8p+1, 0x0p+0, 0x1.364f8131f82dfp-4, 0x1.44192ce598ce4p-60},
    {2, 40, 0x1.8p+1, 0x0p+0, 0x1.e4ab5374f7584p-6, -0x1.a94e70f036bb9p-62},
    {3, 40, 0x1.8p+1, 0x0p+0, 0x1.0bf06bf27fc5ep-6, 0x1.45af75c9c52d9p-60},
    {4, 40, 0x1.8p+1, 0x0p+0, 0x1.61499e028d712p-7, 0x1.be5cb04785276p-62},
    {5, 40, 0x1.8p+1, 0x0p+0, 0x1.02070f25e2227p-7, -0x1.93f5c250209cfp-62},
    {6, 40, 0x1.8p+1, 0x0p+0, 0x1.924b2679ae6fbp-8, -0x1.c0c359a3a4227p-62},
    {7, 40, 0x1.8p+1, 0x0p+0, 0x1.47d417a115e36p-8, -0x1.50fac491429abp-63},
    {8, 40, 0x1.8p+1, 0x0p+0, 0x1.13c37f56d2a9ep-8, -0x1.d6ba4070fb996p-62},
    {9, 40, 0x1.8p+1, 0x0p+0, 0x1.db0baf7436fabp-9, -0x1.792102a1b7bfcp-63},
    {10, 40, 0x1.8p+1, 0x0p+0, 0x1.a0b23422e5fcap-9, 0x1.e58119bcd2e16p-64},
    {11, 40, 0x1.8p+1, 0x0p+0, 0x1.72d23f025cd72p-9, -0x1.115fa86c5fa5ap-63},
    {12, 40, 0x1.8p+1, 0x0p+0, 0x1.4dddcf669bc62p-9, -0x1.ebc11703a8014p-65},
    {13, 40, 0x1.8p+1, 0x0p+0, 0x1.2f7ebe091647p-9, 0x1.9cbff2900af95p-63},
    {14, 40, 0x1.8p+1, 0x0p+0, 0x1.161cdfb11c228p-9, -0x1.21a1d1ee9f4e1p-63},
    {15, 40, 0x1.8p+1, 0x0p+0, 0x1.0098c1b595343p-9, 0x1.9f8b3d0fb0029p-64},
    {16, 40, 0x1.8p+1, 0x0p+0, 0x1.dc44e2ba20368p-10, -0x1.b85e6f71e952ep-64},
    {17, 40, 0x1.8p+1, 0x0p+0, 0x1.bc3ff01020f15p-10, 0x1.c3f5701fdb583p-64},
    {18, 40, 0x1.8p+1, 0x0p+0, 0x1.a03a096e85459p-10, -0x1.e6587379dccb5p-66},
    {19, 40, 0x1.8p+1, 0x0p+0, 0x1.87804b39faf2bp-10, -0x1.b3cb879ed5c43p-64},
    {20, 40, 0x1.8p+1, 0x0p+0, 0x1.7186fa094eef1p-10, -0x1.d6ae1c760edb8p-64},
    {21, 40, 0x1.8p+1, 0x0p+0, 0x1.5ddf68500b272p-10, 0x1.5358cfd74788p-65},
    {22, 40, 0x1.8p+1, 0x0p+0, 0x1.4c30d1f8bfb39p-10, -0x1.5b5a422a36636p-64},
    {23, 40, 0x1.8p+1, 0x0p+0, 0x1.3c3337da0d885p-10, -0x1.e650365472933p-65},
    {24, 40, 0x1.8p+1, 0x0p+0, 0x1.2dab9be72f1c1p-10, 0x1.cfb55673ccd33p-66},
    {25, 40, 0x1.8p+1, 0x0p+0, 0x1.206934f070805p-10, -0x1.a26e69af7cc39p-66},
    {26, 40, 0x1.8p+1, 0x0p+0, 0x1.1443530c2c085p-10, 0x1.c0d2347d75806p-64},
    {27, 40, 0x1.8p+1, 0x0p+0, 0x1.0917c3fbf4ba1p-10, 0x1.6d25f42283c62p-65},
    {28, 40, 0x1.8p+1, 0x0p+0, 0x1.fd932b2c10dedp-11, 0x1.b9007ac23fafcp-66},
    {29, 40, 0x1.8p+1, 0x0p+0, 0x1.ea803c437fd05p-11, 0x1.4577e27ed7858p-66},
    {30, 40, 0x1.8p+1, 0x0p+0, 0x1.d8cc72b89db6ap-11, 0x1.5edc6e69b63afp-65},
    {31, 40, 0x1.8p+1, 0x0p+0, 0x1.c8535b20784c6p-11, 0x1.8c4032b33d079p-67},
    {32, 40, 0x1.8p+1, 0x0p+0, 0x1.b8f55ef5cead8p-11, -0x1.7bddd0c4c28c4p-65},
    {33, 40, 0x1.8p+1, 0x0p+0, 0x1.aa96fc3273e2dp-11, -0x1.27a558bb4ebebp-67},
    {34, 40, 0x1.8p+1, 0x0p+0, 0x1.9d20225442f03p-11, -0x1.700942e6293f2p-65},
    {35, 40, 0x1.8p+1, 0x0p+0, 0x1.907bace9e1556p-11, -0x1.470d7321d15e6p-69},
    {36, 40, 0x1.8p+1, 0x0p+0, 0x1.8496f59b1f531p-11, 0x1.6613129dd33aep-68},
    {37, 40, 0x1.8p+1, 0x0p+0, 0x1.7961790031fe2p-11, -0x1.6b73fee091815p-65},
    {38, 40, 0x1.8p+1, 0x0p+0, 0x1.6ecc8aa35073cp-11, 0x1.699f705b44df5p-66},
    {39, 40, 0x1.8p+1, 0x0p+0, 0x1.64cb1550bd591p-11, 0x1.b371763219068p-66},
    {40, 40, 0x1.8p+1, 0x0p+0, 0x1.5b5165729ca05p-11, -0x1.656d8445cd556p-67},
    {0, 40, 0x1.2cp+7, 0x0p+0, 0x1.28631745e02fcp-4, 0x1.ee6935ae970fdp-59},
    {1, 40, 0x1.2cp+7, 0x0p+0, 0x1.f9d57d0d70f56p-13, -0x1.04c4f0e94f4ebp-67},
    {2, 40, 0x1.2cp+7, 0x0p+0, 0x1.43bbd52752889p-19, -0x1.9fb46791095a8p-74},
    {3, 40, 0x1.2cp+7, 0x0p+0, 0x1.5950e35d24d5fp-25, -0x1.21f9d0d5e2dafp-79},
    {4, 40, 0x1.2cp+7, 0x0p+0, 0x1.01d5ff192c921p-30, 0x1.66dcdc9e769dcp-85},
    {5, 40, 0x1.2cp+7, 0x0p+0, 0x1.ef0b836388c69p-36, -0x1.5fcfd00bb716ap-90},
    {6, 40, 0x1.2cp+7, 0x0p+0, 0x1.226d2788e66dap-40, 0x1.a5a8377098006p-94},
    {7, 40, 0x1.2cp+7, 0x0p+0, 0x1.92b97e806512fp-45, -0x1.15db8f34f7767p-100},
    {8, 40, 0x1.2cp+7, 0x0p+0, 0x1.422dfecd1da8cp-49, -0x1.bc927ebb258a4p-105},
    {9, 40, 0x1.2cp+7, 0x0p+0, 0x1.241c0c9102ff6p-53, 0x1.34d48df0e302dp-107},
    {10, 40, 0x1.2cp+7, 0x0p+0, 0x1.28011dccf8cc3p-57, -0x1.c62a35dd24843p-115},
    {11, 40, 0x1.2cp+7, 0x0p+0, 0x1.4b865ed116a74p-61, -0x1.fcaa27d8f5b2dp-119},
    {12, 40, 0x1.2cp+7, 0x0p+0, 0x1.96aba7823044ap-65, -0x1.761c541b19ed4p-124},
    {13, 40, 0x1.2cp+7, 0x0p+0, 0x1.0f1d1a56cad87p-68, -0x1.5d209715e5dfap-122},
    {14, 40, 0x1.2cp+7, 0x0p+0, 0x1.86675920d22d6p-72, 0x1.8e606e1de82eap-126},
    {15, 40, 0x1.2cp+7, 0x0p+0, 0x1.2de985c77629fp-75, -0x1.0a0afdff4bac4p-132},
    {16, 40, 0x1.2cp+7, 0x0p+0, 0x1.f329580fbff37p-79, -0x1.8c50c7441effcp-133},
    {17, 40, 0x1.2cp+7, 0x0p+0, 0x1.b7431a4b4cc1cp-82, -0x1.aead7c2777707p-136},
    {18, 40, 0x1.2cp+7, 0x0p+0, 0x1.99fa5cced02c4p-85, 0x1.a13bf285d4ca4p-139},
    {19, 40, 0x1.2cp+7, 0x0p+0, 0x1.9482f895713ccp-88, 0x1.d60b1d961501bp-146},
    {20, 40, 0x1.2cp+7, 0x0p+0, 0x1.a4b12b7cb334fp-91, 0x1.1e0d214adc807p-147},
    {21, 40, 0x1.2cp+7, 0x0p+0, 0x1.cbf4e7ddac0a2p-94, -0x1.d3f22bce864a2p-148},
    {22, 40, 0x1.2cp+7, 0x0p+0, 0x1.07b55f63c9093p-96, 0x1.d9c4c3873d0ep-151},
    {23, 40, 0x1.2cp+7, 0x0p+0, 0x1.3c733f448ad7dp-99, 0x1.e90fa88457d53p-153},
    {24, 40, 0x1.2cp+7, 0x0p+0, 0x1.8c9e18aea730ap-102, 0x1.f7bae0dc7bbcbp-156},
    {25, 40, 0x1.2cp+7, 0x0p+0, 0x1.031f9c128889ap-104, -0x1.7cdea71e07e7bp-158},
    {26, 40, 0x1.2cp+7, 0x0p+0, 0x1.60686ddbc3ee5p-107, 0x1.a818df47cc4ap-161},
    {27, 40, 0x1.2cp+7, 0x0p+0, 0x1.f211e2f255c4ep-110, 0x1.ea29fab764fecp-164},
    {28, 40, 0x1.2cp+7, 0x0p+0, 0x1.6d4051181cc3ap-112, -0x1.cbbf14f0fa342p-166},
    {29, 40, 0x1.2cp+7, 0x0p+0, 0x1.159747df2019cp-114, 0x1.83df6af6efecep-168},
    {30, 40, 0x1.2cp+7, 0x0p+0, 0x1.b4be3a76f1a6ep-117, -0x1.fd51fb8c8d582p-171},
    {31, 40, 0x1.2cp+7, 0x0p+0, 0x1.6337bb7f76097p-119, -0x1.fdd20a08809d1p-173},
    {32, 40, 0x1.2cp+7, 0x0p+0, 0x1.2a6203e5f282dp-121, -0x1.fe2b501b9f3c9p-175},
    {33, 40, 0x1.2cp+7, 0x0p+0, 0x1.0299369416716p-123, -0x1.fe69cdf5ce46ep-177},
    {34, 40, 0x1.2cp+7, 0x0p+0, 0x1.ce07803bc8864p-126, -0x1.26b419fdb4cdap-181},
    {35, 40, 0x1.2cp+7, 0x0p+0, 0x1.a911240e0a67p-128, 0x1.63f4d552f9782p-182},
    {36, 40, 0x1.2cp+7, 0x0p+0, 0x1.92658f5bcc686p-130, -0x1.59b1d31106d3cp-184},
    {37, 40, 0x1.2cp+7, 0x0p+0, 0x1.87aa881f52e74p-132, 0x1.c76acf9341de8p-186},
    {38, 40, 0x1.2cp+7, 0x0p+0, 0x1.87aa881f52e74p-134, 0x1.c76acf93378d6p-188},
    {39, 40, 0x1.2cp+7, 0x0p+0, 0x1.921c4e4ff220ap-136, 0x1.4b07425620d54p-190},
    {40, 40, 0x1.2cp+7, 0x0p+0, 0x1.a78e749f4d8c3p-138, 0x1.8cfe39d2dfb94p-193},
    {0, 40, 0x1.57p+7, 0x0p+0, 0x1.152fdde86e7f8p-4, -0x1.1d5ec9a7d0b64p-59},
    {1, 40, 0x1.57p+7, 0x0p+0, 0x1.9dc2999ca1f4dp-13, -0x1.555c63c12b12ep-67},
    {2, 40, 0x1.57p+7, 0x0p+0, 0x1.cf37e6ef8ac5fp-20, -0x1.b3eef5bf719c6p-75},
    {3, 40, 0x1.57p+7, 0x0p+0, 0x1.b028363cc621ep-26, 0x1.b92886f3d4b38p-81},
    {4, 40, 0x1.57p+7, 0x0p+0, 0x1.1a399b9567452p-31, 0x1.b49f84e1e769ap-85},
    {5, 40, 0x1.57p+7, 0x0p+0, 0x1.d9f0c9902a102p-37, -0x1.50c0aeab3cef5p-92},
    {6, 40, 0x1.57p+7, 0x0p+0, 0x1.e660576f60287p-42, -0x1.0f5035cd0b1d8p-96},
    {7, 40, 0x1.57p+7, 0x0p+0, 0x1.26f206bf6f4d8p-46, 0x1.9360c0c770838p-103},
    {8, 40, 0x1.57p+7, 0x0p+0, 0x1.9cc068f9fc09fp-51, 0x1.5d8b212efb7e9p-108},
    {9, 40, 0x1.57p+7, 0x0p+0, 0x1.47502f6bedee8p-55, 0x1.a931f0cbb98c8p-111},
    {10, 40, 0x1.57p+7, 0x0p+0, 0x1.2218cb3e12518p-59, 0x1.64edf52ae6affp-113},
    {11, 40, 0x1.57p+7, 0x0p+0, 0x1.1c2d2f959f018p-63, -0x1.2fcfc1a17ff5bp-118},
    {12, 40, 0x1.57p+7, 0x0p+0, 0x1.30e39acbd0a8dp-67, -0x1.e26af8aa3a31bp-121},
    {13, 40, 0x1.57p+7, 0x0p+0, 0x1.638e478d67c41p-71, 0x1.73d9d44f20e4ap-125},
    {14, 40, 0x1.57p+7, 0x0p+0, 0x1.bfd04e2d3ec5bp-75, 0x1.1e39e851bf721p-129},
    {15, 40, 0x1.57p+7, 0x0p+0, 0x1.2ee4f6ee170d9p-78, -0x1.25daefdb2c109p-136},
    {16, 40, 0x1.57p+7, 0x0p+0, 0x1.b601354f5653dp-82, -0x1.f4ee1aefa3f41p-137},
    {17, 40, 0x1.57p+7, 0x0p+0, 0x1.511f87d196c85p-85, 0x1.5b9570c859293p-139},
    {18, 40, 0x1.57p+7, 0x0p+0, 0x1.1333dc9631f1ep-88, 0x1.ecb8afa8c62c1p-142},
    {19, 40, 0x1.57p+7, 0x0p+0, 0x1.dafc374f5b6d4p-92, 0x1.50eb2ab35787p-146},
    {20, 40, 0x1.57p+7, 0x0p+0, 0x1.b00e7877f3a15p-95, 0x1.e8943bbd416fap-149},
    {21, 40, 0x1.57p+7, 0x0p+0, 0x1.9d2973f255329p-98, -0x1.3df41d7352f71p-152},
    {22, 40, 0x1.57p+7, 0x0p+0, 0x1.9e5dd194408c4p-101, 0x1.9a7eb42cfade9p-158},
    {23, 40, 0x1.57p+7, 0x0p+0, 0x1.b2e751e3ff151p-104, 0x1.00fb2e87b2868p-159},
    {24, 40, 0x1.57p+7, 0x0p+0, 0x1.dcbee19b250eep-107, 0x1.9d105ccd79cffp-162},
    {25, 40, 0x1.57p+7, 0x0p+0, 0x1.106d1334152d1p-109, 0x1.084dd15f476p-163},
    {26, 40, 0x1.57p+7, 0x0p+0, 0x1.440d504fdd7b1p-112, -0x1.eea8a8e8f9777p-166},
    {27, 40, 0x1.57p+7, 0x0p+0, 0x1.9093d0fdf7a94p-115, 0x1.6a8ebf0609615p-172},
    {28, 40, 0x1.57p+7, 0x0p+0, 0x1.00ee1c109bdd4p-117, 0x1.11162499f88c4p-172},
    {29, 40, 0x1.57p+7, 0x0p+0, 0x1.5593219436f4ep-120, 0x1.0f16edc99d017p-174},
    {30, 40, 0x1.57p+7, 0x0p+0, 0x1.d609e80ce3e1dp-123, -0x1.a81036ea8fb07p-177},
    {31, 40, 0x1.57p+7, 0x0p+0, 0x1.4e5f1dfbbc3b2p-125, -0x1.7870a1b931efdp-180},
    {32, 40, 0x1.57p+7, 0x0p+0, 0x1.eb524b6772ap-128, 0x1.ce64c6d9a1066p-185},
    {33, 40, 0x1.57p+7, 0x0p+0, 0x1.746e25c09b8d7p-130, -0x1.bc1ebdd48915fp-190},
    {34, 40, 0x1.57p+7, 0x0p+0, 0x1.22febd37b4807p-132, -0x1.d699615ea8aa4p-187},
    {35, 40, 0x1.57p+7, 0x0p+0, 0x1.d44e93c75cb3dp-135, -0x1.941ef041d7399p-191},
    {36, 40, 0x1.57p+7, 0x0p+0, 0x1.83c0b018c1302p-137, -0x1.667da0ddb2f34p-193},
    {37, 40, 0x1.57p+7, 0x0p+0, 0x1.4a19372044eep-139, 0x1.58f5db7260dadp-196},
    {38, 40, 0x1.57p+7, 0x0p+0, 0x1.20b7445de7343p-141, -0x1.508f476ed3af5p-196},
    {39, 40, 0x1.57p+7, 0x0p+0, 0x1.03414d10671f3p-143, -0x1.046bc2c18f106p-198},
    {40, 40, 0x1.57p+7, 0x0p+0, 0x1.ddb1ca734ecd4p-146, -0x1.5b658467afd66p-200},
    {0, 40, 0x1.6666666666666p-1, 0x1.8p-56, 0x1.9df32993490cfp-1, -0x1.90a2497addd04p-56},
    {8, 40, 0x1.6666666666666p-1, 0x1.8p-56, 0x1.022de4d87dfcap-5, -0x1.295f3df94d779p-59},
    {16, 40, 0x1.6666666666666p-1, 0x1.8p-56, 0x1.00cbc587606efp-6, -0x1.fd743b4edf5cep-62},
    {24, 40, 0x1.6666666666666p-1, 0x1.8p-56, 0x1.55726a21e99a2p-7, -0x1.c50c1f52ece9fp-62},
    {32, 40, 0x1.6666666666666p-1, 0x1.8p-56, 0x1.ff5bd62cc921ep-8, 0x1.0c6bf850d3be9p-62},
    {40, 40, 0x1.6666666666666p-1, 0x1.8p-56, 0x1.98abbf86127dp-8, -0x1.afcbafc0a846fp-62},
};

static void test_boys(void)
{
    double worst = 0.0;
    int status_ok = 1;
    const size_t n = sizeof(t_boys) / sizeof(t_boys[0]);
    for (size_t i = 0; i < n; ++i) {
        aim_dd F[AIM_DD_BOYS_NMAX + 1];
        if (aim_dd_boys(t_boys[i].nmax, t_dd(t_boys[i].T_hi, t_boys[i].T_lo), F) != AIM_OK) {
            status_ok = 0;
            continue;
        }
        const double e = t_rel(F[t_boys[i].n], t_dd(t_boys[i].F_hi, t_boys[i].F_lo));
        if (e > worst) worst = e;
    }
    printf("      (%zu reference values F_n(T), n = 0 .. 40, T = 0 .. 1e12, including both sides of every switch)\n", n);
    t_pass("aim_dd_boys returns AIM_OK on the whole table", status_ok);
    t_bound("F_n(T) against the reference table", worst, 1e-28);
    /* (2n + 1) F_n = 2 T F_{n+1} + exp(-T) from one call with n_max = 40 */
    static const double Ts[] = {0.0, 1e-8, 1e-3, 0.1, 1.0, 5.0, 10.0, 30.0, 62.0, 100.0, 500.0, 1e4, 1e8, 74.0, 79.0, 93.0, 107.0,
                                131.0, 150.0, 171.0, 171.5, 172.0, 3.0, 12.5, 45.0, 61.5, 70.0, 90.0, 120.0, 160.0};
    double w_id = 0.0, w_zero = 0.0;
    int mono_ok = 1;
    for (size_t it = 0; it < sizeof(Ts) / sizeof(Ts[0]) + 400; ++it) {
        aim_dd T;
        if (it < sizeof(Ts) / sizeof(Ts[0])) T = t_dd(Ts[it], 0.0);
        else {
            T = t_dd(pow(10.0, -9.0 + 17.0 * t_rnd01()), 0.0);
            T.lo = ldexp(t_rnd01() - 0.5, -54) * T.hi;
            aim_dd_two_sum(T.hi, T.lo, &T.hi, &T.lo);
        }
        aim_dd F[AIM_DD_BOYS_NMAX + 1];
        if (aim_dd_boys(AIM_DD_BOYS_NMAX, T, F) != AIM_OK) {
            mono_ok = 0;
            continue;
        }
        const aim_dd em = aim_dd_exp(aim_dd_neg(T));
        for (int k = 0; k < AIM_DD_BOYS_NMAX; ++k) {
            const aim_dd lhs = aim_dd_mul_d(F[k], (double)(2 * k + 1));
            const aim_dd rhs = aim_dd_add(aim_dd_mul(aim_dd_mul_d(T, 2.0), F[k + 1]), em);
            if (lhs.hi > 1e-250) {
                const double e = t_rel(rhs, lhs);
                if (e > w_id) w_id = e;
            }
            if (!(F[k + 1].hi <= F[k].hi) || !(F[k].hi >= 0.0)) mono_ok = 0;
        }
        if (T.hi == 0.0)
            for (int k = 0; k <= AIM_DD_BOYS_NMAX; ++k) {
                const double e = t_rel(F[k], aim_dd_div(t_dd(1.0, 0.0), t_dd((double)(2 * k + 1), 0.0)));
                if (e > w_zero) w_zero = e;
            }
    }
    t_bound("(2n + 1) F_n = 2 T F_{n+1} + exp(-T), n = 0 .. 39, 430 values of T", w_id, 1e-28);
    t_bound("F_n(0) = 1/(2n + 1)", w_zero, 4e-31);
    t_pass("F_n(T) is positive and decreases with n", mono_ok);
    /* argument checks */
    aim_dd F[AIM_DD_BOYS_NMAX + 1];
    int ok = 1;
    T_CHECK(ok, aim_dd_boys(AIM_DD_BOYS_NMAX + 1, t_dd(1.0, 0.0), F) == AIM_ERR_ARG);
    T_CHECK(ok, aim_dd_boys(-1, t_dd(1.0, 0.0), F) == AIM_ERR_ARG);
    T_CHECK(ok, aim_dd_boys(3, t_dd(1.0, 0.0), NULL) == AIM_ERR_ARG);
    T_CHECK(ok, aim_dd_boys(3, t_dd(-1.0, 0.0), F) == AIM_ERR_RANGE);
    T_CHECK(ok, aim_dd_boys(3, t_dd(NAN, 0.0), F) == AIM_ERR_RANGE);
    T_CHECK(ok, aim_dd_boys(3, t_dd(INFINITY, 0.0), F) == AIM_ERR_RANGE);
    T_CHECK(ok, aim_dd_boys(3, t_dd(1.0, INFINITY), F) == AIM_ERR_RANGE);
    t_pass("aim_dd_boys refuses n_max out of range, NULL, negative and non-finite T with ARG / RANGE", ok);
}

/* ---- 5. pair_radial ----------------------------------------------------------------------------------------------- */
typedef struct {
    int kind, idx; /* 0: rc, 1: rk; index in the tetrahedral layout */
    double hi, lo, scale; /* reference value and the largest |entry| of its total order */
} t_pair_ent;

typedef struct {
    double p_hi, p_lo, P_hi[3], P_lo[3], x[3];
    int lc, lk, nent;
    const t_pair_ent *ent;
} t_pair_case;

static const t_pair_ent t_pair_ent_00[] = {
    {0, 0, 0x1.3a28c59d5433bp+7, -0x1.3264d939022a1p-48, 0x1.3a28c59d5433bp+7},
    {0, 3, -0x0p+0, 0x0p+0, 0x0p+0},
    {0, 9, -0x1.0c152382d7366p+2, 0x1.ee6913347c2a6p-52, 0x1.0c152382d7366p+2},
    {0, 19, 0x0p+0, 0x0p+0, 0x0p+0},
    {0, 17, 0x0p+0, 0x0p+0, 0x0p+0},
    {1, 0, 0x1.eadfb4c5d390cp+11, -0x1.cee55afd720e5p-44, 0x1.eadfb4c5d390cp+11},
    {1, 3, 0x0p+0, 0x0p+0, 0x0p+0},
    {1, 9, 0x1.a2e1077c7044ep+6, 0x1.de676f2f53e3fp-48, 0x1.a2e1077c7044ep+6},
    {1, 19, -0x0p+0, 0x0p+0, 0x0p+0},
    {1, 34, -0x1.41b2f769cf0ep+2, -0x1.c3d09eb53c671p-53, 0x1.41b2f769cf0ep+2},
    {1, 27, 0x0p+0, 0x0p+0, 0x1.41b2f769cf0ep+2},
};
static const t_pair_ent t_pair_ent_01[] = {
    {0, 0, 0x1.3ce36e7e3f229p+6, 0x1.2c7a0922e4f7bp-48, 0x1.3ce36e7e3f229p+6},
    {0, 1, -0x1.07d4eec48079cp+3, -0x1.048497ed5aae4p-52, 0x1.07d4eec48079cp+3},
    {0, 4, 0x1.4745289f53944p+0, 0x1.4b07184de25e3p-55, 0x1.4745289f53944p+0},
    {0, 5, 0x0p+0, 0x0p+0, 0x1.4745289f53944p+0},
};
static const t_pair_ent t_pair_ent_02[] = {
    {0, 0, 0x1.4f1a6c638d03fp+4, 0x1.d58e6b26ab51ap-52, 0x1.4f1a6c638d03fp+4},
    {0, 3, 0x1.ae8772a77fdf2p-38, 0x1.a0ff80ba43508p-92, 0x1.ae8772a77fdf2p-38},
    {0, 9, -0x1.0c152382d7366p+2, 0x1.ee6913a353aeap-52, 0x1.0c152382d7366p+2},
    {0, 19, -0x1.d0f8af06d1c8p-38, -0x1.82230f48dfedcp-92, 0x1.d0f8af06d1c8p-38},
    {0, 34, 0x1.21877845a0bfdp+2, -0x1.85016898e4783p-53, 0x1.21877845a0bfdp+2},
    {0, 55, 0x1.f22f04abe0c4p-37, 0x1.4662034afbe33p-93, 0x1.f22f04abe0c4p-37},
    {0, 41, 0x0p+0, 0x0p+0, 0x1.f22f04abe0c4p-37},
    {1, 0, 0x1.1740afa84ad8ap+6, 0x1.c54dd942129fdp-50, 0x1.1740afa84ad8ap+6},
    {1, 3, -0x1.66c634e0ea8f5p-36, 0x1.7ff11a8dd9b93p-92, 0x1.66c634e0ea8f5p-36},
    {1, 9, 0x1.becde5da115a9p+3, 0x1.f1da23a6fdc8cp-51, 0x1.becde5da115a9p+3},
    {1, 19, 0x1.025144cae652bp-37, 0x1.6b30d043b958dp-94, 0x1.025144cae652bp-37},
    {1, 34, -0x1.41b2f769cf0ep+2, -0x1.c3d09d8c8be45p-53, 0x1.41b2f769cf0ep+2},
    {1, 55, -0x1.4c1f587295d8p-37, -0x1.13cfe65790053p-91, 0x1.4c1f587295d8p-37},
    {1, 83, 0x1.9d9cf4f5c112p+2, 0x1.d6bb3935b6f89p-57, 0x1.9d9cf4f5c112p+2},
    {1, 60, 0x0p+0, 0x0p+0, 0x1.9d9cf4f5c112p+2},
};
static const t_pair_ent t_pair_ent_03[] = {
    {0, 0, 0x1.1eb8f4d34badcp+4, 0x1.a209842d9608fp-51, 0x1.1eb8f4d34badcp+4},
    {0, 3, -0x1.d76378f181c68p+1, -0x1.2c41946cf48b9p-53, 0x1.d76378f181c68p+1},
    {0, 7, -0x1.801d233415085p+1, -0x1.183865ce5954p-57, 0x1.801d233415085p+1},
    {0, 19, 0x1.83c3c1acc2fccp+1, 0x1.d4675fdfe5683p-56, 0x1.83c3c1acc2fccp+1},
    {0, 30, 0x1.6ebc571fdb95bp+1, 0x1.032a6e7b633cep-54, 0x1.6ebc571fdb95bp+1},
    {0, 27, -0x1.9117e7fc15e22p-3, 0x1.172253071365dp-57, 0x1.6ebc571fdb95bp+1},
    {1, 0, 0x1.439f80ecda3aap+6, 0x1.abbc003a3f3d7p-48, 0x1.439f80ecda3aap+6},
    {1, 3, 0x1.de40c8b9914d8p+3, 0x1.54c8aeeec72b8p-51, 0x1.de40c8b9914d8p+3},
    {1, 7, 0x1.91312179d70edp+3, -0x1.60b85b27af842p-51, 0x1.91312179d70edp+3},
    {1, 19, -0x1.1156d5047444bp+2, 0x1.ba4cea906e1abp-52, 0x1.1156d5047444bp+2},
    {1, 30, -0x1.ec4b545301092p+1, -0x1.07f7e7863c1ep-55, 0x1.ec4b545301092p+1},
    {1, 55, 0x1.0aeb159ed7882p+2, 0x1.42bbe7e2c4f4p-53, 0x1.0aeb159ed7882p+2},
    {1, 41, -0x1.49918898aabcap-2, 0x1.0f9ae6120e27p-56, 0x1.0aeb159ed7882p+2},
};
static const t_pair_ent t_pair_ent_04[] = {
    {0, 0, 0x1.921fb54442d18p+2, 0x1.1a62633145c07p-52, 0x1.921fb54442d18p+2},
    {0, 3, -0x0p+0, 0x0p+0, 0x0p+0},
    {0, 9, -0x1.0c152382d7366p+2, 0x1.ee6913347c2a6p-52, 0x1.0c152382d7366p+2},
    {0, 19, 0x0p+0, 0x0p+0, 0x0p+0},
    {0, 34, 0x1.e28c731eb695p+3, 0x1.52dc7707ed4d5p-51, 0x1.e28c731eb695p+3},
    {0, 55, -0x0p+0, 0x0p+0, 0x0p+0},
    {0, 83, -0x1.aed8d47ffe72cp+6, -0x1.2e8dfc903872cp-48, 0x1.aed8d47ffe72cp+6},
    {0, 119, 0x0p+0, 0x0p+0, 0x0p+0},
    {0, 164, 0x1.25371ed71b637p+10, 0x1.19e897f4c18d3p-47, 0x1.25371ed71b637p+10},
    {0, 219, -0x0p+0, 0x0p+0, 0x0p+0},
    {0, 212, -0x0p+0, 0x0p+0, 0x0p+0},
    {1, 0, 0x1.921fb54442d18p+2, 0x1.1a62633145c07p-52, 0x1.921fb54442d18p+2},
    {1, 3, 0x0p+0, 0x0p+0, 0x0p+0},
    {1, 9, 0x1.0c152382d7366p+2, -0x1.ee6913347c2a6p-52, 0x1.0c152382d7366p+2},
    {1, 19, -0x0p+0, 0x0p+0, 0x0p+0},
    {1, 34, -0x1.41b2f769cf0ep+2, -0x1.c3d09eb53c671p-53, 0x1.41b2f769cf0ep+2},
    {1, 55, 0x0p+0, 0x0p+0, 0x0p+0},
    {1, 83, 0x1.58ad76cccb8fp+4, 0x1.e41660e6c0b7ap-51, 0x1.58ad76cccb8fp+4},
    {1, 119, -0x0p+0, 0x0p+0, 0x0p+0},
    {1, 164, -0x1.4f1a6c638d03fp+7, 0x1.a80d60066cd3ep-49, 0x1.4f1a6c638d03fp+7},
    {1, 219, 0x0p+0, 0x0p+0, 0x0p+0},
    {1, 285, 0x1.dfce8f8e89e89p+10, -0x1.97ca9b1992978p-44, 0x1.dfce8f8e89e89p+10},
    {1, 272, 0x0p+0, 0x0p+0, 0x1.dfce8f8e89e89p+10},
};
static const t_pair_ent t_pair_ent_05[] = {
    {0, 0, 0x1.921fb54442d18p+2, 0x1.1a626308c344bp-52, 0x1.921fb54442d18p+2},
    {0, 1, -0x1.26c0dde3438f9p-38, 0x1.e859178b0f8d2p-92, 0x1.26c0dde3438f9p-38},
    {0, 9, -0x1.0c152382d7366p+2, 0x1.ee69136518beep-52, 0x1.0c152382d7366p+2},
    {0, 10, 0x1.09472e1956679p-36, 0x1.15496aa04e474p-90, 0x1.09472e1956679p-36},
    {0, 34, 0x1.e28c731eb695p+3, 0x1.52dc769fc2584p-51, 0x1.e28c731eb695p+3},
    {0, 35, -0x1.d9b5f6e41a4b4p-34, 0x1.0d8543b1f5b0dp-92, 0x1.d9b5f6e41a4b4p-34},
    {0, 83, -0x1.aed8d47ffe72cp+6, -0x1.2e8dfc2af23d6p-48, 0x1.aed8d47ffe72cp+6},
    {0, 84, 0x1.4262f2b091e5p-30, -0x1.6c42e4e993717p-85, 0x1.4262f2b091e5p-30},
    {0, 164, 0x1.25371ed71b637p+10, 0x1.19e895b0bb15cp-47, 0x1.25371ed71b637p+10},
    {0, 165, -0x1.28bdfc79cc1b8p-26, -0x1.289f09a631a6ap-84, 0x1.28bdfc79cc1b8p-26},
    {0, 212, -0x0p+0, 0x0p+0, 0x1.28bdfc79cc1b8p-26},
    {1, 0, 0x1.921fb54442d18p+2, 0x1.1a626359c83c3p-52, 0x1.921fb54442d18p+2},
    {1, 1, 0x1.26c0dde3438f9p-38, -0x1.e85917676dc78p-92, 0x1.26c0dde3438f9p-38},
    {1, 9, 0x1.0c152382d7366p+2, -0x1.ee691344b05bep-52, 0x1.0c152382d7366p+2},
    {1, 10, -0x1.61b43d771ddf7p-38, -0x1.c61e3b34f7951p-96, 0x1.61b43d771ddf7p-38},
    {1, 34, -0x1.41b2f769cf0ep+2, -0x1.c3d09e61e6d64p-53, 0x1.41b2f769cf0ep+2},
    {1, 35, 0x1.7af7f8b67b6f6p-36, 0x1.8c1fbcd8e377fp-90, 0x1.7af7f8b67b6f6p-36},
    {1, 83, 0x1.58ad76cccb8fp+4, 0x1.e416607302c3cp-51, 0x1.58ad76cccb8fp+4},
    {1, 84, -0x1.7071155c14737p-33, 0x1.626f5dff97c75p-87, 0x1.7071155c14737p-33},
    {1, 164, -0x1.4f1a6c638d03fp+7, 0x1.a80d610836d02p-49, 0x1.4f1a6c638d03fp+7},
    {1, 165, 0x1.07c5523360187p-29, 0x1.0483733383712p-84, 0x1.07c5523360187p-29},
    {1, 285, 0x1.dfce8f8e89e89p+10, -0x1.97ca9b7df62c3p-44, 0x1.dfce8f8e89e89p+10},
    {1, 272, 0x0p+0, 0x0p+0, 0x1.dfce8f8e89e89p+10},
};
static const t_pair_ent t_pair_ent_06[] = {
    {0, 0, 0x1.3e402f59b7d8bp+1, 0x1.116a8e5b0f24ap-54, 0x1.3e402f59b7d8bp+1},
    {0, 3, 0x1.bfb037a1b4f08p-1, 0x1.67fd581b1617cp-55, 0x1.bfb037a1b4f08p-1},
    {0, 6, -0x1.5392c33d701c4p-1, -0x1.6776bb6afe121p-56, 0x1.5392c33d701c4p-1},
    {0, 15, -0x1.572bfcd3f8cd4p-1, 0x1.c90188067bafcp-57, 0x1.572bfcd3f8cd4p-1},
    {0, 34, -0x1.0b439947e6007p+0, 0x1.abb3e869d66bbp-54, 0x1.0b439947e6007p+0},
    {0, 55, -0x1.49058f0bda9e6p+1, -0x1.ddb7ff9ee4282p-53, 0x1.49058f0bda9e6p+1},
    {0, 76, 0x1.3a9c20ed49e62p+2, 0x1.42e5dcf95eac9p-52, 0x1.3a9c20ed49e62p+2},
    {0, 119, 0x1.7f514426caeb3p+3, -0x1.5631dcdf2385p-51, 0x1.7f514426caeb3p+3},
    {0, 164, 0x1.ee9b1e465be1dp+5, -0x1.b08bea21a8679p-51, 0x1.ee9b1e465be1dp+5},
    {0, 165, 0x1.18e7d0a3808e7p+7, 0x1.36a6a97983936p-48, 0x1.18e7d0a3808e7p+7},
    {0, 212, -0x1.3c71c3996eefep-51, 0x1.43c4c64f5569fp-105, 0x1.18e7d0a3808e7p+7},
    {1, 0, 0x1.b645a960f9e67p+3, 0x1.5e5d2c77a5a02p-52, 0x1.b645a960f9e67p+3},
    {1, 3, -0x1.00abec889207ep+2, -0x1.9a6bf72515641p-56, 0x1.00abec889207ep+2},
    {1, 7, 0x1.1ef7b13ba326ap+1, 0x1.c137604eafb7ep-54, 0x1.1ef7b13ba326ap+1},
    {1, 10, -0x1.09632f32a34fbp+0, -0x1.445f3437f91c4p-55, 0x1.09632f32a34fbp+0},
    {1, 30, -0x1.0d480c65c54fep+0, 0x1.c337f41169acbp-54, 0x1.0d480c65c54fep+0},
    {1, 35, 0x1.eb384698f4264p-1, 0x1.9acbe3847f89ap-56, 0x1.eb384698f4264p-1},
    {1, 77, 0x1.29ce359574eefp+1, 0x1.fea188ef84e9cp-54, 0x1.29ce359574eefp+1},
    {1, 119, -0x1.5e8705a24d96ap+2, -0x1.f568bb59656fbp-55, 0x1.5e8705a24d96ap+2},
    {1, 156, -0x1.663717562bddcp+3, 0x1.8f87c843f03e1p-51, 0x1.663717562bddcp+3},
    {1, 165, -0x1.d5584f80a9f8fp+4, -0x1.ff72b668a8104p-53, 0x1.d5584f80a9f8fp+4},
    {1, 285, 0x1.0b17ad23f2642p+7, 0x1.05b2280ce9dc1p-48, 0x1.0b17ad23f2642p+7},
    {1, 272, -0x1.fd037de1fbab4p+2, -0x1.f55554dc7d844p-52, 0x1.0b17ad23f2642p+7},
};
static const t_pair_ent t_pair_ent_07[] = {
    {0, 0, 0x1.581125ca5ad08p+1, -0x1.f43dcafcec21bp-57, 0x1.581125ca5ad08p+1},
    {0, 1, -0x1.90aa87a084415p+0, 0x1.0be10e3994ed5p-56, 0x1.90aa87a084415p+0},
    {0, 9, -0x1.90aa87a084415p+1, 0x1.0be10e3994ed5p-55, 0x1.90aa87a084415p+1},
    {0, 10, 0x1.0567806bcdbd2p+3, -0x1.8e39fc1e1101bp-51, 0x1.0567806bcdbd2p+3},
    {0, 34, 0x1.53984b04f8a4ep+4, -0x1.ac74d26f0dae9p-51, 0x1.53984b04f8a4ep+4},
    {0, 35, -0x1.38c32a64ab9f1p+6, 0x1.2001b465d7566p-48, 0x1.38c32a64ab9f1p+6},
    {0, 83, -0x1.2536f7be60e52p+8, 0x1.4e01991f79e1p-46, 0x1.2536f7be60e52p+8},
    {0, 60, 0x0p+0, 0x0p+0, 0x1.2536f7be60e52p+8},
    {1, 0, 0x1.d20467bb77b09p+0, 0x1.59793d6a16844p-54, 0x1.d20467bb77b09p+0},
    {1, 1, 0x1.e7cd07c473805p-1, 0x1.e2f4686795197p-55, 0x1.e7cd07c473805p-1},
    {1, 9, 0x1.e7cd07c473805p+0, 0x1.e2f4686795197p-54, 0x1.e7cd07c473805p+0},
    {1, 10, -0x1.c4cb0eb14b868p+0, 0x1.1da336f4b3c9cp-54, 0x1.c4cb0eb14b868p+0},
    {1, 34, -0x1.0567806bcdbd2p+2, 0x1.8e39fc1e1101bp-52, 0x1.0567806bcdbd2p+2},
    {1, 35, 0x1.5e13babf8fc2ap+3, -0x1.fa13c66527205p-51, 0x1.5e13babf8fc2ap+3},
    {1, 83, 0x1.068ecc0fabd1fp+5, 0x1.08e25668454f9p-50, 0x1.068ecc0fabd1fp+5},
    {1, 84, -0x1.c5322a906d0fp+6, 0x1.3468cce9e30a4p-50, 0x1.c5322a906d0fp+6},
    {1, 164, -0x1.e9c166a8f2529p+8, -0x1.51d2d3c908c62p-46, 0x1.e9c166a8f2529p+8},
    {1, 162, -0x1.17dc3aa9af0aap+6, 0x1.8e1e1beb59a8ep-50, 0x1.e9c166a8f2529p+8},
};
static const t_pair_ent t_pair_ent_08[] = {
    {0, 0, 0x1.3ebfebf0d67a2p-1, 0x1.54b36a72c5dp-55, 0x1.3ebfebf0d67a2p-1},
    {0, 3, -0x1.6f6fa2d7a998cp-3, 0x1.9538ede7f5f5dp-57, 0x1.6f6fa2d7a998cp-3},
    {0, 9, 0x1.7c56a99fe09a4p-4, 0x1.b8f50d4c92743p-59, 0x1.7c56a99fe09a4p-4},
    {0, 19, -0x1.fc2e40e9339d8p-5, 0x1.a21a4d1664b19p-59, 0x1.fc2e40e9339d8p-5},
    {0, 29, 0x1.30787344caba6p-4, -0x1.6ac9c038d68adp-63, 0x1.30787344caba6p-4},
    {0, 49, -0x1.b2837bfa9ebcdp-4, 0x1.0fdfa927c3023p-58, 0x1.b2837bfa9ebcdp-4},
    {0, 76, 0x1.4328c6f6bc1f1p-3, 0x1.797f66ffe74f7p-57, 0x1.4328c6f6bc1f1p-3},
    {0, 60, 0x1.531549b861f2ep-6, -0x1.d6f4ee8d7ef88p-60, 0x1.4328c6f6bc1f1p-3},
    {1, 0, 0x1.9865e64e4fc74p+2, 0x1.a74764085795dp-52, 0x1.9865e64e4fc74p+2},
    {1, 3, 0x1.bfd00ec6fc8ebp+0, 0x1.c741c159226bap-55, 0x1.bfd00ec6fc8ebp+0},
    {1, 7, 0x1.21396eeb7f426p-1, 0x1.476e61c47c431p-56, 0x1.21396eeb7f426p-1},
    {1, 10, -0x1.3bae395a4fb33p-3, -0x1.6cc614e752b9fp-57, 0x1.3bae395a4fb33p-3},
    {1, 22, 0x1.e217ab848302bp-4, -0x1.4136737970185p-58, 0x1.e217ab848302bp-4},
    {1, 35, 0x1.6107b41ac551cp-3, 0x1.d1b109c7fc1c6p-57, 0x1.6107b41ac551cp-3},
    {1, 58, -0x1.99a36f65b465dp-3, -0x1.47a38c33f7916p-57, 0x1.99a36f65b465dp-3},
    {1, 112, 0x1.983150c502ef7p-2, -0x1.64084f6d07e49p-60, 0x1.983150c502ef7p-2},
    {1, 157, -0x1.3d470e55ff849p-1, -0x1.0e36fe496156p-57, 0x1.3d470e55ff849p-1},
    {1, 162, -0x1.20279beea0a24p-3, -0x1.c7a3f51090c24p-58, 0x1.3d470e55ff849p-1},
};
static const t_pair_ent t_pair_ent_09[] = {
    {0, 0, 0x1.6a134849205e2p-2, -0x1.00b629962727ap-56, 0x1.6a134849205e2p-2},
    {0, 3, 0x1.a03236802b2eep-5, 0x1.50a6997d032f5p-59, 0x1.a03236802b2eep-5},
    {0, 6, -0x1.0d1a8d97224bep-6, 0x1.086ce42da9aefp-60, 0x1.0d1a8d97224bep-6},
    {0, 15, -0x1.09d418e681fb4p-7, -0x1.bd61d00c50bdep-63, 0x1.09d418e681fb4p-7},
    {0, 25, 0x1.25fd13cd4c8e4p-8, 0x1.882ac776a53ecp-63, 0x1.25fd13cd4c8e4p-8},
    {0, 44, 0x1.1c8c593c2b003p-8, 0x1.9e31b4ac5e4b9p-63, 0x1.1c8c593c2b003p-8},
    {0, 70, 0x1.e3c4238015536p-9, 0x1.588ca5e3a5d16p-63, 0x1.e3c4238015536p-9},
    {0, 98, -0x1.39ebe388a3b31p-8, -0x1.c625435814f5p-62, 0x1.39ebe388a3b31p-8},
    {0, 85, 0x0p+0, 0x0p+0, 0x1.39ebe388a3b31p-8},
    {1, 0, 0x1.6196d497699bfp+3, -0x1.d894e048d03c3p-52, 0x1.6196d497699bfp+3},
    {1, 3, -0x1.8ff0405f297f1p+0, -0x1.817f626ebdde4p-54, 0x1.8ff0405f297f1p+0},
    {1, 7, 0x1.6727c5a3601b5p-2, -0x1.b1ab0a9443d44p-56, 0x1.6727c5a3601b5p-2},
    {1, 10, -0x1.27214b5aadfb5p-4, 0x1.455599aba1bdap-61, 0x1.27214b5aadfb5p-4},
    {1, 30, -0x1.1188d6f9b55b1p-5, 0x1.01e308cc0f6e5p-62, 0x1.1188d6f9b55b1p-5},
    {1, 37, 0x1.f429b7a2641f4p-7, -0x1.3b6fc0b87f9cp-61, 0x1.f429b7a2641f4p-7},
    {1, 77, 0x1.0455e00d87f48p-6, 0x1.69ea369fa2f5bp-61, 0x1.0455e00d87f48p-6},
    {1, 84, 0x1.7294601c99a7cp-7, -0x1.085ff5624c3f5p-61, 0x1.7294601c99a7cp-7},
    {1, 156, -0x1.20fcb721f719ap-6, 0x1.2d9c5acb91237p-60, 0x1.20fcb721f719ap-6},
    {1, 219, -0x1.2b8505ce4b39fp-6, -0x1.0d4aa58fa247bp-60, 0x1.2b8505ce4b39fp-6},
    {1, 212, -0x0p+0, 0x0p+0, 0x1.2b8505ce4b39fp-6},
};
static const t_pair_ent t_pair_ent_10[] = {
    {0, 0, 0x1.c8284d4cbbdf9p-4, -0x1.022dbfd73440cp-59, 0x1.c8284d4cbbdf9p-4},
    {0, 1, -0x1.97ffe654bb14cp-6, 0x1.435fcceebe6ap-60, 0x1.97ffe654bb14cp-6},
    {0, 4, 0x1.6ced0aa3c97f9p-7, 0x1.93d8f5f8a4a73p-62, 0x1.6ced0aa3c97f9p-7},
    {0, 10, -0x1.e9997acc13b26p-8, -0x1.2412fbfa425ffp-63, 0x1.e9997acc13b26p-8},
    {0, 17, 0x0p+0, 0x0p+0, 0x1.e9997acc13b26p-8},
    {1, 0, 0x1.1e861d5a99354p+1, 0x1.8a14fc1e08f18p-53, 0x1.1e861d5a99354p+1},
    {1, 1, 0x1.fb7313462f151p-2, 0x1.16cc0282d295fp-56, 0x1.fb7313462f151p-2},
    {1, 9, 0x1.c5e06ba21c36cp-4, 0x1.dcfe96d8156fap-60, 0x1.c5e06ba21c36cp-4},
    {1, 15, -0x1.91e12e65613c2p-6, 0x1.91ffeb4eb53aap-60, 0x1.91e12e65613c2p-6},
    {1, 34, -0x1.0d96cb6151564p-6, 0x1.b3a25adfb7388p-63, 0x1.0d96cb6151564p-6},
    {1, 27, 0x0p+0, 0x0p+0, 0x1.0d96cb6151564p-6},
};
static const t_pair_ent t_pair_ent_11[] = {
    {0, 0, 0x1.c8284d4cbbdf9p-5, 0x1.ec883df430f21p-61, 0x1.c8284d4cbbdf9p-5},
    {0, 3, -0x1.73d1b54f4728p-8, -0x1.a8219636add3bp-63, 0x1.73d1b54f4728p-8},
    {0, 9, 0x1.1025ede69ef2bp-10, 0x1.dc53e13efe7p-66, 0x1.1025ede69ef2bp-10},
    {0, 19, -0x1.011f565453eb1p-12, 0x1.234c2f1c21fe6p-66, 0x1.011f565453eb1p-12},
    {0, 29, 0x1.b3ba9e66fe1bap-14, 0x1.2d08c8d45c552p-68, 0x1.b3ba9e66fe1bap-14},
    {0, 49, -0x1.b7befa0be8431p-15, 0x1.d7c810fcd7f71p-70, 0x1.b7befa0be8431p-15},
    {0, 76, 0x1.ced73f23d6412p-16, -0x1.85a3fb67bd554p-74, 0x1.ced73f23d6412p-16},
    {0, 119, 0x1.49fd6f76bff7cp-16, 0x1.ab6ed301fe53p-70, 0x1.49fd6f76bff7cp-16},
    {0, 164, -0x1.6e8483a7dc94p-16, -0x1.301a3fbc6f755p-71, 0x1.6e8483a7dc94p-16},
    {0, 219, 0x1.72db8b474b128p-16, 0x1.7873a983e4f75p-72, 0x1.72db8b474b128p-16},
    {0, 212, -0x1.047d13a4f0ca3p-17, 0x1.1d728c5667e38p-73, 0x1.72db8b474b128p-16},
    {1, 0, 0x1.1d746b929e5e2p+2, 0x1.fb7c3265b9b72p-53, 0x1.1d746b929e5e2p+2},
    {1, 3, 0x1.d031685a92d5ap-2, -0x1.eb58b56e5597ap-57, 0x1.d031685a92d5ap-2},
    {1, 7, 0x1.a65c98a3efcbcp-5, -0x1.aa8df5872c14bp-60, 0x1.a65c98a3efcbcp-5},
    {1, 10, -0x1.562bee7596046p-8, 0x1.15bfa996aa589p-64, 0x1.562bee7596046p-8},
    {1, 22, 0x1.83b8b826c6857p-10, -0x1.1d851b3e93d06p-65, 0x1.83b8b826c6857p-10},
    {1, 35, 0x1.8d1ff0efe781dp-11, 0x1.f33d654364aa8p-67, 0x1.8d1ff0efe781dp-11},
    {1, 78, 0x1.55f40156d98ccp-12, -0x1.327f5a6dde365p-67, 0x1.55f40156d98ccp-12},
    {1, 112, 0x1.dd0d2f259e45ap-13, -0x1.893c1c6e2e35cp-67, 0x1.dd0d2f259e45ap-13},
    {1, 157, -0x1.1024f92ba51ffp-13, -0x1.8419c0cfae9d9p-67, 0x1.1024f92ba51ffp-13},
    {1, 167, -0x1.d236579fcb27fp-14, -0x1.4773775b70e5fp-68, 0x1.d236579fcb27fp-14},
    {1, 220, -0x1.0d53696f9a938p-13, 0x1.d333ae91748ep-67, 0x1.0d53696f9a938p-13},
    {1, 272, -0x1.a46094fc88edap-16, 0x1.807226b252846p-73, 0x1.0d53696f9a938p-13},
};
static const t_pair_ent t_pair_ent_12[] = {
    {0, 0, 0x1.6f01396060de7p-3, 0x1.1784465e48567p-58, 0x1.6f01396060de7p-3},
    {0, 3, 0x1.4b0b829766918p-2, 0x1.23d5c957a0e6cp-60, 0x1.4b0b829766918p-2},
    {0, 7, -0x1.90aa87a084417p+1, 0x1.be49df330b515p-53, 0x1.90aa87a084417p+1},
    {0, 19, -0x1.c092cd8c7bb39p+4, 0x1.3095f8cee6e39p-50, 0x1.c092cd8c7bb39p+4},
    {0, 30, 0x1.3e5ec654a91abp+8, -0x1.f3f5d097d3029p-46, 0x1.3e5ec654a91abp+8},
    {0, 55, 0x1.26a6cd515bb5dp+12, -0x1.689cd2cfe641cp-44, 0x1.26a6cd515bb5dp+12},
    {0, 41, 0x0p+0, 0x0p+0, 0x1.26a6cd515bb5dp+12},
    {1, 0, 0x1.091cacca38b66p-7, -0x1.e7c025dbdfb64p-61, 0x1.091cacca38b66p-7},
    {1, 3, -0x1.ade87bf0dc5fap-7, 0x1.6e20f4138b94p-61, 0x1.ade87bf0dc5fap-7},
    {1, 7, 0x1.0429153592ef2p-3, 0x1.7d0101acb4c6p-58, 0x1.0429153592ef2p-3},
    {1, 19, 0x1.8af0a2acfd83cp-2, 0x1.a1426e55410e6p-56, 0x1.8af0a2acfd83cp-2},
    {1, 30, -0x1.0567806bcdbd2p+2, -0x1.77dba94cd8a26p-52, 0x1.0567806bcdbd2p+2},
    {1, 55, -0x1.3deb95ae4ce91p+5, 0x1.5f48e94dfeabap-50, 0x1.3deb95ae4ce91p+5},
    {1, 77, 0x1.ec4bbe9d6229cp+8, 0x1.0626118132e86p-46, 0x1.ec4bbe9d6229cp+8},
    {1, 119, 0x1.c5bc3fdf1318cp+12, 0x1.2615b9316fc5fp-42, 0x1.c5bc3fdf1318cp+12},
    {1, 85, 0x0p+0, 0x0p+0, 0x1.c5bc3fdf1318cp+12},
};
static const t_pair_ent t_pair_ent_13[] = {
    {0, 0, 0x1.53ffea9a7e603p-5, -0x1.59388e329e14cp-61, 0x1.53ffea9a7e603p-5},
    {0, 1, -0x1.a069b0ac8b8ffp-5, -0x1.6192786f18421p-59, 0x1.a069b0ac8b8ffp-5},
    {0, 4, 0x1.fdffd89ad385ep-4, 0x1.07ebdedbbe906p-58, 0x1.fdffd89ad385ep-4},
    {0, 10, -0x1.d4768d58aea67p-2, 0x1.22a380db5338ep-56, 0x1.d4768d58aea67p-2},
    {0, 20, 0x1.1eddd4a59ac8dp+1, 0x1.0406eb056f59dp-53, 0x1.1eddd4a59ac8dp+1},
    {0, 35, -0x1.b7170183f4a65p+3, 0x1.01d990df7ff2ep-51, 0x1.b7170183f4a65p+3},
    {0, 56, 0x1.92e06ac4993ffp+6, -0x1.a615ce8405d59p-51, 0x1.92e06ac4993ffp+6},
    {0, 84, -0x1.ad5b8606704afp+9, -0x1.9129ec63225bcp-46, 0x1.ad5b8606704afp+9},
    {0, 120, 0x1.00e555609125cp+13, 0x1.633337748e566p-43, 0x1.00e555609125cp+13},
    {0, 162, 0x1.4aed0c6295eb7p+8, 0x1.90b4c82ba1066p-46, 0x1.00e555609125cp+13},
    {1, 0, 0x1.d0aa8d6eb8116p-6, -0x1.dedea06315e6ep-60, 0x1.d0aa8d6eb8116p-6},
    {1, 1, 0x1.0eab196d65c8fp-5, -0x1.0333107f3912ep-62, 0x1.0eab196d65c8fp-5},
    {1, 9, 0x1.4b7feb24ea21ep-5, -0x1.b680ebd907d7bp-59, 0x1.4b7feb24ea21ep-5},
    {1, 15, -0x1.812e9081de7fep-5, 0x1.c6afe62c77c51p-60, 0x1.812e9081de7fep-5},
    {1, 34, -0x1.61cfe9c0f9d9ep-3, -0x1.07b1dd2a8279ep-59, 0x1.61cfe9c0f9d9ep-3},
    {1, 49, 0x1.336e07d59262ep-1, -0x1.67d07ae9b82e7p-58, 0x1.336e07d59262ep-1},
    {1, 83, 0x1.d6a762abeb91p+1, 0x1.b47c9fdf6cb26p-55, 0x1.d6a762abeb91p+1},
    {1, 111, -0x1.53aeb93957876p+4, 0x1.4c3cd237c0f9ep-52, 0x1.53aeb93957876p+4},
    {1, 164, -0x1.6c05782648ae9p+7, 0x1.453963bc81c31p-47, 0x1.6c05782648ae9p+7},
    {1, 165, -0x1.81e8b4570eca9p+10, -0x1.c2490c9a7db6fp-45, 0x1.81e8b4570eca9p+10},
    {1, 212, 0x0p+0, 0x0p+0, 0x1.81e8b4570eca9p+10},
};
static const t_pair_ent t_pair_ent_14[] = {
    {0, 0, 0x1.80aa6c9aff406p-6, -0x1.831c2d447f66ep-60, 0x1.80aa6c9aff406p-6},
    {0, 3, -0x1.e5be16a9f8984p-7, -0x1.e07ea09ac95a1p-61, 0x1.e5be16a9f8984p-7},
    {0, 9, 0x1.136502f33837cp-6, -0x1.80ec5d064d66dp-62, 0x1.136502f33837cp-6},
    {0, 19, -0x1.93157f4824e5cp-6, 0x1.8adf5eb0bb346p-62, 0x1.93157f4824e5cp-6},
    {0, 29, 0x1.088e5856756f4p-4, 0x1.7bd4d9db1144cp-59, 0x1.088e5856756f4p-4},
    {0, 49, -0x1.9da07af624259p-3, -0x1.f530205ae247dp-57, 0x1.9da07af624259p-3},
    {0, 76, 0x1.51387a4641005p-1, -0x1.3a3d2fe3cf0a7p-55, 0x1.51387a4641005p-1},
    {0, 119, 0x1.7477c857cdcbcp+1, 0x1.3f31b91d73e83p-57, 0x1.7477c857cdcbcp+1},
    {0, 164, -0x1.4072e1eb77311p+4, 0x1.bd5c45c23ab58p-52, 0x1.4072e1eb77311p+4},
    {0, 219, 0x1.f650bff470b38p+6, 0x1.9f562aa58455ep-49, 0x1.f650bff470b38p+6},
    {0, 212, -0x1.60d2ecfeaedfp+5, -0x1.f8669c36488fdp-50, 0x1.f650bff470b38p+6},
    {1, 0, 0x1.93e6253c58d07p-5, 0x1.772a43bd7f357p-62, 0x1.93e6253c58d07p-5},
    {1, 3, 0x1.f5ef176b5ebf9p-6, 0x1.0b7bc3debf56bp-60, 0x1.f5ef176b5ebf9p-6},
    {1, 7, 0x1.6223c19904fd4p-6, 0x1.caccb64bc0ce8p-60, 0x1.6223c19904fd4p-6},
    {1, 10, -0x1.b692ca639f543p-7, 0x1.0b455d59ea01cp-61, 0x1.b692ca639f543p-7},
    {1, 22, 0x1.7c0c2efdae5a3p-6, 0x1.f8d48a8b4904ep-61, 0x1.7c0c2efdae5a3p-6},
    {1, 35, 0x1.2e655d9066427p-4, 0x1.4180535b83cabp-60, 0x1.2e655d9066427p-4},
    {1, 78, 0x1.8dec8ab5c3faep-3, 0x1.014b9d74cdb12p-58, 0x1.8dec8ab5c3faep-3},
    {1, 112, 0x1.af9c3b09dfbd3p-1, -0x1.4e23677c94ab8p-55, 0x1.af9c3b09dfbd3p-1},
    {1, 157, -0x1.79e07fc29693p+1, -0x1.810054ef24f8p-55, 0x1.79e07fc29693p+1},
    {1, 167, -0x1.e8c3a3cd6c277p+3, 0x1.f05d40990f239p-51, 0x1.e8c3a3cd6c277p+3},
    {1, 220, -0x1.b89b5d74ff9aep+6, 0x1.2dc7f167b47cbp-49, 0x1.b89b5d74ff9aep+6},
    {1, 272, -0x1.2d2b63ca2f915p+4, -0x1.10c3216ccc811p-50, 0x1.b89b5d74ff9aep+6},
};
static const t_pair_ent t_pair_ent_15[] = {
    {0, 0, 0x1.014604b7c42d8p-6, 0x1.36fe16f16faafp-61, 0x1.014604b7c42d8p-6},
    {0, 3, -0x1.8b5234e4a7d21p-8, 0x1.9d622a2328dcep-63, 0x1.8b5234e4a7d21p-8},
    {0, 7, -0x1.0be5f5874378cp+2, 0x1.dde19304f50c7p-53, 0x1.0be5f5874378cp+2},
    {0, 19, 0x1.15d18847aa77bp+3, 0x1.1baa543fd9c53p-58, 0x1.15d18847aa77bp+3},
    {0, 30, 0x1.78a4ac70af22p+12, 0x1.81f61830750a3p-43, 0x1.78a4ac70af22p+12},
    {0, 27, -0x1.9fb2f0d85ffbep-1, -0x1.7dd89ae6629d2p-55, 0x1.78a4ac70af22p+12},
    {1, 0, 0x1.498797e4fcf98p-15, 0x1.ea541327b58dp-69, 0x1.498797e4fcf98p-15},
    {1, 3, 0x1.fa36a61ceb50dp-17, -0x1.a7f9774c6e1c5p-74, 0x1.fa36a61ceb50dp-17},
    {1, 7, 0x1.57112a124cea2p-7, -0x1.4427810235dfep-62, 0x1.57112a124cea2p-7},
    {1, 19, -0x1.da5aa6407dbcep-8, 0x1.5f73f16e58f44p-64, 0x1.da5aa6407dbcep-8},
    {1, 30, -0x1.41855d7d73f95p+2, 0x1.cf0aff58a1c1ep-52, 0x1.41855d7d73f95p+2},
    {1, 55, 0x1.8cdbfdc209bb3p+3, 0x1.de9dc7fb2afbap-52, 0x1.8cdbfdc209bb3p+3},
    {1, 41, -0x1.78fac9d278f2p-1, 0x1.b8beb299c7dbp-58, 0x1.8cdbfdc209bb3p+3},
};
static const t_pair_ent t_pair_ent_16[] = {
    {0, 0, 0x1.975c65918f29fp-8, 0x1.e60bdc826aabdp-64, 0x1.975c65918f29fp-8},
    {0, 3, 0x1.662692e7c3f3cp-5, -0x1.766a91ec08673p-59, 0x1.662692e7c3f3cp-5},
    {0, 6, -0x1.5392c33d701c8p-1, 0x1.fc3e32c59264dp-56, 0x1.5392c33d701c8p-1},
    {0, 15, -0x1.acf6fc08f700bp+3, -0x1.e0097b2da75b3p-52, 0x1.acf6fc08f700bp+3},
    {0, 34, -0x1.a1999f8057615p+8, -0x1.19da3f4fdf0ffp-51, 0x1.a1999f8057615p+8},
    {0, 55, -0x1.414f6db1937eep+14, -0x1.af07b3620ce82p-42, 0x1.414f6db1937eep+14},
    {0, 76, 0x1.800b9631a8b5dp+19, 0x1.86c3fbcb6d19bp-36, 0x1.800b9631a8b5dp+19},
    {0, 119, 0x1.2472b04ed8b18p+25, 0x1.5ef496b9526a7p-29, 0x1.2472b04ed8b18p+25},
    {0, 164, 0x1.d7b166ab51789p+31, -0x1.acba49fa704d9p-23, 0x1.d7b166ab51789p+31},
    {0, 165, 0x1.4edd905278e7ep+37, 0x1.a195fb704a2dap-18, 0x1.4edd905278e7ep+37},
    {0, 212, -0x1.d789f48b7aedcp-17, -0x1.ba4990eb70243p-72, 0x1.4edd905278e7ep+37},
    {1, 0, 0x1.6708530cad96ap-14, -0x1.f1a9088d9f298p-71, 0x1.6708530cad96ap-14},
    {1, 3, -0x1.06d4ea04ae1c8p-11, 0x1.ec13bcc38587dp-71, 0x1.06d4ea04ae1c8p-11},
    {1, 7, 0x1.6f5186b2bc5a8p-8, -0x1.e6c2fc455f64ep-63, 0x1.6f5186b2bc5a8p-8},
    {1, 10, -0x1.a89eb1ea9ee61p-5, -0x1.d10f97ed9853ep-59, 0x1.a89eb1ea9ee61p-5},
    {1, 30, -0x1.0d480c65c55p+0, 0x1.954cbe5fda12cp-55, 0x1.0d480c65c55p+0},
    {1, 35, 0x1.33032c1f98981p+4, -0x1.c417e1db774d8p-50, 0x1.33032c1f98981p+4},
    {1, 77, 0x1.d15233b986b5cp+9, -0x1.35e0c9aee6844p-46, 0x1.d15233b986b5cp+9},
    {1, 119, -0x1.564fdb807fc56p+15, 0x1.abd8e35d40b8cp-39, 0x1.564fdb807fc56p+15},
    {1, 156, -0x1.b5463ffcb08cap+20, 0x1.7aeead4b9290ap-36, 0x1.b5463ffcb08cap+20},
    {1, 165, -0x1.6614f027d9ae4p+26, -0x1.7e7a923a7788ep-29, 0x1.6614f027d9ae4p+26},
    {1, 285, 0x1.fd7040b5382b8p+32, 0x1.307977ba57109p-25, 0x1.fd7040b5382b8p+32},
    {1, 272, -0x1.e56ee87917a7ap+28, -0x1.b12dec7e62dbcp-26, 0x1.fd7040b5382b8p+32},
};
static const t_pair_ent t_pair_ent_17[] = {
    {0, 0, 0x1.6ced0aa3c97fbp-10, -0x1.32f02dfe91079p-65, 0x1.6ced0aa3c97fbp-10},
    {0, 1, -0x1.6ced0aa3c97fbp-9, 0x1.32f02dfe91079p-64, 0x1.6ced0aa3c97fbp-9},
    {0, 4, 0x1.6ced0aa3c97fbp-7, -0x1.32f02dfe91079p-62, 0x1.6ced0aa3c97fbp-7},
    {0, 10, -0x1.11b1c7fad71fcp-4, -0x1.19cbdd81133a5p-59, 0x1.11b1c7fad71fcp-4},
    {0, 20, 0x1.11b1c7fad71fcp-1, 0x1.19cbdd81133a5p-56, 0x1.11b1c7fad71fcp-1},
    {0, 35, -0x1.561e39f98ce7bp+2, -0x1.603ed4e15808fp-53, 0x1.561e39f98ce7bp+2},
    {0, 56, 0x1.0096ab7b29adcp+6, 0x1.84178fd481036p-48, 0x1.0096ab7b29adcp+6},
    {0, 84, -0x1.c107ac1788f02p+9, 0x1.58d6c44c1e3a3p-45, 0x1.c107ac1788f02p+9},
    {0, 120, 0x1.c107ac1788f02p+13, -0x1.58d6c44c1e3b4p-41, 0x1.c107ac1788f02p+13},
    {0, 165, -0x1.f928a19a7a0e2p+17, 0x1.07e339ab44389p-38, 0x1.f928a19a7a0e2p+17},
    {0, 212, -0x0p+0, 0x0p+0, 0x1.f928a19a7a0e2p+17},
    {1, 0, 0x1.6ec02592afa05p-12, 0x1.07b1b8080054bp-68, 0x1.6ec02592afa05p-12},
    {1, 1, 0x1.6b19efb4e35f1p-11, -0x1.74dc9c00911cbp-65, 0x1.6b19efb4e35f1p-11},
    {1, 9, 0x1.6b19efb4e35f1p-10, -0x1.74dc9c00911cbp-64, 0x1.6b19efb4e35f1p-10},
    {1, 15, -0x1.6773b9d7171dcp-9, -0x1.a8b4b3f9bb62dp-64, 0x1.6773b9d7171dcp-9},
    {1, 34, -0x1.0d96cb6151565p-6, -0x1.3e8786fb4c8a2p-61, 0x1.0d96cb6151565p-6},
    {1, 49, 0x1.9047347874381p-4, -0x1.fd790c0cd3e11p-59, 0x1.9047347874381p-4},
    {1, 83, 0x1.f459019691461p-1, -0x1.f35d3c4023656p-58, 0x1.f459019691461p-1},
    {1, 111, -0x1.35828ba62a467p+3, 0x1.78a9fa814460cp-51, 0x1.35828ba62a467p+3},
    {1, 164, -0x1.0ed23a3164fdap+7, 0x1.9329766237a95p-48, 0x1.0ed23a3164fdap+7},
    {1, 209, 0x1.d5069d27c86fap+10, -0x1.d9cb87d6b52c5p-44, 0x1.d5069d27c86fap+10},
    {1, 285, 0x1.07d3b86660becp+15, 0x1.757d83973a171p-39, 0x1.07d3b86660becp+15},
    {1, 272, 0x0p+0, 0x0p+0, 0x1.07d3b86660becp+15},
};
static const t_pair_ent t_pair_ent_18[] = {
    {0, 0, 0x1.7147728051339p-15, 0x1.ffd104c11ad07p-70, 0x1.7147728051339p-15},
    {0, 3, -0x1.548bf7526133p-19, -0x1.d06f197909a43p-74, 0x1.548bf7526133p-19},
    {0, 9, 0x1.1a01092a3578bp-22, -0x1.5dac8996e8a24p-76, 0x1.1a01092a3578bp-22},
    {0, 19, -0x1.2d6f919243c72p-25, -0x1.7584b47902164p-82, 0x1.2d6f919243c72p-25},
    {0, 29, 0x1.20f73aab2aeffp-27, -0x1.fe77bc13151ep-81, 0x1.20f73aab2aeffp-27},
    {0, 49, -0x1.49f0feab8af5fp-29, 0x1.89cca0ea7383cp-83, 0x1.49f0feab8af5fp-29},
    {0, 76, 0x1.88e3f76649468p-31, -0x1.0ef4c709bfe1cp-86, 0x1.88e3f76649468p-31},
    {0, 60, 0x1.9bee0ee68eb27p-34, -0x1.630db54994b58p-89, 0x1.88e3f76649468p-31},
    {1, 0, 0x1.68a03bfca7238p-7, -0x1.30ebf56538b47p-63, 0x1.68a03bfca7238p-7},
    {1, 3, 0x1.4c90428cdc192p-11, -0x1.1e22fb8b4311ep-68, 0x1.4c90428cdc192p-11},
    {1, 7, 0x1.56476679d0da8p-15, 0x1.c01077a4b4334p-69, 0x1.56476679d0da8p-15},
    {1, 10, -0x1.3a7bdbd1b6fa6p-19, -0x1.cafb2bebc150ep-75, 0x1.3a7bdbd1b6fa6p-19},
    {1, 22, 0x1.9415fc9630e1ep-22, 0x1.90330ede2b7d2p-76, 0x1.9415fc9630e1ep-22},
    {1, 35, 0x1.d4048ab4a60ffp-24, 0x1.b870fa85070a1p-79, 0x1.d4048ab4a60ffp-24},
    {1, 78, 0x1.c90a273ba69f7p-26, 0x1.bc916b06db09fp-80, 0x1.c90a273ba69f7p-26},
    {1, 112, 0x1.6872d124c9844p-27, -0x1.a98894f194e8ap-84, 0x1.6872d124c9844p-27},
    {1, 157, -0x1.d20b672fd1b82p-29, -0x1.62cd2d2fb03f3p-84, 0x1.d20b672fd1b82p-29},
    {1, 162, -0x1.2b90cd05674edp-30, 0x1.6deeb6817315dp-88, 0x1.d20b672fd1b82p-29},
};
static const t_pair_ent t_pair_ent_19[] = {
    {0, 0, 0x1.19dc137d37f6ep-11, 0x1.6d09b1138eae2p-65, 0x1.19dc137d37f6ep-11},
    {0, 1, -0x1.6aa43ef819572p-6, -0x1.266b1f7a2ffbdp-60, 0x1.6aa43ef819572p-6},
    {0, 9, -0x1.90aa87a084423p+1, -0x1.719fc4cda1cc3p-56, 0x1.90aa87a084423p+1},
    {0, 10, 0x1.20d04d5cda74ap+9, 0x1.fa46029e21b59p-45, 0x1.20d04d5cda74ap+9},
    {0, 34, 0x1.9e8b679391866p+16, -0x1.8ce3f988a16acp-39, 0x1.9e8b679391866p+16},
    {0, 35, -0x1.a5d284b42532fp+24, -0x1.e1b6504a4c187p-30, 0x1.a5d284b42532fp+24},
    {0, 83, -0x1.b4ec89c835635p+32, 0x1.f1f9cedcd9fedp-22, 0x1.b4ec89c835635p+32},
    {0, 84, 0x1.9fca9368251f4p+40, -0x1.6c9692dc878fdp-14, 0x1.9fca9368251f4p+40},
    {0, 120, -0x1.6c365689e2cd8p+49, 0x1.ccf7ebb45d3a7p-5, 0x1.6c365689e2cd8p+49},
    {0, 165, -0x1.a64c8bf86b472p+56, -0x1.103e6a7b022d7p+1, 0x1.a64c8bf86b472p+56},
    {0, 212, -0x0p+0, 0x0p+0, 0x1.a64c8bf86b472p+56},
    {1, 0, 0x1.38bd258cd1d56p-24, -0x1.884666de1584fp-79, 0x1.38bd258cd1d56p-24},
    {1, 1, 0x1.69aeb93950cadp-19, -0x1.f54b2ef160012p-74, 0x1.69aeb93950cadp-19},
    {1, 9, 0x1.8f9b4364b8bb5p-12, 0x1.7dd522d4164e2p-66, 0x1.8f9b4364b8bb5p-12},
    {1, 10, -0x1.99d25566bb8a3p-6, 0x1.094d707fdcc1dp-61, 0x1.99d25566bb8a3p-6},
    {1, 34, -0x1.0567806bcdbd8p+2, -0x1.413371d0e7c49p-53, 0x1.0567806bcdbd8p+2},
    {1, 35, 0x1.82c8bf6100e25p+9, -0x1.26b0b76b1c15p-45, 0x1.82c8bf6100e25p+9},
    {1, 83, 0x1.40815019213e7p+17, 0x1.2ac0edb81182fp-38, 0x1.40815019213e7p+17},
    {1, 84, -0x1.319ccd1ebb49cp+25, -0x1.50a859666b556p-32, 0x1.319ccd1ebb49cp+25},
    {1, 164, -0x1.6ce57170f4c14p+33, 0x1.4c2fdabbd4f58p-23, 0x1.6ce57170f4c14p+33},
    {1, 165, 0x1.37f9d6fe2f906p+41, 0x1.ebec8048ea13ap-17, 0x1.37f9d6fe2f906p+41},
    {1, 285, 0x1.35cffaa61b5ep+50, 0x1.e34c42b04823bp-6, 0x1.35cffaa61b5ep+50},
    {1, 272, 0x0p+0, 0x0p+0, 0x1.35cffaa61b5ep+50},
};
static const t_pair_ent t_pair_ent_20[] = {
    {0, 0, 0x1.051ea7e331f3dp-13, -0x1.f61d85f335a2p-69, 0x1.051ea7e331f3dp-13},
    {0, 3, 0x1.23f0d51ba43ccp-9, -0x1.503e13096c02fp-63, 0x1.23f0d51ba43ccp-9},
    {0, 6, -0x1.6f3318810e27fp-4, -0x1.8a7561083798ep-58, 0x1.6f3318810e27fp-4},
    {0, 15, -0x1.60cf03055b605p+2, -0x1.708580a433a36p-54, 0x1.60cf03055b605p+2},
    {0, 25, 0x1.7b8196ba8ae56p+8, 0x1.6a21033c28582p-46, 0x1.7b8196ba8ae56p+8},
    {0, 44, 0x1.653feb3e69fddp+15, -0x1.94a20dd8dc106p-39, 0x1.653feb3e69fddp+15},
    {0, 70, 0x1.2740d9ba6b3efp+22, 0x1.11f06bc3b66fbp-32, 0x1.2740d9ba6b3efp+22},
    {0, 98, -0x1.7452f274e87b1p+29, -0x1.cca8f253b706dp-25, 0x1.7452f274e87b1p+29},
    {0, 140, -0x1.dfcbfafac4b8bp+36, 0x1.2513e94d1548ap-22, 0x1.dfcbfafac4b8bp+36},
    {0, 185, 0x1.3a3ba3783ba31p+44, -0x1.2c7e77c4237e7p-10, 0x1.3a3ba3783ba31p+44},
    {0, 212, 0x0p+0, 0x0p+0, 0x1.3a3ba3783ba31p+44},
    {1, 0, 0x1.12123ffd25b5p-22, -0x1.1856f72f1b621p-76, 0x1.12123ffd25b5p-22},
    {1, 3, -0x1.2379411aed02bp-18, -0x1.20d2a53153b9fp-73, 0x1.2379411aed02bp-18},
    {1, 7, 0x1.fd2efa96e8a69p-14, 0x1.ded487455d883p-68, 0x1.fd2efa96e8a69p-14},
    {1, 10, -0x1.90b04da13a53ap-9, 0x1.1fe7d10ebeda8p-67, 0x1.90b04da13a53ap-9},
    {1, 30, -0x1.61cfe9c0f9d9bp-3, -0x1.533785de373d5p-58, 0x1.61cfe9c0f9d9bp-3},
    {1, 37, 0x1.281a619fc0cd8p+3, 0x1.d161768fecc95p-52, 0x1.281a619fc0cd8p+3},
    {1, 77, 0x1.326a4ee7ed5cdp+10, -0x1.218e89520da3fp-48, 0x1.326a4ee7ed5cdp+10},
    {1, 113, 0x1.93c218eaa7268p+16, -0x1.e0c164b03de55p-39, 0x1.93c218eaa7268p+16},
    {1, 156, -0x1.3495b124c9791p+24, 0x1.71a187ce23954p-30, 0x1.3495b124c9791p+24},
    {1, 165, -0x1.352b1d31f32afp+31, -0x1.63546cbc358ddp-23, 0x1.352b1d31f32afp+31},
    {1, 275, 0x1.16aa56b0ac568p+39, -0x1.5a41943d92d2fp-15, 0x1.16aa56b0ac568p+39},
    {1, 272, 0x1.290cbdb5cd01ap+36, -0x1.51dbec733000ep-18, 0x1.16aa56b0ac568p+39},
};
static const t_pair_ent t_pair_ent_21[] = {
    {0, 0, 0x1.d31aeee620a33p-16, 0x1.613f1eeb84b02p-72, 0x1.d31aeee620a33p-16},
    {0, 3, -0x1.0a0d59385bef9p-13, -0x1.d8a2ad2de929p-67, 0x1.0a0d59385bef9p-13},
    {0, 9, 0x1.1025ede69ef26p-10, 0x1.071cd3f4e49b8p-64, 0x1.1025ede69ef26p-10},
    {0, 19, -0x1.6756e90bd9759p-7, -0x1.c7059d8f8e77ap-62, 0x1.6756e90bd9759p-7},
    {0, 29, 0x1.a9843eb09426p-3, 0x1.8353e83f3a116p-58, 0x1.a9843eb09426p-3},
    {0, 49, -0x1.2c14771b4f319p+2, 0x1.efa706ee29cbfp-53, 0x1.2c14771b4f319p+2},
    {0, 76, 0x1.b9663e73093f1p+6, 0x1.1398221d8c973p-48, 0x1.b9663e73093f1p+6},
    {0, 119, 0x1.b7cf8ebda8931p+11, 0x1.f2f107828ee4ep-46, 0x1.b7cf8ebda8931p+11},
    {0, 164, -0x1.55589d0dcacb9p+17, -0x1.04f809f32a8d6p-39, 0x1.55589d0dcacb9p+17},
    {0, 219, 0x1.e2b1c8fa7c6afp+22, 0x1.aaea3d0632956p-32, 0x1.e2b1c8fa7c6afp+22},
    {0, 212, -0x1.530ad1d19a2dep+21, -0x1.659372e71d6bdp-35, 0x1.e2b1c8fa7c6afp+22},
    {1, 0, 0x1.2b522e2e4b646p-20, -0x1.71c59b873247cp-76, 0x1.2b522e2e4b646p-20},
    {1, 3, 0x1.541efdbb8e849p-18, -0x1.8f0f291605071p-74, 0x1.541efdbb8e849p-18},
    {1, 7, 0x1.b07f9628e52a9p-16, -0x1.f7b34c6daad3dp-73, 0x1.b07f9628e52a9p-16},
    {1, 10, -0x1.e9ad17bb4323bp-14, -0x1.a1807b02c7d2fp-68, 0x1.e9ad17bb4323bp-14},
    {1, 22, 0x1.83b8b826c684dp-10, 0x1.ae319b6404aa3p-64, 0x1.83b8b826c684dp-10},
    {1, 35, 0x1.157fd6a9e5a02p-5, 0x1.da468b3bb9415p-59, 0x1.157fd6a9e5a02p-5},
    {1, 78, 0x1.4df0494ed072cp-1, -0x1.faae54bbfa9fcp-55, 0x1.4df0494ed072cp-1},
    {1, 112, 0x1.458977af469a1p+4, -0x1.caded093ef268p-58, 0x1.458977af469a1p+4},
    {1, 157, -0x1.038982b0a384fp+9, -0x1.6b75aa2faff12p-47, 0x1.038982b0a384fp+9},
    {1, 167, -0x1.36af1729122a3p+14, 0x1.bd2fe14d357bap-40, 0x1.36af1729122a3p+14},
    {1, 220, -0x1.f5a88fefb7a63p+19, -0x1.5f3866d96d824p-35, 0x1.f5a88fefb7a63p+19},
    {1, 272, -0x1.8781c09024201p+17, -0x1.3fe07c6b2fe2fp-37, 0x1.f5a88fefb7a63p+19},
};
static const t_pair_ent t_pair_ent_22[] = {
    {0, 0, 0x1.d8ad5f5c90e5dp-20, -0x1.5d833baff93fap-74, 0x1.d8ad5f5c90e5dp-20},
    {0, 1, -0x1.2af2846a52541p-21, 0x1.7676e1956e7b7p-75, 0x1.2af2846a52541p-21},
    {0, 4, 0x1.7a244c4a0d849p-22, -0x1.81741acc05375p-76, 0x1.7a244c4a0d849p-22},
    {0, 10, -0x1.66bc9ee5fc64cp-22, -0x1.14659e5cd19e4p-77, 0x1.66bc9ee5fc64cp-22},
    {0, 20, 0x1.c5c52858dd055p-22, 0x1.60860d779b14ep-76, 0x1.c5c52858dd055p-22},
    {0, 35, -0x1.66bc9ee5fc64bp-21, 0x1.2a3eec89769ap-75, 0x1.66bc9ee5fc64bp-21},
    {0, 41, 0x0p+0, 0x0p+0, 0x1.66bc9ee5fc64bp-21},
    {1, 0, 0x1.276cbc67c1091p-16, -0x1.8c5b7f5248d66p-71, 0x1.276cbc67c1091p-16},
    {1, 1, 0x1.75aeab12008bap-18, -0x1.988f66158d289p-75, 0x1.75aeab12008bap-18},
    {1, 9, 0x1.d8acc479868ap-20, 0x1.399317a5acf74p-74, 0x1.d8acc479868ap-20},
    {1, 15, -0x1.2af15e89c30d3p-21, -0x1.7a2576bd6d0d8p-78, 0x1.2af15e89c30d3p-21},
    {1, 34, -0x1.1b9a226baab17p-21, 0x1.77840f183a78ap-75, 0x1.1b9a226baab17p-21},
    {1, 49, 0x1.0d0bbe5ba6615p-21, -0x1.1fb989617c198p-75, 0x1.0d0bbe5ba6615p-21},
    {1, 83, 0x1.a9661cd5a098p-21, 0x1.b2784ea2a4a1p-75, 0x1.a9661cd5a098p-21},
    {1, 60, 0x0p+0, 0x0p+0, 0x1.a9661cd5a098p-21},
};
static const t_pair_ent t_pair_ent_23[] = {
    {0, 0, 0x1.a5a84d380747ep-18, -0x1.acd91838b501cp-73, 0x1.a5a84d380747ep-18},
    {0, 3, -0x0p+0, 0x0p+0, 0x0p+0},
    {0, 9, -0x1.0c152382d7366p+2, 0x1.ee6913347c2a6p-52, 0x1.0c152382d7366p+2},
    {0, 19, 0x0p+0, 0x0p+0, 0x0p+0},
    {0, 34, 0x1.cc31b9797657bp+23, 0x1.8029c8744b4b1p-31, 0x1.cc31b9797657bp+23},
    {0, 55, -0x0p+0, 0x0p+0, 0x0p+0},
    {0, 83, -0x1.87da61f0a71a8p+46, -0x1.4e3388c473f7ap-12, 0x1.87da61f0a71a8p+46},
    {0, 119, 0x0p+0, 0x0p+0, 0x0p+0},
    {0, 164, 0x1.fca5c1dbb9a01p+69, -0x1.f9268f426a0d7p+15, 0x1.fca5c1dbb9a01p+69},
    {0, 219, -0x0p+0, 0x0p+0, 0x0p+0},
    {0, 212, -0x0p+0, 0x0p+0, 0x0p+0},
    {1, 0, 0x1.ba23cdd5122b5p-38, 0x1.a7606f8ea52e1p-92, 0x1.ba23cdd5122b5p-38},
    {1, 3, 0x0p+0, 0x0p+0, 0x0p+0},
    {1, 9, 0x1.191ade255a2ffp-18, -0x1.e4485d683c55fp-72, 0x1.191ade255a2ffp-18},
    {1, 19, -0x0p+0, 0x0p+0, 0x0p+0},
    {1, 34, -0x1.41b2f769cf0ep+2, -0x1.c3d09eb53c671p-53, 0x1.41b2f769cf0ep+2},
    {1, 55, 0x0p+0, 0x0p+0, 0x0p+0},
    {1, 83, 0x1.48b5cd9fe6d0fp+24, -0x1.22b4c3f37eef5p-34, 0x1.48b5cd9fe6d0fp+24},
    {1, 119, -0x0p+0, 0x0p+0, 0x0p+0},
    {1, 164, -0x1.30c64c2cf3bf4p+47, -0x1.d75b64dee214fp-7, 0x1.30c64c2cf3bf4p+47},
    {1, 219, 0x0p+0, 0x0p+0, 0x0p+0},
    {1, 285, 0x1.a02a8756af25ep+70, -0x1.fa655df08550dp+16, 0x1.a02a8756af25ep+70},
    {1, 272, 0x0p+0, 0x0p+0, 0x1.a02a8756af25ep+70},
};
static const t_pair_ent t_pair_ent_24[] = {
    {0, 0, 0x1.a58454bc087b9p-18, -0x1.ccc19beb647f6p-72, 0x1.a58454bc087b9p-18},
    {0, 3, 0x1.bc3309f806312p-14, -0x1.b55d8dc3ff538p-68, 0x1.bc3309f806312p-14},
    {0, 7, -0x1.0bebf9d6d69e5p+2, 0x1.76dd7c1ca99e2p-52, 0x1.0bebf9d6d69e5p+2},
    {0, 19, -0x1.7d19816c95e15p+8, -0x1.5ab583ec99845p-46, 0x1.7d19816c95e15p+8},
    {0, 30, 0x1.cbdd9b8008bf4p+23, 0x1.d0b347c95133bp-31, 0x1.cbdd9b8008bf4p+23},
    {0, 55, 0x1.445e0864969a6p+31, 0x1.f28cf2ac34db8p-23, 0x1.445e0864969a6p+31},
    {0, 77, -0x1.878c64668fd94p+46, 0x1.1100b042b2c99p-8, 0x1.878c64668fd94p+46},
    {0, 119, -0x1.a4de5e0ad236dp+54, 0x1.02e9a56a96116p+0, 0x1.a4de5e0ad236dp+54},
    {0, 156, 0x1.fc3b4387d3908p+69, -0x1.3baa565c4eedfp+15, 0x1.fc3b4387d3908p+69},
    {0, 219, 0x1.71498d52e4318p+78, -0x1.d82e6c5c7d656p+22, 0x1.71498d52e4318p+78},
    {0, 212, -0x0p+0, 0x0p+0, 0x1.71498d52e4318p+78},
    {1, 0, 0x1.ba49878f26f17p-38, -0x1.30ccff38c5948p-92, 0x1.ba49878f26f17p-38},
    {1, 3, -0x1.d1f6907c15f3ep-34, -0x1.5d40fcf3c254bp-93, 0x1.d1f6907c15f3ep-34},
    {1, 7, 0x1.190c7a6fbc555p-18, -0x1.a24b08fe7a43dp-74, 0x1.190c7a6fbc555p-18},
    {1, 19, 0x1.0a843e5a93327p-13, 0x1.f4b62b00ca99ap-67, 0x1.0a843e5a93327p-13},
    {1, 30, -0x1.418fae68052d4p+2, -0x1.16e8f6b204e6dp-52, 0x1.418fae68052d4p+2},
    {1, 55, -0x1.10360d3a0a7eep+9, 0x1.f0281e38f449ap-45, 0x1.10360d3a0a7eep+9},
    {1, 77, 0x1.48871175afd9ep+24, -0x1.2c6b433ece1ddp-33, 0x1.48871175afd9ep+24},
    {1, 119, 0x1.f8910dacd20a7p+31, 0x1.740d56b152588p-23, 0x1.f8910dacd20a7p+31},
    {1, 156, -0x1.3094aa0862aaap+47, -0x1.ddce81d2538d9p-8, 0x1.3094aa0862aaap+47},
    {1, 219, -0x1.58581ab6a4451p+55, -0x1.284d409f6424dp-6, 0x1.58581ab6a4451p+55},
    {1, 275, 0x1.9fe0cc5ad5a7fp+70, -0x1.c6a58b0cd3055p+16, 0x1.9fe0cc5ad5a7fp+70},
    {1, 272, 0x1.f6ad1ad508991p+56, -0x1.7d7feacf7c4c8p+2, 0x1.9fe0cc5ad5a7fp+70},
};
static const t_pair_ent t_pair_ent_25[] = {
    {0, 0, 0x1.de50d3dd5086bp-24, 0x1.7ac205e59891ap-79, 0x1.de50d3dd5086bp-24},
    {0, 1, -0x1.2af2846a52544p-19, -0x1.444d670211fd1p-74, 0x1.2af2846a52544p-19},
    {0, 4, 0x1.75af2584e6e97p-14, -0x1.5e93098b191c2p-68, 0x1.75af2584e6e97p-14},
    {0, 10, -0x1.5e54332c987afp-8, 0x1.8f590c40059ecp-62, 0x1.5e54332c987afp-8},
    {0, 20, 0x1.b5e93ff7be99cp-2, -0x1.b8a4f710c9f7p-60, 0x1.b5e93ff7be99cp-2},
    {0, 35, -0x1.561e39f98ce83p+5, -0x1.85e9b3abc3888p-50, 0x1.561e39f98ce83p+5},
    {0, 56, 0x1.40bc5659f419cp+12, 0x1.f36dcb40a81e1p-43, 0x1.40bc5659f419cp+12},
    {0, 84, -0x1.5ecdfe7262fc4p+19, -0x1.0c5804f0e7e18p-35, 0x1.5ecdfe7262fc4p+19},
    {0, 120, 0x1.b6817e0efbbb7p+26, 0x1.4b9ff348863d3p-31, 0x1.b6817e0efbbb7p+26},
    {0, 165, -0x1.34530ca288ffep+34, 0x1.8638fa4ff0d09p-22, 0x1.34530ca288ffep+34},
    {0, 212, -0x0p+0, 0x0p+0, 0x1.34530ca288ffep+34},
    {1, 0, 0x1.322eec51041d6p-32, 0x1.79aa4cd366392p-87, 0x1.322eec51041d6p-32},
    {1, 1, 0x1.7e9378633bb28p-28, 0x1.4b5046583c175p-84, 0x1.7e9378633bb28p-28},
    {1, 9, 0x1.de38567c0a9f4p-24, -0x1.f95901442bbb9p-82, 0x1.de38567c0a9f4p-24},
    {1, 15, -0x1.2ac49953ef425p-19, 0x1.7cdf4c85bf71dp-73, 0x1.2ac49953ef425p-19},
    {1, 34, -0x1.18184fbeb04e3p-13, -0x1.bb4fe73d5dbe2p-67, 0x1.18184fbeb04e3p-13},
    {1, 49, 0x1.067be303a73cep-7, -0x1.da1d5c50999c9p-62, 0x1.067be303a73cep-7},
    {1, 83, 0x1.9a2192b5b54f3p-1, 0x1.d87d6adf74e9fp-57, 0x1.9a2192b5b54f3p-1},
    {1, 111, -0x1.404962b92977ap+6, -0x1.da695b63de895p-48, 0x1.404962b92977ap+6},
    {1, 164, -0x1.5e5043fa855afp+13, -0x1.40244bdf50d2p-41, 0x1.5e5043fa855afp+13},
    {1, 209, 0x1.7f0080148c993p+20, 0x1.01b60f0fdea1ep-35, 0x1.7f0080148c993p+20},
    {1, 285, 0x1.0d4c5a0e72dbcp+28, 0x1.ffcb69855fb41p-26, 0x1.0d4c5a0e72dbcp+28},
    {1, 272, 0x0p+0, 0x0p+0, 0x1.0d4c5a0e72dbcp+28},
};
static const t_pair_ent t_pair_ent_26[] = {
    {0, 0, 0x1.2e83703b3e03cp-26, -0x1.57217b7222263p-81, 0x1.2e83703b3e03cp-26},
    {0, 3, -0x1.b3e65b4ab9daep-25, 0x1.db9197b7e435bp-79, 0x1.b3e65b4ab9daep-25},
    {0, 9, 0x1.1a01092a35789p-22, 0x1.ce02be805d7e5p-76, 0x1.1a01092a35789p-22},
    {0, 19, -0x1.d6fe537489e6ep-20, -0x1.3e2452d8801e5p-75, 0x1.d6fe537489e6ep-20},
    {0, 29, 0x1.60bdcb1df1e9dp-16, 0x1.256b2a981bd2ep-73, 0x1.60bdcb1df1e9dp-16},
    {0, 49, -0x1.3aa8189f5091dp-12, -0x1.5229467a5762cp-67, 0x1.3aa8189f5091dp-12},
    {0, 76, 0x1.24b9ea24186cbp-8, 0x1.dc9d90f8be10cp-62, 0x1.24b9ea24186cbp-8},
    {0, 119, 0x1.70f0a4e182e3dp-4, 0x1.97e10efc5bbc7p-58, 0x1.70f0a4e182e3dp-4},
    {0, 164, -0x1.6a32712ae6c6dp+1, -0x1.b6aa9e893090ap-54, 0x1.6a32712ae6c6dp+1},
    {0, 219, 0x1.43ee476d248efp+6, -0x1.a5d6b9120db4bp-48, 0x1.43ee476d248efp+6},
    {0, 212, -0x1.c70e08eedf2f5p+4, -0x1.6f825babfaa88p-52, 0x1.43ee476d248efp+6},
    {1, 0, 0x1.e4061ef973f98p-30, -0x1.8afb11fa92ac3p-84, 0x1.e4061ef973f98p-30},
    {1, 3, 0x1.5cb7d6c3d69e6p-28, -0x1.adaffd7aedf32p-82, 0x1.5cb7d6c3d69e6p-28},
    {1, 7, 0x1.186516eaf5a3ep-26, -0x1.d28b19a3a97d4p-80, 0x1.186516eaf5a3ep-26},
    {1, 10, -0x1.928a0f20ea365p-25, -0x1.acd914b799dd9p-81, 0x1.928a0f20ea365p-25},
    {1, 22, 0x1.9415fc9630e1fp-22, -0x1.786508e264f73p-76, 0x1.9415fc9630e1fp-22},
    {1, 35, 0x1.6da38c5d21bc7p-18, -0x1.3883898f98b03p-74, 0x1.6da38c5d21bc7p-18},
    {1, 78, 0x1.16f472722872cp-14, 0x1.54f055a3eb4c6p-68, 0x1.16f472722872cp-14},
    {1, 112, 0x1.57c01f7c793e5p-10, -0x1.2bf9dfce4c6d2p-64, 0x1.57c01f7c793e5p-10},
    {1, 157, -0x1.5b3af136b1aa8p-6, -0x1.6cee68030c9bfp-67, 0x1.5b3af136b1aa8p-6},
    {1, 167, -0x1.080ae8ce0ba3p-1, 0x1.6ee09bd8f1e66p-55, 0x1.080ae8ce0ba3p-1},
    {1, 220, -0x1.0d50401bcd594p+4, -0x1.3353e4d2dc07ap-50, 0x1.0d50401bcd594p+4},
    {1, 272, -0x1.ad420c52dce84p+1, 0x1.32b967933a494p-53, 0x1.0d50401bcd594p+4},
};
static const t_pair_ent t_pair_ent_27[] = {
    {0, 0, 0x1.e405805ec99f8p-29, -0x1.c8c66cc762867p-83, 0x1.e405805ec99f8p-29},
    {0, 3, 0x1.e405805ec99fbp-25, 0x1.5765962eea6b6p-79, 0x1.e405805ec99fbp-25},
    {0, 6, -0x1.1043183551697p-19, 0x1.702540cc55489p-73, 0x1.1043183551697p-19},
    {0, 15, -0x1.d3f3519ba3edcp-14, 0x1.c83b749a5cc41p-68, 0x1.d3f3519ba3edcp-14},
    {0, 25, 0x1.c2399e082b4ap-8, 0x1.2ddc0b3268425p-64, 0x1.c2399e082b4ap-8},
    {0, 44, 0x1.7b1a17153da69p-1, -0x1.3c1b653e1aab3p-56, 0x1.7b1a17153da69p-1},
    {0, 70, 0x1.185a92b0c1148p+6, -0x1.e3c3f4a390777p-55, 0x1.185a92b0c1148p+6},
    {0, 98, -0x1.3c8928add90f6p+13, 0x1.5239061e1f55ep-41, 0x1.3c8928add90f6p+13},
    {0, 140, -0x1.6e7157394ba99p+20, -0x1.b2d061ebf107p-35, 0x1.6e7157394ba99p+20},
    {0, 185, 0x1.b18cd393237e1p+27, 0x1.710ae01a9f885p-28, 0x1.b18cd393237e1p+27},
    {0, 212, 0x0p+0, 0x0p+0, 0x1.b18cd393237e1p+27},
    {1, 0, 0x1.35c7aabe5e192p-37, -0x1.704cad08adb99p-91, 0x1.35c7aabe5e192p-37},
    {1, 3, -0x1.35c47eb0b8761p-33, 0x1.b95f410c8b6dep-87, 0x1.35c47eb0b8761p-33},
    {1, 7, 0x1.e40305f42037fp-29, 0x1.4e2acb1a62a4fp-83, 0x1.e40305f42037fp-29},
    {1, 10, -0x1.5c7b7ed817fe1p-24, -0x1.96d918890dbdfp-78, 0x1.5c7b7ed817fe1p-24},
    {1, 30, -0x1.1b96de080c5b5p-18, -0x1.fdf8d03da5fc1p-72, 0x1.1b96de080c5b5p-18},
    {1, 37, 0x1.ceca1a4d781cfp-13, -0x1.05dd9159a569ap-67, 0x1.ceca1a4d781cfp-13},
    {1, 77, 0x1.9f65be3169445p-6, 0x1.12699c03860fbp-60, 0x1.9f65be3169445p-6},
    {1, 84, 0x1.09ba49a2ac88dp+1, 0x1.4fa96c5868791p-53, 0x1.09ba49a2ac88dp+1},
    {1, 156, -0x1.62f08daf64f4cp+8, 0x1.a6c3fd384cc47p-46, 0x1.62f08daf64f4cp+8},
    {1, 219, -0x1.41539e778fddp+15, 0x1.975b2ac7bad69p-40, 0x1.41539e778fddp+15},
    {1, 275, 0x1.10f3f34dabfcap+23, 0x1.2620be058434ap-31, 0x1.10f3f34dabfcap+23},
    {1, 272, 0x1.4ead94b788421p+20, 0x1.e5bb85a9a969dp-35, 0x1.10f3f34dabfcap+23},
};
static const t_pair_ent t_pair_ent_28[] = {
    {0, 0, 0x1.0b62f9bda3cbap-23, -0x1.387797bda6027p-80, 0x1.0b62f9bda3cbap-23},
    {0, 1, -0x1.7147723e4dcbcp-14, -0x1.1860d4c2966cfp-68, 0x1.7147723e4dcbcp-14},
    {0, 4, 0x1.fdffd89ad38bcp-4, -0x1.3f74cc07baedfp-59, 0x1.fdffd89ad38bcp-4},
    {0, 10, -0x1.0820d2ca19643p+8, -0x1.73e75a7fa9ea1p-46, 0x1.0820d2ca19643p+8},
    {0, 20, 0x1.6cc507d4fe733p+19, 0x1.9cee2ee8ab009p-35, 0x1.6cc507d4fe733p+19},
    {0, 35, -0x1.3acc3afb75fcep+31, -0x1.0557a403d1d06p-26, 0x1.3acc3afb75fcep+31},
    {0, 56, 0x1.45b393e2241p+43, -0x1.48720e124b332p-12, 0x1.45b393e2241p+43},
    {0, 84, -0x1.8769ee9ab11a8p+55, 0x1.5e1392790348dp-1, 0x1.8769ee9ab11a8p+55},
    {0, 85, 0x0p+0, 0x0p+0, 0x1.8769ee9ab11a8p+55},
    {1, 0, 0x1.1f62738fa10dfp-42, 0x1.ce61e5e6a7a64p-98, 0x1.1f62738fa10dfp-42},
    {1, 1, 0x1.7989693fc6646p-33, 0x1.29269f011a098p-87, 0x1.7989693fc6646p-33},
    {1, 9, 0x1.04b3b380771fp-23, -0x1.63d88207b8e65p-78, 0x1.04b3b380771fp-23},
    {1, 15, -0x1.559549ed4561bp-14, 0x1.d38c7c93ed8ap-68, 0x1.559549ed4561bp-14},
    {1, 34, -0x1.61cfe9c0f9ddbp-3, -0x1.ec168f0f922ep-57, 0x1.61cfe9c0f9ddbp-3},
    {1, 49, 0x1.5aab5746ef61ap+8, 0x1.f11be4b42c2f4p-46, 0x1.5aab5746ef61ap+8},
    {1, 83, 0x1.2b3bd10e7dd25p+20, -0x1.d8b332a6075b3p-34, 0x1.2b3bd10e7dd25p+20},
    {1, 111, -0x1.e70f0fd269553p+31, -0x1.03b1d83d0ead1p-24, 0x1.e70f0fd269553p+31},
    {1, 164, -0x1.264a11e3f93b7p+44, -0x1.0a906dfad7d6fp-11, 0x1.264a11e3f93b7p+44},
    {1, 165, -0x1.5fce1294ad2ebp+56, 0x1.b78fa4a2eb1cep+1, 0x1.5fce1294ad2ebp+56},
    {1, 212, 0x0p+0, 0x0p+0, 0x1.5fce1294ad2ebp+56},
};
static const t_pair_ent t_pair_ent_29[] = {
    {0, 0, 0x1.80d5188fa8e5p-25, -0x1.a8950bf952697p-79, 0x1.80d5188fa8e5p-25},
    {0, 3, -0x1.822958d63951fp-13, -0x1.146464b6037c6p-67, 0x1.822958d63951fp-13},
    {0, 7, -0x1.801d233415b64p+1, 0x1.f28ad9bb6470bp-53, 0x1.801d233415b64p+1},
    {0, 19, 0x1.d95875eb641d3p+15, -0x1.5cdbcc7e87878p-39, 0x1.d95875eb641d3p+15},
    {0, 30, 0x1.113d48d12be67p+30, -0x1.f93ceb31ea7ddp-24, 0x1.113d48d12be67p+30},
    {0, 55, -0x1.121790e64535dp+45, -0x1.deb97c7bcb891p-9, 0x1.121790e64535dp+45},
    {0, 77, -0x1.880431135fcf6p+59, -0x1.d6355c0a1cc0cp+5, 0x1.880431135fcf6p+59},
    {0, 119, 0x1.c47a59ca63d35p+74, 0x1.abec82d64470bp+20, 0x1.c47a59ca63d35p+74},
    {0, 164, -0x1.d18988d9ed782p+89, 0x1.afed0a79c6a91p+35, 0x1.d18988d9ed782p+89},
    {0, 165, -0x1.0a2bb9511f342p+105, -0x1.513180699070fp+50, 0x1.0a2bb9511f342p+105},
    {0, 212, 0x1.08ba7068b55a9p+100, -0x1.d0d3ef5e42fbbp+45, 0x1.0a2bb9511f342p+105},
    {1, 0, 0x1.237e65b434c61p-51, -0x1.151c5d947f388p-106, 0x1.237e65b434c61p-51},
    {1, 3, 0x1.06ec2286232ep-39, -0x1.5dff130ec324dp-95, 0x1.06ec2286232ep-39},
    {1, 7, 0x1.0d3c3f1c5a2dfp-25, -0x1.6cec591777ae9p-79, 0x1.0d3c3f1c5a2dfp-25},
    {1, 19, -0x1.bfd6c3d13a63ap-13, -0x1.82e194805e26dp-67, 0x1.bfd6c3d13a63ap-13},
    {1, 30, -0x1.ec4b545301b2cp+1, 0x1.9eb7d6ce7af0cp-53, 0x1.ec4b545301b2cp+1},
    {1, 55, 0x1.45d3f7e466495p+16, 0x1.f6e13ceeb02c3p-38, 0x1.45d3f7e466495p+16},
    {1, 77, 0x1.9f6edad2633cfp+30, 0x1.4f9710038173cp-24, 0x1.9f6edad2633cfp+30},
    {1, 119, -0x1.998934eeb4cd6p+45, 0x1.c18334507e564p-10, 0x1.998934eeb4cd6p+45},
    {1, 156, -0x1.4272c61ef0215p+60, 0x1.581e4b76cec21p+4, 0x1.4272c61ef0215p+60},
    {1, 219, 0x1.61567cbc027c1p+75, 0x1.42ab4fd3c6436p+21, 0x1.61567cbc027c1p+75},
    {1, 285, -0x1.918d20220fcdcp+90, 0x1.9d8b71127dfadp+35, 0x1.918d20220fcdcp+90},
    {1, 272, -0x1.2a9c356e9792ap+84, 0x1.07847aee6dcc1p+29, 0x1.918d20220fcdcp+90},
};
static const t_pair_ent t_pair_ent_30[] = {
    {0, 0, 0x1.3ee08d3e35affp-29, -0x1.3d6de16f07435p-85, 0x1.3ee08d3e35affp-29},
    {0, 1, -0x1.55201b0137483p-20, 0x1.afe1f2ae76f29p-74, 0x1.55201b0137483p-20},
    {0, 4, 0x1.6ced0aa3c982bp-10, 0x1.1b72313b2eb68p-66, 0x1.6ced0aa3c982bp-10},
    {0, 10, -0x1.24ca506da92e8p+1, -0x1.3168e16c3c0dep-54, 0x1.24ca506da92e8p+1},
    {0, 20, 0x1.3937ec53d864fp+12, -0x1.363a66411a868p-48, 0x1.3937ec53d864fp+12},
    {0, 35, -0x1.a2d701a9bf048p+23, 0x1.ba105321b6b3ep-32, 0x1.a2d701a9bf048p+23},
    {0, 56, 0x1.500c0440cacddp+35, 0x1.bae47df9aab9cp-22, 0x1.500c0440cacddp+35},
    {0, 84, -0x1.3a8e76cefe47ap+47, -0x1.cb2786e81fbp-7, 0x1.3a8e76cefe47ap+47},
    {0, 120, 0x1.5080d86e45563p+59, -0x1.a6ffd79b12084p+4, 0x1.5080d86e45563p+59},
    {0, 165, -0x1.94faa0b818e45p+71, 0x1.8d12f1a20bbafp+16, 0x1.94faa0b818e45p+71},
    {0, 212, -0x0p+0, 0x0p+0, 0x1.94faa0b818e45p+71},
    {1, 0, 0x1.16fcc6d29e9b2p-47, -0x1.ca3235ff15734p-101, 0x1.16fcc6d29e9b2p-47},
    {1, 1, 0x1.29b513ce939b7p-38, -0x1.f53e0204ce107p-93, 0x1.29b513ce939b7p-38},
    {1, 9, 0x1.3e7a82d3926b9p-29, -0x1.87b4a974b36cdp-84, 0x1.3e7a82d3926b9p-29},
    {1, 15, -0x1.53d8a00602ea2p-20, 0x1.8b16b5daa2b66p-78, 0x1.53d8a00602ea2p-20},
    {1, 34, -0x1.10ab08d475afap-9, -0x1.524945a668a02p-63, 0x1.10ab08d475afap-9},
    {1, 49, 0x1.b470c649dcfc8p+1, 0x1.a4d9e71e37cc3p-54, 0x1.b470c649dcfc8p+1},
    {1, 83, 0x1.23ce99ac1d1ap+13, 0x1.bbefdef9beef2p-41, 0x1.23ce99ac1d1ap+13},
    {1, 111, -0x1.853a013ed8364p+24, -0x1.919f934676d18p-36, 0x1.853a013ed8364p+24},
    {1, 164, -0x1.6c55d402d8adp+36, -0x1.841f01c0b9f69p-18, 0x1.6c55d402d8adp+36},
    {1, 209, 0x1.542cf795c07d6p+48, -0x1.ea55912a2bf8fp-8, 0x1.542cf795c07d6p+48},
    {1, 285, 0x1.99660e83e88b5p+60, -0x1.e00ab39f831c6p+5, 0x1.99660e83e88b5p+60},
    {1, 272, 0x0p+0, 0x0p+0, 0x1.99660e83e88b5p+60},
};
static const t_pair_ent t_pair_ent_31[] = {
    {0, 0, 0x1.022511439ebb8p-35, -0x1.964302c4d5f6ep-90, 0x1.022511439ebb8p-35},
    {0, 3, 0x1.65b227d16f07p-33, 0x1.afb172abb2d71p-88, 0x1.65b227d16f07p-33},
    {0, 6, -0x1.16cbdf71fd59cp-29, 0x1.19d0dddc336a6p-83, 0x1.16cbdf71fd59cp-29},
    {0, 15, -0x1.4bfc8cf4c7d8ep-25, 0x1.971c2aca4c77dp-79, 0x1.4bfc8cf4c7d8ep-25},
    {0, 25, 0x1.ba96d91e8efe2p-21, -0x1.b6cf14d9110b3p-75, 0x1.ba96d91e8efe2p-21},
    {0, 44, 0x1.0231e9e6ddfc7p-15, -0x1.00d7840d3a382p-70, 0x1.0231e9e6ddfc7p-15},
    {0, 70, 0x1.089335d80898p-10, 0x1.223bd6811a726p-67, 0x1.089335d80898p-10},
    {0, 98, -0x1.9deb617eda103p-5, -0x1.59cc1a8efa21cp-61, 0x1.9deb617eda103p-5},
    {0, 140, -0x1.4bfc6ab953948p+1, 0x1.600ebc652452ap-53, 0x1.4bfc6ab953948p+1},
    {0, 185, 0x1.1020d2847eb06p+7, -0x1.fd1cd2dc39249p-47, 0x1.1020d2847eb06p+7},
    {0, 212, 0x0p+0, 0x0p+0, 0x1.1020d2847eb06p+7},
    {1, 0, 0x1.583170dd14905p-41, -0x1.0bc99fa6896b3p-95, 0x1.583170dd14905p-41},
    {1, 3, -0x1.dced842c46189p-39, -0x1.213cdacb3171dp-98, 0x1.dced842c46189p-39},
    {1, 7, 0x1.02250de16e0adp-35, -0x1.45fa116c49372p-91, 0x1.02250de16e0adp-35},
    {1, 10, -0x1.018a7cbd5d2f3p-32, 0x1.1226ad0c5ae0dp-87, 0x1.018a7cbd5d2f3p-32},
    {1, 30, -0x1.2269a800ae3e9p-28, -0x1.2a56a60cfc647p-84, 0x1.2269a800ae3e9p-28},
    {1, 37, 0x1.485d4d0943187p-24, 0x1.985a65aa76884p-79, 0x1.485d4d0943187p-24},
    {1, 77, 0x1.9864898c46f8ep-19, -0x1.8a6d0eff5bdedp-76, 0x1.9864898c46f8ep-19},
    {1, 84, 0x1.6a058872d7af7p-14, -0x1.37104e9a0353p-69, 0x1.6a058872d7af7p-14},
    {1, 156, -0x1.4f02700cdb6fcp-8, -0x1.674c6804d7c5p-64, 0x1.4f02700cdb6fcp-8},
    {1, 219, -0x1.a43f145d65eeep-3, -0x1.3a1ea5fd5d8bcp-58, 0x1.a43f145d65eeep-3},
    {1, 275, 0x1.eea98c7b5b1f2p+3, -0x1.4ec8c3061c983p-52, 0x1.eea98c7b5b1f2p+3},
    {1, 272, 0x1.2f49504bae659p+1, -0x1.e1ae376d8262p-54, 0x1.eea98c7b5b1f2p+3},
};
static const t_pair_ent t_pair_ent_32[] = {
    {0, 0, 0x1.c1c49683faf2p-25, 0x1.3e07fd4c09c9cp-79, 0x1.c1c49683faf2p-25},
    {0, 3, 0x1.1fd9f9d08d656p-25, -0x1.55fde8478b63fp-79, 0x1.1fd9f9d08d656p-25},
    {0, 7, -0x1.0c15236275171p+2, 0x1.c1f7ceba35736p-52, 0x1.0c15236275171p+2},
    {0, 19, -0x1.cf3f266022ab1p+3, 0x1.b0756099509abp-53, 0x1.cf3f266022ab1p+3},
    {0, 30, 0x1.af6e9da3d433fp+30, -0x1.51e4a4ec6b09dp-24, 0x1.af6e9da3d433fp+30},
    {0, 55, 0x1.71cc86d681a19p+33, 0x1.3725006d6c2ddp-21, 0x1.71cc86d681a19p+33},
    {0, 77, -0x1.5866efde950a9p+60, -0x1.772a001a7d9edp+6, 0x1.5866efde950a9p+60},
    {0, 119, -0x1.c204cbbb615c6p+63, -0x1.919237b86fc5cp+9, 0x1.c204cbbb615c6p+63},
    {0, 156, 0x1.a31cd426f2ccbp+90, 0x1.0061164584832p+35, 0x1.a31cd426f2ccbp+90},
    {0, 219, 0x1.7257d7d2f99bdp+94, -0x1.a64063e11fcep+40, 0x1.7257d7d2f99bdp+94},
    {0, 212, 0x1.6c120e78d31acp+60, -0x1.e81f830ebc48fp+6, 0x1.7257d7d2f99bdp+94},
    {1, 0, 0x1.f70e91939e3c5p-52, -0x1.d8fbf5bff17bep-107, 0x1.f70e91939e3c5p-52},
    {1, 3, -0x1.41f4d7da4238ap-52, 0x1.87e4efefe182dp-110, 0x1.41f4d7da4238ap-52},
    {1, 7, 0x1.2bd864600926cp-25, -0x1.26b9715e01867p-80, 0x1.2bd864600926cp-25},
    {1, 19, 0x1.596bf8931169dp-25, 0x1.46db83ce8c0b5p-80, 0x1.596bf8931169dp-25},
    {1, 30, -0x1.41b2f74e0d3c5p+2, -0x1.65527af1534acp-54, 0x1.41b2f74e0d3c5p+2},
    {1, 55, -0x1.4ae3f6d63fb9fp+4, -0x1.2146ff16ad3fp-54, 0x1.4ae3f6d63fb9fp+4},
    {1, 77, 0x1.342a70a370a4dp+31, 0x1.2df45548a768dp-27, 0x1.342a70a370a4dp+31},
    {1, 119, 0x1.1f9f1389d912p+34, 0x1.fd93ae8205ebfp-21, 0x1.1f9f1389d912p+34},
    {1, 156, -0x1.0bde48d130b46p+61, -0x1.1581b9b8389dfp+7, 0x1.0bde48d130b46p+61},
    {1, 219, -0x1.703278245352ap+64, 0x1.c30178687fd8cp+9, 0x1.703278245352ap+64},
    {1, 275, 0x1.56e90ab43177cp+91, -0x1.297cf034d1d65p+34, 0x1.56e90ab43177cp+91},
    {1, 272, 0x1.4647816029db4p+61, 0x1.7274a9619e04cp+7, 0x1.56e90ab43177cp+91},
};
static const t_pair_ent t_pair_ent_33[] = {
    {0, 0, 0x1.664ac4166fc9ap-3, -0x1.f9a3daf432113p-57, 0x1.664ac4166fc9ap-3},
    {0, 3, -0x1.240c4858a2d43p-5, 0x1.633b2e6b9f66bp-60, 0x1.240c4858a2d43p-5},
    {0, 9, 0x1.ab85784b5e561p-7, -0x1.deb9add932393p-62, 0x1.ab85784b5e561p-7},
    {0, 19, -0x1.93eacdee014f1p-8, -0x1.52a9286fc7583p-63, 0x1.93eacdee014f1p-8},
    {0, 29, 0x1.563f1318e527bp-8, 0x1.e640981eb606ap-65, 0x1.563f1318e527bp-8},
    {0, 49, -0x1.5966ce3b83cfdp-8, 0x1.be180a34746e7p-64, 0x1.5966ce3b83cfdp-8},
    {0, 76, 0x1.6b8aa3b50aeacp-8, 0x1.cdd838b1fae5p-63, 0x1.6b8aa3b50aeacp-8},
    {0, 119, 0x1.0331650112d88p-7, 0x1.544bd8538576cp-62, 0x1.0331650112d88p-7},
    {0, 164, -0x1.1fe243dc4fafep-6, 0x1.cc84c209a1019p-60, 0x1.1fe243dc4fafep-6},
    {0, 219, 0x1.234aee642ef7ap-5, 0x1.7c3f3900259e4p-59, 0x1.234aee642ef7ap-5},
    {0, 212, -0x1.993485ea600c7p-7, 0x1.d87ce5c00466cp-61, 0x1.234aee642ef7ap-5},
    {1, 0, 0x1.c2e4249a816f7p+1, 0x1.04365a2f3111ap-53, 0x1.c2e4249a816f7p+1},
    {1, 3, 0x1.6a97e5ee0be4p-1, -0x1.df9eb7c8b3d9dp-57, 0x1.6a97e5ee0be4p-1},
    {1, 7, 0x1.4a34e9e0dbca2p-3, -0x1.7ed4717b6c3eep-57, 0x1.4a34e9e0dbca2p-3},
    {1, 10, -0x1.089f544acf8dfp-5, -0x1.10e89392fcb7cp-60, 0x1.089f544acf8dfp-5},
    {1, 22, 0x1.28c01d1278901p-6, 0x1.6eac965d06157p-60, 0x1.28c01d1278901p-6},
    {1, 35, 0x1.30a931d24be0fp-6, -0x1.92ae32781ee0ep-62, 0x1.30a931d24be0fp-6},
    {1, 78, 0x1.0373ddd30824ep-6, 0x1.80a2cc6be06dcp-62, 0x1.0373ddd30824ep-6},
    {1, 112, 0x1.6b0cbc5587536p-6, -0x1.1abc24da1e53dp-60, 0x1.6b0cbc5587536p-6},
    {1, 157, -0x1.9b14dc164006cp-6, 0x1.2ce11d360fa04p-61, 0x1.9b14dc164006cp-6},
    {1, 167, -0x1.58ec313114296p-5, -0x1.e387a7b4f1996p-63, 0x1.58ec313114296p-5},
    {1, 220, -0x1.90d9f5393609p-4, -0x1.ce1af85dff20fp-58, 0x1.90d9f5393609p-4},
    {1, 272, -0x1.198bb1be8072bp-6, 0x1.d6c3513da22bdp-60, 0x1.90d9f5393609p-4},
};
static const t_pair_ent t_pair_ent_34[] = {
    {0, 0, 0x1.29f651ab7123dp-3, 0x1.f9bbebe7b41c4p-57, 0x1.29f651ab7123dp-3},
    {0, 1, -0x1.bb42f8243be8cp-6, -0x1.fc63af51365d9p-60, 0x1.bb42f8243be8cp-6},
    {0, 4, 0x1.49b52affbdcacp-7, 0x1.2679700171defp-63, 0x1.49b52affbdcacp-7},
    {0, 10, -0x1.6fdd9e8ff4786p-8, 0x1.0667e8c0c033ep-63, 0x1.6fdd9e8ff4786p-8},
    {0, 20, 0x1.11a066ad0109dp-8, 0x1.52f64f1cf7b8p-64, 0x1.11a066ad0109dp-8},
    {0, 35, -0x1.fcd2d688e8dfdp-9, 0x1.7a00cecd1c44cp-63, 0x1.fcd2d688e8dfdp-9},
    {0, 56, 0x1.1bdb086bb21fap-8, 0x1.a0885f804e35bp-62, 0x1.1bdb086bb21fap-8},
    {0, 84, -0x1.717dd4407d154p-8, -0x1.a0923dbe12fb4p-63, 0x1.717dd4407d154p-8},
    {0, 120, 0x1.12d5fcab43abcp-7, -0x1.70f4a24283b1ap-62, 0x1.12d5fcab43abcp-7},
    {0, 165, -0x1.cbf713b53e66fp-7, 0x1.092643613ebb5p-61, 0x1.cbf713b53e66fp-7},
    {0, 212, -0x0p+0, 0x0p+0, 0x1.cbf713b53e66fp-7},
    {1, 0, 0x1.0e88133b7151bp+2, 0x1.534a17d455d8cp-57, 0x1.0e88133b7151bp+2},
    {1, 1, 0x1.8eb5f7d9ac5ffp-1, 0x1.d402fde72c205p-55, 0x1.8eb5f7d9ac5ffp-1},
    {1, 9, 0x1.2891e0d6e70a9p-3, -0x1.f9d099709f7b3p-59, 0x1.2891e0d6e70a9p-3},
    {1, 15, -0x1.b50c32de57c7ap-6, 0x1.89566834741f6p-61, 0x1.b50c32de57c7ap-6},
    {1, 34, -0x1.e7a0e07dd2b74p-7, 0x1.f5645dd9cf835p-62, 0x1.e7a0e07dd2b74p-7},
    {1, 49, 0x1.0d73f9d35014p-7, -0x1.3809c6bdc43cbp-61, 0x1.0d73f9d35014p-7},
    {1, 83, 0x1.f5100af8ea6ccp-8, -0x1.19292ea18a9fp-65, 0x1.f5100af8ea6ccp-8},
    {1, 111, -0x1.cd6b286116c46p-8, 0x1.4932104f80f53p-63, 0x1.cd6b286116c46p-8},
    {1, 164, -0x1.2c4fc4af3f674p-7, 0x1.3806f521293e5p-63, 0x1.2c4fc4af3f674p-7},
    {1, 209, 0x1.83229a9c8a3bcp-7, 0x1.cf1ec2737b325p-61, 0x1.83229a9c8a3bcp-7},
    {1, 285, 0x1.43f45ef62730bp-6, 0x1.e6f4c8f2df177p-61, 0x1.43f45ef62730bp-6},
    {1, 272, 0x0p+0, 0x0p+0, 0x1.43f45ef62730bp-6},
};
static const t_pair_ent t_pair_ent_35[] = {
    {0, 0, 0x1.28945b7e4215fp-3, 0x1.d8f2b41cdba06p-57, 0x1.28945b7e4215fp-3},
    {0, 3, 0x1.5f536b8c99ad3p-6, -0x1.a6ecb394fa66p-61, 0x1.5f536b8c99ad3p-6},
    {0, 6, -0x1.d4334090b4c93p-8, 0x1.a389442a7c14dp-65, 0x1.d4334090b4c93p-8},
    {0, 15, -0x1.dca1d033a7871p-9, 0x1.004b3d1b9788cp-63, 0x1.dca1d033a7871p-9},
    {0, 25, 0x1.0f9d29e98084bp-9, 0x1.febb6ea714b0fp-63, 0x1.0f9d29e98084bp-9},
    {0, 44, 0x1.0eec837d6db5cp-9, 0x1.fbfd581b263f2p-63, 0x1.0eec837d6db5cp-9},
    {0, 70, 0x1.daace62ab9b95p-10, 0x1.db1f484d5f95fp-64, 0x1.daace62ab9b95p-10},
    {0, 98, -0x1.3d6ed712669d8p-9, -0x1.57ce430ba34d3p-63, 0x1.3d6ed712669d8p-9},
    {0, 140, -0x1.b350cffc41acfp-9, -0x1.298acc72ac818p-63, 0x1.b350cffc41acfp-9},
    {0, 185, 0x1.310dc5fc2d804p-8, 0x1.35f3ec46588dcp-62, 0x1.310dc5fc2d804p-8},
    {0, 212, 0x0p+0, 0x0p+0, 0x1.310dc5fc2d804p-8},
    {1, 0, 0x1.0fc7f3d7cf27ap+2, -0x1.3513ed13ad36p-54, 0x1.0fc7f3d7cf27ap+2},
    {1, 3, -0x1.3efb86304e1fap-1, -0x1.7003c3de86fbbp-55, 0x1.3efb86304e1fap-1},
    {1, 7, 0x1.2734db11d25f6p-3, -0x1.d4dd1ca10b1bcp-57, 0x1.2734db11d25f6p-3},
    {1, 10, -0x1.f58485afbf369p-6, 0x1.8958204c55b2ep-62, 0x1.f58485afbf369p-6},
    {1, 30, -0x1.e0ef501961ffep-7, 0x1.6bd7f7734aef8p-61, 0x1.e0ef501961ffep-7},
    {1, 37, 0x1.ca356f3c2c727p-8, -0x1.806acaf102cf1p-63, 0x1.ca356f3c2c727p-8},
    {1, 77, 0x1.e9a721a497d2ep-8, -0x1.1ed1ec053329ep-62, 0x1.e9a721a497d2ep-8},
    {1, 84, 0x1.6c59b38a24e6ap-8, 0x1.fa019b8f097d4p-63, 0x1.6c59b38a24e6ap-8},
    {1, 156, -0x1.22c84c6ebd3bcp-7, -0x1.763b3f9ed3265p-61, 0x1.22c84c6ebd3bcp-7},
    {1, 219, -0x1.3723be05db70bp-7, 0x1.ea80d4ed55d5bp-61, 0x1.3723be05db70bp-7},
    {1, 275, 0x1.36ccbf522acfbp-6, 0x1.7c6c6e0925a3dp-61, 0x1.36ccbf522acfbp-6},
    {1, 272, 0x1.75b3ce594fa97p-9, -0x1.daf38235dc4e4p-63, 0x1.36ccbf522acfbp-6},
};
static const t_pair_ent t_pair_ent_36[] = {
    {0, 0, 0x1.1cad178a6225dp-4, -0x1.5e58b988d1ad1p-58, 0x1.1cad178a6225dp-4},
    {0, 3, -0x1.dfc33f0bc8829p-7, 0x1.24907db8c8ffdp-64, 0x1.dfc33f0bc8829p-7},
    {0, 9, 0x1.6b04abe9ddd74p-8, -0x1.e174876bb43e2p-64, 0x1.6b04abe9ddd74p-8},
    {0, 19, -0x1.628fb2959bf7bp-9, -0x1.117789deb93fdp-65, 0x1.628fb2959bf7bp-9},
    {0, 29, 0x1.3693275fb4cf7p-9, 0x1.51e0b17782058p-63, 0x1.3693275fb4cf7p-9},
    {0, 49, -0x1.4406b215b06dbp-9, 0x1.8319768c48747p-68, 0x1.4406b215b06dbp-9},
    {0, 76, 0x1.60906db196a9fp-9, 0x1.4da6de28dd5fdp-65, 0x1.60906db196a9fp-9},
    {0, 119, 0x1.03db950cf6857p-8, -0x1.a327706d5f6fp-66, 0x1.03db950cf6857p-8},
    {0, 164, -0x1.2a5f3f3d5ae4ep-7, 0x1.70f6e74a04f1ap-61, 0x1.2a5f3f3d5ae4ep-7},
    {0, 219, 0x1.381a87a489cecp-6, -0x1.8d1cae62fdc94p-60, 0x1.381a87a489cecp-6},
    {0, 212, -0x1.b670aea1fc488p-8, 0x1.3bbd99b71a34fp-63, 0x1.381a87a489cecp-6},
    {1, 0, 0x1.4e3d83a39eaa1p+0, -0x1.867fd02b32f3ep-56, 0x1.4e3d83a39eaa1p+0},
    {1, 3, 0x1.17812d4d26877p-2, 0x1.ebc4d6bee55cbp-56, 0x1.17812d4d26877p-2},
    {1, 7, 0x1.0703c0d0c3063p-4, 0x1.dd6df51022d7cp-58, 0x1.0703c0d0c3063p-4},
    {1, 10, -0x1.b656c8d1728bbp-7, 0x1.9dd49d99bc283p-65, 0x1.b656c8d1728bbp-7},
    {1, 22, 0x1.ff043c81cb853p-8, -0x1.c2bc243fbb13dp-63, 0x1.ff043c81cb853p-8},
    {1, 35, 0x1.0ed6653d8cfedp-7, 0x1.919f31cf22bfbp-62, 0x1.0ed6653d8cfedp-7},
    {1, 78, 0x1.dfbd23903cf74p-8, 0x1.6b7f4b9c82fd9p-64, 0x1.dfbd23903cf74p-8},
    {1, 112, 0x1.5a6b382154cd7p-7, -0x1.b0e2f9fdbe6efp-61, 0x1.5a6b382154cd7p-7},
    {1, 157, -0x1.972d70dede185p-7, 0x1.44f3a8b129115p-62, 0x1.972d70dede185p-7},
    {1, 167, -0x1.6530c84489748p-6, -0x1.307f0a447743p-60, 0x1.6530c84489748p-6},
    {1, 220, -0x1.abc264e36d35bp-5, 0x1.25ace22539547p-64, 0x1.abc264e36d35bp-5},
    {1, 272, -0x1.3eb7f2cafb19p-7, 0x1.e21c3d98f3fb4p-62, 0x1.abc264e36d35bp-5},
};
static const t_pair_ent t_pair_ent_37[] = {
    {0, 0, 0x1.1a83dda46e633p+3, -0x1.ca0531721b13p-51, 0x1.1a83dda46e633p+3},
    {0, 3, 0x1.bd08a6542d78ep-1, 0x1.12aae186f7f5ap-55, 0x1.bd08a6542d78ep-1},
    {0, 2, -0x0p+0, 0x0p+0, 0x1.bd08a6542d78ep-1},
    {1, 0, 0x1.a122a6db884b8p+3, -0x1.8b8a152bf5a92p-53, 0x1.a122a6db884b8p+3},
    {1, 3, -0x1.444b23e0e5175p+0, 0x1.f039cfe63ad29p-54, 0x1.444b23e0e5175p+0},
    {1, 7, 0x1.7b2f9e51a8c29p+2, 0x1.b79b916c7813dp-52, 0x1.7b2f9e51a8c29p+2},
    {1, 4, 0x1.787ca323b02d5p+2, -0x1.2eee37305bef3p-53, 0x1.7b2f9e51a8c29p+2},
};
static const t_pair_ent t_pair_ent_38[] = {
    {0, 0, 0x1.0e69540c2838dp+1, -0x1.0b68b924cc3p-53, 0x1.0e69540c2838dp+1},
    {1, 0, 0x1.3fedd4b60986fp+2, 0x1.0fe81398ae349p-54, 0x1.3fedd4b60986fp+2},
};
static const t_pair_ent t_pair_ent_39[] = {
    {0, 0, 0x1.0e69540c2838dp+1, 0x1.f87460724e369p-55, 0x1.0e69540c2838dp+1},
};
static const t_pair_ent t_pair_ent_40[] = {
    {0, 0, 0x1.c8284d4cb8dc7p-6, -0x1.83ef9b370c9d3p-61, 0x1.c8284d4cb8dc7p-6},
    {0, 3, 0x1.cd994f1fc71cap-6, 0x1.02be42bc54cacp-60, 0x1.cd994f1fc71cap-6},
    {0, 6, -0x1.06bf265b5680ap-4, 0x1.cd58747742907p-60, 0x1.06bf265b5680ap-4},
    {0, 15, -0x1.c8fb9d15bc2cdp-3, -0x1.4886987135298p-57, 0x1.c8fb9d15bc2cdp-3},
    {0, 25, 0x1.bceae958ce596p-1, -0x1.1a6bd777c7a1ap-55, 0x1.bceae958ce596p-1},
    {0, 44, 0x1.7b19f38b32f4fp+2, -0x1.ec4f162726f27p-52, 0x1.7b19f38b32f4fp+2},
    {0, 70, 0x1.1bb1e18155262p+5, 0x1.3de7eae1041e3p-49, 0x1.1bb1e18155262p+5},
    {0, 98, -0x1.441e44c73246ap+8, 0x1.e83bd1727232fp-46, 0x1.441e44c73246ap+8},
    {0, 140, -0x1.7ba152de08f3bp+11, 0x1.cc49f6898b337p-43, 0x1.7ba152de08f3bp+11},
    {0, 185, 0x1.c6444a1c399fep+14, 0x1.35c9c886decfdp-42, 0x1.c6444a1c399fep+14},
    {0, 247, 0x1.8a3281b122dbbp+18, 0x1.aff1c876b97c4p-36, 0x1.8a3281b122dbbp+18},
    {0, 340, -0x1.1256ec3e47b56p+22, 0x1.55d3876a531f3p-32, 0x1.1256ec3e47b56p+22},
    {0, 399, -0x1.1b5aef8fa7576p+26, 0x1.571b9298988aap-30, 0x1.1b5aef8fa7576p+26},
    {0, 520, 0x1.1cd03eeb0cb8ap+30, 0x1.7c809b079fa3bp-24, 0x1.1cd03eeb0cb8ap+30},
    {0, 587, -0x1.1396018e5104fp+34, -0x1.002bbce22a385p-24, 0x1.1396018e5104fp+34},
    {0, 757, -0x1.90b7f9252f6c1p+38, -0x1.4724008c36f0ep-17, 0x1.90b7f9252f6c1p+38},
    {0, 906, -0x1.b05550f7f4616p+42, -0x1.f722693b49bbcp-13, 0x1.b05550f7f4616p+42},
    {0, 1059, 0x1.635fdb2a7365cp+47, -0x1.d453d3a0cc9abp-7, 0x1.635fdb2a7365cp+47},
    {0, 1275, -0x1.07f2e2d5282f3p+52, -0x1.d66a8207f633ap-2, 0x1.07f2e2d5282f3p+52},
    {0, 1465, 0x1.898fce05b52efp+56, -0x1.8bf4facd5d449p+2, 0x1.898fce05b52efp+56},
    {0, 1692, 0x1.b9e4ad45957dap+61, -0x1.79eaf1b1967bep+7, 0x1.b9e4ad45957dap+61},
    {0, 1980, -0x1.8b48e3d2e14fap+66, -0x1.2a94f1aa8a5cap+11, 0x1.8b48e3d2e14fap+66},
    {0, 2254, -0x1.97b4f807a7113p+71, 0x1.d4b01dd0b38ebp+13, 0x1.97b4f807a7113p+71},
    {0, 2530, 0x1.07cfc6feaad55p+77, -0x1.3d5794bd2cafcp+22, 0x1.07cfc6feaad55p+77},
    {0, 2899, -0x1.670d9332097b3p+82, 0x1.7cbe21c7378cp+26, 0x1.670d9332097b3p+82},
    {0, 3224, 0x1.ad8dde790f339p+87, -0x1.136c487716e12p+32, 0x1.ad8dde790f339p+87},
    {0, 3653, -0x1.406a23b9c0d32p+93, -0x1.7e4ee6fe5e2d6p+39, 0x1.406a23b9c0d32p+93},
    {0, 4059, -0x1.c11bc87a95c83p+98, 0x1.7420eb7897fe4p+44, 0x1.c11bc87a95c83p+98},
    {0, 4465, 0x1.26b405f0792ep+104, 0x1.bbd25265a1735p+49, 0x1.26b405f0792ep+104},
    {0, 4959, 0x1.7d67fecf06e59p+109, 0x1.b6aa83959623fp+52, 0x1.7d67fecf06e59p+109},
    {0, 5455, 0x1.848cbc1d08198p+115, -0x1.cd8245fee22b1p+58, 0x1.848cbc1d08198p+115},
    {0, 5951, -0x1.d99478b9ccfbap+120, 0x1.c921153537f26p+65, 0x1.d99478b9ccfbap+120},
    {0, 6479, 0x1.0944aa714aaddp+126, -0x1.2949c86013603p+70, 0x1.0944aa714aaddp+126},
    {0, 7139, -0x1.60e2e11916337p+132, 0x1.837b74f4a6106p+77, 0x1.60e2e11916337p+132},
    {0, 7734, 0x1.a05ec2e1b63bep+137, 0x1.c625345a7c7f5p+83, 0x1.a05ec2e1b63bep+137},
    {0, 7312, 0x0p+0, 0x0p+0, 0x1.a05ec2e1b63bep+137},
    {1, 0, 0x1.22cce47a84917p-6, -0x1.482d1d04595abp-61, 0x1.22cce47a84917p-6},
    {1, 3, -0x1.1abab3aa3e3ebp-6, 0x1.92cd10d824602p-60, 0x1.1abab3aa3e3ebp-6},
    {1, 7, 0x1.bf08c6a23d5aap-6, 0x1.e63f7694960e9p-62, 0x1.bf08c6a23d5aap-6},
    {1, 10, -0x1.3fe354c93d334p-5, 0x1.08853c5478536p-59, 0x1.3fe354c93d334p-5},
    {1, 30, -0x1.0145d594c3cdcp-3, -0x1.7db5175cc4f1ap-58, 0x1.0145d594c3cdcp-3},
    {1, 37, 0x1.8d39e3ad3be91p-2, -0x1.7100f74bc8f2fp-56, 0x1.8d39e3ad3be91p-2},
    {1, 77, 0x1.717ccdf9704c8p+1, 0x1.902b6c09129ccp-54, 0x1.717ccdf9704c8p+1},
    {1, 113, 0x1.be98ce7f20fe3p+3, 0x1.a71302d8553a7p-51, 0x1.be98ce7f20fe3p+3},
    {1, 156, -0x1.34eec0246975cp+7, 0x1.afc1521cd1541p-48, 0x1.34eec0246975cp+7},
    {1, 219, -0x1.17ed409d8a7e7p+10, 0x1.6eaa42d0fa3f5p-44, 0x1.17ed409d8a7e7p+10},
    {1, 275, 0x1.cff0118728243p+13, -0x1.b55cf369f6c9fp-41, 0x1.cff0118728243p+13},
    {1, 288, 0x1.1146a67a61f05p+17, -0x1.ff81e0bec1bd6p-38, 0x1.1146a67a61f05p+17},
    {1, 442, -0x1.110efa09ad609p+21, 0x1.278e8d68110fcp-34, 0x1.110efa09ad609p+21},
    {1, 455, 0x1.be8a26e8e7c7ap+24, 0x1.fa85f88d4a35cp-30, 0x1.be8a26e8e7c7ap+24},
    {1, 665, 0x1.cf0fd13e30f25p+28, 0x1.5f5cdeda5e214p-27, 0x1.cf0fd13e30f25p+28},
    {1, 682, -0x1.82ec55da0f775p+32, -0x1.cdd7d8b0d7476p-22, 0x1.82ec55da0f775p+32},
    {1, 952, -0x1.0aecf303f2479p+37, 0x1.f46cd711b4edbp-17, 0x1.0aecf303f2479p+37},
    {1, 1139, -0x1.edd187daf80bep+40, -0x1.a6ced9c5b845ap-18, 0x1.edd187daf80bep+40},
    {1, 1311, 0x1.911aba2202f9p+45, 0x1.2a1bf0f1e5ce4p-11, 0x1.911aba2202f9p+45},
    {1, 1330, 0x1.d1f67b5e5b2b9p+49, -0x1.2954a99eee50bp-5, 0x1.d1f67b5e5b2b9p+49},
    {1, 1750, -0x1.7c54af5951b2ap+54, 0x1.b06db0ae80153p+0, 0x1.7c54af5951b2ap+54},
    {1, 2001, 0x1.0caad0be23acbp+59, -0x1.c38c358610986p+5, 0x1.0caad0be23acbp+59},
    {1, 2254, -0x1.f33b4e69a710bp+63, 0x1.92e3e3e708be9p+9, 0x1.f33b4e69a710bp+63},
    {1, 2599, 0x1.d2caf41aed478p+68, 0x1.41459ca55dee8p+14, 0x1.d2caf41aed478p+68},
    {1, 2852, 0x1.b60849f66e4cp+73, 0x1.d810737873a05p+19, 0x1.b60849f66e4cp+73},
    {1, 3249, -0x1.1af4c8e2c72d3p+79, -0x1.14824c94e7f91p+24, 0x1.1af4c8e2c72d3p+79},
    {1, 3600, 0x1.0b0c78e6e1bc1p+84, -0x1.d98456f53dd81p+30, 0x1.0b0c78e6e1bc1p+84},
    {1, 4059, -0x1.88318f89b55e8p+89, 0x1.098b6e37bff27p+34, 0x1.88318f89b55e8p+89},
    {1, 4494, -0x1.018d17ac62297p+95, -0x1.050e1f9c1946dp+41, 0x1.018d17ac62297p+95},
    {1, 4929, 0x1.575ba49db84c5p+100, 0x1.a9510021a9fd7p+46, 0x1.575ba49db84c5p+100},
    {1, 5394, -0x1.6a2f2e482a163p+105, -0x1.99aee9ded9a34p+50, 0x1.6a2f2e482a163p+105},
    {1, 5983, 0x1.8268a474ab80bp+111, -0x1.b7e170b2ff0d4p+57, 0x1.8268a474ab80bp+111},
    {1, 6511, -0x1.a87db1d164961p+116, 0x1.1d308d27e7dcbp+61, 0x1.a87db1d164961p+116},
    {1, 7105, -0x1.1a8969e252b07p+122, 0x1.2761f96a3faedp+68, 0x1.1a8969e252b07p+122},
    {1, 7769, -0x1.2131c4a691413p+128, 0x1.d6bd563f347d8p+74, 0x1.2131c4a691413p+128},
    {1, 8435, -0x1.a577e5ea4535cp+133, -0x1.dc2973efefd9bp+79, 0x1.a577e5ea4535cp+133},
    {1, 7947, 0x1.85aa6db66d75cp+115, 0x1.7bc6d5caf09d1p+56, 0x1.a577e5ea4535cp+133},
};
static const t_pair_ent t_pair_ent_41[] = {
    {0, 0, 0x1.6d4954c6293bdp+3, -0x1.f1b7b29327ea4p-51, 0x1.6d4954c6293bdp+3},
    {0, 3, -0x1.3d1ee5a72b29fp+1, 0x1.4945696b45e4cp-54, 0x1.3d1ee5a72b29fp+1},
    {0, 7, -0x1.b5d32233e4814p+1, 0x1.6c7a515d2faedp-53, 0x1.b5d32233e4814p+1},
    {0, 19, 0x1.e6e7e01f8e13bp+1, 0x1.41f8b6e0e1d77p-56, 0x1.e6e7e01f8e13bp+1},
    {0, 30, 0x1.6e6f58ade0283p+2, -0x1.7d774841a9668p-55, 0x1.6e6f58ade0283p+2},
    {0, 55, -0x1.6c449b89a73d6p+3, -0x1.0e9d76a45015ap-51, 0x1.6c449b89a73d6p+3},
    {0, 77, -0x1.338b8f31e1358p+4, 0x1.f1160a354b643p-50, 0x1.338b8f31e1358p+4},
    {0, 119, 0x1.97d6a270e0673p+5, -0x1.7d3286f26f5d3p-50, 0x1.97d6a270e0673p+5},
    {0, 156, 0x1.8b1af5a7bf2d3p+6, -0x1.5137299a864c3p-48, 0x1.8b1af5a7bf2d3p+6},
    {0, 219, -0x1.2e02b681e9138p+8, -0x1.68b5195814e8fp-48, 0x1.2e02b681e9138p+8},
    {0, 275, -0x1.57bec20d3c2b6p+9, 0x1.a10490de50272p-52, 0x1.57bec20d3c2b6p+9},
    {0, 363, 0x1.1299f1748a0d2p+11, 0x1.fc2f06d87b2f8p-44, 0x1.1299f1748a0d2p+11},
    {0, 442, 0x1.7a098ba211e7ep+12, -0x1.eff2d43211f38p-42, 0x1.7a098ba211e7ep+12},
    {0, 455, -0x1.264153967a8f9p+14, -0x1.861fd8ec043f7p-40, 0x1.264153967a8f9p+14},
    {0, 679, 0x1.2fcb2c99113f4p+16, -0x1.764944fcc8a2ap-38, 0x1.2fcb2c99113f4p+16},
    {0, 680, 0x1.db832fab7106ep+17, -0x1.408796b0e3a05p-40, 0x1.db832fab7106ep+17},
    {0, 968, -0x1.188146a8101c1p+20, 0x1.9291eade28c0cp-34, 0x1.188146a8101c1p+20},
    {0, 969, -0x1.b9beedb4d097bp+21, 0x1.f4ffd04b3e11bp-38, 0x1.b9beedb4d097bp+21},
    {0, 1329, 0x1.1c233dce3a45ep+24, 0x1.cf41b14b95f12p-30, 0x1.1c233dce3a45ep+24},
    {0, 1232, 0x1.171d1c1d4ebfdp+13, 0x1.b6c6e1575201cp-44, 0x1.1c233dce3a45ep+24},
    {1, 0, 0x1.b92df3c617ba6p+4, 0x1.ac0a98d89f74fp-50, 0x1.b92df3c617ba6p+4},
    {1, 3, 0x1.65280893adfcdp+2, 0x1.9cc7b10599d42p-52, 0x1.65280893adfcdp+2},
    {1, 7, 0x1.f5ce9eb9818eep+2, -0x1.7d20c2cee572ep-53, 0x1.f5ce9eb9818eep+2},
    {1, 19, -0x1.74eef464e1ba7p+1, -0x1.b02ae5db50ca4p-53, 0x1.74eef464e1ba7p+1},
    {1, 30, -0x1.115b5fd6be63p+2, -0x1.d149a5823962dp-55, 0x1.115b5fd6be63p+2},
    {1, 55, 0x1.54bf373ce1ccp+2, -0x1.fb99c52042309p-52, 0x1.54bf373ce1ccp+2},
    {1, 77, 0x1.0fb10158d15c2p+3, -0x1.e5fa27ed5db83p-54, 0x1.0fb10158d15c2p+3},
    {1, 119, -0x1.15a417221b3e2p+4, 0x1.979fd26641536p-50, 0x1.15a417221b3e2p+4},
    {1, 156, -0x1.eea7264ac9858p+4, -0x1.cad5e99c58766p-52, 0x1.eea7264ac9858p+4},
    {1, 219, 0x1.46f69ac5340d6p+6, 0x1.0a04fc1a21f15p-50, 0x1.46f69ac5340d6p+6},
    {1, 275, 0x1.4d0796a391782p+7, -0x1.3ca6fe75a1817p-47, 0x1.4d0796a391782p+7},
    {1, 363, -0x1.f4768ef9b553cp+8, -0x1.c598b16d737b6p-47, 0x1.f4768ef9b553cp+8},
    {1, 442, -0x1.2ab5241b53832p+10, 0x1.356c7ef2988fep-44, 0x1.2ab5241b53832p+10},
    {1, 559, 0x1.d163eadc43bdp+11, 0x1.062d1de57660bp-44, 0x1.d163eadc43bdp+11},
    {1, 665, 0x1.4f9521352984dp+13, -0x1.a3c554d122514p-44, 0x1.4f9521352984dp+13},
    {1, 680, -0x1.09e1881818c85p+15, 0x1.750bc9a0348fdp-39, 0x1.09e1881818c85p+15},
    {1, 968, 0x1.1113ffc10bd0dp+17, 0x1.89a2b22608005p-37, 0x1.1113ffc10bd0dp+17},
    {1, 969, 0x1.b2d66a93f163dp+18, -0x1.cfa773d641c09p-40, 0x1.b2d66a93f163dp+18},
    {1, 1329, -0x1.fc246154cf216p+20, -0x1.9f8ee2dfc4906p-35, 0x1.fc246154cf216p+20},
    {1, 1330, -0x1.97cd42b24856dp+22, 0x1.ddf699c0dd2b4p-32, 0x1.97cd42b24856dp+22},
    {1, 1427, -0x1.859c6b337c19ap+3, -0x1.6330023d19206p-51, 0x1.97cd42b24856dp+22},
};
static const t_pair_ent t_pair_ent_42[] = {
    {0, 0, 0x1.959dfe123c555p+0, -0x1.119c10bdc960ep-54, 0x1.959dfe123c555p+0},
    {0, 1, -0x1.2a7dd7a88f2c1p+0, 0x1.275816f8b59afp-56, 0x1.2a7dd7a88f2c1p+0},
    {0, 4, 0x1.4745289f53945p+0, -0x1.5b22ba72bcbb8p-54, 0x1.4745289f53945p+0},
    {0, 15, 0x1.d235975a2e7ddp+0, -0x1.3ccc6f540ef9ep-57, 0x1.d235975a2e7ddp+0},
    {0, 20, -0x1.67d5cc4009f37p+2, 0x1.71c14d2c8d692p-52, 0x1.67d5cc4009f37p+2},
    {0, 35, 0x1.d155e768ee73bp+4, 0x1.dec74cb2a1b48p-52, 0x1.d155e768ee73bp+4},
    {0, 56, -0x1.a3181fcfdfed3p+5, 0x1.e374e80c9fbedp-54, 0x1.a3181fcfdfed3p+5},
    {0, 84, -0x1.088bf0bd997f9p+8, -0x1.218b5ff69cefdp-46, 0x1.088bf0bd997f9p+8},
    {0, 120, 0x1.23141c7427836p+11, 0x1.d3a99f15ddc37p-44, 0x1.23141c7427836p+11},
    {0, 165, -0x1.0a75419d5594cp+12, 0x1.af86e5f3e3b22p-43, 0x1.0a75419d5594cp+12},
    {0, 220, -0x1.71f4f5b06e5f5p+15, 0x1.9c3df54948f21p-44, 0x1.71f4f5b06e5f5p+15},
    {0, 286, 0x1.64b9d37881865p+18, 0x1.e32ce27a358ddp-36, 0x1.64b9d37881865p+18},
    {0, 343, 0x1.3d6ff0f56cfe6p+13, -0x1.9ee920fa9c13dp-42, 0x1.64b9d37881865p+18},
    {1, 0, 0x1.67eb8f4ccab7cp+1, -0x1.97bc33a31da53p-54, 0x1.67eb8f4ccab7cp+1},
    {1, 1, 0x1.a627968f4ce8ep+0, -0x1.28fdef8c344ecp-54, 0x1.a627968f4ce8ep+0},
    {1, 9, 0x1.58b0150afa2ep+0, -0x1.c1e40f4e16ac6p-55, 0x1.58b0150afa2ep+0},
    {1, 10, -0x1.d235975a2e7ddp-1, 0x1.3ccc6f540ef9ep-58, 0x1.d235975a2e7ddp-1},
    {1, 34, -0x1.bda885f8ebbeep+0, 0x1.33e01f52881b8p-55, 0x1.bda885f8ebbeep+0},
    {1, 49, 0x1.38b689c8f367p+1, 0x1.c10400d07d526p-56, 0x1.38b689c8f367p+1},
    {1, 83, 0x1.3f295228aaef5p+3, -0x1.58525a95cfecp-52, 0x1.3f295228aaef5p+3},
    {1, 84, 0x1.61a14047a003bp+5, -0x1.4f3cd8af595a5p-50, 0x1.61a14047a003bp+5},
    {1, 164, -0x1.d68d64e8b388dp+6, -0x1.280b7b7b39a94p-54, 0x1.d68d64e8b388dp+6},
    {1, 165, -0x1.4a3abfa851299p+8, -0x1.487cb0501579ap-46, 0x1.4a3abfa851299p+8},
    {1, 220, 0x1.e7317d62afa44p+11, -0x1.0132c7f0dd2edp-44, 0x1.e7317d62afa44p+11},
    {1, 286, -0x1.22e4ec8203837p+13, 0x1.b90f3687a3303p-41, 0x1.22e4ec8203837p+13},
    {1, 364, -0x1.1da363ecfda07p+16, -0x1.1bf97834b46dep-38, 0x1.1da363ecfda07p+16},
    {1, 426, 0x0p+0, 0x0p+0, 0x1.1da363ecfda07p+16},
};
static const t_pair_ent t_pair_ent_43[] = {
    {0, 0, 0x1.959dfe123c554p+0, 0x1.4c808e2307c7dp-54, 0x1.959dfe123c554p+0},
    {0, 3, 0x1.dd9625da7eacep-1, -0x1.9f4ee96d7c4cep-56, 0x1.dd9625da7eacep-1},
    {0, 6, -0x1.1212f1a217c5dp+0, -0x1.49fb39034fb83p-55, 0x1.1212f1a217c5dp+0},
    {0, 10, 0x1.f92750a3c6ea5p+0, 0x1.1c3feebf46595p-56, 0x1.f92750a3c6ea5p+0},
    {0, 34, -0x1.9f32f8280f0cp+2, -0x1.056cec13f562fp-53, 0x1.9f32f8280f0cp+2},
    {0, 49, 0x1.8984eaba64e5ap+3, -0x1.e533c8762507dp-51, 0x1.8984eaba64e5ap+3},
    {0, 56, 0x1.f829103632e9ep+5, 0x1.39d36a8e8c51ap-50, 0x1.f829103632e9ep+5},
    {0, 119, 0x1.4f22c14a8a45dp+8, -0x1.aaf93ffedcd19p-46, 0x1.4f22c14a8a45dp+8},
    {0, 120, -0x1.08d34d6be3909p+10, 0x1.935435a8da4fdp-44, 0x1.08d34d6be3909p+10},
    {0, 219, -0x1.aadb55e1f19d5p+12, -0x1.55d1478bdce1ep-42, 0x1.aadb55e1f19d5p+12},
    {0, 285, -0x1.176308beb83c1p+15, -0x1.03727be97e284p-40, 0x1.176308beb83c1p+15},
    {0, 286, -0x1.6e13d044b9578p+17, 0x1.94325489f3141p-37, 0x1.6e13d044b9578p+17},
    {0, 454, 0x1.88eb0fe64b6c2p+20, -0x1.ffc8f3c5b217bp-36, 0x1.88eb0fe64b6c2p+20},
    {0, 426, 0x0p+0, 0x0p+0, 0x1.88eb0fe64b6c2p+20},
    {1, 0, 0x1.67eb8f4ccab7cp+1, 0x1.6e900b17cf41ap-55, 0x1.67eb8f4ccab7cp+1},
    {1, 3, -0x1.51b9453f70ba5p+0, 0x1.18ec61591c6e9p-55, 0x1.51b9453f70ba5p+0},
    {1, 7, 0x1.58b0150afa2ep+0, -0x1.dfa90d66a9e7dp-54, 0x1.58b0150afa2ep+0},
    {1, 19, 0x1.148b8b228df1cp+0, -0x1.88c428a0095c6p-54, 0x1.148b8b228df1cp+0},
    {1, 30, -0x1.bda885f8ebbedp+0, 0x1.62312a2e9853ep-60, 0x1.bda885f8ebbedp+0},
    {1, 35, 0x1.b13484a691b51p+1, -0x1.e44fc7f03c7cp-53, 0x1.b13484a691b51p+1},
    {1, 83, -0x1.6174daa1b1c39p+3, 0x1.70615ea742207p-53, 0x1.6174daa1b1c39p+3},
    {1, 119, -0x1.66eedfdd799b5p+4, 0x1.ab421b915f784p-52, 0x1.66eedfdd799b5p+4},
    {1, 120, 0x1.0750a5b90ff2fp+7, -0x1.82cf5976f652cp-47, 0x1.0750a5b90ff2fp+7},
    {1, 219, 0x1.3f7d3db6ffa1p+9, 0x1.9d79066c8d20dp-46, 0x1.3f7d3db6ffa1p+9},
    {1, 220, -0x1.15caffa84b2d1p+11, -0x1.ae4e42de24dc7p-43, 0x1.15caffa84b2d1p+11},
    {1, 363, -0x1.8e56370fbf074p+13, 0x1.6b5c56cf04aa5p-45, 0x1.8e56370fbf074p+13},
    {1, 454, -0x1.16f811880355fp+16, -0x1.4aba782dcc244p-38, 0x1.16f811880355fp+16},
    {1, 455, -0x1.885cc3f56c0b3p+18, 0x1.0e8a0f4dc1f97p-36, 0x1.885cc3f56c0b3p+18},
    {1, 522, 0x1.afb8950ca30b4p+12, -0x1.bb4da258ed3c9p-42, 0x1.885cc3f56c0b3p+18},
};
static const t_pair_case t_pair[] = {
    {0x1.47ae147ae147bp-5, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 3, 4, (int)(sizeof(t_pair_ent_00) / sizeof(t_pair_ent_00[0])), t_pair_ent_00},
    {0x1.47ae147ae147bp-5, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.0b873379d9651p+3, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 2, -1, (int)(sizeof(t_pair_ent_01) / sizeof(t_pair_ent_01[0])), t_pair_ent_01},
    {0x1.3333333333333p-2, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.333333332e61dp-2, -0x1.999999999999ap-3, 0x1.66666666699cap-1}, 5, 6, (int)(sizeof(t_pair_ent_02) / sizeof(t_pair_ent_02[0])), t_pair_ent_02},
    {0x1.3333333333333p-2, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x1.2p-57, -0x1.3p-58, 0x1.6p-56}, {-0x1.9cd5d05befeep-4, 0x1.314e3f7c44f9ep-3, -0x1.e7f2cbb220cccp-2}, 4, 5, (int)(sizeof(t_pair_ent_03) / sizeof(t_pair_ent_03[0])), t_pair_ent_03},
    {0x1p+0, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 9, 10, (int)(sizeof(t_pair_ent_04) / sizeof(t_pair_ent_04[0])), t_pair_ent_04},
    {0x1p+0, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.333333332ecd5p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 9, 10, (int)(sizeof(t_pair_ent_05) / sizeof(t_pair_ent_05[0])), t_pair_ent_05},
    {0x1p+0, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x1.2p-57, -0x1.3p-58, 0x1.6p-56}, {-0x1.0aa8f87832596p+0, -0x1.999999999999ap-3, 0x1.3e92c7c799086p+1}, 9, 10, (int)(sizeof(t_pair_ent_06) / sizeof(t_pair_ent_06[0])), t_pair_ent_06},
    {0x1p+1, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.999999999999ap-3, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 6, 8, (int)(sizeof(t_pair_ent_07) / sizeof(t_pair_ent_07[0])), t_pair_ent_07},
    {0x1p+1, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.5d0bcba678dfap-1, 0x1.4f6375ea2dd1ap-1, -0x1.1747013884792p+1}, 6, 8, (int)(sizeof(t_pair_ent_08) / sizeof(t_pair_ent_08[0])), t_pair_ent_08},
    {0x1p+1, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.85344d34a821dp+1, -0x1.999999999999ap-3, 0x1.49de99ded67dp+2}, 7, 9, (int)(sizeof(t_pair_ent_09) / sizeof(t_pair_ent_09[0])), t_pair_ent_09},
    {0x1.4p+2, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.0b0446864c175p+2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 3, 4, (int)(sizeof(t_pair_ent_10) / sizeof(t_pair_ent_10[0])), t_pair_ent_10},
    {0x1.4p+2, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x1.2p-57, -0x1.3p-58, 0x1.6p-56}, {-0x1.3d06424a88542p+1, 0x1.1bf6963a4f195p+1, -0x1.dcdf120557c91p+2}, 9, 10, (int)(sizeof(t_pair_ent_11) / sizeof(t_pair_ent_11[0])), t_pair_ent_11},
    {0x1.ep+4, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.c7c339e4d057dp-3, -0x1.999999999999ap-3, 0x1.9b47753c4315ep-1}, 5, 7, (int)(sizeof(t_pair_ent_12) / sizeof(t_pair_ent_12[0])), t_pair_ent_12},
    {0x1.ep+4, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.08723d67292a4p-1, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 8, 9, (int)(sizeof(t_pair_ent_13) / sizeof(t_pair_ent_13[0])), t_pair_ent_13},
    {0x1.ep+4, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.2f4d4ea4ee6eep-3, 0x1.85b056aa13622p-3, -0x1.3b1328c9243e6p-1}, 9, 10, (int)(sizeof(t_pair_ent_14) / sizeof(t_pair_ent_14[0])), t_pair_ent_14},
    {0x1.9p+8, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.32b285c9686dfp-2, -0x1.98b973c88af7cp-3, 0x1.65a988e8071b9p-1}, 4, 5, (int)(sizeof(t_pair_ent_15) / sizeof(t_pair_ent_15[0])), t_pair_ent_15},
    {0x1.9p+8, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x1.2p-57, -0x1.3p-58, 0x1.6p-56}, {0x1.dd04177e00572p-3, -0x1.999999999999ap-3, 0x1.9431d60933162p-1}, 9, 10, (int)(sizeof(t_pair_ent_16) / sizeof(t_pair_ent_16[0])), t_pair_ent_16},
    {0x1.9p+8, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.999999999999ap-3, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 9, 10, (int)(sizeof(t_pair_ent_17) / sizeof(t_pair_ent_17[0])), t_pair_ent_17},
    {0x1.9p+8, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.26f42c14d8588p+2, 0x1.04d15ce58fd63p+2, -0x1.b6b25b203f31p+3}, 6, 8, (int)(sizeof(t_pair_ent_18) / sizeof(t_pair_ent_18[0])), t_pair_ent_18},
    {0x1.388p+13, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.2bf58fdf3372p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 9, 10, (int)(sizeof(t_pair_ent_19) / sizeof(t_pair_ent_19[0])), t_pair_ent_19},
    {0x1.388p+13, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.17b9236b1ec9cp-2, -0x1.999999999999ap-3, 0x1.78b7c6411eacbp-1}, 9, 10, (int)(sizeof(t_pair_ent_20) / sizeof(t_pair_ent_20[0])), t_pair_ent_20},
    {0x1.388p+13, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x1.2p-57, -0x1.3p-58, 0x1.6p-56}, {0x1.e73d4ec861b21p-3, -0x1.2ad8e8207cba8p-3, 0x1.0914a1747fd9cp-1}, 9, 10, (int)(sizeof(t_pair_ent_21) / sizeof(t_pair_ent_21[0])), t_pair_ent_21},
    {0x1.388p+13, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.6e5f1d473f4edp+1, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 5, 6, (int)(sizeof(t_pair_ent_22) / sizeof(t_pair_ent_22[0])), t_pair_ent_22},
    {0x1.e848p+19, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 9, 10, (int)(sizeof(t_pair_ent_23) / sizeof(t_pair_ent_23[0])), t_pair_ent_23},
    {0x1.e848p+19, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.332e39e619d14p-2, -0x1.999999999999ap-3, 0x1.6669b74477526p-1}, 9, 10, (int)(sizeof(t_pair_ent_24) / sizeof(t_pair_ent_24[0])), t_pair_ent_24},
    {0x1.e848p+19, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 9, 10, (int)(sizeof(t_pair_ent_25) / sizeof(t_pair_ent_25[0])), t_pair_ent_25},
    {0x1.e848p+19, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x1.2p-57, -0x1.3p-58, 0x1.6p-56}, {0x1.9d5771199235ep-3, -0x1.d4f81c8c5639ap-4, 0x1.a5b2b757e7f1p-2}, 9, 10, (int)(sizeof(t_pair_ent_26) / sizeof(t_pair_ent_26[0])), t_pair_ent_26},
    {0x1.312dp+23, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.147ae147ae148p-2, -0x1.999999999999ap-3, 0x1.7ae147ae147aep-1}, 9, 10, (int)(sizeof(t_pair_ent_27) / sizeof(t_pair_ent_27[0])), t_pair_ent_27},
    {0x1.312dp+23, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.31c078ef333fcp-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 7, 9, (int)(sizeof(t_pair_ent_28) / sizeof(t_pair_ent_28[0])), t_pair_ent_28},
    {0x1.c9c38p+26, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.332df25f57efp-2, -0x1.999072ff44f15p-3, 0x1.665eb08a49bc2p-1}, 9, 10, (int)(sizeof(t_pair_ent_29) / sizeof(t_pair_ent_29[0])), t_pair_ent_29},
    {0x1.c9c38p+26, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.315497bce8e7ap-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 9, 10, (int)(sizeof(t_pair_ent_30) / sizeof(t_pair_ent_30[0])), t_pair_ent_30},
    {0x1.c9c38p+26, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.b509ba30fe156p-3, -0x1.999999999999ap-3, 0x1.a1854a7833d6cp-1}, 9, 10, (int)(sizeof(t_pair_ent_31) / sizeof(t_pair_ent_31[0])), t_pair_ent_31},
    {0x1.c9c38p+26, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x1.2p-57, -0x1.3p-58, 0x1.6p-56}, {0x1.333332cc1eebcp-2, -0x1.999999999999ap-3, 0x1.666666ab1e96p-1}, 9, 10, (int)(sizeof(t_pair_ent_32) / sizeof(t_pair_ent_32[0])), t_pair_ent_32},
    {0x1.d99999999999ap+1, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.169fdbe421edbp+0, 0x1.025cfca0b57fcp+0, -0x1.b01245388afc4p+1}, 9, 10, (int)(sizeof(t_pair_ent_33) / sizeof(t_pair_ent_33[0])), t_pair_ent_33},
    {0x1.d99999999999ap+1, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.44f7e97997d61p+2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 9, 10, (int)(sizeof(t_pair_ent_34) / sizeof(t_pair_ent_34[0])), t_pair_ent_34},
    {0x1.d99999999999ap+1, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.78870b43ffa5dp+1, -0x1.999999999999ap-3, 0x1.416b1893bb7fap+2}, 9, 10, (int)(sizeof(t_pair_ent_35) / sizeof(t_pair_ent_35[0])), t_pair_ent_35},
    {0x1.cp+2, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.0b02a562165b9p+0, 0x1.f07ed41cd2b6cp-1, -0x1.9f065c71697c8p+1}, 9, 10, (int)(sizeof(t_pair_ent_36) / sizeof(t_pair_ent_36[0])), t_pair_ent_36},
    {0x1.6666666666666p-1, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {0x1.1dfd486596e34p-3, -0x1.999999999999ap-3, 0x1.d3dec5bc00e77p-1}, 1, 2, (int)(sizeof(t_pair_ent_37) / sizeof(t_pair_ent_37[0])), t_pair_ent_37},
    {0x1.8p+0, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.1cc2b90ac2be8p-3, 0x1.758a377660f2p-3, -0x1.2d77c76252a24p-1}, 0, 0, (int)(sizeof(t_pair_ent_38) / sizeof(t_pair_ent_38[0])), t_pair_ent_38},
    {0x1.8p+0, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.1d3d199b26fp+0, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 0, -1, (int)(sizeof(t_pair_ent_39) / sizeof(t_pair_ent_39[0])), t_pair_ent_39},
    {0x1.4p+5, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.650d3c07274c6p-3, -0x1.999999999999ap-3, 0x1.551bce45757bbp+0}, 34, 35, (int)(sizeof(t_pair_ent_40) / sizeof(t_pair_ent_40[0])), t_pair_ent_40},
    {0x1p-1, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x1.2p-57, -0x1.3p-58, 0x1.6p-56}, {0x1.e7a34368b72p-5, 0x1.357e8a6b8bedp-7, -0x1.8323aca3a3d8p-8}, 18, 19, (int)(sizeof(t_pair_ent_41) / sizeof(t_pair_ent_41[0])), t_pair_ent_41},
    {0x1p+1, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.d97828e78a8c2p-1, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, 11, 12, (int)(sizeof(t_pair_ent_42) / sizeof(t_pair_ent_42[0])), t_pair_ent_42},
    {0x1p+1, 0x0p+0, {0x1.3333333333333p-2, -0x1.999999999999ap-3, 0x1.6666666666666p-1}, {0x0p+0, 0x0p+0, 0x0p+0}, {-0x1.bd4883015e93bp-2, -0x1.999999999999ap-3, 0x1.ae071a9a0e758p+0}, 12, 13, (int)(sizeof(t_pair_ent_43) / sizeof(t_pair_ent_43[0])), t_pair_ent_43},
};

/* the double library's quantities: the seeds of aim_4c_pair_primitive_radial_ext (aim_wfx_4c_pair_modes.c) and
 * aim_hermite_seeded_R */
static void t_double_pair(double p, const double X[3], int lc, int lk, double *rc, double *rk)
{
    const double T = p * (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]);
    const int nmax = (lk > lc) ? lk : lc;
    double boys[AIM_MAX_LPAIR + 4], seed[AIM_MAX_LPAIR + 4];
    aim_boys_vec(nmax, T, boys);
    double m2p = 1.0;
    const double pref_c = AIM_TWO_PI / p;
    for (int n = 0; n <= lc; ++n) {
        seed[n] = pref_c * m2p * boys[n];
        m2p *= -2.0 * p;
    }
    aim_hermite_seeded_R(lc, X[0], X[1], X[2], seed, rc);
    if (lk >= 0) {
        const double pref_r = -AIM_PI / (p * p);
        seed[0] = pref_r * (-((2.0 * T + 1.0) * boys[0] + exp(-T)));
        double m2pk = -2.0 * p;
        for (int n = 1; n <= lk; ++n) {
            seed[n] = pref_r * m2pk * (boys[n - 1] - boys[n]);
            m2pk *= -2.0 * p;
        }
        aim_hermite_seeded_R(lk, X[0], X[1], X[2], seed, rk);
    }
}

static void test_pair_radial(void)
{
    const size_t ncase = sizeof(t_pair) / sizeof(t_pair[0]);
    double w_ref = 0.0, w_ref_hi = 0.0, w_dbl = 0.0, w_lap = 0.0, w_perm = 0.0;
    int status_ok = 1;
    size_t nent = 0;
    static aim_dd rc[8500], rk[8500], rcp[8500], rkp[8500]; /* tuv(35) = 8436 */
    for (size_t ic = 0; ic < ncase; ++ic) {
        const t_pair_case *c = &t_pair[ic];
        /* orders above 16 (Coulomb) / 17 (|r| kernel): the recursion's conditioning, not the arithmetic, limits the result */
        const int high = (c->lc > 16 || c->lk > 17);
        aim_dd P[3];
        for (int k = 0; k < 3; ++k) P[k] = t_dd(c->P_hi[k], c->P_lo[k]);
        const aim_dd p = t_dd(c->p_hi, c->p_lo);
        if (aim_dd_pair_radial(p, P, c->x, c->lc, c->lk, rc, (c->lk >= 0) ? rk : NULL) != AIM_OK) {
            status_ok = 0;
            continue;
        }
        /* (a) the reference entries, relative to the largest entry of the same total order */
        for (int ie = 0; ie < c->nent; ++ie) {
            const t_pair_ent *e = &c->ent[ie];
            const aim_dd got = e->kind ? rk[e->idx] : rc[e->idx];
            const double err = t_abs_err(got, t_dd(e->hi, e->lo)) / e->scale;
            if (high) {
                if (err > w_ref_hi) w_ref_hi = err;
            } else if (err > w_ref) {
                w_ref = err;
            }
            ++nent;
        }
        if (high) continue; /* the checks below compare quantities that are as ill-conditioned as the tensor itself */
        /* (b) every entry against the double library, relative to the largest entry of the order (1e-12) */
        double X[3], dc[1024], dk[1024];
        for (int k = 0; k < 3; ++k) X[k] = (c->P_hi[k] - c->x[k]) + c->P_lo[k]; /* P_hi - x is exact */
        t_double_pair(c->p_hi, X, c->lc, c->lk, dc, dk);
        for (int kind = 0; kind < 2 && c->lk <= 10; ++kind) { /* the double library is compared up to the engine's orders */
            const int L = kind ? c->lk : c->lc;
            if (L < 0) continue;
            for (int s = 0; s <= L; ++s) {
                double mx = 0.0, md = 0.0;
                for (int t = 0; t <= s; ++t)
                    for (int u = 0; u <= s - t; ++u) {
                        const int i = aim_tuv_idx(t, u, s - t - u);
                        const aim_dd got = kind ? rk[i] : rc[i];
                        const double dv = kind ? dk[i] : dc[i];
                        if (fabs(got.hi) > mx) mx = fabs(got.hi);
                        if (fabs(got.hi - dv) > md) md = fabs(got.hi - dv);
                    }
                if (mx > 0.0 && md / mx > w_dbl) w_dbl = md / mx;
            }
        }
        /* (c) the Laplacian of the |r| kernel is twice the Coulomb function: the second derivatives sum to 2 R^c */
        if (c->lk >= 2) {
            for (int s = 0; s <= c->lk - 2 && s <= c->lc; ++s) {
                double mx = 0.0, md = 0.0;
                for (int t = 0; t <= s; ++t)
                    for (int u = 0; u <= s - t; ++u) {
                        const int v = s - t - u;
                        const aim_dd lap = aim_dd_add(aim_dd_add(rk[aim_tuv_idx(t + 2, u, v)], rk[aim_tuv_idx(t, u + 2, v)]), rk[aim_tuv_idx(t, u, v + 2)]);
                        const aim_dd two_rc = aim_dd_mul_d(rc[aim_tuv_idx(t, u, v)], 2.0);
                        if (fabs(two_rc.hi) > mx) mx = fabs(two_rc.hi);
                        if (t_abs_err(lap, two_rc) > md) md = t_abs_err(lap, two_rc);
                    }
                if (mx > 0.0 && md / mx > w_lap) w_lap = md / mx;
            }
        }
        /* (d) cyclic permutation of the axes permutes the entries: R'_{t,u,v}(Y, Z, X) = R_{v,t,u}(X, Y, Z) */
        {
            aim_dd Pp[3];
            double xp[3];
            Pp[0] = P[1]; Pp[1] = P[2]; Pp[2] = P[0];
            xp[0] = c->x[1]; xp[1] = c->x[2]; xp[2] = c->x[0];
            if (aim_dd_pair_radial(p, Pp, xp, c->lc, c->lk, rcp, (c->lk >= 0) ? rkp : NULL) != AIM_OK) {
                status_ok = 0;
                continue;
            }
            for (int kind = 0; kind < 2; ++kind) {
                const int L = kind ? c->lk : c->lc;
                if (L < 0) continue;
                for (int s = 0; s <= L; ++s) {
                    double mx = 0.0, md = 0.0;
                    for (int t = 0; t <= s; ++t)
                        for (int u = 0; u <= s - t; ++u) {
                            const int v = s - t - u;
                            const aim_dd a = kind ? rkp[aim_tuv_idx(t, u, v)] : rcp[aim_tuv_idx(t, u, v)];
                            const aim_dd b = kind ? rk[aim_tuv_idx(v, t, u)] : rc[aim_tuv_idx(v, t, u)];
                            if (fabs(b.hi) > mx) mx = fabs(b.hi);
                            if (t_abs_err(a, b) > md) md = t_abs_err(a, b);
                        }
                    if (mx > 0.0 && md / mx > w_perm) w_perm = md / mx;
                }
            }
        }
    }
    printf("      (%zu cases, p = 0.04 .. 1.2e8, X = 0, X = 1e-12 .. 3 bohr, l_c <= 9 and l_k <= 10 but for four cases at orders 11/12, 12/13, 18/19 and 34/35; %zu reference entries)\n", ncase, nent);
    t_pass("aim_dd_pair_radial returns AIM_OK for every case", status_ok);
    t_bound("rc, rk reference entries, relative to the largest entry of their total order (l_c <= 16, l_k <= 17)", w_ref, 1e-26);
    /* Beyond order 16 the three-term recursion amplifies rounding by about 10 per two orders (about 3e11 at order 34,
     * the same relative amplification as in double precision: the error is the same, 4e-21, when the exact seeds are fed
     * to the DD recursion), so the 1e-26 of aim_dd.h is reached up to order 16 only; the engine uses orders up to 10. */
    t_bound("rc, rk reference entries at orders 18/19 and 34/35 (conditioning-limited, see aim_dd.c)", w_ref_hi, 3e-20);
    t_bound("rc, rk against the double library (aim_hermite_seeded_R), every entry, relative to the largest of its order", w_dbl, 1e-12);
    t_bound("the |r| kernel's Laplacian is twice the Coulomb tensor (sign and size of the seed s_0)", w_lap, 1e-25);
    t_bound("cyclic permutation of the axes permutes the entries", w_perm, 1e-26);
    /* argument checks */
    {
        aim_dd P[3] = {{0.1, 0.0}, {0.2, 0.0}, {0.3, 0.0}}, rc[64], rk[64];
        const double x[3] = {0.0, 0.0, 0.0};
        int ok = 1;
        T_CHECK(ok, aim_dd_pair_radial(t_dd(1.0, 0.0), P, x, 2, -1, rc, NULL) == AIM_OK); /* no rk: l_k < 0 */
        T_CHECK(ok, aim_dd_pair_radial(t_dd(1.0, 0.0), P, x, 2, 3, rc, NULL) == AIM_ERR_ARG); /* rk needed */
        T_CHECK(ok, aim_dd_pair_radial(t_dd(1.0, 0.0), P, x, -1, -1, rc, NULL) == AIM_ERR_ARG);
        T_CHECK(ok, aim_dd_pair_radial(t_dd(1.0, 0.0), P, x, AIM_MAX_LPAIR + 2, -1, rc, NULL) == AIM_ERR_ARG);
        T_CHECK(ok, aim_dd_pair_radial(t_dd(0.0, 0.0), P, x, 2, 2, rc, rk) == AIM_ERR_RANGE); /* p must be positive */
        T_CHECK(ok, aim_dd_pair_radial(t_dd(NAN, 0.0), P, x, 2, 2, rc, rk) == AIM_ERR_RANGE);
        {
            const double xn[3] = {0.0, NAN, 0.0};
            T_CHECK(ok, aim_dd_pair_radial(t_dd(1.0, 0.0), P, xn, 2, 2, rc, rk) == AIM_ERR_RANGE);
        }
        T_CHECK(ok, aim_dd_pair_radial(t_dd(1.0, 0.0), NULL, x, 2, 2, rc, rk) == AIM_ERR_ARG);
        t_pass("aim_dd_pair_radial refuses bad orders, NULL, p <= 0 and non-finite input", ok);
    }
}

/* ---- 6. md_1d_gen ------------------------------------------------------------------------------------------------- */
typedef struct {
    int i, j, t;
    double hi, lo;
} t_md_ent;

typedef struct {
    int la, lb;
    double p_hi, p_lo, pa_hi, pa_lo, pb_hi, pb_lo, k_hi, k_lo;
    int off, nent;
} t_md_case;

static const t_md_ent t_md_ent_all[] = {
    {0, 0, 0, 0x1p+0, 0x0p+0},
    {1, 0, 0, 0x1.3333333333333p-2, 0x0p+0},
    {1, 0, 1, 0x1p+0, 0x0p+0},
    {0, 0, 0, 0x1p+0, 0x0p+0},
    {0, 1, 0, -0x1.61f9ad9db5f29p-4, 0x1.faf175f611c4cp-58},
    {0, 1, 1, 0x1.f9add3739635fp-6, 0x0p+0},
    {0, 0, 0, 0x1.f9add3739635fp-4, 0x0p+0},
    {2, 3, 0, -0x1.ccdac7f07d648p-2, 0x1.85db76b3bb83cp-56},
    {2, 3, 1, 0x1.4548f44dbba47p-1, 0x1.ab88085fc1608p-55},
    {2, 3, 2, -0x1.45a1cac083128p-2, 0x1.814065f1e43cfp-56},
    {2, 3, 3, 0x1.1855f7268edacp-3, -0x1.add3c0ca4587ep-57},
    {2, 3, 4, -0x1.57dc9a3b6ad33p-6, 0x1.ba781948b0fcdp-60},
    {2, 3, 5, 0x1.0db20a88f4696p-8, -0x1.9cf8a021b6415p-62},
    {0, 3, 0, -0x1.4fdf3b645a1cbp+0, -0x1.5810624dd2f1bp-54},
    {0, 3, 1, 0x1.f258bf258bf26p-1, 0x1.7e4b17e4b17e5p-56},
    {0, 3, 2, -0x1.1111111111111p-2, -0x1.5555555555555p-56},
    {0, 3, 3, 0x1.2f684bda12f68p-5, 0x1.2f684bda12f68p-59},
    {2, 0, 0, 0x1.d2c5f92c5f92cp-2, 0x1.7e4b17e4b17e5p-58},
    {2, 0, 1, 0x1.dddddddddddddp-3, 0x1.5555555555555p-57},
    {2, 0, 2, 0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71cp-58},
    {1, 1, 0, 0x1.b4e81b4e81b4fp-5, -0x1.62fc962fc962bp-60},
    {1, 1, 1, -0x1.3333333333334p-3, 0x0p+0},
    {1, 1, 2, 0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71cp-58},
    {3, 2, 0, 0x1.170c2fcca3a34p-18, -0x1.667e93295ad77p-75},
    {3, 2, 1, 0x1.2187719496ddcp-15, 0x1.9c82bf3b5f38dp-70},
    {3, 2, 2, 0x1.29f69e826199ap-23, 0x1.2f353e6ce9d4ep-77},
    {3, 2, 3, 0x1.9d026df2adfaap-22, 0x1.0579c71f581e3p-76},
    {3, 2, 4, 0x1.a831bdb32743bp-32, -0x1.35e14e2716c7ep-89},
    {3, 2, 5, 0x1.617ec8bff60dcp-31, -0x1.4f81ae16b94f5p-85},
    {0, 2, 0, 0x1.179ec9cbd821ep-7, -0x1.d8f39351c8914p-62},
    {0, 2, 1, 0x1.5d867c3ece2a5p-12, 0x1.5555555555555p-66},
    {0, 2, 2, 0x1.23456789abcdfp-13, 0x1.23456789abcdfp-73},
    {3, 0, 0, -0x1.06ab14ec204f3p-12, 0x1.c9f72f76e6107p-67},
    {3, 0, 1, 0x1.b78731ff9e22p-12, 0x1.8cee01419034ep-66},
    {3, 0, 2, -0x1.179ec9cbd821ep-18, 0x1.1111111111111p-73},
    {3, 0, 3, 0x1.36b06e70b7421p-19, 0x1.247c17f81c853p-75},
    {1, 1, 0, 0x1.0dca34b3ad88bp-7, -0x1.235cb4c527755p-61},
    {1, 1, 1, 0x1.5d867c3ece2a5p-14, 0x1.5555555555555p-68},
    {1, 1, 2, 0x1.23456789abcdfp-13, 0x1.23456789abcdfp-73},
    {4, 4, 0, 0x1.1ae11188p+21, -0x1.b2d64878p-33},
    {4, 4, 1, -0x1.1662effp+23, 0x1.adc459f6p-31},
    {4, 4, 2, 0x1.c4f48b7cfffffp+26, 0x1.43aa9f9700002p-29},
    {4, 4, 3, -0x1.c3e7d8ddfffffp+26, -0x1.466f158e80002p-29},
    {4, 4, 4, 0x1.6ad00e28affffp+29, 0x1.9150628f60002p-26},
    {4, 4, 5, -0x1.25a85bb47ffffp+28, -0x1.66cbaacfb0001p-26},
    {4, 4, 6, 0x1.36233fde4ffffp+30, 0x1.9da35556b0002p-25},
    {4, 4, 7, -0x1.6bcc41e8fffffp+27, -0x1.141f4bf180006p-29},
    {4, 4, 8, 0x1.1c37937e07fffp+29, 0x1.56b28b0bd0003p-26},
    {0, 4, 0, 0x1.e848p+9, -0x1.07acp-45},
    {0, 4, 1, -0x1.55ccp+12, 0x1.dc13p-43},
    {0, 4, 2, 0x1.12a88p+14, -0x1.12a88p-40},
    {0, 4, 3, -0x1.312dp+14, 0x1.5752ap-40},
    {0, 4, 4, 0x1.7d783ffffffffp+14, 0x1.c3cba00000001p-40},
    {4, 0, 0, 0x1.4148p+9, -0x1.9ed8p-46},
    {4, 0, 1, 0x1.74a8p+11, -0x1.0f95p-43},
    {4, 0, 2, 0x1.b021p+13, -0x1.cd6dp-41},
    {4, 0, 3, 0x1.6e36p+13, -0x1.9bfccp-41},
    {4, 0, 4, 0x1.7d783ffffffffp+14, 0x1.c3cba00000001p-40},
    {2, 2, 0, 0x1.919p+8, -0x1.4118p-46},
    {2, 2, 1, -0x1.a5ep+9, 0x1.4dfcp-45},
    {2, 2, 2, 0x1.4e79p+13, -0x1.842fp-41},
    {2, 2, 3, -0x1.e847fffffffffp+11, -0x1.daafp-43},
    {2, 2, 4, 0x1.7d783ffffffffp+14, 0x1.c3cba00000001p-40},
    {5, 5, 0, 0x1.b1a12571f120cp-71, 0x1.f101406629b24p-125},
    {5, 5, 1, 0x1.0d971fa31b5dcp-76, -0x1.a58345bf9e023p-131},
    {5, 5, 2, 0x1.7fdc8acb281dep-83, -0x1.08fb842ce0adp-140},
    {5, 5, 3, 0x1.1219fb21e6ed3p-90, -0x1.66065f4d469fbp-144},
    {5, 5, 4, 0x1.6614489f98a7cp-98, 0x1.d3793c6b22c86p-155},
    {5, 5, 5, 0x1.f4aa5e1622897p-107, 0x1.05756a413343ap-161},
    {5, 5, 6, 0x1.8acb7a7d619edp-115, 0x1.554be5c8a571p-170},
    {5, 5, 7, 0x1.21b538f18298fp-124, 0x1.e4b8d046bc20cp-178},
    {5, 5, 8, 0x1.30e49bb2a87d3p-133, 0x1.47378885f0027p-188},
    {5, 5, 9, 0x1.864356a73e10ep-144, 0x1.7c31805c7002fp-198},
    {5, 5, 10, 0x1.1d7314f534b61p-153, -0x1.2338de73c4f26p-207},
    {0, 5, 0, 0x1.9c222719492eep-43, 0x1.adf2728b516c8p-97},
    {0, 5, 1, 0x1.c460a8c78a678p-49, 0x1.f428afc5c4f15p-103},
    {0, 5, 2, 0x1.3237489b08c9cp-56, -0x1.6e9ac5846db88p-112},
    {0, 5, 3, 0x1.8598614f6d435p-64, -0x1.46225a2c057a6p-118},
    {0, 5, 4, 0x1.2e3b40a0e9b5p-73, -0x1.25e9940945426p-127},
    {0, 5, 5, 0x1.82db34012b251p-82, 0x1.a4cd0f030e357p-136},
    {5, 0, 0, 0x1.1c46227f2ce09p-43, -0x1.88837685b5c3bp-97},
    {5, 0, 1, 0x1.72697ce7ba9fdp-49, 0x1.cc5b07f5a5e14p-103},
    {5, 0, 2, 0x1.b7f470cc3d346p-57, -0x1.ce55ce045a113p-112},
    {5, 0, 3, 0x1.5c4647796d4f9p-64, -0x1.dae4693e01fb7p-119},
    {5, 0, 4, 0x1.c558e0f15e8f8p-74, -0x1.b8de5e0de7e39p-128},
    {5, 0, 5, 0x1.82db34012b251p-82, 0x1.a4cd0f030e357p-136},
    {2, 2, 0, 0x1.8d5f4ef230f3fp-37, -0x1.5cd103a9c5fdep-91},
    {2, 2, 1, 0x1.feb54c7284c88p-44, 0x1.23b4d0054b174p-98},
    {2, 2, 2, 0x1.0cc65afb299ep-50, -0x1.904e72d293ecdp-105},
    {2, 2, 3, 0x1.024121797fb36p-59, 0x1.74daa8c114119p-113},
    {2, 2, 4, 0x1.d83c94fb6d2acp-68, 0x1.83ac50d33ad84p-122},
    {5, 5, 0, -0x1.7b3fcc9cf1d63p-2, 0x1.1ffa281019998p-57},
    {5, 5, 1, 0x1.992a06b9ad8b6p-3, 0x1.3fe7109ad7ddbp-58},
    {5, 5, 2, 0x1.1d3dc12baeda7p-2, 0x1.970c71278a88bp-56},
    {5, 5, 3, 0x1.2e9ff0cbaf967p-4, -0x1.84a05dd8f92b4p-58},
    {5, 5, 4, 0x1.a9681ecd4aa1p-5, 0x1.24226809d4953p-59},
    {5, 5, 5, 0x1.1f47d805e5f32p-7, 0x1.242d8c2a454dap-62},
    {5, 5, 6, 0x1.025604189374cp-8, -0x1.9a1cac083126ep-62},
    {5, 5, 7, 0x1.47ae147ae147cp-12, 0x1.8f5c28f5c28f3p-66},
    {5, 5, 8, 0x1.acccccccccccdp-14, -0x1.f333333333332p-68},
    {5, 5, 9, 0x1.0000000000002p-18, -0x1p-71},
    {5, 5, 10, 0x1p-20, 0x0p+0},
    {0, 5, 0, -0x1.a0dcdb37c99afp+1, -0x1.60f3cb3e5753bp-55},
    {0, 5, 1, 0x1.49604189374bdp+1, -0x1.dd2f1a9fbe76cp-54},
    {0, 5, 2, -0x1.c147ae147ae15p-1, 0x1.f5c28f5c28f5cp-57},
    {0, 5, 3, 0x1.5333333333333p-3, 0x1.b333333333333p-57},
    {0, 5, 4, -0x1.2p-6, -0x1p-61},
    {0, 5, 5, 0x1p-10, 0x0p+0},
    {5, 0, 0, 0x1.7e085b18548abp+2, 0x1.e2db61bb05fb2p-52},
    {5, 0, 1, 0x1.1553f7ced916ap+2, -0x1.e5604189374bbp-52},
    {5, 0, 2, 0x1.58f5c28f5c29p+0, 0x1.d1eb851eb852p-54},
    {5, 0, 3, 0x1.d333333333334p-3, 0x1.3333333333334p-57},
    {5, 0, 4, 0x1.6p-6, 0x1p-59},
    {5, 0, 5, 0x1p-10, 0x0p+0},
    {2, 2, 0, 0x1.5d7dbf487fcbbp-1, -0x1.a36e2eb1c432ap-55},
    {2, 2, 1, -0x1.89374bc6a7effp-6, -0x1.5810624dd2f41p-61},
    {2, 2, 2, -0x1.c28f5c28f5c2cp-6, -0x1.eb851eb851eb8p-61},
    {2, 2, 3, 0x1.999999999999cp-8, 0x0p+0},
    {2, 2, 4, 0x1p-8, 0x0p+0},
    {5, 0, 0, 0x1.ddd7402ab1285p-2, -0x1.356cdadec3fb6p-56},
    {5, 0, 1, 0x1.54694d44ca44ap-3, 0x1.4f8385127de1p-59},
    {5, 0, 2, 0x1.9c1b95d69f3ep-6, -0x1.d9d8a6f1e101dp-64},
    {5, 0, 3, 0x1.0c2d1f5e467fap-9, -0x1.3781ee0b78f93p-64},
    {5, 0, 4, 0x1.7e225515a4f1dp-14, -0x1.464399375641ep-68},
    {5, 0, 5, 0x1.f31d2b36647fcp-20, 0x1.c7bbe234ea43bp-75},
    {0, 0, 0, 0x1p+0, 0x0p+0},
    {2, 0, 0, 0x1.1f7390d2a6c4p-1, -0x1.8de5ab277f44bp-56},
    {2, 0, 1, 0x1.9999999999999p-4, 0x1.2492492492492p-59},
    {2, 0, 2, 0x1.4e5e0a72f0539p-8, 0x1.e0a72f0539783p-62},
    {0, 5, 0, -0x1.ddd7402ab1285p-2, 0x1.356cdadec3fb6p-56},
    {0, 5, 1, 0x1.54694d44ca44ap-3, 0x1.4f8385127de1p-59},
    {0, 5, 2, -0x1.9c1b95d69f3ep-6, 0x1.d9d8a6f1e101dp-64},
    {0, 5, 3, 0x1.0c2d1f5e467fap-9, -0x1.3781ee0b78f93p-64},
    {0, 5, 4, -0x1.7e225515a4f1dp-14, 0x1.464399375641ep-68},
    {0, 5, 5, 0x1.f31d2b36647fcp-20, 0x1.c7bbe234ea43bp-75},
    {0, 0, 0, 0x1p+0, 0x0p+0},
    {0, 2, 0, 0x1.1f7390d2a6c4p-1, -0x1.8de5ab277f44bp-56},
    {0, 2, 1, -0x1.9999999999999p-4, -0x1.2492492492492p-59},
    {0, 2, 2, 0x1.4e5e0a72f0539p-8, 0x1.e0a72f0539783p-62},
    {5, 3, 0, 0x1.03c2e76a8b424p-119, -0x1.719ae9d3f7c85p-173},
    {5, 3, 1, 0x1.7cfa7425ee33ep-131, -0x1.54163b5ec9bd6p-185},
    {5, 3, 2, 0x1.a4ab713e815bfp-142, -0x1.6d7fce5406ba8p-196},
    {5, 3, 3, 0x1.3df3b78e88263p-155, 0x1.1a234f2c7b7aap-212},
    {5, 3, 4, 0x1.5419e62753152p-167, 0x1.3cb16fe85167ap-222},
    {5, 3, 5, 0x1.a882f5ce2265bp-182, 0x1.5dc95e7938f26p-236},
    {5, 3, 6, 0x1.24cddff216936p-194, 0x1.26b088bfbf1a6p-252},
    {5, 3, 7, 0x1.0ddcdd037e9edp-210, -0x1.c37d15638b476p-264},
    {5, 3, 8, 0x1.0d9976a5d5298p-223, -0x1.5c385679f2f57p-277},
    {0, 3, 0, -0x1.560cea3b3bb2bp-67, 0x1.41de8a479f871p-121},
    {0, 3, 1, 0x1.275d60aa5d3abp-76, -0x1.56ab10f0dc158p-130},
    {0, 3, 2, -0x1.1d38acb0d360fp-91, 0x1.6a0322a93ff79p-145},
    {0, 3, 3, 0x1.4484bfeebc2ap-102, -0x1.ec58bfc9284a4p-158},
    {5, 0, 0, 0x1.5183109e0b32bp-87, 0x1.14f83e0152aaep-142},
    {5, 0, 1, 0x1.adfcb182b9514p-98, 0x1.e83f0e985809cp-155},
    {5, 0, 2, 0x1.09d8792fb4c4ap-110, -0x1.e4b1ce2b9aadcp-166},
    {5, 0, 3, 0x1.9856be3cfd157p-123, -0x1.a83befaa2efb5p-177},
    {5, 0, 4, 0x1.16c262777579dp-137, -0x1.ce19fa9251729p-193},
    {5, 0, 5, 0x1.c8b8218854568p-151, -0x1.f3353011bc2ep-207},
    {2, 1, 0, 0x1.35c988a4ef8ccp-66, -0x1.401842402e07p-120},
    {2, 1, 1, 0x1.29e11b3e56fb5p-76, -0x1.4646d43b93bc5p-130},
    {2, 1, 2, 0x1.0d603151ab30ep-90, -0x1.5240ecfba9249p-147},
    {2, 1, 3, 0x1.4484bfeebc2ap-102, -0x1.ec58bfc9284a4p-158},
    {3, 5, 0, -0x1.b9p+9, 0x0p+0},
    {3, 5, 1, -0x1.1dp+9, 0x0p+0},
    {3, 5, 2, 0x1.d4p+6, 0x0p+0},
    {3, 5, 3, 0x1.fcp+6, 0x0p+0},
    {3, 5, 4, 0x1.18p+5, 0x0p+0},
    {3, 5, 5, -0x1p+4, 0x0p+0},
    {3, 5, 6, 0x1.4p+2, 0x0p+0},
    {3, 5, 7, 0x1p+0, 0x0p+0},
    {3, 5, 8, 0x1p+0, 0x0p+0},
    {0, 5, 0, 0x1.1cp+7, 0x0p+0},
    {0, 5, 1, 0x1.aep+7, 0x0p+0},
    {0, 5, 2, 0x1.18p+7, 0x0p+0},
    {0, 5, 3, 0x1.9p+5, 0x0p+0},
    {0, 5, 4, 0x1.4p+3, 0x0p+0},
    {0, 5, 5, 0x1p+0, 0x0p+0},
    {3, 0, 0, -0x1.2p+5, 0x0p+0},
    {3, 0, 1, 0x1.ep+4, 0x0p+0},
    {3, 0, 2, -0x1.2p+3, 0x0p+0},
    {3, 0, 3, 0x1p+0, 0x0p+0},
    {1, 2, 0, -0x1.6p+3, 0x0p+0},
    {1, 2, 1, -0x1.4p+2, 0x0p+0},
    {1, 2, 2, 0x1p+0, 0x0p+0},
    {1, 2, 3, 0x1p+0, 0x0p+0},
    {4, 5, 0, 0x1.8395c2860c31bp-123, 0x1.2a84d36a9c2b6p-177},
    {4, 5, 1, 0x1.9d7a620398bdep-130, -0x1.e9d39d584bdb2p-184},
    {4, 5, 2, 0x1.b189483c000e8p-149, -0x1.4cba8dde2d564p-203},
    {4, 5, 3, 0x1.34529b684651p-157, -0x1.85f966fd1579cp-215},
    {4, 5, 4, 0x1.e4ef768e74c93p-178, 0x1.864894603a1f5p-232},
    {4, 5, 5, 0x1.9dd6ae52db386p-187, 0x1.fe2a9453ebfa6p-243},
    {4, 5, 6, 0x1.214b8c055571ep-208, 0x1.08afb93b09a2bp-264},
    {4, 5, 7, 0x1.60ad10c61df45p-218, -0x1.27711d9869227p-273},
    {4, 5, 8, 0x1.71d229402ffdfp-241, -0x1.8916bec360d38p-296},
    {4, 5, 9, 0x1.5ea5216c44424p-251, 0x1.e2fb77a196f52p-308},
    {0, 5, 0, -0x1.5a5fb96057fb4p-72, -0x1.b987b4712f13cp-127},
    {0, 5, 1, 0x1.5001fdaece686p-80, 0x1.1bb753b50d71ep-137},
    {0, 5, 2, -0x1.83600ba52846ap-99, 0x1.5a0fd2ccf4c7dp-156},
    {0, 5, 3, 0x1.f4f21765bc512p-109, -0x1.c80f2210b4422p-163},
    {0, 5, 4, -0x1.20d1e5a272379p-129, -0x1.63464a2fafe46p-187},
    {0, 5, 5, 0x1.c01bc479b5dd3p-140, -0x1.730cf984552dbp-194},
    {4, 0, 0, 0x1.e1d352291e717p-55, 0x1.39e90f0db8356p-111},
    {4, 0, 1, 0x1.3afb5a27b391p-71, 0x1.fee21f312a249p-125},
    {4, 0, 2, 0x1.0d0d9bb95895ap-81, -0x1.dcab76a40975bp-136},
    {4, 0, 3, 0x1.d5800e91b03a6p-101, 0x1.2270450ced65ap-155},
    {4, 0, 4, 0x1.90a3e378e84d2p-112, -0x1.a879c2eae44edp-166},
    {2, 2, 0, 0x1.e03f7bf663e9fp-55, 0x1.de1eeb6696a13p-109},
    {2, 2, 1, 0x1.60869a4272e7p-73, -0x1.cc4f576168575p-127},
    {2, 2, 2, 0x1.0c9cb54a52974p-81, 0x1.79ec1c38cd9e7p-135},
    {2, 2, 3, 0x1.06eb8d475872ap-102, 0x1.f827995cec968p-160},
    {2, 2, 4, 0x1.90a3e378e84d2p-112, -0x1.a879c2eae44edp-166},
    {5, 5, 0, -0x1.356c675494194p+0, 0x1.c8d7b12d22322p-54},
    {5, 5, 1, -0x1.4e1e8c6ac9346p-3, 0x1.02898336068fbp-59},
    {5, 5, 2, 0x1.02f28066a583p-4, 0x1.20ef5b1dd9a4ap-58},
    {5, 5, 3, 0x1.868058afaca34p-9, 0x1.bf52a35586234p-65},
    {5, 5, 4, 0x1.c470603b075c4p-12, 0x1.a1ae5df9aa4d1p-67},
    {5, 5, 5, -0x1.2451d703b72cap-11, 0x1.d1ddab1eea84ap-67},
    {5, 5, 6, 0x1.a5fed95321ae2p-14, 0x1.fde439b97d7fdp-70},
    {5, 5, 7, -0x1.3a865cd73e427p-17, -0x1.61b4a3108b5abp-73},
    {5, 5, 8, 0x1.9f87e2b876ad3p-20, -0x1.eee0f2f9c3c28p-75},
    {5, 5, 9, -0x1.54f2c727c3d67p-23, -0x1.66bda2845b172p-78},
    {5, 5, 10, 0x1.c699098a5a732p-27, 0x1.aa0bf4fcf6116p-83},
    {0, 5, 0, -0x1.95500bf8a35c3p+2, 0x1.a662e17f9aa22p-53},
    {0, 5, 1, 0x1.8b0b83a9e49a5p+1, -0x1.3a162b6ae7d53p-53},
    {0, 5, 2, -0x1.43ece2a53490cp-1, -0x1.6eb768e7324a7p-57},
    {0, 5, 3, 0x1.19a9c81f5a232p-4, -0x1.a4f238621a0a5p-61},
    {0, 5, 4, -0x1.06f3fd78bb19ep-8, 0x1.f0abee4d1db53p-62},
    {0, 5, 5, 0x1.af83440e53db9p-14, -0x1.cf8a021b6412fp-69},
    {5, 0, 0, 0x1.be90795f676ecp+0, -0x1.c80e2893e4952p-55},
    {5, 0, 1, 0x1.086fc6795526cp+0, 0x1.46381d7dbf48cp-56},
    {5, 0, 2, 0x1.0c49ba5e353f8p-2, -0x1.435f5884e4773p-56},
    {5, 0, 3, 0x1.2853f155d6c97p-5, 0x1.c59a1b0dc79e1p-59},
    {5, 0, 4, 0x1.6c16c16c16c15p-9, -0x1.2a59c20de7f49p-67},
    {5, 0, 5, 0x1.af83440e53db9p-14, -0x1.cf8a021b6412fp-69},
    {2, 2, 0, 0x1.be0370cdc8758p-1, 0x1.ed2885e971d82p-55},
    {2, 2, 1, 0x1.24ba3b416643ap-4, -0x1.44ea4a8c154c5p-58},
    {2, 2, 2, -0x1.ad9ff8b7dd697p-6, -0x1.cb2674f6ab937p-60},
    {2, 2, 3, -0x1.845c8a0ce5129p-9, 0x1.01e573ac901e5p-64},
    {2, 2, 4, 0x1.43a2730abee4bp-11, 0x1.b2e24a9670847p-66},
};
static const t_md_case t_md[] = {
    {0, 0, 0x1p+0, 0x0p+0, 0x1.3333333333333p-2, 0x0p+0, -0x1.999999999999ap-3, 0x0p+0, 0x1p+0, 0x0p+0, 0, 1},
    {1, 0, 0x1p-1, 0x0p+0, 0x1.3333333333333p-2, 0x0p+0, 0x0p+0, 0x0p+0, 0x1p+0, 0x0p+0, 1, 3},
    {0, 1, 0x1p+1, 0x0p+0, 0x0p+0, 0x0p+0, -0x1.6666666666666p-1, 0x0p+0, 0x1.f9add3739635fp-4, 0x0p+0, 4, 3},
    {2, 3, 0x1.8p+0, 0x0p+0, 0x1.6666666666666p-2, 0x0p+0, -0x1.999999999999ap-1, 0x0p+0, 0x1p+0, 0x0p+0, 7, 16},
    {3, 2, 0x1.ep+4, 0x0p+0, -0x1.47ae147ae147bp-7, 0x0p+0, 0x1.47ae147ae147bp-6, 0x0p+0, 0x1p-1, 0x0p+0, 23, 16},
    {4, 4, 0x1.47ae147ae147bp-5, 0x0p+0, 0x1.8p+0, 0x0p+0, -0x1.4p+1, 0x0p+0, 0x1p+0, 0x0p+0, 39, 24},
    {5, 5, 0x1.388p+13, 0x0p+0, 0x1.89374bc6a7efap-9, 0x0p+0, 0x1.0624dd2f1a9fcp-8, 0x0p+0, 0x1.0624dd2f1a9fcp-10, 0x0p+0, 63, 28},
    {5, 5, 0x1p+1, 0x0p+0, 0x1.199999999999ap+0, 0x0p+0, -0x1.ccccccccccccdp-1, 0x0p+0, 0x1p+0, 0x0p+0, 91, 28},
    {5, 0, 0x1.cp+2, 0x0p+0, 0x1.6666666666666p-1, 0x0p+0, 0x0p+0, 0x0p+0, 0x1p+0, 0x0p+0, 119, 10},
    {0, 5, 0x1.cp+2, 0x0p+0, 0x0p+0, 0x0p+0, -0x1.6666666666666p-1, 0x0p+0, 0x1p+0, 0x0p+0, 129, 10},
    {5, 3, 0x1.312dp+23, 0x0p+0, 0x1.a36e2eb1c432dp-14, 0x0p+0, -0x1.f75104d551d69p-16, 0x0p+0, 0x1.12e0be826d695p-29, 0x0p+0, 139, 23},
    {3, 5, 0x1p-1, 0x0p+0, -0x1.8p+1, 0x0p+0, 0x1p+1, 0x0p+0, 0x1p+0, 0x0p+0, 162, 23},
    {4, 5, 0x1.c9c38p+26, 0x0p+0, 0x1.4f8b588e368f1p-19, 0x0p+0, -0x1.27476ca61b882p-20, 0x0p+0, 0x1p+0, 0x0p+0, 185, 26},
    {5, 5, 0x1.8p+1, 0x1.8p-52, 0x1.ccccccccccccdp-1, 0x1.1p-55, -0x1.4cccccccccccdp+0, -0x1.4p-54, 0x1.999999999999ap-1, 0x1.9p-55, 211, 28},
};

static void test_md(void)
{
    const size_t ncase = sizeof(t_md) / sizeof(t_md[0]);
    double w_ref = 0.0, w_dbl = 0.0;
    int zero_ok = 1;
    for (size_t ic = 0; ic < ncase; ++ic) {
        const t_md_case *c = &t_md[ic];
        const int nj = c->lb + 1, nt = c->la + c->lb + 2;
        aim_dd E[512];
        double Ed[512];
        aim_dd_md_1d_gen(c->la, c->lb, t_dd(c->p_hi, c->p_lo), t_dd(c->pa_hi, c->pa_lo), t_dd(c->pb_hi, c->pb_lo), t_dd(c->k_hi, c->k_lo), E);
        /* entries outside t <= i + j are exactly zero */
        for (int i = 0; i <= c->la; ++i)
            for (int j = 0; j <= c->lb; ++j)
                for (int t = i + j + 1; t < nt; ++t)
                    if (E[((size_t)i * nj + j) * nt + t].hi != 0.0 || E[((size_t)i * nj + j) * nt + t].lo != 0.0) zero_ok = 0;
        /* reference rows, relative to the largest entry of the row */
        for (int r0 = 0; r0 < c->nent;) {
            int r1 = r0;
            double mx = 0.0, md = 0.0;
            const t_md_ent *row = &t_md_ent_all[c->off + r0];
            while (r1 < c->nent && t_md_ent_all[c->off + r1].i == row->i && t_md_ent_all[c->off + r1].j == row->j) ++r1;
            for (int q = r0; q < r1; ++q) {
                const t_md_ent *e = &t_md_ent_all[c->off + q];
                const double a = fabs(e->hi);
                if (a > mx) mx = a;
                const double d = t_abs_err(E[((size_t)e->i * nj + e->j) * nt + e->t], t_dd(e->hi, e->lo));
                if (d > md) md = d;
            }
            if (mx > 0.0 && md / mx > w_ref) w_ref = md / mx;
            r0 = r1;
        }
        /* the double library on the leading parts of the same inputs */
        aim_dd Eh[512];
        aim_dd_md_1d_gen(c->la, c->lb, t_dd(c->p_hi, 0.0), t_dd(c->pa_hi, 0.0), t_dd(c->pb_hi, 0.0), t_dd(c->k_hi, 0.0), Eh);
        aim_md_1d_gen_dyn(c->la, c->lb, c->p_hi, c->pa_hi, c->pb_hi, c->k_hi, Ed);
        for (int i = 0; i <= c->la; ++i)
            for (int j = 0; j <= c->lb; ++j) {
                double mx = 0.0, md = 0.0;
                for (int t = 0; t <= i + j; ++t) {
                    const size_t id = ((size_t)i * nj + j) * nt + t;
                    if (fabs(Eh[id].hi) > mx) mx = fabs(Eh[id].hi);
                    if (fabs(Eh[id].hi - Ed[id]) > md) md = fabs(Eh[id].hi - Ed[id]);
                }
                if (mx > 0.0 && md / mx > w_dbl) w_dbl = md / mx;
            }
    }
    printf("      (%zu cases, la, lb <= 5, off-centre PA, PB, p = 0.04 .. 1.2e8)\n", ncase);
    t_pass("entries outside t <= i + j are exactly zero", zero_ok);
    t_bound("E reference rows, relative to the largest entry of the (i, j) row", w_ref, 1e-29);
    t_bound("E against aim_md_1d_gen_dyn (the same inputs), relative to the largest entry of the row", w_dbl, 1e-13);
    {
        aim_dd E1[4];
        aim_dd_md_1d_gen(0, 0, t_dd(1.0, 0.0), t_dd(0.3, 0.0), t_dd(0.2, 0.0), t_dd(0.75, 0x1p-60), E1);
        t_pass("E[0] = kab for la = lb = 0", t_eq(E1[0], t_dd(0.75, 0x1p-60)));
    }
}

/* ---- 7. sliced GEMM ----------------------------------------------------------------------------------------------- */
/* a stateless generator of the matrices, identical to the one of the reference program (exact operations only) */
static uint64_t t_hash(uint64_t x)
{
    x += 0x9E3779B97F4A7C15ull;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
    return x ^ (x >> 31);
}

static double t_u01(uint64_t h) { return (double)(h >> 11) * 0x1p-53; }

/* entry (i, k) of the logical matrix with this seed: sign, power of two 2^e with |e| <= emax, mantissa 1 + u and a lo
 * part within half an ulp of hi */
static void t_entry(uint64_t seed, int i, int k, int emax, int with_lo, double *hi, double *lo)
{
    const uint64_t h1 = t_hash(seed * 1000003ull + (uint64_t)i * 65537ull + (uint64_t)k);
    const uint64_t h2 = t_hash(h1 ^ 0xA5A5A5A5ull), h3 = t_hash(h2 + 1ull);
    const int e = (int)(h2 % (uint64_t)(2 * emax + 1)) - emax;
    double h = ldexp(1.0 + t_u01(h1), e);
    if (h3 & 1ull) h = -h;
    double l = 0.0;
    if (with_lo) l = ldexp(t_u01(t_hash(h3)) - 0.5, e - 52);
    const double s = h + l;
    *lo = l - (s - h);
    *hi = s;
}

typedef struct {
    int i, j;
    double hi, lo, sabs;
} t_gemm_ent;

static const t_gemm_ent t_gemm_ref[] = { /* i, j, C_ij (hi, lo), sum_k |a_ik b_kj| */
    {3, 1, 0x1.8645b43f56563p+52, -0x1.1a07fb001ff4p-4, 0x1.248ad53a753c6p+54},
    {10, 6, -0x1.d4e07fa14dc9dp+51, -0x1.9f39782f34ea4p-3, 0x1.73aec96914167p+52},
    {5, 1, -0x1.4e41afe1e2ecp+51, 0x1.b6742910d7ca3p-4, 0x1.2cebf8e9d9081p+52},
    {0, 6, 0x1.11415a1a3e771p+53, 0x1.fbf2cd6fab19dp-3, 0x1.a45ec121468dbp+53},
    {7, 1, 0x1.e6a55f633a5fcp+49, 0x1.551b4c4922117p-5, 0x1.72025e8d058fep+50},
    {2, 6, 0x1.4d434c9307122p+53, -0x1.3934ce06c7db1p-1, 0x1.ad2192424eb44p+53},
    {9, 1, -0x1.3bd26cd5ef3ebp+54, -0x1.25c27157d9a72p+0, 0x1.62a205cfb8c3fp+54},
    {4, 6, 0x1.fc5bc24c34702p+53, -0x1.e955888314168p-1, 0x1.63cf48447440ap+54},
    {11, 1, 0x1.95d0a899a12f8p+40, 0x1.61249e629a6ccp-14, 0x1.7593162a5532p+52},
    {6, 6, 0x1.ffd04b092650ap+51, 0x1.ef32ab7559116p-8, 0x1.1d7b8f85638a8p+52},
    {1, 1, 0x1.8f5a04740ef84p+50, 0x1.a3029c0f0ea05p-4, 0x1.9baa5608a9e8fp+52},
    {8, 6, -0x1.638d025864b3cp+51, -0x1.5d3f4360fd0bbp-5, 0x1.d78856d4d7eabp+53},
    {3, 1, 0x1.8645b43f56563p+52, -0x1.1a07fb001ff4p-4, 0x1.248ad53a753c6p+54},
    {10, 6, -0x1.d4e07fa14dc9dp+51, -0x1.9f39782f34ea4p-3, 0x1.73aec96914167p+52},
    {5, 1, -0x1.4e41afe1e2ecp+51, 0x1.b6742910d7ca3p-4, 0x1.2cebf8e9d9081p+52},
    {0, 6, 0x1.11415a1a3e771p+53, 0x1.fbf2cd6fab19dp-3, 0x1.a45ec121468dbp+53},
    {7, 1, 0x1.e6a55f633a5fcp+49, 0x1.551b4c4922117p-5, 0x1.72025e8d058fep+50},
    {2, 6, 0x1.4d434c9307122p+53, -0x1.3934ce06c7db1p-1, 0x1.ad2192424eb44p+53},
    {9, 1, -0x1.3bd26cd5ef3ebp+54, -0x1.25c27157d9a72p+0, 0x1.62a205cfb8c3fp+54},
    {4, 6, 0x1.fc5bc24c34702p+53, -0x1.e955888314168p-1, 0x1.63cf48447440ap+54},
    {11, 1, 0x1.95d0a899a12f8p+40, 0x1.61249e629a6ccp-14, 0x1.7593162a5532p+52},
    {6, 6, 0x1.ffd04b092650ap+51, 0x1.ef32ab7559116p-8, 0x1.1d7b8f85638a8p+52},
    {1, 1, 0x1.8f5a04740ef84p+50, 0x1.a3029c0f0ea05p-4, 0x1.9baa5608a9e8fp+52},
    {8, 6, -0x1.638d025864b3cp+51, -0x1.5d3f4360fd0bbp-5, 0x1.d78856d4d7eabp+53},
    {3, 1, 0x1.8645b43f56563p+52, -0x1.1a07fb001ff4p-4, 0x1.248ad53a753c6p+54},
    {10, 6, -0x1.d4e07fa14dc9dp+51, -0x1.9f39782f34ea4p-3, 0x1.73aec96914167p+52},
    {5, 1, -0x1.4e41afe1e2ecp+51, 0x1.b6742910d7ca3p-4, 0x1.2cebf8e9d9081p+52},
    {0, 6, 0x1.11415a1a3e771p+53, 0x1.fbf2cd6fab19dp-3, 0x1.a45ec121468dbp+53},
    {7, 1, 0x1.e6a55f633a5fcp+49, 0x1.551b4c4922117p-5, 0x1.72025e8d058fep+50},
    {2, 6, 0x1.4d434c9307122p+53, -0x1.3934ce06c7db1p-1, 0x1.ad2192424eb44p+53},
};

/* a logical matrix (rows x cols, row-major) and its stored form (transposed when asked) */
typedef struct {
    int rows, cols;
    double *hi, *lo; /* logical */
} t_mat;

static double *t_dalloc(size_t n)
{
    double *p = (double *)calloc(n, sizeof(double));
    if (!p) {
        fprintf(stderr, "test_dd: out of memory\n");
        exit(2);
    }
    return p;
}

static t_mat t_mat_new(int rows, int cols, int with_lo)
{
    t_mat m;
    m.rows = rows;
    m.cols = cols;
    m.hi = (double *)calloc((size_t)rows * (size_t)cols, sizeof(double));
    m.lo = with_lo ? (double *)calloc((size_t)rows * (size_t)cols, sizeof(double)) : NULL;
    if (!m.hi || (with_lo && !m.lo)) {
        fprintf(stderr, "test_dd: out of memory\n");
        exit(2);
    }
    return m;
}

static void t_mat_free(t_mat *m)
{
    free(m->hi);
    free(m->lo);
    m->hi = m->lo = NULL;
}

/* the stored array of the matrix: itself, or its transpose */
static double *t_stored(const double *src, int rows, int cols, int trans)
{
    double *d = t_dalloc((size_t)rows * (size_t)cols);
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j) d[trans ? (size_t)j * rows + i : (size_t)i * cols + j] = src[(size_t)i * cols + j];
    return d;
}

/* C = A B from the logical matrices with the kit's own operations: the scalar DD reference */
static void t_ref_gemm(const t_mat *A, const t_mat *B, aim_dd *C, double *sabs)
{
    for (int i = 0; i < A->rows; ++i)
        for (int j = 0; j < B->cols; ++j) {
            aim_dd acc = t_dd(0.0, 0.0);
            double sa = 0.0;
            for (int k = 0; k < A->cols; ++k) {
                const size_t ia = (size_t)i * A->cols + k, ib = (size_t)k * B->cols + j;
                const aim_dd a = t_dd(A->hi[ia], A->lo ? A->lo[ia] : 0.0), b = t_dd(B->hi[ib], B->lo ? B->lo[ib] : 0.0);
                acc = aim_dd_add(acc, aim_dd_mul(a, b));
                sa += fabs(A->hi[ia] * B->hi[ib]);
            }
            C[(size_t)i * B->cols + j] = acc;
            sabs[(size_t)i * B->cols + j] = sa;
        }
}

/* run aim_dd_gemm on the logical matrices through the four stored forms; returns the worst |C - ref| / sum|a||b| and
 * sets *bad on a status other than AIM_OK. ref (m x n) and sabs may be NULL: then the scalar DD reference is made. */
static double t_run_gemm(const t_mat *A, const t_mat *B, int ta, int tb, int slices_a, int slices_b, const aim_dd *ref_in,
                         const double *sabs_in, int *bad)
{
    const int m = A->rows, n = B->cols, k = A->cols;
    double *Ah = t_stored(A->hi, m, k, ta), *Al = A->lo ? t_stored(A->lo, m, k, ta) : NULL;
    double *Bh = t_stored(B->hi, k, n, tb), *Bl = B->lo ? t_stored(B->lo, k, n, tb) : NULL;
    aim_dd_operand *oa = NULL, *ob = NULL;
    aim_dd_gemm_ws *ws = NULL;
    double *Ch = t_dalloc((size_t)m * n), *Cl = t_dalloc((size_t)m * n), *sabs = t_dalloc((size_t)m * n);
    aim_dd *ref = (aim_dd *)calloc((size_t)m * n, sizeof(aim_dd));
    double worst = 1e300;
    if (!ref) {
        fprintf(stderr, "test_dd: out of memory\n");
        exit(2);
    }
    if (aim_dd_operand_create(&oa, ta ? k : m, ta ? m : k, k, ta ? 1 : 0, slices_a, Ah, Al) != AIM_OK ||
        aim_dd_operand_create(&ob, tb ? n : k, tb ? k : n, k, tb ? 0 : 1, slices_b, Bh, Bl) != AIM_OK ||
        aim_dd_gemm_ws_create(&ws, (int64_t)m * n) != AIM_OK) {
        *bad = 1;
    } else {
        for (int i = 0; i < m * n; ++i) Ch[i] = Cl[i] = NAN;
        if (aim_dd_gemm(ws, ta, tb, m, n, k, oa, ob, Ch, Cl) != AIM_OK) {
            *bad = 1;
        } else {
            if (ref_in) {
                memcpy(ref, ref_in, (size_t)m * n * sizeof(aim_dd));
                memcpy(sabs, sabs_in, (size_t)m * n * sizeof(double));
            } else {
                t_ref_gemm(A, B, ref, sabs);
            }
            worst = 0.0;
            for (int i = 0; i < m * n; ++i) {
                double e = t_abs_err(t_dd(Ch[i], Cl[i]), ref[i]) / (sabs[i] > 0.0 ? sabs[i] : 1.0);
                if (!(e <= 1.0)) e = 1.0; /* a NaN or a gross error counts as 1 */
                if (e > worst) worst = e;
                if (sabs[i] == 0.0 && (Ch[i] != 0.0 || Cl[i] != 0.0)) worst = 1.0;
            }
        }
    }
    aim_dd_operand_free(oa);
    aim_dd_operand_free(ob);
    aim_dd_gemm_ws_free(ws);
    free(Ah); free(Al); free(Bh); free(Bl); free(Ch); free(Cl); free(ref); free(sabs);
    return worst;
}

static void t_fill(t_mat *M, uint64_t seed, int emax, int with_lo)
{
    for (int i = 0; i < M->rows; ++i)
        for (int j = 0; j < M->cols; ++j) {
            double h, l;
            t_entry(seed, i, j, emax, with_lo, &h, &l);
            M->hi[(size_t)i * M->cols + j] = h;
            if (with_lo) M->lo[(size_t)i * M->cols + j] = l;
        }
}

/* every logical row of A (every logical column of B when by_col) scaled by its own power of two 2^f, |f| <= emax */
static void t_scale_lines(t_mat *M, int by_col, int emax, uint64_t seed)
{
    const int lines = by_col ? M->cols : M->rows;
    for (int ln = 0; ln < lines; ++ln) {
        const int f = (int)(t_hash(seed + (uint64_t)ln) % (uint64_t)(2 * emax + 1)) - emax;
        for (int q = 0; q < (by_col ? M->rows : M->cols); ++q) {
            const size_t id = by_col ? (size_t)q * M->cols + ln : (size_t)ln * M->cols + q;
            M->hi[id] = ldexp(M->hi[id], f);
            if (M->lo) M->lo[id] = ldexp(M->lo[id], f);
        }
    }
}

static void test_gemm_exact_integers(void)
{
    static const int shapes[][3] = {{1, 1, 1}, {2, 3, 4}, {5, 4, 7}, {6, 5, 160}, {4, 7, 575}, {3, 3, 1654}, {3, 2, 2048}, {9, 8, 2049}};
    int ok = 1;
    for (size_t is = 0; is < sizeof(shapes) / sizeof(shapes[0]); ++is) {
        const int m = shapes[is][0], n = shapes[is][1], k = shapes[is][2];
        for (int big = 0; big < 2; ++big) { /* entries below 1000, or up to 2^24 (sums to 2^59, beyond one double) */
            t_mat A = t_mat_new(m, k, 0), B = t_mat_new(k, n, 0);
            const int64_t lim = big ? ((int64_t)1 << 24) : 1000;
            for (int i = 0; i < m * k; ++i) A.hi[i] = (double)((int64_t)(t_rnd64() % (uint64_t)(2 * lim + 1)) - lim);
            for (int i = 0; i < k * n; ++i) B.hi[i] = (double)((int64_t)(t_rnd64() % (uint64_t)(2 * lim + 1)) - lim);
            for (int combo = 0; combo < 4; ++combo) {
                const int ta = combo & 1, tb = combo >> 1;
                double *Ah = t_stored(A.hi, m, k, ta), *Bh = t_stored(B.hi, k, n, tb);
                aim_dd_operand *oa = NULL, *ob = NULL;
                aim_dd_gemm_ws *ws = NULL;
                double *Ch = t_dalloc((size_t)m * n), *Cl = t_dalloc((size_t)m * n);
                if (aim_dd_operand_create(&oa, ta ? k : m, ta ? m : k, k, ta ? 1 : 0, 0, Ah, NULL) != AIM_OK ||
                    aim_dd_operand_create(&ob, tb ? n : k, tb ? k : n, k, tb ? 0 : 1, 0, Bh, NULL) != AIM_OK ||
                    aim_dd_gemm_ws_create(&ws, (int64_t)m * n) != AIM_OK ||
                    aim_dd_gemm(ws, ta, tb, m, n, k, oa, ob, Ch, Cl) != AIM_OK) {
                    ok = 0;
                } else {
                    for (int i = 0; i < m; ++i)
                        for (int j = 0; j < n; ++j) {
                            int64_t v = 0;
                            for (int q = 0; q < k; ++q) v += (int64_t)A.hi[(size_t)i * k + q] * (int64_t)B.hi[(size_t)q * n + j];
                            const double hi = (double)v, lo = (double)(v - (int64_t)hi);
                            if (Ch[(size_t)i * n + j] != hi || Cl[(size_t)i * n + j] != lo) ok = 0;
                        }
                }
                aim_dd_operand_free(oa); aim_dd_operand_free(ob); aim_dd_gemm_ws_free(ws);
                free(Ah); free(Bh); free(Ch); free(Cl);
            }
            t_mat_free(&A); t_mat_free(&B);
        }
    }
    t_pass("gemm of small integer matrices is exact (m, n, k up to 9, 8, 2049; entries to 2^24; all four transposes)", ok);
}

static void test_gemm_cancellation(void)
{
    /* rows (1e15 s, 1, -1e15 s, 0 ...) against columns of ones: exactly 1; the three entries at pseudo-random places */
    static const double mags[] = {1e15, 1e20, 1e30};
    int ok = 1;
    for (size_t im = 0; im < sizeof(mags) / sizeof(mags[0]); ++im) {
        for (int variant = 0; variant < 2; ++variant) { /* 0: result exactly 1, 1: 1 + 2^-80 (a DD result) */
            const int m = 6, n = 5, k = 575;
            t_mat A = t_mat_new(m, k, 0), B = t_mat_new(k, n, 0);
            for (int i = 0; i < m; ++i) {
                const int a = (int)(t_hash(100 + (uint64_t)i) % (uint64_t)k), b = (a + 1 + (int)(t_hash(200 + (uint64_t)i) % 50u)) % k;
                int c = (b + 3) % k, d = (c + 7) % k;
                if (c == a) c = (c + 1) % k;
                if (d == a || d == b || d == c) d = (d + 2) % k;
                A.hi[(size_t)i * k + a] = mags[im] * (double)(1 + i);
                A.hi[(size_t)i * k + b] = -mags[im] * (double)(1 + i);
                A.hi[(size_t)i * k + c] = 1.0;
                if (variant) A.hi[(size_t)i * k + d] = 0x1p-80;
            }
            for (int i = 0; i < k * n; ++i) B.hi[i] = 1.0;
            for (int combo = 0; combo < 4; ++combo) {
                const int ta = combo & 1, tb = combo >> 1;
                double *Ah = t_stored(A.hi, m, k, ta), *Bh = t_stored(B.hi, k, n, tb);
                aim_dd_operand *oa = NULL, *ob = NULL;
                aim_dd_gemm_ws *ws = NULL;
                double Ch[30], Cl[30];
                if (aim_dd_operand_create(&oa, ta ? k : m, ta ? m : k, k, ta ? 1 : 0, 0, Ah, NULL) != AIM_OK ||
                    aim_dd_operand_create(&ob, tb ? n : k, tb ? k : n, k, tb ? 0 : 1, 0, Bh, NULL) != AIM_OK ||
                    aim_dd_gemm_ws_create(&ws, (int64_t)m * n) != AIM_OK ||
                    aim_dd_gemm(ws, ta, tb, m, n, k, oa, ob, Ch, Cl) != AIM_OK) {
                    ok = 0;
                } else {
                    for (int i = 0; i < m * n; ++i)
                        if (Ch[i] != 1.0 || Cl[i] != (variant ? 0x1p-80 : 0.0)) ok = 0;
                }
                aim_dd_operand_free(oa); aim_dd_operand_free(ob); aim_dd_gemm_ws_free(ws);
                free(Ah); free(Bh);
            }
            t_mat_free(&A); t_mat_free(&B);
        }
    }
    t_pass("gemm: rows (1e15 s, 1, -1e15 s) against ones give exactly 1 (also 1e20, 1e30, and 1 + 2^-80 as a DD result)", ok);
}

static void test_gemm_random(void)
{
    static const int shapes[][3] = {{9, 8, 7}, {10, 9, 160}, {10, 9, 575}, {8, 7, 1654}, {6, 5, 2048}};
    double w_wide = 0.0, w_line = 0.0, w_lo_null = 0.0, w_narrow = 0.0;
    int bad = 0;
    for (size_t is = 0; is < sizeof(shapes) / sizeof(shapes[0]); ++is) {
        const int m = shapes[is][0], n = shapes[is][1], k = shapes[is][2];
        const int combos = (shapes[is][2] == 7 || shapes[is][2] == 575 || shapes[is][2] == 2048) ? 4 : 1;
        for (int combo = 0; combo < combos; ++combo) {
            const int ta = combo & 1, tb = combo >> 1;
            double e;
            {
                /* every entry 2^U(-33, 33) (about 20 orders of magnitude), both operands DD */
                t_mat A = t_mat_new(m, k, 1), B = t_mat_new(k, n, 1);
                t_fill(&A, 21 + (uint64_t)is, 33, 1);
                t_fill(&B, 22 + (uint64_t)is, 33, 1);
                e = t_run_gemm(&A, &B, ta, tb, 0, 0, NULL, NULL, &bad);
                if (e > w_wide) w_wide = e;
                t_mat_free(&A); t_mat_free(&B);
            }
            {
                /* every row of A and column of B scaled by 2^U(-33, 33), within a line the entries are 2^U(-2, 2) */
                t_mat A = t_mat_new(m, k, 1), B = t_mat_new(k, n, 1);
                t_fill(&A, 31 + (uint64_t)is, 2, 1);
                t_fill(&B, 32 + (uint64_t)is, 2, 1);
                t_scale_lines(&A, 0, 33, 7);
                t_scale_lines(&B, 1, 33, 8);
                e = t_run_gemm(&A, &B, ta, tb, 0, 0, NULL, NULL, &bad);
                if (e > w_line) w_line = e;
                t_mat_free(&A); t_mat_free(&B);
            }
            {
                /* lo == NULL: a double matrix on either side, and both */
                t_mat A = t_mat_new(m, k, 0), B = t_mat_new(k, n, 1), A2 = t_mat_new(m, k, 1), B2 = t_mat_new(k, n, 0);
                t_fill(&A, 41 + (uint64_t)is, 33, 0);
                t_fill(&B, 42 + (uint64_t)is, 33, 1);
                t_fill(&A2, 43 + (uint64_t)is, 33, 1);
                t_fill(&B2, 44 + (uint64_t)is, 33, 0);
                e = t_run_gemm(&A, &B, ta, tb, 0, 0, NULL, NULL, &bad);
                if (e > w_lo_null) w_lo_null = e;
                e = t_run_gemm(&A2, &B2, ta, tb, 0, 0, NULL, NULL, &bad);
                if (e > w_lo_null) w_lo_null = e;
                e = t_run_gemm(&A, &B2, ta, tb, 0, 0, NULL, NULL, &bad);
                if (e > w_lo_null) w_lo_null = e;
                t_mat_free(&A); t_mat_free(&B); t_mat_free(&A2); t_mat_free(&B2);
            }
            {
                /* the engine's configuration: explicit slice counts (6 for a DD operand, 4 for a double one), entries
                 * within a few decades of the largest of their line */
                t_mat A = t_mat_new(m, k, 1), B = t_mat_new(k, n, 0);
                t_fill(&A, 51 + (uint64_t)is, 5, 1);
                t_fill(&B, 52 + (uint64_t)is, 3, 0);
                e = t_run_gemm(&A, &B, ta, tb, 6, 4, NULL, NULL, &bad);
                if (e > w_narrow) w_narrow = e;
                t_mat_free(&A); t_mat_free(&B);
            }
        }
    }
    t_pass("gemm creates, multiplies and frees without a failing status", bad == 0);
    t_bound("gemm, DD x DD, entries spanning 20 orders of magnitude, k = 7 .. 2048, vs the scalar DD reference (|C - ref| / sum|a||b|)", w_wide, 1e-28);
    t_bound("gemm, rows and columns scaled by 2^U(-33, 33), vs the scalar DD reference", w_line, 1e-28);
    t_bound("gemm, lo == NULL on either or both sides, vs the scalar DD reference", w_lo_null, 1e-28);
    t_bound("gemm, explicit 6 and 4 slices on entries within a few decades of the line maximum", w_narrow, 1e-28);
}

static void test_gemm_reference_table(void)
{
    const int m = 12, n = 10, k = 575;
    double worst = 0.0;
    int bad = 0;
    t_mat A = t_mat_new(m, k, 1), B = t_mat_new(k, n, 1);
    t_fill(&A, 11, 33, 1);
    t_fill(&B, 12, 20, 1);
    for (int combo = 0; combo < 4; ++combo) {
        const int ta = combo & 1, tb = combo >> 1;
        double *Ah = t_stored(A.hi, m, k, ta), *Al = t_stored(A.lo, m, k, ta), *Bh = t_stored(B.hi, k, n, tb), *Bl = t_stored(B.lo, k, n, tb);
        aim_dd_operand *oa = NULL, *ob = NULL;
        aim_dd_gemm_ws *ws = NULL;
        double Ch[120], Cl[120];
        if (aim_dd_operand_create(&oa, ta ? k : m, ta ? m : k, k, ta ? 1 : 0, 0, Ah, Al) != AIM_OK ||
            aim_dd_operand_create(&ob, tb ? n : k, tb ? k : n, k, tb ? 0 : 1, 0, Bh, Bl) != AIM_OK ||
            aim_dd_gemm_ws_create(&ws, (int64_t)m * n) != AIM_OK || aim_dd_gemm(ws, ta, tb, m, n, k, oa, ob, Ch, Cl) != AIM_OK) {
            bad = 1;
        } else {
            for (size_t q = 0; q < sizeof(t_gemm_ref) / sizeof(t_gemm_ref[0]); ++q) {
                const t_gemm_ent *e = &t_gemm_ref[q];
                const size_t id = (size_t)e->i * n + e->j;
                double err = t_abs_err(t_dd(Ch[id], Cl[id]), t_dd(e->hi, e->lo)) / e->sabs;
                if (!(err <= 1.0)) err = 1.0;
                if (err > worst) worst = err;
            }
        }
        aim_dd_operand_free(oa); aim_dd_operand_free(ob); aim_dd_gemm_ws_free(ws);
        free(Ah); free(Al); free(Bh); free(Bl);
    }
    t_mat_free(&A); t_mat_free(&B);
    t_pass("gemm reference-table case runs", bad == 0);
    t_bound("gemm entries against the independent high-precision reference (12 x 575 x 10, DD x DD, all four transposes)", worst, 1e-28);
}

static void test_gemm_stress(void)
{
    /* (a) every entry +-(1 - 2^-53): the largest slice values, k = 2048 terms; all +: C = k (1 - 2^-52 + 2^-106) exactly */
    int ok = 1;
    {
        const int m = 3, n = 3, k = 2048;
        t_mat A = t_mat_new(m, k, 0), B = t_mat_new(k, n, 0);
        for (int i = 0; i < m * k; ++i) A.hi[i] = 1.0 - 0x1p-53;
        for (int i = 0; i < k * n; ++i) B.hi[i] = 1.0 - 0x1p-53;
        double *Ch = t_dalloc(9), *Cl = t_dalloc(9);
        aim_dd_operand *oa = NULL, *ob = NULL;
        aim_dd_gemm_ws *ws = NULL;
        if (aim_dd_operand_create(&oa, m, k, k, 0, 0, A.hi, NULL) != AIM_OK || aim_dd_operand_create(&ob, k, n, k, 1, 0, B.hi, NULL) != AIM_OK ||
            aim_dd_gemm_ws_create(&ws, 9) != AIM_OK || aim_dd_gemm(ws, 0, 0, m, n, k, oa, ob, Ch, Cl) != AIM_OK) {
            ok = 0;
        } else {
            for (int i = 0; i < 9; ++i)
                if (Ch[i] != 2048.0 - 0x1p-41 || Cl[i] != 0x1p-95) ok = 0;
        }
        aim_dd_operand_free(oa); aim_dd_operand_free(ob); aim_dd_gemm_ws_free(ws);
        free(Ch); free(Cl);
        t_mat_free(&A); t_mat_free(&B);
    }
    t_pass("gemm: 2048 products of (1 - 2^-53)^2 sum to 2048 - 2^-41 + 2^-95 exactly (largest slice values, exactness bound)", ok);
    /* (b) random signs with the same magnitudes against the scalar reference */
    {
        const int m = 5, n = 4, k = 1654;
        t_mat A = t_mat_new(m, k, 0), B = t_mat_new(k, n, 0);
        for (int i = 0; i < m * k; ++i) A.hi[i] = (t_rnd64() & 1u) ? 1.0 - 0x1p-53 : -(1.0 - 0x1p-53);
        for (int i = 0; i < k * n; ++i) B.hi[i] = (t_rnd64() & 1u) ? 1.0 - 0x1p-53 : -(1.0 - 0x1p-53);
        int bad = 0;
        const double e = t_run_gemm(&A, &B, 0, 0, 0, 0, NULL, NULL, &bad);
        t_mat_free(&A); t_mat_free(&B);
        t_bound("gemm: random signs, all entries +-(1 - 2^-53), k = 1654, vs the scalar DD reference", e, 1e-28);
        t_pass("gemm stress case runs", bad == 0);
    }
}

static void test_gemm_update_zero_status(void)
{
    int ok = 1, ok_zero = 1, ok_stat = 1;
    /* operand_update: create empty (hi == NULL, sized for DD), update with new data several times, also lo -> NULL */
    {
        const int m = 8, n = 6, k = 160;
        t_mat B = t_mat_new(k, n, 0);
        t_fill(&B, 61, 3, 0);
        double *Bh = t_stored(B.hi, k, n, 0);
        aim_dd_operand *ob = NULL, *oa = NULL;
        aim_dd_gemm_ws *ws = NULL;
        if (aim_dd_operand_create(&ob, k, n, k, 1, 0, Bh, NULL) != AIM_OK || aim_dd_operand_create(&oa, m, k, k, 0, 6, NULL, NULL) != AIM_OK ||
            aim_dd_gemm_ws_create(&ws, (int64_t)m * n) != AIM_OK) {
            ok = 0;
        } else {
            for (int round = 0; round < 5; ++round) {
                t_mat A = t_mat_new(m, k, round % 2 == 0);
                t_fill(&A, 70 + (uint64_t)round, 5, A.lo != NULL);
                if (aim_dd_operand_update(oa, A.hi, A.lo) != AIM_OK) ok = 0;
                double Ch[48], Cl[48];
                if (aim_dd_gemm(ws, 0, 0, m, n, k, oa, ob, Ch, Cl) != AIM_OK) ok = 0;
                aim_dd ref[48];
                double sabs[48];
                t_ref_gemm(&A, &B, ref, sabs);
                for (int i = 0; i < m * n; ++i)
                    if (!(t_abs_err(t_dd(Ch[i], Cl[i]), ref[i]) <= 1e-28 * sabs[i])) ok = 0;
                t_mat_free(&A);
            }
        }
        aim_dd_operand_free(oa); aim_dd_operand_free(ob); aim_dd_gemm_ws_free(ws);
        free(Bh);
        t_mat_free(&B);
    }
    t_pass("operand_update: re-slicing an operand five times (DD and lo == NULL data, 6 slices) keeps the 1e-28 bound", ok);
    /* a case whose rows are all zero, and one whose matrix is zero; the output buffers start as NaN */
    {
        const int m = 7, n = 5, k = 575;
        t_mat A = t_mat_new(m, k, 1), B = t_mat_new(k, n, 1);
        t_fill(&A, 81, 20, 1);
        t_fill(&B, 82, 20, 1);
        for (int j = 0; j < k; ++j) { /* rows 0, 3 and 6 of A are zero, column 2 of B is zero */
            A.hi[(size_t)0 * k + j] = A.lo[(size_t)0 * k + j] = 0.0;
            A.hi[(size_t)3 * k + j] = A.lo[(size_t)3 * k + j] = 0.0;
            A.hi[(size_t)6 * k + j] = A.lo[(size_t)6 * k + j] = 0.0;
        }
        for (int q = 0; q < k; ++q) B.hi[(size_t)q * n + 2] = B.lo[(size_t)q * n + 2] = 0.0;
        int bad = 0;
        const double e = t_run_gemm(&A, &B, 0, 0, 0, 0, NULL, NULL, &bad);
        T_CHECK(ok_zero, (bad == 0) && (e <= 1e-28)); /* check the zero rows and the zero column bitwise */
        {
            double *Ah = t_stored(A.hi, m, k, 0), *Al = t_stored(A.lo, m, k, 0), *Bh = t_stored(B.hi, k, n, 0), *Bl = t_stored(B.lo, k, n, 0);
            aim_dd_operand *oa = NULL, *ob = NULL;
            aim_dd_gemm_ws *ws = NULL;
            double Ch[35], Cl[35];
            for (int i = 0; i < 35; ++i) Ch[i] = Cl[i] = NAN;
            if (aim_dd_operand_create(&oa, m, k, k, 0, 0, Ah, Al) != AIM_OK || aim_dd_operand_create(&ob, k, n, k, 1, 0, Bh, Bl) != AIM_OK ||
                aim_dd_gemm_ws_create(&ws, 35) != AIM_OK || aim_dd_gemm(ws, 0, 0, m, n, k, oa, ob, Ch, Cl) != AIM_OK) {
                ok_zero = 0;
            } else {
                for (int i = 0; i < m; ++i)
                    for (int j = 0; j < n; ++j)
                        if ((i == 0 || i == 3 || i == 6 || j == 2) && (Ch[i * n + j] != 0.0 || Cl[i * n + j] != 0.0)) ok_zero = 0;
                /* the same product again from a second workspace: bitwise equal (no hidden state) */
                aim_dd_gemm_ws *ws2 = NULL;
                double Ch2[35], Cl2[35];
                if (aim_dd_gemm_ws_create(&ws2, 64) != AIM_OK || aim_dd_gemm(ws2, 0, 0, m, n, k, oa, ob, Ch2, Cl2) != AIM_OK ||
                    memcmp(Ch, Ch2, sizeof(Ch)) != 0 || memcmp(Cl, Cl2, sizeof(Cl)) != 0)
                    ok_zero = 0;
                aim_dd_gemm_ws_free(ws2);
            }
            /* all-zero A */
            aim_dd_operand *oz = NULL;
            double *zero = t_dalloc((size_t)m * k);
            if (aim_dd_operand_create(&oz, m, k, k, 0, 0, zero, NULL) != AIM_OK) ok_zero = 0;
            else {
                for (int i = 0; i < 35; ++i) Ch[i] = Cl[i] = NAN;
                if (aim_dd_gemm(ws, 0, 0, m, n, k, oz, ob, Ch, Cl) != AIM_OK) ok_zero = 0;
                for (int i = 0; i < 35; ++i)
                    if (Ch[i] != 0.0 || Cl[i] != 0.0) ok_zero = 0;
            }
            aim_dd_operand_free(oz);
            free(zero);
            aim_dd_operand_free(oa); aim_dd_operand_free(ob); aim_dd_gemm_ws_free(ws);
            free(Ah); free(Al); free(Bh); free(Bl);
        }
        t_mat_free(&A); t_mat_free(&B);
    }
    t_pass("gemm: zero rows of A, a zero column of B and an all-zero A give exact zeros (NaN-filled outputs overwritten), repeat is bitwise equal", ok_zero);
    /* statuses */
    {
        const int m = 4, n = 3, k = 20;
        double a[80], b[60], c1[12], c2[12];
        for (int i = 0; i < 80; ++i) a[i] = 1.0 + 0.01 * i;
        for (int i = 0; i < 60; ++i) b[i] = 1.0 - 0.01 * i;
        aim_dd_operand *oa = NULL, *ob = NULL, *bad = NULL;
        aim_dd_gemm_ws *ws = NULL, *tiny = NULL, *junk = NULL;
        T_CHECK(ok_stat, aim_dd_operand_create(&oa, m, k, k, 0, 0, a, NULL) == AIM_OK);
        T_CHECK(ok_stat, aim_dd_operand_create(&ob, k, n, k, 1, 0, b, NULL) == AIM_OK);
        T_CHECK(ok_stat, aim_dd_gemm_ws_create(&ws, 12) == AIM_OK && aim_dd_gemm_ws_create(&tiny, 6) == AIM_OK);
        T_CHECK(ok_stat, aim_dd_gemm(ws, 0, 0, m, n, k, oa, ob, c1, c2) == AIM_OK);
        T_CHECK(ok_stat, aim_dd_gemm(ws, 1, 0, m, n, k, oa, ob, c1, c2) == AIM_ERR_ARG); /* A is stored m x k, not k x m */
        T_CHECK(ok_stat, aim_dd_gemm(ws, 0, 1, m, n, k, oa, ob, c1, c2) == AIM_ERR_ARG); /* B scaled per column, not per row */
        T_CHECK(ok_stat, aim_dd_gemm(ws, 0, 0, m, n, k + 1, oa, ob, c1, c2) == AIM_ERR_ARG); /* inner dimension */
        T_CHECK(ok_stat, aim_dd_gemm(ws, 0, 0, m + 1, n, k, oa, ob, c1, c2) == AIM_ERR_ARG); /* shape */
        T_CHECK(ok_stat, aim_dd_gemm(ws, 2, 0, m, n, k, oa, ob, c1, c2) == AIM_ERR_ARG); /* transpose flag */
        T_CHECK(ok_stat, aim_dd_gemm(tiny, 0, 0, m, n, k, oa, ob, c1, c2) == AIM_ERR_NOMEM); /* workspace too small */
        T_CHECK(ok_stat, aim_dd_gemm(NULL, 0, 0, m, n, k, oa, ob, c1, c2) == AIM_ERR_ARG);
        T_CHECK(ok_stat, aim_dd_gemm(ws, 0, 0, m, n, k, NULL, ob, c1, c2) == AIM_ERR_ARG);
        T_CHECK(ok_stat, aim_dd_gemm(ws, 0, 0, 0, n, k, oa, ob, c1, c2) == AIM_OK); /* empty product */
        T_CHECK(ok_stat, aim_dd_operand_create(&bad, m, k, k, 1, 0, a, NULL) == AIM_ERR_ARG); /* scale axis against the inner dimension */
        T_CHECK(ok_stat, aim_dd_operand_create(&bad, m, k, k + 1, 0, 0, a, NULL) == AIM_ERR_ARG);
        T_CHECK(ok_stat, aim_dd_operand_create(&bad, m, k, k, 0, 65, a, NULL) == AIM_ERR_ARG);
        T_CHECK(ok_stat, aim_dd_operand_create(&bad, 0, k, k, 0, 0, a, NULL) == AIM_ERR_ARG);
        T_CHECK(ok_stat, aim_dd_operand_create(NULL, m, k, k, 0, 0, a, NULL) == AIM_ERR_ARG);
        T_CHECK(ok_stat, aim_dd_gemm_ws_create(&junk, 0) == AIM_ERR_ARG && junk == NULL && aim_dd_gemm_ws_create(NULL, 8) == AIM_ERR_ARG); /* non-finite data: refused by create and by update, the operand keeps its previous slices */
        double bad_a[80];
        memcpy(bad_a, a, sizeof(a));
        bad_a[37] = NAN;
        T_CHECK(ok_stat, aim_dd_operand_create(&bad, m, k, k, 0, 0, bad_a, NULL) == AIM_ERR_RANGE && bad == NULL);
        bad_a[37] = INFINITY;
        T_CHECK(ok_stat, aim_dd_operand_update(oa, bad_a, NULL) == AIM_ERR_RANGE);
        {
            double lo_a[80] = {0};
            aim_dd_operand *odd = NULL;
            T_CHECK(ok_stat, aim_dd_operand_create(&odd, m, k, k, 0, 0, a, lo_a) == AIM_OK);
            lo_a[5] = NAN;
            T_CHECK(ok_stat, aim_dd_operand_update(odd, a, lo_a) == AIM_ERR_RANGE);
            aim_dd_operand_free(odd);
        }
        {
            double c3[12], c4[12];
            T_CHECK(ok_stat, aim_dd_gemm(ws, 0, 0, m, n, k, oa, ob, c3, c4) == AIM_OK);
            for (int i = 0; i < 12; ++i)
                if (c3[i] != c1[i] || c4[i] != c2[i]) ok_stat = 0; /* unchanged by the failed updates */
        }
        T_CHECK(ok_stat, aim_dd_operand_update(NULL, a, NULL) == AIM_ERR_ARG && aim_dd_operand_update(oa, NULL, NULL) == AIM_ERR_ARG); /* DD data into an operand made for a double matrix with too few slices is refused */
        {
            aim_dd_operand *od = NULL;
            double lo_a[80] = {0};
            T_CHECK(ok_stat, aim_dd_operand_create(&od, m, k, k, 0, 3, a, NULL) == AIM_OK);
            T_CHECK(ok_stat, aim_dd_operand_update(od, a, lo_a) == AIM_ERR_ARG);
            aim_dd_operand_free(od);
        }
        aim_dd_operand_free(oa); aim_dd_operand_free(ob); aim_dd_gemm_ws_free(ws); aim_dd_gemm_ws_free(tiny);
        aim_dd_operand_free(NULL);
        aim_dd_gemm_ws_free(NULL);
    }
    t_pass("gemm and operand statuses: ARG for shapes, axes, flags, NULL, slices; NOMEM for a small workspace; RANGE for NaN / Inf, operand intact", ok_stat);
}

int main(void)
{
    test_error_free();
    test_arith_exact();
    test_arith_identities();
    test_exp();
    test_boys();
    test_pair_radial();
    test_md();
    test_gemm_exact_integers();
    test_gemm_cancellation();
    test_gemm_random();
    test_gemm_reference_table();
    test_gemm_stress();
    test_gemm_update_zero_status();
    if (t_failures == 0) printf("PASS: test_dd (all checks)\n");
    else printf("FAIL: test_dd (%d checks failed)\n", t_failures);
    return t_failures == 0 ? 0 : 1;
}
