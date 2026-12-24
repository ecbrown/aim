/*
 * aim_dd.h -- double-double arithmetic, Boys function, Hermite recursions and sliced GEMM (internal; FROZEN INTERFACE)
 *
 * The fast four-component field engine (aim_wfx_4c_fast.c) evaluates the transition fields near a heavy nucleus in
 * double-double (DD) arithmetic: a value is the unevaluated sum hi + lo of two doubles with |lo| <= ulp(hi)/2, about
 * 106 bits. Everything here is ISO C17: `fma` from <math.h> is the only extension of precision used; no `long double`
 * (plain double on arm64), no `__float128`, no compiler intrinsics, no compiler flag that contracts or reassociates
 * floating-point expressions (the library is built with -ffp-contract=off and must stay correct under it and under
 * -O2; the error-free transformations below must survive that). All functions are reentrant and have no mutable
 * static state; none allocates except the ones named *_create / *_update_alloc.
 *
 * ACCURACY CONTRACT (relative to the exact value, for inputs that are exactly the DD numbers given):
 *   add, sub, mul, div, sqrt, mul_d, add_d : <= 4e-31 (about 4 u^2, u = 2^-53)
 *   exp(x), -745 <= x <= 709                : <= 1e-29; for x < -745.2 the result is exactly {0, 0}; between -708 and
 *                                              -745.2 the result is subnormal and only hi is meaningful (lo = 0)
 *   boys(n, T), 0 <= n <= AIM_DD_BOYS_NMAX, T >= 0 : <= 1e-28 for every n, for T in [0, 1e12]
 *   pair_radial: each entry of rc, rk <= 1e-26 relative to the largest entry of the same total order t+u+v, for l_c <= 16 and
 *                l_k <= 17 (3e-26 at 18, 1e-20 at 34 / 35: the conditioning of the recursion; see aim_dd.c)
 *   md_1d_gen: each entry <= 1e-29 relative to the largest entry of the same (i, j) row (entries that are exactly
 *              zero in exact arithmetic are zero or below 1e-29 of that scale)
 *   gemm: |C_ij - exact_ij| <= 1e-28 * sum_k |op(A)_ik| |op(B)_kj|   (componentwise, independent of cancellation)
 * Non-finite input anywhere returns AIM_ERR_RANGE, outputs unspecified.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_DD_H
#define AIM_DD_H

#include "aim_internal.h"

#include <math.h>
#include <stdint.h>

#define AIM_DD_BOYS_NMAX 40

typedef struct aim_dd {
    double hi;
    double lo;
} aim_dd;

/* ---- error-free transformations (header inline; exact: s + e = a + b, p + e = a * b as real numbers) ------------- */
static inline void aim_dd_two_sum(double a, double b, double *s, double *e)
{
    const double sum = a + b;
    const double bb = sum - a;
    *e = (a - (sum - bb)) + (b - bb);
    *s = sum;
}

static inline void aim_dd_two_prod(double a, double b, double *p, double *e)
{
    const double prod = a * b;
    *e = fma(a, b, -prod);
    *p = prod;
}

/* ---- arithmetic -------------------------------------------------------------------------------------------------- */
AIM_INTERNAL aim_dd aim_dd_from_double(double a);          /* {a, 0} */
AIM_INTERNAL double aim_dd_to_double(aim_dd a);            /* hi + lo rounded to nearest, i.e. hi after normalisation */
AIM_INTERNAL aim_dd aim_dd_neg(aim_dd a);
AIM_INTERNAL aim_dd aim_dd_add(aim_dd a, aim_dd b);
AIM_INTERNAL aim_dd aim_dd_sub(aim_dd a, aim_dd b);
AIM_INTERNAL aim_dd aim_dd_mul(aim_dd a, aim_dd b);
AIM_INTERNAL aim_dd aim_dd_div(aim_dd a, aim_dd b);
AIM_INTERNAL aim_dd aim_dd_add_d(aim_dd a, double b);
AIM_INTERNAL aim_dd aim_dd_mul_d(aim_dd a, double b);
AIM_INTERNAL aim_dd aim_dd_sqrt(aim_dd a);                 /* a >= 0; sqrt(0) = {0, 0} */
AIM_INTERNAL int32_t aim_dd_cmp(aim_dd a, aim_dd b);       /* -1, 0, +1 */
AIM_INTERNAL aim_dd aim_dd_exp(aim_dd x);
AIM_INTERNAL aim_dd aim_dd_pi(void);                       /* pi to full DD precision */

/* ---- the Boys function -------------------------------------------------------------------------------------------- */
/* F[0..n_max] = F_n(T) = int_0^1 t^(2n) exp(-T t^2) dt, T >= 0. The positive (non-alternating) series times e^-T with a
 * downward recursion where T is small enough for it to converge in a bounded number of terms, the closed asymptotic form
 * (2n-1)!! / 2^(n+1) sqrt(pi / T^(2n+1)) (error e^-T times a polynomial, below 1e-30 relative) where T is large; the
 * switch is the implementor's, the accuracy contract above is the specification. */
AIM_INTERNAL int32_t aim_dd_boys(int32_t n_max, aim_dd T, aim_dd *F);

/* ---- the Hermite R tensors of one Gaussian product ---------------------------------------------------------------- */
/* The same quantities as aim_4c_pair_primitive_radial_ext (aim_wfx_4c_pair_modes.c, lines 533-571) and
 * aim_hermite_seeded_R (aim_ctx.c), in DD. P is the centre of the Gaussian product, xyz the point, X = P - x
 * (computed in DD from the DD P and the double xyz), p the exponent sum:
 *     T = p |X|^2, F_n = Boys(T)
 *     Coulomb seeds        s_n = (2 pi / p) (-2 p)^n F_n,                            n = 0..l_c
 *     |r|-kernel seeds     s_0 = +(pi / p^2) ((2 T + 1) F_0 + e^-T)   (= 2 pi / p^2 at T = 0, positive),
 *                          s_n = -(pi / p^2) (-2 p)^n (F_{n-1} - F_n),               n = 1..l_k
 *     (the double code is pref_r = -pi / p^2, s_0 = pref_r * (-((2 T + 1) F_0 + e^-T)), s_n = pref_r (-2 p)^n (F_{n-1} - F_n);
 *     the signs are those for which s_{n+1} = 2 p d s_n / d T holds for both families, and the identity
 *     R^k_{t+2,u,v} + R^k_{t,u+2,v} + R^k_{t,u,v+2} = 2 R^c_{t,u,v} must hold between the two tensors)
 *     R^n_{000} = s_n, R^n_{t+1,u,v} = t R^{n+1}_{t-1,u,v} + X R^{n+1}_{t,u,v} (and the same for u, v), result R^0_{tuv}
 * rc receives the Coulomb tensor of order l_c, rk the |r|-kernel tensor of order l_k; both in the tetrahedral layout
 * of aim_tuv_idx(t, u, v) for t + u + v <= order, so (order+1)(order+2)(order+3)/6 entries. l_k < 0 means: no rk (and
 * rk may be NULL). l_c >= 0, l_c <= AIM_MAX_LPAIR + 1, l_k <= AIM_MAX_LPAIR + 2. When X = 0 exactly the result is the
 * limit T -> 0 (no division by zero). */
AIM_INTERNAL int32_t aim_dd_pair_radial(
    aim_dd p, const aim_dd P[3], const double xyz[3], int32_t l_c, int32_t l_k, aim_dd *rc, aim_dd *rk);

/* ---- McMurchie-Davidson 1D Hermite coefficients ------------------------------------------------------------------ */
/* The same recursion, the same layout and the same meaning as aim_md_1d_gen_dyn (aim_ctx.c): E[((i * (lb + 1) + j) * nt + t)]
 * for 0 <= i <= la, 0 <= j <= lb, 0 <= t <= i + j, with nt = la + lb + 2; E[0] = kab; entries outside t <= i + j are
 * exactly zero. `E` holds (la + 1)(lb + 1)(la + lb + 2) aim_dd. PA = P - A, PB = P - B (DD), p = exponent sum, kab the
 * prefactor (the x axis carries exp(-mu AB^2), the others 1). */
AIM_INTERNAL void aim_dd_md_1d_gen(int32_t la, int32_t lb, aim_dd p, aim_dd PA, aim_dd PB, aim_dd kab, aim_dd *E);

/* ---- sliced GEMM: C = op(A) op(B) in DD from exact double GEMMs ---------------------------------------------------- */
/* A matrix is prepared once as an *operand*: its (hi, lo) values are split along the inner dimension into slices of
 * beta bits with a power-of-two scale per row (when it is the left operand) or per column (when it is the right
 * operand) so that the product of two slices through aim_dgemm is exact in double arithmetic (2 beta + 2 +
 * ceil(log2(inner)) <= 53), and C is the DD sum of the slice products from the smallest to the largest. An operand
 * can be re-sliced in place for new values of the same shape (the per-point matrices of the engine), without
 * allocation. A fixed matrix (the spinor coefficients) is prepared once and shared by all workers (read-only after
 * create). Row-major storage as everywhere in aim; lo may be NULL (the matrix is a double matrix).
 *
 *   rows, cols : shape of the matrix as stored; inner : the length of the dimension that will be summed over (the
 *                columns when the matrix is the left operand without transpose, the rows when it is the right operand
 *                without transpose, and the other way round with a transpose); scale_axis : 0 per stored row, 1 per
 *                stored column - the caller chooses so that the scale runs along the non-summed dimension of the
 *                product (left operand: rows of op(A); right operand: columns of op(B)).
 *   max_slices : upper bound on the slices (0 selects the number that covers 106 bits for a DD matrix and 53 bits for
 *                a double matrix at the beta that `inner` allows).
 * aim_dd_operand_update re-slices into the existing storage: same rows, cols, inner, scale_axis, hi/lo may be a
 * different pair of pointers, `lo == NULL` allowed only if the operand was created with lo == NULL or max_slices that
 * covers it. */
typedef struct aim_dd_operand aim_dd_operand;
AIM_INTERNAL int32_t aim_dd_operand_create(
    aim_dd_operand **out, int32_t rows, int32_t cols, int32_t inner, int32_t scale_axis, int32_t max_slices,
    const double *hi, const double *lo);
AIM_INTERNAL int32_t aim_dd_operand_update(aim_dd_operand *op, const double *hi, const double *lo);
AIM_INTERNAL void aim_dd_operand_free(aim_dd_operand *op);
/* bytes held by an operand (its slices, scales and scratch): the engine counts them against its memory bounds */
AIM_INTERNAL size_t aim_dd_operand_bytes(const aim_dd_operand *op);

/* A worker's scratch for aim_dd_gemm (one slice-product matrix, the accumulators); create once, reuse for every call
 * whose m * n <= max_mn. */
typedef struct aim_dd_gemm_ws aim_dd_gemm_ws;
AIM_INTERNAL int32_t aim_dd_gemm_ws_create(aim_dd_gemm_ws **out, int64_t max_mn);
AIM_INTERNAL void aim_dd_gemm_ws_free(aim_dd_gemm_ws *ws);

/* C_hi, C_lo (m x n, row-major) = op(A) op(B), op = transpose when the flag is 1; the operands must have been created
 * with the matching shapes and inner dimension k; slice products that cannot change the DD result (index sum beyond
 * the slice budget) are skipped. Returns AIM_OK, AIM_ERR_ARG (shape mismatch), AIM_ERR_RANGE (non-finite), AIM_ERR_NOMEM. */
AIM_INTERNAL int32_t aim_dd_gemm(
    aim_dd_gemm_ws *ws, int32_t trans_a, int32_t trans_b, int32_t m, int32_t n, int32_t k,
    const aim_dd_operand *A, const aim_dd_operand *B, double *C_hi, double *C_lo);

#endif /* AIM_DD_H */
