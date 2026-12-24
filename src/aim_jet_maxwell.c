/*
 * aim_jet_maxwell.c — AO/Density Jets, Small Linear Algebra, Bond Paths & Punctured-Maxwell Evaluators
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

/* -------------------------------------------------------------------------
 * 4. Analytic Density, Gradient, Hessian, Kinetic (G, K), & <EDF> Jets
 * ------------------------------------------------------------------------- */

static inline double aim_pow_int_exact(double x, int n)
{
    return (n == 0) ? 1.0 : ((n == 1) ? x : ((n == 2) ? (x * x) : pow(x, (double)n)));
}

#define AIM_JET_SHARED_KMAX 15 /* highest Cartesian exponent whose powers are kept in the small local cache */

/* aim_monom_jet1d from the shell's exponential e = exp(-a x x) and powers pw[j] = pow(x, j): the same arithmetic on
 * the same values, so the same results bit for bit. */
static inline void aim_monom_jet1d_shared(int k, double a, double x, double e, const double *pw, int32_t order,
                                            double out[3])
{
    double xk = (k == 0) ? 1.0 : pw[k];
    out[0] = xk * e;
    if (order >= 1) {
        double km1 = (k == 0) ? 0.0 : ((k == 1) ? 1.0 : (double)k * pw[k - 1]);
        out[1] = (km1 - 2.0 * a * x * xk) * e;
    }
    if (order >= 2) {
        double km2 = (k <= 1) ? 0.0 : ((k == 2) ? 2.0 : (double)(k * (k - 1)) * pw[k - 2]);
        out[2] = (km2 - 2.0 * a * (double)(2 * k + 1) * xk + 4.0 * a * a * x * x * xk) * e;
    }
}

/* The jet of one Cartesian factor, sharing the exponential and powers of the shell held in xs, ex, pw and npw. */
static inline void aim_shell_factor_jet(int k, double a, int32_t order, double xs, double ex, double *pw, int *npw,
                                          double out[3])
{
    if (k > AIM_JET_SHARED_KMAX) {
        double xk = aim_pow_int_exact(xs, k);
        out[0] = xk * ex;
        if (order >= 1) {
            double km1 = (double)k * aim_pow_int_exact(xs, k - 1);
            out[1] = (km1 - 2.0 * a * xs * xk) * ex;
        }
        if (order >= 2) {
            double km2 = (double)(k * (k - 1)) * aim_pow_int_exact(xs, k - 2);
            out[2] = (km2 - 2.0 * a * (double)(2 * k + 1) * xk +
                      4.0 * a * a * xs * xs * xk) * ex;
        }
        return;
    }
    while (*npw < k) {
        ++*npw;
        pw[*npw] = aim_pow_int_exact(xs, *npw);
    }
    aim_monom_jet1d_shared(k, a, xs, ex, pw, order, out);
}

static void aim_gaussian_jetn(double a, double x, int order, double *g);

static int aim_gaussian_cache_fill(const aim_wfn *wfn, const double *xyz, int order, double *cache)
{
    if (!wfn || !xyz || !wfn->jet_group_rep || !wfn->jet_term_group || wfn->jet_group_count <= 0 ||
        !cache || order < 0 || order > AIM_AO_JET_MAX_ORDER) return 0;
    size_t ng = (size_t)wfn->jet_group_count, stride = (size_t)order + 1u;
    if (ng > SIZE_MAX / 3u / stride) return 0;
    size_t count = ng * 3u * stride;
    if (count > SIZE_MAX / sizeof(double)) return 0;
    for (int32_t group = 0; group < wfn->jet_group_count; ++group) {
        int32_t it = wfn->jet_group_rep[group];
        const aim_prim_term *term = &wfn->terms[it];
        for (int axis = 0; axis < 3; ++axis) {
            double x = xyz[axis] - term->center[axis];
            double *g = cache + ((size_t)group * 3u + (size_t)axis) * stride;
            aim_gaussian_jetn(term->alpha, x, order, g);
        }
    }
    return 1;
}

static inline void aim_eval_ao_jet_order(
    const aim_wfn *wfn, const double *xyz, int32_t deriv_order, double *ao_out,
    const double *gaussian_cache, int cache_order)
{
    int32_t nao = wfn->nao;
    int n_comp = (deriv_order == 0) ? 1 : ((deriv_order == 1) ? 4 : 10);
    memset(ao_out, 0, (size_t)n_comp * (size_t)nao * sizeof(double));

    double jx[3] = {0.0}, jy[3] = {0.0}, jz[3] = {0.0};
    /* With a group cache, reuse each Gaussian jet while preserving canonical
     * term order inside every AO. If allocation failed, the direct path below
     * remains the allocation-free reference. */
    double key[4] = {0.0}, xs[3] = {0.0}, ex[3] = {0.0}, pw[3][AIM_JET_SHARED_KMAX + 1];
    int npw[3] = {0, 0, 0}, have_key = 0;
    int32_t last_group = -1;
    size_t stride = (size_t)cache_order + 1u;
    for (int32_t mu = 0; mu < nao; ++mu) {
        double acc[10] = {0.0};
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const aim_prim_term *trm = &wfn->terms[it];
            if (gaussian_cache) {
                int32_t group = wfn->jet_term_group[it];
                for (int q = 0; q < 3; ++q) xs[q] = xyz[q] - trm->center[q];
                const double *g = gaussian_cache + (size_t)group * 3u * stride;
                ex[0] = g[0]; ex[1] = g[stride]; ex[2] = g[2u * stride];
                if (group != last_group) {
                    npw[0] = npw[1] = npw[2] = 0;
                    last_group = group;
                }
            } else if (!have_key || memcmp(key, trm->center, sizeof(trm->center)) != 0 ||
                       memcmp(&key[3], &trm->alpha, sizeof(trm->alpha)) != 0) {
                memcpy(key, trm->center, sizeof(trm->center));
                memcpy(&key[3], &trm->alpha, sizeof(trm->alpha));
                for (int q = 0; q < 3; ++q) {
                    xs[q] = xyz[q] - trm->center[q];
                    ex[q] = exp(-trm->alpha * xs[q] * xs[q]);
                    npw[q] = 0;
                }
                have_key = 1;
            }
            /* An exponential that underflowed makes every product below +-0, which leaves each sum as it was: the
             * sums start at +0, and only -0 + -0 gives -0. */
            if (ex[0] == 0.0 || ex[1] == 0.0 || ex[2] == 0.0) continue;
            aim_shell_factor_jet(trm->exp_xyz[0], trm->alpha, deriv_order, xs[0], ex[0], pw[0], &npw[0], jx);
            aim_shell_factor_jet(trm->exp_xyz[1], trm->alpha, deriv_order, xs[1], ex[1], pw[1], &npw[1], jy);
            aim_shell_factor_jet(trm->exp_xyz[2], trm->alpha, deriv_order, xs[2], ex[2], pw[2], &npw[2], jz);
            double wt = trm->weight;
            acc[0] += wt * jx[0] * jy[0] * jz[0];
            if (deriv_order >= 1) {
                acc[1] += wt * jx[1] * jy[0] * jz[0];
                acc[2] += wt * jx[0] * jy[1] * jz[0];
                acc[3] += wt * jx[0] * jy[0] * jz[1];
            }
            if (deriv_order >= 2) {
                acc[4] += wt * jx[2] * jy[0] * jz[0];
                acc[5] += wt * jx[1] * jy[1] * jz[0];
                acc[6] += wt * jx[1] * jy[0] * jz[1];
                acc[7] += wt * jx[0] * jy[2] * jz[0];
                acc[8] += wt * jx[0] * jy[1] * jz[1];
                acc[9] += wt * jx[0] * jy[0] * jz[2];
            }
        }
        for (int c = 0; c < n_comp; ++c) {
            ao_out[c * nao + mu] = acc[c];
        }
    }
}

/* g_m = d^m/dx^m exp(-a x^2), shared by every Cartesian component with the same center and exponent. */
static void aim_gaussian_jetn(double a, double x, int order, double *g)
{
    g[0] = exp(-a * x * x);
    if (g[0] == 0.0) {
        for (int m = 1; m <= order; ++m) g[m] = 0.0;
        return;
    }
    if (order == 0) return;
    g[1] = -2.0 * a * x * g[0];
    for (int m = 1; m < order; ++m) g[m + 1] = -2.0 * a * (x * g[m] + (double)m * g[m - 1]);
}

/* d^n/dx^n [x^k exp(-a x^2)] from the already-computed Gaussian jet. */
static void aim_monom_jetn_from_gaussian(int k, double x, int order, const double *g, double *out)
{
    for (int n = 0; n <= order; ++n) {
        double s = 0.0, binom = 1.0, falling = 1.0; /* C(n, j) and k (k - 1) .. (k - j + 1) */
        for (int j = 0; j <= n && j <= k; ++j) {
            double xp = 1.0;
            for (int i = 0; i < k - j; ++i) xp *= x;
            s += binom * falling * xp * g[n - j];
            binom = binom * (double)(n - j) / (double)(j + 1);
            falling *= (double)(k - j);
        }
        out[n] = s;
    }
}

static void aim_monom_jetn(int k, double a, double x, int order, double *out)
{
    double g[AIM_AO_JET_MAX_ORDER + 1];
    aim_gaussian_jetn(a, x, order, g);
    aim_monom_jetn_from_gaussian(k, x, order, g, out);
}

/* the components of orders 3 to order, in the order of AIM_AO_JET_INDEX */
static int32_t aim_ao_jet_higher(const aim_wfn *wfn, const double *xyz, int order, double *ao_out,
                                 const double *gaussian_cache, int cache_order)
{
    int32_t nao = wfn->nao;
    int n_comp = AIM_AO_JET_NCOMP(order);
    double fx[AIM_AO_JET_MAX_ORDER + 1], fy[AIM_AO_JET_MAX_ORDER + 1], fz[AIM_AO_JET_MAX_ORDER + 1];
    double acc_stack[AIM_AO_JET_NCOMP(AIM_AO_JET_STACK_ORDER)];
    double *acc = (n_comp <= AIM_AO_JET_NCOMP(AIM_AO_JET_STACK_ORDER))
        ? acc_stack
        : (double *)malloc((size_t)n_comp * sizeof(double));
    if (!acc) return AIM_ERR_NOMEM;
    size_t stride = (size_t)cache_order + 1u;
    for (int32_t mu = 0; mu < nao; ++mu) {
        memset(acc, 0, (size_t)n_comp * sizeof(double));
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const aim_prim_term *trm = &wfn->terms[it];
            if (gaussian_cache) {
                int32_t group = wfn->jet_term_group[it];
                const double *g = gaussian_cache + (size_t)group * 3u * stride;
                double xs = xyz[0] - trm->center[0];
                aim_monom_jetn_from_gaussian(trm->exp_xyz[0], xs, order, g, fx);
                xs = xyz[1] - trm->center[1];
                aim_monom_jetn_from_gaussian(trm->exp_xyz[1], xs, order, g + stride, fy);
                xs = xyz[2] - trm->center[2];
                aim_monom_jetn_from_gaussian(trm->exp_xyz[2], xs, order, g + 2u * stride, fz);
            } else {
                aim_monom_jetn(trm->exp_xyz[0], trm->alpha, xyz[0] - trm->center[0], order, fx);
                aim_monom_jetn(trm->exp_xyz[1], trm->alpha, xyz[1] - trm->center[1], order, fy);
                aim_monom_jetn(trm->exp_xyz[2], trm->alpha, xyz[2] - trm->center[2], order, fz);
            }
            double wt = trm->weight;
            int c = AIM_AO_JET_NCOMP(2);
            for (int n = 3; n <= order; ++n)
                for (int lx = n; lx >= 0; --lx)
                    for (int ly = n - lx; ly >= 0; --ly) acc[c++] += wt * fx[lx] * fy[ly] * fz[n - lx - ly];
        }
        for (int c = AIM_AO_JET_NCOMP(2); c < n_comp; ++c) ao_out[(size_t)c * (size_t)nao + (size_t)mu] = acc[c];
    }
    if (acc != acc_stack) free(acc);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_eval_ao_jet_raw(const aim_wfn *wfn, const double *xyz, int32_t deriv_order, double *ao_out)
{
    if (!wfn || !xyz || !ao_out || deriv_order < 0 || deriv_order > AIM_AO_JET_MAX_ORDER) {
        return AIM_ERR_ARG;
    }
    /* Dispatch once so the compiler can specialize the inner loops by order. Above order 2 the components of orders 0
     * to 2 are those of order 2, and aim_ao_jet_higher adds the others. */
    double cache_stack[3u * (AIM_AO_JET_STACK_ORDER + 1u) * 64u];
    double *gaussian_cache = NULL;
    int cache_owned = 0;
    if (wfn->jet_group_rep && wfn->jet_term_group && wfn->jet_group_count > 0) {
        size_t ng = (size_t)wfn->jet_group_count, stride = (size_t)deriv_order + 1u;
        if (ng <= SIZE_MAX / 3u / stride) {
            size_t cache_count = ng * 3u * stride;
            if (cache_count <= sizeof(cache_stack) / sizeof(cache_stack[0])) {
                gaussian_cache = cache_stack;
            } else if (cache_count <= SIZE_MAX / sizeof(double)) {
                gaussian_cache = (double *)malloc(cache_count * sizeof(*gaussian_cache));
                cache_owned = gaussian_cache != NULL;
            }
            if (gaussian_cache && !aim_gaussian_cache_fill(wfn, xyz, deriv_order, gaussian_cache)) {
                if (cache_owned) free(gaussian_cache);
                gaussian_cache = NULL;
                cache_owned = 0;
            }
        }
    }
    switch (deriv_order) {
    case 0: aim_eval_ao_jet_order(wfn, xyz, 0, ao_out, gaussian_cache, deriv_order); break;
    case 1: aim_eval_ao_jet_order(wfn, xyz, 1, ao_out, gaussian_cache, deriv_order); break;
    default: aim_eval_ao_jet_order(wfn, xyz, 2, ao_out, gaussian_cache, deriv_order); break;
    }
    int32_t rc = AIM_OK;
    if (deriv_order > 2) rc = aim_ao_jet_higher(wfn, xyz, deriv_order, ao_out, gaussian_cache, deriv_order);
    if (cache_owned) free(gaussian_cache);
    return rc;
}

/* The basis functions of a state whose orbitals carry London phases are complex; the real Gaussian factors alone are
 * not them, so no state of that kind is answered here (aim_eval_density_jet and aim_eval_density_batch apply the phases). */
int32_t aim_eval_ao_jet(const aim_wfn *wfn, const double *xyz, int32_t deriv_order, double *ao_out)
{
    if (!wfn || !xyz || !ao_out || deriv_order < 0 || deriv_order > AIM_AO_JET_MAX_ORDER) {
        return AIM_ERR_ARG;
    }
    if (aim_wfn_london_active(wfn)) {
        aim_error_detail_set("London (GIAO) orbitals in a magnetic field: the basis functions are complex (aim_eval_density_batch "
                             "and aim_eval_density_jet apply the phases)");
        return AIM_ERR_UNSUPPORTED;
    }
    return aim_eval_ao_jet_raw(wfn, xyz, deriv_order, ao_out);
}

AIM_INTERNAL void aim_density_contract_mo_batch(int32_t n_mo, int32_t n_ao, int32_t n_comp,
                                                const double *coeff, const double *ao,
                                                double *mo_jet)
{
    /* This contraction is repeated at every density-grid point. For a small
     * point-local workload, direct row dot products avoid a provider call per
     * point; threaded OpenBLAS builds may serialize those calls in their
     * shared workspace allocator even with one BLAS thread. Keep larger
     * contractions on the tuned GEMM provider. */
    const uint64_t work = (uint64_t)n_mo * (uint64_t)n_ao * (uint64_t)n_comp;
    if (work <= 4096u) {
        if (n_comp == 4) {
            const double * restrict a0 = ao;
            const double * restrict a1 = ao + (size_t)n_ao;
            const double * restrict a2 = ao + 2u * (size_t)n_ao;
            const double * restrict a3 = ao + 3u * (size_t)n_ao;
            int32_t i = 0;
            for (; i + 1 < n_mo; i += 2) {
                const double * restrict c0 = coeff + (size_t)i * (size_t)n_ao;
                const double * restrict c1 = c0 + (size_t)n_ao;
                double s00 = 0.0, s01 = 0.0, s02 = 0.0, s03 = 0.0;
                double s10 = 0.0, s11 = 0.0, s12 = 0.0, s13 = 0.0;
                for (int32_t mu = 0; mu < n_ao; ++mu) {
                    const double v0 = c0[mu], v1 = c1[mu];
                    const double x0 = a0[mu], x1 = a1[mu], x2 = a2[mu], x3 = a3[mu];
                    s00 += v0 * x0; s01 += v0 * x1; s02 += v0 * x2; s03 += v0 * x3;
                    s10 += v1 * x0; s11 += v1 * x1; s12 += v1 * x2; s13 += v1 * x3;
                }
                double *d = mo_jet + (size_t)i * 4u;
                d[0] = s00; d[1] = s01; d[2] = s02; d[3] = s03;
                d[4] = s10; d[5] = s11; d[6] = s12; d[7] = s13;
            }
            for (; i < n_mo; ++i) {
                const double * restrict c0 = coeff + (size_t)i * (size_t)n_ao;
                double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
                for (int32_t mu = 0; mu < n_ao; ++mu) {
                    const double v0 = c0[mu];
                    s0 += v0 * a0[mu]; s1 += v0 * a1[mu]; s2 += v0 * a2[mu]; s3 += v0 * a3[mu];
                }
                double *d = mo_jet + (size_t)i * 4u;
                d[0] = s0; d[1] = s1; d[2] = s2; d[3] = s3;
            }
            return;
        }
        if (n_comp == 3) {
            const double * restrict a0 = ao;
            const double * restrict a1 = ao + (size_t)n_ao;
            const double * restrict a2 = ao + 2u * (size_t)n_ao;
            int32_t i = 0;
            for (; i + 1 < n_mo; i += 2) {
                const double * restrict c0 = coeff + (size_t)i * (size_t)n_ao;
                const double * restrict c1 = c0 + (size_t)n_ao;
                double s00 = 0.0, s01 = 0.0, s02 = 0.0;
                double s10 = 0.0, s11 = 0.0, s12 = 0.0;
                for (int32_t mu = 0; mu < n_ao; ++mu) {
                    const double v0 = c0[mu], v1 = c1[mu];
                    const double x0 = a0[mu], x1 = a1[mu], x2 = a2[mu];
                    s00 += v0 * x0; s01 += v0 * x1; s02 += v0 * x2;
                    s10 += v1 * x0; s11 += v1 * x1; s12 += v1 * x2;
                }
                double *d = mo_jet + (size_t)i * 3u;
                d[0] = s00; d[1] = s01; d[2] = s02;
                d[3] = s10; d[4] = s11; d[5] = s12;
            }
            for (; i < n_mo; ++i) {
                const double * restrict c0 = coeff + (size_t)i * (size_t)n_ao;
                double s0 = 0.0, s1 = 0.0, s2 = 0.0;
                for (int32_t mu = 0; mu < n_ao; ++mu) {
                    const double v0 = c0[mu];
                    s0 += v0 * a0[mu]; s1 += v0 * a1[mu]; s2 += v0 * a2[mu];
                }
                double *d = mo_jet + (size_t)i * 3u;
                d[0] = s0; d[1] = s1; d[2] = s2;
            }
            return;
        }
        if (n_comp == 1) {
            const double * restrict a0 = ao;
            int32_t i = 0;
            for (; i + 3 < n_mo; i += 4) {
                const double * restrict c0 = coeff + (size_t)i * (size_t)n_ao;
                const double * restrict c1 = c0 + (size_t)n_ao;
                const double * restrict c2 = c1 + (size_t)n_ao;
                const double * restrict c3 = c2 + (size_t)n_ao;
                double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
                for (int32_t mu = 0; mu < n_ao; ++mu) {
                    const double x0 = a0[mu];
                    s0 += c0[mu] * x0; s1 += c1[mu] * x0; s2 += c2[mu] * x0; s3 += c3[mu] * x0;
                }
                mo_jet[i] = s0; mo_jet[i + 1] = s1; mo_jet[i + 2] = s2; mo_jet[i + 3] = s3;
            }
            for (; i < n_mo; ++i) {
                const double * restrict c0 = coeff + (size_t)i * (size_t)n_ao;
                double sum = 0.0;
                for (int32_t mu = 0; mu < n_ao; ++mu) sum += c0[mu] * a0[mu];
                mo_jet[i] = sum;
            }
            return;
        }
        for (int32_t i = 0; i < n_mo; ++i) {
            const double *ci = coeff + (size_t)i * (size_t)n_ao;
            for (int32_t c = 0; c < n_comp; ++c) {
                const double *chi = ao + (size_t)c * (size_t)n_ao;
                double sum = 0.0;
                for (int32_t mu = 0; mu < n_ao; ++mu) sum += ci[mu] * chi[mu];
                mo_jet[(size_t)i * (size_t)n_comp + (size_t)c] = sum;
            }
        }
        return;
    }
    if (aim_dgemm(0, 1, n_mo, n_comp, n_ao, 1.0, coeff, ao, 0.0, mo_jet) == AIM_OK) return;
    /* The dimensions and buffers are validated by the caller. Keep a C17 recovery
     * path for a facade error so this internal void evaluator remains total. */
    for (int32_t i = 0; i < n_mo; ++i) {
        const double *ci = coeff + (size_t)i * (size_t)n_ao;
        for (int32_t c = 0; c < n_comp; ++c) {
            const double *chi = ao + (size_t)c * (size_t)n_ao;
            double sum = 0.0;
            for (int32_t mu = 0; mu < n_ao; ++mu) sum += ci[mu] * chi[mu];
            mo_jet[(size_t)i * (size_t)n_comp + (size_t)c] = sum;
        }
    }
}

/* The molecular-orbital part of aim_eval_density_point_buf for London orbitals. The orbitals psi_i = sum_mu C_mu,i chi_mu
 * are complex, with chi_mu = g_mu exp(i k_mu . r) (aim_london_apply_jets); rho = sum n |psi|^2 and its derivatives
 * follow, and the kinetic energy densities are those of the mechanical momentum pi = -i grad + A of the electron,
 * A(r) = (1/2) B x (r - O):
 *   G = (1/2) sum n |pi psi|^2 = (1/2) sum n |(grad + i A) psi|^2,
 *   K = -(1/2) sum n Re[psi* (grad + i A)^2 psi],  (grad + i A)^2 psi = lap psi + 2 i A . grad psi - |A|^2 psi (div A = 0),
 * so that K - G = -lap rho / 4 holds as it does without a field, and both are independent of O (a change of O multiplies
 * every basis function by one phase and A by its gradient). The outputs rho, g[3], h[6] (xx, xy, xz, yy, yz, zz), gk and
 * kk are accumulated from zero; a failure to allocate gives NaN in every one of them. */
static void aim_eval_density_point_london(
    const aim_wfn *wfn, const double *xyz, int32_t ao_order, int32_t n_no_act, int need_hess, int need_gkin,
    int need_kkin, double *ao_scratch, double *rho_out, double g_out[3], double h_out[6], double *gk_out, double *kk_out)
{
    const int32_t nao = wfn->nao;
    const size_t un = (size_t)nao;
    const size_t nc = (ao_order == 0) ? 1u : ((ao_order == 1) ? 4u : 10u);
    double cstack[2u * 10u * 128u];
    double *cbuf = cstack;
    if (un > 128u) cbuf = (double *)malloc(2u * nc * un * sizeof(double));
    int ok = cbuf != NULL;
    double *ao_re = cbuf, *ao_im = cbuf ? cbuf + nc * un : NULL;
    if (ok) ok = aim_eval_ao_jet_raw(wfn, xyz, ao_order, ao_scratch) == AIM_OK;
    if (ok) ok = aim_london_apply_jets(wfn, xyz, ao_order, ao_scratch, ao_re, ao_im) == AIM_OK;
    if (!ok) {
        *rho_out = NAN;
        for (int q = 0; q < 3; ++q) g_out[q] = NAN;
        for (int q = 0; q < 6; ++q) h_out[q] = NAN;
        *gk_out = NAN;
        *kk_out = NAN;
        if (cbuf && cbuf != cstack) free(cbuf);
        return;
    }
    double a[3];
    aim_london_vector_potential(wfn, xyz, a);
    const double a2 = a[0] * a[0] + a[1] * a[1] + a[2] * a[2];
    enum { AIM_LONDON_MO_BATCH = 32 };
    double vr[AIM_LONDON_MO_BATCH], vi[AIM_LONDON_MO_BATCH];
    double gr[3 * AIM_LONDON_MO_BATCH], gi[3 * AIM_LONDON_MO_BATCH];
    double hr[6 * AIM_LONDON_MO_BATCH], hi[6 * AIM_LONDON_MO_BATCH];
    double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, h[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}, gk = 0.0, kk = 0.0;
    for (int32_t first = 0; first < n_no_act; first += AIM_LONDON_MO_BATCH) {
        int32_t count = n_no_act - first;
        if (count > AIM_LONDON_MO_BATCH) count = AIM_LONDON_MO_BATCH;
        const double *cr = wfn->no_C + (size_t)first * un;
        const double *ci = wfn->mo_C_im ? wfn->mo_C_im + (size_t)first * un : NULL;
        aim_london_contract_mo_batch(count, nao, 1, cr, ci, ao_re, ao_im, vr, vi);
        if (ao_order >= 1) aim_london_contract_mo_batch(count, nao, 3, cr, ci, ao_re + un, ao_im + un, gr, gi);
        if (ao_order >= 2) aim_london_contract_mo_batch(count, nao, 6, cr, ci, ao_re + 4u * un, ao_im + 4u * un, hr, hi);
        for (int32_t i = 0; i < count; ++i) {
            const double occ = wfn->no_occ[first + i];
            if (occ == 0.0) continue;
            const double pr = vr[i], pi = vi[i];
            rho += occ * (pr * pr + pi * pi);
            if (ao_order < 1) continue;
            const double *gri = gr + 3 * i, *gii = gi + 3 * i;
            for (int q = 0; q < 3; ++q) g[q] += 2.0 * occ * (pr * gri[q] + pi * gii[q]);
            if (need_gkin) {
                for (int q = 0; q < 3; ++q) {
                    const double dr = gri[q] - a[q] * pi, di = gii[q] + a[q] * pr;
                    gk += 0.5 * occ * (dr * dr + di * di);
                }
            }
            if (ao_order < 2) continue;
            const double *hri = hr + 6 * i, *hii = hi + 6 * i;
            if (need_hess) {
                static const int ia[6] = {0, 0, 0, 1, 1, 2};
                static const int ib[6] = {0, 1, 2, 1, 2, 2};
                for (int m = 0; m < 6; ++m) {
                    const int p0 = ia[m], p1 = ib[m];
                    h[m] += 2.0 * occ * (gri[p0] * gri[p1] + gii[p0] * gii[p1] + pr * hri[m] + pi * hii[m]);
                }
            }
            if (need_kkin) {
                const double lap_r = hri[0] + hri[3] + hri[5], lap_i = hii[0] + hii[3] + hii[5];
                const double ag_r = a[0] * gri[0] + a[1] * gri[1] + a[2] * gri[2];
                const double ag_i = a[0] * gii[0] + a[1] * gii[1] + a[2] * gii[2];
                kk += -0.5 * occ * (pr * (lap_r - 2.0 * ag_i - a2 * pr) + pi * (lap_i + 2.0 * ag_r - a2 * pi));
            }
        }
    }
    if (cbuf != cstack) free(cbuf);
    *rho_out = rho;
    for (int q = 0; q < 3; ++q) g_out[q] = g[q];
    for (int q = 0; q < 6; ++q) h_out[q] = h[q];
    *gk_out = gk;
    *kk_out = kk;
}

AIM_INTERNAL void aim_eval_density_point_buf(
    const aim_wfn *wfn,
    const double *xyz,
    int32_t req_order,
    double *ao_scratch,
    double *rho_p,
    double *grad_p,
    double *hess_p,
    double *lap_p,
    double *G_p,
    double *K_p)
{
    int32_t nao = wfn->nao;
    int32_t n_no = wfn->n_no;
    int32_t order = req_order < 0 ? 0 : (req_order > 2 ? 2 : req_order);
    int need_hess = order >= 2 && hess_p;
    int need_lap = order >= 2 && lap_p;
    int need_gkin = order >= 1 && (G_p || lap_p);
    int need_kkin = order >= 2 && (K_p || lap_p);
    int need_grad = order >= 1 && (grad_p || need_hess || need_gkin || need_lap);
    int need_second = order >= 2 && (need_hess || need_lap || need_kkin);
    int32_t ao_order = need_second ? 2 : (need_grad ? 1 : 0);
    int32_t n_no_act = 0;
    if (wfn->no_occ) {
        for (int32_t i = n_no; i > 0; --i) {
            if (wfn->no_occ[i - 1] != 0.0) {
                n_no_act = i;
                break;
            }
        }
    }

    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    double hxx = 0.0, hxy = 0.0, hxz = 0.0, hyy = 0.0, hyz = 0.0, hzz = 0.0;
    double g_kin = 0.0, k_kin = 0.0;
    const int london = n_no_act > 0 && aim_wfn_london_active(wfn);
    if (london) {
        double lg[3], lh[6];
        aim_eval_density_point_london(wfn, xyz, ao_order, n_no_act, need_hess, need_gkin, need_kkin, ao_scratch,
                                      &rho, lg, lh, &g_kin, &k_kin);
        gx = lg[0]; gy = lg[1]; gz = lg[2];
        hxx = lh[0]; hxy = lh[1]; hxz = lh[2]; hyy = lh[3]; hyz = lh[4]; hzz = lh[5];
    } else if (n_no_act > 0) {
        (void)aim_eval_ao_jet_raw(wfn, xyz, ao_order, ao_scratch);
        double *ao_lap = ao_scratch + 4u * (size_t)nao;
        if (need_second && !need_hess) {
            const double *ao_yy = ao_scratch + 7u * (size_t)nao;
            const double *ao_zz = ao_scratch + 9u * (size_t)nao;
            for (int32_t mu = 0; mu < nao; ++mu) {
                ao_lap[mu] += ao_yy[mu] + ao_zz[mu];
            }
        }
        enum { AIM_MO_BATCH = 32 };
        double mo_value[AIM_MO_BATCH], mo_value_im[AIM_MO_BATCH];
        double mo_grad[3 * AIM_MO_BATCH], mo_grad_im[3 * AIM_MO_BATCH];
        double mo_hess[6 * AIM_MO_BATCH];
        double mo_lap[AIM_MO_BATCH];
        for (int32_t first = 0; first < n_no_act; first += AIM_MO_BATCH) {
            int32_t count = n_no_act - first;
            if (count > AIM_MO_BATCH) count = AIM_MO_BATCH;
            const double *coeff = wfn->no_C + (size_t)first * (size_t)nao;
            /* Keep the shared value and gradient contractions at fixed matrix shapes across requested derivative orders.
             * Provider GEMM kernels may round differently when the number of contracted components changes. */
            aim_density_contract_mo_batch(count, nao, 1, coeff, ao_scratch, mo_value);
            const double *coeff_im = NULL;
            if (wfn->mo_C_im) {
                coeff_im = wfn->mo_C_im + (size_t)first * (size_t)nao;
                aim_density_contract_mo_batch(count, nao, 1, coeff_im, ao_scratch, mo_value_im);
            }
            if (need_grad) {
                const double *ao_grad = ao_scratch + nao;
                aim_density_contract_mo_batch(count, nao, 3, coeff, ao_grad, mo_grad);
                if (coeff_im) aim_density_contract_mo_batch(count, nao, 3, coeff_im, ao_grad, mo_grad_im);
            }
            if (need_hess) {
                aim_density_contract_mo_batch(count, nao, 6, coeff, ao_scratch + 4u * (size_t)nao, mo_hess);
            } else if (need_second) {
                aim_density_contract_mo_batch(count, nao, 1, coeff, ao_lap, mo_lap);
            }
            for (int32_t i = 0; i < count; ++i) {
                double occ = wfn->no_occ[first + i];
                if (occ == 0.0) continue;
                double p0 = mo_value[i], px = 0.0, py = 0.0, pz = 0.0;
                if (need_grad) {
                    px = mo_grad[3 * i]; py = mo_grad[3 * i + 1]; pz = mo_grad[3 * i + 2];
                    if (grad_p) {
                        gx += 2.0 * occ * p0 * px;
                        gy += 2.0 * occ * p0 * py;
                        gz += 2.0 * occ * p0 * pz;
                    }
                }
                if (rho_p) rho += occ * p0 * p0;
                if (need_gkin) g_kin += 0.5 * occ * (px * px + py * py + pz * pz);
                if (need_hess) {
                    double pxx = mo_hess[6 * i], pxy = mo_hess[6 * i + 1], pxz = mo_hess[6 * i + 2];
                    double pyy = mo_hess[6 * i + 3], pyz = mo_hess[6 * i + 4], pzz = mo_hess[6 * i + 5];
                    if (need_kkin) k_kin += -0.5 * occ * p0 * (pxx + pyy + pzz);
                    hxx += 2.0 * occ * (px * px + p0 * pxx);
                    hxy += 2.0 * occ * (px * py + p0 * pxy);
                    hxz += 2.0 * occ * (px * pz + p0 * pxz);
                    hyy += 2.0 * occ * (py * py + p0 * pyy);
                    hyz += 2.0 * occ * (py * pz + p0 * pyz);
                    hzz += 2.0 * occ * (pz * pz + p0 * pzz);
                } else if (need_second && need_kkin) {
                    k_kin += -0.5 * occ * p0 * mo_lap[i];
                }
            }
            if (coeff_im) {
                if (need_hess) {
                    aim_density_contract_mo_batch(count, nao, 6, coeff_im, ao_scratch + 4u * (size_t)nao, mo_hess);
                } else if (need_second) {
                    aim_density_contract_mo_batch(count, nao, 1, coeff_im, ao_lap, mo_lap);
                }
                for (int32_t i = 0; i < count; ++i) {
                    double occ = wfn->no_occ[first + i];
                    if (occ == 0.0) continue;
                    double p0 = mo_value_im[i], px = 0.0, py = 0.0, pz = 0.0;
                    if (need_grad) { px = mo_grad_im[3 * i]; py = mo_grad_im[3 * i + 1]; pz = mo_grad_im[3 * i + 2]; }
                    if (rho_p) rho += occ * p0 * p0;
                    if (grad_p) {
                        gx += 2.0 * occ * p0 * px;
                        gy += 2.0 * occ * p0 * py;
                        gz += 2.0 * occ * p0 * pz;
                    }
                    if (need_gkin) g_kin += 0.5 * occ * (px * px + py * py + pz * pz);
                    if (need_hess) {
                        double pxx = mo_hess[6 * i], pxy = mo_hess[6 * i + 1], pxz = mo_hess[6 * i + 2];
                        double pyy = mo_hess[6 * i + 3], pyz = mo_hess[6 * i + 4], pzz = mo_hess[6 * i + 5];
                        if (need_kkin) k_kin += -0.5 * occ * p0 * (pxx + pyy + pzz);
                        hxx += 2.0 * occ * (px * px + p0 * pxx);
                        hxy += 2.0 * occ * (px * py + p0 * pxy);
                        hxz += 2.0 * occ * (px * pz + p0 * pxz);
                        hyy += 2.0 * occ * (py * py + p0 * pyy);
                        hyz += 2.0 * occ * (py * pz + p0 * pyz);
                        hzz += 2.0 * occ * (pz * pz + p0 * pzz);
                    } else if (need_second && need_kkin) {
                        k_kin += -0.5 * occ * p0 * mo_lap[i];
                    }
                }
            }
        }
    }

    /* Add <EDF> inner-shell core electron density terms when present (ECP core restoration) */
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        double jx[3] = {0.0}, jy[3] = {0.0}, jz[3] = {0.0};
        double pwx[AIM_JET_SHARED_KMAX + 1] = {1.0};
        double pwy[AIM_JET_SHARED_KMAX + 1] = {1.0};
        double pwz[AIM_JET_SHARED_KMAX + 1] = {1.0};
        int npwx = 0, npwy = 0, npwz = 0;
        double prev_cx = NAN, prev_cy = NAN, prev_cz = NAN, prev_a = -1.0;
        double dx = 0.0, dy = 0.0, dz = 0.0, ex = 0.0, ey = 0.0, ez = 0.0;
        int skip_shell = 0;
        for (int32_t k = 0; k < wfn->n_edf; ++k) {
            const aim_edf_term *et = &wfn->edf_terms[k];
            if (et->alpha != prev_a || et->center[0] != prev_cx ||
                et->center[1] != prev_cy || et->center[2] != prev_cz) {
                prev_a = et->alpha;
                prev_cx = et->center[0];
                prev_cy = et->center[1];
                prev_cz = et->center[2];
                dx = xyz[0] - prev_cx;
                dy = xyz[1] - prev_cy;
                dz = xyz[2] - prev_cz;
                if (prev_a * (dx * dx + dy * dy + dz * dz) > 60.0) {
                    skip_shell = 1;
                    continue;
                }
                ex = exp(-prev_a * dx * dx);
                ey = exp(-prev_a * dy * dy);
                ez = exp(-prev_a * dz * dz);
                skip_shell = (ex == 0.0 || ey == 0.0 || ez == 0.0);
                npwx = npwy = npwz = 0;
                if (skip_shell) continue;
            } else if (skip_shell) {
                continue;
            }
            aim_shell_factor_jet(et->exp_xyz[0], prev_a, ao_order, dx, ex, pwx, &npwx, jx);
            aim_shell_factor_jet(et->exp_xyz[1], prev_a, ao_order, dy, ey, pwy, &npwy, jy);
            aim_shell_factor_jet(et->exp_xyz[2], prev_a, ao_order, dz, ez, pwz, &npwz, jz);
            double cf = et->coeff;
            if (rho_p) rho += cf * jx[0] * jy[0] * jz[0];
            if (grad_p) {
                gx += cf * jx[1] * jy[0] * jz[0];
                gy += cf * jx[0] * jy[1] * jz[0];
                gz += cf * jx[0] * jy[0] * jz[1];
            }
            if (ao_order >= 2) {
                double exx = cf * jx[2] * jy[0] * jz[0];
                double eyy = cf * jx[0] * jy[2] * jz[0];
                double ezz = cf * jx[0] * jy[0] * jz[2];
                if (need_hess) {
                    hxx += exx;
                    hxy += cf * jx[1] * jy[1] * jz[0];
                    hxz += cf * jx[1] * jy[0] * jz[1];
                    hyy += eyy;
                    hyz += cf * jx[0] * jy[1] * jz[1];
                    hzz += ezz;
                }
                /* Maintain Bader identity -(1/4) lap(rho_EDF) = K_EDF - G_EDF. */
                if (need_kkin) k_kin += -0.25 * (exx + eyy + ezz);
            }
        }
    }

    if (rho_p) *rho_p = rho;
    if (grad_p) { grad_p[0] = gx; grad_p[1] = gy; grad_p[2] = gz; }
    if (hess_p) {
        hess_p[0] = hxx; hess_p[1] = hxy; hess_p[2] = hxz;
        hess_p[3] = hxy; hess_p[4] = hyy; hess_p[5] = hyz;
        hess_p[6] = hxz; hess_p[7] = hyz; hess_p[8] = hzz;
    }
    if (lap_p) *lap_p = 4.0 * (g_kin - k_kin);
    if (G_p)   *G_p   = g_kin;
    if (K_p)   *K_p   = k_kin;
}

/* The scratch of one call of a worker of a batch evaluator: n doubles from alloc (malloc where it is NULL), or NULL where
 * they cannot be had. A worker that gets none writes nothing for its items and marks each in failed[], a byte of its own
 * for every item, so that no two workers write one. The evaluator then returns AIM_ERR_NOMEM. */
static double *aim_batch_scratch(void *(*alloc)(size_t), size_t n)
{
    if (n == 0) n = 1;
    if (n > SIZE_MAX / sizeof(double)) return NULL;
    return (double *)(alloc ? alloc(n * sizeof(double)) : malloc(n * sizeof(double)));
}

/* The bytes that mark the items whose worker had no scratch, or NULL where n_items bytes cannot be had. */
static unsigned char *aim_batch_failed_new(aim_int n_items)
{
    if ((uint64_t)n_items > (uint64_t)SIZE_MAX) return NULL;
    return (unsigned char *)calloc((size_t)n_items, 1);
}

static int32_t aim_batch_failed_status(unsigned char *failed, aim_int n_items)
{
    int32_t rc = memchr(failed, 1, (size_t)n_items) ? AIM_ERR_NOMEM : AIM_OK;
    free(failed);
    return rc;
}

typedef struct aim_dens_job {
    const aim_wfn *wfn;
    const double    *xyz_pts;
    int32_t          deriv_order;
    int32_t          need_kin;
    int32_t          req_order;
    double          *rho_out;
    double          *grad_out;
    double          *hess_out;
    double          *lap_out;
    double          *G_out;
    double          *K_out;
    void          *(*alloc)(size_t);
    unsigned char   *failed;
} aim_dens_job;

static void aim_dens_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_dens_job *jb = (aim_dens_job *)arg;
    size_t nao = jb->wfn->nao > 0 ? (size_t)jb->wfn->nao : 1u;
    double *scratch = nao > SIZE_MAX / 10u ? NULL : aim_batch_scratch(jb->alloc, 10u * nao);
    if (!scratch) {
        memset(jb->failed + begin, 1, (size_t)(end - begin));
        return;
    }
    for (aim_int i = begin; i < end; ++i) {
        aim_eval_density_point_buf(
            jb->wfn, jb->xyz_pts + 3 * i, jb->req_order, scratch,
            jb->rho_out  ? &jb->rho_out[i] : NULL,
            (jb->grad_out && jb->deriv_order >= 1) ? &jb->grad_out[3 * i] : NULL,
            (jb->hess_out && jb->deriv_order >= 2) ? &jb->hess_out[9 * i] : NULL,
            jb->lap_out  ? &jb->lap_out[i] : NULL,
            (jb->G_out && jb->need_kin) ? &jb->G_out[i] : NULL,
            (jb->K_out && jb->need_kin) ? &jb->K_out[i] : NULL);
    }
    free(scratch);
}

int32_t aim_eval_density_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t deriv_order,
    int32_t need_kin,
    double *rho_out,
    double *grad_out,
    double *hess_out,
    double *lap_out,
    double *G_out,
    double *K_out)
{
    if (!wfn || n_pts < 0 || (n_pts > 0 && !xyz_pts) || deriv_order < 0 || deriv_order > 2) {
        return AIM_ERR_ARG;
    }
    if (n_pts == 0) return AIM_OK;
    if (aim_wfn_london_active(wfn) && aim_wfn_london_supported(wfn, NULL, 0) != AIM_OK) return AIM_ERR_UNSUPPORTED;
    unsigned char *failed = aim_batch_failed_new(n_pts);
    if (!failed) return AIM_ERR_NOMEM;
    aim_dens_job jb = {
        wfn, xyz_pts, deriv_order, need_kin,
        (need_kin && deriv_order < 2) ? 2 : deriv_order,
        rho_out, grad_out, hess_out, lap_out, G_out, K_out,
        ctx ? ctx->scratch_alloc : NULL, failed
    };
    aim_parallel_for(ctx, n_pts, aim_dens_worker, &jb);
    return aim_batch_failed_status(failed, n_pts);
}

/* -------------------------------------------------------------------------
 * 4b. Density derivatives to sixth order, judged by a bound of their rounding error (CONVENTIONS.md Section 4.6)
 * ------------------------------------------------------------------------- */

#define AIM_JET_UNIT_ROUNDOFF   (0.5 * DBL_EPSILON)
#define AIM_JET_EXPONENT_CUT    2000.0 /* a |r - center|^2 beyond which a term is below the double range */
#define AIM_JET_STACK_NCOMP     AIM_AO_JET_NCOMP(AIM_AO_JET_STACK_ORDER)

/* the sums of aim_monom_jetn with the exponential set aside and every term taken in absolute value */
static void aim_monom_absn(int k, double a, double x, int order, double *out)
{
    double g[AIM_AO_JET_MAX_ORDER + 1], ax = fabs(x);
    g[0] = 1.0;
    g[1] = 2.0 * a * ax;
    for (int m = 1; m < order; ++m) g[m + 1] = 2.0 * a * (ax * g[m] + (double)m * g[m - 1]);
    for (int n = 0; n <= order; ++n) {
        double s = 0.0, binom = 1.0, falling = 1.0;
        for (int j = 0; j <= n && j <= k; ++j) {
            double xp = 1.0;
            for (int i = 0; i < k - j; ++i) xp *= ax;
            s += binom * falling * xp * g[n - j];
            binom = binom * (double)(n - j) / (double)(j + 1);
            falling *= (double)(k - j);
        }
        out[n] = s;
    }
}

/* One term at xyz: its 1D factors f to order, the same in absolute value b, and a |r - center|^2. Returns 0, setting
 * only ar2, where the term is below the double range and so adds nothing. */
static int aim_jet_term(const double *center, const int32_t *k, double a, const double *xyz, int order,
                          double f[3][AIM_AO_JET_MAX_ORDER + 1], double b[3][AIM_AO_JET_MAX_ORDER + 1], double *ar2)
{
    double d[3] = {xyz[0] - center[0], xyz[1] - center[1], xyz[2] - center[2]};
    *ar2 = a * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    if (*ar2 > AIM_JET_EXPONENT_CUT) return 0;
    for (int i = 0; i < 3; ++i) {
        aim_monom_jetn(k[i], a, d[i], order, f[i]);
        aim_monom_absn(k[i], a, d[i], order, b[i]);
        double e = exp(-a * d[i] * d[i]);
        for (int n = 0; n <= order; ++n) b[i][n] *= e;
    }
    return 1;
}

/*
 * A bound of the rounding error of every basis function's derivatives to order, and a sharper estimate, laid out as
 * aim_eval_ao_jet's output. A term of weight w, exponent a, powers of sum l and distance d is charged, in units of
 * DBL_EPSILON / 2, |w| b (4 a |d|^2 + 5 n + 2 l + 40) at total order n, b the product of its 1D factors in absolute
 * value, and each addition |partial sum|. The estimate charges a |d|^2 + 2 in place of that factor and is not a bound.
 */
static int32_t aim_ao_jet_rounding(const aim_wfn *wfn, const double *xyz, int order, double *bound, double *estimate)
{
    int32_t nao = wfn->nao;
    int nc = AIM_AO_JET_NCOMP(order);
    double f[3][AIM_AO_JET_MAX_ORDER + 1], b[3][AIM_AO_JET_MAX_ORDER + 1], ar2;
    double buf_stack[3u * AIM_JET_STACK_NCOMP];
    double *buf = (nc <= AIM_JET_STACK_NCOMP)
        ? buf_stack
        : (double *)malloc(3u * (size_t)nc * sizeof(double));
    if (!buf) return AIM_ERR_NOMEM;
    double *acc = buf, *bnd = buf + nc, *est = buf + 2u * (size_t)nc;
    for (int32_t mu = 0; mu < nao; ++mu) {
        memset(buf, 0, 3u * (size_t)nc * sizeof(double));
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const aim_prim_term *t = &wfn->terms[it];
            if (!aim_jet_term(t->center, t->exp_xyz, t->alpha, xyz, order, f, b, &ar2)) continue;
            int l = t->exp_xyz[0] + t->exp_xyz[1] + t->exp_xyz[2], c = 0;
            for (int n = 0; n <= order; ++n)
                for (int lx = n; lx >= 0; --lx)
                    for (int ly = n - lx; ly >= 0; --ly, ++c) {
                        int lz = n - lx - ly;
                        double tb = fabs(t->weight) * b[0][lx] * b[1][ly] * b[2][lz];
                        acc[c] += t->weight * f[0][lx] * f[1][ly] * f[2][lz];
                        bnd[c] += (4.0 * ar2 + 5.0 * n + 2.0 * l + 40.0) * tb + fabs(acc[c]);
                        est[c] += (ar2 + 2.0) * tb + fabs(acc[c]);
                    }
        }
        for (int c = 0; c < nc; ++c) {
            bound[(size_t)c * (size_t)nao + (size_t)mu] = AIM_JET_UNIT_ROUNDOFF * bnd[c];
            estimate[(size_t)c * (size_t)nao + (size_t)mu] = AIM_JET_UNIT_ROUNDOFF * est[c];
        }
    }
    if (buf != buf_stack) free(buf);
    return AIM_OK;
}

/* The density's derivatives to order, with their bound E and estimate S (AIM_AO_JET_NCOMP(order) each). work holds
 * 3 * AIM_AO_JET_NCOMP(order) * nao doubles. */
static int32_t aim_density_jet_eval(const aim_wfn *wfn, const double *xyz, int order, double *work, double *D,
                                      double *E, double *S)
{
    int32_t nao = wfn->nao;
    int nc = AIM_AO_JET_NCOMP(order);
    size_t m = (size_t)nc * (size_t)nao;
    double *v = work, *bv = work + m, *ev = work + 2 * m;

    int ax_st[AIM_JET_STACK_NCOMP], ay_st[AIM_JET_STACK_NCOMP], az_st[AIM_JET_STACK_NCOMP];
    double d_st[4u * AIM_JET_STACK_NCOMP];
    double b_st[(AIM_AO_JET_STACK_ORDER + 1) * (AIM_AO_JET_STACK_ORDER + 1)];
    const int use_stack = (order <= AIM_AO_JET_STACK_ORDER);
    const size_t b_stride = (size_t)order + 1u;

    int *ibuf = use_stack ? NULL : (int *)malloc(3u * (size_t)nc * sizeof(int));
    double *dbuf = use_stack ? NULL : (double *)malloc((4u * (size_t)nc + b_stride * b_stride) * sizeof(double));
    if (!use_stack && (!ibuf || !dbuf)) {
        free(ibuf);
        free(dbuf);
        return AIM_ERR_NOMEM;
    }
    int *ax = use_stack ? ax_st : ibuf;
    int *ay = use_stack ? ay_st : (ibuf + nc);
    int *az = use_stack ? az_st : (ibuf + 2 * nc);
    double *R = use_stack ? d_st : dbuf;
    double *psi = R + nc, *del = R + 2 * nc, *eta = R + 3 * nc;
    double *binom = use_stack ? b_st : (dbuf + 4u * (size_t)nc);

    /* London orbitals: the basis functions are complex (their real and imaginary parts, a_re and a_im, with the bounds ba
     * and the estimates ea of the rounding error of each), so each orbital has a real and an imaginary part in place of
     * its real and imaginary coefficients */
    const int london = aim_wfn_london_active(wfn);
    double *lbuf = london ? (double *)malloc(4u * m * sizeof(double)) : NULL;
    if (london && !lbuf) {
        free(ibuf);
        free(dbuf);
        return AIM_ERR_NOMEM;
    }
    double *a_re = lbuf, *a_im = lbuf ? lbuf + m : NULL, *ba = lbuf ? lbuf + 2u * m : NULL, *ea = lbuf ? lbuf + 3u * m : NULL;
    int32_t rc = london ? aim_eval_ao_jet_raw(wfn, xyz, order, v) : aim_eval_ao_jet(wfn, xyz, order, v);
    if (rc == AIM_OK) rc = aim_ao_jet_rounding(wfn, xyz, order, bv, ev);
    if (rc == AIM_OK && london) rc = aim_london_apply_jets(wfn, xyz, order, v, a_re, a_im);
    if (rc == AIM_OK && london) rc = aim_london_jet_bounds(wfn, xyz, order, v, bv, ev, ba, ea);
    if (rc != AIM_OK) {
        free(lbuf);
        free(ibuf);
        free(dbuf);
        return rc;
    }

    for (int i = 0; i <= order; ++i) {
        binom[(size_t)i * b_stride + 0u] = 1.0;
        for (int j = 1; j < i; ++j) {
            binom[(size_t)i * b_stride + (size_t)j] =
                binom[(size_t)(i - 1) * b_stride + (size_t)(j - 1)] +
                binom[(size_t)(i - 1) * b_stride + (size_t)j];
        }
        binom[(size_t)i * b_stride + (size_t)i] = 1.0;
    }

    for (int n = 0, c = 0; n <= order; ++n)
        for (int lx = n; lx >= 0; --lx)
            for (int ly = n - lx; ly >= 0; --ly, ++c) {
                ax[c] = lx;
                ay[c] = ly;
                az[c] = n - lx - ly;
            }
    memset(R, 0, (size_t)nc * sizeof(double)); /* the rounding of the product rule and of its sums, in units */
    for (int c = 0; c < nc; ++c) D[c] = E[c] = S[c] = 0.0;

    for (int32_t i = 0; i < wfn->n_no; ++i) {
        double occ = wfn->no_occ[i];
        if (occ == 0.0) continue; /* as the density batch skips them: only an occupation of exactly zero */
        for (int comp = 0; comp < ((london || wfn->mo_C_im) ? 2 : 1); ++comp) {
            const double *ci = london ? NULL : (comp == 0 ? wfn->no_C : wfn->mo_C_im) + (size_t)i * (size_t)nao;
            /* the orbital's derivatives, and the errors of each from the basis functions and from the contraction */
            for (int k = 0; k < nc; ++k) {
                double p = 0.0, rnd = 0.0, eb = 0.0, es = 0.0;
                if (london) {
                    /* comp 0 the real part of psi, (Cr + i Ci)(A_re + i A_im): Cr A_re - Ci A_im; comp 1 the imaginary
                     * part: Cr A_im + Ci A_re. Both parts carry the bound of a basis function's part. */
                    const double *cr = wfn->no_C + (size_t)i * (size_t)nao;
                    const double *cm = wfn->mo_C_im ? wfn->mo_C_im + (size_t)i * (size_t)nao : NULL;
                    for (int32_t mu = 0; mu < nao; ++mu) {
                        size_t j = (size_t)k * (size_t)nao + (size_t)mu;
                        double t = cr[mu] * (comp == 0 ? a_re[j] : a_im[j]);
                        p += t;
                        rnd += fabs(t) + fabs(p);
                        double cab = fabs(cr[mu]);
                        if (cm) {
                            t = (comp == 0 ? -cm[mu] * a_im[j] : cm[mu] * a_re[j]);
                            p += t;
                            rnd += fabs(t) + fabs(p);
                            cab += fabs(cm[mu]);
                        }
                        eb += cab * ba[j];
                        es += cab * ea[j];
                    }
                } else {
                    for (int32_t mu = 0; mu < nao; ++mu) {
                        size_t j = (size_t)k * (size_t)nao + (size_t)mu;
                        double t = ci[mu] * v[j];
                        p += t;
                        rnd += fabs(t) + fabs(p);
                        eb += fabs(ci[mu]) * bv[j];
                        es += fabs(ci[mu]) * ev[j];
                    }
                }
                psi[k] = p;
                del[k] = eb + AIM_JET_UNIT_ROUNDOFF * rnd;
                eta[k] = es + AIM_JET_UNIT_ROUNDOFF * rnd;
            }
            /* the product rule: d^a rho = sum_i occ_i sum_(b <= a) C(a, b) d^b psi_i d^(a - b) psi_i */
            for (int k = 0; k < nc; ++k) {
                double s = 0.0, rnd = 0.0, eb = 0.0, es = 0.0;
                for (int x = 0; x <= ax[k]; ++x)
                    for (int y = 0; y <= ay[k]; ++y)
                        for (int z = 0; z <= az[k]; ++z) {
                            int p = AIM_AO_JET_INDEX(x, y, z);
                            int q = AIM_AO_JET_INDEX(ax[k] - x, ay[k] - y, az[k] - z);
                            double cm = binom[(size_t)ax[k] * b_stride + (size_t)x] *
                                        binom[(size_t)ay[k] * b_stride + (size_t)y] *
                                        binom[(size_t)az[k] * b_stride + (size_t)z];
                            double t = cm * psi[p] * psi[q];
                            s += t;
                            rnd += 2.0 * fabs(t) + fabs(s);
                            eb += cm * (del[p] * (fabs(psi[q]) + del[q]) + fabs(psi[p]) * del[q]);
                            es += cm * (eta[p] * fabs(psi[q]) + fabs(psi[p]) * eta[q]);
                        }
                D[k] += occ * s;
                E[k] += fabs(occ) * eb;
                S[k] += fabs(occ) * es;
                R[k] += fabs(occ) * rnd + fabs(occ * s) + fabs(D[k]);
            }
        }
    }
    /* <EDF> core densities enter as densities, their terms charged as those of basis functions */
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        double f[3][AIM_AO_JET_MAX_ORDER + 1], b[3][AIM_AO_JET_MAX_ORDER + 1], ar2;
        for (int32_t j = 0; j < wfn->n_edf; ++j) {
            const aim_edf_term *et = &wfn->edf_terms[j];
            if (!aim_jet_term(et->center, et->exp_xyz, et->alpha, xyz, order, f, b, &ar2)) continue;
            int l = et->exp_xyz[0] + et->exp_xyz[1] + et->exp_xyz[2];
            for (int k = 0; k < nc; ++k) {
                int n = ax[k] + ay[k] + az[k];
                double tb = fabs(et->coeff) * b[0][ax[k]] * b[1][ay[k]] * b[2][az[k]];
                D[k] += et->coeff * f[0][ax[k]] * f[1][ay[k]] * f[2][az[k]];
                E[k] += AIM_JET_UNIT_ROUNDOFF * (4.0 * ar2 + 5.0 * n + 2.0 * l + 40.0) * tb;
                S[k] += AIM_JET_UNIT_ROUNDOFF * (ar2 + 2.0) * tb;
                R[k] += fabs(D[k]);
            }
        }
    }
    for (int k = 0; k < nc; ++k) {
        E[k] += AIM_JET_UNIT_ROUNDOFF * R[k];
        S[k] += AIM_JET_UNIT_ROUNDOFF * R[k];
    }
    /* orders 0 to 2 as aim_eval_density_batch forms them, bit for bit; the bound covers those expressions too */
    double rho, g[3], H[9];
    aim_eval_density_point_buf(wfn, xyz, order < 2 ? order : 2, v, &rho, g, H, NULL, NULL, NULL);
    D[0] = rho;
    if (order >= 1) { D[1] = g[0]; D[2] = g[1]; D[3] = g[2]; }
    if (order >= 2) { D[4] = H[0]; D[5] = H[1]; D[6] = H[2]; D[7] = H[4]; D[8] = H[5]; D[9] = H[8]; }
    free(lbuf);
    free(ibuf);
    free(dbuf);
    return AIM_OK;
}

/* the Frobenius norm of the tensor of all derivatives of order n */
static double aim_jet_norm(const double *D, int n)
{
    double fact[AIM_AO_JET_MAX_ORDER + 1] = {1, 1, 2, 6, 24, 120, 720};
    for (int k = 7; k <= n; ++k) fact[k] = fact[k - 1] * (double)k;
    int first = n ? AIM_AO_JET_NCOMP(n - 1) : 0;
    double big = 0.0;
    for (int c = first; c < AIM_AO_JET_NCOMP(n); ++c) big = fmax(big, fabs(D[c]));
    if (!(big > 0.0) || !isfinite(big)) return big;
    double s = 0.0;
    int c = first;
    for (int lx = n; lx >= 0; --lx)
        for (int ly = n - lx; ly >= 0; --ly, ++c) {
            double q = D[c] / big;
            s += fact[n] / (fact[lx] * fact[ly] * fact[n - lx - ly]) * q * q;
        }
    return big * sqrt(s);
}

/* order n judged against a size: some derivative or its bound is not finite, or the bound exceeds both
 * sqrt(DBL_EPSILON) size and the floor */
static int aim_jet_imprecise(const double *D, const double *E, int n, double size)
{
    double tol = sqrt(DBL_EPSILON) * size;
    for (int c = n ? AIM_AO_JET_NCOMP(n - 1) : 0; c < AIM_AO_JET_NCOMP(n); ++c)
        if (!isfinite(D[c]) || !isfinite(E[c]) || (!(E[c] <= tol) && E[c] > AIM_DENSITY_JET_FLOOR)) return 1;
    return 0;
}

/* The mask of imprecise orders up to deriv_order, from derivatives computed to order computed. An order that vanishes
 * as a whole, its size not above the size of its bound (any order that is exactly zero), is judged also against T_m AIM_DENSITY_JET_LENGTH^(m - n) of the higher orders m, T_m their sizes,
 * that are precise on their own. *vanishing: some order that failed on its own size vanishes as a whole. */
static int32_t aim_jet_mask(const double *D, const double *E, int deriv_order, int computed,
                            double jet_length_bohr, int *vanishing)
{
    double T[AIM_AO_JET_MAX_ORDER + 1];
    int own[AIM_AO_JET_MAX_ORDER + 1];
    for (int m = 0; m <= computed; ++m) {
        T[m] = aim_jet_norm(D, m);
        own[m] = aim_jet_imprecise(D, E, m, T[m]);
    }
    int32_t mask = 0;
    *vanishing = 0;
    const double scale_len = (jet_length_bohr > 0.0 && isfinite(jet_length_bohr))
                                 ? jet_length_bohr : AIM_DENSITY_JET_LENGTH;
    for (int n = 0; n <= deriv_order; ++n) {
        if (!own[n]) continue;
        if (T[n] <= aim_jet_norm(E, n)) { /* the order vanishes as a whole: within its bound of zero */
            *vanishing = 1;
            double size = T[n], len = 1.0;
            for (int m = n + 1; m <= computed; ++m) {
                len *= scale_len;
                if (!own[m]) size = fmax(size, T[m] * len);
            }
            if (!aim_jet_imprecise(D, E, n, size)) continue;
        }
        mask |= (int32_t)(1u << (n < 31 ? n : 30));
    }
    return mask;
}

AIM_INTERNAL int32_t aim_eval_density_jet_with_len(const aim_wfn *wfn, const double *xyz, int32_t deriv_order,
                                                   double jet_length_bohr, double *rho_out, double *bound_out,
                                                   double *estimate_out, int32_t *imprecise_out)
{
    if (!wfn || !xyz || !rho_out || deriv_order < 0 || deriv_order > AIM_AO_JET_MAX_ORDER ||
        !aim_all_finite(xyz, 3) || !(jet_length_bohr > 0.0) || !isfinite(jet_length_bohr)) {
        return AIM_ERR_ARG;
    }
    if (aim_wfn_london_active(wfn) && aim_wfn_london_supported(wfn, NULL, 0) != AIM_OK) return AIM_ERR_UNSUPPORTED;
    const int judge_order = (deriv_order <= AIM_AO_JET_STACK_ORDER)
        ? AIM_AO_JET_STACK_ORDER
        : ((deriv_order + 4 <= AIM_AO_JET_MAX_ORDER) ? (deriv_order + 4) : AIM_AO_JET_MAX_ORDER);
    const size_t judge_nc = (size_t)AIM_AO_JET_NCOMP(judge_order);
    double des_st[3u * AIM_JET_STACK_NCOMP];
    double *des = (judge_order <= AIM_AO_JET_STACK_ORDER) ? des_st : (double *)malloc(3u * judge_nc * sizeof(double));
    if (!des) return AIM_ERR_NOMEM;
    double *D = des, *E = des + judge_nc, *S = des + 2u * judge_nc;
    int computed = deriv_order, vanishing = 0;
    int32_t mask = 0;
    for (;;) {
        size_t m = 3u * (size_t)AIM_AO_JET_NCOMP(computed) * (size_t)wfn->nao;
        double *work = (double *)malloc((m ? m : 1) * sizeof(double));
        if (!work) {
            if (des != des_st) free(des);
            return AIM_ERR_NOMEM;
        }
        int32_t rc = aim_density_jet_eval(wfn, xyz, computed, work, D, E, S);
        free(work);
        if (rc != AIM_OK) {
            if (des != des_st) free(des);
            return rc;
        }
        mask = aim_jet_mask(D, E, deriv_order, computed, jet_length_bohr, &vanishing);
        if (!vanishing || computed >= judge_order) break;
        computed = judge_order; /* an order vanishes as a whole: judge against higher orders up to judge_order */
    }
    size_t nc = (size_t)AIM_AO_JET_NCOMP(deriv_order);
    memcpy(rho_out, D, nc * sizeof(double));
    if (bound_out) memcpy(bound_out, E, nc * sizeof(double));
    if (estimate_out) memcpy(estimate_out, S, nc * sizeof(double));
    if (imprecise_out) *imprecise_out = mask;
    if (des != des_st) free(des);
    return mask ? AIM_ERR_PRECISION : AIM_OK;
}

int32_t aim_eval_density_jet(const aim_wfn *wfn, const double *xyz, int32_t deriv_order, double *rho_out,
                               double *bound_out, double *estimate_out, int32_t *imprecise_out)
{
    return aim_eval_density_jet_with_len(
        wfn, xyz, deriv_order, AIM_DENSITY_JET_LENGTH, rho_out, bound_out, estimate_out, imprecise_out);
}

/* -------------------------------------------------------------------------
 * 5. Small Jacobi Helper & Critical-Point Refinement
 * ------------------------------------------------------------------------- */

AIM_INTERNAL void aim_jacobi_sym(int n, const double *A_in, double *evals, double *evecs)
{
    if (n <= 0 || !A_in || !evals) return;
    if (aim_dsyev(n, A_in, evals, evecs) == AIM_OK) return;
    for (int i = 0; i < n; ++i) evals[i] = NAN;
    if (evecs) for (size_t i = 0; i < (size_t)n * (size_t)n; ++i) evecs[i] = NAN;
}

AIM_INTERNAL int aim_inv3x3(const double M[9], double inv[9])
{
    double lu[9], identity[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    int32_t piv[3];
    memcpy(lu, M, sizeof(lu));
    if (aim_dgetrf(3, lu, piv, NULL) != AIM_OK) return -1;
    double det = 1.0;
    for (int i = 0; i < 3; ++i) {
        det *= lu[4 * i];
        if (piv[i] != i + 1) det = -det;
    }
    if (!isfinite(det) || fabs(det) < 1e-24) return -1;
    return aim_dgetrs(3, 3, lu, piv, identity, inv) == AIM_OK ? 0 : -1;
}

AIM_INTERNAL int aim_solve_linear4x4(const double A_in[16], const double b_in[4], double x_out[4])
{
    double lu[16];
    int32_t piv[4];
    memcpy(lu, A_in, sizeof(lu));
    if (aim_dgetrf(4, lu, piv, NULL) != AIM_OK) return 0;
    for (int i = 0; i < 4; ++i) if (!(fabs(lu[5 * i]) > 1e-30)) return 0;
    if (aim_dgetrs(4, 1, lu, piv, b_in, x_out) != AIM_OK) return 0;
    for (int i = 0; i < 4; ++i) if (!isfinite(x_out[i])) return 0;
    return 1;
}

static int aim_spline_tridiag(int32_t n, double *dl, double *d, double *du, double *b)
{
    for (int32_t i = 0; i < n - 2; ++i) {
        if (fabs(d[i]) >= fabs(dl[i])) {
            if (d[i] == 0.0) return 0;
            const double fact = dl[i] / d[i];
            d[i + 1] -= fact * du[i];
            b[i + 1] -= fact * b[i];
            dl[i] = 0.0;
        } else {
            const double fact = d[i] / dl[i];
            d[i] = dl[i];
            double temp = d[i + 1];
            d[i + 1] = du[i] - fact * temp;
            dl[i] = du[i + 1];
            du[i + 1] = -fact * dl[i];
            du[i] = temp;
            temp = b[i];
            b[i] = b[i + 1];
            b[i + 1] = temp - fact * b[i + 1];
        }
    }
    if (n > 1) {
        const int32_t i = n - 2;
        if (fabs(d[i]) >= fabs(dl[i])) {
            if (d[i] == 0.0) return 0;
            const double fact = dl[i] / d[i];
            d[i + 1] -= fact * du[i];
            b[i + 1] -= fact * b[i];
        } else {
            const double fact = d[i] / dl[i];
            d[i] = dl[i];
            double temp = d[i + 1];
            d[i + 1] = du[i] - fact * temp;
            du[i] = temp;
            temp = b[i];
            b[i] = b[i + 1];
            b[i + 1] = temp - fact * b[i + 1];
        }
    }
    if (d[n - 1] == 0.0) return 0;
    b[n - 1] /= d[n - 1];
    if (n > 1) b[n - 2] = (b[n - 2] - du[n - 2] * b[n - 1]) / d[n - 2];
    for (int32_t i = n - 3; i >= 0; --i) b[i] = (b[i] - du[i] * b[i + 1] - dl[i] * b[i + 2]) / d[i];
    return 1;
}

AIM_INTERNAL int32_t aim_spline1d_fit(int32_t n, const double *x, const double *y, double *c)
{
    if (n < 2 || !x || !y || !c) return AIM_ERR_ARG;
    double *w = (double *)malloc(6u * (size_t)n * sizeof(double));
    if (!w) return AIM_ERR_NOMEM;
    double *dx = w, *slope = w + n, *s = w + 2 * n, *dl = w + 3 * n, *dd = w + 4 * n, *du = w + 5 * n;
    for (int32_t i = 0; i < n - 1; ++i) {
        dx[i] = x[i + 1] - x[i];
        if (!(dx[i] > 0.0) || !isfinite(dx[i]) || !isfinite(y[i])) {
            free(w);
            return AIM_ERR_ARG;
        }
        slope[i] = (y[i + 1] - y[i]) / dx[i];
    }
    if (!isfinite(y[n - 1])) {
        free(w);
        return AIM_ERR_ARG;
    }
    if (n == 2) {
        s[0] = s[1] = slope[0];
    } else if (n == 3) {
        dl[0] = dx[1]; dl[1] = 1.0;
        dd[0] = 1.0; dd[1] = 2.0 * (dx[0] + dx[1]); dd[2] = 1.0;
        du[0] = 1.0; du[1] = dx[0];
        s[0] = 2.0 * slope[0];
        s[1] = 3.0 * (dx[0] * slope[1] + dx[1] * slope[0]);
        s[2] = 2.0 * slope[1];
        if (!aim_spline_tridiag(3, dl, dd, du, s)) {
            free(w);
            return AIM_ERR_CONVERGE;
        }
    } else {
        for (int32_t i = 1; i < n - 1; ++i) {
            dl[i - 1] = dx[i];
            dd[i] = 2.0 * (dx[i - 1] + dx[i]);
            du[i] = dx[i - 1];
            s[i] = 3.0 * (dx[i] * slope[i - 1] + dx[i - 1] * slope[i]);
        }
        const double d0 = x[2] - x[0];
        dd[0] = dx[1];
        du[0] = d0;
        s[0] = ((dx[0] + 2.0 * d0) * dx[1] * slope[0] + dx[0] * dx[0] * slope[1]) / d0;
        const double dn = x[n - 1] - x[n - 3];
        dd[n - 1] = dx[n - 3];
        dl[n - 2] = dn;
        s[n - 1] = (dx[n - 2] * dx[n - 2] * slope[n - 3] + (2.0 * dn + dx[n - 2]) * dx[n - 3] * slope[n - 2]) / dn;
        if (!aim_spline_tridiag(n, dl, dd, du, s)) {
            free(w);
            return AIM_ERR_CONVERGE;
        }
    }
    for (int32_t i = 0; i < n - 1; ++i) {
        const double tt = (s[i] + s[i + 1] - 2.0 * slope[i]) / dx[i];
        c[4 * i + 3] = tt / dx[i];
        c[4 * i + 2] = (slope[i] - s[i]) / dx[i] - tt;
        c[4 * i + 1] = s[i];
        c[4 * i + 0] = y[i];
    }
    c[4 * (n - 1)] = y[n - 1];
    c[4 * (n - 1) + 1] = c[4 * (n - 1) + 2] = c[4 * (n - 1) + 3] = 0.0;
    free(w);
    return AIM_OK;
}

AIM_INTERNAL void aim_spline1d_eval(
    int32_t n, const double *x, const double *c, double t, double *val_out, double *d1_out, double *d2_out)
{
    int32_t lo = 0, hi = n - 2;
    if (t <= x[0]) {
        lo = 0;
    } else if (t >= x[n - 1]) {
        lo = n - 2;
    } else {
        while (lo < hi) {
            int32_t mid = lo + (hi - lo + 1) / 2;
            if (x[mid] <= t) lo = mid; else hi = mid - 1;
        }
    }
    const double h = t - x[lo];
    const double *q = c + 4 * lo;
    if (val_out) *val_out = q[0] + h * (q[1] + h * (q[2] + h * q[3]));
    if (d1_out) *d1_out = q[1] + h * (2.0 * q[2] + h * 3.0 * q[3]);
    if (d2_out) *d2_out = 2.0 * q[2] + 6.0 * q[3] * h;
}

/* rho, grad rho, the paramagnetic probability current j_p = sum n Im(psi* grad psi) and its divergence
 * sum n Im(psi* lap psi) of London orbitals (the phased basis functions of aim_london_apply_jets), at xyz. */
static int aim_eval_current_point_london(const aim_wfn *wfn, const double xyz[3], double *ao_scratch, double *rho_out,
                                         double g_out[3], double jp_out[3], double *div_jp_out)
{
    const int32_t nao = wfn->nao;
    const size_t un = (size_t)nao;
    double cstack[2u * 10u * 128u];
    double *cbuf = cstack;
    if (un > 128u) cbuf = (double *)malloc(2u * 10u * un * sizeof(double));
    if (!cbuf) return AIM_ERR_NOMEM;
    int32_t rc = aim_eval_ao_jet_raw(wfn, xyz, 2, ao_scratch);
    if (rc == AIM_OK) rc = aim_london_apply_jets(wfn, xyz, 2, ao_scratch, cbuf, cbuf + 10u * un);
    if (rc != AIM_OK) {
        if (cbuf != cstack) free(cbuf);
        return rc;
    }
    const double *a_re = cbuf, *a_im = cbuf + 10u * un;
    enum { AIM_LONDON_CUR_BATCH = 32 };
    double vr[AIM_LONDON_CUR_BATCH], vi[AIM_LONDON_CUR_BATCH];
    double gr[3 * AIM_LONDON_CUR_BATCH], gi[3 * AIM_LONDON_CUR_BATCH];
    double hr[6 * AIM_LONDON_CUR_BATCH], hi[6 * AIM_LONDON_CUR_BATCH];
    double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, jp[3] = {0.0, 0.0, 0.0}, div_jp = 0.0;
    for (int32_t first = 0; first < wfn->n_no; first += AIM_LONDON_CUR_BATCH) {
        int32_t count = wfn->n_no - first;
        if (count > AIM_LONDON_CUR_BATCH) count = AIM_LONDON_CUR_BATCH;
        const double *cr = wfn->no_C + (size_t)first * un;
        const double *ci = wfn->mo_C_im ? wfn->mo_C_im + (size_t)first * un : NULL;
        aim_london_contract_mo_batch(count, nao, 1, cr, ci, a_re, a_im, vr, vi);
        aim_london_contract_mo_batch(count, nao, 3, cr, ci, a_re + un, a_im + un, gr, gi);
        aim_london_contract_mo_batch(count, nao, 6, cr, ci, a_re + 4u * un, a_im + 4u * un, hr, hi);
        for (int32_t i = 0; i < count; ++i) {
            const double occ = wfn->no_occ[first + i];
            if (occ == 0.0) continue;
            rho += occ * (vr[i] * vr[i] + vi[i] * vi[i]);
            for (int q = 0; q < 3; ++q) {
                g[q] += 2.0 * occ * (vr[i] * gr[3 * i + q] + vi[i] * gi[3 * i + q]);
                jp[q] += occ * (vr[i] * gi[3 * i + q] - vi[i] * gr[3 * i + q]);
            }
            const double lap_r = hr[6 * i] + hr[6 * i + 3] + hr[6 * i + 5];
            const double lap_i = hi[6 * i] + hi[6 * i + 3] + hi[6 * i + 5];
            div_jp += occ * (vr[i] * lap_i - vi[i] * lap_r);
        }
    }
    if (cbuf != cstack) free(cbuf);
    *rho_out = rho;
    for (int q = 0; q < 3; ++q) { g_out[q] = g[q]; jp_out[q] = jp[q]; }
    *div_jp_out = div_jp;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_eval_wfn_current_point(
    const aim_wfn *wfn,
    double time_au,
    const double xyz[3],
    double *ao_scratch,
    double *rho_out,
    double grad_out[3],
    double current_out[3],
    double *div_current_out)
{
    if (!wfn || !xyz || !ao_scratch) return AIM_ERR_ARG;
    const int32_t nao = wfn->nao;
    double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, jp[3] = {0.0, 0.0, 0.0}, div_jp = 0.0;
    if (aim_wfn_london_active(wfn) && nao > 0 && wfn->n_no > 0 && wfn->no_C && wfn->no_occ) {
        /* London orbitals in the field B: the probability current of the mechanical momentum, j = j_p + rho A with
         * A = (1/2) B x (r - O) in hartree atomic units (the phases and the vector potential share one gauge, so j does
         * not depend on O), and div j = div j_p + A . grad rho since div A = 0. */
        if (aim_wfn_london_supported(wfn, NULL, 0) != AIM_OK) return AIM_ERR_UNSUPPORTED;
        int32_t rc = aim_eval_current_point_london(wfn, xyz, ao_scratch, &rho, g, jp, &div_jp);
        if (rc != AIM_OK) return rc;
        double a_vec[3];
        aim_london_vector_potential(wfn, xyz, a_vec);
        for (int k = 0; k < 3; ++k) {
            jp[k] += a_vec[k] * rho;
            div_jp += a_vec[k] * g[k];
        }
        if (rho_out) *rho_out = rho;
        if (grad_out) { grad_out[0] = g[0]; grad_out[1] = g[1]; grad_out[2] = g[2]; }
        if (current_out) { current_out[0] = jp[0]; current_out[1] = jp[1]; current_out[2] = jp[2]; }
        if (div_current_out) *div_current_out = div_jp;
        return AIM_OK;
    }
    if (wfn->mo_C_im && nao > 0 && wfn->n_no > 0 && wfn->no_C && wfn->no_occ) {
        int32_t rc = aim_eval_ao_jet(wfn, xyz, 2, ao_scratch);
        if (rc != AIM_OK) return rc;
        const double *chi   = ao_scratch + 0u * (size_t)nao;
        const double *dchi_x = ao_scratch + 1u * (size_t)nao;
        const double *dchi_y = ao_scratch + 2u * (size_t)nao;
        const double *dchi_z = ao_scratch + 3u * (size_t)nao;
        const double *dxx   = ao_scratch + 4u * (size_t)nao;
        const double *dyy   = ao_scratch + 7u * (size_t)nao;
        const double *dzz   = ao_scratch + 9u * (size_t)nao;
        for (int32_t i = 0; i < wfn->n_no; ++i) {
            const double occ = wfn->no_occ[i];
            if (occ == 0.0) continue;
            const double *cr = wfn->no_C + (size_t)i * (size_t)nao;
            const double *ci = wfn->mo_C_im + (size_t)i * (size_t)nao;
            double ur = 0.0, urx = 0.0, ury = 0.0, urz = 0.0, url = 0.0;
            double ui = 0.0, uix = 0.0, uiy = 0.0, uiz = 0.0, uil = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                const double c_r = cr[mu], c_i = ci[mu];
                const double c0 = chi[mu], cx = dchi_x[mu], cy = dchi_y[mu], cz = dchi_z[mu];
                const double cl = dxx[mu] + dyy[mu] + dzz[mu];
                ur += c_r * c0; urx += c_r * cx; ury += c_r * cy; urz += c_r * cz; url += c_r * cl;
                ui += c_i * c0; uix += c_i * cx; uiy += c_i * cy; uiz += c_i * cz; uil += c_i * cl;
            }
            rho += occ * (ur * ur + ui * ui);
            g[0] += 2.0 * occ * (ur * urx + ui * uix);
            g[1] += 2.0 * occ * (ur * ury + ui * uiy);
            g[2] += 2.0 * occ * (ur * urz + ui * uiz);
            jp[0] += occ * (ur * uix - ui * urx);
            jp[1] += occ * (ur * uiy - ui * ury);
            jp[2] += occ * (ur * uiz - ui * urz);
            div_jp += occ * (ur * uil - ui * url);
        }
    } else {
        aim_eval_density_point_buf(wfn, xyz, 1, ao_scratch, &rho, g, NULL, NULL, NULL, NULL);
    }
    aim_em_field_spec em;
    memset(&em, 0, sizeof(em));
    if (aim_wfn_get_em_field(wfn, &em) == AIM_OK &&
        (em.has_vec_potential || wfn->em_n_pulse_modes > 0 ||
         em.bfield[0] != 0.0 || em.bfield[1] != 0.0 || em.bfield[2] != 0.0)) {
        double a_vec[3] = {0.0, 0.0, 0.0};
        if (aim_em_field_eval_point(&em, wfn->em_n_pulse_modes, wfn->em_pulse_modes, time_au, xyz, NULL, NULL, a_vec) == AIM_OK) {
            const double c_au = (wfn->c_light > 0.0) ? wfn->c_light : AIM_C_AU;
            const double inv_c = 1.0 / c_au;
            for (int k = 0; k < 3; ++k) {
                jp[k] += inv_c * a_vec[k] * rho;
                div_jp += inv_c * a_vec[k] * g[k];
            }
        }
    }
    if (rho_out) *rho_out = rho;
    if (grad_out) { grad_out[0] = g[0]; grad_out[1] = g[1]; grad_out[2] = g[2]; }
    if (current_out) { current_out[0] = jp[0]; current_out[1] = jp[1]; current_out[2] = jp[2]; }
    if (div_current_out) *div_current_out = div_jp;
    return AIM_OK;
}

int32_t aim_trace_bond_path(
    const aim_wfn *wfn,
    const double *bcp_xyz,
    int32_t direction_sign,
    double max_step_bohr,
    int32_t max_steps,
    double *path_xyz_out,
    int32_t *termi_atom_out)
{
    if (!wfn || !bcp_xyz || !path_xyz_out || max_steps < 2 || !(max_step_bohr > 0.0) ||
        !isfinite(max_step_bohr) || wfn->nao <= 0 || wfn->n_atoms <= 0 ||
        (size_t)wfn->nao > SIZE_MAX / (10u * sizeof(double)) ||
        (size_t)wfn->n_atoms > SIZE_MAX / (3u * sizeof(double))) {
        return AIM_ERR_ARG;
    }
    double *scratch = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    double *att_xyz = (double *)malloc((size_t)(3 * wfn->n_atoms + 1) * sizeof(double));
    double *att_cap = (double *)malloc((size_t)(wfn->n_atoms + 1) * sizeof(double));
    if (!scratch || !att_xyz || !att_cap) {
        free(scratch); free(att_xyz); free(att_cap);
        return AIM_ERR_NOMEM;
    }
    /* a path ends at an atom's density maximum, which need not lie on its nucleus (hydrogen) */
    aim_find_basin_attractors(wfn, att_xyz, att_cap);
    aim_density_source path_source;
    memset(&path_source, 0, sizeof(path_source));
    path_source.eval = aim_mad_wfn_eval;
    path_source.user = (void *)wfn;
    path_source.n_scratch = 10 * (aim_int)wfn->nao;
    path_source.n_centers = wfn->n_atoms;
    path_source.center_xyz = wfn->atom_xyz;

    double H[9], eigs[3], V[9];
    aim_eval_density_point_buf(wfn, bcp_xyz, 2, scratch, NULL, NULL, H, NULL, NULL, NULL);
    aim_jacobi_sym(3, H, eigs, V);
    double vx = V[0 * 3 + 2], vy = V[1 * 3 + 2], vz = V[2 * 3 + 2];
    if (wfn->n_atoms >= 2) {
        double ax = wfn->atom_xyz[3] - wfn->atom_xyz[0];
        double ay = wfn->atom_xyz[4] - wfn->atom_xyz[1];
        double az = wfn->atom_xyz[5] - wfn->atom_xyz[2];
        if (vx * ax + vy * ay + vz * az < 0.0) { vx = -vx; vy = -vy; vz = -vz; }
    }
    double sgn = (direction_sign >= 0) ? 1.0 : -1.0;
    path_xyz_out[0] = bcp_xyz[0]; path_xyz_out[1] = bcp_xyz[1]; path_xyz_out[2] = bcp_xyz[2];
    double cur[3] = {
        bcp_xyz[0] + sgn * max_step_bohr * vx,
        bcp_xyz[1] + sgn * max_step_bohr * vy,
        bcp_xyz[2] + sgn * max_step_bohr * vz
    };
    path_xyz_out[3] = cur[0]; path_xyz_out[4] = cur[1]; path_xyz_out[5] = cur[2];
    int32_t n_pts = 2, term_atom = -1;
    double adaptive_step = max_step_bohr;
    int32_t explicit_rejections = 0;

    for (int32_t st = 2; st < max_steps; ++st) {
        double best_d = 1e30;
        int32_t best_a = -1;
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            double dx = cur[0] - att_xyz[3 * a + 0];
            double dy = cur[1] - att_xyz[3 * a + 1];
            double dz = cur[2] - att_xyz[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best_d) { best_d = d; best_a = a; }
        }
        if (best_d < 1.5 * max_step_bohr) {
            term_atom = best_a;
            path_xyz_out[3 * n_pts + 0] = att_xyz[3 * best_a + 0];
            path_xyz_out[3 * n_pts + 1] = att_xyz[3 * best_a + 1];
            path_xyz_out[3 * n_pts + 2] = att_xyz[3 * best_a + 2];
            ++n_pts;
            break;
        }
        double next[3], accepted_step = 0.0;
        const int32_t rc = aim_topology_flow_advance(
            &path_source, scratch, cur, 1, max_step_bohr, &adaptive_step,
            &explicit_rejections, next, &accepted_step);
        if (rc == AIM_ERR_CONVERGE) break;
        if (rc != AIM_OK) {
            free(scratch); free(att_xyz); free(att_cap);
            if (termi_atom_out) *termi_atom_out = -1;
            return rc;
        }
        (void)accepted_step;
        memcpy(cur, next, sizeof(cur));
        path_xyz_out[3 * n_pts + 0] = cur[0];
        path_xyz_out[3 * n_pts + 1] = cur[1];
        path_xyz_out[3 * n_pts + 2] = cur[2];
        ++n_pts;
    }

    free(scratch); free(att_xyz); free(att_cap);
    if (termi_atom_out) *termi_atom_out = term_atom;
    return n_pts;
}

/* -------------------------------------------------------------------------
 * 6. Analytical Boys-Hermite Punctured-Maxwell Fields & Basin Integrator
 * ------------------------------------------------------------------------- */

/* The potentials and fields of the n_tot modes of a Hermite table (centres, then rows of n_tot coefficients per Hermite function),
 * at one point: mode_scratch holds 1, 4 or 10 planes of n_tot doubles for the derivative order 0, 1 or 2 (potential, then the
 * field components E = -grad phi of each mode as a positive source, then the second derivatives). A wavefunction's table is
 * 1 + n_xc_modes modes wide; the multicomponent basin energy builds tables of its own. */
AIM_INTERNAL int32_t aim_hermite_table_potentials(
    int32_t n_hcenters,
    const aim_hermite_ctr *hcenters,
    const double *herm_coeffs,
    int32_t n_tot,
    const double *pt,
    int derivative_order,
    int need_potential,
    double *mode_scratch)
{
    if (!pt || !mode_scratch || derivative_order < 0 || derivative_order > 2 || n_tot < 1 || n_hcenters < 0 ||
        (n_hcenters > 0 && (!hcenters || !herm_coeffs))) return AIM_ERR_ARG;
    const int n_planes = derivative_order >= 2 ? 10 : (derivative_order == 1 ? 4 : 1);
    memset(mode_scratch, 0, (size_t)n_planes * (size_t)n_tot * sizeof(double));
    double *p_loc  = mode_scratch + 0 * n_tot;
    double *ex_loc = derivative_order >= 1 ? (mode_scratch + 1 * n_tot) : NULL;
    double *ey_loc = derivative_order >= 1 ? (mode_scratch + 2 * n_tot) : NULL;
    double *ez_loc = derivative_order >= 1 ? (mode_scratch + 3 * n_tot) : NULL;
    double *hxx_loc = derivative_order >= 2 ? (mode_scratch + 4 * n_tot) : NULL;
    double *hxy_loc = derivative_order >= 2 ? (mode_scratch + 5 * n_tot) : NULL;
    double *hxz_loc = derivative_order >= 2 ? (mode_scratch + 6 * n_tot) : NULL;
    double *hyy_loc = derivative_order >= 2 ? (mode_scratch + 7 * n_tot) : NULL;
    double *hyz_loc = derivative_order >= 2 ? (mode_scratch + 8 * n_tot) : NULL;
    double *hzz_loc = derivative_order >= 2 ? (mode_scratch + 9 * n_tot) : NULL;

    int32_t deriv_add = derivative_order >= 2 ? 2 : (derivative_order == 1 ? 1 : 0);
    int32_t max_L_need = 0;
    for (int32_t ic = 0; ic < n_hcenters; ++ic) {
        int Lc = hcenters[ic].L_max;
        if (Lc < 0 || Lc > AIM_MAX_LPAIR || Lc + deriv_add > AIM_MAX_LPAIR + 1) return AIM_ERR_UNSUPPORTED;
        if (Lc > 0 && Lc + deriv_add > max_L_need) max_L_need = Lc + deriv_add;
    }
    double R0_stack[680];
    double *R0_heap = NULL;
    if (max_L_need > 14) {
        size_t need_tuv = (size_t)(max_L_need + 1) * (size_t)(max_L_need + 2) * (size_t)(max_L_need + 3) / 6u;
        R0_heap = (double *)malloc(need_tuv * sizeof(double));
        if (!R0_heap) return AIM_ERR_NOMEM;
    }
    double *R0 = R0_heap ? R0_heap : R0_stack;
    for (int32_t ic = 0; ic < n_hcenters; ++ic) {
        const aim_hermite_ctr *ctr = &hcenters[ic];
        int Lc = ctr->L_max;
        double X_PC = ctr->P[0] - pt[0];
        double Y_PC = ctr->P[1] - pt[1];
        double Z_PC = ctr->P[2] - pt[2];
        const double *hc = herm_coeffs + ctr->coeff_off;

        if (Lc == 0) {
            double F0to2[3];
            aim_boys_vec(derivative_order >= 2 ? 2 : (derivative_order == 1 ? 1 : 0),
                         ctr->p * (X_PC * X_PC + Y_PC * Y_PC + Z_PC * Z_PC), F0to2);
            double rp = (AIM_TWO_PI / ctr->p) * F0to2[0];
            if (derivative_order >= 1) {
                double m4pi_f1 = -2.0 * AIM_TWO_PI * F0to2[1];
                double rex = m4pi_f1 * X_PC, rey = m4pi_f1 * Y_PC, rez = m4pi_f1 * Z_PC;
                double hxx = 0.0, hxy = 0.0, hxz = 0.0, hyy = 0.0, hyz = 0.0, hzz = 0.0;
                if (derivative_order >= 2) {
                    const double m4pi_f2 = -2.0 * AIM_TWO_PI * (-2.0 * ctr->p) * F0to2[2];
                    hxx = m4pi_f1 + m4pi_f2 * X_PC * X_PC;
                    hxy = m4pi_f2 * X_PC * Y_PC;
                    hxz = m4pi_f2 * X_PC * Z_PC;
                    hyy = m4pi_f1 + m4pi_f2 * Y_PC * Y_PC;
                    hyz = m4pi_f2 * Y_PC * Z_PC;
                    hzz = m4pi_f1 + m4pi_f2 * Z_PC * Z_PC;
                }
                if (derivative_order == 1 && !need_potential) {
                    for (int32_t im = 0; im < n_tot; ++im) {
                        const double w = hc[im];
                        ex_loc[im] += w * rex;
                        ey_loc[im] += w * rey;
                        ez_loc[im] += w * rez;
                    }
                } else {
                    for (int32_t im = 0; im < n_tot; ++im) {
                        const double w = hc[im];
                        p_loc[im]  += w * rp;
                        ex_loc[im] += w * rex;
                        ey_loc[im] += w * rey;
                        ez_loc[im] += w * rez;
                        if (derivative_order >= 2) {
                            hxx_loc[im] += w * hxx;
                            hxy_loc[im] += w * hxy;
                            hxz_loc[im] += w * hxz;
                            hyy_loc[im] += w * hyy;
                            hyz_loc[im] += w * hyz;
                            hzz_loc[im] += w * hzz;
                        }
                    }
                }
            } else {
                for (int32_t im = 0; im < n_tot; ++im) p_loc[im] += hc[im] * rp;
            }
            continue;
        }

        aim_hermite_coulomb_R0(Lc + deriv_add, ctr->p, X_PC, Y_PC, Z_PC, R0);
        if (derivative_order == 0) {
            for (int id0 = 0; id0 < ctr->n_tuv; ++id0) {
                const double rp = R0[id0];
                const double *row = hc + (aim_int)id0 * n_tot;
                for (int32_t im = 0; im < n_tot; ++im) {
                    p_loc[im] += row[im] * rp;
                }
            }
        } else if (derivative_order == 1 && !need_potential) {
            int id0 = 0;
            for (int deg = 0; deg <= Lc && id0 < ctr->n_tuv; ++deg) {
                const int d1 = (deg + 1) * (deg + 2) * (deg + 3) / 6;
                for (int rem = 0; rem <= deg && id0 < ctr->n_tuv; ++rem) {
                    const int r0 = rem * (rem + 1) / 2;
                    const int r1 = (rem + 1) * (rem + 2) / 2;
                    for (int v = 0; v <= rem && id0 < ctr->n_tuv; ++v, ++id0) {
                        const double rex = R0[d1 + r0 + v];
                        const double rey = R0[d1 + r1 + v];
                        const double rez = R0[d1 + r1 + v + 1];
                        const double *row = hc + (aim_int)id0 * n_tot;
                        for (int32_t im = 0; im < n_tot; ++im) {
                            const double w = row[im];
                            ex_loc[im] += w * rex;
                            ey_loc[im] += w * rey;
                            ez_loc[im] += w * rez;
                        }
                    }
                }
            }
        } else if (derivative_order == 1) {
            int id0 = 0;
            for (int deg = 0; deg <= Lc && id0 < ctr->n_tuv; ++deg) {
                const int d1 = (deg + 1) * (deg + 2) * (deg + 3) / 6;
                for (int rem = 0; rem <= deg && id0 < ctr->n_tuv; ++rem) {
                    const int r0 = rem * (rem + 1) / 2;
                    const int r1 = (rem + 1) * (rem + 2) / 2;
                    for (int v = 0; v <= rem && id0 < ctr->n_tuv; ++v, ++id0) {
                        const double rp = R0[id0];
                        const double rex = R0[d1 + r0 + v];
                        const double rey = R0[d1 + r1 + v];
                        const double rez = R0[d1 + r1 + v + 1];
                        const double *row = hc + (aim_int)id0 * n_tot;
                        for (int32_t im = 0; im < n_tot; ++im) {
                            const double w = row[im];
                            p_loc[im]  += w * rp;
                            ex_loc[im] += w * rex;
                            ey_loc[im] += w * rey;
                            ez_loc[im] += w * rez;
                        }
                    }
                }
            }
        } else {
            int id0 = 0;
            for (int deg = 0; deg <= Lc && id0 < ctr->n_tuv; ++deg) {
                const int d1 = (deg + 1) * (deg + 2) * (deg + 3) / 6;
                const int d2 = (deg + 2) * (deg + 3) * (deg + 4) / 6;
                for (int rem = 0; rem <= deg && id0 < ctr->n_tuv; ++rem) {
                    const int r0 = rem * (rem + 1) / 2;
                    const int r1 = (rem + 1) * (rem + 2) / 2;
                    const int r2 = (rem + 2) * (rem + 3) / 2;
                    for (int v = 0; v <= rem && id0 < ctr->n_tuv; ++v, ++id0) {
                        const double rp = R0[id0];
                        const double rex = R0[d1 + r0 + v];
                        const double rey = R0[d1 + r1 + v];
                        const double rez = R0[d1 + r1 + v + 1];
                        const double hxx = R0[d2 + r0 + v];
                        const double hxy = R0[d2 + r1 + v];
                        const double hxz = R0[d2 + r1 + v + 1];
                        const double hyy = R0[d2 + r2 + v];
                        const double hyz = R0[d2 + r2 + v + 1];
                        const double hzz = R0[d2 + r2 + v + 2];
                        const double *row = hc + (aim_int)id0 * n_tot;
                        for (int32_t im = 0; im < n_tot; ++im) {
                            const double w = row[im];
                            p_loc[im]   += w * rp;
                            ex_loc[im]  += w * rex;
                            ey_loc[im]  += w * rey;
                            ez_loc[im]  += w * rez;
                            hxx_loc[im] += w * hxx;
                            hxy_loc[im] += w * hxy;
                            hxz_loc[im] += w * hxz;
                            hyy_loc[im] += w * hyy;
                            hyz_loc[im] += w * hyz;
                            hzz_loc[im] += w * hzz;
                        }
                    }
                }
            }
        }
    }
    free(R0_heap);
    return AIM_OK;
}

static int32_t aim_eval_hermite_potentials_core(
    const aim_wfn *wfn,
    const double *pt,
    int derivative_order,
    int need_potential,
    double *mode_scratch)
{
    if (!wfn || wfn->n_xc_modes < 0 || wfn->n_hcenters < 0) return AIM_ERR_ARG;
    return aim_hermite_table_potentials(wfn->n_hcenters, wfn->hcenters, wfn->herm_coeffs, 1 + wfn->n_xc_modes, pt,
                                        derivative_order, need_potential, mode_scratch);
}

AIM_INTERNAL void aim_eval_maxwell_point(
    const aim_wfn *wfn,
    const double *pt,
    int32_t punctured_atom_A,
    double *mode_scratch,
    double *phi_tot_p,
    double *E_tot_p,
    double *phi_e_p,
    double *E_e_p,
    double *u_bie_p)
{
    if (wfn->ks_defined && wfn->ks_xc_only) {
        /* the view of aim_ks_basin_xc_energies: the energy density of the channel is the semilocal one alone, and the fields
         * of its other outputs are not part of it */
        if (phi_e_p) *phi_e_p = 0.0;
        if (E_e_p) E_e_p[0] = E_e_p[1] = E_e_p[2] = 0.0;
        if (phi_tot_p) *phi_tot_p = 0.0;
        if (E_tot_p) E_tot_p[0] = E_tot_p[1] = E_tot_p[2] = 0.0;
        if (u_bie_p) {
            double e_only = NAN;
            if (aim_ks_energy_density_point(wfn, pt, &e_only) != AIM_OK) e_only = NAN;
            *u_bie_p = e_only;
        }
        return;
    }
    int32_t n_tot = 1 + wfn->n_xc_modes;
    const int need_potential = (phi_tot_p != NULL || phi_e_p != NULL);
    aim_eval_hermite_potentials_core(wfn, pt, 1, need_potential, mode_scratch);
    double *p_loc  = mode_scratch + 0 * n_tot;
    double *ex_loc = mode_scratch + 1 * n_tot;
    double *ey_loc = mode_scratch + 2 * n_tot;
    double *ez_loc = mode_scratch + 3 * n_tot;

    double phi_e = -p_loc[0];
    double Ee_x = -ex_loc[0], Ee_y = -ey_loc[0], Ee_z = -ez_loc[0];
    double phi_nuc = 0.0, En_x = 0.0, En_y = 0.0, En_z = 0.0;
    double EA_x = 0.0, EA_y = 0.0, EA_z = 0.0;
    double Eother_x = 0.0, Eother_y = 0.0, Eother_z = 0.0;
    double sum_other_sq = 0.0;
    /* 2 sum_{k<l} E_k . E_l over the external point charges: the field-energy density of their repulsion, which the
     * Hamiltonian of the host does not contain (CONVENTIONS.md 4.2) */
    double Epc_x = 0.0, Epc_y = 0.0, Epc_z = 0.0, pc_cross = 0.0;

    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        double dx = pt[0] - wfn->atom_xyz[3 * c + 0];
        double dy = pt[1] - wfn->atom_xyz[3 * c + 1];
        double dz = pt[2] - wfn->atom_xyz[3 * c + 2];
        double r2 = dx * dx + dy * dy + dz * dz;
        double r = sqrt(r2);
        double inv_r3 = aim_wfn_nuclear_field_factor(wfn, c, r2, r);
        double ecx = dx * inv_r3, ecy = dy * inv_r3, ecz = dz * inv_r3;
        if (need_potential) phi_nuc += aim_wfn_nuclear_phi(wfn, c, r);
        En_x += ecx; En_y += ecy; En_z += ecz;
        if (aim_wfn_is_external_charge(wfn, c)) {
            pc_cross += 2.0 * (Epc_x * ecx + Epc_y * ecy + Epc_z * ecz);
            Epc_x += ecx; Epc_y += ecy; Epc_z += ecz;
        }
        if (c == punctured_atom_A) {
            EA_x = ecx; EA_y = ecy; EA_z = ecz;
        } else {
            Eother_x += ecx; Eother_y += ecy; Eother_z += ecz;
            sum_other_sq += ecx * ecx + ecy * ecy + ecz * ecz;
        }
    }

    if (phi_e_p) *phi_e_p = phi_e;
    if (E_e_p)   { E_e_p[0] = Ee_x; E_e_p[1] = Ee_y; E_e_p[2] = Ee_z; }
    if (phi_tot_p) *phi_tot_p = phi_nuc + phi_e;
    if (E_tot_p)   { E_tot_p[0] = En_x + Ee_x; E_tot_p[1] = En_y + Ee_y; E_tot_p[2] = En_z + Ee_z; }

    if (u_bie_p && punctured_atom_A >= -1 && punctured_atom_A < wfn->n_atoms) {
        double Ereg_x = Eother_x + Ee_x, Ereg_y = Eother_y + Ee_y, Ereg_z = Eother_z + Ee_z;
        double u_cl = 2.0 * (EA_x * Ereg_x + EA_y * Ereg_y + EA_z * Ereg_z)
                    + (Ereg_x * Ereg_x + Ereg_y * Ereg_y + Ereg_z * Ereg_z)
                    - sum_other_sq - pc_cross;
        double u_xc = 0.0;
        for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
            double exm = ex_loc[1 + im], eym = ey_loc[1 + im], ezm = ez_loc[1 + im];
            u_xc += wfn->xc_lambdas[im] * (exm * exm + eym * eym + ezm * ezm);
        }
        *u_bie_p = (u_cl + u_xc) / AIM_MAXWELL_ENERGY_DIV;
        if (wfn->ks_defined) {
            /* a Kohn-Sham model: the semilocal exchange-correlation energy density of the orbitals sits where it is
             * (CONVENTIONS.md 4.11.14); the exact-exchange part is the weight of the modes above */
            double e_xc = NAN;
            if (aim_ks_energy_density_point(wfn, pt, &e_xc) != AIM_OK) e_xc = NAN;
            *u_bie_p = wfn->ks_xc_only ? e_xc : *u_bie_p + e_xc;
        }
    } else if (u_bie_p) {
        *u_bie_p = 0.0;
    }
}

AIM_INTERNAL int32_t aim_eval_maxwell_bie_energy_point(
    const aim_wfn *wfn,
    const double pt[3],
    int32_t punctured_atom_A,
    double *mode_scratch,
    double *u_bie_out)
{
    if (!wfn || !pt || !mode_scratch || !u_bie_out || wfn->n_atoms < 0 || wfn->n_xc_modes < 0 ||
        wfn->n_hcenters < 0 || wfn->n_edf < 0 || !aim_all_finite(pt, 3) ||
        (wfn->n_atoms > 0 && (!wfn->atomic_Z || !wfn->atom_xyz)) ||
        (wfn->n_hcenters > 0 && (!wfn->hcenters || !wfn->herm_coeffs)) ||
        (wfn->n_xc_modes > 0 && !wfn->xc_lambdas) ||
        punctured_atom_A < -1 || punctured_atom_A >= wfn->n_atoms) return AIM_ERR_ARG;
    if (wfn->pair_unavailable) return AIM_ERR_UNSUPPORTED;
    if (wfn->wfx_is_spinor || wfn->herm_dirty || wfn->n_edf != 0 || wfn->xc_trunc_residual != 0.0 ||
        (wfn->nelec != 0.0 && wfn->n_hcenters == 0)) return AIM_ERR_UNSUPPORTED;
    if (wfn->n_xc_modes > INT32_MAX / 3 - 1) return AIM_ERR_RANGE;
    const size_t n_tot_size = (size_t)wfn->n_xc_modes + 1u;
    if (n_tot_size > SIZE_MAX / (4u * sizeof(double))) return AIM_ERR_RANGE;

    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        if (!isfinite(wfn->atomic_Z[c]) || !aim_all_finite(&wfn->atom_xyz[3u * (size_t)c], 3) ||
            !isfinite(aim_wfn_nuclear_zeta(wfn, c)) || aim_wfn_nuclear_zeta(wfn, c) < 0.0) return AIM_ERR_ARG;
    }
    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
        if (!isfinite(wfn->xc_lambdas[im])) return AIM_ERR_ARG;
    }

    if (wfn->ks_defined && wfn->ks_xc_only) {
        /* the view of aim_ks_basin_xc_energies: the energy density of the channel is the semilocal one alone, so the
         * field is not evaluated */
        double e_only = NAN;
        const int32_t orc = aim_ks_energy_density_point(wfn, pt, &e_only);
        if (orc != AIM_OK) return orc;
        if (!isfinite(e_only)) return AIM_ERR_RANGE;
        *u_bie_out = e_only;
        return AIM_OK;
    }

    const int32_t rc = aim_eval_hermite_potentials_core(wfn, pt, 1, 0, mode_scratch);
    if (rc != AIM_OK) return rc;
    if (!aim_all_finite(mode_scratch, 4u * n_tot_size)) return AIM_ERR_RANGE;

    const int32_t n_tot = 1 + wfn->n_xc_modes;
    const double *ex_loc = mode_scratch + n_tot;
    const double *ey_loc = mode_scratch + 2 * n_tot;
    const double *ez_loc = mode_scratch + 3 * n_tot;
    const double E_e[3] = {-ex_loc[0], -ey_loc[0], -ez_loc[0]};
    double E_A[3] = {0.0, 0.0, 0.0};
    double E_other[3] = {0.0, 0.0, 0.0};
    double sum_other_sq = 0.0;
    double ext_x = 0.0, ext_y = 0.0, ext_z = 0.0, ext_pair_cross = 0.0;

    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        const double dx = pt[0] - wfn->atom_xyz[3u * (size_t)c + 0u];
        const double dy = pt[1] - wfn->atom_xyz[3u * (size_t)c + 1u];
        const double dz = pt[2] - wfn->atom_xyz[3u * (size_t)c + 2u];
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (!isfinite(r2)) return AIM_ERR_RANGE;
        const double r = sqrt(r2);
        if (r2 == 0.0 && wfn->atomic_Z[c] != 0.0 && aim_wfn_nuclear_zeta(wfn, c) == 0.0) {
            return AIM_ERR_RANGE; /* a point-charge centre has no pointwise field-energy value */
        }
        const double inv_r3 = aim_wfn_nuclear_field_factor(wfn, c, r2, r);
        const double ec[3] = {dx * inv_r3, dy * inv_r3, dz * inv_r3};
        if (!aim_all_finite(ec, 3)) return AIM_ERR_RANGE;
        if (c == punctured_atom_A) {
            memcpy(E_A, ec, sizeof(E_A));
        } else {
            for (int32_t k = 0; k < 3; ++k) E_other[k] += ec[k];
            sum_other_sq += ec[0] * ec[0] + ec[1] * ec[1] + ec[2] * ec[2];
        }
        if (aim_wfn_is_external_charge(wfn, c)) {
            ext_pair_cross += 2.0 * (ext_x * ec[0] + ext_y * ec[1] + ext_z * ec[2]);
            ext_x += ec[0]; ext_y += ec[1]; ext_z += ec[2];
        }
    }

    double E_reg[3];
    for (int32_t k = 0; k < 3; ++k) E_reg[k] = E_other[k] + E_e[k];
    const double u_cl = 2.0 * (E_A[0] * E_reg[0] + E_A[1] * E_reg[1] + E_A[2] * E_reg[2])
                      + E_reg[0] * E_reg[0] + E_reg[1] * E_reg[1] + E_reg[2] * E_reg[2]
                      - sum_other_sq - ext_pair_cross;
    double u_xc = 0.0;
    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
        const double exm = ex_loc[1 + im], eym = ey_loc[1 + im], ezm = ez_loc[1 + im];
        u_xc += wfn->xc_lambdas[im] * (exm * exm + eym * eym + ezm * ezm);
    }
    double value = (u_cl + u_xc) / AIM_MAXWELL_ENERGY_DIV;
    if (wfn->ks_defined) {
        double e_xc = NAN;
        const int32_t xrc = aim_ks_energy_density_point(wfn, pt, &e_xc);
        if (xrc != AIM_OK) return xrc;
        value += e_xc; /* the semilocal exchange-correlation energy density of a Kohn-Sham model (CONVENTIONS.md 4.11.14) */
    }
    if (!isfinite(value)) return AIM_ERR_RANGE;
    *u_bie_out = value;
    return AIM_OK;
}

AIM_INTERNAL AIM_MAYBE_UNUSED double aim_bie_signed_ownership_delta(
    double signed_vne_electron, double signed_vne_nuclear)
{
    return 0.5 * (signed_vne_electron - signed_vne_nuclear);
}

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eval_maxwell_green_flux_point(
    const aim_wfn *wfn,
    const double pt[3],
    double *mode_scratch,
    double flux_out[3])
{
    if (!wfn || !pt || !mode_scratch || !flux_out || wfn->n_atoms < 0 || wfn->n_xc_modes < 0 ||
        wfn->n_hcenters < 0 || !aim_all_finite(pt, 3) ||
        (wfn->n_atoms > 0 && (!wfn->atomic_Z || !wfn->atom_xyz)) ||
        (wfn->n_hcenters > 0 && (!wfn->hcenters || !wfn->herm_coeffs)) ||
        (wfn->n_xc_modes > 0 && !wfn->xc_lambdas)) return AIM_ERR_ARG;
    if (wfn->n_xc_modes > INT32_MAX / 3 - 1) return AIM_ERR_RANGE;

    const size_t n_tot_size = (size_t)wfn->n_xc_modes + 1u;
    if (n_tot_size > SIZE_MAX / (4u * sizeof(double))) return AIM_ERR_RANGE;
    const size_t n_scratch = 4u * n_tot_size;
    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        if (!isfinite(wfn->atomic_Z[c]) || !aim_all_finite(&wfn->atom_xyz[3 * (size_t)c], 3) ||
            !isfinite(aim_wfn_nuclear_zeta(wfn, c)) || aim_wfn_nuclear_zeta(wfn, c) < 0.0) return AIM_ERR_ARG;
    }
    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
        if (!isfinite(wfn->xc_lambdas[im])) return AIM_ERR_ARG;
    }

    int32_t rc = aim_eval_hermite_potentials_core(wfn, pt, 1, 1, mode_scratch);
    if (rc != AIM_OK) return rc;
    for (size_t k = 0; k < n_scratch; ++k) {
        if (!isfinite(mode_scratch[k])) return AIM_ERR_RANGE;
    }

    const int32_t n_tot = 1 + wfn->n_xc_modes;
    const double *p_loc = mode_scratch;
    const double *ex_loc = mode_scratch + n_tot;
    const double *ey_loc = mode_scratch + 2 * n_tot;
    const double *ez_loc = mode_scratch + 3 * n_tot;
    const double phi_e = -p_loc[0];
    const double E_e[3] = {-ex_loc[0], -ey_loc[0], -ez_loc[0]};

    double phi_nuc = 0.0;
    double E_nuc[3] = {0.0, 0.0, 0.0};
    double source_pair_cross[3] = {0.0, 0.0, 0.0};
    double phi_external = 0.0;
    double E_external[3] = {0.0, 0.0, 0.0};
    double external_pair_cross[3] = {0.0, 0.0, 0.0};
    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        const double dx = pt[0] - wfn->atom_xyz[3 * c + 0];
        const double dy = pt[1] - wfn->atom_xyz[3 * c + 1];
        const double dz = pt[2] - wfn->atom_xyz[3 * c + 2];
        const double r2 = dx * dx + dy * dy + dz * dz;
        const double r = sqrt(r2);
        if (wfn->atomic_Z[c] != 0.0 && aim_wfn_nuclear_zeta(wfn, c) == 0.0 && r <= 1e-15)
            return AIM_ERR_RANGE;
        const double factor = aim_wfn_nuclear_field_factor(wfn, c, r2, r);
        const double ec[3] = {dx * factor, dy * factor, dz * factor};
        const double phi_c = aim_wfn_nuclear_phi(wfn, c, r);
        for (int k = 0; k < 3; ++k) {
            source_pair_cross[k] += phi_c * E_nuc[k] + phi_nuc * ec[k];
        }
        if (aim_wfn_is_external_charge(wfn, c)) {
            for (int k = 0; k < 3; ++k) {
                external_pair_cross[k] += phi_c * E_external[k] + phi_external * ec[k];
            }
            phi_external += phi_c;
            for (int k = 0; k < 3; ++k) {
                E_external[k] += ec[k];
            }
        }
        phi_nuc += phi_c;
        for (int k = 0; k < 3; ++k) E_nuc[k] += ec[k];
    }

    double mode_flux[3] = {0.0, 0.0, 0.0};
    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
        const double scale = wfn->xc_lambdas[im] * p_loc[1 + im];
        mode_flux[0] += scale * ex_loc[1 + im];
        mode_flux[1] += scale * ey_loc[1 + im];
        mode_flux[2] += scale * ez_loc[1 + im];
    }

    double flux_local[3];
    for (int k = 0; k < 3; ++k) {
        flux_local[k] = phi_e * E_e[k] + phi_e * E_nuc[k] + phi_nuc * E_e[k] +
                        source_pair_cross[k] - external_pair_cross[k] + mode_flux[k];
        if (!isfinite(flux_local[k])) return AIM_ERR_RANGE;
    }
    memcpy(flux_out, flux_local, sizeof(flux_local));
    return AIM_OK;
}

#ifdef AIM_HAVE_HDF5
/* The single-term jet of one Cartesian factor: only the HDF5 jets below use it, so it is defined with them (a file-scope
 * static that no function of the build calls is an error under clang -Wunused-function, as in the macOS hosted bundle) */
static inline void aim_monom_jet1d(int k, double a, double x, int32_t order, double out[3])
{
    double e = exp(-a * x * x);
    if (e == 0.0) {
        out[0] = 0.0;
        if (order >= 1) out[1] = 0.0;
        if (order >= 2) out[2] = 0.0;
        return;
    }
    double xk = aim_pow_int_exact(x, k);
    out[0] = xk * e;
    if (order >= 1) {
        double km1 = (k == 0) ? 0.0 : ((double)k * aim_pow_int_exact(x, k - 1));
        out[1] = (km1 - 2.0 * a * x * xk) * e;
    }
    if (order >= 2) {
        double km2 = (k <= 1) ? 0.0 : ((double)(k * (k - 1)) * aim_pow_int_exact(x, k - 2));
        out[2] = (km2 - 2.0 * a * (double)(2 * k + 1) * xk + 4.0 * a * a * x * x * xk) * e;
    }
}

static int32_t aim_collect_nz_ao(
    const double *chi, int32_t nao, int32_t stack_buf[512], int32_t **heap_out, double *max_chi2_out)
{
    int32_t *nz = stack_buf;
    int32_t *heap = NULL;
    if (nao > 512) {
        heap = (int32_t *)malloc((size_t)nao * sizeof(int32_t));
        if (heap) nz = heap;
    }
    int32_t nnz = 0;
    double mc2 = 0.0;
    if (nz) {
        for (int32_t mu = 0; mu < nao; ++mu) {
            double c = chi[mu];
            double ac = fabs(c);
            if (ac > 1e-18) {
                if (nnz < nao && (heap || nnz < 512)) nz[nnz++] = mu;
                double c2 = c * c;
                if (c2 > mc2) mc2 = c2;
            }
        }
    }
    if (max_chi2_out) *max_chi2_out = mc2;
    *heap_out = heap;
    return nnz;
}

static double aim_eval_rho_from_chi_nz(
    const aim_wfn *wfn, const double *chi, const int32_t *nz, int32_t nnz)
{
    const int32_t nao = wfn->nao;
    double rho = 0.0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        const double occ = wfn->no_occ[i];
        if (occ == 0.0) continue;
        const double *cr = wfn->no_C + (size_t)i * (size_t)nao;
        double psi_r = 0.0;
        for (int32_t k = 0; k < nnz; ++k) {
            int32_t mu = nz[k];
            psi_r += cr[mu] * chi[mu];
        }
        double d2 = psi_r * psi_r;
        if (wfn->mo_C_im) {
            const double *ci = wfn->mo_C_im + (size_t)i * (size_t)nao;
            double psi_i = 0.0;
            for (int32_t k = 0; k < nnz; ++k) {
                int32_t mu = nz[k];
                psi_i += ci[mu] * chi[mu];
            }
            d2 += psi_i * psi_i;
        }
        rho += occ * d2;
    }
    return rho;
}

/* Evaluate exchange-correlation contribution sum_m 0.5 * lambda_m * rho_m * phi_m using
 * stored rank-1 orbital projections when available, falling back to dense M only per active mode. */
static double aim_eval_xc_r1_or_dense_vxc(
    const aim_wfn *wfn,
    const double *chi,
    const int32_t *nz,
    int32_t nnz,
    const double *p_loc,
    const double *ex_loc,
    const double *ey_loc,
    const double *ez_loc,
    double dx,
    double dy,
    double dz)
{
    if (!wfn || wfn->n_xc_modes <= 0) return 0.0;
    const int32_t nao = wfn->nao;
    const int use_r1 = (wfn->n_xc_r1_vecs > 0 && wfn->xc_r1_vecs &&
                        wfn->xc_r1_mode_a && wfn->xc_r1_mode_b);
    double vr_stack[256];
    double *vr_heap = NULL;
    double *vr = NULL;
    if (use_r1) {
        vr = (wfn->n_xc_r1_vecs <= 256)
            ? vr_stack
            : (vr_heap = (double *)calloc((size_t)wfn->n_xc_r1_vecs, sizeof(double)));
        if (vr) {
            for (int32_t k = 0; k < wfn->n_xc_r1_vecs; ++k) {
                const double *vk = wfn->xc_r1_vecs + (size_t)k * (size_t)nao;
                double acc = 0.0;
                for (int32_t q = 0; q < nnz; ++q) {
                    int32_t mu = nz[q];
                    acc += vk[mu] * chi[mu];
                }
                vr[k] = acc;
            }
        }
    }

    if (use_r1 && !vr) return NAN; /* the factorized modes cannot be evaluated without their projections */
    double v_xc = 0.0;
    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
        double rho_m = 0.0;
        if (vr && wfn->xc_r1_mode_a[im] >= 0 && wfn->xc_r1_mode_b[im] >= 0) {
            int32_t ia = wfn->xc_r1_mode_a[im];
            int32_t ib = wfn->xc_r1_mode_b[im];
            double fac = (ia == ib) ? 1.0 : 1.41421356237309504880;
            rho_m = fac * vr[ia] * vr[ib];
        } else {
            const double *M = wfn->xc_ao_mats + (size_t)im * (size_t)nao * (size_t)nao;
            for (int32_t a = 0; a < nnz; ++a) {
                int32_t mu = nz[a];
                double tmp = 0.0;
                const double *row = M + (size_t)mu * (size_t)nao;
                for (int32_t b = 0; b < nnz; ++b) {
                    int32_t nu = nz[b];
                    tmp += row[nu] * chi[nu];
                }
                rho_m += chi[mu] * tmp;
            }
        }
        double phi_m = p_loc[1 + im];
        if (ex_loc && ey_loc && ez_loc) {
            phi_m -= (ex_loc[1 + im] * dx + ey_loc[1 + im] * dy + ez_loc[1 + im] * dz);
        }
        v_xc += 0.5 * wfn->xc_lambdas[im] * rho_m * phi_m;
    }
    free(vr_heap);
    return v_xc;
}

AIM_INTERNAL void aim_eval_wfn_bie_potentials_point(
    const aim_wfn *wfn,
    const double *pt,
    double *ao_and_mode_scratch,
    double *rho_out,
    double *vne_out,
    double *vh_out,
    double *vxc_out)
{
    const int32_t nao = wfn->nao;
    double *chi = ao_and_mode_scratch;
    double *p_loc = ao_and_mode_scratch + (size_t)nao;
    aim_eval_ao_jet(wfn, pt, 0, chi);

    int32_t nz_stack[512];
    int32_t *nz_heap = NULL;
    int32_t nnz = aim_collect_nz_ao(chi, nao, nz_stack, &nz_heap, NULL);
    const int32_t *nz = nz_heap ? nz_heap : nz_stack;
    if (nnz == 0 && !(wfn->n_edf > 0 && wfn->edf_terms)) {
        free(nz_heap);
        if (rho_out) *rho_out = 0.0;
        if (vne_out) *vne_out = 0.0;
        if (vh_out)  *vh_out  = 0.0;
        if (vxc_out) *vxc_out = 0.0;
        return;
    }

    (void)aim_eval_hermite_potentials_core(wfn, pt, 0, 1, p_loc);
    double rho = 0.0;
    double phi_nuc = 0.0;
    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        double dx = pt[0] - wfn->atom_xyz[3 * c + 0];
        double dy = pt[1] - wfn->atom_xyz[3 * c + 1];
        double dz = pt[2] - wfn->atom_xyz[3 * c + 2];
        double r = sqrt(dx * dx + dy * dy + dz * dz);
        phi_nuc += aim_wfn_nuclear_phi(wfn, c, r);
    }

    double v_xc = 0.0;
    if (nnz > 0 && wfn->xc_is_det_exchange && wfn->xc_det_mode_a && wfn->xc_det_mode_b && wfn->n_no > 0) {
        double pr_stack[256], pi_stack[256];
        double *pr_heap = (wfn->n_no > 256) ? (double *)calloc((size_t)wfn->n_no, sizeof(double)) : NULL;
        double *pi_heap = (wfn->mo_C_im && wfn->n_no > 256)
            ? (double *)calloc((size_t)wfn->n_no, sizeof(double)) : NULL;
        double *pr = pr_heap ? pr_heap : pr_stack;
        double *pi = pi_heap ? pi_heap : pi_stack;
        if (wfn->n_no <= 256 || (pr_heap && (!wfn->mo_C_im || pi_heap))) {
            for (int32_t i = 0; i < wfn->n_no; ++i) {
                const double occ = wfn->no_occ[i];
                if (occ == 0.0) {
                    pr[i] = 0.0;
                    if (wfn->mo_C_im) pi[i] = 0.0;
                    continue;
                }
                const double *cr = wfn->no_C + (size_t)i * (size_t)nao;
                double psi_r = 0.0;
                for (int32_t k = 0; k < nnz; ++k) {
                    int32_t mu = nz[k];
                    psi_r += cr[mu] * chi[mu];
                }
                pr[i] = psi_r;
                double d2 = psi_r * psi_r;
                if (wfn->mo_C_im) {
                    const double *ci = wfn->mo_C_im + (size_t)i * (size_t)nao;
                    double psi_i = 0.0;
                    for (int32_t k = 0; k < nnz; ++k) {
                        int32_t mu = nz[k];
                        psi_i += ci[mu] * chi[mu];
                    }
                    pi[i] = psi_i;
                    d2 += psi_i * psi_i;
                }
                rho += occ * d2;
            }
            for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
                int32_t ia = wfn->xc_det_mode_a[im];
                int32_t ib = wfn->xc_det_mode_b[im];
                if (ia < 0 || ib < 0) continue;
                double fac = (ia == ib) ? 1.0 : 1.41421356237309504880;
                double rho_m = fac * (pr[ia] * pr[ib] + (wfn->mo_C_im ? pi[ia] * pi[ib] : 0.0));
                v_xc += 0.5 * wfn->xc_lambdas[im] * rho_m * p_loc[1 + im];
            }
        } else {
            rho = aim_eval_rho_from_chi_nz(wfn, chi, nz, nnz);
            v_xc = aim_eval_xc_r1_or_dense_vxc(wfn, chi, nz, nnz, p_loc, NULL, NULL, NULL, 0.0, 0.0, 0.0);
        }
        free(pr_heap);
        free(pi_heap);
    } else if (nnz > 0) {
        rho = aim_eval_rho_from_chi_nz(wfn, chi, nz, nnz);
        v_xc = aim_eval_xc_r1_or_dense_vxc(wfn, chi, nz, nnz, p_loc, NULL, NULL, NULL, 0.0, 0.0, 0.0);
    }
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        double jx[3], jy[3], jz[3];
        for (int32_t k = 0; k < wfn->n_edf; ++k) {
            const aim_edf_term *et = &wfn->edf_terms[k];
            double dx = pt[0] - et->center[0];
            double dy = pt[1] - et->center[1];
            double dz = pt[2] - et->center[2];
            if (et->alpha * (dx * dx + dy * dy + dz * dz) > 60.0) continue;
            aim_monom_jet1d(et->exp_xyz[0], et->alpha, dx, 0, jx);
            aim_monom_jet1d(et->exp_xyz[1], et->alpha, dy, 0, jy);
            aim_monom_jet1d(et->exp_xyz[2], et->alpha, dz, 0, jz);
            rho += et->coeff * jx[0] * jy[0] * jz[0];
        }
    }

    free(nz_heap);
    if (rho_out) *rho_out = rho;
    if (vne_out) *vne_out = -rho * phi_nuc;
    if (vh_out)  *vh_out  = 0.5 * rho * p_loc[0];
    if (vxc_out) *vxc_out = v_xc;
}

AIM_INTERNAL void aim_eval_wfn_bie_rho_vne_point(
    const aim_wfn *wfn,
    const double pt[3],
    double *ao_scratch,
    double *rho_out,
    double *vne_out,
    double *max_chi2_out)
{
    const int32_t nao = wfn->nao;
    aim_eval_ao_jet(wfn, pt, 0, ao_scratch);
    int32_t nz_stack[512];
    int32_t *nz_heap = NULL;
    double mc2 = 0.0;
    int32_t nnz = aim_collect_nz_ao(ao_scratch, nao, nz_stack, &nz_heap, &mc2);
    const int32_t *nz = nz_heap ? nz_heap : nz_stack;
    if (nnz == 0 && !(wfn->n_edf > 0 && wfn->edf_terms)) {
        free(nz_heap);
        if (rho_out) *rho_out = 0.0;
        if (vne_out) *vne_out = 0.0;
        if (max_chi2_out) *max_chi2_out = 0.0;
        return;
    }
    double rho = (nnz > 0) ? aim_eval_rho_from_chi_nz(wfn, ao_scratch, nz, nnz) : 0.0;
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        double jx[3], jy[3], jz[3];
        for (int32_t k = 0; k < wfn->n_edf; ++k) {
            const aim_edf_term *et = &wfn->edf_terms[k];
            double dx = pt[0] - et->center[0];
            double dy = pt[1] - et->center[1];
            double dz = pt[2] - et->center[2];
            if (et->alpha * (dx * dx + dy * dy + dz * dz) > 60.0) continue;
            aim_monom_jet1d(et->exp_xyz[0], et->alpha, dx, 0, jx);
            aim_monom_jet1d(et->exp_xyz[1], et->alpha, dy, 0, jy);
            aim_monom_jet1d(et->exp_xyz[2], et->alpha, dz, 0, jz);
            rho += et->coeff * jx[0] * jy[0] * jz[0];
        }
    }
    free(nz_heap);
    double phi_nuc = 0.0;
    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        double dx = pt[0] - wfn->atom_xyz[3 * c + 0];
        double dy = pt[1] - wfn->atom_xyz[3 * c + 1];
        double dz = pt[2] - wfn->atom_xyz[3 * c + 2];
        double r = sqrt(dx * dx + dy * dy + dz * dz);
        phi_nuc += aim_wfn_nuclear_phi(wfn, c, r);
    }
    if (rho_out) *rho_out = rho;
    if (vne_out) *vne_out = -rho * phi_nuc;
    if (max_chi2_out) *max_chi2_out = mc2;
}

AIM_INTERNAL int32_t aim_eval_wfn_hermite_potentials_jet2(
    const aim_wfn *wfn, const double pt[3], double *mode_pot_field_hessian10)
{
    return aim_eval_hermite_potentials_core(wfn, pt, 2, 1, mode_pot_field_hessian10);
}

static double aim_eval_jet2_scalar(const double *jet, int32_t n_tot, int32_t mode,
                                   double dx, double dy, double dz)
{
    const double *p = jet;
    const double *ex = jet + n_tot;
    const double *ey = jet + 2 * n_tot;
    const double *ez = jet + 3 * n_tot;
    const double *hxx = jet + 4 * n_tot;
    const double *hxy = jet + 5 * n_tot;
    const double *hxz = jet + 6 * n_tot;
    const double *hyy = jet + 7 * n_tot;
    const double *hyz = jet + 8 * n_tot;
    const double *hzz = jet + 9 * n_tot;
    return p[mode] - ex[mode] * dx - ey[mode] * dy - ez[mode] * dz +
           0.5 * (hxx[mode] * dx * dx + 2.0 * hxy[mode] * dx * dy +
                  2.0 * hxz[mode] * dx * dz + hyy[mode] * dy * dy +
                  2.0 * hyz[mode] * dy * dz + hzz[mode] * dz * dz);
}

/* The quadratic large-grid contraction supplies an index buffer so this
 * point kernel has no per-sample allocation and cannot silently truncate a
 * large AO list after an allocation failure. */
AIM_INTERNAL int32_t aim_eval_wfn_bie_vee_from_jet2_pair_point(
    const aim_wfn *wfn, const double pt[3],
    const double coarse_center[3], const double *coarse_jet,
    const double fine_center[3], const double *fine_jet,
    double rho_pt, double *ao_mode_scratch, int32_t *ao_indices_scratch,
    double *vh_coarse_out, double *vxc_coarse_out,
    double *vh_fine_out, double *vxc_fine_out)
{
    if (!wfn || !pt || !coarse_center || !coarse_jet || !fine_center || !fine_jet ||
        !ao_mode_scratch || !ao_indices_scratch || wfn->nao <= 0 || wfn->n_xc_modes < 0 ||
        !isfinite(rho_pt)) return AIM_ERR_ARG;
    const int32_t nao = wfn->nao;
    const int32_t n_modes = wfn->n_xc_modes;
    if (n_modes > INT32_MAX - 1 || (n_modes > 0 && !wfn->xc_lambdas)) return AIM_ERR_PARSE;
    const int32_t n_tot = 1 + n_modes;
    double *chi = ao_mode_scratch;
    double *rho_modes = ao_mode_scratch + nao;
    double *mo_re = rho_modes + n_modes;
    double *mo_im = mo_re + wfn->n_no;
    double dc[3] = {pt[0] - coarse_center[0], pt[1] - coarse_center[1], pt[2] - coarse_center[2]};
    double df[3] = {pt[0] - fine_center[0], pt[1] - fine_center[1], pt[2] - fine_center[2]};
    double vh_c = 0.5 * rho_pt * aim_eval_jet2_scalar(coarse_jet, n_tot, 0, dc[0], dc[1], dc[2]);
    double vh_f = 0.5 * rho_pt * aim_eval_jet2_scalar(fine_jet, n_tot, 0, df[0], df[1], df[2]);
    double vxc_c = 0.0, vxc_f = 0.0;

    if (n_modes > 0) {
        int32_t rc = aim_eval_ao_jet(wfn, pt, 0, chi);
        if (rc != AIM_OK) return rc;
        int32_t nnz = 0;
        for (int32_t mu = 0; mu < nao; ++mu) {
            if (fabs(chi[mu]) > 1e-18) ao_indices_scratch[nnz++] = mu;
        }
        memset(rho_modes, 0, (size_t)n_modes * sizeof(double));
        if (nnz > 0 && wfn->xc_is_det_exchange && wfn->xc_det_mode_a &&
            wfn->xc_det_mode_b && wfn->n_no > 0 && wfn->no_C) {
            for (int32_t i = 0; i < wfn->n_no; ++i) {
                double re = 0.0, im = 0.0;
                const double *cr = wfn->no_C + (size_t)i * (size_t)nao;
                for (int32_t k = 0; k < nnz; ++k) re += cr[ao_indices_scratch[k]] * chi[ao_indices_scratch[k]];
                mo_re[i] = re;
                if (wfn->mo_C_im) {
                    const double *ci = wfn->mo_C_im + (size_t)i * (size_t)nao;
                    for (int32_t k = 0; k < nnz; ++k) im += ci[ao_indices_scratch[k]] * chi[ao_indices_scratch[k]];
                }
                mo_im[i] = im;
            }
            for (int32_t imode = 0; imode < n_modes; ++imode) {
                int32_t ia = wfn->xc_det_mode_a[imode], ib = wfn->xc_det_mode_b[imode];
                if (ia < 0 || ib < 0 || ia >= wfn->n_no || ib >= wfn->n_no) return AIM_ERR_PARSE;
                double fac = (ia == ib) ? 1.0 : 1.41421356237309504880;
                rho_modes[imode] = fac * (mo_re[ia] * mo_re[ib] + mo_im[ia] * mo_im[ib]);
            }
        } else if (nnz > 0) {
            for (int32_t imode = 0; imode < n_modes; ++imode) {
                const double *va, *vb;
                double fac;
                if (!wfn->xc_ao_mats && aim_wfn_xc_mode_r1(wfn, imode, &va, &vb, &fac)) {
                    double pa = 0.0, pb = 0.0;
                    for (int32_t a = 0; a < nnz; ++a) {
                        int32_t mu = ao_indices_scratch[a];
                        pa += va[mu] * chi[mu];
                        pb += vb[mu] * chi[mu];
                    }
                    rho_modes[imode] = fac * pa * pb;
                    continue;
                }
                if (!wfn->xc_ao_mats) return AIM_ERR_UNSUPPORTED;
                const double *M = wfn->xc_ao_mats + (size_t)imode * (size_t)nao * (size_t)nao;
                double value = 0.0;
                for (int32_t a = 0; a < nnz; ++a) {
                    int32_t mu = ao_indices_scratch[a];
                    const double *row = M + (size_t)mu * (size_t)nao;
                    double tmp = 0.0;
                    for (int32_t b = 0; b < nnz; ++b) {
                        int32_t nu = ao_indices_scratch[b];
                        tmp += row[nu] * chi[nu];
                    }
                    value += chi[mu] * tmp;
                }
                rho_modes[imode] = value;
            }
        }
        for (int32_t imode = 0; imode < n_modes; ++imode) {
            double factor = 0.5 * wfn->xc_lambdas[imode] * rho_modes[imode];
            vxc_c += factor * aim_eval_jet2_scalar(coarse_jet, n_tot, 1 + imode, dc[0], dc[1], dc[2]);
            vxc_f += factor * aim_eval_jet2_scalar(fine_jet, n_tot, 1 + imode, df[0], df[1], df[2]);
        }
    }
    if (vh_coarse_out) *vh_coarse_out = vh_c;
    if (vxc_coarse_out) *vxc_coarse_out = vxc_c;
    if (vh_fine_out) *vh_fine_out = vh_f;
    if (vxc_fine_out) *vxc_fine_out = vxc_f;
    if (!isfinite(vh_c) || !isfinite(vh_f) || !isfinite(vxc_c) || !isfinite(vxc_f)) return AIM_ERR_RANGE;
    return AIM_OK;
}
#endif

typedef struct aim_maxwell_job {
    const aim_wfn *wfn;
    const double    *xyz_pts;
    int32_t          atom_A;
    double          *phi_tot_out;
    double          *E_tot_out;
    double          *phi_e_out;
    double          *E_e_out;
    double          *u_bie_out;
    void          *(*alloc)(size_t);
    unsigned char   *failed;
} aim_maxwell_job;

static void aim_maxwell_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_maxwell_job *jb = (aim_maxwell_job *)arg;
    size_t modes = jb->wfn->n_xc_modes > 0 ? (size_t)jb->wfn->n_xc_modes : 0u;
    double *mscratch = modes > SIZE_MAX / 4u - 1u ? NULL : aim_batch_scratch(jb->alloc, 4u * (1u + modes));
    if (!mscratch) {
        memset(jb->failed + begin, 1, (size_t)(end - begin));
        return;
    }
    for (aim_int i = begin; i < end; ++i) {
        aim_eval_maxwell_point(
            jb->wfn, jb->xyz_pts + 3 * i, jb->atom_A,
            mscratch,
            jb->phi_tot_out ? &jb->phi_tot_out[i] : NULL,
            jb->E_tot_out   ? &jb->E_tot_out[3 * i] : NULL,
            jb->phi_e_out   ? &jb->phi_e_out[i] : NULL,
            jb->E_e_out     ? &jb->E_e_out[3 * i] : NULL,
            jb->u_bie_out   ? &jb->u_bie_out[i] : NULL);
    }
    free(mscratch);
}

int32_t aim_eval_maxwell_fields_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t punctured_atom_A,
    double *phi_tot_out,
    double *E_tot_out,
    double *phi_e_out,
    double *E_e_out,
    double *u_bie_A_out)
{
    if (!wfn || n_pts < 0 || (n_pts > 0 && !xyz_pts)) return AIM_ERR_ARG;
    if (u_bie_A_out) {
        if (punctured_atom_A < -1 || punctured_atom_A >= wfn->n_atoms) return AIM_ERR_ARG;
        if (wfn->pair_unavailable) return AIM_ERR_UNSUPPORTED;
    }
    if (n_pts == 0) return AIM_OK;
    /* the Hermite tables of the density are those of real Gaussian pair products; the density of London orbitals is not */
    if (aim_wfn_london_active(wfn)) {
        aim_error_detail_set("London (GIAO) orbitals in a magnetic field: the Maxwell fields of the density are built from "
                             "real Gaussian pair products and are not evaluated");
        return AIM_ERR_UNSUPPORTED;
    }
    unsigned char *failed = aim_batch_failed_new(n_pts);
    if (!failed) return AIM_ERR_NOMEM;
    aim_maxwell_job jb;
    memset(&jb, 0, sizeof(jb));
    jb.wfn = wfn;
    jb.xyz_pts = xyz_pts;
    jb.atom_A = punctured_atom_A;
    jb.phi_tot_out = phi_tot_out;
    jb.E_tot_out = E_tot_out;
    jb.phi_e_out = phi_e_out;
    jb.E_e_out = E_e_out;
    jb.u_bie_out = u_bie_A_out;
    jb.alloc = ctx ? ctx->scratch_alloc : NULL;
    jb.failed = failed;

    aim_parallel_for(ctx, n_pts, aim_maxwell_worker, &jb);
    return aim_batch_failed_status(failed, n_pts);
}

