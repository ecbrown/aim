/*
 * aim_jet_maxwell.c — AO/Density Jets, Small Linear Algebra, Bond Paths & Punctured-Maxwell Evaluators
 *
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

/* -------------------------------------------------------------------------
 * 4. Analytic Density, Gradient, Hessian, Kinetic (G, K), & <EDF> Jets
 * ------------------------------------------------------------------------- */

static inline void aim_monom_jet1d(int k, double a, double x, int32_t order, double out[3])
{
    double e = exp(-a * x * x);
    double xk = (k == 0) ? 1.0 : pow(x, (double)k);
    out[0] = xk * e;
    if (order >= 1) {
        double km1 = (k == 0) ? 0.0 : ((k == 1) ? 1.0 : (double)k * pow(x, (double)(k - 1)));
        out[1] = (km1 - 2.0 * a * x * xk) * e;
    }
    if (order >= 2) {
        double km2 = (k <= 1) ? 0.0 : ((k == 2) ? 2.0 : (double)(k * (k - 1)) * pow(x, (double)(k - 2)));
        out[2] = (km2 - 2.0 * a * (double)(2 * k + 1) * xk + 4.0 * a * a * x * x * xk) * e;
    }
}

#define AIM_JET_SHARED_KMAX 15 /* highest Cartesian exponent whose powers a shell shares; higher ones are recomputed */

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
        aim_monom_jet1d(k, a, xs, order, out);
        return;
    }
    while (*npw < k) {
        ++*npw;
        pw[*npw] = pow(xs, (double)*npw);
    }
    aim_monom_jet1d_shared(k, a, xs, ex, pw, order, out);
}

static inline void aim_eval_ao_jet_order(
    const aim_wfn *wfn, const double *xyz, int32_t deriv_order, double *ao_out)
{
    int32_t nao = wfn->nao;
    int n_comp = (deriv_order == 0) ? 1 : ((deriv_order == 1) ? 4 : 10);
    memset(ao_out, 0, (size_t)(n_comp * nao) * sizeof(double));

    double jx[3] = {0.0}, jy[3] = {0.0}, jz[3] = {0.0};
    /* Consecutive primitives with the bit-identical centre and exponent (the components of a shell) share the
     * exponentials and powers that aim_monom_jet1d would compute for each of them. */
    double key[4] = {0.0}, xs[3] = {0.0}, ex[3] = {0.0}, pw[3][AIM_JET_SHARED_KMAX + 1];
    int npw[3] = {0, 0, 0}, have_key = 0;
    for (int32_t mu = 0; mu < nao; ++mu) {
        double acc[10] = {0.0};
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const aim_prim_term *trm = &wfn->terms[it];
            if (!have_key || memcmp(key, trm->center, sizeof(trm->center)) != 0 ||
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

/* d^n/dx^n [x^k exp(-a x^2)], n = 0 .. order, for 3 <= order <= AIM_AO_JET_MAX_ORDER: Leibniz over x^k and the
 * derivatives of the exponential, g_0 = exp(-a x^2), g_1 = -2 a x g_0, g_(m+1) = -2 a (x g_m + m g_(m-1)) */
static void aim_monom_jetn(int k, double a, double x, int order, double *out)
{
    double g[AIM_AO_JET_MAX_ORDER + 1];
    g[0] = exp(-a * x * x);
    g[1] = -2.0 * a * x * g[0];
    for (int m = 1; m < order; ++m) g[m + 1] = -2.0 * a * (x * g[m] + (double)m * g[m - 1]);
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

/* the components of orders 3 to order, in the order of AIM_AO_JET_INDEX */
static void aim_ao_jet_higher(const aim_wfn *wfn, const double *xyz, int order, double *ao_out)
{
    int32_t nao = wfn->nao;
    int n_comp = AIM_AO_JET_NCOMP(order);
    double fx[AIM_AO_JET_MAX_ORDER + 1], fy[AIM_AO_JET_MAX_ORDER + 1], fz[AIM_AO_JET_MAX_ORDER + 1];
    for (int32_t mu = 0; mu < nao; ++mu) {
        double acc[AIM_AO_JET_NCOMP(AIM_AO_JET_MAX_ORDER)] = {0.0};
        for (int32_t it = wfn->ao_term_off[mu]; it < wfn->ao_term_off[mu + 1]; ++it) {
            const aim_prim_term *trm = &wfn->terms[it];
            aim_monom_jetn(trm->exp_xyz[0], trm->alpha, xyz[0] - trm->center[0], order, fx);
            aim_monom_jetn(trm->exp_xyz[1], trm->alpha, xyz[1] - trm->center[1], order, fy);
            aim_monom_jetn(trm->exp_xyz[2], trm->alpha, xyz[2] - trm->center[2], order, fz);
            double wt = trm->weight;
            int c = AIM_AO_JET_NCOMP(2);
            for (int n = 3; n <= order; ++n)
                for (int lx = n; lx >= 0; --lx)
                    for (int ly = n - lx; ly >= 0; --ly) acc[c++] += wt * fx[lx] * fy[ly] * fz[n - lx - ly];
        }
        for (int c = AIM_AO_JET_NCOMP(2); c < n_comp; ++c) ao_out[(size_t)c * (size_t)nao + (size_t)mu] = acc[c];
    }
}

int32_t aim_eval_ao_jet(const aim_wfn *wfn, const double *xyz, int32_t deriv_order, double *ao_out)
{
    if (!wfn || !xyz || !ao_out || deriv_order < 0 || deriv_order > AIM_AO_JET_MAX_ORDER) {
        return AIM_ERR_ARG;
    }
    /* Dispatch once so the compiler can specialize the inner loops by order. Above order 2 the components of orders 0
     * to 2 are those of order 2, and aim_ao_jet_higher adds the others. */
    switch (deriv_order) {
    case 0: aim_eval_ao_jet_order(wfn, xyz, 0, ao_out); break;
    case 1: aim_eval_ao_jet_order(wfn, xyz, 1, ao_out); break;
    default: aim_eval_ao_jet_order(wfn, xyz, 2, ao_out); break;
    }
    if (deriv_order > 2) aim_ao_jet_higher(wfn, xyz, deriv_order, ao_out);
    return AIM_OK;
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
    aim_eval_ao_jet(wfn, xyz, req_order, ao_scratch);

    double rho = 0.0, gx = 0.0, gy = 0.0, gz = 0.0;
    double hxx = 0.0, hxy = 0.0, hxz = 0.0, hyy = 0.0, hyz = 0.0, hzz = 0.0;
    double g_kin = 0.0, k_kin = 0.0;

    for (int32_t i = 0; i < n_no; ++i) {
        double occ = wfn->no_occ[i];
        if (occ == 0.0) continue;
        for (int comp = 0; comp < (wfn->mo_C_im ? 2 : 1); ++comp) {
            const double *ci = (comp == 0 ? wfn->no_C : wfn->mo_C_im) + (size_t)i * (size_t)nao;
            double p0 = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) p0 += ci[mu] * ao_scratch[mu];
            rho += occ * p0 * p0;

            if (req_order >= 1) {
                double px = 0.0, py = 0.0, pz = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu) {
                    px += ci[mu] * ao_scratch[1 * nao + mu];
                    py += ci[mu] * ao_scratch[2 * nao + mu];
                    pz += ci[mu] * ao_scratch[3 * nao + mu];
                }
                gx += 2.0 * occ * p0 * px;
                gy += 2.0 * occ * p0 * py;
                gz += 2.0 * occ * p0 * pz;

                if (req_order >= 2) {
                    double pxx = 0.0, pxy = 0.0, pxz = 0.0, pyy = 0.0, pyz = 0.0, pzz = 0.0;
                    for (int32_t mu = 0; mu < nao; ++mu) {
                        pxx += ci[mu] * ao_scratch[4 * nao + mu];
                        pxy += ci[mu] * ao_scratch[5 * nao + mu];
                        pxz += ci[mu] * ao_scratch[6 * nao + mu];
                        pyy += ci[mu] * ao_scratch[7 * nao + mu];
                        pyz += ci[mu] * ao_scratch[8 * nao + mu];
                        pzz += ci[mu] * ao_scratch[9 * nao + mu];
                    }
                    g_kin += 0.5 * occ * (px * px + py * py + pz * pz);
                    k_kin += -0.5 * occ * p0 * (pxx + pyy + pzz);
                    hxx += 2.0 * occ * (px * px + p0 * pxx);
                    hxy += 2.0 * occ * (px * py + p0 * pxy);
                    hxz += 2.0 * occ * (px * pz + p0 * pxz);
                    hyy += 2.0 * occ * (py * py + p0 * pyy);
                    hyz += 2.0 * occ * (py * pz + p0 * pyz);
                    hzz += 2.0 * occ * (pz * pz + p0 * pzz);
                }
            }
        }
    }

    /* Add <EDF> inner-shell core electron density terms when present (ECP core restoration) */
    if (wfn->n_edf > 0 && wfn->edf_terms) {
        double jx[3] = {0.0}, jy[3] = {0.0}, jz[3] = {0.0};
        for (int32_t k = 0; k < wfn->n_edf; ++k) {
            const aim_edf_term *et = &wfn->edf_terms[k];
            aim_monom_jet1d(et->exp_xyz[0], et->alpha, xyz[0] - et->center[0], req_order, jx);
            aim_monom_jet1d(et->exp_xyz[1], et->alpha, xyz[1] - et->center[1], req_order, jy);
            aim_monom_jet1d(et->exp_xyz[2], et->alpha, xyz[2] - et->center[2], req_order, jz);
            double cf = et->coeff;
            rho += cf * jx[0] * jy[0] * jz[0];
            if (req_order >= 1) {
                gx += cf * jx[1] * jy[0] * jz[0];
                gy += cf * jx[0] * jy[1] * jz[0];
                gz += cf * jx[0] * jy[0] * jz[1];
                if (req_order >= 2) {
                    double exx = cf * jx[2] * jy[0] * jz[0];
                    double eyy = cf * jx[0] * jy[2] * jz[0];
                    double ezz = cf * jx[0] * jy[0] * jz[2];
                    hxx += exx;
                    hxy += cf * jx[1] * jy[1] * jz[0];
                    hxz += cf * jx[1] * jy[0] * jz[1];
                    hyy += eyy;
                    hyz += cf * jx[0] * jy[1] * jz[1];
                    hzz += ezz;
                    /* Maintain Bader identity -(1/4) lap(rho_EDF) = K_EDF - G_EDF */
                    k_kin += -0.25 * (exx + eyy + ezz);
                }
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
#define AIM_JET_NCOMP_MAX       AIM_AO_JET_NCOMP(AIM_AO_JET_MAX_ORDER)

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
static void aim_ao_jet_rounding(const aim_wfn *wfn, const double *xyz, int order, double *bound, double *estimate)
{
    int32_t nao = wfn->nao;
    int nc = AIM_AO_JET_NCOMP(order);
    double f[3][AIM_AO_JET_MAX_ORDER + 1], b[3][AIM_AO_JET_MAX_ORDER + 1], ar2;
    for (int32_t mu = 0; mu < nao; ++mu) {
        double acc[AIM_JET_NCOMP_MAX] = {0.0}, bnd[AIM_JET_NCOMP_MAX] = {0.0}, est[AIM_JET_NCOMP_MAX] = {0.0};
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
}

/* The density's derivatives to order, with their bound E and estimate S (AIM_AO_JET_NCOMP(order) each). work holds
 * 3 * AIM_AO_JET_NCOMP(order) * nao doubles. */
static void aim_density_jet_eval(const aim_wfn *wfn, const double *xyz, int order, double *work, double *D,
                                   double *E, double *S)
{
    static const double binom[AIM_AO_JET_MAX_ORDER + 1][AIM_AO_JET_MAX_ORDER + 1] = {
        {1}, {1, 1}, {1, 2, 1}, {1, 3, 3, 1}, {1, 4, 6, 4, 1}, {1, 5, 10, 10, 5, 1}, {1, 6, 15, 20, 15, 6, 1}};
    int32_t nao = wfn->nao;
    int nc = AIM_AO_JET_NCOMP(order);
    size_t m = (size_t)nc * (size_t)nao;
    double *v = work, *bv = work + m, *ev = work + 2 * m;
    aim_eval_ao_jet(wfn, xyz, order, v);
    aim_ao_jet_rounding(wfn, xyz, order, bv, ev);

    int ax[AIM_JET_NCOMP_MAX], ay[AIM_JET_NCOMP_MAX], az[AIM_JET_NCOMP_MAX];
    for (int n = 0, c = 0; n <= order; ++n)
        for (int lx = n; lx >= 0; --lx)
            for (int ly = n - lx; ly >= 0; --ly, ++c) {
                ax[c] = lx;
                ay[c] = ly;
                az[c] = n - lx - ly;
            }
    double R[AIM_JET_NCOMP_MAX] = {0.0}; /* the rounding of the product rule and of its sums, in units */
    for (int c = 0; c < nc; ++c) D[c] = E[c] = S[c] = 0.0;

    for (int32_t i = 0; i < wfn->n_no; ++i) {
        double occ = wfn->no_occ[i];
        if (occ == 0.0) continue; /* as the density batch skips them: only an occupation of exactly zero */
        for (int comp = 0; comp < (wfn->mo_C_im ? 2 : 1); ++comp) {
            const double *ci = (comp == 0 ? wfn->no_C : wfn->mo_C_im) + (size_t)i * (size_t)nao;
            /* the orbital's derivatives, and the errors of each from the basis functions and from the contraction */
            double psi[AIM_JET_NCOMP_MAX], del[AIM_JET_NCOMP_MAX], eta[AIM_JET_NCOMP_MAX];
            for (int k = 0; k < nc; ++k) {
                double p = 0.0, rnd = 0.0, eb = 0.0, es = 0.0;
                for (int32_t mu = 0; mu < nao; ++mu) {
                    size_t j = (size_t)k * (size_t)nao + (size_t)mu;
                    double t = ci[mu] * v[j];
                    p += t;
                    rnd += fabs(t) + fabs(p);
                    eb += fabs(ci[mu]) * bv[j];
                    es += fabs(ci[mu]) * ev[j];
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
                            double cm = binom[ax[k]][x] * binom[ay[k]][y] * binom[az[k]][z];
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
}

/* the Frobenius norm of the tensor of all derivatives of order n */
static double aim_jet_norm(const double *D, int n)
{
    static const double fact[AIM_AO_JET_MAX_ORDER + 1] = {1, 1, 2, 6, 24, 120, 720};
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
static int32_t aim_jet_mask(const double *D, const double *E, int deriv_order, int computed, int *vanishing)
{
    double T[AIM_AO_JET_MAX_ORDER + 1];
    int own[AIM_AO_JET_MAX_ORDER + 1];
    for (int m = 0; m <= computed; ++m) {
        T[m] = aim_jet_norm(D, m);
        own[m] = aim_jet_imprecise(D, E, m, T[m]);
    }
    int32_t mask = 0;
    *vanishing = 0;
    for (int n = 0; n <= deriv_order; ++n) {
        if (!own[n]) continue;
        if (T[n] <= aim_jet_norm(E, n)) { /* the order vanishes as a whole: within its bound of zero */
            *vanishing = 1;
            double size = T[n], len = 1.0;
            for (int m = n + 1; m <= computed; ++m) {
                len *= AIM_DENSITY_JET_LENGTH;
                if (!own[m]) size = fmax(size, T[m] * len);
            }
            if (!aim_jet_imprecise(D, E, n, size)) continue;
        }
        mask |= (int32_t)1 << n;
    }
    return mask;
}

int32_t aim_eval_density_jet(const aim_wfn *wfn, const double *xyz, int32_t deriv_order, double *rho_out,
                               double *bound_out, double *estimate_out, int32_t *imprecise_out)
{
    if (!wfn || !xyz || !rho_out || deriv_order < 0 || deriv_order > AIM_AO_JET_MAX_ORDER ||
        !aim_all_finite(xyz, 3)) {
        return AIM_ERR_ARG;
    }
    double D[AIM_JET_NCOMP_MAX], E[AIM_JET_NCOMP_MAX], S[AIM_JET_NCOMP_MAX];
    int computed = deriv_order, vanishing = 0;
    int32_t mask = 0;
    for (;;) {
        size_t m = 3u * (size_t)AIM_AO_JET_NCOMP(computed) * (size_t)wfn->nao;
        double *work = (double *)malloc((m ? m : 1) * sizeof(double));
        if (!work) return AIM_ERR_NOMEM;
        aim_density_jet_eval(wfn, xyz, computed, work, D, E, S);
        free(work);
        mask = aim_jet_mask(D, E, deriv_order, computed, &vanishing);
        if (!vanishing || computed == AIM_AO_JET_MAX_ORDER) break;
        computed = AIM_AO_JET_MAX_ORDER; /* an order vanishes as a whole: all the higher ones judge it */
    }
    size_t nc = (size_t)AIM_AO_JET_NCOMP(deriv_order);
    memcpy(rho_out, D, nc * sizeof(double));
    if (bound_out) memcpy(bound_out, E, nc * sizeof(double));
    if (estimate_out) memcpy(estimate_out, S, nc * sizeof(double));
    if (imprecise_out) *imprecise_out = mask;
    return mask ? AIM_ERR_PRECISION : AIM_OK;
}

/* -------------------------------------------------------------------------
 * 5. Small Jacobi Helper & Critical-Point Refinement
 * ------------------------------------------------------------------------- */

AIM_INTERNAL void aim_jacobi_sym(int n, const double *A_in, double *evals, double *evecs)
{
    double A[16] = {0.0};
    double V[16] = {0.0};
    double big = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            A[i * n + j] = 0.5 * A_in[i * n + j] + 0.5 * A_in[j * n + i];
            V[i * n + j] = (i == j) ? 1.0 : 0.0;
            if (fabs(A[i * n + j]) > big) big = fabs(A[i * n + j]);
        }
    }
    /* work on the matrix scaled exactly (by a power of two) to unit magnitude, so that the stopping test below does
     * not depend on the units of A */
    int scale = 0;
    if (big > 0.0 && isfinite(big)) (void)frexp(big, &scale);
    for (int i = 0; i < n * n; ++i) A[i] = ldexp(A[i], -scale);
    for (int sweep = 0; sweep < 60; ++sweep) {
        double max_off = 0.0;
        int p = 0, q = 1;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                double v = fabs(A[i * n + j]);
                if (v > max_off) { max_off = v; p = i; q = j; }
            }
        }
        if (max_off < 1e-15) break;
        double app = A[p * n + p], aqq = A[q * n + q], apq = A[p * n + q];
        double tau = (aqq - app) / (2.0 * apq);
        double t = (tau >= 0.0) ? (1.0 / (tau + hypot(1.0, tau))) : (-1.0 / (-tau + hypot(1.0, tau)));
        double c = 1.0 / hypot(1.0, t);
        double s = t * c;

        A[p * n + p] = app - t * apq;
        A[q * n + q] = aqq + t * apq;
        A[p * n + q] = A[q * n + p] = 0.0;
        for (int r = 0; r < n; ++r) {
            if (r != p && r != q) {
                double arp = A[r * n + p], arq = A[r * n + q];
                A[r * n + p] = A[p * n + r] = c * arp - s * arq;
                A[r * n + q] = A[q * n + r] = s * arp + c * arq;
            }
            double vrp = V[r * n + p], vrq = V[r * n + q];
            V[r * n + p] = c * vrp - s * vrq;
            V[r * n + q] = s * vrp + c * vrq;
        }
    }
    for (int i = 0; i < n; ++i) evals[i] = ldexp(A[i * n + i], scale);
    for (int i = 0; i < n - 1; ++i) {
        int m = i;
        for (int j = i + 1; j < n; ++j) if (evals[j] < evals[m]) m = j;
        if (m != i) {
            double tmp = evals[i]; evals[i] = evals[m]; evals[m] = tmp;
            for (int r = 0; r < n; ++r) {
                double tv = V[r * n + i]; V[r * n + i] = V[r * n + m]; V[r * n + m] = tv;
            }
        }
    }
    if (evecs) memcpy(evecs, V, (size_t)(n * n) * sizeof(double));
}

AIM_INTERNAL int aim_inv3x3(const double M[9], double inv[9])
{
    double c00 = M[4] * M[8] - M[5] * M[7];
    double c01 = M[5] * M[6] - M[3] * M[8];
    double c02 = M[3] * M[7] - M[4] * M[6];
    double det = M[0] * c00 + M[1] * c01 + M[2] * c02;
    if (fabs(det) < 1e-24) return -1;
    double id = 1.0 / det;
    inv[0] = c00 * id;
    inv[1] = (M[2] * M[7] - M[1] * M[8]) * id;
    inv[2] = (M[1] * M[5] - M[2] * M[4]) * id;
    inv[3] = c01 * id;
    inv[4] = (M[0] * M[8] - M[2] * M[6]) * id;
    inv[5] = (M[2] * M[3] - M[0] * M[5]) * id;
    inv[6] = c02 * id;
    inv[7] = (M[1] * M[6] - M[0] * M[7]) * id;
    inv[8] = (M[0] * M[4] - M[1] * M[3]) * id;
    return 0;
}

AIM_INTERNAL int aim_solve_linear4x4(const double A_in[16], const double b_in[4], double x_out[4])
{
    double M[4][5];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) M[i][j] = A_in[4 * i + j];
        M[i][4] = b_in[i];
    }
    for (int col = 0; col < 4; ++col) {
        int piv = col;
        double best = fabs(M[col][col]);
        for (int row = col + 1; row < 4; ++row) {
            double v = fabs(M[row][col]);
            if (v > best) { best = v; piv = row; }
        }
        if (!(best > 1e-30) || !isfinite(best)) return 0;
        if (piv != col) {
            for (int j = col; j < 5; ++j) {
                double tmp = M[col][j];
                M[col][j] = M[piv][j];
                M[piv][j] = tmp;
            }
        }
        double inv_p = 1.0 / M[col][col];
        for (int row = col + 1; row < 4; ++row) {
            double fac = M[row][col] * inv_p;
            M[row][col] = 0.0;
            for (int j = col + 1; j < 5; ++j) M[row][j] -= fac * M[col][j];
        }
    }
    for (int i = 3; i >= 0; --i) {
        double s = M[i][4];
        for (int j = i + 1; j < 4; ++j) s -= M[i][j] * x_out[j];
        if (M[i][i] == 0.0 || !isfinite(s / M[i][i])) return 0;
        x_out[i] = s / M[i][i];
    }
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
    double step_bohr,
    int32_t max_steps,
    double *path_xyz_out,
    int32_t *termi_atom_out)
{
    if (!wfn || !bcp_xyz || !path_xyz_out || max_steps < 2 || step_bohr <= 0.0) {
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
        bcp_xyz[0] + sgn * step_bohr * vx,
        bcp_xyz[1] + sgn * step_bohr * vy,
        bcp_xyz[2] + sgn * step_bohr * vz
    };
    path_xyz_out[3] = cur[0]; path_xyz_out[4] = cur[1]; path_xyz_out[5] = cur[2];
    int32_t n_pts = 2, term_atom = -1;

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
        if (best_d < 1.5 * step_bohr) {
            term_atom = best_a;
            path_xyz_out[3 * n_pts + 0] = att_xyz[3 * best_a + 0];
            path_xyz_out[3 * n_pts + 1] = att_xyz[3 * best_a + 1];
            path_xyz_out[3 * n_pts + 2] = att_xyz[3 * best_a + 2];
            ++n_pts;
            break;
        }
        double g1[3], g2[3];
        aim_eval_density_point_buf(wfn, cur, 1, scratch, NULL, g1, NULL, NULL, NULL, NULL);
        double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
        if (gn1 < 1e-12) break;
        double mid[3] = {
            cur[0] + 0.5 * step_bohr * (g1[0] / gn1),
            cur[1] + 0.5 * step_bohr * (g1[1] / gn1),
            cur[2] + 0.5 * step_bohr * (g1[2] / gn1)
        };
        aim_eval_density_point_buf(wfn, mid, 1, scratch, NULL, g2, NULL, NULL, NULL, NULL);
        double gn2 = sqrt(g2[0] * g2[0] + g2[1] * g2[1] + g2[2] * g2[2]);
        if (gn2 < 1e-12) break;
        cur[0] += step_bohr * (g2[0] / gn2);
        cur[1] += step_bohr * (g2[1] / gn2);
        cur[2] += step_bohr * (g2[2] / gn2);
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

static void aim_eval_hermite_potentials_core(
    const aim_wfn *wfn,
    const double *pt,
    const int idx_xp1[560],
    const int idx_yp1[560],
    const int idx_zp1[560],
    int need_field,
    double *mode_scratch)
{
    int32_t n_tot = 1 + wfn->n_xc_modes;
    memset(mode_scratch, 0, (size_t)((need_field ? 4 : 1) * n_tot) * sizeof(double));
    double *p_loc  = mode_scratch + 0 * n_tot;
    double *ex_loc = need_field ? (mode_scratch + 1 * n_tot) : NULL;
    double *ey_loc = need_field ? (mode_scratch + 2 * n_tot) : NULL;
    double *ez_loc = need_field ? (mode_scratch + 3 * n_tot) : NULL;

    double R0[AIM_NTUV_MAX];
    for (int32_t ic = 0; ic < wfn->n_hcenters; ++ic) {
        const aim_hermite_ctr *ctr = &wfn->hcenters[ic];
        int Lc = ctr->L_max;
        double X_PC = ctr->P[0] - pt[0];
        double Y_PC = ctr->P[1] - pt[1];
        double Z_PC = ctr->P[2] - pt[2];
        const double *hc = wfn->herm_coeffs + ctr->coeff_off;

        if (Lc == 0) {
            double F01[3];
            aim_boys_vec(need_field ? 1 : 0, ctr->p * (X_PC * X_PC + Y_PC * Y_PC + Z_PC * Z_PC), F01);
            double rp = (AIM_TWO_PI / ctr->p) * F01[0];
            if (need_field) {
                double m4pi_f1 = -2.0 * AIM_TWO_PI * F01[1];
                double rex = m4pi_f1 * X_PC, rey = m4pi_f1 * Y_PC, rez = m4pi_f1 * Z_PC;
                for (int32_t im = 0; im < n_tot; ++im) {
                    double w = hc[im];
                    p_loc[im]  += w * rp;
                    ex_loc[im] += w * rex;
                    ey_loc[im] += w * rey;
                    ez_loc[im] += w * rez;
                }
            } else {
                for (int32_t im = 0; im < n_tot; ++im) p_loc[im] += hc[im] * rp;
            }
            continue;
        }

        aim_hermite_coulomb_R0(Lc + (need_field ? 1 : 0), ctr->p, X_PC, Y_PC, Z_PC, R0);
        for (int id0 = 0; id0 < ctr->n_tuv; ++id0) {
            double rp = R0[id0];
            const double *row = hc + (aim_int)id0 * n_tot;
            if (need_field) {
                double rex = R0[idx_xp1[id0]];
                double rey = R0[idx_yp1[id0]];
                double rez = R0[idx_zp1[id0]];
                for (int32_t im = 0; im < n_tot; ++im) {
                    double w = row[im];
                    p_loc[im]  += w * rp;
                    ex_loc[im] += w * rex;
                    ey_loc[im] += w * rey;
                    ez_loc[im] += w * rez;
                }
            } else {
                for (int32_t im = 0; im < n_tot; ++im) p_loc[im] += row[im] * rp;
            }
        }
    }
}

AIM_INTERNAL void aim_eval_maxwell_point(
    const aim_wfn *wfn,
    const double *pt,
    int32_t punctured_atom_A,
    const int idx_xp1[560],
    const int idx_yp1[560],
    const int idx_zp1[560],
    double *mode_scratch,
    double *phi_tot_p,
    double *E_tot_p,
    double *phi_e_p,
    double *E_e_p,
    double *u_iqa_p)
{
    int32_t n_tot = 1 + wfn->n_xc_modes;
    aim_eval_hermite_potentials_core(wfn, pt, idx_xp1, idx_yp1, idx_zp1, 1, mode_scratch);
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

    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        double dx = pt[0] - wfn->atom_xyz[3 * c + 0];
        double dy = pt[1] - wfn->atom_xyz[3 * c + 1];
        double dz = pt[2] - wfn->atom_xyz[3 * c + 2];
        double r2 = dx * dx + dy * dy + dz * dz;
        double r = sqrt(r2);
        double inv_r3 = (r > 1e-15) ? (wfn->atomic_Z[c] / (r2 * r)) : 0.0;
        double ecx = dx * inv_r3, ecy = dy * inv_r3, ecz = dz * inv_r3;
        if (r > 1e-15) phi_nuc += wfn->atomic_Z[c] / r;
        En_x += ecx; En_y += ecy; En_z += ecz;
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

    if (u_iqa_p && punctured_atom_A >= 0 && punctured_atom_A < wfn->n_atoms) {
        double Ereg_x = Eother_x + Ee_x, Ereg_y = Eother_y + Ee_y, Ereg_z = Eother_z + Ee_z;
        double u_cl = 2.0 * (EA_x * Ereg_x + EA_y * Ereg_y + EA_z * Ereg_z)
                    + (Ereg_x * Ereg_x + Ereg_y * Ereg_y + Ereg_z * Ereg_z)
                    - sum_other_sq;
        double u_xc = 0.0;
        for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
            double exm = ex_loc[1 + im], eym = ey_loc[1 + im], ezm = ez_loc[1 + im];
            u_xc += wfn->xc_lambdas[im] * (exm * exm + eym * eym + ezm * ezm);
        }
        *u_iqa_p = (u_cl + u_xc) / AIM_MAXWELL_ENERGY_DIV;
    } else if (u_iqa_p) {
        *u_iqa_p = 0.0;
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

AIM_INTERNAL void aim_eval_wfn_iqa_potentials_point(
    const aim_wfn *wfn,
    const double *pt,
    const int idx_xp1[560],
    const int idx_yp1[560],
    const int idx_zp1[560],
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
    if (nnz == 0) {
        free(nz_heap);
        if (rho_out) *rho_out = 0.0;
        if (vne_out) *vne_out = 0.0;
        if (vh_out)  *vh_out  = 0.0;
        if (vxc_out) *vxc_out = 0.0;
        return;
    }

    aim_eval_hermite_potentials_core(wfn, pt, idx_xp1, idx_yp1, idx_zp1, 0, p_loc);
    double rho = 0.0;
    double phi_nuc = 0.0;
    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        double dx = pt[0] - wfn->atom_xyz[3 * c + 0];
        double dy = pt[1] - wfn->atom_xyz[3 * c + 1];
        double dz = pt[2] - wfn->atom_xyz[3 * c + 2];
        double r = sqrt(dx * dx + dy * dy + dz * dz);
        if (r > 1e-15) phi_nuc += wfn->atomic_Z[c] / r;
    }

    double v_xc = 0.0;
    if (wfn->xc_is_det_exchange && wfn->xc_det_mode_a && wfn->xc_det_mode_b && wfn->n_no > 0) {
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
            for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
                const double *M = wfn->xc_ao_mats + (size_t)im * (size_t)nao * (size_t)nao;
                double rho_m = 0.0;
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
                v_xc += 0.5 * wfn->xc_lambdas[im] * rho_m * p_loc[1 + im];
            }
        }
        free(pr_heap);
        free(pi_heap);
    } else {
        rho = aim_eval_rho_from_chi_nz(wfn, chi, nz, nnz);
        for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
            const double *M = wfn->xc_ao_mats + (size_t)im * (size_t)nao * (size_t)nao;
            double rho_m = 0.0;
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
            v_xc += 0.5 * wfn->xc_lambdas[im] * rho_m * p_loc[1 + im];
        }
    }

    free(nz_heap);
    if (rho_out) *rho_out = rho;
    if (vne_out) *vne_out = -rho * phi_nuc;
    if (vh_out)  *vh_out  = 0.5 * rho * p_loc[0];
    if (vxc_out) *vxc_out = v_xc;
}

AIM_INTERNAL void aim_eval_wfn_iqa_rho_vne_point(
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
    if (nnz == 0) {
        free(nz_heap);
        if (rho_out) *rho_out = 0.0;
        if (vne_out) *vne_out = 0.0;
        if (max_chi2_out) *max_chi2_out = 0.0;
        return;
    }
    double rho = aim_eval_rho_from_chi_nz(wfn, ao_scratch, nz, nnz);
    free(nz_heap);
    double phi_nuc = 0.0;
    for (int32_t c = 0; c < wfn->n_atoms; ++c) {
        double dx = pt[0] - wfn->atom_xyz[3 * c + 0];
        double dy = pt[1] - wfn->atom_xyz[3 * c + 1];
        double dz = pt[2] - wfn->atom_xyz[3 * c + 2];
        double r = sqrt(dx * dx + dy * dy + dz * dz);
        if (r > 1e-15) phi_nuc += wfn->atomic_Z[c] / r;
    }
    if (rho_out) *rho_out = rho;
    if (vne_out) *vne_out = -rho * phi_nuc;
    if (max_chi2_out) *max_chi2_out = mc2;
}

AIM_INTERNAL void aim_eval_wfn_hermite_potentials_jet1(
    const aim_wfn *wfn,
    const double pt[3],
    const int idx_xp1[560],
    const int idx_yp1[560],
    const int idx_zp1[560],
    double *mode_pot_and_field4)
{
    aim_eval_hermite_potentials_core(wfn, pt, idx_xp1, idx_yp1, idx_zp1, 1, mode_pot_and_field4);
}

AIM_INTERNAL void aim_eval_wfn_iqa_vee_from_jet1_point(
    const aim_wfn *wfn,
    const double pt[3],
    const double center[3],
    const double *mode_pot_and_field4,
    double rho_pt,
    double *ao_scratch,
    double *vh_out,
    double *vxc_out)
{
    const int32_t n_tot = 1 + wfn->n_xc_modes;
    const double *p_loc  = mode_pot_and_field4 + 0 * n_tot;
    const double *ex_loc = mode_pot_and_field4 + 1 * n_tot;
    const double *ey_loc = mode_pot_and_field4 + 2 * n_tot;
    const double *ez_loc = mode_pot_and_field4 + 3 * n_tot;
    const double dx = pt[0] - center[0];
    const double dy = pt[1] - center[1];
    const double dz = pt[2] - center[2];
    const double phi_0 = p_loc[0] - (ex_loc[0] * dx + ey_loc[0] * dy + ez_loc[0] * dz);
    if (vh_out) *vh_out = 0.5 * rho_pt * phi_0;

    double v_xc = 0.0;
    if (wfn->n_xc_modes > 0) {
        const int32_t nao = wfn->nao;
        aim_eval_ao_jet(wfn, pt, 0, ao_scratch);
        int32_t nz_stack[512];
        int32_t *nz_heap = NULL;
        int32_t nnz = aim_collect_nz_ao(ao_scratch, nao, nz_stack, &nz_heap, NULL);
        const int32_t *nz = nz_heap ? nz_heap : nz_stack;
        if (nnz > 0) {
            if (wfn->xc_is_det_exchange && wfn->xc_det_mode_a && wfn->xc_det_mode_b && wfn->n_no > 0) {
                double pr_stack[256], pi_stack[256];
                double *pr_heap = (wfn->n_no > 256) ? (double *)calloc((size_t)wfn->n_no, sizeof(double)) : NULL;
                double *pi_heap = (wfn->mo_C_im && wfn->n_no > 256)
                    ? (double *)calloc((size_t)wfn->n_no, sizeof(double)) : NULL;
                double *pr = pr_heap ? pr_heap : pr_stack;
                double *pi = pi_heap ? pi_heap : pi_stack;
                if (wfn->n_no <= 256 || (pr_heap && (!wfn->mo_C_im || pi_heap))) {
                    for (int32_t i = 0; i < wfn->n_no; ++i) {
                        if (wfn->no_occ[i] == 0.0) {
                            pr[i] = 0.0;
                            if (wfn->mo_C_im) pi[i] = 0.0;
                            continue;
                        }
                        const double *cr = wfn->no_C + (size_t)i * (size_t)nao;
                        double psi_r = 0.0;
                        for (int32_t k = 0; k < nnz; ++k) {
                            int32_t mu = nz[k];
                            psi_r += cr[mu] * ao_scratch[mu];
                        }
                        pr[i] = psi_r;
                        if (wfn->mo_C_im) {
                            const double *ci = wfn->mo_C_im + (size_t)i * (size_t)nao;
                            double psi_i = 0.0;
                            for (int32_t k = 0; k < nnz; ++k) {
                                int32_t mu = nz[k];
                                psi_i += ci[mu] * ao_scratch[mu];
                            }
                            pi[i] = psi_i;
                        }
                    }
                    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
                        int32_t ia = wfn->xc_det_mode_a[im];
                        int32_t ib = wfn->xc_det_mode_b[im];
                        if (ia < 0 || ib < 0) continue;
                        double fac = (ia == ib) ? 1.0 : 1.41421356237309504880;
                        double rho_m = fac * (pr[ia] * pr[ib] + (wfn->mo_C_im ? pi[ia] * pi[ib] : 0.0));
                        const double phi_m = p_loc[1 + im] -
                            (ex_loc[1 + im] * dx + ey_loc[1 + im] * dy + ez_loc[1 + im] * dz);
                        v_xc += 0.5 * wfn->xc_lambdas[im] * rho_m * phi_m;
                    }
                } else {
                    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
                        const double *M = wfn->xc_ao_mats + (size_t)im * (size_t)nao * (size_t)nao;
                        double rho_m = 0.0;
                        for (int32_t a = 0; a < nnz; ++a) {
                            int32_t mu = nz[a];
                            double tmp = 0.0;
                            const double *row = M + (size_t)mu * (size_t)nao;
                            for (int32_t b = 0; b < nnz; ++b) {
                                int32_t nu = nz[b];
                                tmp += row[nu] * ao_scratch[nu];
                            }
                            rho_m += ao_scratch[mu] * tmp;
                        }
                        const double phi_m = p_loc[1 + im] -
                            (ex_loc[1 + im] * dx + ey_loc[1 + im] * dy + ez_loc[1 + im] * dz);
                        v_xc += 0.5 * wfn->xc_lambdas[im] * rho_m * phi_m;
                    }
                }
                free(pr_heap);
                free(pi_heap);
            } else {
                for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
                    const double *M = wfn->xc_ao_mats + (size_t)im * (size_t)nao * (size_t)nao;
                    double rho_m = 0.0;
                    for (int32_t a = 0; a < nnz; ++a) {
                        int32_t mu = nz[a];
                        double tmp = 0.0;
                        const double *row = M + (size_t)mu * (size_t)nao;
                        for (int32_t b = 0; b < nnz; ++b) {
                            int32_t nu = nz[b];
                            tmp += row[nu] * ao_scratch[nu];
                        }
                        rho_m += ao_scratch[mu] * tmp;
                    }
                    const double phi_m = p_loc[1 + im] -
                        (ex_loc[1 + im] * dx + ey_loc[1 + im] * dy + ez_loc[1 + im] * dz);
                    v_xc += 0.5 * wfn->xc_lambdas[im] * rho_m * phi_m;
                }
            }
        }
        free(nz_heap);
    }
    if (vxc_out) *vxc_out = v_xc;
}

typedef struct aim_maxwell_job {
    const aim_wfn *wfn;
    const double    *xyz_pts;
    int32_t          atom_A;
    int              idx_xp1[560];
    int              idx_yp1[560];
    int              idx_zp1[560];
    double          *phi_tot_out;
    double          *E_tot_out;
    double          *phi_e_out;
    double          *E_e_out;
    double          *u_iqa_out;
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
            jb->idx_xp1, jb->idx_yp1, jb->idx_zp1, mscratch,
            jb->phi_tot_out ? &jb->phi_tot_out[i] : NULL,
            jb->E_tot_out   ? &jb->E_tot_out[3 * i] : NULL,
            jb->phi_e_out   ? &jb->phi_e_out[i] : NULL,
            jb->E_e_out     ? &jb->E_e_out[3 * i] : NULL,
            jb->u_iqa_out   ? &jb->u_iqa_out[i] : NULL);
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
    double *u_iqa_A_out)
{
    if (!wfn || n_pts < 0 || (n_pts > 0 && !xyz_pts)) return AIM_ERR_ARG;
    if (u_iqa_A_out && punctured_atom_A >= 0 && punctured_atom_A < wfn->n_atoms && wfn->pair_unavailable) {
        return AIM_ERR_UNSUPPORTED;
    }
    if (n_pts == 0) return AIM_OK;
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
    jb.u_iqa_out = u_iqa_A_out;
    jb.alloc = ctx ? ctx->scratch_alloc : NULL;
    jb.failed = failed;

    for (int s = 0; s <= 12; ++s) {
        for (int t = s; t >= 0; --t) {
            for (int u = s - t; u >= 0; --u) {
                int v = s - t - u;
                int id0 = aim_tuv_idx(t, u, v);
                jb.idx_xp1[id0] = aim_tuv_idx(t + 1, u, v);
                jb.idx_yp1[id0] = aim_tuv_idx(t, u + 1, v);
                jb.idx_zp1[id0] = aim_tuv_idx(t, u, v + 1);
            }
        }
    }
    aim_parallel_for(ctx, n_pts, aim_maxwell_worker, &jb);
    return aim_batch_failed_status(failed, n_pts);
}

