/*
 * aim_gasscf_magnetic_glue.inc — magnetic CP-SA-GASSCF: the pieces that need the statics of aim_gasscf.c
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * Included at the end of aim_gasscf.c (CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF). The kernel (aim_gasscf_magnetic.c) sees callbacks
 * only; this file owns the determinant machinery (antisymmetric CI operators, exact-spin resolvents), the dense-MO
 * engine that turns a converged SA-GASSCF point and the London family of a uniform magnetic field into the orbital
 * Hessian A, the mixed gradients g^b and the CI sources X_k c_i, Z^b c_i, and the assembly of the first-order density.
 */

#include <stdarg.h>
#include "aim_gasscf_magnetic.h"
#include "aim/gasscf_magnetic.h"

/* ====================================================================================================================
 * 1. Antisymmetric CI operators. A first-order change of a real Hamiltonian by an imaginary orbital rotation or by the
 * field is i X with X real antisymmetric: its integrals (dh, dg) are A-type (dg[pq|rs] = dg[rs|pq] = -dg[qp|sr]). The
 * coupling v between two determinants keeps the formulas of aim_gas_ci_matvec; the reverse element is -v. There is no
 * diagonal. This is the same loop as the symmetric matvec with `or_[i] -= v vr[j]`.
 * ================================================================================================================== */
static void aim_gas_ci_matvec_antisym(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *h_eff, const double *eri, int32_t n_rhs, const double *vec, double *out)
{
    const int32_t na = tp->n_act, nd = tp->n_det;
    memset(out, 0, (size_t)n_rhs * (size_t)nd * sizeof(double));
    for (size_t k = 0; k < tp->n_a1; ++k) {
        const int32_t i = tp->a1[k].i, j = tp->a1[k].j;
        const int p = tp->a1[k].p, q = tp->a1[k].q;
        const uint32_t shared_a = det_a[i] & det_a[j], shared_b = det_b[i];
        double v = h_eff[(size_t)q * (size_t)na + (size_t)p];
        for (int u = 0; u < na; ++u) {
            if ((shared_a >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u) - aim_gas_eri_val(na, eri, q, u, u, p);
            if ((shared_b >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u);
        }
        v *= (double)tp->a1[k].ph;
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] -= v * vr[j];
        }
    }
    for (size_t k = 0; k < tp->n_b1; ++k) {
        const int32_t i = tp->b1[k].i, j = tp->b1[k].j;
        const int p = tp->b1[k].p, q = tp->b1[k].q;
        const uint32_t shared_a = det_a[i], shared_b = det_b[i] & det_b[j];
        double v = h_eff[(size_t)q * (size_t)na + (size_t)p];
        for (int u = 0; u < na; ++u) {
            if ((shared_b >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u) - aim_gas_eri_val(na, eri, q, u, u, p);
            if ((shared_a >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u);
        }
        v *= (double)tp->b1[k].ph;
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] -= v * vr[j];
        }
    }
    for (int spin = 0; spin < 2; ++spin) {
        const size_t count = spin ? tp->n_bb2 : tp->n_aa2;
        const aim_gas_pair2 *list = spin ? tp->bb2 : tp->aa2;
        for (size_t k = 0; k < count; ++k) {
            const int32_t i = list[k].i, j = list[k].j;
            const double v = (double)list[k].ph * (aim_gas_eri_val(na, eri, list[k].q, list[k].p, list[k].s, list[k].r) -
                                                    aim_gas_eri_val(na, eri, list[k].q, list[k].r, list[k].s, list[k].p));
            for (int32_t r = 0; r < n_rhs; ++r) {
                const double *vr = vec + (size_t)r * (size_t)nd;
                double *or_ = out + (size_t)r * (size_t)nd;
                or_[j] += v * vr[i];
                or_[i] -= v * vr[j];
            }
        }
    }
    for (size_t k = 0; k < tp->n_ab2; ++k) {
        const int32_t i = tp->ab2[k].i, j = tp->ab2[k].j;
        const double v = (double)tp->ab2[k].ph * aim_gas_eri_val(na, eri, tp->ab2[k].qa, tp->ab2[k].pa, tp->ab2[k].qb, tp->ab2[k].pb);
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] -= v * vr[j];
        }
    }
}

/* gamma1[t * na + u] = <c|E_tu|d> - <d|E_tu|c> over the alpha and beta single excitations (the diagonal cancels) */
static void aim_gas_ci_transition_antisym(
    const aim_gas_ci_topo *tp, const double *c, const double *d, double *gamma1)
{
    const size_t na = (size_t)tp->n_act;
    memset(gamma1, 0, na * na * sizeof(double));
    for (int spin = 0; spin < 2; ++spin) {
        const size_t count = spin ? tp->n_b1 : tp->n_a1;
        const aim_gas_pair1 *list = spin ? tp->b1 : tp->a1;
        for (size_t k = 0; k < count; ++k) {
            const int32_t i = list[k].i, j = list[k].j;
            const double v = (double)list[k].ph * (c[j] * d[i] - d[j] * c[i]);   /* <c|E_qp|d> - <d|E_qp|c>, i -> j */
            gamma1[(size_t)list[k].q * na + (size_t)list[k].p] += v;
            gamma1[(size_t)list[k].p * na + (size_t)list[k].q] -= v;
        }
    }
}

/* gamma1[t * na + u] = <c|E_tu|c> */
static void aim_gas_ci_rdm1_sym(const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b, const double *c,
                                double *gamma1)
{
    const size_t na = (size_t)tp->n_act;
    memset(gamma1, 0, na * na * sizeof(double));
    for (int32_t i = 0; i < tp->n_det; ++i)
        for (size_t t = 0; t < na; ++t)
            gamma1[t * na + t] += c[i] * c[i] * (double)(((det_a[i] >> t) & 1u) + ((det_b[i] >> t) & 1u));
    for (int spin = 0; spin < 2; ++spin) {
        const size_t count = spin ? tp->n_b1 : tp->n_a1;
        const aim_gas_pair1 *list = spin ? tp->b1 : tp->a1;
        for (size_t k = 0; k < count; ++k) {
            const double v = (double)list[k].ph * c[list[k].i] * c[list[k].j];
            gamma1[(size_t)list[k].q * na + (size_t)list[k].p] += v;
            gamma1[(size_t)list[k].p * na + (size_t)list[k].q] += v;
        }
    }
}

/* ====================================================================================================================
 * 2. One exact-spin determinant space and its resolvent. Roots of different spatial irreps share the space of their
 * spin: the response of a state leaves its irrep (the field and the rotations are not totally symmetric).
 * ================================================================================================================== */
#define AIM_MAG_DENSE_DET_MAX 4096

typedef struct aim_mag_space {
    aim_ctx *ctx;                               /* borrowed: worker pool for batched column matvecs and projections */
    int32_t two_S;
    int32_t n_det, d;
    int32_t mode;                               /* 0: dense spectrum of H on ran P_S; 1: matrix-free (Davidson gaps, MINRES) */
    const aim_gas_ensemble_ci_sector *sector;   /* topology, determinants, exact spin projector of this space */
    const double *h_eff, *eri;                  /* the accepted active integrals */
    double *diag;                               /* [n_det] */
    double *E;                                  /* dense: [d] eigenvalues of H on ran P_S; matrix-free: the n_eig lowest */
    double *V;                                  /* dense: [d][n_det] eigenvectors in the determinant basis */
    int32_t n_eig;                              /* matrix-free: length of E */
    int32_t complete;                           /* matrix-free: E holds the whole spectrum of the space */
    double tol;
    double residual_max;
    int32_t minres_iterations;                  /* the most iterations any right-hand side needed */
} aim_mag_space;

static void aim_mag_space_free(aim_mag_space *sp)
{
    if (!sp) return;
    free(sp->diag); free(sp->E); free(sp->V);
    memset(sp, 0, sizeof(*sp));
}

typedef struct aim_mag_matvec_job {
    const aim_mag_space *sp;
    const double *in;
    double *out;
} aim_mag_matvec_job;

static void aim_mag_matvec_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_mag_matvec_job *job = arg;
    const aim_mag_space *sp = job->sp;
    const size_t n = (size_t)sp->n_det;
    const int32_t cnt = (int32_t)(end - begin);
    aim_gas_ci_matvec(&sp->sector->topo, sp->sector->det_a, sp->sector->det_b, sp->diag, sp->h_eff, sp->eri, 0.0,
                      cnt, job->in + (size_t)begin * n, job->out + (size_t)begin * n);
}

static void aim_mag_space_matvec(const aim_mag_space *sp, int32_t n_vec, const double *in, double *out)
{
    if (sp->ctx && n_vec > 1) {
        aim_mag_matvec_job job = {sp, in, out};
        aim_parallel_for(sp->ctx, (aim_int)n_vec, aim_mag_matvec_worker, &job);
        return;
    }
    aim_gas_ci_matvec(&sp->sector->topo, sp->sector->det_a, sp->sector->det_b, sp->diag, sp->h_eff, sp->eri, 0.0,
                      n_vec, in, out);
}

/* Dense reference resolvent: H on the range of the exact spin projector, fully diagonalised. */
static int32_t aim_mag_space_build_dense(aim_ctx *ctx, aim_mag_space *sp, const aim_gas_ensemble_ci_sector *sector,
                                         const double *h_eff, const double *eri, double tol)
{
    const int32_t n = sector->n_det;
    if (n > AIM_MAG_DENSE_DET_MAX) return AIM_ERR_RANGE;
    memset(sp, 0, sizeof(*sp));
    sp->ctx = ctx;
    sp->two_S = sector->two_spin_S; sp->n_det = n; sp->sector = sector; sp->h_eff = h_eff; sp->eri = eri; sp->tol = tol;
    const size_t nn = (size_t)n * (size_t)n;
    double *Id = calloc(nn, sizeof(double)), *P = calloc(nn, sizeof(double)), *PU = calloc(nn, sizeof(double));
    double *pe = malloc((size_t)n * sizeof(double));
    sp->diag = malloc((size_t)n * sizeof(double));
    if (!Id || !P || !PU || !pe || !sp->diag) { free(Id); free(P); free(PU); free(pe); aim_mag_space_free(sp); return AIM_ERR_NOMEM; }
    aim_gas_ci_build_diag(&sector->topo, sector->det_a, sector->det_b, h_eff, eri, 0.0, 0.0, sp->diag);
    for (int32_t i = 0; i < n; ++i) Id[(size_t)i * (size_t)n + (size_t)i] = 1.0;
    int32_t rc = aim_gas_ensemble_ci_spin_project((void *)sector, n, n, Id, P);   /* vector v of the identity -> P e_v */
    int32_t d = 0;
    double *Z = NULL, *HZ = NULL, *Hs = NULL, *Us = NULL;
    if (rc == AIM_OK) {
        /* P is an orthogonal projector: symmetrise away rounding, then take the eigenvectors with eigenvalue one */
        for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j < n; ++j)
            PU[(size_t)i * (size_t)n + (size_t)j] = 0.5 * (P[(size_t)i * (size_t)n + (size_t)j] + P[(size_t)j * (size_t)n + (size_t)i]);
        rc = aim_dsyev(n, PU, pe, P);                        /* eigenvectors in the columns of P */
    }
    if (rc == AIM_OK) {
        for (int32_t j = 0; j < n; ++j) if (pe[j] > 0.5) ++d;
        if (d < 1) rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        Z = malloc((size_t)d * (size_t)n * sizeof(double));
        HZ = malloc((size_t)d * (size_t)n * sizeof(double));
        Hs = malloc((size_t)d * (size_t)d * sizeof(double));
        Us = malloc((size_t)d * (size_t)d * sizeof(double));
        sp->E = malloc((size_t)d * sizeof(double));
        sp->V = malloc((size_t)d * (size_t)n * sizeof(double));
        if (!Z || !HZ || !Hs || !Us || !sp->E || !sp->V) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) {
        int32_t col = 0;
        for (int32_t j = 0; j < n; ++j) {
            if (pe[j] <= 0.5) continue;
            for (int32_t i = 0; i < n; ++i) Z[(size_t)col * (size_t)n + (size_t)i] = P[(size_t)i * (size_t)n + (size_t)j];
            ++col;
        }
        aim_mag_space_matvec(sp, d, Z, HZ);
        for (int32_t a = 0; a < d; ++a)
            for (int32_t b = 0; b < d; ++b) {
                double v = 0.0;
                for (int32_t i = 0; i < n; ++i) v += Z[(size_t)a * (size_t)n + (size_t)i] * HZ[(size_t)b * (size_t)n + (size_t)i];
                Hs[(size_t)a * (size_t)d + (size_t)b] = v;
            }
        for (int32_t a = 0; a < d; ++a) for (int32_t b = a + 1; b < d; ++b) {
            const double v = 0.5 * (Hs[(size_t)a * (size_t)d + (size_t)b] + Hs[(size_t)b * (size_t)d + (size_t)a]);
            Hs[(size_t)a * (size_t)d + (size_t)b] = Hs[(size_t)b * (size_t)d + (size_t)a] = v;
        }
        rc = aim_dsyev(d, Hs, sp->E, Us);                    /* eigenvectors in the columns of Us */
    }
    if (rc == AIM_OK) {
        sp->d = d;
        for (int32_t k = 0; k < d; ++k)
            for (int32_t i = 0; i < n; ++i) {
                double v = 0.0;
                for (int32_t a = 0; a < d; ++a) v += Z[(size_t)a * (size_t)n + (size_t)i] * Us[(size_t)a * (size_t)d + (size_t)k];
                sp->V[(size_t)k * (size_t)n + (size_t)i] = v;
            }
    }
    free(Id); free(P); free(PU); free(pe); free(Z); free(HZ); free(Hs); free(Us);
    if (rc != AIM_OK) aim_mag_space_free(sp);
    return rc;
}

static int32_t aim_mag_space_count_near(void *context, double energy, double tol, int32_t *count_out)
{
    const aim_mag_space *sp = context;
    const int32_t n = sp->mode ? sp->n_eig : sp->d;
    int32_t c = 0;
    /* the matrix-free spectrum is only the lowest n_eig states: it must reach past energy + tol to count them all */
    if (sp->mode && !sp->complete && !(sp->E[n - 1] > energy + tol)) return AIM_ERR_RANGE;
    for (int32_t j = 0; j < n; ++j) if (fabs(sp->E[j] - energy) <= tol) ++c;
    *count_out = c;
    return AIM_OK;
}

static int32_t aim_mag_space_min_outside_gap(void *context, double energy, double tol, double soft, int32_t n_ens,
                                              const double *ens_E, double *gap_out)
{
    const aim_mag_space *sp = context;
    const int32_t n = sp->mode ? sp->n_eig : sp->d;
    *gap_out = NAN;
    if (sp->mode && !sp->complete && (n <= 0 || !(sp->E[n - 1] > energy + soft))) return AIM_ERR_RANGE;
    double best = INFINITY;
    for (int32_t j = 0; j < n; ++j) {
        const double g = fabs(sp->E[j] - energy);
        if (!(g > tol && g < soft)) continue;
        int in_ens = 0;
        for (int32_t e = 0; e < n_ens; ++e)
            if (fabs(sp->E[j] - ens_E[e]) <= tol) { in_ens = 1; break; }
        if (!in_ens && g < best) best = g;
    }
    if (isfinite(best)) *gap_out = best;
    return AIM_OK;
}

/* out = R rhs on the dense spectrum: sum over the eigenstates that are neither in the span of the excluded vectors nor
 * degenerate with `energy` (they are the excluded cluster, and its components of rhs and out vanish by projection). */
static int32_t aim_mag_space_apply_R_dense(void *context, double energy, int32_t n_excl, const double *excl, int32_t n_vec,
                                           const double *rhs, double *out, double *residual_max)
{
    aim_mag_space *sp = context;
    const int32_t n = sp->n_det;
    double *perp = malloc((size_t)n * sizeof(double)), *hx = malloc((size_t)n * sizeof(double));
    double *coef = malloc((size_t)sp->d * sizeof(double));
    if (!perp || !hx || !coef) { free(perp); free(hx); free(coef); return AIM_ERR_NOMEM; }
    double worst = 0.0;
    int32_t status = AIM_OK;
    for (int32_t v = 0; v < n_vec; ++v) {
        const double *r = rhs + (size_t)v * (size_t)n;
        double *x = out + (size_t)v * (size_t)n;
        memcpy(perp, r, (size_t)n * sizeof(double));
        for (int32_t e = 0; e < n_excl; ++e) {
            const double *ev = excl + (size_t)e * (size_t)n;
            double dot = 0.0;
            for (int32_t i = 0; i < n; ++i) dot += ev[i] * perp[i];
            for (int32_t i = 0; i < n; ++i) perp[i] -= dot * ev[i];
        }
        memset(x, 0, (size_t)n * sizeof(double));
        double rmax = 0.0, pmax = 0.0;
        for (int32_t i = 0; i < n; ++i) { rmax = fmax(rmax, fabs(r[i])); pmax = fmax(pmax, fabs(perp[i])); }
        if (!(pmax > 0.0) || pmax <= 1e-12 * fmax(rmax, 1.0)) continue;
        for (int32_t j = 0; j < sp->d; ++j) {
            const double *vj = sp->V + (size_t)j * (size_t)n;
            double dot = 0.0;
            for (int32_t i = 0; i < n; ++i) dot += vj[i] * perp[i];
            coef[j] = dot;
            if (fabs(sp->E[j] - energy) <= sp->tol) continue;
            const double f = dot / (sp->E[j] - energy);
            for (int32_t i = 0; i < n; ++i) x[i] += f * vj[i];
        }
        for (int32_t e = 0; e < n_excl; ++e) {
            const double *ev = excl + (size_t)e * (size_t)n;
            double dot = 0.0;
            for (int32_t i = 0; i < n; ++i) dot += ev[i] * x[i];
            for (int32_t i = 0; i < n; ++i) x[i] -= dot * ev[i];
        }
        int finite_ok = 1;
        double xnorm = 0.0;
        for (int32_t i = 0; i < n; ++i) {
            if (!isfinite(x[i])) { finite_ok = 0; break; }
            xnorm = fmax(xnorm, fabs(x[i]));
        }
        /* the residual of (H - energy) x = perp - (its components on the skipped eigenstates), by an independent matvec */
        aim_mag_space_matvec(sp, 1, x, hx);
        double res = 0.0;
        for (int32_t i = 0; i < n; ++i) {
            double target = perp[i];
            for (int32_t j = 0; j < sp->d; ++j)
                if (fabs(sp->E[j] - energy) <= sp->tol) target -= coef[j] * sp->V[(size_t)j * (size_t)n + (size_t)i];
            const double d = fabs(hx[i] - energy * x[i] - target);
            if (!isfinite(d)) { finite_ok = 0; res = NAN; break; }
            if (d > res) res = d;
        }
        const double ref_scale = fmax(pmax, rmax);
        if (!finite_ok || !(ref_scale > 0.0 ? (res <= 1e-9 * ref_scale + 1e-12 * (1.0 + fabs(energy)) * xnorm) : (res <= 1e-12))) {
            aim_error_detail_set("mag_ci_residual: dense resolvent residual %.3e (rhs %.3e)", res, ref_scale);
            status = AIM_ERR_PRECISION;
            break;
        }
        worst = fmax(worst, res);
    }
    sp->residual_max = fmax(sp->residual_max, worst);
    *residual_max = worst;
    free(perp); free(hx); free(coef);
    return status;
}


/* ---- the matrix-free route (n_det above the dense limit): Davidson spectrum for the gaps, projected preconditioned MINRES
 * for the resolvent. H and the exact spin projector come from the sector; nothing of size n_det^2 is formed. ---------- */
static int32_t aim_mag_h_apply(void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    const aim_mag_space *sp = context;
    if (!sp || n_det != sp->n_det || n_vec < 1) return AIM_ERR_ARG;
    aim_mag_space_matvec(sp, n_vec, in, out);
    return AIM_OK;
}

static int32_t aim_mag_spin_apply(void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    const aim_mag_space *sp = context;
    if (!sp || n_det != sp->n_det || n_vec < 1) return AIM_ERR_ARG;
    return aim_gas_ensemble_ci_spin_project((void *)sp->sector, n_det, n_vec, in, out);
}

static int32_t aim_mag_identity_apply(void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    (void)context;
    if (n_det < 1 || n_vec < 1) return AIM_ERR_ARG;
    if (in != out) memcpy(out, in, (size_t)n_det * (size_t)n_vec * sizeof(double));
    return AIM_OK;
}

/* the lowest states of the exact-spin space, enough of them to pass e_max by at least max(1e-4, tol) and two more states */
static int32_t aim_mag_space_build_free(aim_ctx *ctx, aim_mag_space *sp, const aim_gas_ensemble_ci_sector *sector, const double *h_eff,
                                        const double *eri, double tol, double e_max)
{
    const int32_t n = sector->n_det;
    if (n <= 128) {
        /* Matches mo.dense_limit so small exact-spin subspaces (e.g. n=36, S=2 with dim 1) never ask Davidson for too many roots. */
        const int32_t drc = aim_mag_space_build_dense(ctx, sp, sector, h_eff, eri, tol);
        if (drc != AIM_OK) return drc;
        free(sp->V);
        sp->V = NULL;
        sp->mode = 1; sp->n_eig = sp->d; sp->complete = 1;
        return AIM_OK;
    }
    const double margin = fmax(1e-4, tol);
    memset(sp, 0, sizeof(*sp));
    sp->ctx = ctx;
    sp->two_S = sector->two_spin_S; sp->n_det = n; sp->mode = 1; sp->sector = sector; sp->h_eff = h_eff; sp->eri = eri; sp->tol = tol;
    sp->diag = malloc((size_t)n * sizeof(double));
    if (!sp->diag) return AIM_ERR_NOMEM;
    aim_gas_ci_build_diag(&sector->topo, sector->det_a, sector->det_b, h_eff, eri, 0.0, 0.0, sp->diag);
    int32_t want = 8 < n ? 8 : n, rc = AIM_ERR_CONVERGE;
    for (int attempt = 0; attempt < 5 && rc != AIM_OK; ++attempt, want *= 2) {
        if (want > n) want = n;
        double *E = malloc((size_t)want * sizeof(double)), *V = malloc((size_t)want * (size_t)n * sizeof(double));
        double *res = malloc((size_t)want * sizeof(double)), *ov = malloc((size_t)want * sizeof(double));
        int32_t *ord = malloc((size_t)want * sizeof(int32_t)), *lab = malloc((size_t)want * sizeof(int32_t));
        if (!E || !V || !res || !ov || !ord || !lab) { free(E); free(V); free(res); free(ov); free(ord); free(lab); return AIM_ERR_NOMEM; }
        aim_gas_ci_multiroot_options mo;
        memset(&mo, 0, sizeof(mo));
        mo.n_roots = want; mo.spin_project = aim_mag_spin_apply; mo.diagonal_preconditioner = sp->diag;
        mo.max_iterations = 300; mo.max_subspace = want * 4 + 24 > n ? n : want * 4 + 24;
        mo.dense_limit = 128; mo.residual_tolerance = 1e-10;
        aim_gas_ci_multiroot_report mr;
        int32_t src = aim_gas_ci_multiroot_solve(n, aim_mag_h_apply, aim_mag_identity_apply, sp, &mo, E, V, res, ord, lab, ov, &mr);
        if (src == AIM_OK && (want == n || E[want - 1] > e_max + margin)) {
            /* two states beyond e_max + max(1e-4, tol), so degenerate partners and soft-gap outside states are visible */
            int32_t above = 0;
            for (int32_t k = 0; k < want; ++k) if (E[k] > e_max + margin) ++above;
            if (want == n || above >= 2) {
                sp->E = E; sp->n_eig = want; sp->d = want; sp->complete = want == n;
                free(V); free(res); free(ov); free(ord); free(lab);
                rc = AIM_OK;
                break;
            }
        }
        free(E); free(V); free(res); free(ov); free(ord); free(lab);
        rc = src == AIM_OK || src == AIM_ERR_CONVERGE ? AIM_ERR_CONVERGE : src;
        if (want == n) break;
    }
    if (rc != AIM_OK) { free(sp->diag); sp->diag = NULL; }
    return rc;
}

typedef struct aim_mag_project_job {
    const aim_mag_space *sp;
    int32_t n_excl;
    const double *excl;
    double *v;
    double *work;
    int32_t *errs;
} aim_mag_project_job;

static void aim_mag_project_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_mag_project_job *job = arg;
    const aim_mag_space *sp = job->sp;
    const int32_t n = sp->n_det;
    const int32_t cnt = (int32_t)(end - begin);
    const size_t off = (size_t)begin * (size_t)n;
    const int32_t rc = aim_gas_ensemble_ci_spin_project((void *)sp->sector, n, cnt, job->v + off, job->work + off);
    if (rc != AIM_OK) { job->errs[begin] = rc; return; }
    memcpy(job->v + off, job->work + off, (size_t)n * (size_t)cnt * sizeof(double));
    for (int32_t k = 0; k < cnt; ++k)
        for (int32_t e = 0; e < job->n_excl; ++e) {
            const double *ev = job->excl + (size_t)e * (size_t)n;
            double *vk = job->v + off + (size_t)k * (size_t)n, dot = 0.0;
            for (int32_t i = 0; i < n; ++i) dot += ev[i] * vk[i];
            for (int32_t i = 0; i < n; ++i) vk[i] -= dot * ev[i];
        }
}

/* P v for a batch: the exact spin projector, then the span of the excluded orthonormal vectors removed */
static int32_t aim_mag_project_batch(const aim_mag_space *sp, int32_t n_excl, const double *excl, int32_t n_vec, double *v, double *work)
{
    if (sp->ctx && n_vec > 1) {
        int32_t *errs = calloc((size_t)n_vec, sizeof(int32_t));
        if (errs) {
            aim_mag_project_job job = {sp, n_excl, excl, v, work, errs};
            aim_parallel_for(sp->ctx, (aim_int)n_vec, aim_mag_project_worker, &job);
            int32_t rc = AIM_OK;
            for (int32_t k = 0; k < n_vec; ++k)
                if (errs[k] != AIM_OK) { rc = errs[k]; break; }
            free(errs);
            return rc;
        }
    }
    const int32_t n = sp->n_det;
    int32_t rc = aim_gas_ensemble_ci_spin_project((void *)sp->sector, n, n_vec, v, work);
    if (rc != AIM_OK) return rc;
    memcpy(v, work, (size_t)n * (size_t)n_vec * sizeof(double));
    for (int32_t k = 0; k < n_vec; ++k)
        for (int32_t e = 0; e < n_excl; ++e) {
            const double *ev = excl + (size_t)e * (size_t)n;
            double *vk = v + (size_t)k * (size_t)n, dot = 0.0;
            for (int32_t i = 0; i < n; ++i) dot += ev[i] * vk[i];
            for (int32_t i = 0; i < n; ++i) vk[i] -= dot * ev[i];
        }
    return AIM_OK;
}

/* out = (P (H - E) P) x_in applied to the vectors of `act` (indices into the batch), results in y */
static int32_t aim_mag_minres_op(const aim_mag_space *sp, double energy, int32_t n_excl, const double *excl, int32_t n_act,
                                 const double *vin, double *yout, double *work)
{
    const int32_t n = sp->n_det;
    aim_mag_space_matvec(sp, n_act, vin, yout);
    for (size_t i = 0; i < (size_t)n_act * (size_t)n; ++i) yout[i] -= energy * vin[i];
    return aim_mag_project_batch(sp, n_excl, excl, n_act, yout, work);
}

static int32_t aim_mag_space_apply_R_free(void *context, double energy, int32_t n_excl, const double *excl, int32_t n_vec,
                                          const double *rhs, double *out, double *residual_max)
{
    aim_mag_space *sp = context;
    const int32_t n = sp->n_det;
    const size_t nv = (size_t)n_vec, nd = (size_t)n, tot = nv * nd;
    const double floor = 0.05;
    double *b = malloc(tot * sizeof(double)), *x = calloc(tot, sizeof(double)), *r1 = malloc(tot * sizeof(double));
    double *r2 = malloc(tot * sizeof(double)), *y = malloc(tot * sizeof(double)), *w = calloc(tot, sizeof(double));
    double *w1 = calloc(tot, sizeof(double)), *w2 = calloc(tot, sizeof(double)), *v = malloc(tot * sizeof(double));
    double *vb = malloc(tot * sizeof(double)), *yb = malloc(tot * sizeof(double)), *work = malloc(tot * sizeof(double));
    double *minv = malloc(nd * sizeof(double));
    double *oldb = calloc(nv, sizeof(double)), *beta = calloc(nv, sizeof(double)), *beta1 = calloc(nv, sizeof(double));
    double *nb0 = calloc(nv, sizeof(double)), *alfas = calloc(nv, sizeof(double));
    double *pb = malloc(tot * sizeof(double));
    double *dbar = calloc(nv, sizeof(double)), *epsln = calloc(nv, sizeof(double)), *phibar = calloc(nv, sizeof(double));
    double *cs = malloc(nv * sizeof(double)), *sn = calloc(nv, sizeof(double));
    int32_t *active = calloc(nv, sizeof(int32_t));
    int32_t rc = AIM_OK;
    if (!b || !x || !r1 || !r2 || !y || !w || !w1 || !w2 || !v || !vb || !yb || !work || !minv || !oldb || !beta || !beta1 || !nb0 || !alfas || !pb ||
        !dbar || !epsln || !phibar || !cs || !sn || !active) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t i = 0; i < n; ++i) minv[i] = 1.0 / fmax(fabs(sp->diag[i] - energy), floor);
    const double tolr = 1e-12;     /* the relative accuracy asked of every solve */
    memcpy(b, rhs, tot * sizeof(double));
    for (size_t k = 0; k < nv; ++k) {
        double nn = 0.0;
        for (size_t i = 0; i < nd; ++i) nn += b[k * nd + i] * b[k * nd + i] * minv[i];
        nb0[k] = sqrt(nn);         /* the scale of the source as it was given, before the projections */
    }
    rc = aim_mag_project_batch(sp, n_excl, excl, n_vec, b, work);
    if (rc != AIM_OK) goto done;
    /* The preconditioner acts inside the projected space: the Lanczos vectors are P M^-1 r, so that they stay in the range of P and the
     * operator P (H - E) P is applied to them as the symmetric operator that MINRES requires. With the preconditioned vector M^-1 r alone,
     * its component along the excluded root c is not small, and (H - E) c is the residual of the CI vector (1e-8 for a state that
     * the orbital optimization has stopped at 3e-7), so the one-sided projection of the product is not symmetric to that order. */
    for (size_t k = 0; k < nv; ++k)
        for (size_t i = 0; i < nd; ++i) y[k * nd + i] = minv[i] * b[k * nd + i];
    rc = aim_mag_project_batch(sp, n_excl, excl, n_vec, y, work);
    if (rc != AIM_OK) goto done;
    for (size_t k = 0; k < nv; ++k) {
        cs[k] = -1.0;
        memcpy(r1 + k * nd, b + k * nd, nd * sizeof(double));
        memcpy(r2 + k * nd, b + k * nd, nd * sizeof(double));
        double nn = 0.0;
        for (size_t i = 0; i < nd; ++i) nn += b[k * nd + i] * y[k * nd + i];
        beta1[k] = sqrt(fmax(nn, 0.0));
        beta[k] = beta1[k];
        phibar[k] = beta1[k];
        /* a source that the projections reduce below the accuracy asked of the solve, relative to the source as it was given, is zero
         * to that accuracy (x = 0 leaves the residual below tolr times the scale of the equation): iterating on it would only amplify
         * the rounding of the projections along the null directions of the projected operator */
        active[k] = beta1[k] > tolr * nb0[k];
    }
    const int32_t max_it = 800;
    int32_t it = 0;
    for (it = 1; it <= max_it; ++it) {
        int32_t n_act = 0;
        for (size_t k = 0; k < nv; ++k) {
            if (!active[k]) continue;
            const double s = 1.0 / beta[k];
            for (size_t i = 0; i < nd; ++i) v[k * nd + i] = s * y[k * nd + i];
            memcpy(vb + (size_t)n_act * nd, v + k * nd, nd * sizeof(double));
            ++n_act;
        }
        if (n_act == 0) break;
        rc = aim_mag_minres_op(sp, energy, n_excl, excl, n_act, vb, yb, work);
        if (rc != AIM_OK) goto done;
        int32_t slot = 0;
        for (size_t k = 0; k < nv; ++k) {
            if (!active[k]) continue;
            double *yk = y + k * nd;
            memcpy(yk, yb + (size_t)slot * nd, nd * sizeof(double));
            const double *vk = v + k * nd;
            if (it >= 2) { const double f = beta[k] / oldb[k]; for (size_t i = 0; i < nd; ++i) yk[i] -= f * r1[k * nd + i]; }
            double alfa = 0.0;
            for (size_t i = 0; i < nd; ++i) alfa += vk[i] * yk[i];
            { const double f = alfa / beta[k]; for (size_t i = 0; i < nd; ++i) yk[i] -= f * r2[k * nd + i]; }
            alfas[k] = alfa;
            memcpy(r1 + k * nd, r2 + k * nd, nd * sizeof(double));
            memcpy(r2 + k * nd, yk, nd * sizeof(double));
            double *pk = pb + (size_t)slot * nd;
            for (size_t i = 0; i < nd; ++i) pk[i] = minv[i] * yk[i];
            ++slot;
        }
        rc = aim_mag_project_batch(sp, n_excl, excl, n_act, pb, work);
        if (rc != AIM_OK) goto done;
        slot = 0;
        for (size_t k = 0; k < nv; ++k) {
            if (!active[k]) continue;
            double *yk = y + k * nd;
            memcpy(yk, pb + (size_t)slot * nd, nd * sizeof(double));
            ++slot;
            const double *vk = v + k * nd;
            const double alfa = alfas[k];
            double nn = 0.0;
            for (size_t i = 0; i < nd; ++i) nn += r2[k * nd + i] * yk[i];
            oldb[k] = beta[k];
            beta[k] = sqrt(fmax(nn, 0.0));
            const double oldeps = epsln[k];
            const double delta = cs[k] * dbar[k] + sn[k] * alfa;
            const double gbar = sn[k] * dbar[k] - cs[k] * alfa;
            epsln[k] = sn[k] * beta[k];
            dbar[k] = -cs[k] * beta[k];
            double gamma = sqrt(gbar * gbar + beta[k] * beta[k]);
            if (gamma < 1e-300) gamma = 1e-300;
            cs[k] = gbar / gamma;
            sn[k] = beta[k] / gamma;
            const double phi = cs[k] * phibar[k];
            phibar[k] = sn[k] * phibar[k];
            const double denom = 1.0 / gamma;
            double *wk = w + k * nd, *w1k = w1 + k * nd, *w2k = w2 + k * nd, *xk = x + k * nd;
            memcpy(w1k, w2k, nd * sizeof(double));
            memcpy(w2k, wk, nd * sizeof(double));
            for (size_t i = 0; i < nd; ++i) {
                wk[i] = (vk[i] - oldeps * w1k[i] - delta * w2k[i]) * denom;
                xk[i] += phi * wk[i];
            }
            if (fabs(phibar[k]) <= tolr * beta1[k] || beta[k] <= 1e-300) active[k] = 0;
        }
    }
    sp->minres_iterations = it > sp->minres_iterations ? it : sp->minres_iterations;
    /* the true residual of the projected equation, with the final x */
    memcpy(vb, x, tot * sizeof(double));
    rc = aim_mag_project_batch(sp, n_excl, excl, n_vec, vb, work);
    if (rc != AIM_OK) goto done;
    rc = aim_mag_minres_op(sp, energy, n_excl, excl, n_vec, vb, yb, work);
    if (rc != AIM_OK) goto done;
    /* The acceptance is relative to the source, in the norm that MINRES minimizes, as the stopping value (tolr) is: the equation is
     * linear in its source, whose scale is that of the operator that made it. The true residual is recomputed with the final x and
     * must be within three orders of the stopping value; the allowance is for the difference between the recursive residual of MINRES
     * and the true one. The source scale of a vector is the larger of its projected norm and its norm as given, as in the screen that
     * sets the vectors of rounding size to zero. */
    double worst = 0.0;
    for (size_t k = 0; k < nv; ++k) {
        double rr = 0.0;
        for (size_t i = 0; i < nd; ++i) {
            const double d = yb[k * nd + i] - b[k * nd + i];
            rr += minv[i] * d * d;
        }
        rr = sqrt(rr);
        const double scale = fmax(beta1[k], nb0[k]);
        worst = fmax(worst, scale > 0.0 ? rr / scale : rr);
    }
    memcpy(out, vb, tot * sizeof(double));
    sp->residual_max = fmax(sp->residual_max, worst);
    *residual_max = worst;
    if (!(worst < 1e-9)) {
        aim_error_detail_set("mag_ci_residual: projected MINRES left a residual of %.3e of its source in |(H-E)x-b| after %d iterations "
                             "(%d right-hand sides, %d excluded)", worst, (int)it, (int)n_vec, (int)n_excl);
        rc = AIM_ERR_PRECISION;
    }
done:
    free(b); free(x); free(r1); free(r2); free(y); free(w); free(w1); free(w2); free(v); free(vb); free(yb); free(work);
    free(minv); free(oldb); free(beta); free(beta1); free(nb0); free(alfas); free(pb); free(dbar); free(epsln); free(phibar); free(cs); free(sn); free(active);
    return rc;
}

static int32_t aim_mag_space_apply_R(void *context, double energy, int32_t n_excl, const double *excl, int32_t n_vec,
                                     const double *rhs, double *out, double *residual_max)
{
    const aim_mag_space *sp = context;
    return sp->mode ? aim_mag_space_apply_R_free(context, energy, n_excl, excl, n_vec, rhs, out, residual_max)
                    : aim_mag_space_apply_R_dense(context, energy, n_excl, excl, n_vec, rhs, out, residual_max);
}

/* ====================================================================================================================
 * 3. The dense-MO engine. Every tensor of the family is held in the full MO basis (the compact bases of aim are small):
 * rotations act by their slot rule on h and (pq|rs), the CI Hamiltonian sees only the effective active integrals
 *   E_core = 2 sum_i h_ii + sum_ij (2 g_iijj - g_ijji),
 *   hE_tu  = h_tu + sum_i (2 g_tuii - g_tiiu),      ga = g[act]^4,
 * which are linear in (h, g), so the first and second derivatives of H_CI are the same map applied to the first and
 * second derivatives of (h, g). With M = i T (T real symmetric, two entries) the first derivative of (h, g) is i times
 * the A-type tensors (hA, gA) below, the second derivative along another T' is real: hS = [T', hA] and gS by the slot rule.
 * ================================================================================================================== */
#define AIM_MAG_I4(n, a, b, c, d) ((((size_t)(a) * (size_t)(n) + (size_t)(b)) * (size_t)(n) + (size_t)(c)) * (size_t)(n) + (size_t)(d))

/* first derivative of (h, g) along i T(p,q): (hA, gA) = ([h,T]-like, slot rule), see CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF */
static void aim_mag_rot_first(int n, int p, int q, const double *h, const double *g, double *hA, double *gA)
{
    const size_t n2 = (size_t)n * (size_t)n, n4 = n2 * n2;
    memset(hA, 0, n2 * sizeof(double));
    memset(gA, 0, n4 * sizeof(double));
    for (int a = 0; a < n; ++a) {
        hA[(size_t)a * (size_t)n + (size_t)q] += h[(size_t)a * (size_t)n + (size_t)p];
        hA[(size_t)a * (size_t)n + (size_t)p] += h[(size_t)a * (size_t)n + (size_t)q];
    }
    for (int b = 0; b < n; ++b) {
        hA[(size_t)p * (size_t)n + (size_t)b] -= h[(size_t)q * (size_t)n + (size_t)b];
        hA[(size_t)q * (size_t)n + (size_t)b] -= h[(size_t)p * (size_t)n + (size_t)b];
    }
    for (int x = 0; x < n; ++x) for (int y = 0; y < n; ++y) for (int z = 0; z < n; ++z) {
        gA[AIM_MAG_I4(n, p, x, y, z)] -= g[AIM_MAG_I4(n, q, x, y, z)];
        gA[AIM_MAG_I4(n, q, x, y, z)] -= g[AIM_MAG_I4(n, p, x, y, z)];
        gA[AIM_MAG_I4(n, x, p, y, z)] += g[AIM_MAG_I4(n, x, q, y, z)];
        gA[AIM_MAG_I4(n, x, q, y, z)] += g[AIM_MAG_I4(n, x, p, y, z)];
        gA[AIM_MAG_I4(n, x, y, p, z)] -= g[AIM_MAG_I4(n, x, y, q, z)];
        gA[AIM_MAG_I4(n, x, y, q, z)] -= g[AIM_MAG_I4(n, x, y, p, z)];
        gA[AIM_MAG_I4(n, x, y, z, p)] += g[AIM_MAG_I4(n, x, y, z, q)];
        gA[AIM_MAG_I4(n, x, y, z, q)] += g[AIM_MAG_I4(n, x, y, z, p)];
    }
}

/* effective active integrals of a dense (h, g): core energy, hE[na*na], ga[na^4] */
static void aim_mag_core_eff(int n, int ni, int na, const double *h, const double *g, double *ec, double *hE, double *ga)
{
    double e = 0.0;
    for (int i = 0; i < ni; ++i) {
        e += 2.0 * h[(size_t)i * (size_t)n + (size_t)i];
        for (int j = 0; j < ni; ++j) e += 2.0 * g[AIM_MAG_I4(n, i, i, j, j)] - g[AIM_MAG_I4(n, i, j, j, i)];
    }
    if (ec) *ec = e;
    for (int t = 0; t < na; ++t)
        for (int u = 0; u < na; ++u) {
            double v = h[(size_t)(ni + t) * (size_t)n + (size_t)(ni + u)];
            for (int i = 0; i < ni; ++i)
                v += 2.0 * g[AIM_MAG_I4(n, ni + t, ni + u, i, i)] - g[AIM_MAG_I4(n, ni + t, i, i, ni + u)];
            hE[(size_t)t * (size_t)na + (size_t)u] = v;
        }
    for (int t = 0; t < na; ++t) for (int u = 0; u < na; ++u) for (int v = 0; v < na; ++v) for (int x = 0; x < na; ++x)
        ga[AIM_MAG_I4(na, t, u, v, x)] = g[AIM_MAG_I4(n, ni + t, ni + u, ni + v, ni + x)];
}

/* second derivative: the slot rule of T(p,q) applied to the A-type pair (hA, gA) of a first derivative */
static inline double aim_mag_hS(int n, int p, int q, const double *hA, int a, int b)
{
    double v = 0.0;
    if (a == p) v += hA[(size_t)q * (size_t)n + (size_t)b]; else if (a == q) v += hA[(size_t)p * (size_t)n + (size_t)b];
    if (b == q) v -= hA[(size_t)a * (size_t)n + (size_t)p]; else if (b == p) v -= hA[(size_t)a * (size_t)n + (size_t)q];
    return v;
}

static inline double aim_mag_gS(int n, int p, int q, const double *gA, int a, int b, int c, int d)
{
    double v = 0.0;
    if (a == p) v += gA[AIM_MAG_I4(n, q, b, c, d)]; else if (a == q) v += gA[AIM_MAG_I4(n, p, b, c, d)];
    if (b == p) v -= gA[AIM_MAG_I4(n, a, q, c, d)]; else if (b == q) v -= gA[AIM_MAG_I4(n, a, p, c, d)];
    if (c == p) v += gA[AIM_MAG_I4(n, a, b, q, d)]; else if (c == q) v += gA[AIM_MAG_I4(n, a, b, p, d)];
    if (d == p) v -= gA[AIM_MAG_I4(n, a, b, c, q)]; else if (d == q) v -= gA[AIM_MAG_I4(n, a, b, c, p)];
    return v;
}

static void aim_mag_second_core_eff(int n, int ni, int na, int p, int q, const double *hA, const double *gA,
                                    double *ec, double *hE, double *ga)
{
    double e = 0.0;
    for (int i = 0; i < ni; ++i) {
        e += 2.0 * aim_mag_hS(n, p, q, hA, i, i);
        for (int j = 0; j < ni; ++j)
            e += 2.0 * aim_mag_gS(n, p, q, gA, i, i, j, j) - aim_mag_gS(n, p, q, gA, i, j, j, i);
    }
    *ec = e;
    for (int t = 0; t < na; ++t)
        for (int u = 0; u < na; ++u) {
            double v = aim_mag_hS(n, p, q, hA, ni + t, ni + u);
            for (int i = 0; i < ni; ++i)
                v += 2.0 * aim_mag_gS(n, p, q, gA, ni + t, ni + u, i, i) - aim_mag_gS(n, p, q, gA, ni + t, i, i, ni + u);
            hE[(size_t)t * (size_t)na + (size_t)u] = v;
        }
    const int act_p = p >= ni && p < ni + na, act_q = q >= ni && q < ni + na;
    if (!act_p && !act_q) { memset(ga, 0, (size_t)na * (size_t)na * (size_t)na * (size_t)na * sizeof(double)); return; }
    for (int t = 0; t < na; ++t) for (int u = 0; u < na; ++u) for (int v = 0; v < na; ++v) for (int x = 0; x < na; ++x)
        ga[AIM_MAG_I4(na, t, u, v, x)] = aim_mag_gS(n, p, q, gA, ni + t, ni + u, ni + v, ni + x);
}

/* ---- dense transformations ---- */
static int32_t aim_mag_trans2(int n, int nao, const double *C, const double *X, double *out, double *tmp)
{
    int32_t rc = aim_dgemm(0, 0, n, nao, nao, 1.0, C, X, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n, n, nao, 1.0, tmp, C, 0.0, out);
    return rc;
}

/* g_mo[pqrs] = sum C[p][mu] C[q][nu] C[r][rho] C[s][sigma] g[mu nu rho sigma]; t1 holds n nao^3, t2 n^2 nao^2 doubles */
static int32_t aim_mag_trans4(int n, int nao, const double *C, const double *g_ao, double *g_mo, double *t1, double *t2)
{
    const size_t nao2 = (size_t)nao * (size_t)nao, nao3 = nao2 * (size_t)nao;
    if (nao3 > (size_t)INT32_MAX) return AIM_ERR_RANGE;
    int32_t rc = aim_dgemm(0, 0, n, (int32_t)nao3, nao, 1.0, C, g_ao, 0.0, t1);
    for (int p = 0; p < n && rc == AIM_OK; ++p)
        rc = aim_dgemm(0, 0, n, (int32_t)nao2, nao, 1.0, C, t1 + (size_t)p * nao3, 0.0, t2 + (size_t)p * (size_t)n * nao2);
    for (int p = 0; p < n && rc == AIM_OK; ++p)
        for (int q = 0; q < n && rc == AIM_OK; ++q)
            rc = aim_dgemm(0, 0, n, nao, nao, 1.0, C, t2 + ((size_t)p * (size_t)n + (size_t)q) * nao2, 0.0,
                           t1 + ((size_t)p * (size_t)n + (size_t)q) * (size_t)n * (size_t)nao);
    if (rc == AIM_OK) {
        const size_t n3 = (size_t)n * (size_t)n * (size_t)n;
        if (n3 > (size_t)INT32_MAX) return AIM_ERR_RANGE;
        rc = aim_dgemm(0, 1, (int32_t)n3, n, nao, 1.0, t1, C, 0.0, g_mo);
    }
    return rc;
}

/* u = G - 1/2 [ s_pt g_tqrs + s_tq g_ptrs + s_rt g_pqts + s_ts g_pqrt ]  (the symmetric connection of CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF (a)) */
static int32_t aim_mag_u_connection(int n, const double *s, const double *g, const double *G, double *u, double *tmp)
{
    const size_t n2 = (size_t)n * (size_t)n, n3 = n2 * (size_t)n, n4 = n3 * (size_t)n;
    if (n3 > (size_t)INT32_MAX) return AIM_ERR_RANGE;
    memcpy(u, G, n4 * sizeof(double));
    int32_t rc = aim_dgemm(0, 0, n, (int32_t)n3, n, 1.0, s, g, 0.0, tmp);                /* s_pt g_tqrs */
    if (rc == AIM_OK) for (size_t i = 0; i < n4; ++i) u[i] -= 0.5 * tmp[i];
    for (int p = 0; p < n && rc == AIM_OK; ++p)                                            /* s_tq g_ptrs */
        rc = aim_dgemm(1, 0, n, (int32_t)n2, n, 1.0, s, g + (size_t)p * n3, 0.0, tmp + (size_t)p * n3);
    if (rc == AIM_OK) for (size_t i = 0; i < n4; ++i) u[i] -= 0.5 * tmp[i];
    for (int p = 0; p < n && rc == AIM_OK; ++p)                                            /* s_rt g_pqts */
        for (int q = 0; q < n && rc == AIM_OK; ++q)
            rc = aim_dgemm(0, 0, n, n, n, 1.0, s, g + ((size_t)p * (size_t)n + (size_t)q) * n2, 0.0,
                           tmp + ((size_t)p * (size_t)n + (size_t)q) * n2);
    if (rc == AIM_OK) for (size_t i = 0; i < n4; ++i) u[i] -= 0.5 * tmp[i];
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, (int32_t)n3, n, n, 1.0, g, s, 0.0, tmp);       /* s_ts g_pqrt */
    if (rc == AIM_OK) for (size_t i = 0; i < n4; ++i) u[i] -= 0.5 * tmp[i];
    return rc;
}

/* ---- the engine ---- */
typedef struct aim_mag_group {          /* the roots of one exact-spin determinant space */
    aim_mag_space space;
    int32_t n_root;                     /* all requested roots in this space (X rows, delta) */
    int32_t *root;                      /* [n_root] global root indices */
    double *rvec;                       /* [n_root][n_det] their CI vectors */
    int32_t n_w;                        /* weighted roots (weight > 0) */
    double *wvec;                       /* [n_w][n_det] */
    double *ww;                         /* [n_w] weights */
} aim_mag_group;

typedef struct aim_mag_engine {
    aim_ctx *ctx;
    int32_t n, ni, na, nao, n_pair, n_root, n_group, n_thread;
    const double *C;                    /* [n][nao] */
    double *h, *g;                      /* [n^2], [n^4] */
    double *t_tot[3], *u_tot[3];        /* connection-corrected field integrals (A-type) */
    int32_t *pp, *pq;                   /* the non-redundant pairs, p < q */
    aim_mag_group *group;               /* [n_group] */
    int32_t *root_group;                /* [n_root] */
    int32_t *root_slot;                 /* [n_root] position within its group */
    double W;                           /* sum of the weights */
    double *X;                          /* [n_root][n_pair][n_det of its group] */
    size_t *x_offset;                   /* [n_root] */
    double *Z;                          /* [n_root][3][n_det] */
    size_t *z_offset;                   /* [n_root] */
    double *A, *gvec;                   /* [n_pair^2], [3][n_pair] */
    int32_t full_hessian;               /* 1: all of A, 0: the lower triangle and a sample of the upper one */
    int32_t status;
} aim_mag_engine;

typedef struct aim_mag_scratch {
    double *gA, *hA, *hE, *ga, *dh, *dg, *diag, *vout;
} aim_mag_scratch;

static void aim_mag_scratch_free(aim_mag_scratch *s)
{
    if (!s) return;
    free(s->gA); free(s->hA); free(s->hE); free(s->ga); free(s->dh); free(s->dg); free(s->diag); free(s->vout);
    memset(s, 0, sizeof(*s));
}

static int32_t aim_mag_scratch_alloc(const aim_mag_engine *e, aim_mag_scratch *s)
{
    const size_t n = (size_t)e->n, na = (size_t)e->na;
    size_t nd_max = 0, nr_max = 1;
    for (int32_t g = 0; g < e->n_group; ++g) {
        nd_max = (size_t)e->group[g].space.n_det > nd_max ? (size_t)e->group[g].space.n_det : nd_max;
        const size_t k = (size_t)(e->group[g].n_root > e->group[g].n_w ? e->group[g].n_root : e->group[g].n_w);
        nr_max = k > nr_max ? k : nr_max;
    }
    memset(s, 0, sizeof(*s));
    s->gA = malloc(n * n * n * n * sizeof(double)); s->hA = malloc(n * n * sizeof(double));
    s->hE = malloc(na * na * sizeof(double)); s->ga = malloc(na * na * na * na * sizeof(double));
    s->dh = malloc(na * na * sizeof(double)); s->dg = malloc(na * na * na * na * sizeof(double));
    s->diag = malloc(nd_max * sizeof(double)); s->vout = malloc(nd_max * nr_max * sizeof(double));
    if (!s->gA || !s->hA || !s->hE || !s->ga || !s->dh || !s->dg || !s->diag || !s->vout) {
        aim_mag_scratch_free(s);
        return AIM_ERR_NOMEM;
    }
    return AIM_OK;
}

/* sum_i w_i <c_i| H_CI(ec, hE, ga) |c_i> for the second-order tensors of T(p,q) applied to the A-type pair (hA, gA) */
static double aim_mag_second_expect(const aim_mag_engine *e, aim_mag_scratch *s, int p, int q, const double *hA, const double *gA)
{
    double ec = 0.0;
    aim_mag_second_core_eff(e->n, e->ni, e->na, p, q, hA, gA, &ec, s->hE, s->ga);
    double total = ec * e->W;
    for (int32_t g = 0; g < e->n_group; ++g) {
        const aim_mag_group *grp = e->group + g;
        if (grp->n_w == 0) continue;
        const aim_gas_ci_topo *tp = &grp->space.sector->topo;
        const int32_t nd = grp->space.n_det;
        aim_gas_ci_build_diag(tp, grp->space.sector->det_a, grp->space.sector->det_b, s->hE, s->ga, 0.0, 0.0, s->diag);
        aim_gas_ci_matvec(tp, grp->space.sector->det_a, grp->space.sector->det_b, s->diag, s->hE, s->ga, 0.0, grp->n_w,
                          grp->wvec, s->vout);
        for (int32_t r = 0; r < grp->n_w; ++r) {
            double dot = 0.0;
            for (int32_t i = 0; i < nd; ++i) dot += grp->wvec[(size_t)r * (size_t)nd + (size_t)i] * s->vout[(size_t)r * (size_t)nd + (size_t)i];
            total += grp->ww[r] * dot;
        }
    }
    return total;
}

typedef struct aim_mag_task { aim_mag_engine *e; aim_mag_scratch *scratch; } aim_mag_task;

/* X_k c_i for all roots: rows of the CI source of the rotation k */
static void aim_mag_x_range(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_mag_task *tk = arg;
    aim_mag_engine *e = tk->e;
    aim_mag_scratch *s = tk->scratch + tid;
    const int n = e->n, ni = e->ni, na = e->na;
    for (aim_int k = begin; k < end; ++k) {
        if (e->status != AIM_OK) return;
        aim_mag_rot_first(n, e->pp[k], e->pq[k], e->h, e->g, s->hA, s->gA);
        aim_mag_core_eff(n, ni, na, s->hA, s->gA, NULL, s->dh, s->dg);
        for (int32_t gi = 0; gi < e->n_group; ++gi) {
            const aim_mag_group *grp = e->group + gi;
            const int32_t nd = grp->space.n_det;
            aim_gas_ci_matvec_antisym(&grp->space.sector->topo, grp->space.sector->det_a, grp->space.sector->det_b,
                                      s->dh, s->dg, grp->n_root, grp->rvec, s->vout);
            for (int32_t r = 0; r < grp->n_root; ++r) {
                const int32_t root = grp->root[r];
                memcpy(e->X + e->x_offset[root] + (size_t)k * (size_t)nd, s->vout + (size_t)r * (size_t)nd,
                       (size_t)nd * sizeof(double));
            }
        }
    }
}

/* column l of the orbital Hessian: d/d eps_l of the gradient along k at fixed CI vectors */
static void aim_mag_a_range(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_mag_task *tk = arg;
    aim_mag_engine *e = tk->e;
    aim_mag_scratch *s = tk->scratch + tid;
    const int n = e->n, np = e->n_pair;
    for (aim_int l = begin; l < end; ++l) {
        if (e->status != AIM_OK) return;
        aim_mag_rot_first(n, e->pp[l], e->pq[l], e->h, e->g, s->hA, s->gA);
        for (int k = 0; k < np; ++k) {
            /* without the full matrix: the lower triangle, and every eighth entry of the upper one as the symmetry certificate */
            if (!e->full_hessian && k < l && ((k + l) % 8) != 0) continue;
            e->A[(size_t)k * (size_t)np + (size_t)l] = aim_mag_second_expect(e, s, e->pp[k], e->pq[k], s->hA, s->gA);
        }
    }
}

/* g^b_k: the field tensors as the first derivative, the rotation k as the second */
static void aim_mag_g_range(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_mag_task *tk = arg;
    aim_mag_engine *e = tk->e;
    aim_mag_scratch *s = tk->scratch + tid;
    for (aim_int k = begin; k < end; ++k) {
        if (e->status != AIM_OK) return;
        for (int b = 0; b < 3; ++b)
            e->gvec[(size_t)b * (size_t)e->n_pair + (size_t)k] =
                aim_mag_second_expect(e, s, e->pp[k], e->pq[k], e->t_tot[b], e->u_tot[b]);
    }
}

/* ====================================================================================================================
 * 4. Non-redundant pairs (structural, CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF (a)): a rotation between two orbital spaces is dropped, never damped,
 * when its generator leaves the CI space of no sector.
 * ================================================================================================================== */
static int aim_mag_active_pair_leaks(const aim_gas_ensemble_shared *s, const aim_gas_ensemble_ci_sector *sec, int ap, int aq)
{
    uint32_t cum_mask[AIM_GASSCF_MAX_SPACES];
    int sh = 0;
    for (int g = 0; g < s->n_gas; ++g) {
        sh += s->gas_norb[g];
        cum_mask[g] = sh >= 32 ? UINT32_MAX : ((1u << sh) - 1u);
    }
    for (int32_t d = 0; d < sec->n_det; ++d)
        for (int dir = 0; dir < 2; ++dir) {
            const int to = dir ? aq : ap, from = dir ? ap : aq;
            for (int spin = 0; spin < 2; ++spin) {
                uint32_t a = sec->det_a[d], b = sec->det_b[d];
                uint32_t *str = spin ? &b : &a;
                if (!((*str >> from) & 1u) || ((*str >> to) & 1u)) continue;
                *str = (*str & ~(1u << from)) | (1u << to);
                for (int g = 0; g < s->n_gas; ++g) {
                    const int ce = aim_gas_popcnt32(a & cum_mask[g]) + aim_gas_popcnt32(b & cum_mask[g]);
                    if (ce < s->cum_min[g] || ce > s->cum_max[g]) return 1;
                }
            }
        }
    return 0;
}

static int aim_mag_active_orbital_occupations(const aim_gas_ensemble_ci_sector *sec, int t, int *not_full, int *not_empty)
{
    for (int32_t d = 0; d < sec->n_det; ++d) {
        const unsigned oa = (sec->det_a[d] >> t) & 1u, ob = (sec->det_b[d] >> t) & 1u;
        if (!(oa && ob)) *not_full = 1;
        if (oa || ob) *not_empty = 1;
    }
    return 0;
}

typedef struct aim_mag_leak_det {
    uint32_t a;
    uint32_t b;
    double amp;
} aim_mag_leak_det;

static int aim_mag_leak_det_cmp(const void *lhs, const void *rhs)
{
    const aim_mag_leak_det *x = lhs, *y = rhs;
    if (x->a != y->a) return x->a < y->a ? -1 : 1;
    if (x->b != y->b) return x->b < y->b ? -1 : 1;
    return 0;
}

/* Check whether (E_{ap,aq} + E_{aq,ap}) c_i leaks outside the GAS bounds after cancelling across opposite spins. */
static int aim_mag_active_pair_leaks_state(const aim_gas_ensemble_shared *s, const aim_gas_ensemble_ci_sector *sec,
                                           const aim_gas_ensemble_point *point, int ap, int aq, int *rc_out)
{
    uint32_t cum_mask[AIM_GASSCF_MAX_SPACES];
    int sh = 0;
    for (int g = 0; g < s->n_gas; ++g) {
        sh += s->gas_norb[g];
        cum_mask[g] = sh >= 32 ? UINT32_MAX : ((1u << sh) - 1u);
    }
    const int lo = ap < aq ? ap : aq, hi = ap < aq ? aq : ap;
    const uint32_t between = (hi > lo + 1) ? (((1u << (hi - lo - 1)) - 1u) << (lo + 1)) : 0u;
    size_t cap = 0, cnt = 0;
    aim_mag_leak_det *list = NULL;
    for (int32_t r = 0; r < sec->n_roots; ++r) {
        if (sec->global_weights[r] <= 0.0) continue;
        const double *ci = point->ci_roots + sec->ci_offset + (size_t)r * (size_t)sec->n_det;
        cnt = 0;
        for (int32_t d = 0; d < sec->n_det; ++d) {
            const double cd = ci[d];
            if (fabs(cd) <= 1e-14) continue;
            for (int dir = 0; dir < 2; ++dir) {
                const int to = dir ? aq : ap, from = dir ? ap : aq;
                for (int spin = 0; spin < 2; ++spin) {
                    uint32_t a = sec->det_a[d], b = sec->det_b[d];
                    uint32_t *str = spin ? &b : &a;
                    if (!((*str >> from) & 1u) || ((*str >> to) & 1u)) continue;
                    const double sgn = (aim_gas_popcnt32(*str & between) & 1) ? -1.0 : 1.0;
                    *str = (*str & ~(1u << from)) | (1u << to);
                    int leaks = 0;
                    for (int g = 0; g < s->n_gas; ++g) {
                        const int ce = aim_gas_popcnt32(a & cum_mask[g]) + aim_gas_popcnt32(b & cum_mask[g]);
                        if (ce < s->cum_min[g] || ce > s->cum_max[g]) { leaks = 1; break; }
                    }
                    if (!leaks) continue;
                    if (cnt == cap) {
                        const size_t ncap = cap ? cap * 2u : 32u;
                        aim_mag_leak_det *tmp = realloc(list, ncap * sizeof(*tmp));
                        if (!tmp) { free(list); *rc_out = AIM_ERR_NOMEM; return 0; }
                        list = tmp;
                        cap = ncap;
                    }
                    list[cnt++] = (aim_mag_leak_det){.a = a, .b = b, .amp = sgn * cd};
                }
            }
        }
        if (cnt > 0) {
            qsort(list, cnt, sizeof(*list), aim_mag_leak_det_cmp);
            for (size_t i = 0; i < cnt; ) {
                double sum = list[i].amp;
                size_t j = i + 1u;
                while (j < cnt && list[j].a == list[i].a && list[j].b == list[i].b) { sum += list[j].amp; ++j; }
                if (fabs(sum) > 1e-12) { free(list); return 1; }
                i = j;
            }
        }
    }
    free(list);
    return 0;
}

static int32_t aim_mag_pair_list(const aim_gas_ensemble_joint_work *w, const aim_gas_ensemble_point *point,
                                 int32_t **pp_out, int32_t **pq_out, int32_t *n_out)
{
    const aim_gas_ensemble_shared *s = w->shared;
    const int n = s->n_mo, ni = s->n_inactive, na = s->n_active;
    const size_t cap = (size_t)n * (size_t)(n - 1) / 2u + 1u;
    int32_t *pp = malloc(cap * sizeof(int32_t)), *pq = malloc(cap * sizeof(int32_t));
    if (!pp || !pq) { free(pp); free(pq); return AIM_ERR_NOMEM; }
    int32_t k = 0;
    for (int p = 0; p < n; ++p)
        for (int q = p + 1; q < n; ++q) {
            if (s->orb_space[p] == s->orb_space[q]) continue;
            const int act_p = p >= ni && p < ni + na, act_q = q >= ni && q < ni + na;
            int keep = 0;
            if (!act_p && !act_q) keep = 1;
            else {
                for (int32_t b = 0; b < w->n_sector && !keep; ++b) {
                    const aim_gas_ensemble_ci_sector *sec = w->sectors + b;
                    int has_pos_weight = 0;
                    for (int32_t r = 0; r < sec->n_roots; ++r)
                        if (sec->global_weights[r] > 0.0) { has_pos_weight = 1; break; }
                    if (!has_pos_weight) continue;
                    if (act_p && act_q) {
                        if (sec->two_spin_S > 0 && point && point->ci_roots) {
                            int leak_rc = AIM_OK;
                            keep = aim_mag_active_pair_leaks_state(s, sec, point, p - ni, q - ni, &leak_rc);
                            if (leak_rc != AIM_OK) { free(pp); free(pq); return leak_rc; }
                        } else {
                            keep = aim_mag_active_pair_leaks(s, sec, p - ni, q - ni);
                        }
                    } else {
                        int not_full = 0, not_empty = 0;
                        aim_mag_active_orbital_occupations(sec, (act_p ? p : q) - ni, &not_full, &not_empty);
                        keep = act_q ? not_full : not_empty;      /* inactive-active fills q; active-virtual empties p */
                    }
                }
            }
            if (keep) { pp[k] = p; pq[k] = q; ++k; }
        }
    *pp_out = pp; *pq_out = pq; *n_out = k;
    return AIM_OK;
}

static int32_t aim_mag_transition_cb(void *context, const double *c, const double *d, double *gamma1)
{
    const aim_mag_space *sp = context;
    aim_gas_ci_transition_antisym(&sp->sector->topo, c, d, gamma1);
    return AIM_OK;
}

/* ====================================================================================================================
 * 5. First-order density in the convention of aim_rsp_london_cphf (extended basis, per unit Gaussian field, D1 = -D1_au/c):
 *   D(b) = C~* gamma C~^T,   C~ = C0 (1 + i b W),   W = S_sym - s~/2,   gamma = gamma0 + i b gamma1,
 *   D1_au = C0 [ gamma0 W^T - W gamma0 + gamma1 ] C0^T = C0 [ s~ gamma0 + gamma0 s~ )/2 + [gamma0, S_sym] + gamma1 ] C0^T,
 * plus the London phase blocks of the zero-order density: ((d mu), nu) -k_d(mu) D0_{mu nu}, (mu, (d nu)) +k_d(nu) D0_{mu nu}.
 * ================================================================================================================== */
static int32_t aim_mag_assemble_d1(const aim_mag_engine *e, const aim_london_family *f, const double *gamma0,
                                   const double *Sfull[3], const double *gamma1[3], const double *const s_mo[3],
                                   double *D1, double *D0_ao_out)
{
    const int n = e->n, ni = e->ni, na = e->na, nao = e->nao, m = f->m;
    const size_t nn = (size_t)n * (size_t)n, nao2 = (size_t)nao * (size_t)nao, mm = (size_t)m * (size_t)m;
    const double inv_c = 1.0 / f->c_au;
    double *M = malloc(nn * sizeof(double)), *ta = malloc((size_t)n * (size_t)nao * sizeof(double));
    double *D0 = malloc(nao2 * sizeof(double)), *Do = malloc(nao2 * sizeof(double));
    if (!M || !ta || !D0 || !Do) { free(M); free(ta); free(D0); free(Do); return AIM_ERR_NOMEM; }
    int32_t rc = aim_dgemm(0, 0, n, nao, n, 1.0, gamma0, e->C, 0.0, ta);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n, 1.0, e->C, ta, 0.0, D0);
    memset(D1, 0, 3u * mm * sizeof(double));
    for (int b = 0; b < 3 && rc == AIM_OK; ++b) {
        const double *s = s_mo[b], *S = Sfull[b];
        /* M = (s gamma0 + gamma0 s)/2 + gamma0 S - S gamma0 + gamma1 */
        rc = aim_dgemm(0, 0, n, n, n, 0.5, s, gamma0, 0.0, M);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n, n, n, 0.5, gamma0, s, 1.0, M);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n, n, n, 1.0, gamma0, S, 1.0, M);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n, n, n, -1.0, S, gamma0, 1.0, M);
        if (rc != AIM_OK) break;
        for (int t = 0; t < na; ++t) for (int u = 0; u < na; ++u)
            M[(size_t)(ni + t) * (size_t)n + (size_t)(ni + u)] += gamma1[b][(size_t)t * (size_t)na + (size_t)u];
        rc = aim_dgemm(0, 0, n, nao, n, 1.0, M, e->C, 0.0, ta);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n, 1.0, e->C, ta, 0.0, Do);
        if (rc != AIM_OK) break;
        double *db = D1 + (size_t)b * mm;
        for (int mu = 0; mu < nao; ++mu)
            for (int nu = 0; nu < nao; ++nu) db[(size_t)mu * (size_t)m + (size_t)nu] = -inv_c * Do[(size_t)mu * (size_t)nao + (size_t)nu];
        if (f->london)
            for (int d = 0; d < 3; ++d) {
                const double *k = f->kvec + ((size_t)b * 3u + (size_t)d) * (size_t)nao;
                for (int mu = 0; mu < nao; ++mu)
                    for (int nu = 0; nu < nao; ++nu) {
                        const double v = D0[(size_t)mu * (size_t)nao + (size_t)nu];
                        db[((size_t)(d + 1) * (size_t)nao + (size_t)mu) * (size_t)m + (size_t)nu] += inv_c * k[mu] * v;
                        db[(size_t)mu * (size_t)m + (size_t)(d + 1) * (size_t)nao + (size_t)nu] -= inv_c * k[nu] * v;
                    }
            }
    }
    if (rc == AIM_OK && D0_ao_out) memcpy(D0_ao_out, D0, nao2 * sizeof(double));
    free(M); free(ta); free(D0); free(Do);
    return rc;
}

/* A response: aim_mag_response of one density (kind 1 state, 2 average) */
static int32_t aim_mag_make_response(const aim_mag_engine *e, const aim_london_family *f, int kind, const double *gamma0,
                                     const double *Sfull[3], const double *gamma1[3], const double *const s_mo[3],
                                     const aim_gas_mag_report *kr, const double *wfn_dm1, double *density_defect,
                                     aim_mag_response **out)
{
    const size_t mm = (size_t)f->m * (size_t)f->m, nao2 = (size_t)e->nao * (size_t)e->nao;
    aim_mag_response *r = calloc(1, sizeof(*r));
    double *D0 = malloc(nao2 * sizeof(double));
    if (!r || !D0) { free(r); free(D0); return AIM_ERR_NOMEM; }
    r->D1 = malloc(3u * mm * sizeof(double));
    if (!r->D1) { aim_mag_response_destroy(r); free(D0); return AIM_ERR_NOMEM; }
    int32_t rc = aim_mag_assemble_d1(e, f, gamma0, Sfull, gamma1, s_mo, r->D1, D0);
    if (rc != AIM_OK) { aim_mag_response_destroy(r); free(D0); return rc; }
    double dd = 0.0;
    if (wfn_dm1) for (size_t i = 0; i < nao2; ++i) dd = fmax(dd, fabs(D0[i] - wfn_dm1[i]));
    if (density_defect) *density_defect = fmax(*density_defect, dd);
    r->D0 = malloc(nao2 * sizeof(double));
    if (!r->D0) { aim_mag_response_destroy(r); free(D0); return AIM_ERR_NOMEM; }
    memcpy(r->D0, D0, nao2 * sizeof(double));
    r->nao = e->nao; r->london = f->london; r->kind = kind;
    for (int d = 0; d < 3; ++d) { r->gauge_origin[d] = f->origin[d]; r->moment_origin[d] = f->moment_origin[d]; }
    r->c_au = f->c_au;
    aim_london_chi(f, r->D1, D0, r->chi);
    r->min_curvature = kr->n_pair ? kr->minimum_curvature : NAN;
    r->n_negative = kr->negative_curvatures;
    r->n_pair = kr->n_pair;
    r->diagnostics = kr->diagnostics;
    r->max_equation_residual = kr->max_equation_residual;
    r->n_multiplets = kr->n_multiplets;
    r->max_multiplet_zeeman_norm = kr->max_multiplet_zeeman_norm;
    free(D0);
    *out = r;
    return AIM_OK;
}

/* ====================================================================================================================
 * 6. The driver: from a converged SA-GASSCF point to the attached responses.
 * ================================================================================================================== */
static int32_t aim_mag_fail(aim_gasscf_magnetic_report *rep, int32_t status, const char *name, const char *fmt, ...)
{
    char text[150];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(text, sizeof(text), fmt, ap);
    va_end(ap);
    rep->status = status;
    snprintf(rep->detail, sizeof(rep->detail), "%.40s: %.150s", name, text);
    aim_error_detail_set("%s", rep->detail);
    return status;
}

static void aim_mag_engine_free(aim_mag_engine *e, aim_mag_scratch *scratch)
{
    for (int b = 0; b < 3; ++b) { free(e->t_tot[b]); free(e->u_tot[b]); }
    free(e->h); free(e->g); free(e->pp); free(e->pq);
    for (int32_t g = 0; g < e->n_group; ++g) {
        aim_mag_space_free(&e->group[g].space);
        free(e->group[g].root); free(e->group[g].rvec); free(e->group[g].wvec); free(e->group[g].ww);
    }
    free(e->group); free(e->root_group); free(e->root_slot); free(e->X); free(e->x_offset); free(e->Z); free(e->z_offset);
    free(e->A); free(e->gvec);
    if (scratch) for (int32_t t = 0; t <= e->n_thread; ++t) aim_mag_scratch_free(scratch + t);
    free(scratch);
    memset(e, 0, sizeof(*e));
}

static int32_t aim_gas_ensemble_magnetic(
    aim_gas_ensemble_joint_work *w, aim_wfn *const *state_wfns, aim_wfn *aggregate_wfn,
    const aim_gasscf_magnetic_options *opt_in, aim_gasscf_magnetic_report *rep)
{
    aim_gasscf_magnetic_options opt;
    aim_gasscf_magnetic_options_default(&opt);
    if (opt_in) opt = *opt_in;
    const aim_gas_ensemble_shared *s = w->shared;
    const aim_gas_ensemble_point *point = w->current;
    const aim_wfn *proto = w->proto;
    const size_t count = aim_gasscf_ensemble_spec_state_count(w->ensemble_spec);
    memset(rep, 0, sizeof(*rep));
    rep->status = AIM_ERR_ARG; rep->n_states = count; rep->london = opt.london ? 1 : 0;
    rep->minimum_abs_orbital_curvature = rep->maximum_abs_orbital_curvature = NAN;
    rep->min_unequal_weight_gap = rep->outside_min_gap = NAN;
    if (!proto || !s || !point || count == 0u || count > (size_t)INT32_MAX || opt.resolvent < 0 || opt.resolvent > 2)
        return aim_mag_fail(rep, AIM_ERR_ARG, "mag_arguments", "no converged point or a bad option");
    if (proto->wfx_is_spinor || proto->n_freq1 || proto->n_freq2 || proto->nuclear_vel || proto->em_n_pulse_modes ||
        proto->em_has_vec_potential || proto->em_london_giao || proto->em_has_gauge_origin || proto->has_ext_field_frame ||
        proto->n_edf)
        return aim_mag_fail(rep, AIM_ERR_UNSUPPORTED, "magnetic_reference_unsupported",
                            "the seed is a spinor, carries a field or an electromagnetic frame, or has an EDF");
    for (int d = 0; d < 3; ++d)
        if (proto->ext_efield[d] != 0.0 || proto->ext_bfield[d] != 0.0)
            return aim_mag_fail(rep, AIM_ERR_UNSUPPORTED, "magnetic_reference_unsupported", "the seed carries an external field");
    const int n = s->n_mo, ni = s->n_inactive, na = s->n_active, nao = s->nao;
    if (n < 2 || nao != proto->nao || n > nao || na < 1 || ni < 0 || ni + na > n)
        return aim_mag_fail(rep, AIM_ERR_ARG, "mag_arguments", "inconsistent orbital counts");
    const size_t n2 = (size_t)n * (size_t)n, n4 = n2 * n2, na2 = (size_t)na * (size_t)na;

    aim_mag_engine E;
    memset(&E, 0, sizeof(E));
    aim_london_family fam;
    memset(&fam, 0, sizeof(fam));
    aim_gas_mag_result kres;
    memset(&kres, 0, sizeof(kres));
    aim_mag_scratch *scratch = NULL;
    double *smo[3] = {NULL, NULL, NULL}, *tmo = NULL, *Gmo = NULL, *t1 = NULL, *t2 = NULL, *tmp_n2 = NULL, *tmp_n4 = NULL;
    double *Asym = NULL, *Sfull[3] = {NULL, NULL, NULL}, *gamma_root = NULL, *gamma_sa = NULL, *gamma0_full = NULL;
    double *hE0 = NULL, *ga0 = NULL;
    aim_gas_mag_root *kroots = NULL;
    aim_gas_mag_sector_ops *kops = NULL;
    aim_mag_response **resp_state = NULL;
    aim_mag_response *resp_sa = NULL;
    const aim_gas_ensemble_ci_sector **rsec = NULL;
    const double **rci = NULL;
    double *rw = NULL, *renergy = NULL;
    int32_t rc = AIM_OK;
    double origin[3], moment_origin[3];
    /* Resolve degeneracy tolerance once before building dense or matrix-free spaces (<= 0 selects 1e-8). */
    const double deg_tol = opt.degeneracy_tolerance > 0.0 ? opt.degeneracy_tolerance : 1e-8;
    /* London (london=1): the gauge origin O enters the London phases, Zeeman term and diamagnetic current; the moment of
     * the current stays about R_charge. Common gauge (london=0): both origins are O so chi equals -d2E/dB2 about O. */
    aim_rsp_center_of_charge_wfn(proto, moment_origin);
    if (opt.use_gauge_origin) for (int d = 0; d < 3; ++d) origin[d] = opt.gauge_origin[d];
    else for (int d = 0; d < 3; ++d) origin[d] = moment_origin[d];
    if (!opt.london) for (int d = 0; d < 3; ++d) moment_origin[d] = origin[d];
    for (int d = 0; d < 3; ++d) { rep->gauge_origin[d] = origin[d]; rep->moment_origin[d] = moment_origin[d]; }

    /* ---- the Hamiltonian family in the AO basis, and its MO tensors ---- */
    rc = aim_london_family_build(w->ctx, proto, origin, moment_origin, opt.london ? 1 : 0,
                                 opt.max_bytes ? opt.max_bytes : ((size_t)6 << 30), &fam);
    if (rc != AIM_OK) {
        const char *cause = aim_last_error_detail();
        aim_mag_fail(rep, rc, "mag_family", "%.130s", cause && cause[0] ? cause : "the London integrals failed");
        goto done;
    }
    E.ctx = w->ctx; E.n = n; E.ni = ni; E.na = na; E.nao = nao; E.C = point->C_mo;
    E.n_thread = aim_ctx_num_threads(w->ctx) > 0 ? aim_ctx_num_threads(w->ctx) : 1;
    E.h = malloc(n2 * sizeof(double)); E.g = malloc(n4 * sizeof(double));
    tmo = malloc(n2 * sizeof(double)); Gmo = malloc(n4 * sizeof(double)); tmp_n2 = malloc(n2 * sizeof(double));
    tmp_n4 = malloc(n4 * sizeof(double));
    t1 = malloc((size_t)n * (size_t)nao * (size_t)nao * (size_t)nao * sizeof(double));
    t2 = malloc(n2 * (size_t)nao * (size_t)nao * sizeof(double));
    for (int b = 0; b < 3; ++b) {
        smo[b] = malloc(n2 * sizeof(double)); E.t_tot[b] = malloc(n2 * sizeof(double)); E.u_tot[b] = malloc(n4 * sizeof(double));
    }
    if (!E.h || !E.g || !tmo || !Gmo || !tmp_n2 || !tmp_n4 || !t1 || !t2 || !smo[0] || !smo[1] || !smo[2] ||
        !E.t_tot[0] || !E.t_tot[1] || !E.t_tot[2] || !E.u_tot[0] || !E.u_tot[1] || !E.u_tot[2]) { rc = AIM_ERR_NOMEM; goto done; }
    {
        double *ta = malloc((size_t)n * (size_t)nao * sizeof(double));
        if (!ta) { rc = AIM_ERR_NOMEM; goto done; }
        rc = aim_mag_trans2(n, nao, E.C, fam.h0, E.h, ta);
        if (rc == AIM_OK) rc = aim_mag_trans4(n, nao, E.C, fam.g0, E.g, t1, t2);
        /* the orbitals are orthonormal in the metric of the basis */
        if (rc == AIM_OK) rc = aim_mag_trans2(n, nao, E.C, fam.S0, tmo, ta);
        double ortho = 0.0;
        for (int p = 0; p < n && rc == AIM_OK; ++p) for (int q = 0; q < n; ++q)
            ortho = fmax(ortho, fabs(tmo[(size_t)p * (size_t)n + (size_t)q] - (p == q ? 1.0 : 0.0)));
        for (int b = 0; b < 3 && rc == AIM_OK; ++b) {
            rc = aim_mag_trans2(n, nao, E.C, fam.s[b], smo[b], ta);
            if (rc == AIM_OK) rc = aim_mag_trans2(n, nao, E.C, fam.t[b], tmo, ta);
            if (rc == AIM_OK) rc = aim_mag_trans4(n, nao, E.C, fam.G[b], Gmo, t1, t2);
            if (rc != AIM_OK) break;
            /* t_tot = t - (s h + h s)/2 */
            rc = aim_dgemm(0, 0, n, n, n, -0.5, smo[b], E.h, 0.0, tmp_n2);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, n, n, n, -0.5, E.h, smo[b], 1.0, tmp_n2);
            if (rc != AIM_OK) break;
            for (size_t i = 0; i < n2; ++i) E.t_tot[b][i] = tmo[i] + tmp_n2[i];
            rc = aim_mag_u_connection(n, smo[b], E.g, Gmo, E.u_tot[b], tmp_n4);
        }
        free(ta);
        if (rc != AIM_OK) { aim_mag_fail(rep, rc, "mag_transform", "the MO transformation failed (status %d)", (int)rc); goto done; }
        if (ortho > 1e-8)
            { rc = aim_mag_fail(rep, AIM_ERR_PRECISION, "mag_orbitals_not_orthonormal", "max |C S C^T - 1| = %.2e", ortho); goto done; }
    }
    /* the accepted integrals of the solver against the integrals of this engine */
    hE0 = malloc(na2 * sizeof(double)); ga0 = malloc(na2 * na2 * sizeof(double));
    if (!hE0 || !ga0) { rc = AIM_ERR_NOMEM; goto done; }
    aim_mag_core_eff(n, ni, na, E.h, E.g, NULL, hE0, ga0);
    for (size_t i = 0; i < na2; ++i) rep->max_integral_defect = fmax(rep->max_integral_defect, fabs(hE0[i] - point->h_eff_active[i]));
    for (size_t i = 0; i < na2 * na2; ++i) rep->max_integral_defect = fmax(rep->max_integral_defect, fabs(ga0[i] - point->eri_active[i]));
    if (rep->max_integral_defect > 1e-8)
        { rc = aim_mag_fail(rep, AIM_ERR_PRECISION, "mag_integral_mismatch", "active integrals differ from the solver's by %.2e", rep->max_integral_defect); goto done; }

    /* ---- roots, determinant spaces ---- */
    E.n_root = (int32_t)count;
    E.root_group = malloc(count * sizeof(int32_t)); E.root_slot = malloc(count * sizeof(int32_t));
    E.group = calloc(count, sizeof(aim_mag_group));
    E.x_offset = malloc(count * sizeof(size_t)); E.z_offset = malloc(count * sizeof(size_t));
    kroots = calloc(count, sizeof(*kroots));
    if (!E.root_group || !E.root_slot || !E.group || !E.x_offset || !E.z_offset || !kroots) { rc = AIM_ERR_NOMEM; goto done; }
    rsec = calloc(count, sizeof(*rsec)); rci = calloc(count, sizeof(*rci));
    rw = calloc(count, sizeof(double)); renergy = calloc(count, sizeof(double));
    if (!rsec || !rci || !rw || !renergy) { rc = AIM_ERR_NOMEM; goto done; }
    for (size_t i = 0; i < count && rc == AIM_OK; ++i) {
        const aim_gas_ensemble_ci_sector *sec = w->sectors + w->request_sector[i];
        const size_t r = (size_t)w->request_root[i];
        rsec[i] = sec;
        rci[i] = point->ci_roots + sec->ci_offset + r * (size_t)sec->n_det;
        rw[i] = sec->global_weights[r];
        renergy[i] = point->root_energy[sec->root_offset + r];
        int32_t gi = -1;
        for (int32_t g = 0; g < E.n_group; ++g) if (E.group[g].space.two_S == sec->two_spin_S) { gi = g; break; }
        if (gi < 0) {
            gi = E.n_group++;
            E.group[gi].space.two_S = sec->two_spin_S;
            E.group[gi].space.sector = sec;
            E.group[gi].space.n_det = sec->n_det;
        } else {
            const aim_gas_ensemble_ci_sector *rep_sec = E.group[gi].space.sector;
            if (rep_sec->n_det != sec->n_det || memcmp(rep_sec->det_a, sec->det_a, (size_t)sec->n_det * sizeof(uint32_t)) ||
                memcmp(rep_sec->det_b, sec->det_b, (size_t)sec->n_det * sizeof(uint32_t))) {
                rc = aim_mag_fail(rep, AIM_ERR_PRECISION, "mag_sector_basis_mismatch", "two sectors of one spin enumerate different determinants");
                break;
            }
        }
        E.root_group[i] = gi;
        E.root_slot[i] = E.group[gi].n_root++;
    }
    if (rc != AIM_OK) { goto done; }
    /* the exact-spin spaces: dense below 1024 determinants (or when asked), matrix-free above */
    for (int32_t g = 0; g < E.n_group && rc == AIM_OK; ++g) {
        aim_mag_group *grp = E.group + g;
        const aim_gas_ensemble_ci_sector *sec = grp->space.sector;
        double e_max = -INFINITY;
        for (size_t i = 0; i < count; ++i) if (E.root_group[i] == g) e_max = fmax(e_max, renergy[i]);
        const int use_free = opt.resolvent == 2 || (opt.resolvent == 0 && sec->n_det > 1024);
        rc = use_free ? aim_mag_space_build_free(w->ctx, &grp->space, sec, point->h_eff_active, point->eri_active, deg_tol, e_max)
                      : aim_mag_space_build_dense(w->ctx, &grp->space, sec, point->h_eff_active, point->eri_active, deg_tol);
        if (rc != AIM_OK) {
            const char *cause = aim_last_error_detail();
            aim_mag_fail(rep, rc == AIM_ERR_RANGE ? AIM_ERR_UNSUPPORTED : rc, "mag_ci_dimension",
                         "%s exact-spin space of %d determinants (status %d) %.60s", use_free ? "matrix-free" : "dense",
                         (int)sec->n_det, (int)rc, cause && cause[0] ? cause : "");
        }
    }
    if (rc != AIM_OK) { goto done; }
    for (int32_t g = 0; g < E.n_group && rc == AIM_OK; ++g) {
        aim_mag_group *grp = E.group + g;
        const int32_t nd = grp->space.n_det;
        grp->root = malloc((size_t)grp->n_root * sizeof(int32_t));
        grp->rvec = malloc((size_t)grp->n_root * (size_t)nd * sizeof(double));
        grp->wvec = malloc((size_t)grp->n_root * (size_t)nd * sizeof(double));
        grp->ww = malloc((size_t)grp->n_root * sizeof(double));
        if (!grp->root || !grp->rvec || !grp->wvec || !grp->ww) { rc = AIM_ERR_NOMEM; break; }
        for (size_t i = 0; i < count; ++i) {
            if (E.root_group[i] != g) continue;
            grp->root[E.root_slot[i]] = (int32_t)i;
            memcpy(grp->rvec + (size_t)E.root_slot[i] * (size_t)nd, rci[i], (size_t)nd * sizeof(double));
            if (rw[i] > 0.0) {
                memcpy(grp->wvec + (size_t)grp->n_w * (size_t)nd, rci[i], (size_t)nd * sizeof(double));
                grp->ww[grp->n_w++] = rw[i];
                E.W += rw[i];
            }
        }
    }
    /* each root is an eigenvector of H on its space; its energy is the Rayleigh quotient */
    for (size_t i = 0; i < count && rc == AIM_OK; ++i) {
        const aim_mag_space *sp = &E.group[E.root_group[i]].space;
        const int32_t nd = sp->n_det;
        double *hx = malloc((size_t)nd * sizeof(double));
        if (!hx) { rc = AIM_ERR_NOMEM; break; }
        aim_mag_space_matvec(sp, 1, rci[i], hx);
        double e0 = 0.0, nrm = 0.0, res = 0.0;
        for (int32_t k = 0; k < nd; ++k) { e0 += rci[i][k] * hx[k]; nrm += rci[i][k] * rci[i][k]; }
        for (int32_t k = 0; k < nd; ++k) res = fmax(res, fabs(hx[k] - e0 * rci[i][k]));
        free(hx);
        if (fabs(nrm - 1.0) > 1e-8 || res > 1e-6 || fabs(e0 - renergy[i]) > 1e-7)
            rc = aim_mag_fail(rep, AIM_ERR_PRECISION, "mag_ci_residual", "root %zu: norm %.2e, residual %.2e, energy defect %.2e",
                              i, fabs(nrm - 1.0), res, fabs(e0 - renergy[i]));
        else renergy[i] = e0;
        rep->max_ci_residual = fmax(rep->max_ci_residual, res);
    }
    if (rc != AIM_OK) { goto done; }
    /* Floor effective degeneracy tolerance against the actual CI solver residual scale so noise-split pairs are caught. */
    const double deg_eff = fmax(deg_tol, fmin(1e-6, 10.0 * rep->max_ci_residual));
    for (int32_t g = 0; g < E.n_group; ++g) E.group[g].space.tol = deg_eff;
    int32_t max_two_S = 0;
    for (size_t i = 0; i < count; ++i)
        if (rw[i] > 0.0 && E.group[E.root_group[i]].space.two_S > max_two_S)
            max_two_S = E.group[E.root_group[i]].space.two_S;
    rep->max_two_spin_S = max_two_S;
    rep->orbital_only = max_two_S > 0 ? 1 : 0;

    /* ---- non-redundant pairs, stationarity ---- */
    rc = aim_mag_pair_list(w, point, &E.pp, &E.pq, &E.n_pair);
    if (rc != AIM_OK) { aim_mag_fail(rep, rc, "mag_pairs", "pair list failed"); goto done; }
    rep->n_orbital_pairs = E.n_pair;
    const int is_fci_in_basis = (ni == 0 && na == n && s->n_gas == 1);
    if (E.n_pair < 1 && !is_fci_in_basis) {
        rc = aim_mag_fail(rep, AIM_ERR_UNSUPPORTED, "mag_no_orbital_pairs", "no non-redundant rotation");
        goto done;
    }
    for (int32_t k = 0; k < E.n_pair; ++k) {
        const int p = E.pp[k], q = E.pq[k];
        const double gk = sqrt(2.0) * (point->F_generalized_mo[(size_t)q * (size_t)n + (size_t)p] - point->F_generalized_mo[(size_t)p * (size_t)n + (size_t)q]);
        rep->orbital_gradient_max = fmax(rep->orbital_gradient_max, fabs(gk));
    }
    if (rep->orbital_gradient_max > 1e-6) {

        rc = aim_mag_fail(rep, AIM_ERR_CONVERGE, "mag_state_not_stationary", "orbital gradient %.2e (tighten grad_tol)", rep->orbital_gradient_max);
        goto done;
    }
    const size_t np = (size_t)E.n_pair;
    const size_t npa = np > 0 ? np : 1u;
    if (np > (size_t)INT32_MAX / 4u) { rc = aim_mag_fail(rep, AIM_ERR_UNSUPPORTED, "mag_pair_limit", "too many pairs"); goto done; }

    /* ---- sources X_k c_i, Z^b c_i ---- */
    size_t x_total = 0, z_total = 0;
    for (size_t i = 0; i < count; ++i) {
        const size_t nd = (size_t)E.group[E.root_group[i]].space.n_det;
        E.x_offset[i] = x_total; x_total += np * nd;
        E.z_offset[i] = z_total; z_total += 3u * nd;
    }
    E.X = malloc((x_total ? x_total : 1u) * sizeof(double)); E.Z = malloc(z_total * sizeof(double));
    E.A = malloc(npa * npa * sizeof(double)); E.gvec = malloc(3u * npa * sizeof(double));
    Asym = malloc(npa * npa * sizeof(double));
    scratch = calloc((size_t)E.n_thread + 1u, sizeof(aim_mag_scratch));
    if (!E.X || !E.Z || !E.A || !E.gvec || !Asym || !scratch) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t t = 0; t <= E.n_thread && rc == AIM_OK; ++t) rc = aim_mag_scratch_alloc(&E, scratch + t);
    if (rc != AIM_OK) { goto done; }
    E.full_hessian = np <= 512u;
    if (np > 0) for (size_t i = 0; i < np * np; ++i) E.A[i] = NAN;
    aim_mag_task task = {&E, scratch};
    if (np > 0) aim_parallel_for(w->ctx, (aim_int)np, aim_mag_x_range, &task);
    for (int b = 0; b < 3; ++b) {
        aim_mag_core_eff(n, ni, na, E.t_tot[b], E.u_tot[b], NULL, scratch[0].dh, scratch[0].dg);
        for (int32_t g = 0; g < E.n_group; ++g) {
            const aim_mag_group *grp = E.group + g;
            const int32_t nd = grp->space.n_det;
            aim_gas_ci_matvec_antisym(&grp->space.sector->topo, grp->space.sector->det_a, grp->space.sector->det_b,
                                      scratch[0].dh, scratch[0].dg, grp->n_root, grp->rvec, scratch[0].vout);
            for (int32_t r = 0; r < grp->n_root; ++r)
                memcpy(E.Z + E.z_offset[grp->root[r]] + (size_t)b * (size_t)nd, scratch[0].vout + (size_t)r * (size_t)nd, (size_t)nd * sizeof(double));
        }
    }
    if (np > 0) {
        aim_parallel_for(w->ctx, (aim_int)np, aim_mag_a_range, &task);
        aim_parallel_for(w->ctx, (aim_int)np, aim_mag_g_range, &task);
    }
    /* A: check asymmetry before symmetrizing; a large asymmetry indicates a non-stationary point or inconsistent Hessian */
    double a_scale = 0.0;
    for (size_t k = 0; k < np; ++k)
        for (size_t l = 0; l < np; ++l) {
            const double kl = E.A[k * np + l], lk = E.A[l * np + k];
            if (isnan(kl) && isnan(lk)) { rc = aim_mag_fail(rep, AIM_ERR_PRECISION, "mag_hessian", "an entry of A was not computed"); break; }
            if (isnan(kl)) { Asym[k * np + l] = lk; a_scale = fmax(a_scale, fabs(lk)); }
            else if (isnan(lk)) { Asym[k * np + l] = kl; a_scale = fmax(a_scale, fabs(kl)); }
            else {
                Asym[k * np + l] = 0.5 * (kl + lk);
                a_scale = fmax(a_scale, fmax(fabs(kl), fabs(lk)));
                rep->hessian_asymmetry = fmax(rep->hessian_asymmetry, fabs(kl - lk));
            }
        }
    if (rc == AIM_OK && !(rep->hessian_asymmetry <= 1e-6 * (1.0 + a_scale)))
        rc = aim_mag_fail(rep, AIM_ERR_PRECISION, "mag_hessian_asymmetric",
                          "|A - A^T| = %.3e (largest element %.3e)", rep->hessian_asymmetry, a_scale);
    if (rc != AIM_OK) { goto done; }

    /* ---- the kernel ---- */
    kops = calloc((size_t)E.n_group, sizeof(*kops));
    if (!kops) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t g = 0; g < E.n_group; ++g)
        kops[g] = (aim_gas_mag_sector_ops){.context = &E.group[g].space, .count_near = aim_mag_space_count_near,
                                           .min_outside_gap = aim_mag_space_min_outside_gap, .apply_R = aim_mag_space_apply_R};
    for (size_t i = 0; i < count; ++i) {
        const int64_t id = w->requests[i].has_state_id ? w->requests[i].state_id : (int64_t)i;
        kroots[i] = (aim_gas_mag_root){
            .state_id = id, .weight = rw[i], .energy = renergy[i], .sector = E.root_group[i],
            .n_det = E.group[E.root_group[i]].space.n_det, .ci = rci[i], .X = E.X + E.x_offset[i], .Z = E.Z + E.z_offset[i],
            .transition = aim_mag_transition_cb, .transition_context = &E.group[E.root_group[i]].space
        };
    }
    aim_gas_mag_problem problem = {
        .n_states = count, .n_pair = np, .n_sector = (size_t)E.n_group, .n_active = na, .roots = kroots, .sectors = kops,
        .A = Asym, .g = E.gvec, .degeneracy_tolerance = deg_eff
    };
    aim_gas_mag_report kr;
    memset(&kr, 0, sizeof(kr));
    rc = aim_gas_cp_magnetic(&problem, &kres, &kr);
    rep->negative_orbital_curvatures = kr.negative_curvatures;
    rep->minimum_abs_orbital_curvature = kr.minimum_abs_curvature;
    rep->maximum_abs_orbital_curvature = kr.maximum_abs_curvature;
    rep->n_multiplets = kr.n_multiplets; rep->diagnostics = kr.diagnostics;
    rep->min_unequal_weight_gap = kr.min_unequal_weight_gap;
    rep->min_weight_difference_at_gap = kr.min_weight_difference_at_gap;
    rep->quasi_degenerate_ratio = kr.quasi_degenerate_ratio;
    rep->outside_min_gap = kr.outside_min_gap;
    rep->max_multiplet_zeeman_norm = kr.max_multiplet_zeeman_norm;
    rep->max_equation_residual = kr.max_equation_residual;
    rep->max_ci_residual = fmax(rep->max_ci_residual, kr.max_ci_residual);
    if (rc != AIM_OK) {
        const char *cause = aim_last_error_detail();
        rep->status = rc;
        snprintf(rep->detail, sizeof(rep->detail), "%.199s", kr.detail[0] ? kr.detail : (cause && cause[0] ? cause : "magnetic kernel failed"));
        aim_error_detail_set("%s", rep->detail);

        goto done;
    }

    /* ---- the first-order densities ---- */
    gamma_root = malloc(count * na2 * sizeof(double)); gamma_sa = calloc(na2, sizeof(double));
    gamma0_full = calloc(n2, sizeof(double));
    resp_state = calloc(count, sizeof(*resp_state));
    for (int b = 0; b < 3; ++b) Sfull[b] = calloc(n2, sizeof(double));
    if (!gamma_root || !gamma_sa || !gamma0_full || !resp_state || !Sfull[0] || !Sfull[1] || !Sfull[2]) {
        rc = AIM_ERR_NOMEM; goto done;
    }
    for (int b = 0; b < 3; ++b)
        for (size_t k = 0; k < np; ++k) {
            const size_t p = (size_t)E.pp[k], q = (size_t)E.pq[k];
            Sfull[b][p * (size_t)n + q] = Sfull[b][q * (size_t)n + p] = kres.S[(size_t)b * np + k];
        }
    for (size_t i = 0; i < count; ++i) {
        const aim_mag_space *sp = &E.group[E.root_group[i]].space;
        aim_gas_ci_rdm1_sym(&sp->sector->topo, sp->sector->det_a, sp->sector->det_b, rci[i], gamma_root + i * na2);
        for (size_t t = 0; t < na2; ++t) gamma_sa[t] += rw[i] * gamma_root[i * na2 + t];
    }
    for (size_t t = 0; t < na2; ++t) rep->max_density_defect = fmax(rep->max_density_defect, fabs(gamma_sa[t] - point->gamma1[t]));
    {
        const double *smo_c[3] = {smo[0], smo[1], smo[2]};
        double density_defect = 0.0;
        const double *Sc[3] = {Sfull[0], Sfull[1], Sfull[2]};
        for (int i = 0; i < ni; ++i) gamma0_full[(size_t)i * (size_t)n + (size_t)i] = 2.0;
        for (size_t i = 0; i < count && rc == AIM_OK; ++i) {
            /* Degenerate multiplet members have no basis-independent individual response: leave resp_state[i] NULL. */
            if (kres.multiplet_of[i] >= 0) continue;
            for (int t = 0; t < na; ++t) for (int u = 0; u < na; ++u)
                gamma0_full[(size_t)(ni + t) * (size_t)n + (size_t)(ni + u)] = gamma_root[i * na2 + (size_t)t * (size_t)na + (size_t)u];
            const double *g1[3] = {kres.gamma1 + (i * 3u + 0u) * na2, kres.gamma1 + (i * 3u + 1u) * na2, kres.gamma1 + (i * 3u + 2u) * na2};
            rc = aim_mag_make_response(&E, &fam, 1, gamma0_full, Sc, g1, smo_c, &kr, state_wfns[i] ? state_wfns[i]->dm1_ao : NULL,
                                       &density_defect, &resp_state[i]);
            if (rc == AIM_OK && resp_state[i]) {
                resp_state[i]->two_spin_S = E.group[E.root_group[i]].space.two_S;
                resp_state[i]->orbital_only = resp_state[i]->two_spin_S > 0 ? 1 : 0;
            }
        }
        if (rc == AIM_OK) {
            for (int t = 0; t < na; ++t) for (int u = 0; u < na; ++u)
                gamma0_full[(size_t)(ni + t) * (size_t)n + (size_t)(ni + u)] = gamma_sa[(size_t)t * (size_t)na + (size_t)u];
            const double *g1[3] = {kres.gamma1_sa, kres.gamma1_sa + na2, kres.gamma1_sa + 2u * na2};
            rc = aim_mag_make_response(&E, &fam, 2, gamma0_full, Sc, g1, smo_c, &kr, aggregate_wfn ? aggregate_wfn->dm1_ao : NULL,
                                       &density_defect, &resp_sa);
            if (rc == AIM_OK && resp_sa) {
                resp_sa->two_spin_S = max_two_S;
                resp_sa->orbital_only = rep->orbital_only;
            }
        }
        rep->max_density_defect = fmax(rep->max_density_defect, density_defect);
    }

    if (rc != AIM_OK) { aim_mag_fail(rep, rc, "mag_density", "first-order density assembly failed (status %d)", (int)rc); goto done; }
    if (rep->max_density_defect > 1e-7) {
        rc = aim_mag_fail(rep, AIM_ERR_PRECISION, "mag_density_mismatch", "zero-order density differs from the wavefunction's by %.2e", rep->max_density_defect);
        goto done;
    }
    /* attach: the wavefunctions own their responses from here on */
    for (size_t i = 0; i < count; ++i) {
        if (!state_wfns[i]) continue;
        aim_mag_response_destroy(state_wfns[i]->mag_response);
        if (kres.multiplet_of[i] >= 0) {
            state_wfns[i]->mag_response = NULL;
            state_wfns[i]->mag_multiplet_size = kres.multiplets[kres.multiplet_of[i]].n_members;
        } else {
            state_wfns[i]->mag_response = resp_state[i];
            state_wfns[i]->mag_multiplet_size = 0;
            resp_state[i] = NULL;
        }
    }
    if (aggregate_wfn) {
        aim_mag_response_destroy(aggregate_wfn->mag_response);
        aggregate_wfn->mag_response = resp_sa;
        resp_sa = NULL;
    }
    if (aggregate_wfn && aggregate_wfn->mag_response) memcpy(rep->chi_current_moment_au, aggregate_wfn->mag_response->chi, sizeof(rep->chi_current_moment_au));
    rep->status = AIM_OK;
    snprintf(rep->detail, sizeof(rep->detail), "magnetic response solved: %d pairs, %d negative curvatures", (int)E.n_pair, (int)kr.negative_curvatures);
done:
    free(rsec); free(rci); free(rw); free(renergy);
    if (resp_state) for (size_t i = 0; i < count; ++i) aim_mag_response_destroy(resp_state[i]);
    free(resp_state);
    aim_mag_response_destroy(resp_sa);
    aim_gas_mag_result_destroy(&kres);
    free(kroots); free(kops); free(Asym); free(gamma_root); free(gamma_sa); free(gamma0_full); free(hE0); free(ga0);
    for (int b = 0; b < 3; ++b) { free(smo[b]); free(Sfull[b]); }
    free(tmo); free(Gmo); free(t1); free(t2); free(tmp_n2); free(tmp_n4);
    aim_mag_engine_free(&E, scratch);
    aim_london_family_destroy(&fam);
    if (rc != AIM_OK && rep->status == AIM_ERR_ARG) rep->status = rc;
    return rc;
}

/* ====================================================================================================================
 * 7. The post-solve hook and the public entry
 * ================================================================================================================== */
typedef struct aim_mag_post_arg {
    const aim_gasscf_magnetic_options *options;
    aim_gasscf_magnetic_report *report;
} aim_mag_post_arg;

static int32_t aim_gas_magnetic_post_run(void *user, aim_gas_ensemble_joint_work *work, aim_wfn *const *state_wfns,
                                         aim_wfn *aggregate_wfn)
{
    aim_mag_post_arg *arg = user;
    return aim_gas_ensemble_magnetic(work, state_wfns, aggregate_wfn, arg->options, arg->report);
}

void aim_gasscf_magnetic_options_default(aim_gasscf_magnetic_options *options)
{
    if (!options) return;
    memset(options, 0, sizeof(*options));
    options->london = 1;
    options->degeneracy_tolerance = 1e-8;
}

aim_gasscf_ensemble_result *aim_wfn_run_gasscf_ensemble_magnetic(
    aim_ctx *ctx, const aim_wfn *seed_wfn, const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_magnetic_options *options,
    aim_gasscf_magnetic_report *magnetic_out, aim_gasscf_ensemble_report *report_out)
{
    aim_error_detail_clear();
    const size_t count = aim_gasscf_ensemble_spec_state_count(spec);
    aim_gasscf_magnetic_report local;
    aim_gasscf_magnetic_report *rep = magnetic_out ? magnetic_out : &local;
    memset(rep, 0, sizeof(*rep));
    rep->status = AIM_ERR_ARG; rep->n_states = count;
    rep->minimum_abs_orbital_curvature = rep->maximum_abs_orbital_curvature = NAN;
    if (!ctx || !seed_wfn || !spec) {
        snprintf(rep->detail, sizeof(rep->detail), "mag_arguments: a context, a seed and a specification are required");
        if (report_out) { memset(report_out, 0, sizeof(*report_out)); report_out->status = AIM_ERR_ARG; report_out->n_states = count; }
        return NULL;
    }
    aim_wfn *owned_seed = NULL;
    const aim_wfn *basis_seed = NULL;
    int32_t rc = aim_rsp_recontract_wfx_basis_ext(seed_wfn, 1, &owned_seed, &basis_seed);
    if (rc != AIM_OK || !basis_seed) {
        if (rc == AIM_OK) rc = AIM_ERR_PRECISION;
        rep->status = rc;
        snprintf(rep->detail, sizeof(rep->detail), "GASSCF exact basis reconstruction failed (status %d)", (int)rc);
        if (report_out) { memset(report_out, 0, sizeof(*report_out)); report_out->status = rc; report_out->n_states = count; }
        aim_error_detail_set("%s", rep->detail);
        aim_wfn_destroy(owned_seed);
        return NULL;
    }
    aim_mag_post_arg arg = {options, rep};
    aim_gas_post_solve post = {aim_gas_magnetic_post_run, &arg};
    aim_gasscf_ensemble_report solve;
    memset(&solve, 0, sizeof(solve));
    aim_gasscf_ensemble_result *result = aim_gas_run_ensemble_post(ctx, basis_seed, spec, 0, NULL, NULL, NULL, &post, &solve);
    if (!result && solve.status != AIM_OK && rep->status == AIM_ERR_ARG) {
        rep->status = solve.status;
        snprintf(rep->detail, sizeof(rep->detail), "%.199s", solve.detail);
    }
    if (report_out) *report_out = solve;
    aim_wfn_destroy(owned_seed);
    return result;
}
