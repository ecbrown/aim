/*
 * aim_tp_ci.c -- matrix-free tensor-product CI over distinguishable species (electron and quantum nuclei)
 *
 * The state space is the product of the one-particle spaces of S species (a spinor space of the electron, a small
 * Gaussian space for each quantum nucleus; S <= AIM_TP_MAX_SPECIES). The Hamiltonian is a sum of one-body Hermitian
 * matrices h_a on each species and of pair kernels K_ab[i, i', j, j'] = <i j | K | i' j'> between species a < b. It is
 * never formed: H v is applied by one GEMM per one-body term and one gather, GEMM and scatter per pair, so the memory is
 * a few vectors of the product dimension. The lowest roots are found by a block Davidson iteration with the diagonal
 * preconditioner and a collapse of the subspace; vectors are complex (split storage), or real when no operator has an
 * imaginary part. The species are distinguishable: no exchange between quantum nuclei is built (CONVENTIONS.md 4.15).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

typedef struct aim_tp_work {
    const aim_tp_operator *op;
    int64_t dim;
    int cplx;
    int32_t stride[AIM_TP_MAX_SPECIES];
    double *mr[AIM_TP_MAX_PAIRS], *mi[AIM_TP_MAX_PAIRS]; /* rearranged pair matrices [(i j), (i' j')] */
    double *wr, *wi, *yr, *yi;                           /* gather / result panels, one vector long */
} aim_tp_work;

/* Guess vectors: the unit vectors on the lowest diagonal entries, one per spin configuration of the species (a spinor species
 * has two spin projections each), so that the iteration can choose among the symmetry sectors of a cluster of states that
 * the operator splits only slightly; and the subspace that holds them with the corrections. */
static int32_t aim_tp_guess_count(const aim_tp_operator *op, int32_t n_roots)
{
    int32_t g = 1;
    for (int32_t a = 0; a < op->n_species && g < 32; ++a) g *= 2;
    if (g > 32) g = 32;
    if (g < n_roots) g = n_roots;
    return g;
}
AIM_INTERNAL int32_t aim_tp_subspace_size(const aim_tp_operator *op, int32_t n_roots)
{
    const int32_t a = 8 * n_roots + 24, b = aim_tp_guess_count(op, n_roots) + 2 * n_roots + 16;
    return a > b ? a : b;
}

AIM_INTERNAL int32_t aim_tp_dimension(const aim_tp_operator *op, int32_t n_vectors, int64_t *dim_out, double *bytes_out)
{
    if (!op || op->n_species < 1 || op->n_species > AIM_TP_MAX_SPECIES || !dim_out || !bytes_out || n_vectors < 1)
        return AIM_ERR_ARG;
    double dim = 1.0;
    for (int32_t a = 0; a < op->n_species; ++a) {
        if (op->dim_s[a] < 1) return AIM_ERR_ARG;
        dim *= (double)op->dim_s[a];
        if (dim > 4.0e9) { *dim_out = INT64_MAX; *bytes_out = INFINITY; return AIM_ERR_RANGE; }
    }
    double kernels = 0.0;
    for (int32_t k = 0; k < op->n_pairs; ++k) {
        const double nn = (double)op->dim_s[op->pair_a[k]] * (double)op->dim_s[op->pair_b[k]];
        kernels += 2.0 * nn * nn; /* the rearranged matrix (the caller's kernel is counted by the caller) */
    }
    /* basis and H basis (complex: two doubles per element) for n_vectors subspace vectors, four work panels, the
     * residual, the Ritz vector and the correction */
    const double vec = 16.0 * dim;
    *dim_out = (int64_t)dim;
    *bytes_out = 8.0 * kernels + vec * (2.0 * (double)n_vectors + 7.0);
    return AIM_OK;
}

static void aim_tp_work_free(aim_tp_work *w)
{
    if (!w) return;
    for (int32_t k = 0; k < AIM_TP_MAX_PAIRS; ++k) { free(w->mr[k]); free(w->mi[k]); }
    free(w->wr); free(w->wi); free(w->yr); free(w->yi);
    memset(w, 0, sizeof(*w));
}

static int32_t aim_tp_work_init(aim_tp_work *w, const aim_tp_operator *op)
{
    memset(w, 0, sizeof(*w));
    w->op = op;
    int64_t dim = 1;
    w->cplx = 0;
    for (int32_t a = 0; a < op->n_species; ++a) {
        dim *= op->dim_s[a];
        if (op->h_im[a]) w->cplx = 1;
    }
    for (int32_t k = 0; k < op->n_pairs; ++k)
        if (op->k_im[k]) w->cplx = 1;
    w->dim = dim;
    int64_t s = 1;
    for (int32_t a = op->n_species - 1; a >= 0; --a) { w->stride[a] = (int32_t)s; s *= op->dim_s[a]; }
    w->wr = (double *)calloc((size_t)dim, sizeof(double));
    w->yr = (double *)calloc((size_t)dim, sizeof(double));
    w->wi = w->cplx ? (double *)calloc((size_t)dim, sizeof(double)) : NULL;
    w->yi = w->cplx ? (double *)calloc((size_t)dim, sizeof(double)) : NULL;
    if (!w->wr || !w->yr || (w->cplx && (!w->wi || !w->yi))) { aim_tp_work_free(w); return AIM_ERR_NOMEM; }
    for (int32_t k = 0; k < op->n_pairs; ++k) {
        const int32_t a = op->pair_a[k], b = op->pair_b[k], na = op->dim_s[a], nb = op->dim_s[b];
        const size_t nn = (size_t)na * (size_t)nb;
        w->mr[k] = (double *)calloc(nn * nn, sizeof(double));
        w->mi[k] = (w->cplx && op->k_im[k]) ? (double *)calloc(nn * nn, sizeof(double)) : NULL;
        if (!w->mr[k] || (w->cplx && op->k_im[k] && !w->mi[k])) { aim_tp_work_free(w); return AIM_ERR_NOMEM; }
        /* M[(i j), (i' j')] = K[i, i', j, j'] with K stored ((i na + i') nb + j) nb + j' */
        for (int32_t i = 0; i < na; ++i)
            for (int32_t ip = 0; ip < na; ++ip)
                for (int32_t j = 0; j < nb; ++j)
                    for (int32_t jp = 0; jp < nb; ++jp) {
                        const size_t src = (((size_t)i * (size_t)na + (size_t)ip) * (size_t)nb + (size_t)j) * (size_t)nb + (size_t)jp;
                        const size_t dst = ((size_t)i * (size_t)nb + (size_t)j) * nn + (size_t)ip * (size_t)nb + (size_t)jp;
                        w->mr[k][dst] = op->k_re[k][src];
                        if (w->mi[k]) w->mi[k][dst] = op->k_im[k][src];
                    }
    }
    return AIM_OK;
}

/* y = H v (and optionally y += nothing else): v, y are w->dim long; vi / yi are NULL for real vectors */
static int32_t aim_tp_apply(aim_tp_work *w, const double *vr, const double *vi, double *yr, double *yi)
{
    const aim_tp_operator *op = w->op;
    const int64_t dim = w->dim;
    memset(yr, 0, (size_t)dim * sizeof(double));
    if (yi) memset(yi, 0, (size_t)dim * sizeof(double));
    int32_t rc = AIM_OK;
    for (int32_t a = 0; a < op->n_species && rc == AIM_OK; ++a) {
        const int32_t na = op->dim_s[a], inner = w->stride[a];
        const int64_t outer = dim / ((int64_t)na * inner);
        for (int64_t o = 0; o < outer && rc == AIM_OK; ++o) {
            const size_t off = (size_t)o * (size_t)na * (size_t)inner;
            rc = aim_dgemm(0, 0, na, inner, na, 1.0, op->h_re[a], vr + off, 1.0, yr + off);
            if (rc == AIM_OK && op->h_im[a] && vi) rc = aim_dgemm(0, 0, na, inner, na, -1.0, op->h_im[a], vi + off, 1.0, yr + off);
            if (rc == AIM_OK && yi) {
                if (vi) rc = aim_dgemm(0, 0, na, inner, na, 1.0, op->h_re[a], vi + off, 1.0, yi + off);
                if (rc == AIM_OK && op->h_im[a]) rc = aim_dgemm(0, 0, na, inner, na, 1.0, op->h_im[a], vr + off, 1.0, yi + off);
            }
        }
    }
    for (int32_t k = 0; k < op->n_pairs && rc == AIM_OK; ++k) {
        const int32_t a = op->pair_a[k], b = op->pair_b[k], na = op->dim_s[a], nb = op->dim_s[b];
        const int32_t nn = na * nb;
        int64_t outer1 = 1, mid = 1, inner2 = 1;
        for (int32_t c = 0; c < a; ++c) outer1 *= op->dim_s[c];
        for (int32_t c = a + 1; c < b; ++c) mid *= op->dim_s[c];
        for (int32_t c = b + 1; c < op->n_species; ++c) inner2 *= op->dim_s[c];
        const int64_t rest = outer1 * mid * inner2;
        if (rest > INT32_MAX) return AIM_ERR_RANGE;
        /* gather W[(i j), r] */
        for (int64_t o1 = 0; o1 < outer1; ++o1)
            for (int32_t i = 0; i < na; ++i)
                for (int64_t m = 0; m < mid; ++m)
                    for (int32_t j = 0; j < nb; ++j) {
                        const int64_t flat0 = ((((o1 * na + i) * mid + m) * nb + j) * inner2);
                        const int64_t r0 = (o1 * mid + m) * inner2;
                        const size_t row = (size_t)i * (size_t)nb + (size_t)j;
                        for (int64_t l = 0; l < inner2; ++l) {
                            w->wr[row * (size_t)rest + (size_t)(r0 + l)] = vr[flat0 + l];
                            if (w->cplx) w->wi[row * (size_t)rest + (size_t)(r0 + l)] = vi ? vi[flat0 + l] : 0.0;
                        }
                    }
        /* Y = M W */
        rc = aim_dgemm(0, 0, nn, (int32_t)rest, nn, 1.0, w->mr[k], w->wr, 0.0, w->yr);
        if (rc == AIM_OK && w->mi[k] && w->cplx) rc = aim_dgemm(0, 0, nn, (int32_t)rest, nn, -1.0, w->mi[k], w->wi, 1.0, w->yr);
        if (rc == AIM_OK && w->cplx) {
            rc = aim_dgemm(0, 0, nn, (int32_t)rest, nn, 1.0, w->mr[k], w->wi, 0.0, w->yi);
            if (rc == AIM_OK && w->mi[k]) rc = aim_dgemm(0, 0, nn, (int32_t)rest, nn, 1.0, w->mi[k], w->wr, 1.0, w->yi);
        }
        if (rc != AIM_OK) break;
        /* scatter-add */
        for (int64_t o1 = 0; o1 < outer1; ++o1)
            for (int32_t i = 0; i < na; ++i)
                for (int64_t m = 0; m < mid; ++m)
                    for (int32_t j = 0; j < nb; ++j) {
                        const int64_t flat0 = ((((o1 * na + i) * mid + m) * nb + j) * inner2);
                        const int64_t r0 = (o1 * mid + m) * inner2;
                        const size_t row = (size_t)i * (size_t)nb + (size_t)j;
                        for (int64_t l = 0; l < inner2; ++l) {
                            yr[flat0 + l] += w->yr[row * (size_t)rest + (size_t)(r0 + l)];
                            if (yi) yi[flat0 + l] += w->yi[row * (size_t)rest + (size_t)(r0 + l)];
                        }
                    }
    }
    if (rc == AIM_OK && op->constant != 0.0)
        for (int64_t x = 0; x < dim; ++x) {
            yr[x] += op->constant * vr[x];
            if (yi && vi) yi[x] += op->constant * vi[x];
        }
    return rc;
}

/* diagonal of H */
static void aim_tp_diagonal(const aim_tp_operator *op, int64_t dim, double *d)
{
    int32_t idx[AIM_TP_MAX_SPECIES];
    for (int64_t x = 0; x < dim; ++x) {
        int64_t r = x;
        for (int32_t a = op->n_species - 1; a >= 0; --a) { idx[a] = (int32_t)(r % op->dim_s[a]); r /= op->dim_s[a]; }
        double v = op->constant;
        for (int32_t a = 0; a < op->n_species; ++a) v += op->h_re[a][(size_t)idx[a] * (size_t)op->dim_s[a] + (size_t)idx[a]];
        for (int32_t k = 0; k < op->n_pairs; ++k) {
            const int32_t a = op->pair_a[k], b = op->pair_b[k], na = op->dim_s[a], nb = op->dim_s[b];
            v += op->k_re[k][(((size_t)idx[a] * (size_t)na + (size_t)idx[a]) * (size_t)nb + (size_t)idx[b]) * (size_t)nb + (size_t)idx[b]];
        }
        d[x] = v;
    }
}

/* <x|y> over dim elements, split storage; a NULL imaginary part is zero */
static void aim_tp_dot(int64_t dim, const double *xr, const double *xi, const double *yr, const double *yi, double *re, double *im)
{
    double sr = 0.0, si = 0.0;
    for (int64_t k = 0; k < dim; ++k) {
        const double a = xr[k], b = xi ? xi[k] : 0.0, c = yr[k], d = yi ? yi[k] : 0.0;
        sr += a * c + b * d;
        si += a * d - b * c;
    }
    *re = sr;
    *im = si;
}

/* y += (cr + i ci) x */
static void aim_tp_axpy(int64_t dim, double cr, double ci, const double *xr, const double *xi, double *yr, double *yi)
{
    for (int64_t k = 0; k < dim; ++k) {
        const double a = xr[k], b = xi ? xi[k] : 0.0;
        yr[k] += cr * a - ci * b;
        if (yi) yi[k] += cr * b + ci * a;
    }
}

AIM_INTERNAL int32_t aim_tp_lowest(const aim_tp_operator *op, int32_t n_roots, double tol, int32_t max_iter,
                                   double *energy, double *vec_re, double *vec_im, aim_tp_report *rep)
{
    if (!op || n_roots < 1 || n_roots > 8 || !(tol > 0.0) || max_iter < 1 || !energy || !vec_re) return AIM_ERR_ARG;
    aim_tp_work w;
    int32_t rc = aim_tp_work_init(&w, op);
    if (rc != AIM_OK) return rc;
    const int64_t dim = w.dim;
    const int cplx = w.cplx;
    if (cplx && !vec_im) { aim_tp_work_free(&w); return AIM_ERR_ARG; }
    if (dim < n_roots) { aim_tp_work_free(&w); return AIM_ERR_RANGE; }
    const int32_t n_guess_req = aim_tp_guess_count(op, n_roots);
    int32_t maxsub = aim_tp_subspace_size(op, n_roots);
    if ((int64_t)maxsub > dim) maxsub = (int32_t)dim;
    const int32_t n_guess = (int64_t)n_guess_req > dim ? (int32_t)dim : n_guess_req;
    const size_t vlen = (size_t)dim;
    double *B = (double *)calloc((size_t)maxsub * vlen * (cplx ? 2u : 1u), sizeof(double));
    double *HB = (double *)calloc((size_t)maxsub * vlen * (cplx ? 2u : 1u), sizeof(double));
    double *diag = (double *)malloc(vlen * sizeof(double));
    double *xr = (double *)calloc(vlen, sizeof(double)), *xi = cplx ? (double *)calloc(vlen, sizeof(double)) : NULL;
    double *rr = (double *)calloc(vlen, sizeof(double)), *ri = cplx ? (double *)calloc(vlen, sizeof(double)) : NULL;
    double *Gr = (double *)calloc((size_t)maxsub * (size_t)maxsub, sizeof(double));
    double *Gi = (double *)calloc((size_t)maxsub * (size_t)maxsub, sizeof(double));
    double *th = (double *)calloc((size_t)maxsub, sizeof(double));
    double *Ur = (double *)calloc((size_t)maxsub * (size_t)maxsub, sizeof(double));
    double *Ui = (double *)calloc((size_t)maxsub * (size_t)maxsub, sizeof(double));
    double *Pr = (double *)calloc((size_t)maxsub * (size_t)maxsub, sizeof(double));
    double *Pi = (double *)calloc((size_t)maxsub * (size_t)maxsub, sizeof(double));
    if (!B || !HB || !diag || !xr || !rr || (cplx && (!xi || !ri)) || !Gr || !Gi || !th || !Ur || !Ui || !Pr || !Pi) {
        rc = AIM_ERR_NOMEM;
        goto done;
    }
#define AIM_TP_BR(k) (B + (size_t)(k) * vlen * (cplx ? 2u : 1u))
#define AIM_TP_BI(k) (cplx ? B + (size_t)(k) * vlen * 2u + vlen : NULL)
#define AIM_TP_HR(k) (HB + (size_t)(k) * vlen * (cplx ? 2u : 1u))
#define AIM_TP_HI(k) (cplx ? HB + (size_t)(k) * vlen * 2u + vlen : NULL)
    aim_tp_diagonal(op, dim, diag);
    /* guesses: the unit vectors on the lowest diagonal entries */
    int32_t m = 0;
    {
        int64_t *pick = (int64_t *)malloc((size_t)n_guess * sizeof(int64_t));
        if (!pick) { rc = AIM_ERR_NOMEM; goto done; }
        for (int32_t k = 0; k < n_guess; ++k) {
            int64_t best = -1;
            for (int64_t x = 0; x < dim; ++x) {
                int taken = 0;
                for (int32_t q = 0; q < k; ++q) if (pick[q] == x) taken = 1;
                if (!taken && (best < 0 || diag[x] < diag[best])) best = x;
            }
            pick[k] = best;
            AIM_TP_BR(m)[best] = 1.0;
            ++m;
        }
        free(pick);
        /* and two vectors of fixed pseudo-random entries, which have a component in every symmetry sector of the space, so that
         * the lowest state is not missed because the unit vectors sit in the wrong sector (a linear molecule has g and u) */
        uint64_t lcg = 0x9E3779B97F4A7C15ULL;
        for (int32_t k = 0; k < 2 && m < maxsub - 2 * n_roots - 8; ++k, ++m) {
            double *tr = AIM_TP_BR(m), *ti = AIM_TP_BI(m);
            double norm2 = 0.0;
            for (int64_t x = 0; x < dim; ++x) {
                lcg = lcg * 6364136223846793005ULL + 1442695040888963407ULL;
                const double u = (double)(lcg >> 11) * (1.0 / 9007199254740992.0) - 0.5;
                tr[x] = u;
                norm2 += u * u;
                if (cplx) {
                    lcg = lcg * 6364136223846793005ULL + 1442695040888963407ULL;
                    const double v = (double)(lcg >> 11) * (1.0 / 9007199254740992.0) - 0.5;
                    ti[x] = v;
                    norm2 += v * v;
                }
            }
            const double inv = 1.0 / sqrt(norm2);
            for (int64_t x = 0; x < dim; ++x) { tr[x] *= inv; if (cplx) ti[x] *= inv; }
            /* orthogonalize against the earlier vectors (the unit vectors and the previous random one) */
            for (int pass = 0; pass < 2; ++pass)
                for (int32_t j = 0; j < m; ++j) {
                    double cr, ci;
                    aim_tp_dot(dim, AIM_TP_BR(j), AIM_TP_BI(j), tr, ti, &cr, &ci);
                    aim_tp_axpy(dim, -cr, -ci, AIM_TP_BR(j), AIM_TP_BI(j), tr, ti);
                }
            double nn, junk;
            aim_tp_dot(dim, tr, ti, tr, ti, &nn, &junk);
            nn = sqrt(nn);
            for (int64_t x = 0; x < dim; ++x) { tr[x] /= nn; if (cplx) ti[x] /= nn; }
        }
    }
    int32_t nh = 0; /* basis vectors whose H image (and column of G) is known */
    int32_t n_matvec = 0, iter = 0, converged = 0, m_ritz = 0, n_still = 0;
    double prev_th[8] = {0, 0, 0, 0, 0, 0, 0, 0}, prev_res = INFINITY;
    double max_res = INFINITY;
    for (iter = 1; iter <= max_iter && rc == AIM_OK; ++iter) {
        for (; nh < m && rc == AIM_OK; ++nh) {
            rc = aim_tp_apply(&w, AIM_TP_BR(nh), AIM_TP_BI(nh), AIM_TP_HR(nh), AIM_TP_HI(nh));
            ++n_matvec;
            for (int32_t j = 0; j <= nh; ++j) { /* column nh of G, and its mirror */
                double re, im;
                aim_tp_dot(dim, AIM_TP_BR(j), AIM_TP_BI(j), AIM_TP_HR(nh), AIM_TP_HI(nh), &re, &im);
                Gr[(size_t)j * (size_t)maxsub + (size_t)nh] = re;
                Gi[(size_t)j * (size_t)maxsub + (size_t)nh] = im;
                Gr[(size_t)nh * (size_t)maxsub + (size_t)j] = re;
                Gi[(size_t)nh * (size_t)maxsub + (size_t)j] = -im;
            }
        }
        if (rc != AIM_OK) break;
        /* Ritz pairs of the m x m Hermitian matrix G (packed with stride m) */
        for (int32_t i = 0; i < m; ++i)
            for (int32_t j = 0; j < m; ++j) {
                Pr[(size_t)i * (size_t)m + (size_t)j] = Gr[(size_t)i * (size_t)maxsub + (size_t)j];
                Pi[(size_t)i * (size_t)m + (size_t)j] = Gi[(size_t)i * (size_t)maxsub + (size_t)j];
            }
        rc = aim_hermitian_eig(m, Pr, Pi, th, Ur, Ui);
        if (rc != AIM_OK) break;
        m_ritz = m;
        /* residuals of the wanted roots; correction vectors of the unconverged ones, appended after the basis */
        max_res = 0.0;
        int32_t added = 0;
        for (int32_t k = 0; k < n_roots; ++k) {
            memset(xr, 0, vlen * sizeof(double));
            memset(rr, 0, vlen * sizeof(double));
            if (cplx) { memset(xi, 0, vlen * sizeof(double)); memset(ri, 0, vlen * sizeof(double)); }
            for (int32_t j = 0; j < m; ++j) {
                const double ur = Ur[(size_t)j * (size_t)m + (size_t)k], ui = Ui[(size_t)j * (size_t)m + (size_t)k];
                aim_tp_axpy(dim, ur, ui, AIM_TP_BR(j), AIM_TP_BI(j), xr, xi);
                aim_tp_axpy(dim, ur, ui, AIM_TP_HR(j), AIM_TP_HI(j), rr, ri);
            }
            aim_tp_axpy(dim, -th[k], 0.0, xr, xi, rr, ri);
            double rn = 0.0, junk;
            aim_tp_dot(dim, rr, ri, rr, ri, &rn, &junk);
            rn = sqrt(rn);
            if (rn > max_res) max_res = rn;
            if (rn <= tol || m + added >= maxsub) continue;
            /* t = r / (theta - d), orthonormalized against the basis and the corrections so far (two passes) */
            double *tr = AIM_TP_BR(m + added), *ti = AIM_TP_BI(m + added);
            for (int64_t x = 0; x < dim; ++x) {
                double den = th[k] - diag[x];
                if (fabs(den) < 1e-4) den = den < 0.0 ? -1e-4 : 1e-4;
                tr[x] = rr[x] / den;
                if (cplx) ti[x] = ri[x] / den;
            }
            double n0, junk0;
            aim_tp_dot(dim, tr, ti, tr, ti, &n0, &junk0);
            n0 = sqrt(n0);
            for (int pass = 0; pass < 2; ++pass)
                for (int32_t j = 0; j < m + added; ++j) {
                    double cr, ci;
                    aim_tp_dot(dim, AIM_TP_BR(j), AIM_TP_BI(j), tr, ti, &cr, &ci);
                    aim_tp_axpy(dim, -cr, -ci, AIM_TP_BR(j), AIM_TP_BI(j), tr, ti);
                }
            double nn, junk2;
            aim_tp_dot(dim, tr, ti, tr, ti, &nn, &junk2);
            nn = sqrt(nn);
            /* a correction that the basis already holds to rounding carries noise only */
            if (nn < 1e-10 || nn < 1e-7 * n0) continue;
            for (int64_t x = 0; x < dim; ++x) {
                tr[x] /= nn;
                if (cplx) ti[x] /= nn;
            }
            ++added;
        }
        if (max_res <= tol) { converged = 1; break; }
        /* a cluster of states that the operator splits by less than tol (the nuclear-spin multiplet of a Gaunt operator)
         * leaves the residual of any vector in it at the splitting: the energy has then stopped moving at rounding level */
        {
            double dth = 0.0;
            for (int32_t k = 0; k < n_roots; ++k) dth = fmax(dth, fabs(th[k] - prev_th[k]));
            /* the residual must have stopped falling too: a vector that is still converging is not in a cluster */
            if (iter > 1 && max_res <= 1e-6 && dth <= 1e-12 * (1.0 + fabs(th[0])) && max_res >= 0.9 * prev_res) ++n_still;
            else n_still = 0;
            prev_res = max_res;
            for (int32_t k = 0; k < n_roots; ++k) prev_th[k] = th[k];
            if (n_still >= 4) { converged = 1; break; }
        }
        if (added == 0) break; /* no new direction: the subspace is exhausted */
        if (m + added > maxsub - n_roots) {
            /* thick restart onto the lowest Ritz vectors (the wanted roots and some of the cluster behind them); the
             * corrections are orthogonal to the old basis, hence to them */
            const int32_t keep = (2 * n_roots + 4 < m) ? 2 * n_roots + 4 : n_roots;
            const size_t stride_v = vlen * (cplx ? 2u : 1u);
            double *newB = (double *)calloc((size_t)keep * stride_v, sizeof(double));
            double *newH = (double *)calloc((size_t)keep * stride_v, sizeof(double));
            if (!newB || !newH) { free(newB); free(newH); rc = AIM_ERR_NOMEM; break; }
            for (int32_t k = 0; k < keep; ++k) {
                double *bk = newB + (size_t)k * stride_v, *hk = newH + (size_t)k * stride_v;
                for (int32_t j = 0; j < m; ++j) {
                    const double ur = Ur[(size_t)j * (size_t)m + (size_t)k], ui = Ui[(size_t)j * (size_t)m + (size_t)k];
                    aim_tp_axpy(dim, ur, ui, AIM_TP_BR(j), AIM_TP_BI(j), bk, cplx ? bk + vlen : NULL);
                    aim_tp_axpy(dim, ur, ui, AIM_TP_HR(j), AIM_TP_HI(j), hk, cplx ? hk + vlen : NULL);
                }
            }
            memmove(B + (size_t)keep * stride_v, B + (size_t)m * stride_v, (size_t)added * stride_v * sizeof(double));
            memcpy(B, newB, (size_t)keep * stride_v * sizeof(double));
            memcpy(HB, newH, (size_t)keep * stride_v * sizeof(double));
            free(newB); free(newH);
            memset(Gr, 0, (size_t)maxsub * (size_t)maxsub * sizeof(double));
            memset(Gi, 0, (size_t)maxsub * (size_t)maxsub * sizeof(double));
            for (int32_t k = 0; k < keep; ++k) Gr[(size_t)k * (size_t)maxsub + (size_t)k] = th[k];
            if (keep + added > maxsub) added = maxsub - keep;
            m = keep + added;
            nh = keep;
            m_ritz = 0; /* the Ritz coefficients refer to the replaced basis */
        } else {
            m += added;
        }
    }
    if (rc == AIM_OK && m_ritz > 0) {
        /* the Ritz vectors of the last eigenproblem */
        for (int32_t k = 0; k < n_roots; ++k) {
            double *vr = vec_re + (size_t)k * vlen, *vi_out = cplx ? vec_im + (size_t)k * vlen : NULL;
            memset(vr, 0, vlen * sizeof(double));
            if (vi_out) memset(vi_out, 0, vlen * sizeof(double));
            for (int32_t j = 0; j < m_ritz; ++j) {
                const double ur = Ur[(size_t)j * (size_t)m_ritz + (size_t)k], ui = Ui[(size_t)j * (size_t)m_ritz + (size_t)k];
                aim_tp_axpy(dim, ur, ui, AIM_TP_BR(j), AIM_TP_BI(j), vr, vi_out);
            }
            energy[k] = th[k];
        }
        if (rep) {
            rep->n_iter = iter > max_iter ? max_iter : iter;
            rep->n_matvec = n_matvec;
            rep->converged = converged;
            rep->max_residual = max_res;
            rep->dim = dim;
        }
        if (!converged) {
            aim_error_detail_set("matrix-free Davidson iteration of the product space (dimension %lld, %d roots) did not converge in %d "
                                 "iterations: largest residual %.2e against %.1e; the nuclear-spin cluster of a Gaunt operator holds "
                                 "the residual at its splitting (a different number of roots, or a larger c, may resolve it)",
                                 (long long)dim, (int)n_roots, (int)max_iter, max_res, tol);
            rc = AIM_ERR_CONVERGE;
        }
    } else if (rc == AIM_OK) {
        aim_error_detail_set("matrix-free Davidson iteration of the product space (dimension %lld) ended without a Ritz vector", (long long)dim);
        rc = AIM_ERR_CONVERGE;
    }
done:
    free(B); free(HB); free(diag); free(xr); free(xi); free(rr); free(ri); free(Gr); free(Gi); free(th);
    free(Ur); free(Ui); free(Pr); free(Pi);
    aim_tp_work_free(&w);
    return rc;
#undef AIM_TP_BR
#undef AIM_TP_BI
#undef AIM_TP_HR
#undef AIM_TP_HI
}

AIM_INTERNAL int32_t aim_tp_marginal(const aim_tp_operator *op, int32_t species, const double *v_re, const double *v_im,
                                     double *g_re, double *g_im)
{
    if (!op || species < 0 || species >= op->n_species || !v_re || !g_re || !g_im) return AIM_ERR_ARG;
    int64_t dim = 1;
    for (int32_t a = 0; a < op->n_species; ++a) dim *= op->dim_s[a];
    int64_t inner = 1, outer = 1;
    for (int32_t a = species + 1; a < op->n_species; ++a) inner *= op->dim_s[a];
    for (int32_t a = 0; a < species; ++a) outer *= op->dim_s[a];
    const int32_t n = op->dim_s[species];
    memset(g_re, 0, (size_t)n * (size_t)n * sizeof(double));
    memset(g_im, 0, (size_t)n * (size_t)n * sizeof(double));
    for (int64_t o = 0; o < outer; ++o)
        for (int32_t i = 0; i < n; ++i)
            for (int32_t j = 0; j < n; ++j) {
                double sr = 0.0, si = 0.0;
                const int64_t bi = (o * n + i) * inner, bj = (o * n + j) * inner;
                for (int64_t l = 0; l < inner; ++l) {
                    const double ar = v_re[bi + l], ai = v_im ? v_im[bi + l] : 0.0;
                    const double br = v_re[bj + l], bim = v_im ? v_im[bj + l] : 0.0;
                    sr += ar * br + ai * bim;
                    si += ai * br - ar * bim;
                }
                g_re[(size_t)i * (size_t)n + (size_t)j] += sr;
                g_im[(size_t)i * (size_t)n + (size_t)j] += si;
            }
    (void)dim;
    return AIM_OK;
}
