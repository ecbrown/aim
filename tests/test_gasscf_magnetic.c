/*
 * test_gasscf_magnetic.c — T2 of CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF: the magnetic CP-SA-GASSCF kernel on a hand-made model
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_magnetic.h"

/* A model has n determinants, np imaginary rotations, three fields and a 2x2 active space. H is a random symmetric
 * matrix (or a matrix with a degenerate pair), X_k and Z^b are random real antisymmetric matrices, A is symmetric,
 * g is random. The kernel (eigen-sum resolvent R, equal-weight roots removed in the SA sums) is checked against an
 * independent solve: every column of R is obtained from the bordered linear system [[H - E, C], [C^T, 0]] (C the
 * multiplet vectors) by LU, and the orbital equation is then solved as a plain dense linear system with the full
 * resolvents of all roots. No eigen-sum and no R^SA enter the reference. */

#define MAXN 8
#define MAXP 4
#define NF AIM_GAS_MAG_FIELDS

static uint64_t g_seed = 0x2545F4914F6CDD1DULL;
static double rnd(void)
{
    g_seed ^= g_seed >> 12; g_seed ^= g_seed << 25; g_seed ^= g_seed >> 27;
    return (double)((g_seed * 0x2545F4914F6CDD1DULL) >> 11) / 9007199254740992.0 - 0.5;
}

static int lu_solve(int n, const double *A_in, double *b_inout)
{
    double A[(2 * MAXN + 2) * (2 * MAXN + 2)];
    memcpy(A, A_in, (size_t)n * (size_t)n * sizeof(double));
    for (int c = 0; c < n; ++c) {
        int piv = c;
        for (int r = c + 1; r < n; ++r) if (fabs(A[r * n + c]) > fabs(A[piv * n + c])) piv = r;
        if (fabs(A[piv * n + c]) < 1e-300) return 0;
        if (piv != c) {
            for (int k = 0; k < n; ++k) { double t = A[c * n + k]; A[c * n + k] = A[piv * n + k]; A[piv * n + k] = t; }
            double t = b_inout[c]; b_inout[c] = b_inout[piv]; b_inout[piv] = t;
        }
        for (int r = c + 1; r < n; ++r) {
            const double f = A[r * n + c] / A[c * n + c];
            for (int k = c; k < n; ++k) A[r * n + k] -= f * A[c * n + k];
            b_inout[r] -= f * b_inout[c];
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        double v = b_inout[r];
        for (int k = r + 1; k < n; ++k) v -= A[r * n + k] * b_inout[k];
        b_inout[r] = v / A[r * n + r];
    }
    return 1;
}

typedef struct model {
    int n, np;
    double H[MAXN * MAXN], E[MAXN], V[MAXN * MAXN];       /* V[r*n + i]: component r of eigenvector i */
    double X[MAXP][MAXN * MAXN], Z[NF][MAXN * MAXN];
    double A[MAXP * MAXP], g[NF][MAXP];
    double Et[2][2][MAXN * MAXN];                           /* transition operators of the model active space */
} model;

static void eigenvector(const model *m, int j, double *c)
{
    for (int r = 0; r < m->n; ++r) c[r] = m->V[r * m->n + j];
}

static void antisym(int n, double scale, double *M)
{
    for (int r = 0; r < n; ++r) {
        M[r * n + r] = 0.0;
        for (int c = r + 1; c < n; ++c) { M[r * n + c] = scale * rnd(); M[c * n + r] = -M[r * n + c]; }
    }
}

static void build_model(model *m, int n, int np, const double *spectrum)
{
    memset(m, 0, sizeof(*m));
    m->n = n; m->np = np;
    /* H = Q diag(spectrum) Q^T with a random orthogonal Q (Gram-Schmidt) */
    double Q[MAXN * MAXN];
    for (int c = 0; c < n; ++c) {
        double v[MAXN];
        for (int r = 0; r < n; ++r) v[r] = rnd();
        for (int k = 0; k < c; ++k) {
            double d = 0.0;
            for (int r = 0; r < n; ++r) d += v[r] * Q[r * n + k];
            for (int r = 0; r < n; ++r) v[r] -= d * Q[r * n + k];
        }
        double nn = 0.0;
        for (int r = 0; r < n; ++r) nn += v[r] * v[r];
        nn = sqrt(nn);
        for (int r = 0; r < n; ++r) Q[r * n + c] = v[r] / nn;
    }
    for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) {
        double v = 0.0;
        for (int k = 0; k < n; ++k) v += Q[a * n + k] * spectrum[k] * Q[b * n + k];
        m->H[a * n + b] = v;
    }
    for (int k = 0; k < n; ++k) m->E[k] = spectrum[k];
    memcpy(m->V, Q, (size_t)n * (size_t)n * sizeof(double));
    for (int k = 0; k < np; ++k) antisym(n, 0.4, m->X[k]);
    for (int b = 0; b < NF; ++b) antisym(n, 0.4, m->Z[b]);
    for (int k = 0; k < np; ++k) for (int l = 0; l <= k; ++l) {
        double v = (k == l ? 4.0 + rnd() : 0.5 * rnd());
        m->A[k * np + l] = m->A[l * np + k] = v;
    }
    for (int b = 0; b < NF; ++b) for (int k = 0; k < np; ++k) m->g[b][k] = rnd();
    for (int t = 0; t < 2; ++t) for (int u = 0; u < 2; ++u) for (int a = 0; a < n * n; ++a) m->Et[t][u][a] = rnd();
}

/* ---- sector operators (eigen-sum, the production dense route in miniature) ------------------------------------ */
static int32_t op_count(void *ctx, double energy, double tol, int32_t *count)
{
    const model *m = ctx;
    *count = 0;
    for (int k = 0; k < m->n; ++k) if (fabs(m->E[k] - energy) <= tol) ++*count;
    return AIM_OK;
}

static int32_t op_apply_R(void *ctx, double energy, int32_t n_excl, const double *excl, int32_t n_vec, const double *rhs,
                          double *out, double *residual)
{
    const model *m = ctx;
    const int n = m->n;
    *residual = 0.0;
    for (int v = 0; v < n_vec; ++v) {
        double perp[MAXN], acc[MAXN] = {0.0};
        memcpy(perp, rhs + (size_t)v * (size_t)n, (size_t)n * sizeof(double));
        for (int e = 0; e < n_excl; ++e) {
            double d = 0.0;
            for (int r = 0; r < n; ++r) d += excl[(size_t)e * (size_t)n + (size_t)r] * perp[r];
            for (int r = 0; r < n; ++r) perp[r] -= d * excl[(size_t)e * (size_t)n + (size_t)r];
        }
        for (int j = 0; j < n; ++j) {
            if (fabs(m->E[j] - energy) < 1e-9) continue;
            double d = 0.0;
            for (int r = 0; r < n; ++r) d += m->V[r * n + j] * perp[r];
            for (int r = 0; r < n; ++r) acc[r] += m->V[r * n + j] * d / (m->E[j] - energy);
        }
        for (int e = 0; e < n_excl; ++e) {
            double d = 0.0;
            for (int r = 0; r < n; ++r) d += excl[(size_t)e * (size_t)n + (size_t)r] * acc[r];
            for (int r = 0; r < n; ++r) acc[r] -= d * excl[(size_t)e * (size_t)n + (size_t)r];
        }
        memcpy(out + (size_t)v * (size_t)n, acc, (size_t)n * sizeof(double));
    }
    return AIM_OK;
}

static int32_t op_transition(void *ctx, const double *c, const double *d, double *gamma1)
{
    const model *m = ctx;
    const int n = m->n;
    for (int t = 0; t < 2; ++t) for (int u = 0; u < 2; ++u) {
        double a = 0.0, b = 0.0;
        for (int r = 0; r < n; ++r) for (int s = 0; s < n; ++s) {
            a += c[r] * m->Et[t][u][r * n + s] * d[s];
            b += d[r] * m->Et[t][u][r * n + s] * c[s];
        }
        gamma1[t * 2 + u] = a - b;
    }
    return AIM_OK;
}

/* ---- the independent reference -------------------------------------------------------------------------------- */
typedef struct refsol {
    double S[NF][MAXP];
    double delta[MAXN][NF][MAXN];
} refsol;

/* d = -R rhs from the bordered system (so d is the CI response to the source), R without the vectors `cl` */
static int bordered(const model *m, double energy, int n_cl, const double *cl, const double *rhs, double *out)
{
    const int n = m->n, nb = n + n_cl;
    double B[(2 * MAXN + 2) * (2 * MAXN + 2)] = {0.0}, r[2 * MAXN + 2] = {0.0}, perp[MAXN];
    memcpy(perp, rhs, (size_t)n * sizeof(double));
    for (int e = 0; e < n_cl; ++e) {
        double d = 0.0;
        for (int k = 0; k < n; ++k) d += cl[e * n + k] * perp[k];
        for (int k = 0; k < n; ++k) perp[k] -= d * cl[e * n + k];
    }
    for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) B[a * nb + b] = m->H[a * n + b] - (a == b ? energy : 0.0);
    for (int e = 0; e < n_cl; ++e) for (int k = 0; k < n; ++k) { B[k * nb + n + e] = cl[e * n + k]; B[(n + e) * nb + k] = cl[e * n + k]; }
    for (int k = 0; k < n; ++k) r[k] = -perp[k];
    if (!lu_solve(nb, B, r)) return 0;
    memcpy(out, r, (size_t)n * sizeof(double));
    return 1;
}

static void fill_rows(const model *m, int nr, const int *idx, double *Xrows /* [nr][np][n] */, double *Zrows /* [nr][NF][n] */)
{
    const int n = m->n, np = m->np;
    for (int i = 0; i < nr; ++i) {
        double c[MAXN];
        eigenvector(m, idx[i], c);
        for (int k = 0; k < np; ++k) for (int a = 0; a < n; ++a) {
            double x = 0.0;
            for (int b = 0; b < n; ++b) x += m->X[k][a * n + b] * c[b];
            Xrows[((size_t)i * (size_t)np + (size_t)k) * (size_t)n + (size_t)a] = x;
        }
        for (int bf = 0; bf < NF; ++bf) for (int a = 0; a < n; ++a) {
            double z = 0.0;
            for (int b = 0; b < n; ++b) z += m->Z[bf][a * n + b] * c[b];
            Zrows[((size_t)i * NF + (size_t)bf) * (size_t)n + (size_t)a] = z;
        }
    }
}

static int reference(const model *m, int nr, const int *idx, const double *w, int use_cluster_of_degenerate,
                     refsol *out, double *Xrows /* [nr][np][n] */, double *Zrows /* [nr][NF][n] */)
{
    fill_rows(m, nr, idx, Xrows, Zrows);
    const int n = m->n, np = m->np;
    double Mmat[MAXP * MAXP], rhs[NF][MAXP];
    memcpy(Mmat, m->A, (size_t)np * (size_t)np * sizeof(double));
    for (int b = 0; b < NF; ++b) for (int k = 0; k < np; ++k) rhs[b][k] = -m->g[b][k];
    double D[MAXN][MAXP][MAXN], e0[MAXN][NF][MAXN];
    for (int i = 0; i < nr; ++i) {
        double c[MAXN], cl[MAXN * MAXN];
        int ncl = 0;
        eigenvector(m, idx[i], c);
        for (int j = 0; j < n; ++j) if (use_cluster_of_degenerate && fabs(m->E[j] - m->E[idx[i]]) < 1e-9) eigenvector(m, j, cl + (ncl++) * n);
        if (!use_cluster_of_degenerate) { memcpy(cl, c, (size_t)n * sizeof(double)); ncl = 1; }
        for (int k = 0; k < np; ++k) {
            double x[MAXN];
            for (int a = 0; a < n; ++a) { x[a] = 0.0; for (int b = 0; b < n; ++b) x[a] += m->X[k][a * n + b] * c[b]; }
            memcpy(Xrows + ((size_t)i * (size_t)np + (size_t)k) * (size_t)n, x, (size_t)n * sizeof(double));
            double d[MAXN];
            if (!bordered(m, m->E[idx[i]], ncl, cl, x, d)) return 0;
            for (int a = 0; a < n; ++a) D[i][k][a] = d[a];
        }
        for (int b = 0; b < NF; ++b) {
            double z[MAXN], d[MAXN];
            for (int a = 0; a < n; ++a) { z[a] = 0.0; for (int bb = 0; bb < n; ++bb) z[a] += m->Z[b][a * n + bb] * c[bb]; }
            memcpy(Zrows + ((size_t)i * NF + (size_t)b) * (size_t)n, z, (size_t)n * sizeof(double));
            if (!bordered(m, m->E[idx[i]], ncl, cl, z, d)) return 0;
            for (int a = 0; a < n; ++a) e0[i][b][a] = d[a];
        }
        if (w[i] > 0.0) {
            for (int k = 0; k < np; ++k) for (int l = 0; l < np; ++l) {
                double dot = 0.0;
                for (int a = 0; a < n; ++a) dot += Xrows[((size_t)i * (size_t)np + (size_t)k) * (size_t)n + (size_t)a] * D[i][l][a];
                Mmat[k * np + l] += 2.0 * w[i] * dot;
            }
            for (int b = 0; b < NF; ++b) for (int k = 0; k < np; ++k) {
                double dot = 0.0;
                for (int a = 0; a < n; ++a) dot += Xrows[((size_t)i * (size_t)np + (size_t)k) * (size_t)n + (size_t)a] * e0[i][b][a];
                rhs[b][k] -= 2.0 * w[i] * dot;
            }
        }
    }
    for (int b = 0; b < NF; ++b) {
        double x[MAXP];
        memcpy(x, rhs[b], (size_t)np * sizeof(double));
        if (!lu_solve(np, Mmat, x)) return 0;
        memcpy(out->S[b], x, (size_t)np * sizeof(double));
        for (int i = 0; i < nr; ++i) for (int a = 0; a < n; ++a) {
            double v = e0[i][b][a];
            for (int k = 0; k < np; ++k) v += x[k] * D[i][k][a];
            out->delta[i][b][a] = v;
        }
    }
    return 1;
}

static int run_case(const char *name, const model *m, int nr, const int *idx, const double *w, double tol)
{
    const int n = m->n, np = m->np;
    refsol ref;
    double Xrows[MAXN * MAXP * MAXN], Zrows[MAXN * NF * MAXN];
    if (!reference(m, nr, idx, w, 1, &ref, Xrows, Zrows)) { fprintf(stderr, "%s: reference solve failed\n", name); return 0; }
    double ci[MAXN][MAXN];
    aim_gas_mag_root roots[MAXN];
    for (int i = 0; i < nr; ++i) {
        eigenvector(m, idx[i], ci[i]);
        roots[i] = (aim_gas_mag_root){.state_id = i, .weight = w[i], .energy = m->E[idx[i]], .sector = 0, .n_det = n,
                                       .ci = ci[i], .X = Xrows + (size_t)i * (size_t)np * (size_t)n,
                                       .Z = Zrows + (size_t)i * NF * (size_t)n, .transition = op_transition,
                                       .transition_context = (void *)m};
    }
    aim_gas_mag_sector_ops ops = {.context = (void *)m, .count_near = op_count, .apply_R = op_apply_R};
    aim_gas_mag_problem pr = {.n_states = (size_t)nr, .n_pair = (size_t)np, .n_sector = 1, .n_active = 2, .roots = roots,
                              .sectors = &ops, .A = m->A, .g = &m->g[0][0]};
    /* g is [NF][MAXP]; the kernel wants [NF][np] */
    double g[NF * MAXP];
    for (int b = 0; b < NF; ++b) for (int k = 0; k < np; ++k) g[b * np + k] = m->g[b][k];
    pr.g = g;
    aim_gas_mag_result res;
    aim_gas_mag_report rep;
    int32_t rc = aim_gas_cp_magnetic(&pr, &res, &rep);
    if (rc != AIM_OK) { fprintf(stderr, "%s: kernel status %d: %s\n", name, (int)rc, rep.detail); return 0; }
    double worst = 0.0;
    for (int b = 0; b < NF; ++b) for (int k = 0; k < np; ++k) worst = fmax(worst, fabs(res.S[b * np + k] - ref.S[b][k]));
    double worst_delta = 0.0;
    for (int i = 0; i < nr; ++i) for (int b = 0; b < NF; ++b) for (int a = 0; a < n; ++a)
        worst_delta = fmax(worst_delta, fabs(res.delta[res.delta_offset[i] + (size_t)b * (size_t)n + (size_t)a] - ref.delta[i][b][a]));
    /* gamma1 per root from the reference delta */
    double worst_gamma = 0.0, worst_sa = 0.0;
    double sa[NF][4] = {{0.0}};
    for (int i = 0; i < nr; ++i) for (int b = 0; b < NF; ++b) {
        double g1[4];
        op_transition((void *)m, ci[i], ref.delta[i][b], g1);
        for (int t = 0; t < 4; ++t) {
            worst_gamma = fmax(worst_gamma, fabs(res.gamma1[((size_t)i * NF + (size_t)b) * 4 + (size_t)t] - g1[t]));
            sa[b][t] += w[i] * g1[t];
        }
    }
    for (int b = 0; b < NF; ++b) for (int t = 0; t < 4; ++t) worst_sa = fmax(worst_sa, fabs(res.gamma1_sa[b * 4 + t] - sa[b][t]));
    const int ok = worst < tol && worst_delta < tol && worst_gamma < tol && worst_sa < tol && rep.max_equation_residual < 1e-9 &&
                   rep.negative_curvatures == 0;
    printf("%-52s S %.1e delta %.1e gamma1 %.1e gamma1_SA %.1e residual %.1e multiplets %d %s\n", name, worst, worst_delta,
           worst_gamma, worst_sa, rep.max_equation_residual, (int)rep.n_multiplets, ok ? "ok" : "FAILED");
    if (res.n_multiplets) {
        for (size_t mi = 0; mi < res.n_multiplets; ++mi) {
            const aim_gas_mag_multiplet *mp = res.multiplets + mi;
            double antisym_defect = 0.0, diag = 0.0;
            for (int b = 0; b < NF; ++b) for (int p = 0; p < mp->n_members; ++p) for (int q = 0; q < mp->n_members; ++q) {
                antisym_defect = fmax(antisym_defect, fabs(mp->zeeman[b][p * 16 + q] + mp->zeeman[b][q * 16 + p]));
                if (p == q) diag = fmax(diag, fabs(mp->zeeman[b][p * 16 + q]));
            }
            if (!(antisym_defect < 1e-10 && diag < 1e-10)) { fprintf(stderr, "%s: Zeeman matrix not antisymmetric\n", name); aim_gas_mag_result_destroy(&res); return 0; }
        }
    }
    aim_gas_mag_result_destroy(&res);
    return ok;
}

static int expect_refusal(const char *name, const model *m, int nr, const int *idx, const double *w, const char *want)
{
    const int n = m->n, np = m->np;
    double Xrows[MAXN * MAXP * MAXN], Zrows[MAXN * NF * MAXN], ci[MAXN][MAXN];
    fill_rows(m, nr, idx, Xrows, Zrows);
    aim_gas_mag_root roots[MAXN];
    for (int i = 0; i < nr; ++i) {
        eigenvector(m, idx[i], ci[i]);
        roots[i] = (aim_gas_mag_root){.state_id = i, .weight = w[i], .energy = m->E[idx[i]], .sector = 0, .n_det = n, .ci = ci[i],
                                       .X = Xrows + (size_t)i * (size_t)np * (size_t)n, .Z = Zrows + (size_t)i * NF * (size_t)n,
                                       .transition = op_transition, .transition_context = (void *)m};
    }
    aim_gas_mag_sector_ops ops = {.context = (void *)m, .count_near = op_count, .apply_R = op_apply_R};
    double g[NF * MAXP];
    for (int b = 0; b < NF; ++b) for (int k = 0; k < np; ++k) g[b * np + k] = m->g[b][k];
    aim_gas_mag_problem pr = {.n_states = (size_t)nr, .n_pair = (size_t)np, .n_sector = 1, .n_active = 2, .roots = roots,
                              .sectors = &ops, .A = m->A, .g = g};
    aim_gas_mag_result res;
    aim_gas_mag_report rep;
    int32_t rc = aim_gas_cp_magnetic(&pr, &res, &rep);
    const int ok = rc == AIM_ERR_PRECISION && strncmp(rep.detail, want, strlen(want)) == 0 && !res.S;
    printf("%-52s refused: %s %s\n", name, rep.detail, ok ? "ok" : "FAILED");
    if (rc == AIM_OK) aim_gas_mag_result_destroy(&res);
    return ok;
}

/* T12: what is diagnosed and not refused. A small gap between ensemble roots of unequal weight is flagged, a negative curvature
 * of the Schur-complemented Hessian is counted and flagged, and the solution is still the exact one (checked by the same
 * independent bordered-system reference). */
static int diag_case(const char *name, const model *m, int nr, const int *idx, const double *w, int32_t want_flags, int want_negative)
{
    const int n = m->n, np = m->np;
    refsol ref;
    double Xrows[MAXN * MAXP * MAXN], Zrows[MAXN * NF * MAXN], ci[MAXN][MAXN];
    if (!reference(m, nr, idx, w, 1, &ref, Xrows, Zrows)) { fprintf(stderr, "%s: reference failed\n", name); return 0; }
    aim_gas_mag_root roots[MAXN];
    for (int i = 0; i < nr; ++i) {
        eigenvector(m, idx[i], ci[i]);
        roots[i] = (aim_gas_mag_root){.state_id = i, .weight = w[i], .energy = m->E[idx[i]], .sector = 0, .n_det = n, .ci = ci[i],
                                       .X = Xrows + (size_t)i * (size_t)np * (size_t)n, .Z = Zrows + (size_t)i * NF * (size_t)n,
                                       .transition = op_transition, .transition_context = (void *)m};
    }
    aim_gas_mag_sector_ops ops = {.context = (void *)m, .count_near = op_count, .apply_R = op_apply_R};
    double g[NF * MAXP];
    for (int b = 0; b < NF; ++b) for (int k = 0; k < np; ++k) g[b * np + k] = m->g[b][k];
    aim_gas_mag_problem pr = {.n_states = (size_t)nr, .n_pair = (size_t)np, .n_sector = 1, .n_active = 2, .roots = roots,
                              .sectors = &ops, .A = m->A, .g = g};
    aim_gas_mag_result res;
    aim_gas_mag_report rep;
    const int32_t rc = aim_gas_cp_magnetic(&pr, &res, &rep);
    int ok = rc == AIM_OK && (rep.diagnostics & want_flags) == want_flags && (want_negative < 0 || (rep.negative_curvatures > 0) == want_negative);
    double worst = 0.0;
    if (ok) for (int b = 0; b < NF; ++b) for (int k = 0; k < np; ++k) worst = fmax(worst, fabs(res.S[b * np + k] - ref.S[b][k]));
    ok = ok && worst < 1e-8 * (1.0 + fabs(ref.S[0][0]));
    printf("%-52s diagnostics 0x%x (wanted 0x%x) negative curvatures %d  |S - reference| %.1e  %s\n", name, rc == AIM_OK ? (unsigned)rep.diagnostics : 0u,
           (unsigned)want_flags, rc == AIM_OK ? (int)rep.negative_curvatures : -1, worst, ok ? "ok" : "FAILED");
    if (rc == AIM_OK) aim_gas_mag_result_destroy(&res);
    return ok;
}

int main(void)
{
    int ok = 1;
    model m;
    /* 1. nondegenerate, weights 0.55/0.45 and a zero-weight third root */
    const double spec1[] = {-3.0, -1.7, -0.4, 0.9, 1.8, 3.0};
    build_model(&m, 6, 3, spec1);
    {
        const int idx[] = {0, 1, 3};
        const double w[] = {0.55, 0.45, 0.0};
        ok &= run_case("nondegenerate SA(0.55,0.45) + zero-weight root", &m, 3, idx, w, 1e-11);
    }
    /* 2. equal weights without degeneracy: the SA sums drop the mutual terms (R^SA), the reference keeps them */
    {
        const int idx[] = {0, 1, 2};
        const double w[] = {0.5, 0.5, 0.0};
        ok &= run_case("equal weights 0.5/0.5, gap 1.3 (R^SA vs full R)", &m, 3, idx, w, 1e-11);
    }
    /* 3. degenerate equal-weight pair, zero-weight root and a weighted ground state */
    const double spec2[] = {-3.0, -1.0, -1.0, 0.5, 1.2, 2.0};
    build_model(&m, 6, 4, spec2);
    {
        const int idx[] = {0, 1, 2, 3};
        const double w[] = {0.4, 0.3, 0.3, 0.0};
        ok &= run_case("degenerate pair 0.3/0.3 + 0.4 + zero-weight root", &m, 4, idx, w, 1e-11);
    }
    /* 4. refusals */
    {
        const int idx[] = {0, 1, 2};
        const double w[] = {0.4, 0.5, 0.1};
        ok &= expect_refusal("unequal weights inside the multiplet", &m, 3, idx, w, "degenerate_cluster_unequal_weights");
    }
    {
        const int idx[] = {0, 1};
        const double w[] = {0.5, 0.5};
        ok &= expect_refusal("one partner of a multiplet only", &m, 2, idx, w, "degenerate_partner_outside_ensemble");
    }
    /* 5. singular Schur complement: np = 1 and A equal to 2 sum w X^T R X */
    {
        model q;
        const double spec3[] = {-3.0, -1.7, -0.4, 0.9, 1.8, 3.0};
        build_model(&q, 6, 1, spec3);
        const int idx[] = {0, 1};
        const double w[] = {0.55, 0.45};
        double A = 0.0;
        q.A[0] = 1.0;
        {
            /* the reference matrix M = A + 2 sum w X^T D with D = -R X, so 2 sum w X^T R X = A_old - M ... */
            double Mmat = q.A[0];
            for (int i = 0; i < 2; ++i) {
                double c[MAXN], x[MAXN], d[MAXN];
                eigenvector(&q, idx[i], c);
                for (int a = 0; a < 6; ++a) { x[a] = 0.0; for (int b = 0; b < 6; ++b) x[a] += q.X[0][a * 6 + b] * c[b]; }
                bordered(&q, q.E[idx[i]], 1, c, x, d);
                double dot = 0.0;
                for (int a = 0; a < 6; ++a) dot += x[a] * d[a];
                Mmat += 2.0 * w[i] * dot;
            }
            A = q.A[0] - Mmat;                       /* A such that A + 2 sum w X^T D = 0 */
            q.A[0] = A;
            ok &= expect_refusal("singular Schur complement (one pair)", &q, 2, idx, w, "mag_null_orbital_mode");
        }
    }
    /* 6. diagnostics: unequal weights 0.7/0.3 at a gap of 5e-5 (below the soft gap 1e-4), and a Hessian with a negative curvature */
    {
        model q;
        const double spec4[] = {-3.0, -2.99995, -0.4, 0.9, 1.8, 3.0};
        build_model(&q, 6, 2, spec4);
        const int idx[] = {0, 1};
        const double w[] = {0.7, 0.3};
        ok &= diag_case("small gap, unequal weights", &q, 2, idx, w, AIM_GAS_MAG_DIAG_SMALL_GAP_UNEQUAL | AIM_GAS_MAG_DIAG_QUASI_DEGENERATE, -1);
        build_model(&q, 6, 2, spec1);
        q.A[0] = -6.0; q.A[3] = -5.0; q.A[1] = q.A[2] = 0.1;
        const double w2[] = {0.6, 0.4};
        ok &= diag_case("negative curvature of the Schur complement", &q, 2, idx, w2, AIM_GAS_MAG_DIAG_NEGATIVE_CURVATURE, 1);
    }
    /* 7. degeneracy_tolerance <= 0 selects 1e-8, transitive chain clustering, and outside_min_gap diagnostic */
    {
        model q;
        const double spec5[] = {-3.0, -3.0 + 0.75e-8, -3.0 + 1.5e-8, -0.4, 0.9, 1.8};
        build_model(&q, 6, 2, spec5);
        const int idx[] = {0, 1, 2};
        const double w[] = {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
        double Xrows[MAXN * MAXP * MAXN], Zrows[MAXN * NF * MAXN], ci[MAXN][MAXN];
        fill_rows(&q, 3, idx, Xrows, Zrows);
        aim_gas_mag_root roots[MAXN];
        for (int i = 0; i < 3; ++i) {
            eigenvector(&q, idx[i], ci[i]);
            roots[i] = (aim_gas_mag_root){.state_id = i, .weight = w[i], .energy = q.E[idx[i]], .sector = 0, .n_det = 6,
                                          .ci = ci[i], .X = Xrows + (size_t)i * 2u * 6u, .Z = Zrows + (size_t)i * NF * 6u,
                                          .transition = op_transition, .transition_context = &q};
        }
        aim_gas_mag_sector_ops ops = {.context = &q, .count_near = op_count, .apply_R = op_apply_R};
        double g[NF * MAXP];
        for (int b = 0; b < NF; ++b) for (int k = 0; k < 2; ++k) g[b * 2 + k] = q.g[b][k];
        aim_gas_mag_problem pr = {.n_states = 3, .n_pair = 2, .n_sector = 1, .n_active = 2, .roots = roots,
                                  .sectors = &ops, .A = q.A, .g = g, .degeneracy_tolerance = 0.0};
        aim_gas_mag_result res;
        aim_gas_mag_report rep;
        const int32_t rc = aim_gas_cp_magnetic(&pr, &res, &rep);
        const int pass = rc == AIM_OK && rep.n_multiplets == 1 && res.multiplet_of[0] == 0 &&
                         res.multiplet_of[1] == 0 && res.multiplet_of[2] == 0 && res.multiplets[0].n_members == 3 &&
                         isfinite(rep.max_multiplet_zeeman_norm);
        printf("%-52s rc %d multiplets %d members %d %s\n", "transitive chain clustering (tol=0 -> 1e-8)", (int)rc,
               (int)rep.n_multiplets, res.multiplets ? (int)res.multiplets[0].n_members : -1, pass ? "ok" : "FAILED");
        ok &= pass;
        if (rc == AIM_OK) aim_gas_mag_result_destroy(&res);
    }
    {
        model q;
        const double spec6[] = {-3.0, -2.99995, -0.4, 0.9, 1.8, 3.0};
        build_model(&q, 6, 2, spec6);
        const int idx[] = {0};
        double Xrows[MAXN * MAXP * MAXN], Zrows[MAXN * NF * MAXN], ci[MAXN][MAXN];
        fill_rows(&q, 1, idx, Xrows, Zrows);
        eigenvector(&q, idx[0], ci[0]);
        aim_gas_mag_root root = {.state_id = 0, .weight = 1.0, .energy = q.E[0], .sector = 0, .n_det = 6,
                                 .ci = ci[0], .X = Xrows, .Z = Zrows, .transition = op_transition, .transition_context = &q};
        aim_gas_mag_sector_ops ops = {.context = &q, .count_near = op_count, .apply_R = op_apply_R};
        double g[NF * MAXP];
        for (int b = 0; b < NF; ++b) for (int k = 0; k < 2; ++k) g[b * 2 + k] = q.g[b][k];
        aim_gas_mag_problem pr = {.n_states = 1, .n_pair = 2, .n_sector = 1, .n_active = 2, .roots = &root,
                                  .sectors = &ops, .A = q.A, .g = g, .degeneracy_tolerance = 0.0};
        aim_gas_mag_result res;
        aim_gas_mag_report rep;
        const int32_t rc = aim_gas_cp_magnetic(&pr, &res, &rep);
        const int pass = rc == AIM_OK && (rep.diagnostics & AIM_GAS_MAG_DIAG_SMALL_GAP_OUTSIDE) != 0;
        printf("%-52s rc %d diag 0x%x %s\n", "outside near-degenerate diagnostic", (int)rc,
               (unsigned)rep.diagnostics, pass ? "ok" : "FAILED");
        ok &= pass;
        if (rc == AIM_OK) aim_gas_mag_result_destroy(&res);
    }
    if (!ok) fprintf(stderr, "magnetic CP kernel model test failed\n");
    return ok ? 0 : 1;
}
