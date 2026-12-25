/*
 * aim_ints_sym.c -- the point group in the direct Fock build of the native SCF
 *
 * The native RHF/ROHF builds J and K of every iteration from all canonical shell quartets. For a molecule whose
 * nuclei, basis set and one-electron integrals a group G maps onto themselves, a density that is invariant under G gives
 * Coulomb and exchange matrices that are invariant too, and the quartets of one G-orbit contribute the same up to the
 * rotation of the AOs. So one canonical quartet per orbit is evaluated, with the weight of its orbit, and the sum is
 * projected onto the invariant matrices:
 *
 *     J = P [ sum over representatives c of w(c) J(c) ],   P[X] = (1/|G|) sum_g T(g)^t X T(g),   w(c) = |G| / |stab c|.
 *
 * T(g) is the action of g on the AOs: shell s goes to the shell at the image of its centre with the same exponents and
 * contraction, and the 2l+1 (or l-th Cartesian) functions of the shell mix by the Wigner matrix of the rotation,
 * which is computed from the shell's own function table (the rotation of the Cartesian monomials, restricted to the
 * span of the shell's functions), so that real or Cartesian shells, any normalisation and any orientation of the
 * molecule are covered without a convention table.
 *
 * Nothing here is taken on trust. An operation is used only after (1) the nuclear frame and the declared field map onto
 * themselves (aim_sym_detect_atoms), (2) the basis maps onto itself (every shell has an image shell), (3) S and the core
 * Hamiltonian, which the SCF is built on, are invariant to a relative residual of 1e-10 under T(g) (this tests the
 * Wigner matrices and the geometry together; a geometry that is symmetric to 1e-7 bohr but not to 1e-11 is not
 * symmetric for the integrals), and (4) the first reduced Fock build agrees with explicit integrals on a few sampled
 * shell-pair blocks. Every iteration then measures the invariance defect of the density it is given under each operation
 * and uses the largest subgroup under which it is invariant (the identity alone is the plain C1 build). Nothing is
 * symmetrized: a density that is not invariant is built in a smaller group, and the report says which.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------------------------------------------------------
 * the object
 * ------------------------------------------------------------------------------------------------------------ */

struct aim_ints_sym {
    int32_t   n_ops;      /* operations, the identity first */
    int32_t   nsh, nao;
    int32_t   max_nf;
    int32_t  *sperm;      /* [n_ops * nsh]: the image of shell s under operation k */
    int32_t  *sh_nf;      /* [nsh] */
    int32_t  *ao_off;     /* [nsh + 1] */
    int32_t  *ao_flat;    /* [nao]: the AO indices of the shells, in shell order */
    double  **dmat;       /* [n_ops * nsh]: full shell blocks, row f (source), column f' (image) */
    double   *dm_store;
    int32_t  *mul;        /* [n_ops * n_ops]: index of the product g_i g_j, or -1 */
    double   *R;          /* [9 n_ops] the operation matrices, row-major */
};

AIM_INTERNAL int32_t aim_ints_sym_n_ops(const aim_ints_sym *sy)
{
    return sy ? sy->n_ops : 0;
}

AIM_INTERNAL void aim_ints_sym_destroy(aim_ints_sym *sy)
{
    if (!sy) return;
    free(sy->sperm); free(sy->sh_nf); free(sy->ao_off); free(sy->ao_flat);
    free(sy->dmat); free(sy->dm_store); free(sy->mul); free(sy->R);
    free(sy);
}

/* ---------------------------------------------------------------------------------------------------------------
 * rotation of the Cartesian monomials of degree l, and of a shell's functions
 * ------------------------------------------------------------------------------------------------------------ */

static int qsym_ncart(int l) { return (l + 1) * (l + 2) / 2; }

/* the monomial of index c of degree l: the order of the integral engine, ix from l down, iy from l - ix down */
static void qsym_cart_exps(int l, int c, int e[3])
{
    int k = 0;
    e[0] = e[1] = e[2] = 0;
    for (int ix = l; ix >= 0; --ix) {
        for (int iy = l - ix; iy >= 0; --iy, ++k) {
            if (k == c) {
                e[0] = ix; e[1] = iy; e[2] = l - ix - iy;
                return;
            }
        }
    }
}

static int qsym_cart_index(int l, int ex, int ey)
{
    int rem = l - ex;
    return rem * (rem + 1) / 2 + (rem - ey);
}

/* T[c * nc + c2]: m_c(Rinv rho) = sum_c2 T[c][c2] m_c2(rho) for the monomials of degree l. Rinv is row-major. */
static int qsym_mono_rotation(int l, const double Rinv[9], double *T)
{
    const int nc = qsym_ncart(l);
    double *p = (double *)malloc((size_t)nc * sizeof(double));
    double *q = (double *)malloc((size_t)nc * sizeof(double));
    if (!p || !q) { free(p); free(q); return 0; }
    for (int c = 0; c < nc; ++c) {
        int e[3];
        qsym_cart_exps(l, c, e);
        p[0] = 1.0;
        int deg = 0;
        for (int axis = 0; axis < 3; ++axis) {
            const double *lin = Rinv + 3 * axis;
            for (int rep = 0; rep < e[axis]; ++rep) {
                const int n_in = qsym_ncart(deg), n_out = qsym_ncart(deg + 1);
                for (int i = 0; i < n_out; ++i) q[i] = 0.0;
                for (int i = 0; i < n_in; ++i) {
                    int d[3];
                    qsym_cart_exps(deg, i, d);
                    q[qsym_cart_index(deg + 1, d[0] + 1, d[1])] += lin[0] * p[i];
                    q[qsym_cart_index(deg + 1, d[0], d[1] + 1)] += lin[1] * p[i];
                    q[qsym_cart_index(deg + 1, d[0], d[1])] += lin[2] * p[i];
                }
                memcpy(p, q, (size_t)n_out * sizeof(double));
                ++deg;
            }
        }
        memcpy(T + (size_t)c * (size_t)nc, p, (size_t)nc * sizeof(double));
    }
    free(p); free(q);
    return 1;
}

/* Cholesky solve A X = B for a symmetric positive definite n x n matrix A (overwritten) and n x m B (overwritten with
 * X); 0 when A is not positive definite */
static int qsym_spd_solve(int n, int m, double *A, double *B)
{
    for (int j = 0; j < n; ++j) {
        double d = A[j * n + j];
        for (int k = 0; k < j; ++k) d -= A[j * n + k] * A[j * n + k];
        if (!(d > 0.0)) return 0;
        d = sqrt(d);
        A[j * n + j] = d;
        for (int i = j + 1; i < n; ++i) {
            double s = A[i * n + j];
            for (int k = 0; k < j; ++k) s -= A[i * n + k] * A[j * n + k];
            A[i * n + j] = s / d;
        }
    }
    for (int c = 0; c < m; ++c) {
        for (int i = 0; i < n; ++i) {
            double s = B[i * m + c];
            for (int k = 0; k < i; ++k) s -= A[i * n + k] * B[k * m + c];
            B[i * m + c] = s / A[i * n + i];
        }
        for (int i = n - 1; i >= 0; --i) {
            double s = B[i * m + c];
            for (int k = i + 1; k < n; ++k) s -= A[k * n + i] * B[k * m + c];
            B[i * m + c] = s / A[i * n + i];
        }
    }
    return 1;
}

/* The matrix Dmat (nf x nf) with P_f(Rinv rho) = sum_f' Dmat[f][f'] P_f'(rho) for the functions P_f = sum_c S[f][c] m_c
 * of a shell, from the rotation T of the monomials (S: nf x nc). Returns the largest residual of Dmat S = S T, relative
 * to the largest element of S T, or INFINITY when the span of the functions is not closed under the rotation. */
static double qsym_shell_rotation(int nf, int nc, const double *S, const double *T, double *Dmat)
{
    double *U = (double *)calloc((size_t)nf * (size_t)nc, sizeof(double));      /* S T */
    double *A = (double *)calloc((size_t)nf * (size_t)nf, sizeof(double));      /* S S^t */
    double *B = (double *)calloc((size_t)nf * (size_t)nf, sizeof(double));      /* U S^t, then Dmat^t */
    if (!U || !A || !B) { free(U); free(A); free(B); return INFINITY; }
    for (int f = 0; f < nf; ++f) {
        for (int c = 0; c < nc; ++c) {
            const double s = S[f * nc + c];
            if (s == 0.0) continue;
            for (int c2 = 0; c2 < nc; ++c2) U[f * nc + c2] += s * T[c * nc + c2];
        }
    }
    for (int f = 0; f < nf; ++f) {
        for (int g = 0; g < nf; ++g) {
            double a = 0.0, b = 0.0;
            for (int c = 0; c < nc; ++c) {
                a += S[f * nc + c] * S[g * nc + c];
                b += U[f * nc + c] * S[g * nc + c];
            }
            A[f * nf + g] = a;
            B[g * nf + f] = b; /* B^t: column f of the right-hand side is row f of U S^t */
        }
    }
    /* Dmat = (U S^t)(S S^t)^-1, so Dmat^t = (S S^t)^-1 (U S^t)^t = A^-1 B_t where B_t[g][f] = (U S^t)[f][g] */
    int ok = qsym_spd_solve(nf, nf, A, B);
    double resid = INFINITY;
    if (ok) {
        for (int f = 0; f < nf; ++f) {
            for (int f2 = 0; f2 < nf; ++f2) Dmat[f * nf + f2] = B[f2 * nf + f];
        }
        double worst = 0.0, scale = 0.0;
        for (int f = 0; f < nf; ++f) {
            for (int c = 0; c < nc; ++c) {
                double v = 0.0;
                for (int f2 = 0; f2 < nf; ++f2) v += Dmat[f * nf + f2] * S[f2 * nc + c];
                const double d = fabs(v - U[f * nc + c]);
                if (d > worst) worst = d;
                if (fabs(U[f * nc + c]) > scale) scale = fabs(U[f * nc + c]);
            }
        }
        resid = scale > 0.0 ? worst / scale : worst;
    }
    free(U); free(A); free(B);
    return resid;
}

/* ---------------------------------------------------------------------------------------------------------------
 * shells: contraction = radial part x angular table
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct qsym_family {
    int32_t  type;       /* index of this radial family's angular table */
    int32_t  nf;
    int32_t *local;      /* [nf] function offsets in the original integral shell */
    double  *r;          /* [nprim] radial weights */
} qsym_family;

typedef struct qsym_shell {
    int32_t  l, nf, nc, nprim, n_family;
    int32_t  ctr;        /* index of the centre */
    double   center[3];
    const double  *alpha; /* [nprim], owned by aim_ints */
    const int32_t *ao;    /* [nf], owned by aim_ints */
    qsym_family *family;
} qsym_shell;

typedef struct qsym_table {
    int32_t  l, nf, nc;
    double  *S;          /* [nf * nc], largest element 1 */
} qsym_table;

typedef struct qsym_analysis {
    int32_t      nsh, n_types, n_ctr, nao;
    qsym_shell  *sh;
    qsym_table  *tab;
    double      *ctr;       /* [3 n_ctr] */
    int32_t     *ctr_atom;  /* [n_ctr] atom index at the centre, or -1 */
} qsym_analysis;

static void qsym_analysis_free(qsym_analysis *an)
{
    if (!an) return;
    if (an->sh) {
        for (int32_t s = 0; s < an->nsh; ++s) {
            if (an->sh[s].family) {
                for (int32_t f = 0; f < an->sh[s].n_family; ++f) {
                    free(an->sh[s].family[f].local);
                    free(an->sh[s].family[f].r);
                }
            }
            free(an->sh[s].family);
        }
    }
    if (an->tab) {
        for (int32_t t = 0; t < an->n_types; ++t) free(an->tab[t].S);
    }
    free(an->sh); free(an->tab); free(an->ctr); free(an->ctr_atom);
    memset(an, 0, sizeof(*an));
}

static int qsym_rel_equal(double a, double b, double tol)
{
    return fabs(a - b) <= tol * fmax(fabs(a), fabs(b));
}

/* Keep one symmetry shell per integral-engine shell, but analyze each function's radial profile separately. Functions
 * with equal radial profiles form one angular family. Their rotation matrices are assembled as disjoint blocks in the
 * original shell function order, so a symmetry operation never mixes distinct radial contractions. */
static int qsym_analyse(const aim_ints *in, qsym_analysis *an,
                        int32_t *bad_shell_out, int32_t *bad_primitive_out, double *bad_residual_out)
{
    if (bad_shell_out) *bad_shell_out = -1;
    if (bad_primitive_out) *bad_primitive_out = -1;
    if (bad_residual_out) *bad_residual_out = NAN;
    memset(an, 0, sizeof(*an));
    an->nao = aim_ints_nao(in);
    const int32_t max_shells = aim_ints_nshells(in);
    if (max_shells < 1 || an->nao < 1) return 0;
    an->sh = (qsym_shell *)calloc((size_t)max_shells, sizeof(qsym_shell));
    an->tab = (qsym_table *)calloc((size_t)an->nao, sizeof(qsym_table));
    an->ctr = (double *)calloc((size_t)max_shells * 3u, sizeof(double));
    if (!an->sh || !an->tab || !an->ctr) return 0;
    for (int32_t s = 0; s < max_shells; ++s) {
        aim_ints_shell_data sd;
        if (aim_ints_shell_data_get(in, s, &sd) != AIM_OK) {
            if (bad_shell_out) *bad_shell_out = s;
            return 0;
        }
        if (sd.nfunc < 1 || sd.ncart < 1 || sd.nprim < 1 ||
            (size_t)sd.nfunc > SIZE_MAX / (size_t)sd.ncart / sizeof(double) ||
            (size_t)sd.nfunc > SIZE_MAX / (size_t)sd.nprim / sizeof(double) ||
            (size_t)sd.nfunc > SIZE_MAX / (size_t)sd.nfunc / (size_t)sd.ncart / sizeof(double)) {
            if (bad_shell_out) *bad_shell_out = s;
            return 0;
        }
        const size_t nf = (size_t)sd.nfunc, nc = (size_t)sd.ncart, np = (size_t)sd.nprim;
        if (nf > SIZE_MAX / nf / nc / sizeof(double) || nf > SIZE_MAX / nf / sizeof(int32_t)) {
            if (bad_shell_out) *bad_shell_out = s;
            return 0;
        }
        double *radial = (double *)calloc(nf * np, sizeof(double));
        double *angular = (double *)calloc(nf * nc, sizeof(double));
        double *profile = (double *)malloc(np * sizeof(double));
        double *cluster_profile = (double *)calloc(nf * np, sizeof(double));
        double *cluster_angular = (double *)calloc(nf * nf * nc, sizeof(double));
        int32_t *cluster_ao = (int32_t *)malloc(nf * nf * sizeof(int32_t));
        int32_t *cluster_count = (int32_t *)calloc(nf, sizeof(int32_t));
        if (!radial || !angular || !profile || !cluster_profile || !cluster_angular || !cluster_ao ||
            !cluster_count) {
            free(radial); free(angular); free(profile); free(cluster_profile); free(cluster_angular);
            free(cluster_ao); free(cluster_count);
            if (bad_shell_out) *bad_shell_out = s;
            return 0;
        }
        int32_t n_cluster = 0;
        int factored = 1;
        for (int32_t f = 0; f < sd.nfunc && factored; ++f) {
            int32_t pstar = 0;
            double wmax = 0.0;
            for (int32_t p = 0; p < sd.nprim; ++p)
                for (int32_t c = 0; c < sd.ncart; ++c) {
                    const double v = fabs(sd.W[((size_t)p * nf + (size_t)f) * nc + (size_t)c]);
                    if (v > wmax) { wmax = v; pstar = p; }
                }
            if (!(wmax > 0.0)) {
                if (bad_shell_out) *bad_shell_out = s;
                if (bad_primitive_out) *bad_primitive_out = pstar;
                factored = 0;
                break;
            }
            double sign = 1.0;
            for (int32_t c = 0; c < sd.ncart; ++c) {
                const double v = sd.W[((size_t)pstar * nf + (size_t)f) * nc + (size_t)c];
                if (v != 0.0) { sign = v > 0.0 ? 1.0 : -1.0; break; }
            }
            double ss = 0.0;
            for (int32_t c = 0; c < sd.ncart; ++c) {
                const double v = sign * sd.W[((size_t)pstar * nf + (size_t)f) * nc + (size_t)c] / wmax;
                angular[(size_t)f * nc + (size_t)c] = v;
                ss += v * v;
            }
            if (!(ss > 0.0)) { factored = 0; break; }
            for (int32_t p = 0; p < sd.nprim; ++p) {
                double dot = 0.0, residual = 0.0;
                for (int32_t c = 0; c < sd.ncart; ++c) {
                    const double v = sd.W[((size_t)p * nf + (size_t)f) * nc + (size_t)c];
                    dot += v * angular[(size_t)f * nc + (size_t)c];
                }
                const double rp = dot / ss;
                radial[(size_t)f * np + (size_t)p] = rp;
                for (int32_t c = 0; c < sd.ncart; ++c) {
                    const double v = sd.W[((size_t)p * nf + (size_t)f) * nc + (size_t)c];
                    residual = fmax(residual,
                        fabs(v - rp * angular[(size_t)f * nc + (size_t)c]) / wmax);
                }
                if (residual > 1e-12) {
                    if (bad_shell_out) *bad_shell_out = s;
                    if (bad_primitive_out) *bad_primitive_out = p;
                    if (bad_residual_out) *bad_residual_out = residual;
                    factored = 0;
                    break;
                }
            }
            if (!factored) break;
            int32_t pmax = 0;
            for (int32_t p = 1; p < sd.nprim; ++p)
                if (fabs(radial[(size_t)f * np + (size_t)p]) >
                    fabs(radial[(size_t)f * np + (size_t)pmax])) pmax = p;
            const double radial_scale = radial[(size_t)f * np + (size_t)pmax];
            if (!(fabs(radial_scale) > 0.0) || !isfinite(radial_scale)) { factored = 0; break; }
            for (int32_t p = 0; p < sd.nprim; ++p)
                profile[p] = radial[(size_t)f * np + (size_t)p] / radial_scale;
            int32_t cluster = -1;
            for (int32_t k = 0; k < n_cluster && cluster < 0; ++k) {
                int same = 1;
                for (int32_t p = 0; p < sd.nprim; ++p)
                    if (fabs(profile[p] - cluster_profile[(size_t)k * np + (size_t)p]) > 1e-11) same = 0;
                if (same) cluster = k;
            }
            if (cluster < 0) {
                cluster = n_cluster++;
                memcpy(cluster_profile + (size_t)cluster * np, profile, np * sizeof(double));
            }
            const int32_t row = cluster_count[cluster]++;
            cluster_ao[(size_t)cluster * nf + (size_t)row] = f;
            for (int32_t c = 0; c < sd.ncart; ++c)
                cluster_angular[((size_t)cluster * nf + (size_t)row) * nc + (size_t)c] =
                    radial_scale * angular[(size_t)f * nc + (size_t)c];
        }
        if (factored) {
            qsym_shell *sh = &an->sh[an->nsh];
            ++an->nsh;
            sh->l = sd.l;
            sh->nf = sd.nfunc;
            sh->nc = sd.ncart;
            sh->nprim = sd.nprim;
            sh->n_family = n_cluster;
            sh->ao = sd.ao;
            sh->alpha = sd.alpha;
            sh->family = (qsym_family *)calloc((size_t)n_cluster, sizeof(qsym_family));
            if (!sh->family) factored = 0;
            memcpy(sh->center, sd.center, sizeof(sh->center));
            for (int32_t k = 0; k < n_cluster && factored; ++k) {
                qsym_family *family = &sh->family[k];
                family->nf = cluster_count[k];
                family->local = (int32_t *)malloc((size_t)family->nf * sizeof(int32_t));
                family->r = (double *)malloc(np * sizeof(double));
                double *table = (double *)malloc((size_t)family->nf * nc * sizeof(double));
                if (!family->local || !family->r || !table) {
                    free(table);
                    factored = 0;
                    break;
                }
                memcpy(family->local, cluster_ao + (size_t)k * nf, (size_t)family->nf * sizeof(int32_t));
                memcpy(family->r, cluster_profile + (size_t)k * np, np * sizeof(double));
                memcpy(table, cluster_angular + (size_t)k * nf * nc,
                       (size_t)family->nf * nc * sizeof(double));
                int32_t type = -1;
                for (int32_t t = 0; t < an->n_types && type < 0; ++t) {
                    const qsym_table *tb = &an->tab[t];
                    if (tb->l != sh->l || tb->nf != family->nf || tb->nc != sh->nc) continue;
                    int same = 1;
                    const size_t blk = (size_t)family->nf * (size_t)sh->nc;
                    for (size_t i = 0; i < blk && same; ++i) same = fabs(tb->S[i] - table[i]) <= 1e-11;
                    if (same) type = t;
                }
                if (type < 0) {
                    type = an->n_types++;
                    an->tab[type].l = sh->l;
                    an->tab[type].nf = family->nf;
                    an->tab[type].nc = sh->nc;
                    an->tab[type].S = table;
                } else {
                    free(table);
                }
                family->type = type;
            }
            if (factored) {
                int32_t c = -1;
                for (int32_t j = 0; j < an->n_ctr && c < 0; ++j)
                    if (fabs(an->ctr[3 * j] - sd.center[0]) <= 1e-10 &&
                        fabs(an->ctr[3 * j + 1] - sd.center[1]) <= 1e-10 &&
                        fabs(an->ctr[3 * j + 2] - sd.center[2]) <= 1e-10) c = j;
                if (c < 0) {
                    c = an->n_ctr++;
                    memcpy(an->ctr + 3 * c, sd.center, 3u * sizeof(double));
                }
                sh->ctr = c;
            }
        }
        if (!factored && bad_shell_out && *bad_shell_out < 0) *bad_shell_out = s;
        free(radial); free(angular); free(profile); free(cluster_profile); free(cluster_angular);
        free(cluster_ao); free(cluster_count);
        if (!factored) return 0;
    }
    return 1;
}

/* the same function up to the centre: same angular table, exponents and radial weights */
static int qsym_same_shell(const qsym_shell *a, const qsym_shell *b)
{
    if (a->l != b->l || a->nf != b->nf || a->nc != b->nc || a->nprim != b->nprim ||
        a->n_family != b->n_family) return 0;
    for (int32_t p = 0; p < a->nprim; ++p) {
        if (!qsym_rel_equal(a->alpha[p], b->alpha[p], 1e-13)) return 0;
    }
    for (int32_t k = 0; k < a->n_family; ++k) {
        const qsym_family *af = &a->family[k], *bf = &b->family[k];
        if (af->type != bf->type || af->nf != bf->nf) return 0;
        for (int32_t i = 0; i < af->nf; ++i) if (af->local[i] != bf->local[i]) return 0;
        for (int32_t p = 0; p < a->nprim; ++p)
            if (fabs(af->r[p] - bf->r[p]) > 1e-10 * fmax(fabs(af->r[p]), fabs(bf->r[p]))) return 0;
    }
    return 1;
}

/* ---------------------------------------------------------------------------------------------------------------
 * blocks: T^t X T and T D T^t, shell pair by shell pair
 * ------------------------------------------------------------------------------------------------------------ */

/* Y += scale * T(g)^t X T(g):  block (s, t) of the result is Dmat_s Xblk(img s, img t) Dmat_t^t */
static void qsym_cov_apply(const aim_ints_sym *sy, int32_t op, const double *X, double *Y, double scale, double *w1,
                           double *w2)
{
    const int32_t nsh = sy->nsh;
    const size_t n = (size_t)sy->nao;
    const int32_t *sp = sy->sperm + (size_t)op * (size_t)nsh;
    for (int32_t s = 0; s < nsh; ++s) {
        const int32_t nfs = sy->sh_nf[s], is = sp[s];
        const double *Ds = sy->dmat[(size_t)op * (size_t)nsh + (size_t)s];
        const int32_t *aos = sy->ao_flat + sy->ao_off[s], *aoi = sy->ao_flat + sy->ao_off[is];
        for (int32_t t = 0; t < nsh; ++t) {
            const int32_t nft = sy->sh_nf[t], it = sp[t];
            const double *Dt = sy->dmat[(size_t)op * (size_t)nsh + (size_t)t];
            const int32_t *aot = sy->ao_flat + sy->ao_off[t], *aoj = sy->ao_flat + sy->ao_off[it];
            /* w1[f][h'] = sum_f' Dmat_s[f][f'] X[img s f'][img t h'] */
            for (int32_t f = 0; f < nfs; ++f) {
                for (int32_t h2 = 0; h2 < nft; ++h2) {
                    double v = 0.0;
                    for (int32_t f2 = 0; f2 < nfs; ++f2) v += Ds[f * nfs + f2] * X[(size_t)aoi[f2] * n + (size_t)aoj[h2]];
                    w1[f * nft + h2] = v;
                }
            }
            /* w2[f][h] = sum_h' w1[f][h'] Dmat_t[h][h'] */
            for (int32_t f = 0; f < nfs; ++f) {
                for (int32_t h = 0; h < nft; ++h) {
                    double v = 0.0;
                    for (int32_t h2 = 0; h2 < nft; ++h2) v += w1[f * nft + h2] * Dt[h * nft + h2];
                    w2[f * nft + h] = v;
                }
            }
            for (int32_t f = 0; f < nfs; ++f) {
                for (int32_t h = 0; h < nft; ++h) Y[(size_t)aos[f] * n + (size_t)aot[h]] += scale * w2[f * nft + h];
            }
        }
    }
}

/* Y += scale * T(g) X T(g)^t: block (img s, img t) of the result is Dmat_s^t X(s, t) Dmat_t */
static void qsym_contra_apply(const aim_ints_sym *sy, int32_t op, const double *X, double *Y, double scale, double *w1,
                              double *w2)
{
    const int32_t nsh = sy->nsh;
    const size_t n = (size_t)sy->nao;
    const int32_t *sp = sy->sperm + (size_t)op * (size_t)nsh;
    for (int32_t s = 0; s < nsh; ++s) {
        const int32_t nfs = sy->sh_nf[s], is = sp[s];
        const double *Ds = sy->dmat[(size_t)op * (size_t)nsh + (size_t)s];
        const int32_t *aos = sy->ao_flat + sy->ao_off[s], *aoi = sy->ao_flat + sy->ao_off[is];
        for (int32_t t = 0; t < nsh; ++t) {
            const int32_t nft = sy->sh_nf[t], it = sp[t];
            const double *Dt = sy->dmat[(size_t)op * (size_t)nsh + (size_t)t];
            const int32_t *aot = sy->ao_flat + sy->ao_off[t], *aoj = sy->ao_flat + sy->ao_off[it];
            for (int32_t f2 = 0; f2 < nfs; ++f2) {
                for (int32_t h = 0; h < nft; ++h) {
                    double v = 0.0;
                    for (int32_t f = 0; f < nfs; ++f) v += Ds[f * nfs + f2] * X[(size_t)aos[f] * n + (size_t)aot[h]];
                    w1[f2 * nft + h] = v;
                }
            }
            for (int32_t f2 = 0; f2 < nfs; ++f2) {
                for (int32_t h2 = 0; h2 < nft; ++h2) {
                    double v = 0.0;
                    for (int32_t h = 0; h < nft; ++h) v += w1[f2 * nft + h] * Dt[h * nft + h2];
                    w2[f2 * nft + h2] = v;
                    Y[(size_t)aoi[f2] * n + (size_t)aoj[h2]] += scale * v;
                }
            }
        }
    }
}

/* the largest |T(g) D T(g)^t - D| over the elements of one density: block (img s, img t) of T D T^t is
 * Dmat_s^t D(s, t) Dmat_t */
static double qsym_contra_defect(const aim_ints_sym *sy, int32_t op, const double *D, double *w1, double *w2)
{
    const int32_t nsh = sy->nsh;
    const size_t n = (size_t)sy->nao;
    const int32_t *sp = sy->sperm + (size_t)op * (size_t)nsh;
    double worst = 0.0;
    for (int32_t s = 0; s < nsh; ++s) {
        const int32_t nfs = sy->sh_nf[s], is = sp[s];
        const double *Ds = sy->dmat[(size_t)op * (size_t)nsh + (size_t)s];
        const int32_t *aos = sy->ao_flat + sy->ao_off[s], *aoi = sy->ao_flat + sy->ao_off[is];
        for (int32_t t = 0; t < nsh; ++t) {
            const int32_t nft = sy->sh_nf[t], it = sp[t];
            const double *Dt = sy->dmat[(size_t)op * (size_t)nsh + (size_t)t];
            const int32_t *aot = sy->ao_flat + sy->ao_off[t], *aoj = sy->ao_flat + sy->ao_off[it];
            /* w1[f'][h] = sum_f Dmat_s[f][f'] D[s f][t h] */
            for (int32_t f2 = 0; f2 < nfs; ++f2) {
                for (int32_t h = 0; h < nft; ++h) {
                    double v = 0.0;
                    for (int32_t f = 0; f < nfs; ++f) v += Ds[f * nfs + f2] * D[(size_t)aos[f] * n + (size_t)aot[h]];
                    w1[f2 * nft + h] = v;
                }
            }
            for (int32_t f2 = 0; f2 < nfs; ++f2) {
                for (int32_t h2 = 0; h2 < nft; ++h2) {
                    double v = 0.0;
                    for (int32_t h = 0; h < nft; ++h) v += w1[f2 * nft + h] * Dt[h * nft + h2];
                    w2[f2 * nft + h2] = v;
                    const double d = fabs(v - D[(size_t)aoi[f2] * n + (size_t)aoj[h2]]);
                    if (d > worst) worst = d;
                }
            }
        }
    }
    return worst;
}

AIM_INTERNAL int32_t aim_ints_sym_project(const aim_ints_sym *sy, const uint8_t *active, int32_t n_mat, double *X)
{
    if (!sy || !X || n_mat < 1) return AIM_ERR_ARG;
    const size_t n = (size_t)sy->nao, nn = n * n, mf = (size_t)sy->max_nf;
    int32_t n_act = 0;
    for (int32_t k = 0; k < sy->n_ops; ++k) n_act += (k == 0 || !active || active[k]) ? 1 : 0;
    if (n_act <= 1) return AIM_OK;
    double *Y = (double *)malloc(nn * sizeof(double));
    double *w1 = (double *)malloc(mf * mf * sizeof(double));
    double *w2 = (double *)malloc(mf * mf * sizeof(double));
    if (!Y || !w1 || !w2) { free(Y); free(w1); free(w2); return AIM_ERR_NOMEM; }
    for (int32_t m = 0; m < n_mat; ++m) {
        double *Xm = X + (size_t)m * nn;
        memset(Y, 0, nn * sizeof(double));
        for (int32_t k = 0; k < sy->n_ops; ++k) {
            if (k != 0 && active && !active[k]) continue;
            qsym_cov_apply(sy, k, Xm, Y, 1.0 / (double)n_act, w1, w2);
        }
        memcpy(Xm, Y, nn * sizeof(double));
    }
    free(Y); free(w1); free(w2);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_ints_sym_project_density(const aim_ints_sym *sy, const uint8_t *active, int32_t n_mat, double *X)
{
    if (!sy || !X || n_mat < 1) return AIM_ERR_ARG;
    const size_t n = (size_t)sy->nao, nn = n * n, mf = (size_t)sy->max_nf;
    int32_t n_act = 0;
    for (int32_t k = 0; k < sy->n_ops; ++k) n_act += (k == 0 || !active || active[k]) ? 1 : 0;
    if (n_act <= 1) return AIM_OK;
    double *Y = (double *)malloc(nn * sizeof(double));
    double *w1 = (double *)malloc(mf * mf * sizeof(double));
    double *w2 = (double *)malloc(mf * mf * sizeof(double));
    if (!Y || !w1 || !w2) { free(Y); free(w1); free(w2); return AIM_ERR_NOMEM; }
    for (int32_t m = 0; m < n_mat; ++m) {
        double *Xm = X + (size_t)m * nn;
        memset(Y, 0, nn * sizeof(double));
        for (int32_t k = 0; k < sy->n_ops; ++k) {
            if (k != 0 && active && !active[k]) continue;
            qsym_contra_apply(sy, k, Xm, Y, 1.0 / (double)n_act, w1, w2);
        }
        memcpy(Xm, Y, nn * sizeof(double));
    }
    free(Y); free(w1); free(w2);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_ints_sym_select(
    const aim_ints_sym *sy, int32_t n_dm, const double *D, double tol, uint8_t *active, double *defect_out)
{
    if (!sy || !D || !active || n_dm < 1) return AIM_ERR_ARG;
    const size_t n = (size_t)sy->nao, nn = n * n, mf = (size_t)sy->max_nf;
    const int32_t nops = sy->n_ops;
    double *defect = (double *)calloc((size_t)nops, sizeof(double));
    double *dscale = (double *)calloc((size_t)n_dm, sizeof(double));
    double *w1 = (double *)malloc(mf * mf * sizeof(double));
    double *w2 = (double *)malloc(mf * mf * sizeof(double));
    if (!defect || !dscale || !w1 || !w2) { free(defect); free(dscale); free(w1); free(w2); return AIM_ERR_NOMEM; }
    double total_scale = 0.0;
    for (int32_t d = 0; d < n_dm; ++d) {
        double ds = 0.0;
        const double *Dd = D + (size_t)d * nn;
        for (size_t i = 0; i < nn; ++i) {
            if (!isfinite(Dd[i])) { free(defect); free(dscale); free(w1); free(w2); return AIM_ERR_ARG; }
            const double av = fabs(Dd[i]);
            if (av > ds) ds = av;
        }
        dscale[d] = ds;
        if (ds > total_scale) total_scale = ds;
    }
    const double noise_floor = 1e-14 * total_scale;
    for (int32_t k = 1; k < nops; ++k) {
        double worst = 0.0;
        if (total_scale > 0.0) {
            for (int32_t d = 0; d < n_dm; ++d) {
                const double v = qsym_contra_defect(sy, k, D + (size_t)d * nn, w1, w2);
                const double rel = (dscale[d] <= noise_floor)
                    ? ((v <= noise_floor) ? 0.0 : (v / noise_floor))
                    : (v / dscale[d]);
                if (rel > worst) worst = rel;
            }
        }
        defect[k] = worst;
        active[k] = (uint8_t)(defect[k] <= tol);
    }
    active[0] = 1;
    /* shrink to a group: the product of two operations in use is in use, or the one with the larger defect goes */
    for (int pass = 0; pass < 4 * nops + 4; ++pass) {
        int changed = 0;
        for (int32_t i = 1; i < nops && !changed; ++i) {
            if (!active[i]) continue;
            for (int32_t j = 1; j < nops && !changed; ++j) {
                if (!active[j]) continue;
                const int32_t m = sy->mul[(size_t)i * (size_t)nops + (size_t)j];
                if (m >= 0 && active[m]) continue;
                active[(defect[i] > defect[j]) ? i : j] = 0;
                changed = 1;
            }
        }
        if (!changed) break;
    }
    int32_t n_act = 0;
    double worst = 0.0;
    for (int32_t k = 0; k < nops; ++k) {
        if (!active[k]) continue;
        ++n_act;
        if (defect[k] > worst) worst = defect[k];
    }
    if (defect_out) *defect_out = worst;
    free(defect); free(dscale); free(w1); free(w2);
    return n_act;
}

/* The operations that move no shell (the identity of the permutation of the shells) leave every quartet where it is: they
 * only act inside the blocks, which the evaluation of a block cannot use. The orbits of the quartets are those of the
 * distinct permutations, and the weight of an orbit is its size under them. */
static int qsym_dup_perm(const aim_ints_sym *sy, const uint8_t *active, int32_t k)
{
    for (int32_t j = 0; j < k; ++j) {
        if (j != 0 && active && !active[j]) continue;
        if (memcmp(sy->sperm + (size_t)j * (size_t)sy->nsh, sy->sperm + (size_t)k * (size_t)sy->nsh,
                   (size_t)sy->nsh * sizeof(int32_t)) == 0) return 1;
    }
    return 0;
}

AIM_INTERNAL int32_t aim_ints_sym_n_perm(const aim_ints_sym *sy, const uint8_t *active)
{
    if (!sy) return 0;
    int32_t n = 1;
    for (int32_t k = 1; k < sy->n_ops; ++k) {
        if (active && !active[k]) continue;
        if (!qsym_dup_perm(sy, active, k)) ++n;
    }
    return n;
}

AIM_INTERNAL int32_t aim_ints_sym_view_make(const aim_ints_sym *sy, const uint8_t *active, aim_ints_sym_view *view)
{
    if (!sy || !view) return AIM_ERR_ARG;
    memset(view, 0, sizeof(*view));
    view->nsh = sy->nsh;
    const int32_t n_act = aim_ints_sym_n_perm(sy, active);
    view->n_act = n_act;
    if (n_act == sy->n_ops) {
        view->sperm = sy->sperm;
        view->owned = NULL;
        return AIM_OK;
    }
    int32_t *buf = (int32_t *)malloc((size_t)n_act * (size_t)sy->nsh * sizeof(int32_t));
    if (!buf) return AIM_ERR_NOMEM;
    int32_t w = 0;
    for (int32_t k = 0; k < sy->n_ops; ++k) {
        if (k != 0 && ((active && !active[k]) || qsym_dup_perm(sy, active, k))) continue;
        memcpy(buf + (size_t)w * (size_t)sy->nsh, sy->sperm + (size_t)k * (size_t)sy->nsh,
               (size_t)sy->nsh * sizeof(int32_t));
        ++w;
    }
    view->sperm = buf;
    view->owned = buf;
    return AIM_OK;
}

AIM_INTERNAL void aim_ints_sym_view_free(aim_ints_sym_view *view)
{
    if (!view) return;
    free(view->owned);
    memset(view, 0, sizeof(*view));
}

/* ---------------------------------------------------------------------------------------------------------------
 * building and verifying the group
 * ------------------------------------------------------------------------------------------------------------ */

static void qsym_mat_mul(const double *A, const double *B, double *C)
{
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) C[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j];
    }
}

/* the Wigner matrix of every angular table of the handle under the rotation R (row-major, acts as x -> R x), written
 * to Dm[n_types] when Dm is not NULL; 0 when the functions of some table are not closed under it */
static int qsym_table_rotations(const qsym_analysis *an, const double *R, double **Dm)
{
    const double Rinv[9] = {R[0], R[3], R[6], R[1], R[4], R[7], R[2], R[5], R[8]};
    for (int32_t t = 0; t < an->n_types; ++t) {
        const qsym_table *tb = &an->tab[t];
        double *T = (double *)malloc((size_t)tb->nc * (size_t)tb->nc * sizeof(double));
        double *scratch = Dm ? NULL : (double *)malloc((size_t)tb->nf * (size_t)tb->nf * sizeof(double));
        if (!T || (!Dm && !scratch)) { free(T); free(scratch); return 0; }
        int ok = qsym_mono_rotation(tb->l, Rinv, T) &&
                 qsym_shell_rotation(tb->nf, tb->nc, tb->S, T, Dm ? Dm[t] : scratch) < 1e-9;
        free(T);
        free(scratch);
        if (!ok) return 0;
    }
    return 1;
}

/* the object for the operations flagged in keep[grp->n_ops] (the identity always), with the shell images in
 * image[op * nsh + shell] and the Wigner matrices of every table; NULL on failure */
static aim_ints_sym *qsym_build(const qsym_analysis *an, const aim_sym_group *grp, const uint8_t *keep,
                                const int32_t *image)
{
    aim_ints_sym *sy = (aim_ints_sym *)calloc(1u, sizeof(*sy));
    if (!sy) return NULL;
    int32_t n_ops = 0;
    for (int32_t k = 0; k < grp->n_ops; ++k) n_ops += (k == 0 || keep[k]) ? 1 : 0;
    sy->n_ops = n_ops;
    sy->nsh = an->nsh;
    sy->nao = an->nao;
    sy->sperm = (int32_t *)malloc((size_t)n_ops * (size_t)an->nsh * sizeof(int32_t));
    sy->sh_nf = (int32_t *)malloc((size_t)an->nsh * sizeof(int32_t));
    sy->ao_off = (int32_t *)calloc((size_t)an->nsh + 1u, sizeof(int32_t));
    sy->ao_flat = (int32_t *)malloc((size_t)an->nao * sizeof(int32_t));
    sy->dmat = (double **)calloc((size_t)n_ops * (size_t)an->nsh, sizeof(double *));
    sy->mul = (int32_t *)malloc((size_t)n_ops * (size_t)n_ops * sizeof(int32_t));
    sy->R = (double *)malloc(9u * (size_t)n_ops * sizeof(double));
    if (!sy->sperm || !sy->sh_nf || !sy->ao_off || !sy->ao_flat || !sy->dmat || !sy->mul || !sy->R) {
        aim_ints_sym_destroy(sy);
        return NULL;
    }
    size_t shell_block = 0;
    for (int32_t s = 0; s < an->nsh; ++s) {
        sy->sh_nf[s] = an->sh[s].nf;
        if ((size_t)an->sh[s].nf > SIZE_MAX / (size_t)an->sh[s].nf ||
            shell_block > SIZE_MAX - (size_t)an->sh[s].nf * (size_t)an->sh[s].nf) {
            aim_ints_sym_destroy(sy);
            return NULL;
        }
        shell_block += (size_t)an->sh[s].nf * (size_t)an->sh[s].nf;
        sy->ao_off[s + 1] = sy->ao_off[s] + an->sh[s].nf;
        if (an->sh[s].nf > sy->max_nf) sy->max_nf = an->sh[s].nf;
        if (sy->ao_off[s + 1] > an->nao) { aim_ints_sym_destroy(sy); return NULL; }
        for (int32_t f = 0; f < an->sh[s].nf; ++f) sy->ao_flat[sy->ao_off[s] + f] = an->sh[s].ao[f];
    }
    if (sy->ao_off[an->nsh] != an->nao) { aim_ints_sym_destroy(sy); return NULL; }
    if (shell_block == 0 || (size_t)n_ops > SIZE_MAX / shell_block / sizeof(double)) {
        aim_ints_sym_destroy(sy);
        return NULL;
    }
    sy->dm_store = (double *)calloc((size_t)n_ops * shell_block, sizeof(double));
    size_t type_block = 0;
    for (int32_t t = 0; t < an->n_types; ++t) {
        const size_t nf = (size_t)an->tab[t].nf;
        if (nf > SIZE_MAX / nf || type_block > SIZE_MAX - nf * nf) {
            aim_ints_sym_destroy(sy);
            return NULL;
        }
        type_block += nf * nf;
    }
    if (type_block == 0 || type_block > SIZE_MAX / sizeof(double)) {
        aim_ints_sym_destroy(sy);
        return NULL;
    }
    double **type_dm = (double **)calloc((size_t)an->n_types, sizeof(double *));
    double *type_store = (double *)calloc(type_block, sizeof(double));
    if (!sy->dm_store || !type_dm || !type_store) {
        free(type_dm); free(type_store);
        aim_ints_sym_destroy(sy);
        return NULL;
    }
    size_t type_off = 0;
    for (int32_t t = 0; t < an->n_types; ++t) {
        type_dm[t] = type_store + type_off;
        type_off += (size_t)an->tab[t].nf * (size_t)an->tab[t].nf;
    }
    int32_t w = 0;
    for (int32_t k = 0; k < grp->n_ops; ++k) {
        if (k != 0 && !keep[k]) continue;
        memcpy(sy->sperm + (size_t)w * (size_t)an->nsh, image + (size_t)k * (size_t)an->nsh,
               (size_t)an->nsh * sizeof(int32_t));
        memcpy(sy->R + 9 * (size_t)w, grp->ops[k].R, 9u * sizeof(double));
        if (!qsym_table_rotations(an, grp->ops[k].R, type_dm)) {
            free(type_dm); free(type_store);
            aim_ints_sym_destroy(sy);
            return NULL;
        }
        size_t off = (size_t)w * shell_block;
        for (int32_t s = 0; s < an->nsh; ++s) {
            const qsym_shell *sh = &an->sh[s];
            const size_t nf = (size_t)sh->nf;
            double *D = sy->dm_store + off;
            sy->dmat[(size_t)w * (size_t)an->nsh + (size_t)s] = D;
            for (int32_t f = 0; f < sh->n_family; ++f) {
                const qsym_family *family = &sh->family[f];
                const qsym_table *tb = &an->tab[family->type];
                const double *Df = type_dm[family->type];
                for (int32_t i = 0; i < family->nf; ++i)
                    for (int32_t j = 0; j < family->nf; ++j)
                        D[(size_t)family->local[i] * nf + (size_t)family->local[j]] =
                            Df[(size_t)i * (size_t)tb->nf + (size_t)j];
            }
            off += nf * nf;
        }
        ++w;
    }
    free(type_dm); free(type_store);
    for (int32_t i = 0; i < n_ops; ++i) {
        for (int32_t j = 0; j < n_ops; ++j) {
            double P[9];
            qsym_mat_mul(sy->R + 9 * (size_t)i, sy->R + 9 * (size_t)j, P);
            int32_t m = -1;
            for (int32_t k = 0; k < n_ops && m < 0; ++k) {
                double d = 0.0;
                for (int q = 0; q < 9; ++q) d = fmax(d, fabs(sy->R[9 * (size_t)k + (size_t)q] - P[q]));
                if (d < 1e-6) m = k;
            }
            sy->mul[(size_t)i * (size_t)n_ops + (size_t)j] = m;
        }
    }
    return sy;
}

/* relative invariance residual of one matrix under operation `op` of sy: max |T^t X T - X| / max |X| */
static double qsym_invariance_residual(const aim_ints_sym *sy, int32_t op, const double *X)
{
    const size_t nn = (size_t)sy->nao * (size_t)sy->nao, mf = (size_t)sy->max_nf;
    double *Y = (double *)calloc(nn, sizeof(double));
    double *w1 = (double *)malloc(mf * mf * sizeof(double));
    double *w2 = (double *)malloc(mf * mf * sizeof(double));
    if (!Y || !w1 || !w2) { free(Y); free(w1); free(w2); return INFINITY; }
    qsym_cov_apply(sy, op, X, Y, 1.0, w1, w2);
    /* every element is held to its own scale, the geometric mean of the two diagonal elements it joins: the tight core
     * functions put elements of 1e4 into H, and an error of 1e-8 bohr in the position of a hydrogen is 1e-8 of the
     * elements of its valence functions and 1e-12 of the largest element of the matrix */
    const size_t n = (size_t)sy->nao;
    double xmax = 0.0, worst = 0.0;
    for (size_t i = 0; i < nn; ++i) {
        if (fabs(X[i]) > xmax) xmax = fabs(X[i]);
    }
    const double floor_scale = 1e-8 * xmax;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            double sc = sqrt(fabs(X[i * n + i]) * fabs(X[j * n + j]));
            if (sc < floor_scale) sc = floor_scale;
            if (!(sc > 0.0)) sc = 1.0;
            const double d = fabs(Y[i * n + j] - X[i * n + j]) / sc;
            if (d > worst) worst = d;
        }
    }
    free(Y); free(w1); free(w2);
    return worst;
}

AIM_INTERNAL int32_t aim_ints_sym_create(
    const aim_ints *in, const aim_sym_group *grp, const double *atom_xyz, const double *S, const double *H,
    double tol_ints, aim_ints_sym **out, aim_scf_sym_report *rep)
{
    (void)aim_ints_sym_project_density; /* used by tests/test_scf_sym.c; referenced so that the single-file copy, where it is static, does not warn */
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (!in || !grp || !S || !H || grp->n_ops < 1 || !grp->ops) return AIM_ERR_ARG;
    if (rep) {
        rep->n_found = grp->n_ops;
        rep->n_basis = 1;
        rep->n_verified = 1;
        snprintf(rep->label, sizeof(rep->label), "%s", "C1");
    }
    if (grp->n_ops == 1) return AIM_OK;
    const int32_t nops = grp->n_ops;

    qsym_analysis an;
    int32_t bad_shell = -1, bad_primitive = -1;
    double bad_residual = NAN;
    if (!qsym_analyse(in, &an, &bad_shell, &bad_primitive, &bad_residual)) {
        qsym_analysis_free(&an);
        if (rep) {
            aim_ints_shell_data bad_data;
            if (bad_shell >= 0 && bad_primitive >= 0 && isfinite(bad_residual) &&
                aim_ints_shell_data_get(in, bad_shell, &bad_data) == AIM_OK)
                snprintf(rep->note, sizeof(rep->note),
                         "shell %d l=%d nfunc=%d ncart=%d nprim=%d primitive %d factorization residual %.3e exceeds %.1e",
                         (int)bad_shell, (int)bad_data.l, (int)bad_data.nfunc, (int)bad_data.ncart,
                         (int)bad_data.nprim, (int)bad_primitive, bad_residual, 1e-12);
            else
                snprintf(rep->note, sizeof(rep->note),
                         "shell-integral symmetry representation construction failed at shell %d", (int)bad_shell);
        }
        return AIM_OK;
    }
    const int32_t n_ctr = an.n_ctr > 0 ? an.n_ctr : 1;
    an.ctr_atom = (int32_t *)malloc((size_t)n_ctr * sizeof(int32_t));
    int32_t *atom_ctr = (int32_t *)malloc((size_t)(grp->n_atoms > 0 ? grp->n_atoms : 1) * sizeof(int32_t));
    int32_t *image = (int32_t *)malloc((size_t)nops * (size_t)an.nsh * sizeof(int32_t));
    uint8_t *keep = (uint8_t *)calloc((size_t)nops, 1u);
    double *resid = (double *)calloc((size_t)nops, sizeof(double));
    int32_t *ctr_img = (int32_t *)malloc((size_t)n_ctr * sizeof(int32_t));
    uint8_t *taken = (uint8_t *)malloc((size_t)(an.nsh > 0 ? an.nsh : 1));
    if (!an.ctr_atom || !atom_ctr || !image || !keep || !resid || !ctr_img || !taken) {
        free(atom_ctr); free(image); free(keep); free(resid); free(ctr_img); free(taken);
        qsym_analysis_free(&an);
        return AIM_ERR_NOMEM;
    }
    const double tolc = fmax(1e-6, 2.5 * grp->geom_tol);
    /* the centres that are atoms: the atom permutation of an operation then says where its centre goes */
    for (int32_t a = 0; a < grp->n_atoms; ++a) atom_ctr[a] = -1;
    for (int32_t c = 0; c < an.n_ctr; ++c) {
        an.ctr_atom[c] = -1;
        for (int32_t a = 0; a < grp->n_atoms && atom_xyz; ++a) {
            if (fabs(atom_xyz[3 * a] - an.ctr[3 * c]) <= 1e-10 && fabs(atom_xyz[3 * a + 1] - an.ctr[3 * c + 1]) <= 1e-10 &&
                fabs(atom_xyz[3 * a + 2] - an.ctr[3 * c + 2]) <= 1e-10) {
                an.ctr_atom[c] = a;
                if (atom_ctr[a] < 0) atom_ctr[a] = c;
                break;
            }
        }
    }
    int32_t n_basis_ok = 1;
    keep[0] = 1;
    for (int32_t s = 0; s < an.nsh; ++s) image[s] = s;
    for (int32_t k = 1; k < nops; ++k) {
        const aim_sym_op *op = &grp->ops[k];
        int ok = qsym_table_rotations(&an, op->R, NULL);
        for (int32_t c = 0; c < an.n_ctr && ok; ++c) {
            const double *x = an.ctr + 3 * c;
            const double d[3] = {x[0] - grp->com[0], x[1] - grp->com[1], x[2] - grp->com[2]};
            const double y[3] = {grp->com[0] + op->R[0] * d[0] + op->R[1] * d[1] + op->R[2] * d[2] + op->t[0],
                                 grp->com[1] + op->R[3] * d[0] + op->R[4] * d[1] + op->R[5] * d[2] + op->t[1],
                                 grp->com[2] + op->R[6] * d[0] + op->R[7] * d[1] + op->R[8] * d[2] + op->t[2]};
            int32_t best = -1;
            double bd = INFINITY;
            for (int32_t c2 = 0; c2 < an.n_ctr; ++c2) {
                const double dx = y[0] - an.ctr[3 * c2], dy = y[1] - an.ctr[3 * c2 + 1], dz = y[2] - an.ctr[3 * c2 + 2];
                const double dd = sqrt(dx * dx + dy * dy + dz * dz);
                if (dd < bd) { bd = dd; best = c2; }
            }
            if (best < 0 || bd > tolc) ok = 0;
            else if (an.ctr_atom[c] >= 0 && op->atom_perm && an.ctr_atom[c] < grp->n_atoms) {
                /* the permutation of the atoms of the group must send this atom's centre to the same centre */
                const int32_t a2 = op->atom_perm[an.ctr_atom[c]];
                if (a2 < 0 || a2 >= grp->n_atoms || atom_ctr[a2] != best) ok = 0;
            }
            ctr_img[c] = best;
        }
        /* a bijection of the centres; the shells of a centre go to the shells of the image centre with the same
         * radial part and angular table */
        memset(taken, 0, (size_t)an.nsh);
        for (int32_t s = 0; s < an.nsh && ok; ++s) {
            int32_t found = -1;
            for (int32_t t = 0; t < an.nsh && found < 0; ++t) {
                if (taken[t] || an.sh[t].ctr != ctr_img[an.sh[s].ctr]) continue;
                if (qsym_same_shell(&an.sh[s], &an.sh[t])) found = t;
            }
            if (found < 0) ok = 0;
            else { taken[found] = 1; image[(size_t)k * (size_t)an.nsh + (size_t)s] = found; }
        }
        keep[k] = (uint8_t)ok;
        if (ok) ++n_basis_ok;
    }
    if (rep) rep->n_basis = n_basis_ok;

    /* the Wigner matrices, and the test on the integrals that the SCF is built on: S and the core Hamiltonian must be
     * invariant under T(g) */
    int32_t rc = AIM_OK;
    double worst_kept = 0.0, best_rejected = 0.0;
    aim_ints_sym *full = qsym_build(&an, grp, keep, image);
    if (!full) {
        if (rep) snprintf(rep->note, sizeof(rep->note), "the object of the group could not be built");
        free(atom_ctr); free(image); free(keep); free(resid); free(ctr_img); free(taken);
        qsym_analysis_free(&an);
        return AIM_OK;
    }
    {
        int32_t w = 0;
        for (int32_t k = 0; k < nops; ++k) {
            if (k != 0 && !keep[k]) continue;
            if (k != 0) {
                const double rs = qsym_invariance_residual(full, w, S);
                const double rh = qsym_invariance_residual(full, w, H);
                resid[k] = fmax(rs, rh);
                if (!(resid[k] <= tol_ints)) {
                    if (best_rejected == 0.0 || resid[k] < best_rejected) best_rejected = resid[k];
                    keep[k] = 0;
                } else if (resid[k] > worst_kept) {
                    worst_kept = resid[k];
                }
            }
            ++w;
        }
    }
    aim_ints_sym_destroy(full);
    /* a group: the product of two operations that stay is one that stays */
    (void)aim_sym_keep_closure(grp, keep, resid);
    int32_t n_keep = 0;
    for (int32_t k = 0; k < nops; ++k) n_keep += (k == 0 || keep[k]) ? 1 : 0;
    if (rep) {
        rep->n_verified = n_keep;
        rep->integral_residual = worst_kept;
        rep->rejected_residual = best_rejected;
        aim_sym_group sub;
        if (aim_sym_group_subset(grp, keep, &sub) == AIM_OK) {
            snprintf(rep->label, sizeof(rep->label), "%s", sub.schoenflies);
            aim_sym_group_free(&sub);
        }
        if (n_keep < n_basis_ok) {
            snprintf(rep->note, sizeof(rep->note),
                     "%d of %d operations that map the basis onto itself leave S and H invariant to %.0e "
                     "(the nearest miss is %.1e)", (int)n_keep, (int)n_basis_ok, tol_ints, best_rejected);
        }
    }
    if (n_keep > 1) {
        *out = qsym_build(&an, grp, keep, image);
        if (!*out) rc = AIM_ERR_NOMEM;
    }
    free(atom_ctr); free(image); free(keep); free(resid); free(ctr_img); free(taken);
    qsym_analysis_free(&an);
    return rc;
}

/* ---------------------------------------------------------------------------------------------------------------
 * the operations as seen by a caller: products, matrices, the image of orbitals, and the character-twisted projection
 * ------------------------------------------------------------------------------------------------------------ */

AIM_INTERNAL int32_t aim_ints_sym_mul(const aim_ints_sym *sy, int32_t i, int32_t j)
{
    if (!sy || i < 0 || j < 0 || i >= sy->n_ops || j >= sy->n_ops) return -1;
    return sy->mul[(size_t)i * (size_t)sy->n_ops + (size_t)j];
}

AIM_INTERNAL int32_t aim_ints_sym_op_matrix(const aim_ints_sym *sy, int32_t k, double R[9])
{
    if (!sy || !R || k < 0 || k >= sy->n_ops) return AIM_ERR_ARG;
    memcpy(R, sy->R + 9 * (size_t)k, 9u * sizeof(double));
    return AIM_OK;
}

/* The image of n_vec orbitals under operation op: g phi = sum_nu c_nu g chi_nu, and g chi_(s,f) = sum_f' Dmat_s[f][f'] chi_(img s,f'),
 * so the coefficient of the image function (img s, f') is sum_f Dmat_s[f][f'] c_(s,f). C_in and C_out are [n_vec * nao], one
 * orbital per row (they may not overlap). */
AIM_INTERNAL int32_t aim_ints_sym_ao_image(const aim_ints_sym *sy, int32_t op, int32_t n_vec, const double *C_in, double *C_out)
{
    if (!sy || !C_in || !C_out || op < 0 || op >= sy->n_ops || n_vec < 0 || C_in == C_out) return AIM_ERR_ARG;
    const size_t n = (size_t)sy->nao;
    const int32_t nsh = sy->nsh;
    const int32_t *sp = sy->sperm + (size_t)op * (size_t)nsh;
    for (int32_t s = 0; s < nsh; ++s) {
        const int32_t nf = sy->sh_nf[s], is = sp[s];
        const double *D = sy->dmat[(size_t)op * (size_t)nsh + (size_t)s];
        const int32_t *aos = sy->ao_flat + sy->ao_off[s], *aoi = sy->ao_flat + sy->ao_off[is];
        for (int32_t v = 0; v < n_vec; ++v) {
            const double *ci = C_in + (size_t)v * n;
            double *co = C_out + (size_t)v * n;
            for (int32_t f2 = 0; f2 < nf; ++f2) {
                double acc = 0.0;
                for (int32_t f = 0; f < nf; ++f) acc += D[f * nf + f2] * ci[aos[f]];
                co[aoi[f2]] = acc;
            }
        }
    }
    return AIM_OK;
}

/* the largest |T(g) D T(g)^t - chi(g) D| over the elements of one density, for one operation and its character chi = +-1 */
static double qsym_contra_defect_chi(const aim_ints_sym *sy, int32_t op, double chi, const double *D, double *w1, double *w2)
{
    const int32_t nsh = sy->nsh;
    const size_t n = (size_t)sy->nao;
    const int32_t *sp = sy->sperm + (size_t)op * (size_t)nsh;
    double worst = 0.0;
    for (int32_t s = 0; s < nsh; ++s) {
        const int32_t nfs = sy->sh_nf[s], is = sp[s];
        const double *Ds = sy->dmat[(size_t)op * (size_t)nsh + (size_t)s];
        const int32_t *aos = sy->ao_flat + sy->ao_off[s], *aoi = sy->ao_flat + sy->ao_off[is];
        for (int32_t t = 0; t < nsh; ++t) {
            const int32_t nft = sy->sh_nf[t], it = sp[t];
            const double *Dt = sy->dmat[(size_t)op * (size_t)nsh + (size_t)t];
            const int32_t *aot = sy->ao_flat + sy->ao_off[t], *aoj = sy->ao_flat + sy->ao_off[it];
            for (int32_t f2 = 0; f2 < nfs; ++f2) {
                for (int32_t h = 0; h < nft; ++h) {
                    double v = 0.0;
                    for (int32_t f = 0; f < nfs; ++f) v += Ds[f * nfs + f2] * D[(size_t)aos[f] * n + (size_t)aot[h]];
                    w1[f2 * nft + h] = v;
                }
            }
            for (int32_t f2 = 0; f2 < nfs; ++f2) {
                for (int32_t h2 = 0; h2 < nft; ++h2) {
                    double v = 0.0;
                    for (int32_t h = 0; h < nft; ++h) v += w1[f2 * nft + h] * Dt[h * nft + h2];
                    w2[f2 * nft + h2] = v;
                    const double d = fabs(v - chi * D[(size_t)aoi[f2] * n + (size_t)aoj[h2]]);
                    if (d > worst) worst = d;
                }
            }
        }
    }
    return worst;
}

/* The defect of n_dm densities that should each transform as a one-dimensional representation of the active operations:
 * chi[d * n_ops + k] = +-1 is the character of density d under operation k. *defect_out: the worst |T D T^t - chi D|
 * relative to each density's own largest element (entries at or below 1e-14 of the batch maximum are treated as roundoff). */
AIM_INTERNAL int32_t aim_ints_sym_defect_chi(
    const aim_ints_sym *sy, const uint8_t *active, const int8_t *chi, int32_t n_dm, const double *D, double *defect_out)
{
    if (!sy || !chi || !D || n_dm < 1 || !defect_out) return AIM_ERR_ARG;
    const size_t n = (size_t)sy->nao, nn = n * n, mf = (size_t)sy->max_nf;
    double *dscale = (double *)calloc((size_t)n_dm, sizeof(double));
    double *w1 = (double *)malloc(mf * mf * sizeof(double));
    double *w2 = (double *)malloc(mf * mf * sizeof(double));
    if (!dscale || !w1 || !w2) { free(dscale); free(w1); free(w2); return AIM_ERR_NOMEM; }
    double total_scale = 0.0, worst = 0.0;
    for (int32_t d = 0; d < n_dm; ++d) {
        double ds = 0.0;
        const double *Dd = D + (size_t)d * nn;
        for (size_t i = 0; i < nn; ++i) {
            if (!isfinite(Dd[i])) { free(dscale); free(w1); free(w2); return AIM_ERR_ARG; }
            const double av = fabs(Dd[i]);
            if (av > ds) ds = av;
        }
        dscale[d] = ds;
        if (ds > total_scale) total_scale = ds;
    }
    if (total_scale > 0.0) {
        const double noise_floor = 1e-14 * total_scale;
        for (int32_t k = 1; k < sy->n_ops; ++k) {
            if (active && !active[k]) continue;
            for (int32_t d = 0; d < n_dm; ++d) {
                const double v = qsym_contra_defect_chi(sy, k, (double)chi[(size_t)d * (size_t)sy->n_ops + (size_t)k],
                                                        D + (size_t)d * nn, w1, w2);
                const double rel = (dscale[d] <= noise_floor)
                    ? ((v <= noise_floor) ? 0.0 : (v / noise_floor))
                    : (v / dscale[d]);
                if (rel > worst) worst = rel;
            }
        }
    }
    free(dscale); free(w1); free(w2);
    *defect_out = worst;
    return AIM_OK;
}

/* P_chi[X] = (1/|H|) sum_{g in H} chi(g) T(g)^t X T(g) of n_mat matrices in place, chi[m * n_ops + k] = +-1 their characters:
 * the projection of a matrix onto the part that transforms as the representation chi (the Coulomb matrix of a density that
 * transforms as chi does). The totally symmetric chi = 1 is aim_ints_sym_project. */
AIM_INTERNAL int32_t aim_ints_sym_project_chi(
    const aim_ints_sym *sy, const uint8_t *active, const int8_t *chi, int32_t n_mat, double *X)
{
    if (!sy || !chi || !X || n_mat < 1) return AIM_ERR_ARG;
    const size_t n = (size_t)sy->nao, nn = n * n, mf = (size_t)sy->max_nf;
    int32_t n_act = 0;
    for (int32_t k = 0; k < sy->n_ops; ++k) n_act += (k == 0 || !active || active[k]) ? 1 : 0;
    if (n_act <= 1) return AIM_OK;
    double *Y = (double *)malloc(nn * sizeof(double));
    double *w1 = (double *)malloc(mf * mf * sizeof(double));
    double *w2 = (double *)malloc(mf * mf * sizeof(double));
    if (!Y || !w1 || !w2) { free(Y); free(w1); free(w2); return AIM_ERR_NOMEM; }
    for (int32_t m = 0; m < n_mat; ++m) {
        double *Xm = X + (size_t)m * nn;
        memset(Y, 0, nn * sizeof(double));
        for (int32_t k = 0; k < sy->n_ops; ++k) {
            if (k != 0 && active && !active[k]) continue;
            qsym_cov_apply(sy, k, Xm, Y, (double)chi[(size_t)m * (size_t)sy->n_ops + (size_t)k] / (double)n_act, w1, w2);
        }
        memcpy(Xm, Y, nn * sizeof(double));
    }
    free(Y); free(w1); free(w2);
    return AIM_OK;
}

/* ---------------------------------------------------------------------------------------------------------------
 * the sampled check of a reduced Fock build against explicit integrals
 * ------------------------------------------------------------------------------------------------------------ */

AIM_INTERNAL int32_t aim_ints_sym_check_blocks(
    const aim_ints *in, int32_t n_dm, const double *D, const double *J_sym, const double *K_sym, double *max_err_out)
{
    if (!in || !D || !J_sym || !K_sym || n_dm < 1) return AIM_ERR_ARG;
    const int32_t nsh = aim_ints_nshells(in);
    const size_t n = (size_t)aim_ints_nao(in);
    if (max_err_out) *max_err_out = 0.0;
    if (nsh < 2) return AIM_OK;
    int32_t maxnf = 1;
    int32_t *nf = (int32_t *)malloc((size_t)nsh * sizeof(int32_t));
    int32_t **ao = (int32_t **)calloc((size_t)nsh, sizeof(int32_t *));
    if (!nf || !ao) { free(nf); free(ao); return AIM_ERR_NOMEM; }
    int32_t rc = AIM_OK;
    for (int32_t s = 0; s < nsh && rc == AIM_OK; ++s) {
        int32_t l = 0, np = 0;
        rc = aim_ints_shell(in, s, &l, &nf[s], &np, NULL);
        if (rc != AIM_OK) break;
        if (nf[s] > maxnf) maxnf = nf[s];
        ao[s] = (int32_t *)malloc((size_t)nf[s] * sizeof(int32_t));
        if (!ao[s]) { rc = AIM_ERR_NOMEM; break; }
        rc = aim_ints_shell(in, s, &l, &nf[s], &np, ao[s]);
    }
    const size_t mq = (size_t)maxnf * maxnf * maxnf * maxnf;
    double *blk = (double *)malloc(mq * sizeof(double));
    double *blk2 = (double *)malloc(mq * sizeof(double));
    if (rc == AIM_OK && (!blk || !blk2)) rc = AIM_ERR_NOMEM;
    /* a handful of bra pairs spread over the shells, deterministic; fewer when the shell count makes each one dear */
    const int n_pairs = nsh <= 400 ? 3 : 1;
    double worst = 0.0;
    for (int ip = 0; ip < n_pairs && rc == AIM_OK; ++ip) {
        const int32_t A = (int32_t)(((int64_t)(2 * ip + 1) * nsh) / (2 * n_pairs + 1)) % nsh;
        const int32_t B = (int32_t)(((int64_t)(ip + 2) * 7919 + 13) % nsh);
        const int32_t na = nf[A], nb = nf[B];
        for (int32_t d = 0; d < n_dm && rc == AIM_OK; ++d) {
            const double *Dd = D + (size_t)d * n * n;
            double *Jb = (double *)calloc((size_t)na * (size_t)nb, sizeof(double));
            double *Kb = (double *)calloc((size_t)na * (size_t)nb, sizeof(double));
            if (!Jb || !Kb) { free(Jb); free(Kb); rc = AIM_ERR_NOMEM; break; }
            for (int32_t C = 0; C < nsh && rc == AIM_OK; ++C) {
                const int32_t nc = nf[C];
                for (int32_t E = 0; E < nsh && rc == AIM_OK; ++E) {
                    const int32_t ne = nf[E];
                    rc = aim_ints_eri_shells(in, A, B, C, E, blk);
                    if (rc != AIM_OK) break;
                    /* J[a b] += (a b | k l) D[k l] */
                    for (int32_t i = 0; i < na; ++i) {
                        for (int32_t j = 0; j < nb; ++j) {
                            double v = 0.0;
                            for (int32_t k = 0; k < nc; ++k) {
                                for (int32_t l2 = 0; l2 < ne; ++l2) {
                                    v += blk[(((size_t)i * (size_t)nb + (size_t)j) * (size_t)nc + (size_t)k) * (size_t)ne +
                                             (size_t)l2] * Dd[(size_t)ao[C][k] * n + (size_t)ao[E][l2]];
                                }
                            }
                            Jb[i * nb + j] += v;
                        }
                    }
                    /* K[a b] += (a k | b l) D[k l] */
                    rc = aim_ints_eri_shells(in, A, C, B, E, blk2);
                    if (rc != AIM_OK) break;
                    for (int32_t i = 0; i < na; ++i) {
                        for (int32_t j = 0; j < nb; ++j) {
                            double v = 0.0;
                            for (int32_t k = 0; k < nc; ++k) {
                                for (int32_t l2 = 0; l2 < ne; ++l2) {
                                    v += blk2[(((size_t)i * (size_t)nc + (size_t)k) * (size_t)nb + (size_t)j) * (size_t)ne +
                                              (size_t)l2] * Dd[(size_t)ao[C][k] * n + (size_t)ao[E][l2]];
                                }
                            }
                            Kb[i * nb + j] += v;
                        }
                    }
                }
            }
            for (int32_t i = 0; i < na && rc == AIM_OK; ++i) {
                for (int32_t j = 0; j < nb; ++j) {
                    const size_t idx = (size_t)d * n * n + (size_t)ao[A][i] * n + (size_t)ao[B][j];
                    const double ej = fabs(Jb[i * nb + j] - J_sym[idx]);
                    const double ek = fabs(Kb[i * nb + j] - K_sym[idx]);
                    if (ej > worst) worst = ej;
                    if (ek > worst) worst = ek;
                }
            }
            free(Jb); free(Kb);
        }
    }
    for (int32_t s = 0; s < nsh; ++s) free(ao[s]);
    free(ao); free(nf); free(blk); free(blk2);
    if (max_err_out) *max_err_out = worst;
    return rc;
}
