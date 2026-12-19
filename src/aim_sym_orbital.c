/*
 * aim_sym_orbital.c -- the representation of a point-group operation on the orbitals of a wavefunction
 *
 * An operation g = (R, t) acts on a function by (g f)(r) = f(g^-1 r). On a Gaussian basis the action is exact and
 * finite: the shell (centre a, angular momentum l, exponents) goes to the shell at g(a) with the same l and
 * exponents, and the functions of the shell mix by the matrix of R on the homogeneous polynomials of degree l (for the
 * real solid harmonics that is the Wigner rotation matrix of R in the basis of the shell; for the Cartesian shells it
 * is the symmetric tensor power of R). With g chi_nu = sum_mu chi_mu T_mu,nu on the AOs, the orbitals
 * phi_n = sum_nu C_nu,n chi_nu give
 *
 *     U_mn = <phi_m | g phi_n> = (C^T S T C)_mn,                  S the AO overlap matrix,
 *
 * the representation matrix of g on the orbital space; U(g1 g2) = U(g1) U(g2). The density, the spin density and the
 * determinant pair density of a state are invariant under g exactly when U is unitary on the occupied space of each
 * spin channel and commutes with the occupations. That statement is a proof: it holds at every point and for every
 * derivative, where the sampling stencil of aim_sym.c is a test. The residuals measured here are the leakage of the
 * image of the occupied space out of itself (the sine of the largest principal angle, a first-order measure like a
 * density residual), max |U^T U - 1| on the occupied space (the same thing squared, reported), and
 * max |U_ij (n_j - n_i)| between orbitals of different occupation. For the
 * partition of a molecule into basins that map onto each other it gives S_{gA} = U(g) S_A U(g)^T for the atomic
 * overlap matrices of the AOM.
 *
 * Nothing is symmetrized: U is what the orbitals give, and its departure from a unitary matrix is the residual that the
 * certificate reports. A basis that the operation does not map onto itself (a shell with no image of its own exponents)
 * gives no matrix; the state then keeps the sampling certificate and says so.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <fenv.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define SYM_ORB_LMAX AIM_MAX_ANGULAR_MOMENTUM
#define SYM_ORB_NCART_MAX (((SYM_ORB_LMAX) + 1) * ((SYM_ORB_LMAX) + 2) / 2)
/* a shell whose image is not in the span of the shells at the image centre, relative */
#define SYM_ORB_CLOSURE_TOL 1e-7

typedef struct sym_orb_shell {
    double   center[3];
    int32_t  l, ncart, nprim, nfunc;
    int32_t *ao;        /* [nfunc] AO indices of the shell */
    double  *alpha;     /* [nprim] exponents, ascending */
    double  *W;         /* [(k * nfunc + f) * ncart + c]: weight of the monomial c at exponent k in function f */
} sym_orb_shell;

struct aim_sym_orbital {
    const aim_wfn *wfn;
    int32_t        nao, n_no, n_shell;
    sym_orb_shell *sh;
    double        *S;         /* [nao * nao] AO overlap */
    double        *SC;        /* [n_no * nao]: row i is S c_i */
    int32_t        is_det;    /* the spin-resolved occupations are 0 or 1 electron per orbital: a determinant */
    double        *wa, *wb;   /* [n_no] electrons of the alpha and of the beta channel in each orbital */
    double         baseline;  /* the larger residual of the identity: how far the orbitals are from orthonormal */
};

/* ---------------------------------------------------------------------------------------------------------------
 * homogeneous polynomials of degree l: the monomial index, and the matrix of R on them
 * ------------------------------------------------------------------------------------------------------------ */

static int32_t sym_orb_ncart(int32_t l) { return (l + 1) * (l + 2) / 2; }

/* the monomial x^e0 y^e1 z^e2 of total degree l: its index in 0 .. ncart(l) - 1 */
static int32_t sym_orb_cidx(int32_t l, const int32_t e[3])
{
    const int32_t rem = l - e[0];
    return rem * (rem + 1) / 2 + (rem - e[1]);
}

static void sym_orb_cexp(int32_t l, int32_t c, int32_t e[3])
{
    int32_t rem = 0;
    while ((rem + 1) * (rem + 2) / 2 <= c) ++rem;
    e[2] = c - rem * (rem + 1) / 2;
    e[1] = rem - e[2];
    e[0] = l - rem;
}

/* out (degree d + 1) = (lin . (x, y, z)) * in (degree d) */
static void sym_orb_poly_mul_lin(int32_t d, const double *in, const double lin[3], double *out)
{
    const int32_t n_in = sym_orb_ncart(d), n_out = sym_orb_ncart(d + 1);
    for (int32_t i = 0; i < n_out; ++i) out[i] = 0.0;
    for (int32_t c = 0; c < n_in; ++c) {
        if (in[c] == 0.0) continue;
        int32_t e[3];
        sym_orb_cexp(d, c, e);
        for (int j = 0; j < 3; ++j) {
            if (lin[j] == 0.0) continue;
            int32_t e2[3] = {e[0], e[1], e[2]};
            ++e2[j];
            out[sym_orb_cidx(d + 1, e2)] += lin[j] * in[c];
        }
    }
}

/* D[c1 * ncart + c2]: the monomial c2 becomes sum_c1 D[c1][c2] (monomial c1) when its argument x is replaced by
 * R^T y, that is when p(r - A) is evaluated at g^-1 r - A = R^T (r - g A). */
static void sym_orb_cart_rot(int32_t l, const double R[9], double *D)
{
    const int32_t n = sym_orb_ncart(l);
    double lin[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) lin[i][j] = R[3 * j + i];
    double cur[SYM_ORB_NCART_MAX], nxt[SYM_ORB_NCART_MAX];
    for (int32_t c2 = 0; c2 < n; ++c2) {
        int32_t e[3];
        sym_orb_cexp(l, c2, e);
        cur[0] = 1.0;
        int32_t deg = 0;
        for (int ax = 0; ax < 3; ++ax) {
            for (int32_t rep = 0; rep < e[ax]; ++rep) {
                sym_orb_poly_mul_lin(deg, cur, lin[ax], nxt);
                ++deg;
                memcpy(cur, nxt, (size_t)sym_orb_ncart(deg) * sizeof(double));
            }
        }
        for (int32_t c1 = 0; c1 < n; ++c1) D[(size_t)c1 * (size_t)n + (size_t)c2] = cur[c1];
    }
}

/* ---------------------------------------------------------------------------------------------------------------
 * the shells of the AO basis: centre, l, exponent list, and the polynomial weights of each function
 * ------------------------------------------------------------------------------------------------------------ */

static int sym_orb_alpha_eq(double a, double b)
{
    return fabs(a - b) <= 1e-11 * (fabs(a) > fabs(b) ? fabs(a) : fabs(b));
}

static int sym_orb_dbl_cmp(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void sym_orb_shells_free(sym_orb_shell *sh, int32_t n)
{
    if (!sh) return;
    for (int32_t s = 0; s < n; ++s) { free(sh[s].ao); free(sh[s].alpha); free(sh[s].W); }
    free(sh);
}

/* AOs that share a centre, an angular momentum and an exponent list form a shell, as in the integral engine. An AO whose
 * terms have different centres or angular momenta, or an angular momentum above the supported one, is not on a shell:
 * AIM_ERR_UNSUPPORTED. */
static int32_t sym_orb_shells_build(const aim_wfn *w, sym_orb_shell **sh_out, int32_t *n_out)
{
    *sh_out = NULL;
    *n_out = 0;
    const int32_t nao = w->nao;
    if (nao <= 0 || !w->ao_term_off || !w->terms) return AIM_ERR_UNSUPPORTED;
    int32_t max_t = 1;
    for (int32_t mu = 0; mu < nao; ++mu) {
        const int32_t nt = w->ao_term_off[mu + 1] - w->ao_term_off[mu];
        if (nt > max_t) max_t = nt;
    }
    sym_orb_shell *sh = (sym_orb_shell *)calloc((size_t)nao, sizeof(*sh));
    double *al = (double *)malloc((size_t)max_t * sizeof(double));
    int32_t *ao_shell = (int32_t *)malloc((size_t)nao * sizeof(int32_t));
    int32_t *fill = NULL;
    int32_t n_sh = 0, rc = AIM_OK;
    if (!sh || !al || !ao_shell) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t mu = 0; mu < nao && rc == AIM_OK; ++mu) {
        const int32_t i0 = w->ao_term_off[mu], i1 = w->ao_term_off[mu + 1];
        if (i1 <= i0) { rc = AIM_ERR_UNSUPPORTED; break; }
        const aim_prim_term *t0 = &w->terms[i0];
        const int32_t l = t0->exp_xyz[0] + t0->exp_xyz[1] + t0->exp_xyz[2];
        if (l < 0 || l > SYM_ORB_LMAX) { rc = AIM_ERR_UNSUPPORTED; break; }
        int32_t na = 0;
        for (int32_t i = i0; i < i1; ++i) {
            const aim_prim_term *t = &w->terms[i];
            if (t->exp_xyz[0] < 0 || t->exp_xyz[1] < 0 || t->exp_xyz[2] < 0 ||
                t->exp_xyz[0] + t->exp_xyz[1] + t->exp_xyz[2] != l ||
                fabs(t->center[0] - t0->center[0]) > 1e-10 || fabs(t->center[1] - t0->center[1]) > 1e-10 ||
                fabs(t->center[2] - t0->center[2]) > 1e-10 || !(t->alpha > 0.0)) {
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
            al[na++] = t->alpha;
        }
        if (rc != AIM_OK) break;
        qsort(al, (size_t)na, sizeof(double), sym_orb_dbl_cmp);
        int32_t nu = 0;
        for (int32_t k = 0; k < na; ++k) {
            if (nu == 0 || !sym_orb_alpha_eq(al[nu - 1], al[k])) al[nu++] = al[k];
        }
        int32_t found = -1;
        for (int32_t s = n_sh - 1; s >= 0 && found < 0; --s) {
            if (sh[s].l != l || sh[s].nprim != nu) continue;
            if (fabs(sh[s].center[0] - t0->center[0]) > 1e-10 || fabs(sh[s].center[1] - t0->center[1]) > 1e-10 ||
                fabs(sh[s].center[2] - t0->center[2]) > 1e-10) continue;
            int same = 1;
            for (int32_t k = 0; k < nu && same; ++k) same = sym_orb_alpha_eq(sh[s].alpha[k], al[k]);
            if (same) found = s;
        }
        if (found < 0) {
            found = n_sh++;
            sh[found].l = l;
            sh[found].ncart = sym_orb_ncart(l);
            sh[found].nprim = nu;
            memcpy(sh[found].center, t0->center, sizeof(sh[found].center));
            sh[found].alpha = (double *)malloc((size_t)nu * sizeof(double));
            if (!sh[found].alpha) { rc = AIM_ERR_NOMEM; break; }
            memcpy(sh[found].alpha, al, (size_t)nu * sizeof(double));
        }
        ao_shell[mu] = found;
        ++sh[found].nfunc;
    }
    if (rc != AIM_OK) goto done;
    fill = (int32_t *)calloc((size_t)(n_sh > 0 ? n_sh : 1), sizeof(int32_t));
    if (!fill) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t s = 0; s < n_sh && rc == AIM_OK; ++s) {
        sh[s].ao = (int32_t *)malloc((size_t)sh[s].nfunc * sizeof(int32_t));
        sh[s].W = (double *)calloc((size_t)sh[s].nprim * (size_t)sh[s].nfunc * (size_t)sh[s].ncart, sizeof(double));
        if (!sh[s].ao || !sh[s].W) rc = AIM_ERR_NOMEM;
    }
    for (int32_t mu = 0; mu < nao && rc == AIM_OK; ++mu) {
        sym_orb_shell *s = &sh[ao_shell[mu]];
        const int32_t f = fill[ao_shell[mu]]++;
        s->ao[f] = mu;
        for (int32_t i = w->ao_term_off[mu]; i < w->ao_term_off[mu + 1]; ++i) {
            const aim_prim_term *t = &w->terms[i];
            int32_t k = 0;
            while (k < s->nprim && !sym_orb_alpha_eq(s->alpha[k], t->alpha)) ++k;
            if (k == s->nprim) { rc = AIM_ERR_UNSUPPORTED; break; }
            s->W[((size_t)k * (size_t)s->nfunc + (size_t)f) * (size_t)s->ncart + (size_t)sym_orb_cidx(s->l, t->exp_xyz)] +=
                t->weight;
        }
    }
done:
    free(fill);
    free(al);
    free(ao_shell);
    if (rc != AIM_OK) { sym_orb_shells_free(sh, n_sh); return rc; }
    *sh_out = sh;
    *n_out = n_sh;
    return AIM_OK;
}

/* ---------------------------------------------------------------------------------------------------------------
 * T of one operation: the block of each shell onto its image
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct sym_orb_blocks {
    int32_t *tgt;       /* [n_shell] the image shell */
    size_t  *off;       /* [n_shell + 1] offsets into blk: nfunc' * nfunc entries each, row f' */
    double  *blk;
    double   closure;   /* the largest relative residual of the best fit over the shells */
} sym_orb_blocks;

static void sym_orb_blocks_free(sym_orb_blocks *b)
{
    free(b->tgt); free(b->off); free(b->blk);
    memset(b, 0, sizeof(*b));
}

/* The image of every shell is the shell at g(centre) with the same l and exponents; its block T solves, over the
 * exponents k together, W'_k T = D(R) W_k in the least-squares sense (the Gram matrix of the image functions is
 * inverted on the span of its eigenvectors above 1e-10 of the largest, so repeated functions are harmless). The
 * residual of the fit says how far the image shell is from spanning the rotated functions. */
static int32_t sym_orb_blocks_build(const aim_sym_orbital *o, const double R[9], const double com[3], const double t[3],
                                    double match_tol, sym_orb_blocks *B)
{
    memset(B, 0, sizeof(*B));
    const int32_t n = o->n_shell;
    B->tgt = (int32_t *)malloc((size_t)(n > 0 ? n : 1) * sizeof(int32_t));
    B->off = (size_t *)calloc((size_t)n + 1u, sizeof(size_t));
    unsigned char *hit = (unsigned char *)calloc((size_t)(n > 0 ? n : 1), 1u);
    double *dl[SYM_ORB_LMAX + 1];
    memset(dl, 0, sizeof(dl));
    int32_t rc = AIM_OK;
    if (!B->tgt || !B->off || !hit) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t s = 0; s < n; ++s) {
        const sym_orb_shell *a = &o->sh[s];
        const double d[3] = {a->center[0] - com[0], a->center[1] - com[1], a->center[2] - com[2]};
        const double q[3] = {com[0] + R[0] * d[0] + R[1] * d[1] + R[2] * d[2] + t[0],
                             com[1] + R[3] * d[0] + R[4] * d[1] + R[5] * d[2] + t[1],
                             com[2] + R[6] * d[0] + R[7] * d[1] + R[8] * d[2] + t[2]};
        int32_t img = -1;
        double best = INFINITY;
        for (int32_t j = 0; j < n; ++j) {
            const sym_orb_shell *b = &o->sh[j];
            if (b->l != a->l || b->nprim != a->nprim) continue;
            const double dx = b->center[0] - q[0], dy = b->center[1] - q[1], dz = b->center[2] - q[2];
            const double dist = sqrt(dx * dx + dy * dy + dz * dz);
            if (dist > match_tol || dist >= best) continue;
            int same = 1;
            for (int32_t k = 0; k < a->nprim && same; ++k) same = sym_orb_alpha_eq(a->alpha[k], b->alpha[k]);
            if (same) { img = j; best = dist; }
        }
        if (img < 0 || hit[img]) { B->closure = INFINITY; rc = AIM_ERR_UNSUPPORTED; goto done; }
        hit[img] = 1;
        B->tgt[s] = img;
        B->off[s + 1] = B->off[s] + (size_t)o->sh[img].nfunc * (size_t)a->nfunc;
    }
    B->blk = (double *)calloc(B->off[n] > 0 ? B->off[n] : 1u, sizeof(double));
    if (!B->blk) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t s = 0; s < n && rc == AIM_OK; ++s) {
        const sym_orb_shell *a = &o->sh[s], *b = &o->sh[B->tgt[s]];
        const int32_t nf = a->nfunc, nfp = b->nfunc, nc = a->ncart, np = a->nprim;
        if (!dl[a->l]) {
            dl[a->l] = (double *)malloc((size_t)nc * (size_t)nc * sizeof(double));
            if (!dl[a->l]) { rc = AIM_ERR_NOMEM; break; }
            sym_orb_cart_rot(a->l, R, dl[a->l]);
        }
        const double *D = dl[a->l];
        const size_t wn = (size_t)np * (size_t)nf * (size_t)nc;
        double *Wt = (double *)malloc(wn * sizeof(double));
        double *G = (double *)calloc((size_t)nfp * (size_t)nfp, sizeof(double));
        double *Rr = (double *)calloc((size_t)nfp * (size_t)nf, sizeof(double));
        double *V = (double *)malloc((size_t)nfp * (size_t)nfp * sizeof(double));
        double *ev = (double *)malloc((size_t)nfp * sizeof(double));
        if (!Wt || !G || !Rr || !V || !ev) {
            free(Wt); free(G); free(Rr); free(V); free(ev);
            rc = AIM_ERR_NOMEM;
            break;
        }
        for (int32_t k = 0; k < np; ++k) {
            for (int32_t f = 0; f < nf; ++f) {
                const double *w0 = a->W + ((size_t)k * (size_t)nf + (size_t)f) * (size_t)nc;
                double *w1 = Wt + ((size_t)k * (size_t)nf + (size_t)f) * (size_t)nc;
                for (int32_t c1 = 0; c1 < nc; ++c1) {
                    double v = 0.0;
                    for (int32_t c2 = 0; c2 < nc; ++c2) v += D[(size_t)c1 * (size_t)nc + (size_t)c2] * w0[c2];
                    w1[c1] = v;
                }
            }
            for (int32_t f1 = 0; f1 < nfp; ++f1) {
                const double *p1 = b->W + ((size_t)k * (size_t)nfp + (size_t)f1) * (size_t)nc;
                for (int32_t f2 = 0; f2 < nfp; ++f2) {
                    const double *p2 = b->W + ((size_t)k * (size_t)nfp + (size_t)f2) * (size_t)nc;
                    double v = 0.0;
                    for (int32_t c = 0; c < nc; ++c) v += p1[c] * p2[c];
                    G[(size_t)f1 * (size_t)nfp + (size_t)f2] += v;
                }
                for (int32_t f = 0; f < nf; ++f) {
                    const double *w1 = Wt + ((size_t)k * (size_t)nf + (size_t)f) * (size_t)nc;
                    double v = 0.0;
                    for (int32_t c = 0; c < nc; ++c) v += p1[c] * w1[c];
                    Rr[(size_t)f1 * (size_t)nf + (size_t)f] += v;
                }
            }
        }
        double *T = B->blk + B->off[s];
        rc = aim_dsyev(nfp, G, ev, V);
        if (rc == AIM_OK) {
            const double cut = 1e-10 * (ev[nfp - 1] > 0.0 ? ev[nfp - 1] : 1.0);
            for (int32_t j = 0; j < nfp; ++j) {
                if (!(ev[j] > cut)) continue;
                for (int32_t f = 0; f < nf; ++f) {
                    double proj = 0.0;
                    for (int32_t i = 0; i < nfp; ++i) proj += V[(size_t)i * (size_t)nfp + (size_t)j] * Rr[(size_t)i * (size_t)nf + (size_t)f];
                    proj /= ev[j];
                    for (int32_t i = 0; i < nfp; ++i) T[(size_t)i * (size_t)nf + (size_t)f] += V[(size_t)i * (size_t)nfp + (size_t)j] * proj;
                }
            }
            double num = 0.0, den = 0.0;
            for (int32_t k = 0; k < np; ++k) {
                for (int32_t f = 0; f < nf; ++f) {
                    const double *w1 = Wt + ((size_t)k * (size_t)nf + (size_t)f) * (size_t)nc;
                    for (int32_t c = 0; c < nc; ++c) {
                        double v = 0.0;
                        for (int32_t fp = 0; fp < nfp; ++fp) {
                            v += b->W[((size_t)k * (size_t)nfp + (size_t)fp) * (size_t)nc + (size_t)c] *
                                 T[(size_t)fp * (size_t)nf + (size_t)f];
                        }
                        num += (v - w1[c]) * (v - w1[c]);
                        den += w1[c] * w1[c];
                    }
                }
            }
            const double res = den > 0.0 ? sqrt(num / den) : 0.0;
            if (res > B->closure) B->closure = res;
        }
        free(Wt); free(G); free(Rr); free(V); free(ev);
    }
    if (rc == AIM_OK && B->closure > SYM_ORB_CLOSURE_TOL) rc = AIM_ERR_UNSUPPORTED;
done:
    for (int32_t l = 0; l <= SYM_ORB_LMAX; ++l) free(dl[l]);
    free(hit);
    if (rc == AIM_ERR_NOMEM) sym_orb_blocks_free(B);
    return rc;
}

/* Cp[i] = T c_i for every orbital i */
static void sym_orb_blocks_apply(const aim_sym_orbital *o, const sym_orb_blocks *B, double *Cp)
{
    const int32_t nao = o->nao, n_no = o->n_no;
    memset(Cp, 0, (size_t)n_no * (size_t)nao * sizeof(double));
    for (int32_t i = 0; i < n_no; ++i) {
        const double *c = o->wfn->no_C + (size_t)i * (size_t)nao;
        double *cp = Cp + (size_t)i * (size_t)nao;
        for (int32_t s = 0; s < o->n_shell; ++s) {
            const sym_orb_shell *a = &o->sh[s], *b = &o->sh[B->tgt[s]];
            const double *T = B->blk + B->off[s];
            for (int32_t fp = 0; fp < b->nfunc; ++fp) {
                double v = 0.0;
                for (int32_t f = 0; f < a->nfunc; ++f) v += T[(size_t)fp * (size_t)a->nfunc + (size_t)f] * c[a->ao[f]];
                cp[b->ao[fp]] += v;
            }
        }
    }
}

/* ---------------------------------------------------------------------------------------------------------------
 * the occupied space of each spin channel, and the residuals of a matrix U on it
 * ------------------------------------------------------------------------------------------------------------ */

/* electrons of the alpha and beta channel in orbital i when the state is a determinant (0, 1 or 2 electrons per orbital);
 * 0 when the occupation is not that of a determinant. The spin-label rules are those of the exchange cumulant. */
static int sym_orb_det_spin_occ(const aim_wfn *w, int32_t i, int *na, int *nb)
{
    const double occ = w->no_occ[i];
    const int spin = w->no_spin ? w->no_spin[i] : AIM_SPIN_ANY;
    *na = 0;
    *nb = 0;
    if (fabs(occ) <= AIM_OCC_TOL) return 1;
    if (fabs(occ - 2.0) <= AIM_OCC_TOL && spin == AIM_SPIN_ANY) { *na = *nb = 1; return 1; }
    if (fabs(occ - 1.0) <= AIM_OCC_TOL) {
        if (spin == AIM_SPIN_BETA) *nb = 1; else *na = 1;
        return 1;
    }
    return 0;
}

/* max |U_I^T U_I - 1| over the orbitals of idx[0..m) */
static int32_t sym_orb_unitarity(const double *U, int32_t n_no, const int32_t *idx, int32_t m, double *res)
{
    *res = 0.0;
    if (m <= 0) return AIM_OK;
    double *Us = (double *)malloc((size_t)m * (size_t)m * sizeof(double));
    double *G = (double *)malloc((size_t)m * (size_t)m * sizeof(double));
    if (!Us || !G) { free(Us); free(G); return AIM_ERR_NOMEM; }
    for (int32_t a = 0; a < m; ++a)
        for (int32_t b = 0; b < m; ++b) Us[(size_t)a * (size_t)m + (size_t)b] = U[(size_t)idx[a] * (size_t)n_no + (size_t)idx[b]];
    int32_t rc = aim_dgemm(1, 0, m, m, m, 1.0, Us, Us, 0.0, G);
    if (rc == AIM_OK) {
        double worst = 0.0;
        for (int32_t a = 0; a < m; ++a) {
            for (int32_t b = 0; b < m; ++b) {
                const double v = fabs(G[(size_t)a * (size_t)m + (size_t)b] - (a == b ? 1.0 : 0.0));
                if (!(v <= worst)) worst = v; /* NaN counts as the worst */
            }
        }
        *res = worst;
    }
    free(Us); free(G);
    return rc;
}

/* The leakage of the images of the orbitals idx[0..m) out of their own span: the sine of the largest principal angle
 * between the span and its image, sqrt(lambda_max(L^T S L)) with the columns L_n = T c_n - sum_m c_m U_mn formed
 * directly. That is a first-order measure of the asymmetry of the density matrix, like a density residual; 1 - U^T U is
 * the same thing squared, which sits at the rounding floor 1e-15 for a leak of 3e-8 and cannot resolve a tolerance of 1e-8.
 * scale[k] (nullable) weighs orbital k (sqrt(n_k / n_max) for fractional occupations). */
static int32_t sym_orb_leak(const aim_sym_orbital *o, const double *Cp, const double *U, const int32_t *idx, int32_t m,
                            const double *scale, double *eps)
{
    *eps = 0.0;
    if (m <= 0) return AIM_OK;
    const size_t nao = (size_t)o->nao, mm = (size_t)m, n_no = (size_t)o->n_no;
    double *Ci = (double *)malloc(mm * nao * sizeof(double));
    double *Lr = (double *)malloc(mm * nao * sizeof(double));
    double *SL = (double *)malloc(mm * nao * sizeof(double));
    double *Ui = (double *)malloc(mm * mm * sizeof(double));
    double *G = (double *)malloc(mm * mm * sizeof(double));
    double *V = (m <= 1000) ? (double *)malloc(mm * mm * sizeof(double)) : NULL;
    double *ev = (m <= 1000) ? (double *)malloc(mm * sizeof(double)) : NULL;
    int32_t rc = AIM_OK;
    if (!Ci || !Lr || !SL || !Ui || !G || (m <= 1000 && (!V || !ev))) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t a = 0; a < m; ++a) {
        memcpy(Ci + (size_t)a * nao, o->wfn->no_C + (size_t)idx[a] * nao, nao * sizeof(double));
        memcpy(Lr + (size_t)a * nao, Cp + (size_t)idx[a] * nao, nao * sizeof(double));
        for (int32_t b = 0; b < m; ++b) Ui[(size_t)a * mm + (size_t)b] = U[(size_t)idx[a] * n_no + (size_t)idx[b]];
    }
    rc = aim_dgemm(1, 0, m, o->nao, m, -1.0, Ui, Ci, 1.0, Lr);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, o->nao, o->nao, 1.0, Lr, o->S, 0.0, SL);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, o->nao, 1.0, Lr, SL, 0.0, G);
    if (rc != AIM_OK) goto done;
    if (scale) {
        for (int32_t a = 0; a < m; ++a)
            for (int32_t b = 0; b < m; ++b) G[(size_t)a * mm + (size_t)b] *= scale[a] * scale[b];
    }
    {
        double lmax = 0.0;
        if (m <= 1000) {
            rc = aim_dsyev(m, G, ev, V);
            if (rc == AIM_OK) lmax = ev[m - 1];
        } else { /* the Frobenius norm bounds the largest eigenvalue from above */
            double f = 0.0;
            for (size_t i = 0; i < mm * mm; ++i) f += G[i] * G[i];
            lmax = sqrt(f);
        }
        if (rc == AIM_OK) *eps = (lmax > 0.0 && isfinite(lmax)) ? sqrt(lmax) : (isfinite(lmax) ? 0.0 : INFINITY);
    }
done:
    free(Ci); free(Lr); free(SL); free(Ui); free(G); free(V); free(ev);
    return rc;
}

/* the residuals of U on the occupied space of the state: the leakage of each spin channel out of its span (first order,
 * the verdict), max |U^T U - 1| over its significant orbitals (second order, reported), and the commutation with the
 * occupations (zero for a determinant, whose channels weigh every orbital by 1) */
static int32_t sym_orb_residuals(const aim_sym_orbital *o, const double *U, const double *Cp, double *res_leak,
                                 double *res_unitary, double *res_occupation)
{
    const int32_t n_no = o->n_no;
    int32_t *idx = (int32_t *)malloc((size_t)(n_no > 0 ? n_no : 1) * sizeof(int32_t));
    int32_t *sig = (int32_t *)malloc((size_t)(n_no > 0 ? n_no : 1) * sizeof(int32_t));
    double *scale = (double *)malloc((size_t)(n_no > 0 ? n_no : 1) * sizeof(double));
    if (!idx || !sig || !scale) { free(idx); free(sig); free(scale); return AIM_ERR_NOMEM; }
    double rl = 0.0, ru = 0.0, ro = 0.0;
    int32_t rc = AIM_OK;
    const int same_channels = memcmp(o->wa, o->wb, (size_t)n_no * sizeof(double)) == 0;
    for (int ch = 0; ch < (same_channels ? 1 : 2) && rc == AIM_OK; ++ch) {
        const double *w = ch == 0 ? o->wa : o->wb;
        double wmax = 0.0;
        for (int32_t i = 0; i < n_no; ++i) if (w[i] > wmax) wmax = w[i];
        if (!(wmax > 0.0)) continue;
        int32_t m = 0, ms = 0;
        for (int32_t i = 0; i < n_no; ++i) {
            if (w[i] > 0.0) { scale[m] = sqrt(w[i] / wmax); idx[m++] = i; }
            if (w[i] >= 1e-3 * wmax) sig[ms++] = i;
        }
        double r = 0.0;
        rc = sym_orb_leak(o, Cp, U, idx, m, o->is_det ? NULL : scale, &r);
        if (!(r <= rl)) rl = r;
        if (rc != AIM_OK) break;
        rc = sym_orb_unitarity(U, n_no, sig, ms, &r);
        if (!(r <= ru)) ru = r;
        if (rc != AIM_OK || o->is_det) continue;
        for (int32_t i = 0; i < n_no; ++i) {
            if (!(w[i] > 0.0)) continue;
            for (int32_t j = 0; j < n_no; ++j) {
                if (!(w[j] > 0.0)) continue;
                const double v = fabs(U[(size_t)i * (size_t)n_no + (size_t)j]) * fabs(w[j] - w[i]);
                if (!(v <= ro)) ro = v;
            }
        }
    }
    free(idx); free(sig); free(scale);
    *res_leak = rl;
    *res_unitary = ru;
    *res_occupation = ro;
    return rc;
}

/* ---------------------------------------------------------------------------------------------------------------
 * the context: shells, S C, the spin channels
 * ------------------------------------------------------------------------------------------------------------ */

AIM_INTERNAL void aim_sym_orbital_destroy(aim_sym_orbital *o)
{
    if (!o) return;
    sym_orb_shells_free(o->sh, o->n_shell);
    free(o->S); free(o->SC); free(o->wa); free(o->wb);
    free(o);
}

static void sym_orb_why(char *why, size_t cap, const char *text)
{
    if (!why || cap == 0) return;
    size_t n = strlen(text);
    if (n >= cap) n = cap - 1u;
    memcpy(why, text, n);
    why[n] = '\0';
}

AIM_INTERNAL int32_t aim_sym_orbital_create(const aim_wfn *wfn, aim_sym_orbital **out, char *why, size_t why_cap)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (why && why_cap > 0) why[0] = '\0';
    if (!wfn) return AIM_ERR_ARG;
    if (wfn->n_no <= 0 || !wfn->no_C || !wfn->no_occ || wfn->nao <= 0) {
        sym_orb_why(why, why_cap, "the wavefunction has no orbitals");
        return AIM_ERR_UNSUPPORTED;
    }
    if (wfn->mo_C_im) { sym_orb_why(why, why_cap, "complex orbitals"); return AIM_ERR_UNSUPPORTED; }
    if (wfn->n_edf > 0) { sym_orb_why(why, why_cap, "EDF core densities"); return AIM_ERR_UNSUPPORTED; }
    if (wfn->has_spin_1rdm) { sym_orb_why(why, why_cap, "a correlated spin density matrix"); return AIM_ERR_UNSUPPORTED; }
    if (wfn->n_xc_modes > 0 && !wfn->xc_is_det_exchange && wfn->nelec > 1.0 + 1e-6) {
        sym_orb_why(why, why_cap, "the pair density of a correlated state");
        return AIM_ERR_UNSUPPORTED;
    }
    if ((size_t)wfn->nao > 12000u) { sym_orb_why(why, why_cap, "the basis is too large for the dense overlap"); return AIM_ERR_UNSUPPORTED; }
    aim_sym_orbital *o = (aim_sym_orbital *)calloc(1u, sizeof(*o));
    if (!o) return AIM_ERR_NOMEM;
    o->wfn = wfn;
    o->nao = wfn->nao;
    o->n_no = wfn->n_no;
    const size_t nao = (size_t)wfn->nao, nno = (size_t)wfn->n_no;
    int32_t rc = sym_orb_shells_build(wfn, &o->sh, &o->n_shell);
    if (rc == AIM_ERR_UNSUPPORTED) {
        sym_orb_why(why, why_cap, "the basis functions are not on shells (mixed centres or angular momenta)");
        aim_sym_orbital_destroy(o);
        return AIM_ERR_UNSUPPORTED;
    }
    if (rc != AIM_OK) { aim_sym_orbital_destroy(o); return rc; }
    o->wa = (double *)calloc(nno, sizeof(double));
    o->wb = (double *)calloc(nno, sizeof(double));
    o->S = (double *)malloc(nao * nao * sizeof(double));
    o->SC = (double *)malloc(nno * nao * sizeof(double));
    if (!o->wa || !o->wb || !o->S || !o->SC) { aim_sym_orbital_destroy(o); return AIM_ERR_NOMEM; }
    o->is_det = 1;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        int na = 0, nb = 0;
        if (!sym_orb_det_spin_occ(wfn, i, &na, &nb)) { o->is_det = 0; break; }
        o->wa[i] = (double)na;
        o->wb[i] = (double)nb;
    }
    if (!o->is_det) {
        for (int32_t i = 0; i < wfn->n_no; ++i) {
            const double n = wfn->no_occ[i];
            const int spin = wfn->no_spin ? wfn->no_spin[i] : AIM_SPIN_ANY;
            o->wa[i] = spin == AIM_SPIN_BETA ? 0.0 : (spin == AIM_SPIN_ALPHA ? n : 0.5 * n);
            o->wb[i] = spin == AIM_SPIN_ALPHA ? 0.0 : (spin == AIM_SPIN_BETA ? n : 0.5 * n);
        }
    }
    rc = aim_md_int1e(wfn, o->S, NULL, NULL);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, wfn->n_no, wfn->nao, wfn->nao, 1.0, wfn->no_C, o->S, 0.0, o->SC);
    if (rc != AIM_OK) {
        sym_orb_why(why, why_cap, "the overlap integrals are not available for this basis");
        aim_sym_orbital_destroy(o);
        return rc == AIM_ERR_NOMEM ? rc : AIM_ERR_UNSUPPORTED;
    }
    /* the identity: how far the orbitals are from orthonormal. A residual here is not a symmetry residual. */
    {
        const double I3[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, zero[3] = {0, 0, 0};
        aim_sym_orbital_report r;
        double *U = (double *)malloc(nno * nno * sizeof(double));
        if (!U) { aim_sym_orbital_destroy(o); return AIM_ERR_NOMEM; }
        rc = aim_sym_orbital_matrix(o, I3, zero, zero, 1e-6, U, &r, NULL, 0, NULL);
        free(U);
        if (rc != AIM_OK) { aim_sym_orbital_destroy(o); return rc; }
        o->baseline = r.res_leak > r.res_occupation ? r.res_leak : r.res_occupation;
    }
    *out = o;
    return AIM_OK;
}

AIM_INTERNAL double aim_sym_orbital_baseline(const aim_sym_orbital *o) { return o ? o->baseline : INFINITY; }
AIM_INTERNAL int32_t aim_sym_orbital_count(const aim_sym_orbital *o) { return o ? o->n_no : 0; }

/* U[m * n_no + n] = <phi_m | g phi_n> for g = (R about com, translation t); shells at centres that g takes to a centre
 * within match_tol are the images. AIM_ERR_UNSUPPORTED (rep->closed == 0) when the basis is not mapped onto itself.
 * set[0..n_set) (nullable): a set of orbitals whose own leakage out of its span, first order, is returned in *set_leak. */
AIM_INTERNAL int32_t aim_sym_orbital_matrix(
    const aim_sym_orbital *o, const double R[9], const double com[3], const double t[3], double match_tol,
    double *U, aim_sym_orbital_report *rep, const int32_t *set, int32_t n_set, double *set_leak)
{
    if (!o || !R || !com || !t || !U) return AIM_ERR_ARG;
    aim_sym_orbital_report local;
    if (!rep) rep = &local;
    memset(rep, 0, sizeof(*rep));
    if (set_leak) *set_leak = 0.0;
    sym_orb_blocks B;
    int32_t rc = sym_orb_blocks_build(o, R, com, t, match_tol, &B);
    rep->res_closure = B.closure;
    if (rc != AIM_OK) {
        sym_orb_blocks_free(&B);
        rep->closed = 0;
        return rc;
    }
    rep->closed = 1;
    double *Cp = (double *)malloc((size_t)o->n_no * (size_t)o->nao * sizeof(double));
    if (!Cp) { sym_orb_blocks_free(&B); return AIM_ERR_NOMEM; }
    sym_orb_blocks_apply(o, &B, Cp);
    rc = aim_dgemm(0, 1, o->n_no, o->n_no, o->nao, 1.0, o->SC, Cp, 0.0, U);
    sym_orb_blocks_free(&B);
    if (rc == AIM_OK) rc = sym_orb_residuals(o, U, Cp, &rep->res_leak, &rep->res_unitary, &rep->res_occupation);
    if (rc == AIM_OK && set_leak && set && n_set > 0) rc = sym_orb_leak(o, Cp, U, set, n_set, NULL, set_leak);
    free(Cp);
    return rc;
}

AIM_INTERNAL int32_t aim_sym_orbital_op_matrix(
    const aim_sym_orbital *o, const aim_sym_group *grp, int32_t op, double *U, aim_sym_orbital_report *rep,
    const int32_t *set, int32_t n_set, double *set_leak)
{
    if (!o || !grp || op < 0 || op >= grp->n_ops) return AIM_ERR_ARG;
    const double tol = grp->geom_tol > 0.0 ? 10.0 * grp->geom_tol : 1e-6;
    return aim_sym_orbital_matrix(o, grp->ops[op].R, grp->com, grp->ops[op].t, tol > 1e-9 ? tol : 1e-9, U, rep,
                                  set, n_set, set_leak);
}

/* ---------------------------------------------------------------------------------------------------------------
 * the certificate of a wavefunction by its orbitals
 * ------------------------------------------------------------------------------------------------------------ */

/* The declared fields and velocities that an operation has to leave alone, over their tolerance: the part of the
 * sampling certificate that is not the density. */
static double sym_orb_frame_ratio(const aim_wfn *wfn, const double com[3], const double R[9], const int32_t *atom_perm,
                                  double field_tol)
{
    double worst = 0.0;
    const double *Rm = R;
    if (wfn->nuclear_vel && atom_perm) {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            const int32_t b = atom_perm[a];
            const double *va = wfn->nuclear_vel + 3 * a, *vb = wfn->nuclear_vel + 3 * b;
            double Rv[3];
            for (int i = 0; i < 3; ++i) Rv[i] = Rm[3 * i] * va[0] + Rm[3 * i + 1] * va[1] + Rm[3 * i + 2] * va[2];
            const double d = sqrt((Rv[0] - vb[0]) * (Rv[0] - vb[0]) + (Rv[1] - vb[1]) * (Rv[1] - vb[1]) +
                                  (Rv[2] - vb[2]) * (Rv[2] - vb[2]));
            const double nv = sqrt(va[0] * va[0] + va[1] * va[1] + va[2] * va[2]);
            const double r = d / (field_tol * (1.0 + nv));
            if (!(r <= worst)) worst = r;
        }
    }
    if (wfn->em_has_vec_potential) {
        const double *A = wfn->em_vec_potential;
        double RA[3];
        for (int i = 0; i < 3; ++i) RA[i] = Rm[3 * i] * A[0] + Rm[3 * i + 1] * A[1] + Rm[3 * i + 2] * A[2];
        const double d = sqrt((RA[0] - A[0]) * (RA[0] - A[0]) + (RA[1] - A[1]) * (RA[1] - A[1]) + (RA[2] - A[2]) * (RA[2] - A[2]));
        const double nA = sqrt(A[0] * A[0] + A[1] * A[1] + A[2] * A[2]);
        const double r = d / (field_tol * (1.0 + nA));
        if (!(r <= worst)) worst = r;
    }
    const double nb = sqrt(wfn->ext_bfield[0] * wfn->ext_bfield[0] + wfn->ext_bfield[1] * wfn->ext_bfield[1] +
                           wfn->ext_bfield[2] * wfn->ext_bfield[2]);
    if (wfn->em_has_gauge_origin && !wfn->em_london_giao && nb > 1e-12) {
        const double g0[3] = {wfn->em_gauge_origin[0] - com[0], wfn->em_gauge_origin[1] - com[1], wfn->em_gauge_origin[2] - com[2]};
        double Rg[3];
        for (int i = 0; i < 3; ++i) Rg[i] = Rm[3 * i] * g0[0] + Rm[3 * i + 1] * g0[1] + Rm[3 * i + 2] * g0[2];
        const double d = sqrt((Rg[0] - g0[0]) * (Rg[0] - g0[0]) + (Rg[1] - g0[1]) * (Rg[1] - g0[1]) + (Rg[2] - g0[2]) * (Rg[2] - g0[2]));
        const double ng = sqrt(g0[0] * g0[0] + g0[1] * g0[1] + g0[2] * g0[2]);
        const double r = d / (field_tol * (1.0 + ng));
        if (!(r <= worst)) worst = r;
    }
    return worst;
}

static void sym_orb_axis_angle(const double axis[3], double angle, double R[9])
{
    const double c = cos(angle), s = sin(angle), C = 1.0 - c;
    const double x = axis[0], y = axis[1], z = axis[2];
    R[0] = c + x * x * C;     R[1] = x * y * C - z * s; R[2] = x * z * C + y * s;
    R[3] = y * x * C + z * s; R[4] = c + y * y * C;     R[5] = y * z * C - x * s;
    R[6] = z * x * C - y * s; R[7] = z * y * C + x * s; R[8] = c + z * z * C;
}

/* The certificate of the operations of the nuclear frame by the orbitals of the state: for each operation of `found`
 * the residual of its matrix U on the occupied space against the state tolerance, and the declared fields against the
 * field tolerance. AIM_OK: reports[k] says which operations the orbitals certify, each with its residuals.
 * AIM_ERR_UNSUPPORTED (why says what): there is no orbital proof for this state and the caller keeps the sampling
 * certificate. */
AIM_INTERNAL int32_t aim_sym_certify_wfn_orbital(
    const aim_wfn *wfn, double geom_tol, double field_tol, double density_tol,
    aim_sym_group *found_out, aim_sym_op_report *reports, char *why, size_t why_cap)
{
    if (!found_out) return AIM_ERR_ARG;
    memset(found_out, 0, sizeof(*found_out));
    if (!wfn || !reports) return AIM_ERR_ARG;
#ifdef FE_TONEAREST
    if (fegetround() != FE_TONEAREST) {
        sym_orb_why(why, why_cap, "the rounding mode is not to-nearest");
        return AIM_ERR_UNSUPPORTED;
    }
#endif
    aim_sym_orbital *o = NULL;
    int32_t rc = aim_sym_orbital_create(wfn, &o, why, why_cap);
    if (rc != AIM_OK) return rc == AIM_ERR_NOMEM ? rc : AIM_ERR_UNSUPPORTED;
    if (!(aim_sym_orbital_baseline(o) <= density_tol)) {
        char msg[160];
        snprintf(msg, sizeof(msg), "the occupied orbitals are orthonormal only to %.1e", aim_sym_orbital_baseline(o));
        sym_orb_why(why, why_cap, msg);
        aim_sym_orbital_destroy(o);
        return AIM_ERR_UNSUPPORTED;
    }
    rc = aim_sym_detect_atoms(wfn->atomic_Z, NULL, wfn->ext_efield, wfn->ext_bfield, wfn->n_atoms, wfn->atom_xyz,
                              geom_tol, field_tol, found_out);
    if (rc != AIM_OK) { aim_sym_orbital_destroy(o); return rc; }
    const int32_t n_found = found_out->n_ops;
    for (int32_t k = 0; k < n_found; ++k) {
        memset(&reports[k], 0, sizeof(reports[k]));
        reports[k].found_index = k;
        reports[k].kept = (k == 0);
        reports[k].worst_obs = AIM_SYM_OBS_UNITARY;
        aim_sym_op_label(&found_out->ops[k], reports[k].name, sizeof(reports[k].name));
    }
    const size_t nno = (size_t)aim_sym_orbital_count(o);
    double *U = (double *)malloc(nno * nno * sizeof(double));
    if (!U) { aim_sym_orbital_destroy(o); aim_sym_group_free(found_out); return AIM_ERR_NOMEM; }
    int32_t out_rc = AIM_OK;
    for (int32_t k = 1; k < n_found && out_rc == AIM_OK; ++k) {
        aim_sym_orbital_report r;
        rc = aim_sym_orbital_op_matrix(o, found_out, k, U, &r, NULL, 0, NULL);
        if (rc == AIM_ERR_UNSUPPORTED) {
            char msg[200];
            snprintf(msg, sizeof(msg), "the basis is not mapped onto itself by %s (best fit of the image shells %.1e)",
                     reports[k].name, r.res_closure);
            sym_orb_why(why, why_cap, msg);
            out_rc = AIM_ERR_UNSUPPORTED;
            break;
        }
        if (rc != AIM_OK) { out_rc = rc; break; }
        const double frame = sym_orb_frame_ratio(wfn, found_out->com, found_out->ops[k].R, found_out->ops[k].atom_perm, field_tol);
        const double ru = r.res_leak / density_tol, ro = r.res_occupation / density_tol;
        double ratio = ru;
        int32_t obs = AIM_SYM_OBS_UNITARY;
        if (ro > ratio) { ratio = ro; obs = AIM_SYM_OBS_OCCUPATION; }
        if (frame > ratio) { ratio = frame; obs = AIM_SYM_OBS_FRAME; }
        if (!isfinite(ratio)) ratio = INFINITY;
        reports[k].res_leak = r.res_leak;
        reports[k].res_unitary = r.res_unitary;
        reports[k].res_occupation = r.res_occupation;
        reports[k].res_closure = r.res_closure;
        reports[k].ratio = ratio;
        reports[k].worst_obs = obs;
        reports[k].kept = (ratio <= 1.0);
        reports[k].near_miss = (ratio > 1.0 && ratio <= 1e3);
    }
    /* the continuous axial group of a linear molecule: an irrational rotation about the axis */
    if (out_rc == AIM_OK && found_out->is_linear && found_out->is_axial_exact) {
        double Rirr[9];
        sym_orb_axis_angle(found_out->linear_dir, 0.731829405193728, Rirr);
        const double zero[3] = {0.0, 0.0, 0.0};
        aim_sym_orbital_report r;
        int32_t *perm = (int32_t *)malloc((size_t)(wfn->n_atoms > 0 ? wfn->n_atoms : 1) * sizeof(int32_t));
        if (!perm) {
            out_rc = AIM_ERR_NOMEM;
        } else {
            for (int32_t a = 0; a < wfn->n_atoms; ++a) perm[a] = a;
            rc = aim_sym_orbital_matrix(o, Rirr, found_out->com, zero, geom_tol > 0.0 ? 10.0 * geom_tol : 1e-6, U, &r,
                                        NULL, 0, NULL);
            double Re[3], Rb[3];
            for (int i = 0; i < 3; ++i) {
                Re[i] = Rirr[3 * i] * wfn->ext_efield[0] + Rirr[3 * i + 1] * wfn->ext_efield[1] + Rirr[3 * i + 2] * wfn->ext_efield[2];
                Rb[i] = Rirr[3 * i] * wfn->ext_bfield[0] + Rirr[3 * i + 1] * wfn->ext_bfield[1] + Rirr[3 * i + 2] * wfn->ext_bfield[2];
            }
            const double de = sqrt((Re[0] - wfn->ext_efield[0]) * (Re[0] - wfn->ext_efield[0]) +
                                   (Re[1] - wfn->ext_efield[1]) * (Re[1] - wfn->ext_efield[1]) +
                                   (Re[2] - wfn->ext_efield[2]) * (Re[2] - wfn->ext_efield[2]));
            const double db = sqrt((Rb[0] - wfn->ext_bfield[0]) * (Rb[0] - wfn->ext_bfield[0]) +
                                   (Rb[1] - wfn->ext_bfield[1]) * (Rb[1] - wfn->ext_bfield[1]) +
                                   (Rb[2] - wfn->ext_bfield[2]) * (Rb[2] - wfn->ext_bfield[2]));
            const double ne = sqrt(wfn->ext_efield[0] * wfn->ext_efield[0] + wfn->ext_efield[1] * wfn->ext_efield[1] +
                                   wfn->ext_efield[2] * wfn->ext_efield[2]);
            const double nb = sqrt(wfn->ext_bfield[0] * wfn->ext_bfield[0] + wfn->ext_bfield[1] * wfn->ext_bfield[1] +
                                   wfn->ext_bfield[2] * wfn->ext_bfield[2]);
            if (rc != AIM_OK || de > field_tol * (1.0 + ne) || db > field_tol * (1.0 + nb) ||
                !(sym_orb_frame_ratio(wfn, found_out->com, Rirr, perm, field_tol) <= 1.0) ||
                !(r.res_leak <= density_tol) || !(r.res_occupation <= density_tol)) {
                found_out->is_axial_exact = 0;
            }
            free(perm);
        }
    }
    free(U);
    aim_sym_orbital_destroy(o);
    if (out_rc != AIM_OK) { aim_sym_group_free(found_out); return out_rc; }
    return AIM_OK;
}
