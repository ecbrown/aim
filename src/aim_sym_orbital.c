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
#include "aim_sym_axial.h"
#include "aim_sym_double_group.h"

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

/* Differentiate p(R^T x) analytically at theta=0 for an on-axis
 * Gaussian. The generator maps x to y about z. The translated radial
 * factor is invariant since R fixes the centre. */
static void sym_orb_cart_generator(int32_t l, const double u[3], double *D)
{
    const double K[9] = {0.0, -u[2], u[1], u[2], 0.0, -u[0], -u[1], u[0], 0.0};
    const int32_t n = sym_orb_ncart(l);
    memset(D, 0, (size_t)n * (size_t)n * sizeof(double));
    for (int32_t c = 0; c < n; ++c) {
        int32_t e[3];
        sym_orb_cexp(l, c, e);
        for (int i = 0; i < 3; ++i) {
            const int32_t k = e[i];
            if (!k) continue;
            --e[i];
            for (int j = 0; j < 3; ++j) {
                ++e[j];
                D[(size_t)sym_orb_cidx(l, e) * (size_t)n + (size_t)c] += k * K[3 * j + i];
                --e[j];
            }
            ++e[i];
        }
    }
}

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
                                    double match_tol, const double *derivative_axis, sym_orb_blocks *B)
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
            if (derivative_axis) sym_orb_cart_generator(a->l, derivative_axis, dl[a->l]);
            else sym_orb_cart_rot(a->l, R, dl[a->l]);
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

AIM_INTERNAL int32_t aim_sym_axial_ao_matrix(
    const aim_wfn *w, const double R[9], const double pivot[3], const double *derivative_axis,
    double match_tol, double *T, double *closure)
{
    if (!w || !R || !pivot || !T || !closure || w->nao <= 0 || !(match_tol > 0.0)) return AIM_ERR_ARG;
    if ((size_t)w->nao > SIZE_MAX / sizeof(double) / (size_t)w->nao) return AIM_ERR_RANGE;
    aim_sym_orbital o = {0};
    sym_orb_blocks blocks = {0};
    const double zero[3] = {0.0, 0.0, 0.0};
    int32_t rc = sym_orb_shells_build(w, &o.sh, &o.n_shell);
    if (rc == AIM_OK) rc = sym_orb_blocks_build(&o, R, pivot, zero, match_tol, derivative_axis, &blocks);
    *closure = blocks.closure;
    if (rc == AIM_OK) {
        memset(T, 0, (size_t)w->nao * (size_t)w->nao * sizeof(double));
        for (int32_t s = 0; s < o.n_shell; ++s) {
            const sym_orb_shell *a = &o.sh[s], *b = &o.sh[blocks.tgt[s]];
            const double *t = blocks.blk + blocks.off[s];
            for (int32_t i = 0; i < b->nfunc; ++i)
                for (int32_t j = 0; j < a->nfunc; ++j)
                    T[(size_t)b->ao[i] * (size_t)w->nao + (size_t)a->ao[j]] =
                        t[(size_t)i * (size_t)a->nfunc + (size_t)j];
        }
    }
    sym_orb_blocks_free(&blocks);
    sym_orb_shells_free(o.sh, o.n_shell);
    return rc;
}

/* out[i] = T in[i] for n_rows vectors of length nao in the basis of shells sh */
static void sym_orb_blocks_apply_rows(const sym_orb_shell *sh, int32_t n_shell, int32_t nao, const sym_orb_blocks *B,
                                      int32_t n_rows, const double *in, double *out)
{
    memset(out, 0, (size_t)n_rows * (size_t)nao * sizeof(double));
    for (int32_t i = 0; i < n_rows; ++i) {
        const double *c = in + (size_t)i * (size_t)nao;
        double *cp = out + (size_t)i * (size_t)nao;
        for (int32_t s = 0; s < n_shell; ++s) {
            const sym_orb_shell *a = &sh[s], *b = &sh[B->tgt[s]];
            const double *T = B->blk + B->off[s];
            for (int32_t fp = 0; fp < b->nfunc; ++fp) {
                double v = 0.0;
                for (int32_t f = 0; f < a->nfunc; ++f) v += T[(size_t)fp * (size_t)a->nfunc + (size_t)f] * c[a->ao[f]];
                cp[b->ao[fp]] += v;
            }
        }
    }
}

/* Cp[i] = T c_i for every orbital i */
static void sym_orb_blocks_apply(const aim_sym_orbital *o, const sym_orb_blocks *B, double *Cp)
{
    sym_orb_blocks_apply_rows(o->sh, o->n_shell, o->nao, B, o->n_no, o->wfn->no_C, Cp);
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
    if (aim_wfn_london_active(wfn)) { sym_orb_why(why, why_cap, "complex orbitals"); return AIM_ERR_UNSUPPORTED; }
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
    int32_t rc = sym_orb_blocks_build(o, R, com, t, match_tol, NULL, &B);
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
    /* the nuclear Gaussian exponents are the per-atom label that an operation must preserve, as in aim_sym_certify_wfn */
    rc = aim_sym_detect_atoms(wfn->atomic_Z, wfn->nuclear_zeta, wfn->ext_efield, wfn->ext_bfield, wfn->n_atoms, wfn->atom_xyz,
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


/* ---------------------------------------------------------------------------------------------------------------
 * spinors: the SU(2) lift of an operation, the sign table of the double group, and the representation matrix of an
 * operation on the Kramers spinors of a four-component state
 *
 * A spinor psi = (L_alpha, L_beta; S_alpha, S_beta) goes to (g psi)(r) = Lambda(g) psi(g^-1 r) with
 * Lambda(g) = diag(u, s u): u in SU(2) is the lift of the proper part R_p = det(R) R of the operation (active rotation,
 * u = exp(-i theta n.sigma / 2)), and s = det(R), so that the inversion is the parity beta = diag(1, 1, -1, -1) on the
 * four components and a mirror is that parity times a rotation by pi. The lift is defined up to a sign, the two elements of
 * the double group over the operation; the sign table says how the chosen lifts multiply.
 * ------------------------------------------------------------------------------------------------------------ */

/* The unit quaternion (w, x, y, z) of the proper part of the operation, u = w - i (x sx + y sy + z sz), with w >= 0 and,
 * for a rotation by pi (w = 0), the first non-zero component of the axis positive: a fixed choice of one of the two lifts. */
AIM_INTERNAL void aim_sym_spinor_quaternion(const aim_sym_op *op, double q[4])
{
    const double det = op->det < 0.0 ? -1.0 : 1.0;
    double R[9];
    for (int i = 0; i < 9; ++i) R[i] = det * op->R[i];
    const double tr = R[0] + R[4] + R[8];
    double w, x, y, z;
    if (tr >= R[0] && tr >= R[4] && tr >= R[8]) {
        w = 0.5 * sqrt(fmax(1.0 + tr, 0.0));
        const double f = 0.25 / w;
        x = (R[7] - R[5]) * f; y = (R[2] - R[6]) * f; z = (R[3] - R[1]) * f;
    } else if (R[0] >= R[4] && R[0] >= R[8]) {
        x = 0.5 * sqrt(fmax(1.0 + R[0] - R[4] - R[8], 0.0));
        const double f = 0.25 / x;
        w = (R[7] - R[5]) * f; y = (R[1] + R[3]) * f; z = (R[2] + R[6]) * f;
    } else if (R[4] >= R[8]) {
        y = 0.5 * sqrt(fmax(1.0 - R[0] + R[4] - R[8], 0.0));
        const double f = 0.25 / y;
        w = (R[2] - R[6]) * f; x = (R[1] + R[3]) * f; z = (R[5] + R[7]) * f;
    } else {
        z = 0.5 * sqrt(fmax(1.0 - R[0] - R[4] + R[8], 0.0));
        const double f = 0.25 / z;
        w = (R[3] - R[1]) * f; x = (R[2] + R[6]) * f; y = (R[5] + R[7]) * f;
    }
    const double n = sqrt(w * w + x * x + y * y + z * z);
    q[0] = w / n; q[1] = x / n; q[2] = y / n; q[3] = z / n;
    int neg = q[0] < -1e-12;
    if (!neg && fabs(q[0]) <= 1e-12) {
        for (int i = 1; i < 4 && !neg; ++i) {
            if (fabs(q[i]) > 1e-12) { neg = q[i] < 0.0; break; }
        }
    }
    if (neg) { q[0] = -q[0]; q[1] = -q[1]; q[2] = -q[2]; q[3] = -q[3]; }
}

/* u as a row-major 2 x 2 complex matrix: ur[2 i + j] + i ui[2 i + j] */
AIM_INTERNAL void aim_sym_spinor_matrix(const double q[4], double ur[4], double ui[4])
{
    ur[0] = q[0];  ui[0] = -q[3];   /* w - i z */
    ur[1] = -q[2]; ui[1] = -q[1];   /* -y - i x */
    ur[2] = q[2];  ui[2] = -q[1];   /* y - i x */
    ur[3] = q[0];  ui[3] = q[3];    /* w + i z */
}

/* ---- the Kramers spinors of a four-component state ---- */

struct aim_sym_spinor {
    const aim_wfx_4c_density *d;
    int32_t  m, n[2];            /* active spinors; primitives of the large (0) and small (1) basis */
    aim_sym_orbital bas[2];      /* the shells of each basis (sh, n_shell, nao): the other members are not used */
    aim_prim_term *terms[2];     /* the primitives of each basis in the order of the coefficients below */
    double  *S[2];               /* [n * n] primitive overlaps */
    double  *Cre[2], *Cim[2];    /* [(sigma * m + p) * n + mu]: the spinor p, spin component sigma, over the primitives */
    double  *Dre, *Dim;          /* [m * m]: the operator matrix of the 1-RDM, D^T, over the active spinors */
    double  *scale;              /* [m] the weight of each spinor in the density, sqrt(row norm of D over its largest) */
    double   baseline;
};

/* a wavefunction that is only a list of primitive functions (one per orbital), for the overlap integrals and the shells of one
 * component basis of a four-component state */
static void sym_spinor_basis_shim(const aim_wfx_4c_density *d, const aim_prim_term *terms, int32_t n, const int32_t *off, aim_wfn *w)
{
    memset(w, 0, sizeof(*w));
    w->n_atoms = d->n_atoms;
    w->atomic_Z = d->atomic_Z;
    w->atom_xyz = d->atom_xyz;
    w->nao = n;
    w->ao_term_off = (int32_t *)off;
    w->terms = (aim_prim_term *)terms;
}

AIM_INTERNAL void aim_sym_spinor_destroy(aim_sym_spinor *sp)
{
    if (!sp) return;
    for (int x = 0; x < 2; ++x) {
        sym_orb_shells_free(sp->bas[x].sh, sp->bas[x].n_shell);
        free(sp->terms[x]); free(sp->S[x]); free(sp->Cre[x]); free(sp->Cim[x]);
    }
    free(sp->Dre); free(sp->Dim); free(sp->scale);
    free(sp);
}

static int32_t sym_spinor_matrix(const aim_sym_spinor *sp, const double R[9], const double com[3], const double t[3],
                                 double match_tol, const double q[4], double det, double *Ure, double *Uim,
                                 aim_sym_spinor_report *rep, const double *derivative_axis);

static int32_t sym_spinor_basis_create(const aim_wfx_4c_density *d, aim_sym_spinor **out, char *why, size_t why_cap)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (why && why_cap > 0) why[0] = '\0';
    if (!d) return AIM_ERR_ARG;
    if (d->n_prim_l <= 0 || d->n_prim_s < 0 || !d->terms || !d->prim_comp_base || !d->nz_c_off || !d->nz_c_ai || !d->nz_c_re ||
        !d->nz_c_im || d->n_active_spinors <= 0 || d->n_prims < d->n_prim_l ||
        d->n_prims - d->n_prim_l != d->n_prim_s) {
        sym_orb_why(why, why_cap, "the spinor coefficients are not available");
        return AIM_ERR_UNSUPPORTED;
    }
    if (d->n_prim_l > 6000 || d->n_prim_s > 6000 || d->n_active_spinors > 4000) {
        sym_orb_why(why, why_cap, "the basis is too large for the dense overlap");
        return AIM_ERR_UNSUPPORTED;
    }
    aim_sym_spinor *sp = (aim_sym_spinor *)calloc(1u, sizeof(*sp));
    if (!sp) return AIM_ERR_NOMEM;
    sp->d = d;
    sp->m = d->n_active_spinors;
    sp->n[0] = d->n_prim_l;
    sp->n[1] = d->n_prim_s;
    const size_t m = (size_t)sp->m;
    int32_t rc = AIM_OK;
    int32_t *off = (int32_t *)malloc(((size_t)(d->n_prim_l > d->n_prim_s ? d->n_prim_l : d->n_prim_s) + 1u) * sizeof(int32_t));
    if (!off) { aim_sym_spinor_destroy(sp); return AIM_ERR_NOMEM; }
    for (int32_t i = 0; i <= (d->n_prim_l > d->n_prim_s ? d->n_prim_l : d->n_prim_s); ++i) off[i] = i;
    for (int x = 0; x < 2 && rc == AIM_OK; ++x) { /* a two-component state has no small basis (n[1] = 0) */
        const size_t n = (size_t)sp->n[x];
        if (n == 0) continue;
        sp->terms[x] = (aim_prim_term *)malloc(n * sizeof(aim_prim_term));
        sp->S[x] = (double *)malloc(n * n * sizeof(double));
        sp->Cre[x] = (double *)calloc(2u * m * n, sizeof(double));
        sp->Cim[x] = (double *)calloc(2u * m * n, sizeof(double));
        if (!sp->terms[x] || !sp->S[x] || !sp->Cre[x] || !sp->Cim[x]) rc = AIM_ERR_NOMEM;
    }
    /* the loader sorts the primitives of the two components together (centre, exponent); the coefficients of the spinors on
     * the sorted primitives are the sparse channels nz_c_* (channel 2 mu + spin) */
    int32_t cnt[2] = {0, 0};
    for (int32_t mu = 0; mu < d->n_prims && rc == AIM_OK; ++mu) {
        const int x = d->prim_comp_base[mu] == 2 ? 1 : 0;
        if (cnt[x] >= sp->n[x]) { rc = AIM_ERR_UNSUPPORTED; break; }
        const int32_t i = cnt[x]++;
        sp->terms[x][i] = d->terms[mu];
        for (int sg = 0; sg < 2; ++sg) {
            const size_t ch = (size_t)mu * 2u + (size_t)sg;
            for (size_t k = d->nz_c_off[ch]; k < d->nz_c_off[ch + 1u]; ++k) {
                const size_t a = (size_t)d->nz_c_ai[k];
                if (a >= m) { rc = AIM_ERR_UNSUPPORTED; break; }
                sp->Cre[x][((size_t)sg * m + a) * (size_t)sp->n[x] + (size_t)i] = d->nz_c_re[k];
                sp->Cim[x][((size_t)sg * m + a) * (size_t)sp->n[x] + (size_t)i] = d->nz_c_im[k];
            }
        }
    }
    if (rc == AIM_OK && (cnt[0] != sp->n[0] || cnt[1] != sp->n[1])) rc = AIM_ERR_UNSUPPORTED;
    for (int x = 0; x < 2 && rc == AIM_OK; ++x) {
        aim_wfn shim;
        if (sp->n[x] == 0) continue;
        sym_spinor_basis_shim(d, sp->terms[x], sp->n[x], off, &shim);
        sp->bas[x].nao = sp->n[x];
        rc = sym_orb_shells_build(&shim, &sp->bas[x].sh, &sp->bas[x].n_shell);
        if (rc == AIM_ERR_UNSUPPORTED) sym_orb_why(why, why_cap, "the primitives are not on complete shells");
        if (rc == AIM_OK) {
            rc = aim_md_int1e(&shim, sp->S[x], NULL, NULL);
            if (rc != AIM_OK && rc != AIM_ERR_NOMEM) { sym_orb_why(why, why_cap, "the overlap integrals are not available"); rc = AIM_ERR_UNSUPPORTED; }
        }
    }
    free(off);
    if (rc != AIM_OK) { aim_sym_spinor_destroy(sp); return rc == AIM_ERR_NOMEM ? rc : AIM_ERR_UNSUPPORTED; }
    *out = sp;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sym_spinor_create(const aim_wfx_4c_density *d, aim_sym_spinor **out, char *why, size_t why_cap)
{
    if (!out) return AIM_ERR_ARG;
    *out = NULL;
    if (why && why_cap > 0) why[0] = '\0';
    if (!d) return AIM_ERR_ARG;
    if (!d->d_re || !d->d_im || !d->active_spinors) {
        sym_orb_why(why, why_cap, "the spinor coefficients or the 1-RDM are not available");
        return AIM_ERR_UNSUPPORTED;
    }
    if (d->has_active_2rdm && !d->fixed_number_zero_pair) {
        sym_orb_why(why, why_cap, "the correlated pair density of the four-component state");
        return AIM_ERR_UNSUPPORTED;
    }
    aim_sym_spinor *sp = NULL;
    int32_t rc = sym_spinor_basis_create(d, &sp, why, why_cap);
    if (rc != AIM_OK) return rc;
    const size_t m = (size_t)sp->m;
    sp->Dre = (double *)malloc(m * m * sizeof(double));
    sp->Dim = (double *)malloc(m * m * sizeof(double));
    sp->scale = (double *)malloc(m * sizeof(double));
    if (!sp->Dre || !sp->Dim || !sp->scale) { aim_sym_spinor_destroy(sp); return AIM_ERR_NOMEM; }
    const size_t ns = (size_t)d->n_spinors;
    double wmax = 0.0;
    for (size_t a = 0; a < m; ++a) {
        const size_t p = (size_t)d->active_spinors[a];
        double row = 0.0;
        for (size_t b = 0; b < m; ++b) {
            const size_t q = (size_t)d->active_spinors[b];
            /* the density is sum_pq D_pq psi_p^+ psi_q: the operator matrix on the spinors is the transpose */
            sp->Dre[b * m + a] = d->d_re[p * ns + q];
            sp->Dim[b * m + a] = d->d_im[p * ns + q];
            row += d->d_re[p * ns + q] * d->d_re[p * ns + q] + d->d_im[p * ns + q] * d->d_im[p * ns + q];
        }
        sp->scale[a] = sqrt(row);
        if (sp->scale[a] > wmax) wmax = sp->scale[a];
    }
    if (!(wmax > 0.0)) { sym_orb_why(why, why_cap, "the 1-RDM is zero"); aim_sym_spinor_destroy(sp); return AIM_ERR_UNSUPPORTED; }
    for (size_t a = 0; a < m; ++a) sp->scale[a] = sqrt(sp->scale[a] / wmax);
    /* the identity: how far the active spinors are from orthonormal */
    {
        const double I3[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, zero[3] = {0, 0, 0}, q1[4] = {1, 0, 0, 0};
        aim_sym_spinor_report r;
        double *Ur = (double *)malloc(m * m * sizeof(double)), *Ui = (double *)malloc(m * m * sizeof(double));
        if (!Ur || !Ui) { free(Ur); free(Ui); aim_sym_spinor_destroy(sp); return AIM_ERR_NOMEM; }
        rc = sym_spinor_matrix(sp, I3, zero, zero, 1e-6, q1, 1.0, Ur, Ui, &r, NULL);
        free(Ur); free(Ui);
        if (rc != AIM_OK) { aim_sym_spinor_destroy(sp); return rc; }
        sp->baseline = r.res_leak > r.res_occupation ? r.res_leak : r.res_occupation;
    }
    *out = sp;
    return AIM_OK;
}

static int32_t sym_spinor_matrix(const aim_sym_spinor *sp, const double R[9], const double com[3], const double t[3],
                                 double match_tol, const double q[4], double det, double *Ure, double *Uim,
                                 aim_sym_spinor_report *rep, const double *derivative_axis)
{
    memset(rep, 0, sizeof(*rep));
    const int32_t m = sp->m;
    const size_t mm = (size_t)m * (size_t)m;
    double ur[4], ui[4];
    aim_sym_spinor_matrix(q, ur, ui);
    memset(Ure, 0, mm * sizeof(double));
    memset(Uim, 0, mm * sizeof(double));
    double *Bre[2] = {NULL, NULL}, *Bim[2] = {NULL, NULL};
    double *TCre = NULL, *TCim = NULL;
    int32_t rc = AIM_OK;
    sym_orb_blocks Bl[2];
    memset(Bl, 0, sizeof(Bl));
    for (int x = 0; x < 2 && rc == AIM_OK; ++x) {
        const size_t n = (size_t)sp->n[x];
        if (n == 0) continue;
        rc = sym_orb_blocks_build(&sp->bas[x], R, com, t, match_tol, derivative_axis, &Bl[x]);
        if (Bl[x].closure > rep->res_closure) rep->res_closure = Bl[x].closure;
        if (rc != AIM_OK) break;
        TCre = (double *)malloc(2u * (size_t)m * n * sizeof(double));
        TCim = (double *)malloc(2u * (size_t)m * n * sizeof(double));
        Bre[x] = (double *)malloc(2u * (size_t)m * n * sizeof(double));
        Bim[x] = (double *)malloc(2u * (size_t)m * n * sizeof(double));
        if (!TCre || !TCim || !Bre[x] || !Bim[x]) { rc = AIM_ERR_NOMEM; break; }
        sym_orb_blocks_apply_rows(sp->bas[x].sh, sp->bas[x].n_shell, sp->n[x], &Bl[x], 2 * m, sp->Cre[x], TCre);
        sym_orb_blocks_apply_rows(sp->bas[x].sh, sp->bas[x].n_shell, sp->n[x], &Bl[x], 2 * m, sp->Cim[x], TCim);
        /* the spin: C'_sigma' = (det for the small component) sum_sigma u_sigma'sigma T C_sigma */
        const double sf = x == 0 ? 1.0 : det;
        for (int sp2 = 0; sp2 < 2; ++sp2) {
            for (size_t a = 0; a < (size_t)m; ++a) {
                const size_t row = (size_t)sp2 * (size_t)m + a;
                for (size_t mu = 0; mu < n; ++mu) {
                    /* At theta=0 the derivative is T' C + u' C.
                     * For a finite operation use the product u T C. */
                    double re = derivative_axis ? TCre[row * n + mu] : 0.0;
                    double im = derivative_axis ? TCim[row * n + mu] : 0.0;
                    for (int sg = 0; sg < 2; ++sg) {
                        const size_t src = ((size_t)sg * (size_t)m + a) * n + mu;
                        const double cr = derivative_axis ? sp->Cre[x][src] : TCre[src];
                        const double ci = derivative_axis ? sp->Cim[x][src] : TCim[src];
                        re += ur[2 * sp2 + sg] * cr - ui[2 * sp2 + sg] * ci;
                        im += ur[2 * sp2 + sg] * ci + ui[2 * sp2 + sg] * cr;
                    }
                    Bre[x][row * n + mu] = sf * re;
                    Bim[x][row * n + mu] = sf * im;
                }
            }
        }
        free(TCre); free(TCim);
        TCre = TCim = NULL;
    }
    free(TCre); free(TCim);
    if (rc != AIM_OK) {
        for (int x = 0; x < 2; ++x) { free(Bre[x]); free(Bim[x]); sym_orb_blocks_free(&Bl[x]); }
        rep->closed = 0;
        return rc;
    }
    rep->closed = 1;
    /* U_pq = sum_x sum_sigma conj(C_p)^T S B_q */
    for (int x = 0; x < 2 && rc == AIM_OK; ++x) {
        const int32_t n = sp->n[x];
        if (n == 0) continue;
        const size_t mn = (size_t)m * (size_t)n;
        double *SBR = (double *)malloc(mn * sizeof(double)), *SBI = (double *)malloc(mn * sizeof(double));
        if (!SBR || !SBI) { free(SBR); free(SBI); rc = AIM_ERR_NOMEM; break; }
        for (int sg = 0; sg < 2 && rc == AIM_OK; ++sg) {
            const double *AR = sp->Cre[x] + (size_t)sg * mn, *AI = sp->Cim[x] + (size_t)sg * mn;
            const double *BR = Bre[x] + (size_t)sg * mn, *BI = Bim[x] + (size_t)sg * mn;
            rc = aim_dgemm(0, 0, m, n, n, 1.0, BR, sp->S[x], 0.0, SBR);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, n, n, 1.0, BI, sp->S[x], 0.0, SBI);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, n, 1.0, AR, SBR, 1.0, Ure);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, n, 1.0, AI, SBI, 1.0, Ure);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, n, 1.0, AR, SBI, 1.0, Uim);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, n, -1.0, AI, SBR, 1.0, Uim);
        }
        free(SBR); free(SBI);
    }
    /* the leakage: L = B - U^T C, G = L^+ S L, the sine of the largest principal angle is sqrt(lambda_max(G)) */
    double *Gre = (double *)calloc(mm, sizeof(double)), *Gim = (double *)calloc(mm, sizeof(double));
    if (!Gre || !Gim) rc = AIM_ERR_NOMEM;
    for (int x = 0; x < 2 && rc == AIM_OK; ++x) {
        const int32_t n = sp->n[x];
        if (n == 0) continue;
        const size_t mn = (size_t)m * (size_t)n;
        double *LR = (double *)malloc(mn * sizeof(double)), *LI = (double *)malloc(mn * sizeof(double));
        double *SLR = (double *)malloc(mn * sizeof(double)), *SLI = (double *)malloc(mn * sizeof(double));
        if (!LR || !LI || !SLR || !SLI) { free(LR); free(LI); free(SLR); free(SLI); rc = AIM_ERR_NOMEM; break; }
        for (int sg = 0; sg < 2 && rc == AIM_OK; ++sg) {
            const double *AR = sp->Cre[x] + (size_t)sg * mn, *AI = sp->Cim[x] + (size_t)sg * mn;
            memcpy(LR, Bre[x] + (size_t)sg * mn, mn * sizeof(double));
            memcpy(LI, Bim[x] + (size_t)sg * mn, mn * sizeof(double));
            rc = aim_dgemm(1, 0, m, n, m, -1.0, Ure, AR, 1.0, LR);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, n, m, 1.0, Uim, AI, 1.0, LR);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, n, m, -1.0, Ure, AI, 1.0, LI);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, n, m, -1.0, Uim, AR, 1.0, LI);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, n, n, 1.0, LR, sp->S[x], 0.0, SLR);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, n, n, 1.0, LI, sp->S[x], 0.0, SLI);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, n, 1.0, LR, SLR, 1.0, Gre);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, n, 1.0, LI, SLI, 1.0, Gre);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, n, 1.0, LR, SLI, 1.0, Gim);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, n, -1.0, LI, SLR, 1.0, Gim);
        }
        free(LR); free(LI); free(SLR); free(SLI);
    }
    if (rc == AIM_OK) {
        for (int32_t a = 0; a < m; ++a)
            for (int32_t b = 0; b < m; ++b) {
                const double sc = sp->scale ? sp->scale[a] * sp->scale[b] : 1.0;
                Gre[(size_t)a * (size_t)m + (size_t)b] *= sc;
                Gim[(size_t)a * (size_t)m + (size_t)b] *= sc;
            }
        double *ev = (double *)malloc((size_t)m * sizeof(double));
        double *Vr = (double *)malloc(mm * sizeof(double)), *Vi = (double *)malloc(mm * sizeof(double));
        if (!ev || !Vr || !Vi) rc = AIM_ERR_NOMEM;
        else rc = aim_hermitian_eig(m, Gre, Gim, ev, Vr, Vi);
        if (rc == AIM_OK) {
            const double lmax = ev[m - 1];
            rep->res_leak = (lmax > 0.0 && isfinite(lmax)) ? sqrt(lmax) : (isfinite(lmax) ? 0.0 : INFINITY);
        }
        free(ev); free(Vr); free(Vi);
    }
    free(Gre); free(Gim);
    /* U^+ U - 1 (second order) and the commutator of U with the operator matrix of the 1-RDM */
    if (rc == AIM_OK && sp->Dre && !derivative_axis) {
        double *Pr = (double *)malloc(mm * sizeof(double)), *Pi = (double *)malloc(mm * sizeof(double));
        double *Zr = (double *)malloc(mm * sizeof(double)), *Zi = (double *)malloc(mm * sizeof(double));
        if (!Pr || !Pi || !Zr || !Zi) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            rc = aim_dgemm(1, 0, m, m, m, 1.0, Ure, Ure, 0.0, Pr);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, m, 1.0, Uim, Uim, 1.0, Pr);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, m, 1.0, Ure, Uim, 0.0, Pi);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, m, m, m, -1.0, Uim, Ure, 1.0, Pi);
            double w = 0.0;
            for (int32_t a = 0; a < m; ++a)
                for (int32_t b = 0; b < m; ++b) {
                    const size_t ab = (size_t)a * (size_t)m + (size_t)b;
                    const double dr = fabs(Pr[ab] - (a == b ? 1.0 : 0.0)), di = fabs(Pi[ab]);
                    if (!(dr <= w)) w = dr;
                    if (!(di <= w)) w = di;
                }
            rep->res_unitary = w;
        }
        if (rc == AIM_OK) { /* Z = U D - D U */
            rc = aim_dgemm(0, 0, m, m, m, 1.0, Ure, sp->Dre, 0.0, Zr);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, -1.0, Uim, sp->Dim, 1.0, Zr);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, -1.0, sp->Dre, Ure, 1.0, Zr);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, 1.0, sp->Dim, Uim, 1.0, Zr);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, 1.0, Ure, sp->Dim, 0.0, Zi);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, 1.0, Uim, sp->Dre, 1.0, Zi);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, -1.0, sp->Dre, Uim, 1.0, Zi);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, m, m, m, -1.0, sp->Dim, Ure, 1.0, Zi);
            double w = 0.0;
            for (size_t i = 0; rc == AIM_OK && i < mm; ++i) {
                const double v = hypot(Zr[i], Zi[i]);
                if (!(v <= w)) w = v;
            }
            rep->res_occupation = w;
        }
        free(Pr); free(Pi); free(Zr); free(Zi);
    }
    for (int x = 0; x < 2; ++x) { free(Bre[x]); free(Bim[x]); sym_orb_blocks_free(&Bl[x]); }
    return rc;
}

/* U[p * m + q] = <psi_p | g psi_q> over the active spinors for operation op of grp; the SU(2) lift is that of
 * aim_sym_spinor_quaternion */
AIM_INTERNAL int32_t aim_sym_spinor_op_matrix(const aim_sym_spinor *sp, const aim_sym_group *grp, int32_t op,
                                              double *Ure, double *Uim, aim_sym_spinor_report *rep)
{
    if (!sp || !grp || op < 0 || op >= grp->n_ops || !Ure || !Uim) return AIM_ERR_ARG;
    aim_sym_spinor_report local;
    if (!rep) rep = &local;
    double q[4];
    aim_sym_spinor_quaternion(&grp->ops[op], q);
    const double tol = grp->geom_tol > 0.0 ? 10.0 * grp->geom_tol : 1e-6;
    return sym_spinor_matrix(sp, grp->ops[op].R, grp->com, grp->ops[op].t, tol > 1e-9 ? tol : 1e-9, q,
                             grp->ops[op].det < 0.0 ? -1.0 : 1.0, Ure, Uim, rep, NULL);
}

AIM_INTERNAL int32_t aim_sym_spinor_axial_check(const aim_wfx_4c_density *d, const double axis[3], const double com[3], double match_tol,
                                                double field_tol, aim_sym_spinor_report *worst, char *why, size_t why_cap)
{
    if (!d || !axis || !com || !worst) return AIM_ERR_ARG;
    memset(worst, 0, sizeof(*worst));
    worst->closed = 1;
    if (why && why_cap > 0u) why[0] = '\0';
    /* the external fields of the state must be invariant: along the axis (or zero) */
    for (int k = 0; k < 2; ++k) {
        const double *f = k == 0 ? d->em_efield : d->em_bfield;
        const double nf = sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2]);
        const double along = f[0] * axis[0] + f[1] * axis[1] + f[2] * axis[2];
        const double across = sqrt(fmax(nf * nf - along * along, 0.0));
        if (across > field_tol * (1.0 + nf)) {
            sym_orb_why(why, why_cap, k == 0 ? "the external electric field of the state is not along the axis"
                                              : "the external magnetic field of the state is not along the axis");
            return AIM_ERR_UNSUPPORTED;
        }
    }
    aim_sym_spinor *sp = NULL;
    int32_t rc = aim_sym_spinor_create(d, &sp, why, why_cap);
    if (rc != AIM_OK) return rc == AIM_ERR_NOMEM ? rc : AIM_ERR_UNSUPPORTED;
    const size_t m = (size_t)aim_sym_spinor_count(sp);
    double *Ur = (double *)malloc(m * m * sizeof(double)), *Ui = (double *)malloc(m * m * sizeof(double));
    if (!Ur || !Ui) {
        free(Ur); free(Ui);
        aim_sym_spinor_destroy(sp);
        return AIM_ERR_NOMEM;
    }
    static const double angles[2] = {0.731829405193728, 2.173654981234567};
    const double zero[3] = {0.0, 0.0, 0.0};
    for (int k = 0; k < 2 && rc == AIM_OK; ++k) {
        double R[9], q[4];
        sym_orb_axis_angle(axis, angles[k], R);
        aim_sym_op op;
        memset(&op, 0, sizeof(op));
        memcpy(op.R, R, sizeof(R));
        op.det = 1.0;
        aim_sym_spinor_quaternion(&op, q);
        aim_sym_spinor_report r;
        rc = sym_spinor_matrix(sp, R, com, zero, match_tol, q, 1.0, Ur, Ui, &r, NULL);
        if (rc == AIM_ERR_UNSUPPORTED) {
            char msg[200];
            snprintf(msg, sizeof(msg), "the basis is not mapped onto itself by a rotation of %.3f rad about the axis (best fit of the image shells %.1e)",
                     angles[k], r.res_closure);
            sym_orb_why(why, why_cap, msg);
            break;
        }
        if (rc != AIM_OK) break;
        if (!r.closed) worst->closed = 0;
        if (r.res_closure > worst->res_closure) worst->res_closure = r.res_closure;
        if (!(r.res_leak <= worst->res_leak)) worst->res_leak = r.res_leak;
        if (!(r.res_unitary <= worst->res_unitary)) worst->res_unitary = r.res_unitary;
        if (!(r.res_occupation <= worst->res_occupation)) worst->res_occupation = r.res_occupation;
    }
    free(Ur);
    free(Ui);
    aim_sym_spinor_destroy(sp);
    return rc;
}

AIM_INTERNAL int32_t aim_sym_axial_spinor_matrices(
    const aim_wfx_4c_density *d, const aim_axial_frame *f, double *Gr, double *Gi,
    double *Fr, double *Fi, double *Ir, double *Ii, double *defect)
{
    if (!d || !f || !Gr || !Gi || !Fr || !Fi || !Ir || !Ii || !defect) return AIM_ERR_ARG;
    if (f->centrosymmetric != 0 && f->centrosymmetric != 1) return AIM_ERR_ARG;
    aim_sym_spinor *sp = NULL;
    int32_t rc = sym_spinor_basis_create(d, &sp, NULL, 0);
    if (rc != AIM_OK) return rc;
    const double id[9] = {1,0,0, 0,1,0, 0,0,1}, inv[9] = {-1,0,0, 0,-1,0, 0,0,-1};
    const double zero[3] = {0,0,0};
    const double q1[4] = {1,0,0,0};
    const double dq[4] = {0,0.5*f->axis[0],0.5*f->axis[1],0.5*f->axis[2]};
    const double qf[4] = {0,f->normal[0],f->normal[1],f->normal[2]};
    const double *R[4] = {id,id,f->mirror,inv}, *q[4] = {q1,dq,qf,q1};
    double *re[4] = {Gr,Gr,Fr,Ir}, *im[4] = {Gi,Gi,Fi,Ii};
    const size_t m = (size_t)sp->m;
    *defect = 0.0;
    memset(Ir, 0, m*m*sizeof(double));
    memset(Ii, 0, m*m*sizeof(double));
    for (int k = 0; k < 3 + f->centrosymmetric && rc == AIM_OK; ++k) {
        aim_sym_spinor_report rep;
        rc = sym_spinor_matrix(sp, R[k], f->pivot, zero, f->match_tol, q[k], k < 2 ? 1.0 : -1.0,
                               re[k], im[k], &rep, k == 1 ? f->axis : NULL);
        if (rc != AIM_OK) break;
        if (!isfinite(rep.res_closure) || !isfinite(rep.res_leak)) { rc = AIM_ERR_PRECISION; break; }
        *defect = fmax(*defect, fmax(rep.res_closure, rep.res_leak));
        for (size_t i = 0; i < m*m; ++i) {
            if (!isfinite(re[k][i]) || !isfinite(im[k][i])) { rc = AIM_ERR_PRECISION; break; }
            if (!k) *defect = fmax(*defect, hypot(Gr[i] - (i % (m+1u) == 0u ? 1.0 : 0.0), Gi[i]));
        }
    }
    aim_sym_spinor_destroy(sp);
    return rc;
}

AIM_INTERNAL int32_t aim_sym_spinor_count(const aim_sym_spinor *sp) { return sp ? sp->m : 0; }
AIM_INTERNAL double  aim_sym_spinor_baseline(const aim_sym_spinor *sp) { return sp ? sp->baseline : INFINITY; }

/* The certificate of the operations of the nuclear frame by the Kramers spinors of a four-component state: the leakage of
 * the image of the occupied spinors out of their span and the commutator of U with the 1-RDM, each against the state
 * tolerance, with the SU(2) rotation of the large and the small components and the parity of the small ones. */
AIM_INTERNAL int32_t aim_sym_certify_4c_orbital(
    const aim_wfx_4c_density *d, double geom_tol, double field_tol, double density_tol,
    aim_sym_group *found_out, aim_sym_op_report *reports, char *why, size_t why_cap)
{
    if (!found_out) return AIM_ERR_ARG;
    memset(found_out, 0, sizeof(*found_out));
    if (!d || !reports) return AIM_ERR_ARG;
#ifdef FE_TONEAREST
    if (fegetround() != FE_TONEAREST) { sym_orb_why(why, why_cap, "the rounding mode is not to-nearest"); return AIM_ERR_UNSUPPORTED; }
#endif
    aim_sym_spinor *sp = NULL;
    int32_t rc = aim_sym_spinor_create(d, &sp, why, why_cap);
    if (rc != AIM_OK) return rc == AIM_ERR_NOMEM ? rc : AIM_ERR_UNSUPPORTED;
    if (!(aim_sym_spinor_baseline(sp) <= density_tol)) {
        char msg[160];
        snprintf(msg, sizeof(msg), "the active spinors are orthonormal only to %.1e", aim_sym_spinor_baseline(sp));
        sym_orb_why(why, why_cap, msg);
        aim_sym_spinor_destroy(sp);
        return AIM_ERR_UNSUPPORTED;
    }
    rc = aim_sym_detect_atoms(d->atomic_Z, d->nuclear_zeta, d->em_efield, d->em_bfield, d->n_atoms, d->atom_xyz, geom_tol,
                              field_tol, found_out);
    if (rc != AIM_OK) { aim_sym_spinor_destroy(sp); return rc; }
    const int32_t n_found = found_out->n_ops;
    {   /* the lifts of the operations to SU(2) (with the parity of the small component for the improper ones) must multiply
         * as the operations do, up to the sign of the double group, and the signs must be a cocycle: the table is the double
         * group that the representation matrices below are a representation of */
        int8_t *sg = (int8_t *)malloc((size_t)n_found * (size_t)n_found);
        int32_t *pr = (int32_t *)malloc((size_t)n_found * (size_t)n_found * sizeof(int32_t));
        double wd = 0.0;
        rc = (sg && pr) ? aim_sym_double_group_signs(found_out, sg, pr, &wd) : AIM_ERR_NOMEM;
        free(sg); free(pr);
        if (rc != AIM_OK) {
            sym_orb_why(why, why_cap, "the lifts of the operations of the nuclear frame do not form a double group");
            aim_sym_spinor_destroy(sp);
            aim_sym_group_free(found_out);
            return rc == AIM_ERR_NOMEM ? rc : AIM_ERR_UNSUPPORTED;
        }
    }
    for (int32_t k = 0; k < n_found; ++k) {
        memset(&reports[k], 0, sizeof(reports[k]));
        reports[k].found_index = k;
        reports[k].kept = (k == 0);
        reports[k].worst_obs = AIM_SYM_OBS_UNITARY;
        aim_sym_op_label(&found_out->ops[k], reports[k].name, sizeof(reports[k].name));
    }
    const size_t mm = (size_t)aim_sym_spinor_count(sp) * (size_t)aim_sym_spinor_count(sp);
    double *Ur = (double *)malloc(mm * sizeof(double)), *Ui = (double *)malloc(mm * sizeof(double));
    int32_t out_rc = (Ur && Ui) ? AIM_OK : AIM_ERR_NOMEM;
    for (int32_t k = 1; k < n_found && out_rc == AIM_OK; ++k) {
        aim_sym_spinor_report r;
        rc = aim_sym_spinor_op_matrix(sp, found_out, k, Ur, Ui, &r);
        if (rc == AIM_ERR_UNSUPPORTED) {
            char msg[200];
            snprintf(msg, sizeof(msg), "the basis is not mapped onto itself by %s (best fit of the image shells %.1e)",
                     reports[k].name, r.res_closure);
            sym_orb_why(why, why_cap, msg);
            out_rc = AIM_ERR_UNSUPPORTED;
            break;
        }
        if (rc != AIM_OK) { out_rc = rc; break; }
        const double rl = r.res_leak / density_tol, ro = r.res_occupation / density_tol;
        double ratio = rl;
        int32_t obs = AIM_SYM_OBS_UNITARY;
        if (ro > ratio) { ratio = ro; obs = AIM_SYM_OBS_OCCUPATION; }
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
    free(Ur); free(Ui);
    aim_sym_spinor_destroy(sp);
    if (out_rc != AIM_OK) { aim_sym_group_free(found_out); return out_rc; }
    return AIM_OK;
}
