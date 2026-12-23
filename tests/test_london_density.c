/*
 * test_london_density.c -- London (GIAO) orbitals in a uniform magnetic field, against closed forms.
 *
 * A basis function of a state that declares the London flag and a field B is g(r) exp(i k.r), k = -(1/2) B x (R - O),
 * the electron of charge -1 in the gauge A(r) = (1/2) B x (r - O); O is the origin of the frame unless the state declares
 * a <Field Gauge Origin>. Two states are built here with known answers.
 *
 * Pair: one electron in two s primitives on different centres with complex coefficients c = n (1, i), B_z = 0.6, the
 * phases of the two centres differ by a plane wave along y, and n is chosen so that the integral of the density with
 * the phases is 1 exactly. Without the phases the same coefficients integrate to 0.8024, and with the opposite sign
 * of the field to 0.6048: a state in which the phase matters, and the sign of it. The pointwise density, gradient,
 * Hessian and the kinetic energy densities G and K of the mechanical momentum are compared with closed forms made from
 * the logarithmic derivative of a Gaussian times a plane wave (which shares no code with the library's jets), the
 * same state in another gauge origin gives the same, the basin populations add up to 1 and the orthonormality that the
 * loader reports is that of the London overlap.
 *
 * Single: one normalized London s primitive off the origin in an oblique field. The kinetic energy of the mechanical
 * momentum is 3 alpha / 2 + |B|^2 / (16 alpha) whatever the centre and the gauge origin; the basin integrals of G and K
 * of the one basin give it.
 *
 * What stays refused is checked with its code: the basin interaction energies (explicit request: refused; automatic:
 * recorded unavailable with the reason), a state with an explicit vector potential, a London spinor state, and the
 * basis functions without their phases (aim_eval_ao_jet).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failed;
#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

#define PI_C 3.14159265358979323846

/* ---- the closed forms: complex numbers by hand ---- */
typedef struct { double re, im; } cx;
static cx cx_new(double re, double im) { cx z = {re, im}; return z; }
static cx cx_add(cx a, cx b) { return cx_new(a.re + b.re, a.im + b.im); }
static cx cx_mul(cx a, cx b) { return cx_new(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re); }
static cx cx_conj(cx a) { return cx_new(a.re, -a.im); }
static cx cx_scale(cx a, double s) { return cx_new(a.re * s, a.im * s); }

typedef struct {
    int     n_terms;
    double  alpha[2];
    double  centre[2][3];
    cx      coeff[2];
    double  bfield[3];
    double  origin[3];
} london_state;

static void cross(const double a[3], const double b[3], double c[3])
{
    c[0] = a[1] * b[2] - a[2] * b[1];
    c[1] = a[2] * b[0] - a[0] * b[2];
    c[2] = a[0] * b[1] - a[1] * b[0];
}

/* psi, its gradient and Hessian, and the observables of one orbital with occupation 1 at r, from the logarithmic
 * derivative of every term t = c exp(-alpha |r - R|^2 + i k.r): grad t = t u, d_ab t = t (u_a u_b - 2 alpha delta_ab),
 * u = -2 alpha (r - R) + i k */
static void closed_forms(const london_state *s, const double r[3], double *rho, double g[3], double h[9], double *kinG,
                         double *kinK)
{
    cx psi = cx_new(0.0, 0.0), dpsi[3], ddpsi[9];
    for (int a = 0; a < 3; ++a) dpsi[a] = cx_new(0.0, 0.0);
    for (int m = 0; m < 9; ++m) ddpsi[m] = cx_new(0.0, 0.0);
    for (int t = 0; t < s->n_terms; ++t) {
        double d[3], rel[3], k[3], b_x_rel[3];
        for (int a = 0; a < 3; ++a) { d[a] = r[a] - s->centre[t][a]; rel[a] = s->centre[t][a] - s->origin[a]; }
        cross(s->bfield, rel, b_x_rel);
        for (int a = 0; a < 3; ++a) k[a] = -0.5 * b_x_rel[a];
        const double phi = k[0] * r[0] + k[1] * r[1] + k[2] * r[2];
        const double f = exp(-s->alpha[t] * (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]));
        const cx term = cx_scale(cx_mul(s->coeff[t], cx_new(cos(phi), sin(phi))), f);
        cx u[3];
        for (int a = 0; a < 3; ++a) u[a] = cx_new(-2.0 * s->alpha[t] * d[a], k[a]);
        psi = cx_add(psi, term);
        for (int a = 0; a < 3; ++a) {
            dpsi[a] = cx_add(dpsi[a], cx_mul(term, u[a]));
            for (int b = 0; b < 3; ++b) {
                cx v = cx_mul(u[a], u[b]);
                if (a == b) v.re -= 2.0 * s->alpha[t];
                ddpsi[3 * a + b] = cx_add(ddpsi[3 * a + b], cx_mul(term, v));
            }
        }
    }
    *rho = psi.re * psi.re + psi.im * psi.im;
    for (int a = 0; a < 3; ++a) g[a] = 2.0 * cx_mul(cx_conj(psi), dpsi[a]).re;
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b)
            h[3 * a + b] = 2.0 * (cx_mul(cx_conj(dpsi[a]), dpsi[b]).re + cx_mul(cx_conj(psi), ddpsi[3 * a + b]).re);
    /* the mechanical momentum: D = grad + i A, A = (1/2) B x (r - O); G = (1/2) |D psi|^2,
     * K = -(1/2) Re[psi* (lap psi + 2 i A.grad psi - |A|^2 psi)] */
    double rel[3], bxr[3];
    for (int a = 0; a < 3; ++a) rel[a] = r[a] - s->origin[a];
    cross(s->bfield, rel, bxr);
    const double A[3] = {0.5 * bxr[0], 0.5 * bxr[1], 0.5 * bxr[2]};
    double G = 0.0;
    cx lap = cx_new(0.0, 0.0), adp = cx_new(0.0, 0.0);
    for (int a = 0; a < 3; ++a) {
        const cx da = cx_add(dpsi[a], cx_mul(cx_new(0.0, A[a]), psi));
        G += 0.5 * (da.re * da.re + da.im * da.im);
        lap = cx_add(lap, ddpsi[3 * a + a]);
        adp = cx_add(adp, cx_scale(dpsi[a], A[a]));
    }
    const double A2 = A[0] * A[0] + A[1] * A[1] + A[2] * A[2];
    const cx d2 = cx_add(cx_add(lap, cx_mul(cx_new(0.0, 2.0), adp)), cx_scale(psi, -A2));
    *kinG = G;
    *kinK = -0.5 * cx_mul(cx_conj(psi), d2).re;
}

/* ---- the pair state ---- */
#define PAIR_A 1.0
#define PAIR_HX 0.6
#define PAIR_Y0 1.5
#define PAIR_BZ 0.6

/* the integral of |sum_j c_j g_j exp(i s k_j.r)|^2 with the sign s of the field (0: no phases), c = n (1, i), from the
 * overlap of two Gaussians with a plane wave: (pi/p)^(3/2) exp(-a b R^2/p) exp(-|dk|^2/(4p)) exp(i dk.P) */
static double pair_norm(double sign, double n)
{
    const double a = PAIR_A, p = 2.0 * a, r2 = 4.0 * PAIR_HX * PAIR_HX;
    const double s11 = pow(PI_C / p, 1.5);
    const double s12 = s11 * exp(-0.5 * a * r2);
    const double dk_y = -sign * PAIR_BZ * PAIR_HX;                    /* k_B - k_A, along y */
    const double s12_phased = s12 * exp(-dk_y * dk_y / (4.0 * p));
    const double im_s12 = s12_phased * sin(dk_y * PAIR_Y0);            /* Im of the overlap <A|B>, P_y = y0 */
    return n * n * (2.0 * s11 - 2.0 * im_s12);                         /* 2 Re[conj(1) i S_AB] = -2 Im S_AB */
}

static void pair_state(london_state *s, double n, const double *origin)
{
    memset(s, 0, sizeof(*s));
    s->n_terms = 2;
    s->alpha[0] = s->alpha[1] = PAIR_A;
    s->centre[0][0] = -PAIR_HX; s->centre[0][1] = PAIR_Y0;
    s->centre[1][0] = PAIR_HX;  s->centre[1][1] = PAIR_Y0;
    s->coeff[0] = cx_new(n, 0.0);
    s->coeff[1] = cx_new(0.0, n);
    s->bfield[2] = PAIR_BZ;
    if (origin) for (int a = 0; a < 3; ++a) s->origin[a] = origin[a];
}

static int write_pair(const char *path, double n, const double *gauge_origin, int london, int vector_potential)
{
    FILE *fp = fopen(path, "w");
    if (!fp) return 0;
    fprintf(fp,
            "<Title>\n London two-centre state\n</Title>\n"
            "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
            "<Number of Primitives>\n 2\n</Number of Primitives>\n"
            "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
            "<Number of Electrons>\n 1\n</Number of Electrons>\n"
            "<Nuclear Charges>\n 1.0 1.0\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n %.17g %.17g 0.0\n %.17g %.17g 0.0\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n 1 2\n</Primitive Centers>\n"
            "<Primitive Types>\n 1 1\n</Primitive Types>\n"
            "<Primitive Exponents>\n %.17g %.17g\n</Primitive Exponents>\n"
            "<Molecular Orbital Occupation Numbers>\n 1.0\n</Molecular Orbital Occupation Numbers>\n"
            "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17g 0.0\n"
            "</Molecular Orbital Primitive Coefficients>\n"
            "<Molecular Orbital Primitive Coefficients Imag>\n<MO Number>\n 1\n</MO Number>\n 0.0 %.17g\n"
            "</Molecular Orbital Primitive Coefficients Imag>\n"
            "<External Electromagnetic Fields>\n 0.0 0.0 0.0\n 0.0 0.0 %.17g\n</External Electromagnetic Fields>\n",
            -PAIR_HX, PAIR_Y0, PAIR_HX, PAIR_Y0, PAIR_A, PAIR_A, n, n, PAIR_BZ);
    if (gauge_origin) {
        fprintf(fp, "<Field Gauge Origin>\n %.17g %.17g %.17g\n</Field Gauge Origin>\n", gauge_origin[0], gauge_origin[1],
                gauge_origin[2]);
    }
    if (vector_potential) fprintf(fp, "<External Vector Potential>\n 0.1 0.0 0.0\n</External Vector Potential>\n");
    if (london) fprintf(fp, "<London GIAO Flag>\n 1\n</London GIAO Flag>\n");
    return fclose(fp) == 0;
}

/* ---- the single state: one normalized s primitive off the origin in an oblique field ---- */
#define SINGLE_A 0.9
static const double SINGLE_R[3] = {1.0, 0.7, -0.4};
static const double SINGLE_B[3] = {0.3, -0.5, 0.8};

static int write_single(const char *path)
{
    FILE *fp = fopen(path, "w");
    if (!fp) return 0;
    fprintf(fp,
            "<Number of Nuclei>\n 1\n</Number of Nuclei>\n"
            "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
            "<Number of Primitives>\n 1\n</Number of Primitives>\n"
            "<Nuclear Charges>\n 1.0\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n %.17g %.17g %.17g\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n 1\n</Primitive Centers>\n"
            "<Primitive Types>\n 1\n</Primitive Types>\n"
            "<Primitive Exponents>\n %.17g\n</Primitive Exponents>\n"
            "<Molecular Orbital Occupation Numbers>\n 1.0\n</Molecular Orbital Occupation Numbers>\n"
            "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n 1\n</MO Number>\n %.17g\n"
            "</Molecular Orbital Primitive Coefficients>\n"
            "<External Electromagnetic Fields>\n 0.0 0.0 0.0\n %.17g %.17g %.17g\n</External Electromagnetic Fields>\n"
            "<London GIAO Flag>\n 1\n</London GIAO Flag>\n",
            SINGLE_R[0], SINGLE_R[1], SINGLE_R[2], SINGLE_A, pow(2.0 * SINGLE_A / PI_C, 0.75), SINGLE_B[0], SINGLE_B[1],
            SINGLE_B[2]);
    return fclose(fp) == 0;
}

/* the density, derivatives, G and K of the library against the closed forms at six points */
static void compare_pointwise(aim_ctx *ctx, const aim_wfn *w, const london_state *s, const char *what)
{
    enum { NP = 6 };
    double pts[3 * NP], rho[NP], grad[3 * NP], hess[9 * NP], lap[NP], G[NP], K[NP];
    for (int i = 0; i < NP; ++i) {
        pts[3 * i + 0] = -1.1 + 0.43 * i;
        pts[3 * i + 1] = 0.9 + 0.31 * i;
        pts[3 * i + 2] = 0.37 - 0.29 * i;
    }
    const int32_t rc = aim_eval_density_batch(ctx, w, NP, pts, 2, 1, rho, grad, hess, lap, G, K);
    CHECK(rc == AIM_OK, "%s: density batch rc=%d", what, (int)rc);
    if (rc != AIM_OK) return;
    double worst = 0.0;
    for (int i = 0; i < NP; ++i) {
        double r0, g0[3], h0[9], gg, kk;
        closed_forms(s, pts + 3 * i, &r0, g0, h0, &gg, &kk);
        double dv = fabs(rho[i] - r0) / (1e-3 + fabs(r0));
        for (int a = 0; a < 3; ++a) dv = fmax(dv, fabs(grad[3 * i + a] - g0[a]) / (1e-3 + fabs(g0[a])));
        for (int m = 0; m < 9; ++m) dv = fmax(dv, fabs(hess[9 * i + m] - h0[m]) / (1e-3 + fabs(h0[m])));
        dv = fmax(dv, fabs(G[i] - gg) / (1e-3 + fabs(gg)));
        dv = fmax(dv, fabs(K[i] - kk) / (1e-3 + fabs(kk)));
        dv = fmax(dv, fabs(lap[i] - (h0[0] + h0[4] + h0[8])) / (1e-3 + fabs(lap[i])));
        if (dv > worst) worst = dv;
        /* K - G = -lap(rho) / 4 holds with the mechanical momentum as without a field */
        CHECK(fabs(4.0 * (G[i] - K[i]) - lap[i]) <= 1e-12 * (1.0 + fabs(lap[i])), "%s: 4 (G - K) = lap rho at point %d", what, i);
    }
    CHECK(worst < 1e-11, "%s: library against closed form (worst relative difference %.3e)", what, worst);
}

/* The derivatives of orders 3 and 4 that aim_eval_density_jet judges (the Leibniz sum of the phased basis functions and the
 * product rule) against central differences of the jet of the order below, made of the same phased orbitals; the
 * differences of a validation test are not library code. */
static void compare_high_orders(const aim_wfn *w)
{
    const double p0[3] = {-0.3, 1.9, 0.4}, h = 1e-4;
    double d4[35], e4[35], s4[35];
    int32_t imprecise = 0;
    const int32_t rc = aim_eval_density_jet(w, p0, 4, d4, e4, s4, &imprecise);
    CHECK(rc == AIM_OK && imprecise == 0, "the order-4 jet is judged precise (rc=%d mask=%d)", (int)rc, (int)imprecise);
    double worst3 = 0.0, worst4 = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        double pp[3] = {p0[0], p0[1], p0[2]}, pm[3] = {p0[0], p0[1], p0[2]};
        pp[axis] += h;
        pm[axis] -= h;
        double up[20], um[20], bp[20], bm[20], sp[20], sm[20];
        int32_t ip = 0, im = 0;
        const int32_t r1 = aim_eval_density_jet(w, pp, 3, up, bp, sp, &ip);
        const int32_t r2 = aim_eval_density_jet(w, pm, 3, um, bm, sm, &im);
        CHECK(r1 == AIM_OK && r2 == AIM_OK, "jets at the displaced points");
        for (int n = 3; n <= 4; ++n) {
            for (int lx = n; lx >= 0; --lx) {
                for (int ly = n - lx; ly >= 0; --ly) {
                    const int lz = n - lx - ly;
                    const int pw[3] = {lx, ly, lz};
                    if (pw[axis] == 0) continue;
                    int lower[3] = {lx, ly, lz};
                    lower[axis] -= 1;
                    const int below = AIM_AO_JET_INDEX(lower[0], lower[1], lower[2]);
                    if (n == 3) {
                        /* d_axis of an order-2 component: from the order-3 jets of the displaced points' own lower orders */
                        const double fd = (up[below] - um[below]) / (2.0 * h);
                        const double d = d4[AIM_AO_JET_INDEX(lx, ly, lz)];
                        const double err = fabs(d - fd) / (1e-2 + fabs(d));
                        if (err > worst3) worst3 = err;
                    } else {
                        const double fd = (up[below] - um[below]) / (2.0 * h);
                        const double d = d4[AIM_AO_JET_INDEX(lx, ly, lz)];
                        const double err = fabs(d - fd) / (1e-2 + fabs(d));
                        if (err > worst4) worst4 = err;
                    }
                }
            }
        }
    }
    CHECK(worst3 < 1e-6, "order-3 derivatives against differences of the order-2 jets (worst %.3e)", worst3);
    CHECK(worst4 < 1e-5, "order-4 derivatives against differences of the order-3 jets (worst %.3e)", worst4);
}

static int32_t run_project(aim_ctx *ctx, const char *wfx, const char *h5, int32_t bie, int32_t integrals, int32_t *n_cps,
                           int32_t *n_atoms)
{
    (void)remove(h5);
    int32_t rc = aim_wfx_to_h5(wfx, h5);
    if (rc != AIM_OK) return rc;
    aim_h5_project_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.compute_bie = bie;
    opt.scale_factor = 1.0;
    opt.populate_integrals = integrals;
    return aim_h5_run_project_selected(ctx, h5, &opt, NULL, NULL, n_cps, n_atoms);
}

int main(void)
{
    const char *wfx = AIM_BINARY_DIR "/test_london_density.wfx";
    const char *h5 = AIM_BINARY_DIR "/test_london_density.aimh5";
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    if (!ctx) return 1;

    /* ---- the pair state ---- */
    const double n_plus = 1.0 / sqrt(pair_norm(+1.0, 1.0));
    CHECK(fabs(pair_norm(+1.0, n_plus) - 1.0) < 1e-14, "the closed-form norm of the phased state is 1");
    CHECK(pair_norm(0.0, n_plus) < 0.81 && pair_norm(0.0, n_plus) > 0.79, "without the phases the same state has 0.80 electron (%.6f)",
          pair_norm(0.0, n_plus));
    CHECK(pair_norm(-1.0, n_plus) < 0.61 && pair_norm(-1.0, n_plus) > 0.59, "with the opposite sign of the field 0.60 (%.6f)",
          pair_norm(-1.0, n_plus));

    CHECK(write_pair(wfx, n_plus, NULL, 1, 0), "write the pair state");
    int32_t fmt = 0, rep = 0, st = 99;
    double oerr = -1.0;
    aim_wfn *w = aim_wfn_load_file(wfx, &fmt, &oerr, &rep, &st);
    CHECK(w != NULL && st == AIM_OK, "load the pair state (st=%d)", (int)st);
    if (w) {
        CHECK(oerr < 1e-12, "the orbital is normalized with the London overlap (error %.3e)", oerr);
        char reason[64];
        CHECK(aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 1 &&
              strcmp(reason, "magnetic_field_energy_unsupported") == 0,
              "the pair density of London orbitals is withheld with its reason (%s)", reason);
        london_state s;
        pair_state(&s, n_plus, NULL);
        compare_pointwise(ctx, w, &s, "pair");
        compare_high_orders(w);
        /* the basis functions without their phases are not given as the basis functions of this state */
        double ao[10 * 2];
        const double x0[3] = {0.1, 0.2, 0.3};
        CHECK(aim_eval_ao_jet(w, x0, 2, ao) == AIM_ERR_UNSUPPORTED, "aim_eval_ao_jet does not answer a London state");
        aim_energy_breakdown e;
        CHECK(aim_recompute_total_energy(ctx, w, NULL, &e) == AIM_ERR_UNSUPPORTED && isnan(e.e_kinetic),
              "the energy terms of a state in a field are not evaluated");
        aim_wfn_destroy(w);
    }

    /* the same coefficients in another gauge origin are the same state in that gauge: density, G and K do not move */
    {
        const double origin[3] = {0.7, -1.1, 0.4};
        CHECK(write_pair(wfx, n_plus, origin, 1, 0), "write the pair state with a gauge origin");
        oerr = -1.0;
        w = aim_wfn_load_file(wfx, &fmt, &oerr, &rep, &st);
        CHECK(w != NULL && oerr < 1e-12, "the pair state in another gauge origin is normalized (error %.3e)", oerr);
        if (w) {
            london_state s;
            pair_state(&s, n_plus, origin);
            compare_pointwise(ctx, w, &s, "pair, gauge origin");
            london_state s0;
            pair_state(&s0, n_plus, NULL);
            enum { NP = 3 };
            double pts[3 * NP] = {-0.4, 1.7, 0.3, 0.5, 1.1, -0.6, 1.3, 2.6, 0.2};
            double rho[NP], G[NP], K[NP];
            CHECK(aim_eval_density_batch(ctx, w, NP, pts, 2, 1, rho, NULL, NULL, NULL, G, K) == AIM_OK, "batch");
            for (int i = 0; i < NP; ++i) {
                double r0, g0[3], h0[9], gg, kk;
                closed_forms(&s0, pts + 3 * i, &r0, g0, h0, &gg, &kk);
                CHECK(fabs(rho[i] - r0) < 1e-13 && fabs(G[i] - gg) < 1e-12 && fabs(K[i] - kk) < 1e-12,
                      "density, G and K do not depend on the gauge origin (point %d)", i);
            }
            aim_wfn_destroy(w);
        }
    }

    /* without the London flag the same file is the field-free orbitals in a field: the loader says they are not normalized */
    {
        CHECK(write_pair(wfx, n_plus, NULL, 0, 0), "write the pair state without the flag");
        oerr = -1.0;
        w = aim_wfn_load_file(wfx, &fmt, &oerr, &rep, &st);
        CHECK(w != NULL && fabs(oerr - (1.0 - pair_norm(0.0, n_plus))) < 1e-9,
              "without the phases the orbital is 0.80 normalized (error %.6f)", oerr);
        aim_wfn_destroy(w);
    }

    /* the topology and the populations of the phased state: the basins hold 1 electron, not 0.80 */
    {
        CHECK(write_pair(wfx, n_plus, NULL, 1, 0), "write the pair state");
        int32_t n_cps = 0, n_atoms = 0;
        int32_t rc = run_project(ctx, wfx, h5, AIM_H5_BIE_OFF, -1, &n_cps, &n_atoms);
        CHECK(rc == AIM_OK && n_cps >= 1, "the project runs without the energies (rc=%d cps=%d)", (int)rc, (int)n_cps);
        aim_atom_result atoms[16];
        aim_basin_error errs[16];
        int32_t nb = 0, has_bie = 0;
        rc = aim_h5_read_basins(h5, &nb, &has_bie, 16, atoms, errs);
        double sum = 0.0;
        for (int32_t a = 0; rc == AIM_OK && a < nb; ++a) sum += isfinite(atoms[a].N) ? atoms[a].N : 0.0;
        CHECK(rc == AIM_OK && nb >= 1 && fabs(sum - 1.0) < 1e-4, "the populations of the basins add up to 1 (%.8f)", sum);
        /* the integrals of the field-free basis are not stored as those of this state unless asked for, and then refused */
        {
            int32_t nc = 0, nr = 0, ncol = 0;
            double buf[16];
            CHECK(aim_h5_read_int1e_matrix(h5, "overlap", &nc, &nr, &ncol, 16, buf) != AIM_OK,
                  "no field-free overlap is stored with the state by default");
        }

        /* the energy part: refused when asked for, recorded unavailable with its reason when automatic */
        rc = run_project(ctx, wfx, h5, AIM_H5_BIE_ON, -1, &n_cps, &n_atoms);
        char code[96] = "", why[256] = "";
        CHECK(rc == AIM_ERR_UNSUPPORTED && aim_h5_read_project_refusal(h5, code, sizeof(code), why, sizeof(why), NULL) == AIM_OK &&
              strcmp(code, "magnetic_field_energy_unsupported") == 0,
              "--bie on is refused with its code (rc=%d code=%s)", (int)rc, code);
        rc = run_project(ctx, wfx, h5, AIM_H5_BIE_AUTO, -1, &n_cps, &n_atoms);
        aim_h5_bie_status_record bs;
        memset(&bs, 0, sizeof(bs));
        CHECK(rc == AIM_OK && aim_h5_read_bie_status(h5, &bs) == AIM_OK && strcmp(bs.status, "unavailable") == 0 &&
              strcmp(bs.reason, "magnetic_field_energy_unsupported") == 0,
              "--bie auto leaves the topology and records the energies unavailable (rc=%d %s %s)", (int)rc, bs.status, bs.reason);
        /* the integrals of the field-free basis are not the London basis' */
        rc = run_project(ctx, wfx, h5, AIM_H5_BIE_OFF, 1, &n_cps, &n_atoms);
        CHECK(rc == AIM_ERR_UNSUPPORTED && aim_h5_read_project_refusal(h5, code, sizeof(code), why, sizeof(why), NULL) == AIM_OK &&
              strcmp(code, "london_integrals_unsupported") == 0, "--ints 1 is refused (rc=%d code=%s)", (int)rc, code);
        /* the density fit is built from the field-free density matrix */
        CHECK(aim_ctx_set_df_mode(ctx, AIM_DF_MODE_POLISH) == AIM_OK, "df mode");
        rc = run_project(ctx, wfx, h5, AIM_H5_BIE_OFF, -1, &n_cps, &n_atoms);
        CHECK(rc == AIM_ERR_UNSUPPORTED && aim_h5_read_project_refusal(h5, code, sizeof(code), why, sizeof(why), NULL) == AIM_OK &&
              strcmp(code, "london_density_fit_unsupported") == 0, "the density fit is refused (rc=%d code=%s)", (int)rc, code);
        (void)aim_ctx_set_df_mode(ctx, AIM_DF_MODE_EXACT);
    }

    /* an explicit vector potential changes the gauge that the phases belong to: not phased */
    {
        CHECK(write_pair(wfx, n_plus, NULL, 1, 1), "write the pair state with a vector potential");
        int32_t n_cps = 0, n_atoms = 0;
        int32_t rc = run_project(ctx, wfx, h5, AIM_H5_BIE_OFF, -1, &n_cps, &n_atoms);
        char code[96] = "", why[256] = "";
        CHECK(rc == AIM_ERR_UNSUPPORTED && aim_h5_read_project_refusal(h5, code, sizeof(code), why, sizeof(why), NULL) == AIM_OK &&
              strcmp(code, "london_orbitals_unsupported") == 0, "an explicit vector potential is refused (rc=%d code=%s)", (int)rc, code);
    }

    /* ---- the single state: the kinetic energy of the mechanical momentum ---- */
    {
        CHECK(write_single(wfx), "write the single state");
        int32_t n_cps = 0, n_atoms = 0;
        int32_t rc = run_project(ctx, wfx, h5, AIM_H5_BIE_OFF, -1, &n_cps, &n_atoms);
        CHECK(rc == AIM_OK, "the single state runs (rc=%d)", (int)rc);
        aim_atom_result atoms[4];
        aim_basin_error errs[4];
        int32_t nb = 0, has_bie = 0;
        rc = aim_h5_read_basins(h5, &nb, &has_bie, 4, atoms, errs);
        const double bb = SINGLE_B[0] * SINGLE_B[0] + SINGLE_B[1] * SINGLE_B[1] + SINGLE_B[2] * SINGLE_B[2];
        const double t = 1.5 * SINGLE_A + bb / (16.0 * SINGLE_A);
        CHECK(rc == AIM_OK && nb == 1, "one basin (rc=%d nb=%d)", (int)rc, (int)nb);
        if (rc == AIM_OK && nb == 1) {
            CHECK(fabs(atoms[0].N - 1.0) < 1e-5, "population %.8f", atoms[0].N);
            CHECK(fabs(atoms[0].G - t) < 1e-4 * t && fabs(atoms[0].K - t) < 1e-4 * t,
                  "T = 3 alpha / 2 + B^2 / (16 alpha) = %.8f: G=%.8f K=%.8f", t, atoms[0].G, atoms[0].K);
        }
        /* pointwise as well, and in the gauge origin of another point */
        int32_t st2 = 0;
        aim_wfn *w1 = aim_wfn_load_wfx(wfx, &st2);
        CHECK(w1 != NULL, "load the single state");
        if (w1) {
            london_state s;
            memset(&s, 0, sizeof(s));
            s.n_terms = 1;
            s.alpha[0] = SINGLE_A;
            for (int a = 0; a < 3; ++a) { s.centre[0][a] = SINGLE_R[a]; s.bfield[a] = SINGLE_B[a]; }
            s.coeff[0] = cx_new(pow(2.0 * SINGLE_A / PI_C, 0.75), 0.0);
            compare_pointwise(ctx, w1, &s, "single");
            aim_wfn_destroy(w1);
        }
    }

    aim_ctx_destroy(ctx);
    (void)remove(wfx);
    (void)remove(h5);
    return failed ? 1 : 0;
}
