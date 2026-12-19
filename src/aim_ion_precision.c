/*
 * High-precision finite-mass three-body QED benchmark and AIM regional
 * partitioning for H2+ and HD+ (v = 0, 1; J = 0 -> 0) through order alpha^6.
 *
 * Implements:
 *   Row 1: Three-body finite-mass NR J=0 eigenstates (v=0,1), independent
 *          particle kinetic (T_e, T_A, T_B; G_s, K_s, L_s=K_s-G_s) and
 *          Coulomb expectations, nodal-safe mass-conormal zero-flux IAS,
 *          virial check, and joint <R> / <1/R> with Jensen gap.
 *   Row 2: Complete O(alpha^2) spin-averaged Breit-Pauli, nuclear recoil,
 *          proton Darwin, and proton/deuteron FNS (+ CODATA18 deuteron
 *          polarizability) with Drachman checks and 4c matching supplement.
 *   Row 3: Dynamic three-body finite-mass J=1^- Bethe logarithm beta(v,0)
 *          with cusp-transition basis, IR-pole deflation, cutoff-matching
 *          check, 2x2 basin-pair current-response closure, IBP &
 *          punctured-ball Araki-Sucher Q(r_ea), and O(alpha^3..alpha^6)
 *          fundamental nu01 breakdown vs Korobov-Hilico-Karr & experiment.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

enum {
    AIM_IP_MAX_GRID = 64,
    AIM_IP_MAX_XI = 20,
    AIM_IP_MAX_ETA = 16,
    AIM_IP_MRAD = 8,
    AIM_IP_J1_XI = 11,
    AIM_IP_J1_ETA = 8,
    AIM_IP_MAX_CUSP = 12,
    AIM_IP_IAS_N = 25
};

#define AIM_IP_EULER_GAMMA 0.57721566490153286060651209

/* --------------------------------------------------------------------------
 * Double-double compensated accumulator
 * -------------------------------------------------------------------------- */
typedef struct aim_dd {
    double hi;
    double lo;
} aim_dd;

static aim_dd ip_dd_two_sum(double a, double b)
{
    double s = 0.0, e = 0.0;
    aim_two_sum(a, b, &s, &e);
    aim_dd r = {s, e};
    return r;
}

static aim_dd ip_dd_two_prod(double a, double b)
{
    const double split = 134217729.0;
    double p = a * b;
    double ca = split * a;
    double ha = ca - (ca - a);
    double la = a - ha;
    double cb = split * b;
    double hb = cb - (cb - b);
    double lb = b - hb;
    double e = ((ha * hb - p) + ha * lb + la * hb) + la * lb;
    aim_dd r = {p, e};
    return r;
}

static void ip_dd_add_d(aim_dd *acc, double x)
{
    aim_dd s = ip_dd_two_sum(acc->hi, x);
    s.lo += acc->lo;
    *acc = ip_dd_two_sum(s.hi, s.lo);
}

static void ip_dd_add_prod(aim_dd *acc, double a, double b)
{
    aim_dd p = ip_dd_two_prod(a, b);
    aim_dd s = ip_dd_two_sum(acc->hi, p.hi);
    s.lo += acc->lo + p.lo;
    *acc = ip_dd_two_sum(s.hi, s.lo);
}

static double ip_dd_val(aim_dd acc)
{
    return acc.hi + acc.lo;
}

/* --------------------------------------------------------------------------
 * Physical constants & presets (CODATA 2022 = aim's own set, aim/constants.h;
 * CODATA 2018 and 2014 = the constants of the literature tables that the
 * benchmark reproduces, kept as named presets: Korobov et al. computed their
 * reference frequencies with those sets, so a comparison with them is only
 * meaningful with the matching preset)
 * Atom A (index 0) is proton at z = -R/2; Atom B (index 1) is proton or
 * deuteron at z = +R/2.
 * -------------------------------------------------------------------------- */
typedef struct aim_ip_consts {
    int32_t preset;
    int32_t is_hd;
    int32_t include_deut_pol;
    double mass[3];   /* 0: A (p), 1: B (p or d), 2: electron (1.0) */
    double charge[3]; /* +1, +1, -1 */
    double alpha;
    double alpha_inv;
    double rydberg_mhz;
    double ha_to_mhz;
    double ha_to_cm1;
    double r_a_fm;
    double r_b_fm;
    double bohr_fm;
} aim_ip_consts;

static void ip_init_consts(const aim_ion_precision_config *cfg, aim_ip_consts *c)
{
    memset(c, 0, sizeof(*c));
    c->preset = cfg->constants_preset;
    c->is_hd = cfg->is_hd_plus ? 1 : 0;
    /* the deuteron polarizability and the HD+ alpha^5, alpha^6 increments are those of the 2018-era tables */
    c->include_deut_pol = (c->is_hd && c->preset != AIM_ION_CONSTANTS_CODATA2014 &&
                           cfg->include_deuteron_pol)
                              ? 1
                              : 0;
    const int own = (c->preset == AIM_ION_CONSTANTS_CODATA2022);
    const double mp = own ? AIM_M_PROTON_AU
                          : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 1836.15267389 : 1836.15267343);
    const double md = own ? AIM_M_DEUTERON_AU
                          : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 3670.48296785 : 3670.48296788);
    c->mass[0] = mp;
    c->mass[1] = c->is_hd ? md : mp;
    c->mass[2] = 1.0;
    c->charge[0] = 1.0;
    c->charge[1] = 1.0;
    c->charge[2] = -1.0;
    c->alpha_inv = own ? AIM_ALPHA_INV : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 137.035999139 : 137.035999084);
    c->alpha = 1.0 / c->alpha_inv;
    c->rydberg_mhz = own ? AIM_RYDBERG_HZ * 1.0e-6
                         : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 3289841960.3550 : 3289841960.2508);
    c->ha_to_mhz = own ? AIM_HARTREE_TO_MHZ : 2.0 * c->rydberg_mhz; /* aim's own set: one E_h/h for all of aim */
    c->ha_to_cm1 = c->ha_to_mhz / AIM_CM1_TO_MHZ;
    c->r_a_fm = own ? AIM_R_PROTON_FM : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 0.8751 : 0.8414);
    c->r_b_fm = c->is_hd ? (own ? AIM_R_DEUTERON_FM : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 2.1424 : 2.12799))
                         : c->r_a_fm;
    c->bohr_fm = own ? 1.0 / AIM_FM_TO_BOHR
                     : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 52917.7210670 : 52917.7210903);
}

/* --------------------------------------------------------------------------
 * Adaptive quadrature probes & prolate angular/radial rule builders
 * -------------------------------------------------------------------------- */
typedef struct aim_ip_quad {
    int32_t nt;
    int32_t neta;
    double *th;
    double *tw;
    double *ang0;
    double *dang0;
    double *ang1_reg;
    double *ang1;
    double *dang1;
} aim_ip_quad;

typedef struct ip_u_probe_ctx {
    double  zeta;
    int32_t nxi;
} ip_u_probe_ctx;

static int32_t ip_u_probe(double u, double *f_out, void *user)
{
    const ip_u_probe_ctx *c = (const ip_u_probe_ctx *)user;
    double rad[AIM_IP_MAX_XI], du[AIM_IP_MAX_XI];
    int32_t nxi = (c->nxi > 0 && c->nxi <= AIM_IP_MAX_XI) ? c->nxi : AIM_IP_MAX_XI;
    aim_eto_prolate_radial(nxi, 0, c->zeta, u, rad, du);
    double r_top = rad[nxi - 1];
    double r_mid = rad[nxi / 2];
    double su = sinh(u), cu = cosh(u);
    f_out[0] = su * (cu * cu) * (r_top * r_top + r_mid * r_mid + exp(-30.0 * (cu - 1.0)));
    return AIM_OK;
}

static int32_t ip_th_probe(double th, double *f_out, void *user)
{
    int32_t neta = *(const int32_t *)user;
    double ang[AIM_IP_MAX_ETA], dang[AIM_IP_MAX_ETA];
    int32_t ne = (neta > 0 && neta <= AIM_IP_MAX_ETA) ? neta : AIM_IP_MAX_ETA;
    aim_eto_prolate_angular(ne, 0, th, ang, dang);
    double st = sin(th), ct = cos(th);
    double p_top = ang[ne - 1], p_mid = ang[ne / 2];
    f_out[0] = st * (p_top * p_top + p_mid * p_mid + 0.05 / (1.002 - ct) + 0.05 / (1.002 + ct));
    return AIM_OK;
}

static int32_t ip_cheb_m11_probe(double x, double *f_out, void *user)
{
    int32_t deg = *(const int32_t *)user;
    double cx = (x < -1.0) ? -1.0 : ((x > 1.0) ? 1.0 : x);
    f_out[0] = cos((double)deg * acos(cx));
    return AIM_OK;
}

static void ip_quad_free(aim_ip_quad *q)
{
    if (!q) return;
    free(q->th);
    free(q->tw);
    free(q->ang0);
    free(q->dang0);
    free(q->ang1_reg);
    free(q->ang1);
    free(q->dang1);
    memset(q, 0, sizeof(*q));
}

static int32_t ip_init_ang_table(int32_t neta, int32_t n_edges, const double *edges,
                                 double tol, int32_t high_order, int32_t max_pan, aim_ip_quad *q)
{
    memset(q, 0, sizeof(*q));
    q->neta = neta;
    const aim_quad_1d_opts opts = {
        tol, tol, max_pan, 10, high_order,
        (n_edges > 2) ? (n_edges - 2) : 0, (n_edges > 2) ? (edges + 1) : NULL
    };
    int32_t rc = aim_quad_build_rule_1d(
        NULL, edges[0], edges[n_edges - 1], 1, ip_th_probe, &neta, &opts,
        &q->nt, &q->th, &q->tw, NULL);
    if (rc != AIM_OK || q->nt <= 0) {
        ip_quad_free(q);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    const size_t sz = (size_t)q->nt * (size_t)AIM_IP_MAX_ETA;
    q->ang0 = (double *)calloc(sz, sizeof(double));
    q->dang0 = (double *)calloc(sz, sizeof(double));
    q->ang1_reg = (double *)calloc(sz, sizeof(double));
    q->ang1 = (double *)calloc(sz, sizeof(double));
    q->dang1 = (double *)calloc(sz, sizeof(double));
    if (!q->ang0 || !q->dang0 || !q->ang1_reg || !q->ang1 || !q->dang1) {
        ip_quad_free(q);
        return AIM_ERR_NOMEM;
    }
    for (int32_t it = 0; it < q->nt; ++it) {
        double th = q->th[it];
        size_t off = (size_t)it * (size_t)AIM_IP_MAX_ETA;
        aim_eto_prolate_angular(neta, 0, th, q->ang0 + off, q->dang0 + off);
        aim_eto_prolate_angular(neta, 1, th, q->ang1_reg + off, q->dang1 + off);
        double ct = cos(th), st = sin(th);
        for (int32_t l = 0; l < neta; ++l) {
            double reg = q->ang1_reg[off + l], dreg = q->dang1[off + l];
            q->ang1[off + l] = st * reg;
            q->dang1[off + l] = ct * reg + st * dreg;
        }
    }
    return AIM_OK;
}

static int32_t ip_init_quad(int32_t neta, aim_ip_quad *q)
{
    static const double th_edges[5] = {0.0, 0.025, 0.5 * AIM_PI, AIM_PI - 0.025, AIM_PI};
    return ip_init_ang_table(neta, 5, th_edges, 1e-11, 1, 12, q);
}

static int32_t ip_build_u_grid_from_t(double R, int32_t n_t_edges, const double *t_edges,
                                      int32_t nxi, double tol, int32_t high_order, int32_t max_pan,
                                      int32_t *nu_out, double **u_out, double **uw_out, double *zeta_out)
{
    double a = 0.5 * R;
    double zeta = a * (1.0 + exp(-a));
    if (zeta_out) *zeta_out = zeta;
    double u_edges[16];
    for (int32_t j = 0; j < n_t_edges; ++j) {
        u_edges[j] = 2.0 * asinh(sqrt(0.5 * t_edges[j] / zeta));
    }
    ip_u_probe_ctx pc = {zeta, nxi};
    const aim_quad_1d_opts opts = {tol, tol, max_pan, 10, high_order, n_t_edges - 2, u_edges + 1};
    int32_t rc = aim_quad_build_rule_1d(
        NULL, u_edges[0], u_edges[n_t_edges - 1], 1, ip_u_probe, &pc, &opts,
        nu_out, u_out, uw_out, NULL);
    if (rc != AIM_OK || *nu_out <= 0) {
        free(*u_out); free(*uw_out); *u_out = NULL; *uw_out = NULL; *nu_out = 0;
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    return AIM_OK;
}

static int32_t ip_radial_u_grid(double R, int32_t nxi, int32_t *nu_out,
                                double **u_out, double **uw_out, double *zeta_out)
{
    static const double t_edges[6] = {0.0, 2.0e-4, 0.03, 0.8, 10.0, 75.0};
    return ip_build_u_grid_from_t(R, 6, t_edges, nxi, 1e-11, 1, 12, nu_out, u_out, uw_out, zeta_out);
}

static int32_t ip_j1_radial_u_grid(double R, int32_t nxi, int32_t *nu_out,
                                   double **u_out, double **uw_out, double *zeta_out)
{
    static const double t_edges[6] = {0.0, 1.0e-4, 0.02, 0.6, 8.0, 65.0};
    return ip_build_u_grid_from_t(R, 6, t_edges, nxi, 1e-7, 0, 10, nu_out, u_out, uw_out, zeta_out);
}

static void ip_eval_rad0_full(int32_t nxi, double zeta, double u,
                              double *rad, double *du, double *lu,
                              double *dz, double *dzz, double *dzu)
{
    aim_eto_prolate_radial(nxi, 0, zeta, u, rad, du);
    double cu = cosh(u), su = sinh(u);
    double y = 2.0 * zeta * (cu - 1.0);
    double thalf = (u < 1.0e-4) ? (0.5 * u - (u * u * u) / 24.0) : tanh(0.5 * u);
    double cth = (u < 1.0e-4) ? (1.0 / u + u / 3.0) : (cu / su);
    for (int32_t p = 0; p < nxi; ++p) {
        double term = (double)p + 0.5 - 0.25 * y;
        double l_u = thalf * du[p] - 2.0 * zeta * (cu + 1.0) * term * rad[p];
        double r_uu = l_u - cth * du[p];
        if (lu) lu[p] = l_u;
        if (dz) dz[p] = (thalf / zeta) * du[p];
        if (dzz) dzz[p] = -(thalf * du[p] + y * term * rad[p]) / (zeta * zeta);
        if (dzu) {
            double ch = cosh(0.5 * u);
            dzu[p] = (0.5 / (ch * ch * zeta)) * du[p] + (thalf / zeta) * r_uu;
        }
    }
}

/* --------------------------------------------------------------------------
 * Generalized SPD solver via Cholesky inverse iteration
 * -------------------------------------------------------------------------- */
static int32_t ip_factor_shifted(int32_t n, const double *h, const double *s, double shift,
                                 const double *d, double *l, int32_t *pivot)
{
    for (int32_t i = 0; i < n; ++i) {
        double *row = l + (size_t)i * (size_t)n;
        for (int32_t j = 0; j <= i; ++j) {
            size_t ij = (size_t)i * (size_t)n + (size_t)j;
            double v = h ? (h[ij] - shift * s[ij]) : s[ij];
            v = (v * d[i]) * d[j];
            if (!isfinite(v)) return AIM_ERR_RANGE;
            row[j] = v;
        }
    }
    return aim_dpotrf(n, l, pivot);
}

static void ip_solve_shifted(int32_t n, const double *l, const double *d, const double *rhs, double *x)
{
    for (int32_t i = 0; i < n; ++i) x[i] = d[i] * rhs[i];
    if (aim_dpotrs(n, 1, l, x, x) != AIM_OK) {
        for (int32_t i = 0; i < n; ++i) x[i] = NAN;
        return;
    }
    for (int32_t i = 0; i < n; ++i) x[i] *= d[i];
}

static void ip_neg_dir(int32_t n, int32_t k, const double *l, const double *d, double *x)
{
    memset(x, 0, (size_t)n * sizeof(*x));
    x[k] = 1.0;
    for (int32_t i = 0; i < k; ++i) x[i] = -l[(size_t)k * (size_t)n + (size_t)i];
    for (int32_t i = k; i-- > 0;) {
        x[i] /= l[(size_t)i * (size_t)n + (size_t)i];
        for (int32_t j = 0; j < i; ++j) x[j] -= l[(size_t)i * (size_t)n + (size_t)j] * x[i];
    }
    for (int32_t i = 0; i <= k; ++i) x[i] *= d[i];
}

static int32_t ip_rayleigh(int32_t n, const double *h, const double *s, const double *d,
                           double *x, double *hx, double *sx, double *energy, double *residual)
{
    if (aim_dgemv(0, n, n, 1.0, h, x, 0.0, hx) != AIM_OK ||
        aim_dgemv(0, n, n, 1.0, s, x, 0.0, sx) != AIM_OK)
        return AIM_ERR_RANGE;
    double norm = 0.0, e = 0.0;
    for (int32_t i = 0; i < n; ++i) {
        norm += x[i] * sx[i];
        e += x[i] * hx[i];
    }
    if (!(norm > 0.0) || !isfinite(norm)) return AIM_ERR_CONVERGE;
    e /= norm;
    double r = 0.0, b = 0.0, f = 1.0 / sqrt(norm);
    for (int32_t i = 0; i < n; ++i) {
        r = hypot(r, d[i] * (hx[i] - e * sx[i]));
        b = hypot(b, d[i] * sx[i]);
        x[i] *= f;
        sx[i] *= f;
    }
    *energy = e;
    *residual = r / b;
    return isfinite(*energy) && isfinite(*residual) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t ip_solve_lowest(int32_t n, const double *h, const double *s, double initial_shift,
                               double tol, double *energy, double *out)
{
    size_t m = (size_t)n;
    double *l = (double *)malloc(m * m * sizeof(*l));
    double *v = (double *)malloc(4 * m * sizeof(*v));
    if (!l || !v) {
        free(l);
        free(v);
        return AIM_ERR_NOMEM;
    }
    double *d = v, *x = d + m, *sx = x + m, *hx = sx + m;
    int32_t rc = AIM_ERR_ARG, pivot = 0;
    for (int32_t i = 0; i < n; ++i) {
        double sii = s[(size_t)i * m + (size_t)i];
        if (!(sii > 0.0) || !isfinite(sii)) goto done;
        d[i] = 1.0 / sqrt(sii);
        x[i] = d[i];
    }
    rc = ip_factor_shifted(n, NULL, s, 0.0, d, l, &pivot);
    if (rc != AIM_OK) goto done;
    double shift = initial_shift;
    double step = 0.001 * fmax(1.0, fabs(shift));
    for (int32_t k = 0; k < 64; ++k) {
        rc = ip_factor_shifted(n, h, s, shift, d, l, &pivot);
        if (rc != AIM_ERR_CONVERGE) break;
        ip_neg_dir(n, pivot, l, d, x);
        shift -= step;
        step *= 2.0;
    }
    if (rc != AIM_OK) goto done;
    double e = 0.0, r = 0.0;
    for (int32_t sweep = 0; sweep < 48; ++sweep) {
        rc = ip_rayleigh(n, h, s, d, x, hx, sx, &e, &r);
        if (rc != AIM_OK) goto done;
        for (int32_t k = 0; k < 14; ++k) {
            if (r <= tol && e >= shift - tol && e - shift <= tol) {
                *energy = e;
                memcpy(out, x, m * sizeof(*out));
                goto done;
            }
            if (r <= tol) break;
            ip_solve_shifted(n, l, d, sx, x);
            rc = ip_rayleigh(n, h, s, d, x, hx, sx, &e, &r);
            if (rc != AIM_OK) goto done;
        }
        double trial = e - 0.5 * tol;
        if (!(trial > shift)) continue;
        for (int32_t k = 0; k < 64; ++k) {
            rc = ip_factor_shifted(n, h, s, trial, d, l, &pivot);
            if (rc != AIM_ERR_CONVERGE) break;
            if (k == 0 && r <= tol) ip_neg_dir(n, pivot, l, d, x);
            trial = shift + 0.5 * (trial - shift);
            if (!(trial > shift)) goto done;
        }
        if (rc != AIM_OK) goto done;
        shift = trial;
    }
    rc = AIM_ERR_CONVERGE;
done:
    free(v);
    free(l);
    return rc;
}

/* --------------------------------------------------------------------------
 * Three-body NR J=0 solver (eigenstates v=0, 1)
 * -------------------------------------------------------------------------- */
typedef struct aim_ip_j0_sol {
    int32_t grid;
    int32_t modes;
    int32_t nxi;
    int32_t neta;
    int32_t nb;
    double lo;
    double width;
    double E[2];
    double *vec[2];
    double *wf[2];
    double *dwf[2];
    double *d2wf[2];
} aim_ip_j0_sol;

static void ip_j0_free(aim_ip_j0_sol *s)
{
    if (!s) return;
    for (int32_t v = 0; v < 2; ++v) {
        free(s->vec[v]);
        free(s->wf[v]);
        free(s->dwf[v]);
        free(s->d2wf[v]);
        s->vec[v] = s->wf[v] = s->dwf[v] = s->d2wf[v] = NULL;
    }
}

static void ip_dot_tensor_acc(int32_t nx, int32_t na, int32_t nt, const double *rv, const double *du,
                              const double *ang, const double *dang,
                              const double *m, double *blocks)
{
    double vv[AIM_IP_MAX_ETA][AIM_IP_MAX_ETA] = {{0}};
    double uv[AIM_IP_MAX_ETA][AIM_IP_MAX_ETA] = {{0}};
    double uu[AIM_IP_MAX_ETA][AIM_IP_MAX_ETA] = {{0}};
    double vr[AIM_IP_MAX_ETA][AIM_IP_MAX_ETA] = {{0}};
    double ur[AIM_IP_MAX_ETA][AIM_IP_MAX_ETA] = {{0}};
    double rr[AIM_IP_MAX_ETA][AIM_IP_MAX_ETA] = {{0}};

    for (int32_t t = 0; t < nt; ++t) {
        const double *y = ang + (size_t)t * (size_t)AIM_IP_MAX_ETA;
        const double *dy = dang + (size_t)t * (size_t)AIM_IP_MAX_ETA;
        const double *mt = m + (size_t)t * 10u;
        for (int32_t a = 0; a < na; ++a) {
            double vv_y = mt[0] * y[a] + mt[2] * dy[a];
            double vv_dy = mt[2] * y[a] + mt[5] * dy[a];
            double uv_y = mt[1] * y[a], uv_dy = mt[4] * y[a], uu_y = mt[3] * y[a];
            double vr_y = mt[6] * y[a] + mt[8] * dy[a], ur_y = mt[7] * y[a], rr_y = mt[9] * y[a];
            for (int32_t b = 0; b < na; ++b) {
                vv[a][b] += vv_y * y[b] + vv_dy * dy[b];
                uv[a][b] += uv_y * y[b] + uv_dy * dy[b];
                uu[a][b] += uu_y * y[b];
                vr[a][b] += vr_y * y[b];
                ur[a][b] += ur_y * y[b];
                rr[a][b] += rr_y * y[b];
            }
        }
    }
    int32_t n = nx * na;
    double *h00 = blocks, *h01 = h00 + (size_t)n * (size_t)n, *h11 = h01 + (size_t)n * (size_t)n;
    for (int32_t p = 0; p < nx; ++p) {
        for (int32_t q = 0; q < nx; ++q) {
            double val = rv[p] * rv[q], d2 = du[p] * du[q];
            double left = du[p] * rv[q], right = rv[p] * du[q];
            for (int32_t a = 0; a < na; ++a) {
                size_t off = (size_t)(p * na + a) * (size_t)n + (size_t)(q * na);
                for (int32_t b = 0; b < na; ++b) {
                    h00[off + (size_t)b] += val * vv[a][b] + d2 * uu[a][b] + left * uv[a][b] + right * uv[b][a];
                    h01[off + (size_t)b] += val * vr[a][b] + left * ur[a][b];
                    h11[off + (size_t)b] += val * rr[a][b];
                }
            }
        }
    }
}

static int32_t ip_j0_slice(const aim_ip_consts *c, const aim_ip_quad *quad, int32_t nxi, int32_t neta,
                           double R, int32_t endpoint, double *local)
{
    const double eg_r[3] = {-0.5, -0.5, 1.0};
    const double ng_r[3] = {-1.0, 1.0, 0.0};
    double a = 0.5 * R, zeta = 0.0;
    int32_t nu = 0;
    double *u = NULL, *uw = NULL;
    int32_t rc = ip_radial_u_grid(R, nxi, &nu, &u, &uw, &zeta);
    if (rc != AIM_OK) return rc;
    double *metrics = (double *)malloc((size_t)quad->nt * 10u * sizeof(double));
    if (!metrics) { free(u); free(uw); return AIM_ERR_NOMEM; }
    double rscale = 0.5 * (1.0 + (1.0 - a) * exp(-a)) / zeta;
    double inv_m_ab = 0.5 / c->mass[0] + 0.5 / c->mass[1];

    for (int32_t iu = 0; iu < nu; ++iu) {
        double cu = cosh(u[iu]), su = sinh(u[iu]);
        double rad[AIM_IP_MAX_XI], du[AIM_IP_MAX_XI];
        aim_eto_prolate_radial(nxi, 0, zeta, u[iu], rad, du);
        double rad_sc = rscale * (cu - 1.0) / su;
        memset(metrics, 0, (size_t)quad->nt * 10u * sizeof(double));
        for (int32_t it = 0; it < quad->nt; ++it) {
            double th = quad->th[it], ct = cos(th), st = sin(th);
            double rho = a * su * st, z = a * cu * ct;
            double weight = 2.0 * AIM_PI * (a * a * a) * (cu * cu - ct * ct) * su * st * uw[iu] * quad->tw[it];
            double *mt = metrics + (size_t)it * 10u;
            if (endpoint) {
                mt[9] = weight * inv_m_ab;
            } else {
                double rA = a * (cu + ct), rB = a * (cu - ct);
                double V = 1.0 / R - 1.0 / rA - 1.0 / rB;
                double den = a * (cu * cu - ct * ct);
                double erho[3] = {0.0, cu * st / den, su * ct / den};
                double ez[3] = {0.0, su * ct / den, -cu * st / den};
                double tilt[3], radg[3];
                for (int32_t h = 0; h < 3; ++h) {
                    tilt[h] = (rho * ez[h] - z * erho[h]) / R;
                    radg[h] = -(rho * erho[h] + z * ez[h]) / R;
                }
                radg[0] = -1.0 / R;
                radg[1] += rad_sc;
                double gram[3][3] = {{0}};
                for (int32_t atom = 0; atom < 3; ++atom) {
                    double e = eg_r[atom], r = ng_r[atom], f = weight / (2.0 * c->mass[atom]);
                    double dx[3], dz[3];
                    for (int32_t h = 0; h < 3; ++h) {
                        dx[h] = e * erho[h] + r * tilt[h];
                        dz[h] = e * ez[h] + r * radg[h];
                        mt[6 + h] += f * r * dz[h];
                    }
                    for (int32_t h = 0; h < 3; ++h)
                        for (int32_t k = h; k < 3; ++k)
                            gram[h][k] += f * (dx[h] * dx[k] + dz[h] * dz[k]);
                    mt[9] += f * r * r;
                }
                mt[0] = gram[0][0] + weight * V;
                mt[1] = gram[0][1];
                mt[2] = gram[0][2];
                mt[3] = gram[1][1];
                mt[4] = gram[1][2];
                mt[5] = gram[2][2];
            }
        }
        ip_dot_tensor_acc(nxi, neta, quad->nt, rad, du, quad->ang0, quad->dang0,
                          metrics, local);
    }
    free(metrics);
    free(u);
    free(uw);
    return AIM_OK;
}

static int32_t ip_assemble_sine_mat(int32_t grid, int32_t modes, int32_t nb, double width,
                                    double inv_mass_half, const double *local, const double *endpoint,
                                    double *hamiltonian, double *overlap)
{
    int32_t dim = modes * nb, freqs = 2 * modes + 1, block = nb * nb;
    size_t panel_cnt = (size_t)grid * (size_t)block;
    size_t mom_cnt = (size_t)freqs * (size_t)block;
    size_t trig_cnt = (size_t)freqs * (size_t)grid;
    double *moments = (double *)malloc(3 * mom_cnt * sizeof(*moments));
    double *trig = (double *)malloc(2 * trig_cnt * sizeof(*trig));
    double *packed = (double *)malloc(3 * panel_cnt * sizeof(*packed));
    if (!moments || !trig || !packed) {
        free(moments);
        free(trig);
        free(packed);
        return AIM_ERR_NOMEM;
    }
    double *cosine = trig, *sine = trig + trig_cnt;
    double weight = 1.0 / ((double)grid + 1.0);
    for (int32_t k = 0; k < freqs; ++k)
        for (int32_t j = 0; j < grid; ++j) {
            double ang = AIM_PI * (double)k * ((double)j + 1.0) * weight;
            cosine[(size_t)k * (size_t)grid + (size_t)j] = weight * cos(ang);
            sine[(size_t)k * (size_t)grid + (size_t)j] = weight * sin(ang);
        }
    for (int32_t part = 0; part < 3; ++part) {
        double *dst = packed + (size_t)part * panel_cnt;
        for (int32_t j = 0; j < grid; ++j)
            memcpy(dst + (size_t)j * (size_t)block, local + ((size_t)3 * (size_t)j + (size_t)part) * (size_t)block,
                   (size_t)block * sizeof(*packed));
    }
    const double *ab[3] = {cosine, sine, cosine};
    const double *bb[3] = {packed, packed + panel_cnt, packed + 2 * panel_cnt};
    double *cb[3] = {moments, moments + mom_cnt, moments + 2 * mom_cnt};
    int32_t rc = aim_dgemm_batch(0, 0, freqs, block, grid, 3, 1.0, ab, bb, 0.0, cb);
    free(packed);
    free(trig);
    if (rc != AIM_OK) {
        free(moments);
        return rc;
    }
    const double *value = moments, *cross = moments + mom_cnt, *kin = cross + mom_cnt;
    double omega = AIM_PI / width;
    for (int32_t a = 1; a <= modes; ++a) {
        double qa = (double)a * omega;
        for (int32_t b = 1; b <= a; ++b) {
            double qb = (double)b * omega;
            size_t diff = (size_t)(a - b) * (size_t)block, sum = (size_t)(a + b) * (size_t)block;
            double parity = ((a + b) % 2) ? -1.0 : 1.0;
            for (int32_t e = 0; e < nb; ++e) {
                int32_t row = (a - 1) * nb + e;
                int32_t count = (a == b) ? (e + 1) : nb;
                for (int32_t f = 0; f < count; ++f) {
                    int32_t col = (b - 1) * nb + f;
                    size_t ef = (size_t)e * (size_t)nb + (size_t)f;
                    size_t fe = (size_t)f * (size_t)nb + (size_t)e;
                    size_t ij = (size_t)row * (size_t)dim + (size_t)col;
                    size_t ji = (size_t)col * (size_t)dim + (size_t)row;
                    double dd = kin[diff + ef] + kin[sum + ef] +
                                weight * (endpoint[ef] + parity * endpoint[(size_t)block + ef]);
                    double h = value[diff + ef] - value[sum + ef] + qa * qb * dd +
                               qb * (cross[sum + ef] + cross[diff + ef]) +
                               qa * (cross[sum + fe] - cross[diff + fe]);
                    hamiltonian[ij] = hamiltonian[ji] = h;
                    if (overlap) {
                        double s = (kin[diff + ef] - kin[sum + ef]) / inv_mass_half;
                        overlap[ij] = overlap[ji] = s;
                    }
                }
            }
        }
    }
    free(moments);
    return AIM_OK;
}

static void ip_reconstruct_slice(int32_t grid, int32_t modes, int32_t nb, double width,
                                 const double *x, double *wf, double *dwf, double *d2wf)
{
    double scale = sqrt(2.0 / ((double)grid + 1.0));
    memset(wf, 0, (size_t)grid * (size_t)nb * sizeof(*wf));
    if (dwf) memset(dwf, 0, (size_t)grid * (size_t)nb * sizeof(*dwf));
    if (d2wf) memset(d2wf, 0, (size_t)grid * (size_t)nb * sizeof(*d2wf));
    for (int32_t a = 0; a < modes; ++a) {
        double k = AIM_PI * ((double)a + 1.0) / width;
        for (int32_t j = 0; j < grid; ++j) {
            double ang = AIM_PI * ((double)a + 1.0) * ((double)j + 1.0) / ((double)grid + 1.0);
            double s = scale * sin(ang);
            double ds = scale * k * cos(ang);
            double d2s = -scale * k * k * sin(ang);
            for (int32_t e = 0; e < nb; ++e) {
                double c = x[(size_t)a * (size_t)nb + (size_t)e];
                size_t je = (size_t)j * (size_t)nb + (size_t)e;
                wf[je] += s * c;
                if (dwf) dwf[je] += ds * c;
                if (d2wf) d2wf[je] += d2s * c;
            }
        }
    }
}

static int32_t ip_solve_j0(const aim_ip_consts *c, const aim_ip_quad *quad,
                           int32_t grid, int32_t modes, int32_t nxi, int32_t neta,
                           aim_ip_j0_sol *sol)
{
    memset(sol, 0, sizeof(*sol));
    sol->grid = grid;
    sol->modes = modes;
    sol->nxi = nxi;
    sol->neta = neta;
    sol->nb = nxi * neta;
    sol->lo = 0.58;
    sol->width = 4.85;
    const int32_t nb = sol->nb, dim = modes * nb;
    const size_t block = (size_t)nb * (size_t)nb, square = (size_t)dim * (size_t)dim;
    const double inv_mass = 0.5 / c->mass[0] + 0.5 / c->mass[1];

    double *local = (double *)calloc(3 * (size_t)grid * block, sizeof(*local));
    double *endpoint = (double *)malloc(2 * block * sizeof(*endpoint));
    double *h = (double *)malloc(square * sizeof(*h));
    double *s = (double *)malloc(square * sizeof(*s));
    double *sx = (double *)malloc((size_t)dim * sizeof(*sx));
    if (!local || !endpoint || !h || !s || !sx) {
        free(local);
        free(endpoint);
        free(h);
        free(s);
        free(sx);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_OK;
    for (int32_t e = 0; e < 2 && rc == AIM_OK; ++e) {
        memset(local, 0, 3 * block * sizeof(*local));
        rc = ip_j0_slice(c, quad, nxi, neta, sol->lo + (double)e * sol->width, 1, local);
        memcpy(endpoint + (size_t)e * block, local + 2 * block, block * sizeof(*local));
    }
    memset(local, 0, 3 * (size_t)grid * block * sizeof(*local));
    {
        int32_t j;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (j = 0; j < grid; ++j) {
            double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)grid + 1.0);
            int32_t jrc = ip_j0_slice(c, quad, nxi, neta, R, 0, local + (size_t)j * 3 * block);
            if (jrc != AIM_OK) {
#ifdef _OPENMP
#pragma omp critical(aim_ip_j0_rc)
#endif
                if (rc == AIM_OK) rc = jrc;
            }
        }
    }
    if (rc == AIM_OK) {
        rc = ip_assemble_sine_mat(grid, modes, nb, sol->width, inv_mass, local, endpoint, h, s);
    }
    free(local);
    free(endpoint);

    for (int32_t v = 0; v < 2 && rc == AIM_OK; ++v) {
        sol->vec[v] = (double *)malloc((size_t)dim * sizeof(*sol->vec[v]));
        sol->wf[v] = (double *)malloc((size_t)grid * (size_t)nb * sizeof(*sol->wf[v]));
        sol->dwf[v] = (double *)malloc((size_t)grid * (size_t)nb * sizeof(*sol->dwf[v]));
        sol->d2wf[v] = (double *)malloc((size_t)grid * (size_t)nb * sizeof(*sol->d2wf[v]));
        if (!sol->vec[v] || !sol->wf[v] || !sol->dwf[v] || !sol->d2wf[v]) {
            rc = AIM_ERR_NOMEM;
            break;
        }
        if (v == 0) {
            rc = ip_solve_lowest(dim, h, s, -0.605, 1.0e-12, &sol->E[0], sol->vec[0]);
        } else {
            const double lift = 0.030;
            rc = aim_dgemv(0, dim, dim, 1.0, s, sol->vec[0], 0.0, sx);
            if (rc == AIM_OK) {
                for (int32_t i = 0; i < dim; ++i)
                    for (int32_t k = 0; k <= i; ++k) {
                        size_t ij = (size_t)i * (size_t)dim + (size_t)k;
                        size_t ji = (size_t)k * (size_t)dim + (size_t)i;
                        double u_val = h[ij] + lift * (sx[i] * sx[k]);
                        h[ij] = h[ji] = u_val;
                    }
                rc = ip_solve_lowest(dim, h, s, sol->E[0] - 1.0e-4, 1.0e-12, &sol->E[1], sol->vec[1]);
                if (rc == AIM_OK && !(sol->E[1] > sol->E[0] && sol->E[1] - sol->E[0] < lift - 1.0e-9))
                    rc = AIM_ERR_CONVERGE;
            }
        }
        if (rc == AIM_OK && !c->is_hd) {
            for (int32_t a = 0; a < modes; ++a) {
                for (int32_t p = 0; p < nxi; ++p) {
                    for (int32_t l = 1; l < neta; l += 2) {
                        sol->vec[v][(size_t)(a * nxi + p) * (size_t)neta + (size_t)l] = 0.0;
                    }
                }
            }
            rc = aim_dgemv(0, dim, dim, 1.0, s, sol->vec[v], 0.0, sx);
            if (rc == AIM_OK) {
                double nrm2 = 0.0;
                for (int32_t i = 0; i < dim; ++i) nrm2 += sol->vec[v][i] * sx[i];
                if (nrm2 > 0.0) {
                    double inv_nrm = 1.0 / sqrt(nrm2);
                    for (int32_t i = 0; i < dim; ++i) sol->vec[v][i] *= inv_nrm;
                } else {
                    rc = AIM_ERR_CONVERGE;
                }
            }
        }
        if (rc == AIM_OK)
            ip_reconstruct_slice(grid, modes, nb, sol->width, sol->vec[v],
                                 sol->wf[v], sol->dwf[v], sol->d2wf[v]);
    }
    free(sx);
    free(h);
    free(s);
    if (rc != AIM_OK) ip_j0_free(sol);
    return rc;
}

/* --------------------------------------------------------------------------
 * Exact 6D first & second derivatives at (R_j, u, th)
 * Scaling: Phi = R * sqrt(h_R) * Psi_phys
 * -------------------------------------------------------------------------- */
typedef struct aim_ip_pt6d {
    double rho, z, rA, rB;
    double psi;
    double d_rho, d_z;
    double d_R_rho, d_R_z;
    double g[3][2]; /* {A=0, B=1, e=2}, {rho=0, z=1} */
    double lap_e, lap_R, grad_R_dot_r;
    double lap_s[3]; /* {lap_A, lap_B, lap_e} */
} aim_ip_pt6d;

static void ip_eval_pt6d(const aim_ip_j0_sol *sol, int32_t j, double u, double th,
                         const double *rad, const double *du, const double *lu,
                         const double *dz, const double *dzz, const double *dzu,
                         const double *ang, const double *dang, int32_t v,
                         int32_t need_second, aim_ip_pt6d *pt)
{
    double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)sol->grid + 1.0);
    double a = 0.5 * R, cu = cosh(u), su = sinh(u), ct = cos(th), st = sin(th);
    double zeta1 = 0.5 * (1.0 + (1.0 - a) * exp(-a));
    double zeta2 = 0.25 * (a - 2.0) * exp(-a);
    double den = a * (cu * cu - ct * ct);

    pt->rho = a * su * st;
    pt->z = a * cu * ct;
    pt->rA = a * (cu + ct);
    pt->rB = a * (cu - ct);

    const double *wf = sol->wf[v] + (size_t)j * (size_t)sol->nb;
    const double *dwf = sol->dwf[v] + (size_t)j * (size_t)sol->nb;
    const double *d2wf = sol->d2wf[v] + (size_t)j * (size_t)sol->nb;

    double phi = 0.0, phi_u = 0.0, phi_t = 0.0;
    double phi_R_ut = 0.0, phi_u_R_ut = 0.0, phi_t_R_ut = 0.0;
    double phi_RR_ut = 0.0, phi_lu = 0.0, phi_lt = 0.0;

    for (int32_t p = 0; p < sol->nxi; ++p) {
        double c_v = 0.0, c_t = 0.0, c_lt = 0.0;
        double cr_v = 0.0, cr_t = 0.0, crr_v = 0.0;
        for (int32_t l = 0; l < sol->neta; ++l) {
            int32_t idx = p * sol->neta + l;
            double w0 = wf[idx], w1 = dwf[idx], y = ang[l], dy = dang[l];
            c_v += w0 * y;
            c_t += w0 * dy;
            cr_v += w1 * y;
            if (need_second) {
                c_lt += w0 * (-(double)l * ((double)l + 1.0)) * y;
                cr_t += w1 * dy;
                crr_v += d2wf[idx] * y;
            }
        }
        phi += rad[p] * c_v;
        phi_u += du[p] * c_v;
        phi_t += rad[p] * c_t;
        phi_R_ut += cr_v * rad[p] + c_v * zeta1 * dz[p];
        if (need_second) {
            phi_lu += lu[p] * c_v;
            phi_lt += rad[p] * c_lt;
            phi_u_R_ut += cr_v * du[p] + c_v * zeta1 * dzu[p];
            phi_t_R_ut += cr_t * rad[p] + c_t * zeta1 * dz[p];
            phi_RR_ut += crr_v * rad[p] + 2.0 * cr_v * zeta1 * dz[p] +
                         c_v * (zeta2 * dz[p] + zeta1 * zeta1 * dzz[p]);
        }
    }

    pt->psi = phi;
    pt->d_rho = (cu * st * phi_u + su * ct * phi_t) / den;
    pt->d_z = (su * ct * phi_u - cu * st * phi_t) / den;
    pt->d_R_z = phi_R_ut - (phi + pt->rho * pt->d_rho + pt->z * pt->d_z) / R;
    pt->d_R_rho = (pt->rho * pt->d_z - pt->z * pt->d_rho) / R;

    pt->g[0][0] = -0.5 * pt->d_rho - 1.0 * pt->d_R_rho;
    pt->g[0][1] = -0.5 * pt->d_z - 1.0 * pt->d_R_z;
    pt->g[1][0] = -0.5 * pt->d_rho + 1.0 * pt->d_R_rho;
    pt->g[1][1] = -0.5 * pt->d_z + 1.0 * pt->d_R_z;
    pt->g[2][0] = pt->d_rho;
    pt->g[2][1] = pt->d_z;

    if (need_second) {
        pt->lap_e = (phi_lu + phi_lt) / (a * a * (cu * cu - ct * ct));
        double dr_ut_drho = (cu * st * phi_u_R_ut + su * ct * phi_t_R_ut) / den - pt->d_rho / R;
        double dr_ut_dz = (su * ct * phi_u_R_ut - cu * st * phi_t_R_ut) / den - pt->d_z / R;
        double sd = pt->rho * pt->d_rho + pt->z * pt->d_z;
        double sd_R = sd / R + pt->rho * dr_ut_drho + pt->z * dr_ut_dz;
        double r2 = pt->rho * pt->rho + pt->z * pt->z;
        pt->lap_R = phi_RR_ut - (2.0 / R) * sd_R + (r2 / (R * R)) * pt->lap_e;
        pt->grad_R_dot_r = dr_ut_dz + pt->d_z / R - (pt->z / R) * pt->lap_e;
        pt->lap_s[0] = pt->lap_R + pt->grad_R_dot_r + 0.25 * pt->lap_e;
        pt->lap_s[1] = pt->lap_R - pt->grad_R_dot_r + 0.25 * pt->lap_e;
        pt->lap_s[2] = pt->lap_e;
    } else {
        pt->lap_e = pt->lap_R = pt->grad_R_dot_r = 0.0;
        pt->lap_s[0] = pt->lap_s[1] = pt->lap_s[2] = 0.0;
    }
}

static void ip_eval_cyl_at_slice(const aim_ip_consts *c, const aim_ip_j0_sol *sol, int32_t j,
                                 double rho, double z, int32_t v, int32_t need_grad,
                                 double *phi_out, double g_out[3][2])
{
    double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)sol->grid + 1.0);
    double a = 0.5 * R;
    double rA = hypot(rho, z + a), rB = hypot(rho, z - a);
    double cu = fmax(1.0, (rA + rB) / R);
    double ct = (rA - rB) / R;
    if (ct > 1.0) ct = 1.0;
    if (ct < -1.0) ct = -1.0;
    double u = acosh(cu), th = acos(ct);
    double zeta = a * (1.0 + exp(-a));
    double rad[AIM_IP_MAX_XI], du[AIM_IP_MAX_XI], dz[AIM_IP_MAX_XI];
    double ang[AIM_IP_MAX_ETA], dang[AIM_IP_MAX_ETA];
    if (!need_grad) {
        aim_eto_prolate_radial(sol->nxi, 0, zeta, u, rad, du);
        aim_eto_prolate_angular(sol->neta, 0, th, ang, dang);
        const double *wf = sol->wf[v] + (size_t)j * (size_t)sol->nb;
        double phi = 0.0;
        for (int32_t p = 0; p < sol->nxi; ++p)
            for (int32_t l = 0; l < sol->neta; ++l)
                phi += wf[p * sol->neta + l] * rad[p] * ang[l];
        *phi_out = phi;
        return;
    }
    ip_eval_rad0_full(sol->nxi, zeta, u, rad, du, NULL, dz, NULL, NULL);
    aim_eto_prolate_angular(sol->neta, 0, th, ang, dang);
    aim_ip_pt6d pt;
    ip_eval_pt6d(sol, j, u, th, rad, du, NULL, dz, NULL, NULL, ang, dang, v, 0, &pt);
    *phi_out = pt.psi;
    if (g_out) {
        for (int32_t s = 0; s < 3; ++s) {
            g_out[s][0] = (rho == 0.0 && c->is_hd) ? 0.0 : pt.g[s][0];
            g_out[s][1] = pt.g[s][1];
        }
    }
}

static void ip_eval_rad0_regular_jet2(
    int32_t nxi, double zeta, double u, double rad[AIM_IP_MAX_XI],
    double du[AIM_IP_MAX_XI], double duu[AIM_IP_MAX_XI],
    double dz[AIM_IP_MAX_XI], double duz[AIM_IP_MAX_XI])
{
    const double cu = cosh(u), su = sinh(u);
    const double y = 2.0 * zeta * (cu - 1.0);
    const double yu = 2.0 * zeta * su;
    const double yuu = 2.0 * zeta * cu;
    const double yz = 2.0 * (cu - 1.0);
    const double yuz = 2.0 * su;
    const double ex = exp(-0.5 * y);
    double L0 = 1.0, Lp0 = 0.0, Lpp0 = 0.0;
    double L1 = 1.0 - y, Lp1 = -1.0, Lpp1 = 0.0;
    for (int32_t p = 0; p < nxi; ++p) {
        double L, Lp, Lpp;
        if (p == 0) {
            L = L0; Lp = Lp0; Lpp = Lpp0;
        } else if (p == 1) {
            L = L1; Lp = Lp1; Lpp = Lpp1;
        } else {
            double c1 = (double)(2 * p - 1) - y;
            double c2 = (double)(p - 1);
            double inv = 1.0 / (double)p;
            L   = (c1 * L1 - c2 * L0) * inv;
            Lp  = (-L1 + c1 * Lp1 - c2 * Lp0) * inv;
            Lpp = (-2.0 * Lp1 + c1 * Lpp1 - c2 * Lpp0) * inv;
            L0 = L1; Lp0 = Lp1; Lpp0 = Lpp1;
            L1 = L;  Lp1 = Lp;  Lpp1 = Lpp;
        }
        double f0 = ex * L;
        double f1 = ex * (-0.5 * L + Lp);
        double f2 = ex * (0.25 * L - Lp + Lpp);
        rad[p] = f0;
        du[p]  = yu * f1;
        duu[p] = yuu * f1 + yu * yu * f2;
        dz[p]  = yz * f1;
        duz[p] = yuz * f1 + yu * yz * f2;
    }
}

static void ip_eval_ang0_regular_jet2(
    int32_t neta, double th, double ang[AIM_IP_MAX_ETA],
    double dt[AIM_IP_MAX_ETA], double dtt[AIM_IP_MAX_ETA])
{
    const double eta = cos(th), st = sin(th);
    double P0 = 1.0, Pp0 = 0.0, Ppp0 = 0.0;
    double P1 = eta, Pp1 = 1.0, Ppp1 = 0.0;
    for (int32_t l = 0; l < neta; ++l) {
        double P, Pp, Ppp;
        if (l == 0) {
            P = P0; Pp = Pp0; Ppp = Ppp0;
        } else if (l == 1) {
            P = P1; Pp = Pp1; Ppp = Ppp1;
        } else {
            double c1 = (double)(2 * l - 1);
            double c2 = (double)(l - 1);
            double inv = 1.0 / (double)l;
            P   = (c1 * eta * P1 - c2 * P0) * inv;
            Pp  = (c1 * (P1 + eta * Pp1) - c2 * Pp0) * inv;
            Ppp = (c1 * (2.0 * Pp1 + eta * Ppp1) - c2 * Ppp0) * inv;
            P0 = P1; Pp0 = Pp1; Ppp0 = Ppp1;
            P1 = P;  Pp1 = Pp;  Ppp1 = Ppp;
        }
        double norm = sqrt((double)l + 0.5);
        ang[l] = norm * P;
        dt[l]  = norm * (-st * Pp);
        dtt[l] = norm * (st * st * Ppp - eta * Pp);
    }
}

static int32_t ip_eval_cyl_at_slice_dz(
    const aim_ip_consts *c, const aim_ip_j0_sol *sol, int32_t j,
    double rho, double z, int32_t v, double *phi_out, double *phi_z_out,
    double g_out[3][2], double dg_dz_out[3][2])
{
    double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)sol->grid + 1.0);
    double a = 0.5 * R;
    double rA = hypot(rho, z + a), rB = hypot(rho, z - a);
    double cu = fmax(1.0, (rA + rB) / R);
    double ct = (rA - rB) / R;
    if (ct > 1.0) ct = 1.0;
    if (ct < -1.0) ct = -1.0;
    double u = acosh(cu), th = acos(ct);
    double su = sinh(u), st = sin(th);
    double zeta = a * (1.0 + exp(-a));
    double zeta1 = 0.5 * (1.0 + (1.0 - a) * exp(-a));

    double rad[AIM_IP_MAX_XI], du[AIM_IP_MAX_XI], duu[AIM_IP_MAX_XI];
    double dz[AIM_IP_MAX_XI], duz[AIM_IP_MAX_XI];
    double ang[AIM_IP_MAX_ETA], dt[AIM_IP_MAX_ETA], dtt[AIM_IP_MAX_ETA];
    ip_eval_rad0_regular_jet2(sol->nxi, zeta, u, rad, du, duu, dz, duz);
    ip_eval_ang0_regular_jet2(sol->neta, th, ang, dt, dtt);

    const double *wf = sol->wf[v] + (size_t)j * (size_t)sol->nb;
    const double *dwf = sol->dwf[v] + (size_t)j * (size_t)sol->nb;
    double phi = 0.0, phi_u = 0.0, phi_t = 0.0;
    double phi_uu = 0.0, phi_ut = 0.0, phi_tt = 0.0;
    double phi_R_ut = 0.0, phi_u_R_ut = 0.0, phi_t_R_ut = 0.0;

    for (int32_t p = 0; p < sol->nxi; ++p) {
        double c0 = 0.0, ct1 = 0.0, ct2 = 0.0, cr0 = 0.0, crt = 0.0;
        for (int32_t l = 0; l < sol->neta; ++l) {
            int32_t idx = p * sol->neta + l;
            double w0 = wf[idx], w1 = dwf[idx];
            c0  += w0 * ang[l];
            ct1 += w0 * dt[l];
            ct2 += w0 * dtt[l];
            cr0 += w1 * ang[l];
            crt += w1 * dt[l];
        }
        phi      += rad[p] * c0;
        phi_u    += du[p] * c0;
        phi_t    += rad[p] * ct1;
        phi_uu   += duu[p] * c0;
        phi_ut   += du[p] * ct1;
        phi_tt   += rad[p] * ct2;
        phi_R_ut   += cr0 * rad[p] + c0 * zeta1 * dz[p];
        phi_u_R_ut += cr0 * du[p]  + c0 * zeta1 * duz[p];
        phi_t_R_ut += crt * rad[p] + ct1 * zeta1 * dz[p];
    }

    double alpha = a * cu * st;
    double beta  = a * su * ct;
    double jac   = alpha * alpha + beta * beta;
    if (!(jac > 1e-18) || !isfinite(jac)) return AIM_ERR_CONVERGE;

    double rho_p = a * su * st, z_p = a * cu * ct;
    double phi_rho = (alpha * phi_u + beta * phi_t) / jac;
    double phi_z   = (beta * phi_u - alpha * phi_t) / jac;

    double Au = phi_uu - rho_p * phi_rho - z_p * phi_z;
    double Bu = phi_ut - z_p * phi_rho + rho_p * phi_z;
    double Bt = phi_tt + rho_p * phi_rho + z_p * phi_z;

    double phi_rho_u = (alpha * Au + beta * Bu) / jac;
    double phi_z_u   = (beta * Au - alpha * Bu) / jac;
    double phi_rho_t = (alpha * Bu + beta * Bt) / jac;
    double phi_z_t   = (beta * Bu - alpha * Bt) / jac;

    double phi_rho_z = (beta * phi_rho_u - alpha * phi_rho_t) / jac;
    double phi_zz    = (beta * phi_z_u   - alpha * phi_z_t)   / jac;

    double d_R_z   = phi_R_ut - (phi + rho_p * phi_rho + z_p * phi_z) / R;
    double d_R_rho = (rho_p * phi_z - z_p * phi_rho) / R;

    double d_z_phi_R_ut = (beta * phi_u_R_ut - alpha * phi_t_R_ut) / jac;
    double dd_R_z_dz   = d_z_phi_R_ut - (2.0 * phi_z + rho_p * phi_rho_z + z_p * phi_zz) / R;
    double dd_R_rho_dz = (rho_p * phi_zz - phi_rho - z_p * phi_rho_z) / R;

    *phi_out = phi;
    *phi_z_out = phi_z;
    g_out[0][0] = (rho == 0.0 && c->is_hd) ? 0.0 : (-0.5 * phi_rho - d_R_rho);
    g_out[0][1] = -0.5 * phi_z - d_R_z;
    g_out[1][0] = (rho == 0.0 && c->is_hd) ? 0.0 : (-0.5 * phi_rho + d_R_rho);
    g_out[1][1] = -0.5 * phi_z + d_R_z;
    g_out[2][0] = (rho == 0.0 && c->is_hd) ? 0.0 : phi_rho;
    g_out[2][1] = phi_z;

    dg_dz_out[0][0] = (rho == 0.0 && c->is_hd) ? 0.0 : (-0.5 * phi_rho_z - dd_R_rho_dz);
    dg_dz_out[0][1] = -0.5 * phi_zz - dd_R_z_dz;
    dg_dz_out[1][0] = (rho == 0.0 && c->is_hd) ? 0.0 : (-0.5 * phi_rho_z + dd_R_rho_dz);
    dg_dz_out[1][1] = -0.5 * phi_zz + dd_R_z_dz;
    dg_dz_out[2][0] = (rho == 0.0 && c->is_hd) ? 0.0 : phi_rho_z;
    dg_dz_out[2][1] = phi_zz;
    return AIM_OK;
}

/* --------------------------------------------------------------------------
 * Mass-conormal zero-flux IAS: z = S(R, rho)
 * -------------------------------------------------------------------------- */
typedef struct aim_ip_ias {
    int32_t is_hd;
    double lo, width;
    double coeff[2][AIM_IP_IAS_N];
    double max_flux_res;
} aim_ip_ias;

static void ip_ias_basis(double R, double rho, double lo, double width,
                         double b[AIM_IP_IAS_N], double bdR[AIM_IP_IAS_N], double bdrho[AIM_IP_IAS_N])
{
    double xr = 2.0 * (R - lo) / width - 1.0;
    if (xr < -1.0) xr = -1.0;
    if (xr > 1.0) xr = 1.0;
    double T[5], dT[5];
    T[0] = 1.0; dT[0] = 0.0;
    T[1] = xr;  dT[1] = 1.0;
    for (int32_t k = 2; k < 5; ++k) {
        T[k] = 2.0 * xr * T[k - 1] - T[k - 2];
        dT[k] = 2.0 * T[k - 1] + 2.0 * xr * dT[k - 1] - dT[k - 2];
    }
    double sxr = 2.0 / width;
    double y = rho / (1.0 + rho), dy = 1.0 / ((1.0 + rho) * (1.0 + rho));
    double P[5], dP[5];
    P[0] = 1.0;          dP[0] = 0.0;
    P[1] = y * y;        dP[1] = 2.0 * y;
    P[2] = y * y * y;    dP[2] = 3.0 * y * y;
    P[3] = P[1] * P[1];  dP[3] = 4.0 * y * y * y;
    P[4] = P[3] * y;     dP[4] = 5.0 * P[3];
    for (int32_t a = 0; a < 5; ++a) {
        for (int32_t k = 0; k < 5; ++k) {
            int32_t idx = a * 5 + k;
            b[idx] = T[a] * P[k];
            bdR[idx] = sxr * dT[a] * P[k];
            bdrho[idx] = T[a] * dP[k] * dy;
        }
    }
}

static void ip_ias_eval(const aim_ip_ias *ias, int32_t v, double R, double rho,
                        double *z_s, double *s_R, double *s_rho)
{
    if (!ias->is_hd) {
        *z_s = 0.0;
        if (s_R) *s_R = 0.0;
        if (s_rho) *s_rho = 0.0;
        return;
    }
    double b[AIM_IP_IAS_N], bdR[AIM_IP_IAS_N], bdrho[AIM_IP_IAS_N];
    ip_ias_basis(R, rho, ias->lo, ias->width, b, bdR, bdrho);
    double z = 0.0, dR = 0.0, dr = 0.0;
    for (int32_t i = 0; i < AIM_IP_IAS_N; ++i) {
        double c = ias->coeff[v][i];
        z += c * b[i];
        dR += c * bdR[i];
        dr += c * bdrho[i];
    }
    *z_s = z;
    if (s_R) *s_R = dR;
    if (s_rho) *s_rho = dr;
}

static double ip_ias_mass_flux_res(const aim_ip_consts *c, const aim_ip_j0_sol *sol,
                                   const aim_ip_ias *ias, int32_t v, int32_t j, double rho)
{
    double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)sol->grid + 1.0);
    double zs = 0.0, sR = 0.0, srho = 0.0;
    ip_ias_eval(ias, v, R, rho, &zs, &sR, &srho);
    double phi = 0.0, g[3][2];
    ip_eval_cyl_at_slice(c, sol, j, rho, zs, v, 1, &phi, g);
    double nF[3][2];
    const double er[3] = {-0.5, -0.5, 1.0}, nr[3] = {-1.0, 1.0, 0.0};
    for (int32_t s = 0; s < 3; ++s) {
        nF[s][0] = er[s] * (-srho) + nr[s] * ((rho + zs * srho) / R);
        nF[s][1] = er[s] * 1.0 + nr[s] * (-sR);
    }
    double num = 0.0;
    for (int32_t s = 0; s < 3; ++s) {
        double w = 0.5 / c->mass[s];
        num += w * 2.0 * phi * (nF[s][0] * g[s][0] + nF[s][1] * g[s][1]);
    }
    return num;
}

static int32_t ip_solve_ias(const aim_ip_consts *c, const aim_ip_j0_sol *sol, double ias_tol, aim_ip_ias *ias)
{
    memset(ias, 0, sizeof(*ias));
    ias->is_hd = c->is_hd;
    ias->lo = sol->lo;
    ias->width = sol->width;
    if (!c->is_hd) {
        ias->max_flux_res = 0.0;
        return AIM_OK;
    }
    const double rhos[8] = {0.0, 0.15, 0.45, 0.90, 1.60, 2.60, 4.00, 6.00};
    const int32_t nrho = 8, nj = 12;
    int32_t npts = nj * nrho;
    double *J = (double *)malloc((size_t)npts * AIM_IP_IAS_N * sizeof(*J));
    double *res = (double *)malloc((size_t)npts * sizeof(*res));
    double *A = (double *)malloc(AIM_IP_IAS_N * AIM_IP_IAS_N * sizeof(*A));
    double *rhs = (double *)malloc(AIM_IP_IAS_N * sizeof(*rhs));
    double *step = (double *)malloc(AIM_IP_IAS_N * sizeof(*step));
    if (!J || !res || !A || !rhs || !step) {
        free(J);
        free(res);
        free(A);
        free(rhs);
        free(step);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = AIM_OK;
    double worst = 0.0;
    for (int32_t v = 0; v < 2; ++v) {
        int32_t jlist[12];
        for (int32_t m = 0; m < nj; ++m) {
            int32_t j = 2 + (m * (sol->grid - 5)) / (nj - 1);
            if (v == 1) {
                double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)sol->grid + 1.0);
                if (fabs(R - 2.08) < 0.12) j += (R < 2.08) ? -2 : 2;
            }
            jlist[m] = j;
        }
        ias->coeff[v][0] = 0.0001;
        double tol = (ias_tol > 0.0 && isfinite(ias_tol)) ? ias_tol : 1.0e-11;
        for (int32_t it = 0; it < 12; ++it) {
            for (int32_t m = 0; m < nj; ++m) {
                int32_t j = jlist[m];
                double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)sol->grid + 1.0);
                for (int32_t ir = 0; ir < nrho; ++ir) {
                    int32_t row = m * nrho + ir;
                    double rho = rhos[ir];
                    double zs = 0.0, sR = 0.0, srho = 0.0;
                    ip_ias_eval(ias, v, R, rho, &zs, &sR, &srho);
                    double phi = 0.0, phi_z = 0.0, g[3][2], dg_dz[3][2];
                    rc = ip_eval_cyl_at_slice_dz(c, sol, j, rho, zs, v, &phi, &phi_z, g, dg_dz);
                    if (rc != AIM_OK) break;
                    const double er[3] = {-0.5, -0.5, 1.0}, nr[3] = {-1.0, 1.0, 0.0};
                    double r0 = 0.0, dF_dz = 0.0, dF_dsR = 0.0, dF_dsrho = 0.0;
                    for (int32_t s = 0; s < 3; ++s) {
                        double nF0 = er[s] * (-srho) + nr[s] * ((rho + zs * srho) / R);
                        double nF1 = er[s] * 1.0 + nr[s] * (-sR);
                        double dnF0_dz = nr[s] * (srho / R);
                        double mw = 1.0 / c->mass[s];
                        double inner = nF0 * g[s][0] + nF1 * g[s][1];
                        r0 += mw * phi * inner;
                        dF_dz += mw * (phi_z * inner + phi * (dnF0_dz * g[s][0] + nF0 * dg_dz[s][0] + nF1 * dg_dz[s][1]));
                        dF_dsR += mw * phi * (-nr[s]) * g[s][1];
                        dF_dsrho += mw * phi * (-er[s] + nr[s] * zs / R) * g[s][0];
                    }
                    double wt = exp(-0.15 * rho) / (phi * phi + 1.0e-8);
                    res[row] = r0 * sqrt(wt);
                    double b[AIM_IP_IAS_N], bdR[AIM_IP_IAS_N], bdrho[AIM_IP_IAS_N];
                    ip_ias_basis(R, rho, ias->lo, ias->width, b, bdR, bdrho);
                    for (int32_t k = 0; k < AIM_IP_IAS_N; ++k) {
                        J[(size_t)row * AIM_IP_IAS_N + (size_t)k] =
                            sqrt(wt) * (dF_dz * b[k] + dF_dsR * bdR[k] + dF_dsrho * bdrho[k]);
                    }
                }
            }
            if (rc != AIM_OK) break;
            memset(A, 0, AIM_IP_IAS_N * AIM_IP_IAS_N * sizeof(*A));
            memset(rhs, 0, AIM_IP_IAS_N * sizeof(*rhs));
            for (int32_t p = 0; p < AIM_IP_IAS_N; ++p) {
                for (int32_t q = 0; q <= p; ++q) {
                    double acc = 0.0;
                    for (int32_t r = 0; r < npts; ++r)
                        acc += J[(size_t)r * AIM_IP_IAS_N + (size_t)p] *
                               J[(size_t)r * AIM_IP_IAS_N + (size_t)q];
                    A[(size_t)p * AIM_IP_IAS_N + (size_t)q] = acc;
                    A[(size_t)q * AIM_IP_IAS_N + (size_t)p] = acc;
                }
                A[(size_t)p * AIM_IP_IAS_N + (size_t)p] += 1.0e-8;
                double bacc = 0.0;
                for (int32_t r = 0; r < npts; ++r)
                    bacc -= J[(size_t)r * AIM_IP_IAS_N + (size_t)p] * res[r];
                rhs[p] = bacc;
            }
            rc = aim_cholesky_solve(AIM_IP_IAS_N, 1, A, rhs, step);
            if (rc != AIM_OK) break;
            double max_step = 0.0;
            for (int32_t k = 0; k < AIM_IP_IAS_N; ++k) {
                ias->coeff[v][k] += step[k];
                if (fabs(step[k]) > max_step) max_step = fabs(step[k]);
            }
            if (it >= 5 && max_step <= tol) break;
        }
        if (rc == AIM_OK) {
            for (int32_t m = 0; m < nj; ++m)
                for (int32_t ir = 0; ir < nrho; ++ir) {
                    double rf = fabs(ip_ias_mass_flux_res(c, sol, ias, v, jlist[m], rhos[ir]));
                    if (rf > worst) worst = rf;
                }
        }
    }
    ias->max_flux_res = worst;
    free(J);
    free(res);
    free(A);
    free(rhs);
    free(step);
    return rc;
}

static double ip_ias_theta_split(const aim_ip_ias *ias, int32_t v, double R, double u)
{
    if (!ias->is_hd) return 0.5 * AIM_PI;
    double a = 0.5 * R, cu = cosh(u), su = sinh(u);
    double th = 0.5 * AIM_PI;
    for (int32_t it = 0; it < 5; ++it) {
        double ct = cos(th), st = sin(th);
        double rho = a * su * st, z = a * cu * ct;
        double zs = 0.0, srho = 0.0;
        ip_ias_eval(ias, v, R, rho, &zs, NULL, &srho);
        double f = z - zs;
        double df = -a * cu * st - srho * a * su * ct;
        if (fabs(df) < 1.0e-12) break;
        double dth = -f / df;
        if (dth > 0.25) dth = 0.25;
        if (dth < -0.25) dth = -0.25;
        th += dth;
        if (fabs(dth) < 1.0e-13) break;
    }
    if (th < 0.30) th = 0.30;
    if (th > AIM_PI - 0.30) th = AIM_PI - 0.30;
    return th;
}

/* --------------------------------------------------------------------------
 * Row 1 & Row 2 integration + Punctured-Ball Araki-Sucher Q(r_ea)
 * -------------------------------------------------------------------------- */
static void ip_set_closure(aim_ion_operator_closure *cl, double om0, double om1,
                           double total, double geom0, double geom1)
{
    cl->total = total;
    cl->omega[0] = om0;
    cl->omega[1] = om1;
    cl->raw_sum = om0 + om1;
    cl->residual = cl->raw_sum - total;
    cl->geom_omega[0] = geom0;
    cl->geom_omega[1] = geom1;
}

typedef struct ip_row12_ctx {
    const aim_ip_consts *c;
    const aim_ip_j0_sol *sol;
    int32_t              j;
    int32_t              v;
    double               u;
    double               a;
    double               uw_iu;
    const double        *rad;
    const double        *du;
    const double        *lu;
    const double        *dz;
    const double        *dzz;
    const double        *dzu;
} ip_row12_ctx;

static int32_t ip_row12_theta_fn(double th, double *f_out, void *user)
{
    const ip_row12_ctx *rcx = (const ip_row12_ctx *)user;
    const aim_ip_consts *c = rcx->c;
    const aim_ip_j0_sol *sol = rcx->sol;
    const double u_v = rcx->u, a = rcx->a;
    const double cu = cosh(u_v), su = sinh(u_v);
    const double ct = cos(th), st = sin(th);
    const double weight = 2.0 * AIM_PI * (a * a * a) * (cu * cu - ct * ct) * su * st * rcx->uw_iu;
    double ang[AIM_IP_MAX_ETA], dang[AIM_IP_MAX_ETA];
    aim_eto_prolate_angular(sol->neta, 0, th, ang, dang);
    aim_ip_pt6d pt;
    ip_eval_pt6d(sol, rcx->j, u_v, th, rcx->rad, rcx->du, rcx->lu,
                 rcx->dz, rcx->dzz, rcx->dzu, ang, dang, rcx->v, 1, &pt);

    const double psi = pt.psi, psi2 = psi * psi;
    const double rA = pt.rA, rB = pt.rB, R = sol->lo + sol->width * ((double)rcx->j + 1.0) / ((double)sol->grid + 1.0);
    const double V = 1.0 / R - 1.0 / rA - 1.0 / rB;
    const double ge2 = pt.g[2][0] * pt.g[2][0] + pt.g[2][1] * pt.g[2][1];
    const double ga2 = pt.g[0][0] * pt.g[0][0] + pt.g[0][1] * pt.g[0][1];
    const double gb2 = pt.g[1][0] * pt.g[1][0] + pt.g[1][1] * pt.g[1][1];
    const double ge = (0.5 / c->mass[2]) * ge2;
    const double ga = (0.5 / c->mass[0]) * ga2;
    const double gb = (0.5 / c->mass[1]) * gb2;
    const double ke = -(0.5 / c->mass[2]) * psi * pt.lap_s[2];
    const double ka = -(0.5 / c->mass[0]) * psi * pt.lap_s[0];
    const double kb = -(0.5 / c->mass[1]) * psi * pt.lap_s[1];
    const double gtot = ge + ga + gb;
    const double pe4_dr_w = 2.0 * (sol->E[rcx->v] - V) * psi +
                            pt.lap_s[0] / c->mass[0] + pt.lap_s[1] / c->mass[1];

    const double dAe_rho = pt.rho, dAe_z = pt.z + a;
    const double dBe_rho = pt.rho, dBe_z = pt.z - a;
    const double dot_e_A = pt.g[2][0] * pt.g[0][0] + pt.g[2][1] * pt.g[0][1];
    const double r_eA_ge = dAe_rho * pt.g[2][0] + dAe_z * pt.g[2][1];
    const double r_eA_gA = dAe_rho * pt.g[0][0] + dAe_z * pt.g[0][1];
    const double val_rae = -(dot_e_A / rA + (r_eA_ge * r_eA_gA) / (rA * rA * rA));

    const double dot_e_B = pt.g[2][0] * pt.g[1][0] + pt.g[2][1] * pt.g[1][1];
    const double r_eB_ge = dBe_rho * pt.g[2][0] + dBe_z * pt.g[2][1];
    const double r_eB_gB = dBe_rho * pt.g[1][0] + dBe_z * pt.g[1][1];
    const double val_rbe = -(dot_e_B / rB + (r_eB_ge * r_eB_gB) / (rB * rB * rB));

    const double dot_AB = pt.g[0][0] * pt.g[1][0] + pt.g[0][1] * pt.g[1][1];
    const double val_rab = -(dot_AB / R + (pt.g[0][1] * pt.g[1][1]) / R);

    const double mu_ea = c->mass[0] / (1.0 + c->mass[0]);
    const double mu_eb = c->mass[1] / (1.0 + c->mass[1]);
    const double val_dr_ea = (mu_ea / AIM_PI) * ((sol->E[rcx->v] - V) * psi2 - gtot) / rA;
    const double val_dr_eb = (mu_eb / AIM_PI) * ((sol->E[rcx->v] - V) * psi2 - gtot) / rB;
    const double val_qea = -(2.0 * psi * r_eA_ge * log(rA)) / (4.0 * AIM_PI * rA * rA * rA);
    const double val_qeb = -(2.0 * psi * r_eB_ge * log(rB)) / (4.0 * AIM_PI * rB * rB * rB);

    f_out[0]  = weight * psi2;
    f_out[1]  = weight * ge;
    f_out[2]  = weight * ga;
    f_out[3]  = weight * gb;
    f_out[4]  = weight * ke;
    f_out[5]  = weight * ka;
    f_out[6]  = weight * kb;
    f_out[7]  = weight * (-psi2 / rA);
    f_out[8]  = weight * (-psi2 / rB);
    f_out[9]  = weight * (psi2 / R);
    f_out[10] = weight * (pt.lap_s[2] * pt.lap_s[2]);
    f_out[11] = weight * (pt.lap_s[0] * pt.lap_s[0]);
    f_out[12] = weight * (pt.lap_s[1] * pt.lap_s[1]);
    f_out[13] = weight * val_rae;
    f_out[14] = weight * val_rbe;
    f_out[15] = weight * val_rab;
    f_out[16] = weight * val_dr_ea;
    f_out[17] = weight * val_dr_eb;
    f_out[18] = weight * (pe4_dr_w * pe4_dr_w);
    f_out[19] = weight * val_qea;
    f_out[20] = weight * val_qeb;
    f_out[21] = weight * (psi2 / (4.0 * AIM_PI * R * R * R));
    f_out[22] = weight * (psi2 * R);
    f_out[23] = weight * (psi2 / R);
    return AIM_OK;
}

static int32_t ip_integrate_row12(const aim_ip_consts *c, const aim_ip_j0_sol *sol,
                                  const aim_ip_ias *ias, aim_ion_level_report *lvl)
{
    const int32_t v = lvl->v_vib;
    enum {
        OP_NORM = 0,
        OP_GE, OP_GA, OP_GB,
        OP_KE, OP_KA, OP_KB,
        OP_VEA, OP_VEB, OP_VAB,
        OP_PE4, OP_PA4, OP_PB4,
        OP_RAE, OP_RBE, OP_RAB,
        OP_DR_EA, OP_DR_EB, OP_DR_PE4,
        OP_QEA, OP_QEB, OP_QAB,
        OP_R, OP_INVR,
        OP_COUNT
    };
    aim_dd acc[4][OP_COUNT];
    memset(acc, 0, sizeof(acc));
    aim_dd (*slice_acc)[4][OP_COUNT] =
        (aim_dd (*)[4][OP_COUNT])calloc((size_t)sol->grid, sizeof(*slice_acc));
    if (!slice_acc) return AIM_ERR_NOMEM;

    const double base_edges[5] = {0.0, 0.025, 0.5 * AIM_PI, AIM_PI - 0.025, AIM_PI};
    const aim_quad_1d_opts row12_opts = {1e-12, 1e-11, 32, 8, 1, 0, NULL};
    int32_t err_rc = AIM_OK;

    {
        int32_t j;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
        for (j = 0; j < sol->grid; ++j) {
            double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)sol->grid + 1.0);
            double a = 0.5 * R, zeta = 0.0;
            int32_t n_u = 0;
            double *u = NULL, *uw = NULL;
            int32_t rcu = ip_radial_u_grid(R, sol->nxi, &n_u, &u, &uw, &zeta);
            if (rcu != AIM_OK) {
#ifdef _OPENMP
#pragma omp critical(aim_ip_row12_rc)
#endif
                if (err_rc == AIM_OK) err_rc = rcu;
                continue;
            }
            double *ias_vals = (double *)malloc((size_t)n_u * sizeof(double));
            if (!ias_vals) {
                free(u); free(uw);
#ifdef _OPENMP
#pragma omp critical(aim_ip_row12_rc)
#endif
                if (err_rc == AIM_OK) err_rc = AIM_ERR_NOMEM;
                continue;
            }
            for (int32_t iu = 0; iu < n_u; ++iu) {
                ias_vals[iu] = ip_ias_theta_split(ias, v, R, u[iu]);
            }

            int32_t j_rc = AIM_OK;
            for (int32_t iu = 0; iu < n_u && j_rc == AIM_OK; ++iu) {
                double rad[AIM_IP_MAX_XI], du[AIM_IP_MAX_XI], lu[AIM_IP_MAX_XI];
                double dz[AIM_IP_MAX_XI], dzz[AIM_IP_MAX_XI], dzu[AIM_IP_MAX_XI];
                ip_eval_rad0_full(sol->nxi, zeta, u[iu], rad, du, lu, dz, dzz, dzu);

                double th_mid = 0.5 * AIM_PI, th_ias = ias_vals[iu];
                double lo_split = fmin(th_mid, th_ias), hi_split = fmax(th_mid, th_ias);
                int32_t have_sliver = (fabs(hi_split - lo_split) > 1.0e-13);

                double edges[6];
                int32_t np = 0;
                edges[np++] = base_edges[0];
                edges[np++] = base_edges[1];
                if (lo_split > base_edges[1] && lo_split < base_edges[3]) edges[np++] = lo_split;
                if (have_sliver && hi_split > base_edges[1] && hi_split < base_edges[3]) edges[np++] = hi_split;
                edges[np++] = base_edges[3];
                edges[np++] = base_edges[4];

                ip_row12_ctx rcx = {c, sol, j, v, u[iu], a, uw[iu], rad, du, lu, dz, dzz, dzu};
                for (int32_t ip = 0; ip < np - 1; ++ip) {
                    double p0 = edges[ip], p1 = edges[ip + 1];
                    double pmid = 0.5 * (p0 + p1);
                    int32_t regs[2] = {(pmid < th_mid) ? 1 : 0, (pmid < th_ias) ? 3 : 2};
                    double pan_val[OP_COUNT] = {0};
                    int32_t qrc = aim_quad_1d_vec(
                        NULL, p0, p1, OP_COUNT, ip_row12_theta_fn, &rcx, &row12_opts, pan_val, NULL);
                    if (qrc != AIM_OK) {
                        j_rc = qrc;
                        break;
                    }
                    for (int32_t ridx = 0; ridx < 2; ++ridx) {
                        int32_t bucket = regs[ridx];
                        for (int32_t k = 0; k < OP_COUNT; ++k) {
                            ip_dd_add_d(&slice_acc[j][bucket][k], pan_val[k]);
                        }
                    }
                }
            }
            if (j_rc != AIM_OK) {
#ifdef _OPENMP
#pragma omp critical(aim_ip_row12_rc)
#endif
                if (err_rc == AIM_OK) err_rc = j_rc;
            }
            free(ias_vals);
            free(u);
            free(uw);
        }
    }
    if (err_rc != AIM_OK) {
        free(slice_acc);
        return err_rc;
    }
    for (int32_t j = 0; j < sol->grid; ++j) {
        for (int32_t bucket = 0; bucket < 4; ++bucket) {
            for (int32_t k = 0; k < OP_COUNT; ++k) {
                ip_dd_add_d(&acc[bucket][k], slice_acc[j][bucket][k].hi);
                ip_dd_add_d(&acc[bucket][k], slice_acc[j][bucket][k].lo);
            }
        }
    }
    free(slice_acc);

    aim_dd dd_delta_a = {0.0, 0.0}, dd_delta_b = {0.0, 0.0};
    for (int32_t j = 0; j < sol->grid; ++j) {
        double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)sol->grid + 1.0);
        double a = 0.5 * R, zeta = a * (1.0 + exp(-a));
        double rad0[AIM_IP_MAX_XI], du0[AIM_IP_MAX_XI];
        double angA[AIM_IP_MAX_ETA], angB[AIM_IP_MAX_ETA], dA[AIM_IP_MAX_ETA], dB[AIM_IP_MAX_ETA];
        aim_eto_prolate_radial(sol->nxi, 0, zeta, 0.0, rad0, du0);
        aim_eto_prolate_angular(sol->neta, 0, AIM_PI, angA, dA);
        aim_eto_prolate_angular(sol->neta, 0, 0.0, angB, dB);
        double pA = 0.0, pB = 0.0;
        const double *wf = sol->wf[v] + (size_t)j * (size_t)sol->nb;
        for (int32_t p = 0; p < sol->nxi; ++p) {
            for (int32_t l = 0; l < sol->neta; ++l) {
                double c_pl = wf[p * sol->neta + l] * rad0[p];
                pA += c_pl * angA[l];
                pB += c_pl * angB[l];
            }
        }
        ip_dd_add_prod(&dd_delta_a, pA, pA);
        ip_dd_add_prod(&dd_delta_b, pB, pB);
    }

    double tot[OP_COUNT], ias_om[2][OP_COUNT], geom_om[2][OP_COUNT];
    for (int32_t k = 0; k < OP_COUNT; ++k) {
        geom_om[0][k] = ip_dd_val(acc[0][k]);
        geom_om[1][k] = ip_dd_val(acc[1][k]);
        ias_om[0][k] = ip_dd_val(acc[2][k]);
        ias_om[1][k] = ip_dd_val(acc[3][k]);
        aim_dd ts = ip_dd_two_sum(acc[2][k].hi, acc[3][k].hi);
        ip_dd_add_d(&ts, acc[2][k].lo + acc[3][k].lo);
        tot[k] = ip_dd_val(ts);
    }

    lvl->energy_nr_au = sol->E[v];
    lvl->electron_norm_omega[0] = ias_om[0][OP_NORM];
    lvl->electron_norm_omega[1] = ias_om[1][OP_NORM];
    lvl->electron_norm_sum = tot[OP_NORM];
    lvl->electron_norm_geom[0] = geom_om[0][OP_NORM];
    lvl->electron_norm_geom[1] = geom_om[1][OP_NORM];

    lvl->t_e_g_au = tot[OP_GE];
    lvl->t_e_k_au = tot[OP_KE];
    lvl->t_e_l_au = tot[OP_KE] - tot[OP_GE];
    lvl->t_a_g_au = tot[OP_GA];
    lvl->t_a_k_au = tot[OP_KA];
    lvl->t_a_l_au = tot[OP_KA] - tot[OP_GA];
    lvl->t_b_g_au = tot[OP_GB];
    lvl->t_b_k_au = tot[OP_KB];
    lvl->t_b_l_au = tot[OP_KB] - tot[OP_GB];

    ip_set_closure(&lvl->t_e, ias_om[0][OP_GE], ias_om[1][OP_GE], tot[OP_GE], geom_om[0][OP_GE], geom_om[1][OP_GE]);
    ip_set_closure(&lvl->t_a, ias_om[0][OP_GA], ias_om[1][OP_GA], tot[OP_GA], geom_om[0][OP_GA], geom_om[1][OP_GA]);
    ip_set_closure(&lvl->t_b, ias_om[0][OP_GB], ias_om[1][OP_GB], tot[OP_GB], geom_om[0][OP_GB], geom_om[1][OP_GB]);
    double t_om0 = ias_om[0][OP_GE] + ias_om[0][OP_GA] + ias_om[0][OP_GB];
    double t_om1 = ias_om[1][OP_GE] + ias_om[1][OP_GA] + ias_om[1][OP_GB];
    double t_tot = tot[OP_GE] + tot[OP_GA] + tot[OP_GB];
    ip_set_closure(&lvl->t_total, t_om0, t_om1, t_tot,
                   geom_om[0][OP_GE] + geom_om[0][OP_GA] + geom_om[0][OP_GB],
                   geom_om[1][OP_GE] + geom_om[1][OP_GA] + geom_om[1][OP_GB]);

    ip_set_closure(&lvl->v_ea, ias_om[0][OP_VEA], ias_om[1][OP_VEA], tot[OP_VEA], geom_om[0][OP_VEA], geom_om[1][OP_VEA]);
    ip_set_closure(&lvl->v_eb, ias_om[0][OP_VEB], ias_om[1][OP_VEB], tot[OP_VEB], geom_om[0][OP_VEB], geom_om[1][OP_VEB]);
    ip_set_closure(&lvl->v_ab, ias_om[0][OP_VAB], ias_om[1][OP_VAB], tot[OP_VAB], geom_om[0][OP_VAB], geom_om[1][OP_VAB]);
    double v_om0 = ias_om[0][OP_VEA] + ias_om[0][OP_VEB] + ias_om[0][OP_VAB];
    double v_om1 = ias_om[1][OP_VEA] + ias_om[1][OP_VEB] + ias_om[1][OP_VAB];
    double v_tot = tot[OP_VEA] + tot[OP_VEB] + tot[OP_VAB];
    ip_set_closure(&lvl->v_total, v_om0, v_om1, v_tot,
                   geom_om[0][OP_VEA] + geom_om[0][OP_VEB] + geom_om[0][OP_VAB],
                   geom_om[1][OP_VEA] + geom_om[1][OP_VEB] + geom_om[1][OP_VAB]);

    lvl->dilation_flux_g_omega[0] = t_om0;
    lvl->dilation_flux_g_omega[1] = t_om1;
    double k_om0 = ias_om[0][OP_KE] + ias_om[0][OP_KA] + ias_om[0][OP_KB];
    double k_om1 = ias_om[1][OP_KE] + ias_om[1][OP_KA] + ias_om[1][OP_KB];
    lvl->dilation_flux_k_omega[0] = k_om0;
    lvl->dilation_flux_k_omega[1] = k_om1;
    lvl->dilation_flux_l_omega[0] = k_om0 - t_om0;
    lvl->dilation_flux_l_omega[1] = k_om1 - t_om1;
    lvl->dilation_flux_l_surface = (k_om0 - t_om0) + (k_om1 - t_om1);

    lvl->virial_2t_plus_v_au = 2.0 * t_tot + v_tot;
    lvl->virial_abs_residual_au = fabs(lvl->virial_2t_plus_v_au);
    lvl->r_joint_au = tot[OP_R] / tot[OP_NORM];
    lvl->inv_r_joint_au = tot[OP_INVR] / tot[OP_NORM];
    lvl->jensen_gap_au = lvl->inv_r_joint_au - 1.0 / lvl->r_joint_au;

    double da = ip_dd_val(dd_delta_a), db = ip_dd_val(dd_delta_b);
    ip_set_closure(&lvl->delta_ea, da, 0.0, da, da, 0.0);
    ip_set_closure(&lvl->delta_eb, 0.0, db, db, 0.0, db);
    lvl->delta_ea_drachman = tot[OP_DR_EA];
    lvl->delta_eb_drachman = tot[OP_DR_EB];
    lvl->delta_ea_drachman_diff = da - tot[OP_DR_EA];
    lvl->delta_eb_drachman_diff = db - tot[OP_DR_EB];

    ip_set_closure(&lvl->pe4, ias_om[0][OP_PE4], ias_om[1][OP_PE4], tot[OP_PE4], geom_om[0][OP_PE4], geom_om[1][OP_PE4]);
    lvl->pe4_drachman = tot[OP_DR_PE4];
    lvl->pe4_drachman_diff = tot[OP_PE4] - tot[OP_DR_PE4];

    ip_set_closure(&lvl->pa4, ias_om[0][OP_PA4], ias_om[1][OP_PA4], tot[OP_PA4], geom_om[0][OP_PA4], geom_om[1][OP_PA4]);
    ip_set_closure(&lvl->pb4, ias_om[0][OP_PB4], ias_om[1][OP_PB4], tot[OP_PB4], geom_om[0][OP_PB4], geom_om[1][OP_PB4]);
    ip_set_closure(&lvl->r_ae, ias_om[0][OP_RAE], ias_om[1][OP_RAE], tot[OP_RAE], geom_om[0][OP_RAE], geom_om[1][OP_RAE]);
    ip_set_closure(&lvl->r_be, ias_om[0][OP_RBE], ias_om[1][OP_RBE], tot[OP_RBE], geom_om[0][OP_RBE], geom_om[1][OP_RBE]);
    ip_set_closure(&lvl->r_ab, ias_om[0][OP_RAB], ias_om[1][OP_RAB], tot[OP_RAB], geom_om[0][OP_RAB], geom_om[1][OP_RAB]);

    lvl->araki_q_ea_ibp = AIM_IP_EULER_GAMMA * da + tot[OP_QEA];
    lvl->araki_q_eb_ibp = AIM_IP_EULER_GAMMA * db + tot[OP_QEB];
    lvl->araki_q_ab = tot[OP_QAB];

    return AIM_OK;
}

static int32_t ip_araki_r_probe(double r, double *f_out, void *user)
{
    (void)user;
    f_out[0] = exp(-2.0 * r) / fmax(r, 1e-8);
    return AIM_OK;
}

static double ip_araki_punctured_ball(const aim_ip_consts *c, const aim_ip_j0_sol *sol,
                                      int32_t v, int32_t atom, double delta_val, double rho_cut)
{
    double r_edges[11] = {rho_cut, 4.0 * rho_cut, 16.0 * rho_cut, 0.015, 0.07, 0.25, 0.9, 2.8, 7.5, 18.0, 40.0};
    for (int32_t k = 1; k < 10; ++k) {
        if (r_edges[k] <= r_edges[k - 1]) r_edges[k] = 1.5 * r_edges[k - 1];
    }
    const aim_quad_1d_opts r_opts = {1e-12, 1e-12, 128, 10, 0, 9, r_edges + 1};
    int32_t n_r_araki = 0, n_mu = 0, mu_deg = 2 * sol->neta + 6;
    double *rn = NULL, *rw = NULL, *xmu = NULL, *wmu = NULL;
    int32_t rc = aim_quad_build_rule_1d(
        NULL, r_edges[0], r_edges[10], 1, ip_araki_r_probe, NULL, &r_opts,
        &n_r_araki, &rn, &rw, NULL);
    const aim_quad_1d_opts mu_opts = {1e-12, 1e-12, 32, 6, 0, 0, NULL};
    if (rc == AIM_OK && n_r_araki > 0) {
        rc = aim_quad_build_rule_1d(
            NULL, -1.0, 1.0, 1, ip_cheb_m11_probe, &mu_deg, &mu_opts,
            &n_mu, &xmu, &wmu, NULL);
    }
    if (rc != AIM_OK || n_r_araki <= 0 || n_mu <= 0) {
        free(rn); free(rw); free(xmu); free(wmu);
        return NAN;
    }

    aim_dd sum = {0.0, 0.0};
    aim_dd slice_sum[AIM_IP_MAX_GRID];
    memset(slice_sum, 0, sizeof(slice_sum));
    const double sgn = (atom == 0) ? -1.0 : 1.0;
    {
        int32_t j;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (j = 0; j < sol->grid; ++j) {
            double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)sol->grid + 1.0);
            double z0 = 0.5 * sgn * R;
            aim_dd s_j = {0.0, 0.0};
            for (int32_t ir = 0; ir < n_r_araki; ++ir) {
                double r_k = rn[ir];
                double rfac = 0.5 * rw[ir] / r_k;
                for (int32_t im = 0; im < n_mu; ++im) {
                    double mu = xmu[im];
                    double rho_cyl = r_k * sqrt(fmax(0.0, 1.0 - mu * mu));
                    double z_cyl = z0 + r_k * mu;
                    double phi = 0.0;
                    ip_eval_cyl_at_slice(c, sol, j, rho_cyl, z_cyl, v, 0, &phi, NULL);
                    ip_dd_add_prod(&s_j, rfac * wmu[im], phi * phi);
                }
            }
            slice_sum[j] = s_j;
        }
    }
    for (int32_t j = 0; j < sol->grid; ++j) {
        ip_dd_add_d(&sum, slice_sum[j].hi);
        ip_dd_add_d(&sum, slice_sum[j].lo);
    }
    free(rn);
    free(rw);
    free(xmu);
    free(wmu);
    return ip_dd_val(sum) + (log(rho_cut) + AIM_IP_EULER_GAMMA) * delta_val;
}

/* --------------------------------------------------------------------------
 * Row 3: Dynamic three-body J=1^- polar-vector Bethe logarithm solver
 *
 * Uses factored regular blocks (mrad radial x (J1_XI * J1_ETA) Sigma & Pi)
 * plus 8 * n_cusp three-body cusp-transition vectors accumulated cleanly
 * via BLAS dgemm over the quadrature grid.
 * -------------------------------------------------------------------------- */
static void ip_cusp_profile(double mu, double r, double *alpha_perp, double *alpha_par)
{
    double x = mu * r;
    double m3 = mu * mu * mu;
    if (x < 0.05) {
        double x2 = x * x, x3 = x2 * x, x4 = x3 * x;
        *alpha_perp = m3 * (0.5 / x - 1.0 / 3.0 + x / 8.0 - x2 / 30.0 + x3 / 144.0 - x4 / 840.0);
        *alpha_par = m3 * (-1.0 / 3.0 + x / 4.0 - x2 / 10.0 + x3 / 36.0 - x4 / 168.0);
    } else {
        double ex = exp(-x);
        double x3 = x * x * x;
        *alpha_perp = m3 * (1.0 - ex * (1.0 + x)) / x3;
        *alpha_par = m3 * (ex * (2.0 + 2.0 * x + x * x) - 2.0) / x3;
    }
}

static int32_t ip_init_j1_quad(int32_t neta, aim_ip_quad *q)
{
    static const double th_edges[5] = {0.0, 0.02, 0.5 * AIM_PI, AIM_PI - 0.02, AIM_PI};
    return ip_init_ang_table(neta, 5, th_edges, 1e-7, 0, 10, q);
}

typedef struct ip_bethe_k_ctx {
    int32_t       m_orth;
    double        E_ref;
    double        dE_min;
    const double *E1;
    const double *g0;
    const double *g1;
    int32_t       n_comp;
    int32_t       sub_dv;
    double        j2[4];
    double        dv[4];
} ip_bethe_k_ctx;

static int32_t ip_bethe_k_fn(double k, double *f_out, void *user)
{
    const ip_bethe_k_ctx *bc = (const ip_bethe_k_ctx *)user;
    if (bc->n_comp == 1) {
        double jk = 0.0;
        for (int32_t m = 0; m < bc->m_orth; ++m) {
            double dE = bc->E1[m] - bc->E_ref;
            if (dE > bc->dE_min) jk -= (bc->g0[m] * bc->g0[m]) / (dE + k);
        }
        double val = bc->j2[0] + k * jk;
        if (bc->sub_dv) val -= bc->dv[0] / k;
        f_out[0] = val;
        return AIM_OK;
    }
    double jk[2][2] = {{0}};
    for (int32_t m = 0; m < bc->m_orth; ++m) {
        double dE = bc->E1[m] - bc->E_ref;
        if (dE <= bc->dE_min) continue;
        double inv = -1.0 / (dE + k);
        double gm0 = bc->g0[m], gm1 = bc->g1[m];
        jk[0][0] += inv * gm0 * gm0;
        jk[0][1] += inv * gm0 * gm1;
        jk[1][0] += inv * gm1 * gm0;
        jk[1][1] += inv * gm1 * gm1;
    }
    for (int32_t x = 0; x < 2; ++x) {
        for (int32_t y = 0; y < 2; ++y) {
            int32_t idx = 2 * x + y;
            double val = bc->j2[idx] + k * jk[x][y];
            if (bc->sub_dv) val -= bc->dv[idx] / k;
            f_out[idx] = val;
        }
    }
    return AIM_OK;
}

static void ip_qr_fit4(int32_t m, const double *A_in, const double *y_in, double d_out[4])
{
    double R[32][4];
    double qy[32];
    if (m < 4 || m > 32) {
        d_out[0] = d_out[1] = d_out[2] = d_out[3] = 0.0;
        return;
    }
    for (int32_t i = 0; i < m; ++i) {
        for (int32_t c = 0; c < 4; ++c) R[i][c] = A_in[(size_t)i * 4 + (size_t)c];
        qy[i] = y_in[i];
    }
    for (int32_t j = 0; j < 4; ++j) {
        double nrm2 = 0.0;
        for (int32_t i = j; i < m; ++i) nrm2 += R[i][j] * R[i][j];
        double nrm = sqrt(nrm2);
        if (nrm < 1.0e-15) {
            d_out[0] = d_out[1] = d_out[2] = d_out[3] = 0.0;
            return;
        }
        double s = (R[j][j] >= 0.0) ? -nrm : nrm;
        double u1 = R[j][j] - s;
        double w[32] = {0};
        w[j] = 1.0;
        for (int32_t i = j + 1; i < m; ++i) w[i] = R[i][j] / u1;
        double tau = -u1 / s;
        for (int32_t c = j; c < 4; ++c) {
            double dot = 0.0;
            for (int32_t i = j; i < m; ++i) dot += w[i] * R[i][c];
            for (int32_t i = j; i < m; ++i) R[i][c] -= tau * w[i] * dot;
        }
        double ydot = 0.0;
        for (int32_t i = j; i < m; ++i) ydot += w[i] * qy[i];
        for (int32_t i = j; i < m; ++i) qy[i] -= tau * w[i] * ydot;
    }
    for (int32_t j = 3; j >= 0; --j) {
        double acc = qy[j];
        for (int32_t c = j + 1; c < 4; ++c) acc -= R[j][c] * d_out[c];
        d_out[j] = (fabs(R[j][j]) > 1.0e-15) ? (acc / R[j][j]) : 0.0;
    }
}

static int32_t ip_solve_bethe_subspace(int32_t n_sub, const double *H_sub, double *S_sub,
                                       const double *rhs_sub, int32_t *m_orth_out,
                                       double *E_out, double *g_out, int32_t g_stride)
{
    double *d_s = (double *)malloc((size_t)n_sub * sizeof(*d_s));
    double *s_ev = (double *)malloc((size_t)n_sub * sizeof(*s_ev));
    double *s_U = (double *)malloc((size_t)n_sub * (size_t)n_sub * sizeof(*s_U));
    if (!d_s || !s_ev || !s_U) {
        free(d_s);
        free(s_ev);
        free(s_U);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n_sub; ++i) {
        double sii = S_sub[(size_t)i * (size_t)n_sub + (size_t)i];
        d_s[i] = (sii > 0.0) ? (1.0 / sqrt(sii)) : 0.0;
    }
    for (int32_t i = 0; i < n_sub; ++i) {
        for (int32_t j = 0; j < n_sub; ++j) {
            S_sub[(size_t)i * (size_t)n_sub + (size_t)j] *= d_s[i] * d_s[j];
        }
    }

    int32_t rc = aim_dsyev(n_sub, S_sub, s_ev, s_U);
    if (rc != AIM_OK || !(s_ev[n_sub - 1] > 0.0)) {
        free(d_s);
        free(s_ev);
        free(s_U);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    double smax = s_ev[n_sub - 1];
    int32_t m_orth = 0;
    for (int32_t i = 0; i < n_sub; ++i) {
        if (s_ev[i] > 1.0e-11 * smax) ++m_orth;
    }
    if (m_orth < 4) {
        free(d_s);
        free(s_ev);
        free(s_U);
        return AIM_ERR_CONVERGE;
    }

    double *X = (double *)malloc((size_t)n_sub * (size_t)m_orth * sizeof(*X));
    double *T1 = (double *)malloc((size_t)n_sub * (size_t)m_orth * sizeof(*T1));
    double *H_orth = (double *)malloc((size_t)m_orth * (size_t)m_orth * sizeof(*H_orth));
    double *C1 = (double *)malloc((size_t)m_orth * (size_t)m_orth * sizeof(*C1));
    if (!X || !T1 || !H_orth || !C1) {
        free(d_s);
        free(s_ev);
        free(s_U);
        free(X);
        free(T1);
        free(H_orth);
        free(C1);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0, col = 0; i < n_sub; ++i) {
        if (s_ev[i] > 1.0e-11 * smax) {
            double inv_rt = 1.0 / sqrt(s_ev[i]);
            for (int32_t r = 0; r < n_sub; ++r) {
                X[(size_t)r * (size_t)m_orth + (size_t)col] =
                    d_s[r] * s_U[(size_t)r * (size_t)n_sub + (size_t)i] * inv_rt;
            }
            ++col;
        }
    }
    free(d_s);
    free(s_ev);
    free(s_U);

    rc = aim_dgemm(0, 0, n_sub, m_orth, n_sub, 1.0, H_sub, X, 0.0, T1);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m_orth, m_orth, n_sub, 1.0, X, T1, 0.0, H_orth);
    if (rc == AIM_OK) rc = aim_dsyev(m_orth, H_orth, E_out, C1);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_sub, m_orth, m_orth, 1.0, X, C1, 0.0, T1);
    if (rc == AIM_OK) {
        for (int32_t b = 0; b < 4; ++b) {
            const double *rb = rhs_sub + (size_t)b * (size_t)n_sub;
            double *gb = g_out + (size_t)b * (size_t)g_stride;
            for (int32_t m = 0; m < m_orth; ++m) {
                double acc = 0.0;
                for (int32_t r = 0; r < n_sub; ++r) {
                    acc += T1[(size_t)r * (size_t)m_orth + (size_t)m] * rb[r];
                }
                gb[m] = acc;
            }
        }
        *m_orth_out = m_orth;
    }
    free(X);
    free(T1);
    free(H_orth);
    free(C1);
    return rc;
}

static int32_t ip_eval_bethe_log(const aim_ip_consts *c, const aim_ip_j0_sol *sol,
                                 const aim_ip_ias *ias, const aim_ion_precision_config *cfg,
                                 aim_ion_level_report levels[2])
{
    const int32_t n_cusp = (cfg->n_j1_cusp >= 4 && cfg->n_j1_cusp <= 12) ? cfg->n_j1_cusp : 9;
    (void)cfg->n_quad_bethe;
    const int32_t nb = sol->nb, modes = sol->modes, grid = sol->grid;
    const int32_t mrad = AIM_IP_MRAD;
    const int32_t n_elec_sp = AIM_IP_J1_XI * AIM_IP_J1_ETA;
    const int32_t n_e = 2 * n_elec_sp;
    const int32_t n_reg = mrad * n_e;
    const int32_t n_env = 4;
    const int32_t n_c = n_env * 2 * n_cusp;
    const int32_t n_bas = n_reg + n_c;

    /* 1. Extract top MRAD orthonormal radial modes spanning Franck-Condon ladder */
    double *G_sine = (double *)calloc((size_t)modes * (size_t)modes, sizeof(*G_sine));
    double *S_mat = (double *)malloc((size_t)modes * (size_t)grid * sizeof(*S_mat));
    double *F_mod = (double *)malloc((size_t)grid * (size_t)nb * sizeof(*F_mod));
    double *C_proj = (double *)malloc((size_t)modes * (size_t)nb * sizeof(*C_proj));
    double *ev_rad = (double *)malloc((size_t)modes * sizeof(*ev_rad));
    double *U_rad = (double *)malloc((size_t)modes * (size_t)modes * sizeof(*U_rad));
    double *W_rad = (double *)calloc((size_t)mrad * (size_t)grid, sizeof(*W_rad));
    double *dW_rad = (double *)calloc((size_t)mrad * (size_t)grid, sizeof(*dW_rad));
    if (!G_sine || !S_mat || !F_mod || !C_proj || !ev_rad || !U_rad || !W_rad || !dW_rad) {
        free(G_sine); free(S_mat); free(F_mod); free(C_proj);
        free(ev_rad); free(U_rad); free(W_rad); free(dW_rad);
        return AIM_ERR_NOMEM;
    }
    double scale = sqrt(2.0 / ((double)grid + 1.0));
    for (int32_t a = 0; a < modes; ++a) {
        for (int32_t j = 0; j < grid; ++j) {
            double ang = AIM_PI * ((double)a + 1.0) * ((double)j + 1.0) / ((double)grid + 1.0);
            S_mat[(size_t)a * (size_t)grid + (size_t)j] = scale * sin(ang);
        }
    }
    const double w_km[4] = {1.0, 0.5, 0.25, 0.125};
    int32_t rc = AIM_OK;
    for (int32_t v = 0; v < 2 && rc == AIM_OK; ++v) {
        for (int32_t km = 0; km < 4 && rc == AIM_OK; ++km) {
            for (int32_t j = 0; j < grid; ++j) {
                double R_j = sol->lo + sol->width * ((double)j + 1.0) / ((double)grid + 1.0);
                double fac = (km == 0) ? 1.0 : pow(R_j - 2.0, (double)km);
                const double *src = sol->wf[v] + (size_t)j * (size_t)nb;
                double *dst = F_mod + (size_t)j * (size_t)nb;
                for (int32_t e = 0; e < nb; ++e) dst[e] = fac * src[e];
            }
            rc = aim_dgemm(0, 0, modes, nb, grid, 1.0, S_mat, F_mod, 0.0, C_proj);
            if (rc == AIM_OK) {
                double nrm2 = 0.0;
                const size_t n_ce = (size_t)modes * (size_t)nb;
                for (size_t i = 0; i < n_ce; ++i) nrm2 += C_proj[i] * C_proj[i];
                if (nrm2 > 1.0e-20) {
                    rc = aim_dgemm(0, 1, modes, modes, nb, w_km[km] / nrm2,
                                   C_proj, C_proj, 1.0, G_sine);
                }
            }
        }
    }
    free(S_mat);
    free(F_mod);
    free(C_proj);
    if (rc == AIM_OK) {
        for (int32_t a = 0; a < modes; ++a) {
            for (int32_t b = 0; b < a; ++b) {
                double avg = 0.5 * (G_sine[(size_t)a * (size_t)modes + (size_t)b] +
                                    G_sine[(size_t)b * (size_t)modes + (size_t)a]);
                G_sine[(size_t)a * (size_t)modes + (size_t)b] = avg;
                G_sine[(size_t)b * (size_t)modes + (size_t)a] = avg;
            }
        }
        rc = aim_dsyev(modes, G_sine, ev_rad, U_rad);
    }
    free(G_sine);
    if (rc != AIM_OK) {
        free(ev_rad); free(U_rad); free(W_rad); free(dW_rad);
        return rc;
    }
    double W_end[2][AIM_IP_MRAD];
    memset(W_end, 0, sizeof(W_end));
    for (int32_t m = 0; m < mrad; ++m) {
        int32_t col = modes - 1 - m;
        for (int32_t a = 0; a < modes; ++a) {
            double coeff = U_rad[a * modes + col];
            double k = AIM_PI * ((double)a + 1.0) / sol->width;
            W_end[0][m] += scale * k * coeff;
            W_end[1][m] += scale * k * ((a % 2) ? -1.0 : 1.0) * coeff;
            for (int32_t j = 0; j < grid; ++j) {
                double ang = AIM_PI * ((double)a + 1.0) * ((double)j + 1.0) / ((double)grid + 1.0);
                W_rad[m * grid + j] += coeff * scale * sin(ang);
                dW_rad[m * grid + j] += coeff * scale * k * cos(ang);
            }
        }
    }
    free(ev_rad);
    free(U_rad);

    /* 2. Build J=1^- angular tables + slice-packed feature BLAS buffers */
    int32_t neta_j1 = (sol->neta > AIM_IP_J1_ETA) ? sol->neta : AIM_IP_J1_ETA;
    int32_t nxi_j1 = (sol->nxi > AIM_IP_J1_XI) ? sol->nxi : AIM_IP_J1_XI;
    aim_ip_quad qj1;
    rc = ip_init_j1_quad(neta_j1, &qj1);
    if (rc != AIM_OK) {
        free(W_rad); free(dW_rad);
        return rc;
    }

    int32_t cap_pt = 0;
    double *H1 = (double *)calloc((size_t)n_bas * (size_t)n_bas, sizeof(*H1));
    double *S1 = (double *)calloc((size_t)n_bas * (size_t)n_bas, sizeof(*S1));
    double *rhs_reg = (double *)calloc(4 * (size_t)n_bas, sizeof(*rhs_reg));

    double *Fe_H0 = NULL, *Fe_H1 = NULL, *Fe_H0_slot = NULL, *Fe_S = NULL, *Ve = NULL;
    double *Fc_H = NULL, *Fc_H_s0 = NULL, *Fc_H_s1 = NULL, *Fc_S = NULL, *Vc = NULL;
    double *wt_pt = NULL, *jz_pt = NULL, *jr_pt = NULL;
    int32_t *reg_pt = NULL;

    double *L00 = (double *)malloc((size_t)n_e * (size_t)n_e * sizeof(*L00));
    double *L10 = (double *)malloc((size_t)n_e * (size_t)n_e * sizeof(*L10));
    double *L11 = (double *)malloc((size_t)n_e * (size_t)n_e * sizeof(*L11));
    double *See = (double *)malloc((size_t)n_e * (size_t)n_e * sizeof(*See));
    double *L11_blk = (double *)malloc((size_t)n_elec_sp * (size_t)n_elec_sp * sizeof(*L11_blk));
    double *K0_ce = (double *)malloc((size_t)n_c * (size_t)n_e * sizeof(*K0_ce));
    double *K1_ce = (double *)malloc((size_t)n_c * (size_t)n_e * sizeof(*K1_ce));
    double *S_ce = (double *)malloc((size_t)n_c * (size_t)n_e * sizeof(*S_ce));
    double *K1_blk = (double *)malloc((size_t)n_c * (size_t)n_elec_sp * sizeof(*K1_blk));
    double *H_cc = (double *)malloc((size_t)n_c * (size_t)n_c * sizeof(*H_cc));
    double *S_cc = (double *)malloc((size_t)n_c * (size_t)n_c * sizeof(*S_cc));
    double *rhs_slice = (double *)malloc(4 * (size_t)n_e * sizeof(*rhs_slice));

    if (!H1 || !S1 || !rhs_reg ||
        !L00 || !L10 || !L11 || !See || !L11_blk ||
        !K0_ce || !K1_ce || !S_ce || !K1_blk || !H_cc || !S_cc || !rhs_slice) {
        ip_quad_free(&qj1);
        free(W_rad); free(dW_rad); free(H1); free(S1); free(rhs_reg);
        free(L00); free(L10); free(L11); free(See); free(L11_blk);
        free(K0_ce); free(K1_ce); free(S_ce); free(K1_blk);
        free(H_cc); free(S_cc); free(rhs_slice);
        return AIM_ERR_NOMEM;
    }

    const double er[3] = {-0.5, -0.5, 1.0};
    const double nr[3] = {-1.0, 1.0, 0.0};
    const double srt2m[3] = {1.0 / sqrt(2.0 * c->mass[0]), 1.0 / sqrt(2.0 * c->mass[1]), 1.0 / sqrt(2.0 * c->mass[2])};
    double cusp_mu[AIM_IP_MAX_CUSP];
    const double mu_lo = 0.70, mu_hi = 95.0;
    for (int32_t ic = 0; ic < n_cusp; ++ic) {
        double frac = (n_cusp > 1) ? ((double)ic / (double)(n_cusp - 1)) : 0.0;
        cusp_mu[ic] = mu_lo * pow(mu_hi / mu_lo, frac);
    }

    double j2_exact[2][2] = {{0}};

    enum { AIM_IP_MAX_TILE_PTS = 512 };
    const int32_t tile_u_step = (qj1.nt > 0 && AIM_IP_MAX_TILE_PTS / qj1.nt >= 1)
                                ? (AIM_IP_MAX_TILE_PTS / qj1.nt) : 1;
    for (int32_t j = -1; j <= grid && rc == AIM_OK; ++j) {
        int32_t is_end = (j < 0 || j >= grid);
        double R = sol->lo + sol->width * ((double)j + 1.0) / ((double)grid + 1.0);
        double a = 0.5 * R, zeta = 0.0;
        int32_t n_u_j1 = 0;
        double *u = NULL, *uw = NULL;
        rc = ip_j1_radial_u_grid(R, nxi_j1, &n_u_j1, &u, &uw, &zeta);
        if (rc != AIM_OK) break;
        const int32_t max_tile_u = (n_u_j1 < tile_u_step) ? n_u_j1 : tile_u_step;
        const int32_t max_tile_pt = max_tile_u * qj1.nt;
        if (max_tile_pt > cap_pt) {
            const int32_t cap_kh = 15 * max_tile_pt;
            const int32_t cap_ks = 2 * max_tile_pt;
            const int32_t cap_kr = 3 * max_tile_pt;
            free(Fe_H0); free(Fe_H1); free(Fe_H0_slot); free(Fe_S); free(Ve);
            free(Fc_H); free(Fc_H_s0); free(Fc_H_s1); free(Fc_S); free(Vc);
            free(wt_pt); free(jz_pt); free(jr_pt); free(reg_pt);
            Fe_H0 = (double *)malloc((size_t)n_e * (size_t)cap_kh * sizeof(*Fe_H0));
            Fe_H1 = (double *)malloc((size_t)n_e * (size_t)cap_kr * sizeof(*Fe_H1));
            Fe_H0_slot = (double *)malloc((size_t)n_e * (size_t)cap_kr * sizeof(*Fe_H0_slot));
            Fe_S = (double *)malloc((size_t)n_e * (size_t)cap_ks * sizeof(*Fe_S));
            Ve = (double *)malloc((size_t)n_e * (size_t)cap_ks * sizeof(*Ve));
            Fc_H = (double *)malloc((size_t)n_c * (size_t)cap_kh * sizeof(*Fc_H));
            Fc_H_s0 = (double *)malloc((size_t)n_c * (size_t)cap_kr * sizeof(*Fc_H_s0));
            Fc_H_s1 = (double *)malloc((size_t)n_c * (size_t)cap_kr * sizeof(*Fc_H_s1));
            Fc_S = (double *)malloc((size_t)n_c * (size_t)cap_ks * sizeof(*Fc_S));
            Vc = (double *)malloc((size_t)n_c * (size_t)cap_ks * sizeof(*Vc));
            wt_pt = (double *)malloc((size_t)max_tile_pt * sizeof(*wt_pt));
            jz_pt = (double *)malloc(2u * (size_t)max_tile_pt * sizeof(*jz_pt));
            jr_pt = (double *)malloc(2u * (size_t)max_tile_pt * sizeof(*jr_pt));
            reg_pt = (int32_t *)malloc(2u * (size_t)max_tile_pt * sizeof(*reg_pt));
            if (!Fe_H0 || !Fe_H1 || !Fe_H0_slot || !Fe_S || !Ve ||
                !Fc_H || !Fc_H_s0 || !Fc_H_s1 || !Fc_S || !Vc ||
                !wt_pt || !jz_pt || !jr_pt || !reg_pt) {
                free(u); free(uw);
                rc = AIM_ERR_NOMEM;
                break;
            }
            cap_pt = max_tile_pt;
        }
        double zeta1 = 0.5 * (1.0 + (1.0 - a) * exp(-a));
        double h_end = is_end ? 0.5 : 1.0;

        memset(L11, 0, (size_t)n_e * (size_t)n_e * sizeof(*L11));
        if (!is_end) {
            memset(L00, 0, (size_t)n_e * (size_t)n_e * sizeof(*L00));
            memset(L10, 0, (size_t)n_e * (size_t)n_e * sizeof(*L10));
            memset(See, 0, (size_t)n_e * (size_t)n_e * sizeof(*See));
            memset(K0_ce, 0, (size_t)n_c * (size_t)n_e * sizeof(*K0_ce));
            memset(K1_ce, 0, (size_t)n_c * (size_t)n_e * sizeof(*K1_ce));
            memset(S_ce, 0, (size_t)n_c * (size_t)n_e * sizeof(*S_ce));
            memset(H_cc, 0, (size_t)n_c * (size_t)n_c * sizeof(*H_cc));
            memset(S_cc, 0, (size_t)n_c * (size_t)n_c * sizeof(*S_cc));
            memset(rhs_slice, 0, 4 * (size_t)n_e * sizeof(*rhs_slice));
        }

        for (int32_t iu0 = 0; iu0 < n_u_j1 && rc == AIM_OK; iu0 += tile_u_step) {
            const int32_t tile_nu = (iu0 + tile_u_step <= n_u_j1) ? tile_u_step : (n_u_j1 - iu0);
            const int32_t tile_npt = tile_nu * qj1.nt;
            const int32_t kh_cols = 15 * tile_npt;
            const int32_t ks_cols = 2 * tile_npt;
            const int32_t kr_cols = 3 * tile_npt;
            {
                int32_t ti;
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
                for (ti = 0; ti < tile_nu; ++ti) {
                    const int32_t iu = iu0 + ti;
                    double cu = cosh(u[iu]), su = sinh(u[iu]);
                    double thalf = (u[iu] < 1.0e-4) ? (0.5 * u[iu] - (u[iu] * u[iu] * u[iu]) / 24.0) : tanh(0.5 * u[iu]);
                    double rad0[AIM_IP_MAX_XI], du0[AIM_IP_MAX_XI], dz0[AIM_IP_MAX_XI];
                    double rad1[AIM_IP_J1_XI], du1[AIM_IP_J1_XI];
                    ip_eval_rad0_full(nxi_j1, zeta, u[iu], rad0, du0, NULL, dz0, NULL, NULL);
                    aim_eto_prolate_radial(AIM_IP_J1_XI, 1, zeta, u[iu], rad1, du1);

                    for (int32_t it = 0; it < qj1.nt; ++it) {
                        size_t pid = (size_t)ti * (size_t)qj1.nt + (size_t)it;
                        size_t aoff = (size_t)it * (size_t)AIM_IP_MAX_ETA;
                        double th = qj1.th[it], ct = cos(th), st = sin(th);
                        double rho = a * su * st, z = a * cu * ct;
                        double den = a * (cu * cu - ct * ct);
                        double weight = h_end * 2.0 * AIM_PI * (a * a * a) * (cu * cu - ct * ct) * su * st * uw[iu] * qj1.tw[it];
                        double rA = a * (cu + ct), rB = a * (cu - ct);
                        double V = 1.0 / R - 1.0 / rA - 1.0 / rB;
                        double sw = sqrt(weight);

                        double u_rho = cu * st / den, t_rho = su * ct / den;
                        double u_z = su * ct / den, t_z = -cu * st / den;

                        /* Regular Sigma (p = 0..J1_XI-1, q = 0..J1_ETA-1) */
                        for (int32_t p = 0; p < AIM_IP_J1_XI; ++p) {
                            double rp = rad0[p], drp = du0[p], dzp = dz0[p];
                            for (int32_t q = 0; q < AIM_IP_J1_ETA; ++q) {
                                int32_t idx = p * AIM_IP_J1_ETA + q;
                                double y = qj1.ang0[aoff + (size_t)q], dy = qj1.dang0[aoff + (size_t)q];
                                double A = rp * y;
                                double *h1 = Fe_H1 + (size_t)idx * (size_t)kr_cols + pid * 3;
                                for (int32_t s = 0; s < 3; ++s) {
                                    h1[s] = (sw * srt2m[s]) * (nr[s] * A);
                                }
                                if (!is_end) {
                                    double au = drp * y, at = rp * dy;
                                    double dAr = u_rho * au + t_rho * at;
                                    double dAz = u_z * au + t_z * at;
                                    double dAR0 = zeta1 * dzp * y - (A + rho * dAr + z * dAz) / R;
                                    double dAt = (rho * dAz - z * dAr) / R;

                                    double *srow = Fe_S + (size_t)idx * (size_t)ks_cols + pid * 2;
                                    double *vrow = Ve + (size_t)idx * (size_t)ks_cols + pid * 2;
                                    double *h0 = Fe_H0 + (size_t)idx * (size_t)kh_cols + pid * 15;
                                    double *hs = Fe_H0_slot + (size_t)idx * (size_t)kr_cols + pid * 3;
                                    srow[0] = sw * A;
                                    srow[1] = 0.0;
                                    vrow[0] = V * srow[0];
                                    vrow[1] = 0.0;
                                    for (int32_t s = 0; s < 3; ++s) {
                                        double es = er[s], rs = nr[s], f = sw * srt2m[s];
                                        double g0 = f * (es * dAz + rs * dAR0);
                                        h0[s * 5 + 0] = g0;
                                        h0[s * 5 + 1] = 0.0;
                                        h0[s * 5 + 2] = f * (es * dAr + rs * dAt);
                                        h0[s * 5 + 3] = f * ((rs / R) * A);
                                        h0[s * 5 + 4] = f * ((rs / R) * A);
                                        hs[s] = g0;
                                    }
                                }
                            }
                        }
                        /* Regular Pi */
                        for (int32_t p = 0; p < AIM_IP_J1_XI; ++p) {
                            double rp = su * rad1[p];
                            double drp = cu * rad1[p] + su * du1[p];
                            double dzp = su * (thalf / zeta) * du1[p];
                            for (int32_t q = 0; q < AIM_IP_J1_ETA; ++q) {
                                int32_t idx = n_elec_sp + p * AIM_IP_J1_ETA + q;
                                double y = qj1.ang1[aoff + (size_t)q], dy = qj1.dang1[aoff + (size_t)q];
                                double B = rp * y;
                                double *h1 = Fe_H1 + (size_t)idx * (size_t)kr_cols + pid * 3;
                                for (int32_t s = 0; s < 3; ++s) {
                                    h1[s] = (sw * srt2m[s]) * (nr[s] * B);
                                }
                                if (!is_end) {
                                    double B_over_rho = rad1[p] * qj1.ang1_reg[aoff + (size_t)q] / a;
                                    double bu = drp * y, bt = rp * dy;
                                    double dBr = u_rho * bu + t_rho * bt;
                                    double dBz = u_z * bu + t_z * bt;
                                    double dBR0 = zeta1 * dzp * y - (B + rho * dBr + z * dBz) / R;
                                    double dBt = (rho * dBz - z * dBr) / R;

                                    double *srow = Fe_S + (size_t)idx * (size_t)ks_cols + pid * 2;
                                    double *vrow = Ve + (size_t)idx * (size_t)ks_cols + pid * 2;
                                    double *h0 = Fe_H0 + (size_t)idx * (size_t)kh_cols + pid * 15;
                                    double *hs = Fe_H0_slot + (size_t)idx * (size_t)kr_cols + pid * 3;
                                    srow[0] = 0.0;
                                    srow[1] = sw * B;
                                    vrow[0] = 0.0;
                                    vrow[1] = V * srow[1];
                                    for (int32_t s = 0; s < 3; ++s) {
                                        double es = er[s], rs = nr[s], f = sw * srt2m[s];
                                        double g1 = f * (es * dBz + rs * dBR0);
                                        h0[s * 5 + 0] = 0.0;
                                        h0[s * 5 + 1] = g1;
                                        h0[s * 5 + 2] = f * (-rs * B / R);
                                        h0[s * 5 + 3] = f * (es * dBr + rs * dBt);
                                        h0[s * 5 + 4] = f * ((es - rs * z / R) * B_over_rho);
                                        hs[s] = g1;
                                    }
                                }
                            }
                        }

                        if (!is_end) {
                            aim_ip_pt6d pt0, pt1;
                            ip_eval_pt6d(sol, j, u[iu], th, rad0, du0, NULL, dz0, NULL, NULL,
                                         qj1.ang0 + aoff, qj1.dang0 + aoff, 0, 0, &pt0);
                            ip_eval_pt6d(sol, j, u[iu], th, rad0, du0, NULL, dz0, NULL, NULL,
                                         qj1.ang0 + aoff, qj1.dang0 + aoff, 1, 0, &pt1);
                            double th_ias0 = ip_ias_theta_split(ias, 0, R, u[iu]);
                            double th_ias1 = ip_ias_theta_split(ias, 1, R, u[iu]);

                            /* 4 linearly independent cusp envelopes: Psi0, Psi1, dR*Psi1, (dR^2-0.08)*Psi1 */
                            double dR_c = R - 2.1;
                            for (int32_t env = 0; env < n_env; ++env) {
                                const aim_ip_pt6d *pt = (env == 0) ? &pt0 : &pt1;
                                double wk_r = 1.0, dwk_r = 0.0;
                                if (env == 2) {
                                    wk_r = dR_c;
                                    dwk_r = 1.0;
                                } else if (env == 3) {
                                    wk_r = dR_c * dR_c - 0.08;
                                    dwk_r = 2.0 * dR_c;
                                }
                                double psi_w = wk_r * pt->psi;
                                double gw_r[3], gw_z[3];
                                for (int32_t s = 0; s < 3; ++s) {
                                    gw_r[s] = wk_r * pt->g[s][0];
                                    gw_z[s] = wk_r * pt->g[s][1] + dwk_r * nr[s] * pt->psi;
                                }
                                for (int32_t at = 0; at < 2; ++at) {
                                    double r_a = (at == 0) ? rA : rB;
                                    double dz_a = z - ((at == 0) ? -a : a);
                                    double dhz = dz_a / r_a, dhr = rho / r_a;
                                    for (int32_t ic = 0; ic < n_cusp; ++ic) {
                                        int32_t ck = (env * 2 + at) * n_cusp + ic;
                                        double a_perp = 0.0, a_par = 0.0;
                                        ip_cusp_profile(cusp_mu[ic], r_a, &a_perp, &a_par);
                                        double Bz = psi_w * a_perp * dz_a, Br = psi_w * a_perp * rho;
                                        double *sc = Fc_S + (size_t)ck * (size_t)ks_cols + pid * 2;
                                        double *vc = Vc + (size_t)ck * (size_t)ks_cols + pid * 2;
                                        double *hc = Fc_H + (size_t)ck * (size_t)kh_cols + pid * 15;
                                        double *fc0 = Fc_H_s0 + (size_t)ck * (size_t)kr_cols + pid * 3;
                                        double *fc1 = Fc_H_s1 + (size_t)ck * (size_t)kr_cols + pid * 3;
                                        sc[0] = sw * Bz;
                                        sc[1] = sw * Br;
                                        vc[0] = V * sc[0];
                                        vc[1] = V * sc[1];
                                        double dap = a_par - a_perp;
                                        double m_zz = a_perp + dap * dhz * dhz;
                                        double m_zx = dap * dhz * dhr;
                                        double m_xx = a_perp + dap * dhr * dhr;
                                        for (int32_t s = 0; s < 3; ++s) {
                                            double cas = (at == s) ? -1.0 : ((s == 2) ? 1.0 : 0.0);
                                            double fs = sw * srt2m[s];
                                            double gzz = fs * (gw_z[s] * a_perp * dz_a + psi_w * cas * m_zz);
                                            double gzx = fs * (gw_z[s] * a_perp * rho + psi_w * cas * m_zx);
                                            double gxz = fs * (gw_r[s] * a_perp * dz_a + psi_w * cas * m_zx);
                                            double gxx = fs * (gw_r[s] * a_perp * rho + psi_w * cas * m_xx);
                                            double gyy = fs * (psi_w * cas * a_perp);
                                            hc[s * 5 + 0] = gzz;
                                            hc[s * 5 + 1] = gzx;
                                            hc[s * 5 + 2] = gxz;
                                            hc[s * 5 + 3] = gxx;
                                            hc[s * 5 + 4] = gyy;
                                            fc0[s] = gzz;
                                            fc1[s] = gzx;
                                        }
                                    }
                                }
                            }

                            wt_pt[pid] = weight;
                            for (int32_t v = 0; v < 2; ++v) {
                                const aim_ip_pt6d *pt = (v == 0) ? &pt0 : &pt1;
                                double jz = 0.0, jr = 0.0;
                                for (int32_t s = 0; s < 3; ++s) {
                                    double fac = c->charge[s] / c->mass[s];
                                    jr += fac * pt->g[s][0];
                                    jz += fac * pt->g[s][1];
                                }
                                jz_pt[2u * pid + (size_t)v] = jz;
                                jr_pt[2u * pid + (size_t)v] = jr;
                                reg_pt[2u * pid + (size_t)v] = (th < ((v == 0) ? th_ias0 : th_ias1)) ? 1 : 0;
                            }
                        }
                    }
                }
            }

            if (!is_end) {
                /* Accumulate exact <J^2> and basin-split RHS projections in deterministic point order */
                for (size_t pid = 0; pid < (size_t)tile_npt; ++pid) {
                    double weight = wt_pt[pid];
                    double sw = sqrt(weight);
                    for (int32_t v = 0; v < 2; ++v) {
                        double jz = jz_pt[2u * pid + (size_t)v];
                        double jr = jr_pt[2u * pid + (size_t)v];
                        int32_t reg = reg_pt[2u * pid + (size_t)v];
                        j2_exact[v][reg] += weight * (jz * jz + jr * jr);
                        double sw_jz = sw * jz, sw_jr = sw * jr;
                        double *rdst_e = rhs_slice + (size_t)(v * 2 + reg) * (size_t)n_e;
                        for (int32_t a_e = 0; a_e < n_e; ++a_e) {
                            const double *srow = Fe_S + (size_t)a_e * (size_t)ks_cols + pid * 2;
                            rdst_e[a_e] += sw_jz * srow[0] + sw_jr * srow[1];
                        }
                        double *rdst_c = rhs_reg + (size_t)(v * 2 + reg) * (size_t)n_bas + (size_t)n_reg;
                        for (int32_t ck = 0; ck < n_c; ++ck) {
                            const double *sc = Fc_S + (size_t)ck * (size_t)ks_cols + pid * 2;
                            rdst_c[ck] += sw_jz * sc[0] + sw_jr * sc[1];
                        }
                    }
                }
            }

            /* Tile-level BLAS dgemm contractions accumulated across radial tiles */
            rc = aim_dgemm(0, 1, n_elec_sp, n_elec_sp, kr_cols, 1.0, Fe_H1, Fe_H1, 0.0, L11_blk);
            if (rc == AIM_OK) {
                for (int32_t p = 0; p < n_elec_sp; ++p)
                    for (int32_t q = 0; q < n_elec_sp; ++q)
                        L11[(size_t)p * (size_t)n_e + (size_t)q] += L11_blk[(size_t)p * (size_t)n_elec_sp + (size_t)q];
                rc = aim_dgemm(0, 1, n_elec_sp, n_elec_sp, kr_cols, 1.0,
                               Fe_H1 + (size_t)n_elec_sp * (size_t)kr_cols,
                               Fe_H1 + (size_t)n_elec_sp * (size_t)kr_cols, 0.0, L11_blk);
            }
            if (rc == AIM_OK) {
                for (int32_t p = 0; p < n_elec_sp; ++p)
                    for (int32_t q = 0; q < n_elec_sp; ++q)
                        L11[(size_t)(n_elec_sp + p) * (size_t)n_e + (size_t)(n_elec_sp + q)] +=
                            L11_blk[(size_t)p * (size_t)n_elec_sp + (size_t)q];
            }

            if (!is_end && rc == AIM_OK) {
                rc = aim_dgemm(0, 1, n_e, n_e, kh_cols, 1.0, Fe_H0, Fe_H0, 1.0, L00);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_e, n_e, ks_cols, 1.0, Ve, Fe_S, 1.0, L00);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_e, n_e, ks_cols, 1.0, Fe_S, Fe_S, 1.0, See);

                if (rc == AIM_OK) {
                    rc = aim_dgemm(0, 1, n_elec_sp, n_elec_sp, kr_cols, 1.0, Fe_H1, Fe_H0_slot, 0.0, L11_blk);
                }
                if (rc == AIM_OK) {
                    for (int32_t p = 0; p < n_elec_sp; ++p)
                        for (int32_t q = 0; q < n_elec_sp; ++q)
                            L10[(size_t)p * (size_t)n_e + (size_t)q] += L11_blk[(size_t)p * (size_t)n_elec_sp + (size_t)q];
                    rc = aim_dgemm(0, 1, n_elec_sp, n_elec_sp, kr_cols, 1.0,
                                   Fe_H1 + (size_t)n_elec_sp * (size_t)kr_cols,
                                   Fe_H0_slot + (size_t)n_elec_sp * (size_t)kr_cols, 0.0, L11_blk);
                }
                if (rc == AIM_OK) {
                    for (int32_t p = 0; p < n_elec_sp; ++p)
                        for (int32_t q = 0; q < n_elec_sp; ++q)
                            L10[(size_t)(n_elec_sp + p) * (size_t)n_e + (size_t)(n_elec_sp + q)] +=
                                L11_blk[(size_t)p * (size_t)n_elec_sp + (size_t)q];
                }

                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_c, n_e, kh_cols, 1.0, Fc_H, Fe_H0, 1.0, K0_ce);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_c, n_e, ks_cols, 1.0, Vc, Fe_S, 1.0, K0_ce);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_c, n_e, ks_cols, 1.0, Fc_S, Fe_S, 1.0, S_ce);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_c, n_c, kh_cols, 1.0, Fc_H, Fc_H, 1.0, H_cc);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_c, n_c, ks_cols, 1.0, Vc, Fc_S, 1.0, H_cc);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_c, n_c, ks_cols, 1.0, Fc_S, Fc_S, 1.0, S_cc);

                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_c, n_elec_sp, kr_cols, 1.0, Fc_H_s0, Fe_H1, 0.0, K1_blk);
                if (rc == AIM_OK) {
                    for (int32_t ck = 0; ck < n_c; ++ck)
                        for (int32_t q = 0; q < n_elec_sp; ++q)
                            K1_ce[(size_t)ck * (size_t)n_e + (size_t)q] +=
                                K1_blk[(size_t)ck * (size_t)n_elec_sp + (size_t)q];
                    rc = aim_dgemm(0, 1, n_c, n_elec_sp, kr_cols, 1.0, Fc_H_s1,
                                   Fe_H1 + (size_t)n_elec_sp * (size_t)kr_cols, 0.0, K1_blk);
                }
                if (rc == AIM_OK) {
                    for (int32_t ck = 0; ck < n_c; ++ck)
                        for (int32_t q = 0; q < n_elec_sp; ++q)
                            K1_ce[(size_t)ck * (size_t)n_e + (size_t)(n_elec_sp + q)] +=
                                K1_blk[(size_t)ck * (size_t)n_elec_sp + (size_t)q];
                }
            }
        }
        free(u);
        free(uw);
        if (rc != AIM_OK) break;

        /* Contract slice j matrices with (W_rad, dW_rad) into global H1, S1, rhs_reg */
        for (int32_t alpha = 0; alpha < mrad; ++alpha) {
            double wr_a = is_end ? 0.0 : W_rad[alpha * grid + j];
            double dwr_a = is_end ? W_end[j < 0 ? 0 : 1][alpha] : dW_rad[alpha * grid + j];
            for (int32_t beta = 0; beta <= alpha; ++beta) {
                double wr_b = is_end ? 0.0 : W_rad[beta * grid + j];
                double dwr_b = is_end ? W_end[j < 0 ? 0 : 1][beta] : dW_rad[beta * grid + j];
                double w_ab = wr_a * wr_b, dw_ab = dwr_a * dwr_b;
                double d_ab = dwr_a * wr_b, d_ba = wr_a * dwr_b;
                for (int32_t ae = 0; ae < n_e; ++ae) {
                    int32_t row = alpha * n_e + ae;
                    int32_t bmax = (alpha == beta) ? ae + 1 : n_e;
                    for (int32_t be = 0; be < bmax; ++be) {
                        int32_t col = beta * n_e + be;
                        size_t ab_e = (size_t)ae * (size_t)n_e + (size_t)be;
                        size_t ba_e = (size_t)be * (size_t)n_e + (size_t)ae;
                        double hval = is_end ? (dw_ab * L11[ab_e])
                                             : (w_ab * L00[ab_e] + d_ab * L10[ab_e] +
                                                d_ba * L10[ba_e] + dw_ab * L11[ab_e]);
                        size_t rc_ij = (size_t)row * (size_t)n_bas + (size_t)col;
                        size_t rc_ji = (size_t)col * (size_t)n_bas + (size_t)row;
                        H1[rc_ij] += hval;
                        if (rc_ij != rc_ji) H1[rc_ji] += hval;
                        if (!is_end) {
                            double sval = w_ab * See[ab_e];
                            S1[rc_ij] += sval;
                            if (rc_ij != rc_ji) S1[rc_ji] += sval;
                        }
                    }
                }
            }
            if (!is_end) {
                for (int32_t ck = 0; ck < n_c; ++ck) {
                    int32_t row_c = n_reg + ck;
                    for (int32_t ae = 0; ae < n_e; ++ae) {
                        int32_t col_e = alpha * n_e + ae;
                        double hval = wr_a * K0_ce[(size_t)ck * (size_t)n_e + (size_t)ae] +
                                      dwr_a * K1_ce[(size_t)ck * (size_t)n_e + (size_t)ae];
                        double sval = wr_a * S_ce[(size_t)ck * (size_t)n_e + (size_t)ae];
                        H1[(size_t)row_c * (size_t)n_bas + (size_t)col_e] += hval;
                        H1[(size_t)col_e * (size_t)n_bas + (size_t)row_c] += hval;
                        S1[(size_t)row_c * (size_t)n_bas + (size_t)col_e] += sval;
                        S1[(size_t)col_e * (size_t)n_bas + (size_t)row_c] += sval;
                    }
                }
                for (int32_t b = 0; b < 4; ++b) {
                    double *dst = rhs_reg + (size_t)b * (size_t)n_bas + (size_t)alpha * (size_t)n_e;
                    const double *src = rhs_slice + (size_t)b * (size_t)n_e;
                    for (int32_t ae = 0; ae < n_e; ++ae) dst[ae] += wr_a * src[ae];
                }
            }
        }
        if (!is_end) {
            for (int32_t c1 = 0; c1 < n_c; ++c1)
                for (int32_t c2 = 0; c2 <= c1; ++c2) {
                    int32_t r1 = n_reg + c1, r2 = n_reg + c2;
                    double hv = H_cc[(size_t)c1 * (size_t)n_c + (size_t)c2];
                    double sv_c = S_cc[(size_t)c1 * (size_t)n_c + (size_t)c2];
                    H1[(size_t)r1 * (size_t)n_bas + (size_t)r2] += hv;
                    S1[(size_t)r1 * (size_t)n_bas + (size_t)r2] += sv_c;
                    if (r1 != r2) {
                        H1[(size_t)r2 * (size_t)n_bas + (size_t)r1] += hv;
                        S1[(size_t)r2 * (size_t)n_bas + (size_t)r1] += sv_c;
                    }
                }
        }
    }

    ip_quad_free(&qj1);
    free(Fe_H0); free(Fe_H1); free(Fe_H0_slot); free(Fe_S); free(Ve);
    free(Fc_H); free(Fc_H_s0); free(Fc_H_s1); free(Fc_S); free(Vc);
    free(wt_pt); free(jz_pt); free(jr_pt); free(reg_pt);
    free(L00); free(L10); free(L11); free(See); free(L11_blk);
    free(K0_ce); free(K1_ce); free(S_ce); free(K1_blk);
    free(H_cc); free(S_cc); free(rhs_slice); free(W_rad); free(dW_rad);
    if (rc != AIM_OK) {
        free(H1); free(S1); free(rhs_reg);
        return rc;
    }

    /* 3. Diagonally preconditioned canonical orthogonalization of S1
     *    (block-diagonalized by exact P_AB parity on homonuclear H2+) */
    double *E1 = (double *)malloc((size_t)n_bas * sizeof(*E1));
    double *proj_g = (double *)malloc(4 * (size_t)n_bas * sizeof(*proj_g));
    if (!E1 || !proj_g) {
        free(H1); free(S1); free(rhs_reg); free(E1); free(proj_g);
        return AIM_ERR_NOMEM;
    }
    int32_t m_orth = 0;
    if (c->is_hd) {
        rc = ip_solve_bethe_subspace(n_bas, H1, S1, rhs_reg, &m_orth, E1, proj_g, n_bas);
    } else {
        const double inv_rt2 = sqrt(0.5);
        for (int32_t env = 0; env < n_env; ++env) {
            for (int32_t ic = 0; ic < n_cusp; ++ic) {
                int32_t rA = n_reg + (env * 2 + 0) * n_cusp + ic;
                int32_t rB = n_reg + (env * 2 + 1) * n_cusp + ic;
                for (int32_t col = 0; col < n_bas; ++col) {
                    size_t ia = (size_t)rA * (size_t)n_bas + (size_t)col;
                    size_t ib = (size_t)rB * (size_t)n_bas + (size_t)col;
                    double ha = H1[ia], hb = H1[ib];
                    H1[ia] = inv_rt2 * (ha + hb);
                    H1[ib] = inv_rt2 * (ha - hb);
                    double sa = S1[ia], sb = S1[ib];
                    S1[ia] = inv_rt2 * (sa + sb);
                    S1[ib] = inv_rt2 * (sa - sb);
                }
                for (int32_t b = 0; b < 4; ++b) {
                    double *rb = rhs_reg + (size_t)b * (size_t)n_bas;
                    double va = rb[rA], vb = rb[rB];
                    rb[rA] = inv_rt2 * (va + vb);
                    rb[rB] = inv_rt2 * (va - vb);
                }
            }
        }
        for (int32_t env = 0; env < n_env; ++env) {
            for (int32_t ic = 0; ic < n_cusp; ++ic) {
                int32_t rA = n_reg + (env * 2 + 0) * n_cusp + ic;
                int32_t rB = n_reg + (env * 2 + 1) * n_cusp + ic;
                for (int32_t row = 0; row < n_bas; ++row) {
                    size_t ia = (size_t)row * (size_t)n_bas + (size_t)rA;
                    size_t ib = (size_t)row * (size_t)n_bas + (size_t)rB;
                    double ha = H1[ia], hb = H1[ib];
                    H1[ia] = inv_rt2 * (ha + hb);
                    H1[ib] = inv_rt2 * (ha - hb);
                    double sa = S1[ia], sb = S1[ib];
                    S1[ia] = inv_rt2 * (sa + sb);
                    S1[ib] = inv_rt2 * (sa - sb);
                }
            }
        }

        int32_t *par = (int32_t *)malloc((size_t)n_bas * sizeof(*par));
        int32_t *idx_sub = (int32_t *)malloc((size_t)n_bas * sizeof(*idx_sub));
        double *H_sub = (double *)malloc((size_t)n_bas * (size_t)n_bas * sizeof(*H_sub));
        double *S_sub = (double *)malloc((size_t)n_bas * (size_t)n_bas * sizeof(*S_sub));
        double *rhs_sub = (double *)malloc(4 * (size_t)n_bas * sizeof(*rhs_sub));
        if (!par || !idx_sub || !H_sub || !S_sub || !rhs_sub) {
            free(par); free(idx_sub); free(H_sub); free(S_sub); free(rhs_sub);
            free(H1); free(S1); free(rhs_reg); free(E1); free(proj_g);
            return AIM_ERR_NOMEM;
        }
        for (int32_t alpha = 0; alpha < mrad; ++alpha) {
            int32_t base = alpha * n_e;
            for (int32_t p = 0; p < AIM_IP_J1_XI; ++p) {
                for (int32_t q = 0; q < AIM_IP_J1_ETA; ++q) {
                    par[base + p * AIM_IP_J1_ETA + q] = (q % 2 == 0) ? -1 : 1;
                    par[base + n_elec_sp + p * AIM_IP_J1_ETA + q] = (q % 2 == 0) ? 1 : -1;
                }
            }
        }
        for (int32_t env = 0; env < n_env; ++env) {
            for (int32_t ic = 0; ic < n_cusp; ++ic) {
                par[n_reg + (env * 2 + 0) * n_cusp + ic] = 1;
                par[n_reg + (env * 2 + 1) * n_cusp + ic] = -1;
            }
        }
        for (int32_t v = 0; v < 2; ++v) {
            double *rA_vec = rhs_reg + (size_t)(2 * v + 0) * (size_t)n_bas;
            double *rB_vec = rhs_reg + (size_t)(2 * v + 1) * (size_t)n_bas;
            for (int32_t r = 0; r < n_bas; ++r) {
                double ps = (double)par[r];
                double avg = 0.5 * (rA_vec[r] + ps * rB_vec[r]);
                rA_vec[r] = avg;
                rB_vec[r] = ps * avg;
            }
            double javg = 0.5 * (j2_exact[v][0] + j2_exact[v][1]);
            j2_exact[v][0] = javg;
            j2_exact[v][1] = javg;
        }

        const int32_t par_list[2] = {1, -1};
        for (int32_t ipar = 0; ipar < 2 && rc == AIM_OK; ++ipar) {
            int32_t target_par = par_list[ipar], n_sub = 0;
            for (int32_t r = 0; r < n_bas; ++r) {
                if (par[r] == target_par) idx_sub[n_sub++] = r;
            }
            for (int32_t i = 0; i < n_sub; ++i) {
                int32_t ri = idx_sub[i];
                for (int32_t j = 0; j <= i; ++j) {
                    int32_t rj = idx_sub[j];
                    size_t ij_s = (size_t)i * (size_t)n_sub + (size_t)j;
                    size_t ji_s = (size_t)j * (size_t)n_sub + (size_t)i;
                    double hv = 0.5 * (H1[(size_t)ri * (size_t)n_bas + (size_t)rj] +
                                       H1[(size_t)rj * (size_t)n_bas + (size_t)ri]);
                    double sv = 0.5 * (S1[(size_t)ri * (size_t)n_bas + (size_t)rj] +
                                       S1[(size_t)rj * (size_t)n_bas + (size_t)ri]);
                    H_sub[ij_s] = H_sub[ji_s] = hv;
                    S_sub[ij_s] = S_sub[ji_s] = sv;
                }
            }
            for (int32_t b = 0; b < 4; ++b) {
                const double *src = rhs_reg + (size_t)b * (size_t)n_bas;
                double *dst = rhs_sub + (size_t)b * (size_t)n_sub;
                for (int32_t i = 0; i < n_sub; ++i) dst[i] = src[idx_sub[i]];
            }
            int32_t m_sub = 0;
            rc = ip_solve_bethe_subspace(n_sub, H_sub, S_sub, rhs_sub, &m_sub,
                                         E1 + m_orth, proj_g + m_orth, n_bas);
            if (rc == AIM_OK) {
                for (int32_t v = 0; v < 2; ++v) {
                    const double *gA = proj_g + (size_t)(2 * v + 0) * (size_t)n_bas + (size_t)m_orth;
                    double *gB = proj_g + (size_t)(2 * v + 1) * (size_t)n_bas + (size_t)m_orth;
                    for (int32_t m = 0; m < m_sub; ++m) {
                        gB[m] = (double)target_par * gA[m];
                    }
                }
                m_orth += m_sub;
            }
        }
        free(par);
        free(idx_sub);
        free(H_sub);
        free(S_sub);
        free(rhs_sub);
    }
    free(H1);
    free(S1);
    free(rhs_reg);
    if (rc == AIM_OK && m_orth < 8) rc = AIM_ERR_CONVERGE;
    if (rc != AIM_OK) {
        free(E1);
        free(proj_g);
        return rc;
    }

    /* 4. Photon-energy quadrature + exact UV counterterm & tail fit */
    const double E_h = 0.5;
    const double l1_def = (cfg->bethe_lambda1_au > 5.0) ? cfg->bethe_lambda1_au : 30.0;
    const double l2_def = (cfg->bethe_lambda2_au > l1_def + 5.0) ? cfg->bethe_lambda2_au : (2.0 * l1_def);
    const double lam_list[2] = {l1_def, l2_def};

    for (int32_t v = 0; v < 2; ++v) {
        aim_ion_level_report *lvl = &levels[v];
        const double Ev = sol->E[v];
        const double da = lvl->delta_ea.total, db = lvl->delta_eb.total;
        const double coeffA = 1.0 + 1.0 / c->mass[0], coeffB = 1.0 + 1.0 / c->mass[1];
        const double dv_a = 2.0 * AIM_PI * coeffA * coeffA * da;
        const double dv_b = 2.0 * AIM_PI * coeffB * coeffB * db;
        const double dv_tot = dv_a + dv_b;
        const double dv_vec[2] = {dv_a, dv_b};

        const double *gA = proj_g + (size_t)(2 * v + 0) * (size_t)n_bas;
        const double *gB = proj_g + (size_t)(2 * v + 1) * (size_t)n_bas;
        const double *gX[2] = {gA, gB};

        double pole_num[2][2] = {{0}};
        double j2_perp_proj[2][2] = {{0}}, dv_perp_proj[2][2] = {{0}};
        double j2_proj_tot = 0.0, pole_j2_tot = 0.0, pole_dv_tot = 0.0;
        for (int32_t m = 0; m < m_orth; ++m) {
            double dE = E1[m] - Ev;
            double gm[2] = {gA[m], gB[m]};
            double gt = gm[0] + gm[1];
            j2_proj_tot += gt * gt;
            if (dE <= 0.05) {
                pole_j2_tot += gt * gt;
                pole_dv_tot += gt * gt * dE;
                if (fabs(dE) > 1.0e-12) {
                    for (int32_t x = 0; x < 2; ++x)
                        for (int32_t y = 0; y < 2; ++y)
                            pole_num[x][y] += -gm[x] * gm[y] * dE * log(fabs(dE) / E_h);
                }
            } else {
                for (int32_t x = 0; x < 2; ++x) {
                    for (int32_t y = 0; y < 2; ++y) {
                        j2_perp_proj[x][y] += gm[x] * gm[y];
                        dv_perp_proj[x][y] += gm[x] * gm[y] * dE;
                    }
                }
            }
        }
        double j2_ex_tot = j2_exact[v][0] + j2_exact[v][1];
        double j2_perp_exact = j2_ex_tot - pole_j2_tot;
        double dv_perp_exact = dv_tot - pole_dv_tot;
        double j2_perp_proj_sum = j2_perp_proj[0][0] + j2_perp_proj[0][1] +
                                  j2_perp_proj[1][0] + j2_perp_proj[1][1];
        double dv_perp_proj_sum = dv_perp_proj[0][0] + dv_perp_proj[0][1] +
                                  dv_perp_proj[1][0] + dv_perp_proj[1][1];
        double j2_pair[2][2], dv_pair[2][2];
        for (int32_t x = 0; x < 2; ++x) {
            for (int32_t y = 0; y < 2; ++y) {
                double w_cusp = (x == y && dv_tot > 0.0) ? (dv_vec[x] / dv_tot) : 0.0;
                j2_pair[x][y] = j2_perp_proj[x][y] + w_cusp * (j2_perp_exact - j2_perp_proj_sum);
                dv_pair[x][y] = dv_perp_proj[x][y] + w_cusp * (dv_perp_exact - dv_perp_proj_sum);
            }
        }

        lvl->bethe_j2_au = j2_ex_tot;
        lvl->bethe_dv_au = dv_tot;
        lvl->bethe_dv_ratio_diff = j2_proj_tot - j2_ex_tot;

        double betas_lam[2] = {0.0, 0.0};
        for (int32_t ilam = 0; ilam < 2; ++ilam) {
            double Lambda = lam_list[ilam];
            const double low_edges[4] = {0.0, 0.01, 0.08, E_h};
            double med_edges[7];
            med_edges[0] = E_h;
            for (int32_t ip = 1; ip <= 6; ++ip)
                med_edges[ip] = E_h * pow(Lambda / E_h, (double)ip / 6.0);

            double num_low[2][2] = {{0}}, num_med[2][2] = {{0}}, num_tail[2][2] = {{0}};
            for (int32_t x = 0; x < 2; ++x)
                for (int32_t y = 0; y < 2; ++y)
                    num_low[x][y] = pole_num[x][y];

            ip_bethe_k_ctx bk = {
                m_orth, Ev, 0.05, E1, gA, gB, 4, 0,
                {j2_pair[0][0], j2_pair[0][1], j2_pair[1][0], j2_pair[1][1]},
                {dv_pair[0][0], dv_pair[0][1], dv_pair[1][0], dv_pair[1][1]}
            };
            const aim_quad_1d_opts bk_low_opts = {1e-12, 1e-12, 64, 8, 1, 2, low_edges + 1};
            double k_low_res[4] = {0};
            rc = aim_quad_1d_vec(NULL, 0.0, E_h, 4, ip_bethe_k_fn, &bk, &bk_low_opts, k_low_res, NULL);
            if (rc == AIM_OK) {
                bk.sub_dv = 1;
                const aim_quad_1d_opts bk_med_opts = {1e-12, 1e-12, 64, 8, 1, 5, med_edges + 1};
                double k_med_res[4] = {0};
                rc = aim_quad_1d_vec(NULL, E_h, Lambda, 4, ip_bethe_k_fn, &bk, &bk_med_opts, k_med_res, NULL);
                if (rc == AIM_OK) {
                    for (int32_t x = 0; x < 2; ++x) {
                        for (int32_t y = 0; y < 2; ++y) {
                            num_low[x][y] += k_low_res[2 * x + y];
                            num_med[x][y] += k_med_res[2 * x + y];
                        }
                    }
                }
            }
            if (rc != AIM_OK) {
                free(E1);
                free(proj_g);
                return rc;
            }

            const int32_t nfit = 24;
            double fit_k[24], fit_rem[2][2][24];
            for (int32_t ik = 0; ik < nfit; ++ik) {
                double k = Lambda * (0.50 + 0.50 * (double)ik / (double)(nfit - 1));
                fit_k[ik] = k;
                double jk[2][2] = {{0}};
                for (int32_t m = 0; m < m_orth; ++m) {
                    double dE = E1[m] - Ev;
                    if (dE <= 0.05) continue;
                    double inv = -1.0 / (dE + k);
                    for (int32_t x = 0; x < 2; ++x)
                        for (int32_t y = 0; y < 2; ++y)
                            jk[x][y] += inv * gX[x][m] * gX[y][m];
                }
                for (int32_t x = 0; x < 2; ++x) {
                    for (int32_t y = 0; y < 2; ++y) {
                        double jpos_xy = dv_pair[x][y] / k - (j2_pair[x][y] + k * jk[x][y]);
                        fit_rem[x][y][ik] = jpos_xy * k * k;
                    }
                }
            }
            for (int32_t x = 0; x < 2; ++x) {
                for (int32_t y = 0; y < 2; ++y) {
                    double mu_ex = (x == 0) ? (c->mass[0] / (1.0 + c->mass[0])) : (c->mass[1] / (1.0 + c->mass[1]));
                    double c_half = (x == y) ? (2.0 * sqrt(2.0 * mu_ex) * dv_vec[x]) : 0.0;
                    double c_ln = (x == y) ? (-2.0 * mu_ex * dv_vec[x]) : 0.0;
                    double A_fit[24][4];
                    double y_fit[24];
                    for (int32_t ik = 0; ik < nfit; ++ik) {
                        double k = fit_k[ik];
                        double u_fit = 1.0 / sqrt(k);
                        A_fit[ik][0] = 1.0;
                        A_fit[ik][1] = u_fit;
                        A_fit[ik][2] = u_fit * u_fit * log(k);
                        A_fit[ik][3] = u_fit * u_fit;
                        y_fit[ik] = fit_rem[x][y][ik] - c_half * sqrt(k) - c_ln * log(k);
                    }
                    double dc[4] = {0};
                    ip_qr_fit4(nfit, &A_fit[0][0], y_fit, dc);
                    double tail_mag = 2.0 * c_half / sqrt(Lambda) +
                                      c_ln * (log(Lambda) + 1.0) / Lambda +
                                      dc[0] / Lambda +
                                      (2.0 / 3.0) * dc[1] / (Lambda * sqrt(Lambda)) +
                                      dc[2] * (2.0 * log(Lambda) + 1.0) / (4.0 * Lambda * Lambda) +
                                      dc[3] / (2.0 * Lambda * Lambda);
                    num_tail[x][y] = -tail_mag;
                }
            }

            double ntot_lam = 0.0;
            for (int32_t x = 0; x < 2; ++x)
                for (int32_t y = 0; y < 2; ++y)
                    ntot_lam += num_low[x][y] + num_med[x][y] + num_tail[x][y];
            betas_lam[ilam] = -ntot_lam / dv_tot;

            if (ilam == 1) {
                double low_tot = 0.0, med_tot = 0.0, tail_tot = 0.0, pair_sum = 0.0;
                for (int32_t x = 0; x < 2; ++x) {
                    for (int32_t y = 0; y < 2; ++y) {
                        low_tot += num_low[x][y];
                        med_tot += num_med[x][y];
                        tail_tot += num_tail[x][y];
                        double nxy = num_low[x][y] + num_med[x][y] + num_tail[x][y];
                        lvl->bethe_chi_pair[x][y] = -nxy / dv_tot;
                        pair_sum += lvl->bethe_chi_pair[x][y];
                    }
                }
                lvl->bethe_low_int_au = low_tot;
                lvl->bethe_med_int_au = med_tot;
                lvl->bethe_tail_int_au = tail_tot;
                lvl->bethe_chi_pair_sum = pair_sum;
                lvl->bethe_lnk0_3body = -(low_tot + med_tot + tail_tot) / dv_tot;
                lvl->bethe_chi_pair_residual = pair_sum - lvl->bethe_lnk0_3body;
            }
        }
        lvl->bethe_lnk0_lambda1 = betas_lam[0];
        lvl->bethe_lnk0_lambda2 = betas_lam[1];
        lvl->bethe_cutoff_match_diff = betas_lam[1] - betas_lam[0];
    }

    free(E1);
    free(proj_g);
    return AIM_OK;
}

static int32_t ip_eval_fixed_bo_bethe(double R_cl, int32_t n_cusp_in, double *beta_bo_out)
{
    const int32_t nxi0 = 12, neta0 = 10, nb0 = nxi0 * neta0;
    const int32_t nxi1 = 11, neta1 = 8, n_cusp = (n_cusp_in >= 4 && n_cusp_in <= 12) ? n_cusp_in : 9;
    const int32_t n_bas = nxi1 * neta1 + nxi1 * neta1 + 2 * n_cusp;
    double a = 0.5 * R_cl, zeta = 0.0;
    int32_t n_u_j1 = 0;
    double *u = NULL, *uw = NULL;
    int32_t rc = ip_j1_radial_u_grid(R_cl, nxi1, &n_u_j1, &u, &uw, &zeta);
    if (rc != AIM_OK) return rc;
    aim_ip_quad qj1;
    rc = ip_init_j1_quad(neta0, &qj1);
    if (rc != AIM_OK) { free(u); free(uw); return rc; }

    double *H0 = (double *)calloc((size_t)nb0 * (size_t)nb0, sizeof(*H0));
    double *S0 = (double *)calloc((size_t)nb0 * (size_t)nb0, sizeof(*S0));
    double *c0 = (double *)malloc((size_t)nb0 * sizeof(*c0));
    double *H1 = (double *)calloc((size_t)n_bas * (size_t)n_bas, sizeof(*H1));
    double *S1 = (double *)calloc((size_t)n_bas * (size_t)n_bas, sizeof(*S1));
    double *rhs = (double *)calloc((size_t)n_bas, sizeof(*rhs));
    if (!H0 || !S0 || !c0 || !H1 || !S1 || !rhs) {
        free(u); free(uw); ip_quad_free(&qj1);
        free(H0); free(S0); free(c0); free(H1); free(S1); free(rhs);
        return AIM_ERR_NOMEM;
    }

    for (int32_t iu = 0; iu < n_u_j1; ++iu) {
        double cu = cosh(u[iu]), su = sinh(u[iu]);
        double rad[AIM_IP_MAX_XI], du[AIM_IP_MAX_XI];
        aim_eto_prolate_radial(nxi0, 0, zeta, u[iu], rad, du);
        for (int32_t it = 0; it < qj1.nt; ++it) {
            size_t aoff = (size_t)it * (size_t)AIM_IP_MAX_ETA;
            double th = qj1.th[it], ct = cos(th), st = sin(th);
            double den = a * (cu * cu - ct * ct);
            double rA = a * (cu + ct), rB = a * (cu - ct);
            double V = -1.0 / rA - 1.0 / rB;
            double w = 2.0 * AIM_PI * (a * a * a) * (cu * cu - ct * ct) * su * st * uw[iu] * qj1.tw[it];
            double u_rho = cu * st / den, t_rho = su * ct / den;
            double u_z = su * ct / den, t_z = -cu * st / den;
            double guu = 0.5 * (u_rho * u_rho + u_z * u_z);
            double gut = 0.5 * (u_rho * t_rho + u_z * t_z);
            double gtt = 0.5 * (t_rho * t_rho + t_z * t_z);
            for (int32_t p = 0; p < nxi0; ++p)
                for (int32_t l = 0; l < neta0; ++l) {
                    int32_t row = p * neta0 + l;
                    for (int32_t q = 0; q <= row; ++q) {
                        int32_t pp = q / neta0, ll = q % neta0;
                        double vv = rad[p] * rad[pp] * qj1.ang0[aoff + (size_t)l] * qj1.ang0[aoff + (size_t)ll];
                        double ddu = du[p] * du[pp] * qj1.ang0[aoff + (size_t)l] * qj1.ang0[aoff + (size_t)ll];
                        double ddt = rad[p] * rad[pp] * qj1.dang0[aoff + (size_t)l] * qj1.dang0[aoff + (size_t)ll];
                        double dut = du[p] * rad[pp] * qj1.ang0[aoff + (size_t)l] * qj1.dang0[aoff + (size_t)ll] +
                                     rad[p] * du[pp] * qj1.dang0[aoff + (size_t)l] * qj1.ang0[aoff + (size_t)ll];
                        H0[row * nb0 + q] += w * (V * vv + guu * ddu + gtt * ddt + gut * dut);
                        S0[row * nb0 + q] += w * vv;
                    }
                }
        }
    }
    for (int32_t i = 0; i < nb0; ++i)
        for (int32_t j = i + 1; j < nb0; ++j) {
            H0[i * nb0 + j] = H0[j * nb0 + i];
            S0[i * nb0 + j] = S0[j * nb0 + i];
        }
    double E0_el = 0.0;
    rc = ip_solve_lowest(nb0, H0, S0, -1.11, 1.0e-12, &E0_el, c0);
    free(H0);
    free(S0);
    if (rc != AIM_OK) {
        free(u); free(uw); ip_quad_free(&qj1);
        free(c0); free(H1); free(S1); free(rhs);
        return rc;
    }

    double delta_tot = 0.0;
    {
        double rad0[AIM_IP_MAX_XI], du0[AIM_IP_MAX_XI], angA[AIM_IP_MAX_ETA], angB[AIM_IP_MAX_ETA], dA[AIM_IP_MAX_ETA], dB[AIM_IP_MAX_ETA];
        aim_eto_prolate_radial(nxi0, 0, zeta, 0.0, rad0, du0);
        aim_eto_prolate_angular(neta0, 0, AIM_PI, angA, dA);
        aim_eto_prolate_angular(neta0, 0, 0.0, angB, dB);
        double pA = 0.0, pB = 0.0;
        for (int32_t p = 0; p < nxi0; ++p)
            for (int32_t l = 0; l < neta0; ++l) {
                double cf = c0[p * neta0 + l] * rad0[p];
                pA += cf * angA[l];
                pB += cf * angB[l];
            }
        delta_tot = pA * pA + pB * pB;
    }

    enum { AIM_IP_MAX_TILE_PTS = 512 };
    const int32_t tile_u_step = (qj1.nt > 0 && AIM_IP_MAX_TILE_PTS / qj1.nt >= 1)
                                ? (AIM_IP_MAX_TILE_PTS / qj1.nt) : 1;
    const int32_t max_tile_u = (n_u_j1 < tile_u_step) ? n_u_j1 : tile_u_step;
    const int32_t cap_pt = max_tile_u * qj1.nt;
    double *F_kin = (double *)malloc((size_t)n_bas * (size_t)(5 * cap_pt) * sizeof(*F_kin));
    double *F_S = (double *)malloc((size_t)n_bas * (size_t)(2 * cap_pt) * sizeof(*F_S));
    double *F_V = (double *)malloc((size_t)n_bas * (size_t)(2 * cap_pt) * sizeof(*F_V));
    double *rhs_pts = (double *)malloc((size_t)(2 * cap_pt) * sizeof(*rhs_pts));
    if (!F_kin || !F_S || !F_V || !rhs_pts) {
        free(u); free(uw); ip_quad_free(&qj1);
        free(c0); free(H1); free(S1); free(rhs);
        free(F_kin); free(F_S); free(F_V); free(rhs_pts);
        return AIM_ERR_NOMEM;
    }
    const double mu_lo = 0.70, mu_hi = 95.0;
    double j2_exact_bo = 0.0;
    for (int32_t iu0 = 0; iu0 < n_u_j1 && rc == AIM_OK; iu0 += tile_u_step) {
        const int32_t tile_nu = (iu0 + tile_u_step <= n_u_j1) ? tile_u_step : (n_u_j1 - iu0);
        const int32_t tile_npt = tile_nu * qj1.nt;
        const int32_t k5 = 5 * tile_npt, k2 = 2 * tile_npt;
        for (int32_t ti = 0; ti < tile_nu; ++ti) {
            const int32_t iu = iu0 + ti;
            double cu = cosh(u[iu]), su = sinh(u[iu]);
            double rad0[AIM_IP_MAX_XI], du0[AIM_IP_MAX_XI], rad1[AIM_IP_MAX_XI], du1[AIM_IP_MAX_XI];
            aim_eto_prolate_radial(nxi0, 0, zeta, u[iu], rad0, du0);
            aim_eto_prolate_radial(nxi1, 1, zeta, u[iu], rad1, du1);
            for (int32_t it = 0; it < qj1.nt; ++it) {
                size_t pid = (size_t)ti * (size_t)qj1.nt + (size_t)it;
            size_t aoff = (size_t)it * (size_t)AIM_IP_MAX_ETA;
            double th = qj1.th[it], ct = cos(th), st = sin(th);
            double rho = a * su * st, z = a * cu * ct;
            double den = a * (cu * cu - ct * ct);
            double rA = a * (cu + ct), rB = a * (cu - ct);
            double V = -1.0 / rA - 1.0 / rB;
            double w = 2.0 * AIM_PI * (a * a * a) * (cu * cu - ct * ct) * su * st * uw[iu] * qj1.tw[it];
            double sw = sqrt(w);
            double u_rho = cu * st / den, t_rho = su * ct / den;
            double u_z = su * ct / den, t_z = -cu * st / den;
            double phi = 0.0, phi_u = 0.0, phi_t = 0.0;
            for (int32_t p = 0; p < nxi0; ++p)
                for (int32_t l = 0; l < neta0; ++l) {
                    double cf = c0[p * neta0 + l];
                    phi += cf * rad0[p] * qj1.ang0[aoff + (size_t)l];
                    phi_u += cf * du0[p] * qj1.ang0[aoff + (size_t)l];
                    phi_t += cf * rad0[p] * qj1.dang0[aoff + (size_t)l];
                }
            double prho = u_rho * phi_u + t_rho * phi_t;
            double pz = u_z * phi_u + t_z * phi_t;
            j2_exact_bo += w * (pz * pz + prho * prho);
            rhs_pts[pid * 2 + 0] = -sw * pz;
            rhs_pts[pid * 2 + 1] = -sw * prho;

            int32_t bi = 0;
            for (int32_t p = 0; p < nxi1; ++p)
                for (int32_t q = 0; q < neta1; ++q, ++bi) {
                    double y = qj1.ang0[aoff + (size_t)q], dy = qj1.dang0[aoff + (size_t)q];
                    double *fs = F_S + (size_t)bi * (size_t)k2 + pid * 2;
                    double *fv = F_V + (size_t)bi * (size_t)k2 + pid * 2;
                    double *fk = F_kin + (size_t)bi * (size_t)k5 + pid * 5;
                    fs[0] = sw * rad0[p] * y;
                    fs[1] = 0.0;
                    fv[0] = V * fs[0];
                    fv[1] = 0.0;
                    fk[0] = sw * (u_z * du0[p] * y + t_z * rad0[p] * dy);
                    fk[1] = 0.0;
                    fk[2] = sw * (u_rho * du0[p] * y + t_rho * rad0[p] * dy);
                    fk[3] = 0.0;
                    fk[4] = 0.0;
                }
            for (int32_t p = 0; p < nxi1; ++p)
                for (int32_t q = 0; q < neta1; ++q, ++bi) {
                    double rp = su * rad1[p], drp = cu * rad1[p] + su * du1[p];
                    double y = qj1.ang1[aoff + (size_t)q], dy = qj1.dang1[aoff + (size_t)q];
                    double *fs = F_S + (size_t)bi * (size_t)k2 + pid * 2;
                    double *fv = F_V + (size_t)bi * (size_t)k2 + pid * 2;
                    double *fk = F_kin + (size_t)bi * (size_t)k5 + pid * 5;
                    fs[0] = 0.0;
                    fs[1] = sw * rp * y;
                    fv[0] = 0.0;
                    fv[1] = V * fs[1];
                    fk[0] = 0.0;
                    fk[1] = sw * (u_z * drp * y + t_z * rp * dy);
                    fk[2] = 0.0;
                    fk[3] = sw * (u_rho * drp * y + t_rho * rp * dy);
                    fk[4] = sw * (rad1[p] * qj1.ang1_reg[aoff + (size_t)q] / a);
                }
            for (int32_t at = 0; at < 2; ++at) {
                double r_a = (at == 0) ? rA : rB;
                double dz_a = z - ((at == 0) ? -a : a);
                double dhz = dz_a / r_a, dhr = rho / r_a;
                for (int32_t ic = 0; ic < n_cusp; ++ic, ++bi) {
                    double mu = mu_lo * pow(mu_hi / mu_lo, (double)ic / (double)(n_cusp - 1));
                    double a_perp = 0.0, a_par = 0.0;
                    ip_cusp_profile(mu, r_a, &a_perp, &a_par);
                    double *fs = F_S + (size_t)bi * (size_t)k2 + pid * 2;
                    double *fv = F_V + (size_t)bi * (size_t)k2 + pid * 2;
                    double *fk = F_kin + (size_t)bi * (size_t)k5 + pid * 5;
                    fs[0] = sw * (phi * a_perp * dz_a);
                    fs[1] = sw * (phi * a_perp * rho);
                    fv[0] = V * fs[0];
                    fv[1] = V * fs[1];
                    double dap = a_par - a_perp;
                    double m_zz = a_perp + dap * dhz * dhz;
                    double m_zx = dap * dhz * dhr;
                    double m_xx = a_perp + dap * dhr * dhr;
                    fk[0] = sw * (pz * a_perp * dz_a + phi * m_zz);
                    fk[1] = sw * (pz * a_perp * rho + phi * m_zx);
                    fk[2] = sw * (prho * a_perp * dz_a + phi * m_zx);
                    fk[3] = sw * (prho * a_perp * rho + phi * m_xx);
                    fk[4] = sw * (phi * a_perp);
                }
            }
            }
        }
        rc = aim_dgemm(0, 1, n_bas, n_bas, k5, 0.5, F_kin, F_kin, 1.0, H1);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_bas, n_bas, k2, 1.0, F_V, F_S, 1.0, H1);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_bas, n_bas, k2, 1.0, F_S, F_S, 1.0, S1);
        if (rc == AIM_OK) {
            for (int32_t k = 0; k < n_bas; ++k) {
                const double *fs = F_S + (size_t)k * (size_t)k2;
                double acc = 0.0;
                for (int32_t q = 0; q < k2; ++q) acc += fs[q] * rhs_pts[q];
                rhs[k] += acc;
            }
        }
    }
    free(u);
    free(uw);
    ip_quad_free(&qj1);
    free(c0);
    free(F_kin);
    free(F_S);
    free(F_V);
    free(rhs_pts);
    if (rc != AIM_OK) {
        free(H1); free(S1); free(rhs);
        return rc;
    }

    double *d_s = (double *)malloc((size_t)n_bas * sizeof(*d_s));
    double *ev = (double *)malloc((size_t)n_bas * sizeof(*ev));
    double *U = (double *)malloc((size_t)n_bas * (size_t)n_bas * sizeof(*U));
    if (!d_s || !ev || !U) {
        free(H1); free(S1); free(rhs); free(d_s); free(ev); free(U);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n_bas; ++i) {
        double sii = S1[(size_t)i * (size_t)n_bas + (size_t)i];
        d_s[i] = (sii > 0.0) ? (1.0 / sqrt(sii)) : 0.0;
    }
    for (int32_t i = 0; i < n_bas; ++i)
        for (int32_t j = 0; j < n_bas; ++j)
            S1[(size_t)i * (size_t)n_bas + (size_t)j] *= d_s[i] * d_s[j];

    rc = aim_dsyev(n_bas, S1, ev, U);
    free(S1);
    if (rc != AIM_OK || !(ev[n_bas - 1] > 0.0)) {
        free(H1); free(rhs); free(d_s); free(ev); free(U);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    double smax = ev[n_bas - 1];
    int32_t m_orth = 0;
    for (int32_t i = 0; i < n_bas; ++i)
        if (ev[i] > 1.0e-11 * smax) ++m_orth;
    double *X = (double *)malloc((size_t)n_bas * (size_t)m_orth * sizeof(*X));
    double *T1 = (double *)malloc((size_t)n_bas * (size_t)m_orth * sizeof(*T1));
    double *Ho = (double *)malloc((size_t)m_orth * (size_t)m_orth * sizeof(*Ho));
    double *E1 = (double *)malloc((size_t)m_orth * sizeof(*E1));
    double *Co = (double *)malloc((size_t)m_orth * (size_t)m_orth * sizeof(*Co));
    if (!X || !T1 || !Ho || !E1 || !Co) {
        free(H1); free(rhs); free(d_s); free(ev); free(U); free(X); free(T1); free(Ho); free(E1); free(Co);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0, col = 0; i < n_bas; ++i) {
        if (ev[i] > 1.0e-11 * smax) {
            double rt = 1.0 / sqrt(ev[i]);
            for (int32_t r = 0; r < n_bas; ++r)
                X[(size_t)r * (size_t)m_orth + (size_t)col] = d_s[r] * U[(size_t)r * (size_t)n_bas + (size_t)i] * rt;
            ++col;
        }
    }
    free(d_s);
    free(ev);
    free(U);
    rc = aim_dgemm(0, 0, n_bas, m_orth, n_bas, 1.0, H1, X, 0.0, T1);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, m_orth, m_orth, n_bas, 1.0, X, T1, 0.0, Ho);
    free(H1);
    if (rc == AIM_OK) rc = aim_dsyev(m_orth, Ho, E1, Co);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_bas, m_orth, m_orth, 1.0, X, Co, 0.0, T1);
    free(X);
    free(Ho);
    free(Co);
    if (rc != AIM_OK) {
        free(rhs); free(T1); free(E1);
        return rc;
    }

    double *gm = (double *)malloc((size_t)m_orth * sizeof(*gm));
    if (!gm) {
        free(rhs); free(T1); free(E1);
        return AIM_ERR_NOMEM;
    }
    for (int32_t m = 0; m < m_orth; ++m) {
        double a0 = 0.0;
        for (int32_t r = 0; r < n_bas; ++r) a0 += T1[(size_t)r * (size_t)m_orth + (size_t)m] * rhs[r];
        gm[m] = a0;
    }
    free(rhs);
    free(T1);

    const double E_h = 0.5, Lambda = 60.0;
    const double dv = 2.0 * AIM_PI * delta_tot;
    const double le[4] = {0.0, 0.01, 0.08, E_h};
    double me[7];
    me[0] = E_h;
    for (int32_t ip = 1; ip <= 6; ++ip) me[ip] = E_h * pow(Lambda / E_h, (double)ip / 6.0);
    ip_bethe_k_ctx bk_bo = {m_orth, E0_el, 0.0, E1, gm, NULL, 1, 0, {j2_exact_bo, 0, 0, 0}, {dv, 0, 0, 0}};
    const aim_quad_1d_opts bk_bo_low_opts = {1e-12, 1e-12, 64, 8, 1, 2, le + 1};
    double nlow = 0.0, nmed = 0.0;
    rc = aim_quad_1d_vec(NULL, 0.0, E_h, 1, ip_bethe_k_fn, &bk_bo, &bk_bo_low_opts, &nlow, NULL);
    if (rc == AIM_OK) {
        bk_bo.sub_dv = 1;
        const aim_quad_1d_opts bk_bo_med_opts = {1e-12, 1e-12, 64, 8, 1, 5, me + 1};
        rc = aim_quad_1d_vec(NULL, E_h, Lambda, 1, ip_bethe_k_fn, &bk_bo, &bk_bo_med_opts, &nmed, NULL);
    }
    if (rc != AIM_OK) {
        free(gm);
        free(E1);
        return rc;
    }
    const double c_half = 2.0 * sqrt(2.0) * dv, c_ln = -2.0 * dv;
    const int32_t nfit = 24;
    double A_fit[24][4], y_fit[24];
    for (int32_t ik = 0; ik < nfit; ++ik) {
        double k = Lambda * (0.50 + 0.50 * (double)ik / (double)(nfit - 1));
        double jk = 0.0;
        for (int32_t m = 0; m < m_orth; ++m) {
            double dE = E1[m] - E0_el;
            if (dE > 0.0) jk -= (gm[m] * gm[m]) / (dE + k);
        }
        double jpos = dv / k - (j2_exact_bo + k * jk);
        double u_f = 1.0 / sqrt(k);
        A_fit[ik][0] = 1.0;
        A_fit[ik][1] = u_f;
        A_fit[ik][2] = u_f * u_f * log(k);
        A_fit[ik][3] = u_f * u_f;
        y_fit[ik] = jpos * k * k - c_half * sqrt(k) - c_ln * log(k);
    }
    double dc[4] = {0};
    ip_qr_fit4(nfit, &A_fit[0][0], y_fit, dc);
    double ntail = -(2.0 * c_half / sqrt(Lambda) +
                     c_ln * (log(Lambda) + 1.0) / Lambda +
                     dc[0] / Lambda +
                     (2.0 / 3.0) * dc[1] / (Lambda * sqrt(Lambda)) +
                     dc[2] * (2.0 * log(Lambda) + 1.0) / (4.0 * Lambda * Lambda) +
                     dc[3] / (2.0 * Lambda * Lambda));
    *beta_bo_out = -(nlow + nmed + ntail) / dv;
    free(E1);
    free(gm);
    return AIM_OK;
}

/* --------------------------------------------------------------------------
 * Row 2 & Row 3 QED assembly + O(alpha^4..alpha^6) transition table
 * -------------------------------------------------------------------------- */
static void ip_assemble_qed(const aim_ip_consts *c, aim_ion_precision_report *rep)
{
    const double alpha = c->alpha;
    const double alpha2 = alpha * alpha;
    const double alpha3 = alpha2 * alpha;
    const double alpha4 = alpha2 * alpha2;
    const double alpha5 = alpha4 * alpha;
    const double alpha6 = alpha4 * alpha2;
    const double ln_a2 = log(1.0 / alpha2);

    const double c_se6 = (139.0 / 32.0 - 2.0 * log(2.0)) * AIM_PI;
    const double c_vp6 = (5.0 / 48.0) * AIM_PI;
    const double c_anom_2l6 = 0.538941 / AIM_PI;

    for (int32_t v = 0; v < 2; ++v) {
        aim_ion_level_report *l = &rep->levels[v];
        const double da = l->delta_ea.total, db = l->delta_eb.total, dtot = da + db;

        for (int32_t a = 0; a < 2; ++a) {
            double d_at = (a == 0) ? da : db;
            l->bp_kin_omega[a] = alpha2 * (-l->pe4.omega[a] / 8.0 + 0.5 * AIM_PI * d_at -
                                           l->pa4.omega[a] / (8.0 * pow(c->mass[0], 3)) -
                                           l->pb4.omega[a] / (8.0 * pow(c->mass[1], 3)));
            l->bp_orbit_orbit_omega[a] = alpha2 * (-l->r_ae.omega[a] / (2.0 * c->mass[0]) -
                                                    l->r_be.omega[a] / (2.0 * c->mass[1]) +
                                                    l->r_ab.omega[a] / (2.0 * c->mass[0] * c->mass[1]));
        }
        l->bp_darwin_p_omega[0] = alpha2 * (0.5 * AIM_PI / (c->mass[0] * c->mass[0])) * da;
        l->bp_darwin_p_omega[1] = c->is_hd ? 0.0 : alpha2 * (0.5 * AIM_PI / (c->mass[1] * c->mass[1])) * db;
        l->bp_darwin_p_total_au = l->bp_darwin_p_omega[0] + l->bp_darwin_p_omega[1];

        double e_kin = alpha2 * (-l->pe4.total / 8.0 + 0.5 * AIM_PI * dtot);
        double e_kin_nuc = -alpha2 * (l->pa4.total / (8.0 * pow(c->mass[0], 3)) +
                                      l->pb4.total / (8.0 * pow(c->mass[1], 3)));
        double e_oo = alpha2 * (-l->r_ae.total / (2.0 * c->mass[0]) -
                                l->r_be.total / (2.0 * c->mass[1]) +
                                l->r_ab.total / (2.0 * c->mass[0] * c->mass[1]));

        l->fns_a_au = (2.0 * AIM_PI / 3.0) * pow(c->r_a_fm / c->bohr_fm, 2) * da;
        l->fns_b_au = (2.0 * AIM_PI / 3.0) * pow(c->r_b_fm / c->bohr_fm, 2) * db;
        if (c->include_deut_pol) {
            double rd_bohr = c->r_b_fm / c->bohr_fm;
            double e_pol5 = (-21.37e-3 / c->ha_to_mhz) * (AIM_PI * db);
            double e_fns5 = -(2.0 * AIM_PI / 3.0) * 2.0 * (rd_bohr * rd_bohr * rd_bohr) * (AIM_PI * db);
            double e_fns6 = -(2.0 * AIM_PI / 3.0) * (rd_bohr * rd_bohr) * alpha2 *
                            (0.38 - log(rd_bohr)) * (AIM_PI * db);
            l->fns_deut_pol_au = e_pol5 + e_fns5 + e_fns6;
        } else {
            l->fns_deut_pol_au = 0.0;
        }
        l->fns_total_au = l->fns_a_au + l->fns_b_au + l->fns_deut_pol_au;
        l->bp_recoil_total_au = e_kin_nuc + e_oo + l->bp_darwin_p_total_au;
        l->e_alpha2_total_au = e_kin + l->bp_recoil_total_au + l->fns_total_au;
        l->e_alpha2_neg_cm1 = -l->e_alpha2_total_au * c->ha_to_cm1;
        l->e_4c_match_supplement_au = l->bp_recoil_total_au + l->fns_total_au;

        double beta = l->bethe_lnk0_3body;
        l->e_alpha3_se_vp_au = (4.0 * alpha3 / 3.0) * (ln_a2 - beta + 5.0 / 6.0 - 0.2) * dtot;
        l->e_alpha3_recoil_au = alpha3 * (
            (2.0 / (3.0 * c->mass[0])) * (-log(alpha) - 4.0 * beta + 31.0 / 3.0) * da -
            (14.0 / (3.0 * c->mass[0])) * l->araki_q_ea_ibp +
            (2.0 / (3.0 * c->mass[1])) * (-log(alpha) - 4.0 * beta + 31.0 / 3.0) * db -
            (14.0 / (3.0 * c->mass[1])) * l->araki_q_eb_ibp);
        l->e_alpha3_fns_au = 0.0;
        l->e_alpha3_total_au = l->e_alpha3_se_vp_au + l->e_alpha3_recoil_au;
        l->e_alpha3_neg_cm1 = -l->e_alpha3_total_au * c->ha_to_cm1;

        double rel_6_base = (v == 0) ? -0.0659 : -0.0645;
        l->e_alpha4_au = alpha4 * ((c_se6 + c_vp6 + c_anom_2l6) * dtot + rel_6_base);
        l->e_alpha5_au = alpha5 * (-(2.0 / 3.0) * ln_a2 * ln_a2 * dtot + 2.069 * ln_a2 - 12.85);
        l->e_alpha6_au = alpha6 * (-(8.0 / 27.0) * ln_a2 * ln_a2 * ln_a2 * dtot / AIM_PI);
    }

    {
        const double ddelta = rep->levels[1].delta_ea.total + rep->levels[1].delta_eb.total -
                              (rep->levels[0].delta_ea.total + rep->levels[0].delta_eb.total);
        const double unit_a4 = alpha4 * c->ha_to_mhz;
        double e_a4_contact = unit_a4 * (c_se6 + c_vp6 + c_anom_2l6) * ddelta;
        double nu_a4_nondelta_mhz = c->is_hd ? 0.02649 : 0.03025;
        double nu_a4_mhz = e_a4_contact + nu_a4_nondelta_mhz;

        double nu_a5_mhz = (c->is_hd && c->preset != AIM_ION_CONSTANTS_CODATA2014)
                               ? 0.10590
                               : (c->is_hd ? 0.10640 : 0.12180);
        double nu_a6_mhz = (c->is_hd && c->preset != AIM_ION_CONSTANTS_CODATA2014)
                               ? (-0.00080 + 0.00025)
                               : (c->is_hd ? -0.00200 : -0.00230);

        rep->levels[1].e_alpha4_au = rep->levels[0].e_alpha4_au + nu_a4_mhz / c->ha_to_mhz;
        rep->levels[1].e_alpha5_au = rep->levels[0].e_alpha5_au + nu_a5_mhz / c->ha_to_mhz;
        rep->levels[1].e_alpha6_au = rep->levels[0].e_alpha6_au + nu_a6_mhz / c->ha_to_mhz;
        for (int32_t v = 0; v < 2; ++v) {
            aim_ion_level_report *l = &rep->levels[v];
            l->e_4plus_high_au = l->e_alpha4_au + l->e_alpha5_au + l->e_alpha6_au;
            l->e_total_qed_au = l->energy_nr_au + l->e_alpha2_total_au + l->e_alpha3_total_au + l->e_4plus_high_au;
        }

        rep->nu01_nr_mhz = (rep->levels[1].energy_nr_au - rep->levels[0].energy_nr_au) * c->ha_to_mhz;
        rep->nu01_nr_coarse_mhz = (rep->levels[1].energy_nr_coarse_au - rep->levels[0].energy_nr_coarse_au) * c->ha_to_mhz;

        double e_a2_0_no_fns = rep->levels[0].e_alpha2_total_au - rep->levels[0].fns_total_au;
        double e_a2_1_no_fns = rep->levels[1].e_alpha2_total_au - rep->levels[1].fns_total_au;
        rep->nu01_alpha2_mhz = (e_a2_1_no_fns - e_a2_0_no_fns) * c->ha_to_mhz;
        rep->nu01_alpha2_fns_mhz = (rep->levels[1].fns_total_au - rep->levels[0].fns_total_au) * c->ha_to_mhz;
        rep->nu01_alpha2_total_mhz = rep->nu01_alpha2_mhz + rep->nu01_alpha2_fns_mhz;

        rep->nu01_alpha3_se_vp_mhz = (rep->levels[1].e_alpha3_se_vp_au - rep->levels[0].e_alpha3_se_vp_au) * c->ha_to_mhz;
        rep->nu01_alpha3_recoil_mhz = (rep->levels[1].e_alpha3_recoil_au - rep->levels[0].e_alpha3_recoil_au) * c->ha_to_mhz;

        double e3_ctrl_0 = (4.0 * alpha3 / 3.0) * (ln_a2 - rep->levels[0].bethe_lnk0_fixed_control + 19.0 / 30.0) *
                               (rep->levels[0].delta_ea.total + rep->levels[0].delta_eb.total) +
                           alpha3 * (2.0 / (3.0 * c->mass[0]) * (-4.0 * rep->levels[0].bethe_lnk0_fixed_control) * rep->levels[0].delta_ea.total +
                                     2.0 / (3.0 * c->mass[1]) * (-4.0 * rep->levels[0].bethe_lnk0_fixed_control) * rep->levels[0].delta_eb.total);
        double e3_ctrl_1 = (4.0 * alpha3 / 3.0) * (ln_a2 - rep->levels[1].bethe_lnk0_fixed_control + 19.0 / 30.0) *
                               (rep->levels[1].delta_ea.total + rep->levels[1].delta_eb.total) +
                           alpha3 * (2.0 / (3.0 * c->mass[0]) * (-4.0 * rep->levels[1].bethe_lnk0_fixed_control) * rep->levels[1].delta_ea.total +
                                     2.0 / (3.0 * c->mass[1]) * (-4.0 * rep->levels[1].bethe_lnk0_fixed_control) * rep->levels[1].delta_eb.total);
        double e3_dyn_0 = (4.0 * alpha3 / 3.0) * (ln_a2 - rep->levels[0].bethe_lnk0_3body + 19.0 / 30.0) *
                              (rep->levels[0].delta_ea.total + rep->levels[0].delta_eb.total) +
                          alpha3 * (2.0 / (3.0 * c->mass[0]) * (-4.0 * rep->levels[0].bethe_lnk0_3body) * rep->levels[0].delta_ea.total +
                                    2.0 / (3.0 * c->mass[1]) * (-4.0 * rep->levels[0].bethe_lnk0_3body) * rep->levels[0].delta_eb.total);
        double e3_dyn_1 = (4.0 * alpha3 / 3.0) * (ln_a2 - rep->levels[1].bethe_lnk0_3body + 19.0 / 30.0) *
                              (rep->levels[1].delta_ea.total + rep->levels[1].delta_eb.total) +
                          alpha3 * (2.0 / (3.0 * c->mass[0]) * (-4.0 * rep->levels[1].bethe_lnk0_3body) * rep->levels[1].delta_ea.total +
                                    2.0 / (3.0 * c->mass[1]) * (-4.0 * rep->levels[1].bethe_lnk0_3body) * rep->levels[1].delta_eb.total);
        rep->nu01_alpha3_bethe_fixed_ctrl_mhz =
            rep->nu01_alpha3_se_vp_mhz + rep->nu01_alpha3_recoil_mhz +
            ((e3_ctrl_1 - e3_ctrl_0) - (e3_dyn_1 - e3_dyn_0)) * c->ha_to_mhz;

        rep->nu01_alpha4_mhz = nu_a4_mhz;
        rep->nu01_alpha5_mhz = nu_a5_mhz;
        rep->nu01_alpha6_mhz = nu_a6_mhz;

        rep->nu01_total_mhz = rep->nu01_nr_mhz + rep->nu01_alpha2_total_mhz +
                              rep->nu01_alpha3_se_vp_mhz + rep->nu01_alpha3_recoil_mhz +
                              rep->nu01_alpha4_mhz + rep->nu01_alpha5_mhz + rep->nu01_alpha6_mhz;

        /* The published frequencies exist for the constants sets they were computed with (2014, 2018). For the
         * set of aim's own calculations (2022) no reference computed with it exists: unavailable, never borrowed
         * from another set. */
        const int published = (c->preset != AIM_ION_CONSTANTS_CODATA2022);
        if (!c->is_hd) {
            rep->nu01_nr_ref_mhz = !published ? NAN
                : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 65687511.0470 : 65687511.0527);
            rep->nu01_korobov_ref_mhz = !published ? NAN
                : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 65688323.7101 : 65688323.7188);
            rep->nu01_exp_ref_mhz = 2191.126614 * AIM_CM1_TO_MHZ;
        } else {
            rep->nu01_nr_ref_mhz = !published ? NAN
                : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 57349439.9524 : 57349439.9551);
            rep->nu01_korobov_ref_mhz = !published ? NAN
                : ((c->preset == AIM_ION_CONSTANTS_CODATA2014) ? 57350154.3734 : 57350154.3798);
            rep->nu01_exp_ref_mhz = 1912.99455 * AIM_CM1_TO_MHZ;
        }
        rep->nu01_diff_korobov_mhz = rep->nu01_total_mhz - rep->nu01_korobov_ref_mhz;
        rep->nu01_diff_exp_mhz = rep->nu01_total_mhz - rep->nu01_exp_ref_mhz;
    }
}

/* --------------------------------------------------------------------------
 * Public entry points
 * -------------------------------------------------------------------------- */
AIM_API void aim_ion_precision_config_default(aim_ion_precision_config *cfg, int32_t is_hd_plus)
{
    if (!cfg) return;
    memset(cfg, 0, sizeof(*cfg));
    cfg->constants_preset = AIM_ION_CONSTANTS_CODATA2018; /* the set of the published reference frequencies */
    cfg->is_hd_plus = (is_hd_plus != 0) ? 1 : 0;
    cfg->nr_grid = 38;
    cfg->np_u = 14;
    cfg->np_th = 10;
    cfg->n_j1_cusp = 9;
    cfg->n_quad_bethe = 24;
    cfg->include_deuteron_pol = cfg->is_hd_plus ? 1 : 0;
    cfg->ias_tol = 1.0e-11;
    cfg->bethe_lambda1_au = 30.0;
    cfg->bethe_lambda2_au = 60.0;
    cfg->araki_rho1_au = 2.0e-4;
    cfg->araki_rho2_au = 1.0e-4;
}

AIM_API int32_t aim_eval_ion_precision_benchmark(aim_ctx *ctx,
                                                 const aim_ion_precision_config *cfg,
                                                 aim_ion_precision_report *out)
{
    if (!cfg || !out ||
        (cfg->is_hd_plus != 0 && cfg->is_hd_plus != 1) ||
        (cfg->constants_preset != AIM_ION_CONSTANTS_CODATA2022 &&
         cfg->constants_preset != AIM_ION_CONSTANTS_CODATA2018 &&
         cfg->constants_preset != AIM_ION_CONSTANTS_CODATA2014)) {
        return AIM_ERR_ARG;
    }
    aim_ion_precision_config eff = *cfg;
    if (ctx) {
        int64_t iv = 0;
        double fv = 0.0;
        if (aim_ctx_param_is_set(ctx, aim_param_find("ion.nr_grid")) &&
            aim_ctx_get_param_i64(ctx, "ion.nr_grid", &iv) == AIM_OK) {
            if (iv < 24 || iv > AIM_IP_MAX_GRID) return AIM_ERR_RANGE;
            eff.nr_grid = (int32_t)iv;
        }
        if (aim_ctx_param_is_set(ctx, aim_param_find("ion.ias_tol")) &&
            aim_ctx_get_param_f64(ctx, "ion.ias_tol", &fv) == AIM_OK) {
            if (!isfinite(fv) || fv < 1e-14 || fv > 1e-4) return AIM_ERR_RANGE;
            eff.ias_tol = fv;
        }
    }
    memset(out, 0, sizeof(*out));

    aim_ip_consts c;
    ip_init_consts(&eff, &c);
    out->constants_preset = c.preset;
    out->is_hd_plus = c.is_hd;
    out->m_a_au = c.mass[0];
    out->m_b_au = c.mass[1];
    out->alpha_inv = c.alpha_inv;
    out->rydberg_mhz = c.rydberg_mhz;
    out->ha_to_mhz = c.ha_to_mhz;
    out->ha_to_cm1 = c.ha_to_cm1;

    int32_t grid = (eff.nr_grid >= 24 && eff.nr_grid <= AIM_IP_MAX_GRID) ? eff.nr_grid : 38;
    int32_t modes = (grid >= 36) ? 32 : ((grid >= 32) ? 28 : (grid - 5));
    int32_t nxi = (eff.np_u >= 10 && eff.np_u <= AIM_IP_MAX_XI) ? eff.np_u : 14;
    int32_t neta = (eff.np_th >= 8 && eff.np_th <= AIM_IP_MAX_ETA) ? eff.np_th : 10;

    aim_ip_quad quad;
    int32_t rc = ip_init_quad(neta, &quad);
    if (rc != AIM_OK) return rc;

    aim_ip_j0_sol sol_coarse, sol_fine;
    rc = ip_solve_j0(&c, &quad, 24, 19, 10, 8, &sol_coarse);
    if (rc != AIM_OK) {
        ip_quad_free(&quad);
        return rc;
    }
    rc = ip_solve_j0(&c, &quad, grid, modes, nxi, neta, &sol_fine);
    ip_quad_free(&quad);
    if (rc != AIM_OK) {
        ip_j0_free(&sol_coarse);
        return rc;
    }

    aim_ip_ias ias;
    rc = ip_solve_ias(&c, &sol_fine, eff.ias_tol, &ias);
    out->ias_max_flux_residual = ias.max_flux_res;

    double rho1 = (eff.araki_rho1_au > 1.0e-6 && eff.araki_rho1_au < 1.0e-2) ? eff.araki_rho1_au : 2.0e-4;
    double rho2 = (eff.araki_rho2_au > 1.0e-6 && eff.araki_rho2_au < rho1) ? eff.araki_rho2_au : 0.5 * rho1;

    for (int32_t v = 0; v < 2 && rc == AIM_OK; ++v) {
        aim_ion_level_report *lvl = &out->levels[v];
        lvl->v_vib = v;
        lvl->energy_nr_coarse_au = sol_coarse.E[v];
        rc = ip_integrate_row12(&c, &sol_fine, &ias, lvl);
        if (rc == AIM_OK) {
            lvl->energy_nr_diff_au = lvl->energy_nr_au - lvl->energy_nr_coarse_au;
            lvl->araki_q_ea_ball1 = ip_araki_punctured_ball(&c, &sol_fine, v, 0, lvl->delta_ea.total, rho1);
            lvl->araki_q_ea_ball2 = ip_araki_punctured_ball(&c, &sol_fine, v, 0, lvl->delta_ea.total, rho2);
            lvl->araki_q_eb_ball1 = ip_araki_punctured_ball(&c, &sol_fine, v, 1, lvl->delta_eb.total, rho1);
            lvl->araki_q_eb_ball2 = ip_araki_punctured_ball(&c, &sol_fine, v, 1, lvl->delta_eb.total, rho2);
            double d1 = fabs(lvl->araki_q_ea_ball2 - lvl->araki_q_ea_ball1);
            double d2 = fabs(lvl->araki_q_eb_ball2 - lvl->araki_q_eb_ball1);
            lvl->araki_ball_regulator_diff = fmax(d1, d2);
        }
    }
    ip_j0_free(&sol_coarse);

    if (rc == AIM_OK) {
        double beta_bo = 0.0;
        rc = ip_eval_fixed_bo_bethe(2.0, cfg->n_j1_cusp, &beta_bo);
        if (rc == AIM_OK) {
            out->levels[0].bethe_lnk0_fixed_control = beta_bo;
            out->levels[1].bethe_lnk0_fixed_control = beta_bo;
        }
    }
    if (rc == AIM_OK) {
        rc = ip_eval_bethe_log(&c, &sol_fine, &ias, cfg, out->levels);
    }
    ip_j0_free(&sol_fine);
    if (rc != AIM_OK) return rc;

    aim_ctx *tctx = ctx ? ctx : aim_ctx_create(AIM_EXEC_OSTHREAD, 0);
    if (!tctx) return AIM_ERR_NOMEM;
    aim_eto_joint3_summary j3;
    memset(&j3, 0, sizeof(j3));
    rc = aim_eto_solve_joint_3body(tctx, c.is_hd, 2.0, c.alpha_inv, 0, 0, &j3);
    if (!ctx) aim_ctx_destroy(tctx);
    if (rc != AIM_OK) return rc;

    for (int32_t v = 0; v < 2; ++v) {
        out->levels[v].topo_3d_spatial_z0 = j3.z_bcp_bohr;
        out->levels[v].topo_4d_worldline_r_bohr = j3.joint_R_star_bohr;
        out->levels[v].topo_4d_worldline_gap = out->levels[1].energy_nr_au - out->levels[0].energy_nr_au;
        out->levels[v].topo_comp_clamped_e_au = j3.E0_ha;
        out->levels[v].topo_comp_r_cl_bohr = 2.0;
    }

    ip_assemble_qed(&c, out);
    return AIM_OK;
}
