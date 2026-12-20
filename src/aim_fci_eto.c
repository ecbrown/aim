/*
 * Prolate-spheroidal Laguerre-Legendre basis for two-centre Coulomb systems.
 * The one-electron Dirac solver eliminates the small component at each
 * trial energy. The field-response routines use a fixed midpoint magnetic
 * gauge and integrate the spin-averaged induced current. Axial density
 * separatrices are traced from the bond saddle; reflection symmetry
 * supplies the midplane when applicable.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_eto_mixed_jet.h"
#include "aim/fci.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define AIM_ETO_PI        3.14159265358979323846264338327950288
/* Nodes in a panel of the composite Gauss-Kronrod theta rule of a state (aim_eto_setup_ctx). */
#define AIM_ETO_TH_PANEL  15

#define AIM_ETO_MAX_XI            64
#define AIM_ETO_MAX_ETA           64
#define AIM_ETO_MAX_M             16
#define AIM_ETO_LOCAL_BASIS_CAP   128

typedef struct aim_eto_u_probe_ctx {
    double  zeta;
    int32_t n_xi;
} aim_eto_u_probe_ctx;

static int32_t aim_eto_t_probe(double t, double *f_out, void *user)
{
    int32_t deg = *(const int32_t *)user;
    f_out[0] = exp(-0.5 * t * t) * cos((double)deg * t);
    return AIM_OK;
}

static int32_t aim_eto_cheb_m11_probe(double x, double *f_out, void *user)
{
    int32_t deg = *(const int32_t *)user;
    double cx = (x < -1.0) ? -1.0 : ((x > 1.0) ? 1.0 : x);
    f_out[0] = cos((double)deg * acos(cx));
    return AIM_OK;
}

static int32_t aim_eto_cheb_01_probe(double u, double *f_out, void *user)
{
    int32_t deg = *(const int32_t *)user;
    double cx = 2.0 * u - 1.0;
    if (cx < -1.0) cx = -1.0;
    if (cx > 1.0) cx = 1.0;
    f_out[0] = cos((double)deg * acos(cx));
    return AIM_OK;
}

static double aim_eto_laguerre(int n, double alpha, double x)
{
    if (n <= 0) return 1.0;
    double l0 = 1.0;
    double l1 = 1.0 + alpha - x;
    if (n == 1) return l1;
    for (int k = 2; k <= n; ++k) {
        double lk = ((2.0 * (double)k - 1.0 + alpha - x) * l1 - ((double)k - 1.0 + alpha) * l0) / (double)k;
        l0 = l1;
        l1 = lk;
    }
    return l1;
}

static double aim_eto_legendre_p(int n, double x)
{
    if (n <= 0) return 1.0;
    double p0 = 1.0;
    double p1 = x;
    if (n == 1) return p1;
    for (int k = 2; k <= n; ++k) {
        double pk = ((2.0 * (double)k - 1.0) * x * p1 - ((double)k - 1.0) * p0) / (double)k;
        p0 = p1;
        p1 = pk;
    }
    return p1;
}

static double aim_eto_legendre_dp(int n, double x)
{
    if (n <= 0) return 0.0;
    double d = x * x - 1.0;
    if (fabs(d) <= 1e-13) {
        double s = (x >= 0.0) ? 1.0 : (((n - 1) & 1) ? -1.0 : 1.0);
        return s * 0.5 * (double)n * (double)(n + 1);
    }
    return (double)n * (x * aim_eto_legendre_p(n, x) - aim_eto_legendre_p(n - 1, x)) / d;
}

static int32_t aim_eto_u_probe(double u, double *f_out, void *user)
{
    const aim_eto_u_probe_ctx *c = (const aim_eto_u_probe_ctx *)user;
    int nxi = (c->n_xi > 1) ? c->n_xi : 2;
    double cu = cosh(u), su = sinh(u);
    double y = 2.0 * c->zeta * (cu - 1.0);
    double ex = exp(-0.5 * y);
    double r_top = ex * aim_eto_laguerre(nxi - 1, 0.0, y);
    double r_mid = ex * aim_eto_laguerre(nxi / 2, 0.0, y);
    f_out[0] = su * (cu * cu) * (r_top * r_top + r_mid * r_mid + exp(-8.0 * y));
    return AIM_OK;
}

static int32_t aim_eto_th_probe(double theta, double *f_out, void *user)
{
    int neta = *(const int32_t *)user;
    if (neta < 2) neta = 2;
    double ct = cos(theta), st = sin(theta);
    double p_top = aim_eto_legendre_p(neta - 1, ct);
    double p_mid = aim_eto_legendre_p(neta / 2, ct);
    f_out[0] = st * (p_top * p_top + p_mid * p_mid + 0.02 / (1.05 - ct) + 0.02 / (1.05 + ct));
    return AIM_OK;
}

/* Associated Legendre P_l^m(x) without the (1 - x^2)^{m/2} factor: i.e. d^m/dx^m P_l(x),
 * so P_l^m(x) = (1 - x^2)^{m/2} * barP (no Condon-Shortley phase), and its d/dx of the polynomial part. */
static void aim_eto_assoc_poly(int ell, int m_abs, double eta, double *poly_out, double *dpoly_deta_out)
{
    if (m_abs < 0) m_abs = -m_abs;
    if (ell < m_abs) {
        *poly_out = 0.0;
        *dpoly_deta_out = 0.0;
        return;
    }
    if (m_abs == 0) {
        *poly_out = aim_eto_legendre_p(ell, eta);
        *dpoly_deta_out = aim_eto_legendre_dp(ell, eta);
        return;
    }
    if (m_abs == 1) {
        /* d/dx P_ell(x) */
        double p = aim_eto_legendre_dp(ell, eta);
        double d1 = 0.0;
        if (ell >= 2) {
            /* Compute d^2/dx^2 P_ell via (1-x^2) P'' = 2x P' - l(l+1) P */
            double den = 1.0 - eta * eta;
            if (fabs(den) > 1e-12) {
                d1 = (2.0 * eta * p - (double)ell * (double)(ell + 1) * aim_eto_legendre_p(ell, eta)) / den;
            } else {
                double s = (eta >= 0.0) ? 1.0 : (((ell - 2) & 1) ? -1.0 : 1.0);
                d1 = s * 0.125 * (double)(ell - 1) * (double)ell * (double)(ell + 1) * (double)(ell + 2);
            }
        }
        *poly_out = p;
        *dpoly_deta_out = d1;
        return;
    }
    /* General m_abs >= 2: d^m/dx^m P_ell(x) via exact upward recurrence starting at P_m^{(m)} = (2m-1)!! */
    double a0 = 1.0;
    for (int j = 1; j <= m_abs; ++j) a0 *= (double)(2 * j - 1);
    double da0 = 0.0;
    if (ell == m_abs) {
        *poly_out = a0;
        *dpoly_deta_out = da0;
        return;
    }
    double a1 = (double)(2 * m_abs + 1) * a0 * eta;
    double da1 = (double)(2 * m_abs + 1) * a0;
    if (ell == m_abs + 1) {
        *poly_out = a1;
        *dpoly_deta_out = da1;
        return;
    }
    for (int k = m_abs + 2; k <= ell; ++k) {
        double ak = ((2.0 * (double)k - 1.0) * eta * a1 - (double)(k + m_abs - 1) * a0) / (double)(k - m_abs);
        double dak = ((2.0 * (double)k - 1.0) * (a1 + eta * da1) - (double)(k + m_abs - 1) * da0) / (double)(k - m_abs);
        a0 = a1; da0 = da1;
        a1 = ak; da1 = dak;
    }
    *poly_out = a1;
    *dpoly_deta_out = da1;
}

static double aim_eto_norm_plm(int ell, int m_abs)
{
    double ratio = 1.0;
    for (int k = ell - m_abs + 1; k <= ell + m_abs; ++k) ratio *= (double)k;
    return sqrt((2.0 * (double)ell + 1.0) / (2.0 * ratio));
}

typedef struct aim_eto_state_ctx {
    aim_eto_dm_config cfg;
    double a;
    double R;
    double zeta;
    double c_eff;
    int32_t is_nr;
    int32_t m_max;
    int32_t n_xi;
    int32_t n_eta;
    int32_t nb_spatial;
    int32_t n_spinor;
    int32_t nu_q;
    int32_t nt_q;
    int32_t nphi_q;
    double E_elec;
    double M_tot;
    double mA;
    double mB;
    double qe_eff;
    double qA_eff;
    double qB_eff;
    double kin_scale;
    double r_rms_A;
    double r_rms_B;
    double *c_re; /* [n_spinor] eigenvector coefficients of state (+) */
    double *c_im; /* [n_spinor] */
    double *u_q;
    double *w_u;
    double *th_q;
    double *w_th;
    double *phi_q;
    double *w_phi;
} aim_eto_state_ctx;

static double aim_eto_eval_nuc_pot(const aim_eto_state_ctx *sc, double x, double y, double z, double rA, double rB)
{
    double v = 0.0;
    if (sc->cfg.Z_A > 0.0) {
        if (sc->cfg.finite_nucleus && sc->r_rms_A > 0.0) {
            double rt_z = sqrt(1.5) / sc->r_rms_A;
            double xA = rt_z * rA;
            double fA = (xA < 1e-6) ? (2.0 * rt_z / sqrt(AIM_ETO_PI)) * (1.0 - xA * xA / 3.0) : erf(xA) / rA;
            v -= sc->cfg.Z_A * fA;
        } else {
            v -= sc->cfg.Z_A / ((rA > 1e-13) ? rA : 1e-13);
        }
    }
    if (sc->cfg.Z_B > 0.0) {
        if (sc->cfg.finite_nucleus && sc->r_rms_B > 0.0) {
            double rt_z = sqrt(1.5) / sc->r_rms_B;
            double xB = rt_z * rB;
            double fB = (xB < 1e-6) ? (2.0 * rt_z / sqrt(AIM_ETO_PI)) * (1.0 - xB * xB / 3.0) : erf(xB) / rB;
            v -= sc->cfg.Z_B * fB;
        } else {
            v -= sc->cfg.Z_B / ((rB > 1e-13) ? rB : 1e-13);
        }
    }
    /* Diagonalize at the nuclear midpoint. Moving the electrostatic
     * origin adds a scalar q E.O to each particle's energy. It cancels
     * identically from the Dirac balance denominator E + 2c^2 - V. */
    v -= sc->qe_eff * (sc->cfg.e_field_au[0] * x + sc->cfg.e_field_au[1] * y + sc->cfg.e_field_au[2] * z);
    return v;
}

/* The regular factors multiply powers of sinh(u) and sin(theta) for
 * |m|>0. Both the clamped spinor and three-body tensor products use
 * these same functions and derivatives. */
AIM_INTERNAL void aim_eto_prolate_radial(int n, int m, double zeta, double u,
                                         double *value, double *derivative)
{
    double y = 2.0 * zeta * (cosh(u) - 1.0);
    double ex = exp(-0.5 * y), su = sinh(u);
    for (int p = 0; p < n; ++p) {
        double lag = aim_eto_laguerre(p, (double)m, y);
        double dl = p ? -2.0*zeta*aim_eto_laguerre(p-1, (double)(m+1), y) : 0.0;
        value[p] = lag * ex;
        derivative[p] = su * ((-zeta * lag + dl) * ex);
    }
}

AIM_INTERNAL void aim_eto_prolate_angular(int n, int m, double theta,
                                          double *value, double *derivative)
{
    double ct = cos(theta), st = sin(theta);
    for (int q = 0; q < n; ++q) {
        double polynomial, dp;
        aim_eto_assoc_poly(m+q, m, ct, &polynomial, &dp);
        double norm = aim_eto_norm_plm(m+q,m);
        value[q] = norm * polynomial;
        derivative[q] = norm * (-st * dp);
    }
}

static void aim_eto_eval_basis_2d_pt(const aim_eto_state_ctx *sc, double u, double th,
                                     double *g_out, double *gu_out, double *gth_out)
{
    size_t idx = 0;
    for (int m = 0; m <= sc->m_max; ++m) {
        double radial[AIM_ETO_MAX_XI], du[AIM_ETO_MAX_XI];
        double angular[AIM_ETO_MAX_ETA], dt[AIM_ETO_MAX_ETA];
        aim_eto_prolate_radial(sc->n_xi,m,sc->zeta,u,radial,du);
        aim_eto_prolate_angular(sc->n_eta,m,th,angular,dt);
        for (int p = 0; p < sc->n_xi; ++p) {
            for (int q = 0; q < sc->n_eta; ++q, ++idx) {
                g_out[idx] = radial[p] * angular[q];
                gu_out[idx] = du[p] * angular[q];
                gth_out[idx] = radial[p] * dt[q];
            }
        }
    }
}

/* Evaluate (sigma . pi) on basis column J = ((m_idx * n_sp + pq) * 2 + spin) at 3D point (u, th, phi).
 * Uses internal CM gauge origin (0,0,0) for covariant derivative inside the variational ETO basis;
 * London global gauge factor restores arbitrary cfg.gauge_origin_bohr identically! */
static void aim_eto_eval_spinor_pt(
    const aim_eto_state_ctx *sc,
    double x,
    double y,
    double z,
    double u,
    double th,
    double phi,
    const double *c_re,
    const double *c_im,
    double V_pt,
    double phi_re_out[2],
    double phi_im_out[2],
    double chi_re_out[2],
    double chi_im_out[2])
{
    size_t n2d = (size_t)(sc->m_max + 1) * (size_t)sc->n_xi * (size_t)sc->n_eta;
    double local_buf[3 * AIM_ETO_LOCAL_BASIS_CAP];
    double *heap_buf = (n2d > AIM_ETO_LOCAL_BASIS_CAP)
        ? (double *)malloc(3u * n2d * sizeof(double))
        : NULL;
    if (n2d > AIM_ETO_LOCAL_BASIS_CAP && !heap_buf) {
        phi_re_out[0] = phi_re_out[1] = 0.0;
        phi_im_out[0] = phi_im_out[1] = 0.0;
        chi_re_out[0] = chi_re_out[1] = 0.0;
        chi_im_out[0] = chi_im_out[1] = 0.0;
        return;
    }
    double *g_buf = heap_buf ? heap_buf : local_buf;
    double *gu_buf = g_buf + n2d;
    double *gth_buf = gu_buf + n2d;
    aim_eto_eval_basis_2d_pt(sc, u, th, g_buf, gu_buf, gth_buf);

    double cu = cosh(u), su = sinh(u), ct = cos(th), st = sin(th);
    double denom_g = sc->a * (cu * cu - ct * ct);
    if (denom_g < 1e-18) denom_g = 1e-18;
    double r_cyl = sc->a * su * st;
    double rt_kin = sqrt(sc->kin_scale);

    double Bx = sc->cfg.b_field_au[0], By = sc->cfg.b_field_au[1], Bz = sc->cfg.b_field_au[2];
    /* An orbital in the shifted symmetric gauge carries exp(i k.r),
     * k = B x origin / 2. Evaluate A about that origin and include
     * the derivative of its London phase in the kinematic momentum. */
    const double *origin = sc->cfg.gauge_origin_bohr;
    double kx = 0.5 * (By * origin[2] - Bz * origin[1]);
    double ky = 0.5 * (Bz * origin[0] - Bx * origin[2]);
    double kz = 0.5 * (Bx * origin[1] - By * origin[0]);
    double dx = x-origin[0], dy = y-origin[1], dz = z-origin[2];
    double Ax = rt_kin * (0.5 * (By * dz - Bz * dy) + kx);
    double Ay = rt_kin * (0.5 * (Bz * dx - Bx * dz) + ky);
    double Az = rt_kin * (0.5 * (Bx * dy - By * dx) + kz);

    double l_re[2] = {0.0, 0.0}, l_im[2] = {0.0, 0.0};
    double sp_re[2] = {0.0, 0.0}, sp_im[2] = {0.0, 0.0};
    int32_t n_sp = sc->n_xi * sc->n_eta;
    int32_t n_m = 2 * sc->m_max + 1;

    for (int32_t mi = 0; mi < n_m; ++mi) {
        int32_t m = mi - sc->m_max;
        int32_t ma = (m < 0) ? -m : m;
        double rho_a = r_cyl / sc->a;
        double rad_m1 = (ma == 0) ? 0.0 : ((ma == 1) ? (1.0 / sc->a) : ((ma == 2) ? (rho_a / sc->a) : (pow(rho_a, (double)(ma - 1)) / sc->a)));
        double rad_pow = (ma == 0) ? 1.0 : ((ma == 1) ? rho_a : ((ma == 2) ? (rho_a * rho_a) : (rad_m1 * r_cyl)));
        double ep0_re = cos((double)m * phi) / sqrt(2.0 * AIM_ETO_PI);
        double ep0_im = sin((double)m * phi) / sqrt(2.0 * AIM_ETO_PI);
        double epp_re = cos((double)(m + 1) * phi) / sqrt(2.0 * AIM_ETO_PI);
        double epp_im = sin((double)(m + 1) * phi) / sqrt(2.0 * AIM_ETO_PI);
        double epm_re = cos((double)(m - 1) * phi) / sqrt(2.0 * AIM_ETO_PI);
        double epm_im = sin((double)(m - 1) * phi) / sqrt(2.0 * AIM_ETO_PI);

        for (int32_t pq = 0; pq < n_sp; ++pq) {
            size_t bidx = (size_t)ma * (size_t)n_sp + (size_t)pq;
            double g = g_buf[bidx];
            double gu = gu_buf[bidx];
            double gth = gth_buf[bidx];
            double dg_drho = (cu * st * gu + su * ct * gth) / denom_g;
            double dg_dz   = (su * ct * gu - cu * st * gth) / denom_g;

            double val = rad_pow * g;
            double dval_dz = rad_pow * dg_dz;
            double op_plus = (m >= 0) ? (rad_pow * dg_drho) : (rad_pow * dg_drho + 2.0 * (double)ma * rad_m1 * g);
            double op_minus = (m <= 0) ? (rad_pow * dg_drho) : (rad_pow * dg_drho + 2.0 * (double)ma * rad_m1 * g);

            double ph_re = val * ep0_re;
            double ph_im = val * ep0_im;

            /* (-i d/dz + Az) * Phi */
            double piz_re = rt_kin * (dval_dz * ep0_im) + Az * ph_re;
            double piz_im = rt_kin * (-dval_dz * ep0_re) + Az * ph_im;

            /* (-i (dx + i dy) + (Ax + i Ay)) * Phi */
            double pip_re = rt_kin * (op_plus * epp_im) + Ax * ph_re - Ay * ph_im;
            double pip_im = rt_kin * (-op_plus * epp_re) + Ax * ph_im + Ay * ph_re;

            /* (-i (dx - i dy) + (Ax - i Ay)) * Phi */
            double pim_re = rt_kin * (op_minus * epm_im) + Ax * ph_re + Ay * ph_im;
            double pim_im = rt_kin * (-op_minus * epm_re) + Ax * ph_im - Ay * ph_re;

            size_t j_up = (size_t)(mi * n_sp + pq) * 2u;
            size_t j_dn = j_up + 1u;
            double cu_r = c_re[j_up], cu_i = c_im[j_up];
            double cd_r = c_re[j_dn], cd_i = c_im[j_dn];

            l_re[0] += cu_r * ph_re - cu_i * ph_im;
            l_im[0] += cu_r * ph_im + cu_i * ph_re;
            l_re[1] += cd_r * ph_re - cd_i * ph_im;
            l_im[1] += cd_r * ph_im + cd_i * ph_re;

            sp_re[0] += (cu_r * piz_re - cu_i * piz_im) + (cd_r * pim_re - cd_i * pim_im);
            sp_im[0] += (cu_r * piz_im + cu_i * piz_re) + (cd_r * pim_im + cd_i * pim_re);
            sp_re[1] += (cu_r * pip_re - cu_i * pip_im) - (cd_r * piz_re - cd_i * piz_im);
            sp_im[1] += (cu_r * pip_im + cu_i * pip_re) - (cd_r * piz_im + cd_i * piz_re);
        }
    }

    double phase = kx*x + ky*y + kz*z;
    if (phase != 0.0) {
        double cs = cos(phase), sn = sin(phase);
        for (int spin = 0; spin < 2; ++spin) {
            double re = l_re[spin], im = l_im[spin];
            l_re[spin] = cs*re - sn*im;
            l_im[spin] = sn*re + cs*im;
            re = sp_re[spin]; im = sp_im[spin];
            sp_re[spin] = cs*re - sn*im;
            sp_im[spin] = sn*re + cs*im;
        }
    }

    phi_re_out[0] = l_re[0]; phi_im_out[0] = l_im[0];
    phi_re_out[1] = l_re[1]; phi_im_out[1] = l_im[1];

    if (sc->is_nr) {
        chi_re_out[0] = 0.5 * sp_re[0]; chi_im_out[0] = 0.5 * sp_im[0];
        chi_re_out[1] = 0.5 * sp_re[1]; chi_im_out[1] = 0.5 * sp_im[1];
    } else {
        double denom = sc->E_elec + 2.0 * sc->c_eff * sc->c_eff - V_pt;
        double inv = sc->c_eff / denom;
        chi_re_out[0] = inv * sp_re[0]; chi_im_out[0] = inv * sp_im[0];
        chi_re_out[1] = inv * sp_re[1]; chi_im_out[1] = inv * sp_im[1];
    }
    free(heap_buf);
}

/* Evaluate basis and (sigma.pi) spinor rows over radial index slab [iu0, iu1). */
static void aim_eto_eval_u_tile(
    const aim_eto_state_ctx *sc,
    int scalar,
    int spin_count,
    int nphi,
    double Bx,
    double By,
    double Bz,
    double rt_kin,
    int32_t iu0,
    int32_t iu1,
    double *g_buf,
    double *gu_buf,
    double *gth_buf,
    double *w_buf,
    double *V_buf,
    double *P_re,
    double *P_im,
    double *sp0_re,
    double *sp0_im,
    double *sp1_re,
    double *sp1_im,
    size_t *tile_pts_out)
{
    int32_t ns = sc->nb_spatial * spin_count;
    int32_t n_sp = sc->n_xi * sc->n_eta;
    int32_t n_m = 2 * sc->m_max + 1;
    size_t pt = 0;
    for (int32_t iu = iu0; iu < iu1; ++iu) {
        double u = sc->u_q[iu];
        double cu = cosh(u), su = sinh(u);
        for (int32_t it = 0; it < sc->nt_q; ++it) {
            double th = sc->th_q[it];
            double ct = cos(th), st = sin(th);
            double denom_g = sc->a * (cu * cu - ct * ct);
            double dV_2d = (sc->a * sc->a * sc->a) * (cu * cu - ct * ct) * su * st * sc->w_u[iu] * sc->w_th[it];
            double rA = sc->a * (cu + ct);
            double rB = sc->a * (cu - ct);
            double r_cyl = sc->a * su * st;
            double z = sc->a * cu * ct;

            aim_eto_eval_basis_2d_pt(sc, u, th, g_buf, gu_buf, gth_buf);

            for (int32_t ip = 0; ip < nphi; ++ip) {
                double phi = sc->phi_q[ip];
                double x = r_cyl * cos(phi);
                double y = r_cyl * sin(phi);
                double Ax = rt_kin * 0.5 * (By * z - Bz * y);
                double Ay = rt_kin * 0.5 * (Bz * x - Bx * z);
                double Az = rt_kin * 0.5 * (Bx * y - By * x);

                w_buf[pt] = dV_2d * (2.0 * AIM_ETO_PI / nphi);
                V_buf[pt] = aim_eto_eval_nuc_pot(sc, x, y, z, rA, rB);

                for (int32_t mi = 0; mi < n_m; ++mi) {
                    int32_t m = mi - sc->m_max;
                    int32_t ma = (m < 0) ? -m : m;
                    double rho_a = r_cyl / sc->a;
                    double rad_m1 = (ma == 0) ? 0.0 : ((ma == 1) ? (1.0 / sc->a) : ((ma == 2) ? (rho_a / sc->a) : (pow(rho_a, (double)(ma - 1)) / sc->a)));
                    double rad_pow = (ma == 0) ? 1.0 : ((ma == 1) ? rho_a : ((ma == 2) ? (rho_a * rho_a) : (rad_m1 * r_cyl)));
                    double ep0_re = cos((double)m * phi) / sqrt(2.0 * AIM_ETO_PI);
                    double ep0_im = sin((double)m * phi) / sqrt(2.0 * AIM_ETO_PI);
                    double epp_re = cos((double)(m + 1) * phi) / sqrt(2.0 * AIM_ETO_PI);
                    double epp_im = sin((double)(m + 1) * phi) / sqrt(2.0 * AIM_ETO_PI);
                    double epm_re = cos((double)(m - 1) * phi) / sqrt(2.0 * AIM_ETO_PI);
                    double epm_im = sin((double)(m - 1) * phi) / sqrt(2.0 * AIM_ETO_PI);

                    for (int32_t pq = 0; pq < n_sp; ++pq) {
                        size_t bidx = (size_t)ma * (size_t)n_sp + (size_t)pq;
                        double g = g_buf[bidx];
                        double gu = gu_buf[bidx];
                        double gth = gth_buf[bidx];
                        double dg_drho = (cu * st * gu + su * ct * gth) / denom_g;
                        double dg_dz   = (su * ct * gu - cu * st * gth) / denom_g;

                        double val = rad_pow * g;
                        double dval_dz = rad_pow * dg_dz;
                        double op_plus = (m >= 0) ? (rad_pow * dg_drho) : (rad_pow * dg_drho + 2.0 * (double)ma * rad_m1 * g);
                        double op_minus = (m <= 0) ? (rad_pow * dg_drho) : (rad_pow * dg_drho + 2.0 * (double)ma * rad_m1 * g);

                        double ph_re = val * ep0_re;
                        double ph_im = val * ep0_im;
                        if (P_re) {
                            size_t j_sp = pt * (size_t)sc->nb_spatial + (size_t)(mi * n_sp + pq);
                            P_re[j_sp] = ph_re;
                            P_im[j_sp] = ph_im;
                        }
                        if (sp0_re) {
                            double piz_re = rt_kin * (dval_dz * ep0_im) + Az * ph_re;
                            double piz_im = rt_kin * (-dval_dz * ep0_re) + Az * ph_im;
                            double pip_re = rt_kin * (op_plus * epp_im) + Ax * ph_re - Ay * ph_im;
                            double pip_im = rt_kin * (-op_plus * epp_re) + Ax * ph_im + Ay * ph_re;
                            double pim_re = rt_kin * (op_minus * epm_im) + Ax * ph_re + Ay * ph_im;
                            double pim_im = rt_kin * (-op_minus * epm_re) + Ax * ph_im - Ay * ph_re;
                            size_t j_up = pt * (size_t)ns + (size_t)(mi * n_sp + pq) * (size_t)spin_count;
                            sp0_re[j_up] = piz_re; sp0_im[j_up] = piz_im;
                            sp1_re[j_up] = pip_re; sp1_im[j_up] = pip_im;
                            if (!scalar) {
                                size_t j_dn = j_up + 1u;
                                sp0_re[j_dn] = pim_re; sp0_im[j_dn] = pim_im;
                                sp1_re[j_dn] = -piz_re; sp1_im[j_dn] = -piz_im;
                            }
                        }
                    }
                }
                ++pt;
            }
        }
    }
    *tile_pts_out = pt;
}

typedef struct aim_eto_eigenspace {
    int32_t scalar;
    int32_t spin_count;
    int32_t nphi;
    int32_t ns;
    int32_t nk;
    int32_t sel_idx;
    double  E0;
    double  small_norm;
    double *evals;  /* [nk] */
    double *vec_re; /* [ns * nk] row i, col mode k */
    double *vec_im; /* [ns * nk] */
} aim_eto_eigenspace;

static void aim_eto_eigenspace_free(aim_eto_eigenspace *e)
{
    if (!e) return;
    free(e->evals);
    free(e->vec_re);
    free(e->vec_im);
    memset(e, 0, sizeof(*e));
}

/* Assemble and solve Dirac-Maxwell min-max pencil S(E) = <sp|w(E)|sp> + <phi|V-E|phi>, B = <phi|phi> */
static int32_t aim_eto_solve_system_eig(
    aim_eto_state_ctx *sc, int32_t Kramers_which, aim_eto_eigenspace *eig_out)
{
    if (!sc) return AIM_ERR_ARG;
    /* The two spin projections have identical diagonal blocks in the zero-field
     * m=0 subspace.  Choose a real spin-up representative so radial derivatives
     * between knots do not differentiate arbitrary Kramers rotations. */
    int scalar = sc->m_max == 0 &&
        sc->cfg.b_field_au[0] == 0.0 && sc->cfg.b_field_au[1] == 0.0 && sc->cfg.b_field_au[2] == 0.0;
    int spin_count = scalar ? 1 : 2;
    int nphi = scalar ? 1 : sc->nphi_q;
    if (sc->nb_spatial <= 0 || sc->nb_spatial > INT32_MAX / spin_count ||
        sc->n_xi <= 0 || sc->n_eta <= 0 || sc->n_xi > INT32_MAX / sc->n_eta ||
        sc->m_max < 0 || sc->m_max > (INT32_MAX - 1) / 2 || sc->nu_q <= 0 || sc->nt_q <= 0 || nphi <= 0)
        return AIM_ERR_RANGE;
    int32_t ns = sc->nb_spatial * spin_count;
    int32_t n_sp = sc->n_xi * sc->n_eta;
    size_t ns_size = (size_t)ns, nsp_size = (size_t)sc->nb_spatial;
    size_t nux = (size_t)sc->nu_q, nt = (size_t)sc->nt_q, nphi_size = (size_t)nphi;
    if (nux > SIZE_MAX / nt) return AIM_ERR_RANGE;
    size_t npts = nux * nt;
    if (npts > SIZE_MAX / nphi_size) return AIM_ERR_RANGE;
    npts *= nphi_size;
    if (npts > (size_t)INT32_MAX || npts > SIZE_MAX / ns_size ||
        npts * ns_size > SIZE_MAX / sizeof(double) || npts > SIZE_MAX / nsp_size ||
        npts * nsp_size > SIZE_MAX / sizeof(double) ||
        ns_size > SIZE_MAX / ns_size || ns_size * ns_size > SIZE_MAX / sizeof(double) ||
        nsp_size > SIZE_MAX / nsp_size || nsp_size * nsp_size > SIZE_MAX / sizeof(double))
        return AIM_ERR_RANGE;
    size_t npts_ns = npts * ns_size;
    size_t n2 = ns_size * ns_size, nsp2 = nsp_size * nsp_size;

    size_t pts_per_u = nt * nphi_size;
    int32_t tile_u = (pts_per_u > 0u && pts_per_u < 4096u) ? (int32_t)(4096u / pts_per_u) : 1;
    if (tile_u > sc->nu_q) tile_u = sc->nu_q;
    size_t max_tile_pts = (size_t)tile_u * pts_per_u;
    if (max_tile_pts > (size_t)INT32_MAX) return AIM_ERR_RANGE;
    size_t tile_ns = max_tile_pts * ns_size;
    size_t tile_nsp = max_tile_pts * nsp_size;

    /* Cache full spinor tables only when <= 96 MiB total; otherwise stream by u-tile. */
    int cache_spinor = (npts_ns <= 3000000u) ? 1 : 0;
    size_t sp_alloc_pts = cache_spinor ? npts : max_tile_pts;
    size_t sp_alloc_len = sp_alloc_pts * ns_size;

    double *sp0_re = (double *)calloc(sp_alloc_len, sizeof(double));
    double *sp0_im = (double *)calloc(sp_alloc_len, sizeof(double));
    double *sp1_re = (double *)calloc(sp_alloc_len, sizeof(double));
    double *sp1_im = (double *)calloc(sp_alloc_len, sizeof(double));
    double *w_pt = (double *)calloc(sp_alloc_pts, sizeof(double));
    double *V_pt = (double *)calloc(sp_alloc_pts, sizeof(double));
    double *P_re  = (double *)calloc(tile_nsp, sizeof(double));
    double *P_im  = (double *)calloc(tile_nsp, sizeof(double));
    double *WP_re = (double *)calloc(tile_nsp, sizeof(double));
    double *WP_im = (double *)calloc(tile_nsp, sizeof(double));
    double *Vsp_re = (double *)calloc(nsp2, sizeof(double));
    double *Vsp_im = (double *)calloc(nsp2, sizeof(double));
    double *W_re = (double *)calloc(tile_ns, sizeof(double));
    double *W_im = (double *)calloc(tile_ns, sizeof(double));
    double *S_re = (double *)calloc(n2, sizeof(double));
    double *S_im = (double *)calloc(n2, sizeof(double));
    int32_t nsp = sc->nb_spatial;
    double *Bsp_re = (double *)calloc(nsp2, sizeof(double));
    double *Bsp_im = (double *)calloc(nsp2, sizeof(double));
    double *ev_b = (double *)calloc((size_t)nsp, sizeof(double));
    double *U_re = (double *)calloc(nsp2, sizeof(double));
    double *U_im = (double *)calloc(nsp2, sizeof(double));
    size_t n2d = (size_t)(sc->m_max + 1) * (size_t)n_sp;
    double *g_buf = (double *)calloc(n2d, sizeof(double));
    double *gu_buf = (double *)calloc(n2d, sizeof(double));
    double *gth_buf = (double *)calloc(n2d, sizeof(double));
    if (!sp0_re || !sp0_im || !sp1_re || !sp1_im || !w_pt || !V_pt ||
        !P_re || !P_im || !WP_re || !WP_im || !Vsp_re || !Vsp_im || !W_re || !W_im || !S_re || !S_im ||
        !Bsp_re || !Bsp_im || !ev_b || !U_re || !U_im || !g_buf || !gu_buf || !gth_buf) {
        free(g_buf); free(gu_buf); free(gth_buf);
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(P_re); free(P_im); free(WP_re); free(WP_im); free(Vsp_re); free(Vsp_im);
        free(W_re); free(W_im); free(S_re); free(S_im);
        free(Bsp_re); free(Bsp_im); free(ev_b); free(U_re); free(U_im);
        return AIM_ERR_NOMEM;
    }

    double Bx = sc->cfg.b_field_au[0], By = sc->cfg.b_field_au[1], Bz = sc->cfg.b_field_au[2];
    double rt_kin = sqrt(sc->kin_scale);

    int32_t rc = AIM_OK;
    for (int32_t iu0 = 0; iu0 < sc->nu_q && rc == AIM_OK; iu0 += tile_u) {
        int32_t iu1 = (iu0 + tile_u < sc->nu_q) ? (iu0 + tile_u) : sc->nu_q;
        size_t pt_off = cache_spinor ? ((size_t)iu0 * pts_per_u) : 0u;
        size_t npt_t = 0;
        aim_eto_eval_u_tile(
            sc, scalar, spin_count, nphi, Bx, By, Bz, rt_kin, iu0, iu1,
            g_buf, gu_buf, gth_buf,
            w_pt + pt_off, V_pt + pt_off, P_re, P_im,
            cache_spinor ? (sp0_re + pt_off * ns_size) : NULL,
            cache_spinor ? (sp0_im + pt_off * ns_size) : NULL,
            cache_spinor ? (sp1_re + pt_off * ns_size) : NULL,
            cache_spinor ? (sp1_im + pt_off * ns_size) : NULL,
            &npt_t);
        int32_t np_t = (int32_t)npt_t;
        const double *wt = w_pt + pt_off;
        const double *Vt = V_pt + pt_off;

        for (size_t p = 0; p < npt_t; ++p) {
            double w = wt[p];
            for (int32_t a = 0; a < nsp; ++a) {
                double pr = P_re[p * (size_t)nsp + (size_t)a];
                double pi = P_im[p * (size_t)nsp + (size_t)a];
                WP_re[p * (size_t)nsp + (size_t)a] = w * pr;
                WP_im[p * (size_t)nsp + (size_t)a] = w * pi;
            }
        }
        rc = aim_dgemm(1, 0, nsp, nsp, np_t, 1.0, P_re, WP_re, 1.0, Bsp_re);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_t, 1.0, P_im, WP_im, 1.0, Bsp_re);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_t, 1.0, P_re, WP_im, 1.0, Bsp_im);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_t, -1.0, P_im, WP_re, 1.0, Bsp_im);

        for (size_t p = 0; p < npt_t; ++p) {
            double wv = wt[p] * Vt[p];
            for (int32_t a = 0; a < nsp; ++a) {
                WP_re[p * (size_t)nsp + (size_t)a] = wv * P_re[p * (size_t)nsp + (size_t)a];
                WP_im[p * (size_t)nsp + (size_t)a] = wv * P_im[p * (size_t)nsp + (size_t)a];
            }
        }
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, nsp, nsp, np_t, 1.0, P_re, WP_re, 1.0, Vsp_re);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_t, 1.0, P_im, WP_im, 1.0, Vsp_re);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_t, 1.0, P_re, WP_im, 1.0, Vsp_im);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_t, -1.0, P_im, WP_re, 1.0, Vsp_im);
    }
    free(P_re); P_re = NULL;
    free(P_im); P_im = NULL;
    free(WP_re); WP_re = NULL;
    free(WP_im); WP_im = NULL;
    if (cache_spinor) {
        free(g_buf); g_buf = NULL;
        free(gu_buf); gu_buf = NULL;
        free(gth_buf); gth_buf = NULL;
    }
    if (rc != AIM_OK) {
        free(g_buf); free(gu_buf); free(gth_buf);
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(Vsp_re); free(Vsp_im);
        free(W_re); free(W_im); free(S_re); free(S_im);
        free(Bsp_re); free(Bsp_im); free(ev_b); free(U_re); free(U_im);
        return rc;
    }

    /* Equilibrate basis norms before comparing canonical overlap
     * eigenvalues: radial powers and the physical volume carry different
     * scales across R and m. */
    double *inv_norm = (double *)calloc((size_t)nsp, sizeof(double));
    if (!inv_norm) {
        free(g_buf); free(gu_buf); free(gth_buf);
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(Vsp_re); free(Vsp_im);
        free(W_re); free(W_im); free(S_re); free(S_im);
        free(Bsp_re); free(Bsp_im); free(ev_b); free(U_re); free(U_im);
        return AIM_ERR_NOMEM;
    }
    for (int i = 0; i < nsp; ++i) {
        double sii = Bsp_re[(size_t)i*(size_t)nsp + (size_t)i];
        inv_norm[i] = sii > 0.0 ? 1.0/sqrt(sii) : 0.0;
    }
    for (int i = 0; i < nsp; ++i) {
        for (int j = 0; j < nsp; ++j) {
            size_t ij = (size_t)i*(size_t)nsp + (size_t)j;
            Bsp_re[ij] *= inv_norm[i]*inv_norm[j];
            Bsp_im[ij] *= inv_norm[i]*inv_norm[j];
        }
    }
    rc = scalar ? aim_dsyev(nsp, Bsp_re, ev_b, U_re)
                : aim_hermitian_eig(nsp, Bsp_re, Bsp_im, ev_b, U_re, U_im);
    if (rc == AIM_OK && (!(ev_b[nsp - 1] > 0.0) || !isfinite(ev_b[nsp - 1]))) rc = AIM_ERR_CONVERGE;
    if (rc != AIM_OK) {
        free(inv_norm);
        free(g_buf); free(gu_buf); free(gth_buf);
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(Vsp_re); free(Vsp_im);
        free(W_re); free(W_im); free(S_re); free(S_im);
        free(Bsp_re); free(Bsp_im); free(ev_b); free(U_re); free(U_im);
        return rc;
    }
    double smax = ev_b[nsp - 1];
    double overlap_cutoff = 64.0*DBL_EPSILON*nsp*smax;
    int32_t nk_sp = 0;
    for (int32_t k = 0; k < nsp; ++k) {
        if (ev_b[k] > overlap_cutoff) ++nk_sp;
    }
    int32_t nk = spin_count * nk_sp;
    double *X_re = (double *)calloc((size_t)ns * (size_t)nk, sizeof(double));
    double *X_im = (double *)calloc((size_t)ns * (size_t)nk, sizeof(double));
    double *H_re = (double *)calloc((size_t)nk * (size_t)nk, sizeof(double));
    double *H_im = (double *)calloc((size_t)nk * (size_t)nk, sizeof(double));
    double *T_re = (double *)calloc((size_t)ns * (size_t)nk, sizeof(double));
    double *T_im = (double *)calloc((size_t)ns * (size_t)nk, sizeof(double));
    double *C_re = (double *)calloc((size_t)nk * (size_t)nk, sizeof(double));
    double *C_im = (double *)calloc((size_t)nk * (size_t)nk, sizeof(double));
    double *ev_h = (double *)calloc((size_t)nk, sizeof(double));
    if (!X_re || !X_im || !H_re || !H_im || !T_re || !T_im || !C_re || !C_im || !ev_h) {
        free(inv_norm);
        free(g_buf); free(gu_buf); free(gth_buf);
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(Vsp_re); free(Vsp_im);
        free(W_re); free(W_im); free(S_re); free(S_im);
        free(Bsp_re); free(Bsp_im); free(ev_b); free(U_re); free(U_im);
        free(X_re); free(X_im); free(H_re); free(H_im); free(T_re); free(T_im); free(C_re); free(C_im); free(ev_h);
        return AIM_ERR_NOMEM;
    }
    int32_t col_sp = 0;
    for (int32_t k = 0; k < nsp; ++k) {
        if (ev_b[k] <= overlap_cutoff) continue;
        double inv = 1.0 / sqrt(ev_b[k]);
        for (int32_t i = 0; i < nsp; ++i) {
            double xr = U_re[(size_t)i * (size_t)nsp + (size_t)k] * inv * inv_norm[i];
            double xi = U_im[(size_t)i * (size_t)nsp + (size_t)k] * inv * inv_norm[i];
            for (int spin = 0; spin < spin_count; ++spin) {
                size_t idx = (size_t)(spin_count * i + spin) * (size_t)nk + (size_t)(spin_count * col_sp + spin);
                X_re[idx] = xr;
                X_im[idx] = xi;
            }
        }
        ++col_sp;
    }
    free(inv_norm);

    double E_cur = -1.1;
    if (sc->cfg.Z_B <= 0.0) E_cur = -0.5 * sc->cfg.Z_A * sc->cfg.Z_A;
    else if (Kramers_which == 2) E_cur = -0.60;
    int max_it = sc->is_nr ? 2 : 12;
    int32_t sel_idx = (Kramers_which == 1 && nk > 1) ? 1 : 0;

    for (int it = 0; it < max_it; ++it) {
        memset(S_re, 0, n2 * sizeof(double));
        memset(S_im, 0, n2 * sizeof(double));

        for (int32_t a = 0; a < nsp; ++a) {
            for (int32_t b = 0; b < nsp; ++b) {
                double vr = Vsp_re[(size_t)a * (size_t)nsp + (size_t)b];
                double vi = Vsp_im[(size_t)a * (size_t)nsp + (size_t)b];
                for (int spin = 0; spin < spin_count; ++spin) {
                    size_t ab = (size_t)(spin_count*a + spin) * (size_t)ns + (size_t)(spin_count*b + spin);
                    S_re[ab] = vr;
                    S_im[ab] = vi;
                }
            }
        }

        for (int32_t iu0 = 0; iu0 < sc->nu_q && rc == AIM_OK; iu0 += tile_u) {
            int32_t iu1 = (iu0 + tile_u < sc->nu_q) ? (iu0 + tile_u) : sc->nu_q;
            size_t pt_off = cache_spinor ? ((size_t)iu0 * pts_per_u) : 0u;
            size_t npt_t = (size_t)(iu1 - iu0) * pts_per_u;
            if (!cache_spinor) {
                aim_eto_eval_u_tile(
                    sc, scalar, spin_count, nphi, Bx, By, Bz, rt_kin, iu0, iu1,
                    g_buf, gu_buf, gth_buf,
                    w_pt, V_pt, NULL, NULL,
                    sp0_re, sp0_im, sp1_re, sp1_im, &npt_t);
            }
            int32_t np_t = (int32_t)npt_t;
            const double *wt = w_pt + pt_off;
            const double *Vt = V_pt + pt_off;
            const double *s0r = sp0_re + pt_off * ns_size;
            const double *s0i = sp0_im + pt_off * ns_size;
            const double *s1r = sp1_re + pt_off * ns_size;
            const double *s1i = sp1_im + pt_off * ns_size;

            for (size_t p = 0; p < npt_t; ++p) {
                double w = wt[p];
                double V = Vt[p];
                double gap = E_cur + 2.0 * sc->c_eff * sc->c_eff - V;
                if (!sc->is_nr && (!(gap > 0.0) || !isfinite(gap))) { rc = AIM_ERR_RANGE; break; }
                double w_kb = sc->is_nr ? (0.5 * w) : (w * (sc->c_eff * sc->c_eff) / gap);
                for (int32_t i = 0; i < ns; ++i) {
                    W_re[p * ns_size + (size_t)i] = w_kb * s0r[p * ns_size + (size_t)i];
                    W_im[p * ns_size + (size_t)i] = w_kb * s0i[p * ns_size + (size_t)i];
                }
            }
            if (rc != AIM_OK) break;
            rc = aim_dgemm(1, 0, ns, ns, np_t, 1.0, s0i, W_im, 1.0, S_re);
            if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_t, 1.0, s0r, W_re, 1.0, S_re);
            if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_t, 1.0, s0r, W_im, 1.0, S_im);
            if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_t, -1.0, s0i, W_re, 1.0, S_im);
            if (rc != AIM_OK) break;

            for (size_t p = 0; p < npt_t; ++p) {
                double w = wt[p];
                double V = Vt[p];
                double gap = E_cur + 2.0 * sc->c_eff * sc->c_eff - V;
                double w_kb = sc->is_nr ? (0.5 * w) : (w * (sc->c_eff * sc->c_eff) / gap);
                for (int32_t i = 0; i < ns; ++i) {
                    W_re[p * ns_size + (size_t)i] = w_kb * s1r[p * ns_size + (size_t)i];
                    W_im[p * ns_size + (size_t)i] = w_kb * s1i[p * ns_size + (size_t)i];
                }
            }
            rc = aim_dgemm(1, 0, ns, ns, np_t, 1.0, s1i, W_im, 1.0, S_re);
            if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_t, 1.0, s1r, W_re, 1.0, S_re);
            if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_t, 1.0, s1r, W_im, 1.0, S_im);
            if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_t, -1.0, s1i, W_re, 1.0, S_im);
        }
        if (rc != AIM_OK) break;

        for (int32_t i = 0; i < ns; ++i) {
            S_im[(size_t)i * (size_t)ns + (size_t)i] = 0.0;
            for (int32_t j = i + 1; j < ns; ++j) {
                double sr = 0.5 * (S_re[(size_t)i * (size_t)ns + (size_t)j] + S_re[(size_t)j * (size_t)ns + (size_t)i]);
                double si = 0.5 * (S_im[(size_t)i * (size_t)ns + (size_t)j] - S_im[(size_t)j * (size_t)ns + (size_t)i]);
                S_re[(size_t)i * (size_t)ns + (size_t)j] = sr;
                S_re[(size_t)j * (size_t)ns + (size_t)i] = sr;
                S_im[(size_t)i * (size_t)ns + (size_t)j] = si;
                S_im[(size_t)j * (size_t)ns + (size_t)i] = -si;
            }
        }

        /* Transform H_orth = X^H * S * X via aim_dgemm */
        rc = aim_dgemm(0, 0, ns, nk, ns, 1.0, S_re, X_re, 0.0, T_re);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, ns, nk, ns, -1.0, S_im, X_im, 1.0, T_re);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, ns, nk, ns, 1.0, S_re, X_im, 0.0, T_im);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, ns, nk, ns, 1.0, S_im, X_re, 1.0, T_im);

        if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, nk, ns, 1.0, X_re, T_re, 0.0, H_re);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, nk, ns, 1.0, X_im, T_im, 1.0, H_re);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, nk, ns, 1.0, X_re, T_im, 0.0, H_im);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, nk, ns, -1.0, X_im, T_re, 1.0, H_im);
        if (rc != AIM_OK) break;

        rc = scalar ? aim_dsyev(nk, H_re, ev_h, C_re)
                    : aim_hermitian_eig(nk, H_re, H_im, ev_h, C_re, C_im);
        if (rc != AIM_OK) break;

        if (Kramers_which == 2) {
            /* Select lowest odd-parity (sigma_u) even-spin state cleanly across all R */
            int32_t best_u = -1;
            for (int32_t cand = 0; cand < nk; cand += spin_count) {
                double odd_w = 0.0, tot_w = 0.0;
                for (int32_t i = 0; i < sc->nb_spatial; ++i) {
                    int32_t q = i % sc->n_eta;
                    double xr_sum = 0.0, xi_sum = 0.0;
                    for (int32_t a = 0; a < nk; ++a) {
                        double xr = X_re[(size_t)(spin_count * i) * (size_t)nk + (size_t)a];
                        double xi = X_im[(size_t)(spin_count * i) * (size_t)nk + (size_t)a];
                        double cr = C_re[(size_t)a * (size_t)nk + (size_t)cand];
                        double ci = C_im[(size_t)a * (size_t)nk + (size_t)cand];
                        xr_sum += xr * cr - xi * ci;
                        xi_sum += xr * ci + xi * cr;
                    }
                    double w2 = xr_sum * xr_sum + xi_sum * xi_sum;
                    tot_w += w2;
                    if (q & 1) odd_w += w2;
                }
                if (tot_w > 1e-18 && odd_w > 0.6 * tot_w) {
                    best_u = cand;
                    break;
                }
            }
            if (best_u < 0) { rc = AIM_ERR_CONVERGE; break; }
            sel_idx = best_u;
        }

        if (sc->is_nr) {
            E_cur = ev_h[sel_idx];
            break;
        }
        /* Fixed-point iteration on H_eff(E_cur) phi = E_next B phi */
        double E_next = ev_h[sel_idx];
        double dE = fabs(E_next - E_cur);
        E_cur = E_next;
        if (dE < 1e-12 * (1.0 + fabs(E_cur))) break;
        if (it == max_it - 1) rc = AIM_ERR_CONVERGE;
    }

    if (rc == AIM_OK) {
        sc->E_elec = E_cur;
        memset(sc->c_re, 0, (size_t)sc->n_spinor * sizeof(double));
        memset(sc->c_im, 0, (size_t)sc->n_spinor * sizeof(double));
        for (int32_t i = 0; i < ns; ++i) {
            double zr = 0.0, zi = 0.0;
            for (int32_t a = 0; a < nk; ++a) {
                double xr = X_re[(size_t)i * (size_t)nk + (size_t)a];
                double xi = X_im[(size_t)i * (size_t)nk + (size_t)a];
                double cr = C_re[(size_t)a * (size_t)nk + (size_t)sel_idx];
                double ci = C_im[(size_t)a * (size_t)nk + (size_t)sel_idx];
                zr += xr * cr - xi * ci;
                zi += xr * ci + xi * cr;
            }
            int idx = scalar ? 2*i : i;
            sc->c_re[idx] = zr;
            sc->c_im[idx] = zi;
        }
        double small_norm = 0.0;
        if (!sc->is_nr || eig_out) {
            for (int32_t iu0 = 0; iu0 < sc->nu_q; iu0 += tile_u) {
                int32_t iu1 = (iu0 + tile_u < sc->nu_q) ? (iu0 + tile_u) : sc->nu_q;
                size_t pt_off = cache_spinor ? ((size_t)iu0 * pts_per_u) : 0u;
                size_t npt_t = (size_t)(iu1 - iu0) * pts_per_u;
                if (!cache_spinor) {
                    aim_eto_eval_u_tile(
                        sc, scalar, spin_count, nphi, Bx, By, Bz, rt_kin, iu0, iu1,
                        g_buf, gu_buf, gth_buf,
                        w_pt, V_pt, NULL, NULL,
                        sp0_re, sp0_im, sp1_re, sp1_im, &npt_t);
                }
                const double *wt = w_pt + pt_off;
                const double *Vt = V_pt + pt_off;
                const double *s0r = sp0_re + pt_off * ns_size;
                const double *s0i = sp0_im + pt_off * ns_size;
                const double *s1r = sp1_re + pt_off * ns_size;
                const double *s1i = sp1_im + pt_off * ns_size;
                for (size_t p = 0; p < npt_t; ++p) {
                    double a0 = 0.0, b0 = 0.0, a1 = 0.0, b1 = 0.0;
                    for (int i = 0; i < ns; ++i) {
                        size_t j = p * ns_size + (size_t)i;
                        int idx = scalar ? 2 * i : i;
                        double ar = sc->c_re[idx], ai = sc->c_im[idx];
                        a0 += ar * s0r[j] - ai * s0i[j];
                        b0 += ar * s0i[j] + ai * s0r[j];
                        a1 += ar * s1r[j] - ai * s1i[j];
                        b1 += ar * s1i[j] + ai * s1r[j];
                    }
                    double factor = sc->is_nr ? 0.0 : sc->c_eff / (E_cur + 2.0 * sc->c_eff * sc->c_eff - Vt[p]);
                    small_norm += wt[p] * factor * factor * (a0 * a0 + b0 * b0 + a1 * a1 + b1 * b1);
                }
            }
            if (!sc->is_nr) {
                double scale = 1.0 / sqrt(1.0 + small_norm);
                for (int i = 0; i < sc->n_spinor; ++i) {
                    sc->c_re[i] *= scale;
                    sc->c_im[i] *= scale;
                }
            }
        }
        if (eig_out) {
            memset(eig_out, 0, sizeof(*eig_out));
            eig_out->scalar = scalar;
            eig_out->spin_count = spin_count;
            eig_out->nphi = nphi;
            eig_out->ns = ns;
            eig_out->nk = nk;
            eig_out->sel_idx = sel_idx;
            eig_out->E0 = E_cur;
            eig_out->small_norm = small_norm;
            eig_out->evals = (double *)malloc((size_t)nk * sizeof(double));
            eig_out->vec_re = (double *)calloc((size_t)ns * (size_t)nk, sizeof(double));
            eig_out->vec_im = (double *)calloc((size_t)ns * (size_t)nk, sizeof(double));
            if (!eig_out->evals || !eig_out->vec_re || !eig_out->vec_im) {
                aim_eto_eigenspace_free(eig_out);
                rc = AIM_ERR_NOMEM;
            } else {
                memcpy(eig_out->evals, ev_h, (size_t)nk * sizeof(double));
                rc = aim_dgemm(0, 0, ns, nk, nk, 1.0, X_re, C_re, 0.0, eig_out->vec_re);
                if (rc == AIM_OK && !scalar) {
                    rc = aim_dgemm(0, 0, ns, nk, nk, -1.0, X_im, C_im, 1.0, eig_out->vec_re);
                    if (rc == AIM_OK) rc = aim_dgemm(0, 0, ns, nk, nk, 1.0, X_re, C_im, 0.0, eig_out->vec_im);
                    if (rc == AIM_OK) rc = aim_dgemm(0, 0, ns, nk, nk, 1.0, X_im, C_re, 1.0, eig_out->vec_im);
                }
                if (rc != AIM_OK) aim_eto_eigenspace_free(eig_out);
            }
        }
    }

    free(g_buf); free(gu_buf); free(gth_buf);
    free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
    free(w_pt); free(V_pt);
    free(Vsp_re); free(Vsp_im);
    free(W_re); free(W_im); free(S_re); free(S_im);
    free(Bsp_re); free(Bsp_im); free(ev_b); free(U_re); free(U_im);
    free(X_re); free(X_im); free(H_re); free(H_im); free(T_re); free(T_im); free(C_re); free(C_im); free(ev_h);
    return rc;
}

static int32_t aim_eto_solve_system(aim_eto_state_ctx *sc, int32_t Kramers_which)
{
    return aim_eto_solve_system_eig(sc, Kramers_which, NULL);
}

void aim_eto_dm_config_default(aim_eto_dm_config *cfg)
{
    if (!cfg) return;
    memset(cfg, 0, sizeof(*cfg));
    cfg->R_bohr = 2.0;
    cfg->Z_A = 1.0;
    cfg->Z_B = 1.0;
    cfg->mass_A_me = AIM_M_PROTON_AU;
    cfg->mass_B_me = AIM_M_PROTON_AU;
    cfg->c_au = AIM_C_AU;
    cfg->finite_nucleus = 1;
    cfg->clamped_bo = 1;
    cfg->m_max = -1;
    cfg->n_xi = 8;
    cfg->n_eta = 5;
    cfg->zeta_scale = 0.0;
}

static double aim_eto_nuclear_radius(double charge, double mass)
{
    if (charge == 0.0) return 0.0;
    double mass_number = round(mass / AIM_AMU_AU);
    if (charge == 1.0 && mass_number == 1.0) return AIM_R_PROTON_BOHR;
    if (charge == 1.0 && mass_number == 2.0) return AIM_R_DEUTERON_BOHR;
    if (mass_number < charge || mass_number < 1.0) return NAN;
    /* Visscher & Dyall, At. Data Nucl. Data Tables 67 (1997) 207. */
    return (0.836 * cbrt(mass_number) + 0.570) * AIM_FM_TO_BOHR;
}

static int32_t aim_eto_ctx_i32(const aim_ctx *ctx, const char *key, int32_t *out)
{
    int32_t idx = ctx ? aim_param_find(key) : -1;
    if (idx < 0 || !aim_ctx_param_is_set(ctx, idx)) return AIM_OK;
    int64_t v = 0;
    int32_t rc = aim_ctx_get_param_i64(ctx, key, &v);
    if (rc != AIM_OK) return rc;
    if (v < INT32_MIN || v > INT32_MAX) return AIM_ERR_RANGE;
    *out = (int32_t)v;
    return AIM_OK;
}

static int32_t aim_eto_setup_ctx(const aim_ctx *ctx, const aim_eto_dm_config *cfg, aim_eto_state_ctx *sc)
{
    if (!cfg || !sc) return AIM_ERR_ARG;
    memset(sc, 0, sizeof(*sc));
    if (!isfinite(cfg->R_bohr) || cfg->R_bohr < 0.0 ||
        !isfinite(cfg->Z_A) || cfg->Z_A <= 0.0 || !isfinite(cfg->Z_B) || cfg->Z_B < 0.0 ||
        !isfinite(cfg->mass_A_me) || !isfinite(cfg->mass_B_me) ||
        isnan(cfg->c_au) || cfg->c_au == -INFINITY || !isfinite(cfg->zeta_scale)) return AIM_ERR_ARG;
    int32_t cfg_n_xi = cfg->n_xi;
    int32_t cfg_n_eta = cfg->n_eta;
    double cfg_zeta = cfg->zeta_scale;
    if (aim_eto_ctx_i32(ctx, "eto.n_xi", &cfg_n_xi) != AIM_OK) return AIM_ERR_RANGE;
    if (aim_eto_ctx_i32(ctx, "eto.n_eta", &cfg_n_eta) != AIM_OK) return AIM_ERR_RANGE;
    if (ctx && aim_ctx_param_is_set(ctx, aim_param_find("eto.zeta_scale"))) {
        double zv = 0.0;
        if (aim_ctx_get_param_f64(ctx, "eto.zeta_scale", &zv) != AIM_OK) return AIM_ERR_RANGE;
        cfg_zeta = zv;
    }
    if (cfg->m_max < 0 || cfg->m_max > AIM_ETO_MAX_M ||
        cfg_n_xi < 0 || cfg_n_xi > AIM_ETO_MAX_XI ||
        cfg_n_eta < 0 || cfg_n_eta > AIM_ETO_MAX_ETA)
        return AIM_ERR_RANGE;
    for (int k = 0; k < 3; ++k) {
        if (!isfinite(cfg->e_field_au[k]) || !isfinite(cfg->b_field_au[k]) ||
            !isfinite(cfg->gauge_origin_bohr[k])) return AIM_ERR_ARG;
    }
    sc->cfg = *cfg;
    sc->cfg.n_xi = cfg_n_xi;
    sc->cfg.n_eta = cfg_n_eta;
    sc->cfg.zeta_scale = cfg_zeta;
    sc->R = (cfg->R_bohr > 0.0) ? cfg->R_bohr : 2.0;
    sc->a = 0.5 * sc->R;
    sc->is_nr = (isinf(cfg->c_au) || cfg->c_au >= 1e7) ? 1 : 0;
    sc->c_eff = sc->is_nr ? 1e9 : ((cfg->c_au > 0.0) ? cfg->c_au : AIM_C_AU);
    int has_trans = (fabs(cfg->e_field_au[0]) > 1e-14 || fabs(cfg->e_field_au[1]) > 1e-14 ||
                     fabs(cfg->b_field_au[0]) > 1e-14 || fabs(cfg->b_field_au[1]) > 1e-14);
    sc->m_max = (cfg->m_max > 0) ? cfg->m_max : (has_trans ? 1 : 0);
    sc->n_xi = (cfg_n_xi > 0) ? cfg_n_xi : 8;
    sc->n_eta = (cfg_n_eta > 0) ? cfg_n_eta : 5;
    if (cfg_zeta > 0.0) {
        sc->zeta = cfg_zeta;
    } else if (cfg->Z_B <= 0.0) {
        sc->zeta = cfg->Z_A * sc->a;
    } else {
        /* Scale the radial decay length continuously between the united
         * atom and the more strongly bound separated centre. */
        double za = fmax(cfg->Z_A, cfg->Z_B), zb = fmin(cfg->Z_A, cfg->Z_B);
        sc->zeta = sc->a * (za + zb * exp(-0.5 * (za + zb) * sc->a));

    }

    if (!(sc->zeta > 0.0) || !isfinite(sc->zeta) || !isfinite(1.0 / sc->zeta) ||
        !isfinite(sc->a * sc->a * sc->a) || sc->a * sc->a * sc->a == 0.0)
        return AIM_ERR_RANGE;
    sc->mA = (cfg->mass_A_me > 0.0) ? cfg->mass_A_me : AIM_M_PROTON_AU;
    sc->mB = cfg->Z_B == 0.0 ? 0.0 : (cfg->mass_B_me > 0.0 ? cfg->mass_B_me : AIM_M_PROTON_AU);
    sc->r_rms_A = aim_eto_nuclear_radius(cfg->Z_A, sc->mA);
    sc->r_rms_B = aim_eto_nuclear_radius(cfg->Z_B, sc->mB);
    if (cfg->finite_nucleus && (!isfinite(sc->r_rms_A) || !isfinite(sc->r_rms_B)))
        return AIM_ERR_ARG;
    if (!cfg->finite_nucleus && !sc->is_nr && fmax(cfg->Z_A, cfg->Z_B) >= sc->c_eff)
        return AIM_ERR_RANGE;

    double Q_tot = cfg->Z_A + cfg->Z_B - 1.0;
    double M_nuc = sc->mA + sc->mB;
    sc->M_tot = M_nuc + 1.0;
    if (!isfinite(sc->M_tot)) return AIM_ERR_RANGE;
    if (cfg->clamped_bo || M_nuc <= 0.0) {
        sc->kin_scale = 1.0;
        sc->qe_eff = -1.0;
        sc->qA_eff = cfg->Z_A;
        sc->qB_eff = cfg->Z_B;
    } else {
        sc->kin_scale = 1.0 + 1.0 / M_nuc;
        sc->qe_eff = -1.0 - Q_tot / sc->M_tot;
        sc->qA_eff = cfg->Z_A - (sc->mA / sc->M_tot) * Q_tot;
        sc->qB_eff = cfg->Z_B - (sc->mB / sc->M_tot) * Q_tot;
    }

    sc->nb_spatial = (2 * sc->m_max + 1) * sc->n_xi * sc->n_eta;
    sc->n_spinor = 2 * sc->nb_spatial;

    /* With |m| <= m_max, sigma.pi has Fourier orders +-(m_max + 1), so products
     * require >= 4*m_max + 1 azimuths (8*m_max + 4 when transverse E enters Dirac). */
    int transverse_scalar = cfg->e_field_au[0] != 0.0 || cfg->e_field_au[1] != 0.0;
    sc->nphi_q = sc->m_max == 0 ? 2 : (!sc->is_nr && transverse_scalar ? (8 * sc->m_max + 4) : (4 * sc->m_max + 1));
    sc->c_re = (double *)calloc((size_t)sc->n_spinor, sizeof(double));
    sc->c_im = (double *)calloc((size_t)sc->n_spinor, sizeof(double));
    sc->phi_q = (double *)calloc((size_t)sc->nphi_q, sizeof(double));
    sc->w_phi = (double *)calloc((size_t)sc->nphi_q, sizeof(double));
    if (!sc->c_re || !sc->c_im || !sc->phi_q || !sc->w_phi) {
        free(sc->c_re); free(sc->c_im); free(sc->phi_q); free(sc->w_phi);
        memset(sc, 0, sizeof(*sc));
        return AIM_ERR_NOMEM;
    }

    /* In t=zeta*(xi-1) the radial functions are exp(-t) times
     * polynomials up to degree n_xi-1. Panels near zero resolve the foci
     * and t=70 includes the outer lobes of the highest supported Laguerres. */
    const double qtol = (ctx && aim_ctx_param_is_set(ctx, aim_param_find("quad.tol"))) ? 0.0 : 1e-7;
    static const double t_edge[6] = {0.0, 0.01, 0.3, 3.0, 15.0, 70.0};
    double u_splits[4];
    for (int s = 0; s < 4; ++s) {
        u_splits[s] = 2.0 * asinh(sqrt(0.5 * t_edge[s + 1] / sc->zeta));
    }
    const double u_max = 2.0 * asinh(sqrt(0.5 * t_edge[5] / sc->zeta));
    aim_eto_u_probe_ctx u_pc = {sc->zeta, sc->n_xi};
    const aim_quad_1d_opts u_opts = {qtol, qtol, 7, 4, 0, 4, u_splits};
    int32_t qrc = aim_quad_build_rule_1d(
        ctx, 0.0, u_max, 1, aim_eto_u_probe, &u_pc, &u_opts,
        &sc->nu_q, &sc->u_q, &sc->w_u, NULL);
    if (qrc != AIM_OK || sc->nu_q <= 0) {
        free(sc->c_re); free(sc->c_im); free(sc->u_q); free(sc->w_u);
        free(sc->phi_q); free(sc->w_phi);
        memset(sc, 0, sizeof(*sc));
        return (qrc == AIM_OK) ? AIM_ERR_CONVERGE : qrc;
    }

    /* Adaptive quadrature in theta in [0, pi] resolving polar focus cones */
    const double th_splits[3] = {0.25, 0.5 * AIM_ETO_PI, AIM_ETO_PI - 0.25};
    const aim_quad_1d_opts th_opts = {qtol, qtol, 6, 4, 0, 3, th_splits};
    qrc = aim_quad_build_rule_1d(
        ctx, 0.0, AIM_ETO_PI, 1, aim_eto_th_probe, &sc->n_eta, &th_opts,
        &sc->nt_q, &sc->th_q, &sc->w_th, NULL);
    if (qrc != AIM_OK || sc->nt_q <= 0) {
        free(sc->c_re); free(sc->c_im); free(sc->u_q); free(sc->w_u);
        free(sc->th_q); free(sc->w_th); free(sc->phi_q); free(sc->w_phi);
        memset(sc, 0, sizeof(*sc));
        return (qrc == AIM_OK) ? AIM_ERR_CONVERGE : qrc;
    }

    for (int32_t ip = 0; ip < sc->nphi_q; ++ip) {
        sc->phi_q[ip] = (2.0 * AIM_ETO_PI * (double)ip) / (double)sc->nphi_q;
        sc->w_phi[ip] = (2.0 * AIM_ETO_PI) / (double)sc->nphi_q;
    }
    return AIM_OK;
}

static void aim_eto_free_ctx(aim_eto_state_ctx *sc)
{
    free(sc->c_re); free(sc->c_im);
    free(sc->u_q); free(sc->w_u);
    free(sc->th_q); free(sc->w_th);
    free(sc->phi_q); free(sc->w_phi);
    memset(sc, 0, sizeof(*sc));
}

static void aim_eto_free_ctx_array(aim_eto_state_ctx *states, size_t n)
{
    if (!states) return;
    for (size_t i = 0; i < n; ++i) aim_eto_free_ctx(&states[i]);
}

/* Convert Cartesian r=(x,y,z) relative to focus midpoint into prolate spheroidal (u, th, phi) */
static void aim_eto_xyz_to_uthphi(double a, double x, double y, double z, double *u_out, double *th_out, double *phi_out)
{
    double rA = sqrt(x * x + y * y + (z + a) * (z + a));
    double rB = sqrt(x * x + y * y + (z - a) * (z - a));
    double xi = 0.5 * (rA + rB) / a;
    if (xi < 1.0) xi = 1.0;
    double eta = 0.5 * (rA - rB) / a;
    if (eta > 1.0) eta = 1.0;
    if (eta < -1.0) eta = -1.0;
    *u_out = acosh(xi);
    *th_out = acos(eta);
    *phi_out = atan2(y, x);
}

static double aim_eto_density_at(const aim_eto_state_ctx *sc, const double *c_re,
    const double *c_im, double x, double y, double z)
{
    double u, th, phi;
    aim_eto_xyz_to_uthphi(sc->a, x, y, z, &u, &th, &phi);
    double rA = hypot(hypot(x, y), z + sc->a), rB = hypot(hypot(x, y), z - sc->a);
    double V = aim_eto_eval_nuc_pot(sc, x, y, z, rA, rB);
    double pr[2], pi[2], cr[2], ci[2];
    aim_eto_eval_spinor_pt(sc, x, y, z, u, th, phi, c_re, c_im, V, pr, pi, cr, ci);
    double j0 = 0.0;
    for (int k = 0; k < 2; ++k) {
        j0 += pr[k]*pr[k] + pi[k]*pi[k];
        if (!sc->is_nr) j0 += cr[k]*cr[k] + ci[k]*ci[k];
    }
    return j0;
}

typedef struct aim_eto_j2 {
    double v[6]; /* f, f_u, f_th, f_uu, f_uth, f_thth */
} aim_eto_j2;

/* Bivariate Taylor coefficients through total degree three, in (R, E).
 * c[i][j] is the coefficient of dR^i dE^j (derivative divided by i! j!). */
typedef struct aim_eto_bijet3 {
    double c[4][4];
} aim_eto_bijet3;

static aim_eto_bijet3 aim_eto_bijet3_const(double value)
{
    aim_eto_bijet3 r = {0};
    r.c[0][0] = value;
    return r;
}

static aim_eto_bijet3 aim_eto_bijet3_R(double value)
{
    aim_eto_bijet3 r = aim_eto_bijet3_const(value);
    r.c[1][0] = 1.0;
    return r;
}

static aim_eto_bijet3 aim_eto_bijet3_E(double value)
{
    aim_eto_bijet3 r = aim_eto_bijet3_const(value);
    r.c[0][1] = 1.0;
    return r;
}

static aim_eto_bijet3 aim_eto_bijet3_add(aim_eto_bijet3 a, aim_eto_bijet3 b)
{
    aim_eto_bijet3 r = {0};
    for (int i = 0; i <= 3; ++i)
        for (int j = 0; i + j <= 3; ++j)
            r.c[i][j] = a.c[i][j] + b.c[i][j];
    return r;
}

static aim_eto_bijet3 aim_eto_bijet3_scale(double scale, aim_eto_bijet3 a)
{
    aim_eto_bijet3 r = {0};
    for (int i = 0; i <= 3; ++i)
        for (int j = 0; i + j <= 3; ++j)
            r.c[i][j] = scale * a.c[i][j];
    return r;
}

static aim_eto_bijet3 aim_eto_bijet3_mul(aim_eto_bijet3 a, aim_eto_bijet3 b)
{
    aim_eto_bijet3 r = {0};
    for (int i = 0; i <= 3; ++i) {
        for (int j = 0; i + j <= 3; ++j) {
            double sum = 0.0;
            for (int p = 0; p <= i; ++p) {
                for (int q = 0; q <= j && p + q <= 3; ++q)
                    sum += a.c[p][q] * b.c[i - p][j - q];
            }
            r.c[i][j] = sum;
        }
    }
    return r;
}

static aim_eto_bijet3 aim_eto_bijet3_inv(aim_eto_bijet3 a)
{
    aim_eto_bijet3 r = {0};
    if (a.c[0][0] == 0.0 || !isfinite(a.c[0][0])) return r;
    r.c[0][0] = 1.0 / a.c[0][0];
    for (int degree = 1; degree <= 3; ++degree) {
        for (int i = 0; i <= degree; ++i) {
            const int j = degree - i;
            double sum = 0.0;
            for (int p = 0; p <= i; ++p) {
                for (int q = 0; q <= j && p + q <= 3; ++q) {
                    if (p == 0 && q == 0) continue;
                    sum += a.c[p][q] * r.c[i - p][j - q];
                }
            }
            r.c[i][j] = -sum / a.c[0][0];
        }
    }
    return r;
}

static aim_eto_bijet3 aim_eto_bijet3_exp(aim_eto_bijet3 a)
{
    const double base = a.c[0][0];
    aim_eto_bijet3 delta = a;
    delta.c[0][0] = 0.0;
    const aim_eto_bijet3 d2 = aim_eto_bijet3_mul(delta, delta);
    const aim_eto_bijet3 d3 = aim_eto_bijet3_mul(d2, delta);
    aim_eto_bijet3 r = aim_eto_bijet3_const(1.0);
    r = aim_eto_bijet3_add(r, delta);
    r = aim_eto_bijet3_add(r, aim_eto_bijet3_scale(0.5, d2));
    r = aim_eto_bijet3_add(r, aim_eto_bijet3_scale(1.0 / 6.0, d3));
    return aim_eto_bijet3_scale(exp(base), r);
}

static aim_eto_bijet3 aim_eto_bijet3_erf(aim_eto_bijet3 a)
{
    const double x = a.c[0][0];
    const double ex = exp(-x * x);
    const double f1 = 2.0 / sqrt(AIM_ETO_PI) * ex;
    const double f2 = -2.0 * x * f1;
    const double f3 = (4.0 * x * x - 2.0) * f1;
    aim_eto_bijet3 delta = a;
    delta.c[0][0] = 0.0;
    const aim_eto_bijet3 d2 = aim_eto_bijet3_mul(delta, delta);
    const aim_eto_bijet3 d3 = aim_eto_bijet3_mul(d2, delta);
    aim_eto_bijet3 r = aim_eto_bijet3_const(erf(x));
    r = aim_eto_bijet3_add(r, aim_eto_bijet3_scale(f1, delta));
    r = aim_eto_bijet3_add(r, aim_eto_bijet3_scale(0.5 * f2, d2));
    r = aim_eto_bijet3_add(r, aim_eto_bijet3_scale((1.0 / 6.0) * f3, d3));
    return r;
}

static aim_eto_bijet3 aim_eto_bijet3_laguerre(int n, double alpha, aim_eto_bijet3 x)
{
    if (n <= 0) return aim_eto_bijet3_const(1.0);
    aim_eto_bijet3 l0 = aim_eto_bijet3_const(1.0);
    aim_eto_bijet3 l1 = aim_eto_bijet3_add(aim_eto_bijet3_const(1.0 + alpha),
                                           aim_eto_bijet3_scale(-1.0, x));
    if (n == 1) return l1;
    for (int k = 2; k <= n; ++k) {
        aim_eto_bijet3 factor = aim_eto_bijet3_add(
            aim_eto_bijet3_const(2.0 * (double)k - 1.0 + alpha),
            aim_eto_bijet3_scale(-1.0, x));
        aim_eto_bijet3 lk = aim_eto_bijet3_scale(1.0 / (double)k,
            aim_eto_bijet3_add(aim_eto_bijet3_mul(factor, l1),
                aim_eto_bijet3_scale(-((double)k - 1.0 + alpha), l0)));
        l0 = l1;
        l1 = lk;
    }
    return l1;
}

static double aim_eto_bijet3_derivative(aim_eto_bijet3 a, int r_order, int e_order)
{
    static const double factorial[4] = {1.0, 1.0, 2.0, 6.0};
    return a.c[r_order][e_order] * factorial[r_order] * factorial[e_order];
}

static aim_eto_j2 aim_eto_j2_const(double c)
{
    aim_eto_j2 r = {{c, 0.0, 0.0, 0.0, 0.0, 0.0}};
    return r;
}

static aim_eto_j2 aim_eto_j2_add(aim_eto_j2 a, aim_eto_j2 b)
{
    aim_eto_j2 r;
    for (int i = 0; i < 6; ++i) r.v[i] = a.v[i] + b.v[i];
    return r;
}

static aim_eto_j2 aim_eto_j2_sub(aim_eto_j2 a, aim_eto_j2 b)
{
    aim_eto_j2 r;
    for (int i = 0; i < 6; ++i) r.v[i] = a.v[i] - b.v[i];
    return r;
}

static aim_eto_j2 aim_eto_j2_scale(double s, aim_eto_j2 a)
{
    aim_eto_j2 r;
    for (int i = 0; i < 6; ++i) r.v[i] = s * a.v[i];
    return r;
}

static aim_eto_j2 aim_eto_j2_mul(aim_eto_j2 a, aim_eto_j2 b)
{
    aim_eto_j2 r;
    r.v[0] = a.v[0] * b.v[0];
    r.v[1] = a.v[1] * b.v[0] + a.v[0] * b.v[1];
    r.v[2] = a.v[2] * b.v[0] + a.v[0] * b.v[2];
    r.v[3] = a.v[3] * b.v[0] + 2.0 * a.v[1] * b.v[1] + a.v[0] * b.v[3];
    r.v[4] = a.v[4] * b.v[0] + a.v[1] * b.v[2] + a.v[2] * b.v[1] + a.v[0] * b.v[4];
    r.v[5] = a.v[5] * b.v[0] + 2.0 * a.v[2] * b.v[2] + a.v[0] * b.v[5];
    return r;
}

static aim_eto_j2 aim_eto_j2_compose1(double F0, double F1, double F2, aim_eto_j2 a)
{
    aim_eto_j2 r;
    r.v[0] = F0;
    r.v[1] = F1 * a.v[1];
    r.v[2] = F1 * a.v[2];
    r.v[3] = F2 * a.v[1] * a.v[1] + F1 * a.v[3];
    r.v[4] = F2 * a.v[1] * a.v[2] + F1 * a.v[4];
    r.v[5] = F2 * a.v[2] * a.v[2] + F1 * a.v[5];
    return r;
}

static aim_eto_j2 aim_eto_j2_inv(aim_eto_j2 a)
{
    const double inv = 1.0 / a.v[0];
    const double inv2 = inv * inv;
    return aim_eto_j2_compose1(inv, -inv2, 2.0 * inv * inv2, a);
}

static aim_eto_j2 aim_eto_j2_pow_int(aim_eto_j2 a, int p)
{
    aim_eto_j2 r = aim_eto_j2_const(1.0);
    for (int i = 0; i < p; ++i) r = aim_eto_j2_mul(r, a);
    return r;
}

static void aim_eto_jet1d_compose(
    const double F[4], const double y[4], double out[4])
{
    out[0] = F[0];
    out[1] = F[1] * y[1];
    out[2] = F[2] * y[1] * y[1] + F[1] * y[2];
    out[3] = F[3] * y[1] * y[1] * y[1] + 3.0 * F[2] * y[1] * y[2] + F[1] * y[3];
}

static void aim_eto_assoc_poly_jet3(int ell, int m_abs, double eta, double out[4])
{
    out[0] = out[1] = out[2] = out[3] = 0.0;
    if (m_abs < 0) m_abs = -m_abs;
    if (ell < m_abs) return;
    double a0[4] = {1.0, 0.0, 0.0, 0.0};
    for (int j = 1; j <= m_abs; ++j) a0[0] *= (double)(2 * j - 1);
    if (ell == m_abs) {
        memcpy(out, a0, 4u * sizeof(double));
        return;
    }
    double a1[4] = {
        (double)(2 * m_abs + 1) * a0[0] * eta,
        (double)(2 * m_abs + 1) * a0[0],
        0.0,
        0.0
    };
    if (ell == m_abs + 1) {
        memcpy(out, a1, 4u * sizeof(double));
        return;
    }
    for (int k = m_abs + 2; k <= ell; ++k) {
        double ak[4];
        const double inv = 1.0 / (double)(k - m_abs);
        const double c1 = (double)(2 * k - 1);
        const double c2 = (double)(k + m_abs - 1);
        for (int r = 0; r <= 3; ++r) {
            const double prod = eta * a1[r] + (r > 0 ? (double)r * a1[r - 1] : 0.0);
            ak[r] = (c1 * prod - c2 * a0[r]) * inv;
        }
        memcpy(a0, a1, 4u * sizeof(double));
        memcpy(a1, ak, 4u * sizeof(double));
    }
    memcpy(out, a1, 4u * sizeof(double));
}

static void aim_eto_prolate_radial_jet3(
    int n, int m, double zeta, double u, double (*out)[4])
{
    const double cu = cosh(u), su = sinh(u);
    const double y = 2.0 * zeta * (cu - 1.0);
    const double y_jet[4] = {y, 2.0 * zeta * su, 2.0 * zeta * cu, 2.0 * zeta * su};
    const double ex = exp(-0.5 * y);
    for (int p = 0; p < n; ++p) {
        const double l0 = aim_eto_laguerre(p, (double)m, y);
        const double l1 = (p >= 1) ? -aim_eto_laguerre(p - 1, (double)(m + 1), y) : 0.0;
        const double l2 = (p >= 2) ?  aim_eto_laguerre(p - 2, (double)(m + 2), y) : 0.0;
        const double l3 = (p >= 3) ? -aim_eto_laguerre(p - 3, (double)(m + 3), y) : 0.0;
        const double Fy[4] = {
            ex * l0,
            ex * (-0.5 * l0 + l1),
            ex * (0.25 * l0 - l1 + l2),
            ex * (-0.125 * l0 + 0.75 * l1 - 1.5 * l2 + l3)
        };
        aim_eto_jet1d_compose(Fy, y_jet, out[p]);
    }
}

static void aim_eto_prolate_angular_jet3(
    int n, int m, double th, double (*out)[4])
{
    const double ct = cos(th), st = sin(th);
    const double eta_jet[4] = {ct, -st, -ct, st};
    for (int q = 0; q < n; ++q) {
        double fp[4];
        aim_eto_assoc_poly_jet3(m + q, m, ct, fp);
        const double norm = aim_eto_norm_plm(m + q, m);
        for (int r = 0; r < 4; ++r) fp[r] *= norm;
        aim_eto_jet1d_compose(fp, eta_jet, out[q]);
    }
}

static aim_eto_j2 aim_eto_j2_nuc_term(double Z, int finite_nuc, double r_rms, aim_eto_j2 rj)
{
    if (!(Z > 0.0)) return aim_eto_j2_const(0.0);
    if (finite_nuc && r_rms > 0.0) {
        const double s = sqrt(1.5) / r_rms;
        const aim_eto_j2 xj = aim_eto_j2_scale(s, rj);
        const double x = xj.v[0];
        const double c0 = 2.0 / sqrt(AIM_ETO_PI);
        double f0, f1, f2;
        if (fabs(x) < 1e-3) {
            const double x2 = x * x;
            f0 = c0 * (1.0 - x2 / 3.0 + x2 * x2 / 10.0 - x2 * x2 * x2 / 42.0);
            f1 = c0 * x * (-2.0 / 3.0 + 4.0 * x2 / 10.0 - 6.0 * x2 * x2 / 42.0);
            f2 = c0 * (-2.0 / 3.0 + 12.0 * x2 / 10.0 - 30.0 * x2 * x2 / 42.0);
        } else {
            const double inv_x = 1.0 / x;
            const double ex = exp(-x * x);
            f0 = erf(x) * inv_x;
            f1 = (c0 * ex - f0) * inv_x;
            f2 = (-2.0 * c0 * x * ex - 2.0 * f1) * inv_x;
        }
        return aim_eto_j2_scale(-Z * s, aim_eto_j2_compose1(f0, f1, f2, xj));
    }
    return aim_eto_j2_scale(-Z, aim_eto_j2_inv(rj));
}

/* Analytic degree-2 (u, th) jet of the density j0 along the phi = 0 meridian. */
static int32_t aim_eto_meridian_jet2(
    const aim_eto_state_ctx *sc, const double *c_re, const double *c_im,
    double u, double th, aim_eto_j2 *j0_out)
{
    if (!isfinite(u) || !isfinite(th) || !(u >= 0.0) || !(th >= 0.0 && th <= AIM_ETO_PI)) {
        return AIM_ERR_CONVERGE;
    }
    const double cu = cosh(u), su = sinh(u), ct = cos(th), st = sin(th);
    const aim_eto_j2 cu_j = {{cu, su, 0.0, cu, 0.0, 0.0}};
    const aim_eto_j2 su_j = {{su, cu, 0.0, su, 0.0, 0.0}};
    const aim_eto_j2 ct_j = {{ct, 0.0, -st, 0.0, 0.0, -ct}};
    const aim_eto_j2 st_j = {{st, 0.0,  ct, 0.0, 0.0, -st}};

    const aim_eto_j2 cu_st_j = aim_eto_j2_mul(cu_j, st_j);
    const aim_eto_j2 su_ct_j = aim_eto_j2_mul(su_j, ct_j);
    const aim_eto_j2 rho_a_j = aim_eto_j2_mul(su_j, st_j);
    const aim_eto_j2 cu2_ct2_j = aim_eto_j2_sub(
        aim_eto_j2_mul(cu_j, cu_j), aim_eto_j2_mul(ct_j, ct_j));
    const double denom_val = sc->a * cu2_ct2_j.v[0];
    if (!(denom_val > 1e-18)) return AIM_ERR_CONVERGE;
    const aim_eto_j2 inv_denom_j = aim_eto_j2_inv(aim_eto_j2_scale(sc->a, cu2_ct2_j));

    const aim_eto_j2 x_j = aim_eto_j2_scale(sc->a, rho_a_j);
    const aim_eto_j2 z_j = aim_eto_j2_scale(sc->a, aim_eto_j2_mul(cu_j, ct_j));
    const aim_eto_j2 rA_j = aim_eto_j2_scale(sc->a, aim_eto_j2_add(cu_j, ct_j));
    const aim_eto_j2 rB_j = aim_eto_j2_scale(sc->a, aim_eto_j2_sub(cu_j, ct_j));

    aim_eto_j2 V_j = aim_eto_j2_add(
        aim_eto_j2_nuc_term(sc->cfg.Z_A, sc->cfg.finite_nucleus, sc->r_rms_A, rA_j),
        aim_eto_j2_nuc_term(sc->cfg.Z_B, sc->cfg.finite_nucleus, sc->r_rms_B, rB_j));
    V_j = aim_eto_j2_sub(V_j, aim_eto_j2_add(
        aim_eto_j2_scale(sc->qe_eff * sc->cfg.e_field_au[0], x_j),
        aim_eto_j2_scale(sc->qe_eff * sc->cfg.e_field_au[2], z_j)));

    const double rt_kin = sqrt(sc->kin_scale);
    const double Bx = sc->cfg.b_field_au[0], By = sc->cfg.b_field_au[1], Bz = sc->cfg.b_field_au[2];
    const double *origin = sc->cfg.gauge_origin_bohr;
    const double kx = 0.5 * (By * origin[2] - Bz * origin[1]);
    const double ky = 0.5 * (Bz * origin[0] - Bx * origin[2]);
    const double kz = 0.5 * (Bx * origin[1] - By * origin[0]);
    const aim_eto_j2 dx_j = aim_eto_j2_sub(x_j, aim_eto_j2_const(origin[0]));
    const aim_eto_j2 dz_j = aim_eto_j2_sub(z_j, aim_eto_j2_const(origin[2]));
    const aim_eto_j2 Ax_j = aim_eto_j2_scale(rt_kin, aim_eto_j2_add(
        aim_eto_j2_scale(0.5 * By, dz_j), aim_eto_j2_const(kx)));
    const aim_eto_j2 Ay_j = aim_eto_j2_scale(rt_kin, aim_eto_j2_add(
        aim_eto_j2_sub(aim_eto_j2_scale(0.5 * Bz, dx_j), aim_eto_j2_scale(0.5 * Bx, dz_j)),
        aim_eto_j2_const(ky)));
    const aim_eto_j2 Az_j = aim_eto_j2_scale(rt_kin, aim_eto_j2_add(
        aim_eto_j2_scale(-0.5 * By, dx_j), aim_eto_j2_const(kz)));

    aim_eto_j2 l_re[2] = {aim_eto_j2_const(0.0), aim_eto_j2_const(0.0)};
    aim_eto_j2 l_im[2] = {aim_eto_j2_const(0.0), aim_eto_j2_const(0.0)};
    aim_eto_j2 sp_re[2] = {aim_eto_j2_const(0.0), aim_eto_j2_const(0.0)};
    aim_eto_j2 sp_im[2] = {aim_eto_j2_const(0.0), aim_eto_j2_const(0.0)};

    const double inv_sqrt_2pi = 1.0 / sqrt(2.0 * AIM_ETO_PI);
    const int32_t n_sp = sc->n_xi * sc->n_eta;
    const int32_t n_m = 2 * sc->m_max + 1;
    double rad_jet[AIM_ETO_MAX_XI][4];
    double ang_jet[AIM_ETO_MAX_ETA][4];

    for (int32_t mi = 0; mi < n_m; ++mi) {
        const int32_t m = mi - sc->m_max;
        const int32_t ma = (m < 0) ? -m : m;
        aim_eto_prolate_radial_jet3(sc->n_xi, ma, sc->zeta, u, rad_jet);
        aim_eto_prolate_angular_jet3(sc->n_eta, ma, th, ang_jet);
        const aim_eto_j2 rad_m1 = (ma == 0) ? aim_eto_j2_const(0.0)
            : aim_eto_j2_scale(1.0 / sc->a, aim_eto_j2_pow_int(rho_a_j, ma - 1));
        const aim_eto_j2 rad_pow = (ma == 0) ? aim_eto_j2_const(1.0)
            : aim_eto_j2_mul(rad_m1, x_j);

        for (int32_t p = 0; p < sc->n_xi; ++p) {
            for (int32_t q = 0; q < sc->n_eta; ++q) {
                const aim_eto_j2 g_j = {{
                    rad_jet[p][0] * ang_jet[q][0],
                    rad_jet[p][1] * ang_jet[q][0],
                    rad_jet[p][0] * ang_jet[q][1],
                    rad_jet[p][2] * ang_jet[q][0],
                    rad_jet[p][1] * ang_jet[q][1],
                    rad_jet[p][0] * ang_jet[q][2]
                }};
                const aim_eto_j2 gu_j = {{
                    rad_jet[p][1] * ang_jet[q][0],
                    rad_jet[p][2] * ang_jet[q][0],
                    rad_jet[p][1] * ang_jet[q][1],
                    rad_jet[p][3] * ang_jet[q][0],
                    rad_jet[p][2] * ang_jet[q][1],
                    rad_jet[p][1] * ang_jet[q][2]
                }};
                const aim_eto_j2 gt_j = {{
                    rad_jet[p][0] * ang_jet[q][1],
                    rad_jet[p][1] * ang_jet[q][1],
                    rad_jet[p][0] * ang_jet[q][2],
                    rad_jet[p][2] * ang_jet[q][1],
                    rad_jet[p][1] * ang_jet[q][2],
                    rad_jet[p][0] * ang_jet[q][3]
                }};
                const aim_eto_j2 dg_drho = aim_eto_j2_mul(aim_eto_j2_add(
                    aim_eto_j2_mul(cu_st_j, gu_j), aim_eto_j2_mul(su_ct_j, gt_j)), inv_denom_j);
                const aim_eto_j2 dg_dz = aim_eto_j2_mul(aim_eto_j2_sub(
                    aim_eto_j2_mul(su_ct_j, gu_j), aim_eto_j2_mul(cu_st_j, gt_j)), inv_denom_j);

                const aim_eto_j2 val = aim_eto_j2_mul(rad_pow, g_j);
                const aim_eto_j2 dval_dz = aim_eto_j2_mul(rad_pow, dg_dz);
                const aim_eto_j2 rp_dgr = aim_eto_j2_mul(rad_pow, dg_drho);
                const aim_eto_j2 cent = aim_eto_j2_scale(2.0 * (double)ma, aim_eto_j2_mul(rad_m1, g_j));
                const aim_eto_j2 op_plus = (m >= 0) ? rp_dgr : aim_eto_j2_add(rp_dgr, cent);
                const aim_eto_j2 op_minus = (m <= 0) ? rp_dgr : aim_eto_j2_add(rp_dgr, cent);

                const aim_eto_j2 ph_re = aim_eto_j2_scale(inv_sqrt_2pi, val);
                const aim_eto_j2 piz_re = aim_eto_j2_mul(Az_j, ph_re);
                const aim_eto_j2 piz_im = aim_eto_j2_scale(-rt_kin * inv_sqrt_2pi, dval_dz);
                const aim_eto_j2 Ax_ph = aim_eto_j2_mul(Ax_j, ph_re);
                const aim_eto_j2 Ay_ph = aim_eto_j2_mul(Ay_j, ph_re);
                const aim_eto_j2 pip_im = aim_eto_j2_add(
                    aim_eto_j2_scale(-rt_kin * inv_sqrt_2pi, op_plus), Ay_ph);
                const aim_eto_j2 pim_im = aim_eto_j2_sub(
                    aim_eto_j2_scale(-rt_kin * inv_sqrt_2pi, op_minus), Ay_ph);

                const int32_t pq = p * sc->n_eta + q;
                const size_t j_up = (size_t)(mi * n_sp + pq) * 2u;
                const size_t j_dn = j_up + 1u;
                const double cu_r = c_re[j_up], cu_i = c_im[j_up];
                const double cd_r = c_re[j_dn], cd_i = c_im[j_dn];

                l_re[0] = aim_eto_j2_add(l_re[0], aim_eto_j2_scale(cu_r, ph_re));
                l_im[0] = aim_eto_j2_add(l_im[0], aim_eto_j2_scale(cu_i, ph_re));
                l_re[1] = aim_eto_j2_add(l_re[1], aim_eto_j2_scale(cd_r, ph_re));
                l_im[1] = aim_eto_j2_add(l_im[1], aim_eto_j2_scale(cd_i, ph_re));

                sp_re[0] = aim_eto_j2_add(sp_re[0], aim_eto_j2_add(
                    aim_eto_j2_sub(aim_eto_j2_scale(cu_r, piz_re), aim_eto_j2_scale(cu_i, piz_im)),
                    aim_eto_j2_sub(aim_eto_j2_scale(cd_r, Ax_ph), aim_eto_j2_scale(cd_i, pim_im))));
                sp_im[0] = aim_eto_j2_add(sp_im[0], aim_eto_j2_add(
                    aim_eto_j2_add(aim_eto_j2_scale(cu_r, piz_im), aim_eto_j2_scale(cu_i, piz_re)),
                    aim_eto_j2_add(aim_eto_j2_scale(cd_r, pim_im), aim_eto_j2_scale(cd_i, Ax_ph))));
                sp_re[1] = aim_eto_j2_add(sp_re[1], aim_eto_j2_sub(
                    aim_eto_j2_sub(aim_eto_j2_scale(cu_r, Ax_ph), aim_eto_j2_scale(cu_i, pip_im)),
                    aim_eto_j2_sub(aim_eto_j2_scale(cd_r, piz_re), aim_eto_j2_scale(cd_i, piz_im))));
                sp_im[1] = aim_eto_j2_add(sp_im[1], aim_eto_j2_sub(
                    aim_eto_j2_add(aim_eto_j2_scale(cu_r, pip_im), aim_eto_j2_scale(cu_i, Ax_ph)),
                    aim_eto_j2_add(aim_eto_j2_scale(cd_r, piz_im), aim_eto_j2_scale(cd_i, piz_re))));
            }
        }
    }

    aim_eto_j2 j0 = aim_eto_j2_const(0.0);
    aim_eto_j2 inv_j = aim_eto_j2_const(0.5);
    if (!sc->is_nr) {
        const aim_eto_j2 denom_d = aim_eto_j2_sub(
            aim_eto_j2_const(sc->E_elec + 2.0 * sc->c_eff * sc->c_eff), V_j);
        inv_j = aim_eto_j2_scale(sc->c_eff, aim_eto_j2_inv(denom_d));
    }
    for (int k = 0; k < 2; ++k) {
        j0 = aim_eto_j2_add(j0, aim_eto_j2_add(
            aim_eto_j2_mul(l_re[k], l_re[k]), aim_eto_j2_mul(l_im[k], l_im[k])));
        if (!sc->is_nr) {
            const aim_eto_j2 cr = aim_eto_j2_mul(inv_j, sp_re[k]);
            const aim_eto_j2 ci = aim_eto_j2_mul(inv_j, sp_im[k]);
            j0 = aim_eto_j2_add(j0, aim_eto_j2_add(aim_eto_j2_mul(cr, cr), aim_eto_j2_mul(ci, ci)));
        }
    }
    for (int i = 0; i < 6; ++i) {
        if (!isfinite(j0.v[i])) return AIM_ERR_CONVERGE;
    }
    *j0_out = j0;
    return AIM_OK;
}

static void aim_eto_axis_prolate_jet(
    const aim_eto_state_ctx *sc,
    const double *c_re,
    const double *c_im,
    double z,
    double *f0_out,
    double *fz_out,
    double *fzz_out,
    double *fxx_out)
{
    double u, th, scale, trig_ratio;
    int between = fabs(z) < sc->a;
    if (between) {
        double eta = z / sc->a;
        double st2 = 1.0 - eta * eta;
        double st = (st2 > 1e-18) ? sqrt(st2) : 1e-9;
        u = 0.0;
        th = acos(fmax(-1.0, fmin(1.0, eta)));
        scale = sc->a * st;
        trig_ratio = eta / st;
    } else {
        double xi = fabs(z) / sc->a;
        u = (xi > 1.0) ? acosh(xi) : 0.0;
        double su = sinh(u);
        th = (z >= 0.0) ? 0.0 : AIM_ETO_PI;
        scale = sc->a * ((su > 1e-9) ? su : 1e-9);
        trig_ratio = cosh(u) / ((su > 1e-9) ? su : 1e-9);
    }
    aim_eto_j2 j2;
    if (aim_eto_meridian_jet2(sc, c_re, c_im, u, th, &j2) != AIM_OK) {
        *f0_out = aim_eto_density_at(sc, c_re, c_im, 0.0, 0.0, z);
        if (fz_out) *fz_out = 0.0;
        if (fzz_out) *fzz_out = 0.0;
        if (fxx_out) *fxx_out = 0.0;
        return;
    }
    *f0_out = j2.v[0];
    if (between) {
        if (fz_out) *fz_out = -j2.v[2] / scale;
        if (fzz_out) *fzz_out = (j2.v[5] - trig_ratio * j2.v[2]) / (scale * scale);
        if (fxx_out) *fxx_out = (j2.v[3] + trig_ratio * j2.v[2]) / (scale * scale);
    } else {
        double sgn = (z >= 0.0) ? 1.0 : -1.0;
        if (fz_out) *fz_out = sgn * j2.v[1] / scale;
        if (fzz_out) *fzz_out = (j2.v[3] - trig_ratio * j2.v[1]) / (scale * scale);
        if (fxx_out) *fxx_out = (j2.v[5] + trig_ratio * j2.v[1]) / (scale * scale);
    }
}

static void aim_eto_eval_axis_j0(const aim_eto_state_ctx *sc, const double *c_re,
    const double *c_im, double z, double *j0_out, double *dj0_dz_out)
{
    aim_eto_axis_prolate_jet(sc, c_re, c_im, z, j0_out, dj0_dz_out, NULL, NULL);
}

typedef struct aim_eto_sep_ode {
    const aim_eto_state_ctx *sc;
    const double            *c_re;
    const double            *c_im;
} aim_eto_sep_ode;

static int32_t aim_eto_sep_ode_rhs(void *user, const double *y, double *dy_out, double *aux_out)
{
    (void)aux_out;
    const aim_eto_sep_ode *ctx = (const aim_eto_sep_ode *)user;
    aim_eto_j2 j0;
    const int32_t rc = aim_eto_meridian_jet2(ctx->sc, ctx->c_re, ctx->c_im, y[0], y[1], &j0);
    if (rc != AIM_OK) return rc;
    if (!(j0.v[1] < 0.0) || !isfinite(j0.v[2] / j0.v[1])) return AIM_ERR_CONVERGE;
    dy_out[0] = 1.0;
    dy_out[1] = j0.v[2] / j0.v[1];
    return AIM_OK;
}

static int32_t aim_eto_sep_ode_jac(
    void *user, const double *y, const double *dy, double *jac_rowmajor, double *norm_out)
{
    (void)dy;
    const aim_eto_sep_ode *ctx = (const aim_eto_sep_ode *)user;
    aim_eto_j2 j0;
    const int32_t rc = aim_eto_meridian_jet2(ctx->sc, ctx->c_re, ctx->c_im, y[0], y[1], &j0);
    if (rc != AIM_OK) return rc;
    const double du = j0.v[1], dt = j0.v[2];
    if (!(du < 0.0)) return AIM_ERR_CONVERGE;
    const double slope = dt / du;
    const double dsu = (j0.v[4] - slope * j0.v[3]) / du;
    const double dst = (j0.v[5] - slope * j0.v[4]) / du;
    if (!isfinite(dsu) || !isfinite(dst)) return AIM_ERR_CONVERGE;
    jac_rowmajor[0] = 0.0;
    jac_rowmajor[1] = 0.0;
    jac_rowmajor[2] = dsu;
    jac_rowmajor[3] = dst;
    if (norm_out) *norm_out = fabs(dsu) + fabs(dst);
    return AIM_OK;
}

static double aim_eto_split_theta(double th, double boundary, double *weight)
{
    double mid = 0.5 * AIM_ETO_PI;
    double scale = (th < mid) ? boundary/mid : (AIM_ETO_PI-boundary)/mid;
    *weight *= scale;
    return (th < mid) ? th * scale : boundary + (th-mid)*scale;
}

static double aim_eto_biot_savart(int dir, double x, double y, double z, const double j[3])
{
    if (dir == 0) return y*j[2] - z*j[1];
    if (dir == 1) return z*j[0] - x*j[2];
    return x*j[1] - y*j[0];
}

typedef struct aim_eto_mode_work {
    int32_t scalar;
    int32_t spin_count;
    int32_t nphi;
    int32_t ns;
    int32_t nsp;
    int32_t nk;
    int32_t tile_u;
    size_t  pts_per_u;
    size_t  max_tile_pts;
    double *U_up_re, *U_up_im;
    double *U_dn_re, *U_dn_im;
    double *w_buf, *V_buf;
    double *x_buf, *y_buf, *z_buf, *rA_buf, *rB_buf;
    double *P_re, *P_im;
    double *sp0_re, *sp0_im, *sp1_re, *sp1_im;
    double *Phi_up_re, *Phi_up_im, *Phi_dn_re, *Phi_dn_im;
    double *Sp0_re, *Sp0_im, *Sp1_re, *Sp1_im;
    double *g_buf, *gu_buf, *gth_buf;
} aim_eto_mode_work;

static void aim_eto_mode_work_free(aim_eto_mode_work *w)
{
    if (!w) return;
    free(w->U_up_re); free(w->U_up_im);
    free(w->U_dn_re); free(w->U_dn_im);
    free(w->w_buf); free(w->V_buf);
    free(w->x_buf); free(w->y_buf); free(w->z_buf); free(w->rA_buf); free(w->rB_buf);
    free(w->P_re); free(w->P_im);
    free(w->sp0_re); free(w->sp0_im); free(w->sp1_re); free(w->sp1_im);
    free(w->Phi_up_re); free(w->Phi_up_im); free(w->Phi_dn_re); free(w->Phi_dn_im);
    free(w->Sp0_re); free(w->Sp0_im); free(w->Sp1_re); free(w->Sp1_im);
    free(w->g_buf); free(w->gu_buf); free(w->gth_buf);
    memset(w, 0, sizeof(*w));
}

static int32_t aim_eto_mode_work_init(
    aim_eto_mode_work *w, const aim_eto_state_ctx *sc, const aim_eto_eigenspace *eig)
{
    memset(w, 0, sizeof(*w));
    w->scalar = eig->scalar;
    w->spin_count = eig->spin_count;
    w->nphi = eig->nphi;
    w->ns = eig->ns;
    w->nsp = sc->nb_spatial;
    w->nk = eig->nk;
    w->pts_per_u = (size_t)sc->nt_q * (size_t)w->nphi;
    w->tile_u = (w->pts_per_u > 0u && w->pts_per_u < 1024u)
        ? (int32_t)(1024u / w->pts_per_u) : 1;
    if (w->tile_u > sc->nu_q) w->tile_u = sc->nu_q;
    w->max_tile_pts = (size_t)w->tile_u * w->pts_per_u;
    size_t tp = w->max_tile_pts;
    size_t nsp_nk = (size_t)w->nsp * (size_t)w->nk;
    size_t n2d = (size_t)(sc->m_max + 1) * (size_t)(sc->n_xi * sc->n_eta);

    w->U_up_re = (double *)calloc(nsp_nk, sizeof(double));
    w->U_up_im = (double *)calloc(nsp_nk, sizeof(double));
    w->U_dn_re = (double *)calloc(nsp_nk, sizeof(double));
    w->U_dn_im = (double *)calloc(nsp_nk, sizeof(double));
    w->w_buf = (double *)calloc(tp, sizeof(double));
    w->V_buf = (double *)calloc(tp, sizeof(double));
    w->x_buf = (double *)calloc(tp, sizeof(double));
    w->y_buf = (double *)calloc(tp, sizeof(double));
    w->z_buf = (double *)calloc(tp, sizeof(double));
    w->rA_buf = (double *)calloc(tp, sizeof(double));
    w->rB_buf = (double *)calloc(tp, sizeof(double));
    w->P_re = (double *)calloc(tp * (size_t)w->nsp, sizeof(double));
    w->P_im = (double *)calloc(tp * (size_t)w->nsp, sizeof(double));
    w->sp0_re = (double *)calloc(tp * (size_t)w->ns, sizeof(double));
    w->sp0_im = (double *)calloc(tp * (size_t)w->ns, sizeof(double));
    w->sp1_re = (double *)calloc(tp * (size_t)w->ns, sizeof(double));
    w->sp1_im = (double *)calloc(tp * (size_t)w->ns, sizeof(double));
    w->Phi_up_re = (double *)calloc(tp * (size_t)w->nk, sizeof(double));
    w->Phi_up_im = (double *)calloc(tp * (size_t)w->nk, sizeof(double));
    w->Phi_dn_re = (double *)calloc(tp * (size_t)w->nk, sizeof(double));
    w->Phi_dn_im = (double *)calloc(tp * (size_t)w->nk, sizeof(double));
    w->Sp0_re = (double *)calloc(tp * (size_t)w->nk, sizeof(double));
    w->Sp0_im = (double *)calloc(tp * (size_t)w->nk, sizeof(double));
    w->Sp1_re = (double *)calloc(tp * (size_t)w->nk, sizeof(double));
    w->Sp1_im = (double *)calloc(tp * (size_t)w->nk, sizeof(double));
    w->g_buf = (double *)calloc(n2d, sizeof(double));
    w->gu_buf = (double *)calloc(n2d, sizeof(double));
    w->gth_buf = (double *)calloc(n2d, sizeof(double));
    if (!w->U_up_re || !w->U_up_im || !w->U_dn_re || !w->U_dn_im ||
        !w->w_buf || !w->V_buf || !w->x_buf || !w->y_buf || !w->z_buf || !w->rA_buf || !w->rB_buf ||
        !w->P_re || !w->P_im || !w->sp0_re || !w->sp0_im || !w->sp1_re || !w->sp1_im ||
        !w->Phi_up_re || !w->Phi_up_im || !w->Phi_dn_re || !w->Phi_dn_im ||
        !w->Sp0_re || !w->Sp0_im || !w->Sp1_re || !w->Sp1_im ||
        !w->g_buf || !w->gu_buf || !w->gth_buf) {
        aim_eto_mode_work_free(w);
        return AIM_ERR_NOMEM;
    }
    for (int32_t j = 0; j < w->nsp; ++j) {
        int32_t row_up = w->scalar ? j : (2 * j);
        for (int32_t k = 0; k < w->nk; ++k) {
            size_t dst = (size_t)j * (size_t)w->nk + (size_t)k;
            size_t src_u = (size_t)row_up * (size_t)w->nk + (size_t)k;
            w->U_up_re[dst] = eig->vec_re[src_u];
            w->U_up_im[dst] = eig->vec_im[src_u];
            if (!w->scalar) {
                size_t src_d = (size_t)(2 * j + 1) * (size_t)w->nk + (size_t)k;
                w->U_dn_re[dst] = eig->vec_re[src_d];
                w->U_dn_im[dst] = eig->vec_im[src_d];
            }
        }
    }
    return AIM_OK;
}

static int32_t aim_eto_mode_work_eval(
    aim_eto_mode_work *w,
    const aim_eto_state_ctx *sc,
    const aim_eto_eigenspace *eig,
    int32_t iu0,
    int32_t iu1,
    size_t *npt_out)
{
    double Bx = sc->cfg.b_field_au[0], By = sc->cfg.b_field_au[1], Bz = sc->cfg.b_field_au[2];
    double rt_kin = sqrt(sc->kin_scale);
    size_t npt_t = 0;
    aim_eto_eval_u_tile(
        sc, w->scalar, w->spin_count, w->nphi, Bx, By, Bz, rt_kin, iu0, iu1,
        w->g_buf, w->gu_buf, w->gth_buf,
        w->w_buf, w->V_buf, w->P_re, w->P_im,
        w->sp0_re, w->sp0_im, w->sp1_re, w->sp1_im, &npt_t);
    size_t pt = 0;
    for (int32_t iu = iu0; iu < iu1; ++iu) {
        double u = sc->u_q[iu], cu = cosh(u), su = sinh(u);
        for (int32_t it = 0; it < sc->nt_q; ++it) {
            double th = sc->th_q[it], ct = cos(th), st = sin(th);
            double rA = sc->a * (cu + ct), rB = sc->a * (cu - ct);
            double r_cyl = sc->a * su * st, z = sc->a * cu * ct;
            for (int32_t ip = 0; ip < w->nphi; ++ip, ++pt) {
                double phi = sc->phi_q[ip];
                w->x_buf[pt] = r_cyl * cos(phi);
                w->y_buf[pt] = r_cyl * sin(phi);
                w->z_buf[pt] = z;
                w->rA_buf[pt] = rA;
                w->rB_buf[pt] = rB;
            }
        }
    }
    int32_t np = (int32_t)npt_t;
    int32_t rc = aim_dgemm(0, 0, np, w->nk, w->nsp, 1.0, w->P_re, w->U_up_re, 0.0, w->Phi_up_re);
    if (rc == AIM_OK && !w->scalar) {
        rc = aim_dgemm(0, 0, np, w->nk, w->nsp, -1.0, w->P_im, w->U_up_im, 1.0, w->Phi_up_re);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, np, w->nk, w->nsp, 1.0, w->P_re, w->U_up_im, 0.0, w->Phi_up_im);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, np, w->nk, w->nsp, 1.0, w->P_im, w->U_up_re, 1.0, w->Phi_up_im);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, np, w->nk, w->nsp, 1.0, w->P_re, w->U_dn_re, 0.0, w->Phi_dn_re);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, np, w->nk, w->nsp, -1.0, w->P_im, w->U_dn_im, 1.0, w->Phi_dn_re);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, np, w->nk, w->nsp, 1.0, w->P_re, w->U_dn_im, 0.0, w->Phi_dn_im);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, np, w->nk, w->nsp, 1.0, w->P_im, w->U_dn_re, 1.0, w->Phi_dn_im);
    }
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, np, w->nk, w->ns, 1.0, w->sp0_re, eig->vec_re, 0.0, w->Sp0_re);
    if (rc == AIM_OK && !w->scalar) rc = aim_dgemm(0, 0, np, w->nk, w->ns, -1.0, w->sp0_im, eig->vec_im, 1.0, w->Sp0_re);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, np, w->nk, w->ns, 1.0, w->sp0_im, eig->vec_re, 0.0, w->Sp0_im);
    if (rc == AIM_OK && !w->scalar) rc = aim_dgemm(0, 0, np, w->nk, w->ns, 1.0, w->sp0_re, eig->vec_im, 1.0, w->Sp0_im);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, np, w->nk, w->ns, 1.0, w->sp1_re, eig->vec_re, 0.0, w->Sp1_re);
    if (rc == AIM_OK && !w->scalar) rc = aim_dgemm(0, 0, np, w->nk, w->ns, -1.0, w->sp1_im, eig->vec_im, 1.0, w->Sp1_re);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, np, w->nk, w->ns, 1.0, w->sp1_im, eig->vec_re, 0.0, w->Sp1_im);
    if (rc == AIM_OK && !w->scalar) rc = aim_dgemm(0, 0, np, w->nk, w->ns, 1.0, w->sp1_re, eig->vec_im, 1.0, w->Sp1_im);
    *npt_out = npt_t;
    return rc;
}

/* Fixed-R NMR response keeps both members of the zero-field Kramers pair.
 * Any geometry jet of the induced current must differentiate this two-state
 * response block; a scalar-root response recurrence is not valid here. */
static int32_t aim_eto_nmr_analytic(
    aim_ctx *ctx,
    const aim_eto_dm_config *cfg,
    const double *boundary,
    int tail_start,
    int basins,
    int reflection,
    aim_eto_dm_result *out)
{
    aim_eto_dm_config c0 = *cfg;
    memset(c0.b_field_au, 0, sizeof(c0.b_field_au));
    c0.m_max = (cfg->m_max > 1) ? cfg->m_max : 1;

    aim_eto_state_ctx s0;
    int32_t rc = aim_eto_setup_ctx(ctx, &c0, &s0);
    if (rc != AIM_OK) return rc;

    aim_eto_eigenspace eig0;
    memset(&eig0, 0, sizeof(eig0));
    rc = aim_eto_solve_system_eig(&s0, 0, &eig0);
    if (rc != AIM_OK) {
        aim_eto_free_ctx(&s0);
        return rc;
    }
    if (eig0.nk < 2 || eig0.scalar) {
        aim_eto_eigenspace_free(&eig0);
        aim_eto_free_ctx(&s0);
        return AIM_ERR_CONVERGE;
    }
    s0.E_elec = eig0.E0;

    aim_eto_mode_work wk;
    rc = aim_eto_mode_work_init(&wk, &s0, &eig0);
    if (rc != AIM_OK) {
        aim_eto_eigenspace_free(&eig0);
        aim_eto_free_ctx(&s0);
        return rc;
    }

    int32_t nk = eig0.nk, ns = eig0.ns;
    int cyl_sym = (fabs(cfg->e_field_au[0]) < 1e-13 && fabs(cfg->e_field_au[1]) < 1e-13 &&
                   fabs(cfg->b_field_au[0]) < 1e-13 && fabs(cfg->b_field_au[1]) < 1e-13);

    double *K1_re = (double *)calloc((size_t)nk * 2u, sizeof(double));
    double *K1_im = (double *)calloc((size_t)nk * 2u, sizeof(double));
    double *H1_re = (double *)calloc(3u * (size_t)nk * 2u, sizeof(double));
    double *H1_im = (double *)calloc(3u * (size_t)nk * 2u, sizeof(double));
    double *Q0_re = (double *)calloc(wk.max_tile_pts * 2u, sizeof(double));
    double *Q0_im = (double *)calloc(wk.max_tile_pts * 2u, sizeof(double));
    double *Q1_re = (double *)calloc(wk.max_tile_pts * 2u, sizeof(double));
    double *Q1_im = (double *)calloc(wk.max_tile_pts * 2u, sizeof(double));
    double *R0_re = (double *)calloc(wk.max_tile_pts * 2u, sizeof(double));
    double *R0_im = (double *)calloc(wk.max_tile_pts * 2u, sizeof(double));
    double *R1_re = (double *)calloc(wk.max_tile_pts * 2u, sizeof(double));
    double *R1_im = (double *)calloc(wk.max_tile_pts * 2u, sizeof(double));
    double *v_raw_re = (double *)calloc(2u * (size_t)ns, sizeof(double));
    double *v_raw_im = (double *)calloc(2u * (size_t)ns, sizeof(double));
    double *p1_raw_re = (double *)calloc(2u * (size_t)ns, sizeof(double));
    double *p1_raw_im = (double *)calloc(2u * (size_t)ns, sizeof(double));
    if (!K1_re || !K1_im || !H1_re || !H1_im || !Q0_re || !Q0_im || !Q1_re || !Q1_im ||
        !R0_re || !R0_im || !R1_re || !R1_im || !v_raw_re || !v_raw_im || !p1_raw_re || !p1_raw_im) {
        free(K1_re); free(K1_im); free(H1_re); free(H1_im);
        free(Q0_re); free(Q0_im); free(Q1_re); free(Q1_im);
        free(R0_re); free(R0_im); free(R1_re); free(R1_im);
        free(v_raw_re); free(v_raw_im); free(p1_raw_re); free(p1_raw_im);
        aim_eto_mode_work_free(&wk);
        aim_eto_eigenspace_free(&eig0);
        aim_eto_free_ctx(&s0);
        return AIM_ERR_NOMEM;
    }

    double K2_sub_re[2][2] = {{0}}, K2_sub_im[2][2] = {{0}};
    double M11_sub_re[3][2][2] = {{{0}}}, M11_sub_im[3][2][2] = {{{0}}};
    double H2_sub_re[3][2][2] = {{{0}}}, H2_sub_im[3][2][2] = {{{0}}};
    const double rt_kin = sqrt(s0.kin_scale);

    for (int32_t iu0 = 0; iu0 < s0.nu_q && rc == AIM_OK; iu0 += wk.tile_u) {
        int32_t iu1 = (iu0 + wk.tile_u < s0.nu_q) ? (iu0 + wk.tile_u) : s0.nu_q;
        size_t npt_t = 0;
        rc = aim_eto_mode_work_eval(&wk, &s0, &eig0, iu0, iu1, &npt_t);
        if (rc != AIM_OK) break;
        int32_t np_t = (int32_t)npt_t;

        for (size_t p = 0; p < npt_t; ++p) {
            double w = wk.w_buf[p], V = wk.V_buf[p];
            double gap = eig0.E0 + 2.0 * s0.c_eff * s0.c_eff - V;
            if (!s0.is_nr && (!(gap > 0.0) || !isfinite(gap))) { rc = AIM_ERR_RANGE; break; }
            double b0 = s0.is_nr ? 0.0 : (1.0 / gap);
            double w2 = s0.is_nr ? 0.0 : (s0.c_eff * s0.c_eff * b0 * b0);
            double w3 = w2 * b0;
            for (int a = 0; a < 2; ++a) {
                double s0a_r = wk.Sp0_re[p * (size_t)nk + (size_t)a];
                double s0a_i = wk.Sp0_im[p * (size_t)nk + (size_t)a];
                double s1a_r = wk.Sp1_re[p * (size_t)nk + (size_t)a];
                double s1a_i = wk.Sp1_im[p * (size_t)nk + (size_t)a];
                Q0_re[p * 2u + (size_t)a] = w * w2 * s0a_r;
                Q0_im[p * 2u + (size_t)a] = w * w2 * s0a_i;
                Q1_re[p * 2u + (size_t)a] = w * w2 * s1a_r;
                Q1_im[p * 2u + (size_t)a] = w * w2 * s1a_i;
                for (int b = 0; b < 2; ++b) {
                    double s0b_r = wk.Sp0_re[p * (size_t)nk + (size_t)b];
                    double s0b_i = wk.Sp0_im[p * (size_t)nk + (size_t)b];
                    double s1b_r = wk.Sp1_re[p * (size_t)nk + (size_t)b];
                    double s1b_i = wk.Sp1_im[p * (size_t)nk + (size_t)b];
                    double pr_ab = (s0a_r * s0b_r + s0a_i * s0b_i) + (s1a_r * s1b_r + s1a_i * s1b_i);
                    double pi_ab = (s0a_r * s0b_i - s0a_i * s0b_r) + (s1a_r * s1b_i - s1a_i * s1b_r);
                    K2_sub_re[a][b] += w * w3 * pr_ab;
                    K2_sub_im[a][b] += w * w3 * pi_ab;
                }
            }
        }
        if (rc != AIM_OK) break;

        if (!s0.is_nr) {
            rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp0_re, Q0_re, 1.0, K1_re);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp0_im, Q0_im, 1.0, K1_re);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp0_re, Q0_im, 1.0, K1_im);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, -1.0, wk.Sp0_im, Q0_re, 1.0, K1_im);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp1_re, Q1_re, 1.0, K1_re);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp1_im, Q1_im, 1.0, K1_re);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp1_re, Q1_im, 1.0, K1_im);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, -1.0, wk.Sp1_im, Q1_re, 1.0, K1_im);
            if (rc != AIM_OK) break;
        }

        for (int dir = 0; dir < 3 && rc == AIM_OK; ++dir) {
            if (cyl_sym && dir == 1) continue;
            double *H1r = H1_re + (size_t)dir * (size_t)nk * 2u;
            double *H1i = H1_im + (size_t)dir * (size_t)nk * 2u;
            for (size_t p = 0; p < npt_t; ++p) {
                double w = wk.w_buf[p], V = wk.V_buf[p];
                double w1 = s0.is_nr ? 0.5 : (s0.c_eff * s0.c_eff / (eig0.E0 + 2.0 * s0.c_eff * s0.c_eff - V));
                double w2 = s0.is_nr ? 0.0 : (w1 / (eig0.E0 + 2.0 * s0.c_eff * s0.c_eff - V));
                double x = wk.x_buf[p], y = wk.y_buf[p], z = wk.z_buf[p];
                double Ax = (dir == 1) ? (0.5 * rt_kin * z) : ((dir == 2) ? (-0.5 * rt_kin * y) : 0.0);
                double Ay = (dir == 0) ? (-0.5 * rt_kin * z) : ((dir == 2) ? (0.5 * rt_kin * x) : 0.0);
                double Az = (dir == 0) ? (0.5 * rt_kin * y) : ((dir == 1) ? (-0.5 * rt_kin * x) : 0.0);

                double s1v_r[2][2], s1v_i[2][2];
                for (int a = 0; a < 2; ++a) {
                    size_t pa = p * (size_t)nk + (size_t)a;
                    double ur = wk.Phi_up_re[pa], ui = wk.Phi_up_im[pa];
                    double dr = wk.Phi_dn_re[pa], di = wk.Phi_dn_im[pa];
                    double sp0r = wk.Sp0_re[pa], sp0i = wk.Sp0_im[pa];
                    double sp1r = wk.Sp1_re[pa], sp1i = wk.Sp1_im[pa];

                    /* S1 * phi_a: spin0 = Az*up + (Ax-iAy)*dn; spin1 = (Ax+iAy)*up - Az*dn */
                    s1v_r[a][0] = Az * ur + Ax * dr + Ay * di;
                    s1v_i[a][0] = Az * ui + Ax * di - Ay * dr;
                    s1v_r[a][1] = Ax * ur - Ay * ui - Az * dr;
                    s1v_i[a][1] = Ax * ui + Ay * ur - Az * di;

                    /* S1 * S0_a for <S1 u_k | S0 u_a> = <u_k | S1 S0 u_a> */
                    double sa0r = Az * sp0r + Ax * sp1r + Ay * sp1i;
                    double sa0i = Az * sp0i + Ax * sp1i - Ay * sp1r;
                    double sa1r = Ax * sp0r - Ay * sp0i - Az * sp1r;
                    double sa1i = Ax * sp0i + Ay * sp0r - Az * sp1i;

                    size_t qpa = p * 2u + (size_t)a;
                    Q0_re[qpa] = w * w1 * s1v_r[a][0];
                    Q0_im[qpa] = w * w1 * s1v_i[a][0];
                    Q1_re[qpa] = w * w1 * s1v_r[a][1];
                    Q1_im[qpa] = w * w1 * s1v_i[a][1];
                    R0_re[qpa] = w * w1 * sa0r;
                    R0_im[qpa] = w * w1 * sa0i;
                    R1_re[qpa] = w * w1 * sa1r;
                    R1_im[qpa] = w * w1 * sa1i;
                }
                for (int a = 0; a < 2; ++a) {
                    size_t pa = p * (size_t)nk + (size_t)a;
                    double s0a_r = wk.Sp0_re[pa], s0a_i = wk.Sp0_im[pa];
                    double s1a_r = wk.Sp1_re[pa], s1a_i = wk.Sp1_im[pa];
                    for (int b = 0; b < 2; ++b) {
                        size_t pb = p * (size_t)nk + (size_t)b;
                        double s0b_r = wk.Sp0_re[pb], s0b_i = wk.Sp0_im[pb];
                        double s1b_r = wk.Sp1_re[pb], s1b_i = wk.Sp1_im[pb];
                        double h2r = (s1v_r[a][0] * s1v_r[b][0] + s1v_i[a][0] * s1v_i[b][0]) +
                                     (s1v_r[a][1] * s1v_r[b][1] + s1v_i[a][1] * s1v_i[b][1]);
                        double h2i = (s1v_r[a][0] * s1v_i[b][0] - s1v_i[a][0] * s1v_r[b][0]) +
                                     (s1v_r[a][1] * s1v_i[b][1] - s1v_i[a][1] * s1v_r[b][1]);
                        H2_sub_re[dir][a][b] += w * w1 * h2r;
                        H2_sub_im[dir][a][b] += w * w1 * h2i;

                        double m1r = (s0a_r * s1v_r[b][0] + s0a_i * s1v_i[b][0]) +
                                     (s0a_r * s1v_i[b][0] * 0.0) +
                                     (s1a_r * s1v_r[b][1] + s1a_i * s1v_i[b][1]) +
                                     (s1v_r[a][0] * s0b_r + s1v_i[a][0] * s0b_i) +
                                     (s1v_r[a][1] * s1b_r + s1v_i[a][1] * s1b_i);
                        double m1i = (s0a_r * s1v_i[b][0] - s0a_i * s1v_r[b][0]) +
                                     (s1a_r * s1v_i[b][1] - s1a_i * s1v_r[b][1]) +
                                     (s1v_r[a][0] * s0b_i - s1v_i[a][0] * s0b_r) +
                                     (s1v_r[a][1] * s1b_i - s1v_i[a][1] * s1b_r);
                        M11_sub_re[dir][a][b] += w * w2 * m1r;
                        M11_sub_im[dir][a][b] += w * w2 * m1i;
                    }
                }
            }
            rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp0_re, Q0_re, 1.0, H1r);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp0_im, Q0_im, 1.0, H1r);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp0_re, Q0_im, 1.0, H1i);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, -1.0, wk.Sp0_im, Q0_re, 1.0, H1i);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp1_re, Q1_re, 1.0, H1r);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp1_im, Q1_im, 1.0, H1r);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Sp1_re, Q1_im, 1.0, H1i);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, -1.0, wk.Sp1_im, Q1_re, 1.0, H1i);

            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Phi_up_re, R0_re, 1.0, H1r);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Phi_up_im, R0_im, 1.0, H1r);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Phi_up_re, R0_im, 1.0, H1i);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, -1.0, wk.Phi_up_im, R0_re, 1.0, H1i);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Phi_dn_re, R1_re, 1.0, H1r);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Phi_dn_im, R1_im, 1.0, H1r);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, 1.0, wk.Phi_dn_re, R1_im, 1.0, H1i);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, 2, np_t, -1.0, wk.Phi_dn_im, R1_re, 1.0, H1i);
        }
    }

    double magnetic_c = s0.is_nr ? AIM_C_AU : s0.c_eff;
    const double ppm_scale = 1e6 / (magnetic_c * magnetic_c);
    const double bs_fac = rt_kin * (s0.is_nr ? 1.0 : s0.c_eff);
    double sigA_inA = 0.0, sigA_inB = 0.0, sigB_inA = 0.0, sigB_inB = 0.0;
    double sigA = 0.0, sigB = 0.0, shiftA = 0.0, shiftB = 0.0, chi_tot = 0.0;

    for (int dir = 0; dir < 3 && rc == AIM_OK; ++dir) {
        if (cyl_sym && dir == 1) continue;
        double dir_w = (cyl_sym && dir == 0) ? 2.0 : 1.0;
        const double *H1r = H1_re + (size_t)dir * (size_t)nk * 2u;
        const double *H1i = H1_im + (size_t)dir * (size_t)nk * 2u;

        double G2r[4], G2i[4], G_ev[2], GU_r[4], GU_i[4];
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                G2r[2 * a + b] = (a == b ? 1.0 : 0.0) + K1_re[(size_t)a * 2u + (size_t)b];
                G2i[2 * a + b] = (a == b) ? 0.0 : K1_im[(size_t)a * 2u + (size_t)b];
            }
        }
        rc = aim_hermitian_eig(2, G2r, G2i, G_ev, GU_r, GU_i);
        if (rc != AIM_OK || !(G_ev[0] > 0.0)) { rc = (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc; break; }

        double Gih_r[4] = {0}, Gih_i[4] = {0};
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                for (int k = 0; k < 2; ++k) {
                    double iv = 1.0 / sqrt(G_ev[k]);
                    double ar = GU_r[2 * a + k], ai = GU_i[2 * a + k];
                    double br = GU_r[2 * b + k], bi = -GU_i[2 * b + k];
                    Gih_r[2 * a + b] += iv * (ar * br - ai * bi);
                    Gih_i[2 * a + b] += iv * (ar * bi + ai * br);
                }
            }
        }

        double H2r[4], H2i[4], Mtmp_r[4], Mtmp_i[4], Morth_r[4], Morth_i[4], E1[2], Y_r[4], Y_i[4];
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                H2r[2 * a + b] = H1r[(size_t)a * 2u + (size_t)b];
                H2i[2 * a + b] = (a == b) ? 0.0 : H1i[(size_t)a * 2u + (size_t)b];
            }
        }
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                double sr = 0.0, si = 0.0;
                for (int k = 0; k < 2; ++k) {
                    sr += H2r[2 * a + k] * Gih_r[2 * k + b] - H2i[2 * a + k] * Gih_i[2 * k + b];
                    si += H2r[2 * a + k] * Gih_i[2 * k + b] + H2i[2 * a + k] * Gih_r[2 * k + b];
                }
                Mtmp_r[2 * a + b] = sr;
                Mtmp_i[2 * a + b] = si;
            }
        }
        for (int a = 0; a < 2; ++a) {
            for (int b = 0; b < 2; ++b) {
                double sr = 0.0, si = 0.0;
                for (int k = 0; k < 2; ++k) {
                    sr += Gih_r[2 * k + a] * Mtmp_r[2 * k + b] + Gih_i[2 * k + a] * Mtmp_i[2 * k + b];
                    si += Gih_r[2 * k + a] * Mtmp_i[2 * k + b] - Gih_i[2 * k + a] * Mtmp_r[2 * k + b];
                }
                Morth_r[2 * a + b] = sr;
                Morth_i[2 * a + b] = si;
            }
        }
        Morth_i[0] = Morth_i[3] = 0.0;
        double avg_i12 = 0.5 * (Morth_i[1] - Morth_i[2]);
        Morth_i[1] = avg_i12; Morth_i[2] = -avg_i12;
        double avg_r12 = 0.5 * (Morth_r[1] + Morth_r[2]);
        Morth_r[1] = Morth_r[2] = avg_r12;
        rc = aim_hermitian_eig(2, Morth_r, Morth_i, E1, Y_r, Y_i);
        if (rc != AIM_OK) break;

        double Crot_r[2][2], Crot_i[2][2];
        for (int a = 0; a < 2; ++a) {
            double nr2 = 0.0;
            for (int g = 0; g < 2; ++g) {
                double cr = 0.0, ci = 0.0;
                for (int k = 0; k < 2; ++k) {
                    cr += Gih_r[2 * g + k] * Y_r[2 * k + a] - Gih_i[2 * g + k] * Y_i[2 * k + a];
                    ci += Gih_r[2 * g + k] * Y_i[2 * k + a] + Gih_i[2 * g + k] * Y_r[2 * k + a];
                }
                Crot_r[g][a] = cr;
                Crot_i[g][a] = ci;
                nr2 += cr * cr + ci * ci;
            }
            double inv_n = (nr2 > 0.0) ? (1.0 / sqrt(nr2)) : 1.0;
            for (int g = 0; g < 2; ++g) {
                Crot_r[g][a] *= inv_n;
                Crot_i[g][a] *= inv_n;
            }
        }

        double N0[2], N1[2];
        memset(v_raw_re, 0, 2u * (size_t)ns * sizeof(double));
        memset(v_raw_im, 0, 2u * (size_t)ns * sizeof(double));
        memset(p1_raw_re, 0, 2u * (size_t)ns * sizeof(double));
        memset(p1_raw_im, 0, 2u * (size_t)ns * sizeof(double));

        for (int a = 0; a < 2; ++a) {
            for (int32_t i = 0; i < ns; ++i) {
                double vr = 0.0, vi = 0.0;
                for (int g = 0; g < 2; ++g) {
                    double ur = eig0.vec_re[(size_t)i * (size_t)nk + (size_t)g];
                    double ui = eig0.vec_im[(size_t)i * (size_t)nk + (size_t)g];
                    vr += ur * Crot_r[g][a] - ui * Crot_i[g][a];
                    vi += ur * Crot_i[g][a] + ui * Crot_r[g][a];
                }
                v_raw_re[(size_t)a * (size_t)ns + (size_t)i] = vr;
                v_raw_im[(size_t)a * (size_t)ns + (size_t)i] = vi;
            }

            double h2_aa = 0.0, m11_aa = 0.0, k2_aa = 0.0, s0_aa = 0.0;
            for (int g = 0; g < 2; ++g) {
                for (int d = 0; d < 2; ++d) {
                    double c_gr = Crot_r[g][a], c_gi = Crot_i[g][a];
                    double c_dr = Crot_r[d][a], c_di = Crot_i[d][a];
                    double w_re = c_gr * c_dr + c_gi * c_di;
                    double w_im = c_gr * c_di - c_gi * c_dr;
                    h2_aa += H2_sub_re[dir][g][d] * w_re - H2_sub_im[dir][g][d] * w_im;
                    m11_aa += M11_sub_re[dir][g][d] * w_re - M11_sub_im[dir][g][d] * w_im;
                    k2_aa += K2_sub_re[g][d] * w_re - K2_sub_im[g][d] * w_im;
                    s0_aa += K1_re[(size_t)g * 2u + (size_t)d] * w_re - K1_im[(size_t)g * 2u + (size_t)d] * w_im;
                }
            }

            double sum_sos = 0.0, s1_mode = 0.0;
            for (int32_t k = 2; k < nk; ++k) {
                double dE = eig0.evals[k] - eig0.E0;
                if (!(dE > 1e-10)) continue;
                double H1ka_r = 0.0, H1ka_i = 0.0, K1ka_r = 0.0, K1ka_i = 0.0;
                for (int g = 0; g < 2; ++g) {
                    size_t idx = (size_t)k * 2u + (size_t)g;
                    H1ka_r += H1r[idx] * Crot_r[g][a] - H1i[idx] * Crot_i[g][a];
                    H1ka_i += H1r[idx] * Crot_i[g][a] + H1i[idx] * Crot_r[g][a];
                    K1ka_r += K1_re[idx] * Crot_r[g][a] - K1_im[idx] * Crot_i[g][a];
                    K1ka_i += K1_re[idx] * Crot_i[g][a] + K1_im[idx] * Crot_r[g][a];
                }
                double W1r = H1ka_r - E1[a] * K1ka_r;
                double W1i = H1ka_i - E1[a] * K1ka_i;
                double c1r = -W1r / dE, c1i = -W1i / dE;
                sum_sos += W1r * c1r + W1i * c1i;
                s1_mode += 2.0 * (K1ka_r * c1r + K1ka_i * c1i);
                for (int32_t i = 0; i < ns; ++i) {
                    double ur = eig0.vec_re[(size_t)i * (size_t)nk + (size_t)k];
                    double ui = eig0.vec_im[(size_t)i * (size_t)nk + (size_t)k];
                    p1_raw_re[(size_t)a * (size_t)ns + (size_t)i] += ur * c1r - ui * c1i;
                    p1_raw_im[(size_t)a * (size_t)ns + (size_t)i] += ur * c1i + ui * c1r;
                }
            }
            double E2_a = (h2_aa - E1[a] * m11_aa + E1[a] * E1[a] * k2_aa + sum_sos) / (1.0 + s0_aa);
            double S1_a = s0.is_nr ? 0.0 : (s1_mode + m11_aa - 2.0 * E1[a] * k2_aa);
            chi_tot += -dir_w * E2_a / 3.0;
            N0[a] = s0.is_nr ? 1.0 : (1.0 / sqrt(1.0 + s0_aa));
            N1[a] = -0.5 * N0[a] * N0[a] * N0[a] * S1_a;
        }

        const double shift[3] = {7.0, -5.0, 10.0};
        for (int32_t iu = 0; iu < s0.nu_q; ++iu) {
            double u = s0.u_q[iu], cu = cosh(u), su = sinh(u);
            for (int32_t it = 0; it < s0.nt_q; ++it) {
                double wth = s0.w_th[it], th = s0.th_q[it];
                if (basins && iu < tail_start && !reflection) th = aim_eto_split_theta(th, boundary[iu], &wth);
                double ct = cos(th), st = sin(th);
                double dV_2d = (s0.a * s0.a * s0.a) * (cu * cu - ct * ct) * su * st * s0.w_u[iu] * wth;
                double rA = s0.a * (cu + ct), rB = s0.a * (cu - ct);
                double r_cyl = s0.a * su * st, z = s0.a * cu * ct;
                for (int32_t ip = 0; ip < s0.nphi_q; ++ip) {
                    double phi = s0.phi_q[ip];
                    double x = r_cyl * cos(phi), y = r_cyl * sin(phi);
                    double w = dV_2d * s0.w_phi[ip];
                    double V = aim_eto_eval_nuc_pot(&s0, x, y, z, rA, rB);
                    double Ax = (dir == 1) ? (0.5 * rt_kin * z) : ((dir == 2) ? (-0.5 * rt_kin * y) : 0.0);
                    double Ay = (dir == 0) ? (-0.5 * rt_kin * z) : ((dir == 2) ? (0.5 * rt_kin * x) : 0.0);
                    double Az = (dir == 0) ? (0.5 * rt_kin * y) : ((dir == 1) ? (-0.5 * rt_kin * x) : 0.0);

                    double L0r[2][2], L0i[2][2], S0r[2][2], S0i[2][2];
                    double L1r[2][2], L1i[2][2], S1r[2][2], S1i[2][2];
                    double b0 = s0.is_nr ? 0.0 : (1.0 / (eig0.E0 + 2.0 * s0.c_eff * s0.c_eff - V));
                    double ws = s0.is_nr ? 0.5 : (s0.c_eff * b0);
                    for (int a = 0; a < 2; ++a) {
                        double pr0[2], pi0[2], cr0[2], ci0[2];
                        double pr1[2], pi1[2], cr1[2], ci1[2];
                        aim_eto_eval_spinor_pt(&s0, x, y, z, u, th, phi,
                            v_raw_re + (size_t)a * (size_t)ns, v_raw_im + (size_t)a * (size_t)ns, V,
                            pr0, pi0, cr0, ci0);
                        aim_eto_eval_spinor_pt(&s0, x, y, z, u, th, phi,
                            p1_raw_re + (size_t)a * (size_t)ns, p1_raw_im + (size_t)a * (size_t)ns, V,
                            pr1, pi1, cr1, ci1);

                        /* Add w_s * (sigma.A1) phi0 - E1_a * b0 * chi0 */
                        double sa0r = Az * pr0[0] + Ax * pr0[1] + Ay * pi0[1];
                        double sa0i = Az * pi0[0] + Ax * pi0[1] - Ay * pr0[1];
                        double sa1r = Ax * pr0[0] - Ay * pi0[0] - Az * pr0[1];
                        double sa1i = Ax * pi0[0] + Ay * pr0[0] - Az * pi0[1];
                        cr1[0] += ws * sa0r - (s0.is_nr ? 0.0 : E1[a] * b0 * cr0[0]);
                        ci1[0] += ws * sa0i - (s0.is_nr ? 0.0 : E1[a] * b0 * ci0[0]);
                        cr1[1] += ws * sa1r - (s0.is_nr ? 0.0 : E1[a] * b0 * cr0[1]);
                        ci1[1] += ws * sa1i - (s0.is_nr ? 0.0 : E1[a] * b0 * ci0[1]);

                        for (int sp = 0; sp < 2; ++sp) {
                            L0r[a][sp] = N0[a] * pr0[sp];
                            L0i[a][sp] = N0[a] * pi0[sp];
                            S0r[a][sp] = N0[a] * cr0[sp];
                            S0i[a][sp] = N0[a] * ci0[sp];
                            L1r[a][sp] = N0[a] * pr1[sp] + N1[a] * pr0[sp];
                            L1i[a][sp] = N0[a] * pi1[sp] + N1[a] * pi0[sp];
                            S1r[a][sp] = N0[a] * cr1[sp] + N1[a] * cr0[sp];
                            S1i[a][sp] = N0[a] * ci1[sp] + N1[a] * ci0[sp];
                        }
                    }

                    double j[2][3] = {{0.0}};
                    for (int gauge = 0; gauge <= 1; ++gauge) {
                        double Gx = cfg->gauge_origin_bohr[0] + gauge * shift[0];
                        double Gy = cfg->gauge_origin_bohr[1] + gauge * shift[1];
                        double Gz = cfg->gauge_origin_bohr[2] + gauge * shift[2];
                        double th1 = 0.5 * ((dir == 0) ? (Gy * z - Gz * y)
                                          : ((dir == 1) ? (Gz * x - Gx * z) : (Gx * y - Gy * x)));
                        for (int a = 0; a < 2; ++a) {
                            double alr[2], ali[2], asr[2], asi[2];
                            for (int sp = 0; sp < 2; ++sp) {
                                alr[sp] = L1r[a][sp] - th1 * L0i[a][sp];
                                ali[sp] = L1i[a][sp] + th1 * L0r[a][sp];
                                asr[sp] = S1r[a][sp] - th1 * S0i[a][sp];
                                asi[sp] = S1i[a][sp] + th1 * S0r[a][sp];
                            }
                            j[gauge][0] += bs_fac * (alr[0]*S0r[a][1] + ali[0]*S0i[a][1] + alr[1]*S0r[a][0] + ali[1]*S0i[a][0]
                                                   + L0r[a][0]*asr[1] + L0i[a][0]*asi[1] + L0r[a][1]*asr[0] + L0i[a][1]*asi[0]);
                            j[gauge][1] += bs_fac * (alr[0]*S0i[a][1] - ali[0]*S0r[a][1] - alr[1]*S0i[a][0] + ali[1]*S0r[a][0]
                                                   + L0r[a][0]*asi[1] - L0i[a][0]*asr[1] - L0r[a][1]*asi[0] + L0i[a][1]*asr[0]);
                            j[gauge][2] += bs_fac * (alr[0]*S0r[a][0] + ali[0]*S0i[a][0] - alr[1]*S0r[a][1] - ali[1]*S0i[a][1]
                                                   + L0r[a][0]*asr[0] + L0i[a][0]*asi[0] - L0r[a][1]*asr[1] - L0i[a][1]*asi[1]);
                        }
                    }

                    double rA3 = rA * rA * rA;
                    if (rA3 > 1e-18) {
                        double weight = dir_w * w * ppm_scale / (3.0 * rA3);
                        double termA = weight * aim_eto_biot_savart(dir, x, y, z + s0.a, j[0]);
                        shiftA += weight * aim_eto_biot_savart(dir, x, y, z + s0.a, j[1]);
                        sigA += termA;
                        if (iu < tail_start) {
                            if (cfg->Z_B <= 0.0 || th > boundary[iu]) sigA_inA += termA;
                            else sigA_inB += termA;
                        }
                    }
                    if (cfg->Z_B > 0.0) {
                        double rB3 = rB * rB * rB;
                        if (rB3 > 1e-18) {
                            double weight = dir_w * w * ppm_scale / (3.0 * rB3);
                            double termB = weight * aim_eto_biot_savart(dir, x, y, z - s0.a, j[0]);
                            shiftB += weight * aim_eto_biot_savart(dir, x, y, z - s0.a, j[1]);
                            sigB += termB;
                            if (iu < tail_start) {
                                if (th > boundary[iu]) sigB_inA += termB;
                                else sigB_inB += termB;
                            }
                        }
                    }
                }
            }
        }
    }

    if (rc == AIM_OK) {
        out->sigma_A_in_A_ppm = sigA_inA;
        out->sigma_A_in_B_ppm = sigA_inB;
        out->sigma_iso_A_ppm = sigA;
        out->sigma_B_in_A_ppm = sigB_inA;
        out->sigma_B_in_B_ppm = sigB_inB;
        out->sigma_iso_B_ppm = sigB;
        out->chi_iso_au = chi_tot;
        out->sigma_A_shift_err_ppm = fabs(sigA - shiftA);
        out->sigma_B_shift_err_ppm = cfg->Z_B > 0.0 ? fabs(sigB - shiftB) : NAN;
        if (cfg->Z_B > 0.0 && !basins) {
            out->sigma_A_in_A_ppm = out->sigma_A_in_B_ppm = NAN;
            out->sigma_B_in_A_ppm = out->sigma_B_in_B_ppm = NAN;
        }
    }

    free(K1_re); free(K1_im); free(H1_re); free(H1_im);
    free(Q0_re); free(Q0_im); free(Q1_re); free(Q1_im);
    free(R0_re); free(R0_im); free(R1_re); free(R1_im);
    free(v_raw_re); free(v_raw_im); free(p1_raw_re); free(p1_raw_im);
    aim_eto_mode_work_free(&wk);
    aim_eto_eigenspace_free(&eig0);
    aim_eto_free_ctx(&s0);
    return rc;
}

AIM_INTERNAL int32_t aim_eto_run_dm_internal(
    aim_ctx *ctx,
    const aim_eto_dm_config *cfg_in,
    int compute_nmr,
    aim_eto_dm_result *out)
{
    if (!out) return AIM_ERR_ARG;
    aim_eto_dm_config cfg;
    if (cfg_in) cfg = *cfg_in;
    else aim_eto_dm_config_default(&cfg);
    if (aim_eto_ctx_i32(ctx, "eto.m_max", &cfg.m_max) != AIM_OK) return AIM_ERR_RANGE;

    aim_eto_state_ctx sc;
    int32_t rc = aim_eto_setup_ctx(ctx, &cfg, &sc);
    if (rc != AIM_OK) return rc;
    double *boundary = NULL;

    double field_origin = 0.0;
    for (int k = 0; k < 3; ++k)
        field_origin += cfg.e_field_au[k] * cfg.gauge_origin_bohr[k];
    /* The internal (CM-separated) effective charges sum to zero.
     * A net clamped charge retains its linear translation offset. */
    double total_charge = cfg.clamped_bo ? cfg.Z_A + cfg.Z_B - 1.0 : 0.0;
    double electron_offset = sc.qe_eff * field_origin;
    if (!isfinite(electron_offset) || !isfinite(total_charge * field_origin) ||
        !isfinite(sc.qA_eff * field_origin) || !isfinite(sc.qB_eff * field_origin)) {
        aim_eto_free_ctx(&sc);
        return AIM_ERR_RANGE;
    }

    /* Select the lowest electronic root at the requested fields. */
    rc = aim_eto_solve_system(&sc, 0);
    if (rc != AIM_OK) {
        aim_eto_free_ctx(&sc);
        return rc;
    }
    double *cp_re = (double *)malloc((size_t)sc.n_spinor * sizeof(double));
    double *cp_im = (double *)malloc((size_t)sc.n_spinor * sizeof(double));
    if (!cp_re || !cp_im) {
        free(cp_re); free(cp_im);
        aim_eto_free_ctx(&sc);
        return AIM_ERR_NOMEM;
    }
    memcpy(cp_re, sc.c_re, (size_t)sc.n_spinor * sizeof(double));
    memcpy(cp_im, sc.c_im, (size_t)sc.n_spinor * sizeof(double));
    double Ep = sc.E_elec;

    memset(out, 0, sizeof(*out));
    for (int k = 0; k < 3; ++k) out->orbital_mag_au[k] = NAN;
    out->sigma_A_shift_err_ppm = out->sigma_B_shift_err_ppm = NAN;
    out->c_used_au = sc.is_nr ? 1e9 : sc.c_eff;
    out->R_bohr = sc.R;
    out->E_elec_ha = Ep + electron_offset;
    double v_nn = (cfg.Z_B > 0.0) ? (cfg.Z_A * cfg.Z_B / sc.R) : 0.0;
    double e_nuc_f = (sc.qA_eff - sc.qB_eff) * cfg.e_field_au[2] * sc.a;
    out->E_total_ha = Ep + v_nn + e_nuc_f + total_charge * field_origin;

    /* Locate zero-flux BCP along bond axis (only well-defined on axis for Z_B > 0 and transverse F == 0) */
    double z_bcp = NAN;
    out->z_bcp_bohr = out->rho_bcp = NAN;
    for (int k = 0; k < 3; ++k) out->bcp_hessian_eig[k] = NAN;
    if (cfg.Z_B > 0.0 && cfg.e_field_au[0] == 0.0 && cfg.e_field_au[1] == 0.0 &&
        cfg.b_field_au[0] == 0.0 && cfg.b_field_au[1] == 0.0) {
        double za = -0.999 * sc.a, zb = 0.999 * sc.a;
        double rho, da, db;
        aim_eto_eval_axis_j0(&sc, cp_re, cp_im, za, &rho, &da);
        aim_eto_eval_axis_j0(&sc, cp_re, cp_im, zb, &rho, &db);
        if (da < 0.0 && db > 0.0) {
            for (int k = 0; k < 40; ++k) {
                double zm = 0.5 * (za + zb), deriv;
                aim_eto_eval_axis_j0(&sc, cp_re, cp_im, zm, &rho, &deriv);
                if (deriv > 0.0) zb = zm;
                else za = zm;
            }
            double zm = 0.5 * (za + zb);
            double dh_z = 0.0, dh_r = 0.0, dz_b = 0.0;
            aim_eto_axis_prolate_jet(&sc, cp_re, cp_im, zm, &rho, &dz_b, &dh_z, &dh_r);
            if (dh_r < 0.0 && dh_z > 0.0) {
                z_bcp = out->z_bcp_bohr = zm;
                out->rho_bcp = rho;
                out->bcp_hessian_eig[0] = out->bcp_hessian_eig[1] = dh_r;
                out->bcp_hessian_eig[2] = dh_z;
            }
        }
    }

    /* Positive theta points toward focus A. Reflection across the midplane
     * is exact for identical nuclear potentials in a transverse electric
     * field. For an axial electric field, trace the density gradient. */
    boundary = (double *)calloc((size_t)sc.nu_q, sizeof(double));
    if (!boundary) {
        rc = AIM_ERR_NOMEM;
        goto done;
    }
    int tail_start = sc.nu_q;
    double tail_mass = 0.0;
    int reflection = cfg.Z_A == cfg.Z_B && (!cfg.finite_nucleus || sc.r_rms_A == sc.r_rms_B) &&
                     cfg.e_field_au[2] == 0.0 && cfg.b_field_au[0] == 0.0 && cfg.b_field_au[1] == 0.0;
    int basins = reflection || isfinite(z_bcp);
    double last_u = 1e-4;
    double boundary_th = isfinite(z_bcp) ? acos(z_bcp/sc.a) : 0.5*AIM_ETO_PI;
    aim_eto_sep_ode sep_ctx = {&sc, cp_re, cp_im};
    double sep_y[2] = {last_u, boundary_th}, sep_dy[2] = {1.0, 0.0}, sep_h = 0.01;
    int32_t sep_rej = 0, sep_rleft = 0;
    int sep_init = 0;
    for (int iu = 0; iu < sc.nu_q; ++iu) {
        if (reflection) boundary_th = 0.5 * AIM_ETO_PI;
        else if (basins && iu < tail_start) {
            if (!sep_init) {
                if (aim_eto_sep_ode_rhs(&sep_ctx, sep_y, sep_dy, NULL) != AIM_OK) {
                    tail_start = iu;
                } else {
                    sep_init = 1;
                }
            }
            for (int32_t step = 0; basins && iu < tail_start && sep_y[0] < sc.u_q[iu] - 1e-13 * fmax(1.0, sc.u_q[iu]); ++step) {
                if (step >= 20000) {
                    tail_start = iu;
                    break;
                }
                const double rem = sc.u_q[iu] - sep_y[0];
                const double h_min = fmin(1e-12, 0.25 * rem);
                double h_try = fmin(sep_h, rem), acc_h = 0.0;
                const double prev_h = sep_h;
                int32_t orc = aim_oden_advance_step(
                    2, aim_eto_sep_ode_rhs, aim_eto_sep_ode_jac, &sep_ctx,
                    1e-10, 1e-10, h_min, rem, 3, 2.0, 3,
                    sep_y, sep_dy, &h_try, &sep_rej, &sep_rleft, NULL, &acc_h, NULL);
                if (orc != AIM_OK || !(sep_y[1] > 0.0 && sep_y[1] < AIM_ETO_PI)) {
                    /* Diffuse ETO tails can have radial extrema. Bound the
                     * omitted regional population by integrating the entire
                     * remaining shell, independently of its assignment. */
                    tail_start = iu;
                    break;
                }
                sep_h = (prev_h > rem && fabs(acc_h - rem) <= 1e-14 * fmax(1.0, rem)) ? prev_h : h_try;
                boundary_th = sep_y[1];
            }
        }
        boundary[iu] = boundary_th;
    }
    double norm_tot = 0.0, small_frac = 0.0, t_beta_tot = 0.0, t_d_tot = 0.0;
    double nA = 0.0, nB = 0.0, muA[3] = {0.0}, muB[3] = {0.0};
    double tbetaA = 0.0, tbetaB = 0.0, ea_A = 0.0, ea_B = 0.0;
    double avg_x = 0.0, avg_y = 0.0, avg_z = 0.0, potential = 0.0;

    double Bx = cfg.b_field_au[0], By = cfg.b_field_au[1], Bz = cfg.b_field_au[2];
    double Bnorm = sqrt(Bx * Bx + By * By + Bz * Bz);

    for (int32_t iu = 0; iu < sc.nu_q; ++iu) {
        double u = sc.u_q[iu], cu = cosh(u), su = sinh(u);
        for (int32_t it = 0; it < sc.nt_q; ++it) {
            double wth = sc.w_th[it], th = sc.th_q[it];
            if (basins && iu < tail_start && !reflection) th = aim_eto_split_theta(th, boundary[iu], &wth);
            double ct = cos(th), st = sin(th);
            double dV_2d = (sc.a * sc.a * sc.a) * (cu * cu - ct * ct) * su * st * sc.w_u[iu] * wth;
            double rA = sc.a * (cu + ct), rB = sc.a * (cu - ct);
            double r_cyl = sc.a * su * st, z = sc.a * cu * ct;

            for (int32_t ip = 0; ip < sc.nphi_q; ++ip) {
                double phi = sc.phi_q[ip];
                double x = r_cyl * cos(phi), y = r_cyl * sin(phi);
                double w = dV_2d * sc.w_phi[ip];
                double V = aim_eto_eval_nuc_pot(&sc, x, y, z, rA, rB);

                double pr_p[2], pi_p[2], cr_p[2], ci_p[2];
                aim_eto_eval_spinor_pt(&sc, x, y, z, u, th, phi, cp_re, cp_im, V, pr_p, pi_p, cr_p, ci_p);
                double j0_phi = pr_p[0] * pr_p[0] + pi_p[0] * pi_p[0] + pr_p[1] * pr_p[1] + pi_p[1] * pi_p[1];
                double j0_chi = cr_p[0] * cr_p[0] + ci_p[0] * ci_p[0] + cr_p[1] * cr_p[1] + ci_p[1] * ci_p[1];
                double j0 = sc.is_nr ? j0_phi : (j0_phi + j0_chi);
                double tb = sc.is_nr ? (2.0 * j0_chi) : (2.0 * sc.c_eff * sc.c_eff * j0_chi);
                /* Integrate the balanced variational kinetic form independently of
                 * the eigenvalue. K chi = c sigma.pi phi, K = E + 2c² - V. */
                double td = sc.is_nr ? tb : 2.0 * (Ep + sc.c_eff * sc.c_eff - V) * j0_chi;

                norm_tot += w * j0;
                if (!sc.is_nr) small_frac += w * j0_chi;
                t_beta_tot += w * tb;
                t_d_tot += w * td;
                potential += w * V * j0;
                avg_x += w * x * j0;
                avg_y += w * y * j0;
                avg_z += w * z * j0;

                if (iu >= tail_start) tail_mass += w * j0;
                if (cfg.Z_B > 0.0 && iu < tail_start) {
                    int in_A = th > boundary[iu];
                    double e_loc = td + V * j0;
                    if (in_A) {
                        nA += w * j0;
                        muA[0] += w * sc.qe_eff * x * j0;
                        muA[1] += w * sc.qe_eff * y * j0;
                        muA[2] += w * sc.qe_eff * (z + sc.a) * j0;
                        tbetaA += w * tb;
                        ea_A += w * e_loc;
                    } else {
                        nB += w * j0;
                        muB[0] += w * sc.qe_eff * x * j0;
                        muB[1] += w * sc.qe_eff * y * j0;
                        muB[2] += w * sc.qe_eff * (z - sc.a) * j0;
                        tbetaB += w * tb;
                        ea_B += w * e_loc;
                    }
                }
            }
        }
    }

    if (tail_mass > 1e-9) basins = 0;
    out->small_fraction = small_frac / ((norm_tot > 1e-12) ? norm_tot : 1.0);
    out->T_beta_ha = t_beta_tot;
    out->T_D_ha = t_d_tot;
    if (!cfg.clamped_bo && sc.M_tot > 0.0) {
        /* Return the reduced-mass correction as a fraction of
         * (1 + 1/M_nuc) p²/2, for the zero-field Pauli Hamiltonian. */
        out->E_recoil_ha = (sc.is_nr && Bnorm == 0.0) ? t_d_tot / sc.M_tot : NAN;
    }
    out->dipole_au[0] = sc.qe_eff * avg_x;
    out->dipole_au[1] = sc.qe_eff * avg_y;
    out->dipole_au[2] = sc.qe_eff * avg_z + sc.qA_eff * (-sc.a) + sc.qB_eff * (+sc.a);
    for (int k = 0; k < 3; ++k)
        out->dipole_au[k] -= total_charge * cfg.gauge_origin_bohr[k];

    if (cfg.Z_B > 0.0) {
        double vnn_half = 0.5 * v_nn;
        double enucA = sc.qA_eff * (field_origin + cfg.e_field_au[2] * sc.a);
        double enucB = sc.qB_eff * (field_origin - cfg.e_field_au[2] * sc.a);
        out->N_A = nA;
        out->N_B = nB;
        out->N_residual = nA + nB - 1.0;
        out->mu_A[0] = muA[0]; out->mu_A[1] = muA[1]; out->mu_A[2] = muA[2];
        out->mu_B[0] = muB[0]; out->mu_B[1] = muB[1]; out->mu_B[2] = muB[2];
        out->T_beta_A = tbetaA;
        out->T_beta_B = tbetaB;
        out->E_aim_A = ea_A + vnn_half + enucA + electron_offset * nA;
        out->E_aim_B = ea_B + vnn_half + enucB + electron_offset * nB;
        out->E_aim_sum = out->E_aim_A + out->E_aim_B;
        out->E_aim_closure_err = fabs(out->E_aim_sum - out->E_total_ha);
    } else {
        out->N_A = norm_tot;
        out->N_B = 0.0;
        out->T_beta_A = t_beta_tot;
        out->N_residual = norm_tot - 1.0;
        out->E_aim_A = t_d_tot + potential + e_nuc_f
                       + field_origin * (sc.qA_eff + sc.qe_eff * norm_tot);
        out->E_aim_sum = out->E_aim_A;
        out->E_aim_closure_err = fabs(out->E_aim_sum - out->E_total_ha);
    }

    if (cfg.Z_B > 0.0 && !basins) {
        out->N_A = out->N_B = out->N_residual = NAN;
        out->T_beta_A = out->T_beta_B = NAN;
        out->E_aim_A = out->E_aim_B = NAN;
        for (int k = 0; k < 3; ++k) out->mu_A[k] = out->mu_B[k] = NAN;
        out->E_aim_sum = t_d_tot + potential + v_nn + e_nuc_f
                         + field_origin * (sc.qA_eff + sc.qB_eff + sc.qe_eff * norm_tot);
        out->E_aim_closure_err = fabs(out->E_aim_sum - out->E_total_ha);
    }

    /* 4-Component Biot-Savart NMR Shielding sigma_iso for nuclei A and B via analytic perturbation */
    if (compute_nmr) {
        rc = aim_eto_nmr_analytic(ctx, &cfg, boundary, tail_start, basins, reflection, out);
        if (rc != AIM_OK) goto done;
    }

    /* Project onto the spherical average before differentiating. A single
     * outer ray contains a smooth bond-direction gradient as well as the cusp.
     * The point-charge NR cusp theorem does not apply to a smooth nucleus or
     * to the Dirac point-charge density. */
    /* Closed-form spherical average cusp slope at focus A (0, 0, -a).
     * All |m| > 0 terms and cos(beta) anisotropy vanish under S^2 averaging. */
    out->cusp_slope_ratio_A = NAN;
    if (sc.is_nr && !cfg.finite_nucleus) {
        double psi_r[2] = {0.0, 0.0}, psi_i[2] = {0.0, 0.0};
        double dp_r[2] = {0.0, 0.0}, dp_i[2] = {0.0, 0.0};
        const int32_t n_sp = sc.n_xi * sc.n_eta;
        const int32_t mi = sc.m_max;
        const double inv2a = 0.5 / sc.a;
        for (int32_t q = 0; q < sc.n_eta; ++q) {
            double norm_q = aim_eto_norm_plm(q, 0);
            double sgn = (q & 1) ? -1.0 : 1.0;
            double th_val = norm_q * sgn;
            double th_der = norm_q * (-sgn) * 0.5 * (double)q * (double)(q + 1);
            for (int32_t p = 0; p < sc.n_xi; ++p) {
                double d_xi = -sc.zeta * (double)(2 * p + 1);
                double rad_der = inv2a * (d_xi * th_val + th_der);
                int32_t pq = p * sc.n_eta + q;
                size_t j_up = (size_t)(mi * n_sp + pq) * 2u;
                for (int sp = 0; sp < 2; ++sp) {
                    double cr = cp_re[j_up + (size_t)sp];
                    double ci = cp_im[j_up + (size_t)sp];
                    psi_r[sp] += cr * th_val;
                    psi_i[sp] += ci * th_val;
                    dp_r[sp] += cr * rad_der;
                    dp_i[sp] += ci * rad_der;
                }
            }
        }
        double rho0 = 0.0, slope_num = 0.0;
        for (int sp = 0; sp < 2; ++sp) {
            rho0 += psi_r[sp] * psi_r[sp] + psi_i[sp] * psi_i[sp];
            slope_num += psi_r[sp] * dp_r[sp] + psi_i[sp] * dp_i[sp];
        }
        if (rho0 > 0.0) out->cusp_slope_ratio_A = -slope_num / (cfg.Z_A * rho0);
    }

done:
    free(boundary);
    free(cp_re); free(cp_im);
    aim_eto_free_ctx(&sc);
    return rc;
}

typedef struct aim_eto_sep1_ode {
    const aim_eto_state_ctx *sc;
    const double            *c0_re;
    const double            *c0_im;
    const double            *c1_re;
    const double            *c1_im;
    double                   E0;
    double                   E1;
    int                      axis;
    double                   N0;
    double                   N1;
    int                      hit_tail;
} aim_eto_sep1_ode;

/* First-order (u, th) meridian density jet of Psi_0 and Psi_1 at phi = 0 for axis = 2 (m_max = 0). */
static int32_t aim_eto_meridian_rho1_jet(
    const aim_eto_sep1_ode *ctx,
    double u,
    double th,
    double *rho0_out,
    double *rho1_out,
    double *r1_u_out,
    double *r1_th_out)
{
    const aim_eto_state_ctx *sc = ctx->sc;
    if (!isfinite(u) || !isfinite(th) || !(u >= 0.0) || !(th > 0.0 && th < AIM_ETO_PI)) {
        return AIM_ERR_CONVERGE;
    }
    const double cu = cosh(u), su = sinh(u), ct = cos(th), st = sin(th);
    const double cu2_ct2 = cu * cu - ct * ct;
    const double denom_val = sc->a * cu2_ct2;
    if (!(denom_val > 1e-18)) return AIM_ERR_CONVERGE;
    const aim_eto_j2 cu_j = {{cu, su, 0.0, cu, 0.0, 0.0}};
    const aim_eto_j2 su_j = {{su, cu, 0.0, su, 0.0, 0.0}};
    const aim_eto_j2 ct_j = {{ct, 0.0, -st, 0.0, 0.0, -ct}};
    const aim_eto_j2 st_j = {{st, 0.0,  ct, 0.0, 0.0, -st}};
    const aim_eto_j2 cu_st_j = aim_eto_j2_mul(cu_j, st_j);
    const aim_eto_j2 su_ct_j = aim_eto_j2_mul(su_j, ct_j);
    const aim_eto_j2 inv_denom_j = aim_eto_j2_inv(aim_eto_j2_scale(
        sc->a, aim_eto_j2_sub(aim_eto_j2_mul(cu_j, cu_j), aim_eto_j2_mul(ct_j, ct_j))));
    const aim_eto_j2 rA_j = aim_eto_j2_scale(sc->a, aim_eto_j2_add(cu_j, ct_j));
    const aim_eto_j2 rB_j = aim_eto_j2_scale(sc->a, aim_eto_j2_sub(cu_j, ct_j));
    const aim_eto_j2 V0_j = aim_eto_j2_add(
        aim_eto_j2_nuc_term(sc->cfg.Z_A, sc->cfg.finite_nucleus, sc->r_rms_A, rA_j),
        aim_eto_j2_nuc_term(sc->cfg.Z_B, sc->cfg.finite_nucleus, sc->r_rms_B, rB_j));
    const aim_eto_j2 z_j = aim_eto_j2_scale(sc->a, aim_eto_j2_mul(cu_j, ct_j));
    const aim_eto_j2 V1_j = aim_eto_j2_scale(-sc->qe_eff, z_j);
    const double inv_sqrt_2pi = 1.0 / sqrt(2.0 * AIM_ETO_PI);
    const double rt_kin = sqrt(sc->kin_scale);

    double rad_jet[AIM_ETO_MAX_XI][4];
    double ang_jet[AIM_ETO_MAX_ETA][4];
    aim_eto_prolate_radial_jet3(sc->n_xi, 0, sc->zeta, u, rad_jet);
    aim_eto_prolate_angular_jet3(sc->n_eta, 0, th, ang_jet);

    aim_eto_j2 l0_r = aim_eto_j2_const(0.0), l0_i = aim_eto_j2_const(0.0);
    aim_eto_j2 s0z_r = aim_eto_j2_const(0.0), s0z_i = aim_eto_j2_const(0.0);
    aim_eto_j2 s0x_r = aim_eto_j2_const(0.0), s0x_i = aim_eto_j2_const(0.0);
    aim_eto_j2 l1_r = aim_eto_j2_const(0.0), l1_i = aim_eto_j2_const(0.0);
    aim_eto_j2 s1z_r = aim_eto_j2_const(0.0), s1z_i = aim_eto_j2_const(0.0);
    aim_eto_j2 s1x_r = aim_eto_j2_const(0.0), s1x_i = aim_eto_j2_const(0.0);

    for (int32_t p = 0; p < sc->n_xi; ++p) {
        for (int32_t q = 0; q < sc->n_eta; ++q) {
            const aim_eto_j2 g_j = {{
                rad_jet[p][0] * ang_jet[q][0], rad_jet[p][1] * ang_jet[q][0],
                rad_jet[p][0] * ang_jet[q][1], 0.0, 0.0, 0.0
            }};
            const aim_eto_j2 gu_j = {{
                rad_jet[p][1] * ang_jet[q][0], rad_jet[p][2] * ang_jet[q][0],
                rad_jet[p][1] * ang_jet[q][1], 0.0, 0.0, 0.0
            }};
            const aim_eto_j2 gt_j = {{
                rad_jet[p][0] * ang_jet[q][1], rad_jet[p][1] * ang_jet[q][1],
                rad_jet[p][0] * ang_jet[q][2], 0.0, 0.0, 0.0
            }};
            const aim_eto_j2 dg_drho = aim_eto_j2_mul(aim_eto_j2_add(
                aim_eto_j2_mul(cu_st_j, gu_j), aim_eto_j2_mul(su_ct_j, gt_j)), inv_denom_j);
            const aim_eto_j2 dg_dz = aim_eto_j2_mul(aim_eto_j2_sub(
                aim_eto_j2_mul(su_ct_j, gu_j), aim_eto_j2_mul(cu_st_j, gt_j)), inv_denom_j);
            const aim_eto_j2 ph = aim_eto_j2_scale(inv_sqrt_2pi, g_j);
            const aim_eto_j2 piz = aim_eto_j2_scale(-rt_kin * inv_sqrt_2pi, dg_dz);
            const aim_eto_j2 pix = aim_eto_j2_scale(-rt_kin * inv_sqrt_2pi, dg_drho);
            size_t j_up = (size_t)(p * sc->n_eta + q) * 2u;
            double c0r = ctx->c0_re[j_up], c0i = ctx->c0_im[j_up];
            double c1r = ctx->c1_re[j_up], c1i = ctx->c1_im[j_up];
            l0_r = aim_eto_j2_add(l0_r, aim_eto_j2_scale(c0r, ph));
            l0_i = aim_eto_j2_add(l0_i, aim_eto_j2_scale(c0i, ph));
            s0z_r = aim_eto_j2_add(s0z_r, aim_eto_j2_scale(-c0i, piz));
            s0z_i = aim_eto_j2_add(s0z_i, aim_eto_j2_scale(c0r, piz));
            s0x_r = aim_eto_j2_add(s0x_r, aim_eto_j2_scale(-c0i, pix));
            s0x_i = aim_eto_j2_add(s0x_i, aim_eto_j2_scale(c0r, pix));
            l1_r = aim_eto_j2_add(l1_r, aim_eto_j2_scale(c1r, ph));
            l1_i = aim_eto_j2_add(l1_i, aim_eto_j2_scale(c1i, ph));
            s1z_r = aim_eto_j2_add(s1z_r, aim_eto_j2_scale(-c1i, piz));
            s1z_i = aim_eto_j2_add(s1z_i, aim_eto_j2_scale(c1r, piz));
            s1x_r = aim_eto_j2_add(s1x_r, aim_eto_j2_scale(-c1i, pix));
            s1x_i = aim_eto_j2_add(s1x_i, aim_eto_j2_scale(c1r, pix));
        }
    }

    aim_eto_j2 inv_j = aim_eto_j2_const(0.5);
    aim_eto_j2 b1_j = aim_eto_j2_const(0.0);
    if (!sc->is_nr) {
        const aim_eto_j2 d_j = aim_eto_j2_sub(aim_eto_j2_const(ctx->E0 + 2.0 * sc->c_eff * sc->c_eff), V0_j);
        const aim_eto_j2 b0_j = aim_eto_j2_inv(d_j);
        inv_j = aim_eto_j2_scale(sc->c_eff, b0_j);
        const aim_eto_j2 del1_j = aim_eto_j2_sub(V1_j, aim_eto_j2_const(ctx->E1));
        b1_j = aim_eto_j2_mul(inv_j, aim_eto_j2_mul(b0_j, del1_j));
    }

    const aim_eto_j2 L0r = aim_eto_j2_scale(ctx->N0, l0_r), L0i = aim_eto_j2_scale(ctx->N0, l0_i);
    const aim_eto_j2 L1r = aim_eto_j2_add(aim_eto_j2_scale(ctx->N0, l1_r), aim_eto_j2_scale(ctx->N1, l0_r));
    const aim_eto_j2 L1i = aim_eto_j2_add(aim_eto_j2_scale(ctx->N0, l1_i), aim_eto_j2_scale(ctx->N1, l0_i));

    const aim_eto_j2 chi0z_r = aim_eto_j2_mul(inv_j, s0z_r), chi0z_i = aim_eto_j2_mul(inv_j, s0z_i);
    const aim_eto_j2 chi0x_r = aim_eto_j2_mul(inv_j, s0x_r), chi0x_i = aim_eto_j2_mul(inv_j, s0x_i);
    const aim_eto_j2 chi1z_r = aim_eto_j2_add(aim_eto_j2_mul(inv_j, s1z_r), aim_eto_j2_mul(b1_j, s0z_r));
    const aim_eto_j2 chi1z_i = aim_eto_j2_add(aim_eto_j2_mul(inv_j, s1z_i), aim_eto_j2_mul(b1_j, s0z_i));
    const aim_eto_j2 chi1x_r = aim_eto_j2_add(aim_eto_j2_mul(inv_j, s1x_r), aim_eto_j2_mul(b1_j, s0x_r));
    const aim_eto_j2 chi1x_i = aim_eto_j2_add(aim_eto_j2_mul(inv_j, s1x_i), aim_eto_j2_mul(b1_j, s0x_i));

    const aim_eto_j2 S0zr = aim_eto_j2_scale(ctx->N0, chi0z_r), S0zi = aim_eto_j2_scale(ctx->N0, chi0z_i);
    const aim_eto_j2 S0xr = aim_eto_j2_scale(ctx->N0, chi0x_r), S0xi = aim_eto_j2_scale(ctx->N0, chi0x_i);
    const aim_eto_j2 S1zr = aim_eto_j2_add(aim_eto_j2_scale(ctx->N0, chi1z_r), aim_eto_j2_scale(ctx->N1, chi0z_r));
    const aim_eto_j2 S1zi = aim_eto_j2_add(aim_eto_j2_scale(ctx->N0, chi1z_i), aim_eto_j2_scale(ctx->N1, chi0z_i));
    const aim_eto_j2 S1xr = aim_eto_j2_add(aim_eto_j2_scale(ctx->N0, chi1x_r), aim_eto_j2_scale(ctx->N1, chi0x_r));
    const aim_eto_j2 S1xi = aim_eto_j2_add(aim_eto_j2_scale(ctx->N0, chi1x_i), aim_eto_j2_scale(ctx->N1, chi0x_i));

    aim_eto_j2 rho0_j = aim_eto_j2_add(aim_eto_j2_mul(L0r, L0r), aim_eto_j2_mul(L0i, L0i));
    aim_eto_j2 rho1_j = aim_eto_j2_scale(2.0, aim_eto_j2_add(aim_eto_j2_mul(L0r, L1r), aim_eto_j2_mul(L0i, L1i)));
    if (!sc->is_nr) {
        rho0_j = aim_eto_j2_add(rho0_j, aim_eto_j2_add(
            aim_eto_j2_add(aim_eto_j2_mul(S0zr, S0zr), aim_eto_j2_mul(S0zi, S0zi)),
            aim_eto_j2_add(aim_eto_j2_mul(S0xr, S0xr), aim_eto_j2_mul(S0xi, S0xi))));
        rho1_j = aim_eto_j2_add(rho1_j, aim_eto_j2_scale(2.0, aim_eto_j2_add(
            aim_eto_j2_add(aim_eto_j2_mul(S0zr, S1zr), aim_eto_j2_mul(S0zi, S1zi)),
            aim_eto_j2_add(aim_eto_j2_mul(S0xr, S1xr), aim_eto_j2_mul(S0xi, S1xi)))));
    }
    if (!isfinite(rho0_j.v[0]) || !isfinite(rho1_j.v[0]) || !isfinite(rho1_j.v[1]) || !isfinite(rho1_j.v[2]))
        return AIM_ERR_CONVERGE;
    *rho0_out = rho0_j.v[0];
    *rho1_out = rho1_j.v[0];
    *r1_u_out = rho1_j.v[1];
    *r1_th_out = rho1_j.v[2];
    return AIM_OK;
}

static int32_t aim_eto_sep1_ode_rhs(void *user, const double *y, double *dy_out, double *aux_out)
{
    (void)aux_out;
    aim_eto_sep1_ode *ctx = (aim_eto_sep1_ode *)user;
    aim_eto_j2 j0;
    const int32_t rc = aim_eto_meridian_jet2(ctx->sc, ctx->c0_re, ctx->c0_im, y[0], y[1], &j0);
    if (rc != AIM_OK) return rc;
    if (!(j0.v[0] >= 1e-20)) { ctx->hit_tail = 1; return AIM_ERR_CONVERGE; }
    const double du = j0.v[1], dt = j0.v[2];
    if (!(du < 0.0) || !isfinite(dt / du)) return AIM_ERR_CONVERGE;
    const double slope = dt / du;
    const double dst = (j0.v[5] - slope * j0.v[4]) / du;
    double rho0 = 0.0, rho1 = 0.0, r1u = 0.0, r1t = 0.0;
    if (aim_eto_meridian_rho1_jet(ctx, y[0], y[1], &rho0, &rho1, &r1u, &r1t) != AIM_OK) return AIM_ERR_CONVERGE;
    dy_out[0] = 1.0;
    dy_out[1] = slope;
    dy_out[2] = dst * y[2] + (r1t - slope * r1u) / du;
    return isfinite(dy_out[2]) ? AIM_OK : AIM_ERR_CONVERGE;
}

/* This is the fixed-R electric-field response path. It has field-response
 * vectors but does not assemble their mixed R/E/F geometry jets. */
AIM_INTERNAL int32_t aim_eto_eval_stark_response(
    aim_ctx *ctx,
    const aim_eto_dm_config *cfg_in,
    int axis,
    aim_eto_stark_result *out)
{
    if (!out || axis < 0 || axis > 2) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_eto_dm_config cfg;
    if (cfg_in) cfg = *cfg_in;
    else aim_eto_dm_config_default(&cfg);
    memset(cfg.e_field_au, 0, sizeof(cfg.e_field_au));
    cfg.m_max = (axis != 2 && cfg.m_max < 1) ? 1 : ((axis == 2) ? 0 : cfg.m_max);

    aim_eto_state_ctx sc;
    int32_t rc = aim_eto_setup_ctx(ctx, &cfg, &sc);
    if (rc != AIM_OK) return rc;

    aim_eto_eigenspace eig;
    memset(&eig, 0, sizeof(eig));
    rc = aim_eto_solve_system_eig(&sc, 0, &eig);
    if (rc != AIM_OK) {
        aim_eto_free_ctx(&sc);
        return rc;
    }
    sc.E_elec = eig.E0;
    int32_t nk = eig.nk, ns = eig.ns, sel = eig.sel_idx;
    if (sel < 0 || sel >= nk) {
        aim_eto_eigenspace_free(&eig);
        aim_eto_free_ctx(&sc);
        return AIM_ERR_CONVERGE;
    }

    aim_eto_mode_work wk;
    rc = aim_eto_mode_work_init(&wk, &sc, &eig);
    if (rc != AIM_OK) {
        aim_eto_eigenspace_free(&eig);
        aim_eto_free_ctx(&sc);
        return rc;
    }

    double *W_V1 = (double *)calloc((size_t)nk, sizeof(double));
    double *W_B0 = (double *)calloc((size_t)nk, sizeof(double));
    double *K1_sel = (double *)calloc((size_t)nk, sizeof(double));
    double *W2_rhs = (double *)calloc((size_t)nk, sizeof(double));
    double *c1_coef = (double *)calloc((size_t)nk, sizeof(double));
    double *c2_coef = (double *)calloc((size_t)nk, sizeof(double));
    double *c1_raw_re = (double *)calloc((size_t)sc.n_spinor, sizeof(double));
    double *c1_raw_im = (double *)calloc((size_t)sc.n_spinor, sizeof(double));
    double *c2_raw_re = (double *)calloc((size_t)sc.n_spinor, sizeof(double));
    double *c2_raw_im = (double *)calloc((size_t)sc.n_spinor, sizeof(double));
    double *c0_raw_re = (double *)calloc((size_t)sc.n_spinor, sizeof(double));
    double *c0_raw_im = (double *)calloc((size_t)sc.n_spinor, sizeof(double));
    /* Im part workspace kept separate for complex mode sums (scalar gives imag == 0) */
    double *W_V1_im = (double *)calloc((size_t)nk, sizeof(double));
    double *W_B0_im = (double *)calloc((size_t)nk, sizeof(double));
    double *K1_sel_im = (double *)calloc((size_t)nk, sizeof(double));
    double *W2_rhs_im = (double *)calloc((size_t)nk, sizeof(double));
    double *c1_coef_im = (double *)calloc((size_t)nk, sizeof(double));
    double *c2_coef_im = (double *)calloc((size_t)nk, sizeof(double));
    double *bnd_th0 = (double *)calloc((size_t)sc.nu_q, sizeof(double));
    double *bnd_th1 = (double *)calloc((size_t)sc.nu_q, sizeof(double));
    if (!W_V1 || !W_B0 || !K1_sel || !W2_rhs || !c1_coef || !c2_coef ||
        !c1_raw_re || !c1_raw_im || !c2_raw_re || !c2_raw_im || !c0_raw_re || !c0_raw_im ||
        !W_V1_im || !W_B0_im || !K1_sel_im || !W2_rhs_im || !c1_coef_im || !c2_coef_im ||
        !bnd_th0 || !bnd_th1) {
        rc = AIM_ERR_NOMEM;
        goto stark_cleanup;
    }

    for (int32_t i = 0; i < ns; ++i) {
        int dst = eig.scalar ? 2 * i : i;
        c0_raw_re[dst] = eig.vec_re[(size_t)i * (size_t)nk + (size_t)sel];
        c0_raw_im[dst] = eig.vec_im[(size_t)i * (size_t)nk + (size_t)sel];
    }

    double I_vv = 0.0, I_v0 = 0.0, I_00 = 0.0;
    double I_vv_sh = 0.0, I_v0_sh = 0.0;
    const double shift_off = 10.0 * sc.qe_eff;

    for (int32_t iu0 = 0; iu0 < sc.nu_q && rc == AIM_OK; iu0 += wk.tile_u) {
        int32_t iu1 = (iu0 + wk.tile_u < sc.nu_q) ? (iu0 + wk.tile_u) : sc.nu_q;
        size_t npt_t = 0;
        rc = aim_eto_mode_work_eval(&wk, &sc, &eig, iu0, iu1, &npt_t);
        if (rc != AIM_OK) break;

        for (size_t p = 0; p < npt_t; ++p) {
            double w = wk.w_buf[p], V = wk.V_buf[p];
            double r_ax = (axis == 0) ? wk.x_buf[p] : ((axis == 1) ? wk.y_buf[p] : wk.z_buf[p]);
            double V1 = -sc.qe_eff * r_ax;
            double V1_sh = V1 + shift_off;
            double gap = eig.E0 + 2.0 * sc.c_eff * sc.c_eff - V;
            if (!sc.is_nr && (!(gap > 0.0) || !isfinite(gap))) { rc = AIM_ERR_RANGE; break; }
            double b0 = sc.is_nr ? 0.0 : (1.0 / gap);
            double w2 = sc.is_nr ? 0.0 : (sc.c_eff * sc.c_eff * b0 * b0);
            double w3 = w2 * b0;

            size_t ps = p * (size_t)nk + (size_t)sel;
            double u_r = wk.Phi_up_re[ps], u_i = wk.Phi_up_im[ps];
            double d_r = wk.Phi_dn_re[ps], d_i = wk.Phi_dn_im[ps];
            double s0r = wk.Sp0_re[ps], s0i = wk.Sp0_im[ps];
            double s1r = wk.Sp1_re[ps], s1i = wk.Sp1_im[ps];

            double sp_norm = (s0r * s0r + s0i * s0i) + (s1r * s1r + s1i * s1i);
            I_00 += w * w3 * sp_norm;
            I_v0 += w * w3 * V1 * sp_norm;
            I_vv += w * w3 * V1 * V1 * sp_norm;
            I_v0_sh += w * w3 * V1_sh * sp_norm;
            I_vv_sh += w * w3 * V1_sh * V1_sh * sp_norm;

            for (int32_t k = 0; k < nk; ++k) {
                size_t pk = p * (size_t)nk + (size_t)k;
                double b_r = (wk.Phi_up_re[pk] * u_r + wk.Phi_up_im[pk] * u_i) +
                             (wk.Phi_dn_re[pk] * d_r + wk.Phi_dn_im[pk] * d_i);
                double b_i = (wk.Phi_up_re[pk] * u_i - wk.Phi_up_im[pk] * u_r) +
                             (wk.Phi_dn_re[pk] * d_i - wk.Phi_dn_im[pk] * d_r);
                double k_r = (wk.Sp0_re[pk] * s0r + wk.Sp0_im[pk] * s0i) +
                             (wk.Sp1_re[pk] * s1r + wk.Sp1_im[pk] * s1i);
                double k_i = (wk.Sp0_re[pk] * s0i - wk.Sp0_im[pk] * s0r) +
                             (wk.Sp1_re[pk] * s1i - wk.Sp1_im[pk] * s1r);
                W_B0[k] += w * b_r;
                W_B0_im[k] += w * b_i;
                K1_sel[k] += w * w2 * k_r;
                K1_sel_im[k] += w * w2 * k_i;
                W_V1[k] += w * V1 * (b_r + w2 * k_r);
                W_V1_im[k] += w * V1 * (b_i + w2 * k_i);
            }
        }
    }
    if (rc != AIM_OK) goto stark_cleanup;

    double S0 = eig.small_norm;
    double N0 = sc.is_nr ? 1.0 : (1.0 / sqrt(1.0 + S0));
    double E1 = W_V1[sel] / (1.0 + S0);
    double E2 = 0.0;
    for (int32_t k = 0; k < nk; ++k) {
        double w1r = W_V1[k] - E1 * (W_B0[k] + K1_sel[k]);
        double w1i = W_V1_im[k] - E1 * (W_B0_im[k] + K1_sel_im[k]);
        double dE = eig.evals[k] - eig.E0;
        if (fabs(dE) > 1e-10) {
            double c1r = -w1r / dE, c1i = -w1i / dE;
            c1_coef[k] = c1r;
            c1_coef_im[k] = c1i;
            E2 += w1r * c1r + w1i * c1i;
        }
    }
    double H2_00 = I_vv - 2.0 * E1 * I_v0 + E1 * E1 * I_00;
    E2 = (E2 + H2_00) / (1.0 + S0);

    double E1_sh = (W_V1[sel] + shift_off * (W_B0[sel] + K1_sel[sel])) / (1.0 + S0);
    double E2_sh = 0.0;
    for (int32_t k = 0; k < nk; ++k) {
        double w1r = (W_V1[k] + shift_off * (W_B0[k] + K1_sel[k])) - E1_sh * (W_B0[k] + K1_sel[k]);
        double w1i = (W_V1_im[k] + shift_off * (W_B0_im[k] + K1_sel_im[k])) - E1_sh * (W_B0_im[k] + K1_sel_im[k]);
        double dE = eig.evals[k] - eig.E0;
        if (fabs(dE) > 1e-10) E2_sh += -(w1r * w1r + w1i * w1i) / dE;
    }
    double H2_00_sh = I_vv_sh - 2.0 * E1_sh * I_v0_sh + E1_sh * E1_sh * I_00;
    E2_sh = (E2_sh + H2_00_sh) / (1.0 + S0);

    double v_nn = (sc.cfg.Z_B > 0.0) ? (sc.cfg.Z_A * sc.cfg.Z_B / sc.R) : 0.0;
    out->E0_ha = eig.E0 + v_nn;
    out->c2_exact_ha = E2;
    out->alpha_au = -2.0 * E2;
    out->origin_shift_10bohr_err = 2.0 * fabs(E2_sh - E2);
    out->c2_model_ha = E2;
    out->regional_c2_ha[0] = out->regional_c2_ha[1] = NAN;
    out->kinetic_c2_ha = NAN;

    for (int32_t i = 0; i < ns; ++i) {
        int dst = eig.scalar ? 2 * i : i;
        double rr = 0.0, ri = 0.0;
        for (int32_t k = 0; k < nk; ++k) {
            double ur = eig.vec_re[(size_t)i * (size_t)nk + (size_t)k];
            double ui = eig.vec_im[(size_t)i * (size_t)nk + (size_t)k];
            rr += ur * c1_coef[k] - ui * c1_coef_im[k];
            ri += ur * c1_coef_im[k] + ui * c1_coef[k];
        }
        c1_raw_re[dst] = rr;
        c1_raw_im[dst] = ri;
    }

    /* Second-order wavepacket phi2 and norm response S1, S2 for regional/kinetic closures */
    double S1 = 0.0, chi1_sq = 0.0, phi1_sq = 0.0;
    for (int32_t k = 0; k < nk; ++k) phi1_sq += c1_coef[k] * c1_coef[k] + c1_coef_im[k] * c1_coef_im[k];

    for (int32_t iu0 = 0; iu0 < sc.nu_q && rc == AIM_OK; iu0 += wk.tile_u) {
        int32_t iu1 = (iu0 + wk.tile_u < sc.nu_q) ? (iu0 + wk.tile_u) : sc.nu_q;
        size_t npt_t = 0;
        rc = aim_eto_mode_work_eval(&wk, &sc, &eig, iu0, iu1, &npt_t);
        if (rc != AIM_OK) break;

        for (size_t p = 0; p < npt_t; ++p) {
            double w = wk.w_buf[p], V = wk.V_buf[p];
            double r_ax = (axis == 0) ? wk.x_buf[p] : ((axis == 1) ? wk.y_buf[p] : wk.z_buf[p]);
            double del1 = -sc.qe_eff * r_ax - E1;
            double gap = eig.E0 + 2.0 * sc.c_eff * sc.c_eff - V;
            double b0 = sc.is_nr ? 0.0 : (1.0 / gap);
            double w2 = sc.is_nr ? 0.0 : (sc.c_eff * sc.c_eff * b0 * b0);
            double w3 = w2 * b0;

            double p1ur = 0.0, p1ui = 0.0, p1dr = 0.0, p1di = 0.0;
            double sp0_1r = 0.0, sp0_1i = 0.0, sp1_1r = 0.0, sp1_1i = 0.0;
            for (int32_t k = 0; k < nk; ++k) {
                size_t pk = p * (size_t)nk + (size_t)k;
                double c1r = c1_coef[k], c1i = c1_coef_im[k];
                p1ur += wk.Phi_up_re[pk] * c1r - wk.Phi_up_im[pk] * c1i;
                p1ui += wk.Phi_up_re[pk] * c1i + wk.Phi_up_im[pk] * c1r;
                p1dr += wk.Phi_dn_re[pk] * c1r - wk.Phi_dn_im[pk] * c1i;
                p1di += wk.Phi_dn_re[pk] * c1i + wk.Phi_dn_im[pk] * c1r;
                sp0_1r += wk.Sp0_re[pk] * c1r - wk.Sp0_im[pk] * c1i;
                sp0_1i += wk.Sp0_re[pk] * c1i + wk.Sp0_im[pk] * c1r;
                sp1_1r += wk.Sp1_re[pk] * c1r - wk.Sp1_im[pk] * c1i;
                sp1_1i += wk.Sp1_re[pk] * c1i + wk.Sp1_im[pk] * c1r;
            }
            size_t ps = p * (size_t)nk + (size_t)sel;
            double s0r = wk.Sp0_re[ps], s0i = wk.Sp0_im[ps];
            double s1r = wk.Sp1_re[ps], s1i = wk.Sp1_im[ps];

            if (!sc.is_nr) {
                double c0_0r = sc.c_eff * b0 * s0r, c0_0i = sc.c_eff * b0 * s0i;
                double c0_1r = sc.c_eff * b0 * s1r, c0_1i = sc.c_eff * b0 * s1i;
                double c1_0r = sc.c_eff * b0 * (sp0_1r + b0 * del1 * s0r);
                double c1_0i = sc.c_eff * b0 * (sp0_1i + b0 * del1 * s0i);
                double c1_1r = sc.c_eff * b0 * (sp1_1r + b0 * del1 * s1r);
                double c1_1i = sc.c_eff * b0 * (sp1_1i + b0 * del1 * s1i);
                S1 += 2.0 * w * ((c0_0r * c1_0r + c0_0i * c1_0i) + (c0_1r * c1_1r + c0_1i * c1_1i));
                chi1_sq += w * ((c1_0r * c1_0r + c1_0i * c1_0i) + (c1_1r * c1_1r + c1_1i * c1_1i));
            }

            double c_s0_mix = w3 * del1 * del1 - E2 * w2;
            for (int32_t k = 0; k < nk; ++k) {
                size_t pk = p * (size_t)nk + (size_t)k;
                double b1r = (wk.Phi_up_re[pk] * p1ur + wk.Phi_up_im[pk] * p1ui) +
                             (wk.Phi_dn_re[pk] * p1dr + wk.Phi_dn_im[pk] * p1di);
                double b1i = (wk.Phi_up_re[pk] * p1ui - wk.Phi_up_im[pk] * p1ur) +
                             (wk.Phi_dn_re[pk] * p1di - wk.Phi_dn_im[pk] * p1dr);
                double s1mr = (wk.Sp0_re[pk] * sp0_1r + wk.Sp0_im[pk] * sp0_1i) +
                              (wk.Sp1_re[pk] * sp1_1r + wk.Sp1_im[pk] * sp1_1i);
                double s1mi = (wk.Sp0_re[pk] * sp0_1i - wk.Sp0_im[pk] * sp0_1r) +
                              (wk.Sp1_re[pk] * sp1_1i - wk.Sp1_im[pk] * sp1_1r);
                double s0mr = (wk.Sp0_re[pk] * s0r + wk.Sp0_im[pk] * s0i) +
                              (wk.Sp1_re[pk] * s1r + wk.Sp1_im[pk] * s1i);
                double s0mi = (wk.Sp0_re[pk] * s0i - wk.Sp0_im[pk] * s0r) +
                              (wk.Sp1_re[pk] * s1i - wk.Sp1_im[pk] * s1r);
                W2_rhs[k] += w * (del1 * (b1r + w2 * s1mr) + c_s0_mix * s0mr);
                W2_rhs_im[k] += w * (del1 * (b1i + w2 * s1mi) + c_s0_mix * s0mi);
            }
        }
    }
    if (rc != AIM_OK) goto stark_cleanup;

    for (int32_t k = 0; k < nk; ++k) {
        double dE = eig.evals[k] - eig.E0;
        if (fabs(dE) > 1e-10) {
            c2_coef[k] = -W2_rhs[k] / dE;
            c2_coef_im[k] = -W2_rhs_im[k] / dE;
        }
    }
    for (int32_t i = 0; i < ns; ++i) {
        int dst = eig.scalar ? 2 * i : i;
        double rr = 0.0, ri = 0.0;
        for (int32_t k = 0; k < nk; ++k) {
            double ur = eig.vec_re[(size_t)i * (size_t)nk + (size_t)k];
            double ui = eig.vec_im[(size_t)i * (size_t)nk + (size_t)k];
            rr += ur * c2_coef[k] - ui * c2_coef_im[k];
            ri += ur * c2_coef_im[k] + ui * c2_coef[k];
        }
        c2_raw_re[dst] = rr;
        c2_raw_im[dst] = ri;
    }

    double chi0_chi2 = 0.0;
    if (!sc.is_nr) {
        for (int32_t iu = 0; iu < sc.nu_q; ++iu) {
            double u = sc.u_q[iu], cu = cosh(u), su = sinh(u);
            for (int32_t it = 0; it < sc.nt_q; ++it) {
                double th = sc.th_q[it], ct = cos(th), st = sin(th);
                double dV_2d = (sc.a * sc.a * sc.a) * (cu * cu - ct * ct) * su * st * sc.w_u[iu] * sc.w_th[it];
                double rA = sc.a * (cu + ct), rB = sc.a * (cu - ct);
                double r_cyl = sc.a * su * st, z = sc.a * cu * ct;
                for (int32_t ip = 0; ip < wk.nphi; ++ip) {
                    double phi = sc.phi_q[ip];
                    double x = r_cyl * cos(phi), y = r_cyl * sin(phi);
                    double w = dV_2d * (2.0 * AIM_ETO_PI / wk.nphi);
                    double V = aim_eto_eval_nuc_pot(&sc, x, y, z, rA, rB);
                    double r_ax = (axis == 0) ? x : ((axis == 1) ? y : z);
                    double del1 = -sc.qe_eff * r_ax - E1;
                    double b0 = 1.0 / (eig.E0 + 2.0 * sc.c_eff * sc.c_eff - V);
                    double pr0[2], pi0[2], cr0[2], ci0[2];
                    double pr1[2], pi1[2], cr1[2], ci1[2];
                    double pr2[2], pi2[2], cr2[2], ci2[2];
                    aim_eto_eval_spinor_pt(&sc, x, y, z, u, th, phi, c0_raw_re, c0_raw_im, V, pr0, pi0, cr0, ci0);
                    aim_eto_eval_spinor_pt(&sc, x, y, z, u, th, phi, c1_raw_re, c1_raw_im, V, pr1, pi1, cr1, ci1);
                    aim_eto_eval_spinor_pt(&sc, x, y, z, u, th, phi, c2_raw_re, c2_raw_im, V, pr2, pi2, cr2, ci2);
                    double b2fac = (b0 * b0 * del1 * del1 - b0 * E2);
                    for (int sp = 0; sp < 2; ++sp) {
                        double c2r = cr2[sp] + b0 * del1 * cr1[sp] + b2fac * cr0[sp];
                        double c2i = ci2[sp] + b0 * del1 * ci1[sp] + b2fac * ci0[sp];
                        chi0_chi2 += w * (cr0[sp] * c2r + ci0[sp] * c2i);
                    }
                }
            }
        }
    }
    double S2 = phi1_sq + chi1_sq + 2.0 * chi0_chi2;
    double N1 = sc.is_nr ? 0.0 : (-0.5 * N0 * N0 * N0 * S1);
    double N2 = sc.is_nr ? (-0.5 * phi1_sq) : (-0.5 * N0 * N0 * N0 * S2 + 0.375 * N0 * N0 * N0 * N0 * N0 * S1 * S1);

    /* Separable regional zero-flux integration and linear meridian shift theta_1(u) */
    int reflection = sc.cfg.Z_A == sc.cfg.Z_B && (!sc.cfg.finite_nucleus || sc.r_rms_A == sc.r_rms_B) &&
                     axis != 2;
    double z_bcp = NAN;
    if (sc.cfg.Z_B > 0.0) {
        double za = -0.999 * sc.a, zb = 0.999 * sc.a, rhot, da, db;
        aim_eto_eval_axis_j0(&sc, c0_raw_re, c0_raw_im, za, &rhot, &da);
        aim_eto_eval_axis_j0(&sc, c0_raw_re, c0_raw_im, zb, &rhot, &db);
        if (da < 0.0 && db > 0.0) {
            for (int it = 0; it < 40; ++it) {
                double zm = 0.5 * (za + zb), drv;
                aim_eto_eval_axis_j0(&sc, c0_raw_re, c0_raw_im, zm, &rhot, &drv);
                if (drv > 0.0) zb = zm; else za = zm;
            }
            z_bcp = 0.5 * (za + zb);
        }
    }

    int basins = (sc.cfg.Z_B > 0.0) && (reflection || isfinite(z_bcp));
    int tail_start = sc.nu_q;
    double dN_A = 0.0, t_beta_2 = 0.0, ea_A_2 = 0.0, ea_B_2 = 0.0;
    double dz_bcp_dF = NAN;
    if (basins && axis == 2) {
        double r0b = 0.0, r0z = 0.0, r0zz = 0.0, r0xx = 0.0;
        aim_eto_axis_prolate_jet(&sc, c0_raw_re, c0_raw_im, z_bcp, &r0b, &r0z, &r0zz, &r0xx);
        /* rho1_z on axis (|z| < a) from analytic Psi0, Psi1 meridian jet wrt theta */
        aim_eto_sep1_ode s1_ctx = {&sc, c0_raw_re, c0_raw_im, c1_raw_re, c1_raw_im, eig.E0, E1, axis, N0, N1, 0};
        double th_bcp = acos(z_bcp / sc.a);
        double rr0 = 0.0, rr1 = 0.0, rr1u = 0.0, rr1t = 0.0;
        if (aim_eto_meridian_rho1_jet(&s1_ctx, 0.0, th_bcp, &rr0, &rr1, &rr1u, &rr1t) == AIM_OK && r0zz > 0.0) {
            double r1_z = -rr1t / (sc.a * sin(th_bcp));
            dz_bcp_dF = -r1_z / r0zz;
            double th1_0 = -dz_bcp_dF / (sc.a * sin(th_bcp));
            double y[3] = {1e-4, th_bcp, th1_0}, dy[3] = {1.0, 0.0, 0.0}, h_ode = 0.01;
            int32_t rej = 0, rleft = 0;
            int init = 0, froze_tail = 0;
            double last_th0 = th_bcp, last_th1 = th1_0;
            for (int32_t iu = 0; iu < sc.nu_q; ++iu) {
                if (froze_tail) {
                    bnd_th0[iu] = last_th0;
                    bnd_th1[iu] = last_th1;
                    continue;
                }
                if (!init) {
                    s1_ctx.hit_tail = 0;
                    if (aim_eto_sep1_ode_rhs(&s1_ctx, y, dy, NULL) != AIM_OK) {
                        if (s1_ctx.hit_tail) {
                            froze_tail = 1;
                            bnd_th0[iu] = last_th0;
                            bnd_th1[iu] = last_th1;
                            continue;
                        }
                        tail_start = iu;
                        break;
                    }
                    init = 1;
                }
                for (int32_t step = 0; iu < tail_start && y[0] < sc.u_q[iu] - 1e-13 * fmax(1.0, sc.u_q[iu]); ++step) {
                    if (step >= 20000) { tail_start = iu; break; }
                    double rem = sc.u_q[iu] - y[0];
                    double h_min = fmin(1e-12, 0.25 * rem);
                    double h_try = fmin(h_ode, rem), acc_h = 0.0, prev_h = h_ode;
                    s1_ctx.hit_tail = 0;
                    int32_t orc = aim_oden_advance_step(
                        3, aim_eto_sep1_ode_rhs, NULL, &s1_ctx,
                        1e-9, 1e-9, h_min, rem, 3, 2.0, 3,
                        y, dy, &h_try, &rej, &rleft, NULL, &acc_h, NULL);
                    if (s1_ctx.hit_tail) {
                        froze_tail = 1;
                        break;
                    }
                    if (orc != AIM_OK || !(y[1] > 0.0 && y[1] < AIM_ETO_PI)) {
                        tail_start = iu;
                        break;
                    }
                    h_ode = (prev_h > rem && fabs(acc_h - rem) <= 1e-14 * fmax(1.0, rem)) ? prev_h : h_try;
                    last_th0 = y[1];
                    last_th1 = y[2];
                }
                if (iu >= tail_start) break;
                bnd_th0[iu] = last_th0;
                bnd_th1[iu] = last_th1;
            }
        } else {
            for (int32_t iu = 0; iu < sc.nu_q; ++iu) bnd_th0[iu] = 0.5 * AIM_ETO_PI;
        }
    } else if (sc.cfg.Z_B > 0.0 && reflection) {
        for (int32_t iu = 0; iu < sc.nu_q; ++iu) bnd_th0[iu] = 0.5 * AIM_ETO_PI;
    } else if (sc.cfg.Z_B > 0.0 && basins) {
        double last_th0 = isfinite(z_bcp) ? acos(z_bcp / sc.a) : 0.5 * AIM_ETO_PI;
        aim_eto_sep_ode sep_ctx = {&sc, c0_raw_re, c0_raw_im};
        double sep_y[2] = {1e-4, last_th0}, sep_dy[2] = {1.0, 0.0}, sep_h = 0.01;
        int32_t sep_rej = 0, sep_rleft = 0;
        int sep_init = 0, froze_tail = 0;
        for (int32_t iu = 0; iu < sc.nu_q; ++iu) {
            if (!froze_tail) {
                if (!sep_init) {
                    if (aim_eto_sep_ode_rhs(&sep_ctx, sep_y, sep_dy, NULL) != AIM_OK) {
                        froze_tail = 1;
                    } else {
                        sep_init = 1;
                    }
                }
                for (int32_t step = 0; !froze_tail && sep_y[0] < sc.u_q[iu] - 1e-13 * fmax(1.0, sc.u_q[iu]); ++step) {
                    if (step >= 20000) {
                        froze_tail = 1;
                        break;
                    }
                    const double rem = sc.u_q[iu] - sep_y[0];
                    const double h_min = fmin(1e-12, 0.25 * rem);
                    double h_try = fmin(sep_h, rem), acc_h = 0.0;
                    const double prev_h = sep_h;
                    int32_t orc = aim_oden_advance_step(
                        2, aim_eto_sep_ode_rhs, aim_eto_sep_ode_jac, &sep_ctx,
                        1e-10, 1e-10, h_min, rem, 3, 2.0, 3,
                        sep_y, sep_dy, &h_try, &sep_rej, &sep_rleft, NULL, &acc_h, NULL);
                    if (orc != AIM_OK || !(sep_y[1] > 0.0 && sep_y[1] < AIM_ETO_PI)) {
                        froze_tail = 1;
                        break;
                    }
                    sep_h = (prev_h > rem && fabs(acc_h - rem) <= 1e-14 * fmax(1.0, rem)) ? prev_h : h_try;
                    last_th0 = sep_y[1];
                }
            }
            bnd_th0[iu] = last_th0;
        }
    }

    for (int32_t iu = 0; iu < sc.nu_q; ++iu) {
        double u = sc.u_q[iu], cu = cosh(u), su = sinh(u);
        for (int32_t it = 0; it < sc.nt_q; ++it) {
            double wth = sc.w_th[it], th = sc.th_q[it];
            if (basins && iu < tail_start && !reflection) th = aim_eto_split_theta(th, bnd_th0[iu], &wth);
            double ct = cos(th), st = sin(th);
            double dV_2d = (sc.a * sc.a * sc.a) * (cu * cu - ct * ct) * su * st * sc.w_u[iu] * wth;
            double rA = sc.a * (cu + ct), rB = sc.a * (cu - ct);
            double r_cyl = sc.a * su * st, z = sc.a * cu * ct;
            for (int32_t ip = 0; ip < wk.nphi; ++ip) {
                double phi = sc.phi_q[ip];
                double x = r_cyl * cos(phi), y = r_cyl * sin(phi);
                double w = dV_2d * (2.0 * AIM_ETO_PI / wk.nphi);
                double V = aim_eto_eval_nuc_pot(&sc, x, y, z, rA, rB);
                double r_ax = (axis == 0) ? x : ((axis == 1) ? y : z);
                double V1 = -sc.qe_eff * r_ax;
                double del1 = V1 - E1;
                double b0 = sc.is_nr ? 0.0 : (1.0 / (eig.E0 + 2.0 * sc.c_eff * sc.c_eff - V));
                double pr0[2], pi0[2], cr0[2], ci0[2];
                double pr1[2], pi1[2], cr1[2], ci1[2];
                double pr2[2], pi2[2], cr2[2], ci2[2];
                aim_eto_eval_spinor_pt(&sc, x, y, z, u, th, phi, c0_raw_re, c0_raw_im, V, pr0, pi0, cr0, ci0);
                aim_eto_eval_spinor_pt(&sc, x, y, z, u, th, phi, c1_raw_re, c1_raw_im, V, pr1, pi1, cr1, ci1);
                aim_eto_eval_spinor_pt(&sc, x, y, z, u, th, phi, c2_raw_re, c2_raw_im, V, pr2, pi2, cr2, ci2);
                double j00 = 0.0, j01 = 0.0, j02 = 0.0, js0 = 0.0, js1 = 0.0, js2 = 0.0;
                double b2fac = sc.is_nr ? 0.0 : (b0 * b0 * del1 * del1 - b0 * E2);
                for (int sp = 0; sp < 2; ++sp) {
                    double L0r = N0 * pr0[sp], L0i = N0 * pi0[sp];
                    double L1r = N0 * pr1[sp] + N1 * pr0[sp], L1i = N0 * pi1[sp] + N1 * pi0[sp];
                    double L2r = N0 * pr2[sp] + N1 * pr1[sp] + N2 * pr0[sp];
                    double L2i = N0 * pi2[sp] + N1 * pi1[sp] + N2 * pi0[sp];
                    j00 += L0r * L0r + L0i * L0i;
                    j01 += 2.0 * (L0r * L1r + L0i * L1i);
                    j02 += (L1r * L1r + L1i * L1i) + 2.0 * (L0r * L2r + L0i * L2i);

                    double c1_tot_r = cr1[sp] + (sc.is_nr ? 0.0 : (b0 * del1 * cr0[sp]));
                    double c1_tot_i = ci1[sp] + (sc.is_nr ? 0.0 : (b0 * del1 * ci0[sp]));
                    double c2_tot_r = cr2[sp] + (sc.is_nr ? 0.0 : (b0 * del1 * cr1[sp] + b2fac * cr0[sp]));
                    double c2_tot_i = ci2[sp] + (sc.is_nr ? 0.0 : (b0 * del1 * ci1[sp] + b2fac * ci0[sp]));
                    double S0r = N0 * cr0[sp], S0i = N0 * ci0[sp];
                    double S1r = N0 * c1_tot_r + N1 * cr0[sp], S1i = N0 * c1_tot_i + N1 * ci0[sp];
                    double S2r = N0 * c2_tot_r + N1 * c1_tot_r + N2 * cr0[sp];
                    double S2i = N0 * c2_tot_i + N1 * c1_tot_i + N2 * ci0[sp];
                    js0 += S0r * S0r + S0i * S0i;
                    js1 += 2.0 * (S0r * S1r + S0i * S1i);
                    js2 += (S1r * S1r + S1i * S1i) + 2.0 * (S0r * S2r + S0i * S2i);
                    if (!sc.is_nr) {
                        j00 += S0r * S0r + S0i * S0i;
                        j01 += 2.0 * (S0r * S1r + S0i * S1i);
                        j02 += (S1r * S1r + S1i * S1i) + 2.0 * (S0r * S2r + S0i * S2i);
                    }
                }
                double tb_2 = (sc.is_nr ? 2.0 : 2.0 * sc.c_eff * sc.c_eff) * js2;
                double td_1 = sc.is_nr ? (2.0 * js1) : (2.0 * ((eig.E0 + sc.c_eff * sc.c_eff - V) * js1 + (E1 - V1) * js0));
                double td_2 = sc.is_nr ? tb_2 : (2.0 * ((eig.E0 + sc.c_eff * sc.c_eff - V) * js2 + (E1 - V1) * js1 + E2 * js0));
                double e_loc_1 = td_1 + V * j01 + V1 * j00;
                double e_loc_2 = td_2 + V * j02 + V1 * j01;
                (void)e_loc_1;
                t_beta_2 += w * tb_2;
                if (sc.cfg.Z_B > 0.0 && basins && iu < tail_start) {
                    if (th > bnd_th0[iu]) {
                        dN_A += w * j01;
                        ea_A_2 += w * e_loc_2;
                    } else {
                        ea_B_2 += w * e_loc_2;
                    }
                }
            }
        }
        if (sc.cfg.Z_B > 0.0 && basins && iu < tail_start && axis == 2 && fabs(bnd_th1[iu]) > 0.0) {
            double th = bnd_th0[iu], ct = cos(th), st = sin(th);
            double w_bnd = 2.0 * AIM_ETO_PI * (sc.a * sc.a * sc.a) * (cu * cu - ct * ct) * su * st * sc.w_u[iu];
            double rA = sc.a * (cu + ct), rB = sc.a * (cu - ct), z = sc.a * cu * ct, r_cyl = sc.a * su * st;
            double V = aim_eto_eval_nuc_pot(&sc, r_cyl, 0.0, z, rA, rB);
            double V1 = -sc.qe_eff * z, del1 = V1 - E1;
            double b0 = sc.is_nr ? 0.0 : (1.0 / (eig.E0 + 2.0 * sc.c_eff * sc.c_eff - V));
            double pr0[2], pi0[2], cr0[2], ci0[2], pr1[2], pi1[2], cr1[2], ci1[2];
            aim_eto_eval_spinor_pt(&sc, r_cyl, 0.0, z, u, th, 0.0, c0_raw_re, c0_raw_im, V, pr0, pi0, cr0, ci0);
            aim_eto_eval_spinor_pt(&sc, r_cyl, 0.0, z, u, th, 0.0, c1_raw_re, c1_raw_im, V, pr1, pi1, cr1, ci1);
            double j00 = 0.0, j01 = 0.0, js0 = 0.0, js1 = 0.0;
            for (int sp = 0; sp < 2; ++sp) {
                double L0r = N0 * pr0[sp], L0i = N0 * pi0[sp];
                double L1r = N0 * pr1[sp] + N1 * pr0[sp], L1i = N0 * pi1[sp] + N1 * pi0[sp];
                double c1_r = cr1[sp] + (sc.is_nr ? 0.0 : (b0 * del1 * cr0[sp]));
                double c1_i = ci1[sp] + (sc.is_nr ? 0.0 : (b0 * del1 * ci0[sp]));
                double S0r = N0 * cr0[sp], S0i = N0 * ci0[sp];
                double S1r = N0 * c1_r + N1 * cr0[sp], S1i = N0 * c1_i + N1 * ci0[sp];
                j00 += L0r * L0r + L0i * L0i + (sc.is_nr ? 0.0 : (S0r * S0r + S0i * S0i));
                j01 += 2.0 * (L0r * L1r + L0i * L1i + (sc.is_nr ? 0.0 : (S0r * S1r + S0i * S1i)));
                js0 += S0r * S0r + S0i * S0i;
                js1 += 2.0 * (S0r * S1r + S0i * S1i);
            }
            double td_1 = sc.is_nr ? (2.0 * js1) : (2.0 * ((eig.E0 + sc.c_eff * sc.c_eff - V) * js1 + (E1 - V1) * js0));
            double e1_bnd = td_1 + V * j01 + V1 * j00;
            dN_A -= w_bnd * bnd_th1[iu] * j00;
            ea_A_2 -= w_bnd * bnd_th1[iu] * e1_bnd;
            ea_B_2 += w_bnd * bnd_th1[iu] * e1_bnd;
        }
    }

    out->kinetic_c2_ha = t_beta_2;
    out->dN_A_dF = (basins && axis == 2) ? dN_A : NAN;
    out->dz_bcp_dF = (basins && axis == 2) ? dz_bcp_dF : NAN;
    if (basins && sc.cfg.Z_B > 0.0) {
        out->regional_c2_ha[0] = ea_A_2;
        out->regional_c2_ha[1] = ea_B_2;
        out->c2_model_ha = ea_A_2 + ea_B_2;
        out->lchem_energy_closure_err = fabs(out->c2_model_ha - E2);
    } else {
        out->regional_c2_ha[0] = out->regional_c2_ha[1] = NAN;
        out->c2_model_ha = NAN;
        out->lchem_energy_closure_err = NAN;
    }

stark_cleanup:
    free(W_V1); free(W_B0); free(K1_sel); free(W2_rhs); free(c1_coef); free(c2_coef);
    free(W_V1_im); free(W_B0_im); free(K1_sel_im); free(W2_rhs_im); free(c1_coef_im); free(c2_coef_im);
    free(c1_raw_re); free(c1_raw_im); free(c2_raw_re); free(c2_raw_im); free(c0_raw_re); free(c0_raw_im);
    free(bnd_th0); free(bnd_th1);
    aim_eto_mode_work_free(&wk);
    aim_eto_eigenspace_free(&eig);
    aim_eto_free_ctx(&sc);
    return rc;
}

int32_t aim_run_eto_dirac_maxwell(
    aim_ctx *ctx,
    const aim_eto_dm_config *cfg_in,
    aim_eto_dm_result *out)
{
    return aim_eto_run_dm_internal(ctx, cfg_in, 1, out);
}

enum {
    AIM_ETO_CI_MAX_XI = 6,
    AIM_ETO_CI_MAX_ETA = 5,
    AIM_ETO_CI_MAX_ORBITALS = AIM_ETO_CI_MAX_XI * AIM_ETO_CI_MAX_ETA,
    AIM_ETO_CI_MAX_PRODUCTS = AIM_ETO_CI_MAX_ORBITALS * AIM_ETO_CI_MAX_ORBITALS,
    AIM_ETO_CI_MAX_PAIRS = (AIM_ETO_CI_MAX_ORBITALS + AIM_ETO_CI_MAX_PRODUCTS) / 2
};

/* Neumann expansion of the azimuthally averaged Coulomb kernel.  The angular
 * moment includes the prolate volume Jacobian.  For degree n_eta-1 orbitals
 * its highest angular degree is 2*n_eta, including the eta^2 Jacobian term. */
static double aim_eto_legendre_q(int ell, double xi)
{
    double q0 = 0.5 * log1p(2.0 / (xi - 1.0));
    if (ell == 0)
        return q0;
    if (xi < 1.1) {
        double prev = q0, curr = xi * q0 - 1.0;
        for (int k = 1; k < ell; ++k) {
            double next = ((2 * k + 1) * xi * curr - k * prev) / (k + 1);
            prev = curr;
            curr = next;
        }
        return curr;
    }
    /* Downward recurrence for Q_k/Q_(k-1) avoids the growing P_k solution. */
    double ratio = 0.0, product = q0;
    for (int k = ell + 48; k >= 1; --k) {
        ratio = k / ((2 * k + 1) * xi - (k + 1) * ratio);
        if (k <= ell)
            product *= ratio;
    }
    return product;
}

static void aim_eto_pair_moments(double xi, double a, double zeta, int nxi, int neta, int nk, const double *X,
                                 int ell, const double *eta, const double *weight, int ne, double *moments)
{
    double radial_mo[AIM_ETO_CI_MAX_ETA][AIM_ETO_CI_MAX_ORBITALS] = {{0}};
    double y = 2.0 * zeta * (xi - 1.0);
    for (int i = 0; i < nxi; ++i) {
        double f = exp(-0.5 * y) * aim_eto_laguerre(i, 0, y);
        for (int j = 0; j < neta; ++j)
            for (int k = 0; k < nk; ++k)
                radial_mo[j][k] += f * X[(size_t)(i * neta + j) * nk + k];
    }
    memset(moments, 0, (size_t)nk * nk * sizeof(*moments));
    for (int g = 0; g < ne; ++g) {
        double phi[AIM_ETO_CI_MAX_ORBITALS] = {0};
        for (int j = 0; j < neta; ++j) {
            double p = sqrt(0.5 * (2 * j + 1)) * aim_eto_legendre_p(j, eta[g]);
            for (int k = 0; k < nk; ++k)
                phi[k] += p * radial_mo[j][k];
        }
        double w = 2 * AIM_ETO_PI * a * a * a * (xi - eta[g]) * (xi + eta[g]) * weight[g] *
                   aim_eto_legendre_p(ell, eta[g]);
        for (int p = 0; p < nk; ++p)
            for (int q = p; q < nk; ++q)
                moments[p * nk + q] += w * phi[p] * phi[q];
    }
}

/* Integrate separately over xi_1 < xi_2 and its transpose. The kernel's
 * derivative jumps across the diagonal of a rectangular quadrature grid. */
static int32_t aim_eto_assemble_eri(double a, double zeta, int nxi, int neta, int nk, const double *X,
                                    const double *xi, const double *wx, int nx, const double *eta,
                                    const double *we, int ne, double *eri)
{
    int np = nk * nk;
    int32_t seg_deg = 2 * neta + 6;
    const aim_quad_1d_opts seg_opts = {1e-12, 1e-12, 16, 6, 0, 0, NULL};
    int32_t n_seg = 0;
    double *gauss = NULL, *weight = NULL;
    int32_t rc = aim_quad_build_rule_1d(
        NULL, 0.0, 1.0, 1, aim_eto_cheb_01_probe, &seg_deg, &seg_opts, &n_seg, &gauss, &weight, NULL);
    if (rc != AIM_OK || n_seg <= 0) {
        free(gauss); free(weight);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    for (int ell = 0; ell <= 2 * neta; ++ell) {
        double integral[AIM_ETO_CI_MAX_PRODUCTS] = {0}, moments[AIM_ETO_CI_MAX_PRODUCTS];
        double previous = 1.0;
        for (int i = 0; i < nx; ++i) {
            double dx = xi[i] - previous;
            for (int32_t g = 0; g < n_seg; ++g) {
                double t = previous + dx * gauss[g];
                aim_eto_pair_moments(t, a, zeta, nxi, neta, nk, X, ell, eta, we, ne, moments);
                double w = dx * weight[g] * aim_eto_legendre_p(ell, t);
                for (int p = 0; p < np; ++p)
                    integral[p] += w * moments[p];
            }
            previous = xi[i];
            aim_eto_pair_moments(xi[i], a, zeta, nxi, neta, nk, X, ell, eta, we, ne, moments);
            double w = wx[i] * (2 * ell + 1) * aim_eto_legendre_q(ell, xi[i]) / a;
            for (int p = 0; p < nk; ++p)
                for (int q = p; q < nk; ++q) {
                    int pq = p * nk + q;
                    for (int r = 0; r < nk; ++r)
                        for (int s = r; s < nk; ++s) {
                            int rs = r * nk + s;
                            eri[(size_t)pq * np + rs] +=
                                w * (integral[pq] * moments[rs] + moments[pq] * integral[rs]);
                        }
                }
        }
    }
    free(gauss);
    free(weight);
    return AIM_OK;
}

/* For the normalized symmetric spatial wavefunction C(p,q) the one-particle
 * density at r is 2 sum_q (sum_p C(p,q) phi_p(r))^2. At focus A the angular
 * mean of both dxi/dr and deta/dr equals 1/(2a), giving the Kato derivative. */
static double aim_eto_singlet_cusp(int nxi, int neta, int nk, double a, double zeta, double Z, const double *X,
                                   const double *C, int npair)
{
    double phi[AIM_ETO_CI_MAX_ORBITALS] = {0}, dphi[AIM_ETO_CI_MAX_ORBITALS] = {0};
    for (int i = 0; i < nxi; ++i) {
        for (int j = 0; j < neta; ++j) {
            double scale = sqrt(0.5 * (2 * j + 1));
            double val = scale * aim_eto_legendre_p(j, -1.0);
            double deriv = (-zeta * (1 + 2 * i) * val + scale * aim_eto_legendre_dp(j, -1.0)) / (2 * a);
            for (int p = 0; p < nk; ++p) {
                double x = X[(size_t)(i * neta + j) * nk + p];
                phi[p] += x * val;
                dphi[p] += x * deriv;
            }
        }
    }
    double amp[AIM_ETO_CI_MAX_ORBITALS] = {0}, damp[AIM_ETO_CI_MAX_ORBITALS] = {0};
    int index = 0;
    for (int p = 0; p < nk; ++p)
        for (int q = p; q < nk; ++q) {
            double c = C[(size_t)index++ * npair];
            if (p != q) {
                c *= sqrt(0.5);
                amp[p] += c * phi[q];
                damp[p] += c * dphi[q];
            }
            amp[q] += c * phi[p];
            damp[q] += c * dphi[p];
        }
    double norm = 0.0, deriv = 0.0;
    for (int p = 0; p < nk; ++p) {
        norm += amp[p] * amp[p];
        deriv += damp[p] * amp[p];
    }
    return norm > 0 ? -deriv / (Z * norm) : NAN;
}

int32_t aim_run_eto_2e_fci(aim_ctx *ctx, double R_bohr, double Z_A, double Z_B, double e_field_z_au,
                           int32_t n_xi, int32_t n_eta, double *E0_ha_out, double *cusp_ratio_A_out)
{
    int32_t req_xi = n_xi, req_eta = n_eta;
    if (req_xi == 0 && aim_eto_ctx_i32(ctx, "eto.n_xi", &req_xi) != AIM_OK) return AIM_ERR_RANGE;
    if (req_eta == 0 && aim_eto_ctx_i32(ctx, "eto.n_eta", &req_eta) != AIM_OK) return AIM_ERR_RANGE;
    if (!E0_ha_out || !isfinite(R_bohr) || R_bohr <= 0.0 || !isfinite(Z_A) || Z_A < 0.0 || !isfinite(Z_B) ||
        Z_B < 0.0 || (Z_A == 0.0 && Z_B == 0.0) || !isfinite(e_field_z_au) ||
        req_xi < 0 || req_eta < 0 || req_xi > AIM_ETO_CI_MAX_XI ||
        req_eta > AIM_ETO_CI_MAX_ETA)
        return AIM_ERR_ARG;
    int32_t nxi = req_xi ? req_xi : 5;
    int32_t neta = req_eta ? req_eta : 4;
    int32_t nb = nxi * neta;
    double a = 0.5 * R_bohr;
    double zeta = 1.45 * a * (0.5 * (Z_A + Z_B));
    if (!isfinite(zeta) || zeta <= 0.0)
        return AIM_ERR_RANGE;
    int32_t nx = 0, ne = 0;
    double *xi_q = NULL, *w_xi = NULL, *eta_q = NULL, *w_eta = NULL;
    /* t=sqrt(2*zeta*(xi-1)) resolves the logarithmic endpoint of Q_l.
     * Exponential tails beyond t^2 = 100 are negligible through n_xi=6. */
    int32_t t_deg = 2 * nxi + 4;
    const aim_quad_1d_opts t_opts = {1e-12, 1e-12, 64, 8, 1, 0, NULL};
    int32_t rc = aim_quad_build_rule_1d(
        ctx, 0.0, 10.0, 1, aim_eto_t_probe, &t_deg, &t_opts, &nx, &xi_q, &w_xi, NULL);
    if (rc != AIM_OK || nx <= 0) {
        free(xi_q); free(w_xi);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    for (int32_t i = 0; i < nx; ++i) {
        double t = xi_q[i];
        w_xi[i] *= t / zeta;
        xi_q[i] = 1.0 + 0.5 * t * t / zeta;
        if (!isfinite(xi_q[i]) || xi_q[i] <= 1.0) {
            free(xi_q); free(w_xi);
            return AIM_ERR_RANGE;
        }
    }
    int32_t eta_deg = 2 * neta + 6;
    const aim_quad_1d_opts eta_opts = {1e-12, 1e-12, 32, 6, 0, 0, NULL};
    rc = aim_quad_build_rule_1d(
        ctx, -1.0, 1.0, 1, aim_eto_cheb_m11_probe, &eta_deg, &eta_opts, &ne, &eta_q, &w_eta, NULL);
    if (rc != AIM_OK || ne <= 0) {
        free(xi_q); free(w_xi); free(eta_q); free(w_eta);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    size_t npts = (size_t)nx * (size_t)ne;
    size_t nb_size = (size_t)nb;
    if (npts > (size_t)INT32_MAX || nb_size == 0 || npts > SIZE_MAX / nb_size ||
        npts * nb_size > SIZE_MAX / sizeof(double) ||
        nb_size > SIZE_MAX / nb_size || nb_size * nb_size > SIZE_MAX / sizeof(double)) {
        free(xi_q); free(w_xi); free(eta_q); free(w_eta);
        return AIM_ERR_RANGE;
    }
    size_t n_sample_basis = npts * nb_size, n_basis_sq = nb_size * nb_size;
    double *b_val = (double *)calloc(n_sample_basis, sizeof(double));
    double *b_dxi = (double *)calloc(n_sample_basis, sizeof(double));
    double *b_det = (double *)calloc(n_sample_basis, sizeof(double));
    double *b_weighted = (double *)calloc(n_sample_basis, sizeof(double));
    double *S = (double *)calloc(n_basis_sq, sizeof(double));
    double *H1 = (double *)calloc(n_basis_sq, sizeof(double));
    double *ev = (double *)calloc((size_t)nb, sizeof(double));
    double *V = (double *)calloc(n_basis_sq, sizeof(double));
    if (!b_val || !b_dxi || !b_det || !b_weighted || !S || !H1 || !ev || !V) {
        free(b_val);
        free(b_dxi);
        free(b_det);
        free(b_weighted);
        free(S);
        free(H1);
        free(ev);
        free(V);
        free(xi_q); free(w_xi); free(eta_q); free(w_eta);
        return AIM_ERR_NOMEM;
    }

    for (int ix = 0; ix < nx; ++ix) {
        double xi = xi_q[ix];
        double u = xi - 1.0, ex = exp(-zeta * u), y = 2.0 * zeta * u;
        double fx[8], dfx[8];
        for (int p = 0; p < nxi; ++p) {
            double lp = aim_eto_laguerre(p, 0.0, y);
            double dlp = (p == 0) ? 0.0 : (-2.0 * zeta * aim_eto_laguerre(p - 1, 1.0, y));
            fx[p] = lp * ex;
            dfx[p] = (-zeta * lp + dlp) * ex;
        }
        for (int ie = 0; ie < ne; ++ie) {
            double eta = eta_q[ie];
            double ge[8], dge[8];
            for (int q = 0; q < neta; ++q) {
                double nrm = sqrt(0.5 * (2.0 * (double)q + 1.0));
                ge[q] = nrm * aim_eto_legendre_p(q, eta);
                dge[q] = nrm * aim_eto_legendre_dp(q, eta);
            }
            size_t pt = (size_t)ix * (size_t)ne + (size_t)ie;
            for (int p = 0; p < nxi; ++p) {
                for (int q = 0; q < neta; ++q) {
                    int idx = p * neta + q;
                    b_val[pt * (size_t)nb + (size_t)idx] = fx[p] * ge[q];
                    b_dxi[pt * (size_t)nb + (size_t)idx] = dfx[p] * ge[q];
                    b_det[pt * (size_t)nb + (size_t)idx] = fx[p] * dge[q];
                }
            }
        }
    }

    /* Assemble each quadrature form as B^T W B. Samples are rows, basis
     * functions are columns, and the weights include the prolate Jacobian.
     * This preserves the original kinetic, nuclear, field, and overlap terms
     * while exposing the dense contractions to tuned BLAS providers. */
    rc = AIM_OK;
    for (int ix = 0; ix < nx; ++ix) {
        double xi = xi_q[ix], wx = w_xi[ix];
        for (int ie = 0; ie < ne; ++ie) {
            double eta = eta_q[ie], we = w_eta[ie];
            double w2 = 2.0 * AIM_ETO_PI * wx * we;
            double dV = (a * a * a) * (xi * xi - eta * eta) * w2;
            size_t pt = (size_t)ix * (size_t)ne + (size_t)ie;
            size_t row = pt * nb_size;
            for (int j = 0; j < nb; ++j) {
                b_weighted[row + (size_t)j] = dV * b_val[row + (size_t)j];
            }
        }
    }
    rc = aim_dgemm(1, 0, nb, nb, (int32_t)npts, 1.0, b_val, b_weighted, 0.0, S);
    if (rc == AIM_OK) {
        for (int ix = 0; ix < nx; ++ix) {
            double xi = xi_q[ix], wx = w_xi[ix];
            for (int ie = 0; ie < ne; ++ie) {
                double eta = eta_q[ie], we = w_eta[ie];
                double w2 = 2.0 * AIM_ETO_PI * wx * we;
                double dV = (a * a * a) * (xi * xi - eta * eta) * w2;
                double v_ne = -(0.25 * R_bohr * R_bohr) *
                              ((Z_A + Z_B) * xi - (Z_A - Z_B) * eta) * w2;
                double z = a * xi * eta;
                size_t row = ((size_t)ix * (size_t)ne + (size_t)ie) * nb_size;
                double weight = v_ne + dV * e_field_z_au * z;
                for (int j = 0; j < nb; ++j)
                    b_weighted[row + (size_t)j] = weight * b_val[row + (size_t)j];
            }
        }
        rc = aim_dgemm(1, 0, nb, nb, (int32_t)npts, 1.0, b_val, b_weighted, 0.0, H1);
    }
    if (rc == AIM_OK) {
        for (int ix = 0; ix < nx; ++ix) {
            double xi = xi_q[ix], wx = w_xi[ix];
            for (int ie = 0; ie < ne; ++ie) {
                double w2 = 2.0 * AIM_ETO_PI * wx * w_eta[ie];
                double weight = 0.25 * R_bohr * w2 * (xi * xi - 1.0);
                size_t row = ((size_t)ix * (size_t)ne + (size_t)ie) * nb_size;
                for (int j = 0; j < nb; ++j)
                    b_weighted[row + (size_t)j] = weight * b_dxi[row + (size_t)j];
            }
        }
        rc = aim_dgemm(1, 0, nb, nb, (int32_t)npts, 1.0, b_dxi, b_weighted, 1.0, H1);
    }
    if (rc == AIM_OK) {
        for (int ix = 0; ix < nx; ++ix) {
            double wx = w_xi[ix];
            for (int ie = 0; ie < ne; ++ie) {
                double eta = eta_q[ie], w2 = 2.0 * AIM_ETO_PI * wx * w_eta[ie];
                double weight = 0.25 * R_bohr * w2 * (1.0 - eta * eta);
                size_t row = ((size_t)ix * (size_t)ne + (size_t)ie) * nb_size;
                for (int j = 0; j < nb; ++j)
                    b_weighted[row + (size_t)j] = weight * b_det[row + (size_t)j];
            }
        }
        rc = aim_dgemm(1, 0, nb, nb, (int32_t)npts, 1.0, b_det, b_weighted, 1.0, H1);
    }
    if (rc != AIM_OK) {
        free(b_val); free(b_dxi); free(b_det); free(b_weighted);
        free(S); free(H1); free(ev); free(V);
        free(xi_q); free(w_xi); free(eta_q); free(w_eta);
        return rc;
    }
    /* BLAS may accumulate the two triangles in a different order. Average
     * the pair before mirroring so the eigensolver receives a symmetric form. */
    for (int i = 0; i < nb; ++i) {
        for (int j = i + 1; j < nb; ++j) {
            size_t ij = (size_t)i * nb_size + (size_t)j;
            size_t ji = (size_t)j * nb_size + (size_t)i;
            double s = 0.5 * S[ij] + 0.5 * S[ji];
            double h = 0.5 * H1[ij] + 0.5 * H1[ji];
            S[ij] = S[ji] = s;
            H1[ij] = H1[ji] = h;
        }
    }

    free(b_weighted);
    for (size_t i = 0; i < n_basis_sq; ++i) {
        if (!isfinite(S[i]) || !isfinite(H1[i])) {
            free(b_val);
            free(b_dxi);
            free(b_det);
            free(S);
            free(H1);
            free(ev);
            free(V);
            free(xi_q); free(w_xi); free(eta_q); free(w_eta);
            return AIM_ERR_RANGE;
        }
    }
    rc = aim_dsyev(nb, S, ev, V);
    if (rc != AIM_OK) {
        free(b_val);
        free(b_dxi);
        free(b_det);
        free(S);
        free(H1);
        free(ev);
        free(V);
        free(xi_q); free(w_xi); free(eta_q); free(w_eta);
        return rc;
    }
    double smax = ev[nb - 1];
    int32_t nk = 0;
    for (int k = 0; k < nb; ++k)
        if (ev[k] > 1e-10 * smax)
            ++nk;
    if (!nk || !isfinite(smax)) {
        free(b_val);
        free(b_dxi);
        free(b_det);
        free(S);
        free(H1);
        free(ev);
        free(V);
        free(xi_q); free(w_xi); free(eta_q); free(w_eta);
        return AIM_ERR_CONVERGE;
    }
    double *X = (double *)calloc((size_t)nb * (size_t)nk, sizeof(double));
    double *h_mo = (double *)calloc((size_t)nk * (size_t)nk, sizeof(double));
    if (!X || !h_mo) {
        free(b_val);
        free(b_dxi);
        free(b_det);
        free(S);
        free(H1);
        free(ev);
        free(V);
        free(X);
        free(h_mo);
        free(xi_q); free(w_xi); free(eta_q); free(w_eta);
        return AIM_ERR_NOMEM;
    }
    for (int k = 0, c = 0; k < nb; ++k) {
        if (ev[k] <= 1e-10 * smax)
            continue;
        double inv = 1.0 / sqrt(ev[k]);
        for (int i = 0; i < nb; ++i)
            X[(size_t)i * (size_t)nk + (size_t)c] = V[(size_t)i * (size_t)nb + (size_t)k] * inv;
        ++c;
    }
    rc = aim_dgemm(0, 0, nb, nk, nb, 1.0, H1, X, 0.0, S);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nk, nk, nb, 1.0, X, S, 0.0, h_mo);
    if (rc != AIM_OK) {
        free(b_val); free(b_dxi); free(b_det); free(S); free(H1); free(ev); free(V); free(X); free(h_mo);
        free(xi_q); free(w_xi); free(eta_q); free(w_eta);
        return rc;
    }
    /* H1 is symmetric; retain one triangle exactly as the prior contraction did. */
    for (int p = 0; p < nk; ++p)
        for (int q = p + 1; q < nk; ++q)
            h_mo[(size_t)q * (size_t)nk + (size_t)p] = h_mo[(size_t)p * (size_t)nk + (size_t)q];
    size_t np = (size_t)nk * nk;
    double *eri = (double *)calloc(np * np, sizeof(*eri));
    if (!eri) {
        free(b_val);
        free(b_dxi);
        free(b_det);
        free(S);
        free(H1);
        free(ev);
        free(V);
        free(X);
        free(h_mo);
        free(xi_q); free(w_xi); free(eta_q); free(w_eta);
        return AIM_ERR_NOMEM;
    }
    rc = aim_eto_assemble_eri(a, zeta, nxi, neta, nk, X, xi_q, w_xi, nx, eta_q, w_eta, ne, eri);
    free(xi_q); free(w_xi); free(eta_q); free(w_eta);
    if (rc != AIM_OK) {
        free(b_val); free(b_dxi); free(b_det); free(S); free(H1); free(ev); free(V); free(X); free(h_mo); free(eri);
        return rc;
    }
    /* Symmetrize chemists' (pq|rs) */
    for (int p = 0; p < nk; ++p) {
        for (int q = p; q < nk; ++q) {
            for (int r = 0; r < nk; ++r) {
                for (int s = r; s < nk; ++s) {
                    double v = eri[(size_t)(p * nk + q) * np + (size_t)(r * nk + s)];
                    eri[(size_t)(q * nk + p) * np + (size_t)(r * nk + s)] = v;
                    eri[(size_t)(p * nk + q) * np + (size_t)(s * nk + r)] = v;
                    eri[(size_t)(q * nk + p) * np + (size_t)(s * nk + r)] = v;
                }
            }
        }
    }

    /* Normalized singlet spatial pairs (ij + ji)/sqrt(2*(1+delta_ij)). */
    int32_t npair = nk * (nk + 1) / 2;
    double *H_fci = (double *)calloc((size_t)npair * (size_t)npair, sizeof(double));
    double *E_fci = (double *)calloc((size_t)npair, sizeof(double));
    double *C_fci = (double *)calloc((size_t)npair * (size_t)npair, sizeof(double));
    if (H_fci && E_fci && C_fci) {
        int pi[AIM_ETO_CI_MAX_PAIRS], pj[AIM_ETO_CI_MAX_PAIRS];
        int pid = 0;
        for (int i = 0; i < nk; ++i) {
            for (int j = i; j < nk; ++j) {
                pi[pid] = i;
                pj[pid] = j;
                ++pid;
            }
        }
        for (int A = 0; A < npair; ++A) {
            int i = pi[A], j = pj[A];
            double na = (i == j) ? 0.5 : sqrt(0.5);
            for (int B = A; B < npair; ++B) {
                int k = pi[B], l = pj[B];
                double nb_f = (k == l) ? 0.5 : sqrt(0.5);
                double h1e = 0.0;
                if (i == k)
                    h1e += h_mo[(size_t)j * (size_t)nk + (size_t)l];
                if (i == l)
                    h1e += h_mo[(size_t)j * (size_t)nk + (size_t)k];
                if (j == k)
                    h1e += h_mo[(size_t)i * (size_t)nk + (size_t)l];
                if (j == l)
                    h1e += h_mo[(size_t)i * (size_t)nk + (size_t)k];
                double g12 = eri[(size_t)(i * nk + k) * np + (size_t)(j * nk + l)] +
                             eri[(size_t)(i * nk + l) * np + (size_t)(j * nk + k)];
                double val = 2.0 * na * nb_f * (h1e + g12);
                H_fci[(size_t)A * (size_t)npair + (size_t)B] = H_fci[(size_t)B * (size_t)npair + (size_t)A] =
                    val;
            }
        }
        for (int i = 0; i < npair * npair; ++i) {
            if (!isfinite(H_fci[i])) {
                rc = AIM_ERR_RANGE;
                break;
            }
        }
        if (rc == AIM_OK)
            rc = aim_dsyev(npair, H_fci, E_fci, C_fci);
        if (rc == AIM_OK) {
            /* Nuclear dipole energy in the same midpoint frame as +F*z. */
            *E0_ha_out = E_fci[0] + Z_A * Z_B / R_bohr + (Z_A - Z_B) * a * e_field_z_au;
            if (!isfinite(*E0_ha_out))
                rc = AIM_ERR_RANGE;
            if (cusp_ratio_A_out)
                *cusp_ratio_A_out = Z_A > 0.0
                    ? aim_eto_singlet_cusp(nxi, neta, nk, a, zeta, Z_A, X, C_fci, npair) : NAN;
        }
    } else {
        rc = AIM_ERR_NOMEM;
    }

    free(H_fci);
    free(E_fci);
    free(C_fci);
    free(b_val);
    free(b_dxi);
    free(b_det);
    free(S);
    free(H1);
    free(ev);
    free(V);
    free(X);
    free(h_mo);
    free(eri);
    return rc;
}

/* Evaluate Chebyshev expansion and its first three derivatives wrt x in [-1, 1]
 * on N_CGL = N + 1 Chebyshev-Gauss-Lobatto nodes x_m = cos(m * pi / N). */
static void aim_eto_cheb_fit(int n_nodes, const double *vals, double *coeffs_out)
{
    int N = n_nodes - 1;
    for (int k = 0; k <= N; ++k) {
        double ck = (k == 0 || k == N) ? 2.0 : 1.0;
        double sum = 0.0;
        for (int m = 0; m <= N; ++m) {
            double cm = (m == 0 || m == N) ? 2.0 : 1.0;
            sum += vals[m] * cos(AIM_ETO_PI * (double)k * (double)m / (double)N) / cm;
        }
        coeffs_out[k] = (2.0 / (ck * (double)N)) * sum;
    }
}

static void aim_eto_cheb_eval3(int n_nodes, const double *c, double x,
                               double *f0, double *f1, double *f2, double *f3)
{
    double T0 = 1.0, T1 = x;
    double D0 = 0.0, D1 = 1.0;
    double S0 = 0.0, S1 = 0.0;
    double Q0 = 0.0, Q1 = 0.0;
    double r0 = c[0] + c[1] * x, r1 = c[1], r2 = 0.0, r3 = 0.0;
    for (int n = 2; n < n_nodes; ++n) {
        double Tn = 2.0 * x * T1 - T0;
        double Dn = 2.0 * T1 + 2.0 * x * D1 - D0;
        double Sn = 4.0 * D1 + 2.0 * x * S1 - S0;
        double Qn = 6.0 * S1 + 2.0 * x * Q1 - Q0;
        r0 += c[n] * Tn;
        r1 += c[n] * Dn;
        r2 += c[n] * Sn;
        r3 += c[n] * Qn;
        T0 = T1; T1 = Tn;
        D0 = D1; D1 = Dn;
        S0 = S1; S1 = Sn;
        Q0 = Q1; Q1 = Qn;
    }
    if (f0) *f0 = r0;
    if (f1) *f1 = r1;
    if (f2) *f2 = r2;
    if (f3) *f3 = r3;
}

static void aim_eto_vib_average(int n_nodes, const double *vals, double center, double half,
                                double r_eq, double mean_shift, double variance,
                                double *clamped, double *averaged)
{
    double c[9] = {0.0};
    aim_eto_cheb_fit(n_nodes, vals, c);
    double x_eq = (r_eq - center) / half;
    double v0 = 0.0, v1 = 0.0, v2 = 0.0;
    aim_eto_cheb_eval3(n_nodes, c, x_eq, &v0, &v1, &v2, NULL);
    double slope = v1 / half;
    double curve = v2 / (half * half);
    *clamped = v0;
    *averaged = v0 + slope * mean_shift + 0.5 * curve * variance;
}

static int32_t aim_eto_vib_spectral_comparator(
    const double energy[7], const double axial[7], const double transverse[7],
    const double shield_A[7], const double shield_B[7], double center, double half,
    double R_eq, double mu, aim_eto_vib_result *out)
{
    if (!energy || !axial || !transverse || !shield_A || !shield_B || !out ||
        !(half > 0.0) || !(mu > 0.0)) return AIM_ERR_ARG;
    double ec[7];
    aim_eto_cheb_fit(7, energy, ec);
    const double x_eq = (R_eq - center) / half;
    if (!isfinite(x_eq) || fabs(x_eq) > 1.0) return AIM_ERR_CONVERGE;
    double e2 = 0.0, e3 = 0.0;
    aim_eto_cheb_eval3(7, ec, x_eq, NULL, NULL, &e2, &e3);
    const double k2 = e2 / (half * half);
    const double k3 = e3 / (half * half * half);
    if (!(k2 > 0.0) || !isfinite(k3)) return AIM_ERR_CONVERGE;
    const double omega = sqrt(k2 / mu);
    const double variance = 0.5 / (mu * omega);
    const double shift = -0.5 * k3 * variance / k2;
    if (!isfinite(omega) || !isfinite(variance) || !isfinite(shift)) return AIM_ERR_RANGE;

    out->omega_vib_au = omega;
    out->zpe_ha = 0.5 * omega;
    double comparator_clamped = 0.0;
    aim_eto_vib_average(7, axial, center, half, R_eq, shift, variance, &comparator_clamped, &out->alpha_par_v0);
    aim_eto_vib_average(7, transverse, center, half, R_eq, shift, variance, &comparator_clamped, &out->alpha_perp_v0);
    aim_eto_vib_average(7, shield_A, center, half, R_eq, shift, variance, &comparator_clamped, &out->sigma_A_v0_ppm);
    aim_eto_vib_average(7, shield_B, center, half, R_eq, shift, variance, &comparator_clamped, &out->sigma_B_v0_ppm);
    return AIM_OK;
}

/* The equilibrium, energy jets, and axial alpha_RR path below use stationary
 * analytic response of the clamped generalized eigenproblem. The finite R fit
 * retained here remains the comparator for harmonic/cubic and v=0 response
 * outputs; those replacements and the magnetic-current R² path remain pending
 * independent numerical qualification. */
static int32_t aim_eto_vib_analytic_equilibrium(
    aim_ctx *ctx, const aim_eto_dm_config *cfg, double *R_eq_out);
static int32_t aim_eto_vib_energy_jets_at(
    aim_ctx *ctx, const aim_eto_dm_config *cfg, double R,
    double *E2_total_out, double *E3_total_out);
static int32_t aim_eto_vib_axial_mixed_jet_at(
    aim_ctx *ctx, const aim_eto_dm_config *cfg, double R,
    double *E_RRFF_out, double *alpha_axial_out);

int32_t aim_eval_eto_vibrational_isotope(aim_ctx *ctx, double mass_A_me, double mass_B_me, double c_au,
                                         int32_t finite_nucleus, aim_eto_vib_result *out)
{
    if (!out || !isfinite(mass_A_me) || !isfinite(mass_B_me) || isnan(c_au))
        return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    double mA = mass_A_me > 0.0 ? mass_A_me : AIM_M_PROTON_AU;
    double mB = mass_B_me > 0.0 ? mass_B_me : AIM_M_PROTON_AU;
    double mu = 1.0 / (1.0 / mA + 1.0 / mB);
    enum { N_VIB = 7 };
    const double center = 2.0, half = 0.20;
    aim_eto_dm_config base_cfg;
    aim_eto_dm_config_default(&base_cfg);
    base_cfg.mass_A_me = mA;
    base_cfg.mass_B_me = mB;
    base_cfg.c_au = c_au;
    base_cfg.finite_nucleus = finite_nucleus;
    base_cfg.clamped_bo = 1;
    base_cfg.m_max = 0;
    double R_eq = 0.0;
    int32_t rc = aim_eto_vib_analytic_equilibrium(ctx, &base_cfg, &R_eq);
    if (rc != AIM_OK) return rc;

    double energy[N_VIB], axial[N_VIB], transverse[N_VIB], shield_A[N_VIB], shield_B[N_VIB];
    for (int m = 0; m < N_VIB; ++m) {
        double x = cos(AIM_ETO_PI * (double)m / (double)(N_VIB - 1));
        aim_eto_dm_config cfg;
        aim_eto_dm_config_default(&cfg);
        cfg.R_bohr = center + half * x;
        cfg.mass_A_me = mA;
        cfg.mass_B_me = mB;
        cfg.c_au = c_au;
        cfg.finite_nucleus = finite_nucleus;
        cfg.clamped_bo = 1;
        cfg.m_max = 1;
        aim_eto_dm_result zero;
        rc = aim_eto_run_dm_internal(ctx, &cfg, 1, &zero);
        if (rc != AIM_OK) return rc;
        energy[m] = zero.E_total_ha;
        shield_A[m] = zero.sigma_iso_A_ppm;
        shield_B[m] = zero.sigma_iso_B_ppm;

        aim_eto_stark_result sr;
        rc = aim_eto_eval_stark_response(ctx, &cfg, 2, &sr);
        if (rc != AIM_OK) return rc;
        axial[m] = sr.alpha_au;

        rc = aim_eto_eval_stark_response(ctx, &cfg, 0, &sr);
        if (rc != AIM_OK) return rc;
        transverse[m] = sr.alpha_au;
    }

    aim_eto_dm_config eq_cfg = base_cfg;
    eq_cfg.R_bohr = R_eq;
    double E2_total = 0.0, E3_total = 0.0;
    rc = aim_eto_vib_energy_jets_at(ctx, &base_cfg, R_eq, &E2_total, &E3_total);
    if (rc != AIM_OK) return rc;
    eq_cfg.m_max = 1;
    aim_eto_dm_result zero_eq;
    rc = aim_eto_run_dm_internal(ctx, &eq_cfg, 1, &zero_eq);
    if (rc != AIM_OK) return rc;
    aim_eto_stark_result stark_eq;
    rc = aim_eto_eval_stark_response(ctx, &eq_cfg, 2, &stark_eq);
    if (rc != AIM_OK) return rc;
    const double alpha_par_bo = stark_eq.alpha_au;
    double E_RRFF = 0.0, alpha_axial_jet = 0.0;
    rc = aim_eto_vib_axial_mixed_jet_at(
        ctx, &base_cfg, R_eq, &E_RRFF, &alpha_axial_jet);
    if (rc != AIM_OK) return rc;
    if (!isfinite(alpha_axial_jet) || !isfinite(alpha_par_bo) ||
        fabs(alpha_axial_jet - alpha_par_bo) > 2e-6 * (1.0 + fabs(alpha_par_bo)))
        return AIM_ERR_PRECISION;
    rc = aim_eto_eval_stark_response(ctx, &eq_cfg, 0, &stark_eq);
    if (rc != AIM_OK) return rc;

    out->R_eq_bohr = R_eq;
    out->alpha_par_bo = alpha_par_bo;
    out->alpha_perp_bo = stark_eq.alpha_au;
    out->sigma_A_bo_ppm = zero_eq.sigma_iso_A_ppm;
    out->sigma_B_bo_ppm = zero_eq.sigma_iso_B_ppm;
    out->d2E_dR2_ha_bohr2 = E2_total;
    out->d3E_dR3_ha_bohr3 = E3_total;
    out->d2alpha_par_dR2_au_bohr2 = -E_RRFF;
    rc = aim_eto_vib_spectral_comparator(energy, axial, transverse, shield_A, shield_B,
                                         center, half, R_eq, mu, out);
    if (rc != AIM_OK) return rc;
    out->E_v0_ha = zero_eq.E_total_ha + out->zpe_ha;
    return AIM_OK;
}

/* Body-fixed J=0 projection on the two lowest axial electronic channels.
 * At zero field the real sigma orbital has a fixed spin-up upper component.
 * Its lower Pauli pair is -i sigma.grad times the balance factor. Real
 * scalar products of such spinors are ordinary scalar/vector dot products. */
enum { AIM_ETO_COEFS = AIM_ETO_MAX_XI * AIM_ETO_MAX_ETA };
typedef struct aim_eto_rknot {
    double R, Eg, Eu;
    double dE_elec_dR[2];
    double Te[2], Ve[2], z_diag[2], dboc[2], small_frac[2];
    double Te_gu, Ve_gu, small_gu;
    double z_gu, p_gu, w_gu_sym;
    double ap_rest, at_tot, sigA, sigB;
    double inv_radius[2][3]; /* nuclear center, gg/gu/uu channel product */
    double coeff[2][AIM_ETO_COEFS];
    double dcoeff_dR[2][AIM_ETO_COEFS];
} aim_eto_rknot;

static double aim_joint_dot(const double a[4], const double b[4])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
}

static double aim_eto_zeta_dR(const aim_eto_state_ctx *sc)
{
    if (sc->cfg.zeta_scale > 0.0) return 0.0;
    if (sc->cfg.Z_B <= 0.0) return 0.5 * sc->cfg.Z_A;
    double za = fmax(sc->cfg.Z_A, sc->cfg.Z_B);
    double zb = fmin(sc->cfg.Z_A, sc->cfg.Z_B);
    double s = za + zb;
    return 0.5 * (za + zb * (1.0 - 0.5 * s * sc->a) * exp(-0.5 * s * sc->a));
}

static void aim_eto_nuc_pot_jet(
    const aim_eto_state_ctx *sc, double x, double z, double a, aim_eto_j2 *V_j, double *dV_dR_ut)
{
    double rA = hypot(x, z + a), rB = hypot(x, z - a);
    double v = aim_eto_eval_nuc_pot(sc, x, 0.0, z, rA, rB);
    if (V_j) {
        *V_j = aim_eto_j2_const(v);
    }
    if (dV_dR_ut) {
        if (!sc->cfg.finite_nucleus) {
            *dV_dR_ut = -v / sc->R;
        } else {
            double dv = 0.0;
            double charges[2] = {sc->cfg.Z_A, sc->cfg.Z_B};
            double radii[2] = {rA, rB};
            double rms[2] = {sc->r_rms_A, sc->r_rms_B};
            for (int c = 0; c < 2; ++c) {
                if (!(charges[c] > 0.0)) continue;
                double rc = radii[c];
                if (rms[c] > 0.0) {
                    double rt = sqrt(1.5) / rms[c];
                    double xr = rt * rc;
                    if (xr < 1e-6) {
                        double fac = (2.0 * rt / sqrt(AIM_ETO_PI)) * (-2.0 * xr * xr / 3.0);
                        dv -= charges[c] * fac / sc->R;
                    } else {
                        double df = (2.0 * rt / sqrt(AIM_ETO_PI)) * exp(-xr * xr) - erf(xr) / rc;
                        dv -= charges[c] * df / sc->R;
                    }
                } else {
                    dv -= charges[c] * (-1.0 / ((rc > 1e-13) ? rc : 1e-13)) / sc->R;
                }
            }
            *dV_dR_ut = dv;
        }
    }
}

/* Values and exact analytic derivatives at cylindrical coordinates (x, 0, z); x may be signed. */
static void aim_joint_point_jet(
    const aim_eto_state_ctx *sc, const aim_eto_rknot *k, double x, double z, int need_derivs,
    double v[2][4], double grad[2][2],
    double dx_out[2][4], double dy_out[2][4], double dz_out[2][4], double dr_out[2][4])
{
    double ax = fabs(x), sx = (x < 0.0) ? -1.0 : 1.0;
    double u, th, phi;
    aim_eto_xyz_to_uthphi(sc->a, ax, 0.0, z, &u, &th, &phi);
    double cu = cosh(u), su = sinh(u), ct = cos(th), st = sin(th);
    double dn = sc->a * (cu * cu - ct * ct);
    double cu_st = cu * st, su_ct = su * ct;
    double rA = sc->a * (cu + ct), rB = sc->a * (cu - ct);
    double V = aim_eto_eval_nuc_pot(sc, x, 0.0, z, rA, rB);

    size_t n2d = (size_t)(sc->m_max + 1) * (size_t)sc->n_xi * (size_t)sc->n_eta;
    double local_rad[AIM_ETO_MAX_XI][4];
    double local_rad_dz[AIM_ETO_MAX_XI][2];
    double local_ang[AIM_ETO_MAX_ETA][4];
    if (n2d > (size_t)(AIM_ETO_MAX_XI * AIM_ETO_MAX_ETA)) return;

    double y_rad = 2.0 * sc->zeta * (cu - 1.0), ex = exp(-0.5 * y_rad);
    for (int p = 0; p < sc->n_xi; ++p) {
        double l0 = aim_eto_laguerre(p, 0.0, y_rad);
        double l1 = (p >= 1) ? -aim_eto_laguerre(p - 1, 1.0, y_rad) : 0.0;
        double l2 = (p >= 2) ?  aim_eto_laguerre(p - 2, 2.0, y_rad) : 0.0;
        double Fy0 = ex * l0;
        double Fy1 = ex * (-0.5 * l0 + l1);
        double Fy2 = ex * (0.25 * l0 - l1 + l2);
        double Fy3 = 0.0;
        if (need_derivs) {
            double l3 = (p >= 3) ? -aim_eto_laguerre(p - 3, 3.0, y_rad) : 0.0;
            Fy3 = ex * (-0.125 * l0 + 0.75 * l1 - 1.5 * l2 + l3);
        }
        const double y_jet[4] = {y_rad, 2.0 * sc->zeta * su, 2.0 * sc->zeta * cu, 2.0 * sc->zeta * su};
        const double Fy[4] = {Fy0, Fy1, Fy2, Fy3};
        aim_eto_jet1d_compose(Fy, y_jet, local_rad[p]);
        local_rad_dz[p][0] = 2.0 * (cu - 1.0) * Fy1;
        local_rad_dz[p][1] = 2.0 * su * (Fy1 + y_rad * Fy2);
        /* d/du of rad_dz0 wrt u not needed; instead notice dtheta of g_dz0 is zero, while du is local_rad_dz[p][1]! */
    }
    aim_eto_prolate_angular_jet3(sc->n_eta, 0, th, local_ang);

    const aim_eto_j2 cu_j = {{cu, su, 0.0, cu, 0.0, 0.0}};
    const aim_eto_j2 su_j = {{su, cu, 0.0, su, 0.0, 0.0}};
    const aim_eto_j2 ct_j = {{ct, 0.0, -st, 0.0, 0.0, -ct}};
    const aim_eto_j2 st_j = {{st, 0.0,  ct, 0.0, 0.0, -st}};
    const aim_eto_j2 cu_st_j = aim_eto_j2_mul(cu_j, st_j);
    const aim_eto_j2 su_ct_j = aim_eto_j2_mul(su_j, ct_j);
    const aim_eto_j2 inv_D_j = (dn > 1e-18)
        ? aim_eto_j2_inv(aim_eto_j2_scale(sc->a, aim_eto_j2_sub(
              aim_eto_j2_mul(cu_j, cu_j), aim_eto_j2_mul(ct_j, ct_j))))
        : aim_eto_j2_const(0.0);

    aim_eto_j2 V_j = aim_eto_j2_const(V);
    double dV_dR_ut = 0.0;
    if (need_derivs) {
        const aim_eto_j2 rA_j = aim_eto_j2_scale(sc->a, aim_eto_j2_add(cu_j, ct_j));
        const aim_eto_j2 rB_j = aim_eto_j2_scale(sc->a, aim_eto_j2_sub(cu_j, ct_j));
        V_j = aim_eto_j2_add(
            aim_eto_j2_nuc_term(sc->cfg.Z_A, sc->cfg.finite_nucleus, sc->r_rms_A, rA_j),
            aim_eto_j2_nuc_term(sc->cfg.Z_B, sc->cfg.finite_nucleus, sc->r_rms_B, rB_j));
        aim_eto_nuc_pot_jet(sc, ax, z, sc->a, NULL, &dV_dR_ut);
    }
    double Vx_abs = (dn > 1e-18) ? (cu_st * V_j.v[1] + su_ct * V_j.v[2]) / dn : 0.0;
    double Vz_pt = (dn > 1e-18) ? (su_ct * V_j.v[1] - cu_st * V_j.v[2]) / dn : 0.0;
    double dV_dR_xz = dV_dR_ut - (ax * Vx_abs + z * Vz_pt) / sc->R;
    double dz_dR = aim_eto_zeta_dR(sc);
    double norm = 1.0 / sqrt(2.0 * AIM_ETO_PI);

    for (int ch = 0; ch < 2; ++ch) {
        aim_eto_j2 p0_j = aim_eto_j2_const(0.0);
        double dR_ut = 0.0, dRu_ut = 0.0, dRt_ut = 0.0;
        for (int p = 0; p < sc->n_xi; ++p) {
            for (int q = 0; q < sc->n_eta; ++q) {
                int j = p * sc->n_eta + q;
                double a0 = k->coeff[ch][j];
                aim_eto_j2 g_j = {{
                    local_rad[p][0] * local_ang[q][0],
                    local_rad[p][1] * local_ang[q][0],
                    local_rad[p][0] * local_ang[q][1],
                    local_rad[p][2] * local_ang[q][0],
                    local_rad[p][1] * local_ang[q][1],
                    local_rad[p][0] * local_ang[q][2]
                }};
                p0_j = aim_eto_j2_add(p0_j, aim_eto_j2_scale(norm * a0, g_j));
                if (need_derivs) {
                    double da = k->dcoeff_dR[ch][j];
                    double r_dR = a0 * dz_dR * local_rad_dz[p][0] + da * local_rad[p][0];
                    double ru_dR = a0 * dz_dR * local_rad_dz[p][1] + da * local_rad[p][1];
                    dR_ut += norm * r_dR * local_ang[q][0];
                    dRu_ut += norm * ru_dR * local_ang[q][0];
                    dRt_ut += norm * r_dR * local_ang[q][1];
                }
            }
        }
        const aim_eto_j2 pu_j = {{p0_j.v[1], p0_j.v[3], p0_j.v[4], 0.0, 0.0, 0.0}};
        const aim_eto_j2 pt_j = {{p0_j.v[2], p0_j.v[4], p0_j.v[5], 0.0, 0.0, 0.0}};
        const aim_eto_j2 gx_j = aim_eto_j2_mul(aim_eto_j2_add(
            aim_eto_j2_mul(cu_st_j, pu_j), aim_eto_j2_mul(su_ct_j, pt_j)), inv_D_j);
        const aim_eto_j2 gz_j = aim_eto_j2_mul(aim_eto_j2_sub(
            aim_eto_j2_mul(su_ct_j, pu_j), aim_eto_j2_mul(cu_st_j, pt_j)), inv_D_j);

        double val = p0_j.v[0];
        double dx_abs = gx_j.v[0];
        double dx0 = sx * dx_abs;
        double dz0 = gz_j.v[0];
        if (grad) {
            grad[ch][0] = dx0;
            grad[ch][1] = dz0;
        }
        double E = (ch == 0 ? k->Eg : k->Eu) - 1.0 / k->R;
        double gap = E + 2.0 * sc->c_eff * sc->c_eff - V;
        double b0 = sc->is_nr ? 0.0 : sc->c_eff / gap;
        v[ch][0] = val;
        v[ch][1] = b0 * dx0;
        v[ch][2] = 0.0;
        v[ch][3] = b0 * dz0;

        if (need_derivs) {
            double gxx = (dn > 1e-18) ? (cu_st * gx_j.v[1] + su_ct * gx_j.v[2]) / dn : 0.0;
            double gxz_abs = (dn > 1e-18) ? (su_ct * gx_j.v[1] - cu_st * gx_j.v[2]) / dn : 0.0;
            double gzz = (dn > 1e-18) ? (su_ct * gz_j.v[1] - cu_st * gz_j.v[2]) / dn : 0.0;
            double gxz = sx * gxz_abs;

            double bx = sc->is_nr ? 0.0 : (b0 / gap) * sx * Vx_abs;
            double bz = sc->is_nr ? 0.0 : (b0 / gap) * Vz_pt;
            double db_dR = sc->is_nr ? 0.0 : -(b0 / gap) * (k->dE_elec_dR[ch] - dV_dR_xz);

            double dR_gx_abs = ((dn > 1e-18) ? (cu_st * dRu_ut + su_ct * dRt_ut) / dn : 0.0) - dx_abs / sc->R;
            double dR_gz = ((dn > 1e-18) ? (su_ct * dRu_ut - cu_st * dRt_ut) / dn : 0.0) - dz0 / sc->R;
            double dR_v0 = dR_ut - (ax * dx_abs + z * dz0) / sc->R;
            double dR_vx = sx * (dR_gx_abs - (ax * gxx + z * gxz_abs) / sc->R);
            double dR_vz = dR_gz - (ax * gxz_abs + z * gzz) / sc->R;

            if (dx_out) {
                dx_out[ch][0] = dx0;
                dx_out[ch][1] = bx * dx0 + b0 * gxx;
                dx_out[ch][2] = 0.0;
                dx_out[ch][3] = bx * dz0 + b0 * gxz;
            }
            if (dy_out) {
                memset(dy_out[ch], 0, 4u * sizeof(double));
                dy_out[ch][2] = b0 * gxx;
            }
            if (dz_out) {
                dz_out[ch][0] = dz0;
                dz_out[ch][1] = bz * dx0 + b0 * gxz;
                dz_out[ch][2] = 0.0;
                dz_out[ch][3] = bz * dz0 + b0 * gzz;
            }
            if (dr_out) {
                dr_out[ch][0] = dR_v0;
                dr_out[ch][1] = db_dR * dx0 + b0 * dR_vx;
                dr_out[ch][2] = 0.0;
                dr_out[ch][3] = db_dR * dz0 + b0 * dR_vz;
            }
        }
    }
}

/* Values at cylindrical coordinates (x,0,z); x may be signed. */
static void aim_joint_values(const aim_eto_state_ctx *sc, const aim_eto_rknot *k, double x, double z,
                             double v[2][4], double grad[2][2])
{
    aim_joint_point_jet(sc, k, x, z, 0, v, grad, NULL, NULL, NULL, NULL);
}

static double aim_joint_density(const aim_eto_state_ctx *s, const aim_eto_rknot *k, double cg, double cu,
                                double x, double z)
{
    double v[2][4], w[4];
    aim_joint_values(s, k, x, z, v, NULL);
    for (int j = 0; j < 4; ++j)
        w[j] = cg * v[0][j] + cu * v[1][j];
    return aim_joint_dot(w, w);
}

static int32_t aim_joint_states(aim_eto_state_ctx *s, aim_eto_rknot *k)
{
    k->R = s->R;
    aim_eto_eigenspace eig[2];
    memset(eig, 0, sizeof(eig));
    double E_elec[2] = {0.0, 0.0};
    int32_t rc = AIM_OK;
    for (int ch = 0; ch < 2; ++ch) {
        rc = aim_eto_solve_system_eig(s, 2 * ch, &eig[ch]);
        if (rc != AIM_OK) {
            aim_eto_eigenspace_free(&eig[0]);
            aim_eto_eigenspace_free(&eig[1]);
            return rc;
        }
        E_elec[ch] = s->E_elec;
        if (ch == 0) k->Eg = s->E_elec + 1.0 / s->R;
        else k->Eu = s->E_elec + 1.0 / s->R;
        for (int j = 0; j < s->nb_spatial; ++j)
            k->coeff[ch][j] = s->c_re[2 * j];
    }
    if (!(k->Eu > k->Eg)) {
        aim_eto_eigenspace_free(&eig[0]);
        aim_eto_eigenspace_free(&eig[1]);
        return AIM_ERR_CONVERGE;
    }

    double norm[2] = {0, 0}, mid[2][4], pos[2][4];
    double overlap = 0.0;
    double ch_sgn[2] = {1.0, 1.0};
    for (int iu = 0; iu < s->nu_q; ++iu) {
        double cx = cosh(s->u_q[iu]), sx = sinh(s->u_q[iu]);
        for (int it = 0; it < s->nt_q; ++it) {
            double ct = cos(s->th_q[it]), st = sin(s->th_q[it]);
            double v[2][4];
            aim_joint_values(s, k, s->a * sx * st, s->a * cx * ct, v, NULL);
            double w = 2.0 * AIM_ETO_PI * pow(s->a, 3) * (cx * cx - ct * ct) * sx * st * s->w_u[iu] * s->w_th[it];
            for (int ch = 0; ch < 2; ++ch) norm[ch] += w * aim_joint_dot(v[ch], v[ch]);
            overlap += w * aim_joint_dot(v[0], v[1]);
        }
    }
    aim_joint_values(s, k, 0, 0, mid, NULL);
    aim_joint_values(s, k, 0, 0.4 * k->R, pos, NULL);
    for (int ch = 0; ch < 2; ++ch) {
        if (!isfinite(norm[ch]) || fabs(norm[ch] - 1) > 1e-7 || fabs(overlap) > 1e-7) {
            aim_eto_eigenspace_free(&eig[0]);
            aim_eto_eigenspace_free(&eig[1]);
            return AIM_ERR_CONVERGE;
        }
        double sign_probe = ch == 0 ? mid[0][0] : pos[1][0];
        if (fabs(sign_probe) < 1e-12) {
            aim_eto_eigenspace_free(&eig[0]);
            aim_eto_eigenspace_free(&eig[1]);
            return AIM_ERR_CONVERGE;
        }
        if (sign_probe < 0) {
            ch_sgn[ch] = -1.0;
            for (int j = 0; j < s->nb_spatial; ++j) k->coeff[ch][j] = -k->coeff[ch][j];
        }
    }

    /* Exact coupled-perturbed R derivatives dE_elec/dR and dc/dR at fixed (u, th) */
    int32_t nsp = s->nb_spatial;
    size_t nsp2 = (size_t)nsp * (size_t)nsp;
    double *Bp = (double *)calloc(nsp2, sizeof(double));
    double *Vp = (double *)calloc(nsp2, sizeof(double));
    double *B0 = (double *)calloc(nsp2, sizeof(double));
    double *Kp0 = (double *)calloc(nsp2, sizeof(double));
    double *Knorm0 = (double *)calloc(nsp2, sizeof(double));
    double *Kp1 = (double *)calloc(nsp2, sizeof(double));
    double *Knorm1 = (double *)calloc(nsp2, sizeof(double));
    double *Knorm_p0 = (double *)calloc(nsp2, sizeof(double));
    double *Knorm_p1 = (double *)calloc(nsp2, sizeof(double));
    double *P_b = (double *)calloc((size_t)nsp, sizeof(double));
    double *PdR_b = (double *)calloc((size_t)nsp, sizeof(double));
    double *Sz_b = (double *)calloc((size_t)nsp, sizeof(double));
    double *Sx_b = (double *)calloc((size_t)nsp, sizeof(double));
    double *SzdR_b = (double *)calloc((size_t)nsp, sizeof(double));
    double *SxdR_b = (double *)calloc((size_t)nsp, sizeof(double));
    if (!Bp || !Vp || !B0 || !Kp0 || !Knorm0 || !Kp1 || !Knorm1 ||
        !Knorm_p0 || !Knorm_p1 || !P_b || !PdR_b || !Sz_b || !Sx_b || !SzdR_b || !SxdR_b) {
        free(Bp); free(Vp); free(B0); free(Kp0); free(Knorm0); free(Kp1); free(Knorm1);
        free(Knorm_p0); free(Knorm_p1); free(P_b); free(PdR_b); free(Sz_b); free(Sx_b); free(SzdR_b); free(SxdR_b);
        aim_eto_eigenspace_free(&eig[0]);
        aim_eto_eigenspace_free(&eig[1]);
        return AIM_ERR_NOMEM;
    }

    double dz_dR = aim_eto_zeta_dR(s);
    double inv_sqrt_2pi = 1.0 / sqrt(2.0 * AIM_ETO_PI);
    double rt_kin = sqrt(s->kin_scale);
    for (int32_t iu = 0; iu < s->nu_q; ++iu) {
        double u = s->u_q[iu], cu = cosh(u), su = sinh(u);
        double y_rad = 2.0 * s->zeta * (cu - 1.0), ex = exp(-0.5 * y_rad);
        double rad[AIM_ETO_MAX_XI], rad_u[AIM_ETO_MAX_XI], rad_dz[AIM_ETO_MAX_XI], rad_du_dz[AIM_ETO_MAX_XI];
        for (int p = 0; p < s->n_xi; ++p) {
            double l0 = aim_eto_laguerre(p, 0.0, y_rad);
            double l1 = (p >= 1) ? -aim_eto_laguerre(p - 1, 1.0, y_rad) : 0.0;
            double l2 = (p >= 2) ?  aim_eto_laguerre(p - 2, 2.0, y_rad) : 0.0;
            double F0 = ex * l0, F1 = ex * (-0.5 * l0 + l1), F2 = ex * (0.25 * l0 - l1 + l2);
            rad[p] = F0;
            rad_u[p] = 2.0 * s->zeta * su * F1;
            rad_dz[p] = 2.0 * (cu - 1.0) * F1;
            rad_du_dz[p] = 2.0 * su * (F1 + y_rad * F2);
        }
        for (int32_t it = 0; it < s->nt_q; ++it) {
            double th = s->th_q[it], ct = cos(th), st = sin(th);
            double ang[AIM_ETO_MAX_ETA], ang_t[AIM_ETO_MAX_ETA];
            aim_eto_prolate_angular(s->n_eta, 0, th, ang, ang_t);
            double dn = s->a * (cu * cu - ct * ct);
            double w = 2.0 * AIM_ETO_PI * (s->a * s->a * s->a) * (cu * cu - ct * ct) * su * st * s->w_u[iu] * s->w_th[it];
            double rA = s->a * (cu + ct), rB = s->a * (cu - ct);
            double V = aim_eto_eval_nuc_pot(s, s->a * su * st, 0.0, s->a * cu * ct, rA, rB);
            double dV_dR = 0.0;
            aim_eto_nuc_pot_jet(s, s->a * su * st, s->a * cu * ct, s->a, NULL, &dV_dR);

            double gap0 = E_elec[0] + 2.0 * s->c_eff * s->c_eff - V;
            double gap1 = E_elec[1] + 2.0 * s->c_eff * s->c_eff - V;
            double w1_0 = s->is_nr ? 0.5 : (s->c_eff * s->c_eff / gap0);
            double w2_0 = s->is_nr ? 0.0 : (w1_0 / gap0);
            double w3_0 = s->is_nr ? 0.0 : (w2_0 / gap0);
            double w1_1 = s->is_nr ? 0.5 : (s->c_eff * s->c_eff / gap1);
            double w2_1 = s->is_nr ? 0.0 : (w1_1 / gap1);
            double w3_1 = s->is_nr ? 0.0 : (w2_1 / gap1);

            for (int p = 0; p < s->n_xi; ++p) {
                for (int q = 0; q < s->n_eta; ++q) {
                    int idx = p * s->n_eta + q;
                    double g = rad[p] * ang[q];
                    double gu = rad_u[p] * ang[q];
                    double gt = rad[p] * ang_t[q];
                    double gdR = dz_dR * rad_dz[p] * ang[q];
                    double gu_dR = dz_dR * rad_du_dz[p] * ang[q];
                    double gt_dR = dz_dR * rad_dz[p] * ang_t[q];
                    double gx = (cu * st * gu + su * ct * gt) / dn;
                    double gz = (su * ct * gu - cu * st * gt) / dn;
                    double gx_dR = (cu * st * gu_dR + su * ct * gt_dR) / dn - gx / s->R;
                    double gz_dR = (su * ct * gu_dR - cu * st * gt_dR) / dn - gz / s->R;
                    P_b[idx] = g * inv_sqrt_2pi;
                    PdR_b[idx] = gdR * inv_sqrt_2pi;
                    Sx_b[idx] = -rt_kin * gx * inv_sqrt_2pi;
                    Sz_b[idx] = -rt_kin * gz * inv_sqrt_2pi;
                    SxdR_b[idx] = -rt_kin * gx_dR * inv_sqrt_2pi;
                    SzdR_b[idx] = -rt_kin * gz_dR * inv_sqrt_2pi;
                }
            }
            for (int a = 0; a < nsp; ++a) {
                for (int b = a; b < nsp; ++b) {
                    size_t ab = (size_t)a * (size_t)nsp + (size_t)b;
                    size_t ba = (size_t)b * (size_t)nsp + (size_t)a;
                    double pp = P_b[a] * P_b[b];
                    double ppd = PdR_b[a] * P_b[b] + P_b[a] * PdR_b[b];
                    double ss = Sx_b[a] * Sx_b[b] + Sz_b[a] * Sz_b[b];
                    double ssd = SxdR_b[a] * Sx_b[b] + Sx_b[a] * SxdR_b[b] +
                                 SzdR_b[a] * Sz_b[b] + Sz_b[a] * SzdR_b[b];
                    double bp_val = w * ((3.0 / s->R) * pp + ppd);
                    double vp_val = w * ((3.0 / s->R * V + dV_dR) * pp + V * ppd);
                    double kp0_v = w * ((3.0 / s->R * w1_0 + w2_0 * dV_dR) * ss + w1_0 * ssd);
                    double kp1_v = w * ((3.0 / s->R * w1_1 + w2_1 * dV_dR) * ss + w1_1 * ssd);
                    B0[ab] = B0[ba] = B0[ab] + w * pp;
                    Bp[ab] = Bp[ba] = Bp[ab] + bp_val;
                    Vp[ab] = Vp[ba] = Vp[ab] + vp_val;
                    Kp0[ab] = Kp0[ba] = Kp0[ab] + kp0_v;
                    Kp1[ab] = Kp1[ba] = Kp1[ab] + kp1_v;
                    if (!s->is_nr) {
                        Knorm0[ab] = Knorm0[ba] = Knorm0[ab] + w * w2_0 * ss;
                        Knorm1[ab] = Knorm1[ba] = Knorm1[ab] + w * w2_1 * ss;
                        Knorm_p0[ab] = Knorm_p0[ba] = Knorm_p0[ab] + w * ((3.0 / s->R * w2_0 + 2.0 * w3_0 * dV_dR) * ss + w2_0 * ssd);
                        Knorm_p1[ab] = Knorm_p1[ba] = Knorm_p1[ab] + w * ((3.0 / s->R * w2_1 + 2.0 * w3_1 * dV_dR) * ss + w2_1 * ssd);
                    }
                }
            }
        }
    }

    for (int ch = 0; ch < 2; ++ch) {
        const double *Kp = (ch == 0) ? Kp0 : Kp1;
        const double *Knorm = (ch == 0) ? Knorm0 : Knorm1;
        const double *Knorm_p = (ch == 0) ? Knorm_p0 : Knorm_p1;
        double *rhs_vec = P_b;
        double *c_perp = PdR_b;
        const double *c_ch = k->coeff[ch];
        double E0_ch = E_elec[ch];

        double E_dR_num = 0.0;
        for (int a = 0; a < nsp; ++a) {
            double row = 0.0;
            for (int b = 0; b < nsp; ++b) {
                size_t ab = (size_t)a * (size_t)nsp + (size_t)b;
                row += (Vp[ab] + Kp[ab] - E0_ch * Bp[ab]) * c_ch[b];
            }
            E_dR_num += c_ch[a] * row;
        }
        k->dE_elec_dR[ch] = E_dR_num;

        for (int a = 0; a < nsp; ++a) {
            double val = 0.0;
            for (int b = 0; b < nsp; ++b) {
                size_t ab = (size_t)a * (size_t)nsp + (size_t)b;
                val += (Vp[ab] + Kp[ab] - E0_ch * Bp[ab] - E_dR_num * Knorm[ab]) * c_ch[b];
            }
            rhs_vec[a] = val;
        }

        int32_t nk_ch = eig[ch].nk, sel = eig[ch].sel_idx;
        memset(c_perp, 0, (size_t)nsp * sizeof(double));
        for (int32_t m = 0; m < nk_ch; ++m) {
            if (m == sel) continue;
            double dE = eig[ch].evals[m] - E0_ch;
            if (fabs(dE) <= 1e-12) continue;
            double proj = 0.0;
            for (int a = 0; a < nsp; ++a) {
                proj += eig[ch].vec_re[(size_t)a * (size_t)nk_ch + (size_t)m] * rhs_vec[a];
            }
            double alpha_m = -proj / dE;
            for (int a = 0; a < nsp; ++a) {
                c_perp[a] += alpha_m * eig[ch].vec_re[(size_t)a * (size_t)nk_ch + (size_t)m];
            }
        }

        double u_sel_norm = 1.0 / sqrt(1.0 + eig[ch].small_norm);
        double term1 = 0.0, term2 = 0.0;
        for (int a = 0; a < nsp; ++a) {
            double rc_v = 0.0, rn = 0.0;
            for (int b = 0; b < nsp; ++b) {
                size_t ab = (size_t)a * (size_t)nsp + (size_t)b;
                rc_v += (B0[ab] + Knorm[ab]) * c_perp[b];
                rn += (Bp[ab] + Knorm_p[ab]) * c_ch[b];
            }
            term1 += c_ch[a] * rc_v;
            term2 += 0.5 * c_ch[a] * rn;
        }
        /* For Dirac K2 exact channel trace, subtract E_dR_num * sum w*w3*|sp|^2 directly via point check if !is_nr */
        if (!s->is_nr) {
            double cKc = 0.0;
            for (int32_t iu = 0; iu < s->nu_q; ++iu) {
                double u = s->u_q[iu], cu = cosh(u), su = sinh(u);
                for (int32_t it = 0; it < s->nt_q; ++it) {
                    double th = s->th_q[it], ct = cos(th), st = sin(th);
                    double r_cyl = s->a * su * st, z = s->a * cu * ct;
                    double V = aim_eto_eval_nuc_pot(s, r_cyl, 0.0, z, s->a * (cu + ct), s->a * (cu - ct));
                    double w = 2.0 * AIM_ETO_PI * (s->a * s->a * s->a) * (cu * cu - ct * ct) * su * st * s->w_u[iu] * s->w_th[it];
                    double v_pt[2][4], gr_pt[2][2];
                    aim_joint_values(s, k, r_cyl, z, v_pt, gr_pt);
                    double gap = E0_ch + 2.0 * s->c_eff * s->c_eff - V;
                    double s2_v = v_pt[ch][1] * v_pt[ch][1] + v_pt[ch][3] * v_pt[ch][3];
                    cKc += w * (s2_v / gap);
                }
            }
            term2 -= E_dR_num * cKc;
        }
        double alpha_sel = -u_sel_norm * (term1 + term2);
        for (int a = 0; a < nsp; ++a) {
            double u_s = ch_sgn[ch] * eig[ch].vec_re[(size_t)a * (size_t)nk_ch + (size_t)sel];
            k->dcoeff_dR[ch][a] = c_perp[a] + alpha_sel * u_s;
        }
    }

    free(Bp); free(Vp); free(B0); free(Kp0); free(Knorm0); free(Kp1); free(Knorm1);
    free(Knorm_p0); free(Knorm_p1); free(P_b); free(PdR_b); free(Sz_b); free(Sx_b); free(SzdR_b); free(SxdR_b);
    aim_eto_eigenspace_free(&eig[0]);
    aim_eto_eigenspace_free(&eig[1]);
    return AIM_OK;
}

typedef struct aim_eto_rjet4 {
    double c[5]; /* Taylor coefficients in R, through order four. */
} aim_eto_rjet4;

typedef struct aim_eto_tjet4 {
    double c[AIM_ETO_MIXED_PARTIAL_COUNT]; /* Taylor coefficients in (R,E,F). */
} aim_eto_tjet4;

static int32_t aim_eto_tjet4_index(int32_t r_order, int32_t e_order, int32_t f_order)
{
    if (r_order < 0 || e_order < 0 || f_order < 0 ||
        r_order > 4 || e_order > 4 || f_order > 4) return -1;
    const int32_t degree = r_order + e_order + f_order;
    if (degree > 4) return -1;
    return (degree * (degree + 1) * (degree + 2)) / 6 +
        r_order * (degree + 1) - (r_order * (r_order - 1)) / 2 + e_order;
}

static void aim_eto_tjet4_decode(int32_t index, int32_t *r_order, int32_t *e_order, int32_t *f_order)
{
    int32_t cursor = 0;
    for (int32_t degree = 0; degree <= 4; ++degree) {
        for (int32_t r = 0; r <= degree; ++r) {
            for (int32_t e = 0; e <= degree - r; ++e) {
                if (cursor == index) {
                    *r_order = r;
                    *e_order = e;
                    *f_order = degree - r - e;
                    return;
                }
                ++cursor;
            }
        }
    }
    *r_order = *e_order = *f_order = -1;
}

static aim_eto_rjet4 aim_eto_rjet4_const(double value)
{
    aim_eto_rjet4 out = {{0.0, 0.0, 0.0, 0.0, 0.0}};
    out.c[0] = value;
    return out;
}

static aim_eto_rjet4 aim_eto_rjet4_R(double value)
{
    aim_eto_rjet4 out = aim_eto_rjet4_const(value);
    out.c[1] = 1.0;
    return out;
}

static aim_eto_rjet4 aim_eto_rjet4_add(aim_eto_rjet4 a, aim_eto_rjet4 b)
{
    aim_eto_rjet4 out;
    for (int32_t i = 0; i <= 4; ++i) out.c[i] = a.c[i] + b.c[i];
    return out;
}

static aim_eto_rjet4 aim_eto_rjet4_scale(double scale, aim_eto_rjet4 a)
{
    aim_eto_rjet4 out;
    for (int32_t i = 0; i <= 4; ++i) out.c[i] = scale * a.c[i];
    return out;
}

static aim_eto_rjet4 aim_eto_rjet4_mul(aim_eto_rjet4 a, aim_eto_rjet4 b)
{
    aim_eto_rjet4 out = aim_eto_rjet4_const(0.0);
    for (int32_t i = 0; i <= 4; ++i)
        for (int32_t j = 0; j + i <= 4; ++j)
            out.c[i + j] += a.c[i] * b.c[j];
    return out;
}

static int32_t aim_eto_rjet4_inv(aim_eto_rjet4 a, aim_eto_rjet4 *out)
{
    if (!out || a.c[0] == 0.0 || !isfinite(a.c[0])) return AIM_ERR_RANGE;
    *out = aim_eto_rjet4_const(0.0);
    out->c[0] = 1.0 / a.c[0];
    for (int32_t degree = 1; degree <= 4; ++degree) {
        double sum = 0.0;
        for (int32_t k = 1; k <= degree; ++k) sum += a.c[k] * out->c[degree - k];
        out->c[degree] = -sum / a.c[0];
    }
    return AIM_OK;
}

static aim_eto_rjet4 aim_eto_rjet4_exp(aim_eto_rjet4 a)
{
    const double base = a.c[0];
    aim_eto_rjet4 delta = a;
    delta.c[0] = 0.0;
    aim_eto_rjet4 power = aim_eto_rjet4_const(1.0);
    aim_eto_rjet4 sum = power;
    double factorial = 1.0;
    for (int32_t k = 1; k <= 4; ++k) {
        power = aim_eto_rjet4_mul(power, delta);
        factorial *= (double)k;
        sum = aim_eto_rjet4_add(sum, aim_eto_rjet4_scale(1.0 / factorial, power));
    }
    return aim_eto_rjet4_scale(exp(base), sum);
}

static aim_eto_rjet4 aim_eto_rjet4_erf(aim_eto_rjet4 a)
{
    const double x = a.c[0];
    const double f1 = 2.0 / sqrt(AIM_ETO_PI) * exp(-x * x);
    const double deriv[5] = {erf(x), f1, -2.0 * x * f1,
        (4.0 * x * x - 2.0) * f1, (12.0 * x - 8.0 * x * x * x) * f1};
    aim_eto_rjet4 delta = a;
    delta.c[0] = 0.0;
    aim_eto_rjet4 power = aim_eto_rjet4_const(1.0);
    aim_eto_rjet4 out = aim_eto_rjet4_const(0.0);
    double factorial = 1.0;
    for (int32_t k = 0; k <= 4; ++k) {
        if (k > 0) {
            power = aim_eto_rjet4_mul(power, delta);
            factorial *= (double)k;
        }
        out = aim_eto_rjet4_add(out, aim_eto_rjet4_scale(deriv[k] / factorial, power));
    }
    return out;
}

static aim_eto_rjet4 aim_eto_rjet4_laguerre(int32_t n, double alpha, aim_eto_rjet4 x)
{
    if (n <= 0) return aim_eto_rjet4_const(1.0);
    aim_eto_rjet4 l0 = aim_eto_rjet4_const(1.0);
    aim_eto_rjet4 l1 = aim_eto_rjet4_add(aim_eto_rjet4_const(1.0 + alpha),
                                         aim_eto_rjet4_scale(-1.0, x));
    if (n == 1) return l1;
    for (int32_t k = 2; k <= n; ++k) {
        const aim_eto_rjet4 factor = aim_eto_rjet4_add(
            aim_eto_rjet4_const(2.0 * (double)k - 1.0 + alpha),
            aim_eto_rjet4_scale(-1.0, x));
        const aim_eto_rjet4 next = aim_eto_rjet4_scale(1.0 / (double)k,
            aim_eto_rjet4_add(aim_eto_rjet4_mul(factor, l1),
                aim_eto_rjet4_scale(-((double)k - 1.0 + alpha), l0)));
        l0 = l1;
        l1 = next;
    }
    return l1;
}

static int32_t aim_eto_rjet4_nuclear_term(
    double charge, int finite_nucleus, double r_rms, aim_eto_rjet4 r,
    aim_eto_rjet4 *term_out)
{
    if (!term_out) return AIM_ERR_ARG;
    if (!(charge > 0.0)) {
        *term_out = aim_eto_rjet4_const(0.0);
        return AIM_OK;
    }
    if (finite_nucleus && r_rms > 0.0) {
        const double scale = sqrt(1.5) / r_rms;
        const aim_eto_rjet4 x = aim_eto_rjet4_scale(scale, r);
        aim_eto_rjet4 radial;
        if (x.c[0] < 0.1) {
            const aim_eto_rjet4 x2 = aim_eto_rjet4_mul(x, x);
            aim_eto_rjet4 power = aim_eto_rjet4_const(1.0);
            radial = aim_eto_rjet4_const(0.0);
            double factorial = 1.0;
            for (int32_t k = 0; k <= 10; ++k) {
                if (k > 0) {
                    power = aim_eto_rjet4_mul(power, x2);
                    factorial *= (double)k;
                }
                const double sign = (k & 1) ? -1.0 : 1.0;
                const double coeff = sign * 2.0 * scale /
                    (sqrt(AIM_ETO_PI) * factorial * (2.0 * (double)k + 1.0));
                radial = aim_eto_rjet4_add(radial, aim_eto_rjet4_scale(coeff, power));
            }
        } else {
            aim_eto_rjet4 inv_x;
            const int32_t rc = aim_eto_rjet4_inv(x, &inv_x);
            if (rc != AIM_OK) return rc;
            radial = aim_eto_rjet4_scale(scale,
                aim_eto_rjet4_mul(aim_eto_rjet4_erf(x), inv_x));
        }
        *term_out = aim_eto_rjet4_scale(-charge, radial);
        return AIM_OK;
    }
    aim_eto_rjet4 inv_r;
    const int32_t rc = aim_eto_rjet4_inv(r, &inv_r);
    if (rc != AIM_OK) return rc;
    *term_out = aim_eto_rjet4_scale(-charge, inv_r);
    return AIM_OK;
}

static aim_eto_tjet4 aim_eto_tjet4_const(double value)
{
    aim_eto_tjet4 out = {{0.0}};
    out.c[aim_eto_tjet4_index(0, 0, 0)] = value;
    return out;
}

static aim_eto_tjet4 aim_eto_tjet4_E(double value)
{
    aim_eto_tjet4 out = aim_eto_tjet4_const(value);
    out.c[aim_eto_tjet4_index(0, 1, 0)] = 1.0;
    return out;
}

static aim_eto_tjet4 aim_eto_tjet4_F(void)
{
    aim_eto_tjet4 out = aim_eto_tjet4_const(0.0);
    out.c[aim_eto_tjet4_index(0, 0, 1)] = 1.0;
    return out;
}

static aim_eto_tjet4 aim_eto_tjet4_add(aim_eto_tjet4 a, aim_eto_tjet4 b)
{
    aim_eto_tjet4 out;
    for (int32_t i = 0; i < AIM_ETO_MIXED_PARTIAL_COUNT; ++i) out.c[i] = a.c[i] + b.c[i];
    return out;
}

static aim_eto_tjet4 aim_eto_tjet4_scale(double scale, aim_eto_tjet4 a)
{
    for (int32_t i = 0; i < AIM_ETO_MIXED_PARTIAL_COUNT; ++i) a.c[i] *= scale;
    return a;
}

static aim_eto_tjet4 aim_eto_tjet4_mul_rjet(aim_eto_tjet4 a, aim_eto_rjet4 b)
{
    aim_eto_tjet4 out = aim_eto_tjet4_const(0.0);
    for (int32_t ia = 0; ia < AIM_ETO_MIXED_PARTIAL_COUNT; ++ia) {
        if (a.c[ia] == 0.0) continue;
        int32_t ar = 0, ae = 0, af = 0;
        aim_eto_tjet4_decode(ia, &ar, &ae, &af);
        for (int32_t br = 0; br <= 4 - ar - ae - af; ++br) {
            if (b.c[br] == 0.0) continue;
            const int32_t dst = aim_eto_tjet4_index(ar + br, ae, af);
            out.c[dst] += a.c[ia] * b.c[br];
        }
    }
    return out;
}

static int32_t aim_eto_tjet4_inv(aim_eto_tjet4 a, aim_eto_tjet4 *out)
{
    if (!out || a.c[0] == 0.0 || !isfinite(a.c[0])) return AIM_ERR_RANGE;
    *out = aim_eto_tjet4_const(0.0);
    out->c[0] = 1.0 / a.c[0];
    for (int32_t degree = 1; degree <= 4; ++degree) {
        for (int32_t target = 0; target < AIM_ETO_MIXED_PARTIAL_COUNT; ++target) {
            int32_t tr = 0, te = 0, tf = 0;
            aim_eto_tjet4_decode(target, &tr, &te, &tf);
            if (tr + te + tf != degree) continue;
            double sum = 0.0;
            for (int32_t i = 1; i < AIM_ETO_MIXED_PARTIAL_COUNT; ++i) {
                int32_t ir = 0, ie = 0, iff = 0;
                aim_eto_tjet4_decode(i, &ir, &ie, &iff);
                if (ir + ie + iff > degree || ir > tr || ie > te || iff > tf) continue;
                const int32_t rest = aim_eto_tjet4_index(tr - ir, te - ie, tf - iff);
                if (rest >= 0) sum += a.c[i] * out->c[rest];
            }
            out->c[target] = -sum / a.c[0];
        }
    }
    return AIM_OK;
}

static int32_t aim_eto_vib_zeta_rjet(const aim_eto_state_ctx *s, aim_eto_rjet4 a, aim_eto_rjet4 *zeta_out)
{
    if (!s || !zeta_out) return AIM_ERR_ARG;
    if (s->cfg.zeta_scale > 0.0) {
        *zeta_out = aim_eto_rjet4_const(s->cfg.zeta_scale);
    } else if (s->cfg.Z_B <= 0.0) {
        *zeta_out = aim_eto_rjet4_scale(s->cfg.Z_A, a);
    } else {
        const double za = fmax(s->cfg.Z_A, s->cfg.Z_B);
        const double zb = fmin(s->cfg.Z_A, s->cfg.Z_B);
        const double zsum = za + zb;
        const aim_eto_rjet4 decay = aim_eto_rjet4_exp(aim_eto_rjet4_scale(-0.5 * zsum, a));
        *zeta_out = aim_eto_rjet4_mul(a,
            aim_eto_rjet4_add(aim_eto_rjet4_const(za), aim_eto_rjet4_scale(zb, decay)));
    }
    return AIM_OK;
}

static int32_t aim_eto_vib_mixed_pencil_partials(
    const aim_eto_state_ctx *s, double electronic_energy, double *partial_out)
{
    if (!s || !partial_out || !isfinite(electronic_energy) || s->nb_spatial <= 0)
        return AIM_ERR_ARG;
    if (s->nb_spatial > AIM_ETO_MIXED_MAX_DIM) return AIM_ERR_UNSUPPORTED;
    const int32_t n = s->nb_spatial;
    const size_t n2 = (size_t)n * (size_t)n;
    if ((size_t)AIM_ETO_MIXED_PARTIAL_COUNT > SIZE_MAX / n2 ||
        (size_t)AIM_ETO_MIXED_PARTIAL_COUNT * n2 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    memset(partial_out, 0, (size_t)AIM_ETO_MIXED_PARTIAL_COUNT * n2 * sizeof(double));
    aim_eto_rjet4 *phi = (aim_eto_rjet4 *)calloc((size_t)n, sizeof(*phi));
    aim_eto_rjet4 *sx = (aim_eto_rjet4 *)calloc((size_t)n, sizeof(*sx));
    aim_eto_rjet4 *sz = (aim_eto_rjet4 *)calloc((size_t)n, sizeof(*sz));
    if (!phi || !sx || !sz) {
        free(phi); free(sx); free(sz);
        return AIM_ERR_NOMEM;
    }
    const double inv_sqrt_2pi = 1.0 / sqrt(2.0 * AIM_ETO_PI);
    const double rt_kin = sqrt(s->kin_scale);
    const double c2 = s->c_eff * s->c_eff;
    const aim_eto_rjet4 Rj = aim_eto_rjet4_R(s->R);
    const aim_eto_rjet4 a = aim_eto_rjet4_scale(0.5, Rj);
    aim_eto_rjet4 zeta;
    int32_t rc = aim_eto_vib_zeta_rjet(s, a, &zeta);
    if (rc != AIM_OK) {
        free(phi); free(sx); free(sz);
        return rc;
    }

    for (int32_t iu = 0; iu < s->nu_q && rc == AIM_OK; ++iu) {
        const double u = s->u_q[iu];
        const double cu = cosh(u), su = sinh(u);
        const aim_eto_rjet4 y = aim_eto_rjet4_scale(2.0 * (cu - 1.0), zeta);
        const aim_eto_rjet4 yu = aim_eto_rjet4_scale(2.0 * su, zeta);
        const aim_eto_rjet4 a2 = aim_eto_rjet4_mul(a, a);
        const aim_eto_rjet4 a3 = aim_eto_rjet4_mul(a2, a);
        for (int32_t it = 0; it < s->nt_q && rc == AIM_OK; ++it) {
            const double th = s->th_q[it];
            const double ct = cos(th), st = sin(th);
            const double angular_jac = (cu * cu - ct * ct) * su * st * s->w_u[iu] * s->w_th[it];
            const aim_eto_rjet4 measure = aim_eto_rjet4_scale(
                2.0 * AIM_ETO_PI * angular_jac, a3);
            const aim_eto_rjet4 rA = aim_eto_rjet4_scale(cu + ct, a);
            const aim_eto_rjet4 rB = aim_eto_rjet4_scale(cu - ct, a);
            aim_eto_rjet4 va, vb;
            rc = aim_eto_rjet4_nuclear_term(s->cfg.Z_A, s->cfg.finite_nucleus, s->r_rms_A, rA, &va);
            if (rc == AIM_OK)
                rc = aim_eto_rjet4_nuclear_term(s->cfg.Z_B, s->cfg.finite_nucleus, s->r_rms_B, rB, &vb);
            if (rc != AIM_OK) break;
            const aim_eto_rjet4 v_nuc = aim_eto_rjet4_add(va, vb);
            const aim_eto_rjet4 z = aim_eto_rjet4_scale(cu * ct, a);

            double angular[AIM_ETO_MAX_ETA], angular_t[AIM_ETO_MAX_ETA];
            aim_eto_prolate_angular(s->n_eta, 0, th, angular, angular_t);
            const aim_eto_rjet4 D = aim_eto_rjet4_scale(cu * cu - ct * ct, a);
            aim_eto_rjet4 inv_D;
            rc = aim_eto_rjet4_inv(D, &inv_D);
            if (rc != AIM_OK) break;
            const aim_eto_rjet4 ex = aim_eto_rjet4_exp(aim_eto_rjet4_scale(-0.5, y));
            for (int32_t p = 0; p < s->n_xi; ++p) {
                const aim_eto_rjet4 lag = aim_eto_rjet4_laguerre(p, 0.0, y);
                const aim_eto_rjet4 radial = aim_eto_rjet4_mul(ex, lag);
                aim_eto_rjet4 radial_y = aim_eto_rjet4_scale(-0.5, lag);
                if (p > 0) {
                    radial_y = aim_eto_rjet4_add(radial_y,
                        aim_eto_rjet4_scale(-1.0, aim_eto_rjet4_laguerre(p - 1, 1.0, y)));
                }
                radial_y = aim_eto_rjet4_mul(ex, radial_y);
                const aim_eto_rjet4 radial_u = aim_eto_rjet4_mul(radial_y, yu);
                for (int32_t q = 0; q < s->n_eta; ++q) {
                    const int32_t idx = p * s->n_eta + q;
                    const aim_eto_rjet4 g = aim_eto_rjet4_scale(angular[q], radial);
                    const aim_eto_rjet4 gu = aim_eto_rjet4_scale(angular[q], radial_u);
                    const aim_eto_rjet4 gt = aim_eto_rjet4_scale(angular_t[q], radial);
                    const aim_eto_rjet4 gx = aim_eto_rjet4_mul(inv_D,
                        aim_eto_rjet4_add(aim_eto_rjet4_scale(cu * st, gu),
                                          aim_eto_rjet4_scale(su * ct, gt)));
                    const aim_eto_rjet4 gz = aim_eto_rjet4_mul(inv_D,
                        aim_eto_rjet4_add(aim_eto_rjet4_scale(su * ct, gu),
                                          aim_eto_rjet4_scale(-cu * st, gt)));
                    phi[idx] = aim_eto_rjet4_scale(inv_sqrt_2pi, g);
                    sx[idx] = aim_eto_rjet4_scale(-rt_kin * inv_sqrt_2pi, gx);
                    sz[idx] = aim_eto_rjet4_scale(-rt_kin * inv_sqrt_2pi, gz);
                }
            }

            aim_eto_tjet4 Vj = aim_eto_tjet4_const(0.0);
            for (int32_t ir = 0; ir <= 4; ++ir)
                Vj.c[aim_eto_tjet4_index(ir, 0, 0)] = v_nuc.c[ir];
            const aim_eto_tjet4 Fj = aim_eto_tjet4_F();
            Vj = aim_eto_tjet4_add(Vj,
                aim_eto_tjet4_scale(-s->qe_eff, aim_eto_tjet4_mul_rjet(Fj, z)));
            const aim_eto_tjet4 Ej = aim_eto_tjet4_E(electronic_energy);
            const aim_eto_tjet4 VminusE = aim_eto_tjet4_add(Vj, aim_eto_tjet4_scale(-1.0, Ej));
            const aim_eto_tjet4 denom = aim_eto_tjet4_add(
                aim_eto_tjet4_add(Ej, aim_eto_tjet4_const(2.0 * c2)),
                aim_eto_tjet4_scale(-1.0, Vj));
            if (!s->is_nr && (!(denom.c[0] > 0.0) || !isfinite(denom.c[0]))) {
                rc = AIM_ERR_RANGE;
                break;
            }
            aim_eto_tjet4 kinetic = aim_eto_tjet4_const(0.5);
            if (!s->is_nr) {
                aim_eto_tjet4 inv_denom;
                rc = aim_eto_tjet4_inv(denom, &inv_denom);
                if (rc != AIM_OK) break;
                kinetic = aim_eto_tjet4_scale(c2, inv_denom);
            }

            for (int32_t i = 0; i < n; ++i) {
                for (int32_t j = i; j < n; ++j) {
                    const aim_eto_rjet4 upper = aim_eto_rjet4_mul(
                        measure, aim_eto_rjet4_mul(phi[i], phi[j]));
                    const aim_eto_rjet4 lower = aim_eto_rjet4_mul(measure,
                        aim_eto_rjet4_add(aim_eto_rjet4_mul(sx[i], sx[j]),
                                          aim_eto_rjet4_mul(sz[i], sz[j])));
                    const aim_eto_tjet4 term1 = aim_eto_tjet4_mul_rjet(VminusE, upper);
                    const aim_eto_tjet4 term2 = aim_eto_tjet4_mul_rjet(kinetic, lower);
                    const aim_eto_tjet4 integral = aim_eto_tjet4_add(term1, term2);
                    const size_t ab = (size_t)i * (size_t)n + (size_t)j;
                    const size_t ba = (size_t)j * (size_t)n + (size_t)i;
                    for (int32_t k = 0; k < AIM_ETO_MIXED_PARTIAL_COUNT; ++k) {
                        double *block = partial_out + (size_t)k * n2;
                        block[ab] += integral.c[k];
                        if (ba != ab) block[ba] += integral.c[k];
                    }
                }
            }
        }
    }

    free(phi); free(sx); free(sz);
    return rc;
}

static aim_eto_bijet3 aim_eto_vib_zeta_jet(const aim_eto_state_ctx *s, aim_eto_bijet3 a)
{
    if (s->cfg.zeta_scale > 0.0) return aim_eto_bijet3_const(s->cfg.zeta_scale);
    if (s->cfg.Z_B <= 0.0) return aim_eto_bijet3_scale(s->cfg.Z_A, a);
    const double za = fmax(s->cfg.Z_A, s->cfg.Z_B);
    const double zb = fmin(s->cfg.Z_A, s->cfg.Z_B);
    const double zsum = za + zb;
    const aim_eto_bijet3 decay = aim_eto_bijet3_exp(
        aim_eto_bijet3_scale(-0.5 * zsum, a));
    return aim_eto_bijet3_mul(a, aim_eto_bijet3_add(
        aim_eto_bijet3_const(za), aim_eto_bijet3_scale(zb, decay)));
}

static aim_eto_bijet3 aim_eto_vib_nuclear_term_jet(
    double charge, int finite_nucleus, double r_rms, aim_eto_bijet3 r)
{
    if (!(charge > 0.0)) return aim_eto_bijet3_const(0.0);
    if (finite_nucleus && r_rms > 0.0) {
        const double scale = sqrt(1.5) / r_rms;
        const aim_eto_bijet3 x = aim_eto_bijet3_scale(scale, r);
        aim_eto_bijet3 radial;
        if (x.c[0][0] < 1e-6) {
            const aim_eto_bijet3 x2 = aim_eto_bijet3_mul(x, x);
            radial = aim_eto_bijet3_scale(2.0 * scale / sqrt(AIM_ETO_PI),
                aim_eto_bijet3_add(aim_eto_bijet3_const(1.0),
                                   aim_eto_bijet3_scale(-1.0 / 3.0, x2)));
        } else {
            radial = aim_eto_bijet3_mul(aim_eto_bijet3_erf(x), aim_eto_bijet3_inv(r));
        }
        return aim_eto_bijet3_scale(-charge, radial);
    }
    return aim_eto_bijet3_scale(-charge, aim_eto_bijet3_inv(r));
}

/* Integrate three scalar contractions of F(E,R): c^T F c, c_R^T F c_R,
 * and c_R^T F c. The R/E jets differentiate the prolate integrands at fixed
 * (u,theta); quadrature is only the numerical integration rule. */
static int32_t aim_eto_vib_pencil_contractions(
    const aim_eto_state_ctx *s, const aim_eto_rknot *k, aim_eto_bijet3 contractions[3])
{
    if (!s || !k || !contractions || s->nb_spatial <= 0 || s->nb_spatial > AIM_ETO_COEFS)
        return AIM_ERR_ARG;
    for (int pair = 0; pair < 3; ++pair) contractions[pair] = aim_eto_bijet3_const(0.0);

    const double electronic_energy = k->Eg - 1.0 / k->R;
    const aim_eto_bijet3 Rj = aim_eto_bijet3_R(s->R);
    const aim_eto_bijet3 Ej = aim_eto_bijet3_E(electronic_energy);
    const aim_eto_bijet3 a_j = aim_eto_bijet3_scale(0.5, Rj);
    const aim_eto_bijet3 zeta_j = aim_eto_vib_zeta_jet(s, a_j);
    const double inv_sqrt_2pi = 1.0 / sqrt(2.0 * AIM_ETO_PI);
    const double rt_kin = sqrt(s->kin_scale);

    for (int32_t iu = 0; iu < s->nu_q; ++iu) {
        const double u = s->u_q[iu];
        const double cu = cosh(u), su = sinh(u);
        const aim_eto_bijet3 y_factor = aim_eto_bijet3_scale(2.0 * (cu - 1.0), zeta_j);
        const aim_eto_bijet3 yu_factor = aim_eto_bijet3_scale(2.0 * su, zeta_j);
        for (int32_t it = 0; it < s->nt_q; ++it) {
            const double th = s->th_q[it];
            const double ct = cos(th), st = sin(th);
            const double angular_jac = (cu * cu - ct * ct) * su * st *
                                       s->w_u[iu] * s->w_th[it];
            const aim_eto_bijet3 a2 = aim_eto_bijet3_mul(a_j, a_j);
            const aim_eto_bijet3 measure = aim_eto_bijet3_scale(
                2.0 * AIM_ETO_PI * angular_jac, aim_eto_bijet3_mul(a2, a_j));
            const aim_eto_bijet3 rA_j = aim_eto_bijet3_scale(cu + ct, a_j);
            const aim_eto_bijet3 rB_j = aim_eto_bijet3_scale(cu - ct, a_j);
            const aim_eto_bijet3 Vj = aim_eto_bijet3_add(
                aim_eto_vib_nuclear_term_jet(s->cfg.Z_A, s->cfg.finite_nucleus, s->r_rms_A, rA_j),
                aim_eto_vib_nuclear_term_jet(s->cfg.Z_B, s->cfg.finite_nucleus, s->r_rms_B, rB_j));
            const aim_eto_bijet3 denom = aim_eto_bijet3_add(
                aim_eto_bijet3_add(Ej, aim_eto_bijet3_const(2.0 * s->c_eff * s->c_eff)),
                aim_eto_bijet3_scale(-1.0, Vj));
            if (!s->is_nr && (!(denom.c[0][0] > 0.0) || !isfinite(denom.c[0][0])))
                return AIM_ERR_RANGE;
            const aim_eto_bijet3 kinetic_factor = s->is_nr
                ? aim_eto_bijet3_const(0.5)
                : aim_eto_bijet3_scale(s->c_eff * s->c_eff, aim_eto_bijet3_inv(denom));
            const aim_eto_bijet3 D = aim_eto_bijet3_scale(cu * cu - ct * ct, a_j);
            const aim_eto_bijet3 inv_D = aim_eto_bijet3_inv(D);
            double angular[AIM_ETO_MAX_ETA], angular_t[AIM_ETO_MAX_ETA];
            aim_eto_prolate_angular(s->n_eta, 0, th, angular, angular_t);

            aim_eto_bijet3 p_c = aim_eto_bijet3_const(0.0);
            aim_eto_bijet3 p_d = aim_eto_bijet3_const(0.0);
            aim_eto_bijet3 sx_c = aim_eto_bijet3_const(0.0);
            aim_eto_bijet3 sx_d = aim_eto_bijet3_const(0.0);
            aim_eto_bijet3 sz_c = aim_eto_bijet3_const(0.0);
            aim_eto_bijet3 sz_d = aim_eto_bijet3_const(0.0);
            for (int32_t p = 0; p < s->n_xi; ++p) {
                const aim_eto_bijet3 y = y_factor;
                const aim_eto_bijet3 ex = aim_eto_bijet3_exp(aim_eto_bijet3_scale(-0.5, y));
                const aim_eto_bijet3 lag = aim_eto_bijet3_laguerre(p, 0.0, y);
                const aim_eto_bijet3 radial = aim_eto_bijet3_mul(ex, lag);
                aim_eto_bijet3 radial_y = aim_eto_bijet3_scale(-0.5, lag);
                if (p > 0) {
                    radial_y = aim_eto_bijet3_add(radial_y,
                        aim_eto_bijet3_scale(-1.0,
                            aim_eto_bijet3_laguerre(p - 1, 1.0, y)));
                }
                radial_y = aim_eto_bijet3_mul(ex, radial_y);
                const aim_eto_bijet3 radial_u = aim_eto_bijet3_mul(radial_y, yu_factor);
                for (int32_t q = 0; q < s->n_eta; ++q) {
                    const int32_t idx = p * s->n_eta + q;
                    const aim_eto_bijet3 g = aim_eto_bijet3_scale(angular[q], radial);
                    const aim_eto_bijet3 gu = aim_eto_bijet3_scale(angular[q], radial_u);
                    const aim_eto_bijet3 gt = aim_eto_bijet3_scale(angular_t[q], radial);
                    const aim_eto_bijet3 gx = aim_eto_bijet3_mul(inv_D,
                        aim_eto_bijet3_add(aim_eto_bijet3_scale(cu * st, gu),
                                           aim_eto_bijet3_scale(su * ct, gt)));
                    const aim_eto_bijet3 gz = aim_eto_bijet3_mul(inv_D,
                        aim_eto_bijet3_add(aim_eto_bijet3_scale(su * ct, gu),
                                           aim_eto_bijet3_scale(-cu * st, gt)));
                    const aim_eto_bijet3 Pj = aim_eto_bijet3_scale(inv_sqrt_2pi, g);
                    const aim_eto_bijet3 Sxj = aim_eto_bijet3_scale(-rt_kin * inv_sqrt_2pi, gx);
                    const aim_eto_bijet3 Szj = aim_eto_bijet3_scale(-rt_kin * inv_sqrt_2pi, gz);
                    p_c = aim_eto_bijet3_add(p_c,
                        aim_eto_bijet3_scale(k->coeff[0][idx], Pj));
                    p_d = aim_eto_bijet3_add(p_d,
                        aim_eto_bijet3_scale(k->dcoeff_dR[0][idx], Pj));
                    sx_c = aim_eto_bijet3_add(sx_c,
                        aim_eto_bijet3_scale(k->coeff[0][idx], Sxj));
                    sx_d = aim_eto_bijet3_add(sx_d,
                        aim_eto_bijet3_scale(k->dcoeff_dR[0][idx], Sxj));
                    sz_c = aim_eto_bijet3_add(sz_c,
                        aim_eto_bijet3_scale(k->coeff[0][idx], Szj));
                    sz_d = aim_eto_bijet3_add(sz_d,
                        aim_eto_bijet3_scale(k->dcoeff_dR[0][idx], Szj));
                }
            }

            const aim_eto_bijet3 left_p[3] = {p_c, p_d, p_d};
            const aim_eto_bijet3 right_p[3] = {p_c, p_d, p_c};
            const aim_eto_bijet3 left_x[3] = {sx_c, sx_d, sx_d};
            const aim_eto_bijet3 right_x[3] = {sx_c, sx_d, sx_c};
            const aim_eto_bijet3 left_z[3] = {sz_c, sz_d, sz_d};
            const aim_eto_bijet3 right_z[3] = {sz_c, sz_d, sz_c};
            for (int pair = 0; pair < 3; ++pair) {
                const aim_eto_bijet3 upper = aim_eto_bijet3_mul(left_p[pair], right_p[pair]);
                const aim_eto_bijet3 lower = aim_eto_bijet3_add(
                    aim_eto_bijet3_mul(left_x[pair], right_x[pair]),
                    aim_eto_bijet3_mul(left_z[pair], right_z[pair]));
                const aim_eto_bijet3 electronic = aim_eto_bijet3_add(
                    aim_eto_bijet3_mul(aim_eto_bijet3_add(Vj,
                        aim_eto_bijet3_scale(-1.0, Ej)), upper),
                    aim_eto_bijet3_mul(kinetic_factor, lower));
                contractions[pair] = aim_eto_bijet3_add(contractions[pair],
                    aim_eto_bijet3_mul(measure, electronic));
            }
        }
    }
    return AIM_OK;
}

/* Stationary derivatives of F(E,R)c=0. Eliminating c_RR from the third
 * derivative is the response identity in Helgaker and Jørgensen (1988),
 * Advances in Quantum Chemistry 19, Eqs. (117)-(118). */
static int32_t aim_eto_vib_energy_jets_at(
    aim_ctx *ctx, const aim_eto_dm_config *cfg_in, double R,
    double *E2_total_out, double *E3_total_out)
{
    if (!cfg_in || !E2_total_out || !E3_total_out || !isfinite(R) || !(R > 0.0))
        return AIM_ERR_ARG;
    aim_eto_dm_config cfg = *cfg_in;
    cfg.R_bohr = R;
    cfg.m_max = 0;
    aim_eto_state_ctx state;
    int32_t rc = aim_eto_setup_ctx(ctx, &cfg, &state);
    if (rc != AIM_OK) return rc;

    aim_eto_eigenspace ground = {0};
    rc = aim_eto_solve_system_eig(&state, 0, &ground);
    if (rc == AIM_OK) {
        double min_gap = INFINITY;
        for (int32_t m = 0; m < ground.nk; ++m) {
            if (m == ground.sel_idx) continue;
            const double gap = fabs(ground.evals[m] - ground.E0);
            if (gap < min_gap) min_gap = gap;
        }
        const double gap_floor = 1e-10 * (1.0 + fabs(ground.E0));
        if (ground.sel_idx != 0 || !ground.scalar || !(ground.nk > 0) ||
            (isfinite(min_gap) && !(min_gap > gap_floor))) rc = AIM_ERR_PRECISION;
    }
    aim_eto_eigenspace_free(&ground);
    if (rc != AIM_OK) {
        aim_eto_free_ctx(&state);
        return rc;
    }

    aim_eto_rknot knot;
    memset(&knot, 0, sizeof(knot));
    rc = aim_joint_states(&state, &knot);
    if (rc != AIM_OK) {
        aim_eto_free_ctx(&state);
        return rc;
    }
    aim_eto_bijet3 contraction[3];
    rc = aim_eto_vib_pencil_contractions(&state, &knot, contraction);
    if (rc == AIM_OK) {
        const double denominator = -aim_eto_bijet3_derivative(contraction[0], 0, 1);
        const double E1 = knot.dE_elec_dR[0];
        if (!(denominator > 0.0) || !isfinite(denominator)) {
            rc = AIM_ERR_PRECISION;
        } else {
            const double E1_check = aim_eto_bijet3_derivative(contraction[0], 1, 0) / denominator;
            if (!isfinite(E1_check) || fabs(E1_check - E1) > 2e-8 * (1.0 + fabs(E1))) {
                rc = AIM_ERR_PRECISION;
            } else {
            const double F_RR = aim_eto_bijet3_derivative(contraction[0], 2, 0);
            const double F_RE = aim_eto_bijet3_derivative(contraction[0], 1, 1);
            const double F_EE = aim_eto_bijet3_derivative(contraction[0], 0, 2);
            const double A2_cc = F_RR + 2.0 * E1 * F_RE + E1 * E1 * F_EE;
            const double F0_dd = aim_eto_bijet3_derivative(contraction[1], 0, 0);
            const double E2 = (A2_cc - 2.0 * F0_dd) / denominator;

            const double F_RRR = aim_eto_bijet3_derivative(contraction[0], 3, 0);
            const double F_RRE = aim_eto_bijet3_derivative(contraction[0], 2, 1);
            const double F_REE = aim_eto_bijet3_derivative(contraction[0], 1, 2);
            const double F_EEE = aim_eto_bijet3_derivative(contraction[0], 0, 3);
            /* Keep the unsimplified stationary formula: the explicit E2 terms
             * cancel only after the physical normalization response identity
             * c_R^T F_E c = -1/2 c^T(F_RE + E1 F_EE)c is established. */
            const double A3_cc = F_RRR + 3.0 * E1 * F_RRE +
                3.0 * E1 * E1 * F_REE + E1 * E1 * E1 * F_EEE +
                3.0 * E2 * (F_RE + E1 * F_EE);
            const double F1_dd = aim_eto_bijet3_derivative(contraction[1], 1, 0) +
                E1 * aim_eto_bijet3_derivative(contraction[1], 0, 1);
            const double A2_dc = aim_eto_bijet3_derivative(contraction[2], 2, 0) +
                2.0 * E1 * aim_eto_bijet3_derivative(contraction[2], 1, 1) +
                E1 * E1 * aim_eto_bijet3_derivative(contraction[2], 0, 2);
            const double F_E_dc = aim_eto_bijet3_derivative(contraction[2], 0, 1);
            const double E3 = (A3_cc + 6.0 * F1_dd + 6.0 * A2_dc +
                               6.0 * E2 * F_E_dc) / denominator;
            const double E2_total = E2 + 2.0 / (R * R * R);
            const double E3_total = E3 - 6.0 / (R * R * R * R);
            if (!isfinite(E2_total) || !isfinite(E3_total)) rc = AIM_ERR_RANGE;
            else {
                *E2_total_out = E2_total;
                *E3_total_out = E3_total;
            }
            }
        }
    }
    aim_eto_free_ctx(&state);
    return rc;
}

/* Exact scalar axial field response differentiated twice with respect to R.
 * The partial pencil integrals are differentiated at fixed prolate coordinates
 * before the existing state quadrature integrates them. The explicit clamped
 * nuclear repulsion and nuclear field-origin terms have zero RRFF derivative. */
static int32_t aim_eto_vib_axial_mixed_jet_at(
    aim_ctx *ctx, const aim_eto_dm_config *cfg_in, double R,
    double *E_RRFF_out, double *alpha_axial_out)
{
    if (!cfg_in || !E_RRFF_out || !alpha_axial_out || !isfinite(R) || !(R > 0.0))
        return AIM_ERR_ARG;
    aim_eto_dm_config cfg = *cfg_in;
    cfg.R_bohr = R;
    cfg.m_max = 0;
    memset(cfg.e_field_au, 0, sizeof(cfg.e_field_au));
    memset(cfg.b_field_au, 0, sizeof(cfg.b_field_au));
    memset(cfg.gauge_origin_bohr, 0, sizeof(cfg.gauge_origin_bohr));
    aim_eto_state_ctx state;
    int32_t rc = aim_eto_setup_ctx(ctx, &cfg, &state);
    if (rc != AIM_OK) return rc;

    aim_eto_eigenspace ground = {0};
    rc = aim_eto_solve_system_eig(&state, 0, &ground);
    if (rc == AIM_OK) {
        double min_gap = INFINITY;
        for (int32_t m = 0; m < ground.nk; ++m) {
            if (m == ground.sel_idx) continue;
            const double gap = fabs(ground.evals[m] - ground.E0);
            if (gap < min_gap) min_gap = gap;
        }
        const double gap_floor = 1e-10 * (1.0 + fabs(ground.E0));
        if (ground.sel_idx != 0 || !ground.scalar || !(ground.nk > 0) ||
            (isfinite(min_gap) && !(min_gap > gap_floor))) rc = AIM_ERR_PRECISION;
    }
    if (rc != AIM_OK) {
        aim_eto_eigenspace_free(&ground);
        aim_eto_free_ctx(&state);
        return rc;
    }
    const int32_t n = state.nb_spatial;
    if (n <= 0 || n > AIM_ETO_MIXED_MAX_DIM) {
        aim_eto_eigenspace_free(&ground);
        aim_eto_free_ctx(&state);
        return AIM_ERR_UNSUPPORTED;
    }
    const size_t n2 = (size_t)n * (size_t)n;
    double *partial = (double *)calloc((size_t)AIM_ETO_MIXED_PARTIAL_COUNT * n2, sizeof(double));
    double *c0 = (double *)calloc((size_t)n, sizeof(double));
    double *c_response = (double *)calloc((size_t)AIM_ETO_MIXED_BIVAR_COUNT * (size_t)n, sizeof(double));
    double *e_response = (double *)calloc((size_t)AIM_ETO_MIXED_BIVAR_COUNT, sizeof(double));
    if (!partial || !c0 || !c_response || !e_response) {
        free(partial); free(c0); free(c_response); free(e_response);
        aim_eto_eigenspace_free(&ground);
        aim_eto_free_ctx(&state);
        return AIM_ERR_NOMEM;
    }
    for (int32_t i = 0; i < n; ++i) c0[i] = state.c_re[2 * (size_t)i];
    rc = aim_eto_vib_mixed_pencil_partials(&state, ground.E0, partial);
    double d4 = 0.0;
    if (rc == AIM_OK)
        rc = aim_eto_stationary_pencil_jet_rrff(
            n, partial, c0, c_response, e_response, &d4);
    if (rc == AIM_OK) {
        const int32_t i_ff = aim_eto_mixed_bivar_index(0, 2);
        const double E_FF = 2.0 * e_response[i_ff];
        const double alpha = -E_FF;
        if (!isfinite(E_FF) || !isfinite(d4) || !isfinite(alpha)) rc = AIM_ERR_RANGE;
        else {
            *E_RRFF_out = d4;
            *alpha_axial_out = alpha;
        }
    }
    free(partial); free(c0); free(c_response); free(e_response);
    aim_eto_eigenspace_free(&ground);
    aim_eto_free_ctx(&state);
    return rc;
}

static int32_t aim_eto_vib_total_gradient_at(
    aim_ctx *ctx, const aim_eto_dm_config *cfg_in, double R, double *gradient_out)
{
    if (!cfg_in || !gradient_out || !isfinite(R) || !(R > 0.0)) return AIM_ERR_ARG;
    aim_eto_dm_config cfg = *cfg_in;
    cfg.R_bohr = R;
    aim_eto_state_ctx state;
    int32_t rc = aim_eto_setup_ctx(ctx, &cfg, &state);
    if (rc != AIM_OK) return rc;

    aim_eto_rknot knot;
    memset(&knot, 0, sizeof(knot));
    rc = aim_joint_states(&state, &knot);
    if (rc == AIM_OK) {
        /* aim_joint_states differentiates the electronic generalized eigenvalue
         * including its overlap metric and first-order state response. Add the
         * explicit derivative of the clamped unit-charge nuclear repulsion. */
        *gradient_out = knot.dE_elec_dR[0] - 1.0 / (R * R);
        if (!isfinite(*gradient_out)) rc = AIM_ERR_RANGE;
    }
    aim_eto_free_ctx(&state);
    return rc;
}

static int32_t aim_eto_vib_analytic_equilibrium(
    aim_ctx *ctx, const aim_eto_dm_config *cfg, double *R_eq_out)
{
    if (!cfg || !R_eq_out) return AIM_ERR_ARG;
    const double R_min = 1.8, R_max = 2.2;
    double g_min = 0.0, g_max = 0.0;
    int32_t rc = aim_eto_vib_total_gradient_at(ctx, cfg, R_min, &g_min);
    if (rc == AIM_OK) rc = aim_eto_vib_total_gradient_at(ctx, cfg, R_max, &g_max);
    if (rc != AIM_OK) return rc;
    if (g_min > 0.0 || g_max < 0.0) return AIM_ERR_CONVERGE;
    if (g_min == 0.0) { *R_eq_out = R_min; return AIM_OK; }
    if (g_max == 0.0) { *R_eq_out = R_max; return AIM_OK; }

    double lo = R_min, hi = R_max;
    for (int32_t it = 0; it < 64; ++it) {
        const double mid = lo + 0.5 * (hi - lo);
        if (mid == lo || mid == hi) break;
        double g_mid = 0.0;
        rc = aim_eto_vib_total_gradient_at(ctx, cfg, mid, &g_mid);
        if (rc != AIM_OK) return rc;
        if (g_mid == 0.0) {
            lo = hi = mid;
            break;
        }
        if (g_mid < 0.0) lo = mid;
        else hi = mid;
        if (hi - lo <= 8.0 * DBL_EPSILON * fmax(1.0, fabs(mid))) break;
    }
    *R_eq_out = lo + 0.5 * (hi - lo);
    return isfinite(*R_eq_out) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_joint_probe_response(aim_ctx *ctx, aim_eto_dm_config cfg, double qe, aim_eto_rknot *k)
{
    aim_eto_dm_result r0;
    cfg.m_max = 1;
    cfg.n_xi = 8;
    cfg.n_eta = 5;
    int32_t rc = aim_eto_run_dm_internal(ctx, &cfg, 1, &r0);
    if (rc != AIM_OK) return rc;
    k->sigA = r0.sigma_iso_A_ppm;
    k->sigB = r0.sigma_iso_B_ppm;

    aim_eto_stark_result sr;
    rc = aim_eto_eval_stark_response(ctx, &cfg, 0, &sr);
    if (rc != AIM_OK) return rc;
    k->at_tot = qe * qe * sr.alpha_au;

    cfg.m_max = 0;
    cfg.n_xi = 9;
    cfg.n_eta = 6;
    rc = aim_eto_eval_stark_response(ctx, &cfg, 2, &sr);
    if (rc != AIM_OK) return rc;
    double alpha_par = qe * qe * sr.alpha_au;
    k->ap_rest = alpha_par - 2.0 * qe * qe * k->z_gu * k->z_gu / (k->Eu - k->Eg);
    return AIM_OK;
}

typedef struct {
    double v[2][4], dx[2][4], dy[2][4], dz[2][4];
    double dr[2][4], tx[2][4], ty[2][4];
} aim_joint_derivatives;

static void aim_joint_derivs(const aim_eto_state_ctx *s, const aim_eto_rknot *kn,
                             double x, double z, aim_joint_derivatives *d)
{
    memset(d, 0, sizeof(*d));
    aim_joint_point_jet(s, kn, x, z, 1, d->v, NULL, d->dx, d->dy, d->dz, d->dr);
    for (int ch = 0; ch < 2; ++ch) {
        /* Rotation of the internuclear axis towards x or y at fixed
         * electron position. Rotate the lower-component vector too. */
        for (int j = 0; j < 4; ++j)
            d->tx[ch][j] = x * d->dz[ch][j] - z * d->dx[ch][j];
        d->tx[ch][1] += d->v[ch][3];
        d->tx[ch][3] -= d->v[ch][1];
        d->ty[ch][2] = d->v[ch][3] - z * d->dy[ch][2];
    }
}

static int32_t aim_eto_compute_rknot(aim_ctx *ctx, double R, double mA, double mB, double c_au,
                                     int32_t finite_nucleus, int32_t compute_response,
                                     aim_eto_rknot *kn, aim_eto_state_ctx *state)
{
    memset(kn, 0, sizeof(*kn));
    memset(state, 0, sizeof(*state));
    aim_eto_dm_config cfg;
    aim_eto_dm_config_default(&cfg);
    cfg.R_bohr = R;
    cfg.mass_A_me = mA;
    cfg.mass_B_me = mB;
    cfg.c_au = c_au;
    cfg.finite_nucleus = finite_nucleus;
    cfg.m_max = 0;
    cfg.n_xi = 9;
    cfg.n_eta = 6;
    double mu = mA * mB / (mA + mB);
    int32_t rc = aim_eto_setup_ctx(ctx, &cfg, state);
    if (rc == AIM_OK) rc = aim_joint_states(state, kn);
    if (rc != AIM_OK) {
        aim_eto_free_ctx(state);
        return rc;
    }
    const aim_eto_state_ctx *s = state;
    for (int iu = 0; iu < s->nu_q; ++iu) {
        double cx = cosh(s->u_q[iu]), sx = sinh(s->u_q[iu]);
        for (int it = 0; it < s->nt_q; ++it) {
            double ct = cos(s->th_q[it]), st = sin(s->th_q[it]);
            double x = s->a * sx * st, z = s->a * cx * ct;
            double w = 2.0 * AIM_ETO_PI * pow(s->a, 3) * (cx * cx - ct * ct) * sx * st * s->w_u[iu] * s->w_th[it];
            aim_joint_derivatives d;
            aim_joint_derivs(s, kn, x, z, &d);
            double V = aim_eto_eval_nuc_pot(s, x, 0, z, s->a * (cx + ct), s->a * (cx - ct));
            for (int ch = 0; ch < 2; ++ch) {
                double rho = aim_joint_dot(d.v[ch], d.v[ch]);
                double p2 = aim_joint_dot(d.dx[ch], d.dx[ch]) + aim_joint_dot(d.dy[ch], d.dy[ch]) +
                            aim_joint_dot(d.dz[ch], d.dz[ch]);
                double d2 = aim_joint_dot(d.dr[ch], d.dr[ch]) +
                            (aim_joint_dot(d.tx[ch], d.tx[ch]) + aim_joint_dot(d.ty[ch], d.ty[ch])) / (R * R);
                double p2_upper = d.dx[ch][0] * d.dx[ch][0] + d.dz[ch][0] * d.dz[ch][0];
                double lower2 = d.v[ch][1] * d.v[ch][1] + d.v[ch][3] * d.v[ch][3];
                double kinetic =
                    s->is_nr ? 0.5 * p2_upper
                             : 2 * s->c_eff *
                                   (d.v[ch][1] * d.dx[ch][0] + d.v[ch][3] * d.dz[ch][0] - s->c_eff * lower2);
                kn->Te[ch] += w * kinetic;
                kn->Ve[ch] += w * V * rho;
                kn->z_diag[ch] += w * z * rho;
                kn->small_frac[ch] += w * (d.v[ch][1] * d.v[ch][1] + d.v[ch][3] * d.v[ch][3]);
                kn->dboc[ch] += w * (0.25 * p2 + d2) / (2 * mu);
            }
            double overlap_gu = aim_joint_dot(d.v[0], d.v[1]);
            double lower_gu = d.v[0][1] * d.v[1][1] + d.v[0][3] * d.v[1][3];
            double kinetic_gu = s->is_nr ? 0.5 * (d.dx[0][0] * d.dx[1][0] + d.dz[0][0] * d.dz[1][0]) :
                s->c_eff * (d.v[0][1] * d.dx[1][0] + d.v[1][1] * d.dx[0][0] +
                    d.v[0][3] * d.dz[1][0] + d.v[1][3] * d.dz[0][0] - 2 * s->c_eff * lower_gu);
            kn->Te_gu += w * kinetic_gu;
            kn->Ve_gu += w * V * overlap_gu;
            kn->small_gu += w * lower_gu;
            kn->z_gu += w * z * overlap_gu;
            for (int atom = 0; atom < 2; ++atom) {
                double inv_r = 1.0 / (s->a * (atom == 0 ? cx + ct : cx - ct));
                kn->inv_radius[atom][0] += w * inv_r * aim_joint_dot(d.v[0], d.v[0]);
                kn->inv_radius[atom][1] += w * inv_r * overlap_gu;
                kn->inv_radius[atom][2] += w * inv_r * aim_joint_dot(d.v[1], d.v[1]);
            }
            kn->p_gu += 0.5 * w * (aim_joint_dot(d.v[0], d.dz[1]) - aim_joint_dot(d.v[1], d.dz[0]));
            kn->w_gu_sym += 0.5 * w *
                            (aim_joint_dot(d.dr[0], d.dz[1]) + aim_joint_dot(d.dr[1], d.dz[0]) +
                             (aim_joint_dot(d.tx[0], d.dx[1]) + aim_joint_dot(d.tx[1], d.dx[0]) +
                              aim_joint_dot(d.ty[0], d.dy[1]) + aim_joint_dot(d.ty[1], d.dy[0])) /
                                 R);
        }
    }
    if (!compute_response) return AIM_OK;
    rc = aim_joint_probe_response(ctx, cfg, 1.0 + 1.0 / (mA + mB + 1.0), kn);
    if (rc != AIM_OK) aim_eto_free_ctx(state);
    return rc;
}

/* Non-singular closed-form on-axis (x = 0, z) spinor jet in prolate coordinates
 * (xi, eta) for arbitrary channel states.  force_branch < 0 chooses |z| < a
 * automatically; 1 forces the inner foci-segment branch (xi = 1) and 0 forces
 * the outer axial ray branch (|eta| = 1). */
typedef struct aim_joint_ax_spinor {
    double v0, v0_z, v0_zz, v0_xx;
    double v1_x;
    double v3, v3_z, v3_zz, v3_xx;
} aim_joint_ax_spinor;

typedef struct aim_joint_ax_pair {
    double val, dz, dzz, dxx;
} aim_joint_ax_pair;

static void aim_joint_axis_nuc_pot(
    const aim_eto_state_ctx *sc, double z,
    double *V_out, double *Vz_out, double *Vzz_out, double *Vxx_out)
{
    double V = 0.0, Vz = 0.0, Vzz = 0.0, Vxx = 0.0;
    const double charges[2] = {sc->cfg.Z_A, sc->cfg.Z_B};
    const double z_pos[2] = {-sc->a, sc->a};
    const double rms[2] = {sc->r_rms_A, sc->r_rms_B};
    const double inv_sqrt_pi = 1.0 / sqrt(AIM_ETO_PI);
    for (int c = 0; c < 2; ++c) {
        if (!(charges[c] > 0.0)) continue;
        double dz_c = z - z_pos[c];
        double r0 = fabs(dz_c);
        double sgn_c = (dz_c >= 0.0) ? 1.0 : -1.0;
        double fc = 0.0, fc_p = 0.0, fc_p_r = 0.0, fc_pp = 0.0;
        if (sc->cfg.finite_nucleus && rms[c] > 0.0) {
            double rt = sqrt(1.5) / rms[c];
            double u = rt * r0;
            if (u < 1e-4) {
                double u2 = u * u, u4 = u2 * u2, u6 = u4 * u2;
                double c1 = 2.0 * rt * inv_sqrt_pi;
                double c3 = c1 * rt * rt;
                fc = c1 * (1.0 - u2 / 3.0 + u4 / 10.0 - u6 / 42.0);
                fc_p_r = c3 * (-2.0 / 3.0 + 2.0 * u2 / 5.0 - u4 / 7.0);
                fc_p = dz_c * fc_p_r;
                fc_pp = c3 * (-2.0 / 3.0 + 6.0 * u2 / 5.0 - 5.0 * u4 / 7.0);
                /* fc_p already includes dz_c sign when u < 1e-4 */
                V   -= charges[c] * fc;
                Vz  -= charges[c] * fc_p;
                Vzz -= charges[c] * fc_pp;
                Vxx -= charges[c] * fc_p_r;
                continue;
            }
            double r_safe = (r0 > 1e-13) ? r0 : 1e-13;
            double e = 2.0 * rt * inv_sqrt_pi * exp(-u * u);
            fc = erf(rt * r_safe) / r_safe;
            fc_p = (e - fc) / r_safe;
            fc_p_r = fc_p / r_safe;
            fc_pp = (-2.0 * rt * rt * e - 2.0 * fc_p) / r_safe;
        } else {
            double r_safe = (r0 > 1e-13) ? r0 : 1e-13;
            double inv_r = 1.0 / r_safe;
            double inv_r2 = inv_r * inv_r;
            fc = inv_r;
            fc_p = -inv_r2;
            fc_p_r = -inv_r2 * inv_r;
            fc_pp = 2.0 * inv_r2 * inv_r;
        }
        V   -= charges[c] * fc;
        Vz  -= charges[c] * sgn_c * fc_p;
        Vzz -= charges[c] * fc_pp;
        Vxx -= charges[c] * fc_p_r;
    }
    *V_out = V;
    *Vz_out = Vz;
    *Vzz_out = Vzz;
    *Vxx_out = Vxx;
}

static void aim_joint_axis_ch_jet(
    const aim_eto_state_ctx *sc, const aim_eto_rknot *k,
    double z, int force_branch, aim_joint_ax_spinor out[2])
{
    int between = (force_branch < 0) ? (fabs(z) < sc->a) : (force_branch != 0);
    double xi = between ? 1.0 : fmax(1.0, fabs(z) / sc->a);
    double eta = between ? fmax(-1.0, fmin(1.0, z / sc->a)) : (z >= 0.0 ? 1.0 : -1.0);

    double R[AIM_ETO_MAX_XI][4];
    double y = 2.0 * sc->zeta * (xi - 1.0), ex = exp(-0.5 * y);
    double z2 = 2.0 * sc->zeta, z4 = z2 * z2, z8 = z4 * z2;
    for (int p = 0; p < sc->n_xi; ++p) {
        double l0 = aim_eto_laguerre(p, 0.0, y);
        double l1 = (p >= 1) ? -aim_eto_laguerre(p - 1, 1.0, y) : 0.0;
        double l2 = (p >= 2) ?  aim_eto_laguerre(p - 2, 2.0, y) : 0.0;
        double l3 = (p >= 3) ? -aim_eto_laguerre(p - 3, 3.0, y) : 0.0;
        R[p][0] = ex * l0;
        R[p][1] = z2 * ex * (-0.5 * l0 + l1);
        R[p][2] = z4 * ex * (0.25 * l0 - l1 + l2);
        R[p][3] = z8 * ex * (-0.125 * l0 + 0.75 * l1 - 1.5 * l2 + l3);
    }

    double P[AIM_ETO_MAX_ETA][4];
    double p0 = 1.0, dp0 = 0.0, ddp0 = 0.0, tdp0 = 0.0;
    double p1 = eta, dp1 = 1.0, ddp1 = 0.0, tdp1 = 0.0;
    for (int q = 0; q < sc->n_eta; ++q) {
        double pq, dq, ddq, tdq;
        if (q == 0) {
            pq = p0; dq = dp0; ddq = ddp0; tdq = tdp0;
        } else if (q == 1) {
            pq = p1; dq = dp1; ddq = ddp1; tdq = tdp1;
        } else {
            double c1 = (double)(2 * q - 1), c2 = (double)(q - 1), inv_q = 1.0 / (double)q;
            pq  = (c1 * eta * p1 - c2 * p0) * inv_q;
            dq  = (c1 * (p1 + eta * dp1) - c2 * dp0) * inv_q;
            ddq = (c1 * (2.0 * dp1 + eta * ddp1) - c2 * ddp0) * inv_q;
            tdq = (c1 * (3.0 * ddp1 + eta * tdp1) - c2 * tdp0) * inv_q;
            p0 = p1; dp0 = dp1; ddp0 = ddp1; tdp0 = tdp1;
            p1 = pq; dp1 = dq;  ddp1 = ddq;  tdp1 = tdq;
        }
        double nrm = aim_eto_norm_plm(q, 0);
        P[q][0] = nrm * pq;
        P[q][1] = nrm * dq;
        P[q][2] = nrm * ddq;
        P[q][3] = nrm * tdq;
    }

    double V = 0.0, Vz = 0.0, Vzz = 0.0, Vxx = 0.0;
    if (!sc->is_nr) {
        aim_joint_axis_nuc_pot(sc, z, &V, &Vz, &Vzz, &Vxx);
    }

    double norm = 1.0 / sqrt(2.0 * AIM_ETO_PI);
    double inv_a = 1.0 / sc->a, inv_a2 = inv_a * inv_a, inv_a3 = inv_a2 * inv_a;
    double d_reg = between ? (1.0 - eta * eta) : (xi * xi - 1.0);
    double d_safe = (d_reg > 1e-14) ? d_reg : 1e-14;

    for (int ch = 0; ch < 2; ++ch) {
        double p = 0.0, px = 0.0, pe = 0.0, pxx = 0.0, pxe = 0.0, pee = 0.0, pxxx = 0.0, peee = 0.0;
        for (int ip = 0; ip < sc->n_xi; ++ip) {
            for (int iq = 0; iq < sc->n_eta; ++iq) {
                double c = norm * k->coeff[ch][ip * sc->n_eta + iq];
                p    += c * R[ip][0] * P[iq][0];
                px   += c * R[ip][1] * P[iq][0];
                pe   += c * R[ip][0] * P[iq][1];
                pxx  += c * R[ip][2] * P[iq][0];
                pxe  += c * R[ip][1] * P[iq][1];
                pee  += c * R[ip][0] * P[iq][2];
                pxxx += c * R[ip][3] * P[iq][0];
                peee += c * R[ip][0] * P[iq][3];
            }
        }
        double psi_z, psi_zz, psi_zzz, psi_xx, psi_zxx;
        if (between) {
            double num_xx = px - eta * pe;
            psi_z   = pe * inv_a;
            psi_zz  = pee * inv_a2;
            psi_zzz = peee * inv_a3;
            psi_xx  = num_xx * inv_a2 / d_safe;
            psi_zxx = ((pxe - pe - eta * pee) / d_safe + 2.0 * eta * num_xx / (d_safe * d_safe)) * inv_a3;
        } else {
            double num_xx = xi * px - eta * pe;
            psi_z   = eta * px * inv_a;
            psi_zz  = pxx * inv_a2;
            psi_zzz = eta * pxxx * inv_a3;
            psi_xx  = num_xx * inv_a2 / d_safe;
            psi_zxx = ((eta * (px + xi * pxx) - pxe) / d_safe -
                       2.0 * eta * xi * num_xx / (d_safe * d_safe)) * inv_a3;
        }
        double E = (ch == 0 ? k->Eg : k->Eu) - 1.0 / k->R;
        double gap = E + 2.0 * sc->c_eff * sc->c_eff - V;
        double b0 = sc->is_nr ? 0.0 : sc->c_eff / gap;
        double bz = sc->is_nr ? 0.0 : (b0 / gap) * Vz;
        double bzz = sc->is_nr ? 0.0 : (b0 / gap) * (Vzz + 2.0 * Vz * Vz / gap);
        double bxx = sc->is_nr ? 0.0 : (b0 / gap) * Vxx;

        out[ch].v0    = p;
        out[ch].v0_z  = psi_z;
        out[ch].v0_zz = psi_zz;
        out[ch].v0_xx = psi_xx;
        out[ch].v1_x  = b0 * psi_xx;
        out[ch].v3    = b0 * psi_z;
        out[ch].v3_z  = bz * psi_z + b0 * psi_zz;
        out[ch].v3_zz = bzz * psi_z + 2.0 * bz * psi_zz + b0 * psi_zzz;
        out[ch].v3_xx = bxx * psi_z + b0 * psi_zxx;
    }
}

static aim_joint_ax_pair aim_joint_axis_dot_jet(
    const aim_joint_ax_spinor ch[2], double ga, double ua, double gb, double ub)
{
    aim_joint_ax_spinor a = {
        ga * ch[0].v0    + ua * ch[1].v0,
        ga * ch[0].v0_z  + ua * ch[1].v0_z,
        ga * ch[0].v0_zz + ua * ch[1].v0_zz,
        ga * ch[0].v0_xx + ua * ch[1].v0_xx,
        ga * ch[0].v1_x  + ua * ch[1].v1_x,
        ga * ch[0].v3    + ua * ch[1].v3,
        ga * ch[0].v3_z  + ua * ch[1].v3_z,
        ga * ch[0].v3_zz + ua * ch[1].v3_zz,
        ga * ch[0].v3_xx + ua * ch[1].v3_xx
    };
    aim_joint_ax_spinor b = {
        gb * ch[0].v0    + ub * ch[1].v0,
        gb * ch[0].v0_z  + ub * ch[1].v0_z,
        gb * ch[0].v0_zz + ub * ch[1].v0_zz,
        gb * ch[0].v0_xx + ub * ch[1].v0_xx,
        gb * ch[0].v1_x  + ub * ch[1].v1_x,
        gb * ch[0].v3    + ub * ch[1].v3,
        gb * ch[0].v3_z  + ub * ch[1].v3_z,
        gb * ch[0].v3_zz + ub * ch[1].v3_zz,
        gb * ch[0].v3_xx + ub * ch[1].v3_xx
    };
    aim_joint_ax_pair r;
    r.val = a.v0 * b.v0 + a.v3 * b.v3;
    r.dz  = a.v0_z * b.v0 + a.v0 * b.v0_z + a.v3_z * b.v3 + a.v3 * b.v3_z;
    r.dzz = a.v0_zz * b.v0 + 2.0 * a.v0_z * b.v0_z + a.v0 * b.v0_zz +
            a.v3_zz * b.v3 + 2.0 * a.v3_z * b.v3_z + a.v3 * b.v3_zz;
    r.dxx = a.v0_xx * b.v0 + a.v0 * b.v0_xx + 2.0 * a.v1_x * b.v1_x +
            a.v3_xx * b.v3 + a.v3 * b.v3_xx;
    return r;
}

static void aim_joint_lagrange_R(int n, const aim_eto_rknot *k, double R, int *first_out,
                                 double c0[4], double c1[4], double c2[4])
{
    double h = k[1].R - k[0].R;
    int first = (int)floor((R - k[0].R) / h) - 1;
    if (first < 0) first = 0;
    if (first > n - 4) first = n - 4;
    *first_out = first;
    for (int j = 0; j < 4; ++j) {
        double r[3], denom = k[first + j].R;
        int m = 0;
        for (int i = 0; i < 4; ++i) {
            if (i == j) continue;
            r[m++] = R - k[first + i].R;
            denom *= (k[first + j].R - k[first + i].R);
        }
        double inv_d = 1.0 / denom;
        c0[j] = (r[0] * r[1] * r[2]) * inv_d;
        c1[j] = (r[1] * r[2] + r[0] * r[2] + r[0] * r[1]) * inv_d;
        c2[j] = 2.0 * (r[0] + r[1] + r[2]) * inv_d;
    }
}

static void aim_joint_axis_log_rho_jet(
    int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
    const double *cg, const double *cu, double R, double z,
    double *fR_out, double *fz_out, double *fRR_out, double *fRz_out, double *fzz_out, double *fxx_out)
{
    int first = 0;
    double c0[4], c1[4], c2[4];
    aim_joint_lagrange_R(n, k, R, &first, c0, c1, c2);

    double W0 = 0.0, W0_R = 0.0, W0_RR = 0.0, W0_z = 0.0, W0_Rz = 0.0, W0_zz = 0.0, W0_xx = 0.0;
    double W1_x = 0.0;
    double W3 = 0.0, W3_R = 0.0, W3_RR = 0.0, W3_z = 0.0, W3_Rz = 0.0, W3_zz = 0.0, W3_xx = 0.0;
    for (int j = 0; j < 4; ++j) {
        int idx = first + j;
        aim_joint_ax_spinor sp[2];
        aim_joint_axis_ch_jet(&s[idx], &k[idx], z, -1, sp);
        double g = cg[idx], u = cu[idx];
        double v0    = g * sp[0].v0    + u * sp[1].v0;
        double v0_z  = g * sp[0].v0_z  + u * sp[1].v0_z;
        double v0_zz = g * sp[0].v0_zz + u * sp[1].v0_zz;
        double v0_xx = g * sp[0].v0_xx + u * sp[1].v0_xx;
        double v1_x  = g * sp[0].v1_x  + u * sp[1].v1_x;
        double v3    = g * sp[0].v3    + u * sp[1].v3;
        double v3_z  = g * sp[0].v3_z  + u * sp[1].v3_z;
        double v3_zz = g * sp[0].v3_zz + u * sp[1].v3_zz;
        double v3_xx = g * sp[0].v3_xx + u * sp[1].v3_xx;
        W0    += c0[j] * v0;
        W0_R  += c1[j] * v0;
        W0_RR += c2[j] * v0;
        W0_z  += c0[j] * v0_z;
        W0_Rz += c1[j] * v0_z;
        W0_zz += c0[j] * v0_zz;
        W0_xx += c0[j] * v0_xx;
        W1_x  += c0[j] * v1_x;
        W3    += c0[j] * v3;
        W3_R  += c1[j] * v3;
        W3_RR += c2[j] * v3;
        W3_z  += c0[j] * v3_z;
        W3_Rz += c1[j] * v3_z;
        W3_zz += c0[j] * v3_zz;
        W3_xx += c0[j] * v3_xx;
    }
    double rho    = fmax(W0 * W0 + W3 * W3, 1e-300);
    double rho_R  = 2.0 * (W0 * W0_R + W3 * W3_R);
    double rho_RR = 2.0 * (W0_R * W0_R + W3_R * W3_R + W0 * W0_RR + W3 * W3_RR);
    double rho_z  = 2.0 * (W0 * W0_z + W3 * W3_z);
    double rho_Rz = 2.0 * (W0_R * W0_z + W3_R * W3_z + W0 * W0_Rz + W3 * W3_Rz);
    double rho_zz = 2.0 * (W0_z * W0_z + W3_z * W3_z + W0 * W0_zz + W3 * W3_zz);
    double rho_xx = 2.0 * (W0 * W0_xx + W3 * W3_xx + W1_x * W1_x);

    double fR = rho_R / rho, fz = rho_z / rho;
    *fR_out  = fR;
    *fz_out  = fz;
    *fRR_out = rho_RR / rho - fR * fR;
    *fRz_out = rho_Rz / rho - fR * fz;
    *fzz_out = rho_zz / rho - fz * fz;
    *fxx_out = rho_xx / rho;
}

/* The surface z=b(R,x) is invariant under ascent of the joint Cartesian
 * density in the inverse mass metric. x is the cylindrical radius around
 * the instantaneous internuclear axis. For a clamped slice n=1, only the
 * electron coordinates contribute. */
enum { AIM_SURF_X = 193, AIM_SURF_CHEB = 13 };
typedef struct {
    int n;
    double x[AIM_SURF_X];
    double *z;
    double *z1;
    double *z2;
} aim_joint_surface;

/* The radial electronic channels depend on R but are independent of the
 * applied field. Cache their three real spinor density products and exact
 * x/R partial derivatives on 13 Chebyshev-Gauss-Lobatto z-nodes in [-0.4, 0.4]. */
typedef struct {
    int n;
    double *terms; /* [n, AIM_SURF_X, AIM_SURF_CHEB, 9: {gg,gu,uu}, d_x{..}, d_R{..}] */
} aim_joint_density_cache;

static void aim_joint_density_cache_free(aim_joint_density_cache *cache)
{
    if (!cache) return;
    free(cache->terms);
    memset(cache, 0, sizeof(*cache));
}

static int32_t aim_joint_density_cache_build(int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
                                             aim_joint_density_cache *cache)
{
    if (!cache || n <= 0 || !s || !k) return AIM_ERR_ARG;
    memset(cache, 0, sizeof(*cache));
    size_t nx = (size_t)AIM_SURF_X, nz = (size_t)AIM_SURF_CHEB;
    if ((size_t)n > SIZE_MAX / nx || (size_t)n * nx > SIZE_MAX / nz) return AIM_ERR_RANGE;
    size_t n_grid = (size_t)n * nx * nz;
    if (n_grid > SIZE_MAX / (9u * sizeof(double))) return AIM_ERR_RANGE;
    double *terms = (double *)malloc(n_grid * 9u * sizeof(double));
    if (!terms) return AIM_ERR_NOMEM;

    double umax = asinh(18.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < AIM_SURF_X; ++j) {
            double x = sinh(umax * j / (AIM_SURF_X - 1));
            for (int p = 0; p < AIM_SURF_CHEB; ++p) {
                double z = 0.4 * cos(AIM_ETO_PI * (double)p / (double)(AIM_SURF_CHEB - 1));
                double v[2][4], dx[2][4], dr[2][4];
                aim_joint_point_jet(s + i, k + i, x, z, 1, v, NULL, dx, NULL, NULL, dr);
                size_t cell = (((size_t)i * nx + (size_t)j) * nz + (size_t)p) * 9u;
                terms[cell + 0] = aim_joint_dot(v[0], v[0]);
                terms[cell + 1] = aim_joint_dot(v[0], v[1]);
                terms[cell + 2] = aim_joint_dot(v[1], v[1]);
                terms[cell + 3] = 2.0 * aim_joint_dot(v[0], dx[0]);
                terms[cell + 4] = aim_joint_dot(dx[0], v[1]) + aim_joint_dot(v[0], dx[1]);
                terms[cell + 5] = 2.0 * aim_joint_dot(v[1], dx[1]);
                terms[cell + 6] = 2.0 * aim_joint_dot(v[0], dr[0]);
                terms[cell + 7] = aim_joint_dot(dr[0], v[1]) + aim_joint_dot(v[0], dr[1]);
                terms[cell + 8] = 2.0 * aim_joint_dot(v[1], dr[1]);
                for (int c = 0; c < 9; ++c) {
                    if (!isfinite(terms[cell + c])) {
                        free(terms);
                        return AIM_ERR_RANGE;
                    }
                }
            }
        }
    }
    cache->n = n;
    cache->terms = terms;
    return AIM_OK;
}

static void aim_joint_surface_cheb_z(const double *c, double z, double *f0, double *fz, double *fzz, double *fzzz)
{
    double u = z * 2.5;
    double v0 = 0.0, v1 = 0.0, v2 = 0.0, v3 = 0.0;
    aim_eto_cheb_eval3(AIM_SURF_CHEB, c, u, f0 ? &v0 : NULL, fz ? &v1 : NULL, fzz ? &v2 : NULL, fzzz ? &v3 : NULL);
    if (f0)   *f0   = v0;
    if (fz)   *fz   = v1 * 2.5;
    if (fzz)  *fzz  = v2 * 6.25;
    if (fzzz) *fzzz = v3 * 15.625;
}

static int32_t aim_joint_surface_solve(
    int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
    const double *cg, const double *cu, const double *dg, const double *du,
    const double *cg1, const double *cu1, const double *dg1, const double *du1,
    const double *cg2, const double *cu2, const double *dg2, const double *du2,
    int hd, int marginal, const aim_joint_density_cache *cache, aim_joint_surface *surf)
{
    if (cache && (!cache->terms || cache->n != n)) return AIM_ERR_ARG;
    memset(surf, 0, sizeof(*surf));
    surf->n = marginal ? 1 : n;
    size_t count = (size_t)surf->n * AIM_SURF_X;
    surf->z = (double *)calloc(count, sizeof(double));
    if (!surf->z) return AIM_ERR_NOMEM;
    double umax = asinh(18.0);
    for (int j = 0; j < AIM_SURF_X; ++j)
        surf->x[j] = sinh(umax * j / (AIM_SURF_X - 1));
    if (!hd) return AIM_OK;

    const int want_resp = (hd && !marginal && surf->n > 1 &&
                           cg1 && cu1 && dg1 && du1 && cg2 && cu2 && dg2 && du2) ? 1 : 0;
    if (want_resp) {
        surf->z1 = (double *)calloc(count, sizeof(double));
        surf->z2 = (double *)calloc(count, sizeof(double));
        if (!surf->z1 || !surf->z2) {
            free(surf->z1); free(surf->z2); free(surf->z);
            surf->z = surf->z1 = surf->z2 = NULL;
            return AIM_ERR_NOMEM;
        }
    }

    size_t cheb_sz = count * (size_t)AIM_SURF_CHEB;
    double *c_f0 = (double *)calloc(cheb_sz, sizeof(double));
    double *c_fx0 = (double *)calloc(cheb_sz, sizeof(double));
    double *c_fR0 = (surf->n > 1) ? (double *)calloc(cheb_sz, sizeof(double)) : NULL;
    double *c_resp = want_resp ? (double *)calloc(6u * cheb_sz, sizeof(double)) : NULL;
    int *jmax = (int *)calloc((size_t)surf->n, sizeof(*jmax));
    double *shell = (double *)calloc(count, sizeof(*shell));
    if (!c_f0 || !c_fx0 || (surf->n > 1 && !c_fR0) || (want_resp && !c_resp) || !jmax || !shell) {
        free(c_f0); free(c_fx0); free(c_fR0); free(c_resp); free(jmax); free(shell);
        free(surf->z1); free(surf->z2); free(surf->z);
        surf->z = surf->z1 = surf->z2 = NULL;
        return AIM_ERR_NOMEM;
    }

    double mA = s[0].mA, mB = s[0].mB;
    double d = surf->n > 1 ? 1.0 / mA + 1.0 / mB : 0.0, b = surf->n > 1 ? 0.5 * (1.0 / mA - 1.0 / mB) : 0.0;
    double a = 1.0 + 0.25 * d;
    int lo = 0, hi = surf->n - 1;
    const double tail_budget = 1e-8 / n;
    while (lo < hi && cg[lo] * cg[lo] + cu[lo] * cu[lo] < tail_budget) ++lo;
    while (hi > lo && cg[hi] * cg[hi] + cu[hi] * cu[hi] < tail_budget) --hi;

    for (int i = 0; i < n; ++i)
        for (int u = 0; u < s[i].nu_q; ++u) {
            double sx = sinh(s[i].u_q[u]), cx = cosh(s[i].u_q[u]);
            for (int it = 0; it < s[i].nt_q; ++it) {
                double ct = cos(s[i].th_q[it]), st = sin(s[i].th_q[it]);
                double x = s[i].a * sx * st, z = s[i].a * cx * ct;
                int j = (int)(asinh(x) * (AIM_SURF_X - 1) / umax);
                if (j >= AIM_SURF_X) j = AIM_SURF_X - 1;
                double w = 2.0 * AIM_ETO_PI * pow(s[i].a, 3) * (cx * cx - ct * ct) * sx * st * s[i].w_u[u] *
                           s[i].w_th[it];
                shell[(size_t)(marginal ? 0 : i) * AIM_SURF_X + (size_t)j] +=
                    w * aim_joint_density(s + i, k + i, cg[i], cu[i], x, z);
            }
        }
    for (int i = lo; i <= hi; ++i) {
        double tail = 0.0;
        int j = AIM_SURF_X - 1;
        if (shell[(size_t)i * AIM_SURF_X + (size_t)j] > tail_budget) {
            free(c_f0); free(c_fx0); free(c_fR0); free(c_resp); free(jmax); free(shell);
            free(surf->z1); free(surf->z2); free(surf->z);
            surf->z = surf->z1 = surf->z2 = NULL;
            return AIM_ERR_CONVERGE;
        }
        while (j > 0 && tail + shell[(size_t)i * AIM_SURF_X + (size_t)j] <= tail_budget) {
            tail += shell[(size_t)i * AIM_SURF_X + (size_t)j--];
        }
        jmax[i] = j + 2 < AIM_SURF_X ? j + 2 : AIM_SURF_X - 1;
    }
    free(shell);

    for (int i = lo; i <= hi; ++i) {
        for (int j = 0; j < AIM_SURF_X; ++j) {
            double nf0[AIM_SURF_CHEB], nfx0[AIM_SURF_CHEB], nfR0[AIM_SURF_CHEB];
            double nf1[AIM_SURF_CHEB], nfx1[AIM_SURF_CHEB], nfR1[AIM_SURF_CHEB];
            double nf2[AIM_SURF_CHEB], nfx2[AIM_SURF_CHEB], nfR2[AIM_SURF_CHEB];
            for (int p = 0; p < AIM_SURF_CHEB; ++p) {
                double z = 0.4 * cos(AIM_ETO_PI * (double)p / (double)(AIM_SURF_CHEB - 1));
                double rho0 = 0.0, rhox0 = 0.0, rhoR0 = 0.0;
                double rho1 = 0.0, rhox1 = 0.0, rhoR1 = 0.0;
                double rho2 = 0.0, rhox2 = 0.0, rhoR2 = 0.0;
                int first = marginal ? 0 : i, last_a = marginal ? n - 1 : i;
                for (int a0 = first; a0 <= last_a; ++a0) {
                    double t9[9];
                    if (cache) {
                        size_t cell = (((size_t)a0 * AIM_SURF_X + (size_t)j) * (size_t)AIM_SURF_CHEB + (size_t)p) * 9u;
                        memcpy(t9, cache->terms + cell, sizeof(t9));
                    } else {
                        double v[2][4], dx[2][4];
                        aim_joint_point_jet(s + a0, k + a0, surf->x[j], z, 1, v, NULL, dx, NULL, NULL, NULL);
                        t9[0] = aim_joint_dot(v[0], v[0]);
                        t9[1] = aim_joint_dot(v[0], v[1]);
                        t9[2] = aim_joint_dot(v[1], v[1]);
                        t9[3] = 2.0 * aim_joint_dot(v[0], dx[0]);
                        t9[4] = aim_joint_dot(dx[0], v[1]) + aim_joint_dot(v[0], dx[1]);
                        t9[5] = 2.0 * aim_joint_dot(v[1], dx[1]);
                        t9[6] = t9[7] = t9[8] = 0.0;
                    }
                    double g0 = cg[a0], u0 = cu[a0];
                    double wgg0 = g0 * g0, wgu0 = 2.0 * g0 * u0, wuu0 = u0 * u0;
                    rho0  += wgg0 * t9[0] + wgu0 * t9[1] + wuu0 * t9[2];
                    rhox0 += wgg0 * t9[3] + wgu0 * t9[4] + wuu0 * t9[5];
                    if (surf->n > 1 && dg && du) {
                        double dg0 = dg[a0], du0 = du[a0];
                        rhoR0 += (wgg0 * t9[6] + wgu0 * t9[7] + wuu0 * t9[8]) +
                                 2.0 * (g0 * dg0 * t9[0] + (g0 * du0 + dg0 * u0) * t9[1] + u0 * du0 * t9[2]);
                    }
                    if (want_resp) {
                        double g1 = cg1[a0], u1 = cu1[a0], d1g = dg1[a0], d1u = du1[a0];
                        double g2 = cg2[a0], u2 = cu2[a0], d2g = dg2[a0], d2u = du2[a0];
                        double wgg1 = 2.0 * g0 * g1;
                        double wgu1 = 2.0 * (g0 * u1 + g1 * u0);
                        double wuu1 = 2.0 * u0 * u1;
                        double wgg2 = g1 * g1 + 2.0 * g0 * g2;
                        double wgu2 = 2.0 * (g1 * u1 + g0 * u2 + g2 * u0);
                        double wuu2 = u1 * u1 + 2.0 * u0 * u2;
                        double dwgg1 = 2.0 * (g0 * d1g + g1 * dg[a0]);
                        double dwgu1 = 2.0 * (g0 * d1u + d1g * u0 + g1 * du[a0] + dg[a0] * u1);
                        double dwuu1 = 2.0 * (u0 * d1u + u1 * du[a0]);
                        double dwgg2 = 2.0 * (g1 * d1g + g0 * d2g + g2 * dg[a0]);
                        double dwgu2 = 2.0 * (g1 * d1u + d1g * u1 + g0 * d2u + d2g * u0 + g2 * du[a0] + dg[a0] * u2);
                        double dwuu2 = 2.0 * (u1 * d1u + u0 * d2u + u2 * du[a0]);
                        rho1  += wgg1 * t9[0] + wgu1 * t9[1] + wuu1 * t9[2];
                        rhox1 += wgg1 * t9[3] + wgu1 * t9[4] + wuu1 * t9[5];
                        rhoR1 += (wgg1 * t9[6] + wgu1 * t9[7] + wuu1 * t9[8]) +
                                 (dwgg1 * t9[0] + dwgu1 * t9[1] + dwuu1 * t9[2]);
                        rho2  += wgg2 * t9[0] + wgu2 * t9[1] + wuu2 * t9[2];
                        rhox2 += wgg2 * t9[3] + wgu2 * t9[4] + wuu2 * t9[5];
                        rhoR2 += (wgg2 * t9[6] + wgu2 * t9[7] + wuu2 * t9[8]) +
                                 (dwgg2 * t9[0] + dwgu2 * t9[1] + dwuu2 * t9[2]);
                    }
                }
                double rho_safe = fmax(rho0, 1e-300);
                double inv_rho = 1.0 / rho_safe;
                nf0[p] = log(rho_safe) - (surf->n > 1 ? 2.0 * log(k[i].R) : 0.0);
                nfx0[p] = (j > 0) ? (rhox0 * inv_rho) : 0.0;
                nfR0[p] = (surf->n > 1 && dg && du) ? (rhoR0 * inv_rho - 2.0 / k[i].R) : 0.0;
                if (want_resp) {
                    double q1 = rho1 * inv_rho;
                    double q1x = (j > 0) ? ((rhox1 * inv_rho) - q1 * nfx0[p]) : 0.0;
                    double q1R = (rhoR1 * inv_rho) - q1 * (rhoR0 * inv_rho);
                    double q2 = rho2 * inv_rho - 0.5 * q1 * q1;
                    double q2x = (j > 0) ? ((rhox2 * inv_rho) - (rho2 * inv_rho) * nfx0[p] - q1 * q1x) : 0.0;
                    double q2R = (rhoR2 * inv_rho) - (rho2 * inv_rho) * (rhoR0 * inv_rho) - q1 * q1R;
                    nf1[p] = q1; nfx1[p] = q1x; nfR1[p] = q1R;
                    nf2[p] = q2; nfx2[p] = q2x; nfR2[p] = q2R;
                }
            }
            size_t cell_ij = (size_t)i * AIM_SURF_X + (size_t)j;
            aim_eto_cheb_fit(AIM_SURF_CHEB, nf0,  c_f0 + cell_ij * AIM_SURF_CHEB);
            aim_eto_cheb_fit(AIM_SURF_CHEB, nfx0, c_fx0 + cell_ij * AIM_SURF_CHEB);
            if (surf->n > 1) aim_eto_cheb_fit(AIM_SURF_CHEB, nfR0, c_fR0 + cell_ij * AIM_SURF_CHEB);
            if (want_resp) {
                double *dst = c_resp + cell_ij * 6u * AIM_SURF_CHEB;
                aim_eto_cheb_fit(AIM_SURF_CHEB, nf1,  dst + 0u * AIM_SURF_CHEB);
                aim_eto_cheb_fit(AIM_SURF_CHEB, nfx1, dst + 1u * AIM_SURF_CHEB);
                aim_eto_cheb_fit(AIM_SURF_CHEB, nfR1, dst + 2u * AIM_SURF_CHEB);
                aim_eto_cheb_fit(AIM_SURF_CHEB, nf2,  dst + 3u * AIM_SURF_CHEB);
                aim_eto_cheb_fit(AIM_SURF_CHEB, nfx2, dst + 4u * AIM_SURF_CHEB);
                aim_eto_cheb_fit(AIM_SURF_CHEB, nfR2, dst + 5u * AIM_SURF_CHEB);
            }
        }
    }

    double last = 0.0;
    const double sweep_tol = want_resp ? 1e-10 : 1e-8;
    for (int sweep = 0; sweep < 1500; ++sweep) {
        last = 0.0;
        for (int j = 0; j < AIM_SURF_X; ++j)
            for (int i0 = lo; i0 <= hi; ++i0) {
                int i = sweep % 2 ? hi + lo - i0 : i0;
                size_t idx = (size_t)i * AIM_SURF_X + (size_t)j;
                if (j > jmax[i]) {
                    surf->z[idx] = surf->z[(size_t)i * AIM_SURF_X + (size_t)jmax[i]];
                    continue;
                }
                int jp = (j + 1 <= jmax[i]) ? j + 1 : j;
                int jm = j > 0 ? j - 1 : j;
                int im = i > lo ? i - 1 : i, ip = i < hi ? i + 1 : i;
                double z = surf->z[idx], x = surf->x[j], R = k[i].R;
                double f0, fz, fzz, fx, fR = 0.0;
                aim_joint_surface_cheb_z(c_f0 + idx * AIM_SURF_CHEB, z, &f0, &fz, &fzz, NULL);
                aim_joint_surface_cheb_z(c_fx0 + idx * AIM_SURF_CHEB, z, &fx, NULL, NULL, NULL);
                if (im != ip) aim_joint_surface_cheb_z(c_fR0 + idx * AIM_SURF_CHEB, z, &fR, NULL, NULL, NULL);
                (void)f0;
                double zx = z / R, xx = x / R, mxz = xx * (b - d * zx);
                double vx = (a + d * zx * zx - 2.0 * b * zx) * fx + mxz * fz;
                double vz = mxz * fx + (a + d * xx * xx) * fz + b * fR;
                double vR = b * fz + d * fR;
                int jup = vx > 0 ? jp : jm, iup = vR > 0 ? ip : im;
                double wx = jup != j ? vx / (surf->x[jup] - x) : 0.0;
                double wr = iup != i ? vR / (k[iup].R - R) : 0.0;
                double res = -vz + wx * (surf->z[(size_t)i * AIM_SURF_X + (size_t)jup] - z) +
                             wr * (surf->z[(size_t)iup * AIM_SURF_X + (size_t)j] - z);
                double shift = res / (wx + wr + fabs((a + d * xx * xx) * fzz) + 0.1);
                if (!isfinite(shift)) {
                    free(c_f0); free(c_fx0); free(c_fR0); free(c_resp); free(jmax);
                    free(surf->z1); free(surf->z2); free(surf->z);
                    surf->z = surf->z1 = surf->z2 = NULL;
                    return AIM_ERR_CONVERGE;
                }
                shift = fmax(-0.02, fmin(0.02, shift)) * 0.8;
                surf->z[idx] += shift;
                if (fabs(surf->z[idx]) > 0.38) {
                    free(c_f0); free(c_fx0); free(c_fR0); free(c_resp); free(jmax);
                    free(surf->z1); free(surf->z2); free(surf->z);
                    surf->z = surf->z1 = surf->z2 = NULL;
                    return AIM_ERR_CONVERGE;
                }
                last = fmax(last, fabs(shift));
            }
        if (last < sweep_tol) break;
    }
    if (last >= sweep_tol) {
        free(c_f0); free(c_fx0); free(c_fR0); free(c_resp); free(jmax);
        free(surf->z1); free(surf->z2); free(surf->z);
        surf->z = surf->z1 = surf->z2 = NULL;
        return AIM_ERR_CONVERGE;
    }

    if (want_resp) {
        double *A_eff = (double *)calloc(count, sizeof(double));
        double *wx_arr = (double *)calloc(count, sizeof(double));
        double *wr_arr = (double *)calloc(count, sizeof(double));
        double *rhs1 = (double *)calloc(count, sizeof(double));
        double *rhs2 = (double *)calloc(count, sizeof(double));
        int *jup_arr = (int *)calloc(count, sizeof(int));
        int *iup_arr = (int *)calloc(count, sizeof(int));
        if (!A_eff || !wx_arr || !wr_arr || !rhs1 || !rhs2 || !jup_arr || !iup_arr) {
            free(A_eff); free(wx_arr); free(wr_arr); free(rhs1); free(rhs2); free(jup_arr); free(iup_arr);
            free(c_f0); free(c_fx0); free(c_fR0); free(c_resp); free(jmax);
            free(surf->z1); free(surf->z2); free(surf->z);
            surf->z = surf->z1 = surf->z2 = NULL;
            return AIM_ERR_NOMEM;
        }
        for (int i = lo; i <= hi; ++i) {
            for (int j = 0; j <= jmax[i]; ++j) {
                size_t idx = (size_t)i * AIM_SURF_X + (size_t)j;
                int jp = (j + 1 <= jmax[i]) ? j + 1 : j;
                int jm = j > 0 ? j - 1 : j;
                int im = i > lo ? i - 1 : i, ip = i < hi ? i + 1 : i;
                double z = surf->z[idx], x = surf->x[j], R = k[i].R;
                double f0, fz0, fzz0, fx0, fxz0, fR0 = 0.0, fRz0 = 0.0;
                aim_joint_surface_cheb_z(c_f0  + idx * AIM_SURF_CHEB, z, &f0, &fz0, &fzz0, NULL);
                aim_joint_surface_cheb_z(c_fx0 + idx * AIM_SURF_CHEB, z, &fx0, &fxz0, NULL, NULL);
                if (im != ip) aim_joint_surface_cheb_z(c_fR0 + idx * AIM_SURF_CHEB, z, &fR0, &fRz0, NULL, NULL);
                (void)f0;
                const double *rc = c_resp + idx * 6u * AIM_SURF_CHEB;
                double f1, f1z, f1x, f1R = 0.0;
                aim_joint_surface_cheb_z(rc + 0u * AIM_SURF_CHEB, z, &f1, &f1z, NULL, NULL);
                aim_joint_surface_cheb_z(rc + 1u * AIM_SURF_CHEB, z, &f1x, NULL, NULL, NULL);
                if (im != ip) aim_joint_surface_cheb_z(rc + 2u * AIM_SURF_CHEB, z, &f1R, NULL, NULL, NULL);
                (void)f1;

                double zx = z / R, xx = x / R;
                double Kxx0 = a + d * zx * zx - 2.0 * b * zx;
                double Kxz0 = xx * (b - d * zx);
                double Kzz0 = a + d * xx * xx;
                double vx = Kxx0 * fx0 + Kxz0 * fz0;
                double vR = b * fz0 + d * fR0;
                int jup = vx > 0 ? jp : jm, iup = vR > 0 ? ip : im;
                double dx_up = (jup != j) ? (surf->x[jup] - x) : 0.0;
                double dR_up = (iup != i) ? (k[iup].R - R) : 0.0;
                double wx = (jup != j) ? vx / dx_up : 0.0;
                double wr = (iup != i) ? vR / dR_up : 0.0;
                double b0x = (jup != j) ? (surf->z[(size_t)i * AIM_SURF_X + (size_t)jup] - z) / dx_up : 0.0;
                double b0R = (iup != i) ? (surf->z[(size_t)iup * AIM_SURF_X + (size_t)j] - z) / dR_up : 0.0;

                double dvx_dz = ((2.0 * d * zx - 2.0 * b) / R) * fx0 + Kxx0 * fxz0 - (d * xx / R) * fz0 + Kxz0 * fzz0;
                double dvz_dz = -(d * xx / R) * fx0 + Kxz0 * fxz0 + Kzz0 * fzz0 + b * fRz0;
                double dvR_dz = b * fzz0 + d * fRz0;
                double A0 = dvz_dz - dvx_dz * b0x - dvR_dz * b0R;
                double vx1_src = Kxx0 * f1x + Kxz0 * f1z;
                double vz1_src = Kxz0 * f1x + Kzz0 * f1z + b * f1R;
                double vR1_src = b * f1z + d * f1R;
                double B1 = vz1_src - vx1_src * b0x - vR1_src * b0R;
                double diag = A0 + wx + wr;
                if (!isfinite(diag) || fabs(diag) <= 1e-12) {
                    free(A_eff); free(wx_arr); free(wr_arr); free(rhs1); free(rhs2); free(jup_arr); free(iup_arr);
                    free(c_f0); free(c_fx0); free(c_fR0); free(c_resp); free(jmax);
                    free(surf->z1); free(surf->z2); free(surf->z);
                    surf->z = surf->z1 = surf->z2 = NULL;
                    return AIM_ERR_CONVERGE;
                }
                A_eff[idx] = diag;
                wx_arr[idx] = wx;
                wr_arr[idx] = wr;
                jup_arr[idx] = jup;
                iup_arr[idx] = iup;
                rhs1[idx] = B1;
            }
        }
        for (int sweep = 0; sweep < 1500; ++sweep) {
            last = 0.0;
            for (int j = 0; j < AIM_SURF_X; ++j)
                for (int i0 = lo; i0 <= hi; ++i0) {
                    int i = sweep % 2 ? hi + lo - i0 : i0;
                    size_t idx = (size_t)i * AIM_SURF_X + (size_t)j;
                    if (j > jmax[i]) continue;
                    double target = (wx_arr[idx] * surf->z1[(size_t)i * AIM_SURF_X + (size_t)jup_arr[idx]] +
                                     wr_arr[idx] * surf->z1[(size_t)iup_arr[idx] * AIM_SURF_X + (size_t)j] -
                                     rhs1[idx]) / A_eff[idx];
                    double diff = target - surf->z1[idx];
                    surf->z1[idx] += 0.9 * diff;
                    last = fmax(last, fabs(diff));
                }
            if (last < 1e-11) break;
        }
        for (int i = lo; i <= hi; ++i) {
            for (int j = 0; j <= jmax[i]; ++j) {
                size_t idx = (size_t)i * AIM_SURF_X + (size_t)j;
                int jup = jup_arr[idx], iup = iup_arr[idx];
                int has_R = (i > lo && i < hi) || (hi > lo);
                double z = surf->z[idx], x = surf->x[j], R = k[i].R;
                double b1 = surf->z1[idx];
                double dx_up = (jup != j) ? (surf->x[jup] - x) : 0.0;
                double dR_up = (iup != i) ? (k[iup].R - R) : 0.0;
                double b0x = (jup != j) ? (surf->z[(size_t)i * AIM_SURF_X + (size_t)jup] - z) / dx_up : 0.0;
                double b0R = (iup != i) ? (surf->z[(size_t)iup * AIM_SURF_X + (size_t)j] - z) / dR_up : 0.0;
                double b1x = (jup != j) ? (surf->z1[(size_t)i * AIM_SURF_X + (size_t)jup] - b1) / dx_up : 0.0;
                double b1R = (iup != i) ? (surf->z1[(size_t)iup * AIM_SURF_X + (size_t)j] - b1) / dR_up : 0.0;

                double f0_v, fz0, fzz0, fzzz0, fx0, fxz0, fxzz0, fR0 = 0.0, fRz0 = 0.0, fRzz0 = 0.0;
                aim_joint_surface_cheb_z(c_f0  + idx * AIM_SURF_CHEB, z, &f0_v, &fz0, &fzz0, &fzzz0);
                aim_joint_surface_cheb_z(c_fx0 + idx * AIM_SURF_CHEB, z, &fx0,  &fxz0, &fxzz0, NULL);
                if (has_R) aim_joint_surface_cheb_z(c_fR0 + idx * AIM_SURF_CHEB, z, &fR0, &fRz0, &fRzz0, NULL);
                (void)f0_v; (void)fR0;

                const double *rc = c_resp + idx * 6u * AIM_SURF_CHEB;
                double f1, f1z, f1zz, f1x, f1xz, f1R = 0.0, f1Rz = 0.0;
                double f2, f2z, f2x, f2R = 0.0;
                aim_joint_surface_cheb_z(rc + 0u * AIM_SURF_CHEB, z, &f1, &f1z, &f1zz, NULL);
                aim_joint_surface_cheb_z(rc + 1u * AIM_SURF_CHEB, z, &f1x, &f1xz, NULL, NULL);
                if (has_R) aim_joint_surface_cheb_z(rc + 2u * AIM_SURF_CHEB, z, &f1R, &f1Rz, NULL, NULL);
                aim_joint_surface_cheb_z(rc + 3u * AIM_SURF_CHEB, z, &f2, &f2z, NULL, NULL);
                aim_joint_surface_cheb_z(rc + 4u * AIM_SURF_CHEB, z, &f2x, NULL, NULL, NULL);
                if (has_R) aim_joint_surface_cheb_z(rc + 5u * AIM_SURF_CHEB, z, &f2R, NULL, NULL, NULL);
                (void)f1; (void)f2;

                double zx = z / R, xx = x / R;
                double Kxx0 = a + d * zx * zx - 2.0 * b * zx;
                double Kxz0 = xx * (b - d * zx);
                double Kzz0 = a + d * xx * xx;
                double Kxx1 = (2.0 * (d * zx - b) / R) * b1;
                double Kxz1 = -(d * xx / R) * b1;

                double tf1x = fxz0 * b1 + f1x;
                double tf1z = fzz0 * b1 + f1z;
                double tf1R = fRz0 * b1 + f1R;
                double tvx1 = Kxx1 * fx0 + Kxz1 * fz0 + Kxx0 * tf1x + Kxz0 * tf1z;
                double tvR1 = b * tf1z + d * tf1R;

                double hf2x = 0.5 * fxzz0 * b1 * b1 + f1xz * b1 + f2x;
                double hf2z = 0.5 * fzzz0 * b1 * b1 + f1zz * b1 + f2z;
                double hf2R = 0.5 * fRzz0 * b1 * b1 + f1Rz * b1 + f2R;

                double hvx2 = (d / (R * R)) * (b1 * b1) * fx0 + Kxx1 * tf1x + Kxz1 * tf1z + Kxx0 * hf2x + Kxz0 * hf2z;
                double hvz2 = Kxz1 * tf1x + Kxz0 * hf2x + Kzz0 * hf2z + b * hf2R;
                double hvR2 = b * hf2z + d * hf2R;

                rhs2[idx] = hvz2 - hvx2 * b0x - hvR2 * b0R - tvx1 * b1x - tvR1 * b1R;
            }
        }
        for (int sweep = 0; sweep < 1500; ++sweep) {
            last = 0.0;
            for (int j = 0; j < AIM_SURF_X; ++j)
                for (int i0 = lo; i0 <= hi; ++i0) {
                    int i = sweep % 2 ? hi + lo - i0 : i0;
                    size_t idx = (size_t)i * AIM_SURF_X + (size_t)j;
                    if (j > jmax[i]) continue;
                    double target = (wx_arr[idx] * surf->z2[(size_t)i * AIM_SURF_X + (size_t)jup_arr[idx]] +
                                     wr_arr[idx] * surf->z2[(size_t)iup_arr[idx] * AIM_SURF_X + (size_t)j] -
                                     rhs2[idx]) / A_eff[idx];
                    double diff = target - surf->z2[idx];
                    surf->z2[idx] += 0.9 * diff;
                    last = fmax(last, fabs(diff));
                }
            if (last < 1e-11) break;
        }
        free(A_eff); free(wx_arr); free(wr_arr); free(rhs1); free(rhs2); free(jup_arr); free(iup_arr);
    }

    for (int i = lo; i <= hi; ++i)
        for (int j = jmax[i] + 1; j < AIM_SURF_X; ++j) {
            size_t idx = (size_t)i * AIM_SURF_X + (size_t)j;
            size_t jref = (size_t)i * AIM_SURF_X + (size_t)jmax[i];
            surf->z[idx] = surf->z[jref];
            if (surf->z1) surf->z1[idx] = surf->z1[jref];
            if (surf->z2) surf->z2[idx] = surf->z2[jref];
        }
    for (int i = 0; i < lo; ++i) {
        memcpy(surf->z + (size_t)i * AIM_SURF_X, surf->z + (size_t)lo * AIM_SURF_X, AIM_SURF_X * sizeof(double));
        if (surf->z1) memcpy(surf->z1 + (size_t)i * AIM_SURF_X, surf->z1 + (size_t)lo * AIM_SURF_X, AIM_SURF_X * sizeof(double));
        if (surf->z2) memcpy(surf->z2 + (size_t)i * AIM_SURF_X, surf->z2 + (size_t)lo * AIM_SURF_X, AIM_SURF_X * sizeof(double));
    }
    for (int i = hi + 1; i < surf->n; ++i) {
        memcpy(surf->z + (size_t)i * AIM_SURF_X, surf->z + (size_t)hi * AIM_SURF_X, AIM_SURF_X * sizeof(double));
        if (surf->z1) memcpy(surf->z1 + (size_t)i * AIM_SURF_X, surf->z1 + (size_t)hi * AIM_SURF_X, AIM_SURF_X * sizeof(double));
        if (surf->z2) memcpy(surf->z2 + (size_t)i * AIM_SURF_X, surf->z2 + (size_t)hi * AIM_SURF_X, AIM_SURF_X * sizeof(double));
    }

    free(c_f0); free(c_fx0); free(c_fR0); free(c_resp); free(jmax);
    return AIM_OK;
}

static double aim_joint_surface_z(const aim_joint_surface *s, int i, double x)
{
    int j = (int)(asinh(x) * (AIM_SURF_X - 1) / asinh(18.0));
    const double *z = s->z + (size_t)i * AIM_SURF_X;
    if (j >= AIM_SURF_X - 1) return z[AIM_SURF_X - 1];
    double t = (x - s->x[j]) / (s->x[j + 1] - s->x[j]);
    return (1.0 - t) * z[j] + t * z[j + 1];
}

static void aim_joint_surface_eval(
    const aim_joint_surface *s, int i, double x,
    double *b0, double *b0p, double *b1, double *b1p, double *b2)
{
    int j = (int)(asinh(x) * (AIM_SURF_X - 1) / asinh(18.0));
    size_t row = (size_t)i * AIM_SURF_X;
    const double *z0 = s->z + row;
    const double *z1 = s->z1 + row;
    const double *z2 = s->z2 + row;
    if (j >= AIM_SURF_X - 1) {
        int last = AIM_SURF_X - 1;
        *b0 = z0[last]; *b0p = 0.0;
        *b1 = z1[last]; *b1p = 0.0;
        *b2 = z2[last];
        return;
    }
    double inv_dx = 1.0 / (s->x[j + 1] - s->x[j]);
    double t = (x - s->x[j]) * inv_dx;
    *b0  = (1.0 - t) * z0[j] + t * z0[j + 1];
    *b0p = (z0[j + 1] - z0[j]) * inv_dx;
    *b1  = (1.0 - t) * z1[j] + t * z1[j + 1];
    *b1p = (z1[j + 1] - z1[j]) * inv_dx;
    *b2  = (1.0 - t) * z2[j] + t * z2[j + 1];
}

typedef struct {
    const double *dg0, *du0;
    const double *cg1, *cu1, *dg1, *du1;
    const double *cg2, *cu2, *dg2, *du2;
    double energy[2];
    double c2_energy[2];
} aim_joint_energy_measure;

typedef struct {
    double W[4];
    double ge[3][4];
    double gR[3][4];
    double dx, dz;
} aim_joint_order_grad;

static void aim_joint_order_grad_build(
    const aim_joint_derivatives *d, double R, double g, double u, double dg, double du,
    aim_joint_order_grad *og)
{
    for (int j = 0; j < 4; ++j) {
        og->W[j] = g * d->v[0][j] + u * d->v[1][j];
        og->ge[0][j] = g * d->dx[0][j] + u * d->dx[1][j];
        og->ge[1][j] = g * d->dy[0][j] + u * d->dy[1][j];
        og->ge[2][j] = g * d->dz[0][j] + u * d->dz[1][j];
        og->gR[0][j] = (g * d->tx[0][j] + u * d->tx[1][j]) / R;
        og->gR[1][j] = (g * d->ty[0][j] + u * d->ty[1][j]) / R;
        og->gR[2][j] = g * d->dr[0][j] + u * d->dr[1][j] + dg * d->v[0][j] + du * d->v[1][j] - og->W[j] / R;
    }
    og->dx = g * d->dx[0][0] + u * d->dx[1][0];
    og->dz = g * d->dz[0][0] + u * d->dz[1][0];
}

static void aim_joint_energy_bilinear(
    const aim_eto_state_ctx *s, const aim_eto_rknot *k, double U0,
    const aim_joint_order_grad *a, const aim_joint_order_grad *b,
    double *rho_out, double *h0_out)
{
    double nuc = 0.0;
    for (int j = 0; j < 4; ++j) {
        for (int ax = 0; ax < 3; ++ax) {
            double pAa = a->gR[ax][j] + 0.5 * a->ge[ax][j];
            double pBa = a->gR[ax][j] - 0.5 * a->ge[ax][j];
            double pAb = b->gR[ax][j] + 0.5 * b->ge[ax][j];
            double pBb = b->gR[ax][j] - 0.5 * b->ge[ax][j];
            nuc += 0.5 * (pAa * pAb / s->mA + pBa * pBb / s->mB);
        }
    }
    double c = s->c_eff;
    double Te = s->is_nr
        ? 0.5 * (a->dx * b->dx + a->dz * b->dz)
        : c * (a->W[1] * b->dx + b->W[1] * a->dx + a->W[3] * b->dz + b->W[3] * a->dz -
               2.0 * c * (a->W[1] * b->W[1] + a->W[3] * b->W[3]));
    double rho = aim_joint_dot(a->W, b->W);
    (void)k;
    *rho_out = rho;
    *h0_out = nuc + Te + U0 * rho;
}

static void aim_joint_energy_point_jet(
    const aim_eto_state_ctx *s, const aim_eto_rknot *k, int i,
    double g0, double u0, const aim_joint_energy_measure *m, double x, double z,
    double *eps0_out, double *eps1_out, double *eps2_out)
{
    aim_joint_derivatives d;
    aim_joint_derivs(s + i, k + i, x, z, &d);
    double R = k[i].R, mA = s[i].mA, mB = s[i].mB;
    double V = aim_eto_eval_nuc_pot(s + i, x, 0.0, z, hypot(x, z + 0.5 * R), hypot(x, z - 0.5 * R));
    double U0 = V + 1.0 / R;
    aim_joint_order_grad o0;
    aim_joint_order_grad_build(&d, R, g0, u0, m->dg0[i], m->du0[i], &o0);
    double rho00 = 0.0, h00 = 0.0;
    aim_joint_energy_bilinear(s + i, k + i, U0, &o0, &o0, &rho00, &h00);
    if (eps0_out) *eps0_out = h00;
    if (!eps1_out && !eps2_out) return;

    double cm = (0.5 * (mB - mA) * R + z) / (mA + mB + 1.0);
    double dip_fac = z + cm;
    aim_joint_order_grad o1, o2;
    aim_joint_order_grad_build(&d, R, m->cg1[i], m->cu1[i], m->dg1[i], m->du1[i], &o1);
    double rho01 = 0.0, h01 = 0.0;
    aim_joint_energy_bilinear(s + i, k + i, U0, &o0, &o1, &rho01, &h01);
    if (eps1_out) *eps1_out = 2.0 * h01 + dip_fac * rho00;
    if (!eps2_out) return;

    aim_joint_order_grad_build(&d, R, m->cg2[i], m->cu2[i], m->dg2[i], m->du2[i], &o2);
    double rho11 = 0.0, h11 = 0.0, rho02 = 0.0, h02 = 0.0;
    aim_joint_energy_bilinear(s + i, k + i, U0, &o1, &o1, &rho11, &h11);
    aim_joint_energy_bilinear(s + i, k + i, U0, &o0, &o2, &rho02, &h02);
    *eps2_out = h11 + 2.0 * h02 + 2.0 * dip_fac * rho01 - 0.5 * k[i].ap_rest * rho00;
}

/* One node of the (u, theta) quadrature of knot i, assigned to one side of the interatomic surface: its share of the
 * density and, when asked, of the energy and of the second field derivative of the energy. The weight is the one the
 * knot's own matrix elements carry, so a region is a partial sum of the quadrature that defines the Hamiltonian. */
static void aim_joint_region_node(
    const aim_eto_state_ctx *s, const aim_eto_rknot *k, int i, double g0, double u0,
    aim_joint_energy_measure *measure, int have_resp, int side,
    double cx, double sx, double u_weight, double th, double th_weight, double *density)
{
    double ct = cos(th), st = sin(th);
    double x = s[i].a * sx * st, z = s[i].a * cx * ct;
    double w = 2.0 * AIM_ETO_PI * pow(s[i].a, 3) * (cx * cx - ct * ct) * sx * st * u_weight * th_weight;
    if (measure) {
        double e0 = 0.0, e2 = 0.0;
        aim_joint_energy_point_jet(s, k, i, g0, u0, measure, x, z, &e0, NULL, have_resp ? &e2 : NULL);
        measure->energy[side] += w * e0;
        if (have_resp) measure->c2_energy[side] += w * e2;
    }
    *density += w * aim_joint_density(s + i, k + i, g0, u0, x, z);
}

static int32_t aim_joint_populations(
    int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
    const double *cg, const double *cu, const double *dg, const double *du,
    int hd, int marginal, double *left, double *right,
    aim_joint_energy_measure *measure, const aim_joint_density_cache *cache)
{
    aim_joint_surface surf = {0};
    int32_t rc = aim_joint_surface_solve(
        n, s, k, cg, cu, dg, du,
        measure ? measure->cg1 : NULL, measure ? measure->cu1 : NULL,
        measure ? measure->dg1 : NULL, measure ? measure->du1 : NULL,
        measure ? measure->cg2 : NULL, measure ? measure->cu2 : NULL,
        measure ? measure->dg2 : NULL, measure ? measure->du2 : NULL,
        hd, marginal, cache, &surf);
    if (rc != AIM_OK) {
        free(surf.z1); free(surf.z2); free(surf.z);
        return rc;
    }
    *left = 0.0;
    *right = 0.0;
    int32_t max_eta = 0;
    for (int i = 0; i < n; ++i) {
        if (s[i].n_eta > max_eta) max_eta = s[i].n_eta;
    }
    int32_t eta_deg = 2 * max_eta + 8;
    const aim_quad_1d_opts eta_opts = {1e-12, 1e-12, 32, 6, 1, 0, NULL};
    int32_t n_eta_q = 0;
    double *eta_q = NULL, *w_q = NULL;
    rc = aim_quad_build_rule_1d(
        NULL, 0.0, 1.0, 1, aim_eto_cheb_01_probe, &eta_deg, &eta_opts,
        &n_eta_q, &eta_q, &w_q, NULL);
    if (rc != AIM_OK || n_eta_q <= 0) {
        free(eta_q); free(w_q); free(surf.z1); free(surf.z2); free(surf.z);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    const int have_resp = (measure && measure->cg1) ? 1 : 0;

    /* The theta rule of a knot is a composite Gauss-Kronrod rule of panels of AIM_ETO_TH_PANEL nodes; the weights of a
     * panel sum to its width. A region takes the nodes of the panels on its side of the interatomic surface as they
     * are, and integrates the one panel the surface crosses on its two sides with the rule built above. The regions
     * then sum to the very quadrature that gave the knot energies, whatever it leaves unresolved. An independent
     * angular rule does not: at finite c the nodes nearest a nucleus lie inside the finite nucleus, where the
     * potential differs from -Z/r and the two rules sample it differently (8e-10 Ha in the energy and 1.7e-8 Ha in
     * its second field derivative for HD+, against 1e-12 for point nuclei at c -> infinity). */
    int32_t max_panels = 0;
    for (int i = 0; i < n; ++i) {
        if (s[i].nt_q <= 0 || s[i].nt_q % AIM_ETO_TH_PANEL != 0) {
            rc = AIM_ERR_CONVERGE;
            break;
        }
        if (s[i].nt_q / AIM_ETO_TH_PANEL > max_panels) max_panels = s[i].nt_q / AIM_ETO_TH_PANEL;
    }
    double *th_edge = rc == AIM_OK ? (double *)malloc((size_t)(max_panels + 1) * sizeof(double)) : NULL;
    if (rc == AIM_OK && !th_edge) rc = AIM_ERR_NOMEM;
    for (int i = 0; rc == AIM_OK && i < n; ++i) {
        const int32_t n_pan = s[i].nt_q / AIM_ETO_TH_PANEL;
        th_edge[0] = 0.0;
        for (int32_t p = 0; p < n_pan; ++p) {
            double width = 0.0;
            for (int32_t q = 0; q < AIM_ETO_TH_PANEL; ++q) width += s[i].w_th[p * AIM_ETO_TH_PANEL + q];
            th_edge[p + 1] = th_edge[p] + width;
        }
        if (fabs(th_edge[n_pan] - AIM_ETO_PI) > 1e-9) {
            rc = AIM_ERR_CONVERGE;
            break;
        }
        for (int iu = 0; iu < s[i].nu_q; ++iu) {
            double cx = cosh(s[i].u_q[iu]), sx = sinh(s[i].u_q[iu]);
            double lo = -1.0, hi = 1.0;
            if (hd) {
                for (int it = 0; it < 44; ++it) {
                    double m = 0.5 * (lo + hi);
                    double x = s[i].a * sx * sqrt(fmax(0.0, 1.0 - m * m));
                    if (s[i].a * cx * m < aim_joint_surface_z(&surf, marginal ? 0 : i, x))
                        lo = m;
                    else
                        hi = m;
                }
            }
            double eta0 = hd ? 0.5 * (lo + hi) : 0.0;
            /* Side 0 is eta below the surface, that is theta above th0. */
            const double th0 = hd ? acos(eta0) : 0.5 * AIM_ETO_PI;
            const double th_tol = 1e-12;
            for (int32_t p = 0; p < n_pan; ++p) {
                const double p_lo = th_edge[p], p_hi = th_edge[p + 1];
                if (p_hi <= th0 + th_tol || p_lo >= th0 - th_tol) {
                    const int side = (p_hi <= th0 + th_tol) ? 1 : 0;
                    for (int32_t q = 0; q < AIM_ETO_TH_PANEL; ++q) {
                        const int32_t idx = p * AIM_ETO_TH_PANEL + q;
                        aim_joint_region_node(s, k, i, cg[i], cu[i], measure, have_resp, side, cx, sx,
                                              s[i].w_u[iu], s[i].th_q[idx], s[i].w_th[idx],
                                              side == 0 ? left : right);
                    }
                } else {
                    for (int part = 0; part < 2; ++part) {
                        const double a_lo = part == 0 ? p_lo : th0, a_hi = part == 0 ? th0 : p_hi;
                        const int side = part == 0 ? 1 : 0;
                        for (int32_t j = 0; j < n_eta_q; ++j)
                            aim_joint_region_node(s, k, i, cg[i], cu[i], measure, have_resp, side, cx, sx,
                                                  s[i].w_u[iu], a_lo + (a_hi - a_lo) * eta_q[j],
                                                  (a_hi - a_lo) * w_q[j], side == 0 ? left : right);
                    }
                }
            }
            if (have_resp && hd && !marginal && sx > 0.0 && surf.z1 && surf.z2) {
                double om2 = fmax(1.0 - eta0 * eta0, 1e-14);
                double rt_om2 = sqrt(om2);
                double x0 = s[i].a * sx * rt_om2;
                double b0, b0p, b1, b1p, b2;
                aim_joint_surface_eval(&surf, i, x0, &b0, &b0p, &b1, &b1p, &b2);
                (void)b0;
                double xp = -s[i].a * sx * eta0 / rt_om2;
                double xpp = -s[i].a * sx / (om2 * rt_om2);
                double gp = s[i].a * cx - b0p * xp;
                double gpp = -b0p * xpp;
                double eta1 = b1 / gp;
                double eta2 = (b2 + b1p * xp * eta1 - 0.5 * gpp * eta1 * eta1) / gp;

                double phi0_nodes[AIM_SURF_CHEB], cheb_phi0[AIM_SURF_CHEB];
                for (int p = 0; p < AIM_SURF_CHEB; ++p) {
                    double eta_p = cos(AIM_ETO_PI * (double)p / (double)(AIM_SURF_CHEB - 1));
                    double x_p = s[i].a * sx * sqrt(fmax(0.0, 1.0 - eta_p * eta_p));
                    double z_p = s[i].a * cx * eta_p;
                    double jac_p = 2.0 * AIM_ETO_PI * pow(s[i].a, 3) * (cx * cx - eta_p * eta_p) * sx * s[i].w_u[iu];
                    double eps0_p = 0.0;
                    aim_joint_energy_point_jet(s, k, i, cg[i], cu[i], measure, x_p, z_p, &eps0_p, NULL, NULL);
                    phi0_nodes[p] = jac_p * eps0_p;
                }
                aim_eto_cheb_fit(AIM_SURF_CHEB, phi0_nodes, cheb_phi0);
                double phi0_val = 0.0, dphi0_deta = 0.0;
                aim_eto_cheb_eval3(AIM_SURF_CHEB, cheb_phi0, eta0, &phi0_val, &dphi0_deta, NULL, NULL);

                double z0 = s[i].a * cx * eta0;
                double jac_0 = 2.0 * AIM_ETO_PI * pow(s[i].a, 3) * (cx * cx - eta0 * eta0) * sx * s[i].w_u[iu];
                double eps1_0 = 0.0;
                aim_joint_energy_point_jet(s, k, i, cg[i], cu[i], measure, x0, z0, NULL, &eps1_0, NULL);
                double phi1_val = jac_0 * eps1_0;
                double bdy = eta1 * phi1_val + eta2 * phi0_val + 0.5 * eta1 * eta1 * dphi0_deta;
                measure->c2_energy[0] += bdy;
                measure->c2_energy[1] -= bdy;
            }
        }
    }
    free(th_edge);
    free(eta_q);
    free(w_q);
    free(surf.z1);
    free(surf.z2);
    free(surf.z);
    if (rc != AIM_OK) return rc;
    return fabs(*left + *right - 1.0) < 1e-6 ? AIM_OK : AIM_ERR_CONVERGE;
}

static int32_t aim_joint_marginal_events(int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
                                         const double *U, double gap, aim_eto_joint3_summary *out);

static int32_t aim_joint_topology(
    int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
    const double *cg, const double *cu, double Rcl, int hd,
    const aim_joint_density_cache *cache, aim_eto_joint3_summary *out)
{
    double R = out->exp_R_bohr, z = 0.0;
    double fRR = 0.0, fzz = 0.0, fRz = 0.0, fxx = 0.0;
    int converged = 0;
    for (int it = 0; it < 20; ++it) {
        double fR = 0.0, fz = 0.0;
        aim_joint_axis_log_rho_jet(n, s, k, cg, cu, R, z, &fR, &fz, &fRR, &fRz, &fzz, &fxx);
        double det = fRR * fzz - fRz * fRz;
        if (!isfinite(det) || fabs(det) < 1e-12) break;
        if (fabs(fR) + fabs(fz) < 1e-9) {
            converged = 1;
            break;
        }
        R -= (fzz * fR - fRz * fz) / det;
        z -= (fRR * fz - fRz * fR) / det;
        if (!(R > k[0].R && R < k[n - 1].R && fabs(z) < 0.4 * R)) break;
    }
    if (!converged) return AIM_ERR_CONVERGE;
    out->joint_R_star_bohr = R;
    out->joint_ze_rel_star_bohr = z;
    double halfdiff = hypot(fRR - fzz, 2.0 * fRz) * 0.5;
    double e[4] = {fxx, fxx, 0.5 * (fRR + fzz) + halfdiff, 0.5 * (fRR + fzz) - halfdiff};
    for (int j = 0; j < 4; ++j) {
        if (fabs(e[j]) <= 1e-8) continue;
        ++out->joint_hess_rank;
        out->joint_hess_sig += e[j] > 0 ? 1 : -1;
    }

    if (hd) {
        int32_t basin_rc = aim_joint_populations(
            n, s, k, cg, cu, NULL, NULL, hd, 1, &out->N_A, &out->N_B, NULL, cache);
        if (basin_rc != AIM_OK) return basin_rc;
    } else {
        out->N_A = out->joint_N_A;
        out->N_B = out->joint_N_B;
    }

    if (!(Rcl >= k[0].R && Rcl <= k[n - 1].R)) return AIM_ERR_RANGE;
    int i = 0;
    while (i + 2 < n && Rcl > k[i + 1].R) ++i;
    double hR = k[1].R - k[0].R, length = (n + 1) * hR, lower = k[0].R - hR;
    double wg = 0.0, wu = 0.0;
    for (int j = 0; j < n; ++j) {
        double cardinal = 0.0;
        for (int p = 1; p <= n; ++p) {
            double wave = AIM_ETO_PI * p / length;
            cardinal += sin(wave * (Rcl - lower)) * sin(wave * (j + 1) * hR);
        }
        cardinal *= 2.0 / (n + 1);
        wg += cardinal * cg[j];
        wu += cardinal * cu[j];
    }
    double norm = hypot(wg, wu);
    if (!(norm > 0.0)) return AIM_ERR_CONVERGE;
    wg /= norm;
    wu /= norm;

    aim_eto_state_ctx s0;
    aim_eto_dm_config cfg = s[i].cfg;
    cfg.R_bohr = Rcl;
    int32_t rc = aim_eto_setup_ctx(NULL, &cfg, &s0);
    if (rc != AIM_OK) return rc;
    aim_eto_rknot *k0 = (aim_eto_rknot *)calloc(1, sizeof(*k0));
    if (!k0) {
        aim_eto_free_ctx(&s0);
        return AIM_ERR_NOMEM;
    }
    rc = aim_joint_states(&s0, k0);
    if (rc == AIM_OK) {
        double za = -0.3 * Rcl, zb = 0.3 * Rcl;
        aim_joint_ax_spinor spa[2], spb[2];
        aim_joint_axis_ch_jet(&s0, k0, za, -1, spa);
        aim_joint_axis_ch_jet(&s0, k0, zb, -1, spb);
        double dza = aim_joint_axis_dot_jet(spa, wg, wu, wg, wu).dz;
        double dzb = aim_joint_axis_dot_jet(spb, wg, wu, wg, wu).dz;
        if (!(dza < 0.0 && dzb > 0.0)) {
            free(k0);
            aim_eto_free_ctx(&s0);
            return AIM_ERR_CONVERGE;
        }
        for (int it = 0; it < 52; ++it) {
            double zz = 0.5 * (za + zb);
            aim_joint_ax_spinor spm[2];
            aim_joint_axis_ch_jet(&s0, k0, zz, -1, spm);
            double dzm = aim_joint_axis_dot_jet(spm, wg, wu, wg, wu).dz;
            if (dzm == 0.0) { za = zb = zz; break; }
            if (dzm > 0.0) zb = zz;
            else za = zz;
            if (zb - za < 1e-14) break;
        }
        out->z_bcp_bohr = out->comp_line_z_bcp_bohr = 0.5 * (za + zb);
        out->cusp_slope_ratio_A = NAN;
        if (s0.is_nr && !s0.cfg.finite_nucleus) {
            double psi0 = 0.0, dpsi = 0.0;
            const double inv2a = 0.5 / s0.a;
            for (int32_t q = 0; q < s0.n_eta; ++q) {
                double norm_q = aim_eto_norm_plm(q, 0);
                double sgn = (q & 1) ? -1.0 : 1.0;
                double th_val = norm_q * sgn;
                double th_der = norm_q * (-sgn) * 0.5 * (double)q * (double)(q + 1);
                for (int32_t p = 0; p < s0.n_xi; ++p) {
                    int32_t pq = p * s0.n_eta + q;
                    double cpq = wg * k0->coeff[0][pq] + wu * k0->coeff[1][pq];
                    double d_xi = -s0.zeta * (double)(2 * p + 1);
                    double rad_der = inv2a * (d_xi * th_val + th_der);
                    psi0 += cpq * th_val;
                    dpsi += cpq * rad_der;
                }
            }
            if (fabs(psi0) > 1e-300) {
                out->cusp_slope_ratio_A = -dpsi / (s0.cfg.Z_A * psi0);
            }
        }
        rc = aim_joint_populations(1, &s0, k0, &wg, &wu, NULL, NULL,
                                   hd, 0, &out->comp_line_N_A, &out->comp_line_N_B, NULL, NULL);
    }
    free(k0);
    aim_eto_free_ctx(&s0);
    return rc;
}

static void aim_joint_indep_terms(
    int M_DVR, const aim_eto_rknot *knots, const double *T_dvr, const double *D_dvr,
    double d_mass, double mA, double mB, double M_nuc,
    const double *a, const double *b,
    double *h0_out, double *h1_out, double *h2_out)
{
    const double qe = -1.0 - 1.0 / (M_nuc + 1.0);
    const double qR = (mA - mB) / (2.0 * (M_nuc + 1.0));
    double h0 = 0.0, h1 = 0.0, h2 = 0.0;
    for (int i = 0; i < M_DVR; ++i) {
        const aim_eto_rknot *k = knots + i;
        double ag = a[i], au = a[M_DVR + i], bg = b[i], bu = b[M_DVR + i];
        double w_gg = ag * bg, w_uu = au * bu, w_gu = ag * bu + au * bg, w = w_gg + w_uu;
        double ze = w_gg * k->z_diag[0] + w_gu * k->z_gu + w_uu * k->z_diag[1];
        h0 += w_gg * (k->Te[0] + k->Ve[0] + k->dboc[0]) + w_uu * (k->Te[1] + k->Ve[1] + k->dboc[1]);
        h0 += w / k->R + d_mass * w_gu * k->w_gu_sym + w_gu * (k->Te_gu + k->Ve_gu);
        h1 -= qe * ze + w * qR * k->R;
        h2 -= 0.5 * w * k->ap_rest;
        for (int j = 0; j < M_DVR; ++j) {
            double bgj = b[j], buj = b[M_DVR + j];
            double agj = a[j], auj = a[M_DVR + j];
            h0 += T_dvr[(size_t)i * (size_t)M_DVR + (size_t)j] * (ag * bgj + au * buj);
            h0 += 0.5 * d_mass * k->p_gu * D_dvr[(size_t)i * (size_t)M_DVR + (size_t)j] *
                  ((au * bgj - ag * buj) + (bu * agj - bg * auj));
        }
    }
    if (h0_out) *h0_out = h0;
    if (h1_out) *h1_out = h1;
    if (h2_out) *h2_out = h2;
}

static void aim_joint_rspt_solve(
    int M_DVR, int dim, const aim_eto_rknot *knots, double mA, double mB, double M_nuc,
    double origin, const double *ev_zero, const double *U_zero,
    double *E1_out, double *E2_out, double *c1_out, double *c2_out)
{
    const double qe_star = 1.0 + 1.0 / (M_nuc + 1.0);
    /* Form v1 = H1 * c0 where U_zero[row * dim + col] gives mode col */
    double v1[56];
    for (int i = 0; i < M_DVR; ++i) {
        double zA = -0.5 * knots[i].R - origin, zB = 0.5 * knots[i].R - origin;
        double e_stark[2];
        for (int ch = 0; ch < 2; ++ch) {
            double ze = knots[i].z_diag[ch] - origin;
            double cm = (mA * zA + mB * zB + ze) / (M_nuc + 1.0);
            e_stark[ch] = -(zA + zB - ze - cm);
        }
        double hgu = qe_star * knots[i].z_gu;
        double cg0 = U_zero[(size_t)i * (size_t)dim];
        double cu0 = U_zero[(size_t)(M_DVR + i) * (size_t)dim];
        v1[i] = e_stark[0] * cg0 + hgu * cu0;
        v1[M_DVR + i] = hgu * cg0 + e_stark[1] * cu0;
    }

    double E1 = 0.0, E2_h1 = 0.0, E2_h2 = 0.0;
    double c1[56] = {0.0};
    for (int i = 0; i < M_DVR; ++i) {
        double cg0 = U_zero[(size_t)i * (size_t)dim];
        double cu0 = U_zero[(size_t)(M_DVR + i) * (size_t)dim];
        E1 += cg0 * v1[i] + cu0 * v1[M_DVR + i];
        E2_h2 -= 0.5 * knots[i].ap_rest * (cg0 * cg0 + cu0 * cu0);
    }
    for (int m = 1; m < dim; ++m) {
        double qm = 0.0;
        for (int r = 0; r < dim; ++r) qm += U_zero[(size_t)r * (size_t)dim + (size_t)m] * v1[r];
        double denom = ev_zero[m] - ev_zero[0];
        if (fabs(denom) <= 1e-12) continue;
        double a1 = -qm / denom;
        E2_h1 -= qm * qm / denom;
        for (int r = 0; r < dim; ++r) c1[r] += a1 * U_zero[(size_t)r * (size_t)dim + (size_t)m];
    }
    *E1_out = E1;
    *E2_out = E2_h1 + E2_h2;
    if (c1_out) memcpy(c1_out, c1, (size_t)dim * sizeof(double));
    if (!c2_out) return;

    double w2[56], n1 = 0.0;
    for (int r = 0; r < dim; ++r) n1 += c1[r] * c1[r];
    for (int i = 0; i < M_DVR; ++i) {
        double zA = -0.5 * knots[i].R - origin, zB = 0.5 * knots[i].R - origin;
        double e_stark[2];
        for (int ch = 0; ch < 2; ++ch) {
            double ze = knots[i].z_diag[ch] - origin;
            double cm = (mA * zA + mB * zB + ze) / (M_nuc + 1.0);
            e_stark[ch] = -(zA + zB - ze - cm);
        }
        double hgu = qe_star * knots[i].z_gu;
        double h2 = -0.5 * knots[i].ap_rest;
        double cg0 = U_zero[(size_t)i * (size_t)dim], cu0 = U_zero[(size_t)(M_DVR + i) * (size_t)dim];
        double cg1 = c1[i], cu1 = c1[M_DVR + i];
        w2[i]         = e_stark[0] * cg1 + hgu * cu1 - E1 * cg1 + h2 * cg0;
        w2[M_DVR + i] = hgu * cg1 + e_stark[1] * cu1 - E1 * cu1 + h2 * cu0;
    }
    for (int r = 0; r < dim; ++r) c2_out[r] = -0.5 * n1 * U_zero[(size_t)r * (size_t)dim];
    for (int m = 1; m < dim; ++m) {
        double pm = 0.0;
        for (int r = 0; r < dim; ++r) pm += U_zero[(size_t)r * (size_t)dim + (size_t)m] * w2[r];
        double denom = ev_zero[m] - ev_zero[0];
        if (fabs(denom) <= 1e-12) continue;
        double a2 = -pm / denom;
        for (int r = 0; r < dim; ++r) c2_out[r] += a2 * U_zero[(size_t)r * (size_t)dim + (size_t)m];
    }
}

int32_t aim_eto_solve_joint_3body(aim_ctx *ctx, int32_t is_hd_plus, double R_cl, double c_au,
                                  int32_t finite_nucleus, int32_t compute_response, aim_eto_joint3_summary *out)
{
    if (!out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    double mA = AIM_M_PROTON_AU;
    double mB = is_hd_plus ? AIM_M_DEUTERON_AU : AIM_M_PROTON_AU;
    double M_nuc = mA + mB;
    double mu_nuc = (mA * mB) / M_nuc;
    double d_mass = 0.5 * (1.0 / mA - 1.0 / mB);

    enum { M_DVR = 28 };
    const double R_min = 0.65, R_max = 4.95;
    const double hR = (R_max - R_min) / (double)(M_DVR + 1);
    if (!isfinite(R_cl) || isnan(c_au)) return AIM_ERR_ARG;
    if (R_cl < R_min + hR || R_cl > R_max - hR) return AIM_ERR_RANGE;

    aim_eto_rknot *knots = (aim_eto_rknot *)calloc((size_t)M_DVR, sizeof(aim_eto_rknot));
    aim_eto_state_ctx *states = (aim_eto_state_ctx *)calloc((size_t)M_DVR, sizeof(*states));
    double *T_dvr = (double *)calloc((size_t)M_DVR * (size_t)M_DVR, sizeof(double));
    double *D_dvr = (double *)calloc((size_t)M_DVR * (size_t)M_DVR, sizeof(double));
    const int32_t dim = 2 * M_DVR;
    double *H = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    double *ev_zero = (double *)calloc((size_t)dim, sizeof(double));
    double *U_zero = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    if (!knots || !states || !T_dvr || !D_dvr || !H || !ev_zero || !U_zero) {
        free(knots); free(states); free(T_dvr); free(D_dvr); free(H); free(ev_zero); free(U_zero);
        return AIM_ERR_NOMEM;
    }

    for (int i = 0; i < M_DVR; ++i) {
        double Ri = R_min + (double)(i + 1) * hR;
        int32_t do_resp = compute_response && (i == 6 || i == 8 || i == 11);
        int32_t rc = aim_eto_compute_rknot(ctx, Ri, mA, mB, c_au, finite_nucleus, do_resp, knots + i, states + i);
        if (rc != AIM_OK) {
            aim_eto_free_ctx_array(states, (size_t)M_DVR);
            free(knots); free(states); free(T_dvr); free(D_dvr); free(H); free(ev_zero); free(U_zero);
            return rc;
        }
    }

    double L = R_max - R_min;
    double p[M_DVR], sine[M_DVR][M_DVR], dp_sine[M_DVR][M_DVR], weighted_sine[M_DVR][M_DVR];
    for (int k = 0; k < M_DVR; ++k) p[k] = AIM_ETO_PI * (k + 1) / L;
    for (int i = 0; i < M_DVR; ++i)
        for (int k = 0; k < M_DVR; ++k) {
            sine[i][k] = sin((i + 1) * hR * p[k]);
            dp_sine[i][k] = p[k] * cos((i + 1) * hR * p[k]);
            weighted_sine[i][k] = p[k] * p[k] * sine[i][k];
        }
    int32_t operator_status = aim_dgemm(0, 1, M_DVR, M_DVR, M_DVR,
                                        1.0 / (mu_nuc * (M_DVR + 1)),
                                        &weighted_sine[0][0], &sine[0][0], 0.0, T_dvr);
    if (operator_status == AIM_OK)
        operator_status = aim_dgemm(0, 1, M_DVR, M_DVR, M_DVR, 2.0 / (M_DVR + 1),
                                    &dp_sine[0][0], &sine[0][0], 0.0, D_dvr);
    if (operator_status != AIM_OK) {
        aim_eto_free_ctx_array(states, (size_t)M_DVR);
        free(knots); free(states); free(T_dvr); free(D_dvr); free(H); free(ev_zero); free(U_zero);
        return operator_status;
    }

    if (compute_response) {
        const int probes[3] = {6, 8, 11};
        for (int i = 0; i < M_DVR; ++i) {
            int a = i <= probes[1] ? probes[0] : probes[1];
            int b = i <= probes[1] ? probes[1] : probes[2];
            if (i == a || i == b) continue;
            double t = fmin(1.0, fmax(0.0, (double)(i - a) / (b - a)));
            knots[i].ap_rest = (1.0 - t) * knots[a].ap_rest + t * knots[b].ap_rest;
            knots[i].at_tot = (1.0 - t) * knots[a].at_tot + t * knots[b].at_tot;
            knots[i].sigA = (1.0 - t) * knots[a].sigA + t * knots[b].sigA;
            knots[i].sigB = (1.0 - t) * knots[a].sigB + t * knots[b].sigB;
        }
    }

    memset(H, 0, (size_t)dim * (size_t)dim * sizeof(double));
    for (int i = 0; i < M_DVR; ++i) {
        for (int j = 0; j < M_DVR; ++j) {
            double tij = T_dvr[(size_t)i * (size_t)M_DVR + (size_t)j];
            double v_g = (i == j) ? (knots[i].Eg + knots[i].dboc[0]) : 0.0;
            double v_u = (i == j) ? (knots[i].Eu + knots[i].dboc[1]) : 0.0;
            H[(size_t)i * (size_t)dim + (size_t)j] = tij + v_g;
            H[(size_t)(M_DVR + i) * (size_t)dim + (size_t)(M_DVR + j)] = tij + v_u;
            double w_na = 0.5 * d_mass *
                          (D_dvr[(size_t)j * (size_t)M_DVR + (size_t)i] * knots[j].p_gu -
                           knots[i].p_gu * D_dvr[(size_t)i * (size_t)M_DVR + (size_t)j]);
            double w_diag = (i == j) ? (d_mass * knots[i].w_gu_sym) : 0.0;
            H[(size_t)i * (size_t)dim + (size_t)(M_DVR + j)] = w_na + w_diag;
            H[(size_t)(M_DVR + j) * (size_t)dim + (size_t)i] = w_na + w_diag;
        }
    }
    if (aim_dsyev(dim, H, ev_zero, U_zero) != AIM_OK) {
        aim_eto_free_ctx_array(states, (size_t)M_DVR);
        free(knots); free(states); free(T_dvr); free(D_dvr); free(H); free(ev_zero); free(U_zero);
        return AIM_ERR_CONVERGE;
    }

    out->E0_ha = ev_zero[0];
    out->nu01_cm1 = (ev_zero[1] - ev_zero[0]) * AIM_HARTREE_TO_CM1;

    double cg[M_DVR], cu[M_DVR];
    for (int i = 0; i < M_DVR; ++i) {
        cg[i] = U_zero[(size_t)i * (size_t)dim];
        cu[i] = U_zero[(size_t)(M_DVR + i) * (size_t)dim];
    }

    double c0_vec[2 * M_DVR], c1_vec[2 * M_DVR], c2_vec[2 * M_DVR];
    for (int i = 0; i < M_DVR; ++i) {
        c0_vec[i] = cg[i];
        c0_vec[M_DVR + i] = cu[i];
    }
    double sum0_ind = 0.0;
    aim_joint_indep_terms(M_DVR, knots, T_dvr, D_dvr, d_mass, mA, mB, M_nuc, c0_vec, c0_vec, &sum0_ind, NULL, NULL);
    out->matrix_energy_closure_err_ha = fabs(sum0_ind - ev_zero[0]);

    double E2_0 = NAN;
    if (compute_response) {
        double E1_0 = 0.0, E1_10 = 0.0, E2_10 = 0.0;
        aim_joint_rspt_solve(M_DVR, dim, knots, mA, mB, M_nuc, 0.0, ev_zero, U_zero, &E1_0, &E2_0, c1_vec, c2_vec);
        aim_joint_rspt_solve(M_DVR, dim, knots, mA, mB, M_nuc, 10.0, ev_zero, U_zero, &E1_10, &E2_10, NULL, NULL);
        (void)E1_10;
        out->alpha_par_au = -2.0 * E2_0;
        out->origin_shift_10bohr_err = 2.0 * fabs(E2_10 - E2_0);

        double h0_01 = 0.0, h1_00 = 0.0, h0_11 = 0.0, h0_02 = 0.0, h1_01 = 0.0, h2_00 = 0.0;
        aim_joint_indep_terms(M_DVR, knots, T_dvr, D_dvr, d_mass, mA, mB, M_nuc, c0_vec, c1_vec, &h0_01, NULL, NULL);
        aim_joint_indep_terms(M_DVR, knots, T_dvr, D_dvr, d_mass, mA, mB, M_nuc, c0_vec, c0_vec, NULL, &h1_00, &h2_00);
        aim_joint_indep_terms(M_DVR, knots, T_dvr, D_dvr, d_mass, mA, mB, M_nuc, c1_vec, c1_vec, &h0_11, NULL, NULL);
        aim_joint_indep_terms(M_DVR, knots, T_dvr, D_dvr, d_mass, mA, mB, M_nuc, c0_vec, c2_vec, &h0_02, NULL, NULL);
        aim_joint_indep_terms(M_DVR, knots, T_dvr, D_dvr, d_mass, mA, mB, M_nuc, c0_vec, c1_vec, NULL, &h1_01, NULL);
        double sum1_ind = 2.0 * h0_01 + h1_00;
        double sum2_ind = h0_11 + 2.0 * h0_02 + 2.0 * h1_01 + h2_00;
        out->matrix_energy_closure_err_ha = fmax(out->matrix_energy_closure_err_ha, fabs(sum1_ind - E1_0));
        out->matrix_energy_closure_err_ha = fmax(out->matrix_energy_closure_err_ha, fabs(sum2_ind - E2_0));
    } else {
        out->alpha_par_au = NAN;
        out->origin_shift_10bohr_err = NAN;
    }

    double norm_chk = 0.0, t_rad = 0.0, t_diag = 0.0, cross = 0.0;
    double M_total = M_nuc + 1.0;
    const double qR = (mA - mB) / (2.0 * M_total);
    const double qe = -1.0 - 1.0 / M_total;
    for (int i = 0; i < M_DVR; ++i) {
        double wg = cg[i] * cg[i], wu = cu[i] * cu[i], wi = wg + wu;
        norm_chk += wi;
        out->T_elec_ha += wg * knots[i].Te[0] + wu * knots[i].Te[1] + 2.0 * cg[i] * cu[i] * knots[i].Te_gu;
        t_diag += wg * knots[i].dboc[0] + wu * knots[i].dboc[1];
        out->small_comp_elec += wg * knots[i].small_frac[0] + wu * knots[i].small_frac[1] +
                                2.0 * cg[i] * cu[i] * knots[i].small_gu;
        out->exp_R_bohr += wi * knots[i].R;
        out->exp_inv_R_au += wi / knots[i].R;
        out->exp_ze_rel_bohr +=
            wg * knots[i].z_diag[0] + 2.0 * cg[i] * cu[i] * knots[i].z_gu + wu * knots[i].z_diag[1];
        out->alpha_perp_au += wi * knots[i].at_tot;
        out->sigma_A_ppm += wi * knots[i].sigA;
        out->sigma_B_ppm += wi * knots[i].sigB;
        for (int atom = 0; atom < 2; ++atom) {
            const double *inv_r = knots[i].inv_radius[atom];
            double expectation = wg * inv_r[0] + 2.0 * cg[i] * cu[i] * inv_r[1] + wu * inv_r[2];
            double *sigma = atom == 0 ? &out->sigma_dia_A_ppm : &out->sigma_dia_B_ppm;
            double magnetic_c = c_au > 0.0 && c_au < 1e7 ? c_au : AIM_C_AU;
            *sigma += 1e6 * expectation / (3.0 * magnetic_c * magnetic_c);
        }
    }
    if (fabs(norm_chk - 1.0) > 1e-9) {
        aim_eto_free_ctx_array(states, (size_t)M_DVR);
        free(knots); free(states); free(T_dvr); free(D_dvr); free(H); free(ev_zero); free(U_zero);
        return AIM_ERR_CONVERGE;
    }

    double Tcg[M_DVR], Tcu[M_DVR], Dcg[M_DVR], Dcu[M_DVR];
    double pcu[M_DVR], pcg[M_DVR], dot_cg_Tcg = 0.0, dot_cu_Tcu = 0.0;
    double dot_pcu_Dcg = 0.0, dot_pcg_Dcu = 0.0;
    for (int i = 0; i < M_DVR; ++i) {
        pcu[i] = knots[i].p_gu * cu[i];
        pcg[i] = knots[i].p_gu * cg[i];
        cross += 2.0 * cg[i] * cu[i] * knots[i].w_gu_sym;
    }
    int32_t linalg_status = aim_dgemv(0, M_DVR, M_DVR, 1.0, T_dvr, cg, 0.0, Tcg);
    if (linalg_status == AIM_OK) linalg_status = aim_dgemv(0, M_DVR, M_DVR, 1.0, T_dvr, cu, 0.0, Tcu);
    if (linalg_status == AIM_OK) linalg_status = aim_dgemv(0, M_DVR, M_DVR, 1.0, D_dvr, cg, 0.0, Dcg);
    if (linalg_status == AIM_OK) linalg_status = aim_dgemv(0, M_DVR, M_DVR, 1.0, D_dvr, cu, 0.0, Dcu);
    if (linalg_status == AIM_OK) linalg_status = aim_ddot(M_DVR, cg, Tcg, &dot_cg_Tcg);
    if (linalg_status == AIM_OK) linalg_status = aim_ddot(M_DVR, cu, Tcu, &dot_cu_Tcu);
    if (linalg_status == AIM_OK) linalg_status = aim_ddot(M_DVR, pcu, Dcg, &dot_pcu_Dcg);
    if (linalg_status == AIM_OK) linalg_status = aim_ddot(M_DVR, pcg, Dcu, &dot_pcg_Dcu);
    if (linalg_status != AIM_OK) {
        aim_eto_free_ctx_array(states, (size_t)M_DVR);
        free(knots); free(states); free(T_dvr); free(D_dvr); free(H); free(ev_zero); free(U_zero);
        return linalg_status;
    }
    t_rad = dot_cg_Tcg + dot_cu_Tcu;
    cross += dot_pcu_Dcg - dot_pcg_Dcu;
    out->T_nuc_A_ha = mu_nuc / mA * (t_rad + t_diag) + cross / (2.0 * mA);
    out->T_nuc_B_ha = mu_nuc / mB * (t_rad + t_diag) - cross / (2.0 * mB);
    double cm = ((mB - mA) * 0.5 * out->exp_R_bohr + out->exp_ze_rel_bohr) / M_total;
    out->exp_z_A_bohr = -0.5 * out->exp_R_bohr - cm;
    out->exp_z_B_bohr = 0.5 * out->exp_R_bohr - cm;
    out->mu_z_cm_au = qR * out->exp_R_bohr + qe * out->exp_ze_rel_bohr;

    aim_joint_density_cache density_cache = {0};
    int32_t status = is_hd_plus ? aim_joint_density_cache_build(M_DVR, states, knots, &density_cache) : AIM_OK;
    double dg0[M_DVR] = {0}, du0[M_DVR] = {0};
    double dg1[M_DVR] = {0}, du1[M_DVR] = {0};
    double dg2[M_DVR] = {0}, du2[M_DVR] = {0};
    if (status == AIM_OK) status = aim_dgemv(0, M_DVR, M_DVR, 1.0, D_dvr, cg, 0.0, dg0);
    if (status == AIM_OK) status = aim_dgemv(0, M_DVR, M_DVR, 1.0, D_dvr, cu, 0.0, du0);
    if (compute_response && status == AIM_OK) {
        status = aim_dgemv(0, M_DVR, M_DVR, 1.0, D_dvr, c1_vec, 0.0, dg1);
        if (status == AIM_OK) status = aim_dgemv(0, M_DVR, M_DVR, 1.0, D_dvr, c1_vec + M_DVR, 0.0, du1);
        if (status == AIM_OK) status = aim_dgemv(0, M_DVR, M_DVR, 1.0, D_dvr, c2_vec, 0.0, dg2);
        if (status == AIM_OK) status = aim_dgemv(0, M_DVR, M_DVR, 1.0, D_dvr, c2_vec + M_DVR, 0.0, du2);
    }
    if (status == AIM_OK) {
        aim_joint_energy_measure m = {
            dg0, du0,
            compute_response ? c1_vec : NULL, compute_response ? (c1_vec + M_DVR) : NULL,
            compute_response ? dg1 : NULL, compute_response ? du1 : NULL,
            compute_response ? c2_vec : NULL, compute_response ? (c2_vec + M_DVR) : NULL,
            compute_response ? dg2 : NULL, compute_response ? du2 : NULL,
            {0.0, 0.0}, {0.0, 0.0}
        };
        double na = 0.0, nb = 0.0;
        status = aim_joint_populations(
            M_DVR, states, knots, cg, cu, dg0, du0, is_hd_plus ? 1 : 0, 0,
            &na, &nb, &m, is_hd_plus ? &density_cache : NULL);
        if (status == AIM_OK) {
            out->joint_N_A = na;
            out->joint_N_B = nb;
            out->regional_energy_closure_err_ha = fabs(m.energy[0] + m.energy[1] - ev_zero[0]);
            if (compute_response) {
                out->regional_c2_par_ha[0] = m.c2_energy[0];
                out->regional_c2_par_ha[1] = m.c2_energy[1];
                out->regional_energy_closure_err_ha = fmax(
                    out->regional_energy_closure_err_ha,
                    fabs((m.c2_energy[0] + m.c2_energy[1]) - E2_0));
            } else {
                out->regional_c2_par_ha[0] = NAN;
                out->regional_c2_par_ha[1] = NAN;
            }
        }
    }
    if (status == AIM_OK)
        status = aim_joint_topology(M_DVR, states, knots, cg, cu, R_cl, is_hd_plus,
                                    is_hd_plus ? &density_cache : NULL, out);
    if (status == AIM_OK)
        status = aim_joint_marginal_events(M_DVR, states, knots, U_zero, ev_zero[1] - ev_zero[0], out);

    aim_joint_density_cache_free(&density_cache);
    aim_eto_free_ctx_array(states, (size_t)M_DVR);
    free(knots); free(states); free(T_dvr); free(D_dvr); free(H); free(ev_zero); free(U_zero);
    return status;
}

/* Body-fixed electronic density in coordinates relative to the nuclear
 * midpoint. For moving nuclei, trace over R at fixed electronic coordinates
 * with the normalized radial DVR coefficients. U contains the two lowest
 * states of this SAME Hamiltonian; at clamped R the two states are g and u. */
typedef struct aim_eto_radial_sample {
    int left, right;
    double R, weight[2], channel[2][2];
} aim_eto_radial_sample;

typedef struct aim_eto_marginal_rule {
    double hR, start;
    int subdivisions;
    double *sine_coeff;
    aim_eto_radial_sample *samples;
} aim_eto_marginal_rule;

typedef struct aim_eto_beat {
    int n;
    const aim_eto_state_ctx *s;
    const aim_eto_rknot *k;
    const double *U;
    double gap;
    const aim_eto_marginal_rule *rule;
} aim_eto_beat;

typedef struct aim_eto_beat_jet_data {
    aim_joint_ax_pair ground;
    aim_joint_ax_pair mean;
    aim_joint_ax_pair inter;
} aim_eto_beat_jet_data;

static void aim_eto_radial_sample_at(const aim_eto_beat *b, double R, double w, aim_eto_radial_sample *q)
{
    const aim_eto_marginal_rule *rule = b->rule;
    double grid = (R - b->k[0].R) / rule->hR;
    int left = (int)floor(grid);
    if (left < 0) left = 0;
    if (left >= b->n - 1) left = b->n - 2;
    q->left = left;
    q->right = left + 1;
    q->R = R;
    double t = fmin(1.0, fmax(0.0, grid - left));
    q->weight[0] = w * (1.0 - t) * pow(b->k[left].R / R, 3);
    q->weight[1] = w * t * pow(b->k[left + 1].R / R, 3);
    memset(q->channel, 0, sizeof(q->channel));
    double phi = AIM_ETO_PI * (R - rule->start) / ((b->n + 1) * rule->hR);
    for (int j = 0; j < b->n; ++j) {
        double v = sin((j + 1) * phi);
        for (int ch = 0; ch < 2; ++ch)
            for (int state = 0; state < 2; ++state)
                q->channel[ch][state] += v * rule->sine_coeff[(2 * ch + state) * b->n + j];
    }
}

static void aim_eto_radial_panel(const aim_eto_beat *b, double a, double d, aim_eto_radial_sample *samples)
{
    const double node[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
    const double weight[4] = {0.3478548451374539, 0.6521451548625461, 0.6521451548625461, 0.3478548451374539};
    for (int j = 0; j < 4; ++j)
        aim_eto_radial_sample_at(b, 0.5 * (a + d) + 0.5 * (d - a) * node[j], 0.5 * (d - a) * weight[j], &samples[j]);
}

static int32_t aim_eto_marginal_rule_init(aim_eto_beat *b, int subdivisions, aim_eto_marginal_rule *rule)
{
    rule->hR = b->k[1].R - b->k[0].R;
    rule->start = b->k[0].R - rule->hR;
    rule->subdivisions = subdivisions;
    int panels = (b->n + 1) * subdivisions;
    rule->sine_coeff = calloc((size_t)b->n * 4u, sizeof(*rule->sine_coeff));
    rule->samples = calloc((size_t)panels * 4u, sizeof(*rule->samples));
    if (!rule->sine_coeff || !rule->samples) {
        free(rule->sine_coeff);
        free(rule->samples);
        return AIM_ERR_NOMEM;
    }
    b->rule = rule;
    double scale = 2.0 / ((b->n + 1) * sqrt(rule->hR));
    int dim = 2 * b->n;
    double moment = 0.0;
    for (int i = 0; i < b->n; ++i)
        for (int ch = 0; ch < 2; ++ch) {
            int base = (ch * b->n + i) * dim;
            moment += b->k[i].R * b->U[base] * b->U[base + 1];
        }
    double phase[2] = {1.0, copysign(1.0, moment)};
    for (int j = 0; j < b->n; ++j)
        for (int i = 0; i < b->n; ++i) {
            double d = scale * sin(AIM_ETO_PI * (j + 1) * (i + 1) / (b->n + 1));
            for (int ch = 0; ch < 2; ++ch)
                for (int state = 0; state < 2; ++state)
                    rule->sine_coeff[(2 * ch + state) * b->n + j] +=
                        phase[state] * d * b->U[(ch * b->n + i) * dim + state];
        }
    double width = rule->hR / subdivisions;
    for (int j = 0; j < panels; ++j)
        aim_eto_radial_panel(b, rule->start + j * width, rule->start + (j + 1) * width, &rule->samples[4 * j]);
    return AIM_OK;
}

static void aim_eto_accumulate_marginal_jet(
    const aim_eto_beat *b, double z, const aim_eto_radial_sample *q, int force_branch,
    aim_joint_ax_pair d[3])
{
    for (int j = 0; j < 2; ++j) {
        if (q->weight[j] == 0.0) continue;
        int i = j == 0 ? q->left : q->right;
        double scale = b->k[i].R / q->R, scale2 = scale * scale;
        aim_joint_ax_spinor sp[2];
        aim_joint_axis_ch_jet(&b->s[i], &b->k[i], scale * z, force_branch, sp);
        double g0 = q->channel[0][0], u0 = q->channel[1][0];
        double g1 = q->channel[0][1], u1 = q->channel[1][1];
        aim_joint_ax_pair p00 = aim_joint_axis_dot_jet(sp, g0, u0, g0, u0);
        aim_joint_ax_pair p11 = aim_joint_axis_dot_jet(sp, g1, u1, g1, u1);
        aim_joint_ax_pair p01 = aim_joint_axis_dot_jet(sp, g0, u0, g1, u1);
        const aim_joint_ax_pair *arr[3] = {&p00, &p11, &p01};
        double w = q->weight[j];
        for (int k = 0; k < 3; ++k) {
            d[k].val += w * arr[k]->val;
            d[k].dz  += w * scale * arr[k]->dz;
            d[k].dzz += w * scale2 * arr[k]->dzz;
            d[k].dxx += w * scale2 * arr[k]->dxx;
        }
    }
}

static aim_eto_beat_jet_data aim_eto_beat_jet(const aim_eto_beat *b, double z, int need_hess)
{
    (void)need_hess;
    aim_joint_ax_pair d[3];
    memset(d, 0, sizeof(d));
    if (b->rule) {
        double cusp = 2.0 * fabs(z), width = b->rule->hR / b->rule->subdivisions;
        int panels = (b->n + 1) * b->rule->subdivisions;
        double total_end = b->rule->start + (double)panels * width;
        for (int i = 0; i < panels; ++i) {
            double a = b->rule->start + i * width, end = a + width;
            aim_eto_radial_sample split[8];
            const aim_eto_radial_sample *nodes = &b->rule->samples[4 * i];
            int n = 4;
            if (cusp > a && cusp < end) {
                aim_eto_radial_panel(b, a, cusp, &split[0]);
                aim_eto_radial_panel(b, cusp, end, &split[4]);
                nodes = split;
                n = 8;
            }
            for (int j = 0; j < n; ++j)
                aim_eto_accumulate_marginal_jet(b, z, &nodes[j], -1, d);
        }
        if (cusp > b->rule->start && cusp < total_end) {
            aim_eto_radial_sample q;
            aim_eto_radial_sample_at(b, cusp, 1.0, &q);
            aim_joint_ax_pair dout[3], din[3];
            memset(dout, 0, sizeof(dout));
            memset(din, 0, sizeof(din));
            aim_eto_accumulate_marginal_jet(b, z, &q, 0, dout);
            aim_eto_accumulate_marginal_jet(b, z, &q, 1, din);
            double sgn_z = (z >= 0.0) ? 1.0 : -1.0;
            for (int k = 0; k < 3; ++k) {
                d[k].dzz += 2.0 * sgn_z * (dout[k].dz - din[k].dz);
            }
        }
    } else {
        aim_joint_ax_spinor sp[2];
        aim_joint_axis_ch_jet(b->s, b->k, z, -1, sp);
        d[0] = aim_joint_axis_dot_jet(sp, 1.0, 0.0, 1.0, 0.0);
        d[1] = aim_joint_axis_dot_jet(sp, 0.0, 1.0, 0.0, 1.0);
        d[2] = aim_joint_axis_dot_jet(sp, 1.0, 0.0, 0.0, 1.0);
    }
    aim_eto_beat_jet_data out;
    out.ground = d[0];
    out.mean.val = (d[0].val + 0.01 * d[1].val) / 1.01;
    out.mean.dz  = (d[0].dz  + 0.01 * d[1].dz)  / 1.01;
    out.mean.dzz = (d[0].dzz + 0.01 * d[1].dzz) / 1.01;
    out.mean.dxx = (d[0].dxx + 0.01 * d[1].dxx) / 1.01;
    out.inter.val = 0.2 * d[2].val / 1.01;
    out.inter.dz  = 0.2 * d[2].dz  / 1.01;
    out.inter.dzz = 0.2 * d[2].dzz / 1.01;
    out.inter.dxx = 0.2 * d[2].dxx / 1.01;
    return out;
}

typedef enum aim_eto_beat_field {
    AIM_ETO_BEAT_GROUND,
    AIM_ETO_BEAT_COHERENT,
    AIM_ETO_BEAT_NODE
} aim_eto_beat_field;

static double aim_eto_beat_rootfun(const aim_eto_beat *b, double z, aim_eto_beat_field field, double c)
{
    aim_eto_beat_jet_data j = aim_eto_beat_jet(b, z, 0);
    if (field == AIM_ETO_BEAT_NODE) return j.inter.val;
    if (field == AIM_ETO_BEAT_GROUND) return j.ground.dz;
    return j.mean.dz + c * j.inter.dz;
}

static int aim_eto_beat_root(const aim_eto_beat *b, double a, double d, aim_eto_beat_field field, double c,
                             double *z)
{
    double fa = aim_eto_beat_rootfun(b, a, field, c);
    double fd = aim_eto_beat_rootfun(b, d, field, c);
    if (!isfinite(fa) || !isfinite(fd) || (fa > 0 && fd > 0) || (fa < 0 && fd < 0) || (fa == 0 && fd == 0))
        return 0;
    if (fa == 0 || fd == 0) {
        *z = fa == 0 ? a : d;
        return 1;
    }
    for (int i = 0; i < 48; ++i) {
        double m = 0.5 * (a + d), fm = aim_eto_beat_rootfun(b, m, field, c);
        if (!isfinite(fm)) return 0;
        if (fm == 0.0) { *z = m; return 1; }
        if ((fm > 0) == (fa > 0)) { a = m; fa = fm; }
        else d = m;
    }
    *z = 0.5 * (a + d);
    return 1;
}

static int aim_eto_beat_sign(double x, double tol)
{
    return x > tol ? 1 : (x < -tol ? -1 : 0);
}

static int aim_eto_beat_event(const aim_eto_beat *b, double extent, aim_eto_beat_field field, double c,
                              aim_eto_series_topology *t)
{
    double z = 0.0;
    if (!aim_eto_beat_root(b, -extent, extent, field, c, &z))
        return 0;
    aim_eto_beat_jet_data j = aim_eto_beat_jet(b, z, 1);
    double dzA = j.mean.dz;
    double dzB = j.inter.dz;
    if (field == AIM_ETO_BEAT_NODE) {
        if (fabs(dzB) <= 1e-12) return 0;
        c = -dzA / dzB;
        if (!isfinite(c) || fabs(c) > 1.0) return 0;
    }
    double sine = sqrt(fmax(0.0, 1.0 - c * c));
    if (fabs(dzA + c * dzB) > 1e-8 || fabs(b->gap * sine * j.inter.val) > 1e-8)
        return 0;
    double xx = j.mean.dxx + c * j.inter.dxx;
    double zz = j.mean.dzz + c * j.inter.dzz;
    double tt = -b->gap * b->gap * j.inter.val * c;
    double tz = -b->gap * sine * dzB;
    double radius = hypot(tt - zz, 2.0 * tz) * 0.5, center = 0.5 * (tt + zz);
    double roots[4] = {xx, xx, center + radius, center - radius};
    double scale = fmax(fabs(xx), fabs(center) + radius);
    double tol = fmax(1e-14, scale * 1e-10);
    int rank = 0, sig = 0;
    for (int k = 0; k < 4; ++k) {
        int sgn = aim_eto_beat_sign(roots[k], tol);
        rank += sgn != 0;
        sig += sgn;
    }
    if (rank != 4 || xx >= 0.0 || zz <= 0.0)
        return 0;
    t->event_rank = rank;
    t->event_sig = sig;
    t->event_t = acos(c) / b->gap;
    t->event_z = z;
    return 1;
}

enum { AIM_ETO_AXIAL_STEPS = 1024 };

static int aim_eto_axial_counts(const aim_eto_beat *b, double limit, const double *slopes,
                                int stride, int32_t counts[4])
{
    const double floor_rho = 1e-8;
    double za = -limit, last = -2.0 * limit;
    double slope = slopes[0];
    memset(counts, 0, 4u * sizeof(*counts));
    for (int i = stride; i <= AIM_ETO_AXIAL_STEPS; i += stride) {
        double zb = limit * (2.0 * i / AIM_ETO_AXIAL_STEPS - 1.0);
        double next = slopes[i];
        if ((slope > 0.0) != (next > 0.0)) {
            double z = 0.0;
            if (!aim_eto_beat_root(b, za, zb, AIM_ETO_BEAT_GROUND, 0.0, &z))
                return 0;
            aim_eto_beat_jet_data gj = aim_eto_beat_jet(b, z, 1);
            double f = gj.ground.val;
            if (f > floor_rho && fabs(z - last) > 1e-6 * limit) {
                double xx = gj.ground.dxx;
                int sx = aim_eto_beat_sign(xx, 1e-8 * f);
                if (!sx) return 0;
                int positive_axes = 2 * (sx > 0) + (next > slope);
                counts[positive_axes]++;
                last = z;
            }
        }
        za = zb;
        slope = next;
    }
    return 1;
}

static void aim_eto_measure_topology(const aim_eto_beat *b, double R, aim_eto_series_topology *t)
{
    for (int j = 0; j < 4; ++j) t->counts[j] = -1;
    t->stationary_rank = t->event_rank = -1;
    t->event_sig = 0;
    t->bcp_z = t->event_z = t->event_t = NAN;
    t->gap = b->gap;
    double z = 0.0, extent = 0.3 * R;
    if (aim_eto_beat_root(b, -extent, extent, AIM_ETO_BEAT_GROUND, 0.0, &z)) {
        aim_eto_beat_jet_data j = aim_eto_beat_jet(b, z, 1);
        double f = j.ground.val, dx = j.ground.dxx, dz = j.ground.dzz;
        if (dx < -1e-12 * f && dz > 1e-12 * f) {
            t->stationary_rank = 3;
            t->bcp_z = z;
        }
    }
    if (isfinite(b->gap) && b->gap > 0.0) {
        if (!aim_eto_beat_event(b, extent, AIM_ETO_BEAT_NODE, 0.0, t)) {
            double c = aim_eto_beat_jet(b, isfinite(t->bcp_z) ? t->bcp_z : 0.0, 0).inter.val >= 0.0 ? 1.0 : -1.0;
            if (!aim_eto_beat_event(b, extent, AIM_ETO_BEAT_COHERENT, c, t))
                (void)aim_eto_beat_event(b, extent, AIM_ETO_BEAT_COHERENT, -c, t);
        }
    }
    double limit = 0.5 * R + 10.0;
    if (aim_eto_beat_jet(b, limit, 0).ground.val >= 1e-8 ||
        aim_eto_beat_jet(b, -limit, 0).ground.val >= 1e-8)
        return;
    double slopes[AIM_ETO_AXIAL_STEPS + 1];
    for (int i = 0; i <= AIM_ETO_AXIAL_STEPS; ++i) {
        double point = limit * (2.0 * i / AIM_ETO_AXIAL_STEPS - 1.0);
        slopes[i] = aim_eto_beat_rootfun(b, point, AIM_ETO_BEAT_GROUND, 0.0);
        if (!isfinite(slopes[i])) return;
    }
    int32_t coarse[4], fine[4];
    if (!aim_eto_axial_counts(b, limit, slopes, 2, coarse) ||
        !aim_eto_axial_counts(b, limit, slopes, 1, fine) ||
        memcmp(coarse, fine, sizeof(fine)) != 0 ||
        fine[0] - fine[1] + fine[2] - fine[3] != 1)
        return;
    memcpy(t->counts, fine, sizeof(fine));
}

static int32_t aim_joint_marginal_events(int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
                                         const double *U, double gap, aim_eto_joint3_summary *out)
{
    double mean_R = out->exp_R_bohr;
    aim_eto_beat b = {n, s, k, U, gap, NULL};
    aim_eto_series_topology coarse;
    for (int sub = 1; sub <= 2; ++sub) {
        aim_eto_marginal_rule rule;
        int32_t rc = aim_eto_marginal_rule_init(&b, sub, &rule);
        if (rc != AIM_OK) return rc;
        aim_eto_measure_topology(&b, mean_R, sub == 1 ? &coarse : &out->marginal_topology);
        free(rule.sine_coeff);
        free(rule.samples);
    }
    aim_eto_series_topology *t = &out->marginal_topology;
    if (memcmp(t->counts, coarse.counts, sizeof(t->counts)) != 0)
        for (int i = 0; i < 4; ++i) t->counts[i] = -1;
    if (t->stationary_rank != coarse.stationary_rank || fabs(t->bcp_z - coarse.bcp_z) > 1e-5) {
        t->stationary_rank = -1;
        t->bcp_z = NAN;
    }
    if (t->event_rank != coarse.event_rank || t->event_sig != coarse.event_sig ||
        fabs(t->event_z - coarse.event_z) > 1e-5 || fabs(t->event_t - coarse.event_t) * gap > 1e-5) {
        t->event_rank = -1;
        t->event_sig = 0;
        t->event_t = t->event_z = NAN;
    }
    out->z_bcp_bohr = t->bcp_z;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_eto_clamped_series_topology(const aim_eto_dm_config *cfg_in,
                                                     aim_eto_series_topology *out)
{
    aim_eto_dm_config cfg = *cfg_in;
    cfg.m_max = 0;
    aim_eto_state_ctx s;
    int32_t rc = aim_eto_setup_ctx(NULL, &cfg, &s);
    if (rc != AIM_OK) return rc;
    aim_eto_rknot *k = (aim_eto_rknot *)calloc(1, sizeof(*k));
    if (!k) {
        aim_eto_free_ctx(&s);
        return AIM_ERR_NOMEM;
    }
    rc = aim_joint_states(&s, k);
    if (rc == AIM_OK) {
        aim_eto_beat b = {1, &s, k, NULL, k->Eu - k->Eg, NULL};
        aim_eto_measure_topology(&b, cfg.R_bohr, out);
    }
    free(k);
    aim_eto_free_ctx(&s);
    return rc;
}
