/*
 * Prolate-spheroidal Laguerre-Legendre basis for two-centre Coulomb systems.
 * The one-electron Dirac solver eliminates the small component at each
 * trial energy. The field-response routines use a fixed midpoint magnetic
 * gauge and integrate the spin-averaged induced current. Axial density
 * separatrices are traced from the bond saddle; reflection symmetry
 * supplies the midplane when applicable.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/fci.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define AIM_ETO_PI        3.14159265358979323846264338327950288
#define AIM_ETO_C_AU      137.035999084
#define AIM_ETO_M_PROTON  1836.15267343
#define AIM_ETO_M_DEUT    3670.48296788
#define AIM_ETO_FM_TO_AU  (1.0 / 52917.7210903)
#define AIM_ETO_R_PROTON  (0.8414 * AIM_ETO_FM_TO_AU)
#define AIM_ETO_R_DEUT    (2.12799 * AIM_ETO_FM_TO_AU)

#define AIM_ETO_MAX_XI            64
#define AIM_ETO_MAX_ETA           64
#define AIM_ETO_MAX_M             16
#define AIM_ETO_LOCAL_BASIS_CAP   128

typedef struct aim_eto_u_probe_ctx {
    double  zeta;
    int32_t n_xi;
} aim_eto_u_probe_ctx;

static int32_t aim_eto_u_probe(double u, double *f_out, void *user)
{
    const aim_eto_u_probe_ctx *c = (const aim_eto_u_probe_ctx *)user;
    double cu = cosh(u);
    f_out[0] = (1.0 + cu) * exp(-c->zeta * (cu - 1.0)) * cos((double)(2 * c->n_xi + 4) * u);
    return AIM_OK;
}

static int32_t aim_eto_th_probe(double theta, double *f_out, void *user)
{
    int32_t deg = *(const int32_t *)user;
    f_out[0] = cos((double)deg * theta) + sin((double)deg * theta);
    return AIM_OK;
}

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

/* Assemble and solve Dirac-Maxwell min-max pencil S(E) = <sp|w(E)|sp> + <phi|V-E|phi>, B = <phi|phi> */
static int32_t aim_eto_solve_system(aim_eto_state_ctx *sc, int32_t Kramers_which)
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
    int32_t n_m = 2 * sc->m_max + 1;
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
    size_t npts_ns = npts * ns_size, npts_nsp = npts * nsp_size;
    size_t n2 = ns_size * ns_size, nsp2 = nsp_size * nsp_size;

    double *sp0_re = (double *)calloc(npts_ns, sizeof(double));
    double *sp0_im = (double *)calloc(npts_ns, sizeof(double));
    double *sp1_re = (double *)calloc(npts_ns, sizeof(double));
    double *sp1_im = (double *)calloc(npts_ns, sizeof(double));
    double *w_pt = (double *)calloc(npts, sizeof(double));
    double *V_pt = (double *)calloc(npts, sizeof(double));
    double *P_re  = (double *)calloc(npts_nsp, sizeof(double));
    double *P_im  = (double *)calloc(npts_nsp, sizeof(double));
    double *WP_re = (double *)calloc(npts_nsp, sizeof(double));
    double *WP_im = (double *)calloc(npts_nsp, sizeof(double));
    double *Vsp_re = (double *)calloc(nsp2, sizeof(double));
    double *Vsp_im = (double *)calloc(nsp2, sizeof(double));
    double *W_re = (double *)calloc(npts_ns, sizeof(double));
    double *W_im = (double *)calloc(npts_ns, sizeof(double));
    double *S_re = (double *)calloc(n2, sizeof(double));
    double *S_im = (double *)calloc(n2, sizeof(double));
    if (!sp0_re || !sp0_im || !sp1_re || !sp1_im || !w_pt || !V_pt ||
        !P_re || !P_im || !WP_re || !WP_im || !Vsp_re || !Vsp_im || !W_re || !W_im || !S_re || !S_im) {
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(P_re); free(P_im); free(WP_re); free(WP_im); free(Vsp_re); free(Vsp_im);
        free(W_re); free(W_im); free(S_re); free(S_im);
        return AIM_ERR_NOMEM;
    }

    double Bx = sc->cfg.b_field_au[0], By = sc->cfg.b_field_au[1], Bz = sc->cfg.b_field_au[2];
    double rt_kin = sqrt(sc->kin_scale);

    size_t n2d = (size_t)(sc->m_max + 1) * (size_t)n_sp;
    double *g_buf = (double *)calloc(n2d, sizeof(double));
    double *gu_buf = (double *)calloc(n2d, sizeof(double));
    double *gth_buf = (double *)calloc(n2d, sizeof(double));
    if (!g_buf || !gu_buf || !gth_buf) {
        free(g_buf); free(gu_buf); free(gth_buf);
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(P_re); free(P_im); free(WP_re); free(WP_im); free(Vsp_re); free(Vsp_im);
        free(W_re); free(W_im); free(S_re); free(S_im);
        return AIM_ERR_NOMEM;
    }

    size_t pt = 0;
    for (int32_t iu = 0; iu < sc->nu_q; ++iu) {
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

                w_pt[pt] = dV_2d * (2.0*AIM_ETO_PI / nphi);
                V_pt[pt] = aim_eto_eval_nuc_pot(sc, x, y, z, rA, rB);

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
                        double piz_re = rt_kin * (dval_dz * ep0_im) + Az * ph_re;
                        double piz_im = rt_kin * (-dval_dz * ep0_re) + Az * ph_im;
                        double pip_re = rt_kin * (op_plus * epp_im) + Ax * ph_re - Ay * ph_im;
                        double pip_im = rt_kin * (-op_plus * epp_re) + Ax * ph_im + Ay * ph_re;
                        double pim_re = rt_kin * (op_minus * epm_im) + Ax * ph_re + Ay * ph_im;
                        double pim_im = rt_kin * (-op_minus * epm_re) + Ax * ph_im - Ay * ph_re;

                        size_t j_up = pt * (size_t)ns + (size_t)(mi * n_sp + pq) * (size_t)spin_count;
                        size_t j_dn = j_up + 1u;

                        size_t j_sp = pt * (size_t)sc->nb_spatial + (size_t)(mi*n_sp+pq);
                        P_re[j_sp] = ph_re;
                        P_im[j_sp] = ph_im;

                        sp0_re[j_up] = piz_re; sp0_im[j_up] = piz_im;
                        sp1_re[j_up] = pip_re; sp1_im[j_up] = pip_im;

                        if (!scalar) {
                            sp0_re[j_dn] = pim_re; sp0_im[j_dn] = pim_im;
                            sp1_re[j_dn] = -piz_re; sp1_im[j_dn] = -piz_im;
                        }
                    }
                }
                ++pt;
            }
        }
    }
    free(g_buf);
    free(gu_buf);
    free(gth_buf);

    /* Assemble spatial overlap Bsp and potential Vsp via BLAS3 aim_dgemm */
    int32_t nsp = sc->nb_spatial;
    int32_t np_i = (int32_t)npts;
    double *Bsp_re = (double *)calloc((size_t)nsp * (size_t)nsp, sizeof(double));
    double *Bsp_im = (double *)calloc((size_t)nsp * (size_t)nsp, sizeof(double));
    double *ev_b = (double *)calloc((size_t)nsp, sizeof(double));
    double *U_re = (double *)calloc((size_t)nsp * (size_t)nsp, sizeof(double));
    double *U_im = (double *)calloc((size_t)nsp * (size_t)nsp, sizeof(double));
    if (!Bsp_re || !Bsp_im || !ev_b || !U_re || !U_im) {
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(P_re); free(P_im); free(WP_re); free(WP_im); free(Vsp_re); free(Vsp_im);
        free(W_re); free(W_im); free(S_re); free(S_im);
        free(Bsp_re); free(Bsp_im); free(ev_b); free(U_re); free(U_im);
        return AIM_ERR_NOMEM;
    }
    for (size_t p = 0; p < npts; ++p) {
        double w = w_pt[p];
        for (int32_t a = 0; a < nsp; ++a) {
            double pr = P_re[p * (size_t)nsp + (size_t)a];
            double pi = P_im[p * (size_t)nsp + (size_t)a];
            WP_re[p * (size_t)nsp + (size_t)a] = w * pr;
            WP_im[p * (size_t)nsp + (size_t)a] = w * pi;
        }
    }
    int32_t rc = aim_dgemm(1, 0, nsp, nsp, np_i, 1.0, P_re, WP_re, 0.0, Bsp_re);
    if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_i, 1.0, P_im, WP_im, 1.0, Bsp_re);
    if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_i, 1.0, P_re, WP_im, 0.0, Bsp_im);
    if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_i, -1.0, P_im, WP_re, 1.0, Bsp_im);

    for (size_t p = 0; p < npts; ++p) {
        double wv = w_pt[p] * V_pt[p];
        for (int32_t a = 0; a < nsp; ++a) {
            WP_re[p * (size_t)nsp + (size_t)a] = wv * P_re[p * (size_t)nsp + (size_t)a];
            WP_im[p * (size_t)nsp + (size_t)a] = wv * P_im[p * (size_t)nsp + (size_t)a];
        }
    }
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nsp, nsp, np_i, 1.0, P_re, WP_re, 0.0, Vsp_re);
    if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_i, 1.0, P_im, WP_im, 1.0, Vsp_re);
    if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_i, 1.0, P_re, WP_im, 0.0, Vsp_im);
    if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, nsp, nsp, np_i, -1.0, P_im, WP_re, 1.0, Vsp_im);
    if (rc != AIM_OK) {
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(P_re); free(P_im); free(WP_re); free(WP_im); free(Vsp_re); free(Vsp_im);
        free(W_re); free(W_im); free(S_re); free(S_im);
        free(Bsp_re); free(Bsp_im); free(ev_b); free(U_re); free(U_im);
        return rc;
    }

    /* Equilibrate basis norms before comparing canonical overlap
     * eigenvalues: radial powers and the physical volume carry different
     * scales across R and m. */
    double *inv_norm = (double *)calloc((size_t)nsp, sizeof(double));
    if (!inv_norm) {
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(P_re); free(P_im); free(WP_re); free(WP_im); free(Vsp_re); free(Vsp_im);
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
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(P_re); free(P_im); free(WP_re); free(WP_im); free(Vsp_re); free(Vsp_im);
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
        free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
        free(w_pt); free(V_pt);
        free(P_re); free(P_im); free(WP_re); free(WP_im); free(Vsp_re); free(Vsp_im);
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

        for (size_t p = 0; p < npts; ++p) {
            double w = w_pt[p];
            double V = V_pt[p];
            double gap = E_cur + 2.0 * sc->c_eff * sc->c_eff - V;
            if (!sc->is_nr && (!(gap > 0.0) || !isfinite(gap))) { rc = AIM_ERR_RANGE; break; }
            double w_kb = sc->is_nr ? 0.5*w : w*(sc->c_eff*sc->c_eff)/gap;
            for (int32_t i = 0; i < ns; ++i) {
                W_re[p * (size_t)ns + (size_t)i] = w_kb * sp0_re[p * (size_t)ns + (size_t)i];
                W_im[p * (size_t)ns + (size_t)i] = w_kb * sp0_im[p * (size_t)ns + (size_t)i];
            }
        }
        if (rc != AIM_OK) break;
        rc = aim_dgemm(1, 0, ns, ns, np_i, 1.0, sp0_im, W_im, 1.0, S_re);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_i, 1.0, sp0_re, W_re, 1.0, S_re);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_i, 1.0, sp0_re, W_im, 1.0, S_im);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_i, -1.0, sp0_im, W_re, 1.0, S_im);
        if (rc != AIM_OK) break;

        for (size_t p = 0; p < npts; ++p) {
            double w = w_pt[p];
            double V = V_pt[p];
            double w_kb = sc->is_nr ? (0.5 * w) : (w * (sc->c_eff * sc->c_eff) / (E_cur + 2.0 * sc->c_eff * sc->c_eff - V));
            for (int32_t i = 0; i < ns; ++i) {
                W_re[p * (size_t)ns + (size_t)i] = w_kb * sp1_re[p * (size_t)ns + (size_t)i];
                W_im[p * (size_t)ns + (size_t)i] = w_kb * sp1_im[p * (size_t)ns + (size_t)i];
            }
        }
        rc = aim_dgemm(1, 0, ns, ns, np_i, 1.0, sp1_im, W_im, 1.0, S_re);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_i, 1.0, sp1_re, W_re, 1.0, S_re);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_i, 1.0, sp1_re, W_im, 1.0, S_im);
        if (rc == AIM_OK && !scalar) rc = aim_dgemm(1, 0, ns, ns, np_i, -1.0, sp1_im, W_re, 1.0, S_im);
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
        if (!sc->is_nr) {
            /* The reduced pencil normalizes the large component. Restore the
             * eliminated small component before taking Dirac expectations. */
            double small_norm = 0.0;
            for (size_t p = 0; p < npts; ++p) {
                double a0 = 0.0, b0 = 0.0, a1 = 0.0, b1 = 0.0;
                for (int i = 0; i < ns; ++i) {
                    size_t j = p * (size_t)ns + (size_t)i;
                    int idx = scalar ? 2*i : i;
                    double ar = sc->c_re[idx], ai = sc->c_im[idx];
                    a0 += ar * sp0_re[j] - ai * sp0_im[j];
                    b0 += ar * sp0_im[j] + ai * sp0_re[j];
                    a1 += ar * sp1_re[j] - ai * sp1_im[j];
                    b1 += ar * sp1_im[j] + ai * sp1_re[j];
                }
                double factor = sc->c_eff / (E_cur + 2.0 * sc->c_eff * sc->c_eff - V_pt[p]);
                small_norm += w_pt[p] * factor * factor * (a0*a0 + b0*b0 + a1*a1 + b1*b1);
            }
            double scale = 1.0 / sqrt(1.0 + small_norm);
            for (int i = 0; i < sc->n_spinor; ++i) {
                sc->c_re[i] *= scale;
                sc->c_im[i] *= scale;
            }
        }
    }

    free(sp0_re); free(sp0_im); free(sp1_re); free(sp1_im);
    free(w_pt); free(V_pt);
    free(P_re); free(P_im); free(WP_re); free(WP_im); free(Vsp_re); free(Vsp_im);
    free(W_re); free(W_im); free(S_re); free(S_im);
    free(Bsp_re); free(Bsp_im); free(ev_b); free(U_re); free(U_im);
    free(X_re); free(X_im); free(H_re); free(H_im); free(T_re); free(T_im); free(C_re); free(C_im); free(ev_h);
    return rc;
}

void aim_eto_dm_config_default(aim_eto_dm_config *cfg)
{
    if (!cfg) return;
    memset(cfg, 0, sizeof(*cfg));
    cfg->R_bohr = 2.0;
    cfg->Z_A = 1.0;
    cfg->Z_B = 1.0;
    cfg->mass_A_me = AIM_ETO_M_PROTON;
    cfg->mass_B_me = AIM_ETO_M_PROTON;
    cfg->c_au = AIM_ETO_C_AU;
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
    double mass_number = round(mass / 1822.888486209);
    if (charge == 1.0 && mass_number == 1.0) return AIM_ETO_R_PROTON;
    if (charge == 1.0 && mass_number == 2.0) return AIM_ETO_R_DEUT;
    if (mass_number < charge || mass_number < 1.0) return NAN;
    /* Visscher & Dyall, At. Data Nucl. Data Tables 67 (1997) 207. */
    return (0.836 * cbrt(mass_number) + 0.570) * AIM_ETO_FM_TO_AU;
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
    sc->c_eff = sc->is_nr ? 1e9 : ((cfg->c_au > 0.0) ? cfg->c_au : AIM_ETO_C_AU);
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
    sc->mA = (cfg->mass_A_me > 0.0) ? cfg->mass_A_me : AIM_ETO_M_PROTON;
    sc->mB = cfg->Z_B == 0.0 ? 0.0 : (cfg->mass_B_me > 0.0 ? cfg->mass_B_me : AIM_ETO_M_PROTON);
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
    static const double t_edge[] = {0.0, 0.0001, 0.04, 0.5, 2.0, 6.0, 18.0, 40.0, 70.0};
    double u_splits[7];
    for (int s = 0; s < 7; ++s) {
        u_splits[s] = 2.0 * asinh(sqrt(0.5 * t_edge[s + 1] / sc->zeta));
    }
    const double u_max = 2.0 * asinh(sqrt(0.5 * t_edge[8] / sc->zeta));
    aim_eto_u_probe_ctx u_pc = {sc->zeta, sc->n_xi};
    const aim_quad_1d_opts u_opts = {1e-12, 1e-12, 128, 10, 1, 7, u_splits};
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
    int32_t th_deg = 2 * sc->n_eta + 6;
    const aim_quad_1d_opts th_opts = {1e-12, 1e-12, 64, 8, 0, 3, th_splits};
    qrc = aim_quad_build_rule_1d(
        ctx, 0.0, AIM_ETO_PI, 1, aim_eto_th_probe, &th_deg, &th_opts,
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

static void aim_eto_eval_axis_j0(const aim_eto_state_ctx *sc, const double *c_re,
    const double *c_im, double z, double *j0_out, double *dj0_dz_out)
{
    *j0_out = aim_eto_density_at(sc, c_re, c_im, 0.0, 0.0, z);
    if (dj0_dz_out) {
        double h = 1e-5 * fmin(sc->a, 1.0);
        double jp = aim_eto_density_at(sc, c_re, c_im, 0.0, 0.0, z+h);
        double jm = aim_eto_density_at(sc, c_re, c_im, 0.0, 0.0, z-h);
        *dj0_dz_out = (jp - jm) / (2.0*h);
    }
}

typedef struct aim_eto_j2 {
    double v[6]; /* f, f_u, f_th, f_uu, f_uth, f_thth */
} aim_eto_j2;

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
    if (!isfinite(u) || !isfinite(th) || !(u > 0.0) || !(th > 0.0 && th < AIM_ETO_PI)) {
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

static void aim_eto_add_spin_current(const aim_eto_state_ctx *sc, const double *ar,
    const double *ai, double x, double y, double z, double u, double th, double phi,
    double V, double j[3])
{
    double pr[2], pi[2], cr[2], ci[2];
    aim_eto_eval_spinor_pt(sc, x, y, z, u, th, phi, ar, ai, V, pr, pi, cr, ci);
    /* Half of the current of this spin branch: both branches enter with
     * equal weights, for the Pauli or the full Dirac velocity operator. */
    double fac = sqrt(sc->kin_scale) * (sc->is_nr ? 1.0 : sc->c_eff);
    j[0] += fac * (pr[0]*cr[1] + pi[0]*ci[1] + pr[1]*cr[0] + pi[1]*ci[0]);
    j[1] += fac * (pr[0]*ci[1] - pi[0]*cr[1] - pr[1]*ci[0] + pi[1]*cr[0]);
    j[2] += fac * (pr[0]*cr[0] + pi[0]*ci[0] - pr[1]*cr[1] - pi[1]*ci[1]);
}

static double aim_eto_biot_savart(int dir, double x, double y, double z, const double j[3])
{
    if (dir == 0) return y*j[2] - z*j[1];
    if (dir == 1) return z*j[0] - x*j[2];
    return x*j[1] - y*j[0];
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
            double h = 1e-4 * fmin(sc.a - fabs(zm), 1.0);
            rho = aim_eto_density_at(&sc, cp_re, cp_im, 0.0, 0.0, zm);
            double dh_r = (aim_eto_density_at(&sc, cp_re, cp_im, h, 0.0, zm) - rho) * 2.0/(h*h);
            double dh_z = (aim_eto_density_at(&sc, cp_re, cp_im, 0.0, 0.0, zm+h) - 2.0*rho +
                           aim_eto_density_at(&sc, cp_re, cp_im, 0.0, 0.0, zm-h))/(h*h);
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

    /* 4-Component Biot-Savart NMR Shielding sigma_iso for nuclei A and B via central B-difference */
    if (compute_nmr) {
        /* Compute the zero-field response at fixed electric field. Use a
         * common orbital space for the three directions and their reference. */
        const double b_step = 0.005;
        double E_ref = Ep;
        if (sc.m_max == 0 || Bnorm > 0.0) {
            aim_eto_dm_config c0 = cfg;
            memset(c0.b_field_au, 0, sizeof(c0.b_field_au));
            c0.m_max = (cfg.m_max > 1) ? cfg.m_max : 1;
            aim_eto_state_ctx s0;
            rc = aim_eto_setup_ctx(ctx, &c0, &s0);
            if (rc != AIM_OK) goto done;
            rc = aim_eto_solve_system(&s0, 0);
            E_ref = s0.E_elec;
            aim_eto_free_ctx(&s0);
            if (rc != AIM_OK) goto done;
        }
        /* Schrödinger shieldings retain the conventional physical alpha².
         * A finite-c Dirac current instead uses the model's magnetic coupling. */
        double magnetic_c = sc.is_nr ? AIM_ETO_C_AU : sc.c_eff;
        const double ppm_scale = 1e6 / (magnetic_c * magnetic_c);
        double sigA_inA = 0.0, sigA_inB = 0.0, sigB_inA = 0.0, sigB_inB = 0.0;
        double sigA = 0.0, sigB = 0.0, shiftA = 0.0, shiftB = 0.0;
        double chi_tot = 0.0;

        /* Loop over Cartesian B directions 0=x, 1=y, 2=z (cylindrical x=y symmetry halves 3D transverse solves) */
        int cyl_sym = (fabs(cfg.e_field_au[0]) < 1e-13 && fabs(cfg.e_field_au[1]) < 1e-13 &&
                       fabs(cfg.b_field_au[0]) < 1e-13 && fabs(cfg.b_field_au[1]) < 1e-13);
        for (int dir = 0; dir < 3; ++dir) {
            if (cyl_sym && dir == 1) continue;
            double dir_w = (cyl_sym && dir == 0) ? 2.0 : 1.0;
            aim_eto_dm_config c_b = cfg;
            c_b.m_max = (cfg.m_max > 1) ? cfg.m_max : 1;
            c_b.b_field_au[0] = (dir == 0) ? b_step : 0.0;
            c_b.b_field_au[1] = (dir == 1) ? b_step : 0.0;
            c_b.b_field_au[2] = (dir == 2) ? b_step : 0.0;

            aim_eto_state_ctx sb;
            rc = aim_eto_setup_ctx(ctx, &c_b, &sb);
            if (rc != AIM_OK) goto done;
            rc = aim_eto_solve_system(&sb, 0);
            if (rc != AIM_OK) { aim_eto_free_ctx(&sb); goto done; }
            double *bp_re = (double *)malloc((size_t)sb.n_spinor * sizeof(double));
            double *bp_im = (double *)malloc((size_t)sb.n_spinor * sizeof(double));
            double *bm_re = (double *)malloc((size_t)sb.n_spinor * sizeof(double));
            double *bm_im = (double *)malloc((size_t)sb.n_spinor * sizeof(double));
            if (!bp_re || !bp_im || !bm_re || !bm_im) {
                free(bp_re); free(bp_im); free(bm_re); free(bm_im);
                aim_eto_free_ctx(&sb);
                rc = AIM_ERR_NOMEM;
                goto done;
            }
            memcpy(bp_re, sb.c_re, (size_t)sb.n_spinor * sizeof(double));
            memcpy(bp_im, sb.c_im, (size_t)sb.n_spinor * sizeof(double));
            double E_bp = sb.E_elec;
            rc = aim_eto_solve_system(&sb, 1);
            if (rc != AIM_OK) {
                free(bp_re); free(bp_im); free(bm_re); free(bm_im);
                aim_eto_free_ctx(&sb);
                goto done;
            }
            memcpy(bm_re, sb.c_re, (size_t)sb.n_spinor * sizeof(double));
            memcpy(bm_im, sb.c_im, (size_t)sb.n_spinor * sizeof(double));
            double E_bm = sb.E_elec;
            /* Magnetic susceptibility from second-order spin-averaged energy shift */
            double d2E = 0.5 * (E_bp + E_bm) - E_ref;
            chi_tot += -dir_w * (2.0 * d2E) / (3.0 * b_step * b_step);

            for (int32_t iu = 0; iu < sb.nu_q; ++iu) {
                double u = sb.u_q[iu], cu = cosh(u), su = sinh(u);
                for (int32_t it = 0; it < sb.nt_q; ++it) {
                    double wth = sb.w_th[it], th = sb.th_q[it];
                    if (basins && iu < tail_start && !reflection) th = aim_eto_split_theta(th, boundary[iu], &wth);
                    double ct = cos(th), st = sin(th);
                    double dV_2d = (sb.a * sb.a * sb.a) * (cu * cu - ct * ct) * su * st * sb.w_u[iu] * wth;
                    double rA = sb.a * (cu + ct), rB = sb.a * (cu - ct);
                    double r_cyl = sb.a * su * st, z = sb.a * cu * ct;
                    for (int32_t ip = 0; ip < sb.nphi_q; ++ip) {
                        double phi = sb.phi_q[ip];
                        double x = r_cyl * cos(phi), y = r_cyl * sin(phi);
                        double w = dV_2d * sb.w_phi[ip];
                        double V = aim_eto_eval_nuc_pot(&sb, x, y, z, rA, rB);

                        double j[2][3] = {{0.0}};
                        const double shift[3] = {7.0, -5.0, 10.0};
                        for (int gauge = 0; gauge <= 1; ++gauge) {
                            for (int k = 0; k < 3; ++k)
                                sb.cfg.gauge_origin_bohr[k] = cfg.gauge_origin_bohr[k] + gauge*shift[k];
                            sb.E_elec = E_bp;
                            aim_eto_add_spin_current(&sb, bp_re, bp_im, x, y, z, u, th, phi, V, j[gauge]);
                            sb.E_elec = E_bm;
                            aim_eto_add_spin_current(&sb, bm_re, bm_im, x, y, z, u, th, phi, V, j[gauge]);
                        }
                        memcpy(sb.cfg.gauge_origin_bohr, cfg.gauge_origin_bohr, sizeof(cfg.gauge_origin_bohr));
                        double rA3 = rA * rA * rA;
                        if (rA3 > 1e-18) {
                            double weight = dir_w*w*ppm_scale/(3.0*b_step*rA3);
                            double termA = weight*aim_eto_biot_savart(dir, x, y, z+sb.a, j[0]);
                            shiftA += weight*aim_eto_biot_savart(dir, x, y, z+sb.a, j[1]);
                            sigA += termA;
                            if (iu < tail_start) {
                                if (cfg.Z_B <= 0.0 || th > boundary[iu]) sigA_inA += termA;
                                else sigA_inB += termA;
                            }
                        }
                        if (cfg.Z_B > 0.0) {
                            double rB3 = rB * rB * rB;
                            if (rB3 > 1e-18) {
                                double weight = dir_w*w*ppm_scale/(3.0*b_step*rB3);
                                double termB = weight*aim_eto_biot_savart(dir, x, y, z-sb.a, j[0]);
                                shiftB += weight*aim_eto_biot_savart(dir, x, y, z-sb.a, j[1]);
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

            free(bp_re); free(bp_im); free(bm_re); free(bm_im);
            aim_eto_free_ctx(&sb);
        }
        out->sigma_A_in_A_ppm = sigA_inA;
        out->sigma_A_in_B_ppm = sigA_inB;
        out->sigma_iso_A_ppm = sigA;
        out->sigma_B_in_A_ppm = sigB_inA;
        out->sigma_B_in_B_ppm = sigB_inB;
        out->sigma_iso_B_ppm = sigB;
        out->chi_iso_au = chi_tot;
        out->sigma_A_shift_err_ppm = fabs(sigA - shiftA);
        out->sigma_B_shift_err_ppm = cfg.Z_B > 0.0 ? fabs(sigB - shiftB) : NAN;
        if (cfg.Z_B > 0.0 && !basins) {
            out->sigma_A_in_A_ppm = out->sigma_A_in_B_ppm = NAN;
            out->sigma_B_in_A_ppm = out->sigma_B_in_B_ppm = NAN;
        }

    }

    /* Project onto the spherical average before differentiating. A single
     * outer ray contains a smooth bond-direction gradient as well as the cusp.
     * The point-charge NR cusp theorem does not apply to a smooth nucleus or
     * to the Dirac point-charge density. */
    out->cusp_slope_ratio_A = NAN;
    if (sc.is_nr && !cfg.finite_nucleus) {
        const double h = fmin(1e-3 / cfg.Z_A, 1e-3 * sc.a);
        double rho[3] = {0.0, 0.0, 0.0};
        for (int j = 0; j < 3; ++j) {
            double r = (j + 1) * h;
            for (int k = 0; k < 3; ++k) {
                for (int sign = -1; sign <= 1; sign += 2) {
                    double pos[3] = {0.0, 0.0, -sc.a};
                    pos[k] += sign * r;
                    rho[j] += aim_eto_density_at(&sc, cp_re, cp_im, pos[0], pos[1], pos[2]) / 6.0;
                }
            }
        }
        double rho0 = 3.0*rho[0] - 3.0*rho[1] + rho[2];
        double drho = (-5.0*rho[0] + 8.0*rho[1] - 3.0*rho[2]) / (2.0*h);
        if (rho0 > 0.0) out->cusp_slope_ratio_A = -drho / (2.0*rho0*cfg.Z_A);
    }

done:
    free(boundary);
    free(cp_re); free(cp_im);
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

/* Interpolate the observable to the fitted minimum. To leading order in the
 * nuclear vibrational amplitude, <R-Re> = -V'''(Re) Var(R)/(2 V''(Re)).
 * Terms quadratic in this shift would require fourth-order oscillator data. */
static void aim_eto_vib_average(const double values[3], double step, double eq_offset, double mean_shift,
                                double variance, double *clamped, double *averaged)
{
    double slope = (values[2] - values[0]) / (2.0 * step);
    double curve = (values[2] - 2.0 * values[1] + values[0]) / (step * step);
    *clamped = values[1] + eq_offset * (slope + 0.5 * eq_offset * curve);
    *averaged = *clamped + (slope + curve * eq_offset) * mean_shift + 0.5 * curve * variance;
}

int32_t aim_eval_eto_vibrational_isotope(aim_ctx *ctx, double mass_A_me, double mass_B_me, double c_au,
                                         int32_t finite_nucleus, aim_eto_vib_result *out)
{
    if (!out || !isfinite(mass_A_me) || !isfinite(mass_B_me) || isnan(c_au))
        return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    double mA = mass_A_me > 0.0 ? mass_A_me : AIM_ETO_M_PROTON;
    double mB = mass_B_me > 0.0 ? mass_B_me : AIM_ETO_M_PROTON;
    double mu = 1.0 / (1.0 / mA + 1.0 / mB);
    const double h = 0.05, field = 0.002, center = 2.0;
    double energy[5], axial[3], transverse[3], shield_A[3], shield_B[3];
    for (int k = 0; k < 5; ++k) {
        aim_eto_dm_config cfg;
        aim_eto_dm_config_default(&cfg);
        cfg.R_bohr = center + (k - 2) * h;
        cfg.mass_A_me = mA;
        cfg.mass_B_me = mB;
        cfg.c_au = c_au;
        cfg.finite_nucleus = finite_nucleus;
        cfg.clamped_bo = 1;
        cfg.m_max = 0;
        aim_eto_dm_result zero, plus, minus;
        int32_t rc = aim_eto_run_dm_internal(ctx, &cfg, 0, &zero);
        if (rc != AIM_OK)
            return rc;
        energy[k] = zero.E_total_ha;
        if (k == 0 || k == 4)
            continue;
        cfg.e_field_au[2] = field;
        rc = aim_eto_run_dm_internal(ctx, &cfg, 0, &plus);
        if (rc != AIM_OK)
            return rc;
        cfg.e_field_au[2] = -field;
        rc = aim_eto_run_dm_internal(ctx, &cfg, 0, &minus);
        if (rc != AIM_OK)
            return rc;
        axial[k - 1] =
            -((plus.E_total_ha - zero.E_total_ha) + (minus.E_total_ha - zero.E_total_ha)) / (field * field);

        /* The transverse field couples |m|=1. Use this same space at zero
         * and finite field so the basis shift cannot appear as curvature. */
        cfg.m_max = 1;
        cfg.e_field_au[2] = 0.0;
        rc = aim_eto_run_dm_internal(ctx, &cfg, 1, &zero);
        if (rc != AIM_OK)
            return rc;
        shield_A[k - 1] = zero.sigma_iso_A_ppm;
        shield_B[k - 1] = zero.sigma_iso_B_ppm;
        cfg.e_field_au[0] = field;
        rc = aim_eto_run_dm_internal(ctx, &cfg, 0, &plus);
        if (rc != AIM_OK)
            return rc;
        /* Rotation by pi around the bond maps +Fx to -Fx for both isotopes. */
        transverse[k - 1] = -2.0 * (plus.E_total_ha - zero.E_total_ha) / (field * field);
    }

    double d1 = (energy[0] - 8 * energy[1] + 8 * energy[3] - energy[4]) / (12 * h);
    double k2 = (-energy[0] + 16 * energy[1] - 30 * energy[2] + 16 * energy[3] - energy[4]) / (12 * h * h);
    double k3 = (energy[4] - 2 * energy[3] + 2 * energy[1] - energy[0]) / (2 * h * h * h);
    double disc = k2 * k2 - 2 * k3 * d1;
    if (!(k2 > 0.0 && disc > 0.0))
        return AIM_ERR_CONVERGE;
    double curvature = sqrt(disc);
    double dx = -2 * d1 / (k2 + curvature);
    if (!isfinite(dx) || fabs(dx) > h)
        return AIM_ERR_CONVERGE;
    double omega = sqrt(curvature / mu);
    double variance = 0.5 / (mu * omega);
    double shift = -0.5 * k3 * variance / curvature;
    if (!isfinite(omega) || !isfinite(shift))
        return AIM_ERR_RANGE;

    out->R_eq_bohr = center + dx;
    out->omega_vib_au = omega;
    out->zpe_ha = 0.5 * omega;
    out->E_v0_ha = energy[2] + dx * (d1 + dx * (0.5 * k2 + dx * k3 / 6)) + out->zpe_ha;
    aim_eto_vib_average(axial, h, dx, shift, variance, &out->alpha_par_bo, &out->alpha_par_v0);
    aim_eto_vib_average(transverse, h, dx, shift, variance, &out->alpha_perp_bo, &out->alpha_perp_v0);
    aim_eto_vib_average(shield_A, h, dx, shift, variance, &out->sigma_A_bo_ppm, &out->sigma_A_v0_ppm);
    aim_eto_vib_average(shield_B, h, dx, shift, variance, &out->sigma_B_bo_ppm, &out->sigma_B_v0_ppm);
    return AIM_OK;
}

/* Body-fixed J=0 projection on the two lowest axial electronic channels.
 * At zero field the real sigma orbital has a fixed spin-up upper component.
 * Its lower Pauli pair is -i sigma.grad times the balance factor. Real
 * scalar products of such spinors are ordinary scalar/vector dot products. */
enum { AIM_ETO_COEFS = AIM_ETO_MAX_XI * AIM_ETO_MAX_ETA };
typedef struct aim_eto_rknot {
    double R, Eg, Eu;
    double Te[2], Ve[2], z_diag[2], dboc[2], small_frac[2];
    double Te_gu, Ve_gu, small_gu;
    double z_gu, p_gu, w_gu_sym;
    double ap_rest, at_tot, sigA, sigB;
    double inv_radius[2][3]; /* nuclear center, gg/gu/uu channel product */
    double coeff[2][AIM_ETO_COEFS];
} aim_eto_rknot;

static double aim_joint_dot(const double a[4], const double b[4])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3];
}

/* Values at cylindrical coordinates (x,0,z); x may be signed. */
static void aim_joint_values(const aim_eto_state_ctx *sc, const aim_eto_rknot *k, double x, double z,
                             double v[2][4], double grad[2][2])
{
    double u, th, phi;
    aim_eto_xyz_to_uthphi(sc->a, x, 0.0, z, &u, &th, &phi);
    size_t n2d = (size_t)(sc->m_max + 1) * (size_t)sc->n_xi * (size_t)sc->n_eta;
    double local_buf[3 * AIM_ETO_LOCAL_BASIS_CAP];
    double *heap_buf = (n2d > AIM_ETO_LOCAL_BASIS_CAP)
        ? (double *)malloc(3u * n2d * sizeof(double))
        : NULL;
    double *g = heap_buf ? heap_buf : local_buf;
    double *gu = g + n2d;
    double *gt = gu + n2d;
    if (n2d > AIM_ETO_LOCAL_BASIS_CAP && !heap_buf) {
        memset(v, 0, sizeof(double) * 8u);
        if (grad) memset(grad, 0, sizeof(double) * 4u);
        return;
    }
    aim_eto_eval_basis_2d_pt(sc, u, th, g, gu, gt);
    double cu = cosh(u), su = sinh(u), ct = cos(th), st = sin(th);
    double dn = sc->a * (cu * cu - ct * ct);
    double V = aim_eto_eval_nuc_pot(sc, x, 0, z, sc->a * (cu + ct), sc->a * (cu - ct));
    for (int ch = 0; ch < 2; ++ch) {
        double val = 0.0, du = 0.0, dt = 0.0;
        for (int j = 0; j < sc->nb_spatial; ++j) {
            double a = k->coeff[ch][j];
            val += a * g[j];
            du += a * gu[j];
            dt += a * gt[j];
        }
        double norm = 1.0 / sqrt(2.0 * AIM_ETO_PI);
        double dx = 0.0, dz = 0.0;
        if (dn > 0.0) {
            dx = norm * (cu * st * du + su * ct * dt) / dn;
            if (x < 0)
                dx = -dx;
            dz = norm * (su * ct * du - cu * st * dt) / dn;
        }
        if (grad) {
            grad[ch][0] = dx;
            grad[ch][1] = dz;
        }
        double E = (ch == 0 ? k->Eg : k->Eu) - 1.0 / k->R;
        double b = sc->is_nr ? 0.0 : sc->c_eff / (E + 2.0 * sc->c_eff * sc->c_eff - V);
        v[ch][0] = norm * val;
        v[ch][1] = b * dx;
        v[ch][2] = 0;
        v[ch][3] = b * dz;
    }
    free(heap_buf);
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
    for (int ch = 0; ch < 2; ++ch) {
        int32_t rc = aim_eto_solve_system(s, 2 * ch);
        if (rc != AIM_OK)
            return rc;
        if (ch == 0)
            k->Eg = s->E_elec + 1.0 / s->R;
        else
            k->Eu = s->E_elec + 1.0 / s->R;
        /* The axial zero-field min-max solver selects the real spin-up
         * member of each doublet and normalizes the full spinor. */
        for (int j = 0; j < s->nb_spatial; ++j)
            k->coeff[ch][j] = s->c_re[2 * j];
    }
    if (!(k->Eu > k->Eg))
        return AIM_ERR_CONVERGE;
    /* Check the normalization and orthogonality in the integration metric
     * before fixing the relative phase used in nuclear derivatives. */
    double norm[2] = {0, 0}, mid[2][4], pos[2][4];
    double overlap = 0.0;
    for (int iu = 0; iu < s->nu_q; ++iu) {
        double cx = cosh(s->u_q[iu]), sx = sinh(s->u_q[iu]);
        for (int it = 0; it < s->nt_q; ++it) {
            double ct = cos(s->th_q[it]), st = sin(s->th_q[it]);
            double v[2][4];
            aim_joint_values(s, k, s->a * sx * st, s->a * cx * ct, v, NULL);
            double w =
                2.0 * AIM_ETO_PI * pow(s->a, 3) * (cx * cx - ct * ct) * sx * st * s->w_u[iu] * s->w_th[it];
            for (int ch = 0; ch < 2; ++ch)
                norm[ch] += w * aim_joint_dot(v[ch], v[ch]);
            overlap += w * aim_joint_dot(v[0], v[1]);
        }
    }
    aim_joint_values(s, k, 0, 0, mid, NULL);
    aim_joint_values(s, k, 0, 0.4 * k->R, pos, NULL);
    for (int ch = 0; ch < 2; ++ch) {
        if (!isfinite(norm[ch]) || fabs(norm[ch] - 1) > 1e-7 || fabs(overlap) > 1e-7)
            return AIM_ERR_CONVERGE;
        double sign_probe = ch == 0 ? mid[0][0] : pos[1][0];
        if (fabs(sign_probe) < 1e-12)
            return AIM_ERR_CONVERGE;
        if (sign_probe < 0)
            for (int j = 0; j < s->nb_spatial; ++j)
                k->coeff[ch][j] = -k->coeff[ch][j];
    }
    return AIM_OK;
}

static int32_t aim_joint_probe_response(aim_ctx *ctx, aim_eto_dm_config cfg, double F, double qe,
                                        aim_eto_rknot *k)
{
    aim_eto_dm_result r0, rp, rm;
    cfg.m_max = 1;
    cfg.n_xi = 8;
    cfg.n_eta = 5;
    int32_t rc = aim_eto_run_dm_internal(ctx, &cfg, 1, &r0);
    if (rc != AIM_OK)
        return rc;
    k->sigA = r0.sigma_iso_A_ppm;
    k->sigB = r0.sigma_iso_B_ppm;
    for (int ax = 0; ax <= 2; ax += 2) {
        if (ax == 2) {
            cfg.m_max = 0;
            cfg.n_xi = 9;
            cfg.n_eta = 6;
        }
        double E0 = ax == 2 ? k->Eg : r0.E_total_ha;
        cfg.e_field_au[ax] = F * qe;
        rc = aim_eto_run_dm_internal(ctx, &cfg, 0, &rp);
        if (rc != AIM_OK)
            return rc;
        if (ax == 0) {
            /* A pi rotation around z reverses a transverse electric field. */
            rm = rp;
        } else {
            cfg.e_field_au[ax] = -F * qe;
            rc = aim_eto_run_dm_internal(ctx, &cfg, 0, &rm);
            if (rc != AIM_OK)
                return rc;
        }
        cfg.e_field_au[ax] = 0;
        double alpha = -(rp.E_total_ha + rm.E_total_ha - 2 * E0) / (F * F);
        if (ax == 0)
            k->at_tot = alpha;
        else
            k->ap_rest = alpha - 2 * qe * qe * k->z_gu * k->z_gu / (k->Eu - k->Eg);
    }
    return AIM_OK;
}

typedef struct {
    double v[2][4], dx[2][4], dy[2][4], dz[2][4];
    double dr[2][4], tx[2][4], ty[2][4];
} aim_joint_derivatives;

static void aim_joint_derivs(const aim_eto_state_ctx *s, const aim_eto_rknot *kn, const aim_eto_state_ctx *sp,
                             const aim_eto_rknot *kp, const aim_eto_state_ctx *sm, const aim_eto_rknot *km,
                             double x, double z, aim_joint_derivatives *d)
{
    memset(d, 0, sizeof(*d));
    double vp[2][4], vm[2][4], df[2][2];
    aim_joint_values(s, kn, x, z, d->v, df);
    aim_joint_values(sp, kp, x, z, vp, NULL);
    aim_joint_values(sm, km, x, z, vm, NULL);
    for (int ch = 0; ch < 2; ++ch) {
        d->dx[ch][0] = df[ch][0];
        d->dz[ch][0] = df[ch][1];
        for (int j = 0; j < 4; ++j)
            d->dr[ch][j] = (vp[ch][j] - vm[ch][j]) / (sp->R - sm->R);
    }
    if (!s->is_nr) {
        const double h = 1e-4;
        for (int ax = 0; ax < 2; ++ax) {
            aim_joint_values(s, kn, x + (ax == 0 ? h : 0), z + (ax == 1 ? h : 0), vp, NULL);
            aim_joint_values(s, kn, x - (ax == 0 ? h : 0), z - (ax == 1 ? h : 0), vm, NULL);
            for (int ch = 0; ch < 2; ++ch)
                for (int j = 1; j < 4; ++j) {
                    (ax == 0 ? d->dx : d->dz)[ch][j] = (vp[ch][j] - vm[ch][j]) / (2 * h);
                }
        }
        for (int ch = 0; ch < 2; ++ch)
            d->dy[ch][2] = d->v[ch][1] / x;
    }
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
                                     int32_t finite_nucleus, double field_step, aim_eto_rknot *kn,
                                     aim_eto_rknot *kp, aim_eto_rknot *km, aim_eto_state_ctx *state,
                                     aim_eto_state_ctx *state_plus, aim_eto_state_ctx *state_minus)
{
    memset(kn, 0, sizeof(*kn));
    aim_eto_dm_config cfg;
    aim_eto_dm_config_default(&cfg);
    cfg.mass_A_me = mA;
    cfg.mass_B_me = mB;
    cfg.c_au = c_au;
    cfg.finite_nucleus = finite_nucleus;
    cfg.m_max = 0;
    cfg.n_xi = 9;
    cfg.n_eta = 6;
    double mu = mA * mB / (mA + mB);
    const double dR = 0.001;
    aim_eto_rknot *ks[3] = {kn, kp, km};
    aim_eto_state_ctx *states[3] = {state, state_plus, state_minus};
    memset(kp, 0, sizeof(*kp));
    memset(km, 0, sizeof(*km));
    for (int i = 0; i < 3; ++i)
        memset(states[i], 0, sizeof(*states[i]));
    int32_t rc = AIM_OK;
    for (int i = 0; i < 3; ++i) {
        cfg.R_bohr = R + (i == 1 ? dR : i == 2 ? -dR : 0);
        rc = aim_eto_setup_ctx(ctx, &cfg, states[i]);
        if (rc != AIM_OK)
            break;
        rc = aim_joint_states(states[i], ks[i]);
        if (rc != AIM_OK)
            break;
    }
    const aim_eto_state_ctx *s = states[0];
    for (int iu = 0; rc == AIM_OK && iu < s->nu_q; ++iu) {
        double cx = cosh(s->u_q[iu]), sx = sinh(s->u_q[iu]);
        for (int it = 0; it < s->nt_q; ++it) {
            double ct = cos(s->th_q[it]), st = sin(s->th_q[it]);
            double x = s->a * sx * st, z = s->a * cx * ct;
            double w =
                2 * AIM_ETO_PI * pow(s->a, 3) * (cx * cx - ct * ct) * sx * st * s->w_u[iu] * s->w_th[it];
            aim_joint_derivatives d;
            aim_joint_derivs(s, kn, states[1], kp, states[2], km, x, z, &d);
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
            double lower_gu=d.v[0][1]*d.v[1][1]+d.v[0][3]*d.v[1][3];
            double kinetic_gu=s->is_nr ? 0.5*(d.dx[0][0]*d.dx[1][0]+d.dz[0][0]*d.dz[1][0]) :
                s->c_eff*(d.v[0][1]*d.dx[1][0]+d.v[1][1]*d.dx[0][0]+
                    d.v[0][3]*d.dz[1][0]+d.v[1][3]*d.dz[0][0]-2*s->c_eff*lower_gu);
            kn->Te_gu+=w*kinetic_gu;
            kn->Ve_gu+=w*V*overlap_gu;
            kn->small_gu+=w*lower_gu;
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
    if (rc != AIM_OK) {
        for (int i = 0; i < 3; ++i)
            aim_eto_free_ctx(states[i]);
        return rc;
    }
    if (field_step <= 0.0) return AIM_OK;
    cfg.R_bohr = R;
    rc = aim_joint_probe_response(ctx, cfg, field_step, 1.0 + 1.0 / (mA + mB + 1.0), kn);
    if (rc != AIM_OK)
        for (int i = 0; i < 3; ++i)
            aim_eto_free_ctx(states[i]);
    return rc;
}

/* Interpolate the wavepacket at fixed physical electron coordinates. The
 * radial sine basis uses the measure dR so the Cartesian amplitude is u/R. */
static double aim_joint_log_density(int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
                                    const double *cg, const double *cu, double R, double x, double z)
{
    double h = k[1].R - k[0].R;
    int first = (int)floor((R - k[0].R) / h) - 1;
    if (first < 0)
        first = 0;
    if (first > n - 4)
        first = n - 4;
    double v[4] = {0};
    for (int j = first; j < first + 4; ++j) {
        double c = 1.0 / k[j].R;
        for (int i = first; i < first + 4; ++i)
            if (i != j)
                c *= (R - k[i].R) / (k[j].R - k[i].R);
        double val[2][4];
        aim_joint_values(&s[j], &k[j], x, z, val, NULL);
        for (int i = 0; i < 4; ++i)
            v[i] += c * (cg[j] * val[0][i] + cu[j] * val[1][i]);
    }
    return log(fmax(aim_joint_dot(v, v), 1e-300));
}

/* The surface z=b(R,x) is invariant under ascent of the joint Cartesian
 * density in the inverse mass metric. x is the cylindrical radius around
 * the instantaneous internuclear axis. For a clamped slice n=1, only the
 * electron coordinates contribute. */
enum { AIM_SURF_X = 193, AIM_SURF_Z = 65 };
typedef struct {
    int n;
    double x[AIM_SURF_X];
    double *z;
} aim_joint_surface;

/* The radial electronic channels depend on R but are independent of the
 * applied field. Cache their three real spinor density products so each
 * field-specific nuclear amplitude can form rho without reevaluating the
 * ETO basis on the separatrix grid. */
typedef struct {
    int n;
    double *terms; /* [n, AIM_SURF_X, AIM_SURF_Z, {gg, gu, uu}] */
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
    size_t nx = (size_t)AIM_SURF_X, nz = (size_t)AIM_SURF_Z;
    if ((size_t)n > SIZE_MAX / nx || (size_t)n * nx > SIZE_MAX / nz) return AIM_ERR_RANGE;
    size_t n_grid = (size_t)n * nx * nz;
    if (n_grid > SIZE_MAX / (3 * sizeof(double))) return AIM_ERR_RANGE;
    double *terms = (double *)malloc(n_grid * 3 * sizeof(double));
    if (!terms) return AIM_ERR_NOMEM;

    double umax = asinh(18.0);
    const double z_step = 0.8 / (AIM_SURF_Z - 1);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < AIM_SURF_X; ++j) {
            double x = sinh(umax * j / (AIM_SURF_X - 1));
            for (int p = 0; p < AIM_SURF_Z; ++p) {
                double z = z_step * (p - (AIM_SURF_Z - 1) / 2);
                double v[2][4];
                aim_joint_values(s + i, k + i, x, z, v, NULL);
                size_t cell = ((size_t)i * nx + (size_t)j) * nz + (size_t)p;
                terms[3 * cell + 0] = aim_joint_dot(v[0], v[0]);
                terms[3 * cell + 1] = aim_joint_dot(v[0], v[1]);
                terms[3 * cell + 2] = aim_joint_dot(v[1], v[1]);
                if (!isfinite(terms[3 * cell + 0]) || !isfinite(terms[3 * cell + 1]) ||
                    !isfinite(terms[3 * cell + 2])) {
                    free(terms);
                    return AIM_ERR_RANGE;
                }
            }
        }
    }
    cache->n = n;
    cache->terms = terms;
    return AIM_OK;
}

static void aim_joint_z_interp(const double *f, double z, double *val, double *der)
{
    const double step = 0.8 / (AIM_SURF_Z - 1);
    double q = z / step + 0.5 * (AIM_SURF_Z - 1);
    int i = (int)floor(q) - 1;
    if (i < 0)
        i = 0;
    if (i > AIM_SURF_Z - 4)
        i = AIM_SURF_Z - 4;
    q -= i;
    double a = f[i + 1] - f[i], b = 0.5 * (f[i + 2] - 2 * f[i + 1] + f[i]);
    double c = (f[i + 3] - 3 * f[i + 2] + 3 * f[i + 1] - f[i]) / 6;
    *val = f[i] + q * (a + (q - 1) * (b + (q - 2) * c));
    *der = (a + (2 * q - 1) * b + (3 * q * q - 6 * q + 2) * c) / step;
}

static int32_t aim_joint_surface_solve(int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
                                       const double *cg, const double *cu, int hd, int marginal,
                                       const aim_joint_density_cache *cache, aim_joint_surface *surf)
{
    if (cache && (!cache->terms || cache->n != n)) return AIM_ERR_ARG;
    surf->n = marginal ? 1 : n;
    size_t count = (size_t)surf->n * AIM_SURF_X;
    surf->z = (double *)calloc(count, sizeof(double));
    if (!surf->z)
        return AIM_ERR_NOMEM;
    double umax = asinh(18.0);
    for (int j = 0; j < AIM_SURF_X; ++j)
        surf->x[j] = sinh(umax * j / (AIM_SURF_X - 1));
    if (!hd)
        return AIM_OK;

    double *f = malloc(count * AIM_SURF_Z * sizeof(double));
    if (!f)
        return AIM_ERR_NOMEM;
    double mA = s[0].mA, mB = s[0].mB;
    double d = surf->n > 1 ? 1 / mA + 1 / mB : 0, b = surf->n > 1 ? 0.5 * (1 / mA - 1 / mB) : 0;
    double a = 1 + 0.25 * d;
    int lo = 0, hi = surf->n - 1;
    /* Tails below this DVR weight cannot move a population by more than
     * the omitted total tail weight. Continue the nearest solved surface
     * through those tails when integrating the full normalized density. */
    const double tail_budget = 1e-8 / n;
    while (lo < hi && cg[lo] * cg[lo] + cu[lo] * cu[lo] < tail_budget)
        ++lo;
    while (hi > lo && cg[hi] * cg[hi] + cu[hi] * cu[hi] < tail_budget)
        --hi;
    int *jmax = calloc((size_t)surf->n, sizeof(*jmax));
    double *shell = calloc(count, sizeof(*shell));
    if (!jmax || !shell) {
        free(jmax);
        free(shell);
        free(f);
        return AIM_ERR_NOMEM;
    }
    /* Bound the mass whose separatrix is continued through the electron
     * tail. Each cell receives its actual spinor probability with the
     * cylindrical volume element and both nuclear channel amplitudes. */
    for (int i = 0; i < n; ++i)
        for (int u = 0; u < s[i].nu_q; ++u) {
            double sx = sinh(s[i].u_q[u]), cx = cosh(s[i].u_q[u]);
            for (int it = 0; it < s[i].nt_q; ++it) {
                double ct = cos(s[i].th_q[it]), st = sin(s[i].th_q[it]);
                double x = s[i].a * sx * st, z = s[i].a * cx * ct;
                int j = (int)(asinh(x) * (AIM_SURF_X - 1) / umax);
                if (j >= AIM_SURF_X)
                    j = AIM_SURF_X - 1;
                double w = 2 * AIM_ETO_PI * pow(s[i].a, 3) * (cx * cx - ct * ct) * sx * st * s[i].w_u[u] *
                           s[i].w_th[it];
                shell[(size_t)(marginal ? 0 : i) * AIM_SURF_X + j] +=
                    w * aim_joint_density(s + i, k + i, cg[i], cu[i], x, z);
            }
        }
    for (int i = lo; i <= hi; ++i) {
        double tail = 0.0;
        int j = AIM_SURF_X - 1;
        if (shell[(size_t)i * AIM_SURF_X + j] > tail_budget) {
            free(jmax);
            free(shell);
            free(f);
            return AIM_ERR_CONVERGE;
        }
        while (j > 0 && tail + shell[(size_t)i * AIM_SURF_X + j] <= tail_budget) {
            tail += shell[(size_t)i * AIM_SURF_X + j--];
        }
        jmax[i] = j + 2 < AIM_SURF_X ? j + 2 : AIM_SURF_X - 1;
    }
    free(shell);
    for (int i = lo; i <= hi; ++i)
        for (int j = 0; j < AIM_SURF_X; ++j) {
            double *fj = f + ((size_t)i * AIM_SURF_X + j) * AIM_SURF_Z;
            for (int p = 0; p < AIM_SURF_Z; ++p) {
                double z = (0.8 / (AIM_SURF_Z - 1)) * (p - (AIM_SURF_Z - 1) / 2);
                double rho = 0.0;
                int first = marginal ? 0 : i, last = marginal ? n - 1 : i;
                for (int a0 = first; a0 <= last; ++a0) {
                    if (cache) {
                        size_t cell = (((size_t)a0 * AIM_SURF_X + (size_t)j) * AIM_SURF_Z + (size_t)p) * 3;
                        double g = cg[a0], u = cu[a0];
                        rho += g * g * cache->terms[cell] + 2.0 * g * u * cache->terms[cell + 1] +
                               u * u * cache->terms[cell + 2];
                    } else {
                        rho += aim_joint_density(s + a0, k + a0, cg[a0], cu[a0], surf->x[j], z);
                    }
                }
                fj[p] = log(fmax(rho, 1e-300)) - (surf->n > 1 ? 2 * log(k[i].R) : 0);
            }
        }
    /* Relax the normal velocity to zero. Upwind differences carry the
     * dividing surface away from the saddle along its stable directions. */
    double last = 0.0;
    for (int sweep = 0; sweep < 1500; ++sweep) {
        last = 0.0;
        for (int j = 0; j < AIM_SURF_X; ++j)
            for (int i0 = lo; i0 <= hi; ++i0) {
                int i = sweep % 2 ? hi + lo - i0 : i0;
                size_t idx = (size_t)i * AIM_SURF_X + j;
                if (j > jmax[i]) {
                    surf->z[idx] = surf->z[(size_t)i * AIM_SURF_X + jmax[i]];
                    continue;
                }
                int jm = j > 0 ? j - 1 : j, jp = j + 1 < AIM_SURF_X ? j + 1 : j;
                int im = i > lo ? i - 1 : i, ip = i < hi ? i + 1 : i;
                double z = surf->z[idx], x = surf->x[j], R = k[i].R;
                const double *fj = f + idx * AIM_SURF_Z;
                double f0, fz, fl, fr, unused;
                aim_joint_z_interp(fj, z, &f0, &fz);
                aim_joint_z_interp(f + ((size_t)i * AIM_SURF_X + jm) * AIM_SURF_Z, z, &fl, &unused);
                aim_joint_z_interp(f + ((size_t)i * AIM_SURF_X + jp) * AIM_SURF_Z, z, &fr, &unused);
                double fx = j > 0 ? (fr - fl) / (surf->x[jp] - surf->x[jm]) : 0;
                double fR = 0;
                if (im != ip) {
                    aim_joint_z_interp(f + ((size_t)im * AIM_SURF_X + j) * AIM_SURF_Z, z, &fl, &unused);
                    aim_joint_z_interp(f + ((size_t)ip * AIM_SURF_X + j) * AIM_SURF_Z, z, &fr, &unused);
                    fR = (fr - fl) / (k[ip].R - k[im].R);
                }
                double zx = z / R, xx = x / R, mxz = xx * (b - d * zx);
                double vx = (a + d * zx * zx - 2 * b * zx) * fx + mxz * fz;
                double vz = mxz * fx + (a + d * xx * xx) * fz + b * fR;
                double vR = b * fz + d * fR;
                int jup = vx > 0 ? jp : jm, iup = vR > 0 ? ip : im;
                double wx = jup != j ? vx / (surf->x[jup] - x) : 0;
                double wr = iup != i ? vR / (k[iup].R - R) : 0;
                double res = -vz + wx * (surf->z[(size_t)i * AIM_SURF_X + jup] - z) +
                             wr * (surf->z[(size_t)iup * AIM_SURF_X + j] - z);
                double d1, d2;
                aim_joint_z_interp(fj, z + 1e-4, &unused, &d1);
                aim_joint_z_interp(fj, z - 1e-4, &unused, &d2);
                double shift = res / (wx + wr + fabs((a + d * xx * xx) * (d1 - d2) / 2e-4) + 0.1);
                if (!isfinite(shift)) {
                    free(jmax);
                    free(f);
                    return AIM_ERR_CONVERGE;
                }
                shift = fmax(-0.02, fmin(0.02, shift)) * 0.8;
                surf->z[idx] += shift;
                if (fabs(surf->z[idx]) > 0.38) {
                    free(jmax);
                    free(f);
                    return AIM_ERR_CONVERGE;
                }
                last = fmax(last, fabs(shift));
            }
        if (last < 1e-8)
            break;
    }
    free(jmax);
    free(f);
    if (last >= 1e-8)
        return AIM_ERR_CONVERGE;
    for (int i = 0; i < lo; ++i)
        memcpy(surf->z + (size_t)i * AIM_SURF_X, surf->z + (size_t)lo * AIM_SURF_X,
               AIM_SURF_X * sizeof(double));
    for (int i = hi + 1; i < surf->n; ++i)
        memcpy(surf->z + (size_t)i * AIM_SURF_X, surf->z + (size_t)hi * AIM_SURF_X,
               AIM_SURF_X * sizeof(double));
    return AIM_OK;
}

static double aim_joint_surface_z(const aim_joint_surface *s, int i, double x)
{
    int j = (int)(asinh(x) * (AIM_SURF_X - 1) / asinh(18.0));
    const double *z = s->z + (size_t)i * AIM_SURF_X;
    if (j >= AIM_SURF_X - 1)
        return z[AIM_SURF_X - 1];
    double t = (x - s->x[j]) / (s->x[j + 1] - s->x[j]);
    return (1 - t) * z[j] + t * z[j + 1];
}

typedef struct {
    const double *dg, *du;
    const aim_eto_state_ctx *sp, *sm;
    const aim_eto_rknot *kp, *km;
    double field, energy[2];
} aim_joint_energy_measure;

/* Weak kinetic energy of the projected body-fixed wavepacket in dR d^3r.
 * The physical radial amplitude is u/R, hence the -u/R term in grad_R.
 * In midpoint coordinates the two nuclear gradients are -grad_R-grad_r/2
 * and +grad_R-grad_r/2. This local density permits a regional integration
 * without assigning a global matrix residual to either basin. */
static double aim_joint_energy_density(const aim_eto_state_ctx *s, const aim_eto_rknot *k, int i, double g,
                                       double u, double x, double z, const aim_joint_energy_measure *m)
{
    aim_joint_derivatives d;
    aim_joint_derivs(s + i, k + i, m->sp + i, m->kp + i, m->sm + i, m->km + i, x, z, &d);
    double R = k[i].R, mA = s[i].mA, mB = s[i].mB;
    double W[4], nuc = 0;
    for (int j = 0; j < 4; ++j) {
        W[j] = g * d.v[0][j] + u * d.v[1][j];
        const double grad_e[3] = {g * d.dx[0][j] + u * d.dx[1][j], g * d.dy[0][j] + u * d.dy[1][j],
                                  g * d.dz[0][j] + u * d.dz[1][j]};
        const double grad_R[3] = {
            (g * d.tx[0][j] + u * d.tx[1][j]) / R, (g * d.ty[0][j] + u * d.ty[1][j]) / R,
            g * d.dr[0][j] + u * d.dr[1][j] + m->dg[i] * d.v[0][j] + m->du[i] * d.v[1][j] - W[j] / R};
        for (int a = 0; a < 3; ++a) {
            double pA = grad_R[a] + 0.5 * grad_e[a], pB = grad_R[a] - 0.5 * grad_e[a];
            nuc += 0.5 * (pA * pA / mA + pB * pB / mB);
        }
    }
    double dx = g * d.dx[0][0] + u * d.dx[1][0], dz = g * d.dz[0][0] + u * d.dz[1][0];
    double c = s[i].c_eff;
    double Te = s[i].is_nr ? 0.5 * (dx * dx + dz * dz)
                           : 2 * c * (W[1] * dx + W[3] * dz - c * (W[1] * W[1] + W[3] * W[3]));
    double V = aim_eto_eval_nuc_pot(s + i, x, 0, z, hypot(x, z + 0.5 * R), hypot(x, z - 0.5 * R));
    double cm = (0.5 * (mB - mA) * R + z) / (mA + mB + 1);
    double U = V + 1 / R + m->field * (z + cm) - 0.5 * m->field * m->field * k[i].ap_rest;
    return nuc + Te + U * aim_joint_dot(W, W);
}

static int32_t aim_joint_populations(int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
                                     const double *cg, const double *cu, int hd, int marginal, double *left,
                                     double *right, aim_joint_energy_measure *measure,
                                     const aim_joint_density_cache *cache)
{
    aim_joint_surface surf = {0};
    int32_t rc = aim_joint_surface_solve(n, s, k, cg, cu, hd, marginal, cache, &surf);
    if (rc != AIM_OK) {
        free(surf.z);
        return rc;
    }
    *left = 0;
    *right = 0;
    /* Split the angular quadrature exactly at the separatrix. */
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
        free(eta_q); free(w_q); free(surf.z);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    for (int i = 0; i < n; ++i)
        for (int iu = 0; iu < s[i].nu_q; ++iu) {
            double cx = cosh(s[i].u_q[iu]), sx = sinh(s[i].u_q[iu]);
            double lo = -1, hi = 1;
            if (hd)
                for (int it = 0; it < 35; ++it) {
                    double m = (lo + hi) / 2, x = s[i].a * sx * sqrt(1 - m * m);
                    if (s[i].a * cx * m < aim_joint_surface_z(&surf, marginal ? 0 : i, x))
                        lo = m;
                    else
                        hi = m;
                }
            double edge[3] = {-1, (lo + hi) / 2, 1};
            for (int side = 0; side < 2; ++side)
                for (int32_t j = 0; j < n_eta_q; ++j) {
                    double width = edge[side + 1] - edge[side], eta = edge[side] + width * eta_q[j];
                    double x = s[i].a * sx * sqrt(1 - eta * eta), z = s[i].a * cx * eta;
                    double w = 2 * AIM_ETO_PI * pow(s[i].a, 3) * (cx * cx - eta * eta) * sx * s[i].w_u[iu] *
                               width * w_q[j];
                    if (measure)
                        measure->energy[side] +=
                            w * aim_joint_energy_density(s, k, i, cg[i], cu[i], x, z, measure);
                    double dn = w * aim_joint_density(s + i, k + i, cg[i], cu[i], x, z);
                    if (side == 0)
                        *left += dn;
                    else
                        *right += dn;
                }
        }
    free(eta_q);
    free(w_q);
    free(surf.z);
    return fabs(*left + *right - 1) < 1e-6 ? AIM_OK : AIM_ERR_CONVERGE;
}

static int32_t aim_joint_marginal_events(int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
                                         const double *U, double gap, aim_eto_joint3_summary *out);

static int32_t aim_joint_topology(int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k, const double *cg,
                                  const double *cu, double Rcl, int hd,
                                  const aim_joint_density_cache *cache, aim_eto_joint3_summary *out)
{
    /* Locate the stationary point in (R,z) and diagonalize its full normal
     * Hessian. Axial cylindrical symmetry gives a repeated transverse root. */
    double R = out->exp_R_bohr, z = 0.0;
    const double h = 0.001;
    double fRR = 0.0, fzz = 0.0, fRz = 0.0, fxx = 0.0;
    int converged = 0;
    for (int it = 0; it < 20; ++it) {
        double center = aim_joint_log_density(n, s, k, cg, cu, R, 0, z);
        double rp = aim_joint_log_density(n, s, k, cg, cu, R + h, 0, z),
               rm = aim_joint_log_density(n, s, k, cg, cu, R - h, 0, z);
        double zp = aim_joint_log_density(n, s, k, cg, cu, R, 0, z + h),
               zm = aim_joint_log_density(n, s, k, cg, cu, R, 0, z - h);
        fRR = (rp + rm - 2 * center) / (h * h);
        fzz = (zp + zm - 2 * center) / (h * h);
        fRz = (aim_joint_log_density(n, s, k, cg, cu, R + h, 0, z + h) -
               aim_joint_log_density(n, s, k, cg, cu, R + h, 0, z - h) -
               aim_joint_log_density(n, s, k, cg, cu, R - h, 0, z + h) +
               aim_joint_log_density(n, s, k, cg, cu, R - h, 0, z - h)) /
              (4 * h * h);
        fxx = 2 * (aim_joint_log_density(n, s, k, cg, cu, R, h, z) - center) / (h * h);
        double det = fRR * fzz - fRz * fRz;
        if (fabs(det) < 1e-12)
            break;
        double grad_R = (rp - rm) / (2 * h), grad_z = (zp - zm) / (2 * h);
        if (fabs(grad_R) + fabs(grad_z) < 1e-7) {
            converged = 1;
            break;
        }
        R -= (fzz * grad_R - fRz * grad_z) / det;
        z -= (fRR * grad_z - fRz * grad_R) / det;
        if (!(R > k[0].R && R < k[n - 1].R && fabs(z) < 0.4 * R))
            break;
    }
    if (!converged)
        return AIM_ERR_CONVERGE;
    out->joint_R_star_bohr = R;
    out->joint_ze_rel_star_bohr = z;
    double halfdiff = hypot(fRR - fzz, 2 * fRz) / 2;
    double e[4] = {fxx, fxx, (fRR + fzz) / 2 + halfdiff, (fRR + fzz) / 2 - halfdiff};
    for (int j = 0; j < 4; ++j) {
        if (fabs(e[j]) <= 1e-8)
            continue;
        ++out->joint_hess_rank;
        out->joint_hess_sig += e[j] > 0 ? 1 : -1;
    }

    if (hd) {
        int32_t basin_rc = aim_joint_populations(n, s, k, cg, cu, hd, 1, &out->N_A, &out->N_B, NULL, cache);
        if (basin_rc != AIM_OK)
            return basin_rc;
    } else {
        out->N_A = out->joint_N_A;
        out->N_B = out->joint_N_B;
    }

    if (!(Rcl >= k[0].R && Rcl <= k[n - 1].R))
        return AIM_ERR_RANGE;
    int i = 0;
    while (i + 2 < n && Rcl > k[i + 1].R)
        ++i;
    /* Evaluate the very same sine-DVR cardinal basis used in the
     * Hamiltonian, including the relative phase of the two channels. */
    double hR = k[1].R - k[0].R, length = (n + 1) * hR, lower = k[0].R - hR;
    double wg = 0, wu = 0;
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
    if (!(norm > 0))
        return AIM_ERR_CONVERGE;
    wg /= norm;
    wu /= norm;
    aim_eto_state_ctx s0;
    aim_eto_dm_config cfg = s[i].cfg;
    cfg.R_bohr = Rcl;
    int32_t rc = aim_eto_setup_ctx(NULL, &cfg, &s0);
    if (rc != AIM_OK)
        return rc;
    aim_eto_rknot *k0 = (aim_eto_rknot *)calloc(1, sizeof(*k0));
    if (!k0) {
        aim_eto_free_ctx(&s0);
        return AIM_ERR_NOMEM;
    }
    rc = aim_joint_states(&s0, k0);
    if (rc == AIM_OK) {
        double za = -0.3 * Rcl, zb = 0.3 * Rcl;
        if (aim_joint_density(&s0, k0, wg, wu, 0, za + h) >=
                aim_joint_density(&s0, k0, wg, wu, 0, za - h) ||
            aim_joint_density(&s0, k0, wg, wu, 0, zb + h) <=
                aim_joint_density(&s0, k0, wg, wu, 0, zb - h)) {
            free(k0);
            aim_eto_free_ctx(&s0);
            return AIM_ERR_CONVERGE;
        }
        for (int it = 0; it < 32; ++it) {
            double zz = (za + zb) / 2;
            if (aim_joint_density(&s0, k0, wg, wu, 0, zz + h) >
                aim_joint_density(&s0, k0, wg, wu, 0, zz - h))
                zb = zz;
            else
                za = zz;
        }
        out->z_bcp_bohr = out->comp_line_z_bcp_bohr = (za + zb) / 2;
        out->cusp_slope_ratio_A = NAN;
        if (s0.is_nr && !s0.cfg.finite_nucleus) {
            /* Derivative of the spherical average on the conditional slice.
             * A single axial ray includes the regular anisotropic gradient. */
            double rho[3] = {0};
            int32_t sph_deg = 20, n_sph = 0;
            double *node = NULL, *weight = NULL;
            const aim_quad_1d_opts sph_opts = {1e-12, 1e-12, 32, 6, 0, 0, NULL};
            rc = aim_quad_build_rule_1d(
                NULL, -1.0, 1.0, 1, aim_eto_cheb_m11_probe, &sph_deg, &sph_opts,
                &n_sph, &node, &weight, NULL);
            if (rc != AIM_OK || n_sph <= 0) {
                free(node); free(weight); free(k0); aim_eto_free_ctx(&s0);
                return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
            }
            double step = fmin(1e-3, 1e-3 * s0.a);
            for (int j = 0; j < 3; ++j)
                for (int32_t p = 0; p < n_sph; ++p) {
                    double r = (j + 1) * step;
                    rho[j] += 0.5 * weight[p] *
                              aim_joint_density(&s0, k0, wg, wu, r * sqrt(1 - node[p] * node[p]),
                                                -s0.a + r * node[p]);
                }
            free(node); free(weight);
            double rho0 = 3 * rho[0] - 3 * rho[1] + rho[2];
            if (rho0 > 0)
                out->cusp_slope_ratio_A = (5 * rho[0] - 8 * rho[1] + 3 * rho[2]) / (4 * step * rho0);
        }
        rc = aim_joint_populations(1, &s0, k0, &wg, &wu, hd, 0, &out->comp_line_N_A, &out->comp_line_N_B,
                                   NULL, NULL);
    }
    free(k0);
    aim_eto_free_ctx(&s0);
    return rc;
}

int32_t aim_eto_solve_joint_3body(aim_ctx *ctx, int32_t is_hd_plus, double R_cl, double c_au,
                                  int32_t finite_nucleus, double field_step_au, aim_eto_joint3_summary *out)
{
    if (!out)
        return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    double mA = AIM_ETO_M_PROTON;
    double mB = is_hd_plus ? AIM_ETO_M_DEUT : AIM_ETO_M_PROTON;
    double M_nuc = mA + mB;
    double mu_nuc = (mA * mB) / M_nuc;
    double d_mass = 0.5 * (1.0 / mA - 1.0 / mB);
    double F = (field_step_au > 1e-6) ? field_step_au : 0.002;

    /* Radial Colbert-Miller sine-DVR on R in [0.65, 4.95] with M = 28 grid points */
    enum { M_DVR = 28 };
    const double R_min = 0.65, R_max = 4.95;
    const double hR = (R_max - R_min) / (double)(M_DVR + 1);
    if (!isfinite(R_cl) || !isfinite(field_step_au) || isnan(c_au))
        return AIM_ERR_ARG;
    if (!isfinite(F*F) || R_cl < R_min + hR || R_cl > R_max - hR)
        return AIM_ERR_RANGE;

    aim_eto_rknot *knots = (aim_eto_rknot *)calloc(3 * (size_t)M_DVR, sizeof(aim_eto_rknot));
    aim_eto_state_ctx *states = (aim_eto_state_ctx *)calloc(3 * (size_t)M_DVR, sizeof(*states));
    double *T_dvr = (double *)calloc((size_t)M_DVR * (size_t)M_DVR, sizeof(double));
    double *D_dvr = (double *)calloc((size_t)M_DVR * (size_t)M_DVR, sizeof(double));
    const int32_t dim = 2 * M_DVR;
    double *H = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    double *ev = (double *)calloc((size_t)dim, sizeof(double));
    double *U = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    if (!knots || !states || !T_dvr || !D_dvr || !H || !ev || !U) {
        free(knots);
        free(states);
        free(T_dvr);
        free(D_dvr);
        free(H);
        free(ev);
        free(U);
        return AIM_ERR_NOMEM;
    }

    for (int i = 0; i < M_DVR; ++i) {
        double Ri = R_min + (double)(i + 1) * hR;
        /* Compute m_max=1 transverse alpha + NMR at 3 core wavepacket knots & interpolate smoothly */
        double f_probe = (i == 6 || i == 8 || i == 11) ? F : 0.0;
        int32_t rc = aim_eto_compute_rknot(ctx, Ri, mA, mB, c_au, finite_nucleus, f_probe, knots + i,
                                           knots + M_DVR + i, knots + 2 * M_DVR + i, states + i,
                                           states + M_DVR + i, states + 2 * M_DVR + i);
        if (rc != AIM_OK) {
            aim_eto_free_ctx_array(states, 3 * (size_t)M_DVR);
            free(knots);
            free(states);
            free(T_dvr);
            free(D_dvr);
            free(H);
            free(ev);
            free(U);
            return rc;
        }
    }
    /* Dirichlet sine basis on [R_min,R_max]. U_{ik} is its orthogonal
     * transform to the interior knots. In the radial measure dR the
     * channel amplitudes represent R times the molecular wavefunction. */
    double L = R_max - R_min;
    double p[M_DVR], sine[M_DVR][M_DVR], dp_sine[M_DVR][M_DVR];
    for (int k = 0; k < M_DVR; ++k)
        p[k] = AIM_ETO_PI * (k + 1) / L;
    for (int i = 0; i < M_DVR; ++i)
        for (int k = 0; k < M_DVR; ++k) {
            /* Keep the original product order to preserve the matrix entries
             * bit for bit while reusing the trigonometric evaluations. */
            sine[i][k] = sin((i + 1) * hR * p[k]);
            dp_sine[i][k] = p[k] * cos((i + 1) * hR * p[k]);
        }
    double weighted_sine[M_DVR][M_DVR];
    for (int i = 0; i < M_DVR; ++i)
        for (int k = 0; k < M_DVR; ++k)
            weighted_sine[i][k] = p[k] * p[k] * sine[i][k];
    int32_t operator_status = aim_dgemm(0, 1, M_DVR, M_DVR, M_DVR,
                                        1.0 / (mu_nuc * (M_DVR + 1)),
                                        &weighted_sine[0][0], &sine[0][0], 0.0, T_dvr);
    if (operator_status == AIM_OK)
        operator_status = aim_dgemm(0, 1, M_DVR, M_DVR, M_DVR, 2.0 / (M_DVR + 1),
                                    &dp_sine[0][0], &sine[0][0], 0.0, D_dvr);
    if (operator_status != AIM_OK) {
        aim_eto_free_ctx_array(states, 3 * (size_t)M_DVR);
        free(knots);
        free(states);
        free(T_dvr);
        free(D_dvr);
        free(H);
        free(ev);
        free(U);
        return operator_status;
    }
    const int probes[3] = {6, 8, 11};
    for (int i = 0; i < M_DVR; ++i) {
        int a = i <= probes[1] ? probes[0] : probes[1];
        int b = i <= probes[1] ? probes[1] : probes[2];
        if (i == a || i == b)
            continue;
        double t = fmin(1.0, fmax(0.0, (double)(i - a) / (b - a)));
        knots[i].ap_rest = (1 - t) * knots[a].ap_rest + t * knots[b].ap_rest;
        knots[i].at_tot = (1 - t) * knots[a].at_tot + t * knots[b].at_tot;
        knots[i].sigA = (1 - t) * knots[a].sigA + t * knots[b].sigA;
        knots[i].sigB = (1 - t) * knots[a].sigB + t * knots[b].sigB;
    }

    /* Assemble Coupled-Channel {g, u} Hamiltonian at F_z = 0, +F, -F */
    double E_field_res[5] = {0.0};
    double ground_g[3][M_DVR], ground_u[3][M_DVR];
    double *U_zero = (double *)calloc((size_t)dim * (size_t)dim, sizeof(double));
    double *ev_zero = (double *)calloc((size_t)dim, sizeof(double));
    if (!U_zero || !ev_zero) {
        free(U_zero);
        free(ev_zero);
        aim_eto_free_ctx_array(states, 3 * (size_t)M_DVR);
        free(knots);
        free(states);
        free(T_dvr);
        free(D_dvr);
        free(H);
        free(ev);
        free(U);
        return AIM_ERR_NOMEM;
    }

    const double f_vals[5] = {0.0, +F, -F, +F, -F};
    for (int fi = 0; fi < 5; ++fi) {
        double fz = f_vals[fi];
        double origin = fi >= 3 ? 10.0 : 0.0;
        memset(H, 0, (size_t)dim * (size_t)dim * sizeof(double));
        for (int i = 0; i < M_DVR; ++i) {
            double e_dress = -0.5 * knots[i].ap_rest * fz * fz;
            double zA = -0.5 * knots[i].R - origin, zB = 0.5 * knots[i].R - origin;
            double e_stark[2];
            for (int ch = 0; ch < 2; ++ch) {
                double ze = knots[i].z_diag[ch] - origin;
                double cm = (mA * zA + mB * zB + ze) / (M_nuc + 1.0);
                e_stark[ch] = -fz * (zA + zB - ze - cm);
            }
            for (int j = 0; j < M_DVR; ++j) {
                double tij = T_dvr[(size_t)i * (size_t)M_DVR + (size_t)j];
                double v_g = (i == j) ? (knots[i].Eg + knots[i].dboc[0] + e_dress + e_stark[0]) : 0.0;
                double v_u = (i == j) ? (knots[i].Eu + knots[i].dboc[1] + e_dress + e_stark[1]) : 0.0;
                H[(size_t)i * (size_t)dim + (size_t)j] = tij + v_g;
                H[(size_t)(M_DVR + i) * (size_t)dim + (size_t)(M_DVR + j)] = tij + v_u;

                /* g <-> u mass polarization d_mass * (-grad_r . grad_R) + electric field coupling fz * z_gu
                 */
                double w_na = 0.5 * d_mass *
                              (D_dvr[j * M_DVR + i] * knots[j].p_gu - knots[i].p_gu * D_dvr[i * M_DVR + j]);
                double w_diag = (i == j) ? (d_mass * knots[i].w_gu_sym) : 0.0;
                double w_st = (i == j) ? (fz * (1.0 + 1.0 / (M_nuc + 1.0)) * knots[i].z_gu) : 0.0;
                H[(size_t)i * (size_t)dim + (size_t)(M_DVR + j)] = w_na + w_diag + w_st;
                H[(size_t)(M_DVR + j) * (size_t)dim + (size_t)i] = w_na + w_diag + w_st;
            }
        }
        if (aim_dsyev(dim, H, ev, U) != AIM_OK) {
            free(U_zero);
            free(ev_zero);
            aim_eto_free_ctx_array(states, 3 * (size_t)M_DVR);
            free(knots);
            free(states);
            free(T_dvr);
            free(D_dvr);
            free(H);
            free(ev);
            free(U);
            return AIM_ERR_CONVERGE;
        }
        E_field_res[fi] = ev[0];
        if (fi < 3) {
            for (int i = 0; i < M_DVR; ++i) {
                ground_g[fi][i] = U[i * dim];
                ground_u[fi][i] = U[(M_DVR + i) * dim];
            }
            /* Independent expectation in the selected eigenvector. Integrate
             * the electronic kinetic and potential terms at the quadrature
             * points, and apply the nuclear derivatives to its amplitudes. */
            double sum = 0.0, qe = -1.0 - 1.0 / (M_nuc + 1.0);
            for (int i = 0; i < M_DVR; ++i) {
                const aim_eto_rknot *k = knots + i;
                double g = U[i * dim], u = U[(M_DVR + i) * dim], w = g * g + u * u;
                double ze = g * g * k->z_diag[0] + 2 * g * u * k->z_gu + u * u * k->z_diag[1];
                sum +=
                    g * g * (k->Te[0] + k->Ve[0] + k->dboc[0]) + u * u * (k->Te[1] + k->Ve[1] + k->dboc[1]);
                sum += w * (1 / k->R - 0.5 * fz * fz * k->ap_rest) + 2 * d_mass * g * u * k->w_gu_sym;
                sum += 2*g*u*(k->Te_gu+k->Ve_gu);
                sum -= fz * (qe * ze + w * (mA - mB) * k->R / (2 * (M_nuc + 1.0)));
                for (int j = 0; j < M_DVR; ++j) {
                    double gj = U[j * dim], uj = U[(M_DVR + j) * dim];
                    sum += T_dvr[i * M_DVR + j] * (g * gj + u * uj);
                    sum += d_mass * k->p_gu * D_dvr[i * M_DVR + j] * (u * gj - g * uj);
                }
            }
            out->matrix_energy_closure_err_ha = fmax(out->matrix_energy_closure_err_ha, fabs(sum - ev[0]));
        }
        if (fi == 0) {
            memcpy(ev_zero, ev, (size_t)dim * sizeof(double));
            memcpy(U_zero, U, (size_t)dim * (size_t)dim * sizeof(double));
        }
    }

    /* Extract F = 0 Joint-3-Body Ground State expectations */
    out->E0_ha = ev_zero[0];
    out->nu01_cm1 = (ev_zero[1] - ev_zero[0]) * 219474.63136320;
    out->alpha_par_au = -2.0 * (0.5 * (E_field_res[1] + E_field_res[2]) - E_field_res[0]) / (F * F);
    out->origin_shift_10bohr_err =
        fabs((E_field_res[3] - E_field_res[1]) + (E_field_res[4] - E_field_res[2])) / (F * F);

    double cg[M_DVR], cu[M_DVR];
    double norm_chk = 0.0, t_rad = 0.0, t_diag = 0.0, cross = 0.0;
    double M_total = M_nuc + 1.0;
    const double qR = (mA - mB) / (2.0 * M_total);
    const double qe = -1.0 - 1.0 / M_total;
    for (int i = 0; i < M_DVR; ++i) {
        cg[i] = U_zero[i * dim];
        cu[i] = U_zero[(M_DVR + i) * dim];
        double wg = cg[i] * cg[i], wu = cu[i] * cu[i], wi = wg + wu;
        norm_chk += wi;
        out->T_elec_ha += wg * knots[i].Te[0] + wu * knots[i].Te[1] + 2*cg[i]*cu[i]*knots[i].Te_gu;
        t_diag += wg * knots[i].dboc[0] + wu * knots[i].dboc[1];
        out->small_comp_elec += wg * knots[i].small_frac[0] + wu * knots[i].small_frac[1] +
                                2*cg[i]*cu[i]*knots[i].small_gu;
        out->exp_R_bohr += wi * knots[i].R;
        out->exp_inv_R_au += wi / knots[i].R;
        out->exp_ze_rel_bohr +=
            wg * knots[i].z_diag[0] + 2.0 * cg[i] * cu[i] * knots[i].z_gu + wu * knots[i].z_diag[1];
        out->alpha_perp_au += wi * knots[i].at_tot;
        out->sigma_A_ppm += wi * knots[i].sigA;
        out->sigma_B_ppm += wi * knots[i].sigB;
        /* Leading Pauli diamagnetic shielding in the gauge centered at
         * each nucleus: 10^6 <1/|r_e-R_A|>/(3 c^2), in ppm. */
        for (int atom = 0; atom < 2; ++atom) {
            const double *inv_r = knots[i].inv_radius[atom];
            double expectation = wg * inv_r[0] + 2 * cg[i] * cu[i] * inv_r[1] + wu * inv_r[2];
            double *sigma = atom == 0 ? &out->sigma_dia_A_ppm : &out->sigma_dia_B_ppm;
            double magnetic_c=c_au>0.0 && c_au<1e7 ? c_au : AIM_ETO_C_AU;
            *sigma += 1e6 * expectation / (3.0 * magnetic_c * magnetic_c);
        }
    }
    if (fabs(norm_chk - 1.0) > 1e-9) {
        free(U_zero);
        free(ev_zero);
        aim_eto_free_ctx_array(states, 3 * (size_t)M_DVR);
        free(knots);
        free(states);
        free(T_dvr);
        free(D_dvr);
        free(H);
        free(ev);
        free(U);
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
        free(U_zero);
        free(ev_zero);
        aim_eto_free_ctx_array(states, 3 * (size_t)M_DVR);
        free(knots);
        free(states);
        free(T_dvr);
        free(D_dvr);
        free(H);
        free(ev);
        free(U);
        return linalg_status;
    }
    t_rad = dot_cg_Tcg + dot_cu_Tcu;
    cross += dot_pcu_Dcg - dot_pcg_Dcu;
    out->T_nuc_A_ha = mu_nuc / mA * (t_rad + t_diag) + cross / (2 * mA);
    out->T_nuc_B_ha = mu_nuc / mB * (t_rad + t_diag) - cross / (2 * mB);
    double cm = ((mB - mA) * 0.5 * out->exp_R_bohr + out->exp_ze_rel_bohr) / M_total;
    out->exp_z_A_bohr = -0.5 * out->exp_R_bohr - cm;
    out->exp_z_B_bohr = 0.5 * out->exp_R_bohr - cm;
    out->mu_z_cm_au = qR * out->exp_R_bohr + qe * out->exp_ze_rel_bohr;

    aim_joint_density_cache density_cache = {0};
    int32_t status = aim_joint_density_cache_build(M_DVR, states, knots, &density_cache);
    double regional[3][2] = {{0}};
    for (int fi = 0; fi < 3 && status == AIM_OK; ++fi) {
        double dg[M_DVR] = {0}, du[M_DVR] = {0}, na, nb;
        status = aim_dgemv(0, M_DVR, M_DVR, 1.0, D_dvr, ground_g[fi], 0.0, dg);
        if (status == AIM_OK)
            status = aim_dgemv(0, M_DVR, M_DVR, 1.0, D_dvr, ground_u[fi], 0.0, du);
        if (status != AIM_OK) break;
        aim_joint_energy_measure m = {
            dg, du, states + M_DVR, states + 2 * M_DVR, knots + M_DVR, knots + 2 * M_DVR, f_vals[fi], {0, 0}};
        status = aim_joint_populations(M_DVR, states, knots, ground_g[fi], ground_u[fi], is_hd_plus || fi, 0,
                                       &na, &nb, &m, &density_cache);
        if (status != AIM_OK)
            break;
        if (fi == 0) {
            out->joint_N_A = na;
            out->joint_N_B = nb;
        }
        for (int atom = 0; atom < 2; ++atom)
            regional[fi][atom] = m.energy[atom];
        out->regional_energy_closure_err_ha =
            fmax(out->regional_energy_closure_err_ha, fabs(m.energy[0] + m.energy[1] - E_field_res[fi]));
    }
    for (int atom = 0; atom < 2; ++atom)
        out->regional_c2_par_ha[atom] =
            ((regional[1][atom] - regional[0][atom]) + (regional[2][atom] - regional[0][atom])) / (2 * F * F);
    if (status == AIM_OK)
        status = aim_joint_topology(M_DVR, states, knots, cg, cu, R_cl, is_hd_plus, &density_cache, out);
    if (status == AIM_OK)
        status = aim_joint_marginal_events(M_DVR, states, knots, U_zero, ev_zero[1] - ev_zero[0], out);
    free(U_zero);
    free(ev_zero);
    aim_joint_density_cache_free(&density_cache);
    aim_eto_free_ctx_array(states, 3 * (size_t)M_DVR);
    free(knots);
    free(states);
    free(T_dvr);
    free(D_dvr);
    free(H);
    free(ev);
    free(U);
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
    double gap, h;
    const aim_eto_marginal_rule *rule;
} aim_eto_beat;

typedef struct aim_eto_beat_point {
    double ground, mean, interference;
} aim_eto_beat_point;

/* Sine DVR reconstructs each normalized reduced nuclear amplitude in dR.
 * Interpolate the electronic density matrix in fixed prolate coordinates,
 * with the volume Jacobian (R_i/R)^3. Linear interpolation preserves both
 * positivity and the integrated overlaps of the two electronic states. */
static void aim_eto_radial_sample_at(const aim_eto_beat *b, double R, double w, aim_eto_radial_sample *q)
{
    const aim_eto_marginal_rule *rule = b->rule;
    double grid = (R - b->k[0].R) / rule->hR;
    int left = (int)floor(grid);
    if (left < 0)
        left = 0;
    if (left >= b->n - 1)
        left = b->n - 2;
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
        aim_eto_radial_sample_at(b, (a + d) / 2 + (d - a) / 2 * node[j], (d - a) / 2 * weight[j],
                                 &samples[j]);
}

static int32_t aim_eto_marginal_rule_init(aim_eto_beat *b, int subdivisions, aim_eto_marginal_rule *rule)
{
    rule->hR = b->k[1].R - b->k[0].R;
    rule->start = b->k[0].R - rule->hR;
    rule->subdivisions = subdivisions;
    int panels = (b->n + 1) * subdivisions;
    rule->sine_coeff = calloc((size_t)b->n * 4, sizeof(*rule->sine_coeff));
    rule->samples = calloc((size_t)panels * 4, sizeof(*rule->samples));
    if (!rule->sine_coeff || !rule->samples) {
        free(rule->sine_coeff);
        free(rule->samples);
        return AIM_ERR_NOMEM;
    }
    b->rule = rule;
    double scale = 2.0 / ((b->n + 1) * sqrt(rule->hR));
    int dim = 2 * b->n;
    /* Fix the relative vibrational eigenvector sign so that <0|R|1>
     * is positive. This fixes the time origin of the specified beat. */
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
        aim_eto_radial_panel(b, rule->start + j * width, rule->start + (j + 1) * width,
                             &rule->samples[4 * j]);
    return AIM_OK;
}

static void aim_eto_accumulate_marginal(const aim_eto_beat *b, double x, double z,
                                        const aim_eto_radial_sample *q, double d[3])
{
    for (int j = 0; j < 2; ++j) {
        if (q->weight[j] == 0.0)
            continue;
        int i = j == 0 ? q->left : q->right;
        double v[2][4], scale = b->k[i].R / q->R;
        aim_joint_values(&b->s[i], &b->k[i], scale * x, scale * z, v, NULL);
        for (int k = 0; k < 4; ++k) {
            double v0 = q->channel[0][0] * v[0][k] + q->channel[1][0] * v[1][k];
            double v1 = q->channel[0][1] * v[0][k] + q->channel[1][1] * v[1][k];
            d[0] += q->weight[j] * v0 * v0;
            d[1] += q->weight[j] * v1 * v1;
            d[2] += q->weight[j] * v0 * v1;
        }
    }
}

static aim_eto_beat_point aim_eto_beat_at(const aim_eto_beat *b, double x, double z)
{
    double d[3] = {0.0, 0.0, 0.0};
    if (b->rule) {
        /* Split precisely at the moving focus R=2|z| to integrate both
         * one-sided cusp branches. An unsplit rule leaves spurious maxima
         * at the radial nodes even when its energy has converged. */
        double cusp = 2.0 * fabs(z), width = b->rule->hR / b->rule->subdivisions;
        int panels = (b->n + 1) * b->rule->subdivisions;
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
                aim_eto_accumulate_marginal(b, x, z, &nodes[j], d);
        }
    } else {
        double v[2][4];
        aim_joint_values(b->s, b->k, x, z, v, NULL);
        d[0] = aim_joint_dot(v[0], v[0]);
        d[1] = aim_joint_dot(v[1], v[1]);
        d[2] = aim_joint_dot(v[0], v[1]);
    }
    /* Normalized state [|0> + 0.1 exp(-i gap t)|1>]/sqrt(1.01). */
    aim_eto_beat_point p = {d[0], (d[0] + 0.01 * d[1]) / 1.01, 0.2 * d[2] / 1.01};
    return p;
}

typedef enum aim_eto_beat_field {
    AIM_ETO_BEAT_GROUND,
    AIM_ETO_BEAT_COHERENT,
    AIM_ETO_BEAT_NODE
} aim_eto_beat_field;

static double aim_eto_beat_value(aim_eto_beat_point p, aim_eto_beat_field field, double c)
{
    if (field == AIM_ETO_BEAT_GROUND)
        return p.ground;
    if (field == AIM_ETO_BEAT_NODE)
        return p.interference;
    return p.mean + c * p.interference;
}

/* A coherent spacetime critical point either lies on the transition-density
 * node, or has sin(gap*t)=0. All transverse gradients vanish on the axis. */
static double aim_eto_beat_rootfun(const aim_eto_beat *b, double z, aim_eto_beat_field field, double c)
{
    if (field == AIM_ETO_BEAT_NODE)
        return aim_eto_beat_at(b, 0, z).interference;
    return (aim_eto_beat_value(aim_eto_beat_at(b, 0, z + b->h), field, c) -
            aim_eto_beat_value(aim_eto_beat_at(b, 0, z - b->h), field, c)) /
           (2 * b->h);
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
    for (int i = 0; i < 36; ++i) {
        double m = (a + d) / 2, fm = aim_eto_beat_rootfun(b, m, field, c);
        if (!isfinite(fm))
            return 0;
        if (fm == 0.0) {
            *z = m;
            return 1;
        }
        if ((fm > 0) == (fa > 0))
            a = m;
        else
            d = m;
    }
    *z = (a + d) / 2;
    return 1;
}

static int aim_eto_beat_sign(double x, double tol)
{
    return x > tol ? 1 : (x < -tol ? -1 : 0);
}

static int aim_eto_beat_event(const aim_eto_beat *b, double extent, aim_eto_beat_field field, double c,
                              aim_eto_series_topology *t)
{
    double z;
    if (!aim_eto_beat_root(b, -extent, extent, field, c, &z))
        return 0;
    aim_eto_beat_point p = aim_eto_beat_at(b, 0, z), xp = aim_eto_beat_at(b, b->h, z);
    aim_eto_beat_point zp = aim_eto_beat_at(b, 0, z + b->h), zm = aim_eto_beat_at(b, 0, z - b->h);
    double dzA = (zp.mean - zm.mean) / (2 * b->h);
    double dzB = (zp.interference - zm.interference) / (2 * b->h);
    if (field == AIM_ETO_BEAT_NODE) {
        if (fabs(dzB) <= 1e-12)
            return 0;
        c = -dzA / dzB;
        if (!isfinite(c) || fabs(c) > 1.0)
            return 0;
    }
    double sine = sqrt(fmax(0.0, 1.0 - c * c));
    if (fabs(dzA + c * dzB) > 1e-8 || fabs(b->gap * sine * p.interference) > 1e-8)
        return 0;
    double f = p.mean + c * p.interference;
    double xx = 2 * (xp.mean + c * xp.interference - f) / (b->h * b->h);
    double zz = (zp.mean + zm.mean + c * (zp.interference + zm.interference) - 2 * f) / (b->h * b->h);
    double tt = -b->gap * b->gap * p.interference * c;
    double tz = -b->gap * sine * dzB;
    double radius = hypot(tt - zz, 2 * tz) / 2, center = (tt + zz) / 2;
    double roots[4] = {xx, xx, center + radius, center - radius};
    double scale = fmax(fabs(xx), fabs(center) + radius);
    double tol = fmax(1e-14, scale * 1e-10);
    int rank = 0, sig = 0;
    for (int j = 0; j < 4; ++j) {
        int sgn = aim_eto_beat_sign(roots[j], tol);
        rank += sgn != 0;
        sig += sgn;
    }
    if (rank != 4 || xx >= 0 || zz <= 0)
        return 0;
    t->event_rank = rank;
    t->event_sig = sig;
    t->event_t = acos(c) / b->gap;
    t->event_z = z;
    return 1;
}

/* In an axially symmetric field, every isolated CP lies on the axis; any
 * off-axis stationary point generates a degenerate circle. Resolve axial
 * changes of slope and classify the two equal transverse curvatures. */
enum { AIM_ETO_AXIAL_STEPS = 1024 };

static int aim_eto_axial_counts(const aim_eto_beat *b, double limit, const double *slopes,
                                int stride, int32_t counts[4])
{
    const double floor_rho = 1e-8;
    double za = -limit, last = -2 * limit;
    double slope = slopes[0];
    memset(counts, 0, 4 * sizeof(*counts));
    for (int i = stride; i <= AIM_ETO_AXIAL_STEPS; i += stride) {
        double zb = limit * (2.0 * i / AIM_ETO_AXIAL_STEPS - 1);
        double next = slopes[i];
        if ((slope > 0) != (next > 0)) {
            double z;
            if (!aim_eto_beat_root(b, za, zb, AIM_ETO_BEAT_GROUND, 0, &z))
                return 0;
            double f = aim_eto_beat_at(b, 0, z).ground;
            if (f > floor_rho && fabs(z - last) > 2 * b->h) {
                double xx = 2 * (aim_eto_beat_at(b, b->h, z).ground - f) / (b->h * b->h);
                int sx = aim_eto_beat_sign(xx, 1e-8 * f);
                if (!sx)
                    return 0;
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
    for (int j = 0; j < 4; ++j)
        t->counts[j] = -1;
    t->stationary_rank = t->event_rank = -1;
    t->event_sig = 0;
    t->bcp_z = t->event_z = t->event_t = NAN;
    t->gap = b->gap;
    double z, extent = 0.3 * R;
    if (aim_eto_beat_root(b, -extent, extent, AIM_ETO_BEAT_GROUND, 0, &z)) {
        double f = aim_eto_beat_at(b, 0, z).ground;
        double dx = aim_eto_beat_at(b, b->h, z).ground - f;
        double dz = aim_eto_beat_at(b, 0, z + b->h).ground + aim_eto_beat_at(b, 0, z - b->h).ground - 2 * f;
        if (dx < -1e-12 * f && dz > 1e-12 * f) {
            t->stationary_rank = 3;
            t->bcp_z = z;
        }
    }
    if (isfinite(b->gap) && b->gap > 0.0) {
        if (!aim_eto_beat_event(b, extent, AIM_ETO_BEAT_NODE, 0, t)) {
            /* Choose the first time extremum giving a local temporal maximum
             * of the density at the BCP. Record the measured signature. */
            double c = aim_eto_beat_at(b, 0, isfinite(t->bcp_z) ? t->bcp_z : 0).interference >= 0 ? 1 : -1;
            if (!aim_eto_beat_event(b, extent, AIM_ETO_BEAT_COHERENT, c, t))
                (void)aim_eto_beat_event(b, extent, AIM_ETO_BEAT_COHERENT, -c, t);
        }
    }
    double limit = R / 2 + 10;
    if (aim_eto_beat_at(b, 0, limit).ground >= 1e-8 || aim_eto_beat_at(b, 0, -limit).ground >= 1e-8 ||
        aim_eto_beat_at(b, limit, 0).ground >= 1e-8)
        return;
    double slopes[AIM_ETO_AXIAL_STEPS + 1];
    for (int i = 0; i <= AIM_ETO_AXIAL_STEPS; ++i) {
        double point = limit * (2.0 * i / AIM_ETO_AXIAL_STEPS - 1);
        slopes[i] = aim_eto_beat_rootfun(b, point, AIM_ETO_BEAT_GROUND, 0);
        if (!isfinite(slopes[i]))
            return;
    }
    int32_t coarse[4], fine[4];
    if (!aim_eto_axial_counts(b, limit, slopes, 2, coarse) || !aim_eto_axial_counts(b, limit, slopes, 1, fine) ||
        memcmp(coarse, fine, sizeof(fine)) != 0 || fine[0] - fine[1] + fine[2] - fine[3] != 1)
        return;
    memcpy(t->counts, fine, sizeof(fine));
}

static int32_t aim_joint_marginal_events(int n, const aim_eto_state_ctx *s, const aim_eto_rknot *k,
                                         const double *U, double gap, aim_eto_joint3_summary *out)
{
    double mean_R = out->exp_R_bohr;
    aim_eto_beat b = {n, s, k, U, gap, 0.0002 * fmin(1.0, mean_R), NULL};
    aim_eto_series_topology coarse;
    for (int sub = 1; sub <= 2; ++sub) {
        aim_eto_marginal_rule rule;
        int32_t rc = aim_eto_marginal_rule_init(&b, sub, &rule);
        if (rc != AIM_OK)
            return rc;
        aim_eto_measure_topology(&b, mean_R, sub == 1 ? &coarse : &out->marginal_topology);
        free(rule.sine_coeff);
        free(rule.samples);
    }
    aim_eto_series_topology *t = &out->marginal_topology;
    if (memcmp(t->counts, coarse.counts, sizeof(t->counts)) != 0)
        for (int i = 0; i < 4; ++i)
            t->counts[i] = -1;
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
    if (rc != AIM_OK)
        return rc;
    aim_eto_rknot *k = (aim_eto_rknot *)calloc(1, sizeof(*k));
    if (!k) {
        aim_eto_free_ctx(&s);
        return AIM_ERR_NOMEM;
    }
    rc = aim_joint_states(&s, k);
    if (rc == AIM_OK) {
        aim_eto_beat b = {1, &s, k, NULL, k->Eu - k->Eg, 0.0002 * fmin(1.0, cfg.R_bohr), NULL};
        aim_eto_measure_topology(&b, cfg.R_bohr, out);
    }
    free(k);
    aim_eto_free_ctx(&s);
    return rc;
}
