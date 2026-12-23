/*
 * aim_ks_dft.c — Semilocal exchange-correlation energy densities of Kohn-Sham functionals, in ISO C17
 *
 * Each leaf functional is the published formula, evaluated for the spin-polarized density
 * (rho_a, rho_b, sigma_aa, sigma_ab, sigma_bb); the unpolarized case is rho_a = rho_b, sigma_aa = sigma_ab = sigma_bb.
 * The functions return the energy per particle eps (hartree); the energy density is rho eps. The libxc functional numbers
 * are used only to name the leaves a host exports; nothing of libxc is used. The input handling follows the reference
 * the hosts evaluate with (libxc 7), because the energy of a state is a number that has to match the host's: a point
 * below the density threshold of a functional contributes nothing, the spin densities and the like-spin gradients are
 * raised to the thresholds, and the cross gradient is kept within the Cauchy-Schwarz bound of the other two.
 *
 * Sources of the formulas:
 *   Slater exchange with spin scaling: E_x[a,b] = (E_x[2a] + E_x[2b]) / 2, E_x[n] = -(3/4)(3/pi)^(1/3) int n^(4/3).
 *   B88  A. D. Becke, Phys. Rev. A 38, 3098 (1988): e_x^s = e_x^LDA,s - beta rho_s^(4/3) x_s^2 / (1 + 6 beta x_s asinh x_s),
 *        x_s = |grad rho_s| / rho_s^(4/3), beta = 0.0042.
 *   PBE  J. P. Perdew, K. Burke, M. Ernzerhof, Phys. Rev. Lett. 77, 3865 (1996): exchange F_x(s) = 1 + kappa - kappa /
 *        (1 + mu s^2 / kappa), kappa = 0.804, mu = 0.2195149727645171; correlation e_c = e_c^PW92 + H(rs, zeta, t),
 *        beta = 0.06672455060314922, gamma = (1 - ln 2) / pi^2.
 *   PW92 J. P. Perdew, Y. Wang, Phys. Rev. B 45, 13244 (1992), with the parameters of the PBE correlation of the
 *        reference implementation (A to seven digits, f''(0) = 4 / (9 (2^(1/3) - 1))).
 *   LYP  C. Lee, W. Yang, R. G. Parr, Phys. Rev. B 37, 785 (1988), in the closed form of B. Miehlich, A. Savin, H. Stoll,
 *        H. Preuss, Chem. Phys. Lett. 157, 200 (1989); a = 0.04918, b = 0.132, c = 0.2533, d = 0.349.
 *   VWN  S. H. Vosko, L. Wilk, M. Nusair, Can. J. Phys. 58, 1200 (1980): eq. 4.4 with the parameters of Table 5 (RPA) and
 *        Table 4 (Ceperley-Alder), in hartree (the paper's rydbergs halved).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

/* (3/8)(3/pi)^(1/3) 4^(2/3): the exchange constant per spin channel, -CX rho_s^(4/3) */
#define KS_CX        0.9305257363491000250020102180
/* 1 / (2 (6 pi^2)^(1/3)): the reduced gradient of an exchange channel, s = KS_X2S x */
#define KS_X2S       0.1282782438530421943003109254
/* (3 / (4 pi))^(1/3) */
#define KS_RS_FACTOR 0.6203504908994000166680068120
/* (3/10)(3 pi^2)^(2/3) */
#define KS_LYP_CF    2.8712340001881918159424966594
/* 2^(-8/3), 2^(-8/3)/4 and 2^(-8/3)/72 */
#define KS_LYP_AUX6  0.1574901312368591455959013259
#define KS_LYP_AUX4  0.0393725328092147863989753314
#define KS_LYP_AUX5  0.0021873629338452659110541850
/* 4 / (9 (2^(1/3) - 1)) = f''(0) of the spin interpolation */
#define KS_FPP       1.7099209341613656175639627762
/* 1 / (2^(4/3) - 2) */
#define KS_FZ_DEN    1.9236610509315363197594581232
/* (1 - ln 2) / pi^2 */
#define KS_PBE_GAMMA 0.0310906908696548950349408637
#define KS_PBE_BETA  0.06672455060314922
/* 4 * 2^(1/3) */
#define KS_FOUR_2P13 5.0396841995794926590688424291

/* The thresholds of the reference implementation: the density threshold of each functional; the sigma threshold is that
 * threshold to the power 4/3; the zeta threshold is the machine epsilon of double */
#define KS_THR_DEFAULT 1e-15
#define KS_THR_LYP     1e-14
#define KS_THR_PBE_C   1e-12
#define KS_ZETA_THR    DBL_EPSILON

typedef struct ks_input {
    double ra, rb;                  /* spin densities, raised to the threshold */
    double saa, sab, sbb;           /* gradient invariants, clamped */
} ks_input;

/* Applies the threshold rules; returns 0 when the point is below the density threshold of the functional. */
static int ks_prepare(double thr, const double rho[2], const double sigma[3], ks_input *p)
{
    if (rho[0] + rho[1] < thr) return 0;
    const double sthr2 = pow(thr, 4.0 / 3.0) * pow(thr, 4.0 / 3.0);
    p->ra = fmax(thr, rho[0]);
    p->rb = fmax(thr, rho[1]);
    p->saa = fmax(sthr2, sigma[0]);
    p->sbb = fmax(sthr2, sigma[2]);
    const double ave = 0.5 * (p->saa + p->sbb);
    double sab = sigma[1];
    if (sab < -ave) sab = -ave;
    if (sab > ave) sab = ave;
    p->sab = sab;
    return 1;
}

/* (1 + z)^n with the floor of the reference implementation, so that a fully polarized point stays finite */
static double ks_opz_pow(double z, double n)
{
    return (1.0 + z <= KS_ZETA_THR) ? pow(KS_ZETA_THR, n) : pow(1.0 + z, n);
}

/* f(zeta) = ((1+z)^(4/3) + (1-z)^(4/3) - 2) / (2^(4/3) - 2) */
static double ks_f_zeta(double z)
{
    return (ks_opz_pow(z, 4.0 / 3.0) + ks_opz_pow(-z, 4.0 / 3.0) - 2.0) * KS_FZ_DEN;
}

/* ------------------------------------------------------------------ exchange */

/* One spin channel of a GGA exchange functional: e = -CX rho_s^(4/3) F(x_s), summed over the channels; per particle */
typedef double (*ks_enhancement)(double x);

static double ks_b88_f(double x)
{
    const double beta = 0.0042, gamma = 6.0;
    return 1.0 + beta / KS_CX * x * x / (1.0 + gamma * beta * x * asinh(x));
}

static double ks_pbe_x_f(double x)
{
    const double kappa = 0.8040, mu = 0.2195149727645171;
    const double s = KS_X2S * x;
    return 1.0 + kappa * (1.0 - kappa / (kappa + mu * s * s));
}

static double ks_exchange_eps(const ks_input *p, ks_enhancement f, double thr)
{
    const double rho = p->ra + p->rb;
    double e = 0.0;
    for (int ch = 0; ch < 2; ++ch) {
        const double rs_ = ch == 0 ? p->ra : p->rb;
        const double sg = ch == 0 ? p->saa : p->sbb;
        if (rs_ <= thr) continue; /* the channel is screened */
        const double r43 = pow(rs_, 4.0 / 3.0);
        const double x = f ? sqrt(sg) / r43 : 0.0;
        e += -KS_CX * r43 * (f ? f(x) : 1.0);
    }
    return e / rho;
}

/* --------------------------------------------------------------------- VWN */

/* VWN eq. 4.4 for one set of parameters, as a function of rs */
static double ks_vwn_aux(double A, double b, double c, double x0, double rs)
{
    const double sq = sqrt(rs);
    const double Q = sqrt(4.0 * c - b * b);
    const double f1 = 2.0 * b / Q;
    const double f2 = b * x0 / (x0 * x0 + b * x0 + c);
    const double f3 = 2.0 * (2.0 * x0 + b) / Q;
    const double fx = rs + b * sq + c;
    return A * (log(rs / fx) + (f1 - f2 * f3) * atan(Q / (2.0 * sq + b))
                - f2 * log((sq - x0) * (sq - x0) / fx));
}

static double ks_vwn_rpa_eps(const ks_input *p)
{
    const double rho = p->ra + p->rb, z = (p->ra - p->rb) / rho;
    const double rs = KS_RS_FACTOR / cbrt(rho);
    const double ep = ks_vwn_aux(0.0310907, 13.0720, 42.7198, -0.409286, rs);
    const double ef = ks_vwn_aux(0.01554535, 20.1231, 101.578, -0.743294, rs);
    const double fz = ks_f_zeta(z);
    return ep * (1.0 - fz) + ef * fz;
}

static double ks_vwn5_eps(const ks_input *p)
{
    const double rho = p->ra + p->rb, z = (p->ra - p->rb) / rho;
    const double rs = KS_RS_FACTOR / cbrt(rho);
    const double ep = ks_vwn_aux(0.0310907, 3.72744, 12.9352, -0.10498, rs);
    const double ef = ks_vwn_aux(0.01554535, 7.06042, 18.0578, -0.32500, rs);
    const double ac = ks_vwn_aux(-0.0168868639403896285739799100, 1.13107, 13.0045, -0.0047584, rs);
    const double fz = ks_f_zeta(z), z4 = z * z * z * z;
    return ep + ac * fz * (1.0 - z4) / KS_FPP + (ef - ep) * fz * z4;
}

/* ------------------------------------------------------------------- PW92 */

/* g(k, rs) of PW92 (p = 1): -2 A (1 + a1 rs) ln(1 + 1 / (2 A (b1 rs^(1/2) + b2 rs + b3 rs^(3/2) + b4 rs^2))) */
static double ks_pw_g(int k, double rs)
{
    static const double A[3] = {0.0310907, 0.01554535, 0.0168869};
    static const double a1[3] = {0.21370, 0.20548, 0.11125};
    static const double b1[3] = {7.5957, 14.1189, 10.357};
    static const double b2[3] = {3.5876, 6.1977, 3.6231};
    static const double b3[3] = {1.6382, 3.3662, 0.88026};
    static const double b4[3] = {0.49294, 0.62517, 0.49671};
    const double sq = sqrt(rs);
    const double q = b1[k] * sq + b2[k] * rs + b3[k] * rs * sq + b4[k] * rs * rs;
    return -2.0 * A[k] * (1.0 + a1[k] * rs) * log(1.0 + 1.0 / (2.0 * A[k] * q));
}

static double ks_pw92_eps(double rs, double z)
{
    const double fz = ks_f_zeta(z), z4 = z * z * z * z;
    const double g1 = ks_pw_g(0, rs), g2 = ks_pw_g(1, rs), g3 = ks_pw_g(2, rs);
    return g1 + z4 * fz * (g2 - g1 + g3 / KS_FPP) - fz * g3 / KS_FPP;
}

static double ks_pbe_c_eps(const ks_input *p)
{
    const double rho = p->ra + p->rb, z = (p->ra - p->rb) / rho;
    const double rs = KS_RS_FACTOR / cbrt(rho);
    double sig = p->saa + 2.0 * p->sab + p->sbb;
    if (sig < 0.0) sig = 0.0;
    const double xt = sqrt(sig) / pow(rho, 4.0 / 3.0);
    const double phi = 0.5 * (ks_opz_pow(z, 2.0 / 3.0) + ks_opz_pow(-z, 2.0 / 3.0));
    const double t = xt / (KS_FOUR_2P13 * phi * sqrt(rs));
    const double epw = ks_pw92_eps(rs, z);
    const double phi3 = phi * phi * phi;
    const double A = KS_PBE_BETA / (KS_PBE_GAMMA * (exp(-epw / (KS_PBE_GAMMA * phi3)) - 1.0));
    const double t2 = t * t;
    const double f1 = t2 + A * t2 * t2;
    const double f2 = KS_PBE_BETA * f1 / (KS_PBE_GAMMA * (1.0 + A * f1));
    return epw + KS_PBE_GAMMA * phi3 * log(1.0 + f2);
}

/* --------------------------------------------------------------------- LYP */

static double ks_lyp_eps(const ks_input *p)
{
    const double a = 0.04918, b = 0.132, c = 0.2533, d = 0.349;
    const double rho = p->ra + p->rb, z = (p->ra - p->rb) / rho;
    const double rr = 1.0 / cbrt(rho);
    double sig = p->saa + 2.0 * p->sab + p->sbb;
    if (sig < 0.0) sig = 0.0;
    const double r43 = pow(rho, 4.0 / 3.0);
    const double xt = sqrt(sig) / r43;
    const double xs0 = sqrt(p->saa) / pow(p->ra, 4.0 / 3.0);
    const double xs1 = sqrt(p->sbb) / pow(p->rb, 4.0 / 3.0);
    const double omega = b * exp(-c * rr) / (1.0 + d * rr);
    const double delta = (c + d / (1.0 + d * rr)) * rr;
    const double omz2 = 1.0 - z * z;
    const double op83 = ks_opz_pow(z, 8.0 / 3.0), om83 = ks_opz_pow(-z, 8.0 / 3.0);
    const double op113 = ks_opz_pow(z, 11.0 / 3.0), om113 = ks_opz_pow(-z, 11.0 / 3.0);
    const double t1 = -omz2 / (1.0 + d * rr);
    const double t2 = -xt * xt * (omz2 * (47.0 - 7.0 * delta) / 72.0 - 2.0 / 3.0);
    const double t3 = -0.5 * KS_LYP_CF * omz2 * (op83 + om83);
    const double t4 = KS_LYP_AUX4 * omz2 * (2.5 - delta / 18.0) * (xs0 * xs0 * op83 + xs1 * xs1 * om83);
    const double t5 = KS_LYP_AUX5 * omz2 * (delta - 11.0) * (xs0 * xs0 * op113 + xs1 * xs1 * om113);
    const double t6 = -KS_LYP_AUX6 * ((2.0 / 3.0) * (xs0 * xs0 * op83 + xs1 * xs1 * om83)
                                       - ks_opz_pow(z, 2.0) * xs1 * xs1 * om83 / 4.0
                                       - ks_opz_pow(-z, 2.0) * xs0 * xs0 * op83 / 4.0);
    return a * (t1 + omega * (t2 + t3 + t4 + t5 + t6));
}

/* ------------------------------------------------------------ dispatch */

const char *aim_ks_component_name(int32_t number)
{
    switch (number) {
    case AIM_KS_LDA_X:         return "XC_LDA_X";
    case AIM_KS_LDA_C_VWN:     return "XC_LDA_C_VWN";
    case AIM_KS_LDA_C_VWN_RPA: return "XC_LDA_C_VWN_RPA";
    case AIM_KS_GGA_X_PBE:     return "XC_GGA_X_PBE";
    case AIM_KS_GGA_X_B88:     return "XC_GGA_X_B88";
    case AIM_KS_GGA_C_PBE:     return "XC_GGA_C_PBE";
    case AIM_KS_GGA_C_LYP:     return "XC_GGA_C_LYP";
    default:                   return NULL;
    }
}

int32_t aim_ks_component_eps(int32_t number, const double rho[2], const double sigma[3], double *eps_out)
{
    if (!rho || !sigma || !eps_out) return AIM_ERR_ARG;
    if (!aim_ks_component_name(number)) return AIM_ERR_UNSUPPORTED;
    if (!isfinite(rho[0]) || !isfinite(rho[1]) || !isfinite(sigma[0]) || !isfinite(sigma[1]) || !isfinite(sigma[2]) ||
        rho[0] < 0.0 || rho[1] < 0.0 || sigma[0] < 0.0 || sigma[2] < 0.0) return AIM_ERR_ARG;
    ks_input p;
    double thr = KS_THR_DEFAULT;
    if (number == AIM_KS_GGA_C_LYP) thr = KS_THR_LYP;
    else if (number == AIM_KS_GGA_C_PBE) thr = KS_THR_PBE_C;
    *eps_out = 0.0;
    if (!ks_prepare(thr, rho, sigma, &p)) return AIM_OK;
    double eps = 0.0;
    switch (number) {
    case AIM_KS_LDA_X:         eps = ks_exchange_eps(&p, NULL, thr); break;
    case AIM_KS_GGA_X_B88:     eps = ks_exchange_eps(&p, ks_b88_f, thr); break;
    case AIM_KS_GGA_X_PBE:     eps = ks_exchange_eps(&p, ks_pbe_x_f, thr); break;
    case AIM_KS_LDA_C_VWN_RPA: eps = ks_vwn_rpa_eps(&p); break;
    case AIM_KS_LDA_C_VWN:     eps = ks_vwn5_eps(&p); break;
    case AIM_KS_GGA_C_PBE:     eps = ks_pbe_c_eps(&p); break;
    case AIM_KS_GGA_C_LYP:     eps = ks_lyp_eps(&p); break;
    default:                   return AIM_ERR_UNSUPPORTED;
    }
    if (!isfinite(eps)) return AIM_ERR_RANGE;
    *eps_out = eps;
    return AIM_OK;
}

int32_t aim_ks_definition_energy_density(
    const aim_ks_xc_definition *def, const double rho[2], const double sigma[3], double *e_out)
{
    if (!def || !rho || !sigma || !e_out || def->n_components < 1 || def->n_components > AIM_KS_MAX_COMPONENTS)
        return AIM_ERR_ARG;
    double e = 0.0;
    const double n = rho[0] + rho[1];
    for (int32_t k = 0; k < def->n_components; ++k) {
        double eps = 0.0;
        const int32_t rc = aim_ks_component_eps(def->component_number[k], rho, sigma, &eps);
        if (rc != AIM_OK) return rc;
        e += def->component_coefficient[k] * n * eps;
    }
    *e_out = e;
    return AIM_OK;
}

int32_t aim_ks_definition_support(const aim_ks_xc_definition *def, char *reason, size_t cap)
{
    char why[96] = "";
    if (!def) return AIM_ERR_ARG;
    if (def->version != 1) {
        (void)snprintf(why, sizeof(why), "ks_definition_version_unsupported");
    } else if (def->unknown_keys[0]) {
        (void)snprintf(why, sizeof(why), "ks_definition_unknown_key");
    } else if (def->noncollinear) {
        (void)snprintf(why, sizeof(why), "ks_noncollinear_spinor_functional_unsupported");
    } else if (def->n_components < 1 || def->n_components > AIM_KS_MAX_COMPONENTS) {
        (void)snprintf(why, sizeof(why), "ks_definition_component_count_invalid");
    } else if (!isfinite(def->exact_exchange[0] + def->exact_exchange[1] + def->exact_exchange[2])) {
        (void)snprintf(why, sizeof(why), "ks_definition_exact_exchange_invalid");
    } else if (def->exact_exchange[1] != 0.0 || def->exact_exchange[2] != 0.0) {
        /* named before the leaves: whatever its components, an erf-attenuated exact-exchange kernel is not partitioned */
        (void)snprintf(why, sizeof(why), "ks_range_separated_exchange_not_implemented");
    } else {
        for (int32_t k = 0; k < def->n_components && !why[0]; ++k) {
            if (!aim_ks_component_name(def->component_number[k]))
                (void)snprintf(why, sizeof(why), "ks_component_%d_not_implemented", (int)def->component_number[k]);
            else if (!isfinite(def->component_coefficient[k]))
                (void)snprintf(why, sizeof(why), "ks_definition_component_coefficient_invalid");
        }
        if (!why[0] && def->exchange_in_two_electron != 1)
            (void)snprintf(why, sizeof(why), "ks_manifest_exchange_convention_unsupported");
    }
    if (reason && cap > 0) (void)snprintf(reason, cap, "%s", why);
    return why[0] ? AIM_ERR_UNSUPPORTED : AIM_OK;
}
