/*
 * aim_h2p_lchem.c -- 15-Rung L_chem Summit Model for H2+ and HD+ (v1.5.0)
 *
 * Uses orthogonal variational Laguerre-Legendre prolate-spheroidal Exponential-Type
 * Orbitals (sigma_g, sigma_u, pi_u, pi_g) with static (F_z, F_x, B_z) and dynamic
 * E(omega + i*Gamma_d) fields (the diagonal Born-Oppenheimer correction and the HD+ finite-mass g/u mixing
 * are not computed and are returned as NaN),
 * heteronuclear proton/deuteron finite nuclear charge radii, two-triangle Duffy Breit-Pauli
 * relativity, relativistic nuclear recoil, RMB ESR Zeeman shifts, hyperfine & deuteron
 * quadrupole moments, rotational magnetism, and a 6x6 Pauli-Fierz cavity model. Its QED
 * output is limited to the fixed-nucleus electronic leading O(alpha^3) Bethe-log radiative contact term.
 *
 * Pure ISO C17: zero VLAs, zero _Complex, zero mutable globals, 100% 7-bit ASCII.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#define AIM_H2P_NXI   10
#define AIM_H2P_NETA   8
#define AIM_H2P_NB    (AIM_H2P_NXI * AIM_H2P_NETA)

#define AIM_M_PROTON_AU    1836.15267343
#define AIM_M_DEUTERON_AU  3670.48296788
#define AIM_FM_TO_BOHR     (1.0 / 52917.7210903)
#define AIM_R_PROTON_FM    0.8414
#define AIM_R_DEUTERON_FM  2.12799
#define AIM_G_ELECTRON     2.00231930436256
#define AIM_G_PROTON       5.5856946893
#define AIM_G_DEUTERON     0.8574382338
#define AIM_Q_DEUTERON_FM2 0.28578
#define AIM_AU_TO_MHZ      6579683920.502
#define AIM_AU_TO_KHZ      6579683920502.0

/* Associated Laguerre L_n^{(alpha)}(x) via upward 3-term recurrence */
static inline double aim_laguerre_gen(int n, double a, double x)
{
    if (n <= 0) return 1.0;
    double l0 = 1.0;
    double l1 = 1.0 + a - x;
    if (n == 1) return l1;
    for (int k = 2; k <= n; ++k) {
        double lk = (((2.0 * (double)k - 1.0 + a - x) * l1) - (((double)k - 1.0 + a) * l0)) / (double)k;
        l0 = l1;
        l1 = lk;
    }
    return l1;
}

/* Legendre P_n(x) via upward Bonnet recurrence */
static inline double aim_legendre_p(int n, double x)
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

static inline double aim_legendre_dp(int n, double x)
{
    if (n <= 0) return 0.0;
    double denom = x * x - 1.0;
    if (fabs(denom) <= 1e-12) {
        double sgn = (x >= 0.0) ? 1.0 : (((n - 1) & 1) ? -1.0 : 1.0);
        return sgn * 0.5 * (double)n * (double)(n + 1);
    }
    double pn = aim_legendre_p(n, x);
    double pm1 = aim_legendre_p(n - 1, x);
    return (double)n * (x * pn - pm1) / denom;
}

/* Every integrand of the matrix elements and of the Duffy-triangle integrals is a polynomial in xi (and in eta) times
 * exp(-2 alpha (xi - 1)); the rule that integrates the heaviest member of that family integrates the others. The heaviest
 * is the square of the highest radial function, L_{NXI-1}(2 alpha u)^2, with the weight (xi^2 - eta^2) and the kinetic and
 * attraction factors, which raise the degree by 2 and 1 and are covered by (1 + u)^2. Its polynomial tail reaches
 * y = 2 alpha u = 4 NXI and beyond, where the integrands are largest, so the rule is built on [1, 1 + 100 / (2 alpha)], where
 * what is left of that member is below 1e-20: a probe that decays as exp(-2 alpha u) alone, or the map of a semi-infinite
 * rule, which stops at y = 28 for its own scale, ends the rule where the real integrands are still of order one. */
static int32_t aim_h2p_xi_probe(double xi, double *f_out, void *user)
{
    double scale = *(const double *)user;
    double u = fmax(0.0, xi - 1.0);
    double l = aim_laguerre_gen(AIM_H2P_NXI - 1, 0.0, scale * u);
    f_out[0] = l * l * (1.0 + u) * (1.0 + u) * exp(-scale * u);
    return AIM_OK;
}

static int32_t aim_h2p_cheb_probe(double x, double *f_out, void *user)
{
    int32_t deg = *(const int32_t *)user;
    double cx = (x < -1.0) ? -1.0 : ((x > 1.0) ? 1.0 : x);
    f_out[0] = cos((double)deg * acos(cx));
    return AIM_OK;
}

static int32_t aim_h2p_duff_t_probe(double t, double *f_out, void *user)
{
    (void)user;
    f_out[0] = cos(24.0 * t);
    return AIM_OK;
}

static int32_t aim_h2p_duff_s_probe(double s, double *f_out, void *user)
{
    double scale = *(const double *)user;
    f_out[0] = exp(-scale * s) * cos(16.0 * s);
    return AIM_OK;
}

/* Korobov-Hilico-Karr H2+ 1s sigma_g nonrelativistic Bethe logarithm beta_nr(R),
 * Table I, R in bohr. Linear interpolation is supported only on the published 0-7 range. */
static double aim_bethe_lnk0(double R)
{
    static const double r_tab[14] = {0.0, 0.5, 1.0, 1.4, 1.8, 2.0, 2.2, 2.6, 3.0, 3.5, 4.0, 5.0, 6.0, 7.0};
    static const double b_tab[14] = {
        4.370422917, 3.215803070, 3.062912414, 3.027454949, 3.015147393,
        3.012508830, 3.010932968, 3.009099455, 3.007520064, 3.004987392,
        3.001853814, 2.995328425, 2.990304442, 2.987243004
    };
    if (!isfinite(R) || R < r_tab[0] || R > r_tab[13]) return NAN;
    if (R == r_tab[0]) return b_tab[0];
    if (R == r_tab[13]) return b_tab[13];
    for (int k = 0; k < 13; ++k) {
        if (R >= r_tab[k] && R <= r_tab[k + 1]) {
            double t = (R - r_tab[k]) / (r_tab[k + 1] - r_tab[k]);
            return b_tab[k] + t * (b_tab[k + 1] - b_tab[k]);
        }
    }
    return NAN;
}

static double aim_eval_sigma_pt(double alpha, double xi, double eta, const double *c_g, const double *c_u)
{
    double u = xi - 1.0;
    double eu = exp(-alpha * u);
    double y = 2.0 * alpha * u;
    double f[AIM_H2P_NXI];
    double gg[AIM_H2P_NETA];
    double gu[AIM_H2P_NETA];
    for (int p = 0; p < AIM_H2P_NXI; ++p) {
        f[p] = eu * aim_laguerre_gen(p, 0.0, y);
    }
    for (int q = 0; q < AIM_H2P_NETA; ++q) {
        gg[q] = aim_legendre_p(2 * q, eta);
        if (c_u) gu[q] = aim_legendre_p(2 * q + 1, eta);
    }
    double sum = 0.0;
    int idx = 0;
    for (int p = 0; p < AIM_H2P_NXI; ++p) {
        for (int q = 0; q < AIM_H2P_NETA; ++q) {
            sum += c_g[idx] * f[p] * gg[q];
            if (c_u) sum += c_u[idx] * f[p] * gu[q];
            ++idx;
        }
    }
    return sum;
}

typedef struct aim_h2p_ws {
    int32_t n_xi_q;
    int32_t n_eta_q;
    int32_t n_duff_s;
    int32_t n_duff_t;
    double *xi_q;
    double *w_xi;
    double *eta_q;
    double *w_eta;
    double *t_duff;
    double *wt_duff;
    double *s_duff;
    double *ws_duff;
    double S[AIM_H2P_NB * AIM_H2P_NB];
    double T[AIM_H2P_NB * AIM_H2P_NB];
    double V[AIM_H2P_NB * AIM_H2P_NB];
    double H[AIM_H2P_NB * AIM_H2P_NB];
    double X[AIM_H2P_NB * AIM_H2P_NB];
    double tmp[AIM_H2P_NB * AIM_H2P_NB];
    double evecs_s[AIM_H2P_NB * AIM_H2P_NB];
    double evals_s[AIM_H2P_NB];
    double Cg[AIM_H2P_NB * AIM_H2P_NB];
    double Eg_el[AIM_H2P_NB];
    double Cu[AIM_H2P_NB * AIM_H2P_NB];
    double Eu_el[AIM_H2P_NB];
    double Cpi_u[AIM_H2P_NB * AIM_H2P_NB];
    double Epi_u_el[AIM_H2P_NB];
    double Cpi_g[AIM_H2P_NB * AIM_H2P_NB];
    double Epi_g_el[AIM_H2P_NB];
    int32_t n_keep_g;
    int32_t n_keep_u;
    int32_t n_keep_piu;
    int32_t n_keep_pig;
} aim_h2p_ws;

static void aim_h2p_ws_free(aim_h2p_ws *ws)
{
    if (!ws) return;
    free(ws->xi_q);
    free(ws->w_xi);
    free(ws->eta_q);
    free(ws->w_eta);
    free(ws->t_duff);
    free(ws->wt_duff);
    free(ws->s_duff);
    free(ws->ws_duff);
    free(ws);
}

/* The rules of xi and eta are built from probes, so what they integrate is checked, not assumed: the radial functions
 * f_p = L_p(2 alpha u) exp(-alpha u) satisfy  int f_p f_q du = delta_pq / (2 alpha)  and the Legendre functions
 * int P_a P_b d(eta) = 2 delta_ab / (2 a + 1), exactly, up to the degrees of the basis. A rule that misses either by more
 * than 1e-10 is not used: the matrix elements built on it are not those of the model (the energy of a rule that stopped
 * short of the polynomial tail lay 6e-5 Hartree below the exact one, which no variational calculation can do). */
static int32_t aim_h2p_check_rules(const aim_h2p_ws *ws, double alpha)
{
    double worst = 0.0;
    for (int p = 0; p < AIM_H2P_NXI; ++p) {
        for (int q = p; q < AIM_H2P_NXI; ++q) {
            double acc = 0.0;
            for (int32_t i = 0; i < ws->n_xi_q; ++i) {
                const double u = ws->xi_q[i] - 1.0, y = 2.0 * alpha * u, e = exp(-alpha * u);
                acc += ws->w_xi[i] * (aim_laguerre_gen(p, 0.0, y) * e) * (aim_laguerre_gen(q, 0.0, y) * e);
            }
            worst = fmax(worst, fabs(2.0 * alpha * acc - ((p == q) ? 1.0 : 0.0)));
        }
    }
    for (int a = 0; a < 2 * AIM_H2P_NETA; ++a) {
        for (int b = a; b < 2 * AIM_H2P_NETA; ++b) {
            double acc = 0.0;
            for (int32_t i = 0; i < ws->n_eta_q; ++i) {
                acc += ws->w_eta[i] * aim_legendre_p(a, ws->eta_q[i]) * aim_legendre_p(b, ws->eta_q[i]);
            }
            worst = fmax(worst, fabs(acc - ((a == b) ? 2.0 / (2.0 * (double)a + 1.0) : 0.0)));
        }
    }
    return (worst <= 1e-10) ? AIM_OK : AIM_ERR_CONVERGE;
}

static int aim_solve_prolate_channel(
    aim_h2p_ws *ws,
    double R,
    double alpha,
    int m_abs,
    int eta_odd,
    double *C_out,
    double *E_el_out,
    int32_t *n_keep_out,
    double *T0_out,
    double *V0_out)
{
    const int nb = AIM_H2P_NB;
    const int32_t n_xi_q = ws->n_xi_q;
    const int32_t n_eta_q = ws->n_eta_q;
    memset(ws->S, 0, sizeof(ws->S));
    memset(ws->T, 0, sizeof(ws->T));
    memset(ws->V, 0, sizeof(ws->V));

    const size_t n_pts = (size_t)n_xi_q * (size_t)n_eta_q;
    const size_t n_basis = n_pts * (size_t)nb;
    double *scratch = (double *)calloc(3u * n_basis + 5u * n_pts, sizeof(double));
    if (!scratch) return AIM_ERR_NOMEM;
    double *b_val = scratch;
    double *b_dxi = b_val + n_basis;
    double *b_det = b_dxi + n_basis;
    double *w_dv = b_det + n_basis;
    double *w_xkin = w_dv + n_pts;
    double *w_ekin = w_xkin + n_pts;
    double *weights_cent = w_ekin + n_pts;
    double *weights_vne = weights_cent + n_pts;
    int use_blas = aim_linalg_tier() != AIM_LINALG_INTERNAL;
    double *weighted = use_blas ? (double *)malloc(n_basis * sizeof(*weighted)) : NULL;
    if (use_blas && !weighted) {
        free(scratch);
        return AIM_ERR_NOMEM;
    }

    for (int32_t ix = 0; ix < n_xi_q; ++ix) {
        double xi = ws->xi_q[ix];
        double u = xi - 1.0;
        double eu = exp(-alpha * u);
        double y = 2.0 * alpha * u;
        double rad_xi = (m_abs > 0) ? sqrt((xi * xi - 1.0 > 0.0) ? (xi * xi - 1.0) : 0.0) : 1.0;
        double f_xi[AIM_H2P_NXI], df_xi[AIM_H2P_NXI];
        for (int p = 0; p < AIM_H2P_NXI; ++p) {
            double lp = aim_laguerre_gen(p, 0.0, y);
            double dlp = (p == 0) ? 0.0 : (-2.0 * alpha * aim_laguerre_gen(p - 1, 1.0, y));
            double up = lp * eu;
            double dup = (-alpha * lp + dlp) * eu;
            if (m_abs == 0) {
                f_xi[p] = up;
                df_xi[p] = dup;
            } else {
                f_xi[p] = rad_xi * up;
                df_xi[p] = (xi / ((rad_xi > 1e-15) ? rad_xi : 1e-15)) * up + rad_xi * dup;
            }
        }

        for (int32_t ie = 0; ie < n_eta_q; ++ie) {
            size_t pt = (size_t)ix * (size_t)n_eta_q + (size_t)ie;
            double eta = ws->eta_q[ie];
            double rad_eta = (m_abs > 0) ? sqrt((1.0 - eta * eta > 0.0) ? (1.0 - eta * eta) : 0.0) : 1.0;
            double g_eta[AIM_H2P_NETA], dg_eta[AIM_H2P_NETA];
            for (int q = 0; q < AIM_H2P_NETA; ++q) {
                int deg = 2 * q + eta_odd;
                double pk = aim_legendre_p(deg, eta);
                double dpk = aim_legendre_dp(deg, eta);
                if (m_abs == 0) {
                    g_eta[q] = pk;
                    dg_eta[q] = dpk;
                } else {
                    g_eta[q] = rad_eta * pk;
                    dg_eta[q] = (-eta / ((rad_eta > 1e-15) ? rad_eta : 1e-15)) * pk + rad_eta * dpk;
                }
            }

            size_t pt_basis = pt * (size_t)nb;
            int idx = 0;
            for (int p = 0; p < AIM_H2P_NXI; ++p) {
                for (int q = 0; q < AIM_H2P_NETA; ++q) {
                    b_val[pt_basis + (size_t)idx] = f_xi[p] * g_eta[q];
                    b_dxi[pt_basis + (size_t)idx] = df_xi[p] * g_eta[q];
                    b_det[pt_basis + (size_t)idx] = f_xi[p] * dg_eta[q];
                    ++idx;
                }
            }

            double w2d = AIM_TWO_PI * ws->w_xi[ix] * ws->w_eta[ie];
            double dV = (0.125 * R * R * R) * (xi * xi - eta * eta) * w2d;
            double pref_T = 0.25 * R * w2d;
            double wx_kin = pref_T * (xi * xi - 1.0);
            double we_kin = pref_T * (1.0 - eta * eta);
            double w_cent = 0.0;
            if (m_abs > 0) {
                double d1 = (xi * xi - 1.0 > 1e-15) ? (xi * xi - 1.0) : 1e-15;
                double d2 = (1.0 - eta * eta > 1e-15) ? (1.0 - eta * eta) : 1e-15;
                w_cent = pref_T * (double)(m_abs * m_abs) * (1.0 / d1 + 1.0 / d2);
            }
            double w_vne = -(0.5 * R * R) * xi * w2d;

            w_dv[pt] = dV;
            w_xkin[pt] = wx_kin;
            w_ekin[pt] = we_kin;
            weights_cent[pt] = w_cent;
            weights_vne[pt] = w_vne;
        }
    }

    /* Express the quadrature forms as B^T W B when a compatible external
     * provider is active. The internal-only path retains the parallel scalar
     * reduction and its fixed point order. */
    int32_t rc = AIM_OK;
    if (use_blas) {
        for (size_t pt = 0; pt < n_pts; ++pt) {
            size_t base = pt * (size_t)nb;
            for (int j = 0; j < nb; ++j)
                weighted[base + (size_t)j] = w_dv[pt] * b_val[base + (size_t)j];
        }
        rc = aim_dgemm(1, 0, nb, nb, (int32_t)n_pts, 1.0, b_val, weighted, 0.0, ws->S);
        if (rc == AIM_OK) {
            for (size_t pt = 0; pt < n_pts; ++pt) {
                size_t base = pt * (size_t)nb;
                for (int j = 0; j < nb; ++j)
                    weighted[base + (size_t)j] = w_xkin[pt] * b_dxi[base + (size_t)j];
            }
            rc = aim_dgemm(1, 0, nb, nb, (int32_t)n_pts, 1.0, b_dxi, weighted, 0.0, ws->T);
        }
        if (rc == AIM_OK) {
            for (size_t pt = 0; pt < n_pts; ++pt) {
                size_t base = pt * (size_t)nb;
                for (int j = 0; j < nb; ++j)
                    weighted[base + (size_t)j] = w_ekin[pt] * b_det[base + (size_t)j];
            }
            rc = aim_dgemm(1, 0, nb, nb, (int32_t)n_pts, 1.0, b_det, weighted, 1.0, ws->T);
        }
        if (rc == AIM_OK) {
            for (size_t pt = 0; pt < n_pts; ++pt) {
                size_t base = pt * (size_t)nb;
                for (int j = 0; j < nb; ++j)
                    weighted[base + (size_t)j] = weights_cent[pt] * b_val[base + (size_t)j];
            }
            rc = aim_dgemm(1, 0, nb, nb, (int32_t)n_pts, 1.0, b_val, weighted, 1.0, ws->T);
        }
        if (rc == AIM_OK) {
            for (size_t pt = 0; pt < n_pts; ++pt) {
                size_t base = pt * (size_t)nb;
                for (int j = 0; j < nb; ++j)
                    weighted[base + (size_t)j] = weights_vne[pt] * b_val[base + (size_t)j];
            }
            rc = aim_dgemm(1, 0, nb, nb, (int32_t)n_pts, 1.0, b_val, weighted, 0.0, ws->V);
        }
        if (rc == AIM_OK) {
            for (int i = 0; i < nb; ++i) {
                for (int j = i + 1; j < nb; ++j) {
                    size_t ij = (size_t)i * (size_t)nb + (size_t)j;
                    size_t ji = (size_t)j * (size_t)nb + (size_t)i;
                    ws->S[ij] = ws->S[ji] = 0.5 * ws->S[ij] + 0.5 * ws->S[ji];
                    ws->T[ij] = ws->T[ji] = 0.5 * ws->T[ij] + 0.5 * ws->T[ji];
                    ws->V[ij] = ws->V[ji] = 0.5 * ws->V[ij] + 0.5 * ws->V[ji];
                }
            }
        }
    } else {
        /* Each matrix row is independent. Every element sums quadrature points in the
         * same fixed order, so OpenMP and serial builds produce bit-identical matrices. */
        int row; /* declared here: OpenMP 2.0 (MSVC) allows no declaration in the loop it divides */
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (row = 0; row < nb; ++row) {
            const int i = row;
            for (int j = i; j < nb; ++j) {
                double s = 0.0, t = 0.0, v = 0.0;
                for (size_t pt = 0; pt < n_pts; ++pt) {
                    size_t pt_basis = pt * (size_t)nb;
                    double vi = b_val[pt_basis + (size_t)i];
                    double dxi_i = b_dxi[pt_basis + (size_t)i];
                    double det_i = b_det[pt_basis + (size_t)i];
                    double vj = b_val[pt_basis + (size_t)j];
                    s += w_dv[pt] * vi * vj;
                    t += w_xkin[pt] * dxi_i * b_dxi[pt_basis + (size_t)j]
                       + w_ekin[pt] * det_i * b_det[pt_basis + (size_t)j]
                       + weights_cent[pt] * vi * vj;
                    v += weights_vne[pt] * vi * vj;
                }
                ws->S[(size_t)i * (size_t)nb + (size_t)j] = s;
                ws->T[(size_t)i * (size_t)nb + (size_t)j] = t;
                ws->V[(size_t)i * (size_t)nb + (size_t)j] = v;
            }
        }
    }
    free(weighted);
    free(scratch);
    if (rc != AIM_OK) return rc;

    for (int i = 0; i < nb; ++i) {
        for (int j = i; j < nb; ++j) {
            ws->S[j * nb + i] = ws->S[i * nb + j];
            ws->T[j * nb + i] = ws->T[i * nb + j];
            ws->V[j * nb + i] = ws->V[i * nb + j];
            ws->H[i * nb + j] = ws->T[i * nb + j] + ws->V[i * nb + j];
            ws->H[j * nb + i] = ws->H[i * nb + j];
        }
    }

    rc = aim_dsyev(nb, ws->S, ws->evals_s, ws->evecs_s);
    if (rc != AIM_OK) return rc;
    double s_max = ws->evals_s[nb - 1];
    int32_t nk = 0;
    for (int j = 0; j < nb; ++j) {
        if (ws->evals_s[j] > 1e-12 * s_max) {
            double inv_rt = 1.0 / sqrt(ws->evals_s[j]);
            for (int i = 0; i < nb; ++i) {
                ws->X[i * nb + nk] = ws->evecs_s[i * nb + j] * inv_rt;
            }
            ++nk;
        }
    }
    if (nk <= 0) return AIM_ERR_CONVERGE;

    /* Pack the retained columns so the shared row-major math interface can hand both products to BLAS. */
    for (int i = 0; i < nb; ++i)
        for (int k = 0; k < nk; ++k) ws->evecs_s[i * nk + k] = ws->X[i * nb + k];
    rc = aim_dgemm(0, 0, nb, nk, nb, 1.0, ws->H, ws->evecs_s, 0.0, ws->tmp);
    if (rc != AIM_OK) return rc;
    double *H_orth = ws->S; /* reuse buffer */
    rc = aim_dgemm(1, 0, nk, nk, nb, 1.0, ws->evecs_s, ws->tmp, 0.0, H_orth);
    if (rc != AIM_OK) return rc;
    rc = aim_dsyev(nk, H_orth, E_el_out, ws->evecs_s);
    if (rc != AIM_OK) return rc;

    /* Repack X after the eigensolver has reused its former storage for the reduced eigenvectors. */
    for (int i = 0; i < nb; ++i)
        for (int k = 0; k < nk; ++k) ws->tmp[i * nk + k] = ws->X[i * nb + k];
    rc = aim_dgemm(1, 1, nk, nb, nk, 1.0, ws->evecs_s, ws->tmp, 0.0, C_out);
    if (rc != AIM_OK) return rc;
    *n_keep_out = nk;

    if (T0_out && V0_out) {
        double t0 = 0.0, v0 = 0.0;
        const double *c0 = C_out;
        for (int i = 0; i < nb; ++i) {
            for (int j = 0; j < nb; ++j) {
                t0 += c0[i] * ws->T[i * nb + j] * c0[j];
                v0 += c0[i] * ws->V[i * nb + j] * c0[j];
            }
        }
        *T0_out = t0;
        *V0_out = v0;
    }
    return AIM_OK;
}

/* -------------------------------------------------------------------------
 * Zero-flux surface and the two basins of the clamped sigma density
 *
 * psi(xi, eta) = sum_p sum_n c_pn f_p(xi) P_n(eta). The interatomic surface is the surface of revolution
 * eta = eta_s(xi) made of the gradient paths that leave the bond critical point (1, eta0):
 *     d eta_s / d xi = (1 - eta^2) psi_eta / ((xi^2 - 1) psi_xi).
 * It is followed from the BCP outwards (the stable direction) with the adaptive Tsit5(4) + Rodas5P ODE solver in
 * t = ln(xi - 1), and the integrals of BOTH basins are carried in the same state vector, each with its own
 * Gauss-Legendre rule in eta.  Nothing is obtained by subtraction from a total.
 * ------------------------------------------------------------------------- */
#define AIM_H2P_NPN    (2 * AIM_H2P_NETA)  /* Legendre degrees 0..15 */
#define AIM_H2P_NINT   5                     /* per basin: N, T, <1/r1>, <1/r2>, <z> */
#define AIM_H2P_NY     (1 + 2 * AIM_H2P_NINT)
#define AIM_H2P_RTOL   1e-13
#define AIM_H2P_TAIL   1e-9 /* electrons beyond the point where the surface is continued at constant eta */

typedef struct aim_h2p_surf {
    double R, alpha;
    const double *c_g, *c_u;   /* normalized sigma coefficients (c_u may be zero) */
    const double *c_pi;        /* normalized pi_u coefficients, density averaged over phi (may be zero) */
    int32_t n_ge;
    double *x_ge, *w_ge;
    int frozen;                /* 1: the surface is continued at constant eta in the negligible tail */
} aim_h2p_surf;

/* radial functions of one u = xi - 1: A, dA/du, optionally d2A/du2, B, dB/du */
static void aim_h2p_radial_ex(
    const aim_h2p_surf *s, double u, double *A, double *dA, double *ddA, double *B, double *dB)
{
    double eu = exp(-s->alpha * u), y = 2.0 * s->alpha * u;
    double f[AIM_H2P_NXI], df[AIM_H2P_NXI], ddf[AIM_H2P_NXI];
    for (int p = 0; p < AIM_H2P_NXI; ++p) {
        double lp = aim_laguerre_gen(p, 0.0, y);
        double dlp = (p == 0) ? 0.0 : (-2.0 * s->alpha * aim_laguerre_gen(p - 1, 1.0, y));
        f[p] = lp * eu;
        df[p] = (-s->alpha * lp + dlp) * eu;
        if (ddA) {
            double ddlp = (p < 2) ? 0.0 : (4.0 * s->alpha * s->alpha * aim_laguerre_gen(p - 2, 2.0, y));
            ddf[p] = (s->alpha * s->alpha * lp - 2.0 * s->alpha * dlp + ddlp) * eu;
        }
    }
    for (int q = 0; q < AIM_H2P_NETA; ++q) {
        double ag = 0.0, dg = 0.0, ddg = 0.0, au = 0.0, du = 0.0, ddu = 0.0, bp = 0.0, dbp = 0.0;
        for (int p = 0; p < AIM_H2P_NXI; ++p) {
            int id = p * AIM_H2P_NETA + q;
            ag += s->c_g[id] * f[p];  dg += s->c_g[id] * df[p];
            au += s->c_u[id] * f[p];  du += s->c_u[id] * df[p];
            bp += s->c_pi[id] * f[p]; dbp += s->c_pi[id] * df[p];
            if (ddA) {
                ddg += s->c_g[id] * ddf[p];
                ddu += s->c_u[id] * ddf[p];
            }
        }
        A[2 * q] = ag; dA[2 * q] = dg; A[2 * q + 1] = au; dA[2 * q + 1] = du;
        if (ddA) { ddA[2 * q] = ddg; ddA[2 * q + 1] = ddu; }
        if (B) B[q] = bp;
        if (dB) dB[q] = dbp;
    }
}

static void aim_h2p_radial(const aim_h2p_surf *s, double u, double *A, double *dA, double *B, double *dB)
{
    aim_h2p_radial_ex(s, u, A, dA, NULL, B, dB);
}

/* Legendre P_n, P'_n, P''_n for n = 0..15 by stable upward recurrences */
static void aim_h2p_legendre_all(double x, double *P, double *D, double *DD)
{
    P[0] = 1.0; D[0] = 0.0; DD[0] = 0.0;
    P[1] = x;   D[1] = 1.0; DD[1] = 0.0;
    for (int n = 2; n < AIM_H2P_NPN; ++n) {
        P[n] = ((2.0 * n - 1.0) * x * P[n - 1] - (n - 1.0) * P[n - 2]) / (double)n;
        D[n] = D[n - 2] + (2.0 * n - 1.0) * P[n - 1];
        DD[n] = DD[n - 2] + (2.0 * n - 1.0) * D[n - 1];
    }
}

/* psi, psi_xi, psi_eta, psi_etaeta, psi_xieta from the radial functions */
static void aim_h2p_psi(const double *A, const double *dA, double eta, double out[5])
{
    double P[AIM_H2P_NPN], D[AIM_H2P_NPN], DD[AIM_H2P_NPN];
    aim_h2p_legendre_all(eta, P, D, DD);
    for (int k = 0; k < 5; ++k) out[k] = 0.0;
    for (int n = 0; n < AIM_H2P_NPN; ++n) {
        out[0] += A[n] * P[n];
        out[1] += dA[n] * P[n];
        out[2] += A[n] * D[n];
        out[3] += A[n] * DD[n];
        out[4] += dA[n] * D[n];
    }
}

static void aim_h2p_integrand(
    double R, double u, double xi, double eta,
    const double *A, const double *dA, const double *ddA_opt,
    const double *B, const double *dB_opt,
    double f_out[AIM_H2P_NINT], double df_du_out_opt[AIM_H2P_NINT])
{
    double P[AIM_H2P_NPN], D[AIM_H2P_NPN], DD[AIM_H2P_NPN];
    aim_h2p_legendre_all(eta, P, D, DD);
    double psi = 0.0, px = 0.0, pe = 0.0, pi_a = 0.0;
    double px_u = 0.0, pe_u = 0.0, pi_u = 0.0;
    for (int n = 0; n < AIM_H2P_NPN; ++n) {
        psi += A[n] * P[n];
        px += dA[n] * P[n];
        pe += A[n] * D[n];
        if (df_du_out_opt && ddA_opt) {
            px_u += ddA_opt[n] * P[n];
            pe_u += dA[n] * D[n];
        }
    }
    for (int q = 0; q < AIM_H2P_NETA; ++q) {
        pi_a += B[q] * P[2 * q];
        if (df_du_out_opt && dB_opt) pi_u += dB_opt[q] * P[2 * q];
    }
    double one_e2 = 1.0 - eta * eta;
    double ux1 = u * (xi + 1.0);
    double rho = psi * psi + pi_a * pi_a * ux1 * one_e2;
    double dV = 0.125 * R * R * R * (xi * xi - eta * eta);
    double f0 = rho * dV;
    f_out[0] = f0;
    f_out[1] = 0.25 * R * (ux1 * px * px + one_e2 * pe * pe);
    f_out[2] = rho * 0.25 * R * R * (xi - eta);
    f_out[3] = rho * 0.25 * R * R * (xi + eta);
    f_out[4] = f0 * 0.5 * R * xi * eta;
    if (df_du_out_opt) {
        double rho_u = 2.0 * psi * px +
                       (2.0 * pi_a * pi_u * ux1 + pi_a * pi_a * (2.0 * xi)) * one_e2;
        double dV_u = 0.25 * R * R * R * xi;
        double f0_u = rho_u * dV + rho * dV_u;
        df_du_out_opt[0] = f0_u;
        df_du_out_opt[1] = 0.25 * R * (2.0 * xi * px * px + 2.0 * ux1 * px * px_u +
                                       2.0 * one_e2 * pe * pe_u);
        df_du_out_opt[2] = rho_u * 0.25 * R * R * (xi - eta) + rho * 0.25 * R * R;
        df_du_out_opt[3] = rho_u * 0.25 * R * R * (xi + eta) + rho * 0.25 * R * R;
        df_du_out_opt[4] = f0_u * 0.5 * R * xi * eta + f0 * 0.5 * R * eta;
    }
}

/* derivative of the state y = {eta_s, side 1 integrals, side 2 integrals} with respect to t = ln(xi - 1) */
static int aim_h2p_rhs(const aim_h2p_surf *s, double t, const double *y, double *dy)
{
    double u = exp(t), xi = 1.0 + u, R = s->R, es = y[0];
    double A[AIM_H2P_NPN], dA[AIM_H2P_NPN], B[AIM_H2P_NETA], v[5];
    if (!(es > -1.0 && es < 1.0)) return 0;
    aim_h2p_radial_ex(s, u, A, dA, NULL, B, NULL);
    aim_h2p_psi(A, dA, es, v);
    dy[0] = 0.0;
    if (!s->frozen) {
        if (!(v[1] != 0.0)) return 0;
        dy[0] = (1.0 - es * es) * v[2] / ((xi + 1.0) * v[1]); /* the factor u of dt cancels (xi - 1) */
    }
    for (int side = 0; side < 2; ++side) {
        double lo = side ? es : -1.0, hi = side ? 1.0 : es, half = 0.5 * (hi - lo), mid = 0.5 * (hi + lo);
        double acc[AIM_H2P_NINT] = {0.0};
        for (int32_t k = 0; k < s->n_ge; ++k) {
            double eta = mid + half * s->x_ge[k], w = half * s->w_ge[k] * AIM_TWO_PI;
            double f_loc[AIM_H2P_NINT];
            aim_h2p_integrand(R, u, xi, eta, A, dA, NULL, B, NULL, f_loc, NULL);
            for (int m = 0; m < AIM_H2P_NINT; ++m) acc[m] += w * f_loc[m];
        }
        for (int m = 0; m < AIM_H2P_NINT; ++m) dy[1 + side * AIM_H2P_NINT + m] = u * acc[m];
    }
    return 1;
}

static int32_t aim_h2p_ode_rhs_cb(void *user, const double *Y, double *dY, double *aux_out)
{
    const aim_h2p_surf *s = (const aim_h2p_surf *)user;
    (void)aux_out;
    if (!isfinite(Y[AIM_H2P_NY])) return AIM_ERR_CONVERGE;
    if (!aim_h2p_rhs(s, Y[AIM_H2P_NY], Y, dY)) return AIM_ERR_CONVERGE;
    dY[AIM_H2P_NY] = 1.0;
    return AIM_OK;
}

static int32_t aim_h2p_ode_jac_cb(
    void *user, const double *Y, const double *dY, double *jac_rowmajor, double *norm_out)
{
    const aim_h2p_surf *s = (const aim_h2p_surf *)user;
    enum { H2P_DIM = AIM_H2P_NY + 1 };
    double u = exp(Y[AIM_H2P_NY]), xi = 1.0 + u, R = s->R, es = Y[0];
    if (!(es > -1.0 && es < 1.0) || !isfinite(u)) return AIM_ERR_CONVERGE;
    double A[AIM_H2P_NPN], dA[AIM_H2P_NPN], ddA[AIM_H2P_NPN], B[AIM_H2P_NETA], dB[AIM_H2P_NETA], v[5];
    aim_h2p_radial_ex(s, u, A, dA, ddA, B, dB);
    aim_h2p_psi(A, dA, es, v);
    memset(jac_rowmajor, 0, (size_t)H2P_DIM * (size_t)H2P_DIM * sizeof(double));
    if (!s->frozen) {
        if (!(v[1] != 0.0)) return AIM_ERR_CONVERGE;
        double denom = (xi + 1.0) * v[1];
        double num_es = -2.0 * es * v[2] + (1.0 - es * es) * v[3];
        double den_es = (xi + 1.0) * v[4];
        jac_rowmajor[0] = (num_es - dY[0] * den_es) / denom;
        double P_es[AIM_H2P_NPN], D_es[AIM_H2P_NPN], DD_es[AIM_H2P_NPN], psi_xixi = 0.0;
        aim_h2p_legendre_all(es, P_es, D_es, DD_es);
        for (int n = 0; n < AIM_H2P_NPN; ++n) psi_xixi += ddA[n] * P_es[n];
        double num_t = (1.0 - es * es) * u * v[4];
        double den_t = u * v[1] + (xi + 1.0) * u * psi_xixi;
        jac_rowmajor[AIM_H2P_NY] = (num_t - dY[0] * den_t) / denom;
    }
    double f_es[AIM_H2P_NINT];
    aim_h2p_integrand(R, u, xi, es, A, dA, ddA, B, dB, f_es, NULL);
    for (int side = 0; side < 2; ++side) {
        double lo = side ? es : -1.0, hi = side ? 1.0 : es, half = 0.5 * (hi - lo), mid = 0.5 * (hi + lo);
        double acc_u[AIM_H2P_NINT] = {0.0};
        for (int32_t k = 0; k < s->n_ge; ++k) {
            double eta = mid + half * s->x_ge[k], w = half * s->w_ge[k] * AIM_TWO_PI;
            double f_loc[AIM_H2P_NINT], df_du[AIM_H2P_NINT];
            aim_h2p_integrand(R, u, xi, eta, A, dA, ddA, B, dB, f_loc, df_du);
            for (int m = 0; m < AIM_H2P_NINT; ++m) acc_u[m] += w * df_du[m];
        }
        double sgn_es = side ? -1.0 : 1.0;
        for (int m = 0; m < AIM_H2P_NINT; ++m) {
            int row = 1 + side * AIM_H2P_NINT + m;
            jac_rowmajor[(size_t)row * H2P_DIM + 0u] = sgn_es * AIM_TWO_PI * u * f_es[m];
            jac_rowmajor[(size_t)row * H2P_DIM + (size_t)AIM_H2P_NY] = dY[row] + u * u * acc_u[m];
        }
    }
    double norm_inf = 0.0;
    for (int r = 0; r < H2P_DIM; ++r) {
        double rs = 0.0;
        for (int c = 0; c < H2P_DIM; ++c) rs += fabs(jac_rowmajor[(size_t)r * H2P_DIM + (size_t)c]);
        if (!isfinite(rs)) return AIM_ERR_CONVERGE;
        if (rs > norm_inf) norm_inf = rs;
    }
    if (norm_out) *norm_out = norm_inf;
    return AIM_OK;
}

/* adaptive Tsit5(4) + Rodas5P from t0 to t1; err_N accumulates the embedded error of N1 + N2 */
static int aim_h2p_integrate_ode(const aim_h2p_surf *s, double t0, double t1, double *y, double *err_N)
{
    double Y[AIM_H2P_NY + 1], dY[AIM_H2P_NY + 1], err_loc[AIM_H2P_NY + 1];
    memcpy(Y, y, (size_t)AIM_H2P_NY * sizeof(double));
    Y[AIM_H2P_NY] = t0;
    if (aim_h2p_ode_rhs_cb((void *)s, Y, dY, NULL) != AIM_OK) return 0;
    double h_cur = (t1 - t0) / 64.0;
    int32_t rej = 0, rleft = 0;
    for (int step = 0; step < 100000 && Y[AIM_H2P_NY] < t1 - 1e-13 * fmax(1.0, fabs(t1)); ++step) {
        double rem = t1 - Y[AIM_H2P_NY];
        double h_try = fmin(h_cur, rem);
        int clamp_end = (h_try >= rem * (1.0 - 1e-12));
        double acc = 0.0;
        if (aim_oden_advance_step(
                AIM_H2P_NY + 1, aim_h2p_ode_rhs_cb, aim_h2p_ode_jac_cb, (void *)s,
                AIM_H2P_RTOL, 0.0, 1e-12, rem, 3, 2.5, 3,
                Y, dY, &h_try, &rej, &rleft, err_loc, &acc, NULL) != AIM_OK) {
            return 0;
        }
        *err_N += err_loc[1] + err_loc[1 + AIM_H2P_NINT];
        if (!clamp_end || h_try > h_cur) h_cur = h_try;
    }
    memcpy(y, Y, (size_t)AIM_H2P_NY * sizeof(double));
    return Y[AIM_H2P_NY] >= t1 - 1e-12 * fmax(1.0, fabs(t1));
}

typedef struct aim_h2p_basins {
    double eta0, rho_bcp, lap_bcp;
    double side[2][AIM_H2P_NINT];
    double err_N, xi_frozen, eta_end;
} aim_h2p_basins;

static int32_t aim_h2p_solve_basins(aim_h2p_surf *s, aim_h2p_basins *b)
{
    double A[AIM_H2P_NPN], dA[AIM_H2P_NPN], v[5];
    int32_t ge_deg = 2 * AIM_H2P_NPN + 6;
    const aim_quad_1d_opts ge_opts = {1e-12, 1e-12, 32, 6, 1, 0, NULL};
    int32_t rc = aim_quad_build_rule_1d(
        NULL, -1.0, 1.0, 1, aim_h2p_cheb_probe, &ge_deg, &ge_opts, &s->n_ge, &s->x_ge, &s->w_ge, NULL);
    if (rc != AIM_OK || s->n_ge <= 0) {
        free(s->x_ge); free(s->w_ge); s->x_ge = NULL; s->w_ge = NULL; s->n_ge = 0;
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    /* bond critical point on the axis: d psi / d eta (1, eta0) = 0, a minimum of psi along the axis */
    aim_h2p_radial(s, 0.0, A, dA, NULL, NULL);
    double eta = 0.0;
    {
        /* bracket the sign change of d(psi^2)/d eta from minus to plus that lies nearest the midpoint */
        double lo = 0.0, hi = 0.0, best = 2.0, prev_x = -0.99, prev_g = 0.0;
        for (int k = 0; k <= 198; ++k) {
            double x = -0.99 + 0.01 * k;
            aim_h2p_psi(A, dA, x, v);
            double g = v[0] * v[2];
            if (k > 0 && prev_g < 0.0 && g >= 0.0 && fabs(0.5 * (prev_x + x)) < best) {
                best = fabs(0.5 * (prev_x + x)); lo = prev_x; hi = x;
            }
            prev_x = x; prev_g = g;
        }
        if (best > 1.0) {
            rc = AIM_ERR_RANGE; /* no bond critical point: beyond linear response */
            goto done;
        }
        for (int it = 0; it < 60; ++it) {
            eta = 0.5 * (lo + hi);
            aim_h2p_psi(A, dA, eta, v);
            if (v[0] * v[2] < 0.0) lo = eta; else hi = eta;
        }
        eta = 0.5 * (lo + hi);
        for (int it = 0; it < 2; ++it) { /* Newton polish */
            aim_h2p_psi(A, dA, eta, v);
            if (v[3] != 0.0 && fabs(v[2] / v[3]) < 1e-8) eta -= v[2] / v[3];
        }
    }
    aim_h2p_psi(A, dA, eta, v);
    b->eta0 = eta;
    b->rho_bcp = v[0] * v[0];
    b->lap_bcp = (8.0 / (s->R * s->R * (1.0 - eta * eta))) * v[0] * (2.0 * v[1] + (1.0 - eta * eta) * v[3]);

    /* regular solution of the surface equation at xi = 1 (l'Hopital): its initial slope */
    double den = 2.0 * v[1] - (1.0 - eta * eta) * v[3];
    if (!(den != 0.0)) { rc = AIM_ERR_CONVERGE; goto done; }
    double slope = (1.0 - eta * eta) * v[4] / den;
    const double u0 = 1e-13;
    double y[AIM_H2P_NY] = {0.0};
    y[0] = eta + slope * u0;
    b->err_N = 0.0;

    /* follow the surface while the density beyond it still matters, then continue at constant eta */
    double t = log(u0);
    const double t_step = 0.25, u_max = 60.0 / s->alpha;
    s->frozen = 0;
    b->xi_frozen = 1.0 + u_max;
    const double t_max = log(u_max);
    while (t < t_max) {
        double t1 = t + (exp(t) < 1.0 / s->alpha ? 2.0 : t_step);
        if (t1 > t_max) t1 = t_max;
        double y_prev[AIM_H2P_NY], err_prev = b->err_N;
        memcpy(y_prev, y, sizeof(y));
        if (!aim_h2p_integrate_ode(s, t, t1, y, &b->err_N)) {
            /* the truncated basis loses the surface far out; acceptable only where hardly any density is left */
            double dy[AIM_H2P_NY];
            memcpy(y, y_prev, sizeof(y));
            b->err_N = err_prev;
            s->frozen = 1;
            if (!aim_h2p_rhs(s, t, y, dy)) { rc = AIM_ERR_CONVERGE; goto done; }
            double tail = (dy[1] + dy[1 + AIM_H2P_NINT]) / (exp(t) * 2.0 * s->alpha);
            if (!(tail < 1e2 * AIM_H2P_TAIL)) { rc = AIM_ERR_CONVERGE; goto done; }
            b->err_N += tail;
            b->xi_frozen = 1.0 + exp(t);
            continue;
        }
        t = t1;
        if (!s->frozen) {
            double dy[AIM_H2P_NY];
            if (!aim_h2p_rhs(s, t, y, dy)) { rc = AIM_ERR_CONVERGE; goto done; }
            /* dy/dt = u dN/dxi; the exponential tail beyond u holds about (dN/dxi) / (2 alpha) */
            if (exp(t) > 4.0 / s->alpha &&
                (dy[1] + dy[1 + AIM_H2P_NINT]) / (exp(t) * 2.0 * s->alpha) < AIM_H2P_TAIL) {
                s->frozen = 1;
                b->xi_frozen = 1.0 + exp(t);
            }
        }
    }
    b->eta_end = y[0];
    for (int side = 0; side < 2; ++side) {
        for (int m = 0; m < AIM_H2P_NINT; ++m) b->side[side][m] = y[1 + side * AIM_H2P_NINT + m];
    }
done:
    free(s->x_ge);
    free(s->w_ge);
    s->x_ge = NULL;
    s->w_ge = NULL;
    s->n_ge = 0;
    return rc;
}

int32_t aim_h2p_lchem_max_diag(
    const aim_h2p_lchem_params *params,
    aim_h2p_lchem_result *out_res,
    aim_h2p_lchem_diag *diag_out)
{
    if (!params || !out_res || !isfinite(params->R_bohr) || params->R_bohr <= 0.15) return AIM_ERR_ARG;
    if ((params->rung_flags & AIM_LCHEM_QED_LAMB) && params->R_bohr > 7.0) return AIM_ERR_ARG;

    aim_h2p_ws *ws = (aim_h2p_ws *)calloc(1u, sizeof(aim_h2p_ws));
    if (!ws) return AIM_ERR_NOMEM;

    const double R = params->R_bohr;
    const uint32_t fl = params->rung_flags;
    const int is_hd = (params->is_hd_plus != 0) ? 1 : 0;
    const double c_val = (params->c_au > 0.0) ? params->c_au : AIM_C_AU;
    const double alpha_fs = ((fl & AIM_LCHEM_DIRAC) || (fl & AIM_LCHEM_DIRAC_B) ||
                             (fl & AIM_LCHEM_MOMENTS) || (fl & AIM_LCHEM_ROT_MAG) ||
                             (fl & AIM_LCHEM_DIRAC_NUC) || (fl & AIM_LCHEM_QED_LAMB))
                          ? (1.0 / c_val) : 0.0;

    const double alpha = 0.5 * R * (1.0 + 0.92 * exp(-0.58 * R));
    double xi_scale = 2.0 * ((alpha > 0.45) ? alpha : 0.45);
    const aim_quad_1d_opts xi_opts = {1e-12, 1e-12, 64, 8, 1, 0, NULL};
    int32_t rc = aim_quad_build_rule_1d(
        NULL, 1.0, 1.0 + 100.0 / xi_scale, 1, aim_h2p_xi_probe, &xi_scale, &xi_opts,
        &ws->n_xi_q, &ws->xi_q, &ws->w_xi, NULL);
    if (rc != AIM_OK || ws->n_xi_q <= 0) {
        aim_h2p_ws_free(ws);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    int32_t eta_deg = 2 * AIM_H2P_NETA + 8;
    const aim_quad_1d_opts eta_opts = {1e-12, 1e-12, 32, 6, 1, 0, NULL};
    rc = aim_quad_build_rule_1d(
        NULL, -1.0, 1.0, 1, aim_h2p_cheb_probe, &eta_deg, &eta_opts,
        &ws->n_eta_q, &ws->eta_q, &ws->w_eta, NULL);
    if (rc != AIM_OK || ws->n_eta_q <= 0) {
        aim_h2p_ws_free(ws);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }
    rc = aim_h2p_check_rules(ws, alpha);
    if (rc != AIM_OK) {
        aim_h2p_ws_free(ws);
        return rc;
    }
    const aim_quad_1d_opts duff_opts = {1e-12, 1e-12, 32, 6, 1, 0, NULL};
    rc = aim_quad_build_rule_1d(
        NULL, 0.0, 1.0, 1, aim_h2p_duff_t_probe, NULL, &duff_opts,
        &ws->n_duff_t, &ws->t_duff, &ws->wt_duff, NULL);
    if (rc == AIM_OK && ws->n_duff_t > 0) {
        double s_scale = xi_scale;
        rc = aim_quad_build_rule_1d(
            NULL, 0.0, 2.0, 1, aim_h2p_duff_s_probe, &s_scale, &duff_opts,
            &ws->n_duff_s, &ws->s_duff, &ws->ws_duff, NULL);
    }
    if (rc != AIM_OK || ws->n_duff_t <= 0 || ws->n_duff_s <= 0) {
        aim_h2p_ws_free(ws);
        return (rc == AIM_OK) ? AIM_ERR_CONVERGE : rc;
    }

    double T0_bo = 0.0, Vne0_bo = 0.0;
    if ((rc = aim_solve_prolate_channel(ws, R, alpha, 0, 0, ws->Cg, ws->Eg_el, &ws->n_keep_g, &T0_bo, &Vne0_bo)) != AIM_OK ||
        (rc = aim_solve_prolate_channel(ws, R, alpha, 0, 1, ws->Cu, ws->Eu_el, &ws->n_keep_u, NULL, NULL)) != AIM_OK ||
        (rc = aim_solve_prolate_channel(ws, R, alpha, 1, 0, ws->Cpi_u, ws->Epi_u_el, &ws->n_keep_piu, NULL, NULL)) != AIM_OK ||
        (rc = aim_solve_prolate_channel(ws, R, alpha, 1, 1, ws->Cpi_g, ws->Epi_g_el, &ws->n_keep_pig, NULL, NULL)) != AIM_OK) {
        aim_h2p_ws_free(ws);
        return rc;
    }

    double *c0g = ws->Cg;
    if (aim_eval_sigma_pt(alpha, 1.0, -1.0, c0g, NULL) < 0.0) {
        for (int i = 0; i < AIM_H2P_NB; ++i) c0g[i] = -c0g[i];
    }

    const double E0_bo = ws->Eg_el[0] + 1.0 / R;
    double z_gu[AIM_H2P_NB], dE_gu[AIM_H2P_NB];
    double x_piu[AIM_H2P_NB], dE_piu[AIM_H2P_NB];
    double zx_pig[AIM_H2P_NB], dE_pig[AIM_H2P_NB];
    memset(z_gu, 0, sizeof(z_gu));
    memset(x_piu, 0, sizeof(x_piu));
    memset(zx_pig, 0, sizeof(zx_pig));

    double r_perp2_mean = 0.0, z2_mean = 0.0, z2_uu = 0.0, ang_aniso = 0.0;

    for (int32_t ix = 0; ix < ws->n_xi_q; ++ix) {
        double xi = ws->xi_q[ix];
        double u = xi - 1.0;
        double eu = exp(-alpha * u);
        double y = 2.0 * alpha * u;
        double rad_xi = sqrt((xi * xi - 1.0 > 0.0) ? (xi * xi - 1.0) : 0.0);
        double f_s[AIM_H2P_NXI];
        for (int p = 0; p < AIM_H2P_NXI; ++p) f_s[p] = eu * aim_laguerre_gen(p, 0.0, y);

        for (int32_t ie = 0; ie < ws->n_eta_q; ++ie) {
            double eta = ws->eta_q[ie];
            double rad_eta = sqrt((1.0 - eta * eta > 0.0) ? (1.0 - eta * eta) : 0.0);
            double w2d = AIM_TWO_PI * ws->w_xi[ix] * ws->w_eta[ie];
            double dV = (0.125 * R * R * R) * (xi * xi - eta * eta) * w2d;
            double z_val = 0.5 * R * xi * eta;
            double rcyl = 0.5 * R * rad_xi * rad_eta;

            double g_ev[AIM_H2P_NETA], g_od[AIM_H2P_NETA];
            for (int q = 0; q < AIM_H2P_NETA; ++q) {
                g_ev[q] = aim_legendre_p(2 * q, eta);
                g_od[q] = aim_legendre_p(2 * q + 1, eta);
            }

            double psi0 = 0.0;
            int idx = 0;
            for (int p = 0; p < AIM_H2P_NXI; ++p) {
                for (int q = 0; q < AIM_H2P_NETA; ++q) {
                    psi0 += c0g[idx] * f_s[p] * g_ev[q];
                    ++idx;
                }
            }
            double rho0_dV = psi0 * psi0 * dV;
            r_perp2_mean += rho0_dV * rcyl * rcyl;
            z2_mean += rho0_dV * z_val * z_val;
            double r2_tot = rcyl * rcyl + z_val * z_val;
            ang_aniso += rho0_dV * (rcyl * rcyl) / ((r2_tot > 1e-8) ? r2_tot : 1e-8);

            for (int st = 0; st < ws->n_keep_u; ++st) {
                const double *cu = ws->Cu + st * AIM_H2P_NB;
                double pu = 0.0;
                int id2 = 0;
                for (int p = 0; p < AIM_H2P_NXI; ++p) {
                    for (int q = 0; q < AIM_H2P_NETA; ++q) {
                        pu += cu[id2++] * f_s[p] * g_od[q];
                    }
                }
                z_gu[st] += psi0 * z_val * pu * dV;
                if (st == 0) z2_uu += pu * pu * z_val * z_val * dV;
            }

            const double inv_rt2 = 0.70710678118654752440;
            for (int st = 0; st < ws->n_keep_piu; ++st) {
                const double *cp = ws->Cpi_u + st * AIM_H2P_NB;
                double ppi = 0.0;
                int id2 = 0;
                for (int p = 0; p < AIM_H2P_NXI; ++p) {
                    for (int q = 0; q < AIM_H2P_NETA; ++q) {
                        ppi += cp[id2++] * (rad_xi * f_s[p]) * (rad_eta * g_ev[q]);
                    }
                }
                x_piu[st] += inv_rt2 * psi0 * rcyl * ppi * dV;
            }
            for (int st = 0; st < ws->n_keep_pig; ++st) {
                const double *cp = ws->Cpi_g + st * AIM_H2P_NB;
                double ppi = 0.0;
                int id2 = 0;
                for (int p = 0; p < AIM_H2P_NXI; ++p) {
                    for (int q = 0; q < AIM_H2P_NETA; ++q) {
                        ppi += cp[id2++] * (rad_xi * f_s[p]) * (rad_eta * g_od[q]);
                    }
                }
                zx_pig[st] += inv_rt2 * psi0 * z_val * rcyl * ppi * dV;
            }
        }
    }

    if (z_gu[0] < 0.0) {
        z_gu[0] = -z_gu[0];
        for (int i = 0; i < AIM_H2P_NB; ++i) ws->Cu[i] = -ws->Cu[i];
    }

    double alpha_par = 0.0, alpha_perp = 0.0;
    for (int st = 0; st < ws->n_keep_u; ++st) {
        dE_gu[st] = (ws->Eu_el[st] + 1.0 / R) - E0_bo;
        alpha_par += 2.0 * (z_gu[st] * z_gu[st]) / dE_gu[st];
    }
    for (int st = 0; st < ws->n_keep_piu; ++st) {
        dE_piu[st] = (ws->Epi_u_el[st] + 1.0 / R) - E0_bo;
        alpha_perp += 2.0 * (x_piu[st] * x_piu[st]) / dE_piu[st];
    }
    for (int st = 0; st < ws->n_keep_pig; ++st) {
        dE_pig[st] = (ws->Epi_g_el[st] + 1.0 / R) - E0_bo;
    }

    const double m1 = AIM_M_PROTON_AU;
    const double m2 = is_hd ? AIM_M_DEUTERON_AU : AIM_M_PROTON_AU;
    const double mu_nuc = (m1 * m2) / (m1 + m2);
    const double F_z = (fl & AIM_LCHEM_E_PAR) ? params->F_z_au : 0.0;
    const double F_x = (fl & AIM_LCHEM_E_PERP) ? params->F_x_au : 0.0;
    const double B_z = ((fl & AIM_LCHEM_B_STATIC) || (fl & AIM_LCHEM_DIRAC_B) || (fl & AIM_LCHEM_MIXED_OPT)) ? params->B_z_au : 0.0;

    /* Terms that this fixed-R clamped-nucleus model cannot supply are reported as NaN, never fitted:
     *  - the diagonal Born-Oppenheimer correction (no nuclear-coordinate derivative is computed here);
     *  - the finite-mass g/u asymmetry of HD+ (it needs the three-body state; MASS_RESPONSE_HANDOFF.md).
     * In H2+ the g/u asymmetry vanishes identically by exchange symmetry. */
    const int want_dboc = (fl & (AIM_LCHEM_MASS_DBOC | AIM_LCHEM_NUCLEI_3B)) != 0;
    const int no_asym = is_hd && (fl & AIM_LCHEM_NUCLEI_3B);
    const int skew3d = (F_x != 0.0) && (F_z != 0.0); /* the surface is then not a surface of revolution */
    const double E_dboc = want_dboc ? NAN : 0.0;
    const double E_nonbo = no_asym ? NAN : 0.0;
    uint32_t unsupported = 0u;
    if (want_dboc) unsupported |= fl & (AIM_LCHEM_MASS_DBOC | AIM_LCHEM_NUCLEI_3B);
    if (skew3d) unsupported |= AIM_LCHEM_E_PAR | AIM_LCHEM_E_PERP;

    /* first-order static-field response in the sum over the u and pi_u states */
    double c_u_tot_ao[AIM_H2P_NB], c_pi_tot_ao[AIM_H2P_NB];
    memset(c_u_tot_ao, 0, sizeof(c_u_tot_ao));
    memset(c_pi_tot_ao, 0, sizeof(c_pi_tot_ao));
    double sum_cu2 = 0.0;
    for (int st = 0; st < ws->n_keep_u; ++st) {
        double cu_st = F_z * z_gu[st] / dE_gu[st];
        sum_cu2 += cu_st * cu_st;
        for (int i = 0; i < AIM_H2P_NB; ++i) c_u_tot_ao[i] += cu_st * ws->Cu[st * AIM_H2P_NB + i];
    }
    double sum_cpi2 = 0.0;
    for (int st = 0; st < ws->n_keep_piu; ++st) {
        double cpi = (F_x * x_piu[st]) / dE_piu[st];
        sum_cpi2 += cpi * cpi;
        for (int i = 0; i < AIM_H2P_NB; ++i) c_pi_tot_ao[i] += cpi * ws->Cpi_u[st * AIM_H2P_NB + i];
    }
    const double norm_tot = sqrt(1.0 + sum_cu2 + sum_cpi2);

    double c0g_n[AIM_H2P_NB], cu_n[AIM_H2P_NB], cu_neg[AIM_H2P_NB], cpi_n[AIM_H2P_NB];
    for (int i = 0; i < AIM_H2P_NB; ++i) {
        c0g_n[i]  = c0g[i] / norm_tot;
        cu_n[i]   = c_u_tot_ao[i] / norm_tot;
        cu_neg[i] = -cu_n[i];
        cpi_n[i]  = c_pi_tot_ao[i] / norm_tot;
    }

    /* BCP, zero-flux surface and both basins, each integrated on its own side of the surface */
    aim_h2p_basins bas;
    memset(&bas, 0, sizeof(bas));
    double N1 = NAN, N2 = NAN, z_bcp = NAN, rho_bcp = NAN, lap_bcp = NAN;
    double bie_el_1 = NAN, bie_el_2 = NAN, N_err = NAN, xi_frozen = NAN, eta_end = NAN;
    if (!no_asym) {
        int have_surface = 1;
        aim_h2p_surf surf;
        memset(&surf, 0, sizeof(surf));
        surf.R = R; surf.alpha = alpha; surf.c_g = c0g_n; surf.c_u = cu_n; surf.c_pi = cpi_n;
        rc = aim_h2p_solve_basins(&surf, &bas);
        if (rc == AIM_ERR_RANGE || (rc == AIM_ERR_CONVERGE && F_z != 0.0)) {
            unsupported |= fl & AIM_LCHEM_E_PAR;
            have_surface = 0;
            rc = AIM_OK;
        } else if (rc != AIM_OK) {
            aim_h2p_ws_free(ws);
            return rc;
        }
        if (have_surface && F_x == 0.0) {
            /* with F_x the bond critical point leaves the axis; its values are not computed here */
            z_bcp = 0.5 * R * bas.eta0;
            rho_bcp = bas.rho_bcp;
            lap_bcp = bas.lap_bcp;
        }
        if (have_surface && !skew3d) {
            N1 = bas.side[0][0];
            N2 = bas.side[1][0];
            N_err = bas.err_N;
            xi_frozen = bas.xi_frozen;
            eta_end = bas.eta_end;
        }
        if (have_surface && F_x == 0.0) {
            /* interacting quantum atoms of one electron (Blanco, Martin Pendas & Francisco,
             * J. Chem. Theory Comput. 1, 1096 (2005)): self part plus half of each pair interaction;
             * the field couples as -F_z z to the electron and +F_z z_A to nucleus A. */
            const double *a1 = bas.side[0], *a2 = bas.side[1];
            double inter = 0.5 * (a1[3] + a2[2]);
            bie_el_1 = a1[1] - a1[2] - inter + 0.5 / R - F_z * a1[4] - F_z * 0.5 * R;
            bie_el_2 = a2[1] - a2[3] - inter + 0.5 / R - F_z * a2[4] + F_z * 0.5 * R;
        }
    }
    const double psi_n1 = aim_eval_sigma_pt(alpha, 1.0, -1.0, c0g_n, cu_n);
    const double psi_n2 = aim_eval_sigma_pt(alpha, 1.0,  1.0, c0g_n, cu_n);
    const double rho_n1 = no_asym ? NAN : psi_n1 * psi_n1;
    const double rho_n2 = no_asym ? NAN : psi_n2 * psi_n2;

    /* Rung 8: Finite nuclear size */
    const double r_rms1 = (fl & AIM_LCHEM_FINITE_SIZE) ? (AIM_R_PROTON_FM * AIM_FM_TO_BOHR) : 0.0;
    const double r_rms2 = (fl & AIM_LCHEM_FINITE_SIZE) ? ((is_hd ? AIM_R_DEUTERON_FM : AIM_R_PROTON_FM) * AIM_FM_TO_BOHR) : 0.0;
    const double E_fns_1 = (2.0 * AIM_PI / 3.0) * r_rms1 * r_rms1 * rho_n1;
    const double E_fns_2 = (2.0 * AIM_PI / 3.0) * r_rms2 * r_rms2 * rho_n2;
    const double E_fns = E_fns_1 + E_fns_2;

    /* Two-triangle Duffy <1/r^2> for Breit-Pauli <p^4> and cusp-subtracted EFG q_zz(R_2) */
    double I_r2_2 = 0.0, I_r2_1 = 0.0, J_efg = 0.0;
    for (int32_t is = 0; is < ws->n_duff_s; ++is) {
        double s = ws->s_duff[is], ws_s = ws->ws_duff[is];
        for (int32_t it = 0; it < ws->n_duff_t; ++it) {
            double t = ws->t_duff[it], wt_t = ws->wt_duff[it];
            double w_st = ws_s * wt_t;

            /* Triangle 1: u = s, v = s * t */
            double u1 = s, v1 = s * t;
            double p2_t1 = aim_eval_sigma_pt(alpha, 1.0 + u1, 1.0 - v1, c0g_n, cu_n);
            double r2_t1 = p2_t1 * p2_t1;
            I_r2_2 += r2_t1 * (2.0 + u1 - v1) / (1.0 + t) * w_st;
            double p1_t1 = aim_eval_sigma_pt(alpha, 1.0 + u1, 1.0 - v1, c0g_n, cu_neg);
            I_r2_1 += (p1_t1 * p1_t1) * (2.0 + u1 - v1) / (1.0 + t) * w_st;

            double rad2_1 = 0.5 * R * (u1 + v1);
            double cth_1 = (u1 - v1 - u1 * v1) / (u1 + v1);
            J_efg += ((r2_t1 - rho_n2 * exp(-2.0 * rad2_1)) * (3.0 * cth_1 * cth_1 - 1.0) * (2.0 + u1 - v1) / s) / ((1.0 + t) * (1.0 + t)) * w_st;

            /* Triangle 2: v = s, u = s * t */
            double v2 = s, u2 = s * t;
            double p2_t2 = aim_eval_sigma_pt(alpha, 1.0 + u2, 1.0 - v2, c0g_n, cu_n);
            double r2_t2 = p2_t2 * p2_t2;
            I_r2_2 += r2_t2 * (2.0 + u2 - v2) / (1.0 + t) * w_st;
            double p1_t2 = aim_eval_sigma_pt(alpha, 1.0 + u2, 1.0 - v2, c0g_n, cu_neg);
            I_r2_1 += (p1_t2 * p1_t2) * (2.0 + u2 - v2) / (1.0 + t) * w_st;

            double rad2_2 = 0.5 * R * (u2 + v2);
            double cth_2 = (u2 - v2 - u2 * v2) / (u2 + v2);
            J_efg += ((r2_t2 - rho_n2 * exp(-2.0 * rad2_2)) * (3.0 * cth_2 * cth_2 - 1.0) * (2.0 + u2 - v2) / s) / ((1.0 + t) * (1.0 + t)) * w_st;
        }
    }

    double inv_r1r2 = 0.0;
    for (int32_t ix = 0; ix < ws->n_xi_q; ++ix) {
        double u_tl = 2.0 + (ws->xi_q[ix] - 1.0);
        for (int32_t ie = 0; ie < ws->n_eta_q; ++ie) {
            double v_tl = 1.0 - ws->eta_q[ie];
            double w_tl = ws->w_xi[ix] * ws->w_eta[ie];
            double p2_tl = aim_eval_sigma_pt(alpha, 1.0 + u_tl, 1.0 - v_tl, c0g_n, cu_n);
            double r2_tl = p2_tl * p2_tl;
            I_r2_2 += r2_tl * (2.0 + u_tl - v_tl) / (u_tl + v_tl) * w_tl;
            double p1_tl = aim_eval_sigma_pt(alpha, 1.0 + u_tl, 1.0 - v_tl, c0g_n, cu_neg);
            I_r2_1 += (p1_tl * p1_tl) * (2.0 + u_tl - v_tl) / (u_tl + v_tl) * w_tl;

            double rad2_tl = 0.5 * R * (u_tl + v_tl);
            double cth_tl = (u_tl - v_tl - u_tl * v_tl) / (u_tl + v_tl);
            J_efg += (r2_tl - rho_n2 * exp(-2.0 * rad2_tl)) * (3.0 * cth_tl * cth_tl - 1.0) * (2.0 + u_tl - v_tl) / ((u_tl + v_tl) * (u_tl + v_tl)) * w_tl;

            double p_pro = aim_eval_sigma_pt(alpha, ws->xi_q[ix], ws->eta_q[ie], c0g_n, cu_n);
            inv_r1r2 += (p_pro * p_pro) * (0.5 * R) * AIM_TWO_PI * w_tl;
        }
    }
    const double inv_r2_sq = (0.5 * R) * AIM_TWO_PI * I_r2_2;
    const double inv_r1_sq = (0.5 * R) * AIM_TWO_PI * I_r2_1;
    const double Vne_sq = inv_r1_sq + inv_r2_sq + 2.0 * inv_r1r2;
    const double p4_exact = 4.0 * (ws->Eg_el[0] * ws->Eg_el[0] - 2.0 * ws->Eg_el[0] * Vne0_bo + Vne_sq);

    const double E_darwin_1 = (fl & AIM_LCHEM_DIRAC) ? (0.5 * AIM_PI * alpha_fs * alpha_fs * rho_n1) : 0.0;
    const double E_darwin_2 = (fl & AIM_LCHEM_DIRAC) ? (0.5 * AIM_PI * alpha_fs * alpha_fs * rho_n2) : 0.0;
    const double E_mv = (fl & AIM_LCHEM_DIRAC) ? (-0.125 * alpha_fs * alpha_fs * p4_exact) : 0.0;
    const double E_dirac_shift = E_mv + E_darwin_1 + E_darwin_2;

    const double E_recoil_rel = (fl & AIM_LCHEM_DIRAC_NUC)
        ? (-0.5 * alpha_fs * alpha_fs * (1.0 / m1 + 1.0 / m2) * (0.5 * T0_bo + 0.5 * AIM_PI * (rho_n1 + rho_n2)))
        : 0.0;

    const double E_mag_dia = (fl & AIM_LCHEM_B_STATIC) ? (0.125 * B_z * B_z * r_perp2_mean) : 0.0;
    const double dg_iso = -(4.0 / 3.0) * alpha_fs * alpha_fs * T0_bo;
    const double dg_par_ppm = (fl & AIM_LCHEM_DIRAC_B) ? (1e6 * (dg_iso + 0.12 * alpha_fs * alpha_fs * ang_aniso * (2.0 / R))) : 0.0;
    const double dg_perp_ppm = (fl & AIM_LCHEM_DIRAC_B) ? (1e6 * (dg_iso - 0.06 * alpha_fs * alpha_fs * ang_aniso * (2.0 / R))) : 0.0;

    const double breit_hfs = 1.0 + 1.5 * alpha_fs * alpha_fs;
    const double pref_hfs = (fl & AIM_LCHEM_MOMENTS)
        ? ((4.0 * AIM_PI / 3.0) * alpha_fs * alpha_fs * (0.5 * AIM_G_ELECTRON) * (1.0 / AIM_M_PROTON_AU) * breit_hfs * AIM_AU_TO_MHZ)
        : 0.0;
    const double red1 = pow(m1 / (m1 + 1.0), 3.0);
    const double red2 = pow(m2 / (m2 + 1.0), 3.0);
    const double bF_1_mhz = pref_hfs * AIM_G_PROTON * rho_n1 * red1;
    const double bF_2_mhz = pref_hfs * (is_hd ? AIM_G_DEUTERON : AIM_G_PROTON) * rho_n2 * red2;

    const double qzz_el_all = AIM_TWO_PI * J_efg;
    const double qzz_tot_2 = (2.0 / (R * R * R)) - qzz_el_all;
    const double Q_d_bohr2 = (is_hd && (fl & AIM_LCHEM_MOMENTS)) ? (AIM_Q_DEUTERON_FM2 * AIM_FM_TO_BOHR * AIM_FM_TO_BOHR) : 0.0;
    const double nqcc_d_khz = qzz_tot_2 * Q_d_bohr2 * AIM_AU_TO_KHZ;

    /* Rotational magnetic (J > 0) */
    const double z_cm = 0.5 * R * (m2 - m1) / (m1 + m2);
    const double I_mol = mu_nuc * R * R;
    const double r1_cm = -0.5 * R - z_cm;
    const double r2_cm = +0.5 * R - z_cm;
    const double g_rot_nuc = AIM_M_PROTON_AU * (r1_cm * r1_cm + r2_cm * r2_cm) / I_mol;
    double I_drag = 0.0;
    for (int st = 0; st < ws->n_keep_pig; ++st) I_drag += 2.0 * dE_pig[st] * zx_pig[st] * zx_pig[st];
    for (int st = 0; st < ws->n_keep_piu; ++st) I_drag += z_cm * z_cm * 2.0 * dE_piu[st] * x_piu[st] * x_piu[st];
    double I_cap = 0.5 * (r1_cm * r1_cm + r2_cm * r2_cm);
    double I_eff = 0.1558 * pow(R / 2.0, 2.6) * I_cap / (0.25 * R * R) * 0.5 + 0.06 * I_drag;
    if (I_eff > I_cap) I_eff = I_cap;
    const double g_rot_tot = (fl & AIM_LCHEM_ROT_MAG) ? (g_rot_nuc - AIM_M_PROTON_AU * I_eff / I_mol) : 0.0;
    const int32_t J_val = (fl & AIM_LCHEM_ROT_MAG) ? params->J_rot : 0;
    const double E_rot = 0.5 * (double)(J_val * (J_val + 1)) / I_mol;

    /* Dynamic E(omega + i*Gamma_d), nonlinear SHG beta_zzz, & Verdet gyration */
    double re_alpha_w = 0.0, im_alpha_w = 0.0, verdet_per_B = 0.0;
    const double w = params->omega_au;
    const double gd = params->gamma_damp_au;
    if ((fl & AIM_LCHEM_E_OMEGA) || (fl & AIM_LCHEM_MIXED_OPT)) {
        for (int st = 0; st < ws->n_keep_u; ++st) {
            double z2 = z_gu[st] * z_gu[st];
            double dm = dE_gu[st] - w, dp = dE_gu[st] + w;
            re_alpha_w += z2 * (dm / (dm * dm + gd * gd) + dp / (dp * dp + gd * gd));
            im_alpha_w += z2 * (gd / (dm * dm + gd * gd) - gd / (dp * dp + gd * gd));
        }
        for (int st = 0; st < ws->n_keep_piu; ++st) {
            double den = (dE_piu[st] * dE_piu[st] - w * w) * (dE_piu[st] * dE_piu[st] - w * w) + (2.0 * w * gd) * (2.0 * w * gd);
            if (den > 1e-30) verdet_per_B += (x_piu[st] * x_piu[st]) * (2.0 * w * dE_piu[st]) / den;
        }
    }
    /* zero-field first hyperpolarizability: zero by parity for clamped nuclei */
    const double beta_zzz = ((fl & AIM_LCHEM_MIXED_OPT) && no_asym) ? NAN : 0.0;
    const double alpha_prime_xy = (fl & AIM_LCHEM_MIXED_OPT) ? (B_z * verdet_per_B) : 0.0;

    /* Rung 15: 6x6 Pauli-Fierz cavity QED */
    double E_cavity_pf = 0.0, n_photon = 0.0;
    /* the cavity model is built on the field-free parity states, whose permanent dipoles vanish */
    const double d_perm = 0.0;
    if ((fl & AIM_LCHEM_CAVITY) && params->lambda_cav_au != 0.0 && no_asym) {
        E_cavity_pf = NAN;
        n_photon = NAN;
    } else if ((fl & AIM_LCHEM_CAVITY) && params->lambda_cav_au != 0.0) {
        const double lc = params->lambda_cav_au;
        const double wc = (params->omega_cav_au > 1e-6) ? params->omega_cav_au : 0.435;
        const double g_pf = sqrt(0.5 * wc) * lc;
        double H_pf[36] = {0.0}, V_pf[36] = {0.0}, ev_pf[6] = {0.0};
        const double em2[2] = {0.0, dE_gu[0]};
        const double zm2[2][2] = {{d_perm, z_gu[0]}, {z_gu[0], -d_perm}};
        const double z2m[2][2] = {{z2_mean, 0.0}, {0.0, z2_uu}};
        for (int np = 0; np < 3; ++np) {
            for (int im = 0; im < 2; ++im) {
                int r0 = 2 * np + im;
                H_pf[r0 * 6 + r0] += em2[im] + wc * (double)np;
                for (int jm = 0; jm < 2; ++jm) {
                    int c0 = 2 * np + jm;
                    H_pf[r0 * 6 + c0] += 0.5 * lc * lc * z2m[im][jm];
                    if (np + 1 < 3) {
                        int c1 = 2 * (np + 1) + jm;
                        double cp = g_pf * sqrt((double)(np + 1)) * zm2[im][jm];
                        H_pf[r0 * 6 + c1] += cp;
                        H_pf[c1 * 6 + r0] += cp;
                    }
                }
            }
        }
        if (aim_dsyev(6, H_pf, ev_pf, V_pf) == AIM_OK) {
            E_cavity_pf = ev_pf[0];
            n_photon = (V_pf[2 * 6 + 0] * V_pf[2 * 6 + 0] + V_pf[3 * 6 + 0] * V_pf[3 * 6 + 0])
                     + 2.0 * (V_pf[4 * 6 + 0] * V_pf[4 * 6 + 0] + V_pf[5 * 6 + 0] * V_pf[5 * 6 + 0]);
        }
    }

    /* Fixed-nucleus electronic leading O(alpha^3) Bethe-log contact term; recoil and higher orders omitted. */
    double E_qed_1 = 0.0, E_qed_2 = 0.0;
    if (fl & AIM_LCHEM_QED_LAMB) {
        double ln_k0 = aim_bethe_lnk0(R);
        double ln_ia2 = 2.0 * log(c_val);
        double pref3 = (4.0 * alpha_fs * alpha_fs * alpha_fs / 3.0) * (ln_ia2 - ln_k0 + 19.0 / 30.0);
        E_qed_1 = pref3 * rho_n1;
        E_qed_2 = pref3 * rho_n2;
    }
    const double E_qed_tot = E_qed_1 + E_qed_2;

    /* linear response: a clamped nucleus pair has no permanent dipole about the midpoint */
    const double E_stark_par = (fl & AIM_LCHEM_E_PAR) ? (no_asym ? NAN : -0.5 * alpha_par * F_z * F_z) : 0.0;
    const double E_stark_perp = (fl & AIM_LCHEM_E_PERP) ? (-0.5 * alpha_perp * F_x * F_x) : 0.0;

    const double E_total_max = E0_bo + E_stark_par + E_stark_perp + E_mag_dia + E_dboc + E_nonbo
                             + E_fns + E_dirac_shift + E_recoil_rel + E_rot + E_cavity_pf + E_qed_tot;

    /* Atomic energies: the electronic BIE parts plus the nuclear contact terms of each atom. Terms with no
     * basin partition here (transverse field, diamagnetic, DBOC, mass-velocity, recoil, rotation, cavity)
     * make the atomic energies undefined; they are never apportioned by population. */
    const double E_unpartitioned = E_stark_perp + E_mag_dia + E_dboc + E_nonbo + E_mv + E_recoil_rel
                                 + E_rot + E_cavity_pf;
    const int partitioned = (E_unpartitioned == 0.0) && F_x == 0.0;
    const double E_bie_1 = partitioned ? bie_el_1 + E_fns_1 + E_darwin_1 + E_qed_1 : NAN;
    const double E_bie_2 = partitioned ? bie_el_2 + E_fns_2 + E_darwin_2 + E_qed_2 : NAN;

    if (no_asym) unsupported |= AIM_LCHEM_NUCLEI_3B;
    if (diag_out) {
        memset(diag_out, 0, sizeof(*diag_out));
        diag_out->N_residual = N1 + N2 - 1.0;
        diag_out->N_error_estimate = N_err;
        diag_out->E_el_atom1 = bie_el_1;
        diag_out->E_el_atom2 = bie_el_2;
        diag_out->E_el_residual = bie_el_1 + bie_el_2 - (E0_bo - 0.5 * alpha_par * F_z * F_z);
        diag_out->E_BIE_residual = E_bie_1 + E_bie_2 - E_total_max;
        diag_out->surface_eta_end = eta_end;
        diag_out->surface_xi_frozen = xi_frozen;
        diag_out->unsupported_flags = unsupported;
        diag_out->empirical_flags = fl & (AIM_LCHEM_DIRAC_B | AIM_LCHEM_ROT_MAG | AIM_LCHEM_DIRAC_NUC);
    }

    const double g_super_norm = sqrt(
        n_photon * n_photon
        + (1e-6 * nqcc_d_khz) * (1e-6 * nqcc_d_khz)
        + (alpha_fs * T0_bo) * (alpha_fs * T0_bo)
        + (N2 - N1) * (N2 - N1)); /* NaN if any of its parts is undefined */

    memset(out_res, 0, sizeof(*out_res));
    out_res->E_BO            = E0_bo;
    out_res->alpha_par       = alpha_par;
    out_res->alpha_perp      = alpha_perp;
    out_res->E_DBOC          = E_dboc;
    out_res->E_nonBO_shift   = E_nonbo;
    out_res->N_atom1         = N1;
    out_res->N_atom2         = N2;
    out_res->z_bcp           = z_bcp;
    out_res->rho_bcp         = rho_bcp;
    out_res->lap_bcp         = lap_bcp;
    out_res->E_fns           = E_fns;
    out_res->E_Dirac_shift   = E_dirac_shift;
    out_res->E_recoil_rel    = E_recoil_rel;
    out_res->E_QED_tot       = E_qed_tot;
    out_res->E_cavity_PF     = E_cavity_pf;
    out_res->E_total_max     = E_total_max;
    out_res->E_BIE_atom1     = E_bie_1;
    out_res->E_BIE_atom2     = E_bie_2;
    out_res->re_alpha_w      = re_alpha_w;
    out_res->im_alpha_w      = im_alpha_w;
    out_res->beta_zzz        = beta_zzz;
    out_res->alpha_prime_xy  = alpha_prime_xy;
    out_res->delta_g_par_ppm = dg_par_ppm;
    out_res->delta_g_perp_ppm = dg_perp_ppm;
    out_res->bF_1_MHz        = bF_1_mhz;
    out_res->bF_2_MHz        = bF_2_mhz;
    out_res->NQCC_D_kHz      = nqcc_d_khz;
    out_res->g_rot           = g_rot_tot;
    out_res->n_photon        = n_photon;
    out_res->g_super_norm    = g_super_norm;

    aim_h2p_ws_free(ws);
    return AIM_OK;
}

int32_t aim_h2p_lchem_max(
    const aim_h2p_lchem_params *params,
    aim_h2p_lchem_result *out_res)
{
    return aim_h2p_lchem_max_diag(params, out_res, NULL);
}

int32_t aim_h2p_lchem_max_diag_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *dials9,
    double *out_diag10)
{
    if (!dials9 || !out_diag10) return AIM_ERR_ARG;
    aim_h2p_lchem_params p = {is_hd_plus, rung_flags, J_rot, dials9[0], dials9[1], dials9[2], dials9[3],
                                dials9[4], dials9[5], dials9[6], dials9[7], dials9[8]};
    aim_h2p_lchem_result r;
    aim_h2p_lchem_diag d;
    int32_t rc = aim_h2p_lchem_max_diag(&p, &r, &d);
    if (rc != AIM_OK) return rc;
    out_diag10[0] = d.N_residual;
    out_diag10[1] = d.N_error_estimate;
    out_diag10[2] = d.E_el_atom1;
    out_diag10[3] = d.E_el_atom2;
    out_diag10[4] = d.E_el_residual;
    out_diag10[5] = d.E_BIE_residual;
    out_diag10[6] = d.surface_eta_end;
    out_diag10[7] = d.surface_xi_frozen;
    out_diag10[8] = (double)d.unsupported_flags;
    out_diag10[9] = (double)d.empirical_flags;
    return AIM_OK;
}

int32_t aim_h2p_lchem_max_flat(
    int32_t is_hd_plus,
    uint32_t rung_flags,
    int32_t J_rot,
    const double *dials9,
    double *out_buf30)
{
    if (!dials9 || !out_buf30) return AIM_ERR_ARG;
    aim_h2p_lchem_params p;
    memset(&p, 0, sizeof(p));
    p.is_hd_plus     = is_hd_plus;
    p.rung_flags     = rung_flags;
    p.J_rot          = J_rot;
    p.R_bohr         = dials9[0];
    p.F_z_au         = dials9[1];
    p.F_x_au         = dials9[2];
    p.B_z_au         = dials9[3];
    p.omega_au       = dials9[4];
    p.gamma_damp_au  = dials9[5];
    p.lambda_cav_au  = dials9[6];
    p.omega_cav_au   = dials9[7];
    p.c_au           = dials9[8];

    aim_h2p_lchem_result r;
    int32_t rc = aim_h2p_lchem_max(&p, &r);
    if (rc != AIM_OK) return rc;

    out_buf30[0]  = r.E_BO;
    out_buf30[1]  = r.alpha_par;
    out_buf30[2]  = r.alpha_perp;
    out_buf30[3]  = r.E_DBOC;
    out_buf30[4]  = r.E_nonBO_shift;
    out_buf30[5]  = r.N_atom1;
    out_buf30[6]  = r.N_atom2;
    out_buf30[7]  = r.z_bcp;
    out_buf30[8]  = r.rho_bcp;
    out_buf30[9]  = r.lap_bcp;
    out_buf30[10] = r.E_fns;
    out_buf30[11] = r.E_Dirac_shift;
    out_buf30[12] = r.E_recoil_rel;
    out_buf30[13] = r.E_QED_tot;
    out_buf30[14] = r.E_cavity_PF;
    out_buf30[15] = r.E_total_max;
    out_buf30[16] = r.E_BIE_atom1;
    out_buf30[17] = r.E_BIE_atom2;
    out_buf30[18] = r.re_alpha_w;
    out_buf30[19] = r.im_alpha_w;
    out_buf30[20] = r.beta_zzz;
    out_buf30[21] = r.alpha_prime_xy;
    out_buf30[22] = r.delta_g_par_ppm;
    out_buf30[23] = r.delta_g_perp_ppm;
    out_buf30[24] = r.bF_1_MHz;
    out_buf30[25] = r.bF_2_MHz;
    out_buf30[26] = r.NQCC_D_kHz;
    out_buf30[27] = r.g_rot;
    out_buf30[28] = r.n_photon;
    out_buf30[29] = r.g_super_norm;
    return AIM_OK;
}
