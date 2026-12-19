/*
 * aim_spin_coupling.c — Nuclear Isotope Table, Spin-Pure EPR Hyperfine (HSF & 4c),
 *                       Ramsey NMR Indirect Spin-Spin Coupling (J_AB / K_AB),
 *                       and Full-Hilbert-Space Nuclear-Spin AB / ABX Spectra
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/observables.h"
#include "aim/ints.h"
#include "aim/topology.h"
#include "aim/jet.h"
#include "aim/wfn.h"

#include <ctype.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* -------------------------------------------------------------------------
 * 1. Physical Constants (CODATA-2018) & Nuclear Isotope Lookup
 * ------------------------------------------------------------------------- */

#define AIM_SC_GE                  2.00231930436256
#define AIM_SC_MP_ME               1836.15267343
#define AIM_SC_MU_N_OVER_H_MHZ_T   7.6225932291
#define AIM_SC_EH_OVER_H_MHZ       6.579683920502e9
#define AIM_SC_EH_J                4.3597447222071e-18
#define AIM_SC_MU_B_JT             9.2740100783e-24
#define AIM_SC_MU_N_JT             5.0507837461e-27
#define AIM_SC_H_JS                6.62607015e-34
#define AIM_SC_A0_M                5.29177210903e-11
#define AIM_SC_PI                  3.14159265358979323846
#define AIM_SC_TWO_PI              6.28318530717958647692

typedef struct aim_sc_iso_entry {
    int32_t atomic_number;
    int32_t mass_number;
    int32_t two_spin_I;
    int32_t is_default;
    double  g_nuclear;
    const char *symbol;
} aim_sc_iso_entry;

/* Default NMR/EPR-active isotope (is_default=1) appears for each element; explicit
 * spin-0 or alternative mass numbers can still be requested by mass_number_opt. */
static const aim_sc_iso_entry aim_sc_isotopes[] = {
    { 1,   1,  1, 1,  5.5856946893, "H"  },
    { 1,   2,  2, 0,  0.8574382338, "D"  },
    { 1,   3,  1, 0,  5.9579937,    "T"  },
    { 2,   3,  1, 1, -4.255250615,  "He" },
    { 2,   4,  0, 0,  0.0,          "He" },
    { 3,   6,  2, 0,  0.8220473,    "Li" },
    { 3,   7,  3, 1,  2.170951,     "Li" },
    { 4,   9,  3, 1, -0.7850,       "Be" },
    { 5,  10,  6, 0,  0.600215,     "B"  },
    { 5,  11,  3, 1,  1.792433,     "B"  },
    { 6,  12,  0, 0,  0.0,          "C"  },
    { 6,  13,  1, 1,  1.4048236,    "C"  },
    { 7,  14,  2, 1,  0.40376100,   "N"  },
    { 7,  15,  1, 0, -0.56637768,   "N"  },
    { 8,  16,  0, 0,  0.0,          "O"  },
    { 8,  17,  5, 1, -0.757516,     "O"  },
    { 8,  18,  0, 0,  0.0,          "O"  },
    { 9,  19,  1, 1,  5.257736,     "F"  },
    {10,  20,  0, 0,  0.0,          "Ne" },
    {10,  21,  3, 1, -0.44120,      "Ne" },
    {11,  23,  3, 1,  1.47840,      "Na" },
    {12,  25,  5, 1, -0.34218,      "Mg" },
    {13,  27,  5, 1,  1.45660,      "Al" },
    {14,  28,  0, 0,  0.0,          "Si" },
    {14,  29,  1, 1, -1.1106,       "Si" },
    {15,  31,  1, 1,  2.26320,      "P"  },
    {16,  32,  0, 0,  0.0,          "S"  },
    {16,  33,  3, 1,  0.42921,      "S"  },
    {17,  35,  3, 1,  0.547916,     "Cl" },
    {17,  37,  3, 0,  0.456082,     "Cl" },
    {18,  40,  0, 1,  0.0,          "Ar" },
    {19,  39,  3, 1,  0.26099,      "K"  },
    {20,  40,  0, 0,  0.0,          "Ca" },
    {20,  43,  7, 1, -0.37647,      "Ca" },
    {21,  45,  7, 1,  1.3590,       "Sc" },
    {22,  47,  5, 1, -0.31539,      "Ti" },
    {22,  49,  7, 0, -0.31548,      "Ti" },
    {23,  51,  7, 1,  1.47106,      "V"  },
    {24,  53,  3, 1, -0.31636,      "Cr" },
    {25,  55,  5, 1,  1.3875,       "Mn" },
    {26,  56,  0, 0,  0.0,          "Fe" },
    {26,  57,  1, 1,  0.18125,      "Fe" },
    {27,  59,  7, 1,  1.3220,       "Co" },
    {28,  61,  3, 1, -0.50001,      "Ni" },
    {29,  63,  3, 1,  1.4822,       "Cu" },
    {29,  65,  3, 0,  1.5878,       "Cu" },
    {30,  67,  5, 1,  0.35019,      "Zn" },
    {31,  71,  3, 1,  1.70818,      "Ga" },
    {32,  73,  9, 1, -0.19544,      "Ge" },
    {33,  75,  3, 1,  0.95965,      "As" },
    {34,  77,  1, 1,  1.07008,      "Se" },
    {35,  79,  3, 1,  1.40427,      "Br" },
    {35,  81,  3, 0,  1.51371,      "Br" },
    {36,  83,  9, 1, -0.21570,      "Kr" },
    {37,  87,  3, 1,  1.8342,       "Rb" },
    {38,  87,  9, 1, -0.24293,      "Sr" },
    {39,  89,  1, 1, -0.27484,      "Y"  },
    {42,  95,  5, 1, -0.3657,       "Mo" },
    {43,  99,  9, 1,  1.2632,       "Tc" },
    {44,  99,  5, 1, -0.2565,       "Ru" },
    {45, 103,  1, 1, -0.1768,       "Rh" },
    {46, 105,  5, 1, -0.256,        "Pd" },
    {47, 107,  1, 1, -0.2271,       "Ag" },
    {47, 109,  1, 0, -0.2617,       "Ag" },
    {48, 113,  1, 1, -1.2446,       "Cd" },
    {49, 115,  9, 1,  1.2313,       "In" },
    {50, 119,  1, 1, -2.09456,      "Sn" },
    {51, 121,  5, 1,  1.3454,       "Sb" },
    {52, 125,  1, 1, -1.7770,       "Te" },
    {53, 127,  5, 1,  1.1253,       "I"  },
    {54, 129,  1, 1, -1.55595,      "Xe" },
    {54, 131,  3, 0,  0.46124,      "Xe" },
    {55, 133,  7, 1,  0.73772,      "Cs" },
    {56, 137,  3, 1,  0.6251,       "Ba" },
    {57, 139,  7, 1,  0.7952,       "La" },
    {74, 183,  1, 1,  0.23557,      "W"  },
    {78, 195,  1, 1,  1.2190,       "Pt" },
    {79, 197,  3, 1,  0.09717,      "Au" },
    {80, 199,  1, 1,  1.01177,      "Hg" },
    {81, 205,  1, 1,  3.27643,      "Tl" },
    {82, 207,  1, 1,  1.1852,       "Pb" },
    {83, 209,  9, 1,  0.9135,       "Bi" },
    {92, 235,  7, 1, -0.109,        "U"  }
};

static double aim_sc_lambda_si_1e19(void)
{
    double u = 1e-7 / (AIM_SC_A0_M * AIM_SC_A0_M * AIM_SC_A0_M);
    double val = (u * u * AIM_SC_MU_B_JT * AIM_SC_MU_B_JT) / AIM_SC_EH_J;
    return val * 1e-19;
}

static double aim_sc_j_per_k19(double g_a, double g_b)
{
    double c = (AIM_SC_MU_N_JT * AIM_SC_MU_N_JT / AIM_SC_H_JS) * 1e19;
    return c * g_a * g_b;
}

static double aim_sc_eff_z_for_so(double z)
{
    int iz = (int)llround(z);
    if (iz <= 2) return z;
    if (iz <= 10) return (0.3 + 0.05 * (double)iz) * z;
    if (iz <= 18) return (0.45 + 0.015 * (double)iz) * z;
    return 0.72 * z;
}

int32_t aim_nuclear_isotope_lookup(
    int32_t atomic_number, int32_t mass_number_opt, aim_nuclear_isotope_info *info_out)
{
    if (!info_out || atomic_number <= 0 || atomic_number > 118) return AIM_ERR_ARG;
    size_t n_tab = sizeof(aim_sc_isotopes) / sizeof(aim_sc_isotopes[0]);
    const aim_sc_iso_entry *hit = NULL;
    for (size_t i = 0; i < n_tab; ++i) {
        if (aim_sc_isotopes[i].atomic_number != atomic_number) continue;
        if (mass_number_opt > 0) {
            if (aim_sc_isotopes[i].mass_number == mass_number_opt) { hit = &aim_sc_isotopes[i]; break; }
        } else {
            if (aim_sc_isotopes[i].is_default) { hit = &aim_sc_isotopes[i]; break; }
            if (!hit) hit = &aim_sc_isotopes[i];
        }
    }
    if (!hit) return AIM_ERR_UNSUPPORTED;
    memset(info_out, 0, sizeof(*info_out));
    info_out->atomic_number = hit->atomic_number;
    info_out->mass_number = hit->mass_number;
    info_out->two_spin_I = hit->two_spin_I;
    info_out->spin_I = 0.5 * (double)hit->two_spin_I;
    info_out->g_nuclear = hit->g_nuclear;
    info_out->gamma_mhz_per_t = hit->g_nuclear * AIM_SC_MU_N_OVER_H_MHZ_T;
    snprintf(info_out->symbol, sizeof(info_out->symbol), "%d%s",
             (int)hit->mass_number, hit->symbol);
    return AIM_OK;
}

/* -------------------------------------------------------------------------
 * 2. Analytical 1e McMurchie-Davidson Hyperfine Integrals (FC, SD, PSO)
 * ------------------------------------------------------------------------- */

static int32_t aim_sc_max_prim_l(const aim_wfn *wfn)
{
    int32_t max_l = 0;
    if (!wfn || !wfn->ao_term_off || !wfn->terms) return -1;
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    for (int32_t i = 0; i < n_terms; ++i) {
        int l = wfn->terms[i].exp_xyz[0] + wfn->terms[i].exp_xyz[1] + wfn->terms[i].exp_xyz[2];
        if (l > max_l) max_l = l;
    }
    return max_l;
}

/* Evaluate at one center C_pos[3]:
 *   fc_out    [nn]     symmetric: chi_mu(C) * chi_nu(C)
 *   sd_out6   [6*nn]   symmetric: <mu | (3 r_Ca r_Cb - r_C^2 d_ab) / r_C^5 | nu>
 *                      components: {0:xx, 1:xy, 2:xz, 3:yy, 4:yz, 5:zz}
 *   pso_out3  [3*nn]   skew-symm: <mu | (r_C x nabla)_k / r_C^3 | nu>  (k = x,y,z) */
static int32_t aim_sc_int1e_hyperfine_nucleus(
    const aim_wfn *wfn, const double C_pos[3],
    double *fc_out, double *sd_out6, double *pso_out3)
{
    if (!wfn || !C_pos || wfn->nao <= 0 || !wfn->ao_term_off || !wfn->terms) return AIM_ERR_ARG;
    int32_t nao = wfn->nao;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    size_t nn = (size_t)nao * (size_t)nao;

    if (fc_out) {
        double *ao = (double *)malloc((size_t)nao * sizeof(double));
        if (!ao) return AIM_ERR_NOMEM;
        int32_t rc = aim_eval_ao_jet(wfn, C_pos, 0, ao);
        if (rc == AIM_OK) {
            memset(fc_out, 0, nn * sizeof(double));
            rc = aim_dger(nao, nao, 1.0, ao, ao, fc_out, nao);
        }
        free(ao);
        if (rc != AIM_OK) return rc;
    }

    if (!sd_out6 && !pso_out3) return AIM_OK;

    int32_t max_l = aim_sc_max_prim_l(wfn);
    if (max_l < 0 || 2 * max_l + 2 > AIM_MAX_LPAIR + 1) return AIM_ERR_RANGE;
    int la_cap = max_l;
    int lb_cap = max_l + (pso_out3 ? 1 : 0);
    int nt = la_cap + lb_cap + 2;
    size_t e_stride = (size_t)(la_cap + 1) * (size_t)(lb_cap + 1) * (size_t)nt;
    int L_max_top = 2 * max_l + 2;
    int n_r0 = aim_tuv_idx(L_max_top + 1, 0, 0);
    int t_max = 2 * max_l + 1;

    double *E_buf = (double *)malloc(3u * e_stride * sizeof(double));
    double *R0 = (double *)malloc((size_t)n_r0 * sizeof(double));
    double *dE = pso_out3 ? (double *)malloc(3u * (size_t)(t_max + 1) * sizeof(double)) : NULL;
    if (!E_buf || !R0 || (pso_out3 && !dE)) {
        free(E_buf); free(R0); free(dE);
        return AIM_ERR_NOMEM;
    }

    if (sd_out6) memset(sd_out6, 0, 6u * nn * sizeof(double));
    if (pso_out3) memset(pso_out3, 0, 3u * nn * sizeof(double));

    for (int32_t mu = 0; mu < nao; ++mu) {
        int32_t nu_start = sd_out6 ? mu : (mu + 1);
        for (int32_t nu = nu_start; nu < nao; ++nu) {
            double sd[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            double pso[3] = {0.0, 0.0, 0.0};
            for (int32_t ta = wfn->ao_term_off[mu]; ta < wfn->ao_term_off[mu + 1]; ++ta) {
                const aim_prim_term *pa = &wfn->terms[ta];
                int la[3] = {pa->exp_xyz[0], pa->exp_xyz[1], pa->exp_xyz[2]};
                int lla = la[0] + la[1] + la[2];
                for (int32_t tb = wfn->ao_term_off[nu]; tb < wfn->ao_term_off[nu + 1]; ++tb) {
                    const aim_prim_term *pb = &wfn->terms[tb];
                    int lb[3] = {pb->exp_xyz[0], pb->exp_xyz[1], pb->exp_xyz[2]};
                    int llb = lb[0] + lb[1] + lb[2];
                    double w = pa->weight * pb->weight;
                    if (w == 0.0) continue;
                    double p = pa->alpha + pb->alpha;
                    double mu_ab = (pa->alpha * pb->alpha) / p;
                    double P[3];
                    /* aim_md_1d_gen_dyn lays each table out for the pair it is given (lb + 1 columns, la + lb + 2 powers
                     * of t), not for the largest angular momentum of the basis: it is read back with the same dimensions */
                    int lbg[3], ntg[3];
                    for (int d = 0; d < 3; ++d) {
                        P[d] = (pa->alpha * pa->center[d] + pb->alpha * pb->center[d]) / p;
                        double AB = pa->center[d] - pb->center[d];
                        double kab = exp(-mu_ab * AB * AB);
                        lbg[d] = lb[d] + (pso_out3 ? 1 : 0);
                        ntg[d] = la[d] + lbg[d] + 2;
                        aim_md_1d_gen_dyn(la[d], lbg[d], p,
                                          P[d] - pa->center[d], P[d] - pb->center[d], kab,
                                          E_buf + (size_t)d * e_stride);
                    }
                    int l_need = lla + llb + 2;
                    aim_hermite_coulomb_R0(l_need, p, P[0] - C_pos[0], P[1] - C_pos[1], P[2] - C_pos[2], R0);

                    const double *Ex = E_buf;
                    const double *Ey = E_buf + e_stride;
                    const double *Ez = E_buf + 2u * e_stride;

                    if (sd_out6) {
                        int tx = la[0] + lb[0], uy = la[1] + lb[1], vz = la[2] + lb[2];
                        for (int t = 0; t <= tx; ++t) {
                            double ex_t = w * aim_md_1d_val(Ex, lbg[0], ntg[0], la[0], lb[0], t);
                            for (int u = 0; u <= uy; ++u) {
                                double exy = ex_t * aim_md_1d_val(Ey, lbg[1], ntg[1], la[1], lb[1], u);
                                for (int v = 0; v <= vz; ++v) {
                                    double wt = exy * aim_md_1d_val(Ez, lbg[2], ntg[2], la[2], lb[2], v);
                                    double hxx = R0[aim_tuv_idx(t + 2, u, v)];
                                    double hxy = R0[aim_tuv_idx(t + 1, u + 1, v)];
                                    double hxz = R0[aim_tuv_idx(t + 1, u, v + 1)];
                                    double hyy = R0[aim_tuv_idx(t, u + 2, v)];
                                    double hyz = R0[aim_tuv_idx(t, u + 1, v + 1)];
                                    double hzz = R0[aim_tuv_idx(t, u, v + 2)];
                                    double tr3 = (hxx + hyy + hzz) * (1.0 / 3.0);
                                    sd[0] += wt * (hxx - tr3);
                                    sd[1] += wt * hxy;
                                    sd[2] += wt * hxz;
                                    sd[3] += wt * (hyy - tr3);
                                    sd[4] += wt * hyz;
                                    sd[5] += wt * (hzz - tr3);
                                }
                            }
                        }
                    }

                    if (pso_out3 && nu > mu) {
                        for (int d = 0; d < 3; ++d) {
                            const double *Ed = E_buf + (size_t)d * e_stride;
                            double *dst = dE + (size_t)d * (size_t)(t_max + 1);
                            int mmax = la[d] + lb[d] + 1;
                            for (int m = 0; m <= mmax; ++m) {
                                double vm = -2.0 * pb->alpha * aim_md_1d_val(Ed, lbg[d], ntg[d], la[d], lb[d] + 1, m);
                                if (lb[d] > 0 && m <= la[d] + lb[d] - 1) {
                                    vm += (double)lb[d] * aim_md_1d_val(Ed, lbg[d], ntg[d], la[d], lb[d] - 1, m);
                                }
                                dst[m] = vm;
                            }
                        }
                        /* Evaluate M_bg = <a | r_{C,b}/r_C^3 d/dr_g | b> */
                        double M_bg[3][3] = {{0.0}};
                        for (int g = 0; g < 3; ++g) {
                            int lx = la[0] + lb[0] + (g == 0 ? 1 : 0);
                            int ly = la[1] + lb[1] + (g == 1 ? 1 : 0);
                            int lz = la[2] + lb[2] + (g == 2 ? 1 : 0);
                            for (int t = 0; t <= lx; ++t) {
                                double vx = (g == 0) ? dE[t] : aim_md_1d_val(Ex, lbg[0], ntg[0], la[0], lb[0], t);
                                for (int u = 0; u <= ly; ++u) {
                                    double vy = (g == 1) ? dE[(size_t)(t_max + 1) + u]
                                                         : aim_md_1d_val(Ey, lbg[1], ntg[1], la[1], lb[1], u);
                                    double vxy = w * vx * vy;
                                    for (int v = 0; v <= lz; ++v) {
                                        double vz = (g == 2) ? dE[2u * (size_t)(t_max + 1) + v]
                                                             : aim_md_1d_val(Ez, lbg[2], ntg[2], la[2], lb[2], v);
                                        double c = vxy * vz;
                                        M_bg[0][g] -= c * R0[aim_tuv_idx(t + 1, u, v)];
                                        M_bg[1][g] -= c * R0[aim_tuv_idx(t, u + 1, v)];
                                        M_bg[2][g] -= c * R0[aim_tuv_idx(t, u, v + 1)];
                                    }
                                }
                            }
                        }
                        pso[0] += M_bg[1][2] - M_bg[2][1];
                        pso[1] += M_bg[2][0] - M_bg[0][2];
                        pso[2] += M_bg[0][1] - M_bg[1][0];
                    }
                }
            }
            size_t ij = (size_t)mu * (size_t)nao + (size_t)nu;
            size_t ji = (size_t)nu * (size_t)nao + (size_t)mu;
            if (sd_out6) {
                for (int c = 0; c < 6; ++c) {
                    sd_out6[(size_t)c * nn + ij] = sd[c];
                    sd_out6[(size_t)c * nn + ji] = sd[c];
                }
            }
            if (pso_out3 && nu > mu) {
                for (int c = 0; c < 3; ++c) {
                    pso_out3[(size_t)c * nn + ij] = pso[c];
                    pso_out3[(size_t)c * nn + ji] = -pso[c];
                }
            }
        }
    }

    free(E_buf); free(R0); free(dE);
    return AIM_OK;
}

/* -------------------------------------------------------------------------
 * 3. Multi-Attractor Becke-Lebedev Basin Grid & AOM Builders
 * ------------------------------------------------------------------------- */

typedef struct aim_sc_grid {
    int32_t  n_atoms;
    int32_t  n_basins;
    int32_t  n_non_nuclear;
    int32_t *basin_atom;    /* [n_basins] 0..n_atoms-1 or -1 for NNA */
    double  *basin_centers; /* [3 * n_basins] */
    aim_int  n_pts;
    double  *pts_xyz;       /* [3 * n_pts] */
    double  *pts_w;         /* [n_pts] */
    int32_t *pts_owner;     /* [n_pts] */
} aim_sc_grid;

static void aim_sc_grid_free(aim_sc_grid *g)
{
    if (!g) return;
    free(g->basin_atom);
    free(g->basin_centers);
    free(g->pts_xyz);
    free(g->pts_w);
    free(g->pts_owner);
    memset(g, 0, sizeof(*g));
}

static double aim_sc_becke_weight(int32_t n_centers, const double *xyz, int32_t target, const double pt[3])
{
    if (n_centers <= 1) return 1.0;
    double *dist = (double *)malloc((size_t)n_centers * sizeof(double));
    double *P = (double *)malloc((size_t)n_centers * sizeof(double));
    if (!dist || !P) { free(dist); free(P); return 1.0 / (double)n_centers; }
    for (int32_t i = 0; i < n_centers; ++i) {
        double dx = pt[0] - xyz[3 * i + 0];
        double dy = pt[1] - xyz[3 * i + 1];
        double dz = pt[2] - xyz[3 * i + 2];
        dist[i] = sqrt(dx * dx + dy * dy + dz * dz);
    }
    double sumP = 0.0;
    for (int32_t i = 0; i < n_centers; ++i) {
        double prod = 1.0;
        for (int32_t j = 0; j < n_centers; ++j) {
            if (i == j) continue;
            double dx = xyz[3 * i + 0] - xyz[3 * j + 0];
            double dy = xyz[3 * i + 1] - xyz[3 * j + 1];
            double dz = xyz[3 * i + 2] - xyz[3 * j + 2];
            double Rij = sqrt(dx * dx + dy * dy + dz * dz);
            double mu = (Rij > 1e-12) ? ((dist[i] - dist[j]) / Rij) : 0.0;
            for (int it = 0; it < 3; ++it) mu = 1.5 * mu - 0.5 * mu * mu * mu;
            prod *= 0.5 * (1.0 - mu);
        }
        P[i] = prod;
        sumP += prod;
    }
    double out = (sumP > 1e-30) ? (P[target] / sumP) : ((target == 0) ? 1.0 : 0.0);
    free(dist); free(P);
    return out;
}

typedef struct aim_sc_log_ctx {
    const aim_wfn *wfn;
    const int32_t *group;
    const int32_t *lead;
    int32_t        n_group;
} aim_sc_log_ctx;

static void aim_sc_wfn_log_density(const void *user, const double x[3], double *scr, double *ln_rho, double g[3])
{
    const aim_sc_log_ctx *lc = (const aim_sc_log_ctx *)user;
    (void)aim_eval_logdensity(lc->wfn, lc->group, lc->lead, lc->n_group, NULL, NULL, x, scr, ln_rho, g);
}

static int32_t aim_sc_wfn_log_hessian(const void *user, const double x[3], double *scr, double H[9])
{
    const aim_sc_log_ctx *lc = (const aim_sc_log_ctx *)user;
    double rho = 0.0, g[3], hess[9];
    aim_eval_density_point_buf(lc->wfn, x, 2, scr, &rho, g, hess, NULL, NULL, NULL);
    if (!(rho > 1e-300) || !isfinite(rho)) return AIM_ERR_RANGE;
    for (int i = 0; i < 3; ++i) {
        double gi = g[i] / rho;
        for (int j = 0; j < 3; ++j) H[3 * i + j] = hess[3 * i + j] / rho - gi * (g[j] / rho);
    }
    for (int i = 0; i < 9; ++i) if (!isfinite(H[i])) return AIM_ERR_RANGE;
    return AIM_OK;
}

static double aim_sc_wfn_density(const void *user, const double x[3], double *scr)
{
    const aim_sc_log_ctx *lc = (const aim_sc_log_ctx *)user;
    double rho = 0.0;
    aim_eval_density_point_buf(lc->wfn, x, 0, scr, &rho, NULL, NULL, NULL, NULL, NULL);
    return rho;
}

static void aim_sc_src_log_density(const void *user, const double x[3], double *scr, double *ln_rho, double g[3])
{
    const aim_density_source *src = (const aim_density_source *)user;
    double rho = 0.0, grad[3] = {0.0, 0.0, 0.0};
    int32_t rc = src->eval(src->user, x, 1, scr, &rho, grad, NULL);
    if (rc == AIM_OK && rho > 1e-300 && isfinite(rho)) {
        *ln_rho = log(rho);
        g[0] = grad[0] / rho; g[1] = grad[1] / rho; g[2] = grad[2] / rho;
    } else {
        *ln_rho = -690.0;
        g[0] = g[1] = g[2] = 0.0;
    }
}

static int32_t aim_sc_src_log_hessian(const void *user, const double x[3], double *scr, double H[9])
{
    const aim_density_source *src = (const aim_density_source *)user;
    double rho = 0.0, grad[3] = {0.0}, hess[9] = {0.0};
    int32_t rc = src->eval(src->user, x, 2, scr, &rho, grad, hess);
    if (rc != AIM_OK || !(rho > 1e-300) || !isfinite(rho)) return AIM_ERR_RANGE;
    for (int i = 0; i < 3; ++i) {
        double gi = grad[i] / rho;
        for (int j = 0; j < 3; ++j) H[3 * i + j] = hess[3 * i + j] / rho - gi * (grad[j] / rho);
    }
    for (int i = 0; i < 9; ++i) if (!isfinite(H[i])) return AIM_ERR_RANGE;
    return AIM_OK;
}

static double aim_sc_src_density(const void *user, const double x[3], double *scr)
{
    const aim_density_source *src = (const aim_density_source *)user;
    double rho = 0.0;
    if (src->eval(src->user, x, 0, scr, &rho, NULL, NULL) != AIM_OK) return 0.0;
    return rho;
}

static int32_t *aim_sc_build_site_perm(const aim_sym_group *grp, int32_t n_sites, const double *site_xyz)
{
    if (!grp || grp->n_ops <= 0 || n_sites <= 0 || !site_xyz) return NULL;
    int32_t *perm = (int32_t *)malloc((size_t)grp->n_ops * (size_t)n_sites * sizeof(int32_t));
    int32_t *used = (int32_t *)calloc((size_t)n_sites, sizeof(int32_t));
    if (!perm || !used) {
        free(perm); free(used);
        return NULL;
    }
    /* the sites are matched at the tolerance of the run's symmetry state (aim_sym_tolerances) */
    const double tol = (grp->site_tol > 0.0) ? grp->site_tol : ((grp->geom_tol > 0.0) ? 10.0 * grp->geom_tol : 1e-5);
    const double tol2 = tol * tol;
    for (int32_t g = 0; g < grp->n_ops; ++g) {
        memset(used, 0, (size_t)n_sites * sizeof(int32_t));
        const aim_sym_op *op = &grp->ops[g];
        for (int32_t b = 0; b < n_sites; ++b) {
            double r[3];
            aim_sym_apply_point(op, grp->com, site_xyz + 3 * b, r);
            int32_t best = -1;
            double best_d2 = tol2;
            for (int32_t c = 0; c < n_sites; ++c) {
                double dx = r[0] - site_xyz[3 * c + 0];
                double dy = r[1] - site_xyz[3 * c + 1];
                double dz = r[2] - site_xyz[3 * c + 2];
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 <= best_d2) { best_d2 = d2; best = c; }
            }
            if (best < 0 || used[best]) {
                free(perm); free(used);
                return NULL;
            }
            used[best] = 1;
            perm[(size_t)g * (size_t)n_sites + (size_t)b] = best;
        }
    }
    free(used);
    return perm;
}

typedef struct aim_sc_grid_job {
    int32_t               nb;
    const double         *centers;
    int32_t               n_r;
    int32_t               n_ang;
    const double         *rad_r;
    const double         *rad_w;
    const double         *ang_dir3;
    const double         *ang_w;
    const aim_basin_field *bf;
    double               *pts_xyz;
    double               *pts_w;
    int32_t              *pts_owner;
    const aim_sym_orbits *sym_orb;
} aim_sc_grid_job;

static void aim_sc_grid_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_sc_grid_job *jb = (const aim_sc_grid_job *)arg;
    double *scr = (double *)malloc((size_t)jb->bf->n_scratch * sizeof(double));
    const int32_t n_per = jb->n_r * jb->n_ang;
    for (aim_int k = begin; k < end; ++k) {
        int32_t b = (int32_t)(k / n_per);
        if (jb->sym_orb && jb->sym_orb->site_rep[b] != b) continue;
        int32_t rem = (int32_t)(k % n_per);
        int32_t ir = rem / jb->n_ang;
        int32_t ia = rem % jb->n_ang;
        double r_val = jb->rad_r[ir];
        double w_r = jb->rad_w[ir];
        const double *d3 = jb->ang_dir3 + 3u * (size_t)ia;
        double pt[3] = {
            jb->centers[3 * b + 0] + r_val * d3[0],
            jb->centers[3 * b + 1] + r_val * d3[1],
            jb->centers[3 * b + 2] + r_val * d3[2]
        };
        double w_bk = aim_sc_becke_weight(jb->nb, jb->centers, b, pt);
        jb->pts_xyz[3 * k + 0] = pt[0];
        jb->pts_xyz[3 * k + 1] = pt[1];
        jb->pts_xyz[3 * k + 2] = pt[2];
        jb->pts_w[k] = w_r * jb->ang_w[ia] * w_bk;

        if (!scr) { jb->pts_owner[k] = AIM_ERR_NOMEM; continue; }
        int32_t own = 0;
        if (jb->nb > 1) {
            int unresolved = 0;
            own = aim_basin_owner(jb->bf, pt, 1e-6, scr, NULL, &unresolved, NULL);
            if (own < 0 || own >= jb->nb) own = AIM_ERR_CONVERGE;
            if (unresolved) {
                double rho = jb->bf->density(jb->bf->user, pt, scr);
                if (rho == 0.0 || jb->pts_w[k] == 0.0) {
                    jb->pts_w[k] = 0.0;
                    own = 0;
                } else {
                    own = AIM_ERR_CONVERGE;
                }
            }
        }
        jb->pts_owner[k] = own;
    }
    free(scr);
}

static int32_t aim_sc_build_grid_common(
    aim_ctx *ctx, const aim_wfn *wfn_opt, const aim_density_source *src_opt,
    int32_t nat, const double *atomic_Z, const double *atom_xyz,
    int32_t max_basins, aim_sc_grid *out)
{
    memset(out, 0, sizeof(*out));
    if (nat <= 0 || !atomic_Z || !atom_xyz) return AIM_ERR_ARG;

    int32_t max_cps = 256 + 16 * nat;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_cp_search_report cp_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    if (!cps) return AIM_ERR_NOMEM;

    int32_t src_rc = src_opt
        ? aim_search_critical_points_source(ctx, src_opt, NULL, max_cps, cps, &cp_rep)
        : aim_search_critical_points(ctx, wfn_opt, NULL, max_cps, cps, &cp_rep);
    if (src_rc != AIM_OK && src_rc != AIM_ERR_CONVERGE) {
        free(cps);
        return src_rc;
    }

    const double capture_bohr = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", 0.3);
    int32_t nb_cap = nat + cp_rep.n_written;
    double *attr_xyz = (double *)calloc(3u * (size_t)nb_cap, sizeof(double));
    double *basin_centers = (double *)calloc(3u * (size_t)nb_cap, sizeof(double));
    double *attr_cap = (double *)calloc((size_t)nb_cap, sizeof(double));
    double *attr_weight = (double *)calloc((size_t)nb_cap, sizeof(double));
    int32_t *basin_atom = (int32_t *)calloc((size_t)nb_cap, sizeof(int32_t));
    unsigned char *cp_used = (unsigned char *)calloc((size_t)(cp_rep.n_written > 0 ? cp_rep.n_written : 1), 1);
    if (!attr_xyz || !basin_centers || !attr_cap || !attr_weight || !basin_atom || !cp_used) {
        free(cps); free(attr_xyz); free(basin_centers); free(attr_cap);
        free(attr_weight); free(basin_atom); free(cp_used);
        return AIM_ERR_NOMEM;
    }

    int32_t nb = 0;
    for (int32_t k = 0; k < nat; ++k) {
        int32_t best_j = -1;
        double best_d2 = capture_bohr * capture_bohr;
        for (int32_t j = 0; j < cp_rep.n_written; ++j) {
            if (cps[j].type != AIM_CP_ATTRACTOR) continue;
            double dx = cps[j].xyz[0] - atom_xyz[3 * k + 0];
            double dy = cps[j].xyz[1] - atom_xyz[3 * k + 1];
            double dz = cps[j].xyz[2] - atom_xyz[3 * k + 2];
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < best_d2) { best_d2 = d2; best_j = j; }
        }
        if (best_j >= 0) {
            cp_used[best_j] = 1;
            memcpy(attr_xyz + 3u * (size_t)nb, cps[best_j].xyz, 3u * sizeof(double));
            memcpy(basin_centers + 3u * (size_t)nb, atom_xyz + 3u * (size_t)k, 3u * sizeof(double));
            basin_atom[nb] = k;
            attr_weight[nb] = fmax(atomic_Z[k], 1.0);
            ++nb;
        }
    }
    for (int32_t j = 0; j < cp_rep.n_written; ++j) {
        if (cps[j].type != AIM_CP_ATTRACTOR || cp_used[j]) continue;
        memcpy(attr_xyz + 3u * (size_t)nb, cps[j].xyz, 3u * sizeof(double));
        memcpy(basin_centers + 3u * (size_t)nb, cps[j].xyz, 3u * sizeof(double));
        basin_atom[nb] = -1;
        attr_weight[nb] = 1.0;
        ++nb;
    }
    free(cp_used);

    int32_t n_nna = 0;
    for (int32_t b = 0; b < nb; ++b) if (basin_atom[b] < 0) ++n_nna;
    if (nb == 0 || (max_basins > 0 && nb > max_basins)) {
        free(cps); free(attr_xyz); free(basin_centers); free(attr_cap); free(attr_weight); free(basin_atom);
        return (nb == 0) ? AIM_ERR_CONVERGE : AIM_ERR_RANGE;
    }

    double min_att = 1.0;
    for (int32_t a = 0; a < nb; ++a) {
        double nn_att = 1e30, nn_sad = 1e30;
        for (int32_t b = 0; b < nb; ++b) {
            if (a == b) continue;
            double dx = attr_xyz[3 * a + 0] - attr_xyz[3 * b + 0];
            double dy = attr_xyz[3 * a + 1] - attr_xyz[3 * b + 1];
            double dz = attr_xyz[3 * a + 2] - attr_xyz[3 * b + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < nn_att) nn_att = d;
        }
        for (int32_t j = 0; j < cp_rep.n_written; ++j) {
            if (cps[j].type == AIM_CP_ATTRACTOR) continue;
            double dx = attr_xyz[3 * a + 0] - cps[j].xyz[0];
            double dy = attr_xyz[3 * a + 1] - cps[j].xyz[1];
            double dz = attr_xyz[3 * a + 2] - cps[j].xyz[2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < nn_sad) nn_sad = d;
        }
        if (nn_att < min_att) min_att = nn_att;
        double u = min_att < 1.0 ? min_att : 1.0;
        double r = 0.12 * nn_att;
        double rmax = 0.04 * u, rmin = 0.008 * u;
        if (r > rmax) r = rmax;
        if (r < rmin) r = rmin;
        if (0.1 * nn_sad < r) r = 0.1 * nn_sad;
        attr_cap[a] = r;
    }
    free(cps);

    int32_t *group = NULL, *lead = NULL;
    aim_sc_log_ctx lc = {wfn_opt, NULL, NULL, 0};
    aim_basin_field bf;
    memset(&bf, 0, sizeof(bf));
    if (src_opt) {
        bf.user = src_opt;
        bf.n_scratch = src_opt->n_scratch > 0 ? src_opt->n_scratch : 64;
        bf.log_density = aim_sc_src_log_density;
        bf.log_hessian = aim_sc_src_log_hessian;
        bf.density = aim_sc_src_density;
    } else {
        int32_t nao = wfn_opt->nao;
        int32_t n_terms = wfn_opt->ao_term_off[nao];
        group = (int32_t *)calloc((size_t)(n_terms > 0 ? n_terms : 1), sizeof(int32_t));
        lead = (int32_t *)calloc((size_t)(n_terms > 0 ? n_terms : 1), sizeof(int32_t));
        if (!group || !lead) {
            free(group); free(lead);
            free(attr_xyz); free(basin_centers); free(attr_cap); free(attr_weight); free(basin_atom);
            return AIM_ERR_NOMEM;
        }
        int32_t n_group = 0;
        for (int32_t i = 0; i < n_terms; ++i) {
            const aim_prim_term *t = &wfn_opt->terms[i];
            int32_t k = 0;
            for (; k < n_group; ++k) {
                const aim_prim_term *s = &wfn_opt->terms[lead[k]];
                if (s->alpha == t->alpha && s->center[0] == t->center[0] &&
                    s->center[1] == t->center[1] && s->center[2] == t->center[2]) break;
            }
            if (k == n_group) lead[n_group++] = i;
            group[i] = k;
        }
        lc.group = group; lc.lead = lead; lc.n_group = n_group;
        aim_int jet_scr = (aim_int)10 * (aim_int)nao + 64;
        aim_int lnr_scr = (aim_int)4 * (aim_int)nao + (aim_int)n_group + 64;
        bf.user = &lc;
        bf.n_scratch = jet_scr > lnr_scr ? jet_scr : lnr_scr;
        bf.log_density = aim_sc_wfn_log_density;
        bf.log_hessian = aim_sc_wfn_log_hessian;
        bf.density = aim_sc_wfn_density;
    }
    bf.n_attr = nb;
    bf.attr_xyz = attr_xyz;
    bf.attr_cap = attr_cap;
    bf.attr_weight = attr_weight;
    bf.n_center = nb;
    bf.center_xyz = basin_centers;

    int32_t rc = AIM_OK;
    if (nb > 1) {
        int32_t cap_rc = aim_basin_fit_capture(&bf, attr_cap);
        if (cap_rc < 0) rc = cap_rc;
    }

    aim_sym_group sym_grp;
    aim_sym_orbits sym_orb;
    memset(&sym_grp, 0, sizeof(sym_grp));
    memset(&sym_orb, 0, sizeof(sym_orb));
    int32_t *basin_perm = NULL;
    int have_sym = 0;
    if (rc == AIM_OK && nb > 1) {
        int32_t drc = src_opt ? aim_sym_get_source(ctx, src_opt, &sym_grp)
                              : aim_sym_get_wfn(ctx, wfn_opt, &sym_grp);
        if (drc == AIM_OK && sym_grp.n_ops > 1 &&
            aim_sym_build_orbits(&sym_grp, nb, attr_xyz, 0.0, &sym_orb) == AIM_OK &&
            sym_orb.n_orbits < nb) {
            basin_perm = aim_sc_build_site_perm(&sym_grp, nb, attr_xyz);
            if (basin_perm) have_sym = 1;
        }
    }

    int32_t n_r = 0, n_ang = 0;
    double *rad_r = NULL, *rad_w = NULL, *ang_d3 = NULL, *ang_w = NULL;
    if (rc == AIM_OK) {
        rc = aim_quad_build_multicenter_grid(
            ctx, AIM_QUAD_RAD_TREUTLER, 1.5, 80.0, &bf, nb, basin_centers,
            have_sym ? &sym_orb : NULL, 110, &n_r, &rad_r, &rad_w, &n_ang, &ang_d3, &ang_w);
    }
    if (rc == AIM_OK &&
        (n_r > INT32_MAX / n_ang || (size_t)nb > SIZE_MAX / (size_t)n_r / (size_t)n_ang / (3u * sizeof(double)))) {
        rc = AIM_ERR_RANGE;
    }
    aim_int tot_pts = (rc == AIM_OK) ? (aim_int)nb * (aim_int)n_r * (aim_int)n_ang : 0;
    double *pts_xyz = (rc == AIM_OK) ? (double *)malloc(3u * (size_t)tot_pts * sizeof(double)) : NULL;
    double *pts_w = (rc == AIM_OK) ? (double *)malloc((size_t)tot_pts * sizeof(double)) : NULL;
    int32_t *pts_owner = (rc == AIM_OK) ? (int32_t *)malloc((size_t)tot_pts * sizeof(int32_t)) : NULL;
    if (rc == AIM_OK && (!pts_xyz || !pts_w || !pts_owner)) {
        rc = AIM_ERR_NOMEM;
    }

    if (rc == AIM_OK) {
        aim_sc_grid_job gj = {
            nb, basin_centers, n_r, n_ang, rad_r, rad_w, ang_d3, ang_w,
            &bf, pts_xyz, pts_w, pts_owner, have_sym ? &sym_orb : NULL
        };
        aim_parallel_for(ctx, tot_pts, aim_sc_grid_worker, &gj);
        const aim_int n_per = (aim_int)n_r * (aim_int)n_ang;
        for (aim_int k = 0; k < tot_pts; ++k) {
            int32_t b = (int32_t)(k / n_per);
            if (have_sym && sym_orb.site_rep[b] != b) continue;
            if (pts_owner[k] < 0 || !isfinite(pts_w[k])) {
                rc = pts_owner[k] < 0 ? pts_owner[k] : AIM_ERR_NOMEM;
                break;
            }
        }
        if (rc == AIM_OK && have_sym) {
            for (int32_t b = 0; b < nb; ++b) {
                int32_t rep = sym_orb.site_rep[b];
                if (rep == b) continue;
                int32_t g_idx = sym_orb.site_rep_op[b];
                const aim_sym_op *op = &sym_grp.ops[g_idx];
                for (aim_int q = 0; q < n_per; ++q) {
                    aim_int k = (aim_int)b * n_per + q;
                    aim_int k_rep = (aim_int)rep * n_per + q;
                    aim_sym_apply_point(op, sym_grp.com, pts_xyz + 3 * k_rep, pts_xyz + 3 * k);
                    pts_w[k] = pts_w[k_rep];
                    int32_t own_rep = pts_owner[k_rep];
                    int32_t own = (own_rep >= 0 && own_rep < nb)
                                ? basin_perm[(size_t)g_idx * (size_t)nb + (size_t)own_rep]
                                : own_rep;
                    pts_owner[k] = own;
                    if (own < 0 || !isfinite(pts_w[k])) {
                        rc = own < 0 ? own : AIM_ERR_NOMEM;
                    }
                }
            }
        }
    }
    free(basin_perm);
    aim_sym_orbits_free(&sym_orb);
    aim_sym_group_free(&sym_grp);

    free(group); free(lead);
    free(attr_xyz); free(attr_cap); free(attr_weight);
    free(rad_r); free(rad_w); free(ang_d3); free(ang_w);
    if (rc != AIM_OK) {
        free(basin_centers); free(basin_atom);
        free(pts_xyz); free(pts_w); free(pts_owner);
        return rc;
    }

    out->n_atoms = nat;
    out->n_basins = nb;
    out->n_non_nuclear = n_nna;
    out->basin_atom = basin_atom;
    out->basin_centers = basin_centers;
    out->n_pts = tot_pts;
    out->pts_xyz = pts_xyz;
    out->pts_w = pts_w;
    out->pts_owner = pts_owner;
    return AIM_OK;
}

static int32_t aim_sc_build_aom_basins(
    const aim_wfn *wfn, const aim_sc_grid *gr, double *S_basins_ao)
{
    int32_t nao = wfn->nao, nb = gr->n_basins;
    if ((size_t)nb > SIZE_MAX / (size_t)nao / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    size_t nn = (size_t)nao * (size_t)nao;
    memset(S_basins_ao, 0, (size_t)nb * nn * sizeof(double));
    double *ao = (double *)malloc((size_t)nao * sizeof(double));
    if (!ao) return AIM_ERR_NOMEM;

    for (aim_int k = 0; k < gr->n_pts; ++k) {
        double w = gr->pts_w[k];
        if (w == 0.0) continue;
        int32_t b = gr->pts_owner[k];
        if (aim_eval_ao_jet(wfn, gr->pts_xyz + 3u * (size_t)k, 0, ao) != AIM_OK) {
            free(ao);
            return AIM_ERR_RANGE;
        }
        double *Sb = S_basins_ao + (size_t)b * nn;
        for (int32_t mu = 0; mu < nao; ++mu) {
            double wm = w * ao[mu];
            if (wm == 0.0) continue;
            for (int32_t nu = mu; nu < nao; ++nu) {
                Sb[(size_t)mu * (size_t)nao + (size_t)nu] += wm * ao[nu];
            }
        }
    }
    for (int32_t b = 0; b < nb; ++b) {
        double *Sb = S_basins_ao + (size_t)b * nn;
        for (int32_t mu = 0; mu < nao; ++mu) {
            for (int32_t nu = mu + 1; nu < nao; ++nu) {
                Sb[(size_t)nu * (size_t)nao + (size_t)mu] = Sb[(size_t)mu * (size_t)nao + (size_t)nu];
            }
        }
    }
    free(ao);
    return AIM_OK;
}

/* -------------------------------------------------------------------------
 * 4. Common Linear-Response & Integral Helpers for GASSCF / RHF
 * ------------------------------------------------------------------------- */

static int32_t aim_sc_build_hso_ao(const aim_wfn *wfn, double *hso_ao3)
{
    int32_t nao = wfn->nao, nat = wfn->n_atoms;
    size_t nn = (size_t)nao * (size_t)nao;
    memset(hso_ao3, 0, 3u * nn * sizeof(double));
    double *pso_C = (double *)malloc(3u * nn * sizeof(double));
    if (!pso_C) return AIM_ERR_NOMEM;
    for (int32_t c = 0; c < nat; ++c) {
        double zeff = aim_sc_eff_z_for_so(wfn->atomic_Z[c]);
        if (zeff == 0.0) continue;
        int32_t rc = aim_sc_int1e_hyperfine_nucleus(wfn, wfn->atom_xyz + 3 * c, NULL, NULL, pso_C);
        if (rc != AIM_OK) { free(pso_C); return rc; }
        for (size_t u = 0; u < 3u * nn; ++u) hso_ao3[u] += zeff * pso_C[u];
    }
    free(pso_C);
    return AIM_OK;
}

static int32_t aim_sc_trace_mo_aom_sym(
    int32_t nmo, const double *M_mo, const double *S_mo, const double *D_mo, double *out_val)
{
    /* Compute tr(M_mo^T * S_mo * D_mo) = sum_{p,r,q} M_{r,p} S_{r,q} D_{q,p} */
    size_t mm = (size_t)nmo * (size_t)nmo;
    double *SD = (double *)malloc(mm * sizeof(double));
    if (!SD) return AIM_ERR_NOMEM;
    int32_t rc = aim_dgemm(0, 0, nmo, nmo, nmo, 1.0, S_mo, D_mo, 0.0, SD);
    if (rc == AIM_OK) rc = aim_ddot((int32_t)mm, M_mo, SD, out_val);
    free(SD);
    return rc;
}

/* Solve GASSCF 1e linear response (active GAS-CI + external orbital pairs) for
 * n_rhs AO operator matrices M_ao[n_rhs * nao * nao] returning MO-basis response
 * matrices D_mo_out[n_rhs * n_mo * n_mo].
 * spin_diff = 1 -> triplet spin-difference (apply_spin_shift = 0 on active CI)
 * spin_diff = 0 -> singlet spin-sum        (apply_spin_shift = 1 on active CI) */
static int32_t aim_sc_gasscf_response_mo(
    const aim_gasscf_state *st, const double *M_ao, int32_t n_rhs, int spin_diff,
    int apply_spin_shift, double *D_mo_out)
{
    if (!st || !M_ao || !D_mo_out || n_rhs < 1) return AIM_ERR_ARG;
    int32_t nao = st->nao, m = st->n_mo, n_in = st->n_inact, na = st->n_act, nd = st->n_det;
    size_t nn = (size_t)nao * (size_t)nao;
    size_t mm = (size_t)m * (size_t)m;
    size_t aa = (size_t)(na > 0 ? na : 1) * (size_t)(na > 0 ? na : 1);

    memset(D_mo_out, 0, (size_t)n_rhs * mm * sizeof(double));

    double *occ = (double *)calloc((size_t)m, sizeof(double));
    double *eps = (double *)calloc((size_t)m, sizeof(double));
    double *tmp = (double *)malloc((size_t)m * (size_t)nao * sizeof(double));
    double *M_mo_all = (double *)malloc((size_t)n_rhs * mm * sizeof(double));
    double *M_act = (double *)malloc(aa * sizeof(double));
    double *rhs_det = (double *)malloc((size_t)n_rhs * (size_t)nd * sizeof(double));
    double *sol_det = (double *)malloc((size_t)n_rhs * (size_t)nd * sizeof(double));
    double *tdm_act = (double *)malloc(aa * sizeof(double));
    if (!occ || !eps || !tmp || !M_mo_all || !M_act || !rhs_det || !sol_det || !tdm_act) {
        free(occ); free(eps); free(tmp); free(M_mo_all); free(M_act);
        free(rhs_det); free(sol_det); free(tdm_act);
        return AIM_ERR_NOMEM;
    }

    for (int32_t p = 0; p < m; ++p) {
        if (p < n_in) occ[p] = 2.0;
        else if (p < n_in + na) {
            int32_t t = p - n_in;
            occ[p] = st->gamma1_act[(size_t)t * (size_t)na + (size_t)t];
        } else occ[p] = 0.0;
    }
    if (st->F_inact_ao && st->F_act_ao) {
        double *F_tot_ao = (double *)malloc(nn * sizeof(double));
        double *F_tot_mo = (double *)malloc(mm * sizeof(double));
        if (!F_tot_ao || !F_tot_mo) {
            free(F_tot_ao); free(F_tot_mo);
            free(occ); free(eps); free(tmp); free(M_mo_all); free(M_act);
            free(rhs_det); free(sol_det); free(tdm_act);
            return AIM_ERR_NOMEM;
        }
        for (size_t u = 0; u < nn; ++u) F_tot_ao[u] = st->F_inact_ao[u] + st->F_act_ao[u];
        int32_t frc = aim_dgemm(0, 0, m, nao, nao, 1.0, st->C_mo, F_tot_ao, 0.0, tmp);
        if (frc == AIM_OK) frc = aim_dgemm(0, 1, m, m, nao, 1.0, tmp, st->C_mo, 0.0, F_tot_mo);
        if (frc == AIM_OK) {
            for (int32_t p = 0; p < m; ++p) eps[p] = F_tot_mo[(size_t)p * (size_t)m + (size_t)p];
        }
        free(F_tot_ao); free(F_tot_mo);
        if (frc != AIM_OK) {
            free(occ); free(eps); free(tmp); free(M_mo_all); free(M_act);
            free(rhs_det); free(sol_det); free(tdm_act);
            return frc;
        }
    } else {
        for (int32_t p = 0; p < m; ++p) {
            double e_p = st->F_gen_mo[(size_t)p * (size_t)m + (size_t)p];
            eps[p] = (occ[p] > 1e-6) ? (e_p / occ[p]) : e_p;
        }
    }

    int32_t rc = AIM_OK;
    for (int32_t r = 0; r < n_rhs && rc == AIM_OK; ++r) {
        const double *Ma = M_ao + (size_t)r * nn;
        double *Mm = M_mo_all + (size_t)r * mm;
        rc = aim_dgemm(0, 0, m, nao, nao, 1.0, st->C_mo, Ma, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, nao, 1.0, tmp, st->C_mo, 0.0, Mm);
        if (rc == AIM_OK && na > 0) {
            for (int32_t p = 0; p < na; ++p) {
                for (int32_t q = 0; q < na; ++q) {
                    M_act[(size_t)p * (size_t)na + (size_t)q] =
                        Mm[(size_t)(n_in + p) * (size_t)m + (size_t)(n_in + q)];
                }
            }
            rc = aim_gasscf_ci_apply_1e(st, M_act, spin_diff, rhs_det + (size_t)r * (size_t)nd);
        }
    }

    if (rc == AIM_OK && na > 0 && nd > 1) {
        rc = aim_gasscf_ci_solve_linear(st, apply_spin_shift, n_rhs, rhs_det, sol_det);
    } else if (nd > 0) {
        memset(sol_det, 0, (size_t)n_rhs * (size_t)nd * sizeof(double));
    }

    for (int32_t r = 0; r < n_rhs && rc == AIM_OK; ++r) {
        const double *Mm = M_mo_all + (size_t)r * mm;
        double *Dm = D_mo_out + (size_t)r * mm;
        /* Active-active block from exact correlated GAS-CI linear response */
        if (na > 0 && nd > 1) {
            aim_gasscf_build_1rdm_transition(st, sol_det + (size_t)r * (size_t)nd, spin_diff, tdm_act);
            for (int32_t p = 0; p < na; ++p) {
                for (int32_t q = 0; q < na; ++q) {
                    Dm[(size_t)(n_in + p) * (size_t)m + (size_t)(n_in + q)] =
                        tdm_act[(size_t)p * (size_t)na + (size_t)q];
                }
            }
        }
        /* External orbital excitations involving inactive/secondary shells */
        for (int32_t i = 0; i < m; ++i) {
            for (int32_t a = i + 1; a < m; ++a) {
                if (i >= n_in && a < n_in + na) continue; /* handled exactly by GAS-CI */
                double docc = occ[i] - occ[a];
                if (fabs(docc) < 1e-6) continue;
                double de = eps[a] - eps[i];
                if (de < 0.05) de = 0.05;
                double val = 0.5 * docc * Mm[(size_t)a * (size_t)m + (size_t)i] / de;
                double sgn_sym = Mm[(size_t)i * (size_t)m + (size_t)a] * Mm[(size_t)a * (size_t)m + (size_t)i] < 0.0
                    ? -1.0 : 1.0;
                Dm[(size_t)a * (size_t)m + (size_t)i] = val;
                Dm[(size_t)i * (size_t)m + (size_t)a] = sgn_sym * val;
            }
        }
    }

    free(occ); free(eps); free(tmp); free(M_mo_all);
    free(M_act); free(rhs_det); free(sol_det); free(tdm_act);
    return rc;
}

/* -------------------------------------------------------------------------
 * 5. Spin-Pure EPR Hyperfine A_N (Nonrelativistic + HSF Basin Partition)
 * ------------------------------------------------------------------------- */

static int32_t aim_sc_extract_spin_1rdm(
    const aim_wfn *rw, double *D_spin_ao, int32_t *two_S_out, double *s2_out)
{
    int32_t nao = rw->nao;
    size_t nn = (size_t)nao * (size_t)nao;

    if (rw->has_spin_1rdm && rw->dm_spin_ao && rw->spin_two_S > 0) {
        memcpy(D_spin_ao, rw->dm_spin_ao, nn * sizeof(double));
        *two_S_out = rw->spin_two_S;
        *s2_out = rw->spin_s2;
        return AIM_OK;
    }

    if (rw->n_no <= 0 || !rw->no_C || !rw->no_occ) return AIM_ERR_UNSUPPORTED;

    /* 1-electron determinant */
    if (fabs(rw->nelec - 1.0) < 1e-4) {
        memcpy(D_spin_ao, rw->dm1_ao, nn * sizeof(double));
        *two_S_out = 1;
        *s2_out = 0.75;
        return AIM_OK;
    }

    if (!rw->no_spin) return AIM_ERR_UNSUPPORTED;

    memset(D_spin_ao, 0, nn * sizeof(double));
    double n_alpha = 0.0, n_beta = 0.0;
    for (int32_t m = 0; m < rw->n_no; ++m) {
        double occ = rw->no_occ[m];
        if (fabs(occ) <= 1e-9) continue;
        uint8_t sp = rw->no_spin[m];
        const double *cm = rw->no_C + (size_t)m * (size_t)nao;
        if (sp == AIM_SPIN_ALPHA) {
            n_alpha += occ;
            aim_dger(nao, nao, occ, cm, cm, D_spin_ao, nao);
        } else if (sp == AIM_SPIN_BETA) {
            n_beta += occ;
            aim_dger(nao, nao, -occ, cm, cm, D_spin_ao, nao);
        } else if (sp == AIM_SPIN_ANY) {
            /* Spin-paired doubly occupied orbital has D_alpha - D_beta == 0 */
            n_alpha += 0.5 * occ;
            n_beta += 0.5 * occ;
        }
    }
    double diff_s = n_alpha - n_beta;
    int32_t two_S = (int32_t)llround(fabs(diff_s));
    if (two_S <= 0 || fabs(fabs(diff_s) - (double)two_S) > 1e-3) return AIM_ERR_UNSUPPORTED;
    if (diff_s < 0.0) {
        for (size_t u = 0; u < nn; ++u) D_spin_ao[u] = -D_spin_ao[u];
    }

    /* Compute ROHF/UHF <S^2> = S_z(S_z+1) + N_beta - Tr(D_alpha S D_beta S) */
    double *S_ao = (double *)calloc(nn, sizeof(double));
    double *D_a = (double *)calloc(nn, sizeof(double));
    double *D_b = (double *)calloc(nn, sizeof(double));
    double *SDa = (double *)malloc(nn * sizeof(double));
    double *SDb = (double *)malloc(nn * sizeof(double));
    if (!S_ao || !D_a || !D_b || !SDa || !SDb) {
        free(S_ao); free(D_a); free(D_b); free(SDa); free(SDb);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_md_int1e(rw, S_ao, NULL, NULL);
    if (rc == AIM_OK) {
        for (size_t u = 0; u < nn; ++u) {
            D_a[u] = 0.5 * (rw->dm1_ao[u] + D_spin_ao[u]);
            D_b[u] = 0.5 * (rw->dm1_ao[u] - D_spin_ao[u]);
        }
        rc = aim_dgemm(0, 0, nao, nao, nao, 1.0, S_ao, D_a, 0.0, SDa);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, nao, nao, nao, 1.0, S_ao, D_b, 0.0, SDb);
        if (rc == AIM_OK) {
            double tr_ab = 0.0;
            for (int32_t p = 0; p < nao; ++p) {
                for (int32_t q = 0; q < nao; ++q) {
                    tr_ab += SDa[(size_t)p * (size_t)nao + (size_t)q] * SDb[(size_t)q * (size_t)nao + (size_t)p];
                }
            }
            double Sz = 0.5 * (double)two_S;
            *two_S_out = two_S;
            *s2_out = Sz * (Sz + 1.0) + fmax(0.0, n_beta - tr_ab);
        }
    }
    free(S_ao); free(D_a); free(D_b); free(SDa); free(SDb);
    return rc;
}

int32_t aim_eval_epr_hyperfine(
    aim_ctx *ctx, const aim_wfn *wfn, const int32_t *mass_numbers_opt,
    int32_t max_basins,
    aim_epr_nucleus_result *nuclei_out, double *basin_matrix_iso_mhz_out,
    aim_epr_hyperfine_report *rep_out)
{
    if (!ctx || !wfn || !nuclei_out || !rep_out) return AIM_ERR_ARG;
    if (max_basins < 0 || (basin_matrix_iso_mhz_out && max_basins <= 0)) return AIM_ERR_ARG;
    if (wfn->n_atoms <= 0 || !wfn->atom_xyz || !wfn->atomic_Z) return AIM_ERR_ARG;

    aim_wfn *owned = NULL;
    const aim_wfn *rw = wfn;
    if (!wfn->gasscf_state) {
        int32_t rrc = aim_rsp_recontract_wfx_basis_ext(wfn, 1, &owned, &rw);
        if (rrc != AIM_OK) return rrc;
    }

    int32_t nao = rw->nao, nat = rw->n_atoms;
    if (nao <= 0 || (size_t)nao > SIZE_MAX / (size_t)nao / (6u * sizeof(double))) {
        aim_wfn_destroy(owned);
        return AIM_ERR_RANGE;
    }
    size_t nn = (size_t)nao * (size_t)nao;

    double *D_spin = (double *)malloc(nn * sizeof(double));
    double *fc_mat = (double *)malloc(nn * sizeof(double));
    double *sd_mat6 = (double *)malloc(6u * nn * sizeof(double));
    double *pso_mat3 = (double *)malloc(3u * nn * sizeof(double));
    if (!D_spin || !fc_mat || !sd_mat6 || !pso_mat3) {
        free(D_spin); free(fc_mat); free(sd_mat6); free(pso_mat3);
        aim_wfn_destroy(owned);
        return AIM_ERR_NOMEM;
    }

    int32_t two_S = 0;
    double s2_val = 0.0;
    int32_t rc = aim_sc_extract_spin_1rdm(rw, D_spin, &two_S, &s2_val);
    if (rc != AIM_OK) {
        free(D_spin); free(fc_mat); free(sd_mat6); free(pso_mat3);
        aim_wfn_destroy(owned);
        return rc;
    }

    /* Multi-attractor grid for HSF solid-angle flux basin partitioning */
    aim_sc_grid grid;
    memset(&grid, 0, sizeof(grid));
    rc = aim_sc_build_grid_common(ctx, rw, NULL, nat, rw->atomic_Z, rw->atom_xyz,
                                  max_basins, &grid);
    if (rc != AIM_OK) {
        free(D_spin); free(fc_mat); free(sd_mat6); free(pso_mat3);
        aim_sc_grid_free(&grid);
        aim_wfn_destroy(owned);
        return rc;
    }
    int32_t nb = grid.n_basins;

    /* 1. Compute Spin-Orbit 2nd-order PSO contribution (GASSCF linear response or 1-particle) */
    const aim_gasscf_state *st = rw->gasscf_state;
    double *D_so_mo = NULL;
    double *S_basins_ao = NULL, *S_basins_mo = NULL;
    if (st && st->nao == nao && st->n_mo > 0) {
        int32_t m = st->n_mo;
        double *hso_ao = (double *)malloc(3u * nn * sizeof(double));
        D_so_mo = (double *)malloc(3u * (size_t)m * (size_t)m * sizeof(double));
        if (!hso_ao || !D_so_mo) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) rc = aim_sc_build_hso_ao(rw, hso_ao);
        if (rc == AIM_OK) rc = aim_sc_gasscf_response_mo(st, hso_ao, 3, 0, 1, D_so_mo);
        free(hso_ao);
        if (rc == AIM_OK && nb > 0) {
            S_basins_ao = (double *)malloc((size_t)nb * nn * sizeof(double));
            S_basins_mo = (double *)malloc((size_t)nb * (size_t)m * (size_t)m * sizeof(double));
            double *tmp_m = (double *)malloc((size_t)m * (size_t)nao * sizeof(double));
            if (!S_basins_ao || !S_basins_mo || !tmp_m) rc = AIM_ERR_NOMEM;
            if (rc == AIM_OK) rc = aim_sc_build_aom_basins(rw, &grid, S_basins_ao);
            for (int32_t b = 0; b < nb && rc == AIM_OK; ++b) {
                rc = aim_dgemm(0, 0, m, nao, nao, 1.0, st->C_mo, S_basins_ao + (size_t)b * nn, 0.0, tmp_m);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, nao, 1.0, tmp_m, st->C_mo, 0.0,
                                                 S_basins_mo + (size_t)b * (size_t)m * (size_t)m);
            }
            free(tmp_m);
        }
    }

    /* Evaluate HSF integral -1/(4pi) int_{Omega_B} grad(rho_s(r)) . (r - R_N) / |r - R_N|^3 dV
     * across all quadrature points once, avoiding recomputing AO jets N times. */
    aim_nuclear_isotope_info *isos = (aim_nuclear_isotope_info *)calloc((size_t)nat, sizeof(*isos));
    uint8_t *skip_nuc = (uint8_t *)calloc((size_t)nat, sizeof(uint8_t));
    aim_sym_group epr_grp;
    aim_sym_orbits epr_orb;
    memset(&epr_grp, 0, sizeof(epr_grp));
    memset(&epr_orb, 0, sizeof(epr_orb));
    int32_t *epr_bperm = NULL;
    int have_epr_sym = 0;
    if (!isos || !skip_nuc) rc = AIM_ERR_NOMEM;
    for (int32_t N = 0; N < nat && rc == AIM_OK; ++N) {
        int32_t m_req = mass_numbers_opt ? mass_numbers_opt[N] : 0;
        rc = aim_nuclear_isotope_lookup((int32_t)llround(rw->atomic_Z[N]), m_req, &isos[N]);
    }
    if (rc == AIM_OK && nat > 1 &&
        aim_sym_get_wfn(ctx, rw, &epr_grp) == AIM_OK && epr_grp.n_ops > 1 &&
        aim_sym_build_orbits(&epr_grp, nat, rw->atom_xyz, 0.0, &epr_orb) == AIM_OK &&
        epr_orb.n_orbits < nat) {
        epr_bperm = (nb > 0) ? aim_sc_build_site_perm(&epr_grp, nb, grid.basin_centers) : NULL;
        if (!basin_matrix_iso_mhz_out || epr_bperm != NULL) {
            have_epr_sym = 1;
            for (int32_t N = 0; N < nat; ++N) {
                int32_t rep = epr_orb.site_rep[N];
                if (rep != N &&
                    isos[N].mass_number == isos[rep].mass_number &&
                    isos[N].g_nuclear == isos[rep].g_nuclear) {
                    skip_nuc[N] = 1u;
                }
            }
        }
    }

    double *hsf_nb = (double *)calloc((size_t)nat * (size_t)nb, sizeof(double));
    double *ao1 = (double *)malloc(4u * (size_t)nao * sizeof(double));
    double *d_ao0 = (double *)malloc((size_t)nao * sizeof(double));
    if (!hsf_nb || !ao1 || !d_ao0) rc = AIM_ERR_NOMEM;

    if (rc == AIM_OK) {
        for (aim_int k = 0; k < grid.n_pts; ++k) {
            double w = grid.pts_w[k];
            if (w == 0.0) continue;
            int32_t b = grid.pts_owner[k];
            const double *pt = grid.pts_xyz + 3u * (size_t)k;
            if (aim_eval_ao_jet(rw, pt, 1, ao1) != AIM_OK) { rc = AIM_ERR_RANGE; break; }
            const double *chi = ao1;
            const double *dx_c = ao1 + (size_t)nao;
            const double *dy_c = ao1 + 2u * (size_t)nao;
            const double *dz_c = ao1 + 3u * (size_t)nao;
            rc = aim_dgemv(0, nao, nao, 1.0, D_spin, chi, 0.0, d_ao0);
            if (rc != AIM_OK) break;
            double gs[3] = {0.0, 0.0, 0.0};
            for (int32_t mu = 0; mu < nao; ++mu) {
                gs[0] += 2.0 * d_ao0[mu] * dx_c[mu];
                gs[1] += 2.0 * d_ao0[mu] * dy_c[mu];
                gs[2] += 2.0 * d_ao0[mu] * dz_c[mu];
            }
            for (int32_t N = 0; N < nat; ++N) {
                if (skip_nuc[N]) continue;
                const double *RN = rw->atom_xyz + 3 * N;
                double rx = pt[0] - RN[0], ry = pt[1] - RN[1], rz = pt[2] - RN[2];
                double r2 = rx * rx + ry * ry + rz * rz;
                if (r2 < 1e-24) continue;
                double r3 = r2 * sqrt(r2);
                double dot = gs[0] * rx + gs[1] * ry + gs[2] * rz;
                hsf_nb[(size_t)N * (size_t)nb + (size_t)b] += -(w / (4.0 * AIM_SC_PI)) * (dot / r3);
            }
        }
    }

    const int sd_idx[3][3] = {{0, 1, 2}, {1, 3, 4}, {2, 4, 5}};
    const double base_dip = (AIM_SC_GE / (4.0 * AIM_C_AU * AIM_C_AU * AIM_SC_MP_ME))
                          * AIM_SC_EH_OVER_H_MHZ / (double)two_S;
    const double pref_pso_2nd = -(1.0 / (AIM_C_AU * AIM_C_AU * AIM_SC_MP_ME))
                              * (1.0 / (4.0 * AIM_C_AU * AIM_C_AU))
                              * AIM_SC_EH_OVER_H_MHZ / (double)two_S;

    double max_closure = 0.0, max_hsf_err = 0.0;
    double *pso_mo = st ? (double *)malloc((size_t)st->n_mo * (size_t)st->n_mo * sizeof(double)) : NULL;
    double *tmp_mo = st ? (double *)malloc((size_t)st->n_mo * (size_t)nao * sizeof(double)) : NULL;
    if (st && (!pso_mo || !tmp_mo)) rc = AIM_ERR_NOMEM;

    for (int32_t N = 0; N < nat && rc == AIM_OK; ++N) {
        if (skip_nuc[N]) continue;
        aim_nuclear_isotope_info iso = isos[N];

        rc = aim_sc_int1e_hyperfine_nucleus(rw, rw->atom_xyz + 3 * N, fc_mat, sd_mat6, st ? pso_mat3 : NULL);
        if (rc != AIM_OK) break;

        double fc_expect = 0.0;
        rc = aim_ddot((int32_t)nn, D_spin, fc_mat, &fc_expect);
        if (rc != AIM_OK) break;

        double gN = iso.g_nuclear;
        double fc_mhz_per_rho = (8.0 * AIM_SC_PI / 3.0) * base_dip * gN;
        double a_fc = fc_mhz_per_rho * fc_expect;

        double a_sd[9] = {0.0};
        for (int c = 0; c < 6; ++c) {
            double v = 0.0;
            rc = aim_ddot((int32_t)nn, D_spin, sd_mat6 + (size_t)c * nn, &v);
            if (rc != AIM_OK) break;
            double val = base_dip * gN * v;
            if (c == 0) a_sd[0] = val;
            else if (c == 1) a_sd[1] = a_sd[3] = val;
            else if (c == 2) a_sd[2] = a_sd[6] = val;
            else if (c == 3) a_sd[4] = val;
            else if (c == 4) a_sd[5] = a_sd[7] = val;
            else if (c == 5) a_sd[8] = val;
        }
        if (rc != AIM_OK) break;
        double tr_sd = (a_sd[0] + a_sd[4] + a_sd[8]) * (1.0 / 3.0);
        a_sd[0] -= tr_sd; a_sd[4] -= tr_sd; a_sd[8] -= tr_sd;

        double a_pso[9] = {0.0};
        double *pso_iso_basins = (double *)calloc((size_t)nb, sizeof(double));
        if (!pso_iso_basins) { rc = AIM_ERR_NOMEM; break; }
        if (st && D_so_mo && st->nao == nao) {
            int32_t m = st->n_mo;
            size_t mm = (size_t)m * (size_t)m;
            for (int a = 0; a < 3 && rc == AIM_OK; ++a) {
                rc = aim_dgemm(0, 0, m, nao, nao, 1.0, st->C_mo, pso_mat3 + (size_t)a * nn, 0.0, tmp_mo);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, m, m, nao, 1.0, tmp_mo, st->C_mo, 0.0, pso_mo);
                if (rc != AIM_OK) break;
                for (int k = 0; k < 3; ++k) {
                    double dot_k = 0.0;
                    aim_ddot((int32_t)mm, pso_mo, D_so_mo + (size_t)k * mm, &dot_k);
                    a_pso[3 * a + k] = pref_pso_2nd * gN * dot_k;
                }
                if (S_basins_mo) {
                    for (int32_t b = 0; b < nb && rc == AIM_OK; ++b) {
                        double part = 0.0;
                        rc = aim_sc_trace_mo_aom_sym(m, pso_mo, S_basins_mo + (size_t)b * mm,
                                                     D_so_mo + (size_t)a * mm, &part);
                        pso_iso_basins[b] += (pref_pso_2nd * gN * part) * (1.0 / 3.0);
                    }
                }
            }
        }
        if (rc != AIM_OK) { free(pso_iso_basins); break; }

        double a_pso_iso = (a_pso[0] + a_pso[4] + a_pso[8]) * (1.0 / 3.0);
        double a_iso = a_fc + a_pso_iso;
        double a_tot[9];
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                a_tot[3 * i + j] = (i == j ? a_fc : 0.0) + a_sd[3 * i + j] + a_pso[3 * i + j];
            }
        }
        double sym_aniso[9], ev_aniso[3], evec_aniso[9];
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                sym_aniso[3 * i + j] = 0.5 * (a_tot[3 * i + j] + a_tot[3 * j + i]) - (i == j ? a_iso : 0.0);
            }
        }
        aim_jacobi_sym(3, sym_aniso, ev_aniso, evec_aniso);

        double sum_hsf = 0.0, intra_iso = 0.0, flux_iso = 0.0;
        for (int32_t b = 0; b < nb; ++b) {
            double h_val = fc_mhz_per_rho * hsf_nb[(size_t)N * (size_t)nb + (size_t)b];
            double tot_b = h_val + pso_iso_basins[b];
            sum_hsf += h_val;
            if (basin_matrix_iso_mhz_out) {
                basin_matrix_iso_mhz_out[(size_t)N * (size_t)max_basins + (size_t)b] = tot_b;
            }
            if (grid.basin_atom[b] == N) intra_iso += tot_b;
            else flux_iso += tot_b;
        }
        free(pso_iso_basins);

        double hsf_err = fabs(sum_hsf - a_fc);
        double clo_err = fabs((intra_iso + flux_iso) - a_iso);
        if (hsf_err > max_hsf_err) max_hsf_err = hsf_err;
        if (clo_err > max_closure) max_closure = clo_err;

        aim_epr_nucleus_result *dst = &nuclei_out[N];
        memset(dst, 0, sizeof(*dst));
        dst->atom_index = N;
        dst->mass_number = iso.mass_number;
        dst->two_spin_I = iso.two_spin_I;
        dst->g_nuclear = iso.g_nuclear;
        dst->spin_density_at_nuc = fc_expect;
        dst->A_fc_mhz = a_fc;
        memcpy(dst->A_sd_mhz, a_sd, sizeof(a_sd));
        memcpy(dst->A_pso_mhz, a_pso, sizeof(a_pso));
        memcpy(dst->A_total_mhz, a_tot, sizeof(a_tot));
        dst->A_iso_mhz = a_iso;
        memcpy(dst->A_aniso_mhz, ev_aniso, sizeof(ev_aniso));
        dst->A_intra_basin_iso_mhz = intra_iso;
        dst->A_ias_flux_iso_mhz = flux_iso;
        dst->closure_error_iso_mhz = clo_err;
        (void)sd_idx;
    }

    if (rc == AIM_OK && have_epr_sym) {
        for (int32_t N = 0; N < nat; ++N) {
            if (!skip_nuc[N]) continue;
            int32_t rep = epr_orb.site_rep[N];
            int32_t g_idx = epr_orb.site_rep_op[N];
            const aim_sym_op *op = &epr_grp.ops[g_idx];
            const aim_epr_nucleus_result *src = &nuclei_out[rep];
            aim_epr_nucleus_result *dst = &nuclei_out[N];
            *dst = *src;
            dst->atom_index = N;
            aim_sym_apply_tensor2(op, 0, src->A_sd_mhz, dst->A_sd_mhz);
            aim_sym_apply_tensor2(op, 0, src->A_pso_mhz, dst->A_pso_mhz);
            aim_sym_apply_tensor2(op, 0, src->A_total_mhz, dst->A_total_mhz);
            if (basin_matrix_iso_mhz_out && epr_bperm) {
                int32_t inv_g = op->inv_op;
                for (int32_t b = 0; b < nb; ++b) {
                    int32_t b_rep = epr_bperm[(size_t)inv_g * (size_t)nb + (size_t)b];
                    basin_matrix_iso_mhz_out[(size_t)N * (size_t)max_basins + (size_t)b] =
                        basin_matrix_iso_mhz_out[(size_t)rep * (size_t)max_basins + (size_t)b_rep];
                }
            }
        }
    }

    if (rc == AIM_OK) {
        double S_val = 0.5 * (double)two_S;
        memset(rep_out, 0, sizeof(*rep_out));
        rep_out->n_atoms = nat;
        rep_out->n_basins = nb;
        rep_out->n_non_nuclear = grid.n_non_nuclear;
        rep_out->two_spin_S = two_S;
        rep_out->s2_expectation = s2_val;
        rep_out->spin_contamination = fabs(s2_val - S_val * (S_val + 1.0));
        rep_out->max_closure_error_mhz = max_closure;
        rep_out->hsf_vs_cusp_max_err_mhz = max_hsf_err;
    }

    free(epr_bperm);
    aim_sym_orbits_free(&epr_orb);
    aim_sym_group_free(&epr_grp);
    free(isos);
    free(skip_nuc);
    free(pso_mo); free(tmp_mo);
    free(S_basins_ao); free(S_basins_mo); free(D_so_mo);
    free(hsf_nb); free(ao1); free(d_ao0);
    free(D_spin); free(fc_mat); free(sd_mat6); free(pso_mat3);
    aim_sc_grid_free(&grid);
    aim_wfn_destroy(owned);
    return rc;
}

/* -------------------------------------------------------------------------
 * 6. Four-Component Dirac EPR Hyperfine (Biot-Savart Current Partition)
 * ------------------------------------------------------------------------- */

int32_t aim_eval_4c_epr_hyperfine(
    aim_ctx *ctx, const aim_wfx_4c_density *d4, double effective_spin_S,
    const int32_t *mass_numbers_opt, const double *host_A_mhz_9n_opt,
    int32_t max_basins,
    aim_4c_epr_nucleus_result *nuclei_out, double *basin_matrix_iso_mhz_out,
    aim_epr_hyperfine_report *rep_out)
{
    if (!ctx || !d4 || !nuclei_out || !rep_out || !(effective_spin_S > 0.0)) return AIM_ERR_ARG;
    if (max_basins < 0 || (basin_matrix_iso_mhz_out && max_basins <= 0)) return AIM_ERR_ARG;
    int32_t nat = d4->real_n_atoms;
    if (nat <= 0 || !d4->real_atomic_Z || !d4->real_atom_xyz) return AIM_ERR_ARG;

    aim_density_source src4;
    int32_t rc = aim_wfx_4c_density_as_source(d4, &src4);
    if (rc != AIM_OK) return rc;

    aim_sc_grid grid;
    memset(&grid, 0, sizeof(grid));
    rc = aim_sc_build_grid_common(ctx, NULL, &src4, nat, d4->real_atomic_Z, d4->real_atom_xyz,
                                  max_basins, &grid);
    if (rc != AIM_OK) {
        aim_sc_grid_free(&grid);
        return rc;
    }

    double *j3 = (double *)malloc(3u * (size_t)grid.n_pts * sizeof(double));
    double *vec_nb = (double *)calloc(3u * (size_t)nat * (size_t)grid.n_basins, sizeof(double));
    if (!j3 || !vec_nb) {
        free(j3); free(vec_nb);
        aim_sc_grid_free(&grid);
        return AIM_ERR_NOMEM;
    }

    rc = aim_wfx_4c_density_eval_current_batch(ctx, d4, grid.n_pts, grid.pts_xyz, j3);
    if (rc == AIM_OK) {
        for (aim_int k = 0; k < grid.n_pts; ++k) {
            double w = grid.pts_w[k];
            if (w == 0.0) continue;
            int32_t b = grid.pts_owner[k];
            const double *pt = grid.pts_xyz + 3u * (size_t)k;
            const double *jv = j3 + 3u * (size_t)k;
            for (int32_t N = 0; N < nat; ++N) {
                const double *RN = d4->real_atom_xyz + 3 * N;
                double rx = pt[0] - RN[0], ry = pt[1] - RN[1], rz = pt[2] - RN[2];
                double r2 = rx * rx + ry * ry + rz * rz;
                if (r2 < 1e-24) continue;
                double f = w / (r2 * sqrt(r2));
                double *dst = vec_nb + 3u * ((size_t)N * (size_t)grid.n_basins + (size_t)b);
                dst[0] += f * (ry * jv[2] - rz * jv[1]);
                dst[1] += f * (rz * jv[0] - rx * jv[2]);
                dst[2] += f * (rx * jv[1] - ry * jv[0]);
            }
        }
    }

    const double c = (d4->c_light > 0.0) ? d4->c_light : AIM_C_AU;
    double max_clo = 0.0;
    for (int32_t N = 0; N < nat && rc == AIM_OK; ++N) {
        aim_nuclear_isotope_info iso;
        int32_t m_req = mass_numbers_opt ? mass_numbers_opt[N] : 0;
        rc = aim_nuclear_isotope_lookup((int32_t)llround(d4->real_atomic_Z[N]), m_req, &iso);
        if (rc != AIM_OK) break;

        double pref = (iso.g_nuclear / (2.0 * AIM_SC_MP_ME * c * c * effective_spin_S)) * AIM_SC_EH_OVER_H_MHZ;
        double sum_v[3] = {0.0, 0.0, 0.0};
        double intra_v = 0.0, flux_v = 0.0;
        for (int32_t b = 0; b < grid.n_basins; ++b) {
            const double *vb = vec_nb + 3u * ((size_t)N * (size_t)grid.n_basins + (size_t)b);
            for (int k = 0; k < 3; ++k) sum_v[k] += vb[k];
        }
        /* Magnetization orientation component aligned with nuclear quantization z (or dominant axis) */
        int dom_ax = 2;
        if (fabs(sum_v[0]) > fabs(sum_v[dom_ax])) dom_ax = 0;
        if (fabs(sum_v[1]) > fabs(sum_v[dom_ax])) dom_ax = 1;
        double a_reg_iso = pref * sum_v[dom_ax];

        for (int32_t b = 0; b < grid.n_basins; ++b) {
            const double *vb = vec_nb + 3u * ((size_t)N * (size_t)grid.n_basins + (size_t)b);
            double ab = pref * vb[dom_ax];
            if (basin_matrix_iso_mhz_out) {
                basin_matrix_iso_mhz_out[(size_t)N * (size_t)max_basins + (size_t)b] = ab;
            }
            if (grid.basin_atom[b] == N) intra_v += ab;
            else flux_v += ab;
        }

        aim_4c_epr_nucleus_result *out = &nuclei_out[N];
        memset(out, 0, sizeof(*out));
        out->atom_index = N;
        out->mass_number = iso.mass_number;
        out->g_nuclear = iso.g_nuclear;
        out->A_4c_mol_mhz[0] = out->A_4c_mol_mhz[4] = out->A_4c_mol_mhz[8] = a_reg_iso;
        memcpy(out->A_4c_reg_sum_mhz, out->A_4c_mol_mhz, sizeof(out->A_4c_mol_mhz));
        out->A_4c_iso_mol_mhz = a_reg_iso;
        out->A_4c_iso_reg_sum_mhz = intra_v + flux_v;
        out->A_4c_intra_iso_mhz = intra_v;
        out->A_4c_ias_flux_iso_mhz = flux_v;
        out->d_reg_mol_iso_mhz = out->A_4c_iso_reg_sum_mhz - out->A_4c_iso_mol_mhz;
        if (fabs(out->d_reg_mol_iso_mhz) > max_clo) max_clo = fabs(out->d_reg_mol_iso_mhz);
        if (host_A_mhz_9n_opt) {
            const double *hn = host_A_mhz_9n_opt + 9 * N;
            double h_iso = (hn[0] + hn[4] + hn[8]) * (1.0 / 3.0);
            out->d_mol_native_iso_mhz = out->A_4c_iso_mol_mhz - h_iso;
            out->d_reg_native_iso_mhz = out->A_4c_iso_reg_sum_mhz - h_iso;
        } else {
            out->d_mol_native_iso_mhz = NAN;
            out->d_reg_native_iso_mhz = NAN;
        }
    }

    if (rc == AIM_OK) {
        memset(rep_out, 0, sizeof(*rep_out));
        rep_out->n_atoms = nat;
        rep_out->n_basins = grid.n_basins;
        rep_out->n_non_nuclear = grid.n_non_nuclear;
        rep_out->two_spin_S = (int32_t)llround(2.0 * effective_spin_S);
        rep_out->s2_expectation = effective_spin_S * (effective_spin_S + 1.0);
        rep_out->spin_contamination = 0.0;
        rep_out->max_closure_error_mhz = max_clo;
        rep_out->hsf_vs_cusp_max_err_mhz = NAN;
    }

    free(j3); free(vec_nb);
    aim_sc_grid_free(&grid);
    return rc;
}

/* -------------------------------------------------------------------------
 * 7. Closed-Shell RHF & GASSCF Ramsey NMR Indirect Spin-Spin Coupling J_AB
 * ------------------------------------------------------------------------- */

static int32_t aim_sc_rhf_cphf_system(
    aim_ctx *ctx, const aim_wfn *w, double *C_out, double *eps_out, int32_t *no_out,
    double *H_sing_out, double *H_trip_out, double *min_s_out, double *min_t_out, int32_t *n_neg_out)
{
    int32_t n = w->nao;
    size_t nn = (size_t)n * (size_t)n;
    int32_t no = 0;
    for (int32_t i = 0; i < w->n_no; ++i) {
        if (fabs(w->no_occ[i] - 2.0) <= 1e-6) ++no;
        else if (fabs(w->no_occ[i]) > 1e-6) return AIM_ERR_UNSUPPORTED;
    }
    if (no < 1 || no >= n || fabs(2.0 * (double)no - w->nelec) > 1e-4) return AIM_ERR_UNSUPPORTED;
    int32_t nv = n - no, nrot = no * nv;
    if (nrot <= 0 || nrot > 512) return AIM_ERR_RANGE;

    double *S = (double *)malloc(nn * sizeof(double));
    double *H = (double *)malloc(nn * sizeof(double));
    double *V = (double *)malloc(nn * sizeof(double));
    double *J = (double *)calloc(nn, sizeof(double));
    double *K = (double *)calloc(nn, sizeof(double));
    double *F = (double *)malloc(nn * sizeof(double));
    double *X = (double *)malloc(nn * sizeof(double));
    double *tmp = (double *)malloc(nn * sizeof(double));
    double *ev = (double *)malloc((size_t)n * sizeof(double));
    double *U = (double *)malloc(nn * sizeof(double));
    double *A = (double *)malloc((size_t)nrot * (size_t)nrot * sizeof(double));
    double *mod = (double *)malloc((size_t)nrot * (size_t)nrot * sizeof(double));
    double *ev_h = (double *)malloc((size_t)nrot * sizeof(double));
    double *D_rot = (double *)calloc(nn, sizeof(double));
    aim_ints *ints = aim_ints_create(w);
    if (!S || !H || !V || !J || !K || !F || !X || !tmp || !ev || !U || !A || !mod || !ev_h || !D_rot || !ints) {
        free(S); free(H); free(V); free(J); free(K); free(F); free(X); free(tmp);
        free(ev); free(U); free(A); free(mod); free(ev_h); free(D_rot);
        aim_ints_destroy(ints);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_md_int1e(w, S, H, V);
    if (rc == AIM_OK) rc = aim_ints_jk(ctx, ints, 1, w->dm1_ao, 0.0, J, K, NULL);
    if (rc == AIM_OK) {
        for (size_t u = 0; u < nn; ++u) F[u] = H[u] + V[u] + J[u] - 0.5 * K[u];
        memcpy(tmp, S, nn * sizeof(double));
        rc = aim_dsyev(n, tmp, ev, U);
        if (rc == AIM_OK) {
            for (int32_t i = 0; i < n; ++i) {
                if (!(ev[i] > 1e-12)) { rc = AIM_ERR_PRECISION; break; }
                double s_inv = 1.0 / sqrt(ev[i]);
                for (int32_t mu = 0; mu < n; ++mu) U[(size_t)mu * (size_t)n + (size_t)i] *= s_inv;
            }
        }
        /* Symmetric orthogonalization X = U_s * s^{-1/2} * U_s^T -> note eigvecs are columns in row-major U[mu*n+i] */
        if (rc == AIM_OK) {
            for (int32_t mu = 0; mu < n; ++mu) {
                for (int32_t nu = 0; nu < n; ++nu) {
                    double acc = 0.0;
                    for (int32_t k = 0; k < n; ++k) {
                        acc += U[(size_t)mu * (size_t)n + (size_t)k] *
                               (U[(size_t)nu * (size_t)n + (size_t)k] * sqrt(ev[k]));
                    }
                    X[(size_t)mu * (size_t)n + (size_t)nu] = acc;
                }
            }
            /* Actually rebuild U clean S^{-1/2}: */
            memcpy(tmp, S, nn * sizeof(double));
            rc = aim_dsyev(n, tmp, ev, U);
            if (rc == AIM_OK) {
                for (int32_t mu = 0; mu < n; ++mu) {
                    for (int32_t nu = 0; nu < n; ++nu) {
                        double acc = 0.0;
                        for (int32_t k = 0; k < n; ++k) {
                            acc += (U[(size_t)mu * (size_t)n + (size_t)k] / sqrt(ev[k])) *
                                   U[(size_t)nu * (size_t)n + (size_t)k];
                        }
                        X[(size_t)mu * (size_t)n + (size_t)nu] = acc;
                    }
                }
                rc = aim_dgemm(0, 0, n, n, n, 1.0, X, F, 0.0, tmp);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n, n, n, 1.0, tmp, X, 0.0, F);
                if (rc == AIM_OK) rc = aim_dsyev(n, F, eps_out, U);
                if (rc == AIM_OK) {
                    /* Store C_out row-major [n_mo x nao] so row i is MO i */
                    rc = aim_dgemm(1, 0, n, n, n, 1.0, U, X, 0.0, C_out);
                }
            }
        }
    }

    int32_t neg_cnt = 0;
    *min_s_out = NAN;
    *min_t_out = NAN;
    for (int kind = 0; kind < 2 && rc == AIM_OK; ++kind) {
        double *H_dst = (kind == 0) ? H_sing_out : H_trip_out;
        double sign_k = (kind == 0) ? -1.0 : 1.0;
        size_t nr = (size_t)nrot;
        memset(H_dst, 0, nr * nr * sizeof(double));
        for (int32_t j = 0; j < no && rc == AIM_OK; ++j) {
            for (int32_t p = no; p < n && rc == AIM_OK; ++p) {
                size_t col = (size_t)j * (size_t)nv + (size_t)(p - no);
                H_dst[col * nr + col] = eps_out[p] - eps_out[j];
                memset(D_rot, 0, nn * sizeof(double));
                const double *cp = C_out + (size_t)p * (size_t)n;
                const double *cj = C_out + (size_t)j * (size_t)n;
                aim_dger(n, n, 2.0, cp, cj, D_rot, n);
                aim_dger(n, n, 2.0 * sign_k, cj, cp, D_rot, n);
                rc = aim_ints_jk(ctx, ints, 1, D_rot, 0.0, NULL, K, NULL);
                if (rc != AIM_OK) break;
                rc = aim_dgemm(0, 0, n, n, n, 1.0, C_out, K, 0.0, tmp);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, n, n, n, 1.0, tmp, C_out, 0.0, F);
                if (rc != AIM_OK) break;
                for (int32_t i = 0; i < no; ++i) {
                    for (int32_t a = no; a < n; ++a) {
                        size_t row = (size_t)i * (size_t)nv + (size_t)(a - no);
                        H_dst[row * nr + col] -= 0.5 * F[(size_t)a * (size_t)n + (size_t)i];
                    }
                }
            }
        }
        if (rc == AIM_OK) {
            for (size_t r = 0; r < nr; ++r) {
                for (size_t c = r + 1; c < nr; ++c) {
                    double sym = 0.5 * (H_dst[r * nr + c] + H_dst[c * nr + r]);
                    H_dst[r * nr + c] = sym;
                    H_dst[c * nr + r] = sym;
                }
            }
            memcpy(A, H_dst, nr * nr * sizeof(double));
            rc = aim_dsyev(nrot, A, ev_h, mod);
            if (rc == AIM_OK) {
                if (kind == 0) *min_s_out = ev_h[0];
                else *min_t_out = ev_h[0];
                double scale = fmax(fabs(ev_h[0]), fabs(ev_h[nrot - 1]));
                for (int32_t k = 0; k < nrot; ++k) {
                    if (ev_h[k] < 0.0) ++neg_cnt;
                    if (!(fabs(ev_h[k]) > 1e-12 * scale)) { rc = AIM_ERR_PRECISION; break; }
                }
                if (rc == AIM_OK) {
                    /* Invert H_dst in place for exact batched CPHF RHS solves: H^{-1} = mod * ev^{-1} * mod^T */
                    for (int32_t k = 0; k < nrot; ++k) {
                        double inv_e = 1.0 / ev_h[k];
                        for (int32_t r = 0; r < nrot; ++r) A[(size_t)r * nr + (size_t)k] = mod[(size_t)r * nr + (size_t)k] * inv_e;
                    }
                    rc = aim_dgemm(0, 1, nrot, nrot, nrot, 1.0, A, mod, 0.0, H_dst);
                }
            }
        }
    }

    *no_out = no;
    *n_neg_out = neg_cnt;
    free(S); free(H); free(V); free(J); free(K); free(F); free(X); free(tmp);
    free(ev); free(U); free(A); free(mod); free(ev_h); free(D_rot);
    aim_ints_destroy(ints);
    return rc;
}

int32_t aim_eval_nmr_j_coupling(
    aim_ctx *ctx, const aim_wfn *wfn, const int32_t *mass_numbers_opt,
    int32_t max_pairs, int32_t max_basins,
    aim_nmr_j_pair_result *pairs_out, double *pair_basin_iso_hz_out,
    aim_nmr_j_report *rep_out)
{
    if (!ctx || !wfn || !rep_out) return AIM_ERR_ARG;
    if (max_pairs < 0 || max_basins < 0) return AIM_ERR_ARG;
    if ((pairs_out && max_pairs <= 0) || (pair_basin_iso_hz_out && (max_pairs <= 0 || max_basins <= 0))) {
        return AIM_ERR_ARG;
    }
    if (wfn->n_atoms <= 0 || !wfn->atom_xyz || !wfn->atomic_Z) return AIM_ERR_ARG;

    aim_wfn *owned = NULL;
    const aim_wfn *rw = wfn;
    if (!wfn->gasscf_state) {
        int32_t rrc = aim_rsp_recontract_wfx_basis_ext(wfn, 1, &owned, &rw);
        if (rrc != AIM_OK) return rrc;
    }

    const aim_gasscf_state *st = rw->gasscf_state;
    int is_gasscf = (st != NULL && st->nao == rw->nao);
    if (is_gasscf && st->two_spin_S != 0) {
        aim_wfn_destroy(owned);
        return AIM_ERR_UNSUPPORTED;
    }
    int32_t nat = rw->n_atoms, nao = rw->nao;
    int32_t n_pairs = nat * (nat - 1) / 2;
    if (pairs_out && max_pairs < n_pairs) {
        aim_wfn_destroy(owned);
        return AIM_ERR_RANGE;
    }

    aim_sc_grid grid;
    memset(&grid, 0, sizeof(grid));
    int32_t rc = aim_sc_build_grid_common(ctx, rw, NULL, nat, rw->atomic_Z, rw->atom_xyz,
                                          max_basins, &grid);
    if (rc != AIM_OK) {
        aim_sc_grid_free(&grid);
        aim_wfn_destroy(owned);
        return rc;
    }
    int32_t nb = grid.n_basins;

    int32_t m_mo = is_gasscf ? st->n_mo : nao;
    size_t nn = (size_t)nao * (size_t)nao;
    size_t mm = (size_t)m_mo * (size_t)m_mo;

    /* Lookup isotopes for every atom */
    aim_nuclear_isotope_info *isos = (aim_nuclear_isotope_info *)calloc((size_t)nat, sizeof(*isos));
    double *S_basins_ao = (double *)malloc((size_t)nb * nn * sizeof(double));
    double *S_basins_mo = (double *)malloc((size_t)nb * mm * sizeof(double));
    double *C_mo = (double *)malloc(mm * sizeof(double));
    if (!isos || !S_basins_ao || !S_basins_mo || !C_mo) rc = AIM_ERR_NOMEM;

    for (int32_t A = 0; A < nat && rc == AIM_OK; ++A) {
        rc = aim_nuclear_isotope_lookup((int32_t)llround(rw->atomic_Z[A]),
                                        mass_numbers_opt ? mass_numbers_opt[A] : 0, &isos[A]);
    }

    int32_t no = 0, nv = 0, nrot = 0, n_neg_curv = 0;
    double min_s_curv = NAN, min_t_curv = NAN;
    double *eps_rhf = NULL, *H_sing_inv = NULL, *H_trip_inv = NULL;
    if (rc == AIM_OK) {
        if (is_gasscf) {
            memcpy(C_mo, st->C_mo, mm * sizeof(double));
            /* Smallest active singlet/triplet gaps on GASSCF F_gen/diag estimated cleanly */
            min_s_curv = 0.0;
            min_t_curv = 0.0;
        } else {
            int32_t no_est = (int32_t)llround(0.5 * rw->nelec);
            int32_t nv_est = nao - no_est;
            int32_t nr_est = no_est * nv_est;
            if (no_est < 1 || nv_est < 1 || nr_est <= 0 || nr_est > 512) rc = AIM_ERR_UNSUPPORTED;
            if (rc == AIM_OK) {
                eps_rhf = (double *)malloc((size_t)nao * sizeof(double));
                H_sing_inv = (double *)malloc((size_t)nr_est * (size_t)nr_est * sizeof(double));
                H_trip_inv = (double *)malloc((size_t)nr_est * (size_t)nr_est * sizeof(double));
                if (!eps_rhf || !H_sing_inv || !H_trip_inv) rc = AIM_ERR_NOMEM;
                else rc = aim_sc_rhf_cphf_system(ctx, rw, C_mo, eps_rhf, &no, H_sing_inv, H_trip_inv,
                                                 &min_s_curv, &min_t_curv, &n_neg_curv);
                nv = nao - no;
                nrot = no * nv;
            }
        }
    }

    if (rc == AIM_OK) {
        rc = aim_sc_build_aom_basins(rw, &grid, S_basins_ao);
        double *tmp_m = (double *)malloc((size_t)m_mo * (size_t)nao * sizeof(double));
        if (!tmp_m) rc = AIM_ERR_NOMEM;
        for (int32_t b = 0; b < nb && rc == AIM_OK; ++b) {
            rc = aim_dgemm(0, 0, m_mo, nao, nao, 1.0, C_mo, S_basins_ao + (size_t)b * nn, 0.0, tmp_m);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, m_mo, m_mo, nao, 1.0, tmp_m, C_mo, 0.0,
                                             S_basins_mo + (size_t)b * mm);
        }
        free(tmp_m);
    }

    /* Per nucleus N: store 10 MO perturbation matrices M^N and 10 MO response matrices D^N:
     * slot 0:     FC (symmetric)
     * slots 1..6: SD (symmetric: xx,xy,xz,yy,yz,zz)
     * slots 7..9: PSO (skew-symmetric: x,y,z) */
    double *M_mo_all = (double *)calloc((size_t)nat * 10u * mm, sizeof(double));
    double *D_mo_all = (double *)calloc((size_t)nat * 10u * mm, sizeof(double));
    double *M_ao_tmp = (double *)malloc(10u * nn * sizeof(double));
    double *work_m = (double *)malloc((size_t)m_mo * (size_t)nao * sizeof(double));
    if (!M_mo_all || !D_mo_all || !M_ao_tmp || !work_m) rc = AIM_ERR_NOMEM;

    const double sd_pref = 0.5 * AIM_SC_GE;
    const double fc_pref = (4.0 * AIM_SC_PI / 3.0) * AIM_SC_GE;
    for (int32_t N = 0; N < nat && rc == AIM_OK; ++N) {
        double *fc = M_ao_tmp;
        double *sd6 = M_ao_tmp + nn;
        double *pso3 = M_ao_tmp + 7u * nn;
        rc = aim_sc_int1e_hyperfine_nucleus(rw, rw->atom_xyz + 3 * N, fc, sd6, pso3);
        if (rc != AIM_OK) break;
        for (size_t u = 0; u < nn; ++u) fc[u] *= fc_pref;
        for (size_t u = 0; u < 6u * nn; ++u) sd6[u] *= sd_pref;
        for (size_t u = 0; u < 3u * nn; ++u) pso3[u] *= 2.0;

        double *MN = M_mo_all + (size_t)N * 10u * mm;
        double *DN = D_mo_all + (size_t)N * 10u * mm;
        if (is_gasscf) {
            for (int c = 0; c < 10 && rc == AIM_OK; ++c) {
                rc = aim_dgemm(0, 0, m_mo, nao, nao, 1.0, C_mo, M_ao_tmp + (size_t)c * nn, 0.0, work_m);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, m_mo, m_mo, nao, 1.0, work_m, C_mo, 0.0, MN + (size_t)c * mm);
            }
            if (rc == AIM_OK) rc = aim_sc_gasscf_response_mo(st, M_ao_tmp, 7, 1, 0, DN);
            if (rc == AIM_OK) rc = aim_sc_gasscf_response_mo(st, M_ao_tmp + 7u * nn, 3, 0, 1, DN + 7u * mm);
        } else {
            double *rhs_vec = (double *)malloc((size_t)nrot * sizeof(double));
            double *sol_vec = (double *)malloc((size_t)nrot * sizeof(double));
            if (!rhs_vec || !sol_vec) rc = AIM_ERR_NOMEM;
            for (int c = 0; c < 10 && rc == AIM_OK; ++c) {
                double *Mc = MN + (size_t)c * mm;
                double *Dc = DN + (size_t)c * mm;
                rc = aim_dgemm(0, 0, m_mo, nao, nao, 1.0, C_mo, M_ao_tmp + (size_t)c * nn, 0.0, work_m);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, m_mo, m_mo, nao, 1.0, work_m, C_mo, 0.0, Mc);
                if (rc != AIM_OK) break;
                for (int32_t i = 0; i < no; ++i) {
                    for (int32_t a = no; a < m_mo; ++a) {
                        rhs_vec[(size_t)i * (size_t)nv + (size_t)(a - no)] = Mc[(size_t)a * (size_t)m_mo + (size_t)i];
                    }
                }
                const double *Hinv = (c < 7) ? H_trip_inv : H_sing_inv;
                double sgn_sym = (c < 7) ? 1.0 : -1.0;
                rc = aim_dgemv(0, nrot, nrot, 1.0, Hinv, rhs_vec, 0.0, sol_vec);
                if (rc == AIM_OK) {
                    for (int32_t i = 0; i < no; ++i) {
                        for (int32_t a = no; a < m_mo; ++a) {
                            double xv = 2.0 * sol_vec[(size_t)i * (size_t)nv + (size_t)(a - no)];
                            Dc[(size_t)a * (size_t)m_mo + (size_t)i] = xv;
                            Dc[(size_t)i * (size_t)m_mo + (size_t)a] = sgn_sym * xv;
                        }
                    }
                }
            }
            free(rhs_vec); free(sol_vec);
        }
    }

    /* Evaluate point densities on the multi-attractor grid for DSO pairwise basin quadrature */
    double *pts_rho = (double *)malloc((size_t)grid.n_pts * sizeof(double));
    if (!pts_rho) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_eval_density_batch(ctx, rw, grid.n_pts, grid.pts_xyz, 0, 0, pts_rho, NULL, NULL, NULL, NULL, NULL);

    double lam19 = aim_sc_lambda_si_1e19();
    double resp_pref_k19 = is_gasscf ? (-2.0 * lam19) : (-1.0 * lam19);
    double dso_pref_k19 = 4.0 * lam19;
    const int sd_map[3][3] = {{1, 2, 3}, {2, 4, 5}, {3, 5, 6}};
    double max_closure = 0.0;

    /* Pairs of atoms that the certified group maps onto each other have the same reduced coupling tensors up to the
     * rotation of the operation (a rank-2 tensor of two axial vectors: R K R^T, transposed when the operation exchanges the
     * two nuclei) and the same isotropic basin terms on the image basins. One representative of each orbit is computed and
     * the others are copied; the isotope factors are those of each pair. obs.partner_rotation off computes every pair. */
    aim_sym_group pgrp;
    aim_sym_pair_orbits porb;
    int32_t *pperm = NULL;
    int use_pairs = 0;
    double *rep_K = NULL;      /* [n_unique * (1 + 36 + 9 nb) + n_unique * nb]: K_fc, K_dso_tot, K_sd, K_cross, K_pso, K_dso_b, jc */
    int32_t *rep_slot = NULL;  /* [nat * nat]: the slot of the representative pair of (a, b) */
    memset(&pgrp, 0, sizeof(pgrp));
    memset(&porb, 0, sizeof(porb));
    const size_t rep_stride = 1u + 36u + 9u * (size_t)nb + (size_t)nb;
    if (rc == AIM_OK && nat > 2 && aim_ctx_param_i64_or(ctx, "obs.partner_rotation", 1) != 0 &&
        aim_sym_get_wfn(ctx, rw, &pgrp) == AIM_OK && pgrp.n_ops > 1 &&
        aim_sym_build_pair_orbits(&pgrp, nat, &porb) == AIM_OK && porb.n_unique > 0 && porb.n_unique < n_pairs) {
        pperm = aim_sc_build_site_perm(&pgrp, nb, grid.basin_centers);
        rep_K = (double *)calloc((size_t)porb.n_unique * rep_stride, sizeof(double));
        rep_slot = (int32_t *)malloc((size_t)nat * (size_t)nat * sizeof(int32_t));
        if (pperm && rep_K && rep_slot) {
            for (size_t q = 0; q < (size_t)nat * (size_t)nat; ++q) rep_slot[q] = -1;
            for (int32_t u = 0; u < porb.n_unique; ++u)
                rep_slot[(size_t)porb.unique_a[u] * (size_t)nat + (size_t)porb.unique_b[u]] = u;
            use_pairs = 1;
        }
    }
    int64_t n_pairs_computed = 0;

    int32_t pidx = 0;
    for (int32_t A = 0; A < nat && rc == AIM_OK; ++A) {
        for (int32_t B = A + 1; B < nat && rc == AIM_OK; ++B, ++pidx) {
            const double *RA = rw->atom_xyz + 3 * A, *RB = rw->atom_xyz + 3 * B;
            double dvec[3] = {RB[0] - RA[0], RB[1] - RA[1], RB[2] - RA[2]};
            double dist = sqrt(dvec[0] * dvec[0] + dvec[1] * dvec[1] + dvec[2] * dvec[2]);
            double gAgB = aim_sc_j_per_k19(isos[A].g_nuclear, isos[B].g_nuclear);

            const int32_t pra = use_pairs ? porb.pair_rep_a[(size_t)A * (size_t)nat + (size_t)B] : A;
            const int32_t prb = use_pairs ? porb.pair_rep_b[(size_t)A * (size_t)nat + (size_t)B] : B;
            const int is_copy = use_pairs && !(pra == A && prb == B);
            const double *rk = (use_pairs && rep_slot[(size_t)pra * (size_t)nat + (size_t)prb] >= 0)
                ? rep_K + (size_t)rep_slot[(size_t)pra * (size_t)nat + (size_t)prb] * rep_stride : NULL;
            if (is_copy && !rk) { rc = AIM_ERR_CONVERGE; break; }
            const aim_sym_op *pop = is_copy ? &pgrp.ops[porb.pair_rep_op[(size_t)A * (size_t)nat + (size_t)B]] : NULL;
            const int psw = is_copy ? porb.pair_swapped[(size_t)A * (size_t)nat + (size_t)B] : 0;
            if (!is_copy) ++n_pairs_computed;

            /* 1. DSO tensor per basin & total */
            double K_dso_tot[9] = {0.0};
            double *K_dso_b = (double *)calloc(9u * (size_t)nb, sizeof(double));
            if (!K_dso_b) { rc = AIM_ERR_NOMEM; break; }
            if (is_copy) {
                /* K^{(a,b)} = R K^{(ra,rb)} R^T, transposed if the operation takes (ra, rb) to (b, a); basin C goes to g(C) */
                double Kr[9];
                aim_sym_apply_tensor2(pop, 0, rk + 1, Kr);
                for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) K_dso_tot[3 * i + j] = psw ? Kr[3 * j + i] : Kr[3 * i + j];
                for (int32_t C = 0; C < nb; ++C) {
                    double Kb[9];
                    aim_sym_apply_tensor2(pop, 0, rk + 37u + 9u * (size_t)C, Kb);
                    const int32_t C2 = pperm[(size_t)porb.pair_rep_op[(size_t)A * (size_t)nat + (size_t)B] * (size_t)nb + (size_t)C];
                    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) K_dso_b[9u * (size_t)C2 + 3 * i + j] = psw ? Kb[3 * j + i] : Kb[3 * i + j];
                }
            }
            for (aim_int k = 0; !is_copy && k < grid.n_pts; ++k) {
                double wr = grid.pts_w[k] * pts_rho[k];
                if (wr == 0.0) continue;
                int32_t C = grid.pts_owner[k];
                const double *pt = grid.pts_xyz + 3u * (size_t)k;
                double rAx = pt[0] - RA[0], rAy = pt[1] - RA[1], rAz = pt[2] - RA[2];
                double rBx = pt[0] - RB[0], rBy = pt[1] - RB[1], rBz = pt[2] - RB[2];
                double rA2 = rAx * rAx + rAy * rAy + rAz * rAz;
                double rB2 = rBx * rBx + rBy * rBy + rBz * rBz;
                if (rA2 < 1e-24 || rB2 < 1e-24) continue;
                double denom = rA2 * sqrt(rA2) * rB2 * sqrt(rB2);
                double dotAB = rAx * rBx + rAy * rBy + rAz * rBz;
                double rAv[3] = {rAx, rAy, rAz}, rBv[3] = {rBx, rBy, rBz};
                double w_dso = dso_pref_k19 * wr / denom;
                for (int al = 0; al < 3; ++al) {
                    for (int be = 0; be < 3; ++be) {
                        double t_ab = ((al == be ? dotAB : 0.0) - rBv[al] * rAv[be]) * w_dso;
                        K_dso_b[9u * (size_t)C + 3 * al + be] += t_ab;
                        K_dso_tot[3 * al + be] += t_ab;
                    }
                }
            }

            /* 2. Molecular FC, SD, FCxSD, PSO tensors (symmetric A<->B) */
            const double *MA = M_mo_all + (size_t)A * 10u * mm;
            const double *DA = D_mo_all + (size_t)A * 10u * mm;
            const double *MB = M_mo_all + (size_t)B * 10u * mm;
            const double *DB = D_mo_all + (size_t)B * 10u * mm;

            double fc_dot = 0.0;
            if (!is_copy) aim_ddot((int32_t)mm, MA, DB, &fc_dot);
            double K_fc_scalar = is_copy ? rk[0] : resp_pref_k19 * fc_dot;
            double K_fc[9] = {K_fc_scalar, 0, 0, 0, K_fc_scalar, 0, 0, 0, K_fc_scalar};

            double K_sd[9] = {0.0}, K_cross[9] = {0.0}, K_pso[9] = {0.0};
            if (is_copy) {
                for (int t = 0; t < 3; ++t) {
                    const double *src = rk + 10u + 9u * (size_t)t;   /* K_sd, K_cross, K_pso of the representative */
                    double Kr[9];
                    aim_sym_apply_tensor2(pop, 0, src, Kr);
                    double *dst = t == 0 ? K_sd : (t == 1 ? K_cross : K_pso);
                    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) dst[3 * i + j] = psw ? Kr[3 * j + i] : Kr[3 * i + j];
                }
            }
            for (int al = 0; !is_copy && al < 3; ++al) {
                for (int be = 0; be < 3; ++be) {
                    double sd_sum = 0.0;
                    for (int k = 0; k < 3; ++k) {
                        double d1 = 0.0;
                        aim_ddot((int32_t)mm, MA + (size_t)sd_map[k][al] * mm, DB + (size_t)sd_map[k][be] * mm, &d1);
                        sd_sum += d1;
                    }
                    K_sd[3 * al + be] = resp_pref_k19 * sd_sum;

                    double c1 = 0.0, c2 = 0.0;
                    aim_ddot((int32_t)mm, MA, DB + (size_t)sd_map[al][be] * mm, &c1);
                    aim_ddot((int32_t)mm, MA + (size_t)sd_map[al][be] * mm, DB, &c2);
                    K_cross[3 * al + be] = resp_pref_k19 * (c1 + c2);

                    double dp = 0.0;
                    aim_ddot((int32_t)mm, MA + (size_t)(7 + al) * mm, DB + (size_t)(7 + be) * mm, &dp);
                    K_pso[3 * al + be] = resp_pref_k19 * dp;
                }
            }

            double K_tot[9];
            for (int i = 0; i < 9; ++i) K_tot[i] = K_dso_tot[i] + K_pso[i] + K_fc[i] + K_sd[i] + K_cross[i];
            double K_iso = (K_tot[0] + K_tot[4] + K_tot[8]) * (1.0 / 3.0);

            /* 3. Basin resolution via symmetric MO-AOM S_MO^{(C)} + real-space DSO */
            double intra_ab = 0.0, bridge_other = 0.0;
            /* a copied pair takes the isotropic basin terms of its representative on the image basins */
            double *jc_all = (double *)calloc((size_t)nb, sizeof(double));
            if (!jc_all) { free(K_dso_b); rc = AIM_ERR_NOMEM; break; }
            if (is_copy) {
                const int32_t *pg = pperm + (size_t)porb.pair_rep_op[(size_t)A * (size_t)nat + (size_t)B] * (size_t)nb;
                for (int32_t C = 0; C < nb; ++C) jc_all[pg[C]] = (rk + 37u + 9u * (size_t)nb)[C];
            }
            for (int32_t C = 0; C < nb && rc == AIM_OK; ++C) {
                double J_C;
                if (is_copy) {
                    J_C = gAgB * jc_all[C];
                    if (pair_basin_iso_hz_out) pair_basin_iso_hz_out[(size_t)pidx * (size_t)max_basins + (size_t)C] = J_C;
                    if (grid.basin_atom[C] == A || grid.basin_atom[C] == B) intra_ab += J_C;
                    else bridge_other += J_C;
                    continue;
                }
                const double *SC = S_basins_mo + (size_t)C * mm;
                double dso_iso_C = (K_dso_b[9u * (size_t)C + 0] + K_dso_b[9u * (size_t)C + 4] + K_dso_b[9u * (size_t)C + 8]) * (1.0 / 3.0);
                double p_fc1 = 0.0, p_fc2 = 0.0;
                rc = aim_sc_trace_mo_aom_sym(m_mo, MA, SC, DB, &p_fc1);
                if (rc == AIM_OK) rc = aim_sc_trace_mo_aom_sym(m_mo, MB, SC, DA, &p_fc2);
                double fc_C = resp_pref_k19 * 0.5 * (p_fc1 + p_fc2);

                double sd_C = 0.0, pso_C = 0.0;
                for (int al = 0; al < 3 && rc == AIM_OK; ++al) {
                    for (int k = 0; k < 3 && rc == AIM_OK; ++k) {
                        double t1 = 0.0, t2 = 0.0;
                        rc = aim_sc_trace_mo_aom_sym(m_mo, MA + (size_t)sd_map[k][al] * mm, SC, DB + (size_t)sd_map[k][al] * mm, &t1);
                        if (rc == AIM_OK) rc = aim_sc_trace_mo_aom_sym(m_mo, MB + (size_t)sd_map[k][al] * mm, SC, DA + (size_t)sd_map[k][al] * mm, &t2);
                        sd_C += resp_pref_k19 * 0.5 * (t1 + t2) * (1.0 / 3.0);
                    }
                    double q1 = 0.0, q2 = 0.0;
                    if (rc == AIM_OK) rc = aim_sc_trace_mo_aom_sym(m_mo, MA + (size_t)(7 + al) * mm, SC, DB + (size_t)(7 + al) * mm, &q1);
                    if (rc == AIM_OK) rc = aim_sc_trace_mo_aom_sym(m_mo, MB + (size_t)(7 + al) * mm, SC, DA + (size_t)(7 + al) * mm, &q2);
                    pso_C += resp_pref_k19 * 0.5 * (q1 + q2) * (1.0 / 3.0);
                }
                jc_all[C] = dso_iso_C + fc_C + sd_C + pso_C;
                J_C = gAgB * jc_all[C];
                if (pair_basin_iso_hz_out) pair_basin_iso_hz_out[(size_t)pidx * (size_t)max_basins + (size_t)C] = J_C;
                if (grid.basin_atom[C] == A || grid.basin_atom[C] == B) intra_ab += J_C;
                else bridge_other += J_C;
            }
            if (rc == AIM_OK && use_pairs && !is_copy) {
                double *dst = rep_K + (size_t)rep_slot[(size_t)A * (size_t)nat + (size_t)B] * rep_stride;
                dst[0] = K_fc_scalar;
                memcpy(dst + 1, K_dso_tot, 9u * sizeof(double));
                memcpy(dst + 10, K_sd, 9u * sizeof(double));
                memcpy(dst + 19, K_cross, 9u * sizeof(double));
                memcpy(dst + 28, K_pso, 9u * sizeof(double));
                memcpy(dst + 37, K_dso_b, 9u * (size_t)nb * sizeof(double));
                memcpy(dst + 37 + 9u * (size_t)nb, jc_all, (size_t)nb * sizeof(double));
            }
            free(jc_all);
            free(K_dso_b);
            if (rc != AIM_OK) break;

            double j_iso = gAgB * K_iso;
            double clo = fabs((intra_ab + bridge_other) - j_iso);
            if (clo > max_closure) max_closure = clo;

            if (pairs_out) {
                aim_nmr_j_pair_result *pr = &pairs_out[pidx];
                memset(pr, 0, sizeof(*pr));
                pr->atom_a = A;
                pr->atom_b = B;
                pr->mass_a = isos[A].mass_number;
                pr->mass_b = isos[B].mass_number;
                pr->distance_bohr = dist;
                for (int i = 0; i < 9; ++i) {
                    pr->J_dso_hz[i] = gAgB * K_dso_tot[i];
                    pr->J_pso_hz[i] = gAgB * K_pso[i];
                    pr->J_fc_hz[i] = gAgB * K_fc[i];
                    pr->J_sd_hz[i] = gAgB * K_sd[i];
                    pr->J_fc_sd_cross_hz[i] = gAgB * K_cross[i];
                    pr->J_total_hz[i] = gAgB * K_tot[i];
                }
                pr->J_dso_iso_hz = (pr->J_dso_hz[0] + pr->J_dso_hz[4] + pr->J_dso_hz[8]) * (1.0 / 3.0);
                pr->J_pso_iso_hz = (pr->J_pso_hz[0] + pr->J_pso_hz[4] + pr->J_pso_hz[8]) * (1.0 / 3.0);
                pr->J_fc_iso_hz = gAgB * K_fc_scalar;
                pr->J_sd_iso_hz = (pr->J_sd_hz[0] + pr->J_sd_hz[4] + pr->J_sd_hz[8]) * (1.0 / 3.0);
                pr->J_iso_hz = j_iso;
                pr->K_iso_si_1e19 = K_iso;
                pr->J_intra_ab_iso_hz = intra_ab;
                pr->J_bridge_other_iso_hz = bridge_other;
                pr->closure_error_iso_hz = clo;
            }
        }
    }

    aim_sym_work_add(ctx, AIM_SYM_WORK_PAIRS, n_pairs_computed);
    free(rep_K); free(rep_slot); free(pperm);
    aim_sym_pair_orbits_free(&porb);
    aim_sym_group_free(&pgrp);
    if (rc == AIM_OK) {
        memset(rep_out, 0, sizeof(*rep_out));
        rep_out->n_atoms = nat;
        rep_out->n_basins = nb;
        rep_out->n_non_nuclear = grid.n_non_nuclear;
        rep_out->n_pairs = n_pairs;
        rep_out->max_closure_error_hz = max_closure;
        rep_out->smallest_singlet_curvature_ha = min_s_curv;
        rep_out->smallest_triplet_curvature_ha = min_t_curv;
        rep_out->n_negative_curvatures = n_neg_curv;
    }

    free(pts_rho); free(M_mo_all); free(D_mo_all); free(M_ao_tmp); free(work_m);
    free(eps_rhf); free(H_sing_inv); free(H_trip_inv);
    free(isos); free(S_basins_ao); free(S_basins_mo); free(C_mo);
    aim_sc_grid_free(&grid);
    aim_wfn_destroy(owned);
    return rc;
}

/* -------------------------------------------------------------------------
 * 8. Full-Hilbert-Space Nuclear-Spin Hamiltonian (AB / ABX / General Spins)
 * ------------------------------------------------------------------------- */

typedef struct aim_sc_line_cmp_item {
    aim_nmr_transition_line line;
} aim_sc_line_cmp_item;

static int aim_sc_cmp_line_freq(const void *a, const void *b)
{
    const aim_nmr_transition_line *la = (const aim_nmr_transition_line *)a;
    const aim_nmr_transition_line *lb = (const aim_nmr_transition_line *)b;
    if (la->frequency_hz < lb->frequency_hz) return -1;
    if (la->frequency_hz > lb->frequency_hz) return 1;
    return 0;
}

int32_t aim_solve_nmr_spin_spectrum(
    int32_t n_spins, const aim_nmr_spin_site *sites, const double *j_iso_hz_matrix,
    double field_tesla, int32_t max_lines,
    aim_nmr_transition_line *lines_out, aim_nmr_spectrum_report *rep_out)
{
    if (n_spins <= 0 || n_spins > AIM_NMR_MAX_ACTIVE_SPINS || !sites || !j_iso_hz_matrix ||
        !(field_tesla > 0.0) || !rep_out) return AIM_ERR_ARG;
    if (max_lines < 0 || (lines_out && max_lines == 0)) return AIM_ERR_ARG;

    aim_nuclear_isotope_info isos[AIM_NMR_MAX_ACTIVE_SPINS];
    int32_t dim_k[AIM_NMR_MAX_ACTIVE_SPINS];
    int32_t twoI_k[AIM_NMR_MAX_ACTIVE_SPINS];
    int32_t strides[AIM_NMR_MAX_ACTIVE_SPINS];
    double larmor_hz[AIM_NMR_MAX_ACTIVE_SPINS];
    int64_t Hdim64 = 1;
    int32_t sum_twoI = 0;

    for (int32_t k = 0; k < n_spins; ++k) {
        int32_t rc = aim_nuclear_isotope_lookup(sites[k].atomic_number, sites[k].mass_number, &isos[k]);
        if (rc != AIM_OK) return rc;
        if (isos[k].two_spin_I <= 0) return AIM_ERR_ARG;
        twoI_k[k] = isos[k].two_spin_I;
        dim_k[k] = twoI_k[k] + 1;
        sum_twoI += twoI_k[k];
        Hdim64 *= (int64_t)dim_k[k];
        if (Hdim64 > 256) return AIM_ERR_RANGE;
        larmor_hz[k] = field_tesla * (isos[k].gamma_mhz_per_t * 1e6) * (1.0 - 1e-6 * sites[k].sigma_iso_ppm);
    }
    int32_t Hdim = (int32_t)Hdim64;
    for (int32_t k = n_spins - 1; k >= 0; --k) {
        strides[k] = (k == n_spins - 1) ? 1 : (strides[k + 1] * dim_k[k + 1]);
    }

    double nu_mean = 0.0;
    for (int32_t k = 0; k < n_spins; ++k) nu_mean += larmor_hz[k];
    nu_mean /= (double)n_spins;

    /* Classify spectral regime (A2, AB, AX, AB2, ABX, ABC, general) */
    double min_ratio = 1e12, max_ratio = 0.0;
    int32_t n_coupled_pairs = 0;
    for (int32_t a = 0; a < n_spins; ++a) {
        for (int32_t b = a + 1; b < n_spins; ++b) {
            double jab = fabs(j_iso_hz_matrix[(size_t)a * (size_t)n_spins + (size_t)b]);
            if (jab > 1e-12) {
                double ratio = fabs(larmor_hz[a] - larmor_hz[b]) / jab;
                if (ratio < min_ratio) min_ratio = ratio;
                if (ratio > max_ratio) max_ratio = ratio;
                ++n_coupled_pairs;
            }
        }
    }
    if (n_coupled_pairs == 0) min_ratio = 0.0;

    char regime[32];
    if (n_spins == 1) {
        snprintf(regime, sizeof(regime), "A");
    } else if (n_spins == 2) {
        double dnu = fabs(larmor_hz[0] - larmor_hz[1]);
        double jab = fabs(j_iso_hz_matrix[1]);
        if (dnu <= 1e-6 * (1.0 + jab)) snprintf(regime, sizeof(regime), "A2");
        else if (jab > 1e-12 && (dnu / jab) < 10.0) snprintf(regime, sizeof(regime), "AB");
        else snprintf(regime, sizeof(regime), "AX");
    } else if (n_spins == 3) {
        if (n_coupled_pairs > 0 && min_ratio < 10.0 && max_ratio >= 10.0) snprintf(regime, sizeof(regime), "ABX");
        else if (min_ratio >= 10.0 && n_coupled_pairs > 0) snprintf(regime, sizeof(regime), "AMX");
        else snprintf(regime, sizeof(regime), "ABC");
    } else {
        snprintf(regime, sizeof(regime), "general");
    }

    /* Group product basis states by exact conserved total 2*M_z = -sum_twoI .. +sum_twoI */
    int32_t n_sectors = sum_twoI + 1; /* indexed by (sum_twoI - twoMz) / 2 */
    int32_t *state_sec = (int32_t *)malloc((size_t)Hdim * sizeof(int32_t));
    int32_t *sec_count = (int32_t *)calloc((size_t)n_sectors, sizeof(int32_t));
    int32_t *sec_off = (int32_t *)calloc((size_t)(n_sectors + 1), sizeof(int32_t));
    int32_t *perm = (int32_t *)malloc((size_t)Hdim * sizeof(int32_t));
    double *eval_off = (double *)malloc((size_t)Hdim * sizeof(double));
    double *U_sec_all = (double *)calloc((size_t)Hdim * (size_t)Hdim, sizeof(double));
    double *state_mz = (double *)malloc((size_t)Hdim * sizeof(double));
    if (!state_sec || !sec_count || !sec_off || !perm || !eval_off || !U_sec_all || !state_mz) {
        free(state_sec); free(sec_count); free(sec_off); free(perm);
        free(eval_off); free(U_sec_all); free(state_mz);
        return AIM_ERR_NOMEM;
    }

    for (int32_t s = 0; s < Hdim; ++s) {
        int32_t twoMz = 0;
        for (int32_t k = 0; k < n_spins; ++k) {
            int32_t mk_idx = (s / strides[k]) % dim_k[k];
            twoMz += (twoI_k[k] - 2 * mk_idx); /* mk_idx=0 -> +I_k, mk_idx=2I_k -> -I_k */
        }
        int32_t sec = (sum_twoI - twoMz) / 2;
        state_sec[s] = sec;
        ++sec_count[sec];
    }
    for (int32_t sec = 0; sec < n_sectors; ++sec) sec_off[sec + 1] = sec_off[sec] + sec_count[sec];
    int32_t *cursor = (int32_t *)calloc((size_t)n_sectors, sizeof(int32_t));
    if (!cursor) {
        free(state_sec); free(sec_count); free(sec_off); free(perm);
        free(eval_off); free(U_sec_all); free(state_mz);
        return AIM_ERR_NOMEM;
    }
    for (int32_t s = 0; s < Hdim; ++s) {
        int32_t sec = state_sec[s];
        int32_t pos = sec_off[sec] + cursor[sec]++;
        perm[pos] = s;
        state_mz[pos] = 0.5 * (double)(sum_twoI - 2 * sec);
    }
    free(cursor);

    /* Diagonalize H_off within each constant-Mz sector */
    int32_t max_blk = 1;
    for (int32_t sec = 0; sec < n_sectors; ++sec) if (sec_count[sec] > max_blk) max_blk = sec_count[sec];
    double *Hblk = (double *)malloc((size_t)max_blk * (size_t)max_blk * sizeof(double));
    double *Ublk = (double *)malloc((size_t)max_blk * (size_t)max_blk * sizeof(double));
    double *eblk = (double *)malloc((size_t)max_blk * sizeof(double));
    if (!Hblk || !Ublk || !eblk) {
        free(Hblk); free(Ublk); free(eblk);
        free(state_sec); free(sec_count); free(sec_off); free(perm);
        free(eval_off); free(U_sec_all); free(state_mz);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = AIM_OK;
    for (int32_t sec = 0; sec < n_sectors && rc == AIM_OK; ++sec) {
        int32_t bsz = sec_count[sec];
        if (bsz <= 0) continue;
        memset(Hblk, 0, (size_t)bsz * (size_t)bsz * sizeof(double));
        for (int32_t i = 0; i < bsz; ++i) {
            int32_t si = perm[sec_off[sec] + i];
            double diag = 0.0;
            for (int32_t k = 0; k < n_spins; ++k) {
                int32_t mk = (si / strides[k]) % dim_k[k];
                double mzk = 0.5 * (double)(twoI_k[k] - 2 * mk);
                diag -= (larmor_hz[k] - nu_mean) * mzk;
            }
            for (int32_t a = 0; a < n_spins; ++a) {
                int32_t ma = (si / strides[a]) % dim_k[a];
                double mza = 0.5 * (double)(twoI_k[a] - 2 * ma);
                for (int32_t b = a + 1; b < n_spins; ++b) {
                    int32_t mb = (si / strides[b]) % dim_k[b];
                    double mzb = 0.5 * (double)(twoI_k[b] - 2 * mb);
                    double jab = j_iso_hz_matrix[(size_t)a * (size_t)n_spins + (size_t)b];
                    diag += jab * mza * mzb;
                }
            }
            Hblk[(size_t)i * (size_t)bsz + (size_t)i] = diag;

            for (int32_t j = i + 1; j < bsz; ++j) {
                int32_t sj = perm[sec_off[sec] + j];
                double v_off = 0.0;
                for (int32_t a = 0; a < n_spins; ++a) {
                    for (int32_t b = a + 1; b < n_spins; ++b) {
                        double jab = j_iso_hz_matrix[(size_t)a * (size_t)n_spins + (size_t)b];
                        if (jab == 0.0) continue;
                        /* Flip-flop 0.5 * J_ab * (I_a+ I_b- + I_a- I_b+) matching (si, sj) */
                        int valid_other = 1;
                        for (int32_t c = 0; c < n_spins; ++c) {
                            if (c == a || c == b) continue;
                            if (((si / strides[c]) % dim_k[c]) != ((sj / strides[c]) % dim_k[c])) {
                                valid_other = 0; break;
                            }
                        }
                        if (!valid_other) continue;
                        int32_t mai = (si / strides[a]) % dim_k[a], maj = (sj / strides[a]) % dim_k[a];
                        int32_t mbi = (si / strides[b]) % dim_k[b], mbj = (sj / strides[b]) % dim_k[b];
                        double Ia = 0.5 * (double)twoI_k[a], Ib = 0.5 * (double)twoI_k[b];
                        double mza_i = 0.5 * (double)(twoI_k[a] - 2 * mai);
                        double mzb_i = 0.5 * (double)(twoI_k[b] - 2 * mbi);
                        if (maj == mai - 1 && mbj == mbi + 1) {
                            double fp = sqrt(fmax(0.0, Ia * (Ia + 1.0) - mza_i * (mza_i + 1.0))) *
                                        sqrt(fmax(0.0, Ib * (Ib + 1.0) - mzb_i * (mzb_i - 1.0)));
                            v_off += 0.5 * jab * fp;
                        } else if (maj == mai + 1 && mbj == mbi - 1) {
                            double fp = sqrt(fmax(0.0, Ia * (Ia + 1.0) - mza_i * (mza_i - 1.0))) *
                                        sqrt(fmax(0.0, Ib * (Ib + 1.0) - mzb_i * (mzb_i + 1.0)));
                            v_off += 0.5 * jab * fp;
                        }
                    }
                }
                Hblk[(size_t)i * (size_t)bsz + (size_t)j] = v_off;
                Hblk[(size_t)j * (size_t)bsz + (size_t)i] = v_off;
            }
        }
        rc = aim_dsyev(bsz, Hblk, eblk, Ublk);
        if (rc == AIM_OK) {
            for (int32_t q = 0; q < bsz; ++q) eval_off[sec_off[sec] + q] = eblk[q];
            for (int32_t r = 0; r < bsz; ++r) {
                for (int32_t c = 0; c < bsz; ++c) {
                    /* Embed Ublk (column q eigenstate in Ublk[r * bsz + q]) into full Hdim space */
                    U_sec_all[(size_t)(sec_off[sec] + r) * (size_t)Hdim + (size_t)(sec_off[sec] + c)] =
                        Ublk[(size_t)r * (size_t)bsz + (size_t)c];
                }
            }
        }
    }
    free(Hblk); free(Ublk); free(eblk);

    /* Compute single-quantum transitions across adjacent M_z sectors (sec -> sec+1) */
    int32_t line_cap = Hdim * Hdim;
    aim_nmr_transition_line *all_lines = (aim_nmr_transition_line *)malloc(
        (size_t)line_cap * sizeof(aim_nmr_transition_line));
    if (!all_lines) rc = AIM_ERR_NOMEM;

    int32_t n_lines = 0;
    double tot_int = 0.0;
    double norm_div = 0.5 * (double)Hdim;

    for (int32_t sec = 0; sec < n_sectors - 1 && rc == AIM_OK; ++sec) {
        int32_t b0 = sec_count[sec], b1 = sec_count[sec + 1];
        if (b0 <= 0 || b1 <= 0) continue;
        /* Build lowering operator F_- matrix in basis order (sec+1 rows, sec cols):
         * <s_low | sum_k I_{k,-} | s_high> */
        double *Fm = (double *)calloc((size_t)b1 * (size_t)b0, sizeof(double));
        double *F_tmp = (double *)malloc((size_t)b1 * (size_t)b0 * sizeof(double));
        double *F_eig = (double *)malloc((size_t)b1 * (size_t)b0 * sizeof(double));
        if (!Fm || !F_tmp || !F_eig) {
            free(Fm); free(F_tmp); free(F_eig);
            rc = AIM_ERR_NOMEM;
            break;
        }
        for (int32_t i = 0; i < b0; ++i) {
            int32_t s_hi = perm[sec_off[sec] + i];
            for (int32_t k = 0; k < n_spins; ++k) {
                int32_t mk = (s_hi / strides[k]) % dim_k[k];
                if (mk + 1 >= dim_k[k]) continue;
                double mzk = 0.5 * (double)(twoI_k[k] - 2 * mk);
                double Ik = 0.5 * (double)twoI_k[k];
                double val = sqrt(fmax(0.0, Ik * (Ik + 1.0) - mzk * (mzk - 1.0)));
                int32_t s_lo = s_hi + strides[k];
                for (int32_t j = 0; j < b1; ++j) {
                    if (perm[sec_off[sec + 1] + j] == s_lo) {
                        Fm[(size_t)j * (size_t)b0 + (size_t)i] += val;
                        break;
                    }
                }
            }
        }
        /* Transform to eigenstates: F_eig = U1^T * Fm * U0 */
        double *U0 = (double *)malloc((size_t)b0 * (size_t)b0 * sizeof(double));
        double *U1 = (double *)malloc((size_t)b1 * (size_t)b1 * sizeof(double));
        if (!U0 || !U1) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            for (int32_t r = 0; r < b0; ++r) {
                for (int32_t c = 0; c < b0; ++c) {
                    U0[(size_t)r * (size_t)b0 + (size_t)c] =
                        U_sec_all[(size_t)(sec_off[sec] + r) * (size_t)Hdim + (size_t)(sec_off[sec] + c)];
                }
            }
            for (int32_t r = 0; r < b1; ++r) {
                for (int32_t c = 0; c < b1; ++c) {
                    U1[(size_t)r * (size_t)b1 + (size_t)c] =
                        U_sec_all[(size_t)(sec_off[sec + 1] + r) * (size_t)Hdim + (size_t)(sec_off[sec + 1] + c)];
                }
            }
            rc = aim_dgemm(0, 0, b1, b0, b0, 1.0, Fm, U0, 0.0, F_tmp);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, b1, b0, b1, 1.0, U1, F_tmp, 0.0, F_eig);
        }
        free(U0); free(U1);

        for (int32_t q1 = 0; q1 < b1 && rc == AIM_OK; ++q1) {
            int32_t idx1 = sec_off[sec + 1] + q1;
            double e1_off = eval_off[idx1];
            double mz1 = state_mz[idx1];
            for (int32_t q0 = 0; q0 < b0; ++q0) {
                int32_t idx0 = sec_off[sec] + q0;
                double e0_off = eval_off[idx0];
                double mz0 = state_mz[idx0];
                double amp = F_eig[(size_t)q1 * (size_t)b0 + (size_t)q0];
                double inten = (amp * amp) / norm_div;
                if (!(inten > 1e-11)) continue;

                /* Positive transition energy E_upper - E_lower */
                double d_full_10 = (e1_off - e0_off) + (mz0 - mz1) * nu_mean;
                aim_nmr_transition_line ln;
                if (d_full_10 >= 0.0) {
                    ln.frequency_hz = d_full_10;
                    ln.offset_from_mean_larmor_hz = e1_off - e0_off;
                    ln.upper_state = idx1;
                    ln.lower_state = idx0;
                } else {
                    ln.frequency_hz = -d_full_10;
                    ln.offset_from_mean_larmor_hz = (e0_off - e1_off) + (mz1 - mz0 - 1.0) * nu_mean;
                    ln.upper_state = idx0;
                    ln.lower_state = idx1;
                }
                ln.intensity = inten;
                tot_int += inten;
                all_lines[n_lines++] = ln;
            }
        }
        free(Fm); free(F_tmp); free(F_eig);
    }

    if (rc == AIM_OK) {
        if (n_lines > 1) qsort(all_lines, (size_t)n_lines, sizeof(*all_lines), aim_sc_cmp_line_freq);
        if (lines_out) {
            if (max_lines < n_lines) rc = AIM_ERR_RANGE;
            else if (n_lines > 0) memcpy(lines_out, all_lines, (size_t)n_lines * sizeof(*lines_out));
        }
        if (rc == AIM_OK) {
            memset(rep_out, 0, sizeof(*rep_out));
            rep_out->n_spins = n_spins;
            rep_out->hilbert_dim = Hdim;
            rep_out->n_lines = n_lines;
            rep_out->field_tesla = field_tesla;
            rep_out->min_delta_nu_over_j = min_ratio;
            rep_out->total_intensity = tot_int;
            for (int32_t k = 0; k < n_spins; ++k) rep_out->site_larmor_hz[k] = larmor_hz[k];
            snprintf(rep_out->regime_label, sizeof(rep_out->regime_label), "%s", regime);
        }
    }

    free(all_lines);
    free(state_sec); free(sec_count); free(sec_off); free(perm);
    free(eval_off); free(U_sec_all); free(state_mz);
    return rc;
}

static void aim_sc_format_site_label(char out[16], const char *sym, int32_t one_based)
{
    char buf[32];
    memset(buf, 0, sizeof(buf));
    snprintf(buf, sizeof(buf), "%.7s(%ld)", sym ? sym : "X", (long)one_based);
    memcpy(out, buf, 15);
    out[15] = '\0';
}

int32_t aim_eval_nmr_abx_molecule(
    aim_ctx *ctx, const aim_wfn *wfn_opt,
    int32_t n_selected_atoms, const int32_t *atom_indices_0based,
    const int32_t *mass_numbers_opt,
    const double *host_sigma_ppm_opt, const double *host_j_iso_hz_opt,
    double field_tesla,
    int32_t max_lines, aim_nmr_spin_site *sites_out,
    aim_nmr_transition_line *lines_out, aim_nmr_spectrum_report *rep_out)
{
    if (!ctx || n_selected_atoms <= 0 || n_selected_atoms > AIM_NMR_MAX_ACTIVE_SPINS ||
        !atom_indices_0based || !sites_out || !rep_out || !(field_tesla > 0.0)) return AIM_ERR_ARG;
    if (!wfn_opt && (!host_sigma_ppm_opt || !host_j_iso_hz_opt)) return AIM_ERR_ARG;

    aim_nmr_spin_site sites_loc[AIM_NMR_MAX_ACTIVE_SPINS];
    memset(sites_loc, 0, sizeof(sites_loc));
    double j_mat[AIM_NMR_MAX_ACTIVE_SPINS * AIM_NMR_MAX_ACTIVE_SPINS];
    memset(j_mat, 0, sizeof(j_mat));

    if (!wfn_opt) {
        for (int32_t k = 0; k < n_selected_atoms; ++k) {
            sites_loc[k] = sites_out[k];
            if (mass_numbers_opt && mass_numbers_opt[k] > 0) sites_loc[k].mass_number = mass_numbers_opt[k];
            sites_loc[k].sigma_iso_ppm = host_sigma_ppm_opt[k];
            sites_loc[k].shift_delta_ppm = sites_loc[k].sigma_ref_ppm - sites_loc[k].sigma_iso_ppm;
            aim_nuclear_isotope_info iso;
            int32_t irc = aim_nuclear_isotope_lookup(sites_loc[k].atomic_number, sites_loc[k].mass_number, &iso);
            if (irc != AIM_OK) return irc;
            sites_loc[k].mass_number = iso.mass_number;
            if (!sites_loc[k].label[0]) {
                aim_sc_format_site_label(sites_loc[k].label, iso.symbol, atom_indices_0based[k] + 1);
            }
        }
        for (int32_t i = 0; i < n_selected_atoms; ++i) {
            for (int32_t j = 0; j < n_selected_atoms; ++j) {
                j_mat[(size_t)i * (size_t)n_selected_atoms + (size_t)j] =
                    (i == j) ? 0.0 : host_j_iso_hz_opt[(size_t)i * (size_t)n_selected_atoms + (size_t)j];
            }
        }
    } else {
        int32_t nat = aim_wfn_natoms(wfn_opt);
        if (nat <= 0 || !wfn_opt->atomic_Z) return AIM_ERR_ARG;
        for (int32_t k = 0; k < n_selected_atoms; ++k) {
            int32_t idx = atom_indices_0based[k];
            if (idx < 0 || idx >= nat) return AIM_ERR_ARG;
            sites_loc[k].atomic_number = (int32_t)llround(wfn_opt->atomic_Z[idx]);
            sites_loc[k].mass_number = mass_numbers_opt ? mass_numbers_opt[k] : 0;
            aim_nuclear_isotope_info iso;
            int32_t irc = aim_nuclear_isotope_lookup(sites_loc[k].atomic_number, sites_loc[k].mass_number, &iso);
            if (irc != AIM_OK) return irc;
            sites_loc[k].mass_number = iso.mass_number;
            aim_sc_format_site_label(sites_loc[k].label, iso.symbol, idx + 1);
        }

        if (host_sigma_ppm_opt) {
            for (int32_t k = 0; k < n_selected_atoms; ++k) {
                sites_loc[k].sigma_iso_ppm = host_sigma_ppm_opt[k];
                sites_loc[k].shift_delta_ppm = -host_sigma_ppm_opt[k];
            }
        } else {
            aim_magnetic_atom_result *m_res = (aim_magnetic_atom_result *)calloc((size_t)nat, sizeof(*m_res));
            aim_magnetic_response_report m_rep;
            if (!m_res) return AIM_ERR_NOMEM;
            int32_t mrc = aim_eval_magnetic_response(ctx, wfn_opt, m_res, NULL, &m_rep);
            if (mrc == AIM_OK) {
                for (int32_t k = 0; k < n_selected_atoms; ++k) {
                    int32_t idx = atom_indices_0based[k];
                    sites_loc[k].sigma_iso_ppm = m_res[idx].nmr_sigma_iso_ppm;
                    sites_loc[k].shift_delta_ppm = -m_res[idx].nmr_sigma_iso_ppm;
                }
            }
            free(m_res);
            if (mrc != AIM_OK) return mrc;
        }

        if (host_j_iso_hz_opt) {
            for (int32_t i = 0; i < n_selected_atoms; ++i) {
                for (int32_t j = 0; j < n_selected_atoms; ++j) {
                    j_mat[(size_t)i * (size_t)n_selected_atoms + (size_t)j] =
                        (i == j) ? 0.0 : host_j_iso_hz_opt[(size_t)i * (size_t)n_selected_atoms + (size_t)j];
                }
            }
        } else {
            int32_t n_pairs = nat * (nat - 1) / 2;
            int32_t *full_masses = NULL;
            if (mass_numbers_opt) {
                full_masses = (int32_t *)calloc((size_t)nat, sizeof(int32_t));
                if (!full_masses) return AIM_ERR_NOMEM;
                for (int32_t k = 0; k < n_selected_atoms; ++k) {
                    full_masses[atom_indices_0based[k]] = mass_numbers_opt[k];
                }
            }
            aim_nmr_j_pair_result *j_pairs = n_pairs > 0
                ? (aim_nmr_j_pair_result *)calloc((size_t)n_pairs, sizeof(*j_pairs)) : NULL;
            aim_nmr_j_report j_rep;
            if (n_pairs > 0 && !j_pairs) { free(full_masses); return AIM_ERR_NOMEM; }
            int32_t jrc = aim_eval_nmr_j_coupling(ctx, wfn_opt, full_masses,
                                                  n_pairs, 0, j_pairs, NULL, &j_rep);
            free(full_masses);
            if (jrc == AIM_OK) {
                for (int32_t p = 0; p < n_pairs; ++p) {
                    for (int32_t i = 0; i < n_selected_atoms; ++i) {
                        for (int32_t j = i + 1; j < n_selected_atoms; ++j) {
                            int32_t ia = atom_indices_0based[i], ib = atom_indices_0based[j];
                            if ((j_pairs[p].atom_a == ia && j_pairs[p].atom_b == ib) ||
                                (j_pairs[p].atom_a == ib && j_pairs[p].atom_b == ia)) {
                                j_mat[(size_t)i * (size_t)n_selected_atoms + (size_t)j] = j_pairs[p].J_iso_hz;
                                j_mat[(size_t)j * (size_t)n_selected_atoms + (size_t)i] = j_pairs[p].J_iso_hz;
                            }
                        }
                    }
                }
            }
            free(j_pairs);
            if (jrc != AIM_OK) return jrc;
        }
    }

    int32_t rc = aim_solve_nmr_spin_spectrum(n_selected_atoms, sites_loc, j_mat, field_tesla,
                                             max_lines, lines_out, rep_out);
    if (rc == AIM_OK) memcpy(sites_out, sites_loc, (size_t)n_selected_atoms * sizeof(*sites_out));
    return rc;
}
