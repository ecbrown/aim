/*
 * aim_ints_inventory.c — Scoured Operator Inventory (MD / libcint / libint2 / gen1int),
 *                        Higher 1e McMurchie-Davidson Moments & Momentum, Scalar Relativistic MVD,
 *                        and Total Molecular Energy Recomputation.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/ints.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const aim_int_operator_info aim_operator_catalog[] = {
    {"overlap",              "1e_core",     1,  "<mu | nu>",                                          1, 1, 1, 1},
    {"kinetic",              "1e_core",     1,  "-1/2 <mu | nabla^2 | nu>",                           1, 1, 1, 1},
    {"nuclear_attraction",   "1e_core",     1,  "<mu | -sum_A Z_A / |r - R_A| | nu>",                 1, 1, 1, 1},
    {"multipole_dipole",     "1e_moment",   3,  "<mu | (r - O)_i | nu>",                              1, 1, 1, 1},
    {"multipole_quadrupole", "1e_moment",   6,  "<mu | (r - O)_i (r - O)_j | nu>",                    1, 1, 1, 1},
    {"multipole_octupole",   "1e_moment",  10,  "<mu | (r-O)_i (r-O)_j (r-O)_k | nu>",                0, 1, 1, 1},
    {"multipole_hexadec",    "1e_moment",  15,  "<mu | (r-O)^4 | nu>",                                0, 1, 1, 1},
    {"linear_momentum",      "1e_current",  3,  "<mu | d/dr_i | nu>",                                 1, 1, 1, 1},
    {"angular_momentum",     "1e_magnetic", 3,  "<mu | ((r - O) x nabla)_i | nu>",                    1, 1, 1, 1},
    {"electric_field_nuc",   "1e_property", 3,  "<mu | (r - R_A)_i / |r - R_A|^3 | nu>",              0, 1, 1, 1},
    {"efg_nuc",              "1e_property", 6,  "<mu | (3 r_i r_j - r^2 d_ij) / r^5 | nu>",           0, 1, 1, 1},
    {"mass_velocity_1e",     "1e_rel",      1,  "-1/(8 c^2) <nabla^2 mu | nabla^2 nu>",               1, 1, 0, 1},
    {"darwin_1e",            "1e_rel",      1,  "pi/(2 c^2) sum_A Z_A mu(R_A) nu(R_A)",               1, 1, 0, 1},
    {"pauli_spin_orbit_1e",  "1e_rel",      3,  "<mu | sum_A Z_A ((r-R_A)/r^3 x nabla) | nu>",        0, 1, 0, 1},
    {"giao_overlap_1e",      "1e_magnetic", 3,  "dS/dB_k = (i/2) <mu | (R_A-R_B) x r | nu>",          0, 1, 1, 1},
    {"giao_kinetic_1e",      "1e_magnetic", 3,  "dT/dB_k gauge-including kinetic derivatives",        0, 1, 1, 1},
    {"eri_coulomb_2e",       "2e_coulomb",  1,  "(mu nu | 1/r12 | kappa lambda)",                     1, 1, 1, 0},
    {"eri_erf_2e",           "2e_range",    1,  "(mu nu | erf(omega r12)/r12 | kappa lambda)",        0, 1, 1, 0},
    {"eri_erfc_2e",          "2e_range",    1,  "(mu nu | erfc(omega r12)/r12 | kappa lambda)",       0, 1, 1, 0},
    {"eri_3c2e",             "2e_df",       1,  "(mu nu | P)",                                        1, 1, 1, 0},
    {"eri_2c2e",             "2e_df",       1,  "(P | Q)",                                            1, 1, 1, 0},
    {"gaunt_2e",             "2e_rel",      1,  "(mu nu | (alpha1 . alpha2)/r12 | kappa lambda)",     0, 1, 0, 0},
    {"breit_2e",             "2e_rel",      1,  "(mu nu | -1/2[(a1.a2)/r12 + ...] | kappa lambda)",   0, 1, 0, 0}
};

#define AIM_INT_OP_COUNT ((int32_t)(sizeof(aim_operator_catalog) / sizeof(aim_operator_catalog[0])))

static int32_t aim_md_dot_span(size_t n, const double *x, const double *y, double *out)
{
    if (!out || (n > 0 && (!x || !y))) return AIM_ERR_ARG;
    double sum = 0.0;
    size_t offset = 0;
    while (offset < n) {
        size_t chunk = n - offset;
        if (chunk > (size_t)INT32_MAX) chunk = (size_t)INT32_MAX;
        double part = 0.0;
        int32_t rc = aim_ddot((int32_t)chunk, x + offset, y + offset, &part);
        if (rc != AIM_OK) return rc;
        sum += part;
        offset += chunk;
    }
    *out = sum;
    return AIM_OK;
}

int32_t aim_ints_operator_count(void)
{
    return AIM_INT_OP_COUNT;
}

int32_t aim_ints_operator_get(int32_t index, aim_int_operator_info *out)
{
    if (!out || index < 0 || index >= AIM_INT_OP_COUNT) return AIM_ERR_ARG;
    *out = aim_operator_catalog[index];
    return AIM_OK;
}

static void aim_md_build_pair_1d(
    double a, const double A[3], int la_max,
    double b, const double B[3], int lb_max,
    double *E_buf, size_t stride, double *sqrt_pi_p_out)
{
    double p = a + b;
    double mu = (a * b) / p;
    for (int d = 0; d < 3; ++d) {
        double P = (a * A[d] + b * B[d]) / p;
        double AB = A[d] - B[d];
        double kab = exp(-mu * AB * AB);
        aim_md_1d_gen_dyn(la_max, lb_max, p, P - A[d], P - B[d], kab, E_buf + (size_t)d * stride);
    }
    const double pi = 3.14159265358979323846;
    *sqrt_pi_p_out = sqrt(pi / p);
}

static double aim_md_ov1d(const double *Ed, int la_max, int lb_max, int i, int j, double sp)
{
    if (i < 0 || j < 0 || i > la_max || j > lb_max) return 0.0;
    return sp * aim_md_1d_val(Ed, lb_max, la_max + lb_max + 2, i, j, 0);
}

static int32_t aim_md_wfn_max_prim_l(const aim_wfn *wfn)
{
    int32_t max_l = 0;
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    for (int32_t it = 0; it < n_terms; ++it) {
        const int32_t *e = wfn->terms[it].exp_xyz;
        for (int d = 0; d < 3; ++d) {
            if (e[d] < 0 || e[d] > AIM_MAX_ANGULAR_MOMENTUM) return -1;
            if (e[d] > max_l) max_l = e[d];
        }
    }
    return max_l;
}

int32_t aim_md_int1e_multipole(
    const aim_wfn *wfn, const double origin[3], int32_t max_order,
    double *dipole3_out, double *quad6_out)
{
    if (!wfn || max_order < 1 || max_order > 2) return AIM_ERR_ARG;
    if (!wfn->ao_term_off || !wfn->terms || wfn->nao <= 0) return AIM_ERR_ARG;
    if (origin && !aim_coords_ok(origin, 3)) return AIM_ERR_ARG;
    const double O[3] = {origin ? origin[0] : 0.0, origin ? origin[1] : 0.0, origin ? origin[2] : 0.0};
    int32_t nao = wfn->nao;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / (6u*sizeof(double))) return AIM_ERR_RANGE;
    int32_t max_l = aim_md_wfn_max_prim_l(wfn);
    if (max_l < 0) return AIM_ERR_RANGE;
    int la_cap = max_l, lb_cap = max_l + 2;
    size_t e_stride = (size_t)(la_cap + 1) * (size_t)(lb_cap + 1) * (size_t)(la_cap + lb_cap + 2);
    double *E_buf = (double *)malloc(3u * e_stride * sizeof(double));
    if (!E_buf) return AIM_ERR_NOMEM;
    size_t n2 = (size_t)nao * (size_t)nao;
    if (dipole3_out) memset(dipole3_out, 0, 3u * n2 * sizeof(double));
    if (max_order >= 2 && quad6_out) memset(quad6_out, 0, 6u * n2 * sizeof(double));

    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t nu = mu; nu < nao; ++nu) {
            double d3[3] = {0.0, 0.0, 0.0};
            double q6[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            for (int32_t ta = wfn->ao_term_off[mu]; ta < wfn->ao_term_off[mu + 1]; ++ta) {
                const aim_prim_term *pa = &wfn->terms[ta];
                int la[3] = {pa->exp_xyz[0], pa->exp_xyz[1], pa->exp_xyz[2]};
                for (int32_t tb = wfn->ao_term_off[nu]; tb < wfn->ao_term_off[nu + 1]; ++tb) {
                    const aim_prim_term *pb = &wfn->terms[tb];
                    int lb[3] = {pb->exp_xyz[0], pb->exp_xyz[1], pb->exp_xyz[2]};
                    double w = pa->weight * pb->weight;
                    double sp = 0.0;
                    aim_md_build_pair_1d(pa->alpha, pa->center, la_cap, pb->alpha, pb->center, lb_cap,
                                         E_buf, e_stride, &sp);

                    double s0[3], m1[3], m2[3];
                    for (int d = 0; d < 3; ++d) {
                        const double *Ed = E_buf + (size_t)d * e_stride;
                        double BO = pb->center[d] - O[d];
                        double i0 = aim_md_ov1d(Ed, la_cap, lb_cap, la[d], lb[d], sp);
                        double i1 = aim_md_ov1d(Ed, la_cap, lb_cap, la[d], lb[d] + 1, sp);
                        double i2 = (max_order >= 2) ? aim_md_ov1d(Ed, la_cap, lb_cap, la[d], lb[d] + 2, sp) : 0.0;
                        s0[d] = i0;
                        m1[d] = i1 + BO * i0;
                        m2[d] = i2 + 2.0 * BO * i1 + BO * BO * i0;
                    }
                    if (dipole3_out) {
                        d3[0] += w * m1[0] * s0[1] * s0[2];
                        d3[1] += w * s0[0] * m1[1] * s0[2];
                        d3[2] += w * s0[0] * s0[1] * m1[2];
                    }
                    if (max_order >= 2 && quad6_out) {
                        q6[0] += w * m2[0] * s0[1] * s0[2];
                        q6[1] += w * m1[0] * m1[1] * s0[2];
                        q6[2] += w * m1[0] * s0[1] * m1[2];
                        q6[3] += w * s0[0] * m2[1] * s0[2];
                        q6[4] += w * s0[0] * m1[1] * m1[2];
                        q6[5] += w * s0[0] * s0[1] * m2[2];
                    }
                }
            }
            size_t ij = (size_t)mu * (size_t)nao + (size_t)nu;
            size_t ji = (size_t)nu * (size_t)nao + (size_t)mu;
            if (dipole3_out) {
                for (int k = 0; k < 3; ++k) {
                    dipole3_out[(size_t)k * n2 + ij] = d3[k];
                    dipole3_out[(size_t)k * n2 + ji] = d3[k];
                }
            }
            if (max_order >= 2 && quad6_out) {
                for (int k = 0; k < 6; ++k) {
                    quad6_out[(size_t)k * n2 + ij] = q6[k];
                    quad6_out[(size_t)k * n2 + ji] = q6[k];
                }
            }
        }
    }
    free(E_buf);
    return AIM_OK;
}

int32_t aim_md_int1e_momentum(
    const aim_wfn *wfn, const double origin[3],
    double *lin_mom3_out, double *ang_mom3_out)
{
    if (!wfn || !wfn->ao_term_off || !wfn->terms || wfn->nao <= 0) return AIM_ERR_ARG;
    if (origin && !aim_coords_ok(origin, 3)) return AIM_ERR_ARG;
    const double O[3] = {origin ? origin[0] : 0.0, origin ? origin[1] : 0.0, origin ? origin[2] : 0.0};
    int32_t nao = wfn->nao;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / (3u*sizeof(double))) return AIM_ERR_RANGE;
    int32_t max_l = aim_md_wfn_max_prim_l(wfn);
    if (max_l < 0) return AIM_ERR_RANGE;
    int la_cap = max_l, lb_cap = max_l + 2;
    size_t e_stride = (size_t)(la_cap + 1) * (size_t)(lb_cap + 1) * (size_t)(la_cap + lb_cap + 2);
    double *E_buf = (double *)malloc(3u * e_stride * sizeof(double));
    if (!E_buf) return AIM_ERR_NOMEM;
    size_t n2 = (size_t)nao * (size_t)nao;
    if (lin_mom3_out) memset(lin_mom3_out, 0, 3u * n2 * sizeof(double));
    if (ang_mom3_out) memset(ang_mom3_out, 0, 3u * n2 * sizeof(double));

    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t nu = 0; nu < nao; ++nu) {
            double p3[3] = {0.0, 0.0, 0.0};
            double l3[3] = {0.0, 0.0, 0.0};
            for (int32_t ta = wfn->ao_term_off[mu]; ta < wfn->ao_term_off[mu + 1]; ++ta) {
                const aim_prim_term *pa = &wfn->terms[ta];
                int la[3] = {pa->exp_xyz[0], pa->exp_xyz[1], pa->exp_xyz[2]};
                for (int32_t tb = wfn->ao_term_off[nu]; tb < wfn->ao_term_off[nu + 1]; ++tb) {
                    const aim_prim_term *pb = &wfn->terms[tb];
                    int lb[3] = {pb->exp_xyz[0], pb->exp_xyz[1], pb->exp_xyz[2]};
                    double w = pa->weight * pb->weight;
                    double sp = 0.0;
                    aim_md_build_pair_1d(pa->alpha, pa->center, la_cap, pb->alpha, pb->center, lb_cap,
                                         E_buf, e_stride, &sp);

                    double s0[3], d1[3], r1[3];
                    for (int d = 0; d < 3; ++d) {
                        const double *Ed = E_buf + (size_t)d * e_stride;
                        double BO = pb->center[d] - O[d];
                        double i0 = aim_md_ov1d(Ed, la_cap, lb_cap, la[d], lb[d], sp);
                        double im1 = (lb[d] > 0) ? aim_md_ov1d(Ed, la_cap, lb_cap, la[d], lb[d] - 1, sp) : 0.0;
                        double ip1 = aim_md_ov1d(Ed, la_cap, lb_cap, la[d], lb[d] + 1, sp);
                        s0[d] = i0;
                        d1[d] = (double)lb[d] * im1 - 2.0 * pb->alpha * ip1;
                        r1[d] = ip1 + BO * i0;
                    }
                    if (lin_mom3_out) {
                        p3[0] += w * d1[0] * s0[1] * s0[2];
                        p3[1] += w * s0[0] * d1[1] * s0[2];
                        p3[2] += w * s0[0] * s0[1] * d1[2];
                    }
                    if (ang_mom3_out) {
                        l3[0] += w * s0[0] * (r1[1] * d1[2] - r1[2] * d1[1]);
                        l3[1] += w * s0[1] * (r1[2] * d1[0] - r1[0] * d1[2]);
                        l3[2] += w * s0[2] * (r1[0] * d1[1] - r1[1] * d1[0]);
                    }
                }
            }
            size_t ij = (size_t)mu * (size_t)nao + (size_t)nu;
            if (lin_mom3_out) for (int k = 0; k < 3; ++k) lin_mom3_out[(size_t)k * n2 + ij] = p3[k];
            if (ang_mom3_out) for (int k = 0; k < 3; ++k) ang_mom3_out[(size_t)k * n2 + ij] = l3[k];
        }
    }
    free(E_buf);
    return AIM_OK;
}

int32_t aim_md_int1e_rel_scalar(
    const aim_wfn *wfn, double *mass_vel_out, double *darwin_out)
{
    if (!wfn || !wfn->ao_term_off || !wfn->terms || wfn->nao <= 0) return AIM_ERR_ARG;
    int32_t nao = wfn->nao;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    size_t n2 = (size_t)nao * (size_t)nao;
    const double c_state = aim_wfn_c_au(wfn);
    const double c2 = c_state * c_state;
    const double pi = 3.14159265358979323846;

    if (mass_vel_out) {
        int32_t max_l = aim_md_wfn_max_prim_l(wfn);
        if (max_l < 0) return AIM_ERR_RANGE;
        int l_cap = max_l + 2;
        size_t e_stride = (size_t)(l_cap + 1) * (size_t)(l_cap + 1) * (size_t)(2 * l_cap + 2);
        double *E_buf = (double *)malloc(3u * e_stride * sizeof(double));
        if (!E_buf) return AIM_ERR_NOMEM;
        const double mv_pref = -1.0 / (8.0 * c2);
        for (int32_t mu = 0; mu < nao; ++mu) {
            for (int32_t nu = mu; nu < nao; ++nu) {
                double sum = 0.0;
                for (int32_t ta = wfn->ao_term_off[mu]; ta < wfn->ao_term_off[mu + 1]; ++ta) {
                    const aim_prim_term *pa = &wfn->terms[ta];
                    int la[3] = {pa->exp_xyz[0], pa->exp_xyz[1], pa->exp_xyz[2]};
                    for (int32_t tb = wfn->ao_term_off[nu]; tb < wfn->ao_term_off[nu + 1]; ++tb) {
                        const aim_prim_term *pb = &wfn->terms[tb];
                        int lb[3] = {pb->exp_xyz[0], pb->exp_xyz[1], pb->exp_xyz[2]};
                        double sp = 0.0;
                        aim_md_build_pair_1d(pa->alpha, pa->center, l_cap, pb->alpha, pb->center, l_cap,
                                             E_buf, e_stride, &sp);

                        double s00[3], d2a[3], d2b[3], d2ab[3];
                        for (int d = 0; d < 3; ++d) {
                            const double *Ed = E_buf + (size_t)d * e_stride;
                            int i = la[d], j = lb[d];
                            double a = pa->alpha, b = pb->alpha;
                            s00[d] = aim_md_ov1d(Ed, l_cap, l_cap, i, j, sp);
                            d2a[d] = (double)(i * (i - 1)) * aim_md_ov1d(Ed, l_cap, l_cap, i - 2, j, sp)
                                   - 2.0 * a * (double)(2 * i + 1) * s00[d]
                                   + 4.0 * a * a * aim_md_ov1d(Ed, l_cap, l_cap, i + 2, j, sp);
                            d2b[d] = (double)(j * (j - 1)) * aim_md_ov1d(Ed, l_cap, l_cap, i, j - 2, sp)
                                   - 2.0 * b * (double)(2 * j + 1) * s00[d]
                                   + 4.0 * b * b * aim_md_ov1d(Ed, l_cap, l_cap, i, j + 2, sp);

                            double t1 = (double)(i * (i - 1)) * (
                                (double)(j * (j - 1)) * aim_md_ov1d(Ed, l_cap, l_cap, i - 2, j - 2, sp)
                                - 2.0 * b * (double)(2 * j + 1) * aim_md_ov1d(Ed, l_cap, l_cap, i - 2, j, sp)
                                + 4.0 * b * b * aim_md_ov1d(Ed, l_cap, l_cap, i - 2, j + 2, sp));
                            double t2 = -2.0 * a * (double)(2 * i + 1) * d2b[d];
                            double t3 = 4.0 * a * a * (
                                (double)(j * (j - 1)) * aim_md_ov1d(Ed, l_cap, l_cap, i + 2, j - 2, sp)
                                - 2.0 * b * (double)(2 * j + 1) * aim_md_ov1d(Ed, l_cap, l_cap, i + 2, j, sp)
                                + 4.0 * b * b * aim_md_ov1d(Ed, l_cap, l_cap, i + 2, j + 2, sp));
                            d2ab[d] = t1 + t2 + t3;
                        }
                        double lap_lap =
                            d2ab[0] * s00[1] * s00[2] +
                            s00[0] * d2ab[1] * s00[2] +
                            s00[0] * s00[1] * d2ab[2] +
                            2.0 * (d2a[0] * d2b[1] * s00[2] +
                                   d2a[0] * s00[1] * d2b[2] +
                                   s00[0] * d2a[1] * d2b[2]);
                        sum += pa->weight * pb->weight * lap_lap;
                    }
                }
                double val = mv_pref * sum;
                mass_vel_out[(size_t)mu * (size_t)nao + (size_t)nu] = val;
                mass_vel_out[(size_t)nu * (size_t)nao + (size_t)mu] = val;
            }
        }
        free(E_buf);
    }

    if (darwin_out) {
        memset(darwin_out, 0, n2 * sizeof(double));
        double *ao = (double *)malloc((size_t)nao * sizeof(double));
        if (!ao) return AIM_ERR_NOMEM;
        const double d_pref = pi / (2.0 * c2);
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            if (wfn->atomic_Z[a] == 0.0) continue;
            if (aim_eval_ao_jet(wfn, wfn->atom_xyz + 3 * a, 0, ao) != AIM_OK) {
                free(ao);
                return AIM_ERR_RANGE;
            }
            double za = d_pref * wfn->atomic_Z[a];
            int32_t rc = aim_dger(nao, nao, za, ao, ao, darwin_out, nao);
            if (rc != AIM_OK) { free(ao); return rc; }
        }
        free(ao);
    }
    return AIM_OK;
}

/* The exchange energy of a determinant of real orbitals (xc_is_det_exchange), from the exchange matrices of its spin densities */
static int32_t aim_det_exchange_energy(aim_ctx *ctx, const aim_ints *ints, const aim_wfn *wfn, double *ex_out)
{
    const size_t n = (size_t)wfn->nao, n2 = n * n;
    if (n2 > SIZE_MAX / sizeof(double) / 2u) return AIM_ERR_RANGE;
    double *D = (double *)calloc(2u * n2, sizeof(double)), *K = (double *)calloc(2u * n2, sizeof(double));
    int32_t rc = (D && K) ? AIM_OK : AIM_ERR_NOMEM;
    int equal = 1; /* the two spins have the same density */
    for (int32_t i = 0; i < wfn->n_no && rc == AIM_OK; ++i) {
        int occ[2];
        if (!aim_det_spin_occ(wfn, i, &occ[0], &occ[1])) {
            rc = AIM_ERR_UNSUPPORTED;
            break;
        }
        if (occ[0] != occ[1]) equal = 0;
        const double *c = wfn->no_C + (size_t)i * n;
        for (int s = 0; s < 2 && rc == AIM_OK; ++s) {
            if (occ[s] != 0) rc = aim_dger(wfn->nao, wfn->nao, (double)occ[s], c, c, D + (size_t)s * n2, wfn->nao);
        }
    }
    const int32_t n_dm = equal ? 1 : 2;
    if (rc == AIM_OK) rc = aim_ints_jk(ctx, ints, n_dm, D, AIM_INTS_TAU_DEFAULT, NULL, K, NULL);
    double sum = 0.0;
    for (int32_t s = 0; s < n_dm && rc == AIM_OK; ++s) {
        double t = 0.0;
        rc = aim_md_dot_span(n2, D + (size_t)s * n2, K + (size_t)s * n2, &t);
        sum += t;
    }
    if (rc == AIM_OK) *ex_out = -0.5 * (equal ? 2.0 : 1.0) * sum;
    free(D);
    free(K);
    return rc;
}

int32_t aim_recompute_total_energy(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_ints *ints_opt,
    aim_energy_breakdown *out)
{
    if (!wfn || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->e_xc_semilocal = out->e_xc_semilocal_error = NAN;
    int32_t nao = wfn->nao;
    int32_t nat = wfn->n_atoms;
    if (nao <= 0 || nat <= 0 || !wfn->no_C || !wfn->no_occ) return AIM_ERR_ARG;

    if (ints_opt && !aim_ints_matches_wfn(ints_opt, wfn)) return AIM_ERR_ARG;
    if (wfn->em_has_vec_potential || wfn->em_n_pulse_modes || wfn->em_london_giao ||
        wfn->ext_bfield[0] || wfn->ext_bfield[1] || wfn->ext_bfield[2] || wfn->n_edf || !wfn->dm1_ao) {
        /* Not the operator AIM evaluates (a magnetic field or vector potential, an effective-core density, no density
         * matrix): the energy is not determined, and neither is any term but the repulsion of the nuclei, which a
         * comparison with the host's manifest can still use. */
        out->e_kinetic = out->e_Vnuc = out->e_1e = out->e_coulomb_J = out->e_xc_or_K = out->e_2e = NAN;
        out->e_total = out->e_mvd_rel_corr = out->e_uniform_electric = NAN;
        if (aim_center_repulsion(nat, wfn->atomic_Z, wfn->atom_xyz, wfn->center_role, &out->e_Vnn,
                                 &out->e_external_charge_self, &out->n_external_charges) != AIM_OK) out->e_Vnn = NAN;
        return AIM_ERR_UNSUPPORTED;
    }
    /* Without the pair density (a Kohn-Sham state) the energy is not defined either, but the one-electron energy of
     * the density and the repulsion of the nuclei are, and are returned with AIM_ERR_UNSUPPORTED; the pair terms
     * and the total are NaN. */
    const int pair_missing = wfn->pair_unavailable != 0;
    aim_ints *own_ints = NULL;
    const aim_ints *use_ints = ints_opt;
    if (!use_ints) {
        own_ints = aim_ints_create(wfn);
        if (!own_ints) return AIM_ERR_ARG;
        use_ints = own_ints;
    }

    const char *pname = aim_ints_provider_name(use_ints);
    snprintf(out->provider, sizeof(out->provider), "%s", pname ? pname : "internal");

    if ((size_t)nao > SIZE_MAX / sizeof(double) / (size_t)nao) {
        if (own_ints) aim_ints_destroy(own_ints);
        return AIM_ERR_RANGE;
    }
    size_t n2 = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(n2, sizeof(double));
    double *T = (double *)calloc(n2, sizeof(double));
    double *V = (double *)calloc(n2, sizeof(double));
    const double *P = wfn->dm1_ao;
    double *J = (double *)calloc(n2, sizeof(double));
    double *MV = (double *)calloc(n2, sizeof(double));
    double *DW = (double *)calloc(n2, sizeof(double));
    if (!S || !T || !V || !P || !J || !MV || !DW) {
        free(S); free(T); free(V); free(J); free(MV); free(DW);
        if (own_ints) aim_ints_destroy(own_ints);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_ints_int1e(use_ints, S, T, V);
    if (rc == AIM_OK) {
        rc = aim_md_dot_span(n2, P, T, &out->e_kinetic);
        if (rc == AIM_OK) rc = aim_md_dot_span(n2, P, V, &out->e_Vnuc);
        out->e_1e = out->e_kinetic + out->e_Vnuc;

        /* Each signed pair mode contributes lambda/2 times its Coulomb self integral.
         * The determinant and active 2-RDM constructors both use this representation. */
        int32_t n_modes = wfn->n_xc_modes;
        if (rc == AIM_OK && !pair_missing && n_modes > 0 && wfn->xc_is_det_exchange && !wfn->mo_C_im) {
            /* One determinant of real orbitals: the sum over the n (n + 1) / 2 pairs of orbitals is -1/2 tr(P_s K[P_s]) over the spins s,
             * from one pass over the integrals in place of one for each pair. The modes of a Kohn-Sham model carry the coefficient of
             * exact exchange in their weights (aim_ks_wfn.c); the orbitals do not, so it is applied here. */
            rc = aim_det_exchange_energy(ctx, use_ints, wfn, &out->e_xc_or_K);
            if (wfn->ks_defined) out->e_xc_or_K *= wfn->ks_def.exact_exchange[0];
            n_modes = 0;
        }
        double *mode_scr = (!wfn->xc_ao_mats && n_modes > 0) ? (double *)malloc(n2 * sizeof(double)) : NULL;
        if (!wfn->xc_ao_mats && n_modes > 0 && !mode_scr) rc = AIM_ERR_NOMEM;
        for (int32_t m = -1; m < n_modes && rc == AIM_OK && !pair_missing; ++m) {
            const double *mode = m < 0 ? P : aim_wfn_xc_mode_dense(wfn, m, mode_scr);
            if (!mode) { rc = AIM_ERR_UNSUPPORTED; break; }
            rc = aim_ints_jk(ctx, use_ints, 1, mode, AIM_INTS_TAU_DEFAULT, J, NULL, NULL);
            if (rc != AIM_OK) break;
            double self = 0.0;
            rc = aim_md_dot_span(n2, mode, J, &self);
            if (rc != AIM_OK) break;
            if (m < 0) out->e_coulomb_J = 0.5 * self;
            else out->e_xc_or_K += 0.5 * wfn->xc_lambdas[m] * self;
        }
        free(mode_scr);
        out->e_2e = out->e_coulomb_J + out->e_xc_or_K;
    }

    if (rc == AIM_OK && pair_missing) {
        rc = aim_center_repulsion(nat, wfn->atomic_Z, wfn->atom_xyz, wfn->center_role,
                                  &out->e_Vnn, &out->e_external_charge_self, &out->n_external_charges);
        out->e_coulomb_J = out->e_xc_or_K = out->e_2e = NAN;
        out->e_total = out->e_mvd_rel_corr = out->e_uniform_electric = NAN;
        if (rc == AIM_OK) rc = AIM_ERR_UNSUPPORTED;
    } else if (rc == AIM_OK) {
        /* nuclei with nuclei and with the external point charges; the charges among themselves are reported apart */
        rc = aim_center_repulsion(nat, wfn->atomic_Z, wfn->atom_xyz, wfn->center_role,
                                  &out->e_Vnn, &out->e_external_charge_self, &out->n_external_charges);
        if (rc == AIM_OK && (wfn->ext_efield[0] || wfn->ext_efield[1] || wfn->ext_efield[2])) {
            double dipole[3];
            rc = aim_md_molecular_dipole(wfn, NULL, dipole);
            if (rc == AIM_OK) for (int d = 0; d < 3; ++d)
                out->e_uniform_electric -= wfn->ext_efield[d] * dipole[d];
        }
        out->e_total = out->e_1e + out->e_2e + out->e_Vnn + out->e_uniform_electric;
        if (rc == AIM_OK && wfn->ks_defined) {
            /* a Kohn-Sham model: the semilocal exchange-correlation energy of the density, by atom-centred quadrature that
             * does not use the basin partition (CONVENTIONS.md 4.11.14) */
            double exc = NAN, err = NAN;
            rc = aim_ks_molecular_xc_energy(ctx, wfn, &exc, &err);
            if (rc == AIM_OK) {
                out->e_xc_semilocal = exc;
                out->e_xc_semilocal_error = err;
                out->e_total += exc;
            } else {
                out->e_total = NAN;
            }
        }
        out->e_mvd_rel_corr = NAN;
        if (aim_md_int1e_rel_scalar(wfn, MV, DW) == AIM_OK) {
            double emv = 0.0, edw = 0.0;
            rc = aim_md_dot_span(n2, P, MV, &emv);
            if (rc == AIM_OK) rc = aim_md_dot_span(n2, P, DW, &edw);
            if (rc == AIM_OK) out->e_mvd_rel_corr = emv + edw;
        }
    }

    free(S); free(T); free(V); free(J); free(MV); free(DW);
    if (own_ints) aim_ints_destroy(own_ints);
    return rc;
}

int32_t aim_md_molecular_dipole(
    const aim_wfn *wfn, const double origin[3], double dipole_out[3])
{
    if (!wfn || !dipole_out || wfn->nao <= 0) return AIM_ERR_ARG;
    if (!wfn->dm1_ao || wfn->n_edf || wfn->em_london_giao) return AIM_ERR_UNSUPPORTED;
    if (origin && (!isfinite(origin[0]) || !isfinite(origin[1]) || !isfinite(origin[2]))) {
        return AIM_ERR_ARG;
    }
    const size_t n = (size_t)wfn->nao;
    if (n > (SIZE_MAX / (3u * sizeof(double))) / n) return AIM_ERR_RANGE;
    const size_t nn = n * n;
    double *moments = malloc(3u * nn * sizeof(double));
    if (!moments) return AIM_ERR_NOMEM;
    int32_t status = aim_md_int1e_multipole(wfn, origin, 1, moments, NULL);
    if (status == AIM_OK) {
        for (size_t axis = 0; axis < 3 && status == AIM_OK; ++axis) {
            double mu = 0.0;
            const double offset = origin ? origin[axis] : 0.0;
            for (int32_t a = 0; a < wfn->n_atoms; ++a) {
                mu += wfn->atomic_Z[a] * (wfn->atom_xyz[3u * (size_t)a + axis] - offset);
            }
            double electronic = 0.0;
            status = aim_md_dot_span(nn, wfn->dm1_ao, moments + axis * nn, &electronic);
            if (status != AIM_OK) break;
            mu -= electronic;
            dipole_out[axis] = mu;
        }
    }
    free(moments);
    return status;
}
