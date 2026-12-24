/*
 * aim_wfx_4c_bie.c — 4-Component Molecular Closure Reference, Sample Compression & Driver
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"

typedef struct aim_4c_mol_ref_data {
    const aim_wfx_4c_density *d;
    int32_t n_threads;
    int32_t n_act;
    size_t  n_ch;
    double *C_re;
    double *C_im;
    double *T_re;
    double *T_im;
    size_t *row_off;
    int32_t *col_q;
    double *d_re;
    double *d_im;
    double *t_N;
    double *t_T;
    double *t_Vne;
    double *t_dx;
    double *t_dy;
    double *t_dz;
} aim_4c_mol_ref_data;

static void aim_4c_mol_tc_worker(aim_int begin, aim_int end, int32_t tid, void *user)
{
    (void)tid;
    aim_4c_mol_ref_data *mr = (aim_4c_mol_ref_data *)user;
    const int32_t n_act = mr->n_act;
    for (aim_int ch = begin; ch < end; ++ch) {
        const size_t base = (size_t)ch * (size_t)n_act;
        const double *cr = mr->C_re + base, *ci = mr->C_im + base;
        double *tr = mr->T_re + base, *ti = mr->T_im + base;
        for (int32_t p = 0; p < n_act; ++p) {
            double sr = 0.0, si = 0.0;
            const size_t r0 = mr->row_off[p], r1 = mr->row_off[p + 1];
            for (size_t k = r0; k < r1; ++k) {
                int32_t q = mr->col_q[k];
                double dr = mr->d_re[k], di = mr->d_im[k];
                double cqr = cr[q], cqi = ci[q];
                sr += dr * cqr - di * cqi;
                si += dr * cqi + di * cqr;
            }
            tr[p] = sr;
            ti[p] = si;
        }
    }
}

static void aim_4c_mol_int_worker(aim_int begin, aim_int end, int32_t tid, void *user)
{
    aim_4c_mol_ref_data *mr = (aim_4c_mol_ref_data *)user;
    const aim_wfx_4c_density *d = mr->d;
    const int32_t n_act = mr->n_act;
    const int32_t n_shells = d->n_shells;
    const double c_light = (d->c_light > 0.0) ? d->c_light : AIM_C_AU;
    const double two_c2 = 2.0 * c_light * c_light;
    const int32_t tid_ok = (tid >= 0 && tid < mr->n_threads) ? tid : 0;

    double acc_N = 0.0, acc_T = 0.0, acc_Vne = 0.0;
    double acc_dx = 0.0, acc_dy = 0.0, acc_dz = 0.0;
    int32_t max_d_l = 0;
    for (int32_t mu = 0; mu < d->n_prims; ++mu) {
        for (int32_t q = 0; q < 3; ++q) {
            if (d->terms[mu].exp_xyz[q] > max_d_l) max_d_l = d->terms[mu].exp_xyz[q];
        }
    }
    int32_t max_L = 2 * max_d_l;
    size_t max_nh = (size_t)(max_L + 1) * (size_t)(max_L + 2) * (size_t)(max_L + 3) / 6u;
    size_t e_str = (size_t)(max_d_l + 1) * (size_t)(max_d_l + 1) * (size_t)(2 * max_d_l + 2);
    double *work = (double *)malloc((2u * max_nh + 3u * e_str) * sizeof(double));
    if (!work) return;
    double *E_herm = work;
    double *RC = work + max_nh;
    double *ex = work + 2u * max_nh, *ey = ex + e_str, *ez = ex + 2u * e_str;
    double F[AIM_MAX_LPAIR + 3], seed[AIM_MAX_LPAIR + 3];

    /* Same-component block integrals: N, electronic dipole, V_ne and -2c^2 S_SS. */
    for (aim_int sai = begin; sai < end; ++sai) {
        const int32_t sa = (int32_t)sai;
        const size_t a0 = d->shell_off[sa], a1 = d->shell_off[sa + 1];
        if (a0 >= a1) continue;
        const double alpha = d->terms[a0].alpha;
        const double *A = d->terms[a0].center;
        int32_t max_la = 0, sa_has_l = 0, sa_has_s = 0;
        for (size_t mu = a0; mu < a1; ++mu) {
            const int32_t *e = d->terms[mu].exp_xyz;
            if (e[0] > max_la) max_la = e[0];
            if (e[1] > max_la) max_la = e[1];
            if (e[2] > max_la) max_la = e[2];
            if (d->prim_comp_base[mu] == 0u) sa_has_l = 1; else sa_has_s = 1;
        }

        for (int32_t sb = sa; sb < n_shells; ++sb) {
            const size_t b0 = d->shell_off[sb], b1 = d->shell_off[sb + 1];
            if (b0 >= b1) continue;
            const double beta = d->terms[b0].alpha;
            const double *B = d->terms[b0].center;
            const double p = alpha + beta, inv_p = 1.0 / p;
            const double dx = A[0] - B[0], dy = A[1] - B[1], dz = A[2] - B[2];
            const double r2 = dx * dx + dy * dy + dz * dz;
            const double K_ab = exp(-(alpha * beta * inv_p) * r2);
            if (K_ab < 1e-30) continue;

            int32_t max_lb = 0, sb_has_l = 0, sb_has_s = 0;
            for (size_t nu = b0; nu < b1; ++nu) {
                const int32_t *e = d->terms[nu].exp_xyz;
                if (e[0] > max_lb) max_lb = e[0];
                if (e[1] > max_lb) max_lb = e[1];
                if (e[2] > max_lb) max_lb = e[2];
                if (d->prim_comp_base[nu] == 0u) sb_has_l = 1; else sb_has_s = 1;
            }
            const int same_ll = sa_has_l && sb_has_l;
            const int same_ss = sa_has_s && sb_has_s;
            if (!same_ll && !same_ss) continue;

            const double P[3] = {
                (alpha * A[0] + beta * B[0]) * inv_p,
                (alpha * A[1] + beta * B[1]) * inv_p,
                (alpha * A[2] + beta * B[2]) * inv_p
            };
            aim_md_1d_gen_dyn(max_la, max_lb, p, P[0] - A[0], P[0] - B[0], K_ab, ex);
            aim_md_1d_gen_dyn(max_la, max_lb, p, P[1] - A[1], P[1] - B[1], 1.0, ey);
            aim_md_1d_gen_dyn(max_la, max_lb, p, P[2] - A[2], P[2] - B[2], 1.0, ez);
            const int32_t nt_sp = max_la + max_lb + 2;

            const double ov_pref = (AIM_SQRT_PI * sqrt(inv_p)) * (AIM_PI * inv_p);
            const double v_pref_base = 2.0 * AIM_PI * inv_p;
            int32_t max_lpair = 0;
            for (size_t mu = a0; mu < a1; ++mu) {
                const int32_t lsum_a = d->terms[mu].exp_xyz[0] + d->terms[mu].exp_xyz[1] + d->terms[mu].exp_xyz[2];
                for (size_t nu = b0; nu < b1; ++nu) {
                    if (d->prim_comp_base[mu] != d->prim_comp_base[nu]) continue;
                    const int32_t lsum_b = d->terms[nu].exp_xyz[0] + d->terms[nu].exp_xyz[1] + d->terms[nu].exp_xyz[2];
                    if (lsum_a + lsum_b > max_lpair) max_lpair = lsum_a + lsum_b;
                }
            }
            const size_t nh = (size_t)aim_tuv_idx(max_lpair + 1, 0, 0);
            memset(E_herm, 0, nh * sizeof(double));

            for (size_t mu = a0; mu < a1; ++mu) {
                const int32_t ax = d->terms[mu].exp_xyz[0], ay = d->terms[mu].exp_xyz[1], az = d->terms[mu].exp_xyz[2];
                const uint8_t ca = d->prim_comp_base[mu];
                const size_t ma0 = (mu * 2u + 0u) * (size_t)n_act, ma1 = (mu * 2u + 1u) * (size_t)n_act;
                for (size_t nu = b0; nu < b1; ++nu) {
                    if (d->prim_comp_base[nu] != ca) continue;
                    const int32_t bx = d->terms[nu].exp_xyz[0], by = d->terms[nu].exp_xyz[1], bz = d->terms[nu].exp_xyz[2];
                    const size_t nb0 = (nu * 2u + 0u) * (size_t)n_act, nb1 = (nu * 2u + 1u) * (size_t)n_act;
                    double gam = 0.0;
                    for (int32_t k = 0; k < n_act; ++k) {
                        gam += (mr->C_re[ma0 + k] * mr->T_re[nb0 + k] + mr->C_im[ma0 + k] * mr->T_im[nb0 + k]) +
                               (mr->C_re[ma1 + k] * mr->T_re[nb1 + k] + mr->C_im[ma1 + k] * mr->T_im[nb1 + k]);
                    }
                    if (sa != sb) {
                        double gam_rev = 0.0;
                        for (int32_t k = 0; k < n_act; ++k) {
                            gam_rev += (mr->C_re[nb0 + k] * mr->T_re[ma0 + k] + mr->C_im[nb0 + k] * mr->T_im[ma0 + k]) +
                                       (mr->C_re[nb1 + k] * mr->T_re[ma1 + k] + mr->C_im[nb1 + k] * mr->T_im[ma1 + k]);
                        }
                        gam += gam_rev;
                    }
                    if (gam == 0.0) continue;

                    const double sx0 = aim_md_1d_val(ex, max_lb, nt_sp, ax, bx, 0);
                    const double sy0 = aim_md_1d_val(ey, max_lb, nt_sp, ay, by, 0);
                    const double sz0 = aim_md_1d_val(ez, max_lb, nt_sp, az, bz, 0);
                    const double S_mn = ov_pref * sx0 * sy0 * sz0;
                    acc_N += gam * S_mn;
                    if (ca == 2u) acc_T -= two_c2 * gam * S_mn;

                    const double sx1 = P[0] * sx0 + aim_md_1d_val(ex, max_lb, nt_sp, ax, bx, 1);
                    const double sy1 = P[1] * sy0 + aim_md_1d_val(ey, max_lb, nt_sp, ay, by, 1);
                    const double sz1 = P[2] * sz0 + aim_md_1d_val(ez, max_lb, nt_sp, az, bz, 1);
                    acc_dx -= gam * ov_pref * sx1 * sy0 * sz0;
                    acc_dy -= gam * ov_pref * sx0 * sy1 * sz0;
                    acc_dz -= gam * ov_pref * sx0 * sy0 * sz1;

                    for (int32_t t = 0; t <= ax + bx; ++t) {
                        double exv = aim_md_1d_val(ex, max_lb, nt_sp, ax, bx, t) * gam;
                        if (exv == 0.0) continue;
                        for (int32_t u = 0; u <= ay + by; ++u) {
                            double exy = exv * aim_md_1d_val(ey, max_lb, nt_sp, ay, by, u);
                            if (exy == 0.0) continue;
                            for (int32_t v = 0; v <= az + bz; ++v) {
                                double ezv = aim_md_1d_val(ez, max_lb, nt_sp, az, bz, v);
                                if (ezv != 0.0) E_herm[aim_tuv_idx(t, u, v)] += exy * ezv;
                            }
                        }
                    }
                }
            }

            /* Nuclear attraction sum over all atoms for this shell pair */
            for (int32_t atom = 0; atom < d->n_atoms; ++atom) {
                double zb = d->atomic_Z[atom];
                if (zb == 0.0) continue;
                double zeta = d->nuclear_zeta ? d->nuclear_zeta[atom] : 0.0;
                double p_eff = (zeta > 0.0) ? (p * zeta) / (p + zeta) : p;
                double v_pref = v_pref_base * ((zeta > 0.0) ? sqrt(zeta / (p + zeta)) : 1.0);
                double X = P[0] - d->atom_xyz[3 * atom + 0];
                double Y = P[1] - d->atom_xyz[3 * atom + 1];
                double Z = P[2] - d->atom_xyz[3 * atom + 2];
                double T = p_eff * (X * X + Y * Y + Z * Z);
                aim_boys_vec(max_lpair, T, F);
                double f = v_pref;
                for (int32_t n = 0; n <= max_lpair; ++n) {
                    seed[n] = f * F[n];
                    f *= -2.0 * p_eff;
                }
                aim_hermite_seeded_R(max_lpair, X, Y, Z, seed, RC);
                double sum_r = 0.0;
                for (size_t h = 0; h < nh; ++h) sum_r += E_herm[h] * RC[h];
                acc_Vne -= zb * sum_r;
            }
        }

        /* 2. 4c Dirac alpha . grad kinetic coupling L <-> S */
        if (d->n_prim_s > 0 && sa_has_l) {
            for (int32_t sb = 0; sb < n_shells; ++sb) {
                const size_t b0 = d->shell_off[sb], b1 = d->shell_off[sb + 1];
                if (b0 >= b1) continue;
                const double beta = d->terms[b0].alpha;
                const double *B = d->terms[b0].center;
                const double p = alpha + beta, inv_p = 1.0 / p;
                const double dx = A[0] - B[0], dy = A[1] - B[1], dz = A[2] - B[2];
                const double r2 = dx * dx + dy * dy + dz * dz;
                const double K_ab = exp(-(alpha * beta * inv_p) * r2);
                if (K_ab < 1e-30) continue;

                int32_t max_lb = 0, sb_has_s = 0;
                for (size_t nu = b0; nu < b1; ++nu) {
                    const int32_t *e = d->terms[nu].exp_xyz;
                    if (e[0] > max_lb) max_lb = e[0];
                    if (e[1] > max_lb) max_lb = e[1];
                    if (e[2] > max_lb) max_lb = e[2];
                    if (d->prim_comp_base[nu] == 2u) sb_has_s = 1;
                }
                if (!sb_has_s) continue;

                const double P[3] = {
                    (alpha * A[0] + beta * B[0]) * inv_p,
                    (alpha * A[1] + beta * B[1]) * inv_p,
                    (alpha * A[2] + beta * B[2]) * inv_p
                };
                aim_md_1d_gen_dyn(max_la, max_lb, p, P[0] - A[0], P[0] - B[0], K_ab, ex);
                aim_md_1d_gen_dyn(max_la, max_lb, p, P[1] - A[1], P[1] - B[1], 1.0, ey);
                aim_md_1d_gen_dyn(max_la, max_lb, p, P[2] - A[2], P[2] - B[2], 1.0, ez);
                const int32_t nt_ls = max_la + max_lb + 2;
                const double ov_pref = (AIM_SQRT_PI * sqrt(inv_p)) * (AIM_PI * inv_p);
                const double pbx = P[0] - B[0], pby = P[1] - B[1], pbz = P[2] - B[2];

                for (size_t mu = a0; mu < a1; ++mu) {
                    if (d->prim_comp_base[mu] != 0u) continue;
                    const int32_t ax = d->terms[mu].exp_xyz[0], ay = d->terms[mu].exp_xyz[1], az = d->terms[mu].exp_xyz[2];
                    const size_t ma0 = (mu * 2u + 0u) * (size_t)n_act, ma1 = (mu * 2u + 1u) * (size_t)n_act;
                    for (size_t nu = b0; nu < b1; ++nu) {
                        if (d->prim_comp_base[nu] != 2u) continue;
                        const int32_t bx = d->terms[nu].exp_xyz[0], by = d->terms[nu].exp_xyz[1], bz = d->terms[nu].exp_xyz[2];
                        const size_t nb0 = (nu * 2u + 0u) * (size_t)n_act, nb1 = (nu * 2u + 1u) * (size_t)n_act;

                        const double sx0 = aim_md_1d_val(ex, max_lb, nt_ls, ax, bx, 0);
                        const double sy0 = aim_md_1d_val(ey, max_lb, nt_ls, ay, by, 0);
                        const double sz0 = aim_md_1d_val(ez, max_lb, nt_ls, az, bz, 0);
                        const double dx_1d = (bx > 0 ? (double)bx * aim_md_1d_val(ex, max_lb, nt_ls, ax, bx - 1, 0) : 0.0) -
                                             2.0 * beta * (pbx * sx0 + aim_md_1d_val(ex, max_lb, nt_ls, ax, bx, 1));
                        const double dy_1d = (by > 0 ? (double)by * aim_md_1d_val(ey, max_lb, nt_ls, ay, by - 1, 0) : 0.0) -
                                             2.0 * beta * (pby * sy0 + aim_md_1d_val(ey, max_lb, nt_ls, ay, by, 1));
                        const double dz_1d = (bz > 0 ? (double)bz * aim_md_1d_val(ez, max_lb, nt_ls, az, bz - 1, 0) : 0.0) -
                                             2.0 * beta * (pbz * sz0 + aim_md_1d_val(ez, max_lb, nt_ls, az, bz, 1));
                        const double Dx = ov_pref * dx_1d * sy0 * sz0;
                        const double Dy = ov_pref * sx0 * dy_1d * sz0;
                        const double Dz = ov_pref * sx0 * sy0 * dz_1d;

                        /* W_0(bra L, ket S) and W_1(bra S, ket L): W_AB(i, j) = sum_p C_{i, p}^* T_{j, p} */
                        double w0_01_r = 0.0, w0_01_i = 0.0, w0_10_r = 0.0, w0_10_i = 0.0;
                        double w0_00_i = 0.0, w0_11_i = 0.0;
                        double w1_01_r = 0.0, w1_01_i = 0.0, w1_10_r = 0.0, w1_10_i = 0.0;
                        double w1_00_i = 0.0, w1_11_i = 0.0;
                        for (int32_t k = 0; k < n_act; ++k) {
                            const double ca0r = mr->C_re[ma0 + k], ca0i = mr->C_im[ma0 + k];
                            const double ca1r = mr->C_re[ma1 + k], ca1i = mr->C_im[ma1 + k];
                            const double ta0r = mr->T_re[ma0 + k], ta0i = mr->T_im[ma0 + k];
                            const double ta1r = mr->T_re[ma1 + k], ta1i = mr->T_im[ma1 + k];
                            const double cb0r = mr->C_re[nb0 + k], cb0i = mr->C_im[nb0 + k];
                            const double cb1r = mr->C_re[nb1 + k], cb1i = mr->C_im[nb1 + k];
                            const double tb0r = mr->T_re[nb0 + k], tb0i = mr->T_im[nb0 + k];
                            const double tb1r = mr->T_re[nb1 + k], tb1i = mr->T_im[nb1 + k];

                            w0_01_r += ca0r * tb1r + ca0i * tb1i;
                            w0_01_i += ca0r * tb1i - ca0i * tb1r;
                            w0_10_r += ca1r * tb0r + ca1i * tb0i;
                            w0_10_i += ca1r * tb0i - ca1i * tb0r;
                            w0_00_i += ca0r * tb0i - ca0i * tb0r;
                            w0_11_i += ca1r * tb1i - ca1i * tb1r;

                            w1_01_r += cb0r * ta1r + cb0i * ta1i;
                            w1_01_i += cb0r * ta1i - cb0i * ta1r;
                            w1_10_r += cb1r * ta0r + cb1i * ta0i;
                            w1_10_i += cb1r * ta0i - cb1i * ta0r;
                            w1_00_i += cb0r * ta0i - cb0i * ta0r;
                            w1_11_i += cb1r * ta1i - cb1i * ta1r;
                        }
                        const double gx = w0_01_i + w0_10_i - (w1_01_i + w1_10_i);
                        const double gy = -w0_01_r + w0_10_r - (-w1_01_r + w1_10_r);
                        const double gz = w0_00_i - w0_11_i - (w1_00_i - w1_11_i);
                        acc_T += c_light * (gx * Dx + gy * Dy + gz * Dz);
                    }
                }
            }
        }
    }

    free(work);
    mr->t_N[tid_ok]   += acc_N;
    mr->t_T[tid_ok]   += acc_T;
    mr->t_Vne[tid_ok] += acc_Vne;
    mr->t_dx[tid_ok]  += acc_dx;
    mr->t_dy[tid_ok]  += acc_dy;
    mr->t_dz[tid_ok]  += acc_dz;
}

int32_t aim_4c_mol_ref_1e(
    aim_ctx *ctx, const aim_wfx_4c_density *d,
    double *ref_N_out, double *ref_T_out, double *ref_Vne_out, double ref_dipole_out[3])
{
    if (!d || !ref_N_out || !ref_T_out || !ref_Vne_out || !ref_dipole_out) return AIM_ERR_ARG;
    *ref_N_out = 0.0; *ref_T_out = d->n_prim_s > 0 ? 0.0 : NAN; *ref_Vne_out = 0.0;
    ref_dipole_out[0] = ref_dipole_out[1] = ref_dipole_out[2] = 0.0;
    if (d->n_active_spinors <= 0 || d->n_prims <= 0 || d->n_shells <= 0) return AIM_OK;

    const int32_t n_act = d->n_active_spinors;
    const size_t n_ch = (size_t)d->n_prims * 2u;
    const int32_t nt = aim_ctx_num_threads(ctx) > 0 ? aim_ctx_num_threads(ctx) : 1;

    double *C_re = (double *)calloc(n_ch * (size_t)n_act, sizeof(double));
    double *C_im = (double *)calloc(n_ch * (size_t)n_act, sizeof(double));
    double *T_re = (double *)calloc(n_ch * (size_t)n_act, sizeof(double));
    double *T_im = (double *)calloc(n_ch * (size_t)n_act, sizeof(double));
    size_t *row_off = (size_t *)calloc((size_t)n_act + 1u, sizeof(size_t));
    size_t *row_pos = (size_t *)calloc((size_t)n_act, sizeof(size_t));
    int32_t *col_q = (int32_t *)malloc((d->n_nz > 0 ? d->n_nz : 1u) * sizeof(int32_t));
    double *d_re = (double *)malloc((d->n_nz > 0 ? d->n_nz : 1u) * sizeof(double));
    double *d_im = (double *)malloc((d->n_nz > 0 ? d->n_nz : 1u) * sizeof(double));
    double *t_N = (double *)calloc((size_t)nt, sizeof(double));
    double *t_T = (double *)calloc((size_t)nt, sizeof(double));
    double *t_V = (double *)calloc((size_t)nt, sizeof(double));
    double *tdx = (double *)calloc((size_t)nt, sizeof(double));
    double *tdy = (double *)calloc((size_t)nt, sizeof(double));
    double *tdz = (double *)calloc((size_t)nt, sizeof(double));

    if (!C_re || !C_im || !T_re || !T_im || !row_off || !row_pos || !col_q || !d_re || !d_im ||
        !t_N || !t_T || !t_V || !tdx || !tdy || !tdz) {
        free(C_re); free(C_im); free(T_re); free(T_im); free(row_off); free(row_pos);
        free(col_q); free(d_re); free(d_im);
        free(t_N); free(t_T); free(t_V); free(tdx); free(tdy); free(tdz);
        return AIM_ERR_NOMEM;
    }

    for (size_t ch = 0; ch < n_ch; ++ch) {
        for (size_t idx = d->nz_c_off[ch]; idx < d->nz_c_off[ch + 1u]; ++idx) {
            int32_t ai = d->nz_c_ai[idx];
            C_re[ch * (size_t)n_act + (size_t)ai] = d->nz_c_re[idx];
            C_im[ch * (size_t)n_act + (size_t)ai] = d->nz_c_im[idx];
        }
    }
    for (size_t k = 0; k < d->n_nz; ++k) ++row_off[d->nz_ai_p[k] + 1];
    for (int32_t p = 0; p < n_act; ++p) row_off[p + 1] += row_off[p];
    memcpy(row_pos, row_off, (size_t)n_act * sizeof(size_t));
    for (size_t k = 0; k < d->n_nz; ++k) {
        int32_t p = d->nz_ai_p[k];
        size_t dst = row_pos[p]++;
        col_q[dst] = d->nz_ai_q[k];
        d_re[dst] = d->nz_re[k];
        d_im[dst] = d->nz_im[k];
    }

    aim_4c_mol_ref_data mr = {
        d, nt, n_act, n_ch, C_re, C_im, T_re, T_im, row_off, col_q, d_re, d_im,
        t_N, t_T, t_V, tdx, tdy, tdz
    };
    aim_parallel_for(ctx, (aim_int)n_ch, aim_4c_mol_tc_worker, &mr);
    aim_parallel_for(ctx, (aim_int)d->n_shells, aim_4c_mol_int_worker, &mr);

    for (int32_t t = 0; t < nt; ++t) {
        *ref_N_out += t_N[t];
        *ref_T_out += t_T[t];
        *ref_Vne_out += t_V[t];
        ref_dipole_out[0] += tdx[t];
        ref_dipole_out[1] += tdy[t];
        ref_dipole_out[2] += tdz[t];
    }
    free(C_re); free(C_im); free(T_re); free(T_im); free(row_off); free(row_pos);
    free(col_q); free(d_re); free(d_im);
    free(t_N); free(t_T); free(t_V); free(tdx); free(tdy); free(tdz);
    return AIM_OK;
}

typedef struct aim_4c_ref_herm_tab {
    int32_t max_L;
    int32_t nh;
    uint8_t *rec_axis;
    int32_t *rec_i1;
    int32_t *rec_i2;
    double *rec_c2;
} aim_4c_ref_herm_tab;

static int32_t aim_4c_ref_herm_tab_init(int32_t max_L, aim_4c_ref_herm_tab *tab)
{
    memset(tab, 0, sizeof(*tab));
    if (max_L < 0) max_L = 0;
    tab->max_L = max_L;
    tab->nh = (max_L + 1) * (max_L + 2) * (max_L + 3) / 6;
    tab->rec_axis = (uint8_t *)calloc((size_t)tab->nh, sizeof(uint8_t));
    tab->rec_i1 = (int32_t *)calloc((size_t)tab->nh, sizeof(int32_t));
    tab->rec_i2 = (int32_t *)calloc((size_t)tab->nh, sizeof(int32_t));
    tab->rec_c2 = (double *)calloc((size_t)tab->nh, sizeof(double));
    if (!tab->rec_axis || !tab->rec_i1 || !tab->rec_i2 || !tab->rec_c2) {
        free(tab->rec_axis); free(tab->rec_i1); free(tab->rec_i2); free(tab->rec_c2);
        memset(tab, 0, sizeof(*tab));
        return AIM_ERR_NOMEM;
    }
    for (int32_t s = 1; s <= max_L; ++s) {
        for (int32_t t = s; t >= 0; --t) {
            for (int32_t u = s - t; u >= 0; --u) {
                int32_t v = s - t - u;
                int32_t h = aim_tuv_idx(t, u, v);
                if (t > 0) {
                    tab->rec_axis[h] = 0;
                    tab->rec_i1[h] = aim_tuv_idx(t - 1, u, v);
                    tab->rec_c2[h] = (double)(t - 1);
                    tab->rec_i2[h] = (t > 1) ? aim_tuv_idx(t - 2, u, v) : 0;
                } else if (u > 0) {
                    tab->rec_axis[h] = 1;
                    tab->rec_i1[h] = aim_tuv_idx(0, u - 1, v);
                    tab->rec_c2[h] = (double)(u - 1);
                    tab->rec_i2[h] = (u > 1) ? aim_tuv_idx(0, u - 2, v) : 0;
                } else {
                    tab->rec_axis[h] = 2;
                    tab->rec_i1[h] = aim_tuv_idx(0, 0, v - 1);
                    tab->rec_c2[h] = (double)(v - 1);
                    tab->rec_i2[h] = (v > 1) ? aim_tuv_idx(0, 0, v - 2) : 0;
                }
            }
        }
    }
    return AIM_OK;
}

static void aim_4c_ref_herm_tab_free(aim_4c_ref_herm_tab *tab)
{
    free(tab->rec_axis); free(tab->rec_i1); free(tab->rec_i2); free(tab->rec_c2);
    memset(tab, 0, sizeof(*tab));
}

static void aim_4c_boys_arb(int32_t m_max, double T, double *F)
{
    if (T <= 1e-15) {
        for (int32_t m = 0; m <= m_max; ++m) {
            F[m] = 1.0 / (double)(2 * m + 1) - T / (double)(2 * m + 3);
        }
        return;
    }
    const double asym_T = (m_max > 13) ? (2.5 * (double)m_max + 70.0) : 62.0;
    if (T >= asym_T) {
        const double inv_2T = 0.5 / T;
        F[0] = 0.5 * AIM_SQRT_PI / sqrt(T);
        for (int32_t m = 1; m <= m_max; ++m) F[m] = (double)(2 * m - 1) * inv_2T * F[m - 1];
        return;
    }
    const double exp_mT = exp(-T);
    const double down_T = (m_max > 13) ? ((double)m_max + 20.0) : 18.0;
    if (T < down_T) {
        const int32_t m_seed = m_max + 24;
        const double two_T = 2.0 * T;
        double denom = (double)(2 * m_seed + 1);
        double term = 1.0 / denom;
        double sum = term;
        for (int32_t k = 1; k < 200; ++k) {
            denom += 2.0;
            term *= two_T / denom;
            sum += term;
            if (term <= 1e-16 * sum) break;
        }
        double fm = exp_mT * sum;
        for (int32_t m = m_seed - 1; m >= 0; --m) {
            fm = (two_T * fm + exp_mT) / (double)(2 * m + 1);
            if (m <= m_max) F[m] = fm;
        }
    } else {
        const double sT = sqrt(T);
        const double inv_2T = 0.5 / T;
        F[0] = (0.5 * AIM_SQRT_PI / sT) * erf(sT);
        for (int32_t m = 0; m < m_max; ++m) F[m + 1] = ((double)(2 * m + 1) * F[m] - exp_mT) * inv_2T;
    }
}

static void aim_4c_hermite_R_arb(
    int32_t L, const double X[3], const double *seed,
    const aim_4c_ref_herm_tab *tab, double *R)
{
    R[0] = seed[L];
    for (int32_t n = L - 1; n >= 0; --n) {
        const int32_t k = L - n;
        const int32_t nh = (k + 1) * (k + 2) * (k + 3) / 6;
        for (int32_t h = nh - 1; h > 0; --h) {
            R[h] = X[tab->rec_axis[h]] * R[tab->rec_i1[h]] + tab->rec_c2[h] * R[tab->rec_i2[h]];
        }
        R[0] = seed[n];
    }
}

static int32_t aim_4c_primitive_pair_E(
    const aim_prim_term *a, const aim_prim_term *b,
    double *Ex, double *Ey, double *Ez, size_t capacity,
    double *product_exponent_out, double product_center_out[3], double *weight_out)
{
    if (!a || !b || !Ex || !Ey || !Ez || !product_exponent_out || !product_center_out || !weight_out)
        return AIM_ERR_ARG;
    if (!isfinite(a->alpha) || !(a->alpha > 0.0) || !isfinite(b->alpha) || !(b->alpha > 0.0) ||
        !isfinite(a->weight) || !isfinite(b->weight)) return AIM_ERR_ARG;
    int32_t la[3], lb[3], max_la = 0, max_lb = 0;
    for (int32_t axis = 0; axis < 3; ++axis) {
        if (!isfinite(a->center[axis]) || !isfinite(b->center[axis]) ||
            a->exp_xyz[axis] < 0 || a->exp_xyz[axis] > AIM_MAX_ANGULAR_MOMENTUM ||
            b->exp_xyz[axis] < 0 || b->exp_xyz[axis] > AIM_MAX_ANGULAR_MOMENTUM)
            return AIM_ERR_ARG;
        la[axis] = a->exp_xyz[axis];
        lb[axis] = b->exp_xyz[axis];
        if (la[axis] > max_la) max_la = la[axis];
        if (lb[axis] > max_lb) max_lb = lb[axis];
    }
    const size_t needed = (size_t)(max_la + 1) * (size_t)(max_lb + 1) *
                          (size_t)(max_la + max_lb + 2);
    if (needed > capacity) return AIM_ERR_RANGE;
    const double p = a->alpha + b->alpha;
    if (!isfinite(p) || !(p > 0.0)) return AIM_ERR_RANGE;
    const double mu = a->alpha * b->alpha / p;
    double r2 = 0.0;
    for (int32_t axis = 0; axis < 3; ++axis) {
        const double dx = a->center[axis] - b->center[axis];
        r2 += dx * dx;
        product_center_out[axis] = (a->alpha * a->center[axis] + b->alpha * b->center[axis]) / p;
    }
    const double kab = exp(-mu * r2);
    if (!isfinite(kab)) return AIM_ERR_RANGE;
    const double PmA[3] = {
        product_center_out[0] - a->center[0],
        product_center_out[1] - a->center[1],
        product_center_out[2] - a->center[2]
    };
    const double PmB[3] = {
        product_center_out[0] - b->center[0],
        product_center_out[1] - b->center[1],
        product_center_out[2] - b->center[2]
    };
    aim_md_1d_gen_dyn(la[0], lb[0], p, PmA[0], PmB[0], kab, Ex);
    aim_md_1d_gen_dyn(la[1], lb[1], p, PmA[1], PmB[1], 1.0, Ey);
    aim_md_1d_gen_dyn(la[2], lb[2], p, PmA[2], PmB[2], 1.0, Ez);
    *product_exponent_out = p;
    *weight_out = a->weight * b->weight;
    return isfinite(*weight_out) ? AIM_OK : AIM_ERR_RANGE;
}

int32_t aim_4c_breit_retardation_primitive_integrals(
    const aim_prim_term *a, const aim_prim_term *b,
    const aim_prim_term *c, const aim_prim_term *d,
    double hessian_out[6])
{
    if (!a || !b || !c || !d || !hessian_out) return AIM_ERR_ARG;
    int32_t la_sum = 0, lb_sum = 0, max_left = 0, max_right = 0;
    for (int32_t axis = 0; axis < 3; ++axis) {
        if (a->exp_xyz[axis] < 0 || b->exp_xyz[axis] < 0 ||
            c->exp_xyz[axis] < 0 || d->exp_xyz[axis] < 0 ||
            a->exp_xyz[axis] > AIM_MAX_ANGULAR_MOMENTUM || b->exp_xyz[axis] > AIM_MAX_ANGULAR_MOMENTUM ||
            c->exp_xyz[axis] > AIM_MAX_ANGULAR_MOMENTUM || d->exp_xyz[axis] > AIM_MAX_ANGULAR_MOMENTUM)
            return AIM_ERR_ARG;
        const int32_t la = a->exp_xyz[axis] + b->exp_xyz[axis];
        const int32_t lb = c->exp_xyz[axis] + d->exp_xyz[axis];
        la_sum += la;
        lb_sum += lb;
        if (a->exp_xyz[axis] > max_left) max_left = a->exp_xyz[axis];
        if (c->exp_xyz[axis] > max_left) max_left = c->exp_xyz[axis];
        if (b->exp_xyz[axis] > max_right) max_right = b->exp_xyz[axis];
        if (d->exp_xyz[axis] > max_right) max_right = d->exp_xyz[axis];
    }
    const int32_t L = la_sum + lb_sum + 2;
    if (L < 2 || L > INT32_MAX / 16) return AIM_ERR_RANGE;
    const size_t e_capacity = (size_t)(max_left + 1) * (size_t)(max_right + 1) *
                              (size_t)(max_left + max_right + 2);
    if (e_capacity > SIZE_MAX / (6u * sizeof(double))) return AIM_ERR_RANGE;
    double *E = (double *)calloc(6u * e_capacity, sizeof(double));
    double *F = (double *)calloc((size_t)L + 1u, sizeof(double));
    double *seed = (double *)calloc((size_t)L + 1u, sizeof(double));
    aim_4c_ref_herm_tab htab;
    memset(&htab, 0, sizeof(htab));
    int32_t rc = aim_4c_ref_herm_tab_init(L, &htab);
    double *RK = rc == AIM_OK ? (double *)calloc((size_t)htab.nh, sizeof(double)) : NULL;
    if (!E || !F || !seed || !RK) {
        free(E); free(F); free(seed); free(RK);
        aim_4c_ref_herm_tab_free(&htab);
        return rc == AIM_OK ? AIM_ERR_NOMEM : rc;
    }
    double pa = 0.0, pb = 0.0, wa = 0.0, wb = 0.0, Pa[3], Pb[3];
    rc = aim_4c_primitive_pair_E(a, b, E, E + e_capacity, E + 2u * e_capacity,
                                 e_capacity, &pa, Pa, &wa);
    if (rc == AIM_OK)
        rc = aim_4c_primitive_pair_E(c, d, E + 3u * e_capacity, E + 4u * e_capacity,
                                     E + 5u * e_capacity, e_capacity, &pb, Pb, &wb);
    if (rc != AIM_OK) {
        free(E); free(F); free(seed); free(RK);
        aim_4c_ref_herm_tab_free(&htab);
        return rc;
    }
    const double sum_p = pa + pb;
    const double theta = pa * pb / sum_p;
    const double X[3] = {Pa[0] - Pb[0], Pa[1] - Pb[1], Pa[2] - Pb[2]};
    const double T = theta * (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]);
    if (!isfinite(theta) || !(theta > 0.0) || !isfinite(T)) {
        free(E); free(F); free(seed); free(RK);
        aim_4c_ref_herm_tab_free(&htab);
        return AIM_ERR_RANGE;
    }
    aim_4c_boys_arb(L, T, F);
    const double gfac = pow(AIM_PI / sum_p, 1.5);
    const double prefK2 = gfac * (-AIM_PI / (theta * theta));
    const double Km0 = -((2.0 * T + 1.0) * F[0] + exp(-T));
    seed[0] = prefK2 * Km0;
    double m2tk = -2.0 * theta;
    for (int32_t n = 1; n <= L; ++n) {
        seed[n] = prefK2 * m2tk * (F[n - 1] - F[n]);
        m2tk *= (-2.0 * theta);
    }
    aim_4c_hermite_R_arb(L, X, seed, &htab, RK);

    const double *Ea[3] = {E, E + e_capacity, E + 2u * e_capacity};
    const double *Eb[3] = {E + 3u * e_capacity, E + 4u * e_capacity, E + 5u * e_capacity};
    const int32_t ma[3] = {a->exp_xyz[0] + b->exp_xyz[0],
                           a->exp_xyz[1] + b->exp_xyz[1],
                           a->exp_xyz[2] + b->exp_xyz[2]};
    const int32_t mb[3] = {c->exp_xyz[0] + d->exp_xyz[0],
                           c->exp_xyz[1] + d->exp_xyz[1],
                           c->exp_xyz[2] + d->exp_xyz[2]};
    const int32_t nta[3] = {a->exp_xyz[0] + b->exp_xyz[0] + 2,
                            a->exp_xyz[1] + b->exp_xyz[1] + 2,
                            a->exp_xyz[2] + b->exp_xyz[2] + 2};
    const int32_t ntb[3] = {c->exp_xyz[0] + d->exp_xyz[0] + 2,
                            c->exp_xyz[1] + d->exp_xyz[1] + 2,
                            c->exp_xyz[2] + d->exp_xyz[2] + 2};
    double hessian[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for (int32_t tx = 0; tx <= ma[0]; ++tx)
        for (int32_t ty = 0; ty <= ma[1]; ++ty)
            for (int32_t tz = 0; tz <= ma[2]; ++tz) {
                const double ea = wa * aim_md_1d_val(Ea[0], b->exp_xyz[0], nta[0], a->exp_xyz[0], b->exp_xyz[0], tx) *
                                  aim_md_1d_val(Ea[1], b->exp_xyz[1], nta[1], a->exp_xyz[1], b->exp_xyz[1], ty) *
                                  aim_md_1d_val(Ea[2], b->exp_xyz[2], nta[2], a->exp_xyz[2], b->exp_xyz[2], tz);
                if (ea == 0.0) continue;
                for (int32_t ux = 0; ux <= mb[0]; ++ux)
                    for (int32_t uy = 0; uy <= mb[1]; ++uy)
                        for (int32_t uz = 0; uz <= mb[2]; ++uz) {
                            const double eb = wb * aim_md_1d_val(Eb[0], d->exp_xyz[0], ntb[0], c->exp_xyz[0], d->exp_xyz[0], ux) *
                                              aim_md_1d_val(Eb[1], d->exp_xyz[1], ntb[1], c->exp_xyz[1], d->exp_xyz[1], uy) *
                                              aim_md_1d_val(Eb[2], d->exp_xyz[2], ntb[2], c->exp_xyz[2], d->exp_xyz[2], uz);
                            if (eb == 0.0) continue;
                            const double e = ea * eb * (((ux + uy + uz) & 1) ? -1.0 : 1.0);
                            const int32_t txu = tx + ux, tyu = ty + uy, tzu = tz + uz;
                            hessian[0] += e * RK[aim_tuv_idx(txu + 2, tyu, tzu)];
                            hessian[1] += e * RK[aim_tuv_idx(txu + 1, tyu + 1, tzu)];
                            hessian[2] += e * RK[aim_tuv_idx(txu + 1, tyu, tzu + 1)];
                            hessian[3] += e * RK[aim_tuv_idx(txu, tyu + 2, tzu)];
                            hessian[4] += e * RK[aim_tuv_idx(txu, tyu + 1, tzu + 1)];
                            hessian[5] += e * RK[aim_tuv_idx(txu, tyu, tzu + 2)];
                        }
            }
    for (int32_t k = 0; k < 6; ++k) {
        if (!isfinite(hessian[k])) {
            free(E); free(F); free(seed); free(RK);
            aim_4c_ref_herm_tab_free(&htab);
            return AIM_ERR_PRECISION;
        }
        hessian_out[k] = hessian[k];
    }
    free(E); free(F); free(seed); free(RK);
    aim_4c_ref_herm_tab_free(&htab);
    return AIM_OK;
}

typedef struct aim_4c_nz_h_entry {
    uint8_t t, u, v;
    double val;
} aim_4c_nz_h_entry;

typedef struct aim_4c_ref_hartree_ctx {
    const aim_4c_bie_engine *eng;
    const aim_4c_ref_herm_tab *htab;
    const size_t *hc_off;
    const aim_4c_nz_h_entry *hc_nz;
    const aim_4c_nz_h_entry *hc_nz_sgn;
    const size_t *hg_off;
    const aim_4c_nz_h_entry *hgx_nz, *hgy_nz, *hgz_nz;
    const aim_4c_nz_h_entry *hgx_sgn, *hgy_sgn, *hgz_sgn;
    int32_t n_threads;
    double *thr_hc, *thr_hg, *thr_hb;
} aim_4c_ref_hartree_ctx;

static void aim_4c_ref_hartree_row(
    const aim_4c_ref_hartree_ctx *hc, size_t i,
    double *F, double *seed, double *RC, double *RK,
    double *acc_c, double *acc_g, double *acc_b)
{
    const aim_4c_bie_engine *eng = hc->eng;
    const aim_4c_sp_pair *sp1 = &eng->sp_pairs[i];
    const size_t c1_b = hc->hc_off[i], c1_e = hc->hc_off[i + 1u];
    const size_t g1_b = hc->hg_off[i], g1_e = hc->hg_off[i + 1u];
    const int do1_c = (eng->need_coul && c1_b < c1_e);
    const int do1_g = (eng->need_gaunt && g1_b < g1_e);
    if (!do1_c && !do1_g) return;

    const double p1 = sp1->p;
    for (size_t j = i; j < eng->n_sp_pairs; ++j) {
        const aim_4c_sp_pair *sp2 = &eng->sp_pairs[j];
        const size_t c2_b = hc->hc_off[j], c2_e = hc->hc_off[j + 1u];
        const size_t g2_b = hc->hg_off[j], g2_e = hc->hg_off[j + 1u];
        const int do_c = do1_c && (c2_b < c2_e);
        const int do_g = do1_g && (g2_b < g2_e);
        const int do_b = eng->need_breit && do_g;
        if (!do_c && !do_g) continue;

        const double p2 = sp2->p;
        const double sum_p = p1 + p2;
        const double theta = (p1 * p2) / sum_p;
        const double X[3] = {
            sp1->P[0] - sp2->P[0],
            sp1->P[1] - sp2->P[1],
            sp1->P[2] - sp2->P[2]
        };
        const double T = theta * (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]);
        const int32_t L_c = do_c ? (sp1->L_c + sp2->L_c) : 0;
        const int32_t L_g = do_g ? (sp1->L_ls + sp2->L_ls) : 0;
        const int32_t L_rc = L_c > L_g ? L_c : L_g;
        const int32_t L_rk = do_b ? (L_g + 2) : 0;
        const int32_t L_boys = L_rk > L_rc ? L_rk : L_rc;

        aim_4c_boys_arb(L_boys, T, F);
        const double gfac = pow(AIM_PI / sum_p, 1.5);
        const double prefC2 = gfac * (AIM_TWO_PI / theta);
        double m2t = 1.0;
        for (int32_t n = 0; n <= L_rc; ++n) {
            seed[n] = prefC2 * m2t * F[n];
            m2t *= (-2.0 * theta);
        }
        aim_4c_hermite_R_arb(L_rc, X, seed, hc->htab, RC);

        const double mult = (i == j) ? 0.5 : 1.0;
        if (do_c) {
            double vc = 0.0;
            for (size_t k1 = c1_b; k1 < c1_e; ++k1) {
                const int32_t t1 = hc->hc_nz[k1].t, u1 = hc->hc_nz[k1].u, v1 = hc->hc_nz[k1].v;
                double s2 = 0.0;
                for (size_t k2 = c2_b; k2 < c2_e; ++k2) {
                    const aim_4c_nz_h_entry *e2 = &hc->hc_nz_sgn[k2];
                    s2 += e2->val * RC[aim_tuv_idx(t1 + e2->t, u1 + e2->u, v1 + e2->v)];
                }
                vc += hc->hc_nz[k1].val * s2;
            }
            *acc_c += mult * vc;
        }
        if (do_g) {
            const aim_4c_nz_h_entry *g1[3] = {hc->hgx_nz, hc->hgy_nz, hc->hgz_nz};
            const aim_4c_nz_h_entry *g2[3] = {hc->hgx_sgn, hc->hgy_sgn, hc->hgz_sgn};
            double vg = 0.0;
            for (int32_t ax = 0; ax < 3; ++ax) {
                for (size_t k1 = g1_b; k1 < g1_e; ++k1) {
                    const double w1 = g1[ax][k1].val;
                    if (w1 == 0.0) continue;
                    const int32_t t1 = g1[ax][k1].t, u1 = g1[ax][k1].u, v1 = g1[ax][k1].v;
                    double s2 = 0.0;
                    for (size_t k2 = g2_b; k2 < g2_e; ++k2) {
                        const double w2 = g2[ax][k2].val;
                        if (w2 != 0.0) {
                            s2 += w2 * RC[aim_tuv_idx(t1 + g2[ax][k2].t, u1 + g2[ax][k2].u, v1 + g2[ax][k2].v)];
                        }
                    }
                    vg += w1 * s2;
                }
            }
            *acc_g -= mult * vg;

            if (do_b) {
                const double prefK2 = gfac * (-AIM_PI / (theta * theta));
                const double Km0 = -((2.0 * T + 1.0) * F[0] + exp(-T));
                seed[0] = prefK2 * Km0;
                double m2tk = -2.0 * theta;
                for (int32_t n = 1; n <= L_rk; ++n) {
                    seed[n] = prefK2 * m2tk * (F[n - 1] - F[n]);
                    m2tk *= (-2.0 * theta);
                }
                aim_4c_hermite_R_arb(L_rk, X, seed, hc->htab, RK);
                double vb = 0.0;
                for (size_t k1 = g1_b; k1 < g1_e; ++k1) {
                    const int32_t t1 = g1[0][k1].t, u1 = g1[0][k1].u, v1 = g1[0][k1].v;
                    const double a0 = g1[0][k1].val, a1 = g1[1][k1].val, a2 = g1[2][k1].val;
                    for (size_t k2 = g2_b; k2 < g2_e; ++k2) {
                        const int32_t tt = t1 + g2[0][k2].t;
                        const int32_t uu = u1 + g2[0][k2].u;
                        const int32_t vv = v1 + g2[0][k2].v;
                        const double b0 = g2[0][k2].val, b1 = g2[1][k2].val, b2 = g2[2][k2].val;
                        const double rxx = RK[aim_tuv_idx(tt + 2, uu, vv)];
                        const double rxy = RK[aim_tuv_idx(tt + 1, uu + 1, vv)];
                        const double rxz = RK[aim_tuv_idx(tt + 1, uu, vv + 1)];
                        const double ryy = RK[aim_tuv_idx(tt, uu + 2, vv)];
                        const double ryz = RK[aim_tuv_idx(tt, uu + 1, vv + 1)];
                        const double rzz = RK[aim_tuv_idx(tt, uu, vv + 2)];
                        vb += b0 * (a0 * rxx + a1 * rxy + a2 * rxz) +
                              b1 * (a0 * rxy + a1 * ryy + a2 * ryz) +
                              b2 * (a0 * rxz + a1 * ryz + a2 * rzz);
                    }
                }
                *acc_b += 0.5 * mult * vb;
            }
        }
    }
}

static void aim_4c_ref_hartree_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    const aim_4c_ref_hartree_ctx *hc = (const aim_4c_ref_hartree_ctx *)arg;
    const int32_t t_ok = (tid >= 0 && tid < hc->n_threads) ? tid : 0;
    const size_t n_sp = hc->eng->n_sp_pairs;
    const size_t nh = (size_t)hc->htab->nh;
    const size_t l_sz = (size_t)(hc->htab->max_L + 3);
    double *F = (double *)malloc(l_sz * sizeof(double));
    double *seed = (double *)malloc(l_sz * sizeof(double));
    double *RC = (double *)malloc(nh * sizeof(double));
    double *RK = hc->eng->need_breit ? (double *)malloc(nh * sizeof(double)) : NULL;
    if (!F || !seed || !RC || (hc->eng->need_breit && !RK)) {
        free(F); free(seed); free(RC); free(RK);
        return;
    }
    double ac = 0.0, ag = 0.0, ab = 0.0;
    for (aim_int item = begin; item < end; ++item) {
        const size_t i0 = (size_t)item;
        aim_4c_ref_hartree_row(hc, i0, F, seed, RC, RK, &ac, &ag, &ab);
        const size_t i1 = n_sp - 1u - i0;
        if (i1 != i0) aim_4c_ref_hartree_row(hc, i1, F, seed, RC, RK, &ac, &ag, &ab);
    }
    hc->thr_hc[t_ok] += ac;
    hc->thr_hg[t_ok] += ag;
    hc->thr_hb[t_ok] += ab;
    free(F); free(seed); free(RC); free(RK);
}

static int32_t aim_4c_mol_ref_2e_hartree_tables(
    const aim_ctx *ctx, const aim_4c_bie_engine *eng,
    const aim_4c_ref_herm_tab *htab,
    const size_t *sp_h_off,
    const double *h_coul_tab, const uint8_t *sp_has_hc,
    const double *h_jx_tab, const double *h_jy_tab, const double *h_jz_tab, const uint8_t *sp_has_hg,
    double *h_coul_out, double *h_gaunt_out, double *h_breit_out)
{
    *h_coul_out = 0.0;
    *h_gaunt_out = 0.0;
    *h_breit_out = 0.0;
    const size_t n_sp = eng->n_sp_pairs;
    if (n_sp == 0u) return AIM_OK;

    size_t *hc_off = (size_t *)calloc(n_sp + 1u, sizeof(size_t));
    size_t *hg_off = (size_t *)calloc(n_sp + 1u, sizeof(size_t));
    if (!hc_off || !hg_off) { free(hc_off); free(hg_off); return AIM_ERR_NOMEM; }

    for (size_t i = 0; i < n_sp; ++i) {
        const aim_4c_sp_pair *sp = &eng->sp_pairs[i];
        const size_t h_off = sp_h_off ? sp_h_off[i] : sp->h_off;
        const int has_hc = sp_has_hc ? (sp_has_hc[i] != 0u) : (sp->has_h_coul != 0u);
        const int has_hg = sp_has_hg ? (sp_has_hg[i] != 0u) : (sp->has_h_gaunt != 0u);
        size_t nc = 0, ng = 0;
        if (eng->need_coul && has_hc && h_coul_tab) {
            const double *hc = h_coul_tab + h_off;
            const int32_t n_tuv_c = aim_tuv_idx(sp->L_c + 1, 0, 0);
            for (int32_t tuv = 0; tuv < n_tuv_c; ++tuv) if (hc[tuv] != 0.0) ++nc;
        }
        if (eng->need_gaunt && has_hg && h_jx_tab && h_jy_tab && h_jz_tab) {
            const double *hx = h_jx_tab + h_off;
            const double *hy = h_jy_tab + h_off;
            const double *hz = h_jz_tab + h_off;
            const int32_t n_tuv_g = aim_tuv_idx(sp->L_ls + 1, 0, 0);
            for (int32_t tuv = 0; tuv < n_tuv_g; ++tuv) {
                if (hx[tuv] != 0.0 || hy[tuv] != 0.0 || hz[tuv] != 0.0) ++ng;
            }
        }
        hc_off[i + 1u] = hc_off[i] + nc;
        hg_off[i + 1u] = hg_off[i] + ng;
    }

    const size_t nnz_c = hc_off[n_sp], nnz_g = hg_off[n_sp];
    if (nnz_c == 0u && nnz_g == 0u) {
        free(hc_off); free(hg_off);
        return AIM_OK;
    }

    aim_4c_nz_h_entry *hc_nz = nnz_c > 0u ? (aim_4c_nz_h_entry *)malloc(nnz_c * sizeof(*hc_nz)) : NULL;
    aim_4c_nz_h_entry *hc_sgn = nnz_c > 0u ? (aim_4c_nz_h_entry *)malloc(nnz_c * sizeof(*hc_sgn)) : NULL;
    aim_4c_nz_h_entry *hgx_nz = nnz_g > 0u ? (aim_4c_nz_h_entry *)malloc(nnz_g * sizeof(*hgx_nz)) : NULL;
    aim_4c_nz_h_entry *hgy_nz = nnz_g > 0u ? (aim_4c_nz_h_entry *)malloc(nnz_g * sizeof(*hgy_nz)) : NULL;
    aim_4c_nz_h_entry *hgz_nz = nnz_g > 0u ? (aim_4c_nz_h_entry *)malloc(nnz_g * sizeof(*hgz_nz)) : NULL;
    aim_4c_nz_h_entry *hgx_sgn = nnz_g > 0u ? (aim_4c_nz_h_entry *)malloc(nnz_g * sizeof(*hgx_sgn)) : NULL;
    aim_4c_nz_h_entry *hgy_sgn = nnz_g > 0u ? (aim_4c_nz_h_entry *)malloc(nnz_g * sizeof(*hgy_sgn)) : NULL;
    aim_4c_nz_h_entry *hgz_sgn = nnz_g > 0u ? (aim_4c_nz_h_entry *)malloc(nnz_g * sizeof(*hgz_sgn)) : NULL;

    int32_t n_threads = aim_ctx_num_threads(ctx);
    if (n_threads < 1) n_threads = 1;
    double *thr_hc = (double *)calloc((size_t)n_threads, sizeof(double));
    double *thr_hg = (double *)calloc((size_t)n_threads, sizeof(double));
    double *thr_hb = (double *)calloc((size_t)n_threads, sizeof(double));

    if ((nnz_c > 0u && (!hc_nz || !hc_sgn)) ||
        (nnz_g > 0u && (!hgx_nz || !hgy_nz || !hgz_nz || !hgx_sgn || !hgy_sgn || !hgz_sgn)) ||
        !thr_hc || !thr_hg || !thr_hb) {
        free(hc_off); free(hg_off);
        free(hc_nz); free(hc_sgn);
        free(hgx_nz); free(hgy_nz); free(hgz_nz);
        free(hgx_sgn); free(hgy_sgn); free(hgz_sgn);
        free(thr_hc); free(thr_hg); free(thr_hb);
        return AIM_ERR_NOMEM;
    }

    size_t pc = 0, pg = 0;
    for (size_t i = 0; i < n_sp; ++i) {
        const aim_4c_sp_pair *sp = &eng->sp_pairs[i];
        const size_t h_off = sp_h_off ? sp_h_off[i] : sp->h_off;
        const int has_hc = sp_has_hc ? (sp_has_hc[i] != 0u) : (sp->has_h_coul != 0u);
        const int has_hg = sp_has_hg ? (sp_has_hg[i] != 0u) : (sp->has_h_gaunt != 0u);
        if (eng->need_coul && has_hc && h_coul_tab) {
            const double *hc = h_coul_tab + h_off;
            for (int32_t s = 0; s <= sp->L_c; ++s) {
                const double sgn = (s & 1) ? -1.0 : 1.0;
                for (int32_t t = s; t >= 0; --t) {
                    for (int32_t u = s - t; u >= 0; --u) {
                        const int32_t v = s - t - u;
                        const double w = hc[aim_tuv_idx(t, u, v)];
                        if (w != 0.0) {
                            hc_nz[pc] = (aim_4c_nz_h_entry){(uint8_t)t, (uint8_t)u, (uint8_t)v, w};
                            hc_sgn[pc] = (aim_4c_nz_h_entry){(uint8_t)t, (uint8_t)u, (uint8_t)v, sgn * w};
                            ++pc;
                        }
                    }
                }
            }
        }
        if (eng->need_gaunt && has_hg && h_jx_tab && h_jy_tab && h_jz_tab) {
            const double *hx = h_jx_tab + h_off;
            const double *hy = h_jy_tab + h_off;
            const double *hz = h_jz_tab + h_off;
            for (int32_t s = 0; s <= sp->L_ls; ++s) {
                const double sgn = (s & 1) ? -1.0 : 1.0;
                for (int32_t t = s; t >= 0; --t) {
                    for (int32_t u = s - t; u >= 0; --u) {
                        const int32_t v = s - t - u;
                        const int32_t id = aim_tuv_idx(t, u, v);
                        const double wx = hx[id], wy = hy[id], wz = hz[id];
                        if (wx != 0.0 || wy != 0.0 || wz != 0.0) {
                            hgx_nz[pg] = (aim_4c_nz_h_entry){(uint8_t)t, (uint8_t)u, (uint8_t)v, wx};
                            hgy_nz[pg] = (aim_4c_nz_h_entry){(uint8_t)t, (uint8_t)u, (uint8_t)v, wy};
                            hgz_nz[pg] = (aim_4c_nz_h_entry){(uint8_t)t, (uint8_t)u, (uint8_t)v, wz};
                            hgx_sgn[pg] = (aim_4c_nz_h_entry){(uint8_t)t, (uint8_t)u, (uint8_t)v, sgn * wx};
                            hgy_sgn[pg] = (aim_4c_nz_h_entry){(uint8_t)t, (uint8_t)u, (uint8_t)v, sgn * wy};
                            hgz_sgn[pg] = (aim_4c_nz_h_entry){(uint8_t)t, (uint8_t)u, (uint8_t)v, sgn * wz};
                            ++pg;
                        }
                    }
                }
            }
        }
    }

    aim_4c_ref_hartree_ctx hctx = {
        eng, htab, hc_off, hc_nz, hc_sgn, hg_off,
        hgx_nz, hgy_nz, hgz_nz, hgx_sgn, hgy_sgn, hgz_sgn,
        n_threads, thr_hc, thr_hg, thr_hb
    };
    const size_t n_pairs = (n_sp + 1u) / 2u;
    aim_parallel_for(ctx, (aim_int)n_pairs, aim_4c_ref_hartree_worker, &hctx);

    for (int32_t t = 0; t < n_threads; ++t) {
        *h_coul_out += thr_hc[t];
        *h_gaunt_out += thr_hg[t];
        *h_breit_out += thr_hb[t];
    }

    free(hc_off); free(hg_off);
    free(hc_nz); free(hc_sgn);
    free(hgx_nz); free(hgy_nz); free(hgz_nz);
    free(hgx_sgn); free(hgy_sgn); free(hgz_sgn);
    free(thr_hc); free(thr_hg); free(thr_hb);
    return AIM_OK;
}

static int32_t aim_4c_mol_ref_2e_hartree(
    const aim_ctx *ctx, const aim_4c_bie_engine *eng,
    const aim_4c_ref_herm_tab *htab,
    double *h_coul_out, double *h_gaunt_out, double *h_breit_out)
{
    return aim_4c_mol_ref_2e_hartree_tables(
        ctx, eng, htab, NULL,
        eng->h_coul_tab, NULL,
        eng->h_jx_tab, eng->h_jy_tab, eng->h_jz_tab, NULL,
        h_coul_out, h_gaunt_out, h_breit_out);
}

static int aim_4c_k2_mode_hits(
    int32_t nk, const int32_t *pair_idx,
    int32_t u, int32_t v, int32_t idx_out[2], double re_out[2], double im_out[2])
{
    static const double inv_sqrt2 = 0.70710678118654752440;
    if (u == v) {
        idx_out[0] = u;
        re_out[0] = 1.0;
        im_out[0] = 0.0;
        return 1;
    }
    if (u < v) {
        const int32_t pid = pair_idx[u * 32 + v];
        idx_out[0] = nk + 2 * pid;
        re_out[0] = inv_sqrt2;
        im_out[0] = 0.0;
        idx_out[1] = nk + 2 * pid + 1;
        re_out[1] = 0.0;
        im_out[1] = inv_sqrt2;
        return 2;
    }
    const int32_t pid = pair_idx[v * 32 + u];
    idx_out[0] = nk + 2 * pid;
    re_out[0] = inv_sqrt2;
    im_out[0] = 0.0;
    idx_out[1] = nk + 2 * pid + 1;
    re_out[1] = 0.0;
    im_out[1] = -inv_sqrt2;
    return 2;
}

/* Exact O(n_k^2 N_sp^2) Hermite Hartree-mode contraction of the active 2-RDM cumulant. */
static int32_t aim_4c_mol_ref_2e_k2_cumulant_modes(
    const aim_ctx *ctx, const aim_4c_bie_engine *eng,
    const aim_4c_ref_herm_tab *htab,
    double *cum_c_out, double *cum_g_out, double *cum_b_out)
{
    *cum_c_out = 0.0;
    *cum_g_out = 0.0;
    *cum_b_out = 0.0;
    const int32_t nk = eng->n_k2_act;
    if (nk <= 0 || eng->n_k2_nz == 0u || eng->n_k2_prims <= 0 || !eng->c_k2_pack || !eng->k2_nz)
        return AIM_OK;
    if (nk > 32) return AIM_ERR_UNSUPPORTED;
    const size_t n_sp = eng->n_sp_pairs;
    if (n_sp == 0u) return AIM_OK;

    static const double inv_sqrt2 = 0.70710678118654752440;
    const size_t m_dim = (size_t)nk * (size_t)nk;
    const size_t nk_sz = (size_t)nk;
    int32_t pair_idx[32 * 32];
    memset(pair_idx, 0, sizeof(pair_idx));
    int32_t pair_id = 0;
    for (int32_t u = 0; u < nk; ++u) {
        for (int32_t v = u + 1; v < nk; ++v) pair_idx[u * 32 + v] = pair_id++;
    }

    double *W = (double *)calloc(m_dim * m_dim, sizeof(double));
    double *evals = (double *)malloc(m_dim * sizeof(double));
    double *evecs = (double *)malloc(m_dim * m_dim * sizeof(double));
    if (!W || !evals || !evecs) {
        free(W); free(evals); free(evecs);
        return AIM_ERR_NOMEM;
    }

    for (size_t nz = 0; nz < eng->n_k2_nz; ++nz) {
        const aim_4c_k2_nz *knz = &eng->k2_nz[nz];
        int32_t a_idx[2], b_idx[2];
        double a_re[2], a_im[2], b_re[2], b_im[2];
        const int na = aim_4c_k2_mode_hits(nk, pair_idx, (int32_t)knz->u, (int32_t)knz->v, a_idx, a_re, a_im);
        const int nb = aim_4c_k2_mode_hits(nk, pair_idx, (int32_t)knz->x, (int32_t)knz->y, b_idx, b_re, b_im);
        for (int ia = 0; ia < na; ++ia) {
            for (int ib = 0; ib < nb; ++ib) {
                const double pr = a_re[ia] * b_re[ib] - a_im[ia] * b_im[ib];
                const double pi = a_re[ia] * b_im[ib] + a_im[ia] * b_re[ib];
                W[(size_t)a_idx[ia] * m_dim + (size_t)b_idx[ib]] += knz->lr * pr - knz->li * pi;
            }
        }
    }
    for (size_t a = 0; a < m_dim; ++a) {
        for (size_t b = a + 1u; b < m_dim; ++b) {
            const double sym = 0.5 * (W[a * m_dim + b] + W[b * m_dim + a]);
            W[a * m_dim + b] = sym;
            W[b * m_dim + a] = sym;
        }
    }

    int32_t rc = aim_dsyev((int32_t)m_dim, W, evals, evecs);
    free(W);
    if (rc != AIM_OK) { free(evals); free(evecs); return rc; }

    double w_max = 0.0;
    for (size_t m = 0; m < m_dim; ++m) {
        const double aw = fabs(evals[m]);
        if (aw > w_max) w_max = aw;
    }
    if (!(w_max > 0.0)) { free(evals); free(evecs); return AIM_OK; }

    size_t *sp_h_off = (size_t *)calloc(n_sp + 1u, sizeof(size_t));
    uint8_t *sp_has_hc = (uint8_t *)calloc(n_sp, sizeof(uint8_t));
    uint8_t *sp_has_hg = (uint8_t *)calloc(n_sp, sizeof(uint8_t));
    double *hr = (double *)calloc(m_dim, sizeof(double));
    double *hi = (double *)calloc(m_dim, sizeof(double));
    const size_t f_span = (size_t)eng->n_k2_prims * 2u * nk_sz;
    double *f_re = (double *)calloc(f_span, sizeof(double));
    double *f_im = (double *)calloc(f_span, sizeof(double));
    if (!sp_h_off || !sp_has_hc || !sp_has_hg || !hr || !hi || !f_re || !f_im) {
        free(evals); free(evecs); free(sp_h_off); free(sp_has_hc); free(sp_has_hg);
        free(hr); free(hi); free(f_re); free(f_im);
        return AIM_ERR_NOMEM;
    }
    for (size_t i = 0; i < n_sp; ++i) sp_h_off[i + 1u] = sp_h_off[i] + (size_t)eng->sp_pairs[i].n_tuv;
    const size_t total_h = sp_h_off[n_sp];
    double *h_c_buf = (eng->need_coul && total_h > 0u) ? (double *)calloc(total_h, sizeof(double)) : NULL;
    double *h_jx_buf = (eng->need_gaunt && total_h > 0u) ? (double *)calloc(total_h, sizeof(double)) : NULL;
    double *h_jy_buf = (eng->need_gaunt && total_h > 0u) ? (double *)calloc(total_h, sizeof(double)) : NULL;
    double *h_jz_buf = (eng->need_gaunt && total_h > 0u) ? (double *)calloc(total_h, sizeof(double)) : NULL;
    if ((eng->need_coul && total_h > 0u && !h_c_buf) ||
        (eng->need_gaunt && total_h > 0u && (!h_jx_buf || !h_jy_buf || !h_jz_buf))) {
        free(evals); free(evecs); free(sp_h_off); free(sp_has_hc); free(sp_has_hg);
        free(hr); free(hi); free(f_re); free(f_im);
        free(h_c_buf); free(h_jx_buf); free(h_jy_buf); free(h_jz_buf);
        return AIM_ERR_NOMEM;
    }

    const double w_cut = 1e-16 * w_max;
    for (size_t m = 0; m < m_dim; ++m) {
        const double wm = evals[m];
        if (fabs(wm) <= w_cut) continue;

        for (int32_t u = 0; u < nk; ++u) {
            hr[(size_t)u * nk_sz + (size_t)u] = evecs[(size_t)u * m_dim + m];
            hi[(size_t)u * nk_sz + (size_t)u] = 0.0;
            for (int32_t v = u + 1; v < nk; ++v) {
                const int32_t pid = pair_idx[u * 32 + v];
                const double qp = evecs[(size_t)(nk + 2 * pid) * m_dim + m] * inv_sqrt2;
                const double qm = evecs[(size_t)(nk + 2 * pid + 1) * m_dim + m] * inv_sqrt2;
                hr[(size_t)u * nk_sz + (size_t)v] = qp;
                hi[(size_t)u * nk_sz + (size_t)v] = -qm;
                hr[(size_t)v * nk_sz + (size_t)u] = qp;
                hi[(size_t)v * nk_sz + (size_t)u] = qm;
            }
        }

        for (int32_t kp = 0; kp < eng->n_k2_prims; ++kp) {
            const double *pack = eng->c_k2_pack + (size_t)kp * 4u * nk_sz;
            for (int32_t sp_c = 0; sp_c < 2; ++sp_c) {
                const double *cr = pack + (size_t)(sp_c * 2) * nk_sz;
                const double *ci = cr + nk_sz;
                double *fr = f_re + ((size_t)kp * 2u + (size_t)sp_c) * nk_sz;
                double *fi = f_im + ((size_t)kp * 2u + (size_t)sp_c) * nk_sz;
                for (int32_t v = 0; v < nk; ++v) {
                    double sr = 0.0, si = 0.0;
                    for (int32_t u = 0; u < nk; ++u) {
                        const double hru = hr[(size_t)u * nk_sz + (size_t)v];
                        const double hiu = hi[(size_t)u * nk_sz + (size_t)v];
                        sr += cr[u] * hru + ci[u] * hiu;
                        si += cr[u] * hiu - ci[u] * hru;
                    }
                    fr[v] = sr;
                    fi[v] = si;
                }
            }
        }

        if (h_c_buf) memset(h_c_buf, 0, total_h * sizeof(double));
        if (h_jx_buf) {
            memset(h_jx_buf, 0, total_h * sizeof(double));
            memset(h_jy_buf, 0, total_h * sizeof(double));
            memset(h_jz_buf, 0, total_h * sizeof(double));
        }
        memset(sp_has_hc, 0, n_sp);
        memset(sp_has_hg, 0, n_sp);

        for (size_t i = 0; i < n_sp; ++i) {
            const aim_4c_sp_pair *sp = &eng->sp_pairs[i];
            const size_t h_pos = sp_h_off[i];
            const int32_t n_tuv = sp->n_tuv;
            const size_t sx = aim_4c_bie_e1d_stride(sp->max_la[0], sp->max_lb[0]);
            const size_t sy = aim_4c_bie_e1d_stride(sp->max_la[1], sp->max_lb[1]);
            const double *ex_t = eng->e_tab + sp->e_off, *ey_t = ex_t + sx, *ez_t = ey_t + sy;
            const int32_t ntx = sp->max_la[0] + sp->max_lb[0] + 1;
            const int32_t nty = sp->max_la[1] + sp->max_lb[1] + 1;
            const int32_t ntz = sp->max_la[2] + sp->max_lb[2] + 1;
            const double sym_mult = sp->sym_mult;
            int any_k2_c = 0, any_k2_g = 0;

            for (uint32_t a = 0; a < sp->n_prim_pairs; ++a) {
                const aim_4c_prim_pair *pp = &eng->prim_pairs[sp->prim_pair_off + (size_t)a];
                if (!pp->is_k2) continue;
                const double *fr0 = f_re + ((size_t)pp->kap * 2u + 0u) * nk_sz;
                const double *fi0 = f_im + ((size_t)pp->kap * 2u + 0u) * nk_sz;
                const double *fr1 = f_re + ((size_t)pp->kap * 2u + 1u) * nk_sz;
                const double *fi1 = f_im + ((size_t)pp->kap * 2u + 1u) * nk_sz;
                const double *bpack = eng->c_k2_pack + (size_t)pp->kbp * 4u * nk_sz;
                const double *cr0 = bpack + 0u * nk_sz, *ci0 = bpack + 1u * nk_sz;
                const double *cr1 = bpack + 2u * nk_sz, *ci1 = bpack + 3u * nk_sz;

                double w_c = 0.0, w_jx = 0.0, w_jy = 0.0, w_jz = 0.0;
                if (!pp->is_ls) {
                    if (!eng->need_coul) continue;
                    for (int32_t q = 0; q < nk; ++q) {
                        w_c += (fr0[q] * cr0[q] - fi0[q] * ci0[q]) +
                               (fr1[q] * cr1[q] - fi1[q] * ci1[q]);
                    }
                    w_c *= sym_mult;
                    if (w_c == 0.0) continue;
                    any_k2_c = 1;
                } else {
                    if (!eng->need_gaunt) continue;
                    double g00_r = 0.0, g11_r = 0.0, g01_r = 0.0, g01_i = 0.0, g10_r = 0.0, g10_i = 0.0;
                    for (int32_t q = 0; q < nk; ++q) {
                        g00_r += fr0[q] * cr0[q] - fi0[q] * ci0[q];
                        g11_r += fr1[q] * cr1[q] - fi1[q] * ci1[q];
                        g01_r += fr0[q] * cr1[q] - fi0[q] * ci1[q];
                        g01_i += fr0[q] * ci1[q] + fi0[q] * cr1[q];
                        g10_r += fr1[q] * cr0[q] - fi1[q] * ci0[q];
                        g10_i += fr1[q] * ci0[q] + fi1[q] * cr0[q];
                    }
                    w_jx = sym_mult * (g01_r + g10_r);
                    w_jy = sym_mult * (g01_i - g10_i);
                    w_jz = sym_mult * (g00_r - g11_r);
                    if (w_jx == 0.0 && w_jy == 0.0 && w_jz == 0.0) continue;
                    any_k2_g = 1;
                }

                for (int32_t t = 0; t <= (int32_t)pp->lxa + (int32_t)pp->lxb; ++t) {
                    const double ex = aim_4c_bie_e1d(ex_t, sp->max_lb[0], ntx, pp->lxa, pp->lxb, t);
                    if (ex == 0.0) continue;
                    for (int32_t u = 0; u <= (int32_t)pp->lya + (int32_t)pp->lyb; ++u) {
                        const double exy = ex * aim_4c_bie_e1d(ey_t, sp->max_lb[1], nty, pp->lya, pp->lyb, u);
                        if (exy == 0.0) continue;
                        for (int32_t v = 0; v <= (int32_t)pp->lza + (int32_t)pp->lzb; ++v) {
                            const double e = exy * aim_4c_bie_e1d(ez_t, sp->max_lb[2], ntz, pp->lza, pp->lzb, v);
                            if (e == 0.0) continue;
                            const size_t hid = h_pos + (size_t)aim_tuv_idx(t, u, v);
                            if (!pp->is_ls) {
                                h_c_buf[hid] += w_c * e;
                            } else {
                                h_jx_buf[hid] += w_jx * e;
                                h_jy_buf[hid] += w_jy * e;
                                h_jz_buf[hid] += w_jz * e;
                            }
                        }
                    }
                }
            }
            if (any_k2_c && h_c_buf) {
                for (int32_t tuv = 0; tuv < n_tuv; ++tuv) {
                    if (h_c_buf[h_pos + (size_t)tuv] != 0.0) { sp_has_hc[i] = 1u; break; }
                }
            }
            if (any_k2_g && h_jx_buf) {
                for (int32_t tuv = 0; tuv < n_tuv; ++tuv) {
                    const size_t hid = h_pos + (size_t)tuv;
                    if (h_jx_buf[hid] != 0.0 || h_jy_buf[hid] != 0.0 || h_jz_buf[hid] != 0.0) {
                        sp_has_hg[i] = 1u;
                        break;
                    }
                }
            }
        }

        double mc = 0.0, mg = 0.0, mb = 0.0;
        rc = aim_4c_mol_ref_2e_hartree_tables(
            ctx, eng, htab, sp_h_off,
            h_c_buf, sp_has_hc,
            h_jx_buf, h_jy_buf, h_jz_buf, sp_has_hg,
            &mc, &mg, &mb);
        if (rc != AIM_OK) break;
        *cum_c_out += wm * mc;
        *cum_g_out += wm * mg;
        *cum_b_out += wm * mb;
    }

    free(evals); free(evecs); free(sp_h_off); free(sp_has_hc); free(sp_has_hg);
    free(hr); free(hi); free(f_re); free(f_im);
    free(h_c_buf); free(h_jx_buf); free(h_jy_buf); free(h_jz_buf);
    return rc;
}

typedef struct aim_4c_pp_nz_term {
    uint8_t t, u, v;
    double w;
    double w_sgn;
} aim_4c_pp_nz_term;

typedef struct aim_4c_ref_eri_ctx {
    const aim_4c_bie_engine *eng;
    const aim_4c_ref_herm_tab *htab;
    const double *P_re;
    const double *P_im;
    int32_t p_dim;
    const double *q_sp_c;
    const double *q_sp_ls;
    double p_bound;
    double screen_tol;
    const size_t *pp_term_off;
    const aim_4c_pp_nz_term *pp_terms;
    int32_t skip_k2;
    int32_t n_threads;
    double *thr_xc_c, *thr_xc_g, *thr_xc_b;
    size_t item_base; /* the work items of a call are item_base + [begin, end): the rounds of a contraction that reports progress */
} aim_4c_ref_eri_ctx;

static void aim_4c_eval_pp_eri(
    const aim_4c_pp_nz_term *t1, size_t n1,
    const aim_4c_pp_nz_term *t2, size_t n2,
    const double *RC, const double *RK, int need_breit,
    double *ic_out, double ik_out[3][3])
{
    double ic = 0.0;
    double k00 = 0.0, k01 = 0.0, k02 = 0.0, k11 = 0.0, k12 = 0.0, k22 = 0.0;
    for (size_t a = 0; a < n1; ++a) {
        const int32_t t_a = t1[a].t, u_a = t1[a].u, v_a = t1[a].v;
        const double w1 = t1[a].w;
        double s2_c = 0.0;
        double s00 = 0.0, s01 = 0.0, s02 = 0.0, s11 = 0.0, s12 = 0.0, s22 = 0.0;
        for (size_t b = 0; b < n2; ++b) {
            const int32_t tt = t_a + t2[b].t, uu = u_a + t2[b].u, vv = v_a + t2[b].v;
            const double w2 = t2[b].w_sgn;
            s2_c += w2 * RC[aim_tuv_idx(tt, uu, vv)];
            if (need_breit) {
                s00 += w2 * RK[aim_tuv_idx(tt + 2, uu, vv)];
                s01 += w2 * RK[aim_tuv_idx(tt + 1, uu + 1, vv)];
                s02 += w2 * RK[aim_tuv_idx(tt + 1, uu, vv + 1)];
                s11 += w2 * RK[aim_tuv_idx(tt, uu + 2, vv)];
                s12 += w2 * RK[aim_tuv_idx(tt, uu + 1, vv + 1)];
                s22 += w2 * RK[aim_tuv_idx(tt, uu, vv + 2)];
            }
        }
        ic += w1 * s2_c;
        if (need_breit) {
            k00 += w1 * s00; k01 += w1 * s01; k02 += w1 * s02;
            k11 += w1 * s11; k12 += w1 * s12; k22 += w1 * s22;
        }
    }
    *ic_out = ic;
    if (need_breit) {
        ik_out[0][0] = k00; ik_out[0][1] = k01; ik_out[0][2] = k02;
        ik_out[1][0] = k01; ik_out[1][1] = k11; ik_out[1][2] = k12;
        ik_out[2][0] = k02; ik_out[2][1] = k12; ik_out[2][2] = k22;
    }
}

static void aim_4c_ref_eri_accum_pair(
    const aim_4c_ref_eri_ctx *ec, size_t i,
    double *F, double *seed, double *RC, double *RK,
    double *acc_c, double *acc_g, double *acc_b)
{
    const aim_4c_bie_engine *eng = ec->eng;
    const aim_4c_sp_pair *sp1 = &eng->sp_pairs[i];
    const double p1 = sp1->p;
    const int sym1 = (sp1->sa < sp1->sb);
    const int have_k2 = !ec->skip_k2 && (eng->n_k2_act > 0 && eng->n_k2_nz > 0 && eng->c_k2_pack != NULL);
    const int32_t nk = eng->n_k2_act;

    for (size_t j = i; j < eng->n_sp_pairs; ++j) {
        const aim_4c_sp_pair *sp2 = &eng->sp_pairs[j];
        const int do_c = eng->need_coul && (sp1->has_ll || sp1->has_ss) && (sp2->has_ll || sp2->has_ss) &&
                         (ec->q_sp_c[i] * ec->q_sp_c[j] * ec->p_bound >= ec->screen_tol);
        const int do_ls = eng->need_gaunt && sp1->has_ls && sp2->has_ls &&
                          (ec->q_sp_ls[i] * ec->q_sp_ls[j] * ec->p_bound >= ec->screen_tol);
        if (!do_c && !do_ls) continue;

        const double p2 = sp2->p;
        const double sum_p = p1 + p2;
        const double theta = (p1 * p2) / sum_p;
        const double X[3] = {
            sp1->P[0] - sp2->P[0],
            sp1->P[1] - sp2->P[1],
            sp1->P[2] - sp2->P[2]
        };
        const double T = theta * (X[0] * X[0] + X[1] * X[1] + X[2] * X[2]);
        const int32_t L_c = do_c ? (sp1->L_c + sp2->L_c) : 0;
        const int32_t L_ls = do_ls ? (sp1->L_ls + sp2->L_ls) : 0;
        const int32_t L_rc = L_c > L_ls ? L_c : L_ls;
        const int32_t L_rk = (eng->need_breit && do_ls) ? (L_ls + 2) : 0;
        const int32_t L_boys = L_rk > L_rc ? L_rk : L_rc;

        aim_4c_boys_arb(L_boys, T, F);
        const double gfac = pow(AIM_PI / sum_p, 1.5);
        const double prefC2 = gfac * (AIM_TWO_PI / theta);
        double m2t = 1.0;
        for (int32_t n = 0; n <= L_rc; ++n) {
            seed[n] = prefC2 * m2t * F[n];
            m2t *= (-2.0 * theta);
        }
        aim_4c_hermite_R_arb(L_rc, X, seed, ec->htab, RC);
        if (eng->need_breit && do_ls) {
            const double prefK2 = gfac * (-AIM_PI / (theta * theta));
            const double Km0 = -((2.0 * T + 1.0) * F[0] + exp(-T));
            seed[0] = prefK2 * Km0;
            double m2tk = -2.0 * theta;
            for (int32_t n = 1; n <= L_rk; ++n) {
                seed[n] = prefK2 * m2tk * (F[n - 1] - F[n]);
                m2tk *= (-2.0 * theta);
            }
            aim_4c_hermite_R_arb(L_rk, X, seed, ec->htab, RK);
        }

        const int sym2 = (sp2->sa < sp2->sb);
        const double sym12 = (i == j) ? 1.0 : 2.0;

        for (uint32_t a1 = 0; a1 < sp1->n_prim_pairs; ++a1) {
            const size_t idx1 = sp1->prim_pair_off + (size_t)a1;
            const aim_4c_prim_pair *pp1 = &eng->prim_pairs[idx1];
            if ((pp1->is_ls && !do_ls) || (!pp1->is_ls && !do_c)) continue;
            const size_t tb1 = ec->pp_term_off[idx1], te1 = ec->pp_term_off[idx1 + 1u];
            if (tb1 >= te1) continue;

            for (uint32_t a2 = 0; a2 < sp2->n_prim_pairs; ++a2) {
                const size_t idx2 = sp2->prim_pair_off + (size_t)a2;
                const aim_4c_prim_pair *pp2 = &eng->prim_pairs[idx2];
                if (pp2->is_ls != pp1->is_ls) continue;
                const size_t tb2 = ec->pp_term_off[idx2], te2 = ec->pp_term_off[idx2 + 1u];
                if (tb2 >= te2) continue;

                double ic = 0.0;
                double ik[3][3] = {{0.0}};
                const int need_b_pp = eng->need_breit && pp1->is_ls;
                aim_4c_eval_pp_eri(ec->pp_terms + tb1, te1 - tb1,
                                     ec->pp_terms + tb2, te2 - tb2,
                                     RC, RK, need_b_pp, &ic, ik);

                const int32_t ord1[2][2] = {{pp1->mu, pp1->nu}, {pp1->nu, pp1->mu}};
                const int32_t o2[2][2] = {{pp2->mu, pp2->nu}, {pp2->nu, pp2->mu}};
                const int n_o1 = sym1 ? 2 : 1;
                const int n_o2 = sym2 ? 2 : 1;

                if (!pp1->is_ls) {
                    double wc_ex = 0.0;
                    for (int p1_i = 0; p1_i < n_o1; ++p1_i) {
                        const int32_t am1 = eng->prim_act_id[ord1[p1_i][0]];
                        const int32_t an1 = eng->prim_act_id[ord1[p1_i][1]];
                        for (int p2_i = 0; p2_i < n_o2; ++p2_i) {
                            const int32_t am2 = eng->prim_act_id[o2[p2_i][0]];
                            const int32_t an2 = eng->prim_act_id[o2[p2_i][1]];
                            for (int32_t s1 = 0; s1 < 2; ++s1) {
                                const size_t r1 = (size_t)(am1 * 2 + s1) * (size_t)ec->p_dim;
                                const size_t c1 = (size_t)(an1 * 2 + s1);
                                for (int32_t s2 = 0; s2 < 2; ++s2) {
                                    const size_t r2 = (size_t)(am2 * 2 + s2) * (size_t)ec->p_dim;
                                    const size_t c2 = (size_t)(an2 * 2 + s2);
                                    const double p1_re = ec->P_re[r1 + c2], p1_im = ec->P_im[r1 + c2];
                                    const double p2_re = ec->P_re[r2 + c1], p2_im = ec->P_im[r2 + c1];
                                    wc_ex += p1_re * p2_re - p1_im * p2_im;
                                }
                            }
                        }
                    }
                    *acc_c += -0.5 * sym12 * ic * wc_ex;
                    if (have_k2 && pp1->is_k2 && pp2->is_k2) {
                        double wk2 = 0.0;
                        for (int p1_i = 0; p1_i < n_o1; ++p1_i) {
                            const int32_t km1 = eng->prim_k2_id[ord1[p1_i][0]];
                            const int32_t kn1 = eng->prim_k2_id[ord1[p1_i][1]];
                            const double *cm1 = eng->c_k2_pack + (size_t)km1 * 4u * (size_t)nk;
                            const double *cn1 = eng->c_k2_pack + (size_t)kn1 * 4u * (size_t)nk;
                            for (int p2_i = 0; p2_i < n_o2; ++p2_i) {
                                const int32_t km2 = eng->prim_k2_id[o2[p2_i][0]];
                                const int32_t kn2 = eng->prim_k2_id[o2[p2_i][1]];
                                const double *cm2 = eng->c_k2_pack + (size_t)km2 * 4u * (size_t)nk;
                                const double *cn2 = eng->c_k2_pack + (size_t)kn2 * 4u * (size_t)nk;
                                for (size_t nz = 0; nz < eng->n_k2_nz; ++nz) {
                                    const aim_4c_k2_nz *knz = &eng->k2_nz[nz];
                                    double a1r = 0.0, a1i = 0.0, a2r = 0.0, a2i = 0.0;
                                    for (int32_t s = 0; s < 2; ++s) {
                                        const double umr = cm1[(size_t)(s * 2) * (size_t)nk + knz->u];
                                        const double umi = cm1[(size_t)(s * 2 + 1) * (size_t)nk + knz->u];
                                        const double vnr = cn1[(size_t)(s * 2) * (size_t)nk + knz->v];
                                        const double vni = cn1[(size_t)(s * 2 + 1) * (size_t)nk + knz->v];
                                        a1r += umr * vnr + umi * vni;
                                        a1i += umr * vni - umi * vnr;
                                        const double xmr = cm2[(size_t)(s * 2) * (size_t)nk + knz->x];
                                        const double xmi = cm2[(size_t)(s * 2 + 1) * (size_t)nk + knz->x];
                                        const double ynr = cn2[(size_t)(s * 2) * (size_t)nk + knz->y];
                                        const double yni = cn2[(size_t)(s * 2 + 1) * (size_t)nk + knz->y];
                                        a2r += xmr * ynr + xmi * yni;
                                        a2i += xmr * yni - xmi * ynr;
                                    }
                                    const double p12r = a1r * a2r - a1i * a2i;
                                    const double p12i = a1r * a2i + a1i * a2r;
                                    wk2 += knz->lr * p12r - knz->li * p12i;
                                }
                            }
                        }
                        *acc_c += 0.5 * sym12 * ic * wk2;
                    }
                } else {
                    double tr_m_diag = 0.0;
                    double tr_m_ik = 0.0;
                    for (int p1_i = 0; p1_i < n_o1; ++p1_i) {
                        const int32_t am1 = eng->prim_act_id[ord1[p1_i][0]];
                        const int32_t an1 = eng->prim_act_id[ord1[p1_i][1]];
                        for (int p2_i = 0; p2_i < n_o2; ++p2_i) {
                            const int32_t am2 = eng->prim_act_id[o2[p2_i][0]];
                            const int32_t an2 = eng->prim_act_id[o2[p2_i][1]];
                            double Ar[2][2], Ai[2][2], Br[2][2], Bi[2][2];
                            for (int32_t r = 0; r < 2; ++r) {
                                for (int32_t c = 0; c < 2; ++c) {
                                    const size_t ia = (size_t)(am1 * 2 + r) * (size_t)ec->p_dim + (size_t)(an2 * 2 + c);
                                    const size_t ib = (size_t)(am2 * 2 + r) * (size_t)ec->p_dim + (size_t)(an1 * 2 + c);
                                    Ar[r][c] = ec->P_re[ia]; Ai[r][c] = ec->P_im[ia];
                                    Br[r][c] = ec->P_re[ib]; Bi[r][c] = ec->P_im[ib];
                                }
                            }
                            for (int32_t j_op = 0; j_op < 3; ++j_op) {
                                double SBr[2][2], SBi[2][2];
                                if (j_op == 0) {
                                    for (int c = 0; c < 2; ++c) {
                                        SBr[0][c] = Br[1][c]; SBi[0][c] = Bi[1][c];
                                        SBr[1][c] = Br[0][c]; SBi[1][c] = Bi[0][c];
                                    }
                                } else if (j_op == 1) {
                                    for (int c = 0; c < 2; ++c) {
                                        SBr[0][c] = -Bi[1][c]; SBi[0][c] =  Br[1][c];
                                        SBr[1][c] =  Bi[0][c]; SBi[1][c] = -Br[0][c];
                                    }
                                } else {
                                    for (int c = 0; c < 2; ++c) {
                                        SBr[0][c] =  Br[0][c]; SBi[0][c] =  Bi[0][c];
                                        SBr[1][c] = -Br[1][c]; SBi[1][c] = -Bi[1][c];
                                    }
                                }
                                double Cr[2][2] = {{0.0}}, Ci[2][2] = {{0.0}};
                                for (int r = 0; r < 2; ++r) {
                                    for (int c = 0; c < 2; ++c) {
                                        for (int m = 0; m < 2; ++m) {
                                            Cr[r][c] += Ar[r][m] * SBr[m][c] - Ai[r][m] * SBi[m][c];
                                            Ci[r][c] += Ar[r][m] * SBi[m][c] + Ai[r][m] * SBr[m][c];
                                        }
                                    }
                                }
                                const double m0j = Cr[0][1] + Cr[1][0];
                                const double m1j = Ci[0][1] - Ci[1][0];
                                const double m2j = Cr[0][0] - Cr[1][1];
                                if (j_op == 0) tr_m_diag += m0j;
                                else if (j_op == 1) tr_m_diag += m1j;
                                else tr_m_diag += m2j;
                                if (need_b_pp) {
                                    tr_m_ik += m0j * ik[0][j_op] + m1j * ik[1][j_op] + m2j * ik[2][j_op];
                                }
                            }
                        }
                    }
                    *acc_g += 0.5 * sym12 * ic * tr_m_diag;
                    if (need_b_pp) *acc_b += -0.25 * sym12 * tr_m_ik;

                    if (have_k2 && pp1->is_k2 && pp2->is_k2) {
                        double wk2_g = 0.0, wk2_b = 0.0;
                        for (int p1_i = 0; p1_i < n_o1; ++p1_i) {
                            const int32_t km1 = eng->prim_k2_id[ord1[p1_i][0]];
                            const int32_t kn1 = eng->prim_k2_id[ord1[p1_i][1]];
                            const double *cm1 = eng->c_k2_pack + (size_t)km1 * 4u * (size_t)nk;
                            const double *cn1 = eng->c_k2_pack + (size_t)kn1 * 4u * (size_t)nk;
                            for (int p2_i = 0; p2_i < n_o2; ++p2_i) {
                                const int32_t km2 = eng->prim_k2_id[o2[p2_i][0]];
                                const int32_t kn2 = eng->prim_k2_id[o2[p2_i][1]];
                                const double *cm2 = eng->c_k2_pack + (size_t)km2 * 4u * (size_t)nk;
                                const double *cn2 = eng->c_k2_pack + (size_t)kn2 * 4u * (size_t)nk;
                                for (size_t nz = 0; nz < eng->n_k2_nz; ++nz) {
                                    const aim_4c_k2_nz *knz = &eng->k2_nz[nz];
                                    const double c1r[2] = {cm1[knz->u], cm1[2 * nk + knz->u]};
                                    const double c1i[2] = {cm1[nk + knz->u], cm1[3 * nk + knz->u]};
                                    const double d1r[2] = {cn1[knz->v], cn1[2 * nk + knz->v]};
                                    const double d1i[2] = {cn1[nk + knz->v], cn1[3 * nk + knz->v]};
                                    const double c2r[2] = {cm2[knz->x], cm2[2 * nk + knz->x]};
                                    const double c2i[2] = {cm2[nk + knz->x], cm2[3 * nk + knz->x]};
                                    const double d2r[2] = {cn2[knz->y], cn2[2 * nk + knz->y]};
                                    const double d2i[2] = {cn2[nk + knz->y], cn2[3 * nk + knz->y]};
                                    double s1r[3], s1i[3], s2r[3], s2i[3];
                                    const double p1_01r = c1r[0]*d1r[1]+c1i[0]*d1i[1], p1_01i = c1r[0]*d1i[1]-c1i[0]*d1r[1];
                                    const double p1_10r = c1r[1]*d1r[0]+c1i[1]*d1i[0], p1_10i = c1r[1]*d1i[0]-c1i[1]*d1r[0];
                                    const double p1_00r = c1r[0]*d1r[0]+c1i[0]*d1i[0], p1_00i = c1r[0]*d1i[0]-c1i[0]*d1r[0];
                                    const double p1_11r = c1r[1]*d1r[1]+c1i[1]*d1i[1], p1_11i = c1r[1]*d1i[1]-c1i[1]*d1r[1];
                                    s1r[0] = p1_01r + p1_10r; s1i[0] = p1_01i + p1_10i;
                                    s1r[1] = p1_01i - p1_10i; s1i[1] = -p1_01r + p1_10r;
                                    s1r[2] = p1_00r - p1_11r; s1i[2] = p1_00i - p1_11i;

                                    const double p2_01r = c2r[0]*d2r[1]+c2i[0]*d2i[1], p2_01i = c2r[0]*d2i[1]-c2i[0]*d2r[1];
                                    const double p2_10r = c2r[1]*d2r[0]+c2i[1]*d2i[0], p2_10i = c2r[1]*d2i[0]-c2i[1]*d2r[0];
                                    const double p2_00r = c2r[0]*d2r[0]+c2i[0]*d2i[0], p2_00i = c2r[0]*d2i[0]-c2i[0]*d2r[0];
                                    const double p2_11r = c2r[1]*d2r[1]+c2i[1]*d2i[1], p2_11i = c2r[1]*d2i[1]-c2i[1]*d2r[1];
                                    s2r[0] = p2_01r + p2_10r; s2i[0] = p2_01i + p2_10i;
                                    s2r[1] = p2_01i - p2_10i; s2i[1] = -p2_01r + p2_10r;
                                    s2r[2] = p2_00r - p2_11r; s2i[2] = p2_00i - p2_11i;

                                    for (int a = 0; a < 3; ++a) {
                                        const double gpr = s1r[a]*s2r[a] - s1i[a]*s2i[a];
                                        const double gpi = s1r[a]*s2i[a] + s1i[a]*s2r[a];
                                        wk2_g += knz->lr * gpr - knz->li * gpi;
                                        if (need_b_pp) {
                                            for (int b = 0; b < 3; ++b) {
                                                const double bpr = s1r[a]*s2r[b] - s1i[a]*s2i[b];
                                                const double bpi = s1r[a]*s2i[b] + s1i[a]*s2r[b];
                                                wk2_b += ik[a][b] * (knz->lr * bpr - knz->li * bpi);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        *acc_g += -0.5 * sym12 * ic * wk2_g;
                        if (need_b_pp) *acc_b += 0.25 * sym12 * wk2_b;
                    }
                }
            }
        }
    }
}

static void aim_4c_ref_eri_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    const aim_4c_ref_eri_ctx *ec = (const aim_4c_ref_eri_ctx *)arg;
    const int32_t t_ok = (tid >= 0 && tid < ec->n_threads) ? tid : 0;
    const size_t n_sp = ec->eng->n_sp_pairs;
    const size_t nh = (size_t)ec->htab->nh;
    const size_t l_sz = (size_t)(ec->htab->max_L + 3);
    double *F = (double *)malloc(l_sz * sizeof(double));
    double *seed = (double *)malloc(l_sz * sizeof(double));
    double *RC = (double *)malloc(nh * sizeof(double));
    double *RK = ec->eng->need_breit ? (double *)malloc(nh * sizeof(double)) : NULL;
    if (!F || !seed || !RC || (ec->eng->need_breit && !RK)) {
        free(F); free(seed); free(RC); free(RK);
        return;
    }
    double ac = 0.0, ag = 0.0, ab = 0.0;
    for (aim_int item = begin; item < end; ++item) {
        const size_t i0 = (size_t)item + ec->item_base;
        aim_4c_ref_eri_accum_pair(ec, i0, F, seed, RC, RK, &ac, &ag, &ab);
        const size_t i1 = n_sp - 1u - i0;
        if (i1 != i0) aim_4c_ref_eri_accum_pair(ec, i1, F, seed, RC, RK, &ac, &ag, &ab);
    }
    ec->thr_xc_c[t_ok] += ac;
    ec->thr_xc_g[t_ok] += ag;
    ec->thr_xc_b[t_ok] += ab;
    free(F); free(seed); free(RC); free(RK);
}

typedef struct aim_4c_rad_probe_ctx {
    double        z_max;
    int32_t       n_alpha;
    const double *alphas;
} aim_4c_rad_probe_ctx;

static int aim_4c_double_asc_cmp(const void *a, const void *b)
{
    const double da = *(const double *)a;
    const double db = *(const double *)b;
    return (da > db) - (da < db);
}

static int32_t aim_4c_rad_probe(double r, double *f_out, void *user)
{
    const aim_4c_rad_probe_ctx *pc = (const aim_4c_rad_probe_ctx *)user;
    const double z_max = pc->z_max;
    const double r_mk = 5.0;
    f_out[0] = (z_max * z_max * z_max) * exp(-2.0 * z_max * r)
             + exp(-1.5 * r / r_mk) + 10.0 * exp(-r);
    if (pc->n_alpha > 0 && pc->alphas) {
        const double r2 = r * r;
        double sum_all = 0.0;
        double sum_core = 0.0;
        const int32_t core_beg = (pc->n_alpha >= 2) ? (pc->n_alpha - 2) : 0;
        for (int32_t i = 0; i < pc->n_alpha; ++i) {
            const double aa = 2.0 * pc->alphas[i];
            const double u = aa * r2;
            if (u >= 700.0) continue;
            const double s32 = aa * sqrt(aa);
            const double term = (s32 + (aa * aa) * r + (s32 * aa) * r2) * exp(-u);
            sum_all += term;
            if (i >= core_beg) sum_core += term;
        }
        f_out[1] = sum_all;
        f_out[2] = sum_core;
    }
    return AIM_OK;
}

static int32_t aim_4c_mol_ref_2e_becke_xc(
    const aim_ctx *ctx, const aim_wfx_4c_density *d,
    const aim_4c_bie_engine *eng, double h_coul_exact, double pop_tol,
    double *xc_coul_out, double *xc_gaunt_out, double *xc_breit_out)
{
    static const double bragg_bohr[131] = {
        3.78, 0.66, 2.65, 2.74, 1.98, 1.61, 1.32, 1.23, 1.13, 0.94,
        2.83, 3.40, 2.83, 2.36, 2.08, 1.89, 1.89, 1.89, 3.40, 4.16,
        3.40, 3.02, 2.65, 2.55, 2.65, 2.65, 2.65, 2.55, 2.55, 2.55,
        2.55, 2.46, 2.36, 2.17, 2.17, 2.17, 3.59, 4.44, 3.78, 3.40,
        2.93, 2.74, 2.74, 2.55, 2.46, 2.55, 2.65, 3.02, 2.93, 2.93,
        2.74, 2.74, 2.74, 2.65, 2.65, 4.06, 4.91, 4.06, 3.69, 3.50,
        3.50, 3.50, 3.50, 3.50, 3.50, 3.40, 3.31, 3.31, 3.31, 3.31,
        3.31, 3.31, 3.31, 2.93, 2.74, 2.55, 2.55, 2.55, 2.55, 2.55,
        2.55, 2.83, 3.59, 3.02, 3.59, 3.02, 2.83, 3.78, 4.06, 4.06,
        3.69, 3.40, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31,
        3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31,
        3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31,
        3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31, 3.31
    };
    const int32_t na = d->n_atoms;
    if (na <= 0 || (size_t)na > SIZE_MAX / sizeof(double) / (size_t)na) return AIM_ERR_RANGE;
    double *rab = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
    double *aab = (double *)calloc((size_t)na * (size_t)na, sizeof(double));
    double *dist = (double *)malloc((size_t)na * sizeof(double));
    double *P_w = (double *)malloc((size_t)na * sizeof(double));
    if (!rab || !aab || !dist || !P_w) {
        free(rab); free(aab); free(dist); free(P_w);
        return AIM_ERR_NOMEM;
    }
    double z_max = 1.0;
    for (int32_t i = 0; i < na; ++i) {
        if (d->atomic_Z[i] > z_max) z_max = d->atomic_Z[i];
        int zi = (int)llround(d->atomic_Z[i]);
        double ri = bragg_bohr[(zi >= 0 && zi <= 130) ? zi : 0];
        for (int32_t j = 0; j < na; ++j) {
            if (i == j) continue;
            int zj = (int)llround(d->atomic_Z[j]);
            double rj = bragg_bohr[(zj >= 0 && zj <= 130) ? zj : 0];
            double dx = d->atom_xyz[3 * i + 0] - d->atom_xyz[3 * j + 0];
            double dy = d->atom_xyz[3 * i + 1] - d->atom_xyz[3 * j + 1];
            double dz = d->atom_xyz[3 * i + 2] - d->atom_xyz[3 * j + 2];
            rab[(size_t)i * (size_t)na + (size_t)j] = sqrt(dx * dx + dy * dy + dz * dz);
            double chi = (ri > 0.0 && rj > 0.0) ? (ri / rj) : 1.0;
            double uij = (chi - 1.0) / (chi + 1.0);
            double a = uij / (uij * uij - 1.0);
            if (a > 0.5) a = 0.5;
            if (a < -0.5) a = -0.5;
            aab[(size_t)i * (size_t)na + (size_t)j] = a;
        }
    }

    aim_4c_bie_engine eng_ref = *eng;
    eng_ref.need_aom = 0;

    int32_t n_threads = aim_ctx_num_threads(ctx);
    if (n_threads < 1) n_threads = 1;
    aim_4c_atom_bie *thread_acc = (aim_4c_atom_bie *)calloc((size_t)n_threads, sizeof(aim_4c_atom_bie));
    if (!thread_acc) {
        free(rab); free(aab); free(dist); free(P_w);
        return AIM_ERR_NOMEM;
    }

    aim_sym_group sym_grp;
    aim_sym_orbits sym_orb;
    memset(&sym_grp, 0, sizeof(sym_grp));
    memset(&sym_orb, 0, sizeof(sym_orb));
    int has_sym = (aim_sym_get_4c(ctx, d, &sym_grp) == AIM_OK &&
                   sym_grp.n_ops > 1 &&
                   aim_sym_build_orbits(&sym_grp, na, d->atom_xyz, 0.0, &sym_orb) == AIM_OK &&
                   sym_orb.n_orbits > 0);
    const int32_t n_orb = has_sym ? sym_orb.n_orbits : na;
    aim_sym_site_wedge *wedges = has_sym ? (aim_sym_site_wedge *)calloc((size_t)n_orb, sizeof(*wedges)) : NULL;
    uint8_t *has_wedge = has_sym ? (uint8_t *)calloc((size_t)n_orb, sizeof(*has_wedge)) : NULL;
    int32_t *orb_n_ang = (int32_t *)calloc((size_t)n_orb, sizeof(int32_t));
    double **orb_d3 = (double **)calloc((size_t)n_orb, sizeof(double *));
    double **orb_w = (double **)calloc((size_t)n_orb, sizeof(double *));
    if ((has_sym && (!wedges || !has_wedge)) || !orb_n_ang || !orb_d3 || !orb_w) {
        if (wedges) {
            for (int32_t i = 0; i < n_orb; ++i) aim_sym_site_wedge_free(&wedges[i]);
        }
        free(wedges); free(has_wedge); free(orb_n_ang); free(orb_d3); free(orb_w);
        aim_sym_orbits_free(&sym_orb); aim_sym_group_free(&sym_grp);
        free(thread_acc); free(rab); free(aab); free(dist); free(P_w);
        return AIM_ERR_NOMEM;
    }
    if (has_sym) {
        for (int32_t iorb = 0; iorb < n_orb; ++iorb) {
            int32_t a = sym_orb.rep_sites[iorb];
            if (aim_sym_build_site_wedge(&sym_grp, a, &d->atom_xyz[3 * a], &wedges[iorb]) == AIM_OK) {
                has_wedge[iorb] = 1u;
            }
        }
    }

    double *probe_alphas = NULL;
    int32_t n_probe_alphas = 0;
    if (eng->n_shells > 0 && d->terms) {
        probe_alphas = (double *)malloc((size_t)eng->n_shells * sizeof(double));
        if (!probe_alphas) {
            if (wedges) {
                for (int32_t i = 0; i < n_orb; ++i) aim_sym_site_wedge_free(&wedges[i]);
            }
            free(wedges); free(has_wedge); free(orb_n_ang); free(orb_d3); free(orb_w);
            aim_sym_orbits_free(&sym_orb); aim_sym_group_free(&sym_grp);
            free(thread_acc); free(rab); free(aab); free(dist); free(P_w);
            return AIM_ERR_NOMEM;
        }
        int32_t raw_cnt = 0;
        for (int32_t sh = 0; sh < eng->n_shells; ++sh) {
            if (eng->sh_act_off[sh] >= eng->sh_act_off[sh + 1]) continue;
            const int32_t mu = eng->sh_act_prims[eng->sh_act_off[sh]];
            const double alpha = d->terms[mu].alpha;
            if (isfinite(alpha) && alpha > 0.0) probe_alphas[raw_cnt++] = alpha;
        }
        if (raw_cnt > 1) qsort(probe_alphas, (size_t)raw_cnt, sizeof(double), aim_4c_double_asc_cmp);
        for (int32_t i = 0; i < raw_cnt; ++i) {
            if (n_probe_alphas == 0 ||
                fabs(probe_alphas[i] - probe_alphas[n_probe_alphas - 1]) > 1e-6 * probe_alphas[n_probe_alphas - 1]) {
                probe_alphas[n_probe_alphas++] = probe_alphas[i];
            }
        }
    }
    aim_4c_rad_probe_ctx rprobe = {z_max, n_probe_alphas, probe_alphas};
    const int32_t n_rad_probe = (n_probe_alphas > 0) ? 3 : 1;

    const int32_t max_leb = aim_quad_ctx_max_lebedev(ctx);
    const int32_t max_rad_pan = aim_quad_ctx_max_radial_panels(ctx);
    int32_t leb_n = (max_leb > 0 && max_leb < 110) ? max_leb : 110;
    double prev_c = 0.0, prev_g = 0.0, prev_b = 0.0;
    double best_c = 0.0, best_g = 0.0, best_b = 0.0;
    int converged = 0;
    int32_t rc = AIM_OK;

    for (int level = 0; level < 6; ++level) {
        const double rad_tol = fmax(1e-8, pow(10.0, -(4 + level)));
        const aim_quad_1d_opts rad_opts = {rad_tol, rad_tol, max_rad_pan, 16, 0, 0, NULL};
        int32_t n_r = 0;
        double *rad_r = NULL, *rad_w = NULL;
        rc = aim_quad_build_becke_rad_rule(
            ctx, AIM_QUAD_RAD_MK, 5.0, 100.0, n_rad_probe, aim_4c_rad_probe, &rprobe,
            &rad_opts, &n_r, &rad_r, &rad_w, NULL);
        if (rc != AIM_OK || n_r <= 0) {
            free(rad_r); free(rad_w);
            if (rc == AIM_OK) rc = AIM_ERR_CONVERGE;
            break;
        }

        size_t n_ang_sum = 0u;
        for (int32_t iorb = 0; iorb < n_orb; ++iorb) {
            rc = aim_quad_s2_rule(
                (has_sym && has_wedge[iorb]) ? &wedges[iorb] : NULL,
                leb_n, 1, &orb_n_ang[iorb], &orb_d3[iorb], &orb_w[iorb]);
            if (rc != AIM_OK) break;
            if (n_ang_sum > SIZE_MAX - (size_t)orb_n_ang[iorb]) { rc = AIM_ERR_RANGE; break; }
            n_ang_sum += (size_t)orb_n_ang[iorb];
        }
        size_t n_tot = 0u;
        if (rc == AIM_OK) {
            if (n_ang_sum > SIZE_MAX / (size_t)n_r ||
                (size_t)n_r * n_ang_sum > SIZE_MAX / (3u * sizeof(double))) {
                rc = AIM_ERR_RANGE;
            } else {
                n_tot = (size_t)n_r * n_ang_sum;
            }
        }
        double *xyz = (rc == AIM_OK) ? (double *)malloc(n_tot * 3u * sizeof(double)) : NULL;
        double *wts = (rc == AIM_OK) ? (double *)malloc(n_tot * sizeof(double)) : NULL;
        if (rc == AIM_OK && (!xyz || !wts)) rc = AIM_ERR_NOMEM;
        if (rc != AIM_OK) {
            free(xyz); free(wts); free(rad_r); free(rad_w);
            for (int32_t iorb = 0; iorb < n_orb; ++iorb) {
                free(orb_d3[iorb]); free(orb_w[iorb]);
                orb_d3[iorb] = NULL; orb_w[iorb] = NULL; orb_n_ang[iorb] = 0;
            }
            break;
        }

        size_t pos = 0;
        for (int32_t iorb = 0; iorb < n_orb; ++iorb) {
            const int32_t a = has_sym ? sym_orb.rep_sites[iorb] : iorb;
            const double orb_mult = has_sym ? (double)sym_orb.orbit_mult[iorb] : 1.0;
            const double *Ac = &d->atom_xyz[3 * a];
            const int32_t n_ang = orb_n_ang[iorb];
            const double *ang_d3 = orb_d3[iorb];
            const double *ang_w = orb_w[iorb];
            for (int32_t ir = 0; ir < n_r; ++ir) {
                const double r = rad_r[ir];
                const double wr_shell = rad_w[ir] * orb_mult;
                for (int32_t ia = 0; ia < n_ang; ++ia) {
                    const double *u = ang_d3 + 3 * ia;
                    const double pt[3] = {
                        Ac[0] + r * u[0],
                        Ac[1] + r * u[1],
                        Ac[2] + r * u[2]
                    };
                    double wb = 1.0;
                    if (na > 1) {
                        for (int32_t b = 0; b < na; ++b) {
                            const double dx = pt[0] - d->atom_xyz[3 * b + 0];
                            const double dy = pt[1] - d->atom_xyz[3 * b + 1];
                            const double dz = pt[2] - d->atom_xyz[3 * b + 2];
                            dist[b] = sqrt(dx * dx + dy * dy + dz * dz);
                            P_w[b] = 1.0;
                        }
                        for (int32_t i = 0; i < na; ++i) {
                            for (int32_t j = i + 1; j < na; ++j) {
                                const double mu = (dist[i] - dist[j]) / rab[(size_t)i * (size_t)na + (size_t)j];
                                const double nu = mu + aab[(size_t)i * (size_t)na + (size_t)j] * (1.0 - mu * mu);
                                double f1 = 1.5 * nu - 0.5 * nu * nu * nu;
                                double f2 = 1.5 * f1 - 0.5 * f1 * f1 * f1;
                                double f3 = 1.5 * f2 - 0.5 * f2 * f2 * f2;
                                const double s = 0.5 * (1.0 - f3);
                                P_w[i] *= s;
                                P_w[j] *= 1.0 - s;
                            }
                        }
                        double sum_pw = 0.0;
                        for (int32_t b = 0; b < na; ++b) sum_pw += P_w[b];
                        wb = (sum_pw > 0.0) ? (P_w[a] / sum_pw) : 0.0;
                    }
                    if (wb > 1e-18) {
                        xyz[3u * pos + 0u] = pt[0];
                        xyz[3u * pos + 1u] = pt[1];
                        xyz[3u * pos + 2u] = pt[2];
                        wts[pos] = wr_shell * ang_w[ia] * wb;
                        ++pos;
                    }
                }
            }
        }
        free(rad_r); free(rad_w);
        for (int32_t iorb = 0; iorb < n_orb; ++iorb) {
            free(orb_d3[iorb]); free(orb_w[iorb]);
            orb_d3[iorb] = NULL; orb_w[iorb] = NULL; orb_n_ang[iorb] = 0;
        }

        memset(thread_acc, 0, (size_t)n_threads * sizeof(aim_4c_atom_bie));
        aim_4c_bie_worker_ctx wctx;
        memset(&wctx, 0, sizeof(wctx));
        wctx.eng = &eng_ref;
        wctx.target_basin = -1;
        wctx.target_atom = -1;
        wctx.n_pts = (aim_int)pos;
        wctx.xyz = xyz;
        wctx.wts = wts;
        wctx.pop_tol = pop_tol;
        wctx.n_threads = n_threads;
        wctx.thread_acc = thread_acc;
        if (pos > 0u) aim_parallel_for(ctx, (aim_int)pos, aim_4c_bie_worker, &wctx);

        double gh = 0.0, gc = 0.0, gg = 0.0, gb = 0.0;
        for (int32_t t = 0; t < n_threads; ++t) {
            gh += thread_acc[t].V_ee_coulomb_hartree;
            gc += thread_acc[t].V_ee_coulomb_xc;
            gg += thread_acc[t].V_ee_gaunt_xc;
            gb += thread_acc[t].V_ee_breit_retard_xc;
        }
        free(xyz); free(wts);
        best_c = gc; best_g = gg; best_b = gb;

        if (level > 0) {
            const double dh = fabs(gh - h_coul_exact);
            const double dc = fabs(gc - prev_c);
            const double dg = fabs(gg - prev_g);
            const double db = fabs(gb - prev_b);
            const double target_h = fmax(1e-4, 2.0 * pop_tol * fmax(1.0, fabs(h_coul_exact)));
            const double target_c = fmax(1e-4, 2.0 * pop_tol * fmax(1.0, fabs(gc)));
            const double target_g = fmax(1e-5, 2.0 * pop_tol * fmax(1.0, fabs(gg)));
            const double target_b = fmax(1e-6, 2.0 * pop_tol * fmax(1.0, fabs(gb)));
            if (dh <= target_h && dc <= target_c &&
                (!eng->need_gaunt || dg <= target_g) &&
                (!eng->need_breit || db <= target_b)) {
                converged = 1;
                break;
            }
        }
        prev_c = gc; prev_g = gg; prev_b = gb;
        {
            int32_t next_leb = aim_quad_s2_next_level(leb_n, max_leb);
            if (next_leb > 0) leb_n = next_leb;
            else if (level >= 3) break;
        }
    }

    *xc_coul_out = best_c;
    *xc_gaunt_out = best_g;
    *xc_breit_out = best_b;
    if (wedges) {
        for (int32_t i = 0; i < n_orb; ++i) aim_sym_site_wedge_free(&wedges[i]);
    }
    free(probe_alphas);
    free(wedges); free(has_wedge); free(orb_n_ang); free(orb_d3); free(orb_w);
    aim_sym_orbits_free(&sym_orb); aim_sym_group_free(&sym_grp);
    free(thread_acc); free(rab); free(aab); free(dist); free(P_w);
    if (rc != AIM_OK) return rc;
    return converged ? AIM_OK : AIM_ERR_CONVERGE;
}

/* Cost guards of the analytic exchange contraction. The primitive pair density is held as a dense
 * complex (2 n)^2 matrix and the contraction visits one primitive-pair quartet for each pair of
 * primitive shell-pair products that survives the screen below. A caller that allows quadrature
 * switches to the Becke exchange when either quadrature limit is passed (the component-sum route
 * relies on that switch and keeps its limits). An exact reference (no quadrature allowed) is
 * never replaced by it: its larger limits are sized from the measured cost of the contraction
 * (CONVENTIONS.md) and past them the reference is refused with a message naming the limit. */
#define AIM_4C_REF_QUADRATURE_MAX_QUARTETS UINT64_C(25000000)
#define AIM_4C_REF_QUADRATURE_MAX_PRIMS 512
/* 1e12 quartets (1e10 until 1.2.0). AuH needs 2.0e10 (Dirac-Coulomb) and 3.1e10 (Gaunt, Breit), Au2 about 3.2e11 and 4.9e11.
 * The contraction costs 27 to 190 ns per quartet on one thread, so a reference at the limit is 7.5 to 53 CPU-hours (four
 * references: DC, DCG, DCB and the native terms) spread over the work-item pool; the dense pair matrix has its own limit
 * below. Above the limit the reference is refused with a message that names the count and the limit. */
#define AIM_4C_REF_EXACT_MAX_QUARTETS UINT64_C(1000000000000)
#define AIM_4C_REF_EXACT_MAX_MATRIX_BYTES (UINT64_C(1) << 30)

static const char *aim_4c_ref_operator_label(const aim_4c_bie_engine *eng)
{
    return eng->need_breit ? "Coulomb+Gaunt+retardation" : eng->need_gaunt ? "Coulomb+Gaunt" : "Coulomb";
}

/* ---- Progress of a long exact contraction ------------------------------------------------------------------------------
 * A reference at the size of AuH is 2.0e10 to 3.1e10 quartets per operator, which is tens of CPU-minutes to hours; the maintainer's rule is that long
 * work reports progress. A contraction of at least AIM_4C_REF_PROGRESS_MIN_QUARTETS runs its work items (the "blocks": the pairs of shell-pair
 * products (i, n - 1 - i) that balance the triangle) in rounds, and after every round the coordinating thread, the only thread that may call the
 * progress callback, reports the blocks and quartets done of the total, the elapsed time, the rate and the time that remains: through the
 * callback (phase "ref DC", "ref DCG", "ref DCB", "ref native DC", ...) and, when the context has a progress callback, as a line on stderr
 * (the CLI sets one unless progress is switched off). A round is sized from the measured rate to last a fiftieth of the projected time, between
 * 20 and 180 seconds, so that the synchronisation at its end (less than one block per thread) costs 1% or less. A shorter contraction is one parallel
 * loop, as it always was, and gives its result to the bit. The weights are the screened quartets of each row, the same count that the limit uses. */
#define AIM_4C_REF_PROGRESS_MIN_QUARTETS UINT64_C(2000000000)

/* AIM_4C_REF_PROGRESS_ROUNDS=N (a test and diagnostic knob): split any contraction that has a progress callback into N rounds of equal numbers of
 * blocks, however short; unset or anything that is not an integer from 1 to 100000: the rule above. */
static long aim_4c_ref_progress_rounds_env(void)
{
    const char *e = getenv("AIM_4C_REF_PROGRESS_ROUNDS");
    if (!e || !e[0]) return 0;
    char *end = NULL;
    const long v = strtol(e, &end, 10);
    return (end && *end == '\0' && v >= 1 && v <= 100000) ? v : 0;
}

static void aim_4c_ref_progress_label(const aim_4c_bie_engine *eng, char *label, size_t cap)
{
    const char *base = eng->need_breit ? "DCB" : eng->need_gaunt ? "DCG" : "DC";
    const char *kept = eng->comp_keep == 1u ? " LL" : eng->comp_keep == 2u ? " SS" : "";
    (void)snprintf(label, cap, "%s%s%s%s", eng->progress_tag ? eng->progress_tag : "", eng->progress_tag ? " " : "", base, kept);
}

/* the screened quartets of every row i of the contraction (the pairs (i, j >= i) that survive the screen), and their sum */
static uint64_t aim_4c_ref_row_quartets(
    const aim_4c_bie_engine *eng, const double *q_sp_c, const double *q_sp_ls, double p_bound, double screen_tol,
    uint64_t k2_c_mul, uint64_t k2_ls_mul, uint64_t *row_q)
{
    const size_t n_sp = eng->n_sp_pairs;
    uint64_t total = 0;
    for (size_t i = 0; i < n_sp; ++i) {
        const aim_4c_sp_pair *sp1 = &eng->sp_pairs[i];
        const uint64_t nc1 = (uint64_t)sp1->n_pp_ll + (uint64_t)sp1->n_pp_ss;
        const uint64_t nl1 = (uint64_t)sp1->n_pp_ls;
        uint64_t row = 0;
        for (size_t j = i; j < n_sp; ++j) {
            const aim_4c_sp_pair *sp2 = &eng->sp_pairs[j];
            if (eng->need_coul && nc1 > 0u && (sp2->n_pp_ll + sp2->n_pp_ss) > 0u && (q_sp_c[i] * q_sp_c[j] * p_bound >= screen_tol))
                row += nc1 * ((uint64_t)sp2->n_pp_ll + (uint64_t)sp2->n_pp_ss) * k2_c_mul;
            if (eng->need_gaunt && nl1 > 0u && sp2->n_pp_ls > 0u && (q_sp_ls[i] * q_sp_ls[j] * p_bound >= screen_tol))
                row += nl1 * (uint64_t)sp2->n_pp_ls * k2_ls_mul;
        }
        row_q[i] = row;
        total += row;
    }
    return total;
}

/* one report: the callback event and the stderr line (both only when the context has a progress callback) */
static void aim_4c_ref_progress_emit(
    const aim_ctx *ctx, const char *label, size_t done, size_t total, double qdone, double qtotal, double elapsed_s, int final)
{
    if (!ctx || !ctx->progress_fn) return;
    const double fraction = qtotal > 0.0 ? qdone / qtotal : (total > 0u ? (double)done / (double)total : 0.0);
    const double rate = elapsed_s > 0.0 ? qdone / elapsed_s : 0.0;
    const double remain = rate > 0.0 ? (qtotal - qdone) / rate : -1.0;
    char phase[48], detail[160];
    (void)snprintf(phase, sizeof(phase), "ref %s", label);
    if (final)
        (void)snprintf(detail, sizeof(detail), "%zu blocks, %.3g quartets, %.3g quartets/s", done, qdone, rate);
    else
        (void)snprintf(detail, sizeof(detail), "blocks %zu/%zu, quartets %.3g/%.3g, %.3g quartets/s", done, total, qdone, qtotal, rate);
    if (final)
        fprintf(stderr, "\naim: 4c molecular reference %s done: %zu blocks, %.3g quartets in %.0f s (%.3g quartets/s)\n",
                label, done, qdone, elapsed_s, rate);
    else if (done == 0u)
        fprintf(stderr, "\naim: 4c molecular reference %s: %zu blocks, %.3g quartets (screened count)\n", label, total, qtotal);
    else
        fprintf(stderr, "\naim: 4c molecular reference %s: block %zu/%zu (%.1f%%), quartets %.3g/%.3g, %.0f s elapsed, %.3g quartets/s, about %.0f s remain\n",
                label, done, total, 100.0 * fraction, qdone, qtotal, elapsed_s, rate, remain);
    aim_report_progress(ctx, phase, final ? 1.0 : fraction, (int32_t)(done < (size_t)INT32_MAX ? done : (size_t)INT32_MAX),
                        (int32_t)(total < (size_t)INT32_MAX ? total : (size_t)INT32_MAX), detail);
}

/* the parallel contraction of the work items [0, n_pairs): one loop when it is short, rounds with reports when it is long */
static void aim_4c_ref_eri_run(
    const aim_ctx *ctx, aim_4c_ref_eri_ctx *ec, size_t n_pairs, const uint64_t *row_q, uint64_t total_quartets,
    const aim_4c_bie_engine *eng)
{
    const size_t n_sp = ec->eng->n_sp_pairs;
    const int64_t t_start = aim_sym_now_ns();
    const long fixed_rounds = aim_4c_ref_progress_rounds_env();
    int32_t nth = ctx ? aim_ctx_num_threads(ctx) : 1;
    if (nth < 1) nth = 1;
    if (!row_q || (total_quartets < AIM_4C_REF_PROGRESS_MIN_QUARTETS && fixed_rounds == 0) || t_start <= 0 || !ctx || !ctx->progress_fn) {
        ec->item_base = 0u;
        aim_parallel_for(ctx, (aim_int)n_pairs, aim_4c_ref_eri_worker, ec);
        return;
    }
    char label[40];
    aim_4c_ref_progress_label(eng, label, sizeof(label));
    const double qtotal = (double)total_quartets;
    double qdone = 0.0;
    size_t done = 0u;
    size_t take = n_pairs / 64u;
    if (take < 4u * (size_t)nth) take = 4u * (size_t)nth;
    if (fixed_rounds > 0) take = (n_pairs + (size_t)fixed_rounds - 1u) / (size_t)fixed_rounds;
    aim_4c_ref_progress_emit(ctx, label, 0u, n_pairs, 0.0, qtotal, 0.0, 0);
    while (done < n_pairs) {
        if (take > n_pairs - done) take = n_pairs - done;
        ec->item_base = done;
        aim_parallel_for(ctx, (aim_int)take, aim_4c_ref_eri_worker, ec);
        for (size_t k = 0; k < take; ++k) {
            const size_t i0 = done + k, i1 = n_sp - 1u - i0;
            qdone += (double)row_q[i0] + (i1 != i0 ? (double)row_q[i1] : 0.0);
        }
        done += take;
        const double elapsed = (double)(aim_sym_now_ns() - t_start) * 1e-9;
        if (done >= n_pairs) break;
        if (fixed_rounds > 0) {
            aim_4c_ref_progress_emit(ctx, label, done, n_pairs, qdone, qtotal, elapsed, 0);
            continue;
        }
        const double rate = elapsed > 0.0 ? qdone / elapsed : 0.0;
        /* the next round: a fiftieth of the projected total time, within 20 to 180 s, and all that remains when that is within 1.5 rounds */
        double target = rate > 0.0 ? (qtotal / rate) / 50.0 : 20.0;
        if (target < 20.0) target = 20.0;
        if (target > 180.0) target = 180.0;
        const double want = rate > 0.0 ? rate * target : 0.0;
        const double remain_q = qtotal - qdone;
        size_t next = 0u;
        double acc = 0.0;
        while (done + next < n_pairs && (acc < want || next < 4u * (size_t)nth)) {
            const size_t i0 = done + next, i1 = n_sp - 1u - i0;
            acc += (double)row_q[i0] + (i1 != i0 ? (double)row_q[i1] : 0.0);
            ++next;
        }
        take = (remain_q <= 1.5 * want || next == 0u) ? n_pairs - done : next;
        aim_4c_ref_progress_emit(ctx, label, done, n_pairs, qdone, qtotal, elapsed, 0);
    }
    aim_4c_ref_progress_emit(ctx, label, n_pairs, n_pairs, qdone, qtotal, (double)(aim_sym_now_ns() - t_start) * 1e-9, 1);
}

static int32_t aim_4c_mol_ref_2e(
    const aim_ctx *ctx, const aim_wfx_4c_density *d,
    const aim_4c_bie_engine *eng, double pop_tol, int allow_quadrature,
    int32_t *exact_analytical_out,
    double *ref_coul_out, double *ref_gaunt_out, double *ref_breit_retard_out,
    double *hc_out, double *xcc_out, double *hg_out, double *xcg_out, double *hb_out, double *xcb_out,
    const aim_4c_ref_limits *limits)
{
    *exact_analytical_out = 1;
    *ref_coul_out = 0.0;
    *ref_gaunt_out = 0.0;
    *ref_breit_retard_out = 0.0;
    if (hc_out) *hc_out = 0.0;
    if (xcc_out) *xcc_out = 0.0;
    if (hg_out) *hg_out = 0.0;
    if (xcg_out) *xcg_out = 0.0;
    if (hb_out) *hb_out = 0.0;
    if (xcb_out) *xcb_out = 0.0;
    if (!d || !eng || d->n_active_spinors <= 0 || eng->n_act_prims <= 0 || eng->n_sp_pairs == 0u) {
        return AIM_OK;
    }
    if (d->fixed_number_zero_pair && !hc_out && !xcc_out && !hg_out && !xcg_out && !hb_out && !xcb_out)
        return AIM_OK;
    uint64_t exact_quartets = AIM_4C_REF_EXACT_MAX_QUARTETS;
    uint64_t exact_matrix_bytes = AIM_4C_REF_EXACT_MAX_MATRIX_BYTES;
    if (limits && limits->max_quartets) exact_quartets = limits->max_quartets;
    if (limits && limits->max_matrix_bytes) exact_matrix_bytes = limits->max_matrix_bytes;
    if (!allow_quadrature) {
        const double dim = 2.0 * (double)eng->n_act_prims;
        const double matrix_bytes = 2.0 * dim * dim * (double)sizeof(double);
        if (matrix_bytes > (double)exact_matrix_bytes) {
            aim_error_detail_set("the exact analytic %s molecular reference holds a dense pair-density matrix of "
                                 "%.0f MiB for %d active primitives, above its limit of %.0f MiB",
                                 aim_4c_ref_operator_label(eng), matrix_bytes / 1048576.0,
                                 (int)eng->n_act_prims, (double)exact_matrix_bytes / 1048576.0);
            return AIM_ERR_UNSUPPORTED;
        }
    }

    int32_t max_L_top = 0;
    for (size_t i = 0; i < eng->n_sp_pairs; ++i) {
        if (eng->sp_pairs[i].L_pair > max_L_top) max_L_top = eng->sp_pairs[i].L_pair;
    }
    const int32_t L_herm_max = 2 * max_L_top + (eng->need_breit ? 2 : 0);
    aim_4c_ref_herm_tab htab;
    int32_t status = aim_4c_ref_herm_tab_init(L_herm_max, &htab);
    if (status != AIM_OK) return status;

    const size_t n_sp = eng->n_sp_pairs;
    double *q_sp_c = (double *)calloc(n_sp, sizeof(double));
    double *q_sp_ls = (double *)calloc(n_sp, sizeof(double));
    double *sh_cmax = (double *)calloc((size_t)eng->n_shells, sizeof(double));
    double *F_buf = (double *)malloc((size_t)(2 * max_L_top + 3) * sizeof(double));
    double *seed_buf = (double *)malloc((size_t)(2 * max_L_top + 3) * sizeof(double));
    double *RC_buf = (double *)malloc((size_t)htab.nh * sizeof(double));
    if (!q_sp_c || !q_sp_ls || !sh_cmax || !F_buf || !seed_buf || !RC_buf) {
        free(q_sp_c); free(q_sp_ls); free(sh_cmax); free(F_buf); free(seed_buf); free(RC_buf);
        aim_4c_ref_herm_tab_free(&htab);
        return AIM_ERR_NOMEM;
    }

    for (int32_t sh = 0; sh < eng->n_shells; ++sh) {
        double m = 0.0;
        for (int32_t ia = eng->sh_act_off[sh]; ia < eng->sh_act_off[sh + 1]; ++ia) {
            int32_t mu = eng->sh_act_prims[ia];
            int32_t ap = eng->prim_act_id[mu];
            for (int32_t s = 0; s < 2; ++s) {
                const double *cr = eng->c_act_re + ((size_t)ap * 2u + (size_t)s) * (size_t)d->n_active_spinors;
                const double *ci = eng->c_act_im + ((size_t)ap * 2u + (size_t)s) * (size_t)d->n_active_spinors;
                for (int32_t q = 0; q < d->n_active_spinors; ++q) {
                    double v = hypot(cr[q], ci[q]);
                    if (v > m) m = v;
                }
            }
        }
        sh_cmax[sh] = m;
    }
    double d_l1 = 0.0;
    for (size_t k = 0; k < d->n_nz; ++k) d_l1 += hypot(d->nz_re[k], d->nz_im[k]);
    double max_sh_c = 0.0;
    for (int32_t sh = 0; sh < eng->n_shells; ++sh) if (sh_cmax[sh] > max_sh_c) max_sh_c = sh_cmax[sh];
    const double p_bound = fmax(1e-12, 16.0 * max_sh_c * max_sh_c * d_l1 * max_sh_c * max_sh_c * d_l1);

    const double zero3[3] = {0.0, 0.0, 0.0};
    for (size_t i = 0; i < n_sp; ++i) {
        const aim_4c_sp_pair *sp = &eng->sp_pairs[i];
        const int32_t L2 = 2 * sp->L_pair;
        const double p = sp->p;
        const double sum_p = 2.0 * p;
        const double theta = 0.5 * p;
        const double gfac = pow(AIM_PI / sum_p, 1.5);
        const double prefC2 = gfac * (AIM_TWO_PI / theta);
        double m2t = 1.0;
        for (int32_t n = 0; n <= L2; ++n) {
            seed_buf[n] = prefC2 * m2t / (double)(2 * n + 1);
            m2t *= (-2.0 * theta);
        }
        aim_4c_hermite_R_arb(L2, zero3, seed_buf, &htab, RC_buf);

        const size_t sx = aim_4c_bie_e1d_stride(sp->max_la[0], sp->max_lb[0]);
        const size_t sy = aim_4c_bie_e1d_stride(sp->max_la[1], sp->max_lb[1]);
        const double *ex_t = eng->e_tab + sp->e_off;
        const double *ey_t = ex_t + sx;
        const double *ez_t = ey_t + sy;
        const int32_t ntx = sp->max_la[0] + sp->max_lb[0] + 1;
        const int32_t nty = sp->max_la[1] + sp->max_lb[1] + 1;
        const int32_t ntz = sp->max_la[2] + sp->max_lb[2] + 1;
        double mc = 0.0, mls = 0.0;
        for (uint32_t a = 0; a < sp->n_prim_pairs; ++a) {
            const aim_4c_prim_pair *pp = &eng->prim_pairs[sp->prim_pair_off + (size_t)a];
            const int32_t tx = (int32_t)pp->lxa + (int32_t)pp->lxb;
            const int32_t ux = (int32_t)pp->lya + (int32_t)pp->lyb;
            const int32_t vx = (int32_t)pp->lza + (int32_t)pp->lzb;
            double self_eri = 0.0;
            for (int32_t t1 = 0; t1 <= tx; ++t1) {
                double ex1 = aim_4c_bie_e1d(ex_t, sp->max_lb[0], ntx, pp->lxa, pp->lxb, t1);
                if (ex1 == 0.0) continue;
                for (int32_t u1 = 0; u1 <= ux; ++u1) {
                    double exy1 = ex1 * aim_4c_bie_e1d(ey_t, sp->max_lb[1], nty, pp->lya, pp->lyb, u1);
                    if (exy1 == 0.0) continue;
                    for (int32_t v1 = 0; v1 <= vx; ++v1) {
                        double w1 = exy1 * aim_4c_bie_e1d(ez_t, sp->max_lb[2], ntz, pp->lza, pp->lzb, v1);
                        if (w1 == 0.0) continue;
                        for (int32_t t2 = 0; t2 <= tx; ++t2) {
                            double ex2 = aim_4c_bie_e1d(ex_t, sp->max_lb[0], ntx, pp->lxa, pp->lxb, t2);
                            if (ex2 == 0.0) continue;
                            for (int32_t u2 = 0; u2 <= ux; ++u2) {
                                double exy2 = ex2 * aim_4c_bie_e1d(ey_t, sp->max_lb[1], nty, pp->lya, pp->lyb, u2);
                                if (exy2 == 0.0) continue;
                                for (int32_t v2 = 0; v2 <= vx; ++v2) {
                                    double w2 = exy2 * aim_4c_bie_e1d(ez_t, sp->max_lb[2], ntz, pp->lza, pp->lzb, v2);
                                    if (w2 != 0.0) {
                                        const double sgn = ((t2 + u2 + v2) & 1) ? -1.0 : 1.0;
                                        self_eri += w1 * sgn * w2 * RC_buf[aim_tuv_idx(t1 + t2, u1 + u2, v1 + v2)];
                                    }
                                }
                            }
                        }
                    }
                }
            }
            const double q = sqrt(fabs(self_eri));
            if (pp->is_ls) { if (q > mls) mls = q; }
            else { if (q > mc) mc = q; }
        }
        q_sp_c[i] = mc;
        q_sp_ls[i] = mls;
    }
    free(sh_cmax); free(F_buf); free(seed_buf); free(RC_buf);

    const double screen_tol = 1e-13;
    uint64_t est_quartets = 0;
    const uint64_t q_budget = allow_quadrature ? AIM_4C_REF_QUADRATURE_MAX_QUARTETS : exact_quartets;
    const int have_k2 = (eng->n_k2_act > 0 && eng->n_k2_nz > 0 && eng->c_k2_pack != NULL);
    const int use_k2_modes = have_k2 && eng->n_k2_act <= 32 && eng->n_k2_prims > 0;
    const uint64_t k2_c_mul = (have_k2 && !use_k2_modes) ? (UINT64_C(1) + (uint64_t)eng->n_k2_nz) : UINT64_C(1);
    const uint64_t k2_ls_mul = (have_k2 && !use_k2_modes)
        ? (UINT64_C(1) + (uint64_t)eng->n_k2_nz * (eng->need_breit ? UINT64_C(9) : UINT64_C(3))) : UINT64_C(1);
    for (size_t i = 0; i < n_sp && est_quartets <= q_budget; ++i) {
        const aim_4c_sp_pair *sp1 = &eng->sp_pairs[i];
        const uint64_t nc1 = (uint64_t)sp1->n_pp_ll + (uint64_t)sp1->n_pp_ss;
        const uint64_t nl1 = (uint64_t)sp1->n_pp_ls;
        for (size_t j = i; j < n_sp; ++j) {
            const aim_4c_sp_pair *sp2 = &eng->sp_pairs[j];
            if (eng->need_coul && nc1 > 0u && (sp2->n_pp_ll + sp2->n_pp_ss) > 0u &&
                (q_sp_c[i] * q_sp_c[j] * p_bound >= screen_tol)) {
                const uint64_t add_c = nc1 * ((uint64_t)sp2->n_pp_ll + (uint64_t)sp2->n_pp_ss);
                est_quartets += (add_c > q_budget / k2_c_mul) ? (q_budget + 1u) : (add_c * k2_c_mul);
            }
            if (eng->need_gaunt && nl1 > 0u && sp2->n_pp_ls > 0u &&
                (q_sp_ls[i] * q_sp_ls[j] * p_bound >= screen_tol)) {
                const uint64_t add_l = nl1 * (uint64_t)sp2->n_pp_ls;
                est_quartets += (add_l > q_budget / k2_ls_mul) ? (q_budget + 1u) : (add_l * k2_ls_mul);
            }
            if (est_quartets > q_budget) break;
        }
    }

    double h_c = 0.0, h_g = 0.0, h_b = 0.0;
    if (est_quartets > q_budget && !allow_quadrature) {
        /* The estimate stops at the limit, so the count is a lower bound. */
        aim_error_detail_set("the exact analytic %s molecular reference needs more than %llu primitive-pair "
                             "quartets, above its limit of %llu",
                             aim_4c_ref_operator_label(eng), (unsigned long long)q_budget,
                             (unsigned long long)q_budget);
        status = AIM_ERR_UNSUPPORTED;
    } else {
        status = aim_4c_mol_ref_2e_hartree(ctx, eng, &htab, &h_c, &h_g, &h_b);
    }
    if (status != AIM_OK) {
        free(q_sp_c); free(q_sp_ls);
        aim_4c_ref_herm_tab_free(&htab);
        return status;
    }
    double xc_c = 0.0, xc_g = 0.0, xc_b = 0.0;
    if (d->fixed_number_zero_pair) {
        xc_c = -h_c;
        xc_g = -h_g;
        xc_b = -h_b;
    } else if (est_quartets <= q_budget &&
               (!allow_quadrature || eng->n_act_prims <= AIM_4C_REF_QUADRATURE_MAX_PRIMS)) {
        *exact_analytical_out = 1;
        const int32_t n_ap = eng->n_act_prims;
        const int32_t n_act = d->n_active_spinors;
        const int32_t p_dim = 2 * n_ap;
        const size_t p_span = (size_t)p_dim * (size_t)p_dim;
        double *P_re = (double *)calloc(p_span, sizeof(double));
        double *P_im = (double *)calloc(p_span, sizeof(double));
        double *F_re = (double *)calloc((size_t)p_dim * (size_t)n_act, sizeof(double));
        double *F_im = (double *)calloc((size_t)p_dim * (size_t)n_act, sizeof(double));

        size_t total_pp = eng->n_prim_pairs;
        size_t *pp_term_off = (size_t *)calloc(total_pp + 1u, sizeof(size_t));
        if (!P_re || !P_im || !F_re || !F_im || !pp_term_off) {
            free(P_re); free(P_im); free(F_re); free(F_im); free(pp_term_off);
            free(q_sp_c); free(q_sp_ls); aim_4c_ref_herm_tab_free(&htab);
            return AIM_ERR_NOMEM;
        }
        for (int32_t r = 0; r < p_dim; ++r) {
            const double *cr = eng->c_act_re + (size_t)r * (size_t)n_act;
            const double *ci = eng->c_act_im + (size_t)r * (size_t)n_act;
            double *fr = F_re + (size_t)r * (size_t)n_act;
            double *fi = F_im + (size_t)r * (size_t)n_act;
            for (size_t k = 0; k < d->n_nz; ++k) {
                int32_t p = d->nz_ai_p[k], q = d->nz_ai_q[k];
                double cp_r = cr[p], cp_i = ci[p];
                if (cp_r == 0.0 && cp_i == 0.0) continue;
                double dr = d->nz_re[k], di = d->nz_im[k];
                fr[q] += cp_r * dr + cp_i * di;
                fi[q] += cp_r * di - cp_i * dr;
            }
        }
        for (int32_t r = 0; r < p_dim; ++r) {
            const double *fr = F_re + (size_t)r * (size_t)n_act;
            const double *fi = F_im + (size_t)r * (size_t)n_act;
            double *pr_row = P_re + (size_t)r * (size_t)p_dim;
            double *pi_row = P_im + (size_t)r * (size_t)p_dim;
            for (int32_t c = 0; c < p_dim; ++c) {
                const double *cr = eng->c_act_re + (size_t)c * (size_t)n_act;
                const double *ci = eng->c_act_im + (size_t)c * (size_t)n_act;
                double sr = 0.0, si = 0.0;
                for (int32_t q = 0; q < n_act; ++q) {
                    sr += fr[q] * cr[q] - fi[q] * ci[q];
                    si += fr[q] * ci[q] + fi[q] * cr[q];
                }
                pr_row[c] = sr;
                pi_row[c] = si;
            }
        }
        free(F_re); free(F_im);

        for (size_t sp_i = 0; sp_i < n_sp; ++sp_i) {
            const aim_4c_sp_pair *sp = &eng->sp_pairs[sp_i];
            const size_t sx = aim_4c_bie_e1d_stride(sp->max_la[0], sp->max_lb[0]);
            const size_t sy = aim_4c_bie_e1d_stride(sp->max_la[1], sp->max_lb[1]);
            const double *ex_t = eng->e_tab + sp->e_off, *ey_t = ex_t + sx, *ez_t = ey_t + sy;
            const int32_t ntx = sp->max_la[0] + sp->max_lb[0] + 1;
            const int32_t nty = sp->max_la[1] + sp->max_lb[1] + 1;
            const int32_t ntz = sp->max_la[2] + sp->max_lb[2] + 1;
            for (uint32_t a = 0; a < sp->n_prim_pairs; ++a) {
                const size_t idx = sp->prim_pair_off + (size_t)a;
                const aim_4c_prim_pair *pp = &eng->prim_pairs[idx];
                size_t cnt = 0;
                for (int32_t t = 0; t <= (int32_t)pp->lxa + (int32_t)pp->lxb; ++t) {
                    double ex = aim_4c_bie_e1d(ex_t, sp->max_lb[0], ntx, pp->lxa, pp->lxb, t);
                    if (ex == 0.0) continue;
                    for (int32_t u = 0; u <= (int32_t)pp->lya + (int32_t)pp->lyb; ++u) {
                        double exy = ex * aim_4c_bie_e1d(ey_t, sp->max_lb[1], nty, pp->lya, pp->lyb, u);
                        if (exy == 0.0) continue;
                        for (int32_t v = 0; v <= (int32_t)pp->lza + (int32_t)pp->lzb; ++v) {
                            if (exy * aim_4c_bie_e1d(ez_t, sp->max_lb[2], ntz, pp->lza, pp->lzb, v) != 0.0) ++cnt;
                        }
                    }
                }
                pp_term_off[idx + 1u] = cnt;
            }
        }
        for (size_t idx = 0; idx < total_pp; ++idx) pp_term_off[idx + 1u] += pp_term_off[idx];
        const size_t total_terms = pp_term_off[total_pp];
        aim_4c_pp_nz_term *pp_terms = (aim_4c_pp_nz_term *)malloc((total_terms > 0u ? total_terms : 1u) * sizeof(*pp_terms));
        int32_t n_threads = aim_ctx_num_threads(ctx);
        if (n_threads < 1) n_threads = 1;
        double *thr_xc_c = (double *)calloc((size_t)n_threads, sizeof(double));
        double *thr_xc_g = (double *)calloc((size_t)n_threads, sizeof(double));
        double *thr_xc_b = (double *)calloc((size_t)n_threads, sizeof(double));
        if (!pp_terms || !thr_xc_c || !thr_xc_g || !thr_xc_b) {
            free(pp_terms); free(thr_xc_c); free(thr_xc_g); free(thr_xc_b);
            free(pp_term_off); free(P_re); free(P_im);
            free(q_sp_c); free(q_sp_ls); aim_4c_ref_herm_tab_free(&htab);
            return AIM_ERR_NOMEM;
        }
        for (size_t sp_i = 0; sp_i < n_sp; ++sp_i) {
            const aim_4c_sp_pair *sp = &eng->sp_pairs[sp_i];
            const size_t sx = aim_4c_bie_e1d_stride(sp->max_la[0], sp->max_lb[0]);
            const size_t sy = aim_4c_bie_e1d_stride(sp->max_la[1], sp->max_lb[1]);
            const double *ex_t = eng->e_tab + sp->e_off, *ey_t = ex_t + sx, *ez_t = ey_t + sy;
            const int32_t ntx = sp->max_la[0] + sp->max_lb[0] + 1;
            const int32_t nty = sp->max_la[1] + sp->max_lb[1] + 1;
            const int32_t ntz = sp->max_la[2] + sp->max_lb[2] + 1;
            for (uint32_t a = 0; a < sp->n_prim_pairs; ++a) {
                const size_t idx = sp->prim_pair_off + (size_t)a;
                const aim_4c_prim_pair *pp = &eng->prim_pairs[idx];
                size_t p_out = pp_term_off[idx];
                for (int32_t t = 0; t <= (int32_t)pp->lxa + (int32_t)pp->lxb; ++t) {
                    double ex = aim_4c_bie_e1d(ex_t, sp->max_lb[0], ntx, pp->lxa, pp->lxb, t);
                    if (ex == 0.0) continue;
                    for (int32_t u = 0; u <= (int32_t)pp->lya + (int32_t)pp->lyb; ++u) {
                        double exy = ex * aim_4c_bie_e1d(ey_t, sp->max_lb[1], nty, pp->lya, pp->lyb, u);
                        if (exy == 0.0) continue;
                        for (int32_t v = 0; v <= (int32_t)pp->lza + (int32_t)pp->lzb; ++v) {
                            double w = exy * aim_4c_bie_e1d(ez_t, sp->max_lb[2], ntz, pp->lza, pp->lzb, v);
                            if (w != 0.0) {
                                const double sgn = ((t + u + v) & 1) ? -1.0 : 1.0;
                                pp_terms[p_out++] = (aim_4c_pp_nz_term){(uint8_t)t, (uint8_t)u, (uint8_t)v, w, sgn * w};
                            }
                        }
                    }
                }
            }
        }
        aim_4c_ref_eri_ctx ectx = {
            eng, &htab, P_re, P_im, p_dim, q_sp_c, q_sp_ls,
            p_bound, screen_tol, pp_term_off, pp_terms,
            use_k2_modes ? 1 : 0, n_threads, thr_xc_c, thr_xc_g, thr_xc_b, 0u
        };
        const size_t n_pairs = (n_sp + 1u) / 2u;
        uint64_t *row_q = (est_quartets >= AIM_4C_REF_PROGRESS_MIN_QUARTETS || aim_4c_ref_progress_rounds_env() > 0)
            ? (uint64_t *)calloc(n_sp, sizeof(uint64_t)) : NULL;
        if (row_q && aim_4c_ref_row_quartets(eng, q_sp_c, q_sp_ls, p_bound, screen_tol, k2_c_mul, k2_ls_mul, row_q) != est_quartets) {
            free(row_q); /* the weights must add up to the count that the limit used; if they do not, there is no progress, not a wrong one */
            row_q = NULL;
        }
        aim_4c_ref_eri_run(ctx, &ectx, n_pairs, row_q, est_quartets, eng);
        free(row_q);
        for (int32_t t = 0; t < n_threads; ++t) {
            xc_c += thr_xc_c[t]; xc_g += thr_xc_g[t]; xc_b += thr_xc_b[t];
        }
        free(pp_terms); free(pp_term_off); free(thr_xc_c); free(thr_xc_g); free(thr_xc_b);
        free(P_re); free(P_im);
        if (use_k2_modes) {
            double kc = 0.0, kg = 0.0, kb = 0.0;
            status = aim_4c_mol_ref_2e_k2_cumulant_modes(ctx, eng, &htab, &kc, &kg, &kb);
            if (status == AIM_OK) {
                xc_c += kc;
                xc_g += kg;
                xc_b += kb;
            }
        }
    } else if (!allow_quadrature) {
        /* Not reachable: an exact reference past a limit was refused above. It is never quadrature. */
        status = AIM_ERR_UNSUPPORTED;
    } else {
        *exact_analytical_out = 0;
        status = aim_4c_mol_ref_2e_becke_xc(ctx, d, eng, h_c, pop_tol, &xc_c, &xc_g, &xc_b);
    }

    free(q_sp_c); free(q_sp_ls);
    aim_4c_ref_herm_tab_free(&htab);
    if (status != AIM_OK && status != AIM_ERR_CONVERGE) return status;

    *ref_coul_out = eng->need_coul ? (h_c + xc_c) : 0.0;
    *ref_gaunt_out = eng->need_gaunt ? (h_g + xc_g) : 0.0;
    *ref_breit_retard_out = eng->need_breit ? (h_b + xc_b) : 0.0;
    if (hc_out) *hc_out = eng->need_coul ? h_c : 0.0;
    if (xcc_out) *xcc_out = eng->need_coul ? xc_c : 0.0;
    if (hg_out) *hg_out = eng->need_gaunt ? h_g : 0.0;
    if (xcg_out) *xcg_out = eng->need_gaunt ? xc_g : 0.0;
    if (hb_out) *hb_out = eng->need_breit ? h_b : 0.0;
    if (xcb_out) *xcb_out = eng->need_breit ? xc_b : 0.0;
    return status;
}

typedef struct aim_4c_kd_cell {
    int32_t basin;
    int32_t ax;
    size_t  beg;
    size_t  end;
    double  Q;
    double  cx, cy, cz;
    double  score;
    double  cut;
} aim_4c_kd_cell;

static void aim_4c_kd_eval_cell(
    const double * restrict xyz, const double * restrict wts, const double * restrict rho,
    const size_t * restrict perm, int32_t basin, size_t beg, size_t end,
    aim_4c_kd_cell *out)
{
    out->basin = basin;
    out->ax = 0;
    out->beg = beg;
    out->end = end;
    out->Q = 0.0;
    out->cx = 0.0; out->cy = 0.0; out->cz = 0.0;
    out->score = 0.0;
    out->cut = 0.0;
    if (end <= beg) return;

    double Q = 0.0, sx = 0.0, sy = 0.0, sz = 0.0;
    for (size_t k = beg; k < end; ++k) {
        size_t idx = perm[k];
        double q = wts[idx] * rho[idx];
        const double *p = xyz + 3u * idx;
        Q += q;
        sx += q * p[0];
        sy += q * p[1];
        sz += q * p[2];
    }
    if (!(Q > 0.0)) return;

    const double cx = sx / Q, cy = sy / Q, cz = sz / Q;
    out->Q = Q;
    out->cx = cx; out->cy = cy; out->cz = cz;
    if (end - beg <= 1u) return;

    double vx = 0.0, vy = 0.0, vz = 0.0;
    for (size_t k = beg; k < end; ++k) {
        size_t idx = perm[k];
        double scale = (wts[idx] * rho[idx]) * (rho[idx] + 0.05);
        const double *p = xyz + 3u * idx;
        double dx = p[0] - cx, dy = p[1] - cy, dz = p[2] - cz;
        vx += scale * dx * dx;
        vy += scale * dy * dy;
        vz += scale * dz * dz;
    }
    out->score = vx + vy + vz;
    int32_t ax = 0;
    double vmax = vx;
    if (vy > vmax) { vmax = vy; ax = 1; }
    if (vz > vmax) { ax = 2; }
    out->ax = ax;
    out->cut = (ax == 0) ? cx : ((ax == 1) ? cy : cz);
}

static void aim_4c_kd_heap_push(aim_4c_kd_cell *heap, size_t *heap_n, const aim_4c_kd_cell *c)
{
    size_t i = (*heap_n)++;
    while (i > 0u) {
        size_t p = (i - 1u) >> 1;
        if (heap[p].score >= c->score) break;
        heap[i] = heap[p];
        i = p;
    }
    heap[i] = *c;
}

static aim_4c_kd_cell aim_4c_kd_heap_pop(aim_4c_kd_cell *heap, size_t *heap_n)
{
    aim_4c_kd_cell top = heap[0];
    size_t n = --(*heap_n);
    if (n > 0u) {
        aim_4c_kd_cell last = heap[n];
        size_t i = 0u;
        for (;;) {
            size_t l = 2u * i + 1u;
            if (l >= n) break;
            size_t r = l + 1u;
            size_t best = (r < n && heap[r].score > heap[l].score) ? r : l;
            if (last.score >= heap[best].score) break;
            heap[i] = heap[best];
            i = best;
        }
        heap[i] = last;
    }
    return top;
}

/* Compress positive-weight 1e basin grids into adaptive variance-bounded 3D centroid cells for 2e */
static int32_t aim_4c_bie_compress_mol(
    int32_t n_basins,
    const size_t *b_counts,
    const double * const *b_xyz,
    const double * const *b_wts,
    const double * const *b_rho,
    double outer_pop_tol,
    size_t points_all,
    size_t **c_counts_out,
    double ***c_xyz_out,
    double ***c_q_out)
{
    /* A basin without a density array takes no part: it is the verified image of a basin that does, and its values are
     * that basin's. The cells of the budget are the share of the points that take part, so that a representative has
     * the cells it would have in the full calculation (points_all: the points of all basins, 0: those that take part). */
    size_t total_pts = 0u;
    int32_t n_skipped = 0;
    for (int32_t b = 0; b < n_basins; ++b) {
        if (!b_rho[b] && b_counts[b] > 0u) { ++n_skipped; continue; }
        total_pts += b_counts[b];
    }
    if (points_all < total_pts) points_all = total_pts;

    double rel = 1e-3 / ((outer_pop_tol > 0.0) ? outer_pop_tol : 5e-5);
    if (rel < 0.5) rel = 0.5;
    if (rel > 4.0) rel = 4.0;
    const double share = (points_all > 0u) ? (double)total_pts / (double)points_all : 1.0;
    size_t max_cells = (size_t)(49152.0 * rel * share);
    if (max_cells > total_pts / 4u) max_cells = total_pts / 4u;
    if (max_cells < (size_t)(n_basins - n_skipped) * 64u) max_cells = (size_t)(n_basins - n_skipped) * 64u;

    size_t **perms = (size_t **)calloc((size_t)n_basins, sizeof(size_t *));
    size_t *m_pos = (size_t *)calloc((size_t)n_basins, sizeof(size_t));
    size_t *neg_counts = (size_t *)calloc((size_t)n_basins, sizeof(size_t));
    size_t *c_counts = (size_t *)calloc((size_t)n_basins, sizeof(size_t));
    double **c_xyz = (double **)calloc((size_t)n_basins, sizeof(double *));
    double **c_q = (double **)calloc((size_t)n_basins, sizeof(double *));
    size_t cell_cap = max_cells + (size_t)n_basins + 16u;
    aim_4c_kd_cell *heap = (aim_4c_kd_cell *)malloc(cell_cap * sizeof(aim_4c_kd_cell));
    aim_4c_kd_cell *leaves = (aim_4c_kd_cell *)malloc(cell_cap * sizeof(aim_4c_kd_cell));
    if (!perms || !m_pos || !neg_counts || !c_counts || !c_xyz || !c_q || !heap || !leaves) {
        free(perms); free(m_pos); free(neg_counts);
        free(c_counts); free(c_xyz); free(c_q);
        free(heap); free(leaves);
        return AIM_ERR_NOMEM;
    }

    int mem_ok = 1;
    double total_G = 0.0;
    for (int32_t b = 0; b < n_basins; ++b) {
        size_t pos_cnt = 0u, neg_cnt = 0u;
        if (!b_rho[b]) { m_pos[b] = 0u; neg_counts[b] = 0u; continue; }
        for (size_t i = 0; i < b_counts[b]; ++i) {
            double w = b_wts[b][i], r = b_rho[b][i];
            if (w > 0.0 && r > 0.0) {
                ++pos_cnt;
                total_G += (w * r) * (r + 0.05);
            } else if (w < 0.0 && r > 0.0) {
                ++neg_cnt;
            }
        }
        m_pos[b] = pos_cnt;
        neg_counts[b] = neg_cnt;
        if (pos_cnt > 0u) {
            perms[b] = (size_t *)malloc(pos_cnt * sizeof(size_t));
            if (!perms[b]) { mem_ok = 0; break; }
            size_t k = 0u;
            for (size_t i = 0; i < b_counts[b]; ++i) {
                if (b_wts[b][i] > 0.0 && b_rho[b][i] > 0.0) perms[b][k++] = i;
            }
        }
    }
    if (!mem_ok) {
        for (int32_t b = 0; b < n_basins; ++b) free(perms[b]);
        free(perms); free(m_pos); free(neg_counts);
        free(c_counts); free(c_xyz); free(c_q);
        free(heap); free(leaves);
        return AIM_ERR_NOMEM;
    }

    size_t heap_n = 0u, leaf_n = 0u;
    double total_score = 0.0;
    for (int32_t b = 0; b < n_basins; ++b) {
        if (m_pos[b] == 0u) continue;
        aim_4c_kd_cell c;
        aim_4c_kd_eval_cell(b_xyz[b], b_wts[b], b_rho[b], perms[b], b, 0u, m_pos[b], &c);
        total_score += c.score;
        if (c.end - c.beg > 1u && c.score > 0.0) aim_4c_kd_heap_push(heap, &heap_n, &c);
        else if (c.Q > 0.0) leaves[leaf_n++] = c;
    }

    const double score_stop = 1e-6 * ((outer_pop_tol > 0.0) ? outer_pop_tol : 5e-5) * total_G;
    while (heap_n > 0u && (heap_n + leaf_n) < max_cells && total_score > score_stop) {
        aim_4c_kd_cell c = aim_4c_kd_heap_pop(heap, &heap_n);
        total_score -= c.score;
        size_t *perm = perms[c.basin];
        const double *xyz = b_xyz[c.basin];
        const int32_t ax = c.ax;
        const double cut = c.cut;
        size_t lo = c.beg, hi = c.end;
        while (lo < hi) {
            size_t pi = perm[lo];
            if (xyz[3u * pi + (size_t)ax] <= cut) {
                ++lo;
            } else {
                --hi;
                perm[lo] = perm[hi];
                perm[hi] = pi;
            }
        }
        if (lo == c.beg || lo == c.end) lo = c.beg + (c.end - c.beg) / 2u;

        aim_4c_kd_cell lc, rc;
        aim_4c_kd_eval_cell(xyz, b_wts[c.basin], b_rho[c.basin], perm, c.basin, c.beg, lo, &lc);
        aim_4c_kd_eval_cell(xyz, b_wts[c.basin], b_rho[c.basin], perm, c.basin, lo, c.end, &rc);
        total_score += lc.score + rc.score;
        if (lc.end - lc.beg > 1u && lc.score > 0.0) aim_4c_kd_heap_push(heap, &heap_n, &lc);
        else if (lc.Q > 0.0) leaves[leaf_n++] = lc;
        if (rc.end - rc.beg > 1u && rc.score > 0.0) aim_4c_kd_heap_push(heap, &heap_n, &rc);
        else if (rc.Q > 0.0) leaves[leaf_n++] = rc;
    }

    for (size_t i = 0; i < heap_n; ++i) {
        if (heap[i].Q > 0.0) leaves[leaf_n++] = heap[i];
    }
    for (int32_t b = 0; b < n_basins; ++b) {
        c_counts[b] = neg_counts[b];
        free(perms[b]);
    }
    free(perms); free(m_pos); free(heap);
    for (size_t i = 0; i < leaf_n; ++i) ++c_counts[leaves[i].basin];

    for (int32_t b = 0; b < n_basins; ++b) {
        if (c_counts[b] == 0u) continue;
        c_xyz[b] = (double *)malloc(3u * c_counts[b] * sizeof(double));
        c_q[b] = (double *)malloc(c_counts[b] * sizeof(double));
        if (!c_xyz[b] || !c_q[b]) { mem_ok = 0; break; }
    }
    if (!mem_ok) {
        for (int32_t b = 0; b < n_basins; ++b) { free(c_xyz[b]); free(c_q[b]); }
        free(c_counts); free(c_xyz); free(c_q);
        free(neg_counts); free(leaves);
        return AIM_ERR_NOMEM;
    }

    size_t *write_pos = (size_t *)calloc((size_t)n_basins, sizeof(size_t));
    if (!write_pos) {
        for (int32_t b = 0; b < n_basins; ++b) { free(c_xyz[b]); free(c_q[b]); }
        free(c_counts); free(c_xyz); free(c_q);
        free(neg_counts); free(leaves);
        return AIM_ERR_NOMEM;
    }
    for (size_t i = 0; i < leaf_n; ++i) {
        int32_t b = leaves[i].basin;
        size_t pos = write_pos[b]++;
        c_xyz[b][3u * pos + 0u] = leaves[i].cx;
        c_xyz[b][3u * pos + 1u] = leaves[i].cy;
        c_xyz[b][3u * pos + 2u] = leaves[i].cz;
        c_q[b][pos] = leaves[i].Q;
    }
    for (int32_t b = 0; b < n_basins; ++b) {
        if (neg_counts[b] == 0u) continue;
        for (size_t i = 0; i < b_counts[b]; ++i) {
            double w = b_wts[b][i], r = b_rho[b][i];
            if (w < 0.0 && r > 0.0) {
                size_t pos = write_pos[b]++;
                c_xyz[b][3u * pos + 0u] = b_xyz[b][3u * i + 0u];
                c_xyz[b][3u * pos + 1u] = b_xyz[b][3u * i + 1u];
                c_xyz[b][3u * pos + 2u] = b_xyz[b][3u * i + 2u];
                c_q[b][pos] = w * r;
            }
        }
    }
    free(write_pos); free(neg_counts); free(leaves);
    *c_counts_out = c_counts;
    *c_xyz_out = c_xyz;
    *c_q_out = c_q;
    return AIM_OK;
}

/* The source Hamiltonian uses classical center-center repulsion (DIRAC GETPOT), without the repulsion among external
 * point charges (centres without functions; CONVENTIONS.md 4.2). Gaussian nuclear widths enter the electron-nuclear
 * potential. */
static double aim_4c_vnn_half_atom(const aim_wfx_4c_density *density, int32_t a)
{
    if (!density || !density->atomic_Z || !density->atom_xyz || a < 0 || a >= density->n_atoms) return 0.0;
    double za = density->atomic_Z[a], vnn = 0.0;
    if (za == 0.0) return 0.0;
    const int a_external = density->center_role && density->center_role[a] == AIM_CENTER_EXTERNAL_CHARGE;
    for (int32_t other = 0; other < density->n_atoms; ++other) {
        if (other == a) continue;
        double zb = density->atomic_Z[other];
        if (zb == 0.0) continue;
        if (a_external && density->center_role[other] == AIM_CENTER_EXTERNAL_CHARGE) continue;
        double dx = density->atom_xyz[3 * a + 0] - density->atom_xyz[3 * other + 0];
        double dy = density->atom_xyz[3 * a + 1] - density->atom_xyz[3 * other + 1];
        double dz = density->atom_xyz[3 * a + 2] - density->atom_xyz[3 * other + 2];
        double rab = hypot(hypot(dx, dy), dz);
        if (rab == 0.0) return NAN;
        vnn += 0.5 * za * zb / rab;
    }
    return vnn;
}

AIM_INTERNAL int32_t aim_4c_mol_ref_energy_limited(
    aim_ctx *ctx, const aim_wfx_4c_density *d, uint32_t operator_flag,
    const aim_4c_ref_limits *limits, double *energy_out)
{
    if (!d || !energy_out) return AIM_ERR_ARG;
    *energy_out = NAN;
    if (operator_flag != AIM_4C_BIE_COULOMB && operator_flag != AIM_4C_BIE_GAUNT &&
        operator_flag != AIM_4C_BIE_BREIT) return AIM_ERR_ARG;
    if (!d->n_prim_s || d->pair_unavailable || d->xc_tier == AIM_XC_UNAVAILABLE) return AIM_ERR_UNSUPPORTED;
    double n, t, vne, dipole[3];
    int32_t status = aim_4c_mol_ref_1e(ctx, d, &n, &t, &vne, dipole);
    if (status != AIM_OK) return status;
    double energy = t + vne;
    for (int32_t a = 0; a < d->n_atoms; ++a) energy += aim_4c_vnn_half_atom(d, a);
    if (!isfinite(energy)) return AIM_ERR_RANGE;
    if (d->xc_tier != AIM_XC_NONE) {
        aim_4c_bie_engine eng;
        status = aim_4c_bie_engine_build(d, AIM_4C_BIE_COULOMB | operator_flag, &eng);
        if (status != AIM_OK) return status;
        int32_t analytic;
        double coulomb, gaunt, retardation;
        status = aim_4c_mol_ref_2e(ctx, d, &eng, 0.0, 0, &analytic, &coulomb, &gaunt, &retardation,
                                   NULL, NULL, NULL, NULL, NULL, NULL, limits);
        aim_4c_bie_engine_free(&eng);
        if (status != AIM_OK) return status;
        energy += coulomb + gaunt + retardation;
    }
    if (!isfinite(energy)) return AIM_ERR_RANGE;
    *energy_out = energy;
    return AIM_OK;
}

int32_t aim_4c_mol_ref_energy(
    aim_ctx *ctx, const aim_wfx_4c_density *d, uint32_t operator_flag, double *energy_out)
{
    return aim_4c_mol_ref_energy_limited(ctx, d, operator_flag, NULL, energy_out);
}

/* ---- Native host operator (CONVENTIONS.md 4.2, 4.4) ------------------------------------ */

typedef struct aim_4c_native_plan {
    int32_t status;      /* 1 evaluate, 0 unknown, -1 unsupported */
    int need_ll;         /* native keeps (LL|LL) only: evaluate the large-only block */
    int need_ss;         /* native drops (SS|SS): evaluate the small-only block */
    int gaunt;           /* native includes the Gaunt interaction */
    int breit_retardation; /* native includes the independently declared instantaneous Breit term */
    int lvcorr;          /* native adds the tabulated small-small model */
    char reason[64];
    char label[48];
} aim_4c_native_plan;

static uint32_t aim_4c_native_hamiltonian_operator(const char *h)
{
    if (!h) return 0u;
    if (!strcmp(h, "4C-DC") || !strcmp(h, "4C_DC") || !strcmp(h, "DIRAC-COULOMB"))
        return AIM_4C_BIE_COULOMB;
    if (!strcmp(h, "4C-DCG") || !strcmp(h, "4C_DCG") || !strcmp(h, "DIRAC-COULOMB-GAUNT"))
        return AIM_4C_BIE_GAUNT;
    if (!strcmp(h, "4C-DCB") || !strcmp(h, "4C_DCB") || !strcmp(h, "DIRAC-COULOMB-BREIT"))
        return AIM_4C_BIE_BREIT;
    return 0u;
}

static const char *aim_4c_native_dcb_manifest_reason(const aim_wfx_4c_density *d)
{
    if (!d || d->n_native_terms <= 0) return "native_energy_manifest_absent";
    if (d->native_two_electron_approximation_present) return "native_energy_manifest_approximation_present";
    const int lvcorr = strcmp(d->native_ss_model, "LVCORR_TABULATED") == 0;
    double total = NAN, one_electron = NAN, nuclear_repulsion = NAN, two_electron = NAN, small_small_model = NAN;
    int has_total = 0, has_one_electron = 0, has_nuclear_repulsion = 0, has_two_electron = 0;
    int has_small_small_model = 0;
    for (int32_t k = 0; k < d->n_native_terms; ++k) {
        const char *name = d->native_term_names + (size_t)k * d->native_term_stride;
        const double value = d->native_term_values[k];
        if (strcmp(name, "total") == 0) { total = value; has_total = 1; }
        else if (strcmp(name, "one_electron") == 0) { one_electron = value; has_one_electron = 1; }
        else if (strcmp(name, "nuclear_repulsion") == 0) { nuclear_repulsion = value; has_nuclear_repulsion = 1; }
        else if (strcmp(name, "two_electron") == 0) { two_electron = value; has_two_electron = 1; }
        else if (strcmp(name, "small_small_model") == 0) {
            small_small_model = value;
            has_small_small_model = 1;
            if (!lvcorr && value != 0.0) return "native_energy_manifest_unresolved_small_small_term";
        } else if (value != 0.0) {
            return "native_energy_manifest_unrecognized_nonzero_term";
        }
    }
    if (!has_total || !has_one_electron || !has_nuclear_repulsion || !has_two_electron || (lvcorr && !has_small_small_model))
        return "native_energy_manifest_required_term_absent";
    if (!isfinite(total) || !isfinite(one_electron) || !isfinite(nuclear_repulsion) || !isfinite(two_electron) ||
        (lvcorr && !isfinite(small_small_model))) return "native_energy_manifest_nonfinite_term";
    const double state_energy = isfinite(d->state_energy) ? d->state_energy : d->total_energy;
    if (!isfinite(state_energy) || fabs(total - state_energy) > 1e-8 * fmax(1.0, fabs(state_energy)))
        return "native_energy_manifest_total_state_mismatch";
    const double included_sum = one_electron + nuclear_repulsion + two_electron + (lvcorr ? small_small_model : 0.0);
    /* Match the existing native-term audit's absolute per-term tolerance without changing recorded values. */
    if (!isfinite(included_sum) || fabs(included_sum - total) > 1e-6)
        return "native_energy_manifest_component_closure_mismatch";
    return NULL;
}

static int aim_4c_native_dcb_state_matches(const aim_wfx_4c_density *d,
                                           const aim_native_4c_operator_metadata *m)
{
    if (!d || !m || !m->has_state_id || m->wfx_state != d->wfx_state ||
        strcmp(m->density_kind, d->density_kind) != 0) return 0;
    const int metadata_kind = (int)aim_wfx_density_kind_from_token(m->density_kind);
    const aim_wfx_state_identity *id = &d->state_identity;
    if (!id->identity_record_present || !id->selected || !id->solved || !id->converged ||
        id->state_id != m->state_id || id->wfx_state != d->wfx_state || id->density_kind != metadata_kind ||
        !id->has_energy ||
        !id->method[0] || !id->symmetry[0] || !id->spin_sector[0] ||
        strcmp(id->method, m->method) != 0 || strcmp(id->symmetry, m->symmetry) != 0 ||
        strcmp(id->spin_sector, m->spin_sector) != 0 ||
        fabs(id->energy_hartree - m->state_energy_hartree) >
            1e-8 * fmax(1.0, fabs(id->energy_hartree))) return 0;
    if (id->has_native_root) {
        if (!id->native_root_resolved || !m->has_native_root || id->native_root != m->native_root ||
            id->native_root_index_base != m->root_index_base) return 0;
    } else if (m->has_native_root || m->root_index_base != -1) {
        return 0;
    }
    return 1;
}

static void aim_4c_native_plan_make(const aim_wfx_4c_density *d, uint32_t flags, aim_4c_native_plan *pl)
{
    memset(pl, 0, sizeof(*pl));
    if (!d->native_op_has_classes || d->native_ss_model[0] == '\0') {
        (void)snprintf(pl->reason, sizeof(pl->reason), "host_operator_description_absent");
        return;
    }
    const int32_t *c = d->native_op_classes;
    pl->status = -1;
    if (!(flags & AIM_4C_BIE_COULOMB)) {
        (void)snprintf(pl->reason, sizeof(pl->reason), "coulomb_not_requested");
        return;
    }
    if (c[0] != 1 || (c[1] == 0 && c[2] == 1)) {
        (void)snprintf(pl->reason, sizeof(pl->reason), "integral_classes_unsupported");
        return;
    }
    const uint32_t hamiltonian_operator = aim_4c_native_hamiltonian_operator(d->hamiltonian);
    if (d->native_4c_operator.present && hamiltonian_operator != AIM_4C_BIE_BREIT) {
        pl->status = 0;
        (void)snprintf(pl->reason, sizeof(pl->reason), "native_operator_hamiltonian_mismatch");
        return;
    }
    if (hamiltonian_operator == AIM_4C_BIE_BREIT) {
        const aim_native_4c_operator_metadata *m = &d->native_4c_operator;
        if (!m->present) {
            pl->status = 0;
            (void)snprintf(pl->reason, sizeof(pl->reason), "breit_retardation_metadata_absent");
            return;
        }
        if (strcmp(m->operator, "4C-DCB") != 0 || strcmp(m->kernel, "AIM_4C_BREIT_INSTANTANEOUS_V1") != 0 ||
            strcmp(m->frequency_model, "INSTANTANEOUS") != 0 || strcmp(m->sign_convention, "AIM_4C_BIE_V1") != 0 ||
            (strcmp(m->treatment, "VARIATIONAL") != 0 && strcmp(m->treatment, "PERTURBATIVE") != 0) ||
            strcmp(m->term_source, "AIM_NATIVE_ENERGY_TERMS") != 0 || strcmp(m->operator_match, "EXACT") != 0 ||
            m->complete != 1 || m->gaunt_included != 1 || m->retardation_included != 1 || m->scale != 1.0 ||
            strcmp(m->gaunt_current_scope, "FULL_4C") != 0 ||
            strcmp(m->retardation_current_scope, "FULL_4C") != 0 || c[3] != 1 ||
            !aim_4c_native_dcb_state_matches(d, m) || !m->has_state_id ||
            !(isfinite(d->state_energy) || isfinite(d->total_energy)) ||
            fabs(m->state_energy_hartree - (isfinite(d->state_energy) ? d->state_energy : d->total_energy)) >
                1e-8 * fmax(1.0, fabs(isfinite(d->state_energy) ? d->state_energy : d->total_energy)) ||
            fabs(m->c_au - d->c_light) > 64.0 * DBL_EPSILON * fmax(1.0, fabs(d->c_light))) {
            pl->status = 0;
            (void)snprintf(pl->reason, sizeof(pl->reason), "dcb_operator_metadata_incomplete_or_inconsistent");
            return;
        }
        const char *manifest_reason = aim_4c_native_dcb_manifest_reason(d);
        if (manifest_reason) {
            pl->status = 0;
            (void)snprintf(pl->reason, sizeof(pl->reason), "%s", manifest_reason);
            return;
        }
        pl->breit_retardation = 1;
    }
    const int label_has_gaunt = hamiltonian_operator == AIM_4C_BIE_GAUNT ||
                                hamiltonian_operator == AIM_4C_BIE_BREIT;
    if (hamiltonian_operator != 0u && label_has_gaunt != (c[3] == 1)) {
        pl->status = 0;
        (void)snprintf(pl->reason, sizeof(pl->reason), "hamiltonian_integral_class_mismatch");
        return;
    }
    const int model_none = strcmp(d->native_ss_model, "NONE") == 0;
    const int model_tab = strcmp(d->native_ss_model, "LVCORR_TABULATED") == 0;
    if (!model_none && !model_tab) {
        (void)snprintf(pl->reason, sizeof(pl->reason), "ss_model_%s_unsupported", d->native_ss_model);
        return;
    }
    if (model_tab && (c[2] != 0 || !d->native_sc_charges)) {
        (void)snprintf(pl->reason, sizeof(pl->reason),
                       c[2] != 0 ? "ss_model_with_ss_integrals" : "ss_model_charges_absent");
        return;
    }
    pl->gaunt = (c[3] == 1);
    if (pl->gaunt && !(flags & (AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT))) {
        (void)snprintf(pl->reason, sizeof(pl->reason), "gaunt_not_requested");
        return;
    }
    if (pl->breit_retardation && !(flags & AIM_4C_BIE_BREIT)) {
        (void)snprintf(pl->reason, sizeof(pl->reason), "breit_retardation_not_requested");
        return;
    }
    pl->need_ll = (c[1] == 0);
    pl->need_ss = (c[1] == 1 && c[2] == 0);
    pl->lvcorr = model_tab;
    pl->status = 1;
    (void)snprintf(pl->label, sizeof(pl->label), "%s[%s]%s%s",
                   pl->breit_retardation ? "4C-DCB" : "4C-DC",
                   pl->need_ll ? "LL" : (pl->need_ss ? "LL+LS" : "LL+LS+SS"),
                   pl->gaunt && !pl->breit_retardation ? "+G" : "",
                   pl->lvcorr ? "+LVCORR_TABULATED" : "");
}

/* The field kernel contracts unmasked instantaneous operators. Private mathematical controls
 * may have no host metadata. If operator classes are supplied, use the same scope and DCB
 * state checks as the independent reference. The project checks the actual energy manifest. */
AIM_INTERNAL int32_t aim_4c_field_operator_supported(const aim_wfx_4c_density *d)
{
    if (!d || !aim_4c_native_hamiltonian_operator(d->hamiltonian) ||
        d->native_two_electron_approximation_present ||
        (d->native_ss_model[0] && strcmp(d->native_ss_model, "NONE") != 0) ||
        (d->native_has_ss_model_energy && d->native_ss_model_energy != 0.0)) return 0;
    if (!d->native_op_has_classes) return !d->native_4c_operator.present;
    if (d->native_op_classes[0] != 1 || d->native_op_classes[1] != 1 || d->native_op_classes[2] != 1 ||
        (d->native_op_classes[3] != 0 && d->native_op_classes[3] != 1)) return 0;
    aim_4c_native_plan scope;
    aim_4c_native_plan_make(d, AIM_4C_BIE_COULOMB | AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT, &scope);
    return scope.status == 1 && !scope.need_ll && !scope.need_ss && !scope.lvcorr;
}

/* Half of atom a's pair terms q_a q_b / R_ab of the host small-small model. */
static double aim_4c_ss_model_half_atom(const aim_wfx_4c_density *d, int32_t a)
{
    if (!d->native_sc_charges || a < 0 || a >= d->n_atoms) return 0.0;
    double v = 0.0;
    const double *ra = &d->atom_xyz[3 * a];
    for (int32_t b = 0; b < d->n_atoms; ++b) {
        if (b == a) continue;
        const double *rb = &d->atom_xyz[3 * b];
        double dx = ra[0] - rb[0], dy = ra[1] - rb[1], dz = ra[2] - rb[2];
        double r = sqrt(dx * dx + dy * dy + dz * dz);
        if (r > 0.0) v += 0.5 * d->native_sc_charges[a] * d->native_sc_charges[b] / r;
    }
    return v;
}

/* Analytic molecular reference of one spinor-component Coulomb block. */
static int32_t aim_4c_masked_ref(aim_ctx *ctx, const aim_wfx_4c_density *d, uint32_t keep_flag,
                                 double pop_tol, double *h_out, double *xc_out)
{
    aim_4c_bie_engine meng;
    *h_out = NAN; *xc_out = NAN;
    int32_t st = aim_4c_bie_engine_build(d, AIM_4C_BIE_COULOMB | keep_flag, &meng);
    if (st != AIM_OK) return st;
    int32_t exact = 1;
    double c = 0.0, g = 0.0, b = 0.0, hc = 0.0, xcc = 0.0;
    st = aim_4c_mol_ref_2e(ctx, d, &meng, pop_tol, 1, &exact, &c, &g, &b, &hc, &xcc, NULL, NULL, NULL, NULL, NULL);
    aim_4c_bie_engine_free(&meng);
    if ((st == AIM_OK || st == AIM_ERR_CONVERGE) && exact != 0) {
        *h_out = hc;
        *xc_out = xcc;
        return st;
    }
    if (st == AIM_OK || st == AIM_ERR_CONVERGE) return AIM_ERR_UNSUPPORTED;
    return st;
}

/* Regional Coulomb block of one basin on the given sample points under a component mask. */
static void aim_4c_masked_pass(aim_ctx *ctx, const aim_4c_bie_engine *meng, const aim_4c_bie_worker_ctx *proto,
                               aim_4c_atom_bie *thread_acc, int32_t n_threads, double *h_out, double *xc_out)
{
    aim_4c_bie_worker_ctx w = *proto;
    w.eng = meng;
    w.rho1_out = NULL;
    w.thread_aom_re = NULL;
    w.thread_aom_im = NULL;
    w.thread_acc = thread_acc;
    memset(thread_acc, 0, (size_t)n_threads * sizeof(aim_4c_atom_bie));
    aim_parallel_for(ctx, w.n_pts, aim_4c_bie_worker, &w);
    double h = 0.0, xc = 0.0;
    for (int32_t t = 0; t < n_threads; ++t) { h += thread_acc[t].V_ee_coulomb_hartree; xc += thread_acc[t].V_ee_coulomb_xc; }
    *h_out += h;
    *xc_out += xc;
}

/* Native energy of one atom row from its full-operator terms and evaluated blocks. */
static void aim_4c_native_finish_atom(const aim_wfx_4c_density *d, const aim_4c_native_plan *pl, aim_4c_atom_bie *x)
{
    const double ll = x->V_ee_coulomb_ll_hartree + x->V_ee_coulomb_ll_xc;
    const double ss = x->V_ee_coulomb_ss_hartree + x->V_ee_coulomb_ss_xc;
    x->V_ee_coulomb_ls_total = (pl->need_ll || pl->need_ss) && isfinite(ll) && isfinite(ss)
                                   ? x->V_ee_coulomb_total - ll - ss : NAN;
    if (pl->status != 1) {
        x->V_ee_native = NAN; x->V_ss_model_half = NAN; x->E_native = NAN;
        return;
    }
    double vee = pl->need_ll ? ll : (pl->need_ss ? x->V_ee_coulomb_total - ss : x->V_ee_coulomb_total);
    if (pl->gaunt) vee += x->V_ee_gaunt_total;
    if (pl->breit_retardation) vee += x->V_ee_breit_retard_total;
    x->V_ee_native = vee;
    x->V_ss_model_half = (pl->lvcorr && x->atom_index >= 0) ? aim_4c_ss_model_half_atom(d, x->atom_index) : 0.0;
    x->E_native = x->T_dirac + x->V_ne_total + x->V_nn_half + x->V_ee_native + x->V_ss_model_half;
}

/* Host manifest terms in the audit order, the nonzero host terms AIM does not evaluate, and
 * whether the manifest describes the analysed state (its total equals the state energy). */
static void aim_4c_native_host_terms(const aim_wfx_4c_density *d, aim_4c_bie_report *r)
{
    static const char *const audit_names[4] = {"one_electron", "nuclear_repulsion", "two_electron", "small_small_model"};
    for (int k = 0; k < 4; ++k) r->native_term_host[k] = NAN;
    r->native_unevaluated[0] = '\0';
    if (d->n_native_terms <= 0) { r->native_state_matches = -1; return; }
    double total = NAN;
    for (int32_t k = 0; k < d->n_native_terms; ++k) {
        const char *nm = d->native_term_names + (size_t)k * d->native_term_stride;
        const double v = d->native_term_values[k];
        int audited = 0;
        for (int q = 0; q < 4; ++q) if (strcmp(nm, audit_names[q]) == 0) { r->native_term_host[q] = v; audited = 1; }
        if (strcmp(nm, "total") == 0) { total = v; audited = 1; }
        if (!audited && v != 0.0) {
            const size_t used = strlen(r->native_unevaluated), cap = sizeof(r->native_unevaluated);
            if (used + strlen(nm) + (used ? 1u : 0u) + 4u <= cap) {
                (void)snprintf(r->native_unevaluated + used, cap - used, "%s%s", used ? "," : "", nm);
            } else if (!strstr(r->native_unevaluated, "...") && used + 4u <= cap) {
                (void)snprintf(r->native_unevaluated + used, cap - used, "%s...", used ? "," : ""); /* does not fit: says so */
            }
        }
    }
    const double state_e = isfinite(d->state_energy) ? d->state_energy : d->total_energy;
    r->native_state_matches = (isfinite(total) && isfinite(state_e) &&
                               fabs(total - state_e) <= 1e-8 * fmax(1.0, fabs(state_e))) ? 1 : 0;
}

/* Molecular native totals and residuals in the report. */
static void aim_4c_native_finish_report(const aim_wfx_4c_density *d, const aim_4c_native_plan *pl,
                                        int32_t ref_vee_exact,
                                        double ref_T, double ref_Vne, double ref_vee_c, double ref_vee_g,
                                        double ref_vee_b, double ref_ll, double ref_ss, double sum_vee_native,
                                        double sum_E_native, aim_4c_bie_report *r)
{
    r->native_status = pl->status;
    (void)snprintf(r->native_reason, sizeof(r->native_reason), "%s", pl->reason);
    (void)snprintf(r->native_operator, sizeof(r->native_operator), "%s", pl->status == 1 ? pl->label : "");
    memcpy(r->native_classes, d->native_op_classes, sizeof(r->native_classes));
    (void)snprintf(r->native_ss_model, sizeof(r->native_ss_model), "%s", d->native_ss_model);
    r->ref_V_ee_coulomb_ll = ref_ll;
    r->ref_V_ee_coulomb_ss = ref_ss;
    r->host_ss_model_energy = d->native_has_ss_model_energy ? d->native_ss_model_energy : NAN;
    r->host_native_total = NAN;
    for (int32_t k = 0; k < d->n_native_terms; ++k) {
        if (strcmp(d->native_term_names + (size_t)k * d->native_term_stride, "total") == 0) {
            r->host_native_total = d->native_term_values[k];
        }
    }
    double model = 0.0;
    if (pl->lvcorr) for (int32_t a = 0; a < d->n_atoms; ++a) model += aim_4c_ss_model_half_atom(d, a);
    r->sum_V_ss_model = pl->status == 1 ? model : NAN;
    aim_4c_native_host_terms(d, r);
    double vnn_all = 0.0;
    for (int32_t a = 0; a < d->n_atoms; ++a) vnn_all += aim_4c_vnn_half_atom(d, a);
    r->native_term_aim[0] = ref_T + ref_Vne;
    r->native_term_aim[1] = vnn_all;
    r->native_term_aim[2] = NAN;
    r->native_term_aim[3] = pl->status == 1 ? model : NAN;
    if (pl->status != 1) {
        r->sum_V_ee_native = NAN; r->sum_E_native = NAN; r->ref_V_ee_native = NAN;
        r->ref_E_native = NAN; r->closure_residual_E_native = NAN; r->native_minus_host = NAN;
        return;
    }
    r->sum_V_ee_native = sum_vee_native;
    r->sum_E_native = sum_E_native;
    double vee = NAN;
    if (ref_vee_exact != 0) {
        vee = pl->need_ll ? ref_ll : (pl->need_ss ? ref_vee_c - ref_ss : ref_vee_c);
        if (pl->gaunt) vee += ref_vee_g;
        if (pl->breit_retardation) vee += ref_vee_b;
    }
    if (ref_vee_exact == 0 || !isfinite(vee)) {
        r->ref_V_ee_native = NAN;
        r->ref_E_native = NAN;
        r->closure_residual_E_native = NAN;
        r->native_minus_host = NAN;
        return;
    }
    r->native_term_aim[2] = vee;
    double vnn = 0.0;
    for (int32_t a = 0; a < d->n_atoms; ++a) vnn += aim_4c_vnn_half_atom(d, a);
    r->ref_V_ee_native = vee;
    r->ref_E_native = ref_T + ref_Vne + vnn + vee + model;
    r->closure_residual_E_native = sum_E_native - r->ref_E_native;
    r->native_minus_host = r->ref_E_native - r->host_native_total;
}

int32_t aim_4c_mol_ref_native_terms(aim_ctx *ctx, const aim_wfx_4c_density *d, double terms_out[4])
{
    if (!d || !terms_out) return AIM_ERR_ARG;
    for (int k = 0; k < 4; ++k) terms_out[k] = NAN;
    double n, t, vne, dipole[3];
    int32_t st = aim_4c_mol_ref_1e(ctx, d, &n, &t, &vne, dipole);
    if (st != AIM_OK) return st;
    terms_out[0] = t + vne;
    double vnn = 0.0;
    for (int32_t a = 0; a < d->n_atoms; ++a) vnn += aim_4c_vnn_half_atom(d, a);
    terms_out[1] = vnn;
    aim_4c_native_plan pl;
    aim_4c_native_plan_make(d, AIM_4C_BIE_COULOMB | AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT, &pl);
    if (pl.status != 1) return AIM_ERR_UNSUPPORTED;
    double model = 0.0;
    if (pl.lvcorr) for (int32_t a = 0; a < d->n_atoms; ++a) model += aim_4c_ss_model_half_atom(d, a);
    terms_out[3] = model;
    if (d->xc_tier == AIM_XC_NONE) { terms_out[2] = 0.0; return AIM_OK; }
    if (!d->n_prim_s || d->pair_unavailable || d->xc_tier == AIM_XC_UNAVAILABLE) return AIM_ERR_UNSUPPORTED;
    /* Full Coulomb (and Gaunt) contraction, then the masked component block. */
    aim_4c_bie_engine eng;
    st = aim_4c_bie_engine_build(d, AIM_4C_BIE_COULOMB | (pl.gaunt ? AIM_4C_BIE_GAUNT : 0u) |
                                (pl.breit_retardation ? AIM_4C_BIE_BREIT : 0u), &eng);
    if (st != AIM_OK) return st;
    eng.progress_tag = "native";
    int32_t exact;
    double coul = 0.0, gaunt = 0.0, ret = 0.0;
    st = aim_4c_mol_ref_2e(ctx, d, &eng, 0.0, 0, &exact, &coul, &gaunt, &ret, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
    aim_4c_bie_engine_free(&eng);
    if (st != AIM_OK) return st;
    double block = 0.0;
    if (pl.need_ll || pl.need_ss) {
        st = aim_4c_bie_engine_build(d, AIM_4C_BIE_COULOMB |
                                     (pl.need_ll ? AIM_4C_BIE_INT_KEEP_L : AIM_4C_BIE_INT_KEEP_S), &eng);
        if (st != AIM_OK) return st;
        eng.progress_tag = "native";
        double mg = 0.0, mb = 0.0;
        st = aim_4c_mol_ref_2e(ctx, d, &eng, 0.0, 0, &exact, &block, &mg, &mb, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
        aim_4c_bie_engine_free(&eng);
        if (st != AIM_OK) return st;
    }
    double vee = pl.need_ll ? block : (pl.need_ss ? coul - block : coul);
    if (pl.gaunt) vee += gaunt;
    if (pl.breit_retardation) vee += ret;
    terms_out[2] = vee;
    return AIM_OK;
}

int32_t aim_4c_mol_ref_energy_native(aim_ctx *ctx, const aim_wfx_4c_density *d, double *energy_out)
{
    if (!d || !energy_out) return AIM_ERR_ARG;
    *energy_out = NAN;
    double t4[4];
    int32_t st = aim_4c_mol_ref_native_terms(ctx, d, t4);
    if (st != AIM_OK) return st;
    double e = t4[0] + t4[1] + t4[2] + t4[3];
    if (!isfinite(e)) return AIM_ERR_RANGE;
    *energy_out = e;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfx_4c_bie_basin_errors_work(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    const aim_4c_bie_options *options,
    int32_t max_atoms,
    aim_4c_atom_bie *atoms_out,
    double *delta_ab_out,
    aim_4c_bie_report *report_out,
    aim_basin_error *errors_out,
    aim_4c_bie_work *work_out)
{
    aim_4c_bie_work wk;
    memset(&wk, 0, sizeof(wk));
    if (work_out) memset(work_out, 0, sizeof(*work_out));
    if (!density || density->n_atoms <= 0 || max_atoms < 1 || !atoms_out) return AIM_ERR_ARG;
    if (max_atoms < density->n_atoms || density->n_atoms > INT32_MAX - 64 ||
        (errors_out && (size_t)max_atoms > SIZE_MAX / sizeof(*errors_out)) ||
        (delta_ab_out && (size_t)density->n_atoms > SIZE_MAX / sizeof(double) / (size_t)density->n_atoms)) {
        return AIM_ERR_RANGE;
    }
    if (errors_out) memset(errors_out, 0, (size_t)max_atoms * sizeof(*errors_out));
    for (int32_t a = 0; a < density->n_atoms; ++a) {
        if (!isfinite(aim_4c_vnn_half_atom(density, a))) return AIM_ERR_RANGE;
    }

    uint32_t flags = (options && options->flags != 0u)
                         ? options->flags
                         : (AIM_4C_BIE_COULOMB | AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT | AIM_4C_BIE_AOM);
    int32_t horizon_mode = options ? options->horizon_mode : 0;
    if (horizon_mode != 0 && horizon_mode != AIM_HORIZON_SHARP) return AIM_ERR_UNSUPPORTED;
    aim_4c_native_plan nplan;
    aim_4c_native_plan_make(density, flags, &nplan);
    aim_4c_bie_engine eng_ll, eng_ss;     /* component-masked Coulomb engines for the native operator */
    memset(&eng_ll, 0, sizeof(eng_ll));
    memset(&eng_ss, 0, sizeof(eng_ss));
    int have_ll = 0, have_ss = 0;
    const int32_t c1_param = (aim_sym_mode(ctx) != AIM_SYM_MODE_AUTO);
    int32_t sym_mode = c1_param ? AIM_SYM_C1 : (options ? options->sym_mode : AIM_SYM_MAXIMAL);
    if (sym_mode != AIM_SYM_C1 && sym_mode != AIM_SYM_MAXIMAL) return AIM_ERR_ARG;

    if (density->rdm_trace <= 1e-14) {
        const int32_t na0 = density->n_atoms;
        int32_t fin0 = 0;
        if (density->nuclear_zeta) {
            for (int32_t a = 0; a < na0; ++a) if (density->nuclear_zeta[a] > 0.0) { fin0 = 1; break; }
        }
        memset(atoms_out, 0, (size_t)na0 * sizeof(aim_4c_atom_bie));
        if (delta_ab_out) memset(delta_ab_out, 0, (size_t)na0 * (size_t)na0 * sizeof(double));
        double sum_vnn0 = 0.0;
        for (int32_t a = 0; a < na0; ++a) {
            double vnn = aim_4c_vnn_half_atom(density, a);
            atoms_out[a].atom_index = a;
            atoms_out[a].converged = 1;
            atoms_out[a].nuclear_charge = density->atomic_Z ? density->atomic_Z[a] : 0.0;
            atoms_out[a].q = atoms_out[a].nuclear_charge;
            if (density->atom_xyz) memcpy(atoms_out[a].center, &density->atom_xyz[3 * a], 3 * sizeof(double));
            atoms_out[a].volume = NAN;
            atoms_out[a].V_nn_half = vnn;
            atoms_out[a].E_coulomb = vnn;
            atoms_out[a].E_dcg = vnn;
            atoms_out[a].E_dcb = vnn;
            sum_vnn0 += vnn;
        }
        if (report_out) {
            memset(report_out, 0, sizeof(*report_out));
            report_out->xc_tier = density->xc_tier;
            report_out->n_atoms = na0;
            report_out->n_basins = 0;
            report_out->finite_nucleus = fin0;
            report_out->closure_verified = 1;
            report_out->sum_V_nn = sum_vnn0;
            report_out->sum_E_coulomb = sum_vnn0;
            report_out->sum_E_dcg = sum_vnn0;
            report_out->sum_E_dcb = sum_vnn0;
            report_out->ref_energy_total = isfinite(density->state_energy) ? density->state_energy : density->total_energy;
            report_out->ref_V_ee_exact_analytical = 1;
        }
        double sum_en0 = 0.0;
        for (int32_t a = 0; a < na0; ++a) {
            if (nplan.need_ll) { atoms_out[a].V_ee_coulomb_ll_hartree = 0.0; atoms_out[a].V_ee_coulomb_ll_xc = 0.0; }
            else { atoms_out[a].V_ee_coulomb_ll_hartree = NAN; atoms_out[a].V_ee_coulomb_ll_xc = NAN; }
            if (nplan.need_ss) { atoms_out[a].V_ee_coulomb_ss_hartree = 0.0; atoms_out[a].V_ee_coulomb_ss_xc = 0.0; }
            else { atoms_out[a].V_ee_coulomb_ss_hartree = NAN; atoms_out[a].V_ee_coulomb_ss_xc = NAN; }
            aim_4c_native_finish_atom(density, &nplan, &atoms_out[a]);
            sum_en0 += atoms_out[a].E_native;
        }
        if (report_out) {
            aim_4c_native_finish_report(density, &nplan, 1, 0.0, 0.0, 0.0, 0.0, 0.0,
                                        nplan.need_ll ? 0.0 : NAN, nplan.need_ss ? 0.0 : NAN,
                                        nplan.status == 1 ? 0.0 : NAN, sum_en0, report_out);
        }
        return AIM_OK;
    }

    /* Electronic BIE needs the small-component basis and an expectation-value
     * pair density. The nuclear-only branch above is exact from the nuclear
     * coordinates/charges and remains defined when electronic pair data are
     * unavailable. */
    if (density->n_prim_s == 0 || density->pair_unavailable || density->xc_tier == AIM_XC_UNAVAILABLE) {
        return AIM_ERR_UNSUPPORTED;
    }

    aim_ctx *own_ctx = NULL;
    aim_ctx *use_ctx = ctx;
    if (!use_ctx) {
        own_ctx = aim_ctx_create(AIM_EXEC_OPENMP, 0);
        if (!own_ctx) return AIM_ERR_NOMEM;
        use_ctx = own_ctx;
    }

    /* One certificate for the call. A run installs its state before it gets here; a library caller outside a run has
     * none, and the flow (with the weaker test of rho and grad rho alone), the orbits and the molecular reference would
     * each certify the group for themselves. The call certifies once with the four-component test, installs the state
     * for the stages below, and removes it when it returns. */
    int own_sym_state = 0;
    if (sym_mode == AIM_SYM_MAXIMAL && aim_sym_mode(use_ctx) == AIM_SYM_MODE_AUTO && !aim_sym_state_installed(use_ctx)) {
        aim_sym_state *st4 = NULL;
        if (aim_sym_state_build_4c(use_ctx, density, &st4) == AIM_OK) {
            aim_sym_state_install(use_ctx, st4);
            own_sym_state = 1;
            wk.installed_state = 1;
        }
    }

    int32_t saved_has_guide = use_ctx->has_guide;
    aim_density_source saved_guide = use_ctx->guide;
    aim_kinetic_eval_fn saved_kin = use_ctx->kinetic_eval;
    void *saved_kin_user = use_ctx->kinetic_user;
    aim_int saved_kin_scratch = use_ctx->kinetic_n_scratch;

    aim_cp_search_options local_cp_opt;
    const aim_cp_search_options *cp_opt_use = (options && options->cp_options) ? options->cp_options : NULL;
    double z_tot = 0.0, max_z = 0.0;
    int32_t has_finite_nuc = 0;
    if (density->atomic_Z) {
        for (int32_t a = 0; a < density->n_atoms; ++a) {
            z_tot += density->atomic_Z[a];
            if (density->atomic_Z[a] > max_z) max_z = density->atomic_Z[a];
        }
    }
    if (density->nuclear_zeta) {
        for (int32_t a = 0; a < density->n_atoms; ++a) {
            if (density->nuclear_zeta[a] > 0.0) { has_finite_nuc = 1; break; }
        }
    }
    if (!cp_opt_use) {
        memset(&local_cp_opt, 0, sizeof(local_cp_opt));
        const double z_avg = z_tot / (double)(density->n_atoms > 0 ? density->n_atoms : 1);
        local_cp_opt.rho_floor = fmax(1e-9, fmin(1e-6, 1e-8 * fmax(1.0, z_avg)));
        cp_opt_use = &local_cp_opt;
    }

    aim_basin_flow_options local_flow_opt;
    const aim_basin_flow_options *flow_opt_use = (options && options->flow_options) ? options->flow_options : NULL;
    if ((has_finite_nuc || max_z > 54.0) && (!flow_opt_use || flow_opt_use->max_radial_panels <= 0)) {
        if (flow_opt_use) local_flow_opt = *flow_opt_use;
        else memset(&local_flow_opt, 0, sizeof(local_flow_opt));
        local_flow_opt.max_radial_panels = 2048;
        flow_opt_use = &local_flow_opt;
    }

    aim_density_source src, gsrc;
    aim_multipole_approx_density *auto_mad = NULL;
    aim_kinetic_eval_fn keval = NULL;
    aim_int kscratch = 0;
    int32_t status = aim_wfx_4c_density_as_source(density, &src);
    if (status == AIM_OK) status = aim_wfx_4c_density_as_kinetic_source(density, &keval, &kscratch);
    if (status != AIM_OK) goto cleanup_ctx;
    use_ctx->kinetic_eval = keval;
    use_ctx->kinetic_user = (void *)density;
    use_ctx->kinetic_n_scratch = kscratch;
    if (options && options->guide) {
        status = aim_wfx_4c_density_as_source(options->guide, &gsrc);
        if (status != AIM_OK) goto cleanup_ctx;
        use_ctx->guide = gsrc;
        use_ctx->has_guide = 1;
    } else if (!saved_has_guide && density->n_atoms > 1 && density->n_prims >= 64) {
        int32_t max_ao_l = 0;
        for (int32_t p_i = 0; p_i < density->n_prims; ++p_i) {
            const int32_t *e = density->terms[p_i].exp_xyz;
            int32_t l = e[0] + e[1] + e[2];
            if (l > max_ao_l) max_ao_l = l;
        }
        int32_t mad_lmax = (max_ao_l <= 2) ? 2 : 3;
        aim_multipole_approx_density_options mad_opt = {
            mad_lmax, 0,
            cp_opt_use->rho_floor,
            cp_opt_use->box_margin,
            0.0
        };
        int32_t mad_rc = AIM_OK;
        auto_mad = aim_multipole_approx_density_build_source(use_ctx, &src, &mad_opt, &mad_rc);
        if (auto_mad && mad_rc == AIM_OK && aim_multipole_approx_density_as_source(auto_mad, &gsrc) == AIM_OK) {
            use_ctx->guide = gsrc;
            use_ctx->has_guide = 1;
        }
    }

    const int32_t n_atoms = density->n_atoms;
    const int32_t max_basins = n_atoms + 64;
    aim_basin_flow_result *basins = (aim_basin_flow_result *)calloc((size_t)max_basins, sizeof(*basins));
    aim_density_basins_report bk_rep;
    memset(&bk_rep, 0, sizeof(bk_rep));
    if (!basins) { status = AIM_ERR_NOMEM; goto cleanup_ctx; }

    /* Exact analytical single-atom fast path (Omega = R^3 when real_n_atoms == 1 and no off-nucleus NNA). */
    if (density->real_n_atoms == 1 && density->real_atom_xyz) {
        aim_cp tmp_cps[64];
        aim_cp_search_report tmp_rep;
        memset(&tmp_rep, 0, sizeof(tmp_rep));
        int32_t cprc = aim_search_critical_points_source(use_ctx, &src, cp_opt_use, 64, tmp_cps, &tmp_rep);
        if (cprc == AIM_OK && tmp_rep.n_written == 1 && tmp_rep.counts_nbrc[0] == 1 &&
            aim_flow_center_for_attractor(&src, tmp_cps[0].xyz) == 0) {
            aim_4c_bie_engine eng;
            status = aim_4c_bie_engine_build(density, flags, &eng);
            if (status != AIM_OK) { free(basins); goto cleanup_ctx; }

            double ref_N = 0.0, ref_T = 0.0, ref_Vne = 0.0, ref_dip[3] = {0.0, 0.0, 0.0};
            status = aim_4c_mol_ref_1e(use_ctx, density, &ref_N, &ref_T, &ref_Vne, ref_dip);
            if (status != AIM_OK) { aim_4c_bie_engine_free(&eng); free(basins); goto cleanup_ctx; }

            const double outer_tol = (flow_opt_use && flow_opt_use->population_tolerance > 0.0)
                                         ? flow_opt_use->population_tolerance : 5e-5;
            int32_t ref_vee_exact = 1;
            double ref_vee_c = 0.0, ref_vee_g = 0.0, ref_vee_b = 0.0;
            double hc = 0.0, xcc = 0.0, hg = 0.0, xcg = 0.0, hb = 0.0, xcb = 0.0;
            int32_t reference_status = AIM_OK;
            if (eng.need_coul || eng.need_gaunt || eng.need_breit) {
                reference_status = aim_4c_mol_ref_2e(
                    use_ctx, density, &eng, outer_tol, 1, &ref_vee_exact,
                    &ref_vee_c, &ref_vee_g, &ref_vee_b, &hc, &xcc, &hg, &xcg, &hb, &xcb, NULL);
                if (reference_status != AIM_OK && reference_status != AIM_ERR_CONVERGE) {
                    status = reference_status; aim_4c_bie_engine_free(&eng); free(basins); goto cleanup_ctx;
                }
            }
            /* Omega = R^3: the analytic component blocks are the regional ones. */
            double sa_ll_h = NAN, sa_ll_xc = NAN, sa_ss_h = NAN, sa_ss_xc = NAN;
            if (nplan.status == 1 && nplan.need_ll) {
                int32_t ms = aim_4c_masked_ref(use_ctx, density, AIM_4C_BIE_INT_KEEP_L, outer_tol, &sa_ll_h, &sa_ll_xc);
                if (ms != AIM_OK && ms != AIM_ERR_CONVERGE) {
                    nplan.status = -1;
                    (void)snprintf(nplan.reason, sizeof(nplan.reason), "masked_reference_failed");
                }
            }
            if (nplan.status == 1 && nplan.need_ss) {
                int32_t ms = aim_4c_masked_ref(use_ctx, density, AIM_4C_BIE_INT_KEEP_S, outer_tol, &sa_ss_h, &sa_ss_xc);
                if (ms != AIM_OK && ms != AIM_ERR_CONVERGE) {
                    nplan.status = -1;
                    (void)snprintf(nplan.reason, sizeof(nplan.reason), "masked_reference_failed");
                }
            }

            const int32_t n_act = density->n_active_spinors;
            double single_lambda = eng.need_aom ? 0.0 : NAN;
            if (eng.need_aom && density->fixed_number_zero_pair) {
                single_lambda = ref_N * ref_N;
            } else if (eng.need_aom && n_act > 0 && density->n_shells > 0) {
                const size_t aom_len = (size_t)n_act * (size_t)n_act;
                double *sr = (double *)calloc(aom_len, sizeof(double));
                double *si = (double *)calloc(aom_len, sizeof(double));
                double *mr = (double *)calloc(aom_len, sizeof(double));
                double *mi = (double *)calloc(aom_len, sizeof(double));
                if (!sr || !si || !mr || !mi) {
                    free(sr); free(si); free(mr); free(mi);
                    aim_4c_bie_engine_free(&eng); free(basins);
                    status = AIM_ERR_NOMEM; goto cleanup_ctx;
                }
                for (int32_t sa = 0; sa < density->n_shells; ++sa) {
                    const size_t a0 = density->shell_off[sa], a1 = density->shell_off[sa + 1];
                    if (a0 >= a1) continue;
                    const double alpha = density->terms[a0].alpha;
                    const double *A = density->terms[a0].center;
                    int32_t max_la = 0;
                    for (size_t mu = a0; mu < a1; ++mu) {
                        const int32_t *e = density->terms[mu].exp_xyz;
                        for (int q = 0; q < 3; ++q) if (e[q] > max_la) max_la = e[q];
                    }
                    for (int32_t sb = sa; sb < density->n_shells; ++sb) {
                        const size_t b0 = density->shell_off[sb], b1 = density->shell_off[sb + 1];
                        if (b0 >= b1) continue;
                        const double beta = density->terms[b0].alpha;
                        const double *B = density->terms[b0].center;
                        const double p = alpha + beta, inv_p = 1.0 / p;
                        const double dx = A[0] - B[0], dy = A[1] - B[1], dz = A[2] - B[2];
                        const double K_ab = exp(-(alpha * beta * inv_p) * (dx * dx + dy * dy + dz * dz));
                        if (K_ab < 1e-30) continue;
                        int32_t max_lb = 0;
                        for (size_t nu = b0; nu < b1; ++nu) {
                            const int32_t *e = density->terms[nu].exp_xyz;
                            for (int q = 0; q < 3; ++q) if (e[q] > max_lb) max_lb = e[q];
                        }
                        const double P[3] = {
                            (alpha * A[0] + beta * B[0]) * inv_p,
                            (alpha * A[1] + beta * B[1]) * inv_p,
                            (alpha * A[2] + beta * B[2]) * inv_p
                        };
                        const size_t e_str = (size_t)(max_la + 1) * (size_t)(max_lb + 1) * (size_t)(max_la + max_lb + 2);
                        double *ex = (double *)malloc(3u * e_str * sizeof(double));
                        if (!ex) {
                            free(sr); free(si); free(mr); free(mi);
                            aim_4c_bie_engine_free(&eng); free(basins);
                            status = AIM_ERR_NOMEM; goto cleanup_ctx;
                        }
                        double *ey = ex + e_str, *ez = ex + 2u * e_str;
                        aim_md_1d_gen_dyn(max_la, max_lb, p, P[0] - A[0], P[0] - B[0], K_ab, ex);
                        aim_md_1d_gen_dyn(max_la, max_lb, p, P[1] - A[1], P[1] - B[1], 1.0, ey);
                        aim_md_1d_gen_dyn(max_la, max_lb, p, P[2] - A[2], P[2] - B[2], 1.0, ez);
                        const int32_t nt_ov = max_la + max_lb + 2;
                        const double ov_pref = pow(AIM_PI * inv_p, 1.5);
                        for (size_t mu = a0; mu < a1; ++mu) {
                            int32_t ap_id = eng.prim_act_id[mu];
                            if (ap_id < 0) continue;
                            const int32_t *ea = density->terms[mu].exp_xyz;
                            const double *car0 = eng.c_act_re + ((size_t)ap_id * 2u + 0u) * (size_t)n_act;
                            const double *cai0 = eng.c_act_im + ((size_t)ap_id * 2u + 0u) * (size_t)n_act;
                            const double *car1 = eng.c_act_re + ((size_t)ap_id * 2u + 1u) * (size_t)n_act;
                            const double *cai1 = eng.c_act_im + ((size_t)ap_id * 2u + 1u) * (size_t)n_act;
                            size_t nu_beg = (sa == sb) ? mu : b0;
                            for (size_t nu = nu_beg; nu < b1; ++nu) {
                                if (density->prim_comp_base[mu] != density->prim_comp_base[nu]) continue;
                                int32_t bp_id = eng.prim_act_id[nu];
                                if (bp_id < 0) continue;
                                const int32_t *eb = density->terms[nu].exp_xyz;
                                double s_mn = ov_pref *
                                              aim_md_1d_val(ex, max_lb, nt_ov, ea[0], eb[0], 0) *
                                              aim_md_1d_val(ey, max_lb, nt_ov, ea[1], eb[1], 0) *
                                              aim_md_1d_val(ez, max_lb, nt_ov, ea[2], eb[2], 0);
                                if (fabs(s_mn) < 1e-30) continue;
                                if (!(sa == sb && mu == nu)) s_mn *= 1.0;
                                const double *cbr0 = eng.c_act_re + ((size_t)bp_id * 2u + 0u) * (size_t)n_act;
                                const double *cbi0 = eng.c_act_im + ((size_t)bp_id * 2u + 0u) * (size_t)n_act;
                                const double *cbr1 = eng.c_act_re + ((size_t)bp_id * 2u + 1u) * (size_t)n_act;
                                const double *cbi1 = eng.c_act_im + ((size_t)bp_id * 2u + 1u) * (size_t)n_act;
                                double sym_f = (sa == sb && mu == nu) ? 1.0 : 2.0;
                                for (int32_t u = 0; u < n_act; ++u) {
                                    double ar0 = car0[u], ai0 = cai0[u], ar1 = car1[u], ai1 = cai1[u];
                                    for (int32_t v = u; v < n_act; ++v) {
                                        double br0 = cbr0[v], bi0 = cbi0[v], br1 = cbr1[v], bi1 = cbi1[v];
                                        double vr = (ar0 * br0 + ai0 * bi0) + (ar1 * br1 + ai1 * bi1);
                                        double vi = (ar0 * bi0 - ai0 * br0) + (ar1 * bi1 - ai1 * br1);
                                        double d_re = s_mn * vr;
                                        double d_im = s_mn * vi;
                                        if (!(sa == sb && mu == nu)) {
                                            double ar0b = cbr0[u], ai0b = cbi0[u], ar1b = cbr1[u], ai1b = cbi1[u];
                                            double br0a = car0[v], bi0a = cai0[v], br1a = car1[v], bi1a = cai1[v];
                                            d_re += s_mn * ((ar0b * br0a + ai0b * bi0a) + (ar1b * br1a + ai1b * bi1a));
                                            d_im += s_mn * ((ar0b * bi0a - ai0b * br0a) + (ar1b * bi1a - ai1b * br1a));
                                        }
                                        (void)sym_f;
                                        sr[(size_t)u * (size_t)n_act + (size_t)v] += d_re;
                                        si[(size_t)u * (size_t)n_act + (size_t)v] += d_im;
                                    }
                                }
                            }
                        }
                        free(ex);
                    }
                }
                for (int32_t u = 0; u < n_act; ++u) {
                    for (int32_t v = u + 1; v < n_act; ++v) {
                        sr[(size_t)v * (size_t)n_act + (size_t)u] =  sr[(size_t)u * (size_t)n_act + (size_t)v];
                        si[(size_t)v * (size_t)n_act + (size_t)u] = -si[(size_t)u * (size_t)n_act + (size_t)v];
                    }
                }
                for (int32_t p = 0; p < n_act; ++p) {
                    for (int32_t r = 0; r < n_act; ++r) {
                        double dr = eng.d_dense_re[(size_t)p * (size_t)n_act + (size_t)r];
                        double di = eng.d_dense_im[(size_t)p * (size_t)n_act + (size_t)r];
                        if (dr == 0.0 && di == 0.0) continue;
                        for (int32_t q = 0; q < n_act; ++q) {
                            double sqr = sr[(size_t)r * (size_t)n_act + (size_t)q];
                            double sqi = si[(size_t)r * (size_t)n_act + (size_t)q];
                            mr[(size_t)p * (size_t)n_act + (size_t)q] += dr * sqr - di * sqi;
                            mi[(size_t)p * (size_t)n_act + (size_t)q] += dr * sqi + di * sqr;
                        }
                    }
                }
                double tr = 0.0;
                for (int32_t p = 0; p < n_act; ++p) {
                    for (int32_t q = 0; q < n_act; ++q) {
                        size_t pq = (size_t)p * (size_t)n_act + (size_t)q;
                        size_t qp = (size_t)q * (size_t)n_act + (size_t)p;
                        tr += mr[pq] * mr[qp] - mi[pq] * mi[qp];
                    }
                }
                const int32_t nk = eng.n_k2_act;
                if (nk > 0 && eng.n_k2_nz > 0) {
                    const size_t nk2 = (size_t)nk * (size_t)nk;
                    double *cr = (double *)calloc(nk2, sizeof(double));
                    double *ci = (double *)calloc(nk2, sizeof(double));
                    if (cr && ci) {
                        for (size_t nz = 0; nz < eng.n_k2_nz; ++nz) {
                            const aim_4c_k2_nz *knz = &eng.k2_nz[nz];
                            int32_t pu = density->k2_act_spinors[knz->u];
                            int32_t pv = density->k2_act_spinors[knz->v];
                            double svr = sr[(size_t)pu * (size_t)n_act + (size_t)pv];
                            double svi = si[(size_t)pu * (size_t)n_act + (size_t)pv];
                            size_t xy = (size_t)knz->x * (size_t)nk + (size_t)knz->y;
                            cr[xy] += knz->lr * svr - knz->li * svi;
                            ci[xy] += knz->lr * svi + knz->li * svr;
                        }
                        for (int32_t x = 0; x < nk; ++x) {
                            int32_t px = density->k2_act_spinors[x];
                            for (int32_t y = 0; y < nk; ++y) {
                                int32_t py = density->k2_act_spinors[y];
                                size_t xy = (size_t)x * (size_t)nk + (size_t)y;
                                size_t pxy = (size_t)px * (size_t)n_act + (size_t)py;
                                tr -= cr[xy] * sr[pxy] - ci[xy] * si[pxy];
                            }
                        }
                    }
                    free(cr); free(ci);
                }
                single_lambda = tr;
                free(sr); free(si); free(mr); free(mi);
            }

            /* Isodensity (rho >= 0.001) volume via 26-direction radial root-finding. */
            double iso_vol = 0.0;
            double *vscr = (double *)malloc((size_t)(src.n_scratch > 0 ? src.n_scratch : 1) * sizeof(double));
            if (vscr) {
                const double gold = AIM_PI * (3.0 - sqrt(5.0));
                const int32_t n_dir = 26;
                for (int32_t d_i = 0; d_i < n_dir; ++d_i) {
                    double zv = 1.0 - 2.0 * ((double)d_i + 0.5) / (double)n_dir;
                    double rv = sqrt(fmax(0.0, 1.0 - zv * zv));
                    double ph = gold * (double)d_i;
                    double dir[3] = {rv * cos(ph), rv * sin(ph), zv};
                    double r_last = 0.0, r_lo = 0.0, r_hi = 0.0;
                    for (int32_t k = 0; k <= 40; ++k) {
                        double rk = 0.5 * (double)k;
                        double pt[3] = {
                            density->real_atom_xyz[0] + rk * dir[0],
                            density->real_atom_xyz[1] + rk * dir[1],
                            density->real_atom_xyz[2] + rk * dir[2]
                        };
                        double rho_k = 0.0;
                        if (src.eval(src.user, pt, 0, vscr, &rho_k, NULL, NULL) == AIM_OK && rho_k >= 1e-3) {
                            r_last = rk;
                        } else if (k > 0) {
                            r_lo = r_last;
                            r_hi = rk;
                            break;
                        }
                    }
                    if (r_hi > r_lo) {
                        for (int bi = 0; bi < 24; ++bi) {
                            double rm = 0.5 * (r_lo + r_hi);
                            double pt[3] = {
                                density->real_atom_xyz[0] + rm * dir[0],
                                density->real_atom_xyz[1] + rm * dir[1],
                                density->real_atom_xyz[2] + rm * dir[2]
                            };
                            double rho_m = 0.0;
                            if (src.eval(src.user, pt, 0, vscr, &rho_m, NULL, NULL) == AIM_OK && rho_m >= 1e-3) {
                                r_lo = rm;
                            } else {
                                r_hi = rm;
                            }
                        }
                        r_last = 0.5 * (r_lo + r_hi);
                    }
                    iso_vol += (4.0 * AIM_PI / (3.0 * (double)n_dir)) * r_last * r_last * r_last;
                }
                free(vscr);
            } else {
                iso_vol = NAN;
            }

            memset(atoms_out, 0, (size_t)n_atoms * sizeof(aim_4c_atom_bie));
            if (delta_ab_out) memset(delta_ab_out, 0, (size_t)n_atoms * (size_t)n_atoms * sizeof(double));
            for (int32_t a = 0; a < n_atoms; ++a) {
                atoms_out[a].atom_index = a;
                atoms_out[a].converged = 1;
                atoms_out[a].nuclear_charge = density->atomic_Z[a];
                atoms_out[a].q = density->atomic_Z[a];
                memcpy(atoms_out[a].center, &density->atom_xyz[3 * a], 3 * sizeof(double));
                atoms_out[a].volume = NAN;
                atoms_out[a].lambda_loc = eng.need_aom ? 0.0 : NAN;
            }
            const int32_t fa = density->real_atom_map ? density->real_atom_map[0] : 0;
            aim_4c_atom_bie *a0 = &atoms_out[fa];
            a0->converged = reference_status == AIM_OK;
            if (errors_out) errors_out[fa].n_unconverged_panels = a0->converged ? 0 : 1;
            a0->N = ref_N;
            a0->q = density->atomic_Z[fa] - ref_N;
            for (int32_t k = 0; k < 3; ++k) a0->dipole[k] = ref_dip[k] + ref_N * a0->center[k];
            a0->volume = iso_vol;
            a0->T_dirac = ref_T;
            a0->V_ne_self = ref_Vne;
            a0->V_ne_other = 0.0;
            a0->V_ne_total = ref_Vne;
            a0->V_nn_half = 0.0;
            a0->V_ee_coulomb_hartree = hc;
            a0->V_ee_coulomb_xc = xcc;
            a0->V_ee_coulomb_total = hc + xcc;
            a0->V_ee_gaunt_hartree = hg;
            a0->V_ee_gaunt_xc = xcg;
            a0->V_ee_gaunt_total = hg + xcg;
            a0->V_ee_breit_retard_hartree = hb;
            a0->V_ee_breit_retard_xc = xcb;
            a0->V_ee_breit_retard_total = hb + xcb;
            a0->V_ee_breit_total = a0->V_ee_gaunt_total + a0->V_ee_breit_retard_total;
            a0->E_coulomb = a0->T_dirac + a0->V_ne_total + a0->V_ee_coulomb_total;
            a0->E_dcg = a0->E_coulomb + a0->V_ee_gaunt_total;
            a0->E_dcb = a0->E_coulomb + a0->V_ee_breit_total;
            a0->lambda_loc = single_lambda;
            double sa_sum_vee_native = 0.0, sa_sum_E_native = 0.0;
            for (int32_t a = 0; a < n_atoms; ++a) {
                aim_4c_atom_bie *xa = &atoms_out[a];
                const int is0 = (a == fa);
                xa->V_ee_coulomb_ll_hartree = nplan.need_ll ? (is0 ? sa_ll_h : 0.0) : NAN;
                xa->V_ee_coulomb_ll_xc      = nplan.need_ll ? (is0 ? sa_ll_xc : 0.0) : NAN;
                xa->V_ee_coulomb_ss_hartree = nplan.need_ss ? (is0 ? sa_ss_h : 0.0) : NAN;
                xa->V_ee_coulomb_ss_xc      = nplan.need_ss ? (is0 ? sa_ss_xc : 0.0) : NAN;
                aim_4c_native_finish_atom(density, &nplan, xa);
                sa_sum_vee_native += xa->V_ee_native;
                sa_sum_E_native += xa->E_native;
            }

            if (report_out) {
                memset(report_out, 0, sizeof(*report_out));
                report_out->xc_tier = density->xc_tier;
                report_out->n_atoms = n_atoms;
                report_out->n_basins = 1;
                report_out->n_unconverged_basins = a0->converged ? 0 : 1;
                report_out->n_sample_points = 0;
                report_out->finite_nucleus = has_finite_nuc;
                report_out->closure_verified = a0->converged;
                report_out->sum_N = ref_N;
                report_out->sum_T_dirac = ref_T;
                report_out->sum_V_ne = ref_Vne;
                report_out->sum_V_nn = 0.0;
                report_out->sum_V_ee_coulomb = a0->V_ee_coulomb_total;
                report_out->sum_V_ee_gaunt = a0->V_ee_gaunt_total;
                report_out->sum_V_ee_breit_retard = a0->V_ee_breit_retard_total;
                report_out->sum_V_ee_breit_total = a0->V_ee_breit_total;
                report_out->sum_E_coulomb = a0->E_coulomb;
                report_out->sum_E_dcg = a0->E_dcg;
                report_out->sum_E_dcb = a0->E_dcb;
                report_out->sum_lambda_plus_half_delta = single_lambda;
                memcpy(report_out->sum_dipole, ref_dip, sizeof(ref_dip));
                report_out->ref_energy_total = isfinite(density->state_energy) ? density->state_energy : density->total_energy;
                report_out->ref_N = ref_N;
                report_out->ref_T_dirac = ref_T;
                report_out->ref_V_ne = ref_Vne;
                memcpy(report_out->ref_dipole, ref_dip, sizeof(ref_dip));
                report_out->ref_V_ee_exact_analytical = ref_vee_exact;
                report_out->ref_V_ee_coulomb = ref_vee_c;
                report_out->ref_V_ee_gaunt = ref_vee_g;
                report_out->ref_V_ee_breit_retard = ref_vee_b;
                report_out->ref_V_ee_breit_total = ref_vee_g + ref_vee_b;
                aim_4c_native_finish_report(density, &nplan, ref_vee_exact, ref_T, ref_Vne, ref_vee_c, ref_vee_g, ref_vee_b,
                                            sa_ll_h + sa_ll_xc, sa_ss_h + sa_ss_xc,
                                            sa_sum_vee_native, sa_sum_E_native, report_out);
            }
            aim_4c_bie_engine_free(&eng);
            free(basins);
            status = reference_status;
            goto cleanup_ctx;
        }
    }

    int32_t n_threads = aim_ctx_num_threads(use_ctx);
    if (n_threads < 1) n_threads = 1;
    aim_4c_bie_collector col;
    memset(&col, 0, sizeof(col));
    col.n_threads = n_threads;
    col.n_basins = max_basins;
    col.buckets = (aim_4c_bie_bucket *)calloc((size_t)n_threads, sizeof(aim_4c_bie_bucket));
    if (!col.buckets) { free(basins); status = AIM_ERR_NOMEM; goto cleanup_ctx; }

    int32_t bk_status = aim_integrate_density_basins_flow_sampled_sym(
        use_ctx, &src, cp_opt_use, flow_opt_use, sym_mode,
        max_basins, basins, &bk_rep, aim_4c_bie_sample_sink, &col);
    if (bk_status != AIM_OK && bk_status != AIM_ERR_CONVERGE) {
        for (int32_t t = 0; t < n_threads; ++t) {
            free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
        }
        free(col.buckets);
        free(basins);
        status = bk_status;
        goto cleanup_ctx;
    }

    int32_t n_basins = bk_rep.n_basins;
    if (n_basins < 1 || n_basins > max_basins) {
        for (int32_t t = 0; t < n_threads; ++t) {
            free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
        }
        free(col.buckets);
        free(basins);
        status = AIM_ERR_CONVERGE;
        goto cleanup_ctx;
    }

    /* Group all sampled BK leaf points per basin deterministically */
    size_t *b_counts = (size_t *)calloc((size_t)n_basins, sizeof(size_t));
    double **b_xyz = (double **)calloc((size_t)n_basins, sizeof(double *));
    double **b_wts = (double **)calloc((size_t)n_basins, sizeof(double *));
    if (!b_counts || !b_xyz || !b_wts) {
        free(b_counts); free(b_xyz); free(b_wts);
        for (int32_t t = 0; t < n_threads; ++t) {
            free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
        }
        free(col.buckets); free(basins);
        status = AIM_ERR_NOMEM; goto cleanup_ctx;
    }
    aim_int total_pts = 0;
    for (int32_t t = 0; t < n_threads; ++t) {
        for (size_t i = 0; i < col.buckets[t].len; ++i) {
            int32_t b = col.buckets[t].basin[i];
            if (b >= 0 && b < n_basins) { ++b_counts[b]; ++total_pts; }
        }
    }
    for (int32_t b = 0; b < n_basins; ++b) {
        if (b_counts[b] > 0) {
            b_xyz[b] = (double *)malloc(b_counts[b] * 3u * sizeof(double));
            b_wts[b] = (double *)malloc(b_counts[b] * sizeof(double));
            if (!b_xyz[b] || !b_wts[b]) {
                for (int32_t j = 0; j < n_basins; ++j) { free(b_xyz[j]); free(b_wts[j]); }
                free(b_counts); free(b_xyz); free(b_wts);
                for (int32_t t = 0; t < n_threads; ++t) {
                    free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
                }
                free(col.buckets); free(basins);
                status = AIM_ERR_NOMEM; goto cleanup_ctx;
            }
        }
    }
    size_t *b_pos = (size_t *)calloc((size_t)n_basins, sizeof(size_t));
    if (!b_pos) {
        for (int32_t j = 0; j < n_basins; ++j) { free(b_xyz[j]); free(b_wts[j]); }
        free(b_counts); free(b_xyz); free(b_wts);
        for (int32_t t = 0; t < n_threads; ++t) {
            free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
        }
        free(col.buckets); free(basins);
        status = AIM_ERR_NOMEM; goto cleanup_ctx;
    }
    for (int32_t t = 0; t < n_threads; ++t) {
        for (size_t i = 0; i < col.buckets[t].len; ++i) {
            int32_t b = col.buckets[t].basin[i];
            if (b >= 0 && b < n_basins) {
                size_t p = b_pos[b]++;
                memcpy(&b_xyz[b][3u * p], &col.buckets[t].xyz[3u * i], 3u * sizeof(double));
                b_wts[b][p] = col.buckets[t].wts[i];
            }
        }
        free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
        col.buckets[t].xyz = NULL; col.buckets[t].wts = NULL; col.buckets[t].basin = NULL;
    }
    free(col.buckets); col.buckets = NULL;
    free(b_pos);

    aim_4c_bie_engine eng;
    status = aim_4c_bie_engine_build(density, flags, &eng);
    if (status != AIM_OK) {
        for (int32_t j = 0; j < n_basins; ++j) { free(b_xyz[j]); free(b_wts[j]); }
        free(b_counts); free(b_xyz); free(b_wts); free(basins);
        goto cleanup_ctx;
    }
    if (nplan.status == 1 && nplan.need_ll) {
        have_ll = aim_4c_bie_engine_build(density, AIM_4C_BIE_COULOMB | AIM_4C_BIE_INT_KEEP_L, &eng_ll) == AIM_OK;
    }
    if (nplan.status == 1 && nplan.need_ss) {
        have_ss = aim_4c_bie_engine_build(density, AIM_4C_BIE_COULOMB | AIM_4C_BIE_INT_KEEP_S, &eng_ss) == AIM_OK;
    }
    if (nplan.status == 1 && ((nplan.need_ll && !have_ll) || (nplan.need_ss && !have_ss))) {
        nplan.status = -1;
        (void)snprintf(nplan.reason, sizeof(nplan.reason), "masked_engine_failed");
    }

    const int32_t n_act = density->n_active_spinors;
    const size_t aom_mat_len = (n_act > 0) ? ((size_t)n_act * (size_t)n_act) : 1u;
    aim_4c_atom_bie *thread_acc = (aim_4c_atom_bie *)calloc((size_t)n_threads, sizeof(aim_4c_atom_bie));
    double *thread_aom_re = (eng.need_aom && n_act > 0)
                                ? (double *)calloc((size_t)n_threads * aom_mat_len, sizeof(double)) : NULL;
    double *thread_aom_im = (eng.need_aom && n_act > 0)
                                ? (double *)calloc((size_t)n_threads * aom_mat_len, sizeof(double)) : NULL;
    double *basin_aom_re = (eng.need_aom && n_act > 0)
                               ? (double *)calloc((size_t)n_basins * aom_mat_len, sizeof(double)) : NULL;
    double *basin_aom_im = (eng.need_aom && n_act > 0)
                               ? (double *)calloc((size_t)n_basins * aom_mat_len, sizeof(double)) : NULL;
    aim_4c_atom_bie *basin_bie = (aim_4c_atom_bie *)calloc((size_t)n_basins, sizeof(aim_4c_atom_bie));

    if (!thread_acc || !basin_bie ||
        (eng.need_aom && n_act > 0 && (!thread_aom_re || !thread_aom_im || !basin_aom_re || !basin_aom_im))) {
        free(thread_acc); free(thread_aom_re); free(thread_aom_im);
        free(basin_aom_re); free(basin_aom_im); free(basin_bie);
        aim_4c_bie_engine_free(&eng);
        for (int32_t j = 0; j < n_basins; ++j) { free(b_xyz[j]); free(b_wts[j]); }
        free(b_counts); free(b_xyz); free(b_wts); free(basins);
        status = AIM_ERR_NOMEM; goto cleanup_ctx;
    }

    const double outer_pop_tol = (flow_opt_use && flow_opt_use->population_tolerance > 0.0)
                                     ? flow_opt_use->population_tolerance : 5e-5;
    const int32_t need_2e = (eng.need_coul || eng.need_gaunt || eng.need_breit);

    /* Which basin is the image of which under the group of the run's state (one certificate: the flow's, the orbits',
     * and the reference's), and whether the sample points of an image are the representative's, imaged and in order. A
     * partner has the values of its representative; a verified partner also has its points' density, which it does not
     * evaluate. What is its own is S_A(p,q): it rotates with the spinor representation (item H) and is accumulated on the
     * partner's own points. */
    aim_4c_partner_plan plan;
    {
        aim_sym_group grp4;
        memset(&grp4, 0, sizeof(grp4));
        const int32_t grc = (sym_mode == AIM_SYM_MAXIMAL && n_basins > 1) ? aim_sym_get_4c(use_ctx, density, &grp4) : AIM_ERR_ARG;
        const int32_t prc = aim_4c_partner_plan_build(density, grc == AIM_OK ? &grp4 : NULL, n_basins, basins, outer_pop_tol,
                                                      b_counts, (const double *const *)b_xyz,
                                                      (const double *const *)b_wts, &plan);
        /* the certificate tests scalar observables; the Gaunt and Breit terms need the spin structure to follow the
         * operation too: a few points and their images say whether the two-electron terms copy */
        int32_t n_sentinel = 0;
        double sentinel_dev = 0.0;
        if (prc == AIM_OK && grc == AIM_OK && plan.n_partners > 0) {
            n_sentinel = aim_4c_partner_sentinel(use_ctx, density, &eng, &grp4, b_counts, (const double *const *)b_xyz,
                                                 (const double *const *)b_wts, outer_pop_tol, n_threads, thread_acc, &plan,
                                                 &sentinel_dev);
        }
        aim_sym_group_free(&grp4);
        if (prc == AIM_OK && (plan.n_refused > 0 || plan.n_partners > plan.n_verified)) {
            char note[320];
            (void)snprintf(note, sizeof(note),
                           "%d of %d image basins have their representative's values (%d verified image by image), %d computed "
                           "on their own (%d fail a population, nucleus or charge check, %d the two-electron sentinel by %.1e)",
                           (int)plan.n_partners, (int)(plan.n_partners + plan.n_refused), (int)plan.n_verified,
                           (int)plan.n_refused, (int)(plan.n_refused - n_sentinel), (int)n_sentinel, sentinel_dev);
            aim_sym_state_note_text(use_ctx, "4c BIE", note);
        }
        if (prc != AIM_OK) {
            free(thread_acc); free(thread_aom_re); free(thread_aom_im);
            free(basin_aom_re); free(basin_aom_im); free(basin_bie);
            aim_4c_bie_engine_free(&eng);
            for (int32_t j = 0; j < n_basins; ++j) { free(b_xyz[j]); free(b_wts[j]); }
            free(b_counts); free(b_xyz); free(b_wts); free(basins);
            status = prc; goto cleanup_ctx;
        }
    }
    wk.n_basins = n_basins;
    wk.n_points_flow = (int64_t)total_pts;
    wk.n_partners = plan.n_partners;
    wk.n_partners_verified = plan.n_verified;
    wk.n_partners_refused = plan.n_refused;
    wk.n_representatives = n_basins - plan.n_partners;
    /* Item H copies F(A, B) between basin pairs that the certified group maps onto each other (below). It rests on the
     * certificate of the partner plan above and on its refusals: it is taken when the plan found partners and refused no
     * orbit member, so that a pair with a basin that is computed on its own is summed. The plan is freed before F(A, B)
     * is formed, so its verdict is kept here. */
    const int pair_orbits_ok = (plan.n_partners > 0 && plan.n_refused == 0);

    double **b_rho = NULL;
    if (need_2e && total_pts > 40000u && outer_pop_tol >= 1e-4) {
        b_rho = (double **)calloc((size_t)n_basins, sizeof(double *));
        if (b_rho) {
            int rho_mem_ok = 1;
            for (int32_t b = 0; b < n_basins; ++b) {
                if (b_counts[b] > 0u && !plan.verified[b]) {
                    b_rho[b] = (double *)calloc(b_counts[b], sizeof(double));
                    if (!b_rho[b]) { rho_mem_ok = 0; break; }
                }
            }
            if (!rho_mem_ok) {
                for (int32_t b = 0; b < n_basins; ++b) free(b_rho[b]);
                free(b_rho);
                b_rho = NULL;
            }
        }
    }
    wk.used_compression = b_rho != NULL;

    for (int32_t b = 0; b < n_basins; ++b) {
        const int32_t rep_b = plan.rep[b];
        const int is_rep = (rep_b == b);
        /* a partner that copies V_ne and V_ee and, when the density pass runs, has the representative's density at its
         * points: it keeps only S_A(p,q), the one quantity that is its own */
        const int aom_only = !is_rep && (plan.verified[b] || !b_rho);
        memset(thread_acc, 0, (size_t)n_threads * sizeof(aim_4c_atom_bie));
        if (thread_aom_re) {
            memset(thread_aom_re, 0, (size_t)n_threads * aom_mat_len * sizeof(double));
            memset(thread_aom_im, 0, (size_t)n_threads * aom_mat_len * sizeof(double));
        }
        if (b_counts[b] > 0 && (aom_only ? (eng.need_aom && thread_aom_re != NULL) : 1)) {
            aim_4c_bie_worker_ctx wctx;
            wctx.eng = &eng;
            wctx.target_basin = b;
            {
                /* the nucleus of the basin among all the centres of the state (the worker's V_ne loop runs over them) */
                const int32_t real_a0 = basins[b].atom_index;
                wctx.target_atom = (real_a0 >= 0 && real_a0 < density->real_n_atoms && density->real_atom_map)
                                       ? density->real_atom_map[real_a0] : -1;
            }
            wctx.n_pts = (aim_int)b_counts[b];
            wctx.xyz = b_xyz[b];
            wctx.wts = b_wts[b];
            wctx.q_override = NULL;
            wctx.rho1_out = (!aom_only && b_rho) ? b_rho[b] : NULL;
            wctx.pass_mode = aom_only ? AIM_4C_PASS_AOM_ONLY : (b_rho ? 1 : 0);
            wctx.pop_tol = outer_pop_tol;
            wctx.n_threads = n_threads;
            wctx.thread_acc = thread_acc;
            wctx.thread_aom_re = thread_aom_re;
            wctx.thread_aom_im = thread_aom_im;
            aim_parallel_for(use_ctx, (aim_int)b_counts[b], aim_4c_bie_worker, &wctx);
            if (aom_only) {
                wk.n_points_aom_only += (int64_t)b_counts[b];
            } else {
                wk.n_points_density += (int64_t)b_counts[b];
                if (!b_rho && need_2e) wk.n_points_2e += (int64_t)b_counts[b]; /* the unified pass carries the 2e terms */
            }
            if (eng.need_aom && thread_aom_re) wk.n_points_aom += (int64_t)b_counts[b];
        }

        aim_4c_atom_bie *bi = &basin_bie[b];
        int32_t real_a = basins[b].atom_index;
        bi->atom_index = (real_a >= 0 && real_a < density->real_n_atoms && density->real_atom_map)
                             ? density->real_atom_map[real_a] : -1;
        bi->converged = basins[b].converged;
        if (bi->atom_index >= 0 && bi->atom_index < n_atoms) {
            bi->nuclear_charge = density->atomic_Z[bi->atom_index];
            memcpy(bi->center, &density->atom_xyz[3 * bi->atom_index], 3 * sizeof(double));
        } else {
            memcpy(bi->center, basins[b].attractor_xyz, 3 * sizeof(double));
        }
        bi->N = basins[b].N;
        bi->q = bi->nuclear_charge - bi->N;
        memcpy(bi->dipole, basins[b].dipole, 3 * sizeof(double));
        bi->volume = NAN;
        bi->T_dirac = basins[b].G;
        if (is_rep) {
            for (int32_t t = 0; t < n_threads; ++t) {
                bi->V_ne_self  += thread_acc[t].V_ne_self;
                bi->V_ne_other += thread_acc[t].V_ne_other;
                if (!b_rho) {
                    bi->V_ee_coulomb_hartree      += thread_acc[t].V_ee_coulomb_hartree;
                    bi->V_ee_coulomb_xc           += thread_acc[t].V_ee_coulomb_xc;
                    bi->V_ee_gaunt_hartree        += thread_acc[t].V_ee_gaunt_hartree;
                    bi->V_ee_gaunt_xc             += thread_acc[t].V_ee_gaunt_xc;
                    bi->V_ee_breit_retard_hartree += thread_acc[t].V_ee_breit_retard_hartree;
                    bi->V_ee_breit_retard_xc      += thread_acc[t].V_ee_breit_retard_xc;
                }
            }
        } else {
            if (!aom_only) {
                for (int32_t t = 0; t < n_threads; ++t) {
                    bi->V_ne_self  += thread_acc[t].V_ne_self;
                    bi->V_ne_other += thread_acc[t].V_ne_other;
                }
            } else {
                bi->V_ne_self  = basin_bie[rep_b].V_ne_self;
                bi->V_ne_other = basin_bie[rep_b].V_ne_other;
            }
            if (!b_rho) {
                bi->V_ee_coulomb_hartree      = basin_bie[rep_b].V_ee_coulomb_hartree;
                bi->V_ee_coulomb_xc           = basin_bie[rep_b].V_ee_coulomb_xc;
                bi->V_ee_gaunt_hartree        = basin_bie[rep_b].V_ee_gaunt_hartree;
                bi->V_ee_gaunt_xc             = basin_bie[rep_b].V_ee_gaunt_xc;
                bi->V_ee_breit_retard_hartree = basin_bie[rep_b].V_ee_breit_retard_hartree;
                bi->V_ee_breit_retard_xc      = basin_bie[rep_b].V_ee_breit_retard_xc;
            }
        }
        if (!b_rho && (have_ll || have_ss)) {
            if (is_rep && b_counts[b] > 0) {
                aim_4c_bie_worker_ctx mw;
                memset(&mw, 0, sizeof(mw));
                mw.target_basin = b;
                mw.target_atom = basins[b].atom_index;
                mw.n_pts = (aim_int)b_counts[b];
                mw.xyz = b_xyz[b];
                mw.wts = b_wts[b];
                mw.pass_mode = 0;
                mw.pop_tol = outer_pop_tol;
                mw.n_threads = n_threads;
                if (have_ll) aim_4c_masked_pass(use_ctx, &eng_ll, &mw, thread_acc, n_threads,
                                                &bi->V_ee_coulomb_ll_hartree, &bi->V_ee_coulomb_ll_xc);
                if (have_ss) aim_4c_masked_pass(use_ctx, &eng_ss, &mw, thread_acc, n_threads,
                                                &bi->V_ee_coulomb_ss_hartree, &bi->V_ee_coulomb_ss_xc);
                wk.n_points_masked += (int64_t)b_counts[b] * ((have_ll ? 1 : 0) + (have_ss ? 1 : 0));
            } else if (!is_rep) {
                bi->V_ee_coulomb_ll_hartree = basin_bie[rep_b].V_ee_coulomb_ll_hartree;
                bi->V_ee_coulomb_ll_xc      = basin_bie[rep_b].V_ee_coulomb_ll_xc;
                bi->V_ee_coulomb_ss_hartree = basin_bie[rep_b].V_ee_coulomb_ss_hartree;
                bi->V_ee_coulomb_ss_xc      = basin_bie[rep_b].V_ee_coulomb_ss_xc;
            }
        }
        if (basin_aom_re) {
            double *dst_r = basin_aom_re + (size_t)b * aom_mat_len;
            double *dst_i = basin_aom_im + (size_t)b * aom_mat_len;
            for (int32_t t = 0; t < n_threads; ++t) {
                const double *sr = thread_aom_re + (size_t)t * aom_mat_len;
                const double *si = thread_aom_im + (size_t)t * aom_mat_len;
                for (size_t k = 0; k < aom_mat_len; ++k) {
                    dst_r[k] += sr[k];
                    dst_i[k] += si[k];
                }
            }
            for (int32_t p = 0; p < n_act; ++p) {
                for (int32_t q = p + 1; q < n_act; ++q) {
                    size_t pq = (size_t)p * (size_t)n_act + (size_t)q;
                    size_t qp = (size_t)q * (size_t)n_act + (size_t)p;
                    dst_r[qp] = dst_r[pq];
                    dst_i[qp] = -dst_i[pq];
                }
            }
        }
        if (!b_rho || plan.verified[b]) {
            free(b_xyz[b]); free(b_wts[b]);
            b_xyz[b] = NULL; b_wts[b] = NULL;
        }
    }
    if (b_rho) {
        size_t *c_counts = NULL;
        double **c_xyz = NULL, **c_q = NULL;
        int32_t cstat = aim_4c_bie_compress_mol(
            n_basins, b_counts, (const double * const *)b_xyz, (const double * const *)b_wts,
            (const double * const *)b_rho, outer_pop_tol, (size_t)total_pts, &c_counts, &c_xyz, &c_q);
        for (int32_t b = 0; b < n_basins; ++b) {
            free(b_rho[b]); free(b_xyz[b]); free(b_wts[b]);
            b_rho[b] = NULL; b_xyz[b] = NULL; b_wts[b] = NULL;
        }
        free(b_rho);
        if (cstat != AIM_OK) {
            aim_4c_partner_plan_free(&plan);
            free(b_counts); free(b_xyz); free(b_wts);
            free(thread_acc); free(thread_aom_re); free(thread_aom_im);
            free(basin_aom_re); free(basin_aom_im); free(basin_bie);
            aim_4c_bie_engine_free(&eng); free(basins);
            status = cstat; goto cleanup_ctx;
        }
        for (int32_t b = 0; b < n_basins; ++b) wk.n_cells_compressed += (int64_t)c_counts[b];
        for (int32_t b = 0; b < n_basins; ++b) {
            const int32_t rep_b = plan.rep[b];
            aim_4c_atom_bie *bi = &basin_bie[b];
            if (rep_b != b) {
                bi->V_ee_coulomb_hartree      = basin_bie[rep_b].V_ee_coulomb_hartree;
                bi->V_ee_coulomb_xc           = basin_bie[rep_b].V_ee_coulomb_xc;
                bi->V_ee_gaunt_hartree        = basin_bie[rep_b].V_ee_gaunt_hartree;
                bi->V_ee_gaunt_xc             = basin_bie[rep_b].V_ee_gaunt_xc;
                bi->V_ee_breit_retard_hartree = basin_bie[rep_b].V_ee_breit_retard_hartree;
                bi->V_ee_breit_retard_xc      = basin_bie[rep_b].V_ee_breit_retard_xc;
                bi->V_ee_coulomb_ll_hartree   = basin_bie[rep_b].V_ee_coulomb_ll_hartree;
                bi->V_ee_coulomb_ll_xc        = basin_bie[rep_b].V_ee_coulomb_ll_xc;
                bi->V_ee_coulomb_ss_hartree   = basin_bie[rep_b].V_ee_coulomb_ss_hartree;
                bi->V_ee_coulomb_ss_xc        = basin_bie[rep_b].V_ee_coulomb_ss_xc;
            } else if (c_counts[b] > 0u) {
                wk.n_points_2e += (int64_t)c_counts[b];
                wk.n_points_masked += (int64_t)c_counts[b] * ((have_ll ? 1 : 0) + (have_ss ? 1 : 0));
                memset(thread_acc, 0, (size_t)n_threads * sizeof(aim_4c_atom_bie));
                aim_4c_bie_worker_ctx wctx2;
                wctx2.eng = &eng;
                wctx2.target_basin = b;
                wctx2.target_atom = basins[b].atom_index;
                wctx2.n_pts = (aim_int)c_counts[b];
                wctx2.xyz = c_xyz[b];
                wctx2.wts = NULL;
                wctx2.q_override = c_q[b];
                wctx2.rho1_out = NULL;
                wctx2.pass_mode = 2;
                wctx2.pop_tol = outer_pop_tol;
                wctx2.n_threads = n_threads;
                wctx2.thread_acc = thread_acc;
                wctx2.thread_aom_re = NULL;
                wctx2.thread_aom_im = NULL;
                aim_parallel_for(use_ctx, (aim_int)c_counts[b], aim_4c_bie_worker, &wctx2);
                for (int32_t t = 0; t < n_threads; ++t) {
                    bi->V_ee_coulomb_hartree      += thread_acc[t].V_ee_coulomb_hartree;
                    bi->V_ee_coulomb_xc           += thread_acc[t].V_ee_coulomb_xc;
                    bi->V_ee_gaunt_hartree        += thread_acc[t].V_ee_gaunt_hartree;
                    bi->V_ee_gaunt_xc             += thread_acc[t].V_ee_gaunt_xc;
                    bi->V_ee_breit_retard_hartree += thread_acc[t].V_ee_breit_retard_hartree;
                    bi->V_ee_breit_retard_xc      += thread_acc[t].V_ee_breit_retard_xc;
                }
                if (have_ll) aim_4c_masked_pass(use_ctx, &eng_ll, &wctx2, thread_acc, n_threads,
                                                &bi->V_ee_coulomb_ll_hartree, &bi->V_ee_coulomb_ll_xc);
                if (have_ss) aim_4c_masked_pass(use_ctx, &eng_ss, &wctx2, thread_acc, n_threads,
                                                &bi->V_ee_coulomb_ss_hartree, &bi->V_ee_coulomb_ss_xc);
            }
            free(c_xyz[b]); free(c_q[b]);
        }
        free(c_counts); free(c_xyz); free(c_q);
    }
    aim_4c_partner_plan_free(&plan);
    free(b_counts); free(b_xyz); free(b_wts);
    free(thread_acc); free(thread_aom_re); free(thread_aom_im);

    /* Compute AOM localization & delocalization indices lambda(A), delta(A,B) */
    double sum_lam_half_del = 0.0;
    double *F_ab = NULL;
    if (eng.need_aom && density->fixed_number_zero_pair) {
        F_ab = calloc((size_t)n_basins * (size_t)n_basins, sizeof(double));
        if (!F_ab) {
            free(basin_aom_re); free(basin_aom_im); free(basin_bie); free(basins);
            aim_4c_bie_engine_free(&eng);
            status = AIM_ERR_NOMEM; goto cleanup_ctx;
        }
        /* No basin pair contains two electrons. The negative pair covariance
         * for distinct basins and the localization contribution both use N_A N_B. */
        for (int32_t a = 0; a < n_basins; ++a)
            for (int32_t b = 0; b < n_basins; ++b)
                F_ab[(size_t)a * (size_t)n_basins + (size_t)b] = basin_bie[a].N * basin_bie[b].N;
    } else if (eng.need_aom) {
        F_ab = (double *)calloc((size_t)n_basins * (size_t)n_basins, sizeof(double));
        double *MA_re = n_act > 0 ? (double *)calloc((size_t)n_basins * aom_mat_len, sizeof(double)) : NULL;
        double *MA_im = n_act > 0 ? (double *)calloc((size_t)n_basins * aom_mat_len, sizeof(double)) : NULL;
        const int32_t nk = eng.n_k2_act;
        const size_t nk2 = nk > 0 ? ((size_t)nk * (size_t)nk) : 1u;
        double *CA_re = (nk > 0 && eng.n_k2_nz > 0) ? (double *)calloc((size_t)n_basins * nk2, sizeof(double)) : NULL;
        double *CA_im = (nk > 0 && eng.n_k2_nz > 0) ? (double *)calloc((size_t)n_basins * nk2, sizeof(double)) : NULL;
        if (!F_ab || (n_act > 0 && (!MA_re || !MA_im)) || (CA_re == NULL && nk > 0 && eng.n_k2_nz > 0)) {
            free(F_ab); free(MA_re); free(MA_im); free(CA_re); free(CA_im);
            free(basin_aom_re); free(basin_aom_im); free(basin_bie);
            aim_4c_bie_engine_free(&eng); free(basins);
            status = AIM_ERR_NOMEM; goto cleanup_ctx;
        }
        if (n_act > 0) {
            for (int32_t b = 0; b < n_basins; ++b) {
                const double *sr = basin_aom_re + (size_t)b * aom_mat_len;
                const double *si = basin_aom_im + (size_t)b * aom_mat_len;
                double *mr = MA_re + (size_t)b * aom_mat_len;
                double *mi = MA_im + (size_t)b * aom_mat_len;
                for (int32_t p = 0; p < n_act; ++p) {
                    for (int32_t r = 0; r < n_act; ++r) {
                        double dr = eng.d_dense_re[(size_t)p * (size_t)n_act + (size_t)r];
                        double di = eng.d_dense_im[(size_t)p * (size_t)n_act + (size_t)r];
                        if (dr == 0.0 && di == 0.0) continue;
                        for (int32_t q = 0; q < n_act; ++q) {
                            double sqr = sr[(size_t)r * (size_t)n_act + (size_t)q];
                            double sqi = si[(size_t)r * (size_t)n_act + (size_t)q];
                            mr[(size_t)p * (size_t)n_act + (size_t)q] += dr * sqr - di * sqi;
                            mi[(size_t)p * (size_t)n_act + (size_t)q] += dr * sqi + di * sqr;
                        }
                    }
                }
                if (CA_re) {
                    double *cr = CA_re + (size_t)b * nk2;
                    double *ci = CA_im + (size_t)b * nk2;
                    for (size_t nz = 0; nz < eng.n_k2_nz; ++nz) {
                        const aim_4c_k2_nz *knz = &eng.k2_nz[nz];
                        int32_t pu = density->k2_act_spinors[knz->u];
                        int32_t pv = density->k2_act_spinors[knz->v];
                        double svr = sr[(size_t)pu * (size_t)n_act + (size_t)pv];
                        double svi = si[(size_t)pu * (size_t)n_act + (size_t)pv];
                        size_t xy = (size_t)knz->x * (size_t)nk + (size_t)knz->y;
                        cr[xy] += knz->lr * svr - knz->li * svi;
                        ci[xy] += knz->lr * svi + knz->li * svr;
                    }
                }
            }
            /* basin pairs that the certified group maps onto each other have the same F(A, B): one pair of each orbit is
             * summed, the others copy it (aim_sym_pair_map; obs.partner_rotation off sums every pair) */
            aim_sym_pair_map pm;
            memset(&pm, 0, sizeof(pm));
            int have_pm = 0;
            int64_t n_pair_sums = 0;
            if (pair_orbits_ok && aim_ctx_param_i64_or(use_ctx, "obs.partner_rotation", 1) != 0) {
                aim_sym_group gp;
                double *pc = (double *)malloc((size_t)n_basins * 3u * sizeof(double));
                if (pc && aim_sym_get_4c(use_ctx, density, &gp) == AIM_OK) {
                    for (int32_t b = 0; b < n_basins; ++b) memcpy(pc + 3 * b, basins[b].attractor_xyz, 3u * sizeof(double));
                    have_pm = gp.n_ops > 1 && aim_sym_pair_map_build(&gp, n_basins, pc, &pm) == AIM_OK;
                    aim_sym_group_free(&gp);
                }
                free(pc);
            }
            for (int32_t a = 0; a < n_basins; ++a) {
                for (int32_t b = a; b < n_basins; ++b) {
                    if (have_pm && !pm.is_rep[(size_t)a * (size_t)n_basins + (size_t)b]) continue;
                    ++n_pair_sums;
                    const double *mar = MA_re + (size_t)a * aom_mat_len, *mai = MA_im + (size_t)a * aom_mat_len;
                    const double *mbr = MA_re + (size_t)b * aom_mat_len, *mbi = MA_im + (size_t)b * aom_mat_len;
                    double tr = 0.0;
                    for (int32_t p = 0; p < n_act; ++p) {
                        for (int32_t q = 0; q < n_act; ++q) {
                            size_t pq = (size_t)p * (size_t)n_act + (size_t)q;
                            size_t qp = (size_t)q * (size_t)n_act + (size_t)p;
                            tr += mar[pq] * mbr[qp] - mai[pq] * mbi[qp];
                        }
                    }
                    if (CA_re) {
                        const double *cr = CA_re + (size_t)a * nk2, *ci = CA_im + (size_t)a * nk2;
                        const double *sbr = basin_aom_re + (size_t)b * aom_mat_len;
                        const double *sbi = basin_aom_im + (size_t)b * aom_mat_len;
                        for (int32_t x = 0; x < nk; ++x) {
                            int32_t px = density->k2_act_spinors[x];
                            for (int32_t y = 0; y < nk; ++y) {
                                int32_t py = density->k2_act_spinors[y];
                                size_t xy = (size_t)x * (size_t)nk + (size_t)y;
                                size_t pxy = (size_t)px * (size_t)n_act + (size_t)py;
                                tr -= cr[xy] * sbr[pxy] - ci[xy] * sbi[pxy];
                            }
                        }
                    }
                    F_ab[(size_t)a * (size_t)n_basins + (size_t)b] = tr;
                    F_ab[(size_t)b * (size_t)n_basins + (size_t)a] = tr;
                }
            }
            if (have_pm) {
                for (int32_t a = 0; a < n_basins; ++a) {
                    for (int32_t b = a + 0; b < n_basins; ++b) {
                        const size_t ab = (size_t)a * (size_t)n_basins + (size_t)b;
                        if (pm.is_rep[ab]) continue;
                        const double v = F_ab[(size_t)pm.rep_a[ab] * (size_t)n_basins + (size_t)pm.rep_b[ab]];
                        F_ab[ab] = v;
                        F_ab[(size_t)b * (size_t)n_basins + (size_t)a] = v;
                    }
                }
            }
            aim_sym_work_add(use_ctx, AIM_SYM_WORK_PAIRS, n_pair_sums);
            aim_sym_pair_map_free(&pm);
        }
        free(MA_re); free(MA_im); free(CA_re); free(CA_im);
    }
    if (F_ab) {
        for (int32_t a = 0; a < n_basins; ++a) {
            basin_bie[a].lambda_loc = F_ab[(size_t)a * (size_t)n_basins + (size_t)a];
            for (int32_t b = 0; b < n_basins; ++b) {
                sum_lam_half_del += F_ab[(size_t)a * (size_t)n_basins + (size_t)b];
            }
        }
    } else {
        for (int32_t b = 0; b < n_basins; ++b) basin_bie[b].lambda_loc = NAN;
        sum_lam_half_del = NAN;
    }

    free(basin_aom_re); free(basin_aom_im);
    const int32_t eng_need_aom = eng.need_aom;
    const int32_t eng_need_coul = eng.need_coul;
    const int32_t eng_need_gaunt = eng.need_gaunt;
    const int32_t eng_need_breit = eng.need_breit;
    int32_t ref_vee_exact = 1;
    double ref_vee_c = 0.0, ref_vee_g = 0.0, ref_vee_b = 0.0;
    int32_t reference_status = AIM_OK;
    if (eng_need_coul || eng_need_gaunt || eng_need_breit) {
        reference_status = aim_4c_mol_ref_2e(use_ctx, density, &eng, outer_pop_tol, 1,
                                     &ref_vee_exact, &ref_vee_c, &ref_vee_g, &ref_vee_b,
                                     NULL, NULL, NULL, NULL, NULL, NULL, NULL);
        if (reference_status != AIM_OK && reference_status != AIM_ERR_CONVERGE) {
            status = reference_status;
            aim_4c_bie_engine_free(&eng);
            free(F_ab);
            free(basin_bie); free(basins);
            goto cleanup_ctx;
        }
    }
    aim_4c_bie_engine_free(&eng);
    double ref_ll = NAN, ref_ss = NAN;
    for (int k = 0; k < 2 && nplan.status == 1; ++k) {
        aim_4c_bie_engine *me = k == 0 ? &eng_ll : &eng_ss;
        if (!(k == 0 ? have_ll : have_ss)) continue;
        int32_t ex = 1;
        double mc = 0.0, mg = 0.0, mb = 0.0;
        int32_t ms = aim_4c_mol_ref_2e(use_ctx, density, me, outer_pop_tol, 1, &ex, &mc, &mg, &mb,
                                       NULL, NULL, NULL, NULL, NULL, NULL, NULL);
        if (ms != AIM_OK && ms != AIM_ERR_CONVERGE) {
            nplan.status = -1;
            (void)snprintf(nplan.reason, sizeof(nplan.reason), "masked_reference_failed");
        } else if (k == 0) {
            if (ex != 0) ref_ll = mc;
        } else {
            if (ex != 0) ref_ss = mc;
        }
    }
    aim_4c_bie_engine_free(&eng_ll);
    aim_4c_bie_engine_free(&eng_ss);

    int32_t bk_topo_ok = bk_status == AIM_OK && bk_rep.n_unconverged_basins == 0;

    uint8_t *nuc_seen = (uint8_t *)calloc((size_t)(n_atoms > 0 ? n_atoms : 1), sizeof(uint8_t));
    if (!nuc_seen) {
        free(F_ab); free(basin_bie); free(basins);
        status = AIM_ERR_NOMEM; goto cleanup_ctx;
    }
    int32_t n_nna = 0;
    for (int32_t b = 0; b < n_basins; ++b) {
        int32_t a = basin_bie[b].atom_index;
        if (a < 0 || a >= n_atoms || nuc_seen[a]) ++n_nna;
        else nuc_seen[a] = 1;
    }
    free(nuc_seen);
    if (n_nna > max_atoms - n_atoms ||
        (delta_ab_out && (size_t)(n_atoms + n_nna) > SIZE_MAX / sizeof(double) / (size_t)(n_atoms + n_nna))) {
        free(F_ab); free(basin_bie); free(basins);
        status = AIM_ERR_RANGE; goto cleanup_ctx;
    }
    const int32_t n_out = n_atoms + n_nna;

    for (int32_t b = 0; b < n_basins; ++b) {
        aim_4c_atom_bie *bi = &basin_bie[b];
        if (bi->atom_index >= 0 && bi->atom_index < n_atoms) {
            bi->V_nn_half = aim_4c_vnn_half_atom(density, bi->atom_index);
        }
        bi->V_ne_total = bi->V_ne_self + bi->V_ne_other;
        bi->V_ee_coulomb_total = bi->V_ee_coulomb_hartree + bi->V_ee_coulomb_xc;
        bi->V_ee_gaunt_total   = bi->V_ee_gaunt_hartree   + bi->V_ee_gaunt_xc;
        bi->V_ee_breit_retard_total = bi->V_ee_breit_retard_hartree + bi->V_ee_breit_retard_xc;
        bi->V_ee_breit_total = bi->V_ee_gaunt_total + bi->V_ee_breit_retard_total;
        bi->E_coulomb = bi->T_dirac + bi->V_ne_total + bi->V_nn_half + bi->V_ee_coulomb_total;
        bi->E_dcg     = bi->E_coulomb + bi->V_ee_gaunt_total;
        bi->E_dcb     = bi->E_coulomb + bi->V_ee_breit_total;
        if (!have_ll) { bi->V_ee_coulomb_ll_hartree = NAN; bi->V_ee_coulomb_ll_xc = NAN; }
        if (!have_ss) { bi->V_ee_coulomb_ss_hartree = NAN; bi->V_ee_coulomb_ss_xc = NAN; }
        aim_4c_native_finish_atom(density, &nplan, bi);
    }

    memset(atoms_out, 0, (size_t)n_out * sizeof(aim_4c_atom_bie));
    int32_t *nuc_has_basin = (int32_t *)calloc((size_t)n_atoms, sizeof(int32_t));
    int32_t *basin_slot = (int32_t *)malloc((size_t)n_basins * sizeof(int32_t));
    if (!nuc_has_basin || !basin_slot) {
        free(nuc_has_basin); free(basin_slot);
        free(F_ab); free(basin_bie); free(basins);
        status = AIM_ERR_NOMEM; goto cleanup_ctx;
    }
    for (int32_t a = 0; a < n_atoms; ++a) {
        double vnn = aim_4c_vnn_half_atom(density, a);
        atoms_out[a].atom_index = a;
        atoms_out[a].converged = bk_topo_ok ? 1 : 0;
        atoms_out[a].nuclear_charge = density->atomic_Z[a];
        atoms_out[a].q = density->atomic_Z[a];
        memcpy(atoms_out[a].center, &density->atom_xyz[3 * a], 3 * sizeof(double));
        atoms_out[a].volume = NAN;
        atoms_out[a].V_nn_half = vnn;
        atoms_out[a].E_coulomb = vnn;
        atoms_out[a].E_dcg = vnn;
        atoms_out[a].E_dcb = vnn;
        atoms_out[a].lambda_loc = eng_need_aom ? 0.0 : NAN;
        atoms_out[a].V_ee_coulomb_ll_hartree = have_ll ? 0.0 : NAN;
        atoms_out[a].V_ee_coulomb_ll_xc = have_ll ? 0.0 : NAN;
        atoms_out[a].V_ee_coulomb_ss_hartree = have_ss ? 0.0 : NAN;
        atoms_out[a].V_ee_coulomb_ss_xc = have_ss ? 0.0 : NAN;
        aim_4c_native_finish_atom(density, &nplan, &atoms_out[a]);
    }
    int32_t nna_pos = n_atoms;
    for (int32_t b = 0; b < n_basins; ++b) {
        int32_t a = basin_bie[b].atom_index;
        if (a >= 0 && a < n_atoms && !nuc_has_basin[a]) {
            atoms_out[a] = basin_bie[b];
            nuc_has_basin[a] = 1;
            basin_slot[b] = a;
        } else {
            if (a >= 0 && a < n_atoms) {
                double dvnn = basin_bie[b].V_nn_half;
                basin_bie[b].nuclear_charge = 0.0;
                basin_bie[b].q = -basin_bie[b].N;
                basin_bie[b].V_nn_half = 0.0;
                basin_bie[b].E_coulomb -= dvnn;
                basin_bie[b].E_dcg -= dvnn;
                basin_bie[b].E_dcb -= dvnn;
                if (isfinite(basin_bie[b].E_native)) {
                    basin_bie[b].E_native -= dvnn + basin_bie[b].V_ss_model_half;
                    basin_bie[b].V_ss_model_half = 0.0;
                }
            }
            basin_bie[b].atom_index = -1;
            atoms_out[nna_pos] = basin_bie[b];
            basin_slot[b] = nna_pos++;
        }
    }
    if (errors_out) {
        for (int32_t b = 0; b < n_basins; ++b) {
            int32_t slot = basin_slot[b];
            if (slot < 0) continue;
            errors_out[slot].radial_error_N = basins[b].estimated_error[0];
            errors_out[slot].radial_error_L = 0.0; /* G and K are the same Dirac trace. */
            errors_out[slot].n_points = basins[b].n_streams;
            errors_out[slot].n_unconverged_panels = basins[b].converged ? 0 : 1;
        }
    }
    if (delta_ab_out) {
        memset(delta_ab_out, 0, (size_t)n_out * (size_t)n_out * sizeof(double));
        if (F_ab) {
            for (int32_t b1 = 0; b1 < n_basins; ++b1) {
                int32_t s1 = basin_slot[b1];
                if (s1 < 0 || s1 >= n_out) continue;
                for (int32_t b2 = 0; b2 < n_basins; ++b2) {
                    int32_t s2 = basin_slot[b2];
                    if (s2 < 0 || s2 >= n_out || s1 == s2) continue;
                    delta_ab_out[(size_t)s1 * (size_t)n_out + (size_t)s2] +=
                        2.0 * F_ab[(size_t)b1 * (size_t)n_basins + (size_t)b2];
                }
            }
        }
    }
    free(F_ab);

    double ref_N = 0.0, ref_T = 0.0, ref_Vne = 0.0, ref_dip[3] = {0.0, 0.0, 0.0};
    status = aim_4c_mol_ref_1e(use_ctx, density, &ref_N, &ref_T, &ref_Vne, ref_dip);
    if (status != AIM_OK) {
        free(basin_slot);
        free(nuc_has_basin); free(basin_bie); free(basins);
        goto cleanup_ctx;
    }

    double sum_N = 0.0, sum_T = 0.0, sum_Vne = 0.0, sum_Vnn = 0.0;
    double sum_Coul = 0.0, sum_Gaunt = 0.0, sum_Bret = 0.0, sum_Btot = 0.0;
    double sum_Ec = 0.0, sum_Edcg = 0.0, sum_Edcb = 0.0;
    double sum_vee_native = 0.0, sum_E_native = 0.0;
    double sum_dip[3] = {0.0, 0.0, 0.0};
    for (int32_t b = 0; b < n_basins; ++b) {
        const aim_4c_atom_bie *bi = &basin_bie[b];
        sum_vee_native += bi->V_ee_native;
        sum_E_native   += bi->E_native;
        sum_N    += bi->N;
        sum_T    += bi->T_dirac;
        sum_Vne  += bi->V_ne_total;
        sum_Vnn  += bi->V_nn_half;
        sum_Coul += bi->V_ee_coulomb_total;
        sum_Gaunt+= bi->V_ee_gaunt_total;
        sum_Bret += bi->V_ee_breit_retard_total;
        sum_Btot += bi->V_ee_breit_total;
        sum_Ec   += bi->E_coulomb;
        sum_Edcg += bi->E_dcg;
        sum_Edcb += bi->E_dcb;
        for (int32_t k = 0; k < 3; ++k) {
            sum_dip[k] += bi->dipole[k] - bi->N * bi->center[k];
        }
    }
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (!nuc_has_basin[a]) {
            double vnn_a = atoms_out[a].V_nn_half;
            sum_Vnn  += vnn_a;
            sum_Ec   += vnn_a;
            sum_Edcg += vnn_a;
            sum_Edcb += vnn_a;
            sum_E_native += atoms_out[a].E_native;
        }
    }
    /* CONVENTIONS.md K3. A nucleus that owns no attractor lies inside the basin of the attractor that the steepest
     * ascent from it reaches. Its charge and its nuclear terms (the repulsion and the host small-small model) move to
     * that basin, which is then multi-nuclear; its own row keeps only the nucleus, with no population and no energy.
     * A nucleus that cannot be shown to lie in one basin is not assigned and keeps its terms (host_basin < 0). The
     * sums above are those of the rows before the move and are unchanged by it. */
    {
        int32_t *owns = (int32_t *)calloc((size_t)(n_atoms > 0 ? n_atoms : 1), sizeof(int32_t));
        double *att_xyz = (double *)malloc(3u * (size_t)n_basins * sizeof(double));
        int32_t *host = (int32_t *)calloc((size_t)(n_atoms > 0 ? n_atoms : 1), sizeof(int32_t));
        if (!owns || !att_xyz || !host) {
            free(owns); free(att_xyz); free(host); free(basin_slot);
            free(nuc_has_basin); free(basin_bie); free(basins);
            status = AIM_ERR_NOMEM; goto cleanup_ctx;
        }
        /* a centre of either sign without an attractor of its own is held (an external point charge may be negative);
         * only a ghost, which has no charge, keeps its own row */
        for (int32_t a = 0; a < n_atoms; ++a) owns[a] = nuc_has_basin[a] || !(fabs(density->atomic_Z[a]) > 0.0);
        for (int32_t b = 0; b < n_basins; ++b) memcpy(att_xyz + 3u * (size_t)b, basins[b].attractor_xyz, 3u * sizeof(double));
        const int32_t hrc = aim_flow_nucleus_hosts(&src, n_basins, att_xyz, n_atoms, density->atom_xyz, owns, host);
        if (hrc != AIM_OK) {
            free(owns); free(att_xyz); free(host); free(basin_slot);
            free(nuc_has_basin); free(basin_bie); free(basins);
            status = hrc; goto cleanup_ctx;
        }
        int32_t n_unassigned = 0, n_held = 0;
        for (int32_t a = 0; a < n_atoms; ++a) {
            if (owns[a]) continue;
            if (host[a] < 0) { atoms_out[a].host_basin = -1; ++n_unassigned; continue; }
            ++n_held;
            aim_4c_atom_bie *h = &atoms_out[basin_slot[host[a]]];
            aim_4c_atom_bie *m = &atoms_out[a];
            h->nuclear_charge += density->atomic_Z[a];
            h->q = h->nuclear_charge - h->N;
            h->V_nn_half += m->V_nn_half;
            h->E_coulomb += m->E_coulomb;
            h->E_dcg += m->E_dcg;
            h->E_dcb += m->E_dcb;
            if (isfinite(h->E_native) && isfinite(m->E_native)) {
                h->E_native += m->E_native;
                h->V_ss_model_half += m->V_ss_model_half;
                m->E_native = 0.0;
                m->V_ss_model_half = 0.0;
            }
            m->nuclear_charge = 0.0;
            m->q = 0.0;
            m->V_nn_half = 0.0;
            m->E_coulomb = 0.0;
            m->E_dcg = 0.0;
            m->E_dcb = 0.0;
            m->host_basin = basin_slot[host[a]] + 1;
            m->converged = h->converged;
        }
        /* A nucleus that a basin holds is a state to report, not a failure of the integration: the flow flags it, and
         * nothing else is wrong when that is all it flags and every such nucleus has its basin. Anything else the flow
         * flagged, and any nucleus left unassigned, still makes the result a warning. */
        if (!bk_topo_ok && n_held > 0 && n_unassigned == 0 && bk_status == AIM_ERR_CONVERGE &&
            bk_rep.n_unconverged_basins == 0 && (bk_rep.status_flags & ~AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR) == 0) {
            bk_topo_ok = 1;
        }
        free(owns); free(att_xyz); free(host);
    }
    free(basin_slot);
    free(nuc_has_basin);
    const double pop_tol = outer_pop_tol;
    const double res_N = sum_N - ref_N;
    const double res_T = sum_T - ref_T;
    const double res_Vne = sum_Vne - ref_Vne;
    const double res_Vee_c = eng_need_coul ? (sum_Coul - ref_vee_c) : 0.0;
    const double res_Vee_g = eng_need_gaunt ? (sum_Gaunt - ref_vee_g) : 0.0;
    const double res_Vee_b = eng_need_breit ? (sum_Bret - ref_vee_b) : 0.0;
    const double tol_N = fmax(1e-5, 4.0 * (double)n_basins * pop_tol);
    const double tol_T = fmax(1e-4, 8.0 * pop_tol * fmax(1.0, fabs(ref_T)));
    const double tol_V = fmax(1e-4, 8.0 * pop_tol * fmax(1.0, fabs(ref_Vne)));
    const double tol_Vee_c = fmax(1e-4, 8.0 * pop_tol * fmax(1.0, fabs(ref_vee_c)));
    const double tol_Vee_g = fmax(1e-5, 8.0 * pop_tol * fmax(1.0, fabs(ref_vee_g)));
    const double tol_Vee_b = fmax(1e-6, 8.0 * pop_tol * fmax(1.0, fabs(ref_vee_b)));
    const int32_t metric_closure_ok = (fabs(res_N) <= tol_N) && (fabs(res_T) <= tol_T) && (fabs(res_Vne) <= tol_V) &&
                                      (!eng_need_coul || fabs(res_Vee_c) <= tol_Vee_c) &&
                                      (!eng_need_gaunt || fabs(res_Vee_g) <= tol_Vee_g) &&
                                      (!eng_need_breit || fabs(res_Vee_b) <= tol_Vee_b);
    const int32_t closure_ok = metric_closure_ok && bk_topo_ok && reference_status == AIM_OK;

    if (report_out) {
        memset(report_out, 0, sizeof(*report_out));
        report_out->xc_tier = density->xc_tier;
        report_out->n_atoms = n_atoms;
        report_out->n_basins = n_basins;
        report_out->n_unconverged_basins = bk_rep.n_unconverged_basins;
        report_out->n_sample_points = (int32_t)(total_pts > INT32_MAX ? INT32_MAX : total_pts);
        report_out->finite_nucleus = has_finite_nuc;
        report_out->closure_verified = closure_ok;
        report_out->sum_N = sum_N;
        report_out->sum_T_dirac = sum_T;
        report_out->sum_V_ne = sum_Vne;
        report_out->sum_V_nn = sum_Vnn;
        report_out->sum_V_ee_coulomb = sum_Coul;
        report_out->sum_V_ee_gaunt = sum_Gaunt;
        report_out->sum_V_ee_breit_retard = sum_Bret;
        report_out->sum_V_ee_breit_total = sum_Btot;
        report_out->sum_E_coulomb = sum_Ec;
        report_out->sum_E_dcg = sum_Edcg;
        report_out->sum_E_dcb = sum_Edcb;
        report_out->sum_lambda_plus_half_delta = sum_lam_half_del;
        memcpy(report_out->sum_dipole, sum_dip, 3u * sizeof(double));
        report_out->ref_N = ref_N;
        report_out->ref_T_dirac = ref_T;
        report_out->ref_V_ne = ref_Vne;
        memcpy(report_out->ref_dipole, ref_dip, 3u * sizeof(double));
        report_out->ref_energy_total = isfinite(density->state_energy) ? density->state_energy : density->total_energy;
        report_out->closure_residual_N = res_N;
        report_out->closure_residual_T_dirac = res_T;
        report_out->closure_residual_V_ne = res_Vne;
        report_out->ref_V_ee_exact_analytical = ref_vee_exact;
        report_out->ref_V_ee_coulomb = ref_vee_c;
        report_out->ref_V_ee_gaunt = ref_vee_g;
        report_out->ref_V_ee_breit_retard = ref_vee_b;
        report_out->ref_V_ee_breit_total = ref_vee_g + ref_vee_b;
        report_out->closure_residual_V_ee_coulomb = res_Vee_c;
        report_out->closure_residual_V_ee_gaunt = res_Vee_g;
        report_out->closure_residual_V_ee_breit_retard = res_Vee_b;
        aim_4c_native_finish_report(density, &nplan, ref_vee_exact, ref_T, ref_Vne, ref_vee_c, ref_vee_g, ref_vee_b, ref_ll, ref_ss,
                                    sum_vee_native, sum_E_native, report_out);
    }

    free(basin_bie);
    free(basins);
    status = closure_ok ? AIM_OK : AIM_ERR_CONVERGE;

cleanup_ctx:
    aim_4c_bie_engine_free(&eng_ll);
    aim_4c_bie_engine_free(&eng_ss);
    if (own_sym_state) aim_sym_state_clear(use_ctx);
    if (work_out) *work_out = wk;
    use_ctx->kinetic_eval = saved_kin;
    use_ctx->kinetic_user = saved_kin_user;
    use_ctx->kinetic_n_scratch = saved_kin_scratch;
    use_ctx->has_guide = saved_has_guide;
    use_ctx->guide = saved_guide;
    if (auto_mad) aim_multipole_approx_density_destroy(auto_mad);
    if (own_ctx) aim_ctx_destroy(own_ctx);
    return status;
}

AIM_INTERNAL int32_t aim_wfx_4c_bie_basin_errors(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    const aim_4c_bie_options *options,
    int32_t max_atoms,
    aim_4c_atom_bie *atoms_out,
    double *delta_ab_out,
    aim_4c_bie_report *report_out,
    aim_basin_error *errors_out)
{
    return aim_wfx_4c_bie_basin_errors_work(ctx, density, options, max_atoms, atoms_out, delta_ab_out, report_out,
                                            errors_out, NULL);
}

int32_t aim_wfx_4c_bie(
    aim_ctx *ctx, const aim_wfx_4c_density *density, const aim_4c_bie_options *options,
    int32_t max_atoms, aim_4c_atom_bie *atoms_out, double *delta_ab_out, aim_4c_bie_report *report_out)
{
    return aim_wfx_4c_bie_basin_errors(ctx, density, options, max_atoms, atoms_out, delta_ab_out, report_out, NULL);
}
