/*
 * aim_observables.c — Complete Pointwise Field Observatory, Exact AOM Localization /
 *                     Delocalization (lambda / delta), & Energy-Tied Ring Aromaticity
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

/* -------------------------------------------------------------------------
 * 1. Pointwise Real-Space Field Observatory (Bader / TOPOND / critic2 / Multiwfn / AIM)
 * ------------------------------------------------------------------------- */

typedef struct aim_obs_batch_job {
    const aim_wfn         *wfn;
    aim_int                n_pts;
    const double          *xyz_pts;
    const double          *esp_vals;
    aim_point_observables *out;
    unsigned char         *failed;
    void                *(*alloc)(size_t);
} aim_obs_batch_job;

static void aim_obs_batch_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_obs_batch_job *jb = (aim_obs_batch_job *)arg;
    const aim_wfn *wfn = jb->wfn;
    const int32_t nao = wfn->nao;
    const int32_t nno = wfn->n_no;
    const int32_t ncomp3 = AIM_AO_JET_NCOMP(3); /* 20 */
    const int has_im = (wfn->mo_C_im != NULL);

    void *(*afn)(size_t) = jb->alloc ? jb->alloc : malloc;
    size_t n_ao_d = (size_t)ncomp3 * (size_t)(nao > 0 ? nao : 1);
    double *ao_buf = (double *)afn(n_ao_d * sizeof(double));
    if (!ao_buf) {
        for (aim_int p = begin; p < end; ++p) jb->failed[p] = 1;
        return;
    }

    /* Order-3 jet indices (AIM_AO_JET_INDEX(lx, ly, lz)):
     * 0:1
     * 1:x 2:y 3:z
     * 4:xx 5:xy 6:xz 7:yy 8:yz 9:zz
     * 10:xxx 11:xxy 12:xxz 13:xyy 14:xyz 15:xzz 16:yyy 17:yyz 18:yzz 19:zzz */
    const double tf_pref = 0.3 * pow(3.0 * AIM_PI * AIM_PI, 2.0 / 3.0);
    const double rdg_pref = 2.0 * pow(3.0 * AIM_PI * AIM_PI, 1.0 / 3.0);

    for (aim_int p = begin; p < end; ++p) {
        const double *r = jb->xyz_pts + 3 * p;
        aim_point_observables ob;
        memset(&ob, 0, sizeof(ob));
        ob.ellipticity = NAN;
        ob.bond_metallicity = NAN;
        ob.esp = jb->esp_vals ? jb->esp_vals[p] : NAN;

        if (aim_eval_ao_jet(wfn, r, 3, ao_buf) != AIM_OK) {
            jb->failed[p] = 1;
            continue;
        }

        double rho = 0.0;
        double g[3] = {0.0, 0.0, 0.0};
        double h[3][3] = {{0.0}};
        double G_val = 0.0, K_val = 0.0;
        double j_pm[3] = {0.0, 0.0, 0.0};
        double sig[3][3] = {{0.0}};
        double f_ehr[3] = {0.0, 0.0, 0.0};
        double u_g[3] = {0.0, 0.0, 0.0};
        double g_par = 0.0;

        /* Contract a bounded block of orbitals at once. AO jets are stored as
         * [component][AO], so this is C[MO,AO] * AO_jet^T[AO,component]. */
        enum { AIM_OBS_MO_BATCH = 16, AIM_OBS_JET_COMPONENTS = 20 };
        double mo_jet_re[AIM_OBS_MO_BATCH * AIM_OBS_JET_COMPONENTS];
        double mo_jet_im[AIM_OBS_MO_BATCH * AIM_OBS_JET_COMPONENTS];
        static const int map_h[3][3] = {{4, 5, 6}, {5, 7, 8}, {6, 8, 9}};
        for (int32_t first = 0; first < nno; first += AIM_OBS_MO_BATCH) {
            int32_t count = nno - first;
            if (count > AIM_OBS_MO_BATCH) count = AIM_OBS_MO_BATCH;
            int32_t lrc = aim_dgemm(0, 1, count, AIM_OBS_JET_COMPONENTS, nao, 1.0,
                                    wfn->no_C + (size_t)first * (size_t)nao,
                                    ao_buf, 0.0, mo_jet_re);
            memset(mo_jet_im, 0, (size_t)count * AIM_OBS_JET_COMPONENTS * sizeof(double));
            if (lrc == AIM_OK && has_im)
                lrc = aim_dgemm(0, 1, count, AIM_OBS_JET_COMPONENTS, nao, 1.0,
                                wfn->mo_C_im + (size_t)first * (size_t)nao,
                                ao_buf, 0.0, mo_jet_im);
            if (lrc != AIM_OK) {
                jb->failed[p] = 1;
                break;
            }
            for (int32_t ib = 0; ib < count; ++ib) {
                int32_t i = first + ib;
                double occ = wfn->no_occ[i];
                if (occ == 0.0) continue;
                const double *q_re = mo_jet_re + (size_t)ib * AIM_OBS_JET_COMPONENTS;
                const double *q_im = mo_jet_im + (size_t)ib * AIM_OBS_JET_COMPONENTS;

            rho += occ * (q_re[0] * q_re[0] + q_im[0] * q_im[0]);
            for (int a = 0; a < 3; ++a) {
                int ia = 1 + a;
                g[a] += 2.0 * occ * (q_re[0] * q_re[ia] + q_im[0] * q_im[ia]);
                G_val += 0.5 * occ * (q_re[ia] * q_re[ia] + q_im[ia] * q_im[ia]);
                if (has_im) {
                    j_pm[a] += occ * (q_re[0] * q_im[ia] - q_im[0] * q_re[ia]);
                }
            }

            double lap_psi_re = q_re[4] + q_re[7] + q_re[9];
            double lap_psi_im = q_im[4] + q_im[7] + q_im[9];
            K_val += -0.5 * occ * (q_re[0] * lap_psi_re + q_im[0] * lap_psi_im);

            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    int hab = map_h[a][b];
                    int ia = 1 + a, ib_hess = 1 + b;
                    h[a][b] += 2.0 * occ * (q_re[0] * q_re[hab] + q_im[0] * q_im[hab] +
                                            q_re[ia] * q_re[ib_hess] + q_im[ia] * q_im[ib_hess]);
                    /* Bader (1990 Eq. 6.26): sigma_{ab} = (1/2) sum n_i Re(psi^* d_ab psi - (d_a psi^*)(d_b psi)) */
                    sig[a][b] += 0.5 * occ * ((q_re[0] * q_re[hab] + q_im[0] * q_im[hab]) -
                                               (q_re[ia] * q_re[ib_hess] + q_im[ia] * q_im[ib_hess]));
                }
            }

            /* d_a(lap psi): x->{xxx(10),xyy(13),xzz(15)}, y->{xxy(11),yyy(16),yzz(18)}, z->{xxz(12),yyz(17),zzz(19)} */
            double d_lap_re[3] = {
                q_re[10] + q_re[13] + q_re[15],
                q_re[11] + q_re[16] + q_re[18],
                q_re[12] + q_re[17] + q_re[19]
            };
            double d_lap_im[3] = {
                q_im[10] + q_im[13] + q_im[15],
                q_im[11] + q_im[16] + q_im[18],
                q_im[12] + q_im[17] + q_im[19]
            };
            for (int a = 0; a < 3; ++a) {
                int ia = 1 + a;
                f_ehr[a] += -0.5 * occ * (
                    (q_re[0] * d_lap_re[a] + q_im[0] * d_lap_im[a]) -
                    (q_re[ia] * lap_psi_re + q_im[ia] * lap_psi_im));
            }
            }
        }
        if (jb->failed[p]) continue;

        /* Add <EDF> core density + gradient + Hessian when present */
        for (int32_t ie = 0; ie < wfn->n_edf; ++ie) {
            const aim_edf_term *et = &wfn->edf_terms[ie];
            double dx = r[0] - et->center[0];
            double dy = r[1] - et->center[1];
            double dz = r[2] - et->center[2];
            double r2 = dx * dx + dy * dy + dz * dz;
            if (et->alpha * r2 > 2000.0) continue;
            double e0 = exp(-et->alpha * r2);
            double c = et->coeff * e0;
            int lx = et->exp_xyz[0], ly = et->exp_xyz[1], lz = et->exp_xyz[2];
            double px = (lx == 0) ? 1.0 : pow(dx, (double)lx);
            double py = (ly == 0) ? 1.0 : pow(dy, (double)ly);
            double pz = (lz == 0) ? 1.0 : pow(dz, (double)lz);
            double a2 = 2.0 * et->alpha;
            double fx0 = px, fy0 = py, fz0 = pz;
            double fx1 = ((lx > 0) ? (double)lx * pow(dx, (double)(lx - 1)) : 0.0) - a2 * dx * px;
            double fy1 = ((ly > 0) ? (double)ly * pow(dy, (double)(ly - 1)) : 0.0) - a2 * dy * py;
            double fz1 = ((lz > 0) ? (double)lz * pow(dz, (double)(lz - 1)) : 0.0) - a2 * dz * pz;
            double fx2 = ((lx > 1) ? (double)(lx * (lx - 1)) * pow(dx, (double)(lx - 2)) : 0.0)
                       - a2 * (double)(2 * lx + 1) * px + a2 * a2 * dx * dx * px;
            double fy2 = ((ly > 1) ? (double)(ly * (ly - 1)) * pow(dy, (double)(ly - 2)) : 0.0)
                       - a2 * (double)(2 * ly + 1) * py + a2 * a2 * dy * dy * py;
            double fz2 = ((lz > 1) ? (double)(lz * (lz - 1)) * pow(dz, (double)(lz - 2)) : 0.0)
                       - a2 * (double)(2 * lz + 1) * pz + a2 * a2 * dz * dz * pz;
            rho += c * fx0 * fy0 * fz0;
            g[0] += c * fx1 * fy0 * fz0;
            g[1] += c * fx0 * fy1 * fz0;
            g[2] += c * fx0 * fy0 * fz1;
            h[0][0] += c * fx2 * fy0 * fz0;
            h[1][1] += c * fx0 * fy2 * fz0;
            h[2][2] += c * fx0 * fy0 * fz2;
            h[0][1] += c * fx1 * fy1 * fz0; h[1][0] = h[0][1];
            h[0][2] += c * fx1 * fy0 * fz1; h[2][0] = h[0][2];
            h[1][2] += c * fx0 * fy1 * fz1; h[2][1] = h[1][2];
        }

        double g2 = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
        double gn = sqrt(g2);
        if (gn > 1e-30 && nno > 0) {
            u_g[0] = g[0] / gn; u_g[1] = g[1] / gn; u_g[2] = g[2] / gn;
            for (int32_t first = 0; first < nno; first += AIM_OBS_MO_BATCH) {
                int32_t count = nno - first;
                if (count > AIM_OBS_MO_BATCH) count = AIM_OBS_MO_BATCH;
                int32_t lrc = aim_dgemm(0, 1, count, AIM_OBS_JET_COMPONENTS, nao, 1.0,
                                        wfn->no_C + (size_t)first * (size_t)nao,
                                        ao_buf, 0.0, mo_jet_re);
                memset(mo_jet_im, 0, (size_t)count * AIM_OBS_JET_COMPONENTS * sizeof(double));
                if (lrc == AIM_OK && has_im)
                    lrc = aim_dgemm(0, 1, count, AIM_OBS_JET_COMPONENTS, nao, 1.0,
                                    wfn->mo_C_im + (size_t)first * (size_t)nao,
                                    ao_buf, 0.0, mo_jet_im);
                if (lrc != AIM_OK) {
                    jb->failed[p] = 1;
                    break;
                }
                for (int32_t ib = 0; ib < count; ++ib) {
                    double occ = wfn->no_occ[first + ib];
                    if (occ == 0.0) continue;
                    const double *q_re = mo_jet_re + (size_t)ib * AIM_OBS_JET_COMPONENTS;
                    const double *q_im = mo_jet_im + (size_t)ib * AIM_OBS_JET_COMPONENTS;
                    double pr = u_g[0] * q_re[1] + u_g[1] * q_re[2] + u_g[2] * q_re[3];
                    double pi_v = u_g[0] * q_im[1] + u_g[1] * q_im[2] + u_g[2] * q_im[3];
                    g_par += 0.5 * occ * (pr * pr + pi_v * pi_v);
                }
            }
        }
        if (jb->failed[p]) continue;

        double h_flat[9], evals[3] = {0.0};
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) {
                h_flat[3 * a + b] = h[a][b];
                ob.hess[3 * a + b] = h[a][b];
                ob.stress[3 * a + b] = sig[a][b];
            }
        }
        if (aim_dsyev(3, h_flat, evals, NULL) != AIM_OK) {
            jb->failed[p] = 2;
            continue;
        }

        ob.rho = rho;
        ob.grad_norm = gn;
        memcpy(ob.grad, g, sizeof(ob.grad));
        memcpy(ob.hess_eig, evals, sizeof(ob.hess_eig));
        ob.laplacian = h[0][0] + h[1][1] + h[2][2];
        ob.L_topond = -ob.laplacian;
        if (evals[1] < -1e-15) ob.ellipticity = evals[0] / evals[1] - 1.0;
        if (fabs(ob.laplacian) > 1e-30) ob.bond_metallicity = rho / ob.laplacian;

        ob.G = G_val;
        ob.K = K_val;
        ob.L_bader = K_val - G_val;
        ob.G_parallel = g_par;
        ob.G_perp = G_val - g_par;
        memcpy(ob.j_paramag, j_pm, sizeof(ob.j_paramag));
        ob.stress_trace = sig[0][0] + sig[1][1] + sig[2][2];
        memcpy(ob.F_ehrenfest, f_ehr, sizeof(ob.F_ehrenfest));
        ob.v_virial = ob.stress_trace;
        ob.H_cremer_kraka = G_val + ob.v_virial;

        if (rho > 1e-30) {
            ob.G_weizsacker = g2 / (8.0 * rho);
            double convective = 0.5 * (j_pm[0]*j_pm[0] + j_pm[1]*j_pm[1] + j_pm[2]*j_pm[2]) / rho;
            ob.D_pauli = fmax(0.0, G_val - ob.G_weizsacker - convective);
            ob.G_tf = tf_pref * pow(rho, 5.0 / 3.0);
            if (ob.G_tf > 1e-30) {
                double ratio = ob.D_pauli / ob.G_tf;
                ob.elf = 1.0 / (1.0 + ratio * ratio);
                ob.lol = 1.0 / (1.0 + (G_val / ob.G_tf));
            }
            if (rho > 1e-24) {
                ob.rdg = gn / (rdg_pref * pow(rho, 4.0 / 3.0));
                /* Analytic DORI: w = |grad rho|^2 / rho^2, theta = |grad w|^2 / w^3 */
                double w_d = g2 / (rho * rho);
                double w3 = w_d * w_d * w_d;
                if (w3 > 1e-60) {
                    double gw2 = 0.0;
                    for (int a = 0; a < 3; ++a) {
                        double hg = h[a][0] * g[0] + h[a][1] * g[1] + h[a][2] * g[2];
                        double gwa = (2.0 * hg) / (rho * rho) - (2.0 * g2 * g[a]) / (rho * rho * rho);
                        gw2 += gwa * gwa;
                    }
                    ob.dori = gw2 / (gw2 + w3);
                }
            }
            if (rho > 1e-300) {
                ob.shannon_entropy = -rho * log(rho);
                ob.fisher_info = g2 / rho;
            }
        }
        ob.nci = (evals[1] < 0.0 ? -1.0 : (evals[1] > 0.0 ? 1.0 : 0.0)) * rho;
        if (wfn->n_edf) {
            /* A scalar core density carries no orbital kinetic stress or current. */
            ob.L_bader = -0.25*ob.laplacian;
            ob.G = ob.K = ob.G_parallel = ob.G_perp = ob.D_pauli = ob.elf = ob.lol = NAN;
            ob.stress_trace = ob.v_virial = ob.H_cremer_kraka = NAN;
            for (int k=0; k<9; ++k) ob.stress[k]=NAN;
            for (int d=0; d<3; ++d) ob.j_paramag[d]=ob.F_ehrenfest[d]=NAN;
        }
        jb->out[p] = ob;
    }

    free(ao_buf);
}

int32_t aim_eval_observables_batch(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    aim_int n_pts,
    const double *xyz_pts,
    int32_t include_esp,
    aim_point_observables *out)
{
    if (!wfn || n_pts < 0 || (n_pts > 0 && (!xyz_pts || !out))) return AIM_ERR_ARG;
    if (n_pts == 0) return AIM_OK;
    /* the observables are formed from the real Gaussian jets of orbitals without phases: not the London orbitals */
    if (aim_wfn_london_active(wfn)) {
        aim_error_detail_set("London (GIAO) orbitals in a magnetic field: the point observables are formed from real Gaussian "
                             "jets and are not evaluated");
        return AIM_ERR_UNSUPPORTED;
    }
    if ((uint64_t)n_pts > SIZE_MAX / sizeof(aim_point_observables) ||
        (uint64_t)n_pts > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;

    double *esp_buf = NULL;
    if (include_esp) {
        esp_buf = (double *)malloc((size_t)n_pts * sizeof(double));
        if (!esp_buf) return AIM_ERR_NOMEM;
        int32_t erc = aim_eval_maxwell_fields_batch(ctx, wfn, n_pts, xyz_pts, -1, esp_buf, NULL, NULL, NULL, NULL);
        if (erc != AIM_OK) {
            free(esp_buf);
            return erc;
        }
    }

    unsigned char *failed = (unsigned char *)calloc((size_t)n_pts, 1u);
    if (!failed) {
        free(esp_buf);
        return AIM_ERR_NOMEM;
    }

    aim_obs_batch_job jb;
    jb.wfn = wfn;
    jb.n_pts = n_pts;
    jb.xyz_pts = xyz_pts;
    jb.esp_vals = esp_buf;
    jb.out = out;
    jb.failed = failed;
    jb.alloc = NULL;

    aim_parallel_for(ctx, n_pts, aim_obs_batch_worker, &jb);

    int32_t rc = AIM_OK;
    for (aim_int p = 0; p < n_pts; ++p) {
        if (failed[p]) { rc = failed[p]==2 ? AIM_ERR_PRECISION : AIM_ERR_NOMEM; break; }
    }
    free(failed);
    free(esp_buf);
    return rc;
}

/* -------------------------------------------------------------------------
 * 2. Basin Steepest-Ascent Grid, Exact AOM lambda / delta, & Pair Exchange V_xc
 * ------------------------------------------------------------------------- */

static void aim_obs_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const aim_wfn *wfn = (const aim_wfn *)user;
    double rho = 0.0;
    aim_eval_density_point_buf(wfn, x, 1, scratch, &rho, g, NULL, NULL, NULL, NULL);
    if (rho > 1e-300) {
        *ln_rho = log(rho);
        g[0] /= rho; g[1] /= rho; g[2] /= rho;
    } else {
        *ln_rho = -1000.0;
        g[0] = 0.0; g[1] = 0.0; g[2] = 0.0;
    }
}

static int32_t aim_obs_log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    const aim_wfn *wfn = (const aim_wfn *)user;
    double rho = 0.0, grad[3], hess[9];
    aim_eval_density_point_buf(wfn, x, 2, scratch, &rho, grad, hess, NULL, NULL, NULL);
    if (!(rho > 1e-300) || !isfinite(rho)) return AIM_ERR_RANGE;
    for (int i = 0; i < 3; ++i) {
        const double gi = grad[i] / rho;
        for (int j = 0; j < 3; ++j) H[3 * i + j] = hess[3 * i + j] / rho - gi * (grad[j] / rho);
    }
    return aim_all_finite(H, 9) ? AIM_OK : AIM_ERR_RANGE;
}

static double aim_obs_density(const void *user, const double x[3], double *scratch)
{
    const aim_wfn *wfn = (const aim_wfn *)user;
    double rho = 0.0;
    aim_eval_density_point_buf(wfn, x, 0, scratch, &rho, NULL, NULL, NULL, NULL, NULL);
    return rho;
}

/* Becke smooth fuzzy Voronoi weight w_A(r) for multi-center spherical quadrature normalization. */
static double aim_obs_becke_weight(int32_t nat, const double *at_xyz, int32_t target, const double r[3])
{
    if (nat <= 1) return 1.0;
    double dist[256];
    double *dp = (nat <= 256) ? dist : (double *)malloc((size_t)nat * sizeof(double));
    double p_stack[256];
    double *p = (nat <= 256) ? p_stack : (double *)malloc((size_t)nat * sizeof(double));
    if (!dp || !p) {
        if (dp != dist) free(dp);
        if (p != p_stack) free(p);
        return NAN;
    }
    for (int32_t a = 0; a < nat; ++a) {
        double dx = r[0] - at_xyz[3 * a + 0];
        double dy = r[1] - at_xyz[3 * a + 1];
        double dz = r[2] - at_xyz[3 * a + 2];
        dp[a] = sqrt(dx * dx + dy * dy + dz * dz);
        p[a] = 1.0;
    }
    for (int32_t a = 0; a < nat; ++a) {
        for (int32_t b = a + 1; b < nat; ++b) {
            double rx = at_xyz[3 * b + 0] - at_xyz[3 * a + 0];
            double ry = at_xyz[3 * b + 1] - at_xyz[3 * a + 1];
            double rz = at_xyz[3 * b + 2] - at_xyz[3 * a + 2];
            double rab = sqrt(rx * rx + ry * ry + rz * rz);
            double mu = (rab > 1e-12) ? ((dp[a] - dp[b]) / rab) : 0.0;
            if (mu > 1.0) mu = 1.0;
            if (mu < -1.0) mu = -1.0;
            for (int k = 0; k < 3; ++k) mu = 0.5 * mu * (3.0 - mu * mu);
            double s_ab = 0.5 * (1.0 - mu);
            double s_ba = 1.0 - s_ab;
            p[a] *= s_ab;
            p[b] *= s_ba;
        }
    }
    double denom = 0.0;
    for (int32_t a = 0; a < nat; ++a) denom += p[a];
    double ans = (denom > 1e-300) ? (p[target] / denom) : (target == 0 ? 1.0 : 0.0);
    if (dp != dist) free(dp);
    if (p != p_stack) free(p);
    return ans;
}

/* ---------------------------------------------------------------------------------------------------------------
 * The AOM of all atoms from the grids of the orbit representatives, and of those only on the wedge of the stabilizer
 *
 * The overlap matrix of an atom g(A) that is the image of another is U(g) S_A U(g)^T, with U(g)_mn = <phi_m | g phi_n> the
 * representation matrix of the operation on the active orbitals (aim_sym_orbital.c): phi_m(g p) = sum_k U(g)_mk phi_k(p)
 * when the orbitals are orthonormal and the operation maps their span onto itself. The same holds inside the grid of one
 * representative: the angular rule turned into the frame of the representative's stabilizer is invariant under the
 * operations of the stabilizer that are signed permutations in that frame, so the points of the grid fall into orbits, the
 * owner of an image point is the image of the owner, and only one point of each orbit is classified (an ascent along the
 * gradient, which is where the AOM stage spends its time: 98 per cent on water) and given orbital values. Everything else is
 * a sum of U W U^T over the operations.
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct aim_aom_wedge {
    int32_t        n_atoms, n_ang, n_orbits;
    double        *dirs;      /* [n_atoms * 3 * n_ang]: the rule of a representative atom in the frame of its stabilizer */
    unsigned char *skip;      /* [n_atoms * n_ang]: 1 where the direction is the image of another one under the subgroup */
    unsigned char *mult;      /* [n_atoms * n_ang]: for the others, the number of subgroup operations that fix the direction */
    int32_t       *rep_dir;   /* [n_atoms * n_ang]: the representative direction of the orbit of the direction */
    int32_t       *op_of;     /* [n_atoms * n_ang]: an index into h_ops that takes the representative onto the direction */
    int32_t       *n_h;       /* [n_orbits]: the order of the subgroup used for the representative atom of each orbit */
    int32_t      **h_ops;     /* [n_orbits]: its operations, the identity first */
    int32_t        reduced;   /* some representative has a subgroup of order > 1 */
} aim_aom_wedge;

static void aim_aom_wedge_free(aim_aom_wedge *wg)
{
    if (!wg) return;
    free(wg->dirs); free(wg->skip); free(wg->mult); free(wg->rep_dir); free(wg->op_of); free(wg->n_h);
    if (wg->h_ops) {
        for (int32_t o = 0; o < wg->n_orbits; ++o) free(wg->h_ops[o]);
    }
    free(wg->h_ops);
    memset(wg, 0, sizeof(*wg));
}

typedef struct aim_aom_dir {
    double  v[3];
    int32_t i;
} aim_aom_dir;

static int aim_aom_dir_cmp(const void *pa, const void *pb)
{
    const aim_aom_dir *a = (const aim_aom_dir *)pa, *b = (const aim_aom_dir *)pb;
    for (int c = 0; c < 3; ++c) {
        if (a->v[c] < b->v[c]) return -1;
        if (a->v[c] > b->v[c]) return 1;
    }
    return 0;
}

/* the index of the direction of the rule at v (within 1e-9), or -1 */
static int32_t aim_aom_dir_find(const aim_aom_dir *s, int32_t n, const double v[3])
{
    int32_t lo = 0, hi = n;
    while (lo < hi) {
        const int32_t mid = lo + (hi - lo) / 2;
        if (s[mid].v[0] < v[0] - 1e-9) lo = mid + 1; else hi = mid;
    }
    for (int32_t i = lo; i < n && s[i].v[0] <= v[0] + 1e-9; ++i) {
        if (fabs(s[i].v[1] - v[1]) <= 1e-9 && fabs(s[i].v[2] - v[2]) <= 1e-9) return s[i].i;
    }
    return -1;
}

/* the operation of the group that is the product R_i R_j, for every pair: prod[i * n + j]; NULL when one is missing */
static int32_t *aim_aom_product_table(const aim_sym_group *grp)
{
    const int32_t n = grp->n_ops;
    int32_t *prod = (int32_t *)malloc((size_t)n * (size_t)n * sizeof(int32_t));
    if (!prod) return NULL;
    const double tol = grp->op_tol > 0.0 ? grp->op_tol : 1e-5;
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double P[9];
            for (int r = 0; r < 3; ++r)
                for (int c = 0; c < 3; ++c)
                    P[3 * r + c] = grp->ops[i].R[3 * r] * grp->ops[j].R[c] + grp->ops[i].R[3 * r + 1] * grp->ops[j].R[3 + c] +
                                   grp->ops[i].R[3 * r + 2] * grp->ops[j].R[6 + c];
            int32_t k = -1;
            for (int32_t m = 0; m < n && k < 0; ++m) {
                double d = 0.0;
                for (int e = 0; e < 9; ++e) d = fmax(d, fabs(P[e] - grp->ops[m].R[e]));
                if (d < tol) k = m;
            }
            if (k < 0) { free(prod); return NULL; }
            prod[(size_t)i * (size_t)n + (size_t)j] = k;
        }
    }
    return prod;
}

/* M = F R F^T: the operation R in the frame whose rows are F */
static void aim_aom_frame_mat(const double F[9], const double R[9], double M[9])
{
    double T[9];
    for (int i = 0; i < 3; ++i)
        for (int c = 0; c < 3; ++c) T[3 * i + c] = R[3 * i] * F[3 * c] + R[3 * i + 1] * F[3 * c + 1] + R[3 * i + 2] * F[3 * c + 2];
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) M[3 * r + c] = F[3 * r] * T[c] + F[3 * r + 1] * T[3 + c] + F[3 * r + 2] * T[6 + c];
}

/* an orthogonal matrix that has exactly one entry of modulus 1 in every row (and so in every column) */
static int aim_aom_is_signed_perm(const double M[9])
{
    for (int r = 0; r < 3; ++r) {
        int n_one = 0;
        for (int c = 0; c < 3; ++c) {
            const double m = fabs(M[3 * r + c]);
            if (fabs(m - 1.0) < 1e-9) ++n_one; else if (m > 1e-9) return 0;
        }
        if (n_one != 1) return 0;
    }
    return 1;
}

/* how many of the operations of the stabilizer are signed permutations in the frame F */
static int32_t aim_aom_frame_count(const aim_sym_group *grp, const aim_sym_site_wedge *w, const double F[9])
{
    int32_t n = 0;
    for (int32_t s = 0; s < w->n_stab_ops; ++s) {
        double M[9];
        aim_aom_frame_mat(F, grp->ops[w->stab_op_indices[s]].R, M);
        if (aim_aom_is_signed_perm(M)) ++n;
    }
    return n;
}

/* The frame of a representative atom in which its octahedral angular rule is mapped onto itself by the most operations of its
 * stabilizer. The frame of aim_sym_build_site_wedge is the first candidate (its principal axis along z, mirror normals and
 * two-fold axes along the others); for a stabilizer with a three-fold axis a, which is not a signed permutation in that
 * frame, the frame of the cube with a along its body diagonal is tried as well, turned so that a mirror plane or a two-fold
 * axis perpendicular to a exchanges two of its axes (C3v, D3, D3d, S6, C3 of the octahedral subgroups). */
static void aim_aom_site_frame(const aim_sym_group *grp, const aim_sym_site_wedge *w, double F[9])
{
    memcpy(F, w->frame, 9u * sizeof(double));
    int32_t best = aim_aom_frame_count(grp, w, F);
    if (best >= w->n_stab_ops) return;
    for (int32_t s = 0; s < w->n_stab_ops; ++s) {
        const aim_sym_op *op = &grp->ops[w->stab_op_indices[s]];
        if (!(op->det > 0.0) || op->is_identity || fabs(op->R[0] + op->R[4] + op->R[8]) > 1e-6) continue; /* a C3 */
        double a[3] = {op->R[7] - op->R[5], op->R[2] - op->R[6], op->R[3] - op->R[1]};
        const double na = sqrt(a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
        if (!(na > 1e-6)) continue;
        for (int c = 0; c < 3; ++c) a[c] /= na;
        /* u: a direction perpendicular to a that a mirror (as its normal) or a two-fold axis of the stabilizer lies along */
        double u[3] = {0.0, 0.0, 0.0};
        int have_u = 0;
        for (int32_t t = 0; t < w->n_stab_ops && !have_u; ++t) {
            const aim_sym_op *o2 = &grp->ops[w->stab_op_indices[t]];
            if (o2->is_mirror && fabs(o2->mirror_n[0] * a[0] + o2->mirror_n[1] * a[1] + o2->mirror_n[2] * a[2]) < 1e-3) {
                memcpy(u, o2->mirror_n, sizeof(u));
                have_u = 1;
            } else if (o2->det > 0.0 && !o2->is_identity && fabs(o2->R[0] + o2->R[4] + o2->R[8] + 1.0) < 1e-6) { /* a C2 */
                double c2[3] = {o2->R[7] - o2->R[5], o2->R[2] - o2->R[6], o2->R[3] - o2->R[1]};
                const double n2 = sqrt(c2[0] * c2[0] + c2[1] * c2[1] + c2[2] * c2[2]);
                if (n2 > 1e-6) {
                    for (int c = 0; c < 3; ++c) c2[c] /= n2;
                    if (fabs(c2[0] * a[0] + c2[1] * a[1] + c2[2] * a[2]) < 1e-3) { memcpy(u, c2, sizeof(u)); have_u = 1; }
                }
            }
        }
        if (!have_u) { /* any perpendicular */
            const double ref[3] = {fabs(a[0]) < 0.9 ? 1.0 : 0.0, fabs(a[0]) < 0.9 ? 0.0 : 1.0, 0.0};
            u[0] = a[1] * ref[2] - a[2] * ref[1]; u[1] = a[2] * ref[0] - a[0] * ref[2]; u[2] = a[0] * ref[1] - a[1] * ref[0];
        }
        const double d = u[0] * a[0] + u[1] * a[1] + u[2] * a[2];
        for (int c = 0; c < 3; ++c) u[c] -= d * a[c];
        const double nu = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
        if (!(nu > 1e-6)) continue;
        for (int c = 0; c < 3; ++c) u[c] /= nu;
        const double v[3] = {a[1] * u[2] - a[2] * u[1], a[2] * u[0] - a[0] * u[2], a[0] * u[1] - a[1] * u[0]};
        /* the axes of the cube: a/sqrt(3) + sqrt(2/3) (cos t u + sin t v) for t = 90, 210, 330 degrees; the first is
         * perpendicular to u, so the mirror (or two-fold axis) along u exchanges the other two */
        static const double ct[3] = {0.0, -0.86602540378443864676, 0.86602540378443864676};
        static const double st[3] = {1.0, -0.5, -0.5};
        double G[9];
        for (int i = 0; i < 3; ++i)
            for (int c = 0; c < 3; ++c) G[3 * i + c] = a[c] * 0.57735026918962576451 + 0.81649658092772603273 * (ct[i] * u[c] + st[i] * v[c]);
        const int32_t n = aim_aom_frame_count(grp, w, G);
        if (n > best) { best = n; memcpy(F, G, sizeof(G)); }
        if (best >= w->n_stab_ops) return;
    }
}

/* Turn the angular rule of every representative atom into the frame of its stabilizer, and, with reduce != 0, find the subgroup
 * of the stabilizer under which the rule is invariant (the operations that are signed permutations in that frame, closed to
 * a group, each checked to map every direction onto a direction of equal weight) and the orbits of the directions under it.
 * A representative whose stabilizer is trivial keeps the frame of the shared rule. */
static int32_t aim_aom_wedge_build(const aim_sym_group *grp, const aim_sym_orbits *orb, int32_t n_atoms, const double *atom_xyz,
                                   int32_t n_ang, const double *ang_d3, const double *ang_w, int reduce, aim_aom_wedge *wg)
{
    memset(wg, 0, sizeof(*wg));
    wg->n_atoms = n_atoms; wg->n_ang = n_ang; wg->n_orbits = orb->n_orbits;
    const size_t na = (size_t)n_atoms, nd = (size_t)n_ang;
    wg->dirs = (double *)malloc(na * 3u * nd * sizeof(double));
    wg->skip = (unsigned char *)calloc(na * nd, 1u);
    wg->mult = (unsigned char *)malloc(na * nd);
    wg->rep_dir = (int32_t *)malloc(na * nd * sizeof(int32_t));
    wg->op_of = (int32_t *)calloc(na * nd, sizeof(int32_t));
    wg->n_h = (int32_t *)calloc((size_t)orb->n_orbits, sizeof(int32_t));
    wg->h_ops = (int32_t **)calloc((size_t)orb->n_orbits, sizeof(int32_t *));
    aim_aom_dir *srt = (aim_aom_dir *)malloc(nd * sizeof(aim_aom_dir));
    if (!wg->dirs || !wg->skip || !wg->mult || !wg->rep_dir || !wg->op_of || !wg->n_h || !wg->h_ops || !srt) {
        free(srt); aim_aom_wedge_free(wg);
        return AIM_ERR_NOMEM;
    }
    memset(wg->mult, 1, na * nd);
    for (size_t i = 0; i < na * nd; ++i) wg->rep_dir[i] = (int32_t)(i % nd);
    for (int32_t j = 0; j < n_ang; ++j) { memcpy(srt[j].v, ang_d3 + 3 * j, 3u * sizeof(double)); srt[j].i = j; }
    qsort(srt, nd, sizeof(aim_aom_dir), aim_aom_dir_cmp);
    int32_t rc = AIM_OK;
    for (int32_t o = 0; o < orb->n_orbits && rc == AIM_OK; ++o) {
        const int32_t a = orb->rep_sites[o];
        aim_sym_site_wedge w;
        double F[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
        const int have_w = aim_sym_build_site_wedge(grp, a, atom_xyz + 3 * a, &w) == AIM_OK;
        const int usable = have_w && !w.is_axial_1d && w.n_stab_ops > 1 && w.stab_op_indices && grp->ops[0].is_identity &&
                           grp->n_ops <= AIM_SYM_MAX_OPS;
        if (usable) aim_aom_site_frame(grp, &w, F);
        double *dr = wg->dirs + (size_t)a * 3u * nd;
        for (int32_t j = 0; j < n_ang; ++j)
            for (int c = 0; c < 3; ++c)
                dr[3 * j + c] = F[c] * ang_d3[3 * j] + F[3 + c] * ang_d3[3 * j + 1] + F[6 + c] * ang_d3[3 * j + 2];
        int32_t *list = (int32_t *)malloc(sizeof(int32_t) * (size_t)(grp->n_ops > 0 ? grp->n_ops : 1));
        if (!list) { if (have_w) aim_sym_site_wedge_free(&w); rc = AIM_ERR_NOMEM; break; }
        int32_t nh = 1;
        list[0] = 0;
        if (reduce && usable) {
            uint8_t keep[AIM_SYM_MAX_OPS];
            double Ml[AIM_SYM_MAX_OPS][9];
            memset(keep, 0, sizeof(keep));
            keep[0] = 1;
            for (int32_t s = 0; s < w.n_stab_ops; ++s) {
                const int32_t k = w.stab_op_indices[s];
                if (k <= 0) continue;
                aim_aom_frame_mat(F, grp->ops[k].R, Ml[k]);
                if (aim_aom_is_signed_perm(Ml[k])) keep[k] = 1;
            }
            (void)aim_sym_keep_closure(grp, keep, NULL);
            for (int32_t k = 1; k < grp->n_ops; ++k) if (keep[k]) list[nh++] = k;
            int32_t *perm = nh > 1 ? (int32_t *)malloc((size_t)nh * nd * sizeof(int32_t)) : NULL;
            if (nh > 1) {
                int ok = perm != NULL;
                for (int32_t ih = 0; ih < nh && ok; ++ih) {
                    for (int32_t j = 0; j < n_ang && ok; ++j) {
                        int32_t pj = j;
                        if (ih > 0) {
                            const double *M = Ml[list[ih]];
                            const double d[3] = {ang_d3[3 * j], ang_d3[3 * j + 1], ang_d3[3 * j + 2]};
                            const double m[3] = {M[0] * d[0] + M[1] * d[1] + M[2] * d[2], M[3] * d[0] + M[4] * d[1] + M[5] * d[2],
                                                 M[6] * d[0] + M[7] * d[1] + M[8] * d[2]};
                            pj = aim_aom_dir_find(srt, n_ang, m);
                            if (pj < 0 || fabs(ang_w[pj] - ang_w[j]) > 1e-12 * fabs(ang_w[j])) ok = 0;
                        }
                        if (ok) perm[(size_t)ih * nd + (size_t)j] = pj;
                    }
                }
                if (!ok) nh = 1;
            }
            if (nh > 1) {
                for (int32_t j = 0; j < n_ang; ++j) {
                    int32_t rep = j, fix = 0;
                    for (int32_t ih = 0; ih < nh; ++ih) {
                        const int32_t pj = perm[(size_t)ih * nd + (size_t)j];
                        if (pj < rep) rep = pj;
                        if (pj == j) ++fix;
                    }
                    wg->rep_dir[(size_t)a * nd + (size_t)j] = rep;
                    if (rep != j) {
                        wg->skip[(size_t)a * nd + (size_t)j] = 1;
                        for (int32_t ih = 0; ih < nh; ++ih) {
                            if (perm[(size_t)ih * nd + (size_t)rep] == j) { wg->op_of[(size_t)a * nd + (size_t)j] = ih; break; }
                        }
                    } else {
                        wg->mult[(size_t)a * nd + (size_t)j] = (unsigned char)fix;
                    }
                }
                wg->reduced = 1;
            } else {
                nh = 1;
            }
            free(perm);
        }
        if (have_w) aim_sym_site_wedge_free(&w);
        wg->n_h[o] = nh;
        wg->h_ops[o] = list;
    }
    free(srt);
    if (rc != AIM_OK) aim_aom_wedge_free(wg);
    return rc;
}

/* A sample of the points that the reduction skipped, classified by the ascent: each must belong to the image of the owner of
 * its representative (the first of the checks that a reduction makes at run time). AIM_ERR_CONVERGE: one does not. */
static int32_t aim_aom_wedge_verify(const aim_basin_field *bf, const aim_aom_wedge *wg, const aim_sym_group *grp,
                                    const aim_sym_orbits *orb, const double *atom_xyz, int32_t n_r, const double *rad_r,
                                    aim_int n_per, const double *pts_w, const int32_t *pts_owner, int64_t *n_classified)
{
    double *scr = (double *)malloc((size_t)bf->n_scratch * sizeof(double));
    if (!scr) return AIM_ERR_NOMEM;
    const size_t nd = (size_t)wg->n_ang;
    int32_t rc = AIM_OK;
    for (int32_t o = 0; o < wg->n_orbits && rc == AIM_OK; ++o) {
        if (wg->n_h[o] <= 1) continue;
        const int32_t a = orb->rep_sites[o];
        int64_t n_skip = 0;
        for (size_t j = 0; j < nd; ++j) n_skip += wg->skip[(size_t)a * nd + j];
        const int64_t stride = n_skip / 12 > 0 ? n_skip / 12 : 1;
        int64_t seen = 0;
        int n_done = 0;
        for (size_t j = 0; j < nd && n_done < 12 && rc == AIM_OK; ++j) {
            if (!wg->skip[(size_t)a * nd + j]) continue;
            if (seen++ % stride != 0) continue;
            const int32_t ir = (int32_t)((size_t)(n_done * 7 + 3) % (size_t)n_r);
            const aim_int k_rep = (aim_int)a * n_per + (aim_int)ir * (aim_int)nd + (aim_int)wg->rep_dir[(size_t)a * nd + j];
            if (!(pts_w[k_rep] > 0.0) || pts_owner[k_rep] < 0) continue;
            const aim_sym_op *h = &grp->ops[wg->h_ops[o][wg->op_of[(size_t)a * nd + j]]];
            const int32_t expect = h->atom_perm ? h->atom_perm[pts_owner[k_rep]] : pts_owner[k_rep];
            const double *d = wg->dirs + (size_t)a * 3u * nd + 3u * j;
            const double pt[3] = {atom_xyz[3 * a] + rad_r[ir] * d[0], atom_xyz[3 * a + 1] + rad_r[ir] * d[1],
                                  atom_xyz[3 * a + 2] + rad_r[ir] * d[2]};
            int unresolved = 0;
            const int32_t own = aim_basin_owner(bf, pt, 1e-6, scr, NULL, &unresolved, NULL);
            ++*n_classified;
            ++n_done;
            if (!unresolved && own != expect) rc = AIM_ERR_CONVERGE;
        }
    }
    free(scr);
    return rc;
}

typedef struct aim_aom_grid_job {
    const aim_wfn          *wfn;
    const aim_basin_field  *bf;
    int32_t                 nat;
    const double           *at_xyz;
    int32_t                 n_r;
    int32_t                 n_ang;
    const double           *rad_r;
    const double           *rad_w;
    const double           *ang_dir3;
    const double           *ang_w;
    int32_t                 n_occ_act;
    const int32_t          *occ_idx;
    const double           *occ_alpha;
    const double           *occ_beta;
    double                 *pts_xyz;
    double                 *pts_w;
    int32_t                *pts_owner;
    double                 *pts_psi_re;  /* [total_pts * n_occ_act] */
    double                 *pts_psi_im;  /* nullable */
    unsigned char          *failed;
    const aim_sym_group    *sym_grp;
    const aim_sym_orbits   *sym_orb;
    const double           *atom_dirs;  /* nullable [nat * 3 * n_ang]: the angular rule of a representative in the frame of its stabilizer */
    const unsigned char    *dir_skip;   /* nullable [nat * n_ang]: 1 where the point is an image of another under the stabilizer */
    const aim_aom_wedge    *img_wedge;  /* nullable: the points the wedge skips take their owner from their representative's, which is
                                         * an image under the stabilizer, instead of an ascent (the pair-term points, which need them) */
    int32_t                 phase;      /* with img_wedge: 1 the points that are classified, 2 the images (the others of the job) */
} aim_aom_grid_job;

static void aim_aom_grid_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_aom_grid_job *jb = (aim_aom_grid_job *)arg;
    const aim_wfn *wfn = jb->wfn;
    const int32_t nao = wfn->nao;
    const int32_t has_im = (wfn->mo_C_im != NULL);
    double *scratch = (double *)malloc((size_t)jb->bf->n_scratch * sizeof(double));
    double *ao = (double *)malloc((size_t)nao * sizeof(double));
    if (!scratch || !ao) {
        free(scratch); free(ao);
        for (aim_int k = begin; k < end; ++k) jb->failed[k] = 1;
        return;
    }

    const int32_t n_per_atom = jb->n_r * jb->n_ang;
    for (aim_int k = begin; k < end; ++k) {
        int32_t a = (int32_t)(k / n_per_atom);
        if (jb->sym_orb && jb->sym_orb->site_rep[a] != a) continue;
        int32_t rem = (int32_t)(k % n_per_atom);
        int32_t ir = rem / jb->n_ang;
        int32_t ia = rem % jb->n_ang;
        if (jb->dir_skip && jb->dir_skip[(size_t)a * (size_t)jb->n_ang + (size_t)ia]) {
            jb->pts_w[k] = 0.0;
            jb->pts_owner[k] = 0;
            continue;
        }
        int is_img = 0;
        if (jb->img_wedge) {
            is_img = jb->img_wedge->skip[(size_t)a * (size_t)jb->n_ang + (size_t)ia] != 0;
            if ((jb->phase == 1 && is_img) || (jb->phase == 2 && !is_img)) continue;
        }

        double r_val = jb->rad_r[ir];
        double w_r = jb->rad_w[ir];

        const double *d3 = (jb->atom_dirs ? jb->atom_dirs + 3u * (size_t)jb->n_ang * (size_t)a : jb->ang_dir3) + 3u * (size_t)ia;
        double pt[3] = {
            jb->at_xyz[3 * a + 0] + r_val * d3[0],
            jb->at_xyz[3 * a + 1] + r_val * d3[1],
            jb->at_xyz[3 * a + 2] + r_val * d3[2]
        };
        double w_bk = aim_obs_becke_weight(jb->nat, jb->at_xyz, a, pt);
        if (!isfinite(w_bk)) {
            jb->failed[k] = 1;
            continue;
        }
        double w_tot = w_r * jb->ang_w[ia] * w_bk;

        jb->pts_xyz[3 * k + 0] = pt[0];
        jb->pts_xyz[3 * k + 1] = pt[1];
        jb->pts_xyz[3 * k + 2] = pt[2];
        jb->pts_w[k] = w_tot;

        int32_t own = a;
        int unresolved = 0;
        if (jb->nat > 1 && is_img) {
            /* the image under an operation h of the stabilizer of a point that phase 1 classified: the owner of the image
             * is the image of the owner (verified at run time on a sample by the caller) */
            const aim_aom_wedge *wg = jb->img_wedge;
            const size_t ad = (size_t)a * (size_t)jb->n_ang + (size_t)ia;
            const aim_int k_rep = (aim_int)a * (aim_int)n_per_atom + (aim_int)ir * (aim_int)jb->n_ang + (aim_int)wg->rep_dir[ad];
            if (jb->failed[k_rep]) { jb->failed[k] = jb->failed[k_rep]; continue; }
            const int32_t own_rep = jb->pts_owner[k_rep];
            const aim_sym_op *h = &jb->sym_grp->ops[wg->h_ops[jb->sym_orb->site_orbit_id[a]][wg->op_of[ad]]];
            own = (h->atom_perm && own_rep >= 0 && own_rep < jb->nat) ? h->atom_perm[own_rep] : own_rep;
            if (own < 0 || own >= jb->nat) { jb->failed[k] = 2; continue; }
        } else if (jb->nat > 1) {
            own = aim_basin_owner(jb->bf, pt, 1e-6, scratch, NULL, &unresolved, NULL);
            if (own < 0 || own >= jb->nat) { jb->failed[k] = 2; continue; }
        }
        jb->pts_owner[k] = own;

        if (aim_eval_ao_jet(wfn, pt, 0, ao) != AIM_OK) {
            jb->failed[k] = 1;
            continue;
        }
        double *pr = jb->pts_psi_re + (size_t)k * (size_t)jb->n_occ_act;
        double *pim = has_im ? (jb->pts_psi_im + (size_t)k * (size_t)jb->n_occ_act) : NULL;
        for (int32_t m = 0; m < jb->n_occ_act; ++m) {
            int32_t i = jb->occ_idx[m];
            const double *cre = wfn->no_C + (size_t)i * (size_t)nao;
            const double *cim = has_im ? (wfn->mo_C_im + (size_t)i * (size_t)nao) : NULL;
            double sr = 0.0, si = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                double v = ao[mu];
                sr += cre[mu] * v;
                if (cim) si += cim[mu] * v;
            }
            pr[m] = sr;
            if (pim) pim[m] = si;
            if (unresolved && w_tot != 0.0 && (sr != 0.0 || si != 0.0)) jb->failed[k] = 2;
        }
    }
    free(scratch);
    free(ao);
}

static void aim_aom_partner_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_aom_grid_job *jb = (aim_aom_grid_job *)arg;
    if (!jb->sym_grp || !jb->sym_orb) return;
    const aim_wfn *wfn = jb->wfn;
    const int32_t nao = wfn->nao;
    const int32_t has_im = (wfn->mo_C_im != NULL);
    double *ao = (double *)malloc((size_t)nao * sizeof(double));
    if (!ao) {
        const int32_t n_per_atom = jb->n_r * jb->n_ang;
        for (aim_int k = begin; k < end; ++k) {
            int32_t a = (int32_t)(k / n_per_atom);
            if (jb->sym_orb->site_rep[a] != a) jb->failed[k] = 1;
        }
        return;
    }

    const int32_t n_per_atom = jb->n_r * jb->n_ang;
    for (aim_int k = begin; k < end; ++k) {
        int32_t a = (int32_t)(k / n_per_atom);
        int32_t rep = jb->sym_orb->site_rep[a];
        if (rep == a) continue;
        int32_t rem = (int32_t)(k % n_per_atom);
        aim_int k_rep = (aim_int)rep * (aim_int)n_per_atom + (aim_int)rem;
        if (jb->failed[k_rep]) {
            jb->failed[k] = jb->failed[k_rep];
            continue;
        }
        const aim_sym_op *op = &jb->sym_grp->ops[jb->sym_orb->site_rep_op[a]];
        double pt[3];
        aim_sym_apply_point(op, jb->sym_grp->com, jb->pts_xyz + 3 * k_rep, pt);
        jb->pts_xyz[3 * k + 0] = pt[0];
        jb->pts_xyz[3 * k + 1] = pt[1];
        jb->pts_xyz[3 * k + 2] = pt[2];
        double w_tot = jb->pts_w[k_rep];
        jb->pts_w[k] = w_tot;

        int32_t own_rep = jb->pts_owner[k_rep];
        int32_t own = (jb->nat > 1 && op->atom_perm && own_rep >= 0 && own_rep < jb->nat)
                    ? op->atom_perm[own_rep] : own_rep;
        if (own < 0 || own >= jb->nat) {
            jb->failed[k] = 2;
            continue;
        }
        jb->pts_owner[k] = own;

        if (aim_eval_ao_jet(wfn, pt, 0, ao) != AIM_OK) {
            jb->failed[k] = 1;
            continue;
        }
        double *pr = jb->pts_psi_re + (size_t)k * (size_t)jb->n_occ_act;
        double *pim = has_im ? (jb->pts_psi_im + (size_t)k * (size_t)jb->n_occ_act) : NULL;
        for (int32_t m = 0; m < jb->n_occ_act; ++m) {
            int32_t i = jb->occ_idx[m];
            const double *cre = wfn->no_C + (size_t)i * (size_t)nao;
            const double *cim = has_im ? (wfn->mo_C_im + (size_t)i * (size_t)nao) : NULL;
            double sr = 0.0, si = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                double v = ao[mu];
                sr += cre[mu] * v;
                if (cim) si += cim[mu] * v;
            }
            pr[m] = sr;
            if (pim) pim[m] = si;
        }
    }
    free(ao);
}

typedef struct aim_vxc_pair_job {
    int32_t         n_pairs;
    const int32_t  *pair_ab;       /* [2 * n_pairs] */
    const aim_int  *atom_start;
    const aim_int  *atom_count;
    const aim_int  *sorted_pts;
    int32_t         n_occ;
    int32_t         has_im;
    const double   *pts_xyz;
    const double   *pts_w;
    const double   *u_a_re;        /* sqrt(n_{i,alpha}) * psi_i */
    const double   *u_a_im;
    const double   *u_b_re;
    const double   *u_b_im;
    double         *vxc_pair_vals; /* symmetric 2-way V_xc(A,B) + V_xc(B,A) */
    int32_t         spin_equal;    /* the beta factors are the alpha ones (equal occupations, real orbitals): one dot product serves both */
    int32_t         n_dm;          /* modes of the correlation of a correlated state (0: a determinant) */
    const double   *dm_val;        /* [n_pts * n_dm] M'_j(r) at the pair points */
    const double   *dm_lam;        /* [n_dm] */
} aim_vxc_pair_job;

static void aim_vxc_pair_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_vxc_pair_job *jb = (aim_vxc_pair_job *)arg;
    const int32_t no = jb->n_occ;

    for (aim_int p = begin; p < end; ++p) {
        int32_t a = jb->pair_ab[2 * p + 0];
        int32_t b = jb->pair_ab[2 * p + 1];
        aim_int ca = jb->atom_count[a], cb = jb->atom_count[b];
        const aim_int *idx_a = jb->sorted_pts + jb->atom_start[a];
        const aim_int *idx_b = jb->sorted_pts + jb->atom_start[b];

        double sum_x = 0.0;
        for (aim_int ia = 0; ia < ca; ++ia) {
            aim_int ka = idx_a[ia];
            double wa = jb->pts_w[ka];
            if (wa == 0.0) continue;
            const double *xa = jb->pts_xyz + 3 * ka;
            const double *uar = jb->u_a_re + (size_t)ka * (size_t)no;
            const double *uai = jb->has_im ? (jb->u_a_im + (size_t)ka * (size_t)no) : NULL;
            const double *ubr = jb->u_b_re + (size_t)ka * (size_t)no;
            const double *ubi = jb->has_im ? (jb->u_b_im + (size_t)ka * (size_t)no) : NULL;

            for (aim_int ib = 0; ib < cb; ++ib) {
                aim_int kb = idx_b[ib];
                double wb = jb->pts_w[kb];
                if (wb == 0.0) continue;
                const double *xb = jb->pts_xyz + 3 * kb;
                double dx = xa[0] - xb[0];
                double dy = xa[1] - xb[1];
                double dz = xa[2] - xb[2];
                double r12 = sqrt(dx * dx + dy * dy + dz * dz);
                if (r12 == 0.0) {
                    sum_x = NAN; /* A shared quadrature point cannot have two basin owners. */
                    break;
                }

                const double *var = jb->u_a_re + (size_t)kb * (size_t)no;
                const double *vai = jb->has_im ? (jb->u_a_im + (size_t)kb * (size_t)no) : NULL;
                const double *vbr = jb->u_b_re + (size_t)kb * (size_t)no;
                const double *vbi = jb->has_im ? (jb->u_b_im + (size_t)kb * (size_t)no) : NULL;

                double ga_r = 0.0, ga_i = 0.0, gb_r = 0.0, gb_i = 0.0;
                if (jb->spin_equal) {
                    /* the alpha and beta factors are the same numbers: the second sum is the first one, bit for bit */
                    for (int32_t m = 0; m < no; ++m) ga_r += uar[m] * var[m];
                    gb_r = ga_r;
                } else {
                    for (int32_t m = 0; m < no; ++m) {
                        ga_r += uar[m] * var[m];
                        gb_r += ubr[m] * vbr[m];
                        if (uai && vai) {
                            ga_r += uai[m] * vai[m];
                            ga_i += uar[m] * vai[m] - uai[m] * var[m];
                        }
                        if (ubi && vbi) {
                            gb_r += ubi[m] * vbi[m];
                            gb_i += ubr[m] * vbi[m] - ubi[m] * vbr[m];
                        }
                    }
                }
                double ga2 = ga_r * ga_r + ga_i * ga_i;
                double gb2 = gb_r * gb_r + gb_i * gb_i;
                double gd = 0.0;   /* the correlation of the pair density: sum_j l_j M'_j(1) M'_j(2) */
                if (jb->n_dm > 0) {
                    const double *da = jb->dm_val + (size_t)ka * (size_t)jb->n_dm;
                    const double *db = jb->dm_val + (size_t)kb * (size_t)jb->n_dm;
                    for (int32_t j = 0; j < jb->n_dm; ++j) gd += jb->dm_lam[j] * da[j] * db[j];
                }
                sum_x += (wa * wb) * 0.5 * (gd - (ga2 + gb2)) / r12;
            }
        }
        /* Two-way interatomic XC energy V_xc(A, B) = - (1/2) * 2 sum_sigma int int |gamma|^2 / r12 */
        jb->vxc_pair_vals[p] = 2.0 * sum_x;
    }
}

/* Grid points with their Becke weights, basin owners and occupied-orbital values, built at a given adaptive
 * quadrature tolerance. The interbasin pair term V_xc(A, B) uses its own, coarser point set: its accuracy target
 * differs from that of the one-centre atomic overlap matrices. */
typedef struct aim_aom_points {
    aim_int  n;
    double  *xyz;
    double  *w;
    int32_t *owner;
    double  *psi_re; /* [n * n_occ_act] */
    double  *psi_im; /* nullable */
} aim_aom_points;

static void aim_aom_points_free(aim_aom_points *pp)
{
    free(pp->xyz); free(pp->w); free(pp->owner); free(pp->psi_re); free(pp->psi_im);
    memset(pp, 0, sizeof(*pp));
}

static int32_t aim_aom_points_build(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_basin_field *bf, int32_t n_atoms,
    const aim_sym_group *sym_grp, const aim_sym_orbits *sym_orb, double tol,
    int32_t n_occ_act, const int32_t *occ_idx, const double *occ_a, const double *occ_b, aim_aom_points *pp)
{
    memset(pp, 0, sizeof(*pp));
    int32_t n_r = 0, n_ang = 0;
    double *rad_r = NULL, *rad_w = NULL, *ang_d3 = NULL, *ang_w = NULL;
    int32_t rc = aim_quad_build_multicenter_grid_tol(
        ctx, tol, AIM_QUAD_RAD_BECKE, 0.85, 80.0, bf, n_atoms, wfn->atom_xyz,
        sym_orb, 50, &n_r, &rad_r, &rad_w, &n_ang, &ang_d3, &ang_w);
    if (rc != AIM_OK) return rc;
    const size_t nocc = (size_t)(n_occ_act > 0 ? n_occ_act : 1);
    if (n_r <= 0 || n_ang <= 0 || n_r > INT32_MAX / n_ang ||
        (size_t)n_atoms > SIZE_MAX / (size_t)n_r / (size_t)n_ang / (3u * sizeof(double)) ||
        (size_t)n_atoms * (size_t)n_r * (size_t)n_ang > SIZE_MAX / nocc / sizeof(double)) {
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w);
        return AIM_ERR_RANGE;
    }
    const aim_int tot = (aim_int)n_atoms * (aim_int)n_r * (aim_int)n_ang;
    pp->xyz = (double *)malloc(3u * (size_t)tot * sizeof(double));
    pp->w = (double *)malloc((size_t)tot * sizeof(double));
    pp->owner = (int32_t *)malloc((size_t)tot * sizeof(int32_t));
    pp->psi_re = (double *)malloc((size_t)tot * nocc * sizeof(double));
    pp->psi_im = wfn->mo_C_im ? (double *)malloc((size_t)tot * nocc * sizeof(double)) : NULL;
    unsigned char *failed = (unsigned char *)calloc((size_t)tot, 1u);
    if (!pp->xyz || !pp->w || !pp->owner || !pp->psi_re || (wfn->mo_C_im && !pp->psi_im) || !failed) {
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(failed);
        aim_aom_points_free(pp);
        return AIM_ERR_NOMEM;
    }
    aim_aom_grid_job gj;
    gj.wfn = wfn;
    gj.bf = bf;
    gj.nat = n_atoms;
    gj.at_xyz = wfn->atom_xyz;
    gj.n_r = n_r;
    gj.n_ang = n_ang;
    gj.rad_r = rad_r; gj.rad_w = rad_w;
    gj.ang_dir3 = ang_d3; gj.ang_w = ang_w;
    gj.n_occ_act = n_occ_act;
    gj.occ_idx = occ_idx; gj.occ_alpha = occ_a; gj.occ_beta = occ_b;
    gj.pts_xyz = pp->xyz; gj.pts_w = pp->w;
    gj.pts_owner = pp->owner;
    gj.pts_psi_re = pp->psi_re;
    gj.pts_psi_im = pp->psi_im;
    gj.failed = failed;
    gj.sym_grp = sym_grp;
    gj.sym_orb = sym_orb;
    gj.atom_dirs = NULL;
    gj.dir_skip = NULL;
    gj.img_wedge = NULL;
    gj.phase = 0;
    /* the representatives' grids in the frames of their stabilizers; with obs.partner_rotation the points that are images of
     * another under it take their owner from that point's (the ascent is what the points cost), verified on a sample, and the
     * partners' grids are images of the representatives' as before */
    aim_aom_wedge wg;
    memset(&wg, 0, sizeof(wg));
    int have_wg = 0;
    int64_t n_asc = 0;
    if (sym_grp && sym_orb && sym_grp->n_ops > 1) {
        have_wg = aim_aom_wedge_build(sym_grp, sym_orb, n_atoms, wfn->atom_xyz, n_ang, ang_d3, ang_w,
                                      aim_ctx_param_i64_or(ctx, "obs.partner_rotation", 1) != 0, &wg) == AIM_OK;
    }
    gj.atom_dirs = have_wg ? wg.dirs : NULL;
    if (have_wg && wg.reduced) {
        gj.img_wedge = &wg;
        gj.phase = 1;
        aim_parallel_for(ctx, tot, aim_aom_grid_worker, &gj);
        gj.phase = 2;
        aim_parallel_for(ctx, tot, aim_aom_grid_worker, &gj);
        int64_t n_cls = 0;
        if (aim_aom_wedge_verify(bf, &wg, sym_grp, sym_orb, wfn->atom_xyz, n_r, rad_r, (aim_int)n_r * (aim_int)n_ang, pp->w,
                                 pp->owner, &n_cls) != AIM_OK) {
            aim_aom_wedge_free(&wg);
            have_wg = aim_aom_wedge_build(sym_grp, sym_orb, n_atoms, wfn->atom_xyz, n_ang, ang_d3, ang_w, 0, &wg) == AIM_OK;
            gj.atom_dirs = have_wg ? wg.dirs : NULL;
            gj.img_wedge = NULL;
            gj.phase = 0;
            memset(failed, 0, (size_t)tot);
            aim_parallel_for(ctx, tot, aim_aom_grid_worker, &gj);
            n_asc = (int64_t)sym_orb->n_orbits * (int64_t)n_r * (int64_t)n_ang;
        }
        n_asc += n_cls;
        if (gj.img_wedge) {
            for (int32_t o = 0; o < sym_orb->n_orbits; ++o) {
                const size_t a = (size_t)sym_orb->rep_sites[o];
                for (int32_t j = 0; j < n_ang; ++j) n_asc += wg.skip[a * (size_t)n_ang + (size_t)j] ? 0 : (int64_t)n_r;
            }
        }
    } else {
        aim_parallel_for(ctx, tot, aim_aom_grid_worker, &gj);
        n_asc = (int64_t)(sym_orb ? sym_orb->n_orbits : n_atoms) * (int64_t)n_r * (int64_t)n_ang;
    }
    if (n_atoms > 1) aim_sym_work_add(ctx, AIM_SYM_WORK_VXC_OWNER, n_asc);
    gj.img_wedge = NULL;
    gj.phase = 0;
    if (sym_grp) aim_parallel_for(ctx, tot, aim_aom_partner_worker, &gj);
    aim_aom_wedge_free(&wg);
    free(rad_r); free(rad_w); free(ang_d3); free(ang_w);
    for (aim_int k = 0; rc == AIM_OK && k < tot; ++k) {
        if (failed[k]) rc = failed[k] == 2 ? AIM_ERR_CONVERGE : AIM_ERR_NOMEM;
    }
    free(failed);
    if (rc != AIM_OK) { aim_aom_points_free(pp); return rc; }
    pp->n = tot;
    return AIM_OK;
}

/* Basin moment matrices of the pair products u_{s,m} u_{s,n} (m <= n, spin s), Cartesian components
 * 1, x, y, z, xx, xy, xz, yy, yz, zz about the basin centre, accumulated in fixed point order. */
typedef struct aim_vxc_moment_job {
    int32_t        n_rank;
    const aim_int *atom_start;
    const aim_int *sorted_pts;
    const double  *centers;  /* [3 * n_atoms] */
    const double  *pts_xyz;
    const double  *pts_w;
    const double  *u_a;      /* [n_pts * n_rank] */
    const double  *u_b;
    double        *mom;      /* [n_atoms * 2 * n_pairs_mn * 10] */
} aim_vxc_moment_job;

static void aim_vxc_moment_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_vxc_moment_job *jb = (aim_vxc_moment_job *)arg;
    const int32_t r = jb->n_rank;
    const size_t n_mn = (size_t)r * (size_t)(r + 1) / 2u;
    for (aim_int a = begin; a < end; ++a) {
        double *M = jb->mom + (size_t)a * 2u * n_mn * 10u;
        memset(M, 0, 2u * n_mn * 10u * sizeof(double));
        const double *c = jb->centers + 3 * a;
        for (aim_int q = jb->atom_start[a]; q < jb->atom_start[a + 1]; ++q) {
            aim_int k = jb->sorted_pts[q];
            double w = jb->pts_w[k];
            if (w == 0.0) continue;
            double x = jb->pts_xyz[3 * k] - c[0], y = jb->pts_xyz[3 * k + 1] - c[1], z = jb->pts_xyz[3 * k + 2] - c[2];
            const double comp[10] = {1.0, x, y, z, x * x, x * y, x * z, y * y, y * z, z * z};
            for (int s = 0; s < 2; ++s) {
                const double *u = (s == 0 ? jb->u_a : jb->u_b) + (size_t)k * (size_t)r;
                double *Ms = M + (size_t)s * n_mn * 10u;
                size_t mn = 0;
                for (int32_t m = 0; m < r; ++m) {
                    double wm = w * u[m];
                    for (int32_t n = m; n < r; ++n, ++mn) {
                        double v = wm * u[n];
                        if (v == 0.0) continue;
                        double *dst = Ms + mn * 10u;
                        for (int t = 0; t < 10; ++t) dst[t] += v * comp[t];
                    }
                }
            }
        }
    }
}

/* Second-order multipole value of -sum_s sum_{m,n} <u_m u_n|1/r12|u_m u_n> between basins A and B with centres
 * R_A, R_B (R = R_B - R_A, D = |R|). Returns the full value and, in *t2, the second-order part. */
static double aim_vxc_far_pair(const double *MA, const double *MB, size_t n_mn, int32_t r,
                               const double R[3], double *t2_out)
{
    const double D2 = R[0] * R[0] + R[1] * R[1] + R[2] * R[2];
    const double D = sqrt(D2), D3 = D2 * D, D5 = D3 * D2;
    double tot0 = 0.0, tot1 = 0.0, tot2 = 0.0;
    for (int s = 0; s < 2; ++s) {
        const double *A = MA + (size_t)s * n_mn * 10u;
        const double *B = MB + (size_t)s * n_mn * 10u;
        size_t mn = 0;
        for (int32_t m = 0; m < r; ++m) {
            for (int32_t n = m; n < r; ++n, ++mn) {
                const double *a = A + mn * 10u, *b = B + mn * 10u;
                const double mult = (m == n) ? 1.0 : 2.0;
                const double qa = a[0], qb = b[0];
                /* second moments as 3x3: xx xy xz / xy yy yz / xz yz zz */
                const double Qa[3][3] = {{a[4], a[5], a[6]}, {a[5], a[7], a[8]}, {a[6], a[8], a[9]}};
                const double Qb[3][3] = {{b[4], b[5], b[6]}, {b[5], b[7], b[8]}, {b[6], b[8], b[9]}};
                double t0 = qa * qb / D;
                double t1 = (R[0] * (a[1] * qb - b[1] * qa) + R[1] * (a[2] * qb - b[2] * qa) +
                             R[2] * (a[3] * qb - b[3] * qa)) / D3;
                double t2 = 0.0;
                for (int i = 0; i < 3; ++i) {
                    for (int j = 0; j < 3; ++j) {
                        double Tij = (3.0 * R[i] * R[j] - (i == j ? D2 : 0.0)) / (2.0 * D5);
                        t2 += Tij * (qa * Qb[i][j] - a[1 + i] * b[1 + j] - b[1 + i] * a[1 + j] + Qa[i][j] * qb);
                    }
                }
                tot0 += mult * t0;
                tot1 += mult * t1;
                tot2 += mult * t2;
            }
        }
    }
    if (t2_out) *t2_out = -tot2;
    return -(tot0 + tot1 + tot2);
}

typedef struct aim_aom_rot {
    int32_t  n_act, n_slots;
    int32_t *slot;      /* [grp->n_ops]: index of the matrix of an operation in U, or -1 */
    double  *U;         /* [n_slots * n_act * n_act] */
    double   worst;     /* largest leakage of the active orbitals out of their span under an operation (first order) */
    int32_t *prod;      /* [n_ops * n_ops]: the product table of the group */
    aim_aom_wedge wg;   /* the wedge of every representative's grid */
    int32_t  have_wg;
} aim_aom_rot;

static void aim_aom_rot_free(aim_aom_rot *r)
{
    if (!r) return;
    free(r->slot); free(r->U); free(r->prod);
    aim_aom_wedge_free(&r->wg);
    memset(r, 0, sizeof(*r));
}

/* the matrices U of the operations flagged in need[], checked against the tolerance of the state: the orbitals orthonormal and
 * mapped onto their span by each of them (the leakage out of it, first order, below the tolerance). Fills the matrix fields
 * of rot only. AIM_ERR_UNSUPPORTED: the matrices are not available (the caller sums over every grid point, as before). */
static int32_t aim_aom_rot_build(const aim_wfn *wfn, const aim_sym_group *grp, const uint8_t *need, int32_t n_act,
                                 const int32_t *act_idx, aim_aom_rot *rot)
{
    rot->n_act = 0; rot->n_slots = 0; rot->worst = 0.0;
    free(rot->slot); free(rot->U);
    rot->slot = NULL; rot->U = NULL;
    if (wfn->mo_C_im || n_act <= 0) return AIM_ERR_UNSUPPORTED;
    /* The AOM of an image basin needs only the representation of the operation on the span of the active orbitals (S_gA = U S_A U^T:
     * the span closed under g and the basins an orbit), and the group is the one that aim_sym_get_wfn certified for the state. The
     * orbital representation refuses a correlated state because it also certifies the pair density of a determinant, which is not
     * what is used here: the representation is built on the orbitals of a view of the state without its cumulant modes. */
    aim_wfn orbitals_view = *wfn;
    const aim_wfn *orb_wfn = wfn;
    if (!wfn->xc_is_det_exchange && wfn->n_xc_modes > 0 && wfn->xc_tier == AIM_XC_EXACT_2RDM && !wfn->pair_unavailable) {
        orbitals_view.n_xc_modes = 0;
        orbitals_view.has_spin_1rdm = 0;
        orb_wfn = &orbitals_view;
    }
    aim_sym_orbital *o = NULL;
    if (aim_sym_orbital_create(orb_wfn, &o, NULL, 0) != AIM_OK) return AIM_ERR_UNSUPPORTED;
    const double tol = grp->state_tol > 0.0 ? grp->state_tol : 1e-8;
    const int32_t n_no = aim_sym_orbital_count(o);
    const size_t nn_full = (size_t)n_no * (size_t)n_no, nn = (size_t)n_act * (size_t)n_act;
    int32_t rc = AIM_ERR_UNSUPPORTED;
    int32_t n_slots = 0;
    double *Uf = (double *)malloc(nn_full * sizeof(double));
    rot->slot = (int32_t *)malloc((size_t)(grp->n_ops > 0 ? grp->n_ops : 1) * sizeof(int32_t));
    if (!Uf || !rot->slot) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t k = 0; k < grp->n_ops; ++k) rot->slot[k] = (need[k] && !grp->ops[k].is_identity) ? n_slots++ : -1;
    rot->U = (double *)malloc((size_t)(n_slots > 0 ? n_slots : 1) * nn * sizeof(double));
    if (!rot->U) { rc = AIM_ERR_NOMEM; goto done; }
    /* the orbitals: the identity gives their overlap matrix; the active set must be orthonormal (its leakage out of its own
     * span under the identity is the departure, first order) */
    {
        const double I3[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, zero[3] = {0, 0, 0};
        double leak = 0.0;
        if (aim_sym_orbital_matrix(o, I3, zero, zero, 1e-6, Uf, NULL, act_idx, n_act, &leak) != AIM_OK) goto done;
        if (!(leak <= tol)) goto done;
        rot->worst = leak;
    }
    for (int32_t op = 0; op < grp->n_ops; ++op) {
        if (rot->slot[op] < 0) continue;
        aim_sym_orbital_report r;
        double leak = 0.0;
        if (aim_sym_orbital_op_matrix(o, grp, op, Uf, &r, act_idx, n_act, &leak) != AIM_OK || !r.closed) goto done;
        if (!(leak <= tol)) goto done;
        double *Us = rot->U + (size_t)rot->slot[op] * nn;
        for (int32_t m = 0; m < n_act; ++m)
            for (int32_t n = 0; n < n_act; ++n)
                Us[(size_t)m * (size_t)n_act + (size_t)n] = Uf[(size_t)act_idx[m] * (size_t)n_no + (size_t)act_idx[n]];
        if (leak > rot->worst) rot->worst = leak;
    }
    rot->n_act = n_act;
    rot->n_slots = n_slots;
    rc = AIM_OK;
done:
    free(Uf);
    aim_sym_orbital_destroy(o);
    if (rc != AIM_OK) { free(rot->slot); free(rot->U); rot->slot = NULL; rot->U = NULL; }
    return rc == AIM_ERR_NOMEM ? rc : (rc == AIM_OK ? AIM_OK : AIM_ERR_UNSUPPORTED);
}

/* The overlap matrices, populations, volumes and quadrupole sums of all atoms from the points that were classified. For each
 * representative c0 and owner B the classified points of its grid (one of each orbit of the subgroup H, weighted by the
 * number of operations of H that fix it, so that the operations of H bring each point of the grid back exactly once) give the
 * blocks W, n, V, Q. The atom c = g_c(c0) has the grid g_c(grid(c0)); an operation k = g_c h of the cosets g_c H takes the
 * points owned by B to points owned by k(B) of that grid, and U(k) W U(k)^T, n, V and R_k Q R_k^T are their blocks. So
 * S_A = sum over (c, h, B) with k(B) = A. Plain sequential sums in a fixed order. */
static int32_t aim_aom_rot_accumulate(
    const aim_wfn *wfn, const aim_aom_rot *rot, const aim_sym_group *grp, const aim_sym_orbits *orb, const aim_aom_wedge *wg,
    int32_t n_atoms, aim_int n_per_atom, int32_t n_ang, const double *pts_xyz, const double *pts_w, const int32_t *pts_owner,
    const double *pts_psi, int32_t n_act, const int32_t *occ_idx, double *S_re, double *N_acc, double *volumes, double *Q_acc,
    int64_t *n_rotated)
{
    const size_t nn = (size_t)n_act * (size_t)n_act;
    const size_t n_blk = (size_t)orb->n_orbits * (size_t)n_atoms;
    double *M = (double *)calloc(n_blk * nn, sizeof(double));
    double *Nb = (double *)calloc(n_blk, sizeof(double));
    double *Vb = (double *)calloc(n_blk, sizeof(double));
    double *Qb = (double *)calloc(n_blk * 9u, sizeof(double));
    unsigned char *used = (unsigned char *)calloc(n_blk, 1u);
    double *T = (double *)malloc(nn * sizeof(double));
    double *occ_w = (double *)malloc((size_t)(n_act > 0 ? n_act : 1) * sizeof(double));
    int32_t rc = AIM_OK;
    if (!M || !Nb || !Vb || !Qb || !used || !T || !occ_w) { rc = AIM_ERR_NOMEM; goto done; }
    for (int32_t m = 0; m < n_act; ++m) occ_w[m] = wfn->no_occ[occ_idx[m]];
    for (int32_t o = 0; o < orb->n_orbits; ++o) {
        const int32_t a = orb->rep_sites[o];
        for (aim_int k = (aim_int)a * n_per_atom; k < ((aim_int)a + 1) * n_per_atom; ++k) {
            double w = pts_w[k];
            if (w == 0.0) continue;
            if (wg && wg->reduced) {
                const size_t ia = (size_t)((k - (aim_int)a * n_per_atom) % (aim_int)n_ang);
                if (wg->skip[(size_t)a * (size_t)n_ang + ia]) continue;
                w /= (double)wg->mult[(size_t)a * (size_t)n_ang + ia];
            }
            const int32_t B = pts_owner[k];
            if (B < 0 || B >= n_atoms) { rc = AIM_ERR_CONVERGE; goto done; }
            const size_t blk = (size_t)o * (size_t)n_atoms + (size_t)B;
            used[blk] = 1;
            const double *pt = pts_xyz + 3 * k;
            const double *pr = pts_psi + (size_t)k * (size_t)n_act;
            double *Mb = M + blk * nn;
            double rho_k = 0.0;
            for (int32_t m = 0; m < n_act; ++m) {
                rho_k += occ_w[m] * pr[m] * pr[m];
                for (int32_t n = m; n < n_act; ++n) {
                    const double v = w * pr[m] * pr[n];
                    Mb[(size_t)m * (size_t)n_act + (size_t)n] += v;
                    if (n != m) Mb[(size_t)n * (size_t)n_act + (size_t)m] += v;
                }
            }
            Nb[blk] += w * rho_k;
            if (rho_k >= 0.001) Vb[blk] += w;
            const double d[3] = {pt[0] - wfn->atom_xyz[3 * B + 0], pt[1] - wfn->atom_xyz[3 * B + 1],
                                 pt[2] - wfn->atom_xyz[3 * B + 2]};
            const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            double *qa = Qb + 9u * blk;
            for (int c1 = 0; c1 < 3; ++c1)
                for (int c2 = 0; c2 < 3; ++c2)
                    qa[3 * c1 + c2] -= w * rho_k * (3.0 * d[c1] * d[c2] - r2 * (c1 == c2 ? 1.0 : 0.0));
        }
    }
    {
        const int32_t n_ops = grp->n_ops;
        int32_t ident = 0;
        for (int32_t k = 0; k < n_ops; ++k) if (grp->ops[k].is_identity) { ident = k; break; }
        for (int32_t c = 0; c < n_atoms && rc == AIM_OK; ++c) {
            const int32_t a0 = orb->site_rep[c];
            const int32_t o = orb->site_orbit_id[a0];
            const int32_t gc = (a0 == c) ? ident : orb->site_rep_op[c];
            const int32_t nh = wg ? wg->n_h[o] : 1;
            for (int32_t ih = 0; ih < nh && rc == AIM_OK; ++ih) {
                const int32_t h = wg ? wg->h_ops[o][ih] : ident;
                const int32_t kop = rot->prod[(size_t)gc * (size_t)n_ops + (size_t)h];
                const aim_sym_op *g = &grp->ops[kop];
                const int is_id = g->is_identity;
                const double *Ug = is_id ? NULL : rot->U + (size_t)rot->slot[kop] * nn;
                for (int32_t B = 0; B < n_atoms; ++B) {
                    const size_t blk = (size_t)o * (size_t)n_atoms + (size_t)B;
                    if (!used[blk]) continue;
                    const int32_t A = (!is_id && g->atom_perm) ? g->atom_perm[B] : B;
                    if (A < 0 || A >= n_atoms) { rc = AIM_ERR_CONVERGE; break; }
                    double *SA = S_re + (size_t)A * nn;
                    if (is_id) {
                        for (size_t i = 0; i < nn; ++i) SA[i] += M[blk * nn + i];
                        for (int i = 0; i < 9; ++i) Q_acc[9 * (size_t)A + (size_t)i] += Qb[9u * blk + (size_t)i];
                    } else {
                        rc = aim_dgemm(0, 0, n_act, n_act, n_act, 1.0, Ug, M + blk * nn, 0.0, T);
                        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_act, n_act, n_act, 1.0, T, Ug, 1.0, SA);
                        if (rc != AIM_OK) break;
                        double Qr[9];
                        aim_sym_apply_tensor2(g, 0, Qb + 9u * blk, Qr);
                        for (int i = 0; i < 9; ++i) Q_acc[9 * (size_t)A + (size_t)i] += Qr[i];
                        ++*n_rotated;
                    }
                    N_acc[A] += Nb[blk];
                    volumes[A] += Vb[blk];
                }
            }
        }
    }
done:
    free(M); free(Nb); free(Vb); free(Qb); free(used); free(T); free(occ_w);
    return rc;
}

const char *aim_aom_status(void)
{
    return AIM_AOM_STATUS;
}

/* ---------------------------------------------------------------------------------------------------------------
 * The pair density of a correlated state in the natural orbitals
 *
 * An exact 2-RDM reaches the wavefunction as the cumulant modes of aim_wfn_set_active_2rdm: the pair density of the state is
 *     rho_2(1,2) = rho(1) rho(2) + sum_m lambda_m M_m(1) M_m(2),   M_m(r) = sum_{mu nu} (M_m)_{mu nu} chi_mu(r) chi_nu(r),
 * and the localization and delocalization indices are the integrals of the cumulant over the basins,
 *     lambda(A) = - int_A int_A Gamma_c,     delta(A,B) = - 2 int_A int_B Gamma_c   (A != B),
 * so that lambda(A) + (1/2) sum_{B != A} delta(A,B) = N(A) exactly when the pair density integrates to (N - 1) rho (every
 * N-representable state), and V_xc(A,B) = int_A int_B Gamma_c / r_12. The modes are products of two orbitals of the reference
 * frame, which for the states of the solver is the span of the natural orbitals, so every mode is a matrix X_m in the natural
 * orbitals, M_m = sum_{pq} (X_m)_{pq} psi_p psi_q, and the basin integral of a mode is the trace of X_m with the AOM.
 *
 * The cumulant is split as Gamma_c = -(1/2) gamma(1,2)^2 + Delta, where the first term is the exchange of the one-matrix
 * gamma(1,2) = sum_p n_p psi_p(1) psi_p(2) (the determinant formula with the natural occupations, which the code below it
 * evaluates exactly as it does for a determinant) and Delta is what the correlation adds. For a CAS state Delta lives in the
 * pairs of the active natural orbitals alone, so its rank is at most n_act (n_act + 1) / 2 whatever the number of inactive
 * orbitals: the correction costs a few modes where the cumulant has hundreds. In the basis of the pairs of natural orbitals
 * (p <= q, phi_pq = psi_p psi_q) the cumulant is a matrix G, the exchange term is diagonal in it, and Delta is the
 * spectral decomposition of G - G_x: lambda'_j and the pair coefficients v_j.
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct aim_corr_modes {
    int32_t  n_mode;        /* modes of Delta */
    int32_t  n_pair;        /* pairs (p <= q) of natural orbitals in their support */
    int32_t *pair_p;        /* [n_pair] */
    int32_t *pair_q;
    double  *lam;           /* [n_mode] */
    double  *vec;           /* [n_mode * n_pair]: coefficients of psi_p psi_q in M'_j */
    double   trace_defect;  /* | sum_m lambda_m (tr X_m)^2 + N |: the cumulant integrates to -N */
    double   rep_defect;    /* the largest weighted distance of a mode from the span of the natural orbitals */
} aim_corr_modes;

static void aim_corr_modes_free(aim_corr_modes *cm)
{
    if (!cm) return;
    free(cm->pair_p); free(cm->pair_q); free(cm->lam); free(cm->vec);
    memset(cm, 0, sizeof(*cm));
}

#define AIM_CORR_MAX_ORBITALS 90      /* pairs: 4095, the matrix G of the correlation: 134 MB */
#define AIM_CORR_REP_TOL      1e-8    /* weighted distance of a mode from the span of the natural orbitals */
#define AIM_CORR_TRACE_TOL    1e-6    /* | tr Gamma_c + N | */
#define AIM_CORR_MODE_REL     1e-10   /* modes of Delta below this fraction of the largest are dropped */
#define AIM_CORR_PAIR_TOL     1e-9    /* pair coefficients of the kept modes below this are dropped */

static int32_t aim_corr_modes_build(const aim_wfn *wfn, int32_t n_orb, const int32_t *orb_idx, aim_corr_modes *cm)
{
    memset(cm, 0, sizeof(*cm));
    if (!wfn || n_orb < 1 || !orb_idx || !wfn->xc_lambdas || !wfn->xc_ao_mats || wfn->n_xc_modes < 1) return AIM_ERR_ARG;
    if (n_orb > AIM_CORR_MAX_ORBITALS) {
        aim_error_detail_set("the correlated AOM path holds the cumulant in the pairs of the natural orbitals: %d orbitals exceed its "
                             "limit of %d", (int)n_orb, AIM_CORR_MAX_ORBITALS);
        return AIM_ERR_UNSUPPORTED;
    }
    const int32_t nao = wfn->nao;
    const size_t n = (size_t)n_orb, nn_ao = (size_t)nao * (size_t)nao;
    const size_t P = n * (n + 1) / 2u;
    double *S = (double *)calloc(nn_ao, sizeof(double));
    double *Cu = (double *)malloc(n * (size_t)nao * sizeof(double));
    double *CS = (double *)malloc(n * (size_t)nao * sizeof(double));
    double *t1 = (double *)malloc(n * (size_t)nao * sizeof(double));
    double *X = (double *)malloc(n * n * sizeof(double));
    double *Mrec = (double *)malloc(nn_ao * sizeof(double));
    double *y = (double *)malloc(P * sizeof(double));
    double *G = (double *)calloc(P * P, sizeof(double));
    int32_t *pp = (int32_t *)malloc(P * sizeof(int32_t));
    int32_t *pq = (int32_t *)malloc(P * sizeof(int32_t));
    double *ev = (double *)malloc(P * sizeof(double));
    double *Vg = (double *)malloc(P * P * sizeof(double));
    int32_t rc = (S && Cu && CS && t1 && X && Mrec && y && G && pp && pq && ev && Vg) ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_md_int1e(wfn, S, NULL, NULL);
    if (rc == AIM_OK) {
        for (size_t p = 0; p < n; ++p) memcpy(Cu + p * (size_t)nao, wfn->no_C + (size_t)orb_idx[p] * (size_t)nao, (size_t)nao * sizeof(double));
        rc = aim_dgemm(0, 0, n_orb, nao, nao, 1.0, Cu, S, 0.0, CS);
    }
    size_t pair_of[AIM_CORR_MAX_ORBITALS][AIM_CORR_MAX_ORBITALS];
    if (rc == AIM_OK) {
        size_t k = 0;
        for (size_t p = 0; p < n; ++p)
            for (size_t q = p; q < n; ++q) {
                pair_of[p][q] = k;
                pp[k] = (int32_t)p;
                pq[k] = (int32_t)q;
                ++k;
            }
    }
    double trace_sum = 0.0, rep_worst = 0.0;
    for (int32_t m = 0; m < wfn->n_xc_modes && rc == AIM_OK; ++m) {
        const double lam = wfn->xc_lambdas[m];
        if (!isfinite(lam)) { rc = AIM_ERR_PRECISION; break; }
        if (fabs(lam) < 1e-14) continue;
        const double *M = wfn->xc_ao_mats + (size_t)m * nn_ao;
        rc = aim_dgemm(0, 0, n_orb, nao, nao, 1.0, CS, M, 0.0, t1);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_orb, n_orb, nao, 1.0, t1, CS, 0.0, X);
        if (rc != AIM_OK) break;
        for (size_t p = 0; p < n; ++p)
            for (size_t q = p + 1; q < n; ++q) {
                const double a = 0.5 * (X[p * n + q] + X[q * n + p]);
                X[p * n + q] = a;
                X[q * n + p] = a;
            }
        /* the mode that the natural orbitals can express: C^T X C against the mode */
        rc = aim_dgemm(0, 0, n_orb, nao, n_orb, 1.0, X, Cu, 0.0, t1);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_orb, 1.0, Cu, t1, 0.0, Mrec);
        if (rc != AIM_OK) break;
        double dnorm = 0.0, mnorm = 0.0;
        for (size_t u = 0; u < nn_ao; ++u) {
            const double d = M[u] - Mrec[u];
            dnorm += d * d;
            mnorm += M[u] * M[u];
        }
        rep_worst = fmax(rep_worst, fabs(lam) * fmax(1.0, sqrt(mnorm)) * sqrt(dnorm));
        double tr = 0.0;
        for (size_t p = 0; p < n; ++p) tr += X[p * n + p];
        trace_sum += lam * tr * tr;
        for (size_t p = 0; p < n; ++p)
            for (size_t q = p; q < n; ++q) y[pair_of[p][q]] = (p == q) ? X[p * n + p] : 2.0 * X[p * n + q];
        for (size_t a = 0; a < P; ++a) {
            const double la = lam * y[a];
            if (la == 0.0) continue;
            double *row = G + a * P;
            for (size_t b = 0; b < P; ++b) row[b] += la * y[b];
        }
    }
    cm->rep_defect = rep_worst;
    cm->trace_defect = fabs(trace_sum + wfn->nelec);
    if (rc == AIM_OK && !(rep_worst <= AIM_CORR_REP_TOL)) {
        aim_error_detail_set("the cumulant modes of this state are not expressed in its natural orbitals (weighted distance %.3e, limit "
                             "%.0e): the 2-RDM was built in another orbital frame", rep_worst, AIM_CORR_REP_TOL);
        rc = AIM_ERR_UNSUPPORTED;
    }
    if (rc == AIM_OK && !(cm->trace_defect <= AIM_CORR_TRACE_TOL)) {
        aim_error_detail_set("the pair density of this state does not integrate to the electron number: |tr Gamma_c + N| = %.3e (limit %.0e)",
                             cm->trace_defect, AIM_CORR_TRACE_TOL);
        rc = AIM_ERR_PRECISION;
    }
    if (rc == AIM_OK) {
        /* subtract the exchange of the one-matrix: diagonal in the pair basis, -n_p^2/2 on (p,p) and -n_p n_q on (p,q) */
        for (size_t p = 0; p < n; ++p)
            for (size_t q = p; q < n; ++q) {
                const double np = wfn->no_occ[orb_idx[p]], nq = wfn->no_occ[orb_idx[q]];
                const size_t a = pair_of[p][q];
                G[a * P + a] -= (p == q) ? (-0.5 * np * np) : (-np * nq);
            }
        for (size_t a = 0; a < P; ++a)
            for (size_t b = a + 1; b < P; ++b) {
                const double s = 0.5 * (G[a * P + b] + G[b * P + a]);
                G[a * P + b] = s;
                G[b * P + a] = s;
            }
        rc = aim_dsyev((int32_t)P, G, ev, Vg);
    }
    if (rc == AIM_OK) {
        double emax = 0.0;
        for (size_t j = 0; j < P; ++j) emax = fmax(emax, fabs(ev[j]));
        const double thr = fmax(1e-14, AIM_CORR_MODE_REL * emax);
        int32_t n_keep = 0;
        for (size_t j = 0; j < P; ++j) if (fabs(ev[j]) > thr) ++n_keep;
        int32_t *keep = (int32_t *)malloc((size_t)(n_keep > 0 ? n_keep : 1) * sizeof(int32_t));
        unsigned char *in_support = (unsigned char *)calloc(P, 1u);
        if (!keep || !in_support) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            int32_t k = 0;
            for (size_t j = 0; j < P; ++j) if (fabs(ev[j]) > thr) keep[k++] = (int32_t)j;
            for (size_t a = 0; a < P; ++a)
                for (int32_t k2 = 0; k2 < n_keep; ++k2)
                    if (fabs(Vg[a * P + (size_t)keep[k2]]) > AIM_CORR_PAIR_TOL) { in_support[a] = 1; break; }
            int32_t n_pair = 0;
            for (size_t a = 0; a < P; ++a) n_pair += in_support[a] ? 1 : 0;
            cm->n_mode = n_keep;
            cm->n_pair = n_pair;
            cm->pair_p = (int32_t *)malloc((size_t)(n_pair > 0 ? n_pair : 1) * sizeof(int32_t));
            cm->pair_q = (int32_t *)malloc((size_t)(n_pair > 0 ? n_pair : 1) * sizeof(int32_t));
            cm->lam = (double *)malloc((size_t)(n_keep > 0 ? n_keep : 1) * sizeof(double));
            cm->vec = (double *)malloc((size_t)(n_keep > 0 ? n_keep : 1) * (size_t)(n_pair > 0 ? n_pair : 1) * sizeof(double));
            if (!cm->pair_p || !cm->pair_q || !cm->lam || !cm->vec) rc = AIM_ERR_NOMEM;
        }
        if (rc == AIM_OK) {
            int32_t s = 0;
            for (size_t a = 0; a < P; ++a) {
                if (!in_support[a]) continue;
                cm->pair_p[s] = pp[a];
                cm->pair_q[s] = pq[a];
                for (int32_t k = 0; k < cm->n_mode; ++k) cm->vec[(size_t)k * (size_t)cm->n_pair + (size_t)s] = Vg[a * P + (size_t)keep[k]];
                ++s;
            }
            for (int32_t k = 0; k < cm->n_mode; ++k) cm->lam[k] = ev[keep[k]];
        }
        free(keep); free(in_support);
    }
    free(S); free(Cu); free(CS); free(t1); free(X); free(Mrec); free(y); free(G); free(pp); free(pq); free(ev); free(Vg);
    if (rc != AIM_OK) aim_corr_modes_free(cm);
    return rc;
}

static int32_t aim_aom_integrate(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_atoms,
    const aim_atom_result *atoms_opt,
    aim_aom_atom_result *aom_out,
    double *aom_re_out,
    double *delta_out,
    double *vxc_pair_out)
{
    if (!wfn || n_atoms <= 0 || !aom_out || wfn->n_no <= 0 || !wfn->no_occ || !wfn->no_C) {
        return AIM_ERR_ARG;
    }
    if (n_atoms != wfn->n_atoms) return AIM_ERR_ARG;
    /* the localization and delocalization indices come from the exchange of the determinant, or from the exact pair density
     * of a correlated state (an exact 2-RDM: the cumulant modes of aim_wfn_set_active_2rdm, exactly representable in the
     * natural orbitals); a Kohn-Sham model carries that exchange scaled by the exact-exchange coefficient, which no index of
     * the determinant is, and low-rank modes with a residual are not an exact pair density */
    const int correlated = !wfn->xc_is_det_exchange && wfn->nelec > 1.0 + 1e-6 && wfn->xc_tier == AIM_XC_EXACT_2RDM &&
                           !wfn->pair_unavailable && wfn->n_xc_modes > 0 && wfn->xc_lambdas && wfn->xc_ao_mats;
    aim_corr_modes cm;
    memset(&cm, 0, sizeof(cm));
    if (wfn->n_edf || wfn->pair_unavailable || wfn->xc_tier == AIM_XC_KS_DFT ||
        (wfn->nelec > 1.0 + 1e-6 && !wfn->xc_is_det_exchange && !correlated)) {
        aim_error_detail_set("AOM localization and delocalization need the exchange of a determinant or the exact pair density "
                             "of a correlated state (an exact 2-RDM); this state carries neither (pair-density tier %d)",
                             (int)wfn->xc_tier);
        return AIM_ERR_UNSUPPORTED;
    }
    for (int32_t i = 0; i < wfn->n_no; ++i)
        if (!(wfn->no_occ[i] >= 0.0 && wfn->no_occ[i] <= 2.0 + AIM_OCC_TOL))
            return AIM_ERR_UNSUPPORTED;
    if (correlated) {
        /* the pair density of a correlated state is read before any grid is built: a state whose modes the natural orbitals do not express
         * is refused by name at once. Every natural orbital is kept (the list below is the identity). */
        int32_t *all = (int32_t *)malloc((size_t)wfn->n_no * sizeof(int32_t));
        if (!all) return AIM_ERR_NOMEM;
        for (int32_t i = 0; i < wfn->n_no; ++i) all[i] = i;
        const int32_t crc = aim_corr_modes_build(wfn, wfn->n_no, all, &cm);
        free(all);
        if (crc != AIM_OK) return crc;
    }

    int64_t t_stage = aim_sym_now_ns();
    const int32_t nno = wfn->n_no;
    double *att_cap = (double *)malloc(4u * (size_t)n_atoms * sizeof(double));
    if (!att_cap) return AIM_ERR_NOMEM;
    double *attr_xyz = att_cap + n_atoms;
    aim_find_basin_attractors(wfn, attr_xyz, att_cap);

    aim_basin_field bf;
    memset(&bf, 0, sizeof(bf));
    bf.user = wfn;
    bf.n_scratch = (aim_int)AIM_AO_JET_NCOMP(2) * (aim_int)(wfn->nao > 0 ? wfn->nao : 1);
    bf.log_density = aim_obs_log_density;
    bf.log_hessian = aim_obs_log_hessian;
    bf.density = aim_obs_density;
    bf.n_attr = n_atoms;
    bf.attr_xyz = attr_xyz;
    bf.attr_cap = att_cap;
    bf.n_center = n_atoms;
    bf.center_xyz = wfn->atom_xyz;

    aim_sym_group sym_grp;
    aim_sym_orbits sym_orb;
    memset(&sym_grp, 0, sizeof(sym_grp));
    memset(&sym_orb, 0, sizeof(sym_orb));
    int have_sym = 0;
    if (n_atoms > 1 &&
        aim_sym_get_wfn(ctx, wfn, &sym_grp) == AIM_OK && sym_grp.n_ops > 1 &&
        aim_sym_build_orbits(&sym_grp, n_atoms, wfn->atom_xyz, 0.0, &sym_orb) == AIM_OK &&
        sym_orb.n_orbits < n_atoms) {
        have_sym = 1;
    }

    int32_t capture = aim_basin_fit_capture(&bf, att_cap);
    int32_t rc = capture > 0 ? AIM_ERR_CONVERGE : capture;
    if (rc != AIM_OK) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(att_cap);
        return rc;
    }

    aim_sym_stage_add(ctx, AIM_SYM_STAGE_AOM_SETUP, t_stage);
    t_stage = aim_sym_now_ns();
    int32_t n_r = 0, n_ang = 0;
    double *rad_r = NULL, *rad_w = NULL, *ang_d3 = NULL, *ang_w = NULL;
    int32_t grid_rc = aim_quad_build_multicenter_grid(
        ctx, AIM_QUAD_RAD_BECKE, 0.85, 80.0, &bf, n_atoms, wfn->atom_xyz,
        have_sym ? &sym_orb : NULL, 50, &n_r, &rad_r, &rad_w, &n_ang, &ang_d3, &ang_w);
    aim_sym_stage_add(ctx, AIM_SYM_STAGE_AOM_TUNE, t_stage);
    if (grid_rc != AIM_OK) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(att_cap);
        return grid_rc;
    }
    if (n_r > INT32_MAX / n_ang ||
        (size_t)n_atoms > SIZE_MAX / (size_t)n_r / (size_t)n_ang / (3u * sizeof(double))) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(att_cap);
        return AIM_ERR_RANGE;
    }
    const aim_int tot_pts = (aim_int)n_atoms * (aim_int)n_r * (aim_int)n_ang;
    if ((size_t)tot_pts > SIZE_MAX / (size_t)nno / sizeof(double) ||
        (size_t)n_atoms > SIZE_MAX / (size_t)nno / (size_t)nno / sizeof(double) ||
        n_atoms > AIM_MAX_SQUARE) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(att_cap);
        return AIM_ERR_RANGE;
    }

    /* Count active occupied orbitals and compute per-spin occupations */
    int32_t *occ_idx = (int32_t *)malloc((size_t)nno * sizeof(int32_t));
    double *occ_a = (double *)malloc((size_t)nno * sizeof(double));
    double *occ_b = (double *)malloc((size_t)nno * sizeof(double));
    double *pts_xyz = (double *)malloc(3u * (size_t)tot_pts * sizeof(double));
    double *pts_w = (double *)malloc((size_t)tot_pts * sizeof(double));
    int32_t *pts_owner = (int32_t *)malloc((size_t)tot_pts * sizeof(int32_t));
    if (!occ_idx || !occ_a || !occ_b || !pts_xyz || !pts_w || !pts_owner) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(att_cap);
        free(occ_idx); free(occ_a); free(occ_b);
        free(pts_xyz); free(pts_w); free(pts_owner);
        return AIM_ERR_NOMEM;
    }
    int32_t n_occ_act = 0;
    for (int32_t i = 0; i < nno; ++i) {
        double oc = wfn->no_occ[i];
        /* a correlated state keeps every natural orbital: the cumulant modes are projected on all of them */
        if (oc <= 1e-12 && !aom_re_out && !correlated) continue;
        occ_idx[n_occ_act] = i;
        uint8_t sp = oc > 1e-12 && wfn->no_spin ? wfn->no_spin[i] : AIM_SPIN_ANY;
        if (correlated) {
            /* the spin-summed one-matrix exchange -(1/2) gamma(1,2)^2 of the natural orbitals, in either spin channel at half the
             * occupation; the correlation of the pair density is the cumulant correction below */
            occ_a[n_occ_act] = 0.5 * oc; occ_b[n_occ_act] = 0.5 * oc;
        } else if (sp == AIM_SPIN_ALPHA) {
            occ_a[n_occ_act] = oc; occ_b[n_occ_act] = 0.0;
        } else if (sp == AIM_SPIN_BETA) {
            occ_a[n_occ_act] = 0.0; occ_b[n_occ_act] = oc;
        } else if (oc > 1.0 + 1e-6) {
            occ_a[n_occ_act] = 0.5 * oc; occ_b[n_occ_act] = 0.5 * oc;
        } else if (fabs(oc - 1.0) <= 1e-5) {
            occ_a[n_occ_act] = oc; occ_b[n_occ_act] = 0.0;
        } else {
            occ_a[n_occ_act] = 0.5 * oc; occ_b[n_occ_act] = 0.5 * oc;
        }
        ++n_occ_act;
    }

    /* the atoms that are the image of another take their overlap matrices from the representation of the operation on
     * the active orbitals (obs.partner_rotation); the orbitals are then evaluated on the representatives' grids only */
    aim_aom_rot rot;
    memset(&rot, 0, sizeof(rot));
    int use_rot = 0;
    const int rot_param = aim_ctx_param_i64_or(ctx, "obs.partner_rotation", 1) != 0;
    if (have_sym) {
        /* the angular rule of every representative in the frame of its stabilizer (always: the sum over every point is
         * tested against the reduced one on the same grid), and with the rotation the subgroup that reduces its points */
        rot.prod = aim_aom_product_table(&sym_grp);
        rot.have_wg = rot.prod && aim_aom_wedge_build(&sym_grp, &sym_orb, n_atoms, wfn->atom_xyz, n_ang, ang_d3, ang_w,
                                                      rot_param, &rot.wg) == AIM_OK;
        if (rot_param && rot.prod) {
            uint8_t *need = (uint8_t *)calloc((size_t)(sym_grp.n_ops > 0 ? sym_grp.n_ops : 1), 1u);
            if (need) {
                int32_t ident = 0;
                for (int32_t k = 0; k < sym_grp.n_ops; ++k) if (sym_grp.ops[k].is_identity) { ident = k; break; }
                for (int32_t c = 0; c < n_atoms; ++c) {
                    const int32_t a0 = sym_orb.site_rep[c], o = sym_orb.site_orbit_id[a0];
                    const int32_t gc = (a0 == c) ? ident : sym_orb.site_rep_op[c];
                    const int32_t nh = rot.have_wg ? rot.wg.n_h[o] : 1;
                    for (int32_t ih = 0; ih < nh; ++ih) {
                        const int32_t h = rot.have_wg ? rot.wg.h_ops[o][ih] : ident;
                        need[rot.prod[(size_t)gc * (size_t)sym_grp.n_ops + (size_t)h]] = 1;
                    }
                }
                use_rot = aim_aom_rot_build(wfn, &sym_grp, need, n_occ_act, occ_idx, &rot) == AIM_OK;
                free(need);
            }
        }
        if (!use_rot && rot.have_wg && rot.wg.reduced) {
            /* no matrices: the grids keep the frames of the stabilizers and every point is classified */
            aim_aom_wedge_free(&rot.wg);
            rot.have_wg = aim_aom_wedge_build(&sym_grp, &sym_orb, n_atoms, wfn->atom_xyz, n_ang, ang_d3, ang_w, 0, &rot.wg) == AIM_OK;
        }
    }

    double *pts_psi_re = (double *)malloc((size_t)tot_pts * (size_t)(n_occ_act > 0 ? n_occ_act : 1) * sizeof(double));
    double *pts_psi_im = wfn->mo_C_im ? (double *)malloc((size_t)tot_pts * (size_t)(n_occ_act > 0 ? n_occ_act : 1) * sizeof(double)) : NULL;
    unsigned char *failed = (unsigned char *)calloc((size_t)tot_pts, 1u);
    if (!pts_psi_re || (wfn->mo_C_im && !pts_psi_im) || !failed) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(rad_r); free(rad_w); free(ang_d3); free(ang_w); free(att_cap);
        free(occ_idx); free(occ_a); free(occ_b);
        free(pts_xyz); free(pts_w); free(pts_owner); free(pts_psi_re); free(pts_psi_im); free(failed);
        aim_aom_rot_free(&rot);
        return AIM_ERR_NOMEM;
    }

    aim_aom_grid_job gj;
    gj.wfn = wfn;
    gj.bf = &bf;
    gj.nat = n_atoms;
    gj.at_xyz = wfn->atom_xyz;
    gj.n_r = n_r;
    gj.n_ang = n_ang;
    gj.rad_r = rad_r; gj.rad_w = rad_w;
    gj.ang_dir3 = ang_d3; gj.ang_w = ang_w;
    gj.n_occ_act = n_occ_act;
    gj.occ_idx = occ_idx; gj.occ_alpha = occ_a; gj.occ_beta = occ_b;
    gj.pts_xyz = pts_xyz; gj.pts_w = pts_w;
    gj.pts_owner = pts_owner;
    gj.pts_psi_re = pts_psi_re;
    gj.pts_psi_im = pts_psi_im;
    gj.failed = failed;
    gj.sym_grp = have_sym ? &sym_grp : NULL;
    gj.sym_orb = have_sym ? &sym_orb : NULL;
    gj.atom_dirs = (have_sym && rot.have_wg) ? rot.wg.dirs : NULL;
    gj.dir_skip = (use_rot && rot.have_wg && rot.wg.reduced) ? rot.wg.skip : NULL;
    gj.img_wedge = NULL;
    gj.phase = 0;

    t_stage = aim_sym_now_ns();
    aim_parallel_for(ctx, tot_pts, aim_aom_grid_worker, &gj);
    int64_t n_classified = 0;
    if (gj.dir_skip) {
        /* the reduction is verified at run time: a sample of the skipped points is classified and must belong to the image
         * of the owner of its representative; otherwise every point of the representatives' grids is classified */
        int32_t vrc = aim_aom_wedge_verify(&bf, &rot.wg, &sym_grp, &sym_orb, wfn->atom_xyz, n_r, rad_r,
                                           (aim_int)n_r * (aim_int)n_ang, pts_w, pts_owner, &n_classified);
        if (vrc != AIM_OK) {
            aim_aom_wedge_free(&rot.wg);
            rot.have_wg = aim_aom_wedge_build(&sym_grp, &sym_orb, n_atoms, wfn->atom_xyz, n_ang, ang_d3, ang_w, 0, &rot.wg) == AIM_OK;
            gj.atom_dirs = rot.have_wg ? rot.wg.dirs : NULL;
            gj.dir_skip = NULL;
            aim_parallel_for(ctx, tot_pts, aim_aom_grid_worker, &gj);
        }
    }
    aim_sym_stage_add(ctx, AIM_SYM_STAGE_AOM_GRID, t_stage);
    t_stage = aim_sym_now_ns();
    if (have_sym && !use_rot) aim_parallel_for(ctx, tot_pts, aim_aom_partner_worker, &gj);
    aim_sym_stage_add(ctx, AIM_SYM_STAGE_AOM_PARTNER, t_stage);
    {
        /* the points that were classified and given orbital values: the reduced set of the representatives with the
         * rotation, every point of their grids without it (and the partners' images) */
        int64_t n_rep_pts = 0;
        const int64_t n_per = (int64_t)n_r * (int64_t)n_ang;
        if (!have_sym) {
            n_rep_pts = (int64_t)n_atoms * n_per;
        } else {
            for (int32_t o = 0; o < sym_orb.n_orbits; ++o) {
                int64_t n_dir = n_ang;
                if (gj.dir_skip) {
                    n_dir = 0;
                    const size_t a = (size_t)sym_orb.rep_sites[o];
                    for (int32_t j = 0; j < n_ang; ++j) n_dir += gj.dir_skip[a * (size_t)n_ang + (size_t)j] ? 0 : 1;
                }
                n_rep_pts += n_dir * (int64_t)n_r;
            }
        }
        if (n_atoms > 1) aim_sym_work_add(ctx, AIM_SYM_WORK_AOM_OWNER, n_rep_pts + n_classified);
        aim_sym_work_add(ctx, AIM_SYM_WORK_AOM_PSI, (have_sym && use_rot) ? n_rep_pts : n_rep_pts + (have_sym ? (int64_t)(n_atoms - sym_orb.n_orbits) * n_per : 0));
    }
    free(rad_r); free(rad_w); free(ang_d3); free(ang_w);

    /* The pair term gets its own point set, built while the basin field (and its capture data) is alive. */
    aim_aom_points pp;
    memset(&pp, 0, sizeof(pp));
    double *pp_ctr = NULL;
    int32_t pp_rc = AIM_OK;
    if (vxc_pair_out && n_atoms > 1 && n_occ_act > 0) {
        const double ptol = aim_ctx_param_f64_or(ctx, "obs.vxc_pair_tol", 1e-4);
        pp_rc = aim_aom_points_build(ctx, wfn, &bf, n_atoms, have_sym ? &sym_grp : NULL, have_sym ? &sym_orb : NULL,
                                     ptol, n_occ_act, occ_idx, occ_a, occ_b, &pp);
        if (pp_rc == AIM_OK) {
            pp_ctr = (double *)malloc(3u * (size_t)n_atoms * sizeof(double));
            if (pp_ctr) memcpy(pp_ctr, attr_xyz, 3u * (size_t)n_atoms * sizeof(double));
            else pp_rc = AIM_ERR_NOMEM;
        }
    }
    free(att_cap);

    for (aim_int k = 0; rc == AIM_OK && k < tot_pts; ++k) {
        if (failed[k]) { rc = failed[k] == 2 ? AIM_ERR_CONVERGE : AIM_ERR_NOMEM; break; }
    }
    free(failed);
    if (rc != AIM_OK) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(occ_idx); free(occ_a); free(occ_b);
        free(pts_xyz); free(pts_w); free(pts_owner); free(pts_psi_re); free(pts_psi_im);
        aim_aom_points_free(&pp); free(pp_ctr);
        aim_aom_rot_free(&rot);
        return rc;
    }

    size_t mat_sz = (size_t)n_atoms * (size_t)n_occ_act * (size_t)n_occ_act;
    double *S_re = (double *)calloc(mat_sz > 0 ? mat_sz : 1u, sizeof(double));
    double *S_im = wfn->mo_C_im ? (double *)calloc(mat_sz > 0 ? mat_sz : 1u, sizeof(double)) : NULL;
    double *Q_acc = (double *)calloc(9u * (size_t)n_atoms, sizeof(double));
    double *N_acc = (double *)calloc(2u*(size_t)n_atoms, sizeof(double));
    if (!S_re || (wfn->mo_C_im && !S_im) || !Q_acc || !N_acc) {
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(S_re); free(S_im); free(Q_acc); free(N_acc);
        free(occ_idx); free(occ_a); free(occ_b);
        free(pts_xyz); free(pts_w); free(pts_owner); free(pts_psi_re); free(pts_psi_im);
        aim_aom_points_free(&pp); free(pp_ctr);
        aim_aom_rot_free(&rot);
        return AIM_ERR_NOMEM;
    }

    double *volumes = N_acc + n_atoms;
    t_stage = aim_sym_now_ns();
    if (use_rot) {
        int64_t n_rotated = 0;
        rc = aim_aom_rot_accumulate(wfn, &rot, &sym_grp, &sym_orb, rot.have_wg ? &rot.wg : NULL, n_atoms,
                                    (aim_int)n_r * (aim_int)n_ang, n_ang, pts_xyz, pts_w, pts_owner, pts_psi_re, n_occ_act,
                                    occ_idx, S_re, N_acc, volumes, Q_acc, &n_rotated);
        aim_sym_work_add(ctx, AIM_SYM_WORK_AOM_ROTATED, n_rotated);
        if (rc != AIM_OK) {
            aim_aom_rot_free(&rot);
            aim_sym_orbits_free(&sym_orb);
            aim_sym_group_free(&sym_grp);
            free(S_re); free(S_im); free(Q_acc); free(N_acc);
            free(occ_idx); free(occ_a); free(occ_b);
            free(pts_xyz); free(pts_w); free(pts_owner); free(pts_psi_re); free(pts_psi_im);
            aim_aom_points_free(&pp); free(pp_ctr);
            return rc;
        }
    }
    /* Bit-deterministic sequential reduction over sorted grid points */
    for (aim_int k = 0; !use_rot && k < tot_pts; ++k) {
        int32_t a = pts_owner[k];
        double w = pts_w[k];
        if (w == 0.0) continue;
        const double *pt = pts_xyz + 3 * k;
        const double *pr = pts_psi_re + (size_t)k * (size_t)n_occ_act;
        const double *pim = pts_psi_im ? (pts_psi_im + (size_t)k * (size_t)n_occ_act) : NULL;

        double rho_k = 0.0;
        double *Sa_re = S_re + (size_t)a * (size_t)n_occ_act * (size_t)n_occ_act;
        double *Sa_im = S_im ? (S_im + (size_t)a * (size_t)n_occ_act * (size_t)n_occ_act) : NULL;
        for (int32_t m = 0; m < n_occ_act; ++m) {
            double occ = wfn->no_occ[occ_idx[m]];
            double pm2 = pr[m] * pr[m] + (pim ? (pim[m] * pim[m]) : 0.0);
            rho_k += occ * pm2;
            for (int32_t n = m; n < n_occ_act; ++n) {
                double vr = w * (pr[m] * pr[n] + (pim ? (pim[m] * pim[n]) : 0.0));
                Sa_re[(size_t)m * (size_t)n_occ_act + (size_t)n] += vr;
                if (n != m) Sa_re[(size_t)n * (size_t)n_occ_act + (size_t)m] += vr;
                if (Sa_im && pim) {
                    double vi = w * (pr[m] * pim[n] - pim[m] * pr[n]);
                    Sa_im[(size_t)m * (size_t)n_occ_act + (size_t)n] += vi;
                    if (n != m) Sa_im[(size_t)n * (size_t)n_occ_act + (size_t)m] -= vi;
                }
            }
        }
        N_acc[a] += w * rho_k;
        if (rho_k >= 0.001) volumes[a] += w;
        double d[3] = {
            pt[0] - wfn->atom_xyz[3 * a + 0],
            pt[1] - wfn->atom_xyz[3 * a + 1],
            pt[2] - wfn->atom_xyz[3 * a + 2]
        };
        double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        double *qa = Q_acc + 9 * a;
        for (int c1 = 0; c1 < 3; ++c1) {
            for (int c2 = 0; c2 < 3; ++c2) {
                double kron = (c1 == c2) ? 1.0 : 0.0;
                qa[3 * c1 + c2] -= w * rho_k * (3.0 * d[c1] * d[c2] - r2 * kron);
            }
        }
    }

    aim_sym_stage_add(ctx, AIM_SYM_STAGE_AOM_ACCUM, t_stage);
    if (have_sym) {
        for (int32_t a = 0; a < n_atoms; ++a) {
            int32_t rep = sym_orb.site_rep[a];
            if (rep == a) continue;
            N_acc[a] = N_acc[rep];
            volumes[a] = volumes[rep];
            aim_sym_apply_tensor2(&sym_grp.ops[sym_orb.site_rep_op[a]], 0,
                                  Q_acc + 9 * rep, Q_acc + 9 * a);
        }
    }

    if (aom_re_out) {
        memset(aom_re_out, 0, (size_t)n_atoms * (size_t)nno * (size_t)nno * sizeof(double));
        for (int32_t a = 0; a < n_atoms; ++a) {
            const double *Sa_re = S_re + (size_t)a * (size_t)n_occ_act * (size_t)n_occ_act;
            double *dst = aom_re_out + (size_t)a * (size_t)nno * (size_t)nno;
            for (int32_t m = 0; m < n_occ_act; ++m) {
                for (int32_t n = 0; n < n_occ_act; ++n) {
                    dst[(size_t)occ_idx[m] * (size_t)nno + (size_t)occ_idx[n]] =
                        Sa_re[(size_t)m * (size_t)n_occ_act + (size_t)n];
                }
            }
        }
    }

    double *del = (double *)calloc((size_t)n_atoms * (size_t)n_atoms, sizeof(double));
    double *lam_corr = correlated ? (double *)calloc((size_t)n_atoms, sizeof(double)) : NULL;
    double *del_corr = correlated ? (double *)calloc((size_t)n_atoms * (size_t)n_atoms, sizeof(double)) : NULL;
    if (!del || (correlated && (!lam_corr || !del_corr))) {
        free(del); free(lam_corr); free(del_corr);
        aim_aom_rot_free(&rot);
        aim_sym_orbits_free(&sym_orb);
        aim_sym_group_free(&sym_grp);
        free(S_re); free(S_im); free(Q_acc); free(N_acc);
        free(occ_idx); free(occ_a); free(occ_b);
        free(pts_xyz); free(pts_w); free(pts_owner); free(pts_psi_re); free(pts_psi_im);
        aim_aom_points_free(&pp); free(pp_ctr);
        return AIM_ERR_NOMEM;
    }
    if (correlated) {
        /* the correlation of the pair density on top of the one-matrix exchange that the loops below evaluate: the basin integrals of
         * its modes are mu_j(A) = sum_pq v_j(pq) S^A_pq, lambda(A) -= sum_j l_j mu_j(A)^2, delta(A,B) -= 2 sum_j l_j mu_j(A) mu_j(B);
         * the modes were built above on all natural orbitals, which are the active list (n_occ_act = n_no) */
        if (n_occ_act != wfn->n_no) rc = AIM_ERR_PRECISION;
        if (rc == AIM_OK && cm.n_mode > 0) {
            double *mu = (double *)calloc((size_t)n_atoms * (size_t)cm.n_mode, sizeof(double));
            if (!mu) rc = AIM_ERR_NOMEM;
            for (int32_t a = 0; rc == AIM_OK && a < n_atoms; ++a) {
                const double *Sa = S_re + (size_t)a * (size_t)n_occ_act * (size_t)n_occ_act;
                for (int32_t j = 0; j < cm.n_mode; ++j) {
                    double v = 0.0;
                    for (int32_t s = 0; s < cm.n_pair; ++s)
                        v += cm.vec[(size_t)j * (size_t)cm.n_pair + (size_t)s] *
                             Sa[(size_t)cm.pair_p[s] * (size_t)n_occ_act + (size_t)cm.pair_q[s]];
                    mu[(size_t)a * (size_t)cm.n_mode + (size_t)j] = v;
                }
            }
            for (int32_t a = 0; rc == AIM_OK && a < n_atoms; ++a) {
                for (int32_t b = 0; b < n_atoms; ++b) {
                    double v = 0.0;
                    for (int32_t j = 0; j < cm.n_mode; ++j)
                        v += cm.lam[j] * mu[(size_t)a * (size_t)cm.n_mode + (size_t)j] * mu[(size_t)b * (size_t)cm.n_mode + (size_t)j];
                    if (a == b) lam_corr[a] = -v;
                    else del_corr[(size_t)a * (size_t)n_atoms + (size_t)b] = -2.0 * v;
                }
            }
            free(mu);
        }
        if (rc != AIM_OK) {
            free(del); free(lam_corr); free(del_corr);
            aim_corr_modes_free(&cm);
            aim_aom_rot_free(&rot);
            aim_sym_orbits_free(&sym_orb);
            aim_sym_group_free(&sym_grp);
            free(S_re); free(S_im); free(Q_acc); free(N_acc);
            free(occ_idx); free(occ_a); free(occ_b);
            free(pts_xyz); free(pts_w); free(pts_owner); free(pts_psi_re); free(pts_psi_im);
            aim_aom_points_free(&pp); free(pp_ctr);
            return rc;
        }
    }

    /* An at-most-one-electron state has zero pair density even for a mixed
     * 1-RDM. Its exact exchange-correlation hole is -rho(r)rho(r'), so
     * lambda(A) = N(A)^2 and delta(A,B) = 2 N(A)N(B). For a determinant
     * use the spin-resolved occupied-orbital projector. */
    const int one_electron = wfn->nelec <= 1.0 + 1e-6;
    for (int32_t a = 0; a < n_atoms; ++a) {
        const double *Sa_re = S_re + (size_t)a * (size_t)n_occ_act * (size_t)n_occ_act;
        const double *Sa_im = S_im ? (S_im + (size_t)a * (size_t)n_occ_act * (size_t)n_occ_act) : NULL;
        double lam = one_electron ? N_acc[a] * N_acc[a] : 0.0;
        for (int32_t m = 0; !one_electron && m < n_occ_act; ++m) {
            for (int32_t n = 0; n < n_occ_act; ++n) {
                double wxc = occ_a[m] * occ_a[n] + occ_b[m] * occ_b[n];
                double sr = Sa_re[(size_t)m * (size_t)n_occ_act + (size_t)n];
                double si = Sa_im ? Sa_im[(size_t)m * (size_t)n_occ_act + (size_t)n] : 0.0;
                lam += wxc * (sr * sr + si * si);
            }
        }
        if (correlated) lam += lam_corr[a];
        aom_out[a].atom_index = a;
        aom_out[a].N = N_acc[a];
        aom_out[a].lambda_loc = lam;

        double dtot = 0.0;
        for (int32_t b = 0; b < n_atoms; ++b) {
            if (b == a) continue;
            const double *Sb_re = S_re + (size_t)b * (size_t)n_occ_act * (size_t)n_occ_act;
            const double *Sb_im = S_im ? (S_im + (size_t)b * (size_t)n_occ_act * (size_t)n_occ_act) : NULL;
            double dab = one_electron ? 2.0 * N_acc[a] * N_acc[b] : 0.0;
            for (int32_t m = 0; !one_electron && m < n_occ_act; ++m) {
                for (int32_t n = 0; n < n_occ_act; ++n) {
                    double wxc = occ_a[m] * occ_a[n] + occ_b[m] * occ_b[n];
                    double ar = Sa_re[(size_t)m * (size_t)n_occ_act + (size_t)n];
                    double ai = Sa_im ? Sa_im[(size_t)m * (size_t)n_occ_act + (size_t)n] : 0.0;
                    double br = Sb_re[(size_t)n * (size_t)n_occ_act + (size_t)m];
                    double bi = Sb_im ? Sb_im[(size_t)n * (size_t)n_occ_act + (size_t)m] : 0.0;
                    dab += 2.0 * wxc * (ar * br - ai * bi);
                }
            }
            if (correlated) dab += del_corr[(size_t)a * (size_t)n_atoms + (size_t)b];
            del[(size_t)a * (size_t)n_atoms + (size_t)b] = dab;
            dtot += dab;
        }
        del[(size_t)a * (size_t)n_atoms + (size_t)a] = lam;

        aom_out[a].deloc_total = dtot;
        aom_out[a].percent_loc = (N_acc[a] > 1e-12) ? (lam / N_acc[a]) : 0.0;
        aom_out[a].variance = N_acc[a] - lam;
        aom_out[a].sum_rule_residual = N_acc[a] - (lam + 0.5 * dtot);
        memcpy(aom_out[a].quadrupole_traceless, Q_acc + 9 * a, 9u * sizeof(double));
        double vol = (atoms_opt && isfinite(atoms_opt[a].volume) && atoms_opt[a].volume > 0.0)
                   ? atoms_opt[a].volume
                   : volumes[a];
        aom_out[a].r_nonbonded = (vol > 0.0) ? pow((3.0 * vol) / (4.0 * AIM_PI), 1.0 / 3.0) : NAN;
        aom_out[a].r_bonded = NAN;
    }

    if (delta_out) memcpy(delta_out, del, (size_t)n_atoms * (size_t)n_atoms * sizeof(double));

    if (vxc_pair_out) memset(vxc_pair_out, 0, (size_t)n_atoms * (size_t)n_atoms * sizeof(double));

    /* Interbasin exchange-correlation energy V_xc(A, B) = -sum_s int_A int_B |gamma_s(1,2)|^2 / r12 (two-way),
     * on its own point set: points of negligible weighted density are pruned per basin (bounded mass), well-separated
     * pairs use the second-order basin multipole expansion when its second-order term is below obs.vxc_far_tol,
     * and the remaining pairs are summed directly. */
    if (vxc_pair_out && n_atoms > 1 && n_occ_act > 0 && pp_rc != AIM_OK) rc = pp_rc;
    if (vxc_pair_out && n_atoms > 1 && n_occ_act > 0 && pp_rc == AIM_OK) {
        const aim_int np_tot = pp.n;
        const int32_t pair_rank = one_electron ? 1 : n_occ_act;
        const int pair_complex = !one_electron && pp.psi_im != NULL;
        const size_t pair_count = (size_t)np_tot * (size_t)pair_rank;
        aim_int *atom_start = (aim_int *)calloc((size_t)n_atoms + 1u, sizeof(aim_int));
        aim_int *atom_count = (aim_int *)calloc((size_t)n_atoms, sizeof(aim_int));
        aim_int *sorted_pts = (aim_int *)malloc((size_t)np_tot * sizeof(aim_int));
        double *sig = (double *)malloc((size_t)np_tot * sizeof(double));
        double *u_a_re = malloc(pair_count * sizeof(double));
        double *u_b_re = malloc(pair_count * sizeof(double));
        double *u_a_im = pair_complex ? malloc(pair_count * sizeof(double)) : NULL;
        double *u_b_im = pair_complex ? malloc(pair_count * sizeof(double)) : NULL;
        int32_t npairs = (n_atoms * (n_atoms - 1)) / 2;
        int32_t *pair_ab = (int32_t *)malloc(2u * (size_t)npairs * sizeof(int32_t));
        double *pair_vals = (double *)calloc((size_t)npairs, sizeof(double));
        /* the modes of the correlation of a correlated state at the pair points: M'_j(r) = sum_pq v_j(pq) psi_p(r) psi_q(r) */
        const int32_t n_dm = (correlated && cm.n_mode > 0) ? cm.n_mode : 0;
        double *dm_val = NULL;
        if (n_dm > 0 && (uint64_t)np_tot <= (uint64_t)SIZE_MAX / sizeof(double) / (uint64_t)n_dm)
            dm_val = (double *)malloc((size_t)np_tot * (size_t)n_dm * sizeof(double));
        if (atom_start && atom_count && sorted_pts && sig && u_a_re && u_b_re &&
            (!pair_complex || (u_a_im && u_b_im)) && pair_ab && pair_vals && (n_dm == 0 || dm_val)) {
            if (n_dm > 0) {
                double *prod = (double *)malloc((size_t)cm.n_pair * sizeof(double));
                if (!prod) rc = AIM_ERR_NOMEM;
                for (aim_int k = 0; prod && k < np_tot; ++k) {
                    const double *psi = pp.psi_re + (size_t)k * (size_t)n_occ_act;
                    for (int32_t t = 0; t < cm.n_pair; ++t) prod[t] = psi[cm.pair_p[t]] * psi[cm.pair_q[t]];
                    for (int32_t j = 0; j < n_dm; ++j) {
                        const double *v = cm.vec + (size_t)j * (size_t)cm.n_pair;
                        double acc = 0.0;
                        for (int32_t t = 0; t < cm.n_pair; ++t) acc += v[t] * prod[t];
                        dm_val[(size_t)k * (size_t)n_dm + (size_t)j] = acc;
                    }
                }
                free(prod);
            }
            /* orbital factors and weighted density w*rho per point */
            for (aim_int k = 0; k < np_tot; ++k) {
                double rho = 0.0;
                if (one_electron) {
                    for (int32_t m = 0; m < n_occ_act; ++m) {
                        size_t j = (size_t)k * (size_t)n_occ_act + (size_t)m;
                        double re = pp.psi_re[j], im = pp.psi_im ? pp.psi_im[j] : 0.0;
                        rho += wfn->no_occ[occ_idx[m]] * (re * re + im * im);
                    }
                    u_a_re[k] = sqrt(rho);
                    u_b_re[k] = 0.0;
                } else {
                    for (int32_t m = 0; m < n_occ_act; ++m) {
                        double sa = sqrt(occ_a[m]), sb = sqrt(occ_b[m]);
                        size_t idx = (size_t)k * (size_t)n_occ_act + (size_t)m;
                        double re = pp.psi_re[idx], im = pp.psi_im ? pp.psi_im[idx] : 0.0;
                        u_a_re[idx] = sa * re;
                        u_b_re[idx] = sb * re;
                        if (pair_complex) {
                            u_a_im[idx] = sa * im;
                            u_b_im[idx] = sb * im;
                        }
                        rho += (occ_a[m] + occ_b[m]) * (re * re + im * im);
                    }
                }
                sig[k] = fabs(pp.w[k]) * rho;
            }
            /* group by basin, ordered by decreasing weighted density, and drop the smallest tail per basin */
            for (aim_int k = 0; k < np_tot; ++k) atom_count[pp.owner[k]] += 1;
            for (int32_t a = 0; a < n_atoms; ++a) atom_start[a + 1] = atom_start[a] + atom_count[a];
            aim_int *cur_pos = (aim_int *)malloc((size_t)n_atoms * sizeof(aim_int));
            if (cur_pos) {
                memcpy(cur_pos, atom_start, (size_t)n_atoms * sizeof(aim_int));
                for (aim_int k = 0; k < np_tot; ++k) sorted_pts[cur_pos[pp.owner[k]]++] = k;
                free(cur_pos);
                const double prune_mass = aim_ctx_param_f64_or(ctx, "obs.vxc_prune_mass", 1e-8);
                double pruned_max = 0.0;
                aim_int kept_total = 0;
                for (int32_t a = 0; a < n_atoms; ++a) {
                    aim_int *seg = sorted_pts + atom_start[a];
                    aim_int cnt = atom_count[a];
                    /* sort the segment by decreasing w*rho (ties by index): deterministic shell sort */
                    for (aim_int gap = cnt / 2; gap > 0; gap /= 2) {
                        for (aim_int i = gap; i < cnt; ++i) {
                            aim_int t = seg[i];
                            aim_int j = i;
                            while (j >= gap && (sig[seg[j - gap]] < sig[t] ||
                                                (sig[seg[j - gap]] == sig[t] && seg[j - gap] > t))) {
                                seg[j] = seg[j - gap];
                                j -= gap;
                            }
                            seg[j] = t;
                        }
                    }
                    double dropped = 0.0;
                    aim_int keep = cnt;
                    while (keep > 0 && dropped + sig[seg[keep - 1]] <= prune_mass) {
                        dropped += sig[seg[keep - 1]];
                        --keep;
                    }
                    atom_count[a] = keep;
                    kept_total += keep;
                    if (dropped > pruned_max) pruned_max = dropped;
                }
                aim_sym_pair_orbits porb;
                memset(&porb, 0, sizeof(porb));
                int use_porb = (have_sym &&
                                aim_sym_build_pair_orbits(&sym_grp, n_atoms, &porb) == AIM_OK &&
                                porb.n_unique > 0 && porb.n_unique < npairs);
                int32_t n_run = use_porb ? porb.n_unique : npairs;
                if (use_porb) {
                    for (int32_t q = 0; q < porb.n_unique; ++q) {
                        pair_ab[2 * q + 0] = porb.unique_a[q];
                        pair_ab[2 * q + 1] = porb.unique_b[q];
                    }
                } else {
                    int32_t pid = 0;
                    for (int32_t a = 0; a < n_atoms; ++a) {
                        for (int32_t b = a + 1; b < n_atoms; ++b) {
                            pair_ab[2 * pid + 0] = a;
                            pair_ab[2 * pid + 1] = b;
                            ++pid;
                        }
                    }
                }
                /* far field: basin radii over kept points and second-order multipole moments */
                const double far_tol = aim_ctx_param_f64_or(ctx, "obs.vxc_far_tol", 1e-6);
                const double far_ratio = aim_ctx_param_f64_or(ctx, "obs.vxc_far_ratio", 2.5);
                unsigned char *is_far = (unsigned char *)calloc((size_t)(n_run > 0 ? n_run : 1), 1u);
                double *radius = (double *)calloc((size_t)n_atoms, sizeof(double));
                const size_t n_mn = (size_t)pair_rank * (size_t)(pair_rank + 1) / 2u;
                double *mom = NULL;
                int any_far_candidate = 0;
                if (is_far && radius && far_tol > 0.0 && !pair_complex && pp_ctr && n_dm == 0) {
                    for (int32_t a = 0; a < n_atoms; ++a) {
                        double rmax = 0.0;
                        for (aim_int q = atom_start[a]; q < atom_start[a] + atom_count[a]; ++q) {
                            aim_int k = sorted_pts[q];
                            double dx = pp.xyz[3 * k] - pp_ctr[3 * a], dy = pp.xyz[3 * k + 1] - pp_ctr[3 * a + 1];
                            double dz = pp.xyz[3 * k + 2] - pp_ctr[3 * a + 2];
                            double d = sqrt(dx * dx + dy * dy + dz * dz);
                            if (d > rmax) rmax = d;
                        }
                        radius[a] = rmax;
                    }
                    for (int32_t q = 0; q < n_run; ++q) {
                        int32_t a = pair_ab[2 * q], b = pair_ab[2 * q + 1];
                        double dx = pp_ctr[3 * b] - pp_ctr[3 * a], dy = pp_ctr[3 * b + 1] - pp_ctr[3 * a + 1];
                        double dz = pp_ctr[3 * b + 2] - pp_ctr[3 * a + 2];
                        if (sqrt(dx * dx + dy * dy + dz * dz) > far_ratio * (radius[a] + radius[b])) {
                            is_far[q] = 1;
                            any_far_candidate = 1;
                        }
                    }
                    uint64_t mom_bytes = (uint64_t)n_atoms * 2u * (uint64_t)n_mn * 10u * sizeof(double);
                    if (any_far_candidate && mom_bytes <= ((uint64_t)2u << 30)) {
                        mom = (double *)malloc((size_t)mom_bytes);
                        if (mom) {
                            aim_vxc_moment_job mj = {pair_rank, atom_start, sorted_pts, pp_ctr, pp.xyz, pp.w,
                                                     u_a_re, u_b_re, mom};
                            /* the moments use only kept points: atom_count bounds each segment */
                            aim_int *kept_start = (aim_int *)malloc(((size_t)n_atoms + 1u) * sizeof(aim_int));
                            aim_int *kept_sorted = (aim_int *)malloc((size_t)np_tot * sizeof(aim_int));
                            if (kept_start && kept_sorted) {
                                kept_start[0] = 0;
                                for (int32_t a = 0; a < n_atoms; ++a) {
                                    memcpy(kept_sorted + kept_start[a], sorted_pts + atom_start[a],
                                           (size_t)atom_count[a] * sizeof(aim_int));
                                    kept_start[a + 1] = kept_start[a] + atom_count[a];
                                }
                                mj.atom_start = kept_start;
                                mj.sorted_pts = kept_sorted;
                                aim_parallel_for(ctx, (aim_int)n_atoms, aim_vxc_moment_worker, &mj);
                            } else {
                                free(mom);
                                mom = NULL;
                            }
                            free(kept_start);
                            free(kept_sorted);
                        }
                    }
                    for (int32_t q = 0; q < n_run; ++q) {
                        if (!is_far[q]) continue;
                        if (!mom) { is_far[q] = 0; continue; }
                        int32_t a = pair_ab[2 * q], b = pair_ab[2 * q + 1];
                        const double R[3] = {pp_ctr[3 * b] - pp_ctr[3 * a], pp_ctr[3 * b + 1] - pp_ctr[3 * a + 1],
                                             pp_ctr[3 * b + 2] - pp_ctr[3 * a + 2]};
                        double t2 = 0.0;
                        double v = aim_vxc_far_pair(mom + (size_t)a * 2u * n_mn * 10u,
                                                    mom + (size_t)b * 2u * n_mn * 10u, n_mn, pair_rank, R, &t2);
                        if (isfinite(v) && fabs(t2) <= far_tol) pair_vals[q] = v;
                        else is_far[q] = 0;
                    }
                }
                /* near pairs: direct sum over kept points */
                int32_t n_near = 0;
                int32_t *near_ab = (int32_t *)malloc(2u * (size_t)(n_run > 0 ? n_run : 1) * sizeof(int32_t));
                int32_t *near_slot = (int32_t *)malloc((size_t)(n_run > 0 ? n_run : 1) * sizeof(int32_t));
                double *near_vals = (double *)calloc((size_t)(n_run > 0 ? n_run : 1), sizeof(double));
                if (near_ab && near_slot && near_vals && is_far && radius) {
                    for (int32_t q = 0; q < n_run; ++q) {
                        if (is_far[q]) continue;
                        near_ab[2 * n_near] = pair_ab[2 * q];
                        near_ab[2 * n_near + 1] = pair_ab[2 * q + 1];
                        near_slot[n_near] = q;
                        ++n_near;
                    }
                    /* equal alpha and beta occupations of real orbitals: the closed shells, and every natural-orbital state */
                    int spin_equal = !pair_complex && !one_electron;
                    for (int32_t m = 0; spin_equal && m < n_occ_act; ++m) if (occ_a[m] != occ_b[m]) spin_equal = 0;
                    aim_vxc_pair_job pj = {
                        n_near, near_ab, atom_start, atom_count, sorted_pts,
                        pair_rank, pair_complex,
                        pp.xyz, pp.w, u_a_re, u_a_im, u_b_re, u_b_im, near_vals,
                        spin_equal, n_dm, dm_val, correlated ? cm.lam : NULL
                    };
                    if (n_near > 0) aim_parallel_for(ctx, n_near, aim_vxc_pair_worker, &pj);
                    for (int32_t i = 0; i < n_near; ++i) pair_vals[near_slot[i]] = near_vals[i];
                    char msg[256];
                    snprintf(msg, sizeof msg,
                             "V_xc pairs: %d multipole, %d direct; %lld of %lld pair points kept, "
                             "pruned w*rho <= %.3e e per basin",
                             (int)(n_run - n_near), (int)n_near, (long long)kept_total, (long long)np_tot, pruned_max);
                    aim_report_progress(ctx, "vxc", 1.0, n_run, n_run, msg);
                } else {
                    rc = AIM_ERR_NOMEM;
                }
                free(near_ab); free(near_slot); free(near_vals);
                free(is_far); free(radius); free(mom);
                if (rc == AIM_OK && use_porb) {
                    int32_t *rep_slot = (int32_t *)malloc((size_t)n_atoms * (size_t)n_atoms * sizeof(int32_t));
                    if (!rep_slot) {
                        rc = AIM_ERR_NOMEM;
                    } else {
                        for (int32_t q = 0; q < n_atoms * n_atoms; ++q) rep_slot[q] = -1;
                        for (int32_t q = 0; q < porb.n_unique; ++q) {
                            int32_t ua = porb.unique_a[q], ub = porb.unique_b[q];
                            rep_slot[(size_t)ua * (size_t)n_atoms + (size_t)ub] = q;
                            rep_slot[(size_t)ub * (size_t)n_atoms + (size_t)ua] = q;
                        }
                        for (int32_t a = 0; a < n_atoms; ++a) {
                            for (int32_t b = a + 1; b < n_atoms; ++b) {
                                int32_t ra = porb.pair_rep_a[(size_t)a * (size_t)n_atoms + (size_t)b];
                                int32_t rb = porb.pair_rep_b[(size_t)a * (size_t)n_atoms + (size_t)b];
                                int32_t slot = rep_slot[(size_t)ra * (size_t)n_atoms + (size_t)rb];
                                double val = (slot >= 0) ? pair_vals[slot] : NAN;
                                if (!isfinite(val)) rc = AIM_ERR_CONVERGE;
                                vxc_pair_out[(size_t)a * (size_t)n_atoms + (size_t)b] = val;
                                vxc_pair_out[(size_t)b * (size_t)n_atoms + (size_t)a] = val;
                            }
                        }
                        free(rep_slot);
                    }
                } else if (rc == AIM_OK) {
                    for (int32_t q = 0; q < n_run; ++q) {
                        int32_t a = pair_ab[2 * q + 0], b = pair_ab[2 * q + 1];
                        if (!isfinite(pair_vals[q])) rc = AIM_ERR_CONVERGE;
                        vxc_pair_out[(size_t)a * (size_t)n_atoms + (size_t)b] = pair_vals[q];
                        vxc_pair_out[(size_t)b * (size_t)n_atoms + (size_t)a] = pair_vals[q];
                    }
                }
                aim_sym_pair_orbits_free(&porb);
            } else rc = AIM_ERR_NOMEM;
        } else rc = AIM_ERR_NOMEM;
        free(atom_start); free(atom_count); free(sorted_pts); free(sig);
        free(u_a_re); free(u_b_re); free(u_a_im); free(u_b_im);
        free(pair_ab); free(pair_vals); free(dm_val);
    }

    aim_aom_rot_free(&rot);
    aim_sym_orbits_free(&sym_orb);
    aim_sym_group_free(&sym_grp);
    free(del); free(lam_corr); free(del_corr);
    aim_corr_modes_free(&cm);
    free(S_re); free(S_im); free(Q_acc); free(N_acc);
    free(occ_idx); free(occ_a); free(occ_b);
    free(pts_xyz); free(pts_w); free(pts_owner); free(pts_psi_re); free(pts_psi_im);
    aim_aom_points_free(&pp); free(pp_ctr);
    return rc;
}

/* -------------------------------------------------------------------------
 * 3. Topological Ring Cycle Detection & Energy-Tied [n]Annulene Aromaticity
 * ------------------------------------------------------------------------- */

/* Use the resolved gradient-path endpoints for both bond radii and graph
 * edges. An ascent that never reaches a listed attractor adds neither. */
static int32_t aim_obs_bond_graph(const aim_wfn *wfn, const aim_cp *cps, int32_t ncp,
                                  uint8_t *adj, aim_aom_atom_result *atoms)
{
    int32_t nat = wfn->n_atoms;
    double path[3*512];
    for (int32_t k = 0; k < ncp; ++k) {
        if (cps[k].type != AIM_CP_BOND) continue;
        int32_t end[2] = {-1, -1};
        for (int side = 0; side < 2; ++side) {
            int32_t npts = aim_trace_bond_path(wfn, cps[k].xyz, side ? 1 : -1, 0.04, 512, path, &end[side]);
            if (npts < 0) return npts;
        }
        if (end[0] < 0 || end[1] < 0 || end[0] == end[1]) continue;
        if (adj) {
            adj[(size_t)end[0]*nat + end[1]] = 1;
            adj[(size_t)end[1]*nat + end[0]] = 1;
        }
        if (atoms) for (int side = 0; side < 2; ++side) {
            int32_t a = end[side];
            const double *r = wfn->atom_xyz + 3*a;
            double dist = hypot(hypot(r[0]-cps[k].xyz[0], r[1]-cps[k].xyz[1]), r[2]-cps[k].xyz[2]);
            atoms[a].r_bonded = fmin(atoms[a].r_bonded, dist);
        }
    }
    return AIM_OK;
}

static int32_t aim_obs_find_cps(aim_ctx *ctx, const aim_wfn *wfn, aim_cp **points, aim_cp_search_report *rep)
{
    int32_t nat = wfn->n_atoms;
    if (nat > (INT32_MAX-64)/32) return AIM_ERR_RANGE;
    int32_t capacity = 32*nat + 64;
    *points = NULL;
    while (1) {
        if ((size_t)capacity > SIZE_MAX/sizeof(**points)) return AIM_ERR_RANGE;
        aim_cp *cps = calloc((size_t)capacity, sizeof(*cps));
        if (!cps) return AIM_ERR_NOMEM;
        int32_t rc = aim_search_critical_points(ctx, wfn, NULL, capacity, cps, rep);
        if (rc == AIM_ERR_RANGE && rep->n_found > capacity) {
            free(cps);
            capacity = rep->n_found;
        } else {
            if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) { free(cps); return rc; }
            *points = cps;
            return AIM_OK;
        }
    }
}

int32_t aim_compute_aom_localization(
    aim_ctx *ctx, const aim_wfn *wfn, int32_t n_atoms, const aim_atom_result *atoms_opt,
    aim_aom_atom_result *aom_out, double *aom_re_out,
    double *delta_out, double *vxc_pair_out)
{
    const int64_t t_total = aim_sym_now_ns();
    int32_t rc = aim_aom_integrate(ctx, wfn, n_atoms, atoms_opt,
                                   aom_out, aom_re_out, delta_out, vxc_pair_out);
    if (rc != AIM_OK || n_atoms < 2) { aim_sym_stage_add(ctx, AIM_SYM_STAGE_AOM, t_total); return rc; }
    const int64_t t_cps = aim_sym_now_ns();
    aim_cp *cps = NULL;
    aim_cp_search_report rep = {0};
    rc = aim_obs_find_cps(ctx, wfn, &cps, &rep);
    if (rc == AIM_OK) rc = aim_obs_bond_graph(wfn, cps, rep.n_written, NULL, aom_out);
    free(cps);
    aim_sym_stage_add(ctx, AIM_SYM_STAGE_AOM_CPS, t_cps);
    aim_sym_stage_add(ctx, AIM_SYM_STAGE_AOM, t_total);
    return rc;
}

void aim_ring_aromaticity_free(int32_t n_rings, aim_ring_aromaticity *rings)
{
    if (!rings || n_rings <= 0) return;
    for (int32_t r = 0; r < n_rings; ++r) {
        free(rings[r].member_atoms);
        free(rings[r].per_atom_E_xc_12);
        free(rings[r].per_atom_E_xc_trans);
        free(rings[r].per_atom_eta_eq);
        free(rings[r].per_atom_E_arom);
        free(rings[r].per_atom_weight);
        rings[r].member_atoms = NULL;
        rings[r].per_atom_E_xc_12 = NULL;
        rings[r].per_atom_E_xc_trans = NULL;
        rings[r].per_atom_eta_eq = NULL;
        rings[r].per_atom_E_arom = NULL;
        rings[r].per_atom_weight = NULL;
        rings[r].member_cap = 0;
        rings[r].n_members = 0;
    }
}

/* I_ring and MCI use the occupied spinorbital overlaps, including the
 * 2^(m-1) prefactor (Matito, PCCP 18 (2016), DOI 10.1039/C6CP00636A).
 * Fix the first atom by cyclicity. For each subset of the remaining atoms
 * store the sum over all orders of that subset. Reversed orders have the
 * same trace, giving the remaining factor of one half in MCI. */
static int32_t aim_obs_ring_indices(const aim_wfn *wfn, const int32_t *members,
                                    int m, const double *aom, int correlated, double *iring, double *mci)
{
    int32_t nmo = wfn->n_no;
    int32_t *ids = malloc((size_t)nmo * sizeof(*ids));
    double *wts = malloc((size_t)nmo * sizeof(*wts));
    if (!ids || !wts) { free(ids); free(wts); return AIM_ERR_NOMEM; }
    const int do_mci = (m <= 20);
    *iring = 0.0;
    *mci = do_mci ? 0.0 : NAN;
    size_t subsets = do_mci ? ((size_t)1 << (m - 1)) : 0u;
    int32_t rc = AIM_OK;
    for (int spin = AIM_SPIN_ALPHA; spin <= AIM_SPIN_BETA && rc == AIM_OK; ++spin) {
        int32_t n = 0;
        for (int32_t i = 0; i < nmo; ++i) {
            double occ = wfn->no_occ[i];
            if (occ < AIM_OCC_TOL) continue;
            if (correlated) {
                /* a correlated state: the natural-orbital (one-matrix) form of the index, in which every natural orbital enters each
                 * spin channel with the weight n_i / 2 (the square root of it on each side of its AOM element); it is the determinant
                 * formula when the occupations are 0 and 2 and neglects the higher cumulants otherwise */
                ids[n] = i;
                wts[n++] = sqrt(0.5 * occ);
                continue;
            }
            int label = wfn->no_spin ? wfn->no_spin[i] : AIM_SPIN_ANY;
            if (occ > 2.0 - AIM_OCC_TOL || label == spin ||
                (label == AIM_SPIN_ANY && spin == AIM_SPIN_ALPHA)) { wts[n] = 1.0; ids[n++] = i; }
        }
        if (n == 0) continue;
        size_t nn = (size_t)n * n;
        if (do_mci && nn > SIZE_MAX / sizeof(double) / subsets) { rc = AIM_ERR_RANGE; break; }
        double *overlaps = malloc((size_t)m * nn * sizeof(double));
        double *ordered = calloc(2u * nn, sizeof(double));
        double *sum = do_mci ? calloc(subsets * nn, sizeof(double)) : NULL;
        if (!overlaps || !ordered || (do_mci && !sum)) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            for (int a = 0; a < m; ++a) {
                const double *src = aom + (size_t)members[a] * nmo * nmo;
                double *dst = overlaps + (size_t)a * nn;
                for (int32_t i = 0; i < n; ++i)
                    for (int32_t j = 0; j < n; ++j)
                        dst[(size_t)i * n + j] = wts[i] * wts[j] * src[(size_t)ids[i] * nmo + ids[j]];
            }
            memcpy(ordered, overlaps, nn * sizeof(double));
            double *left = ordered, *right = ordered + nn;
            for (int a = 1; a < m && rc == AIM_OK; ++a) {
                rc = aim_dgemm(0, 0, n, n, n, 1.0, left, overlaps + (size_t)a * nn, 0.0, right);
                double *swap = left; left = right; right = swap;
            }
            if (do_mci) {
                memcpy(sum, overlaps, nn * sizeof(double));
                for (size_t mask = 1; mask < subsets && rc == AIM_OK; ++mask) {
                    for (int a = 1; a < m; ++a) {
                        size_t bit = (size_t)1 << (a - 1);
                        if (!(mask & bit)) continue;
                        rc = aim_dgemm(0, 0, n, n, n, 1.0, sum + (mask ^ bit) * nn,
                                       overlaps + (size_t)a * nn, 1.0, sum + mask * nn);
                        if (rc != AIM_OK) break;
                    }
                }
            }
            if (rc == AIM_OK) {
                for (int32_t i = 0; i < n; ++i) {
                    *iring += ldexp(left[(size_t)i * n + i], m - 1);
                }
                if (do_mci) {
                    const double *perm = sum + (subsets - 1) * nn;
                    for (int32_t i = 0; i < n; ++i) {
                        *mci += ldexp(perm[(size_t)i * n + i], m - 2);
                    }
                }
            }
        }
        free(sum); free(ordered); free(overlaps);
    }
    free(ids); free(wts);
    return rc;
}

static int aim_obs_find_shortest_cycle_through_edge(
    int32_t nat, const uint8_t *adj, int32_t u, int32_t v,
    int32_t max_ring_size, int32_t *scratch, int32_t *tmp, int32_t *cycle_out)
{
    /* BFS in adj with edge (u, v) temporarily removed to find shortest chordless cycle closing (u, v) */
    int32_t *dist = scratch, *parent = dist + nat, *q = parent + nat;
    for (int32_t i = 0; i < nat; ++i) { dist[i] = -1; parent[i] = -1; }
    int32_t qh = 0, qt = 0;
    dist[u] = 0;
    q[qt++] = u;
    while (qh < qt) {
        int32_t cur = q[qh++];
        if (cur == v) break;
        for (int32_t nb = 0; nb < nat; ++nb) {
            if ((cur == u && nb == v) || (cur == v && nb == u)) continue;
            if (!adj[(size_t)cur * (size_t)nat + (size_t)nb]) continue;
            if (dist[nb] < 0) {
                dist[nb] = dist[cur] + 1;
                parent[nb] = cur;
                q[qt++] = nb;
            }
        }
    }
    if (dist[v] >= 2 && dist[v] + 1 <= max_ring_size) {
        int32_t m = dist[v] + 1;
        int32_t cur = v;
        for (int32_t k = m - 1; k >= 0; --k) {
            cycle_out[k] = cur;
            cur = parent[cur];
        }
        /* Canonicalize cycle: start at lowest atom index and orient so second < last */
        int32_t min_pos = 0;
        for (int32_t k = 1; k < m; ++k) {
            if (cycle_out[k] < cycle_out[min_pos]) min_pos = k;
        }
        for (int32_t k = 0; k < m; ++k) tmp[k] = cycle_out[(min_pos + k) % m];
        if (m >= 3 && tmp[m - 1] < tmp[1]) {
            for (int32_t k = 1; k < m; ++k) cycle_out[k] = tmp[m - k];
            cycle_out[0] = tmp[0];
        } else {
            memcpy(cycle_out, tmp, (size_t)m * sizeof(int32_t));
        }
        return m;
    }
    return 0;
}

/* The ring analysis and, from the same AOM integration, the per-basin localization record, delta(A,B) and V_xc(A,B) of every atom
 * (each output nullable): the numbers of a state's aromaticity table and its sum rule cost no second integration. Internal in 1.1.1. */
int32_t aim_compute_aromaticity_atoms(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t max_rings,
    aim_ring_aromaticity *rings_out,
    int32_t *n_rings_out,
    aim_aom_atom_result *atoms_out,
    double *delta_out,
    double *vxc_out)
{
    if (!wfn || !n_rings_out || max_rings < 0 || (max_rings > 0 && !rings_out)) return AIM_ERR_ARG;
    *n_rings_out = 0;
    if (max_rings > 0 && rings_out) {
        memset(rings_out, 0, (size_t)max_rings * sizeof(*rings_out));
    }
    const int32_t nat = wfn->n_atoms;
    if (nat < 3) return AIM_OK;
    /* a determinant, or a correlated state with an exact 2-RDM (its delocalization and pair energies from the pair density, its
     * ring indices in the natural-orbital form); a Kohn-Sham model or a low-rank pair density has neither */
    const int ring_correlated = !wfn->xc_is_det_exchange && wfn->xc_tier == AIM_XC_EXACT_2RDM && !wfn->pair_unavailable &&
                                wfn->n_xc_modes > 0;
    if (wfn->mo_C_im || (!wfn->xc_is_det_exchange && !ring_correlated) || wfn->xc_tier == AIM_XC_KS_DFT) {
        aim_error_detail_set("ring aromaticity needs the exchange of a determinant or the exact pair density of a correlated state "
                             "(an exact 2-RDM); this state carries neither (pair-density tier %d)", (int)wfn->xc_tier);
        return AIM_ERR_UNSUPPORTED;
    }

    int32_t max_ring_size = (int32_t)aim_ctx_param_i64_or(
        ctx, "obs.max_ring_size", AIM_DEFAULT_MAX_RING_MEMBERS);
    if (max_ring_size < 3) max_ring_size = 3;
    if (max_ring_size > AIM_MAX_RING_MEMBERS) max_ring_size = AIM_MAX_RING_MEMBERS;
    const size_t stride = (size_t)max_ring_size + 1u;

    aim_cp *cps = NULL;
    aim_cp_search_report rep = {0};
    int32_t rc = aim_obs_find_cps(ctx, wfn, &cps, &rep);
    if (rc != AIM_OK) return rc;

    int32_t n_rcp = 0;
    for (int32_t k = 0; k < rep.n_written; ++k) {
        if (cps[k].type == AIM_CP_RING) ++n_rcp;
    }
    if (n_rcp == 0) {
        free(cps);
        return AIM_OK;
    }

    int32_t nno = wfn->n_no;
    if (nno < 1 || (size_t)nat > SIZE_MAX / (size_t)nno / (size_t)nno / sizeof(double) ||
        (size_t)nat > SIZE_MAX / (size_t)nat / sizeof(double) ||
        (size_t)n_rcp > SIZE_MAX / stride / sizeof(int32_t)) {
        free(cps);
        return AIM_ERR_RANGE;
    }

    /* Reconstruct topological bond graph from all (3,-1) BCPs */
    uint8_t *adj = (uint8_t *)calloc((size_t)nat * (size_t)nat, sizeof(uint8_t));
    if (!adj) { free(cps); return AIM_ERR_NOMEM; }
    rc = aim_obs_bond_graph(wfn, cps, rep.n_written, adj, NULL);
    if (rc != AIM_OK) { free(adj); free(cps); return rc; }

    aim_aom_atom_result *aom_atoms = (aim_aom_atom_result *)calloc((size_t)nat, sizeof(aim_aom_atom_result));
    double *aom_re = (double *)calloc((size_t)nat * (size_t)nno * (size_t)nno, sizeof(double));
    double *delta = (double *)calloc((size_t)nat * (size_t)nat, sizeof(double));
    double *vxc = (double *)calloc((size_t)nat * (size_t)nat, sizeof(double));
    if (!aom_atoms || !aom_re || !delta || !vxc) {
        free(aom_atoms); free(aom_re); free(delta); free(vxc);
        free(adj); free(cps);
        return AIM_ERR_NOMEM;
    }
    rc = aim_aom_integrate(ctx, wfn, nat, NULL, aom_atoms, aom_re, delta, vxc);
    if (rc != AIM_OK) {
        free(aom_atoms); free(aom_re); free(delta); free(vxc);
        free(adj); free(cps);
        return rc;
    }
    if (atoms_out) memcpy(atoms_out, aom_atoms, (size_t)nat * sizeof(*atoms_out));
    if (delta_out) memcpy(delta_out, delta, (size_t)nat * (size_t)nat * sizeof(double));
    if (vxc_out) memcpy(vxc_out, vxc, (size_t)nat * (size_t)nat * sizeof(double));

    int32_t *cycles = (int32_t *)calloc((size_t)n_rcp * stride, sizeof(*cycles));
    int32_t *scratch = (int32_t *)malloc(3u * (size_t)nat * sizeof(*scratch));
    int32_t *ring_work = (int32_t *)malloc(3u * (size_t)max_ring_size * sizeof(*ring_work));
    if (!cycles || !scratch || !ring_work) {
        free(cycles); free(scratch); free(ring_work);
        free(aom_atoms); free(aom_re); free(delta); free(vxc);
        free(adj); free(cps);
        return AIM_ERR_NOMEM;
    }
    int32_t *mem = ring_work;
    int32_t *candidate = ring_work + max_ring_size;
    int32_t *tmp = candidate + max_ring_size;

    int32_t rcount = 0;
    for (int32_t k = 0; k < rep.n_written; ++k) {
        if (cps[k].type != AIM_CP_RING) continue;
        /* An RCP can be closest to an exocyclic bond or to the shared
         * edge of two fused rings. Compare the centers of the actual
         * chordless graph cycles, ignoring edges with no closing path. */
        int32_t m = 0;
        double best_d2 = INFINITY;
        for (int32_t u = 0; u < nat; ++u) {
            for (int32_t v = u + 1; v < nat; ++v) {
                if (!adj[(size_t)u * (size_t)nat + (size_t)v]) continue;
                int32_t n = aim_obs_find_shortest_cycle_through_edge(
                    nat, adj, u, v, max_ring_size, scratch, tmp, candidate);
                if (!n) continue;
                double center[3] = {0.0, 0.0, 0.0}, d2 = 0.0;
                for (int32_t i = 0; i < n; ++i)
                    for (int d = 0; d < 3; ++d) center[d] += wfn->atom_xyz[3*candidate[i]+d];
                for (int d = 0; d < 3; ++d) {
                    double delta_r = center[d] / n - cps[k].xyz[d];
                    d2 += delta_r * delta_r;
                }
                if (d2 < best_d2) {
                    best_d2 = d2;
                    m = n;
                    memcpy(mem, candidate, (size_t)n * sizeof(*mem));
                }
            }
        }
        if (!m) { rc = AIM_ERR_CONVERGE; break; }
        /* Check duplicate ring */
        int dup = 0;
        for (int32_t r = 0; r < rcount; ++r) {
            const int32_t *row = cycles + (size_t)r * stride;
            if (row[0] == m && memcmp(row + 1, mem, (size_t)m * sizeof(int32_t)) == 0) {
                dup = 1;
                break;
            }
        }
        if (dup) continue;
        {
            int32_t *dst_row = cycles + (size_t)rcount * stride;
            dst_row[0] = m;
            memcpy(dst_row + 1, mem, (size_t)m * sizeof(int32_t));
        }
        if (rcount < max_rings && rings_out) {
            aim_ring_aromaticity ring;
            memset(&ring, 0, sizeof(ring));
            ring.n_members = m;
            ring.member_cap = m;
            ring.member_atoms = (int32_t *)calloc((size_t)m, sizeof(int32_t));
            ring.per_atom_E_xc_12 = (double *)calloc((size_t)m, sizeof(double));
            ring.per_atom_E_xc_trans = (double *)calloc((size_t)m, sizeof(double));
            ring.per_atom_eta_eq = (double *)calloc((size_t)m, sizeof(double));
            ring.per_atom_E_arom = (double *)calloc((size_t)m, sizeof(double));
            ring.per_atom_weight = (double *)calloc((size_t)m, sizeof(double));
            if (!ring.member_atoms || !ring.per_atom_E_xc_12 || !ring.per_atom_E_xc_trans ||
                !ring.per_atom_eta_eq || !ring.per_atom_E_arom || !ring.per_atom_weight) {
                aim_ring_aromaticity_free(1, &ring);
                rc = AIM_ERR_NOMEM;
                break;
            }
            memcpy(ring.member_atoms, mem, (size_t)m * sizeof(int32_t));
            ring.rcp_index = k;
            memcpy(ring.ring_center, cps[k].xyz, 3u * sizeof(double));
            ring.PDI = NAN;

            rc = aim_obs_ring_indices(wfn, mem, m, aom_re, ring_correlated, &ring.I_ring, &ring.MCI);
            if (rc != AIM_OK) {
                aim_ring_aromaticity_free(1, &ring);
                break;
            }
            ring.I_ring_norm = pow(fabs(ring.I_ring), 1.0 / (double)m);

            if (m == 6) {
                ring.PDI = (delta[(size_t)mem[0] * (size_t)nat + (size_t)mem[3]] +
                            delta[(size_t)mem[1] * (size_t)nat + (size_t)mem[4]] +
                            delta[(size_t)mem[2] * (size_t)nat + (size_t)mem[5]]) / 3.0;
            }

            /* AIM energy-tied atomic aromatic stabilization E_arom(A) in hartrees */
            double sum_12 = 0.0, sum_trans = 0.0, sum_arom = 0.0;
            for (int32_t p = 0; p < m; ++p) {
                int32_t a = mem[p];
                int32_t a_prev = mem[(p + m - 1) % m];
                int32_t a_next = mem[(p + 1) % m];
                double d_prev = delta[(size_t)a * (size_t)nat + (size_t)a_prev];
                double d_next = delta[(size_t)a * (size_t)nat + (size_t)a_next];
                double eta = (d_prev + d_next > 1e-12)
                           ? (1.0 - fabs(d_prev - d_next) / (d_prev + d_next))
                           : 0.0;

                double e12 = 0.5 * (vxc[(size_t)a * (size_t)nat + (size_t)a_prev] +
                                    vxc[(size_t)a * (size_t)nat + (size_t)a_next]);
                double etr = 0.0;
                for (int32_t q = 0; q < m; ++q) {
                    int32_t b = mem[q];
                    if (b == a || b == a_prev || b == a_next) continue;
                    etr += 0.5 * vxc[(size_t)a * (size_t)nat + (size_t)b];
                }
                /* The reported estimator weights trans-annular exchange by incident-bond
                 * delocalization equalization and the sign of the ordered multicenter trace. */
                double cyc_fac = (ring.I_ring >= 0.0) ? eta : (-eta);
                double earom = cyc_fac * etr;
                ring.per_atom_E_xc_12[p] = e12;
                ring.per_atom_E_xc_trans[p] = etr;
                ring.per_atom_eta_eq[p] = eta;
                ring.per_atom_E_arom[p] = earom;
                sum_12 += e12;
                sum_trans += etr;
                sum_arom += earom;
            }
            ring.E_xc_12_sum = sum_12;
            ring.E_xc_trans_sum = sum_trans;
            ring.E_arom_total = sum_arom;
            for (int32_t p = 0; p < m; ++p) {
                ring.per_atom_weight[p] = (fabs(sum_arom) > 1e-18) ? (ring.per_atom_E_arom[p] / sum_arom) : 0.0;
            }
            rings_out[rcount] = ring;
        }
        ++rcount;
    }
    free(ring_work); free(scratch); free(cycles);
    *n_rings_out = rcount;
    if (rc == AIM_OK && max_rings > 0 && rcount > max_rings) rc = AIM_ERR_RANGE;

    free(aom_atoms); free(aom_re); free(delta); free(vxc);
    free(adj); free(cps);
    return rc;
}

int32_t aim_compute_aromaticity(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t max_rings,
    aim_ring_aromaticity *rings_out,
    int32_t *n_rings_out)
{
    return aim_compute_aromaticity_atoms(ctx, wfn, max_rings, rings_out, n_rings_out, NULL, NULL, NULL);
}

/* -------------------------------------------------------------------------
 * 4. HDF5 Persistence for /aim/localization and /aim/aromaticity
 * ------------------------------------------------------------------------- */

int32_t aim_h5_write_localization_and_aromaticity(
    const char *h5_path,
    int32_t n_atoms,
    int32_t n_orb,
    const aim_aom_atom_result *aom_atoms,
    const double *aom_re_opt,
    const double *delta_mat_opt,
    const double *vxc_mat_opt,
    int32_t n_rings,
    const aim_ring_aromaticity *rings_opt)
{
    if (!h5_path || !*h5_path || n_atoms <= 0 || !aom_atoms || n_orb < 0 ||
        (aom_re_opt && n_orb == 0) || n_rings < 0 || (n_rings > 0 && !rings_opt)) return AIM_ERR_ARG;
#ifndef AIM_HAVE_HDF5
    (void)n_orb; (void)aom_re_opt; (void)delta_mat_opt; (void)vxc_mat_opt; (void)n_rings; (void)rings_opt;
    return AIM_ERR_UNSUPPORTED;
#else
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t wrc = AIM_OK;
    hid_t g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &wrc);
    if (g_aim < 0) {
        aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return (wrc != AIM_OK) ? wrc : AIM_ERR_IO;
    }

    int ok = 1;
    hid_t g_loc = aim_h5_h5_ensure_group(g_aim, "localization");
    if (g_loc < 0) ok = 0;
    const size_t n = (size_t)n_atoms;
    double *lam = (double *)malloc(n * sizeof(double));
    double *dt  = (double *)malloc(n * sizeof(double));
    double *pl  = (double *)malloc(n * sizeof(double));
    double *var = (double *)malloc(n * sizeof(double));
    double *qtr = (double *)malloc(9u * n * sizeof(double));
    if (ok && lam && dt && pl && var && qtr) {
        for (size_t i = 0; i < n; ++i) {
            lam[i] = aom_atoms[i].lambda_loc;
            dt[i]  = aom_atoms[i].deloc_total;
            pl[i]  = aom_atoms[i].percent_loc;
            var[i] = aom_atoms[i].variance;
            memcpy(qtr + 9u * i, aom_atoms[i].quadrupole_traceless, 9u * sizeof(double));
        }
        hsize_t d1[1] = {(hsize_t)n};
        hsize_t dq[3] = {(hsize_t)n, 3, 3};
        ok = aim_h5_h5_replace_f64_arr(g_loc, "lambda", 1, d1, lam) &&
             aim_h5_h5_replace_f64_arr(g_loc, "deloc_total", 1, d1, dt) &&
             aim_h5_h5_replace_f64_arr(g_loc, "percent_loc", 1, d1, pl) &&
             aim_h5_h5_replace_f64_arr(g_loc, "variance", 1, d1, var) &&
             aim_h5_h5_replace_f64_arr(g_loc, "quadrupole_traceless", 3, dq, qtr);
        if (ok && delta_mat_opt) {
            hsize_t d2[2] = {(hsize_t)n, (hsize_t)n};
            ok = aim_h5_h5_replace_f64_arr(g_loc, "delta", 2, d2, delta_mat_opt);
        }
        if (ok && vxc_mat_opt) {
            hsize_t d2[2] = {(hsize_t)n, (hsize_t)n};
            ok = aim_h5_h5_replace_f64_arr(g_loc, "vxc_pair", 2, d2, vxc_mat_opt);
        }
        if (ok && aom_re_opt && n_orb > 0) {
            hsize_t da[3] = {(hsize_t)n, (hsize_t)n_orb, (hsize_t)n_orb};
            ok = aim_h5_h5_replace_f64_arr(g_loc, "aom", 3, da, aom_re_opt);
        }
    } else {
        ok = 0;
    }
    free(lam); free(dt); free(pl); free(var); free(qtr);
    if (g_loc >= 0) H5Gclose(g_loc);

    if (ok && n_rings > 0 && rings_opt) {
        hid_t g_ar = aim_h5_h5_ensure_group(g_aim, "aromaticity");
        if (g_ar < 0) {
            ok = 0;
        } else {
            size_t nr = (size_t)n_rings;
            size_t max_m = 1;
            for (size_t r = 0; r < nr; ++r) {
                if (rings_opt[r].n_members > (int32_t)max_m) max_m = (size_t)rings_opt[r].n_members;
            }
            int32_t *nm  = (int32_t *)malloc(nr * sizeof(int32_t));
            int32_t *mem = (int32_t *)calloc(nr * max_m, sizeof(int32_t));
            double *ir   = (double *)malloc(nr * sizeof(double));
            double *mci  = (double *)malloc(nr * sizeof(double));
            double *pdi  = (double *)malloc(nr * sizeof(double));
            double *etot = (double *)malloc(nr * sizeof(double));
            double *epa  = (double *)calloc(nr * max_m, sizeof(double));
            double *wpa  = (double *)calloc(nr * max_m, sizeof(double));
            if (nm && mem && ir && mci && pdi && etot && epa && wpa) {
                for (size_t r = 0; r < nr; ++r) {
                    int32_t m = rings_opt[r].n_members;
                    if (m < 0) m = 0;
                    if ((size_t)m > max_m) m = (int32_t)max_m;
                    nm[r] = rings_opt[r].n_members;
                    ir[r] = rings_opt[r].I_ring;
                    mci[r] = rings_opt[r].MCI;
                    pdi[r] = rings_opt[r].PDI;
                    etot[r] = rings_opt[r].E_arom_total;
                    if (m > 0 && rings_opt[r].member_atoms)
                        memcpy(mem + r * max_m, rings_opt[r].member_atoms, (size_t)m * sizeof(int32_t));
                    if (m > 0 && rings_opt[r].per_atom_E_arom)
                        memcpy(epa + r * max_m, rings_opt[r].per_atom_E_arom, (size_t)m * sizeof(double));
                    if (m > 0 && rings_opt[r].per_atom_weight)
                        memcpy(wpa + r * max_m, rings_opt[r].per_atom_weight, (size_t)m * sizeof(double));
                }
                hsize_t dr1[1] = {(hsize_t)nr};
                hsize_t dr2[2] = {(hsize_t)nr, (hsize_t)max_m};
                ok = aim_h5_h5_replace_i32_scalar(g_ar, "n_rings", n_rings) &&
                     aim_h5_h5_replace_i32_arr(g_ar, "n_members", 1, dr1, nm) &&
                     aim_h5_h5_replace_i32_arr(g_ar, "member_atoms", 2, dr2, mem) &&
                     aim_h5_h5_replace_f64_arr(g_ar, "I_ring", 1, dr1, ir) &&
                     aim_h5_h5_replace_f64_arr(g_ar, "MCI", 1, dr1, mci) &&
                     aim_h5_h5_replace_f64_arr(g_ar, "PDI", 1, dr1, pdi) &&
                     aim_h5_h5_replace_f64_arr(g_ar, "E_arom_total", 1, dr1, etot) &&
                     aim_h5_h5_replace_f64_arr(g_ar, "per_atom_E_arom", 2, dr2, epa) &&
                     aim_h5_h5_replace_f64_arr(g_ar, "per_atom_weight", 2, dr2, wpa);
            } else {
                ok = 0;
            }
            free(nm); free(mem); free(ir); free(mci); free(pdi); free(etot); free(epa); free(wpa);
            H5Gclose(g_ar);
        }
    }

    if (ok) aim_h5_label_aom_outputs(g_aim, mol);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
#endif
}
