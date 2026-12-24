/*
 * test_gaussian_df.c — Two-Tier Analytical Gaussian Density-Fitting & 3-Mode Tests
 *
 * Verifies:
 *   1. Dual-source auxiliary basis (AutoAux SO(3) rotation invariance + host_aux_opt)
 *   2. Tier 1a/1b exact charge & dipole conservation, EDF 2c Coulomb, W^xc compression,
 *      punctured-Maxwell field parity, and order 0..6 jet parity + FD derivative consistency
 *   3. Tier 2 PSD kinetic density G >= 0, K - G = -lap rho / 4, and extra-RHS response fit
 *   4. Four-component spinor J^0 (Kramers cancellation + broken-Kramers current & vector potential)
 *   5. Three-mode .aimh5 execution (exact, df_polish, df_only) and standalone stripped-orbital
 *      .aimh5 container persistence, grid generation, and scene building
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const double K_PI = 3.14159265358979323846264338327950288;

#define CHECK(cond, msg)                                                                           \
    do {                                                                                           \
        if (!(cond)) {                                                                             \
            fprintf(stderr, "FAIL: %s (line %d)\n", (msg), __LINE__);                              \
            return 1;                                                                              \
        }                                                                                          \
    } while (0)

static void rot_euler_zyz(double alpha, double beta, double gamma, double R[3][3])
{
    double ca = cos(alpha), sa = sin(alpha);
    double cb = cos(beta),  sb = sin(beta);
    double cg = cos(gamma), sg = sin(gamma);

    R[0][0] = ca * cb * cg - sa * sg;
    R[0][1] = -ca * cb * sg - sa * cg;
    R[0][2] = ca * sb;
    R[1][0] = sa * cb * cg + ca * sg;
    R[1][1] = -sa * cb * sg + ca * cg;
    R[1][2] = sa * sb;
    R[2][0] = -sb * cg;
    R[2][1] = sb * sg;
    R[2][2] = cb;
}

static void mat3_mul_vec(double R[3][3], const double v[3], double out[3])
{
    for (int i = 0; i < 3; ++i) {
        out[i] = R[i][0] * v[0] + R[i][1] * v[1] + R[i][2] * v[2];
    }
}

static double vec3_norm(const double v[3])
{
    return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

static double vec3_diff_norm(const double a[3], const double b[3])
{
    double d[3] = {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    return vec3_norm(d);
}

static void vec3_sub(const double a[3], const double b[3], double out[3])
{
    for (int i = 0; i < 3; ++i) out[i] = a[i] - b[i];
}

static char *read_text_file(const char *path, size_t *len_out)
{
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    if (fseek(f, 0, SEEK_END) != 0) { fclose(f); return NULL; }
    long sz = ftell(f);
    if (sz <= 0 || fseek(f, 0, SEEK_SET) != 0) { fclose(f); return NULL; }
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf) { fclose(f); return NULL; }
    size_t nr = fread(buf, 1u, (size_t)sz, f);
    fclose(f);
    if (nr != (size_t)sz) { free(buf); return NULL; }
    buf[nr] = '\0';
    if (len_out) *len_out = nr;
    return buf;
}

static int replace_once(char **buf_io, const char *old_sub, const char *new_sub)
{
    char *src = *buf_io;
    const char *hit = strstr(src, old_sub);
    if (!hit) return 0;
    size_t pre = (size_t)(hit - src);
    size_t old_len = strlen(old_sub);
    size_t new_len = strlen(new_sub);
    size_t tail = strlen(hit + old_len);
    char *dst = (char *)malloc(pre + new_len + tail + 1u);
    if (!dst) return 0;
    memcpy(dst, src, pre);
    memcpy(dst + pre, new_sub, new_len);
    memcpy(dst + pre + new_len, hit + old_len, tail + 1u);
    free(src);
    *buf_io = dst;
    return 1;
}

static int replace_block_value(char **buf_io, const char *tag, const char *new_val)
{
    char open_tag[128], close_tag[128];
    snprintf(open_tag, sizeof(open_tag), "<%s>", tag);
    snprintf(close_tag, sizeof(close_tag), "</%s>", tag);
    const char *src = *buf_io;
    const char *op = strstr(src, open_tag);
    if (!op) return 0;
    const char *val_start = op + strlen(open_tag);
    const char *cl = strstr(val_start, close_tag);
    if (!cl) return 0;

    size_t pre = (size_t)(val_start - src);
    size_t ins = strlen(new_val);
    size_t tail = strlen(cl);
    char *dst = (char *)malloc(pre + ins + tail + 3u);
    if (!dst) return 0;
    memcpy(dst, src, pre);
    dst[pre] = '\n';
    memcpy(dst + pre + 1u, new_val, ins);
    dst[pre + 1u + ins] = '\n';
    memcpy(dst + pre + 2u + ins, cl, tail + 1u);
    free(*buf_io);
    *buf_io = dst;
    return 1;
}

static int test_autoaux_rotation_and_host_aux(aim_ctx *ctx)
{
    static const double Z_h2o[3] = {8.0, 1.0, 1.0};
    static const double xyz_h2o[9] = {
        0.0,  0.0,   0.22,
        0.0,  1.43, -0.89,
        0.0, -1.43, -0.89
    };
    double R[3][3];
    rot_euler_zyz(0.73, 1.11, -0.54, R);

    double xyz_rot[9];
    for (int a = 0; a < 3; ++a) {
        mat3_mul_vec(R, xyz_h2o + 3 * a, xyz_rot + 3 * a);
    }

    aim_wfn *wfn = aim_wfn_from_geometry(ctx, 3, Z_h2o, xyz_h2o, 0, 1, NULL);
    aim_wfn *wfn_rot = aim_wfn_from_geometry(ctx, 3, Z_h2o, xyz_rot, 0, 1, NULL);
    CHECK(wfn != NULL && wfn_rot != NULL, "H2O SCF wavefunctions built");
    CHECK(aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK, "H2O RHF cumulant");
    CHECK(aim_wfn_set_rhf_exchange_cumulant(wfn_rot) == AIM_OK, "rotated H2O RHF cumulant");

    aim_gaussian_df_report rep_orig, rep_rot;
    int32_t st1 = AIM_OK, st2 = AIM_OK;
    aim_gaussian_df *gdf_orig = aim_gaussian_df_build_wfn(ctx, wfn, NULL, NULL, &rep_orig, &st1);
    aim_gaussian_df *gdf_rot = aim_gaussian_df_build_wfn(ctx, wfn_rot, NULL, NULL, &rep_rot, &st2);
    CHECK(gdf_orig != NULL && st1 == AIM_OK, "AutoAux DF built for H2O");
    CHECK(gdf_rot != NULL && st2 == AIM_OK, "AutoAux DF built for rotated H2O");

    CHECK(rep_orig.used_host_aux == 0 && rep_rot.used_host_aux == 0, "AutoAux reported");
    CHECK(rep_orig.n_aux_shells == rep_rot.n_aux_shells, "SO(3)-invariant aux shell count");
    CHECK(rep_orig.n_aux_funcs == rep_rot.n_aux_funcs, "SO(3)-invariant aux function count");

    /* The two wavefunctions are separate SCF solutions, each converged only to the declared 1e-7 of the native SCF
     * (CONVENTIONS.md Section 4.4, item 5a), and where a run stops inside that band follows the rounding of the build.
     * A quantity that is first order in the density (the dipole, the self energy, the density and the gradient at a point)
     * then differs between the orientations by the noise of the two stops: up to 7e-8 with Accelerate on macOS, against
     * the tolerances of 1e-8 and 1e-7 these checks had. What the fit owns of the self energy, the density and the
     * gradient is the part that the density does not carry, the fit minus the exact value of the same density (the exact
     * self energy of the report, the density jet of the wavefunction), and the noise cancels from it to first order: those
     * checks compare that part between the orientations, with the tolerances they have always had. The fit makes its
     * dipole equal to the exact dipole of its density, so there is nothing to subtract from it: it is checked for that
     * conservation in each orientation, and compared raw between them to ten times the declared convergence. */
    CHECK(fabs((rep_orig.coulomb_self_fit_ha - rep_orig.coulomb_self_exact_ha) -
               (rep_rot.coulomb_self_fit_ha - rep_rot.coulomb_self_exact_ha)) < 1e-8,
          "SO(3)-invariant Coulomb self energy");

    CHECK(vec3_diff_norm(rep_orig.dipole_coulomb_fit, rep_orig.dipole_exact) < 2e-11 &&
          vec3_diff_norm(rep_rot.dipole_coulomb_fit, rep_rot.dipole_exact) < 2e-11,
          "AutoAux fitted dipole conserved in both orientations");
    double dip_expected[3];
    mat3_mul_vec(R, rep_orig.dipole_coulomb_fit, dip_expected);
    CHECK(vec3_diff_norm(dip_expected, rep_rot.dipole_coulomb_fit) < 1e-6,
          "SO(3)-covariant fitted dipole");

    static const double pt[3] = {0.42, 0.55, -0.31};
    double pt_rot[3];
    mat3_mul_vec(R, pt, pt_rot);
    double jet_orig[4], jet_rot[4], exact_orig[4], exact_rot[4];
    CHECK(aim_gaussian_df_eval_jet(gdf_orig, pt, 1, jet_orig) == AIM_OK, "H2O jet(1)");
    CHECK(aim_gaussian_df_eval_jet(gdf_rot, pt_rot, 1, jet_rot) == AIM_OK, "rotated H2O jet(1)");
    CHECK(aim_eval_density_jet(wfn, pt, 1, exact_orig, NULL, NULL, NULL) == AIM_OK, "H2O exact density jet(1)");
    CHECK(aim_eval_density_jet(wfn_rot, pt_rot, 1, exact_rot, NULL, NULL, NULL) == AIM_OK,
          "rotated H2O exact density jet(1)");
    CHECK(fabs((jet_orig[0] - exact_orig[0]) - (jet_rot[0] - exact_rot[0])) < 1e-8, "SO(3)-invariant DF density");
    double grad_err_orig[3], grad_err_rot[3], grad_err_expected[3];
    vec3_sub(jet_orig + 1, exact_orig + 1, grad_err_orig);
    vec3_sub(jet_rot + 1, exact_rot + 1, grad_err_rot);
    mat3_mul_vec(R, grad_err_orig, grad_err_expected);
    CHECK(vec3_diff_norm(grad_err_expected, grad_err_rot) < 1e-7, "SO(3)-covariant DF gradient");

    /* Explicit spherical host auxiliary basis */
    static const int32_t h_atom[16] = {
        0, 0, 0, 0, 0, 0, 0, 0,
        1, 1, 1, 1,
        2, 2, 2, 2
    };
    static const int32_t h_l[16] = {
        0, 0, 0, 0, 0, 1, 1, 2,
        0, 0, 0, 1,
        0, 0, 0, 1
    };
    static const int32_t h_nprim[16] = {
        1, 1, 1, 1, 1, 1, 1, 1,
        1, 1, 1, 1,
        1, 1, 1, 1
    };
    static const double h_exp[16] = {
        100.0, 20.0, 5.0, 1.2, 0.35, 8.0, 2.0, 1.5,
        8.0, 1.8, 0.45, 1.2,
        8.0, 1.8, 0.45, 1.2
    };
    static const double h_coeff[16] = {
        1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0,
        1.0, 1.0, 1.0, 1.0,
        1.0, 1.0, 1.0, 1.0
    };
    const double occ0 = 2.0;
    double *orb_c = (double *)calloc(28u, sizeof(double));
    CHECK(orb_c != NULL, "alloc host aux placeholder orb");
    orb_c[0] = 1.0;
    aim_wfn *host_aux = aim_wfn_create_gto(
        3, Z_h2o, xyz_h2o, 16, h_atom, h_l, h_nprim, h_exp, h_coeff, 0, 0, 1, &occ0, orb_c);
    free(orb_c);
    CHECK(host_aux != NULL, "create spherical host aux basis");

    aim_gaussian_df_report rep_host;
    int32_t st_host = AIM_OK;
    aim_gaussian_df *gdf_host = aim_gaussian_df_build_wfn(ctx, wfn, host_aux, NULL, &rep_host, &st_host);
    CHECK(gdf_host != NULL && st_host == AIM_OK, "DF built with host_aux_opt");
    CHECK(rep_host.used_host_aux == 1, "used_host_aux == 1");
    CHECK(rep_host.n_aux_shells == 16 && rep_host.n_aux_funcs == 28, "host aux shell/func counts");
    CHECK(fabs(rep_host.charge_coulomb_fit - rep_host.charge_exact) < 1e-11, "host aux Coulomb charge exact");
    CHECK(fabs(rep_host.charge_sobolev_fit - rep_host.charge_exact) < 1e-11, "host aux Sobolev charge exact");
    CHECK(vec3_diff_norm(rep_host.dipole_coulomb_fit, rep_host.dipole_exact) < 1e-11,
          "host aux Coulomb dipole exact");

    aim_gaussian_df_destroy(gdf_host);
    aim_wfn_destroy(host_aux);
    aim_gaussian_df_destroy(gdf_rot);
    aim_gaussian_df_destroy(gdf_orig);
    aim_wfn_destroy(wfn_rot);
    aim_wfn_destroy(wfn);
    return 0;
}

static int test_tier1_tier2_maxwell_edf_and_jets(aim_ctx *ctx, aim_wfn **wfn_lih_out, aim_gaussian_df **gdf_lih_out)
{
    int32_t st = AIM_OK;
    aim_wfn *wfn_lih = aim_wfn_load_file(AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", NULL, NULL, NULL, &st);
    CHECK(wfn_lih != NULL && st == AIM_OK, "load lih_rhf_631gs.wfx");
    CHECK(aim_wfn_set_rhf_exchange_cumulant(wfn_lih) == AIM_OK, "set LiH RHF exchange");

    aim_gaussian_df_report rep;
    aim_gaussian_df *gdf = aim_gaussian_df_build_wfn(ctx, wfn_lih, NULL, NULL, &rep, &st);
    CHECK(gdf != NULL && st == AIM_OK, "build DF for LiH");

    /* Tier 1a/1b exact constraints (9-digit WFX orbitals have ~8e-11 normalization rounding) */
    CHECK(fabs(rep.charge_exact - 4.0) < 1e-9, "LiH exact charge == 4");
    CHECK(fabs(rep.charge_coulomb_fit - rep.charge_exact) < 1e-11, "LiH Coulomb charge conserved");
    CHECK(fabs(rep.charge_sobolev_fit - rep.charge_exact) < 1e-11, "LiH Sobolev charge conserved");
    CHECK(vec3_diff_norm(rep.dipole_coulomb_fit, rep.dipole_exact) < 1e-11, "LiH Coulomb dipole conserved");
    CHECK(rep.coulomb_residual_ha >= 0.0 && rep.coulomb_residual_ha < 5e-2, "LiH Coulomb residual small");

    /* W^xc compression & Punctured-Maxwell evaluation */
    CHECK(rep.n_xc_input_modes > 0 && rep.n_xc_compressed_modes > 0 &&
          rep.n_xc_compressed_modes <= rep.n_aux_funcs, "W^xc compressed modes valid");

    static const double pt_lih[3] = {0.45, -0.35, 1.35};
    double phi_tot_df = 0.0, E_tot_df[3] = {0}, phi_e_df = 0.0, E_e_df[3] = {0}, u_bie_df = 0.0;
    double phi_tot_ex = 0.0, E_tot_ex[3] = {0}, phi_e_ex = 0.0, E_e_ex[3] = {0}, u_bie_ex = 0.0;
    CHECK(aim_gaussian_df_eval_maxwell(gdf, pt_lih, 0, &phi_tot_df, E_tot_df, &phi_e_df, E_e_df, &u_bie_df) == AIM_OK,
          "DF eval_maxwell");
    CHECK(aim_eval_maxwell_fields_batch(ctx, wfn_lih, 1, pt_lih, 0, &phi_tot_ex, E_tot_ex, &phi_e_ex, E_e_ex, &u_bie_ex) == AIM_OK,
          "exact eval_maxwell_fields_batch");
    CHECK(fabs(phi_tot_df - phi_tot_ex) < 2e-2, "DF Maxwell phi_tot matches exact");
    CHECK(fabs(phi_e_df - phi_e_ex) < 2e-2, "DF Maxwell phi_e matches exact");
    CHECK(fabs(u_bie_df - u_bie_ex) < 2e-2, "DF Maxwell u_bie matches exact");

    /* EDF 2c Coulomb test on separate copy of LiH */
    aim_wfn *wfn_edf = aim_wfn_load_file(AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx", NULL, NULL, NULL, &st);
    CHECK(wfn_edf != NULL && st == AIM_OK, "load second LiH handle for EDF");
    const int32_t edf_atom = 0;
    const int32_t edf_type = 1;
    const double edf_exp = 2.5;
    const double edf_coeff = 2.0 * pow(edf_exp / K_PI, 1.5);
    CHECK(aim_wfn_set_edf_primitives(wfn_edf, 1, &edf_atom, &edf_type, &edf_exp, &edf_coeff) == AIM_OK,
          "attach EDF core density");
    aim_gaussian_df_report rep_edf;
    aim_gaussian_df *gdf_edf = aim_gaussian_df_build_wfn(ctx, wfn_edf, NULL, NULL, &rep_edf, &st);
    CHECK(gdf_edf != NULL && st == AIM_OK, "build DF with EDF");
    CHECK(fabs(rep_edf.charge_exact - 6.0) < 1e-9, "EDF exact charge == 6");
    CHECK(fabs(rep_edf.charge_coulomb_fit - 6.0) < 1e-10, "EDF Coulomb charge conserved");
    CHECK(fabs(rep_edf.charge_sobolev_fit - 6.0) < 1e-10, "EDF Sobolev charge conserved");
    CHECK(rep_edf.coulomb_self_exact_ha > 0.0 && rep_edf.coulomb_residual_ha < 5e-2,
          "EDF Coulomb self-energy and residual valid");
    aim_gaussian_df_destroy(gdf_edf);
    aim_wfn_destroy(wfn_edf);

    /* Order 0..6 jet parity with cartoon_wfn + finite-difference derivative checks */
    double jet_df[84], jet_cw[84];
    const aim_wfn *cw = aim_gaussian_df_cartoon_wfn(gdf);
    CHECK(cw != NULL && aim_gaussian_df_aux_wfn(gdf) != NULL, "cartoon_wfn & aux_wfn present");
    CHECK(aim_gaussian_df_eval_jet(gdf, pt_lih, 6, jet_df) == AIM_OK, "DF eval_jet order 6");
    CHECK(aim_eval_density_jet(cw, pt_lih, 6, jet_cw, NULL, NULL, NULL) == AIM_OK, "cartoon_wfn eval_density_jet order 6");
    for (int k = 0; k < AIM_AO_JET_NCOMP(6); ++k) {
        CHECK(fabs(jet_df[k] - jet_cw[k]) <= 1e-11 * fmax(1.0, fabs(jet_cw[k])),
              "DF eval_jet matches cartoon_wfn jet component");
    }

    const double h = 1e-4;
    for (int axis = 0; axis < 3; ++axis) {
        double pp[3] = {pt_lih[0], pt_lih[1], pt_lih[2]};
        double pm[3] = {pt_lih[0], pt_lih[1], pt_lih[2]};
        pp[axis] += h;
        pm[axis] -= h;
        double jp[84], jm[84];
        CHECK(aim_gaussian_df_eval_jet(gdf, pp, 5, jp) == AIM_OK, "FD +h jet");
        CHECK(aim_gaussian_df_eval_jet(gdf, pm, 5, jm) == AIM_OK, "FD -h jet");
        for (int ord = 0; ord <= 5; ++ord) {
            for (int lx = ord; lx >= 0; --lx) {
                for (int ly = ord - lx; ly >= 0; --ly) {
                    int lz = ord - lx - ly;
                    int idx0 = AIM_AO_JET_INDEX(lx, ly, lz);
                    int idx1 = AIM_AO_JET_INDEX(
                        lx + (axis == 0 ? 1 : 0),
                        ly + (axis == 1 ? 1 : 0),
                        lz + (axis == 2 ? 1 : 0));
                    double fd = (jp[idx0] - jm[idx0]) / (2.0 * h);
                    double ex = jet_df[idx1];
                    CHECK(fabs(fd - ex) <= 1e-5 * fmax(1.0, fabs(ex)), "order 0..6 FD check");
                }
            }
        }
    }

    /* Tier 2 PSD kinetic density & L = K - G = -1/4 lap rho */
    CHECK(rep.n_tier2_modes > 0, "Tier 2 modes populated");
    CHECK(fabs(rep.tier2_trace - rep.charge_exact) < 5e-2, "Tier 2 trace approximates electron count");
    static const double batch_pts[12] = {
        0.10,  0.20, 0.50,
       -0.40,  0.30, 1.40,
        0.00,  0.00, 2.20,
        0.80, -0.50, 2.90
    };
    double b_rho[4], b_grad[12], b_hess[36], b_G[4], b_K[4];
    CHECK(aim_gaussian_df_eval_batch(ctx, gdf, 4, batch_pts, 2, 1, b_rho, b_grad, b_hess, b_G, b_K) == AIM_OK,
          "DF eval_batch with Tier-2 kinetic");
    for (int i = 0; i < 4; ++i) {
        double lap = b_hess[9 * i + 0] + b_hess[9 * i + 4] + b_hess[9 * i + 8];
        double l_from_lap = -0.25 * lap;
        CHECK(b_rho[i] > 0.0, "Tier-2 positive density");
        CHECK(b_G[i] >= -1e-14, "Tier-2 G >= 0 PSD");
        CHECK(fabs((b_K[i] - b_G[i]) - l_from_lap) <= 1e-10 * fmax(1.0, fabs(b_K[i])),
              "Tier-2 local kinetic identity K - G = -lap rho / 4");
    }

    /* aim_gaussian_df_as_source: the fitted density as a density source. Its callback gives the density, gradient and
     * Hessian of the batch above bit for bit, refuses what is not a point or an order 0..2, and the critical-point search
     * of the source finds a maximum at each nucleus. */
    aim_density_source dsrc;
    CHECK(aim_gaussian_df_as_source(NULL, &dsrc) == AIM_ERR_ARG && aim_gaussian_df_as_source(gdf, NULL) == AIM_ERR_ARG,
          "aim_gaussian_df_as_source refuses a missing handle or source");
    CHECK(aim_gaussian_df_as_source(gdf, &dsrc) == AIM_OK && dsrc.eval != NULL && dsrc.user == (const void *)gdf &&
          dsrc.n_centers == 2 && dsrc.center_xyz != NULL && dsrc.n_scratch > 0 && dsrc.n_extra_seeds == 0,
          "aim_gaussian_df_as_source fills the source: callback, two nuclear centers, scratch size");
    double *src_scratch = (double *)calloc((size_t)dsrc.n_scratch, sizeof(double));
    CHECK(src_scratch != NULL, "scratch of the density source");
    for (int i = 0; i < 4; ++i) {
        double s_rho = 0.0, s_grad[3] = {0.0, 0.0, 0.0}, s_hess[9] = {0.0};
        CHECK(dsrc.eval(dsrc.user, &batch_pts[3 * i], 2, src_scratch, &s_rho, s_grad, s_hess) == AIM_OK,
              "density-source evaluation to order 2");
        CHECK(fabs(s_rho - b_rho[i]) <= 1e-13 * b_rho[i], "density-source rho equals the DF batch rho");
        for (int k = 0; k < 3; ++k)
            CHECK(fabs(s_grad[k] - b_grad[3 * i + k]) <= 1e-12 * fmax(1e-6, fabs(b_grad[3 * i + k])),
                  "density-source gradient equals the DF batch gradient");
        for (int k = 0; k < 9; ++k)
            CHECK(fabs(s_hess[k] - b_hess[9 * i + k]) <= 1e-11 * fmax(1e-6, fabs(b_hess[9 * i + k])),
                  "density-source Hessian equals the DF batch Hessian");
    }
    {
        double r0 = 0.0, g0[3] = {0.0}, h0[9] = {0.0};
        CHECK(dsrc.eval(dsrc.user, batch_pts, 3, src_scratch, &r0, g0, h0) == AIM_ERR_ARG &&
              dsrc.eval(dsrc.user, batch_pts, -1, src_scratch, &r0, g0, h0) == AIM_ERR_ARG &&
              dsrc.eval(dsrc.user, NULL, 0, src_scratch, &r0, g0, h0) == AIM_ERR_ARG &&
              dsrc.eval(dsrc.user, batch_pts, 0, src_scratch, NULL, g0, h0) == AIM_ERR_ARG &&
              dsrc.eval(NULL, batch_pts, 0, src_scratch, &r0, g0, h0) == AIM_ERR_ARG,
              "density-source callback refuses an order outside 0..2, a missing point, density or handle");
    }
    free(src_scratch);
    {
        aim_cp src_cps[16];
        aim_cp_search_report src_rep;
        /* The fit has maxima and saddles of its own in the tail, at 1e-6 and below, 6 to 11 bohr from the molecule: the
         * search is asked for the density above 1e-4 */
        aim_cp_search_options src_opt = {1e-4, 0.0, 0, 0};
        int32_t src_rc = aim_search_critical_points_source(ctx, &dsrc, &src_opt, 16, src_cps, &src_rep);
        CHECK(src_rc == AIM_OK && src_rep.n_found == 3 && src_rep.n_written == 3,
              "critical points of the fitted LiH density from its source");
        int found_nucleus[2] = {0, 0};
        for (int32_t k = 0; k < src_rep.n_written; ++k) {
            if (src_cps[k].type != AIM_CP_ATTRACTOR) continue;
            for (int c = 0; c < 2; ++c) {
                double d[3] = {src_cps[k].xyz[0] - dsrc.center_xyz[3 * c], src_cps[k].xyz[1] - dsrc.center_xyz[3 * c + 1],
                               src_cps[k].xyz[2] - dsrc.center_xyz[3 * c + 2]};
                if (vec3_norm(d) < 0.1) found_nucleus[c] = 1;
            }
        }
        CHECK(found_nucleus[0] && found_nucleus[1] && src_rep.counts_nbrc[0] == 2 && src_rep.counts_nbrc[1] == 1 &&
              src_rep.euler == 1, "the source has a maximum at each nucleus, one bond point and Euler characteristic 1");
    }

    /* Extra density RHS reuse (zero-charge dipole perturbation) */
    int32_t nao = aim_wfn_nao(wfn_lih);
    CHECK(nao >= 2, "LiH nao >= 2");
    aim_ints *orb_ints = aim_ints_create(wfn_lih);
    CHECK(orb_ints != NULL, "aim_ints_create(LiH)");
    double *S_ao = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
    double *dm_pert = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
    double *c_ex_coul = (double *)calloc((size_t)rep.n_aux_funcs, sizeof(double));
    double *c_ex_sob = (double *)calloc((size_t)rep.n_aux_funcs, sizeof(double));
    CHECK(S_ao && dm_pert && c_ex_coul && c_ex_sob, "alloc extra-RHS buffers");
    CHECK(aim_ints_int1e(orb_ints, S_ao, NULL, NULL) == AIM_OK, "LiH overlap matrix");
    aim_ints_destroy(orb_ints);

    int last = nao - 1;
    CHECK(S_ao[0] > 0.0 && S_ao[(size_t)last * (size_t)nao + (size_t)last] > 0.0, "AO overlap diag > 0");
    dm_pert[0] = 1.0 / S_ao[0];
    dm_pert[(size_t)last * (size_t)nao + (size_t)last] = -1.0 / S_ao[(size_t)last * (size_t)nao + (size_t)last];
    CHECK(aim_gaussian_df_fit_extra_density(ctx, gdf, wfn_lih, dm_pert, 1, 0.0, c_ex_coul, c_ex_sob) == AIM_OK,
          "fit_extra_density zero-charge perturbation");

    aim_gaussian_df_report rep_after;
    CHECK(aim_gaussian_df_get_report(gdf, &rep_after) == AIM_OK && rep_after.n_extra_rhs == 1,
          "n_extra_rhs incremented");
    double ex_norm2 = 0.0;
    for (int32_t P = 0; P < rep_after.n_aux_funcs; ++P) ex_norm2 += c_ex_coul[P] * c_ex_coul[P];
    CHECK(ex_norm2 > 1e-6, "extra dipole-like RHS non-trivial");

    free(S_ao);
    free(dm_pert);
    free(c_ex_coul);
    free(c_ex_sob);

    *wfn_lih_out = wfn_lih;
    *gdf_lih_out = gdf;
    return 0;
}

static int test_4c_spinor_current(aim_ctx *ctx)
{
    int32_t st = AIM_OK;
    aim_wfx_4c_density *d4 = aim_wfx_4c_density_load_project_state(
        AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", &st);
    CHECK(d4 != NULL && st == AIM_OK, "load 4c Kramers pair");

    aim_gaussian_df_report rep4;
    aim_gaussian_df *gdf4 = aim_gaussian_df_build_4c(ctx, d4, NULL, NULL, &rep4, &st);
    CHECK(gdf4 != NULL && st == AIM_OK, "build DF for 4c Kramers pair");
    CHECK(rep4.is_four_component == 1, "is_four_component == 1");
    CHECK(fabs(rep4.charge_coulomb_fit - 2.0) < 1e-10, "4c charge conserved");

    static const double pt4[3] = {0.022, 0.017, 0.019};
    double j4[3] = {0}, A4[3] = {0};
    CHECK(aim_gaussian_df_eval_4c_current(gdf4, pt4, j4, A4) == AIM_OK, "eval 4c Kramers current");
    CHECK(vec3_norm(j4) < 1e-10, "Kramers time-reversal Dirac current cancels");
    aim_gaussian_df_destroy(gdf4);
    aim_wfx_4c_density_destroy(d4);

    /* Broken-Kramers single-spinor state with nonzero Dirac 3-current */
    size_t len4 = 0;
    char *wfx4 = read_text_file(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", &len4);
    CHECK(wfx4 != NULL, "read 4c fixture text");
    CHECK(replace_block_value(&wfx4, "Net Charge", "1"), "patch 4c Net Charge");
    CHECK(replace_block_value(&wfx4, "Number of Electrons", "1"), "patch 4c Number of Electrons");
    CHECK(replace_block_value(&wfx4, "Molecular Orbital Occupation Numbers", "1.0 0.0"), "patch 4c MO occs");
    CHECK(replace_once(&wfx4, "0 0.060287512548271853 0 0", "0 0.120287512548271853 0 0"), "patch 4c Small spinor current");
    CHECK(replace_once(&wfx4, "1 0 0 1", "1 0 0 0"), "patch 4c KRDM real part");

    char broken_path[512];
    snprintf(broken_path, sizeof(broken_path), "%s/test_gdf_broken_4c.wfx", AIM_BINARY_DIR);
    FILE *fb = fopen(broken_path, "wb");
    CHECK(fb != NULL, "open broken-Kramers 4c temp wfx");
    fwrite(wfx4, 1u, strlen(wfx4), fb);
    fclose(fb);
    free(wfx4);

    aim_wfx_4c_density *d4b = aim_wfx_4c_density_load_project_state(broken_path, &st);
    CHECK(d4b != NULL && st == AIM_OK, "load broken-Kramers 4c wfx");
    double j_ex[3] = {0};
    CHECK(aim_wfx_4c_density_eval_current(d4b, pt4, j_ex) == AIM_OK, "exact 4c Dirac current");
    CHECK(vec3_norm(j_ex) > 1e-4, "broken-Kramers exact Dirac current nonzero");

    aim_gaussian_df_report rep4b;
    aim_gaussian_df *gdf4b = aim_gaussian_df_build_4c(ctx, d4b, NULL, NULL, &rep4b, &st);
    CHECK(gdf4b != NULL && st == AIM_OK, "build DF for broken-Kramers 4c");
    CHECK(fabs(rep4b.charge_exact - 1.0) < 1e-3 &&
          fabs(rep4b.charge_coulomb_fit - rep4b.charge_exact) < 1e-10,
          "broken-Kramers 4c charge conserved");
    double j_df[3] = {0}, A_df[3] = {0};
    CHECK(aim_gaussian_df_eval_4c_current(gdf4b, pt4, j_df, A_df) == AIM_OK, "DF eval_4c_current");
    CHECK(vec3_norm(j_df) > 1e-4 && vec3_norm(A_df) > 1e-5, "DF 4c current & vector potential nonzero");
    CHECK(vec3_diff_norm(j_df, j_ex) / vec3_norm(j_ex) < 0.25, "DF 4c current approximates exact");

    aim_gaussian_df_destroy(gdf4b);
    aim_wfx_4c_density_destroy(d4b);
    (void)remove(broken_path);
    return 0;
}

static int test_h5_three_modes_and_stripped(aim_ctx *ctx, const aim_gaussian_df *gdf_lih)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("test_gaussian_df: the three-mode .aimh5 pipeline needs HDF5 (libaim built without it)");
        return 0;
    }

    char p_exact[512], p_polish[512], p_only[512], p_strip[512], p_strip_lih[512];
    snprintf(p_exact,     sizeof(p_exact),     "%s/test_gdf_exact.aimh5",        AIM_BINARY_DIR);
    snprintf(p_polish,    sizeof(p_polish),    "%s/test_gdf_polish.aimh5",       AIM_BINARY_DIR);
    snprintf(p_only,      sizeof(p_only),      "%s/test_gdf_only.aimh5",         AIM_BINARY_DIR);
    snprintf(p_strip,     sizeof(p_strip),     "%s/test_gdf_stripped.aimh5",     AIM_BINARY_DIR);
    snprintf(p_strip_lih, sizeof(p_strip_lih), "%s/test_gdf_stripped_lih.aimh5", AIM_BINARY_DIR);
    (void)remove(p_exact); (void)remove(p_polish); (void)remove(p_only);
    (void)remove(p_strip); (void)remove(p_strip_lih);

    const char *wfx_src = AIM_SOURCE_DIR "/tests/data/he2_34bohr_631g.wfx";
    CHECK(aim_wfx_to_h5(wfx_src, p_exact) == AIM_OK, "wfx->h5 exact");
    CHECK(aim_wfx_to_h5(wfx_src, p_polish) == AIM_OK, "wfx->h5 polish");
    CHECK(aim_wfx_to_h5(wfx_src, p_only) == AIM_OK, "wfx->h5 only");

    aim_h5_project_options popt;
    memset(&popt, 0, sizeof(popt));
    popt.compute_bie = AIM_H5_BIE_ON;
    popt.populate_integrals = 0;
    popt.scale_factor = 1.0;

    int32_t nc_e = 0, na_e = 0, nc_p = 0, na_p = 0, nc_o = 0, na_o = 0;
    CHECK(aim_ctx_set_df_mode(ctx, AIM_DF_MODE_EXACT) == AIM_OK, "set mode exact");
    CHECK(aim_h5_run_project_selected(ctx, p_exact, &popt, NULL, NULL, &nc_e, &na_e) == AIM_OK, "run exact project");
    CHECK(aim_ctx_set_df_mode(ctx, AIM_DF_MODE_POLISH) == AIM_OK, "set mode polish");
    CHECK(aim_h5_run_project_selected(ctx, p_polish, &popt, NULL, NULL, &nc_p, &na_p) == AIM_OK, "run polish project");
    CHECK(aim_ctx_set_df_mode(ctx, AIM_DF_MODE_ONLY) == AIM_OK, "set mode only");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
          "select the component sum for the DF-only comparison");
    CHECK(aim_h5_run_project_selected(ctx, p_only, &popt, NULL, NULL, &nc_o, &na_o) == AIM_OK, "run df_only project");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK,
          "restore automatic routing after the DF-only comparison");

    int32_t m_e = -1, r_e = -1, m_p = -1, r_p = -1, m_o = -1, r_o = -1;
    CHECK(aim_h5_read_eval_mode(p_exact, &m_e, &r_e) == AIM_OK &&
          m_e == AIM_DF_MODE_EXACT && r_e == 1, "eval_mode exact/research=1");
    CHECK(aim_h5_read_eval_mode(p_polish, &m_p, &r_p) == AIM_OK &&
          m_p == AIM_DF_MODE_POLISH && r_p == 1, "eval_mode df_polish/research=1");
    CHECK(aim_h5_read_eval_mode(p_only, &m_o, &r_o) == AIM_OK &&
          m_o == AIM_DF_MODE_ONLY && r_o == 0, "eval_mode df_only/research=0");

    double dc_e = 0.0, pt_e = 0.0, sf_e = 0.0, dc_o = 0.0, pt_o = 0.0, sf_o = 0.0;
    int32_t dcov_e = -1, ptov_e = -1, dcov_o = -1, ptov_o = -1;
    CHECK(aim_h5_read_project_tolerances(p_exact, &dc_e, &pt_e, &sf_e, &dcov_e, &ptov_e) == AIM_OK &&
          fabs(dc_e - 1e-12) < 1e-20 && fabs(pt_e - 1e-4) < 1e-15 && fabs(sf_e - 1.0) < 1e-15 &&
          dcov_e == 0 && ptov_e == 0,
          "default exact project tolerances recorded");
    CHECK(aim_h5_read_project_tolerances(p_only, &dc_o, &pt_o, &sf_o, &dcov_o, &ptov_o) == AIM_OK &&
          fabs(dc_o - 1e-4) < 1e-15 && fabs(pt_o - 5e-3) < 1e-15 && fabs(sf_o - 1.0) < 1e-15 &&
          dcov_o == 0 && ptov_o == 0,
          "default df_only project tolerances recorded");

    CHECK(nc_e == nc_p && na_e == 2 && na_p == 2 && na_o == 2, "CP & atom counts agree");
    aim_atom_result at_e[2], at_p[2];
    int32_t nqe = 0, iqe = 0, nqp = 0, iqp = 0;
    CHECK(aim_h5_read_basins(p_exact, &nqe, &iqe, 2, at_e, NULL) == AIM_OK && iqe == 1, "read exact basins");
    CHECK(aim_h5_read_basins(p_polish, &nqp, &iqp, 2, at_p, NULL) == AIM_OK && iqp == 1, "read polish basins");
    for (int a = 0; a < 2; ++a) {
        CHECK(fabs(at_e[a].N - at_p[a].N) < 1e-4, "polish N matches exact");
        CHECK(fabs(at_e[a].E_BIE - at_p[a].E_BIE) < 1e-4, "polish E_BIE matches exact");
    }

    /* Standalone stripped-orbital .aimh5 roundtrip on LiH DF */
    int32_t st_lih_rel = AIM_OK;
    CHECK(aim_h5_write_gaussian_df(p_strip_lih, gdf_lih) == AIM_OK, "create LiH stripped-orbital .aimh5");
    CHECK(aim_is_h5_file(p_strip_lih) == 1, "LiH stripped file recognized as aim_h5");
    CHECK(aim_wfn_load_file(p_strip_lih, NULL, NULL, NULL, NULL) == NULL, "LiH stripped file has no /orbitals or /rdm");
    aim_gaussian_df *gdf_lih_rel = aim_h5_load_gaussian_df(p_strip_lih, &st_lih_rel);
    CHECK(gdf_lih_rel != NULL && st_lih_rel == AIM_OK, "load LiH gaussian_df from stripped .aimh5");
    aim_gaussian_df_destroy(gdf_lih_rel);
    (void)remove(p_strip_lih);

    /* Standalone stripped-orbital .aimh5 full DF-only workflow (He2) */
    int32_t st_he2 = AIM_OK;
    aim_gaussian_df *gdf_he2 = aim_h5_load_gaussian_df(p_only, &st_he2);
    CHECK(gdf_he2 != NULL && st_he2 == AIM_OK, "load He2 gaussian_df from p_only");
    CHECK(aim_h5_write_gaussian_df(p_strip, gdf_he2) == AIM_OK, "create standalone stripped-orbital .aimh5");
    aim_gaussian_df_destroy(gdf_he2);
    CHECK(aim_is_h5_file(p_strip) == 1, "stripped file recognized as aim_h5");
    CHECK(aim_wfn_load_file(p_strip, NULL, NULL, NULL, NULL) == NULL, "stripped file has no /orbitals or /rdm");

    int32_t st_rel = AIM_OK;
    aim_gaussian_df *gdf_rel = aim_h5_load_gaussian_df(p_strip, &st_rel);
    CHECK(gdf_rel != NULL && st_rel == AIM_OK, "load gaussian_df from stripped .aimh5");

    aim_ctx *ctx_def = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx_def != NULL, "fresh default ctx");
    int32_t nc_s = 0, na_s = 0, m_s = -1, r_s = -1;
    CHECK(aim_ctx_set_param_str(ctx_def, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
          "select the component sum for the stripped DF-only comparison");
    CHECK(aim_h5_run_project_selected(ctx_def, p_strip, &popt, NULL, NULL, &nc_s, &na_s) == AIM_OK,
          "run project on standalone stripped .aimh5");
    CHECK(aim_ctx_set_param_str(ctx_def, "basin.bie_partition", "auto", NULL, 0) == AIM_OK,
          "restore automatic routing after the stripped DF-only comparison");
    CHECK(aim_h5_read_eval_mode(p_strip, &m_s, &r_s) == AIM_OK &&
          m_s == AIM_DF_MODE_ONLY && r_s == 0, "stripped project stamped df_only/research=0");

    static const char *const fields[6] = {"rho", "grad_norm", "esp", "elf", "dori", "negative_laplacian"};
    for (int f = 0; f < 6; ++f) {
        CHECK(aim_h5_generate_grid(ctx_def, p_strip, fields[f], fields[f], 0.9, NULL) == AIM_OK,
              "generate grid on stripped .aimh5");
    }

    aim_scene sc;
    memset(&sc, 0, sizeof(sc));
    CHECK(aim_scene_build(ctx_def, aim_gaussian_df_cartoon_wfn(gdf_rel), "Stripped", AIM_SCENE_ALL, &sc) == AIM_OK,
          "scene_build on stripped cartoon_wfn");
    CHECK(sc.eval_mode == AIM_DF_MODE_ONLY && sc.n_atoms == 2 && sc.n_cps >= 2,
          "scene carries eval_mode=df_only");
    aim_scene_free(&sc);

    aim_ctx_destroy(ctx_def);
    aim_gaussian_df_destroy(gdf_rel);
    (void)remove(p_exact); (void)remove(p_polish); (void)remove(p_only); (void)remove(p_strip);

    /* H2O df_only defaults cp.rho_floor = 1e-4 to filter outer-tail DF ripples,
     * while an explicit cp.rho_floor override is still honored. */
    {
        char p_h2o_def[512], p_h2o_ovr[512];
        snprintf(p_h2o_def, sizeof(p_h2o_def), "%s/test_gdf_h2o_def.aimh5", AIM_BINARY_DIR);
        snprintf(p_h2o_ovr, sizeof(p_h2o_ovr), "%s/test_gdf_h2o_ovr.aimh5", AIM_BINARY_DIR);
        (void)remove(p_h2o_def); (void)remove(p_h2o_ovr);
        CHECK(aim_wfx_to_h5(AIM_SOURCE_DIR "/tests/data/h2o_rhf_631gs.wfx", p_h2o_def) == AIM_OK, "wfx->h5 h2o def");
        CHECK(aim_wfx_to_h5(AIM_SOURCE_DIR "/tests/data/h2o_rhf_631gs.wfx", p_h2o_ovr) == AIM_OK, "wfx->h5 h2o ovr");

        aim_ctx *ctx_h2o = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx_h2o != NULL, "ctx_h2o");
        aim_h5_project_options hopt;
        memset(&hopt, 0, sizeof(hopt));
        hopt.compute_bie = AIM_H5_BIE_OFF;
        hopt.graph_only = 1;
        hopt.scale_factor = 1.0;

        int32_t nc_def = 0, na_def = 0;
        CHECK(aim_ctx_set_df_mode(ctx_h2o, AIM_DF_MODE_ONLY) == AIM_OK, "h2o df_only");
        int32_t rc_def = aim_h5_run_project_selected(ctx_h2o, p_h2o_def, &hopt, NULL, NULL, &nc_def, &na_def);
        CHECK(rc_def == AIM_OK || rc_def == AIM_ERR_CONVERGE,
              "h2o df_only default cp.rho_floor run");

        int32_t nc_ovr = 0, na_ovr = 0;
        CHECK(aim_ctx_set_param_f64(ctx_h2o, "cp.rho_floor", 1e-10) == AIM_OK, "override cp.rho_floor");
        int32_t rc_ovr = aim_h5_run_project_selected(ctx_h2o, p_h2o_ovr, &hopt, NULL, NULL, &nc_ovr, &na_ovr);
        CHECK(rc_ovr == AIM_OK || rc_ovr == AIM_ERR_CONVERGE,
              "h2o df_only explicit cp.rho_floor=1e-10 run");
        CHECK(nc_def >= 5 && nc_def < 10 && nc_ovr > nc_def,
              "default cp.rho_floor=1e-4 filters H2O df_only tail ripples relative to 1e-10 override");

        aim_ctx_destroy(ctx_h2o);
        (void)remove(p_h2o_def); (void)remove(p_h2o_ovr);
    }
    return 0;
}

static int test_df_options_and_roundtrip(aim_ctx *ctx, const aim_wfn *wfn_lih)
{
    aim_gaussian_df_options odef, oget;
    aim_gaussian_df_options_default(&odef);
    CHECK(aim_ctx_get_df_options(ctx, &oget) == AIM_OK, "ctx get default df_options");
    CHECK(oget.max_l_aux == 6 && oget.max_l_aux_explicit == 1 && oget.disable_tier2 == 0 &&
          oget.validate_samples == 48 && fabs(oget.aux_lindep - 1e-7) < 1e-18 &&
          fabs(oget.metric_lindep - 1e-11) < 1e-22 && fabs(oget.sobolev_tau_bohr2 - 0.25) < 1e-15 &&
          fabs(oget.xc_eig_tol - 1e-10) < 1e-20 && fabs(oget.tier2_occ_tol - 1e-10) < 1e-20,
          "default df_options match specification");

    /* Invalid option validation + high-l acceptance up to 16 */
    aim_gaussian_df_options o8 = odef;
    o8.max_l_aux = 8;
    CHECK(aim_ctx_set_df_options(ctx, &o8) == AIM_OK, "accept max_l_aux=8");
    aim_gaussian_df_options obad = odef;
    obad.max_l_aux = 17;
    CHECK(aim_ctx_set_df_options(ctx, &obad) == AIM_ERR_ARG, "reject max_l_aux=17");
    obad = odef; obad.aux_lindep = 1.0;
    CHECK(aim_ctx_set_df_options(ctx, &obad) == AIM_ERR_ARG, "reject aux_lindep=1.0");
    obad = odef; obad.metric_lindep = 1.0;
    CHECK(aim_ctx_set_df_options(ctx, &obad) == AIM_ERR_ARG, "reject metric_lindep=1.0");
    obad = odef; obad.xc_eig_tol = 1.0;
    CHECK(aim_ctx_set_df_options(ctx, &obad) == AIM_ERR_ARG, "reject xc_eig_tol=1.0");
    obad = odef; obad.tier2_occ_tol = 1.0;
    CHECK(aim_ctx_set_df_options(ctx, &obad) == AIM_ERR_ARG, "reject tier2_occ_tol=1.0");
    obad = odef; obad.sobolev_tau_bohr2 = NAN;
    CHECK(aim_ctx_set_df_options(ctx, &obad) == AIM_ERR_ARG, "reject NAN sobolev_tau");

    /* Zero-initialized struct keeps max_l_aux == 6 when only sobolev_tau_bohr2 is set */
    aim_gaussian_df_options ozero;
    memset(&ozero, 0, sizeof(ozero));
    ozero.sobolev_tau_bohr2 = 0.4;
    CHECK(aim_ctx_set_df_options(ctx, &ozero) == AIM_OK, "accept zero-init partial df_options");
    CHECK(aim_ctx_get_df_options(ctx, &oget) == AIM_OK &&
          oget.max_l_aux == 6 && fabs(oget.sobolev_tau_bohr2 - 0.4) < 1e-15,
          "zero-init preserves max_l_aux=6 with custom sobolev_tau");

    /* Explicit max_l_aux = 0 selects s-only auxiliary shells */
    aim_gaussian_df_options os_only;
    aim_gaussian_df_options_default(&os_only);
    os_only.max_l_aux = 0;
    os_only.disable_tier2 = 1;
    os_only.validate_samples = 12;
    os_only.aux_lindep = 1e-5;
    os_only.metric_lindep = 1e-9;
    os_only.sobolev_tau_bohr2 = 0.35;
    os_only.xc_eig_tol = 1e-6;
    os_only.tier2_occ_tol = 1e-5;
    CHECK(aim_ctx_set_df_options(ctx, &os_only) == AIM_OK, "set explicit s-only + no-tier2 df_options");

    int32_t st = AIM_OK;
    aim_gaussian_df_report rep;
    aim_gaussian_df *gdf_s = aim_gaussian_df_build_wfn(ctx, wfn_lih, NULL, NULL, &rep, &st);
    CHECK(gdf_s != NULL && st == AIM_OK, "build DF from ctx df_options");
    CHECK(rep.n_aux_shells > 0 && rep.n_aux_funcs == rep.n_aux_shells,
          "explicit max_l_aux=0 yields s-only auxiliary basis");
    CHECK(rep.n_tier2_modes == 0 && rep.n_validate_pts == 12,
          "disable_tier2=1 and validate_samples=12 honored");

    const double pt0[3] = {0.0, 0.0, 0.5};
    double rho0 = 0.0, gkin0 = 0.0;
    CHECK(aim_gaussian_df_eval_batch(ctx, gdf_s, 1, pt0, 0, 1, &rho0, NULL, NULL, &gkin0, NULL) == AIM_ERR_UNSUPPORTED,
          "kinetic batch eval returns AIM_ERR_UNSUPPORTED when Tier-2 disabled");

    aim_gaussian_df_options gopt;
    CHECK(aim_gaussian_df_get_options(gdf_s, &gopt) == AIM_OK &&
          gopt.max_l_aux == 0 && gopt.disable_tier2 == 1 && gopt.validate_samples == 12 &&
          fabs(gopt.aux_lindep - 1e-5) < 1e-15 && fabs(gopt.metric_lindep - 1e-9) < 1e-18 &&
          fabs(gopt.sobolev_tau_bohr2 - 0.35) < 1e-15 && fabs(gopt.xc_eig_tol - 1e-6) < 1e-15 &&
          fabs(gopt.tier2_occ_tol - 1e-5) < 1e-15,
          "aim_gaussian_df_get_options reports normalized options");

    if (aim_has_hdf5()) {
        char p_opt[512];
        snprintf(p_opt, sizeof(p_opt), "%s/test_gdf_opts.aimh5", AIM_BINARY_DIR);
        (void)remove(p_opt);
        CHECK(aim_h5_write_gaussian_df(p_opt, gdf_s) == AIM_OK, "write gdf with custom options");
        aim_gaussian_df *gdf_rel = aim_h5_load_gaussian_df(p_opt, &st);
        CHECK(gdf_rel != NULL && st == AIM_OK, "load gdf with custom options");
        aim_gaussian_df_options ropt;
        CHECK(aim_gaussian_df_get_options(gdf_rel, &ropt) == AIM_OK &&
              ropt.max_l_aux == 0 && ropt.max_l_aux_explicit == 1 &&
              ropt.disable_tier2 == 1 && ropt.validate_samples == 12 &&
              fabs(ropt.aux_lindep - 1e-5) < 1e-15 && fabs(ropt.metric_lindep - 1e-9) < 1e-18 &&
              fabs(ropt.sobolev_tau_bohr2 - 0.35) < 1e-15 && fabs(ropt.xc_eig_tol - 1e-6) < 1e-15 &&
              fabs(ropt.tier2_occ_tol - 1e-5) < 1e-15,
              "HDF5 roundtrip preserves all 8 df_options fields");
        aim_gaussian_df_destroy(gdf_rel);
        (void)remove(p_opt);
    }

    aim_gaussian_df_destroy(gdf_s);
    CHECK(aim_ctx_set_df_options(ctx, NULL) == AIM_OK, "reset ctx df_options");
    CHECK(aim_ctx_get_df_options(ctx, &oget) == AIM_OK &&
          oget.max_l_aux == 6 && oget.disable_tier2 == 0 && fabs(oget.sobolev_tau_bohr2 - 0.25) < 1e-15,
          "ctx df_options reset restores defaults");
    return 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL && aim_ctx_df_mode(ctx) == AIM_DF_MODE_EXACT,
          "aim_ctx_create defaults df_mode to exact");

    if (test_autoaux_rotation_and_host_aux(ctx) != 0) {
        aim_ctx_destroy(ctx);
        return 1;
    }

    aim_wfn *wfn_lih = NULL;
    aim_gaussian_df *gdf_lih = NULL;
    if (test_tier1_tier2_maxwell_edf_and_jets(ctx, &wfn_lih, &gdf_lih) != 0) {
        aim_gaussian_df_destroy(gdf_lih);
        aim_wfn_destroy(wfn_lih);
        aim_ctx_destroy(ctx);
        return 1;
    }

    if (test_df_options_and_roundtrip(ctx, wfn_lih) != 0) {
        aim_gaussian_df_destroy(gdf_lih);
        aim_wfn_destroy(wfn_lih);
        aim_ctx_destroy(ctx);
        return 1;
    }

    if (test_4c_spinor_current(ctx) != 0) {
        aim_gaussian_df_destroy(gdf_lih);
        aim_wfn_destroy(wfn_lih);
        aim_ctx_destroy(ctx);
        return 1;
    }

    int rc = test_h5_three_modes_and_stripped(ctx, gdf_lih);
    aim_gaussian_df_destroy(gdf_lih);
    aim_wfn_destroy(wfn_lih);
    aim_ctx_destroy(ctx);
    if (rc != 0) return 1;

    printf("PASS: Analytical Gaussian DF two-tier engine, 4c spinor current, 3-mode pipeline, and stripped .aimh5 verified.\n");
    return aim_test_status(0);
}
