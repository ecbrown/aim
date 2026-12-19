/*
 * test_observables_aromaticity.c — Complete Pointwise Field Observatory, Exact AOM
 *                                  Localization/Delocalization Sum Rules, & AIM Energy-Tied
 *                                  [n]Annulene + Pyridine Aromaticity Tests
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

static void build_ring_annulene(
    int n_ring, int is_pyridine, double r1, double r2, double z_alt, double r_ch,
    double *Z_out, double *xyz_out)
{
    const int tot = 2 * n_ring;
    const double dtheta = (2.0 * 3.14159265358979323846) / (double)n_ring;
    /* Alternating radii when r1 != r2 represent bond alternation on polygon */
    double radius = 0.5 * (r1 + r2) / (2.0 * sin(0.5 * dtheta));
    double alt = (r2 - r1) / (r1 + r2);
    for (int k = 0; k < n_ring; ++k) {
        double th = (double)k * dtheta + ((k & 1) ? (-0.28 * alt * dtheta) : (0.28 * alt * dtheta));
        double z = (k & 1) ? z_alt : -z_alt;
        Z_out[k] = (is_pyridine && k == 0) ? 7.0 : 6.0;
        xyz_out[3 * k + 0] = radius * cos(th);
        xyz_out[3 * k + 1] = radius * sin(th);
        xyz_out[3 * k + 2] = z;

        int hk = n_ring + k;
        Z_out[hk] = 1.0;
        /* In pyridine, atom 0 is sp2 N lone pair (zero H at k==0), wait: make pyridine N=5 C + 5 H = 11 atoms! */
        double rh = radius + r_ch;
        xyz_out[3 * hk + 0] = rh * cos(th);
        xyz_out[3 * hk + 1] = rh * sin(th);
        xyz_out[3 * hk + 2] = 1.35 * z;
    }
    (void)tot;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(ctx != NULL, "create context")) return 1;

    /* 1. Verify full pointwise observatory & Ehrenfest force F_a = -d_b sigma_{ab} on LiH */
    {
        const double z_lih[2] = {3.0, 1.0};
        const double xyz_lih[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 3.01};
        double e_lih = 0.0;
        aim_wfn *wfn = aim_wfn_from_geometry(ctx, 2, z_lih, xyz_lih, 0, 0, &e_lih);
        if (!expect(wfn != NULL, "LiH geometry RHF")) return 1;

        const double pt[3] = {0.22, -0.15, 1.45};
        aim_point_observables ob;
        if (!expect(aim_eval_observables_batch(ctx, wfn, 1, pt, 1, &ob) == AIM_OK,
                    "eval_observables_batch with ESP")) {
            return 1;
        }

        if (!expect(fabs(ob.L_bader - (-0.25 * ob.laplacian)) < 1e-11, "L = K - G == -0.25 lap(rho)") ||
            !expect(fabs(ob.stress_trace - (-ob.G - ob.K)) < 1e-11, "Tr(sigma) == -G - K") ||
            !expect(fabs(ob.stress_trace - (0.25 * ob.laplacian - 2.0 * ob.G)) < 1e-11, "Tr(sigma) == v_virial") ||
            !expect(ob.elf >= 0.0 && ob.elf <= 1.0 && ob.lol >= 0.0 && ob.lol <= 1.0 &&
                    ob.dori >= 0.0 && ob.dori <= 1.0 && ob.rdg >= 0.0, "dimensionless indicators in [0,1]") ||
            !expect(isfinite(ob.esp) && isfinite(ob.H_cremer_kraka), "finite ESP and H_CK")) {
            return 1;
        }

        /* Finite-difference verification of Ehrenfest force F_a = -sum_b d_b sigma_{ab} */
        const double eps = 1e-5;
        double fd_pts[18];
        for (int b = 0; b < 3; ++b) {
            for (int k = 0; k < 3; ++k) {
                fd_pts[3 * (2 * b + 0) + k] = pt[k] + ((k == b) ? eps : 0.0);
                fd_pts[3 * (2 * b + 1) + k] = pt[k] - ((k == b) ? eps : 0.0);
            }
        }
        aim_point_observables ob_fd[6];
        if (!expect(aim_eval_observables_batch(ctx, wfn, 6, fd_pts, 0, ob_fd) == AIM_OK, "FD obs")) return 1;
        for (int a = 0; a < 3; ++a) {
            double neg_div = 0.0;
            for (int b = 0; b < 3; ++b) {
                double d_sig = (ob_fd[2 * b + 0].stress[3 * a + b] - ob_fd[2 * b + 1].stress[3 * a + b]) / (2.0 * eps);
                neg_div -= d_sig;
            }
            if (!expect(fabs(ob.F_ehrenfest[a] - neg_div) < 1e-8,
                        "analytic Ehrenfest force matches -div(stress)")) {
                return 1;
            }
        }

        /* Exact AOM localization/delocalization sum rule: lambda(A) + 0.5 sum_{B!=A} delta(A,B) == N(A) */
        aim_aom_atom_result coarse[2], fine[2];
        if (!expect(aim_ctx_set_param_f64(ctx, "quad.tol", 1e-3) == AIM_OK &&
                    aim_compute_aom_localization(ctx, wfn, 2, NULL, coarse, NULL, NULL, NULL) == AIM_OK &&
                    aim_ctx_set_param_f64(ctx, "quad.tol", 1e-7) == AIM_OK &&
                    aim_compute_aom_localization(ctx, wfn, 2, NULL, fine, NULL, NULL, NULL) == AIM_OK &&
                    aim_ctx_set_param_f64(ctx, "quad.tol", 1e-6) == AIM_OK,
                    "AOM localization on LiH at two adaptive quadrature tolerances")) return 1;
        for (int a = 0; a < 2; ++a) {
            if (!expect(fabs(fine[a].sum_rule_residual) < 1e-6 &&
                        fabs(fine[a].sum_rule_residual) < 0.01 * fabs(coarse[a].sum_rule_residual),
                        "unadjusted LiH localization sum converges on grid refinement")) return 1;
        }
        if (!expect(fine[0].r_bonded > 0.0 && fine[1].r_bonded > 0.0 &&
                    fabs(fine[0].r_bonded + fine[1].r_bonded - 3.01) < 1e-6,
                    "the two LiH bonded radii reach the same on-axis BCP")) return 1;
        aim_wfn_destroy(wfn);
    }
    {
        const double z = 1.0, center[3] = {0.0, 0.0, 0.0};
        const int32_t atom = 0, l = 0, np = 1;
        const double alpha = 1.0, coeff = 1.0, occ = 1.0;
        aim_wfn *he = aim_wfn_create_gto(1, &z, center, 1, &atom, &l, &np, &alpha, &coeff,
                                         0, 1, 1, &occ, &coeff);
        aim_aom_atom_result basin;
        if (!expect(he && aim_compute_aom_localization(ctx, he, 1, NULL, &basin, NULL, NULL, NULL) == AIM_OK &&
                    fabs(basin.N - 1.0) < 1e-10 && fabs(basin.sum_rule_residual) < 1e-10,
                    "normalized single-center Gaussian saturates the localization sum rule")) return 1;
        const int32_t edf_atom = 0, edf_type = 1;
        const double edf_exponent = 1.0, edf_coefficient = 0.1;
        aim_ehrenfest_force_basin force;
        aim_ehrenfest_force_report force_report;
        if (!expect(aim_wfn_set_edf_primitives(he, 1, &edf_atom, &edf_type, &edf_exponent,
                                               &edf_coefficient) == AIM_OK &&
                    aim_diagnostic_ehrenfest_force_wfn(ctx, he, NULL, NULL, 1,
                                                       &force, &force_report) == AIM_ERR_UNSUPPORTED,
                    "EDF density without orbital kinetic stress is explicitly unsupported")) return 1;
        aim_wfn_destroy(he);
        /* A pure p state has two density maxima away from the single
         * nuclear site. A one-atom result cannot represent these basins. */
        const int32_t p_shell = 1;
        const double pz[3] = {0.0,0.0,1.0};
        aim_wfn *node = aim_wfn_create_gto(1, &z, center, 1, &atom, &p_shell, &np, &alpha, &coeff,
                                           1, 1, 1, &occ, pz);
        if (!expect(node && aim_compute_aom_localization(ctx, node, 1, NULL, &basin, NULL, NULL, NULL)
                         == AIM_ERR_CONVERGE, "a node at a listed nucleus cannot serve as a density attractor")) return 1;
        aim_wfn_destroy(node);
    }
    {
        /* Equally populated gerade and ungerade orbitals made from two
         * unit-exponent Gaussians. The mixed state has one electron with
         * basin probabilities 1/2, so there are no electron pairs. */
        const int32_t atoms[2] = {0,1}, l[2] = {0,0}, np[2] = {1,1};
        const double xyz[6] = {0,0,-3,0,0,3}, unit[2] = {1,1}, occ[2] = {.5,.5};
        double overlap = exp(-18.0), g = 1.0/sqrt(2.0*(1.0+overlap)), u = 1.0/sqrt(2.0*(1.0-overlap));
        double orbitals[4] = {g,g,u,-u};
        aim_wfn *mixed = aim_wfn_create_gto(2, unit, xyz, 2, atoms, l, np, unit, unit, 0, 1, 2, occ, orbitals);
        aim_aom_atom_result basins[2];
        double delta[4], vxc[4];
        if (!expect(mixed && aim_wfn_set_1e_exact_cumulant(mixed) == AIM_OK &&
                    aim_compute_aom_localization(ctx, mixed, 2, NULL, basins, NULL, delta, vxc) == AIM_OK &&
                    fabs(basins[0].N-.5) < 1e-5 && fabs(basins[0].lambda_loc-.25) < 1e-5 &&
                    fabs(delta[1]-.5) < 1e-5 && fabs(vxc[1]+.25/6.) < 1e-4,
                    "one-electron ensemble has exact number variance and interbasin Hartree cancellation")) return 1;
        aim_wfn_destroy(mixed);
    }

    /* Integrate the scalar Ehrenfest force over the two rho basins of a
     * symmetric one-electron Gaussian pair. The plane z=0 is an exact rho
     * zero-flux boundary; its independently integrated Bader stress traction
     * checks the regional force sign as well as the whole-space zero law. */
    {
        const double z_pair[2] = {1.0, 1.0};
        const double xyz_pair[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
        const int32_t shell_atom[2] = {0, 1}, shell_l[2] = {0, 0}, shell_nprim[2] = {1, 1};
        const double exponents[2] = {1.0, 1.0}, primitive_coeff[2] = {1.0, 1.0};
        const double overlap = exp(-2.0);
        const double gerade = 1.0 / sqrt(2.0 * (1.0 + overlap));
        const double ungerade = 1.0 / sqrt(2.0 * (1.0 - overlap));
        const double occupations[2] = {0.5, 0.5};
        const double orbitals[4] = {gerade, gerade, ungerade, -ungerade};
        aim_wfn *pair = aim_wfn_create_gto(2, z_pair, xyz_pair, 2, shell_atom, shell_l, shell_nprim,
                                           exponents, primitive_coeff, 0, 1, 2, occupations, orbitals);
        if (!expect(pair != NULL, "construct symmetric one-electron Gaussian pair")) return 1;

        aim_ehrenfest_force_basin force_basins[2];
        aim_ehrenfest_force_report force_report;
        int32_t frc = aim_diagnostic_ehrenfest_force_wfn(ctx, pair, NULL, NULL, 2,
                                                         force_basins, &force_report);
        if (!expect(frc == AIM_OK && force_report.n_basins == 2,
                    "integrate Ehrenfest force on both scalar rho basins")) return 1;
        if (!expect(force_basins[0].atom_index == 0 && force_basins[1].atom_index == 1 &&
                    fabs(force_basins[0].attractor_xyz[2] + 1.0) < 0.01 &&
                    fabs(force_basins[0].attractor_xyz[2] + force_basins[1].attractor_xyz[2]) < 1e-6 &&
                    force_basins[0].converged && force_basins[1].converged &&
                    force_basins[0].n_quadrature_points > 0 && force_basins[1].n_quadrature_points > 0,
                    "force records follow converged BK basin ordering")) return 1;
        if (!expect(force_report.stress_convention == AIM_DIAGNOSTIC_FORCE_STRESS_BADER_1990_EQ_6_26 &&
                    force_report.boundary_convention == AIM_DIAGNOSTIC_FORCE_BOUNDARY_INSTANTANEOUS_RHO_ZERO_FLUX &&
                    force_report.balance_law == AIM_DIAGNOSTIC_FORCE_BALANCE_WHOLE_SPACE_STRESS_DECAY &&
                    force_report.frame_convention == AIM_DIAGNOSTIC_FORCE_FRAME_WFN_CARTESIAN_SNAPSHOT &&
                    force_report.independent_molecular_balance_available &&
                    !force_report.force_quadrature_error_available &&
                    !force_report.moving_boundary_terms_available,
                    "force report states stress, boundary, frame and error conventions")) return 1;
        if (!expect(fabs(force_report.electron_population_residual) < 1e-4 &&
                    fabs(force_report.balance_residual_au[0]) < 1e-3 &&
                    fabs(force_report.balance_residual_au[1]) < 1e-3 &&
                    fabs(force_report.balance_residual_au[2]) < 1e-3 &&
                    fabs(force_basins[0].force_au[2]) > 1e-2,
                    "raw regional forces satisfy independent whole-space balance without vanishing individually"))
            return 1;

        enum { SURFACE_NSEG = 64, SURFACE_NPTS = (SURFACE_NSEG + 1) * (SURFACE_NSEG + 1) };
        const double surface_h = 16.0 / (double)SURFACE_NSEG;
        double surface_xyz[3 * SURFACE_NPTS];
        aim_point_observables *surface_points = (aim_point_observables *)calloc(SURFACE_NPTS, sizeof(*surface_points));
        if (!expect(surface_points != NULL, "allocate independent plane-traction samples")) return 1;
        for (int iy = 0; iy <= SURFACE_NSEG; ++iy) {
            const double y = -8.0 + surface_h * (double)iy;
            for (int ix = 0; ix <= SURFACE_NSEG; ++ix) {
                const double x = -8.0 + surface_h * (double)ix;
                const size_t p = (size_t)iy * (SURFACE_NSEG + 1u) + (size_t)ix;
                surface_xyz[3u * p + 0u] = x;
                surface_xyz[3u * p + 1u] = y;
                surface_xyz[3u * p + 2u] = 0.0;
            }
        }
        if (!expect(aim_eval_observables_batch(ctx, pair, SURFACE_NPTS, surface_xyz, 0, surface_points) == AIM_OK,
                    "evaluate independent stress traction on the symmetry plane")) return 1;
        double sigma_zz_integral = 0.0;
        for (int iy = 0; iy <= SURFACE_NSEG; ++iy) {
            const double wy = (iy == 0 || iy == SURFACE_NSEG) ? 1.0 / 3.0 : ((iy & 1) ? 4.0 / 3.0 : 2.0 / 3.0);
            for (int ix = 0; ix <= SURFACE_NSEG; ++ix) {
                const double wx = (ix == 0 || ix == SURFACE_NSEG) ? 1.0 / 3.0 : ((ix & 1) ? 4.0 / 3.0 : 2.0 / 3.0);
                const size_t p = (size_t)iy * (SURFACE_NSEG + 1u) + (size_t)ix;
                sigma_zz_integral += (surface_h * surface_h * wx * wy) * surface_points[p].stress[8];
            }
        }
        free(surface_points);
        if (!expect(fabs(force_basins[0].force_au[2] + sigma_zz_integral) < 1e-2,
                    "lower-basin force matches independently integrated outward stress traction")) return 1;

        aim_em_field_spec em;
        memset(&em, 0, sizeof(em));
        em.efield[0] = 0.01;
        if (!expect(aim_wfn_set_em_field(pair, &em) == AIM_OK &&
                    aim_diagnostic_ehrenfest_force_wfn(ctx, pair, NULL, NULL, 2,
                                                       force_basins, &force_report) == AIM_ERR_UNSUPPORTED,
                    "external electromagnetic stress is explicitly unsupported")) return 1;
        aim_wfn_destroy(pair);
    }

    /* 2. [4]annulene, [6]annulene (benzene), [8]annulene (tub), & pyridine AIM aromaticity */
    double z6[12], x6[36];
    build_ring_annulene(6, 0, 2.636, 2.636, 0.0, 2.05, z6, x6);
    double e6 = 0.0;
    aim_wfn *w_bz = aim_wfn_from_geometry(ctx, 12, z6, x6, 0, 0, &e6);
    if (!expect(w_bz != NULL, "benzene D6h RHF")) return 1;

    aim_ring_aromaticity r_bz[4] = {0};
    int32_t nr_bz = 0;
    if (!expect(aim_compute_aromaticity(ctx, w_bz, 4, r_bz, &nr_bz) == AIM_OK && nr_bz == 1,
                "detect single 6-ring in benzene")) {
        aim_ring_aromaticity_free(4, r_bz);
        return 1;
    }
    if (!expect(r_bz[0].n_members == 6 && r_bz[0].I_ring > 1e-3 && r_bz[0].I_ring_norm > 0.30 &&
                r_bz[0].PDI > 0.04 && r_bz[0].E_arom_total < -0.01,
                "benzene strongly Hückel aromatic with E_arom_total < 0")) {
        aim_ring_aromaticity_free(4, r_bz);
        return 1;
    }
    for (int p = 0; p < 6; ++p) {
        if (!expect(fabs(r_bz[0].per_atom_weight[p] - (1.0 / 6.0)) < 2e-2 &&
                    fabs(r_bz[0].per_atom_eta_eq[p] - 1.0) < 2e-2,
                    "benzene symmetry gives equal 1/6 atomic aromaticity shares")) {
            aim_ring_aromaticity_free(4, r_bz);
            return 1;
        }
    }
    const double bz_e_arom_abs = fabs(r_bz[0].E_arom_total);
    aim_ring_aromaticity_free(4, r_bz);
    aim_wfn_destroy(w_bz);

    /* [4]annulene D2h */
    double z4[8], x4[24];
    build_ring_annulene(4, 0, 2.53, 2.96, 0.0, 2.04, z4, x4);
    double e4 = 0.0;
    aim_wfn *w_c4 = aim_wfn_from_geometry(ctx, 8, z4, x4, 0, 0, &e4);
    if (!expect(w_c4 != NULL, "[4]annulene D2h RHF")) return 1;
    aim_ring_aromaticity r_c4[4] = {0};
    int32_t nr_c4 = 0;
    if (!expect(aim_compute_aromaticity(ctx, w_c4, 4, r_c4, &nr_c4) == AIM_OK && nr_c4 == 1 &&
                r_c4[0].n_members == 4 && fabs(r_c4[0].E_arom_total) < 0.7 * bz_e_arom_abs,
                "[4]annulene aromaticity sharply suppressed relative to benzene")) {
        aim_ring_aromaticity_free(4, r_c4);
        return 1;
    }
    aim_ring_aromaticity_free(4, r_c4);
    aim_wfn_destroy(w_c4);

    /* Heterocyclic pyridine C5H5N (remove H at N index 0 -> 11 atoms) */
    double z_pyr[11], x_pyr[33], z_tmp[12], x_tmp[36];
    build_ring_annulene(6, 1, 2.61, 2.64, 0.0, 2.05, z_tmp, x_tmp);
    for (int k = 0; k < 6; ++k) {
        z_pyr[k] = z_tmp[k];
        memcpy(x_pyr + 3 * k, x_tmp + 3 * k, 3u * sizeof(double));
    }
    for (int k = 1; k < 6; ++k) {
        z_pyr[5 + k] = z_tmp[6 + k];
        memcpy(x_pyr + 3 * (5 + k), x_tmp + 3 * (6 + k), 3u * sizeof(double));
    }
    double e_pyr = 0.0;
    aim_wfn *w_pyr = aim_wfn_from_geometry(ctx, 11, z_pyr, x_pyr, 0, 0, &e_pyr);
    if (!expect(w_pyr != NULL, "pyridine C5H5N RHF")) return 1;
    aim_ring_aromaticity r_pyr[4] = {0};
    int32_t nr_pyr = 0;
    if (!expect(aim_compute_aromaticity(ctx, w_pyr, 4, r_pyr, &nr_pyr) == AIM_OK && nr_pyr == 1 &&
                r_pyr[0].n_members == 6 && r_pyr[0].E_arom_total < -0.01,
                "pyridine 6-ring energy-tied aromaticity resolved")) {
        aim_ring_aromaticity_free(4, r_pyr);
        return 1;
    }
    aim_ring_aromaticity_free(4, r_pyr);
    aim_wfn_destroy(w_pyr);

    /* Dynamic >12 ring support via obs.max_ring_size: [14]annulene D14h (28 atoms) */
    double z14[28], x14[84];
    build_ring_annulene(14, 0, 2.636, 2.636, 0.0, 2.05, z14, x14);
    double e14 = 0.0;
    aim_wfn *w_14 = aim_wfn_from_geometry(ctx, 28, z14, x14, 0, 0, &e14);
    if (!expect(w_14 != NULL, "[14]annulene D14h RHF")) return 1;
    aim_ring_aromaticity r14[4] = {0};
    int32_t nr_14 = 0;
    if (!expect(aim_compute_aromaticity(ctx, w_14, 4, r14, &nr_14) == AIM_ERR_CONVERGE,
                "[14]annulene exceeds default obs.max_ring_size=12")) {
        aim_ring_aromaticity_free(4, r14);
        aim_wfn_destroy(w_14);
        return 1;
    }
    aim_ring_aromaticity_free(4, r14);
    if (!expect(aim_ctx_set_param_i64(ctx, "obs.max_ring_size", 16) == AIM_OK,
                "raise obs.max_ring_size to 16") ||
        !expect(aim_compute_aromaticity(ctx, w_14, 4, r14, &nr_14) == AIM_OK &&
                nr_14 == 1 && r14[0].n_members == 14 && r14[0].member_cap == 14 &&
                r14[0].I_ring_norm > 0.1 && r14[0].E_arom_total < -0.01,
                "[14]annulene 14-member ring resolved dynamically")) {
        aim_ring_aromaticity_free(4, r14);
        aim_wfn_destroy(w_14);
        return 1;
    }
    aim_ring_aromaticity_free(4, r14);
    aim_wfn_destroy(w_14);

    aim_ctx_destroy(ctx);
    printf("PASS: Observatory (stress/Ehrenfest/ELF/DORI/ESP), AOM sum rules, and [n]annulene + pyridine aromaticity verified.\n");
    return 0;
}
