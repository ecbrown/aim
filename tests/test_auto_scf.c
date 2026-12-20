/*
 * test_auto_scf.c -- Auto mode: a geometry-only molecular RHF of H2 (energy between -1.15 and -1.12 hartree) and
 * the local test of its bond critical point.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>

static int test_seed_refinement(aim_ctx *ctx, aim_wfn *seed, double reference_energy)
{
    if (!seed || seed->n_no < 1 || seed->nao < 2 || !seed->no_C) return 1;
    const size_t ncoeff = (size_t)seed->n_no * (size_t)seed->nao;
    double *saved = (double *)malloc(ncoeff * sizeof(double));
    if (!saved) return 1;
    memcpy(saved, seed->no_C, ncoeff * sizeof(double));

    aim_scf_solve_report exact_report;
    aim_wfn *exact = aim_wfn_run_scf(ctx, seed, 0, &exact_report);
    const int exact_ok = exact && exact_report.status == AIM_OK && exact_report.converged && exact_report.stationary &&
                         exact_report.iterations == 0 &&
                         exact_report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                         exact_report.overlap_defect <= 1e-9 && fabs(exact_report.energy_ha - reference_energy) < 1e-9 &&
                         exact_report.hvp_linearity_error <= 1e-10 &&
                         exact_report.hessian_symmetry_error <= 1e-7 &&
                         exact_report.symmetry_builds_reduced > 0 && exact_report.symmetry_builds_full > 0 &&
                         exact_report.symmetry_ops_used > 1 &&
                         exact_report.symmetry_quartets_equivalent > exact_report.symmetry_quartets_computed &&
                         memcmp(saved, seed->no_C, ncoeff * sizeof(double)) == 0 &&
                         exact_report.stability_status != AIM_SCF_STABILITY_UNSTABLE;
    if (!exact_ok) fprintf(stderr, "FAIL: exact imported HF seed was not accepted as stationary (status %d, grad %.3e, linearity %.3e): %s\n",
                           (int)exact_report.status, exact_report.orbital_gradient_max, exact_report.hvp_linearity_error, exact_report.detail);
    aim_wfn_destroy(exact);

    /* A gauge sign change must not change the determinant, energy, or reported stationarity. */
    for (int32_t mu = 0; mu < seed->nao; ++mu) seed->no_C[mu] = -saved[mu];
    aim_scf_solve_report gauge_report;
    aim_wfn *gauge = aim_wfn_run_scf(ctx, seed, 0, &gauge_report);
    const int gauge_ok = gauge && gauge_report.stationary && gauge_report.status == AIM_OK &&
                         gauge_report.iterations == 0 &&
                         fabs(gauge_report.energy_ha - reference_energy) < 1e-9;
    if (!gauge_ok) fprintf(stderr, "FAIL: gauge-rotated imported seed changed the HF stationary state\n");
    aim_wfn_destroy(gauge);
    memcpy(seed->no_C, saved, ncoeff * sizeof(double));

    /* Mix the occupied orbital with an S-orthogonal AO direction by a small angle. */
    const size_t nn = (size_t)seed->nao * (size_t)seed->nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *virt = (double *)calloc((size_t)seed->nao, sizeof(double));
    double *SC = (double *)calloc((size_t)seed->nao, sizeof(double));
    int perturbed = 0;
    if (S && T && V && virt && SC && aim_md_int1e(seed, S, T, V) == AIM_OK) {
        for (int32_t mu = 0; mu < seed->nao; ++mu) {
            for (int32_t nu = 0; nu < seed->nao; ++nu)
                SC[mu] += S[(size_t)mu * (size_t)seed->nao + (size_t)nu] * saved[nu];
        }
        for (int32_t basis = 0; basis < seed->nao && !perturbed; ++basis) {
            memset(virt, 0, (size_t)seed->nao * sizeof(double));
            virt[basis] = 1.0;
            double projection = SC[basis];
            for (int32_t mu = 0; mu < seed->nao; ++mu) virt[mu] -= projection * saved[mu];
            double norm2 = 0.0;
            for (int32_t mu = 0; mu < seed->nao; ++mu)
                for (int32_t nu = 0; nu < seed->nao; ++nu)
                    norm2 += virt[mu] * S[(size_t)mu * (size_t)seed->nao + (size_t)nu] * virt[nu];
            if (norm2 > 1e-8) {
                const double inv = 1.0 / sqrt(norm2);
                const double theta = 2e-3;
                for (int32_t mu = 0; mu < seed->nao; ++mu)
                    seed->no_C[mu] = cos(theta) * saved[mu] + sin(theta) * inv * virt[mu];
                perturbed = 1;
            }
        }
    }
    aim_scf_solve_report near_report = {0};
    aim_wfn *near = perturbed ? aim_wfn_run_scf(ctx, seed, 0, &near_report) : NULL;
    const int near_ok = near && near_report.status == AIM_OK && near_report.converged && near_report.stationary &&
                        near_report.iterations > 0 &&
                        near_report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                        near_report.overlap_defect <= 1e-9 && fabs(near_report.energy_ha - reference_energy) < 1e-7 &&
                        near_report.hvp_linearity_error <= 1e-10 && near_report.hessian_symmetry_error <= 1e-7;
    if (!near_ok) fprintf(stderr, "FAIL: nearly stationary imported HF seed did not refine (status %d, grad %.3e): %s\n",
                          (int)near_report.status, near_report.orbital_gradient_max, near_report.detail);
    aim_wfn_destroy(near);
    memcpy(seed->no_C, saved, ncoeff * sizeof(double));
    free(saved); free(S); free(T); free(V); free(virt); free(SC);
    return (!exact_ok || !gauge_ok || !near_ok) ? 1 : 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    {
        const double z_h2[2] = {1.0, 1.0};
        const double xyz_h2[6] = {0.0, 0.0, 0.0,  0.0, 0.0, 1.401};
        double e_auto = 0.0;
        aim_wfn *w_auto = aim_wfn_from_geometry(ctx, 2, z_h2, xyz_h2, 0, 0, &e_auto);
        if (!w_auto || !(e_auto < -1.12 && e_auto > -1.15)) {
            fprintf(stderr, "FAIL: Auto mode H2 RHF expected E in (-1.15,-1.12), got %.6f\n", e_auto);
            return 1;
        }
        if (test_seed_refinement(ctx, w_auto, e_auto)) {
            aim_wfn_destroy(w_auto);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_cp cp_mid;
        const double seed_mid[3] = {0.0, 0.0, 0.7005};
        aim_refine_and_certify_cp(w_auto, seed_mid, 1e-4, &cp_mid);
        if (!cp_mid.local_test_passed || cp_mid.signature != -1) {
            fprintf(stderr, "FAIL: Auto mode H2 BCP local test failed\n");
            return 1;
        }
        aim_wfn_destroy(w_auto);
    }

    /* A stretched symmetric H2 seed exercises a very small orbital gap without an orbital-energy denominator. */
    {
        const double z_h2[2] = {1.0, 1.0};
        const double xyz_h2[6] = {0.0, 0.0, -3.0,  0.0, 0.0, 3.0};
        double e_stretched = 0.0;
        aim_wfn *stretched = aim_wfn_from_geometry(ctx, 2, z_h2, xyz_h2, 0, 1, &e_stretched);
        aim_scf_solve_report report = {0};
        aim_wfn *refined = stretched ? aim_wfn_run_scf(ctx, stretched, 0, &report) : NULL;
        const int near_degenerate_ok = refined && report.status == AIM_OK && report.stationary &&
                                       report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                                       report.hvp_linearity_error <= 1e-10 &&
                                       report.hessian_symmetry_error <= 1e-7 &&
                                       report.stability_status != AIM_SCF_STABILITY_UNSTABLE;
        if (!near_degenerate_ok) {
            fprintf(stderr, "FAIL: stretched H2 near-degenerate HF state was not diagnosed/converged (status %d)\n",
                    (int)report.status);
            aim_wfn_destroy(refined);
            aim_wfn_destroy(stretched);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_wfn_destroy(refined);
        aim_wfn_destroy(stretched);
    }

    /* Neutral lithium is a compact high-spin ROHF fixture with closed and singly occupied blocks. */
    {
        const double z_li = 3.0;
        const double xyz_li[3] = {0.0, 0.0, 0.0};
        double e_li = 0.0;
        aim_wfn *li = aim_wfn_from_geometry(ctx, 1, &z_li, xyz_li, 0, 2, &e_li);
        aim_scf_solve_report report = {0};
        aim_wfn *refined = li ? aim_wfn_run_scf(ctx, li, 0, &report) : NULL;
        const int rohf_ok = refined && report.status == AIM_OK && report.converged && report.stationary &&
                            report.n_rotations > 0 && report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                            report.overlap_defect <= 1e-9 && fabs(report.energy_ha - e_li) < 1e-8 &&
                            report.hvp_linearity_error <= 1e-10 && report.hessian_symmetry_error <= 1e-7 &&
                            report.stability_status != AIM_SCF_STABILITY_UNSTABLE;
        aim_scf_solve_report wrong_target_report = {0};
        aim_wfn *wrong_target = li ? aim_wfn_run_scf(ctx, li, 1, &wrong_target_report) : NULL;
        const int target_ok = !wrong_target && wrong_target_report.status == AIM_ERR_ARG;
        if (!rohf_ok || !target_ok) {
            fprintf(stderr, "FAIL: imported high-spin ROHF seed was not stationary (status %d, grad %.3e)\n",
                    (int)report.status, report.orbital_gradient_max);
            aim_wfn_destroy(wrong_target);
            aim_wfn_destroy(refined);
            aim_wfn_destroy(li);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_wfn_destroy(wrong_target);
        aim_wfn_destroy(refined);
        aim_wfn_destroy(li);
    }

    /* Translating the nuclei and orbitals by a shifts the total energy in
     * a uniform field by -Q E.a. Compare H and He+ at the same charge sign
     * conventions; each system has exactly one electron. */
    const double origin[3] = {0.0, 0.0, 0.0};
    const double shift[3] = {1.25, -1.75, 0.5};
    const double field[3] = {0.002, -0.003, 0.004};
    double edot = field[0] * shift[0] + field[1] * shift[1] + field[2] * shift[2];
    for (int charge = 0; charge <= 1; ++charge) {
        double z = charge + 1.0, e0, e1;
        aim_wfn *w0 = aim_wfn_from_geometry_field(ctx, 1, &z, origin, charge, 2, field, &e0);
        aim_wfn *w1 = aim_wfn_from_geometry_field(ctx, 1, &z, shift, charge, 2, field, &e1);
        int ok = w0 && w1 && fabs(e1 - e0 + charge * edot) < 1e-10;
        aim_wfn_destroy(w0);
        aim_wfn_destroy(w1);
        if (!ok) {
            fprintf(stderr, "FAIL: uniform-field translation for charge %d\n", charge);
            aim_ctx_destroy(ctx);
            return 1;
        }
    }

    const double hydrogen = 1.0;
    aim_wfn *odd_auto = aim_wfn_from_geometry(ctx, 1, &hydrogen, origin, 0, 0, NULL);
    aim_wfn *odd_singlet = aim_wfn_from_geometry(ctx, 1, &hydrogen, origin, 0, 1, NULL);
    int spin_ok = odd_auto && !odd_singlet;
    aim_wfn_destroy(odd_auto);
    aim_wfn_destroy(odd_singlet);
    if (!spin_ok) { aim_ctx_destroy(ctx); return 1; }
    const double half_charges[2] = {0.5, 0.5};
    const double x_pair[6] = {-1, 0, 0, 1, 0, 0};
    aim_wfn *fractional = aim_wfn_from_geometry(ctx, 2, half_charges, x_pair, 0, 2, NULL);
    int count_ok = fractional && fabs(aim_wfn_nelec(fractional) - 1.0) < 1e-12;
    aim_wfn_destroy(fractional);
    aim_ctx_destroy(ctx);
    if (!count_ok) { fprintf(stderr, "FAIL: electron count from total nuclear charge\n"); return 1; }
    printf("PASS: Auto mode H2 RHF and its bond critical point\n");
    return 0;
}
