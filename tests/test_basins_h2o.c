/*
 * test_basins_h2o.c -- Basin integration of H2O (RHF/6-31G*, PySCF): adaptive IQA atoms sum to the SCF energy
 * within their error estimates, the populations hold to 1e-4 e, two thread counts agree bit for bit, and each O-H
 * bond point has bond paths that end on O and on that H.
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ctx *ctx_alt = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT_ALT);

    /* 9d. Polyatomic H2O RHF/6-31G* (PySCF wfn, E_SCF = -76.0091080): the atomic IQA energies cover all of
     * space once. Sum against the SCF energy and the summed error estimates, per atom between two angular
     * levels, populations to 1e-4 e, and the first mesh bit for bit on two thread counts. */
    {
        char path[1024];
        int32_t fmt = 0, rep = 0, st = 0;
        double oerr = 1.0;
        snprintf(path, sizeof(path), "%s/tests/data/h2o_rhf_631gs.wfx", AIM_SOURCE_DIR);
        aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
        aim_atom_result a0_alt, a0, a1[2];
        aim_basin_report r0_alt, r0, r1[2];
        memset(&r0_alt, 0, sizeof(r0_alt));
        memset(&r0, 0, sizeof(r0));
        if (!w ||
            aim_integrate_atom_adaptive(ctx_alt, w, 1, 24, 48, 5e-5, 3e-3, 0, 1, &a0_alt, &r0_alt) != AIM_OK ||
            aim_integrate_atom_adaptive(ctx, w, 1, 24, 48, 5e-5, 3e-3, 0, 1, &a0, &r0) != AIM_OK ||
            aim_integrate_atom_adaptive(ctx, w, 0, 24, 48, 5e-5, 3e-3, 400000, 1, &a1[0], &r1[0]) != AIM_OK ||
            aim_integrate_atom_adaptive(ctx, w, 1, 24, 48, 5e-5, 3e-3, 400000, 1, &a1[1], &r1[1]) != AIM_OK) {
            fprintf(stderr, "FAIL: H2O basin integration (%s)\n", path);
            return 1;
        }
        if (memcmp(&a0_alt, &a0, sizeof(a0)) != 0 || memcmp(&r0_alt, &r0, sizeof(r0)) != 0) {
            fprintf(stderr, "FAIL: H2O adaptive basin differs between %d and %d threads\n", AIM_TEST_THREAD_COUNT_ALT,
                    AIM_TEST_THREAD_COUNT);
            return 1;
        }
        double sum_N = a1[0].N + 2.0 * a1[1].N, sum_E = a1[0].E_IQA + 2.0 * a1[1].E_IQA;
        aim_energy_breakdown molecular;
        if (aim_recompute_total_energy(ctx, w, NULL, &molecular) != AIM_OK) {
            fprintf(stderr, "FAIL: could not contract the molecular RHF Hamiltonian\n");
            aim_wfn_destroy(w);
            aim_ctx_destroy(ctx_alt);
            aim_ctx_destroy(ctx);
            return 1;
        }
        const double native_energy = -76.0091080;
        const double d_molecular = molecular.e_total - native_energy;
        const double d_regional = sum_E - molecular.e_total;
        const double d_native = sum_E - native_energy;
        double est_E = r1[0].angular_error_E + r1[0].radial_error_E +
                       2.0 * (r1[1].angular_error_E + r1[1].radial_error_E);
        printf("H2O IQA: N(O)=%.6f N(H)=%.6f sumN-10=%.1e E(O)=%.6f E(H)=%.6f dE=%.2e estimate=%.2e\n", a1[0].N,
               a1[1].N, sum_N - 10.0, a1[0].E_IQA, a1[1].E_IQA, d_native, est_E);
        printf("H2O RHF energy (Ha): native=%.10f molecular_AIM=%.10f regional_AIM=%.10f\n"
               "  molecular-native=%+.3e regional-molecular=%+.3e regional-native=%+.3e\n",
               native_energy, molecular.e_total, sum_E, d_molecular, d_regional, d_native);
        if (!r1[0].converged || !r1[1].converged || fabs(sum_N - 10.0) > 1e-4 || fabs(a1[0].N - 9.165775) > 1e-4 ||
            fabs(a1[1].N - 0.417113) > 1e-4 || !isfinite(d_molecular) || fabs(d_molecular) > 1e-6 ||
            !isfinite(d_regional) || fabs(d_regional) > 3e-3 || fabs(d_regional) > est_E || fabs(d_native) > 3e-3 ||
            fabs(a1[1].E_IQA - a0.E_IQA) > r0.angular_error_E + r1[1].angular_error_E) {
            fprintf(stderr, "FAIL: H2O adaptive IQA gates\n");
            return 1;
        }
        /* both bond paths from an O-H bond point must terminate: one on O, one on that H,
         * whose density maximum lies 0.06 bohr off the nucleus */
        aim_cp cps[16];
        int32_t counts[4] = {0}, euler = 0;
        int32_t ncp = aim_find_critical_points(ctx, w, 16, cps, counts, &euler);
        int n_bcp = 0;
        for (int32_t k = 0; k < ncp; ++k) {
            if (cps[k].type != AIM_CP_BOND) continue;
            static double bond_pts[3 * 600];
            int32_t t_plus = -1, t_minus = -1;
            int32_t n1 = aim_trace_bond_path(w, cps[k].xyz, 1, 0.01, 600, bond_pts, &t_plus);
            int32_t n2 = aim_trace_bond_path(w, cps[k].xyz, -1, 0.01, 600, bond_pts, &t_minus);
            if (n1 >= 600 || n2 >= 600 || t_plus < 0 || t_minus < 0 || t_plus == t_minus ||
                t_plus * t_minus != 0) {
                fprintf(stderr, "FAIL: H2O bond path n=%d,%d termini=%d,%d\n", n1, n2, t_plus, t_minus);
                return 1;
            }
            ++n_bcp;
        }
        if (n_bcp != 2) {
            fprintf(stderr, "FAIL: H2O found %d bond points\n", n_bcp);
            return 1;
        }
        aim_wfn_destroy(w);
    }

    aim_ctx_destroy(ctx_alt);
    aim_ctx_destroy(ctx);
    printf("PASS: H2O adaptive IQA and bond paths\n");
    return 0;
}
