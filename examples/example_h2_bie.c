/*
 * example_h2_bie.c — Minimal C17 Quantum-Chemistry Linkage Example for libaim
 *
 * Demonstrates constructing a Spherical-Harmonic GTO wavefunction in memory,
 * searching for critical points, and integrating zero-flux atomic basins + 3D BIE
 * across native OS threads.
 * Copyright (C) 2026 Eric C. Brown
 */

#include "aim.h"
#include "aim_example_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#ifndef AIM_EXAMPLE_THREAD_COUNT
#define AIM_EXAMPLE_THREAD_COUNT 0
#endif

int main(int argc, char **argv)
{
    if (argc != 1 && (argc != 3 || strcmp(argv[1], "--fixture-wfx") != 0)) {
        fprintf(stderr, "Usage: %s [--fixture-wfx <path>]\n", argv[0]);
        return 2;
    }
    const double R = 2.0;
    const double al = 0.65;
    const double Z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, R};
    const int32_t sh_atom[2] = {0, 1};
    const int32_t sh_l[2]    = {0, 0};
    const int32_t sh_np[2]   = {1, 1};
    const double exps[2]     = {al, al};
    const double cfs[2]      = {1.0, 1.0};
    const double S12 = exp(-0.5 * al * R * R);
    const double c_mo = 1.0 / sqrt(2.0 * (1.0 + S12));
    const double occ[1] = {1.0};
    const double C[2]   = {c_mo, c_mo};

    aim_wfn *wfn = aim_wfn_create_gto(2, Z, xyz, 2, sh_atom, sh_l, sh_np, exps, cfs, 0, 1, 1, occ, C);
    if (argc == 3) {
        int32_t status = wfn ? aim_wfn_write_wfx3(wfn, argv[2]) : AIM_ERR_NOMEM;
        aim_wfn_destroy(wfn);
        return status == AIM_OK ? 0 : 1;
    }

    int32_t thread_count = aim_example_thread_count(AIM_EXAMPLE_THREAD_COUNT);
    if (thread_count < 0) {
        aim_wfn_destroy(wfn);
        return 2;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, thread_count);
    if (!ctx || !wfn) {
        aim_wfn_destroy(wfn);
        if (ctx) aim_ctx_destroy(ctx);
        return 1;
    }

    aim_cp cps[6];
    int32_t nbrc[4] = {0}, euler = 0;
    int32_t ncps = aim_find_critical_points(ctx, wfn, 6, cps, nbrc, &euler);

    aim_atom_result atoms[2] = {0};
    aim_basin_report reports[2] = {0};
    int32_t status_a = aim_integrate_atom_adaptive(ctx, wfn, 0, 1e-7, 1e-6, 0, 1, &atoms[0], &reports[0]);
    int32_t status_b = aim_integrate_atom_adaptive(ctx, wfn, 1, 1e-7, 1e-6, 0, 1, &atoms[1], &reports[1]);
    const double population_residual = atoms[0].N + atoms[1].N - 1.0;
    const double energy_sum = atoms[0].E_BIE + atoms[1].E_BIE;

    /* Independent total for this trial orbital. The Gaussian product theorem
     * puts the cross term at the bond midpoint. The one-electron pair term
     * vanishes, and the two classical nuclei contribute +1/R. */
    const double root_2a = sqrt(2.0 * al);
    const double diagonal = 1.5 * al - 2.0 * root_2a / sqrt(3.14159265358979323846)
                            - erf(root_2a * R) / R;
    const double off_diag = S12 * (0.5 * al * (3.0 - al * R * R)
                                   - 4.0 * erf(0.5 * root_2a * R) / R);
    const double ref_energy = (diagonal + off_diag) / (1.0 + S12) + 1.0 / R;
    const double energy_estimate = reports[0].radial_error_E + reports[0].angular_error_E +
                                   reports[1].radial_error_E + reports[1].angular_error_E;
    int passed = status_a == AIM_OK && status_b == AIM_OK && reports[0].converged && reports[1].converged &&
                 ncps == 3 && nbrc[0] == 2 && nbrc[1] == 1 &&
                 nbrc[2] == 0 && nbrc[3] == 0 && euler == 1 &&
                 fabs(atoms[0].N - 0.5) < 5e-6 && fabs(atoms[1].N - 0.5) < 5e-6 &&
                 fabs(population_residual) < 5e-6 && fabs(energy_sum - ref_energy) < 5e-6;

    printf("AIM %s | H2+ (R = %.2f bohr) | CPs = %d (%d,%d,%d,%d), Euler = %d\n",
           aim_version_string(),
           R, (int)ncps, (int)nbrc[0], (int)nbrc[1], (int)nbrc[2], (int)nbrc[3], (int)euler);
    for (int a = 0; a < 2; ++a) {
        printf("  Atom %d: N = %.6f, q = %+.6f, G = %.6f, L = %+.2e, V_BIE = %.6f, E_BIE = %.6f Ha\n",
               a, atoms[a].N, atoms[a].q, atoms[a].G, atoms[a].L, atoms[a].V_BIE, atoms[a].E_BIE);
    }
    printf("  Unforced closure: sum(N)-N = %+.2e, sum(E_BIE) = %.6f Ha\n", population_residual, energy_sum);
    printf("  Analytic trial-state energy = %.10f Ha, BIE residual = %+.3e Ha\n",
           ref_energy, energy_sum - ref_energy);
    printf("  Summed radial and angular energy estimates = %.3e Ha, closure tolerance = 5e-6 Ha\n", energy_estimate);
    if (!passed) fprintf(stderr, "FAIL: H2+ topology, population or energy closure (basin statuses %d and %d)\n",
                         (int)status_a, (int)status_b);

    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return passed ? 0 : 1;
}
