/*
 * test_iso_only.c — The library as strict ISO C17 (CONVENTIONS.md Section 1.6, CMake option AIM_ISO_ONLY)
 *
 * Built only in the ISO-only configuration, where the library and the hosted copy are compiled with AIM_DISABLE_POSIX
 * against stub headers that refuse every POSIX header. It checks what the switches promise and that the library still
 * does its work:
 *   - a request for OS threads, OpenMP or Grand Central Dispatch gives a serial context with one worker, and the
 *     caller's own executor (AIM_EXEC_CUSTOM) stays available and is used;
 *   - the loaders of a provider or a plugin from a shared object refuse with AIM_ERR_IO and leave nothing behind;
 *   - the library does not claim OpenMP, and uses the internal linear algebra;
 *   - a molecule goes from geometry to a self-consistent field, its critical points and its basin populations, with the
 *     numbers that the full build gives (H2: two attractors and a bond critical point, the electrons in the basins).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#ifndef AIM_ISO_ONLY_BUILD
#  error "test_iso_only.c is built only in the ISO-only configuration (AIM_ISO_ONLY)"
#endif

static int failures;

#define CHECK(cond, msg)                                         \
    do {                                                         \
        if (!(cond)) {                                           \
            fprintf(stderr, "FAIL: %s (line %d)\n", msg, __LINE__); \
            ++failures;                                          \
        }                                                        \
    } while (0)

/* An executor of the caller's: the two halves of the items, one after the other, as workers 0 and 1. It counts its calls. */
static void two_halves(aim_int n_items, int32_t n_threads, aim_range_fn body, void *arg, void *user_pool)
{
    (void)n_threads;
    ++*(int *)user_pool;
    const aim_int half = n_items / 2;
    if (half > 0) body(0, half, 0, arg);
    body(half, n_items, 1, arg);
}

static void serial_request(int32_t backend, int32_t n_threads, const char *name)
{
    aim_ctx *ctx = aim_ctx_create(backend, n_threads);
    char msg[96];
    (void)snprintf(msg, sizeof(msg), "a %s context is created", name);
    CHECK(ctx != NULL, msg);
    if (!ctx) return;
    (void)snprintf(msg, sizeof(msg), "a request for %s gives a serial context", name);
    CHECK(aim_ctx_backend(ctx) == AIM_EXEC_SERIAL, msg);
    (void)snprintf(msg, sizeof(msg), "a request for %s gives one worker", name);
    CHECK(aim_ctx_num_threads(ctx) == 1, msg);
    aim_ctx_destroy(ctx);
}

int main(void)
{
    /* ---- what the build reports ---- */
    CHECK(aim_has_openmp() == 0, "the ISO-only library does not claim OpenMP");
    CHECK(aim_linalg_tier() == AIM_LINALG_INTERNAL, "the ISO-only library uses the internal linear algebra");
    CHECK(aim_available_cpus() >= 1, "the processor count is at least one when the system is not asked");
    CHECK(strcmp(aim_version_string(), AIM_VERSION_STRING) == 0, "the library and the header agree on the version");

    /* ---- the thread backends are gone, the caller's executor is not ---- */
    serial_request(AIM_EXEC_OSTHREAD, 4, "OS threads");
    serial_request(AIM_EXEC_OPENMP, 4, "OpenMP");
    serial_request(AIM_EXEC_GCD, 4, "Grand Central Dispatch");
    serial_request(AIM_EXEC_SERIAL, 8, "a serial backend with eight workers");

    /* ---- the loaders of shared objects refuse, and leave nothing to release ---- */
    {
        aim_ints_provider provider;
        int32_t status = AIM_OK;
        memset(&provider, 0xA5, sizeof(provider));
        aim_ints_provider_dso *dso = aim_ints_provider_load("aim_iso_only_probe_provider.so", NULL, &provider, &status);
        CHECK(dso == NULL, "no integral provider is loaded from a shared object");
        CHECK(status == AIM_ERR_IO, "the integral provider loader says AIM_ERR_IO");
        aim_ints_provider_unload(dso);
        aim_sector_plugin plugin;
        memset(&plugin, 0xA5, sizeof(plugin));
        status = AIM_OK;
        aim_plugin_dso *pdso = aim_plugin_load_dso("aim_iso_only_probe_plugin.so", NULL, &plugin, &status);
        CHECK(pdso == NULL, "no sector plugin is loaded from a shared object");
        CHECK(status == AIM_ERR_IO, "the sector plugin loader says AIM_ERR_IO");
    }

    /* ---- a molecule, from its geometry to its basin populations ---- */
    {
        const double z[2] = {1.0, 1.0};
        const double xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 4);
        CHECK(ctx != NULL, "a context is created");
        double scf_energy = 0.0;
        aim_wfn *wfn = ctx ? aim_wfn_from_geometry(ctx, 2, z, xyz, 0, 1, &scf_energy) : NULL;
        CHECK(wfn != NULL, "the self-consistent field of H2 runs from the geometry");
        if (wfn) {
            CHECK(fabs(aim_wfn_nelec(wfn) - 2.0) < 1e-12, "H2 has two electrons");
            CHECK(scf_energy < -1.0 && scf_energy > -1.2, "the H2 energy is that of a minimal-basis hydrogen molecule");

            /* the same points, with the caller's executor in two halves, give the same bits */
            enum { N_PTS = 64 };
            double pts[3 * N_PTS], rho_a[N_PTS], rho_b[N_PTS];
            for (int i = 0; i < N_PTS; ++i) {
                pts[3 * i] = 0.05 * (double)(i % 7) - 0.15;
                pts[3 * i + 1] = 0.04 * (double)(i % 5) - 0.08;
                pts[3 * i + 2] = -2.0 + 4.0 * (double)i / (double)(N_PTS - 1);
            }
            int calls = 0;
            aim_ctx *custom = aim_ctx_create(AIM_EXEC_CUSTOM, 2);
            CHECK(custom != NULL && aim_ctx_set_custom_executor(custom, two_halves, &calls) == AIM_OK,
                  "a context with the caller's executor is made");
            if (custom && ctx) {
                CHECK(aim_ctx_backend(custom) == AIM_EXEC_CUSTOM && aim_ctx_num_threads(custom) == 2,
                      "the caller's executor is kept with its two workers");
                int32_t rc_a = aim_eval_density_batch(ctx, wfn, N_PTS, pts, 0, 0, rho_a, NULL, NULL, NULL, NULL, NULL);
                int32_t rc_b = aim_eval_density_batch(custom, wfn, N_PTS, pts, 0, 0, rho_b, NULL, NULL, NULL, NULL, NULL);
                CHECK(rc_a == AIM_OK && rc_b == AIM_OK, "the density is evaluated at the points by both contexts");
                CHECK(calls > 0, "the caller's executor ran the work");
                CHECK(memcmp(rho_a, rho_b, sizeof(rho_a)) == 0, "the serial and the two-executor densities are the same bits");
                CHECK(rho_a[N_PTS / 2] > 0.0, "the density is positive along the bond axis");
            }
            aim_ctx_destroy(custom);

            /* topology and basins */
            aim_cp cps[64];
            aim_cp_search_options opt;
            aim_cp_search_report rep;
            memset(&opt, 0, sizeof(opt));
            memset(&rep, 0, sizeof(rep));
            opt.rho_floor = 1e-6;
            opt.box_margin = 5.0;
            int32_t rc = aim_search_critical_points(ctx, wfn, &opt, 64, cps, &rep);
            CHECK(rc == AIM_OK, "the critical-point search of H2 ends with AIM_OK");
            CHECK(rep.counts_nbrc[0] == 2 && rep.counts_nbrc[1] == 1 && rep.counts_nbrc[2] == 0 && rep.counts_nbrc[3] == 0,
                  "H2 has two nuclear attractors and one bond critical point");
            CHECK(rep.euler == 1, "the Poincare-Hopf sum of H2 is 1");

            aim_atom_result atoms[8];
            aim_basin_report reports[8];
            aim_density_basins_report brep;
            memset(atoms, 0, sizeof(atoms));
            memset(reports, 0, sizeof(reports));
            memset(&brep, 0, sizeof(brep));
            rc = aim_integrate_density_basins(ctx, wfn, &opt, 5e-3, 0, 8, atoms, reports, &brep);
            CHECK(rc == AIM_OK, "the basin integration of H2 ends with AIM_OK");
            CHECK(brep.n_basins == 2 && brep.n_unconverged_basins == 0, "H2 has two converged basins");
            CHECK(fabs(brep.sum_N - 2.0) < 5e-3, "the two basins hold the two electrons");
            if (brep.n_basins == 2) CHECK(fabs(atoms[0].N - atoms[1].N) < 5e-3, "the two hydrogen basins are equal");
        }
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
    }

    if (failures) {
        fprintf(stderr, "%d check(s) failed\n", failures);
        return 1;
    }
    printf("PASS: the ISO-only library has no thread backend and no loader, keeps the caller's executor, and computes H2 topology and basins.\n");
    return 0;
}
