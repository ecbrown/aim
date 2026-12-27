/*
 * test_params.c — Unified Parameter Registry, Bounds Validation, Runtime Context
 *                 Overrides, Subsystem Wiring, and HDF5 Persistence Tests
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_skip.h"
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

/* The four subsystem jobs have no result dependency. Run them on separate serial contexts under one bounded outer
 * OpenMP pool; BLAS stays serial. Without OpenMP, the loop below is the original serial execution order. */
enum {
    SUBSYSTEM_ETO_DYNAMIC = 0,
    SUBSYSTEM_ETO_HEAP_FALLBACK,
    SUBSYSTEM_FCI,
    SUBSYSTEM_ION_PRECISION,
    SUBSYSTEM_JOB_COUNT
};

#define SUBSYSTEM_RESET_PARAM_COUNT 9

typedef struct subsystem_results {
    int32_t status[SUBSYSTEM_JOB_COUNT];
    aim_eto_dm_result eto_dynamic;
    aim_eto_dm_result eto_heap_fallback;
    aim_fci_result fci;
    aim_ion_precision_report ion;
} subsystem_results;

static const char *const k_subsystem_reset_params[SUBSYSTEM_RESET_PARAM_COUNT] = {
    "eto.n_xi", "eto.n_eta", "eto.m_max", "quad.tol", "eto.zeta_scale",
    "fci.n_roots", "ion.nr_grid", "quad.max_radial_panels", "ion.ias_tol"
};

static int32_t set_dynamic_eto_overrides(aim_ctx *ctx)
{
    int32_t rc = aim_ctx_set_param_i64(ctx, "eto.n_xi", 4);
    if (rc == AIM_OK) rc = aim_ctx_set_param_i64(ctx, "eto.n_eta", 2);
    if (rc == AIM_OK) rc = aim_ctx_set_param_i64(ctx, "eto.m_max", 3);
    if (rc == AIM_OK) rc = aim_ctx_set_param_f64(ctx, "quad.tol", 1e-7);
    if (rc == AIM_OK) rc = aim_ctx_set_param_f64(ctx, "eto.zeta_scale", 1.2);
    return rc;
}

static int32_t set_heap_fallback_eto_overrides(aim_ctx *ctx)
{
    int32_t rc = aim_ctx_set_param_i64(ctx, "eto.n_xi", 11);
    if (rc == AIM_OK) rc = aim_ctx_set_param_i64(ctx, "eto.n_eta", 6);
    if (rc == AIM_OK) rc = aim_ctx_set_param_i64(ctx, "eto.m_max", 0);
    if (rc == AIM_OK) rc = aim_ctx_set_param_f64(ctx, "quad.tol", 1e-7);
    return rc;
}

static int32_t set_ion_precision_overrides(aim_ctx *ctx)
{
    int32_t rc = aim_ctx_set_param_i64(ctx, "ion.nr_grid", 26);
    if (rc == AIM_OK) rc = aim_ctx_set_param_f64(ctx, "quad.tol", 1e-8);
    if (rc == AIM_OK) rc = aim_ctx_set_param_i64(ctx, "quad.max_radial_panels", 128);
    if (rc == AIM_OK) rc = aim_ctx_set_param_f64(ctx, "ion.ias_tol", 1e-8);
    return rc;
}

static int subsystem_params_match_defaults(aim_ctx *ctx, char defaults[SUBSYSTEM_RESET_PARAM_COUNT][128])
{
    for (int32_t i = 0; i < SUBSYSTEM_RESET_PARAM_COUNT; ++i) {
        char current[128];
        int32_t index = aim_param_find(k_subsystem_reset_params[i]);
        if (index < 0 || aim_ctx_param_is_set(ctx, index) != 0 ||
            aim_ctx_get_param_str(ctx, k_subsystem_reset_params[i], current, (int32_t)sizeof(current)) != AIM_OK ||
            strcmp(current, defaults[i]) != 0) {
            fprintf(stderr, "FAIL: subsystem reset restores %s to its fresh-context value\n",
                    k_subsystem_reset_params[i]);
            return 0;
        }
    }
    return 1;
}

/* Retain coverage of the reset sequence formerly surrounding the subsystem calculations. The expensive calculations now
 * have private contexts, so this serial check verifies that each previous parameter group clears before the next one. */
static int test_subsystem_parameter_resets(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!expect(ctx != NULL, "create subsystem reset context")) return 0;

    char defaults[SUBSYSTEM_RESET_PARAM_COUNT][128];
    int okay = 1;
    for (int32_t i = 0; i < SUBSYSTEM_RESET_PARAM_COUNT; ++i) {
        int32_t index = aim_param_find(k_subsystem_reset_params[i]);
        if (index < 0 || aim_ctx_param_is_set(ctx, index) != 0 ||
            aim_ctx_get_param_str(ctx, k_subsystem_reset_params[i], defaults[i], (int32_t)sizeof(defaults[i])) != AIM_OK) {
            fprintf(stderr, "FAIL: capture fresh subsystem parameter %s\n", k_subsystem_reset_params[i]);
            okay = 0;
            goto done;
        }
    }

    if (!expect(set_dynamic_eto_overrides(ctx) == AIM_OK, "configure dynamic ETO parameters including |m|=3") ||
        !expect(aim_ctx_reset_params(ctx) == AIM_OK, "reset after dynamic ETO parameters") ||
        !subsystem_params_match_defaults(ctx, defaults)) {
        okay = 0;
        goto done;
    }
    if (!expect(set_heap_fallback_eto_overrides(ctx) == AIM_OK,
                "configure heap-fallback ETO parameters (sb n2d=132 > 128)") ||
        !expect(aim_ctx_reset_params(ctx) == AIM_OK, "reset after heap-fallback ETO parameters") ||
        !subsystem_params_match_defaults(ctx, defaults)) {
        okay = 0;
        goto done;
    }
    if (!expect(aim_ctx_set_param_i64(ctx, "fci.n_roots", 2) == AIM_OK, "set fci.n_roots=2") ||
        !expect(aim_ctx_reset_params(ctx) == AIM_OK, "reset after FCI parameters") ||
        !subsystem_params_match_defaults(ctx, defaults)) {
        okay = 0;
        goto done;
    }
    if (!expect(set_ion_precision_overrides(ctx) == AIM_OK, "configure ion.* and quad.* overrides") ||
        !expect(aim_ctx_reset_params(ctx) == AIM_OK, "reset after ion precision parameters") ||
        !subsystem_params_match_defaults(ctx, defaults)) {
        okay = 0;
    }

done:
    aim_ctx_destroy(ctx);
    return okay;
}

static void run_subsystem_job(int32_t job, subsystem_results *results)
{
    if (job < 0 || job >= SUBSYSTEM_JOB_COUNT) return;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    results->status[job] = ctx ? AIM_OK : AIM_ERR_NOMEM;
    if (!ctx) return;

    if (job == SUBSYSTEM_ETO_DYNAMIC) {
        aim_eto_dm_config config;
        aim_eto_dm_config_default(&config);
        config.R_bohr = 2.0;
        config.Z_A = 1.0;
        config.Z_B = 0.0;
        config.c_au = 1e8;
        config.clamped_bo = 1;
        results->status[job] = set_dynamic_eto_overrides(ctx);
        if (results->status[job] == AIM_OK)
            results->status[job] = aim_run_eto_dirac_maxwell(ctx, &config, &results->eto_dynamic);
    } else if (job == SUBSYSTEM_ETO_HEAP_FALLBACK) {
        aim_eto_dm_config config;
        aim_eto_dm_config_default(&config);
        config.R_bohr = 2.0;
        config.Z_A = 1.0;
        config.Z_B = 0.0;
        config.c_au = 1e8;
        config.clamped_bo = 1;
        results->status[job] = set_heap_fallback_eto_overrides(ctx);
        if (results->status[job] == AIM_OK)
            results->status[job] = aim_run_eto_dirac_maxwell(ctx, &config, &results->eto_heap_fallback);
    } else if (job == SUBSYSTEM_FCI) {
        const double z_h2[2] = {1.0, 1.0};
        const double m_h2[2] = {AIM_M_PROTON_AU, AIM_M_PROTON_AU};
        const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
        results->status[job] = aim_ctx_set_param_i64(ctx, "fci.n_roots", 2);
        if (results->status[job] == AIM_OK)
            results->status[job] = aim_run_fci(ctx, 2, z_h2, m_h2, xyz_h2, NULL, &results->fci);
    } else if (job == SUBSYSTEM_ION_PRECISION) {
        aim_ion_precision_config config;
        aim_ion_precision_config_default(&config, 1);
        config.n_quad_bethe = 4;
        config.n_j1_cusp = 4;
        results->status[job] = set_ion_precision_overrides(ctx);
        if (results->status[job] == AIM_OK)
            results->status[job] = aim_eval_ion_precision_benchmark(ctx, &config, &results->ion);
    } else {
        results->status[job] = AIM_ERR_ARG;
    }
    aim_ctx_destroy(ctx);
}

static int test_subsystems(void)
{
    if (!aim_test_serial_openblas()) return 1;
    if (!test_subsystem_parameter_resets()) return 1;

    subsystem_results results;
    memset(&results, 0, sizeof(results));
    int32_t workers = AIM_TEST_THREAD_COUNT;
    if (workers > SUBSYSTEM_JOB_COUNT) workers = SUBSYSTEM_JOB_COUNT;
    int32_t job = 0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(workers)
#else
    (void)workers;
#endif
    for (job = 0; job < SUBSYSTEM_JOB_COUNT; ++job) run_subsystem_job(job, &results);

    int rc = 1;
    if (!expect(results.status[SUBSYSTEM_ETO_DYNAMIC] == AIM_OK &&
                isfinite(results.eto_dynamic.E_total_ha) &&
                fabs(results.eto_dynamic.E_total_ha - (-0.5)) < 5e-2,
                "ETO H-atom with overridden n_xi=4, n_eta=2, m_max=3, quad.tol=1e-7")) goto done;
    if (!expect(results.status[SUBSYSTEM_ETO_HEAP_FALLBACK] == AIM_OK &&
                isfinite(results.eto_heap_fallback.E_total_ha) &&
                fabs(results.eto_heap_fallback.E_total_ha - (-0.5)) < 2e-2,
                "ETO H-atom heap fallback n_xi=11, n_eta=6, m_max=0")) goto done;
    if (!expect(results.status[SUBSYSTEM_FCI] == AIM_OK && results.fci.n_roots == 2 &&
                results.fci.roots_cap >= 2 && results.fci.energies_ha != NULL &&
                isfinite(results.fci.energies_ha[1]) && results.fci.energies_ha[1] > results.fci.energies_ha[0],
                "aim_run_fci with cfg==NULL obeys fci.n_roots and allocates roots cleanly")) goto done;
    if (!expect(results.status[SUBSYSTEM_ION_PRECISION] == AIM_OK &&
                isfinite(results.ion.levels[0].energy_nr_au) &&
                isfinite(results.ion.ias_max_flux_residual) &&
                fabs(results.ion.levels[0].electron_norm_sum - 1.0) < 1e-6,
                "ion precision HD+ runs cleanly with ctx ion.* overrides")) goto done;
    rc = 0;
    printf("test_params subsystems: PASS\n");

done:
    aim_fci_result_free(&results.fci);
    return rc;
}

int main(int argc, char **argv)
{
    if (argc > 1 && strcmp(argv[1], "subsystems") == 0) return test_subsystems();
    if (argc > 1) {
        fprintf(stderr, "usage: test_params [subsystems]\n");
        return 2;
    }
    static const char *const k_domains[19] = {
        "exec", "ints", "cp", "mad", "df", "basin", "ias", "diag",
        "obs", "quad", "grid", "scene", "crystal", "verify", "fci", "eto", "ion", "sym", "jet"
    };
    int seen_domain[19] = {0};

    /* 1. Verify full 112-parameter registry metadata, uniqueness, and lookup */
    int32_t np = aim_param_count();
    if (!expect(np == 113, "registry exposes all 113 documented parameters")) return 1;

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(ctx != NULL, "create context")) return 1;

    for (int32_t i = 0; i < np; ++i) {
        aim_param_spec si;
        char val_buf[128];
        if (!expect(aim_param_get_spec(i, &si) == AIM_OK, "get parameter spec") ||
            !expect(si.key && si.key[0] != '\0', "non-empty key") ||
            !expect(si.cli_flag && si.cli_flag[0] == '-' && si.cli_flag[1] == '-', "CLI --flag") ||
            !expect(si.domain && si.domain[0] != '\0', "non-empty domain") ||
            !expect(si.default_str && si.default_str[0] != '\0', "non-empty default_str") ||
            !expect(si.units && si.units[0] != '\0', "non-empty units") ||
            !expect(si.summary && si.summary[0] != '\0', "non-empty summary") ||
            !expect(si.advice && si.advice[0] != '\0', "non-empty advice") ||
            !expect(aim_param_find(si.key) == i, "lookup by dotted key") ||
            !expect(aim_param_find(si.cli_flag) == i, "lookup by CLI flag") ||
            !expect(aim_ctx_param_is_set(ctx, i) == 0, "fresh context marks param unset") ||
            !expect(aim_ctx_get_param_str(ctx, si.key, val_buf, (int32_t)sizeof(val_buf)) == AIM_OK,
                    "format default parameter string")) {
            aim_ctx_destroy(ctx);
            return 1;
        }
        int matched = 0;
        for (int d = 0; d < 19; ++d) {
            if (strcmp(si.domain, k_domains[d]) == 0) {
                seen_domain[d] += 1;
                matched = 1;
                break;
            }
        }
        if (!expect(matched, "parameter belongs to known domain")) {
            aim_ctx_destroy(ctx);
            return 1;
        }
        for (int32_t j = i + 1; j < np; ++j) {
            aim_param_spec sj;
            if (aim_param_get_spec(j, &sj) != AIM_OK ||
                strcmp(si.key, sj.key) == 0 ||
                strcmp(si.cli_flag, sj.cli_flag) == 0) {
                fprintf(stderr, "FAIL: duplicate key or CLI flag at indices %d / %d\n", (int)i, (int)j);
                aim_ctx_destroy(ctx);
                return 1;
            }
        }
    }
    for (int d = 0; d < 19; ++d) {
        if (!expect(seen_domain[d] > 0, "each parameter domain has >=1 entry")) {
            aim_ctx_destroy(ctx);
            return 1;
        }
    }

    /* 2. Strict physical bounds, types, ZERO_AUTO, case-insensitive bool/enum, & rejections */
    char err[256];
    if (!expect(aim_param_find("nonexistent.param") < 0, "unknown key lookup returns <0") ||
        !expect(aim_ctx_set_param_i64(ctx, "basin.max_radial_panels", -1) == AIM_ERR_RANGE,
                "reject negative integer count") ||
        !expect(aim_ctx_set_param_i64(ctx, "basin.max_radial_panels", 3) == AIM_ERR_RANGE,
                "reject below-min panel count") ||
        !expect(aim_ctx_set_param_str(ctx, "basin.max_radial_panels", "3.5", err, (int32_t)sizeof(err)) == AIM_ERR_ARG,
                "reject non-integer string on integer parameter") ||
        !expect(aim_ctx_set_param_i64(ctx, "basin.max_radial_panels", 4) == AIM_OK,
                "accept in-bounds panel count") ||
        !expect(aim_ctx_set_param_f64(ctx, "quad.tol", 1e-14) == AIM_ERR_RANGE &&
                aim_ctx_set_param_f64(ctx, "quad.tol", 0.1) == AIM_ERR_RANGE &&
                aim_ctx_set_param_f64(ctx, "quad.tol", 1e-6) == AIM_OK &&
                aim_ctx_set_param_i64(ctx, "quad.max_radial_panels", 7) == AIM_ERR_RANGE &&
                aim_ctx_set_param_i64(ctx, "quad.max_radial_panels", 256) == AIM_OK &&
                aim_ctx_set_param_i64(ctx, "quad.max_lebedev", 13) == AIM_ERR_RANGE &&
                aim_ctx_set_param_i64(ctx, "quad.max_lebedev", 5811) == AIM_ERR_RANGE &&
                aim_ctx_set_param_i64(ctx, "quad.max_lebedev", 1454) == AIM_OK,
                "enforce quad.tol, quad.max_radial_panels, and quad.max_lebedev bounds") ||
        !expect(aim_ctx_set_param_i64(ctx, "eto.n_xi", 1) == AIM_ERR_RANGE &&
                aim_ctx_set_param_i64(ctx, "eto.n_xi", 65) == AIM_ERR_RANGE &&
                aim_ctx_set_param_i64(ctx, "eto.n_xi", 2) == AIM_OK &&
                aim_ctx_set_param_i64(ctx, "eto.n_xi", 64) == AIM_OK,
                "enforce eto.n_xi bounds [2,64]") ||
        !expect(aim_ctx_set_param_i64(ctx, "ion.nr_grid", 23) == AIM_ERR_RANGE &&
                aim_ctx_set_param_i64(ctx, "ion.nr_grid", 65) == AIM_ERR_RANGE &&
                aim_ctx_set_param_i64(ctx, "ion.nr_grid", 24) == AIM_OK &&
                aim_ctx_set_param_i64(ctx, "ion.nr_grid", 64) == AIM_OK,
                "enforce ion.nr_grid bounds [24,64]") ||
        !expect(aim_ctx_set_param_i64(ctx, "jet.max_order", 1) == AIM_ERR_RANGE &&
                aim_ctx_set_param_i64(ctx, "jet.max_order", 65) == AIM_ERR_RANGE &&
                aim_ctx_set_param_i64(ctx, "jet.max_order", 2) == AIM_OK &&
                aim_ctx_set_param_i64(ctx, "jet.max_order", 6) == AIM_OK &&
                aim_ctx_set_param_i64(ctx, "jet.max_order", 64) == AIM_OK,
                "enforce jet.max_order bounds [2,64]") ||
        !expect(aim_ctx_set_param_f64(ctx, "basin.population_tolerance", -1e-4) == AIM_ERR_RANGE &&
                aim_ctx_set_param_f64(ctx, "basin.population_tolerance", 0.0) == AIM_ERR_RANGE &&
                aim_ctx_set_param_f64(ctx, "basin.population_tolerance", NAN) == AIM_ERR_ARG &&
                aim_ctx_set_param_f64(ctx, "basin.population_tolerance", INFINITY) == AIM_ERR_ARG &&
                aim_ctx_set_param_f64(ctx, "basin.population_tolerance", 1e-4) == AIM_OK,
                "enforce finite positive real bounds on basin.population_tolerance") ||
        !expect(aim_ctx_set_param_f64(ctx, "ias.r_ball", 0.1) == AIM_ERR_RANGE &&
                aim_ctx_set_param_f64(ctx, "ias.r_ball", 0.0) == AIM_OK &&
                aim_ctx_set_param_f64(ctx, "ias.r_ball", 0.5) == AIM_OK,
                "enforce ZERO_AUTO behavior on ias.r_ball") ||
        !expect(aim_ctx_set_param_f64(ctx, "eto.zeta_scale", 0.01) == AIM_ERR_RANGE &&
                aim_ctx_set_param_f64(ctx, "eto.zeta_scale", 0.0) == AIM_OK &&
                aim_ctx_set_param_f64(ctx, "eto.zeta_scale", 1.5) == AIM_OK,
                "enforce ZERO_AUTO behavior on eto.zeta_scale") ||
        !expect(aim_ctx_set_param_str(ctx, "basin.max_seconds", "off", err, (int32_t)sizeof(err)) == AIM_OK &&
                aim_ctx_param_is_set(ctx, aim_param_find("basin.max_seconds")) != 0 &&
                aim_ctx_set_param_str(ctx, "basin.bie_auto_seconds", "None", err, (int32_t)sizeof(err)) == AIM_OK &&
                aim_ctx_set_param_str(ctx, "basin.max_seconds", "5", err, (int32_t)sizeof(err)) == AIM_OK &&
                aim_ctx_set_param_str(ctx, "basin.max_seconds", "soon", err, (int32_t)sizeof(err)) == AIM_ERR_ARG &&
                aim_ctx_set_param_str(ctx, "basin.max_seconds", "-1", err, (int32_t)sizeof(err)) == AIM_ERR_RANGE &&
                aim_ctx_set_param_str(ctx, "basin.energy_tol", "off", err, (int32_t)sizeof(err)) == AIM_ERR_ARG,
                "off means 0 on the BIE budgets and only there") ||
        !expect(aim_ctx_set_param_str(ctx, "basin.c1_symmetry", "TRUE", err, (int32_t)sizeof(err)) == AIM_OK &&
                aim_ctx_set_param_str(ctx, "basin.c1_symmetry", "off", err, (int32_t)sizeof(err)) == AIM_OK &&
                aim_ctx_set_param_str(ctx, "basin.c1_symmetry", "maybe", err, (int32_t)sizeof(err)) == AIM_ERR_ARG,
                "bool parsing case-insensitive & rejects garbage") ||
        !expect(aim_ctx_set_param_str(ctx, "--df", "Polish", err, (int32_t)sizeof(err)) == AIM_OK &&
                aim_ctx_df_mode(ctx) == AIM_DF_MODE_POLISH &&
                aim_ctx_set_param_str(ctx, "--df", "INVALID", err, (int32_t)sizeof(err)) == AIM_ERR_ARG,
                "enum parsing case-insensitive & rejects unknown token")) {
        aim_ctx_destroy(ctx);
        return 1;
    }

    /* 3. Runtime context field sync and full reset */
    if (!expect(aim_ctx_set_param_i64(ctx, "exec.threads", 2) == AIM_OK &&
                aim_ctx_num_threads(ctx) == 2 &&
                aim_ctx_set_param_str(ctx, "df.mode", "only", err, (int32_t)sizeof(err)) == AIM_OK &&
                aim_ctx_df_mode(ctx) == AIM_DF_MODE_ONLY,
                "sync exec.threads and df.mode onto context") ||
        !expect(aim_ctx_reset_params(ctx) == AIM_OK &&
                aim_ctx_df_mode(ctx) == AIM_DF_MODE_EXACT &&
                aim_ctx_param_is_set(ctx, aim_param_find("df.mode")) == 0 &&
                aim_ctx_param_is_set(ctx, aim_param_find("eto.n_xi")) == 0,
                "reset clears explicit flags and restores exact default mode")) {
        aim_ctx_destroy(ctx);
        return 1;
    }

    /* 5. HDF5 /aim/parameters round-trip and explicit CLI override precedence */
    if (aim_has_hdf5()) {
        const char *h5_path = "test_params_rt.aimh5";
        remove(h5_path);

        const double z_h2[2] = {1.0, 1.0};
        const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
        double e_scf = 0.0;
        aim_wfn *wfn = aim_wfn_from_geometry(ctx, 2, z_h2, xyz_h2, 0, 0, &e_scf);
        if (!expect(wfn != NULL, "build H2 SCF wavefunction")) {
            aim_ctx_destroy(ctx);
            return 1;
        }
        if (!expect(aim_h5_project_create(h5_path, "test_params") == AIM_OK &&
                    aim_h5_add_wfn_molecule(h5_path, "h2", wfn, "H2") == AIM_OK,
                    "create project HDF5 container")) {
            aim_wfn_destroy(wfn);
            remove(h5_path);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_wfn_destroy(wfn);

        aim_h5_project_options popt;
        memset(&popt, 0, sizeof(popt));
        popt.compute_bie = AIM_H5_BIE_OFF;
        popt.populate_integrals = 0;
        popt.graph_only = 1;

        aim_ctx *ctx1 = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        int32_t ncps = 0, nat = 0;
        if (!expect(ctx1 != NULL &&
                    aim_ctx_set_param_f64(ctx1, "basin.scale_factor", 0.7) == AIM_OK &&
                    aim_ctx_set_param_i64(ctx1, "fci.n_roots", 2) == AIM_OK &&
                    aim_h5_run_project_ext(ctx1, h5_path, &popt, &ncps, &nat) == AIM_OK,
                    "run project saving explicit /aim/parameters")) {
            aim_ctx_destroy(ctx1);
            remove(h5_path);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_ctx_destroy(ctx1);

        aim_ctx *ctx2 = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        double scale_rt = 0.0;
        int64_t roots_rt = 0;
        if (!expect(ctx2 != NULL &&
                    aim_h5_run_project_ext(ctx2, h5_path, &popt, &ncps, &nat) == AIM_OK &&
                    aim_ctx_get_param_f64(ctx2, "basin.scale_factor", &scale_rt) == AIM_OK &&
                    aim_ctx_get_param_i64(ctx2, "fci.n_roots", &roots_rt) == AIM_OK &&
                    fabs(scale_rt - 0.7) < 1e-12 &&
                    roots_rt == 2,
                    "fresh context inherits persisted explicit parameters from .aimh5")) {
            aim_ctx_destroy(ctx2);
            remove(h5_path);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_ctx_destroy(ctx2);

        aim_ctx *ctx3 = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        double scale_ov = 0.0;
        int64_t roots_inh = 0;
        if (!expect(ctx3 != NULL &&
                    aim_ctx_set_param_f64(ctx3, "basin.scale_factor", 1.1) == AIM_OK &&
                    aim_h5_run_project_ext(ctx3, h5_path, &popt, &ncps, &nat) == AIM_OK &&
                    aim_ctx_get_param_f64(ctx3, "basin.scale_factor", &scale_ov) == AIM_OK &&
                    aim_ctx_get_param_i64(ctx3, "fci.n_roots", &roots_inh) == AIM_OK &&
                    fabs(scale_ov - 1.1) < 1e-12 &&
                    roots_inh == 2,
                    "explicit caller setting overrides persisted .aimh5 parameter")) {
            aim_ctx_destroy(ctx3);
            remove(h5_path);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_ctx_destroy(ctx3);
        remove(h5_path);
    } else {
        aim_test_skip("test_params: /aim/parameters persistence needs HDF5 (libaim built without it)");
    }

    aim_ctx_destroy(ctx);
    printf("test_params: %s\n", aim_test_n_skipped ? "PASS with skipped checks" : "PASS");
    return aim_test_status(0);
}
