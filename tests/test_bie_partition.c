/*
 * test_bie_partition.c - every table of basin energies names its partition.
 *
 * The energy of a molecule is one number; the energy of a basin is not: two partitions of it are in the code, both
 * summing to the energy, and their rows differ basin by basin (CONVENTIONS.md, partitions of the BIE):
 *   punctured_maxwell_ray       the canonical BIE of Section 3, the field energy located in the basin, by the ray integrator
 *   topological_component_sum   the energy that follows the charges, the electron owning what it feels, on natural-flow basins
 * Helium and a hydride 7 bohr apart have both in closed form to a few mhartree, so the test pins what the label means.
 *   1. the supported two-atom default is punctured_maxwell_ray; explicit component-sum runs with a density cutoff and a
 *      three-nucleus fixture pin topological_component_sum; on the two-atom fixture the component-sum rows are closed form,
 *      the ray rows differ by half a hartree each way, and the sums agree;
 *   2. aim refine --basins gives punctured_maxwell_ray, whatever the table it replaces was;
 *   3. a file without energies has no partition; a name that is not one is refused; removing the attribute leaves
 *      the partition that the datasets imply, marked inferred;
 *   4. an explicit component-sum request forces the labeled flow route; complete general ray requests retain NNA and
 *      held-nucleus rows with exact regional ownership;
 *   5. the WFX and JSON containers keep it, and an explicit four-component comparison run records topological_component_sum.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "basins_k3_fixtures.h"
#include "bie_partition_fixtures.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
#  include <process.h>
#  define AIM_TEST_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_TEST_PID() ((int)getpid())
#endif

static int g_failures = 0;
#define CHECK(cond, msg) \
    do { if (!(cond)) { fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); ++g_failures; } } while (0)

static void scratch(char *out, size_t cap, const char *name)
{
    (void)snprintf(out, cap, "%s/bp_%d_%s", AIM_BINARY_DIR, AIM_TEST_PID(), name);
}

static int partition_is(const char *h5, const char *expected, int32_t expected_inferred)
{
    char name[64] = {0};
    int32_t inferred = -1;
    return aim_h5_read_bie_partition(h5, name, sizeof(name), &inferred) == AIM_OK && strcmp(name, expected) == 0 &&
           inferred == expected_inferred;
}

static int bie_status_is(const char *h5, const char *expected_status, const char *expected_reason,
                         int32_t expected_recorded, int32_t expected_inferred)
{
    aim_h5_bie_status_record rec;
    memset(&rec, 0, sizeof(rec));
    return aim_h5_read_bie_status(h5, &rec) == AIM_OK && strcmp(rec.status, expected_status) == 0 &&
           (!expected_reason || strcmp(rec.reason, expected_reason) == 0) &&
           rec.recorded == expected_recorded && rec.inferred == expected_inferred;
}

static void print_regional_failure(const char *label, const char *h5, int32_t status,
                                   int32_t n_cps, int32_t n_rows)
{
    char detail[512] = {0};
    (void)snprintf(detail, sizeof(detail), "%s", aim_last_error_detail());
    aim_h5_bie_status_record rec;
    memset(&rec, 0, sizeof(rec));
    const int32_t read_status = aim_h5_read_bie_status(h5, &rec);
    fprintf(stderr, "%s regional diagnostic: status=%d cps=%d rows=%d bie_status=%s reason=%s "
                    "status_read=%d detail=%s\n",
            label, (int)status, (int)n_cps, (int)n_rows, read_status == AIM_OK ? rec.status : "unreadable",
            read_status == AIM_OK ? rec.reason : "", (int)read_status, detail);
}

typedef struct route_trace {
    int ray_started;
} route_trace;

static void trace_basin_route(const aim_progress_event *event, void *user_data)
{
    route_trace *trace = (route_trace *)user_data;
    if (trace && event && event->phase && event->detail && strcmp(event->phase, "basins") == 0 &&
        strcmp(event->detail, "starting ray integration") == 0) trace->ray_started = 1;
}

static void water_auto_ray_route_is_bounded(void)
{
    char h5[1024], wfx[1024], wfx_roundtrip[1024], h5_roundtrip[1024];
    scratch(h5, sizeof(h5), "water_auto_ray.aimh5");
    scratch(wfx_roundtrip, sizeof(wfx_roundtrip), "water_auto_ray_status.wfx");
    scratch(h5_roundtrip, sizeof(h5_roundtrip), "water_auto_ray_status.aimh5");
    (void)remove(h5);
    (void)remove(wfx_roundtrip);
    (void)remove(h5_roundtrip);
    (void)snprintf(wfx, sizeof(wfx), "%s/tests/data/h2o_rhf_631gs.wfx", AIM_SOURCE_DIR);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "water route context");
    if (!ctx) return;
    route_trace trace = {0};
    CHECK(aim_ctx_set_progress(ctx, trace_basin_route, &trace) == AIM_OK &&
          aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK &&
          aim_ctx_set_param_f64(ctx, "basin.population_tolerance", 1e-4) == AIM_OK &&
          aim_ctx_set_param_f64(ctx, "basin.energy_tol", 3e-3) == AIM_OK &&
          aim_ctx_set_param_i64(ctx, "basin.max_rays", 1) == AIM_OK && aim_wfx_to_h5(wfx, h5) == AIM_OK,
          "prepare a bounded automatic H2O ray request");
    int32_t n_cps = 0, n_rows = 0;
    const int32_t rc = aim_h5_run_project(ctx, h5, AIM_H5_BIE_AUTO, 1, &n_cps, &n_rows);
    CHECK(rc == AIM_ERR_CONVERGE && trace.ray_started,
          "the one-to-one H2O map enters the bounded canonical ray path and reports its limited quadrature, "
          "not a component-sum fallback");
    CHECK(bie_status_is(h5, "convergence_unresolved", "basin_quadrature_unconverged", 1, 0) &&
          partition_is(h5, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0),
          "automatic BIE keeps the raw ray result and records unresolved convergence");
    CHECK(aim_h5_to_wfx(h5, wfx_roundtrip) == AIM_OK &&
          aim_wfx_to_h5(wfx_roundtrip, h5_roundtrip) == AIM_OK &&
          bie_status_is(h5_roundtrip, "convergence_unresolved", "basin_quadrature_unconverged", 1, 0),
          "the WFX summary preserves unresolved canonical BIE status across import");
    aim_ctx_destroy(ctx);
    (void)remove(h5);
    (void)remove(wfx_roundtrip);
    (void)remove(h5_roundtrip);
}

static void h4_tetrahedral_non_nuclear_attractor(int force_c1)
{
    const double population_tol = 5e-3;
    const double energy_tol = 1e-2;
    /* Independent full-sphere GL128 x periodic192 angular and GL24 radial owner integration.
     * Two rotated angular rules differed by 3.88e-4 electrons; radial refinement differed by 1.91e-5.
     * Use the existing per-region population allowance, population_tol / 5, for this comparison. */
    const double reference_nna = 0.0377701005713821;
    const double reference_nuclear[4] = {
        0.240595792101973, 0.240584644426380, 0.240538764290784, 0.240510698609347
    };
    char wfx[1024], h5[1024];
    scratch(wfx, sizeof(wfx), "h4_tetra_nna.wfx");
    scratch(h5, sizeof(h5), force_c1 ? "h4_tetra_nna_unfolded.aimh5" : "h4_tetra_nna.aimh5");
    (void)remove(wfx);
    (void)remove(h5);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "H4 NNA regional context");
    if (!ctx) return;
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK &&
          aim_ctx_set_param_f64(ctx, "basin.population_tolerance", population_tol) == AIM_OK &&
          aim_ctx_set_param_f64(ctx, "basin.energy_tol", energy_tol) == AIM_OK &&
          aim_ctx_set_param_i64(ctx, "basin.max_rays", 400000) == AIM_OK &&
          (!force_c1 || aim_ctx_set_param_i64(ctx, "basin.c1_symmetry", 1) == AIM_OK) &&
          bp_write_h4_tetra_nna(wfx) && aim_wfx_to_h5(wfx, h5) == AIM_OK,
          "write the tetrahedral H4^3+ one-electron NNA fixture and set bounded regional tolerances");
    int32_t n_cps = 0, n_rows = 0;
    const int32_t h4_status = aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 1, &n_cps, &n_rows);
    if (h4_status != AIM_OK || n_cps != 9 || n_rows != 5 ||
        !partition_is(h5, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0) ||
        !bie_status_is(h5, "available", "", 1, 0)) {
        print_regional_failure(force_c1 ? "H4-unfolded" : "H4", h5, h4_status, n_cps, n_rows);
    }
    CHECK(h4_status == AIM_OK &&
          n_cps == 9 && n_rows == 5 && partition_is(h5, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0) &&
          bie_status_is(h5, "available", "", 1, 0),
          force_c1
              ? "the unfolded C1 route integrates the complete (5,4,0,0) topology with a central NNA"
              : "a complete (5,4,0,0) topology with a central NNA uses the canonical regional field route");
    aim_atom_result rows[5];
    int32_t count = 0, has_bie = 0;
    memset(rows, 0, sizeof(rows));
    CHECK(aim_h5_read_basins(h5, &count, &has_bie, 5, rows, NULL) == AIM_OK && count == 5 && has_bie == 1,
          "read four nuclear basin rows and one NNA basin row");
    aim_basin_error row_errors[5];
    memset(row_errors, 0, sizeof(row_errors));
    if (aim_h5_read_basins(h5, &count, &has_bie, 5, rows, row_errors) == AIM_OK && count == 5) {
        fprintf(stderr, "H4 %s row populations:", force_c1 ? "unfolded" : "folded");
        for (int32_t i = 0; i < count; ++i)
            fprintf(stderr, " %d:%+.9g(radN=%.3g,panels=%d)", (int)i, rows[i].N,
                    row_errors[i].radial_error_N, (int)row_errors[i].n_unconverged_panels);
        fputc('\n', stderr);
    }
    double sum_N = 0.0, sum_E = 0.0, sum_Z = 0.0;
    int32_t n_nna = 0, n_nuclear = 0;
    for (int32_t i = 0; i < count; ++i) {
        sum_N += rows[i].N;
        sum_E += rows[i].E_BIE;
        sum_Z += rows[i].nuclear_charge;
        if (rows[i].atom_index == -1) {
            ++n_nna;
            CHECK(rows[i].N > 0.0 && rows[i].nuclear_charge == 0.0,
                  "the central NNA has its own electron population and no nuclear charge");
            CHECK(fabs(rows[i].N - reference_nna) <= population_tol / 5.0,
                  "the raw NNA population agrees with independent full-sphere owner integration");
            if (!force_c1) {
                CHECK(fabs(rows[i].dipole[0]) < 1e-10 && fabs(rows[i].dipole[1]) < 1e-10 &&
                      fabs(rows[i].dipole[2]) < 1e-10,
                      "the certified tetrahedral NNA stabilizer projects its basin dipole to zero");
            }
        } else {
            ++n_nuclear;
            CHECK(rows[i].atom_index >= 0 && rows[i].atom_index < 4 && rows[i].N > 0.0,
                  "each hydrogen has one populated nuclear basin row");
            if (rows[i].atom_index >= 0 && rows[i].atom_index < 4) {
                CHECK(fabs(rows[i].N - reference_nuclear[rows[i].atom_index]) <= population_tol / 5.0,
                      "the raw nuclear population agrees with independent full-sphere owner integration");
            }
        }
    }
    CHECK(n_nna == 1 && n_nuclear == 4 && fabs(sum_Z - 4.0) < 1e-12 && fabs(sum_N - 1.0) <= population_tol,
          "the fifth NNA row does not drop or rescale the one-electron population");
    int32_t fmt = 0, st = AIM_OK;
    aim_wfn *wfn = aim_wfn_load_file(h5, &fmt, NULL, NULL, &st);
    aim_energy_breakdown molecular;
    memset(&molecular, 0, sizeof(molecular));
    CHECK(wfn && aim_recompute_total_energy(ctx, wfn, NULL, &molecular) == AIM_OK &&
          fabs(sum_N - aim_wfn_nelec(wfn)) <= population_tol && fabs(sum_E - molecular.e_total) <= energy_tol,
          "the raw NNA and nuclear regional field energies close to the independent molecular energy");
    if (wfn) aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    (void)remove(wfx);
    (void)remove(h5);
}

static void asymmetric_single_nna_with_held_nuclei(void)
{
    char wfx[1024], h5[1024];
    scratch(wfx, sizeof(wfx), "asymmetric_nna.wfx");
    scratch(h5, sizeof(h5), "asymmetric_nna.aimh5");
    (void)remove(wfx);
    (void)remove(h5);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "asymmetric single-NNA regional context");
    if (!ctx) return;

    int32_t create_status = AIM_ERR_ARG;
    aim_wfn *source = bp_create_single_nna_c1(&create_status);
    CHECK(source && create_status == AIM_OK && fabs(aim_wfn_nelec(source) - 1.0) < 1e-14,
          "build a normalized four-centre one-electron state");
    if (!source || create_status != AIM_OK) {
        if (source) aim_wfn_destroy(source);
        aim_ctx_destroy(ctx);
        return;
    }

    aim_cp cps[16];
    aim_cp_search_report search;
    memset(cps, 0, sizeof(cps));
    memset(&search, 0, sizeof(search));
    const int32_t cp_status = aim_search_critical_points(ctx, source, NULL, 16, cps, &search);
    const int topology_ok = cp_status == AIM_OK && search.n_found == 1 && search.n_written == 1 &&
        search.counts_nbrc[0] == 1 && search.euler == 1 && search.n_degenerate == 0 && search.status_flags == 0 &&
        cps[0].type == AIM_CP_ATTRACTOR && cps[0].rank == 3 && cps[0].signature == -3 &&
        cps[0].local_test_passed && hypot(hypot(cps[0].xyz[0], cps[0].xyz[1]), cps[0].xyz[2]) < 1e-8;
    CHECK(topology_ok, "the analytic two-Gaussian density has exactly one non-nuclear maximum");
    if (!topology_ok) {
        aim_wfn_destroy(source);
        aim_ctx_destroy(ctx);
        return;
    }

    const double exact_energy = bp_single_nna_c1_reference_energy();
    aim_energy_breakdown independent;
    memset(&independent, 0, sizeof(independent));
    const int32_t energy_status = aim_recompute_total_energy(ctx, source, NULL, &independent);
    const int energy_ok = energy_status == AIM_OK && isfinite(exact_energy) &&
        fabs(independent.e_total - exact_energy) < 1e-9;
    CHECK(energy_ok, "the analytic one-electron Gaussian integrals match the molecular energy");
    if (!energy_ok) {
        aim_wfn_destroy(source);
        aim_ctx_destroy(ctx);
        return;
    }

    const int setup_ok = aim_wfn_write_wfx3(source, wfx) == AIM_OK && aim_wfx_to_h5(wfx, h5) == AIM_OK &&
        aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK &&
        aim_ctx_set_param_i64(ctx, "basin.max_rays", 100000) == AIM_OK;
    CHECK(setup_ok, "write the naturally C1 one-NNA state with default strict regional tolerances");
    if (!setup_ok) {
        aim_wfn_destroy(source);
        aim_ctx_destroy(ctx);
        (void)remove(wfx);
        (void)remove(h5);
        return;
    }
    int32_t n_cps = 0, n_rows = 0;
    const int32_t regional_status = aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 1, &n_cps, &n_rows);
    if (regional_status != AIM_OK || n_cps != 1 || n_rows != 5 ||
        !partition_is(h5, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0) ||
        !bie_status_is(h5, "available", "", 1, 0)) {
        print_regional_failure("asymmetric-NNA", h5, regional_status, n_cps, n_rows);
    }
    CHECK(regional_status == AIM_OK && n_cps == 1 && n_rows == 5 &&
          partition_is(h5, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0) &&
          bie_status_is(h5, "available", "", 1, 0),
          "the automatic symmetry path integrates one NNA plus four held nuclear sites");

    aim_h5_symmetry_report symmetry;
    memset(&symmetry, 0, sizeof(symmetry));
    CHECK(aim_h5_read_symmetry(h5, &symmetry) == AIM_OK && strcmp(symmetry.label_found, "C1") == 0 &&
          strcmp(symmetry.label_used, "C1") == 0,
          "the generic four-nucleus geometry certifies and uses C1 without a forced override");

    aim_atom_result rows[5];
    aim_basin_error row_errors[5];
    int32_t count = 0, has_bie = 0;
    memset(rows, 0, sizeof(rows));
    memset(row_errors, 0, sizeof(row_errors));
    const int32_t rows_status = aim_h5_read_basins(h5, &count, &has_bie, 5, rows, row_errors);
    CHECK(rows_status == AIM_OK && count == 5 && has_bie == 1, "read the four held rows and their NNA host");
    if (rows_status == AIM_OK && count == 5) {
        fprintf(stderr, "asymmetric-NNA raw rows: analytic E=%.12g, molecular E=%.12g\n", exact_energy,
                independent.e_total);
        double sum_N = 0.0, sum_E = 0.0, sum_Z = 0.0;
        for (int32_t a = 0; a < 4; ++a) {
            sum_N += rows[a].N;
            sum_E += rows[a].E_BIE;
            fprintf(stderr, "  row %d held_by=%d N=%.12g E_BIE=%.12g radial_N=%.3g radial_L=%.3g points=%lld "
                            "panels=%d\n",
                    (int)a, (int)rows[a].host_basin, rows[a].N, rows[a].E_BIE, row_errors[a].radial_error_N,
                    row_errors[a].radial_error_L, (long long)row_errors[a].n_points,
                    (int)row_errors[a].n_unconverged_panels);
            CHECK(rows[a].atom_index == a && rows[a].host_basin == 5 && rows[a].N == 0.0 &&
                  rows[a].nuclear_charge == 0.0 && rows[a].q == 0.0 && rows[a].E_BIE == 0.0,
                  "each positive nuclear site is held by the sole NNA row");
        }
        CHECK(rows[4].atom_index == -1 && rows[4].nuclear_charge == 4.0 && rows[4].N > 0.0 &&
              row_errors[4].n_points > 0,
              "the non-nuclear maximum owns all four charges and the full one-electron density");
        fprintf(stderr, "  row 4 NNA N=%.12g E_BIE=%.12g radial_N=%.3g radial_L=%.3g points=%lld panels=%d\n",
                rows[4].N, rows[4].E_BIE, row_errors[4].radial_error_N, row_errors[4].radial_error_L,
                (long long)row_errors[4].n_points, (int)row_errors[4].n_unconverged_panels);
        sum_N += rows[4].N;
        sum_E += rows[4].E_BIE;
        sum_Z += rows[4].nuclear_charge;
        CHECK(fabs(sum_N - 1.0) < 1e-3 && fabs(sum_Z - 4.0) < 1e-12,
              "raw regional populations close to the normalized overlap without a correction");
        CHECK(fabs(sum_E - independent.e_total) < 1e-2 && fabs(sum_E - exact_energy) < 1e-2,
              "the canonical raw regional field energy closes against independent molecular integrals");
    }

    aim_wfn_destroy(source);
    aim_ctx_destroy(ctx);
    (void)remove(wfx);
    (void)remove(h5);
}

static void helium_and_hydride(aim_ctx *ctx)
{
    char wfx[1024], h5_ray[1024], h5_top[1024], h5_selected[1024];
    scratch(wfx, sizeof(wfx), "hehyd.wfx");
    scratch(h5_ray, sizeof(h5_ray), "hehyd_ray.aimh5");
    scratch(h5_top, sizeof(h5_top), "hehyd_top.aimh5");
    scratch(h5_selected, sizeof(h5_selected), "hehyd_selected_top.aimh5");
    (void)remove(h5_ray); (void)remove(h5_top); (void)remove(h5_selected);
    CHECK(bp_write_he_hydride(wfx) && aim_wfx_to_h5(wfx, h5_ray) == AIM_OK && aim_wfx_to_h5(wfx, h5_top) == AIM_OK &&
          aim_wfx_to_h5(wfx, h5_selected) == AIM_OK,
          "write the helium and hydride fixture");

    int32_t n_cps = 0, n_rows = 0;
    CHECK(aim_h5_run_project(ctx, h5_ray, AIM_H5_BIE_ON, 1, &n_cps, &n_rows) == AIM_OK && n_rows == 2,
          "the default run of two atoms, a maximum on each");
    CHECK(partition_is(h5_ray, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0),
          "two atoms with a maximum on each: the ray integrator, the punctured-Maxwell partition");
    CHECK(bie_status_is(h5_ray, "available", "", 1, 0),
          "the automatic route records an available canonical ray result");

    aim_h5_project_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.compute_bie = AIM_H5_BIE_ON;
    opt.populate_integrals = 1;
    opt.scale_factor = 1.0;
    opt.density_cutoff = 1e-12; /* keep the cutoff case as an explicit component-sum comparison */
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
          "select the component-sum partition for its density-cutoff comparison");
    CHECK(aim_h5_run_project_ext(ctx, h5_top, &opt, &n_cps, &n_rows) == AIM_OK && n_rows == 2,
          "the explicit component-sum run with a density cutoff");
    CHECK(partition_is(h5_top, AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM, 0),
          "a density cutoff and explicit selector: the topological integrator, the component sum");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK,
          "restore automatic routing after the explicit comparison");

    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
          "set the explicit component-sum partition selector");
    CHECK(aim_h5_run_project(ctx, h5_selected, AIM_H5_BIE_OFF, 1, &n_cps, &n_rows) == AIM_ERR_ARG,
          "an explicit partition conflicts with disabled BIE");
    aim_h5_project_options graph;
    memset(&graph, 0, sizeof(graph));
    graph.compute_bie = AIM_H5_BIE_AUTO;
    graph.graph_only = 1;
    graph.scale_factor = 1.0;
    CHECK(aim_h5_run_project_ext(ctx, h5_selected, &graph, &n_cps, &n_rows) == AIM_ERR_ARG,
          "an explicit partition conflicts with a graph-only run");
    CHECK(aim_h5_run_project(ctx, h5_selected, AIM_H5_BIE_AUTO, 1, &n_cps, &n_rows) == AIM_OK && n_rows == 2 &&
          partition_is(h5_selected, AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM, 0),
          "an explicit component-sum request requires BIE and chooses the labeled flow route without a density cutoff");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK,
          "restore automatic partition routing");

    aim_atom_result ray[2], top[2];
    int32_t n = 0, has_bie = 0;
    memset(ray, 0, sizeof(ray)); memset(top, 0, sizeof(top));
    CHECK(aim_h5_read_basins(h5_ray, &n, &has_bie, 2, ray, NULL) == AIM_OK && n == 2 && has_bie == 1 &&
          aim_h5_read_basins(h5_top, &n, &has_bie, 2, top, NULL) == AIM_OK && n == 2 && has_bie == 1, "read both tables");

    /* The component sum in closed form. For a closed-shell pair in a normalized s Gaussian of exponent a: T = 3 a,
     * <1/r> = 2 sqrt(2 a / pi), the Hartree energy half rho Phi is 2 J and the exchange -J with J = 2 sqrt(a / pi).
     * He (Z = 2, a = 2) and H- (Z = 1, a = 0.5) at R = 7: the electrons of an atom feel both nuclei, the Hartree half
     * and the nuclear repulsion half are shared, and the interaction of the atoms is only through those. */
    {
        const double pi = 3.14159265358979323846, R = 7.0;
        const double a[2] = {2.0, 0.5}, Z[2] = {2.0, 1.0};
        double e_top[2];
        for (int i = 0; i < 2; ++i) {
            const double j = 2.0 * sqrt(a[i] / pi);
            e_top[i] = 3.0 * a[i]
                     - Z[i] * 2.0 * 2.0 * sqrt(2.0 * a[i] / pi)  /* the pair with its own nucleus */
                     - Z[1 - i] * 2.0 / R                         /* the pair with the other nucleus */
                     + 2.0 * j + 0.5 * 2.0 * 2.0 / R             /* half the Hartree energy, own and shared */
                     - j                                          /* exchange of the pair */
                     + 0.5 * Z[0] * Z[1] / R;                     /* half the nuclear repulsion */
        }
        printf("helium and hydride: component sum closed form He %.6f H- %.6f, integrated He %.6f H- %.6f; "
               "ray He %.6f H- %.6f\n", e_top[0], e_top[1], top[0].E_BIE, top[1].E_BIE, ray[0].E_BIE, ray[1].E_BIE);
        CHECK(fabs(top[0].E_BIE - e_top[0]) < 3e-3 && fabs(top[1].E_BIE - e_top[1]) < 3e-3,
              "the topological rows are the component sum of the pair in closed form");
    }
    /* Both are partitions of the energy: the sums agree. The rows do not: the energy that follows the field and the
     * energy that follows the charges give the atoms half a hartree each way. */
    CHECK(fabs((ray[0].E_BIE + ray[1].E_BIE) - (top[0].E_BIE + top[1].E_BIE)) < 5e-3,
          "the two partitions sum to the same energy");
    CHECK(fabs(ray[0].E_BIE - top[0].E_BIE) > 0.3 && fabs(ray[1].E_BIE - top[1].E_BIE) > 0.3 &&
          ray[0].E_BIE > top[0].E_BIE && ray[1].E_BIE < top[1].E_BIE,
          "the rows of the two partitions are not comparable: half a hartree from helium to the hydride");

    /* aim refine --basins: the ray integrator, so the partition of the table it writes is the punctured-Maxwell one */
    {
        const int32_t both[2] = {1, 2};
        aim_h5_project_options ref;
        memset(&ref, 0, sizeof(ref));
        ref.compute_bie = AIM_H5_BIE_ON;
        ref.scale_factor = 1.0;
        ref.n_selected_basins = 2;
        ref.selected_basins = both;
        CHECK(aim_h5_run_project_ext(ctx, h5_top, &ref, &n_cps, &n_rows) == AIM_OK && n_rows == 2,
              "refine both basins of the topological file");
        CHECK(partition_is(h5_top, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0),
              "aim refine --basins writes the punctured-Maxwell partition over the component sum");
        aim_atom_result back[2];
        memset(back, 0, sizeof(back));
        CHECK(aim_h5_read_basins(h5_top, &n, &has_bie, 2, back, NULL) == AIM_OK && n == 2 &&
              fabs(back[0].E_BIE - ray[0].E_BIE) < 5e-3 && fabs(back[1].E_BIE - ray[1].E_BIE) < 5e-3,
              "the refined rows are the rows of the ray integrator");
    }

    /* the attribute is the record; without it the datasets imply the partition, and the file says it was inferred */
    char name[64];
    CHECK(aim_h5_write_bie_partition(h5_ray, "not_a_partition") == AIM_ERR_ARG, "a name that is not a partition is refused");
    CHECK(aim_h5_write_bie_partition(h5_ray, NULL) == AIM_OK &&
          partition_is(h5_ray, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 1),
          "without the attribute the table of e_intra alone is the ray integrator's, inferred");
    CHECK(aim_h5_write_bie_partition(h5_ray, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY) == AIM_OK &&
          partition_is(h5_ray, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0), "and it can be recorded again");
    CHECK(aim_h5_read_bie_partition(h5_ray, name, 8, NULL) == AIM_ERR_ARG, "a buffer that cannot hold a name is refused");

    /* a run without energies has none */
    char h5_off[1024];
    scratch(h5_off, sizeof(h5_off), "hehyd_off.aimh5");
    (void)remove(h5_off);
    CHECK(aim_wfx_to_h5(wfx, h5_off) == AIM_OK &&
          aim_h5_run_project(ctx, h5_off, AIM_H5_BIE_OFF, 0, &n_cps, &n_rows) == AIM_OK, "a run without the BIE");
    CHECK(aim_h5_read_bie_partition(h5_off, name, sizeof(name), NULL) == AIM_ERR_UNSUPPORTED && name[0] == '\0',
          "a project without energies has no partition");
    CHECK(bie_status_is(h5_off, "not_requested", "bie_disabled", 1, 0),
          "an explicitly disabled BIE clears stale state and records not_requested");

    (void)remove(wfx); (void)remove(h5_ray); (void)remove(h5_top); (void)remove(h5_selected); (void)remove(h5_off);
}

static void molecule_of_three_atoms_and_containers(aim_ctx *ctx)
{
    const double population_tol = 1e-3;
    const double energy_tol = 1e-2;
    double reference_energy = NAN;
    char wfx[1024], h5[1024], wfx2[1024], h5b[1024], js[1024], h5c[1024], h5_ray_reject[1024], h5_auto[1024];
    scratch(wfx, sizeof(wfx), "pair.wfx");
    scratch(h5, sizeof(h5), "pair.aimh5");
    scratch(wfx2, sizeof(wfx2), "pair_back.wfx");
    scratch(h5b, sizeof(h5b), "pair_back.aimh5");
    scratch(js, sizeof(js), "pair.json");
    scratch(h5c, sizeof(h5c), "pair_json.aimh5");
    scratch(h5_ray_reject, sizeof(h5_ray_reject), "pair_ray_reject.aimh5");
    scratch(h5_auto, sizeof(h5_auto), "pair_auto.aimh5");
    (void)remove(h5); (void)remove(h5b); (void)remove(h5c); (void)remove(h5_auto);
    CHECK(k3_write_shoulder_pair(wfx) && aim_wfx_to_h5(wfx, h5) == AIM_OK, "write the three-nucleus fixture");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
          "select the component-sum partition for the three-nucleus comparison");
    int32_t n_cps = 0, n_rows = 0;
    CHECK(aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 1, &n_cps, &n_rows) == AIM_OK && n_rows == 3,
          "the explicit component-sum run of three atoms");
    CHECK(partition_is(h5, AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM, 0),
          "the three-nucleus comparison records the topological component sum");

    CHECK(aim_ctx_set_param_f64(ctx, "basin.population_tolerance", population_tol) == AIM_OK &&
          aim_ctx_set_param_f64(ctx, "basin.energy_tol", energy_tol) == AIM_OK &&
          aim_ctx_set_param_i64(ctx, "basin.max_rays", 512) == AIM_OK &&
          aim_wfx_to_h5(wfx, h5_ray_reject) == AIM_OK &&
          aim_ctx_set_param_str(ctx, "basin.bie_partition", "punctured_maxwell_ray", NULL, 0) == AIM_OK,
          "prepare an explicit general ray request for the held-nucleus topology");
    const int32_t held_status = aim_h5_run_project(ctx, h5_ray_reject, AIM_H5_BIE_ON, 1, &n_cps, &n_rows);
    if (held_status != AIM_OK || n_rows != 3 ||
        !partition_is(h5_ray_reject, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0) ||
        !bie_status_is(h5_ray_reject, "available", "", 1, 0)) {
        print_regional_failure("held", h5_ray_reject, held_status, n_cps, n_rows);
    }
    CHECK(held_status == AIM_OK && n_rows == 3 &&
          partition_is(h5_ray_reject, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0) &&
          bie_status_is(h5_ray_reject, "available", "", 1, 0),
          "the general ray route integrates the active basins and preserves the held nuclear row");
    {
        aim_atom_result regional[3] = {0};
        int32_t regional_n = 0, has_bie = 0;
        CHECK(aim_h5_read_basins(h5_ray_reject, &regional_n, &has_bie, 3, regional, NULL) == AIM_OK &&
              regional_n == 3 && has_bie == 1 && regional[1].atom_index == 1 && regional[1].host_basin == 1 &&
              regional[1].N == 0.0 && regional[1].nuclear_charge == 0.0 && regional[1].E_BIE == 0.0 &&
              regional[0].nuclear_charge == 3.0 && fabs(regional[0].q - (3.0 - regional[0].N)) < 1e-12,
              "the held proton row is empty and its nuclear charge belongs to the verified He basin row");
        int32_t fmt = 0, st = AIM_OK;
        aim_wfn *regional_wfn = aim_wfn_load_file(h5_ray_reject, &fmt, NULL, NULL, &st);
        aim_energy_breakdown molecular;
        memset(&molecular, 0, sizeof(molecular));
        const int32_t energy_status = regional_wfn ? aim_recompute_total_energy(ctx, regional_wfn, NULL, &molecular)
                                                    : AIM_ERR_ARG;
        const double sum_N = regional[0].N + regional[1].N + regional[2].N;
        const double sum_E = regional[0].E_BIE + regional[1].E_BIE + regional[2].E_BIE;
        if (energy_status == AIM_OK) reference_energy = molecular.e_total;
        if (regional_n == 3 && has_bie)
            fprintf(stderr, "held explicit raw N=[%.12g,%.12g,%.12g] sum=%.12g E_BIE=%.12g reference=%.12g\n",
                    regional[0].N, regional[1].N, regional[2].N, sum_N, sum_E, reference_energy);
        CHECK(regional_wfn && energy_status == AIM_OK &&
              fabs(sum_N - aim_wfn_nelec(regional_wfn)) <= population_tol &&
              fabs(sum_E - reference_energy) <= energy_tol,
              "the held-nucleus rows preserve raw electron count and canonical molecular energy closure");
        if (regional_wfn) aim_wfn_destroy(regional_wfn);
    }
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK,
          "restore automatic partition routing after the explicit refusal");

    CHECK(aim_wfx_to_h5(wfx, h5_auto) == AIM_OK &&
          aim_h5_run_project(ctx, h5_auto, AIM_H5_BIE_AUTO, 1, &n_cps, &n_rows) == AIM_OK && n_rows == 3,
          "automatic BIE uses the general regional ray route for the held-nucleus topology");
    {
        int32_t auto_nat = 0, auto_has_bie = 1;
        char auto_partition[64] = {0};
        CHECK(aim_h5_read_basins(h5_auto, &auto_nat, &auto_has_bie, 0, NULL, NULL) == AIM_OK &&
              auto_nat == 3 && auto_has_bie == 1 &&
              aim_h5_read_bie_partition(h5_auto, auto_partition, sizeof(auto_partition), NULL) == AIM_OK &&
              strcmp(auto_partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY) == 0 &&
              bie_status_is(h5_auto, "available", "", 1, 0),
              "automatic BIE records the canonical field partition for a held-nucleus molecule");
        aim_atom_result regional[3] = {0};
        CHECK(aim_h5_read_basins(h5_auto, &auto_nat, &auto_has_bie, 3, regional, NULL) == AIM_OK &&
              auto_nat == 3 && auto_has_bie == 1 && regional[1].host_basin == 1 &&
              regional[1].N == 0.0 && regional[1].E_BIE == 0.0,
              "automatic BIE preserves the empty held nuclear row");
        const double sum_N = regional[0].N + regional[1].N + regional[2].N;
        const double sum_E = regional[0].E_BIE + regional[1].E_BIE + regional[2].E_BIE;
        fprintf(stderr, "held auto raw N=[%.12g,%.12g,%.12g] sum=%.12g E_BIE=%.12g reference=%.12g\n",
                regional[0].N, regional[1].N, regional[2].N, sum_N, sum_E, reference_energy);
        CHECK(fabs(sum_N - 4.0) <= population_tol && fabs(sum_E - reference_energy) <= energy_tol,
              "automatic BIE preserves raw population and independent molecular energy closure");
    }

    CHECK(aim_h5_to_wfx(h5, wfx2) == AIM_OK && aim_wfx_to_h5(wfx2, h5b) == AIM_OK &&
          partition_is(h5b, AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM, 0), "the WFX container keeps the partition");
    CHECK(bie_status_is(h5b, "available", "", 1, 0),
          "a WFX round-trip with BIE energies records available status");
    FILE *fp = fopen(wfx2, "rb");
    char text[65536] = {0};
    if (fp) { (void)fread(text, 1, sizeof(text) - 1, fp); fclose(fp); }
    CHECK(strstr(text, "bie_partition topological_component_sum") != NULL, "the WFX results summary names it");
    CHECK(aim_convert_container(h5, js) == AIM_OK && aim_convert_container(js, h5c) == AIM_OK &&
          partition_is(h5c, AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM, 0), "the JSON container keeps the partition");
    fp = fopen(js, "rb");
    char *json = (char *)calloc(1, 4u << 20);
    if (fp && json) { (void)fread(json, 1, (4u << 20) - 1, fp); }
    if (fp) fclose(fp);
    CHECK(json && strstr(json, "\"partition\": \"topological_component_sum\"") != NULL,
          "the JSON table of the basins carries a partition field");
    free(json);

    /* refine one basin: the ray integrator */
    const int32_t only_far[1] = {3};
    aim_h5_project_options ref;
    memset(&ref, 0, sizeof(ref));
    ref.compute_bie = AIM_H5_BIE_ON;
    ref.scale_factor = 1.0;
    ref.n_selected_basins = 1;
    ref.selected_basins = only_far;
    CHECK(aim_h5_run_project_ext(ctx, h5b, &ref, &n_cps, &n_rows) == AIM_OK &&
          partition_is(h5b, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY, 0), "refine of a molecule of three atoms");

    (void)remove(wfx); (void)remove(wfx2); (void)remove(h5); (void)remove(h5b); (void)remove(js); (void)remove(h5c);
    (void)remove(h5_ray_reject); (void)remove(h5_auto);
}

static void four_component(aim_ctx *ctx)
{
    char wfx[1024], h5[1024];
    scratch(wfx, sizeof(wfx), "dirac.wfx");
    scratch(h5, sizeof(h5), "dirac.aimh5");
    (void)remove(h5);
    CHECK(k3_write_shoulder_proton_4c(wfx) && aim_wfx_to_h5(wfx, h5) == AIM_OK, "write the four-component fixture");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
          "select the component-sum partition for the four-component comparison");
    int32_t n_cps = 0, n_rows = 0;
    CHECK(aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 0, &n_cps, &n_rows) == AIM_OK,
          "the four-component run with the BIE");
    CHECK(partition_is(h5, AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM, 0),
          "the explicitly selected four-component rows are the electron-centred component sum");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK,
          "restore automatic routing after the four-component comparison");
    (void)remove(wfx); (void)remove(h5);
}

int main(int argc, char **argv)
{
    const char *selection = argc > 1 ? argv[1] : "all";
    if (argc > 2 || (strcmp(selection, "all") != 0 && strcmp(selection, "held") != 0 &&
                     strcmp(selection, "asymmetric_nna") != 0 &&
                     strcmp(selection, "h4") != 0 && strcmp(selection, "h4-unfolded") != 0 &&
                     strcmp(selection, "water") != 0 &&
                     strcmp(selection, "hehyd") != 0 && strcmp(selection, "four") != 0)) {
        fprintf(stderr, "usage: %s [all|held|asymmetric_nna|h4|h4-unfolded|water|hehyd|four]\n", argv[0]);
        return 2;
    }
    if (!aim_has_hdf5()) {
        printf("bie_partition: HDF5 is not available; nothing to test\n");
        return 0;
    }
    if (strcmp(selection, "all") == 0 || strcmp(selection, "hehyd") == 0 || strcmp(selection, "held") == 0) {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
        if (!ctx) {
            fprintf(stderr, "FAIL: context\n");
            return 1;
        }
        if (strcmp(selection, "all") == 0 || strcmp(selection, "hehyd") == 0) helium_and_hydride(ctx);
        if (strcmp(selection, "all") == 0 || strcmp(selection, "held") == 0)
            molecule_of_three_atoms_and_containers(ctx);
        aim_ctx_destroy(ctx);
    }
    if (strcmp(selection, "all") == 0 || strcmp(selection, "asymmetric_nna") == 0)
        asymmetric_single_nna_with_held_nuclei();
    if (strcmp(selection, "all") == 0 || strcmp(selection, "h4") == 0)
        h4_tetrahedral_non_nuclear_attractor(0);
    if (strcmp(selection, "h4-unfolded") == 0)
        h4_tetrahedral_non_nuclear_attractor(1);
    if (strcmp(selection, "all") == 0 || strcmp(selection, "water") == 0)
        water_auto_ray_route_is_bounded();

    /* The scalar cases can own the configured workers. The four-component
     * component-sum reference retains its serial accumulation order. */
    if (strcmp(selection, "all") == 0 || strcmp(selection, "four") == 0) {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, 1);
        if (!ctx) {
            fprintf(stderr, "FAIL: serial four-component context\n");
            return 1;
        }
        four_component(ctx);
        aim_ctx_destroy(ctx);
    }
    if (g_failures) {
        fprintf(stderr, "bie_partition: %d check(s) failed\n", g_failures);
        return 1;
    }
    printf("bie_partition: all checks passed\n");
    return 0;
}
