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
 *   4. an explicit component-sum request forces the labeled flow route; explicit ray requests on polyatomics require
 *      a complete one-to-one nuclear-maximum map and refuse unsupported or incomplete cases;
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

    CHECK(aim_wfx_to_h5(wfx, h5_ray_reject) == AIM_OK &&
          aim_ctx_set_param_str(ctx, "basin.bie_partition", "punctured_maxwell_ray", NULL, 0) == AIM_OK,
          "prepare an explicit ray request for the current multi-centre flow case");
    char rejected_partition[64] = {0};
    CHECK(aim_h5_run_project(ctx, h5_ray_reject, AIM_H5_BIE_ON, 1, &n_cps, &n_rows) == AIM_ERR_UNSUPPORTED &&
          aim_h5_read_bie_partition(h5_ray_reject, rejected_partition, sizeof(rejected_partition), NULL) == AIM_ERR_UNSUPPORTED,
          "an explicit ray request refuses a case requiring flow without mislabeling its rows");
    CHECK(bie_status_is(h5_ray_reject, "unsupported", "nuclear_maxima_not_one_to_one", 1, 0),
          "strict explicit ray refusal records why canonical topology was unsupported");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "auto", NULL, 0) == AIM_OK,
          "restore automatic partition routing after the explicit refusal");

    CHECK(aim_wfx_to_h5(wfx, h5_auto) == AIM_OK &&
          aim_h5_run_project(ctx, h5_auto, AIM_H5_BIE_AUTO, 1, &n_cps, &n_rows) == AIM_OK && n_rows == 3,
          "automatic BIE retains the three-centre topology and populations when nuclear mapping is unsupported");
    {
        int32_t auto_nat = 0, auto_has_bie = 1;
        char auto_partition[64] = {0};
        CHECK(aim_h5_read_basins(h5_auto, &auto_nat, &auto_has_bie, 0, NULL, NULL) == AIM_OK &&
              auto_nat == 3 && auto_has_bie == 0 &&
              aim_h5_read_bie_partition(h5_auto, auto_partition, sizeof(auto_partition), NULL) == AIM_ERR_UNSUPPORTED &&
              bie_status_is(h5_auto, "unavailable", NULL, 1, 0),
              "unsupported automatic BIE keeps populations, writes no component-sum energies and records a reason");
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

int main(void)
{
    if (!aim_has_hdf5()) {
        printf("bie_partition: HDF5 is not available; nothing to test\n");
        return 0;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    if (!ctx) {
        fprintf(stderr, "FAIL: context\n");
        return 1;
    }
    helium_and_hydride(ctx);
    molecule_of_three_atoms_and_containers(ctx);
    water_auto_ray_route_is_bounded();
    aim_ctx_destroy(ctx);

    /* The scalar cases can own the configured workers. The four-component
     * component-sum reference retains its serial accumulation order. */
    ctx = aim_ctx_create(AIM_EXEC_OPENMP, 1);
    if (!ctx) {
        fprintf(stderr, "FAIL: serial four-component context\n");
        return 1;
    }
    four_component(ctx);
    aim_ctx_destroy(ctx);
    if (g_failures) {
        fprintf(stderr, "bie_partition: %d check(s) failed\n", g_failures);
        return 1;
    }
    printf("bie_partition: all checks passed\n");
    return 0;
}
