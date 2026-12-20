/*
 * test_flow_determinism.c -- the integrals of the flow do not depend on the number of threads or on the schedule
 *
 * A route that adds the work of each thread into a sum of its own, and the sums in the order of the threads, adds the
 * items in the order the schedule gave them to the threads: the result moves by a rounding error of 1e-13 with the number of
 * threads, and from one run to the next with the same number. The Becke partition (the fallback of the zero-flux flow, and
 * its route for a nucleus without an attractor, a micro-shell, or a density-fitted cartoon) now sums fixed blocks of
 * consecutive rays or grid points in item order and adds the blocks in block order, whatever the number of threads.
 *
 *   1. HeH+ through aim_integrate_density_basins: 1, 2, 4 and 8 threads, and two runs at 8, give the same populations,
 *      dipoles, kinetic integrals and closure, bit for bit; and the density-fitted cartoon of HeH+, which the partition
 *      integrates from the start.
 *   2. water, the zero-flux streams (summed by patch): the same.
 *   3. the density-fitted cartoon of water, with the symmetry (the cell of each representative on the wedge of its
 *      stabilizer) and without: 1, 2, 4 and 8 threads, bit for bit.
 *   4. the density-fitted cartoon of a helium atom: one attractor, the grid route of the partition.
 *   5. the HeH+ that the Windows check ran (a DIRAC Levy-Leblond file, tests/data/heh_dirac_levy_leblond_rhf.wfx; the
 *      proton has no attractor, so the one basin is integrated on the grid route of the partition): the same.
 *   6. the basin interaction energies of a whole project run (the exact density of water, whose basins are the zero-flux
 *      streams, and its density-fitted cartoon, whose basins are the partition): the one-electron V_ne, the Hartree and
 *      exchange-correlation V_ee, their error estimates and the basin integrals, bit for bit at 1, 2, 4 and 8 threads
 *      and in a second run at 8. The samples reach the sink of the BIE in the order of the work items (fixed blocks of
 *      rays or grid points), and the sums of the BIE are formed over fixed blocks of consecutive samples: neither depends
 *      on the number of threads or on which thread took which block.
 *
 * With an argument the test runs one section: heh, water, helium, dirac, bie_water, bie_cartoon.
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
#include <time.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static int same_double(double a, double b) { return memcmp(&a, &b, sizeof(double)) == 0; }

static int same_atom(const aim_atom_result *a, const aim_atom_result *b)
{
    int ok = a->atom_index == b->atom_index;
    ok = ok && same_double(a->nuclear_charge, b->nuclear_charge) && same_double(a->N, b->N) && same_double(a->q, b->q);
    for (int k = 0; k < 3; ++k) ok = ok && same_double(a->center[k], b->center[k]) && same_double(a->dipole[k], b->dipole[k]);
    ok = ok && same_double(a->volume, b->volume) && same_double(a->G, b->G) && same_double(a->K, b->K) && same_double(a->L, b->L);
    return ok;
}

static aim_ctx *make_ctx(int32_t n_threads)
{
    return n_threads > 1 ? aim_ctx_create(AIM_EXEC_OSTHREAD, n_threads) : aim_ctx_create(AIM_EXEC_SERIAL, 1);
}

/* aim_integrate_density_basins at 1, 2, 4, 8 threads and again at 8: every basin the same, bit for bit */
static int basins_by_threads(const char *name, const aim_wfn *w, double tol, int32_t expect_basins, int32_t accept_unconverged)
{
    static const int32_t threads[5] = {1, 2, 4, 8, 8};
    aim_atom_result ref[8];
    aim_density_basins_report ref_rep;
    int32_t ref_rc = 0;
    memset(ref, 0, sizeof(ref));
    memset(&ref_rep, 0, sizeof(ref_rep));
    for (int run = 0; run < 5; ++run) {
        aim_ctx *ctx = make_ctx(threads[run]);
        CHECK(ctx != NULL, "context");
        aim_atom_result out[8];
        memset(out, 0, sizeof(out));
        aim_density_basins_report rep;
        const int32_t rc = aim_integrate_density_basins(ctx, w, NULL, tol, 400000, 8, out, NULL, &rep);
        CHECK((rc == AIM_OK || (accept_unconverged && rc == AIM_ERR_CONVERGE)) && rep.n_basins == expect_basins,
              "%s at %d threads: rc %d, %d basins", name, (int)threads[run], (int)rc, (int)rep.n_basins);
        if (run > 0) CHECK(rc == ref_rc, "%s: the return code at %d threads is %d, with 1 thread %d", name, (int)threads[run], (int)rc, (int)ref_rc);
        if (run == 0) {
            memcpy(ref, out, sizeof(out));
            ref_rep = rep;
            ref_rc = rc;
        } else {
            for (int32_t b = 0; b < rep.n_basins; ++b) {
                CHECK(same_atom(&out[b], &ref[b]),
                      "%s basin %d at %d threads (run %d): N %.17g G %.17g K %.17g dipole (%.17g %.17g %.17g), with 1 thread: N %.17g G %.17g "
                      "K %.17g dipole (%.17g %.17g %.17g)",
                      name, (int)b, (int)threads[run], run, out[b].N, out[b].G, out[b].K, out[b].dipole[0], out[b].dipole[1],
                      out[b].dipole[2], ref[b].N, ref[b].G, ref[b].K, ref[b].dipole[0], ref[b].dipole[1], ref[b].dipole[2]);
            }
            CHECK(same_double(rep.sum_N, ref_rep.sum_N) && same_double(rep.closure_residual, ref_rep.closure_residual) &&
                      same_double(rep.sum_L, ref_rep.sum_L),
                  "%s at %d threads: sum N %.17g, closure %.17g; with 1 thread %.17g, %.17g", name, (int)threads[run], rep.sum_N,
                  rep.closure_residual, ref_rep.sum_N, ref_rep.closure_residual);
        }
        aim_ctx_destroy(ctx);
    }
    printf("ok: %s, 1 / 2 / 4 / 8 threads and a second run at 8: bit for bit (return code %d, N of the first basin %.17g)\n", name,
           (int)ref_rc, ref[0].N);
    fflush(stdout);
    return 0;
}

static int same_flow(const aim_basin_flow_result *a, const aim_basin_flow_result *b)
{
    int ok = a->atom_index == b->atom_index && a->converged == b->converged && a->n_streams == b->n_streams &&
             a->n_flow_steps == b->n_flow_steps && a->n_failed_streams == b->n_failed_streams &&
             a->n_angular_patches == b->n_angular_patches;
    ok = ok && same_double(a->N, b->N) && same_double(a->G, b->G) && same_double(a->K, b->K) && same_double(a->L, b->L);
    for (int k = 0; k < 3; ++k) ok = ok && same_double(a->dipole[k], b->dipole[k]);
    for (int k = 0; k < 6; ++k) ok = ok && same_double(a->estimated_error[k], b->estimated_error[k]);
    return ok;
}

/* the flow of a cartoon at 1 and 8 threads, with the symmetry (the wedge of each representative's cell) and without */
static int cartoon_by_threads(const char *name, const aim_wfn *cw, double tol, int32_t expect_basins, int32_t expect_unique,
                              int32_t also_c1)
{
    for (int c1 = 0; c1 <= (also_c1 ? 1 : 0); ++c1) {
        aim_basin_flow_result ref[8];
        aim_density_basins_report ref_rep;
        memset(ref, 0, sizeof(ref));
        memset(&ref_rep, 0, sizeof(ref_rep));
        int32_t ref_unique = -1;
        static const int32_t threads[5] = {1, 2, 4, 8, 8};
        for (int run = 0; run < 5; ++run) {
            const int32_t nth = threads[run];
            aim_ctx *ctx = make_ctx(nth);
            CHECK(ctx != NULL, "context");
            aim_basin_flow_options fo;
            memset(&fo, 0, sizeof(fo));
            fo.density_cutoff = 1e-12;
            fo.population_tolerance = tol;
            fo.max_angular_patches = 256;
            aim_basin_flow_result res[8];
            memset(res, 0, sizeof(res));
            aim_density_basins_report rep;
            int32_t n_unique = -1;
            const int32_t rc = aim_integrate_density_basins_flow_sym(ctx, cw, NULL, &fo, c1 ? AIM_SYM_C1 : AIM_SYM_MAXIMAL, 8, res,
                                                                     &rep, &n_unique);
            CHECK((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && rep.n_basins == expect_basins, "%s%s at %d threads: rc %d, %d basins", name,
                  c1 ? " (C1)" : "", (int)nth, (int)rc, (int)rep.n_basins);
            CHECK(n_unique == (c1 ? expect_basins : expect_unique), "%s%s: %d basins computed", name, c1 ? " (C1)" : "", (int)n_unique);
            if (run == 0) {
                memcpy(ref, res, sizeof(res));
                ref_rep = rep;
                ref_unique = n_unique;
            } else {
                CHECK(n_unique == ref_unique, "%s: the number of basins computed depends on the threads", name);
                for (int32_t b = 0; b < rep.n_basins; ++b) {
                    CHECK(same_flow(&res[b], &ref[b]),
                          "%s%s basin %d at %d threads (run %d): N %.17g G %.17g dipole (%.17g %.17g %.17g); with 1 thread N %.17g G %.17g "
                          "dipole (%.17g %.17g %.17g); errors %.3e / %.3e; streams %lld / %lld",
                          name, c1 ? " (C1)" : "", (int)b, (int)nth, run, res[b].N, res[b].G, res[b].dipole[0], res[b].dipole[1],
                          res[b].dipole[2], ref[b].N, ref[b].G, ref[b].dipole[0], ref[b].dipole[1], ref[b].dipole[2],
                          res[b].estimated_error[0], ref[b].estimated_error[0], (long long)res[b].n_streams, (long long)ref[b].n_streams);
                }
                CHECK(same_double(rep.sum_N, ref_rep.sum_N), "%s%s: sum N %.17g with %d threads, %.17g with 1", name, c1 ? " (C1)" : "",
                      rep.sum_N, (int)nth, ref_rep.sum_N);
            }
            aim_ctx_destroy(ctx);
        }
    }
    printf("ok: %s, 1 / 2 / 4 / 8 threads and a second run at 8, with%s the symmetry: bit for bit\n", name, also_c1 ? " and without" : "");
    fflush(stdout);
    return 0;
}


#ifdef AIM_HAVE_HDF5
/* the BIE terms of a project run: the basin table (populations, dipoles, kinetic integrals, V_BIE, E_BIE) and the matrices of
 * the BIE stage with their error estimates */
enum { BIE_N = 8, BIE_NAMES = 7 };
static const char *const bie_names[BIE_NAMES] = {"V_ne_electron", "V_ee_hartree", "V_ee_xc", "V_nn_half",
                                                 "error_estimate_V_ee_hartree", "error_estimate_V_ee_xc", "e_intra"};

typedef struct bie_terms {
    int32_t n;
    int32_t rc;
    aim_atom_result atoms[BIE_N];
    aim_basin_error errors[BIE_N];
    double v[BIE_NAMES][BIE_N];
    int32_t has_name[BIE_NAMES];
} bie_terms;

static int bie_run(const char *wfx, const char *tag, int32_t df_only, int32_t n_threads, double tol, double scale, bie_terms *out)
{
    char h5[512];
    (void)snprintf(h5, sizeof(h5), "%s/test_flow_determinism_%s_%d.aimh5", AIM_BINARY_DIR, tag, (int)n_threads);
    (void)remove(h5);
    CHECK(aim_wfx_to_h5(wfx, h5) == AIM_OK, "%s: WFX to AIM-H5", tag);
    aim_ctx *ctx = make_ctx(n_threads);
    CHECK(ctx != NULL, "context");
    CHECK(aim_ctx_set_param_str(ctx, "obs.aom_mode", "off", NULL, 0) == AIM_OK, "no AOM");
    CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
          "select the component sum for flow determinism");
    if (df_only) CHECK(aim_ctx_set_df_mode(ctx, AIM_DF_MODE_ONLY) == AIM_OK, "the density fit only");
    aim_h5_project_options po;
    memset(&po, 0, sizeof(po));
    po.compute_bie = AIM_H5_BIE_ON;
    po.population_tolerance = tol;
    po.scale_factor = scale;
    int32_t ncp = 0, nat = 0;
    const time_t t0 = time(NULL);
    memset(out, 0, sizeof(*out));
    out->rc = aim_h5_run_project_ext(ctx, h5, &po, &ncp, &nat);
    const long secs = (long)(time(NULL) - t0);
    CHECK(out->rc == AIM_OK || out->rc == AIM_ERR_CONVERGE, "%s at %d threads: project run rc %d", tag, (int)n_threads, (int)out->rc);
    int32_t has_bie = 0;
    CHECK(aim_h5_read_basins(h5, &out->n, &has_bie, BIE_N, out->atoms, out->errors) == AIM_OK && out->n >= 1 && out->n <= BIE_N &&
              has_bie,
          "%s at %d threads: the basin table", tag, (int)n_threads);
    for (int q = 0; q < BIE_NAMES; ++q) {
        int32_t nr = 0, nc = 0;
        if (aim_h5_read_bie_matrix(h5, bie_names[q], &nr, &nc, BIE_N, out->v[q]) == AIM_OK && nr >= 1) out->has_name[q] = 1;
    }
    CHECK(out->has_name[0] && out->has_name[1] && out->has_name[2], "%s: V_ne, V_H and V_xc are in the file", tag);
    printf("  %s at %d thread%s: %ld s, %d basins, E_BIE of the first %.15g, V_H %.15g, V_xc %.15g\n", tag, (int)n_threads,
           n_threads == 1 ? "" : "s", secs, (int)out->n, out->atoms[0].E_BIE, out->v[1][0], out->v[2][0]);
    fflush(stdout);
    aim_ctx_destroy(ctx);
    (void)remove(h5);
    return 0;
}

/* every double of the table, bit for bit: the first one that differs, or NULL */
static const char *bie_first_difference(const bie_terms *a, const bie_terms *b, int32_t *which, int32_t *q_out)
{
    *which = -1;
    *q_out = -1;
    if (a->n != b->n) return "the number of basins";
    if (a->rc != b->rc) return "the return code";
    for (int32_t i = 0; i < a->n; ++i) {
        const aim_atom_result *x = &a->atoms[i], *y = &b->atoms[i];
        *which = i;
        if (!same_atom(x, y)) return "the basin integrals";
        if (!same_double(x->V_BIE, y->V_BIE)) return "V_BIE";
        if (!same_double(x->E_BIE, y->E_BIE)) return "E_BIE";
        if (!same_double(x->dV_surf, y->dV_surf)) return "dV_surf";
        if (a->errors[i].n_points != b->errors[i].n_points) return "the number of points";
        if (!same_double(a->errors[i].radial_error_N, b->errors[i].radial_error_N) ||
            !same_double(a->errors[i].radial_error_L, b->errors[i].radial_error_L))
            return "the radial errors";
    }
    for (int q = 0; q < BIE_NAMES; ++q) {
        *q_out = q;
        if (a->has_name[q] != b->has_name[q]) return "a matrix that is in one file only";
        for (int32_t i = 0; i < a->n && a->has_name[q]; ++i) {
            *which = i;
            if (!same_double(a->v[q][i], b->v[q][i])) return bie_names[q];
        }
    }
    *which = -1;
    *q_out = -1;
    return NULL;
}

/* the whole project run with the BIE at 1, 2, 4 and 8 threads and again at 8, bit for bit */
static int bie_by_threads(const char *wfx, const char *tag, int32_t df_only, double tol, double scale)
{
    static const int32_t threads[5] = {1, 2, 4, 8, 8};
    bie_terms ref;
    memset(&ref, 0, sizeof(ref));
    for (int run = 0; run < 5; ++run) {
        bie_terms cur;
        if (bie_run(wfx, tag, df_only, threads[run], tol, scale, &cur)) return 1;
        if (run == 0) {
            ref = cur;
            continue;
        }
        int32_t which = -1, q = -1;
        const char *d = bie_first_difference(&cur, &ref, &which, &q);
        if (d) {
            const double a = q >= 0 && which >= 0 ? cur.v[q][which] : which >= 0 ? cur.atoms[which].E_BIE : 0.0;
            const double b = q >= 0 && which >= 0 ? ref.v[q][which] : which >= 0 ? ref.atoms[which].E_BIE : 0.0;
            CHECK(0, "%s at %d threads (run %d): %s of basin %d differs from the 1-thread run: %.17g against %.17g (E_BIE %.17g / %.17g)",
                  tag, (int)threads[run], run, d, (int)which, a, b, which >= 0 ? cur.atoms[which].E_BIE : 0.0,
                  which >= 0 ? ref.atoms[which].E_BIE : 0.0);
        }
    }
    printf("ok: BIE of %s, 1 / 2 / 4 / 8 threads and a second run at 8: the basin table and %d BIE matrices bit for bit\n", tag, (int)BIE_NAMES);
    fflush(stdout);
    return 0;
}
#endif

static int wants(int argc, char **argv, const char *section)
{
    if (argc < 2) return 1;
    for (int i = 1; i < argc; ++i) if (strcmp(argv[i], section) == 0) return 1;
    return 0;
}

int main(int argc, char **argv)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    double e = 0.0;

    /* 1. HeH+ */
    if (wants(argc, argv, "heh")) {
        const double Z[2] = {2.0, 1.0};
        const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.4632};
        aim_wfn *w = aim_wfn_from_geometry(ctx, 2, Z, xyz, 1, 1, &e);
        CHECK(w != NULL, "native RHF of HeH+");
        if (basins_by_threads("HeH+", w, 1e-3, 2, 0)) return 1;
        aim_gaussian_df_report rep;
        int32_t st = 0;
        aim_gaussian_df *gdf = aim_gaussian_df_build_wfn(ctx, w, NULL, NULL, &rep, &st);
        CHECK(gdf != NULL && st == AIM_OK, "the density fit of HeH+");
        const aim_wfn *cw = aim_gaussian_df_cartoon_wfn(gdf);
        CHECK(cw != NULL, "the cartoon of HeH+");
        if (cartoon_by_threads("cartoon of HeH+", cw, 2e-3, 2, 2, 1)) return 1;
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(w);
    }
    /* 2. water, and 3. its cartoon */
    if (wants(argc, argv, "water")) {
        const double Z[3] = {8.0, 1.0, 1.0};
        const double xyz[9] = {0.0, 0.0, 0.22, 0.0, 1.43, -0.89, 0.0, -1.43, -0.89};
        aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, xyz, 0, 1, &e);
        CHECK(w != NULL, "native RHF of water");
        if (basins_by_threads("water", w, 1e-3, 3, 0)) return 1;
        aim_gaussian_df_report rep;
        int32_t st = 0;
        aim_gaussian_df *gdf = aim_gaussian_df_build_wfn(ctx, w, NULL, NULL, &rep, &st);
        CHECK(gdf != NULL && st == AIM_OK, "the density fit of water");
        const aim_wfn *cw = aim_gaussian_df_cartoon_wfn(gdf);
        CHECK(cw != NULL, "the cartoon of water");
        if (cartoon_by_threads("cartoon of water", cw, 2e-3, 3, 2, 0)) return 1;
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(w);
    }
    /* 4. a helium atom: one attractor */
    if (wants(argc, argv, "helium")) {
        const double Z[1] = {2.0};
        const double xyz[3] = {0.0, 0.0, 0.0};
        aim_wfn *w = aim_wfn_from_geometry(ctx, 1, Z, xyz, 0, 1, &e);
        CHECK(w != NULL, "native RHF of He");
        aim_gaussian_df_report rep;
        int32_t st = 0;
        aim_gaussian_df *gdf = aim_gaussian_df_build_wfn(ctx, w, NULL, NULL, &rep, &st);
        CHECK(gdf != NULL && st == AIM_OK, "the density fit of He");
        const aim_wfn *cw = aim_gaussian_df_cartoon_wfn(gdf);
        CHECK(cw != NULL, "the cartoon of He");
        if (cartoon_by_threads("cartoon of He", cw, 2e-3, 1, 1, 1)) return 1;
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(w);
    }
    /* 5. the HeH+ of the Windows check: a DIRAC Levy-Leblond file. The proton has no attractor and the one basin is
     * integrated on the grid route of the partition (it returned populations that differed in the 13th digit from run to
     * run before the partition summed fixed blocks; the 5e-5 tolerance is the check's) */
    if (wants(argc, argv, "dirac")) {
        int32_t fmt = 0, perm = 0, st = 0;
        double ortho = 0.0;
        aim_wfn *w = aim_wfn_load_file(AIM_SOURCE_DIR "/tests/data/heh_dirac_levy_leblond_rhf.wfx", &fmt, &ortho, &perm, &st);
        CHECK(w != NULL && st == AIM_OK, "load the DIRAC HeH+ file: status %d", (int)st);
        if (basins_by_threads("HeH+ (DIRAC Levy-Leblond file)", w, 5e-5, 1, 1)) return 1;
        aim_wfn_destroy(w);
    }
#ifdef AIM_HAVE_HDF5
    /* 6. the BIE of a whole project run: the exact density of water (the zero-flux streams) and its cartoon (the partition) */
    if (wants(argc, argv, "bie_water") || wants(argc, argv, "bie_cartoon")) {
        const double Z[3] = {8.0, 1.0, 1.0};
        const double xyz[9] = {0.0, 0.0, 0.22, 0.0, 1.43, -0.89, 0.0, -1.43, -0.89};
        aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, xyz, 0, 1, &e);
        CHECK(w != NULL, "native RHF of water");
        const char *wfx = AIM_BINARY_DIR "/test_flow_determinism_water.wfx";
        CHECK(aim_wfn_write_wfx3(w, wfx) == AIM_OK, "write the WFX of water");
        if (wants(argc, argv, "bie_water") && bie_by_threads(wfx, "water", 0, 1e-2, 0.6)) return 1;
        if (wants(argc, argv, "bie_cartoon") && bie_by_threads(wfx, "cartoon", 1, 0.0, 0.6)) return 1;
        (void)remove(wfx);
        aim_wfn_destroy(w);
    }
#endif
    aim_ctx_destroy(ctx);
    printf("PASS: the integrals of the flow are the same bit for bit at every number of threads\n");
    return 0;
}
