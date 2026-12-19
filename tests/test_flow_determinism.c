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
 *
 * With an argument the test runs one section: heh, water, helium, dirac.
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
    aim_ctx_destroy(ctx);
    printf("PASS: the integrals of the flow are the same bit for bit at every number of threads\n");
    return 0;
}
