/*
 * test_bie_sector.c -- the scalar BIE on each basin's sector samples, weighted by the images they stand for.
 *
 * The flow used to push the 2^n mirror images of every sector sample, and a copy of the representative's samples for
 * every basin that is the image of another, to every sink. The scalar BIE integrates scalar invariants of the stabilizer
 * with the points as targets only, so it takes the sector once, each sample with the weight of its images, and copies
 * the values of an image basin. The four-component route uses the points as sources and keeps the full set.
 *
 *   1. the flow, water / ammonia / methane, a sink that folds and one that does not: the folded sink gets 1/fold of the
 *      points of every basin the flow integrated, fold being the order of the stabilizer the basin's wedge is the
 *      fundamental domain of (water O 1/4, H 1/2; ammonia N 1/6, H 1/2; methane C 1/8, H 1/6) and none of an image
 *      basin; the contract carries the flow's own map and the images each sample stands for; the sum of w rho is the
 *      population N with and without folding (the run-time weight check).
 *   2. the guard of the stage that consumes the map: a basin with a population, no samples and no representative is
 *      refused, never given zero potentials; a basin without electrons is not; an out-of-range or chained map is
 *      ignored; without a map every basin must have its own samples.
 *   3. the project runs, folded and not (basin.bie_sector_fold): n_points is that of the full set over the fold; V_ne, V_H, V_xc
 *      and E_BIE of every basin agree (1e-8 relative for the direct and exact paths, the reported error estimate for the
 *      quadratic one); N and G are the same numbers; a C1 run has no fold and is identical in both modes.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"
#ifdef AIM_HAVE_HDF5
#  include "aim_h5_internal.h"
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

typedef struct { const char *name; int32_t n; double Z[8]; double xyz[24]; } molecule;

/* ammonia: C3 axis along z, hydrogen 1 in the xz plane, so the one coordinate mirror is y = 0; the hydrogens are placed
 * at 120 degrees with the full precision of the sines, which the group detection at 1e-7 bohr requires */
#define AMMONIA_RHO 1.7730
#define AMMONIA_Z (-0.7156)
#define AMMONIA_COS (-0.5)
#define AMMONIA_SIN 0.86602540378443864676
static const molecule k_mol[3] = {
    {"water", 3, {8.0, 1.0, 1.0}, {0.0, 0.0, 0.22, 1.43, 0.0, -0.89, -1.43, 0.0, -0.89}},
    {"ammonia", 4, {7.0, 1.0, 1.0, 1.0},
     {0.0, 0.0, 0.0, AMMONIA_RHO, 0.0, AMMONIA_Z, AMMONIA_RHO * AMMONIA_COS, AMMONIA_RHO * AMMONIA_SIN, AMMONIA_Z,
      AMMONIA_RHO * AMMONIA_COS, -AMMONIA_RHO * AMMONIA_SIN, AMMONIA_Z}},
    /* tetrahedron on the cube diagonals: its mirrors are x = +-y, y = +-z, z = +-x, no coordinate plane */
    {"methane", 5, {6.0, 1.0, 1.0, 1.0, 1.0},
     {0.0, 0.0, 0.0, 1.2, 1.2, 1.2, 1.2, -1.2, -1.2, -1.2, 1.2, -1.2, -1.2, -1.2, 1.2}}
};

/* a sink that keeps what the flow gives it: points and sum of w, w rho per basin */
typedef struct {
    const aim_wfn *wfn;
    int32_t n_basins;
    int64_t n_pts[16];
    double sum_w[16], sum_wrho[16];
    double *scr;
} sink_state;

static int32_t test_sink(int32_t basin_idx, int32_t atom_idx, int32_t tid, aim_int n_pts, const double *xyz,
                         const double *wts, void *user)
{
    (void)atom_idx; (void)tid;
    sink_state *st = (sink_state *)user;
    if (basin_idx < 0 || basin_idx >= 16) return AIM_ERR_RANGE;
    for (aim_int i = 0; i < n_pts; ++i) {
        double rho = 0.0, g[3], H[9], lap, G, K;
        aim_eval_density_point_buf(st->wfn, xyz + 3 * i, 0, st->scr, &rho, g, H, &lap, &G, &K);
        st->sum_w[basin_idx] += wts[i];
        st->sum_wrho[basin_idx] += wts[i] * rho;
    }
    st->n_pts[basin_idx] += (int64_t)n_pts;
    return AIM_OK;
}

static int32_t sink_threadsafe(int32_t basin_idx, int32_t atom_idx, int32_t tid, aim_int n_pts, const double *xyz,
                               const double *wts, void *user)
{
    /* the flow may call the sink from several threads: serialize on one lock-free accumulation per call */
    static volatile int lock = 0;
    while (__sync_lock_test_and_set(&lock, 1)) { }
    const int32_t rc = test_sink(basin_idx, atom_idx, tid, n_pts, xyz, wts, user);
    __sync_lock_release(&lock);
    return rc;
}

static int run_flow(const molecule *m, int32_t sym_off, int32_t folded, sink_state *st, aim_flow_sink_contract *contract,
                    int32_t *arrays, aim_basin_flow_result *fb, aim_density_basins_report *rep)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    if (sym_off) CHECK(aim_ctx_set_param_str(ctx, "sym.mode", "off", NULL, 0) == AIM_OK, "sym.mode off");
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, m->n, m->Z, m->xyz, 0, 1, &e);
    CHECK(w != NULL, "native RHF of %s", m->name);
    memset(st, 0, sizeof(*st));
    st->wfn = w;
    st->scr = (double *)calloc((size_t)w->nao * 10u + 64u, sizeof(double));
    CHECK(st->scr != NULL, "scratch");
    memset(contract, 0, sizeof(*contract));
    contract->sector_folded = folded;
    contract->capacity = 16;
    contract->representative = arrays;
    contract->operation_index = arrays + 16;
    contract->fold = arrays + 32;
    const aim_basin_flow_options fo = {1e-10, 2e-5, 1e-2, 256, 96};
    const int32_t rc = aim_integrate_wfn_basins_flow_sampled_contract(
        ctx, w, NULL, &fo, 16, fb, rep, sink_threadsafe, st, 1.0, contract);
    CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "%s flow: rc %d", m->name, (int)rc);
    free(st->scr);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return 0;
}

int main(void)
{
    /* --- 1. the flow --------------------------------------------------------------------------------------------- */
    static const int expect_ratio[3][5] = {{4, 2, 2, 0, 0}, {6, 2, 2, 2, 0}, {8, 6, 6, 6, 6}};
    for (int im = 0; im < 3; ++im) {
        const molecule *m = &k_mol[im];
        sink_state full, fold;
        aim_flow_sink_contract cfull, cfold;
        int32_t afull[48], afold[48];
        aim_basin_flow_result bfull[16], bfold[16];
        aim_density_basins_report rfull, rfold;
        if (run_flow(m, 0, 0, &full, &cfull, afull, bfull, &rfull)) return 1;
        if (run_flow(m, 0, 1, &fold, &cfold, afold, bfold, &rfold)) return 1;
        const int32_t nb = rfull.n_basins;
        CHECK(nb == m->n && rfold.n_basins == nb, "%s: %d basins", m->name, (int)nb);
        CHECK(cfull.map_valid && cfold.map_valid && cfull.n_basins == nb && cfold.n_basins == nb,
              "%s: the flow writes its map", m->name);
        for (int32_t b = 0; b < nb; ++b) {
            CHECK(cfull.representative[b] == cfold.representative[b] && cfull.operation_index[b] == cfold.operation_index[b],
                  "%s basin %d: the map does not depend on the sink", m->name, (int)b);
            const int32_t rep = cfold.representative[b];
            CHECK(rep >= 0 && rep <= b && cfold.representative[rep] == rep, "%s basin %d: representative %d", m->name, (int)b,
                  (int)rep);
            if (rep != b) {
                CHECK(fold.n_pts[b] == 0, "%s basin %d is the image of %d and gets %lld samples when folded", m->name, (int)b,
                      (int)rep, (long long)fold.n_pts[b]);
                CHECK(full.n_pts[b] == full.n_pts[rep], "%s basin %d: the full set carries %lld images, its representative %lld",
                      m->name, (int)b, (long long)full.n_pts[b], (long long)full.n_pts[rep]);
                CHECK(bfull[b].N == bfull[rep].N && bfold[b].N == bfold[rep].N, "%s basin %d: partner results are copied", m->name,
                      (int)b);
                continue;
            }
            const int64_t ratio_n = full.n_pts[b] / (fold.n_pts[b] > 0 ? fold.n_pts[b] : 1);
            CHECK(fold.n_pts[b] > 0 && full.n_pts[b] == ratio_n * fold.n_pts[b],
                  "%s basin %d: %lld points of the full set, %lld folded", m->name, (int)b, (long long)full.n_pts[b],
                  (long long)fold.n_pts[b]);
            CHECK(ratio_n == cfold.fold[b] && cfull.fold[b] == 1,
                  "%s basin %d: fold %d in the contract, points %lld / %lld", m->name, (int)b, (int)cfold.fold[b],
                  (long long)full.n_pts[b], (long long)fold.n_pts[b]);
            if (b < 5 && expect_ratio[im][b] > 0) {
                CHECK(ratio_n == expect_ratio[im][b], "%s basin %d: the sector holds 1/%lld of the points, expected 1/%d",
                      m->name, (int)b, (long long)ratio_n, expect_ratio[im][b]);
            }
            /* the weight check: the weights integrate the density to the population, folded or not */
            /* the sum and N are one integral with two evaluations of the density: 5e-7 to 1e-5 relative at this tolerance,
             * against the 25 to 100 percent of a missing image (the stage's own check is 1e-3) */
            const double n_tol = 1e-4 * fmax(1.0, bfull[b].N);
            CHECK(fabs(fold.sum_wrho[b] - bfold[b].N) < n_tol && fabs(full.sum_wrho[b] - bfull[b].N) < n_tol,
                  "%s basin %d: sum w rho %.9f folded, %.9f full, N %.9f (tolerance %.1e)", m->name, (int)b, fold.sum_wrho[b],
                  full.sum_wrho[b], bfold[b].N, n_tol);
            CHECK(fabs(fold.sum_w[b] - full.sum_w[b]) < 1e-9 * fabs(full.sum_w[b]) + 1e-12,
                  "%s basin %d: the weights sum to %.12f folded and %.12f full", m->name, (int)b, fold.sum_w[b], full.sum_w[b]);
            printf("%s basin %d: points %lld -> %lld (1/%d), sum w rho %.9f vs N %.9f\n", m->name, (int)b,
                   (long long)full.n_pts[b], (long long)fold.n_pts[b], (int)ratio_n, fold.sum_wrho[b], bfold[b].N);
            fflush(stdout);
        }
    }
    printf("ok: the flow\n");

    /* --- 1b. no symmetry: nothing to fold, the full set, the identity map -------------------------------------- */
    {
        sink_state st;
        aim_flow_sink_contract c;
        int32_t arr[48];
        aim_basin_flow_result fb[16];
        aim_density_basins_report rp;
        if (run_flow(&k_mol[0], 1, 1, &st, &c, arr, fb, &rp)) return 1;
        CHECK(c.map_valid && c.n_basins == 3, "C1: map");
        for (int32_t b = 0; b < 3; ++b) {
            CHECK(c.representative[b] == b && c.operation_index[b] == 0 && c.fold[b] == 1 && st.n_pts[b] > 0,
                  "C1 water basin %d: every basin integrated, none folded", (int)b);
        }
    }
    printf("ok: --symmetry off\n");

#ifdef AIM_HAVE_HDF5
    /* --- 2. the guard of the HDF5 project's consumer ---------------------------------------------------------- */
    {
        int32_t rep_arr[4] = {0, 1, 1, 3}, op_arr[4] = {0, 0, 1, 0}, fold_arr[4] = {1, 2, 1, 1};
        aim_flow_sink_contract c;
        memset(&c, 0, sizeof(c));
        c.capacity = 4; c.representative = rep_arr; c.operation_index = op_arr; c.fold = fold_arr;
        c.n_basins = 4; c.map_valid = 1;
        const double pop[4] = {7.9, 0.55, 0.55, 0.0};
        size_t pts[4] = {100u, 40u, 0u, 0u};
        int32_t rep[4], n_bad = -1;
        uint8_t bad[4];
        /* a mapped image without samples is fine; a basin without electrons and without samples is fine */
        CHECK(aim_h5_1c_bie_resolve_map(&c, 4, pop, pts, rep, bad, &n_bad) == AIM_OK && n_bad == 0 &&
                  rep[2] == 1 && rep[1] == 1 && rep[3] == 3 && !bad[0] && !bad[1] && !bad[2] && !bad[3],
              "the map copies an image from its representative");
        /* the same samples with no map: the image has a population and no samples and nobody to copy from */
        c.map_valid = 0;
        CHECK(aim_h5_1c_bie_resolve_map(&c, 4, pop, pts, rep, bad, &n_bad) == AIM_ERR_CONVERGE && n_bad == 1 && bad[2] &&
                  rep[2] == 2, "an image without samples and without a map is refused (n_bad %d)", (int)n_bad);
        CHECK(aim_h5_1c_bie_resolve_map(NULL, 4, pop, pts, rep, bad, &n_bad) == AIM_ERR_CONVERGE && bad[2],
              "no contract: refused as well");
        /* a map that does not cover the basins is not used */
        c.map_valid = 1; c.n_basins = 3;
        CHECK(aim_h5_1c_bie_resolve_map(&c, 4, pop, pts, rep, bad, &n_bad) == AIM_ERR_CONVERGE && bad[2],
              "a map of another length is not used");
        /* a representative that is itself the image of another, or above the basin, is not followed */
        c.n_basins = 4;
        rep_arr[2] = 3; rep_arr[3] = 0;
        CHECK(aim_h5_1c_bie_resolve_map(&c, 4, pop, pts, rep, bad, &n_bad) == AIM_ERR_CONVERGE && rep[2] == 2 && bad[2],
              "a representative above the basin is not followed");
        rep_arr[0] = 0; rep_arr[1] = 0; rep_arr[2] = 1; rep_arr[3] = 3; /* 2 -> 1 -> 0 */
        CHECK(aim_h5_1c_bie_resolve_map(&c, 4, pop, pts, rep, bad, &n_bad) == AIM_ERR_CONVERGE && rep[2] == 2 && bad[2],
              "a chained map is not followed");
        /* a representative without samples is the one that is refused, with its images */
        rep_arr[0] = 0; rep_arr[1] = 1; rep_arr[2] = 1; rep_arr[3] = 3;
        pts[1] = 0u;
        CHECK(aim_h5_1c_bie_resolve_map(&c, 4, pop, pts, rep, bad, &n_bad) == AIM_ERR_CONVERGE && n_bad == 1 && bad[1] && !bad[2],
              "the representative without samples is refused");
    }
    printf("ok: the guard\n");
#else
    printf("skip: the BIE map consumer requires HDF5 project support\n");
#endif

#ifdef AIM_HAVE_HDF5
    /* --- 3. project runs, folded and full ---------------------------------------------------------------------- */
    for (int im = 0; im < 2; ++im) { /* water and ammonia: methane has no sector, and its images are the same copies in both modes */
        const molecule *m = &k_mol[im];
        for (int sym_off = 0; sym_off < 2; ++sym_off) {
            if (im > 0 && sym_off) continue; /* the C1 identity is shown on water */
            char wfx[512], h5[2][512];
            snprintf(wfx, sizeof(wfx), "%s/test_bie_sector_%s.wfx", AIM_BINARY_DIR, m->name);
            aim_ctx *ctx0 = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
            double e = 0.0;
            aim_wfn *w = aim_wfn_from_geometry(ctx0, m->n, m->Z, m->xyz, 0, 1, &e);
            CHECK(w != NULL && aim_wfn_write_wfx3(w, wfx) == AIM_OK, "%s WFX", m->name);
            aim_wfn_destroy(w);
            aim_ctx_destroy(ctx0);
            int32_t nbas[2] = {0, 0};
            aim_atom_result at[2][16];
            aim_basin_error er[2][16];
            double v[2][3][16], ev[2][2][16];
            for (int fold = 0; fold < 2; ++fold) {
                snprintf(h5[fold], sizeof(h5[fold]), "%s/test_bie_sector_%s_%d%d.aimh5", AIM_BINARY_DIR, m->name, sym_off, fold);
                CHECK(aim_wfx_to_h5(wfx, h5[fold]) == AIM_OK, "%s H5", m->name);
                aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
                CHECK(aim_ctx_set_param_f64(ctx, "basin.population_tolerance", 1e-2) == AIM_OK, "tolerance");
                CHECK(aim_ctx_set_param_str(ctx, "basin.bie_sector_fold", fold ? "on" : "off", NULL, 0) == AIM_OK, "fold param");
                CHECK(aim_ctx_set_param_str(ctx, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
                      "select the component sum for sector-fold parity");
                if (sym_off) CHECK(aim_ctx_set_param_str(ctx, "sym.mode", "off", NULL, 0) == AIM_OK, "sym.mode off");
                aim_h5_project_options po;
                memset(&po, 0, sizeof(po));
                po.compute_bie = AIM_H5_BIE_ON;
                po.scale_factor = 0.5;
                int32_t ncp = 0, nat = 0;
                const int32_t rc = aim_h5_run_project_ext(ctx, h5[fold], &po, &ncp, &nat);
                CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "%s fold %d: rc %d", m->name, fold, (int)rc);
                aim_ctx_destroy(ctx);
                int32_t n = 0, has_bie = 0;
                CHECK(aim_h5_read_basins(h5[fold], &n, &has_bie, 16, at[fold], er[fold]) == AIM_OK && n == m->n && has_bie,
                      "%s fold %d: read the basins", m->name, fold);
                nbas[fold] = n;
                static const char *const names[5] = {"V_ne_electron", "V_ee_hartree", "V_ee_xc", "error_estimate_V_ee_hartree",
                                                     "error_estimate_V_ee_xc"};
                for (int q = 0; q < 5; ++q) {
                    int32_t r = 0, c = 0;
                    double *dst = q < 3 ? v[fold][q] : ev[fold][q - 3];
                    CHECK(aim_h5_read_bie_matrix(h5[fold], names[q], &r, &c, 16, dst) == AIM_OK && (r == n || c == n),
                          "%s fold %d: read %s", m->name, fold, names[q]);
                }
            }
            for (int32_t b = 0; b < nbas[0]; ++b) {
                const aim_atom_result *a0 = &at[0][b], *a1 = &at[1][b];
                CHECK(a0->N == a1->N && a0->G == a1->G && a0->K == a1->K,
                      "%s basin %d: N, G, K are those of the same flow (%.12f / %.12f)", m->name, (int)b, a0->N, a1->N);
                const int64_t np0 = er[0][b].n_points, np1 = er[1][b].n_points;
                if (sym_off) {
                    CHECK(np0 == np1, "%s C1 basin %d: %lld vs %lld points", m->name, (int)b, (long long)np0, (long long)np1);
                } else {
                    CHECK(np1 > 0 && np0 % np1 == 0 && np0 / np1 >= 1 && np0 / np1 <= 24,
                          "%s basin %d: %lld points before, %lld after", m->name, (int)b, (long long)np0, (long long)np1);
                    if (im == 0 && b < 3) {
                        CHECK(np0 / np1 == (b == 0 ? 4 : 2), "%s basin %d: points %lld -> %lld", m->name, (int)b, (long long)np0,
                              (long long)np1);
                    }
                }
                for (int q = 0; q < 3; ++q) {
                    const double x0 = v[0][q][b], x1 = v[1][q][b];
                    double tol = 1e-8 * fmax(1.0, fabs(x0));
                    if (q > 0) {
                        const double e0 = ev[0][q - 1][b], e1 = ev[1][q - 1][b];
                        const double es = (isfinite(e0) ? e0 : 0.0) + (isfinite(e1) ? e1 : 0.0);
                        if (es > 0.0) tol = fmax(tol, 3.0 * es);
                    }
                    CHECK(fabs(x0 - x1) <= tol, "%s basin %d %s: %.12f full vs %.12f folded (tolerance %.2e)", m->name, (int)b,
                          q == 0 ? "V_ne" : q == 1 ? "V_H" : "V_xc", x0, x1, tol);
                }
                const double etol = 1e-8 * fmax(1.0, fabs(a0->E_BIE)) +
                                    3.0 * ((isfinite(ev[0][0][b]) ? ev[0][0][b] : 0.0) + (isfinite(ev[1][0][b]) ? ev[1][0][b] : 0.0) +
                                           (isfinite(ev[0][1][b]) ? ev[0][1][b] : 0.0) + (isfinite(ev[1][1][b]) ? ev[1][1][b] : 0.0));
                CHECK(fabs(a0->E_BIE - a1->E_BIE) <= etol, "%s basin %d: E_BIE %.12f vs %.12f (tolerance %.2e)", m->name, (int)b,
                      a0->E_BIE, a1->E_BIE, etol);
                printf("%s%s basin %d: points %lld -> %lld, E_BIE %.9f vs %.9f, V_ne %.9f vs %.9f\n", m->name, sym_off ? " (C1)" : "",
                       (int)b, (long long)np0, (long long)np1, a0->E_BIE, a1->E_BIE, v[0][0][b], v[1][0][b]);
                fflush(stdout);
            }
        }
    }
    printf("ok: the project runs\n");
#else
    printf("skip: no HDF5, no project runs\n");
#endif
    printf("PASS: scalar BIE on sector samples\n");
    return 0;
}
