/*
 * test_sym_pairs.c -- pair terms from the pair orbits of the certified group
 *
 *   1. NMR J(A,B) of water, ammonia and methane: the reduced coupling tensors of the pairs that the group maps onto each other
 *      are those of one representative rotated by the operation (R K R^T, transposed when the operation exchanges the two
 *      nuclei) and the isotropic basin terms are those of the representative on the image basins, so one pair of each orbit is
 *      computed (the DSO integral over the whole grid and the traces over every basin are done for it only) and the others are
 *      copied. The tensors that come from the response and no grid (PSO, FC, SD, FC x SD) equal those of the run of every
 *      pair (obs.partner_rotation off) and of --symmetry off to rounding; the sums over the grid (DSO, the terms of each
 *      basin) agree to the quadrature error, which the run without symmetry, on another grid, shows to be of the same size.
 *   2. the four-component delta(A,B) and lambda(A) of a closed-shell Kramers pair on three atoms in the C2v arrangement of
 *      water: F(A, B) summed for one basin pair of each orbit and copied to the others equals the sum over every pair.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"
#include "aim_test_4c_fixture.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

typedef struct mol {
    const char *name;
    int32_t n;
    double Z[8];
    double xyz[24];
    int32_t n_unique_pairs;
} mol;

static const mol MOLS[] = {
    {"water", 3, {8, 1, 1}, {0.0, 0.0, 0.22, 1.43, 0.0, -0.89, -1.43, 0.0, -0.89}, 2},
    {"ammonia", 4, {7, 1, 1, 1},
     {0.0, 0.0, 0.2, 1.7, 0.0, -0.5, -0.85, 1.47224318643355, -0.5, -0.85, -1.47224318643355, -0.5}, 2},
    {"methane", 5, {6, 1, 1, 1, 1},
     {0.0, 0.0, 0.0, 1.1836, 1.1836, 1.1836, -1.1836, -1.1836, 1.1836, -1.1836, 1.1836, -1.1836, 1.1836, -1.1836, -1.1836}, 2},
};

static double max_diff(const double *a, const double *b, int n)
{
    double m = 0.0;
    for (int i = 0; i < n; ++i) {
        const double d = fabs(a[i] - b[i]);
        if (!(d <= m)) m = d;
    }
    return m;
}

typedef enum {
    SYM_PAIR_MODE_OK = 0,
    SYM_PAIR_MODE_CONTEXT,
    SYM_PAIR_MODE_WFN,
    SYM_PAIR_MODE_QUAD_PARAM,
    SYM_PAIR_MODE_PARAM,
    SYM_PAIR_MODE_MEMORY,
    SYM_PAIR_MODE_CALL
} sym_pair_mode_error;

typedef struct {
    sym_pair_mode_error error;
    int32_t rc;
    int32_t n_pairs;
    int64_t computed;
    aim_nmr_j_pair_result *pairs;
    double *basin_iso;
} sym_pair_mode_result;

typedef struct {
    sym_pair_mode_result modes[3];
} sym_pair_molecule_result;

static void compute_j_pair_mode(const mol *m, int mode, int32_t backend, int32_t n_threads,
                                sym_pair_mode_result *result)
{
    const int32_t nat = m->n, n_pairs = nat * (nat - 1) / 2, max_b = nat + 4;
    aim_ctx *ctx = aim_ctx_create(backend, n_threads);
    if (!ctx) {
        result->error = SYM_PAIR_MODE_CONTEXT;
        return;
    }
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, m->n, m->Z, m->xyz, 0, 1, &e);
    if (!w) {
        result->error = SYM_PAIR_MODE_WFN;
        aim_ctx_destroy(ctx);
        return;
    }
    if (aim_ctx_set_param_f64(ctx, "quad.tol", 1e-3) != AIM_OK) {
        result->error = SYM_PAIR_MODE_QUAD_PARAM;
        goto done;
    }
    if (mode == 1 && aim_ctx_set_param_str(ctx, "obs.partner_rotation", "off", NULL, 0) != AIM_OK) {
        result->error = SYM_PAIR_MODE_PARAM;
        goto done;
    }
    if (mode == 2 && aim_ctx_set_param_str(ctx, "sym.mode", "off", NULL, 0) != AIM_OK) {
        result->error = SYM_PAIR_MODE_PARAM;
        goto done;
    }
    result->pairs = (aim_nmr_j_pair_result *)calloc((size_t)n_pairs, sizeof(*result->pairs));
    result->basin_iso = (double *)calloc((size_t)n_pairs * (size_t)max_b, sizeof(*result->basin_iso));
    if (!result->pairs || !result->basin_iso) {
        result->error = SYM_PAIR_MODE_MEMORY;
        free(result->pairs);
        free(result->basin_iso);
        result->pairs = NULL;
        result->basin_iso = NULL;
        goto done;
    }
    aim_nmr_j_report rep = {0};
    result->rc = aim_eval_nmr_j_coupling(ctx, w, NULL, n_pairs, max_b, result->pairs, result->basin_iso, &rep);
    result->n_pairs = rep.n_pairs;
    if (result->rc != AIM_OK || rep.n_pairs != n_pairs) {
        result->error = SYM_PAIR_MODE_CALL;
        goto done;
    }
    result->computed = aim_sym_work_count(ctx, AIM_SYM_WORK_PAIRS);

done:
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
}

static int test_j_pairs(const mol *m, sym_pair_molecule_result *runs)
{
    /* Every mode owns a separate context and wavefunction: aim_eval_nmr_j_coupling changes its wavefunction argument. */
    const int32_t nat = m->n, n_pairs = nat * (nat - 1) / 2, max_b = nat + 4;
    aim_nmr_j_pair_result *pr[3];
    double *pb[3];
    int64_t computed[3];
    static const char *const labels[3] = {"pair orbits", "every pair", "--symmetry off"};
    for (int mode = 0; mode < 3; ++mode) {
        const sym_pair_mode_result *run = &runs->modes[mode];
        if (run->error == SYM_PAIR_MODE_CONTEXT) CHECK(0, "context");
        if (run->error == SYM_PAIR_MODE_WFN) CHECK(0, "%s: native RHF", m->name);
        if (run->error == SYM_PAIR_MODE_QUAD_PARAM) CHECK(0, "quad.tol");
        if (run->error == SYM_PAIR_MODE_PARAM) CHECK(0, "param");
        if (run->error == SYM_PAIR_MODE_MEMORY)
            CHECK(0, "%s, %s: allocate pair results", m->name, labels[mode]);
        CHECK(run->rc == AIM_OK && run->n_pairs == n_pairs, "%s, %s: J coupling rc %d", m->name, labels[mode], (int)run->rc);
        pr[mode] = run->pairs;
        pb[mode] = run->basin_iso;
        computed[mode] = run->computed;
    }
    /* The tensors that come from the response and no grid (FC, SD, FC x SD, PSO) are copied exactly: the pair orbits, every pair
     * and the run without symmetry agree to rounding. The DSO tensor and the terms of each basin are sums over the quadrature
     * grid, which a copy makes exactly symmetric where the angular rule is not (a three-fold axis): they agree to the
     * quadrature error, which the run without symmetry (a different grid) shows to be of the same size. */
    double d_free = 0.0, d_free_c1 = 0.0, d_grid = 0.0, d_grid_c1 = 0.0, d_basin = 0.0, d_basin_c1 = 0.0, scale = 0.0;
    for (int p = 0; p < n_pairs; ++p) {
        const aim_nmr_j_pair_result *a = &pr[0][p], *b = &pr[1][p], *c = &pr[2][p];
        CHECK(a->atom_a == b->atom_a && a->atom_b == b->atom_b, "pair order");
        const double *ta[6] = {a->J_dso_hz, a->J_pso_hz, a->J_fc_hz, a->J_sd_hz, a->J_fc_sd_cross_hz, a->J_total_hz};
        const double *tb[6] = {b->J_dso_hz, b->J_pso_hz, b->J_fc_hz, b->J_sd_hz, b->J_fc_sd_cross_hz, b->J_total_hz};
        const double *tc[6] = {c->J_dso_hz, c->J_pso_hz, c->J_fc_hz, c->J_sd_hz, c->J_fc_sd_cross_hz, c->J_total_hz};
        for (int t = 0; t < 6; ++t) {
            for (int i = 0; i < 9; ++i) if (fabs(ta[t][i]) > scale) scale = fabs(ta[t][i]);
            const double d_ab = max_diff(ta[t], tb[t], 9), d_ac = max_diff(ta[t], tc[t], 9);
            if (t == 1 || t == 2 || t == 3 || t == 4) { /* PSO, FC, SD, FC x SD */
                if (d_ab > d_free) d_free = d_ab;
                if (d_ac > d_free_c1) d_free_c1 = d_ac;
            } else { /* DSO, total */
                if (d_ab > d_grid) d_grid = d_ab;
                if (d_ac > d_grid_c1) d_grid_c1 = d_ac;
            }
        }
        const double sb[3] = {fabs(a->J_iso_hz - b->J_iso_hz), fabs(a->J_intra_ab_iso_hz - b->J_intra_ab_iso_hz),
                              fabs(a->J_bridge_other_iso_hz - b->J_bridge_other_iso_hz)};
        const double sc[3] = {fabs(a->J_iso_hz - c->J_iso_hz), fabs(a->J_intra_ab_iso_hz - c->J_intra_ab_iso_hz),
                              fabs(a->J_bridge_other_iso_hz - c->J_bridge_other_iso_hz)};
        for (int i = 0; i < 3; ++i) { if (sb[i] > d_basin) d_basin = sb[i]; if (sc[i] > d_basin_c1) d_basin_c1 = sc[i]; }
    }
    {
        const double e_ab = max_diff(pb[0], pb[1], n_pairs * max_b), e_ac = max_diff(pb[0], pb[2], n_pairs * max_b);
        if (e_ab > d_basin) d_basin = e_ab;
        if (e_ac > d_basin_c1) d_basin_c1 = e_ac;
    }
    printf("%s J(A,B) in Hz (largest tensor element %.1f): response tensors (PSO, FC, SD, FC x SD) pair orbits vs every pair %.1e, "
           "vs --symmetry off %.1e; grid sums (DSO, total) %.1e, %.1e; basin terms %.1e, %.1e; pairs computed: %lld, %lld, %lld of %d\n",
           m->name, scale, d_free, d_free_c1, d_grid, d_grid_c1, d_basin, d_basin_c1, (long long)computed[0], (long long)computed[1],
           (long long)computed[2], (int)n_pairs);
    CHECK(d_free < 1e-8 && d_free_c1 < 1e-8, "%s: the response tensors of the copied pairs differ: %.3e %.3e", m->name, d_free,
          d_free_c1);
    CHECK(d_grid < 2.0 * d_grid_c1 + 1e-8 && d_basin < 2.0 * d_basin_c1 + 1e-8,
          "%s: the grid sums of the copied pairs differ by more than the quadrature error: %.3e (%.3e), %.3e (%.3e)", m->name,
          d_grid, d_grid_c1, d_basin, d_basin_c1);
    CHECK(computed[0] == m->n_unique_pairs && computed[1] == n_pairs && computed[2] == n_pairs,
          "%s: pairs computed %lld (expected %d unique of %d)", m->name, (long long)computed[0], (int)m->n_unique_pairs, (int)n_pairs);
    return 0;
}

static void compute_j_pair_modes(sym_pair_molecule_result results[3], int32_t workers)
{
#ifdef _OPENMP
    const int32_t outer_workers = workers < 9 ? workers : 9;
    int task;
#pragma omp parallel for schedule(dynamic, 1) num_threads(outer_workers)
    for (task = 0; task < 9; ++task) {
        const int32_t im = task / 3;
        const int mode = task % 3;
        compute_j_pair_mode(&MOLS[im], mode, AIM_EXEC_SERIAL, 1, &results[im].modes[mode]);
    }
#else
    for (int32_t im = 0; im < 3; ++im)
        for (int mode = 0; mode < 3; ++mode)
            compute_j_pair_mode(&MOLS[im], mode, AIM_EXEC_OSTHREAD, workers, &results[im].modes[mode]);
#endif
}

static int test_4c_delta(int32_t n_threads)
{
    char path[512];
    snprintf(path, sizeof(path), "%s/test_sym_pairs_c2v_closed.wfx", AIM_BINARY_DIR);
    CHECK(aim_test_write_4c_c2v(path, 0) == 0, "write the closed-shell fixture");
    int32_t st = 0;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
    CHECK(d != NULL && st == AIM_OK, "load the closed-shell fixture: %d", (int)st);
    remove(path);
    aim_cp_search_options copt = {1e-8, 0.0, 0, 0};
    aim_basin_flow_options fopt = {1e-8, 1e-5, 1e-3, 128, 32};
    double delta[2][9];
    aim_4c_atom_bie atoms[2][4];
    aim_4c_bie_report rep[2];
    int64_t sums[2];
    for (int mode = 0; mode < 2; ++mode) { /* the pair orbits, and every pair */
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, n_threads);
        CHECK(ctx != NULL, "context");
        if (mode == 1) CHECK(aim_ctx_set_param_str(ctx, "obs.partner_rotation", "off", NULL, 0) == AIM_OK, "param");
        aim_4c_bie_options iopt = {AIM_4C_BIE_COULOMB | AIM_4C_BIE_AOM, 0, AIM_SYM_MAXIMAL, NULL, &copt, &fopt};
        memset(atoms[mode], 0, sizeof(atoms[mode]));
        memset(delta[mode], 0, sizeof(delta[mode]));
        memset(&rep[mode], 0, sizeof(rep[mode]));
        const int32_t rc = aim_wfx_4c_bie(ctx, d, &iopt, 4, atoms[mode], delta[mode], &rep[mode]);
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "4c BIE (mode %d): rc %d", mode, (int)rc);
        sums[mode] = aim_sym_work_count(ctx, AIM_SYM_WORK_PAIRS);
        aim_ctx_destroy(ctx);
    }
    const double dd = max_diff(delta[0], delta[1], 9);
    double dl = 0.0;
    for (int a = 0; a < 3; ++a) dl = fmax(dl, fabs(atoms[0][a].lambda_loc - atoms[1][a].lambda_loc));
    printf("4c closed-shell C2v: delta(A,B) with the pair orbits vs every pair %.2e, lambda %.2e; basin pairs summed: %lld vs %lld\n", dd,
           dl, (long long)sums[0], (long long)sums[1]);
    CHECK(dd < 1e-10 && dl < 1e-10, "delta(A,B) from the pair orbits differs: %.3e %.3e", dd, dl);
    CHECK(sums[0] > 0 && sums[0] < sums[1], "basin pairs summed: %lld, %lld", (long long)sums[0], (long long)sums[1]);
    CHECK(fabs(delta[0][1] - delta[0][2]) < 1e-9 && fabs(delta[0][3] - delta[0][6]) < 1e-9,
          "the two O-H pairs of water are equal: %.12e %.12e", delta[0][1], delta[0][2]);
    aim_wfx_4c_density_destroy(d);
    return 0;
}

int main(void)
{
    if (!aim_test_serial_openblas()) return 1;
    int32_t workers = AIM_TEST_THREAD_COUNT;
    if (workers > AIM_TEST_THREAD_RESERVATION) workers = AIM_TEST_THREAD_RESERVATION;
    if (test_4c_delta(workers)) return 1;
    sym_pair_molecule_result results[3] = {0};
    compute_j_pair_modes(results, workers);
    int failed = 0;
    for (size_t i = 0; i < sizeof(MOLS) / sizeof(MOLS[0]); ++i) {
        if (test_j_pairs(&MOLS[i], &results[i])) {
            failed = 1;
            break;
        }
    }
    for (size_t im = 0; im < sizeof(MOLS) / sizeof(MOLS[0]); ++im) {
        for (size_t mode = 0; mode < 3; ++mode) {
            free(results[im].modes[mode].pairs);
            free(results[im].modes[mode].basin_iso);
        }
    }
    if (failed) return 1;
    printf("test_sym_pairs: ok\n");
    return 0;
}
