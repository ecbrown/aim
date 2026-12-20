/*
 * test_vxc_pair.c — Interbasin exchange-correlation energy V_xc(A,B): pruned pair grid,
 *                   second-order basin multipole far field, and the two-centre limit
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct {
    int n_multipole;
    int n_direct;
} vxc_progress_state;

typedef enum {
    VXC_FAILURE_NONE = 0,
    VXC_FAILURE_CONTEXT,
    VXC_FAILURE_WFN,
    VXC_FAILURE_PARAM,
    VXC_FAILURE_PAIR
} vxc_failure_kind;

typedef struct {
    int failed;
    int ready;
    vxc_failure_kind failure_kind;
    const char *failed_param;
    int32_t failure_status;
    vxc_progress_state progress;
    int direct_pairs;
    double v_direct[4], d_direct[4], v_far[4], d_far[4];
    double v0[9], d0[9], v1[9], d1[9];
} vxc_case_result;

static void on_progress(const aim_progress_event *ev, void *user)
{
    vxc_progress_state *progress = (vxc_progress_state *)user;
    int nm = 0, nd = 0;
    if (ev && ev->phase && ev->detail && strcmp(ev->phase, "vxc") == 0 &&
        sscanf(ev->detail, "V_xc pairs: %d multipole, %d direct", &nm, &nd) == 2) {
        progress->n_multipole = nm;
        progress->n_direct = nd;
    }
}

static void check(vxc_case_result *result, int ok, const char *what, double got, double want, double tol)
{
    printf("%s %-58s got % .12e want % .12e tol %.1e\n", ok ? "ok  " : "FAIL", what, got, want, tol);
    if (!ok) result->failed = 1;
}

static int set(vxc_case_result *result, aim_ctx *ctx, const char *k, double v)
{
    const int32_t rc = aim_ctx_set_param_f64(ctx, k, v);
    if (rc != AIM_OK) {
        result->failure_kind = VXC_FAILURE_PARAM;
        result->failed_param = k;
        return 0;
    }
    return 1;
}

/* V_xc and delta matrices over all basins */
static int run_pair(vxc_case_result *result, aim_ctx *ctx, aim_wfn *w, int32_t n, double *vxc, double *del)
{
    aim_aom_atom_result aom[3];
    int32_t rc = aim_compute_aom_localization(ctx, w, n, NULL, aom, NULL, del, vxc);
    if (rc != AIM_OK) {
        result->failure_kind = VXC_FAILURE_PAIR;
        result->failure_status = rc;
    }
    return rc == AIM_OK;
}

static void compute_li2(vxc_case_result *result, int32_t backend, int32_t n_threads)
{
    result->progress.n_multipole = -1;
    result->progress.n_direct = -1;
    aim_ctx *ctx = aim_ctx_create(backend, n_threads);
    if (!ctx) {
        result->failure_kind = VXC_FAILURE_CONTEXT;
        return;
    }
    (void)aim_ctx_set_progress(ctx, on_progress, &result->progress);

    /* 1. Two-centre limit: RHF Li2 at R = 20 bohr (three doubly occupied orbitals, so the off-diagonal orbital-pair
     *    moments enter the multipole expansion). The 2sigma_g valence pair splits evenly between the basins, so
     *    V_xc(A,B) -> -sum_s (1/2)(1/2)/R = -delta(A,B)/(2R) with delta = 1, up to O(R^-3) corrections. */
    {
        const double R = 20.0;
        double Z[2] = {3.0, 3.0}, xyz[6] = {0, 0, 0, 0, 0, R}, e = 0.0;
        aim_wfn *w = aim_wfn_from_geometry(ctx, 2, Z, xyz, 0, 0, &e);
        if (!w) {
            result->failure_kind = VXC_FAILURE_WFN;
            aim_ctx_destroy(ctx);
            return;
        }
        int ok = set(result, ctx, "quad.tol", 1e-4) && set(result, ctx, "obs.vxc_pair_tol", 1e-4) &&
                 set(result, ctx, "obs.vxc_far_tol", 0.0) &&
                 run_pair(result, ctx, w, 2, result->v_direct, result->d_direct);
        result->direct_pairs = result->progress.n_direct;
        ok = ok && set(result, ctx, "obs.vxc_far_tol", 1e-2) && set(result, ctx, "obs.vxc_far_ratio", 1.0) &&
             run_pair(result, ctx, w, 2, result->v_far, result->d_far);
        result->ready = ok;
        aim_wfn_destroy(w);
        if (!set(result, ctx, "obs.vxc_far_tol", 1e-6)) result->failed = 1;
        if (!set(result, ctx, "obs.vxc_far_ratio", 2.5)) result->failed = 1;
    }
    aim_ctx_destroy(ctx);
}

static void compute_water(vxc_case_result *result, int32_t backend, int32_t n_threads)
{
    result->progress.n_multipole = -1;
    result->progress.n_direct = -1;
    aim_ctx *ctx = aim_ctx_create(backend, n_threads);
    if (!ctx) {
        result->failure_kind = VXC_FAILURE_CONTEXT;
        return;
    }
    (void)aim_ctx_set_progress(ctx, on_progress, &result->progress);
    /* 2. Water: on the AOM grid itself (pair tolerance = quadrature tolerance) the default point pruning
     *    changes V_xc by no more than its bounded dropped mass allows, and the mirror-equivalent O-H pairs agree. */
    {
        double Z[3] = {8.0, 1.0, 1.0}, xyz[9] = {0, 0, 0.2217, 0, 1.4309, -0.8867, 0, -1.4309, -0.8867}, e = 0.0;
        aim_wfn *w = aim_wfn_from_geometry(ctx, 3, Z, xyz, 0, 0, &e);
        if (!w) {
            result->failure_kind = VXC_FAILURE_WFN;
            aim_ctx_destroy(ctx);
            return;
        }
        const int ok = set(result, ctx, "quad.tol", 1e-3) && set(result, ctx, "obs.vxc_pair_tol", 1e-3) &&
                       set(result, ctx, "obs.vxc_prune_mass", 0.0) &&
                       run_pair(result, ctx, w, 3, result->v0, result->d0) &&
                       set(result, ctx, "obs.vxc_prune_mass", 1e-8) &&
                       run_pair(result, ctx, w, 3, result->v1, result->d1);
        result->ready = ok;
        aim_wfn_destroy(w);
    }
    aim_ctx_destroy(ctx);
}

static void run_cases(vxc_case_result results[2])
{
#ifdef _OPENMP
    int32_t workers = AIM_TEST_THREAD_COUNT;
    if (workers > AIM_TEST_THREAD_RESERVATION) workers = AIM_TEST_THREAD_RESERVATION;
    if (workers > 2) workers = 2;
    int task;
#pragma omp parallel for schedule(static) num_threads(workers)
    for (task = 0; task < 2; ++task) {
        if (task == 0) compute_li2(&results[0], AIM_EXEC_SERIAL, 1);
        else compute_water(&results[1], AIM_EXEC_SERIAL, 1);
    }
#else
    /* Without an outer OpenMP pool, run one AIM pool at a time within the CTest reservation. */
    int32_t workers = AIM_TEST_THREAD_COUNT;
    if (workers > AIM_TEST_THREAD_RESERVATION) workers = AIM_TEST_THREAD_RESERVATION;
    compute_li2(&results[0], AIM_EXEC_OSTHREAD, workers);
    compute_water(&results[1], AIM_EXEC_OSTHREAD, workers);
#endif
}

static void report_failure(vxc_case_result *result, const char *name)
{
    if (result->failure_kind == VXC_FAILURE_NONE && result->ready) return;
    result->failed = 1;
    switch (result->failure_kind) {
    case VXC_FAILURE_CONTEXT:
        printf("FAIL %s context\n", name);
        break;
    case VXC_FAILURE_WFN:
        printf("FAIL %s wavefunction\n", name);
        break;
    case VXC_FAILURE_PARAM:
        printf("FAIL cannot set %s\n", result->failed_param);
        break;
    case VXC_FAILURE_PAIR:
        printf("FAIL aim_compute_aom_localization rc=%d\n", (int)result->failure_status);
        break;
    case VXC_FAILURE_NONE:
    default:
        printf("FAIL %s setup\n", name);
        break;
    }
}

static void check_li2(vxc_case_result *result)
{
    const double R = 20.0;
    if (!result->ready) return;
    check(result, result->direct_pairs == 1, "Li2 R=20: far field off -> pair summed directly",
          result->direct_pairs, 1, 0.0);
    check(result, result->progress.n_multipole == 1, "Li2 R=20: far field on -> pair expanded",
          result->progress.n_multipole, 1, 0.0);
    check(result, fabs(result->d_direct[1] - 1.0) < 1e-6, "Li2 R=20: delta(A,B) = 1",
          result->d_direct[1], 1.0, 1e-6);
    check(result, fabs(result->v_direct[1] + result->d_direct[1] / (2.0 * R)) < 1e-4,
          "Li2 R=20: direct V_xc = -delta/(2R)", result->v_direct[1], -result->d_direct[1] / (2.0 * R), 1e-4);
    check(result, fabs(result->v_far[1] - result->v_direct[1]) < 1e-8,
          "Li2 R=20: multipole V_xc = direct V_xc", result->v_far[1], result->v_direct[1], 1e-8);
    check(result, result->v_far[1] == result->v_far[2], "Li2 R=20: V_xc symmetric",
          result->v_far[2], result->v_far[1], 0.0);
}

static void check_water(vxc_case_result *result)
{
    if (!result->ready) return;
    for (int p = 0; p < 3; ++p) {
        int a = p == 2 ? 1 : 0, b = p == 0 ? 1 : 2;
        char what[96];
        snprintf(what, sizeof what, "H2O: pruned V_xc(%d,%d) = unpruned", a, b);
        check(result, fabs(result->v1[3 * a + b] - result->v0[3 * a + b]) < 1e-6, what,
              result->v1[3 * a + b], result->v0[3 * a + b], 1e-6);
    }
    check(result, fabs(result->v1[1] - result->v1[2]) < 1e-10 * fabs(result->v1[1]),
          "H2O: V_xc(O,H1) = V_xc(O,H2)", result->v1[2], result->v1[1], 1e-10);
    check(result, result->v1[1] < -0.2 && result->v1[1] > -0.3, "H2O: V_xc(O,H) in [-0.3, -0.2] Ha",
          result->v1[1], -0.2566, 0.05);
}

int main(void)
{
    if (!aim_test_serial_openblas()) return 1;
    vxc_case_result results[2] = {0};
    run_cases(results);
    report_failure(&results[0], "Li2");
    report_failure(&results[1], "water");
    check_li2(&results[0]);
    check_water(&results[1]);

    const int failed = results[0].failed || results[1].failed;
    printf(failed ? "test_vxc_pair: FAILED\n" : "test_vxc_pair: all checks passed\n");
    return failed;
}
