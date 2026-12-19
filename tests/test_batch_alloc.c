/*
 * test_batch_alloc.c -- the batch evaluators report a worker that cannot allocate its scratch
 *
 * aim_eval_density_batch and aim_eval_maxwell_fields_batch give every call of a worker a scratch buffer. Where the
 * buffer could not be had, the worker used to return, and the evaluator returned AIM_OK with the outputs of its
 * points unwritten. Now each failed point is marked and the evaluator returns AIM_ERR_NOMEM. No wavefunction makes
 * the allocation fail, so the context's scratch allocator (an internal seam, aim_ctx_set_scratch_allocator) is
 * replaced.
 *
 * On every backend (serial, OpenMP, OS threads, a custom executor that runs its chunks in reverse): an allocator that
 * never succeeds gives AIM_ERR_NOMEM from both evaluators, for one point and for many. On the serial backend, where
 * one call of the worker serves all the points: an allocator that counts its calls and then succeeds gives the bits of
 * the default, one that fails on its first call gives AIM_ERR_NOMEM, one that would fail on its second gives
 * AIM_OK, and passing NULL restores the default.
 *
 * The zero-flux solver (aim_ias_gauss_maxwell_zero_ode) calls both evaluators many times: on H2+ in a minimal basis
 * with the symmetry off (sym.mode off) it makes 16 requests for scratch. With the K-th request refused, for every K, it
 * returns AIM_ERR_NOMEM: not AIM_ERR_CONVERGE for the first two (the evaluation of the segment, the first Jacobian), and
 * not AIM_OK for the trials and refreshes of the collocation, where a failed evaluation was taken for a step to be
 * rejected and a refresh that failed left the old Jacobian in place. With the symmetry on, the surface between the two
 * equivalent protons of a certified state is the exact mirror plane, found without the collocation (fewer requests): the
 * same holds of every request there.
 *
 * The test calls an internal function, so it links the static library and has no hosted twin.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(cond, ...)                      \
    do {                                      \
        if (!(cond)) {                        \
            fprintf(stderr, "FAIL: ");        \
            fprintf(stderr, __VA_ARGS__);     \
            fprintf(stderr, "\n");            \
            return 1;                         \
        }                                     \
    } while (0)

#define NPT 257 /* more than the threads, and no multiple of them */

static int g_calls, g_fail_at;

static void *never(size_t n)
{
    (void)n;
    return NULL;
}

static void *counting(size_t n)
{
    ++g_calls;
    return malloc(n);
}

static void *failing_at(size_t n)
{
    return (++g_calls == g_fail_at) ? NULL : malloc(n);
}

/* chunks of the points in reverse order, the thread number of the chunk its index */
static void reverse_executor(aim_int n_items, int32_t n_threads, aim_range_fn body, void *arg, void *pool)
{
    (void)pool;
    aim_int chunk = (n_items + n_threads - 1) / n_threads;
    for (int32_t t = n_threads - 1; t >= 0; --t) {
        aim_int b = (aim_int)t * chunk, e = b + chunk;
        if (e > n_items) e = n_items;
        if (b < e) body(b, e, t, arg);
    }
}

/* two s Gaussians, one orbital each (a model, not a molecule) */
static aim_wfn *model(void)
{
    double Z[2] = {1.0, 1.0}, X[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.4}, alpha[2] = {0.9, 0.7}, occ[2] = {1.0, 0.5};
    double C[4] = {0.8, 0.0, 0.0, 0.6}, ortho = 0.0;
    int32_t center[2] = {0, 1}, type[2] = {1, 1}, repaired = 0, status = 0;
    return aim_wfn_create_raw_prims(2, Z, X, 2, center, type, NULL, alpha, 2, occ, C, NULL, 0, &ortho, &repaired,
                                      &status);
}

typedef struct outputs {
    double rho[NPT], grad[3 * NPT], hess[9 * NPT], lap[NPT], G[NPT], K[NPT];
    double phi[NPT], E[3 * NPT], phi_e[NPT], E_e[3 * NPT];
} outputs;

static int32_t run_density(aim_ctx *ctx, const aim_wfn *w, const double *pts, aim_int n, outputs *o)
{
    return aim_eval_density_batch(ctx, w, n, pts, 2, 1, o->rho, o->grad, o->hess, o->lap, o->G, o->K);
}

static int32_t run_maxwell(aim_ctx *ctx, const aim_wfn *w, const double *pts, aim_int n, outputs *o)
{
    return aim_eval_maxwell_fields_batch(ctx, w, n, pts, -1, o->phi, o->E, o->phi_e, o->E_e, NULL);
}

static int same(const outputs *a, const outputs *b)
{
    return memcmp(a->rho, b->rho, sizeof a->rho) == 0 && memcmp(a->grad, b->grad, sizeof a->grad) == 0 &&
           memcmp(a->hess, b->hess, sizeof a->hess) == 0 && memcmp(a->lap, b->lap, sizeof a->lap) == 0 &&
           memcmp(a->G, b->G, sizeof a->G) == 0 && memcmp(a->K, b->K, sizeof a->K) == 0 &&
           memcmp(a->phi, b->phi, sizeof a->phi) == 0 && memcmp(a->E, b->E, sizeof a->E) == 0 &&
           memcmp(a->phi_e, b->phi_e, sizeof a->phi_e) == 0 && memcmp(a->E_e, b->E_e, sizeof a->E_e) == 0;
}

/* H2+ in a minimal basis, as tests/test_zero_ode.c has it: one s Gaussian (exponent 0.65) on each proton, R = 2 bohr */
static aim_wfn *h2plus(void)
{
    const double Z[2] = {1.0, 1.0}, R = 2.0, xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, R}, al = 0.65;
    const int32_t sh_a[2] = {0, 1}, sh_l[2] = {0, 0}, sh_n[2] = {1, 1};
    const double exps[2] = {al, al}, cfs[2] = {1.0, 1.0}, occ[1] = {1.0};
    const double c_mo = 1.0 / sqrt(2.0 * (1.0 + exp(-0.5 * al * R * R))), C[2] = {c_mo, c_mo};
    return aim_wfn_create_gto(2, Z, xyz, 2, sh_a, sh_l, sh_n, exps, cfs, 0, 1, 1, occ, C);
}

static int check_zero_ode(int symmetry_off)
{
    aim_wfn *w = h2plus();
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(w && ctx, "H2+ and a serial context");
    if (symmetry_off) CHECK(aim_ctx_set_param_str(ctx, "sym.mode", "off", NULL, 0) == AIM_OK, "sym.mode off");
    aim_zero_ode_ias_result ref, got;
    aim_ctx_set_scratch_allocator(ctx, counting);
    g_calls = 0;
    CHECK(aim_ias_gauss_maxwell_zero_ode(ctx, w, 0, 1, 5.2, 8, 2, &ref) == AIM_OK, "zero-ODE with the counting allocator");
    const int requests = g_calls;
    if (symmetry_off) {
        CHECK(requests > 12, "the solver asked for scratch %d times: fewer than the collocation needs", requests);
    } else {
        CHECK(requests >= 1 && ref.n_iters == 0, "the exact mirror plane: %d requests for scratch, %d iterations", requests,
              (int)ref.n_iters);
    }
    aim_ctx_set_scratch_allocator(ctx, failing_at);
    for (int k = 1; k <= requests; ++k) {
        g_calls = 0;
        g_fail_at = k;
        const int32_t rc = aim_ias_gauss_maxwell_zero_ode(ctx, w, 0, 1, 5.2, 8, 2, &got);
        CHECK(rc == AIM_ERR_NOMEM, "the request %d of %d for scratch refused: status %d, not AIM_ERR_NOMEM", k, requests,
              (int)rc);
    }
    aim_ctx_set_scratch_allocator(ctx, NULL);
    CHECK(aim_ias_gauss_maxwell_zero_ode(ctx, w, 0, 1, 5.2, 8, 2, &got) == AIM_OK && got.Q_net == ref.Q_net &&
              got.n_iters == ref.n_iters,
          "the default allocator restored gives the result of the counting one");
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(w);
    return 0;
}

int main(void)
{
    aim_wfn *w = model();
    CHECK(w, "no wavefunction");
    static double pts[3 * NPT];
    for (int i = 0; i < NPT; ++i) {
        pts[3 * i] = 0.02 * (double)(i % 11) - 0.1;
        pts[3 * i + 1] = 0.015 * (double)((i / 11) % 7) - 0.05;
        pts[3 * i + 2] = -0.5 + 2.4 * (double)i / (double)NPT;
    }
    static outputs ref, got;
    aim_ctx *ctxs[4];
    ctxs[0] = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    ctxs[1] = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    ctxs[2] = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    ctxs[3] = aim_ctx_create(AIM_EXEC_CUSTOM, AIM_TEST_THREAD_COUNT);
    CHECK(ctxs[0] && ctxs[1] && ctxs[2] && ctxs[3], "contexts");
    CHECK(aim_ctx_set_custom_executor(ctxs[3], reverse_executor, NULL) == AIM_OK, "custom executor");
    const char *label[4] = {"serial", "OpenMP", "OS threads", "custom executor"};

    /* the reference: the default allocator, serial */
    CHECK(run_density(ctxs[0], w, pts, NPT, &ref) == AIM_OK && run_maxwell(ctxs[0], w, pts, NPT, &ref) == AIM_OK,
          "reference");
    CHECK(ref.rho[NPT / 2] > 0.0, "the model has no density at its test point");

    for (int b = 0; b < 4; ++b) {
        aim_ctx *ctx = ctxs[b];
        /* default allocator: the same bits on every backend */
        memset(&got, 0, sizeof got);
        CHECK(run_density(ctx, w, pts, NPT, &got) == AIM_OK && run_maxwell(ctx, w, pts, NPT, &got) == AIM_OK,
              "%s: default", label[b]);
        CHECK(same(&ref, &got), "%s: the default allocator gives other bits than the serial one", label[b]);

        /* an allocator that never succeeds */
        aim_ctx_set_scratch_allocator(ctx, never);
        for (int pass = 0; pass < 2; ++pass) {
            aim_int n = pass ? 1 : NPT;
            int32_t rc_d = run_density(ctx, w, pts, n, &got), rc_m = run_maxwell(ctx, w, pts, n, &got);
            CHECK(rc_d == AIM_ERR_NOMEM, "%s, %d points: density batch returned %d, not AIM_ERR_NOMEM", label[b],
                  (int)n, (int)rc_d);
            CHECK(rc_m == AIM_ERR_NOMEM, "%s, %d points: Maxwell batch returned %d, not AIM_ERR_NOMEM", label[b],
                  (int)n, (int)rc_m);
        }

        /* the allocator that counts: the same bits, and every evaluator asked for scratch */
        if (b == 0) {
            aim_ctx_set_scratch_allocator(ctx, counting);
            g_calls = 0;
            memset(&got, 0, sizeof got);
            CHECK(run_density(ctx, w, pts, NPT, &got) == AIM_OK, "counting allocator: density batch");
            CHECK(g_calls == 1, "serial density batch: %d calls of the allocator, expected 1", g_calls);
            CHECK(run_maxwell(ctx, w, pts, NPT, &got) == AIM_OK, "counting allocator: Maxwell batch");
            CHECK(g_calls == 2, "serial Maxwell batch: %d calls of the allocator in all, expected 2", g_calls);
            CHECK(same(&ref, &got), "the counting allocator gives other bits than the default");

            /* the serial backend makes one call of the worker: a failure of the first call is reported, of the second
             * is never met */
            aim_ctx_set_scratch_allocator(ctx, failing_at);
            g_calls = 0;
            g_fail_at = 1;
            CHECK(run_density(ctx, w, pts, NPT, &got) == AIM_ERR_NOMEM, "failing on the first call: density batch");
            g_calls = 0;
            CHECK(run_maxwell(ctx, w, pts, NPT, &got) == AIM_ERR_NOMEM, "failing on the first call: Maxwell batch");
            g_calls = 0;
            g_fail_at = 2;
            CHECK(run_density(ctx, w, pts, NPT, &got) == AIM_OK, "failing on the second call: density batch");
            g_calls = 0;
            CHECK(run_maxwell(ctx, w, pts, NPT, &got) == AIM_OK, "failing on the second call: Maxwell batch");
        }

        /* NULL restores malloc */
        aim_ctx_set_scratch_allocator(ctx, NULL);
        memset(&got, 0, sizeof got);
        CHECK(run_density(ctx, w, pts, NPT, &got) == AIM_OK && run_maxwell(ctx, w, pts, NPT, &got) == AIM_OK,
              "%s: default restored", label[b]);
        CHECK(same(&ref, &got), "%s: the restored default gives other bits", label[b]);
    }
    for (int b = 0; b < 4; ++b) aim_ctx_destroy(ctxs[b]);
    aim_wfn_destroy(w);
    if (check_zero_ode(1) || check_zero_ode(0)) return 1;
    printf("PASS: a worker that cannot allocate its scratch is reported by both batch evaluators, on every backend, and by "
           "the zero-flux solver at each of its requests\n");
    return 0;
}
