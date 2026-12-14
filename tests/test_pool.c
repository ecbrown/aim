/*
 * test_pool.c - the workers of the OS-thread backend (src/AIM.c). A context starts them once and every parallel loop
 * reuses them; a loop nested in a loop of the same context runs on the calling thread, as thread 0, as OpenMP runs a
 * nested region; and a loop that a second host thread asks for while the pool is busy runs on threads of its own.
 * The test calls aim_parallel_for, an internal function, so it links the static library and has no amalgamated twin.
 * Copyright (C) 2026 Eric Brown
 */
#include "aim.h"
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
#include <process.h>
#include <windows.h>
#else
#include <pthread.h>
#endif

static int g_failures = 0;
#define CHECK(cond, ...)                                                                                               \
    do {                                                                                                               \
        if (!(cond)) {                                                                                                 \
            printf("FAIL: " __VA_ARGS__);                                                                              \
            printf("\n");                                                                                              \
            ++g_failures;                                                                                              \
        }                                                                                                              \
    } while (0)

enum { N_OUTER = 2048, N_INNER = 48, N_REUSE = 20000, N_HOST = 2000 };

/* ---- a loop nested in a loop of the same context ---- */

typedef struct inner_data {
    int32_t tid[N_INNER];
    int32_t count[N_INNER];
} inner_data;

static void inner_fn(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    inner_data *d = (inner_data *)arg;
    for (aim_int j = begin; j < end; ++j) {
        d->tid[j] = tid;
        ++d->count[j];
    }
}

typedef struct outer_data {
    const aim_ctx *ctx;
    int32_t         *count;     /* [N_OUTER] */
    int32_t         *nested_ok; /* [N_OUTER]: every item of the nested loop ran once, on thread 0 */
    int32_t         *used;      /* [n_threads]: the threads that ran outer items */
} outer_data;

static void outer_fn(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    outer_data *d = (outer_data *)arg;
    d->used[tid] = 1;
    for (aim_int i = begin; i < end; ++i) {
        ++d->count[i];
        inner_data in;
        memset(&in, 0, sizeof(in));
        aim_parallel_for(d->ctx, N_INNER, inner_fn, &in);
        int ok = 1;
        for (int j = 0; j < N_INNER; ++j) ok = ok && in.count[j] == 1 && in.tid[j] == 0;
        d->nested_ok[i] = ok;
    }
}

static void check_nested(int32_t backend, const char *name)
{
    aim_ctx *ctx = aim_ctx_create(backend, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "%s: context", name);
    if (!ctx) return;
    const int32_t nt = aim_ctx_num_threads(ctx);
    outer_data d;
    d.ctx = ctx;
    d.count = (int32_t *)calloc(N_OUTER, sizeof(int32_t));
    d.nested_ok = (int32_t *)calloc(N_OUTER, sizeof(int32_t));
    d.used = (int32_t *)calloc((size_t)nt, sizeof(int32_t));
    CHECK(d.count && d.nested_ok && d.used, "%s: memory", name);
    if (d.count && d.nested_ok && d.used) {
        aim_parallel_for(ctx, N_OUTER, outer_fn, &d);
        int32_t once = 0, nested = 0, used = 0;
        for (int i = 0; i < N_OUTER; ++i) {
            once += d.count[i] == 1;
            nested += d.nested_ok[i];
        }
        for (int32_t t = 0; t < nt; ++t) used += d.used[t];
        CHECK(once == N_OUTER, "%s: %d of %d outer items ran exactly once", name, (int)once, (int)N_OUTER);
        CHECK(nested == N_OUTER, "%s: %d of %d nested loops ran once each, on the calling thread", name, (int)nested,
              (int)N_OUTER);
        printf("%-10s nested loops: %d of %d on the calling thread; the outer loop ran on %d of %d threads\n", name,
               (int)nested, (int)N_OUTER, (int)used, (int)nt);
    }
    free(d.used);
    free(d.nested_ok);
    free(d.count);
    aim_ctx_destroy(ctx);
}

/* ---- many loops on one context, from one host thread and from two at once ---- */

static void count_fn(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    int32_t *c = (int32_t *)arg;
    for (aim_int i = begin; i < end; ++i) ++c[i];
}

typedef struct host_job {
    const aim_ctx *ctx;
    int32_t         *count;
    int32_t          n;
    int32_t          loops;
} host_job;

static void host_run(host_job *j)
{
    for (int32_t r = 0; r < j->loops; ++r) aim_parallel_for(j->ctx, j->n, count_fn, j->count);
}

#if defined(_WIN32)
static unsigned __stdcall host_thread(void *p)
{
    host_run((host_job *)p);
    return 0;
}
#else
static void *host_thread(void *p)
{
    host_run((host_job *)p);
    return NULL;
}
#endif

static int32_t all_equal(const int32_t *c, int32_t n, int32_t v)
{
    int32_t k = 0;
    for (int32_t i = 0; i < n; ++i) k += c[i] == v;
    return k;
}

static void check_reuse_and_hosts(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "reuse: context");
    if (!ctx) return;
    const int32_t n = 4 * aim_ctx_num_threads(ctx); /* a few items per thread: the cost is in waking the threads */
    int32_t *a = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    int32_t *b = (int32_t *)calloc((size_t)n, sizeof(int32_t));
    CHECK(a && b, "reuse: memory");
    if (a && b) {
        host_job one = {ctx, a, n, N_REUSE};
        host_run(&one);
        CHECK(all_equal(a, n, N_REUSE) == n, "reuse: %d of %d items counted %d times", (int)all_equal(a, n, N_REUSE),
              (int)n, (int)N_REUSE);

        /* two host threads at once: one has the pool, the other starts threads of its own while the pool is busy */
        memset(a, 0, (size_t)n * sizeof(int32_t));
        host_job ja = {ctx, a, n, N_HOST}, jb = {ctx, b, n, N_HOST};
        int started = 0;
#if defined(_WIN32)
        uintptr_t h = _beginthreadex(NULL, 0, host_thread, &ja, 0, NULL);
        started = h != 0;
        host_run(&jb);
        if (started) {
            WaitForSingleObject((HANDLE)h, INFINITE);
            CloseHandle((HANDLE)h);
        }
#else
        pthread_t th;
        started = pthread_create(&th, NULL, host_thread, &ja) == 0;
        host_run(&jb);
        if (started) pthread_join(th, NULL);
#endif
        CHECK(started, "hosts: the second host thread");
        CHECK(all_equal(a, n, N_HOST) == n && all_equal(b, n, N_HOST) == n,
              "hosts: %d and %d of %d items counted %d times", (int)all_equal(a, n, N_HOST),
              (int)all_equal(b, n, N_HOST), (int)n, (int)N_HOST);
        printf("reuse      %d loops of %d items on one context; two host threads at once, %d loops each\n",
               (int)N_REUSE, (int)n, (int)N_HOST);
    }
    free(b);
    free(a);
    aim_ctx_destroy(ctx);
}

int main(void)
{
    check_nested(AIM_EXEC_OSTHREAD, "OS threads");
    if (aim_has_openmp()) check_nested(AIM_EXEC_OPENMP, "OpenMP");
    check_reuse_and_hosts();
    if (g_failures) {
        printf("%d check(s) failed\n", g_failures);
        return 1;
    }
    printf("all checks passed\n");
    return 0;
}
