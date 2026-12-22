/*
 * aim_ctx.c — Contexts, Thread Pool, Boys Function & McMurchie-Davidson 1D Generators
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <stdarg.h>

#if defined(AIM_HAVE_GCD)
#  include <dispatch/dispatch.h>
#endif

/* -------------------------------------------------------------------------
 * 1. Version, Conventions Metadata, & Reentrant Parallel Executor Pool
 * ------------------------------------------------------------------------- */

/* The detail of the last failure on this thread (aim_last_error_detail) */
static AIM_THREAD_LOCAL char g_aim_error_detail[512];

void aim_error_detail_set(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    (void)vsnprintf(g_aim_error_detail, sizeof(g_aim_error_detail), fmt, ap);
    va_end(ap);
}

void aim_error_detail_clear(void) { g_aim_error_detail[0] = '\0'; }

const char *aim_last_error_detail(void) { return g_aim_error_detail; }

int32_t aim_version_major(void) { return AIM_VERSION_MAJOR; }
int32_t aim_version_minor(void) { return AIM_VERSION_MINOR; }
int32_t aim_version_patch(void) { return AIM_VERSION_PATCH; }
int32_t aim_version_tweak(void) { return AIM_VERSION_TWEAK; }
int32_t aim_version(void) { return AIM_VERSION_NUMBER; }
const char *aim_version_string(void) { return AIM_VERSION_STRING; }

int32_t aim_has_openmp(void)
{
#ifdef _OPENMP
    return 1;
#else
    return 0;
#endif
}

int32_t aim_has_legacy_literature(void)
{
#ifdef AIM_ENABLE_LEGACY_LITERATURE
    return 1;
#else
    return 0;
#endif
}

int32_t aim_shell_ncomp(int32_t l, int32_t cart)
{
    if (l < 0 || l > AIM_MAX_ANGULAR_MOMENTUM) {
        return -1;
    }
    if (cart == 0) {
        return 2 * l + 1;
    }
    if (cart == 1) {
        return ((l + 1) * (l + 2)) / 2;
    }
    return -1;
}

/* The processor count the system reports, for a context that asks for n_threads <= 0; 4 where none is reported. */
static int32_t aim_available_processors(void)
{
#ifdef _OPENMP
    int n_omp = omp_get_num_procs();
    if (n_omp > 0) {
        return (int32_t)n_omp;
    }
#endif
#if defined(_WIN32)
    SYSTEM_INFO info;
    GetSystemInfo(&info);
    if (info.dwNumberOfProcessors > 0) {
        return (int32_t)info.dwNumberOfProcessors;
    }
#elif defined(_SC_NPROCESSORS_ONLN) && !defined(AIM_DISABLE_POSIX)
    long n_sys = sysconf(_SC_NPROCESSORS_ONLN);
    if (n_sys > 0) {
        return (int32_t)(n_sys > INT32_MAX ? INT32_MAX : n_sys);
    }
#endif
    return 4;
}

int32_t aim_available_cpus(void)
{
    return aim_available_processors();
}

#if defined(__wasm__) || defined(AIM_DISABLE_PTHREADS)
struct aim_pool { int dummy; };
static struct aim_pool *aim_pool_create(int32_t n_workers) { (void)n_workers; return NULL; }
static void aim_pool_destroy(struct aim_pool *pool) { (void)pool; }
#else
struct aim_pool;
static struct aim_pool *aim_pool_create(int32_t n_workers);
static void aim_pool_destroy(struct aim_pool *pool);
#endif

aim_ctx *aim_ctx_create(int32_t backend, int32_t n_threads)
{
    if (backend < AIM_EXEC_SERIAL || backend > AIM_EXEC_GCD) {
        return NULL;
    }
#if !defined(AIM_HAVE_GCD)
    if (backend == AIM_EXEC_GCD) backend = AIM_EXEC_OSTHREAD;
#endif
    aim_ctx *ctx = (aim_ctx *)calloc(1, sizeof(aim_ctx));
    if (!ctx) {
        return NULL;
    }
    int32_t nt = (n_threads <= 0) ? aim_available_processors() : n_threads;
#if defined(__wasm__) || defined(AIM_DISABLE_PTHREADS)
    if (backend != AIM_EXEC_CUSTOM) {
        nt = 1;
        backend = AIM_EXEC_SERIAL;
    }
#endif
#ifndef _OPENMP
    if (backend == AIM_EXEC_OPENMP) {
        backend = AIM_EXEC_OSTHREAD;
    }
#endif
    if (nt == 1 && backend != AIM_EXEC_CUSTOM) {
        backend = AIM_EXEC_SERIAL;
    }
    ctx->backend = backend;
    ctx->n_threads = nt;
    ctx->df_mode = AIM_DF_MODE_EXACT;
    ctx->custom_exec = NULL;
    ctx->custom_pool = NULL;
    ctx->pool = (backend == AIM_EXEC_OSTHREAD && nt > 1) ? aim_pool_create(nt - 1) : NULL;
    aim_ctx_set_scratch_allocator(ctx, NULL);
    ctx->sym_count = (struct aim_sym_counters *)calloc(1u, sizeof(*ctx->sym_count));
    if (!ctx->sym_count || aim_params_init_ctx(ctx) != AIM_OK) {
        aim_pool_destroy(ctx->pool);
        free(ctx->sym_count);
        free(ctx);
        return NULL;
    }
    return ctx;
}

AIM_INTERNAL int32_t aim_ctx_reconfigure_exec(aim_ctx *ctx, int32_t backend, int32_t n_threads)
{
    if (!ctx || backend < AIM_EXEC_SERIAL || backend > AIM_EXEC_GCD) return AIM_ERR_ARG;
    if (ctx->backend == AIM_EXEC_CUSTOM) {
        if (n_threads >= 0) ctx->n_threads = (n_threads == 0) ? aim_available_processors() : n_threads;
        return AIM_OK;
    }
#if !defined(AIM_HAVE_GCD)
    if (backend == AIM_EXEC_GCD) backend = AIM_EXEC_OSTHREAD;
#endif
    int32_t nt = (n_threads <= 0) ? aim_available_processors() : n_threads;
#if defined(__wasm__) || defined(AIM_DISABLE_PTHREADS)
    nt = 1;
    backend = AIM_EXEC_SERIAL;
#endif
#ifndef _OPENMP
    if (backend == AIM_EXEC_OPENMP) backend = AIM_EXEC_OSTHREAD;
#endif
    if (nt == 1) backend = AIM_EXEC_SERIAL;
    if (ctx->pool) {
        aim_pool_destroy(ctx->pool);
        ctx->pool = NULL;
    }
    ctx->backend = backend;
    ctx->n_threads = nt;
    ctx->pool = (backend == AIM_EXEC_OSTHREAD && nt > 1) ? aim_pool_create(nt - 1) : NULL;
    return AIM_OK;
}

AIM_INTERNAL void aim_ctx_set_scratch_allocator(aim_ctx *ctx, void *(*alloc)(size_t))
{
    if (ctx) ctx->scratch_alloc = alloc;
}

int32_t aim_ctx_set_custom_executor(aim_ctx *ctx, aim_executor_fn exec_fn, void *user_pool)
{
    if (!ctx || !exec_fn) {
        return AIM_ERR_ARG;
    }
    ctx->backend = AIM_EXEC_CUSTOM;
    ctx->custom_exec = exec_fn;
    ctx->custom_pool = user_pool;
    return AIM_OK;
}

int32_t aim_ctx_set_basin_kinetic(aim_ctx *ctx, aim_kinetic_eval_fn eval, void *user, aim_int n_scratch)
{
    if (!ctx || n_scratch < 0) return AIM_ERR_ARG;
    if (eval && (uint64_t)n_scratch > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    ctx->kinetic_eval = eval;
    ctx->kinetic_user = eval ? user : NULL;
    ctx->kinetic_n_scratch = eval ? n_scratch : 0;
    return AIM_OK;
}

int32_t aim_ctx_set_basin_guide(aim_ctx *ctx, const aim_density_source *guide)
{
    if (!ctx) return AIM_ERR_ARG;
    if (!guide) {
        memset(&ctx->guide, 0, sizeof(ctx->guide));
        ctx->has_guide = 0;
        return AIM_OK;
    }
    if (!guide->eval || guide->n_scratch < 0) return AIM_ERR_ARG;
    if ((uint64_t)guide->n_scratch > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    ctx->guide = *guide;
    ctx->has_guide = 1;
    return AIM_OK;
}

int32_t aim_ctx_set_df_mode(aim_ctx *ctx, int32_t df_mode)
{
    if (!ctx || df_mode < AIM_DF_MODE_POLISH || df_mode > AIM_DF_MODE_ONLY) {
        return AIM_ERR_ARG;
    }
    ctx->df_mode = df_mode;
    ctx->df_mode_explicit = 1;
    aim_params_sync_df_mode(ctx, df_mode);
    return AIM_OK;
}

int32_t aim_ctx_df_mode(const aim_ctx *ctx)
{
    return ctx ? ctx->df_mode : AIM_DF_MODE_EXACT;
}

AIM_INTERNAL int32_t aim_ctx_df_mode_is_explicit(const aim_ctx *ctx)
{
    return ctx ? ctx->df_mode_explicit : 0;
}

int32_t aim_ctx_backend(const aim_ctx *ctx)
{
    return ctx ? ctx->backend : AIM_ERR_ARG;
}

int32_t aim_ctx_num_threads(const aim_ctx *ctx)
{
    return ctx ? ctx->n_threads : AIM_ERR_ARG;
}

int32_t aim_ctx_set_progress(aim_ctx *ctx, aim_progress_fn fn, void *user_data)
{
    if (!ctx) return AIM_ERR_ARG;
    ctx->progress_fn = fn;
    ctx->progress_user = fn ? user_data : NULL;
    return AIM_OK;
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL void aim_ctx_set_progress_phase(aim_ctx *ctx, int32_t phase_index, int32_t phase_count)
{
    if (!ctx) return;
    ctx->progress_phase_idx = phase_index;
    ctx->progress_phase_cnt = phase_count;
}
#endif

AIM_INTERNAL void aim_report_progress(
    const aim_ctx *ctx,
    const char *phase,
    double fraction,
    int32_t step_done,
    int32_t step_total,
    const char *detail)
{
    if (!ctx || !ctx->progress_fn || !phase) return;
    double f = isfinite(fraction) ? fraction : 0.0;
    if (f < 0.0) f = 0.0;
    if (f > 1.0) f = 1.0;
    aim_progress_event ev;
    ev.phase = phase;
    ev.detail = detail;
    ev.phase_index = ctx->progress_phase_idx;
    ev.phase_count = ctx->progress_phase_cnt;
    ev.step_done = step_done;
    ev.step_total = step_total;
    ev.fraction = f;
    ctx->progress_fn(&ev, ctx->progress_user);
}

void aim_ctx_destroy(aim_ctx *ctx)
{
    if (ctx) {
        aim_pool_destroy(ctx->pool);
        aim_params_free_ctx(ctx);
        aim_sym_state_clear(ctx);
        free(ctx->sym_count);
    }
    free(ctx);
}

/* The guided chunk scheduler (POSIX/Win32 OS-thread workers; compiled out under wasm32 / AIM_DISABLE_PTHREADS). */
#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
typedef struct aim_osqueue {
    aim_int      next;
    aim_int      n_items;
    aim_int      min_grain;
    int32_t        nt;
    aim_range_fn fn;
    void          *arg;
#if defined(_WIN32)
    CRITICAL_SECTION lock;
#else
    pthread_mutex_t  lock;
#endif
} aim_osqueue;

typedef struct aim_ostask {
    aim_osqueue *q;
    int32_t        tid;
} aim_ostask;

/* The end of a guided chunk that starts at b: about half an equal share of the n_items - b left, at least min_grain. */
static aim_int aim_guided_end(aim_int b, aim_int n_items, int32_t nt, aim_int min_grain)
{
    aim_int left = n_items - b;
    aim_int c = left / (2 * (aim_int)nt);
    if (c < min_grain) c = min_grain;
    return (left > c) ? b + c : n_items;
}

/* The smallest chunk: one item, or more when the items are many and cheap. */
static aim_int aim_min_grain(aim_int n_items, int32_t nt)
{
    aim_int g = n_items / ((aim_int)nt * 64);
    return g > 0 ? g : 1;
}

static void aim_osqueue_run(aim_osqueue *q, int32_t tid)
{
    int32_t saved_blas = aim_linalg_parallel_worker_enter();
    for (;;) {
#if defined(_WIN32)
        EnterCriticalSection(&q->lock);
#else
        pthread_mutex_lock(&q->lock);
#endif
        aim_int b = q->next, e = b;
        if (b < q->n_items) {
            e = aim_guided_end(b, q->n_items, q->nt, q->min_grain);
            q->next = e;
        }
#if defined(_WIN32)
        LeaveCriticalSection(&q->lock);
#else
        pthread_mutex_unlock(&q->lock);
#endif
        if (b >= q->n_items) break;
        q->fn(b, e, tid, q->arg);
    }
    aim_linalg_parallel_worker_leave(saved_blas);
}

#if defined(_WIN32)
static unsigned __stdcall aim_win32_worker(void *p)
{
    aim_ostask *t = (aim_ostask *)p;
    aim_osqueue_run(t->q, t->tid);
    return 0;
}
#else
static void *aim_posix_worker(void *p)
{
    aim_ostask *t = (aim_ostask *)p;
    aim_osqueue_run(t->q, t->tid);
    return NULL;
}
#endif

/* The workers of the OS-thread backend. A context starts n_threads - 1 of them once and keeps them until it is
 * destroyed: a parallel loop wakes them, works on the queue itself as thread 0, and waits until all have finished it.
 * A loop asked for while the pool is busy runs on the calling thread when that thread is inside the pool's own loop
 * (a nested loop, which OpenMP also runs on one thread), and on threads of its own otherwise (another thread of the
 * host). */
typedef struct aim_pool_arg {
    struct aim_pool *pool;
    int32_t            tid;
} aim_pool_arg;

typedef struct aim_pool {
#if defined(_WIN32)
    CRITICAL_SECTION   lock;
    CONDITION_VARIABLE start, done;
    HANDLE            *threads;
    unsigned          *ids;
    DWORD              owner;
#else
    pthread_mutex_t    lock;
    pthread_cond_t     start, done;
    pthread_t         *threads;
    pthread_t          owner;
#endif
    aim_pool_arg    *args;
    int32_t            n_workers; /* started */
    int32_t            running;   /* workers still in the current loop */
    int32_t            busy;      /* a loop is in progress */
    int32_t            shutdown;
    unsigned long      loop;      /* the loops dispatched so far */
    aim_osqueue     *q;
} aim_pool;

static void aim_pool_lock(aim_pool *pool)
{
#if defined(_WIN32)
    EnterCriticalSection(&pool->lock);
#else
    pthread_mutex_lock(&pool->lock);
#endif
}

static void aim_pool_unlock(aim_pool *pool)
{
#if defined(_WIN32)
    LeaveCriticalSection(&pool->lock);
#else
    pthread_mutex_unlock(&pool->lock);
#endif
}

#if defined(_WIN32)
static unsigned __stdcall aim_pool_worker(void *p)
#else
static void *aim_pool_worker(void *p)
#endif
{
    aim_pool_arg *a = (aim_pool_arg *)p;
    aim_pool *pool = a->pool;
    unsigned long seen = 0;
    aim_pool_lock(pool);
    for (;;) {
        while (!pool->shutdown && pool->loop == seen) {
#if defined(_WIN32)
            SleepConditionVariableCS(&pool->start, &pool->lock, INFINITE);
#else
            pthread_cond_wait(&pool->start, &pool->lock);
#endif
        }
        if (pool->shutdown) break;
        seen = pool->loop;
        aim_osqueue *q = pool->q;
        aim_pool_unlock(pool);
        if (a->tid < q->nt) aim_osqueue_run(q, a->tid); /* the threads of a loop with fewer items than workers rest */
        aim_pool_lock(pool);
        if (--pool->running == 0) {
#if defined(_WIN32)
            WakeConditionVariable(&pool->done);
#else
            pthread_cond_signal(&pool->done);
#endif
        }
    }
    aim_pool_unlock(pool);
#if defined(_WIN32)
    return 0;
#else
    return NULL;
#endif
}

static void aim_pool_destroy(aim_pool *pool)
{
    if (!pool) return;
    aim_pool_lock(pool);
    pool->shutdown = 1;
#if defined(_WIN32)
    WakeAllConditionVariable(&pool->start);
#else
    pthread_cond_broadcast(&pool->start);
#endif
    aim_pool_unlock(pool);
    for (int32_t t = 0; t < pool->n_workers; ++t) {
#if defined(_WIN32)
        WaitForSingleObject(pool->threads[t], INFINITE);
        CloseHandle(pool->threads[t]);
#else
        pthread_join(pool->threads[t], NULL);
#endif
    }
#if defined(_WIN32)
    DeleteCriticalSection(&pool->lock);
    free(pool->ids);
#else
    pthread_cond_destroy(&pool->done);
    pthread_cond_destroy(&pool->start);
    pthread_mutex_destroy(&pool->lock);
#endif
    free(pool->threads);
    free(pool->args);
    free(pool);
}

/* NULL when no worker could be started: the context then starts its threads for every loop, as before 1.11.1 */
static aim_pool *aim_pool_create(int32_t n_workers)
{
    aim_pool *pool = (aim_pool *)calloc(1, sizeof(aim_pool));
    if (!pool) return NULL;
    pool->args = (aim_pool_arg *)calloc((size_t)n_workers, sizeof(aim_pool_arg));
#if defined(_WIN32)
    pool->threads = (HANDLE *)calloc((size_t)n_workers, sizeof(HANDLE));
    pool->ids = (unsigned *)calloc((size_t)n_workers, sizeof(unsigned));
    if (!pool->args || !pool->threads || !pool->ids) {
        free(pool->ids);
#else
    pool->threads = (pthread_t *)calloc((size_t)n_workers, sizeof(pthread_t));
    if (!pool->args || !pool->threads) {
#endif
        free(pool->threads);
        free(pool->args);
        free(pool);
        return NULL;
    }
#if defined(_WIN32)
    InitializeCriticalSection(&pool->lock);
    InitializeConditionVariable(&pool->start);
    InitializeConditionVariable(&pool->done);
#else
    if (pthread_mutex_init(&pool->lock, NULL) != 0) {
        free(pool->threads);
        free(pool->args);
        free(pool);
        return NULL;
    }
    pthread_cond_init(&pool->start, NULL);
    pthread_cond_init(&pool->done, NULL);
#endif
    for (int32_t t = 0; t < n_workers; ++t) {
        aim_pool_arg *a = &pool->args[pool->n_workers];
        a->pool = pool;
        a->tid = pool->n_workers + 1;
#if defined(_WIN32)
        uintptr_t h = _beginthreadex(NULL, 0, aim_pool_worker, a, 0, &pool->ids[pool->n_workers]);
        if (h == 0) break;
        pool->threads[pool->n_workers++] = (HANDLE)h;
#else
        if (pthread_create(&pool->threads[pool->n_workers], NULL, aim_pool_worker, a) != 0) break;
        ++pool->n_workers;
#endif
    }
    if (pool->n_workers == 0) {
        aim_pool_destroy(pool);
        return NULL;
    }
    return pool;
}

/* With the lock held and the pool busy: is the calling thread inside the pool's own loop? */
static int aim_pool_inside(const aim_pool *pool)
{
#if defined(_WIN32)
    const DWORD self = GetCurrentThreadId();
    if (self == pool->owner) return 1;
    for (int32_t t = 0; t < pool->n_workers; ++t) {
        if ((DWORD)pool->ids[t] == self) return 1;
    }
#else
    const pthread_t self = pthread_self();
    if (pthread_equal(self, pool->owner)) return 1;
    for (int32_t t = 0; t < pool->n_workers; ++t) {
        if (pthread_equal(pool->threads[t], self)) return 1;
    }
#endif
    return 0;
}

/* Runs one loop on the pool: 0 when done, 1 when the loop is nested (the caller runs it alone), 2 when the pool serves
 * another thread (the caller starts threads of its own) */
static int aim_pool_run(aim_pool *pool, aim_osqueue *q)
{
    aim_pool_lock(pool);
    if (pool->busy) {
        const int inside = aim_pool_inside(pool);
        aim_pool_unlock(pool);
        return inside ? 1 : 2;
    }
    pool->busy = 1;
#if defined(_WIN32)
    pool->owner = GetCurrentThreadId();
#else
    pool->owner = pthread_self();
#endif
    pool->q = q;
    pool->running = pool->n_workers;
    ++pool->loop;
#if defined(_WIN32)
    WakeAllConditionVariable(&pool->start);
#else
    pthread_cond_broadcast(&pool->start);
#endif
    aim_pool_unlock(pool);
    aim_osqueue_run(q, 0);
    aim_pool_lock(pool);
    while (pool->running > 0) {
#if defined(_WIN32)
        SleepConditionVariableCS(&pool->done, &pool->lock, INFINITE);
#else
        pthread_cond_wait(&pool->done, &pool->lock);
#endif
    }
    pool->busy = 0;
    pool->q = NULL;
    aim_pool_unlock(pool);
    return 0;
}
#endif /* !__wasm__ && !AIM_DISABLE_PTHREADS */

#if defined(AIM_HAVE_GCD)
typedef struct aim_gcd_queue {
    aim_int n_items;
    int32_t n_workers;
    aim_range_fn fn;
    void *arg;
} aim_gcd_queue;

/* Each dispatch iteration owns one stable, contiguous range and worker id.
 * GCD can schedule those partitions concurrently without moving reductions or
 * per-worker scratch between logical workers. */
static void aim_gcd_worker(void *opaque, size_t worker_id)
{
    aim_gcd_queue *q = (aim_gcd_queue *)opaque;
    aim_int tid = (aim_int)worker_id;
    aim_int width = q->n_items / (aim_int)q->n_workers;
    aim_int extra = q->n_items % (aim_int)q->n_workers;
    aim_int begin = tid * width + ((tid < extra) ? tid : extra);
    aim_int end = begin + width + ((tid < extra) ? 1 : 0);
    if (begin < end) {
        int32_t saved_blas = aim_linalg_parallel_worker_enter();
        q->fn(begin, end, (int32_t)worker_id, q->arg);
        aim_linalg_parallel_worker_leave(saved_blas);
    }
}
#endif

AIM_INTERNAL void aim_parallel_for(const aim_ctx *ctx, aim_int n_items, aim_range_fn fn, void *arg)
{
    if (n_items <= 0) {
        return;
    }
    int32_t backend = ctx ? ctx->backend : AIM_EXEC_SERIAL;
    int32_t nt = ctx ? ctx->n_threads : 1;
    if (nt > n_items) {
        nt = (int32_t)n_items;
    }

    if (backend == AIM_EXEC_CUSTOM && ctx && ctx->custom_exec) {
        ctx->custom_exec(n_items, nt, fn, arg, ctx->custom_pool);
        return;
    }

    if (nt <= 1) {
        int32_t saved_blas = (ctx && ctx->n_threads == 1) ? aim_linalg_parallel_worker_enter() : -1;
        fn(0, n_items, 0, arg);
        if (ctx && ctx->n_threads == 1) aim_linalg_parallel_worker_leave(saved_blas);
        return;
    }

#if defined(AIM_HAVE_GCD)
    if (backend == AIM_EXEC_GCD) {
        aim_gcd_queue q;
        q.n_items = n_items;
        q.n_workers = nt;
        q.fn = fn;
        q.arg = arg;
        dispatch_apply_f((size_t)nt, dispatch_get_global_queue(DISPATCH_QUEUE_PRIORITY_DEFAULT, 0),
                         &q, aim_gcd_worker);
        return;
    }
#endif

#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
#ifdef _OPENMP
    if (backend == AIM_EXEC_OPENMP) {
        /* the guided claims of the OS-thread queue, under a named critical section (OpenMP 2.0, so MSVC builds it) */
        aim_int next = 0, min_grain = aim_min_grain(n_items, nt);
#pragma omp parallel num_threads(nt)
        {
            int32_t tid = (int32_t)omp_get_thread_num();
            int32_t saved_blas = aim_linalg_parallel_worker_enter();
            for (;;) {
                aim_int b, e;
#pragma omp critical(aim_chunk_queue)
                {
                    b = next;
                    e = (b < n_items) ? aim_guided_end(b, n_items, nt, min_grain) : b;
                    next = e;
                }
                if (b >= n_items) break;
                fn(b, e, tid, arg);
            }
            aim_linalg_parallel_worker_leave(saved_blas);
        }
        return;
    }
#endif

    if (backend == AIM_EXEC_OSTHREAD) {
        aim_osqueue q;
        q.next = 0;
        q.n_items = n_items;
        q.min_grain = aim_min_grain(n_items, nt);
        q.nt = nt;
        q.fn = fn;
        q.arg = arg;
        if (ctx && ctx->pool) {
#if defined(_WIN32)
            InitializeCriticalSection(&q.lock);
            const int r = aim_pool_run(ctx->pool, &q);
            DeleteCriticalSection(&q.lock);
#else
            int r = 2;
            if (pthread_mutex_init(&q.lock, NULL) == 0) {
                r = aim_pool_run(ctx->pool, &q);
                pthread_mutex_destroy(&q.lock);
            }
#endif
            if (r == 0) return;
            if (r == 1) { /* nested in the pool's own loop: on this thread, as OpenMP runs a nested region */
                fn(0, n_items, 0, arg);
                return;
            }
        }
        aim_ostask *tasks = (aim_ostask *)calloc((size_t)nt, sizeof(aim_ostask));
        if (!tasks) {
            fn(0, n_items, 0, arg);
            return;
        }
        for (int32_t t = 0; t < nt; ++t) {
            tasks[t].q = &q;
            tasks[t].tid = t;
        }
#if defined(_WIN32)
        InitializeCriticalSection(&q.lock);
        HANDLE *handles = (HANDLE *)calloc((size_t)(nt - 1), sizeof(HANDLE));
        int32_t spawned = 0;
        if (handles) {
            for (int32_t t = 1; t < nt; ++t) {
                uintptr_t h = _beginthreadex(NULL, 0, aim_win32_worker, &tasks[t], 0, NULL);
                if (h != 0) handles[spawned++] = (HANDLE)h;
            }
        }
        aim_win32_worker(&tasks[0]); /* the calling thread works too, and finishes the queue if no thread started */
        /* one handle at a time: WaitForMultipleObjects takes at most 64 */
        for (int32_t j = 0; j < spawned; ++j) {
            WaitForSingleObject(handles[j], INFINITE);
            CloseHandle(handles[j]);
        }
        free(handles);
        DeleteCriticalSection(&q.lock);
#else
        if (pthread_mutex_init(&q.lock, NULL) != 0) {
            free(tasks);
            fn(0, n_items, 0, arg);
            return;
        }
        pthread_t *th = (pthread_t *)calloc((size_t)(nt - 1), sizeof(pthread_t));
        int32_t spawned = 0;
        if (th) {
            for (int32_t t = 1; t < nt; ++t) {
                if (pthread_create(&th[spawned], NULL, aim_posix_worker, &tasks[t]) == 0) ++spawned;
            }
        }
        aim_posix_worker(&tasks[0]); /* the calling thread works too, and finishes the queue if no thread started */
        for (int32_t j = 0; j < spawned; ++j) {
            pthread_join(th[j], NULL);
        }
        free(th);
        pthread_mutex_destroy(&q.lock);
#endif
        free(tasks);
        return;
    }
#endif

    fn(0, n_items, 0, arg);
}

/* -------------------------------------------------------------------------
 * 2. Boys Batch & McMurchie-Davidson Recurrences up to l <= 16
 * ------------------------------------------------------------------------- */

int32_t aim_boys_batch(int32_t m_max, aim_int n_pts, const double *T_arr, double *F_out)
{
    if (m_max < 0 || m_max > 68 || n_pts < 0 || (!T_arr && n_pts > 0) || (!F_out && n_pts > 0)) {
        return AIM_ERR_ARG;
    }
    for (aim_int i = 0; i < n_pts; ++i) {
        aim_boys_vec(m_max, T_arr[i], F_out + i * (aim_int)(m_max + 1));
    }
    return AIM_OK;
}

AIM_INTERNAL void aim_hermite_seeded_R(
    int L_top, double X_PC, double Y_PC, double Z_PC, const double *seed_n, double *R0_out)
{
    if (L_top > AIM_MAX_LPAIR + 1) return;
    aim_hermite_seeded_quartet_R(L_top, X_PC, Y_PC, Z_PC, seed_n, R0_out);
}

/* Quartet callers supply their own seed[4*lmax+1] and tetrahedral output. */
AIM_INTERNAL void aim_hermite_seeded_quartet_R(
    int L_top, double X_PC, double Y_PC, double Z_PC, const double *seed_n, double *R0_out)
{
    if (L_top < 0 || L_top > 4 * AIM_MAX_PRIM_L || !seed_n || !R0_out) return;
    if (L_top == 0) {
        R0_out[0] = seed_n[0];
        return;
    }
    if (L_top == 1) {
        const double s1 = seed_n[1];
        R0_out[1] = X_PC * s1;
        R0_out[2] = Y_PC * s1;
        R0_out[3] = Z_PC * s1;
        R0_out[0] = seed_n[0];
        return;
    }
    if (L_top == 2) {
        const double s2 = seed_n[2], s1 = seed_n[1];
        const double r1 = X_PC * s2, r2 = Y_PC * s2, r3 = Z_PC * s2;
        R0_out[4] = X_PC * r1 + s1;
        R0_out[5] = X_PC * r2;
        R0_out[6] = X_PC * r3;
        R0_out[7] = Y_PC * r2 + s1;
        R0_out[8] = Y_PC * r3;
        R0_out[9] = Z_PC * r3 + s1;
        R0_out[1] = X_PC * s1;
        R0_out[2] = Y_PC * s1;
        R0_out[3] = Z_PC * s1;
        R0_out[0] = seed_n[0];
        return;
    }
    if (L_top == 3) {
        const double s3 = seed_n[3], s2 = seed_n[2], s1 = seed_n[1];
        const double p1 = X_PC * s3, p2 = Y_PC * s3, p3 = Z_PC * s3;
        const double r4 = X_PC * p1 + s2;
        const double r5 = X_PC * p2;
        const double r6 = X_PC * p3;
        const double r7 = Y_PC * p2 + s2;
        const double r8 = Y_PC * p3;
        const double r9 = Z_PC * p3 + s2;
        const double q1 = X_PC * s2, q2 = Y_PC * s2, q3 = Z_PC * s2;
        R0_out[10] = X_PC * r4 + 2.0 * q1;
        R0_out[11] = X_PC * r5 + q2;
        R0_out[12] = X_PC * r6 + q3;
        R0_out[13] = X_PC * r7;
        R0_out[14] = X_PC * r8;
        R0_out[15] = X_PC * r9;
        R0_out[16] = Y_PC * r7 + 2.0 * q2;
        R0_out[17] = Y_PC * r8 + q3;
        R0_out[18] = Y_PC * r9;
        R0_out[19] = Z_PC * r9 + 2.0 * q3;
        R0_out[4] = X_PC * q1 + s1;
        R0_out[5] = X_PC * q2;
        R0_out[6] = X_PC * q3;
        R0_out[7] = Y_PC * q2 + s1;
        R0_out[8] = Y_PC * q3;
        R0_out[9] = Z_PC * q3 + s1;
        R0_out[1] = X_PC * s1;
        R0_out[2] = Y_PC * s1;
        R0_out[3] = Z_PC * s1;
        R0_out[0] = seed_n[0];
        return;
    }
    if (L_top == 4 || L_top == 5) {
        const double x = X_PC, y = Y_PC, z = Z_PC;
        if (L_top == 5) {
            R0_out[0] = seed_n[5];
            R0_out[1] = x * R0_out[0]; R0_out[2] = y * R0_out[0]; R0_out[3] = z * R0_out[0];
            R0_out[0] = seed_n[4];
            R0_out[4] = x * R0_out[1] + R0_out[0]; R0_out[5] = x * R0_out[2]; R0_out[6] = x * R0_out[3];
            R0_out[7] = y * R0_out[2] + R0_out[0]; R0_out[8] = y * R0_out[3];
            R0_out[9] = z * R0_out[3] + R0_out[0];
            R0_out[1] = x * R0_out[0]; R0_out[2] = y * R0_out[0]; R0_out[3] = z * R0_out[0];
            R0_out[0] = seed_n[3];
            R0_out[10] = x * R0_out[4] + 2.0 * R0_out[1]; R0_out[11] = x * R0_out[5] + R0_out[2];
            R0_out[12] = x * R0_out[6] + R0_out[3]; R0_out[13] = x * R0_out[7];
            R0_out[14] = x * R0_out[8]; R0_out[15] = x * R0_out[9];
            R0_out[16] = y * R0_out[7] + 2.0 * R0_out[2]; R0_out[17] = y * R0_out[8] + R0_out[3];
            R0_out[18] = y * R0_out[9]; R0_out[19] = z * R0_out[9] + 2.0 * R0_out[3];
            R0_out[4] = x * R0_out[1] + R0_out[0]; R0_out[5] = x * R0_out[2]; R0_out[6] = x * R0_out[3];
            R0_out[7] = y * R0_out[2] + R0_out[0]; R0_out[8] = y * R0_out[3];
            R0_out[9] = z * R0_out[3] + R0_out[0];
            R0_out[1] = x * R0_out[0]; R0_out[2] = y * R0_out[0]; R0_out[3] = z * R0_out[0];
            R0_out[0] = seed_n[2];
            R0_out[20] = x * R0_out[10] + 3.0 * R0_out[4]; R0_out[21] = x * R0_out[11] + 2.0 * R0_out[5];
            R0_out[22] = x * R0_out[12] + 2.0 * R0_out[6]; R0_out[23] = x * R0_out[13] + R0_out[7];
            R0_out[24] = x * R0_out[14] + R0_out[8]; R0_out[25] = x * R0_out[15] + R0_out[9];
            R0_out[26] = x * R0_out[16]; R0_out[27] = x * R0_out[17];
            R0_out[28] = x * R0_out[18]; R0_out[29] = x * R0_out[19];
            R0_out[30] = y * R0_out[16] + 3.0 * R0_out[7]; R0_out[31] = y * R0_out[17] + 2.0 * R0_out[8];
            R0_out[32] = y * R0_out[18] + R0_out[9]; R0_out[33] = y * R0_out[19];
            R0_out[34] = z * R0_out[19] + 3.0 * R0_out[9];
            R0_out[10] = x * R0_out[4] + 2.0 * R0_out[1]; R0_out[11] = x * R0_out[5] + R0_out[2];
            R0_out[12] = x * R0_out[6] + R0_out[3]; R0_out[13] = x * R0_out[7];
            R0_out[14] = x * R0_out[8]; R0_out[15] = x * R0_out[9];
            R0_out[16] = y * R0_out[7] + 2.0 * R0_out[2]; R0_out[17] = y * R0_out[8] + R0_out[3];
            R0_out[18] = y * R0_out[9]; R0_out[19] = z * R0_out[9] + 2.0 * R0_out[3];
            R0_out[4] = x * R0_out[1] + R0_out[0]; R0_out[5] = x * R0_out[2]; R0_out[6] = x * R0_out[3];
            R0_out[7] = y * R0_out[2] + R0_out[0]; R0_out[8] = y * R0_out[3];
            R0_out[9] = z * R0_out[3] + R0_out[0];
            R0_out[1] = x * R0_out[0]; R0_out[2] = y * R0_out[0]; R0_out[3] = z * R0_out[0];
            R0_out[0] = seed_n[1];
            R0_out[35] = x * R0_out[20] + 4.0 * R0_out[10]; R0_out[36] = x * R0_out[21] + 3.0 * R0_out[11];
            R0_out[37] = x * R0_out[22] + 3.0 * R0_out[12]; R0_out[38] = x * R0_out[23] + 2.0 * R0_out[13];
            R0_out[39] = x * R0_out[24] + 2.0 * R0_out[14]; R0_out[40] = x * R0_out[25] + 2.0 * R0_out[15];
            R0_out[41] = x * R0_out[26] + R0_out[16]; R0_out[42] = x * R0_out[27] + R0_out[17];
            R0_out[43] = x * R0_out[28] + R0_out[18]; R0_out[44] = x * R0_out[29] + R0_out[19];
            R0_out[45] = x * R0_out[30]; R0_out[46] = x * R0_out[31];
            R0_out[47] = x * R0_out[32]; R0_out[48] = x * R0_out[33]; R0_out[49] = x * R0_out[34];
            R0_out[50] = y * R0_out[30] + 4.0 * R0_out[16]; R0_out[51] = y * R0_out[31] + 3.0 * R0_out[17];
            R0_out[52] = y * R0_out[32] + 2.0 * R0_out[18]; R0_out[53] = y * R0_out[33] + R0_out[19];
            R0_out[54] = y * R0_out[34]; R0_out[55] = z * R0_out[34] + 4.0 * R0_out[19];
        } else {
            R0_out[0] = seed_n[4];
            R0_out[1] = x * R0_out[0]; R0_out[2] = y * R0_out[0]; R0_out[3] = z * R0_out[0];
            R0_out[0] = seed_n[3];
            R0_out[4] = x * R0_out[1] + R0_out[0]; R0_out[5] = x * R0_out[2]; R0_out[6] = x * R0_out[3];
            R0_out[7] = y * R0_out[2] + R0_out[0]; R0_out[8] = y * R0_out[3];
            R0_out[9] = z * R0_out[3] + R0_out[0];
            R0_out[1] = x * R0_out[0]; R0_out[2] = y * R0_out[0]; R0_out[3] = z * R0_out[0];
            R0_out[0] = seed_n[2];
            R0_out[10] = x * R0_out[4] + 2.0 * R0_out[1]; R0_out[11] = x * R0_out[5] + R0_out[2];
            R0_out[12] = x * R0_out[6] + R0_out[3]; R0_out[13] = x * R0_out[7];
            R0_out[14] = x * R0_out[8]; R0_out[15] = x * R0_out[9];
            R0_out[16] = y * R0_out[7] + 2.0 * R0_out[2]; R0_out[17] = y * R0_out[8] + R0_out[3];
            R0_out[18] = y * R0_out[9]; R0_out[19] = z * R0_out[9] + 2.0 * R0_out[3];
            R0_out[4] = x * R0_out[1] + R0_out[0]; R0_out[5] = x * R0_out[2]; R0_out[6] = x * R0_out[3];
            R0_out[7] = y * R0_out[2] + R0_out[0]; R0_out[8] = y * R0_out[3];
            R0_out[9] = z * R0_out[3] + R0_out[0];
            R0_out[1] = x * R0_out[0]; R0_out[2] = y * R0_out[0]; R0_out[3] = z * R0_out[0];
            R0_out[0] = seed_n[1];
        }
        R0_out[20] = x * R0_out[10] + 3.0 * R0_out[4]; R0_out[21] = x * R0_out[11] + 2.0 * R0_out[5];
        R0_out[22] = x * R0_out[12] + 2.0 * R0_out[6]; R0_out[23] = x * R0_out[13] + R0_out[7];
        R0_out[24] = x * R0_out[14] + R0_out[8]; R0_out[25] = x * R0_out[15] + R0_out[9];
        R0_out[26] = x * R0_out[16]; R0_out[27] = x * R0_out[17];
        R0_out[28] = x * R0_out[18]; R0_out[29] = x * R0_out[19];
        R0_out[30] = y * R0_out[16] + 3.0 * R0_out[7]; R0_out[31] = y * R0_out[17] + 2.0 * R0_out[8];
        R0_out[32] = y * R0_out[18] + R0_out[9]; R0_out[33] = y * R0_out[19];
        R0_out[34] = z * R0_out[19] + 3.0 * R0_out[9];
        R0_out[10] = x * R0_out[4] + 2.0 * R0_out[1]; R0_out[11] = x * R0_out[5] + R0_out[2];
        R0_out[12] = x * R0_out[6] + R0_out[3]; R0_out[13] = x * R0_out[7];
        R0_out[14] = x * R0_out[8]; R0_out[15] = x * R0_out[9];
        R0_out[16] = y * R0_out[7] + 2.0 * R0_out[2]; R0_out[17] = y * R0_out[8] + R0_out[3];
        R0_out[18] = y * R0_out[9]; R0_out[19] = z * R0_out[9] + 2.0 * R0_out[3];
        R0_out[4] = x * R0_out[1] + R0_out[0]; R0_out[5] = x * R0_out[2]; R0_out[6] = x * R0_out[3];
        R0_out[7] = y * R0_out[2] + R0_out[0]; R0_out[8] = y * R0_out[3];
        R0_out[9] = z * R0_out[3] + R0_out[0];
        R0_out[1] = x * R0_out[0]; R0_out[2] = y * R0_out[0]; R0_out[3] = z * R0_out[0];
        R0_out[0] = seed_n[0];
        return;
    }
    R0_out[0] = seed_n[L_top];
    for (int n = L_top - 1; n >= 0; --n) {
        for (int s = L_top - n; s >= 1; --s) {
            for (int t = s; t >= 0; --t) {
                for (int u = s - t; u >= 0; --u) {
                    int v = s - t - u;
                    int h = aim_tuv_idx(t, u, v);
                    if (t > 0) {
                        double val = X_PC * R0_out[aim_tuv_idx(t - 1, u, v)];
                        if (t > 1) val += (double)(t - 1) * R0_out[aim_tuv_idx(t - 2, u, v)];
                        R0_out[h] = val;
                    } else if (u > 0) {
                        double val = Y_PC * R0_out[aim_tuv_idx(0, u - 1, v)];
                        if (u > 1) val += (double)(u - 1) * R0_out[aim_tuv_idx(0, u - 2, v)];
                        R0_out[h] = val;
                    } else {
                        double val = Z_PC * R0_out[aim_tuv_idx(0, 0, v - 1)];
                        if (v > 1) val += (double)(v - 1) * R0_out[aim_tuv_idx(0, 0, v - 2)];
                        R0_out[h] = val;
                    }
                }
            }
        }
        R0_out[0] = seed_n[n];
    }
}

AIM_INTERNAL void aim_hermite_coulomb_R0(
    int L_top, double p, double X_PC, double Y_PC, double Z_PC, double *R0_out)
{
    double F[AIM_MAX_LPAIR + 3];
    double seed[AIM_MAX_LPAIR + 3];
    double R2 = X_PC * X_PC + Y_PC * Y_PC + Z_PC * Z_PC;
    aim_boys_vec(L_top, p * R2, F);
    double pref = AIM_TWO_PI / p;
    double m2p = 1.0;
    for (int n = 0; n <= L_top; ++n) {
        seed[n] = pref * m2p * F[n];
        m2p *= (-2.0 * p);
    }
    aim_hermite_seeded_R(L_top, X_PC, Y_PC, Z_PC, seed, R0_out);
}

AIM_INTERNAL void aim_md_1d_gen_dyn(
    int la, int lb, double p, double PA, double PB, double kab, double *E)
{
    if (la < 0 || lb < 0 || la > AIM_MAX_PRIM_L + 4 || lb > AIM_MAX_PRIM_L + 4 || !E) return;
    int nj = lb + 1;
    int nt = la + lb + 2;
    memset(E, 0, (size_t)(la + 1) * (size_t)nj * (size_t)nt * sizeof(double));
    E[0] = kab;
    double inv_2p = 0.5 / p;
    for (int i = 0; i < la; ++i) {
        const double *s = E + (size_t)i * (size_t)nj * (size_t)nt;
        double *d = E + (size_t)(i + 1) * (size_t)nj * (size_t)nt;
        for (int t = 0; t <= i + 1; ++t) {
            double val = PA * s[t] + (double)(t + 1) * s[t + 1];
            if (t > 0) val += inv_2p * s[t - 1];
            d[t] = val;
        }
    }
    for (int i = 0; i <= la; ++i) {
        for (int j = 0; j < lb; ++j) {
            const double *s = E + ((size_t)i * (size_t)nj + (size_t)j) * (size_t)nt;
            double *d = E + ((size_t)i * (size_t)nj + (size_t)(j + 1)) * (size_t)nt;
            for (int t = 0; t <= i + j + 1; ++t) {
                double val = PB * s[t] + (double)(t + 1) * s[t + 1];
                if (t > 0) val += inv_2p * s[t - 1];
                d[t] = val;
            }
        }
    }
}

