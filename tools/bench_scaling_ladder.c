/*
 * bench_scaling_ladder.c -- Size ladder for large-molecule scaling: n-alkane RHF wavefunctions of growing
 *                           length, the wall time and peak memory of loading each one, and of `aim run`.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * usage: bench_scaling_ladder <aim CLI> <work dir> [--run-max-atoms N] [--threads N] [--experimental REASON] [n_carbon ...]
 *
 * For each chain length n (default 3 16 33: 11, 50 and 101 atoms) the program writes C_nH_(2n+2).wfx from the
 * built-in RHF (reused when present), then measures in a fresh child process (a) aim_wfn_load_wfx and
 * (b) `aim run <wfx> --bie auto --json <summary>` for chains of at most --run-max-atoms atoms (default 50). Each
 * line reports wall time, the child's peak resident set and whether the run's summary carries basin interaction
 * energies, so a run that withholds them is never mistaken for a fast one. Between successive rungs it prints the
 * growth exponent of the load's peak memory, d ln(peak) / d ln(atoms). The exit status is nonzero if a load fails
 * or an exponent exceeds 1.5, the near-linear release gate. With --experimental REASON (the CTest case of 0.0.2 gives
 * it) the program prints "SKIP: REASON" and exits 77, which CTest lists as Skipped, unless the environment variable
 * AIM_RUN_EXPERIMENTAL is 1; without the option it always runs.
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif
/* Apple hides ru_maxrss in sys/resource.h below __DARWIN_C_FULL. */
#if defined(__APPLE__) && !defined(_DARWIN_C_SOURCE)
#  define _DARWIN_C_SOURCE 1
#endif

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <sys/resource.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

static double now_s(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static double peak_mib(int who)
{
    struct rusage ru;
    if (getrusage(who, &ru) != 0) return (double)NAN;
#if defined(__APPLE__)
    return (double)ru.ru_maxrss / (1024.0 * 1024.0); /* bytes */
#else
    return (double)ru.ru_maxrss / 1024.0;            /* KiB */
#endif
}

/* zigzag n-alkane, bohr */
static int32_t alkane(int n, double *Z, double *xyz)
{
    const double ang = AIM_ANGSTROM_TO_BOHR;
    int32_t k = 0;
    for (int i = 0; i < n; ++i) {
        Z[k] = 6.0;
        xyz[3 * k] = 1.258 * i;
        xyz[3 * k + 1] = (i % 2 == 0) ? 0.4446 : -0.4446;
        xyz[3 * k + 2] = 0.0;
        ++k;
    }
    for (int i = 0; i < n; ++i) {
        double s = (i % 2 == 0) ? 1.0 : -1.0;
        for (int h = 0; h < 2; ++h) {
            Z[k] = 1.0;
            xyz[3 * k] = 1.258 * i;
            xyz[3 * k + 1] = xyz[3 * i + 1] + s * 0.63;
            xyz[3 * k + 2] = h ? -0.89 : 0.89;
            ++k;
        }
    }
    for (int end = 0; end < 2; ++end) {
        int i = end ? n - 1 : 0;
        double s = (i % 2 == 0) ? 1.0 : -1.0;
        Z[k] = 1.0;
        xyz[3 * k] = 1.258 * i + (end ? 1.03 : -1.03);
        xyz[3 * k + 1] = xyz[3 * i + 1] - s * 0.36;
        xyz[3 * k + 2] = 0.0;
        ++k;
    }
    for (int32_t q = 0; q < 3 * k; ++q) xyz[q] *= ang;
    return k;
}

static int gen_wfx(int n, const char *path, int threads)
{
    FILE *f = fopen(path, "r");
    if (f) {
        fclose(f);
        return 0;
    }
    int32_t na = 3 * n + 2;
    double *Z = (double *)malloc((size_t)na * sizeof(double));
    double *xyz = (double *)malloc(3u * (size_t)na * sizeof(double));
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, threads);
    if (!Z || !xyz || !ctx) return 1;
    alkane(n, Z, xyz);
    double e = 0.0, t0 = now_s();
    aim_wfn *w = aim_wfn_from_geometry(ctx, na, Z, xyz, 0, 0, &e);
    int rc = (w && aim_wfn_write_wfx3(w, path) == AIM_OK) ? 0 : 1;
    printf("  C%dH%d: RHF E = %.8f Eh in %.1f s%s\n", n, 2 * n + 2, e, now_s() - t0, rc ? " (FAILED)" : "");
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    free(Z);
    free(xyz);
    return rc;
}

typedef struct gen_arg {
    int         n;
    const char *path;
    int         threads;
} gen_arg;

static int gen_child(const void *p)
{
    const gen_arg *g = (const gen_arg *)p;
    return gen_wfx(g->n, g->path, g->threads);
}

/* run fn in a child (so each measurement starts from a small process); the child prints its own result line */
static int in_child(int (*fn)(const void *), const void *arg)
{
    fflush(stdout);
    pid_t pid = fork();
    if (pid < 0) return 1;
    if (pid == 0) _exit(fn(arg));
    int st = 0;
    if (waitpid(pid, &st, 0) != pid) return 1;
    return WIFEXITED(st) ? WEXITSTATUS(st) : 1;
}

typedef struct load_arg {
    const char *wfx;
    int32_t     n_atoms;
    int         fd;
} load_arg;

static int load_child(const void *p)
{
    const load_arg *a = (const load_arg *)p;
    double base = peak_mib(RUSAGE_SELF), t0 = now_s();
    int32_t st = 0;
    aim_wfn *w = aim_wfn_load_wfx(a->wfx, &st);
    double dt = now_s() - t0, peak = peak_mib(RUSAGE_SELF);
    printf("  load  %3d atoms: %8.2f s  peak %9.1f MiB (process start %.1f MiB)%s\n", (int)a->n_atoms, dt, peak, base,
           w ? "" : "  FAILED");
    fflush(stdout);
    double rec[2] = {peak, w ? 1.0 : 0.0};
    ssize_t wr = write(a->fd, rec, sizeof rec);
    aim_wfn_destroy(w);
    return (w && wr == (ssize_t)sizeof rec) ? 0 : 1;
}

typedef struct run_arg {
    const char *cli;
    const char *wfx;
    const char *json;
    const char *threads;
    int32_t     n_atoms;
} run_arg;

static int run_child(const void *p)
{
    const run_arg *a = (const run_arg *)p;
    double t0 = now_s();
    fflush(stdout);
    pid_t pid = fork();
    if (pid < 0) return 1;
    if (pid == 0) {
        execl(a->cli, a->cli, "run", a->wfx, "--bie", "auto", "--json", a->json, "--threads", a->threads, "-q",
              (char *)NULL);
        _exit(127);
    }
    int st = 0;
    if (waitpid(pid, &st, 0) != pid) return 1;
    double dt = now_s() - t0, peak = peak_mib(RUSAGE_CHILDREN);
    int code = WIFEXITED(st) ? WEXITSTATUS(st) : -1;
    /* does the summary carry basin interaction energies? */
    int has_bie = 0;
    FILE *f = fopen(a->json, "rb");
    if (f) {
        long len = (fseek(f, 0, SEEK_END) == 0) ? ftell(f) : -1;
        char *buf = (len > 0 && fseek(f, 0, SEEK_SET) == 0) ? (char *)malloc((size_t)len + 1u) : NULL;
        if (buf && fread(buf, 1, (size_t)len, f) == (size_t)len) {
            buf[len] = '\0';
            has_bie = strstr(buf, "\"has_bie\": 1") != NULL;
        }
        free(buf);
        fclose(f);
    }
    printf("  run   %3d atoms: %8.2f s  peak %9.1f MiB  exit %d  BIE %s\n", (int)a->n_atoms, dt, peak, code,
           has_bie ? "present" : "absent");
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "usage: %s <aim CLI> <work dir> [--run-max-atoms N] [--threads N] [n_carbon ...]\n", argv[0]);
        return 2;
    }
    const char *cli = argv[1], *dir = argv[2];
    int run_max = 50, threads = 8;
    const char *experimental = NULL;
    int ns[32], nn = 0;
    for (int i = 3; i < argc; ++i) {
        if (strcmp(argv[i], "--run-max-atoms") == 0 && i + 1 < argc) run_max = atoi(argv[++i]);
        else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) threads = atoi(argv[++i]);
        else if (strcmp(argv[i], "--experimental") == 0 && i + 1 < argc) experimental = argv[++i];
        else if (nn < 32 && atoi(argv[i]) > 0) ns[nn++] = atoi(argv[i]);
    }
    if (experimental) {
        const char *on = getenv("AIM_RUN_EXPERIMENTAL");
        if (!(on && strcmp(on, "1") == 0)) {
            fprintf(stderr, "SKIP: %s; set AIM_RUN_EXPERIMENTAL=1 to run it\n", experimental);
            return 77; /* SKIP_RETURN_CODE of the CTest case */
        }
    }
    if (nn == 0) {
        ns[0] = 3; ns[1] = 16; ns[2] = 33;
        nn = 3;
    }
    if (threads < 1) threads = 1;
    char thr[16];
    snprintf(thr, sizeof thr, "%d", threads);
    printf("n-alkane size ladder (load: aim_wfn_load_wfx; run: aim run --bie auto, up to %d atoms)\n", run_max);
    double prev_peak = NAN, prev_atoms = NAN;
    int fail = 0;
    for (int i = 0; i < nn; ++i) {
        int n = ns[i];
        int32_t na = 3 * n + 2;
        char wfx[1024], json[1024];
        snprintf(wfx, sizeof wfx, "%s/alkane_c%d.wfx", dir, n);
        snprintf(json, sizeof json, "%s/alkane_c%d.json", dir, n);
        gen_arg ga = {n, wfx, threads};
        if (in_child(gen_child, &ga) != 0) { fail = 1; continue; }
        int fds[2];
        if (pipe(fds) != 0) return 1;
        load_arg la = {wfx, na, fds[1]};
        int rc = in_child(load_child, &la);
        close(fds[1]);
        double rec[2] = {NAN, 0.0};
        if (read(fds[0], rec, sizeof rec) != (ssize_t)sizeof rec || rc != 0 || rec[1] != 1.0) fail = 1;
        close(fds[0]);
        if (isfinite(rec[0]) && rec[0] > 0.0) {
            if (isfinite(prev_peak) && (double)na > prev_atoms) {
                double expo = log(rec[0] / prev_peak) / log((double)na / prev_atoms);
                printf("  load memory exponent %.0f -> %d atoms: %.2f%s\n", prev_atoms, (int)na, expo,
                       expo > 1.5 ? "  FAIL (near-linear gate is 1.5)" : "");
                if (expo > 1.5) fail = 1;
            }
            prev_peak = rec[0];
            prev_atoms = (double)na;
        }
        if (na <= run_max) {
            run_arg ra = {cli, wfx, json, thr, na};
            (void)in_child(run_child, &ra);
        }
    }
    printf(fail ? "bench_scaling_ladder: FAILED\n" : "bench_scaling_ladder: done\n");
    return fail;
}
