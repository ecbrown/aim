/*
 * bench_ints_provider.c — matched native/libcint timing for small and medium symmetric molecules.
 * It is a manual benchmark executable, not a CTest and has no timing gate.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct bench_case {
    const char *name;
    aim_wfn *wfn;
} bench_case;

static double wall_seconds(void)
{
    struct timespec now;
    if (timespec_get(&now, TIME_UTC) != TIME_UTC) return NAN;
    return (double)now.tv_sec + 1e-9 * (double)now.tv_nsec;
}

static int parse_positive(const char *text, int *out)
{
    if (!text || !*text || !out) return 0;
    errno = 0;
    char *end = NULL;
    long value = strtol(text, &end, 10);
    if (errno || end == text || *end || value < 1 || value > INT32_MAX) return 0;
    *out = (int)value;
    return 1;
}

static aim_wfn *make_water(void)
{
    const double r = 1.81;
    const double Z[3] = {8.0, 1.0, 1.0};
    const double xyz[9] = {0.0, 0.0, 0.0, r * 0.7922, 0.0, -r * 0.6103,
                           -r * 0.7922, 0.0, -r * 0.6103};
    const int32_t shell_atom[4] = {0, 0, 1, 2};
    const int32_t shell_l[4] = {0, 1, 0, 0};
    const int32_t shell_nprim[4] = {1, 1, 1, 1};
    const double exponent[4] = {5.0, 1.4, 1.0, 1.0};
    const double coefficient[4] = {1.0, 1.0, 1.0, 1.0};
    const double occupation[1] = {2.0};
    const double orbital[6] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    return aim_wfn_create_gto(3, Z, xyz, 4, shell_atom, shell_l, shell_nprim, exponent, coefficient,
                              0, 1, 1, occupation, orbital);
}

static aim_wfn *make_methane(void)
{
    const double a = 2.05 / sqrt(3.0);
    const double Z[5] = {6.0, 1.0, 1.0, 1.0, 1.0};
    const double xyz[15] = {0.0, 0.0, 0.0, a, a, a, a, -a, -a, -a, a, -a, -a, -a, a};
    const int32_t shell_atom[6] = {0, 0, 1, 2, 3, 4};
    const int32_t shell_l[6] = {0, 1, 0, 0, 0, 0};
    const int32_t shell_nprim[6] = {1, 1, 1, 1, 1, 1};
    const double exponent[6] = {5.0, 1.4, 1.0, 1.0, 1.0, 1.0};
    const double coefficient[6] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    const double occupation[1] = {2.0};
    const double orbital[8] = {1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    return aim_wfn_create_gto(5, Z, xyz, 6, shell_atom, shell_l, shell_nprim, exponent, coefficient,
                              0, 1, 1, occupation, orbital);
}

static aim_ints *make_handle(const aim_wfn *wfn, const aim_ints_provider *provider, int32_t *status)
{
    if (!provider) return aim_ints_create(wfn);
    return aim_ints_create_with_provider(wfn, provider, status);
}

static double max_diff(const double *a, const double *b, size_t n)
{
    double maximum = 0.0;
    for (size_t i = 0; i < n; ++i) maximum = fmax(maximum, fabs(a[i] - b[i]));
    return maximum;
}

static int prepare_symmetry(const aim_wfn *wfn, const aim_ints *ints, size_t nn, const double *D,
                            double *S, double *T, double *V, double *H, aim_ints_sym **sym_out,
                            uint8_t *active, int32_t *n_active_out)
{
    if (aim_ints_int1e(ints, S, T, V) != AIM_OK) return 0;
    for (size_t i = 0; i < nn; ++i) H[i] = T[i] + V[i];

    aim_sym_group group;
    memset(&group, 0, sizeof(group));
    int32_t rc = aim_sym_detect_atoms(wfn->atomic_Z, NULL, NULL, NULL, wfn->n_atoms, wfn->atom_xyz,
                                      1e-7, 1e-8, &group);
    if (rc != AIM_OK) {
        aim_sym_group_free(&group);
        return 0;
    }
    aim_scf_sym_report report;
    memset(&report, 0, sizeof(report));
    report.block_check = -1;
    rc = aim_ints_sym_create(ints, &group, wfn->atom_xyz, S, H, 1e-10, sym_out, &report);
    aim_sym_group_free(&group);
    if (rc != AIM_OK || !*sym_out || aim_ints_sym_n_ops(*sym_out) < 2) return 0;

    double defect = 0.0;
    *n_active_out = aim_ints_sym_select(*sym_out, 1, D, 1e-12, active, &defect);
    return *n_active_out >= 2 && defect <= 1e-12;
}

static int time_int1e(const aim_ints *ints, int iterations, size_t nn, double *buffer, double *per_call)
{
    double start = wall_seconds();
    for (int i = 0; i < iterations; ++i) {
        if (aim_ints_int1e(ints, buffer, buffer + nn, buffer + 2u * nn) != AIM_OK) return 0;
    }
    *per_call = (wall_seconds() - start) / (double)iterations;
    return isfinite(*per_call) && *per_call >= 0.0;
}

static int time_jk(aim_ctx *ctx, const aim_ints *ints, int iterations, const double *D, double tau,
                   double *J, double *K, double *per_call)
{
    double start = wall_seconds();
    for (int i = 0; i < iterations; ++i) {
        if (aim_ints_jk(ctx, ints, 1, D, tau, J, K, NULL) != AIM_OK) return 0;
    }
    *per_call = (wall_seconds() - start) / (double)iterations;
    return isfinite(*per_call) && *per_call >= 0.0;
}

static int time_jk_sym(aim_ctx *ctx, const aim_ints *ints, const aim_ints_sym *sym, const uint8_t *active,
                       int iterations, const double *D, double tau, double *J, double *K, double *per_call)
{
    double start = wall_seconds();
    for (int i = 0; i < iterations; ++i) {
        if (aim_ints_jk_sym(ctx, ints, sym, active, 1, D, tau, J, K, NULL) != AIM_OK) return 0;
    }
    *per_call = (wall_seconds() - start) / (double)iterations;
    return isfinite(*per_call) && *per_call >= 0.0;
}

static int benchmark_case(const bench_case *test, const aim_ints_provider *provider, aim_ctx *ctx,
                          int setup_iterations, int call_iterations)
{
    const int32_t nao = aim_wfn_nao(test->wfn);
    const size_t nn = (size_t)nao * (size_t)nao;
    double *D = (double *)calloc(nn, sizeof(double));
    double *buffer = (double *)calloc(3u * nn, sizeof(double));
    double *matrices = (double *)calloc(8u * nn, sizeof(double));
    double *S[2] = {(double *)calloc(nn, sizeof(double)), (double *)calloc(nn, sizeof(double))};
    double *T[2] = {(double *)calloc(nn, sizeof(double)), (double *)calloc(nn, sizeof(double))};
    double *V[2] = {(double *)calloc(nn, sizeof(double)), (double *)calloc(nn, sizeof(double))};
    double *H[2] = {(double *)calloc(nn, sizeof(double)), (double *)calloc(nn, sizeof(double))};
    aim_ints *ints[2] = {NULL, NULL};
    aim_ints_sym *sym[2] = {NULL, NULL};
    uint8_t *active[2] = {NULL, NULL};
    int32_t n_active[2] = {0, 0};
    int ok = 0;
    if (!D || !buffer || !matrices || !S[0] || !S[1] || !T[0] || !T[1] || !V[0] || !V[1] ||
        !H[0] || !H[1]) goto done;
    for (int32_t i = 0; i < nao; ++i) D[(size_t)i * (size_t)nao + (size_t)i] = 1.0;

    for (int backend = 0; backend < 2; ++backend) {
        const aim_ints_provider *selected = backend ? provider : NULL;
        int32_t status = AIM_OK;
        aim_ints *warmup = make_handle(test->wfn, selected, &status);
        if (!warmup) {
            fprintf(stderr, "%s: %s warmup handle failed (%d)\n", test->name,
                    backend ? "provider" : "native", (int)status);
            goto done;
        }
        aim_ints_destroy(warmup);
        double start = wall_seconds();
        for (int i = 0; i < setup_iterations; ++i) {
            aim_ints *temporary = make_handle(test->wfn, selected, &status);
            if (!temporary) {
                fprintf(stderr, "%s: %s timed handle failed (%d)\n", test->name,
                        backend ? "provider" : "native", (int)status);
                goto done;
            }
            aim_ints_destroy(temporary);
        }
        const double setup_per = (wall_seconds() - start) / (double)setup_iterations;
        ints[backend] = make_handle(test->wfn, selected, &status);
        if (!ints[backend]) goto done;
        active[backend] = (uint8_t *)calloc(AIM_SYM_MAX_OPS, sizeof(uint8_t));
        if (!active[backend] ||
            !prepare_symmetry(test->wfn, ints[backend], nn, D, S[backend], T[backend], V[backend], H[backend],
                              &sym[backend], active[backend], &n_active[backend])) {
            fprintf(stderr, "%s: %s could not establish a nontrivial invariant symmetry group\n", test->name,
                    backend ? "provider" : "native");
            goto done;
        }
        printf("case=%s nao=%d shells=%d symmetry_ops=%d active_ops=%d backend=%s setup_ms=%.6f\n",
               test->name, (int)nao, (int)aim_ints_nshells(ints[backend]), (int)aim_ints_sym_n_ops(sym[backend]),
               (int)n_active[backend], backend ? provider->name : "native",
               1000.0 * setup_per);
    }

    {
        double *J0 = matrices, *K0 = matrices + nn, *J1 = matrices + 2u * nn, *K1 = matrices + 3u * nn;
        double *JS0 = matrices + 4u * nn, *KS0 = matrices + 5u * nn;
        double *JS1 = matrices + 6u * nn, *KS1 = matrices + 7u * nn;
        for (int backend = 0; backend < 2; ++backend) {
            if (aim_ints_jk(ctx, ints[backend], 1, D, 0.0, backend ? J1 : J0, backend ? K1 : K0, NULL) != AIM_OK ||
                aim_ints_jk_sym(ctx, ints[backend], sym[backend], active[backend], 1, D, 0.0,
                                backend ? JS1 : JS0, backend ? KS1 : KS0, NULL) != AIM_OK) goto done;
        }
        double full_err = fmax(max_diff(J0, J1, nn), max_diff(K0, K1, nn));
        double sym_err = fmax(max_diff(JS0, JS1, nn), max_diff(KS0, KS1, nn));
        if (full_err > 1e-10 || sym_err > 1e-10) {
            fprintf(stderr, "%s: provider parity failed (full %.3e, symmetry %.3e)\n", test->name, full_err, sym_err);
            goto done;
        }
        printf("case=%s parity_full_jk_abs=%.3e parity_sym_jk_abs=%.3e\n", test->name, full_err, sym_err);

        double int1e[2] = {0.0, 0.0};
        double jk_full_zero[2] = {0.0, 0.0}, jk_full_default[2] = {0.0, 0.0};
        double jk_sym_zero[2] = {0.0, 0.0}, jk_sym_default[2] = {0.0, 0.0};
        for (int backend = 0; backend < 2; ++backend) {
            if (!time_int1e(ints[backend], call_iterations, nn, buffer, &int1e[backend]) ||
                !time_jk(ctx, ints[backend], call_iterations, D, 0.0, backend ? J1 : J0, backend ? K1 : K0,
                         &jk_full_zero[backend]) ||
                !time_jk(ctx, ints[backend], call_iterations, D, AIM_INTS_TAU_DEFAULT,
                         backend ? J1 : J0, backend ? K1 : K0, &jk_full_default[backend]) ||
                !time_jk_sym(ctx, ints[backend], sym[backend], active[backend], call_iterations, D, 0.0,
                             backend ? JS1 : JS0, backend ? KS1 : KS0, &jk_sym_zero[backend]) ||
                !time_jk_sym(ctx, ints[backend], sym[backend], active[backend], call_iterations, D,
                             AIM_INTS_TAU_DEFAULT, backend ? JS1 : JS0, backend ? KS1 : KS0,
                             &jk_sym_default[backend])) goto done;
            printf("case=%s backend=%s int1e_ms=%.6f jk_full_tau0_ms=%.6f jk_full_default_ms=%.6f "
                   "jk_sym_tau0_ms=%.6f jk_sym_default_ms=%.6f checksum=%.9g\n",
                   test->name, backend ? provider->name : "native", 1000.0 * int1e[backend],
                   1000.0 * jk_full_zero[backend], 1000.0 * jk_full_default[backend],
                   1000.0 * jk_sym_zero[backend], 1000.0 * jk_sym_default[backend],
                   JS0[0] + KS0[0] + JS1[0] + KS1[0]);
        }
    }
    ok = 1;

done:
    for (int backend = 0; backend < 2; ++backend) {
        aim_ints_sym_destroy(sym[backend]);
        aim_ints_destroy(ints[backend]);
        free(active[backend]);
        free(S[backend]); free(T[backend]); free(V[backend]); free(H[backend]);
    }
    free(D); free(buffer); free(matrices);
    return ok;
}

int main(int argc, char **argv)
{
    if (argc < 2 || argc > 5) {
        fprintf(stderr, "usage: %s provider-library [threads [setup-iterations [call-iterations]]]\n", argv[0]);
        return 2;
    }
    int threads = 1, setup_iterations = 10, call_iterations = 100;
    if ((argc > 2 && !parse_positive(argv[2], &threads)) ||
        (argc > 3 && !parse_positive(argv[3], &setup_iterations)) ||
        (argc > 4 && !parse_positive(argv[4], &call_iterations))) {
        fprintf(stderr, "thread, setup, and call counts must be positive integers\n");
        return 2;
    }
    aim_ints_provider provider;
    int32_t status = AIM_OK;
    aim_ints_provider_dso *dso = aim_ints_provider_load(argv[1], NULL, &provider, &status);
    if (!dso) {
        fprintf(stderr, "cannot load provider %s (%d)\n", argv[1], (int)status);
        return 2;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, threads);
    if (!ctx) {
        aim_ints_provider_unload(dso);
        fprintf(stderr, "cannot create %d-worker context\n", threads);
        return 2;
    }
    bench_case cases[2] = {{"water-c2v", make_water()}, {"methane-td", make_methane()}};
    printf("provider=%s version=%s workers=%d setup_iterations=%d call_iterations=%d timing_gate=none\n",
           provider.name, provider.version, threads, setup_iterations, call_iterations);
    int rc = 0;
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        if (!cases[i].wfn || !benchmark_case(&cases[i], &provider, ctx, setup_iterations, call_iterations)) rc = 1;
    }
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) aim_wfn_destroy(cases[i].wfn);
    aim_ctx_destroy(ctx);
    aim_ints_provider_unload(dso);
    return rc;
}
