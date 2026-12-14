/*
 * test_inertia.c — Rank and signature of small symmetric matrices
 *
 * tests/data/inertia_vectors.txt: 216 spacetime Hessians of computed densities (108 points, each with the time
 * coordinate t in atomic units and x0 = c t), one per line: rank, signature, 16 entries. The expected values were
 * obtained independently of libaim (analytically known null directions; numpy eigenvalue signs otherwise).
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int failures = 0;

static void check(int ok, const char *what)
{
    if (!ok) {
        fprintf(stderr, "FAIL: %s\n", what);
        ++failures;
    }
}

static void expect(int32_t n, const double *a, const double *err, int32_t pos, int32_t neg, int32_t zero, int32_t und,
                   const char *what)
{
    int32_t in[4] = {-1, -1, -1, -1};
    int32_t rc = aim_symmetric_inertia(n, a, err, 0.0, in);
    if (rc != (und ? AIM_ERR_CONVERGE : AIM_OK) || in[0] != pos || in[1] != neg || in[2] != zero || in[3] != und) {
        fprintf(stderr, "FAIL: %s: rc=%d (%d,%d,%d,%d)\n", what, (int)rc, (int)in[0], (int)in[1], (int)in[2],
                (int)in[3]);
        ++failures;
    }
}

static void stored_vectors(void)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s/tests/data/inertia_vectors.txt", AIM_SOURCE_DIR);
    FILE *f = fopen(path, "r");
    int count = 0;
    if (!f || fscanf(f, "%d", &count) != 1 || count != 216) {
        check(0, "cannot read inertia_vectors.txt");
        if (f) fclose(f);
        return;
    }
    int right = 0, undetermined = 0, full_rank_lost = 0;
    for (int v = 0; v < count; ++v) {
        int rank = 0, sig = 0;
        double h[16];
        int ok = fscanf(f, "%d %d", &rank, &sig) == 2;
        for (int i = 0; ok && i < 16; ++i) ok = fscanf(f, "%lf", &h[i]) == 1;
        if (!ok) {
            check(0, "short vector file");
            break;
        }
        int32_t in[4], rs[2];
        int32_t rc = aim_symmetric_inertia(4, h, NULL, 0.0, in);
        int pos = (rank + sig) / 2, neg = (rank - sig) / 2;
        if (rc == AIM_OK) {
            /* a decided answer is never wrong on these matrices */
            if (in[0] == pos && in[1] == neg) ++right;
            else check(0, "decided inertia differs from the independent value");
        } else {
            ++undetermined;
            check(rc == AIM_ERR_CONVERGE && in[3] > 0 && in[0] <= pos && in[1] <= neg &&
                      in[0] + in[1] + in[3] >= rank,
                  "undetermined answer inconsistent with the independent value");
            if (in[0] + in[1] < rank) ++full_rank_lost;
        }
        check(aim_spacetime_sylvester_4d(h, 0.0, rs) == rc && rs[0] == in[0] + in[1] && rs[1] == in[0] - in[1],
              "aim_spacetime_sylvester_4d differs from aim_symmetric_inertia");
    }
    fclose(f);
    printf("vectors: %d decided and right, %d with undetermined eigenvalues (%d short of the independent rank)\n",
           right, undetermined, full_rank_lost);
    check(right == 144 && undetermined == 72 && full_rank_lost == 4, "number of decided vectors");
}

int main(void)
{
    /* the reported defect: a threshold relative to the largest eigenvalue made this rank 3 */
    double d[16] = {0.0};
    d[0] = d[5] = d[10] = -1e9;
    d[15] = -1e-2;
    expect(4, d, NULL, 0, 4, 0, 0, "diag(-1e9,-1e9,-1e9,-1e-2)");
    d[15] = -1e-2 / (137.035999084 * 137.035999084);
    /* in x0 = c t the curvature is 5e-16 of the largest entry: without an error bound it cannot be told from rounding,
     * and is reported so; with the entries known to 1e-12 of themselves both time units give the same rank */
    expect(4, d, NULL, 0, 3, 0, 1, "the same with x0 = c t, no error bounds");
    double rel[16] = {0.0};
    for (int i = 0; i < 4; ++i) rel[5 * i] = 1e-12 * fabs(d[5 * i]);
    expect(4, d, rel, 0, 4, 0, 0, "x0 = c t with error bounds");
    d[15] = -1e-2;
    rel[15] = 1e-14;
    expect(4, d, rel, 0, 4, 0, 0, "t with error bounds");
    d[15] = 0.0;
    expect(4, d, NULL, 0, 3, 1, 0, "exact zero row");

    /* Symmetric averaging and eigensolving must retain a matrix at the subnormal boundary. */
    const double tiny = nextafter(0.0, 1.0);
    static const double subnormal_shape[4] = {1.0, 2.0, 2.0, 5.0};
    double subnormal[4], subnormal_err[4], subnormal_exact_err[4] = {0.0};
    for (int i = 0; i < 4; ++i) {
        subnormal[i] = tiny * subnormal_shape[i];
        subnormal_err[i] = 2.0 * tiny;
    }
    expect(2, subnormal, NULL, 2, 0, 0, 0, "subnormal positive definite matrix");
    expect(2, subnormal, subnormal_exact_err, 2, 0, 0, 0, "subnormal positive definite matrix with zero error bounds");
    expect(2, subnormal, subnormal_err, 1, 0, 0, 1, "subnormal matrix inside entry error bounds");

    /* The averaging path must also remain finite near DBL_MAX; a large error bound is unresolved. */
    double large_spd[4] = {DBL_MAX, 0.0, 0.0, DBL_MAX};
    double large_err[4] = {DBL_MAX, 0.0, 0.0, DBL_MAX};
    expect(2, large_spd, NULL, 2, 0, 0, 0, "large finite positive definite matrix");
    expect(2, large_spd, large_err, 0, 0, 0, 2, "large finite matrix with unresolved error bounds");
    double large_asymmetric[4] = {0.0, DBL_MAX, nextafter(DBL_MAX, 0.0), 0.0};
    expect(2, large_asymmetric, NULL, 1, 1, 0, 0, "large finite asymmetric input average");

    /* a full-rank indefinite matrix and rescaled copies of it, uniformly and per coordinate */
    static const double base[16] = {2.0, 1.0,  0.3, -0.2, 1.0, -1.5, 0.4, 0.1,
                                    0.3, 0.4,  0.7, 0.5,  -0.2, 0.1, 0.5, -0.9};
    int32_t ref[4];
    check(aim_symmetric_inertia(4, base, NULL, 0.0, ref) == AIM_OK && ref[0] + ref[1] == 4, "base matrix");
    static const double scale[6] = {1e-300, 1e-20, 1e-16, 1.0, 1e18, 1e300};
    for (int s = 0; s < 6; ++s) {
        double a[16];
        for (int i = 0; i < 16; ++i) a[i] = scale[s] * base[i];
        expect(4, a, NULL, ref[0], ref[1], 0, 0, "uniformly rescaled copy");
        for (int n = 2; n <= 3; ++n) {
            double b[9], c[9];
            int32_t one[4];
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    b[n * i + j] = base[4 * i + j];
                    c[n * i + j] = a[4 * i + j];
                }
            }
            check(aim_symmetric_inertia(n, b, NULL, 0.0, one) == AIM_OK, "leading block");
            expect(n, c, NULL, one[0], one[1], 0, 0, "rescaled leading block");
        }
    }
    static const double unit[4] = {1.0, 1e-5, 1e3, 1e-7};
    double a[16];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) a[4 * i + j] = unit[i] * unit[j] * base[4 * i + j];
    }
    expect(4, a, NULL, ref[0], ref[1], 0, 0, "coordinates in different units");

    /* an exactly singular block is undetermined, not silently of lower rank */
    static const double sing[4] = {1.0, 1.0, 1.0, 1.0};
    expect(2, sing, NULL, 1, 0, 0, 1, "singular 2 x 2");

    /* error bounds decide: the same entry is noise or curvature according to its stated error */
    double h[16] = {0.0}, e[16] = {0.0};
    h[0] = h[5] = -0.25;
    h[10] = 0.18;
    h[15] = 2.8e-17;
    for (int i = 0; i < 4; ++i) e[5 * i] = 1e-15;
    expect(4, h, e, 1, 2, 0, 1, "curvature below its error bound");
    e[15] = 1e-20;
    expect(4, h, e, 2, 2, 0, 0, "curvature above its error bound");
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            a[4 * i + j] = unit[i] * unit[j] * h[4 * i + j];
            d[4 * i + j] = unit[i] * unit[j] * e[4 * i + j];
        }
    }
    expect(4, a, d, 2, 2, 0, 0, "error bounds in other units");

    /* a purely antisymmetric input has a zero symmetric part but no zero row: undetermined (review L5) */
    static const double anti[4] = {0.0, 1.0, -1.0, 0.0};
    expect(2, anti, NULL, 0, 0, 0, 2, "antisymmetric input");

    int32_t in[4];
    check(aim_symmetric_inertia(5, base, NULL, 0.0, in) == AIM_ERR_ARG &&
              aim_symmetric_inertia(4, NULL, NULL, 0.0, in) == AIM_ERR_ARG,
          "argument checks");
    h[0] = NAN;
    check(aim_symmetric_inertia(4, h, NULL, 0.0, in) == AIM_ERR_ARG, "non-finite entry");

    stored_vectors();
    if (failures) {
        fprintf(stderr, "%d failure(s)\n", failures);
        return 1;
    }
    printf("symmetric inertia: all checks passed\n");
    return 0;
}
