/*
 * test_lp64_ilp64.c — Dual LP64/ILP64/LLP64/ILP32 public C17 ABI and *_i64 host bridge verification.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

int main(void)
{
    const char *dm = aim_data_model_name();
    if (!expect(dm != NULL && (strcmp(dm, "LP64") == 0 || strcmp(dm, "ILP64") == 0 ||
                               strcmp(dm, "LLP64") == 0 || strcmp(dm, "ILP32") == 0),
                "aim_data_model_name valid")) {
        return 1;
    }
    int32_t def_bits = aim_default_int_bits();
    if (!expect(def_bits == AIM_DEFAULT_INT_BITS && (def_bits == 64 || def_bits == 32),
                "aim_default_int_bits valid (64 ILP64 default)")) {
        return 1;
    }
#if !defined(AIM_HOSTED_LP64)
    if (!expect(def_bits == 64 && sizeof(aim_host_int) == 8, "default build uses ILP64 (64-bit aim_host_int)")) {
        return 1;
    }
#endif
    int32_t bits = aim_linalg_int_bits();
    int32_t tier = aim_linalg_tier();
    if (!expect(bits == 0 || bits == 32 || bits == 64 || bits == -32 || bits == -64, "valid detected integer width")) {
        return 1;
    }
    if (tier == AIM_LINALG_INTERNAL) {
        if (!expect(bits <= 0, "internal tier reports 0 or negative fallback bits")) return 1;
    } else {
        if (!expect(bits == 32 || bits == 64, "external tier reports 32 or 64 bits")) return 1;
    }

    /* 1. Native int64_t linear algebra parity and overflow bounds */
    const double A[9] = {5.0, 1.0, 0.2,  1.0, 3.5, -0.4,  0.2, -0.4, 2.2};
    const double B[9] = {1.0, 0.5, 0.0,  0.0, 1.0, -0.5,  0.25, 0.0, 1.0};
    double C32[9] = {0}, C64[9] = {0};
    if (!expect(aim_dgemm(0, 0, 3, 3, 3, 1.0, A, B, 0.0, C32) == AIM_OK, "dgemm 32")) return 1;
    if (!expect(aim_dgemm_i64(0, 0, 3, 3, 3, 1.0, A, B, 0.0, C64) == AIM_OK, "dgemm i64")) return 1;
    if (!expect(memcmp(C32, C64, sizeof(C32)) == 0, "dgemm i64 parity")) return 1;

    double ev32[3], V32[9], ev64[3], V64[9];
    if (!expect(aim_dsyev(3, A, ev32, V32) == AIM_OK, "dsyev 32")) return 1;
    if (!expect(aim_dsyev_i64(3, A, ev64, V64) == AIM_OK, "dsyev i64")) return 1;
    if (!expect(memcmp(ev32, ev64, sizeof(ev32)) == 0 && memcmp(V32, V64, sizeof(V32)) == 0,
                "dsyev i64 parity")) {
        return 1;
    }

    for (int e = -990; e <= 990; e += 1980) {
        double scaled[4] = {ldexp(3.0, e), ldexp(1.0, e), ldexp(1.0, e), ldexp(3.0, e)};
        if (!expect(aim_dsyev_i64(2, scaled, ev64, NULL) == AIM_OK &&
                    fabs(ldexp(ev64[0], -e) - 2.0) < 1e-14 &&
                    fabs(ldexp(ev64[1], -e) - 4.0) < 1e-14, "eigenvalues of scaled SPD matrix")) return 1;
    }
    const double rhs[3] = {1.0, -1.5, 2.0};
    double X32[3], X64[3];
    if (!expect(aim_cholesky_solve(3, 1, A, rhs, X32) == AIM_OK, "cholesky 32")) return 1;
    if (!expect(aim_cholesky_solve_i64(3, 1, A, rhs, X64) == AIM_OK, "cholesky i64")) return 1;
    if (!expect(memcmp(X32, X64, sizeof(X32)) == 0, "cholesky i64 parity")) return 1;

    const double Hr[4] = {2.0, 0.5, 0.5, 3.0};
    const double Hi[4] = {0.0, -0.8, 0.8, 0.0};
    double he32[2], ur32[4], ui32[4], he64[2], ur64[4], ui64[4];
    if (!expect(aim_hermitian_eig(2, Hr, Hi, he32, ur32, ui32) == AIM_OK &&
                aim_hermitian_eig_i64(2, Hr, Hi, he64, ur64, ui64) == AIM_OK &&
                memcmp(he32, he64, sizeof(he32)) == 0,
                "hermitian_eig i64 parity")) {
        return 1;
    }

    const double Qblk[16] = {
        2.0, 0.3, 0.3, 3.1,
        0.0,-0.2, 0.2, 0.0,
        0.0, 0.4,-0.4, 0.0,
        0.0,-0.1, 0.1, 0.0
    };
    double qe32[2], qv32[16], qe64[2], qv64[16];
    if (!expect(aim_quat_eig(2, Qblk, qe32, qv32) == AIM_OK &&
                aim_quat_eig_i64(2, Qblk, qe64, qv64) == AIM_OK &&
                memcmp(qe32, qe64, sizeof(qe32)) == 0,
                "quat_eig i64 parity")) {
        return 1;
    }

    /* Byte sizes must fit even when the individual dimensions fit the ABI. */
    if (!expect(aim_dgemm_i64(0, 0, INT64_MAX, 2, 1, 1.0, A, B, 0.0, C64) == AIM_ERR_RANGE,
                "addressability checked before BLAS")) return 1;
    if (!expect(aim_dsyev(INT32_MAX, A, ev32, V32) == AIM_ERR_RANGE,
                "square double storage bound checked before eigensolve")) return 1;
    const int64_t over32 = (int64_t)INT32_MAX + 1LL;
    if (!expect(aim_dsyev_i64(over32, A, ev64, V64) == AIM_ERR_RANGE, "dsyev_i64 overflow rejected")) return 1;
    if (!expect(aim_cholesky_solve_i64(over32, 1, A, rhs, X64) == AIM_ERR_RANGE, "cholesky_i64 overflow")) return 1;
    if (!expect(aim_hermitian_eig_i64(over32, Hr, Hi, he64, ur64, ui64) == AIM_ERR_RANGE, "hermitian_i64 overflow")) return 1;
    if (!expect(aim_quat_eig_i64(over32, Qblk, qe64, qv64) == AIM_ERR_RANGE, "quat_i64 overflow")) return 1;
    /* An addressable oversized GEMM can be panel-tiled across an LP64 BLAS.
     * Do not pass tiny stack matrices with over32 dimensions here: the public
     * pointer API cannot infer their allocation extents. Unaddressable byte
     * sizes are rejected above, before the provider sees any pointer. */

    /* 2. Native int64_t GTO and raw-primitive wavefunction constructors */
    const double Z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const int32_t sa32[2] = {0, 1}, sl32[2] = {0, 0}, sn32[2] = {1, 1};
    const int64_t sa64[2] = {0, 1}, sl64[2] = {0, 0}, sn64[2] = {1, 1};
    const double exps[2] = {0.8, 0.8}, cfs[2] = {1.0, 1.0}, occ[1] = {2.0}, Cmo[2] = {0.58, 0.58};
    aim_wfn *wg32 = aim_wfn_create_gto(2, Z, xyz, 2, sa32, sl32, sn32, exps, cfs, 0, 1, 1, occ, Cmo);
    aim_wfn *wg64 = aim_wfn_create_gto_i64(2, Z, xyz, 2, sa64, sl64, sn64, exps, cfs, 0, 1, 1, occ, Cmo);
    if (!expect(wg32 != NULL && wg64 != NULL, "create_gto_i64 succeeds")) return 1;

    const double qpt[3] = {0.1, -0.2, 0.3};
    double r32 = 0.0, r64 = 0.0;
    if (!expect(aim_eval_density_batch(NULL, wg32, 1, qpt, 0, 0, &r32, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                aim_eval_density_batch(NULL, wg64, 1, qpt, 0, 0, &r64, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                fabs(r32 - r64) == 0.0,
                "create_gto_i64 bit-exact density parity")) {
        aim_wfn_destroy(wg32); aim_wfn_destroy(wg64);
        return 1;
    }
    aim_wfn_destroy(wg32);
    aim_wfn_destroy(wg64);

    if (!expect(aim_wfn_create_gto_i64(over32, Z, xyz, 2, sa64, sl64, sn64, exps, cfs, 0, 1, 1, occ, Cmo) == NULL,
                "create_gto_i64 rejects > INT32_MAX")) {
        return 1;
    }

    const int32_t kt32[2] = {1, 1};
    const int64_t kt64[2] = {1, 1};
    int32_t st32 = 0;
    int64_t st64 = 0;
    double rw = sqrt(pow(2.0 * 0.8 / 3.14159265358979323846, 1.5)) * 0.58;
    const double rawC[2] = {rw, rw};
    aim_wfn *wr32 = aim_wfn_create_raw_prims(2, Z, xyz, 2, sa32, kt32, NULL, exps, 1, occ, rawC, NULL, 0, NULL, NULL, &st32);
    aim_wfn *wr64 = aim_wfn_create_raw_prims_i64(2, Z, xyz, 2, sa64, kt64, NULL, exps, 1, occ, rawC, NULL, 0, NULL, NULL, &st64);
    if (!expect(wr32 != NULL && wr64 != NULL && st32 == AIM_OK && st64 == AIM_OK, "create_raw_prims_i64 succeeds")) {
        return 1;
    }
    double p32 = 0.0, p64 = 0.0;
    if (!expect(aim_eval_density_batch(NULL, wr32, 1, qpt, 0, 0, &p32, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                aim_eval_density_batch(NULL, wr64, 1, qpt, 0, 0, &p64, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                fabs(p32 - p64) == 0.0,
                "create_raw_prims_i64 bit-exact density parity")) {
        aim_wfn_destroy(wr32); aim_wfn_destroy(wr64);
        return 1;
    }
    aim_wfn_destroy(wr32);
    aim_wfn_destroy(wr64);

    if (!expect(aim_wfn_create_raw_prims_i64(2, Z, xyz, over32, sa64, kt64, NULL, exps, 1, occ, rawC, NULL, 0, NULL, NULL, &st64) == NULL &&
                st64 == AIM_ERR_RANGE,
                "create_raw_prims_i64 overflow returns AIM_ERR_RANGE")) {
        return 1;
    }

    printf("PASS: integer API and BLAS dispatch (model=%s, blas_bits=%d, tier=%d)\n",
           dm, (int)bits, (int)tier);
    return 0;
}
