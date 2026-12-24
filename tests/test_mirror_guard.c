/*
 * test_mirror_guard.c -- a certified mirror plane guards ascents only where |n . grad ln rho| <= 1e-12.
 *
 * A state whose nuclear frame carries a certified mirror plane (N2/STO-3G, sigma_h on z = 0) can break that plane slightly
 * inside the symmetry certificate tolerance (for example under a weak uniform axial electric field F_z): the certified
 * plane must then be withdrawn as an ascent guard by name through the context progress observer, and basin integration
 * must still converge cleanly with zero unconverged basins. At F_z = 0, polished N2 keeps its mirror guards with zero
 * withdrawals. The stationary detector itself is not widened, because widening it would widen an uncaptured
 * nearest-attractor fallback.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(cond, ...)                                                               \
    do {                                                                               \
        if (!(cond)) {                                                                 \
            fprintf(stderr, "FAIL: ");                                                 \
            fprintf(stderr, __VA_ARGS__);                                              \
            fprintf(stderr, "\n");                                                     \
            return 1;                                                                  \
        }                                                                              \
    } while (0)

typedef struct guard_obs {
    int32_t n_withdrawn_msgs;
    int32_t n_met_unresolved_msgs;
    char    last_withdrawn[320];
} guard_obs;

static void on_progress(const aim_progress_event *ev, void *user)
{
    guard_obs *o = (guard_obs *)user;
    if (!o || !ev || !ev->detail) return;
    if (strstr(ev->detail, "are not guards of the ascents") != NULL) {
        ++o->n_withdrawn_msgs;
        (void)snprintf(o->last_withdrawn, sizeof(o->last_withdrawn), "%s", ev->detail);
    }
    if (strstr(ev->detail, "the estimates are met") != NULL) {
        ++o->n_met_unresolved_msgs;
    }
}

static int run_n2_field(aim_ctx *ctx, guard_obs *obs, double fz, double *sum_N_out, int32_t *rc_out)
{
    const double Z[2] = {7.0, 7.0};
    const double xyz[6] = {0.0, 0.0, -1.037, 0.0, 0.0, 1.037};
    const double field[3] = {0.0, 0.0, fz};
    double energy = 0.0;
    aim_wfn *w = NULL;
    aim_atom_result atoms[2];
    aim_basin_error errs[2];
    memset(obs, 0, sizeof(*obs));
    memset(atoms, 0, sizeof(atoms));
    memset(errs, 0, sizeof(errs));
    if (fz == 0.0) {
        w = aim_wfn_from_geometry_basis(ctx, 2, Z, xyz, 0, 0, "sto-3g", &energy);
    } else {
        w = aim_wfn_from_geometry_basis_field(ctx, 2, Z, xyz, 0, 0, "sto-3g", field, &energy);
    }
    CHECK(w != NULL, "N2/sto-3g Fz=%.2e: SCF failed: %s", fz, aim_last_error_detail());
    int32_t rc = aim_integrate_basins_tol(ctx, w, 1e-4, 1e-3, 0, atoms, errs);
    double sum_N = atoms[0].N + atoms[1].N;
    aim_wfn_destroy(w);
    if (sum_N_out) *sum_N_out = sum_N;
    if (rc_out) *rc_out = rc;
    return 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, aim_test_thread_count());
    CHECK(ctx != NULL, "aim_ctx_create failed");
    guard_obs obs;
    CHECK(aim_ctx_set_progress(ctx, on_progress, &obs) == AIM_OK, "aim_ctx_set_progress failed");

    /* 1. Field-free polished N2/sto-3g keeps every certified mirror guard bit-for-bit. */
    double sum_N0 = 0.0;
    int32_t rc0 = 0;
    if (run_n2_field(ctx, &obs, 0.0, &sum_N0, &rc0) != 0) {
        aim_ctx_destroy(ctx);
        return 1;
    }
    CHECK(rc0 == AIM_OK, "N2 Fz=0 integration failed (rc=%d: %s)", (int)rc0, aim_last_error_detail());
    CHECK(fabs(sum_N0 - 14.0) < 1e-3, "N2 Fz=0 sum_N=%.6f expected ~14", sum_N0);
    CHECK(obs.n_withdrawn_msgs == 0, "N2 Fz=0 unexpectedly withdrew mirror guard: %s", obs.last_withdrawn);
    CHECK(obs.n_met_unresolved_msgs == 0, "N2 Fz=0 reported met-but-unresolved basin");

    /* 2. Weak axial electric field breaks sigma_h by > 1e-12 while the certificate still holds:
     *    the broken plane must be withdrawn by name and every basin must converge cleanly. */
    static const double fields[] = {1e-10, 3e-10, 1e-9, 3e-9, 1e-8};
    int saw_withdrawal = 0;
    for (size_t i = 0; i < sizeof(fields) / sizeof(fields[0]); ++i) {
        double sum_N = 0.0;
        int32_t rc = 0;
        if (run_n2_field(ctx, &obs, fields[i], &sum_N, &rc) != 0) {
            aim_ctx_destroy(ctx);
            return 1;
        }
        CHECK(rc == AIM_OK, "N2 Fz=%.2e integration failed (rc=%d: %s)", fields[i], (int)rc, aim_last_error_detail());
        CHECK(fabs(sum_N - 14.0) < 1e-3, "N2 Fz=%.2e sum_N=%.6f expected ~14", fields[i], sum_N);
        CHECK(obs.n_met_unresolved_msgs == 0, "N2 Fz=%.2e reported met-but-unresolved basin", fields[i]);
        if (obs.n_withdrawn_msgs > 0) {
            saw_withdrawal = 1;
            printf("mirror_guard: Fz=%.2e withdrew broken guard (%s)\n", fields[i], obs.last_withdrawn);
            break;
        }
    }
    CHECK(saw_withdrawal, "no axial field in 1e-10..1e-8 au triggered named mirror-guard withdrawal");

    aim_ctx_destroy(ctx);
    printf("PASS: c_mirror_guard (F=0 kept guards, weak axial field withdrew broken sigma_h and converged cleanly)\n");
    return 0;
}
