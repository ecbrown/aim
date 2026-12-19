/*
 * test_basins_refusal.c - a density with no isolated attractor is refused with a named reason (CONVENTIONS.md K3,
 * blocker B25): after its critical-point graph is written the run ends with AIM_ERR_UNSUPPORTED, /aim/status "refused"
 * and the reason in the file, and no basin table is written (an empty one with a generic status would read as N = 0).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "basins_refusal_fixture.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
#  include <process.h>
#  define AIM_TEST_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_TEST_PID() ((int)getpid())
#endif

static int g_failures = 0;
#define CHECK(cond, msg) \
    do { if (!(cond)) { fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); ++g_failures; } } while (0)

static void scratch(char *out, size_t cap, const char *name)
{
    (void)snprintf(out, cap, "%s/refusal_%d_%s", AIM_BINARY_DIR, AIM_TEST_PID(), name);
}

static int refusal_without_attractor(aim_ctx *ctx)
{
    char wfx[1024], h5[1024];
    scratch(wfx, sizeof(wfx), "pshell.wfx");
    scratch(h5, sizeof(h5), "pshell.aimh5");
    (void)remove(h5);
    CHECK(k3_write_p_shell(wfx) && aim_wfx_to_h5(wfx, h5) == AIM_OK, "write the p-shell fixture");

    int32_t n_cps = 0, n_rows = 0;
    CHECK(aim_h5_run_project(ctx, h5, AIM_H5_BIE_AUTO, 0, &n_cps, &n_rows) == AIM_ERR_UNSUPPORTED,
          "a density with no isolated attractor is refused");
    char code[64] = {0}, reason[1024] = {0};
    int32_t n_degenerate = -1;
    CHECK(aim_h5_read_project_refusal(h5, code, sizeof(code), reason, sizeof(reason), &n_degenerate) == AIM_OK,
          "the file states that the run was refused");
    CHECK(strcmp(code, "no_isolated_attractor") == 0, "the code names the cause");
    CHECK(strstr(reason, "no isolated attractor") != NULL && strstr(reason, "degenerate maximum manifold") != NULL,
          "the reason says: no isolated attractor, degenerate maximum manifold");
    CHECK(n_degenerate > 0, "the continuum of maxima reached the search as degenerate zeros");
    int32_t n_rows_read = 0;
    CHECK(aim_h5_read_basins(h5, &n_rows_read, NULL, 0, NULL, NULL) != AIM_OK,
          "no basin table is written: an empty one would read as N = 0");
    CHECK(aim_h5_read_project_refusal(h5, NULL, 0, NULL, 0, NULL) == AIM_OK, "the reasons are optional to read");
    char small[8];
    CHECK(aim_h5_read_project_refusal(h5, NULL, 0, small, sizeof(small), NULL) == AIM_ERR_RANGE,
          "a buffer too small is reported");
    /* a completed run is not a refusal */
    char wfx_ok[1024], h5_ok[1024];
    scratch(wfx_ok, sizeof(wfx_ok), "s_atom_ok.wfx");
    scratch(h5_ok, sizeof(h5_ok), "s_atom_ok.aimh5");
    (void)remove(h5_ok);
    CHECK(k3_write_s_atom(wfx_ok) && aim_wfx_to_h5(wfx_ok, h5_ok) == AIM_OK &&
          aim_h5_run_project(ctx, h5_ok, AIM_H5_BIE_OFF, 0, &n_cps, &n_rows) == AIM_OK &&
          aim_h5_read_project_refusal(h5_ok, NULL, 0, NULL, 0, NULL) == AIM_ERR_UNSUPPORTED,
          "a completed run is not a refusal");
    (void)remove(wfx); (void)remove(h5); (void)remove(wfx_ok); (void)remove(h5_ok);
    return 0;
}

int main(void)
{
    if (!aim_has_hdf5()) {
        printf("basins_refusal: HDF5 is not available; nothing to test\n");
        return 0;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
    if (!ctx) {
        fprintf(stderr, "FAIL: context\n");
        return 1;
    }
    refusal_without_attractor(ctx);
    aim_ctx_destroy(ctx);
    if (g_failures) {
        fprintf(stderr, "basins_refusal: %d check(s) failed\n", g_failures);
        return 1;
    }
    printf("basins_refusal: all checks passed\n");
    return 0;
}
