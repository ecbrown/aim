/*
 * test_london_refusal.c -- a state of London (GIAO) orbitals in a magnetic field is refused before its topology, with
 * its own reason: the evaluators do not apply the orbitals' phase factors, so every observable would be wrong at first
 * order in the field. The same state with the London flag and no field is analysed as before.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failed;
#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

/* Water with the field block and the London flag of a ChronusQ GIAO export appended. */
static int write_london_water(const char *path, double bz)
{
    FILE *in = fopen(AIM_SOURCE_DIR "/tests/data/h2o_rhf_631gs.wfx", "rb");
    FILE *out = in ? fopen(path, "wb") : NULL;
    int ok = in && out;
    char buf[8192];
    size_t n;
    while (ok && (n = fread(buf, 1, sizeof(buf), in)) > 0) ok = fwrite(buf, 1, n, out) == n;
    if (ok) {
        ok = fprintf(out, "<External Electromagnetic Fields>\n 0.0 0.0 0.0\n 0.0 0.0 %.17g\n"
                          "</External Electromagnetic Fields>\n<London GIAO Flag>\n 1\n</London GIAO Flag>\n",
                     bz) > 0;
    }
    if (in) fclose(in);
    if (out && fclose(out) != 0) ok = 0;
    return ok;
}

static int32_t run_graph(aim_ctx *ctx, const char *wfx, const char *h5, int32_t *n_cps)
{
    (void)remove(h5);
    int32_t rc = aim_wfx_to_h5(wfx, h5);
    if (rc != AIM_OK) return rc;
    aim_h5_project_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.compute_bie = AIM_H5_BIE_OFF;
    opt.graph_only = 1;
    opt.scale_factor = 1.0;
    int32_t n_atoms = 0;
    return aim_h5_run_project_ext(ctx, h5, &opt, n_cps, &n_atoms);
}

int main(void)
{
    const char *wfx = AIM_BINARY_DIR "/test_london_refusal.wfx";
    const char *h5 = AIM_BINARY_DIR "/test_london_refusal.aimh5";
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    if (!ctx) return 1;

    int32_t n_cps = -1;
    CHECK(write_london_water(wfx, 0.5), "write the London water in a field");
    int32_t rc = run_graph(ctx, wfx, h5, &n_cps);
    const char *detail = aim_last_error_detail();
    CHECK(rc == AIM_ERR_UNSUPPORTED && n_cps == 0 && detail && strstr(detail, "London"),
          "London orbitals in a field are refused before the topology (rc=%d cps=%d): %s", (int)rc, (int)n_cps,
          detail ? detail : "");

    n_cps = -1;
    CHECK(write_london_water(wfx, 0.0), "write the London water without a field");
    rc = run_graph(ctx, wfx, h5, &n_cps);
    CHECK(rc == AIM_OK && n_cps == 5, "the London flag without a field is analysed (rc=%d cps=%d): %s", (int)rc,
          (int)n_cps, aim_last_error_detail());

    aim_ctx_destroy(ctx);
    (void)remove(wfx);
    (void)remove(h5);
    return failed ? 1 : 0;
}
