/*
 * test_london_refusal.c -- what a state of London (GIAO) orbitals in a magnetic field still refuses, and with which code.
 *
 * The evaluators of the density apply the phase factors of the orbitals (c_london_density checks them against closed
 * forms), so the topology and the populations of such a state are reported. What needs more is refused before anything
 * is stored as a result, each with its own code:
 *   magnetic_field_energy_unsupported  the basin interaction energies (the pair density of the phased orbitals, the
 *                                      kinetic energy of the mechanical momentum with the Zeeman terms),
 *   london_orbitals_unsupported        a state that cannot be phased (an explicit vector potential),
 *   london_spinor_unsupported          two- and four-component spinors,
 *   london_multicomponent_unsupported  quantum species, whose phases are those of their own charge.
 * The London flag without a field has phases of 1 and is analysed as before.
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

/* A fixture with the field block and the London flag of a ChronusQ GIAO export appended, and optionally an explicit
 * vector potential. */
static int write_london(const char *src, const char *path, double bz, int vector_potential)
{
    FILE *in = fopen(src, "rb");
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
    if (ok && vector_potential) {
        ok = fprintf(out, "<External Vector Potential>\n 0.0 0.0 0.1\n</External Vector Potential>\n") > 0;
    }
    if (in) fclose(in);
    if (out && fclose(out) != 0) ok = 0;
    return ok;
}

static int32_t run_project(aim_ctx *ctx, const char *wfx, const char *h5, int32_t bie, int32_t graph_only, int32_t *n_cps)
{
    (void)remove(h5);
    int32_t rc = aim_wfx_to_h5(wfx, h5);
    if (rc != AIM_OK) return rc;
    aim_h5_project_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.compute_bie = bie;
    opt.graph_only = graph_only;
    opt.scale_factor = 1.0;
    int32_t n_atoms = 0;
    return aim_h5_run_project_ext(ctx, h5, &opt, n_cps, &n_atoms);
}

static int refused_with(const char *h5, const char *want)
{
    char code[96] = "", why[256] = "";
    return aim_h5_read_project_refusal(h5, code, sizeof(code), why, sizeof(why), NULL) == AIM_OK && strcmp(code, want) == 0;
}

int main(void)
{
    const char *wfx = AIM_BINARY_DIR "/test_london_refusal.wfx";
    const char *h5 = AIM_BINARY_DIR "/test_london_refusal.aimh5";
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    if (!ctx) return 1;
    const char *water = AIM_SOURCE_DIR "/tests/data/h2o_rhf_631gs.wfx";

    /* the phased water in a field is analysed, its basin interaction energies are not */
    int32_t n_cps = -1;
    CHECK(write_london(water, wfx, 0.5, 0), "write the London water in a field");
    int32_t rc = run_project(ctx, wfx, h5, AIM_H5_BIE_OFF, 1, &n_cps);
    CHECK(rc == AIM_OK && n_cps >= 5, "London orbitals in a field: the topology is reported (rc=%d cps=%d): %s", (int)rc,
          (int)n_cps, aim_last_error_detail());
    n_cps = -1;
    rc = run_project(ctx, wfx, h5, AIM_H5_BIE_ON, 0, &n_cps);
    CHECK(rc == AIM_ERR_UNSUPPORTED && n_cps == 0 && refused_with(h5, "magnetic_field_energy_unsupported"),
          "--bie on is refused with its code (rc=%d cps=%d)", (int)rc, (int)n_cps);

    /* the London flag without a field has phases of 1 and is analysed as before */
    n_cps = -1;
    CHECK(write_london(water, wfx, 0.0, 0), "write the London water without a field");
    rc = run_project(ctx, wfx, h5, AIM_H5_BIE_OFF, 1, &n_cps);
    CHECK(rc == AIM_OK && n_cps == 5, "the London flag without a field is analysed (rc=%d cps=%d): %s", (int)rc,
          (int)n_cps, aim_last_error_detail());

    /* an explicit vector potential changes the gauge that the phases belong to */
    n_cps = -1;
    CHECK(write_london(water, wfx, 0.5, 1), "write the London water with a vector potential");
    rc = run_project(ctx, wfx, h5, AIM_H5_BIE_OFF, 1, &n_cps);
    CHECK(rc == AIM_ERR_UNSUPPORTED && n_cps == 0 && refused_with(h5, "london_orbitals_unsupported"),
          "a London state with an explicit vector potential is refused (rc=%d cps=%d)", (int)rc, (int)n_cps);

    /* spinors: the two- and four-component evaluators do not apply the phases */
    n_cps = -1;
    CHECK(write_london(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", wfx, 0.5, 0), "write the London spinors");
    rc = run_project(ctx, wfx, h5, AIM_H5_BIE_OFF, 1, &n_cps);
    CHECK(rc == AIM_ERR_UNSUPPORTED && n_cps == 0 && refused_with(h5, "london_spinor_unsupported"),
          "London spinors in a field are refused (rc=%d cps=%d)", (int)rc, (int)n_cps);

    /* quantum species carry the phases of their own charge */
    n_cps = -1;
    CHECK(write_london(AIM_SOURCE_DIR "/tests/data/hdp_mc_species.wfx", wfx, 0.5, 0), "write the London species");
    rc = run_project(ctx, wfx, h5, AIM_H5_BIE_OFF, 1, &n_cps);
    CHECK(rc == AIM_ERR_UNSUPPORTED && n_cps == 0 && refused_with(h5, "london_multicomponent_unsupported"),
          "London orbitals of a multicomponent state are refused (rc=%d cps=%d)", (int)rc, (int)n_cps);

    aim_ctx_destroy(ctx);
    (void)remove(wfx);
    (void)remove(h5);
    return failed ? 1 : 0;
}
