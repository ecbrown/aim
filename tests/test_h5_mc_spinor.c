/*
 * test_h5_mc_spinor.c -- a multicomponent state exported in the spinor (four-component) layout keeps its quantum species
 * when its .wfx is converted to a project: the converter wrote the species block only for the scalar layout, so the
 * project of a ChronusQ NEO .wfx in a four-component frame read as an electronic-only state, and its audit named a
 * different reason (host_energy_manifest_absent) than the audit of the host's own container
 * (multicomponent_operator_not_consumed).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_4c_chain.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failed;
#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

static char *read_file(const char *path, size_t *len)
{
    FILE *f = fopen(path, "rb");
    if (!f) return NULL;
    char *buf = NULL;
    long n = -1;
    if (fseek(f, 0, SEEK_END) == 0) n = ftell(f);
    if (n >= 0 && fseek(f, 0, SEEK_SET) == 0) buf = malloc((size_t)n + 1);
    if (buf && fread(buf, 1, (size_t)n, f) != (size_t)n) { free(buf); buf = NULL; }
    if (buf) { buf[n] = '\0'; *len = (size_t)n; }
    fclose(f);
    return buf;
}

int main(void)
{
    (void)held_reference;
    const char *wfx = AIM_BINARY_DIR "/test_h5_mc_spinor.wfx";
    const char *h5 = AIM_BINARY_DIR "/test_h5_mc_spinor.aimh5";
    (void)remove(wfx); (void)remove(h5);

    /* The spinor determinant of the held model, with the quantum species block of the scalar HD+ fixture appended. */
    chain model = held_model();
    CHECK(write_chain(wfx, &model), "write the spinor determinant");
    size_t n_species_file = 0;
    char *species = read_file(AIM_SOURCE_DIR "/tests/data/hdp_mc_species.wfx", &n_species_file);
    const char *open = species ? strstr(species, "<Non-BO Quantum Species>") : NULL;
    const char *close_tag = "</Non-BO Quantum Species>";
    const char *close = open ? strstr(open, close_tag) : NULL;
    CHECK(open && close, "species block of tests/data/hdp_mc_species.wfx");
    if (!failed) {
        FILE *f = fopen(wfx, "ab");
        const size_t n = (size_t)(close - open) + strlen(close_tag);
        CHECK(f && fwrite(open, 1, n, f) == n && fputc('\n', f) != EOF, "append the species block");
        if (f) fclose(f);
    }
    free(species);

    if (!failed) {
        const int32_t rc = aim_wfx_to_h5(wfx, h5);
        CHECK(rc == AIM_OK, "convert the spinor multicomponent .wfx (%d): %s", (int)rc, aim_last_error_detail());
        int32_t n_species = 0;
        const int32_t rs = rc == AIM_OK ? aim_h5_read_species_count(h5, &n_species) : rc;
        CHECK(rs == AIM_OK && n_species == 2, "the project keeps both quantum species (rc=%d n=%d)",
              (int)rs, (int)n_species);
    }
    (void)remove(wfx); (void)remove(h5);
    return failed ? 1 : 0;
}
