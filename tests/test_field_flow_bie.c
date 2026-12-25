/*
 * test_field_flow_bie.c -- the field energy of the basins integrated on the natural flow, its exterior included.
 *
 * LiF has rings of density minima and a remote maximum of the basis behind the lithium, and acetylene a non-nuclear
 * maximum at the bond midpoint: the ray route takes neither, and the project run integrates the same energy on the flow.
 * Checked on the stored rows: every basin (a sum alone would hide an exchange between two), the sum against the energy
 * of the wavefunction, the convergence flags and the recorded partition.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#ifndef AIM_SOURCE_DIR
#  define AIM_SOURCE_DIR "."
#endif

typedef struct field_case {
    const char *name, *file;
    double e_scf;
    int32_t n;
    double z[5], pop[5], energy[5];
} field_case;

static const field_case cases[] = {
    /* z of the nucleus, or of the maximum without one; rows of the flow at 5e-4 hartree, equal to 1e-5 at the density cutoffs 1e-9 and 1e-12 */
    {"lif", "lif_rhf_631gdp.wfx", -106.933193, 3, {0.0, 2.9553, -7.0968},
     {2.052721, 9.946729, 0.000550}, {-6.163768, -100.155713, -0.613760}},
    {"c2h2", "c2h2_rhf_631gdp.wfx", -76.821026, 5, {1.1363, -1.1363, 3.1453, -3.1453, 0.0},
     {5.359149, 5.359149, 0.872422, 0.872422, 1.536867}, {-32.271529, -32.271529, -3.389154, -3.389154, -5.499681}},
};

static int run_case(const field_case *c, const char *tag)
{
    char wfx[1024], h5[256];
    (void)snprintf(wfx, sizeof(wfx), "%s/tests/data/%s", AIM_SOURCE_DIR, c->file);
    (void)snprintf(h5, sizeof(h5), "test_field_flow_bie_%s_%s.aimh5", c->name, tag);
    (void)remove(h5);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    int bad = 0;
    int32_t n_cps = 0, n_rows = 0, has_bie = 0;
    int32_t rc = ctx ? aim_wfx_to_h5(wfx, h5) : AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_h5_run_project(ctx, h5, AIM_H5_BIE_ON, 0, &n_cps, &n_rows);
    if (rc != AIM_OK) {
        fprintf(stderr, "FAIL %s: project run returned %d (%s)\n", c->name, (int)rc, aim_last_error_detail());
        aim_ctx_destroy(ctx);
        return 1;
    }
    aim_atom_result rows[16];
    aim_basin_error errors[16];
    memset(rows, 0, sizeof(rows));
    memset(errors, 0, sizeof(errors));
    rc = aim_h5_read_basins(h5, &n_rows, &has_bie, 16, rows, errors);
    if (rc != AIM_OK || n_rows != c->n || has_bie != 1) {
        fprintf(stderr, "FAIL %s: read %d, %d rows, has_bie %d\n", c->name, (int)rc, (int)n_rows, (int)has_bie);
        aim_ctx_destroy(ctx);
        return 1;
    }
    double sum_n = 0.0, sum_e = 0.0, electrons = 0.0;
    for (int32_t k = 0; k < c->n; ++k) {
        int32_t hit = -1;
        for (int32_t r = 0; r < n_rows; ++r)
            if (fabs(rows[r].center[2] - c->z[k]) < 1e-2) hit = r;
        if (hit < 0) { fprintf(stderr, "FAIL %s: no row at z = %.4f\n", c->name, c->z[k]); ++bad; continue; }
        const aim_atom_result *a = &rows[hit];
        printf("%s z=%8.4f N=%.6f (%.6f) E=%.6f (%.6f)\n", c->name, c->z[k], a->N, c->pop[k], a->E_BIE, c->energy[k]);
        if (!(fabs(a->N - c->pop[k]) < 2e-4)) { fprintf(stderr, "FAIL %s: population\n", c->name); ++bad; }
        if (!(fabs(a->E_BIE - c->energy[k]) < 1e-3)) { fprintf(stderr, "FAIL %s: energy of the basin\n", c->name); ++bad; }
        if (!(fabs(a->G + a->V_BIE - a->E_BIE) < 1e-9)) { fprintf(stderr, "FAIL %s: E != G + V\n", c->name); ++bad; }
        if (errors[hit].n_unconverged_panels != 0) { fprintf(stderr, "FAIL %s: unconverged row\n", c->name); ++bad; }
        sum_n += a->N;
        sum_e += a->E_BIE;
        electrons += a->nuclear_charge;
    }
    printf("%s sum N=%.6f E=%.6f SCF=%.6f\n", c->name, sum_n, sum_e, c->e_scf);
    if (!(fabs(sum_n - electrons) < 1e-4)) { fprintf(stderr, "FAIL %s: electrons\n", c->name); ++bad; }
    if (!(fabs(sum_e - c->e_scf) < 5e-4)) { fprintf(stderr, "FAIL %s: energy closure\n", c->name); ++bad; }
    char partition[48] = {0};
    if (aim_h5_read_bie_partition(h5, partition, sizeof(partition), NULL) != AIM_OK ||
        strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY) != 0) {
        fprintf(stderr, "FAIL %s: partition '%s'\n", c->name, partition);
        ++bad;
    }
    aim_ctx_destroy(ctx);
    (void)remove(h5);
    return bad;
}

int main(int argc, char **argv)
{
    const char *base = strrchr(argv[0], '/');
    const char *tag = strstr(base ? base : argv[0], "hosted") ? "hosted" : "modular"; /* the pair runs side by side */
    int bad = 0, ran = 0;
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        if (argc > 1 && strcmp(argv[1], cases[i].name) != 0) continue;
        bad += run_case(&cases[i], tag);
        ++ran;
    }
    if (!ran) { fprintf(stderr, "unknown case\n"); return 2; }
    puts(bad ? "FAIL" : "PASS");
    return bad != 0;
}
