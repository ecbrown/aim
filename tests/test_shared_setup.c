/*
 * test_shared_setup.c -- What the basins of a molecule share (basin.shared_setup): the surfaces of its bond critical points and one
 * table of the energy density. H2O (RHF/6-31G*, bent) is integrated with it and without it: the populations agree to 2e-6 e, the
 * energies within the error estimates of the two and of the table, and both sum to the electrons and the energy of the molecule. The
 * progress observer is told that the two were prepared, and with basin.shared_setup off it is told nothing. Two thread counts agree
 * bit for bit. aim_integrate_basins_tol, the route of `aim run`, prepares and uses the two as well.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct seen {
    int    surfaces, table;
    double table_error;
} seen;

static void observe(const aim_progress_event *ev, void *user)
{
    seen *s = (seen *)user;
    if (!ev->detail) return;
    if (strstr(ev->detail, "bond critical points prepared")) {
        int used = 0, of = 0;
        if (sscanf(ev->detail, "surfaces of %d of %d", &used, &of) == 2 && used == of) s->surfaces = used;
    }
    const char *p = strstr(ev->detail, "energy density tabulated");
    if (p && (p = strstr(p, "estimated error ")) != NULL && sscanf(p, "estimated error %lf", &s->table_error) == 1) s->table = 1;
}

typedef struct run {
    aim_atom_result atom[3];
    aim_basin_report basin[3];
    aim_density_basins_report all;
    seen s;
} run;

static int integrate(const aim_wfn *w, int threads, int shared, int bie, run *r)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, threads);
    memset(r, 0, sizeof(*r));
    int ok = ctx && aim_ctx_set_param_str(ctx, "basin.shared_setup", shared ? "on" : "off", NULL, 0) == AIM_OK &&
        aim_ctx_set_progress(ctx, observe, &r->s) == AIM_OK;
    const int32_t rc = ok ? aim_integrate_density_basins_bie(ctx, w, NULL, 5e-5, 3e-3, 400000, bie, 3, r->atom, r->basin, &r->all)
                          : AIM_ERR_ARG;
    aim_ctx_destroy(ctx);
    if (rc != AIM_OK || r->all.n_basins != 3) {
        fprintf(stderr, "FAIL: shared %d bie %d: status %d, %d basins\n", shared, bie, (int)rc, (int)r->all.n_basins);
        return 0;
    }
    return 1;
}

int main(void)
{
    static run on, on_alt, off;
    char path[1024];
    int32_t fmt = 0, rep = 0, st = 0;
    double oerr = 1.0;
    int fail = 0;
    snprintf(path, sizeof(path), "%s/tests/data/h2o_rhf_631gs.wfx", AIM_SOURCE_DIR);
    aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
    if (!w || !integrate(w, AIM_TEST_THREAD_COUNT, 1, 1, &on) || !integrate(w, AIM_TEST_THREAD_COUNT, 0, 1, &off) ||
        !integrate(w, AIM_TEST_THREAD_COUNT_ALT, 1, 1, &on_alt)) {
        fprintf(stderr, "FAIL: H2O (%s)\n", path);
        aim_wfn_destroy(w);
        return 1;
    }
    if (on.s.surfaces != 2 || !on.s.table || !(on.s.table_error > 0.0 && on.s.table_error < 3e-3)) {
        fprintf(stderr, "FAIL: prepared %d surfaces, table %d with error %.2e\n", on.s.surfaces, on.s.table, on.s.table_error);
        fail = 1;
    }
    if (off.s.surfaces || off.s.table) {
        fprintf(stderr, "FAIL: basin.shared_setup off still prepared something\n");
        fail = 1;
    }
    if (memcmp(on.atom, on_alt.atom, sizeof(on.atom)) != 0) {
        fprintf(stderr, "FAIL: %d and %d threads differ\n", AIM_TEST_THREAD_COUNT, AIM_TEST_THREAD_COUNT_ALT);
        fail = 1;
    }
    double e_on = 0.0, e_off = 0.0;
    for (int a = 0; a < 3; ++a) {
        const double dN = on.atom[a].N - off.atom[a].N, dE = on.atom[a].E_BIE - off.atom[a].E_BIE;
        const double est = on.s.table_error + on.basin[a].angular_error_E + on.basin[a].radial_error_E + off.basin[a].angular_error_E +
            off.basin[a].radial_error_E;
        printf("atom %d: N %.8f (%+.1e)  E %.8f (%+.1e, estimates %.1e)  points %lld and %lld\n", a, on.atom[a].N, dN, on.atom[a].E_BIE,
               dE, est, (long long)on.basin[a].n_points, (long long)off.basin[a].n_points);
        if (!(fabs(dN) <= 2e-6) || !(fabs(dE) <= est)) fail = 1;
        e_on += on.atom[a].E_BIE;
        e_off += off.atom[a].E_BIE;
    }
    printf("sum of energies %.7f and %.7f, molecule -76.0091080; closure %.1e and %.1e\n", e_on, e_off, on.all.closure_residual,
           off.all.closure_residual);
    if (!(fabs(e_on + 76.0091080) < 9e-3) || !(fabs(on.all.closure_residual) < 1e-4)) fail = 1;
    {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        aim_atom_result atom[3];
        aim_basin_error err[3];
        seen s = {0};
        const int32_t rc = ctx && aim_ctx_set_progress(ctx, observe, &s) == AIM_OK
            ? aim_integrate_basins_tol(ctx, w, 5e-5, 1e-4, 1, atom, err) : AIM_ERR_ARG;
        aim_ctx_destroy(ctx);
        if (rc != AIM_OK || s.surfaces != 2 || !s.table) {
            fprintf(stderr, "FAIL: atom route: status %d, %d surfaces, table %d\n", (int)rc, s.surfaces, s.table);
            fail = 1;
        }
        for (int a = 0; rc == AIM_OK && a < 3; ++a) {
            const double dN = atom[a].N - off.atom[a].N, dE = atom[a].E_BIE - off.atom[a].E_BIE;
            printf("atom route %d: N %+.1e  E %+.1e\n", a, dN, dE);
            if (!(fabs(dN) <= 5e-5) || !(fabs(dE) <= s.table_error + 6e-3)) fail = 1;
        }
    }
    aim_wfn_destroy(w);
    if (fail) fprintf(stderr, "FAIL: shared setup\n");
    else printf("PASS\n");
    return fail;
}
