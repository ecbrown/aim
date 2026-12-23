/*
 * test_basin_cage_cli.c - `aim run --bie off` and `aim verify --audit` of tetrahedrane at the default tolerance
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * Tetrahedrane (RHF/def2-TZVP, Td, 28 electrons, tests/data/tetrahedrane_rhf_def2tzvp.wfx) has a cage critical point at
 * its centre. Until 1.1.0 the flow of its carbon basins lost every line that settles there: `aim run --bie off
 * --symmetry auto` ended with run_rc = -6, all eight basins unconverged (one unconverged panel each), each carbon at
 * 5.777 with an estimate of 0.15 against 6.110, 26.667 of the 28 electrons, and the audit said failed. The run now
 * converges, with carbon 6.109858 and hydrogen 0.890059, and the audit has nothing to fail: the basins are converged,
 * the populations add up to the electron count within the audit's tolerance and within the allowance of the run itself
 * (the sum of its own estimates, its population tolerance and the density below its cutoff), the sum of the regional
 * Laplacians is within its tolerance, and the status is partial, never passed, because a run without BIE has no energy
 * closure to audit (the unresolved items are named). The case runs for about a minute at eight workers.
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32) || !defined(AIM_CLI_BIN_PATH)
int main(void)
{
    printf("PASS: basin cage CLI (POSIX command-line test only)\n");
    return 0;
}
#else
#  include <sys/wait.h>

static int g_fail = 0;
#  define CHECK(cond, ...)                                       \
    do {                                                         \
        if (!(cond)) {                                           \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            fprintf(stderr, __VA_ARGS__);                        \
            fputc('\n', stderr);                                 \
            g_fail = 1;                                          \
        }                                                        \
    } while (0)

static int run_capture(const char *cmd, char *buf, size_t cap)
{
    FILE *fp = popen(cmd, "r");
    if (!fp) return -1;
    size_t used = 0;
    while (used + 1u < cap) {
        const size_t got = fread(buf + used, 1u, cap - 1u - used, fp);
        if (got == 0) break;
        used += got;
    }
    buf[used] = '\0';
    const int st = pclose(fp);
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
}

static int read_file(const char *path, char *buf, size_t cap)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    const size_t got = fread(buf, 1u, cap - 1u, fp);
    buf[got] = '\0';
    fclose(fp);
    return 1;
}

int main(void)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("basin cage CLI run needs HDF5-backed aim run (libaim built without HDF5)");
        return aim_test_status(0);
    }
    char h5[1200], json[1200], cmd[8192], out[65536], file[65536];
    (void)snprintf(h5, sizeof(h5), "%s/test_basin_cage_cli.aimh5", AIM_BINARY_DIR);
    (void)snprintf(json, sizeof(json), "%s/test_basin_cage_cli.json", AIM_BINARY_DIR);
    (void)remove(h5);
    (void)remove(json);

    (void)snprintf(cmd, sizeof(cmd),
                   "\"%s\" run \"%s/tests/data/tetrahedrane_rhf_def2tzvp.wfx\" --bie off --symmetry auto --cpus %d "
                   "--aimh5 \"%s\" --json \"%s\" -q 2>&1",
                   AIM_CLI_BIN_PATH, AIM_SOURCE_DIR, (int)AIM_TEST_THREAD_COUNT, h5, json);
    const int run_rc = run_capture(cmd, out, sizeof(out));
    printf("%s\n", out);
    CHECK(run_rc == 0, "aim run exits %d", run_rc);
    CHECK(strstr(out, "run_rc=0") != NULL, "the run is not complete (no run_rc=0 in its output)");
    CHECK(strstr(out, "atoms= 8") != NULL && strstr(out, "(8,10,4,1 chi=1)") != NULL,
          "the run does not report the eight atoms and the cage topology (8,10,4,1)");
    CHECK(read_file(json, file, sizeof(file)) && strstr(file, "\"run_rc\": 0") != NULL &&
              strstr(file, "\"n_unconverged_basins\": 0") != NULL && strstr(file, "\"status\": \"completed\"") != NULL,
          "the JSON summary does not say completed, run_rc 0 and no unconverged basin");

    int32_t nat = 0, has_bie = 1;
    aim_atom_result atoms[8];
    aim_basin_error errors[8];
    memset(atoms, 0, sizeof(atoms));
    memset(errors, 0, sizeof(errors));
    CHECK(aim_h5_read_basins(h5, &nat, &has_bie, 8, atoms, errors) == AIM_OK && nat == 8, "read the basin table");
    double sum_n = 0.0, sum_error = 0.0;
    for (int a = 0; a < nat && a < 8; ++a) {
        const double expected = a < 4 ? 6.109858 : 0.890059;
        sum_n += atoms[a].N;
        sum_error += errors[a].radial_error_N;
        printf("basin %d: N = %.6f, estimate %.2e, unconverged panels %d\n", a, atoms[a].N, errors[a].radial_error_N,
               (int)errors[a].n_unconverged_panels);
        CHECK(errors[a].n_unconverged_panels == 0, "basin %d is flagged unconverged", a);
        CHECK(fabs(atoms[a].N - expected) <= 1e-3, "basin %d: N = %.6f against %.6f", a, atoms[a].N, expected);
    }
    const double allowance = 1e-4 + sum_error + 1e4 * 1e-12 + 1e-9 * 28.0;
    CHECK(fabs(sum_n - 28.0) <= allowance, "the populations add up to %.6f: %.2e from 28 electrons, the run's allowance is %.2e",
          sum_n, fabs(sum_n - 28.0), allowance);

    (void)snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, h5);
    const int audit_rc = run_capture(cmd, out, sizeof(out));
    printf("%s\n", out);
    CHECK(audit_rc == 0, "aim verify --audit exits %d", audit_rc);
    CHECK(strstr(out, " unconverged=0") != NULL, "the audit counts an unconverged basin");
    CHECK(strstr(out, "status=failed") == NULL && strstr(out, "status=partial") != NULL,
          "the audit status is not partial (a run without BIE has no energy closure to audit)");
    const char *dn = strstr(out, " dN=");
    const char *tol = strstr(out, " tol_N=");
    double dn_value = INFINITY, tol_value = 0.0;
    CHECK(dn != NULL && tol != NULL && sscanf(dn + 4, "%lf", &dn_value) == 1 && sscanf(tol + 7, "%lf", &tol_value) == 1,
          "the audit does not print dN and tol_N");
    CHECK(fabs(dn_value) <= tol_value, "the audit finds dN = %+.6g beyond its tolerance %.6g", dn_value, tol_value);

    (void)remove(h5);
    (void)remove(json);
    if (g_fail == 0) printf("PASS: basin_cage_cli\n");
    return aim_test_status(g_fail);
}
#endif
