/*
 * test_fci_dirac_clamped_cli.c - the clamped Dirac state through the command line: `aim fci --rel --out` then `aim run`
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The hydrogen atom (one basin) has a four-component BIE that closes at the default tolerance: E_BIE is its Dirac
 * energy. H2+ at 2 bohr has a doublet whose member of definite spin along the axis is exported, so that the spinor
 * certificate of `aim run` keeps 16 of the 32 operations of D_inf_h (an arbitrary member of the doublet keeps 2). A
 * magnetic field is refused by name on this route. Two compact H4 3+ tetrahedra (edges 1.34 and 1.87 bohr) get named outcomes
 * from `aim run`, never a bare failure: the second through the default budget of --bie auto (basin.bie_auto_seconds), which the
 * test lowers. The budget and the BIE modes are checked on H2+. All runs are small: the whole case takes under a minute.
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
    printf("PASS: clamped Dirac CLI (POSIX command-line test only)\n");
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

int main(void)
{
    if (!aim_has_hdf5()) {
        aim_test_skip("clamped Dirac CLI run needs HDF5-backed aim run (libaim built without HDF5)");
        return aim_test_status(0);
    }
    char wfx[1200], h5[1200], cmd[8192], out[65536];
    const int threads = (int)AIM_TEST_THREAD_COUNT;

    /* hydrogen: exit 0, a four-component state, one basin whose energy is the Dirac energy of the run */
    (void)snprintf(wfx, sizeof(wfx), "%s/test_fci_dirac_clamped_cli_h.wfx", AIM_BINARY_DIR);
    (void)snprintf(h5, sizeof(h5), "%s/test_fci_dirac_clamped_cli_h.aimh5", AIM_BINARY_DIR);
    (void)remove(wfx);
    (void)remove(h5);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" fci h --basis epr-iii --rel --finite-nucleus off --out \"%s\" 2>&1",
                   AIM_CLI_BIN_PATH, wfx);
    int rc = run_capture(cmd, out, sizeof(out));
    printf("%s\n", out);
    CHECK(rc == 0 && strstr(out, "E0=-0.49974910") != NULL, "aim fci --rel exits %d and reports the Dirac energy", rc);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --cpus %d -q 2>&1", AIM_CLI_BIN_PATH, wfx, h5, threads);
    rc = run_capture(cmd, out, sizeof(out));
    printf("%s\n", out);
    CHECK(rc == 0 && strstr(out, "is_4c=1") != NULL && strstr(out, "has_bie=1") != NULL &&
          strstr(out, "E_BIE=-0.499749") != NULL && strstr(out, "sum_N=    1.000000") != NULL,
          "the hydrogen four-component state is partitioned with its BIE (exit %d)", rc);

    /* H2+: the spin gauge keeps the group */
    (void)snprintf(wfx, sizeof(wfx), "%s/test_fci_dirac_clamped_cli_h2p.wfx", AIM_BINARY_DIR);
    (void)snprintf(h5, sizeof(h5), "%s/test_fci_dirac_clamped_cli_h2p.aimh5", AIM_BINARY_DIR);
    (void)remove(wfx);
    (void)remove(h5);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" fci h2+ --basis cc-pvdz --rel --out \"%s\" 2>&1", AIM_CLI_BIN_PATH, wfx);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 0, "aim fci h2+ --rel exits %d", rc);
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --bie off --cpus %d -q 2>&1", AIM_CLI_BIN_PATH, wfx, h5,
                   threads);
    rc = run_capture(cmd, out, sizeof(out));
    printf("%s\n", out);
    CHECK(rc == 0 && strstr(out, "16 of 32 operations used") != NULL && strstr(out, "(2,1,0,0 chi=1)") != NULL &&
          strstr(out, "is_4c=1") != NULL, "H2+ keeps 16 of 32 operations and the (2,1,0,0) topology (exit %d)", rc);

    /* a compact tetrahedron (H4 3+, vertices at +-0.25 angstrom, edge 1.34 bohr): the four protons share one basin and no
     * nuclear maximum is resolved (an artifact of the basis, said so), the regional ray route cannot cut its wedge at the
     * centre of the tetrahedron and answers with a reason; the automatic request keeps the populations, an explicit one is
     * refused by name. Neither ends in a bare failure, and neither runs for long. */
    {
        char xyz[1200];
        (void)snprintf(xyz, sizeof(xyz), "%s/test_fci_dirac_clamped_cli_h4.xyz", AIM_BINARY_DIR);
        (void)snprintf(wfx, sizeof(wfx), "%s/test_fci_dirac_clamped_cli_h4.wfx", AIM_BINARY_DIR);
        (void)snprintf(h5, sizeof(h5), "%s/test_fci_dirac_clamped_cli_h4.aimh5", AIM_BINARY_DIR);
        FILE *fx = fopen(xyz, "w");
        CHECK(fx != NULL, "the geometry file is written");
        if (fx) {
            (void)fprintf(fx, "4\ncharge=3 multiplicity=2\nH  0.25  0.25  0.25\nH  0.25 -0.25 -0.25\n"
                              "H -0.25  0.25 -0.25\nH -0.25 -0.25  0.25\n");
            (void)fclose(fx);
        }
        (void)remove(wfx);
        (void)remove(h5);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" fci \"%s\" --basis cc-pvdz --out \"%s\" 2>&1", AIM_CLI_BIN_PATH, xyz, wfx);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0, "aim fci of the compact tetrahedron exits %d", rc);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --cpus %d -q 2>&1", AIM_CLI_BIN_PATH, wfx, h5, threads);
        rc = run_capture(cmd, out, sizeof(out));
        printf("%s\n", out);
        CHECK(rc == 0 && strstr(out, "status=unavailable reason=regional_ray_route_refused") != NULL &&
              strstr(out, "MULTINUCLEAR basin") != NULL && strstr(out, "sum_N=    1.000000") != NULL &&
              strstr(out, "an artifact of the basis") != NULL,
              "the automatic request keeps the populations and names the refused BIE route (exit %d)", rc);
        (void)remove(h5);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --bie on --cpus %d -q 2>&1", AIM_CLI_BIN_PATH, wfx, h5,
                       threads);
        rc = run_capture(cmd, out, sizeof(out));
        printf("%s\n", out);
        CHECK(rc != 0 && strstr(out, "REFUSED [canonical_bie_unsupported]") != NULL &&
              strstr(out, "regional_ray_route_refused") != NULL,
              "the explicit request is refused by name (exit %d)", rc);
        (void)remove(xyz);

        /* vertices at +-0.35 angstrom (edge 1.87 bohr): a non-nuclear attractor at the centre and four nuclear maxima,
         * (5,4,0,0). The regional ray route has no bound on its cost here (the owner traces near the central attractor
         * dominate it for hours), and the BIE stage of --bie auto has a default budget (basin.bie_auto_seconds, 43200 s) that
         * this test lowers to 3 s, so that the run goes through the default path and stays short: the automatic request keeps
         * the populations of the K3 route and names the spent budget, and --bie on, which has no default budget, is refused by
         * name only when --max-seconds is given. */
        (void)snprintf(xyz, sizeof(xyz), "%s/test_fci_dirac_clamped_cli_h4b.xyz", AIM_BINARY_DIR);
        fx = fopen(xyz, "w");
        CHECK(fx != NULL, "the second geometry file is written");
        if (fx) {
            (void)fprintf(fx, "4\ncharge=3 multiplicity=2\nH  0.35  0.35  0.35\nH  0.35 -0.35 -0.35\n"
                              "H -0.35  0.35 -0.35\nH -0.35 -0.35  0.35\n");
            (void)fclose(fx);
        }
        (void)remove(wfx);
        (void)remove(h5);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" fci \"%s\" --basis cc-pvdz --out \"%s\" 2>&1", AIM_CLI_BIN_PATH, xyz, wfx);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0, "aim fci of the second compact tetrahedron exits %d", rc);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --bie-auto-seconds 3 --cpus %d -q 2>&1", AIM_CLI_BIN_PATH,
                       wfx, h5, threads);
        rc = run_capture(cmd, out, sizeof(out));
        printf("%s\n", out);
        CHECK(rc == 0 && strstr(out, "(5,4,0,0 chi=1)") != NULL && strstr(out, "sum_N=    0.9999") != NULL &&
              strstr(out, "status=unavailable reason=bie_budget_spent: no BIE within 3 s, the default of --bie auto") != NULL,
              "the default budget of --bie auto keeps the populations and names the spent budget (exit %d)", rc);
        (void)remove(h5);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --max-seconds 3 --bie on --cpus %d -q 2>&1",
                       AIM_CLI_BIN_PATH, wfx, h5, threads);
        rc = run_capture(cmd, out, sizeof(out));
        printf("%s\n", out);
        CHECK(rc != 0 && strstr(out, "REFUSED [canonical_bie_unsupported]") != NULL &&
              strstr(out, "bie_budget_spent: no BIE within --max-seconds 3") != NULL,
              "--bie on with --max-seconds is refused by name when the budget is spent (exit %d)", rc);
        (void)remove(xyz);
    }

    /* the budget and the BIE modes on H2+ (a BIE in seconds). The default of --bie auto lowered to a millisecond is spent at
     * once; --bie on has no default budget, and an explicit --max-seconds off or 0 removes the default of --bie auto. */
    {
        (void)snprintf(wfx, sizeof(wfx), "%s/test_fci_dirac_clamped_cli_h2p_nr.wfx", AIM_BINARY_DIR);
        (void)snprintf(h5, sizeof(h5), "%s/test_fci_dirac_clamped_cli_h2p_nr.aimh5", AIM_BINARY_DIR);
        (void)remove(wfx);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" fci h2+ --basis cc-pvdz --out \"%s\" 2>&1", AIM_CLI_BIN_PATH, wfx);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0, "aim fci h2+ (nonrelativistic) exits %d", rc);
        static const struct {
            const char *args;
            int bie;
            const char *what;
        } modes[] = {
            {"--bie-auto-seconds 0.001", 0, "the default budget of --bie auto, lowered to a millisecond, is spent"},
            {"--bie on --bie-auto-seconds 0.001", 1, "--bie on has no default budget"},
            {"--bie-auto-seconds 0.001 --max-seconds off", 1, "--max-seconds off removes the default budget"},
            {"--bie-auto-seconds 0.001 --max-seconds 0", 1, "--max-seconds 0 removes the default budget"},
        };
        for (size_t k = 0; k < sizeof(modes) / sizeof(modes[0]); ++k) {
            (void)remove(h5);
            (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" %s --cpus %d -q 2>&1", AIM_CLI_BIN_PATH, wfx, h5,
                           modes[k].args, threads);
            rc = run_capture(cmd, out, sizeof(out));
            printf("%s\n", out);
            if (modes[k].bie)
                CHECK(rc == 0 && strstr(out, "has_bie=1") != NULL && strstr(out, "BIE_STATUS root              | status=available") != NULL,
                      "%s (exit %d)", modes[k].what, rc);
            else
                CHECK(rc == 0 && strstr(out, "has_bie=0") != NULL && strstr(out, "sum_N=    1.0000") != NULL &&
                      strstr(out, "status=unavailable reason=bie_budget_spent: no BIE within 0.001 s, the default of --bie auto") != NULL,
                      "%s (exit %d)", modes[k].what, rc);
        }
        (void)remove(wfx);
        (void)remove(h5);
    }

    /* named refusal */
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" fci h --basis cc-pvdz --rel --bfield 0,0,0.1 2>&1", AIM_CLI_BIN_PATH);
    rc = run_capture(cmd, out, sizeof(out));
    printf("%s\n", out);
    CHECK(rc != 0 && strstr(out, "magnetically balanced") != NULL, "a magnetic field on the Dirac route is refused by name");

    (void)remove(wfx);
    (void)remove(h5);
    if (g_fail == 0) printf("PASS: fci_dirac_clamped_cli\n");
    return aim_test_status(g_fail);
}
#endif
