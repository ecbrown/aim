/*
 * test_mc_rel_cli.c - `aim mc`: the zero-flux basins of Gamma_MC^rel of a four-component NEO file, through the command line
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * `aim mc tests/data/neo_h2_4c.wfx --cp` prints the field label, the registry status of the field, the critical points of the
 * field, the population of every species in each basin and the closure of each sum; with --electrons-only it partitions
 * J_e^0 alone. For four-component electrons it also prints the DIAGNOSTIC small_component_boundary_flux lines, the boundary
 * term of the second-order representative that the J^0 selector leaves (the net flux of the small-component density through the boundary of each
 * basin), which --no-diagnostics omits and a Levy-Leblond state, with no small component, does not have.
 * `aim run --selector gamma_mc_rel` is refused: the field is RED in the selector registry, a diagnostic until
 * promoted (the same policy that refuses gamma_MC). The fixture is the one of test_mc_rel.c.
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
    printf("PASS: Gamma_MC^rel CLI (POSIX command-line test only)\n");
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

/* the number after `key=` on the line that holds `line_key` (NaN when there is none) */
static double value_after(const char *text, const char *line_key, const char *key)
{
    const char *line = strstr(text, line_key);
    if (!line) return NAN;
    const char *eol = strchr(line, '\n');
    const char *k = strstr(line, key);
    if (!k || (eol && k > eol)) return NAN;
    return strtod(k + strlen(key), NULL);
}

int main(void)
{
    static char out[1 << 17], cmd[2048];
    const char *fixture = AIM_SOURCE_DIR "/tests/data/neo_h2_4c.wfx";
    (void)snprintf(cmd, sizeof(cmd), "%s mc %s --cp --cpus %d 2>&1", AIM_CLI_BIN_PATH, fixture, (int)AIM_TEST_THREAD_COUNT);
    int rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 0, "aim mc exits 0 (got %d)\n%s", rc, out);
    CHECK(strstr(out, "FIELD gamma_mc_rel electrons=Dirac-picture J0 (large + small) species=1") != NULL,
          "the field is named gamma_mc_rel with Dirac-picture J0 electrons\n%s", out);
    CHECK(strstr(out, "registry=gamma_mc_rel_lab tier=yellow verdict=provisional status=provisional") != NULL,
          "the registry status of the field is printed: YELLOW, provisional\n%s", out);
    CHECK(strstr(out, "CPS field=gamma_mc_rel n=2 b=1 r=0 c=0 euler=1") != NULL, "two attractors and one bond saddle\n%s", out);
    CHECK(strstr(out, "unconverged=0") != NULL, "every basin converged");
    CHECK(fabs(value_after(out, "CLOSURE species=e", "sum_N=") - 2.0) < 1e-5, "the electron populations add up to 2");
    CHECK(fabs(value_after(out, "CLOSURE species=H", "sum_N=") - 1.0) < 1e-5, "the proton populations add up to 1");
    CHECK(strstr(out, "RESULT field=gamma_mc_rel status=provisional") != NULL && strstr(out, "mark M1 (variational origin) is open") != NULL,
          "every result names the open mark of the YELLOW field");
    /* the boundary term of the second-order representative on the J^0 zero-flux surface: labelled, per basin, with the small-component
     * population, summed to zero. The status token of 1.1.0 was "K3-residual-of-the-J0-selector-never-rescaled"; from 1.2.0 it is
     * "L2-boundary-term-of-the-J0-zero-flux-surface-never-rescaled": under option (ii) of K3 the term is the boundary term L_2 of the
     * representative L_J of the field, no residual of the selector (CONVENTIONS.md, Section 6, item 6, the bullet on the status token) */
    CHECK(strstr(out, "DIAGNOSTIC small_component_boundary_flux field=gamma_mc_rel quantity=sum_s m_s^-1 d_n rho_S,s") != NULL &&
              strstr(out, "status=L2-boundary-term-of-the-J0-zero-flux-surface-never-rescaled") != NULL,
          "the diagnostic is labelled small_component_boundary_flux and says that it is never rescaled\n%s", out);
    CHECK(strstr(out, "K3-residual") == NULL, "the status token of 1.1.0 (K3-residual-of-the-J0-selector-never-rescaled) is no longer printed\n%s", out);
    const double flux1 = value_after(out, "small_component_boundary_flux basin=1 atom=0", "value="),
                 flux2 = value_after(out, "small_component_boundary_flux basin=2 atom=1", "value=");
    CHECK(fabs(flux1 - 6.9106e-7) < 5e-11 && fabs(flux2 + 6.9106e-7) < 5e-11,
          "the flux through the one interface of H2, from either side: %.6e, %.6e", flux1, flux2);
    CHECK(fabs(value_after(out, "small_component_boundary_flux sum=", "small_component_N=") - 3.2105e-5) < 6e-10,
          "the small-component population is the one of DIRAC-NEO (3.2105e-5)");
    CHECK(fabs(value_after(out, "small_component_boundary_flux sum=", "sum=")) < 1e-4 * fabs(flux1),
          "the sum of the fluxes over the basins is the quadrature error: %.3e", value_after(out, "small_component_boundary_flux sum=", "sum="));

    (void)snprintf(cmd, sizeof(cmd), "%s mc %s --electrons-only --cpus %d 2>&1", AIM_CLI_BIN_PATH, fixture, (int)AIM_TEST_THREAD_COUNT);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 0, "aim mc --electrons-only exits 0 (got %d)", rc);
    CHECK(strstr(out, "species=0 (removed: electron field alone)") != NULL && strstr(out, "SPECIES 1") == NULL,
          "the protons are removed\n%s", out);
    CHECK(fabs(value_after(out, "CLOSURE species=e", "sum_N=") - 2.0) < 1e-5, "J_e^0 alone holds the 2 electrons");
    CHECK(strstr(out, "DIAGNOSTIC small_component_boundary_flux field=gamma_mc_rel") != NULL,
          "J_e^0 alone has its small-component flux too\n%s", out);

    /* off on request */
    (void)snprintf(cmd, sizeof(cmd), "%s mc %s --no-diagnostics --cpus %d 2>&1", AIM_CLI_BIN_PATH, fixture, (int)AIM_TEST_THREAD_COUNT);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 0 && strstr(out, "small_component_boundary_flux") == NULL && strstr(out, "BASIN 2") != NULL,
          "--no-diagnostics omits the flux (exit %d)\n%s", rc, out);

    /* a Levy-Leblond state has no small component: no flux is printed, and no zero in its place */
    (void)snprintf(cmd, sizeof(cmd), "%s mc %s/tests/data/neo_h2_ll.wfx --cpus %d 2>&1", AIM_CLI_BIN_PATH, AIM_SOURCE_DIR,
                   (int)AIM_TEST_THREAD_COUNT);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 0 && strstr(out, "FIELD gamma_mc electrons=nonrelativistic rho") != NULL &&
              strstr(out, "small_component_boundary_flux") == NULL,
          "the Levy-Leblond state is Gamma_MC and has no small-component flux (exit %d)\n%s", rc, out);
    CHECK(strstr(out, "frame=lab_pinned registry=gamma_MC_lab tier=green verdict=admissible status=selector") != NULL &&
              strstr(out, "no claim of the theory") == NULL && strstr(out, "RESULT field=gamma_mc status=selector") != NULL,
          "Gamma_MC of a lab_pinned state is GREEN and its result is no diagnostic\n%s", out);

    /* the same field in the body frame stays RED */
    (void)snprintf(cmd, sizeof(cmd), "%s mc %s/tests/data/hdp_mc_species.wfx --cpus %d 2>&1", AIM_CLI_BIN_PATH, AIM_SOURCE_DIR,
                   (int)AIM_TEST_THREAD_COUNT);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 0 && strstr(out, "frame=body_frame registry=gamma_MC tier=red verdict=open status=diagnostic") != NULL &&
              strstr(out, "no claim of the theory") != NULL,
          "Gamma_MC of a body_frame state is RED and its result is a diagnostic (exit %d)\n%s", rc, out);

    /* the project run computes no multicomponent field: the GREEN entry is refused with the command to use */
    (void)snprintf(cmd, sizeof(cmd), "%s run %s --selector gamma_MC_lab --bie off 2>&1", AIM_CLI_BIN_PATH, fixture);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 2 && strstr(out, "use the command mc") != NULL, "aim run sends gamma_MC_lab to aim mc (exit %d)\n%s", rc, out);

    (void)snprintf(cmd, sizeof(cmd), "%s run %s --selector gamma_mc_rel_lab --bie off 2>&1", AIM_CLI_BIN_PATH, fixture);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 2 && strstr(out, "use the command mc") != NULL, "aim run sends gamma_mc_rel_lab to aim mc (exit %d)\n%s", rc, out);

    /* the policy: a RED selector is not offered to the project run */
    (void)snprintf(cmd, sizeof(cmd), "%s run %s --selector gamma_mc_rel --bie off 2>&1", AIM_CLI_BIN_PATH, fixture);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 2 && strstr(out, "gamma_mc_rel has tier red") != NULL, "aim run refuses the RED selector (exit %d)\n%s", rc, out);
    (void)snprintf(cmd, sizeof(cmd), "%s mc %s/tests/data/h2o_rhf_631gs.wfx 2>&1", AIM_CLI_BIN_PATH, AIM_SOURCE_DIR);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 1, "a file without quantum species is not a multicomponent state (exit %d)", rc);

    if (!g_fail) printf("PASS: aim mc, the Gamma_MC^rel file route\n");
    return aim_test_status(g_fail);
}
#endif
