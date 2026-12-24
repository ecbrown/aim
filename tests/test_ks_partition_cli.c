/*
 * test_ks_partition_cli.c — what the command line says of a Kohn-Sham state: the model it partitions, and every refusal by name
 *
 * The fixtures are ChronusQ exports with `<AIM Exchange-Correlation Functional Definition>` (CONVENTIONS.md 4.11.14).
 *   * RB3LYP water (STO-3G) and an unrestricted BLYP sodium atom (doublet): aim run --bie auto gives the canonical
 *     punctured-Maxwell partition; aim verify --audit closes every term of the host's manifest (one_electron,
 *     nuclear_repulsion, two_electron, exchange_correlation) and the sum of the basin rows, labels the pair density as
 *     the Kohn-Sham model and ends in status=passed with exit status 0;
 *   * CAM-B3LYP (range separation), a state with quantum species (NEO) and a two-component generalized Kohn-Sham state
 *     keep BIE unavailable with their own reason in bie_reason, an audit that is partial and not failed, and no
 *     substituted partition; an explicit component-sum request for the model is refused by name.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if !defined(_WIN32)
#  include <sys/wait.h>
#  include <unistd.h>
#else
#  include <process.h>
#  define popen _popen
#  define pclose _pclose
#  define getpid _getpid
#endif

static int g_failures = 0;
#define CHECK(cond, msg) \
    do { if (!(cond)) { fprintf(stderr, "FAIL [%s:%d]: %s\n", __FILE__, __LINE__, (msg)); ++g_failures; } } while (0)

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
#if !defined(_WIN32)
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#else
    return st;
#endif
}

/* Whether the AUDIT line of an output holds a token. The lines that follow it (THEORY_CELL and THEORY_CHAIN, CONVENTIONS.md
 * 4.13) have tokens of their own, among them pair_density=, which is the stamp's and not the audit's. */
static int audit_line_has(const char *out, const char *token)
{
    const char *a = strstr(out, "AUDIT ");
    if (!a) return 0;
    const char *e = strchr(a, '\n');
    const size_t n = e ? (size_t)(e - a) : strlen(a), len = strlen(token);
    for (size_t k = 0; k + len <= n; ++k) {
        if (strncmp(a + k, token, len) == 0) return 1;
    }
    return 0;
}

static void audit_of(const char *bin, const char *h5, char *out, size_t cap, int *status)
{
    char cmd[2048];
    (void)snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", bin, h5);
    *status = run_capture(cmd, out, cap);
}

int main(void)
{
    if (!aim_has_hdf5()) {
        printf("ks_partition_cli: HDF5 is not available; nothing to test\n");
        return 0;
    }
    const char *bin = AIM_CLI_BIN_PATH;
    const int pid = (int)getpid();
    char cmd[4096], out[65536], h5[1024], wfx[1024], js[1024];
    int rc = 0;

    /* the model: an RB3LYP water and an unrestricted BLYP atom */
    static const struct { const char *file, *name; double alpha; } good[] = {
        {"ks_rb3lyp_h2o_sto3g.wfx", "B3LYP", 0.2}, {"ks_ublyp_na_sto3g.wfx", "BLYP", 0.0}};
    for (size_t i = 0; i < sizeof(good) / sizeof(good[0]); ++i) {
        (void)snprintf(wfx, sizeof(wfx), "%s/tests/data/%s", AIM_SOURCE_DIR, good[i].file);
        (void)snprintf(h5, sizeof(h5), "%s/kspcli_%d_%zu.aimh5", AIM_BINARY_DIR, pid, i);
        (void)snprintf(js, sizeof(js), "%s/kspcli_%d_%zu.json", AIM_BINARY_DIR, pid, i);
        (void)remove(h5);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --h5 \"%s\" --json \"%s\" --bie auto --cpus 2 -q 2>&1",
                       bin, wfx, h5, js);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && strstr(out, "has_bie=1") != NULL && strstr(out, "partition=punctured_maxwell_ray") != NULL,
              "aim run gives the canonical partition of the Kohn-Sham model");
        audit_of(bin, h5, out, sizeof(out), &rc);
        char want[96];
        (void)snprintf(want, sizeof(want), " xc_functional=%s ", good[i].name);
        CHECK(rc == 0 && strstr(out, "pair_density=model pair_density_model=ks_functional") != NULL && strstr(out, want) != NULL,
              "the audit labels the pair density as the Kohn-Sham model and names the functional");
        CHECK(strstr(out, "bie_partition=punctured_maxwell_ray") != NULL && strstr(out, "energy_closure=passed") != NULL &&
              strstr(out, " dE_exchange_correlation=") != NULL && strstr(out, " xc_limit=") != NULL &&
              strstr(out, " dE_two_electron=") != NULL && strstr(out, "native_terms=passed") != NULL &&
              strstr(out, " status=passed") != NULL && strstr(out, "unresolved=") == NULL,
              "every term of the host's manifest is compared, exchange_correlation included, and the audit passes");
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" energy \"%s\" 2>&1", bin, wfx);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && strstr(out, "E_xc_semilocal=") != NULL && strstr(out, "pair_density_model=ks_functional") != NULL,
              "aim energy reports the semilocal exchange-correlation energy of the model");
        if (i == 0) {
            /* the comparison route is not defined for the model */
            (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --h5 \"%s_top.aimh5\" --bie on --bie-partition "
                                             "topological_component_sum --cpus 2 -q 2>&1", bin, wfx, h5);
            rc = run_capture(cmd, out, sizeof(out));
            CHECK(rc != 0 && strstr(out, "ks_component_sum_partition_unsupported") != NULL,
                  "an explicit component-sum request for the model is refused by name");
            (void)snprintf(cmd, sizeof(cmd), "%s_top.aimh5", h5);
            (void)remove(cmd);
        }
        (void)remove(h5);
        (void)remove(js);
    }

    /* the refusals, each by its own reason, and the audit is partial, never failed */
    static const struct { const char *file, *reason; } refused[] = {
        {"ks_rcamb3lyp_h2o_sto3g.wfx", "ks_range_separated_exchange_not_implemented"},
        {"ks_neo_rb3lyp_h2o_sto3g.wfx", "ks_multicomponent_neo_unsupported"},
        {"ks_ghf_gb3lyp_h2o_321g.wfx", "ks_noncollinear_spinor_functional_unsupported"}};
    for (size_t i = 0; i < sizeof(refused) / sizeof(refused[0]); ++i) {
        (void)snprintf(wfx, sizeof(wfx), "%s/tests/data/%s", AIM_SOURCE_DIR, refused[i].file);
        (void)snprintf(h5, sizeof(h5), "%s/kspcli_%d_ref%zu.aimh5", AIM_BINARY_DIR, pid, i);
        (void)remove(h5);
        (void)snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --h5 \"%s\" --bie auto --cpus 2 -q 2>&1", bin, wfx, h5);
        rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc == 0 && strstr(out, "has_bie=0") != NULL, "a state that aim does not partition keeps topology and no energies");
        char want[160];
        (void)snprintf(want, sizeof(want), "status=unavailable reason=%s", refused[i].reason);
        CHECK(strstr(out, want) != NULL, "the BIE status of the run names the reason of the refusal");
        audit_of(bin, h5, out, sizeof(out), &rc);
        (void)snprintf(want, sizeof(want), "bie_reason=%s", refused[i].reason);
        CHECK(rc == 0 && strstr(out, want) != NULL && !audit_line_has(out, "pair_density=model") &&
              strstr(out, " status=partial") != NULL && strstr(out, "bie_partition=") == NULL,
              "the audit names the reason, is partial and not failed, and substitutes no partition");
        (void)remove(h5);
    }

    if (g_failures) {
        fprintf(stderr, "%d check(s) failed\n", g_failures);
        return 1;
    }
    printf("ks_partition_cli: all checks passed\n");
    return 0;
}
