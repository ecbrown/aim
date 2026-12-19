/*
 * test_one_electron_pair.c -- the pair channel of a one-electron state, and when it is unavailable
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * With one electron there is no pair density to integrate, and the pair energies of the basin interaction energies are
 * exact for a one-electron Hamiltonian with no exchange-correlation functional and an all-electron potential, that is
 * Hartree-Fock. A functional, a pseudopotential or an ECP makes that statement false. At 4541497 the loader ignored
 * <AIM Pair Density Unavailable> for one electron and never read the functional or the potential family, so a
 * one-electron PBE+GTH H2+ exported by CP2K got basin interaction energies and an audit that passed, and only
 * --qc-energy disagreed (+5.2e-4 hartree; B24). Now any declared functional other than Hartree-Fock,
 * Kohn-Sham model, pseudopotential, ECP or statement of the host leaves the pair density unavailable, with the reason
 * named, so basin energies are refused and the audit says so.
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_test_skip.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef AIM_CLI_BIN_PATH
#  ifdef _WIN32
#    define popen _popen
#    define pclose _pclose
#  else
#    include <sys/wait.h>
#  endif
#endif

static int g_fail = 0;

#define CHECK(cond, ...)                                       \
    do {                                                       \
        if (!(cond)) {                                         \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__); \
            fprintf(stderr, __VA_ARGS__);                      \
            fputc('\n', stderr);                               \
            g_fail = 1;                                        \
        }                                                      \
    } while (0)

static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    char *buf = (char *)calloc(1u << 20, 1u);
    const size_t n = buf ? fread(buf, 1u, (1u << 20) - 1u, fp) : 0;
    fclose(fp);
    if (!buf || n == 0) { free(buf); return NULL; }
    return buf;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fputs(text, fp);
    return fclose(fp) == 0;
}

static int count_text(const char *text, const char *needle)
{
    int n = 0;
    for (const char *p = text; p && (p = strstr(p, needle)) != NULL; p += strlen(needle)) ++n;
    return n;
}

/* HD+ with one electron (the multicomponent fixture without its species), and the given extra blocks before the end */
static char *one_electron_text(const char *extra)
{
    char *t = read_text(AIM_SOURCE_DIR "/tests/data/hdp_mc_species.wfx");
    if (!t) return NULL;
    char *cut = strstr(t, "<Non-BO Quantum Species>");
    if (!cut) { free(t); return NULL; }
    *cut = '\0';
    char *out = (char *)calloc(strlen(t) + strlen(extra) + 64u, 1u);
    if (out) {
        strcpy(out, t);
        strcat(out, extra);
        strcat(out, "<End of WFX File>\n");
    }
    free(t);
    return out;
}

typedef struct case_def {
    const char *name;
    const char *extra;
    int unavailable;
    const char *reason;
} case_def;

static void check_handle(const char *what, const char *path, int unavailable, const char *reason)
{
    int32_t st = AIM_OK;
    aim_wfn *w = aim_wfn_load_file(path, NULL, NULL, NULL, &st);
    CHECK(w != NULL, "%s: load (%d)", what, (int)st);
    if (!w) return;
    char got[64] = "unset";
    const int32_t un = aim_wfn_pair_density_unavailable(w, got, sizeof(got));
    CHECK(un == (unavailable ? 1 : 0) && strcmp(got, reason) == 0, "%s: unavailable=%d reason '%s' (expected %d '%s')", what,
          (int)un, got, unavailable, reason);
    int32_t tier = -1;
    CHECK(aim_wfn_xc_info(w, &tier, NULL, NULL) == AIM_OK && (tier == AIM_XC_UNAVAILABLE) == (unavailable != 0),
          "%s: XC tier %d", what, (int)tier);
    aim_wfn_destroy(w);
}

#ifdef AIM_CLI_BIN_PATH
static int run_capture(const char *cmd, char *buf, size_t cap)
{
    FILE *fp = popen(cmd, "r");
    if (!fp) return -1;
    size_t used = 0;
    while (used + 1u < cap) {
        const size_t nr = fread(buf + used, 1u, cap - 1u - used, fp);
        if (nr == 0) break;
        used += nr;
    }
    buf[used] = '\0';
    const int st = pclose(fp);
#  ifdef _WIN32
    return st;
#  else
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#  endif
}
#endif

int main(void)
{
    static const case_def cases[] = {
        {"plain Hartree-Fock", "", 0, ""},
        {"HF(1.000000), CP2K's Hartree-Fock", "<AIM Exchange-Correlation Functional>\n HF(1.000000)\n</AIM Exchange-Correlation Functional>\n", 0, ""},
        {"an all-electron potential", "<AIM Potential Family>\n 1 H ALL ALL 1.0000 1.0000\n 2 H GHOST NONE 0.0000 0.0000\n</AIM Potential Family>\n", 0, ""},
        {"PBE", "<AIM Exchange-Correlation Functional>\n PBE\n</AIM Exchange-Correlation Functional>\n", 1, "exchange_correlation_functional"},
        {"a hybrid, HF(0.250000)", "<AIM Exchange-Correlation Functional>\n HF(0.250000)\n</AIM Exchange-Correlation Functional>\n", 1,
         "exchange_correlation_functional"},
        {"a Kohn-Sham model without a functional tag", "<Model>\n UKS LDA\n</Model>\n", 1, "exchange_correlation_functional"},
        {"a GTH pseudopotential", "<AIM Potential Family>\n 1 H GTH GTH-PBE-q1 1.0000 1.0000\n 2 H GTH GTH-PBE-q1 1.0000 1.0000\n</AIM Potential Family>\n", 1,
         "pseudopotential"},
        {"an ECP label", "<Relativistic Hamiltonian>\n 2C-ECP 1.370359990840000E+002\n</Relativistic Hamiltonian>\n", 1,
         "effective_core_potential"},
        {"the host's own statement", "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n", 1, "declared_by_host"},
        {"a functional with the host's statement: the functional is named",
         "<AIM Exchange-Correlation Functional>\n PBE\n</AIM Exchange-Correlation Functional>\n"
         "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n", 1, "exchange_correlation_functional"},
        /* a hexadecimal float is not a number a file writes: HF(0x1p0) is not the fraction 1 (B35) */
        {"HF(0x1p0), a fraction that is not decimal", "<AIM Exchange-Correlation Functional>\n HF(0x1p0)\n</AIM Exchange-Correlation Functional>\n", 1,
         "exchange_correlation_functional"},
    };
    char wfx[1024], h5[1024], wfx2[1024];
    snprintf(wfx, sizeof(wfx), "%s/test_one_electron_pair.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_one_electron_pair.aimh5", AIM_BINARY_DIR);
    snprintf(wfx2, sizeof(wfx2), "%s/test_one_electron_pair_rt.wfx", AIM_BINARY_DIR);
    const int have_hdf5 = aim_has_hdf5();
    if (!have_hdf5) {
        aim_test_skip("AIM-H5 declaration round-trip and CLI checks need HDF5 (libaim built without HDF5)");
    }
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        char *t = one_electron_text(cases[i].extra);
        CHECK(t && write_text(wfx, t), "%s: write the variant", cases[i].name);
        free(t);
        check_handle(cases[i].name, wfx, cases[i].unavailable, cases[i].reason);
    }

    /* the declarations travel with the container: WFX -> AIM-H5 -> loader, and AIM-H5 -> WFX writes them again once */
    if (have_hdf5) {
        static const size_t travelling[] = {3, 6, 8};
        for (size_t j = 0; j < sizeof(travelling) / sizeof(travelling[0]); ++j) {
            const case_def *c = &cases[travelling[j]];
            char *t = one_electron_text(c->extra);
            CHECK(t && write_text(wfx, t), "%s: write for the container", c->name);
            free(t);
            remove(h5);
            const int32_t rc = aim_wfx_to_h5(wfx, h5);
            CHECK(rc == AIM_OK, "%s: convert (%d)", c->name, (int)rc);
            check_handle(c->name, h5, c->unavailable, c->reason);
            CHECK(aim_h5_to_wfx(h5, wfx2) == AIM_OK, "%s: export", c->name);
            char *back = read_text(wfx2);
            if (travelling[j] == 6) {
                CHECK(back && count_text(back, "<AIM Potential Family>") == 1 && count_text(back, "GTH-PBE-q1") == 2,
                      "the potential family is written back once");
            } else if (travelling[j] == 3) {
                CHECK(back && count_text(back, "<AIM Exchange-Correlation Functional>") == 1,
                      "the functional is written back once");
            }
            free(back);
            check_handle("exported WFX", wfx2, c->unavailable, c->reason);
        }
    }

#ifdef AIM_CLI_BIN_PATH
    /* the command line: a refused request names the reason, the default run and the audit say there is no closure */
    if (have_hdf5) {
        char out[16384], cmd[4096], run_h5[1100];
        snprintf(run_h5, sizeof(run_h5), "%s/test_one_electron_pair_run.aimh5", AIM_BINARY_DIR);
        char *t = one_electron_text(cases[3].extra); /* PBE */
        CHECK(t && write_text(wfx, t), "write the PBE variant for the CLI");
        free(t);
        remove(run_h5);
        snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --bie on --cpus 2 -q 2>&1", AIM_CLI_BIN_PATH, wfx, run_h5);
        int rc = run_capture(cmd, out, sizeof(out));
        CHECK(rc != 0 && rc != -1 && strstr(out, "the pair density is unavailable (exchange_correlation_functional)") != NULL &&
                  strstr(out, "basin interaction energies are refused") != NULL,
              "--bie on is refused and names the reason: exit %d: %s", rc, out);
        remove(run_h5);
        snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --cpus 2 -q 2>&1", AIM_CLI_BIN_PATH, wfx, run_h5);
        (void)run_capture(cmd, out, sizeof(out));
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, run_h5);
        rc = run_capture(cmd, out, sizeof(out));
        const char *line = strstr(out, "AUDIT");
        CHECK(line && rc == 0 && strstr(line, "energy_closure=unavailable pair_density=unavailable pair_density_reason="
                                              "exchange_correlation_functional") != NULL &&
                  strstr(line, "status=partial") != NULL,
              "the audit of a one-electron Kohn-Sham state is partial and names the reason: exit %d: %s", rc, out);
        remove(run_h5);
        /* and plain Hartree-Fock keeps its basin energies and its closure */
        t = one_electron_text(cases[0].extra);
        CHECK(t && write_text(wfx, t), "write the plain variant for the CLI");
        free(t);
        snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --cpus 2 -q 2>&1", AIM_CLI_BIN_PATH, wfx, run_h5);
        (void)run_capture(cmd, out, sizeof(out));
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, run_h5);
        rc = run_capture(cmd, out, sizeof(out));
        line = strstr(out, "AUDIT");
        CHECK(line && rc == 0 && strstr(line, "energy_closure=passed") != NULL && strstr(line, "pair_density=") == NULL,
              "one-electron Hartree-Fock keeps its basin energies: exit %d: %s", rc, out);
        remove(run_h5);
    }
#endif

    remove(wfx);
    remove(wfx2);
    remove(h5);
    if (g_fail) return 1;
    printf("PASS: the pair channel of a one-electron state\n");
    return aim_test_status(0);
}
