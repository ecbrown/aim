/*
 * test_cc_pair_density_cli.c -- the BIE of a coupled-cluster state and the audit of its pair density
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * `aim run --bie auto` partitions a coupled-cluster state whose host wrote its pair density, and `aim verify --audit`
 * says what that pair is (CONVENTIONS.md 4.9): the Hermitian part of the raw unrelaxed Lagrangian density, its
 * anti-Hermitian part as measured on the raw record the host archived, that the stored block is that Hermitian part, and
 * that aim does not ask the pair to be N-representable or positive (the closure is of the coupled-cluster energy, which
 * the density reproduces). The fixtures are the ChronusQ exports of test_cc_pair_density.c.
 *
 *   test_cc_pair_density_cli h2     H2 6-31G, two electrons, CCSD and EOM-CCSD exact: the RHF and the generalized
 *                                   (two-component, spin-free image) reference; the closure of the regional sum with the
 *                                   coupled-cluster energy and with the host's manifest terms; a pair the host refused for
 *                                   its size is named by the host's code
 *   test_cc_pair_density_cli water  water STO-3G, RHF and generalized reference, ten electrons: the same closure for the
 *                                   correlated density whose raw form is not Hermitian (slow)
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"

#include <math.h>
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

static int g_fail = 0;

#define CHECK(cond, ...)                                          \
    do {                                                          \
        if (!(cond)) {                                            \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);  \
            fprintf(stderr, __VA_ARGS__);                         \
            fputc('\n', stderr);                                  \
            g_fail = 1;                                           \
        }                                                         \
    } while (0)

#define DATA AIM_SOURCE_DIR "/tests/data/"

static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    size_t cap = 1u << 16, used = 0;
    char *buf = (char *)malloc(cap);
    while (buf) {
        const size_t got = fread(buf + used, 1u, cap - used - 1u, fp);
        used += got;
        if (used + 1u < cap) break;
        char *grown = (char *)realloc(buf, cap * 2u);
        if (!grown) { free(buf); buf = NULL; break; }
        buf = grown;
        cap *= 2u;
    }
    fclose(fp);
    if (buf) buf[used] = '\0';
    return buf;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fputs(text, fp);
    return fclose(fp) == 0;
}

static char *splice(char *text, char *at, size_t n, const char *to)
{
    const size_t keep_tail = strlen(at + n);
    char *out = (char *)malloc((size_t)(at - text) + strlen(to) + keep_tail + 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(at - text));
    strcpy(out + (at - text), to);
    strcpy(out + (at - text) + strlen(to), at + n);
    free(text);
    return out;
}

static char *replace_first(char *text, const char *from, const char *to)
{
    char *at = text ? strstr(text, from) : NULL;
    if (!at) { free(text); return NULL; }
    return splice(text, at, strlen(from), to);
}

static char *cut_block(char *text, const char *open, const char *close, int nth)
{
    char *at = text;
    for (int i = 0; at && i <= nth; ++i) {
        at = strstr(i == 0 ? at : at + strlen(open), open);
        if (!at) break;
    }
    char *end = at ? strstr(at, close) : NULL;
    if (!end) { free(text); return NULL; }
    end += strlen(close);
    if (*end == '\n') ++end;
    return splice(text, at, (size_t)(end - at), "");
}

static char *set_block_text(char *text, const char *open, const char *close, int nth, const char *inner)
{
    char *at = text;
    for (int i = 0; at && i <= nth; ++i) {
        at = strstr(i == 0 ? at : at + strlen(open), open);
        if (!at) break;
    }
    char *end = at ? strstr(at, close) : NULL;
    if (!end) { free(text); return NULL; }
    char *body = at + strlen(open);
    char *replacement = (char *)malloc(strlen(inner) + 5u);
    if (!replacement) { free(text); return NULL; }
    snprintf(replacement, strlen(inner) + 5u, "\n %s\n", inner);
    char *out = splice(text, body, (size_t)(end - body), replacement);
    free(replacement);
    return out;
}

/* A fixture the host did not form the pair of: no legacy block, no pair record or link, the rank-two coverage UNAVAILABLE
 * with the host's reason, and the declaration that the pair is unavailable. */
static char *without_pair(char *text, const char *reason)
{
    text = text ? cut_block(text, "<Active 2-RDMs>", "</Active 2-RDMs>", 0) : NULL;
    text = text ? cut_block(text, "<AIM RDM Tensor Block>", "</AIM RDM Tensor Block>", 2) : NULL;
    text = text ? cut_block(text, "<AIM RDM Tensor Block>", "</AIM RDM Tensor Block>", 1) : NULL;
    text = text ? cut_block(text, "<AIM RDM Block Link>", "</AIM RDM Block Link>", 1) : NULL;
    text = text ? set_block_text(text, "<AIM RDM Coverage Status>", "</AIM RDM Coverage Status>", 1, "UNAVAILABLE") : NULL;
    text = text ? set_block_text(text, "<AIM RDM Coverage Reason>", "</AIM RDM Coverage Reason>", 1, reason) : NULL;
    return text ? replace_first(text, "<End of WFX File>",
                                "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n<End of WFX File>")
                : NULL;
}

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
    const int status = pclose(fp);
#if !defined(_WIN32)
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
#else
    return status;
#endif
}

/* aim run on a fixture text, then aim verify --audit on its container; the output of the audit goes to out */
static int run_and_audit(const char *tag, const char *wfx_text, char *out, size_t cap)
{
    char wfx[1024], h5[1024], cmd[4096];
    const int pid = (int)getpid();
    snprintf(wfx, sizeof(wfx), "%s/ccpair_cli_%d_%s.wfx", AIM_BINARY_DIR, pid, tag);
    snprintf(h5, sizeof(h5), "%s/ccpair_cli_%d_%s.aimh5", AIM_BINARY_DIR, pid, tag);
    remove(h5);
    if (!wfx_text || !write_text(wfx, wfx_text)) return -2;
    snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --h5 \"%s\" --bie auto --cpus 2 -q 2>&1", AIM_CLI_BIN_PATH, wfx, h5);
    int rc = run_capture(cmd, out, cap);
    if (rc != 0) {
        remove(wfx);
        return rc ? rc : -3;
    }
    snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, h5);
    rc = run_capture(cmd, out, cap);
    remove(wfx);
    remove(h5);
    return rc;
}

/* The number after "key=" in the audit line, NAN when the key is absent */
static double token_value(const char *out, const char *key)
{
    const char *p = out;
    const size_t n = strlen(key);
    while ((p = strstr(p, key)) != NULL) {
        if (p == out || p[-1] == ' ') return strtod(p + n, NULL);
        p += n;
    }
    return NAN;
}

/* A closed audit: the pair the host wrote is partitioned, the regional sum closes the coupled-cluster energy and the host's
 * manifest terms (the two-electron term of the pair), and the pair is described as the Hermitian part of the raw density. */
static void expect_partitioned(const char *what, const char *out, int rc, double ah_min, double ah_max, double dE_limit)
{
    CHECK(rc == 0 && strstr(out, "bie_status=available") && strstr(out, "bie_partition=punctured_maxwell_ray") &&
          strstr(out, " energy_closure=passed") && strstr(out, " native_terms=passed") && strstr(out, " status=passed") &&
          !strstr(out, "unresolved="), "%s: the pair is partitioned and every closure passes (rc=%d): %s", what, rc, out);
    CHECK(strstr(out, " cc_pair=hermitian_part_of_raw") && strstr(out, " cc_pair_hermitian_check=passed") &&
          strstr(out, " cc_pair_n_representability=not_required"),
          "%s: the audit says the pair is the Hermitian part of the raw density and need not be N-representable: %s", what, out);
    const double max = token_value(out, "cc_pair_antihermitian_max="), fro = token_value(out, "cc_pair_antihermitian_fro="),
                 res = token_value(out, "cc_pair_hermitian_residual=");
    CHECK(isfinite(max) && max >= ah_min && max <= ah_max && isfinite(fro) && fro >= max && isfinite(res) && res < 1e-12,
          "%s: the anti-Hermitian part of the raw density, as measured on the archived record: max %.3e (within [%.1e, %.1e]), "
          "Frobenius %.3e, stored-block residual %.2e", what, max, ah_min, ah_max, fro, res);
    const double dE = token_value(out, "dE=");
    CHECK(isfinite(dE) && fabs(dE) < dE_limit, "%s: the regional energy sum closes the source energy (dE %+.3e, limit %.1e)", what,
          dE, dE_limit);
    const double dE2 = token_value(out, "dE_two_electron="), dE1 = token_value(out, "dE_one_electron=");
    CHECK(isfinite(dE2) && fabs(dE2) < 1e-8 && isfinite(dE1) && fabs(dE1) < 1e-8,
          "%s: the host's two-electron and one-electron terms are those of the 1-RDM and the pair (dE_two_electron %+.2e, "
          "dE_one_electron %+.2e)", what, dE2, dE1);
}

static void test_h2(void)
{
    static char out[65536];
    int rc;
    char *text;

    /* two electrons: CCSD is exact, so the Lagrangian density is Hermitian and the closure is that of an exact pair */
    rc = run_and_audit("h2_rhf", text = read_text(DATA "cc_rhf_h2_631g_ccsd_pair.wfx"), out, sizeof(out));
    free(text);
    expect_partitioned("H2 6-31G RHF-CCSD", out, rc, 0.0, 1e-9, 1e-3);

    rc = run_and_audit("h2_ghf", text = read_text(DATA "cc_ghf_h2_631g_ccsd_pair.wfx"), out, sizeof(out));
    free(text);
    expect_partitioned("H2 6-31G GHF-CCSD (spin-free image)", out, rc, 0.0, 1e-9, 1e-3);
    CHECK(strstr(out, "domain=molecular") != NULL && strstr(out, "domain=spinor") == NULL,
          "a declared spin-free image is analysed on the scalar route, as the spin-free state it declares: %s", out);

    /* an EOM-CCSD root: its own pair, of its own kind */
    rc = run_and_audit("h2_eom", text = read_text(DATA "cc_rhf_h2_631g_eomccsd_pair.wfx"), out, sizeof(out));
    free(text);
    expect_partitioned("H2 6-31G EOM-CCSD root (RHF)", out, rc, 0.0, 1e-9, 1e-3);
    CHECK(strstr(out, " cc_pair_kind=EOM_CC_UNRELAXED") != NULL, "the EOM root is of kind EOM_CC_UNRELAXED: %s", out);

    /* a pair the host refused for its size: no partition, and the host's code is named */
    text = without_pair(read_text(DATA "cc_rhf_h2_631g_ccsd_pair.wfx"),
                        "cc_pair_density_too_large: the dense pair density needs more memory than the budget");
    CHECK(text != NULL, "build the refused-for-size fixture");
    rc = run_and_audit("h2_toolarge", text, out, sizeof(out));
    free(text);
    CHECK(rc == 0 && strstr(out, "bie_status=unavailable") && strstr(out, " energy_closure=unavailable") &&
          strstr(out, " cc_pair=unavailable") && strstr(out, " cc_pair_status=UNAVAILABLE") &&
          strstr(out, " cc_pair_reason=cc_pair_density_too_large") && strstr(out, " status=partial") &&
          !strstr(out, " cc_pair_hermitian_check") && !strstr(out, " status=failed"),
          "a pair refused for its size: no BIE, the host's code named, the audit partial and not a failure (rc=%d): %s", rc, out);

    /* a file written before the host formed the pair: the 1-RDM only, and no pair record to describe */
    rc = run_and_audit("old_rhf", text = read_text(DATA "cc_rhf_h2o_sto3g_ccsd.wfx"), out, sizeof(out));
    free(text);
    CHECK(rc == 0 && strstr(out, "bie_status=unavailable") && strstr(out, " cc_pair=unavailable") &&
          !strstr(out, " cc_pair_reason=") && strstr(out, " status=partial"),
          "an export without a pair has none, and no reason the host did not give is invented (rc=%d): %s", rc, out);
}

static void test_water(void)
{
    static char out[65536];
    int rc;
    char *text;
    /* ten electrons: the raw density is not Hermitian (anti-Hermitian part 1e-3 to 1e-4 in the Frobenius norm of a pair of
     * norm 20), the Hermitian part reproduces the coupled-cluster energy, and the regional sum closes it to the accuracy of
     * the quadrature (tol_E 9e-3) */
    rc = run_and_audit("water_rhf", text = read_text(DATA "cc_rhf_h2o_sto3g_ccsd_pair.wfx"), out, sizeof(out));
    free(text);
    expect_partitioned("water STO-3G RHF-CCSD", out, rc, 1e-4, 1e-2, 2e-3);

    rc = run_and_audit("water_ghf", text = read_text(DATA "cc_ghf_h2o_sto3g_ccsd_pair.wfx"), out, sizeof(out));
    free(text);
    expect_partitioned("water STO-3G GHF-CCSD (spin-free image)", out, rc, 1e-4, 1e-2, 2e-3);
}

int main(int argc, char **argv)
{
    if (!aim_has_hdf5()) {
        printf("cc_pair_density_cli: HDF5 is not available; nothing to test\n");
        return 0;
    }
    const char *which = argc > 1 ? argv[1] : "h2";
    if (strcmp(which, "h2") == 0) test_h2();
    else if (strcmp(which, "water") == 0) test_water();
    else {
        fprintf(stderr, "usage: %s h2|water\n", argv[0]);
        return 2;
    }
    if (g_fail == 0) printf("cc_pair_density_cli %s: ok\n", which);
    return g_fail;
}
