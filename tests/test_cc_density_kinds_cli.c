/*
 * test_cc_density_kinds_cli.c -- the converged flag of the selected state in `aim verify --audit`
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The audit prints state_converged=1 or state_converged=0 from the identity record of the analysed state, and a state
 * its host did not converge is analysed but never qualified: `unresolved=` names state_not_converged and the status is
 * partial, whatever else the audit found (CONVENTIONS.md 4.9, "The converged flag of the selected state").
 * The Kohn-Sham fixture (tests/data/ks_rb3lyp_h2o_sto3g.wfx) is the control: the audit of its state is `passed`, and
 * with the host's converged flag set to 0 it is `partial` and nothing else changes. The coupled-cluster fixtures are
 * the ChronusQ exports of test_cc_density_kinds.c, on the scalar route (water, RHF reference) and on the spinor route
 * (H2, generalized reference), where the audit also shows the kind of the bound 1-RDM.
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

#define RHF_CCSD AIM_SOURCE_DIR "/tests/data/cc_rhf_h2o_sto3g_ccsd.wfx"
#define GHF_CCSD AIM_SOURCE_DIR "/tests/data/cc_ghf_h2_631g_ccsd.wfx"
#define GHF_EOM AIM_SOURCE_DIR "/tests/data/cc_ghf_h2_631g_eomccsd.wfx"
#define KS_RB3LYP AIM_SOURCE_DIR "/tests/data/ks_rb3lyp_h2o_sto3g.wfx"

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

/* The text with the first `from` replaced by `to`; the input is freed. NULL when `from` does not occur. */
static char *replace_first(char *text, const char *from, const char *to)
{
    char *at = text ? strstr(text, from) : NULL;
    if (!at) { free(text); return NULL; }
    char *out = (char *)malloc(strlen(text) + strlen(to) + 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(at - text));
    strcpy(out + (at - text), to);
    strcat(out, at + strlen(from));
    free(text);
    return out;
}

/* The converged flag of the (single) state record set to 0 */
static char *unconverge(char *text)
{
    return replace_first(text, "<AIM State Converged>\n 1\n</AIM State Converged>",
                         "<AIM State Converged>\n 0\n</AIM State Converged>");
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
    snprintf(wfx, sizeof(wfx), "%s/cckinds_cli_%d_%s.wfx", AIM_BINARY_DIR, pid, tag);
    snprintf(h5, sizeof(h5), "%s/cckinds_cli_%d_%s.aimh5", AIM_BINARY_DIR, pid, tag);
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

int main(void)
{
    if (!aim_has_hdf5()) {
        printf("cc_density_kinds_cli: HDF5 is not available; nothing to test\n");
        return 0;
    }
    static char out[65536];
    int rc;
    char *text;

    /* control: a Kohn-Sham state that passes; the flag is printed, and only the flag changes the status */
    rc = run_and_audit("ks_ok", text = read_text(KS_RB3LYP), out, sizeof(out));
    free(text);
    CHECK(rc == 0 && strstr(out, " state_converged=1 ") && strstr(out, " status=passed") && !strstr(out, "unresolved="),
          "a converged Kohn-Sham state: state_converged=1 and status=passed (rc=%d): %s", rc, out);
    text = unconverge(read_text(KS_RB3LYP));
    CHECK(text != NULL, "set the converged flag of the Kohn-Sham fixture to 0");
    rc = run_and_audit("ks_bad", text, out, sizeof(out));
    free(text);
    CHECK(rc == 0 && strstr(out, " state_converged=0 ") && strstr(out, "unresolved=state_not_converged") &&
          strstr(out, " status=partial") && !strstr(out, " status=passed") && !strstr(out, " status=failed"),
          "the same state, not converged: partial and named, never passed, not a failure (rc=%d): %s", rc, out);

    /* a coupled-cluster ground state of a scalar reference */
    rc = run_and_audit("cc_rhf", text = read_text(RHF_CCSD), out, sizeof(out));
    free(text);
    CHECK(rc == 0 && strstr(out, " state_converged=1 ") && strstr(out, "bie_status=unavailable") &&
          strstr(out, "pair_density=unavailable") && strstr(out, " status=partial") && !strstr(out, "state_not_converged"),
          "a converged coupled-cluster state: flag 1, no pair density, partial (rc=%d): %s", rc, out);
    text = unconverge(read_text(RHF_CCSD));
    CHECK(text != NULL, "set the converged flag of the coupled-cluster fixture to 0");
    rc = run_and_audit("cc_rhf_bad", text, out, sizeof(out));
    free(text);
    CHECK(rc == 0 && strstr(out, " state_converged=0 ") && strstr(out, "state_not_converged") &&
          strstr(out, " status=partial"),
          "an unconverged coupled-cluster state names state_not_converged (rc=%d): %s", rc, out);

    /* the same on the spinor route, where the state binding is kept */
    rc = run_and_audit("cc_ghf", text = read_text(GHF_CCSD), out, sizeof(out));
    free(text);
    CHECK(rc == 0 && strstr(out, "domain=spinor") && strstr(out, "kind=CC_LAMBDA_UNRELAXED") &&
          strstr(out, " state_converged=1 ") && strstr(out, " status=partial") && !strstr(out, " status=failed"),
          "a two-component coupled-cluster state keeps its spinor binding and kind (rc=%d): %s", rc, out);
    text = unconverge(read_text(GHF_CCSD));
    CHECK(text != NULL, "set the converged flag of the spinor fixture to 0");
    rc = run_and_audit("cc_ghf_bad", text, out, sizeof(out));
    free(text);
    CHECK(rc == 0 && strstr(out, "domain=spinor") && strstr(out, " state_converged=0 ") &&
          strstr(out, "state_not_converged") && strstr(out, " status=partial"),
          "and an unconverged one is named on that route too (rc=%d): %s", rc, out);

    /* the MCP state tools select the states of the EOM file by the same tokens, and refuse the other kind */
    char cmd[8192];
    snprintf(cmd, sizeof(cmd),
             "printf '%%s\\n'"
             " '{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_select_state\","
             "\"arguments\":{\"path\":\"%s\",\"state_id\":1,\"density_kind\":\"EOM_CC_UNRELAXED\"}}}'"
             " '{\"jsonrpc\":\"2.0\",\"id\":2,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_select_state\","
             "\"arguments\":{\"path\":\"%s\",\"state_id\":1,\"density_kind\":\"CC_LAMBDA_UNRELAXED\"}}}'"
             " '{\"jsonrpc\":\"2.0\",\"id\":3,\"method\":\"tools/call\",\"params\":{\"name\":\"aim_select_state\","
             "\"arguments\":{\"path\":\"%s\",\"native_root\":0,\"native_root_index_base\":0,\"symmetry\":\"A\","
             "\"density_kind\":\"EOM_CC_UNRELAXED\"}}}'"
             " | \"%s\" mcp 2>&1",
             GHF_EOM, GHF_EOM, GHF_EOM, AIM_CLI_BIN_PATH);
    rc = run_capture(cmd, out, sizeof(out));
    CHECK(rc == 0 && strstr(out, "\"selection\":{\"mode\":\"state_id\",\"density_kind\":\"EOM_CC_UNRELAXED\"") &&
          strstr(out, "state_density_unavailable") &&
          strstr(out, "\"selection\":{\"mode\":\"native_root\",\"density_kind\":\"EOM_CC_UNRELAXED\""),
          "aim_select_state selects the EOM root by its kind, by identity and by native root, and refuses the Lambda kind for it "
          "(rc=%d): %s", rc, out);
    return g_fail;
}
