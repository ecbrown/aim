/*
 * test_cc_density_kinds.c -- the coupled-cluster density kinds, and the converged flag of the audit
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * CONVENTIONS.md 4.9 ("Density kinds") has the closed vocabulary CI_UNRELAXED, ZVEC_RELAXED, CC_LAMBDA_UNRELAXED and
 * EOM_CC_UNRELAXED for a state-specific one-particle density. Until 1.1.0 a coupled-cluster host had to call its
 * density CI_UNRELAXED, because the scalar loader refused any other token and the two-component loader read a file
 * with another token without its state binding. The fixtures are ChronusQ exports (tests/data/cc_*.wfx):
 *   - cc_rhf_h2o_sto3g_ccsd.wfx: a closed-shell RHF CCSD ground state of water (CC_LAMBDA_UNRELAXED, scalar loader);
 *   - cc_ghf_h2_631g_ccsd.wfx: the same for H2 from a generalized (two-component) reference (spinor loader);
 *   - cc_ghf_h2_631g_eomccsd.wfx: the ground state and two EOM-CCSD roots of H2 (CC_LAMBDA_UNRELAXED and
 *     EOM_CC_UNRELAXED states in one catalog).
 * The test checks, with the public API only, that
 *   1. the vocabulary maps tokens to enumerators and back, and a text outside it is no kind;
 *   2. each loader selects the block of a coupled-cluster kind by identity and by ordinal, keeps the kind in the
 *      identity it reports, never falls back to another kind, and leaves no pair density (BIE refused by name);
 *   3. the kind survives a rewrite of the WFX (provenance record) and the AIM-H5 conversion;
 *   4. a matrix with natural occupations below 0 and above 1 (a coupled-cluster density need not be N-representable)
 *      loads as stored, unclipped and unrefused;
 * test_cc_density_kinds_cli.c checks the audit of the same fixtures: `aim verify --audit` prints the converged flag of
 * the selected state, and a state its host did not converge is never `status=passed`.
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

/* The text with every `from` replaced by `to`; the input is freed. NULL when `from` does not occur. */
static char *replace_all(char *text, const char *from, const char *to)
{
    if (!text) return NULL;
    const size_t nf = strlen(from), nt = strlen(to);
    size_t count = 0;
    for (const char *p = text; (p = strstr(p, from)) != NULL; p += nf) ++count;
    if (count == 0) { free(text); return NULL; }
    char *out = (char *)malloc(strlen(text) + count * (nt > nf ? nt - nf : 0u) + 1u);
    if (!out) { free(text); return NULL; }
    char *w = out;
    const char *p = text;
    for (const char *q; (q = strstr(p, from)) != NULL; p = q + nf) {
        memcpy(w, p, (size_t)(q - p));
        w += q - p;
        memcpy(w, to, nt);
        w += nt;
    }
    strcpy(w, p);
    free(text);
    return out;
}

/* The converged flag of every state record set to value; the input is freed */
static char *set_converged(char *text, int value)
{
    char *flipped = replace_all(text, "<AIM State Converged>\n 1\n</AIM State Converged>",
                                value ? "<AIM State Converged>\n 1\n</AIM State Converged>"
                                      : "<AIM State Converged>\n 0\n</AIM State Converged>");
    return flipped;
}

/* Add delta to the diagonal element (index, index) of the n x n matrix of numbers between open and close, the first
 * such block after `after`; the input is freed. The block is rewritten with 17 significant digits. */
static char *shift_diagonal(char *text, const char *after, const char *open, const char *close, int n, int index,
                            double delta)
{
    char *a = text ? strstr(text, after) : NULL;
    char *b = a ? strstr(a, open) : NULL;
    if (!b) { free(text); return NULL; }
    b += strlen(open);
    char *e = strstr(b, close);
    if (!e) { free(text); return NULL; }
    const size_t count = (size_t)n * (size_t)n;
    double *v = (double *)malloc(count * sizeof(double));
    if (!v) { free(text); return NULL; }
    char *cursor = b;
    for (size_t i = 0; i < count; ++i) {
        char *end = NULL;
        v[i] = strtod(cursor, &end);
        if (end == cursor || end > e) { free(v); free(text); return NULL; }
        cursor = end;
    }
    v[(size_t)index * (size_t)n + (size_t)index] += delta;
    char *block = (char *)malloc(count * 28u + 8u);
    char *out = (char *)malloc(strlen(text) + count * 28u + 8u);
    if (!block || !out) { free(v); free(block); free(out); free(text); return NULL; }
    char *w = block;
    *w++ = '\n';
    for (size_t i = 0; i < count; ++i) w += snprintf(w, 28u, " %.17e%s", v[i], (i + 1u) % 4u == 0u || i + 1u == count ? "\n" : "");
    memcpy(out, text, (size_t)(b - text));
    strcpy(out + (b - text), block);
    strcat(out, e);
    free(v);
    free(block);
    free(text);
    return out;
}

static aim_wfx_state_selector by_id(int64_t id, int32_t kind)
{
    aim_wfx_state_selector s;
    memset(&s, 0, sizeof(s));
    s.mode = AIM_WFX_SELECT_STATE_ID;
    s.density_kind = kind;
    s.state_id = id;
    s.native_root = -1;
    s.native_root_index_base = -1;
    return s;
}

static void test_vocabulary(void)
{
    static const struct { int32_t kind; const char *token; int state_rdm, no_pair; } k[] = {
        {AIM_WFX_DEFAULT_ORBITALS, "PRIMARY_ORBITALS", 0, 0},
        {AIM_WFX_CI_UNRELAXED, "CI_UNRELAXED", 1, 0},
        {AIM_WFX_ZVEC_RELAXED, "ZVEC_RELAXED", 1, 1},
        /* a coupled-cluster 1-RDM has the pair its host wrote of the same kind (test_cc_pair_density.c), not none by its kind */
        {AIM_WFX_CC_LAMBDA_UNRELAXED, "CC_LAMBDA_UNRELAXED", 1, 0},
        {AIM_WFX_EOM_CC_UNRELAXED, "EOM_CC_UNRELAXED", 1, 0},
    };
    for (size_t i = 0; i < sizeof(k) / sizeof(k[0]); ++i) {
        const char *t = aim_wfx_density_kind_token(k[i].kind);
        CHECK(t && strcmp(t, k[i].token) == 0, "token of kind %d is %s", (int)k[i].kind, k[i].token);
        CHECK(aim_wfx_density_kind_from_token(k[i].token) == k[i].kind, "kind of token %s", k[i].token);
        CHECK(aim_wfx_density_kind_is_state_rdm(k[i].kind) == k[i].state_rdm, "state RDM kind: %s", k[i].token);
        CHECK(aim_wfx_density_kind_has_no_pair_density(k[i].kind) == k[i].no_pair, "no pair density: %s", k[i].token);
        CHECK(aim_wfx_density_kind_is_coupled_cluster(k[i].kind) ==
              (k[i].kind == AIM_WFX_CC_LAMBDA_UNRELAXED || k[i].kind == AIM_WFX_EOM_CC_UNRELAXED),
              "coupled-cluster kind: %s", k[i].token);
    }
    CHECK(aim_wfx_density_kind_from_token("SCF") == AIM_WFX_DEFAULT_ORBITALS &&
          aim_wfx_density_kind_from_token("DHF") == AIM_WFX_DEFAULT_ORBITALS,
          "SCF and DHF name the primary orbitals");
    CHECK(aim_wfx_density_kind_from_token("CC_UNRELAXED") < 0 && aim_wfx_density_kind_from_token("cc_lambda_unrelaxed") < 0 &&
          aim_wfx_density_kind_from_token("CCSD_LAMBDA_UNRELAXED") < 0 && aim_wfx_density_kind_from_token("") < 0 &&
          aim_wfx_density_kind_from_token(NULL) < 0, "text outside the vocabulary is no kind (case-sensitive, exact)");
    CHECK(aim_wfx_density_kind_token(5) == NULL && aim_wfx_density_kind_token(-1) == NULL &&
          aim_wfx_density_kind_is_state_rdm(5) == 0 && aim_wfx_density_kind_has_no_pair_density(-1) == 0 &&
          aim_wfx_density_kind_is_coupled_cluster(5) == 0 && aim_wfx_density_kind_is_coupled_cluster(-1) == 0,
          "a value outside the enumeration is no kind");
}

/* Identity of the selected state of a loaded scalar handle */
static void expect_scalar_state(const aim_wfn *w, int32_t ordinal, int32_t kind, int converged, const char *what)
{
    int32_t state = 0, got_kind = -1;
    CHECK(aim_wfn_get_wfx_state(w, &state, &got_kind) == AIM_OK && state == ordinal && got_kind == kind,
          "%s: the 1-RDM source is block %d of kind %d (got %d, %d)", what, (int)ordinal, (int)kind, (int)state,
          (int)got_kind);
    aim_wfx_state_identity id;
    CHECK(aim_wfn_get_wfx_state_identity(w, &id) == AIM_OK && id.identity_record_present && id.selected && id.solved &&
          id.density_kind == kind && id.converged == converged,
          "%s: the identity says selected, solved, kind %d, converged %d", what, (int)kind, converged);
}

static void test_scalar(void)
{
    int32_t st = 0;
    /* by identity */
    aim_wfx_state_selector sel = by_id(0, AIM_WFX_CC_LAMBDA_UNRELAXED);
    aim_wfn *w = aim_wfn_load_wfx_state_identity(RHF_CCSD, &sel, &st);
    CHECK(w != NULL && st == AIM_OK, "the scalar loader selects a CC_LAMBDA_UNRELAXED state by identity (status %d)", (int)st);
    if (w) {
        expect_scalar_state(w, 1, AIM_WFX_CC_LAMBDA_UNRELAXED, 1, "identity selection");
        char reason[96] = "";
        CHECK(aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 1,
              "no pair density follows from a coupled-cluster 1-RDM (reason '%s')", reason);
        int32_t tier = -1;
        CHECK(aim_wfn_xc_info(w, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_UNAVAILABLE,
              "the handle is AIM_XC_UNAVAILABLE, so BIE requests are refused");
        CHECK(fabs(aim_wfn_nelec(w) - 10.0) < 1e-9, "ten electrons (%.12g)", aim_wfn_nelec(w));
        aim_wfn_destroy(w);
    }
    sel = by_id(0, AIM_WFX_CI_UNRELAXED);
    w = aim_wfn_load_wfx_state_identity(RHF_CCSD, &sel, &st);
    CHECK(w == NULL && st == AIM_ERR_UNSUPPORTED, "the CI_UNRELAXED kind finds no block in a coupled-cluster file (status %d)", (int)st);
    aim_wfn_destroy(w);
    sel = by_id(0, AIM_WFX_EOM_CC_UNRELAXED);
    w = aim_wfn_load_wfx_state_identity(RHF_CCSD, &sel, &st);
    CHECK(w == NULL && st == AIM_ERR_UNSUPPORTED, "EOM_CC_UNRELAXED does not select a ground state (status %d)", (int)st);
    aim_wfn_destroy(w);

    /* by ordinal and by the ordinary loader, which follows the catalog */
    w = aim_wfn_load_wfx_state(RHF_CCSD, 1, AIM_WFX_CC_LAMBDA_UNRELAXED, &st);
    CHECK(w != NULL && st == AIM_OK, "the ordinal loader selects block 1 of kind CC_LAMBDA_UNRELAXED (status %d)", (int)st);
    if (w) {
        expect_scalar_state(w, 1, AIM_WFX_CC_LAMBDA_UNRELAXED, 1, "ordinal selection");
        aim_wfn_destroy(w);
    }
    w = aim_wfn_load_wfx_state(RHF_CCSD, 1, AIM_WFX_CI_UNRELAXED, &st);
    CHECK(w == NULL && st == AIM_ERR_UNSUPPORTED, "block 1 is not a CI_UNRELAXED block (status %d)", (int)st);
    aim_wfn_destroy(w);
    w = aim_wfn_load_wfx_state(RHF_CCSD, 1, 7, &st);
    CHECK(w == NULL && st == AIM_ERR_ARG, "a value outside the enumeration is an argument error (status %d)", (int)st);
    aim_wfn_destroy(w);
    w = aim_wfn_load_file(RHF_CCSD, NULL, NULL, NULL, &st);
    CHECK(w != NULL && st == AIM_OK, "the ordinary loader reads the file (status %d)", (int)st);
    if (w) {
        expect_scalar_state(w, 1, AIM_WFX_CC_LAMBDA_UNRELAXED, 1, "ordinary load");
        char out[1024];
        snprintf(out, sizeof(out), "%s/test_cc_kinds_rewrite.wfx", AIM_BINARY_DIR);
        remove(out);
        CHECK(aim_wfn_write_wfx3(w, out) == AIM_OK, "the handle is written back");
        /* the writer states the source of the 1-RDM in its provenance record, with the token of the kind (the reload of
         * such a rewrite of a catalog state is a separate matter: it is refused as UNSUPPORTED for CI_UNRELAXED too) */
        char *written = read_text(out);
        CHECK(written != NULL &&
              strstr(written, "<AIM WFX 1-RDM Provenance>\n 1 CC_LAMBDA_UNRELAXED\n</AIM WFX 1-RDM Provenance>") != NULL,
              "the rewrite keeps the kind in its provenance record");
        free(written);
        if (aim_has_hdf5()) {
            char h5[1024];
            snprintf(h5, sizeof(h5), "%s/test_cc_kinds_rewrite.aimh5", AIM_BINARY_DIR);
            remove(h5);
            CHECK(aim_convert_container(RHF_CCSD, h5) == AIM_OK, "the fixture converts to AIM-H5");
            aim_wfn *from_h5 = aim_wfn_load_file(h5, NULL, NULL, NULL, &st);
            CHECK(from_h5 != NULL && st == AIM_OK, "the container loads (status %d)", (int)st);
            if (from_h5) {
                expect_scalar_state(from_h5, 1, AIM_WFX_CC_LAMBDA_UNRELAXED, 1, "AIM-H5");
                aim_wfn_destroy(from_h5);
            }
            remove(h5);
        }
        remove(out);
        aim_wfn_destroy(w);
    }

    /* the kind of the other family, and a token that names no kind */
    char path[1024];
    snprintf(path, sizeof(path), "%s/test_cc_kinds_eom_token.wfx", AIM_BINARY_DIR);
    char *text = replace_all(read_text(RHF_CCSD), "CC_LAMBDA_UNRELAXED", "EOM_CC_UNRELAXED");
    CHECK(text != NULL && write_text(path, text), "write the EOM_CC_UNRELAXED variant");
    sel = by_id(0, AIM_WFX_EOM_CC_UNRELAXED);
    w = aim_wfn_load_wfx_state_identity(path, &sel, &st);
    CHECK(w != NULL && st == AIM_OK, "a file with the EOM_CC_UNRELAXED token loads by that kind (status %d)", (int)st);
    if (w) {
        expect_scalar_state(w, 1, AIM_WFX_EOM_CC_UNRELAXED, 1, "EOM kind");
        aim_wfn_destroy(w);
    }
    free(text);
    text = replace_all(read_text(RHF_CCSD), "CC_LAMBDA_UNRELAXED", "CCSD_LAMBDA_UNRELAXED");
    CHECK(text != NULL && write_text(path, text), "write the variant with a token outside the vocabulary");
    w = aim_wfn_load_file(path, NULL, NULL, NULL, &st);
    CHECK(w == NULL && st != AIM_OK, "a token outside the vocabulary is refused, not read as another kind (status %d)", (int)st);
    aim_wfn_destroy(w);
    free(text);

    /* the host's convergence flag does not stop a load */
    text = set_converged(read_text(RHF_CCSD), 0);
    CHECK(text != NULL && write_text(path, text), "write the unconverged variant");
    w = aim_wfn_load_file(path, NULL, NULL, NULL, &st);
    CHECK(w != NULL && st == AIM_OK, "a state its host did not converge still loads (status %d)", (int)st);
    if (w) {
        expect_scalar_state(w, 1, AIM_WFX_CC_LAMBDA_UNRELAXED, 0, "unconverged");
        aim_wfn_destroy(w);
    }
    free(text);
    remove(path);
}

typedef struct spinor_view {
    int32_t n;
    double re[64], im[64];
} spinor_view;

static int read_rdm(const aim_wfx_4c_density *d, spinor_view *v)
{
    v->n = 0;
    if (aim_wfx_4c_density_get_rdm(d, &v->n, 0, NULL, NULL) != AIM_OK || v->n <= 0 || v->n > 8) return 0;
    return aim_wfx_4c_density_get_rdm(d, &v->n, 64, v->re, v->im) == AIM_OK;
}

static void expect_spinor_state(const aim_wfx_4c_density *d, int32_t kind, const char *token, int converged,
                                const char *what)
{
    aim_wfx_state_identity id;
    CHECK(aim_wfx_4c_density_get_state_identity(d, &id) == AIM_OK && id.identity_record_present && id.selected &&
          id.solved && id.density_kind == kind && id.converged == converged,
          "%s: the identity is selected, solved, kind %d, converged %d", what, (int)kind, converged);
    int32_t wfx_state = 0, root = 0, sym = 0;
    char buf[64] = "";
    double electrons = 0.0, trace = 0.0;
    CHECK(aim_wfx_4c_density_get_state(d, &wfx_state, buf, (int32_t)sizeof(buf), &root, &sym, &electrons, &trace) == AIM_OK &&
          strcmp(buf, token) == 0 && fabs(electrons - 2.0) < 1e-9 && fabs(trace - 2.0) < 1e-9,
          "%s: the source block is of kind %s, two electrons and trace two (kind '%s', %.9g, %.9g)", what, token, buf,
          electrons, trace);
}

static void test_spinor(void)
{
    int32_t st = 0;
    aim_wfx_state_selector sel = by_id(0, AIM_WFX_CC_LAMBDA_UNRELAXED);
    aim_wfx_state_identity id;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state_identity(GHF_CCSD, &sel, &id, &st);
    CHECK(d != NULL && st == AIM_OK, "the spinor loader selects a CC_LAMBDA_UNRELAXED state by identity (status %d)", (int)st);
    if (d) {
        expect_spinor_state(d, AIM_WFX_CC_LAMBDA_UNRELAXED, "CC_LAMBDA_UNRELAXED", 1, "identity selection");
        aim_wfx_4c_density_destroy(d);
    }
    sel = by_id(0, AIM_WFX_CI_UNRELAXED);
    d = aim_wfx_4c_density_load_state_identity(GHF_CCSD, &sel, &id, &st);
    CHECK(d == NULL && st == AIM_ERR_UNSUPPORTED, "the CI_UNRELAXED kind finds no spinor block (status %d)", (int)st);
    aim_wfx_4c_density_destroy(d);
    sel = by_id(0, AIM_WFX_DEFAULT_ORBITALS);
    d = aim_wfx_4c_density_load_state_identity(GHF_CCSD, &sel, &id, &st);
    CHECK(d == NULL && st == AIM_ERR_UNSUPPORTED, "the primary orbitals are not what the state binds (status %d)", (int)st);
    aim_wfx_4c_density_destroy(d);

    /* the project load follows the catalog's selected state: the spinor state binding is kept */
    d = aim_wfx_4c_density_load_project_state(GHF_CCSD, &st);
    CHECK(d != NULL && st == AIM_OK, "the project load reads the file (status %d)", (int)st);
    spinor_view as_stored;
    memset(&as_stored, 0, sizeof(as_stored));
    if (d) {
        expect_spinor_state(d, AIM_WFX_CC_LAMBDA_UNRELAXED, "CC_LAMBDA_UNRELAXED", 1, "project load");
        CHECK(read_rdm(d, &as_stored), "read the 1-RDM");
        aim_wfx_4c_density_destroy(d);
    }

    /* an unconverged state loads, and says so */
    char path[1024];
    snprintf(path, sizeof(path), "%s/test_cc_kinds_spinor.wfx", AIM_BINARY_DIR);
    char *text = set_converged(read_text(GHF_CCSD), 0);
    CHECK(text != NULL && write_text(path, text), "write the unconverged spinor variant");
    d = aim_wfx_4c_density_load_project_state(path, &st);
    CHECK(d != NULL && st == AIM_OK, "an unconverged spinor state loads (status %d)", (int)st);
    if (d) {
        expect_spinor_state(d, AIM_WFX_CC_LAMBDA_UNRELAXED, "CC_LAMBDA_UNRELAXED", 0, "unconverged");
        aim_wfx_4c_density_destroy(d);
    }
    free(text);

    /* occupations outside [0, 1]: a coupled-cluster density need not be N-representable, and aim keeps it as stored.
     * The same shift is made in the spinor block and in its generic tensor, which must agree. */
    const int n = as_stored.n;
    CHECK(n >= 2, "the spinor 1-RDM has %d rows", (int)n);
    if (n >= 2) {
        const double eps = 5.0e-2;
        text = read_text(GHF_CCSD);
        text = shift_diagonal(text, "<KRDM Block>", "<Real Part>", "</Real Part>", n, 0, eps);
        text = shift_diagonal(text, "<KRDM Block>", "<Real Part>", "</Real Part>", n, n - 1, -eps);
        text = shift_diagonal(text, "<AIM RDM Tensor Block>", "<AIM RDM Real Values>", "</AIM RDM Real Values>", n, 0, eps);
        text = shift_diagonal(text, "<AIM RDM Tensor Block>", "<AIM RDM Real Values>", "</AIM RDM Real Values>", n, n - 1, -eps);
        CHECK(text != NULL && write_text(path, text), "write the variant with occupations outside [0, 1]");
        d = aim_wfx_4c_density_load_project_state(path, &st);
        CHECK(d != NULL && st == AIM_OK, "occupations outside [0, 1] are not refused (status %d)", (int)st);
        if (d) {
            spinor_view v;
            memset(&v, 0, sizeof(v));
            CHECK(read_rdm(d, &v) && v.n == n, "read the shifted 1-RDM");
            CHECK(v.n == n && fabs(v.re[0] - (as_stored.re[0] + eps)) < 1e-12 &&
                  fabs(v.re[(size_t)(n - 1) * (size_t)n + (size_t)(n - 1)] -
                       (as_stored.re[(size_t)(n - 1) * (size_t)n + (size_t)(n - 1)] - eps)) < 1e-12,
                  "the loader returns the matrix as stored");
            double evals[8] = {0}, ure[64] = {0}, uim[64] = {0};
            CHECK(v.n == n && aim_hermitian_eig(n, v.re, v.im, evals, ure, uim) == AIM_OK && evals[0] < -1e-3 &&
                  evals[n - 1] > 1.0 + 1e-3,
                  "its natural occupations leave [0, 1] (%.6f .. %.6f) and are neither clipped nor refused", evals[0],
                  evals[n - 1]);
            aim_wfx_4c_density_destroy(d);
        }
        free(text);
    }
    remove(path);

    /* two kinds in one catalog: the ground state and the EOM roots of the same file */
    sel = by_id(0, AIM_WFX_CC_LAMBDA_UNRELAXED);
    d = aim_wfx_4c_density_load_state_identity(GHF_EOM, &sel, &id, &st);
    CHECK(d != NULL && st == AIM_OK && id.density_kind == AIM_WFX_CC_LAMBDA_UNRELAXED && !id.has_native_root,
          "state 0 of the EOM file is the ground state with its Lambda density (status %d)", (int)st);
    aim_wfx_4c_density_destroy(d);
    sel = by_id(1, AIM_WFX_EOM_CC_UNRELAXED);
    d = aim_wfx_4c_density_load_state_identity(GHF_EOM, &sel, &id, &st);
    CHECK(d != NULL && st == AIM_OK && id.density_kind == AIM_WFX_EOM_CC_UNRELAXED && id.has_native_root &&
          id.native_root == 0 && id.native_root_index_base == 0,
          "state 1 is EOM root 0 with its EOM density (status %d)", (int)st);
    double e_root0 = id.has_energy ? id.energy_hartree : NAN;
    aim_wfx_4c_density_destroy(d);
    sel = by_id(1, AIM_WFX_CC_LAMBDA_UNRELAXED);
    d = aim_wfx_4c_density_load_state_identity(GHF_EOM, &sel, &id, &st);
    CHECK(d == NULL && st == AIM_ERR_UNSUPPORTED, "the Lambda kind does not select an EOM root (status %d)", (int)st);
    aim_wfx_4c_density_destroy(d);
    memset(&sel, 0, sizeof(sel));
    sel.mode = AIM_WFX_SELECT_NATIVE_ROOT;
    sel.density_kind = AIM_WFX_EOM_CC_UNRELAXED;
    sel.state_id = -1;
    sel.native_root = 0;
    sel.native_root_index_base = 0;
    sel.symmetry = "A";
    d = aim_wfx_4c_density_load_state_identity(GHF_EOM, &sel, &id, &st);
    CHECK(d != NULL && st == AIM_OK && id.state_id == 1 && id.has_energy && fabs(id.energy_hartree - e_root0) < 1e-12,
          "root 0 is selected by its native root and symmetry (status %d)", (int)st);
    aim_wfx_4c_density_destroy(d);
}

int main(void)
{
    test_vocabulary();
    test_scalar();
    test_spinor();
    return aim_test_status(g_fail);
}
