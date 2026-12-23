/*
 * test_cc_pair_density.c -- the pair density of a coupled-cluster state (CONVENTIONS.md 4.9, 4.4)
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * A coupled-cluster 1-RDM has a pair density when its host wrote one of the same kind for the same state, and none
 * otherwise. The unrelaxed Lagrangian density is not Hermitian, and in general neither N-representable nor positive; the
 * host writes its Hermitian part, which has the symmetries of an expectation value and gives the coupled-cluster energy
 * as an expectation value, and archives the raw density next to it (kind <KIND>_RAW), which aim never uses for a result.
 * The fixtures are ChronusQ exports of its coupled-cluster module (tests/data/cc_*_pair.wfx):
 *   - cc_rhf_h2o_sto3g_ccsd_pair.wfx: RHF-CCSD water (spin-summed spatial pair, scalar loader);
 *   - cc_ghf_h2o_sto3g_ccsd_pair.wfx: the same from a generalized reference (spinor pair and the declared spin-free image
 *     the scalar loader reads: <AIM Spin-Free Image>);
 *   - cc_rhf_h2_631g_ccsd_pair.wfx, cc_ghf_h2_631g_ccsd_pair.wfx: H2 6-31G, two electrons, where CCSD is exact;
 *   - cc_rhf_h2_631g_eomccsd_pair.wfx, cc_ghf_h2_631g_eomccsd_pair.wfx: the first singlet excited state of H2 6-31G of
 *     EOM-CCSD (EOM_CC_UNRELAXED), exact for two electrons as well.
 * The test checks, with the public API only, that
 *   1. each fixture loads on the scalar route with its pair, in the exact-2-RDM tier, and that the energy aim evaluates from
 *      the state's 1-RDM and pair with its own integrals (aim_recompute_total_energy) is the coupled-cluster energy the host
 *      wrote, to 1e-9 hartree, for the RHF and the generalized reference, the ground state and an EOM root;
 *   2. the archive says what the host dropped: the stored block is exactly the Hermitian part of the raw one, the raw
 *      trace is N(N-1), the anti-Hermitian part of the water densities is recorded (1e-4 to 1e-2) and that of the exact
 *      two-electron states is zero to solver precision;
 *   3. the pair is never inferred: a file that declares the pair unavailable, one without the legacy block, one without
 *      the declaration of the spin-free image, and a state whose host refused the pair for size have none, and the refusal
 *      code of the host is reported;
 *   4. a malformed declaration of the spin-free image is refused;
 *   5. the entry points refuse what they cannot answer.
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
#  include <process.h>
#  define getpid _getpid
#else
#  include <unistd.h>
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
#define RHF_WATER DATA "cc_rhf_h2o_sto3g_ccsd_pair.wfx"
#define GHF_WATER DATA "cc_ghf_h2o_sto3g_ccsd_pair.wfx"
#define RHF_H2 DATA "cc_rhf_h2_631g_ccsd_pair.wfx"
#define GHF_H2 DATA "cc_ghf_h2_631g_ccsd_pair.wfx"
#define RHF_H2_EOM DATA "cc_rhf_h2_631g_eomccsd_pair.wfx"
#define GHF_H2_EOM DATA "cc_ghf_h2_631g_eomccsd_pair.wfx"
#define OLD_RHF_WATER DATA "cc_rhf_h2o_sto3g_ccsd.wfx"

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

/* The text with `n` bytes at `at` replaced by `to`; the input is freed. */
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

/* The text with the first `from` replaced by `to`; the input is freed. NULL when `from` does not occur. */
static char *replace_first(char *text, const char *from, const char *to)
{
    char *at = text ? strstr(text, from) : NULL;
    if (!at) { free(text); return NULL; }
    return splice(text, at, strlen(from), to);
}

/* The text without the nth (zero-based) block open ... close, and the line end that follows it; the input is freed. */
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

/* The inner text of the nth (zero-based) block open ... close replaced by `inner` (a leading and a trailing line end kept) */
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

static aim_wfn *load_text(const char *tag, const char *text, int32_t *status)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s/cc_pair_%d_%s.wfx", AIM_BINARY_DIR, (int)getpid(), tag);
    if (!text || !write_text(path, text)) { *status = AIM_ERR_IO; return NULL; }
    aim_wfn *w = aim_wfn_load_file(path, NULL, NULL, NULL, status);
    remove(path);
    return w;
}

/* ---- 1 and 2: each fixture, its energy and its record */
struct fixture {
    const char *path;
    int32_t kind;
    double nelec;
    int spin_summed;      /* the archive of the pair: spatial (1) or spinor (0) */
    uint64_t n_orbitals;
    double ah_min, ah_max; /* bounds of the anti-Hermitian maximum of the raw record */
    int32_t native_root;  /* -1 for a ground state */
};

static void check_fixture(const struct fixture *f)
{
    int32_t st = 0;
    aim_wfn *w = aim_wfn_load_file(f->path, NULL, NULL, NULL, &st);
    CHECK(w != NULL && st == AIM_OK, "%s loads (status %d, %s)", f->path, (int)st, aim_last_error_detail());
    if (!w) return;
    char reason[96] = "";
    CHECK(aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 0, "%s: the host's pair density is available (reason '%s')",
          f->path, reason);
    int32_t tier = -1;
    CHECK(aim_wfn_xc_info(w, &tier, NULL, NULL) == AIM_OK && tier == AIM_XC_EXACT_2RDM, "%s: the exact 2-RDM tier (got %d)", f->path,
          (int)tier);
    CHECK(fabs(aim_wfn_nelec(w) - f->nelec) < 1e-9, "%s: %g electrons (%.12g)", f->path, f->nelec, aim_wfn_nelec(w));
    aim_wfx_state_identity id;
    CHECK(aim_wfn_get_wfx_state_identity(w, &id) == AIM_OK && id.identity_record_present && id.selected && id.solved &&
          id.converged && id.density_kind == f->kind && id.has_energy, "%s: the identity is the selected, converged state of kind %d",
          f->path, (int)f->kind);
    CHECK(f->native_root < 0 ? !id.has_native_root : (id.has_native_root && id.native_root == f->native_root),
          "%s: the native root is %d", f->path, (int)f->native_root);

    /* 1: the energy of the state's 1-RDM and pair with aim's own integrals is the energy the host wrote */
    aim_energy_breakdown e;
    const int32_t rc = aim_recompute_total_energy(NULL, w, NULL, &e);
    CHECK(rc == AIM_OK, "%s: aim evaluates the energy of the pair (status %d)", f->path, (int)rc);
    if (rc == AIM_OK && id.has_energy)
        CHECK(fabs(e.e_total - id.energy_hartree) < 1e-9, "%s: E(1-RDM, pair) = %.12f, the host's %.12f (difference %.2e)", f->path,
              e.e_total, id.energy_hartree, e.e_total - id.energy_hartree);

    /* 2: what the host dropped */
    aim_cc_pair_report r;
    CHECK(aim_wfn_cc_pair_report(w, &r) == AIM_OK && r.density_kind == f->kind && r.has_stored_record && r.has_raw_record &&
          r.spin_summed == f->spin_summed && r.n_orbitals == f->n_orbitals,
          "%s: the archive has the stored and the raw pair of kind %d (%s, %llu orbitals)", f->path, (int)f->kind,
          f->spin_summed ? "spin summed" : "spinors", (unsigned long long)f->n_orbitals);
    CHECK(r.hermitian_residual >= 0.0 && r.hermitian_residual < 1e-12,
          "%s: the stored block is the Hermitian part of the raw one (residual %.2e)", f->path, r.hermitian_residual);
    CHECK(fabs(r.raw_trace_real - f->nelec * (f->nelec - 1.0)) < 1e-8, "%s: the raw trace is N(N-1) (%.12g)", f->path, r.raw_trace_real);
    CHECK(r.antihermitian_max >= f->ah_min && r.antihermitian_max <= f->ah_max && r.antihermitian_fro >= r.antihermitian_max,
          "%s: the anti-Hermitian part of the raw density is recorded: max %.3e (expected within [%.1e, %.1e]), Frobenius %.3e",
          f->path, r.antihermitian_max, f->ah_min, f->ah_max, r.antihermitian_fro);
    aim_wfn_destroy(w);

    /* the same report from the file path, on any route */
    aim_cc_pair_report p;
    CHECK(aim_cc_pair_report_load(f->path, &p) == AIM_OK && p.has_stored_record && p.has_raw_record &&
          p.antihermitian_max == r.antihermitian_max && p.hermitian_residual == r.hermitian_residual,
          "%s: the report of the file is the report of the handle", f->path);
}

static void test_fixtures(void)
{
    static const struct fixture f[] = {
        /* water: a correlated, non-Hermitian density */
        {RHF_WATER, AIM_WFX_CC_LAMBDA_UNRELAXED, 10.0, 1, 7u, 1e-4, 1e-2, -1},
        {GHF_WATER, AIM_WFX_CC_LAMBDA_UNRELAXED, 10.0, 0, 14u, 1e-4, 1e-2, -1},
        /* two electrons: CCSD and EOM-CCSD are exact, the Lagrangian density is Hermitian to the solver's precision */
        {RHF_H2, AIM_WFX_CC_LAMBDA_UNRELAXED, 2.0, 1, 4u, 0.0, 1e-9, -1},
        {GHF_H2, AIM_WFX_CC_LAMBDA_UNRELAXED, 2.0, 0, 8u, 0.0, 1e-9, -1},
        {RHF_H2_EOM, AIM_WFX_EOM_CC_UNRELAXED, 2.0, 1, 4u, 0.0, 1e-9, 0},
        {GHF_H2_EOM, AIM_WFX_EOM_CC_UNRELAXED, 2.0, 0, 8u, 0.0, 1e-9, 3},
    };
    for (size_t i = 0; i < sizeof(f) / sizeof(f[0]); ++i) check_fixture(&f[i]);
}

/* ---- 3: the pair is never inferred */
static void test_never_inferred(void)
{
    int32_t st = 0;
    char reason[96] = "";
    aim_wfn *w;
    char *text;

    /* a file written before the host formed the pair: the 1-RDM alone */
    w = aim_wfn_load_file(OLD_RHF_WATER, NULL, NULL, NULL, &st);
    CHECK(w != NULL && st == AIM_OK && aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 1,
          "a coupled-cluster file without a pair has none (status %d)", (int)st);
    if (w) {
        aim_cc_pair_report r;
        CHECK(aim_wfn_cc_pair_report(w, &r) == AIM_OK && r.density_kind == AIM_WFX_CC_LAMBDA_UNRELAXED && !r.has_stored_record &&
              !r.has_raw_record, "its archive says: a coupled-cluster state, no stored pair");
        aim_wfn_destroy(w);
    }

    /* the host declares the pair unavailable: the declaration wins over the blocks */
    text = replace_first(read_text(RHF_H2), "<End of WFX File>",
                         "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n<End of WFX File>");
    CHECK(text != NULL, "declare the pair unavailable");
    w = load_text("declared", text, &st);
    CHECK(w != NULL && st == AIM_OK && aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 1,
          "a declared-unavailable pair is not used (status %d)", (int)st);
    aim_wfn_destroy(w);
    free(text);

    /* no legacy active block: an archived record alone is not what the loader partitions, and no determinant exchange is
     * substituted for a correlated state */
    text = cut_block(read_text(RHF_H2), "<Active 2-RDMs>", "</Active 2-RDMs>", 0);
    CHECK(text != NULL, "cut the active 2-RDM block");
    w = load_text("nolegacy", text, &st);
    CHECK(w != NULL && st == AIM_OK && aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 1,
          "a coupled-cluster state without the pair block has no pair, and no exchange is substituted (status %d)", (int)st);
    aim_wfn_destroy(w);
    free(text);

    /* a spinor file without the declaration of the spin-free image has its pair in the spinor blocks only */
    text = cut_block(read_text(GHF_H2), "<AIM Spin-Free Image>", "</AIM Spin-Free Image>", 0);
    CHECK(text != NULL, "cut the declaration of the spin-free image");
    w = load_text("noimage", text, &st);
    CHECK(w != NULL && st == AIM_OK && aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 1,
          "the scalar sections of a spinor file are not read as a pair without the declaration (status %d)", (int)st);
    aim_wfn_destroy(w);
    free(text);

    /* a host that refused the pair for its size: no block, no archive record, the reason in the rank-two coverage */
    text = read_text(RHF_H2);
    text = text ? cut_block(text, "<Active 2-RDMs>", "</Active 2-RDMs>", 0) : NULL;
    text = text ? cut_block(text, "<AIM RDM Tensor Block>", "</AIM RDM Tensor Block>", 2) : NULL;
    text = text ? cut_block(text, "<AIM RDM Tensor Block>", "</AIM RDM Tensor Block>", 1) : NULL;
    text = text ? cut_block(text, "<AIM RDM Block Link>", "</AIM RDM Block Link>", 1) : NULL;
    text = text ? set_block_text(text, "<AIM RDM Coverage Status>", "</AIM RDM Coverage Status>", 1, "UNAVAILABLE") : NULL;
    text = text ? set_block_text(text, "<AIM RDM Coverage Reason>", "</AIM RDM Coverage Reason>", 1,
                                 "cc_pair_density_too_large: the dense pair density does not fit the memory budget") : NULL;
    text = text ? replace_first(text, "<End of WFX File>",
                                "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n<End of WFX File>") : NULL;
    CHECK(text != NULL, "build the refused-for-size variant");
    w = load_text("toolarge", text, &st);
    CHECK(w != NULL && st == AIM_OK && aim_wfn_pair_density_unavailable(w, reason, sizeof(reason)) == 1,
          "a refused pair is unavailable (status %d)", (int)st);
    if (w) {
        aim_cc_pair_report r;
        CHECK(aim_wfn_cc_pair_report(w, &r) == AIM_OK && r.density_kind == AIM_WFX_CC_LAMBDA_UNRELAXED && !r.has_stored_record &&
              strcmp(r.coverage_status, "UNAVAILABLE") == 0 && strcmp(r.coverage_code, "cc_pair_density_too_large") == 0,
              "the host's code is reported: status '%s', code '%s'", r.coverage_status, r.coverage_code);
        aim_wfn_destroy(w);
    }
    char path[1024];
    snprintf(path, sizeof(path), "%s/cc_pair_%d_toolarge_report.wfx", AIM_BINARY_DIR, (int)getpid());
    if (text && write_text(path, text)) {
        aim_cc_pair_report r;
        CHECK(aim_cc_pair_report_load(path, &r) == AIM_OK && strcmp(r.coverage_code, "cc_pair_density_too_large") == 0,
              "the same code is read from the file by path");
        remove(path);
    }
    /* any other code the host opens its reason with, and a reason that has none (the text is not made one) */
    text = replace_first(text, "cc_pair_density_too_large: the dense pair density does not fit the memory budget",
                         "eom_cc_pair_density_unsupported: ChronusQ forms the pair of EOM-CCSD excitation roots only");
    if (text && write_text(path, text)) {
        aim_cc_pair_report r;
        CHECK(aim_cc_pair_report_load(path, &r) == AIM_OK && strcmp(r.coverage_code, "eom_cc_pair_density_unsupported") == 0,
              "the code of an unsupported EOM variant is read as it is written");
    }
    text = replace_first(text, "eom_cc_pair_density_unsupported: ChronusQ forms the pair of EOM-CCSD excitation roots only",
                         "the host did not form it");
    if (text && write_text(path, text)) {
        aim_cc_pair_report r;
        CHECK(aim_cc_pair_report_load(path, &r) == AIM_OK && r.coverage_code[0] == '\0' &&
              strcmp(r.coverage_status, "UNAVAILABLE") == 0, "a reason without a code has none: '%s'", r.coverage_code);
    }
    remove(path);
    free(text);
}

/* ---- 4: the declaration of the spin-free image */
static void test_image_declaration(void)
{
    static const struct { const char *to; const char *what; } bad[] = {
        {"<AIM Spin-Free Image>\n NOT_A_KIND 1\n</AIM Spin-Free Image>", "a kind outside the vocabulary"},
        {"<AIM Spin-Free Image>\n CC_LAMBDA_UNRELAXED 0\n</AIM Spin-Free Image>", "ordinal 0"},
        {"<AIM Spin-Free Image>\n CC_LAMBDA_UNRELAXED 1 1\n</AIM Spin-Free Image>", "a third token"},
        {"<AIM Spin-Free Image>\n CC_LAMBDA_UNRELAXED\n</AIM Spin-Free Image>", "a missing ordinal"},
        {"<AIM Spin-Free Image>\n CC_LAMBDA_UNRELAXED 1\n</AIM Spin-Free Image>\n<AIM Spin-Free Image>\n"
         " CC_LAMBDA_UNRELAXED 1\n</AIM Spin-Free Image>", "a declaration twice"},
    };
    for (size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); ++i) {
        char *text = read_text(GHF_H2);
        text = text ? replace_first(text, "<AIM Spin-Free Image>\n CC_LAMBDA_UNRELAXED 1\n</AIM Spin-Free Image>", bad[i].to) : NULL;
        CHECK(text != NULL, "the fixture declares its image in the expected form");
        int32_t st = 0;
        aim_wfn *w = load_text("badimage", text, &st);
        CHECK(w == NULL && st == AIM_ERR_PARSE, "%s is refused (status %d)", bad[i].what, (int)st);
        aim_wfn_destroy(w);
        free(text);
    }
}

/* ---- 5: the entry points refuse what they cannot answer */
static void test_entry_points(void)
{
    aim_cc_pair_report r;
    CHECK(aim_wfn_cc_pair_report(NULL, &r) == AIM_ERR_ARG && aim_cc_pair_report_load(NULL, &r) == AIM_ERR_ARG &&
          aim_cc_pair_report_load(RHF_H2, NULL) == AIM_ERR_ARG && aim_rdm_archive_cc_pair_report(NULL, &r) == AIM_ERR_ARG,
          "a missing argument is an argument error");
    CHECK(aim_cc_pair_report_load(DATA "ks_rb3lyp_h2o_sto3g.wfx", &r) != AIM_OK && r.density_kind == -1,
          "a file without a coupled-cluster state has no report");
}

int main(void)
{
    test_fixtures();
    test_never_inferred();
    test_image_declaration();
    test_entry_points();
    if (g_fail == 0) printf("cc_pair_density: ok\n");
    return g_fail;
}
