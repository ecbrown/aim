/*
 * test_4c_native_operator.c — Native host operator of four-component sources
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * A host may solve its SCF with fewer Dirac-Coulomb integral classes than the full operator
 * (DIRAC by default drops (SS|SS) and adds LVCORR, a classical repulsion of tabulated
 * small-component atomic charges). AIM evaluates the operator the host records. The check is
 * exact: in the committed tilted Gaussian pair, every small-component coefficient is set equal
 * to its large counterpart and all are scaled by 1/sqrt(2). Then rho_S = rho_L = rho/2 and
 * gamma_S = gamma_L = gamma/2 component by component, and the Coulomb pair energy, quadratic in
 * gamma, splits exactly into (LL|LL) = (SS|SS) = E2/4 and (LL|SS) = E2/2 of the full two-electron
 * energy E2. The LVCORR channel is the pair term q_1 q_2 / R of the recorded charges.
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

static const double k_q1 = -0.3, k_q2 = 0.2;
static const double k_r2[3] = {0.055193870543573664, 0.04139540290768024, 0.04049762057862227};

/* Fixture header up to (not including) the spinor basis, then a spinor basis with S = L. */
static char *build_wfx(const char *classes, const char *model, int with_charges, int with_terms)
{
    FILE *fp = fopen(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", "rb");
    if (!fp) return NULL;
    char *src = (char *)calloc(16384, 1);
    size_t n = src ? fread(src, 1, 16383, fp) : 0;
    fclose(fp);
    if (!src || n == 0) { free(src); return NULL; }
    const char *cut = strstr(src, "<Quaternion Kramers Spinor Basis>");
    const char *ham_end = strstr(src, "</Relativistic Hamiltonian>");
    if (!cut || !ham_end) { free(src); return NULL; }
    char *out = (char *)calloc(32768, 1);
    if (!out) { free(src); return NULL; }
    size_t pos = 0;
    const double r = sqrt(k_r2[0] * k_r2[0] + k_r2[1] * k_r2[1] + k_r2[2] * k_r2[2]);
    /* Manifest before the relativistic block; the total is the state energy the test records. */
    const char *rel = strstr(src, "<Relativistic 4c and X2C Spinor Blocks>");
    memcpy(out, src, (size_t)(rel - src));
    pos = (size_t)(rel - src);
    if (with_terms == 1) {
        pos += (size_t)snprintf(out + pos, 32768 - pos,
                                "<AIM Native Energy Terms>\n STATE SCF\n IDENTITY total = test\n"
                                " total -1.0\n one_electron -2.0\n nuclear_repulsion 0.5\n two_electron 0.5\n"
                                " exchange_correlation 0.0\n</AIM Native Energy Terms>\n");
    } else if (with_terms == 2) {
        /* 40 terms, one of them with a 47-character name and a nonzero value: no cap on either (B20) */
        pos += (size_t)snprintf(out + pos, 32768 - pos,
                                "<AIM Native Energy Terms>\n STATE SCF\n IDENTITY total = test\n"
                                " total -1.0\n one_electron -2.0\n nuclear_repulsion 0.5\n two_electron 0.5\n"
                                " exchange_correlation 0.0\n");
        for (int i = 0; i < 34; ++i) pos += (size_t)snprintf(out + pos, 32768 - pos, " zero_term_%02d 0.0\n", i);
        pos += (size_t)snprintf(out + pos, 32768 - pos, " solvent_cavity_free_energy_with_a_long_name_x 1.25D-03\n"
                                "</AIM Native Energy Terms>\n");
    } else if (with_terms == 3) {
        pos += (size_t)snprintf(out + pos, 32768 - pos,
                                "<AIM Native Energy Terms>\n STATE SCF\n IDENTITY total = test\n"
                                " total -1.0\n one_electron -2.0x\n nuclear_repulsion 0.5\n"
                                "</AIM Native Energy Terms>\n");
    }
    size_t head = (size_t)(ham_end - rel) + strlen("</Relativistic Hamiltonian>\n");
    memcpy(out + pos, rel, head);
    pos += head;
    if (classes) pos += (size_t)snprintf(out + pos, 32768 - pos,
                                         "<AIM Two-Electron Integral Classes>\n %s\n</AIM Two-Electron Integral Classes>\n", classes);
    if (model) pos += (size_t)snprintf(out + pos, 32768 - pos,
                                       "<AIM Small-Small Model>\n %s\n</AIM Small-Small Model>\n", model);
    if (with_charges) {
        pos += (size_t)snprintf(out + pos, 32768 - pos,
                                "<AIM Small-Small Model Energy Hartree>\n %.17e\n</AIM Small-Small Model Energy Hartree>\n"
                                "<AIM Small Component Atomic Charges>\n %.17g %.17g\n</AIM Small Component Atomic Charges>\n",
                                k_q1 * k_q2 / r, k_q1, k_q2);
    }
    const char *after_ham = ham_end + strlen("</Relativistic Hamiltonian>\n");
    memcpy(out + pos, after_ham, (size_t)(cut - after_ham));
    pos += (size_t)(cut - after_ham);
    const double s = 1.0 / sqrt(2.0);
    const double a = 60.287512548271849 * s, b = 45.215634411203887 * s;
    pos += (size_t)snprintf(out + pos, 32768 - pos,
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n1\n</Spinor Number>\n 1 1 -0.5 1.0 1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g 0 0 0\n0 0 %.17g 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g 0 0 0\n0 0 %.17g 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n2\n</Spinor Number>\n 1 -1 -0.5 1.0 1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 %.17g 0\n%.17g 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 %.17g 0\n%.17g 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n",
        a, b, a, b, a, -b, a, -b);
    const char *krdm = strstr(cut, "<Kramers State Specific Spinor 1-RDMs>");
    if (!krdm) { free(src); free(out); return NULL; }
    size_t tail = strlen(krdm);
    memcpy(out + pos, krdm, tail + 1);
    free(src);
    return out;
}

static aim_wfx_4c_density *load_variant(const char *tag, const char *classes, const char *model,
                                        int with_charges, int with_terms)
{
    char *text = build_wfx(classes, model, with_charges, with_terms);
    if (!text) return NULL;
    char path[1024];
    snprintf(path, sizeof(path), "%s/test_4c_native_%s.wfx", AIM_BINARY_DIR, tag);
    FILE *fp = fopen(path, "wb");
    if (!fp) { free(text); return NULL; }
    fputs(text, fp);
    fclose(fp);
    free(text);
    int32_t st = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
    if (!d) fprintf(stderr, "load %s failed: %d\n", tag, (int)st);
    return d;
}

/* The text with the first occurrence of old replaced; the input is freed */
static char *replace_first(char *text, const char *old, const char *with)
{
    char *at = text ? strstr(text, old) : NULL;
    if (!at) { free(text); return NULL; }
    char *out = (char *)calloc(strlen(text) + strlen(with) + 1u, 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(at - text));
    strcat(out, with);
    strcat(out, at + strlen(old));
    free(text);
    return out;
}

/* The text with the inside of the block <tag> replaced; the input is freed */
static char *set_inner(char *text, const char *tag, const char *inner)
{
    char open[160], close[160];
    snprintf(open, sizeof(open), "<%s>", tag);
    snprintf(close, sizeof(close), "</%s>", tag);
    char *a = text ? strstr(text, open) : NULL;
    char *b = a ? strstr(a, close) : NULL;
    if (!b) { free(text); return NULL; }
    a += strlen(open);
    char *out = (char *)calloc(strlen(text) + strlen(inner) + 1u, 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(a - text));
    strcat(out, inner);
    strcat(out, b);
    free(text);
    return out;
}

/* B34: a malformed or duplicated operator record refuses the density, naming the block (it used to be skipped, and the
 * operator then read as one the host never described); a well-formed one the version does not know is not another one */
static void expect_record_refused(const char *what, char *text, const char *tag, const char *reason)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s/test_4c_native_record.wfx", AIM_BINARY_DIR);
    FILE *fp = text ? fopen(path, "wb") : NULL;
    CHECK(fp != NULL, "%s: write the variant", what);
    if (!fp) { free(text); return; }
    fputs(text, fp);
    fclose(fp);
    free(text);
    int32_t st = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
    const char *detail = aim_last_error_detail();
    CHECK(d == NULL && st == AIM_ERR_PARSE, "%s: refused (%d)", what, (int)st);
    CHECK(strstr(detail, tag) != NULL && strstr(detail, reason) != NULL, "%s: the detail names the block: '%s'", what, detail);
    aim_wfx_4c_density_destroy(d);
}

static void test_malformed_records(void)
{
    static const char classes[] = "<AIM Two-Electron Integral Classes>\n 1 1 0 0\n</AIM Two-Electron Integral Classes>\n";
    static const char model[] = "<AIM Small-Small Model>\n LVCORR_TABULATED\n</AIM Small-Small Model>\n";
    char *t;
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), " 1 1 0 0\n</AIM Two", " 1 0 2 0\n</AIM Two");
    expect_record_refused("classes 1 0 2 0", t, "AIM Two-Electron Integral Classes", "0 or 1");
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), " 1 1 0 0\n</AIM Two", " 1 0 x 0\n</AIM Two");
    expect_record_refused("classes 1 0 x 0", t, "AIM Two-Electron Integral Classes", "four flags");
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), " 1 1 0 0\n</AIM Two", " 1 1 0\n</AIM Two");
    expect_record_refused("three classes", t, "AIM Two-Electron Integral Classes", "four flags");
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), " LVCORR_TABULATED\n</AIM Small-Small Model>",
                      "\n</AIM Small-Small Model>");
    expect_record_refused("an empty model", t, "AIM Small-Small Model", "empty");
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), " LVCORR_TABULATED\n</AIM Small-Small Model>",
                      " NONE ONECAP\n</AIM Small-Small Model>");
    expect_record_refused("two model names", t, "AIM Small-Small Model", "one name");
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), " LVCORR_TABULATED\n</AIM Small-Small Model>",
                      " LVCORR_TABULATED_WITH_A_LONG_NAME_XXXXXXXX\n</AIM Small-Small Model>");
    expect_record_refused("a 43-character model", t, "AIM Small-Small Model", "31");
    t = set_inner(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), "AIM Small-Small Model Energy Hartree", "\n abc\n");
    expect_record_refused("a model energy abc", t, "AIM Small-Small Model Energy Hartree", "finite number");
    t = set_inner(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), "AIM Small-Small Model Energy Hartree", "\n -0.5 -0.25\n");
    expect_record_refused("two model energies", t, "AIM Small-Small Model Energy Hartree", "finite number");
    t = set_inner(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), "AIM Small Component Atomic Charges", "\n -0.3 abc\n");
    expect_record_refused("charges -0.3 abc", t, "AIM Small Component Atomic Charges", "2 finite numbers");
    t = set_inner(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), "AIM Small Component Atomic Charges", "\n -0.3\n");
    expect_record_refused("one charge for two nuclei", t, "AIM Small Component Atomic Charges", "2 finite numbers");
    t = set_inner(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), "AIM Small Component Atomic Charges", "\n -0.3 0.2 0.1\n");
    expect_record_refused("three charges for two nuclei", t, "AIM Small Component Atomic Charges", "2 finite numbers");
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), classes, "");
    CHECK(t != NULL, "drop the classes block");
    t = replace_first(t, "<AIM Small-Small Model>", "<AIM Two-Electron Integral Classes>\n 1 1 0 0\n</AIM Two-Electron Integral Classes>\n"
                      "<AIM Two-Electron Integral Classes>\n 1 1 1 0\n</AIM Two-Electron Integral Classes>\n<AIM Small-Small Model>");
    expect_record_refused("two integral-class blocks", t, "AIM Two-Electron Integral Classes", "twice");
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), model, "<AIM Small-Small Model>\n NONE\n</AIM Small-Small Model>\n"
                      "<AIM Small-Small Model>\n ONECAP\n</AIM Small-Small Model>\n");
    expect_record_refused("two small-small model blocks", t, "AIM Small-Small Model", "twice");
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), "</AIM Native Energy Terms>\n",
                      "</AIM Native Energy Terms>\n<AIM Native Energy Terms>\n total -1.0\n</AIM Native Energy Terms>\n");
    expect_record_refused("a second manifest", t, "AIM Native Energy Terms", "twice");
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), "</AIM Native Energy Terms>\n", "");
    expect_record_refused("a manifest never closed", t, "AIM Native Energy Terms", "never closed");

    /* a well-formed name this version does not know is not read as another model: the operator stays unknown */
    {
        char *text = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1), " LVCORR_TABULATED\n</AIM Small-Small Model>",
                                   " A_MODEL_OF_A_LATER_VERSION\n</AIM Small-Small Model>");
        char path[1024];
        snprintf(path, sizeof(path), "%s/test_4c_native_record.wfx", AIM_BINARY_DIR);
        FILE *fp = text ? fopen(path, "wb") : NULL;
        CHECK(fp != NULL, "write the variant with an unknown model name");
        if (fp) {
            fputs(text, fp);
            fclose(fp);
            int32_t st = AIM_OK;
            aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
            CHECK(d != NULL, "a well-formed model name of a later version loads (%d): %s", (int)st, aim_last_error_detail());
            double terms[4];
            CHECK(d && aim_4c_mol_ref_native_terms(NULL, d, terms) == AIM_ERR_UNSUPPORTED,
                  "and the operator stays unknown: no native terms are claimed for it");
            aim_wfx_4c_density_destroy(d);
        }
        free(text);
    }
}

static int close_rel(double a, double b, double tol)
{
    return isfinite(a) && isfinite(b) && fabs(a - b) <= tol * fmax(1.0, fabs(b));
}

int main(void)
{
    const double r = sqrt(k_r2[0] * k_r2[0] + k_r2[1] * k_r2[1] + k_r2[2] * k_r2[2]);
    const double model = k_q1 * k_q2 / r;

    aim_wfx_4c_density *full = load_variant("full", "1 1 1 0", "NONE", 0, 0);
    aim_wfx_4c_density *ll = load_variant("ll", "1 0 0 0", "NONE", 0, 0);
    aim_wfx_4c_density *lls = load_variant("lls", "1 1 0 0", "LVCORR_TABULATED", 1, 1);
    aim_wfx_4c_density *big = load_variant("big_manifest", "1 1 0 0", "LVCORR_TABULATED", 1, 2);
    aim_wfx_4c_density *gnt = load_variant("gaunt", "1 1 0 1", "NONE", 0, 0);
    aim_wfx_4c_density *mull = load_variant("mulliken", "1 1 0 0", "LVCORR_MULLIKEN", 0, 0);
    aim_wfx_4c_density *none = load_variant("absent", NULL, NULL, 0, 0);
    CHECK(full && ll && lls && big && gnt && mull && none, "variant load");
    if (g_fail) return 1;

    double tf[4], tl[4], ts[4], tg[4];
    CHECK(aim_4c_mol_ref_native_terms(NULL, full, tf) == AIM_OK, "full terms");
    CHECK(aim_4c_mol_ref_native_terms(NULL, ll, tl) == AIM_OK, "LL terms");
    CHECK(aim_4c_mol_ref_native_terms(NULL, lls, ts) == AIM_OK, "LL+LS terms");
    CHECK(aim_4c_mol_ref_native_terms(NULL, gnt, tg) == AIM_OK, "Gaunt terms");
    const double e2 = tf[2];
    CHECK(e2 > 0.0, "full two-electron energy %.17g", e2);

    /* All classes: the native operator is full Dirac-Coulomb. */
    double e_dc = NAN, e_dcg = NAN, e_nat = NAN;
    CHECK(aim_4c_mol_ref_energy(NULL, full, AIM_4C_BIE_COULOMB, &e_dc) == AIM_OK, "DC reference");
    CHECK(aim_4c_mol_ref_energy_native(NULL, full, &e_nat) == AIM_OK, "native reference (full)");
    CHECK(close_rel(e_nat, e_dc, 1e-13), "native(all classes) %.17g != DC %.17g", e_nat, e_dc);

    /* Exact class split of the S = L construction. */
    CHECK(close_rel(tl[2], 0.25 * e2, 1e-12), "(LL|LL) %.17g != E2/4 %.17g", tl[2], 0.25 * e2);
    CHECK(close_rel(ts[2], 0.75 * e2, 1e-12), "(LL|LL)+(LL|SS) %.17g != 3E2/4 %.17g", ts[2], 0.75 * e2);
    CHECK(close_rel(tl[0], tf[0], 1e-14) && close_rel(tl[1], tf[1], 1e-14), "one-electron and nuclear terms unchanged");

    /* LVCORR pair channel. */
    CHECK(close_rel(ts[3], model, 1e-14), "LVCORR %.17g != q1 q2 / R %.17g", ts[3], model);
    CHECK(tf[3] == 0.0 && tl[3] == 0.0, "no model term without LVCORR");
    CHECK(aim_4c_mol_ref_energy_native(NULL, lls, &e_nat) == AIM_OK &&
              close_rel(e_nat, ts[0] + ts[1] + ts[2] + ts[3], 1e-14), "native total is the sum of its terms");

    /* Gaunt is LS-only and rides on the retained Coulomb classes. */
    CHECK(aim_4c_mol_ref_energy(NULL, gnt, AIM_4C_BIE_GAUNT, &e_dcg) == AIM_OK, "DCG reference");
    CHECK(close_rel(tg[2], 0.75 * e2 + (e_dcg - e_dc), 1e-11), "DCG native %.17g != 3E2/4 + Gaunt %.17g",
          tg[2], 0.75 * e2 + (e_dcg - e_dc));

    /* Unknown or unreproducible host models are refused, never replaced by full DC. */
    CHECK(aim_4c_mol_ref_energy_native(NULL, mull, &e_nat) == AIM_ERR_UNSUPPORTED && isnan(e_nat),
          "Mulliken LVCORR must be unsupported");
    CHECK(aim_4c_mol_ref_energy_native(NULL, none, &e_nat) == AIM_ERR_UNSUPPORTED && isnan(e_nat),
          "absent operator record must be unsupported");

    /* Regional partition of the native operator on the BK basins. */
    aim_4c_atom_bie atoms[66];
    aim_4c_bie_report rep;
    memset(atoms, 0, sizeof(atoms));
    memset(&rep, 0, sizeof(rep));
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    int32_t rc = aim_wfx_4c_bie(ctx, lls, NULL, 66, atoms, NULL, &rep);
    CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "regional BIE rc=%d", (int)rc);
    CHECK(rep.native_status == 1, "native status %d (%s)", (int)rep.native_status, rep.native_reason);
    CHECK(strcmp(rep.native_operator, "4C-DC[LL+LS]+LVCORR_TABULATED") == 0, "label %s", rep.native_operator);
    CHECK(close_rel(rep.sum_V_ss_model, model, 1e-14), "regional model channel %.17g", rep.sum_V_ss_model);
    CHECK(close_rel(rep.ref_E_native, ts[0] + ts[1] + ts[2] + ts[3], 1e-9), "report molecular native %.17g",
          rep.ref_E_native);
    CHECK(isfinite(rep.closure_residual_E_native) && fabs(rep.closure_residual_E_native) < 1e-3,
          "regional closure %.3e", rep.closure_residual_E_native);
    double half_sum = 0.0;
    for (int32_t a = 0; a < 2; ++a) half_sum += atoms[a].V_ss_model_half;
    CHECK(close_rel(half_sum, model, 1e-14), "per-atom model halves %.17g", half_sum);
    CHECK(rep.native_state_matches == 0, "manifest total -1.0 does not describe this state");

    /* A manifest of 40 terms with a 47-character name is kept whole: the long nonzero term is named as one the audit
     * does not evaluate, where a cap of 32 terms and 31 characters dropped the whole manifest without a word (B20) */
    aim_4c_bie_report rep_big;
    memset(&rep_big, 0, sizeof(rep_big));
    rc = aim_wfx_4c_bie(ctx, big, NULL, 66, atoms, NULL, &rep_big);
    CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "regional BIE rc=%d with the 40-term manifest", (int)rc);
    CHECK(rep_big.native_state_matches == 0 &&
              strstr(rep_big.native_unevaluated, "solvent_cavity_free_energy_with_a_long_name_x") != NULL,
          "the 40-term manifest was read (matches %d, unevaluated '%s')", (int)rep_big.native_state_matches,
          rep_big.native_unevaluated);
    CHECK(close_rel(rep_big.native_term_host[0], -2.0, 1e-15) && close_rel(rep_big.native_term_host[1], 0.5, 1e-15) &&
              close_rel(rep_big.native_term_host[2], 0.5, 1e-15), "its audited terms: %.17g %.17g %.17g",
          rep_big.native_term_host[0], rep_big.native_term_host[1], rep_big.native_term_host[2]);
    aim_ctx_destroy(ctx);

    /* A malformed line is refused with the line named; the old reader dropped the manifest and loaded the state */
    {
        char *bad = build_wfx("1 1 0 0", "NONE", 0, 3);
        char path[1024];
        snprintf(path, sizeof(path), "%s/test_4c_native_malformed.wfx", AIM_BINARY_DIR);
        FILE *fp = bad ? fopen(path, "wb") : NULL;
        CHECK(fp != NULL, "write the malformed manifest variant");
        if (fp) {
            fputs(bad, fp);
            fclose(fp);
            int32_t st = AIM_OK;
            aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
            CHECK(d == NULL && st == AIM_ERR_PARSE, "a malformed manifest is refused (%d)", (int)st);
            const char *detail = aim_last_error_detail();
            CHECK(strstr(detail, "native energy terms") != NULL && strstr(detail, "one_electron") != NULL &&
                      strstr(detail, "-2.0x") != NULL && strstr(detail, "line 4") != NULL,
                  "the detail names the line: '%s'", detail);
            aim_wfx_4c_density_destroy(d);
        }
        free(bad);
    }

    test_malformed_records();

    aim_wfx_4c_density_destroy(full);
    aim_wfx_4c_density_destroy(ll);
    aim_wfx_4c_density_destroy(lls);
    aim_wfx_4c_density_destroy(big);
    aim_wfx_4c_density_destroy(gnt);
    aim_wfx_4c_density_destroy(mull);
    aim_wfx_4c_density_destroy(none);
    if (!g_fail) printf("PASS: 4c native operator class split, LVCORR channel and refusals\n");
    return g_fail;
}
