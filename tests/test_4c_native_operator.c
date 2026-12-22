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

static const char k_fixture[] = AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx";
static const double k_q1 = -0.3, k_q2 = 0.2;
static const double k_r2[3] = {0.055193870543573664, 0.04139540290768024, 0.04049762057862227};

/* Fixture header up to (not including) the spinor basis, then a spinor basis with S = L. */
static char *build_wfx_with_hamiltonian(const char *classes, const char *model, int with_charges, int with_terms,
                                        const char *hamiltonian)
{
    FILE *fp = fopen(k_fixture, "rb");
    if (!fp) return NULL;
    char *src = (char *)calloc(16384, 1);
    size_t n = src ? fread(src, 1, 16383, fp) : 0;
    fclose(fp);
    if (!src || n == 0) { free(src); return NULL; }
    const char *cut = strstr(src, "<Quaternion Kramers Spinor Basis>");
    const char *ham_open = strstr(src, "<Relativistic Hamiltonian>");
    const char *ham_end = strstr(src, "</Relativistic Hamiltonian>");
    if (!cut || !ham_open || !ham_end) { free(src); return NULL; }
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
    const char *after_ham = ham_end + strlen("</Relativistic Hamiltonian>\n");
    if (hamiltonian) {
        const char *ham_body = strchr(ham_open, '>');
        if (!ham_body || ham_body >= ham_end) { free(src); free(out); return NULL; }
        ++ham_body;
        const size_t prefix = (size_t)(ham_body - rel);
        memcpy(out + pos, rel, prefix);
        pos += prefix;
        pos += (size_t)snprintf(out + pos, 32768 - pos, "\n %s\n</Relativistic Hamiltonian>\n", hamiltonian);
    } else {
        size_t head = (size_t)(after_ham - rel);
        memcpy(out + pos, rel, head);
        pos += head;
    }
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

static char *build_wfx(const char *classes, const char *model, int with_charges, int with_terms)
{
    return build_wfx_with_hamiltonian(classes, model, with_charges, with_terms, NULL);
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

static aim_wfx_4c_density *load_variant_with_hamiltonian(const char *tag, const char *classes, const char *model,
                                                         int with_charges, int with_terms, const char *hamiltonian)
{
    char *text = build_wfx_with_hamiltonian(classes, model, with_charges, with_terms, hamiltonian);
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

static aim_wfx_4c_density *load_text_identity_variant(const char *tag, char *text,
                                                       const aim_wfx_state_selector *selector)
{
    if (!text || !selector) { free(text); return NULL; }
    char path[1024];
    snprintf(path, sizeof(path), "%s/test_4c_native_%s.wfx", AIM_BINARY_DIR, tag);
    FILE *fp = fopen(path, "wb");
    if (!fp) { free(text); return NULL; }
    fputs(text, fp);
    fclose(fp);
    free(text);
    int32_t st = AIM_OK;
    aim_wfx_state_identity identity;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state_identity(path, selector, &identity, &st);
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

static char *remove_first_block(char *text, const char *tag)
{
    char open[160], close[160];
    snprintf(open, sizeof(open), "<%s>", tag);
    snprintf(close, sizeof(close), "</%s>", tag);
    char *begin = text ? strstr(text, open) : NULL;
    char *end = begin ? strstr(begin + strlen(open), close) : NULL;
    if (!end) { free(text); return NULL; }
    end += strlen(close);
    size_t prefix = (size_t)(begin - text), suffix = strlen(end);
    char *out = (char *)malloc(prefix + suffix + 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, prefix);
    memcpy(out + prefix, end, suffix + 1u);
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
    t = replace_first(build_wfx("1 1 0 0", "LVCORR_TABULATED", 1, 1),
                      "<Relativistic 4c and X2C Spinor Blocks>",
                      "<AIM Native 4C Operator Metadata>\nVERSION 1\n</AIM Native 4C Operator Metadata>\n"
                      "<Relativistic 4c and X2C Spinor Blocks>");
    expect_record_refused("an incomplete native DCB record", t, "AIM Native 4C Operator Metadata", "required field");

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

static void test_chronusq_dcb_state(double one_electron, double nuclear_repulsion,
                                    double two_electron, double total, double c_au, const char *dcb_label)
{
    char prefix[8192];
    int prefix_len = snprintf(prefix, sizeof(prefix),
        "<AIM Native Energy Terms>\n STATE SCF\n IDENTITY ChronusQ primary state\n"
        " total %.17g\n one_electron %.17g\n nuclear_repulsion %.17g\n two_electron %.17g\n"
        "</AIM Native Energy Terms>\n"
        "<AIM RDM State Catalog>\n<AIM State Identity Record>\n"
        "<AIM State ID>\n0\n</AIM State ID>\n<AIM Has Native Root>\n0\n</AIM Has Native Root>\n"
        "<AIM State Symmetry>\nUNKNOWN\n</AIM State Symmetry>\n"
        "<AIM State Spin Sector>\nfour_component_spinor\n</AIM State Spin Sector>\n"
        "<AIM Has State Multiplicity>\n0\n</AIM Has State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n0\n</AIM Has State Spin Projection>\n"
        "<AIM Has State Energy>\n1\n</AIM Has State Energy>\n"
        "<AIM State Energy Hartree>\n%.17g\n</AIM State Energy Hartree>\n"
        "<AIM Has Ensemble ID>\n0\n</AIM Has Ensemble ID>\n"
        "<AIM Has Ensemble Member>\n0\n</AIM Has Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n0\n</AIM Has Ensemble Weight>\n"
        "<AIM State Solved>\n1\n</AIM State Solved>\n<AIM State Converged>\n1\n</AIM State Converged>\n"
        "<AIM State Selected>\n1\n</AIM State Selected>\n<AIM Method>\nDHF\n</AIM Method>\n"
        "<AIM State Data Status>\nsymmetry/irrep unresolved: unavailable from ChronusQ state metadata\n</AIM State Data Status>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n0\n</AIM RDM Record ID>\n"
        "<AIM RDM Rank>\n1\n</AIM RDM Rank>\n<AIM WFX State Ordinal>\n1\n</AIM WFX State Ordinal>\n"
        "<AIM Density Kind>\nSCF\n</AIM Density Kind>\n<AIM RDM Storage>\nRDM_BLOCK\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n-1\n</AIM RDM Record ID>\n"
        "<AIM RDM Rank>\n1\n</AIM RDM Rank>\n<AIM WFX State Ordinal>\n1\n</AIM WFX State Ordinal>\n"
        "<AIM Density Kind>\nPRIMARY_ORBITALS\n</AIM Density Kind>\n"
        "<AIM RDM Storage>\nPRIMARY_ORBITALS\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
        "</AIM State Identity Record>\n</AIM RDM State Catalog>\n"
        "<AIM RDM Basis Maps>\n<AIM RDM Basis Root>\n"
        "<AIM RDM Basis ID>\nchronusq_electron_spinors\n</AIM RDM Basis ID>\n"
        "<AIM RDM Basis Function Count>\n2\n</AIM RDM Basis Function Count>\n"
        "</AIM RDM Basis Root>\n</AIM RDM Basis Maps>\n"
        "<AIM RDM Tensor Blocks>\n<AIM RDM Tensor Block>\n"
        "<AIM RDM Record ID>\n0\n</AIM RDM Record ID>\n<AIM Bra State ID>\n0\n</AIM Bra State ID>\n"
        "<AIM Ket State ID>\n0\n</AIM Ket State ID>\n<AIM RDM Rank>\n1\n</AIM RDM Rank>\n"
        "<AIM RDM Species Axis>\nelectron\n</AIM RDM Species Axis>\n"
        "<AIM RDM Basis Axis>\nchronusq_electron_spinors\n</AIM RDM Basis Axis>\n"
        "<AIM RDM Spin Component Axis>\nspinor\n</AIM RDM Spin Component Axis>\n"
        "<AIM RDM Axis Dimension>\n2\n</AIM RDM Axis Dimension>\n"
        "<AIM RDM Species Axis>\nelectron\n</AIM RDM Species Axis>\n"
        "<AIM RDM Basis Axis>\nchronusq_electron_spinors\n</AIM RDM Basis Axis>\n"
        "<AIM RDM Spin Component Axis>\nspinor\n</AIM RDM Spin Component Axis>\n"
        "<AIM RDM Axis Dimension>\n2\n</AIM RDM Axis Dimension>\n"
        "<AIM RDM Density Kind>\nSCF\n</AIM RDM Density Kind>\n"
        "<AIM RDM Normalization>\nPARTICLE_COUNTING\n</AIM RDM Normalization>\n"
        "<AIM RDM Basis Scope>\nfull_space\n</AIM RDM Basis Scope>\n"
        "<AIM RDM Representation>\nCOMPLEX\n</AIM RDM Representation>\n"
        "<AIM RDM Index Convention>\naim.rdm.normal_ordered.v1\n</AIM RDM Index Convention>\n"
        "<AIM RDM Metric Convention>\northonormal_delta\n</AIM RDM Metric Convention>\n"
        "<AIM RDM Label>\nChronusQ state-specific 1-RDM\n</AIM RDM Label>\n"
        "<AIM RDM Has Trace>\n1\n</AIM RDM Has Trace>\n<AIM RDM Trace>\n2 0\n</AIM RDM Trace>\n"
        "<AIM RDM Has Expected Trace>\n1\n</AIM RDM Has Expected Trace>\n"
        "<AIM RDM Expected Trace>\n2 0\n</AIM RDM Expected Trace>\n"
        "<AIM RDM Trace Tolerance>\n1e-8\n</AIM RDM Trace Tolerance>\n"
        "<AIM RDM Trace Verified>\n1\n</AIM RDM Trace Verified>\n"
        "<AIM RDM Real Values>\n1 0 0 1\n</AIM RDM Real Values>\n"
        "<AIM RDM Imag Values>\n0 0 0 0\n</AIM RDM Imag Values>\n"
        "</AIM RDM Tensor Block>\n</AIM RDM Tensor Blocks>\n",
        total, one_electron, nuclear_repulsion, two_electron, total);
    CHECK(prefix_len > 0 && (size_t)prefix_len < sizeof(prefix),
          "ChronusQ-shaped primary state fixture prefix fits");
    if (prefix_len <= 0 || (size_t)prefix_len >= sizeof(prefix)) return;
    const size_t remaining = sizeof(prefix) - (size_t)prefix_len;
    const int metadata_len = snprintf(prefix + prefix_len, remaining,
        "<AIM Native 4C Operator Metadata>\n"
        "VERSION 1\nOPERATOR 4C-DCB\nKERNEL AIM_4C_BREIT_INSTANTANEOUS_V1\n"
        "FREQUENCY_MODEL INSTANTANEOUS\nSIGN_CONVENTION AIM_4C_BIE_V1\nTREATMENT VARIATIONAL\n"
        "TERM_SOURCE AIM_NATIVE_ENERGY_TERMS\nWFX_STATE 1\nSTATE_ID 0\nDENSITY_KIND SCF\n"
        "MANIFEST_STATE SCF\nNATIVE_ROOT NA\nROOT_INDEX_BASE NA\nMETHOD DHF\nSYMMETRY UNKNOWN\n"
        "SPIN_SECTOR four_component_spinor\nSTATE_ENERGY_HARTREE %.17g\nC_AU %.17g\nSCALE 1.0\n"
        "GAUNT_CURRENT_SCOPE FULL_4C\nRETARDATION_CURRENT_SCOPE FULL_4C\n"
        "GAUNT_INCLUDED 1\nRETARDATION_INCLUDED 1\nOPERATOR_MATCH EXACT\nCOMPLETE 1\n"
        "</AIM Native 4C Operator Metadata>\n<Relativistic 4c and X2C Spinor Blocks>\n",
        total, c_au);
    CHECK(metadata_len > 0 && (size_t)metadata_len < remaining,
          "ChronusQ-shaped native operator metadata fits");
    if (metadata_len <= 0 || (size_t)metadata_len >= remaining) return;

    char *text = build_wfx_with_hamiltonian("1 1 0 1", "NONE", 0, 0, dcb_label);
    text = replace_first(text, "<Relativistic 4c and X2C Spinor Blocks>", prefix);
    text = replace_first(text, "1 CI_UNRELAXED 2", "1 SCF 2");
    char *wrong_symmetry_text = NULL;
    if (text) {
        wrong_symmetry_text = (char *)malloc(strlen(text) + 1u);
        if (wrong_symmetry_text) memcpy(wrong_symmetry_text, text, strlen(text) + 1u);
        wrong_symmetry_text = replace_first(wrong_symmetry_text, "SYMMETRY UNKNOWN\n", "SYMMETRY C1\n");
    }
    const aim_wfx_state_selector selector = {
        AIM_WFX_SELECT_STATE_ID, AIM_WFX_DEFAULT_ORBITALS, 0, -1, -1, NULL
    };
    aim_wfx_4c_density *dcb = load_text_identity_variant("chronusq_breit_scf", text, &selector);
    aim_wfx_4c_density *wrong_symmetry =
        load_text_identity_variant("chronusq_breit_wrong_symmetry", wrong_symmetry_text, &selector);
    aim_wfx_state_identity identity;
    CHECK(dcb && aim_wfx_4c_density_get_state_identity(dcb, &identity) == AIM_OK &&
              identity.identity_record_present && identity.selected && identity.solved && identity.converged &&
              identity.state_id == 0 && identity.wfx_state == 1 && !identity.has_native_root &&
              identity.density_kind == AIM_WFX_DEFAULT_ORBITALS && strcmp(identity.method, "DHF") == 0 &&
              strcmp(identity.symmetry, "UNKNOWN") == 0 &&
              strcmp(identity.spin_sector, "four_component_spinor") == 0,
          "ChronusQ state 0 binds its SCF RDM_BLOCK at WFX ordinal 1 with honest root and symmetry identity");
    double terms[4] = {NAN, NAN, NAN, NAN};
    CHECK(dcb && aim_4c_mol_ref_native_terms(NULL, dcb, terms) == AIM_OK &&
              close_rel(terms[2], two_electron, 1e-12) && terms[3] == 0.0,
          "ChronusQ-shaped SCF RDM_BLOCK and aggregate two_electron terms qualify the full DCB operator");
    double wrong_symmetry_terms[4] = {NAN, NAN, NAN, NAN};
    CHECK(wrong_symmetry &&
              aim_4c_mol_ref_native_terms(NULL, wrong_symmetry, wrong_symmetry_terms) == AIM_ERR_UNSUPPORTED &&
              isnan(wrong_symmetry_terms[2]),
          "metadata symmetry must match the selected SCF RDM_BLOCK identity exactly");
    aim_wfx_4c_density_destroy(dcb);
    aim_wfx_4c_density_destroy(wrong_symmetry);
}

static void test_correlated_4c_dcb_active_2rdm(double c_au, const char *dcb_label)
{
    static const char *const tags[3] = {"corr_dcb_real", "corr_dcb_phase", "corr_dcb_minus"};
    const double c0 = 0.8;
    const double c1_re[3] = {0.6, 0.6 * cos(-0.7), -0.6};
    const double c1_im[3] = {0.0, 0.6 * sin(-0.7),  0.0};
    const double ph_re[3] = {1.0, cos(0.7), 1.0};
    const double ph_im[3] = {0.0, sin(0.7), 0.0};
    double e_dc[3] = {NAN, NAN, NAN};
    double e_dcg[3] = {NAN, NAN, NAN};
    double e_dcb[3] = {NAN, NAN, NAN};
    double t_dcb[3][4];
    const double s = 1.0 / sqrt(2.0);
    const double a = 60.287512548271849 * s, b = 45.215634411203887 * s;
    const double a2 = 0.85 * a, b2 = 1.15 * b, a2s = -0.35 * a, b2s = 0.95 * b;
    const aim_wfx_state_selector sel = {
        AIM_WFX_SELECT_STATE_ID, AIM_WFX_CI_UNRELAXED, 0, -1, -1, NULL
    };

    for (int v = 0; v < 3; ++v) {
        char *text = build_wfx_with_hamiltonian("1 1 1 1", "NONE", 0, 0, dcb_label);
        CHECK(text != NULL, "build correlated DCB template %s", tags[v]);
        if (!text) continue;
        text = remove_first_block(text, "Kramers State Specific Spinor 1-RDMs");
        text = replace_first(text, "<Kramers Spinor Count>\n2\n", "<Kramers Spinor Count>\n4\n");
        text = replace_first(text, "<Kramers Pair Spinor Count>\n1\n", "<Kramers Pair Spinor Count>\n2\n");
        const char *q_open = strstr(text, "<Quaternion Kramers Spinor Basis>");
        CHECK(q_open != NULL, "correlated template spinor basis %s", tags[v]);
        if (!q_open) { free(text); continue; }
        const size_t head_len = (size_t)(q_open - text);
        char *out = (char *)calloc(65536, 1);
        CHECK(out != NULL, "alloc correlated variant %s", tags[v]);
        if (!out) { free(text); continue; }
        memcpy(out, text, head_len);
        free(text);
        size_t pos = head_len;
        const double d0 = c0 * c0;
        const double d1 = c1_re[v] * c1_re[v] + c1_im[v] * c1_im[v];
        const double g01_r = c0 * c1_re[v], g01_i = c0 * c1_im[v];
        double k2r[256] = {0.0}, k2i[256] = {0.0};
        #define K2(p,q,r,s_,vr,vi) do { \
            const size_t idx_ = (size_t)((((p)*4+(q))*4+(r))*4+(s_)); \
            k2r[idx_] = (vr); k2i[idx_] = (vi); \
        } while (0)
        K2(0,0,1,1, d0, 0.0); K2(1,1,0,0, d0, 0.0);
        K2(0,1,1,0,-d0, 0.0); K2(1,0,0,1,-d0, 0.0);
        K2(2,2,3,3, d1, 0.0); K2(3,3,2,2, d1, 0.0);
        K2(2,3,3,2,-d1, 0.0); K2(3,2,2,3,-d1, 0.0);
        K2(0,2,1,3, g01_r, g01_i); K2(1,3,0,2, g01_r, g01_i);
        K2(0,3,1,2,-g01_r,-g01_i); K2(1,2,0,3,-g01_r,-g01_i);
        K2(2,0,3,1, g01_r,-g01_i); K2(3,1,2,0, g01_r,-g01_i);
        K2(3,0,2,1,-g01_r, g01_i); K2(2,1,3,0,-g01_r, g01_i);
        #undef K2

        pos += (size_t)snprintf(out + pos, 65536 - pos,
            "<Quaternion Kramers Spinor Basis>\n"
            "<Spinor Number>\n1\n</Spinor Number>\n 1 1 -0.5 %.17g 1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g 0 0 0\n0 0 %.17g 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g 0 0 0\n0 0 %.17g 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Spinor Number>\n2\n</Spinor Number>\n 1 -1 -0.5 %.17g 1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 %.17g 0\n%.17g 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 %.17g 0\n%.17g 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Spinor Number>\n3\n</Spinor Number>\n 2 1 0.5 %.17g 1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g %.17g 0 0\n0 0 %.17g %.17g\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g %.17g 0 0\n0 0 %.17g %.17g\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Spinor Number>\n4\n</Spinor Number>\n 2 -1 0.5 %.17g 1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 %.17g 0\n%.17g 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 %.17g 0\n%.17g 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "</Quaternion Kramers Spinor Basis>\n"
            "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED 4\n<Real Part>\n"
            " %.17g 0 0 0\n 0 %.17g 0 0\n 0 0 %.17g 0\n 0 0 0 %.17g\n</Real Part>\n"
            "<Imag Part>\n 0 0 0 0\n 0 0 0 0\n 0 0 0 0\n 0 0 0 0\n</Imag Part>\n"
            "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n"
            "<Kramers State Specific Active 2-RDMs>\n 1 4 4\n<Active Spinor Map>\n 1 2 3 4\n</Active Spinor Map>\n"
            "<K2RDM Block>\n 1 CI_UNRELAXED 4\n<Real Part>\n",
            d0, a, b, a, b,
            d0, a, -b, a, -b,
            d1, a2 * ph_re[v], a2 * ph_im[v], b2 * ph_re[v], b2 * ph_im[v],
            a2s * ph_re[v], a2s * ph_im[v], b2s * ph_re[v], b2s * ph_im[v],
            d1, a2, -b2, a2s, -b2s,
            d0, d0, d1, d1);
        for (size_t k = 0; k < 256; ++k) pos += (size_t)snprintf(out + pos, 65536 - pos, " %.17g%c", k2r[k], (k % 8 == 7) ? '\n' : ' ');
        pos += (size_t)snprintf(out + pos, 65536 - pos, "</Real Part>\n<Imag Part>\n");
        for (size_t k = 0; k < 256; ++k) pos += (size_t)snprintf(out + pos, 65536 - pos, " %.17g%c", k2i[k], (k % 8 == 7) ? '\n' : ' ');
        pos += (size_t)snprintf(out + pos, 65536 - pos, "</Imag Part>\n</K2RDM Block>\n</Kramers State Specific Active 2-RDMs>\n</Relativistic 4c and X2C Spinor Blocks>\n<End of WFX File>\n");

        char raw_path[1024];
        snprintf(raw_path, sizeof(raw_path), "%s/test_4c_native_%s.wfx", AIM_BINARY_DIR, tags[v]);
        FILE *raw_fp = fopen(raw_path, "wb");
        if (raw_fp) { fputs(out, raw_fp); fclose(raw_fp); }
        free(out);
        int32_t raw_st = AIM_OK;
        aim_wfx_4c_density *d = raw_fp ? aim_wfx_4c_density_load_state(raw_path, 1, "CI_UNRELAXED", &raw_st) : NULL;
        if (!d) fprintf(stderr, "load %s failed: %d\n", tags[v], (int)raw_st);
        CHECK(d != NULL, "load correlated 4c-DCB %s", tags[v]);
        if (!d) continue;
        CHECK(aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_COULOMB, &e_dc[v]) == AIM_OK, "corr DC %s", tags[v]);
        CHECK(aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_GAUNT, &e_dcg[v]) == AIM_OK, "corr DCG %s", tags[v]);
        CHECK(aim_4c_mol_ref_energy(NULL, d, AIM_4C_BIE_BREIT, &e_dcb[v]) == AIM_OK, "corr DCB %s", tags[v]);
        aim_wfx_4c_density_destroy(d);

        /* Bind a native 4C-DCB manifest to check aim_4c_mol_ref_native_terms end-to-end. */
        double ref_n = 0.0, ref_t = 0.0, ref_vne = 0.0, ref_dip[3] = {0.0, 0.0, 0.0};
        char path[1024];
        snprintf(path, sizeof(path), "%s/test_4c_native_%s.wfx", AIM_BINARY_DIR, tags[v]);
        FILE *fp = fopen(path, "rb");
        char *buf = fp ? (char *)calloc(65536, 1) : NULL;
        const size_t nread = (fp && buf) ? fread(buf, 1, 65535, fp) : 0;
        if (fp) fclose(fp);
        CHECK(buf != NULL && nread > 0, "reread %s", tags[v]);
        if (buf && nread > 0) {
            int32_t st = AIM_OK;
            aim_wfx_4c_density *d0h = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st);
            CHECK(d0h && aim_4c_mol_ref_1e(NULL, d0h, &ref_n, &ref_t, &ref_vne, ref_dip) == AIM_OK, "corr 1e %s", tags[v]);
            aim_wfx_4c_density_destroy(d0h);
            const double e1 = ref_t + ref_vne;
            const double vnn = 1.0 / sqrt(k_r2[0] * k_r2[0] + k_r2[1] * k_r2[1] + k_r2[2] * k_r2[2]);
            const double e2 = e_dcb[v] - e1 - vnn;
            char meta[32768];
            int mpos = snprintf(meta, sizeof(meta),
                "<AIM Native Energy Terms>\n STATE CI_UNRELAXED_ROOT_0\n IDENTITY exact correlated DCB test\n"
                " total %.17g\n nuclear_repulsion %.17g\n one_electron %.17g\n two_electron %.17g\n exchange_correlation 0.0\n"
                "</AIM Native Energy Terms>\n"
                "<AIM RDM State Catalog>\n<AIM State Identity Record>\n"
                "<AIM State ID>\n0\n</AIM State ID>\n<AIM Has Native Root>\n1\n</AIM Has Native Root>\n"
                "<AIM Native Root>\n0\n</AIM Native Root>\n<AIM Native Root Index Base>\n0\n</AIM Native Root Index Base>\n"
                "<AIM Native Root Resolved>\n1\n</AIM Native Root Resolved>\n"
                "<AIM State Symmetry>\nA\n</AIM State Symmetry>\n<AIM State Spin Sector>\nKRAMERS\n</AIM State Spin Sector>\n"
                "<AIM Has State Multiplicity>\n0\n</AIM Has State Multiplicity>\n"
                "<AIM Has State Spin Projection>\n0\n</AIM Has State Spin Projection>\n"
                "<AIM Has State Energy>\n1\n</AIM Has State Energy>\n<AIM State Energy Hartree>\n%.17g\n</AIM State Energy Hartree>\n"
                "<AIM Has Ensemble ID>\n0\n</AIM Has Ensemble ID>\n<AIM Has Ensemble Member>\n0\n</AIM Has Ensemble Member>\n"
                "<AIM Has Ensemble Weight>\n0\n</AIM Has Ensemble Weight>\n"
                "<AIM State Solved>\n1\n</AIM State Solved>\n<AIM State Converged>\n1\n</AIM State Converged>\n"
                "<AIM State Selected>\n1\n</AIM State Selected>\n<AIM Method>\nCASCI\n</AIM Method>\n"
                "<AIM RDM Block Link>\n<AIM RDM Record ID>\n0\n</AIM RDM Record ID>\n"
                "<AIM RDM Rank>\n1\n</AIM RDM Rank>\n<AIM WFX State Ordinal>\n1\n</AIM WFX State Ordinal>\n"
                "<AIM Density Kind>\nCI_UNRELAXED\n</AIM Density Kind>\n"
                "<AIM RDM Storage>\nRDM_BLOCK\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
                "<AIM RDM Block Link>\n<AIM RDM Record ID>\n1\n</AIM RDM Record ID>\n"
                "<AIM RDM Rank>\n2\n</AIM RDM Rank>\n<AIM WFX State Ordinal>\n1\n</AIM WFX State Ordinal>\n"
                "<AIM Density Kind>\nCI_UNRELAXED\n</AIM Density Kind>\n"
                "<AIM RDM Storage>\nRDM_BLOCK\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
                "</AIM State Identity Record>\n</AIM RDM State Catalog>\n"
                "<AIM RDM Basis Maps>\n<AIM RDM Basis Root>\n"
                "<AIM RDM Basis ID>\ncorr_electron_spinors\n</AIM RDM Basis ID>\n"
                "<AIM RDM Basis Function Count>\n4\n</AIM RDM Basis Function Count>\n"
                "</AIM RDM Basis Root>\n</AIM RDM Basis Maps>\n"
                "<AIM RDM Tensor Blocks>\n<AIM RDM Tensor Block>\n"
                "<AIM RDM Record ID>\n0\n</AIM RDM Record ID>\n<AIM Bra State ID>\n0\n</AIM Bra State ID>\n"
                "<AIM Ket State ID>\n0\n</AIM Ket State ID>\n<AIM RDM Rank>\n1\n</AIM RDM Rank>\n"
                "<AIM RDM Species Axis>\nelectron\n</AIM RDM Species Axis>\n"
                "<AIM RDM Basis Axis>\ncorr_electron_spinors\n</AIM RDM Basis Axis>\n"
                "<AIM RDM Spin Component Axis>\nspinor\n</AIM RDM Spin Component Axis>\n"
                "<AIM RDM Axis Dimension>\n4\n</AIM RDM Axis Dimension>\n"
                "<AIM RDM Species Axis>\nelectron\n</AIM RDM Species Axis>\n"
                "<AIM RDM Basis Axis>\ncorr_electron_spinors\n</AIM RDM Basis Axis>\n"
                "<AIM RDM Spin Component Axis>\nspinor\n</AIM RDM Spin Component Axis>\n"
                "<AIM RDM Axis Dimension>\n4\n</AIM RDM Axis Dimension>\n"
                "<AIM RDM Density Kind>\nCI_UNRELAXED\n</AIM RDM Density Kind>\n"
                "<AIM RDM Normalization>\nPARTICLE_COUNTING\n</AIM RDM Normalization>\n"
                "<AIM RDM Basis Scope>\nfull_space\n</AIM RDM Basis Scope>\n"
                "<AIM RDM Representation>\nCOMPLEX\n</AIM RDM Representation>\n"
                "<AIM RDM Index Convention>\naim.rdm.normal_ordered.v1\n</AIM RDM Index Convention>\n"
                "<AIM RDM Metric Convention>\northonormal_delta\n</AIM RDM Metric Convention>\n"
                "<AIM RDM Label>\ncorrelated 4c 1-RDM\n</AIM RDM Label>\n"
                "<AIM RDM Has Trace>\n1\n</AIM RDM Has Trace>\n<AIM RDM Trace>\n2 0\n</AIM RDM Trace>\n"
                "<AIM RDM Has Expected Trace>\n1\n</AIM RDM Has Expected Trace>\n"
                "<AIM RDM Expected Trace>\n2 0\n</AIM RDM Expected Trace>\n"
                "<AIM RDM Trace Tolerance>\n1e-8\n</AIM RDM Trace Tolerance>\n"
                "<AIM RDM Trace Verified>\n1\n</AIM RDM Trace Verified>\n"
                "<AIM RDM Real Values>\n%.17g 0 0 0 0 %.17g 0 0 0 0 %.17g 0 0 0 0 %.17g\n</AIM RDM Real Values>\n"
                "<AIM RDM Imag Values>\n0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0\n</AIM RDM Imag Values>\n"
                "</AIM RDM Tensor Block>\n",
                e_dcb[v], vnn, e1, e2, e_dcb[v], d0, d0, d1, d1);
            if (mpos > 0 && (size_t)mpos < sizeof(meta))
                mpos += snprintf(meta + mpos, sizeof(meta) - (size_t)mpos,
                "<AIM RDM Tensor Block>\n"
                "<AIM RDM Record ID>\n1\n</AIM RDM Record ID>\n<AIM Bra State ID>\n0\n</AIM Bra State ID>\n"
                "<AIM Ket State ID>\n0\n</AIM Ket State ID>\n<AIM RDM Rank>\n2\n</AIM RDM Rank>\n"
                "<AIM RDM Species Axis>\nelectron\n</AIM RDM Species Axis>\n"
                "<AIM RDM Basis Axis>\ncorr_electron_spinors\n</AIM RDM Basis Axis>\n"
                "<AIM RDM Spin Component Axis>\nspinor\n</AIM RDM Spin Component Axis>\n"
                "<AIM RDM Axis Dimension>\n4\n</AIM RDM Axis Dimension>\n"
                "<AIM RDM Species Axis>\nelectron\n</AIM RDM Species Axis>\n"
                "<AIM RDM Basis Axis>\ncorr_electron_spinors\n</AIM RDM Basis Axis>\n"
                "<AIM RDM Spin Component Axis>\nspinor\n</AIM RDM Spin Component Axis>\n"
                "<AIM RDM Axis Dimension>\n4\n</AIM RDM Axis Dimension>\n"
                "<AIM RDM Species Axis>\nelectron\n</AIM RDM Species Axis>\n"
                "<AIM RDM Basis Axis>\ncorr_electron_spinors\n</AIM RDM Basis Axis>\n"
                "<AIM RDM Spin Component Axis>\nspinor\n</AIM RDM Spin Component Axis>\n"
                "<AIM RDM Axis Dimension>\n4\n</AIM RDM Axis Dimension>\n"
                "<AIM RDM Species Axis>\nelectron\n</AIM RDM Species Axis>\n"
                "<AIM RDM Basis Axis>\ncorr_electron_spinors\n</AIM RDM Basis Axis>\n"
                "<AIM RDM Spin Component Axis>\nspinor\n</AIM RDM Spin Component Axis>\n"
                "<AIM RDM Axis Dimension>\n4\n</AIM RDM Axis Dimension>\n"
                "<AIM RDM Density Kind>\nCI_UNRELAXED\n</AIM RDM Density Kind>\n"
                "<AIM RDM Normalization>\nPARTICLE_COUNTING\n</AIM RDM Normalization>\n"
                "<AIM RDM Basis Scope>\nactive_space\n</AIM RDM Basis Scope>\n"
                "<AIM RDM Representation>\nCOMPLEX\n</AIM RDM Representation>\n"
                "<AIM RDM Index Convention>\naim.rdm.normal_ordered.v1\n</AIM RDM Index Convention>\n"
                "<AIM RDM Metric Convention>\northonormal_delta\n</AIM RDM Metric Convention>\n"
                "<AIM RDM Label>\ncorrelated 4c 2-RDM\n</AIM RDM Label>\n"
                "<AIM RDM Has Trace>\n0\n</AIM RDM Has Trace>\n"
                "<AIM RDM Has Expected Trace>\n0\n</AIM RDM Has Expected Trace>\n"
                "<AIM RDM Trace Tolerance>\n1e-8\n</AIM RDM Trace Tolerance>\n"
                "<AIM RDM Trace Verified>\n0\n</AIM RDM Trace Verified>\n"
                "<AIM RDM Real Values>\n");
            for (size_t k = 0; k < 256 && mpos > 0 && (size_t)mpos < sizeof(meta); ++k) {
                const size_t p_ = (k >> 6) & 3u, r_ = (k >> 4) & 3u, q_ = (k >> 2) & 3u, s_ = k & 3u;
                const size_t leg = (((p_ * 4u + q_) * 4u + r_) * 4u + s_);
                mpos += snprintf(meta + mpos, sizeof(meta) - (size_t)mpos, " %.17g%c", k2r[leg], (k % 8 == 7) ? '\n' : ' ');
            }
            mpos += snprintf(meta + mpos, sizeof(meta) - (size_t)mpos, "</AIM RDM Real Values>\n<AIM RDM Imag Values>\n");
            for (size_t k = 0; k < 256 && mpos > 0 && (size_t)mpos < sizeof(meta); ++k) {
                const size_t p_ = (k >> 6) & 3u, r_ = (k >> 4) & 3u, q_ = (k >> 2) & 3u, s_ = k & 3u;
                const size_t leg = (((p_ * 4u + q_) * 4u + r_) * 4u + s_);
                mpos += snprintf(meta + mpos, sizeof(meta) - (size_t)mpos, " %.17g%c", k2i[leg], (k % 8 == 7) ? '\n' : ' ');
            }
            (void)snprintf(meta + mpos, sizeof(meta) - (size_t)mpos,
                "</AIM RDM Imag Values>\n</AIM RDM Tensor Block>\n</AIM RDM Tensor Blocks>\n"
                "<AIM Native 4C Operator Metadata>\n"
                "VERSION 1\nOPERATOR 4C-DCB\nKERNEL AIM_4C_BREIT_INSTANTANEOUS_V1\n"
                "FREQUENCY_MODEL INSTANTANEOUS\nSIGN_CONVENTION AIM_4C_BIE_V1\nTREATMENT VARIATIONAL\n"
                "TERM_SOURCE AIM_NATIVE_ENERGY_TERMS\nWFX_STATE 1\nSTATE_ID 0\nDENSITY_KIND CI_UNRELAXED\n"
                "MANIFEST_STATE CI_UNRELAXED_ROOT_0\nNATIVE_ROOT 0\nROOT_INDEX_BASE 0\nMETHOD CASCI\nSYMMETRY A\n"
                "SPIN_SECTOR KRAMERS\nSTATE_ENERGY_HARTREE %.17g\nC_AU %.17g\nSCALE 1\n"
                "GAUNT_CURRENT_SCOPE FULL_4C\nRETARDATION_CURRENT_SCOPE FULL_4C\n"
                "GAUNT_INCLUDED 1\nRETARDATION_INCLUDED 1\nOPERATOR_MATCH EXACT\nCOMPLETE 1\n"
                "</AIM Native 4C Operator Metadata>\n<Relativistic 4c and X2C Spinor Blocks>",
                e_dcb[v], c_au);
            char *bound = replace_first(buf, "<Relativistic 4c and X2C Spinor Blocks>", meta);
            aim_wfx_4c_density *db = load_text_identity_variant("corr_dcb_bound", bound, &sel);
            CHECK(db != NULL, "load bound correlated 4c-DCB %s", tags[v]);
            if (db) {
                CHECK(aim_4c_mol_ref_native_terms(NULL, db, t_dcb[v]) == AIM_OK &&
                          close_rel(t_dcb[v][2], e2, 1e-13) && t_dcb[v][3] == 0.0,
                      "correlated native DCB terms %s: got %.17g vs %.17g", tags[v], t_dcb[v][2], e2);
                aim_wfx_4c_density_destroy(db);
            }
        } else {
            free(buf);
        }
    }
    CHECK(close_rel(e_dc[0], e_dc[1], 1e-13) && close_rel(e_dcg[0], e_dcg[1], 1e-13) &&
              close_rel(e_dcb[0], e_dcb[1], 1e-13),
          "complex orbital/CI phase invariance (DC %.17g/%.17g, DCG %.17g/%.17g, DCB %.17g/%.17g)",
          e_dc[0], e_dc[1], e_dcg[0], e_dcg[1], e_dcb[0], e_dcb[1]);
    CHECK(fabs(e_dcb[0] - e_dcb[2]) > 1e-4,
          "off-diagonal active 2-RDM cumulant contributes materially: %.17g vs %.17g", e_dcb[0], e_dcb[2]);
}

int main(void)
{
    /* All variants retain the fixture's standalone speed-of-light declaration. */
    int32_t relativistic = 0, declared = 0;
    double c_au = NAN;
    CHECK(aim_wfx_speed_of_light(k_fixture, &relativistic, &declared, &c_au) == AIM_OK &&
              relativistic == 1 && declared == 1 && isfinite(c_au) && c_au > 0.0,
          "read the declared speed of light from the spinor fixture");
    if (g_fail) return 1;
    char dcb_label[64], dcg_label[64];
    const int dcb_len = snprintf(dcb_label, sizeof(dcb_label), "4C-DCB %.17g", c_au);
    const int dcg_len = snprintf(dcg_label, sizeof(dcg_label), "4C-DCG %.17g", c_au);
    CHECK(dcb_len > 0 && (size_t)dcb_len < sizeof(dcb_label) &&
              dcg_len > 0 && (size_t)dcg_len < sizeof(dcg_label),
          "Hamiltonian labels fit");
    if (g_fail) return 1;

    const double r = sqrt(k_r2[0] * k_r2[0] + k_r2[1] * k_r2[1] + k_r2[2] * k_r2[2]);
    const double model = k_q1 * k_q2 / r;

    aim_wfx_4c_density *full = load_variant("full", "1 1 1 0", "NONE", 0, 0);
    aim_wfx_4c_density *ll = load_variant("ll", "1 0 0 0", "NONE", 0, 0);
    aim_wfx_4c_density *lls = load_variant("lls", "1 1 0 0", "LVCORR_TABULATED", 1, 1);
    aim_wfx_4c_density *big = load_variant("big_manifest", "1 1 0 0", "LVCORR_TABULATED", 1, 2);
    aim_wfx_4c_density *gnt = load_variant_with_hamiltonian("gaunt", "1 1 0 1", "NONE", 0, 0, "4C-DCG");
    aim_wfx_4c_density *dcb_missing =
        load_variant_with_hamiltonian("breit_missing_metadata", "1 1 0 1", "NONE", 0, 0, "4C-DCB");
    aim_wfx_4c_density *mull = load_variant("mulliken", "1 1 0 0", "LVCORR_MULLIKEN", 0, 0);
    aim_wfx_4c_density *none = load_variant("absent", NULL, NULL, 0, 0);
    CHECK(full && ll && lls && big && gnt && dcb_missing && mull && none, "variant load");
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

    /* GT is Gaunt only. Legacy DCB metadata without the retardation record remains unresolved. */
    double tb[4] = {NAN, NAN, NAN, NAN};
    CHECK(aim_4c_mol_ref_native_terms(NULL, dcb_missing, tb) == AIM_ERR_UNSUPPORTED && isnan(tb[2]) && isnan(tb[3]),
          "DCB without a complete retardation record must not be treated as DCG");

    /* An explicitly complete DCB record binds the exact kernel and final state to the manifest and WFX selector. */
    double e_dcb = NAN, base_terms[4] = {NAN, NAN, NAN, NAN};
    CHECK(aim_4c_mol_ref_energy(NULL, dcb_missing, AIM_4C_BIE_BREIT, &e_dcb) == AIM_OK &&
              aim_4c_mol_ref_native_terms(NULL, dcb_missing, base_terms) == AIM_ERR_UNSUPPORTED &&
              isfinite(base_terms[0]) && isfinite(base_terms[1]),
          "independent DCB and one-electron reference terms");
    /* The native fixture drops (SS|SS) in its Coulomb cut but retains full G and retardation kernels. */
    const double e_two = ts[2] + (e_dcb - e_dc);
    const double e_dcb_native = base_terms[0] + base_terms[1] + e_two;
    char prefix[4096];
    (void)snprintf(prefix, sizeof(prefix),
        "<AIM Native Energy Terms>\n STATE SCF\n IDENTITY exact DCB operator test\n"
        " total %.17g\n one_electron %.17g\n nuclear_repulsion %.17g\n two_electron %.17g\n"
        "</AIM Native Energy Terms>\n"
        "<AIM RDM State Catalog>\n<AIM State Identity Record>\n"
        "<AIM State ID>\n1\n</AIM State ID>\n<AIM Has Native Root>\n0\n</AIM Has Native Root>\n"
        "<AIM State Symmetry>\nC1\n</AIM State Symmetry>\n<AIM State Spin Sector>\nKRAMERS\n</AIM State Spin Sector>\n"
        "<AIM Has State Multiplicity>\n0\n</AIM Has State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n0\n</AIM Has State Spin Projection>\n"
        "<AIM Has State Energy>\n1\n</AIM Has State Energy>\n<AIM State Energy Hartree>\n%.17g\n</AIM State Energy Hartree>\n"
        "<AIM Has Ensemble ID>\n0\n</AIM Has Ensemble ID>\n"
        "<AIM Has Ensemble Member>\n0\n</AIM Has Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n0\n</AIM Has Ensemble Weight>\n"
        "<AIM State Solved>\n1\n</AIM State Solved>\n<AIM State Converged>\n1\n</AIM State Converged>\n"
        "<AIM State Selected>\n1\n</AIM State Selected>\n<AIM Method>\nDHF\n</AIM Method>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n-1\n</AIM RDM Record ID>\n"
        "<AIM RDM Rank>\n1\n</AIM RDM Rank>\n<AIM WFX State Ordinal>\n1\n</AIM WFX State Ordinal>\n"
        "<AIM Density Kind>\nPRIMARY_ORBITALS\n</AIM Density Kind>\n"
        "<AIM RDM Storage>\nPRIMARY_ORBITALS\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
        "</AIM State Identity Record>\n</AIM RDM State Catalog>\n"
        "<AIM Native 4C Operator Metadata>\n"
        "VERSION 1\nOPERATOR 4C-DCB\nKERNEL AIM_4C_BREIT_INSTANTANEOUS_V1\n"
        "FREQUENCY_MODEL INSTANTANEOUS\nSIGN_CONVENTION AIM_4C_BIE_V1\nTREATMENT VARIATIONAL\n"
        "TERM_SOURCE AIM_NATIVE_ENERGY_TERMS\nWFX_STATE 1\nSTATE_ID 1\nDENSITY_KIND DHF\n"
        "MANIFEST_STATE SCF\nNATIVE_ROOT NA\nROOT_INDEX_BASE NA\nMETHOD DHF\nSYMMETRY C1\nSPIN_SECTOR KRAMERS\n"
        "STATE_ENERGY_HARTREE %.17g\nC_AU %.17g\nSCALE 1.0\n"
        "GAUNT_CURRENT_SCOPE FULL_4C\nRETARDATION_CURRENT_SCOPE FULL_4C\n"
        "GAUNT_INCLUDED 1\nRETARDATION_INCLUDED 1\nOPERATOR_MATCH EXACT\nCOMPLETE 1\n"
        "</AIM Native 4C Operator Metadata>\n<Relativistic 4c and X2C Spinor Blocks>\n",
        e_dcb_native, base_terms[0], base_terms[1], e_two, e_dcb_native, e_dcb_native, c_au);
    char *dcb_text = build_wfx_with_hamiltonian("1 1 0 1", "NONE", 0, 0, dcb_label);
    dcb_text = remove_first_block(dcb_text, "Kramers State Specific Spinor 1-RDMs");
    dcb_text = replace_first(dcb_text, "<Relativistic 4c and X2C Spinor Blocks>", prefix);
    const aim_wfx_state_selector dcb_selector = {
        AIM_WFX_SELECT_STATE_ID, AIM_WFX_DEFAULT_ORBITALS, 1, -1, -1, NULL
    };
    char *dcb_wrong_state_text = NULL;
    char *dcb_wrong_label_text = NULL;
    char *dcb_unknown_term_text = NULL;
    char *dcb_bad_closure_text = NULL;
    char *dcb_partial_current_text = NULL;
#ifdef AIM_HAVE_HDF5
    char *dcb_padded_text = NULL;
#endif
    if (dcb_text) {
        const size_t n_text = strlen(dcb_text) + 1u;
        dcb_wrong_state_text = (char *)malloc(n_text);
        dcb_wrong_label_text = (char *)malloc(n_text);
        dcb_unknown_term_text = (char *)malloc(n_text);
        dcb_bad_closure_text = (char *)malloc(n_text);
        dcb_partial_current_text = (char *)malloc(n_text);
#ifdef AIM_HAVE_HDF5
        dcb_padded_text = (char *)malloc(n_text);
#endif
        if (dcb_wrong_state_text) memcpy(dcb_wrong_state_text, dcb_text, n_text);
        if (dcb_wrong_label_text) memcpy(dcb_wrong_label_text, dcb_text, n_text);
        if (dcb_unknown_term_text) memcpy(dcb_unknown_term_text, dcb_text, n_text);
        if (dcb_bad_closure_text) memcpy(dcb_bad_closure_text, dcb_text, n_text);
        if (dcb_partial_current_text) memcpy(dcb_partial_current_text, dcb_text, n_text);
#ifdef AIM_HAVE_HDF5
        if (dcb_padded_text) memcpy(dcb_padded_text, dcb_text, n_text);
#endif
        dcb_wrong_state_text = replace_first(dcb_wrong_state_text, "STATE_ID 1\n", "STATE_ID 2\n");
        dcb_wrong_label_text = replace_first(dcb_wrong_label_text, dcb_label, dcg_label);
        dcb_unknown_term_text = replace_first(dcb_unknown_term_text, "</AIM Native Energy Terms>\n",
                                              " unmodeled_native_term 0.001\n</AIM Native Energy Terms>\n");
        char two_electron_old[96], two_electron_new[96];
        (void)snprintf(two_electron_old, sizeof(two_electron_old), "two_electron %.17g\n", e_two);
        (void)snprintf(two_electron_new, sizeof(two_electron_new), "two_electron %.17g\n", e_two + 0.01);
        dcb_bad_closure_text = replace_first(dcb_bad_closure_text, two_electron_old, two_electron_new);
        dcb_partial_current_text = replace_first(dcb_partial_current_text, "RETARDATION_CURRENT_SCOPE FULL_4C\n",
                                                 "RETARDATION_CURRENT_SCOPE PARTIAL_4C\n");
    }
    aim_wfx_4c_density *dcb = load_text_identity_variant("breit_complete", dcb_text, &dcb_selector);
    aim_wfx_4c_density *dcb_wrong_state =
        load_text_identity_variant("breit_wrong_state", dcb_wrong_state_text, &dcb_selector);
    aim_wfx_4c_density *dcb_wrong_label =
        load_text_identity_variant("breit_wrong_label", dcb_wrong_label_text, &dcb_selector);
    aim_wfx_4c_density *dcb_unknown_term =
        load_text_identity_variant("breit_unknown_term", dcb_unknown_term_text, &dcb_selector);
    aim_wfx_4c_density *dcb_bad_closure =
        load_text_identity_variant("breit_bad_closure", dcb_bad_closure_text, &dcb_selector);
    aim_wfx_4c_density *dcb_partial_current =
        load_text_identity_variant("breit_partial_current", dcb_partial_current_text, &dcb_selector);
    aim_wfx_state_identity dcb_identity;
    CHECK(dcb && aim_wfx_4c_density_get_state_identity(dcb, &dcb_identity) == AIM_OK &&
              dcb_identity.identity_record_present && dcb_identity.selected && dcb_identity.solved &&
              dcb_identity.converged && dcb_identity.state_id == 1 && !dcb_identity.has_native_root,
          "DCB metadata binds a validated selected primary identity without inventing a native root");
    double dcb_terms[4] = {NAN, NAN, NAN, NAN};
    CHECK(dcb && aim_4c_mol_ref_native_terms(NULL, dcb, dcb_terms) == AIM_OK &&
              close_rel(dcb_terms[2], e_two, 1e-12) && dcb_terms[3] == 0.0,
          "complete DCB metadata evaluates Coulomb + Gaunt + retardation exactly once");
    test_chronusq_dcb_state(base_terms[0], base_terms[1], e_two, e_dcb_native, c_au, dcb_label);
    double wrong_state_terms[4] = {NAN, NAN, NAN, NAN};
    CHECK(dcb_wrong_state &&
              aim_4c_mol_ref_native_terms(NULL, dcb_wrong_state, wrong_state_terms) == AIM_ERR_UNSUPPORTED &&
              isnan(wrong_state_terms[2]),
          "a DCB metadata state ID that differs from the selected catalog identity is unresolved");
    double wrong_label_terms[4] = {NAN, NAN, NAN, NAN};
    CHECK(dcb_wrong_label &&
              aim_4c_mol_ref_native_terms(NULL, dcb_wrong_label, wrong_label_terms) == AIM_ERR_UNSUPPORTED &&
              isnan(wrong_label_terms[2]),
          "a DCB metadata record with a DCG Hamiltonian label is unresolved");
    double unknown_term_values[4] = {NAN, NAN, NAN, NAN};
    CHECK(dcb_unknown_term &&
              aim_4c_mol_ref_native_terms(NULL, dcb_unknown_term, unknown_term_values) == AIM_ERR_UNSUPPORTED &&
              isnan(unknown_term_values[2]),
          "a nonzero native term outside the DCB audit contract keeps native terms unresolved");
    double bad_closure_values[4] = {NAN, NAN, NAN, NAN};
    CHECK(dcb_bad_closure &&
              aim_4c_mol_ref_native_terms(NULL, dcb_bad_closure, bad_closure_values) == AIM_ERR_UNSUPPORTED &&
              isnan(bad_closure_values[2]),
          "signed native component terms must close to the manifest total at audit tolerance");
    double partial_current_values[4] = {NAN, NAN, NAN, NAN};
    CHECK(dcb_partial_current &&
              aim_4c_mol_ref_native_terms(NULL, dcb_partial_current, partial_current_values) == AIM_ERR_UNSUPPORTED &&
              isnan(partial_current_values[2]),
          "partial retardation-current metadata cannot qualify native DCB terms");
#ifdef AIM_HAVE_HDF5
    {
        char source[1024], h5[1024], roundtrip[1024];
        snprintf(source, sizeof(source), "%s/test_4c_native_breit_complete.wfx", AIM_BINARY_DIR);
        snprintf(h5, sizeof(h5), "%s/test_4c_native_breit_complete.aimh5", AIM_BINARY_DIR);
        snprintf(roundtrip, sizeof(roundtrip), "%s/test_4c_native_breit_roundtrip.wfx", AIM_BINARY_DIR);
        int32_t h5_rc = aim_wfx_to_h5(source, h5);
        int32_t wfx_rc = h5_rc == AIM_OK ? aim_h5_to_wfx(h5, roundtrip) : h5_rc;
        int32_t roundtrip_status = AIM_OK;
        aim_wfx_4c_density *dcb_roundtrip = wfx_rc == AIM_OK
            ? aim_wfx_4c_density_load_state_identity(roundtrip, &dcb_selector, NULL, &roundtrip_status) : NULL;
        double roundtrip_terms[4] = {NAN, NAN, NAN, NAN};
        CHECK(dcb_roundtrip && roundtrip_status == AIM_OK &&
                  aim_4c_mol_ref_native_terms(NULL, dcb_roundtrip, roundtrip_terms) == AIM_OK &&
                  close_rel(roundtrip_terms[2], e_two, 1e-12),
              "WFX/HDF5 roundtrip preserves the complete DCB operator record (rc=%d status=%d)",
              (int)wfx_rc, (int)roundtrip_status);
        aim_wfx_4c_density_destroy(dcb_roundtrip);
        remove(h5);
        remove(roundtrip);
    }
    {
        static const char close_tag[] = "</AIM Native 4C Operator Metadata>\n";
        const size_t pad_lines = 3000u;
        int padded_metadata = 0;
        char *padding = (char *)malloc(pad_lines + sizeof(close_tag));
        if (padding) {
            memset(padding, '\n', pad_lines);
            memcpy(padding + pad_lines, close_tag, sizeof(close_tag));
            dcb_padded_text = replace_first(dcb_padded_text, close_tag, padding);
            padded_metadata = dcb_padded_text != NULL && strlen(dcb_padded_text) > 2048u;
            free(padding);
        }
        aim_wfx_4c_density *dcb_padded =
            load_text_identity_variant("breit_padded", dcb_padded_text, &dcb_selector);
        char source[1024], h5[1024], roundtrip[1024];
        snprintf(source, sizeof(source), "%s/test_4c_native_breit_padded.wfx", AIM_BINARY_DIR);
        snprintf(h5, sizeof(h5), "%s/test_4c_native_breit_padded.aimh5", AIM_BINARY_DIR);
        snprintf(roundtrip, sizeof(roundtrip), "%s/test_4c_native_breit_padded_roundtrip.wfx", AIM_BINARY_DIR);
        int32_t h5_rc = dcb_padded ? aim_wfx_to_h5(source, h5) : AIM_ERR_PARSE;
        int32_t wfx_rc = h5_rc == AIM_OK ? aim_h5_to_wfx(h5, roundtrip) : h5_rc;
        int32_t roundtrip_status = AIM_OK;
        aim_wfx_4c_density *padded_roundtrip = wfx_rc == AIM_OK
            ? aim_wfx_4c_density_load_state_identity(roundtrip, &dcb_selector, NULL, &roundtrip_status) : NULL;
        double padded_terms[4] = {NAN, NAN, NAN, NAN};
        CHECK(padded_metadata && padded_roundtrip && roundtrip_status == AIM_OK &&
                  aim_4c_mol_ref_native_terms(NULL, padded_roundtrip, padded_terms) == AIM_OK &&
                  close_rel(padded_terms[2], e_two, 1e-12),
              "WFX/HDF5 roundtrip preserves valid DCB metadata over 2 KiB (rc=%d status=%d)",
              (int)wfx_rc, (int)roundtrip_status);
        aim_wfx_4c_density_destroy(padded_roundtrip);
        aim_wfx_4c_density_destroy(dcb_padded);
        remove(source);
        remove(h5);
        remove(roundtrip);
    }
#endif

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
    test_correlated_4c_dcb_active_2rdm(c_au, dcb_label);

    aim_wfx_4c_density_destroy(full);
    aim_wfx_4c_density_destroy(ll);
    aim_wfx_4c_density_destroy(lls);
    aim_wfx_4c_density_destroy(big);
    aim_wfx_4c_density_destroy(gnt);
    aim_wfx_4c_density_destroy(dcb_missing);
    aim_wfx_4c_density_destroy(dcb);
    aim_wfx_4c_density_destroy(dcb_wrong_state);
    aim_wfx_4c_density_destroy(dcb_wrong_label);
    aim_wfx_4c_density_destroy(dcb_unknown_term);
    aim_wfx_4c_density_destroy(dcb_bad_closure);
    aim_wfx_4c_density_destroy(dcb_partial_current);
    aim_wfx_4c_density_destroy(mull);
    aim_wfx_4c_density_destroy(none);
    if (!g_fail) printf("PASS: 4c native operator class split, LVCORR channel and refusals\n");
    return g_fail;
}
