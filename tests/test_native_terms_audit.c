/*
 * test_native_terms_audit.c -- the term-by-term comparison with the host's energy manifest
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * `aim verify --audit` compares AIM's analytic one_electron, nuclear_repulsion and two_electron terms with the
 * host's manifest (CONVENTIONS.md 4.4). Three canary defects showed that it answered wrongly:
 *   1. the one-component route ignored the Gaussian nuclei the host solved with (ethanol: one_electron off by 1.7e-5);
 *   2. it counted the repulsion among external point charges, which the host leaves out (methanol in nine point
 *      charges: nuclear_repulsion off by 0.50146);
 *   3. it compared a one-electron term that AIM does not evaluate (X2C, whose picture change is 0.0704 hartree for
 *      methanol) as if it did, and reported a false failure.
 * This test checks the verdicts on a small real DIRAC export, tests/data/heh_levy_leblond_dirac.wfx (HeH+ at
 * 1.0 bohr, STO-3G, DIRAC .LEVY-LEBLOND with its Gaussian nuclei and its energy manifest, trimmed to its scalar
 * blocks), and on variants of it: the declared Hamiltonian changed to X2C, the host's terms displaced, external point
 * charges added. An
 * unevaluated term must never pass silently and never fail falsely: the terms AIM does evaluate are still compared.
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#  define popen _popen
#  define pclose _pclose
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

static void test_classification(void)
{
    static const struct { const char *label, *model; int evaluated; const char *reason; } cases[] = {
        {"", "", 1, ""},
        {"", "RHF", 1, ""},
        {"", "LEVY-LEBLOND-RHF", 1, ""},
        {"LEVY-LEBLOND", "LEVY-LEBLOND-RHF", 1, ""},
        {"LEVY_LEBLOND", "", 1, ""},
        {"levy leblond", "", 1, ""},
        {"LEVY-LEBLOND", "X2C-SCF", 1, ""},
        {"SF-X2C", "X2C-SCF", 0, "host_one_electron_operator_x2c_not_evaluated"},
        {"2C-X2C", "", 0, "host_one_electron_operator_x2c_not_evaluated"},
        {"X2C", "", 0, "host_one_electron_operator_x2c_not_evaluated"},
        {"", "X2C-SCF", 0, "host_one_electron_operator_x2c_not_evaluated"},
        {"", "X2C-KRMCSCF", 0, "host_one_electron_operator_x2c_not_evaluated"},
        {"DKH2", "", 0, "host_one_electron_operator_dkh_not_evaluated"},
        {"DKH3", "", 0, "host_one_electron_operator_dkh_not_evaluated"},
        {"ZORA", "ZORA-SCF", 0, "host_one_electron_operator_zora_not_evaluated"},
        {"2C-ECP", "ECP-SCF", 0, "host_one_electron_operator_ecp_not_evaluated"},
        {"BSS", "", 0, "host_one_electron_operator_bss_not_evaluated"},
        {"4C-DC", "", 0, "host_one_electron_operator_4c_not_evaluated"},
        {"SF-DYALL", "", 0, "host_one_electron_operator_4c_not_evaluated"},
        {"FOO-BAR", "", 0, "host_one_electron_operator_foo_bar_not_evaluated"},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        char reason[96] = "unchanged";
        const int32_t got = aim_hamiltonian_one_electron_evaluated(cases[i].label, cases[i].model, reason, sizeof(reason));
        CHECK(got == cases[i].evaluated, "label '%s' model '%s': evaluated=%d, expected %d", cases[i].label,
              cases[i].model, (int)got, cases[i].evaluated);
        CHECK(strcmp(reason, cases[i].reason) == 0, "label '%s' model '%s': reason '%s', expected '%s'", cases[i].label,
              cases[i].model, reason, cases[i].reason);
    }
    char tiny[8];
    CHECK(aim_hamiltonian_one_electron_evaluated("SF-X2C", "", tiny, sizeof(tiny)) == 0 && strlen(tiny) < sizeof(tiny),
          "a short reason buffer is truncated, not overrun");
    CHECK(aim_hamiltonian_one_electron_evaluated("SF-X2C", "", tiny, 0) < 0, "a reason buffer of size zero is refused");
    CHECK(aim_hamiltonian_one_electron_evaluated(NULL, NULL, NULL, 0) == 1, "nothing declared: evaluated");
}

static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    char *buf = (char *)calloc(1u << 21, 1);
    size_t n = buf ? fread(buf, 1, (1u << 21) - 1, fp) : 0;
    fclose(fp);
    if (!buf || n == 0) { free(buf); return NULL; }
    return buf;
}

/* The text between open and close (exclusive) replaced by inner */
static char *replace_block(char *text, const char *open, const char *close, const char *inner)
{
    char *a = text ? strstr(text, open) : NULL;
    char *b = a ? strstr(a, close) : NULL;
    if (!a || !b) { free(text); return NULL; }
    a += strlen(open);
    char *out = (char *)calloc(strlen(text) + strlen(inner) + 16, 1);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(a - text));
    strcat(out, inner);
    strcat(out, b);
    free(text);
    return out;
}

typedef struct host_terms {
    double total, nuclear_repulsion, one_electron, two_electron;
} host_terms;

static const host_terms k_real_host = {-2.6793624155757145, 2.0, -5.6452648367606697, 0.96590242118495484};

/* The fixture with the host's manifest and state energy set to the given terms, optionally another <Model> (the
 * scalar blocks of an export carry the model; the Hamiltonian label belongs to the relativistic block, which the
 * fixture omits and test_declared_label adds) */
static char *fixture(const host_terms *h, const char *model, int add_charges, const double *charge_xyz,
                     const double *charges, int n_charges)
{
    char *t = read_text(AIM_SOURCE_DIR "/tests/data/heh_levy_leblond_dirac.wfx");
    char block[1024];
    snprintf(block, sizeof(block),
             "\n STATE SCF\n IDENTITY total = nuclear_repulsion + one_electron + two_electron + exchange_correlation"
             " - fde_embedding_shift + solvent + pcm + pe_total - pe_electronic/2 + small_small_model\n"
             " total %.17g\n nuclear_repulsion %.17g\n one_electron %.17g\n two_electron %.17g\n"
             " exchange_correlation 0\n fde_embedding_shift 0\n solvent 0\n pcm 0\n pe_total 0\n pe_electronic 0\n"
             " small_small_model 0\n", h->total, h->nuclear_repulsion, h->one_electron, h->two_electron);
    t = replace_block(t, "<AIM Native Energy Terms>", "</AIM Native Energy Terms>", block);
    snprintf(block, sizeof(block), "\n %.17g\n", h->total);
    t = replace_block(t, "<Energy = T + Vne + Vee + Vnn>", "</Energy = T + Vne + Vee + Vnn>", block);
    if (model) {
        snprintf(block, sizeof(block), "\n %s\n", model);
        t = replace_block(t, "<Model>", "</Model>", block);
    }
    if (add_charges) {
        /* centres of charge without a function, as DIRAC's O.PC and H.PC: the exponent of a point charge is zero */
        char names[256] = "\n H1\n He2", numbers[256] = "\n 1\n 2", zs[512] = "\n 1.0\n 2.0", xyz[1024], expo[1024];
        snprintf(xyz, sizeof(xyz),
                 "\n 0.0 0.0 7.988545090359546E-01\n 0.0 0.0 -2.011454909640454E-01");
        snprintf(expo, sizeof(expo), "\n 2.124823608223917E+09 1.167153717319169E+09");
        for (int k = 0; k < n_charges; ++k) {
            char tmp[128];
            snprintf(tmp, sizeof(tmp), "\n %s.%d", charges[k] < 0.0 ? "O" : "H", 3 + k);
            strcat(names, tmp);
            strcat(numbers, charges[k] < 0.0 ? "\n 8" : "\n 1");
            snprintf(tmp, sizeof(tmp), "\n %.17g", charges[k]);
            strcat(zs, tmp);
            snprintf(tmp, sizeof(tmp), "\n %.17g %.17g %.17g", charge_xyz[3 * k], charge_xyz[3 * k + 1], charge_xyz[3 * k + 2]);
            strcat(xyz, tmp);
            strcat(expo, " 0.0");
        }
        strcat(names, "\n"); strcat(numbers, "\n"); strcat(zs, "\n"); strcat(xyz, "\n"); strcat(expo, "\n");
        char count[32];
        snprintf(count, sizeof(count), "\n %d\n", 2 + n_charges);
        t = replace_block(t, "<Number of Nuclei>", "</Number of Nuclei>", count);
        t = replace_block(t, "<Nuclear Names>", "</Nuclear Names>", names);
        t = replace_block(t, "<Atomic Numbers>", "</Atomic Numbers>", numbers);
        t = replace_block(t, "<Nuclear Charges>", "</Nuclear Charges>", zs);
        t = replace_block(t, "<Nuclear Cartesian Coordinates>", "</Nuclear Cartesian Coordinates>", xyz);
        t = replace_block(t, "<Nuclear Gaussian Exponents>", "</Nuclear Gaussian Exponents>", expo);
    }
    return t;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fputs(text, fp);
    return fclose(fp) == 0;
}

/* AIM's terms for a container, with the one-electron term withheld when its operator is not evaluated */
typedef struct aim_view {
    double terms[4];
    char reason[96];
    int evaluated;
    double e_external;
    int32_t n_external;
    int ok;
} aim_view;

static aim_view terms_of(const char *path)
{
    aim_view v;
    memset(&v, 0, sizeof(v));
    v.terms[3] = 0.0;
    aim_wfn *w = aim_wfn_load_file(path, NULL, NULL, NULL, NULL);
    aim_energy_breakdown e;
    if (!w || aim_recompute_total_energy(NULL, w, NULL, &e) != AIM_OK) {
        aim_wfn_destroy(w);
        return v;
    }
    v.evaluated = aim_wfn_one_electron_operator_evaluated(w, v.reason, sizeof(v.reason)) == 1;
    v.terms[0] = v.evaluated ? e.e_1e : NAN;
    v.terms[1] = e.e_Vnn;
    v.terms[2] = e.e_2e;
    v.e_external = e.e_external_charge_self;
    v.n_external = e.n_external_charges;
    v.ok = 1;
    aim_wfn_destroy(w);
    return v;
}

/* AIM's terms for a WFX text, read from its AIM-H5 conversion (a DIRAC export lists a state-specific 1-RDM and spin
 * labels, which the scalar WFX loader cannot combine into a pair density; the container route carries the state) */
static aim_view terms_of_text(const char *tag, const char *text)
{
    aim_view none;
    memset(&none, 0, sizeof(none));
    char wfx[1024], h5[1024];
    snprintf(wfx, sizeof(wfx), "%s/test_native_terms_%s_probe.wfx", AIM_BINARY_DIR, tag);
    snprintf(h5, sizeof(h5), "%s/test_native_terms_%s_probe.aimh5", AIM_BINARY_DIR, tag);
    remove(h5);
    if (!text || !write_text(wfx, text) || aim_convert_container(wfx, h5) != AIM_OK) {
        remove(wfx);
        return none;
    }
    aim_view v = terms_of(h5);
    remove(wfx);
    remove(h5);
    return v;
}

static aim_native_terms_audit audit_variant(const char *tag, const char *text, aim_view *view)
{
    char wfx[1024], h5[1024];
    snprintf(wfx, sizeof(wfx), "%s/test_native_terms_%s.wfx", AIM_BINARY_DIR, tag);
    snprintf(h5, sizeof(h5), "%s/test_native_terms_%s.aimh5", AIM_BINARY_DIR, tag);
    aim_native_terms_audit audit;
    memset(&audit, 0, sizeof(audit));
    audit.status = -1;
    CHECK(text != NULL && write_text(wfx, text), "%s: write the variant", tag);
    remove(h5);
    int32_t rc = text ? aim_convert_container(wfx, h5) : AIM_ERR_ARG;
    if (rc == AIM_ERR_UNSUPPORTED) {
        remove(wfx);
        audit.status = -2; /* no HDF5 in this build */
        return audit;
    }
    CHECK(rc == AIM_OK, "%s: convert to AIM-H5, status %d", tag, (int)rc);
    *view = terms_of(h5);
    CHECK(view->ok, "%s: load and evaluate", tag);
    if (view->ok) {
        CHECK(aim_h5_audit_native_terms(h5, view->terms, view->evaluated ? NULL : view->reason, &audit) == AIM_OK,
              "%s: audit", tag);
    }
    remove(wfx);
    remove(h5);
    return audit;
}

static void test_audit_verdicts(void)
{
    aim_view v;
    aim_native_terms_audit a;

    /* The real DIRAC export, Levy-Leblond with Gaussian nuclei: every term agrees with the host's own, the
     * one-electron term to rounding. With point nuclei AIM was off by 9.0e-9 here, 1.7e-5 for ethanol. */
    char *text = fixture(&k_real_host, NULL, 0, NULL, NULL, 0);
    a = audit_variant("real", text, &v);
    free(text);
    if (a.status == -2) return; /* no HDF5 */
    CHECK(a.status == AIM_NATIVE_TERMS_PASSED && v.evaluated, "the DIRAC export passes (status %d)", (int)a.status);
    CHECK(fabs(a.residual[0]) < 1e-11, "one-electron residual %.3e of the Gaussian-nucleus Hamiltonian", a.residual[0]);
    CHECK(fabs(a.residual[1]) < 1e-12 && fabs(a.residual[2]) < 1e-9, "other residuals %.3e %.3e", a.residual[1],
          a.residual[2]);

    /* Declared X2C (the model; DIRAC names it X2C-SCF): the host's one-electron term includes the picture change AIM
     * does not evaluate (here displaced by the 0.0704 hartree of methanol). Unresolved, named, and the other terms
     * still compared. */
    host_terms x2c = k_real_host;
    x2c.one_electron += 0.0704;
    x2c.total += 0.0704;
    text = fixture(&x2c, "X2C-SCF", 0, NULL, NULL, 0);
    a = audit_variant("x2c", text, &v);
    free(text);
    CHECK(!v.evaluated && strcmp(v.reason, "host_one_electron_operator_x2c_not_evaluated") == 0,
          "X2C is not evaluated (reason '%s')", v.reason);
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED, "X2C verdict %d, not a pass and not a failure", (int)a.status);
    CHECK(strcmp(a.aim_unavailable, "one_electron") == 0 &&
              strcmp(a.one_electron_reason, "host_one_electron_operator_x2c_not_evaluated") == 0,
          "the unevaluated term and its reason are named ('%s', '%s')", a.aim_unavailable, a.one_electron_reason);
    CHECK(isnan(a.residual[0]) && fabs(a.residual[1]) < 1e-12 && fabs(a.residual[2]) < 1e-9,
          "the evaluated terms are still compared (%.3e %.3e %.3e)", a.residual[0], a.residual[1], a.residual[2]);

    /* ... and a mismatch in a term AIM does evaluate still fails, X2C or not */
    host_terms bad2e = x2c;
    bad2e.two_electron += 1.0e-3;
    bad2e.total += 1.0e-3;
    text = fixture(&bad2e, "X2C-SCF", 0, NULL, NULL, 0);
    a = audit_variant("x2c_bad", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_FAILED && fabs(a.residual[2] + 1.0e-3) < 1e-8,
          "an X2C export with a wrong two-electron term fails (status %d, residual %.3e)", (int)a.status, a.residual[2]);

    /* The gate follows the declared Hamiltonian: the same displaced one-electron term under Levy-Leblond is a failure */
    text = fixture(&x2c, NULL, 0, NULL, NULL, 0);
    a = audit_variant("ll_bad", text, &v);
    free(text);
    CHECK(v.evaluated && a.status == AIM_NATIVE_TERMS_FAILED && fabs(a.residual[0] + 0.0704) < 1e-8,
          "the displaced one-electron term fails under Levy-Leblond (status %d, residual %.3e)", (int)a.status, a.residual[0]);

    /* External point charges (DIRAC .PC centres): nuclear repulsion with the nuclei and no repulsion among charges */
    static const double q[3] = {-0.6, 0.3, 0.3};
    static const double xyz[9] = {0.4, 2.9, 0.8, 0.9, 3.4, 1.1, -0.3, 3.2, 0.6};
    static const double nuc_xyz[6] = {0.0, 0.0, 0.7988545090359546, 0.0, 0.0, -0.2011454909640454};
    double kept = 2.0 * 1.0 / 1.0, ext = 0.0;
    for (int k = 0; k < 3; ++k) {
        for (int n = 0; n < 2; ++n) {
            const double zn = n == 0 ? 1.0 : 2.0;
            const double dx = xyz[3 * k] - nuc_xyz[3 * n], dy = xyz[3 * k + 1] - nuc_xyz[3 * n + 1],
                         dz = xyz[3 * k + 2] - nuc_xyz[3 * n + 2];
            kept += zn * q[k] / sqrt(dx * dx + dy * dy + dz * dz);
        }
        for (int l = k + 1; l < 3; ++l) {
            const double dx = xyz[3 * k] - xyz[3 * l], dy = xyz[3 * k + 1] - xyz[3 * l + 1], dz = xyz[3 * k + 2] - xyz[3 * l + 2];
            ext += q[k] * q[l] / sqrt(dx * dx + dy * dy + dz * dz);
        }
    }
    host_terms embedded = k_real_host;
    embedded.nuclear_repulsion = kept;
    /* the host's one-electron and two-electron terms are AIM's own here; the total keeps the identity */
    char *probe = fixture(&embedded, NULL, 1, xyz, q, 3);
    v = terms_of_text("embedded", probe);
    free(probe);
    CHECK(v.ok && v.n_external == 3 && fabs(v.e_external - ext) < 1e-13 && fabs(v.terms[1] - kept) < 1e-13,
          "three charges: V_nn %.15f against %.15f, external %.15f against %.15f (%d)", v.terms[1], kept, v.e_external,
          ext, (int)v.n_external);
    embedded.one_electron = v.terms[0];
    embedded.two_electron = v.terms[2];
    embedded.total = embedded.nuclear_repulsion + embedded.one_electron + embedded.two_electron;
    text = fixture(&embedded, NULL, 1, xyz, q, 3);
    a = audit_variant("embedded", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_PASSED && fabs(a.residual[1]) < 1e-12,
          "with host nuclear repulsion excluding the charges the audit passes (status %d, residual %.3e)", (int)a.status,
          a.residual[1]);
    /* what a host that counted the charges' repulsion would report differs by exactly that energy */
    embedded.nuclear_repulsion = kept + ext;
    embedded.total = embedded.nuclear_repulsion + embedded.one_electron + embedded.two_electron;
    text = fixture(&embedded, NULL, 1, xyz, q, 3);
    a = audit_variant("embedded_all_pairs", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_FAILED && fabs(a.residual[1] + ext) < 1e-12,
          "a host manifest with the charges' repulsion differs by %.6f (status %d)", a.residual[1], (int)a.status);

    /* a file without a manifest: unresolved, with its reason */
    char *plain = read_text(AIM_SOURCE_DIR "/tests/data/he2_8bohr_631g.wfx");
    a = audit_variant("plain", plain, &v);
    free(plain);
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.reason, "host_energy_manifest_absent") == 0,
          "no manifest: unresolved with '%s'", a.reason);
}

/* A <Relativistic Hamiltonian> label in the file reaches the handle and gates the one-electron term; with none, the
 * model decides */
static void test_declared_label(void)
{
    static const struct { const char *label; const char *model; int evaluated; const char *reason; } cases[] = {
        {NULL, NULL, 1, ""},
        {"LEVY-LEBLOND", NULL, 1, ""},
        {"LEVY_LEBLOND", NULL, 1, ""},
        {"SF-X2C", NULL, 0, "host_one_electron_operator_x2c_not_evaluated"},
        {"SF-X2C", "LEVY-LEBLOND-RHF", 0, "host_one_electron_operator_x2c_not_evaluated"},
        {"LEVY-LEBLOND", "X2C-SCF", 1, ""},
        {NULL, "X2C-SCF", 0, "host_one_electron_operator_x2c_not_evaluated"},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        char *t = fixture(&k_real_host, cases[i].model, 0, NULL, NULL, 0);
        if (t && cases[i].label) {
            char block[256];
            char *grown = (char *)calloc(strlen(t) + 512, 1);
            snprintf(block, sizeof(block), "<Relativistic Hamiltonian>\n %s   1.370359991770000E+02\n</Relativistic Hamiltonian>\n",
                     cases[i].label);
            if (grown) {
                strcpy(grown, t);
                strcat(grown, block);
            }
            free(t);
            t = grown;
        }
        char path[1024];
        snprintf(path, sizeof(path), "%s/test_native_terms_label.wfx", AIM_BINARY_DIR);
        CHECK(t && write_text(path, t), "write label variant %zu", i);
        free(t);
        aim_wfn *w = aim_wfn_load_file(path, NULL, NULL, NULL, NULL);
        CHECK(w != NULL, "load label variant %zu", i);
        if (w) {
            char reason[96] = "";
            char label[48] = "", model[64] = "";
            CHECK(aim_wfn_get_hamiltonian(w, label, sizeof(label), model, sizeof(model)) == AIM_OK, "declared Hamiltonian");
            CHECK(cases[i].label ? strcmp(label, cases[i].label) == 0 ||
                                       (strchr(cases[i].label, '_') != NULL && strncmp(label, "LEVY", 4) == 0)
                                 : label[0] == '\0', "label '%s' read back as '%s'", cases[i].label ? cases[i].label : "", label);
            int got = aim_wfn_one_electron_operator_evaluated(w, reason, sizeof(reason));
            CHECK(got == cases[i].evaluated && strcmp(reason, cases[i].reason) == 0,
                  "label '%s' model '%s' on the handle: evaluated=%d reason '%s'", cases[i].label ? cases[i].label : "",
                  cases[i].model ? cases[i].model : "", got, reason);
            aim_wfn_destroy(w);
        }
        remove(path);
    }
}

#ifdef AIM_CLI_BIN_PATH
/* The CLI prints the same verdicts: one run on the embedded X2C variant, then its audit line */
static int run_capture(const char *cmd, char *buf, size_t cap)
{
    FILE *fp = popen(cmd, "r");
    if (!fp) return -1;
    size_t used = 0;
    while (used + 1u < cap) {
        size_t nr = fread(buf + used, 1u, cap - 1u - used, fp);
        if (nr == 0) break;
        used += nr;
    }
    buf[used] = '\0';
    return pclose(fp);
}

static double value_after(const char *line, const char *key)
{
    const char *p = strstr(line, key);
    return p ? strtod(p + strlen(key), NULL) : NAN;
}

static void test_cli_audit_line(void)
{
    static const double q[3] = {-0.6, 0.3, 0.3};
    static const double xyz[9] = {0.4, 2.9, 0.8, 0.9, 3.4, 1.1, -0.3, 3.2, 0.6};
    double ext = 0.0, kept = 2.0;
    static const double nuc_xyz[6] = {0.0, 0.0, 0.7988545090359546, 0.0, 0.0, -0.2011454909640454};
    for (int k = 0; k < 3; ++k) {
        for (int n = 0; n < 2; ++n) {
            const double dx = xyz[3 * k] - nuc_xyz[3 * n], dy = xyz[3 * k + 1] - nuc_xyz[3 * n + 1],
                         dz = xyz[3 * k + 2] - nuc_xyz[3 * n + 2];
            kept += (n == 0 ? 1.0 : 2.0) * q[k] / sqrt(dx * dx + dy * dy + dz * dz);
        }
        for (int l = k + 1; l < 3; ++l) {
            const double dx = xyz[3 * k] - xyz[3 * l], dy = xyz[3 * k + 1] - xyz[3 * l + 1], dz = xyz[3 * k + 2] - xyz[3 * l + 2];
            ext += q[k] * q[l] / sqrt(dx * dx + dy * dy + dz * dz);
        }
    }
    host_terms h = k_real_host;
    h.nuclear_repulsion = kept;
    char wfx[1024], h5[1024], cmd[4096], out[16384];
    snprintf(wfx, sizeof(wfx), "%s/test_native_terms_cli.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_native_terms_cli.aimh5", AIM_BINARY_DIR);
    /* AIM's two-electron term stands for the host's, and the host's one-electron term carries the picture change
     * (0.0704 hartree, as for methanol) that AIM does not evaluate */
    /* the nonrelativistic terms of the same geometry stand for the host's two-electron term and, displaced by the
     * picture change, for its one-electron term */
    char *probe = fixture(&h, NULL, 1, xyz, q, 3);
    aim_view nr = terms_of_text("cli_nr", probe);
    free(probe);
    CHECK(nr.ok && isfinite(nr.terms[0]), "nonrelativistic terms of the CLI variant");
    h.one_electron = nr.terms[0] + 0.0704;
    h.two_electron = nr.terms[2];
    h.total = h.nuclear_repulsion + h.one_electron + h.two_electron;
    probe = fixture(&h, "X2C-SCF", 1, xyz, q, 3);
    CHECK(probe && write_text(wfx, probe), "write the CLI variant");
    free(probe);
    remove(h5);
    snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --cpus 2 -q 2>&1", AIM_CLI_BIN_PATH, wfx, h5);
    (void)run_capture(cmd, out, sizeof(out));
    snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, h5);
    (void)run_capture(cmd, out, sizeof(out));
    const char *line = strstr(out, "AUDIT");
    CHECK(line != NULL, "an AUDIT line: %s", out);
    if (line) {
        CHECK(strstr(line, "external_charges=3") != NULL, "the audit names the external charges: %s", line);
        CHECK(fabs(value_after(line, "external_charge_self_energy=") - ext) < 1e-10,
              "external_charge_self_energy=%.12f, expected %.12f", value_after(line, "external_charge_self_energy="), ext);
        CHECK(fabs(value_after(line, "dE_nuclear_repulsion=")) < 1e-10, "dE_nuclear_repulsion=%.3e",
              value_after(line, "dE_nuclear_repulsion="));
        CHECK(strstr(line, "native_terms_aim_unavailable=one_electron") != NULL &&
                  strstr(line, "native_terms_reason=host_one_electron_operator_x2c_not_evaluated") != NULL &&
                  strstr(line, "native_terms=unresolved") != NULL, "the X2C one-electron term is named unresolved: %s", line);
        CHECK(strstr(line, "dE_one_electron=") == NULL, "the unevaluated term is not compared");
        CHECK(strstr(line, "native_terms=failed") == NULL, "no false failure");
    }
    remove(h5);
    remove(wfx);
}
#endif

int main(void)
{
    test_classification();
    test_declared_label();
    test_audit_verdicts();
#ifdef AIM_CLI_BIN_PATH
    test_cli_audit_line();
#endif
    if (g_fail) return 1;
    printf("PASS: native-term audit\n");
    return 0;
}
