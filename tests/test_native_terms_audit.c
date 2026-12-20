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
 * charges added. An unevaluated term must never pass silently and never fail falsely: the terms AIM does evaluate
 * are still compared. The overall status of the audit is passed (every checked term passes and nothing is unresolved
 * or unavailable), partial (nothing fails but an item is unresolved or unavailable, and it is named) or failed (any
 * mismatch; the only status with a non-zero exit).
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

#ifdef _WIN32
#  define popen _popen
#  define pclose _pclose
#else
#  include <sys/wait.h>
#endif

#ifdef AIM_HAVE_HDF5
#  include <hdf5.h>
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

/* The text between open and close (exclusive) replaced by inner; the input is freed. NULL when the tags are absent. */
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

/* The text without the open..close element; the input is freed */
static char *drop_block(char *text, const char *open, const char *close)
{
    char *a = text ? strstr(text, open) : NULL;
    char *b = a ? strstr(a, close) : NULL;
    if (!a || !b) { free(text); return NULL; }
    b += strlen(close);
    if (*b == '\n') ++b;
    char *out = (char *)calloc(strlen(text) + 1, 1);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(a - text));
    strcat(out, b);
    free(text);
    return out;
}

/* The host's manifest of a variant: its terms, the energy the file states for the state, and the omissions. */
typedef struct host_terms {
    double total, nuclear_repulsion, one_electron, two_electron;
    double xc;                 /* exchange_correlation of a Kohn-Sham state; the total includes it (0: none) */
    double state_energy;       /* <Energy = ...>; NAN: the total */
    double extra;              /* a further nonzero manifest term, dkh_one_electron_correction (0: none) */
    int omit_state_energy;     /* the file states no energy */
    int omit_total;            /* the manifest lists no total */
    int omit_manifest;         /* the file carries no manifest */
    int ks;                    /* the file names a functional and says the pair density is unavailable */
    const char *approx;        /* <AIM Two-Electron Approximation> blocks, as a host writes them (NULL: exact) */
} host_terms;

static const host_terms k_real_host = {.total = -2.6793624155757145, .nuclear_repulsion = 2.0,
                                       .one_electron = -5.6452648367606697, .two_electron = 0.96590242118495484,
                                       .state_energy = NAN};

/* The approximation blocks of the hosts, in their exact bytes: LSDalton (COMPONENT, METHOD, AUXILIARY_BASIS, ROBUST;
 * one block per component, so the tag repeats) and BAGEL, PySCF and PyBERTHA (METHOD, AUX_BASIS, ROBUST) */
static const char k_approx_lsdalton_coulomb[] =
    "<AIM Two-Electron Approximation>\n COMPONENT COULOMB\n METHOD DF\n AUXILIARY_BASIS df-def2\n ROBUST 1\n"
    "</AIM Two-Electron Approximation>\n";
static const char k_approx_lsdalton_two[] =
    "<AIM Two-Electron Approximation>\n COMPONENT COULOMB\n METHOD DF\n AUXILIARY_BASIS df-def2\n ROBUST 1\n"
    "</AIM Two-Electron Approximation>\n"
    "<AIM Two-Electron Approximation>\n COMPONENT EXCHANGE\n METHOD ADMM\n AUXILIARY_BASIS 3-21G\n ROBUST 0\n"
    "</AIM Two-Electron Approximation>\n";
static const char k_approx_bagel[] =
    "<AIM Two-Electron Approximation>\n METHOD DF\n AUX_BASIS def2-universal-jkfit\n ROBUST 1\n"
    "</AIM Two-Electron Approximation>\n";

/* text inserted before the first occurrence of marker; the input is freed */
static char *insert_before(char *text, const char *marker, const char *insert)
{
    char *a = text ? strstr(text, marker) : NULL;
    if (!a) { free(text); return NULL; }
    char *out = (char *)calloc(strlen(text) + strlen(insert) + 1u, 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(a - text));
    strcat(out, insert);
    strcat(out, a);
    free(text);
    return out;
}

/* The fixture with the host's manifest and state energy set to the given terms, optionally another <Model> (the
 * scalar blocks of an export carry the model; the Hamiltonian label belongs to the relativistic block, which the
 * fixture omits and test_declared_label adds) */
static char *fixture(const host_terms *h, const char *model, int add_charges, const double *charge_xyz,
                     const double *charges, int n_charges)
{
    char *t = read_text(AIM_SOURCE_DIR "/tests/data/heh_levy_leblond_dirac.wfx");
    char block[1536], total_line[96] = "", extra_line[128] = "";
    if (!h->omit_total) snprintf(total_line, sizeof(total_line), " total %.17g\n", h->total);
    if (h->extra != 0.0) snprintf(extra_line, sizeof(extra_line), " dkh_one_electron_correction %.17g\n", h->extra);
    snprintf(block, sizeof(block),
             "\n STATE SCF\n IDENTITY total = nuclear_repulsion + one_electron + two_electron + exchange_correlation"
             " - fde_embedding_shift + solvent + pcm + pe_total - pe_electronic/2 + small_small_model\n"
             "%s nuclear_repulsion %.17g\n one_electron %.17g\n two_electron %.17g\n"
             " exchange_correlation %.17g\n fde_embedding_shift 0\n solvent 0\n pcm 0\n pe_total 0\n pe_electronic 0\n"
             " small_small_model 0\n%s", total_line, h->nuclear_repulsion, h->one_electron, h->two_electron, h->xc,
             extra_line);
    t = replace_block(t, "<AIM Native Energy Terms>", "</AIM Native Energy Terms>", block);
    if (h->approx) t = insert_before(t, "<AIM Native Energy Terms>", h->approx);
    if (h->ks) {
        /* what LSDalton writes for a Kohn-Sham state: the functional and the statement that no pair density follows */
        t = insert_before(t, "<AIM Native Energy Terms>",
                          "<AIM Exchange-Correlation Functional>\n B3LYP\n</AIM Exchange-Correlation Functional>\n"
                          "<AIM Pair Density Unavailable>\n 1\n</AIM Pair Density Unavailable>\n");
    }
    if (h->omit_manifest) t = drop_block(t, "<AIM Native Energy Terms>", "</AIM Native Energy Terms>");
    if (h->omit_state_energy) {
        t = drop_block(t, "<Energy = T + Vne + Vee + Vnn>", "</Energy = T + Vne + Vee + Vnn>");
    } else {
        snprintf(block, sizeof(block), "\n %.17g\n", isnan(h->state_energy) ? h->total : h->state_energy);
        t = replace_block(t, "<Energy = T + Vne + Vee + Vnn>", "</Energy = T + Vne + Vee + Vnn>", block);
    }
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
    int32_t rc;     /* aim_recompute_total_energy: OK, or UNSUPPORTED with the terms the density determines */
    int ok;
} aim_view;

static aim_view terms_of(const char *path)
{
    aim_view v;
    memset(&v, 0, sizeof(v));
    v.terms[3] = 0.0;
    aim_wfn *w = aim_wfn_load_file(path, NULL, NULL, NULL, NULL);
    aim_energy_breakdown e;
    v.rc = w ? aim_recompute_total_energy(NULL, w, NULL, &e) : AIM_ERR_ARG;
    if (!w || (v.rc != AIM_OK && v.rc != AIM_ERR_UNSUPPORTED)) {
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

/* AIM's terms for a WFX text, read from its AIM-H5 conversion */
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
            CHECK(cases[i].label ? strncmp(label, cases[i].label, 4) == 0 : label[0] == '\0',
                  "label '%s' read back as '%s'", cases[i].label ? cases[i].label : "", label);
            int got = aim_wfn_one_electron_operator_evaluated(w, reason, sizeof(reason));
            CHECK(got == cases[i].evaluated && strcmp(reason, cases[i].reason) == 0,
                  "label '%s' model '%s' on the handle: evaluated=%d reason '%s'", cases[i].label ? cases[i].label : "",
                  cases[i].model ? cases[i].model : "", got, reason);
            aim_wfn_destroy(w);
        }
        remove(path);
    }
}

/* Independent closed forms for the three external point charges added to the fixture */
static const double k_q[3] = {-0.6, 0.3, 0.3};
static const double k_xyz[9] = {0.4, 2.9, 0.8, 0.9, 3.4, 1.1, -0.3, 3.2, 0.6};

static void charge_energies(double *kept_out, double *ext_out)
{
    static const double nuc_xyz[6] = {0.0, 0.0, 0.7988545090359546, 0.0, 0.0, -0.2011454909640454};
    double kept = 2.0 * 1.0 / 1.0, ext = 0.0;
    for (int k = 0; k < 3; ++k) {
        for (int n = 0; n < 2; ++n) {
            const double zn = n == 0 ? 1.0 : 2.0;
            const double dx = k_xyz[3 * k] - nuc_xyz[3 * n], dy = k_xyz[3 * k + 1] - nuc_xyz[3 * n + 1],
                         dz = k_xyz[3 * k + 2] - nuc_xyz[3 * n + 2];
            kept += zn * k_q[k] / sqrt(dx * dx + dy * dy + dz * dz);
        }
        for (int l = k + 1; l < 3; ++l) {
            const double dx = k_xyz[3 * k] - k_xyz[3 * l], dy = k_xyz[3 * k + 1] - k_xyz[3 * l + 1],
                         dz = k_xyz[3 * k + 2] - k_xyz[3 * l + 2];
            ext += k_q[k] * k_q[l] / sqrt(dx * dx + dy * dy + dz * dz);
        }
    }
    *kept_out = kept;
    *ext_out = ext;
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

    /* A named host term AIM does not evaluate leaves the verdict unresolved and is named */
    host_terms dkh = k_real_host;
    dkh.extra = -0.0123;
    dkh.total += dkh.extra;
    text = fixture(&dkh, NULL, 0, NULL, NULL, 0);
    a = audit_variant("dkh", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.unevaluated, "dkh_one_electron_correction") == 0 &&
              fabs(a.residual[0]) < 1e-11, "a named host term is unresolved (status %d, '%s')", (int)a.status, a.unevaluated);

    /* The manifest describes the exported state: the state's energy, the manifest's total and their agreement */
    host_terms nostate = k_real_host;
    nostate.omit_state_energy = 1;
    text = fixture(&nostate, NULL, 0, NULL, NULL, 0);
    a = audit_variant("state_energy_absent", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.reason, "state_energy_absent") == 0,
          "no state energy in the file: '%s' (status %d)", a.reason, (int)a.status);
    host_terms nototal = k_real_host;
    nototal.omit_total = 1;
    text = fixture(&nototal, NULL, 0, NULL, NULL, 0);
    a = audit_variant("total_absent", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.reason, "manifest_state_total_absent") == 0,
          "no total in the manifest: '%s'", a.reason);
    host_terms other = k_real_host;
    other.state_energy = k_real_host.total + 1.0e-3;
    text = fixture(&other, NULL, 0, NULL, NULL, 0);
    a = audit_variant("differs", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.reason, "manifest_state_differs_from_exported_state") == 0 &&
              fabs(a.manifest_total - k_real_host.total) < 1e-15,
          "a total that is another state's: '%s'", a.reason);
    host_terms nomanifest = k_real_host;
    nomanifest.omit_manifest = 1;
    text = fixture(&nomanifest, NULL, 0, NULL, NULL, 0);
    a = audit_variant("no_manifest", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.reason, "host_energy_manifest_absent") == 0,
          "no manifest: unresolved with '%s'", a.reason);

    /* External point charges (DIRAC .PC centres): nuclear repulsion with the nuclei and no repulsion among charges */
    double kept = 0.0, ext = 0.0;
    charge_energies(&kept, &ext);
    host_terms embedded = k_real_host;
    embedded.nuclear_repulsion = kept;
    char *probe = fixture(&embedded, NULL, 1, k_xyz, k_q, 3);
    v = terms_of_text("embedded", probe);
    free(probe);
    CHECK(v.ok && v.n_external == 3 && fabs(v.e_external - ext) < 1e-13 && fabs(v.terms[1] - kept) < 1e-13,
          "three charges: V_nn %.15f against %.15f, external %.15f against %.15f (%d)", v.terms[1], kept, v.e_external,
          ext, (int)v.n_external);
    embedded.one_electron = v.terms[0];
    embedded.two_electron = v.terms[2];
    embedded.total = embedded.nuclear_repulsion + embedded.one_electron + embedded.two_electron;
    text = fixture(&embedded, NULL, 1, k_xyz, k_q, 3);
    a = audit_variant("embedded", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_PASSED && fabs(a.residual[1]) < 1e-12,
          "with host nuclear repulsion excluding the charges the audit passes (status %d, residual %.3e)", (int)a.status,
          a.residual[1]);
    /* what a host that counted the charges' repulsion would report differs by exactly that energy */
    embedded.nuclear_repulsion = kept + ext;
    embedded.total = embedded.nuclear_repulsion + embedded.one_electron + embedded.two_electron;
    text = fixture(&embedded, NULL, 1, k_xyz, k_q, 3);
    a = audit_variant("embedded_all_pairs", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_FAILED && fabs(a.residual[1] + ext) < 1e-12,
          "a host manifest with the charges' repulsion differs by %.6f (status %d)", a.residual[1], (int)a.status);
}

/* The two-electron term of a host that declared an approximation is not judged against AIM's exact integrals */
static void test_approximation_verdicts(void)
{
    const double fit = 3.727e-5; /* the fitting error of LSDalton's density-fitted water */
    aim_view v;
    aim_native_terms_audit a;
    memset(&v, 0, sizeof(v));

    host_terms df = k_real_host;
    df.two_electron += fit;
    df.total += fit;
    df.approx = k_approx_lsdalton_coulomb;
    char *text = fixture(&df, NULL, 0, NULL, NULL, 0);
    a = audit_variant("df_lsdalton", text, &v);
    free(text);
    if (a.status == -2) return; /* no HDF5 */
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED, "declared density fitting is unresolved, not failed (status %d)",
          (int)a.status);
    CHECK(strcmp(a.two_electron_reason, "two_electron_approximation_not_evaluated") == 0,
          "the reason is named ('%s')", a.two_electron_reason);
    CHECK(strcmp(a.approximation, "COULOMB:DF") == 0, "the declaration is named ('%s')", a.approximation);
    CHECK(isnan(a.residual[2]) && fabs(a.residual[0]) < 1e-9 && fabs(a.residual[1]) < 1e-12,
          "the other terms are still compared (%.3e %.3e), the two-electron term is not (%.3e)", a.residual[0],
          a.residual[1], a.residual[2]);
    CHECK(fabs(a.approximation_difference + fit) < 1e-8, "the difference is reported apart (%.6e, expected %.6e)",
          a.approximation_difference, -fit);

    /* the same displacement without the declaration is a failure: nothing is relaxed without it */
    df.approx = NULL;
    text = fixture(&df, NULL, 0, NULL, NULL, 0);
    a = audit_variant("df_undeclared", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_FAILED && fabs(a.residual[2] + fit) < 1e-8 && a.two_electron_reason[0] == '\0' &&
              a.approximation[0] == '\0' && isnan(a.approximation_difference),
          "an exact export keeps the strict comparison (status %d, residual %.3e)", (int)a.status, a.residual[2]);

    /* the declaration relaxes the two-electron term only: a wrong one-electron term still fails */
    host_terms bad1e = df;
    bad1e.approx = k_approx_lsdalton_coulomb;
    bad1e.one_electron += 1.0e-3;
    bad1e.total += 1.0e-3;
    text = fixture(&bad1e, NULL, 0, NULL, NULL, 0);
    a = audit_variant("df_bad_1e", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_FAILED && fabs(a.residual[0] + 1.0e-3) < 1e-8,
          "a declared approximation does not excuse the one-electron term (status %d, residual %.3e)", (int)a.status,
          a.residual[0]);
    host_terms bad_nn = df;
    bad_nn.approx = k_approx_bagel;
    bad_nn.nuclear_repulsion += 1.0e-3;
    bad_nn.total += 1.0e-3;
    text = fixture(&bad_nn, NULL, 0, NULL, NULL, 0);
    a = audit_variant("df_bad_nn", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_FAILED && fabs(a.residual[1] + 1.0e-3) < 1e-8,
          "nor the nuclear repulsion (status %d, residual %.3e)", (int)a.status, a.residual[1]);

    /* the bytes BAGEL, PySCF and PyBERTHA write, and LSDalton's repeated tag */
    host_terms forms = df;
    forms.approx = k_approx_bagel;
    text = fixture(&forms, NULL, 0, NULL, NULL, 0);
    a = audit_variant("df_bagel", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.approximation, "DF") == 0,
          "AUX_BASIS form: status %d, declaration '%s'", (int)a.status, a.approximation);
    forms.approx = k_approx_lsdalton_two;
    text = fixture(&forms, NULL, 0, NULL, NULL, 0);
    a = audit_variant("df_two_blocks", text, &v);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.approximation, "COULOMB:DF,EXCHANGE:ADMM") == 0,
          "two blocks: status %d, declaration '%s'", (int)a.status, a.approximation);

    /* a declaration is never read as an exact operator: no METHOD, an unknown key, a METHOD of NONE, an unclosed block */
    static const char *const odd[] = {
        "<AIM Two-Electron Approximation>\n FOO bar\n</AIM Two-Electron Approximation>\n",
        "<AIM Two-Electron Approximation>\n</AIM Two-Electron Approximation>\n",
        "<AIM Two-Electron Approximation>\n METHOD NONE\n</AIM Two-Electron Approximation>\n",
        "<AIM Two-Electron Approximation>\n METHOD DF\n",
    };
    static const char *const odd_declared[] = {"UNSPECIFIED", "UNSPECIFIED", "NONE", "UNSPECIFIED"};
    for (size_t i = 0; i < sizeof(odd) / sizeof(odd[0]); ++i) {
        char tag[32];
        snprintf(tag, sizeof(tag), "df_odd_%zu", i);
        forms.approx = odd[i];
        text = fixture(&forms, NULL, 0, NULL, NULL, 0);
        a = audit_variant(tag, text, &v);
        free(text);
        CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.approximation, odd_declared[i]) == 0,
              "declaration %zu: status %d, declared '%s' (expected '%s')", i, (int)a.status, a.approximation,
              odd_declared[i]);
    }
}

static int count_text(const char *text, const char *needle)
{
    int n = 0;
    for (const char *p = text; p && (p = strstr(p, needle)) != NULL; p += strlen(needle)) ++n;
    return n;
}

#ifdef AIM_HAVE_HDF5
static int h5_put_text_scalar(hid_t loc, const char *name, const char *value)
{
    hid_t tid = H5Tcopy(H5T_C_S1);
    hid_t sid = H5Screate(H5S_SCALAR);
    int ok = tid >= 0 && sid >= 0 && H5Tset_size(tid, strlen(value) + 1u) >= 0 &&
             H5Tset_strpad(tid, H5T_STR_NULLTERM) >= 0;
    hid_t did = ok ? H5Dcreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    ok = did >= 0 && H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, value) >= 0;
    if (did >= 0) H5Dclose(did);
    if (sid >= 0) H5Sclose(sid);
    if (tid >= 0) H5Tclose(tid);
    return ok;
}

/* /system/two_electron_approximation as BAGEL, PySCF and PyBERTHA write it: string scalars and one integer */
static int write_scalar_layout(const char *h5_path, const char *method, const char *aux, int32_t robust)
{
    hid_t f = H5Fopen(h5_path, H5F_ACC_RDWR, H5P_DEFAULT);
    if (f < 0) return 0;
    int ok = 1;
    if (H5Lexists(f, "/system/two_electron_approximation", H5P_DEFAULT) > 0) {
        ok = H5Ldelete(f, "/system/two_electron_approximation", H5P_DEFAULT) >= 0;
    }
    hid_t g = ok ? H5Gcreate2(f, "/system/two_electron_approximation", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t did = (g >= 0 && sid >= 0) ? H5Dcreate2(g, "robust", H5T_NATIVE_INT32, sid, H5P_DEFAULT, H5P_DEFAULT,
                                                  H5P_DEFAULT) : -1;
    ok = g >= 0 && did >= 0 && h5_put_text_scalar(g, "method", method) && h5_put_text_scalar(g, "aux_basis", aux) &&
         H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &robust) >= 0;
    if (did >= 0) H5Dclose(did);
    if (sid >= 0) H5Sclose(sid);
    if (g >= 0) H5Gclose(g);
    H5Fclose(f);
    return ok;
}
#endif

/* The record travels with the file: WFX to AIM-H5 and back, the count kept, each block written once; both layouts of
 * the hosts' AIM-H5 are read */
static void test_approximation_records(void)
{
    char wfx[1024], h5[1024], wfx2[1024], h5b[1024];
    snprintf(wfx, sizeof(wfx), "%s/test_native_terms_rec.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_native_terms_rec.aimh5", AIM_BINARY_DIR);
    snprintf(wfx2, sizeof(wfx2), "%s/test_native_terms_rec2.wfx", AIM_BINARY_DIR);
    snprintf(h5b, sizeof(h5b), "%s/test_native_terms_rec2.aimh5", AIM_BINARY_DIR);
    remove(h5);
    remove(h5b);

    host_terms df = k_real_host;
    df.approx = k_approx_lsdalton_two;
    char *text = fixture(&df, NULL, 0, NULL, NULL, 0);
    CHECK(text && write_text(wfx, text), "write the two-block variant");
    free(text);
    const int32_t rc = aim_convert_container(wfx, h5);
    if (rc == AIM_ERR_UNSUPPORTED) { remove(wfx); return; } /* no HDF5 */
    CHECK(rc == AIM_OK, "convert the two-block variant (%d)", (int)rc);
    aim_two_electron_approximation r;
    CHECK(aim_h5_read_two_electron_approximation(h5, &r) == AIM_OK && r.n_records == 2 &&
              strcmp(r.component[0], "COULOMB") == 0 && strcmp(r.method[0], "DF") == 0 &&
              strcmp(r.auxiliary_basis[0], "df-def2") == 0 && r.robust[0] == 1 &&
              strcmp(r.component[1], "EXCHANGE") == 0 && strcmp(r.method[1], "ADMM") == 0 &&
              strcmp(r.auxiliary_basis[1], "3-21G") == 0 && r.robust[1] == 0,
          "both blocks are stored as written (%d records: %s %s %s %d; %s %s %s %d)", (int)r.n_records, r.component[0],
          r.method[0], r.auxiliary_basis[0], (int)r.robust[0], r.component[1], r.method[1], r.auxiliary_basis[1],
          (int)r.robust[1]);

    CHECK(aim_h5_to_wfx(h5, wfx2) == AIM_OK, "AIM-H5 to WFX");
    char *back = read_text(wfx2);
    CHECK(back && count_text(back, "<AIM Two-Electron Approximation>") == 2 &&
              count_text(back, "</AIM Two-Electron Approximation>") == 2 && count_text(back, " AUXILIARY_BASIS df-def2") == 1 &&
              count_text(back, " AUXILIARY_BASIS 3-21G") == 1,
          "the synthesized WFX carries each block once (%d opened)",
          back ? count_text(back, "<AIM Two-Electron Approximation>") : -1);
    free(back);
    CHECK(aim_convert_container(wfx2, h5b) == AIM_OK && aim_h5_read_two_electron_approximation(h5b, &r) == AIM_OK &&
              r.n_records == 2 && strcmp(r.method[1], "ADMM") == 0 && r.robust[1] == 0,
          "and back into AIM-H5 with the count kept (%d)", (int)r.n_records);
    remove(wfx);
    remove(wfx2);
    remove(h5);
    remove(h5b);

    /* an exact operator declares nothing */
    text = fixture(&k_real_host, NULL, 0, NULL, NULL, 0);
    CHECK(text && write_text(wfx, text), "write the exact variant");
    free(text);
    CHECK(aim_convert_container(wfx, h5) == AIM_OK, "convert the exact variant");
    CHECK(aim_h5_read_two_electron_approximation(h5, &r) == AIM_ERR_UNSUPPORTED, "an exact export declares nothing");

#ifdef AIM_HAVE_HDF5
    /* the scalar layout BAGEL, PySCF and PyBERTHA write into their AIM-H5 files */
    CHECK(write_scalar_layout(h5, "DF", "FITT2-8c3bdb21a67c", 0), "write the scalar layout");
    CHECK(aim_h5_read_two_electron_approximation(h5, &r) == AIM_OK && r.n_records == 1 && strcmp(r.method[0], "DF") == 0 &&
              strcmp(r.auxiliary_basis[0], "FITT2-8c3bdb21a67c") == 0 && r.robust[0] == 0 && r.component[0][0] == '\0',
          "the scalar layout is read (%d records, '%s', '%s', %d)", (int)r.n_records, r.method[0],
          r.auxiliary_basis[0], (int)r.robust[0]);
    aim_view v = terms_of(h5);
    aim_native_terms_audit a;
    CHECK(v.ok && aim_h5_audit_native_terms(h5, v.terms, NULL, &a) == AIM_OK, "audit the scalar layout");
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.approximation, "DF") == 0 &&
              strcmp(a.two_electron_reason, "two_electron_approximation_not_evaluated") == 0,
          "and it is a declaration (status %d, '%s')", (int)a.status, a.approximation);
    CHECK(aim_h5_to_wfx(h5, wfx2) == AIM_OK, "AIM-H5 with the scalar layout to WFX");
    back = read_text(wfx2);
    CHECK(back && count_text(back, "<AIM Two-Electron Approximation>") == 1 &&
              count_text(back, " AUXILIARY_BASIS FITT2-8c3bdb21a67c") == 1 && count_text(back, " ROBUST 0") == 1,
          "the scalar layout is written as one block");
    free(back);
    remove(wfx2);
#endif
    remove(wfx);
    remove(h5);
}

/* A Kohn-Sham state has no pair density: AIM compares what the density determines (the nuclear repulsion and the
 * one-electron energy) and names the host terms it does not evaluate (the two-electron term, exchange_correlation) */
static void test_ks_verdicts(void)
{
    char h5[1024];
    snprintf(h5, sizeof(h5), "%s/test_native_terms_ks.aimh5", AIM_BINARY_DIR);
    remove(h5);
    /* LSDalton's own export of a Kohn-Sham LDA state of HeH */
    const int32_t rc = aim_convert_container(AIM_SOURCE_DIR "/tests/data/heh_lsdalton_ks_lda.wfx", h5);
    if (rc == AIM_ERR_UNSUPPORTED) return; /* no HDF5 */
    CHECK(rc == AIM_OK, "convert LSDalton's Kohn-Sham export (%d)", (int)rc);
    aim_view v = terms_of(h5);
    CHECK(v.ok && v.rc == AIM_ERR_UNSUPPORTED, "the energy is unsupported without the pair density, with the terms that "
          "the density determines (%d)", (int)v.rc);
    CHECK(isfinite(v.terms[0]) && isfinite(v.terms[1]) && isnan(v.terms[2]),
          "one-electron %.12f and nuclear repulsion %.12f are set, the two-electron term is not (%.3e)", v.terms[0],
          v.terms[1], v.terms[2]);
    CHECK(fabs(v.terms[1] - 2.6985867419842102e-01) < 1e-12, "the nuclear repulsion of the two nuclei: %.15f", v.terms[1]);
    aim_native_terms_audit a;
    CHECK(aim_h5_audit_native_terms(h5, v.terms, NULL, &a) == AIM_OK, "audit LSDalton's Kohn-Sham export");
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED, "unresolved, neither passed nor failed (status %d, %.3e, %.3e)",
          (int)a.status, a.residual[0], a.residual[1]);
    CHECK(isfinite(a.residual[0]) && fabs(a.residual[0]) < 1e-6 && isfinite(a.residual[1]) && fabs(a.residual[1]) < 1e-12 &&
              isnan(a.residual[2]),
          "the one-electron energy of the density (%.3e) and the nuclear repulsion (%.3e) agree with the host's, the "
          "two-electron term is not compared (%.3e)", a.residual[0], a.residual[1], a.residual[2]);
    CHECK(strstr(a.aim_unavailable, "two_electron") != NULL && strcmp(a.unevaluated, "exchange_correlation") == 0,
          "named: AIM did not supply '%s', and does not evaluate '%s'", a.aim_unavailable, a.unevaluated);
    remove(h5);

    /* the same on the DIRAC fixture with the Kohn-Sham tags, and a host that moved the one-electron term: failed */
    host_terms ks = k_real_host;
    ks.ks = 1;
    ks.xc = -0.8;
    ks.total += ks.xc;
    aim_view w;
    memset(&w, 0, sizeof(w));
    char *text = fixture(&ks, "RKS B3LYP", 0, NULL, NULL, 0);
    a = audit_variant("ks_dirac", text, &w);
    free(text);
    CHECK(w.rc == AIM_ERR_UNSUPPORTED && a.status == AIM_NATIVE_TERMS_UNRESOLVED && fabs(a.residual[0]) < 1e-9 &&
              fabs(a.residual[1]) < 1e-12 && isnan(a.residual[2]),
          "a Kohn-Sham variant: unresolved (status %d), terms compared (%.3e %.3e)", (int)a.status, a.residual[0],
          a.residual[1]);
    host_terms moved = ks;
    moved.one_electron += 1.0e-3;
    moved.total += 1.0e-3;
    text = fixture(&moved, "RKS B3LYP", 0, NULL, NULL, 0);
    a = audit_variant("ks_moved", text, &w);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_FAILED && fabs(a.residual[0] + 1.0e-3) < 1e-8,
          "a mismatch in the one-electron term of a Kohn-Sham state fails (status %d, %.3e)", (int)a.status,
          a.residual[0]);
    /* with a declared X2C Hamiltonian the one-electron operator is not evaluated, and the nuclear term still is */
    text = fixture(&ks, "X2C-KS", 0, NULL, NULL, 0);
    a = audit_variant("ks_x2c", text, &w);
    free(text);
    CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && isnan(a.residual[0]) && fabs(a.residual[1]) < 1e-12 &&
              strcmp(a.one_electron_reason, "host_one_electron_operator_x2c_not_evaluated") == 0,
          "an X2C Kohn-Sham state: one-electron not evaluated (status %d, '%s')", (int)a.status, a.one_electron_reason);
}

/* The host's manifest has no cap on the number of terms or on the length of a name, and a malformed line is refused with
 * its line named: it used to be dropped whole and silently, which every later audit read as an absent manifest (B20) */
static char *with_manifest(const host_terms *h, const char *block)
{
    char *t = fixture(h, NULL, 0, NULL, NULL, 0);
    return replace_block(t, "<AIM Native Energy Terms>", "</AIM Native Energy Terms>", block);
}

static void test_manifest_size_and_errors(void)
{
    static const char long_name[] = "solvent_cavity_free_energy_with_a_long_name_x"; /* 46 characters */
    char path[1024], h5[1024];
    snprintf(path, sizeof(path), "%s/test_native_terms_wide.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_native_terms_wide.aimh5", AIM_BINARY_DIR);

    /* 40 terms, the last with a 46-character name: kept whole, read back whole, and audited */
    for (int nonzero = 0; nonzero < 2; ++nonzero) {
        const double v_long = nonzero ? -1.0e-3 : 0.0;
        host_terms wide = k_real_host;
        wide.total += v_long;
        char block[8192];
        int used = snprintf(block, sizeof(block),
                            "\n STATE SCF\n IDENTITY total = the sum of the terms below\n total %.17g\n"
                            " nuclear_repulsion %.17g\n one_electron %.17g\n two_electron %.17g\n exchange_correlation 0\n",
                            wide.total, wide.nuclear_repulsion, wide.one_electron, wide.two_electron);
        for (int i = 0; i < 34; ++i) used += snprintf(block + used, sizeof(block) - (size_t)used, " zero_term_%02d 0\n", i);
        snprintf(block + used, sizeof(block) - (size_t)used, " %s %.17g\n", long_name, v_long);
        char *text = with_manifest(&wide, block);
        CHECK(text && write_text(path, text), "write the 40-term manifest");
        free(text);
        remove(h5);
        const int32_t rc = aim_convert_container(path, h5);
        if (rc == AIM_ERR_UNSUPPORTED) { remove(path); return; } /* no HDF5 */
        CHECK(rc == AIM_OK, "convert the 40-term manifest (%d): %s", (int)rc, aim_last_error_detail());
        aim_native_energy_terms man;
        CHECK(aim_h5_read_native_energy_terms(h5, &man) == AIM_OK && man.n_terms == 40 &&
                  strcmp(man.names[0], "total") == 0 && strcmp(man.names[39], long_name) == 0 &&
                  man.values[39] == v_long && strcmp(man.state, "SCF") == 0,
              "all 40 terms are stored and read back (%d terms, last '%s')", (int)man.n_terms,
              man.n_terms > 0 ? man.names[man.n_terms - 1] : "");
        aim_native_energy_terms_free(&man);
        aim_view v = terms_of(h5);
        aim_native_terms_audit a;
        CHECK(v.ok && aim_h5_audit_native_terms(h5, v.terms, NULL, &a) == AIM_OK, "audit the 40-term manifest");
        if (nonzero) {
            CHECK(a.status == AIM_NATIVE_TERMS_UNRESOLVED && strcmp(a.unevaluated, long_name) == 0,
                  "the nonzero term with the long name is named unevaluated (status %d, '%s')", (int)a.status, a.unevaluated);
        } else {
            CHECK(a.status == AIM_NATIVE_TERMS_PASSED && a.unevaluated[0] == '\0',
                  "the manifest of 40 terms with zero extras passes (status %d, '%s')", (int)a.status, a.unevaluated);
        }
    }

    /* a malformed line fails the conversion, naming the line, the term and the reason */
    static const struct { const char *body; const char *line; const char *reason; } bad[] = {
        {" one_electron abc\n", "line 4", "is not a finite number"},
        {" one_electron\n", "line 4", "has no value"},
        {" one_electron -5.6 extra\n", "line 4", "text after the value"},
        {" one_electron nan\n", "line 4", "is not a finite number"},
        {" one_electron -5.6\n one_electron -5.7\n", "line 5", "is listed twice"},
    };
    for (size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); ++i) {
        char block[1024];
        snprintf(block, sizeof(block), "\n STATE SCF\n IDENTITY total = test\n total %.17g\n%s nuclear_repulsion 2.0\n",
                 k_real_host.total, bad[i].body);
        char *text = with_manifest(&k_real_host, block);
        CHECK(text && write_text(path, text), "write the malformed manifest %zu", i);
        free(text);
        remove(h5);
        const int32_t rc = aim_convert_container(path, h5);
        const char *detail = aim_last_error_detail();
        CHECK(rc == AIM_ERR_PARSE && strstr(detail, "native energy terms") != NULL && strstr(detail, bad[i].line) != NULL &&
                  strstr(detail, "one_electron") != NULL && strstr(detail, bad[i].reason) != NULL,
              "malformed manifest %zu: rc %d, detail '%s' (expected %s, %s)", i, (int)rc, detail, bad[i].line, bad[i].reason);
        remove(h5);
    }
    {
        char *text = with_manifest(&k_real_host, "\n STATE SCF\n IDENTITY total = test\n");
        CHECK(text && write_text(path, text), "write the empty manifest");
        free(text);
        remove(h5);
        const int32_t rc = aim_convert_container(path, h5);
        CHECK(rc == AIM_ERR_PARSE && strstr(aim_last_error_detail(), "lists no term") != NULL,
              "an empty manifest is refused (%d, '%s')", (int)rc, aim_last_error_detail());
        remove(h5);
    }
    remove(path);
}

#ifdef AIM_CLI_BIN_PATH
/* The CLI prints the verdicts and the overall status: passed, partial (exit 0, the unresolved items named) or failed
 * (non-zero exit). Each case is one aim run of a variant of the fixture and one aim verify --audit. */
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
    int st = pclose(fp);
#ifdef _WIN32
    return st;
#else
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#endif
}

static double value_after(const char *line, const char *key)
{
    const char *p = strstr(line, key);
    return p ? strtod(p + strlen(key), NULL) : NAN;
}

/* Run the text through aim run (extra_args after the input; from the WFX itself, or from its AIM-H5 conversion when
 * from_h5 is set) and run verify_cmd on the result: the output and the exit status */
static int cli_verify(const char *tag, const char *text, int from_h5, const char *extra_args, const char *verify_cmd,
                      char *out, size_t cap)
{
    char wfx[1024], in_h5[1024], h5[1024], cmd[4096], scratch[16384];
    snprintf(wfx, sizeof(wfx), "%s/test_native_terms_cli_%s.wfx", AIM_BINARY_DIR, tag);
    snprintf(in_h5, sizeof(in_h5), "%s/test_native_terms_cli_%s.in.aimh5", AIM_BINARY_DIR, tag);
    snprintf(h5, sizeof(h5), "%s/test_native_terms_cli_%s.aimh5", AIM_BINARY_DIR, tag);
    CHECK(text && write_text(wfx, text), "%s: write the CLI variant", tag);
    remove(in_h5);
    remove(h5);
    const char *input = wfx;
    if (from_h5) {
        CHECK(aim_convert_container(wfx, in_h5) == AIM_OK, "%s: convert the CLI variant to AIM-H5", tag);
        input = in_h5;
    }
    snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --cpus 2 -q %s 2>&1", AIM_CLI_BIN_PATH, input, h5,
             extra_args ? extra_args : "");
    (void)run_capture(cmd, scratch, sizeof(scratch));
    snprintf(cmd, sizeof(cmd), "\"%s\" %s \"%s\" 2>&1", AIM_CLI_BIN_PATH, verify_cmd, h5);
    const int rc = run_capture(cmd, out, cap);
    remove(in_h5);
    remove(h5);
    remove(wfx);
    return rc;
}

static int cli_audit(const char *tag, const char *text, const char *extra_args, char *out, size_t cap)
{
    return cli_verify(tag, text, 0, extra_args, "verify --audit", out, cap);
}

static void test_cli_statuses(void)
{
    char out[16384];
    const char *line;
    int rc;
    double kept = 0.0, ext = 0.0;
    charge_energies(&kept, &ext);

    /* The compact HeH+ fixture has a held nucleus. Preserve the component-sum comparison for native term audits. */
    const char *comparison_args = "--bie-partition topological_component_sum";

    /* passed: the real export, every term checked and nothing unresolved (and the DIRAC manifest to rounding) */
    char *text = fixture(&k_real_host, NULL, 0, NULL, NULL, 0);
    rc = cli_audit("passed", text, comparison_args, out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line && rc == 0 && strstr(line, "native_terms=passed") && strstr(line, "status=passed") &&
              strstr(line, "bie_partition=topological_component_sum") && !strstr(line, "unresolved="), "passed: %s", out);
    CHECK(line && fabs(value_after(line, "dE_one_electron=")) < 1e-11, "the one-electron residual of the Gaussian nuclei");

    /* partial: declared X2C with external point charges: unresolved one-electron operator, named; the charges'
     * repulsion reported apart and the nuclear repulsion matching the host's, which leaves it out */
    host_terms h = k_real_host;
    h.nuclear_repulsion = kept;
    char *probe = fixture(&h, NULL, 1, k_xyz, k_q, 3);
    aim_view nr = terms_of_text("cli_nr", probe);
    free(probe);
    CHECK(nr.ok && isfinite(nr.terms[0]), "nonrelativistic terms of the CLI variant");
    h.one_electron = nr.terms[0] + 0.0704; /* the picture change AIM does not evaluate */
    h.two_electron = nr.terms[2];
    h.total = h.nuclear_repulsion + h.one_electron + h.two_electron;
    text = fixture(&h, "X2C-SCF", 1, k_xyz, k_q, 3);
    rc = cli_audit("x2c", text, comparison_args, out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line != NULL && rc == 0, "an AUDIT line and exit 0: %s", out);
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
        CHECK(strstr(line, "unresolved=host_one_electron_operator_x2c_not_evaluated status=partial") != NULL,
              "partial, with the operator named: %s", line);
    }

    /* partial: a named host term AIM does not evaluate */
    host_terms dkh = k_real_host;
    dkh.extra = -0.0123;
    dkh.total += dkh.extra;
    text = fixture(&dkh, NULL, 0, NULL, NULL, 0);
    rc = cli_audit("dkh", text, comparison_args, out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line && rc == 0 && strstr(line, "native_terms_unevaluated=dkh_one_electron_correction") &&
              strstr(line, "unresolved=dkh_one_electron_correction status=partial"), "named host term: %s", out);

    /* partial: no basin energies, so no closure */
    text = fixture(&k_real_host, NULL, 0, NULL, NULL, 0);
    rc = cli_audit("bie_off", text, "--bie off", out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line && rc == 0 && strstr(line, "energy_closure=unavailable") && strstr(line, "native_terms=passed") &&
              strstr(line, "unresolved=energy_closure status=partial"),
          "no basin energies: the closure is unavailable, the host's terms are still compared: %s", out);
    host_terms nomanifest_off = k_real_host;
    nomanifest_off.omit_manifest = 1;
    text = fixture(&nomanifest_off, NULL, 0, NULL, NULL, 0);
    rc = cli_audit("bie_off_no_manifest", text, "--bie off", out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line && rc == 0 && strstr(line, "native_terms=unresolved native_terms_reason=host_energy_manifest_absent") &&
              strstr(line, "unresolved=energy_closure,host_energy_manifest_absent status=partial"),
          "no basin energies and no manifest: %s", out);

    /* partial: the file states no energy of the exported state; and no manifest at all */
    host_terms nostate = k_real_host;
    nostate.omit_state_energy = 1;
    text = fixture(&nostate, NULL, 0, NULL, NULL, 0);
    rc = cli_audit("state_energy", text, comparison_args, out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line && rc == 0 && strstr(line, "native_terms_reason=state_energy_absent") &&
              !strstr(line, "manifest_state_differs_from_exported_state") &&
              strstr(line, "unresolved=state_energy_absent status=partial"), "state_energy_absent: %s", out);
    host_terms nomanifest = k_real_host;
    nomanifest.omit_manifest = 1;
    text = fixture(&nomanifest, NULL, 0, NULL, NULL, 0);
    rc = cli_audit("no_manifest", text, comparison_args, out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line && rc == 0 && strstr(line, "native_terms_reason=host_energy_manifest_absent") &&
              strstr(line, "unresolved=host_energy_manifest_absent status=partial"), "host_energy_manifest_absent: %s", out);

    /* failed: a mismatch in a term AIM evaluates, whatever else is unresolved: non-zero exit */
    host_terms bad = k_real_host;
    bad.two_electron += 1.0e-3;
    bad.total += 1.0e-3;
    text = fixture(&bad, NULL, 0, NULL, NULL, 0);
    rc = cli_audit("failed", text, comparison_args, out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line && rc != 0 && rc != -1 && strstr(line, "native_terms=failed") && strstr(line, "status=failed"),
          "failed: exit %d: %s", rc, out);
    bad.one_electron += 0.0704;
    bad.total += 0.0704;
    text = fixture(&bad, "X2C-SCF", 0, NULL, NULL, 0);
    rc = cli_audit("failed_x2c", text, comparison_args, out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line && rc != 0 && rc != -1 && strstr(line, "native_terms=failed") && strstr(line, "status=failed") &&
              strstr(line, "unresolved=host_one_electron_operator_x2c_not_evaluated"),
          "an X2C export with a wrong two-electron term fails and still names the operator: exit %d: %s", rc, out);

    /* partial: a Kohn-Sham state. The pair density is unavailable, so there is no energy closure; the host's manifest is
     * still compared in what the density determines, and the host's terms AIM does not evaluate are named */
    host_terms ks = k_real_host;
    ks.ks = 1;
    ks.xc = -0.8;
    ks.total += ks.xc;
    text = fixture(&ks, "RKS B3LYP", 0, NULL, NULL, 0);
    rc = cli_audit("ks", text, NULL, out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line != NULL && rc == 0, "a Kohn-Sham audit prints and exits 0: exit %d: %s", rc, out);
    if (line) {
        CHECK(strstr(line, "energy_closure=unavailable") != NULL, "no energy closure: %s", line);
        CHECK(fabs(value_after(line, "dE_one_electron=")) < 1e-9 && fabs(value_after(line, "dE_nuclear_repulsion=")) < 1e-12 &&
                  strstr(line, "dE_two_electron=") == NULL,
              "the one-electron and nuclear terms are compared, the two-electron term is not: %s", line);
        CHECK(strstr(line, "native_terms_aim_unavailable=two_electron") != NULL &&
                  strstr(line, "native_terms_unevaluated=two_electron,exchange_correlation") != NULL &&
                  strstr(line, "native_terms=unresolved") != NULL,
              "the host's terms that are not evaluated are named: %s", line);
        CHECK(strstr(line, "unresolved=exchange_correlation_functional,energy_closure,two_electron,exchange_correlation status=partial") != NULL,
              "partial, with the items named: %s", line);
    }

    /* partial, never failed: a declared two-electron approximation (LSDalton's bytes), from the WFX and from its AIM-H5 */
    const double fit = 3.727e-5;
    host_terms df = k_real_host;
    df.two_electron += fit;
    df.total += fit;
    df.approx = k_approx_lsdalton_coulomb;
    for (int from_h5 = 0; from_h5 < 2; ++from_h5) {
        text = fixture(&df, NULL, 0, NULL, NULL, 0);
        rc = cli_verify(from_h5 ? "df_h5" : "df_wfx", text, from_h5, comparison_args, "verify --audit", out, sizeof(out));
        free(text);
        line = strstr(out, "AUDIT");
        CHECK(line != NULL && rc == 0, "%s: exit %d: %s", from_h5 ? "AIM-H5 input" : "WFX input", rc, out);
        if (line) {
            CHECK(strstr(line, "native_terms_reason=two_electron_approximation_not_evaluated") != NULL &&
                      strstr(line, "native_terms_approximation=COULOMB:DF") != NULL &&
                      strstr(line, "native_terms=unresolved") != NULL && strstr(line, "dE_two_electron=") == NULL &&
                      strstr(line, "unresolved=two_electron_approximation_not_evaluated status=partial") != NULL,
                  "%s: declared density fitting is unresolved and named: %s", from_h5 ? "AIM-H5 input" : "WFX input", line);
            CHECK(fabs(value_after(line, "two_electron_approximation_difference=") + fit) < 2e-8 &&
                      fabs(value_after(line, "dE_one_electron=")) < 1e-9,
                  "the difference is reported apart, the one-electron term compared: %s", line);
        }
    }
    /* the same displaced two-electron term from an exact export fails */
    df.approx = NULL;
    text = fixture(&df, NULL, 0, NULL, NULL, 0);
    rc = cli_audit("df_undeclared", text, comparison_args, out, sizeof(out));
    free(text);
    line = strstr(out, "AUDIT");
    CHECK(line && rc != 0 && rc != -1 && strstr(line, "native_terms=failed") && strstr(line, "status=failed"),
          "an exact export with the same difference fails: exit %d: %s", rc, out);

    /* a multicomponent state (HD+ with its quantum nuclei): the host's total holds the species and their coupling,
     * which AIM's electronic energies do not, so --qc-energy says unresolved and prints no residual, and the audit does
     * not compare terms (B21) */
    {
        char *mc = read_text(AIM_SOURCE_DIR "/tests/data/hdp_mc_species.wfx");
        CHECK(mc != NULL, "read the multicomponent fixture");
        rc = cli_verify("mc_qc", mc, 0, NULL, "verify --qc-energy nonrelativistic_coulomb -0.5 1e-3 1e-3 1e-3", out, sizeof(out));
        CHECK(rc != 0 && rc != -1 && strstr(out, "qc_energy=unresolved") != NULL &&
                  strstr(out, "reason=multicomponent_operator_not_consumed") != NULL &&
                  strstr(out, "dE_mol_native") == NULL && strstr(out, "E_AIM_molecular") == NULL,
              "--qc-energy on a multicomponent state names the operator and prints no residual: exit %d: %s", rc, out);
        rc = cli_verify("mc_audit", mc, 0, NULL, "verify --audit", out, sizeof(out));
        line = strstr(out, "AUDIT");
        CHECK(line && rc == 0 &&
                  strstr(line, "native_terms=unresolved native_terms_reason=multicomponent_operator_not_consumed") != NULL &&
                  strstr(line, "unresolved=multicomponent_operator_not_consumed") != NULL && strstr(line, "dE_one_electron=") == NULL &&
                  strstr(line, "status=partial") != NULL,
              "the audit of a multicomponent state compares no term: exit %d: %s", rc, out);
        free(mc);
    }

    /* a malformed manifest is refused by aim convert with the line named, not dropped */
    {
        char bad_wfx[1024], bad_h5[1024], cmd2[4096];
        snprintf(bad_wfx, sizeof(bad_wfx), "%s/test_native_terms_cli_bad.wfx", AIM_BINARY_DIR);
        snprintf(bad_h5, sizeof(bad_h5), "%s/test_native_terms_cli_bad.aimh5", AIM_BINARY_DIR);
        char *t = with_manifest(&k_real_host,
                                "\n STATE SCF\n IDENTITY total = test\n total -2.6\n one_electron -5.6x\n nuclear_repulsion 2.0\n");
        CHECK(t && write_text(bad_wfx, t), "write the malformed manifest for the CLI");
        free(t);
        remove(bad_h5);
        snprintf(cmd2, sizeof(cmd2), "\"%s\" convert \"%s\" \"%s\" 2>&1", AIM_CLI_BIN_PATH, bad_wfx, bad_h5);
        rc = run_capture(cmd2, out, sizeof(out));
        CHECK(rc != 0 && rc != -1 && strstr(out, "native energy terms: line 4") != NULL && strstr(out, "one_electron") != NULL &&
                  strstr(out, "is not a finite number") != NULL,
              "aim convert names the malformed line: exit %d: %s", rc, out);
        remove(bad_wfx);
        remove(bad_h5);
    }

    /* --qc-energy against a native energy of an approximated operator names the approximation */
    df.approx = k_approx_bagel;
    text = fixture(&df, NULL, 0, NULL, NULL, 0);
    char verify_qc[256];
    snprintf(verify_qc, sizeof(verify_qc), "verify --qc-energy nonrelativistic_coulomb %.17g 1e-8 1e-8 1e-8", df.total);
    rc = cli_verify("df_qc", text, 0, comparison_args, verify_qc, out, sizeof(out));
    free(text);
    CHECK(rc != 0 && rc != -1 && strstr(out, "qc_energy=unresolved") != NULL &&
              strstr(out, "reason=two_electron_approximation_not_evaluated") != NULL,
          "--qc-energy names the approximation: exit %d: %s", rc, out);
}
#endif

int main(void)
{
    test_classification();
    test_declared_label();
    test_audit_verdicts();
    test_approximation_verdicts();
    test_approximation_records();
    test_ks_verdicts();
    test_manifest_size_and_errors();
#ifdef AIM_CLI_BIN_PATH
    if (aim_has_hdf5()) {
        test_cli_statuses();
    } else {
        aim_test_skip("native-term audit CLI checks need HDF5-backed aim run and verify (libaim built without HDF5)");
    }
#endif
    if (g_fail) return 1;
    printf("PASS: native-term audit\n");
    return aim_test_status(0);
}
