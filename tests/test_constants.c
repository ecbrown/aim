/*
 * test_constants.c -- the one table of physical constants (include/aim/constants.h, CODATA 2022)
 *
 *   1. Every row of AIM_CONSTANTS_TABLE is finite, its exact and derived rows are what they say, and the adjusted
 *      rows obey the physical relations that tie them together within their CODATA uncertainties (E_h = alpha^2
 *      m_e c^2, a_0 = hbar / (m_e c alpha), mu_B = e hbar / (2 m_e), mu_N = mu_B m_e / m_p, E_h/h, E_h/(h c),
 *      E_h/k_B, E_h/e, hbar/E_h, e a_0, hbar/(e a_0^2), R_inf c = E_h/(2h), c in atomic units).
 *   2. CONVENTIONS.md carries the same table: the JSON block "codata" holds every row with the value of the header
 *      and nothing else, and Section 3.1 lists every macro.
 *   3. No second copy: no file of include/, src/, tools/, manual/, examples/ or tests/ outside constants.h holds a
 *      digit string of the table, nor a digit string of the earlier CODATA 2018 values (a line that carries the
 *      marker "host-declared" is a fixture that declares its host's constants, and the 2014/2018 literature
 *      presets of src/aim_ion_precision.c are the one recorded exception).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if !defined(_WIN32)
#  include <dirent.h>
#  include <sys/stat.h>
#endif

static int g_fails;

#define CHECK(cond, ...)                                                                                          \
    do {                                                                                                          \
        if (!(cond)) {                                                                                            \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);                                                  \
            fprintf(stderr, __VA_ARGS__);                                                                         \
            fputc('\n', stderr);                                                                                  \
            ++g_fails;                                                                                            \
        }                                                                                                         \
    } while (0)

typedef struct constant_row {
    const char *name;
    const char *text; /* the digits of the macro as written, for the scan for second copies */
    double      value;
    const char *symbol;
    const char *unit;
    int         kind;
    double      unc;
} constant_row;

#define ROW(m, symbol, unit, kind, unc) {#m, AIM_STRINGIFY(m), (double)(m), symbol, unit, kind, unc},
static const constant_row rows[] = {AIM_CONSTANTS_TABLE(ROW)};
#undef ROW
#define N_ROWS (sizeof(rows) / sizeof(rows[0]))

static char *read_text(const char *path, size_t *len_out)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long sz = ftell(fp);
    if (sz < 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf) { fclose(fp); return NULL; }
    size_t got = fread(buf, 1u, (size_t)sz, fp);
    fclose(fp);
    buf[got] = '\0';
    if (len_out) *len_out = got;
    return buf;
}

/* ------------------------------------------------------------------------------------------------------------- */
/* 1. The table                                                                                                   */
/* ------------------------------------------------------------------------------------------------------------- */

static void rel_close(const char *what, double a, double b, double tol)
{
    double rel = fabs(a - b) / fabs(b);
    CHECK(isfinite(rel) && rel <= tol, "%s: %.17g vs %.17g, relative difference %.3e > %.1e", what, a, b, rel, tol);
}

static void test_table(void)
{
    const double pi = acos(-1.0);
    for (size_t i = 0; i < N_ROWS; ++i) {
        const constant_row *r = &rows[i];
        CHECK(isfinite(r->value) && r->value != 0.0, "%s is not a finite nonzero number", r->name);
        CHECK(r->kind >= 0 && r->kind <= 2, "%s has kind %d", r->name, r->kind);
        CHECK(r->kind == 1 ? r->unc > 0.0 : r->unc == 0.0, "%s: kind %d with uncertainty %g", r->name, r->kind, r->unc);
        CHECK(r->symbol && r->unit && r->symbol[0] && r->unit[0], "%s has no symbol or unit", r->name);
        for (size_t j = i + 1; j < N_ROWS; ++j)
            CHECK(strcmp(r->name, rows[j].name) != 0, "%s is listed twice", r->name);
        if (r->kind == 1) {
            /* the published relative uncertainty of an adjusted constant lies between 1e-17 and 1e-2 (the radii) */
            double u_rel = r->unc / fabs(r->value);
            CHECK(u_rel < 1e-2 && u_rel > 1e-17, "%s: relative uncertainty %.3e", r->name, u_rel);
        }
    }
    CHECK(AIM_CODATA_EDITION == 2022, "AIM_CODATA_EDITION is %d", AIM_CODATA_EDITION);

    const double c_si = AIM_SI_C_MPS, h = AIM_SI_H_JS, e = AIM_SI_E_C, kb = AIM_SI_KB_JK, na = AIM_SI_NA_PER_MOL;
    const double hbar = h / (2.0 * pi);
    const double alpha = 1.0 / AIM_ALPHA_INV;
    const double me = AIM_ME_KG, a0 = AIM_A0_M, eh = AIM_EH_J;

    /* aim's c in atomic units is 1/alpha, and its inverse is the Compton wavelength alpha a_0 in bohr */
    CHECK(AIM_C_AU == AIM_ALPHA_INV, "AIM_C_AU is not 1/alpha");
    rel_close("AIM_LAMBDA_COMPTON_AU * AIM_C_AU", AIM_LAMBDA_COMPTON_AU * AIM_C_AU, 1.0, 4e-16);

    /* relations among adjusted constants, to their combined uncertainties (a few times 1e-10) */
    rel_close("E_h = alpha^2 m_e c^2", alpha * alpha * me * c_si * c_si, eh, 2e-9);
    rel_close("a_0 = hbar / (m_e c alpha)", hbar / (me * c_si * alpha), a0, 2e-9);
    rel_close("c in atomic units = c_SI hbar / (a_0 E_h)", c_si * hbar / (a0 * eh), AIM_C_AU, 2e-9);
    rel_close("mu_B = e hbar / (2 m_e)", e * hbar / (2.0 * me), AIM_MU_B_JT, 2e-9);
    rel_close("mu_N = mu_B m_e / m_p", AIM_MU_B_JT / AIM_M_PROTON_AU, AIM_MU_N_JT, 2e-9);
    rel_close("mu_N / h in MHz/T", AIM_MU_N_JT / h * 1e-6, AIM_MU_N_OVER_H_MHZ_T, 2e-9);
    rel_close("e a_0", e * a0, AIM_AU_DIPOLE_CM, 2e-9);
    rel_close("hbar / (e a_0^2)", hbar / (e * a0 * a0), AIM_AU_BFIELD_T, 2e-9);

    /* conversions of the Hartree energy: the published number against the exact expression (E_h has 14 digits) */
    rel_close("E_h in eV = E_h / e", eh / e, AIM_HARTREE_TO_EV, 2e-12);
    rel_close("E_h / h", eh / h, AIM_HARTREE_TO_HZ, 2e-12);
    rel_close("E_h / (h c)", eh / (h * c_si), AIM_HARTREE_TO_PER_M, 2e-12);
    rel_close("E_h / k_B", eh / kb, AIM_HARTREE_TO_K, 2e-12);
    rel_close("hbar / E_h", hbar / eh, AIM_AU_TIME_S, 2e-12);
    rel_close("R_inf c = E_h / (2 h)", 0.5 * eh / h, AIM_RYDBERG_HZ, 2e-12);
    rel_close("c in cm/us", c_si * 1e-4, AIM_CM1_TO_MHZ, 1e-15);

    /* derived rows are exact expressions */
    rel_close("MHz", AIM_HARTREE_TO_HZ * 1e-6, AIM_HARTREE_TO_MHZ, 1e-15);
    rel_close("kHz", AIM_HARTREE_TO_HZ * 1e-3, AIM_HARTREE_TO_KHZ, 1e-15);
    rel_close("cm^-1", AIM_HARTREE_TO_PER_M * 1e-2, AIM_HARTREE_TO_CM1, 1e-15);
    rel_close("kJ/mol", eh * na * 1e-3, AIM_HARTREE_TO_KJMOL, 1e-15);
    rel_close("kcal/mol", AIM_HARTREE_TO_KJMOL / 4.184, AIM_HARTREE_TO_KCALMOL, 1e-15);
    rel_close("fs per atomic time unit", AIM_AU_TIME_S * 1e15, AIM_FS_PER_AU, 1e-15);
    rel_close("debye", 1e-21 / c_si, AIM_DEBYE_CM, 1e-15);
    rel_close("e a_0 in debye", AIM_AU_DIPOLE_CM / AIM_DEBYE_CM, AIM_DEBYE_PER_AU, 1e-15);
    rel_close("angstrom * bohr per angstrom", AIM_ANGSTROM_TO_BOHR * AIM_BOHR_TO_ANGSTROM, 1.0, 4e-16);
    rel_close("a_0 in angstrom", a0 * 1e10, AIM_BOHR_TO_ANGSTROM, 1e-15);
    rel_close("fm in bohr", AIM_FM_TO_BOHR * 1e5, AIM_ANGSTROM_TO_BOHR, 4e-16);
    rel_close("r_p in bohr", AIM_R_PROTON_FM * AIM_FM_TO_BOHR, AIM_R_PROTON_BOHR, 1e-15);
    rel_close("r_d in bohr", AIM_R_DEUTERON_FM * AIM_FM_TO_BOHR, AIM_R_DEUTERON_BOHR, 1e-15);
    rel_close("u * m_e (in u) = 1", AIM_AMU_AU * AIM_ME_U, 1.0, 4e-16);

    /* sanity of the magnitudes that the tests of other modules rely on */
    CHECK(fabs(AIM_G_ELECTRON - 2.0023193043609) < 1e-12, "|g_e| = %.15g", AIM_G_ELECTRON);
    CHECK(AIM_G_HELION < 0.0 && AIM_G_ELECTRON > 0.0, "sign convention of g-factors");
    CHECK(AIM_M_DEUTERON_AU > AIM_M_PROTON_AU && AIM_M_TRITON_AU > AIM_M_DEUTERON_AU, "mass ordering");
    CHECK(fabs(AIM_DEBYE_PER_AU - 2.5417464715) < 1e-9, "e a_0 in debye = %.12g", AIM_DEBYE_PER_AU);
}

/* ------------------------------------------------------------------------------------------------------------- */
/* 2. CONVENTIONS.md                                                                                              */
/* ------------------------------------------------------------------------------------------------------------- */

static void test_conventions_table(void)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s/CONVENTIONS.md", AIM_SOURCE_DIR);
    char *doc = read_text(path, NULL);
    CHECK(doc != NULL, "cannot read %s", path);
    if (!doc) return;

    const char *json = strstr(doc, "<!-- AIM_CONVENTIONS_JSON_BEGIN -->");
    const char *block = json ? strstr(json, "\"codata\": {") : NULL;
    const char *end = block ? strchr(block, '}') : NULL;
    CHECK(block && end, "CONVENTIONS.md has no JSON block \"codata\"");
    if (block && end) {
        const char *ed = strstr(block, "\"edition\":");
        CHECK(ed && ed < end && (int)strtol(ed + 10, NULL, 10) == AIM_CODATA_EDITION,
              "codata edition of CONVENTIONS.md differs from AIM_CODATA_EDITION %d", AIM_CODATA_EDITION);
        size_t n_keys = 0;
        for (const char *p = block; p < end; ++p)
            if (strncmp(p, "\"AIM_", 5) == 0) ++n_keys;
        CHECK(n_keys == N_ROWS, "CONVENTIONS.md lists %zu constants, the header %zu", n_keys, N_ROWS);
        for (size_t i = 0; i < N_ROWS; ++i) {
            char key[96];
            snprintf(key, sizeof(key), "\"%s\":", rows[i].name);
            const char *k = strstr(block, key);
            if (!k || k > end) {
                CHECK(0, "CONVENTIONS.md JSON block lacks %s", rows[i].name);
                continue;
            }
            double v = strtod(k + strlen(key), NULL);
            /* a literal is the same double; a derived row may differ in the last bit between compilers */
            if (rows[i].kind == 2)
                rel_close(rows[i].name, v, rows[i].value, 1e-15);
            else
                CHECK(v == rows[i].value, "%s: CONVENTIONS.md has %.17g, the header %.17g", rows[i].name, v,
                      rows[i].value);
        }
    }
    /* Section 3.1 lists every macro and the c of the units bullet and of the JSON block is the table's */
    const char *sec = strstr(doc, "### 3.1 Physical constants");
    const char *sec_end = sec ? strstr(sec, "\n## 4.") : NULL;
    CHECK(sec && sec_end, "CONVENTIONS.md has no Section 3.1");
    if (sec && sec_end) {
        for (size_t i = 0; i < N_ROWS; ++i) {
            char cell[96];
            snprintf(cell, sizeof(cell), "| `%s` |", rows[i].name);
            const char *c = strstr(sec, cell);
            CHECK(c && c < sec_end, "Section 3.1 of CONVENTIONS.md lacks the row of %s", rows[i].name);
        }
    }
    const char *u = json ? strstr(json, "\"c_au\":") : NULL;
    CHECK(u && strtod(u + 7, NULL) == AIM_C_AU, "units.c_au of CONVENTIONS.md differs from AIM_C_AU");
    free(doc);
}

/* ------------------------------------------------------------------------------------------------------------- */
/* 3. No second copy                                                                                              */
/* ------------------------------------------------------------------------------------------------------------- */

/* CODATA 2018 digit strings that earlier aim sources typed (the values that moved) */
static const char *const stale_2018[] = {
    "137.035999084", "5.29177210903", "0.529177210903", "52917.7210903", "1.8897261246", "1836.15267343",
    "3670.48296788", "5496.92153573", "206.7682830", "1822.888486209", "2.00231930436256", "0.8574382338",
    "4.255250615", "9.2740100783", "5.0507837461", "7.6225932291", "6.579683920502", "4.3597447222071",
    "219474.6313632", "0.024188843265857", "2.12799"};

typedef struct scan_state {
    size_t files;
    size_t hits;
} scan_state;

/* The digits of a macro that is a plain number (possibly negative, in parentheses), at least 8 characters long */
static int literal_core(const char *t, char *out, size_t cap)
{
    size_t b = 0, e = strlen(t);
    while (b < e && (t[b] == '(' || t[b] == '-' || t[b] == ' ')) ++b;
    while (e > b && (t[e - 1] == ')' || t[e - 1] == ' ')) --e;
    for (size_t i = b; i < e; ++i) {
        char ch = t[i];
        if (!(isdigit((unsigned char)ch) || ch == '.' || ch == 'e' || ch == 'E' || ch == '+' || ch == '-')) return 0;
    }
    if (e - b < 8 || e - b >= cap) return 0;
    memcpy(out, t + b, e - b);
    out[e - b] = '\0';
    return 1;
}

static void scan_buffer(const char *rel, int is_test, int ion_precision, const char *buf, scan_state *st)
{
    const char *line = buf;
    while (*line) {
        const char *eol = strchr(line, '\n');
        size_t len = eol ? (size_t)(eol - line) : strlen(line);
        int declared = 0;
        for (size_t k = 0; k + 13 <= len; ++k)
            if (strncmp(line + k, "host-declared", 13) == 0) { declared = 1; break; }
        if (!declared) {
            char tmp[2048];
            size_t m = len < sizeof(tmp) - 1 ? len : sizeof(tmp) - 1;
            memcpy(tmp, line, m);
            tmp[m] = '\0';
            for (size_t i = 0; i < sizeof(stale_2018) / sizeof(stale_2018[0]); ++i) {
                if (ion_precision) break; /* the 2014/2018 literature presets */
                if (strstr(tmp, stale_2018[i])) {
                    fprintf(stderr, "FAIL second copy: %s holds the CODATA 2018 digits %s\n  %s\n", rel, stale_2018[i], tmp);
                    ++st->hits;
                }
            }
            for (size_t i = 0; i < N_ROWS; ++i) {
                char digits[64];
                if (rows[i].kind == 2 || !literal_core(rows[i].text, digits, sizeof(digits))) continue;
                if (strstr(tmp, digits)) {
                    fprintf(stderr, "FAIL second copy: %s holds the digits of %s (%s)\n  %s\n", rel, rows[i].name,
                            digits, tmp);
                    ++st->hits;
                }
            }
        }
        (void)is_test;
        if (!eol) break;
        line = eol + 1;
    }
    ++st->files;
}

#if !defined(_WIN32)
static int has_suffix(const char *s, const char *suf)
{
    size_t n = strlen(s), m = strlen(suf);
    return n >= m && strcmp(s + n - m, suf) == 0;
}

static void scan_dir(const char *rel_dir, scan_state *st)
{
    char dir[1024];
    snprintf(dir, sizeof(dir), "%s/%s", AIM_SOURCE_DIR, rel_dir);
    DIR *dp = opendir(dir);
    if (!dp) {
        CHECK(0, "cannot open %s", dir);
        return;
    }
    struct dirent *ent;
    while ((ent = readdir(dp)) != NULL) {
        const char *name = ent->d_name;
        if (!(has_suffix(name, ".c") || has_suffix(name, ".h"))) continue;
        char rel[1024], path[2048];
        snprintf(rel, sizeof(rel), "%s/%s", rel_dir, name);
        snprintf(path, sizeof(path), "%s/%s", AIM_SOURCE_DIR, rel);
        if (strcmp(rel, "include/aim/constants.h") == 0 || strcmp(rel, "tests/test_constants.c") == 0) continue;
        struct stat sb;
        if (stat(path, &sb) != 0 || !S_ISREG(sb.st_mode)) continue;
        char *buf = read_text(path, NULL);
        if (!buf) {
            CHECK(0, "cannot read %s", path);
            continue;
        }
        scan_buffer(rel, strncmp(rel, "tests/", 6) == 0, strcmp(rel, "src/aim_ion_precision.c") == 0, buf, st);
        free(buf);
    }
    closedir(dp);
}
#endif

static void test_no_second_copy(void)
{
#if defined(_WIN32)
    printf("scan for second copies: skipped on Windows\n");
#else
    static const char *const dirs[] = {"include/aim", "include", "src", "tools", "manual", "examples", "tests"};
    scan_state st = {0, 0};
    for (size_t i = 0; i < sizeof(dirs) / sizeof(dirs[0]); ++i) scan_dir(dirs[i], &st);
    CHECK(st.files > 100, "the scan read only %zu files", st.files);
    CHECK(st.hits == 0, "%zu second copies of physical constants", st.hits);
    printf("scan for second copies: %zu files, %zu hits\n", st.files, st.hits);
#endif
}

int main(void)
{
    test_table();
    test_conventions_table();
    test_no_second_copy();
    if (g_fails) {
        fprintf(stderr, "test_constants: %d FAILURES\n", g_fails);
        return EXIT_FAILURE;
    }
    printf("test_constants: all gates passed (%zu constants, CODATA %d)\n", N_ROWS, AIM_CODATA_EDITION);
    return EXIT_SUCCESS;
}
