/*
 * test_constants.c -- the one table of physical constants (include/aim/constants.h, CODATA 2022) and the constants
 * that a state declares for itself.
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
 *   4. The speed of light that a state declares is the one it is evaluated with: a scalar state that declares c
 *      in <Speed of Light au> (through the WFX reader and through the aimh5 conversion) gives a Lorentz-boosted
 *      selector that follows that c, for a value unrelated to aim's and for the former default; a state that
 *      declares nothing uses AIM_C_AU; and the WFX that aim writes records the c that was used.
 *   5. aim_wfx_speed_of_light reports whether a file declares c, and aim inspect / aim verify print one notice, with
 *      the value assumed, for a relativistic file that declares none (and none for a file that declares c or for a
 *      nonrelativistic one).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"
#include "aim_test_skip.h"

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

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    size_t n = strlen(text);
    int ok = fwrite(text, 1u, n, fp) == n;
    return fclose(fp) == 0 && ok;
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

/* The shortest decimal text that reads back as the same double (what the table of CONVENTIONS.md prints) */
static void shortest(double v, char *out, size_t cap)
{
    for (int digits = 6; digits <= 17; ++digits) {
        snprintf(out, cap, "%.*g", digits, v);
        if (strtod(out, NULL) == v) return;
    }
}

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
        static const char *const kind_text[3] = {"exact", "CODATA %d", "derived"};
        for (size_t i = 0; i < N_ROWS; ++i) {
            /* the whole row, with the value and uncertainty of the header, as the table of record prints it */
            char value[64], unc[64], kind[32], row[512];
            shortest(rows[i].value, value, sizeof(value));
            if (rows[i].kind == 1) snprintf(unc, sizeof(unc), "%.1e", rows[i].unc);
            else snprintf(unc, sizeof(unc), "%s", rows[i].kind == 0 ? "exact" : "from the rows above");
            snprintf(kind, sizeof(kind), kind_text[rows[i].kind], AIM_CODATA_EDITION);
            snprintf(row, sizeof(row), "| `%s` | %s | %s | %s | %s | %s |", rows[i].name, rows[i].symbol, value,
                     rows[i].unit, unc, kind);
            const char *c = strstr(sec, row);
            CHECK(c && c < sec_end, "Section 3.1 of CONVENTIONS.md lacks the row %s", row);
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

/* ------------------------------------------------------------------------------------------------------------- */
/* 4. The speed of light that a state declares                                                                    */
/* ------------------------------------------------------------------------------------------------------------- */

/* The Lorentz factor of the boosted selector J0_space at a point, divided by its value at rest. A scalar real
 * state carries no current, so the selector is lambda(c) * rho with lambda = 1 / sqrt(1 - v^2 / c^2) and c the
 * speed of light of the state. */
static int boosted_ratio(const aim_wfn *w, double v, double *ratio)
{
    const double xyz[3] = {0.31, -0.22, 0.17};
    double val[2] = {0.0, 0.0};
    for (int k = 0; k < 2; ++k) {
        aim_selector_eval_options opt;
        memset(&opt, 0, sizeof(opt));
        opt.selector_id = "J0_space";
        opt.frame_velocity_au[2] = k ? v : 0.0;
        aim_selector_eval_handle *h = NULL;
        aim_density_source src;
        memset(&src, 0, sizeof(src));
        int32_t rc = aim_selector_source_create(w, &opt, &h, &src, NULL);
        if (rc != AIM_OK) return rc;
        double *scratch = (double *)calloc(src.n_scratch > 0 ? (size_t)src.n_scratch : 1u, sizeof(double));
        rc = scratch ? src.eval(src.user, xyz, 0, scratch, &val[k], NULL, NULL) : AIM_ERR_NOMEM;
        free(scratch);
        aim_selector_source_destroy(h);
        if (rc != AIM_OK) return rc;
    }
    *ratio = val[1] / val[0];
    return AIM_OK;
}

static double lorentz(double v, double c)
{
    return 1.0 / sqrt(1.0 - v * v / (c * c));
}

/* Replace the first <Speed of Light au> block (or add one at the end) by the declared value; a NULL value removes it */
static char *with_declared_c(const char *text, const double *c)
{
    const char *open = strstr(text, "<Speed of Light au>");
    const char *close_tag = "</Speed of Light au>";
    const char *close = open ? strstr(open, close_tag) : NULL;
    size_t head = open ? (size_t)(open - text) : strlen(text);
    const char *tail = close ? close + strlen(close_tag) : text + strlen(text);
    if (!open) {
        const char *eof = strstr(text, "<End of WFX File>");
        if (eof) { head = (size_t)(eof - text); tail = eof; }
    }
    char block[128] = "";
    if (c) snprintf(block, sizeof(block), "<Speed of Light au>\n %.17g\n</Speed of Light au>\n", *c);
    size_t cap = head + strlen(block) + strlen(tail) + 8u;
    char *out = (char *)malloc(cap);
    if (!out) return NULL;
    memcpy(out, text, head);
    strcpy(out + head, block);
    strcat(out, tail);
    return out;
}

/* The value of <Speed of Light au> in a WFX text, or 0 when the tag is absent */
static double declared_c_in(const char *text)
{
    const char *open = strstr(text, "<Speed of Light au>");
    return open ? strtod(open + strlen("<Speed of Light au>"), NULL) : 0.0;
}

static void test_declared_speed_of_light(void)
{
    const double z[1] = {1.0};
    const double xyz[3] = {0.0, 0.0, 0.0};
    const int32_t sh_atom[1] = {0}, sh_l[1] = {0}, sh_n[1] = {1};
    const double ex[1] = {1.0}, cf[1] = {1.0}, occ[1] = {1.0}, mo[1] = {1.0};
    aim_wfn *base = aim_wfn_create_gto(1, z, xyz, 1, sh_atom, sh_l, sh_n, ex, cf, 0, 1, 1, occ, mo);
    CHECK(base != NULL, "create the hydrogen 1s state");
    if (!base) return;

    char wfx0[1024], wfx1[1024], h5[1024], wfx2[1024];
    snprintf(wfx0, sizeof(wfx0), "%s/test_constants_base.wfx", AIM_BINARY_DIR);
    snprintf(wfx1, sizeof(wfx1), "%s/test_constants_declared.wfx", AIM_BINARY_DIR);
    snprintf(wfx2, sizeof(wfx2), "%s/test_constants_rewritten.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_constants_declared.aimh5", AIM_BINARY_DIR);
    CHECK(aim_wfn_write_wfx3(base, wfx0) == AIM_OK, "write the hydrogen state as WFX");
    aim_wfn_destroy(base);
    char *text0 = read_text(wfx0, NULL);
    CHECK(text0 != NULL, "read back %s", wfx0);
    if (!text0) return;
    /* a clean file with no declaration, whatever the writer put there */
    char *plain = with_declared_c(text0, NULL);
    free(text0);
    CHECK(plain && strstr(plain, "<Speed of Light au>") == NULL, "strip the speed of light declaration");
    if (!plain) return;

    struct { const char *label; int declare; double c; double v; } cases[] = {
        {"declared, unrelated to aim's value", 1, 100.0, 80.0},
        {"declared, the CODATA 2018 value of earlier aim and of DIRAC", 1, 137.035999084, 125.0},
        {"declared, equal to aim's default", 1, AIM_C_AU, 125.0},
        {"nothing declared: aim's default", 0, AIM_C_AU, 125.0},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        const double expect = lorentz(cases[i].v, cases[i].c);
        char *file = cases[i].declare ? with_declared_c(plain, &cases[i].c) : with_declared_c(plain, NULL);
        CHECK(file && write_text(wfx1, file), "[%s] write the WFX", cases[i].label);
        free(file);

        int32_t st = AIM_OK;
        aim_wfn *w = aim_wfn_load_file(wfx1, NULL, NULL, NULL, &st);
        CHECK(w != NULL && st == AIM_OK, "[%s] load the WFX (status %d)", cases[i].label, (int)st);
        if (w) {
            double ratio = NAN;
            CHECK(aim_wfn_speed_of_light(w) == cases[i].c, "[%s] aim_wfn_speed_of_light %.17g, expected %.17g",
                  cases[i].label, aim_wfn_speed_of_light(w), cases[i].c);
            int32_t rc = boosted_ratio(w, cases[i].v, &ratio);
            CHECK(rc == AIM_OK, "[%s] boosted selector (status %d)", cases[i].label, (int)rc);
            CHECK(rc == AIM_OK && fabs(ratio - expect) < 2e-14 * expect,
                  "[%s] WFX: boost factor %.16g, expected %.16g for c = %.12g", cases[i].label, ratio, expect, cases[i].c);

            /* the WFX that aim writes records the c that it used, equal to the default or not */
            CHECK(aim_wfn_write_wfx3(w, wfx2) == AIM_OK, "[%s] rewrite the WFX", cases[i].label);
            char *again = read_text(wfx2, NULL);
            double written = again ? declared_c_in(again) : 0.0;
            CHECK(written == cases[i].c, "[%s] rewritten WFX declares c = %.17g, expected %.17g", cases[i].label,
                  written, cases[i].c);
            free(again);
            aim_wfn_destroy(w);
        }

        if (aim_has_hdf5()) {
            remove(h5);
            int32_t rc = aim_wfx_to_h5(wfx1, h5);
            CHECK(rc == AIM_OK, "[%s] convert to aimh5 (status %d)", cases[i].label, (int)rc);
            aim_wfn *wh = rc == AIM_OK ? aim_wfn_load_file(h5, NULL, NULL, NULL, &st) : NULL;
            CHECK(wh != NULL, "[%s] load the aimh5 (status %d)", cases[i].label, (int)st);
            if (wh) {
                double ratio = NAN;
                CHECK(aim_wfn_speed_of_light(wh) == cases[i].c, "[%s] aimh5: aim_wfn_speed_of_light %.17g, expected %.17g",
                      cases[i].label, aim_wfn_speed_of_light(wh), cases[i].c);
                rc = boosted_ratio(wh, cases[i].v, &ratio);
                CHECK(rc == AIM_OK && fabs(ratio - expect) < 2e-14 * expect,
                      "[%s] aimh5: boost factor %.16g, expected %.16g for c = %.12g", cases[i].label, ratio, expect,
                      cases[i].c);
                aim_wfn_destroy(wh);
            }
            remove(h5);
        }
    }
    CHECK(aim_wfn_speed_of_light(NULL) == 0.0, "aim_wfn_speed_of_light(NULL)");
    /* a boost faster than the declared c is refused, however slow it is against aim's own c */
    {
        double c = 100.0;
        char *file = with_declared_c(plain, &c);
        CHECK(file && write_text(wfx1, file), "write the WFX with c = 100");
        free(file);
        int32_t st = AIM_OK;
        aim_wfn *w = aim_wfn_load_file(wfx1, NULL, NULL, NULL, &st);
        double ratio = NAN;
        CHECK(w != NULL && boosted_ratio(w, 120.0, &ratio) == AIM_ERR_RANGE,
              "a frame velocity of 120 against a declared c of 100 must be refused");
        aim_wfn_destroy(w);
    }
    free(plain);
    remove(wfx0);
    remove(wfx1);
    remove(wfx2);
}

/* ------------------------------------------------------------------------------------------------------------- */
/* 5. Which speed of light is assumed, and the notice                                                             */
/* ------------------------------------------------------------------------------------------------------------- */

static int declaration_of(const char *text, int32_t *relativistic, int32_t *declared, double *c)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s/test_constants_declaration.wfx", AIM_BINARY_DIR);
    if (!write_text(path, text)) return AIM_ERR_IO;
    *relativistic = *declared = -1;
    *c = 0.0;
    int32_t rc = aim_wfx_speed_of_light(path, relativistic, declared, c);
    remove(path);
    return rc;
}

#if !defined(_WIN32) && defined(AIM_CLI_BIN_PATH)
/* Output (stdout and stderr) of a command, and how many times the notice occurs in it */
static int count_notices(const char *command, const char *must_contain, int *has_text)
{
    char cmd[4096];
    snprintf(cmd, sizeof(cmd), "%s 2>&1", command);
    FILE *p = popen(cmd, "r");
    if (!p) return -1;
    char line[4096];
    int n = 0;
    *has_text = 0;
    while (fgets(line, sizeof(line), p)) {
        if (strstr(line, "NOTICE [SPEED OF LIGHT]")) ++n;
        if (must_contain && strstr(line, must_contain)) *has_text = 1;
    }
    pclose(p);
    return n;
}
#endif

static void test_speed_of_light_declaration(void)
{
    static const struct {
        const char *label, *text;
        int32_t rc, relativistic, declared;
        double c; /* 0: aim's AIM_C_AU */
    } cases[] = {
        {"nonrelativistic, nothing declared", "<Number of Nuclei>\n 1\n</Number of Nuclei>\n", AIM_OK, 0, 0, 0.0},
        {"nonrelativistic, <Speed of Light au> 100", "<Speed of Light au>\n 100.0\n</Speed of Light au>\n", AIM_OK, 0, 1, 100.0},
        {"relativistic, Hamiltonian without c", "<Relativistic Hamiltonian>\n 4C-DC\n</Relativistic Hamiltonian>\n", AIM_OK, 1, 0, 0.0},
        {"relativistic, spinor blocks only", "<Relativistic 4c and X2C Spinor Blocks>\n</Relativistic 4c and X2C Spinor Blocks>\n",
         AIM_OK, 1, 0, 0.0},
        {"relativistic, c in the Hamiltonian header", "<Relativistic Hamiltonian>\n 4C-DC 10.0\n</Relativistic Hamiltonian>\n",
         AIM_OK, 1, 1, 10.0},
        {"relativistic, c in its own tag", "<Relativistic Hamiltonian>\n 4C-DC\n</Relativistic Hamiltonian>\n"
         "<Speed of Light au>\n 12.5\n</Speed of Light au>\n", AIM_OK, 1, 1, 12.5},
        {"relativistic, both forms agree", "<Relativistic Hamiltonian>\n 4C-DC 10.0\n</Relativistic Hamiltonian>\n"
         "<Speed of Light au>\n 10\n</Speed of Light au>\n", AIM_OK, 1, 1, 10.0},
        {"relativistic, the two forms disagree", "<Relativistic Hamiltonian>\n 4C-DC 10.0\n</Relativistic Hamiltonian>\n"
         "<Speed of Light au>\n 11\n</Speed of Light au>\n", AIM_ERR_PARSE, -1, -1, 0.0},
        {"relativistic, a speed that is not positive", "<Relativistic Hamiltonian>\n 4C-DC -5\n</Relativistic Hamiltonian>\n",
         AIM_ERR_PARSE, -1, -1, 0.0},
    };
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        int32_t rel, dec;
        double c;
        int32_t rc = declaration_of(cases[i].text, &rel, &dec, &c);
        double want = cases[i].c > 0.0 ? cases[i].c : AIM_C_AU;
        CHECK(rc == cases[i].rc, "[%s] status %d, expected %d", cases[i].label, (int)rc, (int)cases[i].rc);
        if (rc == AIM_OK)
            CHECK(rel == cases[i].relativistic && dec == cases[i].declared && c == want,
                  "[%s] relativistic %d declared %d c %.17g, expected %d %d %.17g", cases[i].label, (int)rel, (int)dec,
                  c, (int)cases[i].relativistic, (int)cases[i].declared, want);
    }
    int32_t rel = 0, dec = 0;
    double c = 0.0;
    CHECK(aim_wfx_speed_of_light(AIM_BINARY_DIR "/no_such_file.wfx", &rel, &dec, &c) != AIM_OK, "a missing file is an error");
    CHECK(aim_wfx_speed_of_light(NULL, &rel, &dec, &c) == AIM_ERR_ARG, "a NULL path is refused");

    /* A four-component file of a host: with its tag, then without it. The aimh5 made from the tagless file records
     * the value that aim used, so it declares it. */
    char fixture[1024], tagless[1024], h5[1024];
    snprintf(fixture, sizeof(fixture), "%s/tests/data/tilted_gaussian_pair_4c.wfx", AIM_SOURCE_DIR);
    snprintf(tagless, sizeof(tagless), "%s/test_constants_tagless_4c.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_constants_tagless_4c.aimh5", AIM_BINARY_DIR);
    char *text = read_text(fixture, NULL);
    CHECK(text != NULL, "read %s", fixture);
    if (!text) return;
    CHECK(aim_wfx_speed_of_light(fixture, &rel, &dec, &c) == AIM_OK && rel == 1 && dec == 1 && c == 137.035999084, /* host-declared */
          "the DIRAC-style fixture declares its c: relativistic %d declared %d c %.12f", (int)rel, (int)dec, c);
    char *plain = with_declared_c(text, NULL);
    free(text);
    CHECK(plain != NULL && write_text(tagless, plain), "write the tagless four-component file");
    free(plain);
    CHECK(aim_wfx_speed_of_light(tagless, &rel, &dec, &c) == AIM_OK && rel == 1 && dec == 0 && c == AIM_C_AU,
          "the tagless four-component file is relativistic, declares nothing and takes AIM_C_AU: %d %d %.12f", (int)rel,
          (int)dec, c);
    if (aim_has_hdf5()) {
        remove(h5);
        CHECK(aim_wfx_to_h5(tagless, h5) == AIM_OK, "convert the tagless file to aimh5");
        CHECK(aim_wfx_speed_of_light(h5, &rel, &dec, &c) == AIM_OK && rel == 1 && dec == 1 && c == AIM_C_AU,
              "the aimh5 records the c that was used: %d %d %.12f", (int)rel, (int)dec, c);
        remove(h5);
    }
#if !defined(_WIN32) && defined(AIM_CLI_BIN_PATH)
    {
        char expect[64], cmd[4096], scalar[1024];
        snprintf(expect, sizeof(expect), "c = %.9f", AIM_C_AU);
        int has = 0;
        snprintf(cmd, sizeof(cmd), "\"%s\" inspect \"%s\"", AIM_CLI_BIN_PATH, tagless);
        int n = count_notices(cmd, expect, &has);
        CHECK(n == 1 && has, "aim inspect of a tagless relativistic file prints one notice naming %s (%d notices, text %d)", expect, n, has);
        if (aim_has_hdf5()) {
            snprintf(cmd, sizeof(cmd), "\"%s\" verify \"%s\"", AIM_CLI_BIN_PATH, tagless);
            n = count_notices(cmd, expect, &has);
            CHECK(n == 1 && has, "aim verify of a tagless relativistic file prints one notice naming %s (%d notices, text %d)", expect, n, has);
        } else {
            aim_test_skip("aim verify of WFX input needs HDF5 (libaim built without HDF5)");
        }
        snprintf(cmd, sizeof(cmd), "\"%s\" inspect \"%s\"", AIM_CLI_BIN_PATH, fixture);
        n = count_notices(cmd, expect, &has);
        CHECK(n == 0, "aim inspect of a file that declares c prints no notice (%d)", n);
        /* a nonrelativistic file needs none */
        snprintf(scalar, sizeof(scalar), "%s/tests/data/h2o_rhf_631gs.wfx", AIM_SOURCE_DIR);
        snprintf(cmd, sizeof(cmd), "\"%s\" inspect \"%s\"", AIM_CLI_BIN_PATH, scalar);
        n = count_notices(cmd, expect, &has);
        CHECK(n == 0, "aim inspect of a nonrelativistic file prints no notice (%d)", n);
    }
#endif
    remove(tagless);
}

int main(void)
{
    test_table();
    test_conventions_table();
    test_no_second_copy();
    test_declared_speed_of_light();
    test_speed_of_light_declaration();
    if (g_fails) {
        fprintf(stderr, "test_constants: %d FAILURES\n", g_fails);
        return EXIT_FAILURE;
    }
    printf("test_constants: all gates passed (%zu constants, CODATA %d)\n", N_ROWS, AIM_CODATA_EDITION);
    return aim_test_status(EXIT_SUCCESS);
}
