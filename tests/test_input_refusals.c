/*
 * test_input_refusals.c -- an input file is read as the object it describes, or refused with the field named
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * The static bug hunt corrupted real host files and found inputs that loaded as a different object with rc 0
 * (RELEASE_BLOCKERS; bughunt/static/REPORT.md section 1). Each case here is one of its reproducers: the file is
 * refused, AIM_ERR_PARSE, and aim_last_error_detail names the block and what is wrong.
 *   B34  the host operator records (integral classes, small-small model and its energy, small-component charges) and
 *        the energy manifest, malformed or duplicated, were dropped and the file converted; STATE and IDENTITY were cut
 *   B35  a hexadecimal float (0x10) in a numeric block is not a number: strtod read it as 16.0
 *   B36  a block that appears twice: the first was used and the second ignored
 *   B37  EDF arrays with a missing or zero <Number of EDF Primitives>: the ECP core density was dropped
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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

static char *read_text(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    char *buf = (char *)calloc(1u << 20, 1u);
    const size_t n = buf ? fread(buf, 1u, (1u << 20) - 1u, fp) : 0;
    fclose(fp);
    if (!buf || n == 0) { free(buf); return NULL; }
    return buf;
}

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fputs(text, fp);
    return fclose(fp) == 0;
}

/* The text with the first token of the block <tag> replaced; the input is freed */
static char *set_first_token(char *text, const char *tag, const char *token)
{
    char open[160];
    snprintf(open, sizeof(open), "<%s>", tag);
    char *a = text ? strstr(text, open) : NULL;
    if (!a) { free(text); return NULL; }
    a += strlen(open);
    while (*a && (*a == ' ' || *a == '\n' || *a == '\t' || *a == '\r')) ++a;
    char *b = a;
    while (*b && *b != ' ' && *b != '\n' && *b != '\t' && *b != '\r' && *b != '<') ++b;
    char *out = (char *)calloc(strlen(text) + strlen(token) + 1u, 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(a - text));
    strcat(out, token);
    strcat(out, b);
    free(text);
    return out;
}

/* The text with the block <tag> ... </tag> followed by a copy of it with the given inner text; the input is freed */
static char *duplicate_block(char *text, const char *tag, const char *inner)
{
    char open[160], close[160];
    snprintf(open, sizeof(open), "<%s>", tag);
    snprintf(close, sizeof(close), "</%s>", tag);
    char *a = text ? strstr(text, open) : NULL;
    char *b = a ? strstr(a, close) : NULL;
    if (!b) { free(text); return NULL; }
    b += strlen(close);
    if (*b == '\n') ++b;
    char *out = (char *)calloc(strlen(text) + strlen(open) + strlen(close) + strlen(inner) + 8u, 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(b - text));
    strcat(out, open);
    strcat(out, "\n");
    strcat(out, inner);
    strcat(out, close);
    strcat(out, "\n");
    strcat(out, b);
    free(text);
    return out;
}

/* The text without the block <tag> ... </tag>; the input is freed */
static char *drop_block(char *text, const char *tag)
{
    char open[160], close[160];
    snprintf(open, sizeof(open), "<%s>", tag);
    snprintf(close, sizeof(close), "</%s>", tag);
    char *a = text ? strstr(text, open) : NULL;
    char *b = a ? strstr(a, close) : NULL;
    if (!b) { free(text); return NULL; }
    b += strlen(close);
    if (*b == '\n') ++b;
    char *out = (char *)calloc(strlen(text) + 1u, 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(a - text));
    strcat(out, b);
    free(text);
    return out;
}

/* Replace the whole inner text of a block; the input is freed */
static char *set_block(char *text, const char *tag, const char *inner)
{
    char open[160], close[160];
    snprintf(open, sizeof(open), "<%s>", tag);
    snprintf(close, sizeof(close), "</%s>", tag);
    char *a = text ? strstr(text, open) : NULL;
    char *b = a ? strstr(a, close) : NULL;
    if (!b) { free(text); return NULL; }
    a += strlen(open);
    char *out = (char *)calloc(strlen(text) + strlen(inner) + 4u, 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(a - text));
    strcat(out, inner);
    strcat(out, b);
    free(text);
    return out;
}

/* The text without the first occurrence of needle; the input is freed */
static char *drop_text(char *text, const char *needle)
{
    char *a = text ? strstr(text, needle) : NULL;
    if (!a) { free(text); return NULL; }
    memmove(a, a + strlen(needle), strlen(a + strlen(needle)) + 1u);
    return text;
}

/* The text with extra added before the end marker, or at the end of a file that has none; the input is freed */
static char *append_before_end(char *text, const char *extra)
{
    if (!text) return NULL;
    char *end = strstr(text, "<End of WFX File>");
    if (end) *end = '\0';
    char *out = (char *)calloc(strlen(text) + strlen(extra) + 32u, 1u);
    if (out) {
        strcpy(out, text);
        strcat(out, extra);
        if (end) strcat(out, "<End of WFX File>\n");
    }
    free(text);
    return out;
}


enum { LOAD_NONE = 0, LOAD_SCALAR = 1, LOAD_4C = 2 };

/* A file is refused: the loader (the scalar one, or the four-component one, when asked), the converter, and the detail
 * names what is wrong */
static void expect_refused(const char *what, char *text, int loader, const char *tag_in_detail, const char *reason)
{
    char wfx[1024], h5[1024];
    snprintf(wfx, sizeof(wfx), "%s/test_input_refusals.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_input_refusals.aimh5", AIM_BINARY_DIR);
    CHECK(text && write_text(wfx, text), "%s: write", what);
    free(text);
    if (loader == LOAD_SCALAR) {
        int32_t st = AIM_OK;
        aim_wfn *w = aim_wfn_load_file(wfx, NULL, NULL, NULL, &st);
        CHECK(w == NULL && st == AIM_ERR_PARSE, "%s: the loader refuses it (%d)", what, (int)st);
        const char *d = aim_last_error_detail();
        CHECK(strstr(d, tag_in_detail) != NULL && strstr(d, reason) != NULL, "%s: the loader's detail names the block: '%s'",
              what, d);
        aim_wfn_destroy(w);
    } else if (loader == LOAD_4C) {
        int32_t st = AIM_OK;
        aim_wfx_4c_density *dens = aim_wfx_4c_density_load_project_state(wfx, &st);
        CHECK(dens == NULL && st == AIM_ERR_PARSE, "%s: the four-component loader refuses it (%d)", what, (int)st);
        const char *d = aim_last_error_detail();
        CHECK(strstr(d, tag_in_detail) != NULL && strstr(d, reason) != NULL,
              "%s: the four-component loader's detail names the block: '%s'", what, d);
        aim_wfx_4c_density_destroy(dens);
    }
    remove(h5);
    const int32_t rc = aim_wfx_to_h5(wfx, h5);
    if (rc == AIM_ERR_UNSUPPORTED) { remove(wfx); return; } /* no HDF5 */
    const char *d = aim_last_error_detail();
    CHECK(rc == AIM_ERR_PARSE && strstr(d, tag_in_detail) != NULL && strstr(d, reason) != NULL,
          "%s: the converter refuses it with the block named (%d): '%s'", what, (int)rc, d);
    remove(h5);
    remove(wfx);
}

/* A file is read: the loader loads it and the converter converts it */
static void expect_accepted(const char *what, char *text, int loader)
{
    char wfx[1024], h5[1024];
    snprintf(wfx, sizeof(wfx), "%s/test_input_refusals.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_input_refusals.aimh5", AIM_BINARY_DIR);
    CHECK(text && write_text(wfx, text), "%s: write", what);
    free(text);
    if (loader == LOAD_4C) {
        int32_t st = AIM_OK;
        aim_wfx_4c_density *dens = aim_wfx_4c_density_load_project_state(wfx, &st);
        CHECK(dens != NULL, "%s: the four-component loader accepts it (%d): %s", what, (int)st, aim_last_error_detail());
        aim_wfx_4c_density_destroy(dens);
    } else {
        int32_t st = AIM_OK;
        aim_wfn *w = aim_wfn_load_file(wfx, NULL, NULL, NULL, &st);
        CHECK(w != NULL, "%s: the loader accepts it (%d): %s", what, (int)st, aim_last_error_detail());
        aim_wfn_destroy(w);
    }
    remove(h5);
    const int32_t rc = aim_wfx_to_h5(wfx, h5);
    CHECK(rc == AIM_OK || rc == AIM_ERR_UNSUPPORTED, "%s: the converter accepts it (%d): %s", what, (int)rc,
          aim_last_error_detail());
    remove(h5);
    remove(wfx);
}

static char *lih(void) { return read_text(AIM_SOURCE_DIR "/tests/data/lih_rhf_631gs.wfx"); }

/* B35: decimal numbers only */
static void test_hex_floats(void)
{
    static const char *const hex[] = {"0x10", "+0x10", "-0X1p4", "0x1.8p1", "0x0"};
    for (size_t i = 0; i < sizeof(hex) / sizeof(hex[0]); ++i) {
        char what[96];
        snprintf(what, sizeof(what), "coordinate %s", hex[i]);
        expect_refused(what, set_first_token(lih(), "Nuclear Cartesian Coordinates", hex[i]), LOAD_SCALAR,
                       "Nuclear Cartesian Coordinates", "decimal");
    }
    expect_refused("exponent 0x1p0", set_first_token(lih(), "Primitive Exponents", "0x1p0"), LOAD_SCALAR, "Primitive Exponents", "decimal");
    expect_refused("occupation 0x1", set_first_token(lih(), "Molecular Orbital Occupation Numbers", "0x1"), LOAD_SCALAR,
                   "Molecular Orbital Occupation Numbers", "decimal");
    /* the decimal forms of Fortran and C are still numbers */
    expect_accepted("0.0D+00", set_first_token(lih(), "Nuclear Cartesian Coordinates", "0.0D+00"), LOAD_SCALAR);
    expect_accepted("+0.0e0", set_first_token(lih(), "Nuclear Cartesian Coordinates", "+0.0e0"), LOAD_SCALAR);
    expect_accepted("0.", set_first_token(lih(), "Nuclear Cartesian Coordinates", "0."), LOAD_SCALAR);
    expect_accepted("-.0", set_first_token(lih(), "Nuclear Cartesian Coordinates", "-.0"), LOAD_SCALAR);
}

/* The first coordinate of the JSON of a converted file, or NAN when the file is refused or the text is not there */
static double converted_first_coordinate(char *text, int *converted, char **json_out)
{
    char wfx[1024], json[1024];
    snprintf(wfx, sizeof(wfx), "%s/test_input_refusals_spell.wfx", AIM_BINARY_DIR);
    snprintf(json, sizeof(json), "%s/test_input_refusals_spell.json", AIM_BINARY_DIR);
    *converted = 0;
    if (json_out) *json_out = NULL;
    if (!text || !write_text(wfx, text)) { free(text); return NAN; }
    free(text);
    remove(json);
    const int32_t rc = aim_convert_container(wfx, json);
    remove(wfx);
    if (rc != AIM_OK) { *converted = rc == AIM_ERR_UNSUPPORTED ? -1 : 0; return NAN; }
    char *j = read_text(json);
    remove(json);
    const char *at = j ? strstr(j, "\"atom_xyz\": [[") : NULL;
    const double v = at ? strtod(at + strlen("\"atom_xyz\": [["), NULL) : NAN;
    *converted = at != NULL;
    if (json_out) *json_out = j; else free(j);
    return v;
}

/* The JSON text without the line of the key (the container keeps the raw bytes of its source and their number) */
static void drop_json_line(char *json, const char *key)
{
    char *at = json ? strstr(json, key) : NULL;
    if (!at) return;
    char *line = at;
    while (line > json && line[-1] != '\n') --line;
    char *next = strchr(at, '\n');
    if (!next) { *line = '\0'; return; }
    memmove(line, next + 1, strlen(next + 1) + 1u);
}

/* B35: what a Fortran or a C writer prints as a decimal number is still a number, with the value it had, and a file with
 * Windows line endings is read as the same file */
static void test_decimal_spellings(void)
{
    static const struct { const char *token; double value; } spelling[] = {
        {"0.5", 0.5}, {"+0.5", 0.5}, {".5", 0.5}, {"+.5", 0.5}, {"5.E-01", 0.5}, {"5.0D-01", 0.5}, {"5.0d-01", 0.5},
        {"0.5E+00", 0.5}, {"0.5e0", 0.5}, {"50e-2", 0.5}, {"5.0D-1", 0.5}, {"-0.5", -0.5}, {"-.5E+00", -0.5},
        {"5.", 5.0}, {"1", 1.0}, {"+1", 1.0}, {"-0.0", 0.0}, {"1.0D+00", 1.0},
    };
    for (size_t i = 0; i < sizeof(spelling) / sizeof(spelling[0]); ++i) {
        int converted = 0;
        const double v = converted_first_coordinate(set_first_token(lih(), "Nuclear Cartesian Coordinates", spelling[i].token),
                                                    &converted, NULL);
        if (converted < 0) return; /* no HDF5 */
        CHECK(converted == 1 && v == spelling[i].value, "the spelling %s is the number %g (%g, converted %d)",
              spelling[i].token, spelling[i].value, v, converted);
    }
    /* the same file with CRLF line endings */
    char *lf = lih();
    char *crlf = lf ? (char *)calloc(2u * strlen(lf) + 1u, 1u) : NULL;
    CHECK(lf && crlf, "read the fixture");
    if (!lf || !crlf) { free(lf); free(crlf); return; }
    size_t n = 0;
    for (const char *p = lf; *p; ++p) {
        if (*p == '\n') crlf[n++] = '\r';
        crlf[n++] = *p;
    }
    int c1 = 0, c2 = 0;
    char *j1 = NULL, *j2 = NULL;
    (void)converted_first_coordinate(lf, &c1, &j1);
    (void)converted_first_coordinate(crlf, &c2, &j2);
    drop_json_line(j1, "\"source_hex\"");
    drop_json_line(j2, "\"source_hex\"");
    drop_json_line(j1, "\"source_size\"");
    drop_json_line(j2, "\"source_size\"");
    CHECK(c1 == 1 && c2 == 1 && j1 && j2 && strcmp(j1, j2) == 0, "a file with CRLF line endings is read as the same file");
    free(j1);
    free(j2);
}

/* B36: a block that appears twice is refused, the first is not used silently */
static void test_duplicate_blocks(void)
{
    expect_refused("a second <Nuclear Cartesian Coordinates>",
                   duplicate_block(lih(), "Nuclear Cartesian Coordinates", " 0.0 0.0 0.0\n 0.0 0.0 6.0\n"), LOAD_SCALAR,
                   "Nuclear Cartesian Coordinates", "twice");
    expect_refused("a second <Number of Electrons>", duplicate_block(lih(), "Number of Electrons", " 2\n"), LOAD_SCALAR, "Number of Electrons",
                   "twice");
    expect_refused("a second <Primitive Exponents>", duplicate_block(lih(), "Primitive Exponents", " 1.0\n"), LOAD_SCALAR, "Primitive Exponents",
                   "twice");
    expect_refused("a second <Molecular Orbital Occupation Numbers>",
                   duplicate_block(lih(), "Molecular Orbital Occupation Numbers", " 2.0\n"), LOAD_SCALAR,
                   "Molecular Orbital Occupation Numbers", "twice");
    expect_accepted("the file once", lih(), LOAD_SCALAR);

    /* the four-component loader and the converter refuse the same */
    expect_refused("a second <Nuclear Cartesian Coordinates> in a four-component file",
                   duplicate_block(read_text(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx"),
                                   "Nuclear Cartesian Coordinates", " 0.0 0.0 0.0 0.0 0.0 9.0\n"),
                   LOAD_4C, "Nuclear Cartesian Coordinates", "twice");
    expect_accepted("the four-component file once", read_text(AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx"), LOAD_4C);
}

/* B37: EDF arrays need their count */
static void test_edf_count(void)
{
    char *base = read_text(AIM_SOURCE_DIR "/tests/data/nah_ecp_pyscf.wfx");
    CHECK(base != NULL, "read the ECP fixture");
    if (!base) return;
    expect_accepted("the ECP export as written", read_text(AIM_SOURCE_DIR "/tests/data/nah_ecp_pyscf.wfx"), LOAD_SCALAR);
    expect_refused("EDF count 0 with the arrays", set_block(read_text(AIM_SOURCE_DIR "/tests/data/nah_ecp_pyscf.wfx"),
                                                             "Number of EDF Primitives", "\n 0\n"),
                   LOAD_SCALAR, "Number of EDF Primitives", "EDF");
    expect_refused("EDF arrays without the count", drop_block(read_text(AIM_SOURCE_DIR "/tests/data/nah_ecp_pyscf.wfx"),
                                                               "Number of EDF Primitives"),
                   LOAD_SCALAR, "Number of EDF Primitives", "EDF");
    expect_refused("EDF count short of the arrays", set_block(read_text(AIM_SOURCE_DIR "/tests/data/nah_ecp_pyscf.wfx"),
                                                               "Number of EDF Primitives", "\n 2\n"),
                   LOAD_SCALAR, "EDF Primitive", "EDF");
    free(base);
}

#ifdef AIM_HAVE_HDF5
/* /system/<name> of an AIM-H5 container: n doubles (or ints when is_int) into out; 1 when read */
static int read_system(const char *h5, const char *name, int is_int, size_t n, void *out)
{
    char path[160];
    snprintf(path, sizeof(path), "/system/%s", name);
    hid_t f = H5Fopen(h5, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) return 0;
    hid_t d = H5Dopen2(f, path, H5P_DEFAULT);
    int ok = d >= 0;
    if (ok) {
        hid_t sp = H5Dget_space(d);
        ok = sp >= 0 && (size_t)H5Sget_simple_extent_npoints(sp) == n &&
             H5Dread(d, is_int ? H5T_NATIVE_INT32 : H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) >= 0;
        if (sp >= 0) H5Sclose(sp);
        H5Dclose(d);
    }
    H5Fclose(f);
    return ok;
}
#endif

/* B34: the host operator records and the manifest are stored whole or refuse the file */
static void test_operator_records(void)
{
    const char *fixture = AIM_SOURCE_DIR "/tests/data/heh_levy_leblond_dirac.wfx"; /* HeH+: two nuclei, a DIRAC export */
    static const struct { const char *what; const char *block; const char *tag; const char *reason; } bad[] = {
        {"classes 1 0 2 0", "<AIM Two-Electron Integral Classes>\n 1 0 2 0\n</AIM Two-Electron Integral Classes>\n",
         "AIM Two-Electron Integral Classes", "0 or 1"},
        {"classes 1 0 x 0", "<AIM Two-Electron Integral Classes>\n 1 0 x 0\n</AIM Two-Electron Integral Classes>\n",
         "AIM Two-Electron Integral Classes", "four flags"},
        {"three classes", "<AIM Two-Electron Integral Classes>\n 1 0 1\n</AIM Two-Electron Integral Classes>\n",
         "AIM Two-Electron Integral Classes", "four flags"},
        {"five classes", "<AIM Two-Electron Integral Classes>\n 1 0 1 0 1\n</AIM Two-Electron Integral Classes>\n",
         "AIM Two-Electron Integral Classes", "after"},
        {"an empty model", "<AIM Small-Small Model>\n\n</AIM Small-Small Model>\n", "AIM Small-Small Model", "empty"},
        {"a 40-character model", "<AIM Small-Small Model>\n LVCORR_MULLIKEN_WITH_A_VERY_LONG_NAME_XXXX\n</AIM Small-Small Model>\n",
         "AIM Small-Small Model", "31"},
        {"two model names", "<AIM Small-Small Model>\n NONE ONECAP\n</AIM Small-Small Model>\n", "AIM Small-Small Model", "one name"},
        {"a model energy abc", "<AIM Small-Small Model Energy Hartree>\n abc\n</AIM Small-Small Model Energy Hartree>\n",
         "AIM Small-Small Model Energy Hartree", "finite number"},
        {"two model energies", "<AIM Small-Small Model Energy Hartree>\n -0.5 -0.25\n</AIM Small-Small Model Energy Hartree>\n",
         "AIM Small-Small Model Energy Hartree", "finite number"},
        {"charges 1.0 abc", "<AIM Small Component Atomic Charges>\n 1.0 abc\n</AIM Small Component Atomic Charges>\n",
         "AIM Small Component Atomic Charges", "2 finite numbers"},
        {"one charge for two nuclei", "<AIM Small Component Atomic Charges>\n 1.0\n</AIM Small Component Atomic Charges>\n",
         "AIM Small Component Atomic Charges", "2 finite numbers"},
        {"three charges for two nuclei", "<AIM Small Component Atomic Charges>\n 1.0 2.0 3.0\n</AIM Small Component Atomic Charges>\n",
         "AIM Small Component Atomic Charges", "2 finite numbers"},
        {"two integral-class blocks",
         "<AIM Two-Electron Integral Classes>\n 1 1 1 0\n</AIM Two-Electron Integral Classes>\n"
         "<AIM Two-Electron Integral Classes>\n 1 1 0 0\n</AIM Two-Electron Integral Classes>\n",
         "AIM Two-Electron Integral Classes", "twice"},
        {"two small-small model blocks",
         "<AIM Small-Small Model>\n NONE\n</AIM Small-Small Model>\n<AIM Small-Small Model>\n ONECAP\n</AIM Small-Small Model>\n",
         "AIM Small-Small Model", "twice"},
        {"a second manifest", "<AIM Native Energy Terms>\n STATE SCF\n total -2.0\n</AIM Native Energy Terms>\n",
         "AIM Native Energy Terms", "twice"},
    };
    for (size_t i = 0; i < sizeof(bad) / sizeof(bad[0]); ++i) {
        /* the fixture is a DIRAC export with a manifest and without the operator records; the four-component loader reads
         * the same records, and test_4c_native_operator.c refuses the same malformed forms there */
        expect_refused(bad[i].what, append_before_end(read_text(fixture), bad[i].block), LOAD_NONE, bad[i].tag, bad[i].reason);
    }
    expect_refused("a manifest never closed", drop_text(read_text(fixture), "</AIM Native Energy Terms>\n"), LOAD_NONE,
                   "AIM Native Energy Terms", "never closed");

    /* the well-formed records are read, and stored as written */
    static const char good_records[] =
        "<AIM Two-Electron Integral Classes>\n 1 1 1 0\n</AIM Two-Electron Integral Classes>\n"
        "<AIM Small-Small Model>\n LVCORR_MULLIKEN\n</AIM Small-Small Model>\n"
        "<AIM Small-Small Model Energy Hartree>\n -0.5\n</AIM Small-Small Model Energy Hartree>\n"
        "<AIM Small Component Atomic Charges>\n 1.0 2.0\n</AIM Small Component Atomic Charges>\n";
    expect_accepted("the well-formed operator records", append_before_end(read_text(fixture), good_records), LOAD_SCALAR);

    char wfx[1024], h5[1024];
    snprintf(wfx, sizeof(wfx), "%s/test_input_refusals_ops.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_input_refusals_ops.aimh5", AIM_BINARY_DIR);
    char *good = append_before_end(read_text(fixture), good_records);
    CHECK(good && write_text(wfx, good), "write the well-formed records");
    free(good);
    remove(h5);
    const int32_t rc = aim_wfx_to_h5(wfx, h5);
    if (rc != AIM_ERR_UNSUPPORTED) {
        CHECK(rc == AIM_OK, "the well-formed records convert (%d): %s", (int)rc, aim_last_error_detail());
#ifdef AIM_HAVE_HDF5
        int32_t cls[4] = {-1, -1, -1, -1};
        double e = NAN, q[2] = {NAN, NAN};
        CHECK(read_system(h5, "two_electron_integral_classes", 1, 4u, cls) && cls[0] == 1 && cls[1] == 1 && cls[2] == 1 && cls[3] == 0,
              "the integral classes are stored (%d %d %d %d)", (int)cls[0], (int)cls[1], (int)cls[2], (int)cls[3]);
        CHECK(read_system(h5, "small_small_model_energy_hartree", 0, 1u, &e) && e == -0.5, "the model energy is stored (%g)", e);
        CHECK(read_system(h5, "small_component_atomic_charges", 0, 2u, q) && q[0] == 1.0 && q[1] == 2.0,
              "the small-component charges are stored (%g %g)", q[0], q[1]);
#endif
    }
    remove(wfx);
    remove(h5);
}

/* B34: STATE and IDENTITY of the manifest are kept whole, in the container, through the reader, and back into a WFX */
static void test_manifest_labels(void)
{
    const char *fixture = AIM_SOURCE_DIR "/tests/data/heh_levy_leblond_dirac.wfx";
    char state[96], identity[400], block[1024];
    memset(state, 'S', 70);
    state[70] = '\0';
    memset(identity, 'I', 300);
    identity[300] = '\0';
    snprintf(block, sizeof(block), "\n STATE %s\n IDENTITY %s\n total -1.0\n", state, identity);
    char wfx[1024], h5[1024], back[1024];
    snprintf(wfx, sizeof(wfx), "%s/test_input_refusals_labels.wfx", AIM_BINARY_DIR);
    snprintf(h5, sizeof(h5), "%s/test_input_refusals_labels.aimh5", AIM_BINARY_DIR);
    snprintf(back, sizeof(back), "%s/test_input_refusals_labels_back.wfx", AIM_BINARY_DIR);
    char *text = set_block(read_text(fixture), "AIM Native Energy Terms", block);
    CHECK(text && write_text(wfx, text), "write the manifest with long labels");
    free(text);
    remove(h5);
    remove(back);
    int32_t rc = aim_wfx_to_h5(wfx, h5);
    if (rc != AIM_ERR_UNSUPPORTED) {
        CHECK(rc == AIM_OK, "convert the manifest with long labels (%d): %s", (int)rc, aim_last_error_detail());
        aim_native_energy_terms man;
        rc = aim_h5_read_native_energy_terms(h5, &man);
        CHECK(rc == AIM_OK && man.n_terms == 1 && strcmp(man.state, state) == 0 && strcmp(man.identity, identity) == 0,
              "STATE (%d characters) and IDENTITY (%d) are read whole (%d): STATE has %zu, IDENTITY has %zu", 70, 300, (int)rc,
              rc == AIM_OK ? strlen(man.state) : 0u, rc == AIM_OK ? strlen(man.identity) : 0u);
        if (rc == AIM_OK) aim_native_energy_terms_free(&man);
        rc = aim_h5_to_wfx(h5, back);
        CHECK(rc == AIM_OK, "the container converts back to a WFX (%d)", (int)rc);
        char *t = rc == AIM_OK ? read_text(back) : NULL;
        char want_state[128], want_identity[512];
        snprintf(want_state, sizeof(want_state), " STATE %s\n", state);
        snprintf(want_identity, sizeof(want_identity), " IDENTITY %s\n", identity);
        CHECK(t && strstr(t, want_state) != NULL && strstr(t, want_identity) != NULL,
              "the WFX written back has the STATE and IDENTITY lines whole");
        free(t);
    }
    remove(wfx);
    remove(h5);
    remove(back);
}

int main(void)
{
    test_hex_floats();
    test_decimal_spellings();
    test_duplicate_blocks();
    test_edf_count();
    test_operator_records();
    test_manifest_labels();
    if (g_fail) return 1;
    printf("PASS: input files are read as the object they describe or refused with the field named\n");
    return 0;
}
