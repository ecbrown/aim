/*
 * test_x2c_operator_audit.c -- the X2C one-electron operator a host names, and what the audit says about it
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * A "2C-X2C" label covers the one-electron decoupling of the whole molecule, atom-local corrections added to the
 * nonrelativistic molecular Hamiltonian, and several screenings of the spin-orbit term: different operators. The host
 * names the one it solved with in <AIM One-Electron Operator> (CONVENTIONS.md 4.11.15), and aim verify --audit says
 * what it read. tests/data/hehp_x2c_onee_alh.wfx is a ChronusQ export of HeH+ (2CHF, STO-3G, X2CTYPE=ONEE with the atomic
 * ALH decoupling and the Boettger SNSO screening, R = 1.0 bohr) with its native energy manifest, as ChronusQ wrote it.
 *
 * What the audit must do with it (HOST_SYNC_SPEC.md):
 *   - name the operator and leave the one-electron term unresolved by name (native_terms_reason=
 *     host_one_electron_operator_x2c_not_evaluated), never compare it with a Dirac one-electron energy, never pass;
 *   - still compare the repulsion of the nuclei, which needs no electron density, so that a wrong value fails;
 *   - refuse the regional partition of this operator by name (bie_reason=x2c_operator_not_partitionable);
 *   - read the record whole or refuse the file: an unknown key, a repeated key, a value outside the vocabulary of
 *     version 1, a decoupling that is atom-local with a global picture change, a block given twice or never closed.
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

#define FIXTURE AIM_SOURCE_DIR "/tests/data/hehp_x2c_onee_alh.wfx"
#define RECORD_OPEN "<AIM One-Electron Operator>"
#define RECORD_CLOSE "</AIM One-Electron Operator>"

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

static int write_text(const char *path, const char *text)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fputs(text, fp);
    return fclose(fp) == 0;
}

/* The text without the element open..close, tags included; the input is freed */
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

/* Text inserted before the first occurrence of marker; the input is freed */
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

/* The text of one line of the record replaced in the fixture: "KEY old" -> "KEY new"; the input is freed */
static char *change_record_line(char *text, const char *line, const char *replacement)
{
    char *rec = text ? strstr(text, RECORD_OPEN) : NULL;
    char *at = rec ? strstr(rec, line) : NULL;
    if (!at) { free(text); return NULL; }
    char *out = (char *)calloc(strlen(text) + strlen(replacement) + 1u, 1u);
    if (!out) { free(text); return NULL; }
    memcpy(out, text, (size_t)(at - text));
    strcat(out, replacement);
    strcat(out, at + strlen(line));
    free(text);
    return out;
}

static void path_in_build(char *out, size_t cap, const char *name)
{
    snprintf(out, cap, "%s/test_x2c_operator_%s", AIM_BINARY_DIR, name);
}

/* The status of converting a WFX text to AIM-H5 (the record is read whole or the file is refused) */
static int32_t convert_text(const char *tag, const char *text, char *h5_out, size_t h5_cap)
{
    char wfx[1024];
    path_in_build(wfx, sizeof(wfx), tag);
    strncat(wfx, ".wfx", sizeof(wfx) - strlen(wfx) - 1u);
    path_in_build(h5_out, h5_cap, tag);
    strncat(h5_out, ".aimh5", h5_cap - strlen(h5_out) - 1u);
    remove(h5_out);
    if (!text || !write_text(wfx, text)) return AIM_ERR_IO;
    const int32_t rc = aim_convert_container(wfx, h5_out);
    remove(wfx);
    return rc;
}

static void test_record_round_trip(void)
{
    char h5[1024], wfx_back[1024], h5_again[1024];
    char *text = read_text(FIXTURE);
    CHECK(text != NULL, "the fixture is readable");
    if (!text) return;
    const int32_t rc = convert_text("roundtrip", text, h5, sizeof(h5));
    if (rc == AIM_ERR_UNSUPPORTED) {
        aim_test_skip("no HDF5 in this build: the container route is not exercised");
        free(text);
        return;
    }
    CHECK(rc == AIM_OK, "convert the fixture to AIM-H5, status %d: %s", (int)rc, aim_last_error_detail());
    aim_one_electron_operator rec;
    CHECK(aim_h5_read_one_electron_operator(h5, &rec) == AIM_OK, "the record is read from the container");
    CHECK(rec.version == 1 && strcmp(rec.kind, "X2C_ONE_ELECTRON") == 0, "version %d kind %s", (int)rec.version, rec.kind);
    CHECK(strcmp(rec.decoupling, "ALH") == 0, "decoupling %s", rec.decoupling);
    CHECK(rec.global_picture_change == 0, "an atom-local decoupling has no global picture change");
    CHECK(strcmp(rec.spin_orbit_screening, "SNSO_BOETTGER") == 0, "screening %s", rec.spin_orbit_screening);
    CHECK(strcmp(rec.nuclear_model, "GAUSSIAN") == 0 || strcmp(rec.nuclear_model, "POINT") == 0, "nuclear model %s",
          rec.nuclear_model);
    CHECK(rec.c_au > 100.0 && rec.c_au < 200.0, "c_au %.10g", rec.c_au);
    CHECK(rec.rest_mass_subtracted == 1 && rec.complete == 1, "rest mass %d complete %d", (int)rec.rest_mass_subtracted,
          (int)rec.complete);
    CHECK(strcmp(rec.two_electron_operator, "NONRELATIVISTIC_COULOMB") == 0 &&
          strcmp(rec.two_electron_picture_change, "NONE") == 0, "two-electron operator %s picture change %s",
          rec.two_electron_operator, rec.two_electron_picture_change);
    CHECK(strcmp(rec.operator_match, "HOST_DECLARED") == 0, "the match is the host's declaration: %s", rec.operator_match);
    CHECK(rec.matrix_basis_id[0] == '\0' && rec.matrix_form[0] == '\0', "no operator matrix is named");

    /* the AIM-H5 container written back to a WFX carries the same block, and that WFX converts to the same record */
    path_in_build(wfx_back, sizeof(wfx_back), "roundtrip_back.wfx");
    CHECK(aim_convert_container(h5, wfx_back) == AIM_OK, "convert the container back to a WFX");
    char *back = read_text(wfx_back);
    CHECK(back != NULL && strstr(back, RECORD_OPEN) != NULL && strstr(back, RECORD_CLOSE) != NULL,
          "the WFX written from the container carries the record");
    if (back) {
        const char *a = strstr(text, RECORD_OPEN), *b = strstr(back, RECORD_OPEN);
        const char *ae = a ? strstr(a, RECORD_CLOSE) : NULL, *be = b ? strstr(b, RECORD_CLOSE) : NULL;
        CHECK(a && b && ae && be && (ae - a) == (be - b) && memcmp(a, b, (size_t)(ae - a)) == 0,
              "the block is emitted as it was stored");
        path_in_build(h5_again, sizeof(h5_again), "roundtrip_again.aimh5");
        remove(h5_again);
        CHECK(aim_convert_container(wfx_back, h5_again) == AIM_OK, "convert the written WFX once more");
        aim_one_electron_operator rec2;
        CHECK(aim_h5_read_one_electron_operator(h5_again, &rec2) == AIM_OK && memcmp(&rec, &rec2, sizeof(rec)) == 0,
              "the record survives WFX to AIM-H5 to WFX to AIM-H5 unchanged");
        remove(h5_again);
    }
    free(back);
    remove(wfx_back);
    remove(h5);

    /* a file that names no operator declares none */
    char *plain = drop_block(read_text(FIXTURE), RECORD_OPEN, RECORD_CLOSE);
    CHECK(plain != NULL, "the record can be dropped from the fixture");
    if (plain) {
        CHECK(convert_text("plain", plain, h5, sizeof(h5)) == AIM_OK, "a file without the record converts");
        CHECK(aim_h5_read_one_electron_operator(h5, &rec) == AIM_ERR_UNSUPPORTED, "no record: AIM_ERR_UNSUPPORTED");
        remove(h5);
    }
    free(plain);
    free(text);
}

/* Each variant is refused whole, with the line named: a skipped record reads as an operator the host never described */
static void test_record_is_read_whole_or_refused(void)
{
    static const struct { const char *tag, *line, *replacement, *named; } edits[] = {
        {"key", "DECOUPLING ALH", "DECOUPLING ALH\nDECOUPLER ALH", "unknown key"},
        {"twice", "DECOUPLING ALH", "DECOUPLING ALH\nDECOUPLING ALH", "given twice"},
        {"decoupling", "DECOUPLING ALH", "DECOUPLING XYZ", "invalid DECOUPLING"},
        {"screening", "SPIN_ORBIT_SCREENING SNSO_BOETTGER", "SPIN_ORBIT_SCREENING SNSO_OTHER", "invalid SPIN_ORBIT_SCREENING"},
        {"version", "VERSION 1", "VERSION 2", "invalid VERSION"},
        {"flag", "COMPLETE 1", "COMPLETE 2", "invalid COMPLETE"},
        {"global", "GLOBAL_PICTURE_CHANGE 0", "GLOBAL_PICTURE_CHANGE 1", "GLOBAL_PICTURE_CHANGE 1"},
        {"matrix", "COMPLETE 1", "COMPLETE 1\nMATRIX_BASIS_ID chronusq_electron_ao", "MATRIX_BASIS_ID and MATRIX_FORM"},
        {"required", "REST_MASS_SUBTRACTED 1\n", "", "required field REST_MASS_SUBTRACTED"},
    };
    char *fixture = read_text(FIXTURE);
    CHECK(fixture != NULL, "the fixture is readable");
    if (!fixture) return;
    for (size_t i = 0; i < sizeof(edits) / sizeof(edits[0]); ++i) {
        char h5[1024];
        char *variant = change_record_line(strdup(fixture), edits[i].line, edits[i].replacement);
        CHECK(variant != NULL, "%s: the variant is made", edits[i].tag);
        if (!variant) continue;
        const int32_t rc = convert_text(edits[i].tag, variant, h5, sizeof(h5));
        if (rc == AIM_ERR_UNSUPPORTED) {
            aim_test_skip("no HDF5 in this build: the record is not read through a container");
            free(variant);
            break;
        }
        CHECK(rc == AIM_ERR_PARSE, "%s: refused as AIM_ERR_PARSE, status %d", edits[i].tag, (int)rc);
        CHECK(strstr(aim_last_error_detail(), "AIM One-Electron Operator") != NULL,
              "%s: the detail names the record: \"%s\"", edits[i].tag, aim_last_error_detail());
        CHECK(strstr(aim_last_error_detail(), edits[i].named) != NULL,
              "%s: the detail says \"%s\": \"%s\"", edits[i].tag, edits[i].named, aim_last_error_detail());
        remove(h5);
        free(variant);
    }
    /* a block given twice, and one never closed */
    char h5[1024];
    char *twice = insert_before(strdup(fixture), RECORD_OPEN, RECORD_OPEN "\nVERSION 1\n" RECORD_CLOSE "\n");
    CHECK(twice != NULL, "the doubled block is made");
    if (twice) {
        const int32_t rc = convert_text("block_twice", twice, h5, sizeof(h5));
        if (rc != AIM_ERR_UNSUPPORTED) CHECK(rc == AIM_ERR_PARSE, "a block given twice is refused, status %d", (int)rc);
        remove(h5);
    }
    free(twice);
    char *unclosed = strdup(fixture);
    char *close_tag = unclosed ? strstr(unclosed, RECORD_CLOSE) : NULL;
    CHECK(close_tag != NULL, "the closing tag is found");
    if (close_tag) {
        close_tag[2] = 'X'; /* </AIM ... -> </XIM ...: the block is never closed */
        const int32_t rc = convert_text("block_open", unclosed, h5, sizeof(h5));
        if (rc != AIM_ERR_UNSUPPORTED) CHECK(rc == AIM_ERR_PARSE, "a block never closed is refused, status %d", (int)rc);
        remove(h5);
    }
    free(unclosed);
    free(fixture);
}

#ifdef AIM_CLI_BIN_PATH
/* One command, its output, and its exit status */
static char *run_command(const char *cmd, int *status_out)
{
    FILE *fp = popen(cmd, "r");
    if (!fp) return NULL;
    size_t cap = 1u << 16, n = 0;
    char *out = (char *)calloc(cap, 1);
    while (out) {
        const size_t got = fread(out + n, 1, cap - n - 1u, fp);
        n += got;
        if (got == 0) break;
        if (n + 1u >= cap) {
            char *bigger = (char *)realloc(out, cap * 2u);
            if (!bigger) break;
            out = bigger;
            memset(out + cap, 0, cap);
            cap *= 2u;
        }
    }
    const int st = pclose(fp);
#ifndef _WIN32
    if (status_out) *status_out = WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#else
    if (status_out) *status_out = st;
#endif
    return out;
}

/* The audit line of a WFX text: aim run to a container, aim verify --audit of it */
static char *audit_text(const char *tag, const char *text, int *status_out)
{
    char wfx[1024], h5[1024], cmd[4096];
    path_in_build(wfx, sizeof(wfx), tag);
    strncat(wfx, "_cli.wfx", sizeof(wfx) - strlen(wfx) - 1u);
    path_in_build(h5, sizeof(h5), tag);
    strncat(h5, "_cli.aimh5", sizeof(h5) - strlen(h5) - 1u);
    remove(h5);
    if (!write_text(wfx, text)) return NULL;
    snprintf(cmd, sizeof(cmd), "\"%s\" run \"%s\" --aimh5 \"%s\" --bie auto --cpus 2 -q 2>&1", AIM_CLI_BIN_PATH, wfx, h5);
    int run_status = 0;
    char *run_out = run_command(cmd, &run_status);
    free(run_out);
    snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\" 2>&1", AIM_CLI_BIN_PATH, h5);
    char *out = run_command(cmd, status_out);
    remove(wfx);
    remove(h5);
    return out;
}

static const char *audit_line(const char *out)
{
    const char *a = out ? strstr(out, "AUDIT ") : NULL;
    return a;
}

/* The value of the token key= in the audit line, copied into buf; 0 when absent */
static int token_value(const char *line, const char *key, char *buf, size_t cap)
{
    char want[96];
    snprintf(want, sizeof(want), " %s=", key);
    const char *at = line ? strstr(line, want) : NULL;
    if (!at) return 0;
    at += strlen(want);
    size_t n = 0;
    while (at[n] && at[n] != ' ' && at[n] != '\n' && n + 1u < cap) { buf[n] = at[n]; ++n; }
    buf[n] = '\0';
    return 1;
}

static void test_audit_names_the_operator(void)
{
    char *text = read_text(FIXTURE);
    CHECK(text != NULL, "the fixture is readable");
    if (!text) return;
    int status = -1;
    char *out = audit_text("audit", text, &status);
    const char *line = audit_line(out);
    CHECK(line != NULL, "an AUDIT line is printed:\n%s", out ? out : "(no output)");
    if (line) {
        char v[256];
        CHECK(strstr(line, " status=partial") != NULL && strstr(line, " status=passed") == NULL,
              "an X2C operator is partial and never passed:\n%s", line);
        CHECK(status == 0, "partial exits 0, status %d", status);
        CHECK(token_value(line, "x2c_decoupling", v, sizeof(v)) && strcmp(v, "ALH") == 0, "the decoupling is named");
        CHECK(token_value(line, "x2c_global_picture_change", v, sizeof(v)) && strcmp(v, "0") == 0,
              "the atom-local decoupling has no global picture change");
        CHECK(token_value(line, "x2c_spin_orbit_screening", v, sizeof(v)) && strcmp(v, "SNSO_BOETTGER") == 0,
              "the screening of the spin-orbit term is named");
        CHECK(token_value(line, "x2c_nuclear_model", v, sizeof(v)), "the nuclear model is named");
        CHECK(token_value(line, "x2c_two_electron_picture_change", v, sizeof(v)) && strcmp(v, "NONE") == 0,
              "the two-electron picture change is named");
        CHECK(token_value(line, "native_terms_reason", v, sizeof(v)) &&
              strstr(v, "host_one_electron_operator_x2c_not_evaluated") != NULL, "the reason names the family: %s", v);
        CHECK(token_value(line, "native_terms", v, sizeof(v)) && strcmp(v, "unresolved") == 0, "native_terms=%s", v);
        CHECK(token_value(line, "dE_nuclear_repulsion", v, sizeof(v)) && fabs(strtod(v, NULL)) <= 1e-9,
              "the repulsion of the nuclei is compared and agrees: %s", v);
        CHECK(token_value(line, "native_terms_aim_unavailable", v, sizeof(v)) && strstr(v, "one_electron") != NULL &&
              strstr(v, "nuclear_repulsion") == NULL, "the repulsion is no longer unavailable: %s", v);
        CHECK(token_value(line, "dE_one_electron", v, sizeof(v)) == 0,
              "the X2C one-electron term is never compared with a Dirac one-electron energy");
        CHECK(token_value(line, "bie_reason", v, sizeof(v)) && strcmp(v, "x2c_operator_not_partitionable") == 0,
              "the regional partition of this operator is refused by name: %s", v);
        CHECK(token_value(line, "unresolved", v, sizeof(v)) && strstr(v, "x2c_operator_not_partitionable") != NULL &&
              strstr(v, "host_one_electron_operator_x2c_not_evaluated") != NULL, "unresolved=%s", v);
    }
    free(out);

    /* negative control: a repulsion of the nuclei shifted by 1e-4 hartree fails, with exit status 1 */
    char *shifted = text;
    {
        char *a = strstr(shifted, "\n nuclear_repulsion "); /* the term, not the word in the IDENTITY line */
        CHECK(a != NULL, "the fixture's manifest has a nuclear repulsion");
        if (a) {
            a += strlen("\n nuclear_repulsion ");
            char *end = NULL;
            const double v = strtod(a, &end);
            char value[64];
            snprintf(value, sizeof(value), "%.17e", v + 1e-4);
            char *tail = strdup(end);
            char *rest = tail;
            const size_t head = (size_t)(a - shifted);
            char *edited = (char *)calloc(strlen(shifted) + 64u, 1u);
            memcpy(edited, shifted, head);
            strcat(edited, value);
            strcat(edited, rest);
            free(tail);
            free(shifted);
            shifted = edited;
        }
    }
    out = audit_text("audit_shifted", shifted, &status);
    line = audit_line(out);
    CHECK(line != NULL, "an AUDIT line is printed for the shifted manifest");
    if (line) {
        char v[256];
        CHECK(token_value(line, "native_terms", v, sizeof(v)) && strcmp(v, "failed") == 0, "native_terms=%s", v);
        CHECK(strstr(line, " status=failed") != NULL && status == 1, "failed exits 1, status %d:\n%s", status, line);
    }
    free(out);
    free(shifted);

    /* the label alone (no record) still names the family, and prints no variant it was never told */
    char *labelled = drop_block(read_text(FIXTURE), RECORD_OPEN, RECORD_CLOSE);
    out = labelled ? audit_text("audit_label", labelled, &status) : NULL;
    line = audit_line(out);
    CHECK(line != NULL, "an AUDIT line is printed without the record");
    if (line) {
        char v[256];
        CHECK(strstr(line, " x2c_decoupling=") == NULL, "no variant is claimed without the record");
        CHECK(token_value(line, "native_terms_reason", v, sizeof(v)) &&
              strstr(v, "host_one_electron_operator_x2c_not_evaluated") != NULL, "the label names the family: %s", v);
        CHECK(strstr(line, " status=partial") != NULL, "partial without the record as well");
    }
    free(out);
    free(labelled);
}
#endif

int main(void)
{
    char *fixture = read_text(FIXTURE);
    if (!fixture) {
        aim_test_skip("the X2C fixture tests/data/hehp_x2c_onee_alh.wfx is not there");
        return aim_test_status(0);
    }
    free(fixture);
    test_record_round_trip();
    test_record_is_read_whole_or_refused();
#ifdef AIM_CLI_BIN_PATH
    test_audit_names_the_operator();
#endif
    if (g_fail) return 1;
    printf("PASS: the X2C one-electron operator is read whole, named in the audit, and refused where malformed\n");
    return aim_test_status(0);
}
