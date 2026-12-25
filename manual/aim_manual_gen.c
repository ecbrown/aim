/*
 * aim_manual_gen.c — Pure ISO C17 Provenance Generator for AIM Manual,
 *                    Standalone Program Guides, Vector/3D Scenes, & CTest Oracle
 *
 * Strictly enforces the "no stale values" policy: every reported library version,
 * critical-point count, basin population, BIE/kinetic integral, selector table,
 * integral operator catalog, GASSCF active-space weight, and QC program table is
 * computed live by libaim alongside cryptographic SHA-256 digests of source specs.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_manual_sha256.h"

#define AIM_JSON_DECODE_STRING
#include "../src/aim_json_internal.h"

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

/* CMake creates output directories. All paths accepted here must fit
 * completely: hashing or writing a truncated path could bind another file. */
static int join_path(char *path, size_t size, const char *dir, const char *leaf)
{
    int n = snprintf(path, size, "%s/%s", dir, leaf);
    if (n >= 0 && (size_t)n < size) return 1;
    fprintf(stderr, "Manual path too long: %s/%s\n", dir, leaf);
    return 0;
}

static int same_digest(const char *a, const char *b, const char *leaf)
{
    char pa[4096], pb[4096], ha[65], hb[65];
    if (join_path(pa, sizeof(pa), a, leaf) && join_path(pb, sizeof(pb), b, leaf) &&
        aim_sha256_file_hex(pa, ha) == 0 && aim_sha256_file_hex(pb, hb) == 0 &&
        strcmp(ha, hb) == 0) return 1;
    fprintf(stderr, "Missing or stale manual output: %s/%s\n", b, leaf);
    return 0;
}

static void check_status(const char *name, int32_t status)
{
    if (status != AIM_OK) {
        fprintf(stderr, "Manual benchmark %s failed (status %d)\n", name, (int)status);
        exit(EXIT_FAILURE);
    }
}

static void fputs_adoc_cell(FILE *fp, const char *s)
{
    if (!s) return;
    for (const char *c = s; *c; ++c) {
        if (*c == '|') fputc('\\', fp);
        fputc(*c, fp);
    }
}

static void fputs_adoc_choices(FILE *fp, const char *s)
{
    if (!s) return;
    for (const char *c = s; *c; ++c) {
        if (*c == '|') fputs(" \\| ", fp);
        else fputc(*c, fp);
    }
}

/* The physical constants of include/aim/constants.h, as the table of record AIM_CONSTANTS_TABLE lists them */
typedef struct manual_constant {
    const char *macro;
    double      value;
    const char *symbol;
    const char *unit;
    int         kind;
    double      uncertainty;
} manual_constant;
#define MANUAL_CONSTANT_ROW(m, symbol, unit, kind, unc) {#m, (double)(m), symbol, unit, kind, unc},
static const manual_constant manual_constants[] = {AIM_CONSTANTS_TABLE(MANUAL_CONSTANT_ROW)};
#undef MANUAL_CONSTANT_ROW

/* The shortest decimal text that reads back as the same double */
static void shortest_double(double v, char *out, size_t cap)
{
    for (int digits = 6; digits <= 17; ++digits) {
        snprintf(out, cap, "%.*g", digits, v);
        if (strtod(out, NULL) == v) return;
    }
}

static void write_constants_table(FILE *ft)
{
    static const char *const kinds[3] = {"exact (SI)", "CODATA", "derived"};
    fprintf(ft, "\n[[tbl-physical-constants]]\n.Physical constants of `aim` (CODATA %d, `include/aim/constants.h`)\n"
                "[cols=\"2,2,4,2,2,2\",options=\"header\"]\n"
                "|===\n"
                "| Macro | Quantity | Value | Unit | Standard uncertainty | Kind\n",
            (int)AIM_CODATA_EDITION);
    for (size_t i = 0; i < sizeof(manual_constants) / sizeof(manual_constants[0]); ++i) {
        const manual_constant *k = &manual_constants[i];
        char value[64], unc[64];
        shortest_double(k->value, value, sizeof(value));
        if (k->kind == 1) snprintf(unc, sizeof(unc), "%.1e", k->uncertainty);
        else snprintf(unc, sizeof(unc), "%s", k->kind == 0 ? "exact" : "from the rows above");
        fprintf(ft, "| `%s` | `", k->macro);
        fputs_adoc_cell(ft, k->symbol);
        fprintf(ft, "` | `%s` | `", value);
        fputs_adoc_cell(ft, k->unit);
        fprintf(ft, "` | %s | %s\n", unc, kinds[k->kind >= 0 && k->kind <= 2 ? k->kind : 1]);
    }
    fprintf(ft, "|===\n");
}

static void close_output(FILE *fp, const char *path)
{
    int failed = ferror(fp);
    if (fclose(fp) != 0 || failed) {
        fprintf(stderr, "Failed writing %s\n", path);
        exit(EXIT_FAILURE);
    }
}

static int replace_generated_file(const char *temporary, const char *destination);

static int write_api_excerpt(const char *header_path, const char *output_path)
{
    static const char *const entries[] = {
        "aim_ctx_create", "aim_ctx_destroy", "aim_wfn_load_file",
        "aim_wfn_destroy", "aim_search_critical_points", "aim_integrate_density_basins"
    };
    FILE *header = fopen(header_path, "rb");
    if (!header) { perror(header_path); return 1; }
    if (fseek(header, 0, SEEK_END) != 0) { fclose(header); return 1; }
    long length = ftell(header);
    if (length < 0 || fseek(header, 0, SEEK_SET) != 0) { fclose(header); return 1; }
    size_t size = (size_t)length;
    if ((long)size != length || size == SIZE_MAX) { fclose(header); return 1; }
    char *contents = malloc(size + 1u);
    if (!contents) { fclose(header); return 1; }
    size_t got = fread(contents, 1u, size, header);
    int failed = ferror(header);
    if (fclose(header) != 0 || failed || got != size) {
        free(contents);
        fprintf(stderr, "Failed reading %s\n", header_path);
        return 1;
    }
    contents[size] = '\0';

    char temporary[4096];
    int path_length = snprintf(temporary, sizeof(temporary), "%s.new", output_path);
    if (path_length < 0 || (size_t)path_length >= sizeof(temporary)) {
        free(contents);
        fprintf(stderr, "Manual output path too long: %s\n", output_path);
        return 1;
    }
    FILE *out = fopen(temporary, "wb");
    if (!out) { perror(temporary); free(contents); return 1; }
    fputs("[source,c]\n----\n", out);
    const char *cursor = contents;
    for (size_t i = 0; i < sizeof(entries) / sizeof(entries[0]); ++i) {
        const char *declaration = NULL;
        const char *terminator = NULL;
        const char *scan = cursor;
        while ((scan = strstr(scan, "AIM_API")) != NULL) {
            const char *line_end = strchr(scan, '\n');
            if (!line_end) line_end = contents + size;
            const char *name = strstr(scan, entries[i]);
            if (name && name < line_end && name[strlen(entries[i])] == '(') {
                const char *semicolon = strchr(name, ';');
                if (semicolon) {
                    declaration = scan;
                    terminator = semicolon;
                    break;
                }
            }
            scan = line_end;
        }
        if (!declaration || !terminator) {
            fprintf(stderr, "The documented AIM declaration %s is absent from %s\n",
                    entries[i], header_path);
            fclose(out);
            remove(temporary);
            free(contents);
            return 1;
        }
        size_t n = (size_t)(terminator - declaration + 1);
        if (fwrite(declaration, 1u, n, out) != n || fputs("\n\n", out) == EOF) {
            fclose(out);
            remove(temporary);
            free(contents);
            fprintf(stderr, "Failed writing %s\n", output_path);
            return 1;
        }
        cursor = terminator + 1;
    }
    if (fputs("----\n", out) == EOF) {
        fclose(out);
        remove(temporary);
        free(contents);
        fprintf(stderr, "Failed writing %s\n", output_path);
        return 1;
    }
    int write_failed = ferror(out);
    if (fclose(out) != 0 || write_failed) {
        remove(temporary);
        free(contents);
        fprintf(stderr, "Failed writing %s\n", output_path);
        return 1;
    }
    free(contents);
    return replace_generated_file(temporary, output_path);
}

static int valid_relative_artifact(const char *path)
{
    if (!path || !*path || path[0] == '/' || strchr(path, '\n') || strchr(path, '\r')) return 0;
    const char *part = path;
    while (*part) {
        const char *slash = strchr(part, '/');
        size_t n = slash ? (size_t)(slash - part) : strlen(part);
        if (n == 2u && part[0] == '.' && part[1] == '.') return 0;
        if (n == 0u || (n == 1u && part[0] == '.')) return 0;
        if (!slash) break;
        part = slash + 1;
    }
    return 1;
}

static int artifact_compare(const void *left, const void *right)
{
    const char *const *a = left;
    const char *const *b = right;
    return strcmp(*a, *b);
}

static int compare_files(const char *left_path, const char *right_path)
{
    FILE *left = fopen(left_path, "rb");
    FILE *right = fopen(right_path, "rb");
    if (!left || !right) {
        if (left) fclose(left);
        if (right) fclose(right);
        return 0;
    }
    int equal = 1;
    for (;;) {
        unsigned char a[4096], b[4096];
        size_t na = fread(a, 1u, sizeof(a), left);
        size_t nb = fread(b, 1u, sizeof(b), right);
        if (na != nb || memcmp(a, b, na) != 0) { equal = 0; break; }
        if (na < sizeof(a)) {
            if (ferror(left) || ferror(right) || !feof(left) || !feof(right)) equal = 0;
            break;
        }
    }
    if (fclose(left) != 0 || fclose(right) != 0) equal = 0;
    return equal;
}

static int replace_generated_file(const char *temporary, const char *destination)
{
    if (rename(temporary, destination) == 0) return 0;
    /* C17 leaves replacement of an existing destination implementation-defined. */
    (void)remove(destination);
    if (rename(temporary, destination) == 0) return 0;
    perror(destination);
    remove(temporary);
    return 1;
}

static int make_manifest(const char *root, const char *destination,
                         int n_artifacts, char **artifacts, int verify)
{
    char temporary[4096];
    int n = snprintf(temporary, sizeof(temporary), "%s.new", destination);
    if (n < 0 || (size_t)n >= sizeof(temporary)) {
        fprintf(stderr, "Manifest path too long: %s\n", destination);
        return 1;
    }
    char **sorted = calloc(n_artifacts ? (size_t)n_artifacts : 1u, sizeof(*sorted));
    if (!sorted) return 1;
    for (int i = 0; i < n_artifacts; ++i) {
        if (!valid_relative_artifact(artifacts[i])) {
            fprintf(stderr, "Invalid relative provenance path: %s\n", artifacts[i]);
            free(sorted);
            return 1;
        }
        sorted[i] = artifacts[i];
    }
    qsort(sorted, (size_t)n_artifacts, sizeof(*sorted), artifact_compare);

    char (*digests)[65] = calloc(n_artifacts ? (size_t)n_artifacts : 1u, sizeof(*digests));
    int *ok_flags = calloc(n_artifacts ? (size_t)n_artifacts : 1u, sizeof(*ok_flags));
    if (!digests || !ok_flags) {
        free(digests);
        free(ok_flags);
        free(sorted);
        return 1;
    }
    int hash_idx;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 4)
#endif
    for (hash_idx = 0; hash_idx < n_artifacts; ++hash_idx) {
        char path[4096];
        if (join_path(path, sizeof(path), root, sorted[hash_idx]) &&
            aim_sha256_file_hex(path, digests[hash_idx]) == 0) {
            ok_flags[hash_idx] = 1;
        }
    }
    for (int i = 0; i < n_artifacts; ++i) {
        if (!ok_flags[i]) {
            fprintf(stderr, "Failed hashing provenance artifact: %s/%s\n", root, sorted[i]);
            free(digests);
            free(ok_flags);
            free(sorted);
            return 1;
        }
    }
    free(ok_flags);

    FILE *manifest = fopen(temporary, "wb");
    if (!manifest) { perror(temporary); free(digests); free(sorted); return 1; }
    for (int i = 0; i < n_artifacts; ++i) {
        if (fprintf(manifest, "%s  %s\n", digests[i], sorted[i]) < 0) {
            fclose(manifest);
            remove(temporary);
            free(digests);
            free(sorted);
            return 1;
        }
    }
    free(digests);
    int failed = ferror(manifest);
    if (fclose(manifest) != 0 || failed) {
        remove(temporary);
        free(sorted);
        fprintf(stderr, "Failed writing %s\n", temporary);
        return 1;
    }
    free(sorted);
    if (verify) {
        int equal = compare_files(temporary, destination);
        remove(temporary);
        if (!equal) {
            fprintf(stderr, "SHA-256 manifest differs from the current input files: %s\n", destination);
            return 1;
        }
        return 0;
    }
    return replace_generated_file(temporary, destination);
}

static int write_source_lock(const char *root, const char *out_dir,
                             int n_artifacts, char **artifacts, int verify)
{
    char manifest_path[4096], note_path[4096], note_temporary[4096], digest[65];
    if (!join_path(manifest_path, sizeof(manifest_path), out_dir, "source-sha256.txt") ||
        !join_path(note_path, sizeof(note_path), out_dir, "source-provenance.adoc")) return 1;
    if (make_manifest(root, manifest_path, n_artifacts, artifacts, verify) != 0) return 1;
    if (aim_sha256_file_hex(manifest_path, digest) != 0) {
        perror(manifest_path);
        return 1;
    }
    int n = snprintf(note_temporary, sizeof(note_temporary), "%s.new", note_path);
    if (n < 0 || (size_t)n >= sizeof(note_temporary)) return 1;
    FILE *note = fopen(note_temporary, "wb");
    if (!note) { perror(note_temporary); return 1; }
    if (fprintf(note, "The source manifest `source-sha256.txt` binds the solver and manual C sources, public headers, schemas, scientific conventions, host specifications, manual formatting inputs and build scripts used by this build. Its SHA-256 is `%s`.\n", digest) < 0) {
        fclose(note);
        remove(note_temporary);
        return 1;
    }
    int failed = ferror(note);
    if (fclose(note) != 0 || failed) {
        remove(note_temporary);
        fprintf(stderr, "Failed writing %s\n", note_temporary);
        return 1;
    }
    if (verify) {
        int equal = compare_files(note_temporary, note_path);
        remove(note_temporary);
        if (!equal) {
            fprintf(stderr, "Printed source-manifest SHA-256 is stale: %s\n", note_path);
            return 1;
        }
    } else if (replace_generated_file(note_temporary, note_path) != 0) return 1;
    return 0;
}

static int write_expected_text(const char *path, const char *content, int verify)
{
    char temporary[4096];
    int n = snprintf(temporary, sizeof(temporary), "%s.new", path);
    if (n < 0 || (size_t)n >= sizeof(temporary)) return 1;
    FILE *out = fopen(temporary, "wb");
    if (!out) { perror(temporary); return 1; }
    if (fputs(content, out) == EOF) {
        fclose(out);
        remove(temporary);
        return 1;
    }
    int failed = ferror(out);
    if (fclose(out) != 0 || failed) {
        remove(temporary);
        return 1;
    }
    if (verify) {
        int equal = compare_files(temporary, path);
        remove(temporary);
        if (!equal) {
            fprintf(stderr, "Stale generated text %s\n", path);
            return 1;
        }
        return 0;
    }
    return replace_generated_file(temporary, path);
}

#define AIM_MANUAL_TEST_MAX 4096
#define AIM_MANUAL_TEST_NAME_MAX 512
#define AIM_MANUAL_TEST_LABEL_MAX 256
#define AIM_MANUAL_TEST_COMMAND_MAX 8192
#define AIM_MANUAL_TEST_CASE_MAX 8192
#define AIM_MANUAL_TEST_RECEIPT_MAX 32

typedef struct manual_test_info {
    char name[AIM_MANUAL_TEST_NAME_MAX];
    char labels[AIM_MANUAL_TEST_LABEL_MAX];
    char working_directory[2048];
    char command[AIM_MANUAL_TEST_COMMAND_MAX];
    int has_quick_label;
    int has_slow_label;
    int is_hosted;
} manual_test_info;

typedef enum manual_test_result_status {
    MANUAL_TEST_PASSED,
    MANUAL_TEST_FAILED,
    MANUAL_TEST_ERROR,
    MANUAL_TEST_SKIPPED,
    MANUAL_TEST_NOT_RUN
} manual_test_result_status;

typedef struct manual_test_result {
    char name[AIM_MANUAL_TEST_NAME_MAX];
    manual_test_result_status status;
    double seconds;
    int has_seconds;
    char *system_output;
    size_t system_output_size;
} manual_test_result;

typedef struct manual_ctest_receipt {
    char path[4096];
    char archive_path[4096];
    char signoff_archive_path[4096];
    char digest[65];
    char timestamp[128];
    manual_test_result *cases;
    size_t n_cases;
    int declared_tests;
    int declared_failures;
    int declared_errors;
    int declared_skipped;
    int actual_failures;
    int actual_errors;
    int actual_skipped;
    int actual_not_run;
    int malformed;
    int unknown_cases;
    int duplicate_cases;
    int inventory_cases;
    int signoff_verified;
    char signoff_scope[32];
    char signoff_scheduler[32];
    char signoff_digest[65];
} manual_ctest_receipt;

typedef struct manual_signoff_info {
    char scope[32];
    char scheduler[32];
    char inventory_sha256[65];
    char source_sha256[65];
    char junit_sha256[65];
    int case_count;
} manual_signoff_info;

static char *read_text_file(const char *path, size_t *size_out)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) { perror(path); return NULL; }
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return NULL; }
    long end = ftell(fp);
    if (end < 0 || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return NULL; }
    size_t size = (size_t)end;
    if ((long)size != end || size == SIZE_MAX) { fclose(fp); return NULL; }
    char *text = malloc(size + 1u);
    if (!text) { fclose(fp); return NULL; }
    size_t n = fread(text, 1u, size, fp);
    int failed = ferror(fp);
    if (fclose(fp) != 0 || failed || n != size) {
        free(text);
        fprintf(stderr, "Failed reading %s\n", path);
        return NULL;
    }
    text[size] = '\0';
    if (size_out) *size_out = size;
    return text;
}

static int json_copy_string(const char *value, char *out, size_t cap)
{
    if (!value || !aim_json_string_end(value)) return 0;
    return aim_json_decode_string(value, out, cap);
}

static int json_copy_member(const char *object, const char *object_end,
                            const char *key, char *out, size_t cap)
{
    const char *value = aim_json_find_key_in_section(object, object_end, key);
    return value && json_copy_string(value, out, cap);
}

static int append_text(char *out, size_t cap, const char *text)
{
    size_t used = strlen(out), n = strlen(text);
    if (used >= cap || n >= cap - used) return 0;
    memcpy(out + used, text, n + 1u);
    return 1;
}

static int append_test_label(manual_test_info *test, const char *label)
{
    if (strcmp(label, "quick") == 0) test->has_quick_label = 1;
    if (strcmp(label, "slow") == 0) test->has_slow_label = 1;
    if (*test->labels && !append_text(test->labels, sizeof(test->labels), ";")) return 0;
    return append_text(test->labels, sizeof(test->labels), label);
}

static int parse_json_string_array(const char *array, manual_test_info *test)
{
    if (!array || *aim_json_ws(array) != '[') return 0;
    const char *p = aim_json_ws(array + 1);
    if (*p == ']') return 1;
    for (;;) {
        char value[AIM_MANUAL_TEST_LABEL_MAX];
        const char *end = aim_json_string_end(p);
        if (!end || !json_copy_string(p, value, sizeof(value)) || !append_test_label(test, value)) return 0;
        p = aim_json_ws(end);
        if (*p == ']') return 1;
        if (*p++ != ',') return 0;
        p = aim_json_ws(p);
    }
}

static int parse_test_labels(const char *properties, const char *properties_end,
                             manual_test_info *test)
{
    if (!properties || *aim_json_ws(properties) != '[') return 1;
    const char *p = aim_json_ws(properties + 1);
    if (*p == ']') return 1;
    for (;;) {
        const char *end = aim_json_value_end(p, 0);
        if (!end || end > properties_end || *p != '{') return 0;
        const char *name = aim_json_find_key_in_section(p, end, "name");
        const char *value = aim_json_find_key_in_section(p, end, "value");
        if (name && aim_json_string_equal(name, "LABELS") &&
            !parse_json_string_array(value, test)) return 0;
        if (name && aim_json_string_equal(name, "WORKING_DIRECTORY") && value &&
            !json_copy_string(value, test->working_directory, sizeof(test->working_directory))) return 0;
        p = aim_json_ws(end);
        if (*p == ']') return 1;
        if (*p++ != ',') return 0;
        p = aim_json_ws(p);
    }
}

static int parse_test_command(const char *command, manual_test_info *test)
{
    if (!command || *aim_json_ws(command) != '[') return 1;
    const char *p = aim_json_ws(command + 1);
    if (*p == ']') return 1;
    size_t arg_index = 0;
    for (;;) {
        char arg[2048], line[2300];
        const char *end = aim_json_string_end(p);
        if (!end || !json_copy_string(p, arg, sizeof(arg))) return 0;
        int n = snprintf(line, sizeof(line), "[%zu] %s\n", arg_index, arg);
        if (n < 0 || (size_t)n >= sizeof(line) || !append_text(test->command, sizeof(test->command), line)) return 0;
        ++arg_index;
        p = aim_json_ws(end);
        if (*p == ']') return 1;
        if (*p++ != ',') return 0;
        p = aim_json_ws(p);
    }
}

static int valid_test_id(const char *name)
{
    if (!name || !*name || strcmp(name, ".") == 0 || strcmp(name, "..") == 0) return 0;
    for (const unsigned char *p = (const unsigned char *)name; *p; ++p)
        if (!((*p >= 'A' && *p <= 'Z') || (*p >= 'a' && *p <= 'z') ||
              (*p >= '0' && *p <= '9') || *p == '_' || *p == '-' || *p == '.')) return 0;
    return 1;
}

static int write_ctest_regex(FILE *out, const char *name)
{
    if (fputs("^", out) == EOF) return 0;
    for (const char *p = name; *p; ++p) {
        if (*p == '.' && fputc('\\', out) == EOF) return 0;
        if (fputc(*p, out) == EOF) return 0;
    }
    return fputs("$", out) != EOF;
}

static int manual_test_compare(const void *left, const void *right)
{
    const manual_test_info *a = left;
    const manual_test_info *b = right;
    return strcmp(a->name, b->name);
}

static int parse_ctest_inventory(const char *path, manual_test_info **tests_out,
                                 size_t *n_tests_out, char inventory_sha256[65])
{
    size_t size = 0;
    char *text = read_text_file(path, &size);
    if (!text) return 0;
    if (aim_sha256_file_hex(path, inventory_sha256) != 0) {
        free(text);
        return 0;
    }
    const char *root_end = aim_json_value_end(text, 0);
    const char *array = root_end ? aim_json_find_key_in_section(text, root_end, "tests") : NULL;
    if (!array || *array != '[') {
        fprintf(stderr, "Invalid CTest JSON inventory: %s\n", path);
        free(text);
        return 0;
    }
    manual_test_info *tests = calloc(AIM_MANUAL_TEST_MAX, sizeof(*tests));
    if (!tests) { free(text); return 0; }
    size_t count = 0;
    const char *p = aim_json_ws(array + 1);
    while (*p != ']') {
        if (count >= AIM_MANUAL_TEST_MAX || *p != '{') {
            fprintf(stderr, "CTest inventory is malformed or exceeds %d tests\n", AIM_MANUAL_TEST_MAX);
            free(tests);
            free(text);
            return 0;
        }
        const char *end = aim_json_value_end(p, 0);
        const char *name = end ? aim_json_find_key_in_section(p, end, "name") : NULL;
        const char *properties = end ? aim_json_find_key_in_section(p, end, "properties") : NULL;
        const char *command = end ? aim_json_find_key_in_section(p, end, "command") : NULL;
        if (!end || !name || !json_copy_string(name, tests[count].name, sizeof(tests[count].name)) ||
            !valid_test_id(tests[count].name) ||
            !parse_test_labels(properties, properties ? aim_json_value_end(properties, 0) : NULL, &tests[count]) ||
            !parse_test_command(command, &tests[count])) {
            fprintf(stderr, "Invalid CTest entry near inventory item %zu\n", count);
            free(tests);
            free(text);
            return 0;
        }
        tests[count].is_hosted = strstr(tests[count].name, "_hosted") != NULL;
        ++count;
        p = aim_json_ws(end);
        if (*p == ']') break;
        if (*p++ != ',') {
            fprintf(stderr, "Invalid CTest inventory separator near item %zu\n", count);
            free(tests);
            free(text);
            return 0;
        }
        p = aim_json_ws(p);
    }
    qsort(tests, count, sizeof(*tests), manual_test_compare);
    for (size_t i = 1; i < count; ++i) {
        if (strcmp(tests[i - 1].name, tests[i].name) == 0) {
            fprintf(stderr, "Duplicate CTest ID in inventory: %s\n", tests[i].name);
            free(tests);
            free(text);
            return 0;
        }
    }
    free(text);
    *tests_out = tests;
    *n_tests_out = count;
    (void)size;
    return 1;
}

static const char *manual_test_measure(const char *name)
{
    if (strncmp(name, "manual_", 7) == 0) return "manual inputs, generated records, and provenance replay";
    if (strcmp(name, "c_conventions") == 0) return "authoritative scientific and language invariants, including deterministic execution";
    if (strncmp(name, "c_header", 8) == 0) return "public-header source compatibility, including the hosted bundle";
    if (strncmp(name, "c_basin", 7) == 0 || strncmp(name, "c_basins", 8) == 0)
        return "basin assignment, zero-flux flow, regional integrals, and closure for the named field or fixture";
    if (strncmp(name, "c_cps", 5) == 0 || strncmp(name, "c_critical_points", 17) == 0)
        return "critical-point search, Hessian classification, topology, and scale behavior";
    if (strncmp(name, "c_mc_", 5) == 0 || strcmp(name, "c_mc_aim") == 0)
        return "multicomponent state, selector, marginal, and joint-field behavior";
    if (strncmp(name, "c_fci", 5) == 0) return "finite-basis configuration interaction, response, and field-dependent observables";
    if (strncmp(name, "c_response", 10) == 0 || strncmp(name, "c_state_interaction", 19) == 0)
        return "response or transition observable, its reference, and regional closure";
    if (strncmp(name, "c_gasscf", 8) == 0) return "GASSCF orbital selection, state/RDM mapping, and integral export";
    if (strncmp(name, "c_h5", 4) == 0 || strncmp(name, "c_loader", 8) == 0 || strncmp(name, "c_wfx", 5) == 0)
        return "wavefunction/container parsing, dataset validation, and round-trip behavior";
    if (strncmp(name, "c_legacy", 8) == 0) return "legacy literature-comparison API stays behind its compile-time wall";
    if (strncmp(name, "c_example", 9) == 0) return "reader-facing example, scientific reference, and stated closure checks";
    if (strncmp(name, "c_wasm", 6) == 0) return "WebAssembly build and CLI behavior in the configured runtime";
    if (strcmp(name, "c_lint") == 0) return "source-level C17 and repository style constraints";
    if (strcmp(name, "c_etags") == 0) return "source tag-index generation and lookup inputs";
    if (strncmp(name, "c_", 2) == 0) return "the named CTest case; consult its test source and command arguments below";
    return "the registered CTest command and its declared inputs";
}

static const char *manual_test_lane(const manual_test_info *test)
{
    if (strstr(test->name, "_hosted_internal")) return "hosted internal";
    if (test->is_hosted) return "hosted bundle";
    return "modular";
}

static void write_adoc_cell(FILE *out, const char *text)
{
    for (const char *p = text; *p; ++p) {
        if (*p == '|') fputs("\\|", out);
        else if (*p == '\n' || *p == '\r') fputc(' ', out);
        else fputc(*p, out);
    }
}

static int inventory_find_test(const manual_test_info *tests, size_t n_tests, const char *name)
{
    size_t low = 0, high = n_tests;
    while (low < high) {
        size_t mid = low + (high - low) / 2u;
        int cmp = strcmp(name, tests[mid].name);
        if (cmp == 0) return (int)mid;
        if (cmp < 0) high = mid;
        else low = mid + 1u;
    }
    return -1;
}

static int xml_decode_segment(const char *begin, const char *end, char **out, size_t *size_out)
{
    size_t input_size = (size_t)(end - begin);
    char *decoded = malloc(input_size + 1u);
    if (!decoded) return 0;
    size_t used = 0;
    const char *p = begin;
    while (p < end) {
        if (*p != '&') {
            decoded[used++] = *p++;
            continue;
        }
        const char *semi = memchr(p, ';', (size_t)(end - p));
        if (!semi) { free(decoded); return 0; }
        size_t n = (size_t)(semi - p + 1);
        if (n == 5u && memcmp(p, "&amp;", 5u) == 0) decoded[used++] = '&';
        else if (n == 4u && memcmp(p, "&lt;", 4u) == 0) decoded[used++] = '<';
        else if (n == 4u && memcmp(p, "&gt;", 4u) == 0) decoded[used++] = '>';
        else if (n == 6u && memcmp(p, "&quot;", 6u) == 0) decoded[used++] = '"';
        else if (n == 6u && memcmp(p, "&apos;", 6u) == 0) decoded[used++] = '\'';
        else if (n >= 4u && p[1] == '#') {
            const char *d = p + 2;
            unsigned base = 10u;
            if (d < semi && (*d == 'x' || *d == 'X')) { ++d; base = 16u; }
            uint32_t code = 0;
            if (d == semi) { free(decoded); return 0; }
            for (; d < semi; ++d) {
                unsigned digit;
                if (*d >= '0' && *d <= '9') digit = (unsigned)(*d - '0');
                else if (base == 16u && *d >= 'a' && *d <= 'f') digit = (unsigned)(*d - 'a' + 10);
                else if (base == 16u && *d >= 'A' && *d <= 'F') digit = (unsigned)(*d - 'A' + 10);
                else { free(decoded); return 0; }
                if (digit >= base || code > (UINT32_MAX - digit) / base) { free(decoded); return 0; }
                code = code * base + digit;
            }
            if (code == 0 || code > 0x10ffffu || (code >= 0xd800u && code <= 0xdfffu)) {
                free(decoded);
                return 0;
            }
            if (code < 0x80u) decoded[used++] = (char)code;
            else if (code < 0x800u) {
                decoded[used++] = (char)(0xc0u | (code >> 6));
                decoded[used++] = (char)(0x80u | (code & 0x3fu));
            } else if (code < 0x10000u) {
                decoded[used++] = (char)(0xe0u | (code >> 12));
                decoded[used++] = (char)(0x80u | ((code >> 6) & 0x3fu));
                decoded[used++] = (char)(0x80u | (code & 0x3fu));
            } else {
                decoded[used++] = (char)(0xf0u | (code >> 18));
                decoded[used++] = (char)(0x80u | ((code >> 12) & 0x3fu));
                decoded[used++] = (char)(0x80u | ((code >> 6) & 0x3fu));
                decoded[used++] = (char)(0x80u | (code & 0x3fu));
            }
        } else { free(decoded); return 0; }
        p = semi + 1;
    }
    decoded[used] = '\0';
    *out = decoded;
    *size_out = used;
    return 1;
}

static int xml_attribute(const char *tag, const char *tag_end, const char *key,
                         char *out, size_t cap)
{
    const char *p = tag + 1;
    while (p < tag_end && !isspace((unsigned char)*p) && *p != '>' && *p != '/') ++p;
    while (p < tag_end) {
        while (p < tag_end && isspace((unsigned char)*p)) ++p;
        if (p >= tag_end || *p == '/' || *p == '>') return 0;
        const char *name = p;
        while (p < tag_end && !isspace((unsigned char)*p) && *p != '=' && *p != '>' && *p != '/') ++p;
        size_t name_size = (size_t)(p - name);
        while (p < tag_end && isspace((unsigned char)*p)) ++p;
        if (p >= tag_end || *p++ != '=') return -1;
        while (p < tag_end && isspace((unsigned char)*p)) ++p;
        if (p >= tag_end || (*p != '"' && *p != '\'')) return -1;
        char quote = *p++;
        const char *value = p;
        while (p < tag_end && *p != quote) ++p;
        if (p >= tag_end) return -1;
        const char *after = p + 1;
        if (strlen(key) == name_size && memcmp(name, key, name_size) == 0) {
            char *decoded = NULL;
            size_t decoded_size = 0;
            if (!xml_decode_segment(value, p, &decoded, &decoded_size) || decoded_size >= cap) {
                free(decoded);
                return -1;
            }
            memcpy(out, decoded, decoded_size + 1u);
            free(decoded);
            return 1;
        }
        p = after;
    }
    return 0;
}

static int xml_integer_attribute(const char *tag, const char *tag_end,
                                 const char *key, int *out)
{
    char value[64], *end = NULL;
    int found = xml_attribute(tag, tag_end, key, value, sizeof(value));
    if (found <= 0) return found;
    long n = strtol(value, &end, 10);
    if (end == value || *end || n < 0 || n > INT32_MAX) return -1;
    *out = (int)n;
    return 1;
}

static int xml_double_attribute(const char *tag, const char *tag_end,
                                const char *key, double *out)
{
    char value[96], *end = NULL;
    int found = xml_attribute(tag, tag_end, key, value, sizeof(value));
    if (found <= 0) return found;
    double n = strtod(value, &end);
    if (end == value || *end || !isfinite(n) || n < 0.0) return -1;
    *out = n;
    return 1;
}

static int receipt_result_find(const manual_ctest_receipt *receipt, const char *name)
{
    for (size_t i = 0; i < receipt->n_cases; ++i)
        if (strcmp(receipt->cases[i].name, name) == 0) return (int)i;
    return -1;
}

static size_t receipt_missing_current_tests(const manual_ctest_receipt *receipt,
                                            const manual_test_info *tests, size_t n_tests)
{
    size_t missing = 0;
    for (size_t i = 0; i < n_tests; ++i)
        if (receipt_result_find(receipt, tests[i].name) < 0) ++missing;
    return missing;
}

static int parse_junit_receipt(const char *path, const manual_test_info *tests,
                               size_t n_tests, manual_ctest_receipt *receipt)
{
    size_t text_size = 0;
    char *text = read_text_file(path, &text_size);
    if (!text) return 0;
    if (strlen(path) >= sizeof(receipt->path) || aim_sha256_file_hex(path, receipt->digest) != 0) {
        free(text);
        return 0;
    }
    snprintf(receipt->path, sizeof(receipt->path), "%s", path);
    receipt->cases = calloc(AIM_MANUAL_TEST_CASE_MAX, sizeof(*receipt->cases));
    if (!receipt->cases) { free(text); return 0; }
    receipt->declared_tests = -1;
    receipt->declared_failures = -1;
    receipt->declared_errors = -1;
    receipt->declared_skipped = -1;

    const char *suite = strstr(text, "<testsuite");
    const char *suite_end = suite ? strchr(suite, '>') : NULL;
    if (!suite_end) { free(text); receipt->malformed = 1; return 0; }
    int found;
    found = xml_integer_attribute(suite, suite_end, "tests", &receipt->declared_tests);
    if (found < 0) receipt->malformed = 1;
    found = xml_integer_attribute(suite, suite_end, "failures", &receipt->declared_failures);
    if (found < 0) receipt->malformed = 1;
    found = xml_integer_attribute(suite, suite_end, "errors", &receipt->declared_errors);
    if (found < 0) receipt->malformed = 1;
    found = xml_integer_attribute(suite, suite_end, "skipped", &receipt->declared_skipped);
    if (found < 0) receipt->malformed = 1;
    (void)xml_attribute(suite, suite_end, "timestamp", receipt->timestamp, sizeof(receipt->timestamp));

    const char *p = text;
    const char *needle = "<testcase";
    while ((p = strstr(p, needle)) != NULL) {
        const char *after_name = p + strlen(needle);
        if (*after_name != ' ' && *after_name != '\t' && *after_name != '\r' &&
            *after_name != '\n' && *after_name != '/' && *after_name != '>') {
            p = after_name;
            continue;
        }
        if (receipt->n_cases >= AIM_MANUAL_TEST_CASE_MAX) {
            receipt->malformed = 1;
            break;
        }
        const char *tag_end = strchr(p, '>');
        if (!tag_end) { receipt->malformed = 1; break; }
        manual_test_result *item = &receipt->cases[receipt->n_cases];
        char status[32] = {0};
        if (xml_attribute(p, tag_end, "name", item->name, sizeof(item->name)) != 1 ||
            !*item->name) { receipt->malformed = 1; break; }
        (void)xml_attribute(p, tag_end, "status", status, sizeof(status));
        double seconds = 0.0;
        if (xml_double_attribute(p, tag_end, "time", &seconds) == 1) {
            item->seconds = seconds;
            item->has_seconds = 1;
        }
        const char *close = NULL;
        const char *body_end = tag_end + 1;
        if (tag_end > p && tag_end[-1] == '/') close = body_end;
        else {
            close = strstr(body_end, "</testcase>");
            if (!close) { receipt->malformed = 1; break; }
        }
        int has_failure = strstr(body_end, "<failure") && strstr(body_end, "<failure") < close;
        int has_error = strstr(body_end, "<error") && strstr(body_end, "<error") < close;
        int has_skipped = strstr(body_end, "<skipped") && strstr(body_end, "<skipped") < close;
        if (has_error) { item->status = MANUAL_TEST_ERROR; ++receipt->actual_errors; }
        else if (has_failure) { item->status = MANUAL_TEST_FAILED; ++receipt->actual_failures; }
        else if (has_skipped) { item->status = MANUAL_TEST_SKIPPED; ++receipt->actual_skipped; }
        else if (strcmp(status, "notrun") == 0 || strcmp(status, "not run") == 0) {
            item->status = MANUAL_TEST_NOT_RUN;
            ++receipt->actual_not_run;
        } else item->status = MANUAL_TEST_PASSED;

        if (inventory_find_test(tests, n_tests, item->name) >= 0) ++receipt->inventory_cases;
        else ++receipt->unknown_cases;
        if (receipt_result_find(receipt, item->name) >= 0) ++receipt->duplicate_cases;

        const char *stdout_tag = strstr(body_end, "<system-out>");
        if (stdout_tag && stdout_tag < close) {
            const char *stdout_start = stdout_tag + strlen("<system-out>");
            const char *stdout_end = strstr(stdout_start, "</system-out>");
            if (stdout_end && stdout_end <= close) {
                if (strncmp(stdout_start, "<![CDATA[", 9u) == 0) {
                    stdout_start += 9;
                    const char *cdata_end = strstr(stdout_start, "]]>");
                    if (cdata_end && cdata_end <= stdout_end) stdout_end = cdata_end;
                }
                if (!xml_decode_segment(stdout_start, stdout_end,
                                        &item->system_output, &item->system_output_size))
                    receipt->malformed = 1;
            }
        }
        ++receipt->n_cases;
        p = close == body_end ? tag_end + 1 : close + strlen("</testcase>");
    }
    if (receipt->declared_tests >= 0 && (size_t)receipt->declared_tests != receipt->n_cases)
        receipt->malformed = 1;
    if (receipt->declared_failures >= 0 && receipt->declared_failures != receipt->actual_failures)
        receipt->malformed = 1;
    if (receipt->declared_errors >= 0 && receipt->declared_errors != receipt->actual_errors)
        receipt->malformed = 1;
    if (receipt->declared_skipped >= 0 && receipt->declared_skipped != receipt->actual_skipped)
        receipt->malformed = 1;
    free(text);
    if (receipt->malformed) {
        fprintf(stderr, "Malformed or internally inconsistent CTest JUnit receipt: %s\n", path);
        return 0;
    }
    return 1;
}

static const char *test_result_status_name(manual_test_result_status status)
{
    switch (status) {
    case MANUAL_TEST_PASSED: return "passed";
    case MANUAL_TEST_FAILED: return "failed";
    case MANUAL_TEST_ERROR: return "error";
    case MANUAL_TEST_SKIPPED: return "skipped";
    case MANUAL_TEST_NOT_RUN: return "not run";
    }
    return "unknown";
}

static void write_receipt_status_table(FILE *out, const manual_ctest_receipt *receipt,
                                       const manual_test_info *tests, size_t n_tests)
{
    fprintf(out, "Duplicate reported IDs: %d.\n\n", receipt->duplicate_cases);
    fputs("[cols=\"3,1,1\",options=\"header\"]\n|===\n"
          "| Current CTest ID | Result | Seconds\n", out);
    for (size_t i = 0; i < n_tests; ++i) {
        int index = receipt_result_find(receipt, tests[i].name);
        if (index < 0) {
            fprintf(out, "| `%s` | not reported | —\n", tests[i].name);
            continue;
        }
        const manual_test_result *result = &receipt->cases[index];
        fprintf(out, "| `%s` | %s | ", tests[i].name, test_result_status_name(result->status));
        if (result->has_seconds) fprintf(out, "%.6g", result->seconds);
        else fputs("not reported", out);
        fputc('\n', out);
    }
    for (size_t i = 0; i < receipt->n_cases; ++i) {
        const manual_test_result *result = &receipt->cases[i];
        if (inventory_find_test(tests, n_tests, result->name) >= 0) continue;
        fprintf(out, "| `%s` (not in current inventory) | %s | ", result->name,
                test_result_status_name(result->status));
        if (result->has_seconds) fprintf(out, "%.6g", result->seconds);
        else fputs("not reported", out);
        fputc('\n', out);
    }
    fputs("|===\n\n", out);
}

static int json_get_integer(const char *json, const char *key, int *out)
{
    const char *end = aim_json_value_end(json, 0);
    const char *value = end ? aim_json_find_key_in_section(json, end, key) : NULL;
    if (!value) return 0;
    char *number_end = NULL;
    long n = strtol(value, &number_end, 10);
    if (number_end == value || n < 0 || n > INT32_MAX) return 0;
    *out = (int)n;
    return 1;
}

static int parse_signoff_file(const char *path, manual_signoff_info *signoff,
                              char digest[65])
{
    char *text = read_text_file(path, NULL);
    if (!text) return 0;
    const char *end = aim_json_value_end(text, 0);
    int ok = end && aim_json_string_equal(aim_json_find_key_in_section(text, end, "schema"),
                                          "aim.ctest.signoff.v1") &&
             json_copy_member(text, end, "scope", signoff->scope, sizeof(signoff->scope)) &&
             json_copy_member(text, end, "scheduler", signoff->scheduler, sizeof(signoff->scheduler)) &&
             json_copy_member(text, end, "inventory_sha256", signoff->inventory_sha256, sizeof(signoff->inventory_sha256)) &&
             json_copy_member(text, end, "source_sha256", signoff->source_sha256, sizeof(signoff->source_sha256)) &&
             json_copy_member(text, end, "junit_sha256", signoff->junit_sha256, sizeof(signoff->junit_sha256)) &&
             json_get_integer(text, "case_count", &signoff->case_count) &&
             aim_sha256_file_hex(path, digest) == 0;
    free(text);
    if (!ok) fprintf(stderr, "Invalid CTest signoff metadata: %s\n", path);
    return ok;
}

static int scope_matches_test(const char *scope, const manual_test_info *test)
{
    if (strcmp(scope, "all") == 0) return 1;
    if (strcmp(scope, "quick") == 0) return test->has_quick_label;
    if (strcmp(scope, "slow") == 0) return test->has_slow_label;
    const char *p = test->labels;
    size_t n = strlen(scope);
    while (*p) {
        const char *sep = strchr(p, ';');
        size_t m = sep ? (size_t)(sep - p) : strlen(p);
        if (m == n && memcmp(p, scope, n) == 0) return 1;
        if (!sep) break;
        p = sep + 1;
    }
    return 0;
}

static int verify_ctest_signoff(manual_ctest_receipt *receipt,
                                const manual_test_info *tests, size_t n_tests,
                                const char *inventory_sha256, const char *source_sha256,
                                const manual_signoff_info *signoff, const char *signoff_digest)
{
    if (strcmp(signoff->inventory_sha256, inventory_sha256) != 0 ||
        strcmp(signoff->source_sha256, source_sha256) != 0 ||
        strcmp(signoff->junit_sha256, receipt->digest) != 0 ||
        strcmp(signoff->scheduler, "serial") != 0 ||
        (strcmp(signoff->scope, "all") != 0 && !*signoff->scope)) return 0;
    int expected = 0;
    for (size_t i = 0; i < n_tests; ++i)
        if (scope_matches_test(signoff->scope, &tests[i])) ++expected;
    if (expected <= 0 || expected != signoff->case_count ||
        receipt->n_cases != (size_t)expected || receipt->inventory_cases != expected ||
        receipt->unknown_cases || receipt->duplicate_cases || receipt->malformed ||
        receipt->actual_failures || receipt->actual_errors || receipt->actual_skipped ||
        receipt->actual_not_run) return 0;
    for (size_t i = 0; i < n_tests; ++i) {
        if (!scope_matches_test(signoff->scope, &tests[i])) continue;
        int index = receipt_result_find(receipt, tests[i].name);
        if (index < 0 || receipt->cases[index].status != MANUAL_TEST_PASSED) return 0;
    }
    receipt->signoff_verified = 1;
    snprintf(receipt->signoff_scope, sizeof(receipt->signoff_scope), "%s", signoff->scope);
    snprintf(receipt->signoff_scheduler, sizeof(receipt->signoff_scheduler), "%s", signoff->scheduler);
    snprintf(receipt->signoff_digest, sizeof(receipt->signoff_digest), "%s", signoff_digest);
    return 1;
}

static int json_write_string(FILE *out, const char *text)
{
    if (fputc('"', out) == EOF) return 0;
    for (const unsigned char *p = (const unsigned char *)text; *p; ++p) {
        if (*p == '"' || *p == '\\') {
            if (fputc('\\', out) == EOF || fputc(*p, out) == EOF) return 0;
        } else if (*p < 0x20u) {
            if (fprintf(out, "\\u%04x", (unsigned)*p) < 0) return 0;
        } else if (fputc(*p, out) == EOF) return 0;
    }
    return fputc('"', out) != EOF;
}

static const char *path_basename(const char *path)
{
    const char *base = path;
    for (const char *p = path; *p; ++p) if (*p == '/' || *p == '\\') base = p + 1;
    return base;
}

static int receipt_slug(const char *path, char *out, size_t cap)
{
    const char *base = path_basename(path);
    size_t n = strlen(base);
    const char *dot = strrchr(base, '.');
    if (dot && dot != base) n = (size_t)(dot - base);
    if (n == 0 || n + 1u > cap) return 0;
    for (size_t i = 0; i < n; ++i) {
        char c = base[i];
        out[i] = (isalnum((unsigned char)c) || c == '_' || c == '-') ? c : '_';
    }
    out[n] = '\0';
    return 1;
}

static int archive_input_file(const char *zoo_root, const char *source_path,
                              const char *digest, const char *prefix,
                              const char *extension, char *archive_path,
                              size_t archive_path_cap)
{
    char leaf[96], destination[4096], temporary[4096];
    int n = snprintf(leaf, sizeof(leaf), "receipts/%s-%.16s.%s", prefix, digest, extension);
    if (n < 0 || (size_t)n >= sizeof(leaf) ||
        !join_path(destination, sizeof(destination), zoo_root, leaf)) return 0;
    n = snprintf(archive_path, archive_path_cap, "%s", leaf);
    if (n < 0 || (size_t)n >= archive_path_cap) return 0;
    n = snprintf(temporary, sizeof(temporary), "%s.new", destination);
    if (n < 0 || (size_t)n >= sizeof(temporary)) return 0;
    FILE *in = fopen(source_path, "rb");
    if (!in) { perror(source_path); return 0; }
    FILE *out = fopen(temporary, "wb");
    if (!out) { perror(temporary); fclose(in); return 0; }
    int failed = 0;
    for (;;) {
        unsigned char buffer[16384];
        size_t nread = fread(buffer, 1u, sizeof(buffer), in);
        if (nread && fwrite(buffer, 1u, nread, out) != nread) { failed = 1; break; }
        if (nread < sizeof(buffer)) {
            if (ferror(in)) failed = 1;
            break;
        }
    }
    if (fclose(in) != 0) failed = 1;
    if (fclose(out) != 0) failed = 1;
    if (failed || replace_generated_file(temporary, destination) != 0) {
        remove(temporary);
        fprintf(stderr, "Failed archiving manual provenance input %s\n", source_path);
        return 0;
    }
    char copied_digest[65];
    if (aim_sha256_file_hex(destination, copied_digest) != 0 ||
        strcmp(copied_digest, digest) != 0) {
        fprintf(stderr, "Archived manual provenance input digest changed: %s\n", destination);
        return 0;
    }
    return 1;
}

static int archive_receipt(const char *zoo_root, manual_ctest_receipt *receipt)
{
    return archive_input_file(zoo_root, receipt->path, receipt->digest, "ctest", "xml",
                              receipt->archive_path, sizeof(receipt->archive_path));
}

static int join_test_path(char *out, size_t cap, const char *root,
                          const char *test_id, const char *leaf)
{
    char intermediate[4096];
    if (!join_path(intermediate, sizeof(intermediate), root, test_id)) return 0;
    return join_path(out, cap, intermediate, leaf);
}

static size_t test_fixture_names(const char *test_id, const char *const **names,
                                 const char **owner_id)
{
    static const char *const h2_files[] = {
        "input.wfx", "topology.aimh5", "molecular-graph.svg", "scene.json", "zoo-viewer.html"
    };
    static const char *const water_files[] = {
        "input.wfx", "topology.aimh5", "molecular-graph.svg", "scene.json", "zoo-viewer.html"
    };
    if (strcmp(test_id, "c_example_h2_bie") == 0) {
        *names = h2_files;
        *owner_id = "c_example_h2_bie";
        return sizeof(h2_files) / sizeof(h2_files[0]);
    }
    if (strcmp(test_id, "c_basins_h2o") == 0 || strcmp(test_id, "c_basins_h2o_hosted") == 0 ||
        strcmp(test_id, "c_basins_h2o_hosted_internal") == 0) {
        *names = water_files;
        *owner_id = "c_basins_h2o";
        return sizeof(water_files) / sizeof(water_files[0]);
    }
    if (strcmp(test_id, "c_response_si") == 0 || strcmp(test_id, "c_response_si_hosted") == 0 ||
        strcmp(test_id, "c_response_si_hosted_internal") == 0) {
        *names = water_files;
        *owner_id = "c_response_si";
        return sizeof(water_files) / sizeof(water_files[0]);
    }
    *names = NULL;
    *owner_id = NULL;
    return 0;
}

static int test_fixture_viewer_path(const char *zoo_root, const char *test_id,
                                    int from_case_entry,
                                    char *relative, size_t relative_cap)
{
    const char *const *files = NULL;
    const char *owner_id = NULL;
    size_t n_files = test_fixture_names(test_id, &files, &owner_id);
    int has_scene = 0, has_viewer = 0;
    char owner_path[4096], digest[65];
    for (size_t i = 0; i < n_files; ++i) {
        has_scene |= strcmp(files[i], "scene.json") == 0;
        has_viewer |= strcmp(files[i], "zoo-viewer.html") == 0;
    }
    if (!has_scene || !has_viewer || !owner_id ||
        !join_test_path(owner_path, sizeof(owner_path), zoo_root, owner_id, "scene.json") ||
        aim_sha256_file_hex(owner_path, digest) != 0 ||
        !join_test_path(owner_path, sizeof(owner_path), zoo_root, owner_id, "zoo-viewer.html") ||
        aim_sha256_file_hex(owner_path, digest) != 0) return 0;
    int n;
    if (!from_case_entry)
        n = snprintf(relative, relative_cap, "%s/zoo-viewer.html", owner_id);
    else if (strcmp(owner_id, test_id) == 0)
        n = snprintf(relative, relative_cap, "zoo-viewer.html");
    else n = snprintf(relative, relative_cap, "../%s/zoo-viewer.html", owner_id);
    return n >= 0 && (size_t)n < relative_cap;
}

static int test_has_hosted_pair(const manual_test_info *test,
                                const manual_test_info *tests, size_t n_tests)
{
    if (!test->is_hosted) return 0;
    char base[AIM_MANUAL_TEST_NAME_MAX];
    snprintf(base, sizeof(base), "%s", test->name);
    char *suffix = strstr(base, "_hosted_internal");
    if (suffix) *suffix = '\0';
    else {
        size_t n = strlen(base);
        if (n < 7u || strcmp(base + n - 7u, "_hosted") != 0) return 0;
        base[n - 7u] = '\0';
    }
    return inventory_find_test(tests, n_tests, base) >= 0;
}

static int write_result_output(const char *zoo_root, const char *test_id,
                               const manual_ctest_receipt *receipt,
                               const manual_test_result *result,
                               char *leaf, size_t leaf_cap, char digest[65])
{
    if (!result->system_output || !result->system_output_size) return 0;
    char slug[256], unique_slug[280], file[320], path[4096];
    if (!receipt_slug(receipt->path, slug, sizeof(slug))) return -1;
    int slug_n = snprintf(unique_slug, sizeof(unique_slug), "%s-%.16s", slug, receipt->digest);
    if (slug_n < 0 || (size_t)slug_n >= sizeof(unique_slug)) return -1;
    int n = snprintf(file, sizeof(file), "result-%s.txt", unique_slug);
    if (n < 0 || (size_t)n >= sizeof(file) || strlen(file) >= leaf_cap ||
        !join_test_path(path, sizeof(path), zoo_root, test_id, file)) return -1;
    if (write_expected_text(path, result->system_output, 0) != 0 ||
        aim_sha256_file_hex(path, digest) != 0) return -1;
    snprintf(leaf, leaf_cap, "%s", file);
    return 1;
}

static int write_case_manifest(const char *path, const manual_test_info *test,
                               const char *source_sha256, const char *inventory_sha256,
                               const manual_ctest_receipt *receipts, size_t n_receipts,
                               const manual_test_info *tests, size_t n_tests,
                               const char *zoo_root)
{
    FILE *out = fopen(path, "wb");
    if (!out) { perror(path); return 0; }
    fputs("{\n  \"schema\": \"aim.test-zoo.case.v1\",\n  \"ctest_id\": ", out);
    json_write_string(out, test->name);
    fputs(",\n  \"purpose\": ", out);
    json_write_string(out, manual_test_measure(test->name));
    fputs(",\n  \"lane\": ", out);
    json_write_string(out, manual_test_lane(test));
    fputs(",\n  \"labels\": ", out);
    json_write_string(out, test->labels);
    fputs(",\n  \"working_directory\": ", out);
    json_write_string(out, test->working_directory);
    fputs(",\n  \"source_manifest_sha256\": ", out);
    json_write_string(out, source_sha256);
    fputs(",\n  \"source_manifest_file\": \"../source-sha256.txt\"", out);
    fputs(",\n  \"ctest_inventory_sha256\": ", out);
    json_write_string(out, inventory_sha256);
    fputs(",\n  \"registered_command_available\": ", out);
    fputs(test->command[0] ? "true" : "false", out);
    fputs(",\n  \"registered_command_argv\": [", out);
    {
        const char *p = test->command;
        int first = 1;
        while (*p) {
            const char *end = strchr(p, '\n');
            size_t n = end ? (size_t)(end - p) : strlen(p);
            const char *arg = strchr(p, ']');
            if (!arg || arg + 2 > p + n) break;
            arg += 2;
            char value[2048];
            size_t value_n = (size_t)((p + n) - arg);
            if (value_n >= sizeof(value)) value_n = sizeof(value) - 1u;
            memcpy(value, arg, value_n);
            value[value_n] = '\0';
            if (!first) fputs(", ", out);
            json_write_string(out, value);
            first = 0;
            p = end ? end + 1 : p + n;
        }
    }
    fputs("],\n  \"fixtures\": [", out);
    {
        const char *const *files = NULL;
        const char *owner_id = NULL;
        size_t n_files = test_fixture_names(test->name, &files, &owner_id);
        int first = 1;
        for (size_t i = 0; i < n_files; ++i) {
            char owner_path[4096], digest[65];
            if (!join_test_path(owner_path, sizeof(owner_path), zoo_root, owner_id, files[i]) ||
                aim_sha256_file_hex(owner_path, digest) != 0) continue;
            if (!first) fputs(",", out);
            fputs("\n    {\"path\": ", out);
            char relative[1024];
            if (strcmp(owner_id, test->name) == 0)
                snprintf(relative, sizeof(relative), "%s", files[i]);
            else snprintf(relative, sizeof(relative), "../%s/%s", owner_id, files[i]);
            json_write_string(out, relative);
            fputs(", \"sha256\": ", out);
            json_write_string(out, digest);
            fputc('}', out);
            first = 0;
        }
        if (!first) fputc('\n', out);
    }
    fputs("  ],\n  \"receipt_results\": [", out);
    int first_receipt = 1;
    for (size_t i = 0; i < n_receipts; ++i) {
        int index = receipt_result_find(&receipts[i], test->name);
        if (index < 0) continue;
        const manual_test_result *result = &receipts[i].cases[index];
        char result_leaf[320] = {0}, result_digest[65] = {0};
        int output_written = write_result_output(zoo_root, test->name, &receipts[i], result,
                                                 result_leaf, sizeof(result_leaf), result_digest);
        if (output_written < 0) { fclose(out); return 0; }
        if (!first_receipt) fputs(",", out);
        fputs("\n    {\"receipt\": ", out);
        json_write_string(out, receipts[i].archive_path);
        fputs(", \"receipt_sha256\": ", out);
        json_write_string(out, receipts[i].digest);
        fputs(", \"status\": ", out);
        json_write_string(out, test_result_status_name(result->status));
        if (result->has_seconds) fprintf(out, ", \"seconds\": %.9g", result->seconds);
        if (output_written) {
            fputs(", \"output_file\": ", out);
            json_write_string(out, result_leaf);
            fputs(", \"output_sha256\": ", out);
            json_write_string(out, result_digest);
        }
        fputs(", \"signoff\": ", out);
        json_write_string(out, receipts[i].signoff_verified ? "verified-current-serial" : "diagnostic-only");
        if (receipts[i].signoff_verified) {
            fputs(", \"signoff_scope\": ", out);
            json_write_string(out, receipts[i].signoff_scope);
            fputs(", \"signoff_scheduler\": ", out);
            json_write_string(out, receipts[i].signoff_scheduler);
            fputs(", \"signoff_file\": ", out);
            {
                char relative[sizeof(receipts[i].signoff_archive_path) + 4u];
                snprintf(relative, sizeof(relative), "../%s", receipts[i].signoff_archive_path);
                json_write_string(out, relative);
            }
            fputs(", \"signoff_sha256\": ", out);
            json_write_string(out, receipts[i].signoff_digest);
        }
        fputc('}', out);
        first_receipt = 0;
    }
    if (n_receipts) fputc('\n', out);
    fputs("  ]\n}\n", out);
    int failed = ferror(out);
    if (fclose(out) != 0 || failed) {
        fprintf(stderr, "Failed writing %s\n", path);
        return 0;
    }
    (void)tests;
    (void)n_tests;
    return 1;
}

static int write_zoo_case_entry(const char *zoo_root, const manual_test_info *test,
                                const char *source_sha256, const char *inventory_sha256,
                                const manual_ctest_receipt *receipts, size_t n_receipts,
                                const manual_test_info *tests, size_t n_tests,
                                char readme_sha256[65], char manifest_sha256[65])
{
    char case_dir[4096], readme_path[4096], manifest_path[4096];
    if (!join_path(case_dir, sizeof(case_dir), zoo_root, test->name) ||
        !join_path(readme_path, sizeof(readme_path), case_dir, "README.adoc") ||
        !join_path(manifest_path, sizeof(manifest_path), case_dir, "manifest.json")) return 0;
    FILE *out = fopen(readme_path, "wb");
    if (!out) { perror(readme_path); return 0; }
    fprintf(out, "= AIM CTest case `%s`\n\n", test->name);
    fprintf(out, "* *What it measures:* %s\n", manual_test_measure(test->name));
    fprintf(out, "* *Implementation:* %s\n", manual_test_lane(test));
    fprintf(out, "* *CTest labels:* `%s`\n", test->labels[0] ? test->labels : "none");
    fprintf(out, "* *Source manifest:* link:../source-sha256.txt[SHA-256 `%s`]\n", source_sha256);
    fprintf(out, "* *Current CTest inventory SHA-256:* `%s`\n\n", inventory_sha256);
    fprintf(out, "== Reproduce this case\n\n[source,sh]\n----\n"
                 "ctest --test-dir <build-tree> -j1 -V -R '");
    if (!write_ctest_regex(out, test->name)) { fclose(out); return 0; }
    fputs("'\n----\n\n", out);
    fprintf(out, "The registered CTest case runs with working directory `%s`.\n\n",
            test->working_directory[0] ? test->working_directory : "(not recorded)");
    if (test->command[0])
        fprintf(out, "The current CTest inventory provides its exact argument vector:\n\n[source,text]\n----\n%s----\n\n",
                test->command);
    else
        fputs("This CTest JSON version does not expose the underlying executable argument vector. "
              "The exact per-ID CTest selector above is the reproducible command; the test registration "
              "and source files are bound by the source manifest.\n\n", out);

    const char *const *fixture_files = NULL;
    const char *fixture_owner = NULL;
    size_t n_fixture_files = test_fixture_names(test->name, &fixture_files, &fixture_owner);
    if (n_fixture_files) {
        fprintf(out, "== Staged fixture and graph assets\n\n");
        size_t fixture_written = 0;
        for (size_t i = 0; i < n_fixture_files; ++i) {
            char fixture_path[4096], digest[65], relative[1024];
            if (!join_test_path(fixture_path, sizeof(fixture_path), zoo_root, fixture_owner, fixture_files[i]) ||
                aim_sha256_file_hex(fixture_path, digest) != 0) continue;
            if (strcmp(fixture_owner, test->name) == 0)
                snprintf(relative, sizeof(relative), "%s", fixture_files[i]);
            else snprintf(relative, sizeof(relative), "../%s/%s", fixture_owner, fixture_files[i]);
            fprintf(out, "* link:%s[%s] — SHA-256 `%s`\n", relative, fixture_files[i], digest);
            ++fixture_written;
        }
        for (size_t i = 0; i < n_fixture_files; ++i) {
            if (strcmp(fixture_files[i], "molecular-graph.svg") != 0) continue;
            char graph_path[4096], graph_digest[65], relative[1024];
            if (!join_test_path(graph_path, sizeof(graph_path), zoo_root, fixture_owner,
                                fixture_files[i]) ||
                aim_sha256_file_hex(graph_path, graph_digest) != 0) break;
            if (strcmp(fixture_owner, test->name) == 0)
                snprintf(relative, sizeof(relative), "%s", fixture_files[i]);
            else snprintf(relative, sizeof(relative), "../%s/%s", fixture_owner, fixture_files[i]);
            fprintf(out, "\n.Case-specific molecular graph.\nimage::%s[]\n", relative);
            break;
        }
        char viewer_relative[1024];
        if (test_fixture_viewer_path(zoo_root, test->name, 1,
                                     viewer_relative, sizeof(viewer_relative)))
            fprintf(out, "\n.Interactive molecular scene and field paths.\n"
                         "link:%s[Open the interactive viewer]\n", viewer_relative);
        if (!fixture_written)
            fputs("No staged fixture assets were configured for this test. Its source and registered CTest metadata are included in the source-manifest file above.\n", out);
        fputc('\n', out);
    }
    fprintf(out, "== Result observations\n\n");
    int observed = 0;
    for (size_t r = 0; r < n_receipts; ++r) {
        int index = receipt_result_find(&receipts[r], test->name);
        if (index < 0) continue;
        const manual_test_result *result = &receipts[r].cases[index];
        char result_file[320] = {0}, result_sha[65] = {0};
        int output_written = write_result_output(zoo_root, test->name, &receipts[r], result,
                                                 result_file, sizeof(result_file), result_sha);
        if (output_written < 0) { fclose(out); return 0; }
        fprintf(out, "* link:../%s[%s], SHA-256 `%s`: **%s**",
                receipts[r].archive_path, path_basename(receipts[r].path), receipts[r].digest,
                test_result_status_name(result->status));
        if (result->has_seconds) fprintf(out, " (%.6g s)", result->seconds);
        if (output_written)
            fprintf(out, "; link:%s[recorded standard output] (SHA-256 `%s`)", result_file, result_sha);
        if (receipts[r].signoff_verified)
            fprintf(out, "; current `%s` serial signoff verified; link:../%s[sidecar] (SHA-256 `%s`)",
                    receipts[r].signoff_scope, receipts[r].signoff_archive_path,
                    receipts[r].signoff_digest);
        else fputs("; diagnostic only, not release signoff", out);
        fputc('\n', out);
        observed = 1;
    }
    if (!observed) fputs("No supplied receipt reports this case. Its run state is **not reported**.\n", out);
    fputs("\n", out);
    fputs("== Local provenance files\n\n* `manifest.json` binds this case to the source and current CTest inventory.\n"
          "* `../source-sha256.txt` lists the hashed test sources, fixtures, and build specifications.\n"
          "* The local Zoo root is `zoo/aim/tests/` in the build tree.\n", out);
    int failed = ferror(out);
    if (fclose(out) != 0 || failed) {
        fprintf(stderr, "Failed writing %s\n", readme_path);
        return 0;
    }
    if (!write_case_manifest(manifest_path, test, source_sha256, inventory_sha256,
                             receipts, n_receipts, tests, n_tests, zoo_root) ||
        aim_sha256_file_hex(readme_path, readme_sha256) != 0 ||
        aim_sha256_file_hex(manifest_path, manifest_sha256) != 0) return 0;
    return 1;
}

static int write_zoo_index(const char *zoo_root, const manual_test_info *tests,
                           size_t n_tests, const manual_ctest_receipt *receipts,
                           size_t n_receipts, const char *source_sha256,
                           const char *inventory_sha256, char index_sha256[65])
{
    char index_path[4096];
    if (!join_path(index_path, sizeof(index_path), zoo_root, "index.adoc")) return 0;
    size_t modular = 0, hosted = 0, paired = 0;
    for (size_t i = 0; i < n_tests; ++i) {
        if (tests[i].is_hosted) {
            ++hosted;
            if (test_has_hosted_pair(&tests[i], tests, n_tests)) ++paired;
        } else ++modular;
    }
    FILE *out = fopen(index_path, "wb");
    if (!out) { perror(index_path); return 0; }
    fputs("= AIM test Zoo\n\n"
          "This local index lists the current CTest inventory and its generated per-case entry. "
          "It does not run tests. Entries with no receipt stay unreported.\n\n", out);
    fprintf(out, "* Current registered CTest cases: %zu\n"
                 "* Modular cases: %zu\n* Hosted bundle cases: %zu\n"
                 "* Hosted cases with a modular name pair: %zu\n"
                 "* Source-manifest: link:source-sha256.txt[SHA-256 `%s`]\n"
                 "* Current CTest inventory SHA-256: `%s`\n\n",
            n_tests, modular, hosted, paired, source_sha256, inventory_sha256);
    fputs("[cols=\"3,3,1,2\",options=\"header\"]\n|===\n"
          "| Exact CTest ID | Measurement | Implementation | Labels\n", out);
    for (size_t i = 0; i < n_tests; ++i) {
        fprintf(out, "| link:%s/README.adoc[`%s`]", tests[i].name, tests[i].name);
        char viewer_relative[1024];
        if (test_fixture_viewer_path(zoo_root, tests[i].name, 0,
                                     viewer_relative, sizeof(viewer_relative)))
            fprintf(out, " · link:%s[interactive molecular scene]", viewer_relative);
        fputs(" | ", out);
        write_adoc_cell(out, manual_test_measure(tests[i].name));
        fprintf(out, " | %s | `%s`\n", manual_test_lane(&tests[i]), tests[i].labels);
    }
    fputs("|===\n\n", out);
    if (!n_receipts) {
        fputs("No CTest result receipt was explicitly supplied. Every case is listed as a registered command; "
              "no pass, failure, skip, or run is inferred.\n", out);
        fputs("\nFor release signoff, configure `AIM_MANUAL_REQUIRE_CTEST_SIGNOFF=ON` with an explicit "
              "JUnit receipt and matching signoff sidecar. After a full serial run, create the sidecar "
              "with the C17 generator using the current `ctest-inventory.json` and `source-sha256.txt`, "
              "scope `all`, scheduler `serial`, then supply both paths through "
              "`AIM_MANUAL_CTEST_RECEIPTS` and `AIM_MANUAL_CTEST_SIGNOFF_RECEIPTS`. The generator "
              "checks the receipt against the current source-manifest and inventory digests.\n", out);
        fputs("\n[source,sh]\n----\n"
              "<aim_manual_gen> --write-test-signoff \\\n"
              "  <build-tree>/zoo/aim/tests/ctest-inventory.json \\\n"
              "  <build-tree>/manual/generated/source-sha256.txt \\\n"
              "  <junit.xml> all serial <signoff.json>\n----\n", out);
    }
    if (n_receipts) {
        fputs("== Supplied CTest receipts\n\n"
              "A raw JUnit report is diagnostic only. It records the tested names and outputs, but does not "
              "bind those results to the current source manifest and test inventory. A matching current "
              "serial signoff sidecar is required before any receipt can count for release.\n\n", out);
        for (size_t r = 0; r < n_receipts; ++r) {
            const manual_ctest_receipt *receipt = &receipts[r];
            size_t passed = receipt->n_cases - (size_t)(receipt->actual_failures + receipt->actual_errors +
                              receipt->actual_skipped + receipt->actual_not_run);
            int not_in_inventory = receipt->unknown_cases;
            size_t missing_current = receipt_missing_current_tests(receipt, tests, n_tests);
            fprintf(out, "=== link:%s[`%s`]\n\n"
                         "SHA-256 `%s`; timestamp `%s`; %zu reported cases, %zu passed, %d failed, "
                         "%d errors, %d skipped, %d explicitly not run; %d names absent from the current "
                         "inventory; %zu current inventory cases not present in this receipt.\n\n",
                    receipt->archive_path, path_basename(receipt->path), receipt->digest,
                    receipt->timestamp[0] ? receipt->timestamp : "not recorded",
                    receipt->n_cases, passed, receipt->actual_failures, receipt->actual_errors,
                    receipt->actual_skipped, receipt->actual_not_run, not_in_inventory,
                    missing_current);
            if (receipt->signoff_verified)
                fprintf(out, "**Current serial signoff verified** for `%s`; link:%s[sidecar] (SHA-256 `%s`).\n\n",
                        receipt->signoff_scope, receipt->signoff_archive_path,
                        receipt->signoff_digest);
            else fputs("**Diagnostic only.** This receipt is not bound to the current source and inventory.\n\n", out);
            write_receipt_status_table(out, receipt, tests, n_tests);
        }
    }
    fputs("Local per-case Zoo entries are under `zoo/aim/tests/` in the build tree and are staged into the local asset mirror.\n", out);
    int failed = ferror(out);
    if (fclose(out) != 0 || failed || aim_sha256_file_hex(index_path, index_sha256) != 0) return 0;
    return 1;
}

static int write_zoo_root_manifest(const char *path, const manual_test_info *tests,
                                   size_t n_tests, const manual_ctest_receipt *receipts,
                                   size_t n_receipts, const char *source_sha256,
                                   const char *inventory_sha256, const char *index_sha256,
                                   char (*readme_sha256)[65], char (*case_sha256)[65])
{
    char temporary[4096];
    int n = snprintf(temporary, sizeof(temporary), "%s.new", path);
    if (n < 0 || (size_t)n >= sizeof(temporary)) return 0;
    FILE *out = fopen(temporary, "wb");
    if (!out) { perror(temporary); return 0; }
    fputs("{\n  \"schema\": \"aim.test-zoo.v1\",\n  \"source_manifest_sha256\": ", out);
    json_write_string(out, source_sha256);
    fputs(",\n  \"source_manifest_file\": \"source-sha256.txt\"", out);
    fputs(",\n  \"ctest_inventory_sha256\": ", out);
    json_write_string(out, inventory_sha256);
    fputs(",\n  \"index_adoc_sha256\": ", out);
    json_write_string(out, index_sha256);
    fprintf(out, ",\n  \"test_count\": %zu,\n  \"tests\": [", n_tests);
    for (size_t i = 0; i < n_tests; ++i) {
        if (i) fputc(',', out);
        fputs("\n    {\"id\": ", out);
        json_write_string(out, tests[i].name);
        fputs(", \"entry_sha256\": ", out);
        json_write_string(out, readme_sha256[i]);
        fputs(", \"case_manifest_sha256\": ", out);
        json_write_string(out, case_sha256[i]);
        fputc('}', out);
    }
    if (n_tests) fputc('\n', out);
    fprintf(out, "  ],\n  \"receipt_count\": %zu,\n  \"receipts\": [", n_receipts);
    for (size_t i = 0; i < n_receipts; ++i) {
        if (i) fputc(',', out);
        fputs("\n    {\"file\": ", out);
        json_write_string(out, receipts[i].archive_path);
        fputs(", \"sha256\": ", out);
        json_write_string(out, receipts[i].digest);
        fputs(", \"signoff\": ", out);
        json_write_string(out, receipts[i].signoff_verified ? "verified-current-serial" : "diagnostic-only");
        fputs(", \"signoff_scope\": ", out);
        json_write_string(out, receipts[i].signoff_scope);
        fputs(", \"signoff_scheduler\": ", out);
        json_write_string(out, receipts[i].signoff_scheduler);
        fputs(", \"signoff_file\": ", out);
        json_write_string(out, receipts[i].signoff_archive_path);
        fputs(", \"signoff_sha256\": ", out);
        json_write_string(out, receipts[i].signoff_digest);
        fprintf(out, ", \"reported_cases\": %zu, \"failures\": %d, \"errors\": %d, \"skipped\": %d, \"not_run\": %d, \"unknown_ids\": %d, \"duplicate_ids\": %d}",
                receipts[i].n_cases, receipts[i].actual_failures,
                receipts[i].actual_errors, receipts[i].actual_skipped,
                receipts[i].actual_not_run, receipts[i].unknown_cases,
                receipts[i].duplicate_cases);
    }
    if (n_receipts) fputc('\n', out);
    fputs("  ]\n}\n", out);
    int failed = ferror(out);
    if (fclose(out) != 0 || failed) { remove(temporary); return 0; }
    return replace_generated_file(temporary, path) == 0;
}

static int write_test_inventory_adoc(const char *path,
                                     const manual_test_info *tests, size_t n_tests,
                                     const manual_ctest_receipt *receipts, size_t n_receipts,
                                     const char *source_sha256, const char *inventory_sha256)
{
    FILE *out = fopen(path, "wb");
    if (!out) { perror(path); return 0; }
    size_t modular = 0, hosted = 0, paired = 0;
    for (size_t i = 0; i < n_tests; ++i) {
        if (tests[i].is_hosted) {
            ++hosted;
            if (test_has_hosted_pair(&tests[i], tests, n_tests)) ++paired;
        } else ++modular;
    }
    fprintf(out, "=== Current AIM CTest inventory and result receipts\n\n"
                 "This inventory is generated from CTest's current `--show-only=json-v1` output. "
                 "Inventory SHA-256: `%s`. Source-manifest SHA-256: `%s`.\n\n"
                 "Registered cases: %zu (%zu modular, %zu hosted-bundle, %zu hosted cases with a modular name pair). "
                 "The generator does not execute tests; per-case reproduction uses serial `ctest -j1`.\n\n"
                 "The local case Zoo is at `zoo/aim/tests/` in the build tree and contains `index.html`, per-case README pages, fixture links, "
                 "and a SHA-256 manifest. It is staged in the local asset mirror but not synced externally.\n\n",
            inventory_sha256, source_sha256, n_tests, modular, hosted, paired);
    fputs("Release signoff requires `AIM_MANUAL_REQUIRE_CTEST_SIGNOFF=ON`, an explicit JUnit receipt, "
          "and a sidecar for scope `all` with scheduler `serial`. The C17 generator accepts the receipt "
          "only when it passes every current inventory ID and matches both the current source-manifest "
          "and inventory SHA-256 values.\n\n", out);
    fputs("To prepare the current bindings, generate the source lock and inventory, run the full CTest "
          "inventory serially with JUnit output, create the sidecar, then configure the manual with both "
          "receipt paths and the required-signoff option:\n\n[source,sh]\n----\n"
          "cmake --build <build-tree> --parallel\n"
          "cmake --build <build-tree> --target aim_manual_source_lock aim_manual_test_zoo\n"
          "ctest --test-dir <build-tree> -j1 --output-junit <junit.xml>\n"
          "<aim_manual_gen> --write-test-signoff \\\n"
          "  <build-tree>/zoo/aim/tests/ctest-inventory.json \\\n"
          "  <build-tree>/manual/generated/source-sha256.txt \\\n"
          "  <junit.xml> all serial <signoff.json>\n"
          "cmake -S . -B <build-tree> \\\n"
          "  -DAIM_MANUAL_CTEST_RECEIPTS=<junit.xml> \\\n"
          "  -DAIM_MANUAL_CTEST_SIGNOFF_RECEIPTS=<signoff.json> \\\n"
          "  -DAIM_MANUAL_REQUIRE_CTEST_SIGNOFF=ON\n----\n\n", out);
    fputs("[cols=\"3,4,1,2\",options=\"header\"]\n|===\n"
          "| Exact CTest ID | Measurement | Implementation | Labels\n", out);
    for (size_t i = 0; i < n_tests; ++i) {
        fprintf(out, "| `%s` | ", tests[i].name);
        write_adoc_cell(out, manual_test_measure(tests[i].name));
        fprintf(out, " | %s | `%s`\n", manual_test_lane(&tests[i]),
                tests[i].labels[0] ? tests[i].labels : "none");
    }
    fputs("|===\n\n", out);
    if (!n_receipts) {
        fputs("No CTest result receipt was explicitly supplied. All result states are **not reported**; "
              "the registered inventory must not be read as a test run.\n", out);
    } else {
        fputs("==== Explicit CTest result receipts\n\n"
              "JUnit files without a matching source- and inventory-bound serial signoff are diagnostics only. "
              "Their SHA-256 identifies the report bytes but does not make them release evidence.\n\n", out);
        for (size_t r = 0; r < n_receipts; ++r) {
            const manual_ctest_receipt *receipt = &receipts[r];
            size_t passed = receipt->n_cases - (size_t)(receipt->actual_failures + receipt->actual_errors +
                              receipt->actual_skipped + receipt->actual_not_run);
            int unknown = receipt->unknown_cases;
            size_t missing_current = receipt_missing_current_tests(receipt, tests, n_tests);
            fprintf(out, "===== `%s`\n\n"
                         "Receipt SHA-256 `%s`; timestamp `%s`; %zu cases reported: %zu passed, %d failed, "
                         "%d errors, %d skipped, %d explicitly not run, %d IDs absent from this inventory. "
                         "%zu currently registered IDs are not present in this receipt.\n\n",
                    path_basename(receipt->path), receipt->digest,
                    receipt->timestamp[0] ? receipt->timestamp : "not recorded",
                    receipt->n_cases, passed, receipt->actual_failures, receipt->actual_errors,
                    receipt->actual_skipped, receipt->actual_not_run, unknown,
                    missing_current);
            if (receipt->signoff_verified)
                fprintf(out, "**Verified current serial signoff** for scope `%s`, sidecar SHA-256 `%s`.\n\n",
                        receipt->signoff_scope, receipt->signoff_digest);
            else fputs("**Diagnostic only.** No valid sidecar binds this receipt to the current source and inventory.\n\n", out);
            write_receipt_status_table(out, receipt, tests, n_tests);
        }
    }
    int failed = ferror(out);
    if (fclose(out) != 0 || failed) {
        fprintf(stderr, "Failed writing %s\n", path);
        return 0;
    }
    return 1;
}

static void free_manual_receipt(manual_ctest_receipt *receipt)
{
    if (!receipt->cases) return;
    for (size_t i = 0; i < receipt->n_cases; ++i) free(receipt->cases[i].system_output);
    free(receipt->cases);
    receipt->cases = NULL;
}

static int generate_test_zoo(const char *inventory_path, const char *source_manifest_path,
                             const char *output_adoc, const char *zoo_root,
                             char **receipt_paths, size_t n_receipts,
                             char **signoff_paths, size_t n_signoffs,
                             int require_signoff)
{
    manual_test_info *tests = NULL;
    size_t n_tests = 0;
    char inventory_sha256[65], source_sha256[65];
    if (!parse_ctest_inventory(inventory_path, &tests, &n_tests, inventory_sha256) ||
        aim_sha256_file_hex(source_manifest_path, source_sha256) != 0) {
        free(tests);
        return 1;
    }
    manual_ctest_receipt *receipts = calloc(n_receipts ? n_receipts : 1u, sizeof(*receipts));
    if (!receipts) { free(tests); return 1; }
    for (size_t i = 0; i < n_receipts; ++i) {
        for (size_t j = 0; j < i; ++j) {
            if (strcmp(receipt_paths[i], receipt_paths[j]) == 0) {
                fprintf(stderr, "Duplicate CTest result receipt: %s\n", receipt_paths[i]);
                for (size_t k = 0; k < i; ++k) free_manual_receipt(&receipts[k]);
                free(receipts);
                free(tests);
                return 1;
            }
        }
        if (!parse_junit_receipt(receipt_paths[i], tests, n_tests, &receipts[i])) {
            for (size_t k = 0; k <= i; ++k) free_manual_receipt(&receipts[k]);
            free(receipts);
            free(tests);
            return 1;
        }
    }
    size_t verified_signoffs = 0, verified_all_signoffs = 0;
    for (size_t i = 0; i < n_signoffs; ++i) {
        manual_signoff_info signoff;
        char sidecar_digest[65];
        memset(&signoff, 0, sizeof(signoff));
        if (!parse_signoff_file(signoff_paths[i], &signoff, sidecar_digest)) continue;
        int matched = 0;
        for (size_t r = 0; r < n_receipts; ++r) {
            if (strcmp(receipts[r].digest, signoff.junit_sha256) == 0) {
                matched = 1;
                if (verify_ctest_signoff(&receipts[r], tests, n_tests, inventory_sha256,
                                         source_sha256, &signoff, sidecar_digest)) {
                    if (!archive_input_file(zoo_root, signoff_paths[i], sidecar_digest,
                                            "signoff", "json",
                                            receipts[r].signoff_archive_path,
                                            sizeof(receipts[r].signoff_archive_path))) {
                        for (size_t k = 0; k < n_receipts; ++k) free_manual_receipt(&receipts[k]);
                        free(receipts);
                        free(tests);
                        return 1;
                    }
                    ++verified_signoffs;
                    if (strcmp(signoff.scope, "all") == 0) ++verified_all_signoffs;
                }
            }
        }
        if (!matched) fprintf(stderr, "Signoff metadata matches no supplied JUnit receipt: %s\n", signoff_paths[i]);
    }
    if (require_signoff && verified_all_signoffs == 0) {
        fputs("AIM_MANUAL_REQUIRE_CTEST_SIGNOFF is ON, but no current complete, passing serial all-tests CTest receipt is verified.\n", stderr);
        for (size_t r = 0; r < n_receipts; ++r) free_manual_receipt(&receipts[r]);
        free(receipts);
        free(tests);
        return 1;
    }

    char (*readme_hashes)[65] = calloc(n_tests ? n_tests : 1u, sizeof(*readme_hashes));
    char (*case_hashes)[65] = calloc(n_tests ? n_tests : 1u, sizeof(*case_hashes));
    if (!readme_hashes || !case_hashes) {
        free(readme_hashes); free(case_hashes);
        for (size_t r = 0; r < n_receipts; ++r) free_manual_receipt(&receipts[r]);
        free(receipts); free(tests);
        return 1;
    }
    for (size_t r = 0; r < n_receipts; ++r) {
        if (!archive_receipt(zoo_root, &receipts[r])) {
            free(readme_hashes); free(case_hashes);
            for (size_t k = 0; k < n_receipts; ++k) free_manual_receipt(&receipts[k]);
            free(receipts); free(tests);
            return 1;
        }
    }
    int *entry_ok = calloc(n_tests ? n_tests : 1u, sizeof(*entry_ok));
    if (!entry_ok) {
        free(readme_hashes); free(case_hashes);
        for (size_t r = 0; r < n_receipts; ++r) free_manual_receipt(&receipts[r]);
        free(receipts); free(tests);
        return 1;
    }
    long long entry_i;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8)
#endif
    for (entry_i = 0; entry_i < (long long)n_tests; ++entry_i) {
        const size_t i = (size_t)entry_i;
        entry_ok[i] = write_zoo_case_entry(zoo_root, &tests[i], source_sha256, inventory_sha256,
                                           receipts, n_receipts, tests, n_tests,
                                           readme_hashes[i], case_hashes[i]);
    }
    for (size_t i = 0; i < n_tests; ++i) {
        if (!entry_ok[i]) {
            free(entry_ok);
            free(readme_hashes); free(case_hashes);
            for (size_t r = 0; r < n_receipts; ++r) free_manual_receipt(&receipts[r]);
            free(receipts); free(tests);
            return 1;
        }
    }
    free(entry_ok);
    char index_sha256[65], root_manifest_path[4096];
    if (!write_zoo_index(zoo_root, tests, n_tests, receipts, n_receipts,
                         source_sha256, inventory_sha256, index_sha256) ||
        !join_path(root_manifest_path, sizeof(root_manifest_path), zoo_root, "manifest.json") ||
        !write_zoo_root_manifest(root_manifest_path, tests, n_tests, receipts, n_receipts,
                                 source_sha256, inventory_sha256, index_sha256,
                                 readme_hashes, case_hashes) ||
        !write_test_inventory_adoc(output_adoc, tests, n_tests, receipts, n_receipts,
                                   source_sha256, inventory_sha256)) {
        free(readme_hashes); free(case_hashes);
        for (size_t r = 0; r < n_receipts; ++r) free_manual_receipt(&receipts[r]);
        free(receipts); free(tests);
        return 1;
    }
    printf("GENERATED CTest inventory for %zu cases and local Zoo entries at %s (%zu verified serial signoffs).\n",
           n_tests, zoo_root, verified_signoffs);
    free(readme_hashes); free(case_hashes);
    for (size_t r = 0; r < n_receipts; ++r) free_manual_receipt(&receipts[r]);
    free(receipts);
    free(tests);
    return 0;
}

static int write_test_signoff(const char *inventory_path, const char *source_manifest_path,
                              const char *junit_path, const char *scope,
                              const char *scheduler, const char *output_path)
{
    manual_test_info *tests = NULL;
    size_t n_tests = 0;
    char inventory_sha256[65], source_sha256[65];
    manual_ctest_receipt receipt;
    manual_signoff_info signoff;
    char signoff_digest[65] = {0};
    memset(&receipt, 0, sizeof(receipt));
    memset(&signoff, 0, sizeof(signoff));
    if (strcmp(scheduler, "serial") != 0 ||
        !parse_ctest_inventory(inventory_path, &tests, &n_tests, inventory_sha256) ||
        aim_sha256_file_hex(source_manifest_path, source_sha256) != 0 ||
        !parse_junit_receipt(junit_path, tests, n_tests, &receipt)) {
        free(tests);
        free_manual_receipt(&receipt);
        return 1;
    }
    snprintf(signoff.scope, sizeof(signoff.scope), "%s", scope);
    snprintf(signoff.scheduler, sizeof(signoff.scheduler), "%s", scheduler);
    snprintf(signoff.inventory_sha256, sizeof(signoff.inventory_sha256), "%s", inventory_sha256);
    snprintf(signoff.source_sha256, sizeof(signoff.source_sha256), "%s", source_sha256);
    snprintf(signoff.junit_sha256, sizeof(signoff.junit_sha256), "%s", receipt.digest);
    for (size_t i = 0; i < n_tests; ++i)
        if (scope_matches_test(scope, &tests[i])) ++signoff.case_count;
    if (!verify_ctest_signoff(&receipt, tests, n_tests, inventory_sha256, source_sha256,
                              &signoff, signoff_digest)) {
        fprintf(stderr, "Receipt does not contain a complete, all-passing serial run of scope `%s`.\n", scope);
        free(tests); free_manual_receipt(&receipt);
        return 1;
    }
    char json[1024];
    int n = snprintf(json, sizeof(json),
                     "{\n  \"schema\": \"aim.ctest.signoff.v1\",\n"
                     "  \"scope\": \"%s\",\n  \"scheduler\": \"serial\",\n"
                     "  \"case_count\": %d,\n  \"inventory_sha256\": \"%s\",\n"
                     "  \"source_sha256\": \"%s\",\n  \"junit_sha256\": \"%s\"\n}\n",
                     scope, signoff.case_count, inventory_sha256, source_sha256, receipt.digest);
    if (n < 0 || (size_t)n >= sizeof(json) || write_expected_text(output_path, json, 0) != 0) {
        free(tests); free_manual_receipt(&receipt);
        return 1;
    }
    printf("WROTE verified CTest signoff metadata for %s (%s, %s).\n", path_basename(junit_path), scope, scheduler);
    free(tests);
    free_manual_receipt(&receipt);
    return 0;
}

typedef struct qc_prog_entry {
    char opt[64];
    char slug[64];
    char repo[64];
    const char *domain;
    const char *rep;
    const char *workflow;
    int is_private;
    int output_only;
} qc_prog_entry;

static void classify_qc_host(qc_prog_entry *e)
{
    const char *s = e->slug;
    e->domain = "Electronic Structure / Molecular DFT & Wavefunction";
    e->rep = "Orbital expansion or reduced density matrix, with centers, occupations, and normalization supplied by the host.";
    e->workflow = "Transfer the molecular wavefunction or one-particle density matrix and verify its electron count. For BIE, specify the two-particle density or the single-determinant reconstruction.";
    e->is_private = (strcmp(s, "columbus") == 0 || strcmp(s, "cpmd") == 0 || strcmp(s, "gamess") == 0);

    if (strcmp(s, "dirac") == 0 || strcmp(s, "chronusq") == 0) {
        e->domain = "Four-Component / Exact Two-Component Relativistic Dirac--Maxwell";
        e->rep = "Spinor / Quaternion Kramers pairs (latexmath:[J^{0} = \\rho_L + \\rho_S], Coulomb/Gaunt/Breit)";
        e->workflow = "Retain all occupied large and small components. Select `J0_space` in the options passed to `aim_selector_source_create` and check total charge against the occupied spinors.";
        if (strcmp(s, "dirac") == 0) {
            e->workflow =
                "The documented H2 DHF cases check WFX and AIM-H5 topology for selected states. A separate "
                "full Dirac--Coulomb native export includes all LL, LS and SS Coulomb classes and verifies "
                "both formats, the phase-aligned converted WFX density and spatial J0 basin analysis with "
                "BIE disabled. The earlier active-cumulant operator route refuses unavailable pair coverage. "
                "Coverage remains limited to each named state and requested analysis.";
        } else {
            e->workflow =
                "AIM 1.1.0 pins ChronusQ branch aim at commit 38e6ec7c331b1c023c9c0a9b835f179ba5244bce "
                "with vendored hosted AIM 1.1.0 (ILP64, dbf9df7128d7dac79a549a8cb6250735433586d9) and "
                "qualifies 11 runnable showcase decks across five pillars (examples/aim/ in ChronusQ). "
                "Pillar 1 (01_h2o_1c_casscf_bie, 1c SA-CASSCF(2,2)/6-31G(d)) passes punctured_maxwell_ray "
                "with dN=-5.16e-8, sum_L=-5.60e-7, dE=+0.000328 Ha (tol 0.009 Ha), and analytic native "
                "residuals below 2e-12 Ha. Pillar 2a (02a_h2o_4c_dcb_dhf, finite-Gaussian 4C-DCB DHF/STO-3G, "
                "installed as share/aim/examples/h2o_4c_dcb.wfx) uses J0_space on the stationary rank4=3 "
                "worldline ridge (--bie off runs in about 25 s on 4 threads; --bie auto invokes full "
                "punctured_maxwell_field integration, roughly an hour on 8 cores; topological_component_sum "
                "runs in under a minute). Pillar 2b (02b_h2o_4c_dcb_casci, 4C-DCB CASCI(2,4)/STO-3G) "
                "records bie_status=unavailable (field_pair_density_unsupported) under --bie auto while "
                "contracting the correlated active 2-RDM cumulant analytically via Hermite Hartree modes "
                "(dE_one_electron=-1.705e-13 Ha, dE_two_electron=+1.421e-14 Ha under explicit "
                "topological_component_sum). Pillar 3 (03a HD+ NEOSS, 03b HD+ 2c NEO-FCI, 03c HCN 1c "
                "NEO-CASCI(4,4) with quantum proton) verifies mass-conormal zero-flux integrations in "
                "joint coordinates (closures 5.63e-8, 2.38e-6, and 2.78e-6 against classical comparator "
                "slices and explicit joint versus marginal expectation values). Pillar 4 (04_h2o_rt_tdhf) "
                "exports 20 complete AIM Full Frame TD snapshots in rt_frames.wfx and rt_frames.aimh5 "
                "for driven spacetime analysis (frame 0 shows laser-broken C1 symmetry at 1.9e-7 "
                "orbital leakage, dN=-4.89e-8, dE=+0.000964 Ha, native_terms_reason=host_energy_manifest_absent, "
                "status=partial). Pillar 5 "
                "(05a KS-DFT, 05b RI/CD, 05c 2C-X2C Ag2, 05d U91+ p-only shell) checks honest refusals "
                "including declared_by_host, host_energy_manifest_absent, and CONVENTIONS K3 "
                "no_isolated_attractor (38 degenerate zeros). "
                "Earlier rolling controls (H atom UHF, registered RHF water, finite-nucleus He 4C-DCB, "
                "He triplet LS, and the O2 30-AO ROHF oracle comparison with UNCLASSIFIED native Hessian) "
                "remain retained as immutable historical revisions. "
                "Coverage is limited to the documented states and operators in each case record.";
        }
    } else if (strcmp(s, "grasp") == 0) {
        e->domain = "Fully relativistic atomic structure and multiconfiguration Dirac--Hartree--Fock";
        e->rep = "Numerical large and small radial spinor components, spherical spin-angular functions and state-specific configuration state functions";
        e->workflow = "The later atomic qualification campaign targets every neutral atom H--Og in sequence with DIRAC/Dyall v2z, GRASP numerical radial spinors and AIM analysis at the matched Dirac--Coulomb configuration-average reference rung. Record native convergence, occupation weights, radial electron count, energy and model differences for each element. Preserve the native radial grid, P and Q spinor components, nuclear distribution and mass, angular labels, state mixing and Hamiltonian. Compare native radial density and its integral with AIM's independent evaluator using complete angular multiplets or explicitly selected magnetic substates. Keep each relativistic correction and pair-density coverage explicit. Native radial data require a numerical AIM-H5 representation or an in-process density source. A Gaussian fit is a separately qualified approximation. Source: https://github.com/compas/grasp[GRASP].";
    } else if (strcmp(s, "bagel") == 0 || strcmp(s, "pyscf") == 0) {
        e->domain = "Molecular electronic structure and four-component multireference methods";
        e->rep = "Scalar orbitals or complex spinors with state-specific 1-RDMs and 2-RDMs for supported solvers.";
        e->workflow = "Select the native root and density kind in the exported WFX or AIM-H5. For a four-component calculation, retain both spinor components and use `J0_space`. Match the pair density and Hamiltonian to the same root for the molecular and regional BIE comparison. An active-space pair needs a verified full-space reconstruction when inactive electrons contribute.";
    } else if (strcmp(s, "respect") == 0) {
        e->domain = "Relativistic spectroscopy with two- and four-component Hamiltonians";
        e->rep = "Planned import of spatial density or spectroscopy output from a licensed local installation.";
        e->workflow = "For future qualification, start with a four-component molecular calculation and preserve the Hamiltonian, nuclear model, basis and native output. Compare the imported spatial density with independent native samples. Qualify an NMR or EPR observable only after its operator and required state data are available.";
    } else if (strcmp(s, "pybertha") == 0) {
        e->domain = "Four-component Dirac--Kohn--Sham electronic structure";
        e->rep = "Large and small components of the occupied spinors for the spatial density and current.";
        e->workflow = "Compare `J0_space` from the WFX and AIM-H5 with a native orbital-density reference. BERTHA's fitted grid density is a separate comparison. Retain the frame time for a time-dependent export. An energy comparison requires the native exchange-correlation functional in addition to the matched spinor density and Coulomb terms.";
    } else if (strcmp(s, "pyscf_cneo") == 0 || strcmp(s, "openlowdin") == 0) {
        e->domain = "Multicomponent / Non-Born--Oppenheimer Quantum Chemistry";
        e->rep = "Electronic + quantized proton/deuteron/muon densities (`Gamma_MC`)";
        e->workflow = "Supply normalized species densities and their masses to `aim_selector_source_create` with selector ID `gamma_MC`. Compare the mass-weighted marginal with the electronic-density result.";
    } else if (strcmp(s, "madness") == 0) {
        e->domain = "Real-space molecular electronic structure with adaptive multiwavelets";
        e->rep = "A physical native multiwavelet density archive and a separately checked read-only saved-orbital density; neither route supplies a smooth whole-space topology.";
        e->workflow =
            "The link:https://ftp.ericcbrown.com/pub/aim/zoo/rolling/madness/he-hf-native-mra/"
            "7cf74718059d8cdc291b94e6f29caf0c14fb69f9d494569642e6115816157b57/index.html[He MRA case] "
            "shows a density-only central section of the native finite cell. Modular and hosted C17 readers "
            "check archive density, analytic one-sided leaf jets, finite-cell integration and cell-boundary "
            "refusal. A separate read-only saved-orbital probe compares the host density trace and point values. "
            "Adjoining leaves have different one-sided gradients at the nucleus. The verified scope covers "
            "density/readback; smooth whole-space topology, critical-point graph, CLI topology route, basin "
            "populations, IAS, and BIE/pair density remain unqualified. MADNESS Mulliken, Loewdin and IAO weights "
            "use atom-centered "
            "references and are not AIM zero-flux populations.";
    } else if (strcmp(s, "lsdalton") == 0) {
        e->domain = "Molecular electronic structure with Divide--Expand--Consolidate correlation methods";
        e->rep = "State-specific WFX/AIM-H5 exports and in-process RHF or Kohn--Sham density analysis.";
        e->workflow =
            "The RHF water BIE3D in-process case checks raw regional closure and population parity with a "
            "separate standalone analysis of its byte-identical WFX. The distinct B3LYP water cases check "
            "density, topology and basin populations; when the matched exchange-correlation pair density is "
            "unavailable, BIE explicitly refuses. See the individual case records for route-specific "
            "quadrature estimates and scope.";
    } else if (strcmp(s, "dalton") == 0) {
        e->domain = "Molecular electronic structure, response and multireference quantum chemistry";
        e->rep = "State-specific WFX/AIM-H5 exports and in-process RHF or Kohn--Sham density analysis.";
        e->workflow =
            "The water RHF/STO-3G cases check standalone WFX/AIM-H5 and a separate NOWFX DIRECT "
            "in-process calculation with raw regional closure. A separate NOWFX Kohn--Sham case verifies "
            "populations and explicit BIE refusal for unavailable matched pair density. Each case record "
            "identifies its own state, source, reported symmetry and operator coverage.";
    } else if (strcmp(s, "abinit") == 0 || strcmp(s, "bigdft") == 0 || strcmp(s, "conquest") == 0 ||
               strcmp(s, "cp2k") == 0 || strcmp(s, "dftbplus") == 0 || strcmp(s, "dftfe") == 0 ||
               strcmp(s, "dftk") == 0 || strcmp(s, "elk") == 0 || strcmp(s, "exciting") == 0 ||
               strcmp(s, "fleur") == 0 || strcmp(s, "gpaw") == 0 || strcmp(s, "jdftx") == 0 ||
               strcmp(s, "octopus") == 0 || strcmp(s, "qbox") == 0 ||
               strcmp(s, "q_e") == 0 || strcmp(s, "siesta") == 0 || strcmp(s, "sirius") == 0 ||
               strcmp(s, "sparc") == 0) {
        e->domain = "Periodic / Plane-Wave / Real-Space Grid / FP-LAPW / Wavelet Solid-State";
        e->rep = "Periodic 3D grids, APW+lo, finite elements, wavelets, or PAW (the `/periodic` group in an `.aimh5` container)";
        e->workflow = "Export periodic total density on unit-cell real/reciprocal mesh or UPF/PWSCF schema, locate periodic critical points verifying periodic Euler characteristic chi=0, and integrate fractional/periodic basins.";
    } else if (strcmp(s, "block2") == 0 || strcmp(s, "chemps2") == 0 ||
               strcmp(s, "columbus") == 0 || strcmp(s, "elemco") == 0 ||
               strcmp(s, "et") == 0 || strcmp(s, "forte") == 0 || strcmp(s, "gamess") == 0 ||
               strcmp(s, "neci") == 0 || strcmp(s, "nwchem") == 0 ||
               strcmp(s, "openmolcas") == 0 || strcmp(s, "openqp") == 0 || strcmp(s, "psi4") == 0 ||
               strcmp(s, "qcmaquis") == 0 || strcmp(s, "qp2") == 0 ||
               strcmp(s, "slowquant") == 0) {
        e->domain = "Multireference / Coupled-Cluster / DMRG / SA-GASSCF Quantum Chemistry";
        e->rep = "State-specific natural orbitals & correlated 1-RDM + 2-RDM (`rho`, BIE, GASSCF selector)";
        e->workflow = "Use `aim gasscf` (or `aim_select_gasscf_active_space`) to select active spaces directly from real-space basins, compute correlated 1-RDM/2-RDM states, and extract BIE + localization/delocalization indices (approximate in 0.0.2: no error estimate).";
    } else if (strcmp(s, "champ") == 0 || strcmp(s, "qmcpack") == 0 || strcmp(s, "turborvb") == 0) {
        e->domain = "Quantum Monte Carlo (VMC / DMC / Jastrow)";
        e->rep = "Stochastic / Jastrow-correlated 1-RDM + statistical error bars (`.aimh5`)";
        e->workflow = "Transfer Jastrow-sampled or natural-orbital density estimates into `aim` grid/density-source evaluators alongside stochastic statistical error annotations.";
    }
}

static int parse_qc_toggles(const char *cmake_path, qc_prog_entry *out, int max_n)
{
    FILE *fp = fopen(cmake_path, "rb");
    if (!fp) return -1;
    char line[512];
    int n = 0;
    while (fgets(line, sizeof(line), fp) && n < max_n) {
        const char *p = strstr(line, "aim_register_qc_program(");
        if (p != line) continue;
        char opt[64] = {0}, slug[64] = {0}, repo[64] = {0};
        if (sscanf(p, "aim_register_qc_program(%63s \"%63[^\"]\" \"%63[^\"]\"", opt, slug, repo) == 3) {
            if (strspn(slug, "abcdefghijklmnopqrstuvwxyz0123456789_") != strlen(slug) ||
                (n > 0 && strcmp(out[n - 1].opt, opt) >= 0)) {
                fprintf(stderr, "Invalid or unordered QC registration: %s\n", opt);
                fclose(fp);
                return -1;
            }
            memset(&out[n], 0, sizeof(out[n]));
            snprintf(out[n].opt, sizeof(out[n].opt), "%s", opt);
            snprintf(out[n].slug, sizeof(out[n].slug), "%s", slug);
            snprintf(out[n].repo, sizeof(out[n].repo), "%s", repo);
            out[n].output_only = strstr(p, " OUTPUT_ONLY)") != NULL;
            classify_qc_host(&out[n]);
            ++n;
        }
    }
    if (ferror(fp)) n = -1;
    fclose(fp);
    return n;
}

static aim_wfn *make_symmetric_h2p_model(void)
{
    const double Z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
    const int32_t sh_a[2] = {0, 1}, sh_l[2] = {0, 0}, sh_n[2] = {1, 1};
    const double exponent = 1.2, distance = 2.0;
    const double overlap = exp(-0.5 * exponent * distance * distance);
    const double coefficient = 1.0 / sqrt(2.0 * (1.0 + overlap));
    const double exps[2] = {exponent, exponent}, cfs[2] = {1.0, 1.0};
    const double occ[1] = {1.0}, C[2] = {coefficient, coefficient};
    return aim_wfn_create_gto(2, Z, xyz, 2, sh_a, sh_l, sh_n, exps, cfs, 0, 1, 1, occ, C);
}

static const char *tier_str(int32_t t)
{
    if (t == AIM_TIER_GREEN) return "Green";
    if (t == AIM_TIER_YELLOW) return "Yellow";
    return "Red";
}

static void tier_marks_str(const int32_t m[5], char out[16])
{
    for (int i = 0; i < 5; ++i) {
        out[i] = (m[i] == AIM_MARK_YES) ? 'Y' : (m[i] == AIM_MARK_NA ? '-' : (m[i] == AIM_MARK_OPEN ? '?' : 'N'));
    }
    out[5] = '\0';
}

/* Raw records and rounded reader-facing tables come from the same solver calls. */
static const char *const thread_controls[] = {
    "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"
};

static const char *thread_setting(const char *name)
{
    const char *value = getenv(name);
    if (!value || !*value) return "unset";
    return strlen(value) <= 20 && value[strspn(value, "0123456789")] == 0 ? value : "non-numeric";
}

static int manual_worker_budget(int *budget_out, int fallback)
{
    if (!budget_out) return 0;
    int budget = fallback > 0 ? fallback : 1;
    const char *runtime_budget = getenv("AIM_TEST_THREAD_COUNT");
    if (runtime_budget && *runtime_budget) {
        for (const unsigned char *p = (const unsigned char *)runtime_budget; *p; ++p) {
            if (*p < (unsigned char)'0' || *p > (unsigned char)'9') {
                fprintf(stderr, "Invalid AIM_TEST_THREAD_COUNT='%s': expected a positive integer\n", runtime_budget);
                return 0;
            }
        }
        errno = 0;
        char *end = NULL;
        long parsed = strtol(runtime_budget, &end, 10);
        if (errno != 0 || end == runtime_budget || *end != '\0' || parsed < 1L || parsed > (long)INT32_MAX) {
            fprintf(stderr, "Invalid AIM_TEST_THREAD_COUNT='%s': expected a positive integer <= INT32_MAX\n",
                    runtime_budget);
            return 0;
        }
        budget = (int)parsed;
    }
    *budget_out = budget;
    return 1;
}

static int series_worker_budgets(int *outer_out, int *inner_out)
{
    if (!outer_out || !inner_out) return 0;
    int total = 1;
#ifdef _OPENMP
    total = omp_get_max_threads();
    if (total < 1) total = 1;
#endif
    int env_threads = total;
    if (!manual_worker_budget(&env_threads, total)) return 0;
    if (getenv("AIM_TEST_THREAD_COUNT") && *getenv("AIM_TEST_THREAD_COUNT")) {
        total = env_threads;
    }
    int outer = 1;
#ifdef _OPENMP
    if (total >= 2) outer = 2;
#endif
    int inner = total / outer;
    if (inner < 1) inner = 1;
    if (inner > 7) inner = 7;
    *outer_out = outer;
    *inner_out = inner;
    return 1;
}

static void series_row(FILE *table, FILE *raw, const char *species, const char *quantity,
                       const char *unit, const double values[4])
{
    fprintf(table, "| %s (%s)", quantity, unit);
    for (int i = 0; i < 4; ++i) {
        fprintf(raw, "%s\t%d\t%s\t%s\t", species, i, quantity, unit);
        if (isfinite(values[i])) {
            fprintf(raw, "%.17g\n", values[i]);
            fprintf(table, " | %.10g", values[i]);
        } else {
            fputs("unavailable\n", raw);
            fputs(" | —", table);
        }
    }
    fputc('\n', table);
}

static int generate_series(const char *out_dir, int require_both)
{
    char table_path[2048], records_path[2048], hash[65];
    if (!join_path(table_path, sizeof(table_path), out_dir, "series-tables.adoc") ||
        !join_path(records_path, sizeof(records_path), out_dir, "series-data.tsv")) return 1;
    aim_h2p_series_report reports[2];
    memset(reports, 0, sizeof(reports));
    const char *species[] = {"H2+", "HD+"};
    int outer_worker_budget = 1, inner_workers = 1;
    if (!series_worker_budgets(&outer_worker_budget, &inner_workers)) return 1;
    aim_ctx *contexts[2] = {NULL, NULL};
    for (int i = 0; i < 2; ++i) {
        contexts[i] = aim_ctx_create(inner_workers > 1 ? AIM_EXEC_OSTHREAD : AIM_EXEC_SERIAL, inner_workers);
        if (!contexts[i]) {
            fprintf(stderr, "Could not create the private AIM context for %s; series outputs were not opened\n",
                    species[i]);
            for (int j = 0; j < 2; ++j) aim_ctx_destroy(contexts[j]);
            return 1;
        }
    }
    int32_t status[2] = {AIM_ERR_ARG, AIM_ERR_ARG};
    int outer_concurrency = 1;
    int i;
#ifdef _OPENMP
#pragma omp parallel num_threads(outer_worker_budget) shared(outer_concurrency)
    {
#pragma omp single
        {
            outer_concurrency = omp_get_num_threads();
        }
#pragma omp for schedule(static)
        for (i = 0; i < 2; ++i)
            status[i] = aim_eval_h2p_hd_series(contexts[i], i, 2.0, "cc-pvdz", "prot-sp-iso", reports + i);
    }
#else
    (void)outer_worker_budget;
    for (i = 0; i < 2; ++i) {
        status[i] = aim_eval_h2p_hd_series(contexts[i], i, 2.0, "cc-pvdz", "prot-sp-iso", reports + i);
    }
#endif
    for (int j = 0; j < 2; ++j) aim_ctx_destroy(contexts[j]);

    int pauli_missing = 0;
    FILE *ft = fopen(table_path, "wb");
    if (!ft) { perror(table_path); return 1; }
    FILE *fr = fopen(records_path, "wb");
    if (!fr) { perror(records_path); fclose(ft); return 1; }
    fputs("species\trung\tquantity\tunit\tvalue\n", fr);
    fprintf(fr, "all\tsetup\tAIM context workers per species\tthreads\t%d\n", inner_workers);
    fprintf(fr, "all\tsetup\tActual outer species concurrency\tjobs\t%d\n", outer_concurrency);
    for (size_t i = 0; i < sizeof(thread_controls)/sizeof(thread_controls[0]); ++i)
        fprintf(fr, "all\tsetup\t%s\trequested threads\t%s\n", thread_controls[i], thread_setting(thread_controls[i]));
    fputs("=== Molecular-ion comparison\n\n"
          "Calculations use exact analytic response at zero field and classical "
          "comparison geometry (2 bohr) for both ions. A dash marks an unavailable quantity. "
          "The clamped electronic energies and quantum ground-state energies use different nuclear measures. "
          "The absolute energy differences compare each energy to the registered dissociation-threshold reference. "
          "On the radial DVR rungs the axial field curvature includes the projected response and a "
          "three-knot complementary electronic term. Transverse electronic polarizability and clamped "
          "shieldings are averages over the radial distribution. A Pauli diamagnetic term is one "
          "contribution to the shielding. The projected energy residual checks the Rayleigh energy at "
          "zero field and analytic second-order response. For each coherent event the body-fixed origin "
          "is the nuclear midpoint and x = y = 0. The normalized state is "
          "latexmath:[(\\lvert 0\\rangle + 0.1 e^{-i \\Delta E t} \\lvert 1\\rangle)/\\sqrt{1.01}]. "
          "States 0 and 1 are electronic channels for clamped nuclei and radial eigenstates "
          "on the joint rungs. Spatial counts refer to the electronic density in this frame, "
          "including point-nuclear cusps as attractors for clamped nuclei. The axial search "
          "uses two spacings and a density threshold of 1e-8 electrons per cubic bohr.\n\n", ft);
    for (int i = 0; i < 2; ++i) {
        const aim_h2p_series_report *report = &reports[i];
        fprintf(ft, "==== %s\n\n", species[i]);
        if (status[i] != AIM_OK) {
            fprintf(ft, "The solver returned status `%d`; the requested series is unavailable.\n\n", (int)status[i]);
            fprintf(fr, "%s\tall\tsolver status\tcode\t%d\n", species[i], (int)status[i]);
            continue;
        }
        fprintf(ft, "The dissociation energy is %.2f cm^-1. The threshold-derived "
                    "reference total energy is %.10f Ha. The measured "
                    "fundamental is %.7g cm^-1. A variational three-body calculation gives "
                    "a mean separation of %.9g bohr.\n\n",
                report->D0_exp_cm1, report->E_exp_ha, report->nu01_exp_cm1, report->R_exp_bohr);
        fprintf(fr, "%s\tref\tDissociation energy\tcm^-1\t%.17g\n"
                    "%s\tref\tThreshold-derived reference\tHa\t%.17g\n"
                    "%s\tref\tMeasured fundamental interval\tcm^-1\t%.17g\n"
                    "%s\tref\tVariational mean separation\tbohr\t%.17g\n",
                species[i], report->D0_exp_cm1, species[i], report->E_exp_ha, species[i], report->nu01_exp_cm1,
                species[i], report->R_exp_bohr);
        fprintf(ft, "The separate lab-pinned Gaussian NEO-FCI calculation (cc-pVDZ electrons, "
                    "PROT-SP-ISO nuclei) gives %.12f Ha for the nonrelativistic Hamiltonian "
                    "and %.12f Ha for the field-free Dirac–Coulomb–Gaunt model with a finite "
                    "nuclear size correction. These are energy expectations in the selected "
                    "Gaussian space. No basin or spacetime quantities are extracted from "
                    "those two Gaussian states here.\n\n",
                report->gto_neo_fci_nr_E0_ha, report->gto_neo_fci_4c_E0_ha);
        fprintf(fr, "%s\tGTO\tNonrelativistic NEO-FCI energy\tHa\t%.17g\n"
                    "%s\tGTO\tDirac-Coulomb-Gaunt NEO-FCI energy\tHa\t%.17g\n",
                species[i], report->gto_neo_fci_nr_E0_ha, species[i], report->gto_neo_fci_4c_E0_ha);
        if (report->sigma_pauli_modes_radial > 0 && report->sigma_pauli_nxi > 0 && report->sigma_pauli_neta > 0 &&
            isfinite(report->sigma_pauli_ground_energy_ha) && isfinite(report->sigma_pauli_ppm[0]) &&
            isfinite(report->sigma_pauli_ppm[1]) && isfinite(report->sigma_pauli_electron_ppm)) {
            fprintf(ft, "An independent three-body Pauli calculation uses point nuclei in the "
                        "center-of-mass rest frame. With %d nuclear sine modes and %d by %d "
                        "electronic functions, the spin-averaged ground energy is %.12f Ha. "
                        "The leading nuclear shieldings are %.8f ppm at A and %.8f ppm at B. "
                        "The associated fractional electron g-factor shift is %.8f ppm. "
                        "This calculation includes the three-particle current and recoil response "
                        "and has its own scalar ground and transverse response spaces. The "
                        "finite-c two-channel DVR ground state has no corresponding total "
                        "magnetic shielding calculation here.\n\n",
                    (int)report->sigma_pauli_modes_radial, (int)report->sigma_pauli_nxi,
                    (int)report->sigma_pauli_neta, report->sigma_pauli_ground_energy_ha,
                    report->sigma_pauli_ppm[0], report->sigma_pauli_ppm[1], report->sigma_pauli_electron_ppm);
            fprintf(fr, "%s\tPauli\tNuclear shielding A\tppm\t%.17g\n"
                        "%s\tPauli\tNuclear shielding B\tppm\t%.17g\n"
                        "%s\tPauli\tElectron g-factor fractional reduction\tppm\t%.17g\n"
                        "%s\tPauli\tGround energy\tHa\t%.17g\n"
                        "%s\tPauli\tNuclear radial basis size\tmodes\t%d\n"
                        "%s\tPauli\tElectronic radial basis size\tfunctions\t%d\n"
                        "%s\tPauli\tElectronic angular basis size\tfunctions\t%d\n",
                    species[i], report->sigma_pauli_ppm[0], species[i], report->sigma_pauli_ppm[1],
                    species[i], report->sigma_pauli_electron_ppm, species[i], report->sigma_pauli_ground_energy_ha,
                    species[i], (int)report->sigma_pauli_modes_radial, species[i], (int)report->sigma_pauli_nxi,
                    species[i], (int)report->sigma_pauli_neta);
        } else {
            fputs("The independent three-body Pauli magnetic benchmark is unavailable for this run.\n\n", ft);
            fprintf(fr, "%s\tPauli\tMagnetic benchmark\tstatus\tunavailable\n", species[i]);
            pauli_missing = 1;
        }
        int improvements = 0;
        for (int j = 1; j < 4; ++j)
            if (report->rungs[j].abs_err_vs_exp_ha < report->rungs[j-1].abs_err_vs_exp_ha)
                ++improvements;
        fprintf(ft, "The absolute threshold-energy error decreases on %d of the three "
                    "successive rung changes.\n\n", improvements);
        fputs("[cols=\"2,1,1,1,2\",options=\"header\"]\n|===\n"
              "| Rung | Electronic model | Nuclei | Selector | Expectation measure\n", ft);
        for (int j = 0; j < 4; ++j) {
            const aim_h2p_series_rung *r = &report->rungs[j];
            fprintf(ft, "| %d | %s | %s | %s | %s\n", j, j % 2 == 0 ? "Nonrelativistic" : "Relativistic",
                    r->is_joint_manifold ? "Quantum" : "Clamped",
                    r->is_joint_manifold ? "Joint density" : "Spatial density", r->expectation_definition);
        }
        fputs("|===\n\n[cols=\"2,1,1,1,1\",options=\"header\"]\n|===\n"
              "| Observable | Rung 0 | Rung 1 | Rung 2 | Rung 3\n", ft);
#define SERIES_FIELD(name, unit, member) do { \
    double values[4]; \
    for (int j = 0; j < 4; ++j) values[j] = report->rungs[j].member; \
    series_row(ft, fr, species[i], name, unit, values); \
} while (0)
        SERIES_FIELD("Ground energy", "Ha", E0_ha);
        SERIES_FIELD("Absolute energy difference from reference", "Ha", abs_err_vs_exp_ha);
        SERIES_FIELD("Fundamental vibrational interval", "cm^-1", nu01_cm1);
        SERIES_FIELD("Mean internuclear separation", "bohr", exp_R_bohr);
        SERIES_FIELD("Mean inverse separation", "bohr^-1", exp_inv_R_au);
        SERIES_FIELD("Electronic marginal population A", "electron", N_A);
        SERIES_FIELD("Electronic marginal population B", "electron", N_B);
        SERIES_FIELD("Axial Stark energy coefficient", "Ha per squared atomic field unit", stark_c2_exact_par);
        SERIES_FIELD("Regional A axial Stark coefficient", "Ha per squared atomic field unit", regional_c2_par[0]);
        SERIES_FIELD("Regional B axial Stark coefficient", "Ha per squared atomic field unit", regional_c2_par[1]);
        SERIES_FIELD("Regional energy closure residual", "Ha", lchem_energy_closure_err);
        SERIES_FIELD("Transverse electronic polarizability", "bohr^3", alpha_perp_au);
        SERIES_FIELD("Clamped electronic shielding A", "ppm", nmr_sigma_clamped_A_ppm);
        SERIES_FIELD("Clamped electronic shielding B", "ppm", nmr_sigma_clamped_B_ppm);
        SERIES_FIELD("Pauli diamagnetic contribution A", "ppm", nmr_sigma_dia_A_ppm);
        SERIES_FIELD("Pauli diamagnetic contribution B", "ppm", nmr_sigma_dia_B_ppm);
        SERIES_FIELD("Projected energy residual", "Ha", matrix_energy_closure_err_ha);
        SERIES_FIELD("Joint saddle separation", "bohr", joint_R_star_bohr);
        SERIES_FIELD("Joint saddle axial coordinate", "bohr", joint_ze_rel_star_bohr);
        SERIES_FIELD("Joint population A", "electron", joint_N_A);
        SERIES_FIELD("Joint population B", "electron", joint_N_B);
        SERIES_FIELD("Conditional population A at the comparator geometry", "electron", comp_line_N_A);
        SERIES_FIELD("Conditional population B at the comparator geometry", "electron", comp_line_N_B);
        SERIES_FIELD("BCP on the comparator line", "bohr", comp_line_z_bcp_bohr);
        SERIES_FIELD("Coherent event time", "atomic time unit", spacetime_event_txyz[0]);
        SERIES_FIELD("Coherent event axial coordinate", "bohr", spacetime_event_txyz[3]);
        SERIES_FIELD("Coherent-state energy gap", "Ha", spacetime_gap_ha);
#undef SERIES_FIELD
        double jensen[4], closure[4];
        for (int j = 0; j < 4; ++j) {
            const aim_h2p_series_rung *r = &report->rungs[j];
            jensen[j] = r->exp_R_bohr > 0.0 ? r->exp_inv_R_au - 1.0/r->exp_R_bohr : NAN;
            closure[j] = r->is_joint_manifold ? r->joint_N_A + r->joint_N_B - 1.0 : NAN;
        }
        series_row(ft, fr, species[i], "Jensen difference for the inverse separation", "bohr^-1", jensen);
        series_row(ft, fr, species[i], "Joint population sum minus one", "electron", closure);
        const char *counts[] = {"Attractors", "Bond critical points", "Ring critical points", "Cage critical points"};
        for (int k = 0; k < 4; ++k) {
            double values[4];
            for (int j = 0; j < 4; ++j) {
                int n = report->rungs[j].space_cp_nbrc[k];
                values[j] = n >= 0 ? (double)n : NAN;
            }
            series_row(ft, fr, species[i], counts[k], "3D count", values);
        }
        double stationary[4], event[4], sig[4], joint[4], joint_sig[4];
        for (int j = 0; j < 4; ++j) {
            const aim_h2p_series_rung *r = &report->rungs[j];
            joint[j] = r->joint_hess_rank >= 0 ? (double)r->joint_hess_rank : NAN;
            joint_sig[j] = isfinite(joint[j]) ? (double)r->joint_hess_sig : NAN;
            stationary[j] = r->spacetime_stationary_rank4 >= 0 ? (double)r->spacetime_stationary_rank4 : NAN;
            event[j] = r->spacetime_event_rank4 >= 0 ? (double)r->spacetime_event_rank4 : NAN;
            sig[j] = isfinite(event[j]) ? (double)r->spacetime_event_sig4 : NAN;
        }
        series_row(ft, fr, species[i], "Joint saddle rank", "normal Hessian", joint);
        series_row(ft, fr, species[i], "Joint saddle signature", "normal Hessian", joint_sig);
        series_row(ft, fr, species[i], "Stationary worldline rank", "4D Hessian", stationary);
        series_row(ft, fr, species[i], "Coherent event rank", "4D Hessian", event);
        series_row(ft, fr, species[i], "Coherent event signature", "4D Hessian", sig);
        fputs("|===\n\n", ft);
    }
    close_output(fr, records_path);
    if (aim_sha256_file_hex(records_path, hash) != 0) { fclose(ft); return 1; }
    fprintf(ft, "Raw series records in `series-data.tsv` have SHA-256 `%s`.\n", hash);
    close_output(ft, table_path);
    if (require_both && (status[0] != AIM_OK || status[1] != AIM_OK || pauli_missing)) {
        fprintf(stderr, "Series incomplete: H2+ status %d, HD+ status %d, missing Pauli benchmark %d\n",
                (int)status[0], (int)status[1], pauli_missing);
        return 1;
    }
    return 0;
}

static int write_water_quickstart(const char *wfx, const char *project, const char *path)
{
    aim_wfn *state = aim_wfn_load_wfx(wfx, NULL);
    if (!state) return 1;
    double expected = aim_wfn_nelec(state);
    aim_wfn_destroy(state);
    aim_cp points[5];
    aim_cp_search_report topology = {0};
    aim_atom_result atoms[3];
    aim_basin_error errors[3];
    int32_t n_points = 0, n_basins = 0, has_bie = 0;
    if (!isfinite(expected) ||
        aim_h5_read_topology(project, &n_points, 5, points, &topology) != AIM_OK || n_points != 5 ||
        aim_h5_read_basins(project, &n_basins, &has_bie, 3, atoms, errors) != AIM_OK ||
        n_basins != 3 || has_bie) return 1;
    double total = 0, charge = 0;
    for (int i = 0; i < n_basins; ++i) {
        if (!isfinite(atoms[i].N) || !isfinite(atoms[i].q) ||
            atoms[i].atom_index < 0 || atoms[i].atom_index >= 3 ||
            (atoms[i].nuclear_charge != 1 && atoms[i].nuclear_charge != 8)) return 1;
        total += atoms[i].N;
        charge += atoms[i].q;
    }
    char input_hash[65], project_hash[65];
    if (aim_sha256_file_hex(wfx, input_hash) != 0 || aim_sha256_file_hex(project, project_hash) != 0) return 1;
    FILE *out = fopen(path, "wb");
    if (!out) return 1;
    fprintf(out, "AIM found *%d attractors and %d bond critical points*. The search found %d ring points and "
            "%d cage points, giving an index sum of %d. The basin sum differs from the wavefunction’s "
            "electron count of %.6f by *%+.3g electrons*.\n\n"
            ".Atomic basin populations and charges from the quick-start run\n"
            "[cols=\"1,1,1\",options=\"header\"]\n|===\n"
            "| Atom | Basin population (electrons) | Net charge (elementary charges)\n",
            (int)topology.counts_nbrc[0], (int)topology.counts_nbrc[1], (int)topology.counts_nbrc[2],
            (int)topology.counts_nbrc[3], (int)topology.euler, expected, total - expected);
    for (int a = 0; a < 3; ++a) {
        for (int i = 0; i < n_basins; ++i) {
            if (atoms[i].atom_index != a) continue;
            fprintf(out, "| %s%d | %.6f | %+.6f\n", atoms[i].nuclear_charge == 8 ? "O" : "H",
                    a + 1, atoms[i].N, atoms[i].q);
        }
    }
    fprintf(out, "| *Sum* | *%.6f* | *%+.3g*\n|===\n\n"
            "Input WFX SHA-256 `%s`. Result AIM-H5 SHA-256 `%s`.\n",
            total, charge, input_hash, project_hash);
    close_output(out, path);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc >= 6 && strcmp(argv[1], "--test-inventory") == 0) {
        char *receipts[AIM_MANUAL_TEST_RECEIPT_MAX];
        char *signoffs[AIM_MANUAL_TEST_RECEIPT_MAX];
        size_t n_receipts = 0, n_signoffs = 0;
        int require_signoff = 0;
        for (int i = 6; i < argc; ++i) {
            if (strcmp(argv[i], "--receipt") == 0 && i + 1 < argc &&
                n_receipts < AIM_MANUAL_TEST_RECEIPT_MAX) receipts[n_receipts++] = argv[++i];
            else if (strcmp(argv[i], "--signoff") == 0 && i + 1 < argc &&
                     n_signoffs < AIM_MANUAL_TEST_RECEIPT_MAX) signoffs[n_signoffs++] = argv[++i];
            else if (strcmp(argv[i], "--require-signoff") == 0) require_signoff = 1;
            else {
                fprintf(stderr, "Invalid test inventory option: %s\n", argv[i]);
                return 2;
            }
        }
        return generate_test_zoo(argv[2], argv[3], argv[4], argv[5],
                                 receipts, n_receipts, signoffs, n_signoffs,
                                 require_signoff);
    }
    if (argc == 8 && strcmp(argv[1], "--write-test-signoff") == 0)
        return write_test_signoff(argv[2], argv[3], argv[4], argv[5], argv[6], argv[7]);
    if (argc == 4 && strcmp(argv[1], "--api-excerpt") == 0)
        return write_api_excerpt(argv[2], argv[3]);
    if (argc == 5 && strcmp(argv[1], "--water-quickstart") == 0)
        return write_water_quickstart(argv[2], argv[3], argv[4]);
    if (argc >= 4 && (strcmp(argv[1], "--source-lock") == 0 ||
                      strcmp(argv[1], "--verify-source-lock") == 0))
        return write_source_lock(argv[2], argv[3], argc - 4, argv + 4,
                                 strcmp(argv[1], "--verify-source-lock") == 0);
    if (argc >= 4 && (strcmp(argv[1], "--manifest") == 0 ||
                      strcmp(argv[1], "--verify-manifest") == 0))
        return make_manifest(argv[2], argv[3], argc - 4, argv + 4,
                             strcmp(argv[1], "--verify-manifest") == 0);
    if (argc == 3 && (strcmp(argv[1], "--neo-placeholder") == 0 ||
                      strcmp(argv[1], "--verify-neo-placeholder") == 0))
        return write_expected_text(argv[2],
            "=== Native multicomponent energy comparison\n\n"
            "This build has no native comparison receipt. Set `AIM_MANUAL_NEO_RESULTS` to the archived `neo_compare/results.json` to include its energy comparisons and per-method status.\n",
            strcmp(argv[1], "--verify-neo-placeholder") == 0);
    if (argc == 4 && strcmp(argv[1], "--format-energy-row") == 0) {
        char *end;
        double energy = strtod(argv[2], &end);
        if (end == argv[2] || *end || !isfinite(energy)) return 2;
        if (strcmp(argv[3], "—") == 0) return printf("%.10f;—\n", energy) < 0;
        double difference = strtod(argv[3], &end);
        if (end == argv[3] || *end || !isfinite(difference)) return 2;
        return printf("%.10f;%.3g\n", energy, difference) < 0;
    }
    if (argc == 3 && strcmp(argv[1], "--sha256") == 0) {
        char hash[65];
        if (aim_sha256_file_hex(argv[2], hash) != 0) { perror(argv[2]); return 1; }
        return puts(hash) == EOF;
    }
    if (argc == 3 && strcmp(argv[1], "--series") == 0)
        return generate_series(argv[2], 0);
    if (argc == 4 && strcmp(argv[1], "--verify-series") == 0) {
        if (strcmp(argv[2], argv[3]) == 0) {
            fputs("Use distinct replay and reference directories.\n", stderr);
            return 2;
        }
        if (generate_series(argv[2], 1) != 0) return 1;
        return !(same_digest(argv[2], argv[3], "series-data.tsv") &&
                 same_digest(argv[2], argv[3], "series-tables.adoc"));
    }
    int verify = argc == 5 && strcmp(argv[1], "--verify") == 0;
    if (!verify && argc != 3) {
        fprintf(stderr, "Usage: %s <src_root> <out>, --verify <src_root> <replay_out> <original_out>, --api-excerpt <header> <output>, --source-lock|--verify-source-lock <root> <output-dir> <paths...>, --manifest|--verify-manifest <root> <output> <paths...>, --test-inventory <ctest.json> <source-manifest> <output.adoc> <zoo-root> [--receipt JUNIT] [--signoff JSON] [--require-signoff], or --write-test-signoff <ctest.json> <source-manifest> <junit.xml> <scope> <scheduler> <output.json>\n", argv[0]);
        return 2;
    }
    if (verify && strcmp(argv[3], argv[4]) == 0) {
        fputs("Use distinct replay and reference directories.\n", stderr);
        return 2;
    }
    const char *src_root = argv[verify ? 2 : 1];
    const char *out_dir = argv[verify ? 3 : 2];
    char gen_dir[1024], guides_dir[1024], cmake_qc[2048], sel_json[2048], hdr_aim[2048];
    if (!join_path(gen_dir, sizeof(gen_dir), out_dir, "generated") ||
        !join_path(guides_dir, sizeof(guides_dir), out_dir, "programs") ||
        !join_path(cmake_qc, sizeof(cmake_qc), src_root, "cmake/aim_qc_programs.cmake") ||
        !join_path(sel_json, sizeof(sel_json), src_root, "schemas/selectors.json") ||
        !join_path(hdr_aim, sizeof(hdr_aim), src_root, "include/aim.h")) return 1;

    char sha_qc[65] = {0}, sha_sel[65] = {0}, sha_hdr[65] = {0};
    if (aim_sha256_file_hex(cmake_qc, sha_qc) != 0 ||
        aim_sha256_file_hex(sel_json, sha_sel) != 0 ||
        aim_sha256_file_hex(hdr_aim, sha_hdr) != 0) {
        fprintf(stderr, "ERROR: failed SHA-256 hash on provenance inputs under %s\n", src_root);
        return 1;
    }

    qc_prog_entry progs[64];
    int n_progs = parse_qc_toggles(cmake_qc, progs, 64);
    if (n_progs != 60) {
        fprintf(stderr, "ERROR: expected 60 AIM_QC_* programs, found %d\n", n_progs);
        return 1;
    }

    int ctx_workers = 4;
    if (!manual_worker_budget(&ctx_workers, 4)) return 1;
    aim_ctx *ctx = aim_ctx_create(ctx_workers > 1 ? AIM_EXEC_OSTHREAD : AIM_EXEC_SERIAL, ctx_workers);
    if (!ctx) return 1;

    /* Live Model 1: H2 at R=1.4 bohr (HF/minimal geometry seed + exact basins + E_tot) */
    const double Z_h2[2] = {1.0, 1.0};
    const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    double e_h2_scf = 0.0;
    aim_wfn *w_h2 = aim_wfn_from_geometry(ctx, 2, Z_h2, xyz_h2, 0, 0, &e_h2_scf);
    if (!w_h2) { aim_ctx_destroy(ctx); return 1; }

    aim_cp cps_h2[16];
    aim_cp_search_report rep_h2;
    aim_cp_search_options copt;
    memset(&copt, 0, sizeof(copt));
    copt.box_margin = 4.0;
    copt.rho_floor = 1e-6;
    aim_basin_flow_options fopt = {1e-10, 1e-7, 5e-4, 256, 512};
    aim_basin_flow_result b_h2[4];
    aim_density_basins_report drep_h2;
    memset(&drep_h2, 0, sizeof(drep_h2));
    check_status("aim_search_critical_points", aim_search_critical_points(ctx, w_h2, &copt, 16, cps_h2, &rep_h2));
    check_status("aim_integrate_density_basins_flow", aim_integrate_density_basins_flow(ctx, w_h2, &copt, &fopt, 4, b_h2, &drep_h2));

    aim_energy_breakdown eb_h2;
    memset(&eb_h2, 0, sizeof(eb_h2));
    check_status("aim_recompute_total_energy", aim_recompute_total_energy(ctx, w_h2, NULL, &eb_h2));

    /* Live Model 2: H2O for CPs, GASSCF active-space overlaps, SVG & U3D 3D scene exports */
    const double Z_h2o[3] = {8.0, 1.0, 1.0};
    const double xyz_h2o[9] = {0.0, 0.0, 0.0, 0.0, 1.43, 1.11, 0.0, -1.43, 1.11};
    double e_h2o_scf = 0.0;
    aim_wfn *w_h2o = aim_wfn_from_geometry(ctx, 3, Z_h2o, xyz_h2o, 0, 0, &e_h2o_scf);
    if (!w_h2o) { aim_wfn_destroy(w_h2); aim_ctx_destroy(ctx); return 1; }
    aim_cp cps_h2o[32];
    aim_cp_search_report rep_h2o;
    check_status("aim_search_critical_points", aim_search_critical_points(ctx, w_h2o, &copt, 32, cps_h2o, &rep_h2o));

    aim_gasscf_plan gas_h2o;
    memset(&gas_h2o, 0, sizeof(gas_h2o));
    const int32_t target_O[1] = {1};
    aim_gasscf_orbital_entry gas_orbs[32];
    check_status("aim_select_gasscf_active_space", aim_select_gasscf_active_space(ctx, w_h2o, 1, target_O, 4, "dirac", &gas_h2o, 32, gas_orbs));

    aim_state_interaction_atom h2o_si_at[3];
    aim_state_interaction_report h2o_si_rep;
    memset(&h2o_si_rep, 0, sizeof(h2o_si_rep));
    check_status("aim_eval_state_interaction", aim_eval_state_interaction(ctx, w_h2o, w_h2o, NULL, 0.0, h2o_si_at, &h2o_si_rep));

    aim_magnetic_atom_result h2o_mag_at[3];
    aim_magnetic_response_report h2o_mag_rep;
    memset(h2o_mag_at, 0, sizeof(h2o_mag_at));
    memset(&h2o_mag_rep, 0, sizeof(h2o_mag_rep));
    check_status("aim_eval_magnetic_response", aim_eval_magnetic_response(ctx, w_h2o, h2o_mag_at, NULL, &h2o_mag_rep));

    /* Live Model 3: H2+ vs HD+ Gamma_MC isotope symmetry breaking */
    aim_wfn *h2p = make_symmetric_h2p_model();
    const int32_t sha1[1] = {0}, shl1[1] = {0}, shn1[1] = {1};
    const double ex_n[1] = {20.0}, cf_n[1] = {1.0}, occ_n[1] = {1.0}, C_n[1] = {1.0};
    const double xL[3] = {0.0, 0.0, -1.0}, xR[3] = {0.0, 0.0, 1.0};
    aim_wfn *nuc_p = aim_wfn_create_gto(1, &Z_h2[0], xL, 1, sha1, shl1, shn1, ex_n, cf_n, 0, 1, 1, occ_n, C_n);
    aim_wfn *nuc_d = aim_wfn_create_gto(1, &Z_h2[1], xR, 1, sha1, shl1, shn1, ex_n, cf_n, 0, 1, 1, occ_n, C_n);

    double gamma_mc_H = 0.0, gamma_mc_D = 0.0, rho_clamp_H = 0.0, rho_clamp_D = 0.0;
    if (!h2p || !nuc_p || !nuc_d) return 1;
    {
        const double masses_hd[3] = {1.0, AIM_M_PROTON_AU, AIM_M_DEUTERON_AU};
        const aim_wfn *wfns_hd[3] = {h2p, nuc_p, nuc_d};
        aim_selector_eval_options omc;
        memset(&omc, 0, sizeof(omc));
        omc.selector_id = "gamma_MC";
        omc.n_species = 3;
        omc.species_masses_au = masses_hd;
        omc.species_wfns = wfns_hd;
        aim_selector_eval_handle *hmc = NULL;
        aim_density_source smc;
        double scr[256] = {0.0};
        check_status("gamma_MC", aim_selector_source_create(h2p, &omc, &hmc, &smc, NULL));
        if (smc.n_scratch < 0 || (uint64_t)smc.n_scratch > sizeof(scr) / sizeof(scr[0])) return 1;
        {
            check_status("smc.eval", smc.eval(smc.user, xL, 0, scr, &gamma_mc_H, NULL, NULL));
            check_status("smc.eval", smc.eval(smc.user, xR, 0, scr, &gamma_mc_D, NULL, NULL));
            aim_selector_source_destroy(hmc);
        }
        double jL[10] = {0.0}, jR[10] = {0.0};
        check_status("aim_eval_density_jet", aim_eval_density_jet(h2p, xL, 0, jL, NULL, NULL, NULL));
        check_status("aim_eval_density_jet", aim_eval_density_jet(h2p, xR, 0, jR, NULL, NULL, NULL));
        rho_clamp_H = jL[0];
        rho_clamp_D = jR[0];
    }

    /* Export C17 native molecular graph SVGs, U3D (for 3D-PDF), and JS WebGL scenes */
    aim_scene sc_h2, sc_h2o;
    memset(&sc_h2, 0, sizeof(sc_h2));
    memset(&sc_h2o, 0, sizeof(sc_h2o));
    check_status("aim_scene_build", aim_scene_build(ctx, w_h2, "H2", AIM_SCENE_ALL, &sc_h2));
    check_status("aim_scene_build", aim_scene_build(ctx, w_h2o, "H2O", AIM_SCENE_ALL, &sc_h2o));
    {
        char p[2048];
        snprintf(p, sizeof(p), "%s/h2-scene.svg", gen_dir);
        check_status("aim_scene_export_svg", aim_scene_export_svg(&sc_h2, p));
        snprintf(p, sizeof(p), "%s/h2o-scene.svg", gen_dir);
        check_status("aim_scene_export_svg", aim_scene_export_svg(&sc_h2o, p));
        snprintf(p, sizeof(p), "%s/h2o-scene.u3d", gen_dir);
        check_status("aim_scene_export_u3d", aim_scene_export_u3d(&sc_h2o, p));
        snprintf(p, sizeof(p), "%s/scenes.js", gen_dir);
        check_status("aim_scene_export_web_js", aim_scene_export_web_js(&sc_h2, "h2", 0, p));
        check_status("aim_scene_export_web_js", aim_scene_export_web_js(&sc_h2o, "h2o", 1, p));
    }
    aim_scene_free(&sc_h2);
    aim_scene_free(&sc_h2o);

    /* Write provenance.json */
    char pjson_path[2048];
    snprintf(pjson_path, sizeof(pjson_path), "%s/provenance.json", gen_dir);
    FILE *fj = fopen(pjson_path, "wb");
    if (!fj) {
        aim_wfn_destroy(w_h2); aim_wfn_destroy(w_h2o);
        aim_wfn_destroy(h2p); aim_wfn_destroy(nuc_p); aim_wfn_destroy(nuc_d);
        aim_ctx_destroy(ctx);
        return 1;
    }
    fprintf(fj, "{\n  \"thread_settings\": {\n    \"aim_context_workers\": %d", ctx_workers);
    for (size_t i = 0; i < sizeof(thread_controls)/sizeof(thread_controls[0]); ++i)
        fprintf(fj, ",\n    \"%s\": \"%s\"", thread_controls[i], thread_setting(thread_controls[i]));
    fprintf(fj, "\n  },\n  \"aim_version\": \"%s\",\n"
                "  \"sha256\": {\n"
                "    \"cmake_qc_programs\": \"%s\",\n"
                "    \"selectors_json\": \"%s\",\n"
                "    \"aim_h\": \"%s\"\n"
                "  },\n"
                "  \"n_qc_programs\": %d,\n"
                "  \"n_selectors\": %d,\n"
                "  \"n_int_operators\": %d,\n"
                "  \"n_parameters\": %d,\n"
                "  \"live_benchmarks\": {\n"
                "    \"h2_e_scf_au\": %.10f,\n"
                "    \"h2_sum_N\": %.8f,\n"
                "    \"h2_euler\": %d,\n"
                "    \"h2o_e_scf_au\": %.10f,\n"
                "    \"h2o_ncps\": %d,\n"
                "    \"h2o_euler\": %d,\n"
                "    \"h2o_gasscf_gas2\": %d,\n"
                "    \"h2o_chi_iso_mol_au\": %.8f,\n"
                "    \"h2o_keith_local_frac\": %.6f,\n"
                "    \"h2o_sigma_iso_O_ppm\": %.4f,\n"
                "    \"h2o_si_closure_mu\": %.3e,\n"
                "    \"hdp_rho_clamp_H\": %.10f,\n"
                "    \"hdp_rho_clamp_D\": %.10f,\n"
                "    \"hdp_gamma_mc_H\": %.10f,\n"
                "    \"hdp_gamma_mc_D\": %.10f\n"
                "  }\n"
                "}\n",
            aim_version_string(),
            sha_qc, sha_sel, sha_hdr,
            n_progs, (int)aim_selector_count(), (int)aim_ints_operator_count(), (int)aim_param_count(),
            e_h2_scf, drep_h2.sum_N, (int)rep_h2.euler,
            e_h2o_scf, (int)rep_h2o.n_found, (int)rep_h2o.euler, (int)gas_h2o.n_gas2_orb,
            h2o_mag_rep.chi_iso_mol_au, h2o_mag_rep.keith_local_fraction,
            h2o_mag_at[0].nmr_sigma_iso_ppm, h2o_si_rep.closure_error_mu,
            rho_clamp_H, rho_clamp_D, gamma_mc_H, gamma_mc_D);
    close_output(fj, pjson_path);

    /* Write provenance-tables.adoc (zero ']' inside inline latexmath:[...]) */
    char pt_path[2048];
    snprintf(pt_path, sizeof(pt_path), "%s/provenance-tables.adoc", gen_dir);
    FILE *ft = fopen(pt_path, "wb");
    if (!ft) return 1;
    fprintf(ft, "=== Live Computed Library Benchmarks & Inventory (`%s`)\n\n"
                "Every table below is generated directly by executing `libaim` at manual build time "
                "(bound to `cmake/aim_qc_programs.cmake` SHA-256 `%s`, `schemas/selectors.json` `%s`, and `include/aim.h` `%s`).\n\n"
                ".Live Benchmark Values Computed Directly by `libaim`\n"
                "[cols=\"2,2,2,3\",options=\"header\"]\n"
                "|===\n"
                "| System / Test | Metric | Computed Value | Provenance Notes\n"
                "| latexmath:[\\mathrm{H}_2] (`R = 1.4` bohr) | Total SCF Energy / Sum latexmath:[N] | `%.6f` a.u. / `%.6f` e | Recomputed via `aim_recompute_total_energy`; Euler latexmath:[\\chi = %d], sum latexmath:[L = %.3e] a.u.\n"
                "| latexmath:[\\mathrm{H}_2\\mathrm{O}] (seed SCF) | Critical Points / GASSCF GAS2 | `%d` CPs (latexmath:[\\chi = %d]) / `%d` GAS2 orbitals | Oxygen-basin projector, at most four active orbitals\n"
                "| latexmath:[\\mathrm{H}_2\\mathrm{O}] London-orbital coupled Hartree–Fock response | latexmath:[\\chi_{\\mathrm{iso}}] / Keith frac / latexmath:[\\sigma_{\\mathrm{iso}}(\\mathrm{O})] | `%.6f` a.u. / `%.3f` / `%.2f` ppm | Induced-current angular moment, regional sum residual `%.2e`\n"
                "| latexmath:[\\mathrm{H}_2\\mathrm{O}] Model transition | latexmath:[\\langle\\Psi_0\\vert\\hat{\\mathcal{O}}\\vert\\Psi_1\\rangle] closure / latexmath:[f_{01}] | `%.2e` / `%.5f` | Frontier orbitals of the one-electron core Hamiltonian\n"
                "| latexmath:[\\mathrm{HD}^+] Gaussian model | latexmath:[\\rho_e] vs latexmath:[\\Gamma_{\\mathrm{MC}}] at H/D | `%.6f` vs `%.6f` / `%.6f` vs `%.6f` | Fixed electronic density plus Gaussian nuclear densities weighted by inverse isotope mass\n"
                "|===\n\n"
                ".Live Registered Selector Fields (`aim_selector_count = %d`)\n"
                "[cols=\"2,1,1,1,3\",options=\"header\"]\n"
                "|===\n"
                "| Selector ID | Marks (`M1..M5`) | Current Tier | Best-Case Tier | Verdict & Slice\n",
            aim_version_string(),
            sha_qc, sha_sel, sha_hdr,
            eb_h2.e_total, drep_h2.sum_N, (int)rep_h2.euler, drep_h2.sum_L,
            (int)rep_h2o.n_found, (int)rep_h2o.euler, (int)gas_h2o.n_gas2_orb,
            h2o_mag_rep.chi_iso_mol_au, h2o_mag_rep.keith_local_fraction,
            h2o_mag_at[0].nmr_sigma_iso_ppm, h2o_mag_rep.closure_error_chi,
            h2o_si_rep.closure_error_mu, h2o_si_rep.oscillator_strength_len,
            rho_clamp_H, rho_clamp_D, gamma_mc_H, gamma_mc_D,
            (int)aim_selector_count());
    int32_t nsel = aim_selector_count();
    for (int32_t i = 0; i < nsel; ++i) {
        aim_selector_info s;
        check_status("aim_selector_get", aim_selector_get(i, &s));
        char mb[16];
        tier_marks_str(s.marks, mb);
        fprintf(ft, "| `%s` | `%s` | %s | %s | %s (%s)\n",
                s.id, mb, tier_str(s.tier), tier_str(s.best_case_tier), s.verdict, s.slice);
    }
    fprintf(ft, "|===\n\n"
                ".Live Integral Operator Catalog (`aim_ints_operator_count = %d`)\n"
                "[cols=\"2,1,1,2,3\",options=\"header\"]\n"
                "|===\n"
                "| Operator ID | Category | Comp | Operator inventory (MD/cint/int2/gen1) | Formula / Role\n",
            (int)aim_ints_operator_count());
    int32_t nops = aim_ints_operator_count();
    for (int32_t i = 0; i < nops; ++i) {
        aim_int_operator_info op;
        check_status("aim_ints_operator_get", aim_ints_operator_get(i, &op));
        fprintf(ft, "| `%s` | %s | `%d` | `%s/%s/%s/%s` | ",
                op.id, op.category, (int)op.components,
                op.in_internal_md ? "Y" : ".", op.in_libcint ? "Y" : ".",
                op.in_libint2 ? "Y" : ".", op.in_gen1int ? "Y" : ".");
        for (const char *c = op.formula; *c; ++c) {
            if (*c == '|') fputc('\\', ft);
            fputc(*c, ft);
        }
        fputc('\n', ft);
    }
    fprintf(ft, "|===\n");
    write_constants_table(ft);
    close_output(ft, pt_path);

    /* Write generated/cli-parameters.adoc across every live parameter domain. */
    {
        char cp_path[2048];
        snprintf(cp_path, sizeof(cp_path), "%s/cli-parameters.adoc", gen_dir);
        FILE *fpar = fopen(cp_path, "wb");
        if (!fpar) return 1;
        int32_t n_params = aim_param_count();
        const char *domains[64];
        int n_dom = 0;
        for (int32_t i = 0; i < n_params; ++i) {
            aim_param_spec sp;
            check_status("aim_param_get_spec", aim_param_get_spec(i, &sp));
            int seen = 0;
            for (int d = 0; d < n_dom; ++d) {
                if (strcmp(domains[d], sp.domain) == 0) { seen = 1; break; }
            }
            if (!seen && n_dom < 64) domains[n_dom++] = sp.domain;
        }
        fprintf(fpar, "[[app-cli-parameters]]\n"
                      "[appendix]\n"
                      "== Adjustable CLI and context parameters\n\n"
                      "Every CLI flag, key, type, default, interval bound, unit, and tuning note below is generated "
                      "directly from `libaim` (`aim_param_count() == %d` parameters across `%d` domains, "
                      "provenance SHA-256 `%s`). Pass options via typed `--<flag> <value>` flags, "
                      "`--param <key>=<value>`, or `-P <key>=<value>`, set them from C17 via "
                      "`aim_ctx_set_param_*`, inspect live definitions with `aim params [--domain <dom>] [--json]`, "
                      "and replay persisted runs from `.aimh5` (`/aim/parameters`).\n\n",
                (int)n_params, n_dom, sha_hdr);

        for (int d = 0; d < n_dom; ++d) {
            fprintf(fpar, "[[app-params-%s]]\n"
                          "=== Domain `%s`\n\n"
                          "[cols=\"4,2,3,5,2,8\",options=\"header\"]\n"
                          "|===\n"
                          "| Key / CLI Flag | Type | Default | Bounds / Choices | Units | Summary & Tuning Guidance\n",
                    domains[d], domains[d]);
            for (int32_t i = 0; i < n_params; ++i) {
                aim_param_spec sp;
                check_status("aim_param_get_spec", aim_param_get_spec(i, &sp));
                if (strcmp(sp.domain, domains[d]) != 0) continue;

                const char *tname = "unknown";
                if (sp.type == AIM_PARAM_INT64) tname = "int64";
                else if (sp.type == AIM_PARAM_REAL) tname = "real";
                else if (sp.type == AIM_PARAM_BOOL) tname = "bool";
                else if (sp.type == AIM_PARAM_ENUM) tname = "enum";

                char bbuf[512];
                if (sp.type == AIM_PARAM_BOOL || sp.type == AIM_PARAM_ENUM) {
                    snprintf(bbuf, sizeof(bbuf), "%s", sp.enum_choices ? sp.enum_choices : "");
                } else if (sp.type == AIM_PARAM_INT64) {
                    snprintf(bbuf, sizeof(bbuf), "%s%c%lld, %lld%c",
                             (sp.bound_flags & AIM_PARAM_ZERO_AUTO) ? "0 (auto) or " : "",
                             (sp.bound_flags & AIM_PARAM_MIN_OPEN) ? '(' : '[',
                             (long long)sp.min_i64,
                             (long long)sp.max_i64,
                             (sp.bound_flags & AIM_PARAM_MAX_OPEN) ? ')' : ']');
                } else {
                    snprintf(bbuf, sizeof(bbuf), "%s%c%.15g, %.15g%c",
                             (sp.bound_flags & AIM_PARAM_ZERO_AUTO) ? "0 (auto) or " : "",
                             (sp.bound_flags & AIM_PARAM_MIN_OPEN) ? '(' : '[',
                             sp.min_f64,
                             sp.max_f64,
                             (sp.bound_flags & AIM_PARAM_MAX_OPEN) ? ')' : ']');
                }

                fprintf(fpar, "| `");
                fputs_adoc_cell(fpar, sp.key);
                fprintf(fpar, "` +\n`");
                fputs_adoc_cell(fpar, sp.cli_flag);
                fprintf(fpar, "` | `%s` | `", tname);
                fputs_adoc_cell(fpar, sp.default_str ? sp.default_str : "");
                fprintf(fpar, "` | `");
                if (sp.type == AIM_PARAM_BOOL || sp.type == AIM_PARAM_ENUM)
                    fputs_adoc_choices(fpar, bbuf);
                else
                    fputs_adoc_cell(fpar, bbuf);
                fprintf(fpar, "` | ");
                fputs_adoc_cell(fpar, sp.units ? sp.units : "");
                fprintf(fpar, " | *");
                fputs_adoc_cell(fpar, sp.summary ? sp.summary : "");
                fprintf(fpar, "* — ");
                fputs_adoc_cell(fpar, sp.advice ? sp.advice : "");
                fputc('\n', fpar);
            }
            fprintf(fpar, "|===\n\n");
        }
        close_output(fpar, cp_path);
    }

    /* Write the registry appendix and each standalone guide. */
    char qa_path[2048];
    snprintf(qa_path, sizeof(qa_path), "%s/qc-appendices.adoc", gen_dir);
    FILE *fa = fopen(qa_path, "wb");
    if (!fa) return 1;
    fprintf(fa, "[[app-qc-hosts]]\n"
                "[appendix]\n"
                "== Quantum chemistry programs\n\n"
                "All %d QC program entries match the alphabetically ordered `AIM_QC_*` registry in `cmake/aim_qc_programs.cmake`.\n\n"
                "A registry entry or build toggle does not establish host qualification. Each program guide describes the states, operators, representations, and observables covered by its verified cases; the rolling QC Zoo retains case-level receipts and immutable revisions.\n\n",
            n_progs);

    for (int i = 0; i < n_progs; ++i) {
        const qc_prog_entry *e = &progs[i];
        char g_path[2048];
        snprintf(g_path, sizeof(g_path), "%s/aim-%s.adoc", guides_dir, e->slug);
        FILE *fg = fopen(g_path, "wb");
        if (!fg) { perror(g_path); return 1; }
        if (e->output_only) {
            fprintf(fa, "[[app-qc-%s]]\n=== ReSpect\n\n"
                        "* *Release scope:* planned local-output integration for `0.0.2+`.\n"
                        "* *Theory domain:* %s.\n"
                        "* *AIM workflow:* %s\n"
                        "* *Program and distribution:* %s[ReSpect program] and "
                        "https://respectprogram.org/download.html[license and downloads].\n"
                        "* *Standalone guide:* `aim-%s.html` / `aim-%s.pdf`\n\n",
                    e->slug, e->domain, e->workflow, e->repo, e->slug, e->slug);
            fprintf(fg, "= AIM integration roadmap for ReSpect (`%s`)\n\n"
                        "AIM registry SHA-256 `%s`. The `0.0.2+` roadmap covers local output from a licensed installation.\n\n"
                        "== Scientific scope\n\n%s. %s\n\n"
                        "== Qualification\n\n%s\n\n"
                        "The `-D%s=ON` target displays the registry entry. Obtain the program directly from the "
                        "https://respectprogram.org/download.html[official download page]. "
                        "See the %s[ReSpect program documentation] for supported methods.\n",
                    e->slug, sha_qc, e->domain, e->rep, e->workflow, e->opt, e->repo);
            close_output(fg, g_path);
            continue;
        }
        fprintf(fa, "[[app-qc-%s]]\n"
                    "=== %s\n\n"
                    "* *CMake Toggle & Target:* `-D%s=ON` (`aim_qc_%s`, build type `RelWithDebInfo`)\n"
                    "* *Theory Domain:* %s\n"
                    "* *Field Representation:* %s\n"
                    "* *Visibility Policy:* %s\n"
                    "* *AIM Integration Workflow:* %s\n"
                    "* *Standalone Guide:* `aim-%s.html` / `aim-%s.pdf`\n\n",
                e->slug, e->repo,
                e->opt, e->slug,
                e->domain,
                e->rep,
                strcmp(e->slug, "grasp") == 0 ? "Registered atomic host; local upstream source and prospective AIM branch" :
                    (e->is_private ? "Private fork (`--private`, upstream license terms)" : "Public `aim` branch on `github.com/ecbrown`"),
                e->workflow,
                e->slug, e->slug);

        {
            fprintf(fg, "= AIM User Guide for %s (`%s`)\n"
                        ":toc:\n"
                        ":sectnums:\n"
                        ":stem: latexmath\n"
                        ":icons: text\n\n"
                        "AIM library version `%s` | CMake toggle `-D%s=ON` | Provenance SHA-256 `%s`.\n\n"
                        "== Scientific Scope & Theory Domain\n\n"
                        "* *Host Software:* `%s` (`aim` branch)\n"
                        "* *Theory Domain:* %s\n"
                        "* *Field for integration:* %s\n\n"
                        "Qualify each native calculation by checking the particle counts, units, "
                        "state labels, and basis conventions after export. The main manual identifies "
                        "the multicomponent systems with archived native inputs and outputs.\n\n"
                        "== Configuring, Building, and Testing via AIM CMake\n\n"
                        "[source,sh]\n"
                        "----\n"
                        "cmake -S . -B build-%s -DCMAKE_BUILD_TYPE=RelWithDebInfo -D%s=ON%s\n"
                        "cmake --build build-%s --target aim_qc_%s -j 8\n"
                        "----\n\n"
                        "== Recommended AIM Workflow\n\n"
                        "%s\n\n"
                        "== Provenance Anchor & Further Reading\n\n"
                        "See the https://ecbrown.github.io/aim/manual/[AIM manual] for solver definitions "
                        "and benchmark data, and the https://ecbrown.github.io/QTAIM/[research monograph] "
                        "for derivations.\n",
                    e->repo, e->slug,
                    aim_version_string(),
                    e->opt, sha_qc,
                    e->repo, e->domain, e->rep,
                    e->slug, e->opt,
                    strcmp(e->slug, "grasp") == 0 ? " -DAIM_QC_SOURCE_CACHE_DIR=\"$HOME/src\"" : "",
                    e->slug, e->slug, e->workflow);
            close_output(fg, g_path);
        }
    }
    close_output(fa, qa_path);

    aim_wfn_destroy(w_h2);
    aim_wfn_destroy(w_h2o);
    aim_wfn_destroy(h2p);
    aim_wfn_destroy(nuc_p);
    aim_wfn_destroy(nuc_d);
    aim_ctx_destroy(ctx);
    if (verify) {
        const char *files[] = {
            "generated/provenance.json", "generated/provenance-tables.adoc",
            "generated/cli-parameters.adoc",
            "generated/qc-appendices.adoc", "generated/h2-scene.svg",
            "generated/h2o-scene.svg", "generated/h2o-scene.u3d", "generated/scenes.js"
        };
        for (size_t i = 0; i < sizeof(files) / sizeof(files[0]); ++i)
            if (!same_digest(out_dir, argv[4], files[i])) return 1;
        for (int i = 0; i < n_progs; ++i) {
            char leaf[128];
            snprintf(leaf, sizeof(leaf), "programs/aim-%s.adoc", progs[i].slug);
            if (!same_digest(out_dir, argv[4], leaf)) return 1;
        }
        puts("Verified all generated provenance, tables, guide sources and scenes.");
        return 0;
    }
    printf("GENERATED manual provenance, %d QC appendix sections, %d standalone guides, SVG/U3D/JS scenes.\n",
           n_progs, n_progs);
    return 0;
}
