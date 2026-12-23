/*
 * aim_cli_mcp_host.c — State-bound local MCP AIM run and output reservation.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif

#define AIM_JSON_DECODE_STRING 1

#include "aim_cli_mcp_host.h"
#include "aim_json_internal.h"
#include "../manual/aim_manual_sha256.h"

#include "aim.h"

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#if defined(_WIN32)
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>
#else
#  include <unistd.h>
#endif

#define MCP_PATH_CAP 4096u
#define MCP_JSON_CAP 32768u
#define MCP_MARKER_CAP 12288u

typedef struct mcp_json_buf {
    char *data;
    size_t cap;
    size_t len;
    int failed;
} mcp_json_buf;

typedef struct mcp_run_request {
    char input_path[MCP_PATH_CAP];
    char input_file[MCP_PATH_CAP];
    char output_path[MCP_PATH_CAP];
    char receipt_path[MCP_PATH_CAP];
    char reservation_id[65];
    char symmetry[AIM_WFX_STATE_TEXT_CAP];
    char selector_id[AIM_H5_SELECTOR_ID_CAP];
    char native_operator[64];
    int has_reservation_id;
    int has_output_paths;
    int has_native_operator;
    int has_tolerances;
    int32_t bie_mode;
    int32_t integrals_mode;
    int32_t n_threads;
    int32_t force_c1;
    int32_t store_ias;
    double scale_factor;
    double tol_molecular;
    double tol_regional;
    double tol_end_to_end;
    aim_wfx_state_selector state_selector;
} mcp_run_request;

typedef struct mcp_run_summary {
    int32_t n_cps;
    int32_t n_atoms;
    int32_t has_bie;
    int32_t has_basin_errors;
    int32_t unconverged;
    int32_t topology_flags;
    int32_t topology_euler;
    int32_t topology_consistent;
    double sum_population;
    double sum_bie;
} mcp_run_summary;

static void mcp_json_init(mcp_json_buf *b, char *data, size_t cap)
{
    b->data = data;
    b->cap = cap;
    b->len = 0u;
    b->failed = !data || cap == 0u;
    if (!b->failed) data[0] = '\0';
}

static void mcp_json_raw(mcp_json_buf *b, const char *s)
{
    size_t n = s ? strlen(s) : 0u;
    if (!b || b->failed || n >= b->cap - b->len) {
        if (b) b->failed = 1;
        return;
    }
    if (n) memcpy(b->data + b->len, s, n);
    b->len += n;
    b->data[b->len] = '\0';
}

static void mcp_json_quoted(mcp_json_buf *b, const char *s)
{
    static const char hex[] = "0123456789abcdef";
    mcp_json_raw(b, "\"");
    if (s) {
        for (const unsigned char *p = (const unsigned char *)s; *p && !b->failed; ++p) {
            char escaped[7];
            if (*p == '"' || *p == '\\') {
                escaped[0] = '\\';
                escaped[1] = (char)*p;
                escaped[2] = '\0';
                mcp_json_raw(b, escaped);
            } else if (*p < 0x20u) {
                escaped[0] = '\\'; escaped[1] = 'u'; escaped[2] = '0'; escaped[3] = '0';
                escaped[4] = hex[*p >> 4]; escaped[5] = hex[*p & 15u]; escaped[6] = '\0';
                mcp_json_raw(b, escaped);
            } else {
                char byte[2] = {(char)*p, '\0'};
                mcp_json_raw(b, byte);
            }
        }
    }
    mcp_json_raw(b, "\"");
}

static void mcp_json_i64(mcp_json_buf *b, int64_t v)
{
    char text[32];
    int n = snprintf(text, sizeof(text), "%" PRId64, v);
    if (n < 0 || (size_t)n >= sizeof(text)) b->failed = 1;
    else mcp_json_raw(b, text);
}

static void mcp_json_i32(mcp_json_buf *b, int32_t v)
{
    char text[24];
    int n = snprintf(text, sizeof(text), "%d", (int)v);
    if (n < 0 || (size_t)n >= sizeof(text)) b->failed = 1;
    else mcp_json_raw(b, text);
}

static void mcp_json_f64(mcp_json_buf *b, double v)
{
    char text[64];
    if (!isfinite(v)) {
        mcp_json_raw(b, "null");
        return;
    }
    int n = snprintf(text, sizeof(text), "%.17g", v);
    if (n < 0 || (size_t)n >= sizeof(text)) b->failed = 1;
    else mcp_json_raw(b, text);
}

static void mcp_json_bool(mcp_json_buf *b, int v)
{
    mcp_json_raw(b, v ? "true" : "false");
}

static int mcp_json_finish(mcp_json_buf *b)
{
    return b && !b->failed && b->len < b->cap;
}

static int mcp_args_valid(const char *args, const char **end_out)
{
    if (!args || *aim_json_ws(args) != '{') return 0;
    const char *end = aim_json_value_end(args, 0u);
    if (!end || *aim_json_ws(end) != '\0') return 0;
    if (end_out) *end_out = end;
    return 1;
}

/* The MCP helpers reject duplicate argument keys instead of inheriting the
 * first-value/last-value ambiguity of generic JSON object lookup. */
static int mcp_arg_value(const char *args, const char *key, const char **value_out)
{
    const char *end = NULL;
    if (!key || !value_out || !mcp_args_valid(args, &end)) return 0;
    *value_out = NULL;
    size_t matches = 0u;
    const char *p = aim_json_ws(args) + 1;
    while (p < end) {
        p = aim_json_ws(p);
        if (*p == '}') break;
        const char *key_end = aim_json_string_end(p);
        if (!key_end || key_end > end) return 0;
        int is_match = aim_json_string_equal(p, key);
        p = aim_json_ws(key_end);
        if (*p++ != ':') return 0;
        p = aim_json_ws(p);
        const char *value = p;
        const char *value_end = aim_json_value_end(p, 1u);
        if (!value_end || value_end > end) return 0;
        if (is_match) {
            *value_out = value;
            ++matches;
        }
        p = aim_json_ws(value_end);
        if (*p == ',') ++p;
        else if (*p != '}') return 0;
    }
    return matches <= 1u;
}

static int mcp_args_only(const char *args, const char *const *allowed, size_t allowed_count)
{
    const char *end = NULL;
    if (!mcp_args_valid(args, &end)) return 0;
    const char *p = aim_json_ws(args) + 1;
    while (p < end) {
        p = aim_json_ws(p);
        if (*p == '}') return 1;
        const char *key_end = aim_json_string_end(p);
        if (!key_end || key_end > end) return 0;
        int accepted = 0;
        for (size_t i = 0u; i < allowed_count; ++i)
            if (aim_json_string_equal(p, allowed[i])) accepted = 1;
        if (!accepted) return 0;
        p = aim_json_ws(key_end);
        if (*p++ != ':') return 0;
        const char *value_end = aim_json_value_end(p, 1u);
        if (!value_end || value_end > end) return 0;
        p = aim_json_ws(value_end);
        if (*p == ',') ++p;
        else if (*p != '}') return 0;
    }
    return 0;
}

static int mcp_read_string(const char *args, const char *key, char *out, size_t cap, int required)
{
    const char *v = NULL;
    if (!out || cap == 0u || !mcp_arg_value(args, key, &v)) return 0;
    out[0] = '\0';
    if (!v) return !required;
    if (*v != '"' || !aim_json_decode_string(v, out, cap)) return 0;
    return !required || out[0] != '\0';
}

static int mcp_read_i64(const char *args, const char *key, int64_t *out, int required, int *present)
{
    const char *v = NULL;
    if (!out || !mcp_arg_value(args, key, &v)) return 0;
    if (present) *present = v != NULL;
    if (!v) return !required;
    const char *end = aim_json_number_end(v);
    if (!end || end == v || memchr(v, '.', (size_t)(end - v)) ||
        memchr(v, 'e', (size_t)(end - v)) || memchr(v, 'E', (size_t)(end - v))) return 0;
    errno = 0;
    char *parsed_end = NULL;
    long long value = strtoll(v, &parsed_end, 10);
    if (errno != 0 || parsed_end != end) return 0;
    *out = (int64_t)value;
    return 1;
}

static int mcp_read_double(const char *args, const char *key, double *out, int required, int *present)
{
    const char *v = NULL;
    if (!out || !mcp_arg_value(args, key, &v)) return 0;
    if (present) *present = v != NULL;
    if (!v) return !required;
    const char *end = aim_json_number_end(v);
    if (!end || end == v) return 0;
    errno = 0;
    char *parsed_end = NULL;
    double value = strtod(v, &parsed_end);
    if (errno != 0 || parsed_end != end || !isfinite(value)) return 0;
    *out = value;
    return 1;
}

static int mcp_read_bool(const char *args, const char *key, int32_t *out, int required, int *present)
{
    const char *v = NULL;
    if (!out || !mcp_arg_value(args, key, &v)) return 0;
    if (present) *present = v != NULL;
    if (!v) return !required;
    if (strncmp(v, "true", 4u) == 0 && !isalnum((unsigned char)v[4])) { *out = 1; return 1; }
    if (strncmp(v, "false", 5u) == 0 && !isalnum((unsigned char)v[5])) { *out = 0; return 1; }
    return 0;
}

static int mcp_path_text_ok(const char *path)
{
    if (!path || !path[0] || strlen(path) >= MCP_PATH_CAP || strstr(path, "://")) return 0;
    for (const unsigned char *p = (const unsigned char *)path; *p; ++p)
        if (*p < 0x20u || *p == 0x7fu) return 0;
    return 1;
}

static int mcp_path_exists(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    (void)fclose(fp);
    return 1;
}

static int mcp_write_exclusive(const char *path, const char *data, size_t length)
{
    FILE *fp = fopen(path, "wbx");
    if (!fp) return 0;
    int failed = (length && fwrite(data, 1u, length, fp) != length) || ferror(fp);
    if (fclose(fp) != 0) failed = 1;
    if (failed) (void)remove(path);
    return !failed;
}

static int mcp_make_sidecar(const char *path, const char *suffix, char *out, size_t cap)
{
    int n = snprintf(out, cap, "%s%s", path, suffix);
    return n >= 0 && (size_t)n < cap;
}

static int mcp_output_paths_valid(const char *out_path, const char *receipt_path)
{
    size_t out_len = out_path ? strlen(out_path) : 0u;
    size_t receipt_len = receipt_path ? strlen(receipt_path) : 0u;
    return mcp_path_text_ok(out_path) && mcp_path_text_ok(receipt_path) &&
           out_len > 6u && strcmp(out_path + out_len - 6u, ".aimh5") == 0 &&
           receipt_len > 5u && strcmp(receipt_path + receipt_len - 5u, ".json") == 0 &&
           strcmp(out_path, receipt_path) != 0 && !strchr(out_path, '#') && !strchr(receipt_path, '#');
}

static int mcp_source_file_path(const char *spec, char *path, size_t cap)
{
    if (!mcp_path_text_ok(spec)) return 0;
    const char *hash = strchr(spec, '#');
    size_t length = hash ? (size_t)(hash - spec) : strlen(spec);
    if (length == 0u || length >= cap) return 0;
    memcpy(path, spec, length);
    path[length] = '\0';
    return 1;
}

int aim_cli_mcp_utc(struct timespec *now)
{
#if defined(TIME_UTC)
    if (timespec_get(now, TIME_UTC) == TIME_UTC) return 1;
#endif
#if !defined(_WIN32) && defined(CLOCK_REALTIME)
    if (clock_gettime(CLOCK_REALTIME, now) == 0) return 1;
#endif
    (void)now;
    return 0;
}

static int mcp_make_auto_paths(const char *input_file, char *out, size_t out_cap,
                               char *receipt, size_t receipt_cap)
{
    char stem[MCP_PATH_CAP];
    size_t n = strlen(input_file);
    if (n == 0u || n >= sizeof(stem)) return 0;
    memcpy(stem, input_file, n + 1u);
    const char *suffixes[] = {".aimh5", ".wfx", ".h5"};
    for (size_t i = 0u; i < sizeof(suffixes) / sizeof(suffixes[0]); ++i) {
        size_t suffix_len = strlen(suffixes[i]);
        if (n > suffix_len && strcmp(stem + n - suffix_len, suffixes[i]) == 0) {
            stem[n - suffix_len] = '\0';
            break;
        }
    }
    struct timespec now;
    if (!aim_cli_mcp_utc(&now)) return 0;
    int no = snprintf(out, out_cap, "%s.mcp-%" PRIdMAX "-%09ld.aimh5",
                      stem, (intmax_t)now.tv_sec, now.tv_nsec);
    int nr = snprintf(receipt, receipt_cap, "%s.mcp-%" PRIdMAX "-%09ld.receipt.json",
                      stem, (intmax_t)now.tv_sec, now.tv_nsec);
    return no >= 0 && (size_t)no < out_cap && nr >= 0 && (size_t)nr < receipt_cap;
}

static int mcp_reservation_markers(const char *out_path, const char *receipt_path,
                                   char *out_marker, size_t out_cap,
                                   char *receipt_marker, size_t receipt_cap)
{
    return mcp_make_sidecar(out_path, ".mcp-reserve", out_marker, out_cap) &&
           mcp_make_sidecar(receipt_path, ".mcp-reserve", receipt_marker, receipt_cap);
}

static int mcp_reserve_pair(const char *out_path, const char *receipt_path, char id_out[65])
{
    char out_marker[MCP_PATH_CAP], receipt_marker[MCP_PATH_CAP];
    char text[MCP_MARKER_CAP];
    if (!mcp_output_paths_valid(out_path, receipt_path) ||
        !mcp_reservation_markers(out_path, receipt_path, out_marker, sizeof(out_marker),
                                 receipt_marker, sizeof(receipt_marker)) ||
        mcp_path_exists(out_path) || mcp_path_exists(receipt_path) ||
        mcp_path_exists(out_marker) || mcp_path_exists(receipt_marker)) return 0;
    struct timespec now;
    if (!aim_cli_mcp_utc(&now)) return 0;
    int n = snprintf(text, sizeof(text),
                     "schema=aim.mcp.reservation.v1\ncreated=%" PRIdMAX ".%09ld\n"
                     "output=%s\nreceipt=%s\n",
                     (intmax_t)now.tv_sec, now.tv_nsec, out_path, receipt_path);
    if (n < 0 || (size_t)n >= sizeof(text)) return 0;
    if (!mcp_write_exclusive(out_marker, text, (size_t)n)) return 0;
    if (!mcp_write_exclusive(receipt_marker, text, (size_t)n)) {
        (void)remove(out_marker);
        return 0;
    }
    if (aim_sha256_file_hex(out_marker, id_out) != 0) {
        (void)remove(out_marker);
        (void)remove(receipt_marker);
        return 0;
    }
    return 1;
}

static int mcp_validate_reservation(const char *out_path, const char *receipt_path,
                                    const char *reservation_id)
{
    char out_marker[MCP_PATH_CAP], receipt_marker[MCP_PATH_CAP];
    char out_hash[65], receipt_hash[65];
    char marker_text[MCP_MARKER_CAP];
    if (!reservation_id || strlen(reservation_id) != 64u ||
        !mcp_reservation_markers(out_path, receipt_path, out_marker, sizeof(out_marker),
                                 receipt_marker, sizeof(receipt_marker)) ||
        aim_sha256_file_hex(out_marker, out_hash) != 0 ||
        aim_sha256_file_hex(receipt_marker, receipt_hash) != 0) return 0;
    FILE *fp = fopen(out_marker, "rb");
    if (!fp) return 0;
    size_t n = fread(marker_text, 1u, sizeof(marker_text) - 1u, fp);
    int io_error = ferror(fp);
    int close_error = fclose(fp) != 0;
    if (io_error || close_error || n == sizeof(marker_text) - 1u) return 0;
    marker_text[n] = '\0';
    char path_records[MCP_PATH_CAP * 2u + 32u];
    int rec = snprintf(path_records, sizeof(path_records), "output=%s\nreceipt=%s\n", out_path, receipt_path);
    return rec >= 0 && (size_t)rec < sizeof(path_records) &&
           strstr(marker_text, path_records) != NULL &&
           strcmp(out_hash, reservation_id) == 0 && strcmp(receipt_hash, reservation_id) == 0;
}

static int mcp_read_enum(const char *args, const char *key, const char *const *names,
                         const int32_t *values, size_t count, int32_t default_value,
                         int32_t *value_out, int *present_out)
{
    const char *v = NULL;
    if (!mcp_arg_value(args, key, &v)) return 0;
    if (present_out) *present_out = v != NULL;
    if (!v) { *value_out = default_value; return 1; }
    for (size_t i = 0u; i < count; ++i) {
        if (aim_json_string_equal(v, names[i])) {
            *value_out = values[i];
            return 1;
        }
    }
    return 0;
}

static int mcp_parse_run_request(const char *args, mcp_run_request *r)
{
    static const char *const allowed[] = {
        "input_path", "state_id", "native_root", "native_root_index_base", "symmetry", "density_kind",
        "out_aimh5", "receipt_json", "reservation_id", "selector", "native_operator", "bie", "integrals",
        "scale_factor", "force_c1_symmetry", "store_cartesian_ias", "threads",
        "tol_molecular_hartree", "tol_regional_hartree", "tol_end_to_end_hartree"
    };
    static const char *const bie_names[] = {"off", "on", "auto"};
    static const int32_t bie_values[] = {AIM_H5_BIE_OFF, AIM_H5_BIE_ON, AIM_H5_BIE_AUTO};
    static const char *const integral_names[] = {"none", "one_electron", "one_electron_and_two_electron", "auto"};
    static const int32_t integral_values[] = {0, 1, 2, -1};
    char density_kind[32] = "PRIMARY_ORBITALS";
    int has_state_id = 0, has_native_root = 0, has_root_base = 0;
    int has_out = 0, has_receipt = 0, has_tol_mol = 0, has_tol_reg = 0, has_tol_end = 0;
    int has_force_c1 = 0, has_store_ias = 0, has_threads = 0, has_scale = 0;
    int64_t state_id = -1, native_root = -1, root_base = -1, integer = 0;
    double number = 0.0;
    int32_t bool_value = 0;
    memset(r, 0, sizeof(*r));
    if (!mcp_args_only(args, allowed, sizeof(allowed) / sizeof(allowed[0]))) return 0;
    r->bie_mode = AIM_H5_BIE_AUTO;
    r->integrals_mode = -1;
    r->n_threads = 1;
    r->scale_factor = 1.0;
    r->selector_id[0] = '\0';
    if (!mcp_read_string(args, "input_path", r->input_path, sizeof(r->input_path), 1) ||
        !mcp_source_file_path(r->input_path, r->input_file, sizeof(r->input_file)) ||
        !mcp_read_i64(args, "state_id", &state_id, 0, &has_state_id) ||
        !mcp_read_i64(args, "native_root", &native_root, 0, &has_native_root) ||
        !mcp_read_i64(args, "native_root_index_base", &root_base, 0, &has_root_base) ||
        !mcp_read_string(args, "symmetry", r->symmetry, sizeof(r->symmetry), 0) ||
        !mcp_read_string(args, "density_kind", density_kind, sizeof(density_kind), 0) ||
        !mcp_read_string(args, "out_aimh5", r->output_path, sizeof(r->output_path), 0) ||
        !mcp_read_string(args, "receipt_json", r->receipt_path, sizeof(r->receipt_path), 0) ||
        !mcp_read_string(args, "reservation_id", r->reservation_id, sizeof(r->reservation_id), 0) ||
        !mcp_read_string(args, "selector", r->selector_id, sizeof(r->selector_id), 0) ||
        !mcp_read_string(args, "native_operator", r->native_operator, sizeof(r->native_operator), 0)) return 0;
    const char *v = NULL;
    if (!mcp_arg_value(args, "receipt_json", &v)) return 0;
    has_receipt = v != NULL;
    if (!mcp_arg_value(args, "out_aimh5", &v)) return 0;
    has_out = v != NULL;
    if (has_out != has_receipt) return 0;
    r->has_output_paths = has_out;
    if (!mcp_arg_value(args, "reservation_id", &v)) return 0;
    r->has_reservation_id = v != NULL;
    if (r->has_reservation_id && !r->has_output_paths) return 0;
    if (!mcp_arg_value(args, "native_operator", &v)) return 0;
    r->has_native_operator = v != NULL;
    if (!mcp_read_enum(args, "bie", bie_names, bie_values,
                       sizeof(bie_names) / sizeof(bie_names[0]), AIM_H5_BIE_AUTO,
                       &r->bie_mode, NULL) ||
        !mcp_read_enum(args, "integrals", integral_names, integral_values,
                       sizeof(integral_names) / sizeof(integral_names[0]), -1,
                       &r->integrals_mode, NULL)) return 0;
    if (r->selector_id[0] == '\0') memcpy(r->selector_id, "auto", sizeof("auto"));
    if (!mcp_read_double(args, "scale_factor", &number, 0, &has_scale)) return 0;
    if (has_scale) r->scale_factor = number;
    if (!(r->scale_factor > 0.0)) return 0;
    if (!mcp_read_bool(args, "force_c1_symmetry", &bool_value, 0, &has_force_c1)) return 0;
    if (has_force_c1) r->force_c1 = bool_value;
    if (!mcp_read_bool(args, "store_cartesian_ias", &bool_value, 0, &has_store_ias)) return 0;
    if (has_store_ias) r->store_ias = bool_value;
    if (!mcp_read_i64(args, "threads", &integer, 0, &has_threads)) return 0;
    if (has_threads) {
        if (integer < 1 || integer > 256) return 0;
        r->n_threads = (int32_t)integer;
    }
    if (!mcp_read_double(args, "tol_molecular_hartree", &r->tol_molecular, 0, &has_tol_mol) ||
        !mcp_read_double(args, "tol_regional_hartree", &r->tol_regional, 0, &has_tol_reg) ||
        !mcp_read_double(args, "tol_end_to_end_hartree", &r->tol_end_to_end, 0, &has_tol_end)) return 0;
    if ((has_tol_mol || has_tol_reg || has_tol_end) && !(has_tol_mol && has_tol_reg && has_tol_end)) return 0;
    r->has_tolerances = has_tol_mol && has_tol_reg && has_tol_end;
    if (r->has_tolerances && (!(r->tol_molecular > 0.0) || !(r->tol_regional > 0.0) ||
                              !(r->tol_end_to_end > 0.0))) return 0;
    if (has_state_id == (has_native_root || has_root_base || r->symmetry[0] != '\0')) return 0;
    if (has_state_id) {
        if (state_id < 0) return 0;
        r->state_selector.mode = AIM_WFX_SELECT_STATE_ID;
        r->state_selector.state_id = state_id;
    } else {
        if (!(has_native_root && has_root_base && r->symmetry[0] != '\0') ||
            native_root < 0 || (root_base != 0 && root_base != 1)) return 0;
        r->state_selector.mode = AIM_WFX_SELECT_NATIVE_ROOT;
        r->state_selector.native_root = native_root;
        r->state_selector.native_root_index_base = (int32_t)root_base;
        r->state_selector.symmetry = r->symmetry;
    }
    if (strcmp(density_kind, "PRIMARY_ORBITALS") == 0 ||
        strcmp(density_kind, "DHF") == 0 || strcmp(density_kind, "SCF") == 0)
        r->state_selector.density_kind = AIM_WFX_DEFAULT_ORBITALS;
    else if (strcmp(density_kind, "CI_UNRELAXED") == 0)
        r->state_selector.density_kind = AIM_WFX_CI_UNRELAXED;
    else if (strcmp(density_kind, "ZVEC_RELAXED") == 0)
        r->state_selector.density_kind = AIM_WFX_ZVEC_RELAXED;
    else if (strcmp(density_kind, "CC_LAMBDA_UNRELAXED") == 0)
        r->state_selector.density_kind = AIM_WFX_CC_LAMBDA_UNRELAXED;
    else if (strcmp(density_kind, "EOM_CC_UNRELAXED") == 0)
        r->state_selector.density_kind = AIM_WFX_EOM_CC_UNRELAXED;
    else return 0;
    if (r->has_reservation_id && strlen(r->reservation_id) != 64u) return 0;
    if (r->has_output_paths && !mcp_output_paths_valid(r->output_path, r->receipt_path)) return 0;
    return 1;
}

static int mcp_identity_matches(const aim_wfx_state_identity *a, const aim_wfx_state_identity *b)
{
    if (!a || !b || !a->identity_record_present || !b->identity_record_present ||
        a->state_id != b->state_id || a->density_kind != b->density_kind ||
        a->wfx_state != b->wfx_state || a->solved != b->solved || a->converged != b->converged ||
        a->selected != b->selected || a->has_native_root != b->has_native_root) return 0;
    if (a->has_native_root && (a->native_root != b->native_root ||
        a->native_root_index_base != b->native_root_index_base ||
        a->native_root_resolved != b->native_root_resolved || strcmp(a->symmetry, b->symmetry) != 0)) return 0;
    return 1;
}

static int mcp_read_summary(const char *h5_path, int32_t run_rc, mcp_run_summary *s)
{
    int32_t ncps = 0, nat = 0, has_bie = 0;
    int32_t basin_errors = 0;
    if (!s || aim_h5_read_topology(h5_path, &ncps, 0, NULL, NULL) != AIM_OK ||
        aim_h5_read_basins(h5_path, &nat, &has_bie, 0, NULL, NULL) != AIM_OK ||
        ncps < 0 || nat <= 0) return 0;
    aim_cp *cps = ncps ? calloc((size_t)ncps, sizeof(*cps)) : NULL;
    aim_atom_result *atoms = calloc((size_t)nat, sizeof(*atoms));
    aim_basin_error *errors = calloc((size_t)nat, sizeof(*errors));
    if ((ncps && !cps) || !atoms || !errors) { free(cps); free(atoms); free(errors); return 0; }
    aim_cp_search_report report;
    memset(&report, 0, sizeof(report));
    int32_t n_cps_read = ncps;
    int32_t rc = aim_h5_read_topology(h5_path, &n_cps_read, ncps, cps, &report);
    if (rc == AIM_OK && n_cps_read != ncps) rc = AIM_ERR_RANGE;
    if (rc == AIM_OK) rc = aim_h5_read_basins(h5_path, &s->n_atoms, &s->has_bie, nat, atoms, errors);
    if (rc == AIM_OK && aim_h5_read_basin_errors_present(h5_path, &basin_errors) == AIM_OK)
        s->has_basin_errors = basin_errors;
    if (rc != AIM_OK) { free(cps); free(atoms); free(errors); return 0; }
    s->n_cps = n_cps_read;
    int32_t observed[4] = {0, 0, 0, 0};
    for (int32_t i = 0; i < s->n_cps; ++i) {
        int32_t sig = cps[i].signature;
        if (cps[i].rank == 3 && (sig == -3 || sig == -1 || sig == 1 || sig == 3)) ++observed[(sig + 3) / 2];
    }
    double sum_n = 0.0, sum_e = 0.0;
    int32_t finite_energies = 0;
    int32_t unconverged = 0;
    for (int32_t i = 0; i < s->n_atoms; ++i) {
        sum_n += atoms[i].N;
        if (s->has_bie && isfinite(atoms[i].E_BIE)) { sum_e += atoms[i].E_BIE; ++finite_energies; }
        if (errors[i].n_unconverged_panels != 0) ++unconverged;
    }
    s->unconverged = unconverged;
    s->topology_flags = report.status_flags;
    s->topology_euler = report.euler;
    s->topology_consistent = (int64_t)observed[0] + observed[1] + observed[2] + observed[3] == s->n_cps &&
        (int64_t)observed[0] - observed[1] + observed[2] - observed[3] == s->topology_euler &&
        memcmp(observed, report.counts_nbrc, sizeof(observed)) == 0;
    s->sum_population = sum_n;
    s->sum_bie = (s->has_bie && finite_energies == s->n_atoms) ? sum_e : NAN;
    (void)run_rc;
    free(cps); free(atoms); free(errors);
    return 1;
}

static int mcp_pair_density_is_full(const aim_wfn *wfn, int32_t *tier_out, double *residual_out,
                                    const char **status_out)
{
    int32_t tier = AIM_XC_UNAVAILABLE;
    double residual = NAN;
    if (aim_wfn_xc_info(wfn, &tier, &residual, NULL) != AIM_OK) {
        if (tier_out) *tier_out = tier;
        if (residual_out) *residual_out = residual;
        if (status_out) *status_out = "unavailable";
        return 0;
    }
    if (tier_out) *tier_out = tier;
    if (residual_out) *residual_out = residual;
    if (tier == AIM_XC_HF_EXCHANGE) {
        if (status_out) *status_out = "exact_determinant";
        return 1;
    }
    if (tier == AIM_XC_EXACT_2RDM && isfinite(residual) && residual == 0.0) {
        if (status_out) *status_out = "exact_2rdm";
        return 1;
    }
    if (tier == AIM_XC_LOWRANK_MODES && isfinite(residual) && residual == 0.0) {
        if (status_out) *status_out = "complete_low_rank_modes";
        return 1;
    }
    if (status_out) *status_out = tier == AIM_XC_UNAVAILABLE ? "unavailable" : "not_proven_complete";
    return 0;
}

static const char *mcp_bie_name(int32_t mode)
{
    return mode == AIM_H5_BIE_OFF ? "off" : mode == AIM_H5_BIE_ON ? "on" : "auto";
}

static const char *mcp_integrals_name(int32_t mode)
{
    return mode < 0 ? "auto" : mode == 0 ? "none" : mode == 1 ? "one_electron" : "one_electron_and_two_electron";
}

static void mcp_energy_residual(mcp_json_buf *b, const char *name, double lhs, double rhs,
                                double tolerance, int has_tolerance, int available,
                                int qualified, int leading_comma)
{
    if (leading_comma) mcp_json_raw(b, ",");
    mcp_json_quoted(b, name); mcp_json_raw(b, ":{");
    mcp_json_raw(b, "\"residual_hartree\":");
    mcp_json_f64(b, available ? lhs - rhs : NAN);
    mcp_json_raw(b, ",\"tolerance_hartree\":");
    mcp_json_f64(b, has_tolerance ? tolerance : NAN);
    mcp_json_raw(b, ",\"numeric_status\":");
    if (!available) mcp_json_quoted(b, "unavailable");
    else if (!has_tolerance) mcp_json_quoted(b, "tolerance_unset");
    else mcp_json_quoted(b, fabs(lhs - rhs) <= tolerance ? "within_tolerance" : "outside_tolerance");
    mcp_json_raw(b, ",\"qualification_status\":");
    if (!available) mcp_json_quoted(b, "unavailable");
    else if (!qualified) mcp_json_quoted(b, "unresolved_provenance");
    else if (!has_tolerance) mcp_json_quoted(b, "unresolved_tolerance");
    else mcp_json_quoted(b, fabs(lhs - rhs) <= tolerance ? "passed" : "failed");
    mcp_json_raw(b, "}");
}

static int mcp_build_receipt(
    char *report, size_t report_cap, const mcp_run_request *r,
    const char *reservation_id, const char *input_sha, const char *output_sha,
    const aim_wfx_state_identity *state, const aim_h5_selector_report *selector,
    const mcp_run_summary *summary, const aim_wfn *wfn, int32_t run_rc,
    double native_energy, int native_available, const char *native_source,
    int native_state_match, double molecular_energy, int molecular_available,
    double population_electrons, const char *pair_status, int pair_full,
    int32_t xc_tier, double xc_residual, int full_bie_available)
{
    mcp_json_buf b;
    mcp_json_init(&b, report, report_cap);
    int warning = run_rc == AIM_ERR_CONVERGE || summary->unconverged != 0;
    const char *run_status = warning ? "completed_with_warning" : "completed";
    int has_regional = full_bie_available && isfinite(summary->sum_bie);
    double n_residual = summary->sum_population - population_electrons;
    double n_tolerance = fmax(0.005, 0.0002 * population_electrons);
    int n_pass = isfinite(n_residual) && fabs(n_residual) <= n_tolerance;
    double d_mol_native = molecular_available && native_available ? molecular_energy - native_energy : NAN;
    double d_reg_mol = has_regional && molecular_available ? summary->sum_bie - molecular_energy : NAN;
    double d_reg_native = has_regional && native_available ? summary->sum_bie - native_energy : NAN;
    /* a caller's claim that the host solved the nonrelativistic Coulomb Hamiltonian does not hold for a state whose
     * file declares one with another one-electron operator (X2C, DKH, ZORA, ECP, ...): its energy is not comparable */
    int operator_match = r->has_native_operator && strcmp(r->native_operator, "nonrelativistic_coulomb") == 0 &&
                         (!wfn || aim_wfn_one_electron_operator_evaluated(wfn, NULL, 0) == 1);
    int native_qualified = native_available && native_state_match && state->identity_record_present &&
                          state->solved && state->converged && state->selected && operator_match;
    int full_closure = native_qualified && molecular_available && has_regional && r->has_tolerances &&
        fabs(d_mol_native) <= r->tol_molecular && fabs(d_reg_mol) <= r->tol_regional &&
        fabs(d_reg_native) <= r->tol_end_to_end && n_pass && summary->unconverged == 0 &&
        summary->has_basin_errors && summary->topology_consistent;
    int numeric_failure = (native_qualified && molecular_available && native_available && r->has_tolerances &&
                           fabs(d_mol_native) > r->tol_molecular) ||
                          (full_bie_available && has_regional && molecular_available && r->has_tolerances &&
                           fabs(d_reg_mol) > r->tol_regional) ||
                          (native_qualified && full_bie_available && has_regional && native_available && r->has_tolerances &&
                           fabs(d_reg_native) > r->tol_end_to_end);
    const char *scientific_status = full_closure ? "passed" :
                                    (numeric_failure || (isfinite(n_residual) && !n_pass)) ? "failed" : "unresolved";

    mcp_json_raw(&b, "{\"schema\":\"aim.mcp.run-receipt.v1\",\"run_status\":");
    mcp_json_quoted(&b, run_status);
    mcp_json_raw(&b, ",\"scientific_status\":");
    mcp_json_quoted(&b, scientific_status);
    mcp_json_raw(&b, ",\"reservation_id\":");
    mcp_json_quoted(&b, reservation_id);
    mcp_json_raw(&b, ",\"input\":{\"path\":");
    mcp_json_quoted(&b, r->input_path);
    mcp_json_raw(&b, ",\"file_path\":");
    mcp_json_quoted(&b, r->input_file);
    mcp_json_raw(&b, ",\"sha256\":");
    mcp_json_quoted(&b, input_sha);
    mcp_json_raw(&b, "},\"output\":{\"aimh5_path\":");
    mcp_json_quoted(&b, r->output_path);
    mcp_json_raw(&b, ",\"aimh5_sha256\":");
    mcp_json_quoted(&b, output_sha);
    mcp_json_raw(&b, ",\"receipt_path\":");
    mcp_json_quoted(&b, r->receipt_path);
    mcp_json_raw(&b, "},\"state\":{\"status\":\"selected_and_converged\",\"state_id\":");
    mcp_json_i64(&b, state->state_id);
    mcp_json_raw(&b, ",\"native_root\":");
    if (state->has_native_root) mcp_json_i64(&b, state->native_root); else mcp_json_raw(&b, "null");
    mcp_json_raw(&b, ",\"native_root_index_base\":");
    if (state->has_native_root) mcp_json_i32(&b, state->native_root_index_base); else mcp_json_raw(&b, "null");
    mcp_json_raw(&b, ",\"native_root_resolved\":");
    mcp_json_bool(&b, state->native_root_resolved);
    mcp_json_raw(&b, ",\"wfx_state\":");
    mcp_json_i32(&b, state->wfx_state);
    mcp_json_raw(&b, ",\"density_kind\":");
    mcp_json_quoted(&b, aim_wfx_density_kind_token(state->density_kind) ? aim_wfx_density_kind_token(state->density_kind)
                                                                         : "PRIMARY_ORBITALS");
    mcp_json_raw(&b, ",\"producer\":");
    if (state->producer[0]) mcp_json_quoted(&b, state->producer); else mcp_json_raw(&b, "null");
    mcp_json_raw(&b, ",\"method\":");
    if (state->method[0]) mcp_json_quoted(&b, state->method); else mcp_json_raw(&b, "null");
    mcp_json_raw(&b, ",\"symmetry\":");
    if (state->symmetry[0]) mcp_json_quoted(&b, state->symmetry); else mcp_json_raw(&b, "null");
    mcp_json_raw(&b, ",\"spin_sector\":");
    if (state->spin_sector[0]) mcp_json_quoted(&b, state->spin_sector); else mcp_json_raw(&b, "null");
    mcp_json_raw(&b, ",\"label\":");
    if (state->state_label[0]) mcp_json_quoted(&b, state->state_label); else mcp_json_raw(&b, "null");
    mcp_json_raw(&b, ",\"solved\":true,\"converged\":true,\"selected\":true,\"has_energy\":");
    mcp_json_bool(&b, state->has_energy);
    mcp_json_raw(&b, ",\"energy_hartree\":");
    mcp_json_f64(&b, state->has_energy ? state->energy_hartree : NAN);
    mcp_json_raw(&b, "},\"settings\":{\"bie\":");
    mcp_json_quoted(&b, mcp_bie_name(r->bie_mode));
    mcp_json_raw(&b, ",\"integrals\":");
    mcp_json_quoted(&b, mcp_integrals_name(r->integrals_mode));
    mcp_json_raw(&b, ",\"integrals_effective\":");
    mcp_json_i32(&b, selector->populate_integrals);
    mcp_json_raw(&b, ",\"selector_requested\":");
    mcp_json_quoted(&b, selector->requested_id);
    mcp_json_raw(&b, ",\"selector_effective\":");
    mcp_json_quoted(&b, selector->effective_id);
    mcp_json_raw(&b, ",\"scale_factor\":");
    mcp_json_f64(&b, r->scale_factor);
    mcp_json_raw(&b, ",\"force_c1_symmetry\":");
    mcp_json_bool(&b, r->force_c1);
    mcp_json_raw(&b, ",\"store_cartesian_ias\":");
    mcp_json_bool(&b, r->store_ias);
    mcp_json_raw(&b, ",\"threads\":");
    mcp_json_i32(&b, r->n_threads);
    mcp_json_raw(&b, "},\"topology\":{\"status\":");
    mcp_json_quoted(&b, summary->topology_consistent ? "consistent" : "unresolved_or_inconsistent");
    mcp_json_raw(&b, ",\"n_cps\":"); mcp_json_i32(&b, summary->n_cps);
    mcp_json_raw(&b, ",\"n_atoms\":"); mcp_json_i32(&b, summary->n_atoms);
    mcp_json_raw(&b, ",\"euler\":"); mcp_json_i32(&b, summary->topology_euler);
    mcp_json_raw(&b, ",\"status_flags\":"); mcp_json_i32(&b, summary->topology_flags);
    mcp_json_raw(&b, "},\"basin_integration\":{\"status\":");
    mcp_json_quoted(&b, !summary->has_basin_errors ? "unresolved_integration_evidence" :
                       summary->unconverged == 0 && run_rc == AIM_OK ? "converged" : "warning_or_unconverged");
    mcp_json_raw(&b, ",\"errors_recorded\":"); mcp_json_bool(&b, summary->has_basin_errors);
    mcp_json_raw(&b, ",\"unconverged_basins\":"); mcp_json_i32(&b, summary->unconverged);
    mcp_json_raw(&b, "},\"population_closure\":{\"status\":");
    mcp_json_quoted(&b, n_pass ? "passed" : "failed");
    mcp_json_raw(&b, ",\"electron_count\":"); mcp_json_f64(&b, population_electrons);
    mcp_json_raw(&b, ",\"regional_sum\":"); mcp_json_f64(&b, summary->sum_population);
    mcp_json_raw(&b, ",\"residual\":"); mcp_json_f64(&b, n_residual);
    mcp_json_raw(&b, ",\"tolerance\":"); mcp_json_f64(&b, n_tolerance);
    mcp_json_raw(&b, "},\"bie\":{\"requested\":");
    mcp_json_quoted(&b, mcp_bie_name(r->bie_mode));
    mcp_json_raw(&b, ",\"has_bie\":"); mcp_json_bool(&b, summary->has_bie);
    mcp_json_raw(&b, ",\"pair_density_status\":"); mcp_json_quoted(&b, pair_status);
    mcp_json_raw(&b, ",\"pair_density_tier\":"); mcp_json_i32(&b, xc_tier);
    mcp_json_raw(&b, ",\"pair_density_truncation_residual\":"); mcp_json_f64(&b, xc_residual);
    mcp_json_raw(&b, ",\"full_bie_status\":");
    if (r->bie_mode == AIM_H5_BIE_OFF) mcp_json_quoted(&b, "not_requested");
    else if (!summary->has_bie) mcp_json_quoted(&b, "unavailable");
    else if (!pair_full) mcp_json_quoted(&b, "unresolved_pair_density_provenance");
    else if (full_bie_available) mcp_json_quoted(&b, "computed");
    else if (!summary->has_basin_errors) mcp_json_quoted(&b, "unresolved_integration_evidence");
    else if (summary->unconverged != 0) mcp_json_quoted(&b, "unconverged_integration");
    else mcp_json_quoted(&b, "unavailable");
    mcp_json_raw(&b, ",\"regional_energy_hartree\":"); mcp_json_f64(&b, has_regional ? summary->sum_bie : NAN);
    mcp_json_raw(&b, "},\"native_reference\":{\"status\":");
    mcp_json_quoted(&b, native_available ? "available" : "unavailable");
    mcp_json_raw(&b, ",\"artifact_path\":"); mcp_json_quoted(&b, native_available ? r->input_file : "");
    mcp_json_raw(&b, ",\"artifact_sha256\":"); mcp_json_quoted(&b, native_available ? input_sha : "");
    mcp_json_raw(&b, ",\"energy_hartree\":"); mcp_json_f64(&b, native_available ? native_energy : NAN);
    mcp_json_raw(&b, ",\"source\":"); if (native_source) mcp_json_quoted(&b, native_source); else mcp_json_raw(&b, "null");
    mcp_json_raw(&b, ",\"selected_state_match\":"); mcp_json_bool(&b, native_state_match);
    mcp_json_raw(&b, ",\"operator\":");
    if (r->has_native_operator) mcp_json_quoted(&b, r->native_operator); else mcp_json_raw(&b, "null");
    mcp_json_raw(&b, ",\"operator_provenance\":");
    mcp_json_quoted(&b, r->has_native_operator ? "caller_declared" : "unavailable");
    mcp_json_raw(&b, ",\"qualification_status\":");
    mcp_json_quoted(&b, native_qualified ? "qualified" : "unresolved_provenance");
    mcp_json_raw(&b, "},\"aim_molecular\":{\"status\":");
    mcp_json_quoted(&b, molecular_available ? "computed" : "unavailable");
    mcp_json_raw(&b, ",\"energy_hartree\":"); mcp_json_f64(&b, molecular_available ? molecular_energy : NAN);
    mcp_json_raw(&b, ",\"source_artifact_path\":"); mcp_json_quoted(&b, r->input_file);
    mcp_json_raw(&b, ",\"source_artifact_sha256\":"); mcp_json_quoted(&b, input_sha);
    mcp_json_raw(&b, ",\"operator\":\"nonrelativistic_coulomb\",\"method\":\"aim_recompute_total_energy\"},\"energy_closure\":{\"status\":");
    mcp_json_quoted(&b, scientific_status);
    mcp_json_raw(&b, ",\"residuals\":{");
    mcp_energy_residual(&b, "aim_molecular_minus_native", molecular_energy, native_energy,
                        r->tol_molecular, r->has_tolerances, molecular_available && native_available,
                        native_qualified, 0);
    mcp_energy_residual(&b, "aim_regional_minus_molecular", summary->sum_bie, molecular_energy,
                        r->tol_regional, r->has_tolerances, has_regional && molecular_available,
                        full_bie_available, 1);
    mcp_energy_residual(&b, "aim_regional_minus_native", summary->sum_bie, native_energy,
                        r->tol_end_to_end, r->has_tolerances, has_regional && native_available,
                        native_qualified && full_bie_available, 1);
    mcp_json_raw(&b, "}},\"engine\":{\"version\":");
    mcp_json_quoted(&b, aim_version_string());
    mcp_json_raw(&b, "}}\n");
    (void)wfn;
    return mcp_json_finish(&b);
}

static void mcp_error_json(char *out, size_t cap, const char *stage, int32_t code)
{
    mcp_json_buf b;
    mcp_json_init(&b, out, cap);
    mcp_json_raw(&b, "{\"ok\":false,\"failure_stage\":");
    mcp_json_quoted(&b, stage ? stage : "request");
    mcp_json_raw(&b, ",\"error_code\":");
    mcp_json_i32(&b, code);
    mcp_json_raw(&b, "}");
}

static int mcp_make_stage_path(const char *final_path, const char *reservation_id,
                               const char *extension, char *out, size_t cap)
{
    size_t n = strlen(final_path);
    size_t base_ext_n = 0u;
    if (n > 6u && strcmp(final_path + n - 6u, ".aimh5") == 0) base_ext_n = 6u;
    else if (n > 5u && strcmp(final_path + n - 5u, ".json") == 0) base_ext_n = 5u;
    if (base_ext_n == 0u || n >= cap - 96u) return 0;
    int written = snprintf(out, cap, "%.*s.stage-%.16s%s", (int)(n - base_ext_n), final_path,
                          reservation_id, extension);
    return written >= 0 && (size_t)written < cap;
}

static int mcp_write_json_file(const char *path, const char *json)
{
    if (!path || !json) return 0;
    return mcp_write_exclusive(path, json, strlen(json));
}

/* Publish into an absent path atomically. On POSIX a hard link is a no-replace
 * operation when stage and target share a directory. Windows MoveFileEx is
 * called without MOVEFILE_REPLACE_EXISTING, which likewise fails if target
 * already exists. Return 1 for success with stage consumed, 2 for success with
 * a POSIX stage that could not be unlinked, and 0 when no publication occurred. */
static int mcp_publish_file(const char *stage, const char *target)
{
    if (!stage || !target) return 0;
#if defined(_WIN32)
    return MoveFileExA(stage, target, MOVEFILE_WRITE_THROUGH) ? 1 : 0;
#else
    if (link(stage, target) != 0) return 0;
    return unlink(stage) == 0 ? 1 : 2;
#endif
}

static void mcp_remove_reservation(const char *out_path, const char *receipt_path)
{
    char out_marker[MCP_PATH_CAP], receipt_marker[MCP_PATH_CAP];
    if (!mcp_reservation_markers(out_path, receipt_path, out_marker, sizeof(out_marker),
                                 receipt_marker, sizeof(receipt_marker))) return;
    (void)remove(out_marker);
    (void)remove(receipt_marker);
}

static int mcp_write_failure_receipt(const mcp_run_request *r, const char *reservation_id,
                                     const char *input_sha, const char *stage, int32_t code,
                                     char *receipt_json, size_t receipt_cap)
{
    mcp_json_buf b;
    mcp_json_init(&b, receipt_json, receipt_cap);
    mcp_json_raw(&b, "{\"schema\":\"aim.mcp.run-receipt.v1\",\"run_status\":\"failed\","
                    "\"scientific_status\":\"unresolved\",\"failure_stage\":");
    mcp_json_quoted(&b, stage);
    mcp_json_raw(&b, ",\"error_code\":"); mcp_json_i32(&b, code);
    mcp_json_raw(&b, ",\"reservation_id\":"); mcp_json_quoted(&b, reservation_id);
    mcp_json_raw(&b, ",\"input\":{\"path\":"); mcp_json_quoted(&b, r->input_path);
    mcp_json_raw(&b, ",\"file_path\":"); mcp_json_quoted(&b, r->input_file);
    mcp_json_raw(&b, ",\"sha256\":");
    if (input_sha && input_sha[0]) mcp_json_quoted(&b, input_sha); else mcp_json_raw(&b, "null");
    mcp_json_raw(&b, "},\"output\":{\"aimh5_path\":"); mcp_json_quoted(&b, r->output_path);
    mcp_json_raw(&b, ",\"aimh5_sha256\":null,\"receipt_path\":"); mcp_json_quoted(&b, r->receipt_path);
    mcp_json_raw(&b, "}}\n");
    return mcp_json_finish(&b) && mcp_write_json_file(r->receipt_path, receipt_json);
}

static int mcp_reserve_tool(const char *args, char *result, size_t result_cap, int *is_error)
{
    static const char *const allowed[] = {"out_aimh5", "receipt_json"};
    char out_path[MCP_PATH_CAP] = {0}, receipt_path[MCP_PATH_CAP] = {0};
    char id[65] = {0};
    if (!mcp_args_only(args, allowed, sizeof(allowed) / sizeof(allowed[0])) ||
        !mcp_read_string(args, "out_aimh5", out_path, sizeof(out_path), 1) ||
        !mcp_read_string(args, "receipt_json", receipt_path, sizeof(receipt_path), 1) ||
        !mcp_output_paths_valid(out_path, receipt_path) ||
        !mcp_reserve_pair(out_path, receipt_path, id)) {
        mcp_error_json(result, result_cap, "reserve", AIM_ERR_ARG);
        if (is_error) *is_error = 1;
        return 1;
    }
    mcp_json_buf b;
    mcp_json_init(&b, result, result_cap);
    mcp_json_raw(&b, "{\"ok\":true,\"reservation_id\":"); mcp_json_quoted(&b, id);
    mcp_json_raw(&b, ",\"out_aimh5\":"); mcp_json_quoted(&b, out_path);
    mcp_json_raw(&b, ",\"receipt_json\":"); mcp_json_quoted(&b, receipt_path);
    mcp_json_raw(&b, "}");
    if (!mcp_json_finish(&b)) {
        mcp_remove_reservation(out_path, receipt_path);
        mcp_error_json(result, result_cap, "reserve_response", AIM_ERR_RANGE);
        if (is_error) *is_error = 1;
        return 1;
    }
    if (is_error) *is_error = 0;
    return 1;
}

static int mcp_run_tool(const char *args, char *result, size_t result_cap, int *is_error)
{
    mcp_run_request req;
    char reservation_id[65] = {0};
    char input_sha[65] = {0};
    char stage_wfx[MCP_PATH_CAP] = {0}, stage_h5[MCP_PATH_CAP] = {0};
    char stage_receipt[MCP_PATH_CAP] = {0};
    char receipt_text[MCP_JSON_CAP] = {0};
    char refusal_reason[1024] = {0};
    mcp_json_buf response;
    int created_reservation = 0;
    int owns_stage_wfx = 0, owns_stage_h5 = 0, owns_stage_receipt = 0;
    int published_output = 0;
    int32_t fail_code = AIM_ERR_ARG;
    const char *fail_stage = "request";
    aim_wfn *wfn = NULL, *check_wfn = NULL;
    aim_ctx *ctx = NULL;
    aim_wfx_state_identity state, check_state;
    memset(&state, 0, sizeof(state));
    memset(&check_state, 0, sizeof(check_state));
    aim_h5_selector_report selector;
    memset(&selector, 0, sizeof(selector));
    mcp_run_summary summary;
    memset(&summary, 0, sizeof(summary));

    if (!mcp_parse_run_request(args, &req)) {
        mcp_error_json(result, result_cap, fail_stage, AIM_ERR_ARG);
        if (is_error) *is_error = 1;
        return 1;
    }
    if (!req.has_output_paths && !mcp_make_auto_paths(req.input_file, req.output_path, sizeof(req.output_path),
                                                       req.receipt_path, sizeof(req.receipt_path))) {
        mcp_error_json(result, result_cap, "output_paths", AIM_ERR_RANGE);
        if (is_error) *is_error = 1;
        return 1;
    }
    if (!mcp_output_paths_valid(req.output_path, req.receipt_path)) {
        mcp_error_json(result, result_cap, "output_paths", AIM_ERR_ARG);
        if (is_error) *is_error = 1;
        return 1;
    }
    if (req.has_reservation_id) {
        (void)snprintf(reservation_id, sizeof(reservation_id), "%s", req.reservation_id);
        if (!mcp_validate_reservation(req.output_path, req.receipt_path, reservation_id)) {
            mcp_error_json(result, result_cap, "reservation_validation", AIM_ERR_ARG);
            if (is_error) *is_error = 1;
            return 1;
        }
    } else {
        if (!mcp_reserve_pair(req.output_path, req.receipt_path, reservation_id)) {
            mcp_error_json(result, result_cap, "reserve_outputs", AIM_ERR_IO);
            if (is_error) *is_error = 1;
            return 1;
        }
        created_reservation = 1;
    }
    if (mcp_path_exists(req.output_path) || mcp_path_exists(req.receipt_path)) {
        mcp_error_json(result, result_cap, "reserved_target_exists", AIM_ERR_IO);
        if (is_error) *is_error = 1;
        return 1;
    }
    if (mcp_path_exists(req.input_file) && aim_sha256_file_hex(req.input_file, input_sha) == 0) {
        /* The file digest is bound to the exact molecule selector separately in input.path. */
    } else {
        fail_stage = "input_digest";
        fail_code = AIM_ERR_IO;
        goto failed;
    }
    if (!aim_has_hdf5()) {
        fail_stage = "hdf5_unavailable";
        fail_code = AIM_ERR_UNSUPPORTED;
        goto failed;
    }
    fail_stage = "state_selection";
    fail_code = AIM_ERR_UNSUPPORTED;
    wfn = aim_wfn_load_wfx_state_identity(req.input_path, &req.state_selector, &fail_code);
    if (!wfn || aim_wfn_get_wfx_state_identity(wfn, &state) != AIM_OK ||
        !state.identity_record_present || !state.selected || !state.solved || !state.converged ||
        state.state_id < 0 || state.density_kind == AIM_WFX_ZVEC_RELAXED) {
        if (wfn) { aim_wfn_destroy(wfn); wfn = NULL; }
        if (fail_code == AIM_OK) fail_code = AIM_ERR_UNSUPPORTED;
        goto failed;
    }
    if (state.density_kind != req.state_selector.density_kind) {
        fail_stage = "selected_density_kind_mismatch";
        fail_code = AIM_ERR_PARSE;
        goto failed;
    }
    if (!mcp_make_stage_path(req.output_path, reservation_id, ".aimh5", stage_h5, sizeof(stage_h5)) ||
        !mcp_make_stage_path(req.output_path, reservation_id, ".wfx", stage_wfx, sizeof(stage_wfx)) ||
        !mcp_make_stage_path(req.receipt_path, reservation_id, ".json", stage_receipt, sizeof(stage_receipt))) {
        fail_stage = "stage_paths";
        fail_code = AIM_ERR_RANGE;
        goto failed;
    }
    if (mcp_path_exists(stage_wfx) || mcp_path_exists(stage_h5) || mcp_path_exists(stage_receipt)) {
        fail_stage = "stale_stage_exists";
        fail_code = AIM_ERR_IO;
        goto failed;
    }
    fail_stage = "selected_wfx_export";
    owns_stage_wfx = 1;
    fail_code = aim_wfn_write_wfx3(wfn, stage_wfx);
    if (fail_code != AIM_OK) goto failed;
    fail_stage = "aimh5_conversion";
    owns_stage_h5 = 1;
    fail_code = aim_wfx_to_h5(stage_wfx, stage_h5);
    if (fail_code != AIM_OK) goto failed;
    (void)remove(stage_wfx);
    owns_stage_wfx = 0;
    fail_stage = "selected_state_readback";
    fail_code = AIM_ERR_PARSE;
    check_wfn = aim_wfn_load_wfx_state_identity(stage_h5, &req.state_selector, &fail_code);
    if (!check_wfn || aim_wfn_get_wfx_state_identity(check_wfn, &check_state) != AIM_OK ||
        !mcp_identity_matches(&state, &check_state)) goto failed;
    aim_wfn_destroy(check_wfn);
    check_wfn = NULL;

    fail_stage = "context_create";
    fail_code = AIM_ERR_NOMEM;
    ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, req.n_threads);
    if (!ctx) goto failed;
    aim_h5_project_options options;
    memset(&options, 0, sizeof(options));
    options.compute_bie = req.bie_mode;
    options.populate_integrals = req.integrals_mode;
    options.scale_factor = req.scale_factor;
    options.force_c1_symmetry = req.force_c1;
    options.store_cartesian_ias = req.store_ias;
    int32_t ncps = 0, nat = 0;
    fail_stage = "aim_project";
    fail_code = aim_h5_run_project_selected(ctx, stage_h5, &options, req.selector_id,
                                            &selector, &ncps, &nat);
    if (fail_code == AIM_ERR_UNSUPPORTED) {
        /* K3: a density with no isolated attractor has no basin; the stage names the refusal and the reason. */
        char refusal_code[64];
        if (aim_h5_read_project_refusal(stage_h5, refusal_code, sizeof(refusal_code),
                                        refusal_reason, sizeof(refusal_reason), NULL) == AIM_OK) {
            fail_stage = strcmp(refusal_code, "no_isolated_attractor") == 0 ? "refused_no_isolated_attractor"
                                                                              : "refused";
        }
    }
    if (fail_code != AIM_OK && fail_code != AIM_ERR_CONVERGE) goto failed;
    int32_t run_rc = fail_code;
    aim_ctx_destroy(ctx);
    ctx = NULL;
    fail_stage = "project_readback";
    if (!mcp_read_summary(stage_h5, run_rc, &summary)) {
        fail_code = AIM_ERR_IO;
        goto failed;
    }
    fail_stage = "output_state_readback";
    fail_code = AIM_ERR_PARSE;
    check_wfn = aim_wfn_load_wfx_state_identity(stage_h5, &req.state_selector, &fail_code);
    if (!check_wfn || aim_wfn_get_wfx_state_identity(check_wfn, &check_state) != AIM_OK ||
        !mcp_identity_matches(&state, &check_state)) goto failed;
    aim_wfn_destroy(check_wfn);
    check_wfn = NULL;

    double native_energy = state.energy_hartree;
    int native_available = state.has_energy && isfinite(native_energy);
    const char *native_source = native_available ? "selected_state_identity_record" : NULL;
    int native_state_match = native_available && state.identity_record_present && state.selected &&
                             state.solved && state.converged;
    aim_energy_breakdown energy;
    memset(&energy, 0, sizeof(energy));
    int molecular_available = aim_recompute_total_energy(NULL, wfn, NULL, &energy) == AIM_OK &&
                              isfinite(energy.e_total) && isfinite(energy.e_uniform_electric);
    double molecular_energy = molecular_available ? energy.e_total - energy.e_uniform_electric : NAN;
    double electrons = aim_wfn_nelec(wfn);
    if (!isfinite(electrons) || electrons < 0.0) {
        fail_stage = "electron_count";
        fail_code = AIM_ERR_PARSE;
        goto failed;
    }
    int32_t xc_tier = AIM_XC_UNAVAILABLE;
    double xc_residual = NAN;
    const char *pair_status = "unavailable";
    int pair_full = mcp_pair_density_is_full(wfn, &xc_tier, &xc_residual, &pair_status);
    int full_bie_available = pair_full && summary.has_bie && isfinite(summary.sum_bie) &&
                             summary.unconverged == 0 && summary.has_basin_errors;
    char output_sha[65] = {0};
    if (aim_sha256_file_hex(stage_h5, output_sha) != 0) {
        fail_stage = "output_digest";
        fail_code = AIM_ERR_IO;
        goto failed;
    }
    if (!mcp_build_receipt(receipt_text, sizeof(receipt_text), &req, reservation_id, input_sha, output_sha,
                           &state, &selector, &summary, wfn, run_rc, native_energy, native_available,
                           native_source, native_state_match, molecular_energy, molecular_available,
                           electrons, pair_status, pair_full, xc_tier, xc_residual, full_bie_available)) {
        fail_stage = "receipt_serialize";
        fail_code = AIM_ERR_RANGE;
        goto failed;
    }
    owns_stage_receipt = 1;
    if (!mcp_write_json_file(stage_receipt, receipt_text)) {
        fail_stage = "receipt_stage_write";
        fail_code = AIM_ERR_IO;
        goto failed;
    }
    int publish_status = mcp_publish_file(stage_h5, req.output_path);
    if (publish_status == 0) {
        fail_stage = "output_publish";
        fail_code = AIM_ERR_IO;
        goto failed;
    }
    published_output = 1;
    owns_stage_h5 = publish_status == 2;
    publish_status = mcp_publish_file(stage_receipt, req.receipt_path);
    if (publish_status == 0) {
        fail_stage = "receipt_publish";
        fail_code = AIM_ERR_IO;
        goto failed;
    }
    owns_stage_receipt = publish_status == 2;
    if (owns_stage_h5) (void)remove(stage_h5);
    if (owns_stage_receipt) (void)remove(stage_receipt);
    owns_stage_h5 = 0;
    owns_stage_receipt = 0;
    mcp_remove_reservation(req.output_path, req.receipt_path);
    if (wfn) { aim_wfn_destroy(wfn); wfn = NULL; }
    mcp_json_init(&response, result, result_cap);
    mcp_json_raw(&response, "{\"ok\":true,\"run_status\":");
    mcp_json_quoted(&response, run_rc == AIM_ERR_CONVERGE || summary.unconverged ? "completed_with_warning" : "completed");
    mcp_json_raw(&response, ",\"scientific_status\":");
    const char *scientific = strstr(receipt_text, "\"scientific_status\":\"passed\"") ? "passed" :
                             strstr(receipt_text, "\"scientific_status\":\"failed\"") ? "failed" : "unresolved";
    mcp_json_quoted(&response, scientific);
    mcp_json_raw(&response, ",\"reservation_id\":"); mcp_json_quoted(&response, reservation_id);
    mcp_json_raw(&response, ",\"out_aimh5\":"); mcp_json_quoted(&response, req.output_path);
    mcp_json_raw(&response, ",\"receipt_json\":"); mcp_json_quoted(&response, req.receipt_path);
    char receipt_sha[65] = {0};
    if (aim_sha256_file_hex(req.receipt_path, receipt_sha) == 0) {
        mcp_json_raw(&response, ",\"receipt_sha256\":"); mcp_json_quoted(&response, receipt_sha);
    }
    mcp_json_raw(&response, "}");
    if (!mcp_json_finish(&response)) {
        mcp_error_json(result, result_cap, "response_serialize", AIM_ERR_RANGE);
        if (is_error) *is_error = 1;
        return 1;
    }
    if (is_error) *is_error = 0;
    return 1;

failed:
    if (ctx) aim_ctx_destroy(ctx);
    if (check_wfn) aim_wfn_destroy(check_wfn);
    if (wfn) aim_wfn_destroy(wfn);
    if (owns_stage_wfx && stage_wfx[0]) (void)remove(stage_wfx);
    if (owns_stage_h5 && stage_h5[0]) (void)remove(stage_h5);
    if (owns_stage_receipt && stage_receipt[0]) (void)remove(stage_receipt);
    int receipt_written = mcp_write_failure_receipt(&req, reservation_id, input_sha,
                                                   fail_stage, fail_code, receipt_text, sizeof(receipt_text));
    if (receipt_written) mcp_remove_reservation(req.output_path, req.receipt_path);
    else if (created_reservation && !published_output) mcp_remove_reservation(req.output_path, req.receipt_path);
    mcp_json_init(&response, result, result_cap);
    mcp_json_raw(&response, "{\"ok\":false,\"failure_stage\":"); mcp_json_quoted(&response, fail_stage);
    mcp_json_raw(&response, ",\"error_code\":"); mcp_json_i32(&response, fail_code);
    if (refusal_reason[0]) {
        mcp_json_raw(&response, ",\"refusal_reason\":"); mcp_json_quoted(&response, refusal_reason);
    }
    mcp_json_raw(&response, ",\"receipt_written\":"); mcp_json_bool(&response, receipt_written);
    mcp_json_raw(&response, ",\"receipt_path\":"); mcp_json_quoted(&response, receipt_written ? req.receipt_path : "");
    mcp_json_raw(&response, "}");
    if (!mcp_json_finish(&response)) mcp_error_json(result, result_cap, fail_stage, fail_code);
    if (is_error) *is_error = 1;
    return 1;
}

int aim_cli_mcp_host_tool(const char *name, const char *args,
                          char *result_json, size_t result_cap,
                          int *is_error)
{
    if (is_error) *is_error = 0;
    if (!name || !args || !result_json || result_cap == 0u) return 0;
    if (strcmp(name, "aim_reserve") == 0)
        return mcp_reserve_tool(args, result_json, result_cap, is_error);
    if (strcmp(name, "aim_run") == 0)
        return mcp_run_tool(args, result_json, result_cap, is_error);
    return 0;
}
