/* ISO C17 JSON syntax and direct object member lookup.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_JSON_INTERNAL_H
#define AIM_JSON_INTERNAL_H

#include <ctype.h>
#include <stddef.h>
#include <string.h>

static inline const char *aim_json_ws(const char *p)
{
    while (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r') ++p;
    return p;
}

/* Decode one JSON string character into UTF-8. Raw UTF-8 and escaped
 * surrogate pairs must both identify Unicode scalar values. */
static inline int aim_json_hex_quad(const char **cursor, unsigned *value)
{
    unsigned v = 0;
    const char *p = *cursor;
    for (int i = 0; i < 4; ++i) {
        unsigned c = (unsigned char)*p++;
        if (c >= '0' && c <= '9') c -= '0';
        else if (c >= 'a' && c <= 'f') c -= 'a' - 10;
        else if (c >= 'A' && c <= 'F') c -= 'A' - 10;
        else return 0;
        v = (v << 4) | c;
    }
    *value = v;
    *cursor = p;
    return 1;
}

static inline size_t aim_json_string_char(const char **cursor, char bytes[4])
{
    const char *p = *cursor;
    unsigned c = (unsigned char)*p++;
    if (c < 0x20u || c == '"') return 0;
    if (c == '\\') {
        switch (*p++) {
        case '"': c = '"'; break;
        case '/': c = '/'; break;
        case '\\': c = '\\'; break;
        case 'b': c = '\b'; break;
        case 'f': c = '\f'; break;
        case 'n': c = '\n'; break;
        case 'r': c = '\r'; break;
        case 't': c = '\t'; break;
        case 'u':
            if (!aim_json_hex_quad(&p, &c)) return 0;
            if (c >= 0xd800u && c <= 0xdbffu) {
                unsigned low;
                if (*p++ != '\\' || *p++ != 'u' || !aim_json_hex_quad(&p, &low) ||
                    low < 0xdc00u || low > 0xdfffu) return 0;
                c = 0x10000u + ((c - 0xd800u) << 10) + low - 0xdc00u;
            } else if (c >= 0xdc00u && c <= 0xdfffu) return 0;
            break;
        default: return 0;
        }
    } else if (c >= 0x80u) {
        unsigned extra, min;
        if (c >= 0xc2u && c < 0xe0u) { c &= 31u; extra = 1; min = 0x80u; }
        else if (c >= 0xe0u && c < 0xf0u) { c &= 15u; extra = 2; min = 0x800u; }
        else if (c >= 0xf0u && c <= 0xf4u) { c &= 7u; extra = 3; min = 0x10000u; }
        else return 0;
        for (unsigned i = 0; i < extra; ++i) {
            unsigned b = (unsigned char)*p++;
            if ((b & 0xc0u) != 0x80u) return 0;
            c = (c << 6) | (b & 0x3fu);
        }
        if (c < min || c > 0x10ffffu || (c >= 0xd800u && c <= 0xdfffu)) return 0;
    }
    *cursor = p;
    size_t n = c < 0x80u ? 1u : c < 0x800u ? 2u : c < 0x10000u ? 3u : 4u;
    static const unsigned prefix[] = {0, 0, 0xc0, 0xe0, 0xf0};
    for (size_t i = n - 1; i > 0; --i) {
        bytes[i] = (char)(0x80u | (c & 0x3fu));
        c >>= 6;
    }
    bytes[0] = (char)(prefix[n] | c);
    return n;
}

static inline const char *aim_json_string_end(const char *p)
{
    if (!p || *p++ != '"') return NULL;
    while (*p != '"') {
        char bytes[4];
        if (!aim_json_string_char(&p, bytes)) return NULL;
    }
    return p + 1;
}

#ifdef AIM_JSON_DECODE_STRING
static inline int aim_json_decode_string(const char *p, char *out, size_t cap)
{
    if (!p || *p++ != '"' || !out || !cap) return 0;
    while (*p != '"') {
        char bytes[4];
        size_t n = aim_json_string_char(&p, bytes);
        if (!n || n >= cap || bytes[0] == '\0') return 0;
        memcpy(out, bytes, n);
        out += n;
        cap -= n;
    }
    *out = '\0';
    return 1;
}

#endif

static inline int aim_json_string_equal(const char *p, const char *s)
{
    if (!p || *p++ != '"') return 0;
    while (*p != '"') {
        char bytes[4];
        size_t n = aim_json_string_char(&p, bytes);
        if (!n) return 0;
        for (size_t i = 0; i < n; ++i)
            if (!*s || *s++ != bytes[i]) return 0;
    }
    return *s == '\0';
}

static inline const char *aim_json_number_end(const char *p)
{
    if (*p == '-') ++p;
    if (*p == '0') ++p;
    else {
        if (*p < '1' || *p > '9') return NULL;
        do { ++p; } while (*p >= '0' && *p <= '9');
    }
    if (*p == '.') {
        ++p;
        if (*p < '0' || *p > '9') return NULL;
        do { ++p; } while (*p >= '0' && *p <= '9');
    }
    if (*p == 'e' || *p == 'E') {
        ++p;
        if (*p == '+' || *p == '-') ++p;
        if (*p < '0' || *p > '9') return NULL;
        do { ++p; } while (*p >= '0' && *p <= '9');
    }
    return p;
}

static inline const char *aim_json_value_end(const char *p, unsigned depth)
{
    if (depth > 64) return NULL;
    p = aim_json_ws(p);
    if (*p == '"') return aim_json_string_end(p);
    if (*p != '{' && *p != '[') {
        if (strncmp(p, "null", 4) == 0 || strncmp(p, "true", 4) == 0) return p + 4;
        if (strncmp(p, "false", 5) == 0) return p + 5;
        return aim_json_number_end(p);
    }
    char close = (*p++ == '{') ? '}' : ']';
    p = aim_json_ws(p);
    if (*p == close) return p + 1;
    for (;;) {
        if (close == '}') {
            p = aim_json_string_end(p);
            if (!p) return NULL;
            p = aim_json_ws(p);
            if (*p++ != ':') return NULL;
        }
        p = aim_json_value_end(p, depth + 1);
        if (!p) return NULL;
        p = aim_json_ws(p);
        if (*p == close) return p + 1;
        if (*p++ != ',') return NULL;
        p = aim_json_ws(p);
    }
}

static inline const char *aim_json_find_key_in_section(const char *start, const char *end, const char *key)
{
    if (!start || !end) return NULL;
    const char *p = aim_json_ws(start);
    if (*p++ != '{') return NULL;
    while (p < end) {
        p = aim_json_ws(p);
        const char *q = aim_json_string_end(p);
        if (!q || q > end) return NULL;
        int match = aim_json_string_equal(p, key);
        p = aim_json_ws(q);
        if (*p++ != ':') return NULL;
        p = aim_json_ws(p);
        if (match) return p;
        p = aim_json_value_end(p, 1);
        if (!p || p >= end) return NULL;
        p = aim_json_ws(p);
        if (*p++ != ',') return NULL;
    }
    return NULL;
}

#endif
