/*
 * aim_lint.c — MIT-Licensed Pure ISO C17 Repository Linter & Static Policy Gate
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_tool_files.h"

#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int ci_contains_word(const char *buf, size_t len, const char *word)
{
    size_t wn = strlen(word);
    if (len < wn) return 0;
    for (size_t i = 0; i <= len - wn; ++i) {
        size_t j = 0;
        while (j < wn && tolower((unsigned char)buf[i + j]) == tolower((unsigned char)word[j])) ++j;
        if (j == wn) return 1;
    }
    return 0;
}

/* C removes backslash-newline pairs before recognizing comments and literals. */
static void strip_comments(char *buf)
{
    char *w = buf;
    for (const char *r = buf; *r; ++r) {
        if (r[0] == '\\' && r[1] == '\n') ++r;
        else *w++ = *r;
    }
    *w = '\0';

    char quote = 0;
    for (char *p = buf; *p; ++p) {
        if (quote) {
            if (*p == '\\' && p[1]) ++p;
            else if (*p == quote) quote = 0;
        } else if (*p == '"' || *p == '\'') {
            quote = *p;
        } else if (p[0] == '/' && p[1] == '/') {
            while (*p && *p != '\n') *p++ = ' ';
            if (!*p) break;
        } else if (p[0] == '/' && p[1] == '*') {
            *p++ = ' ';
            *p++ = ' ';
            while (*p && !(p[0] == '*' && p[1] == '/')) {
                if (*p != '\n') *p = ' ';
                ++p;
            }
            if (!*p) break;
            *p++ = ' ';
            *p = ' ';
        }
    }
}

static const char *skip_horizontal(const char *p)
{
    while (*p && *p != '\n' && isspace((unsigned char)*p)) ++p;
    return p;
}

/* Match only include directives. Text and comments may discuss these APIs. */
static int includes(const char *p, const char *header)
{
    p = skip_horizontal(p);
    if (*p++ != '#') return 0;
    p = skip_horizontal(p);
    if (strncmp(p, "include", 7) != 0) return 0;
    p = skip_horizontal(p + 7);
    if (*p != '<' && *p != '"') return 0;
    char close = (*p++ == '<') ? '>' : '"';
    size_t n = strlen(header);
    return strncmp(p, header, n) == 0 && p[n] == close;
}

static int lint_file(const char *path, const char *rel, int strict_runtime, size_t *files_checked)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) { perror(path); return 1; }
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return 1; }
    long sz = ftell(fp);
    if (sz < 0 || (uintmax_t)sz >= SIZE_MAX || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return 1; }
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf) { fclose(fp); return 1; }
    size_t nr = fread(buf, 1u, (size_t)sz, fp);
    fclose(fp);
    if (nr != (size_t)sz) { free(buf); return 1; }
    buf[nr] = '\0';
    ++(*files_checked);

    int errs = 0;
    if (memchr(buf, '\r', nr) != NULL) {
        fprintf(stderr, "LINT CR_BYTE: %s contains CRLF carriage return\n", path);
        ++errs;
    }
    if (memchr(buf, '\0', nr)) {
        fprintf(stderr, "LINT NUL_BYTE: %s contains a NUL byte\n", path);
        free(buf);
        return errs + 1;
    }
    if (!strstr(buf, "Copyright (C) 2026 Eric Brown")) {
        fprintf(stderr, "LINT COPYRIGHT: %s missing copyright notice\n", path);
        ++errs;
    }
    if (strict_runtime) {
        strip_comments(buf);
        int portability = 0, complex_type = 0, threads = 0, tmp_path = 0;
        for (char *line = buf; *line; ) {
            portability |= includes(line, "strings.h");
            complex_type |= includes(line, "complex.h");
            threads |= includes(line, "threads.h");
            char *end = strchr(line, '\n');
            if (!end) break;
            line = end + 1;
        }
        /* Names are constrained in both API identifiers and runtime aliases. */
        if (strcmp(rel, "src/aim_legacy.c") != 0 && strcmp(rel, "include/aim/legacy.h") != 0 &&
            strcmp(rel, "src/aim_selector.c") != 0 && ci_contains_word(buf, strlen(buf), "qtaim")) {
            fprintf(stderr, "LINT NAMING: %s contains legacy identifier\n", path);
            ++errs;
        }
        for (const char *p = buf; *p;) {
            if (*p == '"' || *p == '\'') {
                char quote = *p++;
                if (quote == '"' && strncmp(p, "/tmp/", 5) == 0) tmp_path = 1;
                while (*p && *p != quote) {
                    if (*p == '\\' && p[1]) ++p;
                    ++p;
                }
                if (*p) ++p;
            } else if (isalnum((unsigned char)*p) || *p == '_') {
                const char *start = p++;
                while (isalnum((unsigned char)*p) || *p == '_') ++p;
                size_t n = (size_t)(p - start);
                if ((n == 11 && memcmp(start, "strncasecmp", n) == 0) ||
                    (n == 10 && memcmp(start, "strcasecmp", n) == 0)) portability = 1;
                if (n == 8 && memcmp(start, "_Complex", n) == 0) complex_type = 1;
            } else ++p;
        }
        if (portability) {
            fprintf(stderr, "LINT PORTABILITY: %s uses non-ISO strings.h functions\n", path);
            ++errs;
        }
        if (complex_type) {
            fprintf(stderr, "LINT COMPLEX: %s uses _Complex or complex.h\n", path);
            ++errs;
        }
        if (threads) {
            fprintf(stderr, "LINT THREADS: %s uses threads.h\n", path);
            ++errs;
        }
        if (tmp_path) {
            fprintf(stderr, "LINT TMP_PATH: %s hardcodes /tmp/ in library/runtime code\n", path);
            ++errs;
        }
    }
    free(buf);
    return errs;
}

int main(int argc, char **argv)
{
    const char *root = (argc >= 2) ? argv[1] : ".";
    size_t errs = 0, checked = 0;
    for (size_t i = 0; i < sizeof(aim_tool_files) / sizeof(aim_tool_files[0]); ++i) {
        const char *rel = aim_tool_files[i];
        int strict = strncmp(rel, "src/", 4) == 0 || strncmp(rel, "include/", 8) == 0;
        char path[4096];
        int n = snprintf(path, sizeof(path), "%s/%s", root, rel);
        if (n < 0 || (size_t)n >= sizeof(path)) return 1;
        errs += (size_t)lint_file(path, rel, strict, &checked);
    }
    if (errs != 0) {
        fprintf(stderr, "FAIL: aim_lint reported %zu violations across %zu C/H files.\n", errs, checked);
        return 1;
    }
    printf("PASS: aim_lint checked %zu C/H files with 0 violations.\n", checked);
    return 0;
}
