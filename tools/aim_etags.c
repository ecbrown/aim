/*
 * aim_etags.c — MIT-Licensed Pure ISO C17 Emacs TAGS Generator (Zero GPL Dependency)
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_tool_files.h"

#include <ctype.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#  ifndef WIN32_LEAN_AND_MEAN
#    define WIN32_LEAN_AND_MEAN
#  endif
#  include <windows.h>
#endif

typedef struct tag_entry {
    char *line_prefix;
    char *symbol;
    long  line_no;
    long  byte_off;
} tag_entry;

typedef struct tag_vec {
    tag_entry *items;
    size_t     len;
    size_t     cap;
    int        failed;
} tag_vec;

static void tag_push(tag_vec *v, const char *prefix, size_t plen, const char *sym, size_t slen, long lno, long off)
{
    if (v->failed) return;
    if (v->len == v->cap) {
        if (v->cap > SIZE_MAX / sizeof(*v->items) / 2u) { v->failed = 1; return; }
        size_t nc = v->cap ? v->cap * 2u : 32u;
        tag_entry *ni = (tag_entry *)realloc(v->items, nc * sizeof(*ni));
        if (!ni) { v->failed = 1; return; }
        v->items = ni;
        v->cap = nc;
    }
    char *lp = (char *)malloc(plen + 1u);
    char *sp = (char *)malloc(slen + 1u);
    if (!lp || !sp) { free(lp); free(sp); v->failed = 1; return; }
    memcpy(lp, prefix, plen); lp[plen] = '\0';
    memcpy(sp, sym, slen);    sp[slen] = '\0';
    v->items[v->len].line_prefix = lp;
    v->items[v->len].symbol = sp;
    v->items[v->len].line_no = lno;
    v->items[v->len].byte_off = off;
    ++v->len;
}

static void tag_free(tag_vec *v)
{
    for (size_t i = 0; i < v->len; ++i) {
        free(v->items[i].line_prefix);
        free(v->items[i].symbol);
    }
    free(v->items);
    v->items = NULL;
    v->len = v->cap = 0;
}

static int is_ident_char(unsigned char c)
{
    return isalnum(c) || c == '_';
}

/* Blank comments and quoted literals without changing physical byte offsets. */
static void mask_non_code(char *s)
{
    int block = 0, line_comment = 0;
    char quote = 0;
    for (size_t i = 0; s[i]; ++i) {
        if (s[i] == '\n') {
            if (i == 0 || s[i-1] != '\\') line_comment = 0;
            continue;
        }
        if (block) {
            if (s[i] == '*' && s[i+1] == '/') { s[i++] = ' '; block = 0; }
        } else if (line_comment) {
            if (s[i] == '\\' && s[i+1] == '\n') { ++i; continue; }
        } else if (quote) {
            if (s[i] == '\\' && s[i+1]) {
                s[i++] = ' ';
                if (s[i] == '\n') continue;
            } else if (s[i] == quote) quote = 0;
        } else if (s[i] == '/' && s[i+1] == '*') {
            block = 1;
            s[i++] = ' ';
        } else if (s[i] == '/' && s[i+1] == '/') {
            line_comment = 1;
            s[i++] = ' ';
        } else if (s[i] == '"' || s[i] == '\'') quote = s[i];
        else continue;
        s[i] = ' ';
    }
}

static const char *skip_space(const char *p)
{
    while (isspace((unsigned char)*p)) ++p;
    return p;
}

static const char *identifier_end(const char *s)
{
    if (!isalpha((unsigned char)*s) && *s != '_') return s;
    const char *end = s + 1;
    while (is_ident_char((unsigned char)*end)) ++end;
    return end;
}

static int word_is(const char *s, const char *end, const char *keyword)
{
    size_t len = (size_t)(end-s);
    return strlen(keyword) == len && memcmp(s, keyword, len) == 0;
}

static void index_line(tag_vec *tv, const char *raw, const char *line, long lno, long offset)
{
    const char *p = skip_space(line);
    const char *start = NULL, *end = NULL;
    if (*p == '#') {
        p = skip_space(p+1);
        end = identifier_end(p);
        if (!word_is(p, end, "define")) return;
        start = skip_space(end);
        end = identifier_end(start);
    } else if (*p) {
        const char *first_end = identifier_end(p);
        int type_alias = word_is(p, first_end, "typedef");
        if (type_alias) {
            p = skip_space(first_end);
            first_end = identifier_end(p);
        }
        const char *lp = strchr(p, '(');
        const char *brace = strchr(p, '{');
        int function = lp && (!brace || lp < brace) && !type_alias;
        if (!function && (word_is(p, first_end, "struct") || word_is(p, first_end, "enum") ||
                          word_is(p, first_end, "union"))) {
            start = skip_space(first_end);
            end = identifier_end(start);
            if (type_alias && end > start) {
                const char *alias = skip_space(end);
                const char *ae = identifier_end(alias);
                if (ae > alias && *skip_space(ae) == ';' &&
                    ((ae-alias) != (end-start) || memcmp(start, alias, (size_t)(end-start)) != 0))
                    tag_push(tv, raw, (size_t)(ae-line), alias, (size_t)(ae-alias), lno, offset);
            }
        } else if (type_alias) {
            if (lp) {
                start = skip_space(lp+1);
                if (*start != '*') return;
                start = skip_space(start+1);
                end = identifier_end(start);
            } else {
                end = strchr(p, ';');
                if (!end) return;
                while (end > p && isspace((unsigned char)end[-1])) --end;
                start = end;
                while (start > p && is_ident_char((unsigned char)start[-1])) --start;
            }
        } else if (*p == '}') {
            /* An anonymous struct/union/enum's typedef name follows its body. */
            start = skip_space(p+1);
            end = identifier_end(start);
            if (*skip_space(end) != ';') return;
        } else {
            if (!lp || first_end == p || memchr(p, '=', (size_t)(lp-p))) return;
            end = lp;
            while (end > p && isspace((unsigned char)end[-1])) --end;
            start = end;
            while (start > p && is_ident_char((unsigned char)start[-1])) --start;

        }
    }
    if (start && end > start)
        tag_push(tv, raw, (size_t)(end-line), start, (size_t)(end-start), lno, offset);
}

/* PWD is optional and can be stale when the caller changes working directory.
 * In that case do not publish a table pointing Emacs at an unrelated file. */
static int same_contents(const char *path, const char *data, size_t size)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    char chunk[8192];
    size_t pos = 0;
    while (pos < size) {
        size_t n = size-pos < sizeof(chunk) ? size-pos : sizeof(chunk);
        if (fread(chunk, 1, n, fp) != n || memcmp(chunk, data+pos, n) != 0) break;
        pos += n;
    }
    int ok = pos == size && fgetc(fp) == EOF && !ferror(fp);
    fclose(fp);
    return ok;
}

static int extract_file_tags(const char *full_path, const char *rel_path, int verify_path,
                             FILE *out_fp, size_t *n_files, size_t *n_tags)
{
    FILE *fp = fopen(full_path, "rb");
    if (!fp) return 0;
    if (fseek(fp, 0, SEEK_END) != 0) { fclose(fp); return 0; }
    long sz = ftell(fp);
    if (sz < 0 || (uintmax_t)sz >= SIZE_MAX || fseek(fp, 0, SEEK_SET) != 0) { fclose(fp); return 0; }
    char *buf = (char *)malloc((size_t)sz + 1u);
    if (!buf) { fclose(fp); return 0; }
    size_t nr = fread(buf, 1u, (size_t)sz, fp);
    fclose(fp);
    if (nr != (size_t)sz) { free(buf); return 0; }
    buf[nr] = '\0';

    if (memchr(buf, '\0', nr) || (verify_path && !same_contents(rel_path, buf, nr))) {
        free(buf);
        return 0;
    }
    char *code = (char *)malloc(nr + 1u);
    if (!code) { free(buf); return 0; }
    memcpy(code, buf, nr + 1u);
    mask_non_code(code);
    tag_vec tv = {0};
    long lno = 1;
    size_t pos = 0;
    int continuation = 0;
    size_t depth = 0, parens = 0;
    while (pos < nr) {
        size_t start = pos;
        while (pos < nr && buf[pos] != '\n') ++pos;
        code[pos] = '\0';
        const char *line = code + start;
        const char *first = skip_space(line);
        int directive = continuation || *first == '#';
        if (!continuation && (directive || (parens == 0 && (depth == 0 || (depth == 1 && *first == '}')))))
            index_line(&tv, buf + start, line, lno, (long)start);
        /* extern "C" wrappers in public headers leave declarations at file scope. */
        const char *after = identifier_end(first);
        int linkage = word_is(first, after, "extern") && *skip_space(after) == '{';
        if (!directive && !linkage) {
            for (const char *q = first; *q; ++q) {
                if (*q == '{') ++depth;
                else if (*q == '}' && depth) --depth;
                else if (*q == '(') ++parens;
                else if (*q == ')' && parens) --parens;
            }
        }
        continuation = directive && pos > start && buf[pos-1] == '\\';
        if (pos < nr) ++pos;
        if (pos < nr) ++lno;
    }
    free(code);
    free(buf);

    if (tv.failed) {
        tag_free(&tv);
        return 0;
    }

    if (tv.len > 0) {
        /* Compute exact section length */
        size_t sec_bytes = 0;
        for (size_t i = 0; i < tv.len; ++i) {
            const tag_entry *t = &tv.items[i];
            int tail = snprintf(NULL, 0, "\x01%ld,%ld\n", t->line_no, t->byte_off);
            size_t prefix = strlen(t->line_prefix), symbol = strlen(t->symbol);
            if (tail < 0 || prefix >= SIZE_MAX - symbol ||
                prefix + symbol + 1 > SIZE_MAX - (size_t)tail ||
                sec_bytes > SIZE_MAX - (prefix + symbol + 1 + (size_t)tail)) {
                tag_free(&tv);
                return 0;
            }
            sec_bytes += prefix + symbol + 1 + (size_t)tail;
        }
        fprintf(out_fp, "\x0c\n%s,%zu\n", rel_path, sec_bytes);
        for (size_t i = 0; i < tv.len; ++i) {
            fprintf(out_fp, "%s\x7f%s\x01%ld,%ld\n",
                    tv.items[i].line_prefix, tv.items[i].symbol,
                    tv.items[i].line_no, tv.items[i].byte_off);
        }
        ++(*n_files);
        *n_tags += tv.len;
    }
    tag_free(&tv);
    return !ferror(out_fp);
}

static int separator(char c)
{
#ifdef _WIN32
    return c == '/' || c == '\\';
#else
    return c == '/';
#endif
}

static int absolute_path(const char *p)
{
#ifdef _WIN32
    if (isalpha((unsigned char)*p) && p[1] == ':' && separator(p[2])) return 1;
#endif
    return separator(*p);
}

/* TAGS resolves its section paths relative to the table, not the caller. */
static int table_root(char *prefix, size_t capacity, const char *root, const char *output)
{
    const char *last = NULL;
    for (const char *p = output; *p; ++p) if (separator(*p)) last = p;
    size_t dir = last ? (size_t)(last - output) : 0;
    size_t nroot = strlen(root);
    while (nroot > 1 && separator(root[nroot-1])) --nroot;
    if ((last && nroot == dir && memcmp(root, output, dir) == 0) ||
        (!last && strcmp(root, ".") == 0)) {
        *prefix = '\0';
        return 1;
    }

    size_t used = 0;
    if (!absolute_path(root) && last) {
        /* Walk back to the invocation directory when the output is beneath it.
         * For unrelated absolute/parent paths use the shell's absolute PWD. */
        int from_pwd = absolute_path(output);
        const char *p = output;
        while (!from_pwd && p < last) {
            const char *q = p;
            while (q < last && !separator(*q)) ++q;
            size_t n = (size_t)(q-p);
            if (n == 2 && p[0] == '.' && p[1] == '.') from_pwd = 1;
            else if (n && !(n == 1 && *p == '.')) {
                if (capacity - used <= 3) return 0;
                memcpy(prefix+used, "../", 3);
                used += 3;
            }
            p = q + 1;
        }
        if (from_pwd) {
            const char *cwd = getenv("PWD");
            if (!cwd || !absolute_path(cwd)) return 0;
            int n = snprintf(prefix, capacity, "%s/", cwd);
            if (n < 0 || (size_t)n >= capacity) return 0;
            used = (size_t)n;
        }
    }
    int n = snprintf(prefix+used, capacity-used, "%s/", root);
    return n >= 0 && (size_t)n < capacity-used;
}

static int replace_tags(const char *stage, const char *output)
{
#ifdef _WIN32
    if (MoveFileExA(stage, output, MOVEFILE_REPLACE_EXISTING)) return 1;
    fprintf(stderr, "Cannot replace %s (Windows error %lu)\n", output,
            (unsigned long)GetLastError());
    return 0;
#else
    if (rename(stage, output) == 0) return 1;
    perror(output);
    return 0;
#endif
}

int main(int argc, char **argv)
{
    const char *root = (argc >= 2) ? argv[1] : ".";
    const char *out_path = (argc >= 3) ? argv[2] : "TAGS";
    char prefix[4096], tmp_path[4096];
    if (!table_root(prefix, sizeof(prefix), root, out_path)) {
        fprintf(stderr, "Cannot resolve TAGS paths; specify an absolute source directory.\n");
        return 1;
    }
    FILE *fp = NULL;
    for (int attempt = 0; attempt < 100 && !fp; ++attempt) {
        int n = snprintf(tmp_path, sizeof(tmp_path), "%s.%d.tmp", out_path, attempt);
        if (n < 0 || (size_t)n >= sizeof(tmp_path)) return 1;
        fp = fopen(tmp_path, "wbx");
    }
    if (!fp) {
        fprintf(stderr, "ERROR: cannot write %s\n", out_path);
        return 1;
    }
    size_t nf = 0, nt = 0;
    int ok = 1;
    for (size_t i = 0; ok && i < sizeof(aim_tool_files) / sizeof(aim_tool_files[0]); ++i) {
        char path[4096], section[4096];
        int n = snprintf(path, sizeof(path), "%s/%s", root, aim_tool_files[i]);
        int m = snprintf(section, sizeof(section), "%s%s", prefix, aim_tool_files[i]);
        ok = n >= 0 && (size_t)n < sizeof(path) && m >= 0 && (size_t)m < sizeof(section) &&
             extract_file_tags(path, section, !absolute_path(root) && absolute_path(section), fp, &nf, &nt);
        if (!ok) fprintf(stderr, "Could not index %s (source root: %s)\n", aim_tool_files[i], root);
    }
    if (fclose(fp) != 0) ok = 0;
    if (!nt) {
        fprintf(stderr, "FAIL: aim_etags produced 0 tags.\n");
        ok = 0;
    }
    if (!ok || !replace_tags(tmp_path, out_path)) {
        remove(tmp_path);
        return 1;
    }
    printf("PASS: aim_etags wrote %zu symbols across %zu files -> %s\n", nt, nf, out_path);
    return 0;
}
