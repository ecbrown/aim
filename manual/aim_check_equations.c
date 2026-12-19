/*
 * aim_check_equations.c — Verify shared AsciiDoc TeX equations and HTML5 MathML rendering (pure ISO C17)
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct eq_entry {
    char *expr;
    int   count;
} eq_entry;

typedef struct eq_multiset {
    eq_entry *items;
    size_t    len;
    size_t    cap;
    int       total;
} eq_multiset;

static char *read_entire_file(const char *path, size_t *len_out)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        return NULL;
    }
    long sz = ftell(fp);
    if (sz < 0) {
        fclose(fp);
        return NULL;
    }
    if (fseek(fp, 0, SEEK_SET) != 0) {
        fclose(fp);
        return NULL;
    }
    char *buf = (char *)malloc((size_t)sz + 1);
    if (!buf) {
        fclose(fp);
        return NULL;
    }
    size_t nr = fread(buf, 1, (size_t)sz, fp);
    fclose(fp);
    buf[nr] = '\0';
    if (len_out) *len_out = nr;
    return buf;
}

static char *normalize_ws(const char *s, size_t n)
{
    char *out = (char *)malloc(n + 1);
    if (!out) return NULL;
    size_t j = 0;
    int in_ws = 1;
    for (size_t i = 0; i < n; ++i) {
        unsigned char c = (unsigned char)s[i];
        if (isspace(c)) {
            if (!in_ws) {
                out[j++] = ' ';
                in_ws = 1;
            }
        } else {
            out[j++] = (char)c;
            in_ws = 0;
        }
    }
    while (j > 0 && out[j - 1] == ' ') --j;
    out[j] = '\0';
    return out;
}

static int eq_add(eq_multiset *ms, const char *raw, size_t raw_len, int delta)
{
    char *norm = normalize_ws(raw, raw_len);
    if (!norm) return -1;
    for (size_t i = 0; i < ms->len; ++i) {
        if (strcmp(ms->items[i].expr, norm) == 0) {
            ms->items[i].count += delta;
            ms->total += delta;
            free(norm);
            return 0;
        }
    }
    if (ms->len == ms->cap) {
        size_t ncap = ms->cap ? ms->cap * 2 : 64;
        eq_entry *ni = (eq_entry *)realloc(ms->items, ncap * sizeof(*ni));
        if (!ni) {
            free(norm);
            return -1;
        }
        ms->items = ni;
        ms->cap = ncap;
    }
    ms->items[ms->len].expr = norm;
    ms->items[ms->len].count = delta;
    ++ms->len;
    ms->total += delta;
    return 0;
}

static void eq_free(eq_multiset *ms)
{
    for (size_t i = 0; i < ms->len; ++i) free(ms->items[i].expr);
    free(ms->items);
    memset(ms, 0, sizeof(*ms));
}

static int collect_adoc_equations(const char *path, eq_multiset *ms)
{
    size_t len = 0;
    char *txt = read_entire_file(path, &len);
    if (!txt) {
        fprintf(stderr, "ERROR: cannot read %s\n", path);
        return -1;
    }

    /* Scan line-by-line for [stem]\n++++ ... ++++ display blocks and inline latexmath:[...] */
    size_t pos = 0;
    int pending_stem = 0;
    while (pos < len) {
        size_t line_start = pos;
        while (pos < len && txt[pos] != '\n') ++pos;
        size_t line_end = pos;
        if (pos < len && txt[pos] == '\n') ++pos;

        size_t trim_end = line_end;
        while (trim_end > line_start && (txt[trim_end - 1] == ' ' || txt[trim_end - 1] == '\t' || txt[trim_end - 1] == '\r')) {
            --trim_end;
        }
        size_t line_len = trim_end - line_start;

        if (pending_stem && line_len == 4 && memcmp(txt + line_start, "++++", 4) == 0) {
            pending_stem = 0;
            size_t body_start = pos;
            size_t close_start = body_start;
            int found = 0;
            while (close_start < len) {
                size_t ls = close_start;
                while (close_start < len && txt[close_start] != '\n') ++close_start;
                size_t le = close_start;
                if (close_start < len && txt[close_start] == '\n') ++close_start;
                size_t te = le;
                while (te > ls && (txt[te - 1] == ' ' || txt[te - 1] == '\t' || txt[te - 1] == '\r')) --te;
                if (te - ls == 4 && memcmp(txt + ls, "++++", 4) == 0) {
                    if (eq_add(ms, txt + body_start, ls - body_start, 1) != 0) {
                        free(txt);
                        return -1;
                    }
                    pos = close_start;
                    found = 1;
                    break;
                }
            }
            if (!found) {
                fprintf(stderr, "ERROR: unterminated [stem] ++++ block in %s\n", path);
                free(txt);
                return -1;
            }
            continue;
        }
        pending_stem = (line_len == 6 && memcmp(txt + line_start, "[stem]", 6) == 0);

        const char *p = txt + line_start;
        const char *endp = txt + line_end;
        while (p < endp) {
            const char *m = NULL;
            for (const char *q = p; endp - q >= 11; ++q) {
                if (memcmp(q, "latexmath:[", 11) == 0) {
                    m = q;
                    break;
                }
            }
            if (!m) break;
            const char *expr_start = m + 11;
            const char *close = (const char *)memchr(expr_start, ']', (size_t)(endp - expr_start));
            if (!close) {
                fprintf(stderr, "ERROR: unclosed latexmath:[ in %s\n", path);
                free(txt);
                return -1;
            }
            if (eq_add(ms, expr_start, (size_t)(close - expr_start), 1) != 0) {
                free(txt);
                return -1;
            }
            p = close + 1;
        }
    }
    free(txt);
    return 0;
}

static int xml_decode_append(char *dst, size_t *j, size_t cap, const char *src, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        char ch = src[i];
        if (ch == '&') {
            if (i + 4 <= n && memcmp(src + i, "&lt;", 4) == 0) { ch = '<'; i += 3; }
            else if (i + 4 <= n && memcmp(src + i, "&gt;", 4) == 0) { ch = '>'; i += 3; }
            else if (i + 5 <= n && memcmp(src + i, "&amp;", 5) == 0) { ch = '&'; i += 4; }
            else if (i + 6 <= n && memcmp(src + i, "&quot;", 6) == 0) { ch = '"'; i += 5; }
            else if (i + 6 <= n && memcmp(src + i, "&apos;", 6) == 0) { ch = '\''; i += 5; }
        }
        if (*j + 1 >= cap) return -1;
        dst[(*j)++] = ch;
    }
    dst[*j] = '\0';
    return 0;
}

static int collect_docbook_mathphrases(const char *docbook_path, eq_multiset *ms, int *count_out)
{
    size_t len = 0;
    char *xml = read_entire_file(docbook_path, &len);
    if (!xml) {
        fprintf(stderr, "ERROR: cannot read %s\n", docbook_path);
        return -1;
    }
    int count = 0;
    const char *p = xml;
    const char *end = xml + len;
    while (p < end) {
        const char *open = strstr(p, "<mathphrase");
        if (!open) break;
        const char *gt = strchr(open, '>');
        if (!gt) break;
        const char *close = strstr(gt + 1, "</mathphrase>");
        if (!close) break;
        size_t raw_n = (size_t)(close - (gt + 1));
        char *buf = (char *)malloc(raw_n + 1);
        if (!buf) {
            free(xml);
            return -1;
        }
        size_t j = 0;
        /* Strip any nested XML tags while decoding XML entities inside mathphrase */
        const char *q = gt + 1;
        while (q < close) {
            if (close - q >= 9 && memcmp(q, "<![CDATA[", 9) == 0) {
                q += 9;
                const char *stop = strstr(q, "]]>");
                if (!stop || stop > close) { free(buf); free(xml); return -1; }
                size_t size = (size_t)(stop - q);
                memcpy(buf + j, q, size);
                j += size;
                q = stop + 3;
            } else if (*q == '<') {
                const char *teg = strchr(q, '>');
                if (!teg || teg >= close) break;
                q = teg + 1;
            } else {
                const char *next_tag = (const char *)memchr(q, '<', (size_t)(close - q));
                size_t seg = next_tag ? (size_t)(next_tag - q) : (size_t)(close - q);
                if (xml_decode_append(buf, &j, raw_n + 1, q, seg) != 0) {
                    free(buf);
                    free(xml);
                    return -1;
                }
                q += seg;
            }
        }
        ++count;
        if (ms && eq_add(ms, buf, j, -1) != 0) {
            free(buf);
            free(xml);
            return -1;
        }
        free(buf);
        p = close + 13;
    }
    free(xml);
    if (count_out) *count_out = count;
    return 0;
}

static int verify_docbook(const char *docbook, int n_sources, char **sources)
{
    eq_multiset ms = {0};
    for (int i = 0; i < n_sources; ++i) {
        if (collect_adoc_equations(sources[i], &ms) != 0) {
            eq_free(&ms);
            return 1;
        }
    }
    int expected_total = ms.total;
    int actual_total = 0;
    if (collect_docbook_mathphrases(docbook, &ms, &actual_total) != 0) {
        eq_free(&ms);
        return 1;
    }
    int bad = (expected_total <= 0);
    for (size_t i = 0; i < ms.len; ++i) {
        if (ms.items[i].count > 0) {
            fprintf(stderr, "Missing or changed equation: %s\n", ms.items[i].expr);
            bad = 1;
        } else if (ms.items[i].count < 0) {
            fprintf(stderr, "Unexpected equation: %s\n", ms.items[i].expr);
            bad = 1;
        }
    }
    eq_free(&ms);
    if (bad) return 1;
    printf("Verified %d TeX expressions in the shared DocBook source (C17).\n", expected_total);
    return 0;
}

static int attr_has_math_class(const char *tag_start, const char *tag_end)
{
    for (const char *p = tag_start; tag_end - p > 7; ++p) {
        if (memcmp(p, "class=", 6) == 0 && (p[6] == '"' || p[6] == '\'')) {
            char q = p[6];
            const char *v = p + 7;
            const char *ve = (const char *)memchr(v, q, (size_t)(tag_end - v));
            if (!ve) return 0;
            const char *c = v;
            while (c < ve) {
                while (c < ve && isspace((unsigned char)*c)) ++c;
                const char *w = c;
                while (w < ve && !isspace((unsigned char)*w)) ++w;
                if ((size_t)(w - c) == 4 && memcmp(c, "math", 4) == 0) return 1;
                c = w;
            }
        }
    }
    return 0;
}

static int verify_html(const char *docbook, const char *html_path)
{
    int expected = 0;
    if (collect_docbook_mathphrases(docbook, NULL, &expected) != 0) return 1;
    size_t len = 0;
    char *html = read_entire_file(html_path, &len);
    if (!html) {
        fprintf(stderr, "ERROR: cannot read %s\n", html_path);
        return 1;
    }
    int rendered = 0;
    int fallbacks = 0;
    const char *p = html;
    const char *end = html + len;
    while (p < end) {
        const char *lt = (const char *)memchr(p, '<', (size_t)(end - p));
        if (!lt) break;
        const char *gt = (const char *)memchr(lt + 1, '>', (size_t)(end - (lt + 1)));
        if (!gt) break;
        if (gt - lt >= 5 && memcmp(lt, "<math", 5) == 0 &&
            (lt + 5 == gt || isspace((unsigned char)lt[5]) || lt[5] == '/')) {
            ++rendered;
        } else if (gt - lt >= 5 && memcmp(lt, "<span", 5) == 0 &&
                   (lt + 5 == gt || isspace((unsigned char)lt[5]))) {
            if (attr_has_math_class(lt + 5, gt)) ++fallbacks;
        }
        p = gt + 1;
    }
    free(html);
    if (rendered != expected || fallbacks != 0) {
        fprintf(stderr, "Expected %d MathML expressions, found %d and %d raw math spans.\n",
                expected, rendered, fallbacks);
        return 1;
    }
    printf("Verified %d rendered MathML expressions (C17).\n", expected);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 3) {
        fprintf(stderr, "Usage:\n  aim_check_equations <docbook.xml> <src1.adoc>...\n"
                        "  aim_check_equations --html <docbook.xml> <index.html>\n");
        return 2;
    }
    if (strcmp(argv[1], "--html") == 0) {
        if (argc != 4) return 2;
        return verify_html(argv[2], argv[3]);
    }
    return verify_docbook(argv[1], argc - 2, argv + 2);
}
