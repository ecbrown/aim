/*
 * aim_wfx_em_frames.c — Expanded WFX File I/O, EM/Pulse/GIAO Fields, Freq Response RDMs & Frames
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_wfx_internal.h"
#include "aim_h5_internal.h"
#include <errno.h>

/* -------------------------------------------------------------------------
 * Expanded AIM-WFX-3.0: File I/O, EM / Pulse / GIAO, Frequency Response,
 * Nuclear Velocities & Multi-Frame Time Trajectories
 * ------------------------------------------------------------------------- */

AIM_INTERNAL char *aim_wfx_read_plain_file_buf(const char *path, size_t *len_out, int32_t *status_out)
{
    if (len_out) *len_out = 0;
    if (status_out) *status_out = AIM_OK;
    if (!path) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    FILE *fp = fopen(path, "rb");
    if (!fp) {
        if (status_out) *status_out = AIM_ERR_IO;
        return NULL;
    }
    if (fseek(fp, 0, SEEK_END) != 0) {
        fclose(fp);
        if (status_out) *status_out = AIM_ERR_IO;
        return NULL;
    }
    long file_size = ftell(fp);
    int too_large = 0;
#if ULONG_MAX >= SIZE_MAX
    too_large = (unsigned long)file_size > SIZE_MAX - 1;
#endif
    if (file_size <= 0 || fseek(fp, 0, SEEK_SET) != 0 || too_large) {
        fclose(fp);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    size_t capacity = (size_t)file_size;
    char *buf = (char *)malloc(capacity + 1);
    if (!buf) {
        fclose(fp);
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    size_t nread = fread(buf, 1, capacity, fp);
    int io_error = ferror(fp);
    fclose(fp);
    if (io_error || nread != capacity) {
        free(buf);
        if (status_out) *status_out = AIM_ERR_IO;
        return NULL;
    }
    buf[nread] = '\0';
    if (len_out) *len_out = nread;
    return buf;
}

/* The text that every WFX consumer reads from a path. A Molden file (a name ending .molden or .molden.input, or a first line
 * [Molden Format]) is converted to its AIM-WFX-3.0 text on the way (aim_molden.c), so that the loader, the AIM-H5 import and the
 * JSON container all see the one text that the import produced. */
AIM_INTERNAL char *aim_wfx_read_raw_file_buf(const char *path, size_t *len_out, int32_t *status_out)
{
    size_t n = 0;
    char *buf = aim_wfx_read_plain_file_buf(path, &n, status_out);
    if (len_out) *len_out = n;
    if (!buf || !aim_molden_wants_path(path, buf, n)) return buf;
    size_t out_len = 0;
    int32_t rc = AIM_OK;
    char *text = aim_molden_buffer_to_wfx(buf, n, NULL, &out_len, NULL, &rc);
    free(buf);
    if (!text) {
        if (len_out) *len_out = 0;
        if (status_out) *status_out = rc != AIM_OK ? rc : AIM_ERR_PARSE;
        return NULL;
    }
    if (len_out) *len_out = out_len;
    if (status_out) *status_out = AIM_OK;
    return text;
}

AIM_INTERNAL char *aim_wfx_read_entire_file(const char *path, size_t *len_out, int32_t *status_out)
{
    if (len_out) *len_out = 0;
    if (status_out) *status_out = AIM_OK;
    if (!path) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    if (aim_h5_file_has_magic(path)) {
        return aim_h5_read_as_wfx_buf(path, len_out, status_out);
    }
    if (aim_json_is_path(path)) return aim_json_read_as_wfx(path, len_out, status_out);
    return aim_wfx_read_raw_file_buf(path, len_out, status_out);
}

static int aim_wfx_strieq(const char *a, const char *b)
{
    if (!a || !b) return 0;
    while (*a && *b) {
        int ca = tolower((unsigned char)*a);
        int cb = tolower((unsigned char)*b);
        if (ca != cb) return 0;
        ++a; ++b;
    }
    return *a == '\0' && *b == '\0';
}

typedef struct aim_strbuf {
    char *data;
    size_t len;
    size_t cap;
} aim_strbuf;

static int aim_sb_ensure(aim_strbuf *sb, size_t need)
{
    if (need >= SIZE_MAX / 2) return 0;
    if (need + 1 <= sb->cap) return 1;
    size_t ncap = sb->cap ? sb->cap : 1024;
    while (ncap < need + 1) {
        if (ncap > SIZE_MAX / 2) return 0;
        ncap *= 2;
    }
    char *nd = (char *)realloc(sb->data, ncap);
    if (!nd) return 0;
    sb->data = nd;
    sb->cap = ncap;
    return 1;
}

static int aim_sb_append_n(aim_strbuf *sb, const char *s, size_t n)
{
    if (n > SIZE_MAX / 2 || sb->len > SIZE_MAX / 2 - n) return 0;
    if (!aim_sb_ensure(sb, sb->len + n)) return 0;
    if (n > 0) memcpy(sb->data + sb->len, s, n);
    sb->len += n;
    sb->data[sb->len] = '\0';
    return 1;
}

static void aim_sb_erase_tag(aim_strbuf *sb, const char *tag_name)
{
    char open[96], close[96];
    if (!sb->data ||
        snprintf(open, sizeof(open), "<%s>", tag_name) >= (int)sizeof(open) ||
        snprintf(close, sizeof(close), "</%s>", tag_name) >= (int)sizeof(close)) return;
    char *po = strstr(sb->data, open);
    if (!po) return;
    char *pc = strstr(po + strlen(open), close);
    if (!pc) return;
    size_t start = (size_t)(po - sb->data);
    size_t end = (size_t)(pc - sb->data) + strlen(close);
    while (end < sb->len && (sb->data[end] == '\r' || sb->data[end] == '\n')) ++end;
    memmove(sb->data + start, sb->data + end, sb->len - end + 1);
    sb->len -= (end - start);
}

static int aim_sb_upsert_tag(aim_strbuf *sb, const char *tag_name, const char *elem, size_t elem_len)
{
    char open[96], close[96];
    if (snprintf(open, sizeof(open), "<%s>", tag_name) >= (int)sizeof(open) ||
        snprintf(close, sizeof(close), "</%s>", tag_name) >= (int)sizeof(close)) return 0;
    char *po = sb->data ? strstr(sb->data, open) : NULL;
    if (po) {
        char *pc = strstr(po + strlen(open), close);
        if (pc) {
            size_t start = (size_t)(po - sb->data);
            size_t old_end = (size_t)(pc - sb->data) + strlen(close);
            size_t old_len = old_end - start;
            if (elem_len > old_len && !aim_sb_ensure(sb, sb->len + (elem_len - old_len))) return 0;
            po = sb->data + start;
            memmove(po + elem_len, sb->data + old_end, sb->len - old_end + 1);
            memcpy(po, elem, elem_len);
            sb->len = sb->len - old_len + elem_len;
            return 1;
        }
    }
    char *eof_tag = sb->data ? strstr(sb->data, "<End of WFX File>") : NULL;
    size_t ins = eof_tag ? (size_t)(eof_tag - sb->data) : sb->len;
    if (!aim_sb_ensure(sb, sb->len + elem_len + 2)) return 0;
    memmove(sb->data + ins + elem_len + 1, sb->data + ins, sb->len - ins + 1);
    memcpy(sb->data + ins, elem, elem_len);
    sb->data[ins + elem_len] = '\n';
    sb->len += elem_len + 1;
    return 1;
}

AIM_INTERNAL int aim_wfx_has_frames(const char *buf)
{
    return buf && (strstr(buf, "<Time-Dependent Wavefunction Frames>") != NULL ||
                   strstr(buf, "<Frame>") != NULL);
}

AIM_INTERNAL int32_t aim_wfx_collect_frames(
    const char *buf,
    const char ***opens_out,
    const char ***closes_out,
    const char **sec_open_out,
    const char **sec_close_end_out,
    int32_t *count_out)
{
    if (opens_out) *opens_out = NULL;
    if (closes_out) *closes_out = NULL;
    if (sec_open_out) *sec_open_out = NULL;
    if (sec_close_end_out) *sec_close_end_out = NULL;
    if (count_out) *count_out = 0;
    if (!buf) return AIM_ERR_ARG;

    const char *sec_open = strstr(buf, "<Time-Dependent Wavefunction Frames>");
    const char *scan_begin = buf;
    const char *scan_end = buf + strlen(buf);
    if (sec_open) {
        const char sec_open_tag[] = "<Time-Dependent Wavefunction Frames>";
        const char sec_close_tag[] = "</Time-Dependent Wavefunction Frames>";
        const char *sec_close = strstr(sec_open + sizeof(sec_open_tag) - 1, sec_close_tag);
        if (!sec_close) return AIM_ERR_PARSE;
        scan_begin = sec_open + sizeof(sec_open_tag) - 1;
        scan_end = sec_close;
        const char *outer_f = strstr(buf, "<Frame>");
        if (outer_f && outer_f < sec_open) return AIM_ERR_PARSE;
        const char *tail_f = strstr(sec_close + sizeof(sec_close_tag) - 1, "<Frame>");
        if (tail_f) return AIM_ERR_PARSE;
        if (sec_open_out) *sec_open_out = sec_open;
        if (sec_close_end_out) *sec_close_end_out = sec_close + sizeof(sec_close_tag) - 1;
    }

    size_t cap = 8;
    int32_t count = 0;
    const char **opens = opens_out ? (const char **)malloc(cap * sizeof(*opens)) : NULL;
    const char **closes = closes_out ? (const char **)malloc(cap * sizeof(*closes)) : NULL;
    if ((opens_out && !opens) || (closes_out && !closes)) {
        free((void *)opens);
        free((void *)closes);
        return AIM_ERR_NOMEM;
    }

    const char *cur = scan_begin;
    const char open_tag[] = "<Frame>";
    const char close_tag[] = "</Frame>";
    while (cur < scan_end) {
        const char *f_open = strstr(cur, open_tag);
        if (!f_open || f_open >= scan_end) break;
        const char *f_close = strstr(f_open + sizeof(open_tag) - 1, close_tag);
        if (!f_close || f_close >= scan_end) {
            free((void *)opens);
            free((void *)closes);
            return AIM_ERR_PARSE;
        }
        const char *nested = strstr(f_open + sizeof(open_tag) - 1, open_tag);
        if (nested && nested < f_close) {
            free((void *)opens);
            free((void *)closes);
            return AIM_ERR_PARSE;
        }
        if (count == INT32_MAX) {
            free((void *)opens); free((void *)closes);
            return AIM_ERR_RANGE;
        }
        if ((opens_out || closes_out) && (size_t)count == cap) {
            if (cap > SIZE_MAX / (2 * sizeof(*opens))) {
                free((void *)opens);
                free((void *)closes);
                return AIM_ERR_NOMEM;
            }
            cap *= 2;
            if (opens_out) {
                const char **no = (const char **)realloc((void *)opens, cap * sizeof(*opens));
                if (!no) { free((void *)opens); free((void *)closes); return AIM_ERR_NOMEM; }
                opens = no;
            }
            if (closes_out) {
                const char **nc = (const char **)realloc((void *)closes, cap * sizeof(*closes));
                if (!nc) { free((void *)opens); free((void *)closes); return AIM_ERR_NOMEM; }
                closes = nc;
            }
        }
        if (opens_out) opens[count] = f_open;
        if (closes_out) closes[count] = f_close;
        ++count;
        cur = f_close + sizeof(close_tag) - 1;
    }

    const char *nf_tag = aim_find_xml_tag(buf, "<Number of Frames>");
    if (nf_tag) {
        int32_t declared = 0;
        if (!aim_read_ints(&nf_tag, 1, &declared) || !aim_expect(&nf_tag, "</Number of Frames>") ||
            declared < 1 || declared != count) {
            free((void *)opens);
            free((void *)closes);
            return AIM_ERR_PARSE;
        }
    } else if (sec_open && count < 1) {
        free((void *)opens);
        free((void *)closes);
        return AIM_ERR_PARSE;
    }

    if (count_out) *count_out = count;
    if (opens_out) *opens_out = opens;
    else free((void *)opens);
    if (closes_out) *closes_out = closes;
    else free((void *)closes);
    return AIM_OK;
}

static const char *aim_wfx_frame_tag(const char *begin, const char *end, const char *tag)
{
    size_t n = strlen(tag);
    while ((size_t)(end - begin) >= n) {
        const char *p = (const char *)memchr(begin, '<', (size_t)(end - begin) - n + 1);
        if (!p) return NULL;
        if (memcmp(p, tag, n) == 0) return p + n;
        begin = p + 1;
    }
    return NULL;
}

AIM_INTERNAL int32_t aim_wfx_materialize_frame(
    const char *buf,
    size_t len,
    int32_t frame_index,
    char **mat_buf_out,
    size_t *mat_len_out,
    aim_wfx_frame_meta *meta_out,
    int32_t *status_out)
{
    if (mat_buf_out) *mat_buf_out = NULL;
    if (mat_len_out) *mat_len_out = 0;
    const char **opens = NULL, **closes = NULL;
    const char *sec_open = NULL, *sec_close_end = NULL;
    int32_t count = 0;
    int32_t rc = aim_wfx_collect_frames(buf, &opens, &closes, &sec_open, &sec_close_end, &count);
    if (rc != AIM_OK) {
        if (status_out) *status_out = rc;
        return rc;
    }
    if (frame_index < 0 || frame_index >= count) {
        free((void *)opens);
        free((void *)closes);
        if (status_out) *status_out = AIM_ERR_RANGE;
        return AIM_ERR_RANGE;
    }

    const char *p = opens[frame_index] + strlen("<Frame>");
    const char *f_end = closes[frame_index];
    /* A complete native WFX record in a frame has its own optional sections.
     * Sparse frames override the shared document one element at a time. */
    const char *snapshot_flag = aim_wfx_frame_tag(p, f_end, "<AIM Full Frame>");
    aim_strbuf sb = {0};
    if (snapshot_flag) {
        const char *flag_start = snapshot_flag - strlen("<AIM Full Frame>");
        int32_t full = 0;
        if (!aim_read_ints(&snapshot_flag, 1, &full) || full != 1 ||
            !aim_expect(&snapshot_flag, "</AIM Full Frame>") || snapshot_flag > f_end) {
            free((void *)opens); free((void *)closes);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return AIM_ERR_PARSE;
        }
        const char end_of_file[] = "\n<End of WFX File>\n";
        if (!aim_sb_append_n(&sb, p, (size_t)(flag_start - p)) ||
            !aim_sb_append_n(&sb, snapshot_flag, (size_t)(f_end - snapshot_flag)) ||
            !aim_sb_append_n(&sb, end_of_file, sizeof(end_of_file) - 1)) {
            free(sb.data); free((void *)opens); free((void *)closes);
            if (status_out) *status_out = AIM_ERR_NOMEM;
            return AIM_ERR_NOMEM;
        }
        p = f_end;
    } else if (sec_open && sec_close_end) {
        if (sec_open < buf || sec_close_end < sec_open ||
            (size_t)(sec_close_end - buf) > len) {
            free((void *)opens); free((void *)closes);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return AIM_ERR_PARSE;
        }
        size_t pre = (size_t)(sec_open - buf);
        size_t post = len - (size_t)(sec_close_end - buf);
        if (!aim_sb_append_n(&sb, buf, pre) ||
            !aim_sb_append_n(&sb, sec_close_end, post)) {
            free(sb.data); free((void *)opens); free((void *)closes);
            if (status_out) *status_out = AIM_ERR_NOMEM;
            return AIM_ERR_NOMEM;
        }
    } else {
        size_t pos = 0;
        const size_t close_len = strlen("</Frame>");
        for (int32_t i = 0; i < count; ++i) {
            if (opens[i] < buf || closes[i] < opens[i] ||
                (size_t)(closes[i] - buf) + close_len > len ||
                (size_t)(opens[i] - buf) < pos) {
                free(sb.data); free((void *)opens); free((void *)closes);
                if (status_out) *status_out = AIM_ERR_PARSE;
                return AIM_ERR_PARSE;
            }
            size_t f_start = (size_t)(opens[i] - buf);
            if (!aim_sb_append_n(&sb, buf + pos, f_start - pos)) {
                free(sb.data); free((void *)opens); free((void *)closes);
                if (status_out) *status_out = AIM_ERR_NOMEM;
                return AIM_ERR_NOMEM;
            }
            pos = (size_t)(closes[i] - buf) + close_len;
        }
        if (pos > len || !aim_sb_append_n(&sb, buf + pos, len - pos)) {
            free(sb.data); free((void *)opens); free((void *)closes);
            if (status_out) *status_out = AIM_ERR_NOMEM;
            return AIM_ERR_NOMEM;
        }
    }

    free((void *)opens);
    free((void *)closes);

    if (aim_wfx_frame_tag(p, f_end, "<Molecular Orbital Primitive Coefficients>") &&
        !aim_wfx_frame_tag(p, f_end, "<Molecular Orbital Primitive Coefficients Imag>"))
        aim_sb_erase_tag(&sb, "Molecular Orbital Primitive Coefficients Imag");
    while (p < f_end) {
        while (p < f_end && isspace((unsigned char)*p)) ++p;
        if (p >= f_end) break;
        if (*p != '<') {
            free(sb.data);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return AIM_ERR_PARSE;
        }
        const char *gt = (const char *)memchr(p + 1, '>', (size_t)(f_end - (p + 1)));
        if (!gt || gt == p + 1 || p[1] == '/') {
            free(sb.data);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return AIM_ERR_PARSE;
        }
        size_t name_len = (size_t)(gt - (p + 1));
        if (name_len >= 90) {
            free(sb.data);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return AIM_ERR_PARSE;
        }
        char tag_name[92], close_tag[96];
        memcpy(tag_name, p + 1, name_len);
        tag_name[name_len] = '\0';
        snprintf(close_tag, sizeof(close_tag), "</%s>", tag_name);
        size_t close_len = strlen(close_tag);
        const char *close_pos = strstr(gt + 1, close_tag);
        if (!close_pos || close_pos >= f_end) {
            free(sb.data);
            if (status_out) *status_out = AIM_ERR_PARSE;
            return AIM_ERR_PARSE;
        }
        const char *elem_end = close_pos + close_len;
        if (strcmp(tag_name, "Frame Index") == 0) {
            const char *vp = gt + 1;
            int32_t fi = 0;
            if (!aim_read_ints(&vp, 1, &fi) || !aim_expect(&vp, close_tag)) {
                free(sb.data);
                if (status_out) *status_out = AIM_ERR_PARSE;
                return AIM_ERR_PARSE;
            }
        } else {
            if (strcmp(tag_name, "External Field") == 0) aim_sb_erase_tag(&sb, "External Electromagnetic Fields");
            else if (strcmp(tag_name, "External Electromagnetic Fields") == 0) aim_sb_erase_tag(&sb, "External Field");
            /* the two spellings of the velocities of the nuclei are one record (4.4, item 7a): the frame's replaces the shared one */
            else if (strcmp(tag_name, "Nuclear Velocities") == 0) aim_sb_erase_tag(&sb, "Nuclear Velocities AU");
            else if (strcmp(tag_name, "Nuclear Velocities AU") == 0) aim_sb_erase_tag(&sb, "Nuclear Velocities");
            if (!aim_sb_upsert_tag(&sb, tag_name, p, (size_t)(elem_end - p))) {
                free(sb.data);
                if (status_out) *status_out = AIM_ERR_NOMEM;
                return AIM_ERR_NOMEM;
            }
        }
        p = elem_end;
    }

    if (meta_out) {
        memset(meta_out, 0, sizeof(*meta_out));
        meta_out->frame_index = frame_index;
        meta_out->time_step_index = frame_index;
    }
    *mat_buf_out = sb.data;
    *mat_len_out = sb.len;
    if (status_out) *status_out = AIM_OK;
    return AIM_OK;
}

static int32_t aim_wfx_parse_em_mode_tok(const char *tok, int32_t *env_out)
{
    if (!tok || !env_out) return 0;
    if (aim_wfx_strieq(tok, "STATIC") || strcmp(tok, "0") == 0) { *env_out = AIM_EM_ENV_STATIC; return 1; }
    if (aim_wfx_strieq(tok, "CW") || strcmp(tok, "1") == 0) { *env_out = AIM_EM_ENV_CW; return 1; }
    if (aim_wfx_strieq(tok, "GAUSSIAN") || strcmp(tok, "2") == 0) { *env_out = AIM_EM_ENV_GAUSSIAN; return 1; }
    if (aim_wfx_strieq(tok, "SIN2") || strcmp(tok, "3") == 0) { *env_out = AIM_EM_ENV_SIN2; return 1; }
    if (aim_wfx_strieq(tok, "TRAPEZOIDAL") || strcmp(tok, "4") == 0) { *env_out = AIM_EM_ENV_TRAPEZOIDAL; return 1; }
    return 0;
}

static int32_t aim_wfx_parse_freq_blocks(
    const char *buf,
    size_t len,
    const char *sec_name,
    const char *blk_name,
    int is_2rdm,
    int32_t *count_out,
    void **blocks_out)
{
    char sec_open[80], sec_close[80], blk_open[64], blk_close[64];
    if (snprintf(sec_open, sizeof(sec_open), "<%s>", sec_name) >= (int)sizeof(sec_open) ||
        snprintf(sec_close, sizeof(sec_close), "</%s>", sec_name) >= (int)sizeof(sec_close) ||
        snprintf(blk_open, sizeof(blk_open), "<%s>", blk_name) >= (int)sizeof(blk_open) ||
        snprintf(blk_close, sizeof(blk_close), "</%s>", blk_name) >= (int)sizeof(blk_close)) {
        return AIM_ERR_PARSE;
    }
    const char *sec = aim_find_xml_tag(buf, sec_open);
    if (!sec) return AIM_OK;
    const char *sec_end = strstr(sec, sec_close);
    if (!sec_end) return AIM_ERR_PARSE;

    size_t blk_open_len = strlen(blk_open), blk_close_len = strlen(blk_close);
    int32_t n_blocks = 0;
    const char *scan = sec;
    while (scan < sec_end) {
        const char *bo = strstr(scan, blk_open);
        if (!bo || bo >= sec_end) break;
        const char *bc = strstr(bo + blk_open_len, blk_close);
        if (!bc || bc >= sec_end) return AIM_ERR_PARSE;
        ++n_blocks;
        scan = bc + blk_close_len;
    }
    if (n_blocks == 0) return AIM_OK;

    aim_freq_rdm_block *blocks = (aim_freq_rdm_block *)calloc((size_t)n_blocks, sizeof(*blocks));
    if (!blocks) return AIM_ERR_NOMEM;

    const char *cur = sec;
    int32_t idx = 0;
    while (cur < sec_end && idx < n_blocks) {
        const char *bo = strstr(cur, blk_open);
        if (!bo || bo >= sec_end) break;
        const char *body = bo + blk_open_len;
        const char *bc = strstr(body, blk_close);
        if (!bc || bc >= sec_end) {
            aim_freq_rdm_blocks_free(blocks, n_blocks);
            return AIM_ERR_PARSE;
        }
        while (body < bc && isspace((unsigned char)*body)) ++body;
        const char *line_end = (const char *)memchr(body, '\n', (size_t)(bc - body));
        if (!line_end) {
            aim_freq_rdm_blocks_free(blocks, n_blocks);
            return AIM_ERR_PARSE;
        }
        char label[64];
        double hdr_d[2] = {0.0, 0.0};
        int32_t hdr_i[2] = {0, 0};
        const char *bcur = body;
        if (!aim_wfx_4c_read_token(&bcur, line_end, label, sizeof(label)) ||
            !aim_read_reals(&bcur, 2, hdr_d) || bcur > line_end ||
            !aim_read_ints(&bcur, 2, hdr_i) || bcur > line_end ||
            (hdr_i[0] != 0 && hdr_i[0] != 1) || hdr_i[1] < 1) {
            aim_freq_rdm_blocks_free(blocks, n_blocks);
            return AIM_ERR_PARSE;
        }
        while (bcur < line_end && isspace((unsigned char)*bcur)) ++bcur;
        if (bcur != line_end) {
            aim_freq_rdm_blocks_free(blocks, n_blocks);
            return AIM_ERR_PARSE;
        }

        size_t d2 = 0, n_elems = 0;
        int ok_sz = aim_wfx_4c_mul_size((size_t)hdr_i[1], (size_t)hdr_i[1], &d2);
        if (ok_sz && is_2rdm) ok_sz = aim_wfx_4c_mul_size(d2, d2, &n_elems);
        else if (ok_sz) n_elems = d2;
        if (!ok_sz || n_elems == 0 || n_elems > (size_t)INT32_MAX || n_elems > len) {
            aim_freq_rdm_blocks_free(blocks, n_blocks);
            return AIM_ERR_PARSE;
        }

        double *re = (double *)calloc(n_elems, sizeof(double));
        double *im = (double *)calloc(n_elems, sizeof(double));
        if (!re || !im) {
            free(re); free(im);
            aim_freq_rdm_blocks_free(blocks, n_blocks);
            return AIM_ERR_NOMEM;
        }
        const char *rbody = line_end + 1;
        if (!aim_wfx_4c_read_span_reals(rbody, bc, "Real Part", n_elems, re)) {
            free(re); free(im);
            aim_freq_rdm_blocks_free(blocks, n_blocks);
            return AIM_ERR_PARSE;
        }
        const char *im_open = strstr(rbody, "<Imag Part>");
        if (im_open && im_open < bc &&
            !aim_wfx_4c_read_span_reals(rbody, bc, "Imag Part", n_elems, im)) {
            free(re); free(im);
            aim_freq_rdm_blocks_free(blocks, n_blocks);
            return AIM_ERR_PARSE;
        }

        blocks[idx].block_index = idx;
        snprintf(blocks[idx].label, sizeof(blocks[idx].label), "%s", label);
        blocks[idx].omega_au = hdr_d[0];
        blocks[idx].damping_au = hdr_d[1];
        blocks[idx].is_4c = hdr_i[0];
        blocks[idx].dim = hdr_i[1];
        blocks[idx].re = re;
        blocks[idx].im = im;
        ++idx;
        cur = bc + blk_close_len;
    }

    aim_freq_rdm_blocks_free(*blocks_out, *count_out);
    *blocks_out = blocks;
    *count_out = n_blocks;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfx_parse_em_extensions(const char *buf, size_t len, aim_em_target *tgt)
{
    if (!buf || !tgt) return AIM_ERR_ARG;

    /* 1. Static E/B/(A/gauge_origin) via <External Electromagnetic Fields> or <External Field> */
    const char *s_fld = aim_find_xml_tag(buf, "<External Electromagnetic Fields>");
    const char *close_fld = "</External Electromagnetic Fields>";
    if (!s_fld) {
        s_fld = aim_find_xml_tag(buf, "<External Field>");
        close_fld = "</External Field>";
    }
    if (s_fld) {
        double f[12] = {0.0};
        int n_f = 0;
        int closed = 0;
        while (n_f < 12) {
            if (aim_expect(&s_fld, close_fld)) { closed = 1; break; }
            if (!aim_read_reals(&s_fld, 1, &f[n_f])) break;
            ++n_f;
        }
        if (!closed && n_f == 12 && aim_expect(&s_fld, close_fld)) closed = 1;
        if (!closed || (n_f != 6 && n_f != 9 && n_f != 12)) return AIM_ERR_PARSE;
        for (int k = 0; k < 3; ++k) {
            tgt->efield[k] = f[k];
            tgt->bfield[k] = f[3 + k];
        }
        if (n_f >= 9) {
            for (int k = 0; k < 3; ++k) tgt->vec_potential[k] = f[6 + k];
            *tgt->has_vec_potential = 1;
        }
        if (n_f == 12) {
            for (int k = 0; k < 3; ++k) tgt->gauge_origin[k] = f[9 + k];
            *tgt->has_gauge_origin = 1;
        }
        *tgt->has_ext_field_frame = 1;
    }

    if (strstr(buf, "<External Electric Field>")) {
        if (!aim_block_reals(buf, "<External Electric Field>", "</External Electric Field>", 3, tgt->efield))
            return AIM_ERR_PARSE;
        *tgt->has_ext_field_frame = 1;
    }
    if (strstr(buf, "<External Magnetic Field>")) {
        if (!aim_block_reals(buf, "<External Magnetic Field>", "</External Magnetic Field>", 3, tgt->bfield))
            return AIM_ERR_PARSE;
        *tgt->has_ext_field_frame = 1;
    }
    if (strstr(buf, "<Field Gauge Origin>")) {
        double g[3] = {0.0};
        if (!aim_block_reals(buf, "<Field Gauge Origin>", "</Field Gauge Origin>", 3, g)) return AIM_ERR_PARSE;
        for (int k = 0; k < 3; ++k) tgt->gauge_origin[k] = g[k];
        *tgt->has_gauge_origin = 1;
    }
    if (strstr(buf, "<External Vector Potential>")) {
        double a[3] = {0.0};
        if (!aim_block_reals(buf, "<External Vector Potential>", "</External Vector Potential>", 3, a)) {
            return AIM_ERR_PARSE;
        }
        for (int k = 0; k < 3; ++k) tgt->vec_potential[k] = a[k];
        *tgt->has_vec_potential = 1;
        *tgt->has_ext_field_frame = 1;
    }
    if (strstr(buf, "<London GIAO Flag>")) {
        int32_t flag = 0;
        if (!aim_block_ints(buf, "<London GIAO Flag>", "</London GIAO Flag>", 1, &flag) ||
            (flag != 0 && flag != 1)) {
            return AIM_ERR_PARSE;
        }
        *tgt->london_giao = flag;
    }

    /* 2. Time units, time value, time step index, nuclear velocities */
    double time_scale = 1.0;
    const char *tu = aim_find_xml_tag(buf, "<Time Units>");
    if (tu) {
        const char *tu_close = strstr(tu, "</Time Units>");
        char tok[32];
        if (!tu_close || !aim_wfx_4c_read_token(&tu, tu_close, tok, sizeof(tok))) return AIM_ERR_PARSE;
        while (tu < tu_close && isspace((unsigned char)*tu)) ++tu;
        if (tu != tu_close) return AIM_ERR_PARSE;
        if (aim_wfx_strieq(tok, "AU")) time_scale = 1.0;
        else if (aim_wfx_strieq(tok, "FS")) time_scale = 1.0 / AIM_FS_PER_AU;
        else if (aim_wfx_strieq(tok, "AS")) time_scale = 1.0 / (1000.0 * AIM_FS_PER_AU);
        else return AIM_ERR_PARSE;
    }
    if (strstr(buf, "<Time Step Index>")) {
        int32_t idx = 0;
        if (!aim_block_ints(buf, "<Time Step Index>", "</Time Step Index>", 1, &idx)) return AIM_ERR_PARSE;
        *tgt->time_step_index = idx;
    }
    if (strstr(buf, "<Time>")) {
        double t = 0.0;
        if (!aim_block_reals(buf, "<Time>", "</Time>", 1, &t)) return AIM_ERR_PARSE;
        *tgt->time_au = t * time_scale;
    }
    /* The velocities of the nuclei, bohr per atomic unit of time, 3 N reals in atom order. The record of the format is
     * <Nuclear Velocities>; ChronusQ writes the same array under the name <Nuclear Velocities AU>, which says its unit
     * (CONVENTIONS.md 4.4). Either tag is read, the standard one first. A file that holds both holds one array twice, and
     * the two must agree number for number: a file whose two records differ does not say what its nuclei do. */
    {
        static const struct { const char *open, *close; } vel_tags[2] = {
            {"<Nuclear Velocities>", "</Nuclear Velocities>"},
            {"<Nuclear Velocities AU>", "</Nuclear Velocities AU>"}};
        double *vel = NULL;
        size_t n_vel = 0u;
        for (size_t t = 0u; t < 2u; ++t) {
            if (!aim_find_xml_tag(buf, vel_tags[t].open)) continue;
            if (tgt->n_atoms < 1) { free(vel); return AIM_ERR_PARSE; }
            n_vel = 3u * (size_t)tgt->n_atoms;
            if (n_vel > len) { free(vel); return AIM_ERR_PARSE; }
            double *got = (double *)calloc(n_vel, sizeof(double));
            if (!got) { free(vel); return AIM_ERR_NOMEM; }
            if (!aim_block_reals(buf, vel_tags[t].open, vel_tags[t].close, n_vel, got)) {
                free(got);
                free(vel);
                return AIM_ERR_PARSE;
            }
            if (!vel) {
                vel = got;
            } else {
                int same = 1;
                for (size_t k = 0u; k < n_vel; ++k) {
                    if (vel[k] != got[k]) { same = 0; break; }
                }
                free(got);
                if (!same) {
                    free(vel);
                    (void)aim_error_detail_set("<Nuclear Velocities> and <Nuclear Velocities AU> are both present and differ");
                    return AIM_ERR_PARSE;
                }
            }
        }
        if (vel) {
            free(*tgt->nuclear_vel);
            *tgt->nuclear_vel = vel;
        }
    }

    /* 3. Frequency-dependent EM pulse modes */
    const char *p_fdep = aim_find_xml_tag(buf, "<Frequency Dependent Electromagnetic Fields>");
    if (p_fdep) {
        const char *fdep_close = strstr(p_fdep, "</Frequency Dependent Electromagnetic Fields>");
        if (!fdep_close) return AIM_ERR_PARSE;
        int has_declared = 0;
        int32_t declared = 0;
        const char *p_lead = p_fdep;
        while (p_lead < fdep_close && isspace((unsigned char)*p_lead)) ++p_lead;
        if (p_lead < fdep_close && *p_lead != '<') {
            if (!aim_read_ints(&p_lead, 1, &declared) || declared < 0) return AIM_ERR_PARSE;
            has_declared = 1;
        }
        int32_t n_modes = 0;
        const char *scan = p_lead;
        while (scan < fdep_close) {
            const char *mo = strstr(scan, "<EM Mode>");
            if (!mo || mo >= fdep_close) break;
            const char *mc = strstr(mo + 9, "</EM Mode>");
            if (!mc || mc >= fdep_close) return AIM_ERR_PARSE;
            ++n_modes;
            scan = mc + 10;
        }
        if (has_declared && declared != n_modes) return AIM_ERR_PARSE;
        if (n_modes > 0) {
            aim_em_pulse_mode *modes = (aim_em_pulse_mode *)calloc((size_t)n_modes, sizeof(*modes));
            if (!modes) return AIM_ERR_NOMEM;
            const char *cur = p_lead;
            for (int32_t m = 0; m < n_modes; ++m) {
                const char *mo = strstr(cur, "<EM Mode>");
                const char *body = mo + 9;
                const char *mc = strstr(body, "</EM Mode>");
                char env_tok[32];
                int32_t env = AIM_EM_ENV_STATIC;
                double vals[23] = {0.0};
                if (!aim_wfx_4c_read_token(&body, mc, env_tok, sizeof(env_tok)) ||
                    !aim_wfx_parse_em_mode_tok(env_tok, &env) ||
                    !aim_read_reals(&body, 23, vals) || !aim_expect(&body, "</EM Mode>") ||
                    body != mc + 10 || vals[1] < 0.0 || (env >= 2 && !(vals[3] > 0.0))) {
                    free(modes);
                    return AIM_ERR_PARSE;
                }
                modes[m].envelope = env;
                modes[m].omega_au = vals[0];
                modes[m].damping_au = vals[1];
                modes[m].t0_au = vals[2];
                modes[m].duration_au = vals[3];
                modes[m].phase_rad = vals[4];
                for (int k = 0; k < 3; ++k) {
                    modes[m].e_re[k] = vals[5 + k];
                    modes[m].e_im[k] = vals[8 + k];
                    modes[m].b_re[k] = vals[11 + k];
                    modes[m].b_im[k] = vals[14 + k];
                    modes[m].a_re[k] = vals[17 + k];
                    modes[m].a_im[k] = vals[20 + k];
                }
                cur = mc + 10;
            }
            free(*tgt->pulse_modes);
            *tgt->pulse_modes = modes;
            *tgt->n_pulse_modes = n_modes;
            *tgt->has_ext_field_frame = 1;
        }
    }

    /* 4. Frequency response 1-RDMs & 2-RDMs */
    int32_t rc = aim_wfx_parse_freq_blocks(
        buf, len, "Frequency Response 1-RDMs", "FRDM1 Block", 0, tgt->n_freq1, tgt->freq1_blocks);
    if (rc != AIM_OK) return rc;
    return aim_wfx_parse_freq_blocks(
        buf, len, "Frequency Response 2-RDMs", "FRDM2 Block", 1, tgt->n_freq2, tgt->freq2_blocks);
}

static int32_t aim_wfx_em_fill_spec(
    const double efield[3], const double bfield[3], const double gauge_origin[3], int32_t has_gauge_origin,
    const double vec_potential[3], int32_t has_vec_potential, int32_t london_giao,
    double time_au, int32_t time_step_index, int32_t n_pulse_modes, aim_em_field_spec *spec_out)
{
    if (!spec_out) return AIM_ERR_ARG;
    for (int k = 0; k < 3; ++k) {
        spec_out->efield[k] = efield[k];
        spec_out->bfield[k] = bfield[k];
        spec_out->gauge_origin[k] = gauge_origin[k];
        spec_out->vec_potential[k] = vec_potential[k];
    }
    spec_out->has_gauge_origin = has_gauge_origin;
    spec_out->has_vec_potential = has_vec_potential;
    spec_out->london_giao = london_giao;
    spec_out->time_au = time_au;
    spec_out->time_step_index = time_step_index;
    spec_out->n_pulse_modes = n_pulse_modes;
    return AIM_OK;
}

static int32_t aim_wfx_em_copy_modes(
    int32_t n_modes, const aim_em_pulse_mode *src,
    int32_t *n_modes_out, int32_t capacity, aim_em_pulse_mode *modes_out)
{
    if (n_modes_out) *n_modes_out = n_modes;
    if (!modes_out) return AIM_OK;
    if (capacity < n_modes) return AIM_ERR_RANGE;
    if (n_modes > 0) {
        if (!src) return AIM_ERR_ARG;
        memcpy(modes_out, src, (size_t)n_modes * sizeof(*modes_out));
    }
    return AIM_OK;
}

static int32_t aim_wfx_freq_rdm_fetch(
    const void *blocks_vp, int32_t count, int is_2rdm, int32_t index,
    aim_freq_response_meta *meta_out, int32_t capacity, double *re_out, double *im_out)
{
    if (index < 0 || index >= count) return AIM_ERR_RANGE;
    if (!blocks_vp) return AIM_ERR_PARSE;
    const aim_freq_rdm_block *blk = &((const aim_freq_rdm_block *)blocks_vp)[index];
    size_t d = (size_t)blk->dim;
    size_t n_elems = is_2rdm ? (d * d * d * d) : (d * d);
    if (meta_out) {
        meta_out->block_index = blk->block_index;
        snprintf(meta_out->label, sizeof(meta_out->label), "%s", blk->label);
        meta_out->omega_au = blk->omega_au;
        meta_out->damping_au = blk->damping_au;
        meta_out->is_4c = blk->is_4c;
        meta_out->dim = blk->dim;
    }
    if (re_out || im_out) {
        if (capacity < 0 || (size_t)capacity < n_elems) return AIM_ERR_RANGE;
        if (re_out && blk->re) memcpy(re_out, blk->re, n_elems * sizeof(double));
        if (im_out && blk->im) memcpy(im_out, blk->im, n_elems * sizeof(double));
    }
    return AIM_OK;
}

int32_t aim_wfn_get_em_field(const aim_wfn *wfn, aim_em_field_spec *spec_out)
{
    if (!wfn || !spec_out) return AIM_ERR_ARG;
    return aim_wfx_em_fill_spec(
        wfn->ext_efield, wfn->ext_bfield, wfn->em_gauge_origin, wfn->em_has_gauge_origin,
        wfn->em_vec_potential, wfn->em_has_vec_potential, wfn->em_london_giao,
        wfn->em_time_au, wfn->em_time_step_index, wfn->em_n_pulse_modes, spec_out);
}

int32_t aim_wfn_set_em_field(aim_wfn *wfn, const aim_em_field_spec *spec)
{
    if (!wfn || !spec || !aim_all_finite(spec->efield, 3) || !aim_all_finite(spec->bfield, 3) ||
        !aim_all_finite(spec->gauge_origin, 3) || !aim_all_finite(spec->vec_potential, 3) ||
        !isfinite(spec->time_au)) {
        return AIM_ERR_ARG;
    }
    for (int k = 0; k < 3; ++k) {
        wfn->ext_efield[k] = spec->efield[k];
        wfn->ext_bfield[k] = spec->bfield[k];
        wfn->em_gauge_origin[k] = spec->gauge_origin[k];
        wfn->em_vec_potential[k] = spec->vec_potential[k];
    }
    wfn->em_has_gauge_origin = spec->has_gauge_origin ? 1 : 0;
    wfn->em_has_vec_potential = spec->has_vec_potential ? 1 : 0;
    wfn->em_london_giao = spec->london_giao ? 1 : 0;
    wfn->em_time_au = spec->time_au;
    wfn->em_time_step_index = spec->time_step_index;
    wfn->has_ext_field_frame = 1;
    /* London orbitals: the electron count of the state is that of the phased functions, and the pair density goes */
    return aim_wfn_london_refresh(wfn, NULL);
}

int32_t aim_wfn_get_em_pulse_modes(
    const aim_wfn *wfn, int32_t *n_modes_out, int32_t capacity, aim_em_pulse_mode *modes_out)
{
    if (!wfn) return AIM_ERR_ARG;
    return aim_wfx_em_copy_modes(wfn->em_n_pulse_modes, wfn->em_pulse_modes, n_modes_out, capacity, modes_out);
}

int32_t aim_wfn_set_em_pulse_modes(
    aim_wfn *wfn, int32_t n_modes, const aim_em_pulse_mode *modes)
{
    if (!wfn || n_modes < 0 || (n_modes > 0 && !modes)) return AIM_ERR_ARG;
    for (int32_t m = 0; m < n_modes; ++m) {
        const aim_em_pulse_mode *pm = &modes[m];
        if (pm->envelope < AIM_EM_ENV_STATIC || pm->envelope > AIM_EM_ENV_TRAPEZOIDAL ||
            !isfinite(pm->omega_au) || !isfinite(pm->damping_au) || pm->damping_au < 0.0 ||
            !isfinite(pm->t0_au) || !isfinite(pm->duration_au) || !isfinite(pm->phase_rad) ||
            (pm->envelope >= AIM_EM_ENV_GAUSSIAN && !(pm->duration_au > 0.0)) ||
            !aim_all_finite(pm->e_re, 3) || !aim_all_finite(pm->e_im, 3) ||
            !aim_all_finite(pm->b_re, 3) || !aim_all_finite(pm->b_im, 3) ||
            !aim_all_finite(pm->a_re, 3) || !aim_all_finite(pm->a_im, 3)) {
            return AIM_ERR_ARG;
        }
    }
    aim_em_pulse_mode *copy = NULL;
    if (n_modes > 0) {
        copy = (aim_em_pulse_mode *)malloc((size_t)n_modes * sizeof(*copy));
        if (!copy) return AIM_ERR_NOMEM;
        memcpy(copy, modes, (size_t)n_modes * sizeof(*copy));
    }
    free(wfn->em_pulse_modes);
    wfn->em_pulse_modes = copy;
    wfn->em_n_pulse_modes = n_modes;
    if (n_modes > 0) wfn->has_ext_field_frame = 1;
    return AIM_OK;
}

int32_t aim_wfx_4c_density_get_em_field(
    const aim_wfx_4c_density *density, aim_em_field_spec *spec_out)
{
    if (!density || !spec_out) return AIM_ERR_ARG;
    return aim_wfx_em_fill_spec(
        density->em_efield, density->em_bfield, density->em_gauge_origin, density->em_has_gauge_origin,
        density->em_vec_potential, density->em_has_vec_potential, density->em_london_giao,
        density->em_time_au, density->em_time_step_index, density->em_n_pulse_modes, spec_out);
}

int32_t aim_wfx_4c_density_get_em_pulse_modes(
    const aim_wfx_4c_density *density, int32_t *n_modes_out, int32_t capacity, aim_em_pulse_mode *modes_out)
{
    if (!density) return AIM_ERR_ARG;
    return aim_wfx_em_copy_modes(
        density->em_n_pulse_modes, density->em_pulse_modes, n_modes_out, capacity, modes_out);
}

int32_t aim_em_field_eval_point(
    const aim_em_field_spec *spec,
    int32_t n_modes,
    const aim_em_pulse_mode *modes,
    double time_au,
    const double xyz_bohr[3],
    double e_out3[3],
    double b_out3[3],
    double a_out3[3])
{
    if (n_modes < 0 || (n_modes > 0 && !modes) || !isfinite(time_au) ||
        (xyz_bohr && !aim_all_finite(xyz_bohr, 3))) {
        return AIM_ERR_ARG;
    }
    double e[3] = {0.0, 0.0, 0.0};
    double b[3] = {0.0, 0.0, 0.0};
    double a[3] = {0.0, 0.0, 0.0};
    if (spec) {
        if (!aim_all_finite(spec->efield, 3) || !aim_all_finite(spec->bfield, 3) ||
            !aim_all_finite(spec->gauge_origin, 3) || !aim_all_finite(spec->vec_potential, 3)) {
            return AIM_ERR_ARG;
        }
        for (int k = 0; k < 3; ++k) {
            e[k] = spec->efield[k];
            b[k] = spec->bfield[k];
            if (spec->has_vec_potential) a[k] = spec->vec_potential[k];
        }
    }
    for (int32_t m = 0; m < n_modes; ++m) {
        const aim_em_pulse_mode *pm = &modes[m];
        if (pm->envelope < AIM_EM_ENV_STATIC || pm->envelope > AIM_EM_ENV_TRAPEZOIDAL ||
            !isfinite(pm->omega_au) || !isfinite(pm->damping_au) || pm->damping_au < 0.0 ||
            !isfinite(pm->t0_au) || !isfinite(pm->duration_au) || !isfinite(pm->phase_rad) ||
            (pm->envelope >= AIM_EM_ENV_GAUSSIAN && !(pm->duration_au > 0.0)) ||
            !aim_all_finite(pm->e_re, 3) || !aim_all_finite(pm->e_im, 3) ||
            !aim_all_finite(pm->b_re, 3) || !aim_all_finite(pm->b_im, 3) ||
            !aim_all_finite(pm->a_re, 3) || !aim_all_finite(pm->a_im, 3)) {
            return AIM_ERR_ARG;
        }
        double tau = time_au - pm->t0_au;
        double env = 1.0;
        if (pm->envelope == AIM_EM_ENV_GAUSSIAN) {
            double z = tau / pm->duration_au;
            env = exp(-0.5 * z * z);
        } else if (pm->envelope == AIM_EM_ENV_SIN2) {
            if (tau >= 0.0 && tau <= pm->duration_au) {
                double s = sin(AIM_WFX_PI * tau / pm->duration_au);
                env = s * s;
            } else {
                env = 0.0;
            }
        } else if (pm->envelope == AIM_EM_ENV_TRAPEZOIDAL) {
            double u = tau / pm->duration_au;
            if (u < 0.0 || u > 1.0) env = 0.0;
            else if (u < 0.25) env = u / 0.25;
            else if (u <= 0.75) env = 1.0;
            else env = (1.0 - u) / 0.25;
        }
        if (pm->damping_au > 0.0) env *= exp(-pm->damping_au * fabs(tau));
        double theta = pm->omega_au * tau + pm->phase_rad;
        double c = cos(theta), s = sin(theta);
        for (int k = 0; k < 3; ++k) {
            e[k] += env * (pm->e_re[k] * c + pm->e_im[k] * s);
            b[k] += env * (pm->b_re[k] * c + pm->b_im[k] * s);
            a[k] += env * (pm->a_re[k] * c + pm->a_im[k] * s);
        }
    }
    if (xyz_bohr) {
        double rx = xyz_bohr[0] - (spec && spec->has_gauge_origin ? spec->gauge_origin[0] : 0.0);
        double ry = xyz_bohr[1] - (spec && spec->has_gauge_origin ? spec->gauge_origin[1] : 0.0);
        double rz = xyz_bohr[2] - (spec && spec->has_gauge_origin ? spec->gauge_origin[2] : 0.0);
        a[0] += 0.5 * (b[1] * rz - b[2] * ry);
        a[1] += 0.5 * (b[2] * rx - b[0] * rz);
        a[2] += 0.5 * (b[0] * ry - b[1] * rx);
    }
    if (e_out3) { e_out3[0] = e[0]; e_out3[1] = e[1]; e_out3[2] = e[2]; }
    if (b_out3) { b_out3[0] = b[0]; b_out3[1] = b[1]; b_out3[2] = b[2]; }
    if (a_out3) { a_out3[0] = a[0]; a_out3[1] = a[1]; a_out3[2] = a[2]; }
    return AIM_OK;
}

int32_t aim_wfn_freq_response_1rdm_count(const aim_wfn *wfn)
{
    return wfn ? wfn->n_freq1 : -1;
}

int32_t aim_wfn_get_freq_response_1rdm(
    const aim_wfn *wfn, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out)
{
    if (!wfn) return AIM_ERR_ARG;
    return aim_wfx_freq_rdm_fetch(wfn->freq1_blocks, wfn->n_freq1, 0, index, meta_out, capacity, re_out, im_out);
}

int32_t aim_wfn_freq_response_2rdm_count(const aim_wfn *wfn)
{
    return wfn ? wfn->n_freq2 : -1;
}

int32_t aim_wfn_get_freq_response_2rdm(
    const aim_wfn *wfn, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out)
{
    if (!wfn) return AIM_ERR_ARG;
    return aim_wfx_freq_rdm_fetch(wfn->freq2_blocks, wfn->n_freq2, 1, index, meta_out, capacity, re_out, im_out);
}

int32_t aim_wfx_4c_density_freq_response_1rdm_count(const aim_wfx_4c_density *density)
{
    return density ? density->n_freq1 : -1;
}

int32_t aim_wfx_4c_density_get_freq_response_1rdm(
    const aim_wfx_4c_density *density, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out)
{
    if (!density) return AIM_ERR_ARG;
    return aim_wfx_freq_rdm_fetch(
        density->freq1_blocks, density->n_freq1, 0, index, meta_out, capacity, re_out, im_out);
}

int32_t aim_wfx_4c_density_freq_response_2rdm_count(const aim_wfx_4c_density *density)
{
    return density ? density->n_freq2 : -1;
}

int32_t aim_wfx_4c_density_get_freq_response_2rdm(
    const aim_wfx_4c_density *density, int32_t index, aim_freq_response_meta *meta_out,
    int32_t capacity, double *re_out, double *im_out)
{
    if (!density) return AIM_ERR_ARG;
    return aim_wfx_freq_rdm_fetch(
        density->freq2_blocks, density->n_freq2, 1, index, meta_out, capacity, re_out, im_out);
}

int32_t aim_wfn_get_frame_meta(
    const aim_wfn *wfn, aim_wfx_frame_meta *meta_out, double *vel_out3n)
{
    if (!wfn || !meta_out) return AIM_ERR_ARG;
    meta_out->frame_index = wfn->em_frame_index;
    meta_out->time_step_index = wfn->em_time_step_index;
    meta_out->time_au = wfn->em_time_au;
    meta_out->has_nuclear_velocities = wfn->nuclear_vel != NULL;
    meta_out->has_external_field = wfn->has_ext_field_frame;
    if (vel_out3n && wfn->n_atoms > 0) {
        size_t n_vel = 3u * (size_t)wfn->n_atoms;
        if (wfn->nuclear_vel) memcpy(vel_out3n, wfn->nuclear_vel, n_vel * sizeof(double));
        else memset(vel_out3n, 0, n_vel * sizeof(double));
    }
    return AIM_OK;
}

int32_t aim_wfn_set_nuclear_velocities(aim_wfn *wfn, const double *vel_3n)
{
    if (!wfn || wfn->n_atoms < 1) return AIM_ERR_ARG;
    if (!vel_3n) {
        free(wfn->nuclear_vel);
        wfn->nuclear_vel = NULL;
        return AIM_OK;
    }
    size_t n_vel = 3u * (size_t)wfn->n_atoms;
    if (!aim_all_finite(vel_3n, n_vel)) return AIM_ERR_ARG;
    double *copy = (double *)malloc(n_vel * sizeof(double));
    if (!copy) return AIM_ERR_NOMEM;
    memcpy(copy, vel_3n, n_vel * sizeof(double));
    free(wfn->nuclear_vel);
    wfn->nuclear_vel = copy;
    return AIM_OK;
}

int32_t aim_wfx_frame_count(const char *wfx_path, int32_t *status_out)
{
    if (status_out) *status_out = AIM_OK;
    size_t len = 0;
    char *buf = aim_wfx_read_entire_file(wfx_path, &len, status_out);
    if (!buf) return -1;
    (void)len;
    if (!strstr(buf, "<Number of Nuclei>") || !aim_wfx_is_complete(buf)) {
        free(buf);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return -1;
    }
    int32_t count = 1;
    if (aim_wfx_has_frames(buf)) {
        int32_t rc = aim_wfx_collect_frames(buf, NULL, NULL, NULL, NULL, &count);
        if (rc != AIM_OK) {
            free(buf);
            if (status_out) *status_out = rc;
            return -1;
        }
    }
    free(buf);
    return count;
}

aim_wfn *aim_wfx_load_frame(
    const char *wfx_path, int32_t frame_index, aim_wfx_frame_meta *meta_out, int32_t *status_out)
{
    if (status_out) *status_out = AIM_OK;
    if (frame_index < 0) {
        if (status_out) *status_out = AIM_ERR_RANGE;
        return NULL;
    }
    size_t len = 0;
    char *buf = aim_wfx_read_entire_file(wfx_path, &len, status_out);
    if (!buf) return NULL;
    aim_wfn *wfn = aim_wfn_load_buffer_selected(
        buf, len, NULL, NULL, NULL, 0, 0, frame_index, meta_out, status_out);
    free(buf);
    return wfn;
}

int32_t aim_wfx_4c_frame_count(const char *wfx_path, int32_t *status_out)
{
    if (status_out) *status_out = AIM_OK;
    size_t len = 0;
    char *buf = aim_wfx_read_entire_file(wfx_path, &len, status_out);
    if (!buf) return -1;
    (void)len;
    if (!aim_wfx_is_four_component(buf) &&
        !(strstr(buf, "<Quaternion Kramers Spinor Basis>") != NULL &&
          strstr(buf, "<Small Component Primitive Count>") != NULL)) {
        free(buf);
        if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
        return -1;
    }
    if (!aim_wfx_is_complete(buf)) {
        free(buf);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return -1;
    }
    int32_t count = 1;
    if (aim_wfx_has_frames(buf)) {
        int32_t rc = aim_wfx_collect_frames(buf, NULL, NULL, NULL, NULL, &count);
        if (rc != AIM_OK) {
            free(buf);
            if (status_out) *status_out = rc;
            return -1;
        }
    }
    free(buf);
    return count;
}

aim_wfx_4c_density *aim_wfx_4c_load_frame(
    const char *wfx_path, int32_t frame_index, int32_t wfx_state, const char *density_kind,
    aim_wfx_frame_meta *meta_out, int32_t *status_out)
{
    if (status_out) *status_out = AIM_OK;
    if (!wfx_path || wfx_state < 1 || !density_kind || !*density_kind || strlen(density_kind) >= 64) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    if (frame_index < 0) {
        if (status_out) *status_out = AIM_ERR_RANGE;
        return NULL;
    }
    for (const char *p = density_kind; *p; ++p) {
        if (isspace((unsigned char)*p) || *p == '<' || *p == '>') {
            if (status_out) *status_out = AIM_ERR_ARG;
            return NULL;
        }
    }
    size_t len = 0;
    char *buf = aim_wfx_read_entire_file(wfx_path, &len, status_out);
    if (!buf) return NULL;
    aim_wfx_4c_density *density = aim_wfx_4c_load_buffer_frame(
        buf, len, frame_index, wfx_state, density_kind, meta_out, status_out);
    free(buf);
    return density;
}

/* Frame coordinates and orbital populations may change. The nuclear identities and
 * ordered primitive basis must agree so the coefficient columns keep their meaning. */
static int32_t aim_wfx_compare_frame_basis(const char *base, const char *frame)
{
    int32_t nat[2], npr[2];
    const char *docs[] = {base, frame};
    const char *charge[2], *center[2], *type[2], *lxyz[2], *exponent[2];
    for (int d = 0; d < 2; ++d) {
        if (!aim_block_ints(docs[d], "<Number of Nuclei>", "</Number of Nuclei>", 1, &nat[d]) ||
            !aim_block_ints(docs[d], "<Number of Primitives>", "</Number of Primitives>", 1, &npr[d]) ||
            nat[d] <= 0 || npr[d] <= 0) return AIM_ERR_PARSE;
        charge[d] = aim_find_xml_tag(docs[d], "<Nuclear Charges>");
        center[d] = aim_find_xml_tag(docs[d], "<Primitive Centers>");
        type[d] = aim_find_xml_tag(docs[d], "<Primitive Types>");
        lxyz[d] = aim_find_xml_tag(docs[d], "<Primitive Exponents Lx Ly Lz>");
        exponent[d] = aim_find_xml_tag(docs[d], "<Primitive Exponents>");
        if (!charge[d] || !center[d] || !type[d] || !exponent[d]) return AIM_ERR_PARSE;
    }
    if (nat[0] != nat[1] || npr[0] != npr[1]) return AIM_ERR_ARG;
    for (int32_t a = 0; a < nat[0]; ++a) {
        double z[2];
        if (!aim_read_reals(&charge[0], 1, &z[0]) || !aim_read_reals(&charge[1], 1, &z[1])) return AIM_ERR_PARSE;
        if (z[0] != z[1]) return AIM_ERR_ARG;
    }
    for (int32_t p = 0; p < npr[0]; ++p) {
        double alpha[2];
        int32_t atom[2], powers[2][3];
        for (int d = 0; d < 2; ++d) {
            int32_t keith;
            if (!aim_read_ints(&center[d], 1, &atom[d]) || !aim_read_ints(&type[d], 1, &keith) ||
                !aim_read_reals(&exponent[d], 1, &alpha[d])) return AIM_ERR_PARSE;
            if (lxyz[d]) {
                if (!aim_read_ints(&lxyz[d], 3, powers[d])) return AIM_ERR_PARSE;
            } else if (aim_keith_type_to_lxyz(keith, powers[d]) != AIM_OK) return AIM_ERR_PARSE;
        }
        if (atom[0] != atom[1] || alpha[0] != alpha[1] ||
            memcmp(powers[0], powers[1], sizeof(powers[0])) != 0) return AIM_ERR_ARG;
    }
    for (int d = 0; d < 2; ++d) {
        if (!aim_expect(&charge[d], "</Nuclear Charges>") || !aim_expect(&center[d], "</Primitive Centers>") ||
            !aim_expect(&type[d], "</Primitive Types>") || !aim_expect(&exponent[d], "</Primitive Exponents>") ||
            (lxyz[d] && !aim_expect(&lxyz[d], "</Primitive Exponents Lx Ly Lz>"))) return AIM_ERR_PARSE;
    }
    return AIM_OK;
}

static int32_t aim_wfx_append_frame_file(const char *path, const aim_wfn *frame, const aim_wfx_frame_meta *meta)
{
    char *original = NULL, *first_frame = NULL, *stage = NULL, *snapshot = NULL;
    const char *wrapper_end = NULL, *count_open = NULL, *count_end = NULL;
    size_t original_len = 0, snapshot_len = 0;
    int32_t rc = AIM_OK, frame_count = 0;
    FILE *probe = fopen(path, "rb");
    if (probe) {
        fclose(probe);
        original = aim_wfx_read_raw_file_buf(path, &original_len, &rc);
        if (!original) goto done;
        if (strlen(original) != original_len || !strstr(original, "<Number of Nuclei>") ||
            !aim_wfx_is_complete(original)) { rc = AIM_ERR_PARSE; goto done; }
        if (aim_wfx_is_four_component(original)) { rc = AIM_ERR_UNSUPPORTED; goto done; }
        if (aim_wfx_has_frames(original)) {
            const char *sec_end = NULL;
            rc = aim_wfx_collect_frames(original, NULL, NULL, NULL, &sec_end, &frame_count);
            if (rc != AIM_OK) goto done;
            if (!sec_end) { rc = AIM_ERR_UNSUPPORTED; goto done; }
            if (frame_count == INT32_MAX) { rc = AIM_ERR_RANGE; goto done; }
            wrapper_end = sec_end - strlen("</Time-Dependent Wavefunction Frames>");
            size_t first_len = 0;
            rc = aim_wfx_materialize_frame(original, original_len, 0, &first_frame, &first_len, NULL, NULL);
            if (rc != AIM_OK) goto done;
        } else {
            aim_wfn *base = aim_wfn_load_buffer_selected(original, original_len, NULL, NULL, NULL, 0, 0, 0, NULL, &rc);
            if (!base) goto done;
            aim_wfn_destroy(base);
            frame_count = 1;
        }
    } else if (errno != ENOENT) {
        return AIM_ERR_IO;
    }

    rc = aim_h5_reserve_sibling(path, ".wfx", &stage);
    if (rc != AIM_OK) goto done;
    aim_wfn record = *frame;
    if (meta) {
        record.em_time_au = meta->time_au;
        record.em_time_step_index = meta->time_step_index;
        if (meta->has_external_field) record.has_ext_field_frame = 1;
    } else if (!record.em_time_step_index) {
        record.em_time_step_index = frame_count;
    }
    rc = aim_wfn_write_wfx3(&record, stage);
    if (rc != AIM_OK) goto done;
    snapshot = aim_wfx_read_raw_file_buf(stage, &snapshot_len, &rc);
    if (!snapshot) goto done;
    char *end_of_record = strstr(snapshot, "<End of WFX File>");
    if (!end_of_record) { rc = AIM_ERR_PARSE; goto done; }
    *end_of_record = '\0';

    if (original) {
        rc = aim_wfx_compare_frame_basis(first_frame ? first_frame : original, snapshot);
        if (rc != AIM_OK) goto done;
    }
    if (wrapper_end && (count_open = strstr(original, "<Number of Frames>")) != NULL) {
        count_end = strstr(count_open, "</Number of Frames>");
        if (!count_end || count_end >= wrapper_end) { rc = AIM_ERR_PARSE; goto done; }
        count_end += strlen("</Number of Frames>");
    }

    FILE *out = fopen(stage, "wb");
    if (!out) { rc = AIM_ERR_IO; goto done; }
    if (wrapper_end) {
        const char *tail = original;
        if (count_open) {
            size_t n = (size_t)(count_open - original);
            if (fwrite(original, 1, n, out) != n) rc = AIM_ERR_IO;
            fprintf(out, "<Number of Frames>\n %d\n</Number of Frames>", frame_count + 1);
            tail = count_end;
        }
        size_t n = (size_t)(wrapper_end - tail);
        if (fwrite(tail, 1, n, out) != n) rc = AIM_ERR_IO;
    } else {
        const char *header = original ? original : snapshot;
        const char *end = strstr(header, "<End of WFX File>");
        size_t n = end ? (size_t)(end - header) : strlen(header);
        if (fwrite(header, 1, n, out) != n) rc = AIM_ERR_IO;
        fprintf(out, "\n<Time-Dependent Wavefunction Frames>\n<Number of Frames>\n %d\n</Number of Frames>\n",
                frame_count + 1);
        /* The shared WFX header is the first frame, including the original pair and spin data. */
        fputs("<Frame>\n</Frame>\n", out);
    }
    if (original) {
        size_t n = (size_t)(end_of_record - snapshot);
        fputs("<Frame>\n<AIM Full Frame>\n 1\n</AIM Full Frame>\n", out);
        if (fwrite(snapshot, 1, n, out) != n) rc = AIM_ERR_IO;
        fputs("</Frame>\n", out);
    }
    if (wrapper_end) {
        size_t n = original_len - (size_t)(wrapper_end - original);
        if (fwrite(wrapper_end, 1, n, out) != n) rc = AIM_ERR_IO;
        if (!strstr(wrapper_end, "<End of WFX File>")) fputs("\n<End of WFX File>\n", out);
    } else {
        fputs("</Time-Dependent Wavefunction Frames>\n<End of WFX File>\n", out);
    }
    if (ferror(out)) rc = AIM_ERR_IO;
    if (fclose(out) != 0) rc = AIM_ERR_IO;
    if (rc == AIM_OK) rc = aim_h5_replace_file(stage, path);

done:
    if (stage && rc != AIM_OK) remove(stage);
    free(stage); free(original); free(snapshot); free(first_frame);
    return rc;
}

int32_t aim_wfx_append_frame(const char *path, const aim_wfn *frame, const aim_wfx_frame_meta *meta)
{
    if (!path || !frame || (meta && !isfinite(meta->time_au))) return AIM_ERR_ARG;
    aim_h5_io_lock();
    int32_t rc = aim_wfx_append_frame_file(path, frame, meta);
    aim_h5_io_unlock();
    return rc;
}
