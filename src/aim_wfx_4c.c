/*
 * aim_wfx_4c.c — 4-Component Relativistic Spinor Basis, <KRDM>/<K2RDM> & Evaluators
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_wfx_internal.h"
#include <errno.h>

static int aim_wfx_4c_ascii_contains_range(const char *text, const char *end, const char *needle)
{
    if (!text || !end || !needle || !*needle || end < text) return 0;
    for (const unsigned char *p = (const unsigned char *)text; (const char *)p < end; ++p) {
        const unsigned char *a = p;
        const unsigned char *b = (const unsigned char *)needle;
        while ((const char *)a < end && *b) {
            unsigned char ca = *a, cb = *b;
            if (ca >= (unsigned char)'a' && ca <= (unsigned char)'z') ca -= (unsigned char)('a' - 'A');
            if (cb >= (unsigned char)'a' && cb <= (unsigned char)'z') cb -= (unsigned char)('a' - 'A');
            if (ca != cb) break;
            ++a;
            ++b;
        }
        if (!*b) return 1;
    }
    return 0;
}

static int aim_wfx_4c_has_time_dependent_text(const char *text)
{
    static const char *const markers[] = {
        "RT-TD", "RT TD", "TDDFT", "TDHF", "REAL-TIME", "REAL TIME", "TIME-DEPENDENT", "TIME DEPENDENT"
    };
    if (!text) return 0;
    const char *end = text + strlen(text);
    for (size_t i = 0; i < sizeof(markers) / sizeof(markers[0]); ++i)
        if (aim_wfx_4c_ascii_contains_range(text, end, markers[i])) return 1;
    return 0;
}

static int aim_wfx_4c_model_has_time_dependent_text(const char *buf)
{
    static const char *const markers[] = {
        "RT-TD", "RT TD", "TDDFT", "TDHF", "REAL-TIME", "REAL TIME", "TIME-DEPENDENT", "TIME DEPENDENT"
    };
    const char *begin = NULL, *end = NULL;
    const int found = buf ? aim_wfx_unique_block(buf, NULL, "Model", &begin, &end) : 0;
    /* The selected/materialized WFX uses one Model value. An ambiguous or malformed value is not evidence of a
     * static model, so keep the static-field exception closed when the normal model reader would pick arbitrarily. */
    if (found < 0) return 1;
    if (found == 0) return 0;
    for (size_t i = 0; i < sizeof(markers) / sizeof(markers[0]); ++i)
        if (aim_wfx_4c_ascii_contains_range(begin, end, markers[i])) return 1;
    return 0;
}

static int aim_wfx_4c_density_has_time_dependent_source_marker(
    const aim_wfx_4c_density *density, const char *buf)
{
    if (!density) return 0;
    /* density_kind is this parsed density's actual selected WFX kind, not a file-wide scan. The public enum
     * distinguishes expectation, relaxed-response, and primary-orbital densities but has no real-time value;
     * temporal provenance comes from the selected state's method/producer/label or selected Model value. */
    if (aim_wfx_4c_has_time_dependent_text(density->density_kind) ||
        aim_wfx_4c_has_time_dependent_text(density->state_identity.method) ||
        aim_wfx_4c_has_time_dependent_text(density->state_identity.producer) ||
        aim_wfx_4c_has_time_dependent_text(density->state_identity.state_label)) return 1;
    return aim_wfx_4c_model_has_time_dependent_text(buf);
}

static int aim_wfx_4c_prim_sort_cmp(const void *pa, const void *pb)
{
    const aim_wfx_4c_prim_sort *a = (const aim_wfx_4c_prim_sort *)pa;
    const aim_wfx_4c_prim_sort *b = (const aim_wfx_4c_prim_sort *)pb;
    for (int k = 0; k < 3; ++k) {
        if (a->center[k] < b->center[k]) return -1;
        if (a->center[k] > b->center[k]) return 1;
    }
    if (a->alpha > b->alpha) return -1;
    if (a->alpha < b->alpha) return 1;
    if (a->small != b->small) return (a->small < b->small) ? -1 : 1;
    return (a->orig_idx < b->orig_idx) ? -1 : (a->orig_idx > b->orig_idx ? 1 : 0);
}

static int aim_wfx_4c_cmp_i32(const void *pa, const void *pb)
{
    int32_t a = *(const int32_t *)pa;
    int32_t b = *(const int32_t *)pb;
    return (a < b) ? -1 : (a > b ? 1 : 0);
}

AIM_INTERNAL int aim_wfx_4c_mul_size(size_t a, size_t b, size_t *out)
{
    if (!out || (a != 0 && b > SIZE_MAX / a)) return 0;
    *out = a * b;
    return 1;
}

int32_t aim_wfx_4c_density_external_charge_self_energy(
    const aim_wfx_4c_density *density, double *energy_out, int32_t *n_external_out)
{
    if (!density || !energy_out || !density->atomic_Z || !density->atom_xyz) return AIM_ERR_ARG;
    double kept = 0.0;
    return aim_center_repulsion(density->n_atoms, density->atomic_Z, density->atom_xyz, density->center_role, &kept,
                                energy_out, n_external_out);
}

int32_t aim_wfx_4c_density_get_real_nuclear_charges(
    const aim_wfx_4c_density *density, int32_t *n_centers_out, const double **charges_out)
{
    if (!density || !n_centers_out || !charges_out) return AIM_ERR_ARG;
    if (density->real_n_atoms <= 0 || !density->real_atomic_Z) return AIM_ERR_UNSUPPORTED;
    *n_centers_out = density->real_n_atoms;
    *charges_out = density->real_atomic_Z;
    return AIM_OK;
}

static void aim_wfx_4c_destroy_members(aim_wfx_4c_density *density)
{
    if (!density) return;
    free(density->atomic_Z);
    free(density->nuclear_zeta);
    free(density->center_role);
    free(density->native_sc_charges);
    free(density->native_term_names);
    free(density->native_term_values);
    free(density->real_atomic_Z);
    free(density->atom_xyz);
    free(density->real_atom_xyz);
    free(density->real_atom_map);
    free(density->terms);
    free(density->l_re); free(density->l_im); free(density->s_re); free(density->s_im);
    free(density->d_re); free(density->d_im);
    free(density->k2_act_spinors);
    free(density->k2_re); free(density->k2_im);
    free(density->k2_cum_re); free(density->k2_cum_im);
    free(density->active_spinors);
    free(density->nz_ai_p); free(density->nz_ai_q);
    free(density->nz_c_off);
    free(density->nz_c_ai);
    free(density->nz_c_re); free(density->nz_c_im);
    free(density->nz_p); free(density->nz_q);
    free(density->nz_re); free(density->nz_im);
    free(density->prim_comp_base);
    free(density->shell_off);
    free(density->prim_cmax);
    free(density->sh_chunk_off);
    free(density->chunk_prim_off);
    free(density->chunk_comp_base);
    free(density->chunk_act_off);
    free(density->chunk_data_off);
    free(density->chunk_ai);
    free(density->chunk_c_re);
    free(density->chunk_c_im);
    free(density->chunk_row_re_max);
    free(density->chunk_row_im_max);
    free(density->shell_active);
    free(density->chunk_sp_mask);
    free(density->j0_slot_mu);
    free(density->j0_sh_lmax);
    free(density->j0_sh_eg);
    free(density->j0_sh_comp);
    free(density->j0_l_runs);
    free(density->j0_s_runs);
    free(density->j0_l_lxyz);
    free(density->j0_s_lxyz);
    free(density->j0_sh_slot_range);
    free(density->j0_eg_meta);
    free(density->j0_vec_l);
    free(density->j0_vec_s);
    free(density->j0_vec_l_T);
    free(density->j0_vec_s_T);
    free(density->j0_ctr_xyz);
    free(density->j0_eg_cid);
    free(density->j0_eg_alpha);
    free(density->j0_ctr_lmax);
    free(density->j0_rad_off);
    free(density->j0_rad_eg);
    free(density->j0_rad_w0);
    free(density->j0_rad_w1);
    free(density->j0_gl_cid);
    free(density->j0_gs_cid);
    free(density->j0_gl_rad);
    free(density->j0_gs_rad);
    free(density->j0_gl_lxyz);
    free(density->j0_gs_lxyz);
    free(density->j0_gvec_l_T);
    free(density->j0_gvec_s_T);
    density->j0_grp_ready = 0;
    free(density->prim_log_cmax);
    free(density->em_pulse_modes);
    free(density->nuclear_vel);
    aim_freq_rdm_blocks_free(density->freq1_blocks, density->n_freq1);
    aim_freq_rdm_blocks_free(density->freq2_blocks, density->n_freq2);
    free(density);
}

static int aim_wfx_4c_read_int_tag(const char *buf, const char *open, const char *close, int32_t *value)
{
    const char *p = aim_find_xml_tag(buf, open);
    if (!p || !value) return 0;
    while (*p && isspace((unsigned char)*p)) ++p;
    errno = 0;
    char *end = NULL;
    long n = strtol(p, &end, 10);
    const char *cursor = end;
    if (end == p || errno == ERANGE || n < INT32_MIN || n > INT32_MAX || !aim_expect(&cursor, close)) {
        return 0;
    }
    const char *again = strstr(cursor, open);
    if (again) return 0;
    *value = (int32_t)n;
    return 1;
}

static int aim_wfx_4c_read_optional_scf_convergence(const char *buf, double *value)
{
    static const char open[] = "<AIM SCF Density Convergence>";
    static const char close[] = "</AIM SCF Density Convergence>";
    if (!buf || !value) return 0;
    *value = 0.0;
    const char *p = aim_find_xml_tag(buf, open);
    if (!p) return 1;
    if (!aim_read_reals(&p, 1, value) || !aim_expect(&p, close) || !isfinite(*value) || !(*value > 0.0) ||
        strstr(p, open)) return 0;
    return 1;
}

static int aim_wfx_4c_skip_reals(const char **pp, size_t n)
{
    const char *p = pp ? *pp : NULL;
    if (!p) return 0;
    for (size_t i = 0; i < n; ++i) {
        while (*p && isspace((unsigned char)*p)) ++p;
        if (!*p || *p == '<') return 0;
        char *e = NULL;
        double v = aim_strtod_fortran(p, &e);
        if (e == p || !isfinite(v) || (*e && !isspace((unsigned char)*e) && *e != '<' && *e != '+' && *e != '-')) {
            return 0;
        }
        p = e;
    }
    *pp = p;
    return 1;
}

static int aim_wfx_4c_skip_ints(const char **pp, size_t n)
{
    const char *p = pp ? *pp : NULL;
    if (!p) return 0;
    for (size_t i = 0; i < n; ++i) {
        while (*p && isspace((unsigned char)*p)) ++p;
        if (!*p || *p == '<') return 0;
        errno = 0;
        char *e = NULL;
        long v = strtol(p, &e, 10);
        if (e == p || errno == ERANGE || (*e && !isspace((unsigned char)*e) && *e != '<') ||
            v < -2000000000L || v > 2000000000L) return 0;
        p = e;
    }
    *pp = p;
    return 1;
}

AIM_INTERNAL int aim_wfx_4c_read_span_reals(const char *begin, const char *end, const char *tag, size_t n, double *out)
{
    char open[96], close[96];
    if (!begin || !end || !tag || snprintf(open, sizeof(open), "<%s>", tag) >= (int)sizeof(open) ||
        snprintf(close, sizeof(close), "</%s>", tag) >= (int)sizeof(close)) return 0;
    const char *p = strstr(begin, open);
    if (!p || p >= end) return 0;
    p += strlen(open);
    const char *stop = strstr(p, close);
    if (!stop || stop >= end) return 0;
    const char *duplicate = strstr(stop + strlen(close), open);
    if (duplicate && duplicate < end) return 0;
    int ok = out ? aim_read_reals(&p, n, out) : aim_wfx_4c_skip_reals(&p, n);
    return ok && aim_expect(&p, close) && p <= end;
}

static int aim_wfx_4c_validate_block(const char *buf, const char *open, const char *close,
                                       size_t n, int real_values)
{
    const char *p = aim_find_xml_tag(buf, open);
    if (!p) return 0;
    const char *end = strstr(p, close);
    if (!end || strstr(end + strlen(close), open)) return 0;
    int ok = real_values ? aim_wfx_4c_skip_reals(&p, n) : aim_wfx_4c_skip_ints(&p, n);
    return ok && aim_expect(&p, close);
}

AIM_INTERNAL int aim_wfx_4c_read_token(const char **pp, const char *end, char *out, size_t cap)
{
    if (!pp || !*pp || !end || !out || cap < 2) return 0;
    const char *p = *pp;
    while (p < end && isspace((unsigned char)*p)) ++p;
    const char *first = p;
    while (p < end && !isspace((unsigned char)*p)) ++p;
    size_t n = (size_t)(p - first);
    if (n == 0 || n >= cap) return 0;
    memcpy(out, first, n);
    out[n] = '\0';
    *pp = p;
    return 1;
}

static int aim_wfx_4c_parse_positive_token(const char *token, int32_t *out)
{
    if (!token || !*token || !out) return 0;
    errno = 0;
    char *end = NULL;
    long value = strtol(token, &end, 10);
    if (end == token || *end || errno == ERANGE || value < 1 || value > INT32_MAX) return 0;
    *out = (int32_t)value;
    return 1;
}

static int aim_wfx_4c_rdm_header(const char *header, const char *close, int32_t *state,
                                 char kind[64], int32_t *dimension, const char **body)
{
    while (header < close && isspace((unsigned char)*header)) ++header;
    const char *line_end = memchr(header, '\n', (size_t)(close - header));
    char state_token[32], dimension_token[32];
    if (!line_end || !aim_wfx_4c_read_token(&header, line_end, state_token, sizeof(state_token)) ||
        !aim_wfx_4c_read_token(&header, line_end, kind, 64) ||
        !aim_wfx_4c_read_token(&header, line_end, dimension_token, sizeof(dimension_token))) return 0;
    while (header < line_end && isspace((unsigned char)*header)) ++header;
    *body = line_end + 1;
    return header == line_end && aim_wfx_4c_parse_positive_token(state_token, state) &&
           aim_wfx_4c_parse_positive_token(dimension_token, dimension);
}

static int aim_wfx_4c_pair_kind_matches(const char *pair_kind, const char *density_kind)
{
    /* a coupled-cluster 1-RDM belongs to the pair block of its own kind and to none else: its kind names UNRELAXED, but the
     * pair of a CI or MCSCF state is not the pair of that density, and a coupled-cluster pair is nobody else's */
    const int32_t density = aim_wfx_density_kind_from_token(density_kind);
    const int32_t pair = aim_wfx_density_kind_from_token(pair_kind);
    if (aim_wfx_density_kind_is_coupled_cluster(density) || aim_wfx_density_kind_is_coupled_cluster(pair))
        return density == pair;
    const int unrelaxed = strstr(density_kind, "UNRELAXED") != NULL;
    const int relaxed = !unrelaxed && strstr(density_kind, "RELAXED") != NULL;
    const int pair_unrelaxed = strstr(pair_kind, "UNRELAXED") != NULL;
    return !(relaxed && pair_unrelaxed) &&
           (strstr(pair_kind, density_kind) || (pair_unrelaxed && (unrelaxed || !strcmp(density_kind, "MCSCF"))));
}

static int aim_wfx_4c_density_kind_is_relaxed(const char *density_kind)
{
    if (!density_kind) return 0;
    /* UNRELAXED expectation kinds contain the substring RELAXED. Classify the
     * semantic suffix only after excluding those kinds, so CI pair densities
     * remain eligible for exact K2RDM handling. */
    return strstr(density_kind, "UNRELAXED") == NULL && strstr(density_kind, "RELAXED") != NULL;
}

static int aim_wfx_4c_has_root_one_ci_pair(const char *buf)
{
    const char *section = aim_find_xml_tag(buf, "<Kramers State Specific Active 2-RDMs>");
    if (!section) return 0;
    const char *end = strstr(section, "</Kramers State Specific Active 2-RDMs>");
    const char open[] = "<K2RDM Block>";
    if (!end) return 0;
    const char *p = strstr(section, open);
    while (p && p < end) {
        const char *close = strstr(p + sizeof(open) - 1, "</K2RDM Block>");
        int32_t state, dimension;
        char kind[64];
        const char *body;
        if (!close || close >= end || !aim_wfx_4c_rdm_header(p + sizeof(open) - 1, close, &state,
                                                              kind, &dimension, &body)) return 0;
        if (state == 1 && aim_wfx_4c_pair_kind_matches(kind, "CI_UNRELAXED")) return 1;
        p = strstr(close, open);
    }
    return 0;
}

static int32_t aim_wfx_4c_find_selected_rdm(const char *buf, int32_t *state_io, char kind_io[64],
                                               int32_t n_spinors, const char **body_out, const char **close_out)
{
    const char section_open[] = "<Kramers State Specific Spinor 1-RDMs>";
    const char section_close[] = "</Kramers State Specific Spinor 1-RDMs>";
    const char block_open[] = "<KRDM Block>";
    const char block_close[] = "</KRDM Block>";
    const char *section = strstr(buf, section_open);
    if (!section) return AIM_ERR_UNSUPPORTED;
    const char *end = strstr(section + sizeof(section_open) - 1, section_close);
    if (!end || strstr(end + sizeof(section_close) - 1, section_open)) return AIM_ERR_PARSE;

    size_t n_matrix = 0;
    if (!aim_wfx_4c_mul_size((size_t)n_spinors, (size_t)n_spinors, &n_matrix)) return AIM_ERR_RANGE;
    size_t required_values = 0;
    size_t text_len = strlen(buf);
    if (!aim_wfx_4c_mul_size(n_matrix, 2, &required_values) || required_values > text_len) return AIM_ERR_PARSE;

    const int automatic = (*state_io == 0);
    const int has_pair = automatic && aim_wfx_4c_has_root_one_ci_pair(buf);
    int best = 4, duplicate = 0;
    int32_t selected_state = 0, selected_dimension = 0;
    char selected_kind[64] = "";
    const char *selected_body = NULL, *selected_close = NULL;
    const char *open = strstr(section, block_open);
    while (open && open < end) {
        const char *header = open + sizeof(block_open) - 1;
        const char *close = strstr(header, block_close);
        const char *next = strstr(header, block_open);
        if (!close || close >= end || (next && next < close)) return AIM_ERR_PARSE;
        const char *body;
        char kind_token[64];
        int32_t state, dimension;
        if (!aim_wfx_4c_rdm_header(header, close, &state, kind_token, &dimension, &body))
            return AIM_ERR_PARSE;
        int rank = 3;
        if (state == 1 && strcmp(kind_token, "CI_UNRELAXED") == 0) rank = has_pair ? 0 : 2;
        if (state == 1 && strcmp(kind_token, "ZVEC_RELAXED") == 0) rank = 1;
        if (automatic || (state == *state_io && strcmp(kind_token, kind_io) == 0)) {
            if (rank < best) {
                best = rank;
                selected_state = state;
                selected_dimension = dimension;
                memcpy(selected_kind, kind_token, strlen(kind_token) + 1);
                selected_body = body;
                selected_close = close;
                duplicate = 0;
            } else if (state == selected_state && strcmp(kind_token, selected_kind) == 0) {
                duplicate = 1;
            }
        }
        open = next;
    }
    if (!selected_body) return AIM_ERR_UNSUPPORTED;
    if (duplicate || selected_dimension != n_spinors ||
        !aim_wfx_4c_read_span_reals(selected_body, selected_close, "Real Part", n_matrix, NULL) ||
        !aim_wfx_4c_read_span_reals(selected_body, selected_close, "Imag Part", n_matrix, NULL)) return AIM_ERR_PARSE;
    *state_io = selected_state;
    memcpy(kind_io, selected_kind, strlen(selected_kind) + 1);
    *body_out = selected_body;
    *close_out = selected_close;
    return AIM_OK;
}

static int32_t aim_wfx_4c_parse_selected_rdm(const char *buf, int32_t *state_io, char kind_io[64],
                                               int32_t n_spinors, double electron_count,
                                               double **d_re_out, double **d_im_out, double *trace_out)
{
    const char *body = NULL, *close = NULL;
    int32_t status = aim_wfx_4c_find_selected_rdm(buf, state_io, kind_io, n_spinors, &body, &close);
    if (status != AIM_OK) return status;
    size_t n_matrix = 0;
    if (!aim_wfx_4c_mul_size((size_t)n_spinors, (size_t)n_spinors, &n_matrix) ||
        n_matrix > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *d_re = (double *)calloc(n_matrix, sizeof(double));
    double *d_im = (double *)calloc(n_matrix, sizeof(double));
    if (!d_re || !d_im) { free(d_re); free(d_im); return AIM_ERR_NOMEM; }
    if (!aim_wfx_4c_read_span_reals(body, close, "Real Part", n_matrix, d_re) ||
        !aim_wfx_4c_read_span_reals(body, close, "Imag Part", n_matrix, d_im)) {
        free(d_re); free(d_im);
        return AIM_ERR_PARSE;
    }

    double scale = 1.0, hermiticity = 0.0, trace = 0.0, trace_im = 0.0;
    for (int32_t i = 0; i < n_spinors; ++i) {
        size_t ii = (size_t)i * (size_t)n_spinors + (size_t)i;
        trace += d_re[ii];
        trace_im += d_im[ii];
        for (int32_t j = 0; j < n_spinors; ++j) {
            size_t ij = (size_t)i * (size_t)n_spinors + (size_t)j;
            size_t ji = (size_t)j * (size_t)n_spinors + (size_t)i;
            double magnitude = hypot(d_re[ij], d_im[ij]);
            if (magnitude > scale) scale = magnitude;
            double delta = hypot(d_re[ij] - d_re[ji], d_im[ij] + d_im[ji]);
            if (delta > hermiticity) hermiticity = delta;
        }
    }
    if (!isfinite(scale) || !isfinite(hermiticity) || !isfinite(trace) || !isfinite(trace_im) ||
        hermiticity > 1.0e-12 * scale || fabs(trace_im) > 1.0e-12 * scale ||
        fabs(trace - electron_count) > 1.0e-8 * fmax(1.0, electron_count)) {
        free(d_re); free(d_im);
        return AIM_ERR_PARSE;
    }
    *d_re_out = d_re;
    *d_im_out = d_im;
    *trace_out = trace;
    return AIM_OK;
}

static int32_t aim_wfx_4c_parse_dhf_rdm(const char *buf, int32_t want_state, const char *want_kind,
                                          int32_t n_spinors, double electron_count,
                                          double **d_re_out, double **d_im_out, double *trace_out)
{
    if (want_state != 1 || (strcmp(want_kind, "DHF") != 0 && strcmp(want_kind, "SCF") != 0)) {
        return AIM_ERR_UNSUPPORTED;
    }
    const char outer_open[] = "<Quaternion Kramers Spinor Basis>";
    const char outer_close[] = "</Quaternion Kramers Spinor Basis>";
    const char number_open[] = "<Spinor Number>";
    const char number_close[] = "</Spinor Number>";
    const char *outer = strstr(buf, outer_open);
    if (!outer) return AIM_ERR_UNSUPPORTED;
    const char *begin = outer + sizeof(outer_open) - 1;
    const char *end = strstr(begin, outer_close);
    if (!end) return AIM_ERR_PARSE;

    size_t n_matrix = 0;
    if (!aim_wfx_4c_mul_size((size_t)n_spinors, (size_t)n_spinors, &n_matrix) ||
        n_matrix > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    double *d_re = (double *)calloc(n_matrix, sizeof(double));
    double *d_im = (double *)calloc(n_matrix, sizeof(double));
    if (!d_re || !d_im) { free(d_re); free(d_im); return AIM_ERR_NOMEM; }

    double trace = 0.0;
    const char *cursor = begin;
    for (int32_t s = 0; s < n_spinors; ++s) {
        const char *num = strstr(cursor, number_open);
        if (!num || num >= end) { free(d_re); free(d_im); return AIM_ERR_PARSE; }
        const char *num_end = strstr(num + sizeof(number_open) - 1, number_close);
        if (!num_end || num_end >= end) { free(d_re); free(d_im); return AIM_ERR_PARSE; }
        const char *p = num_end + sizeof(number_close) - 1;
        while (p < end && isspace((unsigned char)*p)) ++p;
        const char *line_end = memchr(p, '\n', (size_t)(end - p));
        if (!line_end) line_end = end;
        char tok[64];
        const char *lp = p;
        for (int k = 0; k < 3; ++k) {
            if (!aim_wfx_4c_read_token(&lp, line_end, tok, sizeof(tok))) {
                free(d_re); free(d_im); return AIM_ERR_PARSE;
            }
        }
        if (!aim_wfx_4c_read_token(&lp, line_end, tok, sizeof(tok))) {
            free(d_re); free(d_im); return AIM_ERR_PARSE;
        }
        char *eptr = NULL;
        double occ = aim_strtod_fortran(tok, &eptr);
        if (eptr == tok || *eptr || !isfinite(occ) || occ < 0.0 || occ > 1.0) {
            free(d_re); free(d_im); return AIM_ERR_PARSE;
        }
        if (fabs(occ) > 0.0) {
            d_re[(size_t)s * (size_t)n_spinors + (size_t)s] = occ;
            trace += occ;
        }
        cursor = line_end < end ? line_end + 1 : end;
    }
    if (fabs(trace - electron_count) > 1e-8 * fmax(1.0, electron_count)) {
        free(d_re); free(d_im); return AIM_ERR_PARSE;
    }
    *d_re_out = d_re;
    *d_im_out = d_im;
    *trace_out = trace;
    return AIM_OK;
}

static int32_t aim_wfx_4c_parse_cosci_identity(const char *buf, int32_t wfx_state, const char *kind,
                                                 int32_t *root_out, int32_t *symmetry_out)
{
    const char *open = "<COSCI TRDM Density Provenance>";
    const char *close = "</COSCI TRDM Density Provenance>";
    const char *section = strstr(buf, open);
    *root_out = 0;
    *symmetry_out = 0;
    if (!section) return AIM_OK;
    const char *end = strstr(section + strlen(open), close);
    if (!end || strstr(end + strlen(close), open)) return AIM_ERR_PARSE;

    int32_t stored_state = 0, root = 0, symmetry = 0;
    int have_kind = 0, have_state = 0, have_root = 0, have_symmetry = 0, matched_kind = 0;
    const char *p = section + strlen(open);
    while (p < end) {
        while (p < end && isspace((unsigned char)*p)) ++p;
        if (p >= end) break;
        const char *line_end = memchr(p, '\n', (size_t)(end - p));
        if (!line_end) line_end = end;
        char key[64], value[128];
        const char *cursor = p;
        if (!aim_wfx_4c_read_token(&cursor, line_end, key, sizeof(key))) return AIM_ERR_PARSE;
        if (strcmp(key, "density_kind") == 0 || strcmp(key, "wfx_state") == 0 ||
            strcmp(key, "state_root") == 0 || strcmp(key, "state_symmetry") == 0) {
            if (!aim_wfx_4c_read_token(&cursor, line_end, value, sizeof(value))) return AIM_ERR_PARSE;
        } else {
            p = line_end < end ? line_end + 1 : end;
            continue;
        }
        while (cursor < line_end && isspace((unsigned char)*cursor)) ++cursor;
        if (cursor < line_end) return AIM_ERR_PARSE;
        if (strcmp(key, "density_kind") == 0) {
            if (have_kind++) return AIM_ERR_PARSE;
            matched_kind = (strcmp(value, kind) == 0);
        } else if (strcmp(key, "wfx_state") == 0) {
            if (have_state++ || !aim_wfx_4c_parse_positive_token(value, &stored_state)) return AIM_ERR_PARSE;
        } else if (strcmp(key, "state_root") == 0) {
            if (have_root++ || !aim_wfx_4c_parse_positive_token(value, &root)) return AIM_ERR_PARSE;
        } else if (strcmp(key, "state_symmetry") == 0) {
            if (have_symmetry++ || !aim_wfx_4c_parse_positive_token(value, &symmetry)) return AIM_ERR_PARSE;
        }
        p = line_end < end ? line_end + 1 : end;
    }
    if (matched_kind) {
        if (!have_state || !have_root || !have_symmetry || stored_state != wfx_state) return AIM_ERR_PARSE;
        *root_out = root;
        *symmetry_out = symmetry;
    }
    return AIM_OK;
}

/* Host description of the native SCF operator and its energy terms. A record is read whole or the density is refused,
 * with aim_last_error_detail naming the block: a record that is skipped reads as an operator the host never described
 * (B34). A well-formed small-small model that this version does not know leaves the operator unknown, never another one. */
static int32_t aim_wfx_4c_parse_native_operator(const char *buf, aim_wfx_4c_density *density)
{
    const char *p = NULL, *e = NULL;
    int found;
    int32_t rc;
    density->native_op_has_classes = 0;
    for (int i = 0; i < 4; ++i) density->native_op_classes[i] = -1;
    found = aim_wfx_unique_block(buf, NULL, "AIM Two-Electron Integral Classes", &p, &e);
    if (found < 0) return AIM_ERR_PARSE;
    if (found) {
        int32_t cls[4];
        rc = aim_wfx_parse_integral_classes(p, e, cls);
        if (rc != AIM_OK) return rc;
        memcpy(density->native_op_classes, cls, sizeof(cls));
        density->native_op_has_classes = 1;
    }
    density->native_ss_model[0] = '\0';
    found = aim_wfx_unique_block(buf, NULL, "AIM Small-Small Model", &p, &e);
    if (found < 0) return AIM_ERR_PARSE;
    if (found) {
        char tok[32];
        rc = aim_wfx_parse_ss_model(p, e, tok);
        if (rc != AIM_OK) return rc;
        if (strcmp(tok, "NONE") == 0 || strcmp(tok, "LVCORR_TABULATED") == 0 ||
            strcmp(tok, "LVCORR_MULLIKEN") == 0 || strcmp(tok, "ONECAP") == 0) {
            (void)snprintf(density->native_ss_model, sizeof(density->native_ss_model), "%s", tok);
        }
    }
    density->native_has_ss_model_energy = 0;
    density->native_ss_model_energy = NAN;
    found = aim_wfx_unique_block(buf, NULL, "AIM Small-Small Model Energy Hartree", &p, &e);
    if (found < 0) return AIM_ERR_PARSE;
    if (found) {
        double v = NAN;
        rc = aim_wfx_parse_single_real("AIM Small-Small Model Energy Hartree", p, e, &v);
        if (rc != AIM_OK) return rc;
        density->native_ss_model_energy = v;
        density->native_has_ss_model_energy = 1;
    }
    memset(&density->native_4c_operator, 0, sizeof(density->native_4c_operator));
    density->native_4c_operator.root_index_base = -1;
    found = aim_wfx_unique_block(buf, NULL, "AIM Native 4C Operator Metadata", &p, &e);
    if (found < 0) return AIM_ERR_PARSE;
    if (found) {
        rc = aim_wfx_parse_native_4c_operator_metadata(p, e, &density->native_4c_operator);
        if (rc != AIM_OK) return rc;
    }
    density->native_two_electron_approximation_present =
        strstr(buf, "<AIM Two-Electron Approximation>") != NULL;
    free(density->native_sc_charges);
    density->native_sc_charges = NULL;
    found = aim_wfx_unique_block(buf, NULL, "AIM Small Component Atomic Charges", &p, &e);
    if (found < 0) return AIM_ERR_PARSE;
    if (found && density->n_atoms > 0) {
        double *q_sc = (double *)calloc((size_t)density->n_atoms, sizeof(double));
        if (!q_sc) return AIM_ERR_NOMEM;
        rc = aim_wfx_parse_real_list("AIM Small Component Atomic Charges", p, e, (size_t)density->n_atoms, q_sc);
        if (rc != AIM_OK) {
            free(q_sc);
            return rc;
        }
        density->native_sc_charges = q_sc;
    }
    free(density->native_term_names);
    free(density->native_term_values);
    density->native_term_names = NULL;
    density->native_term_values = NULL;
    density->native_term_stride = 0;
    density->n_native_terms = 0;
    found = aim_wfx_unique_block(buf, NULL, "AIM Native Energy Terms", &p, &e);
    if (found < 0) return AIM_ERR_PARSE;
    if (found) {
        /* the whole manifest, whatever its size, or a refusal that names the line */
        aim_native_terms_text t;
        rc = aim_wfx_parse_native_terms(p, e, &t);
        if (rc != AIM_OK) return rc;
        if (t.n > (size_t)INT32_MAX) {
            aim_native_terms_text_free(&t);
            aim_error_detail_set("native energy terms: more terms than a manifest can hold");
            return AIM_ERR_RANGE;
        }
        density->n_native_terms = (int32_t)t.n;
        density->native_term_names = t.names;
        density->native_term_stride = t.stride;
        density->native_term_values = t.values;
        t.names = NULL;
        t.values = NULL;
        aim_native_terms_text_free(&t);
    }
    if (density->native_4c_operator.present) {
        const aim_native_4c_operator_metadata *m = &density->native_4c_operator;
        if (m->wfx_state != density->wfx_state || strcmp(m->density_kind, density->density_kind) != 0) {
            aim_error_detail_set("<AIM Native 4C Operator Metadata>: state selector does not match the selected WFX density");
            return AIM_ERR_PARSE;
        }
        if (density->source_root > 0 &&
            (!m->has_native_root || m->native_root != density->source_root || m->root_index_base != 1)) {
            aim_error_detail_set("<AIM Native 4C Operator Metadata>: native root does not match the source state record");
            return AIM_ERR_PARSE;
        }
        if (m->has_state_id && density->state_identity.identity_record_present &&
            density->state_identity.state_id != m->state_id) {
            aim_error_detail_set("<AIM Native 4C Operator Metadata>: state ID does not match the selected state identity");
            return AIM_ERR_PARSE;
        }
        const double state_energy = isfinite(density->state_energy) ? density->state_energy : density->total_energy;
        if (isfinite(state_energy) && fabs(m->state_energy_hartree - state_energy) >
                                      1e-8 * fmax(1.0, fabs(state_energy))) {
            aim_error_detail_set("<AIM Native 4C Operator Metadata>: state energy does not match the selected WFX state");
            return AIM_ERR_PARSE;
        }
        if (fabs(m->c_au - density->c_light) > 64.0 * DBL_EPSILON * fmax(1.0, fabs(density->c_light))) {
            aim_error_detail_set("<AIM Native 4C Operator Metadata>: speed of light does not match the WFX Hamiltonian");
            return AIM_ERR_PARSE;
        }
        found = aim_wfx_unique_block(buf, NULL, "AIM Native Energy Terms", &p, &e);
        if (found < 0) return AIM_ERR_PARSE;
        if (found) {
            aim_native_terms_text t;
            rc = aim_wfx_parse_native_terms(p, e, &t);
            if (rc != AIM_OK) return rc;
            const int same_state = t.state && strcmp(t.state, m->manifest_state) == 0;
            aim_native_terms_text_free(&t);
            if (!same_state) {
                aim_error_detail_set("<AIM Native 4C Operator Metadata>: MANIFEST_STATE does not match the native energy manifest");
                return AIM_ERR_PARSE;
            }
        }
    }
    return AIM_OK;
}

/* The nuclear charge model a file declares, for the scalar and the four-component loaders alike: zeta_out[a] is the
 * Gaussian exponent (bohr^-2) of nucleus a, zero for a point nucleus. <Nuclear Charge Distribution> is POINT or
 * GAUSSIAN; GAUSSIAN needs <Nuclear Gaussian Exponents> (one finite, non-negative value per nucleus, a centre with
 * no extended charge, such as a ghost or an external point charge, carries zero), POINT admits none above zero.
 * Without the distribution tag the exponents alone decide. Each tag occurs at most once. */
AIM_INTERNAL int32_t aim_wfx_parse_nuclear_model(const char *buf, int32_t n_atoms, double *zeta_out)
{
    if (!buf || n_atoms < 1 || !zeta_out) return AIM_ERR_PARSE;
    memset(zeta_out, 0, (size_t)n_atoms * sizeof(double));

    int has_dist = 0, dist_gaussian = 0;
    const char *d_open = "<Nuclear Charge Distribution>";
    const char *d_close = "</Nuclear Charge Distribution>";
    const char *dp = strstr(buf, d_open);
    if (dp) {
        const char *p = dp + strlen(d_open);
        const char *dend = strstr(p, d_close);
        if (!dend || strstr(dend + strlen(d_close), d_open)) return AIM_ERR_PARSE;
        char tok[32], extra[8];
        if (!aim_wfx_4c_read_token(&p, dend, tok, sizeof(tok)) ||
            aim_wfx_4c_read_token(&p, dend, extra, sizeof(extra))) {
            return AIM_ERR_PARSE;
        }
        if (strcmp(tok, "GAUSSIAN") == 0) {
            dist_gaussian = 1;
        } else if (strcmp(tok, "POINT") == 0) {
            dist_gaussian = 0;
        } else {
            return AIM_ERR_PARSE;
        }
        has_dist = 1;
    }

    const char *z_open = "<Nuclear Gaussian Exponents>";
    const char *z_close = "</Nuclear Gaussian Exponents>";
    if (strstr(buf, z_open)) {
        if (!aim_wfx_4c_validate_block(buf, z_open, z_close, (size_t)n_atoms, 1) ||
            !aim_block_reals(buf, z_open, z_close, (size_t)n_atoms, zeta_out) ||
            !aim_all_finite(zeta_out, (size_t)n_atoms)) {
            return AIM_ERR_PARSE;
        }
        for (int32_t a = 0; a < n_atoms; ++a) {
            if (zeta_out[a] < 0.0) return AIM_ERR_PARSE;
            if (has_dist && !dist_gaussian && zeta_out[a] > 0.0) return AIM_ERR_PARSE;
        }
    } else if (has_dist && dist_gaussian) {
        return AIM_ERR_PARSE;
    }
    return AIM_OK;
}

/* Return 0 when an optional wrapper is absent, 1 when it has one ordered pair,
 * and -1 when its outer structure is malformed or repeated. */
static int aim_wfx_4c_optional_outer_block(const char *buf, const char *open, const char *close,
                                           const char **body_out, const char **end_out)
{
    const char *first_open = strstr(buf, open);
    const char *first_close = strstr(buf, close);
    if (body_out) *body_out = NULL;
    if (end_out) *end_out = NULL;
    if (!first_open && !first_close) return 0;
    if (!first_open || !first_close || first_close < first_open) return -1;
    const char *body = first_open + strlen(open);
    const char *end = strstr(body, close);
    if (end != first_close || strstr(body, open) || strstr(end + strlen(close), close)) return -1;
    if (body_out) *body_out = body;
    if (end_out) *end_out = end;
    return 1;
}

static int32_t aim_wfx_4c_parse_nuclear_and_energies(const char *buf, aim_wfx_4c_density *density,
                                                       int catalog_bound)
{
    if (!buf || !density || density->n_atoms < 1) return AIM_ERR_PARSE;
    density->state_energy = NAN;
    density->total_energy = NAN;
    density->nuclear_zeta = (double *)calloc((size_t)density->n_atoms, sizeof(double));
    if (!density->nuclear_zeta) return AIM_ERR_NOMEM;
    int32_t model_status = aim_wfx_parse_nuclear_model(buf, density->n_atoms, density->nuclear_zeta);
    if (model_status != AIM_OK) return model_status;

    const char *e_open = "<Energy = T + Vne + Vee + Vnn>";
    const char *e_close = "</Energy = T + Vne + Vee + Vnn>";
    if (strstr(buf, e_open)) {
        double etot = NAN;
        if (!aim_wfx_4c_validate_block(buf, e_open, e_close, 1u, 1) ||
            !aim_block_reals(buf, e_open, e_close, 1u, &etot) ||
            !isfinite(etot)) {
            return AIM_ERR_PARSE;
        }
        density->total_energy = etot;
    }

    const char *s_open = "<State Ensemble Metadata>";
    const char *s_close = "</State Ensemble Metadata>";
    const char *p = NULL, *send = NULL;
    int ensemble_block = aim_wfx_4c_optional_outer_block(buf, s_open, s_close, &p, &send);
    if (ensemble_block < 0) return AIM_ERR_PARSE;
    /* A selected catalog link supplies the canonical state energy in the caller; only
     * retain the legacy row interpretation when the state is not catalog-bound. */
    if (ensemble_block > 0 && !catalog_bound) {
        char tok[64];
        int32_t n_roots = 0;
        if (!aim_wfx_4c_read_token(&p, send, tok, sizeof(tok)) ||
            !aim_wfx_4c_parse_positive_token(tok, &n_roots)) {
            return AIM_ERR_PARSE;
        }
        int32_t want_state = (density->source_root > 0) ? density->source_root : density->wfx_state;
        for (int32_t r = 0; r < n_roots; ++r) {
            while (p < send && isspace((unsigned char)*p)) ++p;
            if (p >= send) return AIM_ERR_PARSE;
            const char *line_end = (const char *)memchr(p, '\n', (size_t)(send - p));
            if (!line_end) line_end = send;
            const char *c = p;
            int32_t row_idx = 0;
            char mult_tok[64], irr_tok[64], wt_tok[64], en_tok[64];
            if (!aim_wfx_4c_read_token(&c, line_end, tok, sizeof(tok)) ||
                !aim_wfx_4c_parse_positive_token(tok, &row_idx) ||
                !aim_wfx_4c_read_token(&c, line_end, mult_tok, sizeof(mult_tok)) ||
                !aim_wfx_4c_read_token(&c, line_end, irr_tok, sizeof(irr_tok)) ||
                !aim_wfx_4c_read_token(&c, line_end, wt_tok, sizeof(wt_tok)) ||
                !aim_wfx_4c_read_token(&c, line_end, en_tok, sizeof(en_tok))) {
                return AIM_ERR_PARSE;
            }
            char *em = NULL, *ei = NULL, *ew = NULL, *ee = NULL;
            long mult_v = strtol(mult_tok, &em, 10);
            long irr_v = strtol(irr_tok, &ei, 10);
            double weight = aim_strtod_fortran(wt_tok, &ew);
            double energy = aim_strtod_fortran(en_tok, &ee);
            if (em == mult_tok || *em || mult_v < 0 || mult_v > INT32_MAX ||
                ei == irr_tok || *ei || irr_v < 0 || irr_v > INT32_MAX ||
                ew == wt_tok || *ew || !isfinite(weight) ||
                ee == en_tok || *ee || !isfinite(energy)) {
                return AIM_ERR_PARSE;
            }
            if (row_idx == want_state && !isfinite(density->state_energy)) {
                density->state_energy = energy;
            }
            p = line_end < send ? line_end + 1 : send;
        }
    }
    return AIM_OK;
}

static int32_t aim_wfx_4c_parse_spinor_count(const char *buf, int32_t *n_spinors_out)
{
    int32_t n_spinors = 0;
    int has_count = strstr(buf, "<Kramers Spinor Count>") != NULL;
    int has_pair_count = strstr(buf, "<Kramers Pair Spinor Count>") != NULL;
    if (has_count && has_pair_count) {
        int32_t n_pairs = 0;
        if (!aim_wfx_4c_read_int_tag(buf, "<Kramers Spinor Count>", "</Kramers Spinor Count>", &n_spinors) ||
            !aim_wfx_4c_read_int_tag(buf, "<Kramers Pair Spinor Count>",
                                       "</Kramers Pair Spinor Count>", &n_pairs) ||
            n_spinors < 1 || n_pairs < 1 || n_pairs > INT32_MAX / 2 || n_spinors != 2 * n_pairs) {
            return AIM_ERR_PARSE;
        }
        *n_spinors_out = n_spinors;
        return AIM_OK;
    }
    if (has_count) {
        if (!aim_wfx_4c_read_int_tag(buf, "<Kramers Spinor Count>", "</Kramers Spinor Count>", &n_spinors)) {
            return AIM_ERR_PARSE;
        }
        if (n_spinors < 1) return AIM_ERR_PARSE;
        *n_spinors_out = n_spinors;
        return AIM_OK;
    }
    int32_t n_pairs = 0;
    if (!aim_wfx_4c_read_int_tag(buf, "<Kramers Pair Spinor Count>", "</Kramers Pair Spinor Count>", &n_pairs) ||
        n_pairs < 1 || n_pairs > INT32_MAX / 2) return AIM_ERR_PARSE;
    *n_spinors_out = 2 * n_pairs;
    return AIM_OK;
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL uint32_t aim_wfx_4c_operator(const char *h)
{
    if (!h) return 0u;
    if (!strcmp(h, "4C-DC") || !strcmp(h, "4C_DC") || !strcmp(h, "DIRAC-COULOMB")) return AIM_4C_BIE_COULOMB;
    if (!strcmp(h, "4C-DCG") || !strcmp(h, "4C_DCG") || !strcmp(h, "DIRAC-COULOMB-GAUNT")) return AIM_4C_BIE_GAUNT;
    if (!strcmp(h, "4C-DCB") || !strcmp(h, "4C_DCB") || !strcmp(h, "DIRAC-COULOMB-BREIT")) return AIM_4C_BIE_BREIT;
    return 0u;
}
#endif

static int32_t aim_wfx_4c_parse_spinor_basis(const char *buf, int32_t n_spinors, int32_t n_prim_l,
                                               int32_t n_prim_s, double *l_re, double *l_im,
                                               double *s_re, double *s_im)
{
    const char outer_open[] = "<Quaternion Kramers Spinor Basis>";
    const char outer_close[] = "</Quaternion Kramers Spinor Basis>";
    const char number_open[] = "<Spinor Number>";
    const char number_close[] = "</Spinor Number>";
    int collect = l_re || l_im || s_re || s_im;
    if (collect && (!l_re || !l_im || !s_re || !s_im)) return AIM_ERR_ARG;
    const char *outer = strstr(buf, outer_open);
    if (!outer) return AIM_ERR_UNSUPPORTED;
    const char *begin = outer + sizeof(outer_open) - 1;
    const char *end = strstr(begin, outer_close);
    if (!end || strstr(end + sizeof(outer_close) - 1, outer_open)) return AIM_ERR_PARSE;

    int32_t n_max = (n_prim_l > n_prim_s) ? n_prim_l : n_prim_s;
    size_t temp_n = 0;
    if (!aim_wfx_4c_mul_size((size_t)n_max, 4, &temp_n) || temp_n > SIZE_MAX / sizeof(double)) {
        return AIM_ERR_RANGE;
    }
    double *temp = collect ? (double *)calloc(temp_n, sizeof(double)) : NULL;
    if (collect && !temp) return AIM_ERR_NOMEM;

    const char *cursor = begin;
    int32_t status = AIM_OK;
    for (int32_t spinor = 0; spinor < n_spinors; ++spinor) {
        const char *number = strstr(cursor, number_open);
        if (!number || number >= end) { status = AIM_ERR_PARSE; break; }
        const char *number_value = number + sizeof(number_open) - 1;
        const char *number_end = strstr(number_value, number_close);
        if (!number_end || number_end >= end) { status = AIM_ERR_PARSE; break; }
        int32_t ordinal = 0;
        if (!aim_read_ints(&number_value, 1, &ordinal) || !aim_expect(&number_value, number_close) ||
            ordinal != spinor + 1) {
            status = AIM_ERR_PARSE;
            break;
        }
        const char *body = number_end + sizeof(number_close) - 1;
        const char *next = strstr(body, number_open);
        const char *block_end = (next && next < end) ? next : end;
        if (!aim_wfx_4c_read_span_reals(body, block_end, "Large Spinor AlphaRe AlphaIm BetaRe BetaIm",
                                         (size_t)4 * (size_t)n_prim_l, collect ? temp : NULL)) {
            status = AIM_ERR_PARSE;
            break;
        }
        if (collect) {
            size_t l_base = (size_t)spinor * (size_t)n_prim_l * 2;
            for (int32_t ip = 0; ip < n_prim_l; ++ip) {
                for (int32_t component = 0; component < 2; ++component) {
                    size_t src = (size_t)ip * 4 + (size_t)component * 2;
                    size_t dst = l_base + (size_t)ip * 2 + (size_t)component;
                    l_re[dst] = temp[src];
                    l_im[dst] = temp[src + 1];
                }
            }
        }
        if (n_prim_s > 0) {
            if (!aim_wfx_4c_read_span_reals(body, block_end, "Small Spinor AlphaRe AlphaIm BetaRe BetaIm",
                                             (size_t)4 * (size_t)n_prim_s, collect ? temp : NULL)) {
                status = AIM_ERR_PARSE;
                break;
            }
            if (collect) {
                size_t s_base = (size_t)spinor * (size_t)n_prim_s * 2;
                for (int32_t ip = 0; ip < n_prim_s; ++ip) {
                    for (int32_t component = 0; component < 2; ++component) {
                        size_t src = (size_t)ip * 4 + (size_t)component * 2;
                        size_t dst = s_base + (size_t)ip * 2 + (size_t)component;
                        s_re[dst] = temp[src];
                        s_im[dst] = temp[src + 1];
                    }
                }
            }
        }
        cursor = block_end;
    }
    if (status == AIM_OK) {
        const char *extra = strstr(cursor, number_open);
        if (extra && extra < end) status = AIM_ERR_PARSE;
    }
    free(temp);
    return status;
}

static int32_t aim_wfx_4c_classify_pair(const char *buf, int32_t wfx_state, int32_t pair_wfx_state,
                                          const char *density_kind,
                                          size_t len, aim_wfx_4c_density *density)
{
    if (!buf || !density) return AIM_ERR_ARG;
    const int32_t n_sp = density->n_spinors;
    const int32_t selected_pair_state = pair_wfx_state < 0 ? wfx_state : pair_wfx_state;
    const double *d_re = density->d_re, *d_im = density->d_im;
    if (strstr(buf, "<AIM Pair Density Unavailable>") != NULL) {
        density->pair_unavailable = 1;
        density->xc_tier = AIM_XC_UNAVAILABLE;
        return AIM_OK;
    }

    /* A relaxed response 1-RDM is not an expectation-value density. Even when it is idempotent,
     * D^2 = D does not justify constructing an expectation-value pair density from it. No current
     * scalar K2RDM representation here declares the additional response-pair semantics needed to
     * make that construction valid, so keep all response-density pair properties unavailable. */
    if (aim_wfx_4c_density_kind_is_relaxed(density_kind)) {
        density->pair_unavailable = 1;
        density->xc_tier = AIM_XC_UNAVAILABLE;
        return AIM_OK;
    }

    const char *sec = aim_find_xml_tag(buf, "<Kramers State Specific Active 2-RDMs>");
    if (sec) {
        const char *sec_end = strstr(sec, "</Kramers State Specific Active 2-RDMs>");
        if (!sec_end || strstr(sec_end, "<Kramers State Specific Active 2-RDMs>")) return AIM_ERR_PARSE;
        int32_t hdr[3] = {0, 0, 0};
        const char *cur = sec;
        if (!aim_read_ints(&cur, 3, hdr)) return AIM_ERR_PARSE;
        int32_t n_roots = hdr[0], n_act = hdr[1], n_sp_hdr = hdr[2];
        if (n_roots < 1 || n_act < 0 || n_act > n_sp || n_act > 128 || n_sp_hdr != n_sp) return AIM_ERR_PARSE;
        const char *map_open = aim_find_xml_tag(cur, "<Active Spinor Map>");
        if (!map_open || map_open >= sec_end) return AIM_ERR_PARSE;
        const char *map_close = strstr(map_open, "</Active Spinor Map>");
        if (!map_close || map_close >= sec_end) return AIM_ERR_PARSE;
        if (n_act > 0) {
            int32_t *act_raw = (int32_t *)calloc((size_t)n_act, sizeof(int32_t));
            char *is_k2 = (char *)calloc((size_t)n_sp, 1);
            if (!act_raw || !is_k2) { free(act_raw); free(is_k2); return AIM_ERR_NOMEM; }
            const char *mcur = map_open;
            if (!aim_read_ints(&mcur, (size_t)n_act, act_raw) || mcur > map_close) {
                free(act_raw); free(is_k2); return AIM_ERR_PARSE;
            }
            for (int32_t u = 0; u < n_act; ++u) {
                if (act_raw[u] < 1 || act_raw[u] > n_sp) {
                    free(act_raw); free(is_k2); return AIM_ERR_PARSE;
                }
                int32_t id = --act_raw[u];
                if (is_k2[id]) {
                    free(act_raw); free(is_k2); return AIM_ERR_PARSE;
                }
                is_k2[id] = 1;
            }
            size_t n2 = (size_t)n_act * (size_t)n_act;
            size_t n4 = n2 * n2;
            if (n4 > len || n4 > SIZE_MAX / sizeof(double)) {
                free(act_raw); free(is_k2); return AIM_ERR_PARSE;
            }
            const char block_open[] = "<K2RDM Block>", block_close[] = "</K2RDM Block>";
            const char *open = strstr(map_close, block_open);
            const char *sel_body = NULL, *sel_close = NULL;
            int selected = 0;
            while (open && open < sec_end) {
                const char *header = open + sizeof(block_open) - 1;
                const char *close = strstr(header, block_close);
                const char *next = strstr(header, block_open);
                if (!close || close >= sec_end || (next && next < close)) {
                    free(act_raw); free(is_k2); return AIM_ERR_PARSE;
                }
                int32_t st_val, dim_val;
                char kd_tok[64];
                const char *body;
                if (!aim_wfx_4c_rdm_header(header, close, &st_val, kd_tok, &dim_val, &body) || dim_val != n_act) {
                    free(act_raw); free(is_k2); return AIM_ERR_PARSE;
                }
                if (!aim_wfx_4c_read_span_reals(body, close, "Real Part", n4, NULL) ||
                    !aim_wfx_4c_read_span_reals(body, close, "Imag Part", n4, NULL)) {
                    free(act_raw); free(is_k2); return AIM_ERR_PARSE;
                }
                if (st_val == selected_pair_state &&
                    aim_wfx_4c_pair_kind_matches(kd_tok, density_kind)) {
                    if (selected) { free(act_raw); free(is_k2); return AIM_ERR_PARSE; }
                    selected = 1;
                    sel_body = body;
                    sel_close = close;
                }
                open = next;
            }
            if (selected) {
                double *k2_re = (double *)calloc(n4, sizeof(double));
                double *k2_im = (double *)calloc(n4, sizeof(double));
                double *cum_re = (double *)calloc(n4, sizeof(double));
                double *cum_im = (double *)calloc(n4, sizeof(double));
                if (!k2_re || !k2_im || !cum_re || !cum_im) {
                    free(k2_re); free(k2_im); free(cum_re); free(cum_im);
                    free(act_raw); free(is_k2); return AIM_ERR_NOMEM;
                }
                if (!aim_wfx_4c_read_span_reals(sel_body, sel_close, "Real Part", n4, k2_re) ||
                    !aim_wfx_4c_read_span_reals(sel_body, sel_close, "Imag Part", n4, k2_im)) {
                    free(k2_re); free(k2_im); free(cum_re); free(cum_im);
                    free(act_raw); free(is_k2); return AIM_ERR_PARSE;
                }
                double n_act_e = 0.0, n_inact_e = 0.0;
                for (int32_t u = 0; u < n_act; ++u) n_act_e += d_re[(size_t)act_raw[u] * n_sp + act_raw[u]];
                for (int32_t p = 0; p < n_sp; ++p) if (!is_k2[p]) n_inact_e += d_re[(size_t)p * n_sp + p];
                double cross_err = 0.0, inact_err = 0.0;
                for (int32_t p = 0; p < n_sp; ++p) {
                    for (int32_t q = 0; q < n_sp; ++q) {
                        if (is_k2[p] != is_k2[q]) {
                            double m = hypot(d_re[(size_t)p * n_sp + q], d_im[(size_t)p * n_sp + q]);
                            if (m > cross_err) cross_err = m;
                        } else if (!is_k2[p]) {
                            double d2r = 0.0, d2i = 0.0;
                            for (int32_t r = 0; r < n_sp; ++r) {
                                if (is_k2[r]) continue;
                                double ar = d_re[(size_t)p * n_sp + r], ai = d_im[(size_t)p * n_sp + r];
                                double br = d_re[(size_t)r * n_sp + q], bi = d_im[(size_t)r * n_sp + q];
                                d2r += ar * br - ai * bi;
                                d2i += ar * bi + ai * br;
                            }
                            double e = hypot(d2r - d_re[(size_t)p * n_sp + q], d2i - d_im[(size_t)p * n_sp + q]);
                            if (e > inact_err) inact_err = e;
                        }
                    }
                }
                double g_trace_re = 0.0, g_trace_im = 0.0, ptrace_err = 0.0, sym_err = 0.0;
                size_t s1 = (size_t)n_act;
                for (int32_t p = 0; p < n_act; ++p) {
                    for (int32_t q = 0; q < n_act; ++q) {
                        double ptr = 0.0, pti = 0.0;
                        size_t d_pq = (size_t)act_raw[p] * n_sp + act_raw[q];
                        for (int32_t r = 0; r < n_act; ++r) {
                            size_t idx = (((size_t)p * s1 + q) * s1 + r) * s1 + r;
                            ptr += k2_re[idx];
                            pti += k2_im[idx];
                            for (int32_t s = 0; s < n_act; ++s) {
                                size_t i_pqrs = (((size_t)p * s1 + q) * s1 + r) * s1 + s;
                                size_t i_rspq = (((size_t)r * s1 + s) * s1 + p) * s1 + q;
                                size_t i_qpsr = (((size_t)q * s1 + p) * s1 + s) * s1 + r;
                                double e1 = hypot(k2_re[i_pqrs] - k2_re[i_rspq], k2_im[i_pqrs] - k2_im[i_rspq]);
                                double e2 = hypot(k2_re[i_pqrs] - k2_re[i_qpsr], k2_im[i_pqrs] + k2_im[i_qpsr]);
                                if (e1 > sym_err) sym_err = e1;
                                if (e2 > sym_err) sym_err = e2;
                                size_t d_rs = (size_t)act_raw[r] * n_sp + act_raw[s];
                                size_t d_ps = (size_t)act_raw[p] * n_sp + act_raw[s];
                                size_t d_rq = (size_t)act_raw[r] * n_sp + act_raw[q];
                                double h_re = d_re[d_pq] * d_re[d_rs] - d_im[d_pq] * d_im[d_rs];
                                double h_im = d_re[d_pq] * d_im[d_rs] + d_im[d_pq] * d_re[d_rs];
                                double x_re = d_re[d_ps] * d_re[d_rq] - d_im[d_ps] * d_im[d_rq];
                                double x_im = d_re[d_ps] * d_im[d_rq] + d_im[d_ps] * d_re[d_rq];
                                cum_re[i_pqrs] = k2_re[i_pqrs] - (h_re - x_re);
                                cum_im[i_pqrs] = k2_im[i_pqrs] - (h_im - x_im);
                            }
                        }
                        if (p == q) { g_trace_re += ptr; g_trace_im += pti; }
                        double exp_r = (n_act_e - 1.0) * d_re[d_pq];
                        double exp_i = (n_act_e - 1.0) * d_im[d_pq];
                        double pe = hypot(ptr - exp_r, pti - exp_i);
                        if (pe > ptrace_err) ptrace_err = pe;
                    }
                }
                double sc = fmax(1.0, n_act_e);
                double exp_tr = n_act_e * (n_act_e - 1.0);
                double tr_err = hypot(g_trace_re - exp_tr, g_trace_im);
                if (cross_err <= 1e-3 && inact_err <= 1e-3 * fmax(1.0, n_inact_e) &&
                    fabs(n_inact_e - floor(n_inact_e + 0.5)) <= 1e-3 &&
                    sym_err <= 1e-3 * fmax(1.0, exp_tr) &&
                    ptrace_err <= 1e-3 * sc &&
                    tr_err <= 1e-3 * fmax(1.0, exp_tr)) {
                    density->has_active_2rdm = 1;
                    density->n_k2_act = n_act;
                    density->rdm2_trace = g_trace_re;
                    density->k2_act_spinors = act_raw;
                    density->k2_re = k2_re;
                    density->k2_im = k2_im;
                    density->k2_cum_re = cum_re;
                    density->k2_cum_im = cum_im;
                    density->xc_tier = AIM_XC_EXACT_2RDM;
                    density->pair_unavailable = 0;
                    free(is_k2);
                    return AIM_OK;
                }
                free(k2_re); free(k2_im); free(cum_re); free(cum_im);
                free(act_raw); free(is_k2);
                density->pair_unavailable = 1;
                density->xc_tier = AIM_XC_UNAVAILABLE;
                return AIM_OK;
            }
            free(act_raw); free(is_k2);
            /* A nonempty state-specific active space declares that the pair expectation
             * comes from its matching 2-RDM. Another state's 2-RDM cannot be replaced by
             * the determinant formula, even if this state's 1-RDM happens to be idempotent. */
            density->pair_unavailable = 1;
            density->xc_tier = AIM_XC_UNAVAILABLE;
            return AIM_OK;
        }
    }

    if (strstr(buf, "<AIM Exchange-Correlation Functional>")) {
        density->pair_unavailable = 1;
        density->xc_tier = AIM_XC_UNAVAILABLE;
        return AIM_OK;
    }
    /* A Hermitian one-particle matrix fixes a determinant's pair density when
     * D² = D. Bound rounding in each complex dot product separately. */
    for (int32_t p = 0; p < n_sp; ++p) {
        for (int32_t q = 0; q < n_sp; ++q) {
            size_t pq = (size_t)p * n_sp + q;
            double d2r = 0.0, d2i = 0.0, product_sum = 0.0;
            int32_t terms = 0;
            for (int32_t r = 0; r < n_sp; ++r) {
                double ar = d_re[(size_t)p * n_sp + r], ai = d_im[(size_t)p * n_sp + r];
                if (ar == 0.0 && ai == 0.0) continue;
                double br = d_re[(size_t)r * n_sp + q], bi = d_im[(size_t)r * n_sp + q];
                if (br == 0.0 && bi == 0.0) continue;
                ++terms;
                product_sum += (fabs(ar) + fabs(ai)) * (fabs(br) + fabs(bi));
                d2r += ar * br - ai * bi;
                d2i += ar * bi + ai * br;
            }
            double e = hypot(d2r - d_re[pq], d2i - d_im[pq]);
            double tolerance = 8.0 * DBL_EPSILON * (1.0 + terms) * fmax(1.0, product_sum);
            if (!isfinite(e) || !isfinite(product_sum) || e > tolerance) {
                density->pair_unavailable = 1;
                density->xc_tier = AIM_XC_UNAVAILABLE;
                return AIM_OK;
            }
        }
    }
    density->pair_unavailable = 0;
    density->xc_tier = density->electron_count <= 1.0 ? AIM_XC_NONE : AIM_XC_HF_EXCHANGE;
    return AIM_OK;
}

static void aim_wfx_4c_build_j0_table(aim_wfx_4c_density *density);

static aim_wfx_4c_density *aim_wfx_4c_parse_file(const char *buf, size_t len, int32_t wfx_state,
                                                  int32_t pair_wfx_state,
                                                  const char *density_kind, int catalog_bound, int32_t *status_out)
{
    aim_wfx_4c_density *density = NULL;
    double *charges = NULL, *l_exp = NULL, *s_exp = NULL;
    int32_t *l_center = NULL, *s_center = NULL, *l_type = NULL, *s_type = NULL;
    int32_t *l_lxyz = NULL, *s_lxyz = NULL;
    double *d_re = NULL, *d_im = NULL;
    int32_t n_atoms = 0, n_prim_l = 0, n_prim_s = 0, n_spinors = 0, n_electrons = 0;
    int32_t status = AIM_ERR_PARSE;
    size_t n_basis = 0, n_lc = 0, n_sc = 0, n_lcoef = 0, n_scoef = 0, n_matrix = 0;
    size_t n_xyz = 0, n_basis_values = 0, n_rdm_values = 0;
    double trace = 0.0;
    int32_t source_root = 0, source_symmetry = 0;
    double scf_conv = 0.0;

    if (!aim_wfx_is_four_component(buf) &&
        !(strstr(buf, "<Quaternion Kramers Spinor Basis>") != NULL &&
          strstr(buf, "<Small Component Primitive Count>") != NULL)) {
        status = AIM_ERR_UNSUPPORTED;
        goto cleanup;
    }
    if (!aim_wfx_is_complete(buf)) {
        status = AIM_ERR_PARSE;
        goto cleanup;
    }
    if (!aim_wfx_4c_read_optional_scf_convergence(buf, &scf_conv)) {
        status = AIM_ERR_PARSE;
        goto cleanup;
    }
    if (!aim_wfx_4c_read_int_tag(buf, "<Number of Nuclei>", "</Number of Nuclei>", &n_atoms) ||
        !aim_wfx_4c_read_int_tag(buf, "<Number of Primitives>", "</Number of Primitives>", &n_prim_l) ||
        !aim_wfx_4c_read_int_tag(buf, "<Number of Electrons>", "</Number of Electrons>", &n_electrons) ||
        !aim_wfx_4c_read_int_tag(buf, "<Small Component Primitive Count>",
                                   "</Small Component Primitive Count>", &n_prim_s) ||
        n_atoms < 1 || n_prim_l < 1 || n_prim_s < 0 || n_electrons < 0 ||
        (size_t)n_atoms > len || (size_t)n_prim_l > len || (size_t)n_prim_s > len ||
        (int64_t)n_prim_l + (int64_t)n_prim_s > INT32_MAX) {
        status = AIM_ERR_PARSE;
        goto cleanup;
    }
    n_basis = (size_t)n_prim_l + (size_t)n_prim_s;
    if (!aim_wfx_4c_mul_size((size_t)n_atoms, 3, &n_xyz) ||
        !aim_wfx_4c_mul_size((size_t)n_prim_l, 2, &n_lc) ||
        !aim_wfx_4c_mul_size((size_t)n_prim_s, 2, &n_sc)) {
        status = AIM_ERR_RANGE;
        goto cleanup;
    }
    status = aim_wfx_4c_parse_spinor_count(buf, &n_spinors);
    if (status != AIM_OK) goto cleanup;
    if ((size_t)n_spinors > len || !aim_wfx_4c_mul_size(n_basis, (size_t)n_spinors, &n_basis_values) ||
        !aim_wfx_4c_mul_size(n_basis_values, 4, &n_basis_values) || n_basis_values > len ||
        !aim_wfx_4c_mul_size((size_t)n_spinors, (size_t)n_spinors, &n_matrix) ||
        !aim_wfx_4c_mul_size(n_matrix, 2, &n_rdm_values) || n_rdm_values > len ||
        !aim_wfx_4c_mul_size((size_t)n_spinors, n_lc, &n_lcoef) ||
        !aim_wfx_4c_mul_size((size_t)n_spinors, n_sc, &n_scoef) ||
        n_lcoef > SIZE_MAX / sizeof(double) || n_scoef > SIZE_MAX / sizeof(double) ||
        n_matrix > SIZE_MAX / sizeof(double)) {
        status = AIM_ERR_PARSE;
        goto cleanup;
    }

    /* Validate every count-sized textual block and the selected state before any allocation driven by those counts. */
    if (!aim_wfx_4c_validate_block(buf, "<Nuclear Charges>", "</Nuclear Charges>", (size_t)n_atoms, 1) ||
        !aim_wfx_4c_validate_block(buf, "<Nuclear Cartesian Coordinates>",
                                     "</Nuclear Cartesian Coordinates>", n_xyz, 1) ||
        !aim_wfx_4c_validate_block(buf, "<Primitive Centers>", "</Primitive Centers>", (size_t)n_prim_l, 0) ||
        !aim_wfx_4c_validate_block(buf, "<Primitive Types>", "</Primitive Types>", (size_t)n_prim_l, 0) ||
        !aim_wfx_4c_validate_block(buf, "<Primitive Exponents>", "</Primitive Exponents>", (size_t)n_prim_l, 1)) {
        status = AIM_ERR_PARSE;
        goto cleanup;
    }
    if (n_prim_s > 0 &&
        (!aim_wfx_4c_validate_block(buf, "<Small Component Primitive Centers>",
                                      "</Small Component Primitive Centers>", (size_t)n_prim_s, 0) ||
         !aim_wfx_4c_validate_block(buf, "<Small Component Primitive Types>",
                                      "</Small Component Primitive Types>", (size_t)n_prim_s, 0) ||
         !aim_wfx_4c_validate_block(buf, "<Small Component Primitive Exponents>",
                                      "</Small Component Primitive Exponents>", (size_t)n_prim_s, 1))) {
        status = AIM_ERR_PARSE;
        goto cleanup;
    }
    int has_l_lxyz = (strstr(buf, "<Primitive Exponents Lx Ly Lz>") != NULL);
    int has_s_lxyz = (n_prim_s > 0 && strstr(buf, "<Small Component Primitive Exponents Lx Ly Lz>") != NULL);
    if ((has_l_lxyz &&
         !aim_wfx_4c_validate_block(buf, "<Primitive Exponents Lx Ly Lz>",
                                      "</Primitive Exponents Lx Ly Lz>", 3u * (size_t)n_prim_l, 0)) ||
        (has_s_lxyz &&
         !aim_wfx_4c_validate_block(buf, "<Small Component Primitive Exponents Lx Ly Lz>",
                                      "</Small Component Primitive Exponents Lx Ly Lz>", 3u * (size_t)n_prim_s, 0))) {
        status = AIM_ERR_PARSE;
        goto cleanup;
    }
    status = aim_wfx_4c_parse_spinor_basis(buf, n_spinors, n_prim_l, n_prim_s, NULL, NULL, NULL, NULL);
    if (status != AIM_OK) goto cleanup;
    char selected_kind[64] = "";
    if (density_kind) snprintf(selected_kind, sizeof(selected_kind), "%s", density_kind);
    density_kind = selected_kind;
    status = aim_wfx_4c_parse_selected_rdm(buf, &wfx_state, selected_kind, n_spinors, (double)n_electrons,
                                              &d_re, &d_im, &trace);
    if (status == AIM_ERR_UNSUPPORTED && !strstr(buf, "<Kramers State Specific Spinor 1-RDMs>")) {
        if (wfx_state == 0) { wfx_state = 1; memcpy(selected_kind, "DHF", sizeof("DHF")); }
        status = aim_wfx_4c_parse_dhf_rdm(buf, wfx_state, density_kind, n_spinors, (double)n_electrons,
                                            &d_re, &d_im, &trace);
    }
    if (status != AIM_OK) goto cleanup;
    if (!catalog_bound) {
        status = aim_wfx_4c_parse_cosci_identity(buf, wfx_state, density_kind, &source_root, &source_symmetry);
        if (status != AIM_OK) goto cleanup;
    }

    density = (aim_wfx_4c_density *)calloc(1, sizeof(*density));
    if (!density) { status = AIM_ERR_NOMEM; goto cleanup; }
    charges = (double *)calloc((size_t)n_atoms, sizeof(double));
    density->atom_xyz = (double *)calloc(n_xyz, sizeof(double));
    l_center = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    l_type = (int32_t *)calloc((size_t)n_prim_l, sizeof(int32_t));
    l_exp = (double *)calloc((size_t)n_prim_l, sizeof(double));
    s_center = (int32_t *)calloc(n_prim_s > 0 ? (size_t)n_prim_s : 1u, sizeof(int32_t));
    s_type = (int32_t *)calloc(n_prim_s > 0 ? (size_t)n_prim_s : 1u, sizeof(int32_t));
    s_exp = (double *)calloc(n_prim_s > 0 ? (size_t)n_prim_s : 1u, sizeof(double));
    density->terms = (aim_prim_term *)calloc(n_basis, sizeof(aim_prim_term));
    density->l_re = (double *)calloc(n_lcoef, sizeof(double));
    density->l_im = (double *)calloc(n_lcoef, sizeof(double));
    density->s_re = (double *)calloc(n_scoef > 0 ? n_scoef : 1u, sizeof(double));
    density->s_im = (double *)calloc(n_scoef > 0 ? n_scoef : 1u, sizeof(double));
    if (!charges || !density->atom_xyz || !l_center || !l_type || !l_exp || !s_center || !s_type || !s_exp ||
        !density->terms || !density->l_re || !density->l_im || !density->s_re || !density->s_im) {
        status = AIM_ERR_NOMEM;
        goto cleanup;
    }
    if (has_l_lxyz) {
        l_lxyz = (int32_t *)calloc(3u * (size_t)n_prim_l, sizeof(int32_t));
        if (!l_lxyz) { status = AIM_ERR_NOMEM; goto cleanup; }
    }
    if (has_s_lxyz) {
        s_lxyz = (int32_t *)calloc(3u * (size_t)n_prim_s, sizeof(int32_t));
        if (!s_lxyz) { status = AIM_ERR_NOMEM; goto cleanup; }
    }

    if (!aim_block_reals(buf, "<Nuclear Charges>", "</Nuclear Charges>", (size_t)n_atoms, charges) ||
        !aim_block_reals(buf, "<Nuclear Cartesian Coordinates>", "</Nuclear Cartesian Coordinates>",
                           n_xyz, density->atom_xyz) ||
        !aim_block_ints(buf, "<Primitive Centers>", "</Primitive Centers>", (size_t)n_prim_l, l_center) ||
        !aim_block_ints(buf, "<Primitive Types>", "</Primitive Types>", (size_t)n_prim_l, l_type) ||
        !aim_block_reals(buf, "<Primitive Exponents>", "</Primitive Exponents>", (size_t)n_prim_l, l_exp) ||
        (has_l_lxyz &&
         !aim_block_ints(buf, "<Primitive Exponents Lx Ly Lz>", "</Primitive Exponents Lx Ly Lz>",
                           3u * (size_t)n_prim_l, l_lxyz)) ||
        (n_prim_s > 0 &&
         (!aim_block_ints(buf, "<Small Component Primitive Centers>", "</Small Component Primitive Centers>",
                            (size_t)n_prim_s, s_center) ||
          !aim_block_ints(buf, "<Small Component Primitive Types>", "</Small Component Primitive Types>",
                            (size_t)n_prim_s, s_type) ||
          !aim_block_reals(buf, "<Small Component Primitive Exponents>", "</Small Component Primitive Exponents>",
                             (size_t)n_prim_s, s_exp) ||
          (has_s_lxyz &&
           !aim_block_ints(buf, "<Small Component Primitive Exponents Lx Ly Lz>",
                             "</Small Component Primitive Exponents Lx Ly Lz>",
                             3u * (size_t)n_prim_s, s_lxyz)))) ||
        !aim_all_finite(charges, (size_t)n_atoms) || !aim_coords_ok(density->atom_xyz, n_xyz) ||
        !aim_alphas_ok(l_exp, (size_t)n_prim_l) ||
        (n_prim_s > 0 && !aim_alphas_ok(s_exp, (size_t)n_prim_s))) {
        status = AIM_ERR_PARSE;
        goto cleanup;
    }

    for (int32_t part = 0; part < 2; ++part) {
        int32_t n_prim = (part == 0) ? n_prim_l : n_prim_s;
        const int32_t *center = (part == 0) ? l_center : s_center;
        const int32_t *type = (part == 0) ? l_type : s_type;
        const int32_t *lxyz_ovr = (part == 0) ? l_lxyz : s_lxyz;
        const double *exponent = (part == 0) ? l_exp : s_exp;
        int32_t offset = (part == 0) ? 0 : n_prim_l;
        for (int32_t ip = 0; ip < n_prim; ++ip) {
            if (center[ip] < 1 || center[ip] > n_atoms) { status = AIM_ERR_PARSE; goto cleanup; }
            int32_t atom = center[ip] - 1;
            aim_prim_term *term = &density->terms[offset + ip];
            int lxyz_ok = 0;
            if (lxyz_ovr) {
                memcpy(term->exp_xyz, &lxyz_ovr[3u * (size_t)ip], sizeof(term->exp_xyz));
                lxyz_ok = term->exp_xyz[0] >= 0 && term->exp_xyz[1] >= 0 && term->exp_xyz[2] >= 0;
            } else {
                lxyz_ok = (aim_keith_type_to_lxyz(type[ip], term->exp_xyz) == AIM_OK);
            }
            if (!lxyz_ok ||
                (int64_t)term->exp_xyz[0] + term->exp_xyz[1] + term->exp_xyz[2] > AIM_MAX_ANGULAR_MOMENTUM) {
                status = AIM_ERR_PARSE;
                goto cleanup;
            }
            memcpy(term->center, &density->atom_xyz[3u * (size_t)atom], sizeof(term->center));
            term->alpha = exponent[ip];
            term->weight = 1.0;
        }
    }

    status = aim_wfx_4c_parse_spinor_basis(buf, n_spinors, n_prim_l, n_prim_s,
                                              density->l_re, density->l_im, density->s_re, density->s_im);
    if (status != AIM_OK) goto cleanup;
    if (!aim_all_finite(density->l_re, n_lcoef) || !aim_all_finite(density->l_im, n_lcoef) ||
        !aim_all_finite(density->s_re, n_scoef) || !aim_all_finite(density->s_im, n_scoef)) {
        status = AIM_ERR_PARSE;
        goto cleanup;
    }

    density->n_atoms = n_atoms;
    density->n_prims = (int32_t)n_basis;
    density->n_prim_l = n_prim_l;
    density->n_prim_s = n_prim_s;
    density->n_spinors = n_spinors;
    density->wfx_state = wfx_state;
    density->scf_conv = scf_conv;
    density->electron_count = (double)n_electrons;
    density->rdm_trace = trace;
    status = aim_wfx_hamiltonian_c_light(buf, &density->c_light);
    if (status != AIM_OK) goto cleanup;
    aim_wfx_hamiltonian(buf, density->hamiltonian, sizeof(density->hamiltonian));
    density->source_root = source_root;
    density->source_symmetry = source_symmetry;
    (void)snprintf(density->density_kind, sizeof(density->density_kind), "%s", density_kind);
    density->d_re = d_re; d_re = NULL;
    density->d_im = d_im; d_im = NULL;

    density->atomic_Z = (double *)calloc((size_t)n_atoms, sizeof(double));
    if (!density->atomic_Z) { status = AIM_ERR_NOMEM; goto cleanup; }
    memcpy(density->atomic_Z, charges, (size_t)n_atoms * sizeof(double));
    status = aim_wfx_4c_parse_nuclear_and_energies(buf, density, catalog_bound);
    if (status != AIM_OK) goto cleanup;
    status = aim_wfx_4c_parse_native_operator(buf, density);
    if (status != AIM_OK) goto cleanup;

    /* roles of the centres (a large or small component function on a centre makes it a nucleus) */
    density->center_role = (uint8_t *)malloc((size_t)n_atoms * sizeof(uint8_t));
    if (!density->center_role) { status = AIM_ERR_NOMEM; goto cleanup; }
    status = aim_center_roles_from_terms(n_atoms, density->atomic_Z, density->atom_xyz,
                                         (size_t)density->n_prims, density->terms, 0, NULL, density->center_role);
    if (status != AIM_OK) goto cleanup;

    int32_t real_n = 0;
    for (int32_t a = 0; a < n_atoms; ++a) if (charges[a] > 0.0) ++real_n;
    if (real_n == 0) real_n = n_atoms;
    density->real_n_atoms = real_n;
    density->real_atomic_Z = (double *)calloc((size_t)real_n, sizeof(double));
    density->real_atom_xyz = (double *)calloc(3u * (size_t)real_n, sizeof(double));
    density->real_atom_map = (int32_t *)calloc((size_t)real_n, sizeof(int32_t));
    if (!density->real_atomic_Z || !density->real_atom_xyz || !density->real_atom_map) {
        status = AIM_ERR_NOMEM;
        goto cleanup;
    }
    if (real_n == n_atoms) {
        memcpy(density->real_atomic_Z, charges, (size_t)n_atoms * sizeof(double));
        memcpy(density->real_atom_xyz, density->atom_xyz, 3u * (size_t)n_atoms * sizeof(double));
        for (int32_t a = 0; a < n_atoms; ++a) density->real_atom_map[a] = a;
    } else {
        int32_t dst = 0;
        for (int32_t a = 0; a < n_atoms; ++a) {
            if (charges[a] > 0.0) {
                density->real_atomic_Z[dst] = charges[a];
                memcpy(&density->real_atom_xyz[3 * dst], &density->atom_xyz[3 * a], 3 * sizeof(double));
                density->real_atom_map[dst] = a;
                ++dst;
            }
        }
    }

    char *is_active = (char *)calloc((size_t)n_spinors, 1);
    size_t n_nz = 0;
    if (!is_active) { status = AIM_ERR_NOMEM; goto cleanup; }
    status = aim_wfx_4c_classify_pair(buf, wfx_state, pair_wfx_state, density_kind, len, density);
    if (status != AIM_OK) { free(is_active); goto cleanup; }
    if (density->has_active_2rdm && density->k2_act_spinors) {
        for (int32_t u = 0; u < density->n_k2_act; ++u) is_active[density->k2_act_spinors[u]] = 1;
    }
    for (int32_t p = 0; p < n_spinors; ++p) {
        for (int32_t q = 0; q < n_spinors; ++q) {
            size_t d = (size_t)p * (size_t)n_spinors + (size_t)q;
            if (density->d_re[d] != 0.0 || density->d_im[d] != 0.0) {
                is_active[p] = 1;
                is_active[q] = 1;
                ++n_nz;
            }
        }
    }
    int32_t n_act = 0;
    for (int32_t p = 0; p < n_spinors; ++p) if (is_active[p]) ++n_act;
    density->n_active_spinors = n_act;
    density->n_nz = n_nz;
    density->active_spinors = (int32_t *)malloc((n_act > 0 ? (size_t)n_act : 1u) * sizeof(int32_t));
    density->nz_p = (int32_t *)malloc((n_nz > 0 ? n_nz : 1u) * sizeof(int32_t));
    density->nz_q = (int32_t *)malloc((n_nz > 0 ? n_nz : 1u) * sizeof(int32_t));
    density->nz_ai_p = (int32_t *)malloc((n_nz > 0 ? n_nz : 1u) * sizeof(int32_t));
    density->nz_ai_q = (int32_t *)malloc((n_nz > 0 ? n_nz : 1u) * sizeof(int32_t));
    density->nz_re = (double *)malloc((n_nz > 0 ? n_nz : 1u) * sizeof(double));
    density->nz_im = (double *)malloc((n_nz > 0 ? n_nz : 1u) * sizeof(double));
    const size_t n_ch = n_basis * 2u;
    density->nz_c_off = (size_t *)calloc(n_ch + 1u, sizeof(size_t));
    density->prim_comp_base = (uint8_t *)malloc(n_basis * sizeof(uint8_t));
    aim_prim_term *sorted_terms = (aim_prim_term *)malloc(n_basis * sizeof(aim_prim_term));
    aim_wfx_4c_prim_sort *prim_sort = (aim_wfx_4c_prim_sort *)malloc(n_basis * sizeof(aim_wfx_4c_prim_sort));
    int32_t *spinor_to_act = (int32_t *)malloc((size_t)n_spinors * sizeof(int32_t));
    if (!density->active_spinors || !density->nz_p || !density->nz_q || !density->nz_ai_p || !density->nz_ai_q ||
        !density->nz_re || !density->nz_im || !density->nz_c_off || !density->prim_comp_base ||
        !sorted_terms || !prim_sort || !spinor_to_act) {
        free(sorted_terms);
        free(prim_sort);
        free(is_active);
        free(spinor_to_act);
        status = AIM_ERR_NOMEM;
        goto cleanup;
    }
    for (int32_t p = 0, ai = 0; p < n_spinors; ++p) {
        if (is_active[p]) {
            spinor_to_act[p] = ai;
            density->active_spinors[ai++] = p;
        } else {
            spinor_to_act[p] = -1;
        }
    }
    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        prim_sort[mu].center[0] = density->terms[mu].center[0];
        prim_sort[mu].center[1] = density->terms[mu].center[1];
        prim_sort[mu].center[2] = density->terms[mu].center[2];
        prim_sort[mu].alpha = density->terms[mu].alpha;
        prim_sort[mu].small = (mu >= n_prim_l) ? 1u : 0u;
        prim_sort[mu].orig_idx = mu;
    }
    qsort(prim_sort, n_basis, sizeof(prim_sort[0]), aim_wfx_4c_prim_sort_cmp);
    int32_t n_shells = 0;
    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        int32_t orig = prim_sort[mu].orig_idx;
        sorted_terms[mu] = density->terms[orig];
        density->prim_comp_base[mu] = (orig >= n_prim_l) ? 2u : 0u;
        if (mu == 0 || sorted_terms[mu].alpha != sorted_terms[mu - 1].alpha ||
            sorted_terms[mu].center[0] != sorted_terms[mu - 1].center[0] ||
            sorted_terms[mu].center[1] != sorted_terms[mu - 1].center[1] ||
            sorted_terms[mu].center[2] != sorted_terms[mu - 1].center[2]) {
            ++n_shells;
        }
    }
    free(density->terms);
    density->terms = sorted_terms;
    sorted_terms = NULL;
    density->n_shells = n_shells;
    density->shell_off = (size_t *)malloc(((size_t)n_shells + 1u) * sizeof(size_t));
    if (!density->shell_off) {
        free(prim_sort);
        free(is_active);
        free(spinor_to_act);
        status = AIM_ERR_NOMEM;
        goto cleanup;
    }
    {
        int32_t sh = 0;
        for (int32_t mu = 0; mu < density->n_prims; ++mu) {
            if (mu == 0 || density->terms[mu].alpha != density->terms[mu - 1].alpha ||
                density->terms[mu].center[0] != density->terms[mu - 1].center[0] ||
                density->terms[mu].center[1] != density->terms[mu - 1].center[1] ||
                density->terms[mu].center[2] != density->terms[mu - 1].center[2]) {
                density->shell_off[sh++] = (size_t)mu;
            }
        }
        density->shell_off[n_shells] = (size_t)density->n_prims;
    }
    size_t total_nz_c = 0;
    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        const int32_t orig = prim_sort[mu].orig_idx;
        const int32_t small = orig >= n_prim_l;
        const int32_t local_mu = small ? (orig - n_prim_l) : orig;
        const double *src_re = small ? density->s_re : density->l_re;
        const double *src_im = small ? density->s_im : density->l_im;
        const size_t spinor_span = (size_t)(small ? n_prim_s : n_prim_l) * 2u;
        for (int32_t sp = 0; sp < 2; ++sp) {
            const size_t ch = (size_t)mu * 2u + (size_t)sp;
            density->nz_c_off[ch] = total_nz_c;
            for (int32_t ai = 0; ai < n_act; ++ai) {
                int32_t p = density->active_spinors[ai];
                size_t src = (size_t)p * spinor_span + (size_t)local_mu * 2u + (size_t)sp;
                if (src_re[src] != 0.0 || src_im[src] != 0.0) ++total_nz_c;
            }
        }
    }
    density->nz_c_off[n_ch] = total_nz_c;
    density->nz_c_ai = (int32_t *)malloc((total_nz_c > 0 ? total_nz_c : 1u) * sizeof(int32_t));
    density->nz_c_re = (double *)malloc((total_nz_c > 0 ? total_nz_c : 1u) * sizeof(double));
    density->nz_c_im = (double *)malloc((total_nz_c > 0 ? total_nz_c : 1u) * sizeof(double));
    if (!density->nz_c_ai || !density->nz_c_re || !density->nz_c_im) {
        free(prim_sort);
        free(is_active);
        free(spinor_to_act);
        status = AIM_ERR_NOMEM;
        goto cleanup;
    }
    size_t c_pos = 0;
    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        const int32_t orig = prim_sort[mu].orig_idx;
        const int32_t small = orig >= n_prim_l;
        const int32_t local_mu = small ? (orig - n_prim_l) : orig;
        const double *src_re = small ? density->s_re : density->l_re;
        const double *src_im = small ? density->s_im : density->l_im;
        const size_t spinor_span = (size_t)(small ? n_prim_s : n_prim_l) * 2u;
        for (int32_t sp = 0; sp < 2; ++sp) {
            for (int32_t ai = 0; ai < n_act; ++ai) {
                int32_t p = density->active_spinors[ai];
                size_t src = (size_t)p * spinor_span + (size_t)local_mu * 2u + (size_t)sp;
                if (src_re[src] != 0.0 || src_im[src] != 0.0) {
                    density->nz_c_ai[c_pos] = ai;
                    density->nz_c_re[c_pos] = src_re[src];
                    density->nz_c_im[c_pos] = src_im[src];
                    ++c_pos;
                }
            }
        }
    }
    free(prim_sort);
    free(is_active);
    density->prim_cmax = (double *)calloc(n_basis > 0 ? n_basis : 1u, sizeof(double));
    density->prim_log_cmax = (double *)calloc(n_basis > 0 ? n_basis : 1u, sizeof(double));
    if (!density->prim_cmax || !density->prim_log_cmax) {
        free(spinor_to_act);
        status = AIM_ERR_NOMEM;
        goto cleanup;
    }
    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        double pmax = 0.0;
        for (int32_t sp = 0; sp < 2; ++sp) {
            const size_t ch = (size_t)mu * 2u + (size_t)sp;
            for (size_t m = density->nz_c_off[ch]; m < density->nz_c_off[ch + 1u]; ++m) {
                double v = fabs(density->nz_c_re[m]) + fabs(density->nz_c_im[m]);
                if (v > pmax) pmax = v;
            }
        }
        density->prim_cmax[mu] = pmax;
        if (pmax > 0.0) density->prim_log_cmax[mu] = log(pmax);
    }
    {
        enum { AIM_ACC_CHUNK_MAX = 32 };
        int32_t n_chunks = 0;
        for (int32_t sh = 0; sh < n_shells; ++sh) {
            size_t mu = density->shell_off[sh];
            const size_t se = density->shell_off[sh + 1];
            while (mu < se) {
                size_t ce = mu + 1u;
                while (ce < se && density->prim_comp_base[ce] == density->prim_comp_base[mu] &&
                       (ce - mu) < (size_t)AIM_ACC_CHUNK_MAX) {
                    ++ce;
                }
                ++n_chunks;
                mu = ce;
            }
        }
        density->n_acc_chunks = n_chunks;
        density->sh_chunk_off = (size_t *)calloc((size_t)n_shells + 1u, sizeof(size_t));
        density->chunk_prim_off = (size_t *)calloc((size_t)n_chunks + 1u, sizeof(size_t));
        density->chunk_comp_base = (uint8_t *)calloc((n_chunks > 0 ? (size_t)n_chunks : 1u), sizeof(uint8_t));
        density->chunk_act_off = (size_t *)calloc((size_t)n_chunks * 2u + 1u, sizeof(size_t));
        density->chunk_data_off = (size_t *)calloc((size_t)n_chunks * 2u + 1u, sizeof(size_t));
        int32_t *seen_ai = (int32_t *)calloc(n_act > 0 ? (size_t)n_act : 1u, sizeof(int32_t));
        int32_t *ai_to_row = (int32_t *)malloc((n_act > 0 ? (size_t)n_act : 1u) * sizeof(int32_t));
        if (!density->sh_chunk_off || !density->chunk_prim_off || !density->chunk_comp_base ||
            !density->chunk_act_off || !density->chunk_data_off || !seen_ai || !ai_to_row) {
            free(seen_ai); free(ai_to_row); free(spinor_to_act);
            status = AIM_ERR_NOMEM; goto cleanup;
        }
        for (int32_t ai = 0; ai < n_act; ++ai) ai_to_row[ai] = -1;
        int32_t c_idx = 0;
        for (int32_t sh = 0; sh < n_shells; ++sh) {
            density->sh_chunk_off[sh] = (size_t)c_idx;
            size_t mu = density->shell_off[sh];
            const size_t se = density->shell_off[sh + 1];
            while (mu < se) {
                size_t ce = mu + 1u;
                while (ce < se && density->prim_comp_base[ce] == density->prim_comp_base[mu] &&
                       (ce - mu) < (size_t)AIM_ACC_CHUNK_MAX) {
                    ++ce;
                }
                density->chunk_prim_off[c_idx] = mu;
                density->chunk_comp_base[c_idx] = density->prim_comp_base[mu];
                ++c_idx;
                mu = ce;
            }
        }
        density->sh_chunk_off[n_shells] = (size_t)c_idx;
        density->chunk_prim_off[n_chunks] = density->shell_off[n_shells];

        int32_t stamp = 1;
        size_t total_rows = 0, total_data = 0;
        for (int32_t c = 0; c < n_chunks; ++c) {
            const size_t pb = density->chunk_prim_off[c], pe = density->chunk_prim_off[c + 1];
            const size_t k = pe - pb;
            for (int32_t sp = 0; sp < 2; ++sp) {
                const size_t cs = (size_t)c * 2u + (size_t)sp;
                density->chunk_act_off[cs] = total_rows;
                density->chunk_data_off[cs] = total_data;
                size_t n_rows = 0;
                for (size_t mu = pb; mu < pe; ++mu) {
                    const size_t ch = mu * 2u + (size_t)sp;
                    for (size_t m = density->nz_c_off[ch]; m < density->nz_c_off[ch + 1u]; ++m) {
                        int32_t ai = density->nz_c_ai[m];
                        if (seen_ai[ai] != stamp) {
                            seen_ai[ai] = stamp;
                            ++n_rows;
                        }
                    }
                }
                ++stamp;
                total_rows += n_rows;
                total_data += n_rows * k;
            }
        }
        density->chunk_act_off[(size_t)n_chunks * 2u] = total_rows;
        density->chunk_data_off[(size_t)n_chunks * 2u] = total_data;
        density->chunk_ai = (int32_t *)malloc((total_rows > 0 ? total_rows : 1u) * sizeof(int32_t));
        density->chunk_c_re = (double *)calloc((total_data > 0 ? total_data : 1u), sizeof(double));
        density->chunk_c_im = (double *)calloc((total_data > 0 ? total_data : 1u), sizeof(double));
        density->chunk_row_re_max = (double *)calloc((total_rows > 0 ? total_rows : 1u), sizeof(double));
        density->chunk_row_im_max = (double *)calloc((total_rows > 0 ? total_rows : 1u), sizeof(double));
        if (!density->chunk_ai || !density->chunk_c_re || !density->chunk_c_im ||
            !density->chunk_row_re_max || !density->chunk_row_im_max) {
            free(seen_ai); free(ai_to_row); free(spinor_to_act);
            status = AIM_ERR_NOMEM; goto cleanup;
        }
        for (int32_t c = 0; c < n_chunks; ++c) {
            const size_t pb = density->chunk_prim_off[c], pe = density->chunk_prim_off[c + 1];
            const size_t k = pe - pb;
            for (int32_t sp = 0; sp < 2; ++sp) {
                const size_t cs = (size_t)c * 2u + (size_t)sp;
                const size_t row_beg = density->chunk_act_off[cs];
                const size_t row_end = density->chunk_act_off[cs + 1u];
                const size_t n_rows = row_end - row_beg;
                if (n_rows == 0) continue;
                const size_t data_beg = density->chunk_data_off[cs];
                size_t pos = 0;
                for (size_t mu = pb; mu < pe; ++mu) {
                    const size_t ch = mu * 2u + (size_t)sp;
                    for (size_t m = density->nz_c_off[ch]; m < density->nz_c_off[ch + 1u]; ++m) {
                        int32_t ai = density->nz_c_ai[m];
                        if (seen_ai[ai] != stamp) {
                            seen_ai[ai] = stamp;
                            density->chunk_ai[row_beg + pos++] = ai;
                        }
                    }
                }
                ++stamp;
                if (n_rows > 1u) {
                    qsort(&density->chunk_ai[row_beg], n_rows, sizeof(int32_t), aim_wfx_4c_cmp_i32);
                }
                for (size_t r = 0; r < n_rows; ++r) ai_to_row[density->chunk_ai[row_beg + r]] = (int32_t)r;
                for (size_t mu = pb; mu < pe; ++mu) {
                    const size_t j = mu - pb;
                    const size_t ch = mu * 2u + (size_t)sp;
                    for (size_t m = density->nz_c_off[ch]; m < density->nz_c_off[ch + 1u]; ++m) {
                        int32_t r = ai_to_row[density->nz_c_ai[m]];
                        density->chunk_c_re[data_beg + (size_t)r * k + j] = density->nz_c_re[m];
                        density->chunk_c_im[data_beg + (size_t)r * k + j] = density->nz_c_im[m];
                    }
                }
                for (size_t r = 0; r < n_rows; ++r) ai_to_row[density->chunk_ai[row_beg + r]] = -1;
                for (size_t r = 0; r < n_rows; ++r) {
                    double rm = 0.0, im = 0.0;
                    const double *rr = &density->chunk_c_re[data_beg + r * k];
                    const double *ri = &density->chunk_c_im[data_beg + r * k];
                    for (size_t j = 0; j < k; ++j) {
                        double ar = fabs(rr[j]), ai = fabs(ri[j]);
                        if (ar > rm) rm = ar;
                        if (ai > im) im = ai;
                    }
                    density->chunk_row_re_max[row_beg + r] = rm;
                    density->chunk_row_im_max[row_beg + r] = im;
                }
            }
        }
        free(seen_ai);
        free(ai_to_row);
        density->shell_active = (uint8_t *)calloc(n_shells > 0 ? (size_t)n_shells : 1u, sizeof(uint8_t));
        density->chunk_sp_mask = (uint8_t *)calloc(n_chunks > 0 ? (size_t)n_chunks * 2u : 1u, sizeof(uint8_t));
        if (!density->shell_active || !density->chunk_sp_mask) {
            free(spinor_to_act);
            status = AIM_ERR_NOMEM; goto cleanup;
        }
        double max_abs_c = 0.0;
        for (int32_t sh = 0; sh < n_shells; ++sh) {
            const size_t sb = density->shell_off[sh];
            const size_t se = density->shell_off[sh + 1u];
            const aim_prim_term *rep = &density->terms[sb];
            int alpha_ok = (rep->alpha > 0.0 && isfinite(rep->alpha));
            int has_nonzero = 0;
            for (size_t mu = sb; mu < se; ++mu) {
                const double cmax = density->prim_cmax[mu];
                if (!isfinite(cmax)) {
                    max_abs_c = INFINITY;
                    alpha_ok = 0;
                    break;
                }
                if (cmax > 0.0) has_nonzero = 1;
            }
            density->shell_active[sh] = (uint8_t)(alpha_ok && has_nonzero);
        }
        for (int32_t c = 0; c < n_chunks; ++c) {
            const size_t pb = density->chunk_prim_off[c], pe = density->chunk_prim_off[c + 1u];
            const size_t k = pe - pb;
            for (int32_t sp = 0; sp < 2; ++sp) {
                const size_t cs = (size_t)c * 2u + (size_t)sp;
                const size_t n_rows = density->chunk_act_off[cs + 1u] - density->chunk_act_off[cs];
                if (n_rows == 0) continue;
                const size_t data_beg = density->chunk_data_off[cs];
                const size_t count = n_rows * k;
                const double *rr = &density->chunk_c_re[data_beg];
                const double *ri = &density->chunk_c_im[data_beg];
                uint8_t mask = 0u;
                for (size_t q = 0; q < count; ++q) {
                    const double ar = fabs(rr[q]), ai = fabs(ri[q]);
                    if (!isfinite(ar) || !isfinite(ai)) {
                        max_abs_c = INFINITY;
                    } else {
                        if (ar > max_abs_c) max_abs_c = ar;
                        if (ai > max_abs_c) max_abs_c = ai;
                    }
                    if (ar != 0.0) mask |= 1u;
                    if (ai != 0.0) mask |= 2u;
                }
                density->chunk_sp_mask[cs] = mask;
            }
        }
        density->max_abs_chunk_c = max_abs_c;
    }
    size_t nk = 0;
    for (int32_t p = 0; p < n_spinors; ++p) {
        for (int32_t q = 0; q < n_spinors; ++q) {
            size_t d = (size_t)p * (size_t)n_spinors + (size_t)q;
            if (density->d_re[d] != 0.0 || density->d_im[d] != 0.0) {
                density->nz_p[nk] = p;
                density->nz_q[nk] = q;
                density->nz_ai_p[nk] = spinor_to_act[p];
                density->nz_ai_q[nk] = spinor_to_act[q];
                density->nz_re[nk] = density->d_re[d];
                density->nz_im[nk] = density->d_im[d];
                ++nk;
            }
        }
    }
    if (density->has_active_2rdm && density->k2_act_spinors) {
        for (int32_t u = 0; u < density->n_k2_act; ++u) {
            density->k2_act_spinors[u] = spinor_to_act[density->k2_act_spinors[u]];
        }
    }
    free(spinor_to_act);
    aim_wfx_4c_build_j0_table(density);
    {
        aim_em_target em = aim_wfx_bind_4c_em(density);
        int32_t em_rc = aim_wfx_parse_em_extensions(buf, len, &em);
        if (em_rc != AIM_OK) {
            status = em_rc;
            goto cleanup;
        }
    }

cleanup:
    free(charges); free(l_exp); free(s_exp);
    free(l_lxyz); free(s_lxyz);
    free(l_center); free(s_center); free(l_type); free(s_type);
    free(d_re); free(d_im);
    if (status != AIM_OK) {
        aim_wfx_4c_destroy_members(density);
        density = NULL;
    }
    if (status_out) *status_out = status;
    return density;
}

static int aim_wfx_4c_kind(const char *kind)
{
    return (int)aim_wfx_density_kind_from_token(kind);
}

static int32_t aim_wfx_4c_catalog_link(
    const aim_rdm_archive *archive, int64_t state_id, const aim_wfx_state_selector *selector,
    int has_spinor_rdm, aim_rdm_wfx_link *one, aim_rdm_wfx_link *pair)
{
    int has_ci_pair = 0;
    int seen_default = 0, seen_ci = 0, seen_zvec = 0, seen_cc = 0;
    int best_prio = 4;

    if (!selector) {
        for (size_t i = 0; i < aim_rdm_archive_wfx_link_count(archive); ++i) {
            aim_rdm_wfx_link link;
            if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK) return AIM_ERR_PARSE;
            if (link.state_id == state_id && link.rank == 2 &&
                strcmp(link.storage, "RDM_BLOCK") == 0 &&
                aim_wfx_4c_pair_kind_matches(link.density_kind, "CI_UNRELAXED")) {
                has_ci_pair = 1;
                break;
            }
        }
    }

    for (size_t i = 0; i < aim_rdm_archive_wfx_link_count(archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK) return AIM_ERR_PARSE;
        if (link.state_id != state_id || link.rank != 1) continue;
        int kind = aim_wfx_4c_kind(link.density_kind);
        if (strcmp(link.density_kind, "TRANSITION") == 0 ||
            (selector ? (kind != selector->density_kind) : (kind < 0))) continue;
        if (has_spinor_rdm ? strcmp(link.storage, "RDM_BLOCK") != 0 :
                            strcmp(link.storage, "PRIMARY_ORBITALS") != 0) continue;
        if (selector) {
            if (one->wfx_ordinal) return AIM_ERR_PARSE;
            *one = link;
        } else {
            int prio = 3;
            if (kind == AIM_WFX_DEFAULT_ORBITALS) {
                if (seen_default++) return AIM_ERR_PARSE;
                prio = 1;
            } else if (kind == AIM_WFX_ZVEC_RELAXED) {
                if (seen_zvec++) return AIM_ERR_PARSE;
                prio = 2;
            } else if (kind == AIM_WFX_CI_UNRELAXED) {
                if (seen_ci++) return AIM_ERR_PARSE;
                prio = has_ci_pair ? 0 : 3;
            } else if (kind == AIM_WFX_CC_LAMBDA_UNRELAXED || kind == AIM_WFX_EOM_CC_UNRELAXED) {
                /* a coupled-cluster 1-RDM has the pair block of its own kind only (aim_wfx_4c_pair_kind_matches); two
                 * of them in one state, or one beside a CI 1-RDM of the same priority, name no density by themselves */
                if (seen_cc++) return AIM_ERR_PARSE;
                prio = 3;
            } else {
                continue;
            }
            if (prio == best_prio && one->wfx_ordinal) return AIM_ERR_PARSE;
            if (prio < best_prio) {
                best_prio = prio;
                *one = link;
            }
        }
    }
    if (!one->wfx_ordinal) return AIM_ERR_UNSUPPORTED;
    if (aim_wfx_4c_density_kind_is_relaxed(one->density_kind)) return AIM_OK;
    for (size_t i = 0; i < aim_rdm_archive_wfx_link_count(archive); ++i) {
        aim_rdm_wfx_link link;
        if (aim_rdm_archive_wfx_link_info(archive, i, &link) != AIM_OK) return AIM_ERR_PARSE;
        if (link.state_id != state_id || link.rank != 2 || strcmp(link.storage, "RDM_BLOCK") != 0 ||
            !aim_wfx_4c_pair_kind_matches(link.density_kind, one->density_kind)) continue;
        if (pair->wfx_ordinal) return AIM_ERR_PARSE;
        *pair = link;
    }
    return AIM_OK;
}

static int32_t aim_wfx_4c_find_catalog_selection(
    const aim_rdm_archive *archive, const aim_wfx_state_selector *selector, int has_spinor_rdm,
    aim_rdm_wfx_link *one, aim_rdm_wfx_link *pair)
{
    for (size_t i = 0; i < aim_rdm_archive_state_count(archive); ++i) {
        aim_rdm_state state;
        if (aim_rdm_archive_state_info(archive, i, &state) != AIM_OK) return AIM_ERR_PARSE;
        if (!aim_wfx_state_matches(selector, &state)) continue;
        aim_rdm_wfx_link candidate = {0}, candidate_pair = {0};
        int32_t rc = aim_wfx_4c_catalog_link(archive, state.state_id, selector,
                                              has_spinor_rdm, &candidate, &candidate_pair);
        if (rc == AIM_ERR_UNSUPPORTED && selector) continue;
        if (rc != AIM_OK) return rc;
        if (one->wfx_ordinal) return AIM_ERR_PARSE;
        *one = candidate;
        *pair = candidate_pair;
    }
    return selector && !one->wfx_ordinal ? AIM_ERR_UNSUPPORTED : AIM_OK;
}

static int32_t aim_wfx_4c_catalog_record(
    const aim_rdm_archive *archive, const aim_rdm_wfx_link *link, int32_t n, aim_rdm_record *out)
{
    for (size_t i = 0; i < aim_rdm_archive_record_count(archive); ++i) {
        if (aim_rdm_archive_record_info(archive, i, out) != AIM_OK) return AIM_ERR_PARSE;
        if (out->record_id != link->record_id) continue;
        if (out->bra_state_id != link->state_id || out->ket_state_id != link->state_id ||
            out->rank != link->rank || strcmp(out->metric_convention, AIM_RDM_METRIC_ORTHONORMAL_DELTA) != 0)
            return AIM_ERR_PARSE;
        for (size_t j = 0; j < out->n_axes; ++j) {
            if (out->dimensions[j] != (uint64_t)n ||
                strcmp(out->basis_by_axis[j], out->basis_by_axis[0]) != 0 ||
                strcmp(out->species_by_axis[j], "electron") != 0) return AIM_ERR_UNSUPPORTED;
        }
        return AIM_OK;
    }
    return AIM_ERR_PARSE;
}

static int32_t aim_wfx_4c_pair_active_only_coverage(
    const aim_rdm_archive *archive, const aim_rdm_wfx_link *pair, int *active_only_out)
{
    if (!archive || !pair || !active_only_out) return AIM_ERR_ARG;
    *active_only_out = 0;
    size_t matches = 0u;
    for (size_t i = 0u; i < aim_rdm_archive_coverage_count(archive); ++i) {
        aim_rdm_coverage coverage;
        int32_t rc = aim_rdm_archive_coverage_info(archive, i, &coverage);
        if (rc != AIM_OK) return rc;
        if (coverage.state_id != pair->state_id || coverage.rank != 2u || coverage.species_count != 2u ||
            strcmp(coverage.density_kind, pair->density_kind) != 0 ||
            strcmp(coverage.species_by_leg[0], "electron") != 0 ||
            strcmp(coverage.species_by_leg[1], "electron") != 0) continue;
        ++matches;
        if (strcmp(coverage.status, AIM_RDM_COVERAGE_ACTIVE_SPACE_ONLY) != 0) return AIM_OK;
    }
    if (matches == 1u) *active_only_out = 1;
    return AIM_OK;
}

static int aim_wfx_4c_tensor_entry_matches(const aim_rdm_record *record, size_t i, double re, double im)
{
    double rr = record->real_values[i], ri = record->imag_values ? record->imag_values[i] : 0.0;
    return hypot(rr - re, ri - im) <= 5e-13 * fmax(1.0, fmax(hypot(rr, ri), hypot(re, im)));
}

static int32_t aim_wfx_4c_bind_fixed_number_zero_pair(
    const aim_rdm_archive *archive, const aim_rdm_wfx_link *one, aim_wfx_4c_density *d)
{
    for (size_t i = 0u; i < aim_rdm_archive_coverage_count(archive); ++i) {
        aim_rdm_coverage coverage;
        int32_t rc = aim_rdm_archive_coverage_info(archive, i, &coverage);
        if (rc != AIM_OK) return rc;
        if (coverage.state_id != one->state_id || coverage.rank != 2u || coverage.species_count != 2u ||
            strcmp(coverage.density_kind, one->density_kind) != 0 ||
            strcmp(coverage.species_by_leg[0], "electron") != 0 ||
            strcmp(coverage.species_by_leg[1], "electron") != 0 ||
            strcmp(coverage.status, AIM_RDM_COVERAGE_NOT_APPLICABLE) != 0) continue;

        /* Trace and Hermiticity were checked on input. A fixed-number ensemble
         * also needs a positive one-particle density in its orthonormal basis. */
        int diagonal = 1;
        for (size_t k = 0; k < d->n_nz; ++k) {
            if (d->nz_p[k] != d->nz_q[k]) diagonal = 0;
            else if (d->nz_re[k] < -1e-12 || d->nz_re[k] > 1.0 + 1e-8) return AIM_ERR_PARSE;
        }
        if (!diagonal) {
            const int32_t n = d->n_active_spinors;
            size_t count = 0;
            if (!aim_wfx_4c_mul_size((size_t)n, (size_t)n, &count) || count > SIZE_MAX / sizeof(double))
                return AIM_ERR_RANGE;
            double *re = calloc(count, sizeof(double));
            double *im = calloc(count, sizeof(double));
            double *evals = calloc((size_t)n, sizeof(double));
            if (!re || !im || !evals) { free(re); free(im); free(evals); return AIM_ERR_NOMEM; }
            for (size_t k = 0; k < d->n_nz; ++k) {
                size_t entry = (size_t)d->nz_ai_p[k] * (size_t)n + (size_t)d->nz_ai_q[k];
                re[entry] = d->nz_re[k];
                im[entry] = d->nz_im[k];
            }
            rc = aim_hermitian_eig(n, re, im, evals, NULL, NULL);
            for (int32_t k = 0; rc == AIM_OK && k < n; ++k) {
                if (!isfinite(evals[k]) || evals[k] < -1e-12 || evals[k] > 1.0 + 1e-8) rc = AIM_ERR_PARSE;
            }
            free(re); free(im); free(evals);
            if (rc != AIM_OK) return rc;
        }
        d->fixed_number_zero_pair = 1;
        d->pair_unavailable = 0;
        d->xc_tier = AIM_XC_NONE;
        return AIM_OK;
    }
    return AIM_OK;
}

static int32_t aim_wfx_4c_check_catalog_binding(
    const aim_rdm_archive *archive, const aim_rdm_wfx_link *one, const aim_rdm_wfx_link *pair,
    aim_wfx_4c_density *d, int pair_unavailable_marker)
{
    if (strcmp(one->storage, "RDM_BLOCK") != 0) return AIM_OK;
    aim_rdm_record r1;
    int32_t rc = aim_wfx_4c_catalog_record(archive, one, d->n_spinors, &r1);
    if (rc != AIM_OK) return rc;
    for (size_t i = 0; i < r1.value_count; ++i) {
        if (!aim_wfx_4c_tensor_entry_matches(&r1, i, d->d_re[i], d->d_im[i])) return AIM_ERR_PARSE;
    }
    if (!pair->wfx_ordinal) {
        if (aim_wfx_4c_kind(one->density_kind) != AIM_WFX_DEFAULT_ORBITALS) {
            d->pair_unavailable = 1;
            d->xc_tier = AIM_XC_UNAVAILABLE;
        }
        return AIM_OK;
    }
    if (!d->has_active_2rdm) {
        int active_only = 0;
        rc = aim_wfx_4c_pair_active_only_coverage(archive, pair, &active_only);
        if (rc != AIM_OK) return rc;
        if (pair_unavailable_marker && active_only) {
            d->pair_unavailable = 1;
            d->xc_tier = AIM_XC_UNAVAILABLE;
            return AIM_OK;
        }
        return AIM_ERR_UNSUPPORTED;
    }
    aim_rdm_record r2;
    rc = aim_wfx_4c_catalog_record(archive, pair, d->n_k2_act, &r2);
    if (rc != AIM_OK) return rc;
    const size_t n = (size_t)d->n_k2_act;
    const uint64_t *orbital_map = NULL;
    if (strcmp(r1.basis_by_axis[0], r2.basis_by_axis[0]) != 0) {
        for (size_t i = 0; i < aim_rdm_archive_basis_map_count(archive); ++i) {
            aim_rdm_basis_map map;
            if (aim_rdm_archive_basis_map_info(archive, i, &map) != AIM_OK) return AIM_ERR_PARSE;
            if (strcmp(map.basis_id, r2.basis_by_axis[0]) != 0 ||
                strcmp(map.parent_basis_id, r1.basis_by_axis[0]) != 0 ||
                (map.state_id != -1 && map.state_id != one->state_id)) continue;
            if (!map.active_to_parent || map.n_functions != n ||
                map.n_parent_functions != (uint64_t)d->n_spinors) return AIM_ERR_UNSUPPORTED;
            orbital_map = map.active_to_parent;
            break;
        }
        if (!orbital_map) return AIM_ERR_UNSUPPORTED;
    } else if (n != (size_t)d->n_spinors) {
        return AIM_ERR_UNSUPPORTED;
    }
    for (size_t i = 0; i < n; ++i) {
        int32_t active = d->k2_act_spinors[i];
        uint64_t expected = orbital_map ? orbital_map[i] : i;
        if (active < 0 || active >= d->n_active_spinors ||
            (uint64_t)d->active_spinors[active] != expected) return AIM_ERR_PARSE;
    }
    /* The compatibility block uses (p,q,r,s), and the archive uses (p,r,q,s). */
    for (size_t p = 0; p < n; ++p)
        for (size_t q = 0; q < n; ++q)
            for (size_t r = 0; r < n; ++r)
                for (size_t s = 0; s < n; ++s) {
                    size_t legacy = ((p * n + q) * n + r) * n + s;
                    size_t canonical = ((p * n + r) * n + q) * n + s;
                    if (!aim_wfx_4c_tensor_entry_matches(&r2, canonical, d->k2_re[legacy], d->k2_im[legacy]))
                        return AIM_ERR_PARSE;
                }
    return AIM_OK;
}

static aim_wfx_4c_density *aim_wfx_4c_load_buffer_frame_pair(
    const char *raw_buf, size_t raw_len, int32_t frame_index,
    int32_t wfx_state, int32_t pair_wfx_state, const char *density_kind,
    const aim_wfx_state_selector *selector, aim_wfx_state_identity *identity_out,
    aim_wfx_frame_meta *meta_out, int32_t *status_out)
{
    aim_error_detail_clear();
    if (status_out) *status_out = AIM_OK;
    if (!aim_wfx_is_four_component(raw_buf) &&
        !(strstr(raw_buf, "<Quaternion Kramers Spinor Basis>") != NULL &&
          strstr(raw_buf, "<Small Component Primitive Count>") != NULL)) {
        if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
        return NULL;
    }
    if (!aim_wfx_is_complete(raw_buf)) {
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    char *mat_buf = NULL;
    size_t mat_len = 0;
    const char *buf = raw_buf;
    size_t len = raw_len;
    aim_wfx_frame_meta local_meta = {0};
    int has_frames = aim_wfx_has_frames(raw_buf);
    if (has_frames) {
        int32_t frc = aim_wfx_materialize_frame(raw_buf, raw_len, frame_index, &mat_buf, &mat_len,
                                                  &local_meta, status_out);
        if (frc != AIM_OK) return NULL;
        buf = mat_buf;
        len = mat_len;
    } else if (frame_index != 0) {
        if (status_out) *status_out = AIM_ERR_RANGE;
        return NULL;
    }
    {
        const int32_t unique_rc = aim_wfx_check_unique_blocks(buf, NULL);
        if (unique_rc != AIM_OK) {
            free(mat_buf);
            if (status_out) *status_out = unique_rc;
            return NULL;
        }
    }
    aim_rdm_archive *archive = NULL;
    aim_rdm_wfx_link one = {0}, pair = {0};
    int32_t status = AIM_OK;
    if (wfx_state == 0 && (selector || strstr(buf, "<AIM RDM State Catalog>"))) {
        status = aim_wfx_parse_rdm_archive_buffer(buf, &archive);
        if (status == AIM_OK && selector && !archive) status = AIM_ERR_UNSUPPORTED;
        if (status == AIM_OK && archive) {
            status = aim_wfx_4c_find_catalog_selection(archive, selector,
                strstr(buf, "<Kramers State Specific Spinor 1-RDMs>") != NULL, &one, &pair);
        }
        if (status == AIM_OK && one.wfx_ordinal) {
            wfx_state = one.wfx_ordinal;
            density_kind = strcmp(one.storage, "PRIMARY_ORBITALS") == 0 ? "DHF" : one.density_kind;
            pair_wfx_state = pair.wfx_ordinal;
        }
    }
    aim_wfx_4c_density *density = status == AIM_OK ?
        aim_wfx_4c_parse_file(buf, len, wfx_state, pair_wfx_state, density_kind, one.wfx_ordinal != 0, &status) : NULL;
    if (density && one.wfx_ordinal) {
        aim_wfx_state_identity identity = {0};
        const int pair_unavailable_marker = strstr(buf, "<AIM Pair Density Unavailable>") != NULL;
        status = aim_wfx_4c_check_catalog_binding(archive, &one, &pair, density,
                                                   pair_unavailable_marker);
        if (status == AIM_OK) status = aim_rdm_archive_select_state(archive, one.state_id);
        if (status == AIM_OK) status = aim_wfx_identity_from_archive(
            archive, one.wfx_ordinal, aim_wfx_4c_kind(one.density_kind), &identity);
        if (status == AIM_OK && !pair.wfx_ordinal && density->electron_count == 1.0 &&
            identity.solved && identity.converged &&
            (identity.density_kind == AIM_WFX_DEFAULT_ORBITALS || identity.density_kind == AIM_WFX_CI_UNRELAXED) &&
            !strstr(buf, "<AIM Pair Density Unavailable>") &&
            !strstr(buf, "<AIM Exchange-Correlation Functional>"))
            status = aim_wfx_4c_bind_fixed_number_zero_pair(archive, &one, density);
        if (status == AIM_OK) {
            density->state_identity = identity;
            density->state_energy = identity.has_energy ? identity.energy_hartree : NAN;
            density->total_energy = NAN;
            if (identity_out) *identity_out = identity;
        }
        if (status != AIM_OK) {
            aim_wfx_4c_destroy_members(density);
            density = NULL;
        }
    }
    aim_rdm_archive_destroy(archive);
    if (status_out) *status_out = status;
    if (density) {
        density->em_frame_index = has_frames ? frame_index : 0;
        density->em_has_frames = has_frames ? 1 : 0;
        density->em_has_time_metadata =
            aim_find_xml_tag(buf, "<Time>") != NULL ||
            aim_find_xml_tag(buf, "<Time Step Index>") != NULL;
        if (has_frames && !strstr(buf, "<Time Step Index>")) {
            density->em_time_step_index = local_meta.time_step_index;
        }
        density->em_time_dependent_state = aim_wfx_4c_density_has_time_dependent_source_marker(density, buf);
        if (meta_out) {
            meta_out->frame_index = density->em_frame_index;
            meta_out->time_step_index = density->em_time_step_index;
            meta_out->time_au = density->em_time_au;
            meta_out->has_nuclear_velocities = density->nuclear_vel != NULL;
            meta_out->has_external_field = density->em_has_field_frame;
        }
    }
    free(mat_buf);
    return density;
}

AIM_INTERNAL aim_wfx_4c_density *aim_wfx_4c_load_buffer_frame(
    const char *raw_buf, size_t raw_len, int32_t frame_index,
    int32_t wfx_state, const char *density_kind, aim_wfx_frame_meta *meta_out, int32_t *status_out)
{
    /* -1 preserves the legacy behavior: pair ordinal follows the selected 1-RDM ordinal. */
    return aim_wfx_4c_load_buffer_frame_pair(
        raw_buf, raw_len, frame_index, wfx_state, -1, density_kind, NULL, NULL, meta_out, status_out);
}

aim_wfx_4c_density *aim_wfx_4c_density_load_state(
    const char *wfx_path, int32_t wfx_state, const char *density_kind, int32_t *status_out)
{
    if (status_out) *status_out = AIM_OK;
    if (!wfx_path || wfx_state < 1 || !density_kind || !*density_kind || strlen(density_kind) >= 64) {
        if (status_out) *status_out = AIM_ERR_ARG;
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
        buf, len, 0, wfx_state, density_kind, NULL, status_out);
    free(buf);
    return density;
}

aim_wfx_4c_density *aim_wfx_4c_density_load_state_pair(
    const char *wfx_path, int32_t wfx_state, const char *density_kind,
    int32_t pair_wfx_state, int32_t *status_out)
{
    if (status_out) *status_out = AIM_OK;
    if (!wfx_path || wfx_state < 1 || pair_wfx_state < 0 || !density_kind || !*density_kind ||
        strlen(density_kind) >= 64) {
        if (status_out) *status_out = AIM_ERR_ARG;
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
    aim_wfx_4c_density *density = aim_wfx_4c_load_buffer_frame_pair(
        buf, len, 0, wfx_state, pair_wfx_state, density_kind, NULL, NULL, NULL, status_out);
    free(buf);
    return density;
}

aim_wfx_4c_density *aim_wfx_4c_density_load_state_identity(
    const char *path, const aim_wfx_state_selector *selector,
    aim_wfx_state_identity *identity_out, int32_t *status_out)
{
    if (!path || !*path || !aim_wfx_state_selector_valid(selector)) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    if (aim_h5_file_has_magic(path)) {
        int32_t rc = aim_h5_validate_exact_state_path(path);
        if (rc != AIM_OK) {
            if (status_out) *status_out = rc;
            return NULL;
        }
    }
    size_t len = 0;
    char *buf = aim_wfx_read_entire_file(path, &len, status_out);
    if (!buf) return NULL;
    aim_wfx_4c_density *density = aim_wfx_4c_load_buffer_frame_pair(
        buf, len, 0, 0, 0, NULL, selector, identity_out, NULL, status_out);
    free(buf);
    return density;
}

aim_wfx_4c_density *aim_wfx_4c_density_load_project_state(const char *path, int32_t *status_out)
{
    if (!path || !*path) { if (status_out) *status_out = AIM_ERR_ARG; return NULL; }
    size_t len = 0;
    char *buf = aim_wfx_read_entire_file(path, &len, status_out);
    if (!buf) return NULL;
    aim_wfx_4c_density *density = aim_wfx_4c_load_buffer_frame(buf, len, 0, 0, NULL, NULL, status_out);
    free(buf);
    return density;
}

void aim_wfx_4c_density_destroy(aim_wfx_4c_density *density)
{
    aim_wfx_4c_destroy_members(density);
}

int32_t aim_wfx_4c_density_get_state_identity(
    const aim_wfx_4c_density *density, aim_wfx_state_identity *identity_out)
{
    if (!density || !identity_out) return AIM_ERR_ARG;
    *identity_out = density->state_identity;
    if (!identity_out->identity_record_present) {
        identity_out->state_id = -1;
        identity_out->native_root = -1;
        identity_out->native_root_index_base = -1;
        identity_out->wfx_state = density->wfx_state;
        identity_out->density_kind = aim_wfx_4c_kind(density->density_kind);
    }
    return AIM_OK;
}

int32_t aim_wfx_4c_density_get_state(
    const aim_wfx_4c_density *density, int32_t *wfx_state_out, char *density_kind_out,
    int32_t density_kind_capacity, int32_t *source_root_out, int32_t *source_symmetry_out,
    double *electron_count_out, double *rdm_trace_out)
{
    if (!density || !wfx_state_out || !density_kind_out || density_kind_capacity < 1 || !source_root_out ||
        !source_symmetry_out || !electron_count_out || !rdm_trace_out) return AIM_ERR_ARG;
    size_t kind_len = strlen(density->density_kind) + 1;
    if (kind_len > (size_t)density_kind_capacity) return AIM_ERR_RANGE;
    *wfx_state_out = density->wfx_state;
    memcpy(density_kind_out, density->density_kind, kind_len);
    *source_root_out = density->source_root;
    *source_symmetry_out = density->source_symmetry;
    *electron_count_out = density->electron_count;
    *rdm_trace_out = density->rdm_trace;
    return AIM_OK;
}

int32_t aim_wfx_4c_density_get_rdm(const aim_wfx_4c_density *density, int32_t *n_spinors_out, int32_t capacity,
                                     double *re_out, double *im_out)
{
    if (!density || !n_spinors_out || (!re_out != !im_out)) return AIM_ERR_ARG;
    *n_spinors_out = density->n_spinors;
    if (!re_out) return AIM_OK;
    size_t nn = (size_t)density->n_spinors * (size_t)density->n_spinors;
    if (capacity < 0 || (size_t)capacity < nn) return AIM_ERR_RANGE;
    memcpy(re_out, density->d_re, nn * sizeof(double));
    memcpy(im_out, density->d_im, nn * sizeof(double));
    return AIM_OK;
}

int32_t aim_wfx_4c_density_xc_info(
    const aim_wfx_4c_density *density, int32_t *xc_tier_out, double *trunc_residual_out, double *lambda_c_out)
{
    if (!density) return AIM_ERR_ARG;
    if (xc_tier_out) *xc_tier_out = density->pair_unavailable ? AIM_XC_UNAVAILABLE : density->xc_tier;
    if (trunc_residual_out) *trunc_residual_out = density->pair_unavailable ? NAN : 0.0;
    if (lambda_c_out) *lambda_c_out = 0.0;
    return AIM_OK;
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL double aim_wfx_4c_density_min_alpha(const aim_wfx_4c_density *density)
{
    if (!density || !density->terms || density->n_prims <= 0) return 0.0;
    double min_a = 0.0;
    for (int32_t i = 0; i < density->n_prims; ++i) {
        if (density->prim_comp_base && density->prim_comp_base[i] != 0u) continue;
        double a = density->terms[i].alpha;
        if (a > 0.0 && (min_a == 0.0 || a < min_a)) min_a = a;
    }
    return min_a;
}
#endif

static void aim_wfx_4c_monom_poly1d(int k, double alpha, double x, int32_t deriv_order, double out[3])
{
    double xp = 1.0, xm1 = 0.0, xm2 = 0.0;
    for (int i = 0; i < k; ++i) {
        xm2 = xm1;
        xm1 = xp;
        xp *= x;
    }
    out[0] = xp;
    if (deriv_order >= 1) {
        out[1] = (k > 0 ? (double)k * xm1 : 0.0) - 2.0 * alpha * x * xp;
    }
    if (deriv_order >= 2) {
        out[2] = (k > 1 ? (double)(k * (k - 1)) * xm2 : 0.0)
                 - 2.0 * alpha * (double)(2 * k + 1) * xp
                 + 4.0 * alpha * alpha * x * x * xp;
    }
}

static void aim_wfx_4c_fill_poly1d_upto(double x, double alpha, int32_t deriv_order,
                                        int32_t lmax, double tab[AIM_MAX_PRIM_L + 1][3])
{
    const double a2 = 2.0 * alpha;
    const double a4x2 = 4.0 * alpha * alpha * x * x;
    double xm2 = 0.0, xm1 = 0.0, xp = 1.0;
    for (int k = 0; k <= lmax; ++k) {
        tab[k][0] = xp;
        if (deriv_order >= 1) {
            tab[k][1] = (k > 0 ? (double)k * xm1 : 0.0) - a2 * x * xp;
        }
        if (deriv_order >= 2) {
            tab[k][2] = (k > 1 ? (double)(k * (k - 1)) * xm2 : 0.0)
                        - a2 * (double)(2 * k + 1) * xp
                        + a4x2 * xp;
        }
        xm2 = xm1;
        xm1 = xp;
        xp *= x;
    }
}

static void aim_wfx_4c_fill_poly1d(double x, double alpha, int32_t deriv_order,
                                      double tab[AIM_MAX_PRIM_L + 1][3])
{
    aim_wfx_4c_fill_poly1d_upto(x, alpha, deriv_order, AIM_MAX_PRIM_L, tab);
}

static inline size_t aim_wfx_4c_act_jet_index(int32_t act_idx, int32_t component, int32_t jet, int32_t n_jets)
{
    return (((size_t)act_idx * 4u + (size_t)component) * (size_t)n_jets + (size_t)jet);
}

/* Return Re[D * conjugate(A) * B] using paired real and imaginary components. */
static inline double aim_wfx_4c_density_product(double d_re, double d_im,
                                                    double a_re, double a_im, double b_re, double b_im)
{
    double ab_re = a_re * b_re + a_im * b_im;
    double ab_im = a_re * b_im - a_im * b_re;
    return d_re * ab_re - d_im * ab_im;
}

static int aim_wfx_4c_scratch_doubles(const aim_wfx_4c_density *density, size_t *scratch_out)
{
    size_t active = 0;
    if (!density || !scratch_out) return 0;
    int32_t n_act = density->n_active_spinors > 0 ? density->n_active_spinors : 1;
    if (!aim_wfx_4c_mul_size((size_t)n_act, 80, &active) || active > SIZE_MAX / sizeof(double)) return 0;
    *scratch_out = active;
    return 1;
}

static int aim_wfx_4c_accum_jets(
    const aim_wfx_4c_density *density, const double xyz[3], int32_t deriv_order,
    double *psi_re, double *psi_im)
{
    const int32_t n_shells = density->n_shells;
    const int32_t n_act = density->n_active_spinors;
    const int32_t n_jets = deriv_order == 0 ? 1 : (deriv_order == 1 ? 4 : 10);
    const size_t spinor_stride = (size_t)n_act * 4u * (size_t)n_jets;
    memset(psi_re, 0, spinor_stride * sizeof(double));
    memset(psi_im, 0, spinor_stride * sizeof(double));

    double tx[AIM_MAX_PRIM_L + 1][3], ty[AIM_MAX_PRIM_L + 1][3], tz[AIM_MAX_PRIM_L + 1][3];
    double b_mat[32][10];
    int have_prev = 0, any_act = 0;
    double prev_cx = 0.0, prev_cy = 0.0, prev_cz = 0.0, prev_a = 0.0;
    double prev_dx = 0.0, prev_dy = 0.0, prev_dz = 0.0, prev_r2 = 0.0, prev_env = 0.0;
    for (int32_t sh = 0; sh < n_shells; ++sh) {
        const size_t sb = density->shell_off[sh];
        const aim_prim_term *rep = &density->terms[sb];
        const double last_a = rep->alpha;
        double dx, dy, dz, r2, e_env;
        if (have_prev && rep->center[0] == prev_cx && rep->center[1] == prev_cy &&
            rep->center[2] == prev_cz) {
            dx = prev_dx; dy = prev_dy; dz = prev_dz; r2 = prev_r2;
            if (last_a == prev_a) {
                e_env = prev_env;
            } else {
                if (isfinite(r2) && last_a * r2 > 80.0) continue;
                e_env = exp(-last_a * r2);
                prev_a = last_a;
                prev_env = e_env;
            }
        } else {
            dx = xyz[0] - rep->center[0];
            dy = xyz[1] - rep->center[1];
            dz = xyz[2] - rep->center[2];
            r2 = dx * dx + dy * dy + dz * dz;
            prev_cx = rep->center[0]; prev_cy = rep->center[1]; prev_cz = rep->center[2];
            prev_dx = dx; prev_dy = dy; prev_dz = dz; prev_r2 = r2;
            prev_a = last_a;
            have_prev = 1;
            if (isfinite(r2) && last_a * r2 > 80.0) {
                prev_env = 0.0;
                continue;
            }
            e_env = exp(-last_a * r2);
            prev_env = e_env;
        }
        if (e_env == 0.0) continue;
        int poly_ready = 0;
        const int32_t sh_lmax = density->j0_sh_lmax ? (int32_t)density->j0_sh_lmax[sh] : AIM_MAX_PRIM_L;

        const size_t ch_beg = density->sh_chunk_off[sh];
        const size_t ch_end = density->sh_chunk_off[sh + 1];
        for (size_t c = ch_beg; c < ch_end; ++c) {
            const size_t pb = density->chunk_prim_off[c];
            const size_t pe = density->chunk_prim_off[c + 1];
            const size_t k = pe - pb;
            double bmax_c = 0.0;
            double chunk_bm = 0.0;
            for (size_t j = 0; j < k; ++j) {
                const size_t mu = pb + j;
                const aim_prim_term *term = &density->terms[mu];
                const double *px, *py, *pz;
                double jx[3], jy[3], jz[3];
                int32_t lx = term->exp_xyz[0], ly = term->exp_xyz[1], lz = term->exp_xyz[2];
                if (lx <= AIM_MAX_PRIM_L && ly <= AIM_MAX_PRIM_L && lz <= AIM_MAX_PRIM_L) {
                    if (!poly_ready) {
                        aim_wfx_4c_fill_poly1d_upto(dx, last_a, deriv_order, sh_lmax, tx);
                        aim_wfx_4c_fill_poly1d_upto(dy, last_a, deriv_order, sh_lmax, ty);
                        aim_wfx_4c_fill_poly1d_upto(dz, last_a, deriv_order, sh_lmax, tz);
                        poly_ready = 1;
                    }
                    px = tx[lx]; py = ty[ly]; pz = tz[lz];
                } else {
                    aim_wfx_4c_monom_poly1d(lx, last_a, dx, deriv_order, jx);
                    aim_wfx_4c_monom_poly1d(ly, last_a, dy, deriv_order, jy);
                    aim_wfx_4c_monom_poly1d(lz, last_a, dz, deriv_order, jz);
                    px = jx; py = jy; pz = jz;
                }
                double * restrict bv = b_mat[j];
                double bm = 0.0;
                bv[0] = (px[0] * py[0] * pz[0]) * e_env;
                if (fabs(bv[0]) > bm) bm = fabs(bv[0]);
                if (deriv_order >= 1) {
                    bv[1] = (px[1] * py[0] * pz[0]) * e_env;
                    bv[2] = (px[0] * py[1] * pz[0]) * e_env;
                    bv[3] = (px[0] * py[0] * pz[1]) * e_env;
                    for (int q = 1; q < 4; ++q) { double av = fabs(bv[q]); if (av > bm) bm = av; }
                }
                if (deriv_order >= 2) {
                    bv[4] = (px[2] * py[0] * pz[0]) * e_env;
                    bv[5] = (px[1] * py[1] * pz[0]) * e_env;
                    bv[6] = (px[1] * py[0] * pz[1]) * e_env;
                    bv[7] = (px[0] * py[2] * pz[0]) * e_env;
                    bv[8] = (px[0] * py[1] * pz[1]) * e_env;
                    bv[9] = (px[0] * py[0] * pz[2]) * e_env;
                    for (int q = 4; q < 10; ++q) { double av = fabs(bv[q]); if (av > bm) bm = av; }
                }
                if (bm > chunk_bm) chunk_bm = bm;
                const double w = bm * density->prim_cmax[mu];
                if (w > bmax_c) bmax_c = w;
            }
            if (bmax_c <= 1e-18) continue;
            any_act = 1;

            const int32_t comp_base = (int32_t)density->chunk_comp_base[c];
            if (deriv_order == 2) {
                for (int32_t sp = 0; sp < 2; ++sp) {
                    const size_t cs = c * 2u + (size_t)sp;
                    const size_t rb = density->chunk_act_off[cs];
                    const size_t re_idx = density->chunk_act_off[cs + 1u];
                    if (rb == re_idx) continue;
                    const size_t db = density->chunk_data_off[cs];
                    const size_t comp_off = (size_t)(comp_base + sp) * 10u;
                    const double * restrict cr_base = density->chunk_c_re + db;
                    const double * restrict ci_base = density->chunk_c_im + db;
                    const double * restrict rmax_re = density->chunk_row_re_max;
                    const double * restrict rmax_im = density->chunk_row_im_max;
                    if (k == 1u) {
                        const double * restrict bv = b_mat[0];
                        for (size_t r = rb; r < re_idx; ++r) {
                            const int do_re = (chunk_bm * rmax_re[r]) > 1e-19;
                            const int do_im = (chunk_bm * rmax_im[r]) > 1e-19;
                            if (!do_re && !do_im) continue;
                            const size_t base = (size_t)density->chunk_ai[r] * 40u + comp_off;
                            if (do_re) {
                                const double cr0 = cr_base[r - rb];
                                double * restrict dst_re = psi_re + base;
                                for (int32_t q = 0; q < 10; ++q) dst_re[q] += cr0 * bv[q];
                            }
                            if (do_im) {
                                const double ci0 = ci_base[r - rb];
                                double * restrict dst_im = psi_im + base;
                                for (int32_t q = 0; q < 10; ++q) dst_im[q] += ci0 * bv[q];
                            }
                        }
                    } else {
                        for (size_t r = rb; r < re_idx; ++r) {
                            const int do_re = (chunk_bm * rmax_re[r]) > 1e-19;
                            const int do_im = (chunk_bm * rmax_im[r]) > 1e-19;
                            if (!do_re && !do_im) continue;
                            const size_t base = (size_t)density->chunk_ai[r] * 40u + comp_off;
                            if (do_re) {
                                const double * restrict cr = cr_base + (r - rb) * k;
                                double ar0 = 0.0, ar1 = 0.0, ar2 = 0.0, ar3 = 0.0, ar4 = 0.0;
                                double ar5 = 0.0, ar6 = 0.0, ar7 = 0.0, ar8 = 0.0, ar9 = 0.0;
                                for (size_t j = 0; j < k; ++j) {
                                    const double crj = cr[j];
                                    const double * restrict bv = b_mat[j];
                                    ar0 += crj * bv[0]; ar1 += crj * bv[1]; ar2 += crj * bv[2];
                                    ar3 += crj * bv[3]; ar4 += crj * bv[4]; ar5 += crj * bv[5];
                                    ar6 += crj * bv[6]; ar7 += crj * bv[7]; ar8 += crj * bv[8];
                                    ar9 += crj * bv[9];
                                }
                                double * restrict dst_re = psi_re + base;
                                dst_re[0] += ar0; dst_re[1] += ar1; dst_re[2] += ar2; dst_re[3] += ar3; dst_re[4] += ar4;
                                dst_re[5] += ar5; dst_re[6] += ar6; dst_re[7] += ar7; dst_re[8] += ar8; dst_re[9] += ar9;
                            }
                            if (do_im) {
                                const double * restrict ci = ci_base + (r - rb) * k;
                                double ai0 = 0.0, ai1 = 0.0, ai2 = 0.0, ai3 = 0.0, ai4 = 0.0;
                                double ai5 = 0.0, ai6 = 0.0, ai7 = 0.0, ai8 = 0.0, ai9 = 0.0;
                                for (size_t j = 0; j < k; ++j) {
                                    const double cij = ci[j];
                                    const double * restrict bv = b_mat[j];
                                    ai0 += cij * bv[0]; ai1 += cij * bv[1]; ai2 += cij * bv[2];
                                    ai3 += cij * bv[3]; ai4 += cij * bv[4]; ai5 += cij * bv[5];
                                    ai6 += cij * bv[6]; ai7 += cij * bv[7]; ai8 += cij * bv[8];
                                    ai9 += cij * bv[9];
                                }
                                double * restrict dst_im = psi_im + base;
                                dst_im[0] += ai0; dst_im[1] += ai1; dst_im[2] += ai2; dst_im[3] += ai3; dst_im[4] += ai4;
                                dst_im[5] += ai5; dst_im[6] += ai6; dst_im[7] += ai7; dst_im[8] += ai8; dst_im[9] += ai9;
                            }
                        }
                    }
                }
            } else if (deriv_order == 1) {
                for (int32_t sp = 0; sp < 2; ++sp) {
                    const size_t cs = c * 2u + (size_t)sp;
                    const size_t rb = density->chunk_act_off[cs];
                    const size_t re_idx = density->chunk_act_off[cs + 1u];
                    if (rb == re_idx) continue;
                    const size_t db = density->chunk_data_off[cs];
                    const size_t comp_off = (size_t)(comp_base + sp) * 4u;
                    const double * restrict cr_base = density->chunk_c_re + db;
                    const double * restrict ci_base = density->chunk_c_im + db;
                    const double * restrict rmax_re = density->chunk_row_re_max;
                    const double * restrict rmax_im = density->chunk_row_im_max;
                    for (size_t r = rb; r < re_idx; ++r) {
                        const int do_re = (chunk_bm * rmax_re[r]) > 1e-19;
                        const int do_im = (chunk_bm * rmax_im[r]) > 1e-19;
                        if (!do_re && !do_im) continue;
                        const size_t base = (size_t)density->chunk_ai[r] * 16u + comp_off;
                        if (do_re) {
                            const double * restrict cr = cr_base + (r - rb) * k;
                            double ar0 = 0.0, ar1 = 0.0, ar2 = 0.0, ar3 = 0.0;
                            for (size_t j = 0; j < k; ++j) {
                                const double crj = cr[j];
                                const double * restrict bv = b_mat[j];
                                ar0 += crj * bv[0]; ar1 += crj * bv[1];
                                ar2 += crj * bv[2]; ar3 += crj * bv[3];
                            }
                            double * restrict dst_re = psi_re + base;
                            dst_re[0] += ar0; dst_re[1] += ar1; dst_re[2] += ar2; dst_re[3] += ar3;
                        }
                        if (do_im) {
                            const double * restrict ci = ci_base + (r - rb) * k;
                            double ai0 = 0.0, ai1 = 0.0, ai2 = 0.0, ai3 = 0.0;
                            for (size_t j = 0; j < k; ++j) {
                                const double cij = ci[j];
                                const double * restrict bv = b_mat[j];
                                ai0 += cij * bv[0]; ai1 += cij * bv[1];
                                ai2 += cij * bv[2]; ai3 += cij * bv[3];
                            }
                            double * restrict dst_im = psi_im + base;
                            dst_im[0] += ai0; dst_im[1] += ai1; dst_im[2] += ai2; dst_im[3] += ai3;
                        }
                    }
                }
            } else {
                for (int32_t sp = 0; sp < 2; ++sp) {
                    const size_t cs = c * 2u + (size_t)sp;
                    const size_t rb = density->chunk_act_off[cs];
                    const size_t re_idx = density->chunk_act_off[cs + 1u];
                    if (rb == re_idx) continue;
                    const size_t db = density->chunk_data_off[cs];
                    const size_t comp_off = (size_t)(comp_base + sp);
                    const double * restrict cr_base = density->chunk_c_re + db;
                    const double * restrict ci_base = density->chunk_c_im + db;
                    const double * restrict rmax_re = density->chunk_row_re_max;
                    const double * restrict rmax_im = density->chunk_row_im_max;
                    for (size_t r = rb; r < re_idx; ++r) {
                        const int do_re = (chunk_bm * rmax_re[r]) > 1e-19;
                        const int do_im = (chunk_bm * rmax_im[r]) > 1e-19;
                        if (!do_re && !do_im) continue;
                        const size_t base = (size_t)density->chunk_ai[r] * 4u + comp_off;
                        if (do_re) {
                            const double * restrict cr = cr_base + (r - rb) * k;
                            double ar0 = 0.0;
                            for (size_t j = 0; j < k; ++j) ar0 += cr[j] * b_mat[j][0];
                            psi_re[base] += ar0;
                        }
                        if (do_im) {
                            const double * restrict ci = ci_base + (r - rb) * k;
                            double ai0 = 0.0;
                            for (size_t j = 0; j < k; ++j) ai0 += ci[j] * b_mat[j][0];
                            psi_im[base] += ai0;
                        }
                    }
                }
            }
        }
    }
    return any_act;
}

AIM_INTERNAL int32_t aim_wfx_4c_eval_amplitudes(
    const aim_wfx_4c_density *density, const double xyz[3],
    double *psi_re_out, double *psi_im_out, double *chi_buf)
{
    (void)chi_buf;
    if (!density || !xyz || !psi_re_out || !psi_im_out) return AIM_ERR_ARG;
    if (!aim_coords_ok(xyz, 3)) return AIM_ERR_RANGE;
    if (density->n_active_spinors <= 0) return AIM_OK;
    aim_wfx_4c_accum_jets(density, xyz, 0, psi_re_out, psi_im_out);
    return AIM_OK;
}

int32_t aim_wfx_4c_density_eval_pair_density(
    const aim_wfx_4c_density *density, aim_int n_pts,
    const double *r1_xyz_bohr, const double *r2_xyz_bohr,
    double *rho2_out, double *rho2_hartree_out, double *rho2_xc_out)
{
    if (!density || n_pts < 0 || (n_pts > 0 && (!r1_xyz_bohr || !r2_xyz_bohr))) return AIM_ERR_ARG;
    if (density->pair_unavailable || density->xc_tier == AIM_XC_UNAVAILABLE) return AIM_ERR_UNSUPPORTED;
    if (n_pts == 0) return AIM_OK;
    if ((uint64_t)n_pts > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;
    for (aim_int i = 0; i < n_pts; ++i) {
        if (!aim_coords_ok(&r1_xyz_bohr[3 * i], 3) || !aim_coords_ok(&r2_xyz_bohr[3 * i], 3)) {
            return AIM_ERR_RANGE;
        }
    }
    const int32_t n_act = density->n_active_spinors;
    if (n_act <= 0) {
        for (aim_int i = 0; i < n_pts; ++i) {
            if (rho2_out) rho2_out[i] = 0.0;
            if (rho2_hartree_out) rho2_hartree_out[i] = 0.0;
            if (rho2_xc_out) rho2_xc_out[i] = 0.0;
        }
        return AIM_OK;
    }
    const size_t stride = (size_t)n_act * 4u;
    const size_t nk = density->has_active_2rdm ? (size_t)density->n_k2_act : 0u;
    double *psi1_r = (double *)malloc(stride * sizeof(double));
    double *psi1_i = (double *)malloc(stride * sizeof(double));
    double *psi2_r = (double *)malloc(stride * sizeof(double));
    double *psi2_i = (double *)malloc(stride * sizeof(double));
    double *A_re = nk ? (double *)calloc(nk * nk, sizeof(double)) : NULL;
    double *A_im = nk ? (double *)calloc(nk * nk, sizeof(double)) : NULL;
    double *B_re = nk ? (double *)calloc(nk * nk, sizeof(double)) : NULL;
    double *B_im = nk ? (double *)calloc(nk * nk, sizeof(double)) : NULL;
    if (!psi1_r || !psi1_i || !psi2_r || !psi2_i || (nk && (!A_re || !A_im || !B_re || !B_im))) {
        free(psi1_r); free(psi1_i); free(psi2_r); free(psi2_i);
        free(A_re); free(A_im); free(B_re); free(B_im);
        return AIM_ERR_NOMEM;
    }

    for (aim_int idx = 0; idx < n_pts; ++idx) {
        aim_wfx_4c_accum_jets(density, &r1_xyz_bohr[3 * idx], 0, psi1_r, psi1_i);
        aim_wfx_4c_accum_jets(density, &r2_xyz_bohr[3 * idx], 0, psi2_r, psi2_i);
        double rho1 = 0.0, rho2 = 0.0;
        double M_re[4][4] = {{0.0}}, M_im[4][4] = {{0.0}};
        for (size_t k = 0; k < density->n_nz; ++k) {
            int32_t p = density->nz_ai_p[k], q = density->nz_ai_q[k];
            double dr = density->nz_re[k], di = density->nz_im[k];
            const size_t pb = (size_t)p * 4u, qb = (size_t)q * 4u, sb = qb;
            for (int32_t c1 = 0; c1 < 4; ++c1) {
                double p1r = psi1_r[pb + c1], p1i = psi1_i[pb + c1];
                double q1r = psi1_r[qb + c1], q1i = psi1_i[qb + c1];
                double p2r = psi2_r[pb + c1], p2i = psi2_i[pb + c1];
                double q2r = psi2_r[qb + c1], q2i = psi2_i[qb + c1];
                rho1 += aim_wfx_4c_density_product(dr, di, p1r, p1i, q1r, q1i);
                rho2 += aim_wfx_4c_density_product(dr, di, p2r, p2i, q2r, q2i);
                /* M[c1][c2] += D_{ps} * conj(psi1[p,c1]) * psi2[s,c2] */
                double dp1r = dr * p1r + di * p1i;
                double dp1i = di * p1r - dr * p1i;
                for (int32_t c2 = 0; c2 < 4; ++c2) {
                    double s2r = psi2_r[sb + c2], s2i = psi2_i[sb + c2];
                    M_re[c1][c2] += dp1r * s2r - dp1i * s2i;
                    M_im[c1][c2] += dp1r * s2i + dp1i * s2r;
                }
            }
        }
        double hartree = rho1 * rho2;
        double x_term = 0.0;
        for (int32_t c1 = 0; c1 < 4; ++c1) {
            for (int32_t c2 = 0; c2 < 4; ++c2) {
                x_term -= M_re[c1][c2] * M_re[c1][c2] + M_im[c1][c2] * M_im[c1][c2];
            }
        }
        double cum = 0.0;
        if (nk > 0) {
            for (size_t u = 0; u < nk; ++u) {
                int32_t pu = density->k2_act_spinors[u];
                const double *p1r = psi1_r + (size_t)pu * 4u, *p1i = psi1_i + (size_t)pu * 4u;
                const double *p2r = psi2_r + (size_t)pu * 4u, *p2i = psi2_i + (size_t)pu * 4u;
                for (size_t v = 0; v < nk; ++v) {
                    int32_t pv = density->k2_act_spinors[v];
                    const double *q1r = psi1_r + (size_t)pv * 4u, *q1i = psi1_i + (size_t)pv * 4u;
                    const double *q2r = psi2_r + (size_t)pv * 4u, *q2i = psi2_i + (size_t)pv * 4u;
                    double a_r = 0.0, a_i = 0.0, b_r = 0.0, b_i = 0.0;
                    for (int32_t c = 0; c < 4; ++c) {
                        a_r += p1r[c] * q1r[c] + p1i[c] * q1i[c];
                        a_i += p1r[c] * q1i[c] - p1i[c] * q1r[c];
                        b_r += p2r[c] * q2r[c] + p2i[c] * q2i[c];
                        b_i += p2r[c] * q2i[c] - p2i[c] * q2r[c];
                    }
                    A_re[u * nk + v] = a_r; A_im[u * nk + v] = a_i;
                    B_re[u * nk + v] = b_r; B_im[u * nk + v] = b_i;
                }
            }
            for (size_t x = 0; x < nk; ++x) {
                for (size_t y = 0; y < nk; ++y) {
                    double t_r = 0.0, t_i = 0.0;
                    for (size_t u = 0; u < nk; ++u) {
                        for (size_t v = 0; v < nk; ++v) {
                            size_t uv = u * nk + v;
                            size_t i4 = (uv * nk + x) * nk + y;
                            double lr = density->k2_cum_re[i4], li = density->k2_cum_im[i4];
                            if (lr == 0.0 && li == 0.0) continue;
                            double ar = A_re[uv], ai = A_im[uv];
                            t_r += lr * ar - li * ai;
                            t_i += lr * ai + li * ar;
                        }
                    }
                    size_t xy = x * nk + y;
                    cum += t_r * B_re[xy] - t_i * B_im[xy];
                }
            }
        }
        double xc = density->fixed_number_zero_pair ? -hartree : x_term + cum;
        if (rho2_hartree_out) rho2_hartree_out[idx] = hartree;
        if (rho2_xc_out) rho2_xc_out[idx] = xc;
        if (rho2_out) rho2_out[idx] = hartree + xc;
    }

    free(psi1_r); free(psi1_i); free(psi2_r); free(psi2_i);
    free(A_re); free(A_im); free(B_re); free(B_im);
    return AIM_OK;
}

/* The contraction of the spinor 1-RDM over the components component_lo .. component_hi - 1 of the four (large alpha and beta,
 * small alpha and beta): 0..4 is J^0, 0..2 the large-component density and 2..4 the small-component density, whose sum
 * they are. */
static int32_t aim_wfx_4c_density_eval_components(
    const aim_wfx_4c_density *density, const double xyz[3], int32_t deriv_order, double *scratch,
    int32_t component_lo, int32_t component_hi,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    if (!density || !xyz || !scratch || !rho_out || deriv_order < 0 || deriv_order > 2 ||
        (deriv_order >= 1 && !grad_out) || (deriv_order >= 2 && !hess_out) ||
        component_lo < 0 || component_hi > 4 || component_lo >= component_hi) return AIM_ERR_ARG;
    if (!aim_coords_ok(xyz, 3)) return AIM_ERR_RANGE;
    const int32_t n_act = density->n_active_spinors;
    if (n_act <= 0) {
        *rho_out = 0.0;
        if (grad_out && deriv_order >= 1) memset(grad_out, 0, 3 * sizeof(double));
        if (hess_out && deriv_order >= 2) memset(hess_out, 0, 9 * sizeof(double));
        return AIM_OK;
    }

    const int32_t n_jets = deriv_order == 0 ? 1 : (deriv_order == 1 ? 4 : 10);
    const size_t spinor_stride = (size_t)n_act * 4u * (size_t)n_jets;
    double *psi_re = scratch;
    double *psi_im = scratch + spinor_stride;
    aim_wfx_4c_accum_jets(density, xyz, deriv_order, psi_re, psi_im);

    static const int32_t second_comp[3][3] = {{4, 5, 6}, {5, 7, 8}, {6, 8, 9}};
    double rho = 0.0, gradient[3] = {0.0, 0.0, 0.0}, hessian[9] = {0.0};
    for (size_t k = 0; k < density->n_nz; ++k) {
        int32_t p = density->nz_ai_p[k];
        int32_t q = density->nz_ai_q[k];
        double d_re = density->nz_re[k];
        double d_im = density->nz_im[k];
        if (p == q && d_im == 0.0) {
            for (int32_t component = component_lo; component < component_hi; ++component) {
                size_t p_base = ((size_t)p * 4u + (size_t)component) * (size_t)n_jets;
                const double *pr = psi_re + p_base;
                const double *pi = psi_im + p_base;
                rho += d_re * (pr[0] * pr[0] + pi[0] * pi[0]);
                if (deriv_order >= 1) {
                    const double two_d = 2.0 * d_re;
                    for (int32_t axis = 0; axis < 3; ++axis) {
                        gradient[axis] += two_d * (pr[axis + 1] * pr[0] + pi[axis + 1] * pi[0]);
                    }
                    if (deriv_order >= 2) {
                        for (int32_t i = 0; i < 3; ++i) {
                            for (int32_t j = i; j < 3; ++j) {
                                int32_t s = second_comp[i][j];
                                double contribution = two_d * (pr[s] * pr[0] + pi[s] * pi[0] +
                                                               pr[i + 1] * pr[j + 1] + pi[i + 1] * pi[j + 1]);
                                hessian[3 * i + j] += contribution;
                                if (i != j) hessian[3 * j + i] += contribution;
                            }
                        }
                    }
                }
            }
            continue;
        }
        for (int32_t component = component_lo; component < component_hi; ++component) {
            size_t p0 = aim_wfx_4c_act_jet_index(p, component, 0, n_jets);
            size_t q0 = aim_wfx_4c_act_jet_index(q, component, 0, n_jets);
            rho += aim_wfx_4c_density_product(d_re, d_im, psi_re[p0], psi_im[p0], psi_re[q0], psi_im[q0]);
            if (deriv_order >= 1) {
                for (int32_t axis = 0; axis < 3; ++axis) {
                    size_t pi = aim_wfx_4c_act_jet_index(p, component, axis + 1, n_jets);
                    size_t qi = aim_wfx_4c_act_jet_index(q, component, axis + 1, n_jets);
                    gradient[axis] += aim_wfx_4c_density_product(d_re, d_im,
                                                                   psi_re[pi], psi_im[pi], psi_re[q0], psi_im[q0]) +
                                      aim_wfx_4c_density_product(d_re, d_im,
                                                                   psi_re[p0], psi_im[p0], psi_re[qi], psi_im[qi]);
                }
            }
            if (deriv_order >= 2) {
                for (int32_t i = 0; i < 3; ++i) {
                    for (int32_t j = i; j < 3; ++j) {
                        size_t pij = aim_wfx_4c_act_jet_index(p, component, second_comp[i][j], n_jets);
                        size_t qij = aim_wfx_4c_act_jet_index(q, component, second_comp[i][j], n_jets);
                        size_t pi = aim_wfx_4c_act_jet_index(p, component, i + 1, n_jets);
                        size_t qi = aim_wfx_4c_act_jet_index(q, component, i + 1, n_jets);
                        size_t pj = aim_wfx_4c_act_jet_index(p, component, j + 1, n_jets);
                        size_t qj = aim_wfx_4c_act_jet_index(q, component, j + 1, n_jets);
                        double contribution =
                            aim_wfx_4c_density_product(d_re, d_im,
                                                         psi_re[pij], psi_im[pij], psi_re[q0], psi_im[q0]) +
                            aim_wfx_4c_density_product(d_re, d_im,
                                                         psi_re[pi], psi_im[pi], psi_re[qj], psi_im[qj]) +
                            aim_wfx_4c_density_product(d_re, d_im,
                                                         psi_re[pj], psi_im[pj], psi_re[qi], psi_im[qi]) +
                            aim_wfx_4c_density_product(d_re, d_im,
                                                         psi_re[p0], psi_im[p0], psi_re[qij], psi_im[qij]);
                        hessian[3 * i + j] += contribution;
                        if (i != j) hessian[3 * j + i] += contribution;
                    }
                }
            }
        }
    }
    if (!isfinite(rho) || (deriv_order >= 1 && !aim_all_finite(gradient, 3)) ||
        (deriv_order >= 2 && !aim_all_finite(hessian, 9))) return AIM_ERR_RANGE;
    *rho_out = rho;
    if (grad_out && deriv_order >= 1) memcpy(grad_out, gradient, sizeof(gradient));
    if (hess_out && deriv_order >= 2) memcpy(hess_out, hessian, sizeof(hessian));
    return AIM_OK;
}

static int32_t aim_wfx_4c_density_eval_internal(
    const aim_wfx_4c_density *density, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    return aim_wfx_4c_density_eval_components(density, xyz, deriv_order, scratch, 0, 4, rho_out, grad_out, hess_out);
}

/* rho_S = psi_S^dagger psi_S of the small components alone, with its gradient and Hessian: the diagnostic of the boundary flux
 * of the small component (aim_mc_integrate_basins). scratch holds 80 doubles per active spinor, as for the source. */
AIM_INTERNAL int32_t aim_wfx_4c_density_eval_small(
    const aim_wfx_4c_density *density, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    return aim_wfx_4c_density_eval_components(density, xyz, deriv_order, scratch, 2, 4, rho_out, grad_out, hess_out);
}

int32_t aim_wfx_4c_density_eval_point(
    const aim_wfx_4c_density *density, const double xyz_bohr[3], int32_t deriv_order,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    if (!density || !xyz_bohr || !rho_out || deriv_order < 0 || deriv_order > 2) return AIM_ERR_ARG;
    if (deriv_order >= 1 && !grad_out) return AIM_ERR_ARG;
    if (deriv_order >= 2 && !hess_out) return AIM_ERR_ARG;
    size_t n_scratch = 0;
    if (!aim_wfx_4c_scratch_doubles(density, &n_scratch) || n_scratch > SIZE_MAX / sizeof(double)) {
        return AIM_ERR_RANGE;
    }
    double *scratch = (double *)malloc(n_scratch * sizeof(double));
    if (!scratch) return AIM_ERR_NOMEM;
    int32_t status = aim_wfx_4c_density_eval_internal(
        density, xyz_bohr, deriv_order, scratch, rho_out, grad_out, hess_out);
    free(scratch);
    return status;
}

int32_t aim_wfx_4c_density_eval_small_point(
    const aim_wfx_4c_density *density, const double xyz_bohr[3], int32_t deriv_order,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    if (!density || !xyz_bohr || !rho_out || deriv_order < 0 || deriv_order > 2) return AIM_ERR_ARG;
    if (deriv_order >= 1 && !grad_out) return AIM_ERR_ARG;
    if (deriv_order >= 2 && !hess_out) return AIM_ERR_ARG;
    size_t n_scratch = 0;
    if (!aim_wfx_4c_scratch_doubles(density, &n_scratch) || n_scratch > SIZE_MAX / sizeof(double)) {
        return AIM_ERR_RANGE;
    }
    double *scratch = (double *)malloc(n_scratch * sizeof(double));
    if (!scratch) return AIM_ERR_NOMEM;
    int32_t status = aim_wfx_4c_density_eval_small(density, xyz_bohr, deriv_order, scratch, rho_out, grad_out, hess_out);
    free(scratch);
    return status;
}

static int32_t aim_wfx_4c_log_jet_primitive(
    const aim_prim_term *term, const double xyz[3], int32_t deriv_order, double jet[10])
{
    double tx[AIM_MAX_PRIM_L + 1][3], ty[AIM_MAX_PRIM_L + 1][3], tz[AIM_MAX_PRIM_L + 1][3];
    double jx[3], jy[3], jz[3];
    const double dx = xyz[0] - term->center[0];
    const double dy = xyz[1] - term->center[1];
    const double dz = xyz[2] - term->center[2];
    const int32_t lx = term->exp_xyz[0], ly = term->exp_xyz[1], lz = term->exp_xyz[2];
    if (lx < 0 || ly < 0 || lz < 0 || !(term->alpha > 0.0) || !isfinite(term->alpha) ||
        !isfinite(dx) || !isfinite(dy) || !isfinite(dz)) return AIM_ERR_RANGE;
    const double *px, *py, *pz;
    if (lx <= AIM_MAX_PRIM_L && ly <= AIM_MAX_PRIM_L && lz <= AIM_MAX_PRIM_L) {
        aim_wfx_4c_fill_poly1d(dx, term->alpha, deriv_order, tx);
        aim_wfx_4c_fill_poly1d(dy, term->alpha, deriv_order, ty);
        aim_wfx_4c_fill_poly1d(dz, term->alpha, deriv_order, tz);
        px = tx[lx]; py = ty[ly]; pz = tz[lz];
    } else {
        aim_wfx_4c_monom_poly1d(lx, term->alpha, dx, deriv_order, jx);
        aim_wfx_4c_monom_poly1d(ly, term->alpha, dy, deriv_order, jy);
        aim_wfx_4c_monom_poly1d(lz, term->alpha, dz, deriv_order, jz);
        px = jx; py = jy; pz = jz;
    }
    jet[0] = px[0] * py[0] * pz[0];
    if (deriv_order >= 1) {
        jet[1] = px[1] * py[0] * pz[0];
        jet[2] = px[0] * py[1] * pz[0];
        jet[3] = px[0] * py[0] * pz[1];
    }
    if (deriv_order >= 2) {
        jet[4] = px[2] * py[0] * pz[0];
        jet[5] = px[1] * py[1] * pz[0];
        jet[6] = px[1] * py[0] * pz[1];
        jet[7] = px[0] * py[2] * pz[0];
        jet[8] = px[0] * py[1] * pz[1];
        jet[9] = px[0] * py[0] * pz[2];
    }
    const int32_t n_jets = deriv_order == 0 ? 1 : (deriv_order == 1 ? 4 : 10);
    return aim_all_finite(jet, (size_t)n_jets) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_wfx_4c_log_jet_scale(
    const aim_wfx_4c_density *density, const double xyz[3], int32_t deriv_order, double *scale_out)
{
    if (!density || !density->terms || !density->prim_cmax || !density->prim_log_cmax ||
        density->n_prims <= 0 || !xyz || !scale_out) return AIM_ERR_RANGE;
    double log_scale = -INFINITY;
    for (int32_t mu = 0; mu < density->n_prims; ++mu) {
        const double coefficient_scale = density->prim_cmax[mu];
        if (!isfinite(coefficient_scale)) return AIM_ERR_RANGE;
        if (!(coefficient_scale > 0.0)) continue;
        const double log_coefficient_scale = density->prim_log_cmax[mu];
        if (!isfinite(log_coefficient_scale)) return AIM_ERR_RANGE;
        const aim_prim_term *term = &density->terms[mu];
        const double dx = xyz[0] - term->center[0];
        const double dy = xyz[1] - term->center[1];
        const double dz = xyz[2] - term->center[2];
        const double r2 = dx * dx + dy * dy + dz * dz;
        const double exponent = term->alpha * r2;
        if (!isfinite(r2) || !isfinite(exponent)) return AIM_ERR_RANGE;
        double polynomial[10] = {0.0};
        const int32_t status = aim_wfx_4c_log_jet_primitive(term, xyz, deriv_order, polynomial);
        if (status != AIM_OK) return status;
        double polynomial_max = 0.0;
        const int32_t n_jets = deriv_order == 0 ? 1 : (deriv_order == 1 ? 4 : 10);
        for (int32_t q = 0; q < n_jets; ++q) {
            const double magnitude = fabs(polynomial[q]);
            if (magnitude > polynomial_max) polynomial_max = magnitude;
        }
        if (polynomial_max == 0.0) continue;
        const double candidate = log_coefficient_scale + log(polynomial_max) - exponent;
        if (!isfinite(candidate)) return AIM_ERR_RANGE;
        if (candidate > log_scale) log_scale = candidate;
    }
    if (!isfinite(log_scale)) return AIM_ERR_RANGE;
    *scale_out = log_scale;
    return AIM_OK;
}

static double aim_wfx_4c_log_jet_scaled_value(double log_factor, double value)
{
    if (value == 0.0) return 0.0;
    const double log_magnitude = log_factor + log(fabs(value));
    return copysign(exp(log_magnitude), value);
}

static int32_t aim_wfx_4c_accum_log_scaled_jets(
    const aim_wfx_4c_density *density, const double xyz[3], int32_t deriv_order, double log_scale,
    double *psi_re, double *psi_im)
{
    if (!density || !density->terms || !density->prim_cmax || !density->prim_log_cmax ||
        density->n_prims <= 0 || !xyz || !psi_re || !psi_im) return AIM_ERR_RANGE;
    const int32_t n_act = density->n_active_spinors;
    const int32_t n_jets = deriv_order == 0 ? 1 : (deriv_order == 1 ? 4 : 10);
    const size_t spinor_stride = (size_t)n_act * 4u * (size_t)n_jets;
    memset(psi_re, 0, spinor_stride * sizeof(double));
    memset(psi_im, 0, spinor_stride * sizeof(double));

    for (int32_t c = 0; c < density->n_acc_chunks; ++c) {
        const size_t pb = density->chunk_prim_off[c];
        const size_t pe = density->chunk_prim_off[c + 1u];
        const size_t k = pe - pb;
        if (k == 0 || k > 32u) return AIM_ERR_RANGE;
        double scaled_basis[32][10] = {{0.0}};
        double coeff_scale[32] = {0.0};
        for (size_t j = 0; j < k; ++j) {
            const size_t mu = pb + j;
            const aim_prim_term *term = &density->terms[mu];
            const double coefficient_scale = density->prim_cmax[mu];
            if (!isfinite(coefficient_scale)) return AIM_ERR_RANGE;
            if (!(coefficient_scale > 0.0)) continue;
            const double log_coefficient_scale = density->prim_log_cmax[mu];
            if (!isfinite(log_coefficient_scale)) return AIM_ERR_RANGE;
            const double dx = xyz[0] - term->center[0];
            const double dy = xyz[1] - term->center[1];
            const double dz = xyz[2] - term->center[2];
            const double r2 = dx * dx + dy * dy + dz * dz;
            const double exponent = term->alpha * r2;
            if (!isfinite(r2) || !isfinite(exponent)) return AIM_ERR_RANGE;
            double polynomial[10] = {0.0};
            const int32_t status = aim_wfx_4c_log_jet_primitive(term, xyz, deriv_order, polynomial);
            if (status != AIM_OK) return status;
            const double log_factor = log_coefficient_scale - exponent - log_scale;
            if (!isfinite(log_factor)) return AIM_ERR_RANGE;
            for (int32_t q = 0; q < n_jets; ++q) {
                scaled_basis[j][q] = aim_wfx_4c_log_jet_scaled_value(log_factor, polynomial[q]);
                if (!isfinite(scaled_basis[j][q])) return AIM_ERR_RANGE;
            }
            coeff_scale[j] = coefficient_scale;
        }

        const int32_t component_base = (int32_t)density->chunk_comp_base[c];
        for (int32_t sp = 0; sp < 2; ++sp) {
            const size_t cs = (size_t)c * 2u + (size_t)sp;
            const size_t rb = density->chunk_act_off[cs];
            const size_t re_idx = density->chunk_act_off[cs + 1u];
            const size_t db = density->chunk_data_off[cs];
            const size_t component_offset = (size_t)(component_base + sp) * (size_t)n_jets;
            const double *coefficient_re = density->chunk_c_re + db;
            const double *coefficient_im = density->chunk_c_im + db;
            for (size_t r = rb; r < re_idx; ++r) {
                const int32_t active = density->chunk_ai[r];
                if (active < 0 || active >= n_act) return AIM_ERR_RANGE;
                const size_t base = (size_t)active * 4u * (size_t)n_jets + component_offset;
                const size_t row = r - rb;
                const double *cr = coefficient_re + row * k;
                const double *ci = coefficient_im + row * k;
                for (size_t j = 0; j < k; ++j) {
                    const double norm = coeff_scale[j];
                    if (!(norm > 0.0)) continue;
                    const double crj = cr[j] / norm;
                    const double cij = ci[j] / norm;
                    if (!isfinite(crj) || !isfinite(cij)) return AIM_ERR_RANGE;
                    for (int32_t q = 0; q < n_jets; ++q) {
                        psi_re[base + (size_t)q] += crj * scaled_basis[j][q];
                        psi_im[base + (size_t)q] += cij * scaled_basis[j][q];
                    }
                }
            }
        }
    }
    if (!aim_all_finite(psi_re, spinor_stride) || !aim_all_finite(psi_im, spinor_stride)) return AIM_ERR_RANGE;
    return AIM_OK;
}

static int32_t aim_wfx_4c_accum_shifted_jets(
    const aim_wfx_4c_density *density, const double xyz[3], int32_t deriv_order,
    double *shift_out, double *psi_re, double *psi_im)
{
    if (!density || !density->terms || !density->prim_cmax || !density->shell_off ||
        !density->sh_chunk_off || !density->shell_active || density->n_shells <= 0 ||
        density->n_shells > 256 || !isfinite(density->max_abs_chunk_c) ||
        !(density->max_abs_chunk_c < 1e40) || !xyz || !shift_out || !psi_re || !psi_im)
        return 1;
    const int32_t n_shells = density->n_shells;
    const int32_t n_act = density->n_active_spinors;
    const int32_t n_jets = deriv_order == 0 ? 1 : (deriv_order == 1 ? 4 : 10);
    const size_t spinor_stride = (size_t)n_act * 4u * (size_t)n_jets;

    double sh_dx[256], sh_dy[256], sh_dz[256], sh_e[256];
    int have_prev = 0;
    double prev_cx = 0.0, prev_cy = 0.0, prev_cz = 0.0;
    double prev_dx = 0.0, prev_dy = 0.0, prev_dz = 0.0, prev_r2 = 0.0;
    double shift = INFINITY;
    for (int32_t sh = 0; sh < n_shells; ++sh) {
        if (!density->shell_active[sh]) continue;
        const size_t sb = density->shell_off[sh];
        const aim_prim_term *rep = &density->terms[sb];
        if (!(rep->alpha > 0.0) || !isfinite(rep->alpha)) return AIM_ERR_RANGE;
        double dx, dy, dz, r2;
        if (have_prev && rep->center[0] == prev_cx && rep->center[1] == prev_cy &&
            rep->center[2] == prev_cz) {
            dx = prev_dx; dy = prev_dy; dz = prev_dz; r2 = prev_r2;
        } else {
            dx = xyz[0] - rep->center[0];
            dy = xyz[1] - rep->center[1];
            dz = xyz[2] - rep->center[2];
            r2 = dx * dx + dy * dy + dz * dz;
            prev_cx = rep->center[0]; prev_cy = rep->center[1]; prev_cz = rep->center[2];
            prev_dx = dx; prev_dy = dy; prev_dz = dz; prev_r2 = r2;
            have_prev = 1;
        }
        const double e = rep->alpha * r2;
        if (!(r2 < 1e10 && rep->alpha < 1e10) || !isfinite(e)) return 1;
        sh_dx[sh] = dx; sh_dy[sh] = dy; sh_dz[sh] = dz; sh_e[sh] = e;
        if (e < shift) shift = e;
    }
    if (!isfinite(shift)) return AIM_ERR_RANGE;

    memset(psi_re, 0, spinor_stride * sizeof(double));
    memset(psi_im, 0, spinor_stride * sizeof(double));

    double tx[AIM_MAX_PRIM_L + 1][3], ty[AIM_MAX_PRIM_L + 1][3], tz[AIM_MAX_PRIM_L + 1][3];
    double b_mat[32][10];
    _Alignas(32) double b_mat4[32][4];
    for (int32_t sh = 0; sh < n_shells; ++sh) {
        if (!density->shell_active[sh]) continue;
        const double ex = sh_e[sh] - shift;
        if (!isfinite(ex)) return 1;
        /* In IEEE-754 binary64, exp(-ex) is identically +0.0 for ex >= 746.0. */
        if (ex >= 746.0) continue;
        const double e_env = exp(-ex);
        if (e_env == 0.0) continue;

        const size_t sb = density->shell_off[sh];
        const size_t se = density->shell_off[sh + 1u];
        int32_t sh_lmax = 0;
        for (size_t mu = sb; mu < se; ++mu) {
            const int32_t lx = density->terms[mu].exp_xyz[0];
            const int32_t ly = density->terms[mu].exp_xyz[1];
            const int32_t lz = density->terms[mu].exp_xyz[2];
            if (lx < 0 || ly < 0 || lz < 0) return AIM_ERR_RANGE;
            if (lx > AIM_MAX_PRIM_L || ly > AIM_MAX_PRIM_L || lz > AIM_MAX_PRIM_L) return 1;
            if (lx > sh_lmax) sh_lmax = lx;
            if (ly > sh_lmax) sh_lmax = ly;
            if (lz > sh_lmax) sh_lmax = lz;
        }
        const double last_a = density->terms[sb].alpha;
        aim_wfx_4c_fill_poly1d_upto(sh_dx[sh], last_a, deriv_order, sh_lmax, tx);
        aim_wfx_4c_fill_poly1d_upto(sh_dy[sh], last_a, deriv_order, sh_lmax, ty);
        aim_wfx_4c_fill_poly1d_upto(sh_dz[sh], last_a, deriv_order, sh_lmax, tz);

        const size_t ch_beg = density->sh_chunk_off[sh];
        const size_t ch_end = density->sh_chunk_off[sh + 1u];
        for (size_t c = ch_beg; c < ch_end; ++c) {
            const size_t pb = density->chunk_prim_off[c];
            const size_t pe = density->chunk_prim_off[c + 1u];
            const size_t k = pe - pb;
            if (k == 0 || k > 32u) return AIM_ERR_RANGE;
            const int32_t comp_base = (int32_t)density->chunk_comp_base[c];
            if (deriv_order == 1) {
                for (size_t j = 0; j < k; ++j) {
                    const aim_prim_term *term = &density->terms[pb + j];
                    const double *px = tx[term->exp_xyz[0]];
                    const double *py = ty[term->exp_xyz[1]];
                    const double *pz = tz[term->exp_xyz[2]];
                    const double pyz0 = py[0] * pz[0] * e_env;
                    b_mat4[j][0] = px[0] * pyz0;
                    b_mat4[j][1] = px[1] * pyz0;
                    b_mat4[j][2] = (px[0] * py[1] * pz[0]) * e_env;
                    b_mat4[j][3] = (px[0] * py[0] * pz[1]) * e_env;
                }
                for (int32_t sp = 0; sp < 2; ++sp) {
                    const size_t cs = c * 2u + (size_t)sp;
                    const size_t rb = density->chunk_act_off[cs];
                    const size_t re_idx = density->chunk_act_off[cs + 1u];
                    if (rb == re_idx) continue;
                    const uint8_t mask = density->chunk_sp_mask ? density->chunk_sp_mask[cs] : 3u;
                    if (!mask) continue;
                    const size_t db = density->chunk_data_off[cs];
                    const size_t comp_off = (size_t)(comp_base + sp) * 4u;
                    const double * restrict cr_base = density->chunk_c_re + db;
                    const double * restrict ci_base = density->chunk_c_im + db;
                    if (k == 1u) {
                        const double b0 = b_mat4[0][0], b1 = b_mat4[0][1];
                        const double b2 = b_mat4[0][2], b3 = b_mat4[0][3];
                        if (mask == 1u) {
                            for (size_t r = rb; r < re_idx; ++r) {
                                const double cr0 = cr_base[r - rb];
                                double * restrict dst_re = psi_re + (size_t)density->chunk_ai[r] * 16u + comp_off;
                                dst_re[0] += cr0 * b0; dst_re[1] += cr0 * b1;
                                dst_re[2] += cr0 * b2; dst_re[3] += cr0 * b3;
                            }
                        } else if (mask == 2u) {
                            for (size_t r = rb; r < re_idx; ++r) {
                                const double ci0 = ci_base[r - rb];
                                double * restrict dst_im = psi_im + (size_t)density->chunk_ai[r] * 16u + comp_off;
                                dst_im[0] += ci0 * b0; dst_im[1] += ci0 * b1;
                                dst_im[2] += ci0 * b2; dst_im[3] += ci0 * b3;
                            }
                        } else {
                            for (size_t r = rb; r < re_idx; ++r) {
                                const size_t row = r - rb;
                                const double cr0 = cr_base[row], ci0 = ci_base[row];
                                const size_t base = (size_t)density->chunk_ai[r] * 16u + comp_off;
                                double * restrict dst_re = psi_re + base;
                                double * restrict dst_im = psi_im + base;
                                dst_re[0] += cr0 * b0; dst_re[1] += cr0 * b1;
                                dst_re[2] += cr0 * b2; dst_re[3] += cr0 * b3;
                                dst_im[0] += ci0 * b0; dst_im[1] += ci0 * b1;
                                dst_im[2] += ci0 * b2; dst_im[3] += ci0 * b3;
                            }
                        }
                    } else if (k == 3u) {
                        const double * restrict bm0 = b_mat4[0];
                        const double * restrict bm1 = b_mat4[1];
                        const double * restrict bm2 = b_mat4[2];
                        if (mask == 1u) {
                            for (size_t r = rb; r < re_idx; ++r) {
                                const double * restrict cr = cr_base + (r - rb) * 3u;
                                double * restrict dst_re = psi_re + (size_t)density->chunk_ai[r] * 16u + comp_off;
                                dst_re[0] += cr[0] * bm0[0] + cr[1] * bm1[0] + cr[2] * bm2[0];
                                dst_re[1] += cr[0] * bm0[1] + cr[1] * bm1[1] + cr[2] * bm2[1];
                                dst_re[2] += cr[0] * bm0[2] + cr[1] * bm1[2] + cr[2] * bm2[2];
                                dst_re[3] += cr[0] * bm0[3] + cr[1] * bm1[3] + cr[2] * bm2[3];
                            }
                        } else if (mask == 2u) {
                            for (size_t r = rb; r < re_idx; ++r) {
                                const double * restrict ci = ci_base + (r - rb) * 3u;
                                double * restrict dst_im = psi_im + (size_t)density->chunk_ai[r] * 16u + comp_off;
                                dst_im[0] += ci[0] * bm0[0] + ci[1] * bm1[0] + ci[2] * bm2[0];
                                dst_im[1] += ci[0] * bm0[1] + ci[1] * bm1[1] + ci[2] * bm2[1];
                                dst_im[2] += ci[0] * bm0[2] + ci[1] * bm1[2] + ci[2] * bm2[2];
                                dst_im[3] += ci[0] * bm0[3] + ci[1] * bm1[3] + ci[2] * bm2[3];
                            }
                        } else {
                            for (size_t r = rb; r < re_idx; ++r) {
                                const size_t row = (r - rb) * 3u;
                                const double * restrict cr = cr_base + row;
                                const double * restrict ci = ci_base + row;
                                const size_t base = (size_t)density->chunk_ai[r] * 16u + comp_off;
                                double * restrict dst_re = psi_re + base;
                                double * restrict dst_im = psi_im + base;
                                dst_re[0] += cr[0] * bm0[0] + cr[1] * bm1[0] + cr[2] * bm2[0];
                                dst_re[1] += cr[0] * bm0[1] + cr[1] * bm1[1] + cr[2] * bm2[1];
                                dst_re[2] += cr[0] * bm0[2] + cr[1] * bm1[2] + cr[2] * bm2[2];
                                dst_re[3] += cr[0] * bm0[3] + cr[1] * bm1[3] + cr[2] * bm2[3];
                                dst_im[0] += ci[0] * bm0[0] + ci[1] * bm1[0] + ci[2] * bm2[0];
                                dst_im[1] += ci[0] * bm0[1] + ci[1] * bm1[1] + ci[2] * bm2[1];
                                dst_im[2] += ci[0] * bm0[2] + ci[1] * bm1[2] + ci[2] * bm2[2];
                                dst_im[3] += ci[0] * bm0[3] + ci[1] * bm1[3] + ci[2] * bm2[3];
                            }
                        }
                    } else if (k == 4u) {
                        const double * restrict bm0 = b_mat4[0];
                        const double * restrict bm1 = b_mat4[1];
                        const double * restrict bm2 = b_mat4[2];
                        const double * restrict bm3 = b_mat4[3];
                        if (mask == 1u) {
                            for (size_t r = rb; r < re_idx; ++r) {
                                const double * restrict cr = cr_base + (r - rb) * 4u;
                                double * restrict dst_re = psi_re + (size_t)density->chunk_ai[r] * 16u + comp_off;
                                dst_re[0] += cr[0] * bm0[0] + cr[1] * bm1[0] + cr[2] * bm2[0] + cr[3] * bm3[0];
                                dst_re[1] += cr[0] * bm0[1] + cr[1] * bm1[1] + cr[2] * bm2[1] + cr[3] * bm3[1];
                                dst_re[2] += cr[0] * bm0[2] + cr[1] * bm1[2] + cr[2] * bm2[2] + cr[3] * bm3[2];
                                dst_re[3] += cr[0] * bm0[3] + cr[1] * bm1[3] + cr[2] * bm2[3] + cr[3] * bm3[3];
                            }
                        } else if (mask == 2u) {
                            for (size_t r = rb; r < re_idx; ++r) {
                                const double * restrict ci = ci_base + (r - rb) * 4u;
                                double * restrict dst_im = psi_im + (size_t)density->chunk_ai[r] * 16u + comp_off;
                                dst_im[0] += ci[0] * bm0[0] + ci[1] * bm1[0] + ci[2] * bm2[0] + ci[3] * bm3[0];
                                dst_im[1] += ci[0] * bm0[1] + ci[1] * bm1[1] + ci[2] * bm2[1] + ci[3] * bm3[1];
                                dst_im[2] += ci[0] * bm0[2] + ci[1] * bm1[2] + ci[2] * bm2[2] + ci[3] * bm3[2];
                                dst_im[3] += ci[0] * bm0[3] + ci[1] * bm1[3] + ci[2] * bm2[3] + ci[3] * bm3[3];
                            }
                        } else {
                            for (size_t r = rb; r < re_idx; ++r) {
                                const size_t row = (r - rb) * 4u;
                                const double * restrict cr = cr_base + row;
                                const double * restrict ci = ci_base + row;
                                const size_t base = (size_t)density->chunk_ai[r] * 16u + comp_off;
                                double * restrict dst_re = psi_re + base;
                                double * restrict dst_im = psi_im + base;
                                dst_re[0] += cr[0] * bm0[0] + cr[1] * bm1[0] + cr[2] * bm2[0] + cr[3] * bm3[0];
                                dst_re[1] += cr[0] * bm0[1] + cr[1] * bm1[1] + cr[2] * bm2[1] + cr[3] * bm3[1];
                                dst_re[2] += cr[0] * bm0[2] + cr[1] * bm1[2] + cr[2] * bm2[2] + cr[3] * bm3[2];
                                dst_re[3] += cr[0] * bm0[3] + cr[1] * bm1[3] + cr[2] * bm2[3] + cr[3] * bm3[3];
                                dst_im[0] += ci[0] * bm0[0] + ci[1] * bm1[0] + ci[2] * bm2[0] + ci[3] * bm3[0];
                                dst_im[1] += ci[0] * bm0[1] + ci[1] * bm1[1] + ci[2] * bm2[1] + ci[3] * bm3[1];
                                dst_im[2] += ci[0] * bm0[2] + ci[1] * bm1[2] + ci[2] * bm2[2] + ci[3] * bm3[2];
                                dst_im[3] += ci[0] * bm0[3] + ci[1] * bm1[3] + ci[2] * bm2[3] + ci[3] * bm3[3];
                            }
                        }
                    } else if (mask == 1u) {
                        for (size_t r = rb; r < re_idx; ++r) {
                            const double * restrict cr = cr_base + (r - rb) * k;
                            double ar0 = 0.0, ar1 = 0.0, ar2 = 0.0, ar3 = 0.0;
                            for (size_t j = 0; j < k; ++j) {
                                const double crj = cr[j];
                                const double * restrict bv = b_mat4[j];
                                ar0 += crj * bv[0]; ar1 += crj * bv[1];
                                ar2 += crj * bv[2]; ar3 += crj * bv[3];
                            }
                            double * restrict dst_re = psi_re + (size_t)density->chunk_ai[r] * 16u + comp_off;
                            dst_re[0] += ar0; dst_re[1] += ar1;
                            dst_re[2] += ar2; dst_re[3] += ar3;
                        }
                    } else if (mask == 2u) {
                        for (size_t r = rb; r < re_idx; ++r) {
                            const double * restrict ci = ci_base + (r - rb) * k;
                            double ai0 = 0.0, ai1 = 0.0, ai2 = 0.0, ai3 = 0.0;
                            for (size_t j = 0; j < k; ++j) {
                                const double cij = ci[j];
                                const double * restrict bv = b_mat4[j];
                                ai0 += cij * bv[0]; ai1 += cij * bv[1];
                                ai2 += cij * bv[2]; ai3 += cij * bv[3];
                            }
                            double * restrict dst_im = psi_im + (size_t)density->chunk_ai[r] * 16u + comp_off;
                            dst_im[0] += ai0; dst_im[1] += ai1;
                            dst_im[2] += ai2; dst_im[3] += ai3;
                        }
                    } else {
                        for (size_t r = rb; r < re_idx; ++r) {
                            const size_t row = (r - rb) * k;
                            const double * restrict cr = cr_base + row;
                            const double * restrict ci = ci_base + row;
                            double ar0 = 0.0, ar1 = 0.0, ar2 = 0.0, ar3 = 0.0;
                            double ai0 = 0.0, ai1 = 0.0, ai2 = 0.0, ai3 = 0.0;
                            for (size_t j = 0; j < k; ++j) {
                                const double crj = cr[j];
                                const double cij = ci[j];
                                const double * restrict bv = b_mat4[j];
                                ar0 += crj * bv[0]; ar1 += crj * bv[1];
                                ar2 += crj * bv[2]; ar3 += crj * bv[3];
                                ai0 += cij * bv[0]; ai1 += cij * bv[1];
                                ai2 += cij * bv[2]; ai3 += cij * bv[3];
                            }
                            const size_t base = (size_t)density->chunk_ai[r] * 16u + comp_off;
                            double * restrict dst_re = psi_re + base;
                            double * restrict dst_im = psi_im + base;
                            dst_re[0] += ar0; dst_re[1] += ar1;
                            dst_re[2] += ar2; dst_re[3] += ar3;
                            dst_im[0] += ai0; dst_im[1] += ai1;
                            dst_im[2] += ai2; dst_im[3] += ai3;
                        }
                    }
                }
            } else if (deriv_order == 2) {
                for (size_t j = 0; j < k; ++j) {
                    const aim_prim_term *term = &density->terms[pb + j];
                    const double *px = tx[term->exp_xyz[0]];
                    const double *py = ty[term->exp_xyz[1]];
                    const double *pz = tz[term->exp_xyz[2]];
                    double * restrict bv = b_mat[j];
                    bv[0] = (px[0] * py[0] * pz[0]) * e_env;
                    bv[1] = (px[1] * py[0] * pz[0]) * e_env;
                    bv[2] = (px[0] * py[1] * pz[0]) * e_env;
                    bv[3] = (px[0] * py[0] * pz[1]) * e_env;
                    bv[4] = (px[2] * py[0] * pz[0]) * e_env;
                    bv[5] = (px[1] * py[1] * pz[0]) * e_env;
                    bv[6] = (px[1] * py[0] * pz[1]) * e_env;
                    bv[7] = (px[0] * py[2] * pz[0]) * e_env;
                    bv[8] = (px[0] * py[1] * pz[1]) * e_env;
                    bv[9] = (px[0] * py[0] * pz[2]) * e_env;
                }
                for (int32_t sp = 0; sp < 2; ++sp) {
                    const size_t cs = c * 2u + (size_t)sp;
                    const size_t rb = density->chunk_act_off[cs];
                    const size_t re_idx = density->chunk_act_off[cs + 1u];
                    if (rb == re_idx) continue;
                    const uint8_t mask = density->chunk_sp_mask ? density->chunk_sp_mask[cs] : 3u;
                    if (!mask) continue;
                    const size_t db = density->chunk_data_off[cs];
                    const size_t comp_off = (size_t)(comp_base + sp) * 10u;
                    const double * restrict cr_base = density->chunk_c_re + db;
                    const double * restrict ci_base = density->chunk_c_im + db;
                    for (size_t r = rb; r < re_idx; ++r) {
                        const size_t base = (size_t)density->chunk_ai[r] * 40u + comp_off;
                        const double * restrict cr = cr_base + (r - rb) * k;
                        const double * restrict ci = ci_base + (r - rb) * k;
                        double ar0 = 0.0, ar1 = 0.0, ar2 = 0.0, ar3 = 0.0, ar4 = 0.0;
                        double ar5 = 0.0, ar6 = 0.0, ar7 = 0.0, ar8 = 0.0, ar9 = 0.0;
                        double ai0 = 0.0, ai1 = 0.0, ai2 = 0.0, ai3 = 0.0, ai4 = 0.0;
                        double ai5 = 0.0, ai6 = 0.0, ai7 = 0.0, ai8 = 0.0, ai9 = 0.0;
                        for (size_t j = 0; j < k; ++j) {
                            const double crj = cr[j];
                            const double cij = ci[j];
                            const double * restrict bv = b_mat[j];
                            ar0 += crj * bv[0]; ar1 += crj * bv[1]; ar2 += crj * bv[2];
                            ar3 += crj * bv[3]; ar4 += crj * bv[4]; ar5 += crj * bv[5];
                            ar6 += crj * bv[6]; ar7 += crj * bv[7]; ar8 += crj * bv[8];
                            ar9 += crj * bv[9];
                            ai0 += cij * bv[0]; ai1 += cij * bv[1]; ai2 += cij * bv[2];
                            ai3 += cij * bv[3]; ai4 += cij * bv[4]; ai5 += cij * bv[5];
                            ai6 += cij * bv[6]; ai7 += cij * bv[7]; ai8 += cij * bv[8];
                            ai9 += cij * bv[9];
                        }
                        double * restrict dst_re = psi_re + base;
                        double * restrict dst_im = psi_im + base;
                        dst_re[0] += ar0; dst_re[1] += ar1; dst_re[2] += ar2; dst_re[3] += ar3; dst_re[4] += ar4;
                        dst_re[5] += ar5; dst_re[6] += ar6; dst_re[7] += ar7; dst_re[8] += ar8; dst_re[9] += ar9;
                        dst_im[0] += ai0; dst_im[1] += ai1; dst_im[2] += ai2; dst_im[3] += ai3; dst_im[4] += ai4;
                        dst_im[5] += ai5; dst_im[6] += ai6; dst_im[7] += ai7; dst_im[8] += ai8; dst_im[9] += ai9;
                    }
                }
            } else {
                for (size_t j = 0; j < k; ++j) {
                    const aim_prim_term *term = &density->terms[pb + j];
                    const double *px = tx[term->exp_xyz[0]];
                    const double *py = ty[term->exp_xyz[1]];
                    const double *pz = tz[term->exp_xyz[2]];
                    b_mat4[j][0] = (px[0] * py[0] * pz[0]) * e_env;
                }
                for (int32_t sp = 0; sp < 2; ++sp) {
                    const size_t cs = c * 2u + (size_t)sp;
                    const size_t rb = density->chunk_act_off[cs];
                    const size_t re_idx = density->chunk_act_off[cs + 1u];
                    if (rb == re_idx) continue;
                    const uint8_t mask = density->chunk_sp_mask ? density->chunk_sp_mask[cs] : 3u;
                    if (!mask) continue;
                    const size_t db = density->chunk_data_off[cs];
                    const size_t comp_off = (size_t)(comp_base + sp);
                    const double * restrict cr_base = density->chunk_c_re + db;
                    const double * restrict ci_base = density->chunk_c_im + db;
                    for (size_t r = rb; r < re_idx; ++r) {
                        const size_t base = (size_t)density->chunk_ai[r] * 4u + comp_off;
                        const double * restrict cr = cr_base + (r - rb) * k;
                        const double * restrict ci = ci_base + (r - rb) * k;
                        double ar0 = 0.0, ai0 = 0.0;
                        for (size_t j = 0; j < k; ++j) {
                            const double b0 = b_mat4[j][0];
                            ar0 += cr[j] * b0;
                            ai0 += ci[j] * b0;
                        }
                        psi_re[base] += ar0;
                        psi_im[base] += ai0;
                    }
                }
            }
        }
    }
    *shift_out = shift;
    return AIM_OK;
}

static int32_t aim_wfx_4c_contract_log_jets(
    const aim_wfx_4c_density *density, int32_t deriv_order, int32_t n_jets,
    const double *psi_re, const double *psi_im,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    static const int32_t second_comp[3][3] = {{4, 5, 6}, {5, 7, 8}, {6, 8, 9}};
    const int32_t n_act = density->n_active_spinors;
    double rho_scaled = 0.0;
    double grad_scaled[3] = {0.0, 0.0, 0.0};
    double hess_scaled[9] = {0.0};
    if (deriv_order == 1) {
        double g0 = 0.0, g1 = 0.0, g2 = 0.0;
        for (size_t k = 0; k < density->n_nz; ++k) {
            const int32_t p = density->nz_ai_p[k];
            const int32_t q = density->nz_ai_q[k];
            const double d_re = density->nz_re[k];
            const double d_im = density->nz_im[k];
            if (p < 0 || p >= n_act || q < 0 || q >= n_act || !isfinite(d_re) || !isfinite(d_im))
                return AIM_ERR_RANGE;
            if (p == q && d_im == 0.0) {
                const size_t base = (size_t)p * 16u;
                const double *pr = psi_re + base;
                const double *pi = psi_im + base;
                const double two_d = 2.0 * d_re;
                const double r_sum =
                    (pr[0] * pr[0] + pi[0] * pi[0]) +
                    (pr[4] * pr[4] + pi[4] * pi[4]) +
                    (pr[8] * pr[8] + pi[8] * pi[8]) +
                    (pr[12] * pr[12] + pi[12] * pi[12]);
                rho_scaled += d_re * r_sum;
                g0 += two_d * (
                    (pr[1] * pr[0] + pi[1] * pi[0]) +
                    (pr[5] * pr[4] + pi[5] * pi[4]) +
                    (pr[9] * pr[8] + pi[9] * pi[8]) +
                    (pr[13] * pr[12] + pi[13] * pi[12]));
                g1 += two_d * (
                    (pr[2] * pr[0] + pi[2] * pi[0]) +
                    (pr[6] * pr[4] + pi[6] * pi[4]) +
                    (pr[10] * pr[8] + pi[10] * pi[8]) +
                    (pr[14] * pr[12] + pi[14] * pi[12]));
                g2 += two_d * (
                    (pr[3] * pr[0] + pi[3] * pi[0]) +
                    (pr[7] * pr[4] + pi[7] * pi[4]) +
                    (pr[11] * pr[8] + pi[11] * pi[8]) +
                    (pr[15] * pr[12] + pi[15] * pi[12]));
                continue;
            }
            for (int32_t component = 0; component < 4; ++component) {
                const size_t p0 = aim_wfx_4c_act_jet_index(p, component, 0, 4);
                const size_t q0 = aim_wfx_4c_act_jet_index(q, component, 0, 4);
                rho_scaled += aim_wfx_4c_density_product(
                    d_re, d_im, psi_re[p0], psi_im[p0], psi_re[q0], psi_im[q0]);
                g0 += aim_wfx_4c_density_product(d_re, d_im,
                          psi_re[p0 + 1u], psi_im[p0 + 1u], psi_re[q0], psi_im[q0]) +
                      aim_wfx_4c_density_product(d_re, d_im,
                          psi_re[p0], psi_im[p0], psi_re[q0 + 1u], psi_im[q0 + 1u]);
                g1 += aim_wfx_4c_density_product(d_re, d_im,
                          psi_re[p0 + 2u], psi_im[p0 + 2u], psi_re[q0], psi_im[q0]) +
                      aim_wfx_4c_density_product(d_re, d_im,
                          psi_re[p0], psi_im[p0], psi_re[q0 + 2u], psi_im[q0 + 2u]);
                g2 += aim_wfx_4c_density_product(d_re, d_im,
                          psi_re[p0 + 3u], psi_im[p0 + 3u], psi_re[q0], psi_im[q0]) +
                      aim_wfx_4c_density_product(d_re, d_im,
                          psi_re[p0], psi_im[p0], psi_re[q0 + 3u], psi_im[q0 + 3u]);
            }
        }
        *rho_out = rho_scaled;
        grad_out[0] = g0;
        grad_out[1] = g1;
        grad_out[2] = g2;
        return AIM_OK;
    }
    for (size_t k = 0; k < density->n_nz; ++k) {
        const int32_t p = density->nz_ai_p[k];
        const int32_t q = density->nz_ai_q[k];
        const double d_re = density->nz_re[k];
        const double d_im = density->nz_im[k];
        if (p < 0 || p >= n_act || q < 0 || q >= n_act || !isfinite(d_re) || !isfinite(d_im))
            return AIM_ERR_RANGE;
        if (p == q && d_im == 0.0) {
            for (int32_t component = 0; component < 4; ++component) {
                const size_t p_base = ((size_t)p * 4u + (size_t)component) * (size_t)n_jets;
                const double *pr = psi_re + p_base;
                const double *pi = psi_im + p_base;
                rho_scaled += d_re * (pr[0] * pr[0] + pi[0] * pi[0]);
                if (deriv_order >= 1) {
                    const double two_d = 2.0 * d_re;
                    for (int32_t axis = 0; axis < 3; ++axis) {
                        grad_scaled[axis] += two_d * (pr[axis + 1] * pr[0] + pi[axis + 1] * pi[0]);
                    }
                    if (deriv_order >= 2) {
                        for (int32_t i = 0; i < 3; ++i) {
                            for (int32_t j = i; j < 3; ++j) {
                                const int32_t s = second_comp[i][j];
                                const double contribution = two_d * (
                                    pr[s] * pr[0] + pi[s] * pi[0] +
                                    pr[i + 1] * pr[j + 1] + pi[i + 1] * pi[j + 1]);
                                hess_scaled[3 * i + j] += contribution;
                                if (i != j) hess_scaled[3 * j + i] += contribution;
                            }
                        }
                    }
                }
            }
            continue;
        }
        for (int32_t component = 0; component < 4; ++component) {
            const size_t p0 = aim_wfx_4c_act_jet_index(p, component, 0, n_jets);
            const size_t q0 = aim_wfx_4c_act_jet_index(q, component, 0, n_jets);
            rho_scaled += aim_wfx_4c_density_product(
                d_re, d_im, psi_re[p0], psi_im[p0], psi_re[q0], psi_im[q0]);
            if (deriv_order >= 1) {
                for (int32_t axis = 0; axis < 3; ++axis) {
                    const size_t pi = aim_wfx_4c_act_jet_index(p, component, axis + 1, n_jets);
                    const size_t qi = aim_wfx_4c_act_jet_index(q, component, axis + 1, n_jets);
                    grad_scaled[axis] +=
                        aim_wfx_4c_density_product(d_re, d_im,
                            psi_re[pi], psi_im[pi], psi_re[q0], psi_im[q0]) +
                        aim_wfx_4c_density_product(d_re, d_im,
                            psi_re[p0], psi_im[p0], psi_re[qi], psi_im[qi]);
                }
            }
            if (deriv_order >= 2) {
                for (int32_t i = 0; i < 3; ++i) {
                    for (int32_t j = i; j < 3; ++j) {
                        const size_t pij = aim_wfx_4c_act_jet_index(p, component, second_comp[i][j], n_jets);
                        const size_t qij = aim_wfx_4c_act_jet_index(q, component, second_comp[i][j], n_jets);
                        const size_t pi = aim_wfx_4c_act_jet_index(p, component, i + 1, n_jets);
                        const size_t qi = aim_wfx_4c_act_jet_index(q, component, i + 1, n_jets);
                        const size_t pj = aim_wfx_4c_act_jet_index(p, component, j + 1, n_jets);
                        const size_t qj = aim_wfx_4c_act_jet_index(q, component, j + 1, n_jets);
                        const double contribution =
                            aim_wfx_4c_density_product(d_re, d_im,
                                psi_re[pij], psi_im[pij], psi_re[q0], psi_im[q0]) +
                            aim_wfx_4c_density_product(d_re, d_im,
                                psi_re[pi], psi_im[pi], psi_re[qj], psi_im[qj]) +
                            aim_wfx_4c_density_product(d_re, d_im,
                                psi_re[pj], psi_im[pj], psi_re[qi], psi_im[qi]) +
                            aim_wfx_4c_density_product(d_re, d_im,
                                psi_re[p0], psi_im[p0], psi_re[qij], psi_im[qij]);
                        hess_scaled[3 * i + j] += contribution;
                        if (i != j) hess_scaled[3 * j + i] += contribution;
                    }
                }
            }
        }
    }
    *rho_out = rho_scaled;
    if (deriv_order >= 1) memcpy(grad_out, grad_scaled, sizeof(grad_scaled));
    if (deriv_order >= 2) memcpy(hess_out, hess_scaled, sizeof(hess_scaled));
    return AIM_OK;
}

static int32_t aim_wfx_4c_build_j0_block(
    int32_t nb, double *p_mat, int32_t *stride_out, int32_t *rank_out,
    double **vec_out)
{
    *stride_out = 0;
    *rank_out = 0;
    *vec_out = NULL;
    if (nb <= 0) return AIM_OK;
    const size_t n = (size_t)nb;
    const size_t nn = n * n;
    double *evals = (double *)calloc(n, sizeof(double));
    double *evecs = (double *)calloc(nn, sizeof(double));
    if (!evals || !evecs) {
        free(evals);
        free(evecs);
        return AIM_ERR_NOMEM;
    }
    for (size_t a = 0u; a < n; ++a) {
        if (!isfinite(p_mat[a * n + a])) {
            free(evals);
            free(evecs);
            return AIM_ERR_RANGE;
        }
        for (size_t b = a + 1u; b < n; ++b) {
            const double sym = 0.5 * (p_mat[a * n + b] + p_mat[b * n + a]);
            if (!isfinite(sym)) {
                free(evals);
                free(evecs);
                return AIM_ERR_RANGE;
            }
            p_mat[a * n + b] = sym;
            p_mat[b * n + a] = sym;
        }
    }
    aim_jacobi_sym(nb, p_mat, evals, evecs);
    for (int32_t col = 0; col < nb; ++col) {
        if (!isfinite(evals[col])) {
            free(evals);
            free(evecs);
            return AIM_ERR_RANGE;
        }
    }
    const double max_eval = evals[nb - 1];
    if (evals[0] < -64.0 * DBL_EPSILON * fmax(1.0, max_eval)) {
        free(evals);
        free(evecs);
        return AIM_ERR_RANGE;
    }
    if (!(max_eval > 0.0)) {
        free(evals);
        free(evecs);
        return AIM_OK;
    }
    const double keep_tol = 16.0 * DBL_EPSILON * max_eval;
    int32_t rank = 0;
    for (int32_t col = nb - 1; col >= 0; --col) {
        if (evals[col] > keep_tol) ++rank;
        else break;
    }
    const int32_t stride = (nb + 3) & ~3;
    double *vec = (double *)calloc((rank > 0 ? (size_t)rank * (size_t)stride : 1u), sizeof(double));
    if (!vec) {
        free(evals);
        free(evecs);
        return AIM_ERR_NOMEM;
    }
    int32_t r = 0;
    for (int32_t col = nb - 1; col >= 0 && r < rank; --col) {
        if (!(evals[col] > keep_tol)) break;
        const double w_sqrt = sqrt(evals[col]);
        double *dst = vec + (size_t)r * (size_t)stride;
        for (int32_t row = 0; row < nb; ++row) {
            dst[row] = w_sqrt * evecs[(size_t)row * n + (size_t)col];
        }
        ++r;
    }
    const double rec_tol = 256.0 * DBL_EPSILON * (1.0 + (double)nb * fmax(0.0, max_eval));
    for (size_t a = 0u; a < n; ++a) {
        for (size_t b = a; b < n; ++b) {
            double rec = 0.0;
            for (int32_t k = 0; k < rank; ++k) {
                const double *vr = vec + (size_t)k * (size_t)stride;
                rec += vr[a] * vr[b];
            }
            if (!isfinite(rec) || fabs(p_mat[a * n + b] - rec) > rec_tol) {
                free(vec);
                free(evals);
                free(evecs);
                return AIM_ERR_RANGE;
            }
        }
    }
    free(evals);
    free(evecs);
    *stride_out = stride;
    *rank_out = rank;
    *vec_out = vec;
    return AIM_OK;
}

static int32_t aim_wfx_4c_build_j0_ao_groups(
    int32_t n_slot, int32_t n_act, const double *c_re, const double *c_im,
    const int32_t *slot_eg, const uint8_t *eg_cid, const uint8_t *lxyz,
    int32_t *n_grp_out, int32_t **prim_grp_out, double **prim_w_out,
    int32_t **grp_rep_out, uint8_t **grp_cid_out, uint8_t **grp_lxyz_out)
{
    *n_grp_out = 0;
    *prim_grp_out = NULL;
    *prim_w_out = NULL;
    *grp_rep_out = NULL;
    *grp_cid_out = NULL;
    *grp_lxyz_out = NULL;
    if (n_slot <= 0) return AIM_OK;
    const size_t ns = (size_t)n_slot;
    const size_t nch = (size_t)n_act * 2u;
    int32_t *prim_grp = (int32_t *)malloc(ns * sizeof(*prim_grp));
    double *prim_w = (double *)calloc(ns, sizeof(*prim_w));
    int32_t *grp_rep = (int32_t *)malloc(ns * sizeof(*grp_rep));
    uint8_t *grp_cid = (uint8_t *)malloc(ns * sizeof(*grp_cid));
    int32_t *order = (int32_t *)malloc(ns * sizeof(*order));
    int32_t *inv_order = (int32_t *)malloc(ns * sizeof(*inv_order));
    double *rmax = (double *)calloc(ns, sizeof(*rmax));
    size_t *best_ch = (size_t *)calloc(ns, sizeof(*best_ch));
    uint8_t *best_im = (uint8_t *)calloc(ns, sizeof(*best_im));
    if (!prim_grp || !prim_w || !grp_rep || !grp_cid || !order || !inv_order ||
        !rmax || !best_ch || !best_im) {
        free(prim_grp); free(prim_w); free(grp_rep); free(grp_cid);
        free(order); free(inv_order); free(rmax); free(best_ch); free(best_im);
        return AIM_ERR_NOMEM;
    }
    for (size_t s = 0u; s < ns; ++s) {
        prim_grp[s] = -1;
        if (slot_eg[s] < 0) continue;
        double bv = 0.0;
        size_t bc = 0u;
        uint8_t bi = 0u;
        for (size_t ch = 0u; ch < nch; ++ch) {
            const double vr = fabs(c_re[ch * ns + s]);
            if (vr > bv) { bv = vr; bc = ch; bi = 0u; }
            const double vi = fabs(c_im[ch * ns + s]);
            if (vi > bv) { bv = vi; bc = ch; bi = 1u; }
        }
        rmax[s] = bv;
        best_ch[s] = bc;
        best_im[s] = bi;
    }
    int32_t n_grp = 0;
    for (;;) {
        int32_t rep = -1;
        double best_rmax = 0.0;
        uint8_t rep_cid_best = 255u;
        for (size_t s = 0u; s < ns; ++s) {
            if (prim_grp[s] >= 0 || !(rmax[s] > 0.0)) continue;
            const uint8_t cid = eg_cid[slot_eg[s]];
            if (rep < 0 || rmax[s] > best_rmax ||
                (rmax[s] == best_rmax && cid < rep_cid_best)) {
                best_rmax = rmax[s];
                rep = (int32_t)s;
                rep_cid_best = cid;
            }
        }
        if (rep < 0) break;
        const int32_t g = n_grp++;
        const uint8_t rep_cid = eg_cid[slot_eg[rep]];
        const uint8_t rx = lxyz[3u * (size_t)rep];
        const uint8_t ry = lxyz[3u * (size_t)rep + 1u];
        const uint8_t rz = lxyz[3u * (size_t)rep + 2u];
        const size_t cm = best_ch[rep];
        const int im = (int)best_im[rep];
        const double denom = im ? c_im[cm * ns + (size_t)rep] : c_re[cm * ns + (size_t)rep];
        const double tol = 16.0 * DBL_EPSILON * rmax[rep];
        grp_rep[g] = rep;
        grp_cid[g] = rep_cid;
        prim_grp[rep] = g;
        prim_w[rep] = 1.0;
        for (size_t s = 0u; s < ns; ++s) {
            if (prim_grp[s] >= 0 || !(rmax[s] > 0.0)) continue;
            if (eg_cid[slot_eg[s]] != rep_cid) continue;
            if (lxyz[3u * s] != rx || lxyz[3u * s + 1u] != ry || lxyz[3u * s + 2u] != rz) continue;
            const double num = im ? c_im[cm * ns + s] : c_re[cm * ns + s];
            const double ratio = num / denom;
            if (!isfinite(ratio) || ratio == 0.0) continue;
            int match = 1;
            for (size_t ch = 0u; ch < nch; ++ch) {
                const double rr = c_re[ch * ns + (size_t)rep];
                const double rs = c_re[ch * ns + s];
                if (rr == 0.0) {
                    if (rs != 0.0) { match = 0; break; }
                } else if (fabs(rs - ratio * rr) > tol) {
                    match = 0;
                    break;
                }
                const double ir = c_im[ch * ns + (size_t)rep];
                const double is = c_im[ch * ns + s];
                if (ir == 0.0) {
                    if (is != 0.0) { match = 0; break; }
                } else if (fabs(is - ratio * ir) > tol) {
                    match = 0;
                    break;
                }
            }
            if (match) {
                prim_grp[s] = g;
                prim_w[s] = ratio;
            }
        }
    }
    int32_t *grp_rep_s = n_grp > 0 ? (int32_t *)malloc((size_t)n_grp * sizeof(*grp_rep_s)) : NULL;
    uint8_t *grp_cid_s = n_grp > 0 ? (uint8_t *)malloc((size_t)n_grp * sizeof(*grp_cid_s)) : NULL;
    uint8_t *grp_lxyz_s = n_grp > 0 ? (uint8_t *)malloc(3u * (size_t)n_grp * sizeof(*grp_lxyz_s)) : NULL;
    if (n_grp > 0 && (!grp_rep_s || !grp_cid_s || !grp_lxyz_s)) {
        free(grp_rep_s); free(grp_cid_s); free(grp_lxyz_s);
        free(prim_grp); free(prim_w); free(grp_rep); free(grp_cid);
        free(order); free(inv_order); free(rmax); free(best_ch); free(best_im);
        return AIM_ERR_NOMEM;
    }
    for (int32_t g = 0; g < n_grp; ++g) order[g] = g;
    for (int32_t i = 1; i < n_grp; ++i) {
        const int32_t key = order[i];
        const uint8_t kc = grp_cid[key];
        int32_t j = i - 1;
        while (j >= 0 && grp_cid[order[j]] > kc) {
            order[j + 1] = order[j];
            --j;
        }
        order[j + 1] = key;
    }
    for (int32_t ng = 0; ng < n_grp; ++ng) {
        const int32_t og = order[ng];
        inv_order[og] = ng;
        const int32_t rep = grp_rep[og];
        grp_rep_s[ng] = rep;
        grp_cid_s[ng] = grp_cid[og];
        grp_lxyz_s[3u * (size_t)ng] = lxyz[3u * (size_t)rep];
        grp_lxyz_s[3u * (size_t)ng + 1u] = lxyz[3u * (size_t)rep + 1u];
        grp_lxyz_s[3u * (size_t)ng + 2u] = lxyz[3u * (size_t)rep + 2u];
    }
    for (size_t s = 0u; s < ns; ++s) {
        if (prim_grp[s] >= 0) prim_grp[s] = inv_order[prim_grp[s]];
    }
    free(grp_rep);
    free(grp_cid);
    free(order);
    free(inv_order);
    free(rmax);
    free(best_ch);
    free(best_im);
    *n_grp_out = n_grp;
    *prim_grp_out = prim_grp;
    *prim_w_out = prim_w;
    *grp_rep_out = grp_rep_s;
    *grp_cid_out = grp_cid_s;
    *grp_lxyz_out = grp_lxyz_s;
    return AIM_OK;
}

static int32_t aim_wfx_4c_intern_j0_rad_profile(
    int32_t n_slot, int32_t g, const int32_t *prim_grp, const double *prim_w,
    const int32_t *slot_eg, const double *eg_meta,
    int32_t *n_rprof_io, int32_t rad_cap, int32_t *rad_off,
    int32_t *n_terms_io, int32_t term_cap,
    uint16_t *rad_eg, double *rad_w0, double *rad_w1,
    uint16_t *rad_id_out)
{
    uint16_t tmp_eg[256];
    double tmp_w0[256];
    int32_t m = 0;
    for (int32_t s = 0; s < n_slot; ++s) {
        if (prim_grp[s] != g) continue;
        if (m >= 256 || slot_eg[s] < 0) return AIM_ERR_RANGE;
        tmp_eg[m] = (uint16_t)slot_eg[s];
        tmp_w0[m] = prim_w[s];
        ++m;
    }
    if (m <= 0) return AIM_ERR_RANGE;
    for (int32_t i = 1; i < m; ++i) {
        const uint16_t ke = tmp_eg[i];
        const double kw = tmp_w0[i];
        int32_t j = i - 1;
        while (j >= 0 && tmp_eg[j] > ke) {
            tmp_eg[j + 1] = tmp_eg[j];
            tmp_w0[j + 1] = tmp_w0[j];
            --j;
        }
        tmp_eg[j + 1] = ke;
        tmp_w0[j + 1] = kw;
    }
    int32_t u = 0;
    for (int32_t i = 0; i < m; ++i) {
        if (u > 0 && tmp_eg[i] == tmp_eg[u - 1]) {
            tmp_w0[u - 1] += tmp_w0[i];
        } else {
            tmp_eg[u] = tmp_eg[i];
            tmp_w0[u] = tmp_w0[i];
            ++u;
        }
    }
    for (int32_t r = 0; r < *n_rprof_io; ++r) {
        const int32_t rb = rad_off[r];
        const int32_t re = rad_off[r + 1];
        if (re - rb != u) continue;
        int match = 1;
        for (int32_t i = 0; i < u; ++i) {
            if (rad_eg[rb + i] != tmp_eg[i]) { match = 0; break; }
            const double w_ref = rad_w0[rb + i];
            const double w_tol = 16.0 * DBL_EPSILON * fmax(1.0, fabs(w_ref));
            if (fabs(tmp_w0[i] - w_ref) > w_tol) { match = 0; break; }
        }
        if (match) {
            *rad_id_out = (uint16_t)r;
            return AIM_OK;
        }
    }
    if (*n_rprof_io >= rad_cap || *n_terms_io + u > term_cap) return AIM_ERR_RANGE;
    const int32_t rid = (*n_rprof_io)++;
    const int32_t base = *n_terms_io;
    rad_off[rid] = base;
    for (int32_t i = 0; i < u; ++i) {
        const uint16_t eg = tmp_eg[i];
        const double w0 = tmp_w0[i];
        const double alpha = eg_meta[4u * (size_t)eg + 3u];
        rad_eg[base + i] = eg;
        rad_w0[base + i] = w0;
        rad_w1[base + i] = -2.0 * alpha * w0;
    }
    *n_terms_io = base + u;
    rad_off[rid + 1] = *n_terms_io;
    *rad_id_out = (uint16_t)rid;
    return AIM_OK;
}

static void aim_wfx_4c_build_j0_table(aim_wfx_4c_density *density)
{
    if (!density || density->j0_ready || !density->terms || !density->shell_off ||
        !density->shell_active || !density->nz_c_off || !density->prim_comp_base ||
        density->n_active_spinors <= 0 || density->n_prims <= 0 || density->n_prims > 512 ||
        density->n_shells <= 0 || density->n_shells > 256 ||
        !isfinite(density->max_abs_chunk_c) || !(density->max_abs_chunk_c < 1e40) ||
        density->n_nz == 0) return;

    const int32_t n_act = density->n_active_spinors;
    const int32_t n_prims = density->n_prims;
    const int32_t n_shells = density->n_shells;
    int32_t *slot_mu = (int32_t *)malloc((size_t)n_prims * sizeof(int32_t));
    uint8_t *sh_lmax = (uint8_t *)malloc((size_t)n_shells * sizeof(uint8_t));
    uint16_t *sh_eg = (uint16_t *)calloc((size_t)n_shells, sizeof(uint16_t));
    uint8_t *sh_comp = (uint8_t *)malloc((size_t)n_shells * sizeof(uint8_t));
    int32_t *sh_slot_range = (int32_t *)calloc(2u * (size_t)n_shells, sizeof(int32_t));
    double *eg_meta = (double *)malloc(4u * (size_t)n_shells * sizeof(double));
    if (!slot_mu || !sh_lmax || !sh_eg || !sh_comp || !sh_slot_range || !eg_meta) {
        free(slot_mu);
        free(sh_lmax);
        free(sh_eg);
        free(sh_comp);
        free(sh_slot_range);
        free(eg_meta);
        return;
    }
    int32_t n_eg = 0;
    for (int32_t sh = 0; sh < n_shells; ++sh) {
        const size_t sb = density->shell_off[sh];
        const size_t se = density->shell_off[sh + 1u];
        int32_t mx = 0;
        for (size_t mu = sb; mu < se; ++mu) {
            const int32_t lx = density->terms[mu].exp_xyz[0];
            const int32_t ly = density->terms[mu].exp_xyz[1];
            const int32_t lz = density->terms[mu].exp_xyz[2];
            if (lx < 0 || ly < 0 || lz < 0 ||
                lx > AIM_MAX_PRIM_L || ly > AIM_MAX_PRIM_L || lz > AIM_MAX_PRIM_L) {
                free(slot_mu); free(sh_lmax); free(sh_eg); free(sh_comp);
                free(sh_slot_range); free(eg_meta);
                return;
            }
            if (lx > mx) mx = lx;
            if (ly > mx) mx = ly;
            if (lz > mx) mx = lz;
        }
        sh_lmax[sh] = (uint8_t)mx;
        if (!density->shell_active[sh] || sb >= se) {
            sh_eg[sh] = 0u;
            continue;
        }
        const aim_prim_term *rep = &density->terms[sb];
        for (size_t mu = sb + 1u; mu < se; ++mu) {
            const aim_prim_term *t = &density->terms[mu];
            if (memcmp(&t->alpha, &rep->alpha, sizeof(rep->alpha)) != 0 ||
                memcmp(t->center, rep->center, sizeof(rep->center)) != 0) {
                free(slot_mu); free(sh_lmax); free(sh_eg); free(sh_comp);
                free(sh_slot_range); free(eg_meta);
                return;
            }
        }
        int32_t found = n_eg;
        for (int32_t g = 0; g < n_eg; ++g) {
            const double *gm = eg_meta + 4u * (size_t)g;
            if (memcmp(gm, rep->center, 3u * sizeof(double)) == 0 &&
                memcmp(&gm[3], &rep->alpha, sizeof(double)) == 0) {
                found = g;
                break;
            }
        }
        if (found == n_eg) {
            double *gm = eg_meta + 4u * (size_t)n_eg;
            gm[0] = rep->center[0];
            gm[1] = rep->center[1];
            gm[2] = rep->center[2];
            gm[3] = rep->alpha;
            ++n_eg;
        }
        sh_eg[sh] = (uint16_t)found;
    }
    int32_t nl = 0, ns = 0;
    for (int32_t mu = 0; mu < n_prims; ++mu) {
        const uint8_t base = density->prim_comp_base[mu];
        if (base == 0u) slot_mu[mu] = nl++;
        else if (base == 2u) slot_mu[mu] = ns++;
        else {
            free(slot_mu); free(sh_lmax); free(sh_eg); free(sh_comp);
            free(sh_slot_range); free(eg_meta);
            return;
        }
    }
    if (nl > 256 || ns > 384 || (nl + ns) != n_prims || n_eg <= 0 || n_eg > 256) {
        free(slot_mu); free(sh_lmax); free(sh_eg); free(sh_comp);
        free(sh_slot_range); free(eg_meta);
        return;
    }
    for (int32_t sh = 0; sh < n_shells; ++sh) {
        const size_t sb = density->shell_off[sh];
        const size_t se = density->shell_off[sh + 1u];
        if (!density->shell_active[sh] || sb >= se) {
            sh_comp[sh] = 2u;
            continue;
        }
        const uint8_t b0 = density->prim_comp_base[sb];
        const int32_t s0 = slot_mu[sb];
        int pure = 1;
        for (size_t mu = sb + 1u; mu < se; ++mu) {
            if (density->prim_comp_base[mu] != b0 || slot_mu[mu] != s0 + (int32_t)(mu - sb)) {
                pure = 0;
                break;
            }
        }
        if (pure) {
            sh_comp[sh] = (b0 == 0u) ? 0u : 1u;
            sh_slot_range[2 * sh] = s0;
            sh_slot_range[2 * sh + 1] = s0 + (int32_t)(se - sb);
        } else {
            sh_comp[sh] = 2u;
        }
    }

    const size_t n_act_sz = (size_t)n_act;
    const size_t nl_sz = (size_t)nl;
    const size_t ns_sz = (size_t)ns;
    double *cl_re = nl > 0 ? (double *)calloc(n_act_sz * 2u * nl_sz, sizeof(double)) : NULL;
    double *cl_im = nl > 0 ? (double *)calloc(n_act_sz * 2u * nl_sz, sizeof(double)) : NULL;
    double *cs_re = ns > 0 ? (double *)calloc(n_act_sz * 2u * ns_sz, sizeof(double)) : NULL;
    double *cs_im = ns > 0 ? (double *)calloc(n_act_sz * 2u * ns_sz, sizeof(double)) : NULL;
    double *tl_re = nl > 0 ? (double *)calloc(n_act_sz * 2u * nl_sz, sizeof(double)) : NULL;
    double *tl_im = nl > 0 ? (double *)calloc(n_act_sz * 2u * nl_sz, sizeof(double)) : NULL;
    double *ts_re = ns > 0 ? (double *)calloc(n_act_sz * 2u * ns_sz, sizeof(double)) : NULL;
    double *ts_im = ns > 0 ? (double *)calloc(n_act_sz * 2u * ns_sz, sizeof(double)) : NULL;
    double *p_ll = nl > 0 ? (double *)calloc(nl_sz * nl_sz, sizeof(double)) : NULL;
    double *p_ss = ns > 0 ? (double *)calloc(ns_sz * ns_sz, sizeof(double)) : NULL;
    double *vec_l = NULL, *vec_s = NULL, *vec_l_T = NULL, *vec_s_T = NULL;
    double *ctr_xyz = NULL, *rad_w0 = NULL, *rad_w1 = NULL;
    double *gvec_l_T = NULL, *gvec_s_T = NULL;
    uint8_t *eg_cid = NULL, *ctr_lmax = NULL, *gl_cid = NULL, *gs_cid = NULL, *gl_lxyz = NULL, *gs_lxyz = NULL;
    double *eg_alpha = NULL;
    int32_t *rad_off = NULL;
    uint16_t *rad_eg = NULL, *gl_rad = NULL, *gs_rad = NULL;
    int32_t *l_runs = nl > 0 ? (int32_t *)malloc(4u * (size_t)nl * sizeof(int32_t)) : NULL;
    int32_t *s_runs = ns > 0 ? (int32_t *)malloc(4u * (size_t)ns * sizeof(int32_t)) : NULL;
    uint8_t *l_lxyz = nl > 0 ? (uint8_t *)malloc(3u * (size_t)nl * sizeof(uint8_t)) : NULL;
    uint8_t *s_lxyz = ns > 0 ? (uint8_t *)malloc(3u * (size_t)ns * sizeof(uint8_t)) : NULL;
    int32_t *l_slot_eg = nl > 0 ? (int32_t *)malloc((size_t)nl * sizeof(int32_t)) : NULL;
    int32_t *s_slot_eg = ns > 0 ? (int32_t *)malloc((size_t)ns * sizeof(int32_t)) : NULL;
    if ((nl > 0 && (!cl_re || !cl_im || !tl_re || !tl_im || !p_ll || !l_runs || !l_lxyz || !l_slot_eg)) ||
        (ns > 0 && (!cs_re || !cs_im || !ts_re || !ts_im || !p_ss || !s_runs || !s_lxyz || !s_slot_eg))) goto fail;
    for (int32_t j = 0; j < nl; ++j) l_slot_eg[j] = -1;
    for (int32_t j = 0; j < ns; ++j) s_slot_eg[j] = -1;

    int32_t n_l_runs = 0, n_s_runs = 0;
    for (int32_t sh = 0; sh < n_shells; ++sh) {
        if (!density->shell_active[sh]) continue;
        const size_t sb = density->shell_off[sh];
        const size_t se = density->shell_off[sh + 1u];
        if (sb >= se) continue;
        const int32_t eg = (int32_t)sh_eg[sh];
        size_t mu = sb;
        while (mu < se) {
            const uint8_t base = density->prim_comp_base[mu];
            const int32_t slot_beg = slot_mu[mu];
            int32_t run_lmax = 0;
            size_t end_mu = mu;
            while (end_mu < se && density->prim_comp_base[end_mu] == base) {
                const int32_t slot = slot_mu[end_mu];
                if (slot != slot_beg + (int32_t)(end_mu - mu)) break;
                const int32_t lx = density->terms[end_mu].exp_xyz[0];
                const int32_t ly = density->terms[end_mu].exp_xyz[1];
                const int32_t lz = density->terms[end_mu].exp_xyz[2];
                if (lx > run_lmax) run_lmax = lx;
                if (ly > run_lmax) run_lmax = ly;
                if (lz > run_lmax) run_lmax = lz;
                if (base == 0u) {
                    l_lxyz[3u * (size_t)slot] = (uint8_t)lx;
                    l_lxyz[3u * (size_t)slot + 1u] = (uint8_t)ly;
                    l_lxyz[3u * (size_t)slot + 2u] = (uint8_t)lz;
                    l_slot_eg[slot] = eg;
                } else {
                    s_lxyz[3u * (size_t)slot] = (uint8_t)lx;
                    s_lxyz[3u * (size_t)slot + 1u] = (uint8_t)ly;
                    s_lxyz[3u * (size_t)slot + 2u] = (uint8_t)lz;
                    s_slot_eg[slot] = eg;
                }
                ++end_mu;
            }
            const int32_t slot_end = slot_beg + (int32_t)(end_mu - mu);
            if (base == 0u) {
                if (n_l_runs > 0 && l_runs[4 * (n_l_runs - 1)] == eg &&
                    l_runs[4 * (n_l_runs - 1) + 3] == slot_beg &&
                    l_runs[4 * (n_l_runs - 1) + 1] == run_lmax) {
                    l_runs[4 * (n_l_runs - 1) + 3] = slot_end;
                } else {
                    l_runs[4 * n_l_runs] = eg;
                    l_runs[4 * n_l_runs + 1] = run_lmax;
                    l_runs[4 * n_l_runs + 2] = slot_beg;
                    l_runs[4 * n_l_runs + 3] = slot_end;
                    ++n_l_runs;
                }
            } else {
                if (n_s_runs > 0 && s_runs[4 * (n_s_runs - 1)] == eg &&
                    s_runs[4 * (n_s_runs - 1) + 3] == slot_beg &&
                    s_runs[4 * (n_s_runs - 1) + 1] == run_lmax) {
                    s_runs[4 * (n_s_runs - 1) + 3] = slot_end;
                } else {
                    s_runs[4 * n_s_runs] = eg;
                    s_runs[4 * n_s_runs + 1] = run_lmax;
                    s_runs[4 * n_s_runs + 2] = slot_beg;
                    s_runs[4 * n_s_runs + 3] = slot_end;
                    ++n_s_runs;
                }
            }
            mu = end_mu;
        }
    }

    for (int32_t mu = 0; mu < n_prims; ++mu) {
        const uint8_t base = density->prim_comp_base[mu];
        const int32_t slot = slot_mu[mu];
        for (int32_t sp = 0; sp < 2; ++sp) {
            const size_t ch = (size_t)mu * 2u + (size_t)sp;
            for (size_t m = density->nz_c_off[ch]; m < density->nz_c_off[ch + 1u]; ++m) {
                const int32_t ai = density->nz_c_ai[m];
                if (ai < 0 || ai >= n_act || !isfinite(density->nz_c_re[m]) ||
                    !isfinite(density->nz_c_im[m])) goto fail;
                if (base == 0u) {
                    const size_t off = ((size_t)ai * 2u + (size_t)sp) * nl_sz + (size_t)slot;
                    cl_re[off] = density->nz_c_re[m];
                    cl_im[off] = density->nz_c_im[m];
                } else {
                    const size_t off = ((size_t)ai * 2u + (size_t)sp) * ns_sz + (size_t)slot;
                    cs_re[off] = density->nz_c_re[m];
                    cs_im[off] = density->nz_c_im[m];
                }
            }
        }
    }

    for (size_t k = 0u; k < density->n_nz; ++k) {
        const int32_t p = density->nz_ai_p[k];
        const int32_t q = density->nz_ai_q[k];
        const double dr = density->nz_re[k];
        const double di = density->nz_im[k];
        if (p < 0 || p >= n_act || q < 0 || q >= n_act || !isfinite(dr) || !isfinite(di)) goto fail;
        for (int32_t sp = 0; sp < 2; ++sp) {
            if (nl > 0) {
                const size_t prow = ((size_t)p * 2u + (size_t)sp) * nl_sz;
                const size_t qrow = ((size_t)q * 2u + (size_t)sp) * nl_sz;
                for (size_t b = 0u; b < nl_sz; ++b) {
                    const double cr = cl_re[qrow + b];
                    const double ci = cl_im[qrow + b];
                    tl_re[prow + b] += dr * cr - di * ci;
                    tl_im[prow + b] += dr * ci + di * cr;
                }
            }
            if (ns > 0) {
                const size_t prow = ((size_t)p * 2u + (size_t)sp) * ns_sz;
                const size_t qrow = ((size_t)q * 2u + (size_t)sp) * ns_sz;
                for (size_t b = 0u; b < ns_sz; ++b) {
                    const double cr = cs_re[qrow + b];
                    const double ci = cs_im[qrow + b];
                    ts_re[prow + b] += dr * cr - di * ci;
                    ts_im[prow + b] += dr * ci + di * cr;
                }
            }
        }
    }

    for (int32_t p = 0; p < n_act; ++p) {
        for (int32_t sp = 0; sp < 2; ++sp) {
            if (nl > 0) {
                const size_t prow = ((size_t)p * 2u + (size_t)sp) * nl_sz;
                for (size_t a = 0u; a < nl_sz; ++a) {
                    const double ar = cl_re[prow + a];
                    const double ai = cl_im[prow + a];
                    if (ar == 0.0 && ai == 0.0) continue;
                    double *dst = p_ll + a * nl_sz;
                    for (size_t b = 0u; b < nl_sz; ++b) {
                        dst[b] += ar * tl_re[prow + b] + ai * tl_im[prow + b];
                    }
                }
            }
            if (ns > 0) {
                const size_t prow = ((size_t)p * 2u + (size_t)sp) * ns_sz;
                for (size_t a = 0u; a < ns_sz; ++a) {
                    const double ar = cs_re[prow + a];
                    const double ai = cs_im[prow + a];
                    if (ar == 0.0 && ai == 0.0) continue;
                    double *dst = p_ss + a * ns_sz;
                    for (size_t b = 0u; b < ns_sz; ++b) {
                        dst[b] += ar * ts_re[prow + b] + ai * ts_im[prow + b];
                    }
                }
            }
        }
    }

    int32_t grp_ready = 0;
    int32_t n_ctr = 0, n_rprof = 0, ngl = 0, ngs = 0;
    int32_t grank_l = 0, grank_s = 0, grstride_l = 0, grstride_s = 0;
    ctr_xyz = (double *)malloc(3u * (size_t)n_eg * sizeof(double));
    eg_cid = (uint8_t *)malloc((size_t)n_eg * sizeof(uint8_t));
    eg_alpha = (double *)malloc((size_t)n_eg * sizeof(double));
    ctr_lmax = (uint8_t *)calloc((size_t)n_eg, sizeof(uint8_t));
    if (ctr_xyz && eg_cid && eg_alpha && ctr_lmax) {
        int ctr_ok = 1;
        for (int32_t g = 0; g < n_eg; ++g) {
            const double *gm = eg_meta + 4u * (size_t)g;
            if (!(gm[3] > 0.0) || !isfinite(gm[3]) || !(gm[3] < 1e10)) { ctr_ok = 0; break; }
            eg_alpha[g] = gm[3];
            int32_t cid = n_ctr;
            for (int32_t c = 0; c < n_ctr; ++c) {
                if (memcmp(ctr_xyz + 3u * (size_t)c, gm, 3u * sizeof(double)) == 0) {
                    cid = c;
                    break;
                }
            }
            if (cid == n_ctr) {
                if (n_ctr >= 255) { ctr_ok = 0; break; }
                memcpy(ctr_xyz + 3u * (size_t)n_ctr, gm, 3u * sizeof(double));
                ++n_ctr;
            }
            eg_cid[g] = (uint8_t)cid;
        }
        int32_t *prim_grp_l = NULL, *prim_grp_s = NULL;
        double *prim_w_l = NULL, *prim_w_s = NULL;
        int32_t *grp_rep_l = NULL, *grp_rep_s = NULL;
        double *p_ll_grp = NULL, *p_ss_grp = NULL, *gvec_l = NULL, *gvec_s = NULL;
        if (ctr_ok && n_ctr > 0 &&
            aim_wfx_4c_build_j0_ao_groups(nl, n_act, cl_re, cl_im, l_slot_eg, eg_cid, l_lxyz,
                                          &ngl, &prim_grp_l, &prim_w_l, &grp_rep_l,
                                          &gl_cid, &gl_lxyz) == AIM_OK &&
            aim_wfx_4c_build_j0_ao_groups(ns, n_act, cs_re, cs_im, s_slot_eg, eg_cid, s_lxyz,
                                          &ngs, &prim_grp_s, &prim_w_s, &grp_rep_s,
                                          &gs_cid, &gs_lxyz) == AIM_OK &&
            (ngl + ngs) > 0) {
            const int32_t rad_cap = 256;
            const int32_t term_cap = (nl + ns > 0) ? (nl + ns) : 1;
            rad_off = (int32_t *)calloc((size_t)(rad_cap + 1), sizeof(*rad_off));
            rad_eg = (uint16_t *)malloc((size_t)term_cap * sizeof(*rad_eg));
            rad_w0 = (double *)malloc((size_t)term_cap * sizeof(*rad_w0));
            rad_w1 = (double *)malloc((size_t)term_cap * sizeof(*rad_w1));
            gl_rad = (uint16_t *)malloc((ngl > 0 ? (size_t)ngl : 1u) * sizeof(*gl_rad));
            gs_rad = (uint16_t *)malloc((ngs > 0 ? (size_t)ngs : 1u) * sizeof(*gs_rad));
            p_ll_grp = ngl > 0 ? (double *)malloc((size_t)ngl * (size_t)ngl * sizeof(double)) : NULL;
            p_ss_grp = ngs > 0 ? (double *)malloc((size_t)ngs * (size_t)ngs * sizeof(double)) : NULL;
            int grp_ok = rad_off && rad_eg && rad_w0 && rad_w1 && gl_rad && gs_rad &&
                         (ngl == 0 || p_ll_grp) && (ngs == 0 || p_ss_grp);
            int32_t n_terms = 0;
            if (grp_ok) {
                for (int32_t g = 0; g < ngl && grp_ok; ++g) {
                    if (aim_wfx_4c_intern_j0_rad_profile(nl, g, prim_grp_l, prim_w_l, l_slot_eg,
                                                         eg_meta, &n_rprof, rad_cap, rad_off,
                                                         &n_terms, term_cap, rad_eg, rad_w0, rad_w1,
                                                         &gl_rad[g]) != AIM_OK) grp_ok = 0;
                }
                for (int32_t g = 0; g < ngs && grp_ok; ++g) {
                    if (aim_wfx_4c_intern_j0_rad_profile(ns, g, prim_grp_s, prim_w_s, s_slot_eg,
                                                         eg_meta, &n_rprof, rad_cap, rad_off,
                                                         &n_terms, term_cap, rad_eg, rad_w0, rad_w1,
                                                         &gs_rad[g]) != AIM_OK) grp_ok = 0;
                }
            }
            if (grp_ok && n_rprof > 0) {
                for (int32_t a = 0; a < ngl; ++a) {
                    const size_t ra = (size_t)grp_rep_l[a];
                    for (int32_t b = 0; b < ngl; ++b)
                        p_ll_grp[(size_t)a * (size_t)ngl + (size_t)b] =
                            p_ll[ra * nl_sz + (size_t)grp_rep_l[b]];
                }
                for (int32_t a = 0; a < ngs; ++a) {
                    const size_t ra = (size_t)grp_rep_s[a];
                    for (int32_t b = 0; b < ngs; ++b)
                        p_ss_grp[(size_t)a * (size_t)ngs + (size_t)b] =
                            p_ss[ra * ns_sz + (size_t)grp_rep_s[b]];
                }
                int32_t gstride_l = 0, gstride_s = 0;
                if (ngl > 0 && aim_wfx_4c_build_j0_block(ngl, p_ll_grp, &gstride_l, &grank_l, &gvec_l) != AIM_OK)
                    grp_ok = 0;
                if (grp_ok && ngs > 0 && aim_wfx_4c_build_j0_block(ngs, p_ss_grp, &gstride_s, &grank_s, &gvec_s) != AIM_OK)
                    grp_ok = 0;
                if (grp_ok) {
                    grstride_l = grank_l > 0 ? ((grank_l + 3) & ~3) : 0;
                    grstride_s = grank_s > 0 ? ((grank_s + 3) & ~3) : 0;
                    if (grstride_l > 256 || grstride_s > 384) grp_ok = 0;
                }
                if (grp_ok) {
                    gvec_l_T = (double *)calloc(grstride_l > 0 ? (size_t)ngl * (size_t)grstride_l : 1u, sizeof(double));
                    gvec_s_T = (double *)calloc(grstride_s > 0 ? (size_t)ngs * (size_t)grstride_s : 1u, sizeof(double));
                    if (!gvec_l_T || !gvec_s_T) grp_ok = 0;
                }
                if (grp_ok) {
                    for (int32_t j = 0; j < ngl; ++j) {
                        const uint8_t cid = gl_cid[j];
                        const uint8_t *lxyz = gl_lxyz + 3u * (size_t)j;
                        for (int q = 0; q < 3; ++q) {
                            if (lxyz[q] > ctr_lmax[cid]) ctr_lmax[cid] = lxyz[q];
                        }
                    }
                    for (int32_t j = 0; j < ngs; ++j) {
                        const uint8_t cid = gs_cid[j];
                        const uint8_t *lxyz = gs_lxyz + 3u * (size_t)j;
                        for (int q = 0; q < 3; ++q) {
                            if (lxyz[q] > ctr_lmax[cid]) ctr_lmax[cid] = lxyz[q];
                        }
                    }
                    for (int32_t rb = 0; rb < grstride_l; rb += 4) {
                        const int32_t tb = rb >> 2;
                        const double *s0 = (rb + 0 < grank_l) ? (gvec_l + (size_t)(rb + 0) * (size_t)gstride_l) : NULL;
                        const double *s1 = (rb + 1 < grank_l) ? (gvec_l + (size_t)(rb + 1) * (size_t)gstride_l) : NULL;
                        const double *s2 = (rb + 2 < grank_l) ? (gvec_l + (size_t)(rb + 2) * (size_t)gstride_l) : NULL;
                        const double *s3 = (rb + 3 < grank_l) ? (gvec_l + (size_t)(rb + 3) * (size_t)gstride_l) : NULL;
                        double *dst = gvec_l_T + (size_t)tb * (size_t)ngl * 4u;
                        for (int32_t j = 0; j < ngl; ++j) {
                            dst[4u * (size_t)j + 0u] = s0 ? s0[j] : 0.0;
                            dst[4u * (size_t)j + 1u] = s1 ? s1[j] : 0.0;
                            dst[4u * (size_t)j + 2u] = s2 ? s2[j] : 0.0;
                            dst[4u * (size_t)j + 3u] = s3 ? s3[j] : 0.0;
                        }
                    }
                    for (int32_t rb = 0; rb < grstride_s; rb += 4) {
                        const int32_t tb = rb >> 2;
                        const double *s0 = (rb + 0 < grank_s) ? (gvec_s + (size_t)(rb + 0) * (size_t)gstride_s) : NULL;
                        const double *s1 = (rb + 1 < grank_s) ? (gvec_s + (size_t)(rb + 1) * (size_t)gstride_s) : NULL;
                        const double *s2 = (rb + 2 < grank_s) ? (gvec_s + (size_t)(rb + 2) * (size_t)gstride_s) : NULL;
                        const double *s3 = (rb + 3 < grank_s) ? (gvec_s + (size_t)(rb + 3) * (size_t)gstride_s) : NULL;
                        double *dst = gvec_s_T + (size_t)tb * (size_t)ngs * 4u;
                        for (int32_t j = 0; j < ngs; ++j) {
                            dst[4u * (size_t)j + 0u] = s0 ? s0[j] : 0.0;
                            dst[4u * (size_t)j + 1u] = s1 ? s1[j] : 0.0;
                            dst[4u * (size_t)j + 2u] = s2 ? s2[j] : 0.0;
                            dst[4u * (size_t)j + 3u] = s3 ? s3[j] : 0.0;
                        }
                    }
                    grp_ready = 1;
                }
            }
        }
        free(prim_grp_l); free(prim_grp_s);
        free(prim_w_l); free(prim_w_s);
        free(grp_rep_l); free(grp_rep_s);
        free(p_ll_grp); free(p_ss_grp);
        free(gvec_l); free(gvec_s);
    }
    if (!grp_ready) {
        free(ctr_xyz); free(eg_cid); free(eg_alpha); free(ctr_lmax); free(rad_off); free(rad_eg); free(rad_w0); free(rad_w1);
        free(gl_cid); free(gs_cid); free(gl_rad); free(gs_rad); free(gl_lxyz); free(gs_lxyz);
        free(gvec_l_T); free(gvec_s_T);
        ctr_xyz = NULL; eg_cid = NULL; eg_alpha = NULL; ctr_lmax = NULL; rad_off = NULL; rad_eg = NULL; rad_w0 = rad_w1 = NULL;
        gl_cid = gs_cid = gl_lxyz = gs_lxyz = NULL; gl_rad = gs_rad = NULL;
        gvec_l_T = gvec_s_T = NULL;
        n_ctr = n_rprof = ngl = ngs = grank_l = grank_s = grstride_l = grstride_s = 0;
    }

    int32_t stride_l = 0, rank_l = 0, stride_s = 0, rank_s = 0;
    if (nl > 0 && aim_wfx_4c_build_j0_block(nl, p_ll, &stride_l, &rank_l, &vec_l) != AIM_OK)
        goto fail;
    if (ns > 0 && aim_wfx_4c_build_j0_block(ns, p_ss, &stride_s, &rank_s, &vec_s) != AIM_OK)
        goto fail;

    const int32_t rstride_l = rank_l > 0 ? ((rank_l + 3) & ~3) : 0;
    const int32_t rstride_s = rank_s > 0 ? ((rank_s + 3) & ~3) : 0;
    if (rstride_l > 256 || rstride_s > 384) goto fail;
    vec_l_T = (double *)calloc(rstride_l > 0 ? (size_t)nl * (size_t)rstride_l : 1u, sizeof(double));
    vec_s_T = (double *)calloc(rstride_s > 0 ? (size_t)ns * (size_t)rstride_s : 1u, sizeof(double));
    if (!vec_l_T || !vec_s_T) goto fail;
    for (int32_t r = 0; r < rank_l; ++r) {
        const double *src = vec_l + (size_t)r * (size_t)stride_l;
        for (int32_t j = 0; j < nl; ++j)
            vec_l_T[(size_t)j * (size_t)rstride_l + (size_t)r] = src[j];
    }
    for (int32_t r = 0; r < rank_s; ++r) {
        const double *src = vec_s + (size_t)r * (size_t)stride_s;
        for (int32_t j = 0; j < ns; ++j)
            vec_s_T[(size_t)j * (size_t)rstride_s + (size_t)r] = src[j];
    }

    density->j0_nl = nl;
    density->j0_ns = ns;
    density->j0_stride_l = stride_l;
    density->j0_stride_s = stride_s;
    density->j0_rank_l = rank_l;
    density->j0_rank_s = rank_s;
    density->j0_rstride_l = rstride_l;
    density->j0_rstride_s = rstride_s;
    density->j0_n_eg = n_eg;
    density->j0_slot_mu = slot_mu;
    density->j0_sh_lmax = sh_lmax;
    density->j0_sh_eg = sh_eg;
    density->j0_sh_comp = sh_comp;
    density->j0_n_l_runs = n_l_runs;
    density->j0_n_s_runs = n_s_runs;
    density->j0_l_runs = l_runs;
    density->j0_s_runs = s_runs;
    density->j0_l_lxyz = l_lxyz;
    density->j0_s_lxyz = s_lxyz;
    density->j0_sh_slot_range = sh_slot_range;
    density->j0_eg_meta = eg_meta;
    density->j0_vec_l = vec_l;
    density->j0_vec_s = vec_s;
    density->j0_vec_l_T = vec_l_T;
    density->j0_vec_s_T = vec_s_T;
    density->j0_grp_ready = grp_ready;
    density->j0_n_ctr = n_ctr;
    density->j0_ctr_xyz = ctr_xyz;
    density->j0_eg_cid = eg_cid;
    density->j0_eg_alpha = eg_alpha;
    density->j0_ctr_lmax = ctr_lmax;
    density->j0_n_rprof = n_rprof;
    density->j0_rad_off = rad_off;
    density->j0_rad_eg = rad_eg;
    density->j0_rad_w0 = rad_w0;
    density->j0_rad_w1 = rad_w1;
    density->j0_ngl = ngl;
    density->j0_ngs = ngs;
    density->j0_grank_l = grank_l;
    density->j0_grank_s = grank_s;
    density->j0_grstride_l = grstride_l;
    density->j0_grstride_s = grstride_s;
    density->j0_gl_cid = gl_cid;
    density->j0_gs_cid = gs_cid;
    density->j0_gl_rad = gl_rad;
    density->j0_gs_rad = gs_rad;
    density->j0_gl_lxyz = gl_lxyz;
    density->j0_gs_lxyz = gs_lxyz;
    density->j0_gvec_l_T = gvec_l_T;
    density->j0_gvec_s_T = gvec_s_T;
    density->j0_ready = 1;
    slot_mu = NULL;
    sh_lmax = NULL;
    sh_eg = NULL;
    sh_comp = NULL;
    l_runs = s_runs = NULL;
    l_lxyz = s_lxyz = NULL;
    sh_slot_range = NULL;
    eg_meta = NULL;
    vec_l = vec_s = vec_l_T = vec_s_T = NULL;
    ctr_xyz = rad_w0 = rad_w1 = gvec_l_T = gvec_s_T = eg_alpha = NULL;
    eg_cid = ctr_lmax = gl_cid = gs_cid = gl_lxyz = gs_lxyz = NULL;
    rad_off = NULL;
    rad_eg = gl_rad = gs_rad = NULL;

fail:
    free(ctr_xyz);
    free(eg_cid);
    free(eg_alpha);
    free(ctr_lmax);
    free(rad_off);
    free(rad_eg);
    free(rad_w0);
    free(rad_w1);
    free(gl_cid);
    free(gs_cid);
    free(gl_rad);
    free(gs_rad);
    free(gl_lxyz);
    free(gs_lxyz);
    free(gvec_l_T);
    free(gvec_s_T);
    free(l_slot_eg);
    free(s_slot_eg);
    free(vec_l_T);
    free(vec_s_T);
    free(vec_l);
    free(vec_s);
    free(p_ll);
    free(p_ss);
    free(tl_re);
    free(tl_im);
    free(ts_re);
    free(ts_im);
    free(cl_re);
    free(cl_im);
    free(cs_re);
    free(cs_im);
    free(slot_mu);
    free(sh_lmax);
    free(sh_eg);
    free(sh_comp);
    free(l_runs);
    free(s_runs);
    free(l_lxyz);
    free(s_lxyz);
    free(sh_slot_range);
    free(eg_meta);
}

static int32_t aim_wfx_4c_eval_shifted_j0_grp_jet1(
    const aim_wfx_4c_density *density, const double xyz[3],
    double *shift_out, double *rho_out, double grad_out[3])
{
    const int32_t n_ctr = density->j0_n_ctr;
    const int32_t n_eg = density->j0_n_eg;
    const int32_t n_rprof = density->j0_n_rprof;
    const double * restrict ctr_xyz = density->j0_ctr_xyz;
    const uint8_t * restrict eg_cid = density->j0_eg_cid;
    const double * restrict eg_alpha = density->j0_eg_alpha;
    const uint8_t * restrict ctr_lmax = density->j0_ctr_lmax;
    double ctr_r2[256];
    for (int32_t c = 0; c < n_ctr; ++c) {
        const double dx = xyz[0] - ctr_xyz[3u * (size_t)c];
        const double dy = xyz[1] - ctr_xyz[3u * (size_t)c + 1u];
        const double dz = xyz[2] - ctr_xyz[3u * (size_t)c + 2u];
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (!(r2 < 1e10) || !isfinite(r2)) return 1;
        ctr_r2[c] = r2;
    }
    double eg_e[256], eg_env[256];
    double shift = INFINITY;
    int32_t min_g = 0;
    for (int32_t g = 0; g < n_eg; ++g) {
        const double e = eg_alpha[g] * ctr_r2[eg_cid[g]];
        if (!isfinite(e)) return 1;
        eg_e[g] = e;
        if (e < shift) { shift = e; min_g = g; }
    }
    if (!isfinite(shift)) return AIM_ERR_RANGE;
    for (int32_t g = 0; g < n_eg; ++g) {
        const double ex = eg_e[g] - shift;
        if (!isfinite(ex)) return 1;
        eg_env[g] = (g == min_g) ? 1.0 : ((ex >= 746.0) ? 0.0 : exp(-ex));
    }
    const int32_t * restrict rad_off = density->j0_rad_off;
    const uint16_t * restrict rad_eg = density->j0_rad_eg;
    const double * restrict rad_w0 = density->j0_rad_w0;
    const double * restrict rad_w1 = density->j0_rad_w1;
    double rad_f0[256], rad_f1[256];
    for (int32_t rad = 0; rad < n_rprof; ++rad) {
        double f0 = 0.0, f1 = 0.0;
        for (int32_t m = rad_off[rad]; m < rad_off[rad + 1]; ++m) {
            const double ev = eg_env[rad_eg[m]];
            f0 += rad_w0[m] * ev;
            f1 += rad_w1[m] * ev;
        }
        rad_f0[rad] = f0;
        rad_f1[rad] = f1;
    }

    _Alignas(32) double xv[384][4];
    int32_t v_off[384];
    double rho_scaled = 0.0, g0 = 0.0, g1 = 0.0, g2 = 0.0;
    double px[AIM_MAX_PRIM_L + 2], py[AIM_MAX_PRIM_L + 2], pz[AIM_MAX_PRIM_L + 2];
    for (int comp = 0; comp < 2; ++comp) {
        const int32_t n_grp = comp == 0 ? density->j0_ngl : density->j0_ngs;
        const int32_t grstride = comp == 0 ? density->j0_grstride_l : density->j0_grstride_s;
        if (grstride <= 0 || n_grp <= 0) continue;
        const uint8_t * restrict g_cid = comp == 0 ? density->j0_gl_cid : density->j0_gs_cid;
        const uint16_t * restrict g_rad = comp == 0 ? density->j0_gl_rad : density->j0_gs_rad;
        const uint8_t * restrict g_lxyz = comp == 0 ? density->j0_gl_lxyz : density->j0_gs_lxyz;
        const double * restrict vec_T = comp == 0 ? density->j0_gvec_l_T : density->j0_gvec_s_T;
        int32_t last_cid = -1;
        double dx = 0.0, dy = 0.0, dz = 0.0;
        px[0] = py[0] = pz[0] = 1.0;
        int32_t n_act = 0;
        for (int32_t s = 0; s < n_grp; ++s) {
            const uint16_t rad = g_rad[s];
            const double f0 = rad_f0[rad];
            const double f1 = rad_f1[rad];
            if (f0 == 0.0 && f1 == 0.0) continue;
            const int32_t cid = (int32_t)g_cid[s];
            if (cid != last_cid) {
                dx = xyz[0] - ctr_xyz[3u * (size_t)cid];
                dy = xyz[1] - ctr_xyz[3u * (size_t)cid + 1u];
                dz = xyz[2] - ctr_xyz[3u * (size_t)cid + 2u];
                const int32_t lmax1 = (int32_t)ctr_lmax[cid] + 1;
                for (int32_t m = 0; m < lmax1; ++m) {
                    px[m + 1] = px[m] * dx;
                    py[m + 1] = py[m] * dy;
                    pz[m + 1] = pz[m] * dz;
                }
                last_cid = cid;
            }
            const uint8_t *lxyz = g_lxyz + 3u * (size_t)s;
            const int32_t lx = (int32_t)lxyz[0];
            const int32_t ly = (int32_t)lxyz[1];
            const int32_t lz = (int32_t)lxyz[2];
            const double px0 = px[lx], py0 = py[ly], pz0 = pz[lz];
            const double dx_term = (lx > 0 ? (double)lx * px[lx - 1] * f0 : 0.0) + px[lx + 1] * f1;
            const double dy_term = (ly > 0 ? (double)ly * py[ly - 1] * f0 : 0.0) + py[ly + 1] * f1;
            const double dz_term = (lz > 0 ? (double)lz * pz[lz - 1] * f0 : 0.0) + pz[lz + 1] * f1;
            const double pyz = py0 * pz0;
            xv[n_act][0] = (px0 * pyz) * f0;
            xv[n_act][1] = dx_term * pyz;
            xv[n_act][2] = (px0 * pz0) * dy_term;
            xv[n_act][3] = (px0 * py0) * dz_term;
            v_off[n_act] = s;
            ++n_act;
        }
        if (n_act <= 0) continue;
        if (n_act == n_grp) {
            for (int32_t rb = 0; rb < grstride; rb += 4) {
                const double * restrict vp = vec_T + (size_t)rb * (size_t)n_grp;
#if defined(AIM_HAVE_X86_SSE2)
                __m128d r0_lo = _mm_setzero_pd(), r0_hi = _mm_setzero_pd();
                __m128d r1_lo = _mm_setzero_pd(), r1_hi = _mm_setzero_pd();
                __m128d r2_lo = _mm_setzero_pd(), r2_hi = _mm_setzero_pd();
                __m128d r3_lo = _mm_setzero_pd(), r3_hi = _mm_setzero_pd();
                for (int32_t k = 0; k < n_grp; ++k, vp += 4) {
                    const __m128d x_lo = _mm_load_pd(&xv[k][0]);
                    const __m128d x_hi = _mm_load_pd(&xv[k][2]);
                    const __m128d c0 = _mm_set1_pd(vp[0]);
                    const __m128d c1 = _mm_set1_pd(vp[1]);
                    const __m128d c2 = _mm_set1_pd(vp[2]);
                    const __m128d c3 = _mm_set1_pd(vp[3]);
                    r0_lo = _mm_add_pd(r0_lo, _mm_mul_pd(c0, x_lo));
                    r0_hi = _mm_add_pd(r0_hi, _mm_mul_pd(c0, x_hi));
                    r1_lo = _mm_add_pd(r1_lo, _mm_mul_pd(c1, x_lo));
                    r1_hi = _mm_add_pd(r1_hi, _mm_mul_pd(c1, x_hi));
                    r2_lo = _mm_add_pd(r2_lo, _mm_mul_pd(c2, x_lo));
                    r2_hi = _mm_add_pd(r2_hi, _mm_mul_pd(c2, x_hi));
                    r3_lo = _mm_add_pd(r3_lo, _mm_mul_pd(c3, x_lo));
                    r3_hi = _mm_add_pd(r3_hi, _mm_mul_pd(c3, x_hi));
                }
                double a0[4], a1[4], a2[4], a3[4];
                _mm_storeu_pd(&a0[0], r0_lo); _mm_storeu_pd(&a0[2], r0_hi);
                _mm_storeu_pd(&a1[0], r1_lo); _mm_storeu_pd(&a1[2], r1_hi);
                _mm_storeu_pd(&a2[0], r2_lo); _mm_storeu_pd(&a2[2], r2_hi);
                _mm_storeu_pd(&a3[0], r3_lo); _mm_storeu_pd(&a3[2], r3_hi);
                rho_scaled += (a0[0] * a0[0] + a1[0] * a1[0]) + (a2[0] * a2[0] + a3[0] * a3[0]);
                g0 += 2.0 * ((a0[0] * a0[1] + a1[0] * a1[1]) + (a2[0] * a2[1] + a3[0] * a3[1]));
                g1 += 2.0 * ((a0[0] * a0[2] + a1[0] * a1[2]) + (a2[0] * a2[2] + a3[0] * a3[2]));
                g2 += 2.0 * ((a0[0] * a0[3] + a1[0] * a1[3]) + (a2[0] * a2[3] + a3[0] * a3[3]));
#else
                double a00 = 0.0, a01 = 0.0, a02 = 0.0, a03 = 0.0;
                double a10 = 0.0, a11 = 0.0, a12 = 0.0, a13 = 0.0;
                double a20 = 0.0, a21 = 0.0, a22 = 0.0, a23 = 0.0;
                double a30 = 0.0, a31 = 0.0, a32 = 0.0, a33 = 0.0;
                for (int32_t k = 0; k < n_grp; ++k, vp += 4) {
                    const double x0 = xv[k][0], x1 = xv[k][1], x2 = xv[k][2], x3 = xv[k][3];
                    const double c0 = vp[0], c1 = vp[1], c2 = vp[2], c3 = vp[3];
                    a00 += c0 * x0; a01 += c0 * x1; a02 += c0 * x2; a03 += c0 * x3;
                    a10 += c1 * x0; a11 += c1 * x1; a12 += c1 * x2; a13 += c1 * x3;
                    a20 += c2 * x0; a21 += c2 * x1; a22 += c2 * x2; a23 += c2 * x3;
                    a30 += c3 * x0; a31 += c3 * x1; a32 += c3 * x2; a33 += c3 * x3;
                }
                rho_scaled += (a00 * a00 + a10 * a10) + (a20 * a20 + a30 * a30);
                g0 += 2.0 * ((a00 * a01 + a10 * a11) + (a20 * a21 + a30 * a31));
                g1 += 2.0 * ((a00 * a02 + a10 * a12) + (a20 * a22 + a30 * a32));
                g2 += 2.0 * ((a00 * a03 + a10 * a13) + (a20 * a23 + a30 * a33));
#endif
            }
        } else {
            for (int32_t rb = 0; rb < grstride; rb += 4) {
                const double * restrict tile = vec_T + (size_t)rb * (size_t)n_grp;
#if defined(AIM_HAVE_X86_SSE2)
                __m128d r0_lo = _mm_setzero_pd(), r0_hi = _mm_setzero_pd();
                __m128d r1_lo = _mm_setzero_pd(), r1_hi = _mm_setzero_pd();
                __m128d r2_lo = _mm_setzero_pd(), r2_hi = _mm_setzero_pd();
                __m128d r3_lo = _mm_setzero_pd(), r3_hi = _mm_setzero_pd();
                for (int32_t k = 0; k < n_act; ++k) {
                    const __m128d x_lo = _mm_load_pd(&xv[k][0]);
                    const __m128d x_hi = _mm_load_pd(&xv[k][2]);
                    const double * restrict vp = tile + 4u * (size_t)v_off[k];
                    const __m128d c0 = _mm_set1_pd(vp[0]);
                    const __m128d c1 = _mm_set1_pd(vp[1]);
                    const __m128d c2 = _mm_set1_pd(vp[2]);
                    const __m128d c3 = _mm_set1_pd(vp[3]);
                    r0_lo = _mm_add_pd(r0_lo, _mm_mul_pd(c0, x_lo));
                    r0_hi = _mm_add_pd(r0_hi, _mm_mul_pd(c0, x_hi));
                    r1_lo = _mm_add_pd(r1_lo, _mm_mul_pd(c1, x_lo));
                    r1_hi = _mm_add_pd(r1_hi, _mm_mul_pd(c1, x_hi));
                    r2_lo = _mm_add_pd(r2_lo, _mm_mul_pd(c2, x_lo));
                    r2_hi = _mm_add_pd(r2_hi, _mm_mul_pd(c2, x_hi));
                    r3_lo = _mm_add_pd(r3_lo, _mm_mul_pd(c3, x_lo));
                    r3_hi = _mm_add_pd(r3_hi, _mm_mul_pd(c3, x_hi));
                }
                double a0[4], a1[4], a2[4], a3[4];
                _mm_storeu_pd(&a0[0], r0_lo); _mm_storeu_pd(&a0[2], r0_hi);
                _mm_storeu_pd(&a1[0], r1_lo); _mm_storeu_pd(&a1[2], r1_hi);
                _mm_storeu_pd(&a2[0], r2_lo); _mm_storeu_pd(&a2[2], r2_hi);
                _mm_storeu_pd(&a3[0], r3_lo); _mm_storeu_pd(&a3[2], r3_hi);
                rho_scaled += (a0[0] * a0[0] + a1[0] * a1[0]) + (a2[0] * a2[0] + a3[0] * a3[0]);
                g0 += 2.0 * ((a0[0] * a0[1] + a1[0] * a1[1]) + (a2[0] * a2[1] + a3[0] * a3[1]));
                g1 += 2.0 * ((a0[0] * a0[2] + a1[0] * a1[2]) + (a2[0] * a2[2] + a3[0] * a3[2]));
                g2 += 2.0 * ((a0[0] * a0[3] + a1[0] * a1[3]) + (a2[0] * a2[3] + a3[0] * a3[3]));
#else
                double a00 = 0.0, a01 = 0.0, a02 = 0.0, a03 = 0.0;
                double a10 = 0.0, a11 = 0.0, a12 = 0.0, a13 = 0.0;
                double a20 = 0.0, a21 = 0.0, a22 = 0.0, a23 = 0.0;
                double a30 = 0.0, a31 = 0.0, a32 = 0.0, a33 = 0.0;
                for (int32_t k = 0; k < n_act; ++k) {
                    const double x0 = xv[k][0], x1 = xv[k][1], x2 = xv[k][2], x3 = xv[k][3];
                    const double * restrict vp = tile + 4u * (size_t)v_off[k];
                    const double c0 = vp[0], c1 = vp[1], c2 = vp[2], c3 = vp[3];
                    a00 += c0 * x0; a01 += c0 * x1; a02 += c0 * x2; a03 += c0 * x3;
                    a10 += c1 * x0; a11 += c1 * x1; a12 += c1 * x2; a13 += c1 * x3;
                    a20 += c2 * x0; a21 += c2 * x1; a22 += c2 * x2; a23 += c2 * x3;
                    a30 += c3 * x0; a31 += c3 * x1; a32 += c3 * x2; a33 += c3 * x3;
                }
                rho_scaled += (a00 * a00 + a10 * a10) + (a20 * a20 + a30 * a30);
                g0 += 2.0 * ((a00 * a01 + a10 * a11) + (a20 * a21 + a30 * a31));
                g1 += 2.0 * ((a00 * a02 + a10 * a12) + (a20 * a22 + a30 * a32));
                g2 += 2.0 * ((a00 * a03 + a10 * a13) + (a20 * a23 + a30 * a33));
#endif
            }
        }
    }
    *shift_out = shift;
    *rho_out = rho_scaled;
    grad_out[0] = g0;
    grad_out[1] = g1;
    grad_out[2] = g2;
    return AIM_OK;
}

static int32_t aim_wfx_4c_eval_shifted_j0_grp_jet0(
    const aim_wfx_4c_density *density, const double xyz[3],
    double *shift_out, double *rho_out)
{
    const int32_t n_ctr = density->j0_n_ctr;
    const int32_t n_eg = density->j0_n_eg;
    const int32_t n_rprof = density->j0_n_rprof;
    const double * restrict ctr_xyz = density->j0_ctr_xyz;
    const uint8_t * restrict eg_cid = density->j0_eg_cid;
    const double * restrict eg_alpha = density->j0_eg_alpha;
    const uint8_t * restrict ctr_lmax = density->j0_ctr_lmax;
    double ctr_r2[256];
    for (int32_t c = 0; c < n_ctr; ++c) {
        const double dx = xyz[0] - ctr_xyz[3u * (size_t)c];
        const double dy = xyz[1] - ctr_xyz[3u * (size_t)c + 1u];
        const double dz = xyz[2] - ctr_xyz[3u * (size_t)c + 2u];
        const double r2 = dx * dx + dy * dy + dz * dz;
        if (!(r2 < 1e10) || !isfinite(r2)) return 1;
        ctr_r2[c] = r2;
    }
    double eg_e[256], eg_env[256];
    double shift = INFINITY;
    int32_t min_g = 0;
    for (int32_t g = 0; g < n_eg; ++g) {
        const double e = eg_alpha[g] * ctr_r2[eg_cid[g]];
        if (!isfinite(e)) return 1;
        eg_e[g] = e;
        if (e < shift) { shift = e; min_g = g; }
    }
    if (!isfinite(shift)) return AIM_ERR_RANGE;
    for (int32_t g = 0; g < n_eg; ++g) {
        const double ex = eg_e[g] - shift;
        if (!isfinite(ex)) return 1;
        eg_env[g] = (g == min_g) ? 1.0 : ((ex >= 746.0) ? 0.0 : exp(-ex));
    }
    const int32_t * restrict rad_off = density->j0_rad_off;
    const uint16_t * restrict rad_eg = density->j0_rad_eg;
    const double * restrict rad_w0 = density->j0_rad_w0;
    double rad_f0[256];
    for (int32_t rad = 0; rad < n_rprof; ++rad) {
        double f0 = 0.0;
        for (int32_t m = rad_off[rad]; m < rad_off[rad + 1]; ++m)
            f0 += rad_w0[m] * eg_env[rad_eg[m]];
        rad_f0[rad] = f0;
    }
    double xv0[384];
    int32_t v_off[384];
    double rho_scaled = 0.0;
    double px[AIM_MAX_PRIM_L + 1], py[AIM_MAX_PRIM_L + 1], pz[AIM_MAX_PRIM_L + 1];
    for (int comp = 0; comp < 2; ++comp) {
        const int32_t n_grp = comp == 0 ? density->j0_ngl : density->j0_ngs;
        const int32_t grstride = comp == 0 ? density->j0_grstride_l : density->j0_grstride_s;
        if (grstride <= 0 || n_grp <= 0) continue;
        const uint8_t * restrict g_cid = comp == 0 ? density->j0_gl_cid : density->j0_gs_cid;
        const uint16_t * restrict g_rad = comp == 0 ? density->j0_gl_rad : density->j0_gs_rad;
        const uint8_t * restrict g_lxyz = comp == 0 ? density->j0_gl_lxyz : density->j0_gs_lxyz;
        const double * restrict vec_T = comp == 0 ? density->j0_gvec_l_T : density->j0_gvec_s_T;
        int32_t last_cid = -1;
        double dx = 0.0, dy = 0.0, dz = 0.0;
        px[0] = py[0] = pz[0] = 1.0;
        int32_t n_act = 0;
        for (int32_t s = 0; s < n_grp; ++s) {
            const double f0 = rad_f0[g_rad[s]];
            if (f0 == 0.0) continue;
            const int32_t cid = (int32_t)g_cid[s];
            if (cid != last_cid) {
                dx = xyz[0] - ctr_xyz[3u * (size_t)cid];
                dy = xyz[1] - ctr_xyz[3u * (size_t)cid + 1u];
                dz = xyz[2] - ctr_xyz[3u * (size_t)cid + 2u];
                const int32_t lmax = (int32_t)ctr_lmax[cid];
                for (int32_t m = 0; m < lmax; ++m) {
                    px[m + 1] = px[m] * dx;
                    py[m + 1] = py[m] * dy;
                    pz[m + 1] = pz[m] * dz;
                }
                last_cid = cid;
            }
            const uint8_t *lxyz = g_lxyz + 3u * (size_t)s;
            const int32_t lx = (int32_t)lxyz[0];
            const int32_t ly = (int32_t)lxyz[1];
            const int32_t lz = (int32_t)lxyz[2];
            xv0[n_act] = (px[lx] * py[ly] * pz[lz]) * f0;
            v_off[n_act] = s;
            ++n_act;
        }
        if (n_act <= 0) continue;
        if (n_act == n_grp) {
            for (int32_t rb = 0; rb < grstride; rb += 4) {
                const double * restrict vp = vec_T + (size_t)rb * (size_t)n_grp;
#if defined(AIM_HAVE_X86_SSE2)
                __m128d r01 = _mm_setzero_pd(), r23 = _mm_setzero_pd();
                for (int32_t k = 0; k < n_grp; ++k, vp += 4) {
                    const __m128d x0 = _mm_set1_pd(xv0[k]);
                    r01 = _mm_add_pd(r01, _mm_mul_pd(x0, _mm_loadu_pd(vp)));
                    r23 = _mm_add_pd(r23, _mm_mul_pd(x0, _mm_loadu_pd(vp + 2)));
                }
                double a[4];
                _mm_storeu_pd(&a[0], r01);
                _mm_storeu_pd(&a[2], r23);
                rho_scaled += (a[0] * a[0] + a[1] * a[1]) + (a[2] * a[2] + a[3] * a[3]);
#else
                double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
                for (int32_t k = 0; k < n_grp; ++k, vp += 4) {
                    const double x0 = xv0[k];
                    a0 += vp[0] * x0; a1 += vp[1] * x0; a2 += vp[2] * x0; a3 += vp[3] * x0;
                }
                rho_scaled += (a0 * a0 + a1 * a1) + (a2 * a2 + a3 * a3);
#endif
            }
        } else {
            for (int32_t rb = 0; rb < grstride; rb += 4) {
                const double * restrict tile = vec_T + (size_t)rb * (size_t)n_grp;
#if defined(AIM_HAVE_X86_SSE2)
                __m128d r01 = _mm_setzero_pd(), r23 = _mm_setzero_pd();
                for (int32_t k = 0; k < n_act; ++k) {
                    const __m128d x0 = _mm_set1_pd(xv0[k]);
                    const double * restrict vp = tile + 4u * (size_t)v_off[k];
                    r01 = _mm_add_pd(r01, _mm_mul_pd(x0, _mm_loadu_pd(vp)));
                    r23 = _mm_add_pd(r23, _mm_mul_pd(x0, _mm_loadu_pd(vp + 2)));
                }
                double a[4];
                _mm_storeu_pd(&a[0], r01);
                _mm_storeu_pd(&a[2], r23);
                rho_scaled += (a[0] * a[0] + a[1] * a[1]) + (a[2] * a[2] + a[3] * a[3]);
#else
                double a0 = 0.0, a1 = 0.0, a2 = 0.0, a3 = 0.0;
                for (int32_t k = 0; k < n_act; ++k) {
                    const double x0 = xv0[k];
                    const double * restrict vp = tile + 4u * (size_t)v_off[k];
                    a0 += vp[0] * x0; a1 += vp[1] * x0; a2 += vp[2] * x0; a3 += vp[3] * x0;
                }
                rho_scaled += (a0 * a0 + a1 * a1) + (a2 * a2 + a3 * a3);
#endif
            }
        }
    }
    *shift_out = shift;
    *rho_out = rho_scaled;
    return AIM_OK;
}

static int32_t aim_wfx_4c_eval_shifted_j0_jet1(
    const aim_wfx_4c_density *density, const double xyz[3],
    double *shift_out, double *rho_out, double grad_out[3])
{
    if (!density || !density->j0_ready) return 1;
    if (density->j0_grp_ready)
        return aim_wfx_4c_eval_shifted_j0_grp_jet1(density, xyz, shift_out, rho_out, grad_out);
    const int32_t nl = density->j0_nl;
    const int32_t ns = density->j0_ns;
    const int32_t n_eg = density->j0_n_eg;
    const double * restrict eg_meta = density->j0_eg_meta;

    double eg_dx[256], eg_dy[256], eg_dz[256], eg_e[256], eg_env[256];
    double shift = INFINITY;
    int32_t min_g = 0;
    int have_prev = 0;
    double prev_cx = 0.0, prev_cy = 0.0, prev_cz = 0.0;
    double prev_dx = 0.0, prev_dy = 0.0, prev_dz = 0.0, prev_r2 = 0.0;
    for (int32_t g = 0; g < n_eg; ++g) {
        const double *gm = eg_meta + 4u * (size_t)g;
        const double alpha = gm[3];
        if (!(alpha > 0.0) || !isfinite(alpha)) return AIM_ERR_RANGE;
        double dx, dy, dz, r2;
        if (have_prev && gm[0] == prev_cx && gm[1] == prev_cy && gm[2] == prev_cz) {
            dx = prev_dx; dy = prev_dy; dz = prev_dz; r2 = prev_r2;
        } else {
            dx = xyz[0] - gm[0];
            dy = xyz[1] - gm[1];
            dz = xyz[2] - gm[2];
            r2 = dx * dx + dy * dy + dz * dz;
            prev_cx = gm[0]; prev_cy = gm[1]; prev_cz = gm[2];
            prev_dx = dx; prev_dy = dy; prev_dz = dz; prev_r2 = r2;
            have_prev = 1;
        }
        const double e = alpha * r2;
        if (!(r2 < 1e10 && alpha < 1e10) || !isfinite(e)) return 1;
        eg_dx[g] = dx; eg_dy[g] = dy; eg_dz[g] = dz; eg_e[g] = e;
        if (e < shift) { shift = e; min_g = g; }
    }
    if (!isfinite(shift)) return AIM_ERR_RANGE;
    for (int32_t g = 0; g < n_eg; ++g) {
        const double ex = eg_e[g] - shift;
        if (!isfinite(ex)) return 1;
        eg_env[g] = (g == min_g) ? 1.0 : ((ex >= 746.0) ? 0.0 : exp(-ex));
    }

    const int32_t rstride_l = density->j0_rstride_l;
    const int32_t rstride_s = density->j0_rstride_s;
    const double * restrict vec_l_T = density->j0_vec_l_T;
    const double * restrict vec_s_T = density->j0_vec_s_T;
    double tx[AIM_MAX_PRIM_L + 1][3], ty[AIM_MAX_PRIM_L + 1][3], tz[AIM_MAX_PRIM_L + 1][3];
    _Alignas(32) double xv[384][4];
    int32_t v_off[384];
    double rho_scaled = 0.0, g0 = 0.0, g1 = 0.0, g2 = 0.0;

    for (int comp = 0; comp < 2; ++comp) {
        const int32_t n_prim = comp == 0 ? nl : ns;
        const int32_t rstride = comp == 0 ? rstride_l : rstride_s;
        if (rstride <= 0 || n_prim <= 0) continue;
        const int32_t n_runs = comp == 0 ? density->j0_n_l_runs : density->j0_n_s_runs;
        const int32_t * restrict runs = comp == 0 ? density->j0_l_runs : density->j0_s_runs;
        const uint8_t * restrict lxyz_arr = comp == 0 ? density->j0_l_lxyz : density->j0_s_lxyz;
        const double * restrict vec_T = comp == 0 ? vec_l_T : vec_s_T;
        int32_t n_act = 0;
        for (int32_t ri = 0; ri < n_runs; ++ri) {
            const int32_t eg = runs[4 * ri];
            const double e_env = eg_env[eg];
            if (e_env == 0.0) continue;
            const int32_t lmax = runs[4 * ri + 1];
            const int32_t sb = runs[4 * ri + 2];
            const int32_t se = runs[4 * ri + 3];
            const double alpha = eg_meta[4u * (size_t)eg + 3u];
            const double a2 = 2.0 * alpha;
            const double dx = eg_dx[eg], dy = eg_dy[eg], dz = eg_dz[eg];
            if (lmax == 0) {
                const double v1 = (-a2 * dx) * e_env;
                const double v2 = (-a2 * dy) * e_env;
                const double v3 = (-a2 * dz) * e_env;
                for (int32_t s = sb; s < se; ++s) {
                    xv[n_act][0] = e_env;
                    xv[n_act][1] = v1;
                    xv[n_act][2] = v2;
                    xv[n_act][3] = v3;
                    v_off[n_act] = s;
                    ++n_act;
                }
            } else if (lmax == 1) {
                const double tx0[2] = {1.0, dx}, tx1[2] = {-a2 * dx, 1.0 - a2 * dx * dx};
                const double ty0[2] = {1.0, dy}, ty1[2] = {-a2 * dy, 1.0 - a2 * dy * dy};
                const double tz0[2] = {1.0, dz}, tz1[2] = {-a2 * dz, 1.0 - a2 * dz * dz};
                for (int32_t s = sb; s < se; ++s) {
                    const uint8_t *lxyz = lxyz_arr + 3u * (size_t)s;
                    const double px0 = tx0[lxyz[0]], py0 = ty0[lxyz[1]], pz0 = tz0[lxyz[2]];
                    const double pyz0 = (py0 * pz0) * e_env;
                    xv[n_act][0] = px0 * pyz0;
                    xv[n_act][1] = tx1[lxyz[0]] * pyz0;
                    xv[n_act][2] = (px0 * ty1[lxyz[1]] * pz0) * e_env;
                    xv[n_act][3] = (px0 * py0 * tz1[lxyz[2]]) * e_env;
                    v_off[n_act] = s;
                    ++n_act;
                }
            } else if (lmax == 2) {
                const double dx2 = dx * dx, dy2 = dy * dy, dz2 = dz * dz;
                const double tx0[3] = {1.0, dx, dx2};
                const double tx1[3] = {-a2 * dx, 1.0 - a2 * dx2, 2.0 * dx - a2 * dx * dx2};
                const double ty0[3] = {1.0, dy, dy2};
                const double ty1[3] = {-a2 * dy, 1.0 - a2 * dy2, 2.0 * dy - a2 * dy * dy2};
                const double tz0[3] = {1.0, dz, dz2};
                const double tz1[3] = {-a2 * dz, 1.0 - a2 * dz2, 2.0 * dz - a2 * dz * dz2};
                for (int32_t s = sb; s < se; ++s) {
                    const uint8_t *lxyz = lxyz_arr + 3u * (size_t)s;
                    const double px0 = tx0[lxyz[0]], py0 = ty0[lxyz[1]], pz0 = tz0[lxyz[2]];
                    const double pyz0 = (py0 * pz0) * e_env;
                    xv[n_act][0] = px0 * pyz0;
                    xv[n_act][1] = tx1[lxyz[0]] * pyz0;
                    xv[n_act][2] = (px0 * ty1[lxyz[1]] * pz0) * e_env;
                    xv[n_act][3] = (px0 * py0 * tz1[lxyz[2]]) * e_env;
                    v_off[n_act] = s;
                    ++n_act;
                }
            } else {
                aim_wfx_4c_fill_poly1d_upto(dx, alpha, 1, lmax, tx);
                aim_wfx_4c_fill_poly1d_upto(dy, alpha, 1, lmax, ty);
                aim_wfx_4c_fill_poly1d_upto(dz, alpha, 1, lmax, tz);
                for (int32_t s = sb; s < se; ++s) {
                    const uint8_t *lxyz = lxyz_arr + 3u * (size_t)s;
                    const double *px = tx[lxyz[0]], *py = ty[lxyz[1]], *pz = tz[lxyz[2]];
                    const double pyz0 = (py[0] * pz[0]) * e_env;
                    xv[n_act][0] = px[0] * pyz0;
                    xv[n_act][1] = px[1] * pyz0;
                    xv[n_act][2] = (px[0] * py[1] * pz[0]) * e_env;
                    xv[n_act][3] = (px[0] * py[0] * pz[1]) * e_env;
                    v_off[n_act] = s;
                    ++n_act;
                }
            }
        }
        if (n_act <= 0) continue;
        if (n_act == n_prim && v_off[0] == 0) {
            for (int32_t rb = 0; rb < rstride; rb += 2) {
                double a00 = 0.0, a01 = 0.0, a02 = 0.0, a03 = 0.0;
                double a10 = 0.0, a11 = 0.0, a12 = 0.0, a13 = 0.0;
                const double * restrict vp = vec_T + (size_t)rb;
                for (int32_t k = 0; k < n_prim; ++k, vp += rstride) {
                    const double x0 = xv[k][0], x1 = xv[k][1], x2 = xv[k][2], x3 = xv[k][3];
                    const double c0 = vp[0], c1 = vp[1];
                    a00 += c0 * x0; a01 += c0 * x1; a02 += c0 * x2; a03 += c0 * x3;
                    a10 += c1 * x0; a11 += c1 * x1; a12 += c1 * x2; a13 += c1 * x3;
                }
                rho_scaled += a00 * a00 + a10 * a10;
                g0 += 2.0 * (a00 * a01 + a10 * a11);
                g1 += 2.0 * (a00 * a02 + a10 * a12);
                g2 += 2.0 * (a00 * a03 + a10 * a13);
            }
        } else {
            for (int32_t rb = 0; rb < rstride; rb += 2) {
                double a00 = 0.0, a01 = 0.0, a02 = 0.0, a03 = 0.0;
                double a10 = 0.0, a11 = 0.0, a12 = 0.0, a13 = 0.0;
                for (int32_t k = 0; k < n_act; ++k) {
                    const double x0 = xv[k][0], x1 = xv[k][1], x2 = xv[k][2], x3 = xv[k][3];
                    const double * restrict vp = vec_T + (size_t)v_off[k] * (size_t)rstride + (size_t)rb;
                    const double c0 = vp[0], c1 = vp[1];
                    a00 += c0 * x0; a01 += c0 * x1; a02 += c0 * x2; a03 += c0 * x3;
                    a10 += c1 * x0; a11 += c1 * x1; a12 += c1 * x2; a13 += c1 * x3;
                }
                rho_scaled += a00 * a00 + a10 * a10;
                g0 += 2.0 * (a00 * a01 + a10 * a11);
                g1 += 2.0 * (a00 * a02 + a10 * a12);
                g2 += 2.0 * (a00 * a03 + a10 * a13);
            }
        }
    }
    *shift_out = shift;
    *rho_out = rho_scaled;
    grad_out[0] = g0;
    grad_out[1] = g1;
    grad_out[2] = g2;
    return AIM_OK;
}

static int32_t aim_wfx_4c_eval_shifted_j0_jet(
    const aim_wfx_4c_density *density, const double xyz[3], int32_t deriv_order,
    double *shift_out, double *rho_out, double grad_out[3], double hess_out[9])
{
    if (!density || !density->j0_ready || !density->j0_slot_mu || !density->j0_sh_lmax ||
        !density->j0_sh_eg || !density->j0_sh_comp || !density->j0_sh_slot_range ||
        !density->j0_eg_meta || !density->j0_vec_l_T || !density->j0_vec_s_T ||
        density->j0_n_eg <= 0 || density->j0_n_eg > 256 ||
        !density->terms || !density->shell_off || !density->shell_active ||
        !density->prim_comp_base || density->n_shells <= 0 || density->n_shells > 256 ||
        density->n_prims <= 0 || density->n_prims > 512 ||
        density->j0_nl < 0 || density->j0_nl > 256 ||
        density->j0_ns < 0 || density->j0_ns > 384 ||
        (density->j0_nl > 0 && (!density->j0_l_runs || !density->j0_l_lxyz)) ||
        (density->j0_ns > 0 && (!density->j0_s_runs || !density->j0_s_lxyz)) ||
        density->j0_n_l_runs < 0 || density->j0_n_l_runs > density->j0_nl ||
        density->j0_n_s_runs < 0 || density->j0_n_s_runs > density->j0_ns ||
        density->j0_rank_l < 0 || density->j0_rank_l > density->j0_rstride_l ||
        density->j0_rank_s < 0 || density->j0_rank_s > density->j0_rstride_s ||
        density->j0_rstride_l < 0 || density->j0_rstride_l > 256 ||
        density->j0_rstride_s < 0 || density->j0_rstride_s > 384 ||
        density->j0_stride_l < 0 || density->j0_stride_l > 256 ||
        density->j0_stride_s < 0 || density->j0_stride_s > 384) return 1;
    if (deriv_order == 1)
        return aim_wfx_4c_eval_shifted_j0_jet1(density, xyz, shift_out, rho_out, grad_out);
    if (deriv_order == 0 && density->j0_grp_ready)
        return aim_wfx_4c_eval_shifted_j0_grp_jet0(density, xyz, shift_out, rho_out);
    const int32_t n_shells = density->n_shells;
    const int32_t nl = density->j0_nl;
    const int32_t ns = density->j0_ns;
    const int32_t stride_l = density->j0_stride_l;
    const int32_t stride_s = density->j0_stride_s;
    const int32_t n_eg = density->j0_n_eg;
    const int32_t * restrict slot_mu = density->j0_slot_mu;
    const uint8_t * restrict comp_base = density->prim_comp_base;
    const uint16_t * restrict sh_eg = density->j0_sh_eg;
    const double * restrict eg_meta = density->j0_eg_meta;

    double eg_dx[256], eg_dy[256], eg_dz[256], eg_e[256], eg_env[256];
    double shift = INFINITY;
    int32_t min_g = 0;
    for (int32_t g = 0; g < n_eg; ++g) {
        const double *gm = eg_meta + 4u * (size_t)g;
        const double alpha = gm[3];
        if (!(alpha > 0.0) || !isfinite(alpha)) return AIM_ERR_RANGE;
        const double dx = xyz[0] - gm[0];
        const double dy = xyz[1] - gm[1];
        const double dz = xyz[2] - gm[2];
        const double r2 = dx * dx + dy * dy + dz * dz;
        const double e = alpha * r2;
        if (!(r2 < 1e10 && alpha < 1e10) || !isfinite(e)) return 1;
        eg_dx[g] = dx; eg_dy[g] = dy; eg_dz[g] = dz; eg_e[g] = e;
        if (e < shift) { shift = e; min_g = g; }
    }
    if (!isfinite(shift)) return AIM_ERR_RANGE;
    for (int32_t g = 0; g < n_eg; ++g) {
        const double ex = eg_e[g] - shift;
        if (!isfinite(ex)) return 1;
        eg_env[g] = (g == min_g) ? 1.0 : ((ex >= 746.0) ? 0.0 : exp(-ex));
    }

    double tx[AIM_MAX_PRIM_L + 1][3], ty[AIM_MAX_PRIM_L + 1][3], tz[AIM_MAX_PRIM_L + 1][3];

    if (deriv_order == 2) {
        static const int32_t second_comp[3][3] = {{4, 5, 6}, {5, 7, 8}, {6, 8, 9}};
        _Alignas(32) double jet_l2[10][256];
        _Alignas(32) double jet_s2[10][384];
        for (int q = 0; q < 10; ++q) {
            for (int32_t j = nl; j < stride_l; ++j) jet_l2[q][j] = 0.0;
            for (int32_t j = ns; j < stride_s; ++j) jet_s2[q][j] = 0.0;
        }
        for (int32_t sh = 0; sh < n_shells; ++sh) {
            const size_t sb = density->shell_off[sh];
            const size_t se = density->shell_off[sh + 1u];
            if (!density->shell_active[sh]) {
                for (size_t mu = sb; mu < se; ++mu) {
                    const int32_t slot = slot_mu[mu];
                    if (comp_base[mu] == 0u) {
                        for (int q = 0; q < 10; ++q) jet_l2[q][slot] = 0.0;
                    } else {
                        for (int q = 0; q < 10; ++q) jet_s2[q][slot] = 0.0;
                    }
                }
                continue;
            }
            const uint16_t eg = sh_eg[sh];
            const double e_env = eg_env[eg];
            if (e_env == 0.0) {
                for (size_t mu = sb; mu < se; ++mu) {
                    const int32_t slot = slot_mu[mu];
                    if (comp_base[mu] == 0u) {
                        for (int q = 0; q < 10; ++q) jet_l2[q][slot] = 0.0;
                    } else {
                        for (int q = 0; q < 10; ++q) jet_s2[q][slot] = 0.0;
                    }
                }
                continue;
            }
            const int32_t sh_lmax = (int32_t)density->j0_sh_lmax[sh];
            const double last_a = eg_meta[4u * (size_t)eg + 3u];
            aim_wfx_4c_fill_poly1d_upto(eg_dx[eg], last_a, 2, sh_lmax, tx);
            aim_wfx_4c_fill_poly1d_upto(eg_dy[eg], last_a, 2, sh_lmax, ty);
            aim_wfx_4c_fill_poly1d_upto(eg_dz[eg], last_a, 2, sh_lmax, tz);
            for (size_t mu = sb; mu < se; ++mu) {
                const aim_prim_term *term = &density->terms[mu];
                const double *px = tx[term->exp_xyz[0]];
                const double *py = ty[term->exp_xyz[1]];
                const double *pz = tz[term->exp_xyz[2]];
                const double v[10] = {
                    (px[0] * py[0] * pz[0]) * e_env,
                    (px[1] * py[0] * pz[0]) * e_env,
                    (px[0] * py[1] * pz[0]) * e_env,
                    (px[0] * py[0] * pz[1]) * e_env,
                    (px[2] * py[0] * pz[0]) * e_env,
                    (px[1] * py[1] * pz[0]) * e_env,
                    (px[1] * py[0] * pz[1]) * e_env,
                    (px[0] * py[2] * pz[0]) * e_env,
                    (px[0] * py[1] * pz[1]) * e_env,
                    (px[0] * py[0] * pz[2]) * e_env
                };
                const int32_t slot = slot_mu[mu];
                if (comp_base[mu] == 0u) {
                    for (int q = 0; q < 10; ++q) jet_l2[q][slot] = v[q];
                } else {
                    for (int q = 0; q < 10; ++q) jet_s2[q][slot] = v[q];
                }
            }
        }
        double rho_scaled = 0.0, grad_scaled[3] = {0.0, 0.0, 0.0}, hess_scaled[9] = {0.0};
        for (int32_t r = 0; r < density->j0_rank_l; ++r) {
            const double * restrict vr = density->j0_vec_l + (size_t)r * (size_t)stride_l;
            double p[10] = {0.0};
            for (int q = 0; q < 10; ++q) {
                const double * restrict jq = jet_l2[q];
                double acc = 0.0;
                for (int32_t j = 0; j < stride_l; ++j) acc += vr[j] * jq[j];
                p[q] = acc;
            }
            rho_scaled += p[0] * p[0];
            for (int axis = 0; axis < 3; ++axis) grad_scaled[axis] += 2.0 * p[axis + 1] * p[0];
            for (int i = 0; i < 3; ++i) {
                for (int j = i; j < 3; ++j) {
                    const double h = 2.0 * (p[second_comp[i][j]] * p[0] + p[i + 1] * p[j + 1]);
                    hess_scaled[3 * i + j] += h;
                    if (i != j) hess_scaled[3 * j + i] += h;
                }
            }
        }
        for (int32_t r = 0; r < density->j0_rank_s; ++r) {
            const double * restrict vr = density->j0_vec_s + (size_t)r * (size_t)stride_s;
            double p[10] = {0.0};
            for (int q = 0; q < 10; ++q) {
                const double * restrict jq = jet_s2[q];
                double acc = 0.0;
                for (int32_t j = 0; j < stride_s; ++j) acc += vr[j] * jq[j];
                p[q] = acc;
            }
            rho_scaled += p[0] * p[0];
            for (int axis = 0; axis < 3; ++axis) grad_scaled[axis] += 2.0 * p[axis + 1] * p[0];
            for (int i = 0; i < 3; ++i) {
                for (int j = i; j < 3; ++j) {
                    const double h = 2.0 * (p[second_comp[i][j]] * p[0] + p[i + 1] * p[j + 1]);
                    hess_scaled[3 * i + j] += h;
                    if (i != j) hess_scaled[3 * j + i] += h;
                }
            }
        }
        *shift_out = shift;
        *rho_out = rho_scaled;
        memcpy(grad_out, grad_scaled, sizeof(grad_scaled));
        memcpy(hess_out, hess_scaled, sizeof(hess_scaled));
        return AIM_OK;
    }

    _Alignas(32) double jet_l0[256];
    _Alignas(32) double jet_s0[384];
    for (int32_t j = nl; j < stride_l; ++j) jet_l0[j] = 0.0;
    for (int32_t j = ns; j < stride_s; ++j) jet_s0[j] = 0.0;
    for (int32_t sh = 0; sh < n_shells; ++sh) {
        const size_t sb = density->shell_off[sh];
        const size_t se = density->shell_off[sh + 1u];
        if (!density->shell_active[sh]) {
            for (size_t mu = sb; mu < se; ++mu) {
                if (comp_base[mu] == 0u) jet_l0[slot_mu[mu]] = 0.0;
                else jet_s0[slot_mu[mu]] = 0.0;
            }
            continue;
        }
        const uint16_t eg = sh_eg[sh];
        const double e_env = eg_env[eg];
        if (e_env == 0.0) {
            for (size_t mu = sb; mu < se; ++mu) {
                if (comp_base[mu] == 0u) jet_l0[slot_mu[mu]] = 0.0;
                else jet_s0[slot_mu[mu]] = 0.0;
            }
            continue;
        }
        const int32_t sh_lmax = (int32_t)density->j0_sh_lmax[sh];
        const double last_a = eg_meta[4u * (size_t)eg + 3u];
        aim_wfx_4c_fill_poly1d_upto(eg_dx[eg], last_a, 0, sh_lmax, tx);
        aim_wfx_4c_fill_poly1d_upto(eg_dy[eg], last_a, 0, sh_lmax, ty);
        aim_wfx_4c_fill_poly1d_upto(eg_dz[eg], last_a, 0, sh_lmax, tz);
        for (size_t mu = sb; mu < se; ++mu) {
            const aim_prim_term *term = &density->terms[mu];
            const double val = (tx[term->exp_xyz[0]][0] * ty[term->exp_xyz[1]][0] *
                                tz[term->exp_xyz[2]][0]) * e_env;
            if (comp_base[mu] == 0u) jet_l0[slot_mu[mu]] = val;
            else jet_s0[slot_mu[mu]] = val;
        }
    }
    double rho_scaled = 0.0;
    for (int32_t r = 0; r < density->j0_rank_l; ++r) {
        const double * restrict vr = density->j0_vec_l + (size_t)r * (size_t)stride_l;
        double p0 = 0.0;
        for (int32_t j = 0; j < stride_l; ++j) p0 += vr[j] * jet_l0[j];
        rho_scaled += p0 * p0;
    }
    for (int32_t r = 0; r < density->j0_rank_s; ++r) {
        const double * restrict vr = density->j0_vec_s + (size_t)r * (size_t)stride_s;
        double p0 = 0.0;
        for (int32_t j = 0; j < stride_s; ++j) p0 += vr[j] * jet_s0[j];
        rho_scaled += p0 * p0;
    }
    *shift_out = shift;
    *rho_out = rho_scaled;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfx_4c_log_density_jet(
    const aim_wfx_4c_density *density, const double xyz_bohr[3], int32_t deriv_order, double *scratch,
    double *ln_rho_out, double grad_ln_rho_out[3], double hess_ln_rho_out[9])
{
    if (!density || !xyz_bohr || !scratch || !ln_rho_out || deriv_order < 0 || deriv_order > 2 ||
        (deriv_order >= 1 && !grad_ln_rho_out) || (deriv_order >= 2 && !hess_ln_rho_out)) return AIM_ERR_ARG;
    if (!aim_coords_ok(xyz_bohr, 3) || density->n_active_spinors <= 0 || density->n_nz == 0) return AIM_ERR_RANGE;

    const int32_t n_act = density->n_active_spinors;
    const int32_t n_jets = deriv_order == 0 ? 1 : (deriv_order == 1 ? 4 : 10);
    const size_t spinor_stride = (size_t)n_act * 4u * (size_t)n_jets;
    double *psi_re = scratch;
    double *psi_im = scratch + spinor_stride;

    double rho_scaled = 0.0;
    double grad_scaled[3] = {0.0, 0.0, 0.0};
    double hess_scaled[9] = {0.0};
    double log_scale = 0.0;

    double shift = 0.0;
    int32_t status = 1;
    if (density->j0_ready) {
        status = (deriv_order == 1)
            ? aim_wfx_4c_eval_shifted_j0_jet1(density, xyz_bohr, &shift, &rho_scaled, grad_scaled)
            : aim_wfx_4c_eval_shifted_j0_jet(density, xyz_bohr, deriv_order, &shift, &rho_scaled, grad_scaled, hess_scaled);
        if (status < 0) return status;
        if (status == AIM_OK) {
            if (isfinite(rho_scaled) && rho_scaled > 1e-200 && rho_scaled < 1e200 &&
                (deriv_order < 1 || aim_all_finite(grad_scaled, 3)) &&
                (deriv_order < 2 || aim_all_finite(hess_scaled, 9))) {
                log_scale = -shift;
            } else {
                status = 1;
            }
        }
    }
    if (status != AIM_OK) {
        status = aim_wfx_4c_accum_shifted_jets(
            density, xyz_bohr, deriv_order, &shift, psi_re, psi_im);
        if (status < 0) return status;
        if (status == AIM_OK) {
            status = aim_wfx_4c_contract_log_jets(
                density, deriv_order, n_jets, psi_re, psi_im, &rho_scaled, grad_scaled, hess_scaled);
            if (status != AIM_OK) return status;
            if (isfinite(rho_scaled) && rho_scaled > 1e-200 && rho_scaled < 1e200 &&
                (deriv_order < 1 || aim_all_finite(grad_scaled, 3)) &&
                (deriv_order < 2 || aim_all_finite(hess_scaled, 9))) {
                log_scale = -shift;
            } else {
                status = 1;
            }
        }
    }
    if (status != AIM_OK) {
        status = aim_wfx_4c_log_jet_scale(density, xyz_bohr, deriv_order, &log_scale);
        if (status != AIM_OK) return status;
        status = aim_wfx_4c_accum_log_scaled_jets(
            density, xyz_bohr, deriv_order, log_scale, psi_re, psi_im);
        if (status != AIM_OK) return status;
        status = aim_wfx_4c_contract_log_jets(
            density, deriv_order, n_jets, psi_re, psi_im, &rho_scaled, grad_scaled, hess_scaled);
        if (status != AIM_OK) return status;
    }

    if (!isfinite(rho_scaled) || !(rho_scaled > 0.0) ||
        (deriv_order >= 1 && !aim_all_finite(grad_scaled, 3)) ||
        (deriv_order >= 2 && !aim_all_finite(hess_scaled, 9))) return AIM_ERR_RANGE;

    const double ln_rho = 2.0 * log_scale + log(rho_scaled);
    if (!isfinite(ln_rho)) return AIM_ERR_RANGE;
    double grad_ln_rho[3] = {0.0, 0.0, 0.0};
    double hess_ln_rho[9] = {0.0};
    if (deriv_order >= 1) {
        for (int32_t i = 0; i < 3; ++i) grad_ln_rho[i] = grad_scaled[i] / rho_scaled;
        if (!aim_all_finite(grad_ln_rho, 3)) return AIM_ERR_RANGE;
    }
    if (deriv_order >= 2) {
        for (int32_t i = 0; i < 3; ++i) {
            for (int32_t j = 0; j < 3; ++j) {
                hess_ln_rho[3 * i + j] = hess_scaled[3 * i + j] / rho_scaled -
                                         grad_ln_rho[i] * grad_ln_rho[j];
            }
        }
        if (!aim_all_finite(hess_ln_rho, 9)) return AIM_ERR_RANGE;
    }
    *ln_rho_out = ln_rho;
    if (deriv_order >= 1) memcpy(grad_ln_rho_out, grad_ln_rho, sizeof(grad_ln_rho));
    if (deriv_order >= 2) memcpy(hess_ln_rho_out, hess_ln_rho, sizeof(hess_ln_rho));
    return AIM_OK;
}

static int32_t aim_wfx_4c_density_source_eval(
    void *user, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    return aim_wfx_4c_density_eval_internal(
        (const aim_wfx_4c_density *)user, xyz, deriv_order, scratch, rho_out, grad_out, hess_out);
}

int32_t aim_wfx_4c_density_as_source(
    const aim_wfx_4c_density *density, aim_density_source *source_out)
{
    if (!density || !source_out) return AIM_ERR_ARG;
    size_t scratch = 0;
    if (!aim_wfx_4c_scratch_doubles(density, &scratch) || (uint64_t)scratch > (uint64_t)INT64_MAX) {
        return AIM_ERR_RANGE;
    }
    memset(source_out, 0, sizeof(*source_out));
    source_out->eval = aim_wfx_4c_density_source_eval;
    source_out->user = (void *)density;
    source_out->n_scratch = (aim_int)scratch;
    source_out->n_centers = density->real_n_atoms;
    source_out->center_xyz = density->real_atom_xyz;
    return AIM_OK;
}

static int32_t aim_wfx_4c_kinetic_from_scratch(
    const aim_wfx_4c_density *density, const double *scratch, int32_t n_jets, double *G_out, double *K_out)
{
    const int32_t n_act = density->n_active_spinors;
    const double *psi_re = scratch;
    const double *psi_im = psi_re + (size_t)n_act * 4u * (size_t)n_jets;
    const double c = (density->c_light > 0.0) ? density->c_light : AIM_C_AU;
    /* the kinetic operator c alpha.p + (beta - 1) m c^2 of a particle of mass m: only the second term carries the mass */
    const double m = (density->mass_me > 0.0) ? density->mass_me : 1.0;
    double t_dirac = 0.0;

    if (density->n_prim_s == 0) return AIM_ERR_UNSUPPORTED;

    for (size_t k = 0; k < density->n_nz; ++k) {
        int32_t p = density->nz_ai_p[k], q = density->nz_ai_q[k];
        double d_re = density->nz_re[k], d_im = density->nz_im[k];
        if (p == q && d_im == 0.0) {
            const size_t nj = (size_t)n_jets;
            const double *pr = psi_re + (size_t)p * 4u * nj;
            const double *pi = psi_im + (size_t)p * 4u * nj;
            const double *pr0 = pr,           *pi0 = pi;
            const double *pr1 = pr + nj,      *pi1 = pi + nj;
            const double *pr2 = pr + 2u * nj, *pi2 = pi + 2u * nj;
            const double *pr3 = pr + 3u * nj, *pi3 = pi + 3u * nj;
            t_dirac -= 2.0 * m * c * c * d_re *
                       (pr2[0] * pr2[0] + pi2[0] * pi2[0] + pr3[0] * pr3[0] + pi3[0] * pi3[0]);
            const double k0_re = pr3[1] + pi3[2] + pr2[3];
            const double k0_im = pi3[1] - pr3[2] + pi2[3];
            const double k1_re = pr2[1] - pi2[2] - pr3[3];
            const double k1_im = pi2[1] + pr2[2] - pi3[3];
            const double l0_re = pr1[1] + pi1[2] + pr0[3];
            const double l0_im = pi1[1] - pr1[2] + pi0[3];
            const double l1_re = pr0[1] - pi0[2] - pr1[3];
            const double l1_im = pi0[1] + pr0[2] - pi1[3];
            const double pk_im_sum = (pr0[0] * k0_im - pi0[0] * k0_re) +
                                     (pr1[0] * k1_im - pi1[0] * k1_re) +
                                     (pr2[0] * l0_im - pi2[0] * l0_re) +
                                     (pr3[0] * l1_im - pi3[0] * l1_re);
            t_dirac += c * d_re * pk_im_sum;
            continue;
        }

        /* -2 c^2 (psi_{p,S}^dagger psi_{q,S}) */
        for (int32_t sc = 2; sc < 4; ++sc) {
            size_t p0 = aim_wfx_4c_act_jet_index(p, sc, 0, n_jets);
            size_t q0 = aim_wfx_4c_act_jet_index(q, sc, 0, n_jets);
            t_dirac -= 2.0 * m * c * c * aim_wfx_4c_density_product(
                d_re, d_im, psi_re[p0], psi_im[p0], psi_re[q0], psi_im[q0]);
        }

        /* Re( -i c D_{pq} psi_p^dagger (alpha . grad psi_q) ) = c Im( D_{pq} psi_p^dagger (alpha . grad psi_q) ) */
        for (int32_t half = 0; half < 2; ++half) {
            int32_t bra_off = half * 2;
            int32_t ket_off = (1 - half) * 2;
            for (int32_t a = 0; a < 2; ++a) {
                size_t pa = aim_wfx_4c_act_jet_index(p, bra_off + a, 0, n_jets);
                double p_re = psi_re[pa], p_im = psi_im[pa];
                /* (sigma . grad) psi_q component a:
                 * a=0: (dx - i dy) psi_1 + dz psi_0
                 * a=1: (dx + i dy) psi_0 - dz psi_1 */
                int32_t b_other = 1 - a;
                size_t qx = aim_wfx_4c_act_jet_index(q, ket_off + b_other, 1, n_jets);
                size_t qy = aim_wfx_4c_act_jet_index(q, ket_off + b_other, 2, n_jets);
                size_t qz = aim_wfx_4c_act_jet_index(q, ket_off + a, 3, n_jets);
                double sgn_y = (a == 0) ? 1.0 : -1.0;
                double sgn_z = (a == 0) ? 1.0 : -1.0;
                double k_re = psi_re[qx] + sgn_y * psi_im[qy] + sgn_z * psi_re[qz];
                double k_im = psi_im[qx] - sgn_y * psi_re[qy] + sgn_z * psi_im[qz];
                /* psi_p^dagger * k = (p_re - i p_im)(k_re + i k_im) */
                double pk_re = p_re * k_re + p_im * k_im;
                double pk_im = p_re * k_im - p_im * k_re;
                /* Im( D_{pq} * pk ) = d_re * pk_im + d_im * pk_re */
                t_dirac += c * (d_re * pk_im + d_im * pk_re);
            }
        }
    }
    *G_out = t_dirac;
    *K_out = t_dirac;
    return AIM_OK;
}

static int32_t aim_wfx_4c_density_kinetic_eval(
    void *user, const double xyz[3], double *scratch, double *G_out, double *K_out)
{
    const aim_wfx_4c_density *density = (const aim_wfx_4c_density *)user;
    if (!density || !xyz || !scratch || !G_out || !K_out) return AIM_ERR_ARG;
    double rho = 0.0, grad[3] = {0.0, 0.0, 0.0};
    int32_t status = aim_wfx_4c_density_eval_internal(density, xyz, 1, scratch, &rho, grad, NULL);
    if (status != AIM_OK) return status;
    return aim_wfx_4c_kinetic_from_scratch(density, scratch, 4, G_out, K_out);
}

int32_t aim_wfx_4c_density_as_kinetic_source(
    const aim_wfx_4c_density *density, aim_kinetic_eval_fn *eval_out, aim_int *n_scratch_out)
{
    if (!density || !eval_out || !n_scratch_out) return AIM_ERR_ARG;
    *eval_out = NULL;
    *n_scratch_out = 0;
    if (density->n_prim_s == 0) return AIM_ERR_UNSUPPORTED;
    size_t scratch = 0;
    if (!aim_wfx_4c_scratch_doubles(density, &scratch) || (uint64_t)scratch > (uint64_t)INT64_MAX) {
        return AIM_ERR_RANGE;
    }
    *eval_out = aim_wfx_4c_density_kinetic_eval;
    *n_scratch_out = (aim_int)scratch;
    return AIM_OK;
}

AIM_INTERNAL int aim_wfx_4c_try_eval_with_kinetic(
    const aim_density_source *source, aim_kinetic_eval_fn kinetic_eval, void *kinetic_user,
    const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho_out, double grad_out[3], double hess_out[9], double *G_out, double *K_out, int32_t *rc_out)
{
    if (!source || source->eval != aim_wfx_4c_density_source_eval ||
        kinetic_eval != aim_wfx_4c_density_kinetic_eval ||
        !source->user || source->user != kinetic_user || !scratch || !rho_out) {
        return 0;
    }
    const aim_wfx_4c_density *density = (const aim_wfx_4c_density *)source->user;
    if (deriv_order == 0 && !grad_out && !hess_out && density->n_prim_s > 0) {
        if (!aim_coords_ok(xyz, 3)) {
            if (G_out) *G_out = NAN;
            if (K_out) *K_out = NAN;
            if (rc_out) *rc_out = AIM_ERR_RANGE;
            return 1;
        }
        const int32_t n_act = density->n_active_spinors;
        if (n_act <= 0) {
            *rho_out = 0.0;
            if (G_out) *G_out = 0.0;
            if (K_out) *K_out = 0.0;
            if (rc_out) *rc_out = AIM_OK;
            return 1;
        }
        const size_t spinor_stride = (size_t)n_act * 16u;
        double *psi_re = scratch;
        double *psi_im = scratch + spinor_stride;
        if (!aim_wfx_4c_accum_jets(density, xyz, 1, psi_re, psi_im)) {
            *rho_out = 0.0;
            if (G_out) *G_out = 0.0;
            if (K_out) *K_out = 0.0;
            if (rc_out) *rc_out = AIM_OK;
            return 1;
        }
        const double c = (density->c_light > 0.0) ? density->c_light : AIM_C_AU;
        const double neg_2c2 = -2.0 * c * c;
        double rho = 0.0, t_dirac = 0.0;
        for (size_t k = 0u; k < density->n_nz; ++k) {
            const int32_t p = density->nz_ai_p[k], q = density->nz_ai_q[k];
            const double d_re = density->nz_re[k], d_im = density->nz_im[k];
            if (p == q && d_im == 0.0) {
                const double *pr = psi_re + (size_t)p * 16u;
                const double *pi = psi_im + (size_t)p * 16u;
                const double *pr0 = pr,        *pi0 = pi;
                const double *pr1 = pr + 4u,   *pi1 = pi + 4u;
                const double *pr2 = pr + 8u,   *pi2 = pi + 8u;
                const double *pr3 = pr + 12u,  *pi3 = pi + 12u;
                const double l_n2 = pr0[0] * pr0[0] + pi0[0] * pi0[0] +
                                    pr1[0] * pr1[0] + pi1[0] * pi1[0];
                const double s_n2 = pr2[0] * pr2[0] + pi2[0] * pi2[0] +
                                    pr3[0] * pr3[0] + pi3[0] * pi3[0];
                rho += d_re * (l_n2 + s_n2);
                t_dirac += neg_2c2 * d_re * s_n2;
                const double k0_re = pr3[1] + pi3[2] + pr2[3];
                const double k0_im = pi3[1] - pr3[2] + pi2[3];
                const double k1_re = pr2[1] - pi2[2] - pr3[3];
                const double k1_im = pi2[1] + pr2[2] - pi3[3];
                const double l0_re = pr1[1] + pi1[2] + pr0[3];
                const double l0_im = pi1[1] - pr1[2] + pi0[3];
                const double l1_re = pr0[1] - pi0[2] - pr1[3];
                const double l1_im = pi0[1] + pr0[2] - pi1[3];
                const double pk_im_sum = (pr0[0] * k0_im - pi0[0] * k0_re) +
                                         (pr1[0] * k1_im - pi1[0] * k1_re) +
                                         (pr2[0] * l0_im - pi2[0] * l0_re) +
                                         (pr3[0] * l1_im - pi3[0] * l1_re);
                t_dirac += c * d_re * pk_im_sum;
                continue;
            }
            for (int32_t sc = 0; sc < 4; ++sc) {
                const size_t p0 = aim_wfx_4c_act_jet_index(p, sc, 0, 4);
                const size_t q0 = aim_wfx_4c_act_jet_index(q, sc, 0, 4);
                const double prod = aim_wfx_4c_density_product(
                    d_re, d_im, psi_re[p0], psi_im[p0], psi_re[q0], psi_im[q0]);
                rho += prod;
                if (sc >= 2) t_dirac += neg_2c2 * prod;
            }
            for (int32_t half = 0; half < 2; ++half) {
                const int32_t bra_off = half * 2;
                const int32_t ket_off = (1 - half) * 2;
                for (int32_t a = 0; a < 2; ++a) {
                    const size_t pa = aim_wfx_4c_act_jet_index(p, bra_off + a, 0, 4);
                    const double p_re = psi_re[pa], p_im = psi_im[pa];
                    const int32_t b_other = 1 - a;
                    const size_t qx = aim_wfx_4c_act_jet_index(q, ket_off + b_other, 1, 4);
                    const size_t qy = aim_wfx_4c_act_jet_index(q, ket_off + b_other, 2, 4);
                    const size_t qz = aim_wfx_4c_act_jet_index(q, ket_off + a, 3, 4);
                    const double sgn = (a == 0) ? 1.0 : -1.0;
                    const double k_re = psi_re[qx] + sgn * psi_im[qy] + sgn * psi_re[qz];
                    const double k_im = psi_im[qx] - sgn * psi_re[qy] + sgn * psi_im[qz];
                    const double pk_re = p_re * k_re + p_im * k_im;
                    const double pk_im = p_re * k_im - p_im * k_re;
                    t_dirac += c * (d_re * pk_im + d_im * pk_re);
                }
            }
        }
        const int32_t rc_fast = (isfinite(rho) && isfinite(t_dirac)) ? AIM_OK : AIM_ERR_RANGE;
        if (rc_fast == AIM_OK) {
            *rho_out = rho;
            if (G_out) *G_out = t_dirac;
            if (K_out) *K_out = t_dirac;
        } else {
            if (G_out) *G_out = NAN;
            if (K_out) *K_out = NAN;
        }
        if (rc_out) *rc_out = rc_fast;
        return 1;
    }
    int32_t need = (deriv_order < 1) ? 1 : deriv_order;
    int32_t n_jets = need == 1 ? 4 : 10;
    double g_tmp[3] = {0.0, 0.0, 0.0};
    double h_tmp[9] = {0.0};
    int32_t rc = aim_wfx_4c_density_eval_internal(
        density, xyz, need, scratch, rho_out, grad_out ? grad_out : g_tmp,
        need >= 2 ? (hess_out ? hess_out : h_tmp) : NULL);
    if (rc == AIM_OK && (G_out || K_out)) {
        double g_val = 0.0, k_val = 0.0;
        rc = aim_wfx_4c_kinetic_from_scratch(density, scratch, n_jets, &g_val, &k_val);
        if (G_out) *G_out = (rc == AIM_OK) ? g_val : NAN;
        if (K_out) *K_out = (rc == AIM_OK) ? k_val : NAN;
    } else {
        if (G_out) *G_out = NAN;
        if (K_out) *K_out = NAN;
    }
    if (rc_out) *rc_out = rc;
    return 1;
}

static void aim_wfx_4c_sigma_dot(
    const double *psi_re, const double *psi_im,
    double d_re, double d_im,
    int32_t p, int32_t q, int32_t bra_off, int32_t ket_off,
    int32_t p_jet, int32_t q_jet, int32_t n_jets, double c,
    double *jx, double *jy, double *jz)
{
    size_t p0 = aim_wfx_4c_act_jet_index(p, bra_off + 0, p_jet, n_jets);
    size_t p1 = aim_wfx_4c_act_jet_index(p, bra_off + 1, p_jet, n_jets);
    size_t q0 = aim_wfx_4c_act_jet_index(q, ket_off + 0, q_jet, n_jets);
    size_t q1 = aim_wfx_4c_act_jet_index(q, ket_off + 1, q_jet, n_jets);
    if (jx) {
        *jx += c * (aim_wfx_4c_density_product(d_re, d_im, psi_re[p0], psi_im[p0], psi_re[q1], psi_im[q1]) +
                    aim_wfx_4c_density_product(d_re, d_im, psi_re[p1], psi_im[p1], psi_re[q0], psi_im[q0]));
    }
    if (jy) {
        *jy += c * (aim_wfx_4c_density_product(d_re, d_im, psi_re[p0], psi_im[p0], psi_im[q1], -psi_re[q1]) +
                    aim_wfx_4c_density_product(d_re, d_im, psi_re[p1], psi_im[p1], -psi_im[q0], psi_re[q0]));
    }
    if (jz) {
        *jz += c * (aim_wfx_4c_density_product(d_re, d_im, psi_re[p0], psi_im[p0], psi_re[q0], psi_im[q0]) -
                    aim_wfx_4c_density_product(d_re, d_im, psi_re[p1], psi_im[p1], psi_re[q1], psi_im[q1]));
    }
}

static void aim_wfx_4c_current_from_scratch(
    const aim_wfx_4c_density *density, const double *scratch, int32_t n_jets, double j_out[3])
{
    const int32_t n_act = density->n_active_spinors;
    const double *psi_re = scratch;
    const double *psi_im = psi_re + (size_t)n_act * 4u * (size_t)n_jets;
    const double c = (density->c_light > 0.0) ? density->c_light : AIM_C_AU;
    double j[3] = {0.0, 0.0, 0.0};

    for (size_t k = 0; k < density->n_nz; ++k) {
        int32_t p = density->nz_ai_p[k], q = density->nz_ai_q[k];
        double d_re = density->nz_re[k], d_im = density->nz_im[k];
        for (int32_t half = 0; half < 2; ++half) {
            aim_wfx_4c_sigma_dot(
                psi_re, psi_im, d_re, d_im, p, q, half * 2, (1 - half) * 2,
                0, 0, n_jets, c, &j[0], &j[1], &j[2]);
        }
    }
    j_out[0] = j[0];
    j_out[1] = j[1];
    j_out[2] = j[2];
}

int32_t aim_wfx_4c_density_eval_current_div(
    const aim_wfx_4c_density *density, const double xyz_bohr[3], double j_out[3], double *div_j_out)
{
    if (!density || !xyz_bohr || (!j_out && !div_j_out)) return AIM_ERR_ARG;
    if (!density->n_prim_s) return AIM_ERR_UNSUPPORTED;
    size_t n_scratch = 0;
    if (!aim_wfx_4c_scratch_doubles(density, &n_scratch) || n_scratch > SIZE_MAX / sizeof(double)) {
        return AIM_ERR_RANGE;
    }
    double *scratch = (double *)malloc(n_scratch * sizeof(double));
    if (!scratch) return AIM_ERR_NOMEM;

    const int32_t order = div_j_out ? 1 : 0;
    const int32_t n_jets = div_j_out ? 4 : 1;
    double rho = 0.0, g_tmp[3] = {0.0, 0.0, 0.0};
    int32_t status = aim_wfx_4c_density_eval_internal(
        density, xyz_bohr, order, scratch, &rho, div_j_out ? g_tmp : NULL, NULL);
    if (status == AIM_OK) {
        if (j_out) aim_wfx_4c_current_from_scratch(density, scratch, n_jets, j_out);
        if (div_j_out) {
            const int32_t n_act = density->n_active_spinors;
            const double *psi_re = scratch;
            const double *psi_im = psi_re + (size_t)n_act * 4u * (size_t)n_jets;
            const double c = (density->c_light > 0.0) ? density->c_light : AIM_C_AU;
            double dj = 0.0;
            for (size_t k = 0; k < density->n_nz; ++k) {
                int32_t p = density->nz_ai_p[k], q = density->nz_ai_q[k];
                double d_re = density->nz_re[k], d_im = density->nz_im[k];
                for (int32_t half = 0; half < 2; ++half) {
                    int32_t bra_off = half * 2, ket_off = (1 - half) * 2;
                    aim_wfx_4c_sigma_dot(psi_re, psi_im, d_re, d_im, p, q, bra_off, ket_off, 1, 0, n_jets, c, &dj, NULL, NULL);
                    aim_wfx_4c_sigma_dot(psi_re, psi_im, d_re, d_im, p, q, bra_off, ket_off, 0, 1, n_jets, c, &dj, NULL, NULL);
                    aim_wfx_4c_sigma_dot(psi_re, psi_im, d_re, d_im, p, q, bra_off, ket_off, 2, 0, n_jets, c, NULL, &dj, NULL);
                    aim_wfx_4c_sigma_dot(psi_re, psi_im, d_re, d_im, p, q, bra_off, ket_off, 0, 2, n_jets, c, NULL, &dj, NULL);
                    aim_wfx_4c_sigma_dot(psi_re, psi_im, d_re, d_im, p, q, bra_off, ket_off, 3, 0, n_jets, c, NULL, NULL, &dj);
                    aim_wfx_4c_sigma_dot(psi_re, psi_im, d_re, d_im, p, q, bra_off, ket_off, 0, 3, n_jets, c, NULL, NULL, &dj);
                }
            }
            *div_j_out = dj;
        }
    }
    free(scratch);
    return status;
}

int32_t aim_wfx_4c_density_eval_current(
    const aim_wfx_4c_density *density, const double xyz_bohr[3], double j_out[3])
{
    if (!density || !xyz_bohr || !j_out) return AIM_ERR_ARG;
    return aim_wfx_4c_density_eval_current_div(density, xyz_bohr, j_out, NULL);
}

typedef struct aim_wfx_4c_current_job {
    const aim_wfx_4c_density *density;
    const double *xyz_bohr;
    size_t n_scratch;
    double *j_out3;
    double *grad_out3;
    void *(*alloc_fn)(size_t);
    int32_t *pt_status;
} aim_wfx_4c_current_job;

static void aim_wfx_4c_current_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_wfx_4c_current_job *jb = (const aim_wfx_4c_current_job *)arg;
    double *scratch = jb->alloc_fn ? (double *)jb->alloc_fn(jb->n_scratch * sizeof(double))
                                   : (double *)malloc(jb->n_scratch * sizeof(double));
    if (!scratch) {
        for (aim_int i = begin; i < end; ++i) jb->pt_status[i] = AIM_ERR_NOMEM;
        return;
    }
    const int32_t order = jb->grad_out3 ? 1 : 0;
    const int32_t n_jets = jb->grad_out3 ? 4 : 1;
    for (aim_int i = begin; i < end; ++i) {
        double rho = 0.0;
        double *g_dst = jb->grad_out3 ? (jb->grad_out3 + 3 * i) : NULL;
        int32_t rc = aim_wfx_4c_density_eval_internal(
            jb->density, jb->xyz_bohr + 3 * i, order, scratch, &rho, g_dst, NULL);
        if (rc == AIM_OK) {
            aim_wfx_4c_current_from_scratch(jb->density, scratch, n_jets, jb->j_out3 + 3 * i);
        }
        jb->pt_status[i] = rc;
    }
    free(scratch);
}

static int32_t aim_wfx_4c_current_batch_impl(
    aim_ctx *ctx, const aim_wfx_4c_density *density, aim_int n_pts,
    const double *xyz_bohr, double *j_out3, double *grad_out3)
{
    if (!density || !j_out3 || n_pts < 0 || (n_pts > 0 && !xyz_bohr)) return AIM_ERR_ARG;
    if (n_pts == 0) return AIM_OK;
    if (!density->n_prim_s) return AIM_ERR_UNSUPPORTED;
    if ((uint64_t)n_pts > SIZE_MAX / (3u * sizeof(double))) return AIM_ERR_RANGE;
    size_t n_scratch = 0;
    if (!aim_wfx_4c_scratch_doubles(density, &n_scratch) || n_scratch > SIZE_MAX / sizeof(double)) {
        return AIM_ERR_RANGE;
    }
    int32_t *pt_status = (int32_t *)malloc((size_t)n_pts * sizeof(int32_t));
    if (!pt_status) return AIM_ERR_NOMEM;
    for (aim_int i = 0; i < n_pts; ++i) pt_status[i] = AIM_OK;
    aim_wfx_4c_current_job jb = {
        density, xyz_bohr, n_scratch, j_out3, grad_out3, ctx ? ctx->scratch_alloc : NULL, pt_status
    };
    aim_parallel_for(ctx, n_pts, aim_wfx_4c_current_worker, &jb);
    int32_t status = AIM_OK;
    for (aim_int i = 0; i < n_pts; ++i) {
        if (pt_status[i] != AIM_OK) {
            status = pt_status[i];
            break;
        }
    }
    free(pt_status);
    return status;
}

int32_t aim_wfx_4c_density_eval_current_batch(
    aim_ctx *ctx, const aim_wfx_4c_density *density, aim_int n_pts,
    const double *xyz_bohr, double *j_out3)
{
    return aim_wfx_4c_current_batch_impl(ctx, density, n_pts, xyz_bohr, j_out3, NULL);
}

int32_t aim_wfx_4c_ias_current_flux(
    aim_ctx *ctx,
    const aim_wfx_4c_density *density,
    int32_t center_cup,
    int32_t center_other,
    double r_ball_bohr,
    int32_t n_cheb,
    int32_t m_fourier,
    aim_4c_ias_flux_result *res_out)
{
    if (!density || !res_out) return AIM_ERR_ARG;
    if (!density->n_prim_s) return AIM_ERR_UNSUPPORTED;
    memset(res_out, 0, sizeof(*res_out));

    aim_density_source src;
    int32_t status = aim_wfx_4c_density_as_source(density, &src);
    if (status != AIM_OK) return status;
    if (center_cup < 0 || center_cup >= src.n_centers || center_other < 0 ||
        center_other >= src.n_centers || center_cup == center_other) {
        return AIM_ERR_ARG;
    }

    aim_ias_patch_geometry geom;
    status = aim_ias_solve_patch_source(
        ctx, &src, center_cup, center_other, r_ball_bohr, n_cheb, m_fourier, &geom);
    if (status != AIM_OK) return status;

    const int32_t nq_tot = geom.nq_tot;
    double *Jq = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    double *Gq = (double *)calloc((size_t)(3 * nq_tot), sizeof(double));
    if (!Jq || !Gq) {
        free(Jq);
        free(Gq);
        aim_ias_patch_geometry_free(&geom);
        return AIM_ERR_NOMEM;
    }

    double j_flux_ias = 0.0, j_abs_flux_ias = 0.0, grad_flux_ias = 0.0;
    double j_flux_cap = 0.0, grad_flux_cap = 0.0;

    status = aim_wfx_4c_current_batch_impl(ctx, density, (aim_int)nq_tot, geom.Pq_ias, Jq, Gq);
    if (status == AIM_OK) {
        for (int32_t q = 0; q < nq_tot; ++q) {
            const double *nq = &geom.Nq_ias[3 * q];
            const double *jq = &Jq[3 * q];
            const double *gq = &Gq[3 * q];
            double jn = jq[0] * nq[0] + jq[1] * nq[1] + jq[2] * nq[2];
            double gn = gq[0] * nq[0] + gq[1] * nq[1] + gq[2] * nq[2];
            j_flux_ias += jn;
            j_abs_flux_ias += fabs(jn);
            grad_flux_ias += gn;
        }
        status = aim_wfx_4c_current_batch_impl(ctx, density, (aim_int)nq_tot, geom.Pq_cap, Jq, Gq);
    }
    if (status == AIM_OK) {
        for (int32_t q = 0; q < nq_tot; ++q) {
            const double *nq = &geom.Nq_cap[3 * q];
            const double *jq = &Jq[3 * q];
            const double *gq = &Gq[3 * q];
            j_flux_cap += jq[0] * nq[0] + jq[1] * nq[1] + jq[2] * nq[2];
            grad_flux_cap += gq[0] * nq[0] + gq[1] * nq[1] + gq[2] * nq[2];
        }
        res_out->geom.bcp_xyz[0]        = geom.bcp_xyz[0];
        res_out->geom.bcp_xyz[1]        = geom.bcp_xyz[1];
        res_out->geom.bcp_xyz[2]        = geom.bcp_xyz[2];
        res_out->geom.bcp_rho           = geom.bcp_rho;
        res_out->geom.r0_bcp            = geom.r0_bcp;
        res_out->geom.r_ball            = geom.r_ball;
        res_out->geom.rms_zero_flux_cos = geom.rms_zero_flux_cos;
        res_out->geom.flux_ias          = NAN;
        res_out->geom.flux_cap          = NAN;
        res_out->geom.Q_net             = NAN;
        res_out->geom.N_elec            = NAN;
        res_out->geom.L_defect_2d       = -0.25 * (grad_flux_ias + grad_flux_cap);
        res_out->geom.ias_area          = geom.ias_area;
        res_out->geom.n_iters           = geom.n_iters;
        res_out->geom.mirror_exact      = geom.mirror_exact;
        res_out->j_flux_ias             = j_flux_ias;
        res_out->j_flux_cap             = j_flux_cap;
        res_out->j_flux_total           = j_flux_ias + j_flux_cap;
        res_out->j_abs_flux_ias         = j_abs_flux_ias;
    }

    free(Jq);
    free(Gq);
    aim_ias_patch_geometry_free(&geom);
    return status;
}

