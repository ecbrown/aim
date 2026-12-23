/*
 * aim_wfx_internal.h — Shared WFN / WFX / 4C-Spinor / EM-Frame Parsing Declarations
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_WFX_INTERNAL_H
#define AIM_WFX_INTERNAL_H

#include "aim_internal.h"

#define AIM_WFX_PI 3.14159265358979323846

typedef struct aim_em_target {
    double *efield;
    double *bfield;
    double *gauge_origin;
    int32_t *has_gauge_origin;
    double *vec_potential;
    int32_t *has_vec_potential;
    int32_t *london_giao;
    double *time_au;
    int32_t *time_step_index;
    int32_t *has_ext_field_frame;
    int32_t *n_pulse_modes;
    aim_em_pulse_mode **pulse_modes;
    int32_t *n_freq1;
    void **freq1_blocks;
    int32_t *n_freq2;
    void **freq2_blocks;
    double **nuclear_vel;
    int32_t n_atoms;
} aim_em_target;

typedef struct aim_wfx_4c_prim_sort {
    double center[3];
    double alpha;
    uint8_t small;
    int32_t orig_idx;
} aim_wfx_4c_prim_sort;

AIM_INTERNAL double aim_strtod_fortran(const char *s, char **endptr);
AIM_INTERNAL size_t aim_decimal_real_len(const char *s);
AIM_INTERNAL const char *aim_find_xml_tag(const char *buf, const char *tag);
AIM_INTERNAL int aim_read_reals(const char **pp, size_t n, double *out);

/* <AIM Native Energy Terms> of a file: STATE, IDENTITY and the terms, with no cap on their number or on the length
 * of a name (CONVENTIONS 4.4 item 5). aim_wfx_parse_native_terms reads the text between the tags and refuses a block
 * with any malformed line (a term without a value, a value that is not a finite number, text after the value, a name
 * listed twice, no term at all) with AIM_ERR_PARSE and aim_last_error_detail naming the line; it never keeps part of
 * a manifest. */
typedef struct aim_native_terms_text {
    char   *state;     /* "" when absent */
    char   *identity;  /* "" when absent */
    size_t  n;         /* terms */
    size_t  stride;    /* bytes of a name row, the NUL included */
    char   *names;     /* n rows of stride bytes */
    double *values;    /* n values, hartree */
} aim_native_terms_text;
AIM_INTERNAL int32_t aim_wfx_parse_native_terms(const char *begin, const char *end, aim_native_terms_text *out);
AIM_INTERNAL void aim_native_terms_text_free(aim_native_terms_text *t);
/* Versioned native four-component DCB operator record (CONVENTIONS.md 4.11.13). */
AIM_INTERNAL int32_t aim_wfx_parse_native_4c_operator_metadata(
    const char *begin, const char *end, aim_native_4c_operator_metadata *out);
#ifdef AIM_HAVE_HDF5
/* The one-electron operator record (CONVENTIONS.md 4.11.15): read whole or refused; AIM-H5 routes only. */
AIM_INTERNAL int32_t aim_wfx_parse_one_electron_operator(
    const char *begin, const char *end, aim_one_electron_operator *out);
#endif

/* The host operator records (<AIM Two-Electron Integral Classes>, <AIM Small-Small Model>, <AIM Small-Small Model Energy
 * Hartree>, <AIM Small Component Atomic Charges>, <AIM Native Energy Terms>) are read whole or refused: a record that is
 * skipped reads as an operator the host never described (B34). aim_wfx_unique_block finds <name>...</name> in [buf, end)
 * (end NULL: buf is a string): 1 found, with the text between the tags in [*inner, *inner_end); 0 absent; -1 refused
 * because it is given twice or never closed. The parsers return AIM_OK or AIM_ERR_PARSE, and aim_last_error_detail names
 * the block and what is wrong. */
AIM_INTERNAL int aim_wfx_unique_block(
    const char *buf, const char *end, const char *name, const char **inner_out, const char **inner_end_out);
AIM_INTERNAL int32_t aim_wfx_check_unique_blocks(const char *buf, const char *end);
AIM_INTERNAL int32_t aim_wfx_check_edf_count(const char *buf, const char *end, int32_t *count_out);
AIM_INTERNAL int32_t aim_wfx_parse_integral_classes(const char *v, const char *e, int32_t cls[4]);
AIM_INTERNAL int32_t aim_wfx_parse_ss_model(const char *v, const char *e, char out[32]);
AIM_INTERNAL int32_t aim_wfx_parse_single_real(const char *tag, const char *v, const char *e, double *out);
AIM_INTERNAL int32_t aim_wfx_parse_real_list(const char *tag, const char *v, const char *e, size_t n, double *out);
AIM_INTERNAL int aim_read_ints(const char **pp, size_t n, int32_t *out);
AIM_INTERNAL int aim_expect(const char **pp, const char *text);
AIM_INTERNAL int aim_block_reals(const char *buf, const char *open, const char *close, size_t n, double *out);
AIM_INTERNAL int aim_block_ints(const char *buf, const char *open, const char *close, size_t n, int32_t *out);
AIM_INTERNAL int aim_wfx_is_complete(const char *buf);
AIM_INTERNAL aim_wfn *aim_finalize_raw_prim_wfn(
    int32_t n_atoms, double *Z, double *xyz, int32_t n_prims,
    const int32_t *p_ctr, const int32_t *p_typ, const int32_t *p_lxyz_explicit, const double *p_exp,
    int32_t n_mo, double *occ, double *mo_C, double *mo_C_im, const double *rdm1_mo_override,
    int32_t check_unit_mos, uint8_t *mo_spin,
    double *ortho_err_out, int32_t *perm_repaired_out, int32_t *status_out);
AIM_INTERNAL int32_t aim_wfx_hamiltonian_c_light(const char *buf, double *c_out);
AIM_INTERNAL void aim_wfx_hamiltonian(const char *buf, char *word, size_t cap);
/* Declared nuclear charge model (CONVENTIONS.md 4.4): zeta_out[n_atoms], zero for a point nucleus. */
AIM_INTERNAL int32_t aim_wfx_parse_nuclear_model(const char *buf, int32_t n_atoms, double *zeta_out);
AIM_INTERNAL int aim_wfx_is_four_component(const char *buf);
AIM_INTERNAL int aim_wfx_declares_spin_free_image(const char *buf, int32_t *kind_out, int32_t *ordinal_out);
AIM_INTERNAL aim_em_target aim_wfx_bind_wfn_em(aim_wfn *wfn);
AIM_INTERNAL aim_em_target aim_wfx_bind_4c_em(aim_wfx_4c_density *density);
AIM_INTERNAL aim_wfn *aim_wfn_load_buffer_selected(
    const char *raw_buf, size_t raw_len, int32_t *format_out, double *ortho_err_out,
    int32_t *perm_repaired_out, int32_t want_state, int32_t want_kind, int32_t frame_index,
    aim_wfx_frame_meta *meta_out, int32_t *status_out);

AIM_INTERNAL int aim_wfx_4c_mul_size(size_t a, size_t b, size_t *out);
AIM_INTERNAL int aim_wfx_4c_read_span_reals(
    const char *begin, const char *end, const char *tag, size_t n, double *out);
AIM_INTERNAL int aim_wfx_4c_read_token(const char **pp, const char *end, char *out, size_t cap);
AIM_INTERNAL aim_wfx_4c_density *aim_wfx_4c_load_buffer_frame(
    const char *raw_buf, size_t raw_len, int32_t frame_index,
    int32_t wfx_state, const char *density_kind, aim_wfx_frame_meta *meta_out, int32_t *status_out);

AIM_INTERNAL int32_t aim_wfx_center_index(const aim_wfn *wfn, const double center[3]);
AIM_INTERNAL int32_t aim_unfold_raw_primitives_ex(
    const aim_wfn *wfn, int32_t **ctr_out, int32_t **typ_out, int32_t **lxyz_out,
    double **exp_out, double **mo_prim_out, double **mo_prim_im_out);

AIM_INTERNAL int aim_json_is_path(const char *path);
AIM_INTERNAL char *aim_json_read_as_wfx(const char *path, size_t *len, int32_t *status);
AIM_INTERNAL char *aim_wfx_read_entire_file(const char *path, size_t *len_out, int32_t *status_out);
AIM_INTERNAL int aim_wfx_has_frames(const char *buf);
/* Count explicit <Frame> records (zero for a standalone WFX). Requested arrays
 * contain pointers into buf; the caller frees the arrays, never their elements. */
AIM_INTERNAL int32_t aim_wfx_collect_frames(
    const char *buf, const char ***opens_out, const char ***closes_out,
    const char **sec_open_out, const char **sec_close_end_out, int32_t *count_out);
AIM_INTERNAL int32_t aim_wfx_materialize_frame(
    const char *buf, size_t len, int32_t frame_index,
    char **mat_buf_out, size_t *mat_len_out, aim_wfx_frame_meta *meta_out, int32_t *status_out);
AIM_INTERNAL int32_t aim_wfx_parse_em_extensions(const char *buf, size_t len, aim_em_target *tgt);
AIM_INTERNAL int32_t aim_wfx_parse_rdm_archive_buffer(const char *buf, aim_rdm_archive **archive_out);
AIM_INTERNAL int32_t aim_wfx_identity_from_archive(const aim_rdm_archive *archive,
    int32_t preferred_state, int32_t preferred_kind, aim_wfx_state_identity *identity_out);
AIM_INTERNAL int aim_wfx_state_selector_valid(const aim_wfx_state_selector *selector);
AIM_INTERNAL int aim_wfx_state_matches(const aim_wfx_state_selector *selector, const aim_rdm_state *state);

#endif /* AIM_WFX_INTERNAL_H */
