/*
 * aim_h5_internal.h — Shared Private Helpers for aim_h5 v1.0 HDF5 Codec
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_H5_INTERNAL_H
#define AIM_H5_INTERNAL_H

#include "aim_internal.h"

#include <errno.h>
#include <stdarg.h>
#include <time.h>

AIM_INTERNAL int32_t aim_h5_reserve_sibling(const char *dst, const char *suffix, char **path);
AIM_INTERNAL int32_t aim_h5_replace_file(const char *stage, const char *dst);

/* Split "path/to/file.aimh5#mol_id" -> file_path_out + nullable mol_id_out (caller frees both).
 * Only splits on '#' when mol_id is a valid non-empty identifier without '/' or '\\' and the prefix
 * ends with .aimh5 / .h5 (case-insensitive) or names an existing HDF5 file on disk. */
AIM_INTERNAL int32_t aim_h5_split_path_target(
    const char *spec, char **file_path_out, char **mol_id_out);

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_h5_1c_bie_resolve_map(
    const aim_flow_sink_contract *contract, int32_t nb, const double *pop, const size_t *n_pts,
    int32_t *rep_out, uint8_t *bad_out, int32_t *n_bad_out);
AIM_INTERNAL int32_t aim_h5_run_periodic_project(
    aim_ctx *ctx, const char *h5_path, int32_t *n_cps_out, int32_t *n_atoms_out);
AIM_INTERNAL int32_t aim_h5_run_uniform_grid_project(
    aim_ctx *ctx, const char *h5_path, int32_t *n_cps_out, int32_t *n_atoms_out);

static inline int aim_h5_format_attr_ok(const char *fmt)
{
    static const char legacy_tag[6] = {'a', 'i', 'm', 'h', '5', '\0'};
    if (!fmt) return 0;
    return strcmp(fmt, "aim_h5") == 0 || strcmp(fmt, legacy_tag) == 0;
}

#  include <hdf5.h>
#  if defined(H5_VERS_MAJOR) && defined(H5_VERS_MINOR)
#    if (H5_VERS_MAJOR > 1) || (H5_VERS_MAJOR == 1 && H5_VERS_MINOR >= 12)
#      define AIM_H5_HAS_RECLAIM 1
#    else
#      define AIM_H5_HAS_RECLAIM 0
#    endif
#  else
#    define AIM_H5_HAS_RECLAIM 1
#  endif

typedef struct aim_h5_sbuf {
    char  *data;
    size_t len;
    size_t cap;
    int    oom;
} aim_h5_sbuf;

AIM_INTERNAL void aim_h5_sbuf_free(aim_h5_sbuf *sb);
AIM_INTERNAL void aim_h5_sbuf_append_n(aim_h5_sbuf *sb, const char *s, size_t n);
AIM_INTERNAL void aim_h5_sbuf_printf(aim_h5_sbuf *sb, const char *fmt, ...);
AIM_INTERNAL const char *aim_h5_find_tag_span(
    const char *buf, const char *end, const char *tag, const char **end_out);
AIM_INTERNAL int aim_h5_copy_trimmed_tag(
    const char *buf, const char *end, const char *tag, char *out, size_t cap);
AIM_INTERNAL uint32_t aim_h5_4c_operator_flag(const char *label);
AIM_INTERNAL int aim_h5_read_ints_cur(const char **cur, const char *end, size_t n, int32_t *out);
AIM_INTERNAL int aim_h5_read_reals_cur(const char **cur, const char *end, size_t n, double *out);
AIM_INTERNAL int aim_h5_read_reals_allow_unavail_cur(
    const char **cur, const char *end, size_t n, double *out);
AIM_INTERNAL int aim_h5_read_token_cur(const char **cur, const char *end, char *tok, size_t cap);
AIM_INTERNAL int aim_h5_block_ints_span(
    const char *buf, const char *end, const char *tag, size_t n, int32_t *out);
AIM_INTERNAL int aim_h5_block_reals_span(
    const char *buf, const char *end, const char *tag, size_t n, double *out);

AIM_INTERNAL hid_t aim_h5_make_fapl(int for_write);
AIM_INTERNAL hid_t aim_h5_make_fcpl(void);
AIM_INTERNAL hid_t aim_h5_make_gcpl(void);
AIM_INTERNAL const char *aim_h5_libver_tag(int32_t lv);
AIM_INTERNAL void aim_h5_silence_h5_errors_begin(H5E_auto2_t *old_func, void **old_client);
AIM_INTERNAL void aim_h5_silence_h5_errors_end(H5E_auto2_t old_func, void *old_client);

AIM_INTERNAL hid_t aim_h5_h5_group_create(hid_t loc, const char *name);
AIM_INTERNAL hid_t aim_h5_h5_group_open_opt(hid_t loc, const char *name);
AIM_INTERNAL hid_t aim_h5_h5_ensure_group(hid_t loc, const char *name);
AIM_INTERNAL void  aim_h5_h5_delete_if_exists(hid_t loc, const char *name);
AIM_INTERNAL int   aim_h5_h5_link_exists(hid_t loc, const char *name);
/* Name of a basin-interaction-energy object to read at loc: `name` (BIE spelling) when it exists as a link or
 * attribute, otherwise its pre-0.0.2 IQA spelling ("bie"->"iqa", "BIE"->"IQA") when that exists, otherwise
 * `name`. One-way legacy read only; writers emit BIE names. buf receives the legacy spelling. */
AIM_INTERNAL const char *aim_h5_compat_name(hid_t loc, const char *name, char *buf, size_t cap);
/* "bie/<leaf>" below loc, or "iqa/<leaf>" when only the pre-0.0.2 group exists (one-way legacy read). */
AIM_INTERNAL const char *aim_h5_bie_path(hid_t loc, const char *leaf, char *buf, size_t cap);

AIM_INTERNAL int aim_h5_h5_put_str_attr(hid_t loc, const char *name, const char *val);
AIM_INTERNAL int aim_h5_h5_replace_str_attr(hid_t loc, const char *name, const char *val);
AIM_INTERNAL int aim_h5_h5_put_i32_attr(hid_t loc, const char *name, int32_t val);
AIM_INTERNAL int aim_h5_h5_replace_i32_attr(hid_t loc, const char *name, int32_t val);
AIM_INTERNAL int aim_h5_h5_put_i64_attr(hid_t loc, const char *name, int64_t val);
AIM_INTERNAL int aim_h5_h5_put_f64_attr(hid_t loc, const char *name, double val);
AIM_INTERNAL int aim_h5_h5_put_i32_scalar(hid_t loc, const char *name, int32_t val);
AIM_INTERNAL int aim_h5_h5_put_f64_scalar(hid_t loc, const char *name, double val);
AIM_INTERNAL int aim_h5_h5_put_str_scalar(hid_t loc, const char *name, const char *val);
AIM_INTERNAL int aim_h5_h5_put_i32_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int32_t *buf);
AIM_INTERNAL int aim_h5_h5_put_i64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int64_t *buf);
AIM_INTERNAL int aim_h5_h5_put_u8_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const uint8_t *buf);
AIM_INTERNAL int aim_h5_h5_put_f64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const double *buf);
AIM_INTERNAL int aim_h5_h5_put_str_arr(hid_t loc, const char *name, size_t n, size_t stride, const char *fixed_buf);

AIM_INTERNAL int aim_h5_h5_replace_i32_scalar(hid_t loc, const char *name, int32_t val);
AIM_INTERNAL int aim_h5_h5_replace_i64_scalar(hid_t loc, const char *name, int64_t val);
AIM_INTERNAL int aim_h5_h5_replace_f64_scalar(hid_t loc, const char *name, double val);
AIM_INTERNAL int aim_h5_h5_replace_str_scalar(hid_t loc, const char *name, const char *val);
AIM_INTERNAL int aim_h5_h5_replace_i32_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int32_t *buf);
AIM_INTERNAL int aim_h5_h5_replace_i64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int64_t *buf);
AIM_INTERNAL int aim_h5_h5_replace_f64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const double *buf);

AIM_INTERNAL int aim_h5_h5_get_str_attr(hid_t loc, const char *name, char *out, size_t cap);
AIM_INTERNAL int aim_h5_h5_get_i32_attr(hid_t loc, const char *name, int32_t *out);
AIM_INTERNAL int aim_h5_h5_get_i64_attr(hid_t loc, const char *name, int64_t *out);
AIM_INTERNAL int aim_h5_h5_get_f64_attr(hid_t loc, const char *name, double *out);
AIM_INTERNAL int aim_h5_h5_get_str_scalar(hid_t loc, const char *name, char *out, size_t cap);
AIM_INTERNAL int aim_h5_h5_get_i32_scalar(hid_t loc, const char *name, int32_t *out);
AIM_INTERNAL int aim_h5_h5_get_i64_scalar(hid_t loc, const char *name, int64_t *out);
AIM_INTERNAL int aim_h5_h5_get_f64_scalar(hid_t loc, const char *name, double *out);
AIM_INTERNAL int aim_h5_h5_get_dset_dims(
    hid_t loc, const char *name, int *rank_out, hsize_t dims_out[8], size_t *total_out);
AIM_INTERNAL int32_t *aim_h5_h5_read_i32_all(
    hid_t loc, const char *name, int *rank_out, hsize_t dims_out[8], size_t *n_out);
AIM_INTERNAL int64_t *aim_h5_h5_read_i64_all(
    hid_t loc, const char *name, int *rank_out, hsize_t dims_out[8], size_t *n_out);
AIM_INTERNAL double *aim_h5_h5_read_f64_all(
    hid_t loc, const char *name, int *rank_out, hsize_t dims_out[8], size_t *n_out);
AIM_INTERNAL uint8_t *aim_h5_h5_read_u8_all(hid_t loc, const char *name, size_t *n_out);
AIM_INTERNAL char *aim_h5_h5_read_str_arr(hid_t loc, const char *name, size_t *n_out, size_t *stride_out);

AIM_INTERNAL const char *aim_h5_envelope_name(int32_t env);
AIM_INTERNAL int32_t aim_h5_parse_envelope_name(const char *s);
AIM_INTERNAL int aim_h5_write_wfn_fields(hid_t gf, const aim_wfn *wfn);
/* /aim/symmetry of a run: the state (NULL when the mode is off), the mode, and the certificates evaluated for the run */
AIM_INTERNAL int32_t aim_h5_write_symmetry(
    const char *h5_path, const aim_sym_state *st, int32_t mode, int64_t certificate_evaluations);

AIM_INTERNAL int32_t aim_h5_init_project_root_nolock(hid_t fid, const char *title_opt);
AIM_INTERNAL int32_t aim_h5_is_root_single_mol_nolock(hid_t fid);
AIM_INTERNAL int32_t aim_h5_list_molecules_nolock(hid_t fid, char ***ids_out, int32_t *count_out);
AIM_INTERNAL void    aim_h5_free_molecule_list(char **ids, int32_t count);
AIM_INTERNAL hid_t   aim_h5_open_mol_root_ro_nolock(
    hid_t fid, const char *mol_id_opt, int *close_mol_out, int32_t *status_out);
AIM_INTERNAL hid_t   aim_h5_open_mol_subgroup_ro_locked(
    const char *h5_spec, const char *subgroup,
    hid_t *fid_out, hid_t *mol_out, int *close_mol_out, int32_t *status_out);
AIM_INTERNAL hid_t   aim_h5_open_mol_subgroup_rw_locked(
    const char *h5_spec, const char *subgroup,
    hid_t *fid_out, hid_t *mol_out, int *close_mol_out, int32_t *status_out);
AIM_INTERNAL void    aim_h5_close_mol_handles(
    hid_t fid, hid_t mol, int close_mol, hid_t sub);
/* Label the AOM-derived datasets below /aim (g_aim, may be -1) and the molecule group (mol) with AIM_AOM_STATUS: the string
 * attribute "status" and the attribute "quantity_group" of each that exists and, for the columns that are NaN where the AOM
 * was not computed, holds a finite value. Called by every writer of such a dataset, with the file locked and open. */
AIM_INTERNAL void    aim_h5_label_aom_outputs(hid_t g_aim, hid_t mol);

AIM_INTERNAL int32_t aim_h5_write_approx_density_gid(
    hid_t mol_root, const aim_multipole_approx_density *approx,
    const aim_multipole_approx_density_report *report_opt,
    int32_t n_cartoon_cps, const aim_cp *cartoon_cps_opt);
AIM_INTERNAL int32_t aim_h5_write_persistence_tree_gid(
    hid_t mol_root, int32_t n_peaks, const aim_persistence_peak *peaks,
    const aim_persistence_report *report_opt);

AIM_INTERNAL int     aim_h5_solid_inv3(const double a[9], double inv_a[9], double *det_out);
AIM_INTERNAL size_t  aim_h5_solid_grid_count(const int32_t m[3]);
AIM_INTERNAL void    aim_h5_solid_bspline_weights(
    double t, double scale, double w0[4], double w1[4], double w2[4]);
AIM_INTERNAL void    aim_h5_solid_kahan_add(double value, double *sum, double *compensation);
AIM_INTERNAL int32_t aim_h5_solid_invalidate_results(const char *h5_path);
AIM_INTERNAL int32_t aim_h5_solid_write_degenerate_candidates(
    const char *h5_path, int32_t n_degenerate, const aim_cp *degenerate);
AIM_INTERNAL void    aim_h5_solid_load_charge_references_raw(
    hid_t mol, size_t n_atoms, const double *nuclear_charges,
    double **basin_refs_out, int32_t *avail_out, int32_t *pseudo_out,
    int32_t *fk_rep_out, int32_t *paw_rep_out, int32_t *paw_rest_out,
    char charge_model_out[64]);
#endif /* AIM_HAVE_HDF5 */

#endif /* AIM_H5_INTERNAL_H */
