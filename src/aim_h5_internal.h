/*
 * aim_h5_internal.h — Shared Private Helpers for aim_h5 v1.0 HDF5 Codec
 *
 * Copyright (C) 2026 Eric C. Brown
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
/* Read the topology using the count from the caller's sizing query. AIM_ERR_RANGE means the stored count changed. */
AIM_INTERNAL int32_t aim_h5_read_topology_checked(
    const char *h5_path, int32_t expected_n_cps, aim_cp *cps_out, aim_cp_search_report *report_out);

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
AIM_INTERNAL char *aim_h5_h5_get_str_scalar_alloc(hid_t loc, const char *name);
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
/* The /system/two_electron_approximation group, in the array layout of LSDalton or the scalar layout of BAGEL, PySCF
 * and PyBERTHA. Returns 1 when the group is present, which is the declaration whatever it holds (out->n_records >= 1),
 * and 0 when it is absent. */
AIM_INTERNAL int aim_h5_read_two_electron_approximation_group(hid_t g_sys, aim_two_electron_approximation *out);
/* The /system/xc_definition group (CONVENTIONS.md 4.11.14): 1 when it is present and read, 0 when it is absent, -1 when it is
 * present and malformed (a missing dataset, a count that disagrees with its arrays, a component past the limit). */
AIM_INTERNAL int aim_h5_read_xc_definition_group(hid_t g_sys, aim_ks_xc_definition *out);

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
/* The import record of the /system group g_sys: 1 with *present 0 when there is none, 1 with *present 1 and the record, 0 for a group that
 * does not read as the record. */
AIM_INTERNAL int aim_h5_get_import_record(hid_t g_sys, aim_import_record *rec, int *present);
AIM_INTERNAL hid_t   aim_h5_open_mol_subgroup_ro_locked(
    const char *h5_spec, const char *subgroup,
    hid_t *fid_out, hid_t *mol_out, int *close_mol_out, int32_t *status_out);
AIM_INTERNAL hid_t   aim_h5_open_mol_subgroup_rw_locked(
    const char *h5_spec, const char *subgroup,
    hid_t *fid_out, hid_t *mol_out, int *close_mol_out, int32_t *status_out);
AIM_INTERNAL void    aim_h5_close_mol_handles(
    hid_t fid, hid_t mol, int close_mol, hid_t sub);
AIM_INTERNAL int32_t aim_h5_write_bie_status(
    const char *h5_path, const char *status, const char *reason);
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

/* ---- The symmetry of a density on a grid (src/aim_grid_sym.c): the space group of a periodic cell, the point group of an
 * isolated box. One search from one seed per orbit of seeds, one ascent per orbit of quadrature points. ---- */
typedef struct aim_gsym aim_gsym;

typedef struct aim_gsym_field {
    int32_t       periodic;      /* 1: a cell that wraps; 0: a box with edges */
    int32_t       mesh[3];       /* data points per axis */
    const double *rho;           /* [n0 n1 n2], index (i0 n1 + i1) n2 + i2 */
    double        origin[3];     /* the position of data point (0, 0, 0) */
    double        span[9];       /* rows: the lattice vectors of the cell, or the (mesh - 1) steps of the box */
    double        max_rho;
    int32_t       n_atoms;
    const double *atom_xyz;      /* [3 n_atoms] */
    const double *atom_charge;   /* [n_atoms], what must agree for two atoms to be equivalent (NULL: all alike) */
} aim_gsym_field;

typedef struct aim_gsym_report {
    int32_t mode;                /* AIM_SYM_MODE_* */
    int32_t n_found;             /* operations of the nuclear frame (space group modulo the lattice, or point group) */
    int32_t n_grid;              /* ... that map the data grid onto itself (signed permutations of the axes, whole node shifts) */
    int32_t n_state;             /* ... under which the density array is invariant: the group the grid certifies */
    int32_t n_used;              /* operations the run uses for its seeds and their images: n_state, or 1 (report, off, a failed check) */
    int32_t n_sites;             /* ... that take the attractors onto attractors */
    int32_t n_quad;              /* operations in use on the last quadrature level (the sample lattice is closed under them) */
    int32_t verified;            /* images of the critical points found from representative seeds were critical points: -1 not run, 0 failed */
    char    label[16];
    char    note[256];
    double  state_tol;
    double  state_residual;      /* worst relative residual of the density array under an operation in use */
    double  rejected_residual;   /* smallest among the operations that failed (0: none) */
    int64_t seeds_visited;       /* critical-point seeds the stages offer */
    int64_t seeds_run;           /* ... that were searched from */
    int64_t samples_total;       /* quadrature samples of all levels */
    int64_t samples_classified;  /* ... whose basin was found by an ascent of the gradient */
} aim_gsym_report;

AIM_INTERNAL aim_gsym *aim_gsym_create(const aim_ctx *ctx, const aim_gsym_field *fld, aim_gsym_report *rep);
AIM_INTERNAL void      aim_gsym_destroy(aim_gsym *g);
AIM_INTERNAL int32_t   aim_gsym_n_ops(const aim_gsym *g);
/* the image of a position under operation op (into the cell when it is periodic) */
AIM_INTERNAL void      aim_gsym_apply(const aim_gsym *g, int32_t op, const double x[3], double out[3]);
/* 1 when x is an image of a seed visited before (skip it); otherwise records its orbit and returns 0 */
AIM_INTERNAL int       aim_gsym_seed_visit(aim_gsym *g, const double x[3]);
/* keep the operations that take the n_sites sites onto sites within tol (closed to a group); returns how many remain */
AIM_INTERNAL int32_t   aim_gsym_set_sites(aim_gsym *g, int32_t n_sites, const double *xyz, double tol);
AIM_INTERNAL int32_t   aim_gsym_site_image(const aim_gsym *g, int32_t op, int32_t site);
/* representatives of the 8 m0 m1 m2 samples of the cell-wise Gauss rule under the operations that keep the sites and the
 * sample lattice of mesh m: rep[q] is the smallest sample of the orbit of q, opx[q] the operation that takes it to q */
AIM_INTERNAL int      aim_h5_solid_write_gsym_report(hid_t g, const aim_gsym_report *r);
/* The route record of a density-grid run (/aim/route, and a pointer next to the populations in /aim/basins): both grid routes are
 * experimental in aim 0.0.2 (B18, B19) and a run says so. The driver calls it at every exit that leaves results, with the
 * unmet criteria of B18 (NULL or "" for a route that can return AIM_OK) and what it needs to measure the evaluator against the
 * stored samples at the eight nodes around each nucleus: the grid (samples, mesh, the position of node (0,0,0), the step
 * vectors as rows and the inverse matrix of the steps, periodic or with edges), the nuclei, and the evaluator it uses. */
typedef int32_t (*aim_route_eval_fn)(const void *field, const double xyz[3], double *rho);
/* research_grade written by a density-grid run: the claim that its populations are a qualified result. It is 0 while both routes are
 * experimental (B18, B19), whatever their quadrature did (a converged run of the periodic route still returns AIM_ERR_CONVERGE);
 * quadrature_converged keeps what the quadrature itself established. A later release lifts it with the label. */
#define AIM_GRID_ROUTE_RESEARCH_GRADE 0
AIM_INTERNAL int32_t aim_h5_solid_write_route(
    const char *h5_path, const char *route, const char *unmet,
    const int32_t mesh[3], const double *samples, int periodic, const double origin[3], const double step[9],
    const double inv_step[9], size_t n_atoms, const double *centers, aim_route_eval_fn eval, const void *field,
    double grid_minus_count, double count_tolerance);
AIM_INTERNAL int32_t   aim_gsym_sample_orbits(
    aim_ctx *ctx, const aim_gsym *g, const int32_t m[3], int64_t *rep, uint8_t *opx, int64_t *n_reps, int32_t *n_ops_out);
#endif /* AIM_HAVE_HDF5 */

#endif /* AIM_H5_INTERNAL_H */
