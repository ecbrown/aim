/*
 * aim/h5.h — AIM HDF5 Format (aim_h5 v1.0, default .h5 / .aimh5) HDF5 container, libver, locking,
 * multi-molecule, /integrals, /approx_density, /aim & /aim/debug traced paths
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_H5_H
#define AIM_H5_H

#include "aim/basin.h"

#ifdef __cplusplus
extern "C" {
#endif

/* aim_h5 v1.0 HDF5 binary storage standard (CONVENTIONS.md Section 4.8).
 * aim_has_hdf5() returns 1 if libaim was compiled with HDF5 support, 0 otherwise.
 * aim_is_h5_file() checks HDF5 magic bytes and, when HDF5 is available, root attribute format="aim_h5".
 * When HDF5 is disabled, aim_wfx_to_h5 / aim_h5_to_wfx return AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_has_hdf5(void);
AIM_API int32_t aim_is_h5_file(const char *path);
AIM_API int32_t aim_wfx_to_h5(const char *wfx_path, const char *h5_path);
AIM_API int32_t aim_h5_to_wfx(const char *h5_path, const char *wfx_path);

/* HDF5 file-format compatibility bounds (H5Pset_libver_bounds). Default is (V110, V110) so files written on
 * HDF5 2.x remain readable by HDF5 >= 1.10 readers. */
typedef enum aim_h5_libver {
    AIM_H5_LIBVER_V18    = 1,
    AIM_H5_LIBVER_V110   = 2,
    AIM_H5_LIBVER_V112   = 3,
    AIM_H5_LIBVER_V114   = 4,
    AIM_H5_LIBVER_LATEST = 5
} aim_h5_libver;

AIM_API int32_t aim_h5_set_libver(int32_t low_bound, int32_t high_bound);
AIM_API int32_t aim_h5_get_libver(int32_t *low_bound_out, int32_t *high_bound_out);
AIM_API int32_t aim_h5_get_file_libver(
    const char *h5_path, int32_t *low_bound_out, int32_t *high_bound_out);

/* Process-wide recursive mutex serializing all libhdf5 access ("one thread access at a time"). */
AIM_API void aim_h5_io_lock(void);
AIM_API void aim_h5_io_unlock(void);

/* Multi-molecule calculation project containers (/project + /molecules/<mol_id>/...) alongside
 * "path/to/project.aimh5#mol_id" addressing accepted by aim_wfn_load_file, aim_wfx_4c_density_load_state,
 * and all aim_h5_* functions. */
AIM_API int32_t aim_h5_project_create(const char *h5_path, const char *project_title);
AIM_API int32_t aim_h5_molecule_count(const char *h5_path, int32_t *count_out);
AIM_API int32_t aim_h5_molecule_id(
    const char *h5_path, int32_t mol_index, int32_t id_capacity, char *mol_id_out);
AIM_API int32_t aim_h5_set_active_molecule(const char *h5_path, const char *mol_id);
AIM_API int32_t aim_h5_get_active_molecule(
    const char *h5_path, int32_t id_capacity, char *mol_id_out);
AIM_API int32_t aim_h5_add_wfx_molecule(
    const char *h5_path, const char *mol_id, const char *wfx_path);
AIM_API int32_t aim_h5_add_wfn_molecule(
    const char *h5_path, const char *mol_id, const aim_wfn *wfn, const char *title);
AIM_API int32_t aim_h5_extract_molecule_wfx(
    const char *h5_path, const char *mol_id, const char *wfx_out_path);
AIM_API aim_wfn *aim_h5_load_molecule(
    const char *h5_path, const char *mol_id, double *ortho_err_out, int32_t *status_out);
AIM_API int32_t aim_h5_run_all_molecules(
    aim_ctx *ctx, const char *h5_path, int32_t compute_iqa, int32_t populate_integrals,
    int32_t *n_done_out);

typedef struct aim_h5_int1e {
    const char   *basis_space;        /* "unrolled_primitives", "contracted_ao", "mo", "spinor" */
    const char   *provider;           /* nullable */
    int32_t       n_basis;
    double        core_energy_hartree; /* NAN if unset */
    const double *overlap;            /* nullable [n_basis * n_basis] */
    const double *kinetic;            /* nullable [n_basis * n_basis] */
    const double *nuclear_attraction; /* nullable [n_basis * n_basis] */
    const double *ecp;                /* nullable [n_basis * n_basis] */
    const double *core_hamiltonian;   /* nullable [n_basis * n_basis] */
    const double *fock;               /* nullable [n_basis * n_basis] */
    const double *multipole_origin;   /* nullable [3] bohr */
    const double *dipole;             /* nullable [3 * n_basis * n_basis] */
    const double *quadrupole;         /* nullable [6 * n_basis * n_basis] */
} aim_h5_int1e;

AIM_API int32_t aim_h5_write_int1e(const char *h5_path, const aim_h5_int1e *ints1e);
AIM_API int32_t aim_h5_read_core_energy(const char *h5_path, double *core_energy_out);
/* Query (out == NULL) or read a 1e integral tensor from /integrals/one_electron (or /integrals/relativistic
 * when matrix_name is "overlap_large", "overlap_small", or "linear_momentum_ls").
 * For 2D [N, N] matrices, *n_comp_out = 1, *n_row_out = N, *n_col_out = N; for 3D [C, R, K], *n_comp_out = C. */
AIM_API int32_t aim_h5_read_int1e_matrix(
    const char *h5_path,
    const char *matrix_name,
    int32_t *n_comp_out,
    int32_t *n_row_out,
    int32_t *n_col_out,
    size_t capacity,
    double *out);

AIM_API int32_t aim_h5_write_eri(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basis,
    double tau,
    int32_t as_sparse_coo,
    const double *eri_dense_chemist);
AIM_API int32_t aim_h5_write_eri_coo(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basis,
    int32_t symmetry_fold,
    double tau,
    aim_int n_nonzero,
    const int32_t *indices_pqrs_0based,
    const double *values_re,
    const double *values_im);
AIM_API int32_t aim_h5_write_cholesky_df(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basis,
    int32_t n_fit,
    double max_residual,
    const double *factors_re);
/* Reconstruct dense chemist [n_basis^4] ERI from "dense", "sparse_coo" (fold 1 or 8), or "cholesky_df".
 * Pass eri_out == NULL to query *n_basis_out. */
AIM_API int32_t aim_h5_read_eri_dense(
    const char *h5_path,
    int32_t *n_basis_out,
    size_t capacity,
    double *eri_out);

AIM_API int32_t aim_h5_write_aom(
    const char *h5_path,
    const char *basis_space,
    int32_t n_basins,
    int32_t n_orb,
    const double *aom_re,
    const double *aom_im);
AIM_API int32_t aim_h5_read_aom(
    const char *h5_path,
    int32_t *n_basins_out,
    int32_t *n_orb_out,
    int32_t *has_im_out,
    size_t capacity,
    double *aom_re_out,
    double *aom_im_out);

/* Compute exact analytical McMurchie-Davidson 1e (S, T, V_ne, H_core = T + V_ne, V_nn) and optional 2e
 * integrals (screened at tau, stored as dense or 8-fold sparse_coo) from wfn into /integrals of h5_path. */
AIM_API int32_t aim_h5_populate_md_integrals(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const char *h5_path,
    int32_t include_2e,
    int32_t as_sparse_coo,
    double tau);

/* -------------------------------------------------------------------------
 * 8b. aim_h5 v1.0 /aim Calculation Project Persistence & End-to-End Driver
 * ------------------------------------------------------------------------- */
typedef struct aim_h5_iqa_data {
    int32_t n_atoms;
    int32_t is_four_component;             /* 0 = NR/scalar IQA, 1 = 4c Dirac-Coulomb-(Gaunt/Breit) */
    const double *e_intra;                 /* [n_atoms], may be NULL */
    const double *e_inter_matrix;          /* [n_atoms * n_atoms], may be NULL */
    const double *v_coul_matrix;           /* [n_atoms * n_atoms], may be NULL */
    const double *v_xc_matrix;             /* [n_atoms * n_atoms], may be NULL */
    const double *v_gaunt_matrix;          /* [n_atoms * n_atoms], may be NULL */
    const double *v_breit_retard_matrix;   /* [n_atoms * n_atoms], may be NULL */
    const double *v_nuc_rep_matrix;        /* [n_atoms * n_atoms], may be NULL */
    const aim_4c_atom_iqa *atoms_4c;     /* [n_atoms], may be NULL */
    const aim_4c_iqa_report *report_4c;  /* may be NULL */
} aim_h5_iqa_data;

AIM_API int32_t aim_h5_write_topology(
    const char *h5_path,
    int32_t n_cps,
    const aim_cp *cps,
    const aim_cp_search_report *report_opt);

/* Pass cps_out == NULL to query *n_cps_out (and optionally *report_out). */
AIM_API int32_t aim_h5_read_topology(
    const char *h5_path,
    int32_t *n_cps_out,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report_out);

AIM_API int32_t aim_h5_write_basins(
    const char *h5_path,
    int32_t n_atoms,
    const aim_atom_result *atoms,
    const aim_basin_error *errors_opt,
    int32_t has_iqa);

/* Pass atoms_out == NULL to query *n_atoms_out (and optionally *has_iqa_out). */
AIM_API int32_t aim_h5_read_basins(
    const char *h5_path,
    int32_t *n_atoms_out,
    int32_t *has_iqa_out,
    int32_t max_atoms,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out);

AIM_API int32_t aim_h5_write_iqa(
    const char *h5_path,
    const aim_h5_iqa_data *iqa);

/* Read "e_intra" ([n_atoms, 1]) or any [n_atoms, n_atoms] IQA dataset from /aim/iqa.
 * Pass out == NULL to query *n_row_out and *n_col_out. */
AIM_API int32_t aim_h5_read_iqa_matrix(
    const char *h5_path,
    const char *name,
    int32_t *n_row_out,
    int32_t *n_col_out,
    size_t capacity,
    double *out);

/* IQA mode for aim_h5_run_project / aim_h5_run_all_molecules:
 *   AIM_H5_IQA_OFF  (0): skip IQA; compute topology, basins, approx_density & traced paths
 *   AIM_H5_IQA_ON   (1): require IQA; return AIM_ERR_UNSUPPORTED if pair density is unavailable
 *   AIM_H5_IQA_AUTO (2): compute 3D/4c IQA whenever supported; fall back to has_iqa=0 on AIM_ERR_UNSUPPORTED */
enum aim_h5_iqa_mode {
    AIM_H5_IQA_OFF  = 0,
    AIM_H5_IQA_ON   = 1,
    AIM_H5_IQA_AUTO = 2
};

/* Copy raw input WFX `in_wfx_path` (stripping any prior `<AIM ...>` result blocks and `<End of WFX File>`),
 * append `<AIM ...>` output blocks mirroring `/aim` and `/approx_density` from `h5_path` (supports `#mol_id`),
 * and terminate with `<End of WFX File>` into `out_wfx_path` (`in_wfx_path` and `out_wfx_path` may alias). */
AIM_API int32_t aim_wfx_augment_from_h5(
    const char *in_wfx_path, const char *h5_path, const char *out_wfx_path);

/* Load h5_path, run critical-point search + adaptive basin integration (with optional IQA) + optional
 * McMurchie-Davidson integral population (populate_integrals: 0=none, 1=1e, 2=1e+2e), and store results
 * in /aim and /integrals of h5_path. */
AIM_API int32_t aim_h5_run_project(
    aim_ctx *ctx,
    const char *h5_path,
    int32_t compute_iqa,
    int32_t populate_integrals,
    int32_t *n_cps_out,
    int32_t *n_atoms_out);

/* /approx_density ("cartoon") Becke multipole cubic-spline model & superlevel persistence merge tree */
AIM_API int32_t aim_h5_write_approx_density(
    const char *h5_path,
    const aim_multipole_approx_density *approx,
    const aim_multipole_approx_density_report *report_opt,
    int32_t n_cartoon_cps,
    const aim_cp *cartoon_cps_opt);

AIM_API aim_multipole_approx_density *aim_h5_load_approx_density(
    const char *h5_path,
    aim_multipole_approx_density_report *report_out_opt,
    int32_t *status_out);

AIM_API int32_t aim_h5_build_and_store_approx_density(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_multipole_approx_density_options *options_opt);

AIM_API int32_t aim_h5_write_persistence_tree(
    const char *h5_path,
    int32_t n_peaks,
    const aim_persistence_peak *peaks,
    const aim_persistence_report *report_opt);

AIM_API int32_t aim_h5_read_persistence_tree(
    const char *h5_path,
    int32_t *n_peaks_out,
    int32_t capacity,
    aim_persistence_peak *peaks_out,
    aim_persistence_report *report_out_opt);

/* /aim/debug traced gradient paths (BCP bond-path branches, RCP branches, & basin-flow debug rays) */
enum aim_h5_path_kind {
    AIM_H5_PATH_BOND_BRANCH    = 1, /* ascending grad(rho) branch from a (3,-1) BCP to a (3,-3) attractor */
    AIM_H5_PATH_RING_BRANCH    = 2, /* branch from a (3,+1) RCP */
    AIM_H5_PATH_BASIN_FLOW_RAY = 3, /* sampled basin-integration / steepest-ascent diagnostic ray */
    AIM_H5_PATH_CUSTOM_DEBUG   = 4  /* general solver/user diagnostic trajectory */
};

typedef struct aim_h5_traced_path_meta {
    int32_t path_kind;           /* enum aim_h5_path_kind */
    int32_t source_cp_index;     /* 0-based CP index (e.g. BCP index), or -1 */
    int32_t branch_sign;         /* -1 or +1 along principal eigenvector, or 0 */
    int32_t terminus_atom_index; /* 0-based nucleus/atom index reached, or -1 */
    int32_t terminus_cp_index;   /* 0-based attractor CP index reached, or -1 */
    int32_t n_points;            /* number of 3D vertices in this path */
    int32_t point_offset;        /* 0-based start offset into points_xyz[total_points * 3] */
    int32_t converged;           /* 1 if reached a listed attractor/terminus, else 0 */
    double  arc_length_bohr;     /* cumulative Euclidean polyline arc length in bohr */
    double  min_rho;             /* minimum density sampled along path */
    double  max_rho;             /* maximum density sampled along path */
} aim_h5_traced_path_meta;

AIM_API int32_t aim_h5_write_traced_paths(
    const char *h5_path,
    int32_t n_paths,
    const aim_h5_traced_path_meta *paths,
    int32_t total_points,
    const double *points_xyz,
    const double *points_rho_opt,
    const double *points_grad_norm_opt);

/* Pass paths_out == NULL to query *n_paths_out and *total_points_out. */
AIM_API int32_t aim_h5_read_traced_paths(
    const char *h5_path,
    int32_t *n_paths_out,
    int32_t *total_points_out,
    int32_t max_paths,
    aim_h5_traced_path_meta *paths_out,
    size_t max_points,
    double *points_xyz_out,
    double *points_rho_out_opt,
    double *points_grad_norm_out_opt);

#ifdef __cplusplus
}
#endif

#endif /* AIM_H5_H */
