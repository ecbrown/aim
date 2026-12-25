/*
 * aim/h5.h — AIM HDF5 Format (aim_h5 v1.0, default .h5 / .aimh5) HDF5 container, libver, locking,
 * multi-molecule, /integrals, /approx_density, /aim & /aim/debug traced paths
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_H5_H
#define AIM_H5_H

#include "aim/basin.h"
#include "aim/diagnostics.h"
#include "aim/ks_dft.h"

#ifdef __cplusplus
extern "C" {
#endif

/* aim_h5 v1.0 HDF5 binary storage standard (CONVENTIONS.md Section 4.8).
 * aim_has_hdf5() returns 1 if libaim was compiled with HDF5 support, 0 otherwise.
 * aim_is_h5_file() checks HDF5 magic bytes and, when HDF5 is available, root attribute format="aim_h5".
 * When HDF5 is disabled, aim_wfx_to_h5 / aim_h5_to_wfx return AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_has_hdf5(void);
AIM_API int32_t aim_is_h5_file(const char *path);
/* Import a WFX, a classic or Wide .wfn, or a Molden file (CONVENTIONS.md, "Molden Import and Its Convention Guard"; the container then
 * holds /system/import_record) into an AIM-H5 container. */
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
/* Load a selected density-only native MADNESS MRA snapshot from /fields/native_mra. The returned immutable handle
 * owns its coefficients and must be released with aim_native_mra_density_destroy. state_id must match the sole
 * selected, solved, converged record. AIM_ERR_UNSUPPORTED means the schema or a declared physical capability is not
 * supported; AIM_ERR_PARSE means the recorded tree or metadata is malformed. Without HDF5 this returns unsupported. */
AIM_API aim_native_mra_density *aim_h5_load_native_mra_density(
    const char *h5_path, int64_t state_id, int32_t *status_out);
AIM_API int32_t aim_h5_run_all_molecules(
    aim_ctx *ctx, const char *h5_path, int32_t compute_bie, int32_t populate_integrals,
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
/* Optional producer total in /system/energy_hartree. This value alone does
 * not identify the Hamiltonian or selected state of an AIM decomposition. */
AIM_API int32_t aim_h5_read_source_energy(const char *h5_path, double *energy_out);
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

/* The status of the AOM-derived outputs that a result file holds (AIM_AOM_STATUS, include/aim/observables.h): one entry per
 * quantity group present: "aom_matrices" (the AOM, /aim/localization/aom and /integrals/atomic_overlap), "localization"
 * (lambda, percent_loc, variance, AOM quadrupoles), "delocalization" (delta, deloc_total), "xc_pairs" (V_xc(A,B)),
 * "aromaticity" (the ring indices), "basin_lambda" (/aim/basins/lambda_loc where it is not NaN) and "four_component_aom"
 * (/aim/bie/4c_lambda_loc and 4c_delta_ab). The status is the string attribute "status" of each dataset, written by whatever
 * wrote the dataset; for a file that does not record it, recorded is 0 and status is that of the library that reads the file.
 * groups_out may be NULL (only *n_groups_out is set); more groups than max_groups are counted, not stored. A file without
 * AOM-derived outputs gives AIM_OK and no groups. AIM_ERR_UNSUPPORTED without HDF5. */
#define AIM_H5_AOM_STATUS_MAX 16
typedef struct aim_h5_aom_status_group {
    char    name[32];       /* the quantity group */
    char    status[96];     /* the status that the file records for it */
    char    datasets[256];  /* the datasets it covers, comma separated, as paths below the molecule group */
    int32_t recorded;       /* 1: the file carries the status attribute; 0: it does not */
} aim_h5_aom_status_group;
AIM_API int32_t aim_h5_read_aom_status(
    const char *h5_path,
    int32_t max_groups,
    aim_h5_aom_status_group *groups_out,
    int32_t *n_groups_out);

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
typedef struct aim_h5_bie_data {
    int32_t n_atoms;
    int32_t is_four_component;             /* 0 = NR/scalar BIE, 1 = 4c Dirac-Coulomb-(Gaunt/Breit) */
    const double *e_intra;                 /* [n_atoms], may be NULL */
    const double *e_inter_matrix;          /* [n_atoms * n_atoms], may be NULL */
    const double *v_coul_matrix;           /* [n_atoms * n_atoms], may be NULL */
    const double *v_xc_matrix;             /* [n_atoms * n_atoms], may be NULL */
    const double *v_gaunt_matrix;          /* [n_atoms * n_atoms], may be NULL */
    const double *v_breit_retard_matrix;   /* [n_atoms * n_atoms], may be NULL */
    const double *v_nuc_rep_matrix;        /* [n_atoms * n_atoms], may be NULL */
    const aim_4c_atom_bie *atoms_4c;     /* [n_atoms], may be NULL */
    const aim_4c_bie_report *report_4c;  /* may be NULL */
} aim_h5_bie_data;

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
    int32_t has_bie);

/* Pass NULL for both arrays to query *n_atoms_out (and optionally *has_bie_out).
 * Each requested array must have at least max_atoms entries. */
AIM_API int32_t aim_h5_read_basins(
    const char *h5_path,
    int32_t *n_atoms_out,
    int32_t *has_bie_out,
    int32_t max_atoms,
    aim_atom_result *atoms_out,
    aim_basin_error *errors_out);
/* Integration telemetry for the stored basin table: 1 for the spinor
 * integrator, 0 for scalar. AIM_ERR_UNSUPPORTED when no flag was recorded. */
AIM_API int32_t aim_h5_read_spinor_basin_flag(const char *h5_path, int32_t *spinor_out);
/* Read the basin table's errors_present flag. An unmarked older table
 * returns AIM_ERR_UNSUPPORTED. */
AIM_API int32_t aim_h5_read_basin_errors_present(const char *h5_path, int32_t *present_out);

/* Source operator selected for the stored four-component basin energy.
 * Returns exactly one of AIM_4C_BIE_COULOMB, AIM_4C_BIE_GAUNT, AIM_4C_BIE_BREIT.
 * AIM_ERR_UNSUPPORTED indicates that no operator was recorded. */
AIM_API int32_t aim_h5_read_4c_energy_operator(const char *h5_path, uint32_t *operator_out);
/* Stored readback for the separately named `punctured_maxwell_field` result. Molecular channel sums and
 * successive-rule differences follow the order below; differences are diagnostics, not certified error bounds.
 * `native_status` is 1 when host and AIM term records are bound and compared, 0 when no host record is present.
 * This record is unavailable when only the partition token was roundtripped without the HDF5 field subgroup. */
enum aim_h5_4c_field_channel {
    AIM_H5_4C_FIELD_N = 0,
    AIM_H5_4C_FIELD_T_DIRAC_SIGNED,
    AIM_H5_4C_FIELD_VNE_ENDPOINT,
    AIM_H5_4C_FIELD_VNE_FIELD,
    AIM_H5_4C_FIELD_C_ENDPOINT,
    AIM_H5_4C_FIELD_C_VOLUME,
    AIM_H5_4C_FIELD_G_ENDPOINT,
    AIM_H5_4C_FIELD_G_VOLUME,
    AIM_H5_4C_FIELD_R_ENDPOINT,
    AIM_H5_4C_FIELD_R_VOLUME,
    AIM_H5_4C_FIELD_B_ENDPOINT,
    AIM_H5_4C_FIELD_B_VOLUME,
    AIM_H5_4C_FIELD_VALUE_COUNT
};
/* Region channels follow the molecular order above. Dipoles are electronic and relative to the owning nucleus.
 * V_ne_endpoint is the electronic source integral. The reciprocal nuclear half is checked separately. */
typedef struct aim_h5_4c_field_region {
    int32_t atom_index;
    double value[AIM_H5_4C_FIELD_VALUE_COUNT];
    double error[AIM_H5_4C_FIELD_VALUE_COUNT];
    double V_nn_field, V_nn_error;
    double V_BIE, E_BIE;
    double dipole[3], dipole_error[3];
} aim_h5_4c_field_region;
enum aim_h5_4c_field_estimator {
    AIM_H5_4C_FIELD_ESTIMATE_RADIAL = 0,
    AIM_H5_4C_FIELD_ESTIMATE_ANGULAR,
    AIM_H5_4C_FIELD_ESTIMATE_TRAJECTORY,
    AIM_H5_4C_FIELD_ESTIMATE_OUTER,
    AIM_H5_4C_FIELD_ESTIMATE_COUNT
};
enum aim_h5_4c_field_region_metadata {
    AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW = 1u << 0,
    AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN = 1u << 1,
    AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP = 1u << 2,
    AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR = 1u << 3,
    AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR = 1u << 4,
    AIM_H5_4C_FIELD_REGION_HAS_TRAJECTORY_ERROR = 1u << 5,
    AIM_H5_4C_FIELD_REGION_HAS_OUTER_ERROR = 1u << 6,
    AIM_H5_4C_FIELD_REGION_HAS_CONVERGENCE = 1u << 7
};
enum aim_h5_4c_field_region_convergence {
    AIM_H5_4C_FIELD_REGION_UNAVAILABLE = 0,
    AIM_H5_4C_FIELD_REGION_CONVERGED,
    AIM_H5_4C_FIELD_REGION_UNCONVERGED,
    AIM_H5_4C_FIELD_REGION_INACTIVE,
    AIM_H5_4C_FIELD_REGION_FAILED
};
/* The fixed-region v0.0.4 reader can synthesize the embedded `field` row and
 * basin-row/origin fields for older one- and two-region records. Fields whose
 * metadata was not stored there are marked absent and filled with NaN or -1.
 * General adaptive records store one detail per basin-table row. The four
 * estimator arrays are raw numerical estimates; they are not certified bounds.
 * For a converged adaptive region, n_unconverged counts local radial panels
 * that reached their local depth budget while the summed estimates met the
 * region tolerance. Unresolved accepted ownership forbids convergence. */
typedef struct aim_h5_4c_adaptive_region {
    aim_h5_4c_field_region field;
    int32_t basin_row_index, host_basin, active_region;
    int32_t representative_region_index, symmetry_operation_index;
    int32_t convergence_status, n_unconverged, radial_order, angular_points;
    int64_t n_points;
    uint32_t metadata_flags;
    double dipole_origin[3], symmetry_R[9];
    double estimator_error[AIM_H5_4C_FIELD_ESTIMATE_COUNT][AIM_H5_4C_FIELD_VALUE_COUNT];
    double estimator_V_nn_error[AIM_H5_4C_FIELD_ESTIMATE_COUNT];
    double estimator_dipole_error[AIM_H5_4C_FIELD_ESTIMATE_COUNT][3];
} aim_h5_4c_adaptive_region;
typedef struct aim_h5_4c_field_record {
    uint32_t operator_flag;
    char operator_name[32];
    char kinetic[64];
    char kinetic_convention[64];
    char density_kind[64];
    char method[96];
    char error_estimate_method[128];
    char aom_status[32];
    char aom_reason[128];
    char regional_K2_status[32];
    char J0_selector_M1_status[32];
    char selector_effective_id[32];
    char selector_representation_id[32];
    int32_t selector_registry_marks[5];
    int32_t selector_marks_met;
    int32_t selected_wfx_state, source_root, source_symmetry;
    int32_t closure_verified, error_estimate_certified;
    int32_t radial_order, angular_points, spherical_radial;
    int32_t native_status, native_state_matches;
    int64_t n_points;
    double electron_count, rdm_trace;
    double reference_N, reference_T_dirac, reference_V_ne, reference_dipole[3];
    double reference_E_coulomb, reference_E_dcg, reference_E_dcb;
    double field_E_coulomb, field_E_dcg, field_E_dcb;
    double value[AIM_H5_4C_FIELD_VALUE_COUNT];
    double error[AIM_H5_4C_FIELD_VALUE_COUNT];
    /* Term order: one-electron, nuclear repulsion, two-electron, small-small model. No-manifest records are NaN. */
    double native_host_terms[4], native_aim_terms[4], native_host_minus_aim[4];
    /* The legacy one-region method uses the molecular reference dipole translated to the nucleus (dipole_integrated=0).
     * For two legacy regions the first is integrated and the second is its reflection.
     * The plane residuals are sampled diagnostics, not global bounds.
     * The plane, exterior, reciprocal-endpoint and manifest-total fields
     * are NaN when reading the original single-centre method. */
    int32_t n_regions, dipole_integrated;
    double V_nn_field, V_nn_error, reference_V_nn;
    double plane_max_abs_grad, plane_max_abs_flux, orbital_tolerance;
    double representative_V_nn_beyond_8_bohr, representative_V_ne_symmetric_endpoint;
    double native_host_total;
    /* The inline pair is a complete region payload only when n_regions <= 2.
     * For a general adaptive record, n_regions is authoritative, this legacy
     * pair is NaN, and aim_h5_read_4c_field_regions returns the full table. */
    aim_h5_4c_field_region region[2];
} aim_h5_4c_field_record;
AIM_API int32_t aim_h5_read_4c_field_record(const char *h5_path, aim_h5_4c_field_record *out);
/* Pass regions_out == NULL and capacity == 0 to query n_regions_out. If the
 * supplied capacity is short, return AIM_ERR_RANGE and report the required
 * count without writing the output array. One- and two-region legacy records
 * are exposed with unavailable modern estimator/symmetry metadata. Returns
 * AIM_ERR_UNSUPPORTED when the named field subgroup is absent and AIM_ERR_PARSE
 * when its schema or basin-row mapping is incomplete or inconsistent. */
AIM_API int32_t aim_h5_read_4c_field_regions(
    const char *h5_path, int32_t capacity, aim_h5_4c_adaptive_region *regions_out,
    int32_t *n_regions_out);
/* Native host operator record of a 4c BIE project (/aim/bie/4c_native_*, 4c_*_E_native). status 1:
 * AIM evaluated the operator the host SCF used; 0: the host gave no operator description; -1: its
 * model cannot be reproduced (reason names the cause). term_* follow aim_4c_bie_report.native_term_*.
 * AIM_ERR_UNSUPPORTED when the project has no native record. */
typedef struct aim_h5_4c_native_record {
    int32_t status;
    char    op[48];
    char    reason[64];
    double  host_total;
    double  sum_E_native;
    double  ref_E_native;
    double  native_minus_host;
    double  term_aim[4];
    double  term_host[4];
    int32_t state_matches;
    char    unevaluated[96];
} aim_h5_4c_native_record;
AIM_API int32_t aim_h5_read_4c_native(const char *h5_path, aim_h5_4c_native_record *out);

/* Host energy manifest (/system/native_energy_terms, AIM-WFX-3.0 <AIM Native Energy Terms>):
 * the host's complete decomposition of its total energy for the named state, any number of terms with names of any
 * length. Everything in the struct is owned by it: release it with aim_native_energy_terms_free (after a successful
 * read; a failed read leaves nothing to free). state and identity are the STATE and IDENTITY lines whole, "" when the
 * manifest has none. */
typedef struct aim_native_energy_terms {
    int32_t n_terms;
    char   *state;
    char   *identity;
    char  **names;
    double *values;
} aim_native_energy_terms;
AIM_API int32_t aim_h5_read_native_energy_terms(const char *h5_path, aim_native_energy_terms *out);

/* The functional definition of a Kohn-Sham state (`<AIM Exchange-Correlation Functional Definition>`,
 * /system/xc_definition; CONVENTIONS.md 4.11.14, aim/ks_dft.h). AIM_ERR_UNSUPPORTED when the file has none (or a build
 * without HDF5), AIM_ERR_PARSE when the group is present and malformed. */
AIM_API int32_t aim_h5_read_xc_definition(const char *h5_path, aim_ks_xc_definition *out);
AIM_API void aim_native_energy_terms_free(aim_native_energy_terms *terms);

/* A two-electron approximation a host solved with and declared: density fitting (DF), PARI, MOPARI, FMM, a long-range
 * variant, ADMM, ... AIM evaluates the two-electron energy with exact integrals, so its comparison with a host that
 * approximated it is not a comparison of equals (CONVENTIONS.md 4.4). AIM-WFX-3.0 <AIM Two-Electron Approximation>:
 * one block per approximated component, absent for an exact operator; each block is lines of KEY value, with COMPONENT
 * (COULOMB or EXCHANGE, optional), METHOD, AUXILIARY_BASIS (alias AUX_BASIS: the distinct names of the auxiliary sets,
 * comma separated, or NONE) and ROBUST (1 for a Coulomb-metric fit, 0 for ADMM and FMM); unknown keys are ignored.
 * AIM-H5 /system/two_electron_approximation: n_records, component, method, auxiliary_basis, robust as arrays (LSDalton,
 * and what AIM writes), or method, aux_basis and robust as scalars (BAGEL, PySCF, PyBERTHA); both are read.
 * The declaration is the presence of a block or of the group, whatever it holds: a block with no METHOD, unknown keys
 * or a METHOD of NONE still declares an approximation, so that nothing declared is ever read as exact. Fields the
 * record lacks read as empty (robust -1); the first AIM_TWO_ELECTRON_APPROX_MAX records are returned, n_records
 * counts all of them. AIM_ERR_UNSUPPORTED when the file declares none (an exact operator, or a file written before the
 * record existed). */
#define AIM_TWO_ELECTRON_APPROX_MAX 8
typedef struct aim_two_electron_approximation {
    int32_t n_records;
    char    component[AIM_TWO_ELECTRON_APPROX_MAX][16];
    char    method[AIM_TWO_ELECTRON_APPROX_MAX][32];
    char    auxiliary_basis[AIM_TWO_ELECTRON_APPROX_MAX][96];
    int32_t robust[AIM_TWO_ELECTRON_APPROX_MAX];
} aim_two_electron_approximation;
AIM_API int32_t aim_h5_read_two_electron_approximation(const char *h5_path, aim_two_electron_approximation *out);

/* The one-electron operator a host solved with when it is not the nonrelativistic kinetic energy plus nuclear attraction,
 * named by what the SCF used, which a Hamiltonian label cannot do: a "2C-X2C" label covers the one-electron decoupling
 * of the whole molecule, atom-local corrections added to the nonrelativistic molecular Hamiltonian, and the different
 * screenings of the spin-orbit term, which are different operators (CONVENTIONS.md 4.11.15). AIM-WFX-3.0 <AIM One-Electron
 * Operator>, a block of lines of KEY value; AIM-H5 /system/one_electron_operator, the validated body as a string scalar.
 * Version 1 has the keys VERSION (1), KIND (X2C_ONE_ELECTRON), DECOUPLING (FULL, ALH, ALU, DLH, DLU or FOCK),
 * GLOBAL_PICTURE_CHANGE (1 only when one global pair of picture-change matrices reproduces the operator: never for an
 * atom-local decoupling), SPIN_ORBIT_SCREENING (NONE, SNSO_BOETTGER, SNSO_DC, SNSO_DCB or SNSO_ROW_DEP_DCB),
 * NUCLEAR_MODEL (POINT or GAUSSIAN), C_AU, REST_MASS_SUBTRACTED, TWO_ELECTRON_OPERATOR (NONRELATIVISTIC_COULOMB),
 * TWO_ELECTRON_PICTURE_CHANGE (NONE), OPERATOR_MATCH (HOST_DECLARED) and COMPLETE (0 or 1), and optionally MATRIX_BASIS_ID
 * and MATRIX_FORM, which name an exported operator matrix. A key outside the list, a value outside its vocabulary or a
 * key given twice makes the file unreadable (AIM_ERR_PARSE), because a skipped record reads as an operator the host never
 * described. AIM does not evaluate this operator: it names it in the audit and leaves the one-electron term unresolved.
 * AIM_ERR_UNSUPPORTED when the container declares none. */
typedef struct aim_one_electron_operator {
    int32_t version;
    char    kind[32];
    char    decoupling[16];
    int32_t global_picture_change;
    char    spin_orbit_screening[24];
    char    nuclear_model[16];
    double  c_au;
    int32_t rest_mass_subtracted;
    char    two_electron_operator[40];
    char    two_electron_picture_change[16];
    char    matrix_basis_id[64];  /* empty when no operator matrix is named */
    char    matrix_form[48];      /* empty when no operator matrix is named */
    char    operator_match[24];
    int32_t complete;
} aim_one_electron_operator;
AIM_API int32_t aim_h5_read_one_electron_operator(const char *h5_path, aim_one_electron_operator *out);

/* The quantum species of a multicomponent state (/multicomponent, from <Non-BO Quantum Species>): their number. A state
 * with species has a total energy that includes the species' own terms and their coupling with the electrons, which the
 * electronic energies of AIM (the molecular terms, the basin energies) do not contain, so no energy comparison with a
 * host's total is meaningful until the multicomponent operator is consumed. AIM_ERR_UNSUPPORTED when the container
 * holds no species (an electronic-only state). */
AIM_API int32_t aim_h5_read_species_count(const char *h5_path, int32_t *n_species_out);

/* The record of a foreign-format import that a container holds (/system/import_record: the Molden reader, CONVENTIONS.md,
 * "Molden Import and Its Convention Guard"): AIM_OK with out->present 1 for a container made from such a file, with present 0
 * for any other (an absent record says nothing), AIM_ERR_PARSE for a group that does not read as the record, AIM_ERR_UNSUPPORTED
 * without HDF5, AIM_ERR_IO for a container that cannot be opened. */
AIM_API int32_t aim_h5_read_import_record(const char *h5_path, aim_import_record *out);

/* The theory stamp (CONVENTIONS.md 4.13): the cell of a state in the coordinate space of the theory and the chain of limits
 * and approximations by which the state is reached from the full theory, the Dirac-Maxwell L_chem with the selector
 * Gamma_MC^rel. Both are made from the records the host wrote into the state and from nothing else: presence is read, never a
 * default of a converter, and never, for the terms, the Hamiltonian label. aim_theory_records is that evidence, read from a
 * container by aim_h5_read_theory_records (the container of a WFX or a JSON file is made by aim_wfx_to_h5 or
 * aim_json_import_to_h5 first). A field that a record would fill reads -1, 0 or "" when the record is absent, as its comment
 * says. aim_theory_cell_classify turns the evidence into the stamp and is a pure function of it, so that a state of a corner
 * that no fixture reaches can be classified from a hand-written record set.
 *
 * The stamp has the coordinates corner (rho, gamma_mc, j0, gamma_mc_rel: the field that the theory designates for the state,
 * from its picture and species; the basins of Gamma_MC and Gamma_MC^rel are integrated by `aim mc`, which writes no run
 * record, and `aim run --selector` refuses them by policy, so that a run partitions on rho or J0_space, which `partition`
 * records), picture (nonrel, pauli_2c, x2c_2c, dirac_4c, other), terms, species,
 * pair_density, time and method. Every coordinate or term that no record states is "unrecorded" or is listed in
 * `unrecorded`. partition (the field that the run of the state used, "unrun" for a container with no run), bie (the run's
 * basin-energy status), producer and evidence travel with it. The chain has one step per limit, in the fixed order nuclei,
 * c, picture, ops, twoe, qed, pair, time, basis. AIM_ERR_UNSUPPORTED from a build without HDF5. */
#define AIM_THEORY_SPECIES_MAX 8
typedef struct aim_theory_records {
    int32_t readable;                 /* 1: a container was read; 0: every other field is zero or empty */
    int32_t has_four_component_flag;  /* /system/is_four_component exists (written by aim from the orbitals) */
    int32_t is_four_component;
    int32_t has_spinor_flag;          /* /system/is_spinor exists */
    int32_t is_spinor;
    char    producer[64];             /* the host named by <AIM Extended WFX Version>, else /metadata/producer unless it is the converter ("libaim"); "" when neither */
    char    hamiltonian[48];          /* /system/relativistic_hamiltonian, "" when absent */
    char    model[96];                /* /system/model, "" when absent or empty */
    char    method[96];               /* the method of the selected state of the state catalog (AIM Method), "" when none */
    int32_t n_electrons;              /* /system/n_electrons, -1 when absent */
    double  c_au;                     /* /system/c_au, 0 when absent */
    int32_t c_declared;               /* -1 not known (an AIM-H5 declares its c by its format), 0 the WFX text it holds declares none, 1 it does */
    int32_t has_gaussian_basis;       /* /basis/electronic_scalar or /basis/electronic_large holds primitives */
    int32_t n_primitives;             /* their number, 0 when none */
    int32_t has_integral_classes;     /* /system/two_electron_integral_classes */
    int32_t integral_classes[4];      /* LL, SL, SS, GT */
    int32_t native4c_gaunt;           /* <AIM Native 4C Operator Metadata>: -1 absent, else GAUNT_INCLUDED 0 or 1 */
    int32_t native4c_retardation;     /* -1 absent, else RETARDATION_INCLUDED 0 or 1 */
    int32_t has_one_electron_operator;/* /system/one_electron_operator (4.11.15) */
    int32_t x2c_bare_coulomb;         /* its TWO_ELECTRON_OPERATOR is NONRELATIVISTIC_COULOMB */
    int32_t has_native_terms;         /* /system/native_energy_terms */
    int32_t native_two_electron;      /* the manifest lists a two_electron term */
    int32_t has_two_electron_approximation; /* /system/two_electron_approximation, whatever it holds */
    char    approximation_method[32]; /* its first METHOD, "" when it states none */
    int32_t has_xc_definition;        /* /system/xc_definition (4.11.14) */
    char    xc_name[64];
    char    nuclear_model[16];        /* /geometry/nuclear_charge_model, else the X2C record's NUCLEAR_MODEL: "", POINT or GAUSSIAN */
    int32_t has_field_record;         /* /fields/has_ext_field_frame: an <External Electromagnetic Fields> record exists */
    double  efield_norm;              /* |E| of that record, hartree atomic units */
    double  bfield_norm;              /* |B| of that record */
    int32_t london_giao;              /* /fields/london_giao */
    int32_t pair_unavailable;         /* /system/pair_density_unavailable is 1: the host's records declare no pair density */
    char    xc_functional[48];        /* /system/xc_functional, the <AIM Exchange-Correlation Functional> label; "" when absent */
    int32_t has_core_potential;       /* 1: an ECP (an <EDF> core density, an ECP label); 2: a pseudopotential (/geometry/potential_family); 0: none recorded */
    char    rank1_kind[48];           /* density kind of the rank-one coverage of the selected state, "" when none */
    char    rank2_status[24];         /* status of its electron-electron rank-two coverage, "" when it has none */
    char    rank2_kind[48];           /* the density kind of that coverage (HF_DETERMINANT, CI_UNRELAXED, SCF, ...), "" when it has none */
    int32_t rank2_reconstruction;     /* -1 no record, else full_space_reconstruction_supported of its pair block */
    int32_t active_orbitals;          /* the orbitals of the active space of the selected state, -1 when no record states it: the child of its active-to-parent map, else n_active of the four-component pair block */
    int32_t full_orbitals;            /* the orbitals of the space that it lies in (the parent of the map, else n_spinors), -1 when no record states it */
    int32_t active_electrons;         /* the electrons that are active, -1 when no record states it: the active particles of the record of the electrons */
    int32_t species_mixed_pair;       /* a quantum species carries an electron-nucleus pair 2-RDM */
    int32_t n_species;                /* quantum species besides the electrons (/multicomponent) */
    char    species_symbol[AIM_THEORY_SPECIES_MAX][16];
    double  species_mass_me[AIM_THEORY_SPECIES_MAX]; /* in units of the electron mass */
    char    species_statistics[AIM_THEORY_SPECIES_MAX][12]; /* FERMION or BOSON as recorded, "" when none */
    /* the record of the active space of each quantum species, /system/species_active_spaces (HOST_SYNC_SPEC.md): the orbitals of
     * its whole space and of its active space, its particles and the particles that are active, in the units in which the
     * host counts its orbitals. -1 when the container has no record of the species. The entry of the electrons is read into
     * active_orbitals, full_orbitals and active_electrons. */
    int32_t species_orbitals[AIM_THEORY_SPECIES_MAX];
    int32_t species_active_orbitals[AIM_THEORY_SPECIES_MAX];
    int32_t species_particles[AIM_THEORY_SPECIES_MAX];
    int32_t species_active_particles[AIM_THEORY_SPECIES_MAX];
    int32_t has_velocities;           /* /geometry/nuclear_velocities_au exists */
    int32_t has_frames;               /* /trajectory/has_frames is 1 */
    double  time_au;                  /* /trajectory/time_au, 0 when absent */
    int32_t time_step_index;          /* /trajectory/time_step_index, 0 when absent */
    int32_t has_run;                  /* /aim/status is not "pending": aim ran this container */
    char    selector[32];             /* /aim/selector/effective_id of the run, "" when it has none */
    char    run_status[24];           /* /aim/status: "completed", "refused", ... */
    char    bie_status[32];           /* /aim/bie_status, "" when none */
    char    import_source[24];        /* /system/import_record/source_format ("molden"), "" when the container is no import */
    int32_t import_declared_determinant; /* /system/import_record/declared_determinant: the caller declared the state one Hartree-Fock determinant */
} aim_theory_records;

typedef struct aim_theory_cell {
    int32_t version;                  /* 1 */
    char    corner[16];
    char    picture[16];
    char    terms[192];               /* the terms recorded present, comma separated, some with a :qualifier; "none" */
    char    species[320];             /* symbol:mass_me:statistics, comma separated, electrons first */
    char    pair_density[64];         /* the class, then an optional :qualifier */
    char    time[24];
    char    method[96];
    char    unrecorded[256];          /* the coordinates and terms that no record states, comma separated; "none" */
    int32_t n_unrecorded;
    char    partition[24];            /* the field the run used: rho, j0, gamma_mc, gamma_mc_rel, refused, unrun, unrecorded */
    char    bie[32];                  /* the run's basin-energy status, "unrun" without a run */
    char    producer[64];
    char    evidence[64];             /* the coordinates that rest on a label: picture:label, pair_density:label; "records" if none */
    /* the reduction chain, one string per step in this order (CONVENTIONS.md 4.13.3) */
    char    chain_nuclei[64];         /* clamped(m->inf), quantum(<symbols joined by +>), unrecorded */
    char    chain_c[40];              /* physical, inf(nonrel), <value>(scaled), unrecorded */
    char    chain_picture[40];        /* dirac_4c, x2c_2c(O(a2Z2)), pauli_2c, nonrel, other(<label>), unrecorded */
    char    chain_ops[40];            /* the operators recorded present joined by +, a ? when one is unrecorded */
    char    chain_twoe[32];           /* ri, cholesky, <method>, declared, unrecorded (exact is reserved: no record states it) */
    char    chain_qed[32];            /* none, <terms>, unrecorded */
    char    chain_pair[24];           /* none, model_ks, exact_det, exact_fci, active_2rdm, cumulant, cc_pair, cc_1rdm_only, unrecorded */
    char    chain_time[16];           /* stationary, rt_slice, trajectory */
    char    chain_basis[40];          /* finite(<name>) with the name unrecorded, or unrecorded */
} aim_theory_cell;

/* Read the evidence from the container spec ("file.aimh5" or "file.aimh5#mol"). AIM_ERR_IO or AIM_ERR_PARSE for a file
 * that is not an AIM-H5 container; every record that is absent is read as absent. */
AIM_API int32_t aim_h5_read_theory_records(const char *h5_spec, aim_theory_records *out);
/* The stamp and the chain of the evidence. Total: it fails only for NULL arguments. */
AIM_API int32_t aim_theory_cell_classify(const aim_theory_records *records, aim_theory_cell *out);
/* The THEORY_CELL line of the stamp, without a trailing newline: "THEORY_CELL corner=... picture=... terms=...
 * species=... pair_density=... time=... method=... unrecorded=... partition=... bie=... producer=...". AIM_ERR_RANGE when
 * the line does not fit capacity bytes (it is cut and terminated). */
AIM_API int32_t aim_theory_cell_format(const aim_theory_cell *cell, char *buf, size_t capacity);
/* The THEORY_CHAIN line of the chain, in the same form: "THEORY_CHAIN nuclei=... c=... picture=... ops=... twoe=... qed=...
 * pair=... time=... basis=...". */
AIM_API int32_t aim_theory_chain_format(const aim_theory_cell *cell, char *buf, size_t capacity);
/* aim_h5_read_theory_records followed by aim_theory_cell_classify: the stamp of the container now. */
AIM_API int32_t aim_h5_theory_cell(const char *h5_spec, aim_theory_cell *out);
/* Write the stamp of the container as /aim/theory_cell (one string scalar per coordinate, version, n_unrecorded, and the
 * subgroup chain with one string per step). aim run does this at the end of every run; the group records the stamp of that
 * run and is replaced by the next. */
AIM_API int32_t aim_h5_write_theory_cell(const char *h5_path);
/* Read the group that a run wrote. AIM_ERR_UNSUPPORTED when the container has none (a run before 1.1.1, or no run). */
AIM_API int32_t aim_h5_read_theory_cell(const char *h5_spec, aim_theory_cell *out);

/* Term-by-term comparison of AIM's analytic molecular terms with the host's manifest (CONVENTIONS.md 4.4). aim_terms
 * are AIM's one_electron, nuclear_repulsion, two_electron and small_small_model in hartree; NaN marks a term AIM does
 * not supply. one_electron_reason (nullable) names why the one-electron term is NaN when the declared Hamiltonian has
 * an operator AIM does not evaluate (aim_hamiltonian_one_electron_evaluated); it is reported with the verdict. A
 * residual above 1e-6 hartree fails. A manifest that is absent, or whose total is not the exported state's energy,
 * a nonzero host term outside the four, and a nonzero host term AIM did not supply leave the verdict unresolved and
 * name the term; a term that is compared and fails always fails the verdict. A file that declares a two-electron
 * approximation (aim_h5_read_two_electron_approximation) is not compared in two_electron, which AIM evaluates
 * exactly: that term is reported unresolved with two_electron_reason two_electron_approximation_not_evaluated,
 * whatever the caller supplied, and the other terms are compared as usual; a file that declares none keeps the strict
 * comparison. residual[] is AIM minus host, NaN where the term was not compared. Returns AIM_OK when a verdict was
 * reached. */
#define AIM_NATIVE_TERMS_PASSED 0
#define AIM_NATIVE_TERMS_FAILED 1
#define AIM_NATIVE_TERMS_UNRESOLVED 2
typedef struct aim_native_terms_audit {
    int32_t status;                /* AIM_NATIVE_TERMS_* */
    char    reason[64];            /* nothing was compared: host_energy_manifest_absent; state_energy_absent (the file
                                      states no energy of the exported state); manifest_state_total_absent (the manifest
                                      lists no total); manifest_state_differs_from_exported_state; empty otherwise */
    double  manifest_total;        /* the host's total (NaN when the manifest has none) */
    double  residual[4];           /* AIM minus host; NaN where the term was not compared */
    char    aim_unavailable[96];   /* nonzero host terms AIM did not supply, comma separated */
    char    one_electron_reason[96]; /* copy of the argument when the one-electron term was not supplied */
    char    two_electron_reason[96]; /* two_electron_approximation_not_evaluated when the file declares an approximation */
    char    approximation[96];     /* the declared approximations, comma separated (COULOMB:DF, EXCHANGE:ADMM, ...); empty when exact */
    double  approximation_difference; /* AIM minus host two_electron when the file declares an approximation, for information
                                         only (it is not judged); NaN otherwise or when AIM did not supply the term */
    char    unevaluated[160];      /* nonzero host terms outside the four AIM compares, comma separated */
    double  xc_residual;           /* AIM minus host exchange_correlation (aim_h5_audit_native_terms_ks); NaN when it was not compared */
    double  xc_limit;              /* the limit that residual was held to, hartree; NaN when it was not compared */
} aim_native_terms_audit;
AIM_API int32_t aim_h5_audit_native_terms(
    const char *h5_path, const double aim_terms[4], const char *one_electron_reason, aim_native_terms_audit *out);

/* The same for a Kohn-Sham model (aim/ks_dft.h): xc_term is AIM's semilocal exchange-correlation energy of the state
 * (aim_energy_breakdown.e_xc_semilocal), compared with the host's exchange_correlation term, which is no longer left
 * unevaluated, and two_electron holds J and the exact exchange. The exchange-correlation term is a quadrature and not an
 * analytic integral: it fails when |AIM - host| exceeds xc_limit (hartree), which the caller derives from the
 * quadrature's own error estimate and the host's grid (CONVENTIONS.md 4.11.14). A NaN xc_term, or a manifest with no
 * exchange_correlation term, leaves the term unresolved and named. */
AIM_API int32_t aim_h5_audit_native_terms_ks(
    const char *h5_path, const double aim_terms[4], double xc_term, double xc_limit,
    const char *one_electron_reason, aim_native_terms_audit *out);

/* The symmetry the run used and what it measured (/aim/symmetry): the group of the nuclear frame and the declared
 * fields, the subgroup that the state certifies, the tolerances and where the state tolerance came from, and the
 * residual of every operation. mode: 0 auto, 1 report (certified, every stage computed in C1), 2 off (no certificate).
 * certificate_kind: 0 none, 1 geometry, 2 sampling (a stencil of probe points and a site sentinel; not a proof),
 * 3 orbital (the representation matrices of the occupied space, a proof: the density and what it determines are
 * invariant when the matrix of the operation is unitary there and commutes with the occupations). state_tol_source:
 * 0 default, 1 ten times the SCF convergence that the state declares, 2 set by --sym-state-tol. residual_*: the worst
 * residual of the rejected operations (relative density and gradient for the sampling certificate; for the orbital one
 * the leakage of the occupied space out of itself, a first-order measure that is the sine of the largest principal angle
 * between the space and its image, in worst_rejected_leak, max |U^T U - 1|, the same squared, in worst_rejected_unitary,
 * and the commutator with the occupations in worst_rejected_occupation),
 * ratio the largest residual over the tolerance it was held to.
 * certificate_evaluations is the number of state certificates the run made. AIM_ERR_UNSUPPORTED when the file has no
 * /aim/symmetry (a run before it was written). */
typedef struct aim_h5_symmetry_report {
    int32_t mode;
    int32_t n_found, n_used, n_rejected, n_near_miss;
    int32_t certificate_kind, sentinel, residuals_measured, state_tol_source;
    int32_t n_antiunitary, hamiltonian_pv, closure_repaired;
    int64_t certificate_evaluations;
    double  geom_tol, field_tol, state_tol, site_tol, declared_scf_convergence;
    double  worst_rejected_ratio, worst_rejected_rho, worst_rejected_grad, worst_certified_ratio;
    char    label_found[16];
    char    label_used[16];
    char    summary[768];
    char    not_evaluated[256];
    double  worst_rejected_leak, worst_rejected_unitary, worst_rejected_occupation; /* the orbital certificate (0 for the sampling one) */
    /* the notice (0.0.2): when the certified group is a proper subgroup of the nuclear frame's group and some of the
     * operations it left out miss their tolerance by less than a factor of 100, the state was certified again at
     * notice_tol (the sym.state_tol that admits them) and gave notice_n_used operations of the group notice_group.
     * notice is the sentence the command prints after "NOTICE [SYMMETRY]: "; all of it is empty or 0 when there is no notice. */
    int32_t notice_n_window;  /* rejected operations within a factor of 100 of their tolerance */
    int32_t notice_n_used;    /* operations certified at notice_tol */
    double  notice_ratio;     /* the largest residual over tolerance among them */
    double  notice_tol;       /* --sym-state-tol that certifies them */
    char    notice_group[16];
    char    notice[640];
} aim_h5_symmetry_report;
AIM_API int32_t aim_h5_read_symmetry(const char *h5_path, aim_h5_symmetry_report *out);

/* One operation of the nuclear frame with its verdict (/aim/symmetry/operations). worst_observable: 0 frame/fields,
 * 1 rho, 2 grad rho, 3 Hessian, 4 G, 5 K, 6 current, 7 spin, 8 rho1, 9 pair density, 10 site sentinel, 11 orbital
 * leakage, 12 orbital occupations (residual_leak, residual_unitary, residual_occupation and residual_closure belong to
 * the orbital certificate and are 0 for the sampling one). Pass out == NULL to query the count. */
typedef struct aim_h5_symmetry_op {
    char    name[24];
    double  det;
    int32_t kept, near_miss, lower_bound, worst_observable;
    double  residual_rho, residual_grad, residual_ratio;
    double  residual_leak, residual_unitary, residual_occupation, residual_closure;
} aim_h5_symmetry_op;
AIM_API int32_t aim_h5_read_symmetry_ops(const char *h5_path, int32_t max_ops, aim_h5_symmetry_op *out, int32_t *n_out);

AIM_API int32_t aim_h5_write_bie(
    const char *h5_path,
    const aim_h5_bie_data *bie);

/* The repulsion among external point charges (centres with charge and no basis function; aim_wfn_center_role), which
 * the molecular and the basin energies of the same file omit as the host's energy does: /aim/bie/
 * external_charge_self_energy, the signed sum over pairs of q_k q_l / R_kl in hartree, and n_external_charges.
 * AIM_ERR_UNSUPPORTED when the file records no basin energies (or was written before the term was recorded). */
AIM_API int32_t aim_h5_read_external_charge_self_energy(
    const char *h5_path, double *energy_out, int32_t *n_external_out);

/* Read "e_intra" ([n_atoms, 1]) or any [n_atoms, n_atoms] BIE dataset from /aim/bie.
 * Pass out == NULL to query *n_row_out and *n_col_out. */
AIM_API int32_t aim_h5_read_bie_matrix(
    const char *h5_path,
    const char *name,
    int32_t *n_row_out,
    int32_t *n_col_out,
    size_t capacity,
    double *out);

/* BIE mode for aim_h5_run_project / aim_h5_run_all_molecules:
 *   AIM_H5_BIE_OFF  (0): skip BIE; compute topology, basins, approx_density & traced paths
 *   AIM_H5_BIE_ON   (1): require the selected/canonical BIE route; return AIM_ERR_UNSUPPORTED when its operator or
 *     exact topology is unsupported, and AIM_ERR_CONVERGE when its required convergence evidence is unresolved
 *   AIM_H5_BIE_AUTO (2): compute the canonical punctured-Maxwell BIE when the scalar or four-component route is
 *     supported; otherwise keep topology/populations and record why BIE was unavailable, never substituting the
 *     component-sum comparison partition. AIM_H5_BIE_ON requires the requested route and refuses unsupported input. */
enum aim_h5_bie_mode {
    AIM_H5_BIE_OFF  = 0,
    AIM_H5_BIE_ON   = 1,
    AIM_H5_BIE_AUTO = 2
};

/* Copy raw input WFX `in_wfx_path` (stripping any prior `<AIM ...>` result blocks and `<End of WFX File>`),
 * append `<AIM ...>` output blocks mirroring `/aim` and `/approx_density` from `h5_path` (supports `#mol_id`),
 * and terminate with `<End of WFX File>` into `out_wfx_path` (`in_wfx_path` and `out_wfx_path` may alias). */
AIM_API int32_t aim_wfx_augment_from_h5(
    const char *in_wfx_path, const char *h5_path, const char *out_wfx_path);

/* Load h5_path, run critical-point search + adaptive basin integration (with optional BIE) + optional
 * McMurchie-Davidson integral population (populate_integrals: 0=none, 1=1e, 2=1e+2e), and store results
 * in /aim and /integrals of h5_path. */
AIM_API int32_t aim_h5_run_project(
    aim_ctx *ctx,
    const char *h5_path,
    int32_t compute_bie,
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

/* Analytical Gaussian density-fitting storage (/basis/auxiliary_density & /approx_density/gaussian_df).
 * When h5_path has no "#mol_id" suffix and does not yet exist on disk, initializes a standalone
 * stripped-orbital single_molecule container (without /orbitals or /rdm) for DF-only use. */
AIM_API int32_t aim_h5_write_gaussian_df(
    const char *h5_path,
    const aim_gaussian_df *gdf);

AIM_API aim_gaussian_df *aim_h5_load_gaussian_df(
    const char *h5_path,
    int32_t *status_out);

/* Read /aim/eval_mode ("exact", "df_polish", "df_only") and /aim/research_grade (1 or 0) */
AIM_API int32_t aim_h5_read_eval_mode(
    const char *h5_path,
    int32_t *df_mode_out,
    int32_t *research_grade_out);

/* CONVENTIONS.md K3: a basin that contains more than one nucleus is a multi-nuclear basin; it is reported as such and
 * never divided. The nucleus that has no attractor of its own lies in the basin of another (aim_atom_result.host_basin).
 * This lists those basins from the stored basin table: the row of the basin, the nuclei it contains (0-based, the one
 * whose attractor it holds first, when it holds one), a name made of the element symbols and 1-based indices of the
 * nuclei joined by '+' (for example "O9+H3"), the sum of their charges, the population and the charge Z - N of the
 * basin. A nucleus that is on a zero-flux surface (host_basin < 0) belongs to no basin and is not listed here.
 * At most `capacity` entries are written; *n_out is the number of multi-nuclear basins in the file, which may exceed
 * the capacity (pass capacity 0 and out NULL to count). A file without such a basin gives 0. */
#define AIM_MULTINUCLEAR_MAX_NUCLEI 8
typedef struct aim_multinuclear_basin {
    int32_t basin_row;
    int32_t n_nuclei;                                /* all of them; at most AIM_MULTINUCLEAR_MAX_NUCLEI are listed */
    int32_t nuclei[AIM_MULTINUCLEAR_MAX_NUCLEI];
    char    name[96];
    double  nuclear_charge;
    double  N;
    double  q;
    /* The cusp test at the nuclei the basin holds, parallel to nuclei[] (0 .. min(n_nuclei, MAX) - 1). A nonrelativistic
     * wavefunction has the Kato cusp rho(r) ~ rho(0) (1 - 2 Z r) at a nucleus, so the density has a maximum there when
     * the rest of it slopes less steeply than the cusp, 2 Z rho > |grad rho|, and the Gaussian basis, which has no cusp,
     * lacks that maximum: the basin is multi-nuclear by an artifact of the basis. Where 2 Z rho <= |grad rho| an exact
     * density has no maximum either. rho, grad (the norm of the gradient) and two_z_rho are those of the stored
     * wavefunction at the nucleus, NAN where not evaluated; cusp[k] is 0 for the nucleus whose attractor the basin
     * holds, 1 when 2 Z rho > |grad rho| (an exact density would have a maximum at the nucleus), 2 when
     * 2 Z rho <= |grad rho|, and -1 when it was not evaluated (the stored state is not a nonrelativistic wavefunction
     * that can be loaded from the file). */
    double  rho[AIM_MULTINUCLEAR_MAX_NUCLEI];
    double  grad[AIM_MULTINUCLEAR_MAX_NUCLEI];
    double  two_z_rho[AIM_MULTINUCLEAR_MAX_NUCLEI];
    int32_t cusp[AIM_MULTINUCLEAR_MAX_NUCLEI];
} aim_multinuclear_basin;

AIM_API int32_t aim_h5_read_multinuclear_basins(
    const char *h5_path, int32_t capacity, aim_multinuclear_basin *out, int32_t *n_out);

/* The partition of the energy that the per-basin V_BIE / E_BIE of a project file are rows of. The energy of the molecule is
 * one number, and every partition below sums to it (up to the integration error); how it is assigned to the basins is not
 * one thing, so the rows of different partitions are not comparable, basin by basin, and a table must say which one it is.
 *
 *  "punctured_maxwell_ray"       The canonical BIE of CONVENTIONS.md Section 3: the energy of a basin is its kinetic energy G
 *                                plus the electrostatic field energy located in the basin, (8 pi)^-1 integral over the basin
 *                                of |E_tot|^2 minus the self fields of the nuclei, with the nucleus of the basin punctured
 *                                (and the exchange-correlation field energy). The energy follows the field in space, not the
 *                                charges. Integrated by the adaptive ray integrator, or by the lines of the natural flow
 *                                when the ray route cannot verify or refuses the topology of a state that it supports: the
 *                                name is that of the energy, and the rows of the two compare.
 *  "topological_component_sum"   The energy follows the charges, with the electron as the owner of what it feels: G plus the
 *                                attraction of the electrons of the basin to all the nuclei in full, one half of their
 *                                Hartree energy with all the electrons, their exchange-correlation energy, and one half of
 *                                the nuclear repulsion of each nucleus in the basin (with every other nucleus). Integrated
 *                                on the natural-flow basins (Biegler-Koenig) of the topological integrator: the default of
 *                                a molecule of more than two atoms, with a non-nuclear attractor or a multi-nuclear basin,
 *                                of a density cutoff, of a DF-only density, and of the four-component states.
 *  "punctured_maxwell_field"     A bounded four-component all-space field reference for one real nucleus and one verified
 *                                isolated J0 attractor. It integrates the signed rest-subtracted Dirac kinetic channel and
 *                                operator-matched Coulomb/Gaunt/Breit field channels with compactified radial and adaptive
 *                                positive-Lebedev quadrature. It does not use the ray integrator and does not cover a
 *                                multi-basin four-component project.
 * Written by the project run (aim_h5_run_project, aim refine) as the attribute "partition" of the groups /aim/basins and
 * /aim/bie, and carried by the WFX <AIM Results Summary> (bie_partition) and the JSON preview. A project without energies
 * has none. */
#define AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY    "punctured_maxwell_ray"
#define AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM "topological_component_sum"
#define AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD "punctured_maxwell_field"

/* Sets the partition of a project file, or removes it when partition is NULL or empty (a file with no energies). Any other
 * name than the three above is AIM_ERR_ARG. AIM_ERR_PARSE when the file has no basin table to label. */
AIM_API int32_t aim_h5_write_bie_partition(const char *h5_path, const char *partition);

/* Reads it into out (capacity at least 32). AIM_OK, with *inferred_out 0, when the file records it. A file written before
 * the partition was recorded, which has energies, gets the one that its datasets imply and *inferred_out 1: component
 * datasets identify topological_component_sum, a named punctured_maxwell_field group identifies that field route, and a
 * table of e_intra alone identifies punctured_maxwell_ray. AIM_ERR_UNSUPPORTED, with out empty, when the file has no
 * energies. inferred_out may be NULL. */
AIM_API int32_t aim_h5_read_bie_partition(
    const char *h5_path, char *out, size_t capacity, int32_t *inferred_out);

/* Route outcome for BIE in /aim/bie_status and /aim/bie_reason. status is one of
 * "available", "unavailable", "unsupported", "convergence_unresolved" or "not_requested". A file written before this
 * record existed returns "available" with inferred=1 when its stored basin/BIE data contain energies. Old files without
 * a BIE record return AIM_ERR_UNSUPPORTED; this leaves the separate pair-density reason query unchanged. */
typedef struct aim_h5_bie_status_record {
    char status[32];
    char reason[128];
    int32_t recorded;
    int32_t inferred;
} aim_h5_bie_status_record;
AIM_API int32_t aim_h5_read_bie_status(const char *h5_path, aim_h5_bie_status_record *out);

/* A density with no isolated attractor has no basin: CONVENTIONS.md K3 asks a basin to contain exactly one attractor, and
 * a continuum of maxima, as the spherical shell around a cage at the nucleus of a one-electron ion in a p-only basis, is
 * none. aim_h5_run_project_selected then returns AIM_ERR_UNSUPPORTED after writing the critical-point graph, with
 * /aim/status "refused", /aim/refusal_code (here "no_isolated_attractor"), /aim/refusal_reason (a sentence naming the
 * cause, for the shell "degenerate maximum manifold") and /aim/refusal_degenerate_points (the number of degenerate zeros
 * of the gradient that the search reached). No basin table is written: an empty one with a generic status would read as
 * a molecule of N = 0.
 * This reads them. AIM_OK when the project was refused, AIM_ERR_UNSUPPORTED when it was not (any other status),
 * AIM_ERR_RANGE when a buffer is too small. Either text buffer may be NULL with capacity 0; n_degenerate_out may be
 * NULL. */
AIM_API int32_t aim_h5_read_project_refusal(
    const char *h5_path,
    char *code_out, size_t code_capacity,
    char *reason_out, size_t reason_capacity,
    int32_t *n_degenerate_out);

/* Read effective /aim/density_cutoff, /aim/population_tolerance, /aim/scale_factor, and override flags
 * (any output pointer may be NULL; at least one output pointer must be non-NULL). */
AIM_API int32_t aim_h5_read_project_tolerances(
    const char *h5_path,
    double *density_cutoff_out_opt,
    double *population_tolerance_out_opt,
    double *scale_factor_out_opt,
    int32_t *cutoff_override_out_opt,
    int32_t *pop_tol_override_out_opt);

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

/* -------------------------------------------------------------------------
 * 8c. Solid-State Open-Standard HDF5 Bridge (ESHDF, QEH5, TREXIO) & T^3 Field
 * ------------------------------------------------------------------------- */
enum aim_h5_schema {
    AIM_H5_SCHEMA_UNKNOWN = 0,
    AIM_H5_SCHEMA_AIMH5   = 1,
    AIM_H5_SCHEMA_ESHDF   = 2,
    AIM_H5_SCHEMA_QEH5    = 3,
    AIM_H5_SCHEMA_TREXIO  = 4
};

AIM_API int32_t aim_h5_detect_schema(const char *path, int32_t *schema_out);
AIM_API int32_t aim_h5_import_eshdf(
    aim_ctx *ctx, const char *eshdf_path, const char *aimh5_out_path);
AIM_API int32_t aim_h5_export_eshdf(
    aim_ctx *ctx, const char *aimh5_path, const char *eshdf_out_path, const int32_t mesh_opt3[3]);
AIM_API int32_t aim_h5_import_qeh5(
    aim_ctx *ctx, const char *qe_path_or_savedir, const char *aimh5_out_path);
AIM_API int32_t aim_h5_export_qeh5(
    aim_ctx *ctx, const char *aimh5_path, const char *qe_out_path, const int32_t mesh_opt3[3]);
AIM_API int32_t aim_h5_import_trexio(
    aim_ctx *ctx, const char *trexio_path, const char *aimh5_out_path);
AIM_API int32_t aim_h5_export_trexio(
    aim_ctx *ctx, const char *aimh5_path, const char *trexio_out_path);
AIM_API int32_t aim_h5_periodic_grid_info(
    const char *aimh5_path, int32_t mesh_out3[3], double lattice_bohr_out9[9]);
/* Read the stored electron count of the selected periodic system. The flag
 * is one for a producer-reported count and zero for a Fourier-derived count
 * or an older file without count provenance. Both outputs are required. */
AIM_API int32_t aim_h5_read_periodic_electron_count(
    const char *aimh5_path, double *nelec_out, int32_t *source_reported_out);
/* Evaluate the C2 periodic cubic B-spline with the density-grid samples as
 * control coefficients. This approximation preserves the cell integral and
 * positivity of nonnegative samples but smooths values at individual knots. */
AIM_API int32_t aim_h5_eval_periodic_density(
    const char *aimh5_path, aim_int n_pts, const double *xyz_bohr,
    int32_t deriv_order, double *rho_out, double *grad_out, double *hess_out);

/* Route status of a density-grid run (/aim/route). In aim 0.0.2 both density-grid routes, the periodic cell
 * (/periodic/rho_grid, "periodic_scalar") and the isolated box (/fields/uniform_grid, "uniform_grid_scalar"), are
 * EXPERIMENTAL, and every run says so with the named reasons in the file, in the CLI summary and in the JSON:
 *   B18 (periodic only): the run returns AIM_ERR_CONVERGE for every input. The critical-point search is a sampled multistart
 *       and is never declared exhaustive in this release (nothing certifies its completeness; chi = 0 is necessary, not
 *       sufficient). unmet lists the criteria of this run that were not met, each with its value and its limit.
 *   B19 (both routes): the evaluator takes the samples as B-spline coefficients and so low-pass filters the density at grid
 *       scale, and a nuclear cusp is not representable on a uniform grid. Densities, gradients and Laplacians near the nuclei
 *       are unreliable and the populations of the route are not qualified. nuclear_* is what was measured: the evaluator
 *       minus the stored sample at the eight grid nodes around each nucleus, relative to the sample (NAN, with
 *       nuclear_evaluated = 0, when it was not evaluated). Not evaluated, and said so in summary: the cusp and core
 *       aliasing of an all-electron density, and the interpolation error between nodes.
 * grid_minus_count is the integral of the stored samples minus the electron count that the producer reported (NAN when
 * it reported none, or for the box). AIM_ERR_UNSUPPORTED when the file has no /aim/route (no run of a grid route, a run
 * before 0.0.2, or a build without HDF5). summary is the line the CLI prints; the file carries the same text; a text
 * that would not fit ends in " ... (truncated)" and is never cut silently. */
typedef struct aim_h5_grid_route {
    int32_t present;
    int32_t b18;                    /* the route cannot return AIM_OK (periodic) */
    int32_t b19;                    /* the nuclear-region density of the spline is unreliable (both) */
    int32_t nuclear_evaluated;
    int32_t nuclear_atom;           /* 0-based nucleus with the largest relative mismatch, or -1 */
    double  nuclear_relative_max;   /* max over nuclei and the 8 nodes of |evaluator - sample| / |sample| */
    double  nuclear_absolute_max;   /* max over nuclei and the 8 nodes of |evaluator - sample| (electrons/bohr^3) */
    double  grid_minus_count;
    char    route[32];              /* "periodic_scalar" | "uniform_grid_scalar" */
    char    status[16];             /* "experimental" */
    char    release[16];            /* "0.0.2" */
    char    blockers[32];           /* "B18,B19" | "B19" */
    char    unmet[1536];            /* B18: the unmet criteria of this run, named with values; empty for the box */
    char    summary[4096];
} aim_h5_grid_route;
AIM_API int32_t aim_h5_read_grid_route(const char *h5_path, aim_h5_grid_route *out);

/* Periodic T^3 crystal zero-flux IAS integration strategy (crystal.ias_mode / --crystal-ias). */
enum aim_crystal_ias_mode {
    AIM_CRYSTAL_IAS_VORONOI_POLISH = 0, /* lock crystallographic mirror faces; polish curved faces */
    AIM_CRYSTAL_IAS_VORONOI_ONLY   = 1, /* fast analytical Wigner-Seitz / radical-Voronoi polyhedra */
    AIM_CRYSTAL_IAS_OWNER_GRID     = 2  /* adaptive 2x2x2 Gauss subcell 3D periodic gradient-ascent owner grid */
};

/* Write or replace /fields/uniform_grid on an isolated aim_h5 molecule container:
 *   mesh3[3] >= 4, origin_bohr3[3], row-major step vectors axes_bohr9[9] with det(axes) != 0,
 *   and C-order scalar field rho_grid[mesh[0] * mesh[1] * mesh[2]].
 * Creates a standalone single_molecule container when aimh5_path has no "#mol_id" and does not exist. */
AIM_API int32_t aim_h5_write_uniform_grid(
    const char *aimh5_path,
    const int32_t mesh3[3],
    const double origin_bohr3[3],
    const double axes_bohr9[9],
    const double *rho_grid,
    double nelec_opt,
    int32_t nelec_source_reported);

AIM_API int32_t aim_h5_uniform_grid_info(
    const char *aimh5_path,
    int32_t mesh_out3[3],
    double origin_bohr_out3[3],
    double axes_bohr_out9[9]);

/* Evaluate the Neumann-reflected C2 cubic B-spline over isolated /fields/uniform_grid;
 * returns zero density and derivatives outside the bounding parallelepiped. */
AIM_API int32_t aim_h5_eval_uniform_grid_density(
    const char *aimh5_path,
    aim_int n_pts,
    const double *xyz_bohr,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out);

/* -------------------------------------------------------------------------
 * 8d. Molecular Graph, Subset Refine, Cartesian NO/Field Grids, 3-Way Codec & Seed Driver
 * ------------------------------------------------------------------------- */
typedef struct aim_h5_project_options {
    int32_t        compute_bie;          /* enum aim_h5_bie_mode */
    int32_t        populate_integrals;   /* 0=none, 1=1e, 2=1e+2e */
    int32_t        graph_only;           /* 1 = stop after topology, traced paths & /aim/molecular_graph */
    int32_t        force_c1_symmetry;    /* 1 = explicit C1 evaluation */
    int32_t        n_selected_basins;    /* 0 = all atoms; >0 = 1-based subset in selected_basins[] */
    const int32_t *selected_basins;      /* nullable [n_selected_basins], 1-based atom indices */
    double         scale_factor;         /* <= 0 selects 1.0; >1.0 finer, <1.0 coarser */
    int32_t        store_cartesian_ias;  /* 1 = persist angular + Cartesian IAS surface rays in /aim/ias */
    double         density_cutoff;       /* <= 0 selects mode default (1e-12 exact/polish, 1e-4 df_only) */
    double         population_tolerance; /* <= 0 selects mode default (1e-4 exact/polish, 5e-3 df_only; 2e-3 4c >=50e) */
} aim_h5_project_options;

AIM_API int32_t aim_h5_write_molecular_graph(
    const char *h5_path,
    int32_t n_cps,
    const aim_cp *cps,
    int32_t n_bonds,
    const int32_t *bond_pairs2,
    const int32_t *bcp_indices_opt);

AIM_API int32_t aim_h5_read_molecular_graph(
    const char *h5_path,
    int32_t *n_cps_out,
    int32_t *n_bonds_out,
    int32_t max_bonds,
    int32_t *bond_pairs2_out,
    int32_t *bcp_indices_out_opt);

/* Graph-only molecular runs leave n_atoms_out at zero. A requested IAS export
 * stores converged patches and their angular and Cartesian coordinates. Missing
 * patches are counted in /aim/ias/n_unconverged and return AIM_ERR_CONVERGE.
 * Periodic-grid input supports a full density-only project with default options. */
AIM_API int32_t aim_h5_run_project_ext(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_h5_project_options *options_opt,
    int32_t *n_cps_out,
    int32_t *n_atoms_out);

/* The selector report describes the scalar field actually used by an end-to-end
 * project run. requested_id is "auto" when requested_selector_opt is NULL or
 * empty. effective_id is the registry field that defines the partition; a
 * monotone descriptor, when explicitly requested, is recorded separately and
 * does not replace raw-density basin populations. Marks use AIM_MARK_* and
 * tiers use AIM_TIER_* from aim/wfn.h. A zero n_selected_basins means all
 * basins; explicit 1-based basin IDs remain in /aim/selector in the file. */
enum {
    AIM_H5_SELECTOR_ID_CAP = 32,
    AIM_H5_SELECTOR_TRANSFORM_CAP = 32,
    AIM_H5_SELECTOR_FRAME_CAP = 32,
    AIM_H5_SELECTOR_REPRESENTATION_CAP = 32
};

typedef struct aim_h5_selector_report {
    char requested_id[AIM_H5_SELECTOR_ID_CAP];
    char effective_id[AIM_H5_SELECTOR_ID_CAP];
    char descriptor_id[AIM_H5_SELECTOR_ID_CAP];
    char transform_id[AIM_H5_SELECTOR_TRANSFORM_CAP];
    char slice_frame[AIM_H5_SELECTOR_FRAME_CAP];
    char representation_id[AIM_H5_SELECTOR_REPRESENTATION_CAP];
    int32_t registry_marks[5]; /* M1..M5: AIM_MARK_* */
    int32_t marks_met;
    int32_t tier;              /* AIM_TIER_* */
    int32_t best_case_tier;    /* AIM_TIER_* */
    int32_t rho_alias_to_J0_space;
    int32_t n_selected_basins; /* 0 means all basins */
    int32_t populate_integrals; /* resolved value actually requested from the core */
} aim_h5_selector_report;

/* Select a registry-backed field while running the same project pipeline as
 * aim_h5_run_project_ext. NULL/empty selection chooses rho for scalar, Pauli
 * and periodic representations, and J0_space on the nuclear-rest slice for a
 * Dirac four-component spinor. "f_of_rho" is an explicit ln(1+rho) descriptor
 * of the same raw-rho partition. Existing "rho" requests remain an alias for
 * J0_space on four-component input. Diagnostic/red registry entries cannot
 * define basins. A populate_integrals value of -1 requests representation-
 * dependent automatic selection on this API; older entry points retain their
 * original option range. */
AIM_API int32_t aim_h5_run_project_selected(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_h5_project_options *options_opt,
    const char *requested_selector_opt,
    aim_h5_selector_report *selector_report_opt,
    int32_t *n_cps_out,
    int32_t *n_atoms_out);

/* Generate/update the Cartesian IAS samples from the already stored molecular
 * graph. This does not rerun topology, basin populations or project status. */
AIM_API int32_t aim_h5_generate_cartesian_ias(aim_ctx *ctx, const char *h5_path);

AIM_API int32_t aim_h5_generate_grid(
    aim_ctx *ctx,
    const char *h5_path,
    const char *grid_name,
    const char *field_name,
    double spacing_bohr,
    const char *cube_out_path_opt);

/* aim.container.v1 exports include a human-readable preview of available
 * geometry, scalar orbitals, topology and basin observables. source_hex,
 * source_size and source_format carry the authoritative native file, preserving
 * spinors, additional molecules and analysis groups on same-format restoration.
 * Without all three file-image members, a structured document describes a scalar
 * primitive orbital model (optional imaginary coefficients in mo_prim_coeffs_im) with optional topology and basin data. */
AIM_API int32_t aim_json_export_file(const char *src_path, const char *json_out_path);
AIM_API int32_t aim_json_import_to_h5(const char *json_path, const char *h5_out_path);
AIM_API int32_t aim_convert_container(const char *src_path, const char *dst_path);

typedef struct aim_qc_driver_info {
    char    slug[32];
    char    executable[256];
    int32_t available;
    int32_t supports_pbc;
    int32_t supports_4c;
} aim_qc_driver_info;

AIM_API int32_t aim_qc_discover_drivers(
    int32_t capacity, aim_qc_driver_info *out, int32_t *n_found_out);

AIM_API int32_t aim_qc_compute_from_seed_wfx(
    aim_ctx *ctx,
    const char *seed_wfx_path,
    const char *driver_opt,
    const char *out_path,
    int32_t compute_bie,
    int32_t run_aim);

/* Opt-in diagnostics persisted below /aim/diagnostics. A request replaces the
 * complete diagnostics group atomically; passing components == 0 clears any
 * previous result. An empty explicit basin list uses /aim/selector's stored
 * effective 1-based subset when present, or all stored basins otherwise.
 * surface is an optional caller-owned mesh for noether_current. IAS current
 * flux uses stored/generated Cartesian IAS patches when surface is NULL and
 * the IAS component is requested. stored_boundary_motion applies only to
 * those stored patches. A moving request is retained as unavailable for the
 * relative-flux component because these stored patches carry no velocity data;
 * the laboratory-frame flux is still reported. */
enum aim_h5_diagnostic_component {
    AIM_H5_DIAG_NOETHER_CURRENT = 1u << 0,
    AIM_H5_DIAG_EHRENFEST_FORCE = 1u << 1,
    AIM_H5_DIAG_IAS_CURRENT_FLUX = 1u << 2
};

typedef struct aim_h5_diagnostics_options {
    uint32_t components;
    int32_t n_selected_basins;
    const int32_t *selected_basins; /* optional [n_selected_basins], 1-based */
    const aim_diagnostic_surface *surface; /* optional caller-supplied Noether-current mesh */
    const aim_diagnostic_current_options *current_options;
    int32_t stored_boundary_motion; /* enum aim_diagnostic_boundary_motion */
} aim_h5_diagnostics_options;

AIM_API int32_t aim_h5_run_project_diagnostics(
    aim_ctx *ctx,
    const char *h5_path,
    const aim_h5_diagnostics_options *options_opt);

#ifdef __cplusplus
}
#endif

#endif /* AIM_H5_H */
