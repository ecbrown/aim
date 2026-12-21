/*
 * aim/kr_gasscf.h — Native complex Kramers-restricted state-averaged GASSCF
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_KR_GASSCF_H
#define AIM_KR_GASSCF_H

#include "aim/gasscf_ensemble.h"
#include "aim/rdm.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct aim_kr_gasscf_result aim_kr_gasscf_result;

enum aim_kr_gasscf_operator_kind {
    AIM_KR_GASSCF_DC = 1,
    AIM_KR_GASSCF_DCG = 2,
    AIM_KR_GASSCF_DCB = 3
};

/* The operation counts always refer to a finite set. An atomic or axial
 * subgroup certificate does not resolve continuous J or Omega sectors. */
enum aim_kr_gasscf_symmetry_scope {
    AIM_KR_GASSCF_SYMMETRY_UNKNOWN = 0,
    AIM_KR_GASSCF_FINITE_POINT_GROUP = 1,
    AIM_KR_GASSCF_ATOMIC_FINITE_SUBGROUP = 2,
    AIM_KR_GASSCF_AXIAL_FINITE_SUBGROUP = 3
};

/* Native geometry and solver controls. The primitive pair list is in the
 * canonical order of the complete native positive-energy span: one entry per
 * Kramers pair, ordered by the smaller spinor index. `pair_space` entries are
 * -1 for doubly occupied inactive pairs, 0..n_gas-1 for GAS pairs, and n_gas
 * for external virtual pairs. GAS sizes count Kramers pairs; cumulative
 * electron bounds count electrons. */
typedef struct aim_kr_gasscf_spec {
    int32_t operator_kind;           /* AIM_KR_GASSCF_DC, _DCG or _DCB */
    int32_t n_electrons;             /* total electrons, including doubly occupied inactive pairs */
    int32_t n_kramers_pairs;         /* must match the native span built from basis/options */
    const int32_t *pair_space;       /* [n_kramers_pairs] */
    int32_t n_gas;                   /* 1..AIM_GASSCF_MAX_SPACES */
    int32_t gas_norb[AIM_GASSCF_MAX_SPACES];
    int32_t cum_min[AIM_GASSCF_MAX_SPACES];
    int32_t cum_max[AIM_GASSCF_MAX_SPACES];
    const char *basis_name;          /* built-in STO-3G, cc-pVDZ, aug-cc-pVDZ, 6-31G**, EPR, or Dyall v2z; solver caps still apply */
    const double *nuclear_zeta;      /* nullable [n_atoms], bohr^-2; NULL means point nuclei */
    double c_light;                  /* atomic units; <= 0 selects AIM_C_AU */
    double overlap_relative_cutoff;  /* <= 0 selects 1e-12 */
    double positive_gap_minimum_ha;  /* <= 0 requires a strictly positive computed P-/P+ gap */
    double eigensolver_tolerance;    /* <= 0 selects 1e-8 */
    int32_t max_determinants;        /* 1..128 in this bounded dense source slice */
    int32_t max_iterations;          /* <= 0 selects 100 */
    int32_t max_backtracks;          /* <= 0 selects 8 */
    int32_t accept_unconverged;      /* 0 returns NULL; 1 retains a valid last step and its complex RDMs */
    double grad_tolerance;           /* <= 0 selects 1e-6 */
    double residual_tolerance;       /* <= 0 selects 1e-7 */
    double degeneracy_tolerance;     /* <= 0 selects 1e-8 */
    double numerical_tolerance;      /* <= 0 selects 1e-9 */
    double initial_trust_radius;     /* <= 0 selects 0.1 */
} aim_kr_gasscf_spec;

typedef struct aim_kr_gasscf_certificate {
    int32_t n_atoms;
    int32_t n_ao;
    int32_t n_primitives;
    int32_t overlap_rank;
    int32_t n_spinors;
    int32_t n_kramers_pairs;
    int32_t fixed_projector_rank;
    int32_t kinetic_balance;
    int32_t normalization_verified;
    int32_t finite_nucleus_mode;
    int32_t n_geometry_operations;   /* Geometry operations before testing spinor closure. */
    int32_t n_spatial_operations;    /* Certified span operations, equal to n_geometry_operations. */
    int32_t symmetry_scope;          /* enum aim_kr_gasscf_symmetry_scope */
    int32_t n_double_group_elements;
    double c_light;
    double overlap_cutoff;
    double overlap_min_retained;
    double overlap_max;
    double negative_energy_max_ha;
    double positive_energy_min_ha;
    double spectral_gap_ha;
    double spectral_gap_lower_bound_ha;
    double maximum_eigen_residual_ha;
    double maximum_eigen_orthogonality_defect;
    double spinor_overlap_defect;
    double one_body_parity_defect_ha;
    double symmetry_leakage;
    char basis_name[32];
    char nuclear_model[32];
    char projector_convention[64];
    char one_body_operator[64];
    char spatial_group[16];          /* Finite group actually tested. */
} aim_kr_gasscf_certificate;

typedef struct aim_kr_gasscf_report {
    aim_gasscf_ensemble_report ensemble;
    int32_t n_spinors;
    int32_t n_kramers_pairs;
    int32_t n_determinants;
    int32_t n_geometry_operations;   /* Zero if detection was unavailable. */
    int32_t n_certified_spatial_operations;
    int32_t symmetry_scope;          /* enum aim_kr_gasscf_symmetry_scope */
    int32_t n_double_group_elements;
    int32_t operator_kind;
    int32_t kinetic_balance;
    int32_t normalization_verified;
    double overlap_defect;
    double time_reversal_defect;
    double joint_gradient_norm;
    double ci_stiefel_residual_norm;
    double zero_weight_root_residual_norm;
    double accepted_trust_radius;
    double regularization_shift;
    char spatial_group[16];
    char detail[200];
} aim_kr_gasscf_report;

typedef struct aim_kr_gasscf_response_report {
    int32_t status;
    int32_t n_orbital_coordinates;
    int32_t n_ci_tangents;
    int32_t n_zero_weight_cp_roots;
    int32_t full_double_group_preserved; /* 1 if dh/dg commute with the certified finite double group */
    size_t orbital_generator_count; /* n_spinors squared */
    size_t ci_coefficient_count;    /* n_determinants times n_states */
    double gradient_rhs_norm;
    double linear_residual_norm;
    double zero_root_linear_response_residual_norm;
    double electronic_energy_derivative_hartree;
    char detail[200];
} aim_kr_gasscf_response_report;

typedef struct aim_kr_gasscf_root_certificate {
    int32_t has_resolved_sector_ordinal;
    int64_t resolved_sector_ordinal; /* zero-based rank in the complete fixed-GAS CI spectrum */
    int32_t has_cutoff_gap;           /* false when the requested bundle spans the full CI space */
    double cutoff_gap_hartree;        /* full-spectrum gap to the first excluded determinant-space root */
    double eigenvalue_hartree;
    double eigen_residual_norm_hartree;
    double root_follow_overlap;       /* overlap with the accepted pre-certification root */
} aim_kr_gasscf_root_certificate;

/* A primitive in the native four-component restricted-kinetic-balance basis.
 * Coefficients are returned as [primitive][L-alpha,L-beta,S-alpha,S-beta][spinor]. */
typedef struct aim_kr_spinor_primitive {
    double center[3];
    double exponent;
    double weight;
    int32_t powers[3];
} aim_kr_spinor_primitive;

/* Experimental preview for 0.0.4. The request order is the solver-root order. The bounded native path starts
 * from the lowest n requested roots of one fixed N-electron GAS Hamiltonian
 * and tracks that complete bundle during the joint orbital/CI optimization.
 * The only accepted ordinals are consecutive zero-based sector-local values
 * 0..n-1; for this slice they mean ranks in the complete fixed-GAS CI
 * Hilbert-space spectrum. A final nonmutating full-spectrum eigensolve checks
 * per-root residuals and the gap above the requested bundle, then permits only
 * a Kramers/group-valid equal-weight gauge rotation that leaves the weighted
 * CI projector unchanged. It retains caller IDs, weights and the selected
 * flag. Exact zero-weight roots are carried by an analytic projected CP solve
 * coupled to each orbital/CI proposal; their individual eigen-residuals enter
 * trial acceptance and convergence. This path also refuses
 * requested multiplicities, spin sectors, irreps, native-root ordinals, and
 * nonconsecutive sector-local ordinals. A nonconverged but finite last state is returned only when
 * accept_unconverged is nonzero. State RDMs remain complex and are available
 * through the result's `aim_rdm_archive`; the weighted ensemble RDM is
 * separate. This relativistic coupled solver is outside the 0.0.4 solver
 * qualification. */
AIM_API aim_kr_gasscf_result *aim_kr_gasscf_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz_bohr,
    const aim_kr_gasscf_spec *spec,
    const aim_gasscf_ensemble_spec *states,
    aim_kr_gasscf_report *report_out);
AIM_API void aim_kr_gasscf_result_destroy(aim_kr_gasscf_result *result);
AIM_API size_t aim_kr_gasscf_result_state_count(const aim_kr_gasscf_result *result);
AIM_API int32_t aim_kr_gasscf_result_state_info(
    const aim_kr_gasscf_result *result,
    size_t index,
    aim_gasscf_ensemble_state_info *info_out);
AIM_API int32_t aim_kr_gasscf_result_root_certificate(
    const aim_kr_gasscf_result *result,
    size_t index,
    aim_kr_gasscf_root_certificate *certificate_out);
AIM_API int32_t aim_kr_gasscf_result_state_request(
    const aim_kr_gasscf_result *result,
    size_t index,
    aim_gasscf_state_request *request_out);
AIM_API int32_t aim_kr_gasscf_result_report(
    const aim_kr_gasscf_result *result,
    aim_kr_gasscf_report *report_out);
AIM_API int32_t aim_kr_gasscf_result_certificate(
    const aim_kr_gasscf_result *result,
    aim_kr_gasscf_certificate *certificate_out);
/* Copy the exact time-reversal partner and phase map for the solved CI roots.
 * Capacity must be at least the requested state count. */
AIM_API int32_t aim_kr_gasscf_result_copy_state_time_reverse_map(
    const aim_kr_gasscf_result *result,
    size_t capacity,
    int32_t *partner_out,
    double *phase_real_out,
    double *phase_imag_out);
/* Solve the analytic coupled orbital/CI response to supplied operator
 * derivatives in the fixed native positive-energy spinor span. dh/dlambda and
 * dg/dlambda are split-complex tensors in native spinor basis order, with
 * dg[p,r,q,s] antisymmetrized. This path requires a converged KR result and a
 * T-even perturbation. It detects covariance under the certified full finite
 * group and reports whether it used the commutant tangent or the full
 * Kramers-compatible tangent. It refuses T-odd perturbations, singular tangent
 * Hessians and unresolved degenerate zero-root mixing. The report separates
 * the weighted Hessian residual from the analytic zero-root CP residual. It
 * does not include dP+/dlambda, basis, metric,
 * or nuclear-geometry derivatives. On success, orbital_generator is the
 * anti-Hermitian dK/dlambda matrix [p,q] in the optimized spinor basis and
 * ci_response is dC/dlambda [determinant,root]. Required output counts are
 * written to report_out before an insufficient-capacity AIM_ERR_RANGE. */
AIM_API int32_t aim_kr_gasscf_result_operator_response(
    const aim_kr_gasscf_result *result,
    const double *dh_real_native,
    const double *dh_imag_native,
    const double *dg_real_native,
    const double *dg_imag_native,
    double response_tolerance,
    size_t orbital_capacity,
    double *orbital_generator_real_out,
    double *orbital_generator_imag_out,
    size_t ci_capacity,
    double *ci_response_real_out,
    double *ci_response_imag_out,
    aim_kr_gasscf_response_report *report_out);
/* Borrowed immutable archive containing every accepted and solved request
 * with its complex state-specific 1-/2-RDM records. */
AIM_API const aim_rdm_archive *aim_kr_gasscf_result_rdm_archive(
    const aim_kr_gasscf_result *result);
/* Copy the ensemble-averaged canonical spinor RDM. rank is 1 or 2; values are
 * split real/imaginary in row-major Gamma1[p,q] or Gamma2[p,r,q,s] order. The
 * required count is returned even when capacity is too small (AIM_ERR_RANGE). */
AIM_API int32_t aim_kr_gasscf_result_copy_ensemble_rdm(
    const aim_kr_gasscf_result *result,
    int32_t rank,
    size_t capacity,
    double *real_out,
    double *imag_out,
    size_t *value_count_out);
/* Copy the exact optimized native spinor basis and its Kramers map. Query
 * dimensions first via the certificate (including n_primitives);
 * insufficient capacity returns AIM_ERR_RANGE without writing. */
AIM_API int32_t aim_kr_gasscf_result_copy_spinor_basis(
    const aim_kr_gasscf_result *result,
    size_t atom_capacity,
    double *nuclear_charges_out,
    double *nuclear_zeta_out,
    double *atom_xyz_bohr_out,
    size_t primitive_capacity,
    aim_kr_spinor_primitive *primitives_out,
    size_t coefficient_capacity,
    double *coefficient_real_out,
    double *coefficient_imag_out,
    size_t spinor_capacity,
    int32_t *time_reverse_partner_out,
    double *time_reverse_phase_real_out,
    double *time_reverse_phase_imag_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_KR_GASSCF_H */
