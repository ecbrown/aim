/*
 * aim/gasscf_ensemble.h — State-averaged, multistate GASSCF API
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_ENSEMBLE_H
#define AIM_GASSCF_ENSEMBLE_H

#include "aim/observables.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct aim_gasscf_ensemble_spec aim_gasscf_ensemble_spec;
typedef struct aim_gasscf_ensemble_result aim_gasscf_ensemble_result;
typedef struct aim_gasscf_ensemble_symmetry_catalog aim_gasscf_ensemble_symmetry_catalog;

/* Exact identities generated for the certified finite spatial group of a
 * scalar seed wavefunction. The strings borrow storage from the catalog and
 * remain valid until it is destroyed. `irrep` is an opaque token tied to the
 * exact operation-table fingerprint; it is not a conventional point-group
 * irrep label. `component_count` is the number of partner components that the
 * current real matrix-unit CI projector can address (zero means component
 * requests for this irrep are unsupported). */
typedef struct aim_gasscf_ensemble_symmetry_identity {
    const char *symmetry_group;
    const char *symmetry_fingerprint;
    const char *irrep;
    int32_t irrep_dimension;
    int32_t partner_count;
    int32_t component_count;
} aim_gasscf_ensemble_symmetry_identity;

/* Build the same exact finite-group representation used by the joint GASSCF
 * route, without constructing an active-space Hamiltonian. This requires
 * `sym.mode=auto` and refuses exact continuous axial groups. It describes the
 * certified spatial Hamiltonian of `seed_wfn`; it does not certify a proposed
 * GAS/orbital frame or prove that a requested CI sector is present. The solve
 * performs those active-space and determinant checks. A successful catalog
 * owns all returned identity strings. On failure `*catalog_out` is NULL. */
AIM_API int32_t aim_gasscf_ensemble_symmetry_catalog_create(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out);
/* Build identities for the exact finite stabilizer of the orbital spaces
 * selected by `space_spec`, using the same basis reconstruction, automatic
 * GAS selection and orbital-space closure checks as the joint solver. For an
 * automatic GAS layout, set `space_spec->multiplicity` to the scalar target
 * multiplicity, or to the largest multiplicity requested by a later ensemble;
 * explicit GAS layouts do not use that field to choose the spaces. Solver
 * tolerances and accept_unconverged do not affect this catalog. The query does
 * not solve CI roots. Exact continuous axial stabilizers and uncertifiable
 * finite subgroups return AIM_ERR_UNSUPPORTED. The original seed-only catalog
 * remains the query for the full certified finite Hamiltonian group. */
AIM_API int32_t aim_gasscf_ensemble_symmetry_catalog_create_for_spec(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_spec *space_spec,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out);
AIM_API void aim_gasscf_ensemble_symmetry_catalog_destroy(
    aim_gasscf_ensemble_symmetry_catalog *catalog);
AIM_API size_t aim_gasscf_ensemble_symmetry_catalog_irrep_count(
    const aim_gasscf_ensemble_symmetry_catalog *catalog);
AIM_API int32_t aim_gasscf_ensemble_symmetry_catalog_operation_count(
    const aim_gasscf_ensemble_symmetry_catalog *catalog);
/* Parent geometry metadata is separate from the finite identity group. An
 * order of -1 denotes an exact continuous axial parent; the operation count
 * remains the finite subgroup whose irrep tokens appear in this catalog. */
AIM_API const char *aim_gasscf_ensemble_symmetry_catalog_parent_group(
    const aim_gasscf_ensemble_symmetry_catalog *catalog);
AIM_API int32_t aim_gasscf_ensemble_symmetry_catalog_parent_order(
    const aim_gasscf_ensemble_symmetry_catalog *catalog); /* -1 for an exact continuous axial parent */
AIM_API int32_t aim_gasscf_ensemble_symmetry_catalog_identity(
    const aim_gasscf_ensemble_symmetry_catalog *catalog,
    size_t index,
    aim_gasscf_ensemble_symmetry_identity *identity_out);

enum aim_gasscf_root_ordinal_kind {
    AIM_GASSCF_ORDINAL_UNSPECIFIED = 0,
    AIM_GASSCF_ORDINAL_SECTOR_LOCAL = 1,
    AIM_GASSCF_ORDINAL_NATIVE_ROOT = 2
};

/* A request is one state in the ensemble, in caller order. An optional state_id
 * is a caller-stable, nonnegative, file-local ID; when absent, request index is
 * used. Either all requests provide IDs or none do. `symmetry_group`,
 * `symmetry_fingerprint`, `irrep`, and `spin_sector` are opaque, exact,
 * case-sensitive labels. A symmetry fingerprint identifies the exact certified
 * operation table when a generated irrep index is not stable across runs.
 * They may name one-dimensional, non-Abelian, double-group, or other sectors;
 * aim does not combine labels with a one-dimensional XOR rule.
 *
 * A present multiplicity (2S+1) denotes an exact spin sector for a spin-free
 * Hamiltonian. With spin-orbit coupling, leave it absent unless it is only a
 * requested spin character; the result reports spin character probabilities
 * separately and does not claim that multiplicity is conserved.
 *
 * Sector-local ordinals are zero-based. Native-root ordinals must record their
 * producer's explicit zero- or one-based convention. `raw_weight` is preserved
 * verbatim, including exact zero (and is the value stored in the RDM state
 * catalog's ensemble_weight); normalized weights are derived by the spec.
 * A zero-weight request remains a requested state and is solved/reported, while
 * contributing zero to the state-average objective and aggregate RDMs. Only
 * positive-weight requests determine the ensemble symmetry and its required
 * complete, equally weighted partner closure; a tracked zero-weight root does
 * not reduce that weighted state symmetry.
 * For finite groups, a request with an explicit irrep/component also requires
 * the common orbital frame to retain the full certified orbital/GAS action
 * that defines its exact CI projector. This is a frame-feasibility condition
 * even when the request has zero weight; zero weight still contributes no
 * objective or ensemble RDM weight. Unlabelled roots may follow a smaller
 * certified positive-weight state subgroup.
 *
 * `selected` selects this pure state as the preferred state-specific export.
 * It does not control ensemble membership or weight. At most one request may
 * be selected. */
typedef struct aim_gasscf_state_request {
    int32_t has_state_id;
    int64_t state_id;
    int32_t has_multiplicity;
    int32_t multiplicity;
    const char *symmetry_group;
    const char *symmetry_fingerprint;
    const char *irrep;
    int32_t irrep_dimension;          /* 0 unknown; otherwise representation dimension */
    int32_t irrep_component;          /* -1 unspecified; otherwise zero-based component */
    const char *spin_sector;
    int32_t ordinal_kind;             /* enum aim_gasscf_root_ordinal_kind */
    int64_t ordinal;                  /* -1 when ordinal_kind is unspecified */
    int32_t ordinal_index_base;       /* -1 unspecified; 0 or 1 for native roots */
    double raw_weight;
    int32_t selected;
} aim_gasscf_state_request;

/* A named complete finite-group multiplet request. One logical request asks
 * for all `irrep_dimension` real partner states of the exact opaque irrep.
 * `multiplet_ordinal` is zero-based within the requested (spin, GAS, irrep)
 * sector; the solver expands it to roots d*m through d*m+d-1 in the central
 * isotypic sector. No partner component or basis is named, so the request is
 * gauge-independent and supports real, complex-type and quaternionic-type
 * generated irreps. `raw_weight` is the total weight of the multiplet and is
 * divided equally among its partner states. Member state rows are returned in
 * deterministic ordinal order with irrep_component == -1; their individual
 * wavefunctions are basis-dependent within the bundle. The aggregate WFN is
 * formed from their equal-weight RDM average. */
typedef struct aim_gasscf_multiplet_request {
    int32_t has_bundle_id;
    int64_t bundle_id;
    int32_t has_multiplicity;
    int32_t multiplicity;
    const char *symmetry_group;
    const char *symmetry_fingerprint;
    const char *irrep;
    int32_t irrep_dimension;
    int64_t multiplet_ordinal;
    double raw_weight;
} aim_gasscf_multiplet_request;

typedef struct aim_gasscf_ensemble_options {
    int32_t require_symmetry_restored; /* 1 requires complete equal-weight partners among positive-weight requests */
} aim_gasscf_ensemble_options;

/* The common active-space and convergence settings are copied. Its
 * `multiplicity` must be zero because each requested root carries its own spin
 * identity. State requests and their optional strings are deep-copied. */
AIM_API int32_t aim_gasscf_ensemble_spec_create(
    const aim_gasscf_spec *common_spec,
    size_t n_states,
    const aim_gasscf_state_request *states,
    const aim_gasscf_ensemble_options *options,
    aim_gasscf_ensemble_spec **spec_out);
/* Construct a state-average spec from complete named multiplets. This route
 * always requests symmetry restoration and rejects duplicate bundle IDs,
 * duplicate exact identities/ordinals, ambiguous identities and overflow in
 * the d*m root expansion. `state_count` reports the expanded partner count. */
AIM_API int32_t aim_gasscf_ensemble_spec_create_multiplets(
    const aim_gasscf_spec *common_spec,
    size_t n_multiplets,
    const aim_gasscf_multiplet_request *multiplets,
    aim_gasscf_ensemble_spec **spec_out);
/* One request: the lowest state of the totally symmetric irrep (Sigma+, or Sigma_g+) of the exact axial group of the seed,
 * of the given multiplicity, with weight one: "the symmetric ground state" of a linear molecule, by name. The seed must keep
 * the group on its orbitals: use aim_wfn_from_geometry_target(..., AIM_SCF_TARGET_FULL_GROUP, ...) for the compact built-in
 * basis, where the lowest stationary determinant of HF, CO and the like breaks it (a seed that does not keep it, or a
 * molecule that is not linear, returns AIM_ERR_UNSUPPORTED with the detail "symmetric_ground_unavailable"). The common
 * specification has multiplicity zero, as for aim_gasscf_ensemble_spec_create. The lowest root of the whole spin sector can
 * belong to another irrep and then is not the state of the molecule (a Delta state of HF in CAS(8,5) of the compact basis);
 * this request is the one that the symmetric partitions of the library mean. */
AIM_API int32_t aim_gasscf_ensemble_spec_create_symmetric_ground(
    const aim_wfn *seed_wfn, const aim_gasscf_spec *common_spec, int32_t multiplicity,
    aim_gasscf_ensemble_spec **spec_out);
AIM_API void aim_gasscf_ensemble_spec_destroy(aim_gasscf_ensemble_spec *spec);
AIM_API size_t aim_gasscf_ensemble_spec_state_count(const aim_gasscf_ensemble_spec *spec);
/* A multiplet's request and expanded state range are stable for the lifetime
 * of the spec. For ordinary state specs the multiplet count is zero and every
 * state-to-multiplet query returns -1. */
AIM_API size_t aim_gasscf_ensemble_spec_multiplet_count(const aim_gasscf_ensemble_spec *spec);
AIM_API int32_t aim_gasscf_ensemble_spec_multiplet_request(
    const aim_gasscf_ensemble_spec *spec,
    size_t multiplet_index,
    aim_gasscf_multiplet_request *request_out);
AIM_API int32_t aim_gasscf_ensemble_spec_multiplet_state_range(
    const aim_gasscf_ensemble_spec *spec,
    size_t multiplet_index,
    size_t *first_state_out,
    size_t *state_count_out);
AIM_API int32_t aim_gasscf_ensemble_spec_state_multiplet_index(
    const aim_gasscf_ensemble_spec *spec,
    size_t state_index);
/* Returned label pointers borrow storage from `spec` and remain valid until it
 * is destroyed. Request order and caller IDs are retained exactly. */
AIM_API int32_t aim_gasscf_ensemble_spec_state_request(
    const aim_gasscf_ensemble_spec *spec,
    size_t index,
    aim_gasscf_state_request *request_out);
AIM_API double aim_gasscf_ensemble_spec_normalized_weight(
    const aim_gasscf_ensemble_spec *spec,
    size_t index);
AIM_API int32_t aim_gasscf_ensemble_spec_requires_symmetry_restored(
    const aim_gasscf_ensemble_spec *spec);

typedef struct aim_gasscf_spin_character {
    int32_t multiplicity;             /* 2S+1 character label, not necessarily conserved */
    double probability;               /* nonnegative projection weight */
} aim_gasscf_spin_character;

typedef struct aim_gasscf_ensemble_state_info {
    size_t request_index;
    int64_t state_id;
    int32_t has_multiplicity;
    int32_t multiplicity;             /* exact only when has_multiplicity is 1 */
    const char *requested_symmetry_group;
    const char *resolved_symmetry_group;
    const char *requested_symmetry_fingerprint;
    const char *resolved_symmetry_fingerprint;
    const char *requested_irrep;      /* borrowed from result; NULL when request was unconstrained */
    const char *resolved_irrep;       /* borrowed from result; NULL when unresolved */
    int32_t irrep_dimension;
    int32_t irrep_component;
    const char *requested_spin_sector;/* borrowed from result */
    const char *resolved_spin_sector; /* borrowed from result */
    int32_t ordinal_kind;
    int64_t ordinal;
    int32_t ordinal_index_base;
    int32_t has_resolved_sector_ordinal;
    int64_t resolved_sector_ordinal;  /* zero-based rank in the sector defined by the selected solver */
    double raw_weight;
    double normalized_weight;
    int32_t selected;
    int32_t solved;
    int32_t converged;
    int32_t status;
    int32_t has_physical_energy;
    double physical_energy_hartree;
    int32_t has_solver_root_value;
    double solver_root_value_hartree; /* root value used by solver, before physical total-energy reporting */
    int32_t has_s2_expectation;
    double s2_expectation;
    int32_t has_root_follow_overlap;
    double root_follow_overlap;       /* absolute overlap magnitude in [0, 1] */
    size_t n_spin_characters;
    const aim_gasscf_spin_character *spin_characters; /* borrowed until result destruction */
    char detail[200];
} aim_gasscf_ensemble_state_info;

typedef struct aim_gasscf_ensemble_report {
    int32_t converged;
    int32_t symmetry_restored;        /* positive-weight partner multiplets were complete, equal-weight and verified */
    int32_t iterations;
    size_t n_states;
    int32_t n_inactive;
    int32_t n_active_orbitals;
    int32_t n_active_electrons;
    int32_t has_aggregate_energy;
    double aggregate_energy_hartree;  /* normalized weighted sum of physical root energies */
    int32_t has_orbital_objective;
    double orbital_objective_hartree; /* normalized weighted sum of solver root values */
    int32_t has_orbital_grad_max;
    double orbital_grad_max;
    int32_t status;
    char detail[200];
} aim_gasscf_ensemble_report;

/* Experimental preview for 0.0.4: run a joint state-averaged GASSCF optimization. A successful result owns one
 * state-specific WFN per solved request, including that root's own RDMs, plus
 * a separate aggregate WFN. Zero-weight roots remain in the result and retain
 * their own WFN/RDM; their normalized weight is exactly zero.
 *
 * The aggregate WFN represents rho_ens = sum_i w_i rho_i and, when exact pair
 * data are available, Gamma2_ens = sum_i w_i Gamma2_i. It never reconstructs
 * the ensemble 2-RDM from the averaged 1-RDM. Its physical energy is the
 * normalized weighted sum of root energies; the optimization objective is
 * reported separately because a solver root value can include a tracking shift.
 *
 * Each result accessor below returns borrowed data valid until result destroy.
 * A NULL result means the solve failed or was not accepted; report_out still
 * records the status and detail when supplied. This joint state-averaged
 * Newton route is outside the stable scalar GASSCF qualification. */
AIM_API aim_gasscf_ensemble_result *aim_wfn_run_gasscf_ensemble(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_ensemble_spec *spec,
    aim_gasscf_ensemble_report *report_out);

/* Static electric response of a clamped-nucleus, spin-free scalar ensemble.
 * The Hamiltonian is H(0) - F.mu. Dipoles include the nuclei and refer to
 * the Cartesian origin. Tensor entry 3*a+b is d<mu_a>/dF_b in atomic units.
 * Each root follows its own CI eigenvector and the common stationary
 * orbitals. A root's expectation derivative along this path can differ
 * from its relaxed energy curvature and need not be symmetric. */
typedef struct aim_gasscf_electric_state {
    int64_t state_id;
    double normalized_weight;
    double dipole_au[3];
    double energy_derivative_au[3];   /* dE_i/dF, including motion of the shared orbitals */
    double dipole_derivative_au[9];
    int32_t ci_tangent_dimension;       /* other states of the same exact spin */
    int32_t negative_ci_gaps;           /* states lower in that spin space */
    double minimum_abs_ci_gap_hartree;  /* NaN when the tangent is empty */
} aim_gasscf_electric_state;

typedef struct aim_gasscf_electric_report {
    int32_t status;
    size_t n_states;
    int32_t n_orbital_pairs;
    int32_t negative_orbital_curvatures; /* negative modes of the reduced response Hessian */
    double dipole_au[3];
    double polarizability_au[9];       /* normalized sum, -d^2 E_ens / dF_a dF_b */
    double minimum_abs_orbital_curvature; /* reduced Hessian, NaN without pairs */
    double orbital_gradient_max;        /* all pairs, including non-scalar irreps */
    double max_gradient_defect;         /* weighted root gradients vs generalized Fock */
    double max_mixed_defect;            /* integral derivative vs transition RDM contraction */
    double max_equation_residual;       /* largest absolute CP equation residual */
    double max_reciprocity_defect;      /* largest absolute ensemble alpha_ab - alpha_ba */
} aim_gasscf_electric_report;

/* Run the same optimization once and solve the joint linear response
 * before releasing the converged integral and determinant workspaces.
 * states_out must hold the request count, in request order, including
 * zero-weight roots. Both electric outputs are required. Only a non-NULL
 * result makes the moments and their derivatives available. The optional
 * report_out describes the optimization. If only the response fails,
 * report_out still records convergence and electric_out->status gives
 * the response failure. Unresolved same-spin degeneracy or singular
 * physical response sets that status to AIM_ERR_PRECISION.
 * This dense route is bounded to 4096 determinants per spin block (the
 * library maximum; the CI resolvent is the full spectrum of the block, which
 * costs minutes at the bound) and 4096 nonredundant orbital rotations. */
AIM_API aim_gasscf_ensemble_result *aim_wfn_run_gasscf_ensemble_electric(
    aim_ctx *ctx, const aim_wfn *seed_wfn, const aim_gasscf_ensemble_spec *spec,
    size_t state_capacity, aim_gasscf_electric_state *states_out,
    aim_gasscf_electric_report *electric_out, aim_gasscf_ensemble_report *report_out);
AIM_API void aim_gasscf_ensemble_result_destroy(aim_gasscf_ensemble_result *result);
AIM_API size_t aim_gasscf_ensemble_result_state_count(const aim_gasscf_ensemble_result *result);
AIM_API int32_t aim_gasscf_ensemble_result_state_info(
    const aim_gasscf_ensemble_result *result,
    size_t index,
    aim_gasscf_ensemble_state_info *info_out);
AIM_API int32_t aim_gasscf_ensemble_result_state_request(
    const aim_gasscf_ensemble_result *result,
    size_t index,
    aim_gasscf_state_request *request_out);
AIM_API size_t aim_gasscf_ensemble_result_multiplet_count(const aim_gasscf_ensemble_result *result);
AIM_API int32_t aim_gasscf_ensemble_result_multiplet_request(
    const aim_gasscf_ensemble_result *result,
    size_t multiplet_index,
    aim_gasscf_multiplet_request *request_out);
AIM_API int32_t aim_gasscf_ensemble_result_multiplet_state_range(
    const aim_gasscf_ensemble_result *result,
    size_t multiplet_index,
    size_t *first_state_out,
    size_t *state_count_out);
AIM_API int32_t aim_gasscf_ensemble_result_state_multiplet_index(
    const aim_gasscf_ensemble_result *result,
    size_t state_index);
AIM_API const aim_wfn *aim_gasscf_ensemble_result_state_wfn(
    const aim_gasscf_ensemble_result *result,
    size_t index);
AIM_API const aim_wfn *aim_gasscf_ensemble_result_aggregate_wfn(
    const aim_gasscf_ensemble_result *result);
AIM_API int32_t aim_gasscf_ensemble_result_report(
    const aim_gasscf_ensemble_result *result,
    aim_gasscf_ensemble_report *report_out);

#ifdef __cplusplus
}
#endif

#endif /* AIM_GASSCF_ENSEMBLE_H */
