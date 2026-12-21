/*
 * aim_gasscf_ensemble_internal.h — Private solver/result construction seam
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_ENSEMBLE_INTERNAL_H
#define AIM_GASSCF_ENSEMBLE_INTERNAL_H

#include "aim_internal.h"
#include "aim/gasscf_ensemble.h"

AIM_INTERNAL AIM_MAYBE_UNUSED const aim_gasscf_spec *aim_gasscf_ensemble_spec_common_internal(
    const aim_gasscf_ensemble_spec *spec);
AIM_INTERNAL int32_t aim_gasscf_ensemble_symmetry_catalog_from_rep_internal(
    const aim_sym_rep *rep, const char *group, int32_t operation_count,
    const char *parent_group, int32_t parent_order,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out);
AIM_INTERNAL int32_t aim_gasscf_ensemble_symmetry_catalog_create_for_spec_internal(
    aim_ctx *ctx, const aim_wfn *seed_wfn, const aim_gasscf_spec *space_spec,
    aim_gasscf_ensemble_symmetry_catalog **catalog_out);

typedef struct aim_gasscf_ensemble_state_output {
    size_t request_index;
    int32_t two_spin_S;               /* exact 2S for spin-free roots; -1 when not exact */
    const char *symmetry_group;
    const char *symmetry_fingerprint;
    const char *irrep;
    const char *spin_sector;
    int32_t irrep_dimension;
    int32_t irrep_component;
    double raw_weight;
    double normalized_weight;
    const void *topology_identity;    /* private identity for the root's determinant topology */
    size_t n_ci_coefficients;
    const double *ci_coefficients_real; /* normalized sector-local vector, borrowed for this call */
    const double *ci_coefficients_imag; /* optional, same length */
    const size_t *scatter_map;        /* optional map from this vector into a shared determinant list */
    int32_t has_resolved_sector_ordinal;
    int64_t resolved_sector_ordinal;
    int32_t solved;
    int32_t converged;
    int32_t status;
    int32_t has_physical_energy;
    double physical_energy_hartree;
    int32_t has_solver_root_value;
    double solver_root_value_hartree;
    int32_t has_s2_expectation;
    double s2_expectation;
    int32_t has_root_follow_overlap;
    double root_follow_overlap;
    size_t n_spin_characters;
    const aim_gasscf_spin_character *spin_characters;
    const char *detail;
} aim_gasscf_ensemble_state_output;

/* The solver passes one work record per request while its determinant vectors
 * and scatter maps are still live. The result copies scalar diagnostics and
 * spin characters only; it does not retain topology/CI pointers. On success,
 * ownership of every non-NULL WFN in `state_wfns` and of `aggregate_wfn`
 * transfers to the result. On failure, the caller retains all handles. Inputs
 * are copied, and the spec may be destroyed immediately after this call. The
 * state array length is the spec's request count. */
AIM_INTERNAL AIM_MAYBE_UNUSED aim_gasscf_ensemble_result *aim_gasscf_ensemble_result_create_owned(
    const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_ensemble_state_output *states,
    aim_wfn *const *state_wfns,
    aim_wfn *aggregate_wfn,
    const aim_gasscf_ensemble_report *report);

/* Transfer one state wavefunction to an internal scalar caller. The result
 * keeps every other state and the aggregate WFN under its normal ownership. */
AIM_INTERNAL aim_wfn *aim_gasscf_ensemble_result_take_state_wfn(
    aim_gasscf_ensemble_result *result, size_t index);

#endif /* AIM_GASSCF_ENSEMBLE_INTERNAL_H */
