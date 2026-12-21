/*
 * aim_gasscf_ci_manifold.h — Exact multi-root CI manifold derivatives
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_CI_MANIFOLD_H
#define AIM_GASSCF_CI_MANIFOLD_H

#include "aim_gasscf_multiroot.h"

enum aim_gasscf_ci_tangent_mode {
    AIM_GASSCF_CI_TANGENT_STIEFEL = 1,
    AIM_GASSCF_CI_TANGENT_PROJECTIVE = 2
};

/* Orthonormal coordinates for the exact image of a certified orthogonal
 * projector.  An identity image is stored implicitly.  Non-identity bases
 * use column vectors in ambient coordinates and are certified complete by
 * projecting every ambient coordinate vector. */
typedef struct aim_gasscf_projected_basis aim_gasscf_projected_basis;

/* Induced action of one finite spatial operation on a root-major determinant
 * batch. The context owns the exact determinant action plan. */
typedef int32_t (*aim_gasscf_ci_group_action_fn)(
    void *context, int32_t operation, int32_t n_det, int32_t n_roots,
    const double *input_root_major, double *output_root_major);

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_basis_create(
    int32_t n_ambient,
    aim_gas_ci_batch_op_fn projector,
    void *projector_context,
    double tolerance,
    aim_gasscf_projected_basis **basis_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_basis_create_bounded(
    int32_t n_ambient,
    aim_gas_ci_batch_op_fn projector,
    void *projector_context,
    double tolerance,
    int32_t maximum_rank,
    aim_gasscf_projected_basis **basis_out,
    int32_t *rank_out);
AIM_INTERNAL AIM_MAYBE_UNUSED aim_gasscf_projected_basis *aim_gasscf_projected_basis_identity(int32_t n);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_basis_rank(
    const aim_gasscf_projected_basis *basis);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_basis_is_identity(
    const aim_gasscf_projected_basis *basis);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_basis_lift(
    const aim_gasscf_projected_basis *basis,
    int32_t n_vec,
    const double *reduced_root_major,
    double *ambient_root_major);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_basis_restrict(
    const aim_gasscf_projected_basis *basis,
    int32_t n_vec,
    const double *ambient_root_major,
    double *reduced_root_major);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_basis_defects(
    const aim_gasscf_projected_basis *basis,
    double *idempotence_out,
    double *orthogonality_out,
    double *completeness_out,
    double *trace_out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_gasscf_projected_basis_destroy(
    aim_gasscf_projected_basis *basis);

/* All C and tangent arrays use the multi-root solver's root-major layout
 * [n_roots][n_det]. The sector projector must be the exact commuting spin,
 * spatial-irrep, and GAS projector used by the caller's CI solve. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_manifold_validate(
    int32_t n_det,
    int32_t n_roots,
    const double *roots_root_major,
    const double *normalized_weights,
    aim_gas_ci_batch_op_fn sector_project,
    void *operator_context,
    double tolerance);

/* Project an ambient root-major vector into the exact-sector Stiefel tangent.
 * PROJECTIVE additionally removes vertical root rotations within each block of
 * exactly equal positive weights. Zero-weight roots retain their eigenvector
 * identity and are never quotiented by this operation. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_stiefel_project(
    int32_t n_det,
    int32_t n_roots,
    const double *roots_root_major,
    const double *normalized_weights,
    const double *ambient_root_major,
    int32_t mode,
    aim_gas_ci_batch_op_fn sector_project,
    void *operator_context,
    double tolerance,
    double *tangent_root_major_out);

/* Derive R_g = C^T D_g C for each operation and certify the root-space action.
 * Per-operation defects include the input root Gram, scaled root-span closure,
 * R_g orthogonality, and weighted-root-density invariance. R_all is
 * [n_ops][n_roots][n_roots]. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_root_representation(
    int32_t n_det,
    int32_t n_roots,
    int32_t n_ops,
    const double *roots_root_major,
    const double *normalized_weights,
    aim_gasscf_ci_group_action_fn group_action,
    void *action_context,
    double *R_all,
    double *operation_defect_out);

/* Orthogonal Reynolds projection onto D_g X R_g^T = X for the selected
 * operation indices. R_all uses the root_representation layout above. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_intertwiner_project(
    int32_t n_det,
    int32_t n_roots,
    int32_t n_ops,
    const int32_t *selected_ops,
    int32_t n_selected,
    const double *R_all,
    aim_gasscf_ci_group_action_fn group_action,
    void *action_context,
    const double *input_root_major,
    double *output_root_major);

/* Equivariant polar retraction X -> X (X^T X)^(-1/2). The exact finite-group
 * root representation is retained; singular Gram matrices refuse. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_equivariant_polar_retract(
    int32_t n_det,
    int32_t n_roots,
    int32_t n_ops,
    const int32_t *selected_ops,
    int32_t n_selected,
    const double *R_all,
    aim_gasscf_ci_group_action_fn group_action,
    void *action_context,
    const double *candidate_root_major,
    double tolerance,
    double *retracted_root_major_out,
    double *max_defect_out);

/* E = sum_r w_r <C_r|H|C_r>; gradient is the embedded-metric Riemannian
 * Stiefel gradient, including all physical unequal-weight root rotations. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_weighted_gradient(
    int32_t n_det,
    int32_t n_roots,
    const double *roots_root_major,
    const double *normalized_weights,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *operator_context,
    double tolerance,
    double *objective_out,
    double *gradient_root_major_out);

/* Exact CI-block HVP of the weighted Riemannian gradient. dH_roots is the
 * caller's analytic H' C contraction at the actual trial (zero for a pure CI
 * direction); H eta is obtained from h_apply. The kernel adds Stiefel
 * normalization curvature and projects into the requested tangent gauge. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_weighted_hvp(
    int32_t n_det,
    int32_t n_roots,
    const double *roots_root_major,
    const double *normalized_weights,
    const double *direction_root_major,
    const double *dH_roots_root_major,
    int32_t mode,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *operator_context,
    double tolerance,
    double *hvp_root_major_out);

/* Residual H C_r - E_r C_r for zero-weight roots only. Positive-weight rows
 * are returned as zero and remain governed solely by the weighted objective. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_zero_weight_residual(
    int32_t n_det,
    int32_t n_roots,
    const double *roots_root_major,
    const double *normalized_weights,
    const double *target_energies,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *operator_context,
    double tolerance,
    double *residual_root_major_out);

/* Analytic Jacobian action of the zero-weight eigenvector constraints. The
 * input direction is first projected into the exact Stiefel tangent. dH_roots
 * is H' C from the actual trial. Only zero-weight root rows are returned. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_zero_weight_response_jvp(
    int32_t n_det,
    int32_t n_roots,
    const double *roots_root_major,
    const double *normalized_weights,
    const double *target_energies,
    const double *direction_root_major,
    const double *dH_roots_root_major,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *operator_context,
    double tolerance,
    double *response_root_major_out);

#endif /* AIM_GASSCF_CI_MANIFOLD_H */
