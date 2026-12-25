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

/* Compensated real CI inner product shared by the manifold and joint
 * ensemble retraction implementations. */
AIM_INTERNAL double aim_gasscf_ci_dot(int32_t n, const double *a, const double *b);

/* A linear operator applied in place to a vector: the tangent projections of the joint solver. */
typedef int32_t (*aim_gasscf_inplace_fn)(void *context, int32_t n, double *vector);

/* Apply a linear operator in place to the vector scaled by a power of two to a two-norm below one, and scale the result back. A
 * vector of at most unit norm is passed as it is, and a vector whose norm is not finite is passed as it is (the operator
 * refuses it). The certificates of the tangent projections are tolerances on quantities that are linear in the vector they
 * project, and several are absolute (the consistency of the Stiefel constraints, the defect of the gauge, the defect of the
 * symmetry action); a Krylov solver rescales its directions freely, so the verdict of an absolute tolerance on a linear quantity
 * was a verdict on the normalization of the vector and not on the vector. The scaling is exact in binary floating point, so the
 * result is the one of the unscaled call wherever that call certifies, and only a verdict that depended on the scale changes. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_apply_at_unit_scale(
    int32_t n, double *vector, aim_gasscf_inplace_fn operation, void *context);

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
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_basis_restrict_diagonal(
    const aim_gasscf_projected_basis *basis,
    const double *ambient_diagonal,
    double *reduced_diagonal);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_basis_defects(
    const aim_gasscf_projected_basis *basis,
    double *idempotence_out,
    double *orthogonality_out,
    double *completeness_out,
    double *trace_out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_gasscf_projected_basis_destroy(
    aim_gasscf_projected_basis *basis);

/* The supported range of the dense minimum certificate. A projected tangent of at most this rank is certified by one exact
 * Hessian-vector product per direction and a full eigensolve (the cost is the products); a larger rank, or a scratch estimate
 * above the byte limit, refuses the minimum claim. Raised from 512 for 1.1.1: the rank bound was a limit of the range, not of
 * the method (CONVENTIONS.md, joint scalar GASSCF). */
enum { AIM_GASSCF_MINIMUM_CERTIFICATE_MAX_RANK = 1024 };
#define AIM_GASSCF_MINIMUM_CERTIFICATE_SCRATCH_BYTES ((size_t)64u * 1024u * 1024u)

typedef struct aim_gasscf_projected_hessian_report {
    int32_t rank;
    int32_t hvp_applications;
    size_t workspace_bytes; /* certificate-owned dense scratch bound; excludes callbacks and provider internals */
    double symmetry_defect;
    double symmetry_scale;
    double minimum_eigenvalue;
    double maximum_eigenvalue;
    const char *failure_stage; /* borrowed static label, NULL on success */
} aim_gasscf_projected_hessian_report;

/* Certify positivity by constructing a complete orthonormal basis of the exact projected tangent, applying the
 * exact HVP to every basis vector, checking the dense projected Hessian symmetry, and diagonalizing its full
 * spectrum. A lowest eigenvalue below the negative relative cutoff returns AIM_ERR_CONVERGE. The rank and workspace
 * bounds are internal resource limits, not approximations to the stability test. Projector/HVP callback scratch and
 * opaque eigensolver-provider allocations are outside the reported certificate-local scratch bound. */
/* The rank of a certified orthogonal projector: its trace, which must be an integer to the check tolerance of the basis. One
 * application of the projector per coordinate and no basis; AIM_ERR_PRECISION if the trace is not an integer. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_rank_count(
    int32_t n_ambient,
    aim_gas_ci_batch_op_fn projector,
    void *projector_context,
    double tolerance,
    int32_t *rank_out);

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_projected_hessian_certify_minimum(
    int32_t n_ambient,
    aim_gas_ci_batch_op_fn projector,
    void *projector_context,
    aim_newton_hvp_fn hessian_vector,
    void *hessian_context,
    double projector_tolerance,
    int32_t maximum_rank,
    size_t maximum_workspace_bytes,
    double symmetry_relative_tolerance,
    double negative_relative_tolerance,
    aim_gasscf_projected_hessian_report *report_out);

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

/* Orthogonally project positive-root and zero-weight-root tangent blocks onto
 * their exact projector images and the joint Stiefel tangent. `positive_project`
 * is the caller's orthogonal projector onto its already symmetry-reduced
 * positive-root tangent; `zero_project` is the exact sector projector for the
 * zero-root block. Both callbacks operate root-major and must be self-adjoint
 * idempotent projectors. The constraint Gram pseudoinverse discards only
 * numerically null normals and refuses inconsistent null-space components. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_positive_zero_stiefel_project(
    int32_t n_det,
    int32_t n_positive,
    int32_t n_zero,
    const double *positive_roots_root_major,
    const double *zero_roots_root_major,
    const double *positive_ambient_root_major,
    const double *zero_ambient_root_major,
    aim_gas_ci_batch_op_fn positive_project,
    void *positive_context,
    aim_gas_ci_batch_op_fn zero_project,
    void *zero_context,
    double tolerance,
    double *positive_tangent_root_major_out,
    double *zero_tangent_root_major_out,
    double *max_defect_out);

/* Orthogonal projector onto the Stiefel tangent intersected with an exact
 * per-root projector image. Normals are projected through `base_project` and
 * a rank-aware Gram pseudoinverse imposes all positive-positive constraints. */
/* A cache of the Stiefel constraint normals of the two projections below, with the eigendecomposition of their Gram matrix. The
 * normals are the projections of the constraint directions built from the roots, and the Gram matrix is built from the
 * normals: they depend on the roots and on the projectors, not on the vector that is projected, and a Krylov solver projects a
 * hundred vectors at the same roots. The projections recomputed all of them for every vector (65 normals, each a nested
 * projection, for two positive and two zero-weight roots). An entry is addressed by the content of the roots (bit for bit) and
 * by the projector callbacks; a cache belongs to one family of projectors (one symmetry block of one solve), is not shared
 * between threads, and holds the last two sets of roots (the current point and a trial). The result of a call with a cache is the
 * result of a call without one, bit for bit: the cached values are the values that the call would have computed.
 * With verification on (aim_gasscf_stiefel_cache_set_verify: 1 for every hit, 2 for the first 25 hits and every hundredth) a hit is also
 * computed without the cache and compared bit for bit, and a difference is a refusal (AIM_ERR_PRECISION) that is counted. The
 * environment variable AIM_TEST_GASSCF_STIEFEL_CACHE_VERIFY ("1" or "sample") sets it for the caches that a solve creates. */
typedef struct aim_gasscf_stiefel_cache aim_gasscf_stiefel_cache;
AIM_INTERNAL AIM_MAYBE_UNUSED aim_gasscf_stiefel_cache *aim_gasscf_stiefel_cache_create(void);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_gasscf_stiefel_cache_destroy(aim_gasscf_stiefel_cache *cache);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_gasscf_stiefel_cache_set_verify(aim_gasscf_stiefel_cache *cache, int verify);
/* The verification of the caches that a solve creates from now on, unless AIM_TEST_GASSCF_STIEFEL_CACHE_VERIFY says otherwise (a test) */
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_gasscf_stiefel_cache_default_verify(int verify);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_gasscf_stiefel_cache_counters(
    const aim_gasscf_stiefel_cache *cache, int64_t *hits_out, int64_t *misses_out,
    int64_t *verified_out, int64_t *mismatches_out);

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_positive_zero_stiefel_project_cached(
    int32_t n_det,
    int32_t n_positive,
    int32_t n_zero,
    const double *positive_roots_root_major,
    const double *zero_roots_root_major,
    const double *positive_ambient_root_major,
    const double *zero_ambient_root_major,
    aim_gas_ci_batch_op_fn positive_project,
    void *positive_context,
    aim_gas_ci_batch_op_fn zero_project,
    void *zero_context,
    double tolerance,
    double *positive_tangent_root_major_out,
    double *zero_tangent_root_major_out,
    double *max_defect_out,
    aim_gasscf_stiefel_cache *cache);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_positive_stiefel_intersection_project_cached(
    int32_t n_det,
    int32_t n_roots,
    const double *roots_root_major,
    const double *ambient_root_major,
    aim_gas_ci_batch_op_fn base_project,
    void *base_context,
    double tolerance,
    double *tangent_root_major_out,
    double *max_defect_out,
    aim_gasscf_stiefel_cache *cache);

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_positive_stiefel_intersection_project(
    int32_t n_det,
    int32_t n_roots,
    const double *roots_root_major,
    const double *ambient_root_major,
    aim_gas_ci_batch_op_fn base_project,
    void *base_context,
    double tolerance,
    double *tangent_root_major_out,
    double *max_defect_out);

/* Quotient the certified equal-weight root-rotation gauge. The caller lists
 * only rotations allowed by exact spin/irrep/component identities. A listed
 * skew root generator is gauge when it commutes with every selected subgroup
 * root action. The returned tangent is projected orthogonally off that gauge
 * space; operations outside selected_ops are deliberately irrelevant. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_equal_weight_gauge_project(
    int32_t n_det,
    int32_t n_roots,
    const double *roots_root_major,
    int32_t n_ops,
    const int32_t *selected_ops,
    int32_t n_selected,
    const double *R_all,
    int32_t n_pairs,
    const int32_t *pair_i,
    const int32_t *pair_j,
    double tolerance,
    double *tangent_root_major_io,
    double *max_defect_out);

/* Lift an exact small root-by-irrep-component orthogonal projector through
 * the parent group algebra. The callback applies one root-pair component
 * matrix after projecting its determinant action into the requested parent
 * irrep. Coordinate entries are pairs (coordinate_root[i], component[i]). */
typedef int32_t (*aim_gas_ci_component_block_op_fn)(
    void *context, int32_t n_det, int32_t output_root, int32_t input_root,
    int32_t n_component, const double *component_operator,
    const double *input, double *output);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gasscf_ci_component_block_lift_project(
    int32_t n_det,
    int32_t n_roots,
    int32_t n_coordinate,
    int32_t n_component,
    const int32_t *coordinate_root,
    const int32_t *coordinate_component,
    const double *small_projector,
    aim_gas_ci_component_block_op_fn apply_component_block,
    void *component_context,
    const double *ambient_root_major,
    double tolerance,
    double *projected_root_major_out,
    double *max_defect_out);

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
