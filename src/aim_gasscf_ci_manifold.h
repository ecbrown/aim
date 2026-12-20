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
