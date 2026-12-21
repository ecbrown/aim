/*
 * aim_sym_det_action.h -- private matrix-free action of an orbital symmetry on CI determinants
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_SYM_DET_ACTION_H
#define AIM_SYM_DET_ACTION_H

#include "aim_internal.h"

typedef struct aim_sym_det_action_plan aim_sym_det_action_plan;

/* Create the induced spin-resolved determinant action of one real orbital operation U. U is row-major, with U[p,q]
 * the amplitude of output orbital p in input orbital q. orb_space gives the closed orbital subspace of each orbital;
 * a NULL orb_space treats the whole active space as one closed subspace. tol is in (0, 1e-6]. The caller's determinant
 * order is retained.
 * create checks U^T U, inter-space leakage, and the presence of every determinant paired by a nontrivial factor. */
AIM_INTERNAL int32_t aim_sym_det_action_plan_create(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *orb_space, const double *U, double tol, aim_sym_det_action_plan **plan_out);

/* Diagnostic companion used by the joint solver's bounded failure report. The reason is empty on success. */
AIM_INTERNAL int32_t aim_sym_det_action_plan_create_diagnostic(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    const int32_t *orb_space, const double *U, double tol, aim_sym_det_action_plan **plan_out,
    char *reason_out, size_t reason_cap);

/* Apply the plan to n_vec root-major vectors. Input and output may alias. No n_det-by-n_det action is formed. */
AIM_INTERNAL int32_t aim_sym_det_action_plan_apply(
    const aim_sym_det_action_plan *plan, int32_t n_vec, const double *in_root_major, double *out_root_major);

AIM_INTERNAL void aim_sym_det_action_plan_destroy(aim_sym_det_action_plan *plan);

/* Both spin strings must be closed under either direction of p <-> q.
 * This uses the same determinant hash as the real orbital action. */
AIM_INTERNAL int32_t aim_sym_det_action_check_pair(
    const aim_sym_det_action_plan *plan, int32_t p, int32_t q);

/* Convert real orbital modes (p,q) to (p +/- i q)/sqrt(2) in place on
 * root-major complex determinant coefficients, or apply the inverse.
 * Requires p < q and a prior successful check_pair. */
AIM_INTERNAL int32_t aim_sym_det_action_circular_pair(
    const aim_sym_det_action_plan *plan, int32_t p, int32_t q, int32_t inverse,
    int32_t n_vec, double *re, double *im);

#endif /* AIM_SYM_DET_ACTION_H */
