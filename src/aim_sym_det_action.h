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

/* Apply the plan to n_vec root-major vectors. Input and output may alias. No n_det-by-n_det action is formed. */
AIM_INTERNAL int32_t aim_sym_det_action_plan_apply(
    const aim_sym_det_action_plan *plan, int32_t n_vec, const double *in_root_major, double *out_root_major);

AIM_INTERNAL void aim_sym_det_action_plan_destroy(aim_sym_det_action_plan *plan);

#endif /* AIM_SYM_DET_ACTION_H */
