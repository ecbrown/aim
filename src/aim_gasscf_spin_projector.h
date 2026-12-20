/*
 * aim_gasscf_spin_projector.h -- private exact total-spin projector for scalar GAS-CI vectors
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_SPIN_PROJECTOR_H
#define AIM_GASSCF_SPIN_PROJECTOR_H

#include "aim_internal.h"

typedef struct aim_gas_spin_projector aim_gas_spin_projector;

/* Build the projector onto one exact total-spin S sector of a fixed N_alpha/N_beta scalar GASSCF determinant list
 * (at most 12 active spatial orbitals).
 * target_two_spin_S is 2S. The operation is a polynomial of the exact matrix-free S^2 action. Every spin-flip partner
 * must occur in the caller's GAS determinant basis; non-closed spaces are refused. A zero tolerance selects 1e-10. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gas_spin_projector_create(
    int32_t n_orb, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    int32_t n_alpha, int32_t n_beta, int32_t target_two_spin_S, double tolerance,
    aim_gas_spin_projector **projector_out);

/* This has the aim_gas_ci_batch_op_fn signature and can be supplied as the multiroot spin_project callback when context
 * points directly to the plan. Call through an adapter when spatial and spin projectors share a composite context. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gas_spin_projector_apply(
    void *context, int32_t n_det, int32_t n_vec, const double *in_root_major, double *out_root_major);

AIM_INTERNAL void aim_gas_spin_projector_destroy(aim_gas_spin_projector *projector);
/* Exact rank over the supplied full GAS determinant basis, before an additional spatial-irrep projector. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gas_spin_projector_rank(const aim_gas_spin_projector *projector);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gas_spin_projector_target_two_spin_S(const aim_gas_spin_projector *projector);

#endif /* AIM_GASSCF_SPIN_PROJECTOR_H */
