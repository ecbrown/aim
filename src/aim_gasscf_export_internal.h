/*
 * aim_gasscf_export_internal.h — State and ensemble GASSCF density export
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_EXPORT_INTERNAL_H
#define AIM_GASSCF_EXPORT_INTERNAL_H

#include "aim_gasscf_ensemble_internal.h"

/* All inputs are borrowed for this call. The caller has checked CI sectors,
 * multiplets and restored tensor covariance when claimed. states is in spec
 * order. C_mo begins with [inactive,active] rows in the prototype AO basis.
 * gamma1_act and gamma2_act are the active spin sums D[p,q] and P[p,q,r,s]
 * in chemist order, with ordered particle-counting traces. For a pure root
 * gamma_spin_act is D_alpha - D_beta in its highest M_S=S sector. SIZE_MAX
 * selects the ensemble, with separate normalized sums of D and P, and NULL
 * spin density. The caller owns *out on success. Failure leaves *out NULL. */
AIM_INTERNAL int32_t aim_gasscf_export_wfn(
    const aim_wfn *proto, const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_ensemble_state_output *states, const aim_gasscf_ensemble_report *report,
    size_t state_index, const double *C_mo, const double *gamma1_act,
    const double *gamma_spin_act, const double *gamma2_act, aim_wfn **out);

/* Private legacy-API opt-in for exporting one valid last accepted trial. The
 * archive preserves solved=1, converged=0 and AIM_ERR_CONVERGE explicitly. */
AIM_INTERNAL int32_t aim_gasscf_export_wfn_partial(
    const aim_wfn *proto, const aim_gasscf_ensemble_spec *spec,
    const aim_gasscf_ensemble_state_output *states, const aim_gasscf_ensemble_report *report,
    size_t state_index, const double *C_mo, const double *gamma1_act,
    const double *gamma_spin_act, const double *gamma2_act, aim_wfn **out);

/* Check the final products in the common active basis before transferring
 * their ownership. Every requested state, including spectators, is required. */
AIM_INTERNAL int32_t aim_gasscf_export_check_average(
    const aim_gasscf_ensemble_spec *spec, aim_wfn *const *state_wfns, const aim_wfn *aggregate_wfn);

#endif /* AIM_GASSCF_EXPORT_INTERNAL_H */
