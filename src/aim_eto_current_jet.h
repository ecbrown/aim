/*
 * aim_eto_current_jet.h — local Dirac current response Taylor algebra
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_ETO_CURRENT_JET_H
#define AIM_ETO_CURRENT_JET_H

#include "aim_internal.h"

#define AIM_ETO_CURRENT_R_JET_COUNT 3

typedef struct aim_eto_complex_spinor_r_jet {
    double re[AIM_ETO_CURRENT_R_JET_COUNT][2];
    double im[AIM_ETO_CURRENT_R_JET_COUNT][2];
} aim_eto_complex_spinor_r_jet;

/* London phase 0.5*(G x r)_direction at fixed prolate coordinates, with
 * a=R/2. Taylor coefficients are returned through R². */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eto_gauge_phase_taylor(
    double R_bohr, double u, double theta, double phi, int32_t direction,
    const double gauge_origin_bohr[3], double phase_taylor[3]);

/* Differentiate the Hermitian-conjugate-reduced cross-component response
 * Re(L_B^dagger sigma S + L^dagger sigma S_B) once with respect to the
 * magnetic perturbation and twice with respect to R. This is the per-member
 * convention used by the spin-averaged Kramers loop in aim_eto_nmr_analytic;
 * callers retain the pair sum and its scale. The four spinor jets are the
 * field-free large/small pair and their magnetic responses, each in Taylor
 * form. The gauge phase is applied to both response spinors as i*theta times
 * the field-free spinor. Output is [R order][x,y,z]. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eto_dirac_current_b_jet(
    double current_scale, const aim_eto_complex_spinor_r_jet *large,
    const aim_eto_complex_spinor_r_jet *small,
    const aim_eto_complex_spinor_r_jet *large_b,
    const aim_eto_complex_spinor_r_jet *small_b,
    const double phase_taylor[3], double current_taylor[3][3]);

#endif
