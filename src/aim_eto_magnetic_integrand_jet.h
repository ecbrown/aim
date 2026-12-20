/*
 * aim_eto_magnetic_integrand_jet.h — composed Dirac current and moving-kernel jets
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_ETO_MAGNETIC_INTEGRAND_JET_H
#define AIM_ETO_MAGNETIC_INTEGRAND_JET_H

#include "aim_eto_biot_savart_jet.h"
#include "aim_eto_current_jet.h"

/* Form the Taylor coefficients through R^2 of one Cartesian component of the
 * prolate Biot–Savart current integrand. `dimensionless_measure` contains the
 * fixed-coordinate prolate Jacobian and quadrature weights; the exact moving
 * nucleus factor and its R derivative are supplied by the kernel helper.
 * The current is the Hermitian-conjugate-reduced first magnetic response for
 * one member of a Kramers pair. `direction` selects both the field direction
 * used in the London phase and the measured cross-product component.
 * `kernel_scale` and `current_scale` preserve the caller's physical unit
 * conventions. The output is [Taylor R order], with derivatives divided by
 * factorial, and remains unchanged on failure. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eto_dirac_magnetic_bs_integrand_jet(
    double R_bohr, double u, double theta, double phi, int32_t nuclear_z_sign,
    double dimensionless_measure, double kernel_scale, int32_t direction,
    double current_scale,
    const aim_eto_complex_spinor_r_jet *large,
    const aim_eto_complex_spinor_r_jet *small,
    const aim_eto_complex_spinor_r_jet *large_b,
    const aim_eto_complex_spinor_r_jet *small_b,
    const double gauge_origin_bohr[3], double integrand_taylor[3]);

#endif
