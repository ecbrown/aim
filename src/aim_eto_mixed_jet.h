/*
 * aim_eto_mixed_jet.h — stationary nonlinear-pencil mixed-response jets
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_ETO_MIXED_JET_H
#define AIM_ETO_MIXED_JET_H

#include "aim_internal.h"

/* Taylor coefficients (derivatives divided by factorials) of P(E,R,F),
 * ordered by total degree and then lexicographically in (R,E,F). */
#define AIM_ETO_MIXED_PARTIAL_COUNT 35
#define AIM_ETO_MIXED_BIVAR_COUNT 15
#define AIM_ETO_MIXED_MAX_DIM 128

/* Return a flattened coefficient index for total degree <= 4, or -1. */
AIM_INTERNAL int32_t aim_eto_mixed_partial_index(int32_t r_order, int32_t e_order, int32_t f_order);
AIM_INTERNAL int32_t aim_eto_mixed_bivar_index(int32_t r_order, int32_t f_order);

/*
 * Evaluate the fourth-order stationary energy jet E_RRFF of a real symmetric
 * nonlinear pencil P(E,R,F)c=0. `partial_taylor` has
 * [AIM_ETO_MIXED_PARTIAL_COUNT][n][n] row-major entries. Each matrix block is
 * the Taylor coefficient of dR^r dE^e dF^f (the derivative divided by
 * r!e!f!), where its flattened index is returned by
 * aim_eto_mixed_partial_index().
 *
 * c0 may have any nonzero scale, but must span a simple kernel of P(E0,R0,F0).
 * It is rescaled internally to the physical nonlinear-pencil normalization
 * c0^T(-P_E)c0=1. A simple root requires a one-dimensional kernel and
 * -c0^T P_E c0 > 0. Degenerate, non-isolated, or numerically unresolved roots
 * are refused with AIM_ERR_PRECISION.
 *
 * Optional `c_taylor_out` and `e_taylor_out` receive response coefficients
 * through total degree two in (R,F), stored in the first six positions of the
 * bivariate coefficient ordering (higher positions are zero). The coefficient
 * arrays have extents [AIM_ETO_MIXED_BIVAR_COUNT][n] and
 * [AIM_ETO_MIXED_BIVAR_COUNT], respectively. `d4E_dR2dF2_out` receives the
 * ordinary derivative, not its Taylor coefficient.
 */
AIM_INTERNAL int32_t aim_eto_stationary_pencil_jet_rrff(
    int32_t n, const double *partial_taylor, const double *c0,
    double *c_taylor_out, double *e_taylor_out, double *d4E_dR2dF2_out);

#endif
