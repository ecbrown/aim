/*
 * aim_eto_kramers_pencil_jet.h — matrix-normalized degenerate nonlinear-pencil response
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_ETO_KRAMERS_PENCIL_JET_H
#define AIM_ETO_KRAMERS_PENCIL_JET_H

#include "aim_internal.h"

#define AIM_ETO_KRAMERS_PENCIL_PARTIAL_COUNT 15
#define AIM_ETO_KRAMERS_PENCIL_JET_COUNT 6
#define AIM_ETO_KRAMERS_PENCIL_MAX_DIM 128

/* Partial Taylor index for P(E,R,B); valid entries satisfy 0<=R<=2,
 * 0<=B<=1, and R+E+B<=3. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eto_kramers_pencil_partial_index(
    int32_t r_order, int32_t e_order, int32_t b_order);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eto_kramers_pencil_jet_index(
    int32_t r_order, int32_t b_order);

/* Compute the normalized two-column response frame and Hermitian energy
 * correction matrix jets of an isolated double root E0 of a complex Hermitian
 * nonlinear pencil P(E,R,B) through (R²,B). Input P blocks are partial Taylor
 * coefficients of P(E0+dE,R0+dR,B0+dB), and outputs are Taylor coefficients
 * (derivative divided by factorial), with layouts [partial][n][n],
 * [response][n][2], and [response][2][2]. `root_seed` is an arbitrary
 * full-rank frame in the two-dimensional kernel, laid out [n][2].
 * The returned frame obeys the matrix physical norm
 *   -C^dagger [P(E_L)-P(E_R)]/(E_L-E_R) C = I_2,
 * interpreted by analytic continuation on the diagonal and coefficientwise
 * as the energy divided difference acting on the left and right columns,
 * and the symmetric metric gauge that sets the anti-Hermitian part of each
 * base-frame overlap to zero. The reduced bordered solve couples only to the
 * external complement; no Kramers-internal energy denominator is formed.
 *
 * This handles the nonlinear energy-dependent normalization needed by ETO,
 * but it does not build the prolate partial P(E,R,B) integrals or current
 * operator. Buffers are unchanged on failure. `AIM_ERR_PRECISION` reports a
 * kernel dimension other than two, unresolved external gap, nonpositive
 * physical metric, non-Hermitian energy response, or failed residuals.
 */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eto_kramers_pencil_jet(
    int32_t n, const double *partial_taylor_re, const double *partial_taylor_im,
    const double *root_seed_re, const double *root_seed_im,
    double kernel_tol, double gap_tol,
    double *frame_taylor_re, double *frame_taylor_im,
    double *energy_taylor_re, double *energy_taylor_im);

#endif
