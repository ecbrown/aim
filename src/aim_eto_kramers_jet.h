/*
 * aim_eto_kramers_jet.h — degenerate Kramers spectral-projector response
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_ETO_KRAMERS_JET_H
#define AIM_ETO_KRAMERS_JET_H

#include "aim_internal.h"

#define AIM_ETO_KRAMERS_JET_COUNT 6
#define AIM_ETO_KRAMERS_MAX_DIM 128

/* Taylor-coefficient indices for (R,B) orders (0,0), (1,0), (0,1), (2,0),
 * (1,1), and (2,1). Coefficients are derivatives divided by r! b!. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eto_kramers_jet_index(int32_t r_order, int32_t b_order);

/*
 * Differentiate the orthogonal spectral projector onto the lowest isolated,
 * exactly two-dimensional eigenspace of a finite Hermitian H(R,B). The input
 * and output arrays have [AIM_ETO_KRAMERS_JET_COUNT][n][n] row-major entries
 * containing Taylor coefficients for H and P. The two lowest unperturbed
 * eigenvalues must agree to `degeneracy_tol * (1 + |E0|)` and must be
 * separated from the remaining spectrum by `gap_tol * (1 + |E0|)`.
 *
 * Projector idempotency P^2=P supplies the full matrix-valued subspace
 * normalization and fixes the gauge without choosing derivatives for either
 * Kramers vector. The response Sylvester equation is inverted only between
 * this pair and its external complement, so no internal 1/(E0-E0) factor is
 * formed. This exact helper is for a linear Hermitian operator in an
 * orthonormal coefficient space; it does not yet cover the energy-dependent
 * min-max pencil used by the production ETO solver.
 *
 * Output buffers are unchanged on failure. `AIM_ERR_PRECISION` indicates a
 * nondegenerate/unresolved pair, missing external gap, non-Hermitian input,
 * or a failed response residual check.
 */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_eto_kramers_projector_jet(
    int32_t n, const double *hamiltonian_taylor_re, const double *hamiltonian_taylor_im,
    double degeneracy_tol, double gap_tol,
    double *projector_taylor_re, double *projector_taylor_im);

#endif
