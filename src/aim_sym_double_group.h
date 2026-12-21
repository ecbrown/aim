/*
 * aim_sym_double_group.h -- the explicit double cover of a certified finite point group
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_SYM_DOUBLE_GROUP_H
#define AIM_SYM_DOUBLE_GROUP_H

#include "aim_internal.h"

/* This is the double cover of a certified finite orthogonal point group. A finite subgroup such as Oh does not stand in
 * for continuous spherical Spin(3) atomic sectors. Each element is (spatial_index, central_sign). The positive sheet is
 * stored at 2*k and the negative sheet at 2*k + 1. Time reversal is deliberately absent from this unitary group; its
 * spin matrix is returned separately and acts antiunitarily by J K. Matrices are row-major, split real and imaginary parts. */
typedef struct aim_sym_double_group {
    int32_t n_spatial;
    int32_t n_elements;
    int32_t central_element;
    int32_t *spatial_product;       /* [n_spatial * n_spatial] */
    int8_t  *lift_cocycle;          /* [n_spatial * n_spatial], q_i q_j = cocycle(i,j) q_ij */
    int32_t *product;               /* [n_elements * n_elements] */
    int32_t *inverse;               /* [n_elements] */
    int32_t *spatial_index;         /* [n_elements] */
    int8_t  *central_sign;          /* [n_elements], +1 or -1 */
    double  *matrix_re;             /* [n_elements * 16], 4-component spin action */
    double  *matrix_im;             /* [n_elements * 16] */
    double   max_spatial_residual;
    double   max_lift_residual;
    double   max_representation_residual;
} aim_sym_double_group;

AIM_INTERNAL int32_t aim_sym_double_group_build(const aim_sym_group *spatial, aim_sym_double_group *out);
AIM_INTERNAL void    aim_sym_double_group_destroy(aim_sym_double_group *group);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_double_group_real_irreps(
    const aim_sym_double_group *group, double tolerance, aim_sym_rep **rep_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_double_group_matrix(
    const aim_sym_double_group *group, int32_t element, double real_out[16], double imag_out[16]);
/* The exterior-power action of a complex one-electron matrix on a selected determinant. The occupied subspace must close
 * under U and remain orthonormal within tolerance; otherwise AIM_ERR_UNSUPPORTED is returned. No spin multiplicity is
 * inferred. `occupied` contains distinct zero-based column indices, and the returned phase is det(U_occ). */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_determinant_action(
    int32_t dimension, const double *matrix_re, const double *matrix_im, int32_t n_occupied,
    const int32_t *occupied, double tolerance, double *phase_re, double *phase_im, double *residual_out);
/* Return the unitary part J of time reversal T = J K, where K conjugates coefficients. J is block-diagonal in the
 * large and small components, has J^2 = -I, and is not a member of aim_sym_double_group. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sym_time_reversal_spinor(double real_out[16], double imag_out[16]);

#endif
