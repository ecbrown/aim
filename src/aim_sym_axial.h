/*
 * aim_sym_axial.h -- private continuous axial molecular symmetry
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_SYM_AXIAL_H
#define AIM_SYM_AXIAL_H

#include "aim_internal.h"

typedef struct aim_axial_frame {
    double pivot[3], axis[3], normal[3], mirror[9], match_tol;
    int32_t centrosymmetric;
} aim_axial_frame;

/* C is [n_mo][nao]. Columns of Q are the canonical real orbitals in the
 * input orthonormal MO basis. G = -i L_axis is real, G e = lambda o,
 * G o = -lambda e, F e = e, F o = -o. A Sigma orbital is its own partner.
 * parity is +1 (g), -1 (u), or 0 (no inversion). space labels need not
 * be consecutive. Give each inactive/GAS/external subspace its own label. */
typedef struct aim_axial_orbitals {
    aim_axial_frame frame;
    int32_t n_mo;
    int32_t *space, *lambda, *reflection, *parity, *partner;
    double *Q, *generator, *mirror_mo, *inversion_mo;
    double tolerance, defect;
} aim_axial_orbitals;

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_orbitals_create(
    const aim_wfn *wfn, const double *S, const double *h, int32_t n_mo,
    const double *C, const int32_t *orb_space, double tolerance, aim_axial_orbitals **out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_axial_orbitals_destroy(aim_axial_orbitals *plan);
/* Exact group average in the original MO basis, in place. The caller
 * retains its inactive/GAS/external tangent mask. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_orbitals_project(const aim_axial_orbitals *plan, double *K);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_orbitals_rotate(
    const aim_axial_orbitals *plan, double theta, double *U);

typedef struct aim_axial_ci aim_axial_ci;

/* Fixed N_alpha, N_beta with exact total S. The active window must not
 * cut an orbital subspace. Inactive orbitals below it are doubly occupied.
 * lambda = |Lambda|, parity as above. reflection +/-1 chooses Sigma+/-
 * or one real member of a nonzero-Lambda pair, 0 keeps both members.
 * Both actions take root-major arrays, allowing input/output aliasing.
 * The partner action is G_det / lambda after projection, so the partner
 * of the even member is odd and the reverse action has a minus sign. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_ci_create(
    const aim_axial_orbitals *plan, int32_t first_active, int32_t n_active,
    int32_t n_det, const uint32_t *det_a, const uint32_t *det_b, int32_t n_alpha, int32_t n_beta,
    int32_t two_S, int32_t lambda, int32_t parity, int32_t reflection, aim_axial_ci **out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_axial_ci_destroy(aim_axial_ci *sector);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_ci_rank(const aim_axial_ci *sector);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_ci_apply(
    void *sector, int32_t n_det, int32_t n_vec, const double *in, double *out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_ci_partner(
    void *sector, int32_t n_det, int32_t n_vec, const double *in, double *out);

/* Reuse the AO polynomial shell representation. With derivative_axis,
 * return dT/dtheta at zero about that axis (R must be the identity).
 * All centres must already be certified on axis. */
AIM_INTERNAL int32_t aim_sym_axial_ao_matrix(
    const aim_wfn *wfn, const double R[9], const double pivot[3], const double *derivative_axis,
    double match_tol, double *T, double *closure);

#endif /* AIM_SYM_AXIAL_H */
