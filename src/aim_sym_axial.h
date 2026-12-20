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
    uint64_t basis_hash[2];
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

/* Canonical scalar irrep identity bound to the exact certified group,
 * frame, geometry and ordered AO basis. MO gauge and GAS labels are
 * excluded. Sector existence in a particular CI space is checked by
 * aim_axial_ci_create. Use AIM_SYM_REP_FINGERPRINT_CAP and
 * AIM_SYM_REP_IDENTITY_CAP. sigma_reflection is +/-1 for Sigma, else 0.
 * Resolution accepts a requested dimension of 0 (infer), and returns
 * the CI reflection argument for component -1 (unspecified), 0 or 1. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_identity(
    const aim_axial_orbitals *p, int32_t lambda, int32_t parity, int32_t sigma_reflection,
    char *fingerprint, size_t fingerprint_cap, char *token, size_t token_cap, int32_t *dimension);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_resolve_identity(
    const aim_axial_orbitals *p, const char *fingerprint, const char *token,
    int32_t requested_dimension, int32_t component, int32_t *lambda, int32_t *parity,
    int32_t *reflection, int32_t *dimension);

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

/* One complete, normalized CI family in a common determinant basis,
 * ordered even then odd for nonzero Lambda. Member phases may differ.
 * Raw partner weights must match exactly. An all-zero family can be a
 * requested spectator in a larger ensemble. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_ci_multiplet_check(
    const aim_axial_ci *s, int32_t n_member, const double *ci, const double *energy,
    const double *raw_weight, double tolerance, double *defect);
/* Independent covariance check on caller-supplied real, spin-free,
 * weighted active 1- and 2-RDMs (dense n^2 and n^4 in input MO order). */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_rdm_check(
    const aim_axial_orbitals *p, int32_t first_active, int32_t n_active,
    const double *avg1, const double *avg2, double tolerance, double *defect);

/* Reuse the AO polynomial shell representation. With derivative_axis,
 * return dT/dtheta at zero about that axis (R must be the identity).
 * All centres must already be certified on axis. */
AIM_INTERNAL int32_t aim_sym_axial_ao_matrix(
    const aim_wfn *wfn, const double R[9], const double pivot[3], const double *derivative_axis,
    double match_tol, double *T, double *closure);

/* Complete 2c/4c Gaussian spinor subspaces. Columns of Q in the input
 * spinors are ordered in adjacent +Omega,-Omega pairs, with F|+> = |->
 * and F|-> = -|+>. The small Dirac components carry the extra improper
 * sign. This is an orbital certificate, independent of state occupations. */
typedef struct aim_axial_spinors {
    aim_axial_frame frame;
    int32_t n;
    int32_t *space, *two_omega, *parity;
    double *Qr, *Qi;
    double tolerance, defect;
} aim_axial_spinors;

AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_spinors_create(
    const aim_wfx_4c_density *d, const int32_t *orb_space, double tolerance, aim_axial_spinors **out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_axial_spinors_destroy(aim_axial_spinors *p);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_spinors_rotate(
    const aim_axial_spinors *p, double theta, double *Ur, double *Ui);

/* Complex CI in the canonical Q basis, with bit 0 the first column.
 * Inversion is +/-1 or 0 when absent. For two_abs_omega>0, row = +1,
 * -1 or 0 chooses the signed member or the pair and partner applies F
 * after projection. At zero use row = +/-1 for the two mirror characters.
 * Input masks are strictly increasing and closed under the partner map. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_axial_spinor_ci_project(
    const aim_axial_spinors *p, int32_t nd, const uint64_t *det, int32_t two_abs_omega,
    int32_t parity, int32_t row, int32_t partner, const double *in_r, const double *in_i,
    double *out_r, double *out_i, int32_t *rank);

/* G = -i J_axis, vertical mirror F and inversion over actual spinor rows. */
AIM_INTERNAL int32_t aim_sym_axial_spinor_matrices(
    const aim_wfx_4c_density *d, const aim_axial_frame *frame, double *Gr, double *Gi,
    double *Fr, double *Fi, double *Ir, double *Ii, double *defect);

#endif /* AIM_SYM_AXIAL_H */
