/*
 * aim_gasscf_magnetic.h — Static time-odd (magnetic) coupled-perturbed SA-GASSCF kernel
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_MAGNETIC_H
#define AIM_GASSCF_MAGNETIC_H

#include "aim_internal.h"

/* The response of a stationary state-averaged GAS state to a uniform magnetic field b is purely imaginary (time-odd):
 * the variables are the imaginary-symmetric orbital rotations i(E_pq + E_qp) over the non-redundant pairs and one
 * imaginary CI tangent i delta_i per root. With the real antisymmetric CI matrices X_k = P [H, T_k] P and Z^b (the
 * field), the real fixed-CI orbital Hessian A and the mixed gradient g^b, and R_i the signed resolvent of H - E_i on
 * the exact spin sector with the degenerate multiplet of root i removed,
 *
 *     delta_i = -R_i (sum_k S_k X_k c_i + Z^b c_i)
 *     [A - 2 sum_i w_i X_i^T R_i X_i] S = sum_i w_i (2 X_i^T R_i Z^b c_i - g_i^b)
 *
 * (CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF; this kernel is the magnetic sibling of aim_gasscf_electric.c). Everything that needs the
 * determinant machinery of aim_gasscf.c is reached through callbacks, so this file sees no statics. */

#define AIM_GAS_MAG_FIELDS 3

/* One exact-spin CI sector. Both callbacks act on vectors of the sector's n_det determinants (root-major batches). */
typedef struct aim_gas_mag_sector_ops {
    void *context;
    /* number of eigenstates of the exact-spin sector (all of them, ensemble or not) with |E - energy| <= tol */
    int32_t (*count_near)(void *context, double energy, double tol, int32_t *count_out);
    /* optional: smallest |E_j - energy| strictly in (tol, soft) for an eigenstate E_j not within tol of any ensemble root
     * in ens_E[0..n_ens); sets *gap_out = NAN when none or when spectrum cannot reach energy + soft. */
    int32_t (*min_outside_gap)(void *context, double energy, double tol, double soft, int32_t n_ens, const double *ens_E,
                               double *gap_out);
    /* out = R rhs for n_vec right-hand sides: R = sum_{j not excluded} |c_j><c_j| / (E_j - energy) on the exact-spin
     * sector, signed. The n_excl orthonormal vectors excl[n_excl][n_det] (ensemble roots, among them the degenerate
     * multiplet of the root) are removed from the range; their energies are not used. */
    int32_t (*apply_R)(void *context, double energy, int32_t n_excl, const double *excl, int32_t n_vec,
                       const double *rhs, double *out, double *residual_max);
} aim_gas_mag_sector_ops;

typedef struct aim_gas_mag_root {
    int64_t state_id;
    double weight;               /* normalized, possibly exactly zero */
    double energy;               /* physical, no penalty */
    int32_t sector;              /* index into problem->sectors */
    int32_t n_det;
    const double *ci;            /* [n_det], normalized eigenvector */
    const double *X;             /* [n_pair][n_det]: row k is X_k c_i */
    const double *Z;             /* [AIM_GAS_MAG_FIELDS][n_det]: row b is Z^b c_i */
    /* antisymmetric transition 1-RDM <c|E_tu|d> - <d|E_tu|c> of the active space, n_act x n_act (row t, column u) */
    int32_t (*transition)(void *context, const double *c, const double *d, double *gamma1_antisym);
    void *transition_context;
} aim_gas_mag_root;

typedef struct aim_gas_mag_problem {
    size_t n_states, n_pair, n_sector;
    int32_t n_active;
    const aim_gas_mag_root *roots;
    const aim_gas_mag_sector_ops *sectors;
    const double *A;             /* [n_pair][n_pair] sum_i w_i <c_i| d^2 H / dS_k dS_l |c_i>, symmetric */
    const double *g;             /* [AIM_GAS_MAG_FIELDS][n_pair] sum_i w_i g_{i,k}^b */
    double degeneracy_tolerance; /* hartree; <= 0 selects 1e-8 */
    double soft_gap;             /* hartree; <= 0 selects 1e-4. Ensemble gaps below it are diagnosed, not refused */
    double null_ratio;           /* <= 0 selects 1e-8: smallest |curvature| relative to the largest */
} aim_gas_mag_problem;

enum aim_gas_mag_diagnostic {
    AIM_GAS_MAG_DIAG_NEGATIVE_CURVATURE = 1,   /* the Schur matrix has negative eigenvalues */
    AIM_GAS_MAG_DIAG_SMALL_GAP_UNEQUAL = 2,    /* mag_small_gap_unequal_weights */
    AIM_GAS_MAG_DIAG_QUASI_DEGENERATE = 4,     /* mag_quasi_degenerate_multiplet */
    AIM_GAS_MAG_DIAG_SMALL_GAP_OUTSIDE = 8     /* mag_small_gap_outside_ensemble */
};

typedef struct aim_gas_mag_report {
    int32_t status;
    int32_t n_pair;
    int32_t negative_curvatures;
    double minimum_abs_curvature, maximum_abs_curvature;
    double minimum_curvature;               /* signed: the smallest eigenvalue of the Schur-complemented Hessian */
    int32_t n_multiplets;                   /* clusters with more than one member */
    int32_t diagnostics;                    /* bitmask of aim_gas_mag_diagnostic */
    double min_unequal_weight_gap;          /* smallest gap between ensemble roots of unequal weight, NaN if none */
    double min_weight_difference_at_gap;    /* the weight difference at that gap */
    double quasi_degenerate_ratio;          /* largest |M_ij| / gap over ensemble pairs with gap < soft_gap, 0 if none */
    double outside_min_gap;                 /* smallest gap in (tol, soft_gap) to an outside eigenstate, NaN if none */
    double max_multiplet_zeeman_norm;       /* largest Frobenius norm of a multiplet Zeeman matrix */
    double max_equation_residual;           /* orbital equation (b) with the final delta */
    double max_ci_residual;                 /* largest residual reported by the resolvent callbacks */
    char detail[200];
} aim_gas_mag_report;

typedef struct aim_gas_mag_multiplet {
    int32_t sector;
    int32_t n_members;
    int32_t members[16];                    /* root indices into problem->roots */
    double weight;
    double zeeman[AIM_GAS_MAG_FIELDS][16 * 16]; /* c_p^T (Z^b + sum_k S_k X_k) c_q, real antisymmetric, [p * 16 + q] */
} aim_gas_mag_multiplet;

typedef struct aim_gas_mag_result {
    size_t n_states, n_pair;
    int32_t n_active;
    double *S;                              /* [AIM_GAS_MAG_FIELDS][n_pair] */
    double *delta;                          /* concatenated [root][AIM_GAS_MAG_FIELDS][n_det]; per-root, multiplet removed */
    size_t *delta_offset;                   /* [n_states] */
    double *gamma1;                         /* [n_states][AIM_GAS_MAG_FIELDS][n_act^2] per-root active response */
    double *gamma1_sa;                      /* [AIM_GAS_MAG_FIELDS][n_act^2] state-averaged active response */
    int32_t *multiplet_of;                  /* [n_states]: index into multiplets, -1 if the root is not in one */
    aim_gas_mag_multiplet *multiplets;
    size_t n_multiplets;
} aim_gas_mag_result;

/* Solve the coupled magnetic response. On failure *result is empty and report->status carries the refusal
 * (AIM_ERR_PRECISION with a named detail: degenerate_cluster_unequal_weights, degenerate_partner_outside_ensemble,
 * mag_null_orbital_mode, mag_ci_residual; AIM_ERR_ARG/NOMEM otherwise). */
AIM_INTERNAL int32_t aim_gas_cp_magnetic(const aim_gas_mag_problem *problem, aim_gas_mag_result *result,
                                          aim_gas_mag_report *report);
AIM_INTERNAL void aim_gas_mag_result_destroy(aim_gas_mag_result *result);

#endif /* AIM_GASSCF_MAGNETIC_H */
