/*
 * aim_gasscf_multiroot.h — Private exact-sector CI multi-root solver
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_GASSCF_MULTIROOT_H
#define AIM_GASSCF_MULTIROOT_H

#include "aim_internal.h"

/* Every callback consumes and produces root-major batches: [n_vec][n_det]. The
 * optional spin projector and required spatial-irrep/GAS projector are exact,
 * commuting orthogonal projectors. The Hamiltonian is the physical spin-free
 * Hamiltonian; spin penalties do not belong in this solver. */
typedef int32_t (*aim_gas_ci_batch_op_fn)(
    void *context,
    int32_t n_det,
    int32_t n_vec,
    const double *in_root_major,
    double *out_root_major);

typedef struct aim_gas_ci_multiroot_options {
    int32_t n_roots;
    int32_t n_initial_vectors;
    const double *initial_vectors; /* [n_initial_vectors][n_det], previous/seed roots */
    const int32_t *initial_labels; /* optional persistent identity for each input root */
    aim_gas_ci_batch_op_fn spin_project; /* optional exact total-spin projector; NULL only for a spin-adapted basis */
    const double *diagonal_preconditioner; /* optional determinant-basis H diagonal */
    int32_t max_iterations;        /* 0 selects 80 */
    int32_t max_subspace;           /* 0 selects a root-count-based Davidson space */
    int32_t dense_limit;            /* 0 selects 128; dense only in the projected sector */
    double residual_tolerance;      /* required positive Euclidean residual tolerance */
    double degeneracy_tolerance;    /* 0 selects a strict tolerance derived from residual_tolerance */
    double projector_tolerance;     /* 0 selects 1e-9 for idempotence and orthogonality checks */
} aim_gas_ci_multiroot_options;

typedef struct aim_gas_ci_multiroot_report {
    int32_t iterations;
    int32_t sector_dimension; /* exact in dense mode, -1 in matrix-free mode */
    int32_t converged_roots;
    int32_t used_dense;
    int32_t stagnated;
    double max_residual;
} aim_gas_ci_multiroot_report;

/* sector_project is the exact spatial-irrep/GAS projector. The optional
 * options->spin_project is composed before it; the two projectors must commute.
 * Every callback uses the same context and root-major batch layout. Returns
 * roots sorted by ascending physical energy. Each vector is normalized and lies
 * in the exact projected sector to projector_tolerance. root_ordinal
 * is the zero-based energy order within that sector. root_label is the matched
 * initial label (or -1 when there is no match), and root_overlap is its absolute
 * overlap after degenerate-subspace alignment. AIM_ERR_CONVERGE means at least
 * one requested root missed tolerance at the iteration cap or search stagnated;
 * report and best Ritz outputs still describe the final iteration. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_gas_ci_multiroot_solve(
    int32_t n_det,
    aim_gas_ci_batch_op_fn h_apply,
    aim_gas_ci_batch_op_fn sector_project,
    void *context,
    const aim_gas_ci_multiroot_options *options,
    double *energies_out,
    double *vectors_root_major_out,
    double *residuals_out,
    int32_t *root_ordinals_out,
    int32_t *root_labels_out,
    double *root_overlaps_out,
    aim_gas_ci_multiroot_report *report_out);

#endif
