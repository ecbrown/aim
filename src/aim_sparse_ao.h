/*
 * aim_sparse_ao.h -- deterministic sparse AO block matrices and borrowed CSR seams
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_SPARSE_AO_H
#define AIM_SPARSE_AO_H

#include "aim_internal.h"

typedef struct aim_sparse_ao_pattern aim_sparse_ao_pattern;
typedef struct aim_sparse_ao_matrix aim_sparse_ao_matrix;

/* Shared read-only scalar CSR seam. `val_im == NULL` denotes real values. Counts and row offsets are int64_t; row
 * and column indices follow AIM's int32_t AO bound. The owner of the arrays controls their lifetime. */
typedef struct aim_sparse_csr_view {
    int32_t nrow, ncol;
    int64_t nnz;
    const int64_t *row_ptr; /* [nrow + 1] */
    const int32_t *col;     /* [nnz], strictly increasing in each row */
    const double *val_re;   /* [nnz] */
    const double *val_im;   /* nullable [nnz] */
} aim_sparse_csr_view;

/* Owned scalar CSR export. Destroy with aim_sparse_csr_data_destroy. */
typedef struct aim_sparse_csr_data {
    int32_t nrow, ncol;
    int64_t nnz;
    int64_t *row_ptr;
    int32_t *col;
    double *val_re;
    double *val_im; /* NULL when the matrix is real */
} aim_sparse_csr_data;

/* Lower-triangle AO pair view for real Coulomb and exchange consumers. `weight` is one on the diagonal and two off it,
 * so sum_pair weight * D(mu,nu) * (mu nu | P) is the full real symmetric contraction. For complex Hermitian matrices,
 * use the directed row or CSR view for exchange; `value_im` preserves the canonical lower-entry imaginary part. Entries
 * are sorted by (mu,nu), have mu >= nu, and carry the unscaled stored D value. */
typedef struct aim_sparse_ao_pair_view {
    int64_t n_pair;
    int32_t *mu, *nu;
    uint8_t *weight;
    double *value_re, *value_im;
} aim_sparse_ao_pair_view;

typedef struct aim_sparse_ao_report {
    int64_t neighbor_visits;
    int64_t candidate_blocks;
    int64_t stored_blocks;
    int64_t stored_scalars;
    int64_t scalar_products;
    int64_t dropped_blocks;
    int64_t peak_row_workspace;
    double  inherited_error_bound;
    double  newly_dropped_error_bound;
    double  error_bound;          /* exact-arithmetic truncation bound in full-matrix Frobenius norm; excludes roundoff */
    double  hermitian_residual;   /* max element defect checked before canonical Hermitian storage */
    double  metric_trace_before;  /* density purification step; zero otherwise */
    double  metric_trace_after;
    double  idempotency_before;   /* ||D S D - D||_F for one-spin D */
    double  idempotency_after;
} aim_sparse_ao_report;

/* `shell_ao_ptr`/`shell_ao` map each variable-size shell block to distinct global AOs. Atom-neighbor CSR rows are sorted,
 * unique, undirected, omit self edges, and have degree <= max_atom_neighbors. The shell-block pattern includes all shell
 * pairs on one atom and between neighboring atoms. `max_blocks_per_row` is a hard cap including the diagonal block.
 * This graph is caller-supplied symbolic support: construction does not prove that operator entries outside it vanish. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_pattern_from_atoms(
    int32_t n_atoms, int32_t n_shells, int32_t nao,
    const int32_t *shell_atom, const int32_t *shell_nfunc,
    const int64_t *shell_ao_ptr, const int32_t *shell_ao,
    const int64_t *atom_row_ptr, const int32_t *atom_col,
    int64_t n_atom_edges, int32_t max_atom_neighbors, int64_t max_blocks_per_row,
    aim_sparse_ao_pattern **out, aim_sparse_ao_report *report_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_pattern_product(
    const aim_sparse_ao_pattern *a, const aim_sparse_ao_pattern *b,
    int32_t hermitian_storage, int64_t max_row_work,
    aim_sparse_ao_pattern **out, aim_sparse_ao_report *report_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_pattern_union(
    const aim_sparse_ao_pattern *a, const aim_sparse_ao_pattern *b,
    int32_t hermitian_storage, int64_t max_blocks_per_row,
    aim_sparse_ao_pattern **out, aim_sparse_ao_report *report_out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_sparse_ao_pattern_destroy(aim_sparse_ao_pattern *pattern);

/* A caller-created matrix borrows its pattern, which must outlive the matrix. Matrices returned by add/multiply and the
 * density step own their internally constructed patterns and release them when destroyed. Hermitian matrices use one
 * canonical shell-pair block; general matrices keep every directed block. Missing scalar entries read as exact zero. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_create(
    const aim_sparse_ao_pattern *pattern, int32_t is_complex, int32_t is_hermitian, aim_sparse_ao_matrix **out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_sparse_ao_matrix_destroy(aim_sparse_ao_matrix *matrix);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_set(
    aim_sparse_ao_matrix *matrix, int32_t mu, int32_t nu, double value_re, double value_im);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_get(
    const aim_sparse_ao_matrix *matrix, int32_t mu, int32_t nu, double *value_re, double *value_im);
typedef int32_t (*aim_sparse_ao_row_fn)(int32_t col, double value_re, double value_im, void *user);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_visit_row(
    const aim_sparse_ao_matrix *matrix, int32_t row, aim_sparse_ao_row_fn visit, void *user);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_apply(
    const aim_sparse_ao_matrix *matrix, const double *x_re, const double *x_im, double *y_re, double *y_im);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_add(
    const aim_sparse_ao_matrix *a, double alpha, const aim_sparse_ao_matrix *b, double beta,
    int64_t max_blocks_per_row, double block_drop_tol, double max_error,
    aim_sparse_ao_matrix **out, aim_sparse_ao_report *report_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_multiply(
    const aim_sparse_ao_matrix *a, const aim_sparse_ao_matrix *b,
    int32_t hermitian_out, int64_t max_row_work, double hermitian_tol,
    double block_drop_tol, double max_error,
    aim_sparse_ao_matrix **out, aim_sparse_ao_report *report_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_trace(
    const aim_sparse_ao_matrix *matrix, double *trace_re, double *trace_im);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_frobenius(
    const aim_sparse_ao_matrix *matrix, double *norm_out);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_trace_product(
    const aim_sparse_ao_matrix *a, const aim_sparse_ao_matrix *b, double *trace_re, double *trace_im);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_pair_view(
    const aim_sparse_ao_matrix *matrix, aim_sparse_ao_pair_view *out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_sparse_ao_pair_view_destroy(aim_sparse_ao_pair_view *view);
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_matrix_csr_export(
    const aim_sparse_ao_matrix *matrix, aim_sparse_csr_data *out);
AIM_INTERNAL AIM_MAYBE_UNUSED void aim_sparse_csr_data_destroy(aim_sparse_csr_data *data);
AIM_INTERNAL AIM_MAYBE_UNUSED aim_sparse_csr_view aim_sparse_csr_data_view(const aim_sparse_csr_data *data);

/* Generalized McWeeny step for a Hermitian one-spin density with metric occupations in [0,1] and positive-definite overlap:
 * D' = 3 D S D - 2 D S D S D. No trace rescaling is done. Fill-in is bounded by max_row_work, and every intermediate
 * carries its truncation bound. The caller supplies a Hermitian overlap and density in the same AO pattern family. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_sparse_ao_density_mcweeny_step(
    const aim_sparse_ao_matrix *overlap, const aim_sparse_ao_matrix *density,
    int64_t max_row_work, double hermitian_tol, double block_drop_tol, double max_error,
    aim_sparse_ao_matrix **out, aim_sparse_ao_report *report_out);

#endif
