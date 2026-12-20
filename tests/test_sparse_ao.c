/*
 * test_sparse_ao.c -- sparse AO block matrix parity, closure, and locality counts
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_sparse_ao.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(cond, ...) do { if (!(cond)) { fprintf(stderr, "FAIL: "); fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); return 1; } } while (0)

static void dense_set_hermitian(double *re, double *im, int32_t n, int32_t i, int32_t j, double vr, double vi)
{
    re[(int64_t)i * n + j] = vr; im[(int64_t)i * n + j] = vi;
    re[(int64_t)j * n + i] = vr; im[(int64_t)j * n + i] = -vi;
}

static int32_t chain_pattern(int32_t n, int64_t max_blocks_per_row,
                             aim_sparse_ao_pattern **out, aim_sparse_ao_report *report)
{
    int64_t *row = (int64_t *)malloc(((size_t)n + 1u) * sizeof(*row));
    int32_t *col = (int32_t *)malloc((size_t)(n > 1 ? 2 * (n - 1) : 1) * sizeof(*col));
    int32_t *shell_atom = (int32_t *)malloc((size_t)n * sizeof(*shell_atom));
    int32_t *shell_nfunc = (int32_t *)malloc((size_t)n * sizeof(*shell_nfunc));
    int64_t *shell_ao_ptr = (int64_t *)malloc(((size_t)n + 1u) * sizeof(*shell_ao_ptr));
    int32_t *shell_ao = (int32_t *)malloc((size_t)n * sizeof(*shell_ao));
    if (!row || !col || !shell_atom || !shell_nfunc || !shell_ao_ptr || !shell_ao) {
        free(row); free(col); free(shell_atom); free(shell_nfunc); free(shell_ao_ptr); free(shell_ao);
        return AIM_ERR_NOMEM;
    }
    int64_t edges = 0;
    row[0] = 0;
    for (int32_t i = 0; i < n; ++i) {
        shell_atom[i] = i; shell_nfunc[i] = 1; shell_ao_ptr[i] = i; shell_ao[i] = i;
        if (i > 0) col[edges++] = i - 1;
        if (i + 1 < n) col[edges++] = i + 1;
        row[i + 1] = edges;
    }
    shell_ao_ptr[n] = n;
    int32_t rc = aim_sparse_ao_pattern_from_atoms(n, n, n, shell_atom, shell_nfunc, shell_ao_ptr, shell_ao,
                                                   row, col, edges, 2, max_blocks_per_row, out, report);
    free(row); free(col); free(shell_atom); free(shell_nfunc); free(shell_ao_ptr); free(shell_ao);
    return rc;
}

static int dense_parity(void)
{
    const int32_t n = 5;
    const int32_t shell_atom[3] = {0, 1, 2};
    const int32_t shell_nfunc[3] = {2, 1, 2};
    const int64_t shell_ao_ptr[4] = {0, 2, 3, 5};
    const int32_t shell_ao[5] = {2, 0, 1, 4, 3};
    const int64_t atom_row[4] = {0, 1, 3, 4};
    const int32_t atom_col[4] = {1, 0, 2, 1};
    aim_sparse_ao_pattern *p = NULL;
    aim_sparse_ao_matrix *d = NULL, *s = NULL, *dd = NULL, *ds = NULL;
    aim_sparse_ao_report report = {0};
    double dr[25] = {0.0}, di[25] = {0.0}, sr[25] = {0.0}, si[25] = {0.0};
    CHECK(aim_sparse_ao_pattern_from_atoms(3, 3, n, shell_atom, shell_nfunc, shell_ao_ptr, shell_ao,
                                           atom_row, atom_col, 4, 2, 3, &p, &report) == AIM_OK,
          "variable-size pattern creation");
    CHECK(report.stored_blocks == 5 && report.stored_scalars == 13, "small pattern counts %lld/%lld",
          (long long)report.stored_blocks, (long long)report.stored_scalars);
    CHECK(aim_sparse_ao_matrix_create(p, 1, 1, &d) == AIM_OK, "complex Hermitian density allocation");
    CHECK(aim_sparse_ao_matrix_create(p, 0, 1, &s) == AIM_OK, "real Hermitian overlap allocation");
    for (int32_t i = 0; i < n; ++i) {
        double dv = 1.0 - 0.1 * (double)i, sv = 1.0 + 0.05 * (double)i;
        dr[(int64_t)i * n + i] = dv; sr[(int64_t)i * n + i] = sv;
        CHECK(aim_sparse_ao_matrix_set(d, i, i, dv, 0.0) == AIM_OK, "density diagonal %d", i);
        CHECK(aim_sparse_ao_matrix_set(s, i, i, sv, 0.0) == AIM_OK, "overlap diagonal %d", i);
    }
    dense_set_hermitian(dr, di, n, 0, 2, 0.04, 0.02);
    dense_set_hermitian(dr, di, n, 0, 1, 0.05, 0.03);
    dense_set_hermitian(dr, di, n, 2, 1, 0.02, -0.01);
    dense_set_hermitian(dr, di, n, 1, 3, 0.04, 0.015);
    dense_set_hermitian(dr, di, n, 1, 4, 0.03, -0.01);
    dense_set_hermitian(dr, di, n, 3, 4, 0.025, 0.008);
    dense_set_hermitian(sr, si, n, 0, 2, 0.01, 0.0);
    dense_set_hermitian(sr, si, n, 0, 1, 0.05, 0.0);
    dense_set_hermitian(sr, si, n, 2, 1, 0.03, 0.0);
    dense_set_hermitian(sr, si, n, 1, 3, 0.02, 0.0);
    dense_set_hermitian(sr, si, n, 1, 4, 0.04, 0.0);
    dense_set_hermitian(sr, si, n, 3, 4, 0.02, 0.0);
    const int32_t pairs[6][2] = {{0, 2}, {0, 1}, {2, 1}, {1, 3}, {1, 4}, {3, 4}};
    for (int k = 0; k < 6; ++k) {
        int32_t i = pairs[k][0], j = pairs[k][1];
        CHECK(aim_sparse_ao_matrix_set(d, i, j, dr[(int64_t)i * n + j], di[(int64_t)i * n + j]) == AIM_OK,
              "density offdiagonal %d,%d", i, j);
        CHECK(aim_sparse_ao_matrix_set(s, i, j, sr[(int64_t)i * n + j], 0.0) == AIM_OK,
              "overlap offdiagonal %d,%d", i, j);
    }
    CHECK(aim_sparse_ao_matrix_multiply(d, d, 1, 64, 1e-12, 0.0, 1e-10, &dd, &report) == AIM_OK,
          "Hermitian block product (residual %.3e)", report.hermitian_residual);
    CHECK(report.hermitian_residual < 1e-12 && report.scalar_products > 0, "product report");
    CHECK(aim_sparse_ao_matrix_multiply(d, s, 0, 64, 1e-12, 0.0, 1e-10, &ds, NULL) == AIM_OK,
          "directed complex block product");
    for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j < n; ++j) {
        double er = 0.0, ei = 0.0, gotr, goti;
        for (int32_t k = 0; k < n; ++k) {
            er += dr[(int64_t)i * n + k] * dr[(int64_t)k * n + j] - di[(int64_t)i * n + k] * di[(int64_t)k * n + j];
            ei += dr[(int64_t)i * n + k] * di[(int64_t)k * n + j] + di[(int64_t)i * n + k] * dr[(int64_t)k * n + j];
        }
        CHECK(aim_sparse_ao_matrix_get(dd, i, j, &gotr, &goti) == AIM_OK, "read D squared");
        CHECK(fabs(gotr - er) < 2e-13 && fabs(goti - ei) < 2e-13, "D squared dense parity at %d,%d", i, j);
        er = ei = 0.0;
        for (int32_t k = 0; k < n; ++k) {
            er += dr[(int64_t)i * n + k] * sr[(int64_t)k * n + j] - di[(int64_t)i * n + k] * si[(int64_t)k * n + j];
            ei += dr[(int64_t)i * n + k] * si[(int64_t)k * n + j] + di[(int64_t)i * n + k] * sr[(int64_t)k * n + j];
        }
        CHECK(aim_sparse_ao_matrix_get(ds, i, j, &gotr, &goti) == AIM_OK, "read D S");
        CHECK(fabs(gotr - er) < 2e-13 && fabs(goti - ei) < 2e-13, "D S dense parity at %d,%d", i, j);
    }
    double tr, ti, dense_tr = 0.0;
    CHECK(aim_sparse_ao_matrix_trace_product(d, s, &tr, &ti) == AIM_OK, "metric trace");
    for (int32_t i = 0; i < n; ++i) for (int32_t j = 0; j < n; ++j)
        dense_tr += dr[(int64_t)i * n + j] * sr[(int64_t)j * n + i] - di[(int64_t)i * n + j] * si[(int64_t)j * n + i];
    CHECK(fabs(tr - dense_tr) < 1e-13 && fabs(ti) < 1e-13, "Tr(D S) dense parity");
    aim_sparse_ao_pair_view pair = {0};
    CHECK(aim_sparse_ao_matrix_pair_view(d, &pair) == AIM_OK && pair.n_pair == 11, "lower pair view count");
    for (int64_t k = 0; k < pair.n_pair; ++k) {
        CHECK(pair.mu[k] >= pair.nu[k], "pair is not lower triangle");
        CHECK(pair.weight[k] == (pair.mu[k] == pair.nu[k] ? 1 : 2), "pair weight");
        if (k) CHECK(pair.mu[k - 1] < pair.mu[k] || (pair.mu[k - 1] == pair.mu[k] && pair.nu[k - 1] < pair.nu[k]), "pair order");
    }
    int found_complex_pair = 0;
    for (int64_t k = 0; k < pair.n_pair; ++k) if (pair.mu[k] == 2 && pair.nu[k] == 0) {
        CHECK(fabs(pair.value_im[k] + 0.02) < 1e-14, "lower pair view conjugates complex value");
        found_complex_pair = 1;
    }
    CHECK(found_complex_pair, "complex lower pair entry");
    aim_sparse_ao_pair_view_destroy(&pair);
    aim_sparse_csr_data csr = {0};
    CHECK(aim_sparse_ao_matrix_csr_export(d, &csr) == AIM_OK && csr.nnz == 17, "CSR export count");
    aim_sparse_csr_view cv = aim_sparse_csr_data_view(&csr);
    CHECK(cv.nrow == n && cv.ncol == n && cv.nnz == csr.nnz && cv.val_im != NULL, "CSR view metadata");
    for (int32_t i = 0; i < n; ++i) for (int64_t k = cv.row_ptr[i] + 1; k < cv.row_ptr[i + 1]; ++k)
        CHECK(cv.col[k - 1] < cv.col[k], "CSR row sort");
    aim_sparse_csr_data_destroy(&csr);
    aim_sparse_ao_matrix *zero = NULL;
    CHECK(aim_sparse_ao_matrix_add(d, 1.0, d, -1.0, 3, 0.0, 0.0, &zero, &report) == AIM_OK,
          "exact cancellation with zero truncation budget");
    CHECK(report.error_bound == 0.0 && report.dropped_blocks > 0, "exact cancellation error report");
    aim_sparse_ao_matrix_destroy(zero);
    CHECK(aim_sparse_ao_matrix_add(d, 1.0, d, 0.0, 3, 1.0, 1e-12, &zero, NULL) == AIM_ERR_CONVERGE && zero == NULL,
          "drop budget must reject a truncation whose accumulated norm exceeds it");
    aim_sparse_ao_matrix_destroy(ds); aim_sparse_ao_matrix_destroy(dd);
    aim_sparse_ao_matrix_destroy(s); aim_sparse_ao_matrix_destroy(d); aim_sparse_ao_pattern_destroy(p);
    return 0;
}

static int metric_and_scaling(void)
{
    aim_sparse_ao_pattern *p = NULL;
    aim_sparse_ao_matrix *s = NULL, *d = NULL, *next = NULL;
    aim_sparse_ao_report report;
    CHECK(chain_pattern(5, 3, &p, NULL) == AIM_OK, "metric pattern");
    CHECK(aim_sparse_ao_matrix_create(p, 0, 1, &s) == AIM_OK, "metric overlap");
    CHECK(aim_sparse_ao_matrix_create(p, 0, 1, &d) == AIM_OK, "metric density");
    for (int32_t i = 0; i < 5; ++i) {
        CHECK(aim_sparse_ao_matrix_set(s, i, i, 1.0, 0.0) == AIM_OK, "identity overlap");
        CHECK(aim_sparse_ao_matrix_set(d, i, i, i == 0 || i == 2 ? 1.0 : 0.0, 0.0) == AIM_OK, "projector density");
    }
    CHECK(aim_sparse_ao_density_mcweeny_step(s, d, 64, 1e-12, 1e-15, 1e-12, &next, &report) == AIM_OK,
          "generalized McWeeny idempotent input");
    CHECK(fabs(report.metric_trace_before - 2.0) < 1e-13 && fabs(report.metric_trace_after - 2.0) < 1e-13,
          "McWeeny trace report %.16g %.16g", report.metric_trace_before, report.metric_trace_after);
    CHECK(report.idempotency_before < 1e-13 && report.idempotency_after < 1e-13, "McWeeny idempotency report");
    aim_sparse_ao_matrix_destroy(next); aim_sparse_ao_matrix_destroy(d); aim_sparse_ao_matrix_destroy(s); aim_sparse_ao_pattern_destroy(p);
    for (int32_t n = 32; n <= 128; n *= 4) {
        aim_sparse_ao_pattern *chain = NULL;
        aim_sparse_ao_matrix *x = NULL, *xx = NULL;
        aim_sparse_ao_report built, product;
        CHECK(chain_pattern(n, 3, &chain, &built) == AIM_OK, "chain pattern n=%d", n);
        CHECK(built.stored_blocks == (int64_t)2 * n - 1 && built.stored_scalars == (int64_t)2 * n - 1,
              "linear input storage n=%d: %lld", n, (long long)built.stored_scalars);
        CHECK(aim_sparse_ao_matrix_create(chain, 0, 1, &x) == AIM_OK, "chain matrix n=%d", n);
        for (int32_t i = 0; i < n; ++i) CHECK(aim_sparse_ao_matrix_set(x, i, i, 1.0, 0.0) == AIM_OK, "chain diagonal");
        CHECK(aim_sparse_ao_matrix_multiply(x, x, 0, 16, 1e-12, 0.0, 0.0, &xx, &product) == AIM_OK,
              "chain sparse product n=%d", n);
        CHECK(product.stored_scalars <= (int64_t)5 * n && product.scalar_products <= (int64_t)9 * n,
              "local product counts n=%d storage=%lld products=%lld", n,
              (long long)product.stored_scalars, (long long)product.scalar_products);
        aim_sparse_ao_matrix_destroy(xx); aim_sparse_ao_matrix_destroy(x); aim_sparse_ao_pattern_destroy(chain);
    }
    aim_sparse_ao_pattern *small = NULL;
    CHECK(chain_pattern(5, 2, &small, NULL) == AIM_ERR_RANGE, "per-row hard cap must reject chain degree three");
    CHECK(chain_pattern(5, 3, &small, NULL) == AIM_OK, "bounded pattern for row-work check");
    aim_sparse_ao_pattern *overflow = NULL;
    CHECK(aim_sparse_ao_pattern_product(small, small, 0, 2, &overflow, NULL) == AIM_ERR_RANGE,
          "two-hop row-work cap must reject candidate overflow");
    aim_sparse_ao_pattern_destroy(small);
    {
        const int32_t shell_atom[2] = {0, 1}, shell_nfunc[2] = {1, 1}, shell_ao[2] = {0, 1};
        const int64_t shell_ao_ptr[3] = {0, 1, 2}, row[3] = {0, 1, 1};
        const int32_t col[1] = {1};
        aim_sparse_ao_pattern *bad = NULL;
        CHECK(aim_sparse_ao_pattern_from_atoms(2, 2, 2, shell_atom, shell_nfunc, shell_ao_ptr, shell_ao,
                                                row, col, 1, 1, 3, &bad, NULL) == AIM_ERR_ARG && bad == NULL,
              "asymmetric atom-neighbor graph must be refused");
    }
    return 0;
}

int main(void)
{
    if (dense_parity() != 0) return 1;
    if (metric_and_scaling() != 0) return 1;
    puts("sparse AO block parity and locality checks passed");
    return 0;
}
