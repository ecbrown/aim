/*
 * test_gasscf_multiroot.c — exact-sector multiroot CI solver source regression
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_multiroot.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define TEST_MR_N 129

typedef struct test_mr_model {
    int32_t n;
    double diagonal[TEST_MR_N];
    uint8_t allowed[TEST_MR_N];
    uint8_t spin_allowed[TEST_MR_N];
} test_mr_model;

static int32_t test_mr_h_apply(
    void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    test_mr_model *m = (test_mr_model *)context;
    if (!m || n_det != m->n || n_vec <= 0) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) for (int32_t i = 0; i < n_det; ++i)
        out[(size_t)r * (size_t)n_det + (size_t)i] = m->diagonal[i] * in[(size_t)r * (size_t)n_det + (size_t)i];
    return AIM_OK;
}

static int32_t test_mr_project(
    void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    test_mr_model *m = (test_mr_model *)context;
    if (!m || n_det != m->n || n_vec <= 0) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) for (int32_t i = 0; i < n_det; ++i)
        out[(size_t)r * (size_t)n_det + (size_t)i] = m->allowed[i] ? in[(size_t)r * (size_t)n_det + (size_t)i] : 0.0;
    return AIM_OK;
}

static int32_t test_mr_spin_project(
    void *context, int32_t n_det, int32_t n_vec, const double *in, double *out)
{
    test_mr_model *m = (test_mr_model *)context;
    if (!m || n_det != m->n || n_vec <= 0) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) for (int32_t i = 0; i < n_det; ++i)
        out[(size_t)r * (size_t)n_det + (size_t)i] = m->spin_allowed[i] ? in[(size_t)r * (size_t)n_det + (size_t)i] : 0.0;
    return AIM_OK;
}

static void test_mr_model_init(test_mr_model *m, int32_t n)
{
    memset(m, 0, sizeof(*m));
    m->n = n;
    for (int32_t i = 0; i < n; ++i) { m->allowed[i] = 1u; m->spin_allowed[i] = 1u; }
}

static int test_mr_close(double a, double b, double tol)
{
    return fabs(a - b) <= tol;
}

static int test_mr_degenerate_tracking(void)
{
    test_mr_model m;
    test_mr_model_init(&m, 3);
    m.diagonal[0] = 0.0; m.diagonal[1] = 0.0; m.diagonal[2] = 2.0;
    const double s = 0.7071067811865475244;
    double initial[6] = {s, s, 0.0, s, -s, 0.0};
    int32_t initial_labels[2] = {101, 202};
    aim_gas_ci_multiroot_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.n_roots = 2; opt.n_initial_vectors = 2; opt.initial_vectors = initial;
    opt.initial_labels = initial_labels; opt.residual_tolerance = 1e-12;
    double energies[2], vectors[6], residuals[2], overlaps[2];
    int32_t ordinals[2], labels[2];
    aim_gas_ci_multiroot_report report;
    int32_t rc = aim_gas_ci_multiroot_solve(3, test_mr_h_apply, test_mr_project, &m, &opt,
        energies, vectors, residuals, ordinals, labels, overlaps, &report);
    if (rc != AIM_OK || report.converged_roots != 2 || !report.used_dense) return 0;
    if (!test_mr_close(energies[0], 0.0, 1e-13) || !test_mr_close(energies[1], 0.0, 1e-13)) return 0;
    if (labels[0] != 101 || labels[1] != 202 || ordinals[0] != 0 || ordinals[1] != 1) return 0;
    if (overlaps[0] < 1.0 - 1e-12 || overlaps[1] < 1.0 - 1e-12) return 0;
    if (fabs(vectors[0] - s) > 1e-12 || fabs(vectors[1] - s) > 1e-12 ||
        fabs(vectors[3] - s) > 1e-12 || fabs(vectors[4] + s) > 1e-12) return 0;
    if (residuals[0] > 1e-12 || residuals[1] > 1e-12 || fabs(vectors[0] * vectors[3] + vectors[1] * vectors[4]) > 1e-12) return 0;
    return 1;
}

static int test_mr_crossing_tracking(void)
{
    test_mr_model m;
    test_mr_model_init(&m, 3);
    m.diagonal[0] = 0.2; m.diagonal[1] = 0.1; m.diagonal[2] = 3.0;
    double initial[6] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    int32_t initial_labels[2] = {41, 17};
    aim_gas_ci_multiroot_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.n_roots = 2; opt.n_initial_vectors = 2; opt.initial_vectors = initial;
    opt.initial_labels = initial_labels; opt.residual_tolerance = 1e-12;
    double energies[2], vectors[6], residuals[2], overlaps[2];
    int32_t labels[2];
    aim_gas_ci_multiroot_report report;
    int32_t rc = aim_gas_ci_multiroot_solve(3, test_mr_h_apply, test_mr_project, &m, &opt,
        energies, vectors, residuals, NULL, labels, overlaps, &report);
    if (rc != AIM_OK || !test_mr_close(energies[0], 0.1, 1e-12) || !test_mr_close(energies[1], 0.2, 1e-12)) return 0;
    return labels[0] == 17 && labels[1] == 41 && overlaps[0] > 1.0 - 1e-12 && overlaps[1] > 1.0 - 1e-12;
}

static int test_mr_exact_sector(void)
{
    test_mr_model m;
    test_mr_model_init(&m, 4);
    m.spin_allowed[0] = 0u;
    m.allowed[3] = 0u;
    m.diagonal[0] = -1000.0; m.diagonal[1] = 1.0; m.diagonal[2] = 2.0; m.diagonal[3] = -500.0;
    aim_gas_ci_multiroot_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.n_roots = 2; opt.residual_tolerance = 1e-12; opt.spin_project = test_mr_spin_project;
    double energies[2], vectors[8], residuals[2];
    aim_gas_ci_multiroot_report report;
    int32_t rc = aim_gas_ci_multiroot_solve(4, test_mr_h_apply, test_mr_project, &m, &opt,
        energies, vectors, residuals, NULL, NULL, NULL, &report);
    if (rc != AIM_OK || report.sector_dimension != 2) return 0;
    return test_mr_close(energies[0], 1.0, 1e-12) && test_mr_close(energies[1], 2.0, 1e-12) &&
        fabs(vectors[0]) < 1e-12 && fabs(vectors[3]) < 1e-12 &&
        fabs(vectors[4]) < 1e-12 && fabs(vectors[7]) < 1e-12;
}

static int test_mr_iteration_refusal(int stagnation)
{
    test_mr_model m;
    test_mr_model_init(&m, TEST_MR_N);
    for (int32_t i = 0; i < TEST_MR_N; ++i) m.diagonal[i] = (double)i;
    double initial[TEST_MR_N] = {0.0};
    initial[0] = 0.7071067811865475244;
    initial[1] = 0.7071067811865475244;
    aim_gas_ci_multiroot_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.n_roots = 1; opt.n_initial_vectors = 1; opt.initial_vectors = initial;
    opt.residual_tolerance = 1e-12; opt.dense_limit = 1;
    opt.max_iterations = stagnation ? 8 : 1;
    opt.max_subspace = stagnation ? 1 : 2;
    double energy[1], vector[TEST_MR_N], residual[1];
    aim_gas_ci_multiroot_report report;
    int32_t rc = aim_gas_ci_multiroot_solve(TEST_MR_N, test_mr_h_apply, test_mr_project, &m, &opt,
        energy, vector, residual, NULL, NULL, NULL, &report);
    return rc == AIM_ERR_CONVERGE && report.iterations == 1 && report.converged_roots == 0 &&
        report.max_residual > opt.residual_tolerance && report.stagnated == (stagnation ? 1 : 0);
}

int main(void)
{
    if (!test_mr_degenerate_tracking()) {
        fprintf(stderr, "FAIL: degenerate root subspace tracking\n");
        return 1;
    }
    if (!test_mr_crossing_tracking()) {
        fprintf(stderr, "FAIL: energy-sorted root following\n");
        return 1;
    }
    if (!test_mr_exact_sector()) {
        fprintf(stderr, "FAIL: exact projector excludes lower forbidden root\n");
        return 1;
    }
    if (!test_mr_iteration_refusal(1)) {
        fprintf(stderr, "FAIL: Davidson stagnation is reported\n");
        return 1;
    }
    if (!test_mr_iteration_refusal(0)) {
        fprintf(stderr, "FAIL: Davidson iteration cap is reported\n");
        return 1;
    }
    puts("PASS: exact-sector multiroot GASSCF CI solver source regression");
    return 0;
}
