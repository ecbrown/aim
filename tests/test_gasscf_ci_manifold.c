/*
 * test_gasscf_ci_manifold.c — Analytic multi-root CI manifold controls
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_gasscf_ci_manifold.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

typedef struct ci_test_operator {
    double h[9];
} ci_test_operator;

static int32_t ci_test_h_apply(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    const ci_test_operator *op = (const ci_test_operator *)context;
    if (n_det != 3 || !op) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) for (int32_t i = 0; i < n_det; ++i) {
        double value = 0.0;
        for (int32_t j = 0; j < n_det; ++j)
            value += op->h[(size_t)i * 3u + (size_t)j] * input[(size_t)r * 3u + (size_t)j];
        output[(size_t)r * 3u + (size_t)i] = value;
    }
    return AIM_OK;
}

static int32_t ci_test_sector_project(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n_det != 3) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) {
        output[(size_t)r * 3u] = input[(size_t)r * 3u];
        output[(size_t)r * 3u + 1u] = input[(size_t)r * 3u + 1u];
        output[(size_t)r * 3u + 2u] = 0.0;
    }
    return AIM_OK;
}

static int ci_test_close(double actual, double expected, double tolerance)
{
    return isfinite(actual) && fabs(actual - expected) <= tolerance;
}

static int ci_test_vector(const char *name, const double *actual, const double *expected, size_t n)
{
    for (size_t i = 0u; i < n; ++i) {
        if (!ci_test_close(actual[i], expected[i], 2e-12)) {
            fprintf(stderr, "%s[%zu]: got %.17g, expected %.17g\n", name, i, actual[i], expected[i]);
            return 0;
        }
    }
    return 1;
}

static void ci_test_set_h(ci_test_operator *op, double h00, double h01, double h11)
{
    memset(op, 0, sizeof(*op));
    op->h[0] = h00;
    op->h[1] = h01;
    op->h[3] = h01;
    op->h[4] = h11;
    op->h[8] = 7.0;
}

int main(void)
{
    const double roots[6] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    const double unequal[2] = {0.75, 0.25};
    const double equal[2] = {0.5, 0.5};
    const double zero_weight[2] = {1.0, 0.0};
    ci_test_operator op;
    ci_test_set_h(&op, 1.0, 0.2, 3.0);

    if (aim_gasscf_ci_manifold_validate(3, 2, roots, unequal, ci_test_sector_project,
                                        NULL, 1e-12) != AIM_OK) {
        fprintf(stderr, "valid orthonormal exact-sector roots were rejected\n");
        return 1;
    }
    const double nonclosed[6] = {1.0, 0.0, 0.0, 0.0, 0.7071067811865475, 0.7071067811865475};
    if (aim_gasscf_ci_manifold_validate(3, 2, nonclosed, unequal, ci_test_sector_project,
                                        NULL, 1e-12) != AIM_ERR_PRECISION) {
        fprintf(stderr, "nonclosed root block was accepted\n");
        return 1;
    }

    const double ambient[6] = {2.0, 3.0, 4.0, 5.0, 7.0, 6.0};
    double tangent[6];
    const double expected_stiefel[6] = {0.0, -1.0, 0.0, 1.0, 0.0, 0.0};
    const double expected_projective[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    if (aim_gasscf_ci_stiefel_project(3, 2, roots, unequal, ambient,
            AIM_GASSCF_CI_TANGENT_STIEFEL, ci_test_sector_project, NULL, 1e-12, tangent) != AIM_OK ||
        !ci_test_vector("unequal-weight Stiefel tangent", tangent, expected_stiefel, 6u)) return 1;
    if (aim_gasscf_ci_stiefel_project(3, 2, roots, equal, ambient,
            AIM_GASSCF_CI_TANGENT_PROJECTIVE, ci_test_sector_project, NULL, 1e-12, tangent) != AIM_OK ||
        !ci_test_vector("equal-weight projective tangent", tangent, expected_projective, 6u)) return 1;
    if (aim_gasscf_ci_stiefel_project(3, 2, roots, unequal, ambient,
            AIM_GASSCF_CI_TANGENT_PROJECTIVE, ci_test_sector_project, NULL, 1e-12, tangent) != AIM_OK ||
        !ci_test_vector("unequal-weight physical rotation", tangent, expected_stiefel, 6u)) return 1;

    double objective = 0.0;
    double gradient[6];
    const double expected_gradient[6] = {0.0, 0.1, 0.0, -0.1, 0.0, 0.0};
    if (aim_gasscf_ci_weighted_gradient(3, 2, roots, unequal, ci_test_h_apply,
            ci_test_sector_project, &op, 1e-12, &objective, gradient) != AIM_OK ||
        !ci_test_close(objective, 1.5, 2e-12) ||
        !ci_test_vector("unequal-weight Riemannian gradient", gradient, expected_gradient, 6u)) {
        fprintf(stderr, "weighted gradient/objective control failed (E=%.17g)\n", objective);
        return 1;
    }

    const double rotation[6] = {0.0, 1.0, 0.0, -1.0, 0.0, 0.0};
    const double zero_dH[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double hvp[6];
    if (aim_gasscf_ci_weighted_hvp(3, 2, roots, unequal, rotation, zero_dH,
            AIM_GASSCF_CI_TANGENT_STIEFEL, ci_test_h_apply, ci_test_sector_project,
            &op, 1e-12, hvp) != AIM_OK ||
        !ci_test_vector("normalization-curved weighted HVP", hvp, rotation, 6u)) return 1;

    ci_test_set_h(&op, 1.0, 0.0, 2.0);
    const double targets[2] = {1.0, 2.0};
    const double zero[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double zero_objective = 0.0;
    double zero_gradient[6];
    if (aim_gasscf_ci_weighted_gradient(3, 2, roots, zero_weight, ci_test_h_apply,
            ci_test_sector_project, &op, 1e-12, &zero_objective, zero_gradient) != AIM_OK ||
        !ci_test_close(zero_objective, 1.0, 2e-12) ||
        !ci_test_vector("zero-weight excluded from objective", zero_gradient, zero, 6u)) {
        fprintf(stderr, "zero-weight root changed the weighted objective (E=%.17g)\n", zero_objective);
        return 1;
    }
    double residual[6];
    if (aim_gasscf_ci_zero_weight_residual(3, 2, roots, zero_weight, targets,
            ci_test_h_apply, ci_test_sector_project, &op, 1e-12, residual) != AIM_OK ||
        !ci_test_vector("zero-weight eigenvector residual", residual, zero, 6u)) return 1;
    double response[6];
    const double expected_response[6] = {0.0, 0.0, 0.0, 1.0, 0.0, 0.0};
    if (aim_gasscf_ci_zero_weight_response_jvp(3, 2, roots, zero_weight, targets,
            rotation, zero_dH, ci_test_h_apply, ci_test_sector_project, &op,
            1e-12, response) != AIM_OK ||
        !ci_test_vector("zero-weight exact response Jacobian", response, expected_response, 6u)) return 1;
    const double dH_offdiag[6] = {0.0, 0.0, 0.0, 0.5, 0.0, 0.0};
    const double zero_direction[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const double expected_mixed_response[6] = {0.0, 0.0, 0.0, 0.5, 0.0, 0.0};
    if (aim_gasscf_ci_zero_weight_response_jvp(3, 2, roots, zero_weight, targets,
            zero_direction, dH_offdiag, ci_test_h_apply, ci_test_sector_project, &op,
            1e-12, response) != AIM_OK ||
        !ci_test_vector("zero-weight H-prime response", response, expected_mixed_response, 6u)) return 1;

    puts("GASSCF CI manifold controls: exact sector, Stiefel/projective gauge, weighted gradient/HVP, and zero-weight response");
    return 0;
}
