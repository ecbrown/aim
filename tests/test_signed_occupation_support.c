/* Exact signed-channel support in the ordinary and scaled density evaluators.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_test_threads.h"

#define CHECK(cond, ...)                                \
    do {                                                \
        if (!(cond)) {                                  \
            fprintf(stderr, "FAIL: ");                 \
            fprintf(stderr, __VA_ARGS__);               \
            fputc('\n', stderr);                        \
            return 1;                                   \
        }                                               \
    } while (0)

static double gaussian_density(double alpha, double coefficient, double x[3])
{
    const double r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    return coefficient * coefficient * exp(-2.0 * alpha * r2);
}

static int test_signed_density_jets(aim_ctx *ctx, const aim_wfn *wfn, double coefficient,
                                    double alpha, double x[3])
{
    const double point[3] = {x[0], x[1], x[2]};
    double rho = 0.0, grad[3] = {0.0}, hess[9] = {0.0}, lap = 0.0, G = 0.0, K = 0.0;
    CHECK(aim_eval_density_batch(ctx, wfn, 1, point, 2, 1, &rho, grad, hess, &lap, &G, &K) == AIM_OK,
          "ordinary signed-channel evaluation status");

    const double expected_rho = 0.95 * gaussian_density(alpha, coefficient, x);
    const double r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    const double tol = 2e-13;
    CHECK(expected_rho > 0.0 && fabs(rho - expected_rho) <= tol * expected_rho,
          "rho %.17g differs from signed analytic value %.17g", rho, expected_rho);
    for (int i = 0; i < 3; ++i) {
        const double expected_grad = -4.0 * alpha * x[i] * expected_rho;
        CHECK(fabs(grad[i] - expected_grad) <= tol * fmax(1.0, fabs(expected_grad)),
              "gradient %d %.17g differs from signed analytic value %.17g", i, grad[i], expected_grad);
        for (int j = 0; j < 3; ++j) {
            const double expected_hess = expected_rho *
                (16.0 * alpha * alpha * x[i] * x[j] - (i == j ? 4.0 * alpha : 0.0));
            CHECK(fabs(hess[3 * i + j] - expected_hess) <= tol * fmax(1.0, fabs(expected_hess)),
                  "Hessian %d,%d %.17g differs from signed analytic value %.17g", i, j,
                  hess[3 * i + j], expected_hess);
        }
    }
    const double expected_lap = expected_rho * (16.0 * alpha * alpha * r2 - 12.0 * alpha);
    const double expected_G = 2.0 * alpha * alpha * r2 * expected_rho;
    const double expected_K = (3.0 * alpha - 2.0 * alpha * alpha * r2) * expected_rho;
    CHECK(fabs(lap - expected_lap) <= tol * fmax(1.0, fabs(expected_lap)),
          "Laplacian %.17g differs from signed analytic value %.17g", lap, expected_lap);
    CHECK(fabs(G - expected_G) <= tol * fmax(1.0, fabs(expected_G)),
          "G %.17g differs from signed analytic value %.17g", G, expected_G);
    CHECK(fabs(K - expected_K) <= tol * fmax(1.0, fabs(expected_K)),
          "K %.17g differs from signed analytic value %.17g", K, expected_K);
    return 0;
}

static int test_scaled_log_density(const aim_wfn *wfn, double coefficient, double alpha)
{
    const int32_t group[1] = {0};
    const int32_t lead[1] = {0};
    const int32_t orbital_offsets[3] = {0, 1, 2};
    const aim_logdensity_term orbital_terms[2] = {{coefficient, 0},
                                                   {sqrt(1.0e15) * coefficient, 0}};
    const double point[3] = {0.0, 0.0, 50.0};
    double scratch[5] = {0.0}, log_rho = 0.0, grad[3] = {0.0};
    CHECK(aim_eval_logdensity(wfn, group, lead, 1, orbital_offsets, orbital_terms, point,
                                scratch, &log_rho, grad) == 1,
          "scaled log-density rejected the positive signed Gaussian tail");
    const double r2 = point[2] * point[2];
    const double expected_log_rho = log(0.95 * coefficient * coefficient) - 2.0 * alpha * r2;
    const double expected_grad_z = -4.0 * alpha * point[2];
    CHECK(isfinite(log_rho) && fabs(log_rho - expected_log_rho) < 2e-12,
          "scaled log-density %.17g differs from signed analytic value %.17g", log_rho, expected_log_rho);
    CHECK(grad[0] == 0.0 && grad[1] == 0.0 && fabs(grad[2] - expected_grad_z) < 2e-12,
          "scaled log-density gradient [%.17g, %.17g, %.17g] differs from analytic Gaussian gradient",
          grad[0], grad[1], grad[2]);
    return 0;
}

int main(void)
{
    const double charges[1] = {1.0};
    const double center[3] = {0.0, 0.0, 0.0};
    const int32_t primitive_center[1] = {0};
    const int32_t angular[3] = {0, 0, 0};
    const double alpha = 0.7;
    const double exponents[1] = {alpha};
    const double occupations[2] = {1.0, -5.0e-17};
    const double normalized = pow(2.0 * alpha / AIM_PI, 0.75);
    const double coefficients[2] = {normalized, sqrt(1.0e15) * normalized};
    int32_t status = AIM_OK;
    aim_wfn *wfn = aim_wfn_create_raw_prims(
        1, charges, center, 1, primitive_center, NULL, angular, exponents, 2,
        occupations, coefficients, NULL, 0, NULL, NULL, &status);
    CHECK(wfn != NULL && status == AIM_OK, "signed raw-primitive construction (%d)", (int)status);
    CHECK(aim_wfn_nelec(wfn) == 1.0, "small signed occupation changed electron trace unexpectedly");
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context creation");

    double point[3] = {0.23, -0.31, 0.64};
    int rc = test_signed_density_jets(ctx, wfn, normalized, alpha, point);
    if (rc != 0) return rc;
    rc = test_scaled_log_density(wfn, normalized, alpha);
    if (rc != 0) return rc;

    aim_ctx_destroy(ctx);
    aim_wfn_destroy(wfn);
    puts("PASS: exact signed occupation support in ordinary and scaled density kernels");
    return 0;
}
