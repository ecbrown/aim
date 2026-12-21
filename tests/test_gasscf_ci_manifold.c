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

static int32_t ci_test_projector4(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n_det != 4 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) {
        const double *x = input + (size_t)r * 4u;
        double *y = output + (size_t)r * 4u;
        y[0] = y[1] = 0.5 * (x[0] + x[1]);
        y[2] = y[3] = 0.5 * (x[2] + x[3]);
    }
    return AIM_OK;
}

static int32_t ci_test_c2v_projector(
    void *context, int32_t n, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n != 4 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    const double operations[4][4] = {
        {1.0, 1.0, 1.0, 1.0},
        {1.0, -1.0, -1.0, 1.0},
        {1.0, 1.0, -1.0, -1.0},
        {1.0, -1.0, 1.0, -1.0}
    };
    for (int32_t r = 0; r < n_vec; ++r) {
        const double *x = input + (size_t)r * 4u;
        double *y = output + (size_t)r * 4u;
        for (int32_t p = 0; p < 4; ++p) {
            y[p] = 0.0;
            for (int32_t g = 0; g < 4; ++g) y[p] += operations[g][p] * x[p] * 0.25;
        }
    }
    return AIM_OK;
}

static int32_t ci_test_c3v_projector(
    void *context, int32_t n, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n != 3 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    const double h = sqrt(3.0) * 0.5;
    const double operations[6][4] = {
        {1.0, 0.0, 0.0, 1.0},
        {-0.5, -h, h, -0.5},
        {-0.5, h, -h, -0.5},
        {1.0, 0.0, 0.0, -1.0},
        {-0.5, -h, -h, 0.5},
        {-0.5, h, h, 0.5}
    };
    for (int32_t r = 0; r < n_vec; ++r) {
        const double *x = input + (size_t)r * 3u;
        double *y = output + (size_t)r * 3u;
        y[0] = 0.0;
        y[1] = 0.0;
        y[2] = 0.0;
        for (int32_t g = 0; g < 6; ++g) {
            const double *m = operations[g];
            y[0] += x[0];
            y[1] += m[0] * x[1] + m[1] * x[2];
            y[2] += m[2] * x[1] + m[3] * x[2];
        }
        y[0] /= 6.0;
        y[1] /= 6.0;
        y[2] /= 6.0;
    }
    return AIM_OK;
}

static int32_t ci_test_c3v_two_copy_action(
    void *context, int32_t operation, int32_t n_det, int32_t n_roots,
    const double *input, double *output)
{
    (void)context;
    if (operation < 0 || operation >= 6 || n_det != 4 || n_roots < 1 || !input || !output)
        return AIM_ERR_ARG;
    const double h = sqrt(3.0) * 0.5;
    const double operations[6][4] = {
        {1.0, 0.0, 0.0, 1.0},
        {-0.5, -h, h, -0.5},
        {-0.5, h, -h, -0.5},
        {1.0, 0.0, 0.0, -1.0},
        {-0.5, -h, -h, 0.5},
        {-0.5, h, h, 0.5}
    };
    const double *m = operations[operation];
    for (int32_t r = 0; r < n_roots; ++r) {
        const double *x = input + (size_t)r * 4u;
        double *y = output + (size_t)r * 4u;
        y[0] = m[0] * x[0] + m[1] * x[1];
        y[1] = m[2] * x[0] + m[3] * x[1];
        y[2] = m[0] * x[2] + m[1] * x[3];
        y[3] = m[2] * x[2] + m[3] * x[3];
    }
    return AIM_OK;
}

static int32_t ci_test_identity_project(
    void *context, int32_t n_det, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n_det < 1 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    if (input != output) memcpy(output, input, (size_t)n_det * (size_t)n_vec * sizeof(double));
    return AIM_OK;
}

static int32_t ci_test_oblique_projector2(
    void *context, int32_t n, int32_t n_vec, const double *input, double *output)
{
    (void)context;
    if (n != 2 || n_vec < 1 || !input || !output) return AIM_ERR_ARG;
    for (int32_t r = 0; r < n_vec; ++r) {
        output[(size_t)r * 2u] = input[(size_t)r * 2u] + input[(size_t)r * 2u + 1u];
        output[(size_t)r * 2u + 1u] = 0.0;
    }
    return AIM_OK;
}

static int32_t ci_test_hvp4(void *context, const double *input, double *output)
{
    const double *h = (const double *)context;
    if (!h || !input || !output) return AIM_ERR_ARG;
    for (int32_t i = 0; i < 4; ++i) {
        output[i] = 0.0;
        for (int32_t j = 0; j < 4; ++j) output[i] += h[(size_t)i * 4u + (size_t)j] * input[j];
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
    aim_gasscf_projected_basis *basis = NULL;
    int32_t basis_rank = -1;
    if (aim_gasscf_projected_basis_create_bounded(4, ci_test_projector4, NULL, 1e-12,
            8, &basis, &basis_rank) != AIM_OK || !basis || basis_rank != 2 ||
        aim_gasscf_projected_basis_rank(basis) != 2 ||
        aim_gasscf_projected_basis_is_identity(basis)) {
        fprintf(stderr, "exact projector range basis was not constructed with rank two\n");
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    aim_gasscf_projected_basis *bounded_basis = NULL;
    int32_t bounded_rank = -1;
    if (aim_gasscf_projected_basis_create_bounded(4, ci_test_projector4, NULL, 1e-12,
            1, &bounded_basis, &bounded_rank) != AIM_ERR_CONVERGE || bounded_basis || bounded_rank != 2) {
        fprintf(stderr, "projected basis rank bound did not refuse and report the exact rank\n");
        aim_gasscf_projected_basis_destroy(bounded_basis);
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    double idempotence = 0.0, orthogonality = 0.0, completeness = 0.0, trace_defect = 0.0;
    if (aim_gasscf_projected_basis_defects(basis, &idempotence, &orthogonality,
            &completeness, &trace_defect) != AIM_OK || idempotence > 1e-12 ||
        orthogonality > 1e-12 || completeness > 1e-12 || trace_defect > 1e-12) {
        fprintf(stderr, "projected basis certification defects exceed tolerance\n");
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    const double reduced[2] = {0.6, -0.8};
    const double expected_lift[4] = {0.6 / sqrt(2.0), 0.6 / sqrt(2.0),
                                     -0.8 / sqrt(2.0), -0.8 / sqrt(2.0)};
    double lifted[4], restricted[2];
    if (aim_gasscf_projected_basis_lift(basis, 1, reduced, lifted) != AIM_OK ||
        !ci_test_vector("orthonormal range lift", lifted, expected_lift, 4u) ||
        aim_gasscf_projected_basis_restrict(basis, 1, lifted, restricted) != AIM_OK ||
        !ci_test_vector("orthonormal range restrict", restricted, reduced, 2u)) {
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    double h4[16] = {
        1.0, 0.0, 0.4, 0.0,
        0.0, 3.0, 0.0, 0.2,
        0.4, 0.0, 2.0, 0.0,
        0.0, 0.2, 0.0, 4.0
    };
    double full_hvp[4], projected_hvp[4], reduced_hvp[2];
    if (ci_test_hvp4(h4, lifted, full_hvp) != AIM_OK ||
        ci_test_projector4(NULL, 4, 1, full_hvp, projected_hvp) != AIM_OK ||
        aim_gasscf_projected_basis_restrict(basis, 1, projected_hvp, reduced_hvp) != AIM_OK ||
        !ci_test_close(reduced_hvp[0], 0.96, 2e-12) ||
        !ci_test_close(reduced_hvp[1], -2.22, 2e-12)) {
        fprintf(stderr, "full and reduced projected HVPs disagree\n");
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }
    aim_gasscf_projected_basis_destroy(basis);

    const struct {
        int32_t dimension;
        aim_gas_ci_batch_op_fn projector;
        const char *name;
    } finite_groups[] = {
        {4, ci_test_c2v_projector, "C2v Abelian orbital range"},
        {3, ci_test_c3v_projector, "C3v non-Abelian orbital range"}
    };
    for (size_t g = 0u; g < sizeof(finite_groups) / sizeof(finite_groups[0]); ++g) {
        basis = NULL;
        basis_rank = -1;
        if (aim_gasscf_projected_basis_create_bounded(finite_groups[g].dimension,
                finite_groups[g].projector, NULL, 1e-12, 4, &basis, &basis_rank) != AIM_OK ||
            !basis || basis_rank != 1 || aim_gasscf_projected_basis_rank(basis) != 1) {
            fprintf(stderr, "%s projector did not expose its exact invariant range\n", finite_groups[g].name);
            aim_gasscf_projected_basis_destroy(basis);
            return 1;
        }
        double p2 = 0.0, q = 0.0, complete = 0.0, trace = 0.0;
        if (aim_gasscf_projected_basis_defects(basis, &p2, &q, &complete, &trace) != AIM_OK ||
            p2 > 2e-11 || q > 2e-11 || complete > 2e-11 || trace > 2e-11) {
            fprintf(stderr, "%s projector range failed exactness checks\n", finite_groups[g].name);
            aim_gasscf_projected_basis_destroy(basis);
            return 1;
        }
        const double unit_range[1] = {1.0};
        const double expected_range[4] = {1.0, 0.0, 0.0, 0.0};
        double actual_range[4] = {0.0, 0.0, 0.0, 0.0};
        if (aim_gasscf_projected_basis_lift(basis, 1, unit_range, actual_range) != AIM_OK ||
            !ci_test_vector(finite_groups[g].name, actual_range, expected_range,
                (size_t)finite_groups[g].dimension)) {
            aim_gasscf_projected_basis_destroy(basis);
            return 1;
        }
        aim_gasscf_projected_basis_destroy(basis);
    }
    basis = NULL;
    if (aim_gasscf_projected_basis_create(2, ci_test_oblique_projector2, NULL, 1e-12, &basis) !=
            AIM_ERR_PRECISION || basis != NULL) {
        fprintf(stderr, "non-orthogonal idempotent projector was accepted as a range projector\n");
        aim_gasscf_projected_basis_destroy(basis);
        return 1;
    }

    {
        const double roots_c3v[8] = {1.0, 0.0, 0.0, 0.0,
                                     0.0, 1.0, 0.0, 0.0};
        const double weights_c3v[2] = {0.5, 0.5};
        const double unequal_c3v[2] = {0.4, 0.6};
        double R_c3v[24], defects_c3v[6];
        if (aim_gasscf_ci_root_representation(4, 2, 6, roots_c3v, weights_c3v,
                ci_test_c3v_two_copy_action, NULL, R_c3v, defects_c3v) != AIM_OK) {
            fprintf(stderr, "complete equal-weight C3v root representation was not constructed\n");
            return 1;
        }
        for (int32_t g = 0; g < 6; ++g) if (defects_c3v[g] > 2e-12) {
            fprintf(stderr, "C3v root representation operation %d defect %.3e\n", (int)g, defects_c3v[g]);
            return 1;
        }
        double unequal_R[24], unequal_defect[6];
        if (aim_gasscf_ci_root_representation(4, 2, 6, roots_c3v, unequal_c3v,
                ci_test_c3v_two_copy_action, NULL, unequal_R, unequal_defect) != AIM_OK) return 1;
        double unequal_max = 0.0;
        for (int32_t g = 0; g < 6; ++g) unequal_max = fmax(unequal_max, unequal_defect[g]);
        if (unequal_max < 0.05) {
            fprintf(stderr, "unequal weights were falsely accepted for a non-Abelian root block\n");
            return 1;
        }
        const double candidate_c3v[8] = {1.0, 0.0, 0.25, 0.0,
                                         0.0, 1.0, 0.0, 0.25};
        const int32_t ops_c3v[6] = {0, 1, 2, 3, 4, 5};
        double retracted_c3v[8], retract_defect = 0.0;
        if (aim_gasscf_ci_equivariant_polar_retract(4, 2, 6, ops_c3v, 6, R_c3v,
                ci_test_c3v_two_copy_action, NULL, candidate_c3v, 1e-11,
                retracted_c3v, &retract_defect) != AIM_OK || retract_defect > 2e-11) {
            fprintf(stderr, "C3v equivariant polar retraction failed (defect %.3e)\n", retract_defect);
            return 1;
        }
        double step_norm = 0.0;
        for (size_t i = 0u; i < 8u; ++i)
            step_norm = fmax(step_norm, fabs(retracted_c3v[i] - roots_c3v[i]));
        if (step_norm < 0.05) {
            fprintf(stderr, "C3v invariant trial retraction did not retain its nonzero proposed step\n");
            return 1;
        }
        double D[4][4], rho[4][4] = {{0.0}}, rdm_defect = 0.0;
        for (int32_t col = 0; col < 4; ++col) {
            double input[4] = {0.0, 0.0, 0.0, 0.0}, output[4];
            input[col] = 1.0;
            if (ci_test_c3v_two_copy_action(NULL, 1, 4, 1, input, output) != AIM_OK) return 1;
            for (int32_t row = 0; row < 4; ++row) D[row][col] = output[row];
        }
        for (int32_t i = 0; i < 4; ++i) for (int32_t j = 0; j < 4; ++j)
            for (int32_t r = 0; r < 2; ++r)
                rho[i][j] += weights_c3v[r] * retracted_c3v[(size_t)r * 4u + (size_t)i] *
                             retracted_c3v[(size_t)r * 4u + (size_t)j];
        for (int32_t p = 0; p < 4; ++p) for (int32_t q = 0; q < 4; ++q) {
            double transformed = 0.0;
            for (int32_t i = 0; i < 4; ++i) for (int32_t j = 0; j < 4; ++j)
                transformed += D[p][i] * rho[i][j] * D[q][j];
            rdm_defect = fmax(rdm_defect, fabs(transformed - rho[p][q]));
        }
        if (rdm_defect > 2e-11) {
            fprintf(stderr, "nonzero C3v trial weighted determinant density lost covariance %.3e\n", rdm_defect);
            return 1;
        }
        printf("equivariant CI retraction: C3v equal-weight root block, nonzero step %.2e, weighted density defect %.2e, unequal-weight refusal witness %.2e\n",
            step_norm, rdm_defect, unequal_max);
    }

    {
        /* A second copy of the real C3v irrep gives a nonzero physical
         * symmetry-preserving CI tangent after quotienting the equal-weight
         * root-frame gauge. This checks the root intertwiner and Stiefel
         * projections together, rather than only checking the polar map. */
        const double roots[8] = {1.0, 0.0, 0.0, 0.0,
                                 0.0, 1.0, 0.0, 0.0};
        const double weights[2] = {0.5, 0.5};
        const double ambient[8] = {0.2, -0.4, 0.6, 0.1,
                                   0.7, 0.3, -0.2, 0.5};
        const int32_t ops[6] = {0, 1, 2, 3, 4, 5};
        double R[24], defects[6], invariant[8], tangent[8], transformed[8];
        if (aim_gasscf_ci_root_representation(4, 2, 6, roots, weights,
                ci_test_c3v_two_copy_action, NULL, R, defects) != AIM_OK ||
            aim_gasscf_ci_intertwiner_project(4, 2, 6, ops, 6, R,
                ci_test_c3v_two_copy_action, NULL, ambient, invariant) != AIM_OK ||
            aim_gasscf_ci_stiefel_project(4, 2, roots, weights, invariant,
                AIM_GASSCF_CI_TANGENT_PROJECTIVE, ci_test_identity_project, NULL,
                1e-11, tangent) != AIM_OK) {
            fprintf(stderr, "C3v weighted root-block tangent projection failed\n");
            return 1;
        }
        double tangent_norm = 0.0, stiefel_defect = 0.0, intertwiner_defect = 0.0;
        for (size_t i = 0u; i < 8u; ++i) tangent_norm += tangent[i] * tangent[i];
        for (int32_t i = 0; i < 2; ++i) for (int32_t j = 0; j < 2; ++j) {
            double cy = 0.0, yc = 0.0;
            for (int32_t k = 0; k < 4; ++k) {
                cy += roots[(size_t)i * 4u + (size_t)k] * tangent[(size_t)j * 4u + (size_t)k];
                yc += tangent[(size_t)i * 4u + (size_t)k] * roots[(size_t)j * 4u + (size_t)k];
            }
            stiefel_defect = fmax(stiefel_defect, fabs(cy + yc));
        }
        for (int32_t g = 0; g < 6; ++g) {
            if (ci_test_c3v_two_copy_action(NULL, g, 4, 2, tangent, transformed) != AIM_OK) return 1;
            for (int32_t r = 0; r < 2; ++r) for (int32_t k = 0; k < 4; ++k) {
                double represented = 0.0;
                for (int32_t s = 0; s < 2; ++s)
                    represented += tangent[(size_t)s * 4u + (size_t)k] *
                                   R[(size_t)g * 4u + (size_t)s * 2u + (size_t)r];
                intertwiner_defect = fmax(intertwiner_defect,
                    fabs(transformed[(size_t)r * 4u + (size_t)k] - represented));
            }
        }
        if (!(tangent_norm > 1e-3) || stiefel_defect > 2e-11 || intertwiner_defect > 2e-11) {
            fprintf(stderr, "C3v joint root tangent lost nonzero/invariant tangent (norm %.3e, Stiefel %.3e, intertwiner %.3e)\n",
                sqrt(tangent_norm), stiefel_defect, intertwiner_defect);
            return 1;
        }
        printf("equivariant CI tangent: C3v equal-weight two-copy block, norm %.2e, Stiefel %.2e, intertwiner %.2e\n",
            sqrt(tangent_norm), stiefel_defect, intertwiner_defect);
    }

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
