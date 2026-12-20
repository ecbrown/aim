/*
 * test_h4_fedvr.c -- Td-projected adaptive spectral Galerkin controls
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failed;

#define CHECK(ok, ...) do { if (!(ok)) { \
    fprintf(stderr, "FAIL line %d: ", __LINE__); \
    fprintf(stderr, __VA_ARGS__); fputc('\n', stderr); failed = 1; \
} } while (0)

static int check_matrix(const aim_h4_fedvr_space *space, const double *matrix,
                        int skew, const char *name)
{
    double scale = 1.0;
    double defect = 0.0;
    for (int32_t i = 0; i < space->n_basis; ++i) {
        for (int32_t j = 0; j < space->n_basis; ++j) {
            const double value = matrix[(size_t)i * (size_t)space->n_basis + (size_t)j];
            const double transpose = matrix[(size_t)j * (size_t)space->n_basis + (size_t)i];
            CHECK(isfinite(value), "%s[%d,%d] is finite", name, (int)i, (int)j);
            scale = fmax(scale, fmax(fabs(value), fabs(transpose)));
            defect = fmax(defect, fabs(skew ? value + transpose : value - transpose));
        }
    }
    CHECK(defect <= 2e-9 * scale, "%s has the requested transpose symmetry (defect %.3g)", name, defect / scale);
    return defect <= 2e-9 * scale;
}

static int32_t raw_node_coordinate(const aim_h4_fedvr_space *space, int32_t global,
                                   double *coordinate)
{
    const int32_t p = space->polynomial_degree;
    const int32_t element = global / p;
    const int32_t local = global % p;
    if (element < 0 || element >= space->n_elements_per_axis || !coordinate) return AIM_ERR_RANGE;
    if (local == 0) {
        *coordinate = space->knots_y[element];
        return AIM_OK;
    }
    const double half = 0.5 * (space->knots_y[element + 1] - space->knots_y[element]);
    const double mid = 0.5 * (space->knots_y[element + 1] + space->knots_y[element]);
    const double node = -cos(AIM_PI * (double)local / (double)p);
    *coordinate = mid + half * node;
    return isfinite(*coordinate) ? AIM_OK : AIM_ERR_PRECISION;
}

static double *slater_interpolant(const aim_h4_fedvr_space *space, double zeta)
{
    double *coeff = (double *)malloc((size_t)space->n_basis * sizeof(double));
    unsigned char *seen = (unsigned char *)calloc((size_t)space->n_basis, sizeof(unsigned char));
    if (!coeff || !seen) { free(coeff); free(seen); return NULL; }
    for (int32_t raw = 0; raw < space->n_raw_basis; ++raw) {
        const int32_t n = space->n_1d;
        const int32_t i = raw / (n * n);
        const int32_t j = (raw / n) % n;
        const int32_t k = raw % n;
        double x = 0.0, y = 0.0, z = 0.0;
        int32_t rc = raw_node_coordinate(space, i + 1, &x);
        if (rc == AIM_OK) rc = raw_node_coordinate(space, j + 1, &y);
        if (rc == AIM_OK) rc = raw_node_coordinate(space, k + 1, &z);
        if (rc != AIM_OK) { free(coeff); free(seen); return NULL; }
        const int32_t basis = space->raw_to_a1[raw];
        const double radial = exp(-zeta * sqrt(x * x + y * y + z * z));
        const double projected_coefficient = radial / space->raw_a1_coefficient[raw];
        if (!seen[basis]) {
            coeff[basis] = projected_coefficient;
            seen[basis] = 1u;
        } else if (fabs(coeff[basis] - projected_coefficient) > 2e-12 * fmax(1.0, fabs(coeff[basis]))) {
            free(coeff); free(seen); return NULL;
        }
    }
    for (int32_t i = 0; i < space->n_basis; ++i) {
        if (!seen[i]) { free(coeff); free(seen); return NULL; }
    }
    free(seen);
    return coeff;
}

static int radial_quotient(const aim_h4_fedvr_space *space, const double *coeff,
                           double *overlap, double *kinetic, double *potential,
                           double *dilation_gram)
{
    *overlap = 0.0;
    *kinetic = 0.0;
    *potential = 0.0;
    *dilation_gram = 0.0;
    for (int32_t i = 0; i < space->n_basis; ++i) {
        for (int32_t j = 0; j < space->n_basis; ++j) {
            const double weight = coeff[i] * coeff[j];
            const size_t ij = (size_t)i * (size_t)space->n_basis + (size_t)j;
            *overlap += weight * space->S[ij];
            *kinetic += weight * space->T_y[ij];
            *potential += weight * space->V_y[ij];
            *dilation_gram += weight * space->Q_y[ij];
        }
    }
    return isfinite(*overlap) && isfinite(*kinetic) && isfinite(*potential) &&
           isfinite(*dilation_gram) && *overlap > 0.0;
}

static void check_single_coulomb(aim_ctx *ctx)
{
    const double charge[1] = {1.0};
    const double centre[3] = {0.0, 0.0, 0.0};
    aim_h4_fedvr_options options = {
        2, 1, 5.0, 2e-5, 2e-5, 64, 16
    };
    aim_h4_fedvr_space *space = NULL;
    const int32_t rc = aim_h4_fedvr_build_td_a1(ctx, &options, 1, charge, centre, &space);
    CHECK(rc == AIM_OK, "single Coulomb A1 build (%d): %s", (int)rc, aim_last_error_detail());
    if (rc != AIM_OK) return;
    CHECK(space->report.n_td_operations == 24 && space->report.td_geometry_residual == 0.0 &&
              space->report.td_mesh_residual <= 1e-12,
          "single center and its cusp-refined mesh have the 24-operation Td certificate");
    CHECK(space->report.n_raw_basis > space->report.n_basis &&
              space->report.td_projector_residual == 0.0,
          "single-center tensor basis is reduced by the exact A1 orbit projection");
    CHECK(space->report.dirichlet_boundary == 1 && space->report.half_width_y == options.half_width_y,
          "single-center result reports its finite Dirichlet box and width");
    CHECK(isfinite(space->report.potential_error_estimate) && space->report.potential_error_estimate >= 0.0 &&
              space->report.potential_n_evals > 0,
          "single-center adaptive Coulomb report carries an estimate and evaluation count");
    (void)check_matrix(space, space->S, 0, "single-center overlap");
    (void)check_matrix(space, space->T_y, 0, "single-center kinetic matrix");
    (void)check_matrix(space, space->V_y, 0, "single-center Coulomb matrix");
    (void)check_matrix(space, space->D_y, 1, "single-center dilation matrix");
    (void)check_matrix(space, space->Q_y, 0, "single-center dilation Gram matrix");

    double energy_small = INFINITY;
    double *trial = slater_interpolant(space, 1.0);
    CHECK(trial != NULL, "radial Slater interpolant is invariant under the projected Td orbits");
    if (trial) {
        double norm = 0.0, t = 0.0, v = 0.0, q = 0.0;
        CHECK(radial_quotient(space, trial, &norm, &t, &v, &q), "radial trial has a positive finite overlap");
        if (norm > 0.0) {
            const double t_ratio = t / norm;
            const double v_ratio = v / norm;
            const double energy = t_ratio + v_ratio;
            energy_small = energy;
            /* Independent exact 1s reference: T=1/2, V=-1, E=-1/2 Ha for Z=zeta=1. */
            CHECK(energy > -0.501 && energy < -0.25,
                  "single-Coulomb Slater quotient brackets the exact -1/2 Ha reference (got %.9g)", energy);
            CHECK(fabs(t_ratio - 0.5) < 0.3 && fabs(v_ratio + 1.0) < 0.35,
                  "single-Coulomb T and V separately approach the exact 1s values (T %.9g, V %.9g)",
                  t_ratio, v_ratio);
            CHECK(q >= -1e-10, "direct dilation Gram form is nonnegative on the radial Slater trial (%.9g)", q / norm);
            printf("H4 Galerkin single-Coulomb control: raw=%d A1=%d L=%.3f Dirichlet, T=%.9g V=%.9g E=%.9g\n",
                   (int)space->n_raw_basis, (int)space->n_basis, space->report.half_width_y,
                   t_ratio, v_ratio, energy);
        }
    }
    free(trial);
    aim_h4_fedvr_space_destroy(space);

    /* Repeat at a wider Dirichlet cube to expose the open-domain limit rather than assuming it. */
    options.half_width_y = 7.0;
    space = NULL;
    const int32_t wide_rc = aim_h4_fedvr_build_td_a1(ctx, &options, 1, charge, centre, &space);
    CHECK(wide_rc == AIM_OK, "wider single-Coulomb Dirichlet box build (%d): %s",
          (int)wide_rc, aim_last_error_detail());
    if (wide_rc == AIM_OK) {
        double energy_wide = INFINITY;
        trial = slater_interpolant(space, 1.0);
        if (trial) {
            double norm = 0.0, t = 0.0, v = 0.0, q = 0.0;
            if (radial_quotient(space, trial, &norm, &t, &v, &q)) energy_wide = (t + v) / norm;
        }
        CHECK(space->report.dirichlet_boundary == 1 && space->report.half_width_y == 7.0,
              "wider calculation reports the expanded Dirichlet domain");
        CHECK(isfinite(energy_wide) && fabs(energy_wide - energy_small) < 0.08,
              "single-Coulomb Slater quotient is stable when the open-domain box expands (%.9g -> %.9g)",
              energy_small, energy_wide);
        printf("H4 Galerkin open-domain check: L=5 E=%.9g; L=7 E=%.9g\n", energy_small, energy_wide);
        free(trial);
        aim_h4_fedvr_space_destroy(space);
    }
}

static void check_tetrahedral_projection(aim_ctx *ctx)
{
    const double s = 1.0 / (2.0 * sqrt(2.0));
    const double charge[4] = {1.0, 1.0, 1.0, 1.0};
    const double centre[12] = {
         s,  s,  s,
         s, -s, -s,
        -s,  s, -s,
        -s, -s,  s
    };
    const aim_h4_fedvr_options options = {
        2, 0, 2.0, 2e-5, 2e-5, 64, 16
    };
    aim_h4_fedvr_space *space = NULL;
    const int32_t rc = aim_h4_fedvr_build_td_a1(ctx, &options, 4, charge, centre, &space);
    CHECK(rc == AIM_OK, "tetrahedral four-Coulomb A1 build (%d): %s", (int)rc, aim_last_error_detail());
    if (rc != AIM_OK) return;
    CHECK(space->report.n_td_operations == 24 && space->report.td_geometry_residual <= 1e-14 &&
              space->report.td_mesh_residual <= 1e-12,
          "four equal tetrahedral centers and their mesh certify all 24 Td operations");
    CHECK(space->report.td_projector_residual == 0.0 && space->n_basis < space->n_raw_basis,
          "tetrahedral trial space is exactly reduced to Td A1");
    CHECK(space->report.dirichlet_boundary == 1 && space->report.half_width_y == options.half_width_y,
          "tetrahedral result reports the finite Dirichlet box and width");
    CHECK(isfinite(space->report.potential_error_estimate) && space->report.potential_error_estimate >= 0.0 &&
              space->report.potential_n_evals > 0,
          "tetrahedral adaptive Coulomb report carries an estimate and evaluation count");
    CHECK(space->S[0] > 0.0 && space->T_y[0] >= -1e-12 && space->V_y[0] < 0.0 && space->Q_y[0] >= -1e-12,
          "tetrahedral first A1 channel has positive S/T/Q and attractive Coulomb V");
    (void)check_matrix(space, space->S, 0, "tetrahedral overlap");
    (void)check_matrix(space, space->T_y, 0, "tetrahedral kinetic matrix");
    (void)check_matrix(space, space->V_y, 0, "tetrahedral Coulomb matrix");
    (void)check_matrix(space, space->D_y, 1, "tetrahedral dilation matrix");
    (void)check_matrix(space, space->Q_y, 0, "tetrahedral dilation Gram matrix");
    printf("H4 Galerkin Td A1 control: operations=%d raw=%d A1=%d L=%.3f Dirichlet, D-skew=%.3g Q-sym=%.3g\n",
           (int)space->report.n_td_operations, (int)space->n_raw_basis, (int)space->n_basis,
           space->report.half_width_y, space->report.dilation_antisymmetry_defect,
           space->report.q_symmetry_defect);
    aim_h4_fedvr_space_destroy(space);
    double broken[12];
    memcpy(broken, centre, sizeof(broken));
    broken[0] += 1e-3;
    space = NULL;
    const int32_t broken_rc = aim_h4_fedvr_build_td_a1(ctx, &options, 4, charge, broken, &space);
    CHECK(broken_rc == AIM_ERR_UNSUPPORTED && space == NULL,
          "a perturbed tetrahedron is refused instead of receiving an A1 label");
}

int main(void)
{
    if (aim_test_experimental_skipped("H4 adaptive Td spectral Galerkin channel; set AIM_RUN_EXPERIMENTAL=1 to run"))
        return aim_test_status(0);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) {
        fprintf(stderr, "FAIL: cannot create serial quadrature context\n");
        return 1;
    }
    check_single_coulomb(ctx);
    check_tetrahedral_projection(ctx);
    aim_ctx_destroy(ctx);
    return aim_test_status(failed ? 1 : 0);
}
