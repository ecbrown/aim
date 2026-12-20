/*
 * test_h4_fedvr.c -- Td-projected adaptive spectral Galerkin controls
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_h4_scale_fedvr_internal.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"
#include "aim/constants.h"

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

static double scale_unit_moment(size_t power)
{
    return (power & 1u) ? 0.0 : 2.0 / ((double)power + 1.0);
}

static double scale_coordinate_moment(double center, double half, size_t x_power, int power)
{
    const double m0 = scale_unit_moment(x_power);
    const double m1 = scale_unit_moment(x_power + 1u);
    if (power == 1) return center * m0 + half * m1;
    const double m2 = scale_unit_moment(x_power + 2u);
    return center * center * m0 + 2.0 * center * half * m1 + half * half * m2;
}

static double scale_chebyshev_node(size_t j, size_t p)
{
    return -cos(acos(-1.0) * (double)j / (double)p);
}

static void scale_lagrange_polynomial(size_t p, size_t at, double *coef)
{
    for (size_t k = 0; k <= p; ++k) coef[k] = 0.0;
    coef[0] = 1.0;
    size_t degree = 0u;
    double denominator = 1.0;
    const double xat = scale_chebyshev_node(at, p);
    for (size_t j = 0; j <= p; ++j) {
        if (j == at) continue;
        const double xj = scale_chebyshev_node(j, p);
        for (size_t k = degree + 1u; k > 0u; --k)
            coef[k] = coef[k - 1u] - xj * coef[k];
        coef[0] *= -xj;
        denominator *= xat - xj;
        ++degree;
    }
    for (size_t k = 0; k <= p; ++k) coef[k] /= denominator;
}

typedef struct physical_scale_context {
    const aim_h4_fedvr_space *space;
    size_t calls;
} physical_scale_context;

static int32_t physical_scale_observables(const aim_h4_scale_operator *op,
                                          const double *state_re, const double *state_im,
                                          size_t n_observables, double *values, void *user_data)
{
    if (!op || !state_re || !state_im || n_observables != 2u || !values || !user_data)
        return AIM_ERR_ARG;
    physical_scale_context *context = (physical_scale_context *)user_data;
    const aim_h4_fedvr_space *space = context ? context->space : NULL;
    const aim_h4_scale_mesh *mesh = aim_h4_scale_operator_mesh(op);
    const size_t n_channel = aim_h4_scale_operator_n_channel(op);
    const size_t n_elements = aim_h4_scale_mesh_n_elements(mesh);
    const double *edges = aim_h4_scale_mesh_edges(mesh);
    const int32_t *orders = aim_h4_scale_mesh_orders(mesh);
    size_t full_nodes = 1u;
    if (!space || !mesh || !edges || !orders || n_channel != (size_t)space->n_basis ||
        !space->S || aim_h4_scale_operator_dimension(op) !=
                         aim_h4_scale_mesh_n_dof(mesh) * n_channel)
        return AIM_ERR_ARG;
    for (size_t e = 0; e < n_elements; ++e) {
        if (orders[e] < 1 || orders[e] > 16) return AIM_ERR_RANGE;
        full_nodes += (size_t)orders[e];
    }
    double first = 0.0, second = 0.0;
    size_t node_offset = 0u;
    for (size_t e = 0; e < n_elements; ++e) {
        const size_t p = (size_t)orders[e];
        const double left = edges[e], right = edges[e + 1u];
        const double center = 0.5 * (left + right), half = 0.5 * (right - left);
        double lagrange[17][17] = {{0.0}};
        for (size_t i = 0; i <= p; ++i) scale_lagrange_polynomial(p, i, lagrange[i]);
        for (size_t i = 0; i <= p; ++i) {
            const size_t full_i = node_offset + i;
            if (full_i == 0u || full_i + 1u == full_nodes) continue;
            const size_t scale_i = full_i - 1u;
            for (size_t j = 0; j <= p; ++j) {
                const size_t full_j = node_offset + j;
                if (full_j == 0u || full_j + 1u == full_nodes) continue;
                const size_t scale_j = full_j - 1u;
                double first_ij = 0.0, second_ij = 0.0;
                for (size_t k = 0; k <= p; ++k)
                    for (size_t l = 0; l <= p; ++l) {
                        const size_t degree = k + l;
                        const double product = lagrange[i][k] * lagrange[j][l];
                        first_ij += product * scale_coordinate_moment(center, half, degree, 1);
                        second_ij += product * scale_coordinate_moment(center, half, degree, 2);
                    }
                first_ij *= half;
                second_ij *= half;
                for (size_t c = 0; c < n_channel; ++c)
                    for (size_t d = 0; d < n_channel; ++d) {
                        const size_t ij = scale_i * n_channel + c;
                        const size_t kl = scale_j * n_channel + d;
                        const double pair = state_re[ij] * state_re[kl] +
                                            state_im[ij] * state_im[kl];
                        const double weight = pair * space->S[c * n_channel + d];
                        first += first_ij * weight;
                        second += second_ij * weight;
                    }
            }
        }
        node_offset += p;
    }
    double norm = 0.0;
    const int32_t rc = aim_h4_scale_state_metrics(op, state_re, state_im, &norm, NULL);
    if (rc != AIM_OK || !(norm > 0.0) || !isfinite(first) || !isfinite(second))
        return rc == AIM_OK ? AIM_ERR_RANGE : rc;
    const double norm2 = norm * norm;
    values[0] = first / norm2;
    values[1] = second / norm2;
    ++context->calls;
    return AIM_OK;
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

static int matrix_bilinears(const aim_h4_fedvr_space *space, const double *coeff,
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

static double check_ground_ritz(const aim_h4_fedvr_space *space, double scale_a, const char *label,
                                double *derivative_out, double *dilation_gram_out)
{
    if (derivative_out) *derivative_out = NAN;
    if (dilation_gram_out) *dilation_gram_out = NAN;
    const size_t n = (size_t)space->n_basis;
    double *coeff = (double *)malloc(n * sizeof(double));
    if (!coeff) {
        CHECK(0, "%s coefficient allocation succeeds", label);
        return NAN;
    }
    double energy = NAN, residual = INFINITY;
    const int32_t rc = aim_h4_fedvr_ground_a1(space, scale_a, &energy, coeff, &residual);
    CHECK(rc == AIM_OK, "%s generalized A1 Ritz solve (%d): %s", label, (int)rc, aim_last_error_detail());
    if (rc == AIM_OK) {
        double norm = 0.0, kinetic = 0.0, potential = 0.0, q = 0.0;
        CHECK(matrix_bilinears(space, coeff, &norm, &kinetic, &potential, &q),
              "%s generalized Ritz vector has finite bilinears", label);
        CHECK(fabs(norm - 1.0) <= 2e-10, "%s Ritz vector is S normalized (%.12g)", label, norm);
        const double scale_inv = 1.0 / scale_a;
        const double reconstructed = kinetic * scale_inv * scale_inv + potential * scale_inv;
        CHECK(fabs(reconstructed - energy) <= 2e-9 * fmax(1.0, fabs(energy)),
              "%s generalized eigenvalue agrees with T/a^2+V/a bilinears", label);
        CHECK(isfinite(residual) && residual <= 1e-8,
              "%s generalized Ritz residual is certified (%.3g)", label, residual);
        CHECK(q >= -1e-10, "%s direct dilation Gram is nonnegative (%.9g)", label, q);
        if (derivative_out)
            *derivative_out = -2.0 * kinetic * scale_inv * scale_inv * scale_inv -
                              potential * scale_inv * scale_inv;
        if (dilation_gram_out) *dilation_gram_out = q;
    }
    free(coeff);
    return energy;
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
    const double ground_small = check_ground_ritz(space, 1.0, "single-Coulomb H 1s", NULL, NULL);
    CHECK(isfinite(ground_small) && ground_small > -0.5001 && ground_small < -0.40,
          "single-Coulomb generalized ground Ritz value approaches the exact -1/2 Ha limit (got %.9g)",
          ground_small);

    double energy_small = INFINITY;
    double *trial = slater_interpolant(space, 1.0);
    CHECK(trial != NULL, "radial Slater interpolant is invariant under the projected Td orbits");
    if (trial) {
        double norm = 0.0, t = 0.0, v = 0.0, q = 0.0;
        CHECK(matrix_bilinears(space, trial, &norm, &t, &v, &q), "radial trial has a positive finite overlap");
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
            if (matrix_bilinears(space, trial, &norm, &t, &v, &q)) energy_wide = (t + v) / norm;
        }
        CHECK(space->report.dirichlet_boundary == 1 && space->report.half_width_y == 7.0,
              "wider calculation reports the expanded Dirichlet domain");
        const double ground_wide = check_ground_ritz(space, 1.0, "wider single-Coulomb H 1s", NULL, NULL);
        CHECK(isfinite(energy_wide) && fabs(energy_wide - energy_small) < 0.08,
              "single-Coulomb Slater quotient is stable when the open-domain box expands (%.9g -> %.9g)",
              energy_small, energy_wide);
        CHECK(isfinite(ground_wide) && ground_wide > -0.5001 && ground_wide < -0.38,
              "wider single-Coulomb generalized ground remains in the physical -1/2 Ha bound window (%.9g)",
              ground_wide);
        printf("H4 Galerkin open-domain check: Slater L=5 E=%.9g L=7 E=%.9g; Ritz L=5 E=%.9g L=7 E=%.9g\n",
               energy_small, energy_wide, ground_small, ground_wide);
        free(trial);
        aim_h4_fedvr_space_destroy(space);
    }
}

static void check_hydrogenic_ritz_ladder(aim_ctx *ctx)
{
    static const int32_t degree[] = {2, 2, 3};
    static const int32_t refinement[] = {1, 2, 2};
    double energy[3] = {NAN, NAN, NAN};
    int32_t n_basis[3] = {0, 0, 0};
    for (int32_t level = 0; level < 3; ++level) {
        const aim_h4_fedvr_options options = {
            degree[level], refinement[level], 5.0, 2e-5, 2e-5, 64, 16
        };
        const double charge[1] = {1.0};
        const double centre[3] = {0.0, 0.0, 0.0};
        aim_h4_fedvr_space *space = NULL;
        const int32_t rc = aim_h4_fedvr_build_td_a1(ctx, &options, 1, charge, centre, &space);
        CHECK(rc == AIM_OK, "hydrogenic h/p ladder level %d build (%d): %s",
              (int)level, (int)rc, aim_last_error_detail());
        if (rc != AIM_OK) return;
        energy[level] = check_ground_ritz(space, 1.0, "hydrogenic h/p ladder", NULL, NULL);
        n_basis[level] = space->n_basis;
        CHECK(space->report.n_td_operations == 24 && space->report.td_projector_residual == 0.0,
              "hydrogenic h/p ladder level %d remains Td A1", (int)level);
        CHECK(isfinite(energy[level]) && energy[level] > -0.5001,
              "finite-box Ritz level %d respects the exact -1/2 Ha lower bound (%.9g)",
              (int)level, energy[level]);
        if (level > 0) {
            CHECK(n_basis[level] > n_basis[level - 1], "nested h/p level %d increases A1 dimension", (int)level);
            CHECK(energy[level] <= energy[level - 1] + 5e-5,
                  "nested h/p level %d lowers or preserves the Ritz ground energy within the matrix quadrature tolerance (%.9g -> %.9g)",
                  (int)level, energy[level - 1], energy[level]);
        }
        printf("H 1s h/p Ritz level %d: p=%d cusp_refinement=%d elements/axis=%d A1=%d "
               "E=%.12g Ha V_error_est=%.3g evals=%lld\n",
               (int)level, (int)degree[level], (int)refinement[level],
               (int)space->report.n_elements_per_axis, (int)space->n_basis, energy[level],
               space->report.potential_error_estimate, (long long)space->report.potential_n_evals);
        aim_h4_fedvr_space_destroy(space);
    }
    CHECK(isfinite(energy[2]) && energy[2] < -0.47,
          "refined H 1s Ritz value approaches -1/2 Ha (final %.12g, error %.4g)",
          energy[2], fabs(energy[2] + 0.5));
}

static void check_physical_scaled_packet(const aim_h4_fedvr_space *space)
{
    if (!space || space->n_basis <= 0) {
        CHECK(0, "physical scaled packet receives the verified Td A1 spatial space");
        return;
    }
    const size_t n = (size_t)space->n_basis;
    double *channel_re = (double *)malloc(n * sizeof(*channel_re));
    double *channel_im = (double *)calloc(n, sizeof(*channel_im));
    CHECK(channel_re && channel_im, "physical packet allocates its native A1 channel vector");
    if (!channel_re || !channel_im) {
        free(channel_re);
        free(channel_im);
        return;
    }
    /* Archived Td breathing initializer values; sigma is the Gaussian exponent width,
     * so the initial probability standard deviation is sigma/sqrt(2). */
    const double a0 = 0.7;
    const double sigma = 0.04132855;
    double electronic_energy = NAN, electronic_residual = INFINITY;
    int32_t rc = aim_h4_fedvr_ground_a1(space, a0, &electronic_energy,
                                        channel_re, &electronic_residual);
    CHECK(rc == AIM_OK, "physical packet obtains the a0 Ritz channel (%d): %s",
          (int)rc, aim_last_error_detail());
    if (rc != AIM_OK) {
        free(channel_re);
        free(channel_im);
        return;
    }
    double channel_norm = 0.0;
    if (rc == AIM_OK) {
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j)
                channel_norm += channel_re[i] * space->S[i * n + j] * channel_re[j];
        CHECK(fabs(channel_norm - 1.0) <= 2e-10 && isfinite(electronic_energy) &&
                  isfinite(electronic_residual) && electronic_residual <= 1e-8,
              "physical packet uses the S-normalized converged Ritz channel (norm %.12g residual %.3g)",
              channel_norm, electronic_residual);
    }

    const double edges[3] = {0.4, 0.7, 1.0};
    const int32_t orders[2] = {4, 4};
    aim_h4_scale_mesh *mesh = NULL;
    rc = aim_h4_scale_mesh_create(edges, orders, 2u, AIM_H4_SCALE_CONTINUUM_LIMIT, &mesh);
    CHECK(rc == AIM_OK, "physical packet creates a finite Dirichlet scale box around the initial packet");
    physical_scale_context observable_context = {space, 0u};
    aim_h4_scale_adaptive_result result;
    memset(&result, 0, sizeof(result));
    if (rc == AIM_OK) {
        aim_h4_scale_td_a1_options options = {
            .initial_mesh = mesh,
            .nuclear_mass_me = 1.5 * AIM_M_PROTON_AU,
            .initial_scale_bohr = a0,
            .initial_sigma_bohr = sigma, /* Gaussian parameter; initial probability SD is sigma/sqrt(2). */
            .initial_channel_re = channel_re,
            .initial_channel_im = channel_im,
            .propagation = {
                AIM_H4_SCALE_REAL_TIME, 0.02, 0.005, 1e-7, 0.005,
                1e-8, 1e-6, NAN, 256, 64
            },
            .refinement = {0.2, 1e-8, 0.2, 1.5, 6, 4u, 15u},
            .convergence = {1e-7, 5e-4, 5e-4, 5e-3, 5e-3},
            .quadrature_error_tolerance = 1e-5,
            .max_mesh_levels = 3,
            .max_time_refinements = 1,
            .n_observables = 2u,
            .observable = physical_scale_observables,
            .observable_user_data = &observable_context
        };
        rc = aim_h4_scale_adaptive_solve_td_a1(space, &options, &result);
        if (rc != AIM_OK || !result.converged || !result.mesh_converged || !result.time_converged ||
            result.mesh_levels < 2 || result.time_levels < 2 || observable_context.calls < 4u ||
            !result.error.element_error || !result.error.modal_tail_ratio) {
            fprintf(stderr,
                    "physical H4 packet diagnostic: rc=%d mesh_levels=%d time_levels=%d "
                    "converged=%d mesh=%d time=%d calls=%zu norm=%.9g energy=%.12g "
                    "<a>=%.9g <a2>=%.9g residual=%.9g left=%.9g right=%.9g quad=%.9g "
                    "time_state=%.9g time_phase=%.9g mesh_state=%.9g mesh_phase=%.9g "
                    "initial_projection=%.9g detail=%s\n",
                    (int)rc, (int)result.mesh_levels, (int)result.time_levels,
                    (int)result.converged, (int)result.mesh_converged,
                    (int)result.time_converged, observable_context.calls,
                    result.error.total_norm, result.error.energy_ha,
                    result.n_observables > 0u ? result.observables[0] : NAN,
                    result.n_observables > 1u ? result.observables[1] : NAN,
                    result.error.max_residual, result.error.left_boundary_population,
                    result.error.right_boundary_population, result.error.quadrature_error_estimate,
                    result.time_convergence.state_error, result.time_convergence.phase_error_rad,
                    result.mesh_convergence.state_error, result.mesh_convergence.phase_error_rad,
                    result.initial_projection.orthogonal_projection_error,
                    aim_last_error_detail() ? aim_last_error_detail() : "(none)");
        }
        CHECK(rc == AIM_OK && result.converged && result.mesh_converged && result.time_converged &&
                  result.mesh_levels >= 2 && result.time_levels >= 2 && observable_context.calls >= 4u &&
                  result.n_observables == 2u && result.error.element_error && result.error.modal_tail_ratio,
              "physical Ritz channel passes bounded h/p, time, projection and residual refinement");
        if (rc == AIM_OK && result.converged) {
            const aim_h4_scale_mesh *final_mesh = aim_h4_scale_operator_mesh(result.op);
            const size_t n_final_elements = aim_h4_scale_mesh_n_elements(final_mesh);
            const size_t n_final_dof = aim_h4_scale_mesh_n_dof(final_mesh);
            const double *final_edges = aim_h4_scale_mesh_edges(final_mesh);
            const int32_t *final_orders = aim_h4_scale_mesh_orders(final_mesh);
            int32_t min_order = INT32_MAX, max_order = 0;
            double max_tail = 0.0;
            for (size_t e = 0; e < n_final_elements; ++e) {
                max_tail = fmax(max_tail, result.modal_tail_ratio[e]);
                min_order = final_orders[e] < min_order ? final_orders[e] : min_order;
                max_order = final_orders[e] > max_order ? final_orders[e] : max_order;
            }
            CHECK(isfinite(result.observables[0]) && result.observables[0] > edges[0] &&
                      result.observables[0] < edges[2] && isfinite(result.observables[1]) &&
                      result.observables[1] + 1e-10 >= result.observables[0] * result.observables[0],
                  "exact FE polynomial moments give physical finite <a> and nonnegative variance");
            CHECK(fabs(result.observables[0] - a0) <= 0.01,
                  "short constrained packet remains localized near its archived scale (%.9g vs %.9g)",
                  result.observables[0], a0);
            CHECK(fabs(result.propagation.final_norm - result.propagation.initial_norm) <= 2e-8 &&
                      result.propagation.max_real_time_energy_drift_ha <= 2e-7,
                  "real-time global continuity and Hermitian energy drift remain bounded");
            printf("H4^3+ constrained Td packet: model=fixed-shape Born-Huang, M=3mp/2, "
                   "initial/final Dirichlet a=[%.2f,%.2f]/[%.2f,%.2f], a0=%.8g sigma_parameter=%.8g, "
                   "A1=%d E_elec=%.12g residual=%.3g; t=%.3g au, mesh/time levels=%d/%d, "
                   "elements/dof=%zu/%zu p=%d..%d, norm=%.12g, E=%.12g -> %.12g Ha, "
                   "<a>=%.12g <a2>=%.12g, time state/phase=%.3g/%.3g mesh state/phase=%.3g/%.3g, "
                   "residual=%.3g tail=%.3g edges=%.3g/%.3g quad=%.3g reprojection=%.3g, "
                   "D-skew=%.3g Q-sym=%.3g; constrained short-time control, not a full explosion solution\n",
                   edges[0], edges[2], final_edges[0], final_edges[n_final_elements],
                   a0, sigma, (int)space->n_basis,
                   electronic_energy, electronic_residual,
                   result.propagation.reached_time_au, (int)result.mesh_levels,
                   (int)result.time_levels, n_final_elements, n_final_dof,
                   (int)min_order, (int)max_order,
                   result.propagation.initial_norm, result.propagation.initial_energy_ha,
                   result.propagation.final_energy_ha, result.observables[0], result.observables[1],
                   result.time_convergence.state_error, result.time_convergence.phase_error_rad,
                   result.mesh_convergence.state_error, result.mesh_convergence.phase_error_rad,
                   result.error.max_residual, max_tail, result.error.left_boundary_population,
                   result.error.right_boundary_population, result.error.quadrature_error_estimate,
                   result.initial_projection.orthogonal_projection_error,
                   space->report.dilation_antisymmetry_defect, space->report.q_symmetry_defect);
        }
        aim_h4_scale_adaptive_result_free(&result);
    }
    aim_h4_scale_mesh_free(mesh);
    free(channel_re);
    free(channel_im);
}

static double ground_energy_at_scale(const aim_h4_fedvr_space *space, double scale_a, const char *label)
{
    double energy = NAN;
    const int32_t rc = aim_h4_fedvr_ground_a1(space, scale_a, &energy, NULL, NULL);
    CHECK(rc == AIM_OK, "%s generalized Ritz solve at a=%.6g (%d): %s",
          label, scale_a, (int)rc, aim_last_error_detail());
    return energy;
}

static void check_compact_h4_physical_ladder(aim_ctx *ctx)
{
    static const int32_t degree[] = {2, 2, 3, 2};
    static const int32_t refinement[] = {0, 1, 1, 1};
    static const double half_width[] = {2.0, 2.0, 2.0, 3.0};
    const double scale_a = 2.0;
    const double step = 2e-3;
    const double s = 1.0 / (2.0 * sqrt(2.0));
    const double charge[4] = {1.0, 1.0, 1.0, 1.0};
    const double centre[12] = {
         s,  s,  s,
         s, -s, -s,
        -s,  s, -s,
        -s, -s,  s
    };
    printf("compact Td ladder: scaled y vertices are ±1/(2√2), physical edge a=%.1f bohr\n", scale_a);
    double energy[4] = {NAN, NAN, NAN, NAN};
    double derivative[4] = {NAN, NAN, NAN, NAN};
    double q_expectation[4] = {NAN, NAN, NAN, NAN};
    int32_t n_basis[4] = {0, 0, 0, 0};
    for (int32_t level = 0; level < 4; ++level) {
        const aim_h4_fedvr_options options = {
            degree[level], refinement[level], half_width[level], 2e-5, 2e-5, 64, 16
        };
        aim_h4_fedvr_space *space = NULL;
        const int32_t rc = aim_h4_fedvr_build_td_a1(ctx, &options, 4, charge, centre, &space);
        CHECK(rc == AIM_OK, "compact Td h/p/domain level %d build (%d): %s",
              (int)level, (int)rc, aim_last_error_detail());
        if (rc != AIM_OK) return;
        CHECK(space->report.n_td_operations == 24 && space->report.td_projector_residual == 0.0 &&
                  space->report.td_mesh_residual <= 1e-12,
              "compact Td level %d certifies the full group and symmetry-closed mesh", (int)level);
        energy[level] = check_ground_ritz(space, scale_a, "compact physical Td H4^3+",
                                          &derivative[level], &q_expectation[level]);
        n_basis[level] = space->n_basis;
        const double nuclear_repulsion = 6.0 / scale_a;
        const double total = energy[level] + nuclear_repulsion;
        const double total_derivative = derivative[level] - 6.0 / (scale_a * scale_a);
        const double e_plus = ground_energy_at_scale(space, scale_a + step, "compact physical Td H4^3+ plus step");
        const double e_minus = ground_energy_at_scale(space, scale_a - step, "compact physical Td H4^3+ minus step");
        const double total_plus = e_plus + 6.0 / (scale_a + step);
        const double total_minus = e_minus + 6.0 / (scale_a - step);
        const double finite_difference = (total_plus - total_minus) / (2.0 * step);
        CHECK(isfinite(total) && fabs((total - energy[level]) - 3.0) <= 1e-14,
              "compact level %d includes Vnn=6/a=3 in physical total energy", (int)level);
        CHECK(isfinite(total_derivative) && isfinite(finite_difference) &&
                  fabs(total_derivative - finite_difference) <= 5e-5 * fmax(1.0, fabs(total_derivative)),
              "compact level %d Hellmann-Feynman dE_total/da matches centered scale difference "
              "(%.9g vs %.9g Ha/bohr)",
              (int)level, total_derivative, finite_difference);
        CHECK(isfinite(q_expectation[level]) && q_expectation[level] >= -1e-10,
              "compact level %d has a finite nonnegative direct dilation Gram expectation", (int)level);
        if (level == 1) {
            CHECK(n_basis[level] > n_basis[0] && energy[level] <= energy[0] + 5e-5,
                  "compact cusp h refinement lowers or preserves the nested Ritz value");
        } else if (level == 2) {
            CHECK(n_basis[level] > n_basis[1] && energy[level] <= energy[1] + 5e-5,
                  "compact p refinement lowers or preserves the nested Ritz value");
        } else if (level == 3) {
            CHECK(fabs(energy[level] - energy[1]) < 0.2,
                  "compact Dirichlet-domain expansion gives a bounded physical energy change "
                  "(L=2 %.9g -> L=3 %.9g Ha)", energy[1], energy[level]);
        }
        printf("compact Td Ritz level %d: a=%.1f L=%.1f p=%d cusp_refinement=%d elements/axis=%d A1=%d "
               "E_elec=%.12g E_nn=%.12g E_total=%.12g dE_elec/da=%.9g dE_total/da=%.9g fd=%.9g Q=%.9g "
               "V_error_est=%.3g evals=%lld\n",
               (int)level, scale_a, half_width[level], (int)degree[level], (int)refinement[level],
               (int)space->report.n_elements_per_axis, (int)space->n_basis,
               energy[level], nuclear_repulsion, total, derivative[level], total_derivative, finite_difference,
               q_expectation[level], space->report.potential_error_estimate,
               (long long)space->report.potential_n_evals);
        aim_h4_fedvr_space_destroy(space);
    }
}

static void check_tetrahedral_projection(aim_ctx *ctx, int include_packet)
{
    const double compact_scale_a = 2.0;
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
    aim_h4_fedvr_space *direct_cells = NULL;
    const int32_t direct_rc = aim_h4_fedvr_build_td_a1_direct_cells(
        ctx, &options, 4, charge, centre, &direct_cells);
    CHECK(direct_rc == AIM_OK, "independent direct-cell tetrahedral Coulomb assembly (%d): %s",
          (int)direct_rc, aim_last_error_detail());
    if (direct_rc == AIM_OK) {
        double matrix_scale = 1.0, matrix_defect = 0.0;
        if (space->n_basis == direct_cells->n_basis) {
            for (size_t i = 0; i < (size_t)space->n_basis * (size_t)space->n_basis; ++i) {
                matrix_scale = fmax(matrix_scale, fmax(fabs(space->V_y[i]), fabs(direct_cells->V_y[i])));
                matrix_defect = fmax(matrix_defect, fabs(space->V_y[i] - direct_cells->V_y[i]));
            }
        } else {
            matrix_defect = INFINITY;
        }
        const double allowed = 4.0 * (space->report.potential_error_estimate +
                                      direct_cells->report.potential_error_estimate) +
                               1e-10 * matrix_scale;
        CHECK(space->n_basis == direct_cells->n_basis &&
                  isfinite(matrix_defect) && matrix_defect <= allowed,
              "Td cell-orbit V matrix matches independent full-cell quadrature within embedded estimates "
              "(defect %.3g, allowed %.3g)", matrix_defect, allowed);
        CHECK(space->report.potential_n_evals < direct_cells->report.potential_n_evals,
              "Td cell-orbit reuse performs fewer actual quadrature evaluations (%lld < %lld)",
              (long long)space->report.potential_n_evals,
              (long long)direct_cells->report.potential_n_evals);
        printf("H4 Td cell-orbit parity: V_max_defect=%.3g allowed=%.3g evaluations=%lld direct=%lld "
               "embedded_error=%.3g direct=%.3g\n",
               matrix_defect, allowed,
               (long long)space->report.potential_n_evals,
               (long long)direct_cells->report.potential_n_evals,
               space->report.potential_error_estimate,
               direct_cells->report.potential_error_estimate);
        aim_h4_fedvr_space_destroy(direct_cells);
    }
    double electronic_derivative = NAN;
    double dilation_gram = NAN;
    const double electronic = check_ground_ritz(space, compact_scale_a, "compact Td H4^3+",
                                                &electronic_derivative, &dilation_gram);
    const double nuclear_repulsion = 6.0 / compact_scale_a;
    const double total = electronic + nuclear_repulsion;
    const double total_derivative = electronic_derivative - 6.0 / (compact_scale_a * compact_scale_a);
    /* Independent ChronusQ/PySCF STO-3G values at physical edge a=2 bohr; these are a finite-basis variational bound,
     * not the continuum target for this spectral finite space. */
    const double sto3g_electronic_reference = -2.21151333476256;
    const double sto3g_total_reference = 0.78848666523744;
    CHECK(isfinite(electronic) && electronic < -1.0,
          "compact Td one-electron Ritz state has a bound electronic energy (%.9g)", electronic);
    CHECK(isfinite(total) && fabs((total - electronic) - 3.0) <= 1e-14,
          "compact a=2 physical total adds Vnn=6/a=3 to the electronic Ritz value");
    CHECK(fabs(sto3g_electronic_reference + nuclear_repulsion - sto3g_total_reference) <= 1e-13,
          "independent ChronusQ/PySCF STO-3G reference uses the same a=2 nuclear repulsion");
    printf("H4 Galerkin Td A1 control: operations=%d raw=%d A1=%d L=%.3f Dirichlet, D-skew=%.3g Q-sym=%.3g\n",
           (int)space->report.n_td_operations, (int)space->n_raw_basis, (int)space->n_basis,
           space->report.half_width_y, space->report.dilation_antisymmetry_defect,
           space->report.q_symmetry_defect);
    printf("H4 compact a=%.1f bohr (y vertices ±1/(2√2)): E_elec=%.12g E_nn=%.12g E_total=%.12g Ha "
           "dE_elec/da=%.9g dE_total/da=%.9g Q=%.9g; independent STO-3G variational upper bound "
           "E_elec=%.12g E_total=%.12g Ha\n",
           compact_scale_a, electronic, nuclear_repulsion, total, electronic_derivative,
           total_derivative, dilation_gram,
           sto3g_electronic_reference, sto3g_total_reference);
    if (include_packet) check_physical_scaled_packet(space);
    aim_h4_fedvr_space_destroy(space);
    double broken[12];
    memcpy(broken, centre, sizeof(broken));
    broken[0] += 1e-3;
    space = NULL;
    const int32_t broken_rc = aim_h4_fedvr_build_td_a1(ctx, &options, 4, charge, broken, &space);
    CHECK(broken_rc == AIM_ERR_UNSUPPORTED && space == NULL,
          "a perturbed tetrahedron is refused instead of receiving an A1 label");
}

int main(int argc, char **argv)
{
    const int ladder = argc == 2 && strcmp(argv[1], "ladder") == 0;
    const int physical = argc == 2 && strcmp(argv[1], "physical") == 0;
    const int packet = argc == 2 && strcmp(argv[1], "packet") == 0;
    if (argc > 2 || (argc == 2 && !ladder && !physical && !packet)) {
        fprintf(stderr, "usage: %s [ladder|physical|packet]\n", argv[0]);
        return 2;
    }
    if (aim_test_experimental_skipped("H4 adaptive Td spectral Galerkin channel; set AIM_RUN_EXPERIMENTAL=1 to run"))
        return aim_test_status(0);
    if (ladder || physical || packet) {
        const char *run_ladder = getenv("AIM_RUN_H4_LADDER");
        const char *run_physical = getenv("AIM_RUN_H4_PHYSICAL_LADDER");
        const char *run_packet = getenv("AIM_RUN_H4_PACKET");
        const char *gate = physical ? run_physical : (packet ? run_packet : run_ladder);
        if (!gate || strcmp(gate, "1") != 0) {
            const char *message = "hydrogenic h/p Ritz ladder requires AIM_RUN_H4_LADDER=1";
            if (physical) message = "compact H4 physical scale ladder requires AIM_RUN_H4_PHYSICAL_LADDER=1";
            else if (packet) message = "adaptive H4 physical packet requires AIM_RUN_H4_PACKET=1";
            aim_test_skip(message);
            return aim_test_status(0);
        }
    }
    if (!aim_test_serial_openblas()) return 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) {
        fprintf(stderr, "FAIL: cannot create quadrature context\n");
        return 1;
    }
    if (ladder) check_hydrogenic_ritz_ladder(ctx);
    else if (physical) check_compact_h4_physical_ladder(ctx);
    else if (packet) check_tetrahedral_projection(ctx, 1);
    else {
        check_single_coulomb(ctx);
        check_tetrahedral_projection(ctx, 0);
    }
    aim_ctx_destroy(ctx);
    return aim_test_status(failed ? 1 : 0);
}
