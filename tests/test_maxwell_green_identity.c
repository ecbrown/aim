/* test_maxwell_green_identity.c -- Analytic controls for the scalar punctured-Maxwell Green flux.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int close_enough(const char *what, double got, double want, double atol, double rtol)
{
    const double error = fabs(got - want);
    const double limit = atol + rtol * fabs(want);
    if (error <= limit) return 1;
    fprintf(stderr, "%s: got %.16g, expected %.16g (error %.3e, limit %.3e)\n",
            what, got, want, error, limit);
    return 0;
}

static void init_point_sources(
    aim_wfn *wfn,
    int32_t n_atoms,
    double *charges,
    double *xyz,
    uint8_t *roles)
{
    memset(wfn, 0, sizeof(*wfn));
    wfn->n_atoms = n_atoms;
    wfn->atomic_Z = charges;
    wfn->atom_xyz = xyz;
    wfn->center_role = roles;
}

static int check_gaussian_one_basin(void)
{
    const double Z = 1.3;
    const double alpha = 0.8;
    const double electron_count = 1.0;
    double charge[1] = {Z};
    double xyz[3] = {0.0, 0.0, 0.0};
    uint8_t role[1] = {AIM_CENTER_NUCLEUS};
    double lambda[1] = {-1.0};
    aim_hermite_ctr hcenter;
    memset(&hcenter, 0, sizeof(hcenter));
    hcenter.p = alpha;
    hcenter.n_tuv = 1;
    const double gaussian_density = electron_count * pow(alpha / AIM_PI, 1.5);
    double hermite_coeff[2] = {gaussian_density, gaussian_density};

    aim_wfn wfn;
    init_point_sources(&wfn, 1, charge, xyz, role);
    wfn.n_xc_modes = 1;
    wfn.xc_lambdas = lambda;
    wfn.n_hcenters = 1;
    wfn.hcenters = &hcenter;
    wfn.herm_coeffs = hermite_coeff;

    const double radius = 2.7;
    const double pt[3] = {0.0, 0.0, radius};
    double mode_scratch[8] = {0.0};
    double flux[3] = {0.0, 0.0, 0.0};
    int32_t rc = aim_eval_maxwell_green_flux_point(&wfn, pt, mode_scratch, flux);
    if (rc != AIM_OK) {
        fprintf(stderr, "Gaussian one-basin point evaluation failed (%d)\n", (int)rc);
        return 0;
    }

    const double root_alpha = sqrt(alpha);
    const double erf_value = erf(root_alpha * radius);
    const double positive_phi = electron_count * erf_value / radius;
    const double enclosed = electron_count * (erf_value - 2.0 * root_alpha * radius *
                                                 exp(-alpha * radius * radius) / AIM_SQRT_PI);
    const double positive_E = enclosed / (radius * radius);
    const double phi_n = Z / radius;
    const double E_n = Z / (radius * radius);
    const double expected_radial_flux = phi_n * (-positive_E) + (-positive_phi) * E_n;
    if (!close_enough("one-basin radial Green flux", flux[2], expected_radial_flux, 2e-14, 3e-13) ||
        !close_enough("one-basin transverse Green flux x", flux[0], 0.0, 2e-14, 0.0) ||
        !close_enough("one-basin transverse Green flux y", flux[1], 0.0, 2e-14, 0.0)) return 0;
    const double radial_flux_at_radius = flux[2];

    double checked_u = -91.0, legacy_u = NAN;
    aim_eval_maxwell_point(&wfn, pt, -1, mode_scratch, NULL, NULL, NULL, NULL, &legacy_u);
    if (aim_eval_maxwell_bie_energy_point(&wfn, pt, 0, mode_scratch, &checked_u) != AIM_OK ||
        !close_enough("checked field energy agrees with point evaluator", checked_u, legacy_u, 2e-14, 2e-13)) return 0;

    const double near_radius = 1e-6;
    const double near_pt[3] = {0.0, 0.0, near_radius};
    const double x = root_alpha * near_radius;
    double enclosed_series = 0.0, term_power = 1.0;
    for (int k = 0; k < 8; ++k) {
        enclosed_series += (k & 1 ? -1.0 : 1.0) * term_power / (double)(2 * k + 3);
        term_power *= x * x / (double)(k + 1);
    }
    const double enclosed_near = (4.0 / AIM_SQRT_PI) * x * x * x * enclosed_series;
    const double electron_field = -electron_count * enclosed_near / (near_radius * near_radius);
    const double nuclear_field = Z / (near_radius * near_radius);
    const double near_expected = (2.0 * nuclear_field * electron_field + electron_field * electron_field) /
                                 AIM_MAXWELL_ENERGY_DIV;
    checked_u = NAN;
    if (aim_eval_maxwell_bie_energy_point(&wfn, near_pt, 0, mode_scratch, &checked_u) != AIM_OK ||
        !close_enough("stable near-nucleus field energy", checked_u, near_expected, 1e-8, 2e-10)) return 0;

    /* Reciprocity for a point nucleus and a normalized spherical Gaussian density gives A = B exactly. */
    const double signed_vne = -2.0 * Z * electron_count * root_alpha / AIM_SQRT_PI;
    const double correction = aim_bie_signed_ownership_delta(signed_vne, signed_vne);
    if (!close_enough("one-basin signed ownership correction", correction, 0.0, 1e-15, 0.0)) return 0;

    /* The inner normal of a punctured domain is inward. Its limiting cross endpoint is -A/2 and is counted in the
     * source term, not added again to the geometric IAS/cap flux. */
    const double puncture_radius = 1e-4;
    const double puncture_pt[3] = {0.0, 0.0, puncture_radius};
    if (aim_eval_maxwell_green_flux_point(&wfn, puncture_pt, mode_scratch, flux) != AIM_OK) return 0;
    const double puncture_endpoint = -0.5 * puncture_radius * puncture_radius * flux[2];
    if (!close_enough("one-basin analytic point-puncture endpoint", puncture_endpoint,
                      -0.5 * signed_vne, 5e-8, 5e-8)) return 0;

    /* The exact cross-flux surface integral is -4 pi Z N [2 erf(sqrt(alpha) R)/R
     * - 2 sqrt(alpha/pi) exp(-alpha R^2)], which tends to zero at infinity. */
    const double surface_flux = 4.0 * AIM_PI * radius * radius * radial_flux_at_radius;
    const double expected_surface_flux = -4.0 * AIM_PI * Z * electron_count *
        (2.0 * erf_value / radius - 2.0 * root_alpha * exp(-alpha * radius * radius) / AIM_SQRT_PI);
    if (!close_enough("one-basin analytic sphere flux", surface_flux, expected_surface_flux, 3e-13, 3e-13)) return 0;

    const double far_radius = 1e6;
    const double far_pt[3] = {0.0, 0.0, far_radius};
    if (aim_eval_maxwell_green_flux_point(&wfn, far_pt, mode_scratch, flux) != AIM_OK) return 0;
    const double far_surface_flux = 4.0 * AIM_PI * far_radius * far_radius * flux[2];
    const double far_expected = -4.0 * AIM_PI * Z * electron_count *
        (2.0 / far_radius - 2.0 * root_alpha * exp(-alpha * far_radius * far_radius) / AIM_SQRT_PI);
    if (!close_enough("one-basin far sphere flux", far_surface_flux, far_expected, 3e-14, 3e-12) ||
        fabs(far_surface_flux) > 4e-5) {
        fprintf(stderr, "one-basin far surface flux does not vanish: %.3e\n", far_surface_flux);
        return 0;
    }

    const double sentinel[3] = {7.0, -8.0, 9.0};
    const double bad_pt[3] = {NAN, 0.0, 0.0};
    memcpy(flux, sentinel, sizeof(sentinel));
    rc = aim_eval_maxwell_green_flux_point(&wfn, bad_pt, mode_scratch, flux);
    if (rc != AIM_ERR_ARG || memcmp(flux, sentinel, sizeof(sentinel)) != 0) {
        fprintf(stderr, "nonfinite point was not refused with flux output preserved (rc=%d)\n", (int)rc);
        return 0;
    }
    checked_u = -91.0;
    if (aim_eval_maxwell_bie_energy_point(&wfn, bad_pt, 0, mode_scratch, &checked_u) != AIM_ERR_ARG ||
        checked_u != -91.0) return 0;

    const double charge_center[3] = {0.0, 0.0, 0.0};
    checked_u = -91.0;
    if (aim_eval_maxwell_bie_energy_point(&wfn, charge_center, 0, mode_scratch, &checked_u) != AIM_ERR_RANGE ||
        checked_u != -91.0) return 0;
    memcpy(flux, sentinel, sizeof(sentinel));
    rc = aim_eval_maxwell_green_flux_point(&wfn, charge_center, mode_scratch, flux);
    if (rc != AIM_ERR_RANGE || memcmp(flux, sentinel, sizeof(sentinel)) != 0) {
        fprintf(stderr, "point-charge singularity was not refused with flux output preserved (rc=%d)\n", (int)rc);
        return 0;
    }

    hermite_coeff[0] = NAN;
    checked_u = -91.0;
    if (aim_eval_maxwell_bie_energy_point(&wfn, pt, 0, mode_scratch, &checked_u) != AIM_ERR_RANGE ||
        checked_u != -91.0) {
        hermite_coeff[0] = gaussian_density;
        return 0;
    }
    memcpy(flux, sentinel, sizeof(sentinel));
    rc = aim_eval_maxwell_green_flux_point(&wfn, pt, mode_scratch, flux);
    hermite_coeff[0] = gaussian_density;
    if (rc != AIM_ERR_RANGE || memcmp(flux, sentinel, sizeof(sentinel)) != 0) {
        fprintf(stderr, "nonfinite Hermite field was not refused with flux output preserved (rc=%d)\n", (int)rc);
        return 0;
    }
    return 1;
}

static void gauss_legendre_24(double nodes[24], double weights[24])
{
    const int n = 24;
    for (int i = 0; i < (n + 1) / 2; ++i) {
        double z = cos(AIM_PI * ((double)i + 0.75) / ((double)n + 0.5));
        double derivative = 0.0;
        for (int iter = 0; iter < 20; ++iter) {
            double p0 = 1.0, p1 = z;
            for (int k = 2; k <= n; ++k) {
                const double p = (((2.0 * (double)k - 1.0) * z * p1) - ((double)k - 1.0) * p0) / (double)k;
                p0 = p1;
                p1 = p;
            }
            derivative = (double)n * (z * p1 - p0) / (z * z - 1.0);
            const double next = z - p1 / derivative;
            if (fabs(next - z) < 2e-16) {
                z = next;
                break;
            }
            z = next;
        }
        const double weight = 2.0 / ((1.0 - z * z) * derivative * derivative);
        nodes[i] = -z;
        nodes[n - 1 - i] = z;
        weights[i] = weight;
        weights[n - 1 - i] = weight;
    }
}

static int check_two_source_surface_flux(uint8_t roles[2], double radius, double expected,
                                         const char *label)
{
    double charges[2] = {1.3, -0.7};
    const double separation = 3.2;
    double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, separation};
    aim_wfn wfn;
    init_point_sources(&wfn, 2, charges, xyz, roles);
    double nodes[24], weights[24];
    gauss_legendre_24(nodes, weights);
    double integral = 0.0;
    for (int i = 0; i < 24; ++i) {
        const double mu = nodes[i];
        const double transverse = sqrt(1.0 - mu * mu);
        const double pt[3] = {radius * transverse, 0.0, radius * mu};
        double mode_scratch[4] = {0.0};
        double flux[3] = {0.0, 0.0, 0.0};
        const int32_t rc = aim_eval_maxwell_green_flux_point(&wfn, pt, mode_scratch, flux);
        if (rc != AIM_OK) {
            fprintf(stderr, "two-source point evaluation failed (%d)\n", (int)rc);
            return 0;
        }
        integral += weights[i] * (flux[0] * transverse + flux[2] * mu);
    }
    integral *= 2.0 * AIM_PI * radius * radius;
    return close_enough(label, integral, expected, 5e-13, 3e-12);
}

typedef struct aim_test_two_source_tail {
    aim_wfn *wfn;
    double rim;
    double normal_sign;
} aim_test_two_source_tail;

static int32_t two_source_tail_integrand(double t, double *out, void *user)
{
    aim_test_two_source_tail *p = (aim_test_two_source_tail *)user;
    if (!p || !(t > 0.0) || !isfinite(t)) return AIM_ERR_RANGE;
    const double rho = p->rim / t;
    const double pt[3] = {rho, 0.0, 0.0};
    double scratch[8] = {0.0}, flux[3] = {0.0, 0.0, 0.0};
    const int32_t rc = aim_eval_maxwell_green_flux_point(p->wfn, pt, scratch, flux);
    if (rc != AIM_OK) return rc;
    out[0] = p->normal_sign * (p->rim * p->rim / (4.0 * t * t * t)) * flux[2];
    return isfinite(out[0]) ? AIM_OK : AIM_ERR_RANGE;
}

static int check_two_source_asymmetric_ias_tail(void)
{
    const double q1_vals[2] = {1.3, 1.3};
    const double q2_vals[2] = {0.7, -0.7};
    const double a = 0.8, b = 1.6, rim = 3.4;
    const aim_quad_1d_opts opts = {1e-12, 1e-12, 256, 24, 0, 0, NULL};
    for (int k = 0; k < 2; ++k) {
        double charges[2] = {q1_vals[k], q2_vals[k]};
        double xyz[6] = {0.0, 0.0, -a, 0.0, 0.0, b};
        uint8_t roles[2] = {AIM_CENTER_NUCLEUS, AIM_CENTER_NUCLEUS};
        aim_wfn wfn;
        init_point_sources(&wfn, 2, charges, xyz, roles);
        aim_test_two_source_tail p = {&wfn, rim, 1.0};
        double got = 0.0;
        aim_quad_1d_report report = {0};
        const int32_t rc = aim_quad_1d_vec(NULL, 0.0, 1.0, 1, two_source_tail_integrand, &p, &opts, &got, &report);
        const double da = sqrt(rim * rim + a * a), db = sqrt(rim * rim + b * b);
        const double want = charges[0] * charges[1] * (a - b) * rim * rim /
            (4.0 * da * db * (da * db + rim * rim + a * b));
        if (rc != AIM_OK || report.unconverged || !close_enough("asymmetric two-source IAS tail", got, want,
                                                                 2e-12, 2e-11)) {
            fprintf(stderr, "asymmetric two-source IAS tail quadrature failed (rc=%d, panels=%d, error=%.3e)\n",
                    (int)rc, (int)report.n_panels, report.err_est);
            return 0;
        }
        p.normal_sign = -1.0;
        double swapped_normal = 0.0;
        if (aim_quad_1d_vec(NULL, 0.0, 1.0, 1, two_source_tail_integrand, &p, &opts, &swapped_normal, NULL) != AIM_OK ||
            !close_enough("opposite two-source IAS normal", swapped_normal, -want, 2e-12, 2e-11)) return 0;

        roles[0] = AIM_CENTER_EXTERNAL_CHARGE;
        roles[1] = AIM_CENTER_EXTERNAL_CHARGE;
        double excluded = 0.0;
        if (aim_quad_1d_vec(NULL, 0.0, 1.0, 1, two_source_tail_integrand, &p, &opts, &excluded, NULL) != AIM_OK ||
            !close_enough("external mutual IAS tail exclusion", excluded, 0.0, 2e-13, 0.0)) return 0;
    }
    return 1;
}


int main(void)
{
    if (!check_gaussian_one_basin()) return EXIT_FAILURE;
    if (!check_two_source_asymmetric_ias_tail()) return EXIT_FAILURE;

    uint8_t nuclear_roles[2] = {AIM_CENTER_NUCLEUS, AIM_CENTER_NUCLEUS};
    const double pair_flux = 4.0 * AIM_PI * 1.3 * -0.7 / 3.2;
    if (!check_two_source_surface_flux(nuclear_roles, 0.8, pair_flux,
                                       "two-source interior sphere Green flux") ||
        /* A finite sphere enclosing both point sources has the exact flux 8*pi*q_A*q_B/R; it only vanishes as R grows. */
        !check_two_source_surface_flux(nuclear_roles, 8.0, 8.0 * AIM_PI * 1.3 * -0.7 / 8.0,
                                       "two-source finite enclosing sphere Green flux")) return EXIT_FAILURE;

    const double far_radius = 1e6;
    const double far_pair_flux = 8.0 * AIM_PI * 1.3 * -0.7 / far_radius;
    if (!check_two_source_surface_flux(nuclear_roles, far_radius, far_pair_flux,
                                       "two-source far sphere tail flux") || fabs(far_pair_flux) > 3e-5) {
        fprintf(stderr, "two-source far sphere tail bound not met: %.3e\n", far_pair_flux);
        return EXIT_FAILURE;
    }

    /* The host Hamiltonian omits point-charge mutual repulsion, so its cross-field flux is omitted too. */
    uint8_t external_roles[2] = {AIM_CENTER_EXTERNAL_CHARGE, AIM_CENTER_EXTERNAL_CHARGE};
    if (!check_two_source_surface_flux(external_roles, 0.8, 0.0,
                                       "external-charge mutual flux omission")) return EXIT_FAILURE;

    printf("Scalar Maxwell Green flux controls: Gaussian reciprocity and asymmetric two-source IAS tail pass\n");
    return EXIT_SUCCESS;
}
