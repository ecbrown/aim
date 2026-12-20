/* test_scalar_tail_enclosure.c -- Analytic controls for private scalar exterior bounds.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int close_enough(const char *what, double got, double expected, double atol, double rtol)
{
    const double error = fabs(got - expected);
    const double allowed = atol + rtol * fabs(expected);
    if (error <= allowed) return 1;
    fprintf(stderr, "%s: got %.16g, expected %.16g (error %.3e, allowed %.3e)\n",
            what, got, expected, error, allowed);
    return 0;
}

static void init_wfn(aim_wfn *wfn, int32_t n_atoms, double *charges, double *xyz, uint8_t *roles)
{
    memset(wfn, 0, sizeof(*wfn));
    wfn->n_atoms = n_atoms;
    wfn->atomic_Z = charges;
    wfn->atom_xyz = xyz;
    wfn->center_role = roles;
}

static int check_point_pair_cap(void)
{
    const double q1 = 1.3, q2 = -0.7, separation = 3.2, radius = 8.0;
    double charges[2] = {q1, q2};
    double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, separation};
    uint8_t roles[2] = {AIM_CENTER_NUCLEUS, AIM_CENTER_NUCLEUS};
    const double origin[3] = {0.0, 0.0, 0.0};
    aim_wfn wfn;
    init_wfn(&wfn, 2, charges, xyz, roles);

    aim_scalar_tail_enclosure enclosure;
    memset(&enclosure, 0, sizeof(enclosure));
    const int32_t rc = aim_scalar_tail_enclose(&wfn, origin, radius, &enclosure);
    if (rc != AIM_OK) {
        fprintf(stderr, "point-source scalar enclosure returned %d\n", (int)rc);
        return 0;
    }
    /* On a sphere enclosing both point charges, the exact cross-field cap is q1*q2/R. */
    const double exact_cap = q1 * q2 / radius;
    if (!close_enough("point-pair monopole cap", enclosure.full_sphere_cap_leading, exact_cap, 3e-15, 2e-14) ||
        fabs(exact_cap - enclosure.full_sphere_cap_leading) > enclosure.full_sphere_cap_remainder_bound + 1e-14 ||
        fabs(exact_cap) > enclosure.cap_abs_bound ||
        !close_enough("point-pair source monopole", enclosure.monopole, 2.0 * q1 * q2, 2e-14, 2e-14) ||
        fabs(exact_cap) > enclosure.outer_field_volume_abs_bound || enclosure.outer_source_abs_bound != 0.0 ||
        !isfinite(enclosure.outer_green_flux_abs_bound) || enclosure.outer_green_flux_abs_bound < 0.0) {
        fprintf(stderr, "point-pair finite-sphere enclosure failed\n");
        return 0;
    }

    const double midpoint[3] = {0.0, 0.0, 0.5 * separation};
    if (aim_scalar_tail_enclose(&wfn, midpoint, radius, &enclosure) != AIM_OK ||
        fabs(enclosure.dipole[0]) > enclosure.dipole_error_bound[0] + 1e-13 ||
        fabs(enclosure.dipole[1]) > enclosure.dipole_error_bound[1] + 1e-13 ||
        fabs(enclosure.dipole[2]) > enclosure.dipole_error_bound[2] + 1e-13) {
        fprintf(stderr, "point-pair translated-origin dipole enclosure failed\n");
        return 0;
    }
    return 1;
}

static int check_gaussian_point_cap(void)
{
    const double z = 1.3, electrons = 1.0, radius = 2.7;
    double alpha = 0.8;
    double charges[1] = {z};
    double xyz[3] = {0.0, 0.0, 0.0};
    uint8_t roles[1] = {AIM_CENTER_NUCLEUS};
    double lambda[1] = {-1.0};
    aim_hermite_ctr center;
    memset(&center, 0, sizeof(center));
    center.p = alpha;
    center.n_tuv = 1;
    double h = electrons * pow(alpha / AIM_PI, 1.5);
    double coefficients[2] = {h, h};
    aim_wfn wfn;
    init_wfn(&wfn, 1, charges, xyz, roles);
    wfn.n_xc_modes = 1;
    wfn.xc_lambdas = lambda;
    wfn.n_hcenters = 1;
    wfn.hcenters = &center;
    wfn.herm_coeffs = coefficients;

    const double origin[3] = {0.0, 0.0, 0.0};
    aim_scalar_tail_enclosure enclosure;
    const int32_t rc = aim_scalar_tail_enclose(&wfn, origin, radius, &enclosure);
    if (rc != AIM_OK) {
        fprintf(stderr, "Gaussian scalar enclosure returned %d\n", (int)rc);
        return 0;
    }
    const double root_alpha = sqrt(alpha);
    const double gaussian_tail = sqrt(alpha / AIM_PI) * exp(-alpha * radius * radius);
    const double exact_cap = -z * electrons * (erf(root_alpha * radius) / radius - gaussian_tail);
    const double exact_source_tail = -z * electrons * gaussian_tail;
    const double exact_outer_volume = -z * electrons * erf(root_alpha * radius) / radius;
    const double exact_cap_leading = -z * electrons / radius;
    if (!close_enough("Gaussian-point cap monopole", enclosure.full_sphere_cap_leading,
                      exact_cap_leading, 3e-14, 3e-13) ||
        fabs(exact_cap - enclosure.full_sphere_cap_leading) > enclosure.full_sphere_cap_remainder_bound + 2e-13 ||
        fabs(exact_cap) > enclosure.cap_abs_bound ||
        fabs(exact_outer_volume) > enclosure.outer_field_volume_abs_bound + 1e-13 ||
        fabs(exact_source_tail) > enclosure.outer_source_abs_bound + 1e-13 ||
        !close_enough("Gaussian-point finite-ball Green identity", exact_outer_volume,
                      exact_source_tail + exact_cap, 3e-13, 3e-13)) {
        fprintf(stderr, "Gaussian-point finite-ball enclosure failed: K=%.6e +/- %.6e, V=%.6e bound %.6e, "
                        "Q=%.6e bound %.6e\n",
                exact_cap, enclosure.full_sphere_cap_remainder_bound, exact_outer_volume,
                enclosure.outer_field_volume_abs_bound, exact_source_tail, enclosure.outer_source_abs_bound);
        return 0;
    }

    /* A diffuse normalized Gaussian has appreciable source outside this sphere. The absolute mass-tail bound must
     * include that source even though its center is inside. */
    alpha = 0.2;
    center.p = alpha;
    h = electrons * pow(alpha / AIM_PI, 1.5);
    coefficients[0] = h;
    coefficients[1] = h;
    if (aim_scalar_tail_enclose(&wfn, origin, radius, &enclosure) != AIM_OK) {
        fprintf(stderr, "diffuse Gaussian scalar enclosure was refused\n");
        return 0;
    }
    const double diffuse_tail = sqrt(alpha / AIM_PI) * exp(-alpha * radius * radius);
    const double diffuse_cap = -z * electrons * (erf(sqrt(alpha) * radius) / radius - diffuse_tail);
    const double diffuse_q = -z * electrons * diffuse_tail;
    const double diffuse_v = -z * electrons * erf(sqrt(alpha) * radius) / radius;
    if (fabs(diffuse_cap - enclosure.full_sphere_cap_leading) >
            enclosure.full_sphere_cap_remainder_bound + 2e-13 ||
        fabs(diffuse_cap) > enclosure.cap_abs_bound ||
        fabs(diffuse_v) > enclosure.outer_field_volume_abs_bound + 1e-13 ||
        fabs(diffuse_q) > enclosure.outer_source_abs_bound + 1e-13 ||
        !close_enough("diffuse Gaussian-point finite-ball Green identity", diffuse_v, diffuse_q + diffuse_cap,
                      4e-13, 4e-13)) {
        fprintf(stderr, "diffuse Gaussian-point exterior enclosure failed\n");
        return 0;
    }

    double finite_nuclear_exponent = 0.25;
    wfn.nuclear_zeta = &finite_nuclear_exponent;
    aim_scalar_tail_enclosure sentinel;
    memset(&sentinel, 0x5a, sizeof(sentinel));
    aim_scalar_tail_enclosure unchanged = sentinel;
    if (aim_scalar_tail_enclose(&wfn, origin, radius, &sentinel) != AIM_ERR_UNSUPPORTED ||
        memcmp(&sentinel, &unchanged, sizeof(sentinel)) != 0) {
        fprintf(stderr, "finite Gaussian nuclear model was not refused without changing output\n");
        return 0;
    }
    return 1;
}

static int check_offcenter_hermite_dipole(void)
{
    const double alpha = 0.8, radius = 7.0, charge = 1.3, amplitude = 0.4;
    double charges[1] = {charge};
    double xyz[3] = {0.3, 0.2, -0.1};
    uint8_t roles[1] = {AIM_CENTER_NUCLEUS};
    aim_hermite_ctr center;
    memset(&center, 0, sizeof(center));
    center.P[0] = 0.9;
    center.P[1] = -0.4;
    center.P[2] = 0.6;
    center.p = alpha;
    center.L_max = 1;
    center.n_tuv = 4;
    double coefficients[4] = {0.0};
    coefficients[aim_tuv_idx(1, 0, 0)] = amplitude * pow(alpha / AIM_PI, 1.5);
    aim_wfn wfn;
    init_wfn(&wfn, 1, charges, xyz, roles);
    wfn.n_hcenters = 1;
    wfn.hcenters = &center;
    wfn.herm_coeffs = coefficients;

    /* The derivative electron-charge mode has zero net charge and dipole -amplitude e_x.
     * The point self term is subtracted, leaving contracted P = -Z amplitude e_x at any origin. */
    const double origins[2][3] = {{0.0, 0.0, 0.0}, {-0.2, 0.7, 0.3}};
    for (int i = 0; i < 2; ++i) {
        aim_scalar_tail_enclosure enclosure;
        const int32_t rc = aim_scalar_tail_enclose(&wfn, origins[i], radius, &enclosure);
        if (rc != AIM_OK || !close_enough("derivative source contracted monopole", enclosure.monopole, 0.0, 2e-14, 0.0) ||
            !close_enough("derivative source contracted dipole x", enclosure.dipole[0], -charge * amplitude, 2e-14, 2e-13) ||
            !close_enough("derivative source contracted dipole y", enclosure.dipole[1], 0.0, 2e-14, 0.0) ||
            !close_enough("derivative source contracted dipole z", enclosure.dipole[2], 0.0, 2e-14, 0.0)) {
            fprintf(stderr, "off-center Hermite derivative enclosure returned %d\n", (int)rc);
            return 0;
        }
    }
    return 1;
}

int main(void)
{
    if (!check_point_pair_cap() || !check_gaussian_point_cap() || !check_offcenter_hermite_dipole()) return EXIT_FAILURE;
    printf("Scalar tail enclosure controls: point and Gaussian cap ledgers and translated Hermite dipole pass\n");
    return EXIT_SUCCESS;
}
