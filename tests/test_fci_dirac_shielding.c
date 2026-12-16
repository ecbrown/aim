/* Point-nucleus Dirac 1s mixed uniform-field / nuclear-moment response in atomic units.
 *
 * The uniform Zeeman and point-dipole perturbations in each radial channel
 * are b_k (c r/2) sigma_x and b_k/(c r^2) sigma_x, respectively. The two
 * angular coefficients squared are 4/9 (kappa=-1) and 2/9 (kappa=2).
 * For each channel solve the stationary inhomogeneous Dirac equation for
 * an individual Kramers partner. Time reversal gives the same quadratic
 * response for its partner. The closed-form reference comes from Stefańska
 * and Szmytkowski, https://arxiv.org/abs/1102.3853, Eq. (3.39).
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
enum { QUADRATURE_ORDER = 144, MAX_TERMS = 32 };
static double x[QUADRATURE_ORDER], w[QUADRATURE_ORDER], jac[QUADRATURE_ORDER * QUADRATURE_ORDER],
    vec[QUADRATURE_ORDER * QUADRATURE_ORDER];
/* Generalized Laguerre quadrature for x^(2 gamma - 2) exp(-x). Including
 * x^2 in w gives the normalized radial probability of the upper component. */
static int quadrature(double gamma, double lower_ratio)
{
    double a = 2 * gamma - 2;
    for (int i = 0; i < QUADRATURE_ORDER; i++) {
        jac[i * QUADRATURE_ORDER + i] = 2 * i + a + 1;
        if (i + 1 < QUADRATURE_ORDER)
            jac[(i + 1) * QUADRATURE_ORDER + i] = jac[i * QUADRATURE_ORDER + i + 1] = sqrt((i + 1) * (i + 1 + a));
    }
    int rc = aim_dsyev(QUADRATURE_ORDER, jac, x, vec);
    if (rc != AIM_OK) return rc;
    for (int i = 0; i < QUADRATURE_ORDER; i++)
        w[i] = vec[i] * vec[i] * x[i] * x[i] / ((2 * gamma) * (2 * gamma - 1) * (1 + lower_ratio * lower_ratio));
    return rc;
}
static void polynomials(int n, long double x0, long double a, long double *f, long double *fx)
{
    f[0] = 1;
    fx[0] = 0;
    if (n > 1) {
        f[1] = 1 + a - x0;
        fx[1] = -1;
    }
    for (int i = 2; i < n; i++) {
        f[i] = ((2 * i - 1 + a - x0) * f[i - 1] - (i - 1 + a) * f[i - 2]) / i;
        fx[i] = ((2 * i - 1 + a - x0) * fx[i - 1] - f[i - 1] - (i - 1 + a) * fx[i - 2]) / i;
    }
}
/* Write the upper radial response as the exact ground P times a Laguerre
 * expansion. Elimination gives delta Q = [c(d/dr+k/r)delta P - source_Q]/D,
 * where D = 2c^2+E-V. The dipole integral includes both components. */
static long double channel(int n, int k, long double Z, long double c, long double g, long double q)
{
    const long double E = -Z * Z / (1 + g), slope = k == -1 ? c * q * (2 * g + 1) / (2 * Z * (1 + q * q)) : 0;
    long double mat[MAX_TERMS][MAX_TERMS] = {{0}}, rhs[MAX_TERMS] = {0}, u[MAX_TERMS] = {0};
    int first = k == -1 ? 1 : 0;
    for (int p = 0; p < QUADRATURE_ORDER; p++) {
        long double r = x[p] / (2 * Z), V = -Z / r, D = 2 * c * c + E - V;
        long double f[MAX_TERMS], fx[MAX_TERMS], d[MAX_TERMS], sP = -c * r * q / 2 + slope,
                                                               sQ = -c * r / 2 + slope * q;
        polynomials(n, x[p], 2 * g, f, fx);
        for (int i = first; i < n; i++)
            d[i] = 2 * Z * fx[i] + ((g + k) / r - Z) * f[i];
        for (int i = first; i < n; i++) {
            rhs[i] += w[p] * (f[i] * sP + c * d[i] * sQ / D);
            for (int j = first; j <= i; j++)
                mat[i][j] += w[p] * ((V - E) * f[i] * f[j] + c * c * d[i] * d[j] / D);
        }
    }
    /* Cholesky of the positive Schur form. For k=-1, f0 spans the
     * unperturbed upper component and its coefficient is fixed below. */
    for (int i = first; i < n; i++) {
        for (int j = first; j <= i; j++) {
            long double s = mat[i][j];
            for (int m = first; m < j; m++)
                s -= mat[i][m] * mat[j][m];
            if (i == j && !(s > 0))
                return NAN;
            mat[i][j] = i == j ? sqrtl(s) : s / mat[j][j];
        }
        long double s = rhs[i];
        for (int j = first; j < i; j++)
            s -= mat[i][j] * u[j];
        u[i] = s / mat[i][i];
    }
    for (int i = n - 1; i >= first; i--) {
        long double s = u[i];
        for (int j = i + 1; j < n; j++)
            s -= mat[j][i] * u[j];
        u[i] = s / mat[i][i];
    }
    long double overlap = 0, mixed = 0, inverse2 = 0;
    for (int p = 0; p < QUADRATURE_ORDER; p++) {
        long double r = x[p] / (2 * Z), D = 2 * c * c + E + Z / r;
        long double f[MAX_TERMS], df[MAX_TERMS], dp = 0, d = 0;
        polynomials(n, x[p], 2 * g, f, df);
        for (int i = first; i < n; i++) {
            dp += u[i] * f[i];
            d += u[i] * (2 * Z * df[i] + ((g + k) / r - Z) * f[i]);
        }
        long double dq = (c * d + c * r / 2 - slope * q) / D;
        overlap += w[p] * (dp + q * dq);
        mixed += w[p] * (q * dp + dq) / (r * r);
        inverse2 += w[p] / (r * r);
    }
    if (k == -1)
        mixed -= 2 * q * overlap * inverse2;
    return (k == -1 ? 4 : 2) * 2 * mixed / (9 * c);
}

static double exact_shielding(double charge, double c)
{
    double gamma = sqrt(1.0 - charge * charge / (c * c));
    return -1e6 * 2.0 * charge / (27.0 * c * c) *
           (4.0 * gamma * gamma * gamma + 6.0 * gamma * gamma - 7.0 * gamma - 12.0) /
           (gamma * (gamma + 1.0) * (2.0 * gamma - 1.0));
}

int main(void)
{
    const double c = 137.035999084;
    const double charge[] = {1.0, 2.0, 10.0};
    const double tolerance_ppm[] = {5e-7, 4e-6, 3e-4};
    for (size_t j = 0; j < sizeof(charge) / sizeof(*charge); ++j) {
        double z = charge[j], gamma = sqrt(1 - z * z / (c * c)), q = -z / (c * (1 + gamma));
        if (quadrature(gamma, q) != AIM_OK)
            return EXIT_FAILURE;
        long double previous = HUGE_VALL;
        for (int terms = 4; terms <= MAX_TERMS; terms *= 2) {
            long double shielding =
                1e6L * (channel(terms, -1, z, c, gamma, q) + channel(terms, 2, z, c, gamma, q));
            long double error = fabsl(shielding - exact_shielding(z, c));
            if (!(error < previous) || (terms == MAX_TERMS && !(error < tolerance_ppm[j]))) {
                fprintf(stderr, "Z=%.0f terms=%d stationary shielding %.12Lf ppm, absolute error %.4Le ppm\n", z,
                        terms, shielding, error);
                return EXIT_FAILURE;
            }
            previous = error;
        }
    }
    /* These small two-center ETO spaces use an empty auxiliary focus at
     * 0.5 bohr. The finite-field current resolves the finite-c correction in H.
     * The NR sentinel uses the physical fine-structure constant for ppm. */
    const double model_c[] = {1e9, c, 32.0};
    const double public_tolerance_ppm[] = {8e-4, 8e-4, .07};
    for (size_t i = 0; i < sizeof(model_c) / sizeof(*model_c); i++) {
        aim_eto_dm_config cfg;
        aim_eto_dm_config_default(&cfg);
        cfg.Z_A = 1.0;
        cfg.Z_B = 0.0;
        cfg.R_bohr = .5;
        cfg.n_xi = 4;
        cfg.n_eta = 4;
        cfg.m_max = 1;
        cfg.clamped_bo = 1;
        cfg.finite_nucleus = 0;
        cfg.c_au = model_c[i];
        aim_eto_dm_result result;
        int rc = aim_run_eto_dirac_maxwell(NULL, &cfg, &result);
        double reference = i == 0 ? 1e6 / (3 * c * c) : exact_shielding(1.0, model_c[i]);
        if (rc != AIM_OK || !(fabs(result.sigma_iso_A_ppm - reference) < public_tolerance_ppm[i])) {
            fprintf(stderr, "H model c %.12g returned %d, shielding %.10g ppm, expected %.10g ppm\n", cfg.c_au, rc,
                    rc == AIM_OK ? result.sigma_iso_A_ppm : NAN, reference);
            return EXIT_FAILURE;
        }
    }
    return EXIT_SUCCESS;
}
