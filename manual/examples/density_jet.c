/*
 * Copyright (C) 2026 Eric C. Brown
 */

#include "aim.h"

#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>

/* The n-th derivative of exp(-2 x^2) is
 * (-sqrt(2))^n H_n(sqrt(2) x) exp(-2 x^2), with H_n the Hermite polynomial. */
static double gaussian_derivative(int n, double x)
{
    const double y = sqrt(2.0) * x;
    double h_previous = 1.0, h = (n >= 1) ? 2.0 * y : 1.0;
    for (int k = 1; k < n; ++k) {
        const double next = 2.0 * y * h - 2.0 * (double)k * h_previous;
        h_previous = h;
        h = next;
    }
    return pow(-sqrt(2.0), (double)n) * h * exp(-2.0 * x * x);
}

int main(void)
{
    enum { ORDER = 4 };
    const double nuclear_charge[] = {1.0};
    const double center[] = {0.0, 0.0, 0.0};
    const int32_t shell_center[] = {0};
    const int32_t angular_momentum[] = {0};
    const int32_t primitives_per_shell[] = {1};
    const double exponent[] = {1.0};
    const double contraction[] = {1.0};
    const double occupation[] = {1.0};
    const double orbital_coefficient[] = {1.0};
    const double point[3] = {0.3, -0.2, 0.5};

    aim_wfn *wavefunction = aim_wfn_create_gto(
        1, nuclear_charge, center, 1, shell_center, angular_momentum,
        primitives_per_shell, exponent, contraction, 0, 1, 1, occupation,
        orbital_coefficient);
    if (wavefunction == NULL) {
        fprintf(stderr, "Could not construct the one-electron Gaussian state.\n");
        return 1;
    }

    double rho[AIM_AO_JET_NCOMP(ORDER)];
    double bound[AIM_AO_JET_NCOMP(ORDER)];
    double estimate[AIM_AO_JET_NCOMP(ORDER)];
    int32_t imprecise = -1;
    const int32_t status = aim_eval_density_jet(
        wavefunction, point, ORDER, rho, bound, estimate, &imprecise);
    printf("status=%" PRId32 " imprecise=0x%" PRIx32 "\n", status,
           (uint32_t)imprecise);

    /* Compare every component with the closed form of the worked example. */
    const double scale = pow(2.0 / acos(-1.0), 1.5);
    int inside = 0, total = 0;
    double worst = 0.0;
    for (int lx = 0; lx <= ORDER; ++lx) {
        for (int ly = 0; lx + ly <= ORDER; ++ly) {
            for (int lz = 0; lx + ly + lz <= ORDER; ++lz) {
                const int c = AIM_AO_JET_INDEX(lx, ly, lz);
                const double exact = scale * gaussian_derivative(lx, point[0]) *
                                     gaussian_derivative(ly, point[1]) *
                                     gaussian_derivative(lz, point[2]);
                const double error = fabs(rho[c] - exact);
                /* The closed form has rounding errors of its own. */
                const double allowed = bound[c] + 16.0 * DBL_EPSILON * fabs(exact);
                ++total;
                if (error <= allowed) ++inside;
                if (bound[c] > 0.0 && error / bound[c] > worst) worst = error / bound[c];
            }
        }
    }
    printf("%d of %d components within their bounds. "
           "The largest error is %.2f of its bound.\n", inside, total, worst);

    aim_wfn_destroy(wavefunction);
    return (status == AIM_OK && imprecise == 0 && inside == total) ? 0 : 1;
}
