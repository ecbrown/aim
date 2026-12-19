/* Exact spherical reduction in the Biegler-Koenig basin integrator.
 *
 * A one-centre normalized s Gaussian supplies an analytic density and kinetic
 * integral through the launch cutoff. Adding unused p basis functions gives
 * the same density but intentionally fails the conservative basis certificate
 * and exercises the ordinary angular path.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define CHECK(cond, ...)                      \
    do {                                      \
        if (!(cond)) {                        \
            fprintf(stderr, "FAIL: ");        \
            fprintf(stderr, __VA_ARGS__);     \
            fprintf(stderr, "\n");            \
            return 1;                         \
        }                                     \
    } while (0)

static aim_wfn *make_atom(int add_unused_p, double alpha)
{
    const double Z[1] = {2.0};
    const double xyz[3] = {0.0, 0.0, 0.0};
    const int32_t shell_atom[2] = {0, 0};
    const int32_t shell_l[2] = {0, 1};
    const int32_t shell_nprim[2] = {1, 1};
    const double exponents[2] = {alpha, alpha};
    const double coefficients[2] = {1.0, 1.0};
    const double occupation[1] = {2.0};
    const double s_only[1] = {1.0};
    const double s_plus_zero_p[4] = {1.0, 0.0, 0.0, 0.0};
    return aim_wfn_create_gto(1, Z, xyz, add_unused_p ? 2 : 1,
                                shell_atom, shell_l, shell_nprim, exponents, coefficients,
                                1, 1, 1, occupation, add_unused_p ? s_plus_zero_p : s_only);
}

static void gaussian_reference(double alpha, double cutoff, double *N, double *G, double *K)
{
    const double occupation = 2.0;
    const double rho0 = occupation * pow(2.0 * alpha / 3.14159265358979323846, 1.5);
    const double x = log(rho0 / cutoff);
    const double root_x = sqrt(x);
    const double p3 = erf(root_x) - 2.0 / sqrt(3.14159265358979323846) * root_x * exp(-x);
    const double p5 = p3 - 4.0 / (3.0 * sqrt(3.14159265358979323846)) * x * root_x * exp(-x);
    *N = occupation * p3;
    *G = 1.5 * alpha * occupation * p5;
    *K = 3.0 * alpha * occupation * (p3 - 0.5 * p5);
}

static int check_case(aim_ctx *ctx, aim_ctx *serial, int add_unused_p, int expect_spherical_reduction,
                      double expected_N, double expected_G, double expected_K)
{
    const double alpha = 0.8;
    aim_wfn *wfn = make_atom(add_unused_p, alpha);
    CHECK(wfn, "construct atomic Gaussian, p-basis control=%d", add_unused_p);
    aim_basin_flow_options options = {1e-12, 2e-8, 2e-4, 1024, 1024};
    aim_basin_flow_result basin[1], basin_ser[1];
    aim_density_basins_report report, report_ser;
    memset(basin, 0, sizeof(basin));
    memset(&report, 0, sizeof(report));
    const int32_t rc = aim_integrate_density_basins_flow(ctx, wfn, NULL, &options, 1, basin, &report);
    /* the serial backend gives the same bits as the threads */
    int32_t rc_ser = rc;
    if (serial) {
        memset(basin_ser, 0, sizeof(basin_ser));
        memset(&report_ser, 0, sizeof(report_ser));
        rc_ser = aim_integrate_density_basins_flow(serial, wfn, NULL, &options, 1, basin_ser, &report_ser);
    }
    aim_wfn_destroy(wfn);
    CHECK(!serial || (rc_ser == rc && memcmp(basin_ser, basin, sizeof(basin)) == 0 &&
                      memcmp(&report_ser, &report, sizeof(report)) == 0),
          "atomic control=%d: serial and threaded flow basins differ", add_unused_p);
    CHECK(rc == AIM_OK && report.n_basins == 1 && basin[0].converged && basin[0].launch_samples_passed,
          "atomic flow rc=%d flags=%d basins=%d converged=%d launch=%d", rc, report.status_flags,
          report.n_basins, basin[0].converged, basin[0].launch_samples_passed);
    CHECK(expect_spherical_reduction ? basin[0].n_streams == 1 : basin[0].n_streams > 1,
          "atomic control=%d streams=%lld expected %s", add_unused_p,
          (long long)basin[0].n_streams, expect_spherical_reduction ? "one spherical stream" : "angular path");
    CHECK(expect_spherical_reduction ? basin[0].n_angular_patches == 1 : basin[0].n_angular_patches > 1,
          "atomic control=%d angular patches=%d", add_unused_p, basin[0].n_angular_patches);
    CHECK(report.sum_N == basin[0].N && report.closure_residual == report.sum_N - report.n_electrons &&
              basin[0].q == basin[0].nuclear_charge - basin[0].N,
          "atomic control=%d raw closure or charge differs", add_unused_p);
    CHECK(fabs(basin[0].N - expected_N) < 2e-7 && fabs(basin[0].G - expected_G) < 2e-7 &&
              fabs(basin[0].K - expected_K) < 2e-7,
          "atomic control=%d N/G/K=(%.12g, %.12g, %.12g), reference=(%.12g, %.12g, %.12g)",
          add_unused_p, basin[0].N, basin[0].G, basin[0].K, expected_N, expected_G, expected_K);
    if (expect_spherical_reduction) {
        CHECK(basin[0].dipole[0] == 0.0 && basin[0].dipole[1] == 0.0 && basin[0].dipole[2] == 0.0,
              "certified spherical dipole is not zero");
        for (int32_t i = 0; i < 6; ++i) {
            CHECK(basin[0].estimated_angular_error[i] == 0.0,
                  "certified spherical angular error[%d]=%.3g", i, basin[0].estimated_angular_error[i]);
        }
    }
    printf("atomic Gaussian control=%d streams=%lld flow_steps=%lld N=%.17g G=%.17g K=%.17g\n",
           add_unused_p, (long long)basin[0].n_streams, (long long)basin[0].n_flow_steps,
           basin[0].N, basin[0].G, basin[0].K);
    return 0;
}

int main(void)
{
    const double alpha = 0.8;
    const double cutoff = 1e-12;
    double N = 0.0, G = 0.0, K = 0.0;
    gaussian_reference(alpha, cutoff, &N, &G, &K);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx, "four-worker native-thread context");
    aim_ctx *serial = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(serial, "serial context");
    int rc = check_case(ctx, NULL, 0, 1, N, G, K);
    /* the angular path spreads its streams over the threads: the cheap serial check of the flow kernel */
    if (rc == 0) rc = check_case(ctx, serial, 1, 0, N, G, K);
    aim_ctx_destroy(serial);
    aim_ctx_destroy(ctx);
    if (rc == 0) printf("PASS: certified spherical BK reduction\n");
    return rc;
}
