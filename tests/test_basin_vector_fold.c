/* Parity check for certified finite axial folding of vector basin cubature, including a compressed coordinate view.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define CHECK(cond, ...)                                                                                              \
    do {                                                                                                               \
        if (!(cond)) {                                                                                                 \
            fprintf(stderr, "FAIL: " __VA_ARGS__);                                                                    \
            fputc('\n', stderr);                                                                                       \
            return 1;                                                                                                  \
        }                                                                                                              \
    } while (0)

static void gaussian_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const double alpha = *(const double *)user;
    (void)scratch;
    *ln_rho = -alpha * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    for (int q = 0; q < 3; ++q) g[q] = -2.0 * alpha * x[q];
}

static int32_t gaussian_log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    const double alpha = *(const double *)user;
    (void)x;
    (void)scratch;
    memset(H, 0, 9 * sizeof(*H));
    for (int q = 0; q < 3; ++q) H[3 * q + q] = -2.0 * alpha;
    return AIM_OK;
}

static double gaussian_density(const void *user, const double x[3], double *scratch)
{
    double ln_rho, g[3];
    gaussian_log_density(user, x, scratch, &ln_rho, g);
    return exp(ln_rho);
}

static void gaussian_sample(const void *user, const double x[3], double *scratch, double out4[4])
{
    out4[0] = gaussian_density(user, x, scratch);
    out4[1] = out4[2] = out4[3] = 0.0;
}

static int32_t gaussian_channels_sample(const void *shared, void *workspace, const double x[3],
                                        double values[AIM_BASIN_MAX_CHANNELS], double *rho_out)
{
    const double rho = gaussian_density(shared, x, NULL);
    (void)workspace;
    *rho_out = rho;
    values[0] = 2.0 * rho;
    values[1] = -rho * x[0];
    values[2] = 0.0;
    values[3] = 0.0;
    return AIM_OK;
}

int main(void)
{
    const double alpha = 0.8;
    const double attr_xyz[3] = {0.0, 0.0, 0.0};
    const double attr_cap[1] = {0.05};
    aim_basin_field fd;
    memset(&fd, 0, sizeof(fd));
    fd.user = &alpha;
    fd.n_scratch = 1;
    fd.log_density = gaussian_log_density;
    fd.log_hessian = gaussian_log_hessian;
    fd.density = gaussian_density;
    fd.sample = gaussian_sample;
    fd.n_attr = 1;
    fd.target = 0;
    fd.attr_xyz = attr_xyz;
    fd.attr_cap = attr_cap;
    fd.origin_Z = 1.0;
    fd.unit = 1.0;

    aim_basin_channel_field full_channels;
    memset(&full_channels, 0, sizeof(full_channels));
    full_channels.shared = &alpha;
    full_channels.n_channels = 4;
    full_channels.sample = gaussian_channels_sample;
    fd.channels = &full_channels;

    aim_basin_channel_field folded_channels = full_channels;
    folded_channels.phi_fold = 4;
    folded_channels.symmetry_certified = 1;
    folded_channels.channels_invariant = 1;
    /* The certified C4 axis is x with frame (y,z,x). The single-attractor
     * fallback frame (x,y,z) would integrate only x >= 0 in this wedge
     * and unfold the axial channel to -pi/alpha^2 instead of zero. */
    folded_channels.ray_frame[1] = 1.0;
    folded_channels.ray_frame[5] = 1.0;
    folded_channels.ray_frame[6] = 1.0;
    folded_channels.dipole_projector[0] = 1.0;
    aim_basin_field folded_fd = fd;
    folded_fd.channels = &folded_channels;

    const aim_ray_tol tol = {.N = 2e-6, .L = 1e-8, .E = 1e-8, .n_channels = 4,
                             .channel_abs = {4e-6, 4e-6, 4e-6, 4e-6}};
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL, "create serial cubature context");
    aim_ray_accum full_total, folded_total;
    aim_basin_report full_report, folded_report;
    int32_t status = aim_basin_cubature(ctx, &fd, &tol, 50000, &full_total, &full_report);
    CHECK(status == AIM_OK && full_report.converged, "full sphere status %d, converged %d", status, full_report.converged);

    /* At fixed phi the axial moment is odd in cos(theta). The population
     * per radian is 2 times the radial integral of r^2 exp(-alpha r^2). */
    aim_ray_accum meridian;
    aim_basin_report meridian_report;
    status = aim_basin_cubature_profile_meridian(&folded_fd, &tol, 0.0, &meridian, &meridian_report);
    CHECK(status == AIM_OK && !meridian_report.converged && meridian_report.n_points > 0,
          "diagnostic meridian status %d", status);
    CHECK(fabs(meridian.N - sqrt(AIM_PI / alpha) / (2.0 * alpha)) <= tol.N &&
          fabs(meridian.channel[1]) <= tol.channel_abs[1],
          "rotated meridian population %.12g, axial moment %.12g", meridian.N, meridian.channel[1]);

    aim_basin_view *view = aim_basin_view_create(&folded_fd, 0.5);
    CHECK(view != NULL, "create compressed folded view");
    status = aim_basin_cubature(ctx, aim_basin_view_field(view), &tol, 50000, &folded_total, &folded_report);
    aim_basin_view_destroy(view);
    CHECK(status == AIM_OK && folded_report.converged, "folded status %d, converged %d", status, folded_report.converged);
    CHECK(folded_report.n_rays < full_report.n_rays, "folding used %lld rays, full used %lld",
          (long long)folded_report.n_rays, (long long)full_report.n_rays);
    const double n_error = full_total.err_N + full_total.angular_error_N +
                           folded_total.err_N + folded_total.angular_error_N + 1e-12;
    CHECK(fabs(full_total.N - folded_total.N) <= n_error,
          "folded population %.12g differs from full %.12g beyond %.3g", folded_total.N, full_total.N, n_error);
    for (int32_t ch = 0; ch < 4; ++ch) {
        const double error = full_total.err_channel[ch] + full_total.angular_error_channel[ch] +
                             folded_total.err_channel[ch] + folded_total.angular_error_channel[ch] + 1e-12;
        CHECK(fabs(full_total.channel[ch] - folded_total.channel[ch]) <= error,
              "channel %d folded %.12g differs from full %.12g beyond %.3g", (int)ch, folded_total.channel[ch],
              full_total.channel[ch], error);
    }
    CHECK(fabs(folded_total.dip[0]) <= 1e-12 && fabs(folded_total.dip[1]) <= 1e-12 && fabs(folded_total.dip[2]) <= 1e-12,
          "projected density dipole is not zero: (%.3g, %.3g, %.3g)", folded_total.dip[0], folded_total.dip[1],
          folded_total.dip[2]);
    aim_ctx_destroy(ctx);
    return 0;
}
