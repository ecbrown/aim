/* Parity check for certified finite axial folding of vector basin cubature, including a compressed coordinate view.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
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

typedef struct gaussian_channel_probe gaussian_channel_probe;

typedef struct gaussian_channel_workspace {
    gaussian_channel_probe *probe;
    int32_t worker_id;
    int64_t samples;
} gaussian_channel_workspace;

struct gaussian_channel_probe {
    double alpha;
    int32_t sample_calls;
    int32_t worker_id_calls;
    int32_t work_calls;
    int32_t panel_calls;
    int32_t bad_shared;
    int32_t bad_workspace;
    int32_t bad_callback_metadata;
    int32_t bad_budget;
    int32_t bad_accepted_error;
    void *active_workspace;
    double tolerance_N;
    double tolerance_channel[4];
};

static void gaussian_sample(const void *user, const double x[3], double *scratch, double out4[4])
{
    out4[0] = gaussian_density(user, x, scratch);
    out4[1] = out4[2] = out4[3] = 0.0;
}

static int32_t gaussian_channels_sample(const void *shared, void *workspace, const double x[3],
                                        double values[AIM_BASIN_MAX_CHANNELS], double *rho_out)
{
    gaussian_channel_probe *probe = (gaussian_channel_probe *)shared;
    if (!probe) return AIM_ERR_ARG;
    gaussian_channel_workspace *work = (gaussian_channel_workspace *)workspace;
    if (work) {
        if (work->probe != probe) ++probe->bad_shared;
        if (probe->active_workspace != work) ++probe->bad_workspace;
        ++work->samples;
    }
    ++probe->sample_calls;
    const double rho = gaussian_density(&probe->alpha, x, NULL);
    *rho_out = rho;
    values[0] = 2.0 * rho;
    values[1] = -rho * x[0];
    values[2] = 0.0;
    values[3] = 0.0;
    return AIM_OK;
}

static int32_t gaussian_channel_workspace_create(const void *shared, void **workspace_out)
{
    if (!shared || !workspace_out) return AIM_ERR_ARG;
    gaussian_channel_workspace *work = (gaussian_channel_workspace *)calloc(1, sizeof(*work));
    if (!work) return AIM_ERR_NOMEM;
    work->probe = (gaussian_channel_probe *)shared;
    work->worker_id = -1;
    work->probe->active_workspace = work;
    *workspace_out = work;
    return AIM_OK;
}

static void gaussian_channel_workspace_destroy(const void *shared, void *workspace)
{
    gaussian_channel_workspace *work = (gaussian_channel_workspace *)workspace;
    if (work) {
        if (shared != work->probe) ++work->probe->bad_shared;
        if (work->probe->active_workspace != work) ++work->probe->bad_workspace;
        else work->probe->active_workspace = NULL;
    }
    free(work);
}

static void gaussian_channel_workspace_worker_id(const void *shared, void *workspace, int32_t worker_id)
{
    gaussian_channel_workspace *work = (gaussian_channel_workspace *)workspace;
    if (!work) return;
    if (shared != work->probe) ++work->probe->bad_shared;
    if (work->probe->active_workspace != work) ++work->probe->bad_workspace;
    if (worker_id != 0) ++work->probe->bad_callback_metadata;
    else work->worker_id = worker_id;
    ++work->probe->worker_id_calls;
}

static void gaussian_channel_workspace_work(
    const void *shared, const void *workspace, aim_basin_channel_work *work_out)
{
    const gaussian_channel_workspace *work = (const gaussian_channel_workspace *)workspace;
    if (!work || !work_out) return;
    if (shared != work->probe) ++work->probe->bad_shared;
    if (work->probe->active_workspace != work) ++work->probe->bad_workspace;
    work_out->n_point_samples = work->samples;
    work_out->n_density_evaluations = work->samples;
    work_out->n_bie_evaluations = work->samples;
    ++work->probe->work_calls;
}

static void gaussian_channel_panel_progress(
    const void *shared, void *workspace, int32_t target, int32_t panel_depth,
    int32_t disposition, double density_error, double density_budget,
    const double *channel_errors, const double *channel_budgets)
{
    gaussian_channel_workspace *work = (gaussian_channel_workspace *)workspace;
    if (!work) return;
    gaussian_channel_probe *probe = work->probe;
    if (shared != probe) ++probe->bad_shared;
    if (probe->active_workspace != work) ++probe->bad_workspace;
    if (work->worker_id != 0 || target != 0 || panel_depth < 0 || disposition < 0 || disposition > 2)
        ++probe->bad_callback_metadata;
    const double per = 1.0 / (4.0 * AIM_PI) / 8.0;
    const double scale = ldexp(1.0, -panel_depth);
    if (!(density_budget > 0.0) || density_budget != probe->tolerance_N * per * scale ||
        !channel_errors || !channel_budgets) {
        ++probe->bad_budget;
        ++probe->panel_calls;
        return;
    }
    if (disposition == 1 && (!isfinite(density_error) || density_error > density_budget))
        ++probe->bad_accepted_error;
    for (int32_t ch = 0; ch < 4; ++ch) {
        if (!(channel_budgets[ch] > 0.0) ||
            channel_budgets[ch] != probe->tolerance_channel[ch] * per * scale)
            ++probe->bad_budget;
        if (disposition == 1 && (!isfinite(channel_errors[ch]) || channel_errors[ch] > channel_budgets[ch]))
            ++probe->bad_accepted_error;
    }
    ++probe->panel_calls;
}

int main(void)
{
    const double alpha = 0.8;
    gaussian_channel_probe probe = {0};
    probe.alpha = alpha;
    probe.tolerance_N = 2e-6;
    for (int32_t ch = 0; ch < 4; ++ch) probe.tolerance_channel[ch] = 4e-6;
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
    full_channels.shared = &probe;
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

    folded_channels.workspace_create = gaussian_channel_workspace_create;
    folded_channels.workspace_destroy = gaussian_channel_workspace_destroy;
    folded_channels.workspace_worker_id = gaussian_channel_workspace_worker_id;
    folded_channels.workspace_work = gaussian_channel_workspace_work;
    folded_channels.panel_progress = gaussian_channel_panel_progress;
    const int32_t samples_before_scaled_view = probe.sample_calls;
    aim_basin_view *view = aim_basin_view_create(&folded_fd, 0.5);
    CHECK(view != NULL, "create compressed folded view");
    status = aim_basin_cubature(ctx, aim_basin_view_field(view), &tol, 50000, &folded_total, &folded_report);
    aim_basin_view_destroy(view);
    CHECK(status == AIM_OK && folded_report.converged, "folded status %d, converged %d", status, folded_report.converged);
    CHECK(probe.sample_calls > samples_before_scaled_view && probe.worker_id_calls > 0 &&
          probe.work_calls > 0 && probe.panel_calls > 0,
          "scaled-view channel callbacks were forwarded");
    CHECK(probe.bad_shared == 0 && probe.bad_workspace == 0 && probe.bad_callback_metadata == 0 &&
          probe.bad_budget == 0 && probe.bad_accepted_error == 0,
          "scaled-view callbacks retain the original shared/workspace and physical error budgets");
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
