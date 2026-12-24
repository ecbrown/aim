/* The axial meridian route of aim_basin_cubature_ex: one meridian with weight 2 pi, its rays on all the workers, against the full azimuthal
 * cubature of the same certified field and against the serial meridian integrator; the withdrawal of the route by its sentinel when a channel
 * depends on the azimuth, and by its budgets when the measured azimuth dependence (4 pi times the largest difference between azimuths) is
 * above the tolerance although the sentinel agrees; the refusal of a field that does not carry the preconditions. The field is invariant
 * under every rotation about the axis x: a Gaussian density about one attractor. (The cuts, end maps and surface of a basin with a
 * neighbour are exercised by H2 in test_4c_axial_meridian.c, where the route meets a real change of surfaces; a synthetic two-centre
 * density was tried and is not usable here, its rays carry 4e5 points each.) Its channels are a population, the axial dipole, an axial
 * moment with strong polar structure that forces the rounds of refinement, and a fourth that is the transverse second moment or, in the
 * controls, a function of the azimuth that the C4 fold of the finite group still integrates (the azimuthal moment cos 4 phi).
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
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);                                                      \
            fprintf(stderr, __VA_ARGS__);                                                                              \
            fputc('\n', stderr);                                                                                       \
            return 1;                                                                                                  \
        }                                                                                                              \
    } while (0)

typedef struct axial_probe {
    double alpha, weight; /* rho = weight exp(-alpha |x|^2), the attractor and the ray origin at the origin of the axis x */
    double smooth3;       /* channel 3: smooth3 * rho (y^2 + z^2) ... */
    double azimuth3;      /* ... + azimuth3 * rho (y^4 - 6 y^2 z^2 + z^4): invariant under the C4 fold about x, a function of the azimuth */
} axial_probe;

static void log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const axial_probe *p = (const axial_probe *)user;
    (void)scratch;
    *ln_rho = log(p->weight) - p->alpha * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    for (int q = 0; q < 3; ++q) g[q] = -2.0 * p->alpha * x[q];
}

static int32_t log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    const axial_probe *p = (const axial_probe *)user;
    (void)x;
    (void)scratch;
    memset(H, 0, 9 * sizeof(*H));
    H[0] = H[4] = H[8] = -2.0 * p->alpha;
    return AIM_OK;
}

static double density(const void *user, const double x[3], double *scratch)
{
    double ln_rho, g[3];
    log_density(user, x, scratch, &ln_rho, g);
    return exp(ln_rho);
}

static void density_sample(const void *user, const double x[3], double *scratch, double out4[4])
{
    out4[0] = density(user, x, scratch);
    out4[1] = out4[2] = out4[3] = 0.0;
}

static int32_t axial_channels_sample(const void *shared, void *workspace, const double x[3],
                                     double values[AIM_BASIN_MAX_CHANNELS], double *rho_out)
{
    const axial_probe *probe = (const axial_probe *)shared;
    (void)workspace;
    const double rho = density(probe, x, NULL);
    const double r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
    const double c2 = r2 > 1e-20 ? x[0] * x[0] / r2 : 0.0; /* cos^2 of the polar angle about the axis, from the ray origin */
    const double y2 = x[1] * x[1], z2 = x[2] * x[2];
    *rho_out = rho;
    values[0] = 2.0 * rho;                                 /* a population */
    values[1] = -rho * x[0];                               /* the axial dipole */
    values[2] = 40.0 * rho * c2 * c2 * c2 * (1.0 + x[0]);  /* an axial moment with strong polar structure */
    values[3] = rho * (probe->smooth3 * (y2 + z2) + probe->azimuth3 * (y2 * y2 - 6.0 * y2 * z2 + z2 * z2));
    return AIM_OK;
}

static int same_bits(double a, double b) { return memcmp(&a, &b, sizeof(double)) == 0; }

typedef struct axial_case {
    const char *label;
    aim_basin_field fd;
    aim_basin_channel_field channels;
    double attr_xyz[3], attr_cap[1];
} axial_case;

static void setup_case(axial_case *k, axial_probe *probe, const char *label)
{
    memset(k, 0, sizeof(*k));
    k->label = label;
    k->attr_cap[0] = 0.05;
    aim_basin_field *fd = &k->fd;
    fd->user = probe;
    fd->n_scratch = 1;
    fd->log_density = log_density;
    fd->log_hessian = log_hessian;
    fd->density = density;
    fd->sample = density_sample;
    fd->n_attr = 1;
    fd->target = 0;
    fd->attr_xyz = k->attr_xyz;
    fd->attr_cap = k->attr_cap;
    fd->origin_Z = 1.0;
    fd->unit = 1.0;
    /* the certified finite fold about the axis x (frame y, z, x), as test_basin_vector_fold.c; the axial flag is the caller's certificate */
    aim_basin_channel_field *ch = &k->channels;
    ch->shared = probe;
    ch->n_channels = 4;
    ch->sample = axial_channels_sample;
    ch->phi_fold = 4;
    ch->symmetry_certified = 1;
    ch->channels_invariant = 1;
    ch->ray_frame[1] = 1.0;
    ch->ray_frame[5] = 1.0;
    ch->ray_frame[6] = 1.0;
    ch->dipole_projector[0] = 1.0;
    fd->channels = ch;
}

/* the axial meridian against the full cubature (within their error estimates), the parallel meridian against the serial integrator, the
 * threaded meridian against the serial one (to the last bit) */
static int compare_routes(axial_case *k, const aim_ray_tol *tol, aim_ctx *serial, aim_ctx *threaded)
{
    aim_ray_accum full, axial, axial_threads, line;
    aim_basin_report full_report, axial_report, threads_report, line_report;
    aim_cubature_route route;
    k->channels.axial_meridian = 0;
    int32_t status = aim_basin_cubature_ex(serial, &k->fd, tol, 400000, &full, &full_report, &route);
    CHECK(status == AIM_OK && full_report.converged && route.kind == 0 && !route.withdrawn,
          "[%s] full cubature status %d converged %d route %d", k->label, (int)status, (int)full_report.converged, (int)route.kind);

    k->channels.axial_meridian = 1;
    status = aim_basin_cubature_ex(serial, &k->fd, tol, 400000, &axial, &axial_report, &route);
    CHECK(status == AIM_OK && axial_report.converged && route.kind == 1 && !route.withdrawn && route.n_lines == 1,
          "[%s] axial status %d converged %d route %d withdrawn %d: %s", k->label, (int)status, (int)axial_report.converged,
          (int)route.kind, (int)route.withdrawn, route.note);
    CHECK(route.sentinel_worst >= 0.0 && route.sentinel_worst < 1.0 && route.n_sentinel_rays >= 3 && route.n_sentinel_rays % 3 == 0 &&
          route.n_sentinel_rays <= 15 && route.sentinel_delta >= 0.0 && route.discarded_points == 0,
          "[%s] sentinel %.3g with %lld rays", k->label, route.sentinel_worst, (long long)route.n_sentinel_rays);
    CHECK(fabs(axial.dip[1]) <= 1e-12 && fabs(axial.dip[2]) <= 1e-12, "[%s] the transverse density dipole is (%.3g, %.3g)", k->label,
          axial.dip[1], axial.dip[2]);
    CHECK(axial_report.n_points * 10 < full_report.n_points, "[%s] the axial route used %lld points, the full cubature %lld", k->label,
          (long long)axial_report.n_points, (long long)full_report.n_points);
    const double n_error = full.err_N + full.angular_error_N + axial.err_N + axial.angular_error_N + 1e-12;
    CHECK(fabs(full.N - axial.N) <= n_error, "[%s] population %.12g (axial) against %.12g (full), allowed %.3g", k->label, axial.N, full.N, n_error);
    for (int32_t ch = 0; ch < 4; ++ch) {
        const double error = full.err_channel[ch] + full.angular_error_channel[ch] + axial.err_channel[ch] +
                             axial.angular_error_channel[ch] + 1e-12;
        CHECK(fabs(full.channel[ch] - axial.channel[ch]) <= error, "[%s] channel %d: %.12g (axial) against %.12g (full), allowed %.3g",
              k->label, (int)ch, axial.channel[ch], full.channel[ch], error);
    }
    CHECK(fabs(full.dip[0] - axial.dip[0]) <= 1e-5 + 10.0 * n_error, "[%s] the axial density dipole %.9g against %.9g", k->label, axial.dip[0], full.dip[0]);

    /* the parallel meridian against the serial integrator: aim_basin_cubature_profile_meridian is the old worst-first integrator at one
     * azimuth, and the axial total is 2 pi times its line (the fold's unfolding included) */
    status = aim_basin_cubature_profile_meridian(&k->fd, tol, 0.5, &line, &line_report);
    CHECK(status == AIM_OK, "[%s] serial meridian status %d", k->label, (int)status);
    {
        const double error = axial.err_N + axial.angular_error_N + 2.0 * AIM_PI * (line.err_N + line.angular_error_N) + 1e-12;
        CHECK(fabs(axial.N - 2.0 * AIM_PI * line.N) <= error,
              "[%s] population: the parallel meridian %.12g against 2 pi times the serial one %.12g, allowed %.3g", k->label, axial.N,
              2.0 * AIM_PI * line.N, error);
    }
    for (int32_t ch = 0; ch < 4; ++ch) {
        const double error = axial.err_channel[ch] + axial.angular_error_channel[ch] +
                             2.0 * AIM_PI * (line.err_channel[ch] + line.angular_error_channel[ch]) + 1e-12;
        CHECK(fabs(axial.channel[ch] - 2.0 * AIM_PI * line.channel[ch]) <= error,
              "[%s] channel %d: the parallel meridian %.12g against 2 pi times the serial one %.12g, allowed %.3g", k->label, (int)ch,
              axial.channel[ch], 2.0 * AIM_PI * line.channel[ch], error);
    }

    status = aim_basin_cubature_ex(threaded, &k->fd, tol, 400000, &axial_threads, &threads_report, &route);
    CHECK(status == AIM_OK && route.kind == 1 && threads_report.converged, "[%s] threaded axial status %d route %d", k->label, (int)status, (int)route.kind);
    CHECK(same_bits(axial.N, axial_threads.N) && axial_report.n_points == threads_report.n_points && axial_report.n_rays == threads_report.n_rays,
          "[%s] the threaded meridian differs from the serial one: N %.17g against %.17g", k->label, axial_threads.N, axial.N);
    for (int32_t ch = 0; ch < 4; ++ch)
        CHECK(same_bits(axial.channel[ch], axial_threads.channel[ch]) && same_bits(axial.err_channel[ch], axial_threads.err_channel[ch]) &&
              same_bits(axial.angular_error_channel[ch], axial_threads.angular_error_channel[ch]),
              "[%s] channel %d differs between the serial and the threaded meridian: %.17g against %.17g", k->label, (int)ch, axial.channel[ch],
              axial_threads.channel[ch]);
    printf("[%s] axial meridian: %lld rays, %lld points (the full cubature: %lld); population %.10f, axial dipole of the density %.10f, sentinel %.2e of its threshold\n",
           k->label, (long long)axial_report.n_rays, (long long)axial_report.n_points, (long long)full_report.n_points, axial.N, axial.dip[0],
           route.sentinel_worst);
    fflush(stdout);
    k->channels.axial_meridian = 0;
    return 0;
}

int main(void)
{
    const aim_ray_tol tol = {.N = 2e-6, .L = 1e-8, .E = 1e-8, .n_channels = 4,
                             .channel_abs = {4e-6, 4e-6, 4e-6, 4e-6}};
    aim_ctx *serial = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_ctx *threaded = aim_ctx_create(AIM_EXEC_OSTHREAD, 3);
    CHECK(serial != NULL && threaded != NULL, "contexts");

    /* one centre, no surface */
    axial_probe one = {.alpha = 0.8, .weight = 1.0, .smooth3 = 1.0, .azimuth3 = 0.0};
    static axial_case single;
    setup_case(&single, &one, "one centre");
    if (compare_routes(&single, &tol, serial, threaded)) return 1;

    /* the control: a channel that depends on the azimuth (and that the C4 fold still integrates correctly). The sentinel must withdraw the
     * route, and the result is the full cubature's. */
    one.smooth3 = 0.0;
    one.azimuth3 = 1.0;
    single.channels.axial_meridian = 0;
    aim_ray_accum full_t, withdrawn, direct;
    aim_basin_report full_t_report, withdrawn_report, direct_report;
    aim_cubature_route route;
    int32_t status = aim_basin_cubature_ex(serial, &single.fd, &tol, 400000, &full_t, &full_t_report, &route);
    CHECK(status == AIM_OK && route.kind == 0, "control full cubature status %d", (int)status);
    single.channels.axial_meridian = 1;
    status = aim_basin_cubature_axial(threaded, &single.fd, &tol, &direct, &direct_report, &route);
    CHECK(status == AIM_ERR_PRECISION && route.withdrawn == 1 && route.kind == 0 && route.sentinel_worst > 1.0 && route.note[0] &&
          route.discarded_points > 0,
          "the sentinel did not refuse the azimuth-dependent channel: status %d withdrawn %d worst %.3g", (int)status,
          (int)route.withdrawn, route.sentinel_worst);
    status = aim_basin_cubature_ex(threaded, &single.fd, &tol, 400000, &withdrawn, &withdrawn_report, &route);
    CHECK(status == AIM_OK && route.withdrawn == 1 && route.kind == 0 && route.note[0] && withdrawn_report.converged && route.discarded_points > 0,
          "withdrawn route: status %d withdrawn %d kind %d converged %d", (int)status, (int)route.withdrawn, (int)route.kind,
          (int)withdrawn_report.converged);
    for (int32_t ch = 0; ch < 4; ++ch) {
        const double error = full_t.err_channel[ch] + full_t.angular_error_channel[ch] + withdrawn.err_channel[ch] +
                             withdrawn.angular_error_channel[ch] + 1e-12;
        CHECK(fabs(full_t.channel[ch] - withdrawn.channel[ch]) <= error, "withdrawn channel %d: %.12g against the full cubature's %.12g",
              (int)ch, withdrawn.channel[ch], full_t.channel[ch]);
    }
    CHECK(fabs(withdrawn.channel[3]) <= 1e-5, "the azimuthal moment integrates to %.3g, not zero", withdrawn.channel[3]);
    printf("control: the azimuth-dependent channel was refused (%s), %lld points of the meridian discarded\n", route.note,
           (long long)route.discarded_points);

    /* the measured azimuth dependence is an error of the result, not only a threshold: a channel of large size (smooth3 = 1000) with a small
     * azimuthal part whose mismatch is below the sentinel's threshold (1e-9 of the size of a ray's value plus four radial errors) but, times
     * 4 pi, above the channel's budget 4e-6. The sentinel agrees; the budget refuses. Without the azimuthal part the same field is accepted. */
    one.smooth3 = 1000.0;
    one.azimuth3 = 0.0;
    single.channels.axial_meridian = 1;
    status = aim_basin_cubature_axial(threaded, &single.fd, &tol, &direct, &direct_report, &route);
    CHECK(status == AIM_OK && route.kind == 1 && !route.withdrawn && route.sentinel_delta < 1e-9,
          "the large smooth channel alone: status %d withdrawn %d delta %.3g (%s)", (int)status, (int)route.withdrawn, route.sentinel_delta, route.note);
    const double baseline_error = direct.err_channel[3] + direct.angular_error_channel[3];
    one.azimuth3 = 3.4e-7;
    status = aim_basin_cubature_axial(threaded, &single.fd, &tol, &direct, &direct_report, &route);
    CHECK(route.sentinel_worst > 0.0 && route.sentinel_worst < 1.0 && route.sentinel_delta > 0.0,
          "the sentinel at %.3g of its threshold (delta %.3g, status %d): the azimuthal part is not in the regime of the test", route.sentinel_worst,
          route.sentinel_delta, (int)status);
    CHECK(status == AIM_ERR_PRECISION && route.withdrawn == 1 && strstr(route.note, "did not meet its budgets") != NULL &&
          4.0 * AIM_PI * route.sentinel_delta > tol.channel_abs[3] && baseline_error < tol.channel_abs[3],
          "a measured azimuth dependence of %.3g (4 pi times it: %.3g, budget %.3g) did not withdraw the route: status %d withdrawn %d (%s)",
          route.sentinel_delta, 4.0 * AIM_PI * route.sentinel_delta, tol.channel_abs[3], (int)status, (int)route.withdrawn, route.note);
    printf("control: sentinel at %.2f of its threshold, delta %.3g, 4 pi delta = %.3g above the budget %.1e: the route was withdrawn (%s)\n",
           route.sentinel_worst, route.sentinel_delta, 4.0 * AIM_PI * route.sentinel_delta, tol.channel_abs[3], route.note);
    one.smooth3 = 1.0;
    one.azimuth3 = 0.0;

    /* a meridian that cannot meet its budgets within its panels is withdrawn by them, not accepted */
    single.fd.line_npanel = 8;
    {
        const aim_ray_tol tight = {.N = 2e-12, .L = 1e-12, .E = 1e-12, .n_channels = 4, .channel_abs = {4e-12, 4e-12, 4e-12, 4e-12}};
        status = aim_basin_cubature_axial(threaded, &single.fd, &tight, &direct, &direct_report, &route);
        CHECK(status == AIM_ERR_PRECISION && route.withdrawn == 1 && strstr(route.note, "did not meet its budgets") != NULL && route.discarded_points > 0,
              "eight panels at 1e-12: status %d withdrawn %d (%s)", (int)status, (int)route.withdrawn, route.note);
        printf("control: the meridian that cannot meet 1e-12 in eight panels was withdrawn (%s)\n", route.note);
    }
    single.fd.line_npanel = 0;

    /* misuse: the route needs the certified finite fold that carries its frame and projector, and a projector that is the one on the axis */
    single.channels.axial_meridian = 1;
    single.channels.phi_fold = 1;
    status = aim_basin_cubature_axial(serial, &single.fd, &tol, &direct, &direct_report, &route);
    CHECK(status == AIM_ERR_ARG, "an axial request without a certified fold gives status %d", (int)status);
    status = aim_basin_cubature_ex(serial, &single.fd, &tol, 400000, &direct, &direct_report, &route);
    CHECK(status == AIM_ERR_ARG && !route.withdrawn, "the dispatcher hides a misuse (status %d)", (int)status);
    single.channels.phi_fold = 4;
    single.channels.channels_invariant = 0;
    status = aim_basin_cubature_axial(serial, &single.fd, &tol, &direct, &direct_report, &route);
    CHECK(status == AIM_ERR_ARG, "a field whose channels are not certified invariant gives status %d", (int)status);
    single.channels.channels_invariant = 1;
    single.channels.dipole_projector[0] = 0.5;
    status = aim_basin_cubature_axial(serial, &single.fd, &tol, &direct, &direct_report, &route);
    CHECK(status == AIM_ERR_ARG, "a dipole projector that is not the projector on the axis gives status %d", (int)status);
    single.channels.dipole_projector[0] = 1.0;
    single.channels.axial_meridian = 0;
    status = aim_basin_cubature_axial(serial, &single.fd, &tol, &direct, &direct_report, &route);
    CHECK(status == AIM_ERR_ARG, "the axial route ran without the flag (status %d)", (int)status);

    aim_ctx_destroy(serial);
    aim_ctx_destroy(threaded);
    printf("test_basin_axial passed\n");
    return 0;
}
