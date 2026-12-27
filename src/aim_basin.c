/*
 * aim_basin.c -- integration over one atomic basin of a real density seen through callbacks
 * (aim_basin_field in aim_internal.h): the steepest-ascent partition, the in-basin segments of rays, the
 * adaptive radial rule and the adaptive rule over the directions.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
#  if defined(_MSC_VER) && !defined(__clang__)
#    include <intrin.h>
#  else
#    include <stdatomic.h>
#  endif
#endif

#define AIM_RAY_FAR      1e4
#define AIM_RAY_EMPTY    1e-10 /* beyond every centre, a ray without BIE ends once rho and rho r^2 are below */
#define AIM_RAY_EMPTY_R2 1e-9
#define AIM_UNLISTED     0.5   /* bohr: a maximum further than this from every attractor is not in the list */
#define AIM_UNLISTED_RHO 1e-8  /* and counts from this density on (the tail maximum of LiF, 4e-6, holds 5e-4 e) */
#define AIM_RAY_SHEET    4e-7  /* electrons per steradian that a sheet left unresolved may hold */
#define AIM_RAY_FEATURE  1e-3  /* rho r^2 below which a crossing does not shape the angular integrand */
#define AIM_BOUNDARY_TOL 3e-9 /* lateral error of one ascent step that places a surface crossing, bohr */
#define AIM_BRACKET_TOL  3e-7 /* lateral error for ascents that only propose a bracket */
#define AIM_PROBE_TOL    1.2e-4 /* the same, for the samples along a ray (owners at a change are confirmed) */
#define AIM_STATIONARY_GRAD_TOL 1e-10 /* exact log-density residual for a strict stationary boundary node */
#define AIM_L_SLACK      20.0   /* converged holds int (K - G) to this many times the tolerance of its radial rule */
#define AIM_ASCENT_STEPS 6000   /* adaptive Tsit5(4) ascent step budget per path */

/* The unit of length of the field, bohr. The lengths in this file are in that unit; the thresholds on densities are
 * tied back to atomic units here, so that a field in a smaller unit than the bohr never gets looser ones. */
static double aim_unit(const aim_basin_field *fd)
{
    return fd->unit > 0.0 ? fd->unit : 1.0;
}

/* Rays in a compressed view use larger coordinates, but the supported domain remains bounded in physical bohr. */
static int aim_basin_physical_coords_ok(const aim_basin_field *fd, const double xyz[3])
{
    const double unit = aim_unit(fd);
    for (int q = 0; q < 3; ++q) {
        const double physical = unit * xyz[q];
        if (!(fabs(physical) <= AIM_COORD_MAX)) return 0;
    }
    return 1;
}

static int aim_basin_channel_frame_ok(const aim_basin_channel_field *channels)
{
    if (!channels || !aim_all_finite(channels->ray_frame, 9)) return 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double dot = 0.0;
            for (int k = 0; k < 3; ++k) dot += channels->ray_frame[3 * i + k] * channels->ray_frame[3 * j + k];
            if (fabs(dot - (i == j ? 1.0 : 0.0)) > 1e-10) return 0;
        }
    }
    const double *f = channels->ray_frame;
    const double det = f[0] * (f[4] * f[8] - f[5] * f[7]) - f[1] * (f[3] * f[8] - f[5] * f[6]) +
                       f[2] * (f[3] * f[7] - f[4] * f[6]);
    return fabs(det - 1.0) <= 1e-10;
}

static int aim_basin_scalar_symmetry_ok(const aim_basin_field *fd)
{
    if (!fd || fd->phi_fold <= 1) return fd && fd->phi_fold >= 0;
    if (fd->phi_fold > AIM_FLOW_WEDGE_MAX_OPS || !fd->symmetry_certified ||
        !aim_all_finite(fd->ray_frame, 9) || !aim_all_finite(fd->dipole_projector, 9)) return 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double dot = 0.0, projected = 0.0;
            for (int k = 0; k < 3; ++k) {
                dot += fd->ray_frame[3 * i + k] * fd->ray_frame[3 * j + k];
                projected += fd->dipole_projector[3 * i + k] * fd->dipole_projector[3 * k + j];
            }
            const double want_dot = i == j ? 1.0 : 0.0;
            if (fabs(dot - want_dot) > 1e-10 ||
                fabs(fd->dipole_projector[3 * i + j] - fd->dipole_projector[3 * j + i]) > 1e-10 ||
                fabs(projected - fd->dipole_projector[3 * i + j]) > 1e-10) return 0;
        }
    }
    const double *f = fd->ray_frame;
    const double det = f[0] * (f[4] * f[8] - f[5] * f[7]) - f[1] * (f[3] * f[8] - f[5] * f[6]) +
                       f[2] * (f[3] * f[7] - f[4] * f[6]);
    return fabs(det - 1.0) <= 1e-10;
}

static int aim_basin_channel_symmetry_ok(const aim_basin_channel_field *channels)
{
    if (!channels || channels->phi_fold <= 1) return channels && channels->phi_fold >= 0;
    if (channels->phi_fold > AIM_FLOW_WEDGE_MAX_OPS || !channels->symmetry_certified ||
        !channels->channels_invariant || !aim_basin_channel_frame_ok(channels) ||
        !aim_all_finite(channels->dipole_projector, 9)) return 0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            double dot = 0.0, projected = 0.0;
            for (int k = 0; k < 3; ++k) {
                dot += channels->ray_frame[3 * i + k] * channels->ray_frame[3 * j + k];
                projected += channels->dipole_projector[3 * i + k] * channels->dipole_projector[3 * k + j];
            }
            const double want_dot = i == j ? 1.0 : 0.0;
            if (fabs(dot - want_dot) > 1e-10 ||
                fabs(channels->dipole_projector[3 * i + j] - channels->dipole_projector[3 * j + i]) > 1e-10 ||
                fabs(projected - channels->dipole_projector[3 * i + j]) > 1e-10) return 0;
        }
    }
    return 1;
}

static double aim_unlisted_rho(const aim_basin_field *fd)
{
    double u = aim_unit(fd);
    return u < 1.0 ? AIM_UNLISTED_RHO * u * u * u : AIM_UNLISTED_RHO;
}

static void aim_gradient_minimum(const double a[3], const double b[3], double *gmin)
{
    double d[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    double dd = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    double t = dd > 0.0 ? -(a[0] * d[0] + a[1] * d[1] + a[2] * d[2]) / dd : 0.0;
    t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
    double c[3] = {a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]};
    double n = sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2]);
    if (n < *gmin) *gmin = n;
}

/* distance of the farthest attractor or centre from the origin of the rays */
static double aim_basin_reach(const aim_basin_field *fd)
{
    double reach = 0.0;
    for (int32_t k = 0; k < fd->n_attr + fd->n_center; ++k) {
        const double *c = k < fd->n_attr ? &fd->attr_xyz[3 * k] : &fd->center_xyz[3 * (k - fd->n_attr)];
        double dx = c[0] - fd->origin[0], dy = c[1] - fd->origin[1], dz = c[2] - fd->origin[2];
        double d = sqrt(dx * dx + dy * dy + dz * dz);
        if (d > reach) reach = d;
    }
    return reach;
}

/* the listed attractor nearest to x, and its distance where d_out is given; of equal distances the first */
static int32_t aim_nearest_attractor(const aim_basin_field *fd, const double x[3], double *d_out)
{
    int32_t best = 0;
    double d_best = 1e300;
    for (int32_t a = 0; a < fd->n_attr; ++a) {
        double dx = x[0] - fd->attr_xyz[3 * a + 0];
        double dy = x[1] - fd->attr_xyz[3 * a + 1];
        double dz = x[2] - fd->attr_xyz[3 * a + 2];
        double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < d_best) { d_best = d2; best = a; }
    }
    if (d_out) *d_out = sqrt(d_best);
    return best;
}

/* Analytic row-major Hessian of ln rho (zero finite differences). */
static int32_t aim_basin_eval_hessian_raw(
    const aim_basin_field *fd, const double x[3], double *scratch, double H[9])
{
    if (!fd || !fd->log_hessian) return AIM_ERR_UNSUPPORTED;
    if (fd->log_hessian(fd->user, x, scratch, H) != AIM_OK || !aim_all_finite(H, 9)) {
        return AIM_ERR_CONVERGE;
    }
    return AIM_OK;
}

static void aim_log_hessian(const aim_basin_field *fd, const double x[3], double *scratch, double lam[3],
                              double V[9])
{
    double H[9];
    (void)aim_basin_eval_hessian_raw(fd, x, scratch, H);
    aim_jacobi_sym(3, H, lam, V);
}

static void aim_eigen_parts(const double g[3], const double V[9], double c[3])
{
    for (int i = 0; i < 3; ++i) c[i] = V[i] * g[0] + V[3 + i] * g[1] + V[6 + i] * g[2];
}

static void aim_eigen_vector(const double V[9], const double e[3], double d[3])
{
    for (int q = 0; q < 3; ++q) d[q] = V[3 * q] * e[0] + V[3 * q + 1] * e[1] + V[3 * q + 2] * e[2];
}

#define AIM_STIFF_STEPS      3000

typedef struct aim_basin_ode_ctx {
    const aim_basin_field *fd;
    double                *scratch;
    uint32_t               active_mirror_mask;
    int32_t                strict_coords;
    int8_t                 mirror_side[32];
} aim_basin_ode_ctx;

static int32_t aim_basin_ode_jet(
    void *user, const double xyz[3], int32_t order,
    double *val_out, double grad_out[3], double hess_out[9])
{
    const aim_basin_ode_ctx *ctx = (const aim_basin_ode_ctx *)user;
    if (ctx->strict_coords && !aim_basin_physical_coords_ok(ctx->fd, xyz)) return AIM_ERR_RANGE;
    double ln = 0.0, g[3] = {0.0, 0.0, 0.0};
    ctx->fd->log_density(ctx->fd->user, xyz, ctx->scratch, &ln, g);
    if (!isfinite(ln) || !aim_all_finite(g, 3)) return AIM_ERR_CONVERGE;
    if (ctx->active_mirror_mask != 0u && ctx->fd->mirror_normals && ctx->fd->mirror_point) {
        const int32_t nmir = (ctx->fd->n_mirror < 32) ? ctx->fd->n_mirror : 32;
        for (int32_t im = 0; im < nmir; ++im) {
            if (!(ctx->active_mirror_mask & (1u << (uint32_t)im))) continue;
            const double *nm = &ctx->fd->mirror_normals[3 * im];
            const double s = (xyz[0] - ctx->fd->mirror_point[0]) * nm[0]
                           + (xyz[1] - ctx->fd->mirror_point[1]) * nm[1]
                           + (xyz[2] - ctx->fd->mirror_point[2]) * nm[2];
            if (fabs(s) <= 1e-11) {
                const double gn_perp = g[0] * nm[0] + g[1] * nm[1] + g[2] * nm[2];
                if ((double)ctx->mirror_side[im] * gn_perp < 0.0) {
                    g[0] -= gn_perp * nm[0];
                    g[1] -= gn_perp * nm[1];
                    g[2] -= gn_perp * nm[2];
                }
            }
        }
    }
    if (val_out) *val_out = ln;
    if (grad_out) {
        grad_out[0] = g[0];
        grad_out[1] = g[1];
        grad_out[2] = g[2];
    }
    if (order >= 2 && hess_out) {
        if (aim_basin_eval_hessian_raw(ctx->fd, xyz, ctx->scratch, hess_out) != AIM_OK) {
            return AIM_ERR_CONVERGE;
        }
    }
    return AIM_OK;
}

static int32_t aim_basin_ode_guard(void *user, const double x_start[3], const double x_stage[3])
{
    (void)x_start;
    const aim_basin_ode_ctx *ctx = (const aim_basin_ode_ctx *)user;
    if (ctx->active_mirror_mask == 0u || !ctx->fd->mirror_normals || !ctx->fd->mirror_point) return 1;
    const int32_t nmir = (ctx->fd->n_mirror < 32) ? ctx->fd->n_mirror : 32;
    for (int32_t im = 0; im < nmir; ++im) {
        if (!(ctx->active_mirror_mask & (1u << (uint32_t)im))) continue;
        const double *nm = &ctx->fd->mirror_normals[3 * im];
        const double sc = (x_stage[0] - ctx->fd->mirror_point[0]) * nm[0]
                        + (x_stage[1] - ctx->fd->mirror_point[1]) * nm[1]
                        + (x_stage[2] - ctx->fd->mirror_point[2]) * nm[2];
        if ((double)ctx->mirror_side[im] * sc < -1e-11) return 0;
    }
    return 1;
}

static int32_t aim_basin_tau_rhs(void *user, const double *y, double *dy_out, double *ln_out)
{
    const aim_basin_ode_ctx *ctx = (const aim_basin_ode_ctx *)user;
    const int32_t rc = aim_basin_ode_jet(user, y, 1, ln_out, dy_out, NULL);
    /* A Tsit/Rodas trial can leave the coordinate box while the controller resolves local curvature. Treat that RHS
     * sample as a rejected trial so the existing controller shrinks h. Current and accepted states still pass the
     * strict check below and the raw post-step jet validation in aim_basin_trace_stiff_tau. */
    return rc == AIM_ERR_RANGE && ctx->strict_coords ? AIM_ERR_CONVERGE : rc;
}

static int32_t aim_basin_tau_jac(
    void *user, const double *y, const double *dy, double *jac_rowmajor, double *norm_inf_out)
{
    (void)dy;
    const int32_t rc = aim_basin_ode_jet(user, y, 2, NULL, NULL, jac_rowmajor);
    if (rc != AIM_OK) return rc;
    double norm_inf = 0.0;
    for (int r = 0; r < 3; ++r) {
        const double row_sum = fabs(jac_rowmajor[3 * r + 0])
                             + fabs(jac_rowmajor[3 * r + 1])
                             + fabs(jac_rowmajor[3 * r + 2]);
        if (!isfinite(row_sum)) return AIM_ERR_CONVERGE;
        if (row_sum > norm_inf) norm_inf = row_sum;
    }
    if (norm_inf_out) *norm_inf_out = norm_inf;
    return AIM_OK;
}

static int aim_basin_stationary_gradient_ok(const aim_basin_field *fd, const double xyz[3], double *scratch)
{
    double ln_rho = 0.0, g[3] = {0.0, 0.0, 0.0};
    fd->log_density(fd->user, xyz, scratch, &ln_rho, g);
    if (!isfinite(ln_rho) || !aim_all_finite(g, 3)) return 0;
    const double gn = aim_hypot3(g[0], g[1], g[2]);
    return isfinite(gn) && gn <= AIM_STATIONARY_GRAD_TOL;
}

/* Local natural-time stiffness from the signed log-density Hessian spectrum. Stable slow modes require projected
 * displacement beyond path tolerance or the capture radius; a resolvably excited weak positive mode also counts because
 * it grows over time. */
static int aim_basin_tau_stiffness(
    const aim_basin_ode_ctx *ode_ctx, const double x[3], const double g[3], double tol_tau,
    double capture_cap, double *kappa_out, double *lambda_fast_out)
{
    double H[9], lambda[3], vectors[9];
    if (aim_basin_eval_hessian_raw(ode_ctx->fd, x, ode_ctx->scratch, H) != AIM_OK) return 0;
    aim_jacobi_sym(3, H, lambda, vectors);
    if (!aim_all_finite(lambda, 3) || !aim_all_finite(vectors, 9)) return 0;

    double lambda_fast = 0.0;
    for (int i = 0; i < 3; ++i) {
        if (lambda[i] < 0.0 && -lambda[i] > lambda_fast) lambda_fast = -lambda[i];
    }
    if (!(lambda_fast > 0.0) || !isfinite(lambda_fast)) return 0;

    double lambda_soft = INFINITY;
    const double gradient_norm = aim_hypot3(g[0], g[1], g[2]);
    const double projection_floor = 64.0 * DBL_EPSILON * gradient_norm;
    for (int i = 0; i < 3; ++i) {
        const double rate = fabs(lambda[i]);
        const double projection = fabs(vectors[i] * g[0] + vectors[3 + i] * g[1] + vectors[6 + i] * g[2]);
        const double displacement = (rate > 0.0) ? projection / rate : INFINITY;
        if (!(rate > 1e-12 * lambda_fast) || !(projection > projection_floor)) continue;
        const int relevant = lambda[i] > 0.0 ||
            (isfinite(displacement) &&
             (displacement > tol_tau || (capture_cap > 0.0 && displacement >= capture_cap)));
        if (relevant && rate < lambda_soft) lambda_soft = rate;
    }
    if (!isfinite(lambda_soft) || !(lambda_soft > 0.0)) return 0;
    const double kappa = lambda_fast / lambda_soft;
    if (!isfinite(kappa)) return 0;
    if (kappa_out) *kappa_out = kappa;
    if (lambda_fast_out) *lambda_fast_out = lambda_fast;
    return 1;
}

static void aim_basin_project_active_mirrors(const aim_basin_ode_ctx *ode_ctx, double cur[3])
{
    const aim_basin_field *fd = ode_ctx->fd;
    if (ode_ctx->active_mirror_mask == 0u || !fd->mirror_normals || !fd->mirror_point) return;
    const int32_t nmir = (fd->n_mirror < 32) ? fd->n_mirror : 32;
    for (int32_t im = 0; im < nmir; ++im) {
        if (!(ode_ctx->active_mirror_mask & (1u << (uint32_t)im))) continue;
        const double *nm = &fd->mirror_normals[3 * im];
        const double s_cur = (cur[0] - fd->mirror_point[0]) * nm[0]
                           + (cur[1] - fd->mirror_point[1]) * nm[1]
                           + (cur[2] - fd->mirror_point[2]) * nm[2];
        if ((double)ode_ctx->mirror_side[im] * s_cur < 0.0) {
            cur[0] -= s_cur * nm[0];
            cur[1] -= s_cur * nm[1];
            cur[2] -= s_cur * nm[2];
        }
    }
}

/* Natural-time gradient continuation dy/dtau = grad ln rho using centralized Tsit5(4) + Rodas5P
 * through low-gradient / saddle-neighborhood regions where unit-speed |grad|^-1 stiffens.
 * Returns >=0 on capture (*captured_out=1), -2 to resume unit-speed Tsit5(4), -1 at CP, -3 unfinished. */
static int32_t aim_basin_trace_stiff_tau(
    const aim_basin_ode_ctx *ode_ctx,
    double lat_tol,
    int may_resume,
    int32_t max_steps_rem,
    double cur[3],
    double *ln_io,
    double g_io[3],
    double *gn_io,
    double *gmin_out,
    int32_t *min_a_out,
    double *d1_out,
    int *captured_out,
    int32_t *steps_taken_io)
{
    const aim_basin_field *fd = ode_ctx->fd;
    const double *att_xyz = fd->attr_xyz, *att_cap = fd->attr_cap;
    const double gn0 = *gn_io;
    const double tol_tau = fmax(lat_tol, 3e-7);
    double h_tau = fmax(1e-7, fmin(0.05, 0.01 / fmax(gn0, 1e-4)));
    int32_t rej_tau = 0, rleft_tau = 0;
    int32_t n_still = 0;       /* accepted steps since the anchor, all within tol_tau of it */
    double  t_still = 0.0;     /* the natural time they covered */
    double  path_still = 0.0;  /* the length they covered */
    double  anchor[3] = {cur[0], cur[1], cur[2]};
    int32_t crawl_steps = 0;
    int rodas_armed = 0;

    for (int32_t st = 0; st < max_steps_rem; ++st) {
        /* Only transient trial stages may be converted to adaptive rejection in the RHS wrapper. The state carried
         * between calls must already satisfy the strict coordinate bound. */
        if (ode_ctx->strict_coords && !aim_basin_physical_coords_ok(fd, cur)) return -3;
        double d1 = 1e30;
        int32_t min_a = 0;
        for (int32_t a = 0; a < fd->n_attr; ++a) {
            const double dx = cur[0] - att_xyz[3 * a + 0];
            const double dy = cur[1] - att_xyz[3 * a + 1];
            const double dz = cur[2] - att_xyz[3 * a + 2];
            const double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < d1) { d1 = d; min_a = a; }
        }
        *d1_out = d1;
        *min_a_out = min_a;
        if (d1 < att_cap[min_a]) {
            if (captured_out) *captured_out = 1;
            return min_a;
        }
        *gn_io = aim_hypot3(g_io[0], g_io[1], g_io[2]);
        if (!isfinite(*ln_io) || !isfinite(*gn_io) || !(*gn_io > 2e-15)) return -1;
        if (may_resume && st >= 4 && *gn_io > 0.02 && *gn_io > 8.0 * gn0) return -2;

        double h_max_tau = fmin(1e6, 0.15 / fmax(*gn_io, 1e-12));
        if (d1 <= 4.0) {
            const double cap_h = fmax(1e-8, 0.35 * d1 / fmax(*gn_io, 1e-12));
            if (cap_h < h_max_tau) h_max_tau = cap_h;
        }
        if (h_tau > h_max_tau) h_tau = h_max_tau;

        double y_prev[3] = {cur[0], cur[1], cur[2]};
        double g_prev[3] = {g_io[0], g_io[1], g_io[2]};
        const double ln_prev = *ln_io;
        double accepted_tau = 0.0;
        int32_t used_rodas = 0;
        if (rodas_armed) rleft_tau = 1 << 20;
        const int32_t rc = aim_oden_advance_step(
            3, aim_basin_tau_rhs, aim_basin_tau_jac, (void *)ode_ctx,
            tol_tau, 1e-4, 1e-9, fmax(1e-8, h_max_tau), 2, 2.0, 4,
            cur, g_io, &h_tau, &rej_tau, &rleft_tau, NULL, &accepted_tau, &used_rodas);
        if (steps_taken_io) ++(*steps_taken_io);
        if (rc != AIM_OK) {
            *gn_io = aim_hypot3(g_io[0], g_io[1], g_io[2]);
            return (isfinite(*gn_io) && !(*gn_io > 2e-15)) ? -1 : -3;
        }
        const double h_ratio = (h_max_tau > 0.0) ? accepted_tau / h_max_tau : INFINITY;
        if (!aim_basin_ode_guard((void *)ode_ctx, y_prev, cur)) {
            memcpy(cur, y_prev, sizeof(y_prev));
            memcpy(g_io, g_prev, sizeof(g_prev));
            h_tau *= 0.25;
            if (h_tau < 1e-9) return -3;
            continue;
        }
        aim_basin_project_active_mirrors(ode_ctx, cur);
        double ln_new = ln_prev;
        if (aim_basin_ode_jet((void *)ode_ctx, cur, 1, &ln_new, g_io, NULL) != AIM_OK ||
            ln_new < ln_prev - 1e-13 * (1.0 + fabs(ln_prev))) {
            memcpy(cur, y_prev, sizeof(y_prev));
            memcpy(g_io, g_prev, sizeof(g_prev));
            h_tau *= 0.25;
            if (h_tau < 1e-9) return -3;
            continue;
        }
        *ln_io = ln_new;
        *gn_io = aim_hypot3(g_io[0], g_io[1], g_io[2]);
        if (gmin_out) aim_gradient_minimum(g_prev, g_io, gmin_out);
        const double disp = aim_hypot3(cur[0] - y_prev[0], cur[1] - y_prev[1], cur[2] - y_prev[2]);
        const int32_t post_min_a = aim_nearest_attractor(fd, cur, &d1);
        *d1_out = d1;
        *min_a_out = post_min_a;
        if (d1 < att_cap[post_min_a]) {
            if (captured_out) *captured_out = 1;
            return post_min_a;
        }

        const int tiny_candidate = disp < 1e-12 && *gn_io < 1e-10;
        /* Eight accepted steps near an anchor, covering natural time 16 or more and folding back by four times their
         * distance from it, mark a stationary candidate. On a mirrored interatomic surface the candidate is the saddle
         * whose in-plane gradient is only rounding asymmetry. A flat region can also make small steps; the signed-Hessian
         * check below defers this declaration when a separated, excited slow mode is still active. */
        const double d_anchor = aim_hypot3(cur[0] - anchor[0], cur[1] - anchor[1], cur[2] - anchor[2]);
        int folded_candidate = 0;
        if (d_anchor <= tol_tau) {
            ++n_still;
            t_still += accepted_tau;
            path_still += disp;
            folded_candidate = n_still >= 8 && t_still >= 16.0 && path_still >= 4.0 * d_anchor;
        } else {
            anchor[0] = cur[0]; anchor[1] = cur[1]; anchor[2] = cur[2];
            n_still = 0;
            t_still = 0.0;
            path_still = 0.0;
        }

        /* Arm only after eight accepted explicit steps use <5% of the local cap and the exact Hessian resolves a slow
         * mode against a contracting mode (ratio >=32, cap times fast rate >=10), or after a folded candidate with the same
         * spectrum: at the edge of explicit stability the path bounces across the slow mode in steps that now and then exceed
         * 5% of the cap, and a run of eight never completes. The existing high-gradient resume rule can still end this
         * natural-time leg. */
        const int crawl = !rodas_armed && !used_rodas && h_ratio < 0.05;
        if (crawl) ++crawl_steps;
        else if (!rodas_armed) crawl_steps = 0;
        const int crawl_candidate = !rodas_armed && crawl_steps >= 8;
        double kappa = 0.0, lambda_fast = 0.0;
        int active_stiff_slow = 0;
        if (crawl_candidate || tiny_candidate || folded_candidate) {
            const int separated_slow = aim_basin_tau_stiffness(
                ode_ctx, cur, g_io, tol_tau, att_cap[post_min_a], &kappa, &lambda_fast);
            const double cap_curvature = separated_slow ? h_max_tau * lambda_fast : 0.0;
            active_stiff_slow = separated_slow && kappa >= 32.0 && cap_curvature >= 10.0;
            if ((crawl_candidate || folded_candidate) && active_stiff_slow) {
                rodas_armed = 1;
                rleft_tau = 1 << 20;
            }
            if (crawl_candidate) crawl_steps = 0;
        }
        if (tiny_candidate && !active_stiff_slow) return -1;
        if (folded_candidate && !active_stiff_slow) return -1;
    }
    return -3;
}

/* the state of one ascent from pt_in: the mirror planes that guard it and the side of each on which it starts */
static void aim_basin_ode_setup(const aim_basin_field *fd, const double pt_in[3], double *scratch, aim_basin_ode_ctx *ode_ctx)
{
    ode_ctx->fd = fd;
    ode_ctx->scratch = scratch;
    ode_ctx->active_mirror_mask = 0u;
    ode_ctx->strict_coords = fd->channels != NULL;
    memset(ode_ctx->mirror_side, 0, sizeof(ode_ctx->mirror_side));
    if (fd->n_mirror > 0 && fd->mirror_normals && fd->mirror_point) {
        const int32_t nmir = (fd->n_mirror < 32) ? fd->n_mirror : 32;
        for (int32_t im = 0; im < nmir; ++im) {
            const double *nm = &fd->mirror_normals[3 * im];
            int has_off_plane_attr = 0;
            for (int32_t a = 0; a < fd->n_attr; ++a) {
                const double sa = (fd->attr_xyz[3 * a + 0] - fd->mirror_point[0]) * nm[0]
                                + (fd->attr_xyz[3 * a + 1] - fd->mirror_point[1]) * nm[1]
                                + (fd->attr_xyz[3 * a + 2] - fd->mirror_point[2]) * nm[2];
                if (fabs(sa) > 1e-6) {
                    has_off_plane_attr = 1;
                    break;
                }
            }
            if (!has_off_plane_attr) continue;
            const double s0 = (pt_in[0] - fd->mirror_point[0]) * nm[0]
                            + (pt_in[1] - fd->mirror_point[1]) * nm[1]
                            + (pt_in[2] - fd->mirror_point[2]) * nm[2];
            if (fabs(s0) > 1e-11) {
                ode_ctx->active_mirror_mask |= (uint32_t)(1u << (uint32_t)im);
                ode_ctx->mirror_side[im] = (s0 > 0.0) ? 1 : -1;
            }
        }
    }
}

/* Adaptive Tsit5(4) + natural-time Rodas5P steepest-ascent trajectory engine over aim_basin_field.
 * When fast_only != 0, proposes a capture using pure Tsit5(4) and returns -1 on any miss or stall. */
static int32_t aim_basin_trace_ode(
    const aim_basin_field *fd,
    const double pt_in[3],
    double lat_tol,
    int fast_only,
    double *scratch,
    double *gmin_out,
    int *unlisted_out,
    int *missing_topology_out,
    int *captured_out,
    int *stationary_out,
    double stationary_xyz_out[3])
{
    const double *att_xyz = fd->attr_xyz, *att_cap = fd->attr_cap;
    if (gmin_out) *gmin_out = 1e30;
    if (missing_topology_out) *missing_topology_out = 0;
    if (captured_out) *captured_out = 0;
    if (stationary_out) *stationary_out = 0;
    if (stationary_xyz_out) memset(stationary_xyz_out, 0, 3 * sizeof(double));
    if (aim_basin_budget_spent(fd)) {
        /* the wall-clock budget of the integration is spent: no trace is run, every owner is unresolved */
        if (unlisted_out) *unlisted_out = 1;
        return -1;
    }
    if (!fast_only && fd->n_attr <= 1 && aim_basin_reach(fd) == 0.0) {
        if (captured_out) *captured_out = 1;
        return 0;
    }

    double cur[3] = {pt_in[0], pt_in[1], pt_in[2]};
    double ln_rho = 0.0, g[3] = {0.0, 0.0, 0.0};
    fd->log_density(fd->user, cur, scratch, &ln_rho, g);
    double gn = aim_hypot3(g[0], g[1], g[2]);
    if (gmin_out && isfinite(gn)) *gmin_out = gn;

    const int32_t max_ascent = (fd->ascent_max_steps > 0) ? fd->ascent_max_steps : AIM_ASCENT_STEPS;
    const int32_t max_stiff = (fd->stiff_max_steps > 0) ? fd->stiff_max_steps : AIM_STIFF_STEPS;
    const int32_t max_steps = fast_only ? 250 : max_ascent;

    aim_basin_ode_ctx ode_ctx;
    aim_basin_ode_setup(fd, pt_in, scratch, &ode_ctx);
    const aim_ode3_problem prob = {
        aim_basin_ode_jet,
        (ode_ctx.active_mirror_mask != 0u) ? aim_basin_ode_guard : NULL,
        &ode_ctx,
        1,
        1e-14
    };

    double h = 0.035;
    int32_t rej = 0, rleft = 0, rcnt = 0;
    int32_t legs_used = 0, stiff_used = 0;
    int stopped_at_cp = 0, stationary_endpoint = 0, unfinished = 0;
    double d_stop = 1e30;
    int32_t min_stop = 0;

    for (int32_t step = 0;; ++step) {
        double d1 = 1e30;
        int32_t min_a = 0;
        for (int32_t a = 0; a < fd->n_attr; ++a) {
            const double dx = cur[0] - att_xyz[3 * a + 0];
            const double dy = cur[1] - att_xyz[3 * a + 1];
            const double dz = cur[2] - att_xyz[3 * a + 2];
            const double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < d1) { d1 = d; min_a = a; }
        }
        if (d1 < att_cap[min_a]) {
            if (captured_out) *captured_out = 1;
            return min_a;
        }
        min_stop = min_a;
        d_stop = d1;
        if (step == 0 && d1 > 4.0)
            h = (lat_tol <= AIM_BRACKET_TOL) ? fmin(0.04 * d1, 16.0) : fmin(0.10 * d1, 64.0);

        if (!isfinite(ln_rho) || !isfinite(gn)) {
            if (fd->channels) unfinished = 1;
            else stopped_at_cp = 1;
            break;
        }
        if (!(gn > 1e-14)) {
            stopped_at_cp = 1;
            stationary_endpoint = 1;
            break;
        }

        int switch_stiff = (step >= max_steps) || (!fast_only && gn < 1e-3 && legs_used == 0);
        int32_t rc = AIM_ERR_CONVERGE;
        if (!switch_stiff) {
            double u[3] = {g[0] / gn, g[1] / gn, g[2] / gn};
            const int relaxed_probe = fast_only && lat_tol > AIM_BRACKET_TOL;
            const double near_cap = relaxed_probe ? 0.50 : 0.22;
            const double h_max = (d1 > 4.0)
                ? ((relaxed_probe ? (d1 > 16.0 ? 0.40 : 0.22) : 0.18) * d1)
                : ((0.35 * d1 < near_cap) ? (0.35 * d1) : near_cap);
            const double step_tol = (d1 > 4.0) ? (lat_tol * 0.25 * d1) : lat_tol;
            const double h_min = fmin(1e-5, 0.1 * h_max);
            const aim_ode3_ctrl ctrl = {
                step_tol,
                0.0,
                1.2,
                h_min,
                fmax(h_min, h_max),
                1e-14,
                1e-14,
                2.0,
                0,
                0,
                -1,
                0,
                0
            };
            double g_prev[3] = {g[0], g[1], g[2]};
            rc = aim_ode3_advance(
                &prob, &ctrl, pt_in, cur, &ln_rho, g, &gn, u, &h, &rej, &rleft, &rcnt, NULL, NULL, NULL);
            if (rc == AIM_OK) {
                aim_basin_project_active_mirrors(&ode_ctx, cur);
                if (gmin_out) aim_gradient_minimum(g_prev, g, gmin_out);
                continue;
            }
        }

        if (fast_only) return -1;
        gn = aim_hypot3(g[0], g[1], g[2]);
        if (isfinite(gn) && !(gn > 1e-14)) {
            stopped_at_cp = 1;
            stationary_endpoint = 1;
            break;
        }
        if (legs_used < 4 && stiff_used < max_stiff) {
            const int32_t st_rc = aim_basin_trace_stiff_tau(
                &ode_ctx, lat_tol, (legs_used + 1 < 4), max_stiff - stiff_used,
                cur, &ln_rho, g, &gn, gmin_out, &min_stop, &d_stop, captured_out, &stiff_used);
            ++legs_used;
            if (st_rc >= 0) return st_rc;
            if (st_rc == -2) {
                h = 0.02;
                rej = 0;
                continue;
            }
            if (st_rc == -1) { stopped_at_cp = 1; stationary_endpoint = 1; }
            else unfinished = 1;
            break;
        }
        unfinished = 1;
        break;
    }

    if (fast_only) return -1;

    if (fd->channels && stationary_endpoint && !aim_basin_stationary_gradient_ok(fd, cur, scratch)) {
        stationary_endpoint = 0;
        stopped_at_cp = 0;
        unfinished = 1;
    }
    if (stationary_out) *stationary_out = stationary_endpoint;
    if (stationary_endpoint && stationary_xyz_out) memcpy(stationary_xyz_out, cur, 3 * sizeof(double));

    if (d_stop > AIM_UNLISTED) {
        double top = 0.0, gtmp[3] = {0.0, 0.0, 0.0};
        fd->log_density(fd->user, cur, scratch, &top, gtmp);
        int maximum = isfinite(top) && top >= log(aim_unlisted_rho(fd));
        /* The neighbours lie along the principal curvatures, not along x, y, z: at a bond critical point whose bond runs diagonally to
         * the axes, the density falls along all three axes and the saddle would pass for a maximum. */
        double H[9], lam[3], V[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        if (maximum && aim_basin_eval_hessian_raw(fd, cur, scratch, H) == AIM_OK) aim_jacobi_sym(3, H, lam, V);
        for (int k = 0; k < 6 && maximum; ++k) {
            double x[3] = {cur[0], cur[1], cur[2]}, v = 0.0;
            for (int q = 0; q < 3; ++q) x[q] += ((k % 2) ? 0.05 : -0.05) * V[3 * q + k / 2];
            fd->log_density(fd->user, x, scratch, &v, gtmp);
            maximum = isfinite(v) && (v < top);
        }
        if (maximum) {
            if (unlisted_out) *unlisted_out |= AIM_ASCENT_UNLISTED;
            if (missing_topology_out) *missing_topology_out = 1;
            return aim_nearest_attractor(fd, pt_in, NULL);
        }
    }
    if (stopped_at_cp) {
        double lam[3], V[9];
        aim_log_hessian(fd, cur, scratch, lam, V);
        int concave = lam[0] < 0.0 && lam[1] < 0.0 && lam[2] < 0.0;
        if (concave && isfinite(ln_rho) && ln_rho >= log(aim_unlisted_rho(fd))) {
            if (unlisted_out) *unlisted_out |= (d_stop > AIM_UNLISTED) ? AIM_ASCENT_UNLISTED : AIM_ASCENT_STATIONARY_MAXIMUM;
            if (d_stop > AIM_UNLISTED) {
                if (missing_topology_out) *missing_topology_out = 1;
                return aim_nearest_attractor(fd, pt_in, NULL);
            }
        }
        return min_stop;
    }
    if (unfinished && unlisted_out) *unlisted_out |= AIM_ASCENT_UNFINISHED;
    return min_stop;
}

/* Adaptive 5th-order Tsit5(4) + stiffly-accurate Rodas5P steepest-ascent basin owner
 * with mirror plane stage guards and scale-proportional vacuum tail acceleration. */
AIM_INTERNAL int32_t aim_basin_owner(
    const aim_basin_field *fd,
    const double pt_in[3],
    double lat_tol,
    double *scratch,
    double *gmin_out, /* may be NULL: the smallest |grad ln rho| met on the way */
    int *unlisted_out,
    int *captured_out)
{
    return aim_basin_trace_ode(fd, pt_in, lat_tol, 0, scratch, gmin_out, unlisted_out, NULL,
                               captured_out, NULL, NULL);
}

/* Strict field ownership has no nearest-attractor fallback. A genuine capture names an owner. An exact, non-degenerate
 * stationary saddle or minimum is a resolved measure-zero point with no volume owner; every other uncaptured endpoint is
 * unresolved. */
static int32_t aim_basin_owner_channels(const aim_basin_field *fd, const double pt[3], double lat_tol,
                                         double *scratch, double *gmin_out, int *resolved_out, int *boundary_out,
                                         int *missing_topology_out)
{
    int unlisted = 0, captured = 0, stationary = 0;
    if (resolved_out) *resolved_out = 0;
    if (boundary_out) *boundary_out = 0;
    if (missing_topology_out) *missing_topology_out = 0;
    double stationary_xyz[3];
    const int32_t owner = aim_basin_trace_ode(fd, pt, lat_tol, 0, scratch, gmin_out,
                                               &unlisted, missing_topology_out, &captured, &stationary, stationary_xyz);
    if (captured && !unlisted && owner >= 0 && owner < fd->n_attr) {
        if (resolved_out) *resolved_out = 1;
        return owner;
    }
    if (stationary && !unlisted && fd->log_hessian &&
        aim_basin_stationary_gradient_ok(fd, stationary_xyz, scratch)) {
        double H[9], lambda[3], vectors[9];
        if (aim_basin_eval_hessian_raw(fd, stationary_xyz, scratch, H) == AIM_OK) {
            aim_jacobi_sym(3, H, lambda, vectors);
            if (aim_all_finite(lambda, 3)) {
                double scale = fmax(fabs(lambda[0]), fmax(fabs(lambda[1]), fabs(lambda[2])));
                double floor = 1e-10 * scale;
                double lo = fmin(lambda[0], fmin(lambda[1], lambda[2]));
                double hi = fmax(lambda[0], fmax(lambda[1], lambda[2]));
                const int nondegenerate_minimum = scale > 0.0 && lo > floor;
                const int nondegenerate_saddle = scale > 0.0 && lo < -floor && hi > floor;
                if (nondegenerate_minimum || nondegenerate_saddle) {
                    if (resolved_out) *resolved_out = 1;
                    if (boundary_out) *boundary_out = 1;
                    return -1;
                }
            }
        }
    }
    return owner;
}

/* ---- capture radii ---- */
#define AIM_CAPTURE_MIN   1e-5
#define AIM_CAPTURE_REACH 6.0 /* bohr: attractors towards which a ball is also sampled */
#define AIM_CAPTURE_TOL   3e-7 /* lateral ascent tolerance for checking a capture ball, bohr */

static int aim_capture_sample(const aim_basin_field *fd, const double *cap, double *tmp, int32_t a, double r,
                                const double u[3], double *scratch)
{
    aim_basin_field f = *fd;
    memcpy(tmp, cap, (size_t)fd->n_attr * sizeof(double));
    tmp[a] = 0.125 * r;
    f.attr_cap = tmp;
    const double *c = &fd->attr_xyz[3 * a];
    double x[3] = {c[0] + r * u[0], c[1] + r * u[1], c[2] + r * u[2]};
    /* an ascent that ends on a maximum the list lacks does not end on the ball's attractor, whoever it is given to */
    int unlisted = 0;
    int32_t owner = aim_basin_owner(&f, x, AIM_CAPTURE_TOL, scratch, NULL, &unlisted, NULL);
    return owner == a && !unlisted;
}

/* axes: the eigenvectors of the Hessian of ln rho at the maximum. Critical points born from it lie along the softest
 * of them. */
static int aim_capture_ball(const aim_basin_field *fd, const double *cap, double *tmp, int32_t a, double r,
                              const double axes[9], double *scratch)
{
    for (int i = -1; i <= 1; ++i) {
        for (int j = -1; j <= 1; ++j) {
            for (int k = -1; k <= 1; ++k) {
                if (!i && !j && !k) continue;
                double n = sqrt((double)(i * i + j * j + k * k)), u[3] = {i / n, j / n, k / n};
                if (!aim_capture_sample(fd, cap, tmp, a, r, u, scratch)) return 0;
            }
        }
    }
    for (int k = 0; k < 6; ++k) {
        double s = (k % 2) ? -1.0 : 1.0, v[3] = {s * axes[k / 2], s * axes[3 + k / 2], s * axes[6 + k / 2]};
        if (!aim_capture_sample(fd, cap, tmp, a, r, v, scratch)) return 0;
    }
    for (int32_t b = 0; b < fd->n_attr; ++b) {
        if (b == a) continue;
        double u[3], d2 = 0.0;
        for (int q = 0; q < 3; ++q) {
            u[q] = fd->attr_xyz[3 * b + q] - fd->attr_xyz[3 * a + q];
            d2 += u[q] * u[q];
        }
        if (!(d2 > 0.0) || d2 > AIM_CAPTURE_REACH * AIM_CAPTURE_REACH) continue;
        for (int sign = 0; sign < 2; ++sign) {
            double s = (sign ? -1.0 : 1.0) / sqrt(d2), v[3] = {s * u[0], s * u[1], s * u[2]};
            if (!aim_capture_sample(fd, cap, tmp, a, r, v, scratch)) return 0;
        }
    }
    return 1;
}

/* A listed attractor has to be a maximum: Newton iteration on grad ln rho from it must stay where the Hessian is
 * negative definite and come to rest within half the capture radius. top receives the maximum (the listed point
 * where there is none) and axes the eigenvectors of the Hessian there. */
static int aim_listed_maximum(const aim_basin_field *fd, int32_t a, double radius, double *scratch, double top[3],
                                double axes[9])
{
    const double *p = &fd->attr_xyz[3 * a];
    double x[3] = {p[0], p[1], p[2]}, lam[3];
    int found = 0;
    for (int it = 0; it < 40 && !found; ++it) {
        double ln, g[3], c[3], e[3], step[3];
        fd->log_density(fd->user, x, scratch, &ln, g);
        aim_log_hessian(fd, x, scratch, lam, axes);
        if (!(lam[0] < 0.0 && lam[1] < 0.0 && lam[2] < 0.0)) break;
        aim_eigen_parts(g, axes, c);
        for (int i = 0; i < 3; ++i) e[i] = -c[i] / lam[i];
        aim_eigen_vector(axes, e, step);
        double len = sqrt(step[0] * step[0] + step[1] * step[1] + step[2] * step[2]), d2 = 0.0;
        for (int q = 0; q < 3; ++q) {
            x[q] += step[q];
            d2 += (x[q] - p[q]) * (x[q] - p[q]);
        }
        if (!(d2 <= radius * radius)) break; /* leaves the ball (or is not a number) */
        found = len <= 1e-6 * radius;
    }
    for (int q = 0; q < 3; ++q) top[q] = found ? x[q] : p[q];
    if (!found) aim_log_hessian(fd, p, scratch, lam, axes);
    return found;
}

/* ---- the growth of a capture ball ----
 * Along an ascent dx/ds = grad rho / |grad rho|, the distance to attractor A changes as d|x - A|/ds = u . grad rho / |grad rho| with u the
 * outward direction. In a ball where that is negative at every point off A, the distance only falls: an ascent that enters the ball stays in
 * it and ends at A, and may be stopped there with the same owner. The ball that passed the ascents of aim_capture_ball is grown shell by
 * shell, by AIM_TRAP_STEP, while u . grad ln rho <= -AIM_TRAP_COS |grad ln rho| holds at every direction of the shell, and stops one shell
 * short of the last that passed. The margin of the cosine covers the field between the samples; it is a test at points and no proof. The
 * criterion needs no list of the other attractors: a ball that holds another maximum fails it. */
#define AIM_TRAP_COS 0.35
#define AIM_TRAP_DIRS 194
#define AIM_TRAP_STEP 1.12
#define AIM_TRAP_REACH 0.75 /* of the distance to the nearest attractor */
static double aim_trap_radius(const aim_basin_field *fd, int32_t a, double cap, double *scratch)
{
    const double *c = &fd->attr_xyz[3 * a];
    double nn = 1e30;
    for (int32_t b = 0; b < fd->n_attr; ++b) {
        if (b == a) continue;
        const double d = aim_hypot3(fd->attr_xyz[3 * b] - c[0], fd->attr_xyz[3 * b + 1] - c[1], fd->attr_xyz[3 * b + 2] - c[2]);
        if (d < nn) nn = d;
    }
    double good = cap;
    for (double r = cap * AIM_TRAP_STEP; r < AIM_TRAP_REACH * nn; r *= AIM_TRAP_STEP) {
        for (int i = 0; i < AIM_TRAP_DIRS; ++i) { /* golden-section spiral, turned from shell to shell by its radius */
            const double z = 1.0 - (2.0 * i + 1.0) / AIM_TRAP_DIRS, q = sqrt(1.0 - z * z), f = 2.399963229728653 * i + 7.0 * r;
            const double u[3] = {q * cos(f), q * sin(f), z};
            const double x[3] = {c[0] + r * u[0], c[1] + r * u[1], c[2] + r * u[2]};
            double ln, g[3];
            fd->log_density(fd->user, x, scratch, &ln, g);
            if (!(u[0] * g[0] + u[1] * g[1] + u[2] * g[2] <= -AIM_TRAP_COS * aim_hypot3(g[0], g[1], g[2]))) return fmax(cap, good / AIM_TRAP_STEP);
        }
        good = r;
    }
    return fmax(cap, good / AIM_TRAP_STEP);
}

AIM_INTERNAL int32_t aim_basin_fit_capture(const aim_basin_field *fd, double *cap)
{
    double *scratch = (double *)malloc((size_t)fd->n_scratch * sizeof(double));
    double *tmp = (double *)malloc((size_t)fd->n_attr * sizeof(double));
    double *top = (double *)malloc(4u * (size_t)fd->n_attr * sizeof(double));
    double *grown = top ? top + 3u * (size_t)fd->n_attr : NULL;
    if (!scratch || !tmp || !top) {
        free(scratch);
        free(tmp);
        free(top);
        return AIM_ERR_NOMEM;
    }
    int32_t bad = 0;
    for (int32_t a = 0; a < fd->n_attr; ++a) {
        double r = cap[a], axes[9];
        int maximum = aim_listed_maximum(fd, a, 0.5 * r, scratch, &top[3 * a], axes);
        for (int32_t b = 0; b < a && maximum; ++b) { /* two entries for one maximum would split its basin at random */
            double d2 = 0.0;
            for (int q = 0; q < 3; ++q) d2 += (top[3 * a + q] - top[3 * b + q]) * (top[3 * a + q] - top[3 * b + q]);
            if (d2 < 1e-12) maximum = 0;
        }
        if (fd->n_attr <= 1) { /* nothing to separate it from */
            if (!maximum) ++bad;
            continue;
        }
        int ok = aim_capture_ball(fd, cap, tmp, a, r, axes, scratch), reduced = 0;
        while (!ok && 0.25 * r >= AIM_CAPTURE_MIN) {
            r *= 0.25;
            reduced = 1;
            ok = aim_capture_ball(fd, cap, tmp, a, r, axes, scratch);
        }
        if (!ok || !maximum) ++bad;
        if (reduced) cap[a] = 0.25 * r;
        grown[a] = (ok && maximum && !reduced) ? aim_trap_radius(fd, a, cap[a], scratch) : cap[a];
    }
    /* after the loop: the ball of each attractor is tested against the small balls of the others */
    if (fd->n_attr > 1) memcpy(cap, grown, (size_t)fd->n_attr * sizeof(double));
    free(scratch);
    free(tmp);
    free(top);
    return bad;
}

/* Fast Tsit5(4) trace proposes a basin owner when only the capture endpoint is used.
 * Return -1 if the trace never reaches a capture ball. */
static int32_t aim_basin_owner_fast(const aim_basin_field *fd, const double start[3], double lat_tol,
                                      double *scratch)
{
    return aim_basin_trace_ode(fd, start, lat_tol, 1, scratch, NULL, NULL, NULL, NULL, NULL, NULL);
}

/* ---- counters (1.12.0): off unless a test or a measurement turns them on; plain integers for a serial context ---- */
static int     aim_stats_flag = 0;
static int64_t aim_stats_value[AIM_STAT_COUNT];

AIM_INTERNAL void aim_basin_stats_enable(int on) { aim_stats_flag = on; }
AIM_INTERNAL int  aim_basin_stats_on(void)
{
    /* the other accessors are for the tests; naming them here keeps the hosted copy, which makes them static, from
     * reporting them as unused */
    (void)aim_basin_stats_enable;
    (void)aim_basin_stats_reset;
    (void)aim_basin_stats_get;
    return aim_stats_flag;
}
AIM_INTERNAL void aim_basin_stats_reset(void) { memset(aim_stats_value, 0, sizeof(aim_stats_value)); }
AIM_INTERNAL void aim_basin_stats_add(int which, int64_t n)
{
    if (aim_stats_flag && which >= 0 && which < AIM_STAT_COUNT) aim_stats_value[which] += n;
}
AIM_INTERNAL int64_t aim_basin_stats_get(int which)
{
    return which >= 0 && which < AIM_STAT_COUNT ? aim_stats_value[which] : 0;
}

/* ---- another unit of length ---- */
struct aim_basin_view {
    aim_basin_field        f;  /* what the integrator sees */
    struct aim_basin_view *guide_view; /* the guide of the field in the same unit (NULL without one) */
    const aim_basin_field *in; /* the field in bohr */
    double                   unit;
    double                   mirror_point[3];
    aim_basin_channel_field channels;
    double                  *data; /* attractors, radii, centers: in the same allocation, after the structure */
};

static void aim_view_log_density(const void *user, const double x[3], double *scratch, double *ln_rho, double g[3])
{
    const aim_basin_view *v = (const aim_basin_view *)user;
    double y[3] = {v->unit * x[0], v->unit * x[1], v->unit * x[2]};
    v->in->log_density(v->in->user, y, scratch, ln_rho, g);
    *ln_rho += 3.0 * log(v->unit);
    for (int q = 0; q < 3; ++q) g[q] *= v->unit;
}

static int32_t aim_view_log_hessian(const void *user, const double x[3], double *scratch, double H[9])
{
    const aim_basin_view *v = (const aim_basin_view *)user;
    double y[3] = {v->unit * x[0], v->unit * x[1], v->unit * x[2]};
    if (!v->in->log_hessian || v->in->log_hessian(v->in->user, y, scratch, H) != AIM_OK) return AIM_ERR_RANGE;
    for (int q = 0; q < 9; ++q) H[q] *= v->unit * v->unit;
    return AIM_OK;
}

static double aim_view_density(const void *user, const double x[3], double *scratch)
{
    const aim_basin_view *v = (const aim_basin_view *)user;
    double y[3] = {v->unit * x[0], v->unit * x[1], v->unit * x[2]};
    return v->unit * v->unit * v->unit * v->in->density(v->in->user, y, scratch);
}

static void aim_view_sample(const void *user, const double x[3], double *scratch, double out4[4])
{
    const aim_basin_view *v = (const aim_basin_view *)user;
    double y[3] = {v->unit * x[0], v->unit * x[1], v->unit * x[2]};
    v->in->sample(v->in->user, y, scratch, out4);
    for (int q = 0; q < 4; ++q) out4[q] *= v->unit * v->unit * v->unit;
}

static int32_t aim_view_channel_workspace_create(const void *shared, void **workspace_out)
{
    const aim_basin_view *v = (const aim_basin_view *)shared;
    const aim_basin_channel_field *in = v->in->channels;
    *workspace_out = NULL;
    if (!in || !in->workspace_create) return AIM_OK;
    return in->workspace_create(in->shared, workspace_out);
}

static void aim_view_channel_workspace_destroy(const void *shared, void *workspace)
{
    const aim_basin_view *v = (const aim_basin_view *)shared;
    const aim_basin_channel_field *in = v->in->channels;
    if (in && in->workspace_create && in->workspace_destroy) in->workspace_destroy(in->shared, workspace);
}

static void aim_view_channel_workspace_worker_id(const void *shared, void *workspace, int32_t worker_id)
{
    const aim_basin_view *v = (const aim_basin_view *)shared;
    const aim_basin_channel_field *in = v->in->channels;
    if (in && in->workspace_worker_id) in->workspace_worker_id(in->shared, workspace, worker_id);
}

static void aim_view_channel_workspace_work(
    const void *shared, const void *workspace, aim_basin_channel_work *work_out)
{
    const aim_basin_view *v = (const aim_basin_view *)shared;
    const aim_basin_channel_field *in = v->in->channels;
    if (in && in->workspace_work) in->workspace_work(in->shared, workspace, work_out);
    else if (work_out) memset(work_out, 0, sizeof(*work_out));
}

static int32_t aim_view_channels_sample(const void *shared, void *workspace, const double x[3],
                                        double values[AIM_BASIN_MAX_CHANNELS], double *rho_out)
{
    const aim_basin_view *v = (const aim_basin_view *)shared;
    const aim_basin_channel_field *in = v->in->channels;
    if (!in || !in->sample || in->n_channels <= 0 || in->n_channels > AIM_BASIN_MAX_CHANNELS) return AIM_ERR_ARG;
    double y[3] = {v->unit * x[0], v->unit * x[1], v->unit * x[2]};
    const int32_t rc = in->sample(in->shared, workspace, y, values, rho_out);
    if (rc != AIM_OK) return rc;
    const double jacobian = v->unit * v->unit * v->unit;
    *rho_out *= jacobian;
    for (int32_t ch = 0; ch < in->n_channels; ++ch) values[ch] *= jacobian;
    return AIM_OK;
}

static int32_t aim_view_channels_sample_owner(const void *shared, void *workspace, int32_t owner,
                                              const double x[3],
                                              double values[AIM_BASIN_MAX_CHANNELS], double *rho_out)
{
    const aim_basin_view *v = (const aim_basin_view *)shared;
    const aim_basin_channel_field *in = v->in->channels;
    if (!in || !in->sample_owner || in->n_channels <= 0 || in->n_channels > AIM_BASIN_MAX_CHANNELS)
        return AIM_ERR_ARG;
    double y[3] = {v->unit * x[0], v->unit * x[1], v->unit * x[2]};
    const int32_t rc = in->sample_owner(in->shared, workspace, owner, y, values, rho_out);
    if (rc != AIM_OK) return rc;
    const double jacobian = v->unit * v->unit * v->unit;
    *rho_out *= jacobian;
    for (int32_t ch = 0; ch < in->n_channels; ++ch) values[ch] *= jacobian;
    return AIM_OK;
}

static void aim_view_channels_panel_progress(
    const void *shared, void *workspace, int32_t target, int32_t panel_depth,
    int32_t disposition, double density_error, double density_budget,
    const double *channel_errors, const double *channel_budgets)
{
    const aim_basin_view *v = (const aim_basin_view *)shared;
    const aim_basin_channel_field *in = v->in->channels;
    /* Samples already carry the view's Jacobian, so panel errors and budgets are in caller units. */
    if (in && in->panel_progress)
        in->panel_progress(in->shared, workspace, target, panel_depth, disposition,
                           density_error, density_budget, channel_errors, channel_budgets);
}

AIM_INTERNAL aim_basin_view *aim_basin_view_create(const aim_basin_field *fd, double unit)
{
    size_t na = (size_t)fd->n_attr, nc = (size_t)fd->n_center;
    aim_basin_view *v = (aim_basin_view *)malloc(sizeof(*v) + (4 * na + 3 * nc) * sizeof(double));
    if (!v) return NULL;
    v->in = fd;
    v->unit = unit;
    v->f = *fd;
    v->guide_view = NULL;
    v->f.surfaces = NULL; /* they are in bohr */
    if (fd->guide) {
        /* the guide is in the same unit of length as its field: its own view */
        v->guide_view = aim_basin_view_create(fd->guide, unit);
        if (!v->guide_view) { free(v); return NULL; }
        v->f.guide = &v->guide_view->f;
    }
    v->data = (double *)(v + 1);
    double *attr = v->data, *cap = attr + 3 * na, *center = cap + na;
    for (size_t k = 0; k < 3 * na; ++k) attr[k] = fd->attr_xyz[k] / unit;
    for (size_t k = 0; k < na; ++k) cap[k] = fd->attr_cap[k] / unit;
    for (size_t k = 0; k < 3 * nc; ++k) center[k] = fd->center_xyz[k] / unit;
    v->f.user = v;
    v->f.log_density = aim_view_log_density;
    v->f.log_hessian = fd->log_hessian ? aim_view_log_hessian : NULL;
    v->f.density = aim_view_density;
    v->f.sample = aim_view_sample;
    if (fd->channels) {
        v->channels = *fd->channels;
        v->channels.shared = v;
        v->channels.workspace_create = aim_view_channel_workspace_create;
        v->channels.workspace_destroy = aim_view_channel_workspace_destroy;
        v->channels.workspace_worker_id = fd->channels->workspace_worker_id
            ? aim_view_channel_workspace_worker_id : NULL;
        v->channels.sample = aim_view_channels_sample;
        v->channels.sample_owner = fd->channels->sample_owner ? aim_view_channels_sample_owner : NULL;
        v->channels.workspace_work = fd->channels->workspace_work ? aim_view_channel_workspace_work : NULL;
        v->channels.panel_progress = fd->channels->panel_progress ? aim_view_channels_panel_progress : NULL;
        v->f.channels = &v->channels;
    }
    v->f.attr_xyz = attr;
    v->f.attr_cap = cap;
    v->f.center_xyz = nc ? center : NULL;
    v->f.ray_far_min = fd->ray_far_min / unit;
    v->f.origin_Z = fd->origin_Z * unit;
    v->f.origin_zeta = fd->origin_zeta * unit * unit;
    for (int q = 0; q < 3; ++q) v->f.origin[q] = fd->origin[q] / unit;
    if (fd->n_mirror > 0) {
        for (int q = 0; q < 3; ++q) v->mirror_point[q] = fd->mirror_point[q] / unit;
        v->f.mirror_point = v->mirror_point;
    }
    v->f.unit = unit;
    return v;
}

AIM_INTERNAL void aim_basin_view_destroy(aim_basin_view *v)
{
    if (v) aim_basin_view_destroy(v->guide_view);
    free(v);
}

AIM_INTERNAL const aim_basin_field *aim_basin_view_field(const aim_basin_view *v)
{
    return &v->f;
}

/* ---- all segments of one ray that lie in the basin ----
 * Ownership is probed outwards: 0.3 bohr steps to 8 bohr, then steps of 30 percent of r, shortened to 30 percent
 * of the distance to any centre more than 6 bohr from the origin (at least 0.3 bohr). With BIE probing goes on to
 * AIM_RAY_FAR, and a ray still inside there is inside to infinity: that far out the steepest-ascent partition
 * depends on the direction only. Without BIE probing ends past every centre once the density is negligible, and a
 * ray still inside ends there: nothing is claimed beyond the last point whose owner is known. */
/* The segment finder of one ray: the crossings of the ray's own basin.
 *
 * Ownership is sampled along the ray and every change between two samples is bisected. Two things hide between
 * samples. A sheet of our basin can separate two foreign basins that meet no interatomic surface of their own:
 * intervals between two different foreign owners are therefore bisected too, until a hidden sheet could hold no
 * more than AIM_RAY_SHEET electrons per steradian. And a ray can dip through a surface and back between two
 * samples with one owner: each ascent reports the smallest |grad ln rho| it met, which falls to zero on an
 * interatomic surface (its ascent ends at a critical point), so a local minimum of it along the ray is followed
 * down until the owner changes or the minimum is seen to stay away from zero.
 *
 * Samples are ascended at AIM_PROBE_TOL, which can put a point close to a surface into the wrong basin. Every
 * sample on either side of a change of owner is therefore ascended again at AIM_BOUNDARY_TOL, and so is every
 * point placed by bisection; an owner that changes on confirmation reopens the intervals on both of its sides. A
 * crossing is recorded only between two such confirmed points (a coarse owner kept as the end of a bracket once moved
 * a crossing of a ray of ethane by 2.2e-3 bohr). */
#define AIM_RAY_NPROBE 512
#define AIM_RAY_NLIST  (4 * AIM_RAY_NPROBE) /* the probes of the scan and those placed between them */
#define AIM_RAY_NCROSS (2 * AIM_RAY_NSEG)
#define AIM_RAY_DIP    0.7 /* minima of |grad ln rho| below this are followed */
#define AIM_RAY_COMPLEMENT_CHECK_CAP 512 /* extra strict probes per ray; exhaustion refuses convergence */

typedef struct aim_probe {
    double  r;
    double  g;     /* smallest |grad ln rho| on the ascent from r */
    int32_t owner;
    int32_t fine;  /* the ascent ran at AIM_BOUNDARY_TOL with Tsit5(4) + Rodas5P */
    int     captured; /* terminal capture, rather than the fallback owner */
    int     stationary; /* strict field mode: verified stationary saddle boundary */
} aim_probe;

typedef struct aim_ray_hint {
    double theta;
    aim_crossing crossing;
} aim_ray_hint;

typedef struct aim_ray_scan {
    const aim_basin_field *fd;
    const double    *dir;
    double          *scratch;
    int              overflow;
    int              unlisted; /* some ascent ended on a maximum that is not in the list */
    int              ownership_unresolved;
    int              strict_channels;
    int              missing_topology;
    int              complement_limit;
    int              complement_checks;
    int              complement_pockets;
    int32_t          probe_stage;
    int64_t          owner_probe_calls[AIM_RAY_PROBE_STAGE_COUNT];
    int64_t          owner_probe_failures[AIM_RAY_PROBE_STAGE_COUNT];
    int              n;        /* probes in p, in order of r */
    int              cap;      /* allocated probe capacity (4 * nprobe) */
    int              nprobe;   /* coarse scan probe cap */
    aim_probe       *p;
} aim_ray_scan;

static void aim_ray_scan_copy_work(const aim_ray_scan *s, aim_ray_work *work_out)
{
    if (!s || !work_out) return;
    for (int32_t stage = 0; stage < AIM_RAY_PROBE_STAGE_COUNT; ++stage) {
        work_out->n_owner_probe_calls[stage] = s->owner_probe_calls[stage];
        work_out->n_owner_probe_failures[stage] = s->owner_probe_failures[stage];
    }
}

static aim_probe aim_ray_probe(aim_ray_scan *s, double r, double lat_tol)
{
    const double *ctr = s->fd->origin;
    double pt[3] = {ctr[0] + r * s->dir[0], ctr[1] + r * s->dir[1], ctr[2] + r * s->dir[2]};
    aim_probe p;
    p.r = r;
    aim_basin_stats_add(AIM_STAT_PROBES, 1);
    p.stationary = 0;
    if (s->strict_channels) {
        int resolved = 0, missing_topology = 0;
        const double use_tol = lat_tol > AIM_BOUNDARY_TOL ? lat_tol : AIM_BOUNDARY_TOL;
        if (s->probe_stage >= 0 && s->probe_stage < AIM_RAY_PROBE_STAGE_COUNT)
            ++s->owner_probe_calls[s->probe_stage];
        p.owner = aim_basin_owner_channels(s->fd, pt, use_tol, s->scratch,
                                            &p.g, &resolved, &p.stationary, &missing_topology);
        if (!resolved && use_tol > AIM_BOUNDARY_TOL) {
            p.stationary = 0;
            missing_topology = 0;
            p.owner = aim_basin_owner_channels(s->fd, pt, AIM_BOUNDARY_TOL, s->scratch,
                                                &p.g, &resolved, &p.stationary, &missing_topology);
        }
        if (missing_topology) s->missing_topology = 1;
        p.captured = resolved;
        if (!resolved) {
            if (s->probe_stage >= 0 && s->probe_stage < AIM_RAY_PROBE_STAGE_COUNT)
                ++s->owner_probe_failures[s->probe_stage];
            s->ownership_unresolved = 1;
            s->unlisted = 1;
        }
        p.fine = (lat_tol <= AIM_BOUNDARY_TOL);
    } else {
        p.owner = aim_basin_owner(s->fd, pt, lat_tol, s->scratch, &p.g, &s->unlisted, &p.captured);
        p.fine = lat_tol <= AIM_BOUNDARY_TOL;
    }
    return p;
}

/* puts q into the list in order of r; 0 when the list is full */
static int aim_ray_insert(aim_ray_scan *s, aim_probe q)
{
    if (s->n >= s->cap) {
        s->overflow = 1;
        return 0;
    }
    int i = s->n;
    while (i > 0 && s->p[i - 1].r > q.r) {
        s->p[i] = s->p[i - 1];
        --i;
    }
    s->p[i] = q;
    ++s->n;
    return 1;
}

/* rho r^2: electrons per steradian and bohr */
static double aim_ray_density(const aim_ray_scan *s, double r)
{
    const double *ctr = s->fd->origin;
    double pt[3] = {ctr[0] + r * s->dir[0], ctr[1] + r * s->dir[1], ctr[2] + r * s->dir[2]};
    return s->fd->density(s->fd->user, pt, s->scratch) * r * r;
}

static double aim_ray_density_max(const aim_ray_scan *s, double a, double m, double b)
{
    double fa = aim_ray_density(s, a), fm = aim_ray_density(s, m), fb = aim_ray_density(s, b);
    double f = fa > fm ? fa : fm;
    return f > fb ? f : fb;
}

static double aim_ray_bracket_width(double radius)
{
    return 2e-8 * (1.0 + radius * radius / 16.0);
}

/* The two previous crossings predict the intersection with a local line
 * in polar coordinates. With no usable history, use the attractor bisector. */
static double aim_ray_predict(const aim_ray_scan *s, double theta, const aim_ray_hint hint[2],
                                int32_t neighbor, double *pad)
{
    double dt = theta - hint[0].theta, span = hint[0].theta - hint[1].theta;
    if (hint[0].crossing.r > 0.0 && hint[1].crossing.r > 0.0 &&
        hint[0].crossing.neighbor == neighbor && hint[1].crossing.neighbor == neighbor &&
        fabs(dt) < 0.15 && fabs(span) > 1e-6 && fabs(span) < 0.15) {
        double inv_r = (sin(span + dt) / hint[0].crossing.r - sin(dt) / hint[1].crossing.r) / sin(span);
        if (!(inv_r > 0.0)) return 0.0;
        double radius = 1.0 / inv_r;
        *pad = fmin(*pad, fmax(8.0 * aim_ray_bracket_width(radius), 0.5 * radius * fabs(dt * (dt + span))));
        return radius;
    }
    const double *other = &s->fd->attr_xyz[3 * neighbor];
    double d2 = 0.0, projected = 0.0;
    for (int k = 0; k < 3; ++k) {
        double d = other[k] - s->fd->origin[k];
        d2 += d * d;
        projected += d * s->dir[k];
    }
    return projected > 0.0 ? 0.5 * d2 / projected : 0.0;
}

/* A change in either direction or a third owner contributes evidence to
 * the general crossing search. Same-owner endpoints leave it as it was. */
static int aim_ray_check_bracket(aim_ray_scan *s, aim_probe lo, aim_probe hi, double a, double b,
                                  int require_capture)
{
    aim_probe left = a == lo.r ? lo : aim_ray_probe(s, a, AIM_BOUNDARY_TOL);
    aim_probe right = b == hi.r ? hi : aim_ray_probe(s, b, AIM_BOUNDARY_TOL);
    if (require_capture && (!left.captured || !right.captured)) return 0;
    if (left.owner == right.owner && (left.owner == lo.owner || left.owner == hi.owner)) return 0;
    if (a > lo.r) aim_ray_insert(s, left);
    if (b < hi.r) aim_ray_insert(s, right);
    return 1;
}

static int aim_ray_only_change(const aim_ray_scan *s)
{
    int change = -1;
    for (int i = 0; i + 1 < s->n; ++i) {
        if (s->p[i].owner == s->p[i + 1].owner) continue;
        if (change >= 0) return -1;
        change = i;
    }
    return change;
}

/* Try a tighter bracket on a ray with one observed exit. Keep all existing
 * probes, including those placed by the transverse-gradient and dip
 * searches. The prediction and the looser ascents only propose radii. */
static void aim_ray_narrow(aim_ray_scan *s, double theta, const aim_ray_hint hint[2])
{
    int change = aim_ray_only_change(s);
    if (change < 0 || s->n > s->cap - 2 || s->unlisted) return;
    aim_probe lo = s->p[change], hi = s->p[change + 1];
    int32_t neighbor = hi.owner;
    if (lo.owner != s->fd->target || neighbor < 0 || neighbor >= s->fd->n_attr) return;

    double width = hi.r - lo.r, pad = 0.04 * width;
    double radius = aim_ray_predict(s, theta, hint, neighbor, &pad);
    if (pad > aim_ray_bracket_width(lo.r) && lo.r < radius - pad && radius + pad < hi.r &&
        aim_ray_check_bracket(s, lo, hi, radius - pad, radius + pad, 0)) return;

    double a = lo.r, b = hi.r, scout_width = 1000.0 * aim_ray_bracket_width(lo.r);
    if (width <= 16.0 * scout_width || s->unlisted) return;
    /* Do the early bisections with a looser ascent, then recheck both
     * sides of an expanded bracket at the final tolerance. */
    while (b - a > scout_width) {
        double mid = 0.5 * (a + b);
        aim_probe p = aim_ray_probe(s, mid, AIM_BRACKET_TOL);
        if (p.owner == lo.owner) a = mid;
        else if (p.owner == hi.owner) b = mid;
        else {
            p = aim_ray_probe(s, mid, AIM_BOUNDARY_TOL);
            if (p.owner != lo.owner && p.owner != hi.owner) aim_ray_insert(s, p);
            return;
        }
    }
    aim_ray_check_bracket(s, lo, hi, fmax(lo.r, a - scout_width), fmin(hi.r, b + scout_width), 0);
}

/* The guide (1.12.0): an optional cheap approximation of the density (the multipole approximate density). The interval (lo, hi) holds one
 * change of owner. The bisection runs on the guide with the same midpoints that the exact bisection would use, down to
 * a width at which the guide is trusted; the exact density then checks the two ends of that interval with the fine
 * ascent, and only if they are lo's owner and hi's owner are they entered as probes, so that the exact bisection goes
 * on inside the interval as it would have gone on without a guide. A guide that is wrong near the surface fails the
 * check and costs those ascents and nothing else: no probe is entered and nothing of the ray changes. The widths are
 * tried from the finest, the first that holds is used; one step to the neighboring interval of the same width is
 * allowed when the check shows the surface just outside. */
#define AIM_GUIDE_WIDTH0 5e-4 /* bohr, scaled with the bracket width at the radius: the finest interval tried */
#define AIM_GUIDE_TRIES  3    /* widths tried: x1, x8, x64 */
static int aim_ray_guide_bracket(aim_ray_scan *s, aim_probe lo, aim_probe hi)
{
    const aim_basin_field *g = s->fd->guide;
    if (!g || s->unlisted || s->n > s->cap - 2) return 0;
    const double scale = 1.0 + lo.r * lo.r / 16.0;
    double ia[80], ib[80];
    int depth = 0;
    double a = lo.r, b = hi.r;
    double stop = AIM_GUIDE_WIDTH0 * scale;
    ia[0] = a; ib[0] = b;
    /* the guide's bisection, kept at every level */
    while (b - a > stop && depth < 78) {
        double mid = 0.5 * (a + b), x[3];
        for (int q = 0; q < 3; ++q) x[q] = s->fd->origin[q] + mid * s->dir[q];
        int32_t owner = aim_basin_owner_fast(g, x, AIM_BRACKET_TOL, s->scratch);
        if (owner == lo.owner) a = mid;
        else if (owner == hi.owner) b = mid;
        else return 0;
        ++depth;
        ia[depth] = a; ib[depth] = b;
    }
    if (depth == 0) return 0;
    int tried = 0;
    for (int t = 0, d = depth; t < AIM_GUIDE_TRIES && d >= 1; ++t, d -= 3) {
        double c = ia[d], e = ib[d], w = e - c;
        if (8.0 * w > hi.r - lo.r) break; /* too little would be saved */
        aim_probe lp = c == lo.r ? lo : aim_ray_probe(s, c, AIM_BOUNDARY_TOL), rp = hi;
        int have_rp = 0;
        ++tried;
        if (lp.captured && lp.owner == hi.owner && c - w >= lo.r) { /* the surface lies left of this interval */
            rp = lp; have_rp = 1;
            e = c; c = c - w;
            lp = c == lo.r ? lo : aim_ray_probe(s, c, AIM_BOUNDARY_TOL);
        }
        if (!lp.captured || lp.owner != lo.owner) continue;
        if (!have_rp) {
            rp = e == hi.r ? hi : aim_ray_probe(s, e, AIM_BOUNDARY_TOL);
            if (rp.captured && rp.owner == lo.owner && e + w <= hi.r) { /* the surface lies right of it */
                lp = rp; c = e; e = e + w;
                rp = e == hi.r ? hi : aim_ray_probe(s, e, AIM_BOUNDARY_TOL);
            }
        }
        if (!rp.captured || rp.owner != hi.owner) continue;
        if (c > lo.r) aim_ray_insert(s, lp);
        if (e < hi.r) aim_ray_insert(s, rp);
        aim_basin_stats_add(AIM_STAT_GUIDE_TRIALS, 1);
        aim_basin_stats_add(AIM_STAT_GUIDE_HITS, 1);
        return 1;
    }
    if (tried) aim_basin_stats_add(AIM_STAT_GUIDE_TRIALS, 1);
    return 0;
}

/* Use the fast Tsit5(4) trace only to propose a bracket. Verify the endpoints
 * with the full fine ascent before changing the ray's probe list. */
static int aim_ray_fast_bracket(aim_ray_scan *s, aim_probe lo, aim_probe hi, double stop_w)
{
    if (s->n > s->cap - 2 || hi.r - lo.r < 8.0 * stop_w) return 0;
    double a = lo.r, b = hi.r;
    for (int step = 0; step < 32 && b - a > stop_w; ++step) {
        double mid = 0.5 * (a + b), x[3];
        for (int q = 0; q < 3; ++q) x[q] = s->fd->origin[q] + mid * s->dir[q];
        const double tol_step = (b - a > 64.0 * stop_w) ? AIM_BRACKET_TOL : AIM_BOUNDARY_TOL;
        int32_t owner = aim_basin_owner_fast(s->fd, x, tol_step, s->scratch);
        if (owner == lo.owner) a = mid;
        else if (owner == hi.owner) b = mid;
        else if (owner < 0) break;
        else {
            aim_probe third = aim_ray_probe(s, mid, AIM_BOUNDARY_TOL);
            if (third.captured && third.owner != lo.owner && third.owner != hi.owner) return aim_ray_insert(s, third);
            return 0;
        }
    }
    /* Avoid repeating expensive checks for an unhelpful proposal. */
    if (8.0 * (b - a) > hi.r - lo.r) return 0;
    return aim_ray_check_bracket(s, lo, hi, a, b, 1);
}

/* ---- interatomic surfaces from their bond critical points (aim_internal.h) ---- */
#define AIM_SURFACE_LEVELS 4      /* spheres of one point, each a fifth of the one before */
#define AIM_SURFACE_RADIUS 0.15   /* bohr: the largest */
#define AIM_SURFACE_ANGLES 32
#define AIM_SURFACE_TERMS  12
#define AIM_SURFACE_TAIL   3e-9   /* bohr: a level is refused where the terms left out are larger */
typedef struct aim_surface_level {
    double rad, c[AIM_SURFACE_TERMS + 1], s[AIM_SURFACE_TERMS + 1];
} aim_surface_level;
typedef struct aim_surface_point {
    double  p[3], e[3][3];      /* e[2]: the axis along which the density rises to both maxima */
    int32_t up, down;           /* the attractors on the two sides of e[2] */
    int32_t first;              /* levels first .. AIM_SURFACE_LEVELS - 1 are usable; AIM_SURFACE_LEVELS: none */
    aim_surface_level level[AIM_SURFACE_LEVELS];
} aim_surface_point;
struct aim_basin_surfaces {
    int32_t n, n_refused;
    aim_surface_point *point;
};

static double aim_surface_height(const aim_surface_level *l, double phi)
{
    double v = l->c[0];
    for (int m = 1; m <= AIM_SURFACE_TERMS; ++m) v += l->c[m] * cos(m * phi) + l->s[m] * sin(m * phi);
    return v;
}

static int aim_surface_direction(const aim_basin_field *fd, const double x[3], double *scratch, double u[3])
{
    double ln_rho, g[3];
    fd->log_density(fd->user, x, scratch, &ln_rho, g);
    const double n = aim_hypot3(g[0], g[1], g[2]);
    if (!(n > 1e-14) || !isfinite(n)) return 0;
    for (int q = 0; q < 3; ++q) u[q] = g[q] / n;
    return 1;
}

typedef struct aim_surface_rhs_ctx {
    const aim_basin_field *fd;
    double *scratch;
    double  sign; /* -1: backwards along the ascent, as the step of aim_ode.c is positive */
} aim_surface_rhs_ctx;

static int32_t aim_surface_rhs(void *user, const double *y, double *dy_out, double *aux_out)
{
    const aim_surface_rhs_ctx *c = (const aim_surface_rhs_ctx *)user;
    if (aux_out) *aux_out = 0.0;
    if (!aim_surface_direction(c->fd, y, c->scratch, dy_out)) return AIM_ERR_CONVERGE;
    for (int q = 0; q < 3; ++q) dy_out[q] *= c->sign;
    return AIM_OK;
}

/* The signed height over the surface of an ascent that has just entered the sphere of level l, read where it crossed the sphere. */
static int aim_surface_read(const aim_basin_field *fd, const aim_surface_point *b, const aim_surface_level *l, const double cur[3],
                            double *scratch, double *height)
{
    double y[3] = {cur[0], cur[1], cur[2]};
    int on = 0;
    for (int it = 0; it < 16; ++it) {
        const double r[3] = {y[0] - b->p[0], y[1] - b->p[1], y[2] - b->p[2]};
        const double rn = aim_hypot3(r[0], r[1], r[2]);
        double u[3];
        if (fabs(rn - l->rad) < 1e-11) { on = 1; break; }
        if (!aim_surface_direction(fd, y, scratch, u)) return 0;
        const double ru = r[0] * u[0] + r[1] * u[1] + r[2] * u[2];
        const double disc = ru * ru + l->rad * l->rad - rn * rn;
        if (!(disc >= 0.0)) return 0;
        /* back along the ascent to the side on which it entered */
        const double h = fmax(-0.04, fmin(0.04, -ru - sqrt(disc)));
        aim_surface_rhs_ctx rhs = {fd, scratch, h < 0.0 ? -1.0 : 1.0};
        double next[3];
        for (int q = 0; q < 3; ++q) u[q] *= rhs.sign;
        if (aim_oden_tsit5_step(3, aim_surface_rhs, &rhs, y, u, fabs(h), next, NULL, NULL, NULL, -1, NULL) != AIM_OK) return 0;
        memcpy(y, next, sizeof(y));
    }
    if (!on) return 0;
    double z[3] = {0.0, 0.0, 0.0};
    for (int k = 0; k < 3; ++k)
        for (int q = 0; q < 3; ++q) z[k] += (y[q] - b->p[q]) * b->e[k][q];
    *height = z[2] - aim_surface_height(l, atan2(z[1], z[0]));
    return isfinite(*height);
}

/* The owner of the ascent from x0, or -1. Where it enters a sphere of a point between attractors one and two it stops: *which is then
 * the number of that sphere (else -1), *height the height over the surface, and the owner follows from its sign. */
static int32_t aim_surface_shoot(const aim_basin_field *fd, const aim_surface_point *point, int32_t n_point, const double x0[3],
                                 double tol, int32_t one, int32_t two, double *scratch, int32_t *which, double *height)
{
    double cur[3] = {x0[0], x0[1], x0[2]}, ln_rho, g[3];
    *which = -1;
    if (aim_basin_budget_spent(fd)) return -1;
    fd->log_density(fd->user, cur, scratch, &ln_rho, g);
    double gn = aim_hypot3(g[0], g[1], g[2]), h = 0.035;
    int32_t rej = 0, rleft = 0, rcnt = 0;
    aim_basin_ode_ctx ode_ctx;
    aim_basin_ode_setup(fd, x0, scratch, &ode_ctx);
    const aim_ode3_problem prob = {aim_basin_ode_jet, ode_ctx.active_mirror_mask != 0u ? aim_basin_ode_guard : NULL, &ode_ctx, 1, 1e-14};
    for (int step = 0; step < 400; ++step) {
        double d1;
        const int32_t near_attr = aim_nearest_attractor(fd, cur, &d1);
        if (d1 < fd->attr_cap[near_attr]) return near_attr;
        for (int32_t k = 0; k < n_point && step > 0; ++k) {
            const aim_surface_point *b = &point[k];
            if (!((b->up == one && b->down == two) || (b->up == two && b->down == one)) || b->first >= AIM_SURFACE_LEVELS) continue;
            const double d = aim_hypot3(cur[0] - b->p[0], cur[1] - b->p[1], cur[2] - b->p[2]);
            if (d >= b->level[b->first].rad) continue;
            /* the largest sphere outside which the ascent started */
            const double d0 = aim_hypot3(x0[0] - b->p[0], x0[1] - b->p[1], x0[2] - b->p[2]);
            int32_t l = b->first;
            while (l < AIM_SURFACE_LEVELS && d0 <= b->level[l].rad * (1.0 + 1e-6)) ++l;
            if (l >= AIM_SURFACE_LEVELS || d >= b->level[l].rad) continue;
            if (!aim_surface_read(fd, b, &b->level[l], cur, scratch, height)) return -1;
            *which = AIM_SURFACE_LEVELS * k + l;
            return *height > 0.0 ? b->up : b->down;
        }
        if (!isfinite(ln_rho) || !(gn > 1e-14) || !isfinite(gn)) return -1;
        double u[3] = {g[0] / gn, g[1] / gn, g[2] / gn};
        const double h_max = d1 > 4.0 ? 0.18 * d1 : fmin(0.35 * d1, 0.22), h_min = fmin(1e-5, 0.1 * h_max);
        const aim_ode3_ctrl ctrl = {d1 > 4.0 ? tol * 0.25 * d1 : tol, 0.0, 1.2, h_min, h_max, 1e-14, 1e-14, 2.0, 0, 0, -1, 0, 0};
        if (aim_ode3_advance(&prob, &ctrl, x0, cur, &ln_rho, g, &gn, u, &h, &rej, &rleft, &rcnt, NULL, NULL, NULL) != AIM_OK) return -1;
        aim_basin_project_active_mirrors(&ode_ctx, cur);
    }
    return -1;
}

typedef struct aim_surface_job {
    const aim_basin_field *fd;
    aim_surface_point *point;
    double  *height; /* [n * AIM_SURFACE_ANGLES]: NAN where the surface was not found */
    double  *scratch;
    int32_t  level;
} aim_surface_job;

static void aim_surface_start(const aim_surface_point *b, double rad, double phi, double z, double x[3])
{
    const double c = sqrt(rad * rad - z * z);
    for (int q = 0; q < 3; ++q) x[q] = b->p[q] + c * (cos(phi) * b->e[0][q] + sin(phi) * b->e[1][q]) + z * b->e[2][q];
}

/* the height of the surface at one azimuth of one sphere: on the smallest by bisection with full ascents, on the others as the root of
 * the height that the ascent has on the next smaller one */
static double aim_surface_find(const aim_basin_field *fd, const aim_surface_point *b, int32_t level, double phi, double *scratch)
{
    const double rad = b->level[level].rad;
    double x[3];
    if (level == AIM_SURFACE_LEVELS - 1) {
        double w = 0.02 * rad;
        for (;; w *= 4.0) {
            int side[2];
            if (w > 0.5 * rad) return NAN;
            for (int k = 0; k < 2; ++k) {
                int unlisted = 0, captured = 0;
                aim_surface_start(b, rad, phi, k ? w : -w, x);
                const int32_t o = aim_basin_owner(fd, x, AIM_BOUNDARY_TOL, scratch, NULL, &unlisted, &captured);
                if (unlisted || !captured) return NAN;
                side[k] = o == (k ? b->up : b->down);
            }
            if (side[0] && side[1]) break;
        }
        double lo = -w, hi = w;
        while (hi - lo > 2e-10) {
            const double mid = 0.5 * (lo + hi);
            int unlisted = 0, captured = 0;
            aim_surface_start(b, rad, phi, mid, x);
            const int32_t o = aim_basin_owner(fd, x, AIM_BOUNDARY_TOL, scratch, NULL, &unlisted, &captured);
            if (unlisted) return NAN;
            if (!captured) return mid; /* it ended at the point itself */
            if (o == b->up) hi = mid;
            else if (o == b->down) lo = mid;
            else return NAN;
        }
        return 0.5 * (lo + hi);
    }
    double z0 = 25.0 * aim_surface_height(&b->level[level + 1], phi), s0 = 0.0;
    if (!(fabs(z0) < 0.5 * rad)) z0 = 0.0;
    double z1 = z0 + 1e-3 * rad;
    int32_t w0, w1;
    aim_surface_start(b, rad, phi, z0, x);
    (void)aim_surface_shoot(fd, b, 1, x, AIM_BOUNDARY_TOL, b->up, b->down, scratch, &w0, &s0);
    if (w0 < 0) return NAN;
    for (int it = 0; it < 20; ++it) {
        double s1 = 0.0;
        aim_surface_start(b, rad, phi, z1, x);
        (void)aim_surface_shoot(fd, b, 1, x, AIM_BOUNDARY_TOL, b->up, b->down, scratch, &w1, &s1);
        if (w1 < 0 || s1 == s0) return NAN;
        const double z2 = z1 - s1 * (z1 - z0) / (s1 - s0);
        if (!(fabs(z2) < 0.5 * rad)) return NAN;
        const double change = fabs(z2 - z1);
        z0 = z1; s0 = s1; z1 = z2;
        if (change < 1e-10) return z2;
    }
    return NAN;
}

static void aim_surface_point_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_surface_job *j = (aim_surface_job *)arg;
    double *scratch = j->scratch + (size_t)tid * (size_t)j->fd->n_scratch;
    for (aim_int i = begin; i < end; ++i) {
        const aim_surface_point *b = &j->point[i / AIM_SURFACE_ANGLES];
        j->height[i] = b->first == j->level + 1
            ? aim_surface_find(j->fd, b, j->level, 2.0 * AIM_PI * (double)(i % AIM_SURFACE_ANGLES) / AIM_SURFACE_ANGLES, scratch) : NAN;
    }
}

AIM_INTERNAL int32_t aim_basin_surfaces_create(const aim_ctx *ctx, const aim_basin_field *fd, int32_t n_cp, const double *cp_xyz,
                                               aim_basin_surfaces **out)
{
    *out = NULL;
    if (!fd || n_cp < 0 || (n_cp > 0 && !cp_xyz)) return AIM_ERR_ARG;
    if (n_cp == 0 || fd->n_attr < 2 || fd->channels || (fd->unit != 0.0 && fd->unit != 1.0)) return AIM_OK;
    const size_t n = (size_t)n_cp, workers = ctx && ctx->n_threads > 1 ? (size_t)ctx->n_threads : 1u;
    aim_basin_surfaces *f = (aim_basin_surfaces *)calloc(1, sizeof(*f));
    aim_surface_point *point = (aim_surface_point *)calloc(n, sizeof(*point));
    double *height = (double *)malloc(n * AIM_SURFACE_ANGLES * sizeof(double));
    double *scratch = (double *)malloc(workers * (size_t)fd->n_scratch * sizeof(double));
    if (!f || !point || !height || !scratch) {
        free(f); free(point); free(height); free(scratch);
        return AIM_ERR_NOMEM;
    }
    for (size_t k = 0; k < n; ++k) {
        aim_surface_point *b = &point[k];
        double H[9], lam[3], V[9], x[3];
        memcpy(b->p, cp_xyz + 3 * k, sizeof(b->p));
        b->first = AIM_SURFACE_LEVELS + 1; /* no level */
        for (int l = 0; l < AIM_SURFACE_LEVELS; ++l) b->level[l].rad = l ? 0.2 * b->level[l - 1].rad : AIM_SURFACE_RADIUS;
        if (aim_basin_eval_hessian_raw(fd, b->p, scratch, H) != AIM_OK) continue;
        aim_jacobi_sym(3, H, lam, V);
        int top = 0;
        for (int q = 1; q < 3; ++q) if (lam[q] > lam[top]) top = q;
        if (!(lam[top] > 0.0 && lam[(top + 1) % 3] < 0.0 && lam[(top + 2) % 3] < 0.0)) continue;
        for (int q = 0; q < 3; ++q) {
            b->e[0][q] = V[3 * q + (top + 1) % 3];
            b->e[1][q] = V[3 * q + (top + 2) % 3];
            b->e[2][q] = V[3 * q + top];
        }
        int unlisted = 0, up = 0, down = 0;
        const double step = 0.5 * b->level[AIM_SURFACE_LEVELS - 1].rad;
        for (int q = 0; q < 3; ++q) x[q] = b->p[q] + step * b->e[2][q];
        b->up = aim_basin_owner(fd, x, AIM_BOUNDARY_TOL, scratch, NULL, &unlisted, &up);
        for (int q = 0; q < 3; ++q) x[q] = b->p[q] - step * b->e[2][q];
        b->down = aim_basin_owner(fd, x, AIM_BOUNDARY_TOL, scratch, NULL, &unlisted, &down);
        if (up && down && !unlisted && b->up != b->down) b->first = AIM_SURFACE_LEVELS;
    }
    aim_surface_job job = {fd, point, height, scratch, 0};
    for (job.level = AIM_SURFACE_LEVELS - 1; job.level >= 0; --job.level) {
        aim_parallel_for(ctx, (aim_int)(n * AIM_SURFACE_ANGLES), aim_surface_point_worker, &job);
        for (size_t k = 0; k < n; ++k) {
            aim_surface_point *b = &point[k];
            if (b->first != job.level + 1) continue;
            aim_surface_level *l = &b->level[job.level];
            const double *z = height + k * AIM_SURFACE_ANGLES;
            double tail = 0.0;
            for (int m = 0; m <= AIM_SURFACE_ANGLES / 2; ++m) {
                double c = 0.0, s = 0.0;
                for (int i = 0; i < AIM_SURFACE_ANGLES; ++i) {
                    const double phase = 2.0 * AIM_PI * (double)((m * i) % AIM_SURFACE_ANGLES) / AIM_SURFACE_ANGLES;
                    c += z[i] * cos(phase) * (m ? 2.0 : 1.0) / AIM_SURFACE_ANGLES;
                    s += z[i] * sin(phase) * 2.0 / AIM_SURFACE_ANGLES;
                }
                if (m <= AIM_SURFACE_TERMS) { l->c[m] = c; l->s[m] = s; }
                else tail += fabs(c) + fabs(s);
            }
            if (tail <= AIM_SURFACE_TAIL) b->first = job.level; /* false for NAN: the larger spheres are then not tried either */
        }
    }
    for (size_t k = 0; k < n; ++k) {
        if (point[k].first < AIM_SURFACE_LEVELS) point[f->n++] = point[k];
        else ++f->n_refused;
    }
    free(height);
    free(scratch);
    f->point = point;
    *out = f;
    return AIM_OK;
}

AIM_INTERNAL void aim_basin_surfaces_destroy(aim_basin_surfaces *surfaces)
{
    if (surfaces) free(surfaces->point);
    free(surfaces);
}

AIM_INTERNAL int32_t aim_basin_surfaces_count(const aim_basin_surfaces *surfaces, int32_t *n_refused_out)
{
    if (n_refused_out) *n_refused_out = surfaces ? surfaces->n_refused : 0;
    return surfaces ? surfaces->n : 0;
}

/* The crossing between lo and hi as a root of the height over the surface of a point between their owners: secant steps inside a
 * bracket that every ascent narrows. The root is only a proposal: aim_ray_check_bracket enters the two probes beside it, by full
 * ascents, where they belong to the two owners. Returns 1 when a probe was entered. */
static int aim_ray_surface_bracket(aim_ray_scan *s, aim_probe lo, aim_probe hi, double stop_w, double guess)
{
    const aim_basin_surfaces *f = s->fd->surfaces;
    double a = lo.r, b = hi.r, r1 = 0.0, s1 = 0.0, r2 = 0.0, s2 = 0.0, root = -1.0;
    int32_t w1 = -1, w2 = -1;
    aim_basin_stats_add(AIM_STAT_SURFACE_TRIALS, 1);
    for (int it = 0; it < 60 && b - a > 0.5 * stop_w; ++it) {
        double r = 0.5 * (a + b), change = b - a, x[3], height = 0.0;
        if (it == 0 && guess > a && guess < b) r = guess;
        if (w1 >= 0 && w1 == w2 && s1 != s2 && it < 40) {
            const double q = r2 - s2 * (r2 - r1) / (s2 - s1);
            if (q > a && q < b) {
                const double d = fabs(q - r2);
                /* the next correction would be about the product of the last two */
                if (d < 0.1 * stop_w || 4.0 * d * fabs(r2 - r1) < 0.05 * stop_w) { root = q; break; }
                r = q; change = d * d;
            }
        } else if (w2 >= 0 && it == 1) { /* one height is known, and it changes with r at a rate of order one */
            const double sign = hi.owner == f->point[w2 / AIM_SURFACE_LEVELS].up ? 1.0 : -1.0, q = r2 - 1.2 * sign * s2;
            if (q > a && q < b) r = q;
        }
        for (int q = 0; q < 3; ++q) x[q] = s->fd->origin[q] + r * s->dir[q];
        int32_t which;
        const double tol = fmin(1e-6, fmax(AIM_BOUNDARY_TOL, 1e-3 * change));
        const int32_t o = aim_surface_shoot(s->fd, f->point, f->n, x, tol, lo.owner, hi.owner, s->scratch, &which, &height);
        if (o < 0) return 0;
        if (o != lo.owner && o != hi.owner) /* a third basin lies between the two: its probe splits the interval */
            return aim_ray_insert(s, aim_ray_probe(s, r, AIM_BOUNDARY_TOL));
        if (o == lo.owner) a = r;
        else b = r;
        if (which >= 0) { r1 = r2; s1 = s2; w1 = w2; r2 = r; s2 = height; w2 = which; }
    }
    if (root < 0.0) {
        if (b - a > 0.5 * stop_w) return 0;
        root = 0.5 * (a + b);
    }
    for (int t = 0; t < 3; ++t) {
        const double w = (t == 0 ? 0.49 : t == 1 ? 4.0 : 64.0) * stop_w;
        const int n0 = s->n;
        if (aim_ray_check_bracket(s, lo, hi, fmax(lo.r, root - w), fmin(hi.r, root + w), 1)) {
            aim_basin_stats_add(AIM_STAT_SURFACE_HITS, 1);
            return s->n > n0;
        }
    }
    return 0;
}

/* Every change of owner between neighbouring probes of the list is bisected, at AIM_BOUNDARY_TOL, down to the
 * width at which a crossing is placed (between two foreign owners only until a hidden sheet of our basin could hold
 * no more than AIM_RAY_SHEET). A coarse ascent close to a surface can end in the wrong basin, so both probes of a
 * change are first confirmed at AIM_BOUNDARY_TOL. A probe whose owner changes on confirmation makes both of its
 * intervals candidates again; the passes repeat until every change is bracketed by confirmed probes at its width. */
static int aim_ray_interval_tried(const double *tried, int n_tried, double a, double b)
{
    for (int i = 0; i < n_tried; ++i) {
        if (tried[2 * i] == a && tried[2 * i + 1] == b) return 1;
    }
    return 0;
}

static void aim_ray_settle(aim_ray_scan *s, double theta, const aim_ray_hint hint[2], int32_t integrate)
{
    int32_t target = s->fd->target;
    int narrowed = 0, bisected = 0;
    double guide_tried[16][2], fast_tried[16][2];
    int n_guide_tried = 0, n_fast_tried = 0, n_surface_tried = 0;
    double surface_tried[16][2];
    while (!s->overflow) {
        int changed = 0;
        /* the surfaces of the bond critical points first: a crossing they find is confirmed at its final width at once */
        for (int i = 0; s->fd->surfaces && !s->strict_channels && !s->unlisted && i + 1 < s->n && n_surface_tried < 16; ++i) {
            const aim_probe lo = s->p[i], hi = s->p[i + 1];
            const double w = hi.r - lo.r;
            double stop_w = aim_ray_bracket_width(lo.r);
            if (lo.owner == hi.owner || w <= stop_w) continue;
            if (lo.owner != target && hi.owner != target) {
                const double top = aim_ray_density_max(s, lo.r, 0.5 * (lo.r + hi.r), hi.r);
                if (top * w <= AIM_RAY_SHEET) continue;
                stop_w = fmax(stop_w, fmin(0.9 * AIM_RAY_SHEET / top, 0.05 * w));
            }
            if (aim_ray_interval_tried(&surface_tried[0][0], n_surface_tried, lo.r, hi.r)) continue;
            surface_tried[n_surface_tried][0] = lo.r;
            surface_tried[n_surface_tried][1] = hi.r;
            ++n_surface_tried;
            if (aim_ray_surface_bracket(s, lo, hi, stop_w, hint ? hint[0].crossing.r : -1.0)) {
                changed = 1;
                break;
            }
        }
        if (changed) continue;
        for (int i = 0; i + 1 < s->n; ++i) {
            if (s->p[i].owner == s->p[i + 1].owner) continue;
            for (int k = i; k <= i + 1; ++k) {
                if (s->p[k].fine) continue;
                s->p[k] = aim_ray_probe(s, s->p[k].r, AIM_BOUNDARY_TOL);
                changed = 1;
            }
        }
        if (changed) continue;
        /* The first midpoint remains an independent check of the change. */
        if (hint && bisected && !narrowed && !(s->strict_channels && !integrate)) {
            aim_ray_narrow(s, theta, hint);
            narrowed = 1;
        }
        for (int i = 0; i + 1 < s->n && !s->overflow; ++i) {
            aim_probe lo = s->p[i], hi = s->p[i + 1];
            if (lo.owner == hi.owner) continue;
            double w = hi.r - lo.r, mid = 0.5 * (lo.r + hi.r);
            const double stop_w = (s->strict_channels && !integrate)
                ? (2e-3 * (1.0 + lo.r)) : aim_ray_bracket_width(lo.r);
            if (w <= stop_w) continue;
            if (!s->strict_channels && lo.owner != target && hi.owner != target &&
                aim_ray_density_max(s, lo.r, mid, hi.r) * w <= AIM_RAY_SHEET) {
                continue;
            }
            const int can_bracket_owners = (s->fd->channels && s->fd->channels->sample_owner)
                ? 1 : (lo.owner == target || hi.owner == target);
            const double min_bracket_w = 8.0 * stop_w;
            if (bisected && !s->unlisted && can_bracket_owners && w > min_bracket_w) {
                if (s->fd->guide && n_guide_tried < 16 &&
                    !aim_ray_interval_tried(&guide_tried[0][0], n_guide_tried, lo.r, hi.r)) {
                    guide_tried[n_guide_tried][0] = lo.r;
                    guide_tried[n_guide_tried][1] = hi.r;
                    ++n_guide_tried;
                    if (aim_ray_guide_bracket(s, lo, hi)) {
                        changed = 1;
                        break;
                    }
                }
                if (n_fast_tried < 16 &&
                    !aim_ray_interval_tried(&fast_tried[0][0], n_fast_tried, lo.r, hi.r)) {
                    fast_tried[n_fast_tried][0] = lo.r;
                    fast_tried[n_fast_tried][1] = hi.r;
                    ++n_fast_tried;
                    if (aim_ray_fast_bracket(s, lo, hi, stop_w)) {
                        changed = 1;
                        break;
                    }
                }
            }
            if (!aim_ray_insert(s, aim_ray_probe(s, mid, AIM_BOUNDARY_TOL))) break;
            changed = 1;
            bisected = 1;
            ++i; /* the new probe's own intervals wait for the next pass */
        }
        if (!changed) break;
    }
}

/* Staggered probes check equal-owner intervals for a foreign-target-foreign pocket that endpoint bisection cannot see.
 * Every found owner is inserted and the complete change list is settled again. If the bounded independent check cannot
 * finish, strict channel integration refuses the ray instead of treating an unchecked complement as empty. */
static int aim_ray_complement_pass(aim_ray_scan *s)
{
    const double u = aim_unit(s->fd), u_small = u < 1.0 ? u : 1.0;
    const double r_mol = fmax(2.4 / u_small, aim_basin_reach(s->fd) + 1.2 / u_small);
    int found_any = 0;
    int i = 0;
    while (i + 1 < s->n) {
        const aim_probe left = s->p[i], right = s->p[i + 1];
        int inserted = 0;
        if (left.owner == right.owner) {
            const double lo = left.r, hi = right.r;
            if (left.captured && right.captured && left.owner >= 0 && left.owner < s->fd->n_attr) {
                const double *ax = &s->fd->attr_xyz[3 * left.owner];
                const double cap = s->fd->attr_cap[left.owner];
                const double cap2 = cap * cap;
                double dlo2 = 0.0, dhi2 = 0.0;
                for (int q = 0; q < 3; ++q) {
                    const double plo = s->fd->origin[q] + lo * s->dir[q] - ax[q];
                    const double phi = s->fd->origin[q] + hi * s->dir[q] - ax[q];
                    dlo2 += plo * plo;
                    dhi2 += phi * phi;
                }
                if (dlo2 < cap2 && dhi2 < cap2) {
                    i += 1;
                    continue;
                }
            }
            if (left.fine && right.fine && (hi - lo) <= 16.0 * aim_ray_bracket_width(lo)) {
                i += 1;
                continue;
            }
            const int single_staggered = (lo >= r_mol) ||
                (left.g >= 1.0 && right.g >= 1.0 && (hi - lo) <= 0.31 / u_small);
            const int n_parts = single_staggered ? 1 : 2;
            for (int part = 1; part <= n_parts; ++part) {
                if (s->complement_checks >= AIM_RAY_COMPLEMENT_CHECK_CAP) {
                    s->complement_limit = 1;
                    return -1;
                }
                ++s->complement_checks;
                const double frac = single_staggered ? 0.381966011250105 : ((double)part / 3.0);
                const double r_test = lo + (hi - lo) * frac;
                double pt[3] = {
                    s->fd->origin[0] + r_test * s->dir[0],
                    s->fd->origin[1] + r_test * s->dir[1],
                    s->fd->origin[2] + r_test * s->dir[2]
                };
                aim_basin_stats_add(AIM_STAT_PROBES, 1);
                if (s->probe_stage >= 0 && s->probe_stage < AIM_RAY_PROBE_STAGE_COUNT)
                    ++s->owner_probe_calls[s->probe_stage];
                const double screen_tol = (left.g >= 0.5 && right.g >= 0.5) ? AIM_PROBE_TOL : AIM_BRACKET_TOL;
                const int32_t fast_owner = aim_basin_owner_fast(s->fd, pt, screen_tol, s->scratch);
                if (left.captured && fast_owner >= 0 && fast_owner == left.owner) continue;
                aim_probe probe = aim_ray_probe(s, r_test, AIM_BOUNDARY_TOL);
                if (!probe.captured || probe.owner == left.owner) continue;
                if (!aim_ray_insert(s, probe)) {
                    s->complement_limit = 1;
                    return -1;
                }
                ++s->complement_pockets;
                ++inserted;
                found_any = 1;
            }
        }
        /* Insertions split the original interval. Skip those new subintervals; the next
         * complete pass checks them after settlement while retaining all other checks. */
        i += inserted + 1;
    }
    return found_any;
}

static void aim_ray_settle_complements(aim_ray_scan *s, double theta, const aim_ray_hint hint[2])
{
    s->probe_stage = AIM_RAY_PROBE_SETTLE;
    aim_ray_settle(s, theta, hint, 1);
    while (!s->overflow && !s->complement_limit) {
        s->probe_stage = AIM_RAY_PROBE_COMPLEMENT;
        const int found = aim_ray_complement_pass(s);
        if (found <= 0) break;
        s->probe_stage = AIM_RAY_PROBE_SETTLE;
        aim_ray_settle(s, theta, hint, 1);
    }
}

/* a, m, b share one owner and m has the smallest g: closes in on the minimum until the owner changes. Every probe
 * joins the list; an apparent change is confirmed at AIM_BOUNDARY_TOL before the search stops on it. */
static void aim_ray_dip(aim_ray_scan *s, aim_probe a, aim_probe m, aim_probe b)
{
    for (int it = 0; it < 40 && !s->overflow; ++it) {
        double fall = a.g - m.g > b.g - m.g ? a.g - m.g : b.g - m.g;
        if (m.g > 2.0 * fall) return; /* it stays away from zero */
        if (!s->strict_channels && aim_ray_density_max(s, a.r, m.r, b.r) * (b.r - a.r) <= AIM_RAY_SHEET) return;
        int right = b.r - m.r > m.r - a.r;
        double r = right ? m.r + 0.381966011250105 * (b.r - m.r) : m.r - 0.381966011250105 * (m.r - a.r);
        aim_probe x = aim_ray_probe(s, r, b.r - a.r > 0.02 ? AIM_PROBE_TOL : AIM_BOUNDARY_TOL);
        if (x.owner != m.owner && !x.fine) x = aim_ray_probe(s, r, AIM_BOUNDARY_TOL);
        if (!aim_ray_insert(s, x)) return;
        if (x.owner != m.owner) return; /* the change is settled with the others */
        if (x.g < m.g) {
            if (right) a = m; else b = m;
            m = x;
        } else {
            if (right) b = x; else a = x;
        }
    }
}

/* A ray nearly tangent to a gradient-flow surface can enter and leave a
 * different basin between two probes. Look for a turning gradient in the
 * meridian through a competing attractor, including when an azimuthal
 * gradient masks its reversal in three dimensions. The sign test supplies
 * candidate radii; ascent determines each owner. */
static double aim_ray_transverse_gradient(const aim_ray_scan *s, double r, double transverse[3])
{
    double x[3], grad[3], log_rho;
    for (int k = 0; k < 3; ++k) x[k] = s->fd->origin[k] + r * s->dir[k];
    s->fd->log_density(s->fd->user, x, s->scratch, &log_rho, grad);
    double along = grad[0]*s->dir[0] + grad[1]*s->dir[1] + grad[2]*s->dir[2];
    double norm2 = 0.0, transverse2 = 0.0;
    for (int k = 0; k < 3; ++k) {
        transverse[k] = grad[k] - along * s->dir[k];
        norm2 += grad[k] * grad[k];
        transverse2 += transverse[k] * transverse[k];
    }
    if (transverse2 <= 64.0 * DBL_EPSILON * DBL_EPSILON * norm2) {
        memset(transverse, 0, 3 * sizeof(double));
    }
    return exp(log_rho) * r * r;
}

static double aim_transverse_projection(const double a[3], const double b[3])
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

/* Transverse direction toward the nearest competing attractor off the ray. */
static void aim_ray_meridian(const aim_ray_scan *s, double axis[3])
{
    double nearest2 = DBL_MAX;
    memset(axis, 0, 3 * sizeof(double));
    for (int32_t j = 0; j < s->fd->n_attr; ++j) {
        if (j == s->fd->target) continue;
        double v[3];
        for (int k = 0; k < 3; ++k) v[k] = s->fd->attr_xyz[3*j+k] - s->fd->origin[k];
        double distance2 = aim_transverse_projection(v, v);
        if (distance2 >= nearest2) continue;
        double along = aim_transverse_projection(v, s->dir);
        for (int k = 0; k < 3; ++k) v[k] -= along * s->dir[k];
        double length2 = aim_transverse_projection(v, v);
        if (length2 <= 64.0 * DBL_EPSILON * DBL_EPSILON * distance2) continue;
        nearest2 = distance2;
        double length = sqrt(length2);
        for (int k = 0; k < 3; ++k) axis[k] = v[k] / length;
    }
}

static void aim_ray_turn_probe(aim_ray_scan *s, double a, double b, const double ga[3],
                                 const double gb[3], const double meridian[3], int32_t integrate)
{
    if (s->overflow) return;
    const double *axis = meridian;
    double va = aim_transverse_projection(ga, axis), vb = aim_transverse_projection(gb, axis);
    if (va * vb >= 0.0) {
        axis = ga;
        va = aim_transverse_projection(ga, ga);
        if (aim_transverse_projection(gb, ga) >= 0.0) return;
    }
    const double stop_w = (s->strict_channels && !integrate)
        ? (2e-3 * (1.0 + a)) : aim_ray_bracket_width(a);
    while (b - a > stop_w) {
        double m = 0.5 * (a + b), gm[3];
        aim_ray_transverse_gradient(s, m, gm);
        if (va * aim_transverse_projection(axis, gm) > 0.0) a = m;
        else b = m;
    }
    aim_ray_insert(s, aim_ray_probe(s, 0.5 * (a + b), AIM_BOUNDARY_TOL));
}

static void aim_ray_turns(aim_ray_scan *s, const aim_probe *scan, int n, int32_t integrate)
{
    if (s->fd->n_attr < 2) return;
    double ga[3], gm[3], gb[3], meridian[3];
    aim_ray_meridian(s, meridian);
    double fa = aim_ray_transverse_gradient(s, scan[0].r, ga);
    for (int i = 1; i < n && !s->overflow; ++i) {
        double a = scan[i-1].r, b = scan[i].r, m = 0.5 * (a + b);
        double fm = aim_ray_transverse_gradient(s, m, gm);
        double fb = aim_ray_transverse_gradient(s, b, gb);
        if (s->strict_channels || fmax(fa, fmax(fm, fb)) * (b - a) > AIM_RAY_SHEET) {
            /* Two reversals within one coarse interval can give its ends the
             * same transverse direction. Test each half of the interval. */
            aim_ray_turn_probe(s, a, m, ga, gm, meridian, integrate);
            aim_ray_turn_probe(s, m, b, gm, gb, meridian, integrate);
        }
        fa = fb;
        memcpy(ga, gb, sizeof(ga));
    }
}

/* the step to the probe after the one at r */
static double aim_ray_step(const aim_basin_field *fd, const double dir[3], double r)
{
    if (r < 0.3) return 0.3 - r;
    /* in a unit below the bohr the steps are also never longer than they would be in bohr */
    double u = aim_unit(fd), coarsest = 1e300;
    if (u < 1.0) {
        double rb = r * u;
        coarsest = (rb < 8.0 ? 0.3 : 0.3 * rb) / u;
    }
    const double u_small = u < 1.0 ? u : 1.0;
    const double reach = aim_basin_reach(fd);
    const double r_mol = fmax(2.4 / u_small, reach + 1.2 / u_small);
    if (r < r_mol) return 0.3 < coarsest ? 0.3 : coarsest;
    double h = 0.3 + 0.50 * (r - r_mol);
    if (0.40 * r < h) h = 0.40 * r;
    if (coarsest < h) h = coarsest;
    for (int32_t k = 0; k < fd->n_attr + fd->n_center; ++k) {
        const double *c = k < fd->n_attr ? &fd->attr_xyz[3 * k] : &fd->center_xyz[3 * (k - fd->n_attr)];
        double far2 = 0.0, near2 = 0.0;
        for (int q = 0; q < 3; ++q) {
            double du = c[q] - fd->origin[q], v = du - r * dir[q];
            far2 += du * du;
            near2 += v * v;
        }
        if (far2 > 1e-8) {
            double hc = 0.3 * sqrt(near2);
            if (hc < 0.3) hc = 0.3;
            if (hc < h) h = hc;
        }
    }
    return h;
}

static double aim_ray_channel_far_radius(const aim_basin_field *fd, double reach, double unit_small, int *limited_out)
{
    double margin = DBL_MAX;
    const double unit = aim_unit(fd);
    for (int q = 0; q < 3; ++q) {
        const double available = (AIM_COORD_MAX - fabs(unit * fd->origin[q])) / unit;
        if (available < margin) margin = available;
    }
    if (!(margin > 0.0) || !isfinite(margin)) {
        if (limited_out) *limited_out = 1;
        return 0.0;
    }
    double requested = fmax(32.0 / unit_small, 4.0 * reach);
    if (fd->ray_far_min > requested) requested = fd->ray_far_min;
    if (requested > margin) {
        if (limited_out) *limited_out = 1;
        return margin;
    }
    if (limited_out) *limited_out = 0;
    return requested;
}

/* seg[2 k], seg[2 k + 1]: start and end of segment k; an end < 0 means infinity. cross receives the crossings in
 * order of increasing radius. unresolved is set when the segments cannot be vouched for: an ascent ended on a
 * maximum missing from the list, or the probes ran out before the ray had left every centre behind. Returns the
 * number of segments, or -1 when the probe list cannot be allocated (the ray is then not traced at all). */
static int aim_ray_segments(const aim_basin_field *fd, const double dir[3], int32_t to_infinity,
                              int32_t integrate,
                              double *scratch,
                              double theta, const aim_ray_hint hint[2], int32_t max_seg, double *seg,
                              aim_crossing *cross, int *n_cross, int *overflow, int *unresolved,
                              double *r_far_out, int *missing_topology_out, int *coordinate_limit_out,
                              uint32_t *unresolved_causes_out, int *complement_checks_out,
                              int *complement_pockets_out, aim_ray_work *work_out)
{
    if (work_out) memset(work_out, 0, sizeof(*work_out));
    seg[0] = 0.0;
    seg[1] = -1.0;
    *overflow = 0;
    *unresolved = 0;
    *n_cross = 0;
    if (missing_topology_out) *missing_topology_out = 0;
    if (coordinate_limit_out) *coordinate_limit_out = 0;
    if (unresolved_causes_out) *unresolved_causes_out = 0;
    if (complement_checks_out) *complement_checks_out = 0;
    if (complement_pockets_out) *complement_pockets_out = 0;
    double reach = aim_basin_reach(fd);
    const int strict_channels = fd->channels != NULL;
    const int all_owner_channels = strict_channels && fd->channels->sample_owner != NULL;
    const double unit = aim_unit(fd), unit_small = unit < 1.0 ? unit : 1.0;
    int far_limited = 0;
    if (fd->n_attr <= 1 && reach == 0.0) {
        if (!strict_channels) return 1; /* one centre: all of space */
        const double far_radius = aim_ray_channel_far_radius(fd, reach, unit_small, &far_limited);
        seg[0] = 0.0;
        seg[1] = far_radius;
        if (r_far_out) *r_far_out = far_radius;
        *unresolved = far_limited;
        if (coordinate_limit_out) *coordinate_limit_out = far_limited;
        if (far_limited && unresolved_causes_out)
            *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_COORDINATE_LIMIT;
        return 1;
    }
    int32_t nprobe = (fd->ray_nprobe > 0) ? fd->ray_nprobe : AIM_RAY_NPROBE;
    if (nprobe < 32) nprobe = 32;
    if (nprobe > 65536) nprobe = 65536;
    int32_t nlist = 4 * nprobe;
    int32_t max_cross = 2 * max_seg;
    aim_ray_scan *s = (aim_ray_scan *)malloc(sizeof(aim_ray_scan));
    aim_probe *plist = s ? (aim_probe *)malloc((size_t)nlist * sizeof(aim_probe)) : NULL;
    if (!s || !plist) {
        free(plist);
        free(s);
        return -1;
    }
    memset(s, 0, sizeof(*s));
    s->fd = fd; s->dir = dir; s->scratch = scratch; s->overflow = 0; s->unlisted = 0;
    s->ownership_unresolved = 0; s->strict_channels = strict_channels; s->missing_topology = 0;
    s->complement_limit = s->complement_checks = s->complement_pockets = 0;
    s->probe_stage = AIM_RAY_PROBE_COARSE;
    s->cap = nlist; s->nprobe = nprobe; s->p = plist;
    double cap = fd->attr_cap[fd->target];
    double u_small = unit_small;
    double r_far = strict_channels
        ? aim_ray_channel_far_radius(fd, reach, u_small, &far_limited)
        : (100.0 * reach > AIM_RAY_FAR / u_small ? 100.0 * reach
                                                  : AIM_RAY_FAR / u_small); /* "far" is a windows.h macro */
    if (r_far_out) *r_far_out = r_far;
    if (coordinate_limit_out && strict_channels) *coordinate_limit_out = far_limited;
    double beyond = 4.0 / u_small, thin = u_small * u_small * u_small;
    if (strict_channels) {
        s->p[0] = aim_ray_probe(s, 0.0, AIM_BOUNDARY_TOL);
        if (!s->p[0].captured || s->p[0].owner < 0 || s->p[0].owner >= fd->n_attr ||
            (!all_owner_channels && s->p[0].owner != fd->target)) {
            s->ownership_unresolved = 1;
            *unresolved = 1;
            if (missing_topology_out) *missing_topology_out = s->missing_topology;
            if (unresolved_causes_out) {
                *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_ORIGIN_OWNER;
                if (s->missing_topology)
                    *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_UNLISTED_MAXIMUM;
                else
                    *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_CAPTURE_UNRESOLVED;
            }
            aim_ray_scan_copy_work(s, work_out);
            free(s->p);
            free(s);
            return 0;
        }
    } else {
        s->p[0].r = (0.5 * cap < 0.04) ? (0.5 * cap) : 0.04;
        s->p[0].owner = fd->target;
        s->p[0].g = 1e30;
        s->p[0].fine = 1;
        s->p[0].captured = 0;
    }
    s->n = 1;
    int ended = strict_channels && !(r_far > 0.0);
    double r = strict_channels ? fmin(0.04 / u_small, r_far) : 0.12;
    while (!ended && s->n < s->nprobe) {
        if (r >= r_far) {
            r = r_far;
            ended = 1;
        }
        s->p[s->n++] = aim_ray_probe(s, r, AIM_PROBE_TOL);
        /* without the field energy only the density matters: past every centre, where it only falls, an empty
         * tail ends the ray */
        if (!strict_channels && !to_infinity && r > beyond && r > reach + beyond) {
            double f = aim_ray_density(s, r);
            if (f < AIM_RAY_EMPTY * thin * r * r && f < AIM_RAY_EMPTY_R2 * u_small) ended = 1;
        }
        if (strict_channels && r * u_small < 0.12) {
            r = fmin(0.12 / u_small, r_far);
        } else {
            r += aim_ray_step(fd, dir, r);
        }
    }
    int n_scan = s->n;
    double r_last = s->p[n_scan - 1].r;
    if (r_far_out && strict_channels && !ended) *r_far_out = r_last;
    /* the scan as it was probed: dips are looked for in it while probes join the list */
    aim_probe *scan = (aim_probe *)malloc((size_t)n_scan * sizeof(aim_probe));
    if (!scan) {
        aim_ray_scan_copy_work(s, work_out);
        free(s->p);
        free(s);
        return -1;
    }
    memcpy(scan, s->p, (size_t)n_scan * sizeof(aim_probe));
    s->probe_stage = AIM_RAY_PROBE_SEARCH;
    aim_ray_turns(s, scan, n_scan, integrate);
    for (int i = 1; i + 1 < n_scan && !s->overflow; ++i) {
        const aim_probe *a = &scan[i - 1], *m = &scan[i], *b = &scan[i + 1];
        if (a->owner == m->owner && b->owner == m->owner && m->g < AIM_RAY_DIP && m->g <= a->g && m->g < b->g) {
            aim_ray_dip(s, *a, *m, *b);
        }
    }
    free(scan);
    /* Signature-only scout rays place angular surface breaks and contribute no volume; integrated rays
     * retain strict complementary pocket probes. */
    if (strict_channels && !integrate) aim_ray_settle(s, theta, hint, 0);
    else if (strict_channels) aim_ray_settle_complements(s, theta, hint);
    else aim_ray_settle(s, theta, hint, integrate);
    int nc = 0, ov = s->overflow;
    const int probe_list_overflow = s->overflow;
    int crossing_limit = 0, segment_limit = 0;
    for (int i = 0; i + 1 < s->n; ++i) {
        const aim_probe *a = &s->p[i], *b = &s->p[i + 1];
        if (all_owner_channels ? a->owner == b->owner
                               : (a->owner == fd->target) == (b->owner == fd->target)) continue;
        if (nc < max_cross) {
            cross[nc].r = 0.5 * (a->r + b->r);
            cross[nc].neighbor = a->owner == fd->target ? b->owner : a->owner;
            cross[nc].owner_before = a->owner;
            cross[nc].owner_after = b->owner;
            ++nc;
        } else {
            ov = 1;
            crossing_limit = 1;
        }
    }
    *unresolved = s->unlisted || s->ownership_unresolved || !ended || far_limited || s->complement_limit;
    if (missing_topology_out) *missing_topology_out = s->missing_topology;
    if (unresolved_causes_out) {
        if (s->ownership_unresolved)
            *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_CAPTURE_UNRESOLVED;
        if (s->missing_topology || (s->unlisted & AIM_ASCENT_STATIONARY_MAXIMUM))
            *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_UNLISTED_MAXIMUM;
        if (s->unlisted & AIM_ASCENT_UNFINISHED)
            *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_ASCENT_UNFINISHED;
        if (!ended && !far_limited)
            *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_SCAN_LIMIT;
        if (far_limited)
            *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_COORDINATE_LIMIT;
        if (probe_list_overflow)
            *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_PROBE_LIST_OVERFLOW;
        if (crossing_limit)
            *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_CROSSING_LIMIT;
        if (s->complement_limit)
            *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_COMPLEMENT_LIMIT;
    }
    if (complement_checks_out) *complement_checks_out = s->complement_checks;
    if (complement_pockets_out) *complement_pockets_out = s->complement_pockets;
    aim_ray_scan_copy_work(s, work_out);
    if (work_out && strict_channels) {
        /* how far past the default far radius the scan went, and whether any ownership changed out there */
        const double default_far = fmax(32.0 / u_small, 4.0 * reach);
        work_out->n_far_scan_rays = r_last > default_far ? 1 : 0;
        work_out->n_far_crossing_rays = (nc > 0 && cross[nc - 1].r > default_far) ? 1 : 0;
    }
    free(s->p);
    free(s);
    *n_cross = nc;
    int n = 0;
    if (all_owner_channels) {
        const int n_owner_segments = nc + 1;
        n = n_owner_segments < max_seg ? n_owner_segments : max_seg;
        if (n_owner_segments > max_seg) {
            ov = 1;
            segment_limit = 1;
        }
        for (int k = 0; k < n; ++k) {
            seg[2 * k] = k ? cross[k - 1].r : 0.0;
            /* If the segment cap is reached, the last radial interval still spans the remaining ray;
             * actual owner dispatch at each quadrature node keeps the raw estimate useful. */
            seg[2 * k + 1] = (k + 1 < n || n_owner_segments <= max_seg) ?
                             (k < nc ? cross[k].r : r_last) : r_last;
        }
    } else {
        for (int k = 0; k < nc; k += 2) {
            if (n < max_seg) {
                seg[2 * n] = k ? cross[k - 1].r : 0.0;
                seg[2 * n + 1] = cross[k].r;
                ++n;
            } else {
                ov = 1;
                segment_limit = 1;
            }
        }
        /* an even number of crossings leaves the ray inside beyond the last one */
        if (nc % 2 == 0) {
            if (n < max_seg) {
                seg[2 * n] = nc ? cross[nc - 1].r : 0.0;
                seg[2 * n + 1] = (to_infinity && ended) ? -1.0 : r_last;
                ++n;
            } else {
                ov = 1;
                segment_limit = 1;
            }
        }
    }
    *overflow = ov;
    if (segment_limit && unresolved_causes_out)
        *unresolved_causes_out |= UINT32_C(1) << AIM_RAY_CAUSE_SEGMENT_LIMIT;
    return n;
}

/* ---- composite adaptive radial quadrature of one ray (Gauss-Kronrod 7/15) ----
 * Panels: logarithmic in r from AIM_RAY_RMIN to 2/Z (the nuclear core, break points scaled by 1/Z), linear
 * above (logarithmic again beyond 7 bohr), and for an unbounded segment a last panel r = r0 + s v/(1 - v) with
 * s = max(2, r0), which maps the algebraic r^-4 tail of the BIE field energy onto a smooth integrand. A panel is
 * bisected until the Kronrod and Gauss values of the population, of the Lagrangian int (K - G) and, with BIE, of
 * G + V_BIE agree to its share of the tolerance. */
#define AIM_RAY_RMIN  1e-8
#define AIM_RAY_DEPTH 14

typedef struct aim_rpanel {
    double  a, b;
    double  r0;       /* offset of the unbounded map */
    double  sc;       /* scale of the unbounded map (0 -> max(2, r0)) */
    int32_t kind;     /* 0: variable ln r, 1: r, 2: unbounded */
    int32_t depth;
} aim_rpanel;

static void aim_ray_panel(const aim_basin_field *fd, const double *dir, const aim_rpanel *pn, double *scratch,
                            aim_ray_accum *k_out, double *dN, double *dL, double *dV)
{
    static const double xk[8] = {0.991455371120812639206854697526329, 0.949107912342758524526189684047851,
                                 0.864864423359769072789712788640926, 0.741531185599394439863864773280788,
                                 0.586087235467691130294144845693013, 0.405845151377397166906606412076961,
                                 0.207784955007898467600689403773245, 0.000000000000000000000000000000000};
    static const double wk[8] = {0.022935322010529224963732008058970, 0.063092092629978553290700663189204,
                                 0.104790010322250183839876322541518, 0.140653259715525918745189590510238,
                                 0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
                                 0.204432940075298892414161999234649, 0.209482141084727828012999174891714};
    static const double wg[4] = {0.129484966168869693270611432679082, 0.279705391489276667901467771423780,
                                 0.381830050505118944950369775488975, 0.417959183673469387755102040816327};
    aim_ray_accum acc;
    memset(&acc, 0, sizeof(acc));
    double gN = 0.0, gL = 0.0, gE = 0.0, mid = 0.5 * (pn->a + pn->b), half = 0.5 * (pn->b - pn->a);
    double u = aim_unit(fd), vol_floor = 0.001 * u * u * u;
    for (int i = 0; i < 15; ++i) {
        int m = i < 8 ? i : 14 - i;
        double v = mid + (i < 8 ? -half : half) * xk[m];
        double rv, drdv;
        if (pn->kind == 0) {
            rv = exp(v);
            drdv = rv;
        } else if (pn->kind == 1) {
            rv = v;
            drdv = 1.0;
        } else {
            double om = 1.0 - v;
            double sc = pn->r0 > 2.0 ? pn->r0 : 2.0;
            rv = pn->r0 + sc * v / om;
            drdv = sc / (om * om);
        }
        if (!(rv < 1e12)) continue;
        double pt[3] = {fd->origin[0] + rv * dir[0], fd->origin[1] + rv * dir[1], fd->origin[2] + rv * dir[2]};
        double jac = half * drdv * rv * rv;
        double w = wk[m] * jac;
        double val[4]; /* rho, G, K, V_BIE */
        fd->sample(fd->user, pt, scratch, val);
        double rho_v = val[0], g_v = val[1], k_v = val[2], u_bie = val[3];
        acc.N += w * rho_v;
        acc.dip[0] -= w * (rv * dir[0]) * rho_v;
        acc.dip[1] -= w * (rv * dir[1]) * rho_v;
        acc.dip[2] -= w * (rv * dir[2]) * rho_v;
        if (rho_v >= vol_floor) acc.vol += w;
        acc.G += w * g_v;
        acc.K += w * k_v;
        acc.V_BIE += w * u_bie;
        if (m % 2 == 1) { /* the embedded 7-point Gauss rule */
            double q = wg[m / 2] * jac;
            gN += q * rho_v;
            gL += q * (k_v - g_v);
            if (fd->compute_bie) gE += q * (g_v + u_bie);
        }
    }
    acc.n_points = 15;
    *dN = fabs(acc.N - gN);
    *dL = fabs((acc.K - acc.G) - gL);
    *dV = fd->compute_bie ? fabs((acc.G + acc.V_BIE) - gE) : 0.0;
    *k_out = acc;
}

static void aim_ray_work_add(aim_ray_work *t, const aim_ray_work *k)
{
    if (!t || !k) return;
    t->n_integrated_ray_calls += k->n_integrated_ray_calls;
    t->n_signature_ray_calls += k->n_signature_ray_calls;
    for (int32_t stage = 0; stage < AIM_RAY_PROBE_STAGE_COUNT; ++stage) {
        t->n_owner_probe_calls[stage] += k->n_owner_probe_calls[stage];
        t->n_owner_probe_failures[stage] += k->n_owner_probe_failures[stage];
        t->n_integrated_owner_probe_calls[stage] += k->n_integrated_owner_probe_calls[stage];
        t->n_integrated_owner_probe_failures[stage] += k->n_integrated_owner_probe_failures[stage];
        t->n_signature_owner_probe_calls[stage] += k->n_signature_owner_probe_calls[stage];
        t->n_signature_owner_probe_failures[stage] += k->n_signature_owner_probe_failures[stage];
    }
    t->n_radial_owner_calls += k->n_radial_owner_calls;
    t->n_radial_owner_failures += k->n_radial_owner_failures;
    t->n_channel_point_samples += k->n_channel_point_samples;
    t->n_density_evaluations += k->n_density_evaluations;
    t->n_bie_evaluations += k->n_bie_evaluations;
    t->n_far_scan_rays += k->n_far_scan_rays;
    t->n_far_crossing_rays += k->n_far_crossing_rays;
}

static void aim_ray_accum_add(aim_ray_accum *t, const aim_ray_accum *k, double w)
{
    if (t->n_channels == 0) t->n_channels = k->n_channels;
    t->N += w * k->N;
    for (int q = 0; q < 3; ++q) t->dip[q] += w * k->dip[q];
    t->vol += w * k->vol;
    t->G += w * k->G;
    t->K += w * k->K;
    t->V_BIE += w * k->V_BIE;
    t->err_N += fabs(w) * k->err_N;
    t->angular_error_N += fabs(w) * k->angular_error_N;
    t->err_L += fabs(w) * k->err_L;
    t->err_V += fabs(w) * k->err_V;
    t->theta_error_N += fabs(w) * k->theta_error_N;
    t->phi_error_N += fabs(w) * k->phi_error_N;
    t->n_points += k->n_points;
    t->n_unconverged += k->n_unconverged;
    if (t->n_channels > 0 && k->n_channels == t->n_channels) {
        for (int32_t ch = 0; ch < t->n_channels; ++ch) {
            t->channel[ch] += w * k->channel[ch];
            t->err_channel[ch] += fabs(w) * k->err_channel[ch];
            t->angular_error_channel[ch] += fabs(w) * k->angular_error_channel[ch];
            t->theta_error_channel[ch] += fabs(w) * k->theta_error_channel[ch];
            t->phi_error_channel[ch] += fabs(w) * k->phi_error_channel[ch];
        }
    }
    t->n_unresolved_nodes += k->n_unresolved_nodes;
    t->n_unresolved_rays += k->n_unresolved_rays;
    t->n_unresolved_signature_rays += k->n_unresolved_signature_rays;
    t->n_unresolved_probe_evaluations += k->n_unresolved_probe_evaluations;
    t->n_coordinate_limit_nodes += k->n_coordinate_limit_nodes;
    t->n_unlisted_max_nodes += k->n_unlisted_max_nodes;
    t->n_coordinate_limit_events += k->n_coordinate_limit_events;
    t->n_surface_break_limits += k->n_surface_break_limits;
    t->n_complement_probe_checks += k->n_complement_probe_checks;
    t->n_complement_pockets += k->n_complement_pockets;
    t->n_meridian_signature_checks += k->n_meridian_signature_checks;
    t->n_meridian_hidden_changes += k->n_meridian_hidden_changes;
    t->n_stationary_boundary_nodes += k->n_stationary_boundary_nodes;
    t->stationary_boundary_weight += fabs(w) * k->stationary_boundary_weight;
    for (int32_t q = 0; q < AIM_RAY_CAUSE_COUNT; ++q) t->n_ray_cause[q] += k->n_ray_cause[q];
    aim_ray_work_add(&t->work, &k->work);
}

/* The channel callback has already averaged point channels over the certified finite stabilizer. Therefore the wedge
 * integral unfolds by its sector count; the density-derived dipole additionally takes the supplied vector projector. */
static void aim_basin_channel_unfold(aim_ray_accum *total, const aim_basin_channel_field *channels)
{
    const int32_t fold = channels->phi_fold > 1 ? channels->phi_fold : 1;
    if (fold <= 1) return;
    double dip[3] = {total->dip[0], total->dip[1], total->dip[2]};
    for (int i = 0; i < 3; ++i) {
        double projected = 0.0;
        for (int j = 0; j < 3; ++j) projected += channels->dipole_projector[3 * i + j] * dip[j];
        total->dip[i] = (double)fold * projected;
    }
    total->N *= fold;
    total->vol *= fold;
    total->G *= fold;
    total->K *= fold;
    total->V_BIE *= fold;
    total->err_N *= fold;
    total->err_L *= fold;
    total->err_V *= fold;
    total->angular_error_N *= fold;
    total->theta_error_N *= fold;
    total->phi_error_N *= fold;
    total->stationary_boundary_weight *= fold;
    for (int32_t ch = 0; ch < total->n_channels; ++ch) {
        total->channel[ch] *= fold;
        total->err_channel[ch] *= fold;
        total->angular_error_channel[ch] *= fold;
        total->theta_error_channel[ch] *= fold;
        total->phi_error_channel[ch] *= fold;
    }
}

static void aim_basin_scalar_unfold(aim_ray_accum *total, const aim_basin_field *fd)
{
    const int32_t fold = fd->phi_fold > 1 ? fd->phi_fold : 1;
    if (fold <= 1) return;
    double dip[3] = {total->dip[0], total->dip[1], total->dip[2]};
    for (int i = 0; i < 3; ++i) {
        double projected = 0.0;
        for (int j = 0; j < 3; ++j) projected += fd->dipole_projector[3 * i + j] * dip[j];
        total->dip[i] = (double)fold * projected;
    }
    total->N *= fold;
    total->vol *= fold;
    total->G *= fold;
    total->K *= fold;
    total->V_BIE *= fold;
    total->err_N *= fold;
    total->err_L *= fold;
    total->err_V *= fold;
    total->angular_error_N *= fold;
    total->theta_error_N *= fold;
    total->phi_error_N *= fold;
}

/* adds the integrals over [r0, r1] of one ray to tot (r1 < 0: to infinity) */
static void aim_ray_radial(const aim_basin_field *fd, const aim_ray_tol *tol, const double *dir, double r0, double r1,
                             double *scratch, aim_ray_accum *tot)
{
    double Z = fd->origin_Z;
    if (!(Z > 1.0)) Z = 1.0;
    double r_end = r1 < 0.0 ? 1e300 : r1;
    aim_rpanel stack[16];
    int n0 = 0;
    const double brk[9] = {1e-3 / Z, 1e-2 / Z, 0.1 / Z, 0.5 / Z, 2.0 / Z, 8.0 / Z < 1.5 ? 8.0 / Z : 1.5, 1.5, 3.5, 7.0};
    double lo = r0 > AIM_RAY_RMIN ? r0 : AIM_RAY_RMIN;
    for (int i = 0; i < 9 && lo < r_end; ++i) {
        double hi = brk[i] > r_end ? r_end : brk[i];
        if (hi > lo) {
            aim_rpanel p = {lo, hi, 0.0, 0.0, 1, 0};
            if (i < 5) { p.a = log(lo); p.b = log(hi); p.kind = 0; }
            stack[n0++] = p;
            lo = hi;
        }
    }
    if (lo < r_end) {
        if (r1 < 0.0) {
            aim_rpanel p = {0.0, 1.0, lo, 0.0, 2, 0};
            stack[n0++] = p;
        } else {
            aim_rpanel p = {log(lo), log(r_end), 0.0, 0.0, 0, 0};
            stack[n0++] = p;
        }
    }
    int32_t max_depth = (fd->ray_max_depth > 0) ? fd->ray_max_depth : AIM_RAY_DEPTH;
    if (max_depth < 2) max_depth = 2;
    if (max_depth > 30) max_depth = 30;
    aim_rpanel work_stack[AIM_RAY_DEPTH + 2];
    aim_rpanel *work = (max_depth <= AIM_RAY_DEPTH)
        ? work_stack
        : (aim_rpanel *)malloc((size_t)(max_depth + 2) * sizeof(aim_rpanel));
    if (!work) return;
    /* each initial panel gets an equal share of the per-steradian tolerance */
    double per = 1.0 / (4.0 * AIM_PI) / 8.0;
    double share_N = tol->N * per, share_L = tol->L * per, share_E = tol->E * per;
    for (int ip = 0; ip < n0; ++ip) {
        int sp = 0;
        work[sp++] = stack[ip];
        while (sp > 0) {
            aim_rpanel p = work[--sp];
            aim_ray_accum k;
            double dN, dL, dV;
            aim_ray_panel(fd, dir, &p, scratch, &k, &dN, &dL, &dV);
            double scale = ldexp(1.0, -p.depth);
            int good = dN <= share_N * scale && dL <= share_L * scale && dV <= share_E * scale;
            if (!good && p.depth < max_depth) {
                tot->n_points += k.n_points;
                double c = 0.5 * (p.a + p.b);
                aim_rpanel right = p, left = p;
                right.a = c; left.b = c;
                right.depth = left.depth = p.depth + 1;
                work[sp++] = right;
                work[sp++] = left;
                continue;
            }
            k.err_N = dN;
            k.err_L = dL;
            k.err_V = dV;
            k.n_unconverged = good ? 0 : 1;
            aim_ray_accum_add(tot, &k, 1.0);
        }
    }
    if (work != work_stack) free(work);
}

static void aim_ray_panel_rv(const aim_rpanel *pn, double v, double *rv_out, double *drdv_out)
{
    if (pn->kind == 0) {
        const double rv = exp(v);
        *rv_out = rv;
        *drdv_out = rv;
    } else if (pn->kind == 1) {
        *rv_out = v;
        *drdv_out = 1.0;
    } else {
        const double om = 1.0 - v;
        const double sc = pn->sc > 0.0 ? pn->sc : (pn->r0 > 2.0 ? pn->r0 : 2.0);
        *rv_out = pn->r0 + sc * v / om;
        *drdv_out = sc / (om * om);
    }
}

static double aim_ray_tail_scale(const aim_basin_field *fd, const double dir[3], double r0)
{
    const double unit = aim_unit(fd);
    double r_box = DBL_MAX;
    for (int q = 0; q < 3; ++q) {
        const double ad = fabs(dir[q]);
        if (ad <= 1e-18) continue;
        const double avail = (AIM_COORD_MAX - fabs(unit * fd->origin[q])) / unit;
        if (!(avail > 0.0) || !isfinite(avail)) return 0.0;
        const double rq = avail / ad;
        if (rq < r_box) r_box = rq;
    }
    const double r_safe = 0.95 * r_box;
    const double sc_cap = (r_safe > r0) ? ((r_safe - r0) / 234.0) : 0.0;
    const double sc_def = r0 > 2.0 ? r0 : 2.0;
    return sc_def < sc_cap ? sc_def : sc_cap;
}

static int aim_ray_split_rpanel(
    const aim_basin_field *fd, const double dir[3], const aim_rpanel *p,
    double v_cut, int32_t next_depth, aim_rpanel *left_out, aim_rpanel *right_out)
{
    static const double xk_outer = 0.991455371120812639206854697526329;
    if (p->kind == 2 && p->b == 1.0) {
        double r_lo = p->r0, dr_lo = 0.0, r_cut = 0.0, dr_cut = 0.0;
        if (p->a > 0.0) aim_ray_panel_rv(p, p->a, &r_lo, &dr_lo);
        aim_ray_panel_rv(p, v_cut, &r_cut, &dr_cut);
        if (!(r_lo > 0.0) || !isfinite(r_lo) || !isfinite(r_cut) ||
            !(r_cut > r_lo * (1.0 + 1e-12))) return 0;
        const double sc_right = aim_ray_tail_scale(fd, dir, r_cut);
        if (!(sc_right > 1e-9 * fmax(1.0, r_cut))) return 0;
        const aim_rpanel right = {0.0, 1.0, r_cut, sc_right, 2, next_depth};
        const double vm = 0.5 * (right.a + right.b) + 0.5 * (right.b - right.a) * xk_outer;
        double rv_max = 0.0, dr_max = 0.0;
        aim_ray_panel_rv(&right, vm, &rv_max, &dr_max);
        if (!isfinite(rv_max) || !(rv_max >= 0.0)) return 0;
        const double pt[3] = {
            fd->origin[0] + rv_max * dir[0],
            fd->origin[1] + rv_max * dir[1],
            fd->origin[2] + rv_max * dir[2]
        };
        if (!aim_basin_physical_coords_ok(fd, pt)) return 0;
        const aim_rpanel left = {log(r_lo), log(r_cut), 0.0, 0.0, 0, next_depth};
        *left_out = left;
        *right_out = right;
        return 1;
    }
    aim_rpanel left = *p, right = *p;
    left.b = v_cut;
    right.a = v_cut;
    left.depth = right.depth = next_depth;
    if (p->kind == 2) {
        const double vm = 0.5 * (right.a + right.b) + 0.5 * (right.b - right.a) * xk_outer;
        double rv_max = 0.0, dr_max = 0.0;
        aim_ray_panel_rv(&right, vm, &rv_max, &dr_max);
        if (!isfinite(rv_max) || !(rv_max >= 0.0)) return 0;
        const double pt[3] = {
            fd->origin[0] + rv_max * dir[0],
            fd->origin[1] + rv_max * dir[1],
            fd->origin[2] + rv_max * dir[2]
        };
        if (!aim_basin_physical_coords_ok(fd, pt)) return 0;
    }
    *left_out = left;
    *right_out = right;
    return 1;
}

/* Vector fields use exact point ownership at every radial node. A verified stationary saddle has no volume owner; an
 * ascent that terminates anywhere else without a capture is counted unresolved and contributes no fabricated value. */
static void aim_ray_channel_panel(const aim_basin_field *fd, void *workspace, const double *dir,
                                   const aim_rpanel *pn, double cert_lo, double cert_hi,
                                   double *scratch, int allow_early_owner_cut, int *early_owner_cut_out,
                                   aim_ray_accum *k_out,
                                   double *dN, double d_channel[AIM_BASIN_MAX_CHANNELS],
                                   int *has_owner_change_out, double *chg_v_lo_out,
                                   int32_t *chg_owner_lo_out, double *chg_v_hi_out,
                                   int32_t *chg_owner_hi_out)
{
    const int32_t n_channels = fd->channels->n_channels;
    aim_ray_accum acc;
    double gN = 0.0, g_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    const double mid = 0.5 * (pn->a + pn->b), half = 0.5 * (pn->b - pn->a);
    const double volume_floor = 0.001 * aim_unit(fd) * aim_unit(fd) * aim_unit(fd);
    memset(&acc, 0, sizeof(acc));
    acc.n_channels = n_channels;
    if (early_owner_cut_out) *early_owner_cut_out = 0;
    if (has_owner_change_out) *has_owner_change_out = 0;

    double wk_arr[15], wg_arr[15], v_arr[15], rv_arr[15], drdv_arr[15], jac_arr[15], pt_arr[15][3];
    uint8_t node_ok[15], node_done[15], node_resolved[15], node_boundary[15], node_missing[15];
    int32_t node_owner[15];
    memset(node_ok, 0, sizeof(node_ok));
    memset(node_done, 0, sizeof(node_done));
    memset(node_resolved, 0, sizeof(node_resolved));
    memset(node_boundary, 0, sizeof(node_boundary));
    memset(node_missing, 0, sizeof(node_missing));
    for (int i = 0; i < 15; ++i) {
        double x, wk, wg;
        aim_quad_g7k15_node(i, &x, &wk, &wg);
        const double v = mid + half * x;
        double rv, drdv;
        aim_ray_panel_rv(pn, v, &rv, &drdv);
        wk_arr[i] = wk;
        wg_arr[i] = wg;
        v_arr[i] = v;
        rv_arr[i] = rv;
        drdv_arr[i] = drdv;
        node_owner[i] = -1;
        jac_arr[i] = 0.0;
        if (!isfinite(rv) || !(rv >= 0.0)) {
            ++acc.n_unresolved_nodes;
            ++acc.n_coordinate_limit_nodes;
            ++acc.n_coordinate_limit_events;
            continue;
        }
        for (int q = 0; q < 3; ++q) pt_arr[i][q] = fd->origin[q] + rv * dir[q];
        if (!aim_basin_physical_coords_ok(fd, pt_arr[i])) {
            ++acc.n_unresolved_nodes;
            ++acc.n_coordinate_limit_nodes;
            ++acc.n_coordinate_limit_events;
            continue;
        }
        node_ok[i] = 1u;
    }

    /* Pass 1: classify ownership at every radial node before evaluating any field sample. */
    if (!fd->channels->sample_owner && pn->kind == 2) {
        int anchors_uniform = 1;
        int have_anchor = 0;
        int anchor_target = 0;
        for (int i = 0; i < 15; ++i) {
            if (!node_ok[i]) continue;
            if (cert_lo < cert_hi && rv_arr[i] >= cert_lo && rv_arr[i] <= cert_hi) {
                node_owner[i] = fd->target;
                node_resolved[i] = 1u;
                node_boundary[i] = 0u;
                node_missing[i] = 0u;
                node_done[i] = 1u;
                have_anchor = 1;
                anchor_target = 1;
            }
        }
        int first_u = -1, last_u = -1;
        for (int i = 0; i < 15; ++i) {
            if (!node_ok[i]) {
                anchors_uniform = 0;
                continue;
            }
            if (node_done[i]) continue;
            if (first_u < 0) first_u = i;
            last_u = i;
        }
        int anchor_idx[2];
        int n_anchor = 0;
        if (first_u >= 0) anchor_idx[n_anchor++] = first_u;
        if (last_u >= 0 && last_u != first_u) anchor_idx[n_anchor++] = last_u;
        for (int a = 0; a < n_anchor; ++a) {
            const int idx = anchor_idx[a];
            int r = 0, b = 0, m = 0;
            ++acc.work.n_radial_owner_calls;
            const int32_t o = aim_basin_owner_channels(fd, pt_arr[idx], AIM_BOUNDARY_TOL, scratch, NULL,
                                                       &r, &b, &m);
            node_owner[idx] = o;
            node_resolved[idx] = (uint8_t)(r != 0);
            node_boundary[idx] = (uint8_t)(b != 0);
            node_missing[idx] = (uint8_t)(m != 0);
            node_done[idx] = 1u;
            if (!r || b || m) {
                anchors_uniform = 0;
            } else {
                const int t = (o == fd->target);
                if (!have_anchor) {
                    have_anchor = 1;
                    anchor_target = t;
                } else if (t != anchor_target) {
                    anchors_uniform = 0;
                }
            }
        }
        if (allow_early_owner_cut && !anchors_uniform && has_owner_change_out &&
            acc.n_coordinate_limit_nodes == 0 && acc.n_unresolved_nodes == 0) {
            int done_ok = 1;
            int prev_idx = -1;
            int best_lo = -1, best_hi = -1;
            for (int i = 0; i < 15; ++i) {
                if (!node_ok[i] || !node_done[i]) continue;
                if (!node_resolved[i] || node_boundary[i] || node_missing[i]) {
                    done_ok = 0;
                    break;
                }
                if (prev_idx >= 0 &&
                    ((node_owner[i] == fd->target) != (node_owner[prev_idx] == fd->target))) {
                    if (best_lo < 0 || (i - prev_idx) < (best_hi - best_lo)) {
                        best_lo = prev_idx;
                        best_hi = i;
                    }
                }
                prev_idx = i;
            }
            if (done_ok && best_lo >= 0) {
                *has_owner_change_out = 1;
                *chg_v_lo_out = v_arr[best_lo];
                *chg_owner_lo_out = node_owner[best_lo];
                *chg_v_hi_out = v_arr[best_hi];
                *chg_owner_hi_out = node_owner[best_hi];
                if (early_owner_cut_out) *early_owner_cut_out = 1;
                acc.n_points = 0;
                *dN = 0.0;
                memset(d_channel, 0, sizeof(double) * (size_t)n_channels);
                *k_out = acc;
                return;
            }
        }
        const double tail_tol = (pn->kind == 2 && pn->r0 >= fmax(16.0, 4.0 * aim_basin_reach(fd)))
            ? AIM_PROBE_TOL : AIM_BRACKET_TOL;
        for (int i = 0; i < 15; ++i) {
            if (!node_ok[i] || node_done[i]) continue;
            if (anchors_uniform && have_anchor) {
                ++acc.work.n_radial_owner_calls;
                const int32_t fast_owner = aim_basin_owner_fast(fd, pt_arr[i], tail_tol, scratch);
                if (fast_owner >= 0 && ((fast_owner == fd->target) == anchor_target)) {
                    node_owner[i] = fast_owner;
                    node_resolved[i] = 1u;
                    node_boundary[i] = 0u;
                    node_missing[i] = 0u;
                    node_done[i] = 1u;
                    continue;
                }
            }
            int r = 0, b = 0, m = 0;
            ++acc.work.n_radial_owner_calls;
            const int32_t o = aim_basin_owner_channels(fd, pt_arr[i], AIM_BOUNDARY_TOL, scratch, NULL,
                                                       &r, &b, &m);
            node_owner[i] = o;
            node_resolved[i] = (uint8_t)(r != 0);
            node_boundary[i] = (uint8_t)(b != 0);
            node_missing[i] = (uint8_t)(m != 0);
            node_done[i] = 1u;
        }
    } else {
        for (int i = 0; i < 15; ++i) {
            if (!node_ok[i]) continue;
            if (!fd->channels->sample_owner && pn->kind != 2 &&
                cert_lo < cert_hi && rv_arr[i] >= cert_lo && rv_arr[i] <= cert_hi) {
                node_owner[i] = fd->target;
                node_resolved[i] = 1u;
                node_boundary[i] = 0u;
                node_missing[i] = 0u;
            } else {
                int r = 0, b = 0, m = 0;
                ++acc.work.n_radial_owner_calls;
                const int32_t o = aim_basin_owner_channels(fd, pt_arr[i], AIM_BOUNDARY_TOL, scratch, NULL,
                                                           &r, &b, &m);
                node_owner[i] = o;
                node_resolved[i] = (uint8_t)(r != 0);
                node_boundary[i] = (uint8_t)(b != 0);
                node_missing[i] = (uint8_t)(m != 0);
            }
            node_done[i] = 1u;
        }
    }

    int prev_have = 0;
    double prev_v = 0.0;
    int32_t prev_owner = -1;
    for (int i = 0; i < 15; ++i) {
        if (!node_ok[i]) continue;
        if (node_missing[i]) ++acc.n_unlisted_max_nodes;
        if (!node_resolved[i]) {
            ++acc.work.n_radial_owner_failures;
            ++acc.n_unresolved_nodes;
            continue;
        }
        const double jac = half * drdv_arr[i] * rv_arr[i] * rv_arr[i];
        if (!(jac >= 0.0) || !isfinite(jac)) {
            ++acc.n_unresolved_nodes;
            node_ok[i] = 0u;
            continue;
        }
        jac_arr[i] = jac;
        if (node_boundary[i]) continue;
        const int32_t owner = node_owner[i];
        const int same_class = fd->channels->sample_owner
            ? (owner == prev_owner)
            : ((owner == fd->target) == (prev_owner == fd->target));
        if (prev_have && !same_class && has_owner_change_out && !*has_owner_change_out) {
            *has_owner_change_out = 1;
            *chg_v_lo_out = prev_v;
            *chg_owner_lo_out = prev_owner;
            *chg_v_hi_out = v_arr[i];
            *chg_owner_hi_out = owner;
        }
        prev_have = 1;
        prev_v = v_arr[i];
        prev_owner = owner;
    }

    if (allow_early_owner_cut && has_owner_change_out && *has_owner_change_out &&
        acc.n_coordinate_limit_nodes == 0 && acc.n_unresolved_nodes == 0) {
        if (early_owner_cut_out) *early_owner_cut_out = 1;
        acc.n_points = 0;
        *dN = 0.0;
        memset(d_channel, 0, sizeof(double) * (size_t)n_channels);
        *k_out = acc;
        return;
    }

    /* Pass 2: accumulate field samples in exact node order. */
    for (int i = 0; i < 15; ++i) {
        if (!node_ok[i] || !node_resolved[i]) continue;
        const double jac = jac_arr[i];
        const double wk = wk_arr[i];
        const double wg = wg_arr[i];
        const double rv = rv_arr[i];
        const double *pt = pt_arr[i];
        const int32_t owner = node_owner[i];
        double values[AIM_BASIN_MAX_CHANNELS] = {0.0}, rho = NAN;
        if (node_boundary[i]) {
            const int32_t sample_status = fd->channels->sample_owner
                ? fd->channels->sample_owner(fd->channels->shared, workspace, owner, pt, values, &rho)
                : fd->channels->sample(fd->channels->shared, workspace, pt, values, &rho);
            if (sample_status != AIM_OK || !isfinite(rho) || rho < 0.0) {
                ++acc.n_unresolved_nodes;
                continue;
            }
            ++acc.n_stationary_boundary_nodes;
            acc.stationary_boundary_weight += wk * jac * rho;
            continue;
        }
        if (!fd->channels->sample_owner && owner != fd->target) continue;
        const int32_t sample_status = fd->channels->sample_owner
            ? fd->channels->sample_owner(fd->channels->shared, workspace, owner, pt, values, &rho)
            : fd->channels->sample(fd->channels->shared, workspace, pt, values, &rho);
        if (sample_status != AIM_OK || !isfinite(rho) || rho < 0.0 || !aim_all_finite(values, n_channels)) {
            ++acc.n_unresolved_nodes;
            continue;
        }
        const double w = wk * jac;
        acc.N += w * rho;
        for (int q = 0; q < 3; ++q) acc.dip[q] -= w * (rv * dir[q]) * rho;
        if (rho >= volume_floor) acc.vol += w;
        for (int32_t ch = 0; ch < n_channels; ++ch) acc.channel[ch] += w * values[ch];
        const double q = wg * jac;
        gN += q * rho;
        for (int32_t ch = 0; ch < n_channels; ++ch) g_channel[ch] += q * values[ch];
    }
    acc.n_points = 15;
    if (!isfinite(acc.N) || !isfinite(gN) || !isfinite(acc.vol) || !aim_all_finite(acc.dip, 3) ||
        !aim_all_finite(acc.channel, n_channels) || !aim_all_finite(g_channel, n_channels)) {
        ++acc.n_unresolved_nodes;
    }
    *dN = fabs(acc.N - gN);
    for (int32_t ch = 0; ch < n_channels; ++ch) d_channel[ch] = fabs(acc.channel[ch] - g_channel[ch]);
    *k_out = acc;
}

static int aim_ray_bisect_panel_owner_change(
    const aim_basin_field *fd, const double *dir, const aim_rpanel *pn,
    double v_lo, int32_t owner_lo, double v_hi, int32_t owner_hi,
    double *scratch, aim_ray_work *work, double *v_cut_out)
{
    (void)owner_hi;
    int hit_boundary = 0;
    double v_cut = 0.0;
    {
        double a = v_lo, b = v_hi;
        if (fd->guide) {
            double ga = a, gb = b;
            int g_ok = 1;
            for (int step = 0; step < 24; ++step) {
                const double tol_v = (pn->kind == 2)
                    ? (1e-8 * fmax(1e-12, 1.0 - ga))
                    : (1e-8 * (1.0 + fabs(ga)));
                if (gb - ga <= 16.0 * tol_v) break;
                const double vm = 0.5 * (ga + gb);
                double rv, drdv;
                aim_ray_panel_rv(pn, vm, &rv, &drdv);
                if (!isfinite(rv) || !(rv >= 0.0)) { g_ok = 0; break; }
                double pt[3];
                for (int q = 0; q < 3; ++q) pt[q] = fd->origin[q] + rv * dir[q];
                if (!aim_basin_physical_coords_ok(fd, pt)) { g_ok = 0; break; }
                const int32_t og = aim_basin_owner_fast(fd->guide, pt, AIM_BRACKET_TOL, scratch);
                if (og < 0) { g_ok = 0; break; }
                const int same_g = fd->channels->sample_owner
                    ? (og == owner_lo)
                    : ((og == fd->target) == (owner_lo == fd->target));
                if (same_g) ga = vm;
                else gb = vm;
            }
            if (g_ok && 8.0 * (gb - ga) <= (b - a)) {
                double ra, dra, rb, drb, pta[3], ptb[3];
                aim_ray_panel_rv(pn, ga, &ra, &dra);
                aim_ray_panel_rv(pn, gb, &rb, &drb);
                if (isfinite(ra) && ra >= 0.0 && isfinite(rb) && rb >= 0.0) {
                    for (int q = 0; q < 3; ++q) {
                        pta[q] = fd->origin[q] + ra * dir[q];
                        ptb[q] = fd->origin[q] + rb * dir[q];
                    }
                    if (aim_basin_physical_coords_ok(fd, pta) && aim_basin_physical_coords_ok(fd, ptb)) {
                        int r_a = 0, b_a = 0, m_a = 0, r_b = 0, b_b = 0, m_b = 0;
                        int32_t oa = owner_lo, ob = owner_hi;
                        if (ga == v_lo) { r_a = 1; }
                        else {
                            ++work->n_radial_owner_calls;
                            oa = aim_basin_owner_channels(fd, pta, AIM_BOUNDARY_TOL, scratch, NULL,
                                                          &r_a, &b_a, &m_a);
                            if (!r_a) ++work->n_radial_owner_failures;
                        }
                        if (r_a && !b_a && !m_a) {
                            if (gb == v_hi) { r_b = 1; }
                            else {
                                ++work->n_radial_owner_calls;
                                ob = aim_basin_owner_channels(fd, ptb, AIM_BOUNDARY_TOL, scratch, NULL,
                                                              &r_b, &b_b, &m_b);
                                if (!r_b) ++work->n_radial_owner_failures;
                            }
                        }
                        if (r_a && !b_a && !m_a && r_b && !b_b && !m_b) {
                            const int a_same = fd->channels->sample_owner
                                ? (oa == owner_lo) : ((oa == fd->target) == (owner_lo == fd->target));
                            const int b_same = fd->channels->sample_owner
                                ? (ob == owner_lo) : ((ob == fd->target) == (owner_lo == fd->target));
                            if (a_same && !b_same) {
                                a = ga;
                                b = gb;
                                v_lo = ga;
                                v_hi = gb;
                                owner_hi = ob;
                            }
                        }
                    }
                }
            }
        }
        for (int step = 0; step < 32; ++step) {
            const double tol_v = (pn->kind == 2)
                ? (1e-8 * fmax(1e-12, 1.0 - a))
                : (1e-8 * (1.0 + fabs(a)));
            if (b - a <= tol_v) break;
            const double vm = 0.5 * (a + b);
            double rv, drdv;
            aim_ray_panel_rv(pn, vm, &rv, &drdv);
            if (!isfinite(rv) || !(rv >= 0.0)) break;
            double pt[3];
            for (int q = 0; q < 3; ++q) pt[q] = fd->origin[q] + rv * dir[q];
            if (!aim_basin_physical_coords_ok(fd, pt)) break;
            const int32_t om_fast = aim_basin_owner_fast(
                fd, pt, (b - a > 64.0 * tol_v) ? AIM_BRACKET_TOL : AIM_BOUNDARY_TOL, scratch);
            if (om_fast < 0) break;
            const int same_fast = fd->channels->sample_owner
                ? (om_fast == owner_lo)
                : ((om_fast == fd->target) == (owner_lo == fd->target));
            if (same_fast) a = vm;
            else b = vm;
        }
        if (8.0 * (b - a) <= (v_hi - v_lo)) {
            int a_ok = (a == v_lo), b_ok = (b == v_hi);
            int32_t oa = owner_lo, ob = owner_hi;
            if (!a_ok) {
                double rv, drdv, pt[3];
                aim_ray_panel_rv(pn, a, &rv, &drdv);
                if (isfinite(rv) && rv >= 0.0) {
                    for (int q = 0; q < 3; ++q) pt[q] = fd->origin[q] + rv * dir[q];
                    if (aim_basin_physical_coords_ok(fd, pt)) {
                        int resolved = 0, boundary = 0, missing_topology = 0;
                        ++work->n_radial_owner_calls;
                        oa = aim_basin_owner_channels(fd, pt, AIM_BOUNDARY_TOL, scratch, NULL,
                                                      &resolved, &boundary, &missing_topology);
                        if (!resolved) ++work->n_radial_owner_failures;
                        else if (missing_topology) return 0;
                        else if (boundary) { v_cut = a; hit_boundary = 1; }
                        else a_ok = 1;
                    }
                }
            }
            if (!hit_boundary && !b_ok) {
                double rv, drdv, pt[3];
                aim_ray_panel_rv(pn, b, &rv, &drdv);
                if (isfinite(rv) && rv >= 0.0) {
                    for (int q = 0; q < 3; ++q) pt[q] = fd->origin[q] + rv * dir[q];
                    if (aim_basin_physical_coords_ok(fd, pt)) {
                        int resolved = 0, boundary = 0, missing_topology = 0;
                        ++work->n_radial_owner_calls;
                        ob = aim_basin_owner_channels(fd, pt, AIM_BOUNDARY_TOL, scratch, NULL,
                                                      &resolved, &boundary, &missing_topology);
                        if (!resolved) ++work->n_radial_owner_failures;
                        else if (missing_topology) return 0;
                        else if (boundary) { v_cut = b; hit_boundary = 1; }
                        else b_ok = 1;
                    }
                }
            }
            if (!hit_boundary && a_ok && b_ok) {
                const int a_same = fd->channels->sample_owner
                    ? (oa == owner_lo) : ((oa == fd->target) == (owner_lo == fd->target));
                const int b_same = fd->channels->sample_owner
                    ? (ob == owner_lo) : ((ob == fd->target) == (owner_lo == fd->target));
                if (a_same && !b_same) {
                    v_lo = a;
                    v_hi = b;
                    owner_hi = ob;
                }
            }
        }
    }
    for (int step = 0; !hit_boundary && step < 36; ++step) {
        const double tol_v = (pn->kind == 2)
            ? (1e-8 * fmax(1e-12, 1.0 - v_lo))
            : (1e-8 * (1.0 + fabs(v_lo)));
        if (v_hi - v_lo <= tol_v) break;
        const double vm = 0.5 * (v_lo + v_hi);
        double rv, drdv;
        aim_ray_panel_rv(pn, vm, &rv, &drdv);
        if (!isfinite(rv) || !(rv >= 0.0)) return 0;
        double pt[3];
        for (int q = 0; q < 3; ++q) pt[q] = fd->origin[q] + rv * dir[q];
        if (!aim_basin_physical_coords_ok(fd, pt)) return 0;
        int resolved = 0, boundary = 0, missing_topology = 0;
        ++work->n_radial_owner_calls;
        const int32_t om = aim_basin_owner_channels(fd, pt, AIM_BOUNDARY_TOL, scratch, NULL,
                                                    &resolved, &boundary, &missing_topology);
        if (!resolved) {
            ++work->n_radial_owner_failures;
            return 0;
        }
        if (missing_topology) return 0;
        if (boundary) {
            v_cut = vm;
            hit_boundary = 1;
            break;
        }
        if (fd->channels->sample_owner) {
            if (om == owner_lo) v_lo = vm;
            else { v_hi = vm; owner_hi = om; }
        } else {
            if ((om == fd->target) == (owner_lo == fd->target)) v_lo = vm;
            else v_hi = vm;
        }
    }
    if (!hit_boundary) v_cut = 0.5 * (v_lo + v_hi);
    const double span = pn->b - pn->a;
    if (!(span > 0.0) || !(v_cut > pn->a + 1e-13 * span && v_cut < pn->b - 1e-13 * span)) return 0;
    *v_cut_out = v_cut;
    return 1;
}

/* Adds [r0,r1], or the compactified [r0,infinity) tail when r1 is negative. Every 15-point panel node is classified;
 * no density threshold or last-owner extrapolation limits the vector field. */
static void aim_basin_channel_panel_progress(
    const aim_basin_field *fd, void *workspace, int32_t panel_depth, int32_t disposition,
    double density_error, double density_budget, const double *channel_errors,
    const aim_ray_tol *tol, double per, double scale)
{
    if (!fd->channels || !fd->channels->panel_progress) return;
    double channel_budget[AIM_BASIN_MAX_CHANNELS];
    for (int32_t ch = 0; ch < fd->channels->n_channels; ++ch)
        channel_budget[ch] = tol->channel_abs[ch] * per * scale;
    fd->channels->panel_progress(fd->channels->shared, workspace, fd->target, panel_depth, disposition,
                                 density_error, density_budget, channel_errors, channel_budget);
}

static void aim_ray_radial_channels(const aim_basin_field *fd, const aim_ray_tol *tol, void *workspace,
                                      const double *dir, double r0, double r1,
                                      double cert_lo, double cert_hi, double *scratch,
                                      aim_ray_accum *tot)
{
    double Z = fd->origin_Z;
    if (!(Z > 1.0)) Z = 1.0;
    const double r_end = r1 < 0.0 ? 1e300 : r1;
    aim_rpanel initial[24];
    int n_initial = 0;
    double lo = r0 > AIM_RAY_RMIN ? r0 : AIM_RAY_RMIN;
    const double pbrk[6] = {0.03 / Z, 0.25 / Z, 1.2 / Z, 0.9, 3.2, 11.0};
    if (fd->origin_zeta > 0.0 && isfinite(fd->origin_zeta)) {
        const double r_nuc2 = 2.0 / sqrt(fd->origin_zeta);
        if (r_nuc2 > lo && r_nuc2 < pbrk[0] && lo < r_end) {
            const double hi0 = r_nuc2 > r_end ? r_end : r_nuc2;
            if (hi0 > lo) {
                const aim_rpanel p = {log(lo), log(hi0), 0.0, 0.0, 0, 0};
                initial[n_initial++] = p;
                lo = hi0;
            }
            if (lo < r_end && 64.0 * r_nuc2 < pbrk[0]) {
                const double r_mid = sqrt(r_nuc2 * pbrk[0]);
                const double hi1 = r_mid > r_end ? r_end : r_mid;
                if (hi1 > lo) {
                    const aim_rpanel p = {log(lo), log(hi1), 0.0, 0.0, 0, 0};
                    initial[n_initial++] = p;
                    lo = hi1;
                }
            }
        }
    }
    for (int i = 0; i < 6 && lo < r_end; ++i) {
        const double hi = pbrk[i] > r_end ? r_end : pbrk[i];
        if (hi > lo) {
            aim_rpanel p = {lo, hi, 0.0, 0.0, 1, 0};
            if (i != 4) { p.a = log(lo); p.b = log(hi); p.kind = 0; }
            initial[n_initial++] = p;
            lo = hi;
        }
    }
    if (lo < r_end) {
        if (r1 < 0.0) {
            const double sc_tail = aim_ray_tail_scale(fd, dir, lo);
            if (sc_tail > 0.0) {
                const aim_rpanel p = {0.0, 1.0, lo, sc_tail, 2, 0};
                initial[n_initial++] = p;
            }
        } else {
            const aim_rpanel p = {log(lo), log(r_end), 0.0, 0.0, 0, 0};
            initial[n_initial++] = p;
        }
    }
    int32_t max_depth = fd->ray_max_depth > 0 ? fd->ray_max_depth : AIM_RAY_DEPTH;
    if (max_depth < 2) max_depth = 2;
    if (max_depth > 30) max_depth = 30;
    /* Depth-first bisection retains at most max_depth + 1 pending panels plus bounded owner cuts. */
    aim_rpanel work[48];
    const double per = 1.0 / (4.0 * AIM_PI) / 8.0;
    const double share_N = tol->N * per;
    for (int ip = 0; ip < n_initial; ++ip) {
        int32_t owner_cuts = 0;
        const int32_t max_owner_cuts = 8;
        int sp = 0;
        work[sp++] = initial[ip];
        while (sp > 0) {
            aim_rpanel p = work[--sp];
            aim_ray_accum k;
            double dN, d_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
            int has_owner_change = 0;
            double chg_v_lo = 0.0, chg_v_hi = 0.0;
            int32_t chg_owner_lo = -1, chg_owner_hi = -1;
            const int out_of_time = aim_basin_budget_spent(fd); /* later panels are accepted unconverged, not subdivided */
            const int allow_early_cut = (!out_of_time && owner_cuts < max_owner_cuts && sp + 2 <= 48);
            int early_owner_cut = 0;
            aim_ray_channel_panel(fd, workspace, dir, &p, cert_lo, cert_hi, scratch,
                                  allow_early_cut, &early_owner_cut, &k, &dN, d_channel,
                                  &has_owner_change, &chg_v_lo, &chg_owner_lo, &chg_v_hi, &chg_owner_hi);
            const double scale = ldexp(1.0, -p.depth);
            if (early_owner_cut) {
                double v_cut = 0.0;
                aim_rpanel left, right;
                if (aim_ray_bisect_panel_owner_change(fd, dir, &p, chg_v_lo, chg_owner_lo,
                                                      chg_v_hi, chg_owner_hi, scratch, &tot->work, &v_cut) &&
                    aim_ray_split_rpanel(fd, dir, &p, v_cut, p.depth, &left, &right)) {
                    if (fd->channels->panel_progress)
                        aim_basin_channel_panel_progress(fd, workspace, p.depth, 0, dN, share_N * scale,
                                                         d_channel, tol, per, scale);
                    tot->n_points += k.n_points;
                    aim_ray_work_add(&tot->work, &k.work);
                    work[sp++] = right;
                    work[sp++] = left;
                    ++owner_cuts;
                    continue;
                }
                aim_ray_channel_panel(fd, workspace, dir, &p, cert_lo, cert_hi, scratch,
                                      0, NULL, &k, &dN, d_channel,
                                      &has_owner_change, &chg_v_lo, &chg_owner_lo, &chg_v_hi, &chg_owner_hi);
            }
            int good = k.n_unresolved_nodes == 0 && dN <= share_N * scale;
            for (int32_t ch = 0; ch < fd->channels->n_channels; ++ch)
                if (d_channel[ch] > tol->channel_abs[ch] * per * scale) good = 0;
            if (!good && !out_of_time && k.n_coordinate_limit_nodes == 0 && k.n_unresolved_nodes == 0 &&
                has_owner_change && owner_cuts < max_owner_cuts && sp + 2 <= 48) {
                double v_cut = 0.0;
                aim_rpanel left, right;
                if (aim_ray_bisect_panel_owner_change(fd, dir, &p, chg_v_lo, chg_owner_lo,
                                                      chg_v_hi, chg_owner_hi, scratch, &tot->work, &v_cut) &&
                    aim_ray_split_rpanel(fd, dir, &p, v_cut, p.depth, &left, &right)) {
                    if (fd->channels->panel_progress)
                        aim_basin_channel_panel_progress(fd, workspace, p.depth, 0, dN, share_N * scale,
                                                         d_channel, tol, per, scale);
                    tot->n_points += k.n_points;
                    aim_ray_work_add(&tot->work, &k.work);
                    work[sp++] = right;
                    work[sp++] = left;
                    ++owner_cuts;
                    continue;
                }
            }
            if (!good && !out_of_time && k.n_coordinate_limit_nodes == 0 && p.depth < max_depth) {
                aim_rpanel left, right;
                const double mid = 0.5 * (p.a + p.b);
                if (aim_ray_split_rpanel(fd, dir, &p, mid, p.depth + 1, &left, &right)) {
                    if (fd->channels->panel_progress)
                        aim_basin_channel_panel_progress(fd, workspace, p.depth, 0, dN, share_N * scale,
                                                         d_channel, tol, per, scale);
                    tot->n_points += k.n_points;
                    /* The rejected estimate is discarded, but its exact ownership work still happened. Preserve only
                     * the work counters here; aim_ray_accum_add below remains reserved for accepted physical values. */
                    aim_ray_work_add(&tot->work, &k.work);
                    work[sp++] = right;
                    work[sp++] = left;
                    continue;
                }
            }
            if (fd->channels->panel_progress)
                aim_basin_channel_panel_progress(fd, workspace, p.depth, good ? 1 : 2, dN, share_N * scale,
                                                 d_channel, tol, per, scale);
            k.err_N = dN;
            for (int32_t ch = 0; ch < fd->channels->n_channels; ++ch) k.err_channel[ch] = d_channel[ch];
            k.n_unconverged = good ? 0 : 1;
            aim_ray_accum_add(tot, &k, 1.0);
        }
    }
}


/* ---- one direction ---- */

typedef struct aim_ray_out {
    aim_ray_accum a;   /* per steradian, in-basin segments only */
    int             unresolved;
    int             nomem; /* the ray could not be traced: an allocation failed */
    uint32_t        unresolved_causes;
    uint64_t        sig; /* which interatomic surfaces the ray meets, and in what order */
    aim_crossing  single_crossing; /* radius zero when there is no usable crossing */
} aim_ray_out;

/* integrate 0: only the signature, for rays that serve to place a change of surfaces */
static void aim_ray_eval(const aim_basin_field *fd, const aim_ray_tol *tol, const double dir[3], int integrate,
                           double *scratch, void *channel_workspace, double theta,
                           const aim_ray_hint hint[2], aim_ray_out *out)
{
    aim_basin_channel_work work_before = {0}, work_after = {0};
    if (fd->channels && fd->channels->workspace_work && channel_workspace)
        fd->channels->workspace_work(fd->channels->shared, channel_workspace, &work_before);
    int32_t max_seg = (fd->ray_max_segments > 0) ? fd->ray_max_segments : AIM_RAY_NSEG;
    if (max_seg < 4) max_seg = 4;
    if (max_seg > 512) max_seg = 512;
    double seg_stack[2 * AIM_RAY_NSEG + 2];
    aim_crossing cross_stack[2 * AIM_RAY_NSEG];
    double *seg = (max_seg <= AIM_RAY_NSEG)
        ? seg_stack : (double *)malloc((size_t)(2 * max_seg + 2) * sizeof(double));
    aim_crossing *cross = (max_seg <= AIM_RAY_NSEG)
        ? cross_stack : (aim_crossing *)malloc((size_t)(2 * max_seg) * sizeof(aim_crossing));
    if (!seg || !cross) {
        if (seg != seg_stack) free(seg);
        if (cross != cross_stack) free(cross);
        memset(out, 0, sizeof(*out));
        out->nomem = 1;
        out->unresolved = 1;
        return;
    }
    int n_cross = 0, overflow = 0, unresolved = 0, missing_topology = 0, coordinate_limit = 0;
    uint32_t unresolved_causes = 0;
    int complement_checks = 0, complement_pockets = 0;
    double r_far = 0.0;
    memset(out, 0, sizeof(*out));
    int ns = aim_ray_segments(fd, dir, fd->channels ? 0 : fd->compute_bie, integrate, scratch, theta, hint, max_seg,
                              seg, cross, &n_cross, &overflow, &unresolved, &r_far,
                              &missing_topology, &coordinate_limit, &unresolved_causes,
                              &complement_checks, &complement_pockets, &out->a.work);
    for (int32_t stage = 0; stage < AIM_RAY_PROBE_STAGE_COUNT; ++stage) {
        if (integrate == 1) {
            out->a.work.n_integrated_owner_probe_calls[stage] = out->a.work.n_owner_probe_calls[stage];
            out->a.work.n_integrated_owner_probe_failures[stage] = out->a.work.n_owner_probe_failures[stage];
        } else {
            out->a.work.n_signature_owner_probe_calls[stage] = out->a.work.n_owner_probe_calls[stage];
            out->a.work.n_signature_owner_probe_failures[stage] = out->a.work.n_owner_probe_failures[stage];
        }
    }
    if (ns < 0) { /* no ray at all: the caller returns AIM_ERR_NOMEM */
        if (seg != seg_stack) free(seg);
        if (cross != cross_stack) free(cross);
        out->nomem = 1;
        out->unresolved = 1;
        return;
    }
    out->unresolved = unresolved || overflow;
    out->unresolved_causes = unresolved_causes;
    out->a.n_complement_probe_checks = complement_checks;
    out->a.n_complement_pockets = complement_pockets;
    for (int32_t q = 0; q < AIM_RAY_CAUSE_COUNT; ++q) {
        if (unresolved_causes & (UINT32_C(1) << q)) out->a.n_ray_cause[q] = 1;
    }
    if (fd->channels) {
        out->a.n_channels = fd->channels->n_channels;
        if (out->unresolved) {
            out->a.n_unresolved_nodes = 1;
            out->a.n_unresolved_rays = 1;
        }
        if (missing_topology) out->a.n_unlisted_max_nodes = 1;
        if (coordinate_limit) out->a.n_coordinate_limit_events = 1;
    }
    if (!out->unresolved && n_cross == 1) out->single_crossing = cross[0];
    if (integrate == 1 && fd->channels) {
        const int single_target_cert = !fd->channels->sample_owner && !out->unresolved;
        for (int k = 0; k < ns; ++k) {
            double cert_lo = 1.0, cert_hi = 0.0;
            if (single_target_cert && seg[2 * k + 1] > seg[2 * k]) {
                cert_lo = seg[2 * k] == 0.0 ? 0.0 : seg[2 * k] + 16.0 * aim_ray_bracket_width(seg[2 * k]);
                cert_hi = seg[2 * k + 1] - 16.0 * aim_ray_bracket_width(seg[2 * k + 1]);
            }
            aim_ray_radial_channels(fd, tol, channel_workspace, dir, seg[2 * k], seg[2 * k + 1],
                                    cert_lo, cert_hi, scratch, &out->a);
        }
        /* Every target gets its own compactified exterior. The last finite owner is never extended to infinity. */
        aim_ray_radial_channels(fd, tol, channel_workspace, dir, r_far, -1.0, 1.0, 0.0, scratch, &out->a);
    } else {
        for (int k = 0; integrate == 1 && k < ns; ++k) {
            aim_ray_radial(fd, tol, dir, seg[2 * k], seg[2 * k + 1], scratch, &out->a);
        }
    }
    if (fd->channels && fd->channels->workspace_work && channel_workspace) {
        fd->channels->workspace_work(fd->channels->shared, channel_workspace, &work_after);
        if (work_after.n_point_samples >= work_before.n_point_samples)
            out->a.work.n_channel_point_samples = work_after.n_point_samples - work_before.n_point_samples;
        if (work_after.n_density_evaluations >= work_before.n_density_evaluations)
            out->a.work.n_density_evaluations = work_after.n_density_evaluations - work_before.n_density_evaluations;
        if (work_after.n_bie_evaluations >= work_before.n_bie_evaluations)
            out->a.work.n_bie_evaluations = work_after.n_bie_evaluations - work_before.n_bie_evaluations;
    }
    out->a.n_unconverged += overflow;
    /* crossings of negligible density do not shape the integrand */
    uint64_t sig = 1;
    const int all_owner_channels = fd->channels && fd->channels->sample_owner;
    double feature = AIM_RAY_FEATURE * (aim_unit(fd) < 1.0 ? aim_unit(fd) : 1.0);
    for (int k = 0; k < n_cross; ++k) {
        double r = cross[k].r;
        double pt[3] = {fd->origin[0] + r * dir[0], fd->origin[1] + r * dir[1], fd->origin[2] + r * dir[2]};
        if (!fd->channels && fd->density(fd->user, pt, scratch) * r * r < feature) continue;
        if (all_owner_channels) {
            const uint64_t before = (uint64_t)(cross[k].owner_before + 1);
            const uint64_t after = (uint64_t)(cross[k].owner_after + 1);
            sig = sig * UINT64_C(1000003) + before * UINT64_C(65537) + after;
        } else {
            sig = sig * UINT64_C(1000003) + (uint64_t)(2 * cross[k].neighbor + (k & 1) + 1);
        }
    }
    if (seg != seg_stack) free(seg);
    if (cross != cross_stack) free(cross);
    out->sig = sig;
}

int32_t aim_basin_ray(const aim_basin_field *fd, const aim_ray_tol *t, const double dir[3], aim_ray_accum *out)
{
    double *scratch = (double *)malloc((size_t)fd->n_scratch * sizeof(double));
    if (!scratch) return AIM_ERR_NOMEM;
    void *channel_workspace = NULL;
    if (fd->channels) {
        if (fd->channels->n_channels <= 0 || fd->channels->n_channels > AIM_BASIN_MAX_CHANNELS ||
            (!fd->channels->sample && !fd->channels->sample_owner) ||
            t->n_channels != fd->channels->n_channels ||
            !(t->N > 0.0) || !isfinite(t->N)) {
            free(scratch);
            return AIM_ERR_ARG;
        }
        for (int32_t ch = 0; ch < t->n_channels; ++ch) {
            if (!(t->channel_abs[ch] > 0.0) || !isfinite(t->channel_abs[ch])) {
                free(scratch);
                return AIM_ERR_ARG;
            }
        }
        if (fd->channels->workspace_create) {
            const int32_t rc = fd->channels->workspace_create(fd->channels->shared, &channel_workspace);
            if (rc != AIM_OK) {
                if (channel_workspace && fd->channels->workspace_destroy) {
                    fd->channels->workspace_destroy(fd->channels->shared, channel_workspace);
                }
                free(scratch);
                return rc;
            }
        }
    }
    aim_ray_tol tol = *t;
    aim_ray_out o;
    aim_ray_eval(fd, &tol, dir, 1, scratch, channel_workspace, 0.0, NULL, &o);
    *out = o.a;
    out->work.n_integrated_ray_calls = 1;
    if (fd->channels && aim_unit(fd) < 1.0) {
        const double unit = aim_unit(fd);
        for (int q = 0; q < 3; ++q) out->dip[q] *= unit;
        out->vol *= unit * unit * unit;
    }
    if (fd->channels && fd->channels->workspace_destroy) {
        fd->channels->workspace_destroy(fd->channels->shared, channel_workspace);
    }
    free(scratch);
    if (o.nomem) return AIM_ERR_NOMEM;
    return fd->channels && (o.unresolved || o.a.n_unconverged > 0 || o.a.n_unresolved_nodes > 0)
        ? AIM_ERR_CONVERGE : AIM_OK;
}

/* ---- adaptive iterated cubature over the directions ----
 * Directions are (theta, phi) about a pole towards a neighbouring attractor. The integrand is smooth except where
 * a ray grazes an interatomic surface: there a pair of crossings is born and the ray integral has a square-root
 * onset, along curves on the sphere that no fixed mesh follows. Each meridian is therefore integrated by itself:
 * a scan finds the polar angles where the set of surfaces met changes, bisection places them, and they become
 * panel ends, approached with a quadratic change of variable that removes the square root. Panels are then halved,
 * largest Gauss-Kronrod difference first (at a further change of surfaces if one lies inside). The integral over
 * phi of these meridian integrals is adaptive in the same way, one meridian per node; meridians run in parallel.
 * Every decision and sum follows a fixed order, so the result does not depend on the schedule. */
#define AIM_LINE_NSCAN   64
#define AIM_LINE_NPANEL  64
#define AIM_BREAK_TOL    1e-6 /* placement of a change of surfaces, radians */
#define AIM_THETA_END    1e-6

typedef struct aim_tpanel {
    double          a, b;
    int32_t         ba, bb; /* the end is a change of surfaces */
    aim_ray_accum val;    /* Kronrod value */
    double          err_N, err_L, err_E;
    double          err_channel[AIM_BASIN_MAX_CHANNELS];
    int32_t         n_change;
    double          ch_t[2]; /* theta of the nodes around the first change inside */
    uint64_t        ch_sig;  /* signature at ch_t[0] */
} aim_tpanel;

typedef struct aim_line {
    double          phi;
    aim_ray_hint  hint[2]; /* private to this meridian, in evaluation order */
    aim_ray_accum val;
    double          err_N, err_L, err_E; /* of the rule along the meridian */
    double          err_channel[AIM_BASIN_MAX_CHANNELS];
    int64_t         n_rays;
    aim_ray_work    work;
    int64_t         n_unresolved; /* rays, placing rays included, whose segments cannot be vouched for */
    int64_t         n_unresolved_signature_rays;
    int64_t         n_unresolved_nodes;
    int64_t         n_unresolved_probe_evaluations;
    int64_t         n_surface_break_limits;
    int64_t         n_ray_cause[AIM_RAY_CAUSE_COUNT];
    int64_t         n_unlisted_max_nodes;
    int64_t         n_coordinate_limit_events;
    int64_t         n_complement_probe_checks;
    int64_t         n_complement_pockets;
    int64_t         n_meridian_signature_checks;
    int64_t         n_meridian_hidden_changes;
    int32_t         nomem;        /* some ray of the meridian could not be traced */
    int32_t         status;
} aim_line;

typedef struct aim_cub {
    const aim_basin_field *fd;
    aim_ray_tol            ray_tol;
    double                   frame[3][3]; /* e1, e2, pole */
    int32_t                  phi_fold; /* number of certified axial sectors represented by the integrated wedge */
    double                   line_N, line_L, line_E; /* tolerance of one meridian */
    double                   tol_N, tol_L, tol_E;    /* tol_L: what int (K - G) is held to, AIM_L_SLACK t->L */
    int32_t                  n_channels;
    double                   line_channel[AIM_BASIN_MAX_CHANNELS];
    double                   tol_channel[AIM_BASIN_MAX_CHANNELS];
    int32_t                  n_scan;
} aim_cub;

static void aim_line_ray(const aim_cub *c, aim_line *ln, double theta, int integrate, double *scratch,
                           void *channel_workspace, aim_ray_out *out)
{
    double st = sin(theta), ct = cos(theta), cp = cos(ln->phi), sp = sin(ln->phi), d[3];
    for (int q = 0; q < 3; ++q) d[q] = st * (cp * c->frame[0][q] + sp * c->frame[1][q]) + ct * c->frame[2][q];
    aim_ray_eval(c->fd, &c->ray_tol, d, integrate, scratch, channel_workspace, theta, ln->hint, out);
    aim_ray_work_add(&ln->work, &out->a.work);
    ln->hint[1] = ln->hint[0];
    ln->hint[0] = (aim_ray_hint){theta, out->single_crossing};
    ln->n_rays += 1;
    if (integrate == 1) ++ln->work.n_integrated_ray_calls;
    else ++ln->work.n_signature_ray_calls;
    ln->n_unresolved += out->unresolved;
    if (integrate != 1 && out->unresolved) ++ln->n_unresolved_signature_rays;
    ln->n_unresolved_nodes += out->a.n_unresolved_nodes;
    ln->n_unresolved_probe_evaluations += out->unresolved;
    for (int32_t q = 0; q < AIM_RAY_CAUSE_COUNT; ++q)
        ln->n_ray_cause[q] += out->a.n_ray_cause[q];
    ln->n_unlisted_max_nodes += out->a.n_unlisted_max_nodes;
    ln->n_coordinate_limit_events += out->a.n_coordinate_limit_events;
    ln->n_complement_probe_checks += out->a.n_complement_probe_checks;
    ln->n_complement_pockets += out->a.n_complement_pockets;
    ln->nomem |= out->nomem;
    ln->val.n_points += out->a.n_points;
}

/* the polar angles in (a, b) at which the signature changes */
static void aim_line_breaks(const aim_cub *c, aim_line *ln, double a, uint64_t sa, double b, uint64_t sb,
                              double *scratch, void *channel_workspace, double *brk, int *n, int n_break_cap)
{
    while (sa != sb && *n < n_break_cap) {
        if (b - a <= AIM_BREAK_TOL) {
            brk[(*n)++] = 0.5 * (a + b);
            return;
        }
        double m = 0.5 * (a + b);
        aim_ray_out o;
        aim_line_ray(c, ln, m, 0, scratch, channel_workspace, &o);
        aim_line_breaks(c, ln, a, sa, m, o.sig, scratch, channel_workspace, brk, n, n_break_cap);
        a = m;
        sa = o.sig;
    }
    if (sa != sb && *n >= n_break_cap) {
        ln->n_unresolved += 1; /* changes left over: do not vouch for them */
        ++ln->n_surface_break_limits;
    }
}

/* t in [0, 1] to h in [0, 1], quadratically towards an end that is a change of surfaces: a square-root onset there
 * becomes smooth */
static double aim_end_map(double t, int at0, int at1, double *dh)
{
    if (at0 && at1) { *dh = 6.0 * t * (1.0 - t); return t * t * (3.0 - 2.0 * t); }
    if (at0) { *dh = 2.0 * t; return t * t; }
    if (at1) { *dh = 2.0 * (1.0 - t); return 1.0 - (1.0 - t) * (1.0 - t); }
    *dh = 1.0;
    return t;
}

static void aim_line_panel(const aim_cub *c, aim_line *ln, aim_tpanel *p, double *scratch, void *channel_workspace)
{
    aim_ray_accum k;
    double gN = 0.0, gL = 0.0, gE = 0.0, prev_t = 0.0;
    double g_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    uint64_t prev_sig = 0;
    memset(&k, 0, sizeof(k));
    k.n_channels = c->n_channels;
    p->n_change = 0;
    for (int i = 0; i < 15; ++i) {
        double x, wk, wg;
        aim_quad_g7k15_node(i, &x, &wk, &wg);
        double dh, h = aim_end_map(0.5 + 0.5 * x, p->ba, p->bb, &dh);
        double theta = p->a + (p->b - p->a) * h;
        double jac = 0.5 * (p->b - p->a) * dh * sin(theta);
        aim_ray_out o;
        aim_line_ray(c, ln, theta, 1, scratch, channel_workspace, &o);
        o.a.n_points = 0;
        aim_ray_accum_add(&k, &o.a, wk * jac);
        gN += wg * jac * o.a.N;
        gL += wg * jac * (o.a.K - o.a.G);
        gE += wg * jac * (o.a.G + o.a.V_BIE);
        for (int32_t ch = 0; ch < c->n_channels; ++ch) g_channel[ch] += wg * jac * o.a.channel[ch];
        if (i > 0 && o.sig != prev_sig && p->n_change++ == 0) {
            p->ch_t[0] = prev_t;
            p->ch_t[1] = theta;
            p->ch_sig = prev_sig;
        }
        prev_sig = o.sig;
        prev_t = theta;
    }
    p->val = k;
    p->err_N = fabs(k.N - gN);
    p->err_L = fabs((k.K - k.G) - gL);
    p->err_E = c->fd->compute_bie ? fabs((k.G + k.V_BIE) - gE) : 0.0;
    for (int32_t ch = 0; ch < c->n_channels; ++ch) p->err_channel[ch] = fabs(k.channel[ch] - g_channel[ch]);
}

/* ---- The pieces of one meridian. aim_line_integrate (one worker, the panels refined one at a time, the worst first) and
 * aim_line_integrate_par (the axial route: the rays of every panel on all the workers, the panels refined in rounds) are made of
 * the same pieces, so that the two decide alike. ---- */

static void aim_line_reset(const aim_cub *c, aim_line *ln)
{
    memset(&ln->val, 0, sizeof(ln->val));
    ln->val.n_channels = c->n_channels;
    ln->n_rays = 0;
    memset(&ln->work, 0, sizeof(ln->work));
    ln->n_unresolved = 0;
    ln->n_unresolved_signature_rays = 0;
    ln->n_unresolved_nodes = 0;
    ln->n_unresolved_probe_evaluations = 0;
    ln->n_surface_break_limits = 0;
    memset(ln->n_ray_cause, 0, sizeof(ln->n_ray_cause));
    ln->n_unlisted_max_nodes = 0;
    ln->n_coordinate_limit_events = 0;
    ln->n_complement_probe_checks = 0;
    ln->n_complement_pockets = 0;
    ln->n_meridian_signature_checks = 0;
    ln->n_meridian_hidden_changes = 0;
}

/* The scan of the polar angle: the signature of ns + 1 rays, the bisection of every change of surfaces, and the staggered probes of the
 * intervals whose ends agree: the angles of the changes in brk[0 .. *nb_out). */
static void aim_line_scan(const aim_cub *c, aim_line *ln, double *scratch, void *channel_workspace, double *brk,
                          int *nb_out, int n_break_cap)
{
    int nb = 0, ns = c->n_scan;
    aim_ray_out prev, now;
    double scan_theta[AIM_LINE_NSCAN + 1];
    uint64_t scan_sig[AIM_LINE_NSCAN + 1];
    double tp = AIM_THETA_END;
    aim_line_ray(c, ln, tp, 0, scratch, channel_workspace, &prev);
    scan_theta[0] = tp;
    scan_sig[0] = prev.sig;
    for (int i = 1; i <= ns; ++i) {
        double t = i == ns ? AIM_PI - AIM_THETA_END : AIM_PI * i / ns;
        aim_line_ray(c, ln, t, 0, scratch, channel_workspace, &now);
        aim_line_breaks(c, ln, tp, prev.sig, t, now.sig, scratch, channel_workspace, brk, &nb, n_break_cap);
        scan_theta[i] = t;
        scan_sig[i] = now.sig;
        tp = t;
        prev = now;
    }
    if (c->n_channels > 0) {
        static const double fractions[3] = {1.0 / 3.0, 0.5, 2.0 / 3.0};
        for (int i = 0; i < ns && nb < n_break_cap; ++i) {
            if (scan_sig[i] != scan_sig[i + 1]) continue;
            for (size_t j = 0; j < sizeof(fractions) / sizeof(fractions[0]); ++j) {
                const double middle_theta = scan_theta[i] +
                    (scan_theta[i + 1] - scan_theta[i]) * fractions[j];
                aim_ray_out middle;
                ++ln->n_meridian_signature_checks;
                aim_line_ray(c, ln, middle_theta, 0, scratch, channel_workspace, &middle);
                if (middle.sig == scan_sig[i]) continue;
                ++ln->n_meridian_hidden_changes;
                aim_line_breaks(c, ln, scan_theta[i], scan_sig[i], middle_theta, middle.sig,
                                scratch, channel_workspace, brk, &nb, n_break_cap);
                aim_line_breaks(c, ln, middle_theta, middle.sig, scan_theta[i + 1], scan_sig[i + 1],
                                scratch, channel_workspace, brk, &nb, n_break_cap);
                break;
            }
        }
    }
    *nb_out = nb;
}

/* The ends of the first panels: the changes, and the thirds of the meridian where no change is near. Returns their number. */
static int aim_line_cuts(const double *brk, int nb, double *cut, int *isb)
{
    /* panel ends: the changes, and the thirds of the meridian where no change is near */
    int nc = 0, j = 0;
    for (int k = 1; k <= 2; ++k) {
        double u = AIM_PI * k / 3.0;
        while (j < nb && brk[j] < u - 0.05) { cut[nc] = brk[j++]; isb[nc++] = 1; }
        if (!(j < nb && brk[j] <= u + 0.05) && !(nc > 0 && cut[nc - 1] > u - 0.05)) { cut[nc] = u; isb[nc++] = 0; }
    }
    while (j < nb) { cut[nc] = brk[j++]; isb[nc++] = 1; }
    cut[nc] = AIM_PI;
    isb[nc++] = 0;
    return nc;
}

/* Where a panel is cut: the middle, or the change of surfaces that the scan stepped over inside it when that can be placed well inside. */
static void aim_line_split_point(const aim_cub *c, aim_line *ln, const aim_tpanel *panel, double *scratch,
                                 void *channel_workspace, double *brk, int n_break_cap, double *m_out, int *at_change_out)
{
    const aim_tpanel p = *panel;
    double m = 0.5 * (p.a + p.b);
    int at_change = 0;
    if (p.n_change) {
        /* a change that the scan stepped over: place it and end the halves on it */
        int ni = 0;
        aim_ray_out hi;
        aim_line_ray(c, ln, p.ch_t[1], 0, scratch, channel_workspace, &hi);
        aim_line_breaks(c, ln, p.ch_t[0], p.ch_sig, p.ch_t[1], hi.sig, scratch, channel_workspace,
                        brk, &ni, n_break_cap);
        if (ni && brk[0] - p.a > 4.0 * AIM_BREAK_TOL && p.b - brk[0] > 4.0 * AIM_BREAK_TOL) {
            m = brk[0];
            at_change = 1;
        } else if (c->n_channels > 0) {
            double a_fine = p.ch_t[0], b_fine = p.ch_t[1];
            uint64_t sa_fine = p.ch_sig;
            aim_ray_out o_fine;
            aim_line_ray(c, ln, b_fine, 2, scratch, channel_workspace, &o_fine);
            uint64_t sb_fine = o_fine.sig;
            if (sb_fine == sa_fine) {
                aim_line_ray(c, ln, a_fine, 2, scratch, channel_workspace, &o_fine);
                sa_fine = o_fine.sig;
            }
            if (sb_fine != sa_fine) {
                for (int it = 0; it < 32 && b_fine - a_fine > AIM_BREAK_TOL; ++it) {
                    const double mid_fine = 0.5 * (a_fine + b_fine);
                    aim_ray_out om;
                    aim_line_ray(c, ln, mid_fine, 2, scratch, channel_workspace, &om);
                    if (om.sig == sa_fine) a_fine = mid_fine;
                    else b_fine = mid_fine;
                }
                double cand = b_fine;
                if (p.b - p.a > 8.0 * AIM_BREAK_TOL) {
                    if (cand < p.a + 4.0 * AIM_BREAK_TOL) cand = p.a + 4.0 * AIM_BREAK_TOL;
                    if (cand > p.b - 4.0 * AIM_BREAK_TOL) cand = p.b - 4.0 * AIM_BREAK_TOL;
                }
                if (cand - p.a > 4.0 * AIM_BREAK_TOL && p.b - cand > 4.0 * AIM_BREAK_TOL) {
                    m = cand;
                    at_change = 1;
                }
            }
        }
    }
    *m_out = m;
    *at_change_out = at_change;
}

/* The state of the refinement: the score of every panel (score may be NULL), whether the bounds are met, whether a change of surfaces is still
 * inside a panel, and the panel with the largest score that can still be cut (-1: none). */
static void aim_line_assess(const aim_cub *c, const aim_tpanel *pan, int np, double *score, int *met_out,
                            int *topology_pending_out, int *worst_out)
{
    double eN = 0.0, eL = 0.0, eE = 0.0, worst = 0.0;
    double e_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    int w = -1;
    for (int k = 0; k < np; ++k) {
        eN += pan[k].err_N;
        eL += pan[k].err_L;
        eE += pan[k].err_E;
        for (int32_t ch = 0; ch < c->n_channels; ++ch) {
            e_channel[ch] += pan[k].err_channel[ch];
        }
    }
    int over_L = eL > c->line_L; /* L joins the choice of panel only where it misses its own bound */
    int over_channel[AIM_BASIN_MAX_CHANNELS] = {0};
    int channel_met = 1, topology_pending = 0;
    for (int32_t ch = 0; ch < c->n_channels; ++ch) {
        over_channel[ch] = e_channel[ch] > c->line_channel[ch];
        if (over_channel[ch]) channel_met = 0;
    }
    for (int k = 0; k < np; ++k) {
        const int has_interior_change = c->n_channels > 0 && pan[k].n_change > 0 &&
                                        pan[k].b - pan[k].a > 4.0 * AIM_BREAK_TOL;
        if (has_interior_change) topology_pending = 1;
        double sc = pan[k].err_N / c->line_N + (c->fd->compute_bie ? pan[k].err_E / c->line_E : 0.0) +
                    (over_L ? pan[k].err_L / c->line_L : 0.0);
        for (int32_t ch = 0; ch < c->n_channels; ++ch) {
            if (over_channel[ch]) sc += pan[k].err_channel[ch] / c->line_channel[ch];
        }
        if (has_interior_change) sc += 1.0 + (double)pan[k].n_change;
        if (score) score[k] = (pan[k].b - pan[k].a > 4.0 * AIM_BREAK_TOL) ? sc : 0.0;
        if (pan[k].b - pan[k].a > 4.0 * AIM_BREAK_TOL && sc > worst) { worst = sc; w = k; }
    }
    *met_out = eN <= c->line_N && !over_L && (!c->fd->compute_bie || eE <= c->line_E) &&
               channel_met && !topology_pending;
    *topology_pending_out = topology_pending;
    *worst_out = w;
}

/* The meridian from its panels: the sums of their values and errors, and the counters of its rays. */
static void aim_line_assemble(const aim_cub *c, aim_line *ln, const aim_tpanel *pan, int np)
{
    int64_t points = ln->val.n_points;
    memset(&ln->val, 0, sizeof(ln->val));
    ln->val.n_channels = c->n_channels;
    ln->err_N = ln->err_L = ln->err_E = 0.0;
    memset(ln->err_channel, 0, sizeof(ln->err_channel));
    for (int k = 0; k < np; ++k) {
        aim_ray_accum_add(&ln->val, &pan[k].val, 1.0);
        ln->err_N += pan[k].err_N;
        ln->err_L += pan[k].err_L;
        ln->err_E += pan[k].err_E;
        for (int32_t ch = 0; ch < c->n_channels; ++ch) ln->err_channel[ch] += pan[k].err_channel[ch];
    }
    ln->val.n_points = points;
    ln->val.work = ln->work;
    ln->val.n_unresolved_probe_evaluations = ln->n_unresolved_probe_evaluations;
    if (c->n_channels == 0) {
        ln->val.n_unresolved_nodes = ln->n_unresolved_nodes;
        ln->val.n_unresolved_rays = ln->n_unresolved;
    }
    ln->val.n_surface_break_limits = ln->n_surface_break_limits;
    ln->val.n_unresolved_signature_rays = ln->n_unresolved_signature_rays;
    ln->val.n_complement_probe_checks = ln->n_complement_probe_checks;
    ln->val.n_complement_pockets = ln->n_complement_pockets;
    ln->val.n_meridian_signature_checks = ln->n_meridian_signature_checks;
    ln->val.n_meridian_hidden_changes = ln->n_meridian_hidden_changes;
    ln->val.n_unlisted_max_nodes = ln->n_unlisted_max_nodes;
    ln->val.n_coordinate_limit_events = ln->n_coordinate_limit_events;
    memcpy(ln->val.n_ray_cause, ln->n_ray_cause, sizeof(ln->val.n_ray_cause));
    ln->val.angular_error_N = ln->err_N;
    ln->val.theta_error_N = ln->err_N;
    for (int32_t ch = 0; ch < c->n_channels; ++ch) {
        ln->val.angular_error_channel[ch] = ln->err_channel[ch];
        ln->val.theta_error_channel[ch] = ln->err_channel[ch];
    }
}


static void aim_line_integrate(const aim_cub *c, aim_line *ln, double *scratch, void *channel_workspace,
                               aim_tpanel *pan, int32_t max_npanel, double *brk, double *cut, int *isb,
                               int n_break_cap)
{
    int nb = 0;
    aim_line_reset(c, ln);
    aim_line_scan(c, ln, scratch, channel_workspace, brk, &nb, n_break_cap);
    const int nc = aim_line_cuts(brk, nb, cut, isb);
    int np = 0, blo = 0;
    double lo = 0.0;
    for (int k = 0; k < nc; ++k) {
        aim_tpanel *p = &pan[np++];
        p->a = lo; p->b = cut[k]; p->ba = blo; p->bb = isb[k];
        aim_line_panel(c, ln, p, scratch, channel_workspace);
        lo = cut[k];
        blo = isb[k];
    }
    for (;;) {
        int met = 0, topology_pending = 0, w = -1;
        aim_line_assess(c, pan, np, NULL, &met, &topology_pending, &w);
        if (met) break;
        if (w < 0 || np >= max_npanel) {
            if (topology_pending) {
                ++ln->n_surface_break_limits;
                ++ln->n_unresolved;
            }
            break;
        }
        double m = 0.0;
        int at_change = 0;
        aim_line_split_point(c, ln, &pan[w], scratch, channel_workspace, brk, n_break_cap, &m, &at_change);
        const aim_tpanel p = pan[w];
        aim_tpanel *left = &pan[w], *right = &pan[np++];
        left->a = p.a; left->b = m; left->ba = p.ba; left->bb = at_change;
        right->a = m; right->b = p.b; right->ba = at_change; right->bb = p.bb;
        aim_line_panel(c, ln, left, scratch, channel_workspace);
        aim_line_panel(c, ln, right, scratch, channel_workspace);
    }
    aim_line_assemble(c, ln, pan, np);
}

typedef struct aim_line_job {
    const aim_cub *c;
    aim_line      *lines;
#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
    aim_int        n_lines;
#  if defined(_MSC_VER) && !defined(__clang__)
    volatile long  next_line;
#  else
    atomic_int     next_line;
#  endif
    int            use_work_queue;
#endif
} aim_line_job;

static void aim_basin_frame(const aim_basin_field *fd, double e[3][3]);

/* A folded domain is defined in the certified frame. The all-owner sampler
 * can also supply a certified frame for an identity (full-sphere) orbit. */
static void aim_cub_set_frame(aim_cub *c)
{
    const aim_basin_channel_field *channels = c->fd->channels;
    if (channels && channels->symmetry_certified && (channels->sample_owner || c->phi_fold > 1))
        memcpy(c->frame, channels->ray_frame, sizeof(c->frame));
    else if (!channels && c->phi_fold > 1 && c->fd->symmetry_certified)
        memcpy(c->frame, c->fd->ray_frame, sizeof(c->frame));
    else aim_basin_frame(c->fd, c->frame);
}

static void aim_line_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_line_job *lj = (aim_line_job *)arg;
    int32_t line_npanel = (lj->c->fd->line_npanel > 0) ? lj->c->fd->line_npanel : AIM_LINE_NPANEL;
    if (line_npanel < 8) line_npanel = 8;
    if (line_npanel > 4096) line_npanel = 4096;
    /* Share the configured meridian work budget between surface breaks and adaptive panels. */
    const size_t break_cap = (size_t)(line_npanel - 3);
    const size_t cut_cap = break_cap + 3u;
    const size_t pan_cap = (size_t)line_npanel + 4u;
    double *scratch = (double *)malloc((size_t)lj->c->fd->n_scratch * sizeof(double));
    aim_tpanel *pan = (aim_tpanel *)malloc(pan_cap * sizeof(aim_tpanel));
    double *brk = (double *)malloc(break_cap * sizeof(*brk));
    double *cut = (double *)malloc(cut_cap * sizeof(*cut));
    int *isb = (int *)malloc(cut_cap * sizeof(*isb));
    void *channel_workspace = NULL;
    int32_t worker_status = scratch && pan && brk && cut && isb ? AIM_OK : AIM_ERR_NOMEM;
    if (worker_status == AIM_OK && lj->c->fd->channels && lj->c->fd->channels->workspace_create) {
        worker_status = lj->c->fd->channels->workspace_create(lj->c->fd->channels->shared, &channel_workspace);
    }
    if (worker_status == AIM_OK && channel_workspace && lj->c->fd->channels &&
        lj->c->fd->channels->workspace_worker_id)
        lj->c->fd->channels->workspace_worker_id(lj->c->fd->channels->shared, channel_workspace, tid);
    {
#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
        if (lj->use_work_queue) end = lj->n_lines;
#endif
        for (aim_int i = begin; ; ++i) {
#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
            /* Meridians refine independently and can have very different costs. */
            if (lj->use_work_queue) {
#  if defined(_MSC_VER) && !defined(__clang__)
                i = (aim_int)(_InterlockedIncrement(&lj->next_line) - 1);
#  else
                i = (aim_int)atomic_fetch_add_explicit(&lj->next_line, 1, memory_order_relaxed);
#  endif
            }
#endif
            if (i >= end) break;
            if (worker_status == AIM_OK) {
                aim_line_integrate(lj->c, &lj->lines[i], scratch, channel_workspace, pan, line_npanel,
                                   brk, cut, isb, (int)break_cap);
                lj->lines[i].status = lj->lines[i].nomem ? AIM_ERR_NOMEM : AIM_OK;
            } else {
                lj->lines[i].status = worker_status;
            }
        }
    }
    if (lj->c->fd->channels && lj->c->fd->channels->workspace_destroy && channel_workspace) {
        lj->c->fd->channels->workspace_destroy(lj->c->fd->channels->shared, channel_workspace);
    }
    free(scratch);
    free(pan);
    free(brk);
    free(cut);
    free(isb);
}

/* ---- The axial route: ONE meridian, with its rays on all the workers ---------------------------------------------------------------
 * For a channel field that a caller has certified invariant under every rotation about its axis (aim_basin_channel_field.axial_meridian)
 * all the meridians of the azimuthal cubature are the same line; the cubature evaluates 45 of them (the parent cell's 15 nodes and the 30 of
 * its two children) and one meridian is a serial job. Here one meridian is integrated, with weight 2 pi, and the parallelism is in its rays:
 * the 15 rays of every theta-panel, and all the panels of a round of refinement, are a list of independent rays that the workers share
 * (a worker claims one at a time, so that the schedule does not matter), and the panels are reduced in the order of their nodes, so
 * the result does not depend on the schedule either. Before the result is used, a sentinel integrates a few rays at other azimuths: if
 * they disagree with the meridian's own, the certificate was wrong and the route is withdrawn (the full cubature runs). */

/* the polar angle, the weight factor and the Kronrod and Gauss weights of node i of a panel (the nodes of aim_line_panel) */
static void aim_panel_node(const aim_tpanel *p, int i, double *theta, double *jac, double *wk, double *wg)
{
    double x, dh;
    aim_quad_g7k15_node(i, &x, wk, wg);
    const double h = aim_end_map(0.5 + 0.5 * x, p->ba, p->bb, &dh);
    *theta = p->a + (p->b - p->a) * h;
    *jac = 0.5 * (p->b - p->a) * dh * sin(*theta);
}

/* the values and errors of a panel from its fifteen rays (the sums of aim_line_panel, in the same order of the nodes) */
static void aim_panel_reduce(const aim_cub *c, aim_tpanel *p, const aim_ray_out *outs)
{
    aim_ray_accum k;
    double gN = 0.0, gL = 0.0, gE = 0.0, prev_t = 0.0;
    double g_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    uint64_t prev_sig = 0;
    memset(&k, 0, sizeof(k));
    k.n_channels = c->n_channels;
    p->n_change = 0;
    for (int i = 0; i < 15; ++i) {
        double theta, jac, wk, wg;
        aim_panel_node(p, i, &theta, &jac, &wk, &wg);
        aim_ray_accum a = outs[i].a;
        a.n_points = 0;
        aim_ray_accum_add(&k, &a, wk * jac);
        gN += wg * jac * a.N;
        gL += wg * jac * (a.K - a.G);
        gE += wg * jac * (a.G + a.V_BIE);
        for (int32_t ch = 0; ch < c->n_channels; ++ch) g_channel[ch] += wg * jac * a.channel[ch];
        if (i > 0 && outs[i].sig != prev_sig && p->n_change++ == 0) {
            p->ch_t[0] = prev_t;
            p->ch_t[1] = theta;
            p->ch_sig = prev_sig;
        }
        prev_sig = outs[i].sig;
        prev_t = theta;
    }
    p->val = k;
    p->err_N = fabs(k.N - gN);
    p->err_L = fabs((k.K - k.G) - gL);
    p->err_E = c->fd->compute_bie ? fabs((k.G + k.V_BIE) - gE) : 0.0;
    for (int32_t ch = 0; ch < c->n_channels; ++ch) p->err_channel[ch] = fabs(k.channel[ch] - g_channel[ch]);
}

/* the counters that aim_line_ray keeps, of one ray's private line added to the meridian's */
static void aim_line_merge(aim_line *dst, const aim_line *src)
{
    aim_ray_work_add(&dst->work, &src->work);
    dst->n_rays += src->n_rays;
    dst->n_unresolved += src->n_unresolved;
    dst->n_unresolved_signature_rays += src->n_unresolved_signature_rays;
    dst->n_unresolved_nodes += src->n_unresolved_nodes;
    dst->n_unresolved_probe_evaluations += src->n_unresolved_probe_evaluations;
    for (int32_t q = 0; q < AIM_RAY_CAUSE_COUNT; ++q) dst->n_ray_cause[q] += src->n_ray_cause[q];
    dst->n_unlisted_max_nodes += src->n_unlisted_max_nodes;
    dst->n_coordinate_limit_events += src->n_coordinate_limit_events;
    dst->n_complement_probe_checks += src->n_complement_probe_checks;
    dst->n_complement_pockets += src->n_complement_pockets;
    dst->nomem |= src->nomem;
    dst->val.n_points += src->val.n_points;
}

/* the scratch and the channel workspace of one worker (as aim_line_worker makes them) */
typedef struct aim_line_ws {
    double *scratch;
    void *channel_workspace;
    int32_t status;
} aim_line_ws;

static void aim_line_ws_open(const aim_cub *c, int32_t tid, aim_line_ws *w)
{
    memset(w, 0, sizeof(*w));
    w->scratch = (double *)malloc((size_t)c->fd->n_scratch * sizeof(double));
    w->status = w->scratch ? AIM_OK : AIM_ERR_NOMEM;
    if (w->status == AIM_OK && c->fd->channels && c->fd->channels->workspace_create)
        w->status = c->fd->channels->workspace_create(c->fd->channels->shared, &w->channel_workspace);
    if (w->status == AIM_OK && w->channel_workspace && c->fd->channels && c->fd->channels->workspace_worker_id)
        c->fd->channels->workspace_worker_id(c->fd->channels->shared, w->channel_workspace, tid);
}

static void aim_line_ws_close(const aim_cub *c, aim_line_ws *w)
{
    if (c->fd->channels && c->fd->channels->workspace_destroy && w->channel_workspace)
        c->fd->channels->workspace_destroy(c->fd->channels->shared, w->channel_workspace);
    free(w->scratch);
    memset(w, 0, sizeof(*w));
}

typedef struct aim_ray_job {
    const aim_cub *c;
    const double *theta, *phi; /* [n] the rays */
    aim_ray_out *out;          /* [n] */
    aim_line *tl;              /* [n] the counters of each ray: a line that only carries aim_line_ray's bookkeeping */
    int32_t *status;           /* [n] */
    aim_int n;
#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
#  if defined(_MSC_VER) && !defined(__clang__)
    volatile long next_task;
#  else
    atomic_int next_task;
#  endif
    int use_work_queue;
#endif
} aim_ray_job;

static void aim_ray_task_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_ray_job *rj = (aim_ray_job *)arg;
    aim_line_ws ws;
    aim_line_ws_open(rj->c, tid, &ws);
#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
    if (rj->use_work_queue) end = rj->n;
#endif
    for (aim_int i = begin; ; ++i) {
#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
        /* the rays cost alike, and there may be few of them: one at a time */
        if (rj->use_work_queue) {
#  if defined(_MSC_VER) && !defined(__clang__)
            i = (aim_int)(_InterlockedIncrement(&rj->next_task) - 1);
#  else
            i = (aim_int)atomic_fetch_add_explicit(&rj->next_task, 1, memory_order_relaxed);
#  endif
        }
#endif
        if (i >= end) break;
        if (ws.status != AIM_OK) {
            rj->status[i] = ws.status;
            continue;
        }
        aim_line *tl = &rj->tl[i];
        memset(tl, 0, sizeof(*tl));
        tl->phi = rj->phi[i];
        aim_line_ray(rj->c, tl, rj->theta[i], 1, ws.scratch, ws.channel_workspace, &rj->out[i]);
        rj->status[i] = tl->nomem ? AIM_ERR_NOMEM : AIM_OK;
    }
    aim_line_ws_close(rj->c, &ws);
}

/* the rays (theta[i], phi[i]), i < n, on the workers of ctx: out[i] and the counters tl[i] of each */
static int32_t aim_rays_eval(aim_ctx *ctx, const aim_cub *c, aim_int n, const double *theta, const double *phi,
                             aim_ray_out *out, aim_line *tl)
{
    if (n <= 0) return AIM_OK;
    /* a ray that no worker took is a failure, not an AIM_OK that nobody wrote: each worker sets the status of the rays it takes */
    int32_t *status = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    if (!status) return AIM_ERR_NOMEM;
    for (aim_int i = 0; i < n; ++i) status[i] = AIM_ERR_CONVERGE;
    aim_ray_job rj;
    memset(&rj, 0, sizeof(rj));
    rj.c = c;
    rj.theta = theta;
    rj.phi = phi;
    rj.out = out;
    rj.tl = tl;
    rj.status = status;
    rj.n = n;
    aim_int ranges = n;
#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
#  if defined(_MSC_VER) && !defined(__clang__)
    rj.next_task = 0;
#  else
    atomic_init(&rj.next_task, 0);
#  endif
    rj.use_work_queue = (aim_ctx_num_threads(ctx) > 1 && n > 1 && n <= (aim_int)INT_MAX);
    if (rj.use_work_queue && ranges > aim_ctx_num_threads(ctx)) ranges = aim_ctx_num_threads(ctx);
#endif
    aim_parallel_for(ctx, ranges, aim_ray_task_worker, &rj);
    int32_t rc = AIM_OK;
    for (aim_int i = 0; i < n && rc == AIM_OK; ++i) rc = status[i];
    free(status);
    return rc;
}

/* the fifteen rays of each panel pan[list[k]] on all workers, then the panels' values and errors; the rays' counters go to ln */
static int32_t aim_panels_eval(aim_ctx *ctx, const aim_cub *c, aim_line *ln, aim_tpanel *pan, const int32_t *list, int32_t n)
{
    if (n <= 0) return AIM_OK;
    const aim_int nt = (aim_int)n * 15;
    double *theta = (double *)malloc((size_t)nt * sizeof(double)), *phi = (double *)malloc((size_t)nt * sizeof(double));
    aim_ray_out *out = (aim_ray_out *)malloc((size_t)nt * sizeof(aim_ray_out));
    aim_line *tl = (aim_line *)malloc((size_t)nt * sizeof(aim_line));
    int32_t rc = (theta && phi && out && tl) ? AIM_OK : AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        for (int32_t k = 0; k < n; ++k)
            for (int i = 0; i < 15; ++i) {
                double jac, wk, wg;
                aim_panel_node(&pan[list[k]], i, &theta[15 * k + i], &jac, &wk, &wg);
                phi[15 * k + i] = ln->phi;
            }
        rc = aim_rays_eval(ctx, c, nt, theta, phi, out, tl);
    }
    if (rc == AIM_OK) {
        for (aim_int t = 0; t < nt; ++t) aim_line_merge(ln, &tl[t]);
        for (int32_t k = 0; k < n; ++k) aim_panel_reduce(c, &pan[list[k]], out + 15 * k);
    }
    free(theta);
    free(phi);
    free(out);
    free(tl);
    return rc;
}

/* the preparation of a meridian (the signatures and the cut points) and the split points of the panels that have a change of surfaces
 * inside are serial work of a few rays: one worker, so that they run in a worker's context (workspace, one-thread BLAS) */
typedef struct aim_axial_serial_job {
    const aim_cub *c;
    aim_line *ln;
    double *brk, *cut;
    int *isb;
    int n_break_cap;
    int nb, nc;
    const aim_tpanel *pan;
    const int32_t *sel;
    int32_t n_sel;
    double *split_m;
    int *split_at_change;
    int32_t status;
} aim_axial_serial_job;

static void aim_axial_prep_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_axial_serial_job *sj = (aim_axial_serial_job *)arg;
    (void)begin;
    (void)end;
    const int32_t saved_blas = aim_linalg_parallel_worker_enter();
    aim_line_ws ws;
    aim_line_ws_open(sj->c, tid, &ws);
    if (ws.status == AIM_OK) {
        aim_line_reset(sj->c, sj->ln);
        aim_line_scan(sj->c, sj->ln, ws.scratch, ws.channel_workspace, sj->brk, &sj->nb, sj->n_break_cap);
        sj->nc = aim_line_cuts(sj->brk, sj->nb, sj->cut, sj->isb);
    }
    sj->status = ws.status;
    aim_line_ws_close(sj->c, &ws);
    aim_linalg_parallel_worker_leave(saved_blas);
}

static void aim_axial_split_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_axial_serial_job *sj = (aim_axial_serial_job *)arg;
    (void)begin;
    (void)end;
    const int32_t saved_blas = aim_linalg_parallel_worker_enter();
    aim_line_ws ws;
    aim_line_ws_open(sj->c, tid, &ws);
    if (ws.status == AIM_OK) {
        for (int32_t k = 0; k < sj->n_sel; ++k)
            aim_line_split_point(sj->c, sj->ln, &sj->pan[sj->sel[k]], ws.scratch, ws.channel_workspace, sj->brk,
                                 sj->n_break_cap, &sj->split_m[k], &sj->split_at_change[k]);
    }
    sj->status = ws.status;
    aim_line_ws_close(sj->c, &ws);
    aim_linalg_parallel_worker_leave(saved_blas);
}

/* The panels to cut in a round of refinement: by score, the largest first, the fewest such that the panels that are left meet every budget
 * of the meridian on their own (as if each cut removed the error of its panel), at least one and at most `room`, and every panel that has
 * a change of surfaces inside. The serial integrator cuts the worst panel and looks again; this takes as many as that would take if its
 * cuts removed the whole error of what they cut, so a round is never larger than the work the serial rule would do before it looked again
 * and the rays of the cuts keep the workers busy. Returns their number; sel is in the order of the scores. */
static int32_t aim_line_select(const aim_cub *c, const aim_tpanel *pan, int np, const double *score, int32_t room, int32_t *rank, int32_t *sel)
{
    double eN = 0.0, eL = 0.0, eE = 0.0;
    double e_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    int32_t nr = 0;
    for (int k = 0; k < np; ++k) {
        eN += pan[k].err_N;
        eL += pan[k].err_L;
        eE += pan[k].err_E;
        for (int32_t ch = 0; ch < c->n_channels; ++ch) e_channel[ch] += pan[k].err_channel[ch];
        if (score[k] > 0.0) rank[nr++] = k;
    }
    for (int32_t a = 1; a < nr; ++a) { /* insertion sort: the largest score first, the lowest index first among equals */
        const int32_t key = rank[a];
        int32_t b = a - 1;
        while (b >= 0 && (score[rank[b]] < score[key] || (score[rank[b]] == score[key] && rank[b] > key))) { rank[b + 1] = rank[b]; --b; }
        rank[b + 1] = key;
    }
    int32_t n_sel = 0, pending = 0;
    for (int32_t a = 0; a < nr; ++a)
        if (c->n_channels > 0 && pan[rank[a]].n_change > 0 && pan[rank[a]].b - pan[rank[a]].a > 4.0 * AIM_BREAK_TOL) ++pending;
    while (n_sel < nr && n_sel < room) {
        const int32_t k = rank[n_sel];
        sel[n_sel++] = k;
        eN -= pan[k].err_N;
        eL -= pan[k].err_L;
        eE -= pan[k].err_E;
        for (int32_t ch = 0; ch < c->n_channels; ++ch) e_channel[ch] -= pan[k].err_channel[ch];
        if (c->n_channels > 0 && pan[k].n_change > 0 && pan[k].b - pan[k].a > 4.0 * AIM_BREAK_TOL) --pending;
        int met = eN <= c->line_N && eL <= c->line_L && (!c->fd->compute_bie || eE <= c->line_E) && pending == 0;
        for (int32_t ch = 0; ch < c->n_channels && met; ++ch) met = e_channel[ch] <= c->line_channel[ch];
        if (met) break;
    }
    return n_sel;
}

/* One line per round of refinement of an axial meridian, for a run that has a progress callback (the CLI) or the regional profile: the rounds
 * are minutes apart on a heavy atom, and the budget that is farthest from being met says what the next round is for. stderr, as the
 * progress of the references. */
static void aim_line_round_report(const aim_ctx *ctx, const aim_cub *c, const aim_tpanel *pan, int np, int32_t round, const aim_line *ln,
                                  int64_t t0_ns, int met)
{
    const int profile = c->fd->channels && c->fd->channels->panel_progress != NULL;
    if (!ctx || !(ctx->progress_fn || profile)) return;
    double eN = 0.0, eL = 0.0, eE = 0.0;
    double e_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    int pending = 0;
    for (int k = 0; k < np; ++k) {
        eN += pan[k].err_N;
        eL += pan[k].err_L;
        eE += pan[k].err_E;
        for (int32_t ch = 0; ch < c->n_channels; ++ch) e_channel[ch] += pan[k].err_channel[ch];
        if (pan[k].n_change > 0 && pan[k].b - pan[k].a > 4.0 * AIM_BREAK_TOL) ++pending;
    }
    double worst = eN / c->line_N;
    char what[24];
    (void)snprintf(what, sizeof(what), "population");
    if (eL / c->line_L > worst) { worst = eL / c->line_L; (void)snprintf(what, sizeof(what), "K - G"); }
    if (c->fd->compute_bie && eE / c->line_E > worst) { worst = eE / c->line_E; (void)snprintf(what, sizeof(what), "energy"); }
    for (int32_t ch = 0; ch < c->n_channels; ++ch)
        if (e_channel[ch] / c->line_channel[ch] > worst) {
            worst = e_channel[ch] / c->line_channel[ch];
            (void)snprintf(what, sizeof(what), "channel %d", (int)ch);
        }
    fprintf(stderr, "aim: 4c axial meridian round %d: %d panels, %lld rays, %lld points, %.0f s; %s%.3g times the budget of the line (%s)%s\n",
            (int)round, np, (long long)ln->n_rays, (long long)ln->val.n_points, 1e-9 * (double)(aim_sym_now_ns() - t0_ns),
            met ? "budgets met: " : "", worst, what, pending ? "; a change of surfaces is still inside a panel" : "");
}

/* One meridian at azimuth ln->phi: the same panels, errors and stopping rule as aim_line_integrate, with two differences that change
 * the order of the work and not its standard: the rays of the panels run in parallel, and each round of refinement cuts the panels that
 * aim_line_select chooses, not only the worst one. `sentinel_theta` receives the polar angle of the middle node of the (up to) three
 * panels with the largest populations and of the first and the last panel, where the sentinel compares azimuths. */
static int32_t aim_line_integrate_par(aim_ctx *ctx, const aim_cub *c, aim_line *ln, double sentinel_theta[5], int32_t *n_sentinel)
{
    int32_t line_npanel = (c->fd->line_npanel > 0) ? c->fd->line_npanel : AIM_LINE_NPANEL;
    if (line_npanel < 8) line_npanel = 8;
    if (line_npanel > 4096) line_npanel = 4096;
    const size_t break_cap = (size_t)(line_npanel - 3);
    const size_t cut_cap = break_cap + 3u;
    const size_t pan_cap = (size_t)line_npanel + 4u;
    *n_sentinel = 0;
    aim_tpanel *pan = (aim_tpanel *)malloc(pan_cap * sizeof(aim_tpanel));
    double *brk = (double *)malloc(break_cap * sizeof(*brk));
    double *cut = (double *)malloc(cut_cap * sizeof(*cut));
    int *isb = (int *)malloc(cut_cap * sizeof(*isb));
    double *score = (double *)malloc(pan_cap * sizeof(double));
    int32_t *list = (int32_t *)malloc(pan_cap * sizeof(int32_t));
    int32_t *sel = (int32_t *)malloc(pan_cap * sizeof(int32_t));
    int32_t *rank = (int32_t *)malloc(pan_cap * sizeof(int32_t));
    double *split_m = (double *)malloc(pan_cap * sizeof(double));
    int *split_at = (int *)malloc(pan_cap * sizeof(int));
    int32_t rc = (pan && brk && cut && isb && score && list && sel && rank && split_m && split_at) ? AIM_OK : AIM_ERR_NOMEM;
    int np = 0;
    if (rc == AIM_OK) {
        aim_axial_serial_job sj;
        memset(&sj, 0, sizeof(sj));
        sj.c = c;
        sj.ln = ln;
        sj.brk = brk;
        sj.cut = cut;
        sj.isb = isb;
        sj.n_break_cap = (int)break_cap;
        sj.status = AIM_ERR_CONVERGE; /* the worker sets it: one that never ran is a failure, and a meridian without panels is none */
        aim_parallel_for(ctx, 1, aim_axial_prep_worker, &sj);
        rc = sj.status;
        if (rc == AIM_OK && sj.nc <= 0) rc = AIM_ERR_CONVERGE;
        if (rc == AIM_OK) {
            int blo = 0;
            double lo = 0.0;
            for (int k = 0; k < sj.nc; ++k) {
                aim_tpanel *p = &pan[np++];
                memset(p, 0, sizeof(*p));
                p->a = lo; p->b = cut[k]; p->ba = blo; p->bb = isb[k];
                list[k] = k;
                lo = cut[k];
                blo = isb[k];
            }
            rc = aim_panels_eval(ctx, c, ln, pan, list, np);
        }
    }
    int32_t round = 0;
    const int64_t t_start_ns = aim_sym_now_ns();
    while (rc == AIM_OK) {
        int met = 0, topology_pending = 0, w = -1;
        aim_line_assess(c, pan, np, score, &met, &topology_pending, &w);
        aim_line_round_report(ctx, c, pan, np, round++, ln, t_start_ns, met);
        if (met) break;
        if (w < 0 || np >= line_npanel) {
            if (topology_pending) {
                ++ln->n_surface_break_limits;
                ++ln->n_unresolved;
            }
            break;
        }
        /* the panels to cut: the fewest that would leave every budget met, within the room that is left (a cut adds one panel) */
        int32_t room = line_npanel - np;
        if (room > np) room = np;
        const int32_t n_sel = aim_line_select(c, pan, np, score, room, rank, sel);
        if (n_sel == 0) break;
        for (int32_t a = 1; a < n_sel; ++a) { /* the cuts are made in the order of the panels */
            const int32_t key = sel[a];
            int32_t b = a - 1;
            while (b >= 0 && sel[b] > key) { sel[b + 1] = sel[b]; --b; }
            sel[b + 1] = key;
        }
        aim_axial_serial_job sj;
        memset(&sj, 0, sizeof(sj));
        sj.c = c;
        sj.ln = ln;
        sj.brk = brk;
        sj.n_break_cap = (int)break_cap;
        sj.pan = pan;
        sj.sel = sel;
        sj.n_sel = n_sel;
        sj.split_m = split_m;
        sj.split_at_change = split_at;
        sj.status = AIM_ERR_CONVERGE;
        aim_parallel_for(ctx, 1, aim_axial_split_worker, &sj);
        rc = sj.status;
        if (rc != AIM_OK) break;
        int32_t n_list = 0;
        for (int32_t k = 0; k < n_sel; ++k) {
            const aim_tpanel p = pan[sel[k]];
            aim_tpanel *left = &pan[sel[k]], *right = &pan[np];
            memset(right, 0, sizeof(*right));
            left->a = p.a; left->b = split_m[k]; left->ba = p.ba; left->bb = split_at[k];
            right->a = split_m[k]; right->b = p.b; right->ba = split_at[k]; right->bb = p.bb;
            list[n_list++] = sel[k];
            list[n_list++] = np;
            ++np;
        }
        rc = aim_panels_eval(ctx, c, ln, pan, list, n_list);
    }
    if (rc == AIM_OK) {
        aim_line_assemble(c, ln, pan, np);
        /* the sentinel's angles: the middle node of the panels that hold the most of the population, and of the panel at each pole */
        int32_t top[5] = {-1, -1, -1, -1, -1};
        int32_t first = -1, last = -1;
        for (int k = 0; k < np; ++k) {
            if (!(pan[k].b - pan[k].a > 4.0 * AIM_BREAK_TOL)) continue;
            if (first < 0 || pan[k].a < pan[first].a) first = k;
            if (last < 0 || pan[k].b > pan[last].b) last = k;
            const double mag = fabs(pan[k].val.N);
            for (int q = 0; q < 3; ++q) {
                if (top[q] < 0 || mag > fabs(pan[top[q]].val.N)) {
                    for (int r = 2; r > q; --r) top[r] = top[r - 1];
                    top[q] = k;
                    break;
                }
            }
        }
        int32_t n_top = 0;
        for (int q = 0; q < 3; ++q)
            if (top[q] >= 0) ++n_top;
        if (first >= 0) { int dup = 0; for (int q = 0; q < n_top; ++q) dup |= top[q] == first; if (!dup) top[n_top++] = first; }
        if (last >= 0) { int dup = 0; for (int q = 0; q < n_top; ++q) dup |= top[q] == last; if (!dup) top[n_top++] = last; }
        for (int q = 0; q < n_top; ++q) {
            double jac, wk, wg;
            aim_panel_node(&pan[top[q]], 7, &sentinel_theta[(*n_sentinel)++], &jac, &wk, &wg);
        }
    }
    free(pan); free(brk); free(cut); free(isb); free(score); free(list); free(sel); free(rank); free(split_m); free(split_at);
    return rc;
}

/* The sentinel: rays at the polar angles `theta` on the meridian of azimuth phi0 and on two other azimuths must agree on every
 * integral and every channel, each within four times the sum of their own radial error estimates plus 1e-9 of their size (plus 1e-14,
 * the floor for a quantity that is zero). Returns the largest mismatch in units of that threshold (below 1: they agree), or INFINITY for
 * a failure to evaluate, a sentinel ray that did not resolve, or nothing to compare. It also measures what the azimuth costs: delta[0] is the largest
 * difference of the population of a ray between azimuths, delta[1] of K - G, delta[2] of G + V_BIE and delta[3 + ch] of channel ch, in the
 * units of one ray (per steradian). The meridian's total carries 4 pi times them (2 pi of azimuth times the 2 of the integral of
 * sin theta) as an ESTIMATE of what an azimuth dependence could add: it is the largest of a sample of at most ten differences, not a bound
 * of the supremum over the polar angle, and a dependence confined between the sampled angles is seen by neither the sentinel nor this
 * term; the certificate (the 1-RDM and the integrand probes) is what excludes it. */
static double aim_axial_sentinel(aim_ctx *ctx, const aim_cub *c, aim_line *ln, double phi0, const double *theta, int32_t n_polar,
                                 double *delta, char *note, size_t note_cap)
{
    static const double offsets[3] = {0.0, 1.2345678901234567, 3.4567890123456789};
    const aim_int n = (aim_int)n_polar * 3;
    for (int32_t q = 0; q < 3 + c->n_channels; ++q) delta[q] = 0.0;
    if (n <= 0) {
        if (note && note_cap > 0u) (void)snprintf(note, note_cap, "the meridian has no panel on which the sentinel could compare azimuths");
        return INFINITY; /* nothing was compared: the route is not certified */
    }
    double *th = (double *)malloc((size_t)n * sizeof(double)), *ph = (double *)malloc((size_t)n * sizeof(double));
    aim_ray_out *out = (aim_ray_out *)malloc((size_t)n * sizeof(aim_ray_out));
    aim_line *tl = (aim_line *)malloc((size_t)n * sizeof(aim_line));
    double worst = INFINITY;
    if (th && ph && out && tl) {
        for (int32_t s = 0; s < n_polar; ++s)
            for (int a = 0; a < 3; ++a) { th[3 * s + a] = theta[s]; ph[3 * s + a] = phi0 + offsets[a]; }
        if (aim_rays_eval(ctx, c, n, th, ph, out, tl) == AIM_OK) {
            for (aim_int t = 0; t < n; ++t) aim_line_merge(ln, &tl[t]);
            int bad_ray = 0;
            for (aim_int t = 0; t < n && !bad_ray; ++t) bad_ray = out[t].unresolved != 0 || out[t].nomem != 0;
            if (bad_ray && note && note_cap > 0u)
                (void)snprintf(note, note_cap, "a sentinel ray did not resolve (its radial integral or its surface signature is not certified)");
            worst = bad_ray ? INFINITY : 0.0;
            for (int32_t s = 0; s < n_polar && !bad_ray; ++s) {
                const aim_ray_accum *r0 = &out[3 * s].a;
                for (int a = 1; a < 3; ++a) {
                    const aim_ray_accum *r1 = &out[3 * s + a].a;
                    /* the integrals N, G, K and G + V_BIE, then the channels */
                    for (int32_t f = 0; f < 4 + c->n_channels; ++f) {
                        double v0, v1, e0, e1;
                        switch (f) {
                        case 0: v0 = r0->N; v1 = r1->N; e0 = r0->err_N; e1 = r1->err_N; break;
                        case 1: v0 = r0->G; v1 = r1->G; e0 = r0->err_V; e1 = r1->err_V; break;
                        case 2: v0 = r0->K; v1 = r1->K; e0 = r0->err_L; e1 = r1->err_L; break;
                        case 3: v0 = r0->V_BIE; v1 = r1->V_BIE; e0 = r0->err_V; e1 = r1->err_V; break;
                        default:
                            v0 = r0->channel[f - 4]; v1 = r1->channel[f - 4];
                            e0 = r0->err_channel[f - 4]; e1 = r1->err_channel[f - 4];
                            break;
                        }
                        const double thr = 4.0 * (e0 + e1) + 1e-9 * (fabs(v0) + fabs(v1)) + 1e-14;
                        const double ratio = fabs(v1 - v0) / thr;
                        if (!isfinite(ratio) || ratio > worst) {
                            worst = isfinite(ratio) ? ratio : INFINITY;
                            if (note && note_cap > 0u && worst > 1.0)
                                (void)snprintf(note, note_cap,
                                    "the sentinel rays at theta = %.6f differ between azimuths %.4f and %.4f in %s %d by %.3e (threshold %.3e)",
                                    theta[s], phi0, phi0 + offsets[a], f < 4 ? "integral" : "channel", f < 4 ? f : f - 4,
                                    fabs(v1 - v0), thr);
                        }
                        /* the bound slots: N, K - G, G + V_BIE, the channels */
                        double d = fabs(v1 - v0);
                        int32_t slot = -1;
                        if (f == 0) slot = 0;
                        else if (f >= 4) slot = 3 + (f - 4);
                        if (slot >= 0 && isfinite(d) && d > delta[slot]) delta[slot] = d;
                    }
                    const double dl = fabs((r1->K - r1->G) - (r0->K - r0->G)), de = fabs((r1->G + r1->V_BIE) - (r0->G + r0->V_BIE));
                    if (isfinite(dl) && dl > delta[1]) delta[1] = dl;
                    if (isfinite(de) && de > delta[2]) delta[2] = de;
                }
            }
        }
    }
    free(th); free(ph); free(out); free(tl);
    return worst;
}

int32_t aim_basin_cubature_axial(aim_ctx *ctx, const aim_basin_field *fd, const aim_ray_tol *t, aim_ray_accum *total,
                                 aim_basin_report *rep, aim_cubature_route *route)
{
    aim_cubature_route local;
    if (!route) route = &local;
    memset(route, 0, sizeof(*route));
    if (!fd || !t || !total || !fd->channels || !fd->channels->axial_meridian) return AIM_ERR_ARG;
    const aim_basin_channel_field *chf = fd->channels;
    if (chf->sample_owner || !chf->sample || chf->n_channels <= 0 || chf->n_channels > AIM_BASIN_MAX_CHANNELS ||
        t->n_channels != chf->n_channels || chf->phi_fold <= 1 || !aim_basin_channel_symmetry_ok(chf)) return AIM_ERR_ARG;
    /* the dipole of the density is unfolded by the projector of the fold: for the meridian's 2 pi it has to be the projector on the axis */
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (fabs(chf->dipole_projector[3 * i + j] - chf->ray_frame[6 + i] * chf->ray_frame[6 + j]) > 1e-8) return AIM_ERR_ARG;
    if (!(t->N > 0.0) || !isfinite(t->N)) return AIM_ERR_ARG;
    for (int32_t ch = 0; ch < t->n_channels; ++ch)
        if (!(t->channel_abs[ch] > 0.0) || !isfinite(t->channel_abs[ch])) return AIM_ERR_ARG;

    aim_cub c;
    memset(&c, 0, sizeof(c));
    c.fd = fd;
    c.ray_tol = *t;
    c.n_channels = chf->n_channels;
    c.phi_fold = chf->phi_fold;
    const double fold = (double)c.phi_fold;
    /* the tolerances of the azimuthal cubature of channel (not owner) fields: the budget of the integrated meridian is that of a meridian
     * of the full cubature, so that the total error of 2 pi lines is the same */
    c.tol_N = t->N / fold;
    c.tol_E = t->E / fold;
    c.line_N = t->N / (4.0 * AIM_PI);
    c.line_E = t->E / (4.0 * AIM_PI);
    c.tol_L = AIM_L_SLACK * t->L / fold;
    c.line_L = AIM_L_SLACK * t->L / (4.0 * AIM_PI);
    for (int32_t ch = 0; ch < c.n_channels; ++ch) {
        c.tol_channel[ch] = t->channel_abs[ch] / fold;
        c.line_channel[ch] = t->channel_abs[ch] / (4.0 * AIM_PI);
    }
    c.n_scan = 8;
    aim_cub_set_frame(&c);

    aim_line ln;
    memset(&ln, 0, sizeof(ln));
    ln.phi = 0.5; /* any azimuth is the same line; not a plane of the finite group (they lie at multiples of pi / n) */
    double sentinel_theta[5] = {0.0, 0.0, 0.0, 0.0, 0.0};
    int32_t n_sentinel = 0;
    int32_t status = aim_line_integrate_par(ctx, &c, &ln, sentinel_theta, &n_sentinel);
    if (status != AIM_OK) return status;
    if (ln.nomem) return AIM_ERR_NOMEM;
    route->kind = 1;
    route->n_lines = 1;
    route->phi = ln.phi;
    route->n_sentinel_rays = 3 * (int64_t)n_sentinel;
    double delta[3 + AIM_BASIN_MAX_CHANNELS];
    route->sentinel_worst = aim_axial_sentinel(ctx, &c, &ln, ln.phi, sentinel_theta, n_sentinel, delta, route->note, sizeof(route->note));
    for (int32_t q = 0; q < 3 + c.n_channels; ++q)
        if (delta[q] > route->sentinel_delta) route->sentinel_delta = delta[q];
    if (ln.nomem) return AIM_ERR_NOMEM;
    if (!(route->sentinel_worst <= 1.0)) {
        route->kind = 0;
        route->withdrawn = 1;
        route->discarded_points = ln.val.n_points;
        if (!route->note[0])
            (void)snprintf(route->note, sizeof(route->note), "the sentinel rays could not be evaluated");
        return AIM_ERR_PRECISION;
    }

    /* the meridian is the integral over 2 pi of itself: in the units of a wedge of 2 pi / fold, unfolded by the fold and the dipole projector */
    memset(total, 0, sizeof(*total));
    total->n_channels = c.n_channels;
    aim_ray_accum_add(total, &ln.val, 2.0 * AIM_PI / fold);
    total->work = ln.work;
    total->n_points = ln.val.n_points;
    aim_basin_channel_unfold(total, chf);
    total->n_unlisted_max_nodes = ln.n_unlisted_max_nodes;
    total->n_coordinate_limit_events = ln.n_coordinate_limit_events;
    /* what the azimuth could still cost, from the largest difference that the sentinel measured: 4 pi of it, added to the angular errors, so
     * that a dependence on the azimuth that is below the sentinel's threshold but above the tolerance leaves the result unconverged */
    {
        const double w = 4.0 * AIM_PI;
        total->angular_error_N += w * delta[0];
        total->phi_error_N += w * delta[0];
        total->err_L += w * delta[1];
        total->err_V += w * delta[2];
        for (int32_t ch = 0; ch < c.n_channels; ++ch) {
            total->angular_error_channel[ch] += w * delta[3 + ch];
            total->phi_error_channel[ch] += w * delta[3 + ch];
        }
    }
    /* the budgets of the line and the hard counters of its final panels, as the full cubature judges its meridians */
    int line_met = ln.err_N <= c.line_N && ln.err_L <= c.line_L && (!fd->compute_bie || ln.err_E <= c.line_E);
    for (int32_t ch = 0; ch < c.n_channels && line_met; ++ch) line_met = ln.err_channel[ch] <= c.line_channel[ch];
    int channel_errors_ok = 1;
    for (int32_t ch = 0; ch < c.n_channels; ++ch) {
        const double channel_error = total->err_channel[ch] + total->angular_error_channel[ch];
        if (!isfinite(total->channel[ch]) || !isfinite(total->err_channel[ch]) || !isfinite(total->angular_error_channel[ch]) ||
            !isfinite(channel_error) || channel_error > t->channel_abs[ch]) channel_errors_ok = 0;
    }
    const double population_error = total->err_N + total->angular_error_N;
    const int population_errors_ok = isfinite(total->N) && isfinite(population_error) && population_error <= t->N;
    const int strict_hard_ok = ln.n_unlisted_max_nodes == 0 && ln.n_coordinate_limit_events == 0 &&
                               total->n_unresolved_nodes == 0 && total->n_unresolved_rays == 0 &&
                               total->n_unresolved_signature_rays == 0 && total->n_surface_break_limits == 0;
    const int result_converged = line_met && strict_hard_ok && population_errors_ok && isfinite(total->err_L) &&
                                 (!fd->compute_bie || isfinite(total->err_V)) && total->err_L <= c.tol_L * fold &&
                                 (!fd->compute_bie || total->err_V <= t->E) && channel_errors_ok;
    if (!result_converged) {
        /* the full cubature judges a basin that this meridian could not close, as it did before the route existed */
        route->kind = 0;
        route->withdrawn = 1;
        route->discarded_points = ln.val.n_points;
        (void)snprintf(route->note, sizeof(route->note),
                       "the meridian did not meet its budgets (line %d, hard counters %d, population %d, channels %d); the sentinel was at %.2e of its threshold",
                       line_met, strict_hard_ok, population_errors_ok, channel_errors_ok, route->sentinel_worst);
        return AIM_ERR_PRECISION;
    }
    if (rep) {
        memset(rep, 0, sizeof(*rep));
        rep->radial_error_N = total->err_N;
        rep->radial_error_L = total->err_L;
        rep->radial_error_E = total->err_V;
        rep->angular_error_N = total->angular_error_N;
        rep->angular_error_E = 2.0 * AIM_PI * ln.err_E;
        rep->n_rays = ln.n_rays;
        rep->n_points = ln.val.n_points;
        const int64_t bad = total->n_unconverged + total->n_unresolved_nodes + total->n_unresolved_rays +
                            total->n_unresolved_signature_rays + total->n_surface_break_limits +
                            (ln.n_unlisted_max_nodes > 0) + (ln.n_coordinate_limit_events > 0);
        rep->n_unconverged_panels = bad > INT32_MAX ? INT32_MAX : (int32_t)bad;
        rep->converged = 1;
    }
    if (aim_unit(fd) < 1.0) {
        const double unit = aim_unit(fd);
        for (int q = 0; q < 3; ++q) total->dip[q] *= unit;
        total->vol *= unit * unit * unit;
    }
    return AIM_OK;
}

int32_t aim_basin_cubature_profile_meridian(const aim_basin_field *fd, const aim_ray_tol *t, double phi,
                                               aim_ray_accum *total, aim_basin_report *rep)
{
    if (!fd || !t || !total || !rep || !isfinite(phi) ||
        (fd->channels && (fd->channels->n_channels <= 0 || fd->channels->n_channels > AIM_BASIN_MAX_CHANNELS ||
                          (!fd->channels->sample && !fd->channels->sample_owner) ||
                          t->n_channels != fd->channels->n_channels))) return AIM_ERR_ARG;
    const int owner_channels = fd->channels && fd->channels->sample_owner;
    if (owner_channels && fd->channels->phi_fold > AIM_FLOW_WEDGE_MAX_OPS) return AIM_ERR_ARG;
    if (owner_channels && fd->channels->symmetry_certified && !aim_basin_channel_frame_ok(fd->channels))
        return AIM_ERR_ARG;
    if (fd->channels && !owner_channels && !aim_basin_channel_symmetry_ok(fd->channels)) return AIM_ERR_ARG;
    if (!fd->channels && !aim_basin_scalar_symmetry_ok(fd)) return AIM_ERR_ARG;
    if (fd->channels) {
        if (!(t->N > 0.0) || !isfinite(t->N)) return AIM_ERR_ARG;
        for (int32_t ch = 0; ch < t->n_channels; ++ch)
            if (!(t->channel_abs[ch] > 0.0) || !isfinite(t->channel_abs[ch])) return AIM_ERR_ARG;
    }

    aim_cub c;
    memset(&c, 0, sizeof(c));
    c.fd = fd;
    c.ray_tol = *t;
    c.n_channels = fd->channels ? fd->channels->n_channels : 0;
    c.phi_fold = fd->channels
        ? (fd->channels->phi_fold > 1 ? fd->channels->phi_fold : 1)
        : (fd->symmetry_certified && fd->phi_fold > 1 ? fd->phi_fold : 1);
    const double fold = (double)c.phi_fold;
    const double line_fold = owner_channels ? fold : 1.0;
    c.tol_N = owner_channels ? t->N : t->N / fold;
    c.tol_E = owner_channels ? t->E : t->E / fold;
    c.line_N = (t->N / (4.0 * AIM_PI)) * line_fold;
    c.line_E = (t->E / (4.0 * AIM_PI)) * line_fold;
    c.tol_L = AIM_L_SLACK * t->L / fold;
    c.line_L = (AIM_L_SLACK * t->L / (4.0 * AIM_PI)) * line_fold;
    for (int32_t ch = 0; ch < c.n_channels; ++ch) {
        c.tol_channel[ch] = owner_channels ? t->channel_abs[ch] : t->channel_abs[ch] / fold;
        c.line_channel[ch] = (t->channel_abs[ch] / (4.0 * AIM_PI)) * line_fold;
    }
    c.n_scan = 8;
    aim_cub_set_frame(&c);

    aim_line line;
    memset(&line, 0, sizeof(line));
    line.phi = phi;
    aim_line_job job = {.c = &c, .lines = &line};
    aim_line_worker(0, 1, 0, &job);
    if (line.status != AIM_OK) return line.status;
    *total = line.val;
    if (fd->channels && aim_unit(fd) < 1.0) {
        const double unit = aim_unit(fd);
        for (int q = 0; q < 3; ++q) total->dip[q] *= unit;
        total->vol *= unit * unit * unit;
    }
    memset(rep, 0, sizeof(*rep));
    rep->radial_error_N = total->err_N;
    rep->radial_error_L = total->err_L;
    rep->radial_error_E = total->err_V;
    rep->angular_error_N = total->angular_error_N;
    rep->angular_error_E = line.err_E;
    rep->n_rays = line.n_rays;
    rep->n_points = total->n_points;
    int64_t bad = line.n_unresolved + total->n_unconverged + total->n_unresolved_nodes +
                  total->n_unresolved_rays + total->n_unresolved_signature_rays + total->n_surface_break_limits +
                  total->n_unlisted_max_nodes + total->n_coordinate_limit_events;
    rep->n_unconverged_panels = bad > INT32_MAX ? INT32_MAX : (int32_t)bad;
    rep->converged = 0; /* a single meridian has no azimuthal closure and is diagnostic only */
    return AIM_OK;
}

typedef struct aim_rank {
    double  score;
    int32_t idx;
} aim_rank;

static int aim_rank_cmp(const void *a, const void *b)
{
    const aim_rank *x = (const aim_rank *)a, *y = (const aim_rank *)b;
    if (x->score != y->score) return x->score > y->score ? -1 : 1;
    return x->idx - y->idx;
}

typedef struct aim_pcell {
    double          a, b; /* phi */
    int32_t         ba, bb;
    aim_ray_accum val;
    double          out_N, out_L, out_E; /* of the rule in phi */
    double          in_N, in_L, in_E;    /* of the meridians */
    double          out_channel[AIM_BASIN_MAX_CHANNELS];
    double          in_channel[AIM_BASIN_MAX_CHANNELS];
    /* Keep the base embedded rule and the independent parent/fine difference separate from the accepted error. */
    double          coarse_embedded_N, coarse_embedded_L, coarse_embedded_E;
    double          fine_difference_N, fine_difference_L, fine_difference_E;
    double          coarse_embedded_channel[AIM_BASIN_MAX_CHANNELS];
    double          fine_difference_channel[AIM_BASIN_MAX_CHANNELS];
} aim_pcell;

typedef struct aim_pcell_child_cache {
    aim_pcell *children; /* two completed child rules for each parent slot */
    uint8_t *valid;
    int32_t capacity;
} aim_pcell_child_cache;

static void aim_pcell_copy_integrals(aim_ray_accum *dst, const aim_ray_accum *src)
{
    dst->N = src->N;
    memcpy(dst->dip, src->dip, sizeof(dst->dip));
    dst->vol = src->vol;
    dst->G = src->G;
    dst->K = src->K;
    dst->V_BIE = src->V_BIE;
    dst->err_N = src->err_N;
    dst->err_L = src->err_L;
    dst->err_V = src->err_V;
    dst->angular_error_N = src->angular_error_N;
    dst->theta_error_N = src->theta_error_N;
    dst->phi_error_N = src->phi_error_N;
    dst->n_channels = src->n_channels;
    memcpy(dst->channel, src->channel, sizeof(dst->channel));
    memcpy(dst->err_channel, src->err_channel, sizeof(dst->err_channel));
    memcpy(dst->angular_error_channel, src->angular_error_channel, sizeof(dst->angular_error_channel));
    memcpy(dst->theta_error_channel, src->theta_error_channel, sizeof(dst->theta_error_channel));
    memcpy(dst->phi_error_channel, src->phi_error_channel, sizeof(dst->phi_error_channel));
}

/* Install the two child Kronrod rules as the cell value. The child accumulators carry radial and theta errors;
 * the cell's outer error carries the independent parent/fine discrepancy plus the two child phi errors. */
static void aim_pcell_use_fine_children(aim_pcell *parent, const aim_pcell *left, const aim_pcell *right,
                                         int32_t n_channels)
{
    const aim_ray_accum coarse = parent->val;
    aim_ray_accum fine = {0};
    fine.n_channels = n_channels;
    aim_ray_accum_add(&fine, &left->val, 1.0);
    aim_ray_accum_add(&fine, &right->val, 1.0);

    /* Preserve the status and work union from every sampled level, then replace only numeric estimates by fine. */
    aim_ray_accum combined = coarse;
    aim_ray_accum_add(&combined, &left->val, 1.0);
    aim_ray_accum_add(&combined, &right->val, 1.0);
    aim_pcell_copy_integrals(&combined, &fine);
    parent->val = combined;

    parent->fine_difference_N = fabs(coarse.N - fine.N);
    parent->fine_difference_L = fabs((coarse.K - coarse.G) - (fine.K - fine.G));
    parent->fine_difference_E = fabs((coarse.G + coarse.V_BIE) - (fine.G + fine.V_BIE));
    parent->fine_difference_N = isfinite(parent->fine_difference_N) ? parent->fine_difference_N : INFINITY;
    parent->fine_difference_L = isfinite(parent->fine_difference_L) ? parent->fine_difference_L : INFINITY;
    parent->fine_difference_E = isfinite(parent->fine_difference_E) ? parent->fine_difference_E : INFINITY;
    parent->in_N = left->in_N + right->in_N;
    parent->in_L = left->in_L + right->in_L;
    parent->in_E = left->in_E + right->in_E;
    parent->out_N = parent->fine_difference_N + left->out_N + right->out_N;
    parent->out_L = parent->fine_difference_L + left->out_L + right->out_L;
    parent->out_E = parent->fine_difference_E + left->out_E + right->out_E;
    for (int32_t ch = 0; ch < n_channels; ++ch) {
        parent->fine_difference_channel[ch] = fabs(coarse.channel[ch] - fine.channel[ch]);
        if (!isfinite(parent->fine_difference_channel[ch])) parent->fine_difference_channel[ch] = INFINITY;
        parent->in_channel[ch] = left->in_channel[ch] + right->in_channel[ch];
        parent->out_channel[ch] = parent->fine_difference_channel[ch] +
                                  left->out_channel[ch] + right->out_channel[ch];
    }
}

/* The internal arithmetic regression calls the same helper as the adaptive path. */
AIM_INTERNAL AIM_MAYBE_UNUSED int32_t aim_basin_test_pcell_fine_sum(void)
{
    aim_pcell parent = {0}, left = {0}, right = {0};
    parent.val.n_channels = left.val.n_channels = right.val.n_channels = 1;
    parent.val.N = 10.0;
    parent.val.err_N = 0.9;
    parent.val.channel[0] = 10.0;
    parent.val.err_channel[0] = 0.9;
    parent.val.n_points = 100;
    parent.val.n_unresolved_nodes = 1;
    parent.val.n_unlisted_max_nodes = 1;
    parent.val.n_unconverged = 1;
    parent.val.work.n_radial_owner_calls = 10;
    parent.val.n_ray_cause[AIM_RAY_CAUSE_CAPTURE_UNRESOLVED] = 2;
    parent.out_N = parent.coarse_embedded_N = 1.5;
    parent.out_channel[0] = parent.coarse_embedded_channel[0] = 1.5;

    left.val.N = 4.0;
    left.val.err_N = 0.1;
    left.val.channel[0] = 4.0;
    left.val.err_channel[0] = 0.03;
    left.val.angular_error_channel[0] = 0.02;
    left.val.n_points = 120;
    left.val.n_unresolved_nodes = 2;
    left.val.n_unlisted_max_nodes = 2;
    left.val.n_unconverged = 1;
    left.val.work.n_radial_owner_calls = 12;
    left.val.n_ray_cause[AIM_RAY_CAUSE_CAPTURE_UNRESOLVED] = 3;
    left.in_N = 0.03;
    left.out_N = 0.04;
    left.in_channel[0] = 0.03;
    left.out_channel[0] = 0.04;

    right.val.N = 5.0;
    right.val.err_N = 0.2;
    right.val.channel[0] = 5.0;
    right.val.err_channel[0] = 0.05;
    right.val.angular_error_channel[0] = 0.04;
    right.val.n_points = 140;
    right.val.n_unresolved_nodes = 3;
    right.val.n_unlisted_max_nodes = 4;
    right.val.n_unconverged = 2;
    right.val.work.n_radial_owner_calls = 14;
    right.val.n_ray_cause[AIM_RAY_CAUSE_CAPTURE_UNRESOLVED] = 4;
    right.in_N = 0.05;
    right.out_N = 0.06;
    right.in_channel[0] = 0.05;
    right.out_channel[0] = 0.06;

    aim_pcell_use_fine_children(&parent, &left, &right, 1);
    const double expected = 1e-14;
    if (fabs(parent.val.N - 9.0) > expected || fabs(parent.val.channel[0] - 9.0) > expected ||
        fabs(parent.val.err_N - 0.3) > expected || fabs(parent.val.err_channel[0] - 0.08) > expected ||
        fabs(parent.in_N - 0.08) > expected || fabs(parent.in_channel[0] - 0.08) > expected ||
        fabs(parent.fine_difference_N - 1.0) > expected ||
        fabs(parent.fine_difference_channel[0] - 1.0) > expected ||
        fabs(parent.out_N - 1.10) > expected || fabs(parent.out_channel[0] - 1.10) > expected ||
        fabs(parent.coarse_embedded_N - 1.5) > expected ||
        fabs(parent.coarse_embedded_channel[0] - 1.5) > expected ||
        parent.val.n_points != 360 || parent.val.n_unconverged != 4 ||
        parent.val.n_unresolved_nodes != 6 || parent.val.n_unlisted_max_nodes != 7 ||
        parent.val.n_ray_cause[AIM_RAY_CAUSE_CAPTURE_UNRESOLVED] != 9 ||
        parent.val.work.n_radial_owner_calls != 36) return AIM_ERR_PRECISION;
    return AIM_OK;
}

static void aim_basin_cubature_progress(
    const aim_cub *c, const aim_pcell *cells, const int32_t *cell_idx, int32_t n_cells,
    const char *phase, int32_t status,
    int64_t n_rays, int64_t n_points, int64_t n_unresolved, int64_t n_unlisted_max_nodes,
    int64_t n_coordinate_limit_events)
{
    if (!c || !cells || !phase || aim_wfn_regional_cost_profile_get() != 3) return;
    double inner_population_error = 0.0, outer_population_error = 0.0;
    double inner_laplacian_error = 0.0, outer_laplacian_error = 0.0;
    double inner_energy_error = 0.0, outer_energy_error = 0.0;
    double channel_error[AIM_BASIN_MAX_CHANNELS] = {0.0};
    double raw_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    double radial_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    double theta_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    double phi_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    double difference_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    double coarse_embedded_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
    double row_max[AIM_BASIN_MAX_CHANNELS] = {0.0};
    double row_ratio[AIM_BASIN_MAX_CHANNELS] = {0.0};
    int32_t group_width = c->fd->channels ? c->fd->channels->diagnostic_group_width : 0;
    int32_t n_groups = group_width > 0 && c->n_channels > 0 && c->n_channels % group_width == 0
        ? c->n_channels / group_width : (c->n_channels > 0 ? 1 : 0);
    if (n_groups > AIM_BASIN_MAX_CHANNELS) n_groups = AIM_BASIN_MAX_CHANNELS;
    if (group_width <= 0 || c->n_channels % group_width != 0) group_width = c->n_channels;
    double max_channel = 0.0, max_channel_ratio = 0.0;
    int32_t max_channel_index = -1;
    int32_t hard_panels_ok = n_unlisted_max_nodes == 0 && n_coordinate_limit_events == 0;
    int64_t unresolved_nodes = 0, unresolved_rays = 0, unresolved_signature_rays = 0, break_limits = 0;
    for (int32_t k = 0; k < n_cells; ++k) {
        const int32_t cell_at = cell_idx ? cell_idx[k] : k;
        if (cell_at < 0) continue;
        const aim_pcell *cell = &cells[cell_at];
        inner_population_error += cell->in_N + cell->val.err_N;
        outer_population_error += cell->out_N;
        inner_laplacian_error += cell->in_L + cell->val.err_L;
        outer_laplacian_error += cell->out_L;
        inner_energy_error += cell->in_E + cell->val.err_V;
        outer_energy_error += cell->out_E;
        unresolved_nodes += cell->val.n_unresolved_nodes;
        unresolved_rays += cell->val.n_unresolved_rays;
        unresolved_signature_rays += cell->val.n_unresolved_signature_rays;
        break_limits += cell->val.n_surface_break_limits;
        if (cell->val.n_unresolved_nodes || cell->val.n_unresolved_rays ||
            cell->val.n_unresolved_signature_rays || cell->val.n_surface_break_limits) hard_panels_ok = 0;
        for (int32_t ch = 0; ch < c->n_channels; ++ch) {
            const double error = cell->val.err_channel[ch] + cell->in_channel[ch] + cell->out_channel[ch];
            if (!isfinite(error)) hard_panels_ok = 0;
            channel_error[ch] += error;
            raw_channel[ch] += cell->val.channel[ch];
            radial_channel[ch] += cell->val.err_channel[ch];
            theta_channel[ch] += cell->in_channel[ch];
            difference_channel[ch] += cell->fine_difference_channel[ch];
            coarse_embedded_channel[ch] += cell->coarse_embedded_channel[ch];
            phi_channel[ch] += fmax(0.0, cell->out_channel[ch] - cell->fine_difference_channel[ch]);
        }
    }
    for (int32_t ch = 0; ch < c->n_channels; ++ch) {
        const double ratio = c->tol_channel[ch] > 0.0 ? channel_error[ch] / c->tol_channel[ch] : INFINITY;
        const int32_t group = n_groups > 0 ? ch / group_width : 0;
        if (!isfinite(channel_error[ch]) || !isfinite(ratio)) hard_panels_ok = 0;
        if (group >= 0 && group < n_groups) {
            row_max[group] = fmax(row_max[group], channel_error[ch]);
            row_ratio[group] = fmax(row_ratio[group], ratio);
        }
        if (ratio > max_channel_ratio || ch == 0) {
            max_channel = channel_error[ch];
            max_channel_ratio = ratio;
            max_channel_index = ch;
        }
    }
    const double total_N = inner_population_error + outer_population_error;
    const double total_L = inner_laplacian_error + outer_laplacian_error;
    const double total_E = inner_energy_error + outer_energy_error;
    fprintf(stderr,
            "shared-owner progress phase=%s status=%d angular_cells=%d rays=%lld points=%lld "
            "N_error=%.6g/%.6g(inner=%.6g) L_error=%.6g/%.6g(inner=%.6g) "
            "E_error=%.6g/%.6g(inner=%.6g) channel_max=%d:%.6g/%.6g "
            "hard=%d unresolved=%lld nodes=%lld rays=%lld signature=%lld breaks=%lld missing=%lld coord=%lld rows=",
            phase, (int)status, (int)n_cells, (long long)n_rays, (long long)n_points,
            total_N, c->tol_N, inner_population_error,
            total_L, c->tol_L, inner_laplacian_error,
            total_E, c->tol_E, inner_energy_error,
            (int)max_channel_index,
            max_channel, c->n_channels > 0 ? max_channel_ratio : 0.0, hard_panels_ok,
            (long long)n_unresolved, (long long)unresolved_nodes, (long long)unresolved_rays,
            (long long)unresolved_signature_rays, (long long)break_limits,
            (long long)n_unlisted_max_nodes, (long long)n_coordinate_limit_events);
    for (int32_t group = 0; group < n_groups; ++group)
        fprintf(stderr, "%s%d:%.6g/%.6g", group ? "," : "", (int)group, row_max[group], row_ratio[group]);
    if (group_width >= 5 && n_groups > 0) {
        fputs(" row_raw=", stderr);
        for (int32_t group = 0; group < n_groups; ++group) {
            const int32_t base = group * group_width;
            const int32_t ch_N = base, ch_G = base + 2, ch_K = base + 3, ch_V = base + 4;
            if (ch_V >= c->n_channels) break;
            fprintf(stderr,
                    "%s%d{N=%.12g,G=%.12g,K=%.12g,V=%.12g;"
                    "Nerr[r=%.4g,t=%.4g,p=%.4g,d=%.4g,c=%.4g/cr=%.4g];"
                    "Gerr[r=%.4g,t=%.4g,p=%.4g,d=%.4g,c=%.4g/cr=%.4g];"
                    "Kerr[r=%.4g,t=%.4g,p=%.4g,d=%.4g,c=%.4g/cr=%.4g];"
                    "Verr[r=%.4g,t=%.4g,p=%.4g,d=%.4g,c=%.4g/cr=%.4g]}",
                    group ? "," : "", (int)group,
                    raw_channel[ch_N], raw_channel[ch_G], raw_channel[ch_K], raw_channel[ch_V],
                    radial_channel[ch_N], theta_channel[ch_N], phi_channel[ch_N], difference_channel[ch_N],
                    coarse_embedded_channel[ch_N], coarse_embedded_channel[ch_N] / c->tol_channel[ch_N],
                    radial_channel[ch_G], theta_channel[ch_G], phi_channel[ch_G], difference_channel[ch_G],
                    coarse_embedded_channel[ch_G], coarse_embedded_channel[ch_G] / c->tol_channel[ch_G],
                    radial_channel[ch_K], theta_channel[ch_K], phi_channel[ch_K], difference_channel[ch_K],
                    coarse_embedded_channel[ch_K], coarse_embedded_channel[ch_K] / c->tol_channel[ch_K],
                    radial_channel[ch_V], theta_channel[ch_V], phi_channel[ch_V], difference_channel[ch_V],
                    coarse_embedded_channel[ch_V], coarse_embedded_channel[ch_V] / c->tol_channel[ch_V]);
        }
    }
    fputc('\n', stderr);
    fflush(stderr);
}

static void aim_pcell_child_cache_free(aim_pcell_child_cache *cache)
{
    if (!cache) return;
    free(cache->children);
    free(cache->valid);
    memset(cache, 0, sizeof(*cache));
}

static int32_t aim_pcell_child_cache_reserve(aim_pcell_child_cache *cache, int32_t capacity)
{
    if (!cache || capacity < 0) return AIM_ERR_ARG;
    if (capacity <= cache->capacity) return AIM_OK;
    const size_t cap = (size_t)capacity;
    if (cap > SIZE_MAX / (2u * sizeof(aim_pcell)) || cap > SIZE_MAX / sizeof(uint8_t)) return AIM_ERR_RANGE;
    const size_t old_cap = (size_t)cache->capacity;
    aim_pcell *children = (aim_pcell *)realloc(cache->children, 2u * cap * sizeof(*children));
    if (!children) return AIM_ERR_NOMEM;
    cache->children = children;
    memset(cache->children + 2u * old_cap, 0, 2u * (cap - old_cap) * sizeof(*cache->children));
    uint8_t *valid = (uint8_t *)realloc(cache->valid, cap * sizeof(*valid));
    if (!valid) return AIM_ERR_NOMEM;
    cache->valid = valid;
    memset(cache->valid + old_cap, 0, cap - old_cap);
    cache->capacity = capacity;
    return AIM_OK;
}

static int32_t aim_pcells_evaluate(aim_ctx *ctx, const aim_cub *c, aim_pcell *cells, const int32_t *idx,
                                     int32_t n, int64_t *n_rays, int64_t *n_points, int64_t *n_unresolved,
                                     int64_t *n_unlisted_max_nodes, int64_t *n_coordinate_limit_events,
                                     aim_ray_work *work_total)
{
    aim_int nl = (aim_int)n * 15;
    aim_line *lines = (aim_line *)calloc((size_t)nl, sizeof(aim_line));
    if (!lines) return AIM_ERR_NOMEM;
    for (int32_t k = 0; k < n; ++k) {
        const aim_pcell *q = &cells[idx[k]];
        for (int i = 0; i < 15; ++i) {
            double x, wk, wg;
            aim_quad_g7k15_node(i, &x, &wk, &wg);
            if (q->ba || q->bb) {
                double dh;
                const double h = aim_end_map(0.5 + 0.5 * x, q->ba, q->bb, &dh);
                lines[15 * k + i].phi = q->a + (q->b - q->a) * h;
            } else {
                lines[15 * k + i].phi = 0.5 * (q->a + q->b) + 0.5 * (q->b - q->a) * x;
            }
            lines[15 * k + i].status = AIM_ERR_NOMEM;
        }
    }
    aim_line_job lj = {.c = c, .lines = lines};
    aim_int ranges = nl;
#if !defined(__wasm__) && !defined(AIM_DISABLE_PTHREADS)
    lj.n_lines = nl;
#  if defined(_MSC_VER) && !defined(__clang__)
    lj.next_line = 0;
#  else
    atomic_init(&lj.next_line, 0);
#  endif
    lj.use_work_queue = (aim_ctx_num_threads(ctx) > 1 && nl > 1 && nl <= (aim_int)INT_MAX);
    if (lj.use_work_queue && ranges > aim_ctx_num_threads(ctx)) {
        ranges = aim_ctx_num_threads(ctx);
    }
#endif
    aim_parallel_for(ctx, ranges, aim_line_worker, &lj);
    if (work_total) {
        for (aim_int i = 0; i < nl; ++i) aim_ray_work_add(work_total, &lines[i].val.work);
    }
    int32_t status = AIM_OK;
    for (aim_int i = 0; i < nl; ++i) {
        if (lines[i].status != AIM_OK) status = lines[i].status;
    }
    if (status == AIM_OK) {
        for (aim_int i = 0; i < nl; ++i) {
            *n_unlisted_max_nodes += lines[i].n_unlisted_max_nodes;
            *n_coordinate_limit_events += lines[i].n_coordinate_limit_events;
        }
    }
    for (int32_t k = 0; k < n && status == AIM_OK; ++k) {
        aim_pcell *q = &cells[idx[k]];
        double gN = 0.0, gL = 0.0, gE = 0.0, half = 0.5 * (q->b - q->a);
        double g_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
        memset(&q->val, 0, sizeof(q->val));
        q->val.n_channels = c->n_channels;
        q->in_N = q->in_L = q->in_E = 0.0;
        memset(q->out_channel, 0, sizeof(q->out_channel));
        memset(q->in_channel, 0, sizeof(q->in_channel));
        memset(q->coarse_embedded_channel, 0, sizeof(q->coarse_embedded_channel));
        memset(q->fine_difference_channel, 0, sizeof(q->fine_difference_channel));
        for (int i = 0; i < 15; ++i) {
            const aim_line *ln = &lines[15 * k + i];
            double x, wk, wg, dh = 1.0;
            aim_quad_g7k15_node(i, &x, &wk, &wg);
            if (q->ba || q->bb) (void)aim_end_map(0.5 + 0.5 * x, q->ba, q->bb, &dh);
            const double jac = (q->ba || q->bb) ? (half * dh) : half;
            aim_ray_accum v = ln->val;
            *n_points += v.n_points;
            v.n_points = 0;
            aim_ray_accum_add(&q->val, &v, wk * jac);
            gN += wg * jac * ln->val.N;
            gL += wg * jac * (ln->val.K - ln->val.G);
            gE += wg * jac * (ln->val.G + ln->val.V_BIE);
            for (int32_t ch = 0; ch < c->n_channels; ++ch) g_channel[ch] += wg * jac * ln->val.channel[ch];
            q->in_N += wk * jac * ln->err_N;
            q->in_L += wk * jac * ln->err_L;
            q->in_E += wk * jac * ln->err_E;
            *n_rays += ln->n_rays;
            *n_unresolved += ln->n_unresolved;
        }
        q->out_N = fabs(q->val.N - gN);
        q->out_L = fabs((q->val.K - q->val.G) - gL);
        q->out_E = c->fd->compute_bie ? fabs((q->val.G + q->val.V_BIE) - gE) : 0.0;
        q->coarse_embedded_N = q->out_N;
        q->coarse_embedded_L = q->out_L;
        q->coarse_embedded_E = q->out_E;
        q->fine_difference_N = q->fine_difference_L = q->fine_difference_E = 0.0;
        for (int32_t ch = 0; ch < c->n_channels; ++ch) {
            q->out_channel[ch] = fabs(q->val.channel[ch] - g_channel[ch]);
            q->in_channel[ch] = q->val.angular_error_channel[ch];
            q->coarse_embedded_channel[ch] = q->out_channel[ch];
        }
    }
    free(lines);
    return status;
}

/* Before a strict-channel azimuthal cell is accepted, compare its Kronrod value with the sum of its two child rules.
 * The child sum becomes the cell estimate; the independent parent-child difference and child outer errors remain. */
static int32_t aim_pcell_compare_children(
    aim_ctx *ctx, const aim_cub *c, aim_pcell *cells, const int32_t *idx, int32_t n,
    int64_t *n_rays, int64_t *n_points, int64_t *n_unresolved,
    int64_t *n_unlisted_max_nodes, int64_t *n_coordinate_limit_events, aim_ray_work *work_total,
    aim_pcell_child_cache *cache)
{
    if (c->n_channels <= 0 || n <= 0) return AIM_OK;
    if (!cache || !cache->children || !cache->valid || cache->capacity < 1) return AIM_ERR_ARG;
    if (n > INT32_MAX / 2 || (size_t)n > SIZE_MAX / (2u * sizeof(aim_pcell)) ||
        (size_t)n > SIZE_MAX / (2u * sizeof(int32_t))) return AIM_ERR_RANGE;
    const int32_t n_child = 2 * n;
    aim_pcell *children = (aim_pcell *)calloc((size_t)n_child, sizeof(*children));
    int32_t *child_idx = (int32_t *)malloc((size_t)n_child * sizeof(*child_idx));
    if (!children || !child_idx) {
        free(children);
        free(child_idx);
        return AIM_ERR_NOMEM;
    }
    for (int32_t k = 0; k < n; ++k) {
        if (idx[k] < 0 || idx[k] >= cache->capacity) {
            free(children);
            free(child_idx);
            return AIM_ERR_RANGE;
        }
        cache->valid[idx[k]] = 0;
        const aim_pcell *parent = &cells[idx[k]];
        const double mid = 0.5 * (parent->a + parent->b);
        children[2 * k].a = parent->a;
        children[2 * k].b = mid;
        children[2 * k].ba = parent->ba;
        children[2 * k].bb = 0;
        children[2 * k + 1].a = mid;
        children[2 * k + 1].b = parent->b;
        children[2 * k + 1].ba = 0;
        children[2 * k + 1].bb = parent->bb;
        child_idx[2 * k] = 2 * k;
        child_idx[2 * k + 1] = 2 * k + 1;
    }
    const int32_t status = aim_pcells_evaluate(ctx, c, children, child_idx, n_child, n_rays, n_points,
                                                n_unresolved, n_unlisted_max_nodes, n_coordinate_limit_events,
                                                work_total);
    aim_basin_cubature_progress(c, children, child_idx, n_child, "child-evaluate", status,
                                *n_rays, *n_points, *n_unresolved,
                                *n_unlisted_max_nodes, *n_coordinate_limit_events);
    if (status == AIM_OK) {
        for (int32_t k = 0; k < n; ++k) {
            aim_pcell *parent = &cells[idx[k]];
            const aim_pcell *left = &children[2 * k];
            const aim_pcell *right = &children[2 * k + 1];
            aim_pcell_use_fine_children(parent, left, right, c->n_channels);
            cache->children[2u * (size_t)idx[k]] = *left;
            cache->children[2u * (size_t)idx[k] + 1u] = *right;
            cache->valid[idx[k]] = 1;
        }
    }
    aim_basin_cubature_progress(c, cells, idx, n, "child-compare-subset", status,
                                *n_rays, *n_points, *n_unresolved,
                                *n_unlisted_max_nodes, *n_coordinate_limit_events);
    free(children);
    free(child_idx);
    return status;
}

/* pole towards the neighbouring attractor of largest weight / distance^4; the zero of phi towards the next one that
 * is off that axis. Surfaces then lie roughly around the pole. */
static void aim_basin_frame(const aim_basin_field *fd, double e[3][3])
{
    double best = 0.0, second = 0.0;
    int32_t b1 = -1;
    e[2][0] = 0.0; e[2][1] = 0.0; e[2][2] = 1.0;
    e[0][0] = 1.0; e[0][1] = 0.0; e[0][2] = 0.0;
    for (int pass = 0; pass < 2; ++pass) {
        for (int32_t b = 0; b < fd->n_attr; ++b) {
            if (b == fd->target || (pass && b == b1)) continue;
            double v[3], d2 = 0.0, par = 0.0, perp = 0.0;
            for (int q = 0; q < 3; ++q) {
                v[q] = fd->attr_xyz[3 * b + q] - fd->origin[q];
                d2 += v[q] * v[q];
                par += v[q] * e[2][q];
            }
            if (!(d2 > 1e-4)) continue;
            double score = (fd->attr_weight ? fd->attr_weight[b] : 1.0) / (d2 * d2);
            if (pass == 0) {
                if (score > best * (1.0 + 1e-8)) { best = score; b1 = b; }
                continue;
            }
            for (int q = 0; q < 3; ++q) { v[q] -= par * e[2][q]; perp += v[q] * v[q]; }
            if (perp > 1e-4 && score > second * (1.0 + 1e-8)) {
                second = score;
                for (int q = 0; q < 3; ++q) e[0][q] = v[q] / sqrt(perp);
            }
        }
        if (pass == 0 && b1 >= 0) {
            double l = 0.0;
            for (int q = 0; q < 3; ++q) {
                e[2][q] = fd->attr_xyz[3 * b1 + q] - fd->origin[q];
                l += e[2][q] * e[2][q];
            }
            for (int q = 0; q < 3; ++q) e[2][q] /= sqrt(l);
        }
    }
    if (second == 0.0) { /* no second direction: any unit vector across the pole */
        int ax = fabs(e[2][0]) < 0.9 ? 0 : 1;
        double l = 0.0;
        for (int q = 0; q < 3; ++q) {
            e[0][q] = (q == ax ? 1.0 : 0.0) - e[2][ax] * e[2][q];
            l += e[0][q] * e[0][q];
        }
        for (int q = 0; q < 3; ++q) e[0][q] /= sqrt(l);
    }
    e[1][0] = e[2][1] * e[0][2] - e[2][2] * e[0][1];
    e[1][1] = e[2][2] * e[0][0] - e[2][0] * e[0][2];
    e[1][2] = e[2][0] * e[0][1] - e[2][1] * e[0][0];
}

/* A basin whose estimates are met and that is nevertheless not converged says which condition failed: no basin is reported unconverged
 * without a name. The rays that cannot be vouched for are counted per cause (aim_ray_segments); the observer of the context, if any, is
 * told once for the basin. */
static void aim_basin_report_met_but_unresolved(aim_ctx *ctx, const aim_basin_field *fd, const aim_ray_tol *t, const aim_ray_accum *total,
                                                int64_t n_unresolved, double tol_L)
{
    if (!ctx || !ctx->progress_fn || !fd || !t || !total) return;
    static const char *const names[AIM_RAY_CAUSE_COUNT] = {
        "origin owner", "capture unresolved", "unlisted maximum", "scan limit", "coordinate limit", "probe list overflow",
        "crossing limit", "segment limit", "complement limit", "ascent unfinished"
    };
    char causes[200];
    size_t used = 0;
    causes[0] = '\0';
    for (int32_t q = 0; q < AIM_RAY_CAUSE_COUNT && used + 40 < sizeof(causes); ++q) {
        if (total->n_ray_cause[q] <= 0) continue;
        used += (size_t)snprintf(causes + used, sizeof(causes) - used, "%s%s %lld", used ? ", " : "", names[q], (long long)total->n_ray_cause[q]);
    }
    char detail[420];
    (void)snprintf(detail, sizeof(detail),
                   "basin %d: the estimates are met (N %.1e of %.0e, L %.1e of %.0e) but the basin is not converged: %lld unresolved rays (%s), "
                   "%lld unresolved nodes, %lld unconverged panels",
                   (int)fd->target + 1, total->err_N, t->N, total->err_L, tol_L, (long long)n_unresolved, causes[0] ? causes : "no cause recorded",
                   (long long)total->n_unresolved_nodes, (long long)total->n_unconverged);
    aim_report_progress(ctx, "cubature", 0.0, 0, 0, detail);
}

static int32_t aim_basin_cubature_full(aim_ctx *ctx, const aim_basin_field *fd, const aim_ray_tol *t, int64_t max_rays,
                                       aim_ray_accum *total, aim_basin_report *rep)
{
    /* Vector mode reuses exact ray ownership and meridian crossing machinery. Ordinary channel callbacks return
     * stabilizer-averaged channels; all-owner callbacks explicitly scatter each folded sample through its owner map. */
    aim_cub c;
    memset(&c, 0, sizeof(c));
    const int owner_channels = fd && fd->channels && fd->channels->sample_owner;
    if (!fd || !t || !total || (fd->channels &&
        (fd->channels->n_channels <= 0 || fd->channels->n_channels > AIM_BASIN_MAX_CHANNELS ||
         (!fd->channels->sample && !fd->channels->sample_owner) ||
         t->n_channels != fd->channels->n_channels ||
         (owner_channels && fd->channels->phi_fold > AIM_FLOW_WEDGE_MAX_OPS) ||
         (owner_channels && fd->channels->symmetry_certified && !aim_basin_channel_frame_ok(fd->channels)) ||
         (!owner_channels && !aim_basin_channel_symmetry_ok(fd->channels)))) ||
        (fd && !fd->channels && !aim_basin_scalar_symmetry_ok(fd))) return AIM_ERR_ARG;
    if (fd->channels) {
        if (!(t->N > 0.0) || !isfinite(t->N)) return AIM_ERR_ARG;
        for (int32_t ch = 0; ch < t->n_channels; ++ch) {
            if (!(t->channel_abs[ch] > 0.0) || !isfinite(t->channel_abs[ch])) return AIM_ERR_ARG;
        }
    }
    c.fd = fd;
    c.ray_tol = *t;
    c.n_channels = fd->channels ? fd->channels->n_channels : 0;
    c.phi_fold = fd->channels
        ? (fd->channels->phi_fold > 1 ? fd->channels->phi_fold : 1)
        : (fd->symmetry_certified && fd->phi_fold > 1 ? fd->phi_fold : 1);
    const double fold = (double)c.phi_fold;
    const double line_fold = owner_channels ? fold : 1.0;
    c.tol_N = owner_channels ? t->N : t->N / fold;
    c.tol_E = owner_channels ? t->E : t->E / fold;
    c.line_N = (t->N / (4.0 * AIM_PI)) * line_fold; /* wedge measure cancels the owner callback's orbit sum */
    c.line_E = (t->E / (4.0 * AIM_PI)) * line_fold;
    c.tol_L = AIM_L_SLACK * t->L / fold;
    c.line_L = (AIM_L_SLACK * t->L / (4.0 * AIM_PI)) * line_fold;
    for (int32_t ch = 0; ch < c.n_channels; ++ch) {
        c.tol_channel[ch] = owner_channels ? t->channel_abs[ch] : t->channel_abs[ch] / fold;
        c.line_channel[ch] = (t->channel_abs[ch] / (4.0 * AIM_PI)) * line_fold;
    }
    c.n_scan = 8;
    aim_cub_set_frame(&c);

    int32_t n0 = c.phi_fold > 1 ? 2 / c.phi_fold : 2;
    if (n0 < 1) n0 = 1;
    int32_t n = n0, cap = 4 * n0 + 64;
    aim_pcell *cells = (aim_pcell *)calloc((size_t)cap, sizeof(aim_pcell));
    int32_t *idx = (int32_t *)malloc(2u * (size_t)cap * sizeof(int32_t));
    aim_rank *rank = (aim_rank *)malloc((size_t)cap * sizeof(aim_rank));
    aim_pcell_child_cache cache = {0};
    int32_t status = (cells && idx && rank) ? AIM_OK : AIM_ERR_NOMEM;
    if (status == AIM_OK && c.n_channels > 0) status = aim_pcell_child_cache_reserve(&cache, cap);
    int64_t n_rays = 0, n_points = 0, n_unresolved = 0;
    int64_t n_unlisted_max_nodes = 0, n_coordinate_limit_events = 0;
    aim_ray_work work_total = {0};
    int total_ready = 0;
    if (status == AIM_OK) {
        for (int32_t k = 0; k < n; ++k) {
            cells[k].a = AIM_TWO_PI * k / ((double)n * fold);
            cells[k].b = AIM_TWO_PI * (k + 1) / ((double)n * fold);
            if (c.n_channels > 0 && c.phi_fold > 1) {
                cells[k].ba = (k == 0);
                cells[k].bb = (k == n - 1);
            }
            idx[k] = k;
        }
        status = aim_pcells_evaluate(ctx, &c, cells, idx, n, &n_rays, &n_points, &n_unresolved,
                                     &n_unlisted_max_nodes, &n_coordinate_limit_events, &work_total);
        aim_basin_cubature_progress(&c, cells, idx, n, "initial-parent", status,
                                    n_rays, n_points, n_unresolved,
                                    n_unlisted_max_nodes, n_coordinate_limit_events);
        if (status == AIM_OK)
            status = aim_pcell_compare_children(ctx, &c, cells, idx, n, &n_rays, &n_points, &n_unresolved,
                                                &n_unlisted_max_nodes, &n_coordinate_limit_events, &work_total,
                                                c.n_channels > 0 ? &cache : NULL);
    }
    int converged = 0;
    while (status == AIM_OK) {
        double eN = 0.0, eL = 0.0, eE = 0.0, inN = 0.0, inL = 0.0, inE = 0.0;
        double e_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
        double in_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
        double radial_channel[AIM_BASIN_MAX_CHANNELS] = {0.0};
        for (int32_t k = 0; k < n; ++k) {
            eN += cells[k].out_N;
            eL += cells[k].out_L;
            eE += cells[k].out_E;
            inN += cells[k].in_N;
            inL += cells[k].in_L;
            inE += cells[k].in_E;
            for (int32_t ch = 0; ch < c.n_channels; ++ch) {
                e_channel[ch] += cells[k].out_channel[ch];
                in_channel[ch] += cells[k].in_channel[ch];
                radial_channel[ch] += cells[k].val.err_channel[ch];
            }
        }
        int over_L = eL + inL > c.tol_L;
        int channels_met = 1;
        for (int32_t ch = 0; ch < c.n_channels; ++ch) {
            const double channel_error = radial_channel[ch] + e_channel[ch] + in_channel[ch];
            if (!isfinite(channel_error) || channel_error > c.tol_channel[ch]) channels_met = 0;
        }
        int hard_panels_ok = c.n_channels == 0 || (n_unlisted_max_nodes == 0 && n_coordinate_limit_events == 0);
        if (c.n_channels > 0) {
            for (int32_t k = 0; k < n; ++k) {
                if (cells[k].val.n_unresolved_nodes != 0 || cells[k].val.n_unresolved_rays != 0 ||
                    cells[k].val.n_unresolved_signature_rays != 0 ||
                    cells[k].val.n_surface_break_limits != 0) hard_panels_ok = 0;
            }
        }
        aim_basin_cubature_progress(&c, cells, NULL, n, "frontier", status,
                                    n_rays, n_points, n_unresolved,
                                    n_unlisted_max_nodes, n_coordinate_limit_events);
        if (ctx && ctx->progress_fn) {
            /* what the round has reached, against what it needs: the meridian cells, the rays and points so far, and the estimated errors of
             * the population, the Lagrangian and (with the energies) the energy, each with its tolerance (the observer of the context, if any) */
            char pbuf[192];
            (void)snprintf(pbuf, sizeof(pbuf), "round: %d phi cells, %lld rays, %lld points; error N %.1e/%.0e L %.1e/%.0e E %.1e/%.0e",
                           (int)n, (long long)n_rays, (long long)n_points, eN + inN, c.tol_N, eL + inL, c.tol_L,
                           fd->compute_bie ? eE + inE : 0.0, c.tol_E);
            aim_report_progress(ctx, "cubature", 0.0, n, 0, pbuf);
        }
        converged = hard_panels_ok && isfinite(eN + inN) && eN + inN <= c.tol_N && !over_L &&
                    (!fd->compute_bie || (isfinite(eE + inE) && eE + inE <= c.tol_E)) && channels_met;
        if (converged) break;
        if (aim_basin_budget_spent(fd)) break;
        if (c.n_channels > 0 && (n_unlisted_max_nodes != 0 || n_coordinate_limit_events != 0)) break;
        /* halving in phi cannot remove what the meridians leave */
        int angular_channel_floor = 1;
        for (int32_t ch = 0; ch < c.n_channels; ++ch) {
            if (e_channel[ch] > 0.25 * c.tol_channel[ch]) angular_channel_floor = 0;
        }
        if (eN <= 0.25 * c.tol_N && (!over_L || eL <= 0.25 * c.tol_L) &&
            (!fd->compute_bie || eE <= 0.25 * c.tol_E) && angular_channel_floor) {
            break;
        }
        double total_score = 0.0;
        int32_t nr = 0;
        for (int32_t k = 0; k < n; ++k) {
            double sc = cells[k].out_N / c.tol_N + (over_L ? cells[k].out_L / c.tol_L : 0.0) +
                        (fd->compute_bie ? cells[k].out_E / c.tol_E : 0.0);
            for (int32_t ch = 0; ch < c.n_channels; ++ch) {
                if (radial_channel[ch] + e_channel[ch] + in_channel[ch] > c.tol_channel[ch]) {
                    sc += cells[k].out_channel[ch] / c.tol_channel[ch];
                }
            }
            if (sc > 0.0 && cells[k].b - cells[k].a > 1e-6) {
                rank[nr].score = sc;
                rank[nr].idx = k;
                total_score += sc;
                ++nr;
            }
        }
        qsort(rank, (size_t)nr, sizeof(aim_rank), aim_rank_cmp);
        int32_t take = 0;
        double acc = 0.0;
        while (take < nr && acc < 0.7 * total_score) acc += rank[take++].score;
        int64_t split_factor = 2;
        int64_t evaluated_cells = 2LL * (int64_t)n - (int64_t)n0;
        if (c.n_channels > 0) {
            /* Initial parent checks evaluate three cells per interval; each later split
             * evaluates four new grandchildren because its two child summaries are cached. */
            evaluated_cells = 4LL * (int64_t)n - (int64_t)n0;
            split_factor = 4;
        }
        int64_t per_cell = evaluated_cells > 0 ? n_rays / evaluated_cells : 0;
        if (per_cell < 1) per_cell = 1;
        int64_t room = 0;
        if (max_rays > n_rays && per_cell <= INT64_MAX / split_factor)
            room = (max_rays - n_rays) / (split_factor * per_cell);
        if (take > room) take = room > 0 ? (int32_t)room : 0;
        if (take == 0) break;
        const int64_t needed64 = (int64_t)n + (int64_t)take;
        if (needed64 > INT32_MAX) { status = AIM_ERR_RANGE; break; }
        if (needed64 > cap) {
            int64_t grown64 = 2LL * needed64;
            if (grown64 > INT32_MAX) grown64 = needed64;
            if (grown64 > (int64_t)(SIZE_MAX / sizeof(aim_pcell)) ||
                grown64 > (int64_t)(SIZE_MAX / (2u * sizeof(int32_t))) ||
                grown64 > (int64_t)(SIZE_MAX / sizeof(aim_rank))) {
                status = AIM_ERR_RANGE;
                break;
            }
            const int32_t new_cap = (int32_t)grown64;
            aim_pcell *c2 = (aim_pcell *)realloc(cells, (size_t)new_cap * sizeof(*c2));
            if (!c2) { status = AIM_ERR_NOMEM; break; }
            cells = c2;
            int32_t *i2 = (int32_t *)realloc(idx, 2u * (size_t)new_cap * sizeof(*i2));
            if (!i2) { status = AIM_ERR_NOMEM; break; }
            idx = i2;
            aim_rank *r2 = (aim_rank *)realloc(rank, (size_t)new_cap * sizeof(*r2));
            if (!r2) { status = AIM_ERR_NOMEM; break; }
            rank = r2;
            if (c.n_channels > 0) {
                status = aim_pcell_child_cache_reserve(&cache, new_cap);
                if (status != AIM_OK) break;
            }
            cap = new_cap;
        }
        for (int32_t k = 0; k < take; ++k) {
            int32_t at = rank[k].idx;
            if (c.n_channels > 0) {
                if (at < 0 || at >= cache.capacity || !cache.valid[at]) {
                    status = AIM_ERR_PRECISION;
                    break;
                }
                cells[at] = cache.children[2u * (size_t)at];
                cells[n + k] = cache.children[2u * (size_t)at + 1u];
                cache.valid[at] = 0;
                cache.valid[n + k] = 0;
            } else {
                double a = cells[at].a, b = cells[at].b, mid = 0.5 * (a + b);
                cells[at].a = a; cells[at].b = mid;
                cells[n + k].a = mid; cells[n + k].b = b;
            }
            idx[2 * k] = at;
            idx[2 * k + 1] = n + k;
        }
        if (status != AIM_OK) break;
        n += take;
        if (c.n_channels == 0)
            status = aim_pcells_evaluate(ctx, &c, cells, idx, 2 * take, &n_rays, &n_points, &n_unresolved,
                                         &n_unlisted_max_nodes, &n_coordinate_limit_events, &work_total);
        if (status == AIM_OK)
            status = aim_pcell_compare_children(ctx, &c, cells, idx, 2 * take, &n_rays, &n_points, &n_unresolved,
                                                &n_unlisted_max_nodes, &n_coordinate_limit_events, &work_total,
                                                c.n_channels > 0 ? &cache : NULL);
    }
    if (status == AIM_OK) {
        memset(total, 0, sizeof(*total));
        total_ready = 1;
        double ang_N = 0.0, ang_E = 0.0;
        total->n_channels = c.n_channels;
        for (int32_t k = 0; k < n; ++k) {
            aim_ray_accum_add(total, &cells[k].val, 1.0);
            ang_N += cells[k].out_N + cells[k].in_N;
            ang_E += cells[k].out_E + cells[k].in_E;
            if (c.n_channels > 0) {
                total->angular_error_N += cells[k].out_N;
                total->phi_error_N += cells[k].out_N;
                for (int32_t ch = 0; ch < c.n_channels; ++ch) {
                    total->angular_error_channel[ch] += cells[k].out_channel[ch];
                    total->phi_error_channel[ch] += cells[k].out_channel[ch];
                }
            }
        }
        total->work = work_total;
        total->n_points = n_points;
        if (c.n_channels > 0 && c.phi_fold > 1 && !owner_channels) {
            aim_basin_channel_unfold(total, fd->channels);
            ang_N *= fold;
            ang_E *= fold;
        } else if (c.n_channels == 0 && c.phi_fold > 1) {
            aim_basin_scalar_unfold(total, fd);
            ang_N *= fold;
            ang_E *= fold;
        }
        if (c.n_channels > 0) {
            total->n_unlisted_max_nodes = n_unlisted_max_nodes;
            total->n_coordinate_limit_events = n_coordinate_limit_events;
        }
        int result_converged = converged;
        if (c.n_channels > 0) {
            int channel_errors_ok = 1;
            for (int32_t ch = 0; ch < c.n_channels; ++ch) {
                const double channel_error = total->err_channel[ch] + total->angular_error_channel[ch];
                if (!isfinite(total->channel[ch]) || !isfinite(total->err_channel[ch]) ||
                    !isfinite(total->angular_error_channel[ch]) || !isfinite(channel_error) ||
                    channel_error > t->channel_abs[ch]) {
                    channel_errors_ok = 0;
                }
            }
            const double population_error = total->err_N + total->angular_error_N;
            const int population_errors_ok = isfinite(total->N) && isfinite(population_error) && population_error <= t->N;
            const int strict_hard_ok = n_unlisted_max_nodes == 0 && n_coordinate_limit_events == 0 &&
                                       total->n_unresolved_nodes == 0 && total->n_unresolved_rays == 0 &&
                                       total->n_unresolved_signature_rays == 0 &&
                                       total->n_surface_break_limits == 0;
            result_converged = converged && strict_hard_ok && population_errors_ok && isfinite(total->err_L) &&
                               (!fd->compute_bie || isfinite(total->err_V)) && total->err_L <= c.tol_L * fold &&
                               (!fd->compute_bie || total->err_V <= t->E) && channel_errors_ok;
        } else if (rep) {
            const int population_errors_ok = total->err_N <= t->N;
            result_converged = converged && n_unresolved == 0 && total->n_unresolved_nodes == 0 &&
                               population_errors_ok && total->err_L <= c.tol_L * fold &&
                               (!fd->compute_bie || total->err_V <= t->E);
        }
        if (rep) {
            rep->radial_error_N = total->err_N;
            rep->radial_error_L = total->err_L;
            rep->radial_error_E = total->err_V;
            rep->angular_error_N = c.n_channels > 0 ? total->angular_error_N : ang_N;
            rep->angular_error_E = ang_E;
            rep->n_rays = n_rays;
            rep->n_points = n_points;
            int64_t bad;
            if (c.n_channels > 0) {
                bad = total->n_unconverged + total->n_unresolved_nodes +
                      total->n_unresolved_rays + total->n_unresolved_signature_rays + total->n_surface_break_limits +
                      (n_unlisted_max_nodes > 0) + (n_coordinate_limit_events > 0);
            } else {
                bad = total->n_unconverged + n_unresolved + total->n_unresolved_nodes;
            }
            rep->n_unconverged_panels = bad > INT32_MAX ? INT32_MAX : (int32_t)bad;
            rep->converged = result_converged;
            if (c.n_channels == 0 && converged && !result_converged)
                aim_basin_report_met_but_unresolved(ctx, fd, t, total, n_unresolved, c.tol_L * fold);
        }
        if (aim_basin_budget_spent(fd))
            aim_error_detail_set("the wall-clock budget of the ray integration (basin.max_seconds, --max-seconds) was spent after "
                                 "%lld rays: later points are unresolved, the populations and energies are not converged",
                                 (long long)n_rays);
        if (c.n_channels > 0 && !rep && !result_converged) status = AIM_ERR_CONVERGE;
    }
    if (total_ready && fd->channels && aim_unit(fd) < 1.0) {
        const double unit = aim_unit(fd);
        for (int q = 0; q < 3; ++q) total->dip[q] *= unit;
        total->vol *= unit * unit * unit;
    }
    free(cells);
    free(idx);
    free(rank);
    aim_pcell_child_cache_free(&cache);
    return status;
}

/* The cubature of a basin: the single meridian for a channel field that is certified axially invariant (and whose sentinel agrees), the
 * azimuthal cubature otherwise. `route` says which ran and, when the single meridian was withdrawn, why. */
int32_t aim_basin_cubature_ex(aim_ctx *ctx, const aim_basin_field *fd, const aim_ray_tol *t, int64_t max_rays,
                              aim_ray_accum *total, aim_basin_report *rep, aim_cubature_route *route)
{
    aim_cubature_route local;
    if (!route) route = &local;
    memset(route, 0, sizeof(*route));
    if (fd && fd->channels && fd->channels->axial_meridian && total) {
        aim_ray_accum axial_total;
        aim_basin_report axial_report;
        memset(&axial_report, 0, sizeof(axial_report));
        const int32_t rc = aim_basin_cubature_axial(ctx, fd, t, &axial_total, rep ? &axial_report : NULL, route);
        if (rc == AIM_OK) {
            *total = axial_total;
            if (rep) *rep = axial_report;
            return AIM_OK;
        }
        if (rc == AIM_ERR_NOMEM && !route->withdrawn) {
            /* the rays of the meridian are kept together (a round of refinement at a time), which the full cubature's lines are not: where they
             * cannot be allocated the full cubature may still run, and the route says so */
            route->kind = 0;
            route->withdrawn = 1;
            (void)snprintf(route->note, sizeof(route->note), "the rays of the meridian could not be allocated");
        }
        if (!route->withdrawn) return rc;
        /* withdrawn (the sentinel disagreed, or the meridian could not meet its budgets): the route record says why, and the full cubature
         * runs, as it did for this basin before the route existed */
        const aim_cubature_route withdrawn = *route;
        memset(route, 0, sizeof(*route));
        route->withdrawn = 1;
        route->sentinel_worst = withdrawn.sentinel_worst;
        route->sentinel_delta = withdrawn.sentinel_delta;
        route->discarded_points = withdrawn.discarded_points;
        route->n_sentinel_rays = withdrawn.n_sentinel_rays;
        route->phi = withdrawn.phi;
        memcpy(route->note, withdrawn.note, sizeof(route->note));
    }
    return aim_basin_cubature_full(ctx, fd, t, max_rays, total, rep);
}

int32_t aim_basin_cubature(aim_ctx *ctx, const aim_basin_field *fd, const aim_ray_tol *t, int64_t max_rays,
                           aim_ray_accum *total, aim_basin_report *rep)
{
    return aim_basin_cubature_ex(ctx, fd, t, max_rays, total, rep, NULL);
}
