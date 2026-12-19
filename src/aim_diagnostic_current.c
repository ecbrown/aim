/*
 * aim_diagnostic_current.c — Probability current through supplied triangle meshes
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/diagnostics.h"

typedef int32_t (*aim_diagnostic_current_eval_fn)(
    void *user, double time_au, const double xyz[3], int32_t need_rho,
    int32_t need_div, double *rho_out, double j_out[3], double *div_out);

typedef struct aim_diagnostic_wfn_eval {
    const aim_wfn *wfn;
    double *scratch;
} aim_diagnostic_wfn_eval;

typedef struct aim_diagnostic_4c_eval {
    const aim_wfx_4c_density *density;
} aim_diagnostic_4c_eval;

typedef struct aim_diagnostic_current_integral {
    double lab;
    double lab_abs;
    double boundary;
    double boundary_abs;
    double continuity_sq;
    double continuity_abs;
    double area;
} aim_diagnostic_current_integral;

typedef struct aim_diagnostic_current_adaptive {
    aim_diagnostic_current_integral integral;
    double lab_error;
    double boundary_error;
    double continuity_error;
    int32_t converged;
    int32_t max_depth_reached;
} aim_diagnostic_current_adaptive;

enum { AIM_DIAGNOSTIC_CURRENT_DEFAULT_MAX_DEPTH = 4, AIM_DIAGNOSTIC_CURRENT_MAX_DEPTH = 12 };

static int aim_diagnostic_all_finite(const double *x, size_t n);

static double aim_diagnostic_triangle_area_normal(double tri[3][3], double normal_out[3])
{
    double e1[3], e2[3], n[3];
    for (int k = 0; k < 3; ++k) {
        e1[k] = tri[1][k] - tri[0][k];
        e2[k] = tri[2][k] - tri[0][k];
    }
    n[0] = e1[1] * e2[2] - e1[2] * e2[1];
    n[1] = e1[2] * e2[0] - e1[0] * e2[2];
    n[2] = e1[0] * e2[1] - e1[1] * e2[0];
    const double twice_area = hypot(hypot(n[0], n[1]), n[2]);
    if (!(twice_area > 0.0) || !isfinite(twice_area)) return NAN;
    if (normal_out) {
        normal_out[0] = n[0] / twice_area;
        normal_out[1] = n[1] / twice_area;
        normal_out[2] = n[2] / twice_area;
    }
    return 0.5 * twice_area;
}

static int32_t aim_diagnostic_triangle_rule(
    void *eval_user, aim_diagnostic_current_eval_fn eval,
    double tri[3][3], double velocity[3][3], int32_t need_boundary,
    int32_t need_continuity, const aim_diagnostic_current_options *options,
    aim_diagnostic_current_integral *integral_out)
{
    static const double bary[3][3] = {
        {2.0 / 3.0, 1.0 / 6.0, 1.0 / 6.0},
        {1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0},
        {1.0 / 6.0, 1.0 / 6.0, 2.0 / 3.0}
    };
    memset(integral_out, 0, sizeof(*integral_out));
    double nhat[3];
    const double area = aim_diagnostic_triangle_area_normal(tri, nhat);
    if (!(area > 0.0) || !isfinite(area)) return AIM_ERR_ARG;
    integral_out->area = area;
    for (int q = 0; q < 3; ++q) {
        double xyz[3] = {0.0, 0.0, 0.0};
        for (int k = 0; k < 3; ++k) {
            xyz[k] = bary[q][0] * tri[0][k] + bary[q][1] * tri[1][k] + bary[q][2] * tri[2][k];
        }
        double rho = 0.0, j[3] = {0.0, 0.0, 0.0}, divj = 0.0;
        int32_t rc = eval(eval_user, options->time_au, xyz, need_boundary, need_continuity,
                          &rho, j, &divj);
        if (rc != AIM_OK) return rc;
        if (!aim_diagnostic_all_finite(j, 3u) || (need_boundary && !isfinite(rho)) ||
            (need_continuity && !isfinite(divj))) return AIM_ERR_RANGE;
        const double weight = area / 3.0;
        const double jn = j[0] * nhat[0] + j[1] * nhat[1] + j[2] * nhat[2];
        integral_out->lab += weight * jn;
        integral_out->lab_abs += weight * fabs(jn);
        if (need_boundary) {
            double v[3];
            for (int k = 0; k < 3; ++k) {
                v[k] = bary[q][0] * velocity[0][k] + bary[q][1] * velocity[1][k] + bary[q][2] * velocity[2][k];
            }
            const double vn = v[0] * nhat[0] + v[1] * nhat[1] + v[2] * nhat[2];
            const double boundary = weight * rho * vn;
            integral_out->boundary += boundary;
            integral_out->boundary_abs += fabs(boundary);
        }
        if (need_continuity) {
            double drho_dt = 0.0;
            if (options->density_time_mode == AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK) {
                rc = options->density_dt_eval(options->density_dt_user, options->time_au, xyz, &drho_dt);
                if (rc != AIM_OK) return rc;
                if (!isfinite(drho_dt)) return AIM_ERR_RANGE;
            }
            const double residual = drho_dt + divj;
            integral_out->continuity_sq += weight * residual * residual;
            integral_out->continuity_abs += weight * fabs(residual);
        }
    }
    if (!isfinite(integral_out->lab) || !isfinite(integral_out->lab_abs) ||
        !isfinite(integral_out->boundary) || !isfinite(integral_out->boundary_abs) ||
        !isfinite(integral_out->continuity_sq) || !isfinite(integral_out->continuity_abs)) return AIM_ERR_RANGE;
    return AIM_OK;
}

static void aim_diagnostic_current_integral_add(
    aim_diagnostic_current_integral *total, const aim_diagnostic_current_integral *part)
{
    total->lab += part->lab;
    total->lab_abs += part->lab_abs;
    total->boundary += part->boundary;
    total->boundary_abs += part->boundary_abs;
    total->continuity_sq += part->continuity_sq;
    total->continuity_abs += part->continuity_abs;
    total->area += part->area;
}

static void aim_diagnostic_triangle_children(
    double tri[3][3], double velocity[3][3],
    double child[4][3][3], double child_velocity[4][3][3])
{
    double ab[3], bc[3], ca[3], vab[3], vbc[3], vca[3];
    for (int k = 0; k < 3; ++k) {
        ab[k] = 0.5 * tri[0][k] + 0.5 * tri[1][k];
        bc[k] = 0.5 * tri[1][k] + 0.5 * tri[2][k];
        ca[k] = 0.5 * tri[2][k] + 0.5 * tri[0][k];
        vab[k] = velocity ? 0.5 * velocity[0][k] + 0.5 * velocity[1][k] : 0.0;
        vbc[k] = velocity ? 0.5 * velocity[1][k] + 0.5 * velocity[2][k] : 0.0;
        vca[k] = velocity ? 0.5 * velocity[2][k] + 0.5 * velocity[0][k] : 0.0;
    }
    memcpy(child[0][0], tri[0], 3u * sizeof(double));
    memcpy(child[0][1], ab, 3u * sizeof(double));
    memcpy(child[0][2], ca, 3u * sizeof(double));
    memcpy(child[1][0], ab, 3u * sizeof(double));
    memcpy(child[1][1], tri[1], 3u * sizeof(double));
    memcpy(child[1][2], bc, 3u * sizeof(double));
    memcpy(child[2][0], ca, 3u * sizeof(double));
    memcpy(child[2][1], bc, 3u * sizeof(double));
    memcpy(child[2][2], tri[2], 3u * sizeof(double));
    memcpy(child[3][0], ab, 3u * sizeof(double));
    memcpy(child[3][1], bc, 3u * sizeof(double));
    memcpy(child[3][2], ca, 3u * sizeof(double));
    if (child_velocity) {
        memcpy(child_velocity[0][0], velocity ? velocity[0] : vab, 3u * sizeof(double));
        memcpy(child_velocity[0][1], vab, 3u * sizeof(double));
        memcpy(child_velocity[0][2], vca, 3u * sizeof(double));
        memcpy(child_velocity[1][0], vab, 3u * sizeof(double));
        memcpy(child_velocity[1][1], velocity ? velocity[1] : vbc, 3u * sizeof(double));
        memcpy(child_velocity[1][2], vbc, 3u * sizeof(double));
        memcpy(child_velocity[2][0], vca, 3u * sizeof(double));
        memcpy(child_velocity[2][1], vbc, 3u * sizeof(double));
        memcpy(child_velocity[2][2], velocity ? velocity[2] : vca, 3u * sizeof(double));
        memcpy(child_velocity[3][0], vab, 3u * sizeof(double));
        memcpy(child_velocity[3][1], vbc, 3u * sizeof(double));
        memcpy(child_velocity[3][2], vca, 3u * sizeof(double));
    }
}

static int32_t aim_diagnostic_current_adaptive_triangle(
    void *eval_user, aim_diagnostic_current_eval_fn eval, double tri[3][3],
    double velocity[3][3], int32_t need_boundary, int32_t need_continuity,
    const aim_diagnostic_current_options *options, double total_area,
    double abs_flux_tol, double abs_cont_tol, double rel_tol, int32_t max_depth,
    int32_t depth, aim_diagnostic_current_adaptive *out)
{
    memset(out, 0, sizeof(*out));
    const double area = aim_diagnostic_triangle_area_normal(tri, NULL);
    if (!(area > 0.0) || !isfinite(area)) return AIM_ERR_ARG;
    aim_diagnostic_current_integral coarse;
    int32_t rc = aim_diagnostic_triangle_rule(eval_user, eval, tri, velocity, need_boundary,
                                               need_continuity, options, &coarse);
    if (rc != AIM_OK) return rc;

    double children[4][3][3], child_velocity[4][3][3];
    aim_diagnostic_triangle_children(tri, velocity, children, child_velocity);
    aim_diagnostic_current_integral fine;
    memset(&fine, 0, sizeof(fine));
    for (int c = 0; c < 4; ++c) {
        aim_diagnostic_current_integral part;
        rc = aim_diagnostic_triangle_rule(eval_user, eval, children[c], child_velocity[c], need_boundary,
                                           need_continuity, options, &part);
        if (rc != AIM_OK) return rc;
        aim_diagnostic_current_integral_add(&fine, &part);
    }
    const double err_lab = fabs(fine.lab - coarse.lab);
    const double err_boundary = need_boundary ? fabs(fine.boundary - coarse.boundary) : 0.0;
    const double err_cont = need_continuity ? fabs(fine.continuity_abs - coarse.continuity_abs) : 0.0;
    const double area_fraction = area / total_area;
    const int32_t pass_lab = err_lab <= abs_flux_tol * area_fraction + rel_tol * fine.lab_abs;
    const int32_t pass_boundary = !need_boundary ||
        err_boundary <= abs_flux_tol * area_fraction + rel_tol * fine.boundary_abs;
    const int32_t pass_cont = !need_continuity ||
        err_cont <= abs_cont_tol * area_fraction + rel_tol * fine.continuity_abs;
    if ((pass_lab && pass_boundary && pass_cont) || depth >= max_depth) {
        out->integral = fine;
        out->lab_error = err_lab;
        out->boundary_error = need_boundary ? err_boundary : 0.0;
        out->continuity_error = need_continuity ? err_cont : 0.0;
        out->converged = pass_lab && pass_boundary && pass_cont;
        out->max_depth_reached = depth >= max_depth;
        return AIM_OK;
    }

    out->converged = 1;
    for (int c = 0; c < 4; ++c) {
        aim_diagnostic_current_adaptive part;
        rc = aim_diagnostic_current_adaptive_triangle(
            eval_user, eval, children[c], child_velocity[c], need_boundary, need_continuity, options,
            total_area, abs_flux_tol, abs_cont_tol, rel_tol, max_depth, depth + 1, &part);
        if (rc != AIM_OK) return rc;
        aim_diagnostic_current_integral_add(&out->integral, &part.integral);
        out->lab_error += part.lab_error;
        out->boundary_error += part.boundary_error;
        out->continuity_error += part.continuity_error;
        out->converged = out->converged && part.converged;
        out->max_depth_reached = out->max_depth_reached || part.max_depth_reached;
    }
    return AIM_OK;
}

static int aim_diagnostic_all_finite(const double *x, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        if (!isfinite(x[i])) return 0;
    }
    return 1;
}

static void aim_diagnostic_current_result_init(aim_diagnostic_current_result *r)
{
    memset(r, 0, sizeof(*r));
    r->signed_lab_flux_e_per_au = NAN;
    r->boundary_transport_e_per_au = NAN;
    r->signed_relative_flux_e_per_au = NAN;
    r->continuity_surface_rms_e_bohr3_au = NAN;
    r->continuity_surface_l1_e_per_bohr_au = NAN;
    r->lab_flux_error_estimate_e_per_au = NAN;
    r->boundary_transport_error_estimate_e_per_au = NAN;
    r->continuity_l1_error_estimate_e_per_bohr_au = NAN;
    r->mesh_area_bohr2 = NAN;
    r->absolute_flux_tolerance_e_per_au = NAN;
    r->absolute_continuity_tolerance_e_per_bohr_au = NAN;
    r->relative_tolerance = NAN;
}

static int32_t aim_diagnostic_eval_wfn(
    void *user, double time_au, const double xyz[3], int32_t need_rho,
    int32_t need_div, double *rho_out, double j_out[3], double *div_out)
{
    aim_diagnostic_wfn_eval *e = (aim_diagnostic_wfn_eval *)user;
    return aim_eval_wfn_current_point(
        e->wfn, time_au, xyz, e->scratch,
        need_rho ? rho_out : NULL, NULL, j_out, need_div ? div_out : NULL);
}

static int32_t aim_diagnostic_eval_4c(
    void *user, double time_au, const double xyz[3], int32_t need_rho,
    int32_t need_div, double *rho_out, double j_out[3], double *div_out)
{
    (void)time_au;
    aim_diagnostic_4c_eval *e = (aim_diagnostic_4c_eval *)user;
    int32_t rc;
    if (need_div) {
        rc = aim_wfx_4c_density_eval_current_div(e->density, xyz, j_out, div_out);
    } else {
        rc = aim_wfx_4c_density_eval_current(e->density, xyz, j_out);
    }
    if (rc != AIM_OK) return rc;
    if (need_rho) {
        double grad[3];
        rc = aim_wfx_4c_density_eval_point(e->density, xyz, 0, rho_out, grad, NULL);
    }
    return rc;
}

static int32_t aim_diagnostic_validate_surface(
    const aim_diagnostic_surface *s, int32_t need_moving_velocity)
{
    if (!s || s->n_vertices < 3 || s->n_triangles < 1 || !s->vertices_xyz_bohr || !s->triangles_idx) {
        return AIM_ERR_ARG;
    }
    if (s->surface_kind != AIM_DIAGNOSTIC_SURFACE_IAS_PATCH) return AIM_ERR_UNSUPPORTED;
    const size_t nv = (size_t)s->n_vertices;
    const size_t nt = (size_t)s->n_triangles;
    if (nv > SIZE_MAX / (3u * sizeof(double)) || nt > SIZE_MAX / (3u * sizeof(int32_t))) {
        return AIM_ERR_RANGE;
    }
    if (!aim_diagnostic_all_finite(s->vertices_xyz_bohr, 3u * nv)) return AIM_ERR_ARG;
    if (s->boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY) {
        if (!s->vertex_velocity_bohr_per_au ||
            !aim_diagnostic_all_finite(s->vertex_velocity_bohr_per_au, 3u * nv)) return AIM_ERR_ARG;
    } else if (s->boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_STATIONARY ||
               s->boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED) {
        if (s->vertex_velocity_bohr_per_au) return AIM_ERR_ARG;
    } else {
        return AIM_ERR_ARG;
    }
    if (need_moving_velocity && s->boundary_motion != AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY) {
        return AIM_ERR_ARG;
    }
    for (int32_t t = 0; t < s->n_triangles; ++t) {
        const int32_t *tri = s->triangles_idx + 3u * (size_t)t;
        if (tri[0] < 0 || tri[0] >= s->n_vertices || tri[1] < 0 || tri[1] >= s->n_vertices ||
            tri[2] < 0 || tri[2] >= s->n_vertices || tri[0] == tri[1] || tri[1] == tri[2] || tri[2] == tri[0]) {
            return AIM_ERR_ARG;
        }
    }
    return AIM_OK;
}

static int32_t aim_diagnostic_integrate_current(
    aim_ctx *ctx, void *eval_user, aim_diagnostic_current_eval_fn eval, int32_t operator_kind,
    const aim_diagnostic_surface *surface, const aim_diagnostic_current_options *options,
    double *vertex_current_xyz_au_out, aim_diagnostic_current_result *result_out)
{
    if (!result_out) return AIM_ERR_ARG;
    aim_diagnostic_current_result_init(result_out);
    if (!eval) return AIM_ERR_ARG;

    aim_diagnostic_current_options opt;
    memset(&opt, 0, sizeof(opt));
    if (options) opt = *options;
    if (ctx) {
        if (!options || aim_ctx_param_is_set_key(ctx, "diag.time_au"))
            opt.time_au = aim_ctx_param_f64_or(ctx, "diag.time_au", opt.time_au);
        if (!options || aim_ctx_param_is_set_key(ctx, "diag.flux_tol"))
            opt.absolute_flux_tolerance_e_per_au =
                aim_ctx_param_f64_or(ctx, "diag.flux_tol", opt.absolute_flux_tolerance_e_per_au);
        if (!options || aim_ctx_param_is_set_key(ctx, "diag.cont_tol"))
            opt.absolute_continuity_tolerance_e_per_bohr_au =
                aim_ctx_param_f64_or(ctx, "diag.cont_tol", opt.absolute_continuity_tolerance_e_per_bohr_au);
        if (!options || aim_ctx_param_is_set_key(ctx, "diag.rel_tol"))
            opt.relative_tolerance = aim_ctx_param_f64_or(ctx, "diag.rel_tol", opt.relative_tolerance);
        if (!options || aim_ctx_param_is_set_key(ctx, "diag.max_depth"))
            opt.max_refinement_depth = (int32_t)aim_ctx_param_i64_or(
                ctx, "diag.max_depth", opt.max_refinement_depth);
    }
    if (!isfinite(opt.time_au) || opt.density_time_mode < AIM_DIAGNOSTIC_DENSITY_TIME_UNAVAILABLE ||
        opt.density_time_mode > AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK) return AIM_ERR_ARG;
    if ((opt.density_time_mode == AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK && !opt.density_dt_eval) ||
        (opt.density_time_mode != AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK && opt.density_dt_eval)) return AIM_ERR_ARG;
    if (!isfinite(opt.absolute_flux_tolerance_e_per_au) ||
        !isfinite(opt.absolute_continuity_tolerance_e_per_bohr_au) ||
        !isfinite(opt.relative_tolerance)) return AIM_ERR_ARG;
    const double abs_flux_tol = opt.absolute_flux_tolerance_e_per_au > 0.0
        ? opt.absolute_flux_tolerance_e_per_au : 1e-8;
    const double abs_cont_tol = opt.absolute_continuity_tolerance_e_per_bohr_au > 0.0
        ? opt.absolute_continuity_tolerance_e_per_bohr_au : 1e-8;
    const double rel_tol = opt.relative_tolerance > 0.0 ? opt.relative_tolerance : 1e-6;
    const int depth_set = ctx && aim_ctx_param_is_set_key(ctx, "diag.max_depth");
    int32_t max_depth = (opt.max_refinement_depth > 0 || depth_set)
        ? opt.max_refinement_depth : AIM_DIAGNOSTIC_CURRENT_DEFAULT_MAX_DEPTH;
    if (max_depth < 0 || max_depth > AIM_DIAGNOSTIC_CURRENT_MAX_DEPTH) return AIM_ERR_RANGE;
    int32_t rc = aim_diagnostic_validate_surface(surface, 0);
    if (rc != AIM_OK) return rc;

    const int32_t need_continuity = opt.density_time_mode != AIM_DIAGNOSTIC_DENSITY_TIME_UNAVAILABLE;
    const int32_t need_rho = surface->boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY;
    const int32_t relative_available = surface->boundary_motion != AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED;
    const size_t nvert3 = 3u * (size_t)surface->n_vertices;

    double total_area = 0.0;
    for (int32_t t = 0; t < surface->n_triangles; ++t) {
        const int32_t *indices = surface->triangles_idx + 3u * (size_t)t;
        double tri[3][3];
        for (int v = 0; v < 3; ++v) {
            memcpy(tri[v], surface->vertices_xyz_bohr + 3u * (size_t)indices[v], 3u * sizeof(double));
        }
        const double tri_area = aim_diagnostic_triangle_area_normal(tri, NULL);
        if (!(tri_area > 0.0) || !isfinite(tri_area)) return AIM_ERR_ARG;
        total_area += tri_area;
        if (!isfinite(total_area)) return AIM_ERR_RANGE;
    }

    double *vertex_tmp = NULL;
    if (vertex_current_xyz_au_out) {
        if (nvert3 > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
        vertex_tmp = (double *)malloc(nvert3 * sizeof(double));
        if (!vertex_tmp) return AIM_ERR_NOMEM;
        for (int32_t v = 0; v < surface->n_vertices; ++v) {
            double j[3] = {0.0, 0.0, 0.0};
            rc = eval(eval_user, opt.time_au, surface->vertices_xyz_bohr + 3u * (size_t)v,
                      0, 0, NULL, j, NULL);
            if (rc != AIM_OK || !aim_diagnostic_all_finite(j, 3u)) {
                free(vertex_tmp);
                return rc == AIM_OK ? AIM_ERR_RANGE : rc;
            }
            memcpy(vertex_tmp + 3u * (size_t)v, j, 3u * sizeof(double));
        }
    }

    aim_diagnostic_current_integral total;
    memset(&total, 0, sizeof(total));
    double lab_error = 0.0, boundary_error = 0.0, continuity_error = 0.0;
    int32_t quadrature_converged = 1, max_depth_reached = 0;
    for (int32_t t = 0; t < surface->n_triangles; ++t) {
        const int32_t *indices = surface->triangles_idx + 3u * (size_t)t;
        double tri[3][3], velocity[3][3] = {{0.0}};
        for (int v = 0; v < 3; ++v) {
            memcpy(tri[v], surface->vertices_xyz_bohr + 3u * (size_t)indices[v], 3u * sizeof(double));
            if (need_rho) {
                memcpy(velocity[v], surface->vertex_velocity_bohr_per_au + 3u * (size_t)indices[v],
                       3u * sizeof(double));
            }
        }
        aim_diagnostic_current_adaptive adaptive;
        rc = aim_diagnostic_current_adaptive_triangle(
            eval_user, eval, tri, velocity, need_rho, need_continuity, &opt,
            total_area, abs_flux_tol, abs_cont_tol, rel_tol, max_depth, 1, &adaptive);
        if (rc != AIM_OK) {
            free(vertex_tmp);
            return rc;
        }
        aim_diagnostic_current_integral_add(&total, &adaptive.integral);
        lab_error += adaptive.lab_error;
        boundary_error += adaptive.boundary_error;
        continuity_error += adaptive.continuity_error;
        quadrature_converged = quadrature_converged && adaptive.converged;
        max_depth_reached = max_depth_reached || adaptive.max_depth_reached;
    }
    if (!isfinite(total.lab) || !isfinite(total.boundary) || !isfinite(total.area) ||
        !isfinite(lab_error) || !isfinite(boundary_error) ||
        (need_continuity && (!isfinite(total.continuity_sq) || !isfinite(total.continuity_abs) ||
                             !isfinite(continuity_error)))) {
        free(vertex_tmp);
        return AIM_ERR_RANGE;
    }

    aim_diagnostic_current_result result;
    aim_diagnostic_current_result_init(&result);
    result.signed_lab_flux_e_per_au = total.lab;
    result.current_operator = operator_kind;
    result.frame_convention = AIM_DIAGNOSTIC_CURRENT_FRAME_CARTESIAN_SLICE;
    result.boundary_motion = surface->boundary_motion;
    result.density_time_mode = opt.density_time_mode;
    result.time_au = opt.time_au;
    result.lab_flux_error_estimate_e_per_au = lab_error;
    result.boundary_transport_error_estimate_e_per_au =
        surface->boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED ? NAN : boundary_error;
    result.continuity_l1_error_estimate_e_per_bohr_au = need_continuity ? continuity_error : NAN;
    result.absolute_flux_tolerance_e_per_au = abs_flux_tol;
    result.absolute_continuity_tolerance_e_per_bohr_au = abs_cont_tol;
    result.relative_tolerance = rel_tol;
    result.max_refinement_depth = max_depth;
    result.quadrature_converged = quadrature_converged;
    result.quadrature_max_depth_reached = max_depth_reached;
    result.n_triangles_total = surface->n_triangles;
    result.n_triangles_integrated = surface->n_triangles;
    result.mesh_area_bohr2 = total.area;
    result.orientation_is_supplied_winding = 1;
    result.outward_orientation_certified = 0;
    result.physical_boundary_coverage_available = 0;
    result.closed_basin_balance_available = 0;
    if (relative_available) {
        result.boundary_transport_e_per_au = need_rho ? total.boundary : 0.0;
        result.signed_relative_flux_e_per_au = total.lab - result.boundary_transport_e_per_au;
        result.relative_flux_available = 1;
    }
    if (need_continuity) {
        result.continuity_surface_rms_e_bohr3_au = sqrt(total.continuity_sq / total.area);
        result.continuity_surface_l1_e_per_bohr_au = total.continuity_abs;
        result.continuity_control_available = 1;
    }
    if (vertex_tmp) {
        memcpy(vertex_current_xyz_au_out, vertex_tmp, nvert3 * sizeof(double));
        free(vertex_tmp);
    }
    *result_out = result;
    return quadrature_converged ? AIM_OK : AIM_ERR_CONVERGE;
}

int32_t aim_diagnostic_current_wfn(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_diagnostic_surface *surface,
    const aim_diagnostic_current_options *options, double *vertex_current_xyz_au_out,
    aim_diagnostic_current_result *result_out)
{
    if (!wfn || wfn->nao <= 0 || (size_t)wfn->nao > SIZE_MAX / (10u * sizeof(double))) {
        if (result_out) aim_diagnostic_current_result_init(result_out);
        return AIM_ERR_ARG;
    }
    aim_diagnostic_wfn_eval eval;
    eval.wfn = wfn;
    eval.scratch = (double *)malloc(10u * (size_t)wfn->nao * sizeof(double));
    if (!eval.scratch) {
        if (result_out) aim_diagnostic_current_result_init(result_out);
        return AIM_ERR_NOMEM;
    }
    aim_diagnostic_current_options frame_options;
    if (!options) {
        memset(&frame_options, 0, sizeof(frame_options));
        frame_options.time_au = wfn->em_time_au;
        options = &frame_options;
    }
    int32_t rc = aim_diagnostic_integrate_current(
        ctx, &eval, aim_diagnostic_eval_wfn, AIM_DIAGNOSTIC_CURRENT_OPERATOR_SCALAR_PROBABILITY,
        surface, options, vertex_current_xyz_au_out, result_out);
    free(eval.scratch);
    return rc;
}

int32_t aim_diagnostic_current_4c(
    aim_ctx *ctx, const aim_wfx_4c_density *density, const aim_diagnostic_surface *surface,
    const aim_diagnostic_current_options *options, double *vertex_current_xyz_au_out,
    aim_diagnostic_current_result *result_out)
{
    if (!density) {
        if (result_out) aim_diagnostic_current_result_init(result_out);
        return AIM_ERR_ARG;
    }
    aim_diagnostic_4c_eval eval;
    eval.density = density;
    aim_diagnostic_current_options frame_options;
    if (!options) {
        memset(&frame_options, 0, sizeof(frame_options));
        frame_options.time_au = density->em_time_au;
        options = &frame_options;
    }
    return aim_diagnostic_integrate_current(
        ctx, &eval, aim_diagnostic_eval_4c, AIM_DIAGNOSTIC_CURRENT_OPERATOR_DIRAC_PROBABILITY,
        surface, options, vertex_current_xyz_au_out, result_out);
}
