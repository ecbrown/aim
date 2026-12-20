/*
 * aim_scene.c — Pure-C17 3D Molecular-Graph Scene Tracer & Exporters
 *               (Interactive Web JS, JSON, Publication SVG, Binary ECMA-363 U3D for 3D-PDF)
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/scene.h"
#include "aim_json_internal.h"

#include <float.h>
#include <locale.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int aim_scene_utf8(const char *s)
{
    while (*s) {
        if ((unsigned char)*s < 0x80u) {
            ++s;
            continue;
        }
        char bytes[4];
        if (!aim_json_string_char(&s, bytes)) {
            return 0;
        }
    }
    return 1;
}

static int32_t aim_scene_wfn_source_eval(void *user, const double xyz[3], int32_t deriv_order,
                                         double *scratch, double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    const aim_wfn *wfn = (const aim_wfn *)user;
    if (!wfn || !xyz || !rho) {
        return AIM_ERR_ARG;
    }
    int32_t ord = (deriv_order < 0) ? 0 : ((deriv_order > 2) ? 2 : deriv_order);
    double jet[10];
    memset(jet, 0, sizeof(jet));
    int32_t rc = aim_eval_density_jet(wfn, xyz, ord, jet, NULL, NULL, NULL);
    if (rc != AIM_OK && rc != AIM_ERR_PRECISION) {
        return rc;
    }
    *rho = jet[0];
    if (ord >= 1 && grad) {
        grad[0] = jet[1];
        grad[1] = jet[2];
        grad[2] = jet[3];
    }
    if (ord >= 2 && hess) {
        hess[0] = jet[4];
        hess[1] = jet[5];
        hess[2] = jet[6];
        hess[3] = jet[5];
        hess[4] = jet[7];
        hess[5] = jet[8];
        hess[6] = jet[6];
        hess[7] = jet[8];
        hess[8] = jet[9];
    }
    return AIM_OK;
}

static void aim_scene_expand_bounds(aim_scene *sc, const double p[3])
{
    for (int k = 0; k < 3; ++k) {
        if (!isfinite(p[k])) {
            continue;
        }
        if (p[k] < sc->bounds_min[k]) {
            sc->bounds_min[k] = p[k];
        }
        if (p[k] > sc->bounds_max[k]) {
            sc->bounds_max[k] = p[k];
        }
    }
}

static int aim_scene_append_line(aim_scene *sc, int32_t kind, int32_t atom_a, int32_t atom_b,
                                 double level_val, int32_t n_pts, const double *pts_xyz)
{
    if (!sc || n_pts < 2 || !pts_xyz || sc->n_lines == INT32_MAX ||
        (size_t)(sc->n_lines + 1) > SIZE_MAX / sizeof(aim_scene_polyline) ||
        n_pts > INT32_MAX / 3 - sc->total_line_pts ||
        (size_t)(sc->total_line_pts + n_pts) > SIZE_MAX / (3u * sizeof(double))) {
        return 0;
    }
    aim_scene_polyline *nl =
        (aim_scene_polyline *)realloc(sc->lines, (size_t)(sc->n_lines + 1) * sizeof(aim_scene_polyline));
    if (!nl) {
        return 0;
    }
    sc->lines = nl;

    size_t old_floats = (size_t)sc->total_line_pts * 3u;
    size_t add_floats = (size_t)n_pts * 3u;
    double *np = (double *)realloc(sc->line_pts_xyz, (old_floats + add_floats) * sizeof(double));
    if (!np) {
        return 0;
    }
    sc->line_pts_xyz = np;
    memcpy(sc->line_pts_xyz + old_floats, pts_xyz, add_floats * sizeof(double));

    aim_scene_polyline *pl = &sc->lines[sc->n_lines];
    pl->kind = kind;
    pl->atom_a = atom_a;
    pl->atom_b = atom_b;
    pl->n_pts = n_pts;
    pl->pt_offset = sc->total_line_pts;
    pl->level_val = level_val;
    sc->n_lines += 1;
    sc->total_line_pts += n_pts;
    for (int32_t i = 0; i < n_pts; ++i) {
        aim_scene_expand_bounds(sc, pts_xyz + 3 * i);
    }
    return 1;
}

static const char *aim_cp_signature_label(int32_t sig)
{
    switch (sig) {
    case -3:
        return "(3,-3) attractor";
    case -1:
        return "(3,-1) BCP";
    case 1:
        return "(3,+1) RCP";
    case 3:
        return "(3,+3) CCP";
    default:
        return "CP";
    }
}

void aim_scene_free(aim_scene *sc)
{
    if (!sc) {
        return;
    }
    free(sc->atom_Z);
    free(sc->atom_xyz);
    free(sc->cps);
    free(sc->lines);
    free(sc->line_pts_xyz);
    if (sc->meshes) {
        for (int32_t i = 0; i < sc->n_meshes; ++i) {
            free(sc->meshes[i].verts_xyz);
            free(sc->meshes[i].tris_idx);
        }
        free(sc->meshes);
    }
    memset(sc, 0, sizeof(*sc));
}

static double aim_scene_dot(const double x[3], const double y[3])
{
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}

/* Camera axes only: horizontal H–H baseline and oxygen above it. */
AIM_INTERNAL int aim_scene_water_axes(const aim_scene *sc, double right[3], double up[3], double origin[3])
{
    if (sc->n_atoms != 3) {
        return 0;
    }
    const double *oxygen = NULL, *h[2];
    int n_h = 0;
    for (int a = 0; a < 3; ++a) {
        if (sc->atom_Z[a] == 1 && n_h < 2) {
            h[n_h++] = sc->atom_xyz + 3 * a;
        } else if (sc->atom_Z[a] == 8) {
            oxygen = sc->atom_xyz + 3 * a;
        }
    }
    if (!oxygen || n_h != 2) {
        return 0;
    }
    double u[3], v[3];
    for (int j = 0; j < 3; ++j) {
        u[j] = h[1][j] - h[0][j];
        v[j] = oxygen[j] - (0.5 * h[0][j] + 0.5 * h[1][j]);
    }
    double width = hypot(hypot(u[0], u[1]), u[2]);
    if (!(width > 0) || !isfinite(width)) {
        return 0;
    }
    for (int j = 0; j < 3; ++j) {
        u[j] /= width;
    }
    double axial = aim_scene_dot(v, u);
    for (int j = 0; j < 3; ++j) {
        v[j] -= axial * u[j];
    }
    double height = hypot(hypot(v[0], v[1]), v[2]);
    if (!(height > 64 * DBL_EPSILON * width) || !isfinite(height)) {
        return 0;
    }
    for (int j = 0; j < 3; ++j) {
        right[j] = u[j];
        up[j] = v[j] / height;
    }
    if (origin) {
        memcpy(origin, oxygen, 3 * sizeof(double));
    }
    return 1;
}

static void aim_scene_pick_plane(const aim_scene *sc, double origin[3], double u[3], double v[3])
{
    memset(origin, 0, 3 * sizeof(*origin));
    u[0] = 1;
    u[1] = 0;
    u[2] = 0;
    v[0] = 0;
    v[1] = 1;
    v[2] = 0;
    if (!sc || sc->n_atoms < 1) {
        return;
    }
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        for (int j = 0; j < 3; ++j) {
            origin[j] += sc->atom_xyz[3 * a + j] / sc->n_atoms;
        }
    }
    double longest = 0;
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        double r[3];
        for (int j = 0; j < 3; ++j) {
            r[j] = sc->atom_xyz[3 * a + j] - origin[j];
        }
        double norm = hypot(hypot(r[0], r[1]), r[2]);
        if (norm > longest) {
            longest = norm;
            for (int j = 0; j < 3; ++j) {
                u[j] = r[j] / norm;
            }
        }
    }
    if (longest == 0) {
        return;
    }
    /* A second, perpendicular atomic displacement identifies the actual
     * molecular plane even when the molecule is tilted to all three axes. */
    double widest = 0;
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        double r[3];
        for (int j = 0; j < 3; ++j) {
            r[j] = sc->atom_xyz[3 * a + j] - origin[j];
        }
        double axial = aim_scene_dot(r, u);
        for (int j = 0; j < 3; ++j) {
            r[j] -= axial * u[j];
        }
        double norm = hypot(hypot(r[0], r[1]), r[2]);
        if (norm > widest) {
            widest = norm;
            for (int j = 0; j < 3; ++j) {
                v[j] = r[j] / norm;
            }
        }
    }
    if (widest < 64 * DBL_EPSILON * longest) {
        int k = fabs(u[0]) < 0.80 ? 0 : 1;
        double norm = sqrt(1 - u[k] * u[k]);
        for (int j = 0; j < 3; ++j) {
            v[j] = ((j == k) - u[j] * u[k]) / norm;
        }
    }
}

static const double aim_scene_contour_levels[] = {1e-3, 3e-3, 1e-2, 2e-2, 4e-2, 8e-2, 1.5e-1, 3e-1, 6e-1, 1.2, 2.5};

static double aim_scene_contour_span(const aim_scene *sc, const double org[3],
                                     const double u_ax[3], const double v_ax[3])
{
    /* Cover each nucleus in the projected molecular plane, including
     * translated or long molecules whose extent exceeds the contour scale. */
    double span = 3.0;
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        double r[3];
        for (int j = 0; j < 3; ++j) {
            r[j] = sc->atom_xyz[3 * a + j] - org[j];
        }
        span = fmax(span, 2.5 + fmax(fabs(aim_scene_dot(r, u_ax)), fabs(aim_scene_dot(r, v_ax))));
    }
    return span;
}

enum { AIM_SCENE_CONTOUR_GRID = 193 };

typedef struct aim_scene_contour_node {
    double xyz[3];
    int32_t incident[2];
    int32_t degree;
} aim_scene_contour_node;

typedef struct aim_scene_contour_segment {
    int32_t node_a;
    int32_t node_b;
    uint8_t visited;
} aim_scene_contour_segment;

/* Each lattice edge owns one crossing. Adjacent cells then refer to the same
 * point and segment stitching cannot leave cracks from recomputed rounding. */
static int32_t aim_scene_contour_edge_node(int32_t *edge_nodes, size_t edge_idx, double f0, double f1,
                                           double u0, double v0, double u1, double v1,
                                           const double org[3], const double u_ax[3], const double v_ax[3],
                                           aim_scene_contour_node *nodes, int32_t *n_nodes, int32_t max_nodes,
                                           int32_t *node_out)
{
    *node_out = -1;
    if ((f0 < 0.0) == (f1 < 0.0)) return AIM_OK;
    if (edge_nodes[edge_idx] >= 0) {
        *node_out = edge_nodes[edge_idx];
        return AIM_OK;
    }
    if (*n_nodes >= max_nodes) return AIM_ERR_RANGE;

    /* Opposite signs make this the exact linear edge crossing. Scaling avoids
     * overflow in |f0| + |f1| without moving the crossing geometrically. */
    const double scale = fmax(fabs(f0), fabs(f1));
    const double a = fabs(f0) / scale;
    const double b = fabs(f1) / scale;
    const double t = a / (a + b);
    const double u = u0 + t * (u1 - u0);
    const double v = v0 + t * (v1 - v0);
    const int32_t id = (*n_nodes)++;
    for (int k = 0; k < 3; ++k) {
        nodes[id].xyz[k] = org[k] + u * u_ax[k] + v * v_ax[k];
    }
    nodes[id].degree = 0;
    edge_nodes[edge_idx] = id;
    *node_out = id;
    return AIM_OK;
}

static int32_t aim_scene_contour_add_segment(aim_scene_contour_node *nodes, aim_scene_contour_segment *segments,
                                             int32_t *n_segments, int32_t max_segments, int32_t a, int32_t b)
{
    if (a < 0 || b < 0 || a == b || *n_segments >= max_segments ||
        nodes[a].degree >= 2 || nodes[b].degree >= 2) {
        return AIM_ERR_RANGE;
    }
    const int32_t id = (*n_segments)++;
    segments[id].node_a = a;
    segments[id].node_b = b;
    segments[id].visited = 0;
    nodes[a].incident[nodes[a].degree++] = id;
    nodes[b].incident[nodes[b].degree++] = id;
    return AIM_OK;
}

static int32_t aim_scene_contour_emit_path(aim_scene *sc, double level,
                                           aim_scene_contour_node *nodes, aim_scene_contour_segment *segments,
                                           int32_t start_node, int32_t first_segment, double *path_xyz,
                                           int32_t max_path_pts)
{
    int32_t n_pts = 1;
    int32_t node = start_node;
    int32_t segment = first_segment;
    memcpy(path_xyz, nodes[node].xyz, 3u * sizeof(double));
    while (segment >= 0 && !segments[segment].visited) {
        if (n_pts >= max_path_pts) return AIM_ERR_RANGE;
        segments[segment].visited = 1;
        node = (segments[segment].node_a == node) ? segments[segment].node_b : segments[segment].node_a;
        memcpy(path_xyz + 3u * (size_t)n_pts, nodes[node].xyz, 3u * sizeof(double));
        ++n_pts;
        segment = -1;
        for (int32_t j = 0; j < nodes[node].degree; ++j) {
            const int32_t candidate = nodes[node].incident[j];
            if (!segments[candidate].visited) {
                segment = candidate;
                break;
            }
        }
    }
    if (n_pts < 2) return AIM_OK;
    return aim_scene_append_line(sc, AIM_SCENE_LINE_CONTOUR, -1, -1, level, n_pts, path_xyz)
        ? AIM_OK : AIM_ERR_NOMEM;
}

static int32_t aim_scene_trace_plane_contours(aim_scene *sc, const double *grid,
                                              const double org[3], const double u_ax[3], const double v_ax[3],
                                              double span, const double *levels, size_t n_levels)
{
    enum { NG = AIM_SCENE_CONTOUR_GRID };
    const size_t edge_count = (size_t)NG * (size_t)(NG - 1);
    const size_t max_nodes_sz = 2u * edge_count;
    const size_t max_segments_sz = 2u * (size_t)(NG - 1) * (size_t)(NG - 1);
    if (max_nodes_sz > (size_t)INT32_MAX || max_segments_sz > (size_t)INT32_MAX) return AIM_ERR_RANGE;
    const int32_t max_nodes = (int32_t)max_nodes_sz;
    const int32_t max_segments = (int32_t)max_segments_sz;
    const double range = 2.0 * span;
    double axis[NG];
    for (int i = 0; i < NG; ++i) axis[i] = -span + (range * (double)i) / (double)(NG - 1);

    for (size_t il = 0; il < n_levels; ++il) {
        const double lv = levels[il];
        int32_t *horizontal = (int32_t *)malloc(edge_count * sizeof(int32_t));
        int32_t *vertical = (int32_t *)malloc(edge_count * sizeof(int32_t));
        aim_scene_contour_node *nodes = (aim_scene_contour_node *)calloc(max_nodes_sz, sizeof(*nodes));
        aim_scene_contour_segment *segments = (aim_scene_contour_segment *)malloc(max_segments_sz * sizeof(*segments));
        double *path_xyz = (double *)malloc((max_segments_sz + 1u) * 3u * sizeof(double));
        if (!horizontal || !vertical || !nodes || !segments || !path_xyz) {
            free(horizontal); free(vertical); free(nodes); free(segments); free(path_xyz);
            return AIM_ERR_NOMEM;
        }
        for (size_t e = 0; e < edge_count; ++e) horizontal[e] = vertical[e] = -1;
        int32_t n_nodes = 0, n_segments = 0, rc = AIM_OK;
        for (int iy = 0; iy < NG - 1 && rc == AIM_OK; ++iy) {
            const double y0 = axis[iy], y1 = axis[iy + 1];
            for (int ix = 0; ix < NG - 1 && rc == AIM_OK; ++ix) {
                const double x0 = axis[ix], x1 = axis[ix + 1];
                const double f00 = grid[(size_t)iy * NG + ix] - lv;
                const double f10 = grid[(size_t)iy * NG + ix + 1] - lv;
                const double f11 = grid[(size_t)(iy + 1) * NG + ix + 1] - lv;
                const double f01 = grid[(size_t)(iy + 1) * NG + ix] - lv;
                int32_t crossing[4] = {-1, -1, -1, -1};
                rc = aim_scene_contour_edge_node(horizontal, (size_t)iy * (NG - 1) + ix,
                    f00, f10, x0, y0, x1, y0, org, u_ax, v_ax, nodes, &n_nodes, max_nodes, &crossing[0]);
                if (rc == AIM_OK) rc = aim_scene_contour_edge_node(vertical, (size_t)iy * NG + ix + 1u,
                    f10, f11, x1, y0, x1, y1, org, u_ax, v_ax, nodes, &n_nodes, max_nodes, &crossing[1]);
                if (rc == AIM_OK) rc = aim_scene_contour_edge_node(horizontal, (size_t)(iy + 1) * (NG - 1) + ix,
                    f01, f11, x0, y1, x1, y1, org, u_ax, v_ax, nodes, &n_nodes, max_nodes, &crossing[2]);
                if (rc == AIM_OK) rc = aim_scene_contour_edge_node(vertical, (size_t)iy * NG + ix,
                    f00, f01, x0, y0, x0, y1, org, u_ax, v_ax, nodes, &n_nodes, max_nodes, &crossing[3]);
                if (rc != AIM_OK) break;

                int ncross = 0;
                for (int e = 0; e < 4; ++e) if (crossing[e] >= 0) ++ncross;
                if (ncross == 2) {
                    int32_t a = -1, b = -1;
                    for (int e = 0; e < 4; ++e) if (crossing[e] >= 0) { if (a < 0) a = crossing[e]; else b = crossing[e]; }
                    rc = aim_scene_contour_add_segment(nodes, segments, &n_segments, max_segments, a, b);
                } else if (ncross == 4) {
                    /* The normalized bilinear determinant is the asymptotic
                     * decider. Its strict tie rule matches the zero-saddle case. */
                    const double scale = fmax(fmax(fabs(f00), fabs(f10)), fmax(fabs(f11), fabs(f01)));
                    const long double q = ((long double)f00 / scale) * ((long double)f11 / scale) -
                                          ((long double)f10 / scale) * ((long double)f01 / scale);
                    if (q < 0.0L) {
                        rc = aim_scene_contour_add_segment(nodes, segments, &n_segments, max_segments,
                                                           crossing[0], crossing[3]);
                        if (rc == AIM_OK) rc = aim_scene_contour_add_segment(nodes, segments, &n_segments,
                                                                             max_segments, crossing[1], crossing[2]);
                    } else {
                        rc = aim_scene_contour_add_segment(nodes, segments, &n_segments, max_segments,
                                                           crossing[0], crossing[1]);
                        if (rc == AIM_OK) rc = aim_scene_contour_add_segment(nodes, segments, &n_segments,
                                                                             max_segments, crossing[2], crossing[3]);
                    }
                } else if (ncross != 0) {
                    rc = AIM_ERR_RANGE;
                }
            }
        }
        if (rc == AIM_OK) {
            for (int32_t n = 0; n < n_nodes && rc == AIM_OK; ++n) {
                if (nodes[n].degree == 1) {
                    rc = aim_scene_contour_emit_path(sc, lv, nodes, segments, n,
                                                     nodes[n].incident[0], path_xyz, max_segments + 1);
                }
            }
        }
        for (int32_t s = 0; s < n_segments && rc == AIM_OK; ++s) {
            if (!segments[s].visited) {
                rc = aim_scene_contour_emit_path(sc, lv, nodes, segments, segments[s].node_a,
                                                 s, path_xyz, max_segments + 1);
            }
        }
        free(horizontal); free(vertical); free(nodes); free(segments); free(path_xyz);
        if (rc != AIM_OK) return rc;
    }
    return AIM_OK;
}

static int32_t aim_scene_add_plane_contours(aim_ctx *ctx, aim_scene *sc, aim_scene *negative_laplacian,
                                            const aim_wfn *wfn, const double org[3],
                                            const double u_ax[3], const double v_ax[3], double span,
                                            const double *levels, size_t n_levels)
{
    if (!isfinite(span) || span > DBL_MAX / 100.0) return AIM_ERR_RANGE;

    enum { NG = AIM_SCENE_CONTOUR_GRID };
    static const double laplacian_levels[] = {-10, -3, -1, -.3, -.1, -.03, -.01,
                                              0, .01, .03, .1, .3, 1, 3, 10};
    const size_t n_grid = (size_t)NG * (size_t)NG;
    double *points = (double *)malloc(3u * n_grid * sizeof(double));
    double *grid = (double *)malloc(n_grid * sizeof(double));
    double *laplacian_grid = negative_laplacian ? (double *)malloc(n_grid * sizeof(double)) : NULL;
    if (!points || !grid || (negative_laplacian && !laplacian_grid)) {
        free(points); free(grid); free(laplacian_grid);
        return AIM_ERR_NOMEM;
    }
    for (int iy = 0; iy < NG; ++iy) {
        const double vv = -span + (2.0 * span * (double)iy) / (double)(NG - 1);
        for (int ix = 0; ix < NG; ++ix) {
            const double uu = -span + (2.0 * span * (double)ix) / (double)(NG - 1);
            double *r = points + 3u * ((size_t)iy * NG + ix);
            for (int k = 0; k < 3; ++k) r[k] = org[k] + uu * u_ax[k] + vv * v_ax[k];
        }
    }
    int32_t rc = aim_eval_density_batch(ctx, wfn, (aim_int)n_grid, points, negative_laplacian ? 2 : 0, 0,
                                       grid, NULL, NULL, laplacian_grid, NULL, NULL);
    if (rc == AIM_OK) {
        for (size_t i = 0; i < n_grid; ++i) {
            if (!isfinite(grid[i])) { rc = AIM_ERR_RANGE; break; }
        }
    }
    if (rc == AIM_OK) rc = aim_scene_trace_plane_contours(sc, grid, org, u_ax, v_ax, span, levels, n_levels);
    if (rc == AIM_OK && negative_laplacian) {
        for (size_t i = 0; i < n_grid; ++i) {
            if (!isfinite(laplacian_grid[i])) { rc = AIM_ERR_RANGE; break; }
            laplacian_grid[i] = -laplacian_grid[i];
        }
        if (rc == AIM_OK) {
            rc = aim_scene_trace_plane_contours(negative_laplacian, laplacian_grid, org, u_ax, v_ax, span,
                laplacian_levels, sizeof(laplacian_levels) / sizeof(laplacian_levels[0]));
        }
    }
    free(points); free(grid); free(laplacian_grid);
    return rc;
}

static int32_t aim_scene_add_contours(aim_ctx *ctx, aim_scene *sc, const aim_wfn *wfn)
{
    double org[3], u_ax[3], v_ax[3];
    aim_scene_pick_plane(sc, org, u_ax, v_ax);
    return aim_scene_add_plane_contours(ctx, sc, NULL, wfn, org, u_ax, v_ax,
        aim_scene_contour_span(sc, org, u_ax, v_ax), aim_scene_contour_levels,
        sizeof(aim_scene_contour_levels) / sizeof(aim_scene_contour_levels[0]));
}

enum {
    AIM_SCENE_FLOW_AZIMUTH = 12,
    AIM_SCENE_FLOW_N_DIRECTIONS = 3 * AIM_SCENE_FLOW_AZIMUTH + 2,
    AIM_SCENE_FLOW_MAX_POINTS = 256,
    AIM_SCENE_FLOW_MAX_BACKTRACK = 12
};

typedef struct aim_scene_flow_source {
    int32_t atom; /* -1 for a non-nuclear attractor */
    double center[3];
    double radius;
    int32_t rep;
    int32_t rep_op;
    int32_t orbit_complete;
} aim_scene_flow_source;

typedef struct aim_scene_flow_seed {
    int32_t source;
    int32_t atom;
    double xyz[3];
    int32_t rep;
    int32_t rep_op;
} aim_scene_flow_seed;

static double aim_scene_dist3(const double a[3], const double b[3])
{
    return hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]);
}

static int32_t aim_scene_flow_eval(const aim_wfn *wfn, const double xyz[3], double jet[10])
{
    memset(jet, 0, 10u * sizeof(*jet));
    int32_t rc = aim_eval_density_jet(wfn, xyz, 1, jet, NULL, NULL, NULL);
    if (rc != AIM_OK && rc != AIM_ERR_PRECISION) return rc;
    if (!isfinite(jet[0]) || !isfinite(jet[1]) || !isfinite(jet[2]) || !isfinite(jet[3])) return AIM_ERR_RANGE;
    return AIM_OK;
}

/* A normalized-gradient Euler step is accepted only after the analytic density jet proves an actual decrease.
 * At most AIM_SCENE_FLOW_MAX_BACKTRACK additional jet evaluations are made per output segment. */
static void aim_scene_project_point(const aim_sym_group *grp, const int32_t *ops, int32_t n_ops,
                                    const double xyz[3], double out[3])
{
    if (!grp || !ops || n_ops <= 1) {
        memcpy(out, xyz, 3u * sizeof(double));
        return;
    }
    out[0] = out[1] = out[2] = 0.0;
    for (int32_t i = 0; i < n_ops; ++i) {
        double image[3];
        aim_sym_apply_point(&grp->ops[ops[i]], grp->com, xyz, image);
        for (int k = 0; k < 3; ++k) out[k] += image[k] / (double)n_ops;
    }
}

static void aim_scene_project_vec(const aim_sym_group *grp, const int32_t *ops, int32_t n_ops,
                                  const double vec[3], double out[3])
{
    if (!grp || !ops || n_ops <= 1) {
        memcpy(out, vec, 3u * sizeof(double));
        return;
    }
    out[0] = out[1] = out[2] = 0.0;
    for (int32_t i = 0; i < n_ops; ++i) {
        double image[3];
        aim_sym_apply_vec(&grp->ops[ops[i]], vec, image);
        for (int k = 0; k < 3; ++k) out[k] += image[k] / (double)n_ops;
    }
}

static int32_t aim_scene_trace_gradflow(const aim_wfn *wfn, const double start[3],
                                        const aim_sym_group *grp, const int32_t *stabilizer, int32_t n_stabilizer,
                                        double *pts_xyz, int32_t *n_pts_out)
{
    if (!wfn || !start || !pts_xyz || !n_pts_out) return AIM_ERR_ARG;
    *n_pts_out = 0;
    double p[3], jet[10];
    aim_scene_project_point(grp, stabilizer, n_stabilizer, start, p);
    int32_t rc = aim_scene_flow_eval(wfn, p, jet);
    if (rc != AIM_OK) return rc;
    if (jet[0] <= 1e-4) return AIM_OK;
    memcpy(pts_xyz, p, 3u * sizeof(double));
    int32_t n_pts = 1;
    double step = 0.025;
    for (int32_t iter = 1; iter < AIM_SCENE_FLOW_MAX_POINTS; ++iter) {
        const double rho = jet[0];
        const double grad_raw[3] = {jet[1], jet[2], jet[3]};
        double grad[3];
        aim_scene_project_vec(grp, stabilizer, n_stabilizer, grad_raw, grad);
        const double gn = hypot(hypot(grad[0], grad[1]), grad[2]);
        if (rho <= 1e-4 || !(gn > 1e-9) || !isfinite(gn)) break;
        double h = step;
        int accepted = 0;
        double next[3], next_jet[10];
        for (int32_t bt = 0; bt < AIM_SCENE_FLOW_MAX_BACKTRACK; ++bt) {
            double trial[3];
            for (int k = 0; k < 3; ++k) trial[k] = p[k] - h * grad[k] / gn;
            aim_scene_project_point(grp, stabilizer, n_stabilizer, trial, next);
            rc = aim_scene_flow_eval(wfn, next, next_jet);
            if (rc != AIM_OK) return rc;
            if (next_jet[0] < rho && rho - next_jet[0] > 8.0 * DBL_EPSILON * fmax(1.0, fabs(rho))) {
                accepted = 1;
                break;
            }
            h *= 0.5;
            if (h < 1e-6) break;
        }
        if (!accepted) break;
        memcpy(p, next, sizeof(p));
        memcpy(jet, next_jet, sizeof(jet));
        memcpy(pts_xyz + 3 * n_pts, p, 3u * sizeof(double));
        ++n_pts;
        step = fmin(0.06, h * 1.35);
    }
    *n_pts_out = n_pts;
    return AIM_OK;
}

static int32_t aim_scene_flow_source_image(const aim_sym_group *grp, int have_sym,
                                            const aim_scene_flow_source *sources, int32_t n_sources,
                                            int32_t source_id, int32_t op_id, double match,
                                            int32_t *image_id_out)
{
    const aim_scene_flow_source *src = &sources[source_id];
    if (!have_sym || op_id < 0 || op_id >= grp->n_ops) {
        *image_id_out = source_id;
        return AIM_OK;
    }
    const aim_sym_op *op = &grp->ops[op_id];
    int32_t target_atom = -1;
    if (src->atom >= 0) {
        if (!op->atom_perm || src->atom >= grp->n_atoms) return AIM_ERR_PRECISION;
        target_atom = op->atom_perm[src->atom];
    }
    double image[3];
    aim_sym_apply_point(op, grp->com, src->center, image);
    int32_t best = -1;
    double best_d = match;
    for (int32_t i = 0; i < n_sources; ++i) {
        if (sources[i].atom != target_atom) continue;
        const double d = aim_scene_dist3(image, sources[i].center);
        if (d <= best_d) {
            best_d = d;
            best = i;
        }
    }
    if (best < 0) return AIM_ERR_PRECISION;
    *image_id_out = best;
    return AIM_OK;
}

static int aim_scene_flow_seed_exists(const aim_scene_flow_seed *seeds, int32_t n_seeds,
                                      int32_t source, const double xyz[3], double match)
{
    const double match2 = match * match;
    for (int32_t i = 0; i < n_seeds; ++i) {
        if (seeds[i].source != source) continue;
        const double dx = seeds[i].xyz[0] - xyz[0];
        const double dy = seeds[i].xyz[1] - xyz[1];
        const double dz = seeds[i].xyz[2] - xyz[2];
        if (dx * dx + dy * dy + dz * dz <= match2) return 1;
    }
    return 0;
}

static int32_t aim_scene_add_gradflow(aim_scene *sc, const aim_wfn *wfn,
                                      const aim_cp *cps, int32_t n_cps,
                                      const aim_sym_group *state_grp, int have_state_sym,
                                      const aim_sym_group *seed_grp, int have_seed_sym)
{
    if (!sc || !wfn || sc->n_atoms <= 0) return AIM_ERR_ARG;
    const int32_t nat = sc->n_atoms;
    if (n_cps < 0 || n_cps > INT32_MAX - nat || (n_cps > 0 && !cps)) return AIM_ERR_RANGE;
    const size_t source_cap = (size_t)nat + (size_t)n_cps;
    if (source_cap > SIZE_MAX / sizeof(aim_scene_flow_source)) return AIM_ERR_RANGE;
    int32_t *atom_cp = (int32_t *)malloc((size_t)nat * sizeof(*atom_cp));
    int32_t *cp_owner = (int32_t *)malloc((size_t)(n_cps > 0 ? n_cps : 1) * sizeof(*cp_owner));
    double *atom_cp_dist = (double *)malloc((size_t)nat * sizeof(*atom_cp_dist));
    aim_scene_flow_source *sources = (aim_scene_flow_source *)calloc(source_cap, sizeof(*sources));
    if (!atom_cp || !cp_owner || !atom_cp_dist || !sources) {
        free(atom_cp); free(cp_owner); free(atom_cp_dist); free(sources);
        return AIM_ERR_NOMEM;
    }
    for (int32_t a = 0; a < nat; ++a) {
        atom_cp[a] = -1;
        atom_cp_dist[a] = INFINITY;
    }
    for (int32_t i = 0; i < n_cps; ++i) cp_owner[i] = -1;
    /* Associate only the nearest local attractor with a nucleus. A floating maximum remains a separate -1 source. */
    for (int32_t i = 0; i < n_cps; ++i) {
        if (cps[i].type != AIM_CP_ATTRACTOR) continue;
        int32_t near_atom = -1;
        double near_d = INFINITY, nearest_nucleus = INFINITY;
        for (int32_t a = 0; a < nat; ++a) {
            const double d = aim_scene_dist3(cps[i].xyz, sc->atom_xyz + 3 * a);
            if (d < near_d) { near_d = d; near_atom = a; }
        }
        if (near_atom < 0) continue;
        for (int32_t a = 0; a < nat; ++a) {
            if (a == near_atom) continue;
            const double d = aim_scene_dist3(sc->atom_xyz + 3 * near_atom, sc->atom_xyz + 3 * a);
            if (d < nearest_nucleus) nearest_nucleus = d;
        }
        const double local_limit = fmin(0.25, 0.20 * nearest_nucleus);
        if (near_d <= local_limit && near_d < atom_cp_dist[near_atom]) {
            atom_cp[near_atom] = i;
            atom_cp_dist[near_atom] = near_d;
        }
    }
    for (int32_t a = 0; a < nat; ++a) {
        if (atom_cp[a] >= 0) cp_owner[atom_cp[a]] = a;
    }
    int32_t n_sources = 0;
    for (int32_t i = 0; i < n_cps; ++i) {
        if (cps[i].type != AIM_CP_ATTRACTOR) continue;
        aim_scene_flow_source *src = &sources[n_sources++];
        src->atom = cp_owner[i];
        memcpy(src->center, cps[i].xyz, sizeof(src->center));
    }
    for (int32_t a = 0; a < nat; ++a) {
        if (atom_cp[a] >= 0) continue;
        aim_scene_flow_source *src = &sources[n_sources++];
        src->atom = a;
        memcpy(src->center, sc->atom_xyz + 3 * a, sizeof(src->center));
    }
    if (n_sources == 0) {
        free(atom_cp); free(cp_owner); free(atom_cp_dist); free(sources);
        return AIM_OK;
    }
    for (int32_t i = 0; i < n_sources; ++i) {
        double dmin = INFINITY;
        for (int32_t j = 0; j < n_sources; ++j) {
            if (j == i) continue;
            const double d = aim_scene_dist3(sources[i].center, sources[j].center);
            if (d > 0.0 && d < dmin) dmin = d;
        }
        for (int32_t a = 0; a < nat; ++a) {
            if (sources[i].atom == a) continue;
            const double d = aim_scene_dist3(sources[i].center, sc->atom_xyz + 3 * a);
            if (d > 0.0 && d < dmin) dmin = d;
        }
        sources[i].radius = isfinite(dmin) ? fmin(0.20, 0.20 * dmin) : 0.20;
        if (!(sources[i].radius > 64.0 * DBL_EPSILON)) sources[i].radius = 64.0 * DBL_EPSILON;
        sources[i].rep = -1;
        sources[i].rep_op = 0;
        sources[i].orbit_complete = 0;
    }

    const int32_t n_seed_ops = have_seed_sym ? seed_grp->n_ops : 1;
    const double source_match = have_seed_sym && seed_grp->site_tol > 0.0 ? seed_grp->site_tol : 1e-5;
    /* Geometry-only closure fixes the same seed set in automatic and C1 runs. It never copies a path. */
    for (int32_t i = 0; i < n_sources; ++i) {
        if (sources[i].rep >= 0) continue;
        int32_t images[AIM_SYM_MAX_OPS];
        int complete = n_seed_ops <= AIM_SYM_MAX_OPS;
        for (int32_t g = 0; g < n_seed_ops && complete; ++g) {
            if (aim_scene_flow_source_image(seed_grp, have_seed_sym, sources, n_sources, i, g,
                                            source_match, &images[g]) != AIM_OK) complete = 0;
        }
        sources[i].rep = i;
        sources[i].rep_op = 0;
        sources[i].orbit_complete = complete;
        if (!complete) continue;
        for (int32_t g = 0; g < n_seed_ops; ++g) {
            const int32_t image = images[g];
            if (sources[image].rep < 0) {
                sources[image].rep = i;
                sources[image].rep_op = g;
                sources[image].orbit_complete = 1;
            }
        }
    }

    double org[3], u[3], v[3], normal[3];
    aim_scene_pick_plane(sc, org, u, v);
    normal[0] = u[1] * v[2] - u[2] * v[1];
    normal[1] = u[2] * v[0] - u[0] * v[2];
    normal[2] = u[0] * v[1] - u[1] * v[0];
    const double nrm = hypot(hypot(normal[0], normal[1]), normal[2]);
    if (!(nrm > 0.0) || !isfinite(nrm)) {
        free(atom_cp); free(cp_owner); free(atom_cp_dist); free(sources);
        return AIM_ERR_RANGE;
    }
    for (int k = 0; k < 3; ++k) normal[k] /= nrm;
    const double pi = 3.14159265358979323846;
    const double elevations[3] = {-0.78539816339744830962, 0.0, 0.78539816339744830962};
    size_t source_reps = 0;
    for (int32_t i = 0; i < n_sources; ++i) if (sources[i].rep == i) ++source_reps;
    const size_t max_ops = (size_t)n_seed_ops;
    if (source_reps > SIZE_MAX / AIM_SCENE_FLOW_N_DIRECTIONS ||
        source_reps * AIM_SCENE_FLOW_N_DIRECTIONS > SIZE_MAX / max_ops) {
        free(atom_cp); free(cp_owner); free(atom_cp_dist); free(sources);
        return AIM_ERR_RANGE;
    }
    const size_t max_seeds = source_reps * AIM_SCENE_FLOW_N_DIRECTIONS * max_ops;
    if (max_seeds > (size_t)INT32_MAX || max_seeds > SIZE_MAX / sizeof(aim_scene_flow_seed)) {
        free(atom_cp); free(cp_owner); free(atom_cp_dist); free(sources);
        return AIM_ERR_RANGE;
    }
    aim_scene_flow_seed *seeds = (aim_scene_flow_seed *)calloc(max_seeds ? max_seeds : 1, sizeof(*seeds));
    if (!seeds) {
        free(atom_cp); free(cp_owner); free(atom_cp_dist); free(sources);
        return AIM_ERR_NOMEM;
    }
    int32_t n_seeds = 0;
    const double seed_match = 1e-7;
    for (int32_t si = 0; si < n_sources; ++si) {
        if (sources[si].rep != si) continue;
        const int32_t ng = sources[si].orbit_complete ? n_seed_ops : 1;
        for (int32_t ie = 0; ie < 3; ++ie) {
            const double elev = elevations[ie];
            const double ce = cos(elev), se = sin(elev);
            for (int ir = 0; ir < AIM_SCENE_FLOW_AZIMUTH; ++ir) {
                const double az = 2.0 * pi * (double)ir / (double)AIM_SCENE_FLOW_AZIMUTH;
                const double ca = cos(az), sa = sin(az);
                double direction[3];
                for (int k = 0; k < 3; ++k) direction[k] = ce * (ca * u[k] + sa * v[k]) + se * normal[k];
                double start[3];
                for (int k = 0; k < 3; ++k) start[k] = sources[si].center[k] + sources[si].radius * direction[k];
                for (int32_t g = 0; g < ng; ++g) {
                    int32_t image_source = si;
                    double image_start[3];
                    if (g == 0 || !have_seed_sym) {
                        memcpy(image_start, start, sizeof(image_start));
                    } else {
                        if (aim_scene_flow_source_image(seed_grp, have_seed_sym, sources, n_sources, si, g,
                                                        source_match, &image_source) != AIM_OK) continue;
                        aim_sym_apply_point(&seed_grp->ops[g], seed_grp->com, start, image_start);
                    }
                    if (aim_scene_flow_seed_exists(seeds, n_seeds, image_source, image_start, seed_match)) continue;
                    aim_scene_flow_seed *seed = &seeds[n_seeds++];
                    seed->source = image_source;
                    seed->atom = sources[image_source].atom;
                    memcpy(seed->xyz, image_start, sizeof(seed->xyz));
                    seed->rep = -1;
                }
            }
        }
        for (int32_t pole = -1; pole <= 1; pole += 2) {
            double start[3];
            for (int k = 0; k < 3; ++k) start[k] = sources[si].center[k] + (double)pole * sources[si].radius * normal[k];
            const int32_t ng = sources[si].orbit_complete ? n_seed_ops : 1;
            for (int32_t g = 0; g < ng; ++g) {
                int32_t image_source = si;
                double image_start[3];
                if (g == 0 || !have_seed_sym) {
                    memcpy(image_start, start, sizeof(image_start));
                } else {
                    if (aim_scene_flow_source_image(seed_grp, have_seed_sym, sources, n_sources, si, g,
                                                    source_match, &image_source) != AIM_OK) continue;
                    aim_sym_apply_point(&seed_grp->ops[g], seed_grp->com, start, image_start);
                }
                if (aim_scene_flow_seed_exists(seeds, n_seeds, image_source, image_start, seed_match)) continue;
                aim_scene_flow_seed *seed = &seeds[n_seeds++];
                seed->source = image_source;
                seed->atom = sources[image_source].atom;
                memcpy(seed->xyz, image_start, sizeof(seed->xyz));
                seed->rep = -1;
            }
        }
    }
    /* Fold seed orbits by actual group operations. `rep_op` records the certified operation used to unfold a traced path. */
    for (int32_t i = 0; i < n_seeds; ++i) {
        if (seeds[i].rep >= 0) continue;
        seeds[i].rep = i;
        seeds[i].rep_op = 0;
        if (!have_state_sym) continue;
        const double state_match = state_grp->site_tol > 0.0 ? state_grp->site_tol : 1e-5;
        for (int32_t g = 0; g < state_grp->n_ops; ++g) {
            int32_t image_source = seeds[i].source;
            if (aim_scene_flow_source_image(state_grp, have_state_sym, sources, n_sources, seeds[i].source,
                                            g, state_match, &image_source) != AIM_OK) continue;
            double image_xyz[3];
            aim_sym_apply_point(&state_grp->ops[g], state_grp->com, seeds[i].xyz, image_xyz);
            for (int32_t j = 0; j < n_seeds; ++j) {
                if (seeds[j].source != image_source || aim_scene_dist3(seeds[j].xyz, image_xyz) > seed_match) continue;
                if (seeds[j].rep < 0) {
                    seeds[j].rep = i;
                    seeds[j].rep_op = g;
                }
                break;
            }
        }
    }
    double path[3 * AIM_SCENE_FLOW_MAX_POINTS], image_path[3 * AIM_SCENE_FLOW_MAX_POINTS];
    int32_t status = AIM_OK;
    for (int32_t i = 0; i < n_seeds; ++i) {
        if (seeds[i].rep != i) continue;
        int32_t stabilizer[AIM_SYM_MAX_OPS], n_stabilizer = 0;
        if (have_state_sym && state_grp->is_linear) {
            const double state_match = state_grp->site_tol > 0.0 ? state_grp->site_tol : 1e-5;
            const double scale = 1.0 + fmax(fabs(seeds[i].xyz[0]),
                                            fmax(fabs(seeds[i].xyz[1]), fabs(seeds[i].xyz[2])));
            /* A located attractor and its derived pole seed have finite positional error.
             * Allow a sub-nanobohr correction to the certified fixed subspace. */
            const double fixed_tol = fmax(128.0 * DBL_EPSILON * scale, 1e-9);
            for (int32_t g = 0; g < state_grp->n_ops && n_stabilizer < AIM_SYM_MAX_OPS; ++g) {
                int32_t image_source = seeds[i].source;
                if (aim_scene_flow_source_image(state_grp, have_state_sym, sources, n_sources,
                                                seeds[i].source, g, state_match, &image_source) != AIM_OK ||
                    image_source != seeds[i].source) continue;
                double image_xyz[3];
                aim_sym_apply_point(&state_grp->ops[g], state_grp->com, seeds[i].xyz, image_xyz);
                if (aim_scene_dist3(image_xyz, seeds[i].xyz) <= fixed_tol) {
                    stabilizer[n_stabilizer++] = g;
                }
            }
        }
        int32_t n_pts = 0;
        status = aim_scene_trace_gradflow(wfn, seeds[i].xyz, state_grp, stabilizer,
                                          n_stabilizer, path, &n_pts);
        if (status != AIM_OK) break;
        if (n_pts < 3) continue;
        for (int32_t j = i; j < n_seeds; ++j) {
            if (seeds[j].rep != i) continue;
            const int32_t op_id = seeds[j].rep_op;
            if (op_id == 0 || !have_state_sym) {
                if (!aim_scene_append_line(sc, AIM_SCENE_LINE_GRAD_FLOW, seeds[j].atom, -1, 0.0, n_pts, path)) {
                    status = AIM_ERR_NOMEM;
                    break;
                }
            } else {
                for (int32_t k = 0; k < n_pts; ++k) {
                    aim_sym_apply_point(&state_grp->ops[op_id], state_grp->com, path + 3 * k, image_path + 3 * k);
                }
                if (!aim_scene_append_line(sc, AIM_SCENE_LINE_GRAD_FLOW, seeds[j].atom, -1,
                                           0.0, n_pts, image_path)) {
                    status = AIM_ERR_NOMEM;
                    break;
                }
            }
        }
        if (status != AIM_OK) break;
    }
    free(seeds);
    free(atom_cp); free(cp_owner); free(atom_cp_dist); free(sources);
    return status;
}

static int32_t aim_scene_build_with_points(aim_ctx *ctx, const aim_wfn *wfn, const char *title_opt,
                                            uint32_t flags, const aim_cp *cps, int32_t n_cps, aim_scene *out)
{
    if (!wfn || !out || (flags & ~((uint32_t)AIM_SCENE_ALL))) {
        return AIM_ERR_ARG;
    }
    if (flags == AIM_SCENE_ALL && ctx && aim_ctx_param_is_set_key(ctx, "scene.layers")) {
        flags = (uint32_t)aim_ctx_param_i64_or(ctx, "scene.layers", flags);
    }
    memset(out, 0, sizeof(*out));
    const char *title = title_opt && *title_opt ? title_opt : "AIM Molecular Graph";
    if (!aim_scene_utf8(title)) {
        return AIM_ERR_ARG;
    }
    size_t len = strlen(title);
    if (len >= sizeof(out->title)) {
        len = sizeof(out->title) - 1;
        while (((unsigned char)title[len] & 0xc0u) == 0x80u) {
            --len;
        }
    }
    memcpy(out->title, title, len);
    out->bounds_min[0] = out->bounds_min[1] = out->bounds_min[2] = DBL_MAX;
    out->bounds_max[0] = out->bounds_max[1] = out->bounds_max[2] = -DBL_MAX;

    int32_t nat = aim_wfn_natoms(wfn);
    if (nat > (INT32_MAX - 1) / 16) {
        return AIM_ERR_RANGE;
    }
    out->n_atoms = nat;
    if (nat > 0) {
        out->atom_Z = (double *)calloc((size_t)nat, sizeof(double));
        out->atom_xyz = (double *)calloc((size_t)nat * 3u, sizeof(double));
        if (!out->atom_Z || !out->atom_xyz) {
            aim_scene_free(out);
            return AIM_ERR_NOMEM;
        }
        for (int32_t a = 0; a < nat; ++a) {
            out->atom_Z[a] = wfn->atomic_Z[a];
            memcpy(out->atom_xyz + 3 * a, wfn->atom_xyz + 3 * a, 3u * sizeof(double));
            aim_scene_expand_bounds(out, out->atom_xyz + 3 * a);
        }
    }

    const int32_t is_cartoon_wfn = (wfn->n_no == 1 && wfn->no_occ && wfn->no_occ[0] == 0.0 && wfn->n_edf > 0);
    if (is_cartoon_wfn && aim_ctx_has_df_options(ctx)) {
        aim_scene_free(out);
        return AIM_ERR_UNSUPPORTED;
    }
    const int32_t req_df_mode = aim_ctx_df_mode(ctx);
    const int32_t exp_df_mode = aim_ctx_df_mode_is_explicit(ctx);
    int32_t eff_df_mode = is_cartoon_wfn ? AIM_DF_MODE_ONLY
                        : ((!exp_df_mode && aim_ctx_has_df_options(ctx)) ? AIM_DF_MODE_POLISH : req_df_mode);
    aim_gaussian_df *gdf = NULL;
    const aim_wfn *eval_wfn = wfn;
    aim_cp *searched = NULL;
    int32_t status = AIM_OK;
    if (!is_cartoon_wfn && (eff_df_mode == AIM_DF_MODE_ONLY || eff_df_mode == AIM_DF_MODE_POLISH)) {
        if (title_opt && (strstr(title_opt, ".aimh5") || strstr(title_opt, ".h5")) &&
            !aim_ctx_has_df_options(ctx)) {
            aim_gaussian_df *cached = aim_h5_load_gaussian_df(title_opt, NULL);
            if (cached) {
                const aim_wfn *cw = aim_gaussian_df_cartoon_wfn(cached);
                if (cw && aim_wfn_natoms(cw) == nat) {
                    gdf = cached;
                } else {
                    aim_gaussian_df_destroy(cached);
                }
            }
        }
        if (!gdf) {
            gdf = aim_gaussian_df_build_wfn(ctx, wfn, NULL, NULL, NULL, &status);
        }
        if (!gdf) {
            if (eff_df_mode == AIM_DF_MODE_ONLY) {
                aim_scene_free(out);
                return (status != AIM_OK) ? status : AIM_ERR_NOMEM;
            }
            eff_df_mode = AIM_DF_MODE_EXACT;
            status = AIM_OK;
        }
    }
    if (eff_df_mode == AIM_DF_MODE_ONLY && gdf) {
        eval_wfn = aim_gaussian_df_cartoon_wfn(gdf);
    }
    out->eval_mode = eff_df_mode;

    if (!flags && nat > 0) {
        aim_gaussian_df_destroy(gdf);
        return AIM_OK;
    }
    if (!cps && (flags & (AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS | AIM_SCENE_INCLUDE_IAS |
                          AIM_SCENE_INCLUDE_GRADFLOW))) {
        int32_t max_cps = (nat * 16 > 64) ? (nat * 16) : 64;
        if (ctx && aim_ctx_param_is_set_key(ctx, "cp.max_cps")) {
            int32_t pcap = (int32_t)aim_ctx_param_i64_or(ctx, "cp.max_cps", 0);
            if (pcap > 0) max_cps = pcap;
        }
        searched = calloc((size_t)max_cps, sizeof(*searched));
        aim_cp_search_report rep = {0};
        aim_cp_search_options cp_opt = {
            .rho_floor = aim_ctx_param_is_set_key(ctx, "cp.rho_floor")
                ? aim_ctx_param_f64_or(ctx, "cp.rho_floor", 1e-6)
                : ((eff_df_mode == AIM_DF_MODE_ONLY) ? 1e-4 : 1e-6),
            .box_margin = aim_ctx_param_is_set_key(ctx, "cp.box_margin")
                ? aim_ctx_param_f64_or(ctx, "cp.box_margin", 5.0) : 5.0,
            .max_rounds = aim_ctx_param_is_set_key(ctx, "cp.max_rounds")
                ? (int32_t)aim_ctx_param_i64_or(ctx, "cp.max_rounds", 2) : 2
        };
        if (!searched) {
            status = AIM_ERR_NOMEM;
        } else if (eff_df_mode == AIM_DF_MODE_POLISH && gdf && !is_cartoon_wfn) {
            const aim_wfn *cw = aim_gaussian_df_cartoon_wfn(gdf);
            aim_cp *df_cps = cw ? calloc((size_t)max_cps, sizeof(*df_cps)) : NULL;
            double *seeds = NULL;
            int32_t n_seeds = 0;
            if (df_cps) {
                aim_cp_search_report df_rep = {0};
                (void)aim_search_critical_points(ctx, cw, &cp_opt, max_cps, df_cps, &df_rep);
                if (df_rep.n_written > 0) {
                    seeds = (double *)malloc(3u * (size_t)df_rep.n_written * sizeof(double));
                    if (seeds) {
                        for (int32_t k = 0; k < df_rep.n_written; ++k) {
                            memcpy(seeds + 3 * k, df_cps[k].xyz, 3u * sizeof(double));
                        }
                        n_seeds = df_rep.n_written;
                    }
                }
                free(df_cps);
            }
            aim_density_source wsrc = {0};
            wsrc.eval = aim_scene_wfn_source_eval;
            wsrc.user = (void *)eval_wfn;
            wsrc.n_scratch = 0;
            wsrc.n_centers = nat;
            wsrc.center_xyz = out->atom_xyz;
            wsrc.n_extra_seeds = n_seeds;
            wsrc.extra_seed_xyz = seeds;
            status = aim_search_critical_points_source(ctx, &wsrc, &cp_opt, max_cps, searched, &rep);
            free(seeds);
        } else {
            status = aim_search_critical_points(ctx, eval_wfn, &cp_opt, max_cps, searched, &rep);
        }
        cps = searched;
        n_cps = rep.n_written;
        if (eff_df_mode == AIM_DF_MODE_ONLY && status == AIM_ERR_CONVERGE &&
            n_cps > 0 && (rep.status_flags & AIM_CPS_SOURCE_FAILED) == 0) {
            status = AIM_OK;
        }
    }
    if (status != AIM_OK) {
        free(searched);
        aim_gaussian_df_destroy(gdf);
        aim_scene_free(out);
        return status;
    }

    status = AIM_OK;
    if ((flags & AIM_SCENE_INCLUDE_CPS) && n_cps > 0) {
        out->n_cps = n_cps;
        out->cps = (aim_scene_cp *)calloc((size_t)n_cps, sizeof(aim_scene_cp));
        if (!out->cps) {
            free(searched);
            aim_scene_free(out);
            return AIM_ERR_NOMEM;
        }
        for (int32_t i = 0; i < n_cps; ++i) {
            out->cps[i].signature = cps[i].signature;
            out->cps[i].rank = cps[i].rank;
            memcpy(out->cps[i].xyz, cps[i].xyz, 3u * sizeof(double));
            out->cps[i].rho = cps[i].rho;
            snprintf(out->cps[i].label, sizeof(out->cps[i].label), "%s",
                     aim_cp_signature_label(cps[i].signature));
            aim_scene_expand_bounds(out, cps[i].xyz);
        }
    }

    /* Record bonded pairs from BCP paths */
    int32_t max_pairs = n_cps + 1;
    int32_t *bcp_a = (int32_t *)calloc((size_t)max_pairs, sizeof(int32_t));
    int32_t *bcp_b = (int32_t *)calloc((size_t)max_pairs, sizeof(int32_t));
    int32_t *bcp_idx = (int32_t *)calloc((size_t)max_pairs, sizeof(int32_t));
    int32_t n_bonds = 0;
    const double path_max_step = aim_ctx_param_f64_or(ctx, "scene.path_max_step", 0.02);
    int32_t path_max_steps = (int32_t)aim_ctx_param_i64_or(ctx, "scene.path_max_steps", 1024);
    if (path_max_steps < 16) path_max_steps = 16;
    if (path_max_steps > 100000) path_max_steps = 100000;
    double *pts_p = (double *)calloc((size_t)path_max_steps * 3u, sizeof(double));
    double *pts_m = (double *)calloc((size_t)path_max_steps * 3u, sizeof(double));
    double *combined = (double *)calloc((2u * (size_t)path_max_steps + 1u) * 3u, sizeof(double));
    if (!bcp_a || !bcp_b || !bcp_idx || !pts_p || !pts_m || !combined) {
        status = AIM_ERR_NOMEM;
    }
    aim_sym_group sc_grp;
    aim_sym_group flow_seed_grp;
    aim_sym_orbits sc_bcp_orb;
    memset(&sc_grp, 0, sizeof(sc_grp));
    memset(&flow_seed_grp, 0, sizeof(flow_seed_grp));
    memset(&sc_bcp_orb, 0, sizeof(sc_bcp_orb));
    int have_sc_sym = 0;
    if (eval_wfn && aim_sym_get_wfn(ctx, eval_wfn, &sc_grp) == AIM_OK && sc_grp.n_ops > 1) {
        have_sc_sym = 1;
    }

    if (status == AIM_OK && (flags & (AIM_SCENE_INCLUDE_BONDS | AIM_SCENE_INCLUDE_IAS))) {
        int32_t *bcp_ids = (int32_t *)malloc((size_t)(n_cps > 0 ? n_cps : 1) * sizeof(int32_t));
        double *bcp_xyz = (double *)malloc((size_t)(n_cps > 0 ? n_cps : 1) * 3u * sizeof(double));
        int32_t n_bcp = 0;
        int have_bcp_orb = 0;
        if (have_sc_sym && bcp_ids && bcp_xyz && n_cps > 1) {
            for (int32_t i = 0; i < n_cps; ++i) {
                if (cps[i].type == AIM_CP_BOND) {
                    bcp_ids[n_bcp] = i;
                    memcpy(bcp_xyz + 3 * n_bcp, cps[i].xyz, 3u * sizeof(double));
                    ++n_bcp;
                }
            }
            if (n_bcp > 1 &&
                aim_sym_build_orbits(&sc_grp, n_bcp, bcp_xyz, 0.0, &sc_bcp_orb) == AIM_OK &&
                sc_bcp_orb.n_orbits < n_bcp) {
                have_bcp_orb = 1;
            }
        }
        free(bcp_xyz);

        for (int32_t bi_loop = 0; bi_loop < (have_bcp_orb ? n_bcp : n_cps); ++bi_loop) {
            int32_t i = have_bcp_orb ? bcp_ids[bi_loop] : bi_loop;
            if (cps[i].type != AIM_CP_BOND) continue;
            if (have_bcp_orb && sc_bcp_orb.site_rep[bi_loop] != bi_loop) continue;
            int32_t ap = -1, am = -1;
            int32_t np = aim_trace_bond_path(eval_wfn, cps[i].xyz, 1, path_max_step, path_max_steps, pts_p, &ap);
            int32_t nm = aim_trace_bond_path(eval_wfn, cps[i].xyz, -1, path_max_step, path_max_steps, pts_m, &am);
            if (np < 0 || nm < 0) {
                if (eff_df_mode == AIM_DF_MODE_ONLY &&
                    (np >= 0 || np == AIM_ERR_CONVERGE) &&
                    (nm >= 0 || nm == AIM_ERR_CONVERGE)) {
                    continue;
                }
                status = np < 0 ? np : nm;
                break;
            }
            int32_t tot = 0;
            for (int32_t k = nm - 1; k >= 0; --k) {
                memcpy(combined + 3 * tot, pts_m + 3 * k, 3u * sizeof(double));
                ++tot;
            }
            /* Both half paths include the saddle as point zero. */
            for (int32_t k = 1; k < np; ++k) {
                memcpy(combined + 3 * tot, pts_p + 3 * k, 3u * sizeof(double));
                ++tot;
            }
            if ((flags & AIM_SCENE_INCLUDE_BONDS) && tot >= 2) {
                if (!aim_scene_append_line(out, AIM_SCENE_LINE_BOND_PATH, am, ap, cps[i].rho, tot,
                                           combined)) {
                    status = AIM_ERR_NOMEM;
                    break;
                }
            }
            if (am >= 0 && ap >= 0 && am != ap) {
                bcp_a[n_bonds] = am;
                bcp_b[n_bonds] = ap;
                bcp_idx[n_bonds] = i;
                ++n_bonds;
            }
            if (have_bcp_orb) {
                double *unfolded = (tot >= 2) ? (double *)malloc((size_t)tot * 3u * sizeof(double)) : NULL;
                for (int32_t bj = 0; bj < n_bcp; ++bj) {
                    if (bj == bi_loop || sc_bcp_orb.site_rep[bj] != bi_loop) continue;
                    int32_t cp_j = bcp_ids[bj];
                    const aim_sym_op *op = &sc_grp.ops[sc_bcp_orb.site_rep_op[bj]];
                    int32_t am_j = (am >= 0 && op->atom_perm && am < sc_grp.n_atoms) ? op->atom_perm[am] : -1;
                    int32_t ap_j = (ap >= 0 && op->atom_perm && ap < sc_grp.n_atoms) ? op->atom_perm[ap] : -1;
                    if ((flags & AIM_SCENE_INCLUDE_BONDS) && tot >= 2 && unfolded) {
                        for (int32_t k = 0; k < tot; ++k) {
                            aim_sym_apply_point(op, sc_grp.com, combined + 3 * k, unfolded + 3 * k);
                        }
                        if (!aim_scene_append_line(out, AIM_SCENE_LINE_BOND_PATH, am_j, ap_j,
                                                   cps[cp_j].rho, tot, unfolded)) {
                            free(unfolded);
                            status = AIM_ERR_NOMEM;
                            break;
                        }
                    }
                    if (am_j >= 0 && ap_j >= 0 && am_j != ap_j && n_bonds < max_pairs) {
                        bcp_a[n_bonds] = am_j;
                        bcp_b[n_bonds] = ap_j;
                        bcp_idx[n_bonds] = cp_j;
                        ++n_bonds;
                    }
                }
                free(unfolded);
                if (status != AIM_OK) break;
            }
        }
        free(bcp_ids);
        aim_sym_orbits_free(&sc_bcp_orb);
    }
    free(pts_p);
    free(pts_m);
    free(combined);
    if (status != AIM_OK) {
        goto finish_scene;
    }

    /* Dense three-dimensional density-gradient lines, seeded around actual attractors where available. */
    if ((flags & AIM_SCENE_INCLUDE_GRADFLOW) && nat > 0) {
        aim_sym_tols flow_tols;
        status = aim_sym_tolerances(ctx, eval_wfn->scf_conv, &flow_tols);
        if (status == AIM_OK) {
            status = aim_sym_detect_atoms(eval_wfn->atomic_Z, eval_wfn->nuclear_zeta,
                                          eval_wfn->ext_efield, eval_wfn->ext_bfield,
                                          nat, out->atom_xyz, flow_tols.geom_tol, flow_tols.state_tol,
                                          &flow_seed_grp);
        }
        if (status != AIM_OK) goto finish_scene;
        const int have_flow_seed_sym = flow_seed_grp.n_ops > 1;
        status = aim_scene_add_gradflow(out, eval_wfn, cps, n_cps,
                                        &sc_grp, have_sc_sym, &flow_seed_grp, have_flow_seed_sym);
        if (status != AIM_OK) goto finish_scene;
    }

    /* Triangulated IAS zero-flux surface sheets from Zero-ODE solver */
    if ((flags & AIM_SCENE_INCLUDE_IAS) && n_bonds > 0 && nat > 0) {
        aim_density_source src;
        memset(&src, 0, sizeof(src));
        src.eval = aim_scene_wfn_source_eval;
        src.user = (void *)eval_wfn;
        src.n_scratch = 0;
        src.n_centers = nat;
        src.center_xyz = out->atom_xyz;

        aim_scene_mesh *meshes = (aim_scene_mesh *)calloc((size_t)n_bonds, sizeof(aim_scene_mesh));
        if (!meshes) {
            status = AIM_ERR_NOMEM;
            goto finish_scene;
        }
        out->meshes = meshes;
        for (int32_t bi = 0; bi < n_bonds; ++bi) {
            int32_t n_m = out->n_meshes;
            int reused_mesh = 0;
            if (have_sc_sym && sc_grp.n_ops > 1) {
                for (int32_t pm = 0; pm < n_m && !reused_mesh; ++pm) {
                    int32_t pa = meshes[pm].atom_a, pb_at = meshes[pm].atom_b;
                    int32_t op_found = -1;
                    for (int32_t g = 0; g < sc_grp.n_ops; ++g) {
                        const int32_t *ap = sc_grp.ops[g].atom_perm;
                        if (!ap || pa < 0 || pb_at < 0 || pa >= sc_grp.n_atoms || pb_at >= sc_grp.n_atoms) continue;
                        if ((ap[pa] == bcp_a[bi] && ap[pb_at] == bcp_b[bi]) ||
                            (ap[pa] == bcp_b[bi] && ap[pb_at] == bcp_a[bi])) {
                            op_found = g;
                            break;
                        }
                    }
                    if (op_found >= 0) {
                        const aim_sym_op *op = &sc_grp.ops[op_found];
                        int32_t nv = meshes[pm].n_verts, ntr = meshes[pm].n_tris;
                        double *verts = (double *)malloc((size_t)nv * 3u * sizeof(double));
                        int32_t *tris = (int32_t *)malloc((size_t)ntr * 3u * sizeof(int32_t));
                        if (!verts || !tris) {
                            free(verts); free(tris);
                            status = AIM_ERR_NOMEM;
                            goto finish_scene;
                        }
                        for (int32_t v = 0; v < nv; ++v) {
                            aim_sym_apply_point(op, sc_grp.com, meshes[pm].verts_xyz + 3 * v, verts + 3 * v);
                            aim_scene_expand_bounds(out, verts + 3 * v);
                        }
                        memcpy(tris, meshes[pm].tris_idx, (size_t)ntr * 3u * sizeof(int32_t));
                        meshes[n_m].atom_a = bcp_a[bi];
                        meshes[n_m].atom_b = bcp_b[bi];
                        meshes[n_m].bcp_index = out->cps ? bcp_idx[bi] : -1;
                        meshes[n_m].n_verts = nv;
                        meshes[n_m].n_tris = ntr;
                        meshes[n_m].verts_xyz = verts;
                        meshes[n_m].tris_idx = tris;
                        ++out->n_meshes;
                        reused_mesh = 1;
                    }
                }
            }
            if (reused_mesh) continue;

            aim_ias_patch_geometry geom;
            memset(&geom, 0, sizeof(geom));
            double dx = out->atom_xyz[3 * bcp_a[bi] + 0] - out->atom_xyz[3 * bcp_b[bi] + 0];
            double dy = out->atom_xyz[3 * bcp_a[bi] + 1] - out->atom_xyz[3 * bcp_b[bi] + 1];
            double dz = out->atom_xyz[3 * bcp_a[bi] + 2] - out->atom_xyz[3 * bcp_b[bi] + 2];
            double rab = sqrt(dx * dx + dy * dy + dz * dz);
            double rball = rab * 1.4;
            if (rball < 2.2) {
                rball = 2.2;
            }
            if (rball > 6.0) {
                rball = 6.0;
            }
            if (ctx && aim_ctx_param_is_set_key(ctx, "ias.r_ball")) {
                double rb_param = aim_ctx_param_f64_or(ctx, "ias.r_ball", 0.0);
                if (rb_param > 0.0) rball = rb_param;
            }
            const int32_t n_cheb = (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_cheb", 8);
            const int32_t m_four = (int32_t)aim_ctx_param_i64_or(ctx, "ias.m_fourier", 6);
            int32_t nt = (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_polar", 24);
            int32_t np = (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_azimuth", 32);
            if (nt < 4) nt = 4;
            if (nt > 512) nt = 512;
            if (np < 4) np = 4;
            if (np > 1024) np = 1024;
            status = aim_ias_solve_patch_source(ctx, &src, bcp_a[bi], bcp_b[bi], rball, n_cheb, m_four, &geom);
            /* the exported mesh has np samples about the axis on each of its rows, ias.n_polar rows of them */
            if (status == AIM_OK && geom.Pq_exp && geom.nq_exp >= 2 * np && geom.nq_exp % np == 0) {
                nt = geom.nq_exp / np;
                int32_t n_verts = 1 + nt * np;
                int32_t n_tris = np + (nt - 1) * np * 2;
                double *verts = (double *)calloc((size_t)n_verts * 3u, sizeof(double));
                int32_t *tris = (int32_t *)calloc((size_t)n_tris * 3u, sizeof(int32_t));
                if (verts && tris) {
                    memcpy(verts, geom.bcp_xyz, 3u * sizeof(double));
                    memcpy(verts + 3, geom.Pq_exp, (size_t)(nt * np) * 3u * sizeof(double));
                    int32_t ti = 0;
                    /* Apex fan triangles around BCP (vertex 0 -> row 0) */
                    for (int32_t ip = 0; ip < np; ++ip) {
                        int32_t ip2 = (ip + 1) % np;
                        tris[3 * ti + 0] = 0;
                        tris[3 * ti + 1] = 1 + ip;
                        tris[3 * ti + 2] = 1 + ip2;
                        ++ti;
                    }
                    for (int32_t it = 0; it < nt - 1; ++it) {
                        for (int32_t ip = 0; ip < np; ++ip) {
                            int32_t ip2 = (ip + 1) % np;
                            int32_t a0 = 1 + it * np + ip;
                            int32_t a1 = 1 + it * np + ip2;
                            int32_t b0 = 1 + (it + 1) * np + ip;
                            int32_t b1 = 1 + (it + 1) * np + ip2;
                            tris[3 * ti + 0] = a0;
                            tris[3 * ti + 1] = b0;
                            tris[3 * ti + 2] = b1;
                            ++ti;
                            tris[3 * ti + 0] = a0;
                            tris[3 * ti + 1] = b1;
                            tris[3 * ti + 2] = a1;
                            ++ti;
                        }
                    }
                    meshes[n_m].atom_a = bcp_a[bi];
                    meshes[n_m].atom_b = bcp_b[bi];
                    meshes[n_m].bcp_index = out->cps ? bcp_idx[bi] : -1;
                    meshes[n_m].n_verts = n_verts;
                    meshes[n_m].n_tris = ti;
                    meshes[n_m].verts_xyz = verts;
                    meshes[n_m].tris_idx = tris;
                    ++out->n_meshes;
                    for (int32_t v = 0; v < n_verts; ++v) {
                        aim_scene_expand_bounds(out, verts + 3 * v);
                    }
                } else {
                    free(verts);
                    free(tris);
                    status = AIM_ERR_NOMEM;
                }
            } else if (status == AIM_OK) {
                status = AIM_ERR_CONVERGE;
            }
            aim_ias_patch_geometry_free(&geom);
            if (status == AIM_ERR_CONVERGE && eff_df_mode == AIM_DF_MODE_ONLY) {
                status = AIM_OK;
                continue;
            }
            if (status != AIM_OK) {
                goto finish_scene;
            }
        }
    }

    if (flags & AIM_SCENE_INCLUDE_CONTOURS) {
        status = aim_scene_add_contours(ctx, out, eval_wfn);
        if (status != AIM_OK) {
            goto finish_scene;
        }
    }

    if (out->bounds_min[0] > out->bounds_max[0]) {
        out->bounds_min[0] = out->bounds_min[1] = out->bounds_min[2] = -2.0;
        out->bounds_max[0] = out->bounds_max[1] = out->bounds_max[2] = 2.0;
    }

finish_scene:
    aim_sym_group_free(&sc_grp);
    aim_sym_group_free(&flow_seed_grp);
    free(bcp_a);
    free(bcp_b);
    free(bcp_idx);
    free(searched);
    aim_gaussian_df_destroy(gdf);
    if (status != AIM_OK) {
        aim_scene_free(out);
    }
    return status;
}

int32_t aim_scene_build(aim_ctx *ctx, const aim_wfn *wfn, const char *title_opt, uint32_t flags, aim_scene *out)
{
    return aim_scene_build_with_points(ctx, wfn, title_opt, flags, NULL, 0, out);
}

/* The public scene can also be constructed by a caller. Check all dimensions
 * and offsets before traversing it or opening an existing output file. */
static int aim_scene_xyz_in_bounds(const aim_scene *sc, const double *xyz, size_t count)
{
    if (count > SIZE_MAX / (3u * sizeof(double))) {
        return 0;
    }
    for (size_t i = 0; i < count; ++i) {
        for (int j = 0; j < 3; ++j) {
            const double x = xyz[3u * i + (size_t)j];
            if (!(x >= sc->bounds_min[j] && x <= sc->bounds_max[j])) {
                return 0;
            }
        }
    }
    return 1;
}

static int aim_scene_valid(const aim_scene *sc)
{
    if (!sc || !memchr(sc->title, 0, sizeof(sc->title)) || !aim_scene_utf8(sc->title) ||
        sc->eval_mode < AIM_DF_MODE_POLISH || sc->eval_mode > AIM_DF_MODE_ONLY ||
        !aim_all_finite(sc->bounds_min, 3) || !aim_all_finite(sc->bounds_max, 3) || sc->n_atoms < 0 ||
        sc->n_atoms > INT32_MAX / 3 || sc->n_cps < 0 || sc->n_lines < 0 || sc->n_meshes < 0 ||
        sc->total_line_pts < 0 || sc->total_line_pts > INT32_MAX / 3 ||
        (size_t)sc->n_lines > SIZE_MAX / sizeof(*sc->lines) ||
        (size_t)sc->n_cps > SIZE_MAX / sizeof(*sc->cps) ||
        (size_t)sc->n_meshes > SIZE_MAX / sizeof(*sc->meshes) ||
        (sc->n_atoms && (!sc->atom_Z || !sc->atom_xyz)) || (sc->n_cps && !sc->cps) ||
        (sc->n_lines && !sc->lines) || (sc->total_line_pts && !sc->line_pts_xyz) ||
        (sc->n_meshes && !sc->meshes)) {
        return 0;
    }
    for (int j = 0; j < 3; ++j) {
        if (sc->bounds_min[j] > sc->bounds_max[j]) {
            return 0;
        }
    }
    if (!aim_all_finite(sc->atom_Z, (size_t)sc->n_atoms) ||
        !aim_scene_xyz_in_bounds(sc, sc->atom_xyz, (size_t)sc->n_atoms) ||
        !aim_scene_xyz_in_bounds(sc, sc->line_pts_xyz, (size_t)sc->total_line_pts)) {
        return 0;
    }
    for (int32_t i = 0; i < sc->n_cps; ++i) {
        const aim_scene_cp *cp = &sc->cps[i];
        if (!isfinite(cp->rho) || !aim_scene_xyz_in_bounds(sc, cp->xyz, 1) ||
            (!memchr(cp->label, 0, sizeof(cp->label)) || !aim_scene_utf8(cp->label))) {
            return 0;
        }
    }
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        const aim_scene_polyline *line = &sc->lines[i];
        if (line->n_pts < 2 || line->pt_offset < 0 || line->pt_offset > sc->total_line_pts - line->n_pts ||
            line->kind < AIM_SCENE_LINE_BOND_PATH || line->kind > AIM_SCENE_LINE_CONTOUR ||
            !isfinite(line->level_val)) {
            return 0;
        }
    }
    for (int32_t i = 0; i < sc->n_meshes; ++i) {
        const aim_scene_mesh *m = &sc->meshes[i];
        if (m->n_verts < 0 || m->n_verts > INT32_MAX / 3 || m->n_tris < 0 || m->n_tris > INT32_MAX / 3 ||
            (m->n_verts && !m->verts_xyz) || (m->n_tris && !m->tris_idx) ||
            (size_t)m->n_tris > SIZE_MAX / (3u * sizeof(*m->tris_idx)) ||
            !aim_scene_xyz_in_bounds(sc, m->verts_xyz, (size_t)m->n_verts)) {
            return 0;
        }
        for (int32_t j = 0; j < 3 * m->n_tris; ++j) {
            if (m->tris_idx[j] < 0 || m->tris_idx[j] >= m->n_verts) {
                return 0;
            }
        }
    }
    return 1;
}

static void aim_scene_write_json_string(FILE *fp, const char *s)
{
    fputc('"', fp);
    for (const unsigned char *p = (const unsigned char *)s; *p; ++p) {
        if (p[0] == 0xe2 && p[1] == 0x80 && (p[2] == 0xa8 || p[2] == 0xa9)) {
            fputs(p[2] == 0xa8 ? "\\u2028" : "\\u2029", fp);
            p += 2;
        } else if (*p < 32 || *p == '<' || *p == '>' || *p == '&') {
            fprintf(fp, "\\u%04x", (unsigned)*p);
        } else {
            if (*p == '"' || *p == '\\') {
                fputc('\\', fp);
            }
            fputc(*p, fp);
        }
    }
    fputc('"', fp);
}

static int32_t aim_scene_close_output(FILE *fp)
{
    int failed = ferror(fp);
    if (fclose(fp) != 0) {
        failed = 1;
    }
    return failed ? AIM_ERR_IO : AIM_OK;
}

/* Decimal lexical form in JSON and SVG is independent of the caller's
 * numeric locale. The caller may be multithreaded, so never change it. */
static void aim_scene_number(FILE *fp, double x)
{
    char buf[64];
    snprintf(buf, sizeof(buf), "%.17g", x);
    const char *decimal = localeconv()->decimal_point;
    char *pos = strcmp(decimal, ".") == 0 ? NULL : strstr(buf, decimal);
    if (pos && decimal[0]) {
        *pos = '.';
        memmove(pos + 1, pos + strlen(decimal), strlen(pos + strlen(decimal)) + 1);
    }
    fputs(buf, fp);
}

static void aim_scene_vec_json(FILE *fp, const double *v)
{
    fputc('[', fp);
    aim_scene_number(fp, v[0]);
    fputc(',', fp);
    aim_scene_number(fp, v[1]);
    fputc(',', fp);
    aim_scene_number(fp, v[2]);
    fputc(']', fp);
}

static const char *aim_scene_eval_mode_str(int32_t eval_mode)
{
    if (eval_mode == AIM_DF_MODE_ONLY) return "df_only";
    if (eval_mode == AIM_DF_MODE_EXACT) return "exact";
    return "df_polish";
}

static void aim_write_scene_json_body(FILE *fp, const aim_scene *sc, int web_camera)
{
    const char *emode = aim_scene_eval_mode_str(sc->eval_mode);
    int rgrade = (sc->eval_mode != AIM_DF_MODE_ONLY) ? 1 : 0;
    fputs("{\n  \"title\": ", fp);
    aim_scene_write_json_string(fp, sc->title);
    fprintf(fp, ",\n  \"eval_mode\": \"%s\",\n  \"research_grade\": %d", emode, rgrade);
    fputs(",\n  \"bounds_min\":", fp);
    aim_scene_vec_json(fp, sc->bounds_min);
    fputs(",\n  \"bounds_max\":", fp);
    aim_scene_vec_json(fp, sc->bounds_max);
    double right[3], up[3];
    if (web_camera && aim_scene_water_axes(sc, right, up, NULL)) {
        fputs(",\n  \"camera_axes\":[", fp);
        aim_scene_vec_json(fp, right);
        fputc(',', fp);
        aim_scene_vec_json(fp, up);
        fputc(']', fp);
    }
    fputs(",\n  \"atoms\":[", fp);
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        if (a) {
            fputc(',', fp);
        }
        fputs("{\"Z\":", fp);
        aim_scene_number(fp, sc->atom_Z[a]);
        fputs(",\"xyz\":", fp);
        aim_scene_vec_json(fp, sc->atom_xyz + 3 * a);
        fputc('}', fp);
    }
    fputs("],\n  \"cps\":[", fp);
    for (int32_t i = 0; i < sc->n_cps; ++i) {
        if (i) {
            fputc(',', fp);
        }
        const aim_scene_cp *cp = &sc->cps[i];
        fprintf(fp, "{\"sig\":%d,\"rank\":%d,\"xyz\":", (int)cp->signature, (int)cp->rank);
        aim_scene_vec_json(fp, cp->xyz);
        fputs(",\"rho\":", fp);
        aim_scene_number(fp, cp->rho);
        fputs(",\"label\":", fp);
        aim_scene_write_json_string(fp, cp->label);
        fputc('}', fp);
    }
    fputs("],\n  \"lines\":[", fp);
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        if (i) {
            fputc(',', fp);
        }
        const aim_scene_polyline *line = &sc->lines[i];
        fprintf(fp, "{\"kind\":%d,\"a\":%d,\"b\":%d,\"level\":", (int)line->kind, (int)line->atom_a,
                (int)line->atom_b);
        aim_scene_number(fp, line->level_val);
        fputs(",\"pts\":[", fp);
        for (int32_t k = 0; k < line->n_pts; ++k) {
            if (k) {
                fputc(',', fp);
            }
            aim_scene_vec_json(fp, sc->line_pts_xyz + 3 * (line->pt_offset + k));
        }
        fputs("]}", fp);
    }
    fputs("],\n  \"meshes\":[", fp);
    for (int32_t i = 0; i < sc->n_meshes; ++i) {
        if (i) {
            fputc(',', fp);
        }
        const aim_scene_mesh *mesh = &sc->meshes[i];
        fprintf(fp, "{\"a\":%d,\"b\":%d,\"bcp_index\":%d,\"verts\":[", (int)mesh->atom_a, (int)mesh->atom_b,
                (int)mesh->bcp_index);
        for (int32_t k = 0; k < mesh->n_verts; ++k) {
            if (k) {
                fputc(',', fp);
            }
            aim_scene_vec_json(fp, mesh->verts_xyz + 3 * k);
        }
        fputs("],\"tris\":[", fp);
        for (int32_t k = 0; k < mesh->n_tris; ++k) {
            if (k) {
                fputc(',', fp);
            }
            const int32_t *tri = mesh->tris_idx + 3 * k;
            fprintf(fp, "[%d,%d,%d]", (int)tri[0], (int)tri[1], (int)tri[2]);
        }
        fputs("]}", fp);
    }
    fputs("]\n}", fp);
}

int32_t aim_scene_export_json(const aim_scene *sc, const char *out_path)
{
    if (!aim_scene_valid(sc) || !out_path || !*out_path) {
        return AIM_ERR_ARG;
    }
    FILE *fp = fopen(out_path, "wb");
    if (!fp) {
        return AIM_ERR_IO;
    }
    aim_write_scene_json_body(fp, sc, 0);
    fputc('\n', fp);
    return aim_scene_close_output(fp);
}

int32_t aim_scene_export_web_js(const aim_scene *sc, const char *key_slug, int32_t append_mode,
                                const char *out_path)
{
    if (!aim_scene_valid(sc) || !key_slug || !*key_slug || !aim_scene_utf8(key_slug) || !out_path ||
        !*out_path) {
        return AIM_ERR_ARG;
    }
    FILE *fp = fopen(out_path, append_mode ? "ab" : "wb");
    if (!fp) {
        return AIM_ERR_IO;
    }
    /* Append can create a new bundle. Define keys as own properties even
     * when a consumer supplied an ordinary object as the registry. */
    fputs("window.AIM_SCENES = window.AIM_SCENES || Object.create(null);\n"
          "Object.defineProperty(window.AIM_SCENES,",
          fp);
    aim_scene_write_json_string(fp, key_slug);
    fputs(",{enumerable:true,configurable:true,writable:true,value:", fp);
    aim_write_scene_json_body(fp, sc, 1);
    fputs("});\n", fp);
    return aim_scene_close_output(fp);
}

typedef struct aim_scene_projection {
    double org[3], u[3], v[3], mid[2], scale;
} aim_scene_projection;

static void aim_scene_project(const aim_scene_projection *view, const double r[3], double xy[2])
{
    double d[3] = {r[0] - view->org[0], r[1] - view->org[1], r[2] - view->org[2]};
    xy[0] = aim_scene_dot(d, view->u);
    xy[1] = aim_scene_dot(d, view->v);
}

static void aim_scene_svg_point(FILE *fp, const aim_scene_projection *view, const double r[3], int circle)
{
    double xy[2];
    aim_scene_project(view, r, xy);
    double x = 260 + (xy[0] - view->mid[0]) * view->scale;
    double y = 270 - (xy[1] - view->mid[1]) * view->scale;
    if (circle) {
        fputs(" cx=\"", fp);
    }
    aim_scene_number(fp, x);
    fputs(circle ? "\" cy=\"" : ",", fp);
    aim_scene_number(fp, y);
    fputs(circle ? "\"" : " ", fp);
}

int32_t aim_scene_export_svg(const aim_scene *sc, const char *out_path)
{
    if (!aim_scene_valid(sc) || !out_path || !*out_path) {
        return AIM_ERR_ARG;
    }
    aim_scene_projection view = {0};
    int water = aim_scene_water_axes(sc, view.u, view.v, view.org);
    if (!water) {
        aim_scene_pick_plane(sc, view.org, view.u, view.v);
    }
    double low[2] = {DBL_MAX, DBL_MAX}, high[2] = {-DBL_MAX, -DBL_MAX};
    for (int i = 0; i < 8; ++i) {
        double r[3], xy[2];
        for (int j = 0; j < 3; ++j) {
            r[j] = (i & (1 << j)) ? sc->bounds_max[j] : sc->bounds_min[j];
        }
        aim_scene_project(&view, r, xy);
        if (!aim_all_finite(xy, 2)) {
            return AIM_ERR_RANGE;
        }
        for (int j = 0; j < 2; ++j) {
            low[j] = fmin(low[j], xy[j]);
            high[j] = fmax(high[j], xy[j]);
        }
    }
    view.mid[0] = water ? 0 : low[0] * 0.5 + high[0] * 0.5;
    view.mid[1] = low[1] * 0.5 + high[1] * 0.5;
    double width = water ? 2 * fmax(fabs(low[0]), fabs(high[0])) : high[0] - low[0];
    double span = fmax(1, fmax(width, high[1] - low[1]));
    if (!isfinite(span)) {
        return AIM_ERR_RANGE;
    }
    view.scale = 450 / span;

    FILE *fp = fopen(out_path, "wb");
    if (!fp) {
        return AIM_ERR_IO;
    }
    fprintf(fp,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" data-eval-mode=\"%s\" data-research-grade=\"%d\" viewBox=\"0 0 520 520\" width=\"520\" height=\"520\">\n"
            "<rect width=\"520\" height=\"520\" fill=\"#faf9f5\"/>\n"
            "<text x=\"16\" y=\"24\" font-family=\"serif\" font-size=\"14\">",
            aim_scene_eval_mode_str(sc->eval_mode), (sc->eval_mode != AIM_DF_MODE_ONLY) ? 1 : 0);
    for (const unsigned char *p = (const unsigned char *)sc->title; *p; ++p) {
        if (p[0] == 0xef && p[1] == 0xbf && (p[2] == 0xbe || p[2] == 0xbf)) {
            fputs("&#xfffd;", fp);
            p += 2;
        } else if (*p == '&') {
            fputs("&amp;", fp);
        } else if (*p == '<') {
            fputs("&lt;", fp);
        } else if (*p == '>') {
            fputs("&gt;", fp);
        } else if (*p >= 32 || *p == '\n' || *p == '\t' || *p == '\r') {
            fputc(*p, fp);
        }
    }
    fputs("</text>\n", fp);
    for (int32_t i = 0; i < sc->n_meshes; ++i) {
        const aim_scene_mesh *m = &sc->meshes[i];
        fputs("<g fill=\"#bfd4d0\" fill-opacity=\"0.35\">\n", fp);
        for (int32_t k = 0; k < m->n_tris; ++k) {
            fputs("<polygon points=\"", fp);
            for (int j = 0; j < 3; ++j) {
                aim_scene_svg_point(fp, &view, m->verts_xyz + 3 * m->tris_idx[3 * k + j], 0);
            }
            fputs("\"/>\n", fp);
        }
        fputs("</g>\n", fp);
    }
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        const aim_scene_polyline *l = &sc->lines[i];
        const char *style = l->kind == AIM_SCENE_LINE_BOND_PATH ? "stroke=\"#111827\" stroke-width=\"2.1\""
                            : l->kind == AIM_SCENE_LINE_GRAD_FLOW
                                ? "stroke=\"#9ca3af\" stroke-width=\"0.7\""
                                : "stroke=\"#3b82f6\" stroke-width=\"0.7\" stroke-opacity=\"0.45\"";
        fprintf(fp, "<polyline fill=\"none\" %s points=\"", style);
        for (int32_t k = 0; k < l->n_pts; ++k) {
            aim_scene_svg_point(fp, &view, sc->line_pts_xyz + 3 * (l->pt_offset + k), 0);
        }
        fputs("\"/>\n", fp);
    }
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        fputs("<circle", fp);
        aim_scene_svg_point(fp, &view, sc->atom_xyz + 3 * a, 1);
        fprintf(fp, " r=\"%s\" fill=\"#b91c1c\" stroke=\"white\"/>\n", sc->atom_Z[a] < 2 ? "5.5" : "8.5");
    }
    for (int32_t k = 0; k < sc->n_cps; ++k) {
        const aim_scene_cp *cp = &sc->cps[k];
        const char *color = cp->signature == -3 ? "#b91c1c" : cp->signature == -1 ? "#059669" : "#d97706";
        fputs("<circle", fp);
        aim_scene_svg_point(fp, &view, cp->xyz, 1);
        fprintf(fp, " r=\"3.5\" fill=\"%s\"/>\n", color);
    }
    fputs("</svg>\n", fp);
    return aim_scene_close_output(fp);
}

/* -------------------------------------------------------------------------
 * Binary ECMA-363 Universal 3D (U3D) Writer for media9 3D-PDF Embedding
 * ------------------------------------------------------------------------- */

typedef struct aim_u3d_buf {
    uint8_t *data;
    size_t len;
    size_t cap;
    int failed;
} aim_u3d_buf;

static int aim_u3d_reserve(aim_u3d_buf *b, size_t extra)
{
    if (b->failed) {
        return 0;
    }
    if (extra > SIZE_MAX - b->len) {
        b->failed = AIM_ERR_RANGE;
        return 0;
    }
    if (b->len + extra <= b->cap) {
        return 1;
    }
    size_t ncap = (b->cap == 0) ? 4096u : b->cap;
    while (ncap < b->len + extra) {
        ncap = ncap <= SIZE_MAX / 2u ? 2u * ncap : b->len + extra;
    }
    uint8_t *nd = (uint8_t *)realloc(b->data, ncap);
    if (!nd) {
        b->failed = AIM_ERR_NOMEM;
        return 0;
    }
    b->data = nd;
    b->cap = ncap;
    return 1;
}

static void aim_u3d_u8(aim_u3d_buf *b, uint8_t v)
{
    if (!aim_u3d_reserve(b, 1u)) {
        return;
    }
    b->data[b->len++] = v;
}

static void aim_u3d_u16(aim_u3d_buf *b, uint16_t v)
{
    if (!aim_u3d_reserve(b, 2u)) {
        return;
    }
    b->data[b->len++] = (uint8_t)(v & 0xffu);
    b->data[b->len++] = (uint8_t)((v >> 8) & 0xffu);
}

static void aim_u3d_u32(aim_u3d_buf *b, uint32_t v)
{
    if (!aim_u3d_reserve(b, 4u)) {
        return;
    }
    b->data[b->len++] = (uint8_t)(v & 0xffu);
    b->data[b->len++] = (uint8_t)((v >> 8) & 0xffu);
    b->data[b->len++] = (uint8_t)((v >> 16) & 0xffu);
    b->data[b->len++] = (uint8_t)((v >> 24) & 0xffu);
}

static void aim_u3d_u64(aim_u3d_buf *b, uint64_t v)
{
    aim_u3d_u32(b, (uint32_t)(v & 0xffffffffu));
    aim_u3d_u32(b, (uint32_t)(v >> 32));
}

static void aim_u3d_f32(aim_u3d_buf *b, double d)
{
    if (!isfinite(d) || fabs(d) > FLT_MAX) {
        b->failed = AIM_ERR_RANGE;
        return;
    }
    float f = (float)d;
    uint32_t u = 0;
    memcpy(&u, &f, sizeof(u));
    aim_u3d_u32(b, u);
}

static void aim_u3d_str(aim_u3d_buf *b, const char *s)
{
    uint16_t n = (uint16_t)(s ? strlen(s) : 0u);
    aim_u3d_u16(b, n);
    for (uint16_t i = 0; i < n; ++i) {
        aim_u3d_u8(b, (uint8_t)s[i]);
    }
}

static void aim_u3d_identity_mat(aim_u3d_buf *b, double tx, double ty, double tz)
{
    double m[16] = {1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 0.0f, 1.0f, 0.0f, tx, ty, tz, 1.0f};
    for (int i = 0; i < 16; ++i) {
        aim_u3d_f32(b, m[i]);
    }
}

static void aim_u3d_emit_block(aim_u3d_buf *dst, uint32_t type, const aim_u3d_buf *payload)
{
    if (payload && (payload->failed || payload->len > UINT32_MAX)) {
        dst->failed = payload->failed ? payload->failed : AIM_ERR_RANGE;
        return;
    }
    aim_u3d_u32(dst, type);
    aim_u3d_u32(dst, (uint32_t)(payload ? payload->len : 0u));
    aim_u3d_u32(dst, 0u); /* MetaData size */
    if (payload && payload->len > 0) {
        if (aim_u3d_reserve(dst, payload->len)) {
            memcpy(dst->data + dst->len, payload->data, payload->len);
            dst->len += payload->len;
        }
        while (!dst->failed && (dst->len & 3u) != 0u) {
            aim_u3d_u8(dst, 0u);
        }
    }
}

static void aim_u3d_face(aim_u3d_buf *faces, uint32_t a, uint32_t b, uint32_t c)
{
    aim_u3d_u32(faces, 0u); /* shading description index */
    aim_u3d_u32(faces, a);
    aim_u3d_u32(faces, b);
    aim_u3d_u32(faces, c);
}

static void aim_u3d_marker(aim_u3d_buf *points, aim_u3d_buf *faces, uint32_t base, const double center[3],
                           double radius)
{
    static const unsigned tris[8][3] = {{0, 2, 4}, {2, 1, 4}, {1, 3, 4}, {3, 0, 4},
                                        {2, 0, 5}, {1, 2, 5}, {3, 1, 5}, {0, 3, 5}};
    for (int i = 0; i < 6; ++i) {
        for (int j = 0; j < 3; ++j) {
            aim_u3d_f32(points, center[j] + (j == i / 2 ? (i % 2 ? -radius : radius) : 0.0));
        }
    }
    for (int i = 0; i < 8; ++i) {
        aim_u3d_face(faces, base + tris[i][0], base + tris[i][1], base + tris[i][2]);
    }
}

static void aim_u3d_cross(const double x[3], const double y[3], double z[3])
{
    for (int j = 0; j < 3; ++j) {
        z[j] = x[(j + 1) % 3] * y[(j + 2) % 3] - x[(j + 2) % 3] * y[(j + 1) % 3];
    }
}

static void aim_u3d_tube(aim_u3d_buf *points, aim_u3d_buf *faces, uint32_t base, const double *p,
                         double radius)
{
    double t[3], u[3], v[3], ref[3] = {0};
    for (int j = 0; j < 3; ++j) {
        t[j] = p[j + 3] - p[j];
    }
    double length = hypot(hypot(t[0], t[1]), t[2]);
    for (int j = 0; j < 3; ++j) {
        t[j] /= length;
    }
    ref[fabs(t[0]) < 0.8 ? 0 : 1] = 1.0;
    aim_u3d_cross(t, ref, u);
    length = hypot(hypot(u[0], u[1]), u[2]);
    for (int j = 0; j < 3; ++j) {
        u[j] /= length;
    }
    aim_u3d_cross(t, u, v);
    for (int end = 0; end < 2; ++end) {
        for (int k = 0; k < 4; ++k) {
            const double *r = k % 2 ? v : u;
            for (int j = 0; j < 3; ++j) {
                aim_u3d_f32(points, p[3 * end + j] + (k < 2 ? radius : -radius) * r[j]);
            }
        }
    }
    for (uint32_t k = 0; k < 4u; ++k) {
        uint32_t next = (k + 1u) % 4u;
        aim_u3d_face(faces, base + k, base + next, base + 4 + next);
        aim_u3d_face(faces, base + k, base + 4 + next, base + 4 + k);
    }
}

static void aim_u3d_chain(aim_u3d_buf *file, const char *name, uint32_t palette, uint32_t type,
                          aim_u3d_buf *payload)
{
    aim_u3d_buf chain = {0};
    aim_u3d_str(&chain, name);
    aim_u3d_u32(&chain, palette);
    aim_u3d_u32(&chain, 0); /* no optional bounding records */
    while (!chain.failed && chain.len % 4u) {
        aim_u3d_u8(&chain, 0);
    }
    aim_u3d_u32(&chain, 1);
    aim_u3d_emit_block(&chain, type, payload);
    aim_u3d_emit_block(file, 0xffffff14u, &chain);
    free(chain.data);
}

static void aim_u3d_parent(aim_u3d_buf *block, const char *name, double x, double y, double z)
{
    aim_u3d_str(block, name);
    aim_u3d_u32(block, 1);
    aim_u3d_str(block, "");
    aim_u3d_identity_mat(block, x, y, z);
}

static void aim_u3d_counts(aim_u3d_buf *block, uint32_t positions, uint32_t faces)
{
    aim_u3d_u32(block, faces);
    aim_u3d_u32(block, positions);
    for (int k = 0; k < 4; ++k) {
        aim_u3d_u32(block, 0); /* normals, two colors, texture coordinates */
    }
}

int32_t aim_scene_export_u3d(const aim_scene *sc, const char *out_path)
{
    if (!aim_scene_valid(sc) || !out_path || !*out_path) {
        return AIM_ERR_ARG;
    }
    if (sizeof(float) != 4 || sizeof(double) != 8 || FLT_RADIX != 2 || FLT_MANT_DIG != 24 ||
        DBL_MANT_DIG != 53) {
        return AIM_ERR_UNSUPPORTED;
    }
    aim_u3d_buf file = {0}, block = {0}, positions = {0}, faces = {0};
    int32_t rc = AIM_OK;
    size_t decl_size = 0;
    uint32_t nv = 0, nt = 0;
    /* ECMA-363 third edition, 9.4.1. Geometry is stored in bohr. */
    aim_u3d_u16(&block, 0); /* ECMA-363 major version */
    aim_u3d_u16(&block, 0);
    aim_u3d_u32(&block, 12u); /* no compression; defined units */
    aim_u3d_u32(&block, 0);   /* declaration bytes, patched below */
    aim_u3d_u64(&block, 0);   /* file bytes */
    aim_u3d_u32(&block, 106);
    uint64_t unit_bits;
    const double bohr_in_metres = AIM_A0_M;
    memcpy(&unit_bits, &bohr_in_metres, sizeof(unit_bits));
    aim_u3d_u64(&block, unit_bits);
    aim_u3d_emit_block(&file, 0x00443355u, &block);

    /* Build actual geometry only. Each face in this uncompressed profile
     * has one shading ID followed by its three position indices (9.6.1.2). */
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        if (nv > UINT32_MAX - 6 || nt > UINT32_MAX - 8) {
            rc = AIM_ERR_RANGE;
            goto done;
        }
        aim_u3d_marker(&positions, &faces, nv, &sc->atom_xyz[3 * a], sc->atom_Z[a] < 2 ? 0.22 : 0.34);
        nv += 6;
        nt += 8;
    }
    for (int32_t i = 0; i < sc->n_cps; ++i) {
        const aim_scene_cp *cp = &sc->cps[i];
        if (cp->signature == -3) {
            int overlap = 0;
            for (int32_t a = 0; a < sc->n_atoms; ++a) {
                double dx = cp->xyz[0] - sc->atom_xyz[3 * a], dy = cp->xyz[1] - sc->atom_xyz[3 * a + 1];
                double dz = cp->xyz[2] - sc->atom_xyz[3 * a + 2];
                if (hypot(hypot(dx, dy), dz) < 0.12) {
                    overlap = 1;
                    break;
                }
            }
            if (overlap) {
                continue;
            }
        }
        if (nv > UINT32_MAX - 6 || nt > UINT32_MAX - 8) {
            rc = AIM_ERR_RANGE;
            goto done;
        }
        aim_u3d_marker(&positions, &faces, nv, cp->xyz, 0.12);
        nv += 6;
        nt += 8;
    }
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        const aim_scene_polyline *line = &sc->lines[i];
        double radius = line->kind == AIM_SCENE_LINE_BOND_PATH   ? 0.05
                        : line->kind == AIM_SCENE_LINE_GRAD_FLOW ? 0.012
                                                                 : 0.006;
        for (int32_t k = 1; k < line->n_pts; ++k) {
            const double *p = sc->line_pts_xyz + 3 * (line->pt_offset + k - 1);
            if (p[0] == p[3] && p[1] == p[4] && p[2] == p[5]) {
                continue;
            }
            if (nv > UINT32_MAX - 8 || nt > UINT32_MAX - 8) {
                rc = AIM_ERR_RANGE;
                goto done;
            }
            aim_u3d_tube(&positions, &faces, nv, p, radius);
            nv += 8;
            nt += 8;
        }
    }
    for (int32_t i = 0; i < sc->n_meshes; ++i) {
        const aim_scene_mesh *mesh = &sc->meshes[i];
        if ((uint32_t)mesh->n_verts > UINT32_MAX - nv || (uint32_t)mesh->n_tris > UINT32_MAX - nt) {
            rc = AIM_ERR_RANGE;
            goto done;
        }
        for (int32_t k = 0; k < 3 * mesh->n_verts; ++k) {
            aim_u3d_f32(&positions, mesh->verts_xyz[k]);
        }
        for (int32_t k = 0; k < mesh->n_tris; ++k) {
            const int32_t *tri = mesh->tris_idx + 3 * k;
            aim_u3d_face(&faces, nv + (uint32_t)tri[0], nv + (uint32_t)tri[1], nv + (uint32_t)tri[2]);
        }
        nv += (uint32_t)mesh->n_verts;
        nt += (uint32_t)mesh->n_tris;
    }
    if (positions.failed || faces.failed) {
        rc = positions.failed ? positions.failed : faces.failed;
        goto done;
    }
    if (block.failed || file.failed) {
        rc = block.failed ? block.failed : file.failed;
        goto done;
    }
    if (nt) {
        block.len = 0;
        aim_u3d_parent(&block, "MolecularGraph", 0, 0, 0);
        aim_u3d_str(&block, "AIMMesh");
        aim_u3d_u32(&block, 3); /* both sides visible */
        aim_u3d_chain(&file, "MolecularGraph", 0, 0xffffff22u, &block);
        block.len = 0;
        aim_u3d_parent(&block, "SceneLight", 0, 0, 0);
        aim_u3d_str(&block, ""); /* default ambient light */
        aim_u3d_chain(&file, "SceneLight", 0, 0xffffff23u, &block);
        block.len = 0;
        double center[3], span = 1;
        for (int j = 0; j < 3; ++j) {
            center[j] = 0.5 * sc->bounds_min[j] + 0.5 * sc->bounds_max[j];
            span = fmax(span, sc->bounds_max[j] - sc->bounds_min[j]);
        }
        aim_u3d_parent(&block, "DefaultView", center[0], center[1], center[2] + 3 * span);
        aim_u3d_str(&block, "");
        aim_u3d_u32(&block, 1); /* default view resource, fractional viewport */
        aim_u3d_f32(&block, 0.01 * span);
        aim_u3d_f32(&block, 10 * span);
        aim_u3d_f32(&block, 45);
        aim_u3d_f32(&block, 1);
        aim_u3d_f32(&block, 1);
        aim_u3d_f32(&block, 0);
        aim_u3d_f32(&block, 0);
        aim_u3d_u32(&block, 0);
        aim_u3d_u32(&block, 0); /* backdrops, overlays */
        aim_u3d_chain(&file, "DefaultView", 0, 0xffffff24u, &block);
        block.len = 0;
        aim_u3d_str(&block, "AIMMesh");
        aim_u3d_u32(&block, 0);
        aim_u3d_u32(&block, 1); /* exclude per-corner normals: decoder derives them from faces */
        aim_u3d_counts(&block, nv, nt);
        aim_u3d_u32(&block, 1);
        for (int k = 0; k < 3; ++k) {
            aim_u3d_u32(&block, 0); /* default shader, no texture layers */
        }
        aim_u3d_u32(&block, nv);
        aim_u3d_u32(&block, nv); /* static mesh min/max resolution */
        for (int k = 0; k < 3; ++k) {
            aim_u3d_u32(&block, 1000); /* quality factors */
        }
        for (int k = 0; k < 5; ++k) {
            aim_u3d_f32(&block, 1); /* inverse quantization */
        }
        aim_u3d_f32(&block, 0.9);
        aim_u3d_f32(&block, 0.5);
        aim_u3d_f32(&block, 0.985);
        aim_u3d_u32(&block, 0); /* no bones */
        aim_u3d_chain(&file, "AIMMesh", 1, 0xffffff31u, &block);
    }
    decl_size = file.len;
    if (decl_size > UINT32_MAX || positions.len > UINT32_MAX || faces.len > UINT32_MAX ||
        (uint64_t)positions.len + faces.len + 37u > UINT32_MAX) {
        rc = AIM_ERR_RANGE;
        goto done;
    }
    if (nt) {
        block.len = 0;
        aim_u3d_u32(&block, 1);
        aim_u3d_emit_block(&file, 0xffffff15u, &block);
        block.len = 0;
        aim_u3d_str(&block, "AIMMesh");
        aim_u3d_u32(&block, 0);
        aim_u3d_counts(&block, nv, nt);
        if (aim_u3d_reserve(&block, positions.len + faces.len)) {
            memcpy(block.data + block.len, positions.data, positions.len);
            block.len += positions.len;
            memcpy(block.data + block.len, faces.data, faces.len);
            block.len += faces.len;
        }
        aim_u3d_emit_block(&file, 0xffffff3bu, &block);
    }
    if (file.failed || block.failed) {
        rc = file.failed ? file.failed : block.failed;
        goto done;
    }
    for (int k = 0; k < 4; ++k) {
        file.data[20 + k] = (uint8_t)((uint32_t)decl_size >> (8 * k));
    }
    for (int k = 0; k < 8; ++k) {
        file.data[24 + k] = (uint8_t)((uint64_t)file.len >> (8 * k));
    }
    FILE *fp = fopen(out_path, "wb");
    if (!fp) {
        rc = AIM_ERR_IO;
        goto done;
    }
    size_t written = fwrite(file.data, 1, file.len, fp);
    rc = aim_scene_close_output(fp);
    if (written != file.len) {
        rc = AIM_ERR_IO;
    }
done:
    free(block.data);
    free(file.data);
    free(positions.data);
    free(faces.data);
    return rc;
}
