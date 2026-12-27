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

int32_t aim_scene_line_is_dashed(const aim_scene *sc, int32_t i)
{
    return sc && sc->lines && sc->line_laplacian && i >= 0 && i < sc->n_lines &&
           sc->lines[i].kind == AIM_SCENE_LINE_BOND_PATH && sc->line_laplacian[i] > 0.0;
}

/* laplacian: of the density at the critical point of a bond path; NAN for any other line or when it is not known */
static int aim_scene_append_line(aim_scene *sc, int32_t kind, int32_t atom_a, int32_t atom_b,
                                 double level_val, double laplacian, int32_t n_pts, const double *pts_xyz)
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
    double *lap = (double *)realloc(sc->line_laplacian, (size_t)(sc->n_lines + 1) * sizeof(double));
    if (!lap) {
        return 0;
    }
    sc->line_laplacian = lap;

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
    sc->line_laplacian[sc->n_lines] = laplacian;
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

static int32_t aim_scene_add_symmetry_planes(const aim_sym_group *grp, aim_scene *sc);
static int32_t aim_scene_add_basin_sections(
    const aim_ctx *ctx, const aim_wfn *wfn, const aim_cp *cps, int32_t n_cps,
    const aim_sym_group *grp, aim_scene *sc);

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
    free(sc->basin_attractors);
    if (sc->basin_sections) {
        for (int32_t i = 0; i < sc->n_basin_sections; ++i) {
            free(sc->basin_sections[i].owners);
        }
        free(sc->basin_sections);
    }
    free(sc->symmetry_planes);
    free(sc->lone_pair_candidates);
    free(sc->line_laplacian);
    memset(sc, 0, sizeof(*sc));
}

static double aim_scene_dot(const double x[3], const double y[3])
{
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}

/* Display frame for a bent H–X–H geometry, without changing any coordinates. */
AIM_INTERNAL int aim_scene_bent_hydride_axes(const aim_scene *sc, double right[3], double up[3], double origin[3])
{
    if (!sc || sc->n_atoms != 3) {
        return 0;
    }
    const double *center = NULL, *h[2];
    int n_h = 0;
    for (int a = 0; a < 3; ++a) {
        if (sc->atom_Z[a] == 1 && n_h < 2) {
            h[n_h++] = sc->atom_xyz + 3 * a;
        } else if (sc->atom_Z[a] > 1) {
            center = sc->atom_xyz + 3 * a;
        }
    }
    if (!center || n_h != 2) {
        return 0;
    }
    double u[3], v[3];
    for (int j = 0; j < 3; ++j) {
        u[j] = h[1][j] - h[0][j];
        v[j] = center[j] - (0.5 * h[0][j] + 0.5 * h[1][j]);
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
        memcpy(origin, center, 3 * sizeof(double));
    }
    return 1;
}

/* The water-only manual renderers retain their original element check. */
AIM_INTERNAL AIM_MAYBE_UNUSED int aim_scene_water_axes(const aim_scene *sc, double right[3], double up[3], double origin[3])
{
    if (!sc || sc->n_atoms != 3) return 0;
    for (int a = 0; a < 3; ++a)
        if (sc->atom_Z[a] == 8) return aim_scene_bent_hydride_axes(sc, right, up, origin);
    return 0;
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
    if (aim_scene_bent_hydride_axes(sc, u, v, origin)) {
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

typedef struct aim_scene_contour_path_buf {
    int32_t n_pts;
    double *pts_xyz;
} aim_scene_contour_path_buf;

typedef struct aim_scene_contour_level_out {
    aim_scene_contour_path_buf *paths;
    int32_t n_paths;
    int32_t cap_paths;
    int32_t status;
} aim_scene_contour_level_out;

static void aim_scene_contour_level_out_free(aim_scene_contour_level_out *lo)
{
    if (!lo || !lo->paths) return;
    for (int32_t i = 0; i < lo->n_paths; ++i) free(lo->paths[i].pts_xyz);
    free(lo->paths);
    lo->paths = NULL;
    lo->n_paths = lo->cap_paths = 0;
}

static int32_t aim_scene_contour_emit_path(aim_scene_contour_level_out *lo,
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
    if (lo->n_paths == lo->cap_paths) {
        int32_t ncap = lo->cap_paths ? lo->cap_paths * 2 : 16;
        if (ncap < lo->cap_paths || (size_t)ncap > SIZE_MAX / sizeof(*lo->paths)) return AIM_ERR_RANGE;
        aim_scene_contour_path_buf *np =
            (aim_scene_contour_path_buf *)realloc(lo->paths, (size_t)ncap * sizeof(*np));
        if (!np) return AIM_ERR_NOMEM;
        lo->paths = np;
        lo->cap_paths = ncap;
    }
    double *copy = (double *)malloc((size_t)n_pts * 3u * sizeof(double));
    if (!copy) return AIM_ERR_NOMEM;
    memcpy(copy, path_xyz, (size_t)n_pts * 3u * sizeof(double));
    lo->paths[lo->n_paths].n_pts = n_pts;
    lo->paths[lo->n_paths].pts_xyz = copy;
    ++lo->n_paths;
    return AIM_OK;
}

typedef struct aim_scene_contour_job {
    const double *grid;
    const double *org;
    const double *u_ax;
    const double *v_ax;
    const double *axis;
    const double *levels;
    size_t edge_count;
    size_t max_nodes_sz;
    size_t max_segments_sz;
    int32_t max_nodes;
    int32_t max_segments;
    aim_scene_contour_level_out *outs;
} aim_scene_contour_job;

static void aim_scene_contour_level_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    enum { NG = AIM_SCENE_CONTOUR_GRID };
    aim_scene_contour_job *job = (aim_scene_contour_job *)arg;
    for (aim_int il = begin; il < end; ++il) {
        aim_scene_contour_level_out *lo = &job->outs[il];
        const double lv = job->levels[il];
        int32_t *horizontal = (int32_t *)malloc(job->edge_count * sizeof(int32_t));
        int32_t *vertical = (int32_t *)malloc(job->edge_count * sizeof(int32_t));
        aim_scene_contour_node *nodes = (aim_scene_contour_node *)calloc(job->max_nodes_sz, sizeof(*nodes));
        aim_scene_contour_segment *segments = (aim_scene_contour_segment *)malloc(job->max_segments_sz * sizeof(*segments));
        double *path_xyz = (double *)malloc((job->max_segments_sz + 1u) * 3u * sizeof(double));
        if (!horizontal || !vertical || !nodes || !segments || !path_xyz) {
            free(horizontal); free(vertical); free(nodes); free(segments); free(path_xyz);
            lo->status = AIM_ERR_NOMEM;
            continue;
        }
        for (size_t e = 0; e < job->edge_count; ++e) horizontal[e] = vertical[e] = -1;
        int32_t n_nodes = 0, n_segments = 0, rc = AIM_OK;
        for (int iy = 0; iy < NG - 1 && rc == AIM_OK; ++iy) {
            const double y0 = job->axis[iy], y1 = job->axis[iy + 1];
            for (int ix = 0; ix < NG - 1 && rc == AIM_OK; ++ix) {
                const double x0 = job->axis[ix], x1 = job->axis[ix + 1];
                const double f00 = job->grid[(size_t)iy * NG + ix] - lv;
                const double f10 = job->grid[(size_t)iy * NG + ix + 1] - lv;
                const double f11 = job->grid[(size_t)(iy + 1) * NG + ix + 1] - lv;
                const double f01 = job->grid[(size_t)(iy + 1) * NG + ix] - lv;
                int32_t crossing[4] = {-1, -1, -1, -1};
                rc = aim_scene_contour_edge_node(horizontal, (size_t)iy * (NG - 1) + ix,
                    f00, f10, x0, y0, x1, y0, job->org, job->u_ax, job->v_ax, nodes, &n_nodes, job->max_nodes, &crossing[0]);
                if (rc == AIM_OK) rc = aim_scene_contour_edge_node(vertical, (size_t)iy * NG + ix + 1u,
                    f10, f11, x1, y0, x1, y1, job->org, job->u_ax, job->v_ax, nodes, &n_nodes, job->max_nodes, &crossing[1]);
                if (rc == AIM_OK) rc = aim_scene_contour_edge_node(horizontal, (size_t)(iy + 1) * (NG - 1) + ix,
                    f01, f11, x0, y1, x1, y1, job->org, job->u_ax, job->v_ax, nodes, &n_nodes, job->max_nodes, &crossing[2]);
                if (rc == AIM_OK) rc = aim_scene_contour_edge_node(vertical, (size_t)iy * NG + ix,
                    f00, f01, x0, y0, x0, y1, job->org, job->u_ax, job->v_ax, nodes, &n_nodes, job->max_nodes, &crossing[3]);
                if (rc != AIM_OK) break;

                int ncross = 0;
                for (int e = 0; e < 4; ++e) if (crossing[e] >= 0) ++ncross;
                if (ncross == 2) {
                    int32_t a = -1, b = -1;
                    for (int e = 0; e < 4; ++e) if (crossing[e] >= 0) { if (a < 0) a = crossing[e]; else b = crossing[e]; }
                    rc = aim_scene_contour_add_segment(nodes, segments, &n_segments, job->max_segments, a, b);
                } else if (ncross == 4) {
                    /* The normalized bilinear determinant is the asymptotic
                     * decider. Its strict tie rule matches the zero-saddle case. */
                    const double scale = fmax(fmax(fabs(f00), fabs(f10)), fmax(fabs(f11), fabs(f01)));
                    const long double q = ((long double)f00 / scale) * ((long double)f11 / scale) -
                                          ((long double)f10 / scale) * ((long double)f01 / scale);
                    if (q < 0.0L) {
                        rc = aim_scene_contour_add_segment(nodes, segments, &n_segments, job->max_segments,
                                                           crossing[0], crossing[3]);
                        if (rc == AIM_OK) rc = aim_scene_contour_add_segment(nodes, segments, &n_segments,
                                                                             job->max_segments, crossing[1], crossing[2]);
                    } else {
                        rc = aim_scene_contour_add_segment(nodes, segments, &n_segments, job->max_segments,
                                                           crossing[0], crossing[1]);
                        if (rc == AIM_OK) rc = aim_scene_contour_add_segment(nodes, segments, &n_segments,
                                                                             job->max_segments, crossing[2], crossing[3]);
                    }
                } else if (ncross != 0) {
                    rc = AIM_ERR_RANGE;
                }
            }
        }
        if (rc == AIM_OK) {
            for (int32_t n = 0; n < n_nodes && rc == AIM_OK; ++n) {
                if (nodes[n].degree == 1) {
                    rc = aim_scene_contour_emit_path(lo, nodes, segments, n,
                                                     nodes[n].incident[0], path_xyz, job->max_segments + 1);
                }
            }
        }
        for (int32_t s = 0; s < n_segments && rc == AIM_OK; ++s) {
            if (!segments[s].visited) {
                rc = aim_scene_contour_emit_path(lo, nodes, segments, segments[s].node_a,
                                                 s, path_xyz, job->max_segments + 1);
            }
        }
        free(horizontal); free(vertical); free(nodes); free(segments); free(path_xyz);
        lo->status = rc;
    }
}

static int32_t aim_scene_trace_plane_contours(aim_ctx *ctx, aim_scene *sc, const double *grid,
                                              const double org[3], const double u_ax[3], const double v_ax[3],
                                              double span, const double *levels, size_t n_levels)
{
    enum { NG = AIM_SCENE_CONTOUR_GRID };
    const size_t edge_count = (size_t)NG * (size_t)(NG - 1);
    const size_t max_nodes_sz = 2u * edge_count;
    const size_t max_segments_sz = 2u * (size_t)(NG - 1) * (size_t)(NG - 1);
    if (max_nodes_sz > (size_t)INT32_MAX || max_segments_sz > (size_t)INT32_MAX) return AIM_ERR_RANGE;
    if (n_levels == 0) return AIM_OK;
    const double range = 2.0 * span;
    double axis[NG];
    for (int i = 0; i < NG; ++i) axis[i] = -span + (range * (double)i) / (double)(NG - 1);
    aim_scene_contour_level_out *outs = (aim_scene_contour_level_out *)calloc(n_levels, sizeof(*outs));
    if (!outs) return AIM_ERR_NOMEM;
    aim_scene_contour_job job = {
        grid, org, u_ax, v_ax, axis, levels,
        edge_count, max_nodes_sz, max_segments_sz,
        (int32_t)max_nodes_sz, (int32_t)max_segments_sz, outs
    };
    aim_parallel_for(ctx, (aim_int)n_levels, aim_scene_contour_level_worker, &job);
    int32_t rc = AIM_OK;
    for (size_t il = 0; il < n_levels && rc == AIM_OK; ++il) {
        if (outs[il].status != AIM_OK) { rc = outs[il].status; break; }
        for (int32_t p = 0; p < outs[il].n_paths; ++p) {
            if (!aim_scene_append_line(sc, AIM_SCENE_LINE_CONTOUR, -1, -1, levels[il], (double)NAN,
                                       outs[il].paths[p].n_pts, outs[il].paths[p].pts_xyz)) {
                rc = AIM_ERR_NOMEM;
                break;
            }
        }
    }
    for (size_t il = 0; il < n_levels; ++il) aim_scene_contour_level_out_free(&outs[il]);
    free(outs);
    return rc;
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
    if (rc == AIM_OK) rc = aim_scene_trace_plane_contours(ctx, sc, grid, org, u_ax, v_ax, span, levels, n_levels);
    if (rc == AIM_OK && negative_laplacian) {
        for (size_t i = 0; i < n_grid; ++i) {
            if (!isfinite(laplacian_grid[i])) { rc = AIM_ERR_RANGE; break; }
            laplacian_grid[i] = -laplacian_grid[i];
        }
        if (rc == AIM_OK) {
            rc = aim_scene_trace_plane_contours(ctx, negative_laplacian, laplacian_grid, org, u_ax, v_ax, span,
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
    AIM_SCENE_FLOW_RING_AZIMUTH = 12, /* the optional out-of-plane rings (scene.flow_rings) */
    AIM_SCENE_FLOW_MAX_FEATURES = 64, /* exact rays at in-plane bond and ring critical points, per attractor */
    AIM_SCENE_FLOW_MAX_POINTS = 256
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

enum {
    AIM_SCENE_LONE_PAIR_DIRECTIONS = 48,
    AIM_SCENE_LONE_PAIR_RADIAL_SAMPLES = 22
};

static double aim_scene_negative_laplacian_derivative(const double *jet, const int p[3])
{
    return -(jet[AIM_AO_JET_INDEX(p[0] + 2, p[1], p[2])] +
             jet[AIM_AO_JET_INDEX(p[0], p[1] + 2, p[2])] +
             jet[AIM_AO_JET_INDEX(p[0], p[1], p[2] + 2)]);
}

static int32_t aim_scene_negative_laplacian_eval(void *user, const double xyz[3], int32_t order,
                                                  double *scratch, double *value, double grad[3], double hess[9])
{
    (void)scratch;
    const aim_wfn *wfn = (const aim_wfn *)user;
    if (!wfn || !xyz || !value || order < 0 || order > 2) return AIM_ERR_ARG;
    double jet[AIM_AO_JET_NCOMP(4)];
    const int32_t rc = aim_eval_density_jet(wfn, xyz, order + 2, jet, NULL, NULL, NULL);
    if (rc != AIM_OK && rc != AIM_ERR_PRECISION) return rc;
    const int p0[3] = {0, 0, 0};
    *value = aim_scene_negative_laplacian_derivative(jet, p0);
    if (order >= 1) {
        if (!grad) return AIM_ERR_ARG;
        for (int axis = 0; axis < 3; ++axis) {
            int p[3] = {0, 0, 0};
            ++p[axis];
            grad[axis] = aim_scene_negative_laplacian_derivative(jet, p);
        }
    }
    if (order >= 2) {
        if (!hess) return AIM_ERR_ARG;
        for (int i = 0; i < 3; ++i) {
            int pi[3] = {0, 0, 0};
            ++pi[i];
            for (int j = i; j < 3; ++j) {
                int pij[3] = {pi[0], pi[1], pi[2]};
                ++pij[j];
                const double hij = aim_scene_negative_laplacian_derivative(jet, pij);
                hess[3 * i + j] = hess[3 * j + i] = hij;
            }
        }
    }
    return AIM_OK;
}

static int aim_scene_lone_pair_in_bond_direction(const aim_scene *sc, int32_t atom,
                                                  const double xyz[3], double radius)
{
    const double *center = sc->atom_xyz + 3 * atom;
    const double direction[3] = {xyz[0] - center[0], xyz[1] - center[1], xyz[2] - center[2]};
    int has_bond = 0;
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        const aim_scene_polyline *line = &sc->lines[i];
        if (line->kind != AIM_SCENE_LINE_BOND_PATH || (line->atom_a != atom && line->atom_b != atom)) continue;
        const double *points = sc->line_pts_xyz + 3 * line->pt_offset;
        double gap = INFINITY, alignment = 0.0;
        for (int32_t j = 0; j < line->n_pts; ++j) {
            const double *point = points + 3 * j;
            const double distance = aim_scene_dist3(point, center);
            if (!(distance > 0.0) || fabs(distance - radius) >= gap) continue;
            const double bond[3] = {point[0] - center[0], point[1] - center[1], point[2] - center[2]};
            alignment = (direction[0] * bond[0] + direction[1] * bond[1] +
                         direction[2] * bond[2]) / (radius * distance);
            gap = fabs(distance - radius);
        }
        has_bond = 1;
        if (alignment >= 0.85) return 1;
    }
    return !has_bond;
}

static int32_t aim_scene_append_lone_pair(aim_scene *sc, int32_t atom_index, const double xyz[3],
                                           double negative_laplacian)
{
    if (!sc || !xyz || atom_index < 0 || atom_index >= sc->n_atoms || !aim_all_finite(xyz, 3) ||
        !isfinite(negative_laplacian) || !(negative_laplacian > 0.0) ||
        sc->n_lone_pair_candidates == INT32_MAX ||
        (size_t)(sc->n_lone_pair_candidates + 1) > SIZE_MAX / sizeof(*sc->lone_pair_candidates)) {
        return AIM_ERR_RANGE;
    }
    const size_t count = (size_t)sc->n_lone_pair_candidates + 1u;
    aim_scene_lone_pair_candidate *next =
        (aim_scene_lone_pair_candidate *)realloc(sc->lone_pair_candidates, count * sizeof(*next));
    if (!next) return AIM_ERR_NOMEM;
    sc->lone_pair_candidates = next;
    aim_scene_lone_pair_candidate *candidate = &next[sc->n_lone_pair_candidates];
    candidate->atom_index = atom_index;
    memcpy(candidate->xyz, xyz, 3u * sizeof(double));
    candidate->negative_laplacian = negative_laplacian;
    ++sc->n_lone_pair_candidates;
    aim_scene_expand_bounds(sc, xyz);
    return AIM_OK;
}

typedef struct aim_scene_lone_pair_job {
    const aim_wfn *wfn;
    const aim_scene *sc;
    int32_t atom;
    const double *center;
    double rmin;
    double rmax;
    const double *radii;
    const double *xyz;
    const double *lap;
    double **scratches;
    int32_t n_workers;
    int32_t dir_status[AIM_SCENE_LONE_PAIR_DIRECTIONS];
    int32_t dir_valid[AIM_SCENE_LONE_PAIR_DIRECTIONS];
    double dir_radius[AIM_SCENE_LONE_PAIR_DIRECTIONS];
    double dir_value[AIM_SCENE_LONE_PAIR_DIRECTIONS];
    double dir_hit[3 * AIM_SCENE_LONE_PAIR_DIRECTIONS];
} aim_scene_lone_pair_job;

static void aim_scene_lone_pair_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    enum { RADII = AIM_SCENE_LONE_PAIR_RADIAL_SAMPLES };
    aim_scene_lone_pair_job *job = (aim_scene_lone_pair_job *)arg;
    if (!job || tid < 0 || tid >= job->n_workers) return;
    double *scratch = job->scratches[tid];
    aim_density_source source = {
        .eval = aim_scene_negative_laplacian_eval,
        .user = (void *)job->wfn,
        .n_centers = 1,
        .center_xyz = job->center
    };
    for (aim_int direction = begin; direction < end; ++direction) {
        job->dir_status[direction] = AIM_OK;
        job->dir_valid[direction] = 0;
        int radial = RADII - 2;
        for (; radial > 0; --radial) {
            const double *ray = job->lap + direction * RADII;
            if (ray[radial] < -1e-4 && ray[radial] < ray[radial - 1] && ray[radial] < ray[radial + 1]) break;
        }
        if (radial == 0) continue;
        const double *seed = job->xyz + 3 * (direction * RADII + radial);
        const double reach = 0.58 * job->radii[radial];
        double lo[3], hi[3], hit[3];
        for (int axis = 0; axis < 3; ++axis) {
            lo[axis] = seed[axis] - reach;
            hi[axis] = seed[axis] + reach;
        }
        int64_t n_eval = 0;
        int32_t source_status = AIM_OK;
        const int32_t refine = aim_cps_refine_point(&source, 1e-4, lo, hi, seed, scratch,
                                                    hit, &n_eval, &source_status);
        if (refine < 0) {
            job->dir_status[direction] = (source_status < 0) ? source_status : AIM_ERR_CONVERGE;
            continue;
        }
        if (refine != 1) continue;
        const double r = aim_scene_dist3(hit, job->center);
        if (!(r > job->rmin && r < job->rmax) || r < 0.72 * job->radii[radial]) continue;
        int nearest_center = 1;
        for (int32_t other = 0; other < job->sc->n_atoms; ++other) {
            if (other != job->atom && aim_scene_dist3(hit, job->sc->atom_xyz + 3 * other) <= r) {
                nearest_center = 0;
                break;
            }
        }
        if (!nearest_center) continue;
        double L, g[3], H[9], eigenvalues[3];
        const int32_t rc = aim_scene_negative_laplacian_eval((void *)job->wfn, hit, 2, scratch, &L, g, H);
        if (rc != AIM_OK) {
            job->dir_status[direction] = rc;
            continue;
        }
        aim_jacobi_sym(3, H, eigenvalues, NULL);
        if (!(L > 1e-4 && eigenvalues[2] < 1e-8 * eigenvalues[0])) continue;
        job->dir_valid[direction] = 1;
        job->dir_radius[direction] = r;
        job->dir_value[direction] = L;
        memcpy(job->dir_hit + 3 * direction, hit, 3u * sizeof(double));
    }
}

static void aim_scene_search_lone_pairs(aim_ctx *ctx, const aim_wfn *wfn, aim_scene *sc)
{
    enum {
        DIRECTIONS = AIM_SCENE_LONE_PAIR_DIRECTIONS,
        RADII = AIM_SCENE_LONE_PAIR_RADIAL_SAMPLES,
        N_POINTS = DIRECTIONS * RADII
    };
    double xyz[3 * N_POINTS], lap[N_POINTS];
    aim_density_source source = {.eval = aim_scene_negative_laplacian_eval, .user = (void *)wfn, .n_centers = 1};
    double **scratches = NULL;
    int32_t n_workers = ctx ? aim_ctx_num_threads(ctx) : 1;
    if (n_workers < 1) n_workers = 1;
    if (n_workers > DIRECTIONS) n_workers = DIRECTIONS;
    int32_t status = AIM_OK;
    if (!sc) return;
    sc->lone_pair_search_state = AIM_SCENE_LONE_PAIR_NOT_REQUESTED;
    sc->lone_pair_status = AIM_OK;
    sc->n_lone_pair_atoms_searched = 0;
    free(sc->lone_pair_candidates);
    sc->n_lone_pair_candidates = 0;
    sc->lone_pair_candidates = NULL;
    if (!wfn) {
        sc->lone_pair_status = AIM_ERR_ARG;
        sc->lone_pair_search_state = AIM_SCENE_LONE_PAIR_FAILED;
        return;
    }
    int has_bond_paths = 0;
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        if (sc->lines[i].kind == AIM_SCENE_LINE_BOND_PATH) {
            has_bond_paths = 1;
            break;
        }
    }
    if (!has_bond_paths) {
        sc->lone_pair_search_state = AIM_SCENE_LONE_PAIR_NOT_APPLICABLE;
        return;
    }
    scratches = (double **)calloc((size_t)n_workers, sizeof(*scratches));
    if (!scratches) {
        sc->lone_pair_status = AIM_ERR_NOMEM;
        sc->lone_pair_search_state = AIM_SCENE_LONE_PAIR_FAILED;
        return;
    }
    for (int32_t t = 0; t < n_workers; ++t) {
        scratches[t] = aim_cps_scratch_new(&source);
        if (!scratches[t]) {
            for (int32_t j = 0; j < t; ++j) free(scratches[j]);
            free(scratches);
            sc->lone_pair_status = AIM_ERR_NOMEM;
            sc->lone_pair_search_state = AIM_SCENE_LONE_PAIR_FAILED;
            return;
        }
    }
    for (int32_t atom = 0; atom < sc->n_atoms && status == AIM_OK; ++atom) {
        const double *center = sc->atom_xyz + 3 * atom;
        double nearest = INFINITY;
        for (int32_t other = 0; other < sc->n_atoms; ++other) {
            if (other != atom) nearest = fmin(nearest, aim_scene_dist3(center, sc->atom_xyz + 3 * other));
        }
        const double rmin = fmax(0.08, 0.06 * nearest);
        const double rmax = fmin(1.8, 0.75 * nearest);
        if (!(rmax > rmin)) {
            ++sc->n_lone_pair_atoms_searched;
            continue;
        }
        double radii[RADII];
        for (int j = 0; j < RADII; ++j) radii[j] = rmin * pow(rmax / rmin, (double)j / (RADII - 1));
        for (int direction = 0; direction < DIRECTIONS; ++direction) {
            const double z = 1.0 - (2.0 * direction + 1.0) / DIRECTIONS;
            const double rxy = sqrt(1.0 - z * z);
            const double phi = 2.399963229728653 * direction;
            const double u[3] = {rxy * cos(phi), rxy * sin(phi), z};
            for (int radial = 0; radial < RADII; ++radial) {
                for (int axis = 0; axis < 3; ++axis) {
                    xyz[3 * (direction * RADII + radial) + axis] = center[axis] + radii[radial] * u[axis];
                }
            }
        }
        status = aim_eval_density_batch(ctx, wfn, N_POINTS, xyz, 2, 0, NULL, NULL, NULL, lap, NULL, NULL);
        if (status != AIM_OK) break;
        aim_scene_lone_pair_job job;
        memset(&job, 0, sizeof(job));
        job.wfn = wfn;
        job.sc = sc;
        job.atom = atom;
        job.center = center;
        job.rmin = rmin;
        job.rmax = rmax;
        job.radii = radii;
        job.xyz = xyz;
        job.lap = lap;
        job.scratches = scratches;
        job.n_workers = n_workers;
        aim_parallel_for(ctx, DIRECTIONS, aim_scene_lone_pair_worker, &job);
        double radius[DIRECTIONS], value[DIRECTIONS], maxima[3 * DIRECTIONS], outermost = 0.0;
        int count = 0;
        for (int direction = 0; direction < DIRECTIONS; ++direction) {
            if (job.dir_status[direction] != AIM_OK) {
                status = job.dir_status[direction];
                break;
            }
            if (!job.dir_valid[direction]) continue;
            const double *hit = job.dir_hit + 3 * direction;
            int unique = 1;
            for (int k = 0; k < count; ++k) {
                if (aim_scene_dist3(hit, maxima + 3 * k) < 1e-5) { unique = 0; break; }
            }
            if (!unique) continue;
            radius[count] = job.dir_radius[direction];
            value[count] = job.dir_value[direction];
            memcpy(maxima + 3 * count, hit, 3u * sizeof(double));
            ++count;
            outermost = fmax(outermost, radius[count - 1]);
        }
        if (status != AIM_OK) break;
        for (int i = 0; i < count; ++i) {
            const double *point = maxima + 3 * i;
            if (radius[i] < 0.65 * outermost || aim_scene_lone_pair_in_bond_direction(sc, atom, point, radius[i])) continue;
            const int32_t append_status = aim_scene_append_lone_pair(sc, atom, point, value[i]);
            if (append_status != AIM_OK) {
                status = append_status;
                break;
            }
        }
        if (status == AIM_OK) ++sc->n_lone_pair_atoms_searched;
    }
    for (int32_t t = 0; t < n_workers; ++t) free(scratches[t]);
    free(scratches);
    sc->lone_pair_status = status;
    if (status == AIM_OK) {
        sc->lone_pair_search_state = AIM_SCENE_LONE_PAIR_COMPLETED_FINITE_SEARCH;
    } else if (sc->n_lone_pair_atoms_searched > 0 || sc->n_lone_pair_candidates > 0) {
        sc->lone_pair_search_state = AIM_SCENE_LONE_PAIR_PARTIAL;
    } else if (status == AIM_ERR_UNSUPPORTED) {
        sc->lone_pair_search_state = AIM_SCENE_LONE_PAIR_UNSUPPORTED;
    } else {
        sc->lone_pair_search_state = AIM_SCENE_LONE_PAIR_FAILED;
    }
}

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

typedef struct aim_scene_flow_ode_ctx {
    const aim_wfn *wfn;
    const aim_sym_group *grp;
    const int32_t *stabilizer;
    int32_t n_stabilizer;
    double projection_tol;
} aim_scene_flow_ode_ctx;

static int32_t aim_scene_flow_ode_eval(void *user, const double xyz[3], int32_t order,
                                       double *rho_out, double grad_out[3], double hess_out[9])
{
    const aim_scene_flow_ode_ctx *fctx = (const aim_scene_flow_ode_ctx *)user;
    if (!fctx || !fctx->wfn || !xyz || !rho_out) return AIM_ERR_ARG;
    double projected[3], grad_raw[3] = {0.0, 0.0, 0.0}, hess_raw[9] = {0.0};
    aim_scene_project_point(fctx->grp, fctx->stabilizer, fctx->n_stabilizer, xyz, projected);
    int32_t rc = aim_scene_wfn_source_eval((void *)fctx->wfn, projected, order, NULL,
                                           rho_out, order >= 1 ? grad_raw : NULL,
                                           order >= 2 ? hess_raw : NULL);
    if (rc != AIM_OK) return rc;
    if (order >= 1 && grad_out) {
        aim_scene_project_vec(fctx->grp, fctx->stabilizer, fctx->n_stabilizer, grad_raw, grad_out);
    }
    if (order >= 2 && hess_out) {
        double proj[3][3] = {{0.0}};
        if (!fctx->grp || !fctx->stabilizer || fctx->n_stabilizer <= 1) {
            for (int32_t i = 0; i < 3; ++i) proj[i][i] = 1.0;
        } else {
            const double inv_n = 1.0 / (double)fctx->n_stabilizer;
            for (int32_t q = 0; q < fctx->n_stabilizer; ++q) {
                const double *rot = fctx->grp->ops[fctx->stabilizer[q]].R;
                for (int32_t i = 0; i < 3; ++i) {
                    for (int32_t j = 0; j < 3; ++j) proj[i][j] += inv_n * rot[3 * i + j];
                }
            }
        }
        for (int32_t i = 0; i < 3; ++i) {
            for (int32_t j = 0; j < 3; ++j) {
                double value = 0.0;
                for (int32_t a = 0; a < 3; ++a) {
                    for (int32_t b = 0; b < 3; ++b) {
                        value += proj[a][i] * hess_raw[3 * a + b] * proj[b][j];
                    }
                }
                hess_out[3 * i + j] = value;
            }
        }
    }
    return AIM_OK;
}

static int32_t aim_scene_flow_stage_guard(void *user, const double x_start[3], const double x_stage[3])
{
    (void)x_start;
    const aim_scene_flow_ode_ctx *fctx = (const aim_scene_flow_ode_ctx *)user;
    if (!fctx || !x_stage) return 0;
    double projected[3];
    aim_scene_project_point(fctx->grp, fctx->stabilizer, fctx->n_stabilizer, x_stage, projected);
    return aim_scene_dist3(x_stage, projected) <= fctx->projection_tol;
}

static int32_t aim_scene_trace_gradflow(const aim_wfn *wfn, const double start[3],
                                        const aim_sym_group *grp, const int32_t *stabilizer, int32_t n_stabilizer,
                                        double *pts_xyz, int32_t *n_pts_out)
{
    if (!wfn || !start || !pts_xyz || !n_pts_out) return AIM_ERR_ARG;
    *n_pts_out = 0;
    const double scale = 1.0 + fmax(fabs(start[0]), fmax(fabs(start[1]), fabs(start[2])));
    aim_scene_flow_ode_ctx fctx = {
        wfn, grp, stabilizer, n_stabilizer, fmax(128.0 * DBL_EPSILON * scale, 1e-9)
    };
    const aim_ode3_problem prob = {aim_scene_flow_ode_eval, aim_scene_flow_stage_guard, &fctx, -1, 1e-9};
    const aim_ode3_ctrl ctrl = {
        1e-6,
        0.0,
        0.10,
        6e-11,
        0.06,
        0.0,
        0.0,
        3.0,
        4,
        1,
        16,
        1,
        0
    };
    double p[3], rho = 0.0, grad[3] = {0.0, 0.0, 0.0}, gn = 0.0, u[3] = {0.0, 0.0, 0.0};
    aim_scene_project_point(grp, stabilizer, n_stabilizer, start, p);
    int32_t evals = 0;
    int32_t rc = aim_ode3_eval_unit(&prob, p, u, &rho, grad, &gn, &evals);
    if (rc == AIM_ERR_CONVERGE || (rc == AIM_OK && rho <= 1e-4)) return AIM_OK;
    if (rc != AIM_OK) return rc;
    memcpy(pts_xyz, p, 3u * sizeof(double));
    int32_t n_pts = 1;
    double step = 0.025;
    int32_t rejections = 0, rodas_steps_left = 0, rodas_count = 0;
    for (int32_t iter = 1; iter < AIM_SCENE_FLOW_MAX_POINTS; ++iter) {
        if (rho <= 1e-4 || !(gn > prob.grad_floor)) break;
        double next[3] = {p[0], p[1], p[2]};
        double next_rho = rho, next_grad[3] = {grad[0], grad[1], grad[2]}, next_gn = gn;
        double next_u[3] = {u[0], u[1], u[2]}, accepted = 0.0;
        rc = aim_ode3_advance(&prob, &ctrl, p, next, &next_rho, next_grad, &next_gn, next_u,
                              &step, &rejections, &rodas_steps_left, &rodas_count, &evals,
                              &accepted, NULL);
        if (rc == AIM_ERR_CONVERGE) break;
        if (rc != AIM_OK) return rc;
        double projected_next[3];
        aim_scene_project_point(grp, stabilizer, n_stabilizer, next, projected_next);
        memcpy(next, projected_next, sizeof(next));
        rc = aim_scene_flow_ode_eval(&fctx, next, 1, &next_rho, next_grad, NULL);
        if (rc != AIM_OK) return rc;
        next_gn = hypot(hypot(next_grad[0], next_grad[1]), next_grad[2]);
        if (!isfinite(next_gn) || !(next_rho < rho)) break;
        if (next_gn > prob.grad_floor) {
            const double inv_gn = -1.0 / next_gn;
            for (int32_t d = 0; d < 3; ++d) next_u[d] = next_grad[d] * inv_gn;
        }
        memcpy(p, next, sizeof(p));
        rho = next_rho;
        memcpy(grad, next_grad, sizeof(grad));
        gn = next_gn;
        memcpy(u, next_u, sizeof(u));
        memcpy(pts_xyz + 3 * n_pts, p, 3u * sizeof(double));
        ++n_pts;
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

/* The phase of the presentation fan of an attractor: its zero direction in the plane (u, v) of the scene. It is the
 * bisector of the directions to the nearest bond critical points in the plane (all those within a relative 1e-6 of the
 * least distance), so it depends on the density alone and not on whether the run uses the symmetry of the molecule.
 * The set of nearest bond critical points is mapped onto itself by every operation that fixes the attractor, so the
 * bisector lies on every in-plane mirror line of the site: the fan starts on the symmetry element (the two-fold axis
 * of the oxygen in water, the diagonal of a corner of a square). When the bisector vanishes (bonds in balanced
 * directions) the fan starts on the first of them; when no bond lies in the plane it starts on u. */
static double aim_scene_flow_phase(const double center[3], const double u[3], const double v[3],
                                   const aim_cp *cps, int32_t n_cps)
{
    double best = INFINITY;
    for (int32_t i = 0; i < n_cps; ++i) {
        if (cps[i].type != AIM_CP_BOND) continue;
        double d[3];
        for (int k = 0; k < 3; ++k) d[k] = cps[i].xyz[k] - center[k];
        const double du = d[0] * u[0] + d[1] * u[1] + d[2] * u[2];
        const double dv = d[0] * v[0] + d[1] * v[1] + d[2] * v[2];
        const double r = hypot(du, dv);
        if (r > 1e-6 && r < best) best = r;
    }
    if (!isfinite(best)) return 0.0;
    double su = 0.0, sv = 0.0, first = 0.0;
    int have_first = 0;
    for (int32_t i = 0; i < n_cps; ++i) {
        if (cps[i].type != AIM_CP_BOND) continue;
        double d[3];
        for (int k = 0; k < 3; ++k) d[k] = cps[i].xyz[k] - center[k];
        const double du = d[0] * u[0] + d[1] * u[1] + d[2] * u[2];
        const double dv = d[0] * v[0] + d[1] * v[1] + d[2] * v[2];
        const double r = hypot(du, dv);
        if (!(r > 1e-6) || r > best * (1.0 + 1e-6)) continue;
        su += du / r;
        sv += dv / r;
        if (!have_first) { first = atan2(dv, du); have_first = 1; }
    }
    if (hypot(su, sv) > 1e-6) return atan2(sv, su);
    return first;
}

typedef struct aim_scene_gradflow_job {
    const aim_wfn *wfn;
    const aim_scene_flow_source *sources;
    int32_t n_sources;
    const aim_scene_flow_seed *seeds;
    const aim_sym_group *state_grp;
    int have_state_sym;
    const int32_t *rep_indices;
    double *rep_paths;
    int32_t *rep_npts;
    int32_t *rep_status;
} aim_scene_gradflow_job;

static void aim_scene_gradflow_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_scene_gradflow_job *job = (aim_scene_gradflow_job *)arg;
    for (aim_int r = begin; r < end; ++r) {
        const int32_t i = job->rep_indices[r];
        int32_t stabilizer[AIM_SYM_MAX_OPS], n_stabilizer = 0;
        if (job->have_state_sym && job->state_grp->is_linear) {
            const double state_match = job->state_grp->site_tol > 0.0 ? job->state_grp->site_tol : 1e-5;
            const double scale = 1.0 + fmax(fabs(job->seeds[i].xyz[0]),
                                            fmax(fabs(job->seeds[i].xyz[1]), fabs(job->seeds[i].xyz[2])));
            /* A located attractor and its derived pole seed have finite positional error.
             * Allow a sub-nanobohr correction to the certified fixed subspace. */
            const double fixed_tol = fmax(128.0 * DBL_EPSILON * scale, 1e-9);
            for (int32_t g = 0; g < job->state_grp->n_ops && n_stabilizer < AIM_SYM_MAX_OPS; ++g) {
                int32_t image_source = job->seeds[i].source;
                if (aim_scene_flow_source_image(job->state_grp, job->have_state_sym, job->sources, job->n_sources,
                                                job->seeds[i].source, g, state_match, &image_source) != AIM_OK ||
                    image_source != job->seeds[i].source) continue;
                double image_xyz[3];
                aim_sym_apply_point(&job->state_grp->ops[g], job->state_grp->com, job->seeds[i].xyz, image_xyz);
                if (aim_scene_dist3(image_xyz, job->seeds[i].xyz) <= fixed_tol) {
                    stabilizer[n_stabilizer++] = g;
                }
            }
        }
        double *path = job->rep_paths + (size_t)r * 3u * AIM_SCENE_FLOW_MAX_POINTS;
        int32_t n_pts = 0;
        job->rep_status[r] = aim_scene_trace_gradflow(job->wfn, job->seeds[i].xyz, job->state_grp,
                                                      stabilizer, n_stabilizer, path, &n_pts);
        job->rep_npts[r] = n_pts;
    }
}

static int32_t aim_scene_add_gradflow(aim_ctx *ctx, aim_scene *sc, const aim_wfn *wfn,
                                      int32_t n_fan, int32_t rings,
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
    /* The presentation fan: n_fan lines at equal angles in the plane of the scene around every attractor, as in the
     * classical gradient-path figures; scene.flow_rings adds the out-of-plane rings at +-45 degrees and the poles. */
    const int32_t n_directions = n_fan + AIM_SCENE_FLOW_MAX_FEATURES + (rings ? 2 * AIM_SCENE_FLOW_RING_AZIMUTH + 2 : 0);
    size_t source_reps = 0;
    for (int32_t i = 0; i < n_sources; ++i) if (sources[i].rep == i) ++source_reps;
    const size_t max_ops = (size_t)n_seed_ops;
    if (n_fan < 1 || source_reps > SIZE_MAX / (size_t)n_directions ||
        source_reps * (size_t)n_directions > SIZE_MAX / max_ops) {
        free(atom_cp); free(cp_owner); free(atom_cp_dist); free(sources);
        return AIM_ERR_RANGE;
    }
    const size_t max_seeds = source_reps * (size_t)n_directions * max_ops;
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
        const double phase = aim_scene_flow_phase(sources[si].center, u, v, cps, n_cps);
        /* The in-plane angles: the regular fan from the phase (n_fan a multiple of 24, so the multiples of pi/12 from
         * the symmetry element -- 0, 30, 45, 60, 90 degrees -- are all rays), then an exact ray at every ring critical
         * point of the plane that the fan does not already hit. A direction towards a bond critical point of the plane
         * is the bond path itself, which the scene draws; a gradient line started on it ends on the saddle and any
         * rounding sends it to one side or the other, so the fan leaves those directions to the bond path. */
        double feature[AIM_SCENE_FLOW_MAX_FEATURES];
        int32_t n_feature = 0;
        double bond_dir[AIM_SCENE_FLOW_MAX_FEATURES];
        int32_t n_bond_dir = 0;
        for (int32_t c = 0; c < n_cps && n_bond_dir < AIM_SCENE_FLOW_MAX_FEATURES; ++c) {
            if (cps[c].type != AIM_CP_BOND) continue;
            double d[3];
            for (int k = 0; k < 3; ++k) d[k] = cps[c].xyz[k] - sources[si].center[k];
            const double du = d[0] * u[0] + d[1] * u[1] + d[2] * u[2];
            const double dv = d[0] * v[0] + d[1] * v[1] + d[2] * v[2];
            const double dn = d[0] * normal[0] + d[1] * normal[1] + d[2] * normal[2];
            const double r = hypot(du, dv);
            if (!(r > 1e-6) || fabs(dn) > 1e-6 * fmax(1.0, r)) continue;
            bond_dir[n_bond_dir++] = atan2(dv, du);
        }
        for (int32_t c = 0; c < n_cps && n_feature < AIM_SCENE_FLOW_MAX_FEATURES; ++c) {
            if (cps[c].type != AIM_CP_RING) continue;
            double d[3];
            for (int k = 0; k < 3; ++k) d[k] = cps[c].xyz[k] - sources[si].center[k];
            const double du = d[0] * u[0] + d[1] * u[1] + d[2] * u[2];
            const double dv = d[0] * v[0] + d[1] * v[1] + d[2] * v[2];
            const double dn = d[0] * normal[0] + d[1] * normal[1] + d[2] * normal[2];
            const double r = hypot(du, dv);
            if (!(r > 1e-6) || fabs(dn) > 1e-6 * fmax(1.0, r)) continue; /* in the plane only */
            const double ang = atan2(dv, du);
            double off = fmod(ang - phase, 2.0 * pi / (double)n_fan);
            if (off < 0.0) off += 2.0 * pi / (double)n_fan;
            if (off < 1e-6 || 2.0 * pi / (double)n_fan - off < 1e-6) continue; /* already a fan ray */
            int dup = 0;
            for (int32_t f = 0; f < n_feature; ++f) {
                double df = fabs(feature[f] - ang);
                if (df > pi) df = 2.0 * pi - df;
                if (df < 1e-6) { dup = 1; break; }
            }
            if (!dup) feature[n_feature++] = ang;
        }
        for (int32_t ie = 0; ie < (rings ? 3 : 1); ++ie) {
            const double elev = ie == 0 ? 0.0 : (ie == 1 ? -0.78539816339744830962 : 0.78539816339744830962);
            const double ce = cos(elev), se = sin(elev);
            const int32_t n_az = ie == 0 ? n_fan + n_feature : AIM_SCENE_FLOW_RING_AZIMUTH;
            for (int ir = 0; ir < n_az; ++ir) {
                const double az = ie == 0 && ir >= n_fan ? feature[ir - n_fan]
                                : phase + 2.0 * pi * (double)ir / (double)(ie == 0 ? n_fan : n_az);
                if (ie == 0) {
                    int on_bond = 0;
                    for (int32_t b = 0; b < n_bond_dir; ++b) {
                        double db = fabs(remainder(az - bond_dir[b], 2.0 * pi));
                        if (db < 1e-6) { on_bond = 1; break; }
                    }
                    if (on_bond) continue; /* the bond path */
                }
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
        for (int32_t pole = -1; rings && pole <= 1; pole += 2) {
            double start[3];
            for (int k = 0; k < 3; ++k) start[k] = sources[si].center[k] + (double)pole * sources[si].radius * normal[k];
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
    int32_t n_reps = 0;
    for (int32_t i = 0; i < n_seeds; ++i) {
        if (seeds[i].rep == i) ++n_reps;
    }
    int32_t *rep_indices = n_reps > 0 ? (int32_t *)malloc((size_t)n_reps * sizeof(*rep_indices)) : NULL;
    int32_t *rep_npts = n_reps > 0 ? (int32_t *)calloc((size_t)n_reps, sizeof(*rep_npts)) : NULL;
    int32_t *rep_status = n_reps > 0 ? (int32_t *)calloc((size_t)n_reps, sizeof(*rep_status)) : NULL;
    double *rep_paths = NULL;
    if (n_reps > 0 && (size_t)n_reps <= SIZE_MAX / (3u * (size_t)AIM_SCENE_FLOW_MAX_POINTS * sizeof(double))) {
        rep_paths = (double *)malloc((size_t)n_reps * 3u * (size_t)AIM_SCENE_FLOW_MAX_POINTS * sizeof(double));
    }
    int32_t status = AIM_OK;
    if (n_reps > 0 && (!rep_indices || !rep_npts || !rep_status || !rep_paths)) {
        status = AIM_ERR_NOMEM;
    } else if (n_reps > 0) {
        int32_t ri = 0;
        for (int32_t i = 0; i < n_seeds; ++i) {
            if (seeds[i].rep == i) rep_indices[ri++] = i;
        }
        aim_scene_gradflow_job job = {
            wfn, sources, n_sources, seeds, state_grp, have_state_sym,
            rep_indices, rep_paths, rep_npts, rep_status
        };
        aim_parallel_for(ctx, (aim_int)n_reps, aim_scene_gradflow_worker, &job);
        double image_path[3 * AIM_SCENE_FLOW_MAX_POINTS];
        for (int32_t r = 0; r < n_reps; ++r) {
            if (rep_status[r] != AIM_OK) { status = rep_status[r]; break; }
            const int32_t i = rep_indices[r];
            const int32_t n_pts = rep_npts[r];
            if (n_pts < 3) continue;
            const double *path = rep_paths + (size_t)r * 3u * AIM_SCENE_FLOW_MAX_POINTS;
            for (int32_t j = i; j < n_seeds; ++j) {
                if (seeds[j].rep != i) continue;
                const int32_t op_id = seeds[j].rep_op;
                if (op_id == 0 || !have_state_sym) {
                    if (!aim_scene_append_line(sc, AIM_SCENE_LINE_GRAD_FLOW, seeds[j].atom, -1, 0.0, (double)NAN, n_pts, path)) {
                        status = AIM_ERR_NOMEM;
                        break;
                    }
                } else {
                    for (int32_t k = 0; k < n_pts; ++k) {
                        aim_sym_apply_point(&state_grp->ops[op_id], state_grp->com, path + 3 * k, image_path + 3 * k);
                    }
                    if (!aim_scene_append_line(sc, AIM_SCENE_LINE_GRAD_FLOW, seeds[j].atom, -1,
                                               0.0, (double)NAN, n_pts, image_path)) {
                        status = AIM_ERR_NOMEM;
                        break;
                    }
                }
            }
            if (status != AIM_OK) break;
        }
    }
    free(rep_indices);
    free(rep_npts);
    free(rep_status);
    free(rep_paths);
    free(seeds);
    free(atom_cp); free(cp_owner); free(atom_cp_dist); free(sources);
    return status;
}

static int32_t aim_scene_build_with_points(aim_ctx *ctx, const aim_wfn *wfn, const char *title_opt,
                                            uint32_t flags, const aim_cp *cps, int32_t n_cps, aim_scene *out)
{
    if (!wfn || !out || (flags & ~((uint32_t)AIM_SCENE_ALL_WITH_BASINS_AND_SYMMETRY_AND_LONE_PAIRS))) {
        return AIM_ERR_ARG;
    }
    if ((flags & AIM_SCENE_CLASSIC_ALL) == AIM_SCENE_CLASSIC_ALL && ctx &&
        aim_ctx_param_is_set_key(ctx, "scene.layers")) {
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
                          AIM_SCENE_INCLUDE_GRADFLOW | AIM_SCENE_INCLUDE_BASIN_SECTIONS))) {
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
                if (!aim_scene_append_line(out, AIM_SCENE_LINE_BOND_PATH, am, ap, cps[i].rho, cps[i].laplacian, tot,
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
                                                   cps[cp_j].rho, cps[cp_j].laplacian, tot, unfolded)) {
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
        /* a multiple of 24, so that every multiple of pi/12 from the fan's symmetry element is a ray */
        const int32_t n_fan_req = (int32_t)aim_ctx_param_i64_or(ctx, "scene.flow_directions", 72);
        const int32_t n_fan = ((n_fan_req + 23) / 24) * 24;
        const int32_t flow_rings = (int32_t)aim_ctx_param_i64_or(ctx, "scene.flow_rings", 1);
        status = aim_scene_add_gradflow(ctx, out, eval_wfn, n_fan, flow_rings, cps, n_cps,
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

    if (flags & AIM_SCENE_INCLUDE_SYMMETRY_PLANES) {
        status = aim_scene_add_symmetry_planes(have_sc_sym ? &sc_grp : NULL, out);
        if (status != AIM_OK) {
            goto finish_scene;
        }
    }
    if (flags & AIM_SCENE_INCLUDE_BASIN_SECTIONS) {
        status = aim_scene_add_basin_sections(ctx, eval_wfn, cps, n_cps, have_sc_sym ? &sc_grp : NULL, out);
        if (status != AIM_OK) {
            goto finish_scene;
        }
    }
    if (flags & AIM_SCENE_INCLUDE_LONE_PAIRS) {
        aim_scene_search_lone_pairs(ctx, eval_wfn, out);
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

static int aim_scene_has_explicit_cp_search_override(const aim_ctx *ctx)
{
    /* Match context-controlled inputs read by aim_cps_search_ext and aim_cps_seed_thinning. */
    static const char *const keys[] = {
        "cp.rho_floor", "cp.box_margin", "cp.max_rounds", "cp.newton_iters", "cp.step_tol",
        "cp.merge_dist", "cp.krawczyk_halfwidth", "cp.eigen_tol", "cp.max_cps", "cp.seed_thinning"
    };
    for (size_t i = 0; i < sizeof(keys) / sizeof(keys[0]); ++i) {
        if (aim_ctx_param_is_set_key(ctx, keys[i])) return 1;
    }
    return 0;
}

static void *aim_scene_dup_buf(const void *src, size_t nbytes)
{
    if (!src || nbytes == 0) return NULL;
    void *copy = malloc(nbytes);
    if (copy) memcpy(copy, src, nbytes);
    return copy;
}

static int32_t aim_scene_clone_with_flow_rings(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_scene *src, uint32_t flags,
    int32_t flow_rings, aim_scene *dst)
{
    if (!wfn || !src || !dst) return AIM_ERR_ARG;
    memset(dst, 0, sizeof(*dst));
    memcpy(dst->title, src->title, sizeof(dst->title));
    dst->eval_mode = src->eval_mode;
    dst->n_atoms = src->n_atoms;
    dst->n_cps = src->n_cps;
    dst->n_meshes = src->n_meshes;
    dst->n_basin_attractors = src->n_basin_attractors;
    dst->n_basin_sections = src->n_basin_sections;
    dst->symmetry_operations = src->symmetry_operations;
    memcpy(dst->symmetry_group, src->symmetry_group, sizeof(dst->symmetry_group));
    dst->lone_pair_search_state = src->lone_pair_search_state;
    dst->lone_pair_status = src->lone_pair_status;
    dst->n_lone_pair_atoms_searched = src->n_lone_pair_atoms_searched;
    dst->n_lone_pair_candidates = src->n_lone_pair_candidates;

    int32_t status = AIM_OK;
    if (src->n_atoms > 0) {
        dst->atom_Z = (double *)aim_scene_dup_buf(src->atom_Z, (size_t)src->n_atoms * sizeof(*dst->atom_Z));
        dst->atom_xyz = (double *)aim_scene_dup_buf(src->atom_xyz, (size_t)src->n_atoms * 3u * sizeof(*dst->atom_xyz));
        if (!dst->atom_Z || !dst->atom_xyz) status = AIM_ERR_NOMEM;
    }
    if (status == AIM_OK && src->n_cps > 0) {
        dst->cps = (aim_scene_cp *)aim_scene_dup_buf(src->cps, (size_t)src->n_cps * sizeof(*dst->cps));
        if (!dst->cps) status = AIM_ERR_NOMEM;
    }
    if (status == AIM_OK && src->n_meshes > 0) {
        dst->meshes = (aim_scene_mesh *)calloc((size_t)src->n_meshes, sizeof(*dst->meshes));
        if (!dst->meshes) {
            status = AIM_ERR_NOMEM;
        } else {
            for (int32_t m = 0; m < src->n_meshes; ++m) {
                dst->meshes[m].atom_a = src->meshes[m].atom_a;
                dst->meshes[m].atom_b = src->meshes[m].atom_b;
                dst->meshes[m].bcp_index = src->meshes[m].bcp_index;
                dst->meshes[m].n_verts = src->meshes[m].n_verts;
                dst->meshes[m].n_tris = src->meshes[m].n_tris;
                if (src->meshes[m].n_verts > 0) {
                    dst->meshes[m].verts_xyz = (double *)aim_scene_dup_buf(
                        src->meshes[m].verts_xyz, (size_t)src->meshes[m].n_verts * 3u * sizeof(double));
                    if (!dst->meshes[m].verts_xyz) { status = AIM_ERR_NOMEM; break; }
                }
                if (src->meshes[m].n_tris > 0) {
                    dst->meshes[m].tris_idx = (int32_t *)aim_scene_dup_buf(
                        src->meshes[m].tris_idx, (size_t)src->meshes[m].n_tris * 3u * sizeof(int32_t));
                    if (!dst->meshes[m].tris_idx) { status = AIM_ERR_NOMEM; break; }
                }
            }
        }
    }
    if (status == AIM_OK && src->n_basin_attractors > 0) {
        dst->basin_attractors = (aim_scene_basin_attractor *)aim_scene_dup_buf(
            src->basin_attractors, (size_t)src->n_basin_attractors * sizeof(*dst->basin_attractors));
        if (!dst->basin_attractors) status = AIM_ERR_NOMEM;
    }
    if (status == AIM_OK && src->n_basin_sections > 0) {
        dst->basin_sections = (aim_scene_basin_section *)calloc((size_t)src->n_basin_sections, sizeof(*dst->basin_sections));
        if (!dst->basin_sections) {
            status = AIM_ERR_NOMEM;
        } else {
            for (int32_t s = 0; s < src->n_basin_sections; ++s) {
                dst->basin_sections[s] = src->basin_sections[s];
                dst->basin_sections[s].owners = NULL;
                size_t n_own = (size_t)src->basin_sections[s].columns * (size_t)src->basin_sections[s].rows;
                if (src->basin_sections[s].owners && n_own > 0) {
                    dst->basin_sections[s].owners = (int32_t *)aim_scene_dup_buf(
                        src->basin_sections[s].owners, n_own * sizeof(int32_t));
                    if (!dst->basin_sections[s].owners) { status = AIM_ERR_NOMEM; break; }
                }
            }
        }
    }
    if (status == AIM_OK && src->n_lone_pair_candidates > 0) {
        dst->lone_pair_candidates = (aim_scene_lone_pair_candidate *)aim_scene_dup_buf(
            src->lone_pair_candidates, (size_t)src->n_lone_pair_candidates * sizeof(*dst->lone_pair_candidates));
        if (!dst->lone_pair_candidates) status = AIM_ERR_NOMEM;
    }
    if (status != AIM_OK) {
        aim_scene_free(dst);
        return status;
    }

    dst->bounds_min[0] = dst->bounds_min[1] = dst->bounds_min[2] = DBL_MAX;
    dst->bounds_max[0] = dst->bounds_max[1] = dst->bounds_max[2] = -DBL_MAX;
    for (int32_t a = 0; a < dst->n_atoms; ++a) aim_scene_expand_bounds(dst, dst->atom_xyz + 3 * a);
    for (int32_t i = 0; i < dst->n_cps; ++i) aim_scene_expand_bounds(dst, dst->cps[i].xyz);
    for (int32_t i = 0; i < src->n_lines; ++i) {
        const aim_scene_polyline *l = &src->lines[i];
        if (l->kind != AIM_SCENE_LINE_BOND_PATH) continue;
        if (!aim_scene_append_line(dst, l->kind, l->atom_a, l->atom_b, l->level_val,
                                   src->line_laplacian ? src->line_laplacian[i] : (double)NAN, l->n_pts, src->line_pts_xyz + 3 * (size_t)l->pt_offset)) {
            aim_scene_free(dst);
            return AIM_ERR_NOMEM;
        }
    }
    aim_sym_group sc_grp, flow_seed_grp;
    memset(&sc_grp, 0, sizeof(sc_grp));
    memset(&flow_seed_grp, 0, sizeof(flow_seed_grp));
    int have_sc_sym = (aim_sym_get_wfn(ctx, wfn, &sc_grp) == AIM_OK && sc_grp.n_ops > 1);
    if ((flags & AIM_SCENE_INCLUDE_GRADFLOW) && dst->n_atoms > 0) {
        aim_cp *cps = dst->n_cps > 0 ? (aim_cp *)calloc((size_t)dst->n_cps, sizeof(*cps)) : NULL;
        if (dst->n_cps > 0 && !cps) {
            status = AIM_ERR_NOMEM;
        } else {
            for (int32_t i = 0; i < dst->n_cps; ++i) {
                cps[i].signature = dst->cps[i].signature;
                cps[i].rank = dst->cps[i].rank;
                cps[i].rho = dst->cps[i].rho;
                memcpy(cps[i].xyz, dst->cps[i].xyz, 3u * sizeof(double));
                cps[i].type = dst->cps[i].signature == -3 ? AIM_CP_ATTRACTOR
                            : dst->cps[i].signature == -1 ? AIM_CP_BOND
                            : dst->cps[i].signature == 1  ? AIM_CP_RING : AIM_CP_CAGE;
            }
            aim_sym_tols flow_tols;
            status = aim_sym_tolerances(ctx, wfn->scf_conv, &flow_tols);
            if (status == AIM_OK) {
                status = aim_sym_detect_atoms(wfn->atomic_Z, wfn->nuclear_zeta,
                                              wfn->ext_efield, wfn->ext_bfield,
                                              dst->n_atoms, dst->atom_xyz, flow_tols.geom_tol,
                                              flow_tols.state_tol, &flow_seed_grp);
            }
            if (status == AIM_OK) {
                const int have_flow_seed_sym = flow_seed_grp.n_ops > 1;
                const int32_t n_fan_req = (int32_t)aim_ctx_param_i64_or(ctx, "scene.flow_directions", 72);
                const int32_t n_fan = ((n_fan_req + 23) / 24) * 24;
                status = aim_scene_add_gradflow(ctx, dst, wfn, n_fan, flow_rings, cps, dst->n_cps,
                                                &sc_grp, have_sc_sym, &flow_seed_grp, have_flow_seed_sym);
            }
        }
        free(cps);
    }
    if (status == AIM_OK) {
        for (int32_t m = 0; m < dst->n_meshes; ++m) {
            for (int32_t v = 0; v < dst->meshes[m].n_verts; ++v) {
                aim_scene_expand_bounds(dst, dst->meshes[m].verts_xyz + 3 * (size_t)v);
            }
        }
        for (int32_t i = 0; i < src->n_lines; ++i) {
            const aim_scene_polyline *l = &src->lines[i];
            if (l->kind != AIM_SCENE_LINE_CONTOUR) continue;
            if (!aim_scene_append_line(dst, l->kind, l->atom_a, l->atom_b, l->level_val,
                                       (double)NAN, l->n_pts, src->line_pts_xyz + 3 * (size_t)l->pt_offset)) {
                status = AIM_ERR_NOMEM;
                break;
            }
        }
    }
    if (status == AIM_OK && (flags & AIM_SCENE_INCLUDE_SYMMETRY_PLANES)) {
        status = aim_scene_add_symmetry_planes(have_sc_sym ? &sc_grp : NULL, dst);
    }
    if (status == AIM_OK) {
        for (int32_t s = 0; s < dst->n_basin_sections; ++s) {
            const aim_scene_basin_section *sec = &dst->basin_sections[s];
            for (int corner = 0; corner < 4; ++corner) {
                const double su = (corner == 0 || corner == 3) ? sec->u_min : sec->u_max;
                const double sv = (corner == 0 || corner == 1) ? sec->v_min : sec->v_max;
                double pt[3];
                for (int k = 0; k < 3; ++k) pt[k] = sec->origin[k] + su * sec->u[k] + sv * sec->v[k];
                aim_scene_expand_bounds(dst, pt);
            }
        }
        for (int32_t i = 0; i < dst->n_lone_pair_candidates; ++i) {
            aim_scene_expand_bounds(dst, dst->lone_pair_candidates[i].xyz);
        }
        if (dst->bounds_min[0] > dst->bounds_max[0]) {
            dst->bounds_min[0] = dst->bounds_min[1] = dst->bounds_min[2] = -2.0;
            dst->bounds_max[0] = dst->bounds_max[1] = dst->bounds_max[2] = 2.0;
        }
    }
    aim_sym_group_free(&sc_grp);
    aim_sym_group_free(&flow_seed_grp);
    if (status != AIM_OK) aim_scene_free(dst);
    return status;
}

int32_t aim_scene_build(aim_ctx *ctx, const aim_wfn *wfn, const char *title_opt, uint32_t flags, aim_scene *out)
{
    if (!wfn || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (ctx && ctx->scene_reuse_base) {
        const int32_t rings = (int32_t)aim_ctx_param_i64_or(ctx, "scene.flow_rings", 1);
        return aim_scene_clone_with_flow_rings(ctx, wfn, ctx->scene_reuse_base, flags, rings, out);
    }
    const char *h5_spec = ctx ? ctx->scene_saved_topology_spec : NULL;
    if (!h5_spec || !*h5_spec) return aim_scene_build_with_points(ctx, wfn, title_opt, flags, NULL, 0, out);
    /* The saved H5 report does not bind these search settings. Honor an explicit search request by searching again. */
    if (aim_scene_has_explicit_cp_search_override(ctx))
        return aim_scene_build_with_points(ctx, wfn, title_opt, flags, NULL, 0, out);

    const int32_t scene_eval_mode = ctx ? aim_ctx_df_mode(ctx) : AIM_DF_MODE_EXACT;
    const int scene_is_df_only = scene_eval_mode == AIM_DF_MODE_ONLY;
    aim_cp *saved_cps = NULL;
    int32_t n_saved_cps = 0, have_saved_cps = 0, stored_eval_mode = -1, saved_pauli_2c = 0;
    int32_t rc = aim_h5_read_completed_scene_topology(
        h5_spec, &saved_cps, &n_saved_cps, &have_saved_cps, &stored_eval_mode, &saved_pauli_2c);
    if (rc != AIM_OK) {
        free(saved_cps);
        /* Cartoon scenes may run a fresh search of the cached approximate
         * density even when its previous topology report was incomplete.
         * Never reuse the refused saved points or change the exact-mode gate. */
        if (rc == AIM_ERR_CONVERGE && scene_is_df_only && stored_eval_mode == AIM_DF_MODE_ONLY)
            return aim_scene_build_with_points(ctx, wfn, title_opt, flags, NULL, 0, out);
        return rc;
    }
    if (!have_saved_cps) return aim_scene_build_with_points(ctx, wfn, title_opt, flags, NULL, 0, out);

    const int saved_is_df_only = stored_eval_mode == AIM_DF_MODE_ONLY;
    if (stored_eval_mode < AIM_DF_MODE_POLISH || stored_eval_mode > AIM_DF_MODE_ONLY ||
        saved_is_df_only != scene_is_df_only ||
        (saved_is_df_only && ctx && aim_ctx_has_df_options(ctx)) ||
        saved_pauli_2c != (wfn->wfx_is_spinor != 0)) {
        free(saved_cps);
        return aim_scene_build_with_points(ctx, wfn, title_opt, flags, NULL, 0, out);
    }

    rc = aim_scene_build_with_points(ctx, wfn, title_opt, flags, saved_cps, n_saved_cps, out);
    free(saved_cps);
    return rc;
}

/* A scene from what a completed project stores, with no evaluation of its density: the nuclei of /geometry, the critical
 * points of /aim/topology and the bond paths of /aim/debug/traced_paths (the two ascending branches of each bond critical
 * point, joined at the saddle). It is the scene of a project whose density aim_scene_build cannot evaluate, such as a
 * four-component J0 project; the layers that need the density (gradient flow, interatomic surfaces, contours, basin
 * sections, symmetry planes, lone pairs) are not stored and are refused. */
int32_t aim_scene_build_stored(const char *h5_path, const char *title_opt, uint32_t flags, aim_scene *out)
{
    const uint32_t stored = (uint32_t)AIM_SCENE_INCLUDE_CPS | (uint32_t)AIM_SCENE_INCLUDE_BONDS;
    if (!h5_path || !*h5_path || !out || (flags & ~((uint32_t)AIM_SCENE_ALL_WITH_BASINS_AND_SYMMETRY_AND_LONE_PAIRS)))
        return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (flags & ~stored) return AIM_ERR_UNSUPPORTED;
    const char *title = title_opt && *title_opt ? title_opt : "AIM Molecular Graph";
    if (!aim_scene_utf8(title)) return AIM_ERR_ARG;
    size_t len = strlen(title);
    if (len >= sizeof(out->title)) {
        len = sizeof(out->title) - 1;
        while (((unsigned char)title[len] & 0xc0u) == 0x80u) --len;
    }
    memcpy(out->title, title, len);
    out->bounds_min[0] = out->bounds_min[1] = out->bounds_min[2] = DBL_MAX;
    out->bounds_max[0] = out->bounds_max[1] = out->bounds_max[2] = -DBL_MAX;
    out->eval_mode = AIM_DF_MODE_EXACT;

    int32_t rc = aim_h5_read_project_nuclei(h5_path, &out->n_atoms, &out->atom_Z, &out->atom_xyz);
    if (rc != AIM_OK) {
        aim_scene_free(out);
        return rc;
    }
    for (int32_t a = 0; a < out->n_atoms; ++a) aim_scene_expand_bounds(out, out->atom_xyz + 3 * a);

    int32_t n_cps = 0;
    aim_cp *cps = NULL;
    rc = aim_h5_read_topology(h5_path, &n_cps, 0, NULL, NULL);
    if (rc == AIM_OK && n_cps <= 0) rc = AIM_ERR_UNSUPPORTED;
    if (rc == AIM_OK) {
        cps = (aim_cp *)calloc((size_t)n_cps, sizeof(*cps));
        int32_t n_read = 0;
        rc = cps ? aim_h5_read_topology(h5_path, &n_read, n_cps, cps, NULL) : AIM_ERR_NOMEM;
        if (rc == AIM_OK && n_read != n_cps) rc = AIM_ERR_PARSE;
    }
    if (rc == AIM_OK && (flags & AIM_SCENE_INCLUDE_CPS)) {
        out->cps = (aim_scene_cp *)calloc((size_t)n_cps, sizeof(aim_scene_cp));
        if (!out->cps) rc = AIM_ERR_NOMEM;
        for (int32_t i = 0; rc == AIM_OK && i < n_cps; ++i) {
            out->cps[i].signature = cps[i].signature;
            out->cps[i].rank = cps[i].rank;
            memcpy(out->cps[i].xyz, cps[i].xyz, 3u * sizeof(double));
            out->cps[i].rho = cps[i].rho;
            snprintf(out->cps[i].label, sizeof(out->cps[i].label), "%s", aim_cp_signature_label(cps[i].signature));
            aim_scene_expand_bounds(out, cps[i].xyz);
        }
        if (rc == AIM_OK) out->n_cps = n_cps;
    }

    aim_h5_traced_path_meta *meta = NULL;
    double *pts = NULL, *joined = NULL;
    if (rc == AIM_OK && (flags & AIM_SCENE_INCLUDE_BONDS)) {
        int32_t n_paths = 0, total = 0;
        rc = aim_h5_read_traced_paths(h5_path, &n_paths, &total, 0, NULL, 0, NULL, NULL, NULL);
        if (rc == AIM_OK && (n_paths <= 0 || total <= 0)) rc = AIM_ERR_UNSUPPORTED;
        if (rc == AIM_OK) {
            meta = (aim_h5_traced_path_meta *)calloc((size_t)n_paths, sizeof(*meta));
            pts = (double *)calloc(3u * (size_t)total, sizeof(double));
            joined = (double *)calloc(3u * (size_t)total, sizeof(double));
            int32_t n_read = 0, total_read = 0;
            rc = (meta && pts && joined)
                ? aim_h5_read_traced_paths(h5_path, &n_read, &total_read, n_paths, meta, (size_t)total, pts, NULL, NULL)
                : AIM_ERR_NOMEM;
            if (rc == AIM_OK && (n_read != n_paths || total_read != total)) rc = AIM_ERR_PARSE;
        }
        for (int32_t m = 0; rc == AIM_OK && m < n_paths; ++m) {
            const aim_h5_traced_path_meta *lo = &meta[m];
            if (lo->path_kind != AIM_H5_PATH_BOND_BRANCH || lo->branch_sign != -1) continue;
            const aim_h5_traced_path_meta *hi = NULL;
            for (int32_t k = 0; k < n_paths; ++k) {
                if (meta[k].path_kind == AIM_H5_PATH_BOND_BRANCH && meta[k].branch_sign == 1 &&
                    meta[k].source_cp_index == lo->source_cp_index) { hi = &meta[k]; break; }
            }
            if (!hi) continue;
            if (lo->n_points < 1 || hi->n_points < 1 || lo->point_offset < 0 || hi->point_offset < 0 ||
                lo->n_points > total - lo->point_offset || hi->n_points > total - hi->point_offset) {
                rc = AIM_ERR_PARSE;
                break;
            }
            /* The descending half is reversed so that the line runs from one attractor through the saddle to the other;
             * both halves start at the saddle, which is kept once. */
            int32_t tot = 0;
            for (int32_t k = lo->n_points - 1; k >= 0; --k, ++tot)
                memcpy(joined + 3 * tot, pts + 3 * ((size_t)lo->point_offset + (size_t)k), 3u * sizeof(double));
            const double *h0 = pts + 3 * (size_t)hi->point_offset;
            const double *l0 = pts + 3 * (size_t)lo->point_offset;
            const int32_t skip = (h0[0] == l0[0] && h0[1] == l0[1] && h0[2] == l0[2]) ? 1 : 0;
            for (int32_t k = skip; k < hi->n_points; ++k, ++tot)
                memcpy(joined + 3 * tot, pts + 3 * ((size_t)hi->point_offset + (size_t)k), 3u * sizeof(double));
            const int32_t s = lo->source_cp_index;
            const double level = (s >= 0 && s < n_cps) ? cps[s].rho : 0.0;
            if (tot >= 2 && !aim_scene_append_line(out, AIM_SCENE_LINE_BOND_PATH, lo->terminus_atom_index,
                                                   hi->terminus_atom_index, level,
                                                   (s >= 0 && s < n_cps) ? cps[s].laplacian : (double)NAN, tot, joined))
                rc = AIM_ERR_NOMEM;
        }
    }
    free(meta);
    free(pts);
    free(joined);
    free(cps);
    if (rc != AIM_OK) aim_scene_free(out);
    return rc;
}

static int aim_scene_normalize(double v[3])
{
    const double n = hypot(hypot(v[0], v[1]), v[2]);
    if (!(n > 0.0) || !isfinite(n)) return 0;
    for (int i = 0; i < 3; ++i) v[i] /= n;
    return 1;
}

static double aim_scene_distance3(const double a[3], const double b[3])
{
    return hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]);
}

static double aim_scene_scene_radius(const aim_scene *sc, const double origin[3])
{
    double radius = 0.0;
#define AIM_SCENE_RADIUS_SCAN(POINTS, COUNT) \
    do { \
        for (int32_t i_ = 0; i_ < (COUNT); ++i_) { \
            const double r_ = aim_scene_distance3((POINTS) + 3 * (size_t)i_, origin); \
            if (isfinite(r_) && r_ > radius) radius = r_; \
        } \
    } while (0)
    AIM_SCENE_RADIUS_SCAN(sc->atom_xyz, sc->n_atoms);
    AIM_SCENE_RADIUS_SCAN(sc->line_pts_xyz, sc->total_line_pts);
    for (int32_t i = 0; i < sc->n_cps; ++i) {
        const double r = aim_scene_distance3(sc->cps[i].xyz, origin);
        if (isfinite(r) && r > radius) radius = r;
    }
    for (int32_t i = 0; i < sc->n_meshes; ++i) {
        AIM_SCENE_RADIUS_SCAN(sc->meshes[i].verts_xyz, sc->meshes[i].n_verts);
    }
#undef AIM_SCENE_RADIUS_SCAN
    return fmax(4.0, radius + 2.0);
}

static int aim_scene_reflection_normal(const aim_sym_op *op, double normal[3], double tol)
{
    if (!op || !op->is_mirror || !isfinite(op->det) || fabs(op->det + 1.0) > 1e-6 ||
        !aim_all_finite(op->R, 9)) return 0;
    memcpy(normal, op->mirror_n, 3 * sizeof(double));
    if (!aim_scene_normalize(normal)) return 0;
    double worst = 0.0;
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
            const double expected = (i == j ? 1.0 : 0.0) - 2.0 * normal[i] * normal[j];
            const double d = fabs(op->R[3 * i + j] - expected);
            if (d > worst) worst = d;
        }
    }
    if (worst > tol) return 0;
    for (int i = 0; i < 3; ++i) {
        if (fabs(normal[i]) <= 1e-12) continue;
        if (normal[i] < 0.0) for (int j = 0; j < 3; ++j) normal[j] = -normal[j];
        break;
    }
    return 1;
}

static int aim_scene_same_plane_normal(const double a[3], const double b[3])
{
    const double dot = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    return fabs(dot) >= 1.0 - 1e-7;
}

static void aim_scene_symmetry_plane_frame(
    const double origin[3], const double normal[3], double halfspan, aim_scene_symmetry_plane *plane)
{
    double ref[3] = {1.0, 0.0, 0.0};
    if (fabs(normal[0]) > 0.8) {
        ref[0] = 0.0;
        ref[1] = 1.0;
    }
    double u[3] = {normal[1] * ref[2] - normal[2] * ref[1],
                   normal[2] * ref[0] - normal[0] * ref[2],
                   normal[0] * ref[1] - normal[1] * ref[0]};
    (void)aim_scene_normalize(u);
    double v[3] = {normal[1] * u[2] - normal[2] * u[1],
                   normal[2] * u[0] - normal[0] * u[2],
                   normal[0] * u[1] - normal[1] * u[0]};
    const double signs[4][2] = {{-1.0, -1.0}, {1.0, -1.0}, {1.0, 1.0}, {-1.0, 1.0}};
    memcpy(plane->origin, origin, 3 * sizeof(double));
    memcpy(plane->normal, normal, 3 * sizeof(double));
    for (int c = 0; c < 4; ++c) {
        for (int k = 0; k < 3; ++k) {
            plane->vertices_xyz[3 * c + k] = origin[k] + halfspan * (signs[c][0] * u[k] + signs[c][1] * v[k]);
        }
    }
}

static int32_t aim_scene_add_symmetry_planes(const aim_sym_group *grp, aim_scene *sc)
{
    if (!grp || grp->n_ops <= 1 || !grp->ops || !sc || !aim_all_finite(grp->com, 3)) return AIM_OK;
    if (grp->n_ops > INT32_MAX - 1 || (size_t)(grp->n_ops + 1) > SIZE_MAX / sizeof(aim_scene_symmetry_plane)) {
        return AIM_ERR_RANGE;
    }
    aim_scene_symmetry_plane *planes = calloc((size_t)grp->n_ops + 1u, sizeof(*planes));
    if (!planes) return AIM_ERR_NOMEM;
    const double halfspan = aim_scene_scene_radius(sc, grp->com);
    const double op_tol = fmax(1e-8, 4.0 * (grp->op_tol > 0.0 ? grp->op_tol : 1e-5));
    int32_t n_planes = 0;
    for (int32_t g = 0; g < grp->n_ops; ++g) {
        double normal[3];
        if (!aim_scene_reflection_normal(&grp->ops[g], normal, op_tol)) continue;
        int duplicate = 0;
        for (int32_t p = 0; p < n_planes; ++p) {
            if (aim_scene_same_plane_normal(planes[p].normal, normal)) {
                duplicate = 1;
                break;
            }
        }
        if (duplicate) continue;
        aim_scene_symmetry_plane *plane = &planes[n_planes];
        plane->operation_index = g;
        snprintf(plane->label, sizeof(plane->label), "certified reflection plane %d", (int)(n_planes + 1));
        aim_scene_symmetry_plane_frame(grp->com, normal, halfspan, plane);
        ++n_planes;
    }

    if (grp->is_axial_exact && grp->is_linear && aim_all_finite(grp->linear_dir, 3)) {
        double axis[3] = {grp->linear_dir[0], grp->linear_dir[1], grp->linear_dir[2]};
        if (aim_scene_normalize(axis)) {
            double ref[3] = {1.0, 0.0, 0.0};
            if (fabs(axis[0]) > 0.8) {
                ref[0] = 0.0;
                ref[1] = 1.0;
            }
            double normal[3] = {axis[1] * ref[2] - axis[2] * ref[1],
                                axis[2] * ref[0] - axis[0] * ref[2],
                                axis[0] * ref[1] - axis[1] * ref[0]};
            if (aim_scene_normalize(normal)) {
                int duplicate = 0;
                for (int32_t p = 0; p < n_planes; ++p) {
                    if (aim_scene_same_plane_normal(planes[p].normal, normal)) {
                        duplicate = 1;
                        break;
                    }
                }
                if (!duplicate) {
                    aim_scene_symmetry_plane *plane = &planes[n_planes++];
                    plane->operation_index = -1;
                    plane->axial_family_representative = 1;
                    snprintf(plane->label, sizeof(plane->label), "representative meridional plane of the continuous axial family");
                    aim_scene_symmetry_plane_frame(grp->com, normal, halfspan, plane);
                }
            }
        }
    }
    if (n_planes == 0) {
        free(planes);
        return AIM_OK;
    }
    sc->symmetry_operations = grp->n_ops;
    snprintf(sc->symmetry_group, sizeof(sc->symmetry_group), "%.*s",
             (int)sizeof(sc->symmetry_group) - 1, grp->schoenflies);
    sc->n_symmetry_planes = n_planes;
    sc->symmetry_planes = planes;
    for (int32_t p = 0; p < n_planes; ++p) {
        for (int32_t v = 0; v < 4; ++v) aim_scene_expand_bounds(sc, planes[p].vertices_xyz + 3 * v);
    }
    return AIM_OK;
}

typedef struct aim_scene_basin_density_ctx {
    const aim_wfn *wfn;
} aim_scene_basin_density_ctx;

static void aim_scene_basin_log_density(
    const void *user, const double xyz[3], double *scratch, double *ln_rho, double grad[3])
{
    const aim_scene_basin_density_ctx *ctx = (const aim_scene_basin_density_ctx *)user;
    double rho = NAN, g[3] = {NAN, NAN, NAN};
    aim_eval_density_point_buf(ctx->wfn, xyz, 1, scratch, &rho, g, NULL, NULL, NULL, NULL);
    if (!(rho > 1e-280) || !isfinite(rho) || !aim_all_finite(g, 3)) {
        *ln_rho = log(1e-300);
        grad[0] = grad[1] = grad[2] = 0.0;
        return;
    }
    *ln_rho = log(rho);
    for (int i = 0; i < 3; ++i) grad[i] = g[i] / rho;
}

static int32_t aim_scene_basin_log_hessian(const void *user, const double xyz[3], double *scratch, double hessian[9])
{
    const aim_scene_basin_density_ctx *ctx = (const aim_scene_basin_density_ctx *)user;
    double rho = NAN, grad[3] = {NAN, NAN, NAN}, hess[9] = {0.0};
    aim_eval_density_point_buf(ctx->wfn, xyz, 2, scratch, &rho, grad, hess, NULL, NULL, NULL);
    if (!(rho > 1e-280) || !isfinite(rho) || !aim_all_finite(grad, 3) || !aim_all_finite(hess, 9)) return AIM_ERR_RANGE;
    for (int i = 0; i < 3; ++i) {
        const double gi = grad[i] / rho;
        for (int j = 0; j < 3; ++j) hessian[3 * i + j] = hess[3 * i + j] / rho - gi * (grad[j] / rho);
    }
    return aim_all_finite(hessian, 9) ? AIM_OK : AIM_ERR_RANGE;
}

static void aim_scene_basin_verify_atom_map(
    const aim_sym_group *grp, int32_t n_atoms, int32_t n_attr,
    aim_scene_basin_attractor *attrs, const int32_t *attr_of_atom)
{
    if (!grp || grp->n_ops <= 1 || !grp->ops || !attrs || !attr_of_atom) return;
    uint8_t *bad = calloc((size_t)n_attr, sizeof(*bad));
    if (!bad) return;
    for (int32_t g = 0; g < grp->n_ops; ++g) {
        const aim_sym_op *op = &grp->ops[g];
        if (!op->atom_perm) continue;
        for (int32_t a = 0; a < n_atoms; ++a) {
            const int32_t b = op->atom_perm[a];
            if (b < 0 || b >= n_atoms || b == a) continue;
            const int32_t ia = attr_of_atom[a], ib = attr_of_atom[b];
            if (ia < 0 && ib < 0) continue;
            if (ia < 0 || ib < 0) {
                if (ia >= 0) bad[ia] = 1;
                if (ib >= 0) bad[ib] = 1;
                continue;
            }
            double image[3];
            aim_sym_apply_point(op, grp->com, attrs[ia].xyz, image);
            if (aim_scene_distance3(image, attrs[ib].xyz) > 1e-3) {
                bad[ia] = 1;
                bad[ib] = 1;
            }
        }
    }
    for (int32_t i = 0; i < n_attr; ++i) if (bad[i]) attrs[i].atom_index = -1;
    free(bad);
}

static int32_t aim_scene_basin_align_to_reflection(
    const aim_sym_group *grp, double origin[3], double u[3], double v[3])
{
    if (!grp || grp->n_ops <= 1 || !grp->ops) return -1;
    double plane_normal[3] = {u[1] * v[2] - u[2] * v[1],
                              u[2] * v[0] - u[0] * v[2],
                              u[0] * v[1] - u[1] * v[0]};
    if (!aim_scene_normalize(plane_normal)) return -1;
    const double tol = fmax(1e-8, 4.0 * (grp->op_tol > 0.0 ? grp->op_tol : 1e-5));
    for (int32_t g = 0; g < grp->n_ops; ++g) {
        double normal[3];
        if (!aim_scene_reflection_normal(&grp->ops[g], normal, tol)) continue;
        const double out_of_plane = normal[0] * plane_normal[0] + normal[1] * plane_normal[1] + normal[2] * plane_normal[2];
        if (fabs(out_of_plane) > 1e-6) continue;
        /* v = normal of the molecular plane crossed with the reflection normal. */
        v[0] = plane_normal[1] * normal[2] - plane_normal[2] * normal[1];
        v[1] = plane_normal[2] * normal[0] - plane_normal[0] * normal[2];
        v[2] = plane_normal[0] * normal[1] - plane_normal[1] * normal[0];
        if (!aim_scene_normalize(v)) continue;
        memcpy(u, normal, 3 * sizeof(double));
        const double offset = (origin[0] - grp->com[0]) * normal[0] +
                              (origin[1] - grp->com[1]) * normal[1] +
                              (origin[2] - grp->com[2]) * normal[2];
        for (int k = 0; k < 3; ++k) origin[k] -= offset * normal[k];
        return g;
    }
    return -1;
}

static int32_t *aim_scene_basin_image_map(
    const aim_sym_group *grp, int32_t operation_index, int32_t n_attr,
    const aim_scene_basin_attractor *attrs)
{
    if (!grp || operation_index < 0 || operation_index >= grp->n_ops || n_attr <= 0 || !attrs) return NULL;
    int32_t *image = malloc((size_t)n_attr * sizeof(*image));
    if (!image) return NULL;
    const aim_sym_op *op = &grp->ops[operation_index];
    const double tol = fmax(1e-3, grp->site_tol > 0.0 ? 2.0 * grp->site_tol : 0.0);
    for (int32_t i = 0; i < n_attr; ++i) {
        double transformed[3];
        aim_sym_apply_point(op, grp->com, attrs[i].xyz, transformed);
        int32_t best = -1;
        double best_d = DBL_MAX;
        for (int32_t j = 0; j < n_attr; ++j) {
            const double d = aim_scene_distance3(transformed, attrs[j].xyz);
            if (d < best_d) { best = j; best_d = d; }
        }
        image[i] = best_d <= tol ? best : -1;
    }
    return image;
}

typedef struct aim_scene_basin_owner_job {
    const aim_basin_field *field;
    aim_scene_basin_section *section;
    double *scratch_by_worker;
    size_t scratch_per_worker;
    int32_t n_workers;
} aim_scene_basin_owner_job;

static void aim_scene_basin_sections_discard(aim_scene_basin_section *sections, int32_t n_sections)
{
    if (!sections) return;
    if (n_sections > 0 && n_sections <= 64) {
        for (int32_t s = 0; s < n_sections; ++s) free(sections[s].owners);
    }
    free(sections);
}

static void aim_scene_basin_owner_range(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_scene_basin_owner_job *job = (aim_scene_basin_owner_job *)arg;
    if (!job || tid < 0 || tid >= job->n_workers) return;
    double *scratch = job->scratch_by_worker + (size_t)tid * job->scratch_per_worker;
    const int32_t columns = job->section->columns;
    for (aim_int k = begin; k < end; ++k) {
        const int32_t row = (int32_t)(k / columns), col = (int32_t)(k % columns);
        const double vv = job->section->v_min + (job->section->v_max - job->section->v_min) *
                          (double)row / (double)(job->section->rows - 1);
        const double uu = job->section->u_min + (job->section->u_max - job->section->u_min) *
                          (double)col / (double)(columns - 1);
        double point[3];
        for (int i = 0; i < 3; ++i) {
            point[i] = job->section->origin[i] + uu * job->section->u[i] + vv * job->section->v[i];
        }
        int unlisted = 0, captured = 0;
        const int32_t owner = aim_basin_owner(job->field, point, 3e-7, scratch, NULL, &unlisted, &captured);
        job->section->owners[(size_t)k] =
            (captured && !unlisted && owner >= 0 && owner < job->field->n_attr) ? owner : -1;
    }
}

/* Take ownership of the supplied finite section grids on every valid call. */
int32_t aim_scene_add_basin_sections_for_planes(
    const aim_ctx *ctx, const aim_wfn *wfn, const aim_cp *cps, int32_t n_cps,
    const aim_sym_group *grp, aim_scene_basin_section *sections, int32_t n_sections, aim_scene *sc)
{
    if (!sections || n_sections < 1 || n_sections > 64) return AIM_ERR_ARG;
    if (!sc || !wfn || n_cps < 0 || (n_cps > 0 && !cps) ||
        wfn->nao <= 0 || (uint64_t)wfn->nao > SIZE_MAX / (10u * sizeof(double)) ||
        sc->basin_attractors || sc->basin_sections || sc->n_basin_attractors || sc->n_basin_sections) {
        aim_scene_basin_sections_discard(sections, n_sections);
        return AIM_ERR_ARG;
    }
    for (int32_t s = 0; s < n_sections; ++s) {
        const aim_scene_basin_section *section = &sections[s];
        const double uu = section->u[0] * section->u[0] + section->u[1] * section->u[1] + section->u[2] * section->u[2];
        const double vv = section->v[0] * section->v[0] + section->v[1] * section->v[1] + section->v[2] * section->v[2];
        const double uv = section->u[0] * section->v[0] + section->u[1] * section->v[1] + section->u[2] * section->v[2];
        if (!memchr(section->label, 0, sizeof(section->label)) || !section->label[0] ||
            !aim_all_finite(section->origin, 3) || !aim_all_finite(section->u, 3) ||
            !aim_all_finite(section->v, 3) || !isfinite(section->u_min) || !isfinite(section->u_max) ||
            !isfinite(section->v_min) || !isfinite(section->v_max) || !(section->u_min < section->u_max) ||
            !(section->v_min < section->v_max) || section->columns < 2 || section->rows < 2 ||
            section->columns > 1025 || section->rows > 1025 || fabs(uu - 1.0) > 1e-8 ||
            fabs(vv - 1.0) > 1e-8 || fabs(uv) > 1e-8 || section->owners) {
            aim_scene_basin_sections_discard(sections, n_sections);
            return AIM_ERR_ARG;
        }
        if ((size_t)section->columns > SIZE_MAX / (size_t)section->rows ||
            (size_t)section->columns * (size_t)section->rows > SIZE_MAX / sizeof(*section->owners)) {
            aim_scene_basin_sections_discard(sections, n_sections);
            return AIM_ERR_RANGE;
        }
    }
    int32_t n_attr = 0;
    for (int32_t i = 0; i < n_cps; ++i) {
        if (cps[i].rank == 3 && cps[i].signature == -3) ++n_attr;
    }
    if (n_attr < 0 || (size_t)n_attr > SIZE_MAX / sizeof(*sc->basin_attractors)) {
        aim_scene_basin_sections_discard(sections, n_sections);
        return AIM_ERR_RANGE;
    }
    aim_scene_basin_attractor *attrs = n_attr ? calloc((size_t)n_attr, sizeof(*attrs)) : NULL;
    double *caps = n_attr ? calloc((size_t)n_attr, sizeof(*caps)) : NULL;
    double *attr_xyz = n_attr ? calloc(3u * (size_t)n_attr, sizeof(*attr_xyz)) : NULL;
    int32_t *attr_of_atom = wfn->n_atoms > 0 ? malloc((size_t)wfn->n_atoms * sizeof(*attr_of_atom)) : NULL;
    if ((n_attr && (!attrs || !caps || !attr_xyz)) || (wfn->n_atoms > 0 && !attr_of_atom)) {
        free(attrs); free(caps); free(attr_xyz); free(attr_of_atom);
        aim_scene_basin_sections_discard(sections, n_sections);
        return AIM_ERR_NOMEM;
    }
    for (int32_t a = 0; a < wfn->n_atoms; ++a) attr_of_atom[a] = -1;
    int32_t ai = 0;
    for (int32_t i = 0; i < n_cps; ++i) {
        if (cps[i].rank != 3 || cps[i].signature != -3) continue;
        memcpy(attrs[ai].xyz, cps[i].xyz, 3 * sizeof(double));
        memcpy(attr_xyz + 3 * (size_t)ai, cps[i].xyz, 3 * sizeof(double));
        attrs[ai].atom_index = -1;
        caps[ai] = 0.04;
        ++ai;
    }

    if (n_attr > 0 && wfn->n_atoms > 0) {
        double *nuclear_xyz = calloc(3u * (size_t)wfn->n_atoms, sizeof(double));
        double *nuclear_cap = calloc((size_t)wfn->n_atoms, sizeof(double));
        if (!nuclear_xyz || !nuclear_cap) {
            free(nuclear_xyz); free(nuclear_cap); free(attrs); free(caps); free(attr_xyz); free(attr_of_atom);
            aim_scene_basin_sections_discard(sections, n_sections);
            return AIM_ERR_NOMEM;
        }
        aim_find_basin_attractors(wfn, nuclear_xyz, nuclear_cap);
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            if (!(wfn->atomic_Z[a] > 0.0)) continue;
            int32_t best = -1;
            double best_d = DBL_MAX;
            for (int32_t i = 0; i < n_attr; ++i) {
                if (attrs[i].atom_index >= 0) continue;
                const double d = aim_scene_distance3(attrs[i].xyz, nuclear_xyz + 3 * (size_t)a);
                const double tol = fmax(1e-4, 0.5 * fmax(0.0, nuclear_cap[a]));
                if (d <= tol && d < best_d) { best = i; best_d = d; }
            }
            if (best >= 0) {
                attrs[best].atom_index = a;
                caps[best] = fmax(1e-5, nuclear_cap[a]);
                attr_of_atom[a] = best;
            }
        }
        free(nuclear_xyz);
        free(nuclear_cap);
        aim_scene_basin_verify_atom_map(grp, wfn->n_atoms, n_attr, attrs, attr_of_atom);
    }

    int32_t status = AIM_OK;
    for (int32_t s = 0; s < n_sections; ++s) {
        aim_scene_basin_section *section = &sections[s];
        const size_t n_samples = (size_t)section->columns * (size_t)section->rows;
        section->owners = malloc(n_samples * sizeof(*section->owners));
        if (!section->owners) { status = AIM_ERR_NOMEM; break; }
    }

    if (status == AIM_OK && n_attr > 0) {
        const aim_scene_basin_density_ctx density_ctx = {wfn};
        aim_basin_field field;
        memset(&field, 0, sizeof(field));
        field.user = &density_ctx;
        field.n_scratch = 10 * (aim_int)wfn->nao;
        field.log_density = aim_scene_basin_log_density;
        field.log_hessian = aim_scene_basin_log_hessian;
        field.n_attr = n_attr;
        field.attr_xyz = attr_xyz;
        field.attr_cap = caps;
        field.n_center = wfn->n_atoms;
        field.center_xyz = wfn->atom_xyz;
        field.unit = 1.0;
        field.ascent_max_steps = (int32_t)aim_ctx_param_i64_or(ctx, "basin.ascent_max_steps", 6000);
        const int32_t fit_bad = aim_basin_fit_capture(&field, caps);
        if (fit_bad < 0) {
            status = fit_bad;
        }
        if (fit_bad > 0) status = AIM_ERR_CONVERGE;
        int32_t n_workers = ctx ? aim_ctx_num_threads(ctx) : 1;
        if (n_workers < 1) n_workers = 1;
        if (status == AIM_OK && ((size_t)n_workers > SIZE_MAX / (size_t)field.n_scratch ||
            (size_t)n_workers * (size_t)field.n_scratch > SIZE_MAX / sizeof(double))) {
            status = AIM_ERR_RANGE;
        }
        if (status == AIM_OK) {
            const size_t scratch_per_worker = (size_t)field.n_scratch;
            double *scratch = calloc((size_t)n_workers * scratch_per_worker, sizeof(*scratch));
            if (!scratch) {
                status = AIM_ERR_NOMEM;
            } else {
                for (int32_t s = 0; s < n_sections; ++s) {
                    aim_scene_basin_section *section = &sections[s];
                    const size_t n_samples = (size_t)section->columns * (size_t)section->rows;
                    aim_scene_basin_owner_job job = {&field, section, scratch, scratch_per_worker, n_workers};
                    aim_parallel_for(ctx, (aim_int)n_samples, aim_scene_basin_owner_range, &job);
                }
                free(scratch);
            }
        }
    } else if (status == AIM_OK) {
        for (int32_t s = 0; s < n_sections; ++s) {
            const size_t n_samples = (size_t)sections[s].columns * (size_t)sections[s].rows;
            for (size_t i = 0; i < n_samples; ++i) sections[s].owners[i] = -1;
        }
    }
    free(caps);
    free(attr_xyz);
    free(attr_of_atom);
    if (status != AIM_OK) {
        aim_scene_basin_sections_discard(sections, n_sections);
        free(attrs);
        return status;
    }
    sc->n_basin_attractors = n_attr;
    sc->basin_attractors = attrs;
    sc->n_basin_sections = n_sections;
    sc->basin_sections = sections;
    for (int32_t s = 0; s < n_sections; ++s) {
        aim_scene_basin_section *section = &sections[s];
        for (int corner = 0; corner < 4; ++corner) {
            const double su = (corner == 0 || corner == 3) ? section->u_min : section->u_max;
            const double sv = (corner == 0 || corner == 1) ? section->v_min : section->v_max;
            double point[3];
            for (int k = 0; k < 3; ++k) point[k] = section->origin[k] + su * section->u[k] + sv * section->v[k];
            aim_scene_expand_bounds(sc, point);
        }
    }
    return AIM_OK;
}

static int32_t aim_scene_add_basin_sections(
    const aim_ctx *ctx, const aim_wfn *wfn, const aim_cp *cps, int32_t n_cps,
    const aim_sym_group *grp, aim_scene *sc)
{
    enum { GRID = AIM_SCENE_CONTOUR_GRID };
    if (!sc) return AIM_ERR_ARG;
    aim_scene_basin_section *sections = calloc(1u, sizeof(*sections));
    if (!sections) return AIM_ERR_NOMEM;
    aim_scene_basin_section *section = &sections[0];
    snprintf(section->label, sizeof(section->label), "Molecular plane");
    aim_scene_pick_plane(sc, section->origin, section->u, section->v);
    const int32_t plane_reflection = aim_scene_basin_align_to_reflection(
        grp, section->origin, section->u, section->v);
    const double halfspan = aim_scene_contour_span(sc, section->origin, section->u, section->v) + 2.0;
    section->u_min = -halfspan;
    section->u_max = halfspan;
    section->v_min = -halfspan;
    section->v_max = halfspan;
    section->columns = GRID;
    section->rows = GRID;
    const int32_t rc = aim_scene_add_basin_sections_for_planes(ctx, wfn, cps, n_cps, grp, sections, 1, sc);
    if (rc == AIM_OK && plane_reflection >= 0 && sc->n_basin_attractors > 0) {
        int32_t *image = aim_scene_basin_image_map(grp, plane_reflection, sc->n_basin_attractors,
                                                   sc->basin_attractors);
        if (image) {
            aim_scene_basin_section *sampled = &sc->basin_sections[0];
            for (int32_t row = 0; row < GRID; ++row) {
                for (int32_t col = 0; col < GRID / 2; ++col) {
                    const size_t left = (size_t)row * GRID + (size_t)col;
                    const size_t right = (size_t)row * GRID + (size_t)(GRID - 1 - col);
                    const int32_t owner = sampled->owners[left];
                    const int32_t mirror_owner = sampled->owners[right];
                    if (owner >= 0 && mirror_owner >= 0 && image[owner] != mirror_owner) {
                        sampled->owners[left] = -1;
                        sampled->owners[right] = -1;
                    }
                }
            }
            free(image);
        }
    }
    return rc;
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
        sc->n_basin_attractors < 0 || sc->n_basin_sections < 0 || sc->n_symmetry_planes < 0 ||
        sc->n_lone_pair_candidates < 0 || sc->n_lone_pair_atoms_searched < 0 ||
        sc->lone_pair_search_state < AIM_SCENE_LONE_PAIR_NOT_REQUESTED ||
        sc->lone_pair_search_state > AIM_SCENE_LONE_PAIR_FAILED ||
        sc->total_line_pts < 0 || sc->total_line_pts > INT32_MAX / 3 ||
        (size_t)sc->n_lines > SIZE_MAX / sizeof(*sc->lines) ||
        (size_t)sc->n_cps > SIZE_MAX / sizeof(*sc->cps) ||
        (size_t)sc->n_meshes > SIZE_MAX / sizeof(*sc->meshes) ||
        (size_t)sc->n_basin_attractors > SIZE_MAX / sizeof(*sc->basin_attractors) ||
        (size_t)sc->n_basin_sections > SIZE_MAX / sizeof(*sc->basin_sections) ||
        (size_t)sc->n_symmetry_planes > SIZE_MAX / sizeof(*sc->symmetry_planes) ||
        (size_t)sc->n_lone_pair_candidates > SIZE_MAX / sizeof(*sc->lone_pair_candidates) ||
        (sc->n_atoms && (!sc->atom_Z || !sc->atom_xyz)) || (sc->n_cps && !sc->cps) ||
        (sc->n_lines && !sc->lines) || (sc->total_line_pts && !sc->line_pts_xyz) ||
        (sc->n_meshes && !sc->meshes) || (sc->n_basin_attractors && !sc->basin_attractors) ||
        (sc->n_basin_sections && !sc->basin_sections) || (sc->n_symmetry_planes && !sc->symmetry_planes) ||
        (sc->n_lone_pair_candidates && !sc->lone_pair_candidates) ||
        sc->n_lone_pair_atoms_searched > sc->n_atoms) {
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
    for (int32_t i = 0; i < sc->n_basin_attractors; ++i) {
        const aim_scene_basin_attractor *a = &sc->basin_attractors[i];
        if (a->atom_index < -1 || a->atom_index >= sc->n_atoms || !aim_scene_xyz_in_bounds(sc, a->xyz, 1)) return 0;
    }
    for (int32_t i = 0; i < sc->n_basin_sections; ++i) {
        const aim_scene_basin_section *section = &sc->basin_sections[i];
        if (!memchr(section->label, 0, sizeof(section->label)) || !aim_scene_utf8(section->label) ||
            section->columns < 2 || section->rows < 2 || !section->owners ||
            (size_t)section->columns > SIZE_MAX / (size_t)section->rows ||
            !aim_all_finite(section->origin, 3) || !aim_all_finite(section->u, 3) || !aim_all_finite(section->v, 3) ||
            !isfinite(section->u_min) || !isfinite(section->u_max) || !isfinite(section->v_min) || !isfinite(section->v_max) ||
            !(section->u_min < section->u_max) || !(section->v_min < section->v_max)) return 0;
        const size_t n = (size_t)section->columns * (size_t)section->rows;
        for (size_t k = 0; k < n; ++k) if (section->owners[k] < -1 || section->owners[k] >= sc->n_basin_attractors) return 0;
    }
    if (sc->n_symmetry_planes > 0 &&
        (sc->symmetry_operations <= 0 || !memchr(sc->symmetry_group, 0, sizeof(sc->symmetry_group)) ||
         !aim_scene_utf8(sc->symmetry_group) || !sc->symmetry_group[0])) return 0;
    for (int32_t i = 0; i < sc->n_symmetry_planes; ++i) {
        const aim_scene_symmetry_plane *plane = &sc->symmetry_planes[i];
        if (!memchr(plane->label, 0, sizeof(plane->label)) || !aim_scene_utf8(plane->label) || !plane->label[0] ||
            plane->operation_index < -1 || plane->operation_index >= sc->symmetry_operations ||
            (plane->axial_family_representative && plane->operation_index != -1) ||
            !aim_scene_xyz_in_bounds(sc, plane->origin, 1) || !aim_all_finite(plane->normal, 3) ||
            !aim_all_finite(plane->vertices_xyz, 12)) return 0;
        const double nn = hypot(hypot(plane->normal[0], plane->normal[1]), plane->normal[2]);
        if (fabs(nn - 1.0) > 1e-6 || !aim_scene_xyz_in_bounds(sc, plane->vertices_xyz, 4)) return 0;
    }
    if (sc->lone_pair_search_state == AIM_SCENE_LONE_PAIR_NOT_REQUESTED &&
        (sc->n_lone_pair_atoms_searched != 0 || sc->n_lone_pair_candidates != 0 || sc->lone_pair_status != AIM_OK)) return 0;
    if ((sc->lone_pair_search_state == AIM_SCENE_LONE_PAIR_COMPLETED_FINITE_SEARCH && sc->lone_pair_status != AIM_OK) ||
        (sc->lone_pair_search_state == AIM_SCENE_LONE_PAIR_NOT_APPLICABLE &&
         (sc->lone_pair_status != AIM_OK || sc->n_lone_pair_atoms_searched != 0 || sc->n_lone_pair_candidates != 0)) ||
        (sc->n_lone_pair_candidates > 0 &&
         sc->lone_pair_search_state != AIM_SCENE_LONE_PAIR_COMPLETED_FINITE_SEARCH &&
         sc->lone_pair_search_state != AIM_SCENE_LONE_PAIR_PARTIAL)) return 0;
    for (int32_t i = 0; i < sc->n_lone_pair_candidates; ++i) {
        const aim_scene_lone_pair_candidate *candidate = &sc->lone_pair_candidates[i];
        if (candidate->atom_index < 0 || candidate->atom_index >= sc->n_atoms ||
            !aim_scene_xyz_in_bounds(sc, candidate->xyz, 1) ||
            !(candidate->negative_laplacian > 0.0) || !isfinite(candidate->negative_laplacian)) return 0;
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

static const char *aim_scene_lone_pair_state_str(int32_t state)
{
    switch (state) {
    case AIM_SCENE_LONE_PAIR_COMPLETED_FINITE_SEARCH: return "completed_finite_search";
    case AIM_SCENE_LONE_PAIR_PARTIAL: return "partial";
    case AIM_SCENE_LONE_PAIR_UNSUPPORTED: return "unsupported";
    case AIM_SCENE_LONE_PAIR_NOT_APPLICABLE: return "not_applicable_no_bond_paths";
    case AIM_SCENE_LONE_PAIR_FAILED: return "failed";
    case AIM_SCENE_LONE_PAIR_NOT_REQUESTED:
    default: return "not_requested";
    }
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
    if (web_camera && aim_scene_bent_hydride_axes(sc, right, up, NULL)) {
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
        if (line->kind == AIM_SCENE_LINE_BOND_PATH) {
            fputs(",\"laplacian\":", fp);
            if (sc->line_laplacian && isfinite(sc->line_laplacian[i])) aim_scene_number(fp, sc->line_laplacian[i]);
            else fputs("null", fp);
        }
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
    fputc(']', fp);
    if (sc->n_symmetry_planes > 0) {
        fputs(",\n  \"symmetry_planes\":{\"source\":\"certified_spatial_reflections\",\"group\":", fp);
        aim_scene_write_json_string(fp, sc->symmetry_group);
        fputs(",\"certified_operations\":", fp);
        fprintf(fp, "%d,\"center\":", (int)sc->symmetry_operations);
        aim_scene_vec_json(fp, sc->symmetry_planes[0].origin);
        fputs(",\"planes\":[", fp);
        for (int32_t i = 0; i < sc->n_symmetry_planes; ++i) {
            if (i) fputc(',', fp);
            const aim_scene_symmetry_plane *plane = &sc->symmetry_planes[i];
            fprintf(fp, "{\"id\":%d,\"operation_index\":%d,\"kind\":", (int)i, (int)plane->operation_index);
            aim_scene_write_json_string(fp, plane->axial_family_representative
                                                ? "axial_family_representative"
                                                : "certified_reflection");
            fputs(",\"label\":", fp);
            aim_scene_write_json_string(fp, plane->label);
            fputs(",\"origin\":", fp);
            aim_scene_vec_json(fp, plane->origin);
            fputs(",\"normal\":", fp);
            aim_scene_vec_json(fp, plane->normal);
            fputs(",\"vertices\":[", fp);
            for (int32_t v = 0; v < 4; ++v) {
                if (v) fputc(',', fp);
                aim_scene_vec_json(fp, plane->vertices_xyz + 3 * v);
            }
            fputc(']', fp);
            if (plane->axial_family_representative) fputs(",\"family_count\":\"continuous\"", fp);
            fputc('}', fp);
        }
        fputs("]}", fp);
    }
    if (sc->n_basin_sections > 0) {
        fputs(",\n  \"basin_sections\":{\"schema_version\":1,\"method\":\"adaptive_density_gradient_ascent\",\"status\":", fp);
        aim_scene_write_json_string(fp, sc->n_basin_attractors ? "owners_sampled" : "no_listed_attractors");
        fputs(",\"boundary_note\":\"Density-gradient basins extend beyond these plane cuts. Only the declared finite rectangular sampling windows are coloured; these cuts are not closed basin surfaces.\",\"unassigned\":null,\"attractors\":[", fp);
        for (int32_t i = 0; i < sc->n_basin_attractors; ++i) {
            if (i) fputc(',', fp);
            const aim_scene_basin_attractor *a = &sc->basin_attractors[i];
            fprintf(fp, "{\"id\":%d,\"atom_index\":", (int)i);
            if (a->atom_index < 0) fputs("null", fp);
            else fprintf(fp, "%d", (int)a->atom_index);
            fputs(",\"xyz\":", fp);
            aim_scene_vec_json(fp, a->xyz);
            fputc('}', fp);
        }
        fputs("],\"sections\":[", fp);
        for (int32_t i = 0; i < sc->n_basin_sections; ++i) {
            if (i) fputc(',', fp);
            const aim_scene_basin_section *section = &sc->basin_sections[i];
            fputs("{\"label\":", fp);
            aim_scene_write_json_string(fp, section->label);
            fputs(",\"origin\":", fp);
            aim_scene_vec_json(fp, section->origin);
            fputs(",\"u\":", fp);
            aim_scene_vec_json(fp, section->u);
            fputs(",\"v\":", fp);
            aim_scene_vec_json(fp, section->v);
            fputs(",\"u_min\":", fp); aim_scene_number(fp, section->u_min);
            fputs(",\"u_max\":", fp); aim_scene_number(fp, section->u_max);
            fputs(",\"v_min\":", fp); aim_scene_number(fp, section->v_min);
            fputs(",\"v_max\":", fp); aim_scene_number(fp, section->v_max);
            fprintf(fp, ",\"columns\":%d,\"rows\":%d,\"order\":\"v-major\",\"owners\":[",
                    (int)section->columns, (int)section->rows);
            const size_t n = (size_t)section->columns * (size_t)section->rows;
            for (size_t k = 0; k < n; ++k) {
                if (k) fputc(',', fp);
                if (section->owners[k] < 0) fputs("null", fp);
                else fprintf(fp, "%d", (int)section->owners[k]);
            }
            fputs("]}", fp);
        }
        fputs("]}", fp);
    }
    fputs(",\n  \"lone_pair_search\":{\"status\":", fp);
    aim_scene_write_json_string(fp, aim_scene_lone_pair_state_str(sc->lone_pair_search_state));
    fprintf(fp,
            ",\"aim_status\":%d,\"atoms_searched\":%d,\"atoms_requested\":%d"
            ",\"directions_per_atom\":%d,\"radial_samples_per_direction\":%d"
            ",\"field\":\"negative_laplacian_density\""
            ",\"method\":\"finite_directional_radial_scan_then_analytic_3d_newton\""
            ",\"scope\":\"Finite candidate search only; no completeness claim. Candidates are local maxima of -Laplacian(rho), not two-electron pair populations.\"}",
            (int)sc->lone_pair_status, (int)sc->n_lone_pair_atoms_searched, (int)sc->n_atoms,
            AIM_SCENE_LONE_PAIR_DIRECTIONS, AIM_SCENE_LONE_PAIR_RADIAL_SAMPLES);
    if (sc->lone_pair_search_state == AIM_SCENE_LONE_PAIR_COMPLETED_FINITE_SEARCH ||
        sc->lone_pair_search_state == AIM_SCENE_LONE_PAIR_PARTIAL) {
        fprintf(fp, ",\n  \"lone_pair_status\":%d,\n  \"lone_pair_candidates\":[", (int)sc->lone_pair_status);
        for (int32_t i = 0; i < sc->n_lone_pair_candidates; ++i) {
            if (i) fputc(',', fp);
            const aim_scene_lone_pair_candidate *candidate = &sc->lone_pair_candidates[i];
            fprintf(fp, "{\"atom_index\":%d,\"negative_laplacian\":", (int)candidate->atom_index);
            aim_scene_number(fp, candidate->negative_laplacian);
            fputs(",\"xyz\":", fp);
            aim_scene_vec_json(fp, candidate->xyz);
            fputc('}', fp);
        }
        fputc(']', fp);
    }
    fputs("\n}", fp);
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

/* Paint the finite sampled section without inventing a continuous zero-flux
 * surface between grid centers. Adjacent cells with the same owner share a
 * single polygon to keep the vector drawing compact. */
static void aim_scene_svg_basin_sections(FILE *fp, const aim_scene_projection *view, const aim_scene *sc)
{
    static const char *const colors[] = {
        "#ec7d48", "#5aa56b", "#6489d1", "#e5bd4f", "#ab78b9", "#42a8a5",
        "#d65f74", "#9a8157", "#5c9ebf", "#b27661", "#88a34e", "#c56eaa"
    };
    if (sc->n_basin_sections == 0) return;
    fputs("<g id=\"sampled-basin-sections\" fill-opacity=\"0.30\">\n"
          "<desc>Colors show sampled basin ownership on the finite plotting section. Gray cells have unassigned ownership.</desc>\n", fp);
    for (int32_t i = 0; i < sc->n_basin_sections; ++i) {
        const aim_scene_basin_section *section = &sc->basin_sections[i];
        const double du = (section->u_max - section->u_min) / (section->columns - 1);
        const double dv = (section->v_max - section->v_min) / (section->rows - 1);
        for (int32_t row = 0; row < section->rows; ++row) {
            const double v0 = fmax(section->v_min, section->v_min + (row - 0.5) * dv);
            const double v1 = fmin(section->v_max, section->v_min + (row + 0.5) * dv);
            for (int32_t col = 0; col < section->columns;) {
                const int32_t owner = section->owners[(size_t)row * section->columns + col];
                int32_t end = col + 1;
                while (end < section->columns && section->owners[(size_t)row * section->columns + end] == owner) ++end;
                const double u0 = fmax(section->u_min, section->u_min + (col - 0.5) * du);
                const double u1 = fmin(section->u_max, section->u_min + (end - 0.5) * du);
                if (owner < 0) fputs("<polygon fill=\"#aeb8c2\" points=\"", fp);
                else if ((size_t)owner < sizeof(colors) / sizeof(colors[0]))
                    fprintf(fp, "<polygon fill=\"%s\" points=\"", colors[owner]);
                else fprintf(fp, "<polygon fill=\"hsl(%.3f,55%%,50%%)\" points=\"", fmod(owner * 137.508, 360.0));
                const double uc[4] = {u0, u1, u1, u0}, vc[4] = {v0, v0, v1, v1};
                for (int corner = 0; corner < 4; ++corner) {
                    double point[3];
                    for (int k = 0; k < 3; ++k)
                        point[k] = section->origin[k] + section->u[k] * uc[corner] + section->v[k] * vc[corner];
                    aim_scene_svg_point(fp, view, point, 0);
                }
                fputs("\"/>\n", fp);
                col = end;
            }
        }
    }
    fputs("</g>\n", fp);
}

/* smallest distance in the picture between two nuclei */
static double aim_scene_view_separation(const aim_scene_projection *view, const aim_scene *sc)
{
    double best = DBL_MAX;
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        double p[2], q[2];
        aim_scene_project(view, sc->atom_xyz + 3 * a, p);
        for (int32_t b = 0; b < a; ++b) {
            aim_scene_project(view, sc->atom_xyz + 3 * b, q);
            best = fmin(best, hypot(p[0] - q[0], p[1] - q[1]));
        }
    }
    return best;
}

/* The chosen plane can put one nucleus in front of another: the two bridging hydrogens of diborane then fall on the B-B
 * axis and their bond paths look like a B-B bond. When two nuclei are closer than 0.6 bohr in the picture, turn the view by
 * the smallest of a few fixed angles that separates them, or by the one that separates them most. */
static void aim_scene_open_view(aim_scene_projection *view, const aim_scene *sc)
{
    static const double angle[][2] = {{20, 15}, {35, 20}, {50, 25}, {65, 30}, {25, 50}, {80, 15}};
    const double enough = 0.6, deg = 3.14159265358979323846 / 180.0;
    double best = aim_scene_view_separation(view, sc);
    if (best >= enough) return;
    const aim_scene_projection start = *view;
    double w[3];
    w[0] = start.u[1] * start.v[2] - start.u[2] * start.v[1];
    w[1] = start.u[2] * start.v[0] - start.u[0] * start.v[2];
    w[2] = start.u[0] * start.v[1] - start.u[1] * start.v[0];
    for (size_t i = 0; i < sizeof(angle) / sizeof(angle[0]) && best < enough; ++i) {
        const double ca = cos(angle[i][0] * deg), sa = sin(angle[i][0] * deg);
        const double cb = cos(angle[i][1] * deg), sb = sin(angle[i][1] * deg);
        aim_scene_projection turned = start;
        for (int k = 0; k < 3; ++k) {
            turned.u[k] = cb * start.u[k] + sb * w[k];
            turned.v[k] = ca * start.v[k] + sa * (cb * w[k] - sb * start.u[k]);
        }
        const double separation = aim_scene_view_separation(&turned, sc);
        if (separation > best) {
            best = separation;
            *view = turned;
        }
    }
}

int32_t aim_scene_export_svg(const aim_scene *sc, const char *out_path)
{
    if (!aim_scene_valid(sc) || !out_path || !*out_path) {
        return AIM_ERR_ARG;
    }
    aim_scene_projection view = {0};
    int hydride = aim_scene_bent_hydride_axes(sc, view.u, view.v, view.org);
    if (!hydride) {
        aim_scene_pick_plane(sc, view.org, view.u, view.v);
        /* contours and basin sections lie in the chosen plane and are read face on */
        int flat = sc->n_basin_sections > 0;
        for (int32_t i = 0; i < sc->n_lines && !flat; ++i) flat = sc->lines[i].kind == AIM_SCENE_LINE_CONTOUR;
        if (!flat) aim_scene_open_view(&view, sc);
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
    view.mid[0] = hydride ? 0 : low[0] * 0.5 + high[0] * 0.5;
    view.mid[1] = low[1] * 0.5 + high[1] * 0.5;
    double width = hydride ? 2 * fmax(fabs(low[0]), fabs(high[0])) : high[0] - low[0];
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
    aim_scene_svg_basin_sections(fp, &view, sc);
    if (sc->n_symmetry_planes > 0) {
        fputs("<g id=\"certified-symmetry-planes\" fill=\"none\" stroke=\"#697789\" "
              "stroke-width=\"0.8\" stroke-opacity=\"0.45\" stroke-dasharray=\"4 4\">\n", fp);
        for (int32_t i = 0; i < sc->n_symmetry_planes; ++i) {
            fputs("<polygon points=\"", fp);
            for (int corner = 0; corner < 4; ++corner)
                aim_scene_svg_point(fp, &view, sc->symmetry_planes[i].vertices_xyz + 3 * corner, 0);
            fputs("\"/>\n", fp);
        }
        fputs("</g>\n", fp);
    }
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
        const char *style = aim_scene_line_is_dashed(sc, i)
                                ? "stroke=\"#111827\" stroke-width=\"2.1\" stroke-dasharray=\"5 5\""
                            : l->kind == AIM_SCENE_LINE_BOND_PATH ? "stroke=\"#111827\" stroke-width=\"2.1\""
                            : l->kind == AIM_SCENE_LINE_GRAD_FLOW
                                ? "stroke=\"#9ca3af\" stroke-width=\"0.7\""
                                : "stroke=\"#3b82f6\" stroke-width=\"0.7\" stroke-opacity=\"0.45\"";
        fprintf(fp, "<polyline fill=\"none\" stroke-linecap=\"round\" stroke-linejoin=\"round\" %s points=\"", style);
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
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        if (!aim_scene_line_is_dashed(sc, i)) continue;
        fputs("<text x=\"16\" y=\"508\" font-family=\"serif\" font-size=\"12\">Bond paths: solid where \xe2\x88\x87\xc2\xb2\xcf\x81 &lt; 0 "
              "at the bond critical point, dashed where \xe2\x88\x87\xc2\xb2\xcf\x81 &gt; 0</text>\n", fp);
        break;
    }
    fputs("</svg>\n", fp);
    return aim_scene_close_output(fp);
}

/* -------------------------------------------------------------------------
 * Binary ECMA-363 Universal 3D (U3D) Writer for PDF 3D Annotation Embedding
 * ------------------------------------------------------------------------- */

typedef struct aim_u3d_buf {
    uint8_t *data;
    size_t len;
    size_t cap;
    int failed;
} aim_u3d_buf;

typedef struct aim_u3d_component {
    char node_name[48];
    char resource_name[48];
    char parent_name[48];
    aim_u3d_buf positions;
    aim_u3d_buf faces;
    uint32_t n_positions;
    uint32_t n_faces;
} aim_u3d_component;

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

static void aim_u3d_parented_node(aim_u3d_buf *block, const char *name, const char *parent,
                                  double x, double y, double z)
{
    aim_u3d_str(block, name);
    aim_u3d_u32(block, 1);
    aim_u3d_str(block, parent);
    aim_u3d_identity_mat(block, x, y, z);
}

static int32_t aim_u3d_component_init(aim_u3d_component *component, const char *node_name,
                                      const char *resource_name, const char *parent_name)
{
    int node_len = snprintf(component->node_name, sizeof(component->node_name), "%s", node_name);
    int resource_len = snprintf(component->resource_name, sizeof(component->resource_name), "%s", resource_name);
    int parent_len = snprintf(component->parent_name, sizeof(component->parent_name), "%s", parent_name);
    if (node_len < 0 || (size_t)node_len >= sizeof(component->node_name) || resource_len < 0 ||
        (size_t)resource_len >= sizeof(component->resource_name) || parent_len < 0 ||
        (size_t)parent_len >= sizeof(component->parent_name)) {
        return AIM_ERR_RANGE;
    }
    return AIM_OK;
}

static int32_t aim_u3d_component_add_marker(aim_u3d_component *component, const double center[3], double radius)
{
    if (component->n_positions > UINT32_MAX - 6u || component->n_faces > UINT32_MAX - 8u) {
        return AIM_ERR_RANGE;
    }
    aim_u3d_marker(&component->positions, &component->faces, component->n_positions, center, radius);
    if (component->positions.failed || component->faces.failed) {
        return component->positions.failed ? component->positions.failed : component->faces.failed;
    }
    component->n_positions += 6u;
    component->n_faces += 8u;
    return AIM_OK;
}

static int32_t aim_u3d_component_add_tube(aim_u3d_component *component, const double *points, double radius)
{
    if (component->n_positions > UINT32_MAX - 8u || component->n_faces > UINT32_MAX - 8u) {
        return AIM_ERR_RANGE;
    }
    aim_u3d_tube(&component->positions, &component->faces, component->n_positions, points, radius);
    if (component->positions.failed || component->faces.failed) {
        return component->positions.failed ? component->positions.failed : component->faces.failed;
    }
    component->n_positions += 8u;
    component->n_faces += 8u;
    return AIM_OK;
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
    aim_u3d_buf file = {0}, block = {0};
    int32_t rc = AIM_OK;
    size_t decl_size = 0;
    const size_t fixed_components = 7u;
    const size_t basin_start = fixed_components;
    if ((size_t)sc->n_basin_attractors > SIZE_MAX - fixed_components ||
        (size_t)sc->n_meshes > SIZE_MAX - fixed_components - (size_t)sc->n_basin_attractors) {
        return AIM_ERR_RANGE;
    }
    const size_t ias_start = basin_start + (size_t)sc->n_basin_attractors;
    const size_t n_components = ias_start + (size_t)sc->n_meshes;
    if (n_components > SIZE_MAX / sizeof(aim_u3d_component)) return AIM_ERR_RANGE;
    aim_u3d_component *components = (aim_u3d_component *)calloc(n_components, sizeof(*components));
    if (!components) return AIM_ERR_NOMEM;
    static const char *component_names[7] = {"Nuclei", "CriticalPoints", "BondPaths", "GradientFlow",
                                             "Contours", "FiniteLaplacianCandidates", "CertifiedSymmetryPlanes"};
    static const char *resource_names[7] = {"NucleiMesh", "CriticalPointsMesh", "BondPathsMesh", "GradientFlowMesh",
                                            "ContoursMesh", "FiniteLaplacianCandidateMesh", "SymmetryPlaneMesh"};
    for (size_t i = 0; i < fixed_components; ++i) {
        rc = aim_u3d_component_init(&components[i], component_names[i], resource_names[i], "MolecularGraph");
        if (rc != AIM_OK) goto done;
    }
    for (int32_t i = 0; i < sc->n_basin_attractors; ++i) {
        size_t index = basin_start + (size_t)i;
        char node_name[48], resource_name[48];
        (void)snprintf(node_name, sizeof(node_name), "Basin Section %d", i + 1);
        (void)snprintf(resource_name, sizeof(resource_name), "BasinSection%d", i + 1);
        rc = aim_u3d_component_init(&components[index], node_name, resource_name, "BasinSections2D");
        if (rc != AIM_OK) goto done;
    }
    for (int32_t i = 0; i < sc->n_meshes; ++i) {
        size_t index = ias_start + (size_t)i;
        char node_name[48], resource_name[48];
        (void)snprintf(node_name, sizeof(node_name), "IAS Surface %d", i + 1);
        (void)snprintf(resource_name, sizeof(resource_name), "IASMesh%d", i + 1);
        rc = aim_u3d_component_init(&components[index], node_name, resource_name, "IAS");
        if (rc != AIM_OK) goto done;
    }
    /* ECMA-363 third edition, 9.4.1. Geometry is stored in bohr. */
    aim_u3d_u16(&block, UINT16_MAX); /* negative until encoder conformance is validated */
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
        rc = aim_u3d_component_add_marker(&components[0], &sc->atom_xyz[3 * a],
                                          sc->atom_Z[a] < 2 ? 0.22 : 0.34);
        if (rc != AIM_OK) goto done;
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
        rc = aim_u3d_component_add_marker(&components[1], cp->xyz, 0.12);
        if (rc != AIM_OK) goto done;
    }
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        const aim_scene_polyline *line = &sc->lines[i];
        size_t component_index = line->kind == AIM_SCENE_LINE_BOND_PATH   ? 2u
                                 : line->kind == AIM_SCENE_LINE_GRAD_FLOW ? 3u
                                                                          : 4u;
        double radius = line->kind == AIM_SCENE_LINE_BOND_PATH   ? 0.05
                        : line->kind == AIM_SCENE_LINE_GRAD_FLOW ? 0.012
                                                                 : 0.006;
        const int dashed = aim_scene_line_is_dashed(sc, i);
        double run = 0.0; /* arc length so far: a dashed path keeps the first 0.16 bohr of every 0.30 */
        for (int32_t k = 1; k < line->n_pts; ++k) {
            const double *p = sc->line_pts_xyz + 3 * (line->pt_offset + k - 1);
            const double len = hypot(hypot(p[3] - p[0], p[4] - p[1]), p[5] - p[2]);
            if (len == 0.0) {
                continue;
            }
            const int gap = dashed && fmod(run + 0.5 * len, 0.30) > 0.16;
            run += len;
            if (gap) continue;
            rc = aim_u3d_component_add_tube(&components[component_index], p, radius);
            if (rc != AIM_OK) goto done;
        }
    }
    for (int32_t i = 0; i < sc->n_lone_pair_candidates; ++i) {
        rc = aim_u3d_component_add_marker(&components[5], sc->lone_pair_candidates[i].xyz, 0.12);
        if (rc != AIM_OK) goto done;
    }
    aim_u3d_component *symmetry_component = &components[6];
    for (int32_t i = 0; i < sc->n_symmetry_planes; ++i) {
        if (symmetry_component->n_positions > UINT32_MAX - 4u || symmetry_component->n_faces > UINT32_MAX - 2u) {
            rc = AIM_ERR_RANGE;
            goto done;
        }
        uint32_t base = symmetry_component->n_positions;
        const aim_scene_symmetry_plane *plane = &sc->symmetry_planes[i];
        for (int32_t vertex = 0; vertex < 4; ++vertex) {
            for (int32_t axis = 0; axis < 3; ++axis) {
                aim_u3d_f32(&symmetry_component->positions, plane->vertices_xyz[3 * vertex + axis]);
            }
        }
        aim_u3d_face(&symmetry_component->faces, base, base + 1u, base + 2u);
        aim_u3d_face(&symmetry_component->faces, base, base + 2u, base + 3u);
        if (symmetry_component->positions.failed || symmetry_component->faces.failed) {
            rc = symmetry_component->positions.failed ? symmetry_component->positions.failed : symmetry_component->faces.failed;
            goto done;
        }
        symmetry_component->n_positions += 4u;
        symmetry_component->n_faces += 2u;
    }
    for (int32_t section_index = 0; section_index < sc->n_basin_sections; ++section_index) {
        const aim_scene_basin_section *section = &sc->basin_sections[section_index];
        const double u_step = (section->u_max - section->u_min) / (double)(section->columns - 1);
        const double v_step = (section->v_max - section->v_min) / (double)(section->rows - 1);
        for (int32_t row = 0; row + 1 < section->rows; ++row) {
            for (int32_t column = 0; column + 1 < section->columns; ++column) {
                const size_t i00 = (size_t)row * (size_t)section->columns + (size_t)column;
                const size_t i10 = i00 + 1u;
                const size_t i01 = i00 + (size_t)section->columns;
                const size_t i11 = i01 + 1u;
                const int32_t owner = section->owners[i00];
                if (owner < 0 || section->owners[i10] != owner || section->owners[i01] != owner ||
                    section->owners[i11] != owner) {
                    continue;
                }
                aim_u3d_component *component = &components[basin_start + (size_t)owner];
                if (component->n_positions > UINT32_MAX - 4u || component->n_faces > UINT32_MAX - 2u) {
                    rc = AIM_ERR_RANGE;
                    goto done;
                }
                const double uv[4][2] = {
                    {section->u_min + (double)column * u_step, section->v_min + (double)row * v_step},
                    {section->u_min + (double)(column + 1) * u_step, section->v_min + (double)row * v_step},
                    {section->u_min + (double)(column + 1) * u_step, section->v_min + (double)(row + 1) * v_step},
                    {section->u_min + (double)column * u_step, section->v_min + (double)(row + 1) * v_step}};
                uint32_t base = component->n_positions;
                for (int32_t vertex = 0; vertex < 4; ++vertex) {
                    for (int32_t axis = 0; axis < 3; ++axis) {
                        double xyz = section->origin[axis] + uv[vertex][0] * section->u[axis] + uv[vertex][1] * section->v[axis];
                        aim_u3d_f32(&component->positions, xyz);
                    }
                }
                aim_u3d_face(&component->faces, base, base + 1u, base + 2u);
                aim_u3d_face(&component->faces, base, base + 2u, base + 3u);
                if (component->positions.failed || component->faces.failed) {
                    rc = component->positions.failed ? component->positions.failed : component->faces.failed;
                    goto done;
                }
                component->n_positions += 4u;
                component->n_faces += 2u;
            }
        }
    }
    for (int32_t i = 0; i < sc->n_meshes; ++i) {
        const aim_scene_mesh *mesh = &sc->meshes[i];
        aim_u3d_component *component = &components[ias_start + (size_t)i];
        if ((uint32_t)mesh->n_verts > UINT32_MAX - component->n_positions ||
            (uint32_t)mesh->n_tris > UINT32_MAX - component->n_faces) {
            rc = AIM_ERR_RANGE;
            goto done;
        }
        for (int32_t k = 0; k < 3 * mesh->n_verts; ++k) {
            aim_u3d_f32(&component->positions, mesh->verts_xyz[k]);
        }
        for (int32_t k = 0; k < mesh->n_tris; ++k) {
            const int32_t *tri = mesh->tris_idx + 3 * k;
            aim_u3d_face(&component->faces, (uint32_t)tri[0], (uint32_t)tri[1], (uint32_t)tri[2]);
        }
        if (component->positions.failed || component->faces.failed) {
            rc = component->positions.failed ? component->positions.failed : component->faces.failed;
            goto done;
        }
        component->n_positions += (uint32_t)mesh->n_verts;
        component->n_faces += (uint32_t)mesh->n_tris;
    }
    if (block.failed || file.failed) {
        rc = block.failed ? block.failed : file.failed;
        goto done;
    }
    uint64_t total_faces = 0;
    for (size_t i = 0; i < n_components; ++i) total_faces += components[i].n_faces;
    if (total_faces) {
        block.len = 0;
        aim_u3d_parented_node(&block, "MolecularGraph", "", 0, 0, 0);
        aim_u3d_chain(&file, "MolecularGraph", 0, 0xffffff21u, &block);
        for (size_t i = 0; i < fixed_components; ++i) {
            aim_u3d_component *component = &components[i];
            if (!component->n_faces) continue;
            block.len = 0;
            aim_u3d_parented_node(&block, component->node_name, component->parent_name, 0, 0, 0);
            aim_u3d_str(&block, component->resource_name);
            aim_u3d_u32(&block, 3); /* both sides visible */
            aim_u3d_chain(&file, component->node_name, 0, 0xffffff22u, &block);
        }
        int have_basin_sections = 0;
        for (int32_t i = 0; i < sc->n_basin_attractors; ++i) {
            if (components[basin_start + (size_t)i].n_faces) {
                have_basin_sections = 1;
                break;
            }
        }
        if (have_basin_sections) {
            block.len = 0;
            aim_u3d_parented_node(&block, "BasinSections2D", "MolecularGraph", 0, 0, 0);
            aim_u3d_chain(&file, "BasinSections2D", 0, 0xffffff21u, &block);
            for (int32_t i = 0; i < sc->n_basin_attractors; ++i) {
                aim_u3d_component *component = &components[basin_start + (size_t)i];
                if (!component->n_faces) continue;
                block.len = 0;
                aim_u3d_parented_node(&block, component->node_name, component->parent_name, 0, 0, 0);
                aim_u3d_str(&block, component->resource_name);
                aim_u3d_u32(&block, 3); /* both sides visible */
                aim_u3d_chain(&file, component->node_name, 0, 0xffffff22u, &block);
            }
        }
        int have_ias = 0;
        for (int32_t i = 0; i < sc->n_meshes; ++i) {
            if (components[ias_start + (size_t)i].n_faces) {
                have_ias = 1;
                break;
            }
        }
        if (have_ias) {
            block.len = 0;
            aim_u3d_parented_node(&block, "IAS", "MolecularGraph", 0, 0, 0);
            aim_u3d_chain(&file, "IAS", 0, 0xffffff21u, &block);
            for (int32_t i = 0; i < sc->n_meshes; ++i) {
                aim_u3d_component *component = &components[ias_start + (size_t)i];
                if (!component->n_faces) continue;
                block.len = 0;
                aim_u3d_parented_node(&block, component->node_name, component->parent_name, 0, 0, 0);
                aim_u3d_str(&block, component->resource_name);
                aim_u3d_u32(&block, 3); /* both sides visible */
                aim_u3d_chain(&file, component->node_name, 0, 0xffffff22u, &block);
            }
        }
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
        for (size_t i = 0; i < n_components; ++i) {
            aim_u3d_component *component = &components[i];
            if (!component->n_faces) continue;
            block.len = 0;
            aim_u3d_str(&block, component->resource_name);
            aim_u3d_u32(&block, 0);
            aim_u3d_u32(&block, 1); /* exclude per-corner normals: decoder derives them from faces */
            aim_u3d_counts(&block, component->n_positions, component->n_faces);
            aim_u3d_u32(&block, 1);
            for (int k = 0; k < 3; ++k) {
                aim_u3d_u32(&block, 0); /* default shader, no texture layers */
            }
            aim_u3d_u32(&block, component->n_positions);
            aim_u3d_u32(&block, component->n_positions); /* static mesh min/max resolution */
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
            aim_u3d_chain(&file, component->resource_name, 1, 0xffffff31u, &block);
        }
    }
    decl_size = file.len;
    if (decl_size > UINT32_MAX) {
        rc = AIM_ERR_RANGE;
        goto done;
    }
    if (total_faces) {
        block.len = 0;
        aim_u3d_u32(&block, 1);
        aim_u3d_emit_block(&file, 0xffffff15u, &block);
        for (size_t i = 0; i < n_components; ++i) {
            aim_u3d_component *component = &components[i];
            if (!component->n_faces) continue;
            block.len = 0;
            aim_u3d_str(&block, component->resource_name);
            aim_u3d_u32(&block, 0);
            aim_u3d_counts(&block, component->n_positions, component->n_faces);
            if (component->positions.len > UINT32_MAX || component->faces.len > UINT32_MAX ||
                component->positions.len > SIZE_MAX - component->faces.len ||
                !aim_u3d_reserve(&block, component->positions.len + component->faces.len)) {
                rc = block.failed ? block.failed : AIM_ERR_RANGE;
                goto done;
            }
            memcpy(block.data + block.len, component->positions.data, component->positions.len);
            block.len += component->positions.len;
            memcpy(block.data + block.len, component->faces.data, component->faces.len);
            block.len += component->faces.len;
            if (block.len > UINT32_MAX) {
                rc = AIM_ERR_RANGE;
                goto done;
            }
            aim_u3d_emit_block(&file, 0xffffff3bu, &block);
        }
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
    for (size_t i = 0; i < n_components; ++i) {
        free(components[i].positions.data);
        free(components[i].faces.data);
    }
    free(components);
    return rc;
}
