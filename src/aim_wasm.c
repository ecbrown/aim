/*
 * aim_wasm.c — WebAssembly (wasm32-wasi) Entry Points for Browser & Node.js Execution
 *
 * Exposes pure-C17 topological critical-point search, adaptive basin integration,
 * pointwise observables, and JSON/scene export without OS threads or dynamic loading.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define AIM_WASM_VER_STR AIM_VERSION_STRING /* the version of the header it is compiled against (export.h) */

#if defined(__wasm__)
#  define AIM_WASM_EXPORT __attribute__((visibility("default")))
#else
#  define AIM_WASM_EXPORT
#endif

static char *aim_wasm_dup_str(const char *s)
{
    if (!s) return NULL;
    size_t n = strlen(s);
    char *p = (char *)malloc(n + 1u);
    if (!p) return NULL;
    memcpy(p, s, n + 1u);
    return p;
}

static int aim_wasm_append(char **buf, size_t *len, size_t *cap, const char *fmt, ...)
{
    va_list ap, measure;
    va_start(ap, fmt);
    va_copy(measure, ap);
    int n = vsnprintf(NULL, 0, fmt, measure);
    va_end(measure);
    if (n < 0 || (size_t)n >= SIZE_MAX - *len) {
        va_end(ap);
        return 0;
    }
    size_t need = *len + (size_t)n + 1;
    if (need > *cap) {
        size_t next = *cap && *cap < SIZE_MAX / 2 ? 2 * *cap : need;
        if (next < need) next = need;
        char *b = realloc(*buf, next);
        if (!b) { va_end(ap); return 0; }
        *buf = b;
        *cap = next;
    }
    int written = vsnprintf(*buf + *len, *cap - *len, fmt, ap);
    va_end(ap);
    if (written != n) return 0;
    *len += (size_t)n;
    return 1;
}

static const char *aim_wasm_number(double x, char text[32])
{
    if (!isfinite(x)) return "null";
    snprintf(text, 32, "%.17g", x);
    return text;
}

struct aim_wasm_progress_state {
    const char *stage;
    const char *phase;
};

/* Use standard WASI stderr so a browser can relay progress without adding
 * an import that other WebAssembly hosts would have to implement. */
static void aim_wasm_progress(const char *stage, double fraction, int32_t done, int32_t total)
{
    fprintf(stderr, "AIM_PROGRESS %s %.6f %d %d\n", stage, fraction, (int)done, (int)total);
}

static void aim_wasm_progress_event(const aim_progress_event *event, void *user)
{
    const struct aim_wasm_progress_state *state = user;
    if (state->phase && strcmp(state->phase, event->phase) == 0)
        aim_wasm_progress(state->stage, event->fraction, event->step_done, event->step_total);
}

static void aim_wasm_progress_stage(struct aim_wasm_progress_state *state, const char *stage, const char *phase)
{
    if (!state) return;
    state->stage = stage;
    state->phase = phase;
    aim_wasm_progress(stage, phase ? 0 : -1, 0, 0);
}

static int aim_wasm_xyz(char **out, size_t *len, size_t *cap, const double xyz[3])
{
    char text[3][32];
    return aim_wasm_append(out, len, cap, "[%s,%s,%s]",
                          aim_wasm_number(xyz[0], text[0]), aim_wasm_number(xyz[1], text[1]),
                          aim_wasm_number(xyz[2], text[2]));
}

struct aim_wasm_slice {
    double origin[3], u[3], v[3], span, reference;
    const char *kind;
    const char *label;
    int cp_index, axis;
    int basin_section_index;
};

static void aim_wasm_cross(const double a[3], const double b[3], double result[3])
{
    result[0] = a[1] * b[2] - a[2] * b[1];
    result[1] = a[2] * b[0] - a[0] * b[2];
    result[2] = a[0] * b[1] - a[1] * b[0];
}

static int aim_wasm_sample_hydride_mirror(const aim_wfn *wfn, const struct aim_wasm_slice *plane,
                                        const double normal[3])
{
    static const double offsets[][3] = {
        {0, 0, .22}, {.6, -.4, .32}, {-.8, .25, .63},
        {1.1, -1.1, .48}, {-1.2, -1.2, .55}, {.15, -1.4, 1.1}
    };
    for (size_t i = 0; i < sizeof(offsets) / sizeof(offsets[0]); ++i) {
        double rho[2];
        for (int side = 0; side < 2; ++side) {
            double p[3], normal_offset = (side ? 1 : -1) * offsets[i][2];
            for (int k = 0; k < 3; ++k) {
                p[k] = plane->origin[k] + offsets[i][0] * plane->u[k] +
                       offsets[i][1] * plane->v[k] + normal_offset * normal[k];
            }
            double value[10];
            int32_t rc = aim_eval_density_jet(wfn, p, 0, value, NULL, NULL, NULL);
            if ((rc != AIM_OK && rc != AIM_ERR_PRECISION) || !isfinite(value[0])) return 0;
            rho[side] = value[0];
        }
        if (fabs(rho[0] - rho[1]) > 2e-6 * fmax(1e-6, fmax(rho[0], rho[1]))) return 0;
    }
    return 1;
}

static int aim_wasm_write_contour_segments(char **out, size_t *len, size_t *cap, const aim_scene *contours)
{
    int first = 1;
    for (int32_t i = 0; i < contours->n_lines; ++i) {
        const aim_scene_polyline *line = &contours->lines[i];
        for (int32_t k = 1; k < line->n_pts; ++k) {
            const double *p0 = contours->line_pts_xyz + 3 * (line->pt_offset + k - 1);
            const double *p1 = contours->line_pts_xyz + 3 * (line->pt_offset + k);
            if (!aim_wasm_append(out, len, cap, "%s[%.9g,", first ? "" : ",", line->level_val) ||
                !aim_wasm_xyz(out, len, cap, p0) || !aim_wasm_append(out, len, cap, ",") ||
                !aim_wasm_xyz(out, len, cap, p1) || !aim_wasm_append(out, len, cap, "]")) return 0;
            first = 0;
        }
    }
    return 1;
}

static int32_t aim_wasm_write_slice(aim_ctx *ctx, char **out, size_t *len, size_t *cap, const aim_wfn *wfn,
                                    const aim_scene *scene, const struct aim_wasm_slice *plane, int index)
{
    aim_scene contours = {0}, negative_laplacian = {0};
    static const double relative[] = {.42, .62, .79, .91, 1, 1.10, 1.25, 1.50, 1.88};
    double levels[sizeof(relative) / sizeof(relative[0])];
    const double *thresholds = aim_scene_contour_levels;
    size_t n = sizeof(aim_scene_contour_levels) / sizeof(aim_scene_contour_levels[0]);
    if (plane->reference > 0) {
        n = sizeof(relative) / sizeof(relative[0]);
        for (size_t i = 0; i < n; ++i) levels[i] = relative[i] * plane->reference;
        thresholds = levels;
    }
    int32_t rc = aim_scene_add_plane_contours(ctx, &contours, &negative_laplacian, wfn, plane->origin, plane->u,
                                              plane->v, plane->span, thresholds, n);
    if (rc != AIM_OK) {
        aim_scene_free(&contours);
        aim_scene_free(&negative_laplacian);
        return rc;
    }
    int ok = aim_wasm_append(out, len, cap,
            "%s{\"kind\":\"%s\",\"label\":\"%s\",\"cp_index\":%d,\"axis\":%d,\"span\":%.9g,\"reference\":%.9g,\"origin\":",
            index ? "," : "", plane->kind, plane->label ? plane->label : "plane",
            plane->cp_index, plane->axis, plane->span, plane->reference) &&
        aim_wasm_xyz(out, len, cap, plane->origin) && aim_wasm_append(out, len, cap, ",\"u\":") &&
        aim_wasm_xyz(out, len, cap, plane->u) && aim_wasm_append(out, len, cap, ",\"v\":") &&
        aim_wasm_xyz(out, len, cap, plane->v) && aim_wasm_append(out, len, cap, ",\"segments\":[") &&
        aim_wasm_write_contour_segments(out, len, cap, &contours) &&
        aim_wasm_append(out, len, cap, "],\"negative_laplacian_segments\":[") &&
        aim_wasm_write_contour_segments(out, len, cap, &negative_laplacian) &&
        aim_wasm_append(out, len, cap, "]");
    if (ok && plane->basin_section_index >= 0 && plane->basin_section_index < scene->n_basin_sections) {
        const aim_scene_basin_section *section = &scene->basin_sections[plane->basin_section_index];
        ok = aim_wasm_append(out, len, cap,
                ",\"basin_section\":{\"schema_version\":1,\"method\":\"adaptive_density_gradient_ascent\","
                "\"status\":\"%s\",\"columns\":%d,\"rows\":%d,\"order\":\"v-major\","
                "\"boundary_note\":\"Density-gradient basins extend beyond these plane cuts. Only the declared finite rectangular sampling windows are coloured; these cuts are not closed basin surfaces.\","
                "\"u_min\":%.9g,\"u_max\":%.9g,\"v_min\":%.9g,\"v_max\":%.9g,\"owners\":[",
                scene->n_basin_attractors > 0 ? "owners_sampled" : "no_listed_attractors",
                section->columns, section->rows, section->u_min, section->u_max, section->v_min, section->v_max);
        const size_t n_owner = (size_t)section->columns * (size_t)section->rows;
        for (size_t i = 0; ok && i < n_owner; ++i) {
            const int32_t owner = section->owners[i];
            ok = aim_wasm_append(out, len, cap, "%s%s", i ? "," : "",
                                 owner >= 0 && owner < scene->n_basin_attractors ? "" : "null");
            if (ok && owner >= 0 && owner < scene->n_basin_attractors)
                ok = aim_wasm_append(out, len, cap, "%d", (int)owner);
        }
        if (ok) ok = aim_wasm_append(out, len, cap, "]}");
    }
    if (ok) ok = aim_wasm_append(out, len, cap, "}");
    aim_scene_free(&contours);
    aim_scene_free(&negative_laplacian);
    return ok ? AIM_OK : AIM_ERR_NOMEM;
}

static int32_t aim_wasm_prepare_slices(const aim_wfn *wfn, const aim_scene *sc,
                                       const aim_cp *cps, int32_t n_cps,
                                       struct aim_wasm_slice planes[12], int *n_planes)
{
    enum { MAX_PLANES = 12 };
    memset(planes, 0, sizeof(*planes) * MAX_PLANES);
    double center[3], u[3], v[3];
    aim_scene_pick_plane(sc, center, u, v);
    int count = 0;
    for (int p = 0; p < wfn->n_bk_mirror_planes; ++p) {
        int axis = 0;
        while (axis < 3 && wfn->bk_mirror_normals[p][axis] == 0) ++axis;
        if (count == MAX_PLANES) break;
        if (axis == 3) continue;
        struct aim_wasm_slice *plane = &planes[count++];
        plane->kind = "mirror";
        plane->label = "certified mirror plane";
        plane->axis = axis;
        plane->cp_index = -1;
        plane->basin_section_index = -1;
        memcpy(plane->origin, center, sizeof(center));
        plane->origin[axis] = wfn->bk_mirror_cbar[axis];
        plane->u[(axis + 1) % 3] = 1;
        plane->v[(axis + 2) % 3] = 1;
        plane->span = aim_scene_contour_span(sc, plane->origin, plane->u, plane->v);
    }
    /* A proved signed permutation that exchanges two axes and fixes the
     * third is a reflection if the two exchanged axes have the same sign. */
    for (int p = 0; p < wfn->n_bk_signed_permutations && count < MAX_PLANES; ++p) {
        const aim_bk_signed_permutation *op = &wfn->bk_signed_permutations[p];
        for (int fixed = 0; fixed < 3; ++fixed) {
            int a = (fixed + 1) % 3, b = (fixed + 2) % 3;
            if (op->target_axis[fixed] != fixed || op->sign[fixed] != 1 ||
                op->target_axis[a] != b || op->target_axis[b] != a || op->sign[a] != op->sign[b]) continue;
            struct aim_wasm_slice *plane = &planes[count++];
            plane->kind = "mirror";
            plane->label = "certified mirror plane";
            plane->axis = -1;
            plane->cp_index = -1;
            plane->basin_section_index = -1;
            memcpy(plane->origin, wfn->bk_signed_permutation_center, sizeof(plane->origin));
            plane->u[fixed] = 1;
            plane->v[a] = sqrt(0.5);
            plane->v[b] = op->sign[a] * plane->v[a];
            plane->span = aim_scene_contour_span(sc, plane->origin, plane->u, plane->v);
            break;
        }
    }
    double right[3], up[3], normal[3], origin[3];
    if (count <= MAX_PLANES - 2 && aim_scene_bent_hydride_axes(sc, right, up, origin)) {
        aim_wasm_cross(right, up, normal);
        for (int side = 0; side < 2; ++side) {
            const double *plane_normal = side ? right : normal;
            int duplicate = 0;
            for (int i = 0; i < count; ++i) {
                double n[3];
                aim_wasm_cross(planes[i].u, planes[i].v, n);
                if (fabs(aim_scene_dot(plane_normal, n)) > 1 - 1e-8) duplicate = 1;
            }
            if (duplicate) continue;
            struct aim_wasm_slice plane = {.kind = "sampled_mirror",
                                           .label = side ? "perpendicular-bisector plane (reflection sampled)"
                                                         : "molecular plane (reflection sampled)",
                                           .axis = -1, .cp_index = -1, .basin_section_index = -1};
            memcpy(plane.origin, origin, sizeof(origin));
            memcpy(plane.u, side ? normal : right, sizeof(right));
            memcpy(plane.v, up, sizeof(up));
            plane.span = aim_scene_contour_span(sc, origin, plane.u, plane.v);
            if (aim_wasm_sample_hydride_mirror(wfn, &plane, plane_normal)) planes[count++] = plane;
        }
    }
    if (count == 0) {
        struct aim_wasm_slice *plane = &planes[count++];
        plane->kind = "molecular";
        plane->label = "molecular plane";
        plane->axis = -1;
        plane->cp_index = -1;
        plane->basin_section_index = -1;
        memcpy(plane->origin, center, sizeof(center));
        memcpy(plane->u, u, sizeof(u));
        memcpy(plane->v, v, sizeof(v));
        plane->span = aim_scene_contour_span(sc, center, u, v);
    }
    for (int32_t i = 0; i < n_cps && count < MAX_PLANES; ++i) {
        const aim_cp *cp = &cps[i];
        if (cp->rank != 3 || (cp->signature != -1 && cp->signature != 1) || !(cp->rho > 0)) continue;
        double rho, matrix[9], vectors[9], values[3];
        if (aim_scene_wfn_source_eval((void *)wfn, cp->xyz, 2, NULL, &rho, NULL, matrix) != AIM_OK ||
            !isfinite(rho) || !(rho > 0) ||
            aim_dsyev(3, matrix, values, vectors) != AIM_OK ||
            !(values[0] < 0 && values[2] > 0)) continue;
        struct aim_wasm_slice *plane = &planes[count++];
        plane->kind = "saddle";
        plane->label = "critical-point saddle plane";
        plane->axis = -1;
        plane->cp_index = (int)i;
        plane->basin_section_index = -1;
        plane->span = .6;
        plane->reference = rho;
        memcpy(plane->origin, cp->xyz, sizeof(plane->origin));
        for (int k = 0; k < 3; ++k) {
            plane->u[k] = vectors[3 * k + 2];
            plane->v[k] = vectors[3 * k];
        }
    }
    double water_right[3], water_up[3], water_normal[3];
    if (aim_scene_bent_hydride_axes(sc, water_right, water_up, NULL)) {
        aim_wasm_cross(water_right, water_up, water_normal);
        for (int i = 0; i < count; ++i) {
            if (strcmp(planes[i].kind, "saddle") == 0 || strcmp(planes[i].kind, "sampled_mirror") == 0) continue;
            double plane_normal[3];
            aim_wasm_cross(planes[i].u, planes[i].v, plane_normal);
            if (fabs(aim_scene_dot(plane_normal, water_normal)) > 1.0 - 1e-8)
                planes[i].label = "molecular plane (certified reflection)";
            else if (fabs(aim_scene_dot(plane_normal, water_right)) > 1.0 - 1e-8)
                planes[i].label = "perpendicular-bisector plane (certified reflection)";
        }
    }
    *n_planes = count;
    return AIM_OK;
}

static int32_t aim_wasm_sample_slice_basins(aim_ctx *ctx, const aim_wfn *wfn,
                                            const aim_cp *cps, int32_t n_cps,
                                            struct aim_wasm_slice *planes, int n_planes, aim_scene *scene)
{
    enum { GRID = 97 };
    int32_t n_sections = 0;
    for (int i = 0; i < n_planes; ++i) if (strcmp(planes[i].kind, "saddle") != 0) ++n_sections;
    if (n_sections == 0) return AIM_OK;
    aim_scene_basin_section *sections = calloc((size_t)n_sections, sizeof(*sections));
    if (!sections) return AIM_ERR_NOMEM;
    int32_t section_index = 0;
    for (int i = 0; i < n_planes; ++i) {
        if (strcmp(planes[i].kind, "saddle") == 0) continue;
        aim_scene_basin_section *section = &sections[section_index];
        snprintf(section->label, sizeof(section->label), "%s", planes[i].label ? planes[i].label : "plane");
        memcpy(section->origin, planes[i].origin, sizeof(section->origin));
        memcpy(section->u, planes[i].u, sizeof(section->u));
        memcpy(section->v, planes[i].v, sizeof(section->v));
        section->u_min = section->v_min = -planes[i].span;
        section->u_max = section->v_max = planes[i].span;
        section->columns = section->rows = GRID;
        planes[i].basin_section_index = section_index++;
    }
    return aim_scene_add_basin_sections_for_planes(ctx, wfn, cps, n_cps, NULL, sections, n_sections, scene);
}

static int aim_wasm_slices(aim_ctx *ctx, char **out, size_t *len, size_t *cap, const aim_wfn *wfn,
                           const aim_scene *scene, struct aim_wasm_slice *planes, int n_planes,
                           struct aim_wasm_progress_state *progress)
{
    if (!aim_wasm_append(out, len, cap, ",\"slices\":[")) return 0;
    if (progress) aim_wasm_progress("contours", 0, 0, n_planes);
    int written = 0;
    int32_t contour_status = AIM_OK;
    for (int i = 0; i < n_planes; ++i) {
        int32_t rc = aim_wasm_write_slice(ctx, out, len, cap, wfn, scene, &planes[i], written);
        if (rc == AIM_ERR_NOMEM) return 0;
        if (rc == AIM_OK) ++written;
        else contour_status = rc;
        if (progress) aim_wasm_progress("contours", (double)(i + 1) / n_planes, i + 1, n_planes);
    }
    return aim_wasm_append(out, len, cap, "],\"contour_status\":%d", (int)contour_status);
}

static int aim_wasm_graph(char **out, size_t *len, size_t *cap, const aim_scene *sc,
                          int32_t basin_status, int32_t ias_status)
{
    if (!aim_wasm_append(out, len, cap, ",\n  \"graph\": {\"atoms\":[")) return 0;
    for (int32_t a = 0; a < sc->n_atoms; ++a) {
        char z[32];
        if (!aim_wasm_append(out, len, cap, "%s{\"Z\":%s,\"xyz\":", a ? "," : "",
                             aim_wasm_number(sc->atom_Z[a], z)) ||
            !aim_wasm_xyz(out, len, cap, sc->atom_xyz + 3 * a) ||
            !aim_wasm_append(out, len, cap, "}")) return 0;
    }
    double right[3], up[3];
    if (aim_scene_bent_hydride_axes(sc, right, up, NULL)) {
        if (!aim_wasm_append(out, len, cap, "],\"camera_axes\":[") ||
            !aim_wasm_xyz(out, len, cap, right) || !aim_wasm_append(out, len, cap, ",") ||
            !aim_wasm_xyz(out, len, cap, up)) return 0;
    }
    if (!aim_wasm_append(out, len, cap, "],\"paths\":[")) return 0;
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        const aim_scene_polyline *line = &sc->lines[i];
        if (!aim_wasm_append(out, len, cap, "%s[", i ? "," : "")) return 0;
        for (int32_t j = 0; j < line->n_pts; ++j) {
            if ((j && !aim_wasm_append(out, len, cap, ",")) ||
                !aim_wasm_xyz(out, len, cap, sc->line_pts_xyz + 3 * (line->pt_offset + j))) return 0;
        }
        if (!aim_wasm_append(out, len, cap, "]")) return 0;
    }
    if (!aim_wasm_append(out, len, cap, "],\"path_dashed\":[")) return 0;
    for (int32_t i = 0; i < sc->n_lines; ++i) {
        if (!aim_wasm_append(out, len, cap, "%s%d", i ? "," : "", (int)aim_scene_line_is_dashed(sc, i))) return 0;
    }
    if (!aim_wasm_append(out, len, cap, "],\"lone_pair_candidates\":[")) return 0;
    for (int32_t i = 0; i < sc->n_lone_pair_candidates; ++i) {
        const aim_scene_lone_pair_candidate *candidate = &sc->lone_pair_candidates[i];
        if (!aim_wasm_append(out, len, cap, "%s{\"atom_index\":%d,\"negative_laplacian\":%.9g,\"xyz\":",
                             i ? "," : "", (int)candidate->atom_index, candidate->negative_laplacian) ||
            !aim_wasm_xyz(out, len, cap, candidate->xyz) || !aim_wasm_append(out, len, cap, "}")) return 0;
    }
    if (!aim_wasm_append(out, len, cap,
                         "],\"lone_pair_status\":%d,\"basin_status\":{\"code\":%d,\"status\":\"%s\"},"
                         "\"ias_status\":%d,\"basin_attractors\":[",
                         (int)sc->lone_pair_status, (int)basin_status,
                         basin_status != AIM_OK ? "refused" : (sc->n_basin_attractors > 0 ? "owners_sampled" : "no_listed_attractors"),
                         (int)ias_status)) return 0;
    for (int32_t i = 0; i < sc->n_basin_attractors; ++i) {
        const aim_scene_basin_attractor *attractor = &sc->basin_attractors[i];
        if (attractor->atom_index >= 0) {
            if (!aim_wasm_append(out, len, cap, "%s{\"id\":%d,\"atom_index\":%d,\"xyz\":",
                                 i ? "," : "", (int)i, (int)attractor->atom_index)) return 0;
        } else if (!aim_wasm_append(out, len, cap, "%s{\"id\":%d,\"atom_index\":null,\"xyz\":",
                                    i ? "," : "", (int)i)) {
            return 0;
        }
        if (!aim_wasm_xyz(out, len, cap, attractor->xyz) || !aim_wasm_append(out, len, cap, "}")) return 0;
    }
    if (!aim_wasm_append(out, len, cap, "],\"meshes\":[")) return 0;
    for (int32_t m = 0; m < sc->n_meshes; ++m) {
        const aim_scene_mesh *mesh = &sc->meshes[m];
        if (!aim_wasm_append(out, len, cap, "%s{\"atom_a\":%d,\"atom_b\":%d,\"bcp_index\":%d,\"verts\":[",
                             m ? "," : "", (int)mesh->atom_a, (int)mesh->atom_b, (int)mesh->bcp_index)) return 0;
        for (int32_t v = 0; v < mesh->n_verts; ++v) {
            if ((v && !aim_wasm_append(out, len, cap, ",")) ||
                !aim_wasm_xyz(out, len, cap, mesh->verts_xyz + 3 * v)) return 0;
        }
        if (!aim_wasm_append(out, len, cap, "],\"tris\":[")) return 0;
        for (int32_t t = 0; t < mesh->n_tris; ++t) {
            if (!aim_wasm_append(out, len, cap, "%s[%d,%d,%d]", t ? "," : "",
                                 (int)mesh->tris_idx[3 * t], (int)mesh->tris_idx[3 * t + 1],
                                 (int)mesh->tris_idx[3 * t + 2])) return 0;
        }
        if (!aim_wasm_append(out, len, cap, "]}")) return 0;
    }
    return aim_wasm_append(out, len, cap, "]");
}

static char *aim_wasm_report_wfx(const char *input, const aim_cp *cps,
                                 const aim_cp_search_report *report, const aim_atom_result *atoms,
                                 const aim_basin_report *errors, int32_t n_basins, int complete)
{
    char *out = aim_wasm_dup_str(input);
    if (!out) return NULL;
    size_t cap = strlen(out) + 1, len = aim_wfx_strip_result_sections(out, cap - 1);
    if (!aim_wasm_append(&out, &len, &cap,
            "\n<AIM Results Summary>\nstatus %s\nengine_version %s\n"
            "has_topology %d\nhas_basins %d\nhas_bie 0\nis_four_component 0\n"
            "has_approx_density 0\nhas_traced_paths 0\n</AIM Results Summary>\n",
            complete ? "completed" : "completed_with_warning", AIM_WASM_VER_STR,
            report->n_written > 0, n_basins > 0)) goto fail;
    if (report->n_written > 0) {
        if (!aim_wasm_append(&out, &len, &cap,
                "<AIM Critical Points>\n %d %d %d %d %d %d 1 %d %d %d %d %d %d %d %d %lld %lld %lld %lld\n",
                (int)report->n_written, (int)report->counts_nbrc[0], (int)report->counts_nbrc[1],
                (int)report->counts_nbrc[2], (int)report->counts_nbrc[3], (int)report->euler,
                (int)report->status_flags, (int)report->n_found, (int)report->n_written,
                (int)report->n_degenerate, (int)report->n_local_test_failed, (int)report->rounds,
                (int)report->n_new_last_round, (int)report->source_status, (long long)report->n_seeds,
                (long long)report->n_unconverged, (long long)report->n_left_region,
                (long long)report->n_below_floor)) goto fail;
        for (int32_t i = 0; i < report->n_written; ++i) {
            const aim_cp *cp = &cps[i];
            if (!aim_wasm_append(&out, &len, &cap, " %d %d %d %d %d %.17g %.17g %.17g %.17g %.17g"
                    " %.17g %.17g %.17g %.17g %.17g\n",
                    (int)(i + 1), (int)cp->rank, (int)cp->signature, (int)cp->type, (int)cp->local_test_passed,
                    cp->xyz[0], cp->xyz[1], cp->xyz[2], cp->rho, cp->grad_norm,
                    cp->hess_eig[0], cp->hess_eig[1], cp->hess_eig[2], cp->laplacian, cp->krawczyk_radius)) goto fail;
        }
        if (!aim_wasm_append(&out, &len, &cap, "</AIM Critical Points>\n")) goto fail;
    }
    if (n_basins > 0) {
        /* version 3 adds the K3 host column; a table without a held nucleus keeps version 2 */
        int any_host = 0;
        for (int32_t i = 0; i < n_basins; ++i) if (atoms[i].host_basin != 0) any_host = 1;
        if (!aim_wasm_append(&out, &len, &cap, "<AIM Atomic Basins>\n %d 0 %d %d\n",
                             (int)n_basins, errors != NULL, any_host ? 3 : 2)) goto fail;
        for (int32_t i = 0; i < n_basins; ++i) {
            const aim_atom_result *a = &atoms[i];
            const aim_basin_report *e = &errors[i];
            if (!aim_wasm_append(&out, &len, &cap,
                    " %lld %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g"
                    " nan nan %.17g %.17g %.17g %.17g %lld %d",
                    (long long)a->atom_index + 1, a->nuclear_charge, a->center[0], a->center[1], a->center[2],
                    a->N, a->q, a->dipole[0], a->dipole[1], a->dipole[2], a->volume, a->G, a->K, a->L,
                    a->dV_surf, a->lambda_loc, e->radial_error_N, e->radial_error_L,
                    (long long)e->n_points, (int)e->n_unconverged_panels)) goto fail;
            if (!aim_wasm_append(&out, &len, &cap, any_host ? " %d\n" : "\n", (int)a->host_basin)) goto fail;
        }
        if (!aim_wasm_append(&out, &len, &cap, "</AIM Atomic Basins>\n")) goto fail;
    }
    if (!aim_wasm_append(&out, &len, &cap, "<End of WFX File>\n")) goto fail;
    return out;
fail:
    free(out);
    return NULL;
}

static FILE *aim_wasm_scratch(const char *ext, char name[64])
{
    for (unsigned int i = 0; i < 1024; ++i) {
        snprintf(name, 64, "aim_wasm_scratch_%u.%s", i, ext);
        FILE *fp = fopen(name, "wbx");
        if (fp || errno != EEXIST) return fp;
    }
    return NULL;
}

AIM_WASM_EXPORT
const char *aim_wasm_version(void)
{
    return AIM_WASM_VER_STR;
}

AIM_WASM_EXPORT
void aim_wasm_free(void *ptr)
{
    free(ptr);
}

/* CONVENTIONS.md K3 for the per-nucleus rows: the nuclei that own no maximum of the search (host -2 for those that do), and
 * for each of the others the nucleus whose basin holds it (-1: on a zero-flux surface, or held by a basin that no nucleus
 * owns). Every nucleus owns its maximum when the search found none, as the rows were integrated before. */
static void aim_wasm_nuclear_hosts(const aim_wfn *wfn, const aim_cp *cps, int32_t n_cps, int32_t nat, int32_t *host)
{
    for (int32_t a = 0; a < nat; ++a) host[a] = -2;
    double *att = (double *)malloc(3u * (size_t)(n_cps > 0 ? n_cps : 1) * sizeof(double));
    int32_t n_att = 0;
    for (int32_t i = 0; att && i < n_cps; ++i) {
        if (cps[i].type != AIM_CP_ATTRACTOR) continue;
        memcpy(att + 3u * (size_t)n_att, cps[i].xyz, 3u * sizeof(double));
        ++n_att;
    }
    if (att && n_att >= 1) {
        aim_density_source src;
        memset(&src, 0, sizeof(src));
        src.eval = aim_mad_wfn_eval;
        src.user = (void *)wfn;
        src.n_scratch = 10 * (aim_int)(wfn->nao > 0 ? wfn->nao : 1);
        src.n_centers = nat;
        src.center_xyz = wfn->atom_xyz;
        if (aim_flow_nuclear_hosts(&src, n_att, att, nat, wfn->atom_xyz, wfn->atomic_Z, host) != AIM_OK) {
            for (int32_t a = 0; a < nat; ++a) host[a] = -2;
        }
    }
    free(att);
}

/* The rows of the attractor integration are the nuclei that own a maximum, in atom order, then the maxima that belong to no
 * nucleus (aim_integrate_density_basins). A nucleus without a maximum has no row: K3 gives its charge to the basin that
 * holds it, which is then multi-nuclear. Nothing is changed when the rows are not those of the nuclei that own a
 * maximum. */
static void aim_wasm_add_held_charge(const aim_wfn *wfn, const aim_cp *cps, int32_t n_cps, int32_t nat, int32_t n_rows,
                                     aim_atom_result *atoms)
{
    int32_t *host = (int32_t *)malloc((size_t)nat * sizeof(int32_t));
    int32_t *row_of = (int32_t *)malloc((size_t)nat * sizeof(int32_t));
    if (host && row_of) {
        aim_wasm_nuclear_hosts(wfn, cps, n_cps, nat, host);
        int32_t rank = 0, ok = 1;
        for (int32_t a = 0; a < nat; ++a) row_of[a] = (host[a] == -2 && wfn->atomic_Z[a] > 0.0) ? rank++ : -1;
        for (int32_t a = 0; a < nat && ok; ++a) {
            if (row_of[a] < 0) continue;
            if (row_of[a] >= n_rows || fabs(atoms[row_of[a]].nuclear_charge - wfn->atomic_Z[a]) > 1e-12) ok = 0;
        }
        for (int32_t a = 0; ok && a < nat; ++a) {
            if (host[a] < 0) continue;
            const int32_t j = row_of[host[a]];
            if (j < 0) continue;
            atoms[j].nuclear_charge += wfn->atomic_Z[a];
            atoms[j].q = atoms[j].nuclear_charge - atoms[j].N;
        }
    }
    free(host);
    free(row_of);
}

static char *aim_wasm_format_result_json(aim_ctx *ctx, const aim_wfn *wfn, int32_t integrate_basins,
                                         int32_t include_graph, const char *input_wfx,
                                         char **augmented_wfx, struct aim_wasm_progress_state *progress)
{
    int32_t nat = aim_wfn_natoms(wfn);
    if (nat < 1 || nat > INT32_MAX / 16) return NULL;
    int32_t max_cps = (nat * 16 > 64) ? (nat * 16) : 64;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    if (!cps) return NULL;
    aim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    aim_cp_search_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.rho_floor = 1e-6;
    opt.box_margin = 5.0;

    aim_wasm_progress_stage(progress, "topology", "topology");
    int32_t cp_rc = aim_search_critical_points(ctx, wfn, &opt, max_cps, cps, &rep);
    if ((cp_rc == AIM_OK || cp_rc == AIM_ERR_CONVERGE) && (rep.status_flags & AIM_CPS_DENSITY_AT_BOX)) {
        aim_wasm_progress_stage(progress, "expanded_topology", "topology");
        opt.box_margin *= 2;
        cp_rc = aim_search_critical_points(ctx, wfn, &opt, max_cps, cps, &rep);
    }
    int cp_warning = cp_rc != AIM_OK || (rep.status_flags &
        (AIM_CPS_TRUNCATED | AIM_CPS_SOURCE_FAILED | AIM_CPS_LOCAL_TEST_FAILED |
         AIM_CPS_STILL_FINDING | AIM_CPS_DENSITY_AT_BOX));

    aim_atom_result *atoms = NULL;
    aim_basin_report *errors = NULL;
    int32_t n_basins = 0;
    int32_t bas_rc = AIM_ERR_UNSUPPORTED;
    if (integrate_basins && nat > 0) {
        aim_wasm_progress_stage(progress, "basins", "basins");
        int32_t max_bas = nat + 16;
        atoms = (aim_atom_result *)calloc((size_t)max_bas, sizeof(aim_atom_result));
        if (augmented_wfx) errors = calloc((size_t)max_bas, sizeof(*errors));
        if (!atoms || (augmented_wfx && !errors)) bas_rc = AIM_ERR_NOMEM;
        else {
            if (integrate_basins >= 2) {
                bas_rc = AIM_OK;
                n_basins = nat;
                /* K3: a nucleus that owns no maximum has no basin to integrate; the basin that holds it carries its
                 * charge and its row stays empty (aim_k3_hold_nucleus_rows) */
                int32_t *host_nuc = (int32_t *)malloc((size_t)nat * sizeof(int32_t));
                if (!host_nuc) bas_rc = AIM_ERR_NOMEM;
                else aim_wasm_nuclear_hosts(wfn, cps, rep.n_written, nat, host_nuc);
                for (int32_t a = 0; host_nuc && a < nat; ++a) {
                    if (host_nuc[a] != -2) {
                        aim_k3_empty_nucleus_row(a, wfn->atomic_Z[a], &wfn->atom_xyz[3 * (size_t)a], 1, &atoms[a]);
                        continue;
                    }
                    int32_t rc = aim_integrate_atom_adaptive(ctx, wfn, a, 3e-3, 2e-2, 160, 1, &atoms[a], NULL);
                    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
                        bas_rc = rc;
                        break;
                    }
                    if (rc == AIM_ERR_CONVERGE) bas_rc = AIM_ERR_CONVERGE;
                }
                if (host_nuc && (bas_rc == AIM_OK || bas_rc == AIM_ERR_CONVERGE))
                    aim_k3_hold_nucleus_rows(nat, wfn->atomic_Z, host_nuc, nat, atoms);
                free(host_nuc);
            } else {
                aim_density_basins_report brep;
                memset(&brep, 0, sizeof(brep));
                bas_rc = aim_integrate_density_basins(ctx, wfn, &opt, 5e-3, 0, max_bas, atoms, errors, &brep);
                n_basins = brep.n_basins;
                if ((bas_rc == AIM_OK || bas_rc == AIM_ERR_CONVERGE) && n_basins > 0)
                    aim_wasm_add_held_charge(wfn, cps, rep.n_written, nat, n_basins, atoms);
            }
        }
    }

    char *out = NULL;
    size_t len = 0, cap = 0;
    char num[7][32];
    if (!aim_wasm_append(&out, &len, &cap,
        "{\n  \"version\": \"%s\",\n  \"n_atoms\": %d,\n  \"nelec_ref\": %s,\n"
        "  \"cp_status\": %d,\n  \"cp_flags\": %d,\n  \"cp_warning\": %s,\n"
        "  \"counts_nbrc\": [%d, %d, %d, %d],\n  \"euler\": %d,\n  \"cps\": [\n",
        AIM_WASM_VER_STR, (int)nat, aim_wasm_number(aim_wfn_nelec(wfn), num[0]), (int)cp_rc,
        (int)rep.status_flags, cp_warning ? "true" : "false",
        (int)rep.counts_nbrc[0], (int)rep.counts_nbrc[1], (int)rep.counts_nbrc[2], (int)rep.counts_nbrc[3],
        (int)rep.euler)) goto fail;

    for (int32_t i = 0; i < rep.n_written; ++i) {
        if (!aim_wasm_append(&out, &len, &cap,
            "    {\"type\": %d, \"rank\": %d, \"signature\": %d, \"xyz\": [%s, %s, %s], \"rho\": %s, \"laplacian\": %s, \"ellipticity\": %s}%s\n",
            (int)cps[i].type, (int)cps[i].rank, (int)cps[i].signature,
            aim_wasm_number(cps[i].xyz[0], num[0]), aim_wasm_number(cps[i].xyz[1], num[1]),
            aim_wasm_number(cps[i].xyz[2], num[2]), aim_wasm_number(cps[i].rho, num[3]),
            aim_wasm_number(cps[i].laplacian, num[4]),
            aim_wasm_number(cps[i].signature == -1 && cps[i].rank == 3 && cps[i].hess_eig[1] < 0.0
                            ? cps[i].hess_eig[0] / cps[i].hess_eig[1] - 1.0 : NAN, num[5]),
            (i + 1 < rep.n_written) ? "," : "")) goto fail;
    }
    if (!aim_wasm_append(&out, &len, &cap, "  ],\n")) goto fail;

    if (bas_rc != AIM_OK && bas_rc != AIM_ERR_CONVERGE) n_basins = 0;
    if (atoms && n_basins > 0) {
        double sum_N = 0.0, sum_BIE = 0.0;
        if (!aim_wasm_append(&out, &len, &cap, "  \"basin_status\": %d,\n  \"atoms\": [\n", (int)bas_rc)) goto fail;
        for (int32_t a = 0; a < n_basins; ++a) {
            const aim_atom_result *atom = &atoms[a];
            sum_N += atom->N;
            sum_BIE += atom->E_BIE;
            /* K3: host_basin is 1 + the row of the basin that holds a nucleus without a maximum of its own, -1 for a
             * nucleus on a zero-flux surface; it is left out for every other row */
            char host_key[48] = "";
            if (atom->host_basin != 0) snprintf(host_key, sizeof(host_key), ", \"host_basin\": %d", (int)atom->host_basin);
            if (!aim_wasm_append(&out, &len, &cap,
                "    {\"atom\": %d, \"Z\": %s, \"N\": %s, \"q\": %s, \"G\": %s, \"K\": %s, \"E_BIE\": %s, \"volume\": %s%s}%s\n",
                (int)(atom->atom_index + 1), aim_wasm_number(atom->nuclear_charge, num[0]), aim_wasm_number(atom->N, num[1]),
                aim_wasm_number(atom->q, num[2]), aim_wasm_number(atom->G, num[3]), aim_wasm_number(atom->K, num[4]),
                aim_wasm_number(atom->E_BIE, num[5]), aim_wasm_number(atom->volume, num[6]), host_key,
                (a + 1 < n_basins) ? "," : "")) goto fail;
        }
        if (!aim_wasm_append(&out, &len, &cap,
            "  ],\n  \"sum_N\": %s,\n  \"sum_E_BIE\": %s",
            aim_wasm_number(sum_N, num[0]), aim_wasm_number(sum_BIE, num[1]))) goto fail;
    } else {
        if (!aim_wasm_append(&out, &len, &cap, "  \"basin_status\": %d,\n  \"atoms\": []", (int)bas_rc)) goto fail;
    }
    if (include_graph) {
        aim_wasm_progress_stage(progress, "graph", NULL);
        aim_scene scene = {0};
        if (progress) aim_wasm_progress("lone_pairs", 0, 0, aim_wfn_natoms(wfn));
        int32_t ias_status = aim_scene_build_with_points(ctx, wfn, "WFX molecular graph",
                                                        AIM_SCENE_INCLUDE_BONDS | AIM_SCENE_INCLUDE_LONE_PAIRS |
                                                        AIM_SCENE_INCLUDE_IAS, cps, rep.n_written, &scene);
        int32_t graph_status = ias_status;
        if (ias_status != AIM_OK) {
            aim_scene_free(&scene);
            graph_status = aim_scene_build_with_points(ctx, wfn, "WFX molecular graph",
                                                       AIM_SCENE_INCLUDE_BONDS | AIM_SCENE_INCLUDE_LONE_PAIRS,
                                                       cps, rep.n_written, &scene);
            if (graph_status != AIM_OK) {
                aim_scene_free(&scene);
                graph_status = aim_scene_build_with_points(ctx, wfn, "WFX molecular graph", 0,
                                                           cps, rep.n_written, &scene);
            }
        }
        if (graph_status == AIM_OK) {
            if (progress) aim_wasm_progress("lone_pairs", 1, aim_wfn_natoms(wfn), aim_wfn_natoms(wfn));
            struct aim_wasm_slice planes[12];
            int n_planes = 0;
            int32_t basin_status = aim_wasm_prepare_slices(wfn, &scene, cps, rep.n_written, planes, &n_planes);
            if (basin_status == AIM_OK) {
                if (progress) aim_wasm_progress_stage(progress, "basins", NULL);
                basin_status = aim_wasm_sample_slice_basins(ctx, wfn, cps, rep.n_written, planes, n_planes, &scene);
            }
            int ok = aim_wasm_graph(&out, &len, &cap, &scene, basin_status, ias_status) &&
                     aim_wasm_slices(ctx, &out, &len, &cap, wfn, &scene, planes, n_planes, progress) &&
                     aim_wasm_append(&out, &len, &cap, "}");
            aim_scene_free(&scene);
            if (!ok) goto fail;
        }
        if (!aim_wasm_append(&out, &len, &cap, ",\n  \"graph_status\": %d", (int)graph_status)) goto fail;
    }
    if (!aim_wasm_append(&out, &len, &cap, "\n}\n")) goto fail;
    if (augmented_wfx && (rep.n_written > 0 || n_basins > 0)) {
        aim_wasm_progress_stage(progress, "saving", NULL);
        *augmented_wfx = aim_wasm_report_wfx(input_wfx, cps, &rep, atoms, errors, n_basins,
                        !cp_warning && (!integrate_basins || bas_rc == AIM_OK));
        if (!*augmented_wfx) goto fail;
    }
    free(errors);
    free(atoms);
    free(cps);
    return out;
fail:
    free(out); free(errors); free(atoms); free(cps);
    return NULL;
}

AIM_WASM_EXPORT
char *aim_wasm_analyze_geometry_report_to_json(
    int32_t n_atoms,
    const double *Z_arr,
    const double *xyz_arr,
    int32_t charge,
    int32_t mult,
    int32_t integrate_basins,
    int32_t include_graph)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return aim_wasm_dup_str("{\"error\": \"ctx\"}");
    double scf_e = 0.0;
    aim_wfn *wfn = aim_wfn_from_geometry(ctx, n_atoms, Z_arr, xyz_arr, charge, mult, &scf_e);
    if (!wfn) {
        aim_ctx_destroy(ctx);
        return aim_wasm_dup_str("{\"error\": \"scf\"}");
    }
    char *json = aim_wasm_format_result_json(ctx, wfn, integrate_basins, include_graph != 0,
                                              NULL, NULL, NULL);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return json ? json : aim_wasm_dup_str("{\"error\": \"nomem\"}");
}

AIM_WASM_EXPORT
char *aim_wasm_analyze_geometry_to_json(
    int32_t n_atoms,
    const double *Z_arr,
    const double *xyz_arr,
    int32_t charge,
    int32_t mult,
    int32_t integrate_basins)
{
    return aim_wasm_analyze_geometry_report_to_json(n_atoms, Z_arr, xyz_arr, charge, mult,
                                                     integrate_basins, 0);
}

static char *aim_wasm_run_wfx(const char *wfx_text, int32_t integrate_basins, char **augmented_wfx,
                              struct aim_wasm_progress_state *progress)
{
    if (!wfx_text || !*wfx_text) return aim_wasm_dup_str("{\"error\": \"empty\"}");
    int needs_conversion = augmented_wfx && !strstr(wfx_text, "<Number of Nuclei>");
    if (augmented_wfx && !needs_conversion &&
        (strstr(wfx_text, "<Frame>") || strstr(wfx_text, "<Periodic ") ||
         aim_wfx_is_spinor(wfx_text) || aim_wfx_is_four_component(wfx_text))) {
        return aim_wasm_dup_str("{\"error\": \"unsupported_wavefunction\"}");
    }
    int32_t rc = AIM_OK;
    aim_wasm_progress_stage(progress, "reading", NULL);
    aim_wfn *wfn = aim_wfx_load_wfn_buffer_internal(wfx_text, strlen(wfx_text), &rc);
    if (!wfn) {
        char msg[64];
        snprintf(msg, sizeof(msg), "{\"error\": \"wavefunction\", \"status\": %d}", (int)rc);
        return aim_wasm_dup_str(msg);
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) {
        aim_wfn_destroy(wfn);
        return aim_wasm_dup_str("{\"error\": \"ctx\"}");
    }
    if (progress) (void)aim_ctx_set_progress(ctx, aim_wasm_progress_event, progress);
    if (needs_conversion) aim_wasm_progress_stage(progress, "conversion", NULL);
    char *converted = needs_conversion ? aim_wfx_serialize_wfn(wfn, &rc) : NULL;
    char *json = NULL;
    if (rc == AIM_OK) {
        json = aim_wasm_format_result_json(ctx, wfn, integrate_basins, augmented_wfx != NULL,
                                         converted ? converted : wfx_text, augmented_wfx, progress);
    } else {
        char msg[64];
        snprintf(msg, sizeof(msg), "{\"error\": \"wfx_conversion\", \"status\": %d}", (int)rc);
        json = aim_wasm_dup_str(msg);
    }
    free(converted);
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    return json ? json : aim_wasm_dup_str("{\"error\": \"nomem\"}");
}

AIM_WASM_EXPORT
char *aim_wasm_analyze_wfx_to_json(const char *wfx_text, int32_t integrate_basins)
{
    return aim_wasm_run_wfx(wfx_text, integrate_basins, NULL, NULL);
}

AIM_WASM_EXPORT
char *aim_wasm_analyze_wfx_report(const char *wfx_text, int32_t integrate_basins, char **augmented_wfx)
{
    if (!augmented_wfx) return aim_wasm_dup_str("{\"error\": \"arguments\"}");
    *augmented_wfx = NULL;
    return aim_wasm_run_wfx(wfx_text, integrate_basins != 0, augmented_wfx, NULL);
}

AIM_WASM_EXPORT
char *aim_wasm_analyze_wfx_report_progress(const char *wfx_text, int32_t integrate_basins, char **augmented_wfx)
{
    if (!augmented_wfx) return aim_wasm_dup_str("{\"error\": \"arguments\"}");
    *augmented_wfx = NULL;
    struct aim_wasm_progress_state progress = {0};
    return aim_wasm_run_wfx(wfx_text, integrate_basins != 0, augmented_wfx, &progress);
}

AIM_WASM_EXPORT
char *aim_wasm_scene_from_geometry_mode_json(
    int32_t n_atoms,
    const double *Z_arr,
    const double *xyz_arr,
    int32_t charge,
    int32_t mult,
    int32_t df_mode)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) return aim_wasm_dup_str("{\"error\": \"ctx\"}");
    if (aim_ctx_set_df_mode(ctx, df_mode) != AIM_OK) {
        aim_ctx_destroy(ctx);
        return aim_wasm_dup_str("{\"error\": \"df_mode\"}");
    }
    double scf_e = 0.0;
    aim_wfn *wfn = aim_wfn_from_geometry(ctx, n_atoms, Z_arr, xyz_arr, charge, mult, &scf_e);
    if (!wfn) {
        aim_ctx_destroy(ctx);
        return aim_wasm_dup_str("{\"error\": \"scf\"}");
    }
    aim_scene sc;
    if (aim_scene_build(ctx, wfn, "Interactive AIM Scene",
                        AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS | AIM_SCENE_INCLUDE_CONTOURS, &sc) != AIM_OK) {
        aim_wfn_destroy(wfn);
        aim_ctx_destroy(ctx);
        return aim_wasm_dup_str("{\"error\": \"scene\"}");
    }
    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    char tmp_path[64];
    FILE *reserved = aim_wasm_scratch("json", tmp_path);
    if (!reserved) { aim_scene_free(&sc); return aim_wasm_dup_str("{\"error\": \"io\"}"); }
    if (fclose(reserved) != 0 || aim_scene_export_json(&sc, tmp_path) != AIM_OK) {
        remove(tmp_path);
        aim_scene_free(&sc);
        return aim_wasm_dup_str("{\"error\": \"io\"}");
    }
    aim_scene_free(&sc);
    FILE *fp = fopen(tmp_path, "rb");
    if (!fp) { remove(tmp_path); return aim_wasm_dup_str("{\"error\": \"io\"}"); }
    long sz = fseek(fp, 0, SEEK_END) == 0 ? ftell(fp) : -1;
    if (fseek(fp, 0, SEEK_SET) != 0) sz = -1;
    char *buf = (sz > 0) ? (char *)malloc((size_t)sz + 1u) : NULL;
    if (buf) {
        size_t nr = fread(buf, 1u, (size_t)sz, fp);
        if (nr != (size_t)sz) { free(buf); buf = NULL; }
        else buf[nr] = '\0';
    }
    fclose(fp);
    remove(tmp_path);
    return buf ? buf : aim_wasm_dup_str("{\"error\": \"nomem\"}");
}

AIM_WASM_EXPORT
char *aim_wasm_scene_from_geometry_json(
    int32_t n_atoms,
    const double *Z_arr,
    const double *xyz_arr,
    int32_t charge,
    int32_t mult)
{
    return aim_wasm_scene_from_geometry_mode_json(
        n_atoms, Z_arr, xyz_arr, charge, mult, AIM_DF_MODE_POLISH);
}

#if defined(__wasm__)
AIM_WASM_EXPORT
void *aim_wasm_alloc(int32_t bytes)
{
    return (bytes > 0) ? calloc(1, (size_t)bytes) : NULL;
}

AIM_WASM_EXPORT
int32_t aim_wasm_selftest(void)
{
    const double Z[3] = {8.0, 1.0, 1.0};
    const double xyz[9] = {
        0.0, 0.0, 0.224,
        0.0, 1.430, -0.897,
        0.0, -1.430, -0.897
    };
    char *js = aim_wasm_analyze_geometry_to_json(3, Z, xyz, 0, 1, 1);
    if (!js) return 1;
    int ok = (strstr(js, "\"counts_nbrc\": [3, 2, 0, 0]") != NULL) && (strstr(js, "\"sum_N\": ") != NULL);
    if (ok) {
        printf("%s", js);
    }
    aim_wasm_free(js);
    return ok ? 0 : 2;
}
#endif
