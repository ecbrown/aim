/*
 * aim/scene.h — Pure-C17 3D Molecular-Graph Scene Tracer & Exporters
 *               (Interactive Web JS, JSON, Publication SVG, Binary ECMA-363 U3D for 3D-PDF)
 *
 * Part of the libaim public API (umbrella header: aim.h).
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_SCENE_H
#define AIM_SCENE_H

#include "aim/observables.h"

#ifdef __cplusplus
extern "C" {
#endif

enum aim_scene_flags {
    AIM_SCENE_INCLUDE_CPS      = 1,
    AIM_SCENE_INCLUDE_BONDS    = 2,
    AIM_SCENE_INCLUDE_GRADFLOW = 4,
    AIM_SCENE_INCLUDE_IAS      = 8,
    AIM_SCENE_INCLUDE_CONTOURS = 16,
    AIM_SCENE_ALL              = 31
};

enum aim_scene_line_kind {
    AIM_SCENE_LINE_BOND_PATH = 1,
    AIM_SCENE_LINE_GRAD_FLOW = 2,
    AIM_SCENE_LINE_CONTOUR   = 3
};

typedef struct aim_scene_cp {
    int32_t signature;
    int32_t rank;
    double  xyz[3];
    double  rho;
    char    label[24];
} aim_scene_cp;

typedef struct aim_scene_polyline {
    int32_t kind;       /* enum aim_scene_line_kind */
    int32_t atom_a;
    int32_t atom_b;
    int32_t n_pts;
    int32_t pt_offset;  /* offset in points into line_pts_xyz[total_line_pts * 3] */
    double  level_val;
} aim_scene_polyline;

typedef struct aim_scene_mesh {
    int32_t  atom_a;
    int32_t  atom_b;
    int32_t  bcp_index;
    int32_t  n_verts;
    int32_t  n_tris;
    double  *verts_xyz; /* [3 * n_verts] */
    int32_t *tris_idx;  /* [3 * n_tris] */
} aim_scene_mesh;

typedef struct aim_scene {
    char                title[128];
    double              bounds_min[3];
    double              bounds_max[3];
    int32_t             n_atoms;
    double             *atom_Z;
    double             *atom_xyz;       /* [3 * n_atoms] */
    int32_t             n_cps;
    aim_scene_cp       *cps;
    int32_t             n_lines;
    aim_scene_polyline *lines;
    int32_t             total_line_pts;
    double             *line_pts_xyz;   /* [3 * total_line_pts] */
    int32_t             n_meshes;
    aim_scene_mesh     *meshes;
    int32_t             eval_mode;      /* enum aim_df_mode (0=df_polish, 1=exact, 2=df_only) */
} aim_scene;

AIM_API int32_t aim_scene_build(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const char *title_opt,
    uint32_t flags,
    aim_scene *out);

AIM_API void aim_scene_free(aim_scene *sc);

AIM_API int32_t aim_scene_export_json(
    const aim_scene *sc,
    const char *out_path);

AIM_API int32_t aim_scene_export_web_js(
    const aim_scene *sc,
    const char *key_slug,
    int32_t append_mode,
    const char *out_path);

AIM_API int32_t aim_scene_export_svg(
    const aim_scene *sc,
    const char *out_path);

/* Emit binary ECMA-363 Universal 3D (.u3d) stream for interactive rotatable 3D-PDF via media9. */
AIM_API int32_t aim_scene_export_u3d(
    const aim_scene *sc,
    const char *out_path);

#ifdef __cplusplus
}
#endif

#endif /* AIM_SCENE_H */
