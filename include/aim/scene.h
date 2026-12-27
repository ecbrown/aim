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
    AIM_SCENE_INCLUDE_BASIN_SECTIONS = 32,
    AIM_SCENE_INCLUDE_SYMMETRY_PLANES = 64,
    AIM_SCENE_INCLUDE_LONE_PAIRS = 128,
    AIM_SCENE_CLASSIC_ALL      = 31,
    AIM_SCENE_ALL              = 95,
    AIM_SCENE_ALL_WITH_BASINS  = 63,
    AIM_SCENE_ALL_WITH_BASINS_AND_SYMMETRY = 127,
    AIM_SCENE_ALL_WITH_LONE_PAIRS = 223,
    AIM_SCENE_ALL_WITH_BASINS_AND_SYMMETRY_AND_LONE_PAIRS = 255
};

enum aim_scene_lone_pair_search_state {
    AIM_SCENE_LONE_PAIR_NOT_REQUESTED = 0,
    AIM_SCENE_LONE_PAIR_COMPLETED_FINITE_SEARCH = 1,
    AIM_SCENE_LONE_PAIR_PARTIAL = 2,
    AIM_SCENE_LONE_PAIR_UNSUPPORTED = 3,
    AIM_SCENE_LONE_PAIR_NOT_APPLICABLE = 4,
    AIM_SCENE_LONE_PAIR_FAILED = 5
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

typedef struct aim_scene_basin_attractor {
    int32_t atom_index; /* matching nuclear attractor, or -1 for a nonnuclear attractor */
    double  xyz[3];
} aim_scene_basin_attractor;

typedef struct aim_scene_basin_section {
    char    label[40];
    double  origin[3];
    double  u[3];
    double  v[3];
    double  u_min;
    double  u_max;
    double  v_min;
    double  v_max;
    int32_t columns;
    int32_t rows;
    int32_t *owners; /* [columns * rows], v-major; -1 means that ascent did not resolve to a listed attractor */
} aim_scene_basin_section;

typedef struct aim_scene_symmetry_plane {
    int32_t operation_index;
    int32_t axial_family_representative;
    char    label[128];
    double  origin[3];
    double  normal[3];
    double  vertices_xyz[12]; /* four corners of the finite display quad */
} aim_scene_symmetry_plane;

typedef struct aim_scene_lone_pair_candidate {
    int32_t atom_index;          /* zero-based atom index whose density has the nonbonding candidate */
    double  xyz[3];              /* bohr */
    double  negative_laplacian;  /* electrons / bohr^5; local maximum of -Laplacian(rho), not pair population */
} aim_scene_lone_pair_candidate;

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
    int32_t                      n_basin_attractors;
    aim_scene_basin_attractor   *basin_attractors;
    int32_t                      n_basin_sections;
    aim_scene_basin_section     *basin_sections;
    int32_t                      symmetry_operations;
    char                         symmetry_group[16];
    int32_t                      n_symmetry_planes;
    aim_scene_symmetry_plane    *symmetry_planes;
    int32_t                          lone_pair_search_state; /* enum aim_scene_lone_pair_search_state */
    int32_t                          lone_pair_status;       /* raw enum aim_status; AIM_OK for complete/not-applicable */
    int32_t                          n_lone_pair_atoms_searched;
    int32_t                          n_lone_pair_candidates;
    aim_scene_lone_pair_candidate  *lone_pair_candidates;
    double                          *line_laplacian; /* [n_lines] Laplacian of the density (e/bohr^5) at the critical point of
                                                      * a bond path, NaN on any other line; NULL when it is not known.
                                                      * A bond path is drawn dashed where it is positive. */
} aim_scene;

/* 1 when line i is a bond path whose critical point has a positive Laplacian (charge depleted there): drawn dashed.
 * 0 for a negative or unknown Laplacian and for every other kind of line: drawn solid. */
AIM_API int32_t aim_scene_line_is_dashed(const aim_scene *sc, int32_t i);

AIM_API int32_t aim_scene_build(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const char *title_opt,
    uint32_t flags,
    aim_scene *out);

/* A scene from what a completed project stores (nuclei, critical points, traced bond paths), without evaluating its
 * density: for projects aim_scene_build cannot evaluate, such as four-component J0 projects. Only
 * AIM_SCENE_INCLUDE_CPS and AIM_SCENE_INCLUDE_BONDS are available; any other layer returns AIM_ERR_UNSUPPORTED, as does a
 * project without stored topology or bond paths. */
AIM_API int32_t aim_scene_build_stored(
    const char *h5_path,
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
