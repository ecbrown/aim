/*
 * test_h5_graph_refine.c — Early /aim/molecular_graph, Subset Refine, Cartesian/Angular IAS,
 *                          Cartesian NO/Field Grid & Cube Export, Symmetric .aimh5<->.wfx<->.json,
 *                          and Pure-C17 Scene (.js, .json, .svg, ECMA-363 .u3d) Verification.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(_WIN32)
#  include <process.h>
#  define AIM_T_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_T_PID() ((int)getpid())
#endif

#ifdef AIM_HAVE_HDF5
#  include <hdf5.h>

static int read_ias_points(hid_t group, const char *dataset, double *out)
{
    hid_t d = H5Dopen2(group, dataset, H5P_DEFAULT);
    if (d < 0) return 0;
    hid_t space = H5Dget_space(d);
    hsize_t dims[2] = {0};
    int ok = space >= 0 && H5Sget_simple_extent_ndims(space) == 2 &&
             H5Sget_simple_extent_dims(space, dims, NULL) == 2 && dims[0] == 768 && dims[1] == 3 &&
             H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) >= 0;
    if (space >= 0) H5Sclose(space);
    H5Dclose(d);
    return ok;
}

static int check_ias(const char *path, const double *origin)
{
    hid_t f = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (f < 0) return 0;
    hid_t g = H5Gopen2(f, "/molecules/root/aim/ias", H5P_DEFAULT);
    double xyz[768 * 3], ang[768 * 3], normals[768 * 3];
    int ok = g >= 0 && read_ias_points(g, "ias_xyz", xyz) &&
             read_ias_points(g, "ias_theta_phi_r", ang) && read_ias_points(g, "ias_normals_xyz", normals);
    for (size_t q = 0; ok && q < 768; ++q) {
        const double *p = xyz + 3u * q, *a = ang + 3u * q, *n = normals + 3u * q;
        const double rxy = a[2] * sin(a[0]);
        ok = hypot(hypot(n[0], n[1]), n[2]) > 0.0 &&
             fabs(p[0] - origin[0] - rxy * cos(a[1])) < 1e-12 &&
             fabs(p[1] - origin[1] - rxy * sin(a[1])) < 1e-12 &&
             fabs(p[2] - origin[2] - a[2] * cos(a[0])) < 1e-12;
    }
    if (g >= 0) H5Gclose(g);
    H5Fclose(f);
    return ok;
}

struct graph_write_fault {
    const char *path, *backup;
    int state;
};

static void hide_graph_file(const aim_progress_event *event, void *user)
{
    struct graph_write_fault *fault = user;
    if (strcmp(event->phase, "paths") != 0) return;
    if (event->step_done == 0 && fault->state == 0 && rename(fault->path, fault->backup) == 0) {
        fault->state = 1;
    } else if (event->step_done == 1 && fault->state == 1 && rename(fault->backup, fault->path) == 0) {
        fault->state = 2;
    }
}
#endif

static uint32_t scene_le32(const unsigned char *p)
{
    return (uint32_t)p[0] | ((uint32_t)p[1] << 8) | ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

/* Independently consume the uncompressed ECMA-363 base mesh. Checking
 * actual triangles catches a stream whose four magic bytes alone are valid. */
static int scene_check_u3d(const char *path, int empty)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) {
        return 0;
    }
    int ok = 0;
    unsigned char head[44];
    if (fseek(fp, 0, SEEK_END) != 0) {
        goto done;
    }
    long size = ftell(fp);
    if (size < (long)sizeof(head) || fseek(fp, 0, SEEK_SET) != 0 ||
        fread(head, 1, sizeof(head), fp) != sizeof(head)) {
        goto done;
    }
    uint32_t decl = scene_le32(head + 20);
    if (scene_le32(head) != 0x00443355u || scene_le32(head + 4) != 32u || scene_le32(head + 16) != 12u ||
        scene_le32(head + 24) != (uint32_t)size || scene_le32(head + 28) != 0 || decl > (uint32_t)size) {
        goto done;
    }
    if (empty) {
        ok = decl == (uint32_t)size && size == 44;
        goto done;
    }
    if (decl <= sizeof(head) || fseek(fp, (long)decl, SEEK_SET) != 0) {
        goto done;
    }
    unsigned char buf[40];
    if (fread(buf, 1, 16, fp) != 16 || scene_le32(buf) != 0xffffff15u || scene_le32(buf + 4) != 4 ||
        fread(buf, 1, 12, fp) != 12 || scene_le32(buf) != 0xffffff3bu || scene_le32(buf + 8) != 0) {
        goto done;
    }
    uint32_t bytes = scene_le32(buf + 4);
    if (fread(buf, 1, 37, fp) != 37 || buf[0] != 7 || buf[1] != 0 || memcmp(buf + 2, "AIMMesh", 7) ||
        scene_le32(buf + 9) != 0) {
        goto done;
    }
    uint32_t nf = scene_le32(buf + 13), nv = scene_le32(buf + 17);
    if (!nf || !nv || (uint64_t)bytes != 37u + (uint64_t)nv * 12u + (uint64_t)nf * 16u ||
        (uint64_t)size != (uint64_t)decl + 28u + (((uint64_t)bytes + 3u) & ~(uint64_t)3u)) {
        goto done;
    }
    for (int i = 0; i < 4; ++i) {
        if (scene_le32(buf + 21 + 4 * i)) {
            goto done;
        }
    }
    if (fseek(fp, (long)(12u * (uint64_t)nv), SEEK_CUR) != 0) {
        goto done;
    }
    for (uint32_t i = 0; i < nf; ++i) {
        if (fread(buf, 1, 16, fp) != 16 || scene_le32(buf) != 0) {
            goto done;
        }
        for (int j = 0; j < 3; ++j) {
            if (scene_le32(buf + 4 + 4 * j) >= nv) {
                goto done;
            }
        }
    }
    ok = 1;
done:
    fclose(fp);
    return ok;
}

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

static int same_file_bytes(const char *left, const char *right)
{
    FILE *a = fopen(left, "rb"), *b = fopen(right, "rb");
    int equal = a && b;
    if (equal) {
        int ca, cb;
        do {
            ca = fgetc(a);
            cb = fgetc(b);
        } while (ca == cb && ca != EOF);
        equal = ca == cb && !ferror(a) && !ferror(b);
    }
    if (a) fclose(a);
    if (b) fclose(b);
    return equal;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(ctx != NULL, "create context")) return 1;

    /* Compact 3-AO polar LiH GTO so full workflow (graph, subset refine, grid, convert, scenes) runs fast */
    const double z_lih[2] = {3.0, 1.0};
    const double xyz_lih[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 3.0};
    const int32_t sh_at[3] = {0, 0, 1};
    const int32_t sh_l[3]  = {0, 0, 0};
    const int32_t sh_np[3] = {1, 1, 1};
    const double exps[3]   = {7.90, 0.55, 0.42};
    const double cfs[3]    = {1.0,  1.0,  1.0};
    const double occ[2]    = {2.0,  2.0};
    const double C_mo[6]   = {0.99, 0.01, 0.0, -0.22, 0.45, 0.87};

    aim_wfn *w0 = aim_wfn_create_gto(2, z_lih, xyz_lih, 3, sh_at, sh_l, sh_np, exps, cfs, 0, 1, 2, occ, C_mo);
    if (!expect(w0 != NULL, "seed wfn")) return 1;
    double S[9];
    aim_md_int1e(w0, S, NULL, NULL);
    aim_wfn_destroy(w0);

    double Co[6];
    memcpy(Co, C_mo, sizeof(Co));
    for (int m = 0; m < 2; ++m) {
        if (m == 1) {
            double ov = 0.0;
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) ov += Co[i] * S[3 * i + j] * Co[3 + j];
            for (int i = 0; i < 3; ++i) Co[3 + i] -= ov * Co[i];
        }
        double n2 = 0.0;
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) n2 += Co[3 * m + i] * S[3 * i + j] * Co[3 * m + j];
        double inv = 1.0 / sqrt(n2);
        for (int i = 0; i < 3; ++i) Co[3 * m + i] *= inv;
    }
    aim_wfn *wfn = aim_wfn_create_gto(2, z_lih, xyz_lih, 3, sh_at, sh_l, sh_np, exps, cfs, 0, 1, 2, occ, Co);
    if (!expect(wfn != NULL && aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK, "create normalized LiH")) return 1;

    /* 1. Pure-C17 Scene Trace & Exporters (.json, .js, .svg, binary ECMA-363 .u3d) */
    aim_scene sc;
    if (!expect(aim_scene_build(ctx, wfn, "LiH Scene", AIM_SCENE_ALL, &sc) == AIM_OK &&
                sc.n_atoms == 2 && sc.n_cps >= 3 && sc.n_lines >= 2 && sc.n_meshes >= 1,
                "build complete AIM scene with CPs, bond paths, flow lines, IAS mesh & contours")) {
        return 1;
    }
    int32_t n_contours = 0, max_contour_pts = 0;
    double max_contour_step = 0.0;
    for (int32_t i = 0; i < sc.n_lines; ++i) {
        const aim_scene_polyline *line = &sc.lines[i];
        if (line->kind != AIM_SCENE_LINE_CONTOUR) continue;
        ++n_contours;
        if (line->n_pts > max_contour_pts) max_contour_pts = line->n_pts;
        for (int32_t k = 1; k < line->n_pts; ++k) {
            const double *a = sc.line_pts_xyz + 3 * (line->pt_offset + k - 1);
            const double *b = a + 3;
            const double step = hypot(hypot(b[0] - a[0], b[1] - a[1]), b[2] - a[2]);
            if (step > max_contour_step) max_contour_step = step;
        }
    }
    if (!expect(n_contours > 0 && max_contour_pts > 20 && max_contour_step < 0.08,
                "scene contours are stitched and resolve the 193-point plane grid")) {
        aim_scene_free(&sc);
        return 1;
    }
    const int pid = AIM_T_PID();
    char p_js[512], p_json[512], p_svg[512], p_u3d[512];
    snprintf(p_js, sizeof(p_js), "%s/scene_%d.js", AIM_BINARY_DIR, pid);
    snprintf(p_json, sizeof(p_json), "%s/scene_%d.json", AIM_BINARY_DIR, pid);
    snprintf(p_svg, sizeof(p_svg), "%s/scene_%d.svg", AIM_BINARY_DIR, pid);
    snprintf(p_u3d, sizeof(p_u3d), "%s/scene_%d.u3d", AIM_BINARY_DIR, pid);
    if (!expect(aim_scene_export_web_js(&sc, "lih", 0, p_js) == AIM_OK &&
                aim_scene_export_json(&sc, p_json) == AIM_OK &&
                aim_scene_export_svg(&sc, p_svg) == AIM_OK &&
                aim_scene_export_u3d(&sc, p_u3d) == AIM_OK,
                "export .js, .json, .svg, and .u3d scene assets")) {
        return 1;
    }
    if (!expect(scene_check_u3d(p_u3d, 0), "parse declared U3D geometry and every triangle index")) {
        return 1;
    }
    aim_scene invalid = sc;
    invalid.total_line_pts = 0;
    if (!expect(aim_scene_export_json(&invalid, p_json) == AIM_ERR_ARG &&
                    aim_scene_export_web_js(&invalid, "lih", 1, p_js) == AIM_ERR_ARG &&
                    aim_scene_export_svg(&invalid, p_svg) == AIM_ERR_ARG &&
                    aim_scene_export_u3d(&invalid, p_u3d) == AIM_ERR_ARG && scene_check_u3d(p_u3d, 0),
                "reject out-of-bounds line indices before opening outputs")) {
        return 1;
    }
    aim_scene empty = {0};
    if (!expect(aim_scene_export_u3d(&empty, p_u3d) == AIM_OK && scene_check_u3d(p_u3d, 1),
                "empty U3D scene contains no invented geometry")) {
        return 1;
    }
    remove(p_js); remove(p_json); remove(p_svg); remove(p_u3d);
    aim_scene_free(&sc);

    /* Structured-only files remain readable without a native image or HDF5. */
    char legacy[512];
    snprintf(legacy, sizeof(legacy), "%s/structured_%d.json", AIM_BINARY_DIR, pid);
    const double norm = pow(2.0 / acos(-1.0), 0.75);
    for (int complex_mo = 0; complex_mo <= 1; ++complex_mo) {
        FILE *legacy_fp = fopen(legacy, "wb");
        if (!expect(legacy_fp != NULL, "open structured JSON")) return 1;
        fprintf(legacy_fp, "{\"format\":\"aim.container.v1\",\"geometry\":{\"n_atoms\":1,"
                "\"atomic_Z\":[1],\"atom_xyz\":[[0,0,0]]},\"wavefunction\":{\"n_prims\":1,"
                "\"n_mo\":1,\"prim_center\":[0],\"prim_lxyz\":[[0,0,0]],\"prim_exponents\":[1],"
                "\"mo_occ\":[1],\"mo_prim_coeffs\":[%.17g]", complex_mo ? 0.6 * norm : norm);
        if (complex_mo) fprintf(legacy_fp, ",\"mo_prim_coeffs_im\":[%.17g]", 0.8 * norm);
        fputs("}}", legacy_fp);
        if (fclose(legacy_fp) != 0) return 1;
        int32_t native_format = AIM_FMT_UNKNOWN;
        aim_wfn *from_json = aim_wfn_load_file(legacy, &native_format, NULL, NULL, NULL);
        double origin[3] = {0.0}, rho_legacy = 0.0;
        if (!expect(from_json && native_format == AIM_FMT_JSON &&
                    aim_eval_density_batch(ctx, from_json, 1, origin, 0, 0, &rho_legacy,
                        NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                    fabs(rho_legacy - norm * norm) < 1e-13, "load structured-only JSON and reproduce 1s density")) return 1;
        aim_wfn_destroy(from_json);
    }
    remove(legacy);

    if (aim_has_hdf5()) {
        char h5p[512], wfxp[512], jsp[512], h5_back[512], cubep[512];
        snprintf(h5p, sizeof(h5p), "%s/graph_ref_%d.aimh5", AIM_BINARY_DIR, pid);
        snprintf(wfxp, sizeof(wfxp), "%s/graph_ref_%d.wfx", AIM_BINARY_DIR, pid);
        snprintf(jsp, sizeof(jsp), "%s/graph_ref_%d.json", AIM_BINARY_DIR, pid);
        snprintf(h5_back, sizeof(h5_back), "%s/graph_ref_back_%d.aimh5", AIM_BINARY_DIR, pid);
        snprintf(cubep, sizeof(cubep), "%s/grid_rho_%d.cube", AIM_BINARY_DIR, pid);
        remove(h5p); remove(wfxp); remove(jsp); remove(h5_back); remove(cubep);

        if (!expect(aim_h5_project_create(h5p, "LiH Graph/Refine") == AIM_OK &&
                    aim_h5_add_wfn_molecule(h5p, "root", wfn, "LiH") == AIM_OK,
                    "create aimh5 container")) {
            return 1;
        }

        /* 2. Early molecular graph phase (graph_only = 1 -> zero basins computed yet, but graph present) */
        aim_h5_project_options opt;
        memset(&opt, 0, sizeof(opt));
        opt.compute_bie = AIM_H5_BIE_OFF;
        opt.graph_only = 1;
        opt.store_cartesian_ias = 1;
        opt.scale_factor = 1.0;
        int32_t ncps = 0, nat = 0;
        if (!expect(aim_h5_run_project_ext(ctx, h5p, &opt, &ncps, &nat) == AIM_OK && ncps >= 3 && nat == 0,
                    "graph_only persists early /aim/molecular_graph before basins")) {
            return 1;
        }
        int32_t g_cps = 0, g_bonds = 0, bpairs[16] = {0}, bcp_idx[8] = {0};
        if (!expect(aim_h5_read_molecular_graph(h5p, &g_cps, &g_bonds, 8, bpairs, bcp_idx) == AIM_OK &&
                    g_cps >= 3 && g_bonds == 1,
                    "read early /aim/molecular_graph bond edge")) {
            return 1;
        }

#ifdef AIM_HAVE_HDF5
        if (!expect(bpairs[0] >= 0 && bpairs[0] < 2 && check_ias(h5p, xyz_lih + 3 * bpairs[0]),
                    "IAS spherical coordinates reconstruct all 768 Cartesian points")) return 1;
        struct graph_write_fault fault = {h5p, wfxp, 0};
        aim_ctx_set_progress(ctx, hide_graph_file, &fault);
        int32_t graph_rc = aim_h5_run_project_ext(ctx, h5p, &opt, &ncps, &nat);
        aim_ctx_set_progress(ctx, NULL, NULL);
        if (!expect(fault.state == 2 && graph_rc == AIM_ERR_IO,
                    "graph write failure reaches the caller even when the status file is writable")) return 1;
#endif

        /* 3. Subset basin refinement (only basin #2 -> 1-based index 2) + Cartesian & angular IAS + C1 flag */
        int32_t sel[1] = {2};
        opt.graph_only = 0;
        opt.compute_bie = AIM_H5_BIE_AUTO;
        opt.force_c1_symmetry = 1;
        opt.n_selected_basins = 1;
        opt.selected_basins = sel;
        opt.scale_factor = 0.7;
        if (!expect(aim_h5_run_project_ext(ctx, h5p, &opt, &ncps, &nat) == AIM_OK && nat == 1,
                    "subset basin refinement computed exactly 1 selected basin")) {
            return 1;
        }

        /* 4. Post-processing finer Cartesian grid generation (.cube + HDF5 /aim/grids/rho_grid) */
        if (!expect(aim_h5_generate_grid(ctx, h5p, "rho_grid", "rho", 0.55, cubep) == AIM_OK,
                    "generate post-processing rho grid and Gaussian .cube")) {
            return 1;
        }

        /* 5. Symmetric 3-way container conversion: .aimh5 -> .json -> .aimh5 -> .wfx */
        if (!expect(aim_convert_container(h5p, jsp) == AIM_OK &&
                    aim_convert_container(jsp, h5_back) == AIM_OK && same_file_bytes(h5p, h5_back) &&
                    aim_convert_container(h5_back, wfxp) == AIM_OK,
                    "symmetric .aimh5 -> .json -> .aimh5 -> .wfx round-trip")) {
            return 1;
        }
        int32_t nb_back = 0, hi_back = 0;
        aim_atom_result at_back[2];
        if (!expect(aim_h5_read_basins(h5_back, &nb_back, &hi_back, 2, at_back, NULL) == AIM_OK &&
                    nb_back == 1 && at_back[0].N > 0.5,
                    "re-imported JSON->aimh5 preserves basin data")) {
            return 1;
        }

        remove(h5p); remove(wfxp); remove(jsp); remove(h5_back); remove(cubep);
    } else {
        aim_test_skip("test_h5_graph_refine: the aimh5 graph, refine, grid and codec checks need HDF5 (libaim built without it)");
    }

    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    printf("PASS: Scene exporters (.js/.json/.svg/.u3d), early molecular_graph, subset refine, grid, & 3-way codec verified.\n");
    return aim_test_status(0);
}
