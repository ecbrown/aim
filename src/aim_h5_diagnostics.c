/*
 * aim_h5_diagnostics.c — Opt-in Noether-current and Ehrenfest-force persistence
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"
#include "aim/diagnostics.h"

#ifdef AIM_HAVE_HDF5

enum { AIM_H5_DIAG_IAS_NT = 24, AIM_H5_DIAG_IAS_NP = 32, AIM_H5_DIAG_IAS_NQ = 24 * 32 };

typedef struct aim_h5_diag_surface_set {
    int32_t n_patches;
    int32_t n_unconverged;
    int32_t points_per_patch;
    int32_t *atom_pairs;
    double *xyz;
    int32_t *triangles;
    int32_t n_vertices;
    int32_t n_triangles;
} aim_h5_diag_surface_set;

typedef struct aim_h5_diag_current_rows {
    double *flux;
    double *boundary_transport;
    double *relative_flux;
    double *area;
    double *continuity_rms;
    double *continuity_l1;
    double *flux_error;
    double *boundary_error;
    double *continuity_error;
    int32_t *relative_available;
    int32_t *continuity_available;
    int32_t *quadrature_converged;
    int32_t *quadrature_max_depth_reached;
    int32_t *triangles_total;
    int32_t *triangles_integrated;
    int32_t *status;
} aim_h5_diag_current_rows;

static int aim_h5_diag_size_mul(size_t a, size_t b, size_t *out)
{
    if (!out || (a != 0 && b > SIZE_MAX / a)) return 0;
    *out = a * b;
    return 1;
}

static int aim_h5_diag_publish_group(hid_t parent, const char *name, hid_t group)
{
    htri_t exists = H5Lexists(parent, name, H5P_DEFAULT);
    if (exists < 0) return 0;
    if (!exists) return H5Olink(group, parent, name, H5P_DEFAULT, H5P_DEFAULT) >= 0;
    hid_t previous = H5Oopen(parent, name, H5P_DEFAULT);
    if (previous < 0) return 0;
    int ok = H5Ldelete(parent, name, H5P_DEFAULT) >= 0;
    if (ok && H5Olink(group, parent, name, H5P_DEFAULT, H5P_DEFAULT) < 0) {
        (void)H5Olink(previous, parent, name, H5P_DEFAULT, H5P_DEFAULT);
        ok = 0;
    }
    if (H5Oclose(previous) < 0) ok = 0;
    return ok;
}

static int aim_h5_diag_write_text(hid_t group, const char *name, const char *value)
{
    return aim_h5_h5_replace_str_scalar(group, name, value ? value : "");
}

static void aim_h5_diag_surface_set_free(aim_h5_diag_surface_set *s)
{
    if (!s) return;
    free(s->atom_pairs);
    free(s->xyz);
    free(s->triangles);
    memset(s, 0, sizeof(*s));
}

static int32_t aim_h5_diag_build_ias_triangles(
    int32_t n_patches, aim_h5_diag_surface_set *s)
{
    if (!s || n_patches < 0) return AIM_ERR_ARG;
    if (n_patches == 0) return AIM_OK;
    const int32_t per_patch_vertices = 1 + AIM_H5_DIAG_IAS_NQ;
    const int32_t per_patch_triangles = AIM_H5_DIAG_IAS_NP +
        (AIM_H5_DIAG_IAS_NT - 1) * AIM_H5_DIAG_IAS_NP * 2;
    if (n_patches > INT32_MAX / per_patch_vertices || n_patches > INT32_MAX / per_patch_triangles) {
        return AIM_ERR_RANGE;
    }
    s->n_vertices = n_patches * per_patch_vertices;
    s->n_triangles = n_patches * per_patch_triangles;
    size_t ntri3 = 0;
    if (!aim_h5_diag_size_mul((size_t)s->n_triangles, 3u, &ntri3) ||
        ntri3 > SIZE_MAX / sizeof(*s->triangles)) return AIM_ERR_RANGE;
    s->triangles = (int32_t *)malloc(ntri3 * sizeof(*s->triangles));
    if (!s->triangles) return AIM_ERR_NOMEM;
    int32_t ti = 0;
    for (int32_t p = 0; p < n_patches; ++p) {
        const int32_t voff = p * per_patch_vertices;
        for (int32_t ip = 0; ip < AIM_H5_DIAG_IAS_NP; ++ip) {
            const int32_t ip2 = (ip + 1) % AIM_H5_DIAG_IAS_NP;
            s->triangles[3 * ti + 0] = voff;
            s->triangles[3 * ti + 1] = voff + 1 + ip;
            s->triangles[3 * ti + 2] = voff + 1 + ip2;
            ++ti;
        }
        for (int32_t it = 0; it < AIM_H5_DIAG_IAS_NT - 1; ++it) {
            for (int32_t ip = 0; ip < AIM_H5_DIAG_IAS_NP; ++ip) {
                const int32_t ip2 = (ip + 1) % AIM_H5_DIAG_IAS_NP;
                const int32_t a0 = voff + 1 + it * AIM_H5_DIAG_IAS_NP + ip;
                const int32_t a1 = voff + 1 + it * AIM_H5_DIAG_IAS_NP + ip2;
                const int32_t b0 = voff + 1 + (it + 1) * AIM_H5_DIAG_IAS_NP + ip;
                const int32_t b1 = voff + 1 + (it + 1) * AIM_H5_DIAG_IAS_NP + ip2;
                s->triangles[3 * ti + 0] = a0;
                s->triangles[3 * ti + 1] = b0;
                s->triangles[3 * ti + 2] = b1;
                ++ti;
                s->triangles[3 * ti + 0] = a0;
                s->triangles[3 * ti + 1] = b1;
                s->triangles[3 * ti + 2] = a1;
                ++ti;
            }
        }
    }
    return ti == s->n_triangles ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t aim_h5_diag_read_ias(const char *h5_path, aim_h5_diag_surface_set *s)
{
    if (!s) return AIM_ERR_ARG;
    memset(s, 0, sizeof(*s));
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1, g_ias = -1;
    int close_mol = 0;
    int32_t rc = AIM_ERR_IO;
    g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) g_ias = aim_h5_h5_group_open_opt(g_aim, "ias");
    if (g_ias < 0) {
        rc = AIM_ERR_UNSUPPORTED;
    } else {
        int32_t np = 0, nu = 0, ppp = 0, has_xyz = 0;
        if (!aim_h5_h5_get_i32_scalar(g_ias, "n_patches", &np) ||
            !aim_h5_h5_get_i32_scalar(g_ias, "n_unconverged", &nu) ||
            !aim_h5_h5_get_i32_scalar(g_ias, "points_per_patch", &ppp) ||
            !aim_h5_h5_get_i32_scalar(g_ias, "has_cartesian_xyz", &has_xyz) ||
            np < 0 || nu < 0 || ppp != AIM_H5_DIAG_IAS_NQ || (has_xyz != 0 && has_xyz != 1)) {
            rc = AIM_ERR_PARSE;
        } else if (!has_xyz || np == 0) {
            s->n_patches = np;
            s->n_unconverged = nu;
            s->points_per_patch = ppp;
            rc = AIM_ERR_UNSUPPORTED;
        } else {
            size_t n_pairs = 0, n_bcp = 0, n_xyz = 0, n_normals = 0;
            int rank_pairs = 0, rank_bcp = 0, rank_xyz = 0, rank_normals = 0;
            hsize_t dims_pairs[8] = {0}, dims_bcp[8] = {0}, dims_xyz[8] = {0}, dims_normals[8] = {0};
            s->atom_pairs = aim_h5_h5_read_i32_all(g_ias, "atom_pairs", &rank_pairs, dims_pairs, &n_pairs);
            double *bcp = aim_h5_h5_read_f64_all(g_ias, "bcp_xyz", &rank_bcp, dims_bcp, &n_bcp);
            double *points = aim_h5_h5_read_f64_all(g_ias, "ias_xyz", &rank_xyz, dims_xyz, &n_xyz);
            double *normals = aim_h5_h5_read_f64_all(g_ias, "ias_normals_xyz", &rank_normals, dims_normals, &n_normals);
            if (!s->atom_pairs || !bcp || !points || !normals || rank_pairs != 2 || rank_bcp != 2 || rank_xyz != 2 || rank_normals != 2 ||
                dims_pairs[0] != (hsize_t)np || dims_pairs[1] != 2 ||
                dims_bcp[0] != (hsize_t)np || dims_bcp[1] != 3 ||
                dims_xyz[0] != (hsize_t)np * AIM_H5_DIAG_IAS_NQ || dims_xyz[1] != 3 ||
                dims_normals[0] != (hsize_t)np * AIM_H5_DIAG_IAS_NQ || dims_normals[1] != 3 ||
                n_pairs != (size_t)np * 2u || n_bcp != (size_t)np * 3u ||
                n_xyz != (size_t)np * AIM_H5_DIAG_IAS_NQ * 3u ||
                n_normals != (size_t)np * AIM_H5_DIAG_IAS_NQ * 3u) {
                free(bcp);
                free(points);
                free(normals);
                aim_h5_diag_surface_set_free(s);
                rc = AIM_ERR_PARSE;
            } else {
                s->n_patches = np;
                s->n_unconverged = nu;
                s->points_per_patch = ppp;
                const int32_t per_patch_vertices = 1 + AIM_H5_DIAG_IAS_NQ;
                size_t nxyz = 0;
                if (np > INT32_MAX / per_patch_vertices ||
                    !aim_h5_diag_size_mul((size_t)np * (size_t)per_patch_vertices, 3u, &nxyz) ||
                    nxyz > SIZE_MAX / sizeof(double)) {
                    free(bcp);
                    free(points);
                    free(normals);
                    aim_h5_diag_surface_set_free(s);
                    rc = AIM_ERR_RANGE;
                } else {
                    s->n_vertices = np * per_patch_vertices;
                    s->xyz = (double *)malloc(nxyz * sizeof(double));
                    if (!s->xyz) {
                        free(bcp);
                        free(points);
                        free(normals);
                        aim_h5_diag_surface_set_free(s);
                        rc = AIM_ERR_NOMEM;
                    } else {
                        for (int32_t p = 0; p < np; ++p) {
                            memcpy(s->xyz + 3u * (size_t)p * (size_t)per_patch_vertices,
                                   bcp + 3u * (size_t)p, 3u * sizeof(double));
                            memcpy(s->xyz + (3u * (size_t)p * (size_t)per_patch_vertices + 3u),
                                   points + 3u * (size_t)p * AIM_H5_DIAG_IAS_NQ,
                                   3u * AIM_H5_DIAG_IAS_NQ * sizeof(double));
                        }
                        free(bcp);
                        free(points);
                        rc = aim_h5_diag_build_ias_triangles(np, s);
                        if (rc == AIM_OK) {
                            const int32_t per_triangles = AIM_H5_DIAG_IAS_NP +
                                (AIM_H5_DIAG_IAS_NT - 1) * AIM_H5_DIAG_IAS_NP * 2;
                            const int32_t per_vertices = 1 + AIM_H5_DIAG_IAS_NQ;
                            for (int32_t p = 0; p < np; ++p) {
                                double ref[3] = {0.0, 0.0, 0.0};
                                double mesh[3] = {0.0, 0.0, 0.0};
                                for (int32_t q = 0; q < AIM_H5_DIAG_IAS_NQ; ++q) {
                                    const size_t ix = 3u * ((size_t)p * AIM_H5_DIAG_IAS_NQ + (size_t)q);
                                    for (int a = 0; a < 3; ++a) ref[a] += normals[ix + (size_t)a];
                                }
                                for (int32_t t = 0; t < per_triangles; ++t) {
                                    const int32_t *tri = s->triangles + 3u * ((size_t)p * (size_t)per_triangles + (size_t)t);
                                    const double *p0 = s->xyz + 3u * (size_t)tri[0];
                                    const double *p1 = s->xyz + 3u * (size_t)tri[1];
                                    const double *p2 = s->xyz + 3u * (size_t)tri[2];
                                    double e1[3], e2[3];
                                    for (int a = 0; a < 3; ++a) { e1[a] = p1[a] - p0[a]; e2[a] = p2[a] - p0[a]; }
                                    mesh[0] += e1[1] * e2[2] - e1[2] * e2[1];
                                    mesh[1] += e1[2] * e2[0] - e1[0] * e2[2];
                                    mesh[2] += e1[0] * e2[1] - e1[1] * e2[0];
                                }
                                if (ref[0] * mesh[0] + ref[1] * mesh[1] + ref[2] * mesh[2] < 0.0) {
                                    for (int32_t t = 0; t < per_triangles; ++t) {
                                        int32_t *tri = s->triangles + 3u * ((size_t)p * (size_t)per_triangles + (size_t)t);
                                        int32_t tmp = tri[1]; tri[1] = tri[2]; tri[2] = tmp;
                                    }
                                }
                                (void)per_vertices;
                            }
                        }
                        free(normals);
                        if (rc != AIM_OK) aim_h5_diag_surface_set_free(s);
                    }
                }
            }
        }
    }
    if (g_ias >= 0) H5Gclose(g_ias);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

static int32_t aim_h5_diag_load_selected_basins(
    const char *h5_path, const aim_h5_diagnostics_options *opt,
    int32_t n_stored_basins, int32_t **selected_out, int32_t *n_selected_out)
{
    if (!selected_out || !n_selected_out || n_stored_basins < 0) return AIM_ERR_ARG;
    *selected_out = NULL;
    *n_selected_out = 0;
    if (opt->n_selected_basins > 0) {
        size_t nbytes = (size_t)opt->n_selected_basins * sizeof(int32_t);
        if ((size_t)opt->n_selected_basins > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
        int32_t *v = (int32_t *)malloc(nbytes);
        if (!v) return AIM_ERR_NOMEM;
        memcpy(v, opt->selected_basins, nbytes);
        *selected_out = v;
        *n_selected_out = opt->n_selected_basins;
        return AIM_OK;
    }

    int32_t *from_h5 = NULL;
    size_t n = 0;
    int rank = 0;
    hsize_t dims[8] = {0};
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1, g_selector = -1;
    int close_mol = 0;
    int32_t open_rc = AIM_ERR_IO;
    g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim >= 0) g_selector = aim_h5_h5_group_open_opt(g_aim, "selector");
    if (g_selector >= 0 && aim_h5_h5_link_exists(g_selector, "selected_basins_1based")) {
        from_h5 = aim_h5_h5_read_i32_all(g_selector, "selected_basins_1based", &rank, dims, &n);
    }
    if (g_selector >= 0) H5Gclose(g_selector);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!from_h5) return AIM_OK; /* Older or unselected project: all basins. */
    if (rank != 1 || n > (size_t)INT32_MAX || (size_t)n > SIZE_MAX / sizeof(int32_t)) {
        free(from_h5);
        return AIM_ERR_PARSE;
    }
    if (n == 0) {
        free(from_h5);
        return AIM_OK;
    }
    if (n_stored_basins > 0 && n > (size_t)n_stored_basins) {
        free(from_h5);
        return AIM_ERR_PARSE;
    }
    *selected_out = from_h5;
    *n_selected_out = (int32_t)n;
    return AIM_OK;
}

static int aim_h5_diag_is_selected(int32_t atom_index, int32_t n_selected, const int32_t *selected)
{
    if (n_selected == 0) return 1;
    const int32_t one_based = atom_index + 1;
    for (int32_t i = 0; i < n_selected; ++i) {
        if (selected[i] == one_based) return 1;
    }
    return 0;
}

static int aim_h5_diag_force_supported(const aim_wfn *wfn, const char **reason_out)
{
    if (!wfn) {
        *reason_out = "wavefunction unavailable";
        return 0;
    }
    if (wfn->n_edf > 0) {
        *reason_out = "EDF stress is not represented by the scalar Ehrenfest force API";
        return 0;
    }
    if (wfn->wfx_is_spinor) {
        *reason_out = "two-component spinor stress is not represented by the scalar Ehrenfest force API";
        return 0;
    }
    if (wfn->has_ext_field_frame || wfn->em_n_pulse_modes > 0 || wfn->em_london_giao ||
        wfn->em_has_gauge_origin || wfn->em_has_vec_potential) {
        *reason_out = "electromagnetic, gauge, or frame metadata is unsupported";
        return 0;
    }
    for (int k = 0; k < 3; ++k) {
        if (wfn->ext_efield[k] != 0.0 || wfn->ext_bfield[k] != 0.0) {
            *reason_out = "external-field stress is unsupported";
            return 0;
        }
    }
    return 1;
}

static double aim_h5_diag_distance(const double a[3], const double b[3])
{
    return hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2]);
}

static int32_t aim_h5_diag_order_stored_attractors(
    const aim_wfn *wfn, int32_t n_cps, const aim_cp *cps,
    int32_t *cp_index_out, int32_t *atom_index_out)
{
    if (!wfn || n_cps < 0 || (n_cps > 0 && (!cps || !cp_index_out || !atom_index_out))) return 0;
    uint8_t *claimed = (uint8_t *)calloc((size_t)(n_cps > 0 ? n_cps : 1), sizeof(*claimed));
    if (!claimed) return -1;
    int32_t n = 0;
    for (int32_t atom = 0; atom < wfn->n_atoms; ++atom) {
        if (!(wfn->atomic_Z[atom] > 0.0)) continue;
        const double *center = wfn->atom_xyz + 3u * (size_t)atom;
        int32_t candidates = 0, first = -1, best = -1;
        double d_min = DBL_MAX;
        for (int32_t i = 0; i < n_cps; ++i) {
            if (cps[i].type != AIM_CP_ATTRACTOR) continue;
            const double d = aim_h5_diag_distance(cps[i].xyz, center);
            if (d >= 0.3) continue;
            if (first < 0) first = i;
            if (d < d_min) { d_min = d; best = i; }
            ++candidates;
        }
        int32_t chosen = -1;
        if (candidates == 1) chosen = first;
        else if (candidates > 1) {
            double d_nonattractor = DBL_MAX;
            for (int32_t i = 0; i < n_cps; ++i) {
                if (cps[i].type == AIM_CP_ATTRACTOR) continue;
                const double d = aim_h5_diag_distance(cps[i].xyz, center);
                if (d < d_nonattractor) d_nonattractor = d;
            }
            if (best >= 0 && d_min < 0.02 && d_min < d_nonattractor) chosen = best;
        }
        if (chosen >= 0) {
            cp_index_out[n] = chosen;
            atom_index_out[n] = atom;
            claimed[chosen] = 1;
            ++n;
        }
    }
    for (int32_t i = 0; i < n_cps; ++i) {
        if (cps[i].type != AIM_CP_ATTRACTOR || claimed[i]) continue;
        cp_index_out[n] = i;
        atom_index_out[n] = -1;
        ++n;
    }
    free(claimed);
    return n;
}

static int32_t aim_h5_diag_match_force_rows(
    const aim_wfn *wfn, int32_t n_cps, const aim_cp *cps, int32_t n_ordered,
    const int32_t *ordered_cp, const int32_t *ordered_atom,
    int32_t n_selected, const int32_t *selected,
    int32_t n_force_rows, aim_ehrenfest_force_basin *rows,
    int32_t *n_unmatched_out, int32_t *n_unselected_out, double *tolerance_out)
{
    if (!wfn || n_cps < 0 || n_ordered < 0 || n_force_rows < 0 ||
        (n_force_rows > 0 && !rows) || !n_unmatched_out || !n_unselected_out || !tolerance_out) return -1;
    double extent = 1.0;
    for (int32_t i = 0; i < wfn->n_atoms; ++i) {
        for (int32_t j = i + 1; j < wfn->n_atoms; ++j) {
            extent = fmax(extent, aim_h5_diag_distance(wfn->atom_xyz + 3u * (size_t)i,
                                                       wfn->atom_xyz + 3u * (size_t)j));
        }
    }
    const double tol = fmax(2e-5, 1e-7 * extent);
    *tolerance_out = tol;
    int32_t retained = 0, unmatched = 0, unselected = 0;
    for (int32_t i = 0; i < n_force_rows; ++i) {
        const aim_ehrenfest_force_basin row = rows[i];
        int matched = 0;
        int32_t a = row.attractor_index;
        if (a >= 0 && a < n_ordered && ordered_cp && ordered_atom &&
            ordered_cp[a] >= 0 && ordered_cp[a] < n_cps) {
            const int32_t cp_index = ordered_cp[a];
            const int32_t expected_atom = ordered_atom[a];
            const double d = aim_h5_diag_distance(row.attractor_xyz, cps[cp_index].xyz);
            matched = isfinite(d) && d <= tol && row.atom_index == expected_atom;
        }
        if (!matched) ++unmatched;
        else if (aim_h5_diag_is_selected(row.atom_index, n_selected, selected)) rows[retained++] = row;
        else ++unselected;
    }
    *n_unmatched_out = unmatched;
    *n_unselected_out = unselected;
    return retained;
}

static int aim_h5_diag_write_current_result(
    hid_t root, const char *group_name, int32_t available, const char *reason,
    const char *operator_name, const char *frame, double time_au,
    const aim_diagnostic_surface *surface, const aim_diagnostic_current_result *r,
    const double *vertex_current, int32_t status,
    int32_t n_basin_samples, const int32_t *basin_atom_index,
    const double *basin_xyz, const double *basin_current,
    const aim_diagnostic_current_options *current_options,
    int32_t operator_id)
{
    hid_t g = H5Gcreate_anon(root, H5P_DEFAULT, H5P_DEFAULT);
    if (g < 0) return 0;
    const int mesh_current_available = surface && vertex_current &&
        (status == AIM_OK || status == AIM_ERR_CONVERGE);
    const int basin_current_available = n_basin_samples > 0 && basin_atom_index && basin_xyz && basin_current;
    int ok = aim_h5_h5_replace_i32_scalar(g, "available", available) &&
             aim_h5_h5_replace_i32_scalar(g, "mesh_current_available", mesh_current_available) &&
             aim_h5_h5_replace_i32_scalar(g, "basin_point_current_available", basin_current_available) &&
             aim_h5_h5_replace_i32_scalar(g, "computation_status", status) &&
             aim_h5_h5_replace_i32_scalar(g, "surface_kind",
                 surface ? surface->surface_kind : AIM_DIAGNOSTIC_SURFACE_IAS_PATCH) &&
             aim_h5_h5_replace_f64_scalar(g, "time_au", time_au) &&
             aim_h5_diag_write_text(g, "availability_reason", reason) &&
             aim_h5_diag_write_text(g, "operator", operator_name) &&
             aim_h5_diag_write_text(g, "units", "j: electron bohr^-2 atomic_time^-1; flux: electron atomic_time^-1") &&
             aim_h5_diag_write_text(g, "frame", frame) &&
             aim_h5_h5_replace_i32_scalar(g, "frame_convention", r ? r->frame_convention : AIM_DIAGNOSTIC_CURRENT_FRAME_CARTESIAN_SLICE) &&
             aim_h5_h5_replace_i32_scalar(g, "boundary_motion", r ? r->boundary_motion :
                 (surface ? surface->boundary_motion : AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED)) &&
             aim_h5_h5_replace_i32_scalar(g, "density_time_mode", r ? r->density_time_mode :
                 (current_options ? current_options->density_time_mode : AIM_DIAGNOSTIC_DENSITY_TIME_UNAVAILABLE)) &&
             aim_h5_diag_write_text(g, "boundary_motion_assumption",
                 (r ? r->boundary_motion : (surface ? surface->boundary_motion : AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED)) == AIM_DIAGNOSTIC_BOUNDARY_STATIONARY
                    ? "caller explicitly asserted a stationary boundary" :
                 (r ? r->boundary_motion : (surface ? surface->boundary_motion : AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED)) == AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY
                    ? "caller supplied per-vertex boundary velocity" :
                    "boundary motion unspecified; relative flux withheld") &&
             aim_h5_diag_write_text(g, "density_time_assumption",
                 (r ? r->density_time_mode : (current_options ? current_options->density_time_mode : AIM_DIAGNOSTIC_DENSITY_TIME_UNAVAILABLE)) == AIM_DIAGNOSTIC_DENSITY_TIME_STATIONARY
                    ? "caller explicitly asserted stationary density" :
                 (r ? r->density_time_mode : (current_options ? current_options->density_time_mode : AIM_DIAGNOSTIC_DENSITY_TIME_UNAVAILABLE)) == AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK
                    ? "density time derivative supplied by callback" :
                    "density time derivative unavailable; continuity control withheld") &&
             aim_h5_h5_replace_i32_scalar(g, "relative_flux_available", r ? r->relative_flux_available : 0) &&
             aim_h5_h5_replace_i32_scalar(g, "continuity_control_available", r ? r->continuity_control_available : 0) &&
             aim_h5_h5_replace_i32_scalar(g, "orientation_is_supplied_winding", r ? r->orientation_is_supplied_winding : 1) &&
             aim_h5_h5_replace_i32_scalar(g, "outward_orientation_certified", r ? r->outward_orientation_certified : 0) &&
             aim_h5_h5_replace_i32_scalar(g, "physical_boundary_coverage_available", r ? r->physical_boundary_coverage_available : 0) &&
             aim_h5_h5_replace_i32_scalar(g, "closed_basin_balance_available", r ? r->closed_basin_balance_available : 0);
    if (r) {
        ok = ok && aim_h5_h5_replace_f64_scalar(g, "lab_flux_error_estimate_e_per_au", r->lab_flux_error_estimate_e_per_au) &&
             aim_h5_h5_replace_f64_scalar(g, "boundary_transport_error_estimate_e_per_au", r->boundary_transport_error_estimate_e_per_au) &&
             aim_h5_h5_replace_f64_scalar(g, "continuity_l1_error_estimate_e_per_bohr_au", r->continuity_l1_error_estimate_e_per_bohr_au) &&
             aim_h5_h5_replace_f64_scalar(g, "absolute_flux_tolerance_e_per_au", r->absolute_flux_tolerance_e_per_au) &&
             aim_h5_h5_replace_f64_scalar(g, "absolute_continuity_tolerance_e_per_bohr_au", r->absolute_continuity_tolerance_e_per_bohr_au) &&
             aim_h5_h5_replace_f64_scalar(g, "relative_tolerance", r->relative_tolerance) &&
             aim_h5_h5_replace_i32_scalar(g, "max_refinement_depth", r->max_refinement_depth) &&
             aim_h5_h5_replace_i32_scalar(g, "quadrature_converged", r->quadrature_converged) &&
             aim_h5_h5_replace_i32_scalar(g, "quadrature_max_depth_reached", r->quadrature_max_depth_reached) &&
             aim_h5_h5_replace_f64_scalar(g, "signed_lab_flux_e_per_au", r->signed_lab_flux_e_per_au) &&
             aim_h5_h5_replace_f64_scalar(g, "boundary_transport_e_per_au", r->boundary_transport_e_per_au) &&
             aim_h5_h5_replace_f64_scalar(g, "signed_relative_flux_e_per_au", r->signed_relative_flux_e_per_au) &&
             aim_h5_h5_replace_f64_scalar(g, "continuity_surface_rms_e_bohr3_au", r->continuity_surface_rms_e_bohr3_au) &&
             aim_h5_h5_replace_f64_scalar(g, "continuity_surface_l1_e_per_bohr_au", r->continuity_surface_l1_e_per_bohr_au) &&
             aim_h5_h5_replace_f64_scalar(g, "mesh_area_bohr2", r->mesh_area_bohr2) &&
             aim_h5_h5_replace_i32_scalar(g, "n_triangles_total", r->n_triangles_total) &&
             aim_h5_h5_replace_i32_scalar(g, "n_triangles_integrated", r->n_triangles_integrated);
    }
    if (surface && (status == AIM_OK || status == AIM_ERR_CONVERGE)) {
        hsize_t dxyz[2] = {(hsize_t)surface->n_vertices, 3};
        hsize_t dtri[2] = {(hsize_t)surface->n_triangles, 3};
        ok = ok && aim_h5_h5_replace_f64_arr(g, "surface_xyz_bohr", 2, dxyz, surface->vertices_xyz_bohr) &&
             aim_h5_h5_replace_i32_arr(g, "triangles_idx", 2, dtri, surface->triangles_idx);
        if (ok && mesh_current_available) {
            ok = aim_h5_h5_replace_f64_arr(g, "current_xyz_au", 2, dxyz, vertex_current);
        }
        if (ok && surface->boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY &&
            surface->vertex_velocity_bohr_per_au) {
            ok = aim_h5_h5_replace_f64_arr(g, "surface_velocity_bohr_per_au", 2, dxyz,
                                           surface->vertex_velocity_bohr_per_au);
        }
    }
    if (ok) ok = aim_h5_h5_replace_i32_scalar(g, "current_operator",
        r ? r->current_operator : operator_id);
    if (ok && basin_current_available) {
        hsize_t d1[1] = {(hsize_t)n_basin_samples};
        hsize_t d2[2] = {(hsize_t)n_basin_samples, 3};
        ok = aim_h5_h5_replace_i32_arr(g, "basin_atom_index_0based", 1, d1, basin_atom_index) &&
             aim_h5_h5_replace_f64_arr(g, "basin_sample_xyz_bohr", 2, d2, basin_xyz) &&
             aim_h5_h5_replace_f64_arr(g, "basin_current_xyz_au", 2, d2, basin_current) &&
             aim_h5_h5_replace_i32_scalar(g, "n_basin_point_samples", n_basin_samples) &&
             aim_h5_diag_write_text(g, "basin_current_scope",
                 "point samples at stored basin centers/attractors only; not basin-integrated current");
    } else if (ok) {
        ok = aim_h5_h5_replace_i32_scalar(g, "n_basin_point_samples", 0) &&
             aim_h5_diag_write_text(g, "basin_current_scope", "no basin-center point samples are available");
    }
    if (ok) ok = aim_h5_diag_publish_group(root, group_name, g);
    if (H5Gclose(g) < 0) ok = 0;
    return ok;
}

static int aim_h5_diag_write_ias_result(
    hid_t root, const aim_h5_diag_surface_set *s, const aim_h5_diag_current_rows *rows,
    const double *vertex_current, int32_t requested_boundary_motion,
    const char *operator_name, const char *frame, double time_au,
    int32_t current_operator, const aim_diagnostic_current_options *current_options)
{
    hid_t g = H5Gcreate_anon(root, H5P_DEFAULT, H5P_DEFAULT);
    if (g < 0) return 0;
    const int32_t per_patch_vertices = 1 + AIM_H5_DIAG_IAS_NQ;
    const int32_t per_patch_triangles = AIM_H5_DIAG_IAS_NP +
        (AIM_H5_DIAG_IAS_NT - 1) * AIM_H5_DIAG_IAS_NP * 2;
    const int32_t n_avail = (s && rows && rows->status && s->xyz && s->triangles && s->atom_pairs)
        ? s->n_patches : 0;
    const hsize_t dp2[2] = {(hsize_t)n_avail, 2};
    const hsize_t dxyz[2] = {(hsize_t)(n_avail * per_patch_vertices), 3};
    const hsize_t dtri[2] = {(hsize_t)(n_avail * per_patch_triangles), 3};
    const hsize_t dp1[1] = {(hsize_t)n_avail};
    const hsize_t d3xyz[3] = {(hsize_t)n_avail, (hsize_t)per_patch_vertices, 3};
    const hsize_t doff[1] = {(hsize_t)n_avail + 1u};
    const double abs_flux_tol = current_options && current_options->absolute_flux_tolerance_e_per_au > 0.0
        ? current_options->absolute_flux_tolerance_e_per_au : 1e-8;
    const double abs_cont_tol = current_options && current_options->absolute_continuity_tolerance_e_per_bohr_au > 0.0
        ? current_options->absolute_continuity_tolerance_e_per_bohr_au : 1e-8;
    const double rel_tol = current_options && current_options->relative_tolerance > 0.0
        ? current_options->relative_tolerance : 1e-6;
    const int32_t max_depth = current_options && current_options->max_refinement_depth > 0
        ? current_options->max_refinement_depth : 4;
    int32_t *voff = NULL, *toff = NULL, *tri = NULL;
    size_t noff = (size_t)n_avail + 1u;
    size_t ntri3 = 0, nvert3 = 0;
    int sizes_ok = aim_h5_diag_size_mul((size_t)n_avail, (size_t)per_patch_triangles, &ntri3) &&
                   aim_h5_diag_size_mul(ntri3, 3u, &ntri3) &&
                   aim_h5_diag_size_mul((size_t)n_avail, (size_t)per_patch_vertices, &nvert3) &&
                   aim_h5_diag_size_mul(nvert3, 3u, &nvert3) &&
                   ntri3 <= SIZE_MAX / sizeof(int32_t) && nvert3 <= SIZE_MAX / sizeof(double);
    if (!sizes_ok) { ntri3 = 0; nvert3 = 0; }
    voff = (int32_t *)malloc(noff * sizeof(*voff));
    toff = (int32_t *)malloc(noff * sizeof(*toff));
    if (sizes_ok && ntri3 > 0) tri = (int32_t *)malloc(ntri3 * sizeof(*tri));
    int ok = sizes_ok && voff && toff && (ntri3 == 0 || tri) &&
        aim_h5_h5_replace_i32_scalar(g, "available", n_avail > 0) &&
        aim_h5_h5_replace_i32_scalar(g, "computation_status", n_avail > 0 ? AIM_OK : AIM_ERR_UNSUPPORTED) &&
        aim_h5_h5_replace_i32_scalar(g, "requested_boundary_motion", requested_boundary_motion) &&
        aim_h5_h5_replace_i32_scalar(g, "current_operator", current_operator) &&
        aim_h5_h5_replace_i32_scalar(g, "frame_convention", AIM_DIAGNOSTIC_CURRENT_FRAME_CARTESIAN_SLICE) &&
        aim_h5_h5_replace_i32_scalar(g, "relative_flux_available",
            n_avail > 0 && requested_boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_STATIONARY) &&
        aim_h5_h5_replace_i32_scalar(g, "physical_boundary_coverage_available", 0) &&
        aim_h5_h5_replace_i32_scalar(g, "closed_basin_balance_available", 0) &&
        aim_h5_h5_replace_i32_scalar(g, "outward_orientation_certified", 0) &&
        aim_h5_h5_replace_i32_scalar(g, "n_patches", n_avail) &&
        aim_h5_h5_replace_i32_scalar(g, "n_unconverged_patches", s ? s->n_unconverged : 0) &&
        aim_h5_h5_replace_i32_scalar(g, "points_per_patch", AIM_H5_DIAG_IAS_NQ) &&
        aim_h5_h5_replace_f64_scalar(g, "absolute_flux_tolerance_e_per_au", abs_flux_tol) &&
        aim_h5_h5_replace_f64_scalar(g, "absolute_continuity_tolerance_e_per_bohr_au", abs_cont_tol) &&
        aim_h5_h5_replace_f64_scalar(g, "relative_tolerance", rel_tol) &&
        aim_h5_h5_replace_i32_scalar(g, "max_refinement_depth", max_depth) &&
        aim_h5_h5_replace_f64_scalar(g, "time_au", time_au) &&
        aim_h5_diag_write_text(g, "boundary_motion_assumption",
            requested_boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_STATIONARY
                ? "caller explicitly asserted stationary IAS boundary" :
            requested_boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY
                ? "moving boundary requested but stored IAS has no vertex velocities; relative flux withheld" :
                "boundary motion unspecified; relative flux withheld") &&
        aim_h5_diag_write_text(g, "density_time_assumption",
            current_options && current_options->density_time_mode == AIM_DIAGNOSTIC_DENSITY_TIME_STATIONARY
                ? "caller explicitly asserted stationary density" :
            current_options && current_options->density_time_mode == AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK
                ? "density time derivative supplied by callback" :
                "density time derivative unavailable; continuity control withheld") &&
        aim_h5_diag_write_text(g, "availability_reason",
            n_avail == 0 ? "no converged Cartesian IAS patches are available" :
            (requested_boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY ?
                "laboratory flux is available; moving-surface velocity is absent, so relative flux is unavailable" :
             requested_boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED ?
                "boundary motion is unspecified; relative flux is unavailable" :
                (s->n_unconverged > 0 ? "partial IAS patch coverage; open-surface flux only" : "open IAS patches; no closed-basin balance"))) &&
        aim_h5_diag_write_text(g, "operator", operator_name) &&
        aim_h5_diag_write_text(g, "units", "flux: electron atomic_time^-1; area: bohr^2; current: electron bohr^-2 atomic_time^-1") &&
        aim_h5_diag_write_text(g, "frame", frame) &&
        aim_h5_diag_write_text(g, "orientation", "triangle winding follows the structured IAS grid and is aligned to the summed persisted solver normals; outward orientation is not certified") &&
        aim_h5_diag_write_text(g, "coverage_scope", "open interatomic IAS patches only; no full physical basin boundary coverage is asserted") &&
        aim_h5_diag_write_text(g, "balance_scope", "no closed-basin flux balance is inferred from these open IAS patches") &&
        aim_h5_diag_write_text(g, "integration", "piecewise-linear IAS mesh; adaptive embedded three-point triangle rule versus four-child refinement; reported differences are error estimates, not rigorous bounds and exclude mesh-geometry error");
    if (ok) {
        for (int32_t p = 0; p <= n_avail; ++p) {
            voff[p] = p * per_patch_vertices;
            toff[p] = p * per_patch_triangles;
        }
        for (size_t i = 0; i < ntri3; ++i) tri[i] = s->triangles[i];
        ok = aim_h5_h5_replace_i32_arr(g, "vertex_offsets", 1, doff, voff) &&
             aim_h5_h5_replace_i32_arr(g, "triangle_offsets", 1, doff, toff);
    }
    if (ok && n_avail > 0) {
        ok = aim_h5_h5_replace_i32_arr(g, "atom_pairs", 2, dp2, s->atom_pairs) &&
             aim_h5_h5_replace_f64_arr(g, "surface_xyz_bohr", 2, dxyz, s->xyz) &&
             aim_h5_h5_replace_i32_arr(g, "triangles_idx", 2, dtri, tri) &&
             aim_h5_h5_replace_f64_arr(g, "signed_lab_flux_e_per_au", 1, dp1, rows->flux) &&
             aim_h5_h5_replace_f64_arr(g, "boundary_transport_e_per_au", 1, dp1, rows->boundary_transport) &&
             aim_h5_h5_replace_f64_arr(g, "signed_relative_flux_e_per_au", 1, dp1, rows->relative_flux) &&
             aim_h5_h5_replace_f64_arr(g, "mesh_area_bohr2", 1, dp1, rows->area) &&
             aim_h5_h5_replace_f64_arr(g, "continuity_surface_rms_e_bohr3_au", 1, dp1, rows->continuity_rms) &&
             aim_h5_h5_replace_f64_arr(g, "continuity_surface_l1_e_per_bohr_au", 1, dp1, rows->continuity_l1) &&
             aim_h5_h5_replace_f64_arr(g, "lab_flux_error_estimate_e_per_au", 1, dp1, rows->flux_error) &&
             aim_h5_h5_replace_f64_arr(g, "boundary_transport_error_estimate_e_per_au", 1, dp1, rows->boundary_error) &&
             aim_h5_h5_replace_f64_arr(g, "continuity_l1_error_estimate_e_per_bohr_au", 1, dp1, rows->continuity_error) &&
             aim_h5_h5_replace_i32_arr(g, "n_triangles_total_by_patch", 1, dp1, rows->triangles_total) &&
             aim_h5_h5_replace_i32_arr(g, "n_triangles_integrated_by_patch", 1, dp1, rows->triangles_integrated) &&
             aim_h5_h5_replace_i32_arr(g, "patch_status", 1, dp1, rows->status) &&
             aim_h5_h5_replace_i32_arr(g, "relative_flux_available_by_patch", 1, dp1, rows->relative_available) &&
             aim_h5_h5_replace_i32_arr(g, "continuity_control_available_by_patch", 1, dp1, rows->continuity_available) &&
             aim_h5_h5_replace_i32_arr(g, "quadrature_converged_by_patch", 1, dp1, rows->quadrature_converged) &&
             aim_h5_h5_replace_i32_arr(g, "quadrature_max_depth_reached_by_patch", 1, dp1, rows->quadrature_max_depth_reached) &&
             aim_h5_h5_replace_f64_arr(g, "current_xyz_au", 3, d3xyz, vertex_current);
    }
    (void)nvert3;
    if (ok) ok = aim_h5_diag_publish_group(root, "ias_current_flux", g);
    free(voff);
    free(toff);
    free(tri);
    if (H5Gclose(g) < 0) ok = 0;
    return ok;
}

static int32_t aim_h5_diag_load_ias_with_generation(
    aim_ctx *ctx, const char *h5_path, aim_h5_diag_surface_set *s, int32_t *generation_status)
{
    int32_t rc = aim_h5_diag_read_ias(h5_path, s);
    if (rc == AIM_OK) {
        *generation_status = AIM_OK;
        return AIM_OK;
    }
    if (rc == AIM_ERR_PARSE || rc == AIM_ERR_RANGE || rc == AIM_ERR_NOMEM || rc == AIM_ERR_IO) {
        *generation_status = rc;
        return rc;
    }
    int32_t gen_rc = aim_h5_generate_cartesian_ias(ctx, h5_path);
    *generation_status = gen_rc;
    rc = aim_h5_diag_read_ias(h5_path, s);
    if (rc == AIM_OK) return AIM_OK;
    if (gen_rc != AIM_OK && gen_rc != AIM_ERR_CONVERGE) return gen_rc;
    return rc;
}

static int32_t aim_h5_diag_get_wfn_kind(
    const char *h5_path, aim_wfn **wfn_out, aim_wfx_4c_density **d4_out,
    int32_t *is_4c_out, int32_t *status_out)
{
    *wfn_out = NULL;
    *d4_out = NULL;
    *is_4c_out = 0;
    int32_t spinor = 0;
    int32_t spinor_rc = aim_h5_read_spinor_basin_flag(h5_path, &spinor);
    int32_t st4 = AIM_OK;
    aim_wfx_4c_density *d4 = aim_wfx_4c_density_load_project_state(h5_path, &st4);
    if (d4) {
        *d4_out = d4;
        *is_4c_out = 1;
        *status_out = AIM_OK;
        return AIM_OK;
    }
    if (spinor_rc == AIM_OK && spinor) {
        *status_out = st4 == AIM_OK ? AIM_ERR_UNSUPPORTED : st4;
        return *status_out;
    }
    int32_t st = AIM_OK;
    aim_wfn *wfn = aim_wfn_load_file(h5_path, NULL, NULL, NULL, &st);
    if (!wfn) {
        *status_out = st;
        return st;
    }
    *wfn_out = wfn;
    *status_out = AIM_OK;
    return AIM_OK;
}

static int32_t aim_h5_diag_sample_basin_currents(
    aim_ctx *ctx, const char *h5_path, aim_wfn *wfn, aim_wfx_4c_density *d4,
    int32_t n_stored_basins, const int32_t *selected, int32_t n_selected,
    double time_au, int32_t *n_samples_out, int32_t **atom_index_out,
    double **xyz_out, double **current_out)
{
    if (!n_samples_out || !atom_index_out || !xyz_out || !current_out) return AIM_ERR_ARG;
    *n_samples_out = 0;
    *atom_index_out = NULL;
    *xyz_out = NULL;
    *current_out = NULL;
    if (!wfn && !d4) return AIM_ERR_UNSUPPORTED;
    if (wfn && wfn->wfx_is_spinor) return AIM_ERR_UNSUPPORTED;
    if (n_stored_basins <= 0) return AIM_ERR_UNSUPPORTED;
    if ((size_t)n_stored_basins > SIZE_MAX / sizeof(aim_atom_result)) return AIM_ERR_RANGE;
    aim_atom_result *basins = (aim_atom_result *)calloc((size_t)n_stored_basins, sizeof(*basins));
    if (!basins) return AIM_ERR_NOMEM;
    int32_t n_read = 0, has_bie = 0;
    int32_t rc = aim_h5_read_basins(h5_path, &n_read, &has_bie, n_stored_basins, basins, NULL);
    (void)has_bie;
    if (rc != AIM_OK || n_read != n_stored_basins) {
        free(basins);
        return rc == AIM_OK ? AIM_ERR_PARSE : rc;
    }
    int32_t n = 0;
    for (int32_t i = 0; i < n_read; ++i) {
        if (aim_h5_diag_is_selected(basins[i].atom_index, n_selected, selected)) ++n;
    }
    if (n <= 0) {
        free(basins);
        return AIM_ERR_UNSUPPORTED;
    }
    if ((size_t)n > SIZE_MAX / (3u * sizeof(double)) || (size_t)n > SIZE_MAX / sizeof(int32_t)) {
        free(basins);
        return AIM_ERR_RANGE;
    }
    int32_t *atom_index = (int32_t *)malloc((size_t)n * sizeof(*atom_index));
    double *xyz = (double *)malloc((size_t)n * 3u * sizeof(*xyz));
    double *current = (double *)malloc((size_t)n * 3u * sizeof(*current));
    if (!atom_index || !xyz || !current) {
        free(atom_index); free(xyz); free(current); free(basins);
        return AIM_ERR_NOMEM;
    }
    int32_t k = 0;
    for (int32_t i = 0; i < n_read; ++i) {
        if (!aim_h5_diag_is_selected(basins[i].atom_index, n_selected, selected)) continue;
        atom_index[k] = basins[i].atom_index;
        memcpy(xyz + 3u * (size_t)k, basins[i].center, 3u * sizeof(double));
        ++k;
    }
    free(basins);
    if (d4) {
        rc = aim_wfx_4c_density_eval_current_batch(ctx, d4, (aim_int)n, xyz, current);
    } else {
        if ((size_t)wfn->nao > SIZE_MAX / (10u * sizeof(double))) {
            free(atom_index); free(xyz); free(current);
            return AIM_ERR_RANGE;
        }
        double *scratch = (double *)malloc(10u * (size_t)wfn->nao * sizeof(double));
        if (!scratch) {
            free(atom_index); free(xyz); free(current);
            return AIM_ERR_NOMEM;
        }
        rc = AIM_OK;
        for (int32_t i = 0; i < n; ++i) {
            rc = aim_eval_wfn_current_point(wfn, time_au, xyz + 3u * (size_t)i,
                                            scratch, NULL, NULL,
                                            current + 3u * (size_t)i, NULL);
            if (rc != AIM_OK) break;
        }
        free(scratch);
    }
    if (rc != AIM_OK) {
        free(atom_index); free(xyz); free(current);
        return rc;
    }
    *n_samples_out = n;
    *atom_index_out = atom_index;
    *xyz_out = xyz;
    *current_out = current;
    return AIM_OK;
}

static int32_t aim_h5_diag_write_force(
    hid_t root, int32_t available, const char *reason, int32_t status,
    const char *frame, const int32_t *selected, int32_t n_selected,
    int32_t n_forces, int32_t n_reported, int32_t n_unmatched, int32_t n_unselected,
    double coordinate_tolerance_bohr, int32_t balance_matches_persisted_partition,
    const aim_ehrenfest_force_basin *forces, const aim_ehrenfest_force_report *report)
{
    hid_t g = H5Gcreate_anon(root, H5P_DEFAULT, H5P_DEFAULT);
    if (g < 0) return 0;
    int ok = aim_h5_h5_replace_i32_scalar(g, "available", available) &&
             aim_h5_h5_replace_i32_scalar(g, "computation_status", status) &&
             aim_h5_h5_replace_i32_scalar(g, "n_force_records", n_forces) &&
             aim_h5_h5_replace_i32_scalar(g, "n_force_records_reported", n_reported) &&
             aim_h5_h5_replace_i32_scalar(g, "n_unmatched_force_records", n_unmatched) &&
             aim_h5_h5_replace_i32_scalar(g, "n_unselected_force_records", n_unselected) &&
             aim_h5_h5_replace_i32_scalar(g, "balance_matches_persisted_partition", balance_matches_persisted_partition) &&
             aim_h5_h5_replace_i32_scalar(g, "n_selected_basins", n_selected) &&
             aim_h5_h5_replace_f64_scalar(g, "coordinate_match_tolerance_bohr", coordinate_tolerance_bohr) &&
             aim_h5_diag_write_text(g, "availability_reason", reason) &&
             aim_h5_diag_write_text(g, "operator", "Ehrenfest force density -div(sigma), integrated over stationary scalar-rho zero-flux basins") &&
             aim_h5_diag_write_text(g, "units", "atomic units of force (hartree/bohr)") &&
             aim_h5_diag_write_text(g, "frame", frame) &&
             aim_h5_diag_write_text(g, "basin_boundary", "instantaneous spatial scalar rho zero-flux partition; stationary boundary model") &&
             aim_h5_diag_write_text(g, "balance_law_text", "sum of all basin forces equals the independent whole-space integral of -div(sigma), which is zero for finite Gaussian field-free stress") &&
             aim_h5_diag_write_text(g, "partition_source", "fresh Biegler-Koenig flow sampling from the selected AIM-H5 density; attractor coordinates checked against stored /aim/topology; force quadrature was recomputed") &&
             aim_h5_diag_write_text(g, "balance_scope", balance_matches_persisted_partition ?
                 "complete re-searched partition matched to stored topology" :
                 "raw whole re-searched partition report retained; persisted selected force rows are partial and do not close independently") &&
             aim_h5_diag_write_text(g, "stress_convention_name", "Bader 1990 equation 6.26 symmetric kinetic stress") &&
             aim_h5_diag_write_text(g, "boundary_convention_name", "instantaneous scalar rho zero-flux boundary") &&
             aim_h5_diag_write_text(g, "balance_law_name", "whole-space stress decay at infinity") &&
             aim_h5_diag_write_text(g, "frame_convention_name", "WFN Cartesian snapshot");
    if (report) {
        ok = ok && aim_h5_h5_replace_i32_scalar(g, "n_basins", report->n_basins) &&
             aim_h5_h5_replace_i32_scalar(g, "stress_convention", report->stress_convention) &&
             aim_h5_h5_replace_i32_scalar(g, "boundary_convention", report->boundary_convention) &&
             aim_h5_h5_replace_i32_scalar(g, "balance_law", report->balance_law) &&
             aim_h5_h5_replace_i32_scalar(g, "frame_convention", report->frame_convention) &&
             aim_h5_h5_replace_i32_scalar(g, "independent_molecular_balance_available", report->independent_molecular_balance_available) &&
             aim_h5_h5_replace_i32_scalar(g, "force_quadrature_error_available", report->force_quadrature_error_available) &&
             aim_h5_h5_replace_i32_scalar(g, "moving_boundary_terms_available", report->moving_boundary_terms_available) &&
             aim_h5_h5_replace_i32_scalar(g, "n_unconverged_basins", report->n_unconverged_basins) &&
             aim_h5_h5_replace_i32_scalar(g, "flow_status", report->flow_status) &&
             aim_h5_h5_replace_i64_scalar(g, "n_quadrature_points", report->n_quadrature_points) &&
             aim_h5_h5_replace_f64_scalar(g, "electron_population_residual", report->electron_population_residual);
        hsize_t d3[1] = {3};
        ok = ok && aim_h5_h5_replace_f64_arr(g, "basin_sum_au", 1, d3, report->basin_sum_au) &&
             aim_h5_h5_replace_f64_arr(g, "molecular_reference_au", 1, d3, report->molecular_reference_au) &&
             aim_h5_h5_replace_f64_arr(g, "balance_residual_au", 1, d3, report->balance_residual_au);
    }
    if (n_forces > 0 && forces) {
        size_t n = (size_t)n_forces;
        if (n > SIZE_MAX / (3u * sizeof(double))) ok = 0;
        int32_t *attractor = ok ? (int32_t *)malloc(n * sizeof(*attractor)) : NULL;
        int32_t *atom = ok ? (int32_t *)malloc(n * sizeof(*atom)) : NULL;
        int32_t *is_selected = ok ? (int32_t *)malloc(n * sizeof(*is_selected)) : NULL;
        int32_t *flow_status = ok ? (int32_t *)malloc(n * sizeof(*flow_status)) : NULL;
        int32_t *converged = ok ? (int32_t *)malloc(n * sizeof(*converged)) : NULL;
        double *attractor_xyz = ok ? (double *)malloc(n * 3u * sizeof(*attractor_xyz)) : NULL;
        double *force = ok ? (double *)malloc(n * 3u * sizeof(*force)) : NULL;
        int64_t *points = ok ? (int64_t *)malloc(n * sizeof(*points)) : NULL;
        if (!attractor || !atom || !is_selected || !flow_status || !converged || !attractor_xyz || !force || !points) ok = 0;
        if (ok) {
            for (int32_t i = 0; i < n_forces; ++i) {
                attractor[i] = forces[i].attractor_index;
                atom[i] = forces[i].atom_index;
                is_selected[i] = aim_h5_diag_is_selected(forces[i].atom_index, n_selected, selected);
                flow_status[i] = forces[i].flow_status;
                converged[i] = forces[i].converged;
                memcpy(attractor_xyz + 3u * (size_t)i, forces[i].attractor_xyz, 3u * sizeof(double));
                memcpy(force + 3u * (size_t)i, forces[i].force_au, 3u * sizeof(double));
                points[i] = forces[i].n_quadrature_points;
            }
            hsize_t d1[1] = {(hsize_t)n};
            hsize_t d2[2] = {(hsize_t)n, 3};
            ok = aim_h5_h5_replace_i32_arr(g, "attractor_index", 1, d1, attractor) &&
                 aim_h5_h5_replace_i32_arr(g, "atom_index_0based", 1, d1, atom) &&
                 aim_h5_h5_replace_i32_arr(g, "is_selected", 1, d1, is_selected) &&
                 aim_h5_h5_replace_i32_arr(g, "flow_status_by_basin", 1, d1, flow_status) &&
                 aim_h5_h5_replace_i32_arr(g, "converged_by_basin", 1, d1, converged) &&
                 aim_h5_h5_replace_i64_arr(g, "quadrature_points_by_basin", 1, d1, points) &&
                 aim_h5_h5_replace_f64_arr(g, "attractor_xyz_bohr", 2, d2, attractor_xyz) &&
                 aim_h5_h5_replace_f64_arr(g, "force_au", 2, d2, force);
        }
        free(attractor); free(atom); free(is_selected); free(flow_status); free(converged);
        free(attractor_xyz); free(force); free(points);
    }
    if (n_selected > 0 && selected) {
        hsize_t d1[1] = {(hsize_t)n_selected};
        ok = ok && aim_h5_h5_replace_i32_arr(g, "selected_basins_1based", 1, d1, selected);
    }
    if (n_forces > 0 && forces) {
        double selected_sum[3] = {0.0, 0.0, 0.0};
        for (int32_t i = 0; i < n_forces; ++i) {
            for (int k = 0; k < 3; ++k) selected_sum[k] += forces[i].force_au[k];
        }
        hsize_t d3[1] = {3};
        ok = ok && aim_h5_h5_replace_f64_arr(g, "selected_force_sum_au", 1, d3, selected_sum);
    }
    if (ok) ok = aim_h5_diag_publish_group(root, "ehrenfest_force", g);
    if (H5Gclose(g) < 0) ok = 0;
    return ok;
}

static int32_t aim_h5_diag_clear(const char *h5_path)
{
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1;
    int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) aim_h5_h5_delete_if_exists(g_aim, "diagnostics");
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_run_project_diagnostics(
    aim_ctx *ctx, const char *h5_path, const aim_h5_diagnostics_options *options_opt)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    aim_h5_diagnostics_options opt;
    memset(&opt, 0, sizeof(opt));
    if (options_opt) opt = *options_opt;
    const uint32_t known = AIM_H5_DIAG_NOETHER_CURRENT | AIM_H5_DIAG_EHRENFEST_FORCE |
                           AIM_H5_DIAG_IAS_CURRENT_FLUX;
    if ((opt.components & ~known) != 0 || opt.n_selected_basins < 0 ||
        (opt.n_selected_basins > 0 && !opt.selected_basins) ||
        opt.stored_boundary_motion < AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED ||
        opt.stored_boundary_motion > AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY) {
        return AIM_ERR_ARG;
    }
    if (!opt.components) return aim_h5_diag_clear(h5_path);
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;

    int32_t n_stored_basins = 0, has_bie = 0;
    int32_t basin_rc = aim_h5_read_basins(h5_path, &n_stored_basins, &has_bie, 0, NULL, NULL);
    if (basin_rc != AIM_OK) n_stored_basins = 0;
    int32_t *selected = NULL;
    int32_t n_selected = 0;
    int32_t rc = aim_h5_diag_load_selected_basins(h5_path, &opt, n_stored_basins, &selected, &n_selected);
    if (rc != AIM_OK) return rc;
    for (int32_t i = 0; i < n_selected; ++i) {
        if (selected[i] <= 0) {
            free(selected);
            return AIM_ERR_ARG;
        }
        for (int32_t j = 0; j < i; ++j) {
            if (selected[i] == selected[j]) { free(selected); return AIM_ERR_ARG; }
        }
    }

    aim_wfn *wfn = NULL;
    aim_wfx_4c_density *d4 = NULL;
    int32_t is_4c = 0, load_status = AIM_OK;
    int32_t need_wavefunction = (opt.components & (AIM_H5_DIAG_NOETHER_CURRENT |
                                                   AIM_H5_DIAG_IAS_CURRENT_FLUX |
                                                   AIM_H5_DIAG_EHRENFEST_FORCE)) != 0;
    if (need_wavefunction) {
        int32_t load_rc = aim_h5_diag_get_wfn_kind(h5_path, &wfn, &d4, &is_4c, &load_status);
        if (load_rc != AIM_OK) load_status = load_rc;
    }
    const int32_t n_source_atoms = wfn ? wfn->n_atoms : (d4 ? d4->real_n_atoms : 0);
    if (n_source_atoms > 0) {
        for (int32_t i = 0; i < n_selected; ++i) {
            if (selected[i] > n_source_atoms) {
                free(selected); aim_wfn_destroy(wfn); aim_wfx_4c_density_destroy(d4);
                return AIM_ERR_ARG;
            }
        }
    }

    aim_diagnostic_current_options current_options;
    memset(&current_options, 0, sizeof(current_options));
    if (opt.current_options) current_options = *opt.current_options;
    const double current_time = opt.current_options ? opt.current_options->time_au :
                                (wfn ? wfn->em_time_au : (d4 ? d4->em_time_au : 0.0));
    current_options.time_au = current_time;
    if (!isfinite(current_time) || current_options.density_time_mode < AIM_DIAGNOSTIC_DENSITY_TIME_UNAVAILABLE ||
        current_options.density_time_mode > AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK ||
        (current_options.density_time_mode == AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK &&
         !current_options.density_dt_eval) ||
        (current_options.density_time_mode != AIM_DIAGNOSTIC_DENSITY_TIME_CALLBACK &&
         current_options.density_dt_eval)) {
        free(selected); aim_wfn_destroy(wfn); aim_wfx_4c_density_destroy(d4);
        return AIM_ERR_ARG;
    }
    const char *frame = wfn ? "selected scalar WFX state in its stored Cartesian frame" :
                        d4 ? "selected 4-component WFX state in its stored Cartesian frame" :
                             "selected AIM-H5 state; frame unavailable";
    const char *operator_name = d4 ? "Dirac Noether probability current c psi^dagger alpha psi" :
        (wfn && wfn->wfx_is_spinor ? "unavailable: two-component spinor current operator is not implemented" :
         "scalar Noether probability current including stored electromagnetic gauge term");

    aim_diagnostic_current_result generic_result;
    memset(&generic_result, 0, sizeof(generic_result));
    generic_result.signed_lab_flux_e_per_au = NAN;
    generic_result.boundary_transport_e_per_au = NAN;
    generic_result.signed_relative_flux_e_per_au = NAN;
    generic_result.continuity_surface_rms_e_bohr3_au = NAN;
    generic_result.continuity_surface_l1_e_per_bohr_au = NAN;
    double *generic_current = NULL;
    int32_t generic_status = AIM_ERR_UNSUPPORTED;
    const char *generic_reason = "no IAS surface was supplied";
    int generic_available = 0;
    int32_t n_basin_samples = 0, basin_current_status = AIM_ERR_UNSUPPORTED;
    int32_t *basin_atom_index = NULL;
    double *basin_xyz = NULL, *basin_current = NULL;
    const char *basin_current_reason = "basin point current was not requested";
    if (opt.components & AIM_H5_DIAG_NOETHER_CURRENT) {
        basin_current_status = aim_h5_diag_sample_basin_currents(
            ctx, h5_path, wfn, d4, n_stored_basins, selected, n_selected, current_time,
            &n_basin_samples, &basin_atom_index, &basin_xyz, &basin_current);
        basin_current_reason = basin_current_status == AIM_OK
            ? "point samples at stored basin centers/attractors; no basin integral is implied"
            : "stored basin centers or current field are unavailable";
    }
    aim_diagnostic_surface supplied_surface;
    if (opt.surface) {
        supplied_surface = *opt.surface;
        if (supplied_surface.surface_kind != AIM_DIAGNOSTIC_SURFACE_IAS_PATCH) {
            free(basin_atom_index); free(basin_xyz); free(basin_current);
            free(selected); aim_wfn_destroy(wfn); aim_wfx_4c_density_destroy(d4);
            return AIM_ERR_UNSUPPORTED;
        }
        if (opt.components & AIM_H5_DIAG_NOETHER_CURRENT) {
            if (wfn && wfn->wfx_is_spinor) {
                generic_status = AIM_ERR_UNSUPPORTED;
                generic_reason = "two-component spinor current is not represented by the scalar current evaluator";
            } else if (d4) {
                generic_current = (double *)malloc((size_t)supplied_surface.n_vertices * 3u * sizeof(double));
                generic_status = generic_current ? aim_diagnostic_current_4c(
                    ctx, d4, &supplied_surface, &current_options, generic_current, &generic_result) : AIM_ERR_NOMEM;
                generic_available = generic_status == AIM_OK || generic_status == AIM_ERR_CONVERGE;
                generic_reason = generic_available ?
                    (generic_status == AIM_OK ? "available on caller-supplied IAS patch" :
                     "current and raw quadrature result available; requested quadrature tolerance was not met") :
                    "current evaluation failed";
            } else if (wfn) {
                generic_current = (double *)malloc((size_t)supplied_surface.n_vertices * 3u * sizeof(double));
                generic_status = generic_current ? aim_diagnostic_current_wfn(
                    ctx, wfn, &supplied_surface, &current_options, generic_current, &generic_result) : AIM_ERR_NOMEM;
                generic_available = generic_status == AIM_OK || generic_status == AIM_ERR_CONVERGE;
                generic_reason = generic_available ?
                    (generic_status == AIM_OK ? "available on caller-supplied IAS patch" :
                     "current and raw quadrature result available; requested quadrature tolerance was not met") :
                    "current evaluation failed";
            } else {
                generic_reason = "selected wavefunction could not be loaded";
                generic_status = load_status;
            }
        }
    } else if ((opt.components & AIM_H5_DIAG_NOETHER_CURRENT) != 0) {
        generic_reason = "current vector output requires an IAS patch; request IAS_CURRENT_FLUX or supply a patch";
    }

    aim_h5_diag_surface_set ias;
    memset(&ias, 0, sizeof(ias));
    aim_h5_diag_current_rows rows;
    memset(&rows, 0, sizeof(rows));
    double *ias_current = NULL;
    int32_t ias_generation_status = AIM_ERR_UNSUPPORTED;
    int32_t ias_status = AIM_ERR_UNSUPPORTED;
    int32_t ias_available = 0;
    const char *ias_reason = "IAS current flux was not requested";
    if (opt.components & AIM_H5_DIAG_IAS_CURRENT_FLUX) {
        if (!wfn && !d4) {
            ias_reason = "selected wavefunction could not be loaded";
            ias_status = load_status;
        } else if (wfn && wfn->wfx_is_spinor) {
            ias_reason = "two-component spinor current is not represented by the scalar current evaluator";
            ias_status = AIM_ERR_UNSUPPORTED;
        } else {
            ias_status = aim_h5_diag_load_ias_with_generation(ctx, h5_path, &ias, &ias_generation_status);
            if (ias_status == AIM_OK && ias.n_patches > 0) {
                const size_t np = (size_t)ias.n_patches;
                const size_t per_patch_vertices = 1u + AIM_H5_DIAG_IAS_NQ;
                const size_t per_patch_triangles = (size_t)AIM_H5_DIAG_IAS_NP +
                    (size_t)(AIM_H5_DIAG_IAS_NT - 1) * AIM_H5_DIAG_IAS_NP * 2u;
                size_t nrows = np, nv = np * per_patch_vertices, ncur = 0;
                if (!aim_h5_diag_size_mul(nv, 3u, &ncur) || ncur > SIZE_MAX / sizeof(double) ||
                    nv > SIZE_MAX / (3u * sizeof(double))) {
                    ias_status = AIM_ERR_RANGE;
                } else {
                    rows.flux = (double *)malloc(nrows * sizeof(double));
                    rows.boundary_transport = (double *)malloc(nrows * sizeof(double));
                    rows.relative_flux = (double *)malloc(nrows * sizeof(double));
                    rows.area = (double *)malloc(nrows * sizeof(double));
                    rows.continuity_rms = (double *)malloc(nrows * sizeof(double));
                    rows.continuity_l1 = (double *)malloc(nrows * sizeof(double));
                    rows.flux_error = (double *)malloc(nrows * sizeof(double));
                    rows.boundary_error = (double *)malloc(nrows * sizeof(double));
                    rows.continuity_error = (double *)malloc(nrows * sizeof(double));
                    rows.relative_available = (int32_t *)malloc(nrows * sizeof(int32_t));
                    rows.continuity_available = (int32_t *)malloc(nrows * sizeof(int32_t));
                    rows.quadrature_converged = (int32_t *)malloc(nrows * sizeof(int32_t));
                    rows.quadrature_max_depth_reached = (int32_t *)malloc(nrows * sizeof(int32_t));
                    rows.triangles_total = (int32_t *)malloc(nrows * sizeof(int32_t));
                    rows.triangles_integrated = (int32_t *)malloc(nrows * sizeof(int32_t));
                    rows.status = (int32_t *)malloc(nrows * sizeof(int32_t));
                    ias_current = (double *)calloc(ncur, sizeof(double));
                    if (!rows.flux || !rows.boundary_transport || !rows.relative_flux || !rows.area ||
                        !rows.continuity_rms || !rows.continuity_l1 || !rows.flux_error ||
                        !rows.boundary_error || !rows.continuity_error || !rows.relative_available ||
                        !rows.continuity_available || !rows.quadrature_converged ||
                        !rows.quadrature_max_depth_reached || !rows.triangles_total ||
                        !rows.triangles_integrated || !rows.status || !ias_current) {
                        ias_status = AIM_ERR_NOMEM;
                    } else {
                        for (int32_t p = 0; p < ias.n_patches; ++p) {
                            rows.flux[p] = NAN;
                            rows.boundary_transport[p] = NAN;
                            rows.relative_flux[p] = NAN;
                            rows.area[p] = NAN;
                            rows.continuity_rms[p] = NAN;
                            rows.continuity_l1[p] = NAN;
                            rows.flux_error[p] = NAN;
                            rows.boundary_error[p] = NAN;
                            rows.continuity_error[p] = NAN;
                            rows.relative_available[p] = 0;
                            rows.continuity_available[p] = 0;
                            rows.quadrature_converged[p] = 0;
                            rows.quadrature_max_depth_reached[p] = 0;
                            rows.triangles_total[p] = (int32_t)per_patch_triangles;
                            rows.triangles_integrated[p] = 0;
                            rows.status[p] = AIM_ERR_UNSUPPORTED;
                        }
                        for (size_t i = 0; i < ncur; ++i) ias_current[i] = NAN;
                        int32_t *patch_triangles = (int32_t *)malloc(per_patch_triangles * 3u * sizeof(int32_t));
                        int32_t any_quadrature_unconverged = 0;
                        if (!patch_triangles) {
                            ias_status = AIM_ERR_NOMEM;
                            ias_reason = "patch triangle allocation failed";
                        }
                        const int32_t per_patch_vertices_i32 = (int32_t)per_patch_vertices;
                        const int32_t per_patch_triangles_i32 = (int32_t)per_patch_triangles;
                        for (int32_t p = 0; patch_triangles && p < ias.n_patches; ++p) {
                            rows.flux[p] = NAN;
                            const int32_t pmove = (opt.stored_boundary_motion == AIM_DIAGNOSTIC_BOUNDARY_VERTEX_VELOCITY)
                                ? AIM_DIAGNOSTIC_BOUNDARY_UNSPECIFIED : opt.stored_boundary_motion;
                            const int32_t voff = p * per_patch_vertices_i32;
                            for (int32_t k = 0; k < per_patch_triangles_i32 * 3; ++k) {
                                patch_triangles[k] = ias.triangles[
                                    (size_t)p * (size_t)per_patch_triangles_i32 * 3u + (size_t)k] - voff;
                            }
                            aim_diagnostic_surface patch = {
                                per_patch_vertices_i32,
                                per_patch_triangles_i32,
                                ias.xyz + (size_t)p * (size_t)per_patch_vertices_i32 * 3u,
                                patch_triangles,
                                NULL,
                                AIM_DIAGNOSTIC_SURFACE_IAS_PATCH,
                                pmove
                            };
                            aim_diagnostic_current_result one;
                            int32_t one_rc = d4 ? aim_diagnostic_current_4c(
                                ctx, d4, &patch, &current_options,
                                ias_current + (size_t)p * (size_t)per_patch_vertices_i32 * 3u, &one) :
                                aim_diagnostic_current_wfn(
                                    ctx, wfn, &patch, &current_options,
                                    ias_current + (size_t)p * (size_t)per_patch_vertices_i32 * 3u, &one);
                            rows.status[p] = one_rc;
                            if (one_rc == AIM_OK || one_rc == AIM_ERR_CONVERGE) {
                                rows.flux[p] = one.signed_lab_flux_e_per_au;
                                rows.boundary_transport[p] = one.boundary_transport_e_per_au;
                                rows.relative_flux[p] = one.signed_relative_flux_e_per_au;
                                rows.area[p] = one.mesh_area_bohr2;
                                rows.continuity_rms[p] = one.continuity_surface_rms_e_bohr3_au;
                                rows.continuity_l1[p] = one.continuity_surface_l1_e_per_bohr_au;
                                rows.flux_error[p] = one.lab_flux_error_estimate_e_per_au;
                                rows.boundary_error[p] = one.boundary_transport_error_estimate_e_per_au;
                                rows.continuity_error[p] = one.continuity_l1_error_estimate_e_per_bohr_au;
                                rows.relative_available[p] = one.relative_flux_available;
                                rows.continuity_available[p] = one.continuity_control_available;
                                rows.quadrature_converged[p] = one.quadrature_converged;
                                rows.quadrature_max_depth_reached[p] = one.quadrature_max_depth_reached;
                                rows.triangles_total[p] = one.n_triangles_total;
                                rows.triangles_integrated[p] = one.n_triangles_integrated;
                                if (one_rc == AIM_ERR_CONVERGE || !one.quadrature_converged)
                                    any_quadrature_unconverged = 1;
                                ++ias_available;
                            }
                            rows.status[p] = one_rc;
                        }
                        free(patch_triangles);
                        if (patch_triangles) {
                            ias_status = ias_available > 0 ?
                                (ias_available == ias.n_patches &&
                                 ias.n_unconverged == 0 && !any_quadrature_unconverged
                                    ? AIM_OK : AIM_ERR_CONVERGE) : AIM_ERR_UNSUPPORTED;
                            if (ias_available > 0) {
                                ias_reason = ias_available == ias.n_patches && ias.n_unconverged == 0 &&
                                             !any_quadrature_unconverged
                                    ? "open IAS patch flux available; no closed-basin balance inferred"
                                    : "partial mesh or quadrature convergence; raw per-patch values and estimates are retained";
                            } else {
                                ias_reason = "current evaluation failed on all IAS patches";
                            }
                        }
                    }
                }
            } else if (ias_status == AIM_OK) {
                ias_status = AIM_ERR_UNSUPPORTED;
                ias_reason = "no converged IAS patches are available";
            } else {
                ias_reason = "Cartesian IAS surface is unavailable or could not be generated";
            }
        }
    }

    int32_t force_available = 0;
    int32_t force_status = AIM_ERR_UNSUPPORTED;
    const char *force_reason = "Ehrenfest force was not requested";
    aim_ehrenfest_force_report force_report;
    memset(&force_report, 0, sizeof(force_report));
    aim_ehrenfest_force_basin *forces = NULL;
    int32_t n_forces = 0, n_force_reported = 0, n_force_unmatched = 0, n_force_unselected = 0;
    int32_t force_balance_matches_partition = 0;
    double force_coordinate_tolerance = NAN;
    aim_cp *stored_cps = NULL;
    int32_t *ordered_cp = NULL, *ordered_atom = NULL;
    int32_t n_stored_cps = 0, n_ordered_attractors = 0;
    aim_cp_search_options force_cp_options;
    memset(&force_cp_options, 0, sizeof(force_cp_options));
    if (opt.components & AIM_H5_DIAG_EHRENFEST_FORCE) {
        if (is_4c || d4) {
            force_reason = "true four-component spinor stress is not represented by the scalar Ehrenfest force API";
        } else if (!wfn) {
            force_reason = "selected scalar wavefunction could not be loaded";
            force_status = load_status;
        } else if (!aim_h5_diag_force_supported(wfn, &force_reason)) {
            force_status = AIM_ERR_UNSUPPORTED;
        } else {
            aim_cp_search_report cp_report;
            memset(&cp_report, 0, sizeof(cp_report));
            int32_t cp_rc = aim_h5_read_topology(h5_path, &n_stored_cps, 0, NULL, &cp_report);
            if (cp_rc != AIM_OK || n_stored_cps <= 0 || cp_report.rho_floor <= 0.0) {
                force_status = cp_rc == AIM_OK ? AIM_ERR_UNSUPPORTED : cp_rc;
                force_reason = "stored scalar critical-point table is unavailable for force partition matching";
            } else {
                if ((size_t)n_stored_cps > SIZE_MAX / sizeof(*stored_cps) ||
                    (size_t)n_stored_cps > SIZE_MAX / sizeof(*ordered_cp)) {
                    force_status = AIM_ERR_RANGE;
                    force_reason = "stored critical-point table exceeds addressable memory";
                } else {
                    stored_cps = (aim_cp *)calloc((size_t)n_stored_cps, sizeof(*stored_cps));
                    ordered_cp = (int32_t *)malloc((size_t)n_stored_cps * sizeof(*ordered_cp));
                    ordered_atom = (int32_t *)malloc((size_t)n_stored_cps * sizeof(*ordered_atom));
                    if (!stored_cps || !ordered_cp || !ordered_atom) {
                        force_status = AIM_ERR_NOMEM;
                        force_reason = "stored critical-point mapping allocation failed";
                    } else {
                        int32_t n_read_cp = 0;
                        cp_rc = aim_h5_read_topology(h5_path, &n_read_cp, n_stored_cps,
                                                     stored_cps, &cp_report);
                        if (cp_rc != AIM_OK || n_read_cp != n_stored_cps) {
                            force_status = cp_rc == AIM_OK ? AIM_ERR_PARSE : cp_rc;
                            force_reason = "stored critical-point coordinates could not be read";
                        } else {
                            n_ordered_attractors = aim_h5_diag_order_stored_attractors(
                                wfn, n_stored_cps, stored_cps, ordered_cp, ordered_atom);
                            if (n_ordered_attractors < 0) {
                                force_status = AIM_ERR_NOMEM;
                                force_reason = "attractor ordering allocation failed";
                            } else if (n_ordered_attractors <= 0 ||
                                       (size_t)n_stored_cps > SIZE_MAX / sizeof(*forces)) {
                                force_status = n_ordered_attractors <= 0 ? AIM_ERR_UNSUPPORTED : AIM_ERR_RANGE;
                                force_reason = "stored topology contains no addressable attractors";
                            } else {
                                double margin = 0.0;
                                int margin_count = 0;
                                for (int d = 0; d < 3; ++d) {
                                    double lo = DBL_MAX;
                                    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
                                        lo = fmin(lo, wfn->atom_xyz[3u * (size_t)a + (size_t)d]);
                                    }
                                    const double candidate = lo - cp_report.box_lo[d];
                                    if (!isfinite(candidate) || !(candidate > 0.0)) { margin_count = -1; break; }
                                    if (margin_count > 0 &&
                                        fabs(candidate - margin) > 1e-7 * fmax(1.0, fabs(candidate))) {
                                        margin_count = -1;
                                        break;
                                    }
                                    margin = candidate;
                                    ++margin_count;
                                }
                                if (margin_count != 3) {
                                    force_status = AIM_ERR_PARSE;
                                    force_reason = "stored topology does not provide a recoverable critical-point search box";
                                } else {
                                    force_cp_options.rho_floor = cp_report.rho_floor;
                                    force_cp_options.box_margin = margin;
                                    int32_t max_forces = n_stored_cps;
                                    forces = (aim_ehrenfest_force_basin *)calloc((size_t)max_forces, sizeof(*forces));
                                    if (!forces) {
                                        force_status = AIM_ERR_NOMEM;
                                        force_reason = "force table allocation failed";
                                    } else {
                                        force_status = aim_diagnostic_ehrenfest_force_wfn(
                                            ctx, wfn, &force_cp_options, NULL,
                                            max_forces, forces, &force_report);
                                        n_force_reported = force_report.n_basins;
                                        int32_t api_has_rows = n_force_reported > 0 &&
                                            (force_status == AIM_OK || force_status == AIM_ERR_CONVERGE);
                                        if (api_has_rows) {
                                            n_forces = aim_h5_diag_match_force_rows(
                                                wfn, n_stored_cps, stored_cps, n_ordered_attractors,
                                                ordered_cp, ordered_atom, n_selected, selected,
                                                n_force_reported, forces, &n_force_unmatched,
                                                &n_force_unselected, &force_coordinate_tolerance);
                                            if (n_forces < 0) n_forces = 0;
                                        } else {
                                            n_force_unmatched = n_force_reported;
                                        }
                                        force_balance_matches_partition =
                                            api_has_rows && n_force_unmatched == 0 && n_force_unselected == 0 &&
                                            n_forces == n_force_reported && n_forces == n_ordered_attractors;
                                        force_available = n_forces > 0;
                                        force_reason = force_available
                                            ? (force_status == AIM_OK && force_balance_matches_partition
                                                ? "force rows matched to stored attractor coordinates and atom labels"
                                                : force_status == AIM_ERR_CONVERGE
                                                    ? "matched raw force values available with unconverged BK flow; force-specific error is unavailable"
                                                    : "matched selected force rows available; unmatched rows were withheld")
                                            : "no force rows matched the stored attractor coordinates, labels, and selection";
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    const int32_t noether_available = generic_available || basin_current_status == AIM_OK || ias_available > 0;
    const char *noether_reason = generic_available ? generic_reason :
        basin_current_status == AIM_OK ? basin_current_reason :
        ias_available > 0 ? "current vectors are available on IAS patches; flux is recorded separately" :
        (opt.components & AIM_H5_DIAG_NOETHER_CURRENT) ?
            "no point or IAS current vectors could be evaluated" :
            "Noether current was not requested";

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1, g_diag = -1;
    int close_mol = 0;
    int32_t open_rc = AIM_ERR_IO;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim >= 0) {
        g_diag = H5Gcreate_anon(g_aim, H5P_DEFAULT, H5P_DEFAULT);
        int ok = g_diag >= 0 &&
            aim_h5_h5_replace_str_scalar(g_diag, "schema", "aim.diagnostics.v1") &&
            aim_h5_h5_replace_i32_scalar(g_diag, "requested_components", (int32_t)opt.components) &&
            aim_h5_h5_replace_i32_scalar(g_diag, "n_selected_basins", n_selected) &&
            aim_h5_h5_replace_f64_scalar(g_diag, "time_au", current_time) &&
            aim_h5_h5_replace_str_scalar(g_diag, "frame", frame) &&
            aim_h5_h5_replace_i32_scalar(g_diag, "is_four_component", is_4c);
        if (ok && opt.selected_basins && n_selected > 0) {
            hsize_t d1[1] = {(hsize_t)n_selected};
            ok = aim_h5_h5_replace_i32_arr(g_diag, "selected_basins_1based", 1, d1, selected);
        } else if (ok && n_selected > 0) {
            hsize_t d1[1] = {(hsize_t)n_selected};
            ok = aim_h5_h5_replace_i32_arr(g_diag, "selected_basins_1based", 1, d1, selected);
        }
        if (ok && (opt.components & AIM_H5_DIAG_NOETHER_CURRENT)) {
            ok = aim_h5_diag_write_current_result(
                g_diag, "noether_current", noether_available, noether_reason, operator_name,
                frame, current_time, opt.surface ? &supplied_surface : NULL,
                generic_available ? &generic_result : NULL,
                generic_available ? generic_current : NULL, generic_status,
                n_basin_samples, basin_atom_index, basin_xyz, basin_current, &current_options,
                d4 ? AIM_DIAGNOSTIC_CURRENT_OPERATOR_DIRAC_PROBABILITY : AIM_DIAGNOSTIC_CURRENT_OPERATOR_SCALAR_PROBABILITY);
        }
        if (ok && (opt.components & AIM_H5_DIAG_IAS_CURRENT_FLUX)) {
            ok = aim_h5_diag_write_ias_result(
                g_diag, &ias, &rows, ias_current,
                opt.stored_boundary_motion, operator_name, frame, current_time,
                d4 ? AIM_DIAGNOSTIC_CURRENT_OPERATOR_DIRAC_PROBABILITY : AIM_DIAGNOSTIC_CURRENT_OPERATOR_SCALAR_PROBABILITY,
                &current_options);
            if (ok) {
                hid_t gias = aim_h5_h5_group_open_opt(g_diag, "ias_current_flux");
                if (gias >= 0) {
                    int32_t relative_available = ias_available > 0 && ias_available == ias.n_patches;
                    int32_t continuity_available = relative_available;
                    int32_t n_quad_unconverged = 0;
                    for (int32_t p = 0; p < ias.n_patches; ++p) {
                        if (rows.status && (rows.status[p] == AIM_OK || rows.status[p] == AIM_ERR_CONVERGE)) {
                            if (!rows.relative_available[p]) relative_available = 0;
                            if (!rows.continuity_available[p]) continuity_available = 0;
                            if (!rows.quadrature_converged[p]) ++n_quad_unconverged;
                        } else {
                            relative_available = 0;
                            continuity_available = 0;
                        }
                    }
                    ok = aim_h5_h5_replace_i32_scalar(gias, "available", ias_available > 0) &&
                         aim_h5_h5_replace_i32_scalar(gias, "computation_status", ias_status) &&
                         aim_h5_h5_replace_i32_scalar(gias, "n_flux_available_patches", ias_available) &&
                         aim_h5_h5_replace_i32_scalar(gias, "n_quadrature_unconverged_patches", n_quad_unconverged) &&
                         aim_h5_h5_replace_i32_scalar(gias, "relative_flux_available", relative_available) &&
                         aim_h5_h5_replace_i32_scalar(gias, "continuity_control_available", continuity_available) &&
                         aim_h5_diag_write_text(gias, "availability_reason", ias_reason) &&
                         aim_h5_h5_replace_i32_scalar(gias, "cartesian_ias_generation_status", ias_generation_status);
                    if (H5Gclose(gias) < 0) ok = 0;
                } else ok = 0;
            }
        }
        if (ok && (opt.components & AIM_H5_DIAG_EHRENFEST_FORCE)) {
            const char *actual_frame = wfn ? "scalar wavefunction Cartesian frame; field-free stationary model" : frame;
            ok = aim_h5_diag_write_force(g_diag, force_available, force_reason, force_status,
                                         actual_frame, selected, n_selected, n_forces,
                                         n_force_reported, n_force_unmatched, n_force_unselected,
                                         force_coordinate_tolerance, force_balance_matches_partition,
                                         forces, force_report.n_basins > 0 ? &force_report : NULL);
        }
        if (ok) ok = aim_h5_diag_publish_group(g_aim, "diagnostics", g_diag);
        if (g_diag >= 0 && H5Gclose(g_diag) < 0) ok = 0;
        if (!ok) open_rc = AIM_ERR_IO;
        else open_rc = AIM_OK;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    free(generic_current);
    free(basin_atom_index);
    free(basin_xyz);
    free(basin_current);
    free(ias_current);
    free(rows.flux); free(rows.boundary_transport); free(rows.relative_flux); free(rows.area);
    free(rows.continuity_rms); free(rows.continuity_l1); free(rows.flux_error);
    free(rows.boundary_error); free(rows.continuity_error); free(rows.relative_available);
    free(rows.continuity_available); free(rows.quadrature_converged);
    free(rows.quadrature_max_depth_reached); free(rows.triangles_total);
    free(rows.triangles_integrated); free(rows.status);
    aim_h5_diag_surface_set_free(&ias);
    free(forces);
    free(stored_cps);
    free(ordered_cp);
    free(ordered_atom);
    free(selected);
    aim_wfn_destroy(wfn);
    aim_wfx_4c_density_destroy(d4);
    return open_rc;
}

#else

int32_t aim_h5_run_project_diagnostics(
    aim_ctx *ctx, const char *h5_path, const aim_h5_diagnostics_options *options_opt)
{
    (void)ctx;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    if (options_opt && (options_opt->components & ~(AIM_H5_DIAG_NOETHER_CURRENT |
        AIM_H5_DIAG_EHRENFEST_FORCE | AIM_H5_DIAG_IAS_CURRENT_FLUX))) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

#endif
