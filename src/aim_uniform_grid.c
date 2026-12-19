/*
 * aim_uniform_grid.c — Isolated Real-Space /fields/uniform_grid Codec,
 *                      C2 Cubic B-Spline Evaluator, & Zero-Flux Basin Driver
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#include <float.h>

#ifndef AIM_HAVE_HDF5

int32_t aim_h5_write_uniform_grid(
    const char *aimh5_path,
    const int32_t mesh3[3],
    const double origin_bohr3[3],
    const double axes_bohr9[9],
    const double *rho_grid,
    double nelec_opt,
    int32_t nelec_source_reported)
{
    (void)nelec_opt; (void)nelec_source_reported;
    if (!aimh5_path || !*aimh5_path || !mesh3 || !origin_bohr3 || !axes_bohr9 || !rho_grid) {
        return AIM_ERR_ARG;
    }
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_uniform_grid_info(
    const char *aimh5_path,
    int32_t mesh_out3[3],
    double origin_bohr_out3[3],
    double axes_bohr_out9[9])
{
    (void)mesh_out3; (void)origin_bohr_out3; (void)axes_bohr_out9;
    if (!aimh5_path || !*aimh5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_eval_uniform_grid_density(
    const char *aimh5_path,
    aim_int n_pts,
    const double *xyz_bohr,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out)
{
    if (!aimh5_path || !*aimh5_path || n_pts < 0 || deriv_order < 0 || deriv_order > 2 ||
        (n_pts > 0 && (!xyz_bohr || !rho_out)) ||
        (n_pts > 0 && deriv_order >= 1 && !grad_out) ||
        (n_pts > 0 && deriv_order >= 2 && !hess_out)) {
        return AIM_ERR_ARG;
    }
    return AIM_ERR_UNSUPPORTED;
}

#else

typedef struct aim_ugrid_field {
    int32_t mesh[3];
    double  origin[3];
    double  axes[9];      /* row-major step vectors h0, h1, h2 in bohr */
    double  inv_axes[9];  /* axes^{-1} */
    double  cell_vol;     /* |det(axes)| = voxel volume */
    double  nelec;
    int32_t nelec_source_reported;
    double  box_reference_integral;
    double  boundary_max_rho;
    double  max_rho;
    int32_t pseudo_density;
    int32_t field_kind_reported;
    int32_t paw_core_restoration_reported;
    int32_t paw_core_restored;
    int32_t charge_reference_available;
    char    charge_model[64];
    size_t  n_atoms;
    double *nuclear_charges;
    double *basin_charge_references;
    double *centers;
    double *rho;
} aim_ugrid_field;

static void aim_ugrid_field_free(aim_ugrid_field *ug)
{
    if (!ug) return;
    free(ug->rho);
    free(ug->nuclear_charges);
    free(ug->basin_charge_references);
    free(ug->centers);
    memset(ug, 0, sizeof(*ug));
}

static int32_t aim_ugrid_clamp_idx(int32_t idx, int32_t n)
{
    if (idx < 0) return 0;
    if (idx >= n) return n - 1;
    return idx;
}

static void aim_ugrid_grid_metrics(
    const int32_t mesh[3], double voxel_vol, const double *rho,
    double *ref_integral_out, double *bnd_max_out, double *max_out)
{
    double sum = 0.0, comp = 0.0, bmax = 0.0, gmax = 0.0;
    const size_t n12 = (size_t)mesh[1] * (size_t)mesh[2];
    for (int32_t i0 = 0; i0 < mesh[0]; ++i0) {
        double w0 = (i0 == 0 || i0 == mesh[0] - 1) ? 0.5 : 1.0;
        const size_t off0 = (size_t)i0 * n12;
        for (int32_t i1 = 0; i1 < mesh[1]; ++i1) {
            double w1 = (i1 == 0 || i1 == mesh[1] - 1) ? 0.5 : 1.0;
            const size_t off1 = off0 + (size_t)i1 * (size_t)mesh[2];
            for (int32_t i2 = 0; i2 < mesh[2]; ++i2) {
                double w2 = (i2 == 0 || i2 == mesh[2] - 1) ? 0.5 : 1.0;
                double v = rho[off1 + (size_t)i2];
                aim_h5_solid_kahan_add(w0 * w1 * w2 * v, &sum, &comp);
                if (fabs(v) > gmax) gmax = fabs(v);
                if (i0 == 0 || i0 == mesh[0] - 1 ||
                    i1 == 0 || i1 == mesh[1] - 1 ||
                    i2 == 0 || i2 == mesh[2] - 1) {
                    if (fabs(v) > bmax) bmax = fabs(v);
                }
            }
        }
    }
    if (ref_integral_out) *ref_integral_out = sum * voxel_vol;
    if (bnd_max_out) *bnd_max_out = bmax;
    if (max_out) *max_out = gmax;
}

static void aim_ugrid_to_grid_coords(
    const aim_ugrid_field *ug, const double xyz[3], double u_out[3])
{
    double dx[3] = {
        xyz[0] - ug->origin[0],
        xyz[1] - ug->origin[1],
        xyz[2] - ug->origin[2]
    };
    for (int d = 0; d < 3; ++d) {
        u_out[d] = dx[0] * ug->inv_axes[0 * 3 + d] +
                   dx[1] * ug->inv_axes[1 * 3 + d] +
                   dx[2] * ug->inv_axes[2 * 3 + d];
    }
}

static void aim_ugrid_from_grid_coords(
    const aim_ugrid_field *ug, const double u[3], double xyz_out[3])
{
    for (int j = 0; j < 3; ++j) {
        xyz_out[j] = ug->origin[j] +
                     u[0] * ug->axes[0 * 3 + j] +
                     u[1] * ug->axes[1 * 3 + j] +
                     u[2] * ug->axes[2 * 3 + j];
    }
}

static int32_t aim_ugrid_eval_point(
    const aim_ugrid_field *ug, const double xyz[3], int32_t deriv_order,
    double *rho_out, double grad_out[3], double hess_out[9])
{
    if (!ug || !xyz || !rho_out) return AIM_ERR_ARG;
    double u[3];
    aim_ugrid_to_grid_coords(ug, xyz, u);
    for (int d = 0; d < 3; ++d) {
        if (!isfinite(u[d])) return AIM_ERR_RANGE;
        if (u[d] < 0.0 || u[d] > (double)(ug->mesh[d] - 1)) {
            *rho_out = 0.0;
            if (deriv_order >= 1 && grad_out) {
                grad_out[0] = 0.0; grad_out[1] = 0.0; grad_out[2] = 0.0;
            }
            if (deriv_order >= 2 && hess_out) {
                for (int k = 0; k < 9; ++k) hess_out[k] = 0.0;
            }
            return AIM_OK;
        }
    }

    double b0[3][4], b1[3][4], b2[3][4];
    int32_t idx[3][4];
    for (int d = 0; d < 3; ++d) {
        int32_t i_base = (int32_t)floor(u[d]);
        if (i_base >= ug->mesh[d] - 1) i_base = ug->mesh[d] - 2;
        if (i_base < 0) i_base = 0;
        double t = u[d] - (double)i_base;
        for (int k = 0; k < 4; ++k) idx[d][k] = aim_ugrid_clamp_idx(i_base - 1 + k, ug->mesh[d]);
        aim_h5_solid_bspline_weights(t, 1.0, b0[d],
                                     (deriv_order >= 1) ? b1[d] : NULL,
                                     (deriv_order >= 2) ? b2[d] : NULL);
    }

    const int32_t n12 = ug->mesh[1] * ug->mesh[2];
    const int32_t n2 = ug->mesh[2];
    double val = 0.0, g_u[3] = {0.0, 0.0, 0.0};
    double h_u[3][3] = {{0.0}};
    for (int k0 = 0; k0 < 4; ++k0) {
        const double *slice0 = ug->rho + (size_t)idx[0][k0] * (size_t)n12;
        for (int k1 = 0; k1 < 4; ++k1) {
            const double *row1 = slice0 + (size_t)idx[1][k1] * (size_t)n2;
            for (int k2 = 0; k2 < 4; ++k2) {
                double c = row1[idx[2][k2]];
                val += c * b0[0][k0] * b0[1][k1] * b0[2][k2];
                if (deriv_order >= 1) {
                    g_u[0] += c * b1[0][k0] * b0[1][k1] * b0[2][k2];
                    g_u[1] += c * b0[0][k0] * b1[1][k1] * b0[2][k2];
                    g_u[2] += c * b0[0][k0] * b0[1][k1] * b1[2][k2];
                }
                if (deriv_order >= 2) {
                    h_u[0][0] += c * b2[0][k0] * b0[1][k1] * b0[2][k2];
                    h_u[1][1] += c * b0[0][k0] * b2[1][k1] * b0[2][k2];
                    h_u[2][2] += c * b0[0][k0] * b0[1][k1] * b2[2][k2];
                    h_u[0][1] += c * b1[0][k0] * b1[1][k1] * b0[2][k2];
                    h_u[0][2] += c * b1[0][k0] * b0[1][k1] * b1[2][k2];
                    h_u[1][2] += c * b0[0][k0] * b1[1][k1] * b1[2][k2];
                }
            }
        }
    }
    *rho_out = val;
    if (deriv_order >= 1 && grad_out) {
        for (int a = 0; a < 3; ++a) {
            grad_out[a] = ug->inv_axes[a * 3 + 0] * g_u[0] +
                          ug->inv_axes[a * 3 + 1] * g_u[1] +
                          ug->inv_axes[a * 3 + 2] * g_u[2];
        }
    }
    if (deriv_order >= 2 && hess_out) {
        h_u[1][0] = h_u[0][1];
        h_u[2][0] = h_u[0][2];
        h_u[2][1] = h_u[1][2];
        for (int a = 0; a < 3; ++a) {
            for (int b = a; b < 3; ++b) {
                double s = 0.0;
                for (int i = 0; i < 3; ++i) {
                    for (int j = 0; j < 3; ++j) {
                        s += ug->inv_axes[a * 3 + i] * ug->inv_axes[b * 3 + j] * h_u[i][j];
                    }
                }
                hess_out[3 * a + b] = s;
                hess_out[3 * b + a] = s;
            }
        }
    }
    return AIM_OK;
}

static int32_t aim_ugrid_density_jet(
    void *user, const double xyz[3], int32_t order, double *scratch,
    double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    return aim_ugrid_eval_point((const aim_ugrid_field *)user, xyz, order, rho, grad, hess);
}

static int32_t aim_ugrid_read_electron_count(
    hid_t mol, hid_t gug, double *ne_out, int32_t *reported_out)
{
    *ne_out = NAN;
    *reported_out = 0;
    int has_total = aim_h5_h5_link_exists(gug, "nelec");
    double total = NAN;
    if (has_total && (!aim_h5_h5_get_f64_scalar(gug, "nelec", &total) || !isfinite(total) || total < 0.0))
        return AIM_ERR_PARSE;
    if (aim_h5_h5_link_exists(mol, "system/n_electrons")) {
        double sys = NAN;
        if (!aim_h5_h5_get_f64_scalar(mol, "system/n_electrons", &sys) || !isfinite(sys) || sys < 0.0 ||
            (has_total && fabs(sys - total) > 1e-10 * fmax(1.0, fabs(total)))) {
            return AIM_ERR_PARSE;
        }
        if (!has_total) total = sys;
    }
    int has_flag = aim_h5_h5_link_exists(gug, "nelec_source_reported");
    int32_t flag = 0;
    if (has_flag && (!aim_h5_h5_get_i32_scalar(gug, "nelec_source_reported", &flag) ||
                     (flag != 0 && flag != 1))) return AIM_ERR_PARSE;
    if (aim_h5_h5_link_exists(mol, "system/n_alpha_electrons") &&
        aim_h5_h5_link_exists(mol, "system/n_beta_electrons")) {
        int32_t a, b;
        if (!aim_h5_h5_get_i32_scalar(mol, "system/n_alpha_electrons", &a) || a < 0 ||
            !aim_h5_h5_get_i32_scalar(mol, "system/n_beta_electrons", &b) || b < 0 ||
            (isfinite(total) && fabs(total - (double)a - (double)b) > 1e-10) ||
            (has_flag && !flag)) {
            return AIM_ERR_PARSE;
        }
        total = (double)a + (double)b;
        flag = 1;
    }
    if (!isfinite(total)) return flag ? AIM_ERR_PARSE : AIM_ERR_UNSUPPORTED;
    *ne_out = total;
    *reported_out = flag;
    return AIM_OK;
}

static int32_t aim_ugrid_load_field(const char *aimh5_path, aim_ugrid_field *ug)
{
    memset(ug, 0, sizeof(*ug));
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    char *fpath = NULL, *mid = NULL;
    int32_t s_rc = aim_h5_split_path_target(aimh5_path, &fpath, &mid);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (s_rc == AIM_OK && fpath && fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    free(fpath);
    int close_mol = 0; int32_t rrc = AIM_OK;
    hid_t mol = (fid >= 0) ? aim_h5_open_mol_root_ro_nolock(fid, mid, &close_mol, &rrc) : -1;
    free(mid);

    int ok = 0;
    if (mol >= 0) {
        hid_t geometry = aim_h5_h5_group_open_opt(mol, "geometry");
        if (geometry >= 0) {
            size_t nz = 0, nxyz = 0;
            ug->nuclear_charges = aim_h5_h5_read_f64_all(geometry, "nuclear_charges", NULL, NULL, &nz);
            if (!ug->nuclear_charges) {
                ug->nuclear_charges = aim_h5_h5_read_f64_all(geometry, "atomic_numbers", NULL, NULL, &nz);
            }
            ug->centers = aim_h5_h5_read_f64_all(geometry, "coordinates_bohr", NULL, NULL, &nxyz);
            if (nz <= SIZE_MAX / 3u && nz * 3u == nxyz && ug->nuclear_charges && ug->centers)
                ug->n_atoms = nz;
            H5Gclose(geometry);
        }
        aim_h5_solid_load_charge_references_raw(
            mol, ug->n_atoms, ug->nuclear_charges,
            &ug->basin_charge_references, &ug->charge_reference_available,
            &ug->pseudo_density, &ug->field_kind_reported,
            &ug->paw_core_restoration_reported, &ug->paw_core_restored,
            ug->charge_model);
        hid_t gf = aim_h5_h5_group_open_opt(mol, "fields");
        hid_t gug = (gf >= 0) ? aim_h5_h5_group_open_opt(gf, "uniform_grid") : -1;
        if (gug >= 0) {
            size_t nm = 0, no = 0, na = 0, nr = 0;
            int32_t *ms = aim_h5_h5_read_i32_all(gug, "mesh", NULL, NULL, &nm);
            double *orig = aim_h5_h5_read_f64_all(gug, "origin_bohr", NULL, NULL, &no);
            double *ax = aim_h5_h5_read_f64_all(gug, "axes_bohr", NULL, NULL, &na);
            double ax_buf[9] = {0};
            if (!ax && aim_h5_h5_link_exists(gug, "spacing_bohr")) {
                size_t ns = 0;
                double *sp = aim_h5_h5_read_f64_all(gug, "spacing_bohr", NULL, NULL, &ns);
                if (sp && ns == 1 && sp[0] > 0.0) {
                    ax_buf[0] = sp[0]; ax_buf[4] = sp[0]; ax_buf[8] = sp[0];
                    ax = (double *)malloc(sizeof(ax_buf));
                    if (ax) { memcpy(ax, ax_buf, sizeof(ax_buf)); na = 9; }
                } else if (sp && ns == 3) {
                    ax_buf[0] = sp[0]; ax_buf[4] = sp[1]; ax_buf[8] = sp[2];
                    ax = (double *)malloc(sizeof(ax_buf));
                    if (ax) { memcpy(ax, ax_buf, sizeof(ax_buf)); na = 9; }
                }
                free(sp);
            }
            int rank = 0; hsize_t shape[8] = {0};
            double *rg = aim_h5_h5_read_f64_all(gug, "rho_grid", &rank, shape, &nr);
            double ne = NAN;
            int32_t count_reported = 0;
            int32_t cnt_rc = aim_ugrid_read_electron_count(mol, gug, &ne, &count_reported);
            if (ms && nm == 3 && orig && no == 3 && aim_all_finite(orig, 3) &&
                ax && na == 9 && aim_all_finite(ax, 9) && rg &&
                ms[0] >= 4 && ms[1] >= 4 && ms[2] >= 4 &&
                rank == 3 && shape[0] == (hsize_t)ms[0] && shape[1] == (hsize_t)ms[1] &&
                shape[2] == (hsize_t)ms[2] && nr > 0 && nr == aim_h5_solid_grid_count(ms) &&
                aim_all_finite(rg, nr) && cnt_rc != AIM_ERR_PARSE) {
                double det = 0.0;
                if (aim_h5_solid_inv3(ax, ug->inv_axes, &det)) {
                    memcpy(ug->mesh, ms, sizeof(ug->mesh));
                    memcpy(ug->origin, orig, sizeof(ug->origin));
                    memcpy(ug->axes, ax, sizeof(ug->axes));
                    ug->cell_vol = fabs(det);
                    ug->rho = rg;
                    rg = NULL;
                    aim_ugrid_grid_metrics(
                        ug->mesh, ug->cell_vol, ug->rho,
                        &ug->box_reference_integral, &ug->boundary_max_rho, &ug->max_rho);
                    if (!isfinite(ne)) ne = ug->box_reference_integral;
                    ug->nelec = ne;
                    ug->nelec_source_reported = count_reported;
                    ok = isfinite(ne) && isfinite(ug->box_reference_integral) &&
                         ug->box_reference_integral >= 0.0;
                }
            }
            free(ms); free(orig); free(ax); free(rg);
            H5Gclose(gug);
        }
        if (gf >= 0) H5Gclose(gf);
    }
    if (mol >= 0 && close_mol) H5Gclose(mol);
    if (fid >= 0) H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    if (!ok) aim_ugrid_field_free(ug);
    return ok ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_uniform_grid(
    const char *aimh5_path,
    const int32_t mesh3[3],
    const double origin_bohr3[3],
    const double axes_bohr9[9],
    const double *rho_grid,
    double nelec_opt,
    int32_t nelec_source_reported)
{
    if (!aimh5_path || !*aimh5_path || !mesh3 || !origin_bohr3 || !axes_bohr9 || !rho_grid ||
        mesh3[0] < 4 || mesh3[1] < 4 || mesh3[2] < 4 ||
        !aim_all_finite(origin_bohr3, 3) || !aim_all_finite(axes_bohr9, 9) ||
        (nelec_source_reported != 0 && nelec_source_reported != 1) ||
        (nelec_source_reported == 1 && !isfinite(nelec_opt)) ||
        (isfinite(nelec_opt) && nelec_opt < 0.0)) {
        return AIM_ERR_ARG;
    }
    size_t ntot = aim_h5_solid_grid_count(mesh3);
    if (!ntot) return AIM_ERR_RANGE;
    double inv_axes[9], det = 0.0;
    if (!aim_h5_solid_inv3(axes_bohr9, inv_axes, &det)) return AIM_ERR_ARG;
    if (!aim_all_finite(rho_grid, ntot)) return AIM_ERR_PARSE;

    double ref_integral = 0.0, bmax = 0.0, gmax = 0.0;
    aim_ugrid_grid_metrics(mesh3, fabs(det), rho_grid, &ref_integral, &bmax, &gmax);
    if (!isfinite(ref_integral) || ref_integral < 0.0) return AIM_ERR_PARSE;
    const double ne_val = isfinite(nelec_opt) ? nelec_opt : ref_integral;

    int create_standalone = 0;
    if (strchr(aimh5_path, '#') != NULL) {
        if (!aim_is_h5_file(aimh5_path)) return AIM_ERR_IO;
    } else {
        FILE *probe = fopen(aimh5_path, "rb");
        if (probe) {
            fclose(probe);
            if (!aim_is_h5_file(aimh5_path)) return AIM_ERR_IO;
        } else {
            create_standalone = 1;
        }
    }

    if (create_standalone) {
        int32_t lv_lo = AIM_H5_LIBVER_V110, lv_hi = AIM_H5_LIBVER_V110;
        (void)aim_h5_get_libver(&lv_lo, &lv_hi);
        aim_h5_io_lock();
        H5E_auto2_t old_f = NULL; void *old_c = NULL;
        aim_h5_silence_h5_errors_begin(&old_f, &old_c);
        hid_t fcpl = aim_h5_make_fcpl();
        hid_t fapl = aim_h5_make_fapl(1);
        hid_t fid_new = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(aimh5_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
        if (fcpl >= 0) H5Pclose(fcpl);
        if (fapl >= 0) H5Pclose(fapl);
        int ok = (fid_new >= 0);
        if (ok) {
            ok = aim_h5_h5_put_str_attr(fid_new, "format", "aim_h5") &&
                 aim_h5_h5_put_str_attr(fid_new, "format_name", "AIM HDF5") &&
                 aim_h5_h5_put_str_attr(fid_new, "format_version", "1.0.0") &&
                 aim_h5_h5_put_str_attr(fid_new, "container_kind", "single_molecule") &&
                 aim_h5_h5_put_str_attr(fid_new, "units", "hartree_atomic_units") &&
                 aim_h5_h5_put_i32_attr(fid_new, "index_base", 0) &&
                 aim_h5_h5_put_str_attr(fid_new, "producer", "libaim") &&
                 aim_h5_h5_put_str_attr(fid_new, "hdf5_libver", aim_h5_libver_tag(lv_lo)) &&
                 aim_h5_h5_put_str_attr(fid_new, "hdf5_libver_high", aim_h5_libver_tag(lv_hi));
            hid_t g_geom = ok ? aim_h5_h5_group_create(fid_new, "geometry") : -1;
            hid_t g_sys  = ok ? aim_h5_h5_group_create(fid_new, "system") : -1;
            hid_t g_fld  = ok ? aim_h5_h5_group_create(fid_new, "fields") : -1;
            hid_t g_aim  = ok ? aim_h5_h5_group_create(fid_new, "aim") : -1;
            hid_t g_meta = ok ? aim_h5_h5_group_create(fid_new, "metadata") : -1;
            if (g_geom < 0 || g_sys < 0 || g_fld < 0 || g_aim < 0 || g_meta < 0) ok = 0;
            if (ok) {
                ok = aim_h5_h5_put_i32_scalar(g_geom, "n_atoms", 0) &&
                     aim_h5_h5_put_f64_scalar(g_sys, "n_electrons", ne_val) &&
                     aim_h5_h5_put_str_scalar(g_aim, "status", "pending") &&
                     aim_h5_h5_put_i32_scalar(g_aim, "has_topology", 0) &&
                     aim_h5_h5_put_i32_scalar(g_aim, "has_basins", 0) &&
                     aim_h5_h5_put_i32_scalar(g_aim, "has_bie", 0) &&
                     aim_h5_h5_put_str_scalar(g_meta, "producer", "libaim") &&
                     aim_h5_h5_put_str_scalar(g_meta, "format_version", "1.0.0");
            }
            if (g_geom >= 0) H5Gclose(g_geom);
            if (g_sys >= 0) H5Gclose(g_sys);
            if (g_fld >= 0) H5Gclose(g_fld);
            if (g_aim >= 0) H5Gclose(g_aim);
            if (g_meta >= 0) H5Gclose(g_meta);
            if (H5Fclose(fid_new) < 0) ok = 0;
        }
        aim_h5_silence_h5_errors_end(old_f, old_c);
        aim_h5_io_unlock();
        if (!ok) {
            (void)remove(aimh5_path);
            return AIM_ERR_IO;
        }
    }

    int32_t rc = AIM_OK;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_fields = -1;
    int close_mol = 0;
    g_fields = aim_h5_open_mol_subgroup_rw_locked(aimh5_path, "fields", &fid, &mol, &close_mol, &rc);
    int ok = (g_fields >= 0);
    if (ok) {
        aim_h5_h5_delete_if_exists(g_fields, "uniform_grid");
        hid_t g_ug = aim_h5_h5_group_create(g_fields, "uniform_grid");
        if (g_ug < 0) {
            ok = 0;
        } else {
            const hsize_t d3[1] = {3u};
            const hsize_t d33[2] = {3u, 3u};
            const hsize_t d_grid[3] = {(hsize_t)mesh3[0], (hsize_t)mesh3[1], (hsize_t)mesh3[2]};
            ok = aim_h5_h5_put_i32_arr(g_ug, "mesh", 1, d3, mesh3) &&
                 aim_h5_h5_put_f64_arr(g_ug, "origin_bohr", 1, d3, origin_bohr3) &&
                 aim_h5_h5_put_f64_arr(g_ug, "axes_bohr", 2, d33, axes_bohr9) &&
                 aim_h5_h5_put_f64_arr(g_ug, "rho_grid", 3, d_grid, rho_grid) &&
                 aim_h5_h5_put_f64_scalar(g_ug, "nelec", ne_val) &&
                 aim_h5_h5_put_i32_scalar(g_ug, "nelec_source_reported", nelec_source_reported) &&
                 aim_h5_h5_put_f64_scalar(g_ug, "box_reference_integral_electrons", ref_integral) &&
                 aim_h5_h5_put_f64_scalar(g_ug, "boundary_max_density", bmax);
            H5Gclose(g_ug);
        }
    }
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    aim_h5_close_mol_handles(fid, mol, close_mol, g_fields);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (rc == AIM_OK) rc = aim_h5_solid_invalidate_results(aimh5_path);
    return rc;
}

int32_t aim_h5_uniform_grid_info(
    const char *aimh5_path,
    int32_t mesh_out3[3],
    double origin_bohr_out3[3],
    double axes_bohr_out9[9])
{
    if (!aimh5_path || !*aimh5_path) return AIM_ERR_ARG;
    aim_ugrid_field ug;
    int32_t rc = aim_ugrid_load_field(aimh5_path, &ug);
    if (rc == AIM_OK) {
        if (mesh_out3) memcpy(mesh_out3, ug.mesh, 3u * sizeof(int32_t));
        if (origin_bohr_out3) memcpy(origin_bohr_out3, ug.origin, 3u * sizeof(double));
        if (axes_bohr_out9) memcpy(axes_bohr_out9, ug.axes, 9u * sizeof(double));
        aim_ugrid_field_free(&ug);
    }
    return rc;
}

int32_t aim_h5_eval_uniform_grid_density(
    const char *aimh5_path,
    aim_int n_pts,
    const double *xyz_bohr,
    int32_t deriv_order,
    double *rho_out,
    double *grad_out,
    double *hess_out)
{
    if (!aimh5_path || !*aimh5_path || n_pts < 0 || deriv_order < 0 || deriv_order > 2 ||
        (n_pts > 0 && (!xyz_bohr || !rho_out)) ||
        (n_pts > 0 && deriv_order >= 1 && !grad_out) ||
        (n_pts > 0 && deriv_order >= 2 && !hess_out)) {
        return AIM_ERR_ARG;
    }
    if (n_pts == 0) return AIM_OK;
    if ((uint64_t)n_pts > (uint64_t)(SIZE_MAX / (deriv_order == 2 ? 9u : 3u) / sizeof(double))) {
        return AIM_ERR_RANGE;
    }
    aim_ugrid_field ug;
    int32_t rc = aim_ugrid_load_field(aimh5_path, &ug);
    if (rc != AIM_OK) return rc;
    for (aim_int i = 0; i < n_pts; ++i) {
        rc = aim_ugrid_eval_point(
            &ug, xyz_bohr + 3u * (size_t)i, deriv_order,
            &rho_out[i],
            grad_out ? (grad_out + 3u * (size_t)i) : NULL,
            hess_out ? (hess_out + 9u * (size_t)i) : NULL);
        if (rc != AIM_OK) break;
    }
    aim_ugrid_field_free(&ug);
    return rc;
}

static int aim_ugrid_inside_interior(const aim_ugrid_field *ug, const double xyz[3], double margin_grid)
{
    double u[3];
    aim_ugrid_to_grid_coords(ug, xyz, u);
    for (int d = 0; d < 3; ++d) {
        if (!isfinite(u[d]) || u[d] < margin_grid || u[d] > (double)(ug->mesh[d] - 1) - margin_grid)
            return 0;
    }
    return 1;
}

static int aim_ugrid_newton_cp(
    const aim_ugrid_field *ug, const double seed[3], double rho_floor, aim_cp *cp_out)
{
    double x[3] = {seed[0], seed[1], seed[2]};
    if (!aim_ugrid_inside_interior(ug, x, 0.25)) return 0;
    for (int it = 0; it < 100; ++it) {
        double rho = 0.0, g[3], h[9], evals[3], evecs[9];
        if (aim_ugrid_eval_point(ug, x, 2, &rho, g, h) != AIM_OK) return 0;
        if (it == 0 && !(rho >= rho_floor)) return 0;
        if (aim_dsyev(3, h, evals, evecs) != AIM_OK) return 0;
        double s_max = fmax(fabs(evals[0]), fmax(fabs(evals[1]), fabs(evals[2])));
        double gn = hypot(hypot(g[0], g[1]), g[2]);
        if (!(s_max > 0.0)) {
            if (!(rho >= rho_floor) || gn != 0.0) return 0;
            memset(cp_out, 0, sizeof(*cp_out));
            memcpy(cp_out->xyz, x, sizeof(x));
            cp_out->rho = rho;
            cp_out->grad_norm = gn;
            cp_out->krawczyk_radius = -1.0;
            cp_out->rank = 0;
            cp_out->signature = 0;
            cp_out->type = AIM_CP_DEGENERATE;
            return 2;
        }
        if (gn <= 1e-10 * s_max) {
            if (!(rho >= rho_floor)) return 0;
            if (!aim_ugrid_inside_interior(ug, x, 0.25)) return 0;
            int npos = 0, nneg = 0;
            for (int k = 0; k < 3; ++k) {
                if (evals[k] > 1e-10 * s_max) ++npos;
                else if (evals[k] < -1e-10 * s_max) ++nneg;
            }
            memset(cp_out, 0, sizeof(*cp_out));
            memcpy(cp_out->xyz, x, sizeof(x));
            cp_out->rho = rho;
            cp_out->grad_norm = gn;
            memcpy(cp_out->hess_eig, evals, sizeof(evals));
            cp_out->laplacian = evals[0] + evals[1] + evals[2];
            cp_out->krawczyk_radius = -1.0;
            cp_out->rank = npos + nneg;
            cp_out->signature = npos - nneg;
            if (cp_out->rank != 3) {
                cp_out->type = AIM_CP_DEGENERATE;
                return 2;
            }
            if (cp_out->signature == -3) cp_out->type = AIM_CP_ATTRACTOR;
            else if (cp_out->signature == -1) cp_out->type = AIM_CP_BOND;
            else if (cp_out->signature == 1) cp_out->type = AIM_CP_RING;
            else cp_out->type = AIM_CP_CAGE;
            return 1;
        }
        double dx[3] = {0.0, 0.0, 0.0};
        for (int k = 0; k < 3; ++k) {
            if (fabs(evals[k]) < 1e-12 * s_max) continue;
            double vdotg = evecs[0 * 3 + k] * g[0] + evecs[1 * 3 + k] * g[1] + evecs[2 * 3 + k] * g[2];
            double step_k = -vdotg / evals[k];
            dx[0] += step_k * evecs[0 * 3 + k];
            dx[1] += step_k * evecs[1 * 3 + k];
            dx[2] += step_k * evecs[2 * 3 + k];
        }
        double sn = hypot(hypot(dx[0], dx[1]), dx[2]);
        if (sn > 0.25) {
            double sc = 0.25 / sn;
            dx[0] *= sc; dx[1] *= sc; dx[2] *= sc;
        }
        x[0] += dx[0]; x[1] += dx[1]; x[2] += dx[2];
        if (!aim_ugrid_inside_interior(ug, x, 0.25)) return 0;
    }
    return 0;
}

static double aim_ugrid_dist(const double a[3], const double b[3])
{
    double dx = a[0] - b[0], dy = a[1] - b[1], dz = a[2] - b[2];
    return hypot(hypot(dx, dy), dz);
}

static int32_t aim_ugrid_try_cp_seed(
    const aim_ugrid_field *ug, const aim_density_source *source, const double seed[3],
    double rho_floor, aim_cp *cps, int32_t *n_cps_io, int32_t max_cps,
    aim_cp *degenerate, int32_t *n_deg_io, int32_t max_deg,
    aim_cp_search_report *rep)
{
    aim_cp cand;
    ++rep->n_seeds;
    int found = aim_ugrid_newton_cp(ug, seed, rho_floor, &cand);
    if (found == 0) {
        ++rep->n_unconverged;
        return AIM_OK;
    }
    if (cand.type == AIM_CP_DEGENERATE) {
        for (int32_t k = 0; k < *n_deg_io; ++k) {
            if (aim_ugrid_dist(degenerate[k].xyz, cand.xyz) < 1e-3) return AIM_OK;
        }
        if (*n_deg_io >= max_deg) rep->status_flags |= AIM_CPS_TRUNCATED;
        else degenerate[(*n_deg_io)++] = cand;
        return AIM_OK;
    }
    for (int32_t k = 0; k < *n_cps_io; ++k) {
        if (cps[k].type == cand.type && aim_ugrid_dist(cps[k].xyz, cand.xyz) < 1e-3) {
            return AIM_OK;
        }
    }
    if (*n_cps_io >= max_cps) {
        rep->status_flags |= AIM_CPS_TRUNCATED;
        return AIM_OK;
    }
    aim_cp refined;
    int32_t refine_rc = aim_cps_refine_certify_source(source, cand.xyz, 1e-4, &refined);
    if (refine_rc != AIM_OK && refine_rc != AIM_ERR_CONVERGE) return refine_rc;
    if (refine_rc == AIM_OK || refined.rank < 3 || refined.type == AIM_CP_DEGENERATE) {
        if (!aim_ugrid_inside_interior(ug, refined.xyz, 0.25) || !(refined.rho >= rho_floor)) {
            return AIM_OK;
        }
        cand = refined;
    } else {
        cand.local_test_passed = 0;
        cand.krawczyk_radius = -1.0;
    }
    if (cand.type == AIM_CP_DEGENERATE || cand.rank < 3) {
        for (int32_t k = 0; k < *n_deg_io; ++k) {
            if (aim_ugrid_dist(degenerate[k].xyz, cand.xyz) < 1e-3) return AIM_OK;
        }
        if (*n_deg_io >= max_deg) rep->status_flags |= AIM_CPS_TRUNCATED;
        else degenerate[(*n_deg_io)++] = cand;
        return AIM_OK;
    }
    for (int32_t k = 0; k < *n_cps_io; ++k) {
        if (cps[k].type == cand.type && cps[k].rank == cand.rank &&
            cps[k].signature == cand.signature &&
            aim_ugrid_dist(cps[k].xyz, cand.xyz) < 1e-3) {
            return AIM_OK;
        }
    }
    cps[(*n_cps_io)++] = cand;
    return AIM_OK;
}

enum {
    AIM_UGRID_OWNER_OK = 0,
    AIM_UGRID_OWNER_SEPARATRIX = 1,
    AIM_UGRID_OWNER_STEP_LIMIT = 2,
    AIM_UGRID_OWNER_FIELD_FAILURE = 3
};

static int32_t aim_ugrid_nearest_att(const aim_cp *atts, int32_t n_att, const double xyz[3])
{
    int32_t best = 0;
    double bdist = HUGE_VAL;
    for (int32_t b = 0; b < n_att; ++b) {
        double d = aim_ugrid_dist(xyz, atts[b].xyz);
        if (d < bdist) { bdist = d; best = b; }
    }
    return best;
}

typedef struct aim_ugrid_ode_ctx {
    const aim_ugrid_field *ug;
    int32_t                field_error;
} aim_ugrid_ode_ctx;

static int32_t aim_ugrid_ode_jet(
    void *user, const double xyz[3], int32_t order,
    double *val_out, double grad_out[3], double hess_out[9])
{
    aim_ugrid_ode_ctx *ctx = (aim_ugrid_ode_ctx *)user;
    if (aim_ugrid_eval_point(ctx->ug, xyz, order, val_out, grad_out, hess_out) != AIM_OK ||
        !isfinite(*val_out)) {
        ctx->field_error = 1;
        return AIM_ERR_RANGE;
    }
    return AIM_OK;
}

static int32_t aim_ugrid_ode_guard(void *user, const double x_start[3], const double x_stage[3])
{
    const aim_ugrid_ode_ctx *ctx = (const aim_ugrid_ode_ctx *)user;
    (void)x_start;
    return aim_ugrid_inside_interior(ctx->ug, x_stage, 0.0) ? 1 : 0;
}

static int32_t aim_ugrid_basin_owner(
    const aim_ugrid_field *ug, const aim_cp *atts, int32_t n_att,
    const double *r_cap_opt, const double xyz[3], double rho_start, int32_t *status_out)
{
    if (status_out) *status_out = AIM_UGRID_OWNER_OK;
    for (int32_t b = 0; b < n_att; ++b) {
        if (r_cap_opt && aim_ugrid_dist(xyz, atts[b].xyz) <= r_cap_opt[b]) return b;
    }
    double cur[3] = {xyz[0], xyz[1], xyz[2]};
    const double monotone_slack = 128.0 * DBL_EPSILON * fmax(1.0, ug->max_rho);
    aim_ugrid_ode_ctx octx = {ug, 0};
    const aim_ode3_problem prob = {aim_ugrid_ode_jet, aim_ugrid_ode_guard, &octx, +1, 0.0};
    double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, u[3] = {0.0, 0.0, 0.0}, gn = 0.0;
    double h = 0.08;
    int32_t rej = 0, rleft = 0, started = 0;

    for (int it = 0; it < 4096; ++it) {
        double dmin = HUGE_VAL, dsecond = HUGE_VAL;
        int32_t nearest = -1;
        for (int32_t b = 0; b < n_att; ++b) {
            double d = aim_ugrid_dist(cur, atts[b].xyz);
            if (d < dmin) { dsecond = dmin; dmin = d; nearest = b; }
            else if (d < dsecond) dsecond = d;
        }
        if (nearest < 0 || !isfinite(dmin) || (n_att > 1 && !isfinite(dsecond))) {
            if (status_out) *status_out = AIM_UGRID_OWNER_FIELD_FAILURE;
            return -1;
        }
        double capture = fmin(0.04, fmax(0.008, 0.12 * dsecond));
        if (r_cap_opt && r_cap_opt[nearest] > capture) capture = r_cap_opt[nearest];
        if (dmin <= capture) return nearest;

        if (!started) {
            const int32_t rc0 = aim_ode3_eval_unit(&prob, cur, u, &rho, g, &gn, NULL);
            if (octx.field_error || (rc0 != AIM_OK && rc0 != AIM_ERR_CONVERGE)) {
                if (status_out) *status_out = AIM_UGRID_OWNER_FIELD_FAILURE;
                return -1;
            }
            if (rc0 != AIM_OK) {
                if (rho_start < 1e-10) return aim_ugrid_nearest_att(atts, n_att, xyz);
                if (status_out) *status_out = AIM_UGRID_OWNER_SEPARATRIX;
                return -1;
            }
            started = 1;
        }
        double prev[3] = {cur[0], cur[1], cur[2]};
        const aim_ode3_ctrl ctrl = {
            1e-4, 0.0, 0.0, 1e-6, fmax(1e-6, fmin(0.15, 0.35 * dmin)),
            monotone_slack, 0.0, 3.0, 3, 2, 0, 1, 0
        };
        const int32_t rc = aim_ode3_advance(
            &prob, &ctrl, cur, cur, &rho, g, &gn, u, &h, &rej, &rleft, NULL, NULL, NULL, NULL);
        if (octx.field_error || (rc != AIM_OK && rc != AIM_ERR_CONVERGE)) {
            if (status_out) *status_out = AIM_UGRID_OWNER_FIELD_FAILURE;
            return -1;
        }
        if (rc != AIM_OK) {
            if (rho_start < 1e-10) return aim_ugrid_nearest_att(atts, n_att, xyz);
            if (status_out) *status_out = AIM_UGRID_OWNER_SEPARATRIX;
            return -1;
        }
        double move = aim_ugrid_dist(prev, cur);
        if (!(move > 64.0 * DBL_EPSILON * fmax(1.0, hypot(hypot(prev[0], prev[1]), prev[2])))) {
            if (rho_start < 1e-10) return aim_ugrid_nearest_att(atts, n_att, xyz);
            if (status_out) *status_out = AIM_UGRID_OWNER_SEPARATRIX;
            return -1;
        }
    }
    if (status_out) *status_out = AIM_UGRID_OWNER_STEP_LIMIT;
    return -1;
}

typedef struct aim_ugrid_sample {
    double  rho;
    double  w;
    int32_t owner;
    int32_t status;
} aim_ugrid_sample;

typedef struct aim_ugrid_quad_job {
    const aim_ugrid_field *ug;
    const aim_cp *atts;
    const double *r_cap;
    int32_t n_att;
    int32_t mesh[3];
    aim_ugrid_sample *samples;
    /* with a group (aim_grid_sym.c): rep[q] is the representative of the orbit of sample q, opx[q] the operation that takes it
     * to q; only representatives are classified, the others take the basin of their representative's image */
    const aim_gsym *sym;
    const int64_t *rep;
    const uint8_t *opx;
} aim_ugrid_quad_job;

/* The position and the weight of sample q: cell (i0, i1, i2) of the mesh and one of the 2 x 2 x 2 Gauss nodes in it. */
static void aim_ugrid_sample_point(const aim_ugrid_quad_job *jb, size_t q, double xyz[3], double *w_out)
{
    const aim_ugrid_field *ug = jb->ug;
    const size_t n1n2 = (size_t)jb->mesh[1] * (size_t)jb->mesh[2];
    const double sx = (double)(ug->mesh[0] - 1) / (double)jb->mesh[0];
    const double sy = (double)(ug->mesh[1] - 1) / (double)jb->mesh[1];
    const double sz = (double)(ug->mesh[2] - 1) / (double)jb->mesh[2];
    const size_t cell = q >> 3;
    const int32_t g = (int32_t)(q & 7u);
    const int32_t i0 = (int32_t)(cell / n1n2);
    const size_t rem = cell - (size_t)i0 * n1n2;
    const int32_t i1 = (int32_t)(rem / (size_t)jb->mesh[2]);
    const int32_t i2 = (int32_t)(rem - (size_t)i1 * (size_t)jb->mesh[2]);
    double gx = 0.0, gy = 0.0, gz = 0.0, wx = 0.0, wy = 0.0, wz = 0.0;
    aim_quad_unit_gauss_node(2, (g >> 2) & 1, &gx, &wx);
    aim_quad_unit_gauss_node(2, (g >> 1) & 1, &gy, &wy);
    aim_quad_unit_gauss_node(2, g & 1, &gz, &wz);
    const double u[3] = {
        ((double)i0 + gx) * sx,
        ((double)i1 + gy) * sy,
        ((double)i2 + gz) * sz
    };
    aim_ugrid_from_grid_coords(ug, u, xyz);
    *w_out = wx * wy * wz;
}

static void aim_ugrid_sample_classify(const aim_ugrid_quad_job *jb, size_t q)
{
    const aim_ugrid_field *ug = jb->ug;
    double xyz[3], w = 0.0;
    aim_ugrid_sample_point(jb, q, xyz, &w);
    aim_ugrid_sample *sp = &jb->samples[q];
    sp->rho = NAN;
    sp->w = w;
    double grad[3] = {0.0, 0.0, 0.0};
    if (aim_ugrid_eval_point(ug, xyz, 1, &sp->rho, grad, NULL) != AIM_OK || !isfinite(sp->rho)) {
        sp->rho = NAN;
        sp->owner = -1;
        sp->status = AIM_UGRID_OWNER_FIELD_FAILURE;
        return;
    }
    double gnorm = hypot(hypot(grad[0], grad[1]), grad[2]);
    if (fabs(sp->rho) < 1e-12 && gnorm < 1e-12) {
        sp->owner = aim_ugrid_nearest_att(jb->atts, jb->n_att, xyz);
        sp->status = AIM_UGRID_OWNER_OK;
    } else {
        sp->owner = aim_ugrid_basin_owner(ug, jb->atts, jb->n_att, jb->r_cap, xyz, sp->rho, &sp->status);
    }
}

static void aim_ugrid_quad_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_ugrid_quad_job *jb = (aim_ugrid_quad_job *)arg;
    for (aim_int p = begin; p < end; ++p) {
        if (jb->rep && jb->rep[p] != (int64_t)p) continue; /* the image of a sample that is classified: filled in later */
        aim_ugrid_sample_classify(jb, (size_t)p);
    }
}

/* The other samples of an orbit: the density is read at the sample, and the basin is the image of the basin of the
 * representative under the operation that takes the representative to it. */
static void aim_ugrid_image_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_ugrid_quad_job *jb = (aim_ugrid_quad_job *)arg;
    for (aim_int p = begin; p < end; ++p) {
        const size_t q = (size_t)p;
        if (jb->rep[q] == (int64_t)q) continue;
        double xyz[3], w = 0.0;
        aim_ugrid_sample_point(jb, q, xyz, &w);
        aim_ugrid_sample *sp = &jb->samples[q];
        const aim_ugrid_sample *src = &jb->samples[(size_t)jb->rep[q]];
        sp->w = w;
        sp->rho = NAN;
        if (aim_ugrid_eval_point(jb->ug, xyz, 0, &sp->rho, NULL, NULL) != AIM_OK || !isfinite(sp->rho)) {
            sp->rho = NAN;
            sp->owner = -1;
            sp->status = AIM_UGRID_OWNER_FIELD_FAILURE;
            continue;
        }
        sp->status = src->status;
        sp->owner = (src->owner >= 0) ? aim_gsym_site_image(jb->sym, jb->opx[q], src->owner) : src->owner;
        if (src->owner >= 0 && sp->owner < 0) sp->status = AIM_UGRID_OWNER_FIELD_FAILURE;
    }
}

typedef struct aim_ugrid_report {
    int32_t native_count_reported;
    int32_t topology_ok;
    int32_t nuclear_map_ok;
    int32_t charge_reference_available;
    int32_t pseudo_density;
    int32_t field_kind_reported;
    int32_t paw_core_restoration_reported;
    int32_t paw_core_restored;
    int32_t converged;
    int32_t vacuum_box_contained_ok;
    char    charge_model[64];
    int32_t quadrature_mesh[3];
    int32_t quadrature_levels;
    int64_t n_samples;
    int64_t n_unresolved;
    int64_t n_unresolved_nuclei;
    int64_t n_separatrix;
    int64_t n_step_limit;
    int64_t n_field_failure;
    double  native_count;
    double  box_integral;
    double  boundary_max_rho;
    double  quadrature_integral;
    double  population_sum;
    double  closure_residual;
    double  grid_residual;
    double  refinement_error;
    double  tolerance;
    aim_gsym_report sym;
} aim_ugrid_report;

static int32_t aim_ugrid_write_report(const char *h5_path, const aim_ugrid_report *report)
{
    int32_t rc = AIM_OK;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1, g_basins = -1, g_ug = -1;
    int close_mol = 0;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) g_basins = aim_h5_h5_group_open_opt(g_aim, "basins");
    if (g_basins >= 0) g_ug = aim_h5_h5_ensure_group(g_basins, "uniform_grid");
    int ok = (g_ug >= 0);
    if (ok) {
        const hsize_t d3[1] = {3};
        ok = aim_h5_h5_replace_str_scalar(g_ug, "integration_method",
                                          "isolated_uniform_grid_bspline_flow") &&
             aim_h5_h5_replace_str_scalar(g_ug, "energy_status",
                                          "unsupported_density_grid_pair_density_unavailable") &&
             aim_h5_h5_replace_i32_scalar(g_ug, "research_grade",
                                          (report->converged && report->topology_ok &&
                                           report->vacuum_box_contained_ok) ? 1 : 0) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "independent_native_count_available",
                                          report->native_count_reported) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "topology_count_consistency_ok", report->topology_ok) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "nuclear_center_mapping_ok", report->nuclear_map_ok) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "charge_reference_available",
                                          report->charge_reference_available) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "pseudo_density", report->pseudo_density) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "field_kind_reported", report->field_kind_reported) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "paw_core_restoration_reported",
                                          report->paw_core_restoration_reported) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "paw_core_restored", report->paw_core_restored) &&
             aim_h5_h5_replace_str_scalar(g_ug, "charge_model", report->charge_model) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "quadrature_converged", report->converged) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "vacuum_box_contained_ok",
                                          report->vacuum_box_contained_ok) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "population_rescaling_applied", 0) &&
             aim_h5_h5_replace_i32_arr(g_ug, "quadrature_mesh", 1, d3, report->quadrature_mesh) &&
             aim_h5_h5_replace_i32_scalar(g_ug, "quadrature_levels", report->quadrature_levels) &&
             aim_h5_h5_replace_i64_scalar(g_ug, "n_samples", report->n_samples) &&
             aim_h5_h5_replace_i64_scalar(g_ug, "n_unresolved", report->n_unresolved) &&
             aim_h5_h5_replace_i64_scalar(g_ug, "n_unresolved_nuclei", report->n_unresolved_nuclei) &&
             aim_h5_h5_replace_i64_scalar(g_ug, "n_unresolved_separatrix", report->n_separatrix) &&
             aim_h5_h5_replace_i64_scalar(g_ug, "n_unresolved_step_limit", report->n_step_limit) &&
             aim_h5_h5_replace_i64_scalar(g_ug, "n_unresolved_field_failure", report->n_field_failure) &&
             aim_h5_h5_replace_f64_scalar(g_ug, "reference_electrons", report->native_count) &&
             aim_h5_h5_replace_f64_scalar(g_ug, "box_reference_integral_electrons", report->box_integral) &&
             aim_h5_h5_replace_f64_scalar(g_ug, "boundary_max_density", report->boundary_max_rho) &&
             aim_h5_h5_replace_f64_scalar(g_ug, "quadrature_integral_electrons", report->quadrature_integral) &&
             aim_h5_h5_replace_f64_scalar(g_ug, "raw_population_sum_electrons", report->population_sum) &&
             aim_h5_h5_replace_f64_scalar(g_ug, "raw_closure_residual_electrons", report->closure_residual) &&
             aim_h5_h5_replace_f64_scalar(g_ug, "grid_integral_residual_electrons", report->grid_residual) &&
             aim_h5_h5_replace_f64_scalar(g_ug, "population_refinement_error_electrons", report->refinement_error) &&
             aim_h5_h5_replace_f64_scalar(g_ug, "closure_tolerance_electrons", report->tolerance) &&
             aim_h5_solid_write_gsym_report(g_ug, &report->sym);
    }
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    if (g_ug >= 0) H5Gclose(g_ug);
    if (g_basins >= 0) H5Gclose(g_basins);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

static int32_t aim_ugrid_integrate_level(
    aim_ctx *ctx, const aim_ugrid_field *ug, const aim_cp *atts, const double *r_cap,
    int32_t n_att, const int32_t mesh[3], double *pop_out, double *vol_out,
    int64_t *pts_out, aim_ugrid_report *report, const aim_gsym *sym)
{
    size_t n_cells = 1;
    for (int d = 0; d < 3; ++d) {
        if (mesh[d] <= 0 || (size_t)mesh[d] > SIZE_MAX / n_cells) return AIM_ERR_RANGE;
        n_cells *= (size_t)mesh[d];
    }
    if (n_cells > SIZE_MAX / 8u || n_cells * 8u > SIZE_MAX / sizeof(aim_ugrid_sample) ||
        n_cells * 8u > (size_t)INT64_MAX) {
        return AIM_ERR_RANGE;
    }
    const size_t n_samples = n_cells * 8u;
    aim_ugrid_sample *samples = (aim_ugrid_sample *)malloc(n_samples * sizeof(*samples));
    double *n_comp = (double *)calloc((size_t)n_att, sizeof(double));
    double *v_comp = (double *)calloc((size_t)n_att, sizeof(double));
    if (!samples || !n_comp || !v_comp) {
        free(samples); free(n_comp); free(v_comp);
        return AIM_ERR_NOMEM;
    }
    aim_ugrid_quad_job jb = {ug, atts, r_cap, n_att, {mesh[0], mesh[1], mesh[2]}, samples, NULL, NULL, NULL};
    /* With a group, the samples that are images of others are not classified: one ascent per orbit */
    int64_t *rep = NULL;
    uint8_t *opx = NULL;
    int64_t n_reps = (int64_t)n_samples;
    if (sym) {
        rep = (int64_t *)malloc(n_samples * sizeof(int64_t));
        opx = (uint8_t *)malloc(n_samples);
        int32_t n_q = 1;
        if (!rep || !opx ||
            aim_gsym_sample_orbits(ctx, sym, mesh, rep, opx, &n_reps, &n_q) != AIM_OK || n_q <= 1) {
            free(rep); free(opx);
            rep = NULL; opx = NULL;
            n_reps = (int64_t)n_samples;
        } else {
            jb.sym = sym; jb.rep = rep; jb.opx = opx;
            report->sym.n_quad = n_q;
        }
    }
    aim_parallel_for(ctx, (aim_int)n_samples, aim_ugrid_quad_worker, &jb);
    if (jb.rep) aim_parallel_for(ctx, (aim_int)n_samples, aim_ugrid_image_worker, &jb);
    free(rep); free(opx);
    report->sym.samples_total += (int64_t)n_samples;
    report->sym.samples_classified += n_reps;

    memset(pop_out, 0, (size_t)n_att * sizeof(double));
    memset(vol_out, 0, (size_t)n_att * sizeof(double));
    memset(pts_out, 0, (size_t)n_att * sizeof(int64_t));
    double box_total_vol = ug->cell_vol *
        ((double)(ug->mesh[0] - 1) * (double)(ug->mesh[1] - 1) * (double)(ug->mesh[2] - 1));
    const double dV_cell = box_total_vol / (double)n_cells;
    double sum_tot = 0.0, tot_comp = 0.0, sum_pop = 0.0, pop_comp = 0.0;
    int64_t unres = 0, sep = 0, slim = 0, ffail = 0;
    for (size_t p = 0; p < n_samples; ++p) {
        const aim_ugrid_sample *sp = &samples[p];
        if (!isfinite(sp->rho)) {
            ++unres;
            ++ffail;
            continue;
        }
        const double w_pt = dV_cell * sp->w;
        aim_h5_solid_kahan_add(w_pt * sp->rho, &sum_tot, &tot_comp);
        if (sp->owner >= 0 && sp->owner < n_att && sp->status == AIM_UGRID_OWNER_OK) {
            aim_h5_solid_kahan_add(w_pt * sp->rho, &pop_out[sp->owner], &n_comp[sp->owner]);
            aim_h5_solid_kahan_add(w_pt, &vol_out[sp->owner], &v_comp[sp->owner]);
            ++pts_out[sp->owner];
        } else {
            ++unres;
            if (sp->status == AIM_UGRID_OWNER_SEPARATRIX) ++sep;
            else if (sp->status == AIM_UGRID_OWNER_STEP_LIMIT) ++slim;
            else ++ffail;
        }
    }
    for (int32_t b = 0; b < n_att; ++b) aim_h5_solid_kahan_add(pop_out[b], &sum_pop, &pop_comp);
    report->n_samples = (int64_t)n_samples;
    report->n_unresolved = unres;
    report->n_separatrix = sep;
    report->n_step_limit = slim;
    report->n_field_failure = ffail;
    report->quadrature_integral = sum_tot;
    report->population_sum = sum_pop;
    free(samples); free(n_comp); free(v_comp);
    return AIM_OK;
}

/* One seed of the critical-point search; with a group a seed that is the image of one already searched is skipped, and the
 * critical points that a seed finds are completed to their orbits, each image checked to be a critical point of the field (a
 * failure is reported and the caller searches again without the group). */
typedef struct aim_ugrid_seed_ctx {
    const aim_ugrid_field *ug;
    const aim_density_source *source;
    double rho_floor;
    aim_gsym *sym;
    aim_gsym_report *grep;
    aim_cp *cps;
    int32_t *n_cps;
    int32_t max_cps;
    aim_cp *degenerate;
    int32_t *n_deg;
    int32_t max_deg;
    aim_cp_search_report *rep;
} aim_ugrid_seed_ctx;

static void aim_ugrid_unfold(aim_ugrid_seed_ctx *sc, int32_t c0, int32_t d0)
{
    const int32_t n_ops = aim_gsym_n_ops(sc->sym);
    const double rho_tol = 100.0 * sc->grep->state_tol * fmax(1.0, sc->ug->max_rho);
    const double grad_tol = 1e-6 * fmax(1.0, sc->ug->max_rho);
    const int32_t n_new = *sc->n_cps, n_dnew = *sc->n_deg;
    for (int32_t op = 1; op < n_ops; ++op) {
        for (int32_t k = c0; k < n_new; ++k) {
            aim_cp img = sc->cps[k];
            aim_gsym_apply(sc->sym, op, sc->cps[k].xyz, img.xyz);
            int present = 0;
            for (int32_t m = 0; m < *sc->n_cps && !present; ++m) {
                present = (sc->cps[m].type == img.type && aim_ugrid_dist(sc->cps[m].xyz, img.xyz) < 1e-3);
            }
            if (present) continue;
            double rho = 0.0, g[3] = {0.0, 0.0, 0.0};
            if (aim_ugrid_eval_point(sc->ug, img.xyz, 1, &rho, g, NULL) != AIM_OK ||
                fabs(rho - sc->cps[k].rho) > rho_tol || hypot(hypot(g[0], g[1]), g[2]) > grad_tol) {
                sc->grep->verified = 0;
                return;
            }
            if (*sc->n_cps >= sc->max_cps) { sc->rep->status_flags |= AIM_CPS_TRUNCATED; return; }
            img.rho = rho;
            sc->cps[(*sc->n_cps)++] = img;
        }
        for (int32_t k = d0; k < n_dnew; ++k) {
            aim_cp img = sc->degenerate[k];
            aim_gsym_apply(sc->sym, op, sc->degenerate[k].xyz, img.xyz);
            int present = 0;
            for (int32_t m = 0; m < *sc->n_deg && !present; ++m) {
                present = (aim_ugrid_dist(sc->degenerate[m].xyz, img.xyz) < 1e-3);
            }
            if (present) continue;
            if (*sc->n_deg >= sc->max_deg) { sc->rep->status_flags |= AIM_CPS_TRUNCATED; return; }
            sc->degenerate[(*sc->n_deg)++] = img;
        }
    }
}

static int32_t aim_ugrid_seed(aim_ugrid_seed_ctx *sc, const double seed[3])
{
    ++sc->grep->seeds_visited;
    if (sc->sym && aim_gsym_seed_visit(sc->sym, seed)) return AIM_OK;
    ++sc->grep->seeds_run;
    const int32_t c0 = *sc->n_cps, d0 = *sc->n_deg;
    int32_t rc = aim_ugrid_try_cp_seed(sc->ug, sc->source, seed, sc->rho_floor, sc->cps, sc->n_cps, sc->max_cps,
                                       sc->degenerate, sc->n_deg, sc->max_deg, sc->rep);
    if (rc != AIM_OK || !sc->sym) return rc;
    if (*sc->n_cps > c0 || *sc->n_deg > d0) aim_ugrid_unfold(sc, c0, d0);
    return AIM_OK;
}

/* The three stages of seeds: the nuclei with a few displacements, points between pairs of nuclei, and a stratified scan of
 * three shifted meshes of the interior of the box. */
static int32_t aim_ugrid_cp_search(
    const aim_ugrid_field *ugp, const aim_density_source *source, double rho_floor, aim_gsym *sym, aim_gsym_report *grep,
    aim_cp *cps, int32_t *n_cps, int32_t max_cps, aim_cp *degenerate, int32_t *n_deg, int32_t max_deg,
    aim_cp_search_report *rep, int32_t seed_cap)
{
    const aim_ugrid_field ug = *ugp;
    aim_ugrid_seed_ctx sc = {ugp, source, rho_floor, sym, grep, cps, n_cps, max_cps, degenerate, n_deg, max_deg, rep};
    grep->seeds_visited = 0;
    grep->seeds_run = 0;
    if (sym) grep->verified = 1;
    int32_t seed_rc = AIM_OK;

    for (size_t a = 0; a < ug.n_atoms && seed_rc == AIM_OK; ++a) {
        const double *ca = ug.centers + 3u * a;
        static const double nuc_offs[7][3] = {
            {0.0, 0.0, 0.0}, {0.05, 0.0, 0.0}, {-0.05, 0.0, 0.0},
            {0.0, 0.05, 0.0}, {0.0, -0.05, 0.0}, {0.0, 0.0, 0.05}, {0.0, 0.0, -0.05}
        };
        for (int k = 0; k < 7 && seed_rc == AIM_OK; ++k) {
            double s3[3] = {ca[0] + nuc_offs[k][0], ca[1] + nuc_offs[k][1], ca[2] + nuc_offs[k][2]};
            seed_rc = aim_ugrid_seed(&sc, s3);
        }
    }

    size_t n_pair_atoms = ug.n_atoms < 128 ? ug.n_atoms : 128;
    for (size_t a = 0; a < n_pair_atoms && seed_rc == AIM_OK; ++a) {
        const double *ca = ug.centers + 3u * a;
        for (size_t b = a + 1; b < n_pair_atoms && seed_rc == AIM_OK; ++b) {
            const double *cb = ug.centers + 3u * b;
            double d[3] = {cb[0] - ca[0], cb[1] - ca[1], cb[2] - ca[2]};
            double dist = hypot(hypot(d[0], d[1]), d[2]);
            if (dist > 0.2 && dist <= 12.0) {
                static const double ts[3] = {0.25, 0.50, 0.75};
                for (int it = 0; it < 3 && seed_rc == AIM_OK; ++it) {
                    double s3[3] = {ca[0] + ts[it] * d[0], ca[1] + ts[it] * d[1], ca[2] + ts[it] * d[2]};
                    seed_rc = aim_ugrid_seed(&sc, s3);
                }
            }
        }
    }

    int32_t smesh[3];
    for (int d = 0; d < 3; ++d) smesh[d] = (ug.mesh[d] - 2 < seed_cap) ? (ug.mesh[d] - 2) : seed_cap;
    static const double offsets[3] = {0.0, 0.5, 0.23};
    for (int pass = 0; pass < 3 && seed_rc == AIM_OK; ++pass) {
        for (int32_t i0 = 0; i0 < smesh[0] && seed_rc == AIM_OK; ++i0) {
            double u0 = 1.0 + ((double)i0 + offsets[pass]) * ((double)(ug.mesh[0] - 3) / (double)smesh[0]);
            for (int32_t i1 = 0; i1 < smesh[1] && seed_rc == AIM_OK; ++i1) {
                double u1 = 1.0 + ((double)i1 + offsets[pass]) * ((double)(ug.mesh[1] - 3) / (double)smesh[1]);
                for (int32_t i2 = 0; i2 < smesh[2] && seed_rc == AIM_OK; ++i2) {
                    double u2 = 1.0 + ((double)i2 + offsets[pass]) * ((double)(ug.mesh[2] - 3) / (double)smesh[2]);
                    double u3[3] = {u0, u1, u2}, s3[3];
                    aim_ugrid_from_grid_coords(&ug, u3, s3);
                    seed_rc = aim_ugrid_seed(&sc, s3);
                }
            }
        }
    }
    return seed_rc;
}

/* The route record of the isolated box (B19 only: this route can return AIM_OK). Node (i0, i1, i2) sits at origin + i0 h0 + i1 h1 +
 * i2 h2, and the evaluator is zero outside the box. */
static int32_t aim_ugrid_route_eval(const void *field, const double xyz[3], double *rho)
{
    return aim_ugrid_eval_point((const aim_ugrid_field *)field, xyz, 0, rho, NULL, NULL);
}

static int32_t aim_ugrid_write_route(const char *h5_path, const aim_ugrid_field *ug)
{
    return aim_h5_solid_write_route(h5_path, "uniform_grid_scalar", NULL, ug->mesh, ug->rho, 0, ug->origin, ug->axes,
                                    ug->inv_axes, ug->n_atoms, ug->centers, aim_ugrid_route_eval, ug, NAN, NAN);
}

AIM_INTERNAL int32_t aim_h5_run_uniform_grid_project(
    aim_ctx *ctx, const char *h5_path, int32_t *n_cps_out, int32_t *n_atoms_out)
{
    aim_ugrid_field ug;
    int32_t rc = aim_ugrid_load_field(h5_path, &ug);
    if (rc != AIM_OK) return rc;

    aim_density_source source = {0};
    source.eval = aim_ugrid_density_jet;
    source.user = &ug;

    const double rho_floor = fmax(1e-9, aim_ctx_param_f64_or(ctx, "basin.density_cutoff", 1e-9));
    if (ctx) {
        aim_ctx_set_progress_phase(ctx, 1, 2);
        aim_report_progress(ctx, "topology", 0.0, 0, 1, "isolated uniform-grid critical points");
    }

    const int32_t max_cps = 4096;
    const int32_t max_deg = 256;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_cp *degenerate = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    if (!cps || !degenerate) {
        free(cps); free(degenerate); aim_ugrid_field_free(&ug);
        return AIM_ERR_NOMEM;
    }
    int32_t n_cps = 0, n_degenerate = 0;
    aim_cp_search_report rep = {0};
    rep.rho_floor = rho_floor;
    int32_t seed_rc = AIM_OK;

    /* The symmetry of the grid (aim_grid_sym.c): the point group of the nuclei, cut to the operations that map the box and its
     * data onto themselves (signed permutations of the axes about the centre of the box) and leave the density array
     * invariant. --symmetry report and off, and --c1, search and integrate the whole box. */
    aim_gsym_report sym_rep;
    memset(&sym_rep, 0, sizeof(sym_rep));
    aim_gsym *sym = NULL;
    {
        aim_gsym_field gf;
        memset(&gf, 0, sizeof(gf));
        gf.periodic = 0;
        memcpy(gf.mesh, ug.mesh, sizeof(gf.mesh));
        gf.rho = ug.rho;
        memcpy(gf.origin, ug.origin, sizeof(gf.origin));
        for (int k = 0; k < 3; ++k)
            for (int j = 0; j < 3; ++j) gf.span[3 * k + j] = (double)(ug.mesh[k] - 1) * ug.axes[3 * k + j];
        gf.max_rho = ug.max_rho;
        gf.n_atoms = (int32_t)ug.n_atoms;
        gf.atom_xyz = ug.centers;
        gf.atom_charge = ug.nuclear_charges;
        sym = aim_gsym_create(ctx, &gf, &sym_rep);
    }
    int32_t seed_cap = 20;
    if (ctx && aim_ctx_param_is_set_key(ctx, "cp.grid_n")) {
        int64_t gn = aim_ctx_param_i64_or(ctx, "cp.grid_n", 20);
        if (gn >= 4 && gn <= 48) seed_cap = (int32_t)gn;
    }
    seed_rc = aim_ugrid_cp_search(&ug, &source, rho_floor, sym, &sym_rep, cps, &n_cps, max_cps, degenerate, &n_degenerate,
                                  max_deg, &rep, seed_cap);
    if (seed_rc == AIM_OK && sym && sym_rep.verified == 0) {
        /* an image of a critical point was not one: the group does not hold for this density; search again without it */
        snprintf(sym_rep.note, sizeof(sym_rep.note),
                 "the images of the critical points found from representative seeds were not critical points: the "
                 "group was dropped and the box searched and integrated whole");
        aim_gsym_destroy(sym);
        sym = NULL;
        sym_rep.n_state = 1;
        sym_rep.n_used = 1;
        sym_rep.n_sites = 1;
        sym_rep.n_quad = 1;
        n_cps = 0;
        n_degenerate = 0;
        memset(&rep, 0, sizeof(rep));
        rep.rho_floor = rho_floor;
        memset(cps, 0, (size_t)max_cps * sizeof(aim_cp));
        memset(degenerate, 0, (size_t)max_cps * sizeof(aim_cp));
        seed_rc = aim_ugrid_cp_search(&ug, &source, rho_floor, NULL, &sym_rep, cps, &n_cps, max_cps, degenerate,
                                      &n_degenerate, max_deg, &rep, seed_cap);
    }
    if (seed_rc != AIM_OK) {
        aim_gsym_destroy(sym);
        free(cps); free(degenerate); aim_ugrid_field_free(&ug);
        return seed_rc;
    }

    rep.rounds = 3;
    rep.n_degenerate = n_degenerate;
    rep.n_found = n_cps;
    rep.n_written = n_cps;
    for (int32_t k = 0; k < n_cps; ++k) {
        if (!cps[k].local_test_passed) ++rep.n_local_test_failed;
        if (cps[k].type == AIM_CP_ATTRACTOR) rep.counts_nbrc[0]++;
        else if (cps[k].type == AIM_CP_BOND) rep.counts_nbrc[1]++;
        else if (cps[k].type == AIM_CP_RING) rep.counts_nbrc[2]++;
        else rep.counts_nbrc[3]++;
    }
    rep.euler = rep.counts_nbrc[0] - rep.counts_nbrc[1] + rep.counts_nbrc[2] - rep.counts_nbrc[3];
    if (rep.n_local_test_failed > 0) rep.status_flags |= AIM_CPS_LOCAL_TEST_FAILED;
    if (rep.n_degenerate > 0) rep.status_flags |= AIM_CPS_DEGENERATE_POINTS;
    if (rep.euler != 1) rep.status_flags |= AIM_CPS_PH_MISMATCH;

    if (ctx) {
        aim_report_progress(ctx, "topology", 1.0, 1, 1, "isolated uniform-grid topology done");
        aim_ctx_set_progress_phase(ctx, 2, 2);
        aim_report_progress(ctx, "basins", 0.0, 0, 1, "integrating uniform-grid basins");
    }

    int32_t n_att = rep.counts_nbrc[0];
    if (n_att == 0) {
        rc = aim_h5_solid_invalidate_results(h5_path);
        if (rc == AIM_OK) rc = aim_h5_write_topology(h5_path, n_cps, cps, &rep);
        if (rc == AIM_OK) rc = aim_h5_solid_write_degenerate_candidates(h5_path, n_degenerate, degenerate);
        if (rc == AIM_OK) {
            aim_h5_io_lock();
            H5E_auto2_t old_func = NULL; void *old_client = NULL;
            aim_h5_silence_h5_errors_begin(&old_func, &old_client);
            hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t wrc = AIM_OK;
            g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &wrc);
            if (g_aim < 0) rc = wrc;
            else if (!aim_h5_h5_replace_str_scalar(g_aim, "status", "completed_with_warning")) rc = AIM_ERR_IO;
            aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
            aim_h5_silence_h5_errors_end(old_func, old_client);
            aim_h5_io_unlock();
        }
        if (rc == AIM_OK) rc = aim_ugrid_write_route(h5_path, &ug);
        if (n_cps_out) *n_cps_out = n_cps;
        if (n_atoms_out) *n_atoms_out = 0;
        free(cps); free(degenerate);
        aim_ugrid_field_free(&ug);
        aim_gsym_destroy(sym);
        return rc != AIM_OK ? rc : AIM_ERR_CONVERGE;
    }

    int32_t n_bas = n_att;
    aim_cp *atts = (aim_cp *)calloc((size_t)n_bas, sizeof(aim_cp));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)n_bas, sizeof(aim_atom_result));
    aim_basin_error *errs = (aim_basin_error *)calloc((size_t)n_bas, sizeof(aim_basin_error));
    double *r_cap = (double *)calloc((size_t)n_bas, sizeof(double));
    double *cur_pop = (double *)calloc((size_t)n_bas, sizeof(double));
    double *cur_vol = (double *)calloc((size_t)n_bas, sizeof(double));
    double *prev_pop = (double *)calloc((size_t)n_bas, sizeof(double));
    int64_t *cur_pts = (int64_t *)calloc((size_t)n_bas, sizeof(int64_t));
    if (!atts || !atoms || !errs || !r_cap || !cur_pop || !cur_vol || !prev_pop || !cur_pts) {
        free(atts); free(atoms); free(errs); free(r_cap);
        free(cur_pop); free(cur_vol); free(prev_pop); free(cur_pts);
        free(cps); free(degenerate);
        aim_ugrid_field_free(&ug);
        aim_gsym_destroy(sym);
        return AIM_ERR_NOMEM;
    }
    {
        int32_t idx = 0;
        for (int32_t k = 0; k < n_cps; ++k) {
            if (cps[k].type == AIM_CP_ATTRACTOR) atts[idx++] = cps[k];
        }
    }
    /* the attractors must form complete orbits under the operations that the quadrature uses; those that do not take the
     * attractors onto attractors are left out */
    if (sym && n_bas > 0) {
        double *axyz = (double *)malloc((size_t)n_bas * 3u * sizeof(double));
        if (axyz) {
            for (int32_t b = 0; b < n_bas; ++b) memcpy(axyz + 3 * b, atts[b].xyz, 3u * sizeof(double));
            sym_rep.n_sites = aim_gsym_set_sites(sym, n_bas, axyz, 1e-4);
            free(axyz);
        } else {
            sym_rep.n_sites = 1;
        }
        if (sym_rep.n_sites < sym_rep.n_state) {
            snprintf(sym_rep.note + strlen(sym_rep.note), sizeof(sym_rep.note) - strlen(sym_rep.note),
                     "%s%d of %d operations take the attractors onto attractors and only those are used in the quadrature",
                     sym_rep.note[0] ? "; " : "", (int)sym_rep.n_sites, (int)sym_rep.n_state);
        }
    }
    for (int32_t b = 0; b < n_bas; ++b) {
        atoms[b].atom_index = b;
        atoms[b].nuclear_charge = ug.n_atoms ? 0.0 : NAN;
        atoms[b].reserved_energy = NAN;
        errs[b].radial_error_N = NAN;
        errs[b].radial_error_L = NAN;
        errs[b].n_unconverged_panels = 0;
        memcpy(atoms[b].center, atts[b].xyz, 3u * sizeof(double));
        atoms[b].dipole[0] = NAN; atoms[b].dipole[1] = NAN; atoms[b].dipole[2] = NAN;
        atoms[b].G = NAN; atoms[b].K = NAN; atoms[b].L = NAN;
        atoms[b].V_BIE = NAN; atoms[b].E_BIE = NAN;
        atoms[b].dV_surf = NAN; atoms[b].lambda_loc = NAN;

        double d_min_b = 1e30;
        for (int32_t c = 0; c < n_bas; ++c) {
            if (c == b) continue;
            double dc = aim_ugrid_dist(atts[b].xyz, atts[c].xyz);
            if (dc < d_min_b) d_min_b = dc;
        }
        r_cap[b] = fmin(0.18, fmax(0.015, 0.20 * d_min_b));
    }

    aim_ugrid_report report = {0};
    report.sym = sym_rep;
    report.native_count_reported = ug.nelec_source_reported;
    report.native_count = ug.nelec_source_reported ? ug.nelec : NAN;
    report.box_integral = ug.box_reference_integral;
    report.boundary_max_rho = ug.boundary_max_rho;
    report.vacuum_box_contained_ok = (ug.boundary_max_rho <= fmax(1e-4, 1e-3 * ug.max_rho)) ? 1 : 0;
    report.tolerance = fmax(5e-3, 2e-4 * fmax(0.0, ug.nelec));
    if (ctx && aim_ctx_param_is_set_key(ctx, "basin.population_tolerance")) {
        double ptol = aim_ctx_param_f64_or(ctx, "basin.population_tolerance", report.tolerance);
        if (ptol > 0.0 && isfinite(ptol)) report.tolerance = ptol;
    }
    report.topology_ok = (rep.status_flags == 0 && rep.euler == 1 && n_cps > 0);
    report.pseudo_density = ug.pseudo_density;
    report.field_kind_reported = ug.field_kind_reported;
    report.paw_core_restoration_reported = ug.paw_core_restoration_reported;
    report.paw_core_restored = ug.paw_core_restored;
    (void)snprintf(report.charge_model, sizeof(report.charge_model), "%s",
                   ug.charge_model[0] ? ug.charge_model : "unavailable_geometry_nuclei");

    int nuclear_map_ok = 1;
    for (size_t a = 0; a < ug.n_atoms; ++a) {
        int32_t st = AIM_UGRID_OWNER_OK;
        double rho_a = 0.0;
        (void)aim_ugrid_eval_point(&ug, ug.centers + 3u * a, 0, &rho_a, NULL, NULL);
        int32_t ow = aim_ugrid_basin_owner(&ug, atts, n_bas, r_cap, ug.centers + 3u * a, rho_a, &st);
        if (ow >= 0 && ug.charge_reference_available) {
            atoms[ow].nuclear_charge += ug.basin_charge_references[a];
        } else if (ow < 0) {
            nuclear_map_ok = 0;
            ++report.n_unresolved_nuclei;
        }
    }
    report.nuclear_map_ok = nuclear_map_ok;
    report.charge_reference_available = ug.charge_reference_available && nuclear_map_ok;
    if (!report.charge_reference_available) {
        for (int32_t b = 0; b < n_bas; ++b) atoms[b].nuclear_charge = NAN;
    }

    int32_t target_mesh[3], level_mesh[3];
    for (int d = 0; d < 3; ++d) {
        int32_t span = 2 * (ug.mesh[d] - 1);
        target_mesh[d] = (span < 64) ? span : 64;
        if (target_mesh[d] < 8) target_mesh[d] = 8;
        level_mesh[d] = (target_mesh[d] < 8) ? target_mesh[d] : 8;
    }
    double previous_integral = NAN;
    int have_previous = 0;
    for (int level = 0; level < 16; ++level) {
        report.quadrature_levels = level + 1;
        memcpy(report.quadrature_mesh, level_mesh, sizeof(level_mesh));
        if (level == 0) { report.sym.samples_total = 0; report.sym.samples_classified = 0; }
        rc = aim_ugrid_integrate_level(
            ctx, &ug, atts, r_cap, n_bas, level_mesh, cur_pop, cur_vol, cur_pts, &report, sym);
        if (rc != AIM_OK) break;
        report.grid_residual = report.quadrature_integral - ug.box_reference_integral;
        report.closure_residual = ug.nelec_source_reported
            ? (report.population_sum - ug.nelec) : NAN;
        report.refinement_error = HUGE_VAL;
        double max_change = 0.0;
        if (have_previous) {
            max_change = fabs(report.quadrature_integral - previous_integral);
            for (int32_t b = 0; b < n_bas; ++b)
                max_change = fmax(max_change, fabs(cur_pop[b] - prev_pop[b]));
            report.refinement_error = max_change;
        }
        int all_basins_sampled = 1;
        for (int32_t b = 0; b < n_bas; ++b) {
            if (cur_pts[b] <= 0 || !(cur_pop[b] > 0.0)) all_basins_sampled = 0;
        }
        double per_basin_tol = report.tolerance / (double)(n_bas > 0 ? n_bas : 1);
        int clos_ok = (!ug.nelec_source_reported) || (fabs(report.closure_residual) <= report.tolerance);
        report.converged = have_previous && report.topology_ok && report.nuclear_map_ok &&
            report.n_unresolved == 0 && all_basins_sampled && max_change <= per_basin_tol &&
            fabs(report.grid_residual) <= report.tolerance && clos_ok;
        for (int32_t b = 0; b < n_bas; ++b) {
            atoms[b].N = cur_pop[b];
            atoms[b].volume = cur_vol[b];
            atoms[b].q = isfinite(atoms[b].nuclear_charge) ? (atoms[b].nuclear_charge - atoms[b].N) : NAN;
            errs[b].n_points = cur_pts[b];
        }
        if (ctx) aim_report_progress(ctx, "basins", (double)(level + 1) / 16.0,
                                     level + 1, 16, "refining uniform-grid quadrature");
        if (report.converged) break;
        memcpy(prev_pop, cur_pop, (size_t)n_bas * sizeof(double));
        previous_integral = report.quadrature_integral;
        have_previous = 1;
        int changed = 0;
        for (int d = 0; d < 3; ++d) {
            int32_t next = (level_mesh[d] > target_mesh[d] / 2)
                ? target_mesh[d] : (2 * level_mesh[d]);
            if (next > level_mesh[d]) changed = 1;
            level_mesh[d] = next;
        }
        if (!changed) break;
    }

    const int incomplete = !report.converged || !report.topology_ok || !report.nuclear_map_ok ||
                           (ug.n_atoms > 0 && !report.charge_reference_available);
    if (rc == AIM_OK) rc = aim_h5_solid_invalidate_results(h5_path);
    if (rc == AIM_OK) rc = aim_h5_write_topology(h5_path, n_cps, cps, &rep);
    if (rc == AIM_OK) rc = aim_h5_solid_write_degenerate_candidates(h5_path, n_degenerate, degenerate);
    if (rc == AIM_OK) rc = aim_h5_write_basins(h5_path, n_bas, atoms, errs, 0);
    if (rc == AIM_OK) rc = aim_ugrid_write_report(h5_path, &report);
    if (rc == AIM_OK) {
        aim_h5_io_lock();
        H5E_auto2_t old_func = NULL; void *old_client = NULL;
        aim_h5_silence_h5_errors_begin(&old_func, &old_client);
        hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t wrc = AIM_OK;
        g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &wrc);
        if (g_aim < 0) rc = wrc;
        else if (!aim_h5_h5_replace_i32_scalar(g_aim, "research_grade",
                                               (report.converged && report.topology_ok &&
                                                report.vacuum_box_contained_ok) ? 1 : 0) ||
                 !aim_h5_h5_replace_str_scalar(g_aim, "status",
                                               incomplete ? "completed_with_warning" : "completed")) {
            rc = AIM_ERR_IO;
        }
        aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
    }
    if (rc == AIM_OK) rc = aim_ugrid_write_route(h5_path, &ug);
    if (ctx) aim_report_progress(ctx, "basins", 1.0, report.quadrature_levels,
                                 report.quadrature_levels, "uniform-grid basin replay done");
    if (n_cps_out) *n_cps_out = n_cps;
    if (n_atoms_out) *n_atoms_out = n_bas;

    free(atts); free(atoms); free(errs); free(r_cap);
    free(cur_pop); free(cur_vol); free(prev_pop); free(cur_pts);
    free(cps); free(degenerate);
    aim_ugrid_field_free(&ug);
    aim_gsym_destroy(sym);
    if (rc != AIM_OK) return rc;
    return incomplete ? AIM_ERR_CONVERGE : AIM_OK;
}

#endif /* AIM_HAVE_HDF5 */
