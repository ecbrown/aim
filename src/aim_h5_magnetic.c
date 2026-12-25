/*
 * aim_h5_magnetic.c — aim_h5 v1.0 /response/magnetic: the static magnetic response of a correlated state
 *
 * The attached first-order density of a GASSCF state (aim_mag_response: the extended-basis D1 per unit Gaussian field,
 * the gauge origin, c, the curvature statistics) and the tables that aim_eval_magnetic_response derived from it (the
 * basin chi moments and shieldings, the target-by-source shielding matrix, the molecular report), so that a result file
 * can be read back and used without the GASSCF run. CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#ifdef AIM_HAVE_HDF5

#define AIM_H5_MAG_SCHEMA "aim.magnetic_response.v1"
#define AIM_H5_MAG_CONVENTION \
    "D1[b][A][B]: first-order density of the state to a uniform field along b, per unit Gaussian field (B_G = c b), " \
    "D1 = -D1_au / c, real antisymmetric, rows and columns are the extended London basis (index (d+1) nao + mu is " \
    "(r - R_mu)_d chi_mu, d = x y z; index mu < nao is chi_mu) when london = 1 and the AO basis when london = 0; " \
    "rho1(r) = sum_AB chi_A(r) D1[A][B] chi_B(r); the gauge origin is in the frame of the file"

/* what every chi of the record is: the aim definition, from the induced current, not the energy curvature */
#define AIM_H5_MAG_CHI_DEFINITION_LONDON \
    "current-moment magnetizability (London): chi_ab = (1/2c) int (r - R_charge) x j^(b) d3r, the moment about the centre of " \
    "nuclear charge R_charge of the induced current of the first-order density, whatever the gauge origin O, Gaussian atomic units " \
    "(field au = chi c^2). In a finite London basis it is not the energy curvature -d2E/dB2, which adds the field dependence of the " \
    "basis; the two agree along the axis of a linear molecule with collinear centres and O on the axis"
#define AIM_H5_MAG_CHI_DEFINITION_COMMON_GAUGE \
    "current-moment magnetizability (common gauge): chi_ab = (1/2c) int (r - O) x j^(b) d3r, the moment about the common gauge " \
    "origin O of the induced current of the first-order density, Gaussian atomic units (field au = chi c^2), equal to -d2E/dB2 about O"

static int mag_put_vec(hid_t g, const char *name, size_t n, const double *v)
{
    const hsize_t d = (hsize_t)n;
    return aim_h5_h5_put_f64_arr(g, name, 1, &d, v);
}

int32_t aim_h5_write_magnetic_response(
    const char *h5_path, const aim_wfn *wfn, int32_t n_atoms, const aim_magnetic_atom_result *atoms,
    const double *basin_matrix_ppm, const aim_magnetic_response_report *report)
{
    const aim_mag_response *r = wfn ? wfn->mag_response : NULL;
    if (!h5_path || !*h5_path || !r || !r->D1 || !r->D0 || r->nao < 1 || n_atoms < 0 || (n_atoms > 0 && !atoms) ||
        (basin_matrix_ppm && n_atoms < 1))
        return AIM_ERR_ARG;
    const size_t m = (size_t)(r->london ? 4 : 1) * (size_t)r->nao;
    if (m > (size_t)INT32_MAX || n_atoms > INT32_MAX - 1) return AIM_ERR_RANGE; /* the width of the stored counts */
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gresp = -1;
    int close_mol = 0;
    int32_t rc = AIM_OK;
    gresp = aim_h5_open_mol_subgroup_rw_locked(h5_path, "response", &fid, &mol, &close_mol, &rc);
    if (gresp < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    aim_h5_h5_delete_if_exists(gresp, "magnetic.tmp");
    hid_t g = aim_h5_h5_group_create(gresp, "magnetic.tmp");
    int ok = g >= 0;
    if (ok) {
        const hsize_t d3[3] = {3, (hsize_t)m, (hsize_t)m}, d33[2] = {3, 3}, d33n[2] = {(hsize_t)r->nao, (hsize_t)r->nao};
        ok = aim_h5_h5_put_str_scalar(g, "schema", AIM_H5_MAG_SCHEMA) &&
             aim_h5_h5_put_str_scalar(g, "convention", AIM_H5_MAG_CONVENTION) &&
             aim_h5_h5_put_str_scalar(g, "chi_definition", r->london ? AIM_H5_MAG_CHI_DEFINITION_LONDON : AIM_H5_MAG_CHI_DEFINITION_COMMON_GAUGE) &&
             aim_h5_h5_put_i32_scalar(g, "kind", r->kind) &&
             aim_h5_h5_put_i32_scalar(g, "london", r->london) &&
             aim_h5_h5_put_i32_scalar(g, "nao", r->nao) &&
             aim_h5_h5_put_i32_scalar(g, "n_extended", (int32_t)m) &&
             aim_h5_h5_put_f64_scalar(g, "c_au", r->c_au) &&
             mag_put_vec(g, "gauge_origin_bohr", 3, r->gauge_origin) &&
             mag_put_vec(g, "moment_origin_bohr", 3, r->moment_origin) &&
             aim_h5_h5_put_i32_scalar(g, "n_orbital_pairs", r->n_pair) &&
             aim_h5_h5_put_i32_scalar(g, "n_negative_curvatures", r->n_negative) &&
             aim_h5_h5_put_f64_scalar(g, "minimum_curvature_ha", r->min_curvature) &&
             aim_h5_h5_put_i32_scalar(g, "diagnostics", r->diagnostics) &&
             aim_h5_h5_put_f64_scalar(g, "max_equation_residual", r->max_equation_residual) &&
             aim_h5_h5_put_i32_scalar(g, "two_spin_S", r->two_spin_S) &&
             aim_h5_h5_put_i32_scalar(g, "orbital_only", r->orbital_only) &&
             aim_h5_h5_put_i32_scalar(g, "n_multiplets", r->n_multiplets) &&
             aim_h5_h5_put_f64_scalar(g, "max_multiplet_zeeman_norm", r->max_multiplet_zeeman_norm) &&
             aim_h5_h5_put_i32_scalar(g, "n_nuclei", wfn->n_atoms) &&
             aim_h5_h5_put_f64_arr(g, "chi_current_moment_au", 2, d33, r->chi) &&
             aim_h5_h5_put_f64_arr(g, "D1", 3, d3, r->D1) &&
             aim_h5_h5_put_f64_arr(g, "D0", 2, d33n, r->D0);
        if (ok && wfn->n_atoms > 0 && wfn->atom_xyz) {
            const hsize_t dxyz[2] = {(hsize_t)wfn->n_atoms, 3};
            ok = aim_h5_h5_put_f64_arr(g, "atom_xyz_bohr", 2, dxyz, wfn->atom_xyz);
        }
    }
    if (ok && n_atoms > 0) {
        const size_t n = (size_t)n_atoms;
        double *col = (double *)malloc(n * sizeof(double));
        int32_t *idx = (int32_t *)malloc(n * sizeof(int32_t));
        hid_t gt = col && idx ? aim_h5_h5_group_create(g, "tables") : -1;
        ok = gt >= 0;
        if (ok) {
            for (size_t a = 0; a < n; ++a) idx[a] = atoms[a].atom_index;
            const hsize_t dn = (hsize_t)n;
            ok = aim_h5_h5_put_i32_scalar(gt, "n_atoms", n_atoms) && aim_h5_h5_put_i32_arr(gt, "atom_index", 1, &dn, idx);
#define AIM_H5_MAG_COLUMN(name, field)                                                                         \
            if (ok) { for (size_t a = 0; a < n; ++a) col[a] = atoms[a].field; ok = mag_put_vec(gt, name, n, col); }
            AIM_H5_MAG_COLUMN("chi_current_moment_iso_local_au", chi_iso_local_au)
            AIM_H5_MAG_COLUMN("chi_current_moment_iso_flux_au", chi_iso_flux_au)
            AIM_H5_MAG_COLUMN("chi_current_moment_iso_total_au", chi_iso_total_au)
            AIM_H5_MAG_COLUMN("chi_current_moment_zz_local_au", chi_zz_local_au)
            AIM_H5_MAG_COLUMN("chi_current_moment_zz_flux_au", chi_zz_flux_au)
            AIM_H5_MAG_COLUMN("chi_current_moment_zz_total_au", chi_zz_total_au)
            AIM_H5_MAG_COLUMN("nmr_sigma_iso_ppm", nmr_sigma_iso_ppm)
            AIM_H5_MAG_COLUMN("nmr_sigma_intra_basin_ppm", nmr_sigma_intra_basin_ppm)
            AIM_H5_MAG_COLUMN("nmr_sigma_neighbor_flux_ppm", nmr_sigma_neighbor_flux_ppm)
#undef AIM_H5_MAG_COLUMN
            if (ok && basin_matrix_ppm) {
                const hsize_t dm[2] = {(hsize_t)n, (hsize_t)n};
                ok = aim_h5_h5_put_f64_arr(gt, "nmr_basin_matrix_ppm", 2, dm, basin_matrix_ppm);
            }
            if (ok && report) {
                ok = aim_h5_h5_put_f64_scalar(gt, "chi_current_moment_iso_mol_au", report->chi_iso_mol_au) &&
                     aim_h5_h5_put_f64_scalar(gt, "chi_current_moment_iso_keith_local_sum_au", report->chi_iso_keith_local_sum_au) &&
                     aim_h5_h5_put_f64_scalar(gt, "chi_current_moment_iso_flux_corr_sum_au", report->chi_iso_flux_corr_sum_au) &&
                     aim_h5_h5_put_f64_scalar(gt, "chi_current_moment_zz_mol_au", report->chi_zz_mol_au) &&
                     aim_h5_h5_put_f64_scalar(gt, "chi_current_moment_zz_keith_local_sum_au", report->chi_zz_keith_local_sum_au) &&
                     aim_h5_h5_put_f64_scalar(gt, "chi_current_moment_zz_flux_corr_sum_au", report->chi_zz_flux_corr_sum_au) &&
                     aim_h5_h5_put_f64_scalar(gt, "keith_local_fraction", report->keith_local_fraction) &&
                     aim_h5_h5_put_f64_scalar(gt, "closure_error_chi_current_moment", report->closure_error_chi) &&
                     aim_h5_h5_put_f64_scalar(gt, "smallest_rotation_curvature_ha", report->smallest_rotation_curvature_ha) &&
                     aim_h5_h5_put_i32_scalar(gt, "n_negative_rotation_curvatures", report->n_negative_rotation_curvatures);
            }
            H5Gclose(gt);
        }
        free(col); free(idx);
    }
    if (g >= 0) {
        H5Gclose(g);
    }
    if (ok) {
        aim_h5_h5_delete_if_exists(gresp, "magnetic");
        ok = H5Lmove(gresp, "magnetic.tmp", gresp, "magnetic", H5P_DEFAULT, H5P_DEFAULT) >= 0;
    } else {
        aim_h5_h5_delete_if_exists(gresp, "magnetic.tmp");
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, gresp);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

static int mag_get_vec(hid_t g, const char *name, size_t n, double *out)
{
    size_t got = 0;
    double *v = aim_h5_h5_read_f64_all(g, name, NULL, NULL, &got);
    const int ok = v && got == n;
    if (ok) memcpy(out, v, n * sizeof(double));
    free(v);
    return ok;
}

int32_t aim_h5_read_magnetic_response(
    const char *h5_path, aim_wfn *wfn, int32_t atoms_capacity, aim_magnetic_atom_result *atoms_out,
    double *basin_matrix_ppm_out, int32_t *n_atoms_out, aim_magnetic_response_report *report_out)
{
    if (!h5_path || !*h5_path || atoms_capacity < 0 || (atoms_capacity > 0 && !atoms_out && !basin_matrix_ppm_out)) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t open_rc = AIM_ERR_IO;
    hid_t gresp = aim_h5_open_mol_subgroup_ro_locked(h5_path, "response", &fid, &mol, &close_mol, &open_rc);
    if (gresp < 0 && fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;     /* no magnetic response recorded */
    aim_mag_response *resp = NULL;
    int32_t n_nuc = -1;
    double *file_xyz = NULL;
    size_t n_file_xyz = 0;
    hid_t g = gresp >= 0 ? aim_h5_h5_group_open_opt(gresp, "magnetic") : -1;
    if (g >= 0) {
        char schema[64] = {0};
        int32_t kind = 0, london = 0, nao = 0, next = 0;
        if (!aim_h5_h5_get_str_scalar(g, "schema", schema, sizeof(schema)) || strcmp(schema, AIM_H5_MAG_SCHEMA) != 0 ||
            !aim_h5_h5_get_i32_scalar(g, "kind", &kind) || !aim_h5_h5_get_i32_scalar(g, "london", &london) ||
            !aim_h5_h5_get_i32_scalar(g, "nao", &nao) || !aim_h5_h5_get_i32_scalar(g, "n_extended", &next) ||
            (kind != 1 && kind != 2) ||
            nao < 1 || nao > INT32_MAX / 4 || (london != 0 && london != 1) || next != (london ? 4 : 1) * nao) {
            rc = AIM_ERR_PARSE;
        } else {
            resp = (aim_mag_response *)calloc(1, sizeof(*resp));
            const size_t m = (size_t)next;
            size_t nd = 0, n0 = 0;
            int rkd = 0, rk0 = 0;
            hsize_t dd[8] = {0}, d0d[8] = {0};
            double *d1 = resp ? aim_h5_h5_read_f64_all(g, "D1", &rkd, dd, &nd) : NULL;
            double *d0 = resp ? aim_h5_h5_read_f64_all(g, "D0", &rk0, d0d, &n0) : NULL;
            rc = AIM_OK;
            if (!resp) rc = AIM_ERR_NOMEM;
            else if (!d1 || rkd != 3 || dd[0] != 3u || dd[1] != m || dd[2] != m || nd != 3u * m * m ||
                     !d0 || rk0 != 2 || d0d[0] != (hsize_t)nao || d0d[1] != (hsize_t)nao || n0 != (size_t)nao * (size_t)nao)
                rc = AIM_ERR_PARSE;
            else {
                resp->D1 = d1;
                resp->D0 = d0;
                d1 = NULL;
                d0 = NULL;
                resp->nao = nao; resp->london = london; resp->kind = kind;
                if (!aim_h5_h5_get_f64_scalar(g, "c_au", &resp->c_au) || !mag_get_vec(g, "gauge_origin_bohr", 3, resp->gauge_origin) ||
                    !mag_get_vec(g, "chi_current_moment_au", 9, resp->chi) || !aim_h5_h5_get_i32_scalar(g, "n_orbital_pairs", &resp->n_pair) ||
                    !aim_h5_h5_get_i32_scalar(g, "n_negative_curvatures", &resp->n_negative) ||
                    !aim_h5_h5_get_f64_scalar(g, "minimum_curvature_ha", &resp->min_curvature) ||
                    !aim_h5_h5_get_i32_scalar(g, "diagnostics", &resp->diagnostics) ||
                    !aim_h5_h5_get_f64_scalar(g, "max_equation_residual", &resp->max_equation_residual))
                    rc = AIM_ERR_PARSE;
                if (rc == AIM_OK) {
                    if (aim_h5_h5_link_exists(g, "moment_origin_bohr")) {
                        if (!mag_get_vec(g, "moment_origin_bohr", 3, resp->moment_origin)) rc = AIM_ERR_PARSE;
                    } else {
                        for (int d = 0; d < 3; ++d) resp->moment_origin[d] = resp->gauge_origin[d];
                    }
                    if (rc == AIM_OK && aim_h5_h5_link_exists(g, "two_spin_S"))
                        if (!aim_h5_h5_get_i32_scalar(g, "two_spin_S", &resp->two_spin_S)) rc = AIM_ERR_PARSE;
                    if (rc == AIM_OK && aim_h5_h5_link_exists(g, "orbital_only"))
                        if (!aim_h5_h5_get_i32_scalar(g, "orbital_only", &resp->orbital_only)) rc = AIM_ERR_PARSE;
                    if (rc == AIM_OK && aim_h5_h5_link_exists(g, "n_multiplets"))
                        if (!aim_h5_h5_get_i32_scalar(g, "n_multiplets", &resp->n_multiplets)) rc = AIM_ERR_PARSE;
                    if (rc == AIM_OK && aim_h5_h5_link_exists(g, "max_multiplet_zeeman_norm"))
                        if (!aim_h5_h5_get_f64_scalar(g, "max_multiplet_zeeman_norm", &resp->max_multiplet_zeeman_norm)) rc = AIM_ERR_PARSE;
                    if (rc == AIM_OK && aim_h5_h5_link_exists(g, "n_nuclei")) {
                        if (!aim_h5_h5_get_i32_scalar(g, "n_nuclei", &n_nuc) || n_nuc < 0) rc = AIM_ERR_PARSE;
                        else if (n_nuc > 0 && aim_h5_h5_link_exists(g, "atom_xyz_bohr")) {
                            int rkx = 0;
                            hsize_t dx[8] = {0};
                            file_xyz = aim_h5_h5_read_f64_all(g, "atom_xyz_bohr", &rkx, dx, &n_file_xyz);
                            if (!file_xyz || rkx != 2 || dx[0] != (hsize_t)n_nuc || dx[1] != 3u) rc = AIM_ERR_PARSE;
                        }
                    }
                }
            }
            free(d1);
            free(d0);
            if (rc == AIM_OK && n_atoms_out) *n_atoms_out = 0;
            hid_t gt = rc == AIM_OK ? aim_h5_h5_group_open_opt(g, "tables") : -1;
            if (gt >= 0) {
                int32_t na = 0;
                if (!aim_h5_h5_get_i32_scalar(gt, "n_atoms", &na) || na < 0) rc = AIM_ERR_PARSE;
                else {
                    if (n_atoms_out) *n_atoms_out = na;
                    if (na > atoms_capacity && (atoms_out || basin_matrix_ppm_out)) rc = AIM_ERR_RANGE;
                    else if (atoms_out || basin_matrix_ppm_out || report_out) {
                        const size_t n = (size_t)na;
                        double *col = (double *)malloc((n ? n : 1u) * sizeof(double));
                        int32_t *idx = NULL;
                        size_t ni = 0;
                        if (!col) rc = AIM_ERR_NOMEM;
                        if (rc == AIM_OK && atoms_out) {
                            idx = aim_h5_h5_read_i32_all(gt, "atom_index", NULL, NULL, &ni);
                            if (!idx || ni != n) rc = AIM_ERR_PARSE;
                            for (size_t a = 0; rc == AIM_OK && a < n; ++a) { memset(atoms_out + a, 0, sizeof(*atoms_out)); atoms_out[a].atom_index = idx[a]; }
#define AIM_H5_MAG_COLUMN(name, field)                                                                         \
                            if (rc == AIM_OK) { if (mag_get_vec(gt, name, n, col)) { for (size_t a = 0; a < n; ++a) atoms_out[a].field = col[a]; } else rc = AIM_ERR_PARSE; }
                            AIM_H5_MAG_COLUMN("chi_current_moment_iso_local_au", chi_iso_local_au)
                            AIM_H5_MAG_COLUMN("chi_current_moment_iso_flux_au", chi_iso_flux_au)
                            AIM_H5_MAG_COLUMN("chi_current_moment_iso_total_au", chi_iso_total_au)
                            AIM_H5_MAG_COLUMN("chi_current_moment_zz_local_au", chi_zz_local_au)
                            AIM_H5_MAG_COLUMN("chi_current_moment_zz_flux_au", chi_zz_flux_au)
                            AIM_H5_MAG_COLUMN("chi_current_moment_zz_total_au", chi_zz_total_au)
                            AIM_H5_MAG_COLUMN("nmr_sigma_iso_ppm", nmr_sigma_iso_ppm)
                            AIM_H5_MAG_COLUMN("nmr_sigma_intra_basin_ppm", nmr_sigma_intra_basin_ppm)
                            AIM_H5_MAG_COLUMN("nmr_sigma_neighbor_flux_ppm", nmr_sigma_neighbor_flux_ppm)
#undef AIM_H5_MAG_COLUMN
                        }
                        if (rc == AIM_OK && basin_matrix_ppm_out) {
                            if (aim_h5_h5_link_exists(gt, "nmr_basin_matrix_ppm")) { if (!mag_get_vec(gt, "nmr_basin_matrix_ppm", n * n, basin_matrix_ppm_out)) rc = AIM_ERR_PARSE; }
                            else memset(basin_matrix_ppm_out, 0, n * n * sizeof(double));
                        }
                        if (rc == AIM_OK && report_out) {
                            memset(report_out, 0, sizeof(*report_out));
                            report_out->n_atoms = na;
                            if (aim_h5_h5_link_exists(gt, "chi_current_moment_iso_mol_au")) {
                                if (!aim_h5_h5_get_f64_scalar(gt, "chi_current_moment_iso_mol_au", &report_out->chi_iso_mol_au) ||
                                    !aim_h5_h5_get_f64_scalar(gt, "chi_current_moment_iso_keith_local_sum_au", &report_out->chi_iso_keith_local_sum_au) ||
                                    !aim_h5_h5_get_f64_scalar(gt, "chi_current_moment_iso_flux_corr_sum_au", &report_out->chi_iso_flux_corr_sum_au) ||
                                    !aim_h5_h5_get_f64_scalar(gt, "chi_current_moment_zz_mol_au", &report_out->chi_zz_mol_au) ||
                                    !aim_h5_h5_get_f64_scalar(gt, "chi_current_moment_zz_keith_local_sum_au", &report_out->chi_zz_keith_local_sum_au) ||
                                    !aim_h5_h5_get_f64_scalar(gt, "chi_current_moment_zz_flux_corr_sum_au", &report_out->chi_zz_flux_corr_sum_au) ||
                                    !aim_h5_h5_get_f64_scalar(gt, "keith_local_fraction", &report_out->keith_local_fraction) ||
                                    !aim_h5_h5_get_f64_scalar(gt, "closure_error_chi_current_moment", &report_out->closure_error_chi) ||
                                    !aim_h5_h5_get_f64_scalar(gt, "smallest_rotation_curvature_ha", &report_out->smallest_rotation_curvature_ha) ||
                                    !aim_h5_h5_get_i32_scalar(gt, "n_negative_rotation_curvatures", &report_out->n_negative_rotation_curvatures))
                                    rc = AIM_ERR_PARSE;
                            }
                        }
                        free(col); free(idx);
                    }
                }
                H5Gclose(gt);
            }
        }
        H5Gclose(g);
    }
    if (rc != AIM_OK) { free(file_xyz); file_xyz = NULL; }
    aim_h5_close_mol_handles(fid, mol, close_mol, gresp);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (rc == AIM_OK && wfn) {
        /* the response belongs to this wavefunction only if its basis, seen as the response code sees it, has the same AOs and c,
         * its nuclear coordinates match, and its density is the zero-order density of the response */
        aim_wfn *owned = NULL;
        const aim_wfn *view = NULL;
        int32_t brc = aim_rsp_recontract_wfx_basis_ext(wfn, 2, &owned, &view);
        const double c_wfn = aim_wfn_c_au(wfn);
        if (brc != AIM_OK || !view || view->nao != resp->nao || fabs(resp->c_au - c_wfn) > 1e-12 * c_wfn) {
            aim_wfn_destroy(owned);
            aim_error_detail_set("magnetic_response_basis_mismatch: the response belongs to another basis or speed of light");
            rc = AIM_ERR_RANGE;
        } else {
            double geom_defect = 0.0;
            if (n_nuc >= 0) {
                if (n_nuc != wfn->n_atoms) geom_defect = INFINITY;
                else if (file_xyz && wfn->atom_xyz)
                    for (size_t i = 0; i < (size_t)n_nuc * 3u; ++i) {
                        const double d = fabs(file_xyz[i] - wfn->atom_xyz[i]);
                        geom_defect = isfinite(d) ? fmax(geom_defect, d) : INFINITY;
                    }
            }
            double defect = INFINITY;
            if (view->dm1_ao) {
                defect = 0.0;
                for (size_t i = 0; i < (size_t)resp->nao * (size_t)resp->nao; ++i) {
                    const double d = fabs(resp->D0[i] - view->dm1_ao[i]);
                    defect = isfinite(d) ? fmax(defect, d) : INFINITY;
                }
            }
            aim_wfn_destroy(owned);
            if (!(geom_defect < 1e-7)) {
                aim_error_detail_set("magnetic_response_geometry_mismatch: nuclear geometry differs (%.2e bohr)", geom_defect);
                rc = AIM_ERR_RANGE;
            } else if (wfn->has_spin_1rdm && resp->two_spin_S >= 0 && wfn->spin_two_S >= 0 &&
                       resp->two_spin_S != wfn->spin_two_S) {
                aim_error_detail_set("magnetic_response_spin_mismatch: response has 2S=%d, wavefunction has 2S=%d",
                                     (int)resp->two_spin_S, (int)wfn->spin_two_S);
                rc = AIM_ERR_RANGE;
            } else if (!(defect < 1e-7)) {
                aim_error_detail_set("magnetic_response_state_mismatch: the response is not that of this wavefunction (density difference %.2e)", defect);
                rc = AIM_ERR_RANGE;
            }
        }
    }
    free(file_xyz);
    if (rc == AIM_OK && wfn) {
        aim_mag_response_destroy(wfn->mag_response);
        wfn->mag_response = resp;
        resp = NULL;
    }
    aim_mag_response_destroy(resp);
    return rc;
}

#else /* !AIM_HAVE_HDF5 */

int32_t aim_h5_write_magnetic_response(
    const char *h5_path, const aim_wfn *wfn, int32_t n_atoms, const aim_magnetic_atom_result *atoms,
    const double *basin_matrix_ppm, const aim_magnetic_response_report *report)
{
    (void)atoms; (void)basin_matrix_ppm; (void)report;
    if (!h5_path || !*h5_path || !wfn || n_atoms < 0) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_magnetic_response(
    const char *h5_path, aim_wfn *wfn, int32_t atoms_capacity, aim_magnetic_atom_result *atoms_out,
    double *basin_matrix_ppm_out, int32_t *n_atoms_out, aim_magnetic_response_report *report_out)
{
    (void)wfn; (void)atoms_out; (void)basin_matrix_ppm_out; (void)n_atoms_out; (void)report_out;
    if (!h5_path || !*h5_path || atoms_capacity < 0) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

#endif
