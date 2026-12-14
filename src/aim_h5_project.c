/*
 * aim_h5_project.c — aimh5 v1.0 /integrals, /approx_density, /aim & Project Drivers
 *
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#ifdef AIM_HAVE_HDF5

static int aimh5_set_integrals_header(
    hid_t gint, const char *basis_space, int32_t n_basis, const char *provider_opt, double core_energy_opt)
{
    int ok = aimh5_h5_replace_i32_scalar(gint, "has_integrals", 1) &&
             aimh5_h5_replace_str_scalar(gint, "basis_space", basis_space) &&
             aimh5_h5_replace_i32_scalar(gint, "n_basis", n_basis) &&
             aimh5_h5_replace_str_scalar(gint, "eri_notation", "chemist_pq_rs");
    if (ok && provider_opt && *provider_opt) {
        ok = aimh5_h5_replace_str_scalar(gint, "provider", provider_opt);
    }
    if (ok && isfinite(core_energy_opt)) {
        ok = aimh5_h5_replace_f64_scalar(gint, "core_energy_hartree", core_energy_opt);
    }
    return ok;
}

int32_t aim_h5_write_int1e(const char *h5_path, const aim_h5_int1e *ints1e)
{
    if (!h5_path || !*h5_path || !ints1e || !ints1e->basis_space || !*ints1e->basis_space ||
        ints1e->n_basis <= 0) {
        return AIM_ERR_ARG;
    }
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gint = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    gint = aimh5_open_mol_subgroup_rw_locked(h5_path, "integrals", &fid, &mol, &close_mol, &rc);
    if (gint < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    int ok = aimh5_set_integrals_header(
        gint, ints1e->basis_space, ints1e->n_basis, ints1e->provider, ints1e->core_energy_hartree);
    hid_t g1e = ok ? aimh5_h5_ensure_group(gint, "one_electron") : -1;
    if (g1e < 0) ok = 0;

    hsize_t d2[2] = {(hsize_t)ints1e->n_basis, (hsize_t)ints1e->n_basis};
    hsize_t d3_vec[3] = {3, (hsize_t)ints1e->n_basis, (hsize_t)ints1e->n_basis};
    hsize_t d3_quad[3] = {6, (hsize_t)ints1e->n_basis, (hsize_t)ints1e->n_basis};
    hsize_t d_org[1] = {3};
    if (ok && ints1e->overlap)            ok = aimh5_h5_replace_f64_arr(g1e, "overlap", 2, d2, ints1e->overlap);
    if (ok && ints1e->kinetic)            ok = aimh5_h5_replace_f64_arr(g1e, "kinetic", 2, d2, ints1e->kinetic);
    if (ok && ints1e->nuclear_attraction) ok = aimh5_h5_replace_f64_arr(g1e, "nuclear_attraction", 2, d2, ints1e->nuclear_attraction);
    if (ok && ints1e->ecp)                ok = aimh5_h5_replace_f64_arr(g1e, "ecp", 2, d2, ints1e->ecp);
    if (ok && ints1e->core_hamiltonian)   ok = aimh5_h5_replace_f64_arr(g1e, "core_hamiltonian", 2, d2, ints1e->core_hamiltonian);
    if (ok && ints1e->fock)               ok = aimh5_h5_replace_f64_arr(g1e, "fock", 2, d2, ints1e->fock);
    if (ok && ints1e->multipole_origin)   ok = aimh5_h5_replace_f64_arr(g1e, "multipole_origin_bohr", 1, d_org, ints1e->multipole_origin);
    if (ok && ints1e->dipole)             ok = aimh5_h5_replace_f64_arr(g1e, "dipole", 3, d3_vec, ints1e->dipole);
    if (ok && ints1e->quadrupole)         ok = aimh5_h5_replace_f64_arr(g1e, "quadrupole", 3, d3_quad, ints1e->quadrupole);

    if (g1e >= 0) H5Gclose(g1e);
    aimh5_close_mol_handles(fid, mol, close_mol, gint);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

int32_t aim_h5_read_core_energy(const char *h5_path, double *core_energy_out)
{
    if (!h5_path || !*h5_path || !core_energy_out) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t gint = aimh5_open_mol_subgroup_ro_locked(h5_path, "integrals", &fid, &mol, &close_mol, &open_rc);
    if (gint < 0 && fid < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    if (gint >= 0) {
        double val = 0.0;
        if (aimh5_h5_get_f64_scalar(gint, "core_energy_hartree", &val)) {
            *core_energy_out = val;
            rc = AIM_OK;
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, gint);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_int1e_matrix(
    const char *h5_path, const char *matrix_name,
    int32_t *n_comp_out, int32_t *n_row_out, int32_t *n_col_out, size_t capacity, double *out)
{
    if (!h5_path || !*h5_path || !matrix_name || !*matrix_name ||
        !n_comp_out || !n_row_out || !n_col_out) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t gint = aimh5_open_mol_subgroup_ro_locked(h5_path, "integrals", &fid, &mol, &close_mol, &open_rc);
    if (gint < 0 && fid < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    if (gint >= 0) {
        int is_rel = (strcmp(matrix_name, "overlap_large") == 0 ||
                      strcmp(matrix_name, "overlap_small") == 0 ||
                      strcmp(matrix_name, "linear_momentum_ls") == 0);
        hid_t gsub = aimh5_h5_group_open_opt(gint, is_rel ? "relativistic" : "one_electron");
        if (gsub < 0 && !is_rel) gsub = aimh5_h5_group_open_opt(gint, "relativistic");
        if (gsub >= 0) {
            int rk = 0;
            hsize_t dims[8] = {0};
            size_t tot = 0;
            if (aimh5_h5_get_dset_dims(gsub, matrix_name, &rk, dims, &tot) && (rk == 2 || rk == 3)) {
                int32_t nc = (rk == 2) ? 1 : (int32_t)dims[0];
                int32_t nr = (rk == 2) ? (int32_t)dims[0] : (int32_t)dims[1];
                int32_t nk = (rk == 2) ? (int32_t)dims[1] : (int32_t)dims[2];
                *n_comp_out = nc;
                *n_row_out = nr;
                *n_col_out = nk;
                if (!out) {
                    rc = AIM_OK;
                } else if (capacity < tot) {
                    rc = AIM_ERR_RANGE;
                } else {
                    double *tmp = aimh5_h5_read_f64_all(gsub, matrix_name, NULL, NULL, &tot);
                    if (tmp) {
                        memcpy(out, tmp, tot * sizeof(double));
                        free(tmp);
                        rc = AIM_OK;
                    } else {
                        rc = AIM_ERR_IO;
                    }
                }
            }
            H5Gclose(gsub);
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, gint);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_write_eri_coo(
    const char *h5_path, const char *basis_space, int32_t n_basis, int32_t symmetry_fold,
    double tau, aim_int n_nonzero, const int32_t *indices_pqrs_0based,
    const double *values_re, const double *values_im)
{
    if (!h5_path || !*h5_path || !basis_space || !*basis_space || n_basis <= 0 ||
        (symmetry_fold != 1 && symmetry_fold != 8) || n_nonzero < 0 || !isfinite(tau) || tau < 0.0 ||
        (n_nonzero > 0 && (!indices_pqrs_0based || !values_re))) {
        return AIM_ERR_ARG;
    }
    for (aim_int k = 0; k < n_nonzero; ++k) {
        for (int m = 0; m < 4; ++m) {
            int32_t idx = indices_pqrs_0based[4 * k + m];
            if (idx < 0 || idx >= n_basis) return AIM_ERR_RANGE;
        }
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gint = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    gint = aimh5_open_mol_subgroup_rw_locked(h5_path, "integrals", &fid, &mol, &close_mol, &rc);
    if (gint < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    int ok = aimh5_set_integrals_header(gint, basis_space, n_basis, NULL, NAN);
    aimh5_h5_delete_if_exists(gint, "two_electron");
    hid_t g2e = ok ? aimh5_h5_group_create(gint, "two_electron") : -1;
    if (g2e < 0) ok = 0;
    if (ok) {
        ok = aimh5_h5_put_str_scalar(g2e, "storage_mode", "sparse_coo") &&
             aimh5_h5_put_f64_scalar(g2e, "screening_threshold", tau) &&
             aimh5_h5_replace_i64_scalar(g2e, "n_nonzero", (int64_t)n_nonzero) &&
             aimh5_h5_put_i32_scalar(g2e, "symmetry_fold", symmetry_fold);
        if (ok && n_nonzero > 0) {
            hsize_t d_idx[2] = {(hsize_t)n_nonzero, 4};
            hsize_t d_val[1] = {(hsize_t)n_nonzero};
            ok = aimh5_h5_put_i32_arr(g2e, "indices", 2, d_idx, indices_pqrs_0based) &&
                 aimh5_h5_put_f64_arr(g2e, "values_re", 1, d_val, values_re);
            if (ok && values_im) {
                ok = aimh5_h5_put_f64_arr(g2e, "values_im", 1, d_val, values_im);
            }
        }
    }
    if (g2e >= 0) H5Gclose(g2e);
    aimh5_close_mol_handles(fid, mol, close_mol, gint);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

int32_t aim_h5_write_eri(
    const char *h5_path, const char *basis_space, int32_t n_basis, double tau,
    int32_t as_sparse_coo, const double *eri_dense_chemist)
{
    if (!h5_path || !*h5_path || !basis_space || !*basis_space ||
        n_basis <= 0 || !eri_dense_chemist || !isfinite(tau) || tau < 0.0) {
        return AIM_ERR_ARG;
    }
    size_t n = (size_t)n_basis;
    if (as_sparse_coo) {
        /* Emit canonical 8-fold symmetric unique COO entries where pq >= rs */
        size_t n_pairs = (n * (n + 1u)) / 2u;
        size_t max_uniq = (n_pairs * (n_pairs + 1u)) / 2u;
        int32_t *idx = (int32_t *)malloc((max_uniq > 0 ? max_uniq : 1u) * 4u * sizeof(int32_t));
        double  *val = (double *)malloc((max_uniq > 0 ? max_uniq : 1u) * sizeof(double));
        if (!idx || !val) {
            free(idx); free(val);
            return AIM_ERR_NOMEM;
        }
        aim_int nnz = 0;
        for (int32_t p = 0; p < n_basis; ++p) {
            for (int32_t q = 0; q <= p; ++q) {
                int32_t pq = (p * (p + 1)) / 2 + q;
                for (int32_t r = 0; r < n_basis; ++r) {
                    for (int32_t s = 0; s <= r; ++s) {
                        int32_t rs = (r * (r + 1)) / 2 + s;
                        if (pq < rs) continue;
                        size_t off = (((size_t)p * n + (size_t)q) * n + (size_t)r) * n + (size_t)s;
                        double v = eri_dense_chemist[off];
                        if (fabs(v) > tau) {
                            idx[4 * nnz + 0] = p;
                            idx[4 * nnz + 1] = q;
                            idx[4 * nnz + 2] = r;
                            idx[4 * nnz + 3] = s;
                            val[nnz] = v;
                            ++nnz;
                        }
                    }
                }
            }
        }
        int32_t rc = aim_h5_write_eri_coo(h5_path, basis_space, n_basis, 8, tau, nnz, idx, val, NULL);
        free(idx); free(val);
        return rc;
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gint = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    gint = aimh5_open_mol_subgroup_rw_locked(h5_path, "integrals", &fid, &mol, &close_mol, &rc);
    if (gint < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    int ok = aimh5_set_integrals_header(gint, basis_space, n_basis, NULL, NAN);
    aimh5_h5_delete_if_exists(gint, "two_electron");
    hid_t g2e = ok ? aimh5_h5_group_create(gint, "two_electron") : -1;
    if (g2e < 0) ok = 0;
    if (ok) {
        hsize_t d4[4] = {(hsize_t)n_basis, (hsize_t)n_basis, (hsize_t)n_basis, (hsize_t)n_basis};
        ok = aimh5_h5_put_str_scalar(g2e, "storage_mode", "dense") &&
             aimh5_h5_put_f64_scalar(g2e, "screening_threshold", tau) &&
             aimh5_h5_put_f64_arr(g2e, "eri_re", 4, d4, eri_dense_chemist);
    }
    if (g2e >= 0) H5Gclose(g2e);
    aimh5_close_mol_handles(fid, mol, close_mol, gint);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

int32_t aim_h5_write_cholesky_df(
    const char *h5_path, const char *basis_space, int32_t n_basis, int32_t n_fit,
    double max_residual, const double *factors_re)
{
    if (!h5_path || !*h5_path || !basis_space || !*basis_space ||
        n_basis <= 0 || n_fit <= 0 || !isfinite(max_residual) || !factors_re) {
        return AIM_ERR_ARG;
    }
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gint = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    gint = aimh5_open_mol_subgroup_rw_locked(h5_path, "integrals", &fid, &mol, &close_mol, &rc);
    if (gint < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    int ok = aimh5_set_integrals_header(gint, basis_space, n_basis, NULL, NAN);
    aimh5_h5_delete_if_exists(gint, "two_electron");
    hid_t g2e = ok ? aimh5_h5_group_create(gint, "two_electron") : -1;
    if (g2e < 0) ok = 0;
    if (ok) {
        hsize_t df[3] = {(hsize_t)n_fit, (hsize_t)n_basis, (hsize_t)n_basis};
        ok = aimh5_h5_put_str_scalar(g2e, "storage_mode", "cholesky_df") &&
             aimh5_h5_put_i32_scalar(g2e, "n_fit", n_fit) &&
             aimh5_h5_put_f64_scalar(g2e, "max_residual", max_residual) &&
             aimh5_h5_put_f64_arr(g2e, "factors_re", 3, df, factors_re);
    }
    if (g2e >= 0) H5Gclose(g2e);
    aimh5_close_mol_handles(fid, mol, close_mol, gint);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

static void aimh5_set_eri_8fold(
    double *eri, size_t n, int32_t p, int32_t q, int32_t r, int32_t s, double val)
{
    size_t sp = (size_t)p, sq = (size_t)q, sr = (size_t)r, ss = (size_t)s;
    eri[((sp * n + sq) * n + sr) * n + ss] = val;
    eri[((sq * n + sp) * n + sr) * n + ss] = val;
    eri[((sp * n + sq) * n + ss) * n + sr] = val;
    eri[((sq * n + sp) * n + ss) * n + sr] = val;
    eri[((sr * n + ss) * n + sp) * n + sq] = val;
    eri[((ss * n + sr) * n + sp) * n + sq] = val;
    eri[((sr * n + ss) * n + sq) * n + sp] = val;
    eri[((ss * n + sr) * n + sq) * n + sp] = val;
}

int32_t aim_h5_read_eri_dense(
    const char *h5_path, int32_t *n_basis_out, size_t capacity, double *eri_out)
{
    if (!h5_path || !*h5_path || !n_basis_out) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t gint = aimh5_open_mol_subgroup_ro_locked(h5_path, "integrals", &fid, &mol, &close_mol, &open_rc);
    if (gint < 0 && fid < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    if (gint >= 0) {
        int32_t n_basis = 0;
        if (aimh5_h5_get_i32_scalar(gint, "n_basis", &n_basis) && n_basis > 0) {
            hid_t g2e = aimh5_h5_group_open_opt(gint, "two_electron");
            if (g2e >= 0) {
                char mode[32] = {0};
                if (aimh5_h5_get_str_scalar(g2e, "storage_mode", mode, sizeof(mode)) &&
                    strcmp(mode, "none") != 0) {
                    size_t un = (size_t)n_basis;
                    size_t n4 = un * un * un * un;
                    *n_basis_out = n_basis;
                    if (!eri_out) {
                        rc = AIM_OK;
                    } else if (capacity < n4) {
                        rc = AIM_ERR_RANGE;
                    } else if (strcmp(mode, "dense") == 0) {
                        size_t nr = 0;
                        double *buf = aimh5_h5_read_f64_all(g2e, "eri_re", NULL, NULL, &nr);
                        if (buf && nr == n4) {
                            memcpy(eri_out, buf, n4 * sizeof(double));
                            rc = AIM_OK;
                        } else {
                            rc = AIM_ERR_PARSE;
                        }
                        free(buf);
                    } else if (strcmp(mode, "sparse_coo") == 0) {
                        int64_t nnz = 0;
                        int32_t fold = 1;
                        if (!aimh5_h5_get_i64_scalar(g2e, "n_nonzero", &nnz)) {
                            int32_t nnz32 = 0;
                            if (aimh5_h5_get_i32_scalar(g2e, "n_nonzero", &nnz32)) nnz = nnz32;
                            else nnz = -1;
                        }
                        (void)aimh5_h5_get_i32_scalar(g2e, "symmetry_fold", &fold);
                        if (nnz < 0 || (fold != 1 && fold != 8)) {
                            rc = AIM_ERR_PARSE;
                        } else if (nnz == 0) {
                            memset(eri_out, 0, n4 * sizeof(double));
                            rc = AIM_OK;
                        } else {
                            size_t ni = 0, nv = 0;
                            int32_t *idx = aimh5_h5_read_i32_all(g2e, "indices", NULL, NULL, &ni);
                            double *val = aimh5_h5_read_f64_all(g2e, "values_re", NULL, NULL, &nv);
                            if (idx && val && ni == (size_t)nnz * 4u && nv == (size_t)nnz) {
                                memset(eri_out, 0, n4 * sizeof(double));
                                rc = AIM_OK;
                                for (int64_t k = 0; k < nnz; ++k) {
                                    int32_t p = idx[4 * k + 0], q = idx[4 * k + 1];
                                    int32_t r = idx[4 * k + 2], s = idx[4 * k + 3];
                                    if (p < 0 || p >= n_basis || q < 0 || q >= n_basis ||
                                        r < 0 || r >= n_basis || s < 0 || s >= n_basis) {
                                        rc = AIM_ERR_PARSE;
                                        break;
                                    }
                                    if (fold == 8) {
                                        aimh5_set_eri_8fold(eri_out, un, p, q, r, s, val[k]);
                                    } else {
                                        eri_out[((((size_t)p * un + (size_t)q) * un + (size_t)r) * un + (size_t)s)] = val[k];
                                    }
                                }
                            } else {
                                rc = AIM_ERR_PARSE;
                            }
                            free(idx); free(val);
                        }
                    } else if (strcmp(mode, "cholesky_df") == 0) {
                        int32_t n_fit = 0;
                        size_t nf = 0;
                        double *B = aimh5_h5_read_f64_all(g2e, "factors_re", NULL, NULL, &nf);
                        if (aimh5_h5_get_i32_scalar(g2e, "n_fit", &n_fit) && n_fit > 0 && B &&
                            nf == (size_t)n_fit * un * un) {
                            memset(eri_out, 0, n4 * sizeof(double));
                            size_t n2 = un * un;
                            for (size_t pq = 0; pq < n2; ++pq) {
                                for (size_t rs = 0; rs < n2; ++rs) {
                                    double sum = 0.0;
                                    for (int32_t Q = 0; Q < n_fit; ++Q) {
                                        sum += B[(size_t)Q * n2 + pq] * B[(size_t)Q * n2 + rs];
                                    }
                                    eri_out[pq * n2 + rs] = sum;
                                }
                            }
                            rc = AIM_OK;
                        } else {
                            rc = AIM_ERR_PARSE;
                        }
                        free(B);
                    }
                }
                H5Gclose(g2e);
            }
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, gint);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_write_aom(
    const char *h5_path, const char *basis_space, int32_t n_basins, int32_t n_orb,
    const double *aom_re, const double *aom_im)
{
    if (!h5_path || !*h5_path || !basis_space || !*basis_space ||
        n_basins <= 0 || n_orb <= 0 || !aom_re) {
        return AIM_ERR_ARG;
    }
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gint = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    gint = aimh5_open_mol_subgroup_rw_locked(h5_path, "integrals", &fid, &mol, &close_mol, &rc);
    if (gint < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    aimh5_h5_delete_if_exists(gint, "atomic_overlap");
    hid_t gaom = aimh5_h5_group_create(gint, "atomic_overlap");
    int ok = (gaom >= 0);
    if (ok) {
        hsize_t da[3] = {(hsize_t)n_basins, (hsize_t)n_orb, (hsize_t)n_orb};
        ok = aimh5_h5_replace_i32_scalar(gint, "has_integrals", 1) &&
             aimh5_h5_put_str_scalar(gaom, "basis_space", basis_space) &&
             aimh5_h5_put_i32_scalar(gaom, "n_basins", n_basins) &&
             aimh5_h5_put_i32_scalar(gaom, "n_orb", n_orb) &&
             aimh5_h5_put_f64_arr(gaom, "aom_re", 3, da, aom_re);
        if (ok && aom_im) {
            ok = aimh5_h5_put_f64_arr(gaom, "aom_im", 3, da, aom_im);
        }
    }
    if (gaom >= 0) H5Gclose(gaom);
    aimh5_close_mol_handles(fid, mol, close_mol, gint);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

int32_t aim_h5_read_aom(
    const char *h5_path, int32_t *n_basins_out, int32_t *n_orb_out, int32_t *has_im_out,
    size_t capacity, double *aom_re_out, double *aom_im_out)
{
    if (!h5_path || !*h5_path || !n_basins_out || !n_orb_out) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t gint = aimh5_open_mol_subgroup_ro_locked(h5_path, "integrals", &fid, &mol, &close_mol, &open_rc);
    if (gint < 0 && fid < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    if (gint >= 0) {
        hid_t gaom = aimh5_h5_group_open_opt(gint, "atomic_overlap");
        if (gaom >= 0) {
            int32_t nb = 0, no = 0;
            if (aimh5_h5_get_i32_scalar(gaom, "n_basins", &nb) && nb > 0 &&
                aimh5_h5_get_i32_scalar(gaom, "n_orb", &no) && no > 0) {
                int has_im = aimh5_h5_link_exists(gaom, "aom_im") ? 1 : 0;
                size_t need = (size_t)nb * (size_t)no * (size_t)no;
                *n_basins_out = nb;
                *n_orb_out = no;
                if (has_im_out) *has_im_out = has_im;
                if (!aom_re_out && !aom_im_out) {
                    rc = AIM_OK;
                } else if (capacity < need) {
                    rc = AIM_ERR_RANGE;
                } else {
                    size_t nre = 0, nim = 0;
                    double *re = aom_re_out ? aimh5_h5_read_f64_all(gaom, "aom_re", NULL, NULL, &nre) : NULL;
                    double *im = (aom_im_out && has_im) ? aimh5_h5_read_f64_all(gaom, "aom_im", NULL, NULL, &nim) : NULL;
                    rc = AIM_OK;
                    if (aom_re_out) {
                        if (re && nre == need) memcpy(aom_re_out, re, need * sizeof(double));
                        else rc = AIM_ERR_PARSE;
                    }
                    if (rc == AIM_OK && aom_im_out) {
                        if (has_im) {
                            if (im && nim == need) memcpy(aom_im_out, im, need * sizeof(double));
                            else rc = AIM_ERR_PARSE;
                        } else {
                            memset(aom_im_out, 0, need * sizeof(double));
                        }
                    }
                    free(re); free(im);
                }
            }
            H5Gclose(gaom);
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, gint);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_populate_md_integrals(
    aim_ctx *ctx, const aim_wfn *wfn, const char *h5_path,
    int32_t include_2e, int32_t as_sparse_coo, double tau)
{
    if (!wfn || !h5_path || !*h5_path || !isfinite(tau) || tau < 0.0) return AIM_ERR_ARG;
    int32_t nao = wfn->nao;
    int32_t nat = wfn->n_atoms;
    if (nao <= 0 || nat <= 0) return AIM_ERR_ARG;

    double vnn = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        for (int32_t b = a + 1; b < nat; ++b) {
            double dx = wfn->atom_xyz[3 * a + 0] - wfn->atom_xyz[3 * b + 0];
            double dy = wfn->atom_xyz[3 * a + 1] - wfn->atom_xyz[3 * b + 1];
            double dz = wfn->atom_xyz[3 * a + 2] - wfn->atom_xyz[3 * b + 2];
            double r = sqrt(dx * dx + dy * dy + dz * dz);
            if (!(r > 1e-12)) return AIM_ERR_RANGE;
            vnn += (wfn->atomic_Z[a] * wfn->atomic_Z[b]) / r;
        }
    }

    size_t n2 = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(n2, sizeof(double));
    double *T = (double *)calloc(n2, sizeof(double));
    double *V = (double *)calloc(n2, sizeof(double));
    double *H = (double *)calloc(n2, sizeof(double));
    if (!S || !T || !V || !H) {
        free(S); free(T); free(V); free(H);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_md_int1e(wfn, S, T, V);
    const char *bspace = (wfn->cart == 1 && wfn->ao_term_off && wfn->ao_term_off[nao] == nao)
                             ? "unrolled_primitives"
                             : "contracted_ao";
    if (rc == AIM_OK) {
        for (size_t k = 0; k < n2; ++k) H[k] = T[k] + V[k];
        aim_h5_int1e i1;
        memset(&i1, 0, sizeof(i1));
        i1.basis_space = bspace;
        i1.provider = "libaim";
        i1.n_basis = nao;
        i1.core_energy_hartree = vnn;
        i1.overlap = S;
        i1.kinetic = T;
        i1.nuclear_attraction = V;
        i1.core_hamiltonian = H;
        rc = aim_h5_write_int1e(h5_path, &i1);
    }
    free(S); free(T); free(V); free(H);
    if (rc != AIM_OK || !include_2e) return rc;

    if ((uint64_t)nao > 128u) return AIM_ERR_RANGE;
    size_t n4 = n2 * n2;
    double *eri = (double *)calloc(n4, sizeof(double));
    if (!eri) return AIM_ERR_NOMEM;
    rc = aim_md_int2e_full(ctx, wfn, eri);
    if (rc == AIM_OK) {
        rc = aim_h5_write_eri(h5_path, bspace, nao, tau, as_sparse_coo, eri);
    }
    free(eri);
    return rc;
}


int32_t aim_h5_write_topology(
    const char *h5_path, int32_t n_cps, const aim_cp *cps, const aim_cp_search_report *report_opt)
{
    if (!h5_path || !*h5_path || n_cps < 0 || (n_cps > 0 && !cps)) return AIM_ERR_ARG;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aimh5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    aimh5_h5_delete_if_exists(g_aim, "topology");
    hid_t gtop = aimh5_h5_group_create(g_aim, "topology");
    int ok = (gtop >= 0) && aimh5_h5_replace_i32_scalar(g_aim, "has_topology", 1) &&
             aimh5_h5_replace_i32_scalar(gtop, "n_cps", n_cps);

    if (ok && n_cps > 0) {
        size_t n = (size_t)n_cps;
        double *xyz = (double *)malloc(3 * n * sizeof(double));
        double *rho = (double *)malloc(n * sizeof(double));
        double *gn = (double *)malloc(n * sizeof(double));
        double *he = (double *)malloc(3 * n * sizeof(double));
        double *lap = (double *)malloc(n * sizeof(double));
        double *kr = (double *)malloc(n * sizeof(double));
        int32_t *rk = (int32_t *)malloc(n * sizeof(int32_t));
        int32_t *sig = (int32_t *)malloc(n * sizeof(int32_t));
        int32_t *tp = (int32_t *)malloc(n * sizeof(int32_t));
        int32_t *lt = (int32_t *)malloc(n * sizeof(int32_t));
        if (!xyz || !rho || !gn || !he || !lap || !kr || !rk || !sig || !tp || !lt) {
            ok = 0;
            rc = AIM_ERR_NOMEM;
        } else {
            for (size_t i = 0; i < n; ++i) {
                for (int c = 0; c < 3; ++c) {
                    xyz[3 * i + (size_t)c] = cps[i].xyz[c];
                    he[3 * i + (size_t)c] = cps[i].hess_eig[c];
                }
                rho[i] = cps[i].rho;
                gn[i] = cps[i].grad_norm;
                lap[i] = cps[i].laplacian;
                kr[i] = cps[i].krawczyk_radius;
                rk[i] = cps[i].rank;
                sig[i] = cps[i].signature;
                tp[i] = cps[i].type;
                lt[i] = cps[i].local_test_passed;
            }
            hsize_t d1[1] = {(hsize_t)n};
            hsize_t d2[2] = {(hsize_t)n, 3};
            ok = aimh5_h5_replace_f64_arr(gtop, "xyz", 2, d2, xyz) &&
                 aimh5_h5_replace_f64_arr(gtop, "rho", 1, d1, rho) &&
                 aimh5_h5_replace_f64_arr(gtop, "grad_norm", 1, d1, gn) &&
                 aimh5_h5_replace_f64_arr(gtop, "hess_eig", 2, d2, he) &&
                 aimh5_h5_replace_f64_arr(gtop, "laplacian", 1, d1, lap) &&
                 aimh5_h5_replace_f64_arr(gtop, "krawczyk_radius", 1, d1, kr) &&
                 aimh5_h5_replace_i32_arr(gtop, "rank", 1, d1, rk) &&
                 aimh5_h5_replace_i32_arr(gtop, "signature", 1, d1, sig) &&
                 aimh5_h5_replace_i32_arr(gtop, "type", 1, d1, tp) &&
                 aimh5_h5_replace_i32_arr(gtop, "local_test_passed", 1, d1, lt);
        }
        free(xyz); free(rho); free(gn); free(he); free(lap); free(kr);
        free(rk); free(sig); free(tp); free(lt);
    }

    if (ok && report_opt) {
        hsize_t d4[1] = {4};
        ok = aimh5_h5_replace_i32_scalar(gtop, "report_present", 1) &&
             aimh5_h5_replace_i32_scalar(gtop, "status_flags", report_opt->status_flags) &&
             aimh5_h5_replace_i32_scalar(gtop, "n_found", report_opt->n_found) &&
             aimh5_h5_replace_i32_scalar(gtop, "n_written", report_opt->n_written) &&
             aimh5_h5_replace_i32_arr(gtop, "counts_nbrc", 1, d4, report_opt->counts_nbrc) &&
             aimh5_h5_replace_i32_scalar(gtop, "poincare_hopf_euler", report_opt->euler) &&
             aimh5_h5_replace_i32_scalar(gtop, "n_degenerate", report_opt->n_degenerate) &&
             aimh5_h5_replace_i32_scalar(gtop, "n_local_test_failed", report_opt->n_local_test_failed) &&
             aimh5_h5_replace_i32_scalar(gtop, "rounds", report_opt->rounds) &&
             aimh5_h5_replace_i32_scalar(gtop, "n_new_last_round", report_opt->n_new_last_round) &&
             aimh5_h5_replace_i32_scalar(gtop, "source_status", report_opt->source_status) &&
             aimh5_h5_replace_i64_scalar(gtop, "n_seeds", report_opt->n_seeds) &&
             aimh5_h5_replace_i64_scalar(gtop, "n_unconverged", report_opt->n_unconverged) &&
             aimh5_h5_replace_i64_scalar(gtop, "n_left_region", report_opt->n_left_region) &&
             aimh5_h5_replace_i64_scalar(gtop, "n_below_floor", report_opt->n_below_floor);
    } else if (ok) {
        int32_t nbrc[4] = {0, 0, 0, 0};
        for (int32_t i = 0; i < n_cps; ++i) {
            if (cps[i].signature == -3) nbrc[0]++;
            else if (cps[i].signature == -1) nbrc[1]++;
            else if (cps[i].signature == 1) nbrc[2]++;
            else if (cps[i].signature == 3) nbrc[3]++;
        }
        hsize_t d4[1] = {4};
        ok = aimh5_h5_replace_i32_scalar(gtop, "report_present", 0) &&
             aimh5_h5_replace_i32_arr(gtop, "counts_nbrc", 1, d4, nbrc) &&
             aimh5_h5_replace_i32_scalar(gtop, "poincare_hopf_euler", nbrc[0] - nbrc[1] + nbrc[2] - nbrc[3]);
    }

    if (gtop >= 0) H5Gclose(gtop);
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    return rc;
}

int32_t aim_h5_read_topology(
    const char *h5_path, int32_t *n_cps_out, int32_t max_cps, aim_cp *cps_out,
    aim_cp_search_report *report_out)
{
    if (!h5_path || !*h5_path || !n_cps_out || (cps_out && max_cps < 0)) return AIM_ERR_ARG;
    *n_cps_out = 0;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aimh5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim < 0 && fid < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t gtop = (g_aim >= 0) ? aimh5_h5_group_open_opt(g_aim, "topology") : -1;
    if (gtop >= 0) {
        int32_t n_cps = 0;
        if (!aimh5_h5_get_i32_scalar(gtop, "n_cps", &n_cps) || n_cps < 0) {
            rc = AIM_ERR_PARSE;
        } else {
            *n_cps_out = n_cps;
            rc = AIM_OK;
            if (report_out) {
                memset(report_out, 0, sizeof(*report_out));
                int32_t rep_pres = 0;
                (void)aimh5_h5_get_i32_scalar(gtop, "report_present", &rep_pres);
                (void)aimh5_h5_get_i32_scalar(gtop, "poincare_hopf_euler", &report_out->euler);
                size_t nc = 0;
                int32_t *nb = aimh5_h5_read_i32_all(gtop, "counts_nbrc", NULL, NULL, &nc);
                if (nb && nc >= 4) {
                    for (int k = 0; k < 4; ++k) report_out->counts_nbrc[k] = nb[k];
                }
                free(nb);
                if (rep_pres) {
                    (void)aimh5_h5_get_i32_scalar(gtop, "status_flags", &report_out->status_flags);
                    (void)aimh5_h5_get_i32_scalar(gtop, "n_found", &report_out->n_found);
                    (void)aimh5_h5_get_i32_scalar(gtop, "n_written", &report_out->n_written);
                    (void)aimh5_h5_get_i32_scalar(gtop, "n_degenerate", &report_out->n_degenerate);
                    (void)aimh5_h5_get_i32_scalar(gtop, "n_local_test_failed", &report_out->n_local_test_failed);
                    (void)aimh5_h5_get_i32_scalar(gtop, "rounds", &report_out->rounds);
                    (void)aimh5_h5_get_i32_scalar(gtop, "n_new_last_round", &report_out->n_new_last_round);
                    (void)aimh5_h5_get_i32_scalar(gtop, "source_status", &report_out->source_status);
                    (void)aimh5_h5_get_i64_scalar(gtop, "n_seeds", &report_out->n_seeds);
                    (void)aimh5_h5_get_i64_scalar(gtop, "n_unconverged", &report_out->n_unconverged);
                    (void)aimh5_h5_get_i64_scalar(gtop, "n_left_region", &report_out->n_left_region);
                    (void)aimh5_h5_get_i64_scalar(gtop, "n_below_floor", &report_out->n_below_floor);
                } else {
                    report_out->n_found = n_cps;
                    report_out->n_written = n_cps;
                }
            }
            if (cps_out && n_cps > 0) {
                if (max_cps < n_cps) {
                    rc = AIM_ERR_RANGE;
                } else {
                    size_t n_xyz = 0, n_rho = 0, n_gn = 0, n_he = 0, n_lap = 0, n_kr = 0;
                    size_t n_rk = 0, n_sig = 0, n_tp = 0, n_lt = 0;
                    double *xyz = aimh5_h5_read_f64_all(gtop, "xyz", NULL, NULL, &n_xyz);
                    double *rho = aimh5_h5_read_f64_all(gtop, "rho", NULL, NULL, &n_rho);
                    double *gn = aimh5_h5_read_f64_all(gtop, "grad_norm", NULL, NULL, &n_gn);
                    double *he = aimh5_h5_read_f64_all(gtop, "hess_eig", NULL, NULL, &n_he);
                    double *lap = aimh5_h5_read_f64_all(gtop, "laplacian", NULL, NULL, &n_lap);
                    double *kr = aimh5_h5_read_f64_all(gtop, "krawczyk_radius", NULL, NULL, &n_kr);
                    int32_t *rk = aimh5_h5_read_i32_all(gtop, "rank", NULL, NULL, &n_rk);
                    int32_t *sig = aimh5_h5_read_i32_all(gtop, "signature", NULL, NULL, &n_sig);
                    int32_t *tp = aimh5_h5_read_i32_all(gtop, "type", NULL, NULL, &n_tp);
                    int32_t *lt = aimh5_h5_read_i32_all(gtop, "local_test_passed", NULL, NULL, &n_lt);
                    size_t n = (size_t)n_cps;
                    if (!xyz || !rho || !gn || !he || !lap || !kr || !rk || !sig || !tp || !lt ||
                        n_xyz != 3 * n || n_rho != n || n_gn != n || n_he != 3 * n || n_lap != n ||
                        n_kr != n || n_rk != n || n_sig != n || n_tp != n || n_lt != n) {
                        rc = AIM_ERR_PARSE;
                    } else {
                        for (size_t i = 0; i < n; ++i) {
                            memset(&cps_out[i], 0, sizeof(cps_out[i]));
                            for (int c = 0; c < 3; ++c) {
                                cps_out[i].xyz[c] = xyz[3 * i + (size_t)c];
                                cps_out[i].hess_eig[c] = he[3 * i + (size_t)c];
                            }
                            cps_out[i].rho = rho[i];
                            cps_out[i].grad_norm = gn[i];
                            cps_out[i].laplacian = lap[i];
                            cps_out[i].krawczyk_radius = kr[i];
                            cps_out[i].rank = rk[i];
                            cps_out[i].signature = sig[i];
                            cps_out[i].type = tp[i];
                            cps_out[i].local_test_passed = lt[i];
                        }
                    }
                    free(xyz); free(rho); free(gn); free(he); free(lap); free(kr);
                    free(rk); free(sig); free(tp); free(lt);
                }
            }
        }
        H5Gclose(gtop);
    }
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_write_basins(
    const char *h5_path, int32_t n_atoms, const aim_atom_result *atoms,
    const aim_basin_error *errors_opt, int32_t has_iqa)
{
    if (!h5_path || !*h5_path || n_atoms <= 0 || !atoms) return AIM_ERR_ARG;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aimh5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    aimh5_h5_delete_if_exists(g_aim, "basins");
    hid_t gbas = aimh5_h5_group_create(g_aim, "basins");
    int32_t iqa_flag = has_iqa ? 1 : 0;
    int ok = (gbas >= 0) &&
             aimh5_h5_replace_i32_scalar(g_aim, "has_basins", 1) &&
             aimh5_h5_replace_i32_scalar(g_aim, "has_iqa", iqa_flag) &&
             aimh5_h5_replace_i32_scalar(gbas, "n_atoms", n_atoms) &&
             aimh5_h5_replace_i32_scalar(gbas, "has_iqa", iqa_flag) &&
             aimh5_h5_replace_i32_scalar(gbas, "errors_present", errors_opt ? 1 : 0);

    size_t n = (size_t)n_atoms;
    int32_t *aidx = (int32_t *)malloc(n * sizeof(int32_t));
    double *nz = (double *)malloc(n * sizeof(double));
    double *ctr = (double *)malloc(3 * n * sizeof(double));
    double *N = (double *)malloc(n * sizeof(double));
    double *q = (double *)malloc(n * sizeof(double));
    double *dip = (double *)malloc(3 * n * sizeof(double));
    double *vol = (double *)malloc(n * sizeof(double));
    double *G = (double *)malloc(n * sizeof(double));
    double *K = (double *)malloc(n * sizeof(double));
    double *L = (double *)malloc(n * sizeof(double));
    double *Ev = (double *)malloc(n * sizeof(double));
    double *Vi = (double *)malloc(n * sizeof(double));
    double *Ei = (double *)malloc(n * sizeof(double));
    double *dVs = (double *)malloc(n * sizeof(double));
    double *lam = (double *)malloc(n * sizeof(double));
    if (!aidx || !nz || !ctr || !N || !q || !dip || !vol || !G || !K || !L || !Ev || !Vi || !Ei || !dVs || !lam) {
        ok = 0;
        rc = AIM_ERR_NOMEM;
    } else if (ok) {
        for (size_t i = 0; i < n; ++i) {
            aidx[i] = atoms[i].atom_index;
            nz[i] = atoms[i].nuclear_charge;
            for (int c = 0; c < 3; ++c) {
                ctr[3 * i + (size_t)c] = atoms[i].center[c];
                dip[3 * i + (size_t)c] = atoms[i].dipole[c];
            }
            N[i] = atoms[i].N;
            q[i] = atoms[i].q;
            vol[i] = atoms[i].volume;
            G[i] = atoms[i].G;
            K[i] = atoms[i].K;
            L[i] = atoms[i].L;
            Ev[i] = atoms[i].E_virial;
            Vi[i] = atoms[i].V_IQA;
            Ei[i] = atoms[i].E_IQA;
            dVs[i] = atoms[i].dV_surf;
            lam[i] = atoms[i].lambda_loc;
        }
        hsize_t d1[1] = {(hsize_t)n};
        hsize_t d2[2] = {(hsize_t)n, 3};
        ok = aimh5_h5_replace_i32_arr(gbas, "atom_index", 1, d1, aidx) &&
             aimh5_h5_replace_f64_arr(gbas, "nuclear_charge", 1, d1, nz) &&
             aimh5_h5_replace_f64_arr(gbas, "center", 2, d2, ctr) &&
             aimh5_h5_replace_f64_arr(gbas, "N", 1, d1, N) &&
             aimh5_h5_replace_f64_arr(gbas, "q", 1, d1, q) &&
             aimh5_h5_replace_f64_arr(gbas, "dipole", 2, d2, dip) &&
             aimh5_h5_replace_f64_arr(gbas, "volume", 1, d1, vol) &&
             aimh5_h5_replace_f64_arr(gbas, "G", 1, d1, G) &&
             aimh5_h5_replace_f64_arr(gbas, "K", 1, d1, K) &&
             aimh5_h5_replace_f64_arr(gbas, "L", 1, d1, L) &&
             aimh5_h5_replace_f64_arr(gbas, "E_virial", 1, d1, Ev) &&
             aimh5_h5_replace_f64_arr(gbas, "V_IQA", 1, d1, Vi) &&
             aimh5_h5_replace_f64_arr(gbas, "E_IQA", 1, d1, Ei) &&
             aimh5_h5_replace_f64_arr(gbas, "dV_surf", 1, d1, dVs) &&
             aimh5_h5_replace_f64_arr(gbas, "lambda_loc", 1, d1, lam);
    }
    free(aidx); free(nz); free(ctr); free(N); free(q); free(dip); free(vol);
    free(G); free(K); free(L); free(Ev); free(Vi); free(Ei); free(dVs); free(lam);

    if (ok && errors_opt) {
        double *eN = (double *)malloc(n * sizeof(double));
        double *eL = (double *)malloc(n * sizeof(double));
        int64_t *npt = (int64_t *)malloc(n * sizeof(int64_t));
        int32_t *nun = (int32_t *)malloc(n * sizeof(int32_t));
        if (!eN || !eL || !npt || !nun) {
            ok = 0;
            rc = AIM_ERR_NOMEM;
        } else {
            for (size_t i = 0; i < n; ++i) {
                eN[i] = errors_opt[i].radial_error_N;
                eL[i] = errors_opt[i].radial_error_L;
                npt[i] = errors_opt[i].n_points;
                nun[i] = errors_opt[i].n_unconverged_panels;
            }
            hsize_t d1[1] = {(hsize_t)n};
            ok = aimh5_h5_replace_f64_arr(gbas, "radial_error_N", 1, d1, eN) &&
                 aimh5_h5_replace_f64_arr(gbas, "radial_error_L", 1, d1, eL) &&
                 aimh5_h5_replace_i64_arr(gbas, "n_points", 1, d1, npt) &&
                 aimh5_h5_replace_i32_arr(gbas, "n_unconverged_panels", 1, d1, nun);
        }
        free(eN); free(eL); free(npt); free(nun);
    }

    if (gbas >= 0) H5Gclose(gbas);
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    return rc;
}

int32_t aim_h5_read_basins(
    const char *h5_path, int32_t *n_atoms_out, int32_t *has_iqa_out, int32_t max_atoms,
    aim_atom_result *atoms_out, aim_basin_error *errors_out)
{
    if (!h5_path || !*h5_path || !n_atoms_out || (atoms_out && max_atoms < 0)) return AIM_ERR_ARG;
    *n_atoms_out = 0;
    if (has_iqa_out) *has_iqa_out = 0;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aimh5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim < 0 && fid < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t gbas = (g_aim >= 0) ? aimh5_h5_group_open_opt(g_aim, "basins") : -1;
    if (gbas >= 0) {
        int32_t nat = 0, hiqa = 0, epres = 0;
        if (!aimh5_h5_get_i32_scalar(gbas, "n_atoms", &nat) || nat <= 0) {
            rc = AIM_ERR_PARSE;
        } else {
            (void)aimh5_h5_get_i32_scalar(gbas, "has_iqa", &hiqa);
            (void)aimh5_h5_get_i32_scalar(gbas, "errors_present", &epres);
            *n_atoms_out = nat;
            if (has_iqa_out) *has_iqa_out = hiqa ? 1 : 0;
            rc = AIM_OK;
            if (atoms_out) {
                if (max_atoms < nat) {
                    rc = AIM_ERR_RANGE;
                } else {
                    size_t n = (size_t)nat;
                    size_t n_ai = 0, n_nz = 0, n_ctr = 0, n_N = 0, n_q = 0, n_dip = 0, n_vol = 0;
                    size_t n_G = 0, n_K = 0, n_L = 0, n_Ev = 0, n_Vi = 0, n_Ei = 0, n_dV = 0, n_lam = 0;
                    int32_t *aidx = aimh5_h5_read_i32_all(gbas, "atom_index", NULL, NULL, &n_ai);
                    double *nz = aimh5_h5_read_f64_all(gbas, "nuclear_charge", NULL, NULL, &n_nz);
                    double *ctr = aimh5_h5_read_f64_all(gbas, "center", NULL, NULL, &n_ctr);
                    double *N = aimh5_h5_read_f64_all(gbas, "N", NULL, NULL, &n_N);
                    double *q = aimh5_h5_read_f64_all(gbas, "q", NULL, NULL, &n_q);
                    double *dip = aimh5_h5_read_f64_all(gbas, "dipole", NULL, NULL, &n_dip);
                    double *vol = aimh5_h5_read_f64_all(gbas, "volume", NULL, NULL, &n_vol);
                    double *G = aimh5_h5_read_f64_all(gbas, "G", NULL, NULL, &n_G);
                    double *K = aimh5_h5_read_f64_all(gbas, "K", NULL, NULL, &n_K);
                    double *L = aimh5_h5_read_f64_all(gbas, "L", NULL, NULL, &n_L);
                    double *Ev = aimh5_h5_read_f64_all(gbas, "E_virial", NULL, NULL, &n_Ev);
                    double *Vi = aimh5_h5_read_f64_all(gbas, "V_IQA", NULL, NULL, &n_Vi);
                    double *Ei = aimh5_h5_read_f64_all(gbas, "E_IQA", NULL, NULL, &n_Ei);
                    double *dVs = aimh5_h5_read_f64_all(gbas, "dV_surf", NULL, NULL, &n_dV);
                    double *lam = aimh5_h5_read_f64_all(gbas, "lambda_loc", NULL, NULL, &n_lam);
                    if (!aidx || !nz || !ctr || !N || !q || !dip || !vol || !G || !K || !L || !Ev || !Vi || !Ei || !dVs || !lam ||
                        n_ai != n || n_nz != n || n_ctr != 3 * n || n_N != n || n_q != n || n_dip != 3 * n ||
                        n_vol != n || n_G != n || n_K != n || n_L != n || n_Ev != n || n_Vi != n ||
                        n_Ei != n || n_dV != n || n_lam != n) {
                        rc = AIM_ERR_PARSE;
                    } else {
                        for (size_t i = 0; i < n; ++i) {
                            atoms_out[i].atom_index = aidx[i];
                            atoms_out[i].nuclear_charge = nz[i];
                            for (int c = 0; c < 3; ++c) {
                                atoms_out[i].center[c] = ctr[3 * i + (size_t)c];
                                atoms_out[i].dipole[c] = dip[3 * i + (size_t)c];
                            }
                            atoms_out[i].N = N[i];
                            atoms_out[i].q = q[i];
                            atoms_out[i].volume = vol[i];
                            atoms_out[i].G = G[i];
                            atoms_out[i].K = K[i];
                            atoms_out[i].L = L[i];
                            atoms_out[i].E_virial = Ev[i];
                            atoms_out[i].V_IQA = Vi[i];
                            atoms_out[i].E_IQA = Ei[i];
                            atoms_out[i].dV_surf = dVs[i];
                            atoms_out[i].lambda_loc = lam[i];
                        }
                    }
                    free(aidx); free(nz); free(ctr); free(N); free(q); free(dip); free(vol);
                    free(G); free(K); free(L); free(Ev); free(Vi); free(Ei); free(dVs); free(lam);
                }
            }
            if (rc == AIM_OK && errors_out) {
                memset(errors_out, 0, sizeof(*errors_out) * (size_t)nat);
                if (epres) {
                    size_t n = (size_t)nat;
                    size_t neN = 0, neL = 0, nnpt = 0, nnun = 0;
                    double *eN = aimh5_h5_read_f64_all(gbas, "radial_error_N", NULL, NULL, &neN);
                    double *eL = aimh5_h5_read_f64_all(gbas, "radial_error_L", NULL, NULL, &neL);
                    int64_t *npt = aimh5_h5_read_i64_all(gbas, "n_points", NULL, NULL, &nnpt);
                    int32_t *nun = aimh5_h5_read_i32_all(gbas, "n_unconverged_panels", NULL, NULL, &nnun);
                    if (eN && eL && npt && nun && neN == n && neL == n && nnpt == n && nnun == n) {
                        for (size_t i = 0; i < n; ++i) {
                            errors_out[i].radial_error_N = eN[i];
                            errors_out[i].radial_error_L = eL[i];
                            errors_out[i].n_points = npt[i];
                            errors_out[i].n_unconverged_panels = nun[i];
                        }
                    }
                    free(eN); free(eL); free(npt); free(nun);
                }
            }
        }
        H5Gclose(gbas);
    }
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_write_iqa(const char *h5_path, const aim_h5_iqa_data *iqa)
{
    if (!h5_path || !*h5_path || !iqa || iqa->n_atoms <= 0) return AIM_ERR_ARG;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aimh5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    aimh5_h5_delete_if_exists(g_aim, "iqa");
    hid_t giqa = aimh5_h5_group_create(g_aim, "iqa");
    int ok = (giqa >= 0) &&
             aimh5_h5_replace_i32_scalar(g_aim, "has_iqa", 1) &&
             aimh5_h5_replace_i32_scalar(giqa, "n_atoms", iqa->n_atoms) &&
             aimh5_h5_replace_i32_scalar(giqa, "is_four_component", iqa->is_four_component ? 1 : 0);

    size_t n = (size_t)iqa->n_atoms;
    hsize_t d1[1] = {(hsize_t)n};
    hsize_t d2[2] = {(hsize_t)n, (hsize_t)n};
    if (ok && iqa->e_intra)               ok = aimh5_h5_replace_f64_arr(giqa, "e_intra", 1, d1, iqa->e_intra);
    if (ok && iqa->e_inter_matrix)        ok = aimh5_h5_replace_f64_arr(giqa, "e_inter_matrix", 2, d2, iqa->e_inter_matrix);
    if (ok && iqa->v_coul_matrix)         ok = aimh5_h5_replace_f64_arr(giqa, "v_coul_matrix", 2, d2, iqa->v_coul_matrix);
    if (ok && iqa->v_xc_matrix)           ok = aimh5_h5_replace_f64_arr(giqa, "v_xc_matrix", 2, d2, iqa->v_xc_matrix);
    if (ok && iqa->v_gaunt_matrix)        ok = aimh5_h5_replace_f64_arr(giqa, "v_gaunt_matrix", 2, d2, iqa->v_gaunt_matrix);
    if (ok && iqa->v_breit_retard_matrix) ok = aimh5_h5_replace_f64_arr(giqa, "v_breit_retard_matrix", 2, d2, iqa->v_breit_retard_matrix);
    if (ok && iqa->v_nuc_rep_matrix)      ok = aimh5_h5_replace_f64_arr(giqa, "v_nuc_rep_matrix", 2, d2, iqa->v_nuc_rep_matrix);

    if (ok && iqa->atoms_4c) {
        int32_t *conv = (int32_t *)malloc(n * sizeof(int32_t));
        double *td = (double *)malloc(n * sizeof(double));
        double *vns = (double *)malloc(n * sizeof(double));
        double *vno = (double *)malloc(n * sizeof(double));
        double *vnt = (double *)malloc(n * sizeof(double));
        double *vnn = (double *)malloc(n * sizeof(double));
        double *vch = (double *)malloc(n * sizeof(double));
        double *vcx = (double *)malloc(n * sizeof(double));
        double *vct = (double *)malloc(n * sizeof(double));
        double *vgh = (double *)malloc(n * sizeof(double));
        double *vgx = (double *)malloc(n * sizeof(double));
        double *vgt = (double *)malloc(n * sizeof(double));
        double *vbh = (double *)malloc(n * sizeof(double));
        double *vbx = (double *)malloc(n * sizeof(double));
        double *vbr = (double *)malloc(n * sizeof(double));
        double *vbt = (double *)malloc(n * sizeof(double));
        double *ec = (double *)malloc(n * sizeof(double));
        double *edcg = (double *)malloc(n * sizeof(double));
        double *edcb = (double *)malloc(n * sizeof(double));
        double *lam = (double *)malloc(n * sizeof(double));
        if (!conv || !td || !vns || !vno || !vnt || !vnn || !vch || !vcx || !vct ||
            !vgh || !vgx || !vgt || !vbh || !vbx || !vbr || !vbt || !ec || !edcg || !edcb || !lam) {
            ok = 0;
            rc = AIM_ERR_NOMEM;
        } else {
            for (size_t i = 0; i < n; ++i) {
                const aim_4c_atom_iqa *a = &iqa->atoms_4c[i];
                conv[i] = a->converged;
                td[i] = a->T_dirac;
                vns[i] = a->V_ne_self;
                vno[i] = a->V_ne_other;
                vnt[i] = a->V_ne_total;
                vnn[i] = a->V_nn_half;
                vch[i] = a->V_ee_coulomb_hartree;
                vcx[i] = a->V_ee_coulomb_xc;
                vct[i] = a->V_ee_coulomb_total;
                vgh[i] = a->V_ee_gaunt_hartree;
                vgx[i] = a->V_ee_gaunt_xc;
                vgt[i] = a->V_ee_gaunt_total;
                vbh[i] = a->V_ee_breit_retard_hartree;
                vbx[i] = a->V_ee_breit_retard_xc;
                vbr[i] = a->V_ee_breit_retard_total;
                vbt[i] = a->V_ee_breit_total;
                ec[i] = a->E_coulomb;
                edcg[i] = a->E_dcg;
                edcb[i] = a->E_dcb;
                lam[i] = a->lambda_loc;
            }
            ok = aimh5_h5_replace_i32_arr(giqa, "4c_converged", 1, d1, conv) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_T_dirac", 1, d1, td) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ne_self", 1, d1, vns) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ne_other", 1, d1, vno) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ne_total", 1, d1, vnt) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_nn_half", 1, d1, vnn) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ee_coulomb_hartree", 1, d1, vch) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ee_coulomb_xc", 1, d1, vcx) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ee_coulomb_total", 1, d1, vct) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ee_gaunt_hartree", 1, d1, vgh) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ee_gaunt_xc", 1, d1, vgx) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ee_gaunt_total", 1, d1, vgt) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ee_breit_retard_hartree", 1, d1, vbh) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ee_breit_retard_xc", 1, d1, vbx) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ee_breit_retard_total", 1, d1, vbr) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_V_ee_breit_total", 1, d1, vbt) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_E_coulomb", 1, d1, ec) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_E_dcg", 1, d1, edcg) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_E_dcb", 1, d1, edcb) &&
                 aimh5_h5_replace_f64_arr(giqa, "4c_lambda_loc", 1, d1, lam);
        }
        free(conv); free(td); free(vns); free(vno); free(vnt); free(vnn);
        free(vch); free(vcx); free(vct); free(vgh); free(vgx); free(vgt);
        free(vbh); free(vbx); free(vbr); free(vbt); free(ec); free(edcg); free(edcb); free(lam);
    }

    if (ok && iqa->report_4c) {
        const aim_4c_iqa_report *r = iqa->report_4c;
        ok = aimh5_h5_replace_i32_scalar(giqa, "4c_xc_tier", r->xc_tier) &&
             aimh5_h5_replace_i32_scalar(giqa, "4c_finite_nucleus", r->finite_nucleus) &&
             aimh5_h5_replace_i32_scalar(giqa, "4c_closure_verified", r->closure_verified) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_N", r->sum_N) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_T_dirac", r->sum_T_dirac) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_V_ne", r->sum_V_ne) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_V_nn", r->sum_V_nn) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_V_ee_coulomb", r->sum_V_ee_coulomb) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_V_ee_gaunt", r->sum_V_ee_gaunt) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_V_ee_breit_retard", r->sum_V_ee_breit_retard) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_V_ee_breit_total", r->sum_V_ee_breit_total) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_E_coulomb", r->sum_E_coulomb) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_E_dcg", r->sum_E_dcg) &&
             aimh5_h5_replace_f64_scalar(giqa, "4c_sum_E_dcb", r->sum_E_dcb);
    }

    if (giqa >= 0) H5Gclose(giqa);
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    return rc;
}

int32_t aim_h5_read_iqa_matrix(
    const char *h5_path, const char *name, int32_t *n_row_out, int32_t *n_col_out,
    size_t capacity, double *out)
{
    if (!h5_path || !*h5_path || !name || !*name || !n_row_out || !n_col_out) return AIM_ERR_ARG;
    *n_row_out = 0;
    *n_col_out = 0;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aimh5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim < 0 && fid < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t giqa = (g_aim >= 0) ? aimh5_h5_group_open_opt(g_aim, "iqa") : -1;
    if (giqa >= 0 && aimh5_h5_link_exists(giqa, name)) {
        int rank = 0;
        hsize_t dims[8] = {0};
        size_t total = 0;
        double *vals = aimh5_h5_read_f64_all(giqa, name, &rank, dims, &total);
        if (!vals || (rank != 1 && rank != 2)) {
            rc = AIM_ERR_PARSE;
        } else {
            int32_t nr = (int32_t)dims[0];
            int32_t nc = (rank == 2) ? (int32_t)dims[1] : 1;
            *n_row_out = nr;
            *n_col_out = nc;
            if (!out) {
                rc = AIM_OK;
            } else if (capacity < total) {
                rc = AIM_ERR_RANGE;
            } else {
                memcpy(out, vals, total * sizeof(double));
                rc = AIM_OK;
            }
        }
        free(vals);
    }
    if (giqa >= 0) H5Gclose(giqa);
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}


/* -------------------------------------------------------------------------
 * /approx_density ("Cartoon") & Superlevel Persistence Tree Codec
 * ------------------------------------------------------------------------- */

AIM_INTERNAL int32_t aimh5_write_approx_density_gid(
    hid_t g_ap, const aim_multipole_approx_density *approx,
    const aim_multipole_approx_density_report *report_opt,
    int32_t n_cartoon_cps, const aim_cp *cartoon_cps_opt)
{
    int32_t n_atoms = 0, lmax = 0, nlm = 0, n_ang = 0;
    const double *xyz = NULL, *t = NULL, *coef = NULL, *kappa = NULL;
    const int32_t *n_node = NULL;
    const aim_int *t_off = NULL;
    int32_t rc = aim_mad_export_raw(
        approx, &n_atoms, &lmax, &nlm, &n_ang, &xyz, &n_node, &t_off, &t, &coef, &kappa);
    if (rc != AIM_OK) return rc;

    aim_int total_nodes = t_off[n_atoms];
    int32_t *t_off32 = (int32_t *)malloc(((size_t)n_atoms + 1u) * sizeof(int32_t));
    if (!t_off32) return AIM_ERR_NOMEM;
    for (int32_t a = 0; a <= n_atoms; ++a) t_off32[a] = (int32_t)t_off[a];

    hsize_t d_xyz[2] = {(hsize_t)n_atoms, 3};
    hsize_t d_na[1]  = {(hsize_t)n_atoms};
    hsize_t d_no[1]  = {(hsize_t)n_atoms + 1u};
    hsize_t d_tn[1]  = {(hsize_t)total_nodes};
    hsize_t d_cf[3]  = {(hsize_t)total_nodes, (hsize_t)nlm, 4};

    int ok = aimh5_h5_replace_i32_attr(g_ap, "present", 1) &&
             aimh5_h5_replace_str_attr(g_ap, "model_kind", "becke_multipole_cubic_spline_v1") &&
             aimh5_h5_replace_i32_attr(g_ap, "n_centers", n_atoms) &&
             aimh5_h5_replace_i32_attr(g_ap, "lmax", lmax) &&
             aimh5_h5_replace_i32_attr(g_ap, "nlm", nlm) &&
             aimh5_h5_replace_i32_attr(g_ap, "n_angular", n_ang) &&
             aimh5_h5_replace_i32_attr(g_ap, "n_total_nodes", (int32_t)total_nodes) &&
             aimh5_h5_replace_f64_arr(g_ap, "centers_bohr", 2, d_xyz, xyz) &&
             aimh5_h5_replace_i32_arr(g_ap, "n_nodes", 1, d_na, n_node) &&
             aimh5_h5_replace_i32_arr(g_ap, "t_offsets", 1, d_no, t_off32) &&
             aimh5_h5_replace_f64_arr(g_ap, "t_nodes", 1, d_tn, t) &&
             aimh5_h5_replace_f64_arr(g_ap, "spline_coeffs", 3, d_cf, coef) &&
             aimh5_h5_replace_f64_arr(g_ap, "tail_kappa", 1, d_na, kappa);
    free(t_off32);
    if (!ok) return AIM_ERR_IO;

    aimh5_h5_delete_if_exists(g_ap, "cartoon_cps");
    if (report_opt || (n_cartoon_cps > 0 && cartoon_cps_opt)) {
        hid_t gcp = aimh5_h5_group_create(g_ap, "cartoon_cps");
        if (gcp < 0) return AIM_ERR_IO;
        ok = 1;
        if (report_opt) {
            ok = aimh5_h5_put_i32_attr(gcp, "report_present", 1) &&
                 aimh5_h5_put_i32_attr(gcp, "used", report_opt->used) &&
                 aimh5_h5_put_i32_attr(gcp, "lmax", report_opt->lmax) &&
                 aimh5_h5_put_i32_attr(gcp, "fallback", report_opt->fallback) &&
                 aimh5_h5_put_i32_attr(gcp, "fallback_reason", report_opt->fallback_reason) &&
                 aimh5_h5_put_i32_attr(gcp, "n_candidates", report_opt->n_candidates) &&
                 aimh5_h5_put_i32_attr(gcp, "n_candidates_refined", report_opt->n_candidates_refined) &&
                 aimh5_h5_put_i32_attr(gcp, "n_pairs", report_opt->n_pairs) &&
                 aimh5_h5_put_i32_attr(gcp, "n_pairs_guaranteed", report_opt->n_pairs_guaranteed) &&
                 aimh5_h5_put_i32_attr(gcp, "n_pairs_matched", report_opt->n_pairs_matched) &&
                 aimh5_h5_put_i32_attr(gcp, "n_loops", report_opt->n_loops) &&
                 aimh5_h5_put_i32_attr(gcp, "n_zone_found", report_opt->n_zone_found) &&
                 aimh5_h5_put_i32_attr(gcp, "multipole_approx_consistent", report_opt->multipole_approx_consistent) &&
                 aimh5_h5_put_i64_attr(gcp, "n_eval_build", report_opt->n_eval_build) &&
                 aimh5_h5_put_i64_attr(gcp, "n_eval_validation", report_opt->n_eval_validation) &&
                 aimh5_h5_put_i64_attr(gcp, "n_eval_refine", report_opt->n_eval_refine) &&
                 aimh5_h5_put_i64_attr(gcp, "n_eval_zone", report_opt->n_eval_zone) &&
                 aimh5_h5_put_i64_attr(gcp, "n_eval_fallback", report_opt->n_eval_fallback) &&
                 aimh5_h5_put_i64_attr(gcp, "n_eval_total", report_opt->n_eval_total) &&
                 aimh5_h5_put_i64_attr(gcp, "n_seeds_refused", report_opt->n_seeds_refused) &&
                 aimh5_h5_put_i64_attr(gcp, "n_face_points_refused", report_opt->n_face_points_refused) &&
                 aimh5_h5_put_f64_attr(gcp, "error_rho", report_opt->error_rho) &&
                 aimh5_h5_put_f64_attr(gcp, "error_grad", report_opt->error_grad) &&
                 aimh5_h5_put_f64_attr(gcp, "error_length", report_opt->error_length) &&
                 aimh5_h5_put_f64_attr(gcp, "zone_length", report_opt->zone_length) &&
                 aimh5_h5_put_f64_attr(gcp, "max_point_gradient", report_opt->max_point_gradient) &&
                 aimh5_h5_put_f64_attr(gcp, "min_pair_persistence", report_opt->min_pair_persistence);
        } else {
            ok = aimh5_h5_put_i32_attr(gcp, "report_present", 0);
        }
        if (ok) ok = aimh5_h5_put_i32_attr(gcp, "count", n_cartoon_cps);
        if (ok && n_cartoon_cps > 0 && cartoon_cps_opt) {
            size_t nc = (size_t)n_cartoon_cps;
            double *cxyz = (double *)malloc(nc * 3u * sizeof(double));
            double *crho = (double *)malloc(nc * sizeof(double));
            double *ceig = (double *)malloc(nc * 3u * sizeof(double));
            int32_t *ctyp = (int32_t *)malloc(nc * sizeof(int32_t));
            if (!cxyz || !crho || !ceig || !ctyp) {
                ok = 0;
            } else {
                for (int32_t i = 0; i < n_cartoon_cps; ++i) {
                    memcpy(cxyz + 3 * i, cartoon_cps_opt[i].xyz, 3u * sizeof(double));
                    crho[i] = cartoon_cps_opt[i].rho;
                    memcpy(ceig + 3 * i, cartoon_cps_opt[i].hess_eig, 3u * sizeof(double));
                    ctyp[i] = cartoon_cps_opt[i].type;
                }
                hsize_t dc3[2] = {(hsize_t)n_cartoon_cps, 3};
                hsize_t dc1[1] = {(hsize_t)n_cartoon_cps};
                ok = aimh5_h5_put_f64_arr(gcp, "xyz_bohr", 2, dc3, cxyz) &&
                     aimh5_h5_put_f64_arr(gcp, "rho", 1, dc1, crho) &&
                     aimh5_h5_put_f64_arr(gcp, "hess_eigvals", 2, dc3, ceig) &&
                     aimh5_h5_put_i32_arr(gcp, "types", 1, dc1, ctyp);
            }
            free(cxyz); free(crho); free(ceig); free(ctyp);
        }
        H5Gclose(gcp);
        if (!ok) return AIM_ERR_IO;
    }
    return AIM_OK;
}

int32_t aim_h5_write_approx_density(
    const char *h5_path, const aim_multipole_approx_density *approx,
    const aim_multipole_approx_density_report *report_opt,
    int32_t n_cartoon_cps, const aim_cp *cartoon_cps_opt)
{
    if (!h5_path || !*h5_path || !approx || n_cartoon_cps < 0 ||
        (n_cartoon_cps > 0 && !cartoon_cps_opt)) {
        return AIM_ERR_ARG;
    }
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_ap = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    g_ap = aimh5_open_mol_subgroup_rw_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &rc);
    if (g_ap >= 0) {
        rc = aimh5_write_approx_density_gid(g_ap, approx, report_opt, n_cartoon_cps, cartoon_cps_opt);
    }
    aimh5_close_mol_handles(fid, mol, close_mol, g_ap);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

aim_multipole_approx_density *aim_h5_load_approx_density(
    const char *h5_path, aim_multipole_approx_density_report *report_out_opt, int32_t *status_out)
{
    if (!h5_path || !*h5_path) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    if (!aim_is_h5_file(h5_path)) {
        if (status_out) *status_out = AIM_ERR_IO;
        return NULL;
    }
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_ap = -1; int close_mol = 0; int32_t rc = AIM_ERR_IO;
    g_ap = aimh5_open_mol_subgroup_ro_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &rc);
    aim_multipole_approx_density *res = NULL;
    if (g_ap < 0) {
        if (fid >= 0) rc = AIM_ERR_UNSUPPORTED;
    } else {
        int32_t present = 0, n_atoms = 0, lmax = 0, nlm = 0, n_ang = 0, n_tot = 0;
        if (!aimh5_h5_get_i32_attr(g_ap, "present", &present) || !present) {
            rc = AIM_ERR_UNSUPPORTED;
        } else if (!aimh5_h5_get_i32_attr(g_ap, "n_centers", &n_atoms) ||
                   !aimh5_h5_get_i32_attr(g_ap, "lmax", &lmax) ||
                   !aimh5_h5_get_i32_attr(g_ap, "nlm", &nlm) ||
                   !aimh5_h5_get_i32_attr(g_ap, "n_angular", &n_ang) ||
                   !aimh5_h5_get_i32_attr(g_ap, "n_total_nodes", &n_tot)) {
            rc = AIM_ERR_PARSE;
        } else {
            size_t n1 = 0, n2 = 0, n3 = 0, n4 = 0, n5 = 0, n6 = 0;
            double *xyz = aimh5_h5_read_f64_all(g_ap, "centers_bohr", NULL, NULL, &n1);
            int32_t *n_node = aimh5_h5_read_i32_all(g_ap, "n_nodes", NULL, NULL, &n2);
            int32_t *t_off32 = aimh5_h5_read_i32_all(g_ap, "t_offsets", NULL, NULL, &n3);
            double *t = aimh5_h5_read_f64_all(g_ap, "t_nodes", NULL, NULL, &n4);
            double *coef = aimh5_h5_read_f64_all(g_ap, "spline_coeffs", NULL, NULL, &n5);
            double *kappa = aimh5_h5_read_f64_all(g_ap, "tail_kappa", NULL, NULL, &n6);
            if (!xyz || !n_node || !t_off32 || !t || !coef || !kappa ||
                n_atoms <= 0 || n1 != (size_t)(3 * n_atoms) || n2 != (size_t)n_atoms ||
                n3 != (size_t)n_atoms + 1u || n4 != (size_t)n_tot ||
                n5 != (size_t)(4 * (aim_int)nlm * (aim_int)n_tot) || n6 != (size_t)n_atoms) {
                rc = AIM_ERR_PARSE;
            } else {
                aim_int *t_off = (aim_int *)malloc(((size_t)n_atoms + 1u) * sizeof(aim_int));
                if (!t_off) {
                    rc = AIM_ERR_NOMEM;
                } else {
                    for (int32_t a = 0; a <= n_atoms; ++a) t_off[a] = (aim_int)t_off32[a];
                    res = aim_mad_import_raw(n_atoms, lmax, n_ang, xyz, n_node, t_off, t, coef, kappa, &rc);
                    free(t_off);
                }
            }
            free(xyz); free(n_node); free(t_off32); free(t); free(coef); free(kappa);
            if (res && report_out_opt) {
                memset(report_out_opt, 0, sizeof(*report_out_opt));
                hid_t gcp = aimh5_h5_group_open_opt(g_ap, "cartoon_cps");
                if (gcp >= 0) {
                    int32_t rp = 0;
                    if (aimh5_h5_get_i32_attr(gcp, "report_present", &rp) && rp) {
                        (void)aimh5_h5_get_i32_attr(gcp, "used", &report_out_opt->used);
                        (void)aimh5_h5_get_i32_attr(gcp, "lmax", &report_out_opt->lmax);
                        (void)aimh5_h5_get_i32_attr(gcp, "fallback", &report_out_opt->fallback);
                        (void)aimh5_h5_get_i32_attr(gcp, "fallback_reason", &report_out_opt->fallback_reason);
                        (void)aimh5_h5_get_i32_attr(gcp, "n_candidates", &report_out_opt->n_candidates);
                        (void)aimh5_h5_get_i32_attr(gcp, "n_candidates_refined", &report_out_opt->n_candidates_refined);
                        (void)aimh5_h5_get_i32_attr(gcp, "n_pairs", &report_out_opt->n_pairs);
                        (void)aimh5_h5_get_i32_attr(gcp, "n_pairs_guaranteed", &report_out_opt->n_pairs_guaranteed);
                        (void)aimh5_h5_get_i32_attr(gcp, "n_pairs_matched", &report_out_opt->n_pairs_matched);
                        (void)aimh5_h5_get_i32_attr(gcp, "n_loops", &report_out_opt->n_loops);
                        (void)aimh5_h5_get_i32_attr(gcp, "n_zone_found", &report_out_opt->n_zone_found);
                        (void)aimh5_h5_get_i32_attr(gcp, "multipole_approx_consistent", &report_out_opt->multipole_approx_consistent);
                        (void)aimh5_h5_get_i64_attr(gcp, "n_eval_build", &report_out_opt->n_eval_build);
                        (void)aimh5_h5_get_i64_attr(gcp, "n_eval_validation", &report_out_opt->n_eval_validation);
                        (void)aimh5_h5_get_i64_attr(gcp, "n_eval_refine", &report_out_opt->n_eval_refine);
                        (void)aimh5_h5_get_i64_attr(gcp, "n_eval_zone", &report_out_opt->n_eval_zone);
                        (void)aimh5_h5_get_i64_attr(gcp, "n_eval_fallback", &report_out_opt->n_eval_fallback);
                        (void)aimh5_h5_get_i64_attr(gcp, "n_eval_total", &report_out_opt->n_eval_total);
                        (void)aimh5_h5_get_i64_attr(gcp, "n_seeds_refused", &report_out_opt->n_seeds_refused);
                        (void)aimh5_h5_get_i64_attr(gcp, "n_face_points_refused", &report_out_opt->n_face_points_refused);
                        (void)aimh5_h5_get_f64_attr(gcp, "error_rho", &report_out_opt->error_rho);
                        (void)aimh5_h5_get_f64_attr(gcp, "error_grad", &report_out_opt->error_grad);
                        (void)aimh5_h5_get_f64_attr(gcp, "error_length", &report_out_opt->error_length);
                        (void)aimh5_h5_get_f64_attr(gcp, "zone_length", &report_out_opt->zone_length);
                        (void)aimh5_h5_get_f64_attr(gcp, "max_point_gradient", &report_out_opt->max_point_gradient);
                        (void)aimh5_h5_get_f64_attr(gcp, "min_pair_persistence", &report_out_opt->min_pair_persistence);
                    }
                    H5Gclose(gcp);
                }
            }
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, g_ap);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (status_out) *status_out = res ? AIM_OK : rc;
    return res;
}

AIM_INTERNAL int32_t aimh5_write_persistence_tree_gid(
    hid_t g_ap, int32_t n_peaks, const aim_persistence_peak *peaks,
    const aim_persistence_report *report_opt)
{
    aimh5_h5_delete_if_exists(g_ap, "persistence");
    hid_t gp = aimh5_h5_group_create(g_ap, "persistence");
    if (gp < 0) return AIM_ERR_IO;
    int ok = aimh5_h5_put_i32_attr(gp, "n_peaks", n_peaks);
    if (ok && report_opt) {
        ok = aimh5_h5_put_i32_attr(gp, "report_present", 1) &&
             aimh5_h5_put_i32_attr(gp, "n_superbasin_maxima", report_opt->n_superbasin_maxima) &&
             aimh5_h5_put_i32_attr(gp, "n_folded_ripples", report_opt->n_folded_ripples) &&
             aimh5_h5_put_i32_attr(gp, "n_loop_bonds", report_opt->n_loop_bonds) &&
             aimh5_h5_put_i32_attr(gp, "n_loop_rings", report_opt->n_loop_rings) &&
             aimh5_h5_put_i32_attr(gp, "graph_consistent", report_opt->graph_consistent) &&
             aimh5_h5_put_f64_attr(gp, "persistence_tol", report_opt->persistence_tol) &&
             aimh5_h5_put_f64_attr(gp, "atom_capture_bohr", report_opt->atom_capture_bohr);
    } else if (ok) {
        ok = aimh5_h5_put_i32_attr(gp, "report_present", 0);
    }
    if (ok && n_peaks > 0) {
        size_t np = (size_t)n_peaks;
        int32_t *cp_i = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *par  = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *sad  = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *sbm  = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *nat  = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *ism  = (int32_t *)malloc(np * sizeof(int32_t));
        double *xyz   = (double *)malloc(np * 3u * sizeof(double));
        double *rho   = (double *)malloc(np * sizeof(double));
        double *pers  = (double *)malloc(np * sizeof(double));
        if (!cp_i || !par || !sad || !sbm || !nat || !ism || !xyz || !rho || !pers) {
            ok = 0;
        } else {
            for (int32_t i = 0; i < n_peaks; ++i) {
                cp_i[i] = peaks[i].cp_index;
                par[i]  = peaks[i].parent_peak;
                sad[i]  = peaks[i].saddle_cp_index;
                sbm[i]  = peaks[i].superbasin_maximum_peak;
                nat[i]  = peaks[i].nearest_atom;
                ism[i]  = peaks[i].is_superbasin_maximum;
                memcpy(xyz + 3 * i, peaks[i].xyz, 3u * sizeof(double));
                rho[i]  = peaks[i].rho;
                pers[i] = peaks[i].persistence;
            }
            hsize_t d1[1] = {(hsize_t)n_peaks};
            hsize_t d3[2] = {(hsize_t)n_peaks, 3};
            ok = aimh5_h5_put_i32_arr(gp, "cp_index", 1, d1, cp_i) &&
                 aimh5_h5_put_i32_arr(gp, "parent_peak", 1, d1, par) &&
                 aimh5_h5_put_i32_arr(gp, "saddle_cp_index", 1, d1, sad) &&
                 aimh5_h5_put_i32_arr(gp, "superbasin_maximum_peak", 1, d1, sbm) &&
                 aimh5_h5_put_i32_arr(gp, "nearest_atom", 1, d1, nat) &&
                 aimh5_h5_put_i32_arr(gp, "is_superbasin_maximum", 1, d1, ism) &&
                 aimh5_h5_put_f64_arr(gp, "xyz_bohr", 2, d3, xyz) &&
                 aimh5_h5_put_f64_arr(gp, "rho", 1, d1, rho) &&
                 aimh5_h5_put_f64_arr(gp, "persistence", 1, d1, pers);
        }
        free(cp_i); free(par); free(sad); free(sbm); free(nat); free(ism);
        free(xyz); free(rho); free(pers);
    }
    H5Gclose(gp);
    return ok ? AIM_OK : AIM_ERR_IO;
}

int32_t aim_h5_write_persistence_tree(
    const char *h5_path, int32_t n_peaks, const aim_persistence_peak *peaks,
    const aim_persistence_report *report_opt)
{
    if (!h5_path || !*h5_path || n_peaks < 0 || (n_peaks > 0 && !peaks)) return AIM_ERR_ARG;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_ap = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_ap = aimh5_open_mol_subgroup_rw_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &rc);
    if (g_ap >= 0) {
        rc = aimh5_write_persistence_tree_gid(g_ap, n_peaks, peaks, report_opt);
    }
    aimh5_close_mol_handles(fid, mol, close_mol, g_ap);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_persistence_tree(
    const char *h5_path, int32_t *n_peaks_out, int32_t capacity,
    aim_persistence_peak *peaks_out, aim_persistence_report *report_out_opt)
{
    if (!h5_path || !*h5_path || !n_peaks_out || (peaks_out && capacity < 0)) return AIM_ERR_ARG;
    *n_peaks_out = 0;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_ap = -1; int close_mol = 0; int32_t rc = AIM_ERR_IO;
    g_ap = aimh5_open_mol_subgroup_ro_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &rc);
    if (g_ap < 0) {
        if (fid >= 0) rc = AIM_ERR_UNSUPPORTED;
    } else {
        hid_t gp = aimh5_h5_group_open_opt(g_ap, "persistence");
        if (gp < 0) {
            rc = AIM_ERR_UNSUPPORTED;
        } else {
            int32_t n_peaks = 0;
            if (!aimh5_h5_get_i32_attr(gp, "n_peaks", &n_peaks) || n_peaks < 0) {
                rc = AIM_ERR_PARSE;
            } else {
                *n_peaks_out = n_peaks;
                rc = AIM_OK;
                if (report_out_opt) {
                    memset(report_out_opt, 0, sizeof(*report_out_opt));
                    report_out_opt->n_peaks = n_peaks;
                    int32_t rp = 0;
                    if (aimh5_h5_get_i32_attr(gp, "report_present", &rp) && rp) {
                        (void)aimh5_h5_get_i32_attr(gp, "n_superbasin_maxima", &report_out_opt->n_superbasin_maxima);
                        (void)aimh5_h5_get_i32_attr(gp, "n_folded_ripples", &report_out_opt->n_folded_ripples);
                        (void)aimh5_h5_get_i32_attr(gp, "n_loop_bonds", &report_out_opt->n_loop_bonds);
                        (void)aimh5_h5_get_i32_attr(gp, "n_loop_rings", &report_out_opt->n_loop_rings);
                        (void)aimh5_h5_get_i32_attr(gp, "graph_consistent", &report_out_opt->graph_consistent);
                        (void)aimh5_h5_get_f64_attr(gp, "persistence_tol", &report_out_opt->persistence_tol);
                        (void)aimh5_h5_get_f64_attr(gp, "atom_capture_bohr", &report_out_opt->atom_capture_bohr);
                    }
                }
                if (peaks_out && n_peaks > 0) {
                    if (capacity < n_peaks) {
                        rc = AIM_ERR_RANGE;
                    } else {
                        size_t n1=0, n2=0, n3=0, n4=0, n5=0, n6=0, n7=0, n8=0, n9=0;
                        int32_t *cp_i = aimh5_h5_read_i32_all(gp, "cp_index", NULL, NULL, &n1);
                        int32_t *par  = aimh5_h5_read_i32_all(gp, "parent_peak", NULL, NULL, &n2);
                        int32_t *sad  = aimh5_h5_read_i32_all(gp, "saddle_cp_index", NULL, NULL, &n3);
                        int32_t *sbm  = aimh5_h5_read_i32_all(gp, "superbasin_maximum_peak", NULL, NULL, &n4);
                        int32_t *nat  = aimh5_h5_read_i32_all(gp, "nearest_atom", NULL, NULL, &n5);
                        int32_t *ism  = aimh5_h5_read_i32_all(gp, "is_superbasin_maximum", NULL, NULL, &n6);
                        double *xyz   = aimh5_h5_read_f64_all(gp, "xyz_bohr", NULL, NULL, &n7);
                        double *rho   = aimh5_h5_read_f64_all(gp, "rho", NULL, NULL, &n8);
                        double *pers  = aimh5_h5_read_f64_all(gp, "persistence", NULL, NULL, &n9);
                        size_t np = (size_t)n_peaks;
                        if (!cp_i || !par || !sad || !sbm || !nat || !ism || !xyz || !rho || !pers ||
                            n1 != np || n2 != np || n3 != np || n4 != np || n5 != np || n6 != np ||
                            n7 != 3u * np || n8 != np || n9 != np) {
                            rc = AIM_ERR_PARSE;
                        } else {
                            for (int32_t i = 0; i < n_peaks; ++i) {
                                peaks_out[i].cp_index = cp_i[i];
                                peaks_out[i].parent_peak = par[i];
                                peaks_out[i].saddle_cp_index = sad[i];
                                peaks_out[i].superbasin_maximum_peak = sbm[i];
                                peaks_out[i].nearest_atom = nat[i];
                                peaks_out[i].is_superbasin_maximum = ism[i];
                                memcpy(peaks_out[i].xyz, xyz + 3 * i, 3u * sizeof(double));
                                peaks_out[i].rho = rho[i];
                                peaks_out[i].persistence = pers[i];
                            }
                        }
                        free(cp_i); free(par); free(sad); free(sbm); free(nat); free(ism);
                        free(xyz); free(rho); free(pers);
                    }
                }
            }
            H5Gclose(gp);
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, g_ap);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

static int aimh5_read_str_arr_elem(const char *buf, size_t stride, size_t idx, char *out, size_t cap)
{
    if (!buf || !out || cap == 0 || stride == 0) return 0;
    const char *src = buf + idx * stride;
    size_t len = 0;
    while (len < stride && src[len] != '\0') ++len;
    while (len > 0 && isspace((unsigned char)src[len - 1u])) --len;
    if (len >= cap) len = cap - 1u;
    memcpy(out, src, len);
    out[len] = '\0';
    return 1;
}

static int aimh5_detect_4c_default_state(
    const char *h5_path, int32_t *wfx_state_out, char *kind_out, size_t kind_cap)
{
    if (!h5_path || !wfx_state_out || !kind_out || kind_cap < 2u) return 0;
    *wfx_state_out = 0;
    kind_out[0] = '\0';

    aim_h5_io_lock();
    H5E_auto2_t old_f = NULL; void *old_c = NULL;
    aimh5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fid = -1, mol = -1, grdm = -1; int close_mol = 0; int32_t r_rc = AIM_OK;
    int found = 0;
    grdm = aimh5_open_mol_subgroup_ro_locked(h5_path, "rdm", &fid, &mol, &close_mol, &r_rc);
    if (grdm >= 0) {
        hid_t gk1 = aimh5_h5_group_open_opt(grdm, "kramers_1rdm");
        if (gk1 >= 0) {
            int32_t nblk = 0;
            (void)aimh5_h5_get_i32_scalar(gk1, "block_count", &nblk);
            size_t ns = 0, nk = 0, kstr = 0;
            int32_t *st_idx = aimh5_h5_read_i32_all(gk1, "state_index", NULL, NULL, &ns);
            char *kinds = aimh5_h5_read_str_arr(gk1, "kind", &nk, &kstr);
            int has_k2 = aimh5_h5_link_exists(grdm, "kramers_active_2rdm");
            if (nblk > 0 && st_idx && kinds && ns == (size_t)nblk && nk == (size_t)nblk) {
                int32_t idx_base = 0;
                if (mol >= 0 && !aimh5_h5_get_i32_attr(mol, "index_base", &idx_base)) {
                    (void)aimh5_h5_get_i32_attr(fid, "index_base", &idx_base);
                }
                int32_t shift = (idx_base == 0) ? 1 : 0;
                int32_t chosen = -1;
                if (has_k2) {
                    for (int32_t b = 0; b < nblk; ++b) {
                        char kb[64] = {0};
                        if (aimh5_read_str_arr_elem(kinds, kstr, (size_t)b, kb, sizeof(kb)) &&
                            st_idx[b] + shift == 1 && strcmp(kb, "CI_UNRELAXED") == 0) {
                            chosen = b;
                            break;
                        }
                    }
                }
                if (chosen < 0) {
                    for (int32_t b = 0; b < nblk; ++b) {
                        char kb[64] = {0};
                        if (aimh5_read_str_arr_elem(kinds, kstr, (size_t)b, kb, sizeof(kb)) &&
                            st_idx[b] + shift == 1 && strcmp(kb, "ZVEC_RELAXED") == 0) {
                            chosen = b;
                            break;
                        }
                    }
                }
                if (chosen < 0) {
                    for (int32_t b = 0; b < nblk; ++b) {
                        char kb[64] = {0};
                        if (aimh5_read_str_arr_elem(kinds, kstr, (size_t)b, kb, sizeof(kb)) &&
                            st_idx[b] + shift == 1 && strcmp(kb, "CI_UNRELAXED") == 0) {
                            chosen = b;
                            break;
                        }
                    }
                }
                if (chosen < 0) chosen = 0;
                if (aimh5_read_str_arr_elem(kinds, kstr, (size_t)chosen, kind_out, kind_cap) && kind_out[0]) {
                    int32_t w_st = st_idx[chosen] + shift;
                    if (w_st >= 1) {
                        *wfx_state_out = w_st;
                        found = 1;
                    }
                }
            }
            free(st_idx);
            free(kinds);
            H5Gclose(gk1);
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, grdm);
    aimh5_silence_h5_errors_end(old_f, old_c);
    aim_h5_io_unlock();
    return found;
}

int32_t aim_h5_write_traced_paths(
    const char *h5_path, int32_t n_paths, const aim_h5_traced_path_meta *paths,
    int32_t total_points, const double *points_xyz, const double *points_rho_opt,
    const double *points_grad_norm_opt)
{
    if (!h5_path || !*h5_path || n_paths < 0 || total_points < 0 ||
        (n_paths > 0 && !paths) || (total_points > 0 && !points_xyz)) {
        return AIM_ERR_ARG;
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aimh5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }

    hid_t gdbg = aimh5_h5_ensure_group(g_aim, "debug");
    if (gdbg < 0) {
        aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return AIM_ERR_IO;
    }

    aimh5_h5_delete_if_exists(gdbg, "traced_paths");
    hid_t gtp = aimh5_h5_group_create(gdbg, "traced_paths");
    int ok = (gtp >= 0) &&
             aimh5_h5_replace_i32_scalar(g_aim, "has_debug", 1) &&
             aimh5_h5_replace_i32_scalar(gdbg, "n_traced_paths", n_paths) &&
             aimh5_h5_replace_i32_scalar(gdbg, "total_traced_points", total_points) &&
             aimh5_h5_replace_i32_scalar(gtp, "n_paths", n_paths) &&
             aimh5_h5_replace_i32_scalar(gtp, "total_points", total_points) &&
             aimh5_h5_replace_i32_scalar(gtp, "has_points_rho", points_rho_opt ? 1 : 0) &&
             aimh5_h5_replace_i32_scalar(gtp, "has_points_grad_norm", points_grad_norm_opt ? 1 : 0);

    if (ok && n_paths > 0) {
        size_t np = (size_t)n_paths;
        int32_t *pk   = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *scpi = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *bsgn = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *tati = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *tcpi = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *npts = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *poff = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *conv = (int32_t *)malloc(np * sizeof(int32_t));
        double  *arc  = (double *)malloc(np * sizeof(double));
        double  *rmin = (double *)malloc(np * sizeof(double));
        double  *rmax = (double *)malloc(np * sizeof(double));
        if (!pk || !scpi || !bsgn || !tati || !tcpi || !npts || !poff || !conv || !arc || !rmin || !rmax) {
            ok = 0;
            rc = AIM_ERR_NOMEM;
        } else {
            for (size_t i = 0; i < np; ++i) {
                pk[i]   = paths[i].path_kind;
                scpi[i] = paths[i].source_cp_index;
                bsgn[i] = paths[i].branch_sign;
                tati[i] = paths[i].terminus_atom_index;
                tcpi[i] = paths[i].terminus_cp_index;
                npts[i] = paths[i].n_points;
                poff[i] = paths[i].point_offset;
                conv[i] = paths[i].converged;
                arc[i]  = paths[i].arc_length_bohr;
                rmin[i] = paths[i].min_rho;
                rmax[i] = paths[i].max_rho;
            }
            hsize_t dp1[1] = {(hsize_t)n_paths};
            ok = aimh5_h5_replace_i32_arr(gtp, "path_kind", 1, dp1, pk) &&
                 aimh5_h5_replace_i32_arr(gtp, "source_cp_index", 1, dp1, scpi) &&
                 aimh5_h5_replace_i32_arr(gtp, "branch_sign", 1, dp1, bsgn) &&
                 aimh5_h5_replace_i32_arr(gtp, "terminus_atom_index", 1, dp1, tati) &&
                 aimh5_h5_replace_i32_arr(gtp, "terminus_cp_index", 1, dp1, tcpi) &&
                 aimh5_h5_replace_i32_arr(gtp, "n_points", 1, dp1, npts) &&
                 aimh5_h5_replace_i32_arr(gtp, "point_offset", 1, dp1, poff) &&
                 aimh5_h5_replace_i32_arr(gtp, "converged", 1, dp1, conv) &&
                 aimh5_h5_replace_f64_arr(gtp, "arc_length_bohr", 1, dp1, arc) &&
                 aimh5_h5_replace_f64_arr(gtp, "min_rho", 1, dp1, rmin) &&
                 aimh5_h5_replace_f64_arr(gtp, "max_rho", 1, dp1, rmax);
        }
        free(pk); free(scpi); free(bsgn); free(tati); free(tcpi); free(npts);
        free(poff); free(conv); free(arc); free(rmin); free(rmax);
    }

    if (ok && total_points > 0) {
        hsize_t dpx[2] = {(hsize_t)total_points, 3};
        hsize_t dp1[1] = {(hsize_t)total_points};
        ok = aimh5_h5_replace_f64_arr(gtp, "points_xyz", 2, dpx, points_xyz);
        if (ok && points_rho_opt) ok = aimh5_h5_replace_f64_arr(gtp, "points_rho", 1, dp1, points_rho_opt);
        if (ok && points_grad_norm_opt) ok = aimh5_h5_replace_f64_arr(gtp, "points_grad_norm", 1, dp1, points_grad_norm_opt);
    }

    if (gtp >= 0) H5Gclose(gtp);
    H5Gclose(gdbg);
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    return rc;
}

int32_t aim_h5_read_traced_paths(
    const char *h5_path, int32_t *n_paths_out, int32_t *total_points_out,
    int32_t max_paths, aim_h5_traced_path_meta *paths_out,
    size_t max_points, double *points_xyz_out,
    double *points_rho_out_opt, double *points_grad_norm_out_opt)
{
    if (!h5_path || !*h5_path || !n_paths_out || !total_points_out) return AIM_ERR_ARG;
    *n_paths_out = 0;
    *total_points_out = 0;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aimh5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim < 0 && fid < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }

    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t gdbg = (g_aim >= 0) ? aimh5_h5_group_open_opt(g_aim, "debug") : -1;
    hid_t gtp  = (gdbg >= 0) ? aimh5_h5_group_open_opt(gdbg, "traced_paths") : -1;
    if (gtp >= 0) {
        int32_t n_paths = 0, tot_pts = 0, has_rho = 0, has_gn = 0;
        if (!aimh5_h5_get_i32_scalar(gtp, "n_paths", &n_paths) ||
            !aimh5_h5_get_i32_scalar(gtp, "total_points", &tot_pts) ||
            n_paths < 0 || tot_pts < 0) {
            rc = AIM_ERR_PARSE;
        } else {
            (void)aimh5_h5_get_i32_scalar(gtp, "has_points_rho", &has_rho);
            (void)aimh5_h5_get_i32_scalar(gtp, "has_points_grad_norm", &has_gn);
            *n_paths_out = n_paths;
            *total_points_out = tot_pts;
            rc = AIM_OK;

            if (paths_out && n_paths > 0) {
                if (max_paths < n_paths) {
                    rc = AIM_ERR_RANGE;
                } else {
                    size_t n1=0,n2=0,n3=0,n4=0,n5=0,n6=0,n7=0,n8=0,n9=0,n10=0,n11=0;
                    int32_t *pk   = aimh5_h5_read_i32_all(gtp, "path_kind", NULL, NULL, &n1);
                    int32_t *scpi = aimh5_h5_read_i32_all(gtp, "source_cp_index", NULL, NULL, &n2);
                    int32_t *bsgn = aimh5_h5_read_i32_all(gtp, "branch_sign", NULL, NULL, &n3);
                    int32_t *tati = aimh5_h5_read_i32_all(gtp, "terminus_atom_index", NULL, NULL, &n4);
                    int32_t *tcpi = aimh5_h5_read_i32_all(gtp, "terminus_cp_index", NULL, NULL, &n5);
                    int32_t *npts = aimh5_h5_read_i32_all(gtp, "n_points", NULL, NULL, &n6);
                    int32_t *poff = aimh5_h5_read_i32_all(gtp, "point_offset", NULL, NULL, &n7);
                    int32_t *conv = aimh5_h5_read_i32_all(gtp, "converged", NULL, NULL, &n8);
                    double  *arc  = aimh5_h5_read_f64_all(gtp, "arc_length_bohr", NULL, NULL, &n9);
                    double  *rmin = aimh5_h5_read_f64_all(gtp, "min_rho", NULL, NULL, &n10);
                    double  *rmax = aimh5_h5_read_f64_all(gtp, "max_rho", NULL, NULL, &n11);
                    size_t np = (size_t)n_paths;
                    if (!pk || !scpi || !bsgn || !tati || !tcpi || !npts || !poff || !conv ||
                        !arc || !rmin || !rmax ||
                        n1 != np || n2 != np || n3 != np || n4 != np || n5 != np || n6 != np ||
                        n7 != np || n8 != np || n9 != np || n10 != np || n11 != np) {
                        rc = AIM_ERR_PARSE;
                    } else {
                        for (size_t i = 0; i < np; ++i) {
                            paths_out[i].path_kind           = pk[i];
                            paths_out[i].source_cp_index     = scpi[i];
                            paths_out[i].branch_sign         = bsgn[i];
                            paths_out[i].terminus_atom_index = tati[i];
                            paths_out[i].terminus_cp_index   = tcpi[i];
                            paths_out[i].n_points            = npts[i];
                            paths_out[i].point_offset        = poff[i];
                            paths_out[i].converged           = conv[i];
                            paths_out[i].arc_length_bohr     = arc[i];
                            paths_out[i].min_rho             = rmin[i];
                            paths_out[i].max_rho             = rmax[i];
                        }
                    }
                    free(pk); free(scpi); free(bsgn); free(tati); free(tcpi); free(npts);
                    free(poff); free(conv); free(arc); free(rmin); free(rmax);
                }
            }

            if (rc == AIM_OK && tot_pts > 0) {
                if (points_xyz_out) {
                    if (max_points < (size_t)tot_pts) {
                        rc = AIM_ERR_RANGE;
                    } else {
                        size_t nxyz = 0;
                        double *pxyz = aimh5_h5_read_f64_all(gtp, "points_xyz", NULL, NULL, &nxyz);
                        if (!pxyz || nxyz != 3u * (size_t)tot_pts) rc = AIM_ERR_PARSE;
                        else memcpy(points_xyz_out, pxyz, nxyz * sizeof(double));
                        free(pxyz);
                    }
                }
                if (rc == AIM_OK && points_rho_out_opt) {
                    if (max_points < (size_t)tot_pts) rc = AIM_ERR_RANGE;
                    else if (has_rho) {
                        size_t nr = 0;
                        double *pr = aimh5_h5_read_f64_all(gtp, "points_rho", NULL, NULL, &nr);
                        if (!pr || nr != (size_t)tot_pts) rc = AIM_ERR_PARSE;
                        else memcpy(points_rho_out_opt, pr, nr * sizeof(double));
                        free(pr);
                    } else {
                        memset(points_rho_out_opt, 0, (size_t)tot_pts * sizeof(double));
                    }
                }
                if (rc == AIM_OK && points_grad_norm_out_opt) {
                    if (max_points < (size_t)tot_pts) rc = AIM_ERR_RANGE;
                    else if (has_gn) {
                        size_t ng = 0;
                        double *pg = aimh5_h5_read_f64_all(gtp, "points_grad_norm", NULL, NULL, &ng);
                        if (!pg || ng != (size_t)tot_pts) rc = AIM_ERR_PARSE;
                        else memcpy(points_grad_norm_out_opt, pg, ng * sizeof(double));
                        free(pg);
                    } else {
                        memset(points_grad_norm_out_opt, 0, (size_t)tot_pts * sizeof(double));
                    }
                }
            }
        }
    }
    if (gtp >= 0) H5Gclose(gtp);
    if (gdbg >= 0) H5Gclose(gdbg);
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

typedef struct h5_path_buf {
    aim_h5_traced_path_meta *paths;
    int32_t                       n_paths;
    int32_t                       cap_paths;
    double                       *xyz;
    double                       *rho;
    double                       *gn;
    int32_t                       n_pts;
    int32_t                       cap_pts;
    int                           oom;
} h5_path_buf;

static void h5_path_buf_free(h5_path_buf *pb)
{
    free(pb->paths); free(pb->xyz); free(pb->rho); free(pb->gn);
    memset(pb, 0, sizeof(*pb));
}

static void h5_path_buf_push_pt(h5_path_buf *pb, const double x[3], double r, double g)
{
    if (pb->oom) return;
    if (pb->n_pts >= pb->cap_pts) {
        int32_t ncap = pb->cap_pts ? (pb->cap_pts * 2) : 256;
        double *nx = (double *)realloc(pb->xyz, 3u * (size_t)ncap * sizeof(double));
        double *nr = (double *)realloc(pb->rho, (size_t)ncap * sizeof(double));
        double *ng = (double *)realloc(pb->gn,  (size_t)ncap * sizeof(double));
        if (!nx || !nr || !ng) {
            pb->xyz = nx ? nx : pb->xyz;
            pb->rho = nr ? nr : pb->rho;
            pb->gn  = ng ? ng : pb->gn;
            pb->oom = 1;
            return;
        }
        pb->xyz = nx; pb->rho = nr; pb->gn = ng; pb->cap_pts = ncap;
    }
    int32_t idx = pb->n_pts++;
    pb->xyz[3 * idx + 0] = x[0];
    pb->xyz[3 * idx + 1] = x[1];
    pb->xyz[3 * idx + 2] = x[2];
    pb->rho[idx] = r;
    pb->gn[idx]  = g;
}

static int32_t aimh5_trace_one_rk2(
    const aim_density_source *src, double *scr,
    const double x0[3], const double dir0_opt[3], double init_step, int32_t max_steps,
    int32_t n_atoms, const double *atom_xyz, int32_t n_cps, const aim_cp *cps,
    int32_t path_kind, int32_t source_cp_index, int32_t branch_sign, h5_path_buf *pb)
{
    if (pb->oom) return AIM_ERR_NOMEM;
    if (pb->n_paths >= pb->cap_paths) {
        int32_t ncap = pb->cap_paths ? (pb->cap_paths * 2) : 64;
        aim_h5_traced_path_meta *np = (aim_h5_traced_path_meta *)realloc(
            pb->paths, (size_t)ncap * sizeof(*np));
        if (!np) { pb->oom = 1; return AIM_ERR_NOMEM; }
        pb->paths = np;
        pb->cap_paths = ncap;
    }

    int32_t pt_off = pb->n_pts;
    double cur[3] = {x0[0], x0[1], x0[2]};
    double r0 = 0.0, g0[3] = {0.0, 0.0, 0.0};
    (void)src->eval(src->user, cur, 2, scr, &r0, g0, NULL);
    double gn0 = sqrt(g0[0] * g0[0] + g0[1] * g0[1] + g0[2] * g0[2]);
    h5_path_buf_push_pt(pb, cur, r0, gn0);
    double rmin = r0, rmax = r0, arc = 0.0;

    if (dir0_opt) {
        double next_p[3] = {
            cur[0] + init_step * dir0_opt[0],
            cur[1] + init_step * dir0_opt[1],
            cur[2] + init_step * dir0_opt[2]
        };
        double r1 = 0.0, g1[3] = {0.0, 0.0, 0.0};
        if (src->eval(src->user, next_p, 2, scr, &r1, g1, NULL) == AIM_OK) {
            double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
            arc += init_step;
            cur[0] = next_p[0]; cur[1] = next_p[1]; cur[2] = next_p[2];
            h5_path_buf_push_pt(pb, cur, r1, gn1);
            if (r1 < rmin) rmin = r1;
            if (r1 > rmax) rmax = r1;
        }
    }

    int32_t term_atom = -1, term_cp = -1, converged = 0;
    for (int32_t st = 0; st < max_steps && !pb->oom; ++st) {
        double best_cp_d = 1e300;
        int32_t best_cp_i = -1;
        for (int32_t j = 0; j < n_cps; ++j) {
            if (cps[j].type != AIM_CP_ATTRACTOR) continue;
            double dx = cur[0] - cps[j].xyz[0];
            double dy = cur[1] - cps[j].xyz[1];
            double dz = cur[2] - cps[j].xyz[2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best_cp_d) { best_cp_d = d; best_cp_i = j; }
        }
        double best_at_d = 1e300;
        int32_t best_at_i = -1;
        if (atom_xyz && n_atoms > 0) {
            for (int32_t a = 0; a < n_atoms; ++a) {
                double dx = cur[0] - atom_xyz[3 * a + 0];
                double dy = cur[1] - atom_xyz[3 * a + 1];
                double dz = cur[2] - atom_xyz[3 * a + 2];
                double d = sqrt(dx * dx + dy * dy + dz * dz);
                if (d < best_at_d) { best_at_d = d; best_at_i = a; }
            }
        }
        double dmin = fmin(best_cp_d, best_at_d);
        if (dmin <= 0.03) {
            const double *tx = (best_cp_d <= best_at_d && best_cp_i >= 0)
                                   ? cps[best_cp_i].xyz
                                   : (atom_xyz + 3 * best_at_i);
            double r_end = 0.0, g_end[3] = {0.0, 0.0, 0.0};
            if (src->eval(src->user, tx, 2, scr, &r_end, g_end, NULL) == AIM_OK) {
                double gn_end = sqrt(g_end[0] * g_end[0] + g_end[1] * g_end[1] + g_end[2] * g_end[2]);
                double seg = sqrt((tx[0] - cur[0]) * (tx[0] - cur[0]) +
                                  (tx[1] - cur[1]) * (tx[1] - cur[1]) +
                                  (tx[2] - cur[2]) * (tx[2] - cur[2]));
                arc += seg;
                h5_path_buf_push_pt(pb, tx, r_end, gn_end);
                if (r_end < rmin) rmin = r_end;
                if (r_end > rmax) rmax = r_end;
            }
            term_cp = best_cp_i;
            term_atom = (best_at_i >= 0 && best_at_d <= 0.35) ? best_at_i : -1;
            if (term_atom < 0 && best_cp_i >= 0 && atom_xyz) {
                for (int32_t a = 0; a < n_atoms; ++a) {
                    double dx = cps[best_cp_i].xyz[0] - atom_xyz[3 * a + 0];
                    double dy = cps[best_cp_i].xyz[1] - atom_xyz[3 * a + 1];
                    double dz = cps[best_cp_i].xyz[2] - atom_xyz[3 * a + 2];
                    if (sqrt(dx * dx + dy * dy + dz * dz) <= 0.30) { term_atom = a; break; }
                }
            }
            converged = 1;
            break;
        }

        double r1 = 0.0, g1[3] = {0.0, 0.0, 0.0};
        if (src->eval(src->user, cur, 2, scr, &r1, g1, NULL) != AIM_OK) break;
        double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
        if (!(gn1 > 1e-14) || !isfinite(gn1)) break;

        double h = fmin(init_step, fmax(0.004, 0.35 * dmin));
        double mid[3] = {
            cur[0] + 0.5 * h * g1[0] / gn1,
            cur[1] + 0.5 * h * g1[1] / gn1,
            cur[2] + 0.5 * h * g1[2] / gn1
        };
        double r2 = 0.0, g2[3] = {0.0, 0.0, 0.0};
        double dx_u = g1[0] / gn1, dy_u = g1[1] / gn1, dz_u = g1[2] / gn1;
        if (src->eval(src->user, mid, 2, scr, &r2, g2, NULL) == AIM_OK) {
            double gn2 = sqrt(g2[0] * g2[0] + g2[1] * g2[1] + g2[2] * g2[2]);
            if (gn2 > 1e-14 && isfinite(gn2)) {
                dx_u = g2[0] / gn2; dy_u = g2[1] / gn2; dz_u = g2[2] / gn2;
            }
        }
        cur[0] += h * dx_u;
        cur[1] += h * dy_u;
        cur[2] += h * dz_u;
        double r_n = 0.0, g_n[3] = {0.0, 0.0, 0.0};
        if (src->eval(src->user, cur, 2, scr, &r_n, g_n, NULL) != AIM_OK) break;
        double gn_n = sqrt(g_n[0] * g_n[0] + g_n[1] * g_n[1] + g_n[2] * g_n[2]);
        arc += h;
        h5_path_buf_push_pt(pb, cur, r_n, gn_n);
        if (r_n < rmin) rmin = r_n;
        if (r_n > rmax) rmax = r_n;
    }

    if (pb->oom) return AIM_ERR_NOMEM;
    aim_h5_traced_path_meta *m = &pb->paths[pb->n_paths++];
    m->path_kind = path_kind;
    m->source_cp_index = source_cp_index;
    m->branch_sign = branch_sign;
    m->terminus_atom_index = term_atom;
    m->terminus_cp_index = term_cp;
    m->n_points = pb->n_pts - pt_off;
    m->point_offset = pt_off;
    m->converged = converged;
    m->arc_length_bohr = arc;
    m->min_rho = rmin;
    m->max_rho = rmax;
    return AIM_OK;
}

static int32_t aimh5_trace_source_paths_and_write(
    const char *h5_path, const aim_density_source *src,
    int32_t n_atoms, const double *atom_xyz, int32_t n_cps, const aim_cp *cps)
{
    if (!src || !src->eval) return AIM_ERR_ARG;
    size_t nscr = (size_t)(src->n_scratch > 0 ? src->n_scratch : 1);
    double *scr = (double *)calloc(nscr, sizeof(double));
    if (!scr) return AIM_ERR_NOMEM;

    h5_path_buf pb;
    memset(&pb, 0, sizeof(pb));

    /* 1. Trace both ascending branches (-1 and +1) from every (3,-1) bond critical point */
    for (int32_t i = 0; i < n_cps && !pb.oom; ++i) {
        if (cps[i].type != AIM_CP_BOND) continue;
        double r_bcp = 0.0, g_bcp[3] = {0.0}, H[9] = {0.0}, eigs[3] = {0.0}, V[9] = {0.0};
        if (src->eval(src->user, cps[i].xyz, 2, scr, &r_bcp, g_bcp, H) != AIM_OK) continue;
        aim_jacobi_sym(3, H, eigs, V);
        double dir[3] = {V[0 * 3 + 2], V[1 * 3 + 2], V[2 * 3 + 2]};
        double dn = sqrt(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);
        if (dn <= 1e-14) { dir[0] = 0.0; dir[1] = 0.0; dir[2] = 1.0; }
        else { dir[0] /= dn; dir[1] /= dn; dir[2] /= dn; }
        for (int sgn_i = 0; sgn_i < 2; ++sgn_i) {
            int32_t bsgn = (sgn_i == 0) ? -1 : 1;
            double dvec[3] = {bsgn * dir[0], bsgn * dir[1], bsgn * dir[2]};
            (void)aimh5_trace_one_rk2(
                src, scr, cps[i].xyz, dvec, 0.02, 2000,
                n_atoms, atom_xyz, n_cps, cps,
                AIM_H5_PATH_BOND_BRANCH, i, bsgn, &pb);
        }
    }

    /* 2. Trace 6 cardinal basin-flow diagnostic rays around each nucleus */
    static const double dirs6[6][3] = {
        {1,0,0}, {-1,0,0}, {0,1,0}, {0,-1,0}, {0,0,1}, {0,0,-1}
    };
    if (atom_xyz && n_atoms > 0) {
        for (int32_t a = 0; a < n_atoms && !pb.oom; ++a) {
            for (int d = 0; d < 6 && !pb.oom; ++d) {
                double x0[3] = {
                    atom_xyz[3 * a + 0] + 0.40 * dirs6[d][0],
                    atom_xyz[3 * a + 1] + 0.40 * dirs6[d][1],
                    atom_xyz[3 * a + 2] + 0.40 * dirs6[d][2]
                };
                (void)aimh5_trace_one_rk2(
                    src, scr, x0, NULL, 0.05, 400,
                    n_atoms, atom_xyz, n_cps, cps,
                    AIM_H5_PATH_BASIN_FLOW_RAY, a, d, &pb);
            }
        }
    }

    int32_t rc = pb.oom ? AIM_ERR_NOMEM
                        : aim_h5_write_traced_paths(
                              h5_path, pb.n_paths, pb.paths, pb.n_pts, pb.xyz, pb.rho, pb.gn);
    h5_path_buf_free(&pb);
    free(scr);
    return rc;
}

static int32_t aimh5_write_debug_telemetry(
    const char *h5_path,
    const aim_cp_search_report *cp_rep,
    const aim_multipole_approx_density_report *mad_rep,
    int32_t is_4c,
    int32_t n_threads,
    double t_cp,
    double t_ap,
    double t_paths,
    double t_basins,
    double t_tot,
    const aim_4c_iqa_report *r4c_opt)
{
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aimh5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }

    hid_t gdbg = aimh5_h5_ensure_group(g_aim, "debug");
    int ok = (gdbg >= 0) && aimh5_h5_replace_i32_scalar(g_aim, "has_debug", 1);
    if (ok) {
        aimh5_h5_delete_if_exists(gdbg, "cp_search");
        hid_t gcp = aimh5_h5_group_create(gdbg, "cp_search");
        if (gcp < 0) {
            ok = 0;
        } else {
            hsize_t d3[1] = {3};
            ok = aimh5_h5_replace_i32_scalar(gcp, "status_flags", cp_rep->status_flags) &&
                 aimh5_h5_replace_i32_scalar(gcp, "rounds", cp_rep->rounds) &&
                 aimh5_h5_replace_i64_scalar(gcp, "n_seeds", cp_rep->n_seeds) &&
                 aimh5_h5_replace_i64_scalar(gcp, "n_unconverged", cp_rep->n_unconverged) &&
                 aimh5_h5_replace_i64_scalar(gcp, "n_left_region", cp_rep->n_left_region) &&
                 aimh5_h5_replace_i64_scalar(gcp, "n_below_floor", cp_rep->n_below_floor) &&
                 aimh5_h5_replace_f64_scalar(gcp, "rho_floor", cp_rep->rho_floor) &&
                 aimh5_h5_replace_f64_arr(gcp, "box_lo", 1, d3, cp_rep->box_lo) &&
                 aimh5_h5_replace_f64_arr(gcp, "box_hi", 1, d3, cp_rep->box_hi) &&
                 aimh5_h5_replace_f64_scalar(gcp, "box_face_rho_max", cp_rep->box_face_rho_max);
            if (ok && mad_rep) {
                ok = aimh5_h5_replace_i32_scalar(gcp, "mad_used", mad_rep->used) &&
                     aimh5_h5_replace_i32_scalar(gcp, "mad_lmax", mad_rep->lmax) &&
                     aimh5_h5_replace_i32_scalar(gcp, "mad_fallback", mad_rep->fallback) &&
                     aimh5_h5_replace_i32_scalar(gcp, "mad_fallback_reason", mad_rep->fallback_reason) &&
                     aimh5_h5_replace_i64_scalar(gcp, "mad_n_eval_build", mad_rep->n_eval_build) &&
                     aimh5_h5_replace_i64_scalar(gcp, "mad_n_eval_validation", mad_rep->n_eval_validation) &&
                     aimh5_h5_replace_i64_scalar(gcp, "mad_n_eval_refine", mad_rep->n_eval_refine) &&
                     aimh5_h5_replace_i64_scalar(gcp, "mad_n_eval_zone", mad_rep->n_eval_zone) &&
                     aimh5_h5_replace_i64_scalar(gcp, "mad_n_eval_fallback", mad_rep->n_eval_fallback) &&
                     aimh5_h5_replace_i64_scalar(gcp, "mad_n_eval_total", mad_rep->n_eval_total) &&
                     aimh5_h5_replace_f64_scalar(gcp, "mad_error_rho", mad_rep->error_rho) &&
                     aimh5_h5_replace_f64_scalar(gcp, "mad_error_grad", mad_rep->error_grad) &&
                     aimh5_h5_replace_f64_scalar(gcp, "mad_zone_length", mad_rep->zone_length);
            }
            H5Gclose(gcp);
        }
    }
    if (ok) {
        aimh5_h5_delete_if_exists(gdbg, "basin_integration");
        hid_t gbi = aimh5_h5_group_create(gdbg, "basin_integration");
        if (gbi < 0) {
            ok = 0;
        } else {
            ok = aimh5_h5_replace_i32_scalar(gbi, "is_four_component", is_4c) &&
                 aimh5_h5_replace_i32_scalar(gbi, "n_threads", n_threads) &&
                 aimh5_h5_replace_f64_scalar(gbi, "wall_time_cp_sec", t_cp) &&
                 aimh5_h5_replace_f64_scalar(gbi, "wall_time_approx_sec", t_ap) &&
                 aimh5_h5_replace_f64_scalar(gbi, "wall_time_paths_sec", t_paths) &&
                 aimh5_h5_replace_f64_scalar(gbi, "wall_time_basins_sec", t_basins) &&
                 aimh5_h5_replace_f64_scalar(gbi, "wall_time_total_sec", t_tot);
            if (ok && r4c_opt) {
                ok = aimh5_h5_replace_i32_scalar(gbi, "n_sample_points", r4c_opt->n_sample_points) &&
                     aimh5_h5_replace_i32_scalar(gbi, "n_unconverged_basins", r4c_opt->n_unconverged_basins) &&
                     aimh5_h5_replace_f64_scalar(gbi, "closure_residual_N", r4c_opt->closure_residual_N) &&
                     aimh5_h5_replace_f64_scalar(gbi, "closure_residual_T_dirac", r4c_opt->closure_residual_T_dirac) &&
                     aimh5_h5_replace_f64_scalar(gbi, "closure_residual_V_ne", r4c_opt->closure_residual_V_ne) &&
                     aimh5_h5_replace_f64_scalar(gbi, "closure_residual_V_ee_coulomb", r4c_opt->closure_residual_V_ee_coulomb) &&
                     aimh5_h5_replace_f64_scalar(gbi, "closure_residual_V_ee_gaunt", r4c_opt->closure_residual_V_ee_gaunt) &&
                     aimh5_h5_replace_f64_scalar(gbi, "closure_residual_V_ee_breit_retard", r4c_opt->closure_residual_V_ee_breit_retard);
            }
            H5Gclose(gbi);
        }
    }
    if (gdbg >= 0) H5Gclose(gdbg);
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

static void aimh5_write_4c_extra_iqa(
    const char *h5_path, int32_t nat, const double *delta_ab, const aim_4c_iqa_report *r)
{
    if (!h5_path || nat <= 0) return;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aimh5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aimh5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) {
        hid_t giqa = aimh5_h5_group_open_opt(g_aim, "iqa");
        if (giqa >= 0) {
            if (delta_ab) {
                hsize_t d2[2] = {(hsize_t)nat, (hsize_t)nat};
                (void)aimh5_h5_replace_f64_arr(giqa, "4c_delta_ab", 2, d2, delta_ab);
            }
            if (r) {
                (void)aimh5_h5_replace_f64_scalar(giqa, "4c_ref_energy_total", r->ref_energy_total);
                (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_N", r->closure_residual_N);
                (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_T_dirac", r->closure_residual_T_dirac);
                (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ne", r->closure_residual_V_ne);
                (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ee_coulomb", r->closure_residual_V_ee_coulomb);
                (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ee_gaunt", r->closure_residual_V_ee_gaunt);
                (void)aimh5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ee_breit_retard", r->closure_residual_V_ee_breit_retard);
            }
            H5Gclose(giqa);
        }
    }
    aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
    aimh5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
}

static double aimh5_elapsed_sec(const struct timespec *t0, const struct timespec *t1)
{
    return (double)(t1->tv_sec - t0->tv_sec) + 1e-9 * (double)(t1->tv_nsec - t0->tv_nsec);
}

int32_t aim_h5_build_and_store_approx_density(
    aim_ctx *ctx, const char *h5_path, const aim_multipole_approx_density_options *options_opt)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;

    aim_ctx *own_ctx = NULL;
    aim_ctx *use_ctx = ctx;
    if (!use_ctx) {
        own_ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 0);
        use_ctx = own_ctx;
    }

    int32_t st = AIM_OK;
    aim_wfn *wfn = aim_wfn_load_file(h5_path, NULL, NULL, NULL, &st);
    aim_multipole_approx_density *ap = NULL;
    int32_t nat = 0;
    aim_wfx_4c_density *d4 = NULL;

    if (wfn) {
        nat = aim_wfn_natoms(wfn);
        ap = aim_multipole_approx_density_build_wfn(use_ctx, wfn, options_opt, &st);
    } else if (st == AIM_ERR_UNSUPPORTED) {
        int32_t st_4c = 0;
        char kind[64] = {0};
        if (aimh5_detect_4c_default_state(h5_path, &st_4c, kind, sizeof(kind))) {
            d4 = aim_wfx_4c_density_load_state(h5_path, st_4c, kind, &st);
            if (d4) {
                aim_density_source src;
                if (aim_wfx_4c_density_as_source(d4, &src) == AIM_OK) {
                    nat = src.n_centers;
                    ap = aim_multipole_approx_density_build_source(use_ctx, &src, options_opt, &st);
                }
            }
        }
    }

    if (!ap) {
        if (d4) aim_wfx_4c_density_destroy(d4);
        if (wfn) aim_wfn_destroy(wfn);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        return (st != AIM_OK) ? st : AIM_ERR_IO;
    }

    int32_t rc = aim_h5_write_approx_density(h5_path, ap, NULL, 0, NULL);
    if (rc == AIM_OK && nat > 0) {
        int32_t max_pk = 32 * nat + 64;
        aim_persistence_peak *pks = (aim_persistence_peak *)calloc((size_t)max_pk, sizeof(aim_persistence_peak));
        aim_persistence_report prep;
        memset(&prep, 0, sizeof(prep));
        if (pks) {
            int32_t rc_p = AIM_ERR_UNSUPPORTED;
            if (wfn) {
                rc_p = aim_persistence_superbasins_wfn(
                    use_ctx, wfn, options_opt, NULL, 0.0, 0.0, max_pk, pks, &prep);
            } else if (d4) {
                aim_density_source src;
                if (aim_wfx_4c_density_as_source(d4, &src) == AIM_OK) {
                    rc_p = aim_persistence_superbasins(
                        use_ctx, &src, ap, NULL, NULL, 0, NULL, 0.0, 0.0, max_pk, pks, &prep);
                }
            }
            if (rc_p == AIM_OK || rc_p == AIM_ERR_CONVERGE) {
                (void)aim_h5_write_persistence_tree(h5_path, prep.n_peaks, pks, &prep);
            }
            free(pks);
        }
    }

    aim_multipole_approx_density_destroy(ap);
    if (d4) aim_wfx_4c_density_destroy(d4);
    if (wfn) aim_wfn_destroy(wfn);
    if (own_ctx) aim_ctx_destroy(own_ctx);
    return rc;
}

static int32_t aimh5_run_project_4c(
    aim_ctx *use_ctx, const char *h5_path, int32_t compute_iqa,
    int32_t *n_cps_out, int32_t *n_atoms_out, const struct timespec *t0_total)
{
    int32_t st_4c = 0;
    char kind[64] = {0};
    if (!aimh5_detect_4c_default_state(h5_path, &st_4c, kind, sizeof(kind))) {
        return AIM_ERR_UNSUPPORTED;
    }

    int32_t st = AIM_OK;
    aim_wfx_4c_density *d4 = aim_wfx_4c_density_load_state(h5_path, st_4c, kind, &st);
    if (!d4) return (st != AIM_OK) ? st : AIM_ERR_PARSE;

    aim_density_source src;
    memset(&src, 0, sizeof(src));
    if (aim_wfx_4c_density_as_source(d4, &src) != AIM_OK || src.n_centers <= 0) {
        aim_wfx_4c_density_destroy(d4);
        return AIM_ERR_PARSE;
    }

    int32_t nat = src.n_centers;
    int32_t max_cps = 64 * nat + 256;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_4c_atom_iqa *a4c = (aim_4c_atom_iqa *)calloc((size_t)nat, sizeof(aim_4c_atom_iqa));
    double *delta_ab = (double *)calloc((size_t)nat * (size_t)nat, sizeof(double));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)nat, sizeof(aim_atom_result));
    aim_basin_error *errs = (aim_basin_error *)calloc((size_t)nat, sizeof(aim_basin_error));
    if (!cps || !a4c || !delta_ab || !atoms || !errs) {
        free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
        aim_wfx_4c_density_destroy(d4);
        return AIM_ERR_NOMEM;
    }

    struct timespec tc0, tc1, ta0, ta1, tp0, tp1, tb0, tb1, t1;
    aim_multipole_approx_density_options mad_opt = {2, 0, 0.0, 0.0, 0.0};
    aim_cp_search_report cp_rep;
    aim_multipole_approx_density_report mad_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    memset(&mad_rep, 0, sizeof(mad_rep));

    timespec_get(&tc0, TIME_UTC);
    int32_t rc_cp = aim_search_critical_points_multipole_approx_density_source(
        use_ctx, &src, NULL, &mad_opt, max_cps, cps, &cp_rep, &mad_rep);
    timespec_get(&tc1, TIME_UTC);
    if (rc_cp != AIM_OK && rc_cp != AIM_ERR_CONVERGE && rc_cp != AIM_ERR_RANGE) {
        free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
        aim_wfx_4c_density_destroy(d4);
        return rc_cp;
    }

    int32_t rc = aim_h5_write_topology(h5_path, cp_rep.n_written, cps, &cp_rep);
    if (rc == AIM_OK && n_cps_out) *n_cps_out = cp_rep.n_written;
    if (rc != AIM_OK) {
        free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
        aim_wfx_4c_density_destroy(d4);
        return rc;
    }

    timespec_get(&ta0, TIME_UTC);
    int32_t dummy_st = AIM_OK;
    aim_multipole_approx_density *ap = aim_multipole_approx_density_build_source(use_ctx, &src, &mad_opt, &dummy_st);
    if (ap) {
        (void)aim_h5_write_approx_density(h5_path, ap, &mad_rep, cp_rep.n_written, cps);
        int32_t max_pk = 32 * nat + 64;
        aim_persistence_peak *pks = (aim_persistence_peak *)calloc((size_t)max_pk, sizeof(aim_persistence_peak));
        aim_persistence_report prep;
        memset(&prep, 0, sizeof(prep));
        if (pks) {
            double n_elec_pers = 0.0;
            (void)aim_wfx_4c_density_get_state(d4, NULL, NULL, 0, NULL, NULL, &n_elec_pers, NULL);
            aim_density_source ap_src;
            const aim_density_source *pers_src = &src;
            if (n_elec_pers >= 50.0 && aim_multipole_approx_density_as_source(ap, &ap_src) == AIM_OK) {
                ap_src.n_centers = src.n_centers;
                ap_src.center_xyz = src.center_xyz;
                pers_src = &ap_src;
            }
            int32_t rc_p = aim_persistence_superbasins(
                use_ctx, pers_src, ap, NULL, NULL, cp_rep.n_written, cps, 0.0, 0.0, max_pk, pks, &prep);
            if (rc_p == AIM_OK || rc_p == AIM_ERR_CONVERGE) {
                (void)aim_h5_write_persistence_tree(h5_path, prep.n_peaks, pks, &prep);
            }
            free(pks);
        }
        aim_multipole_approx_density_destroy(ap);
    }
    timespec_get(&ta1, TIME_UTC);

    timespec_get(&tp0, TIME_UTC);
    (void)aimh5_trace_source_paths_and_write(h5_path, &src, nat, src.center_xyz, cp_rep.n_written, cps);
    timespec_get(&tp1, TIME_UTC);

    timespec_get(&tb0, TIME_UTC);
    double n_elec_4c = 0.0;
    (void)aim_wfx_4c_density_get_state(d4, NULL, NULL, 0, NULL, NULL, &n_elec_4c, NULL);
    aim_basin_flow_options fo;
    memset(&fo, 0, sizeof(fo));
    fo.density_cutoff = 1e-10;
    fo.flow_step_tolerance = 0.0;
    fo.population_tolerance = (n_elec_4c >= 50.0) ? 5e-3 : 1e-4;
    fo.max_angular_patches = 64;
    fo.max_radial_panels = (n_elec_4c >= 50.0) ? 7 : 16;

    aim_4c_iqa_report rep4c;
    memset(&rep4c, 0, sizeof(rep4c));
    int32_t rc_bas = AIM_OK;

    if (compute_iqa != AIM_H5_IQA_OFF) {
        uint32_t iqa_flags = AIM_4C_IQA_COULOMB | AIM_4C_IQA_GAUNT | AIM_4C_IQA_BREIT | AIM_4C_IQA_AOM;
        aim_4c_iqa_options iopt = {iqa_flags, 0, AIM_SYM_C1, NULL, NULL, &fo};
        rc_bas = aim_wfx_4c_iqa(use_ctx, d4, &iopt, nat, a4c, delta_ab, &rep4c);
        timespec_get(&tb1, TIME_UTC);

        if (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE || rep4c.n_atoms == nat) {
            double *e_intra = (double *)malloc((size_t)nat * sizeof(double));
            for (int32_t a = 0; a < nat; ++a) {
                atoms[a].atom_index = a4c[a].atom_index;
                atoms[a].nuclear_charge = a4c[a].nuclear_charge;
                memcpy(atoms[a].center, a4c[a].center, sizeof(atoms[a].center));
                atoms[a].N = a4c[a].N;
                atoms[a].q = a4c[a].q;
                memcpy(atoms[a].dipole, a4c[a].dipole, sizeof(atoms[a].dipole));
                atoms[a].volume = a4c[a].volume;
                atoms[a].G = a4c[a].T_dirac;
                atoms[a].K = a4c[a].T_dirac;
                atoms[a].L = 0.0;
                atoms[a].E_virial = -a4c[a].T_dirac;
                atoms[a].V_IQA = a4c[a].E_dcb - a4c[a].T_dirac;
                atoms[a].E_IQA = a4c[a].E_dcb;
                atoms[a].dV_surf = 0.0;
                atoms[a].lambda_loc = a4c[a].lambda_loc;
                if (e_intra) e_intra[a] = a4c[a].E_dcb;
                errs[a].radial_error_N = a4c[a].converged ? 0.0 : fabs(rep4c.closure_residual_N);
                errs[a].radial_error_L = 0.0;
                errs[a].n_points = (nat > 0 && rep4c.n_sample_points > 0) ? (rep4c.n_sample_points / nat) : 0;
                errs[a].n_unconverged_panels = a4c[a].converged ? 0 : 1;
            }
            rc = aim_h5_write_basins(h5_path, nat, atoms, errs, 1);
            if (rc == AIM_OK && n_atoms_out) *n_atoms_out = nat;
            if (rc == AIM_OK && e_intra) {
                aim_h5_iqa_data iqa4;
                memset(&iqa4, 0, sizeof(iqa4));
                iqa4.n_atoms = nat;
                iqa4.is_four_component = 1;
                iqa4.e_intra = e_intra;
                iqa4.atoms_4c = a4c;
                iqa4.report_4c = &rep4c;
                rc = aim_h5_write_iqa(h5_path, &iqa4);
                if (rc == AIM_OK) aimh5_write_4c_extra_iqa(h5_path, nat, delta_ab, &rep4c);
            }
            free(e_intra);
        } else if (rc_bas == AIM_ERR_UNSUPPORTED && compute_iqa == AIM_H5_IQA_AUTO) {
            compute_iqa = AIM_H5_IQA_OFF;
        } else {
            rc = rc_bas;
        }
    }

    if (compute_iqa == AIM_H5_IQA_OFF) {
        int32_t max_fb = nat + 16;
        aim_basin_flow_result *fb = (aim_basin_flow_result *)calloc((size_t)max_fb, sizeof(*fb));
        if (!fb) {
            free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
            aim_wfx_4c_density_destroy(d4);
            return AIM_ERR_NOMEM;
        }
        aim_density_basins_report frep;
        memset(&frep, 0, sizeof(frep));
        rc_bas = aim_integrate_density_basins_flow_source(use_ctx, &src, NULL, &fo, max_fb, fb, &frep);
        timespec_get(&tb1, TIME_UTC);

        rep4c.n_atoms = nat;
        rep4c.n_basins = frep.n_basins;
        rep4c.n_unconverged_basins = frep.n_unconverged_basins;
        rep4c.sum_N = frep.sum_N;
        rep4c.closure_residual_N = frep.closure_residual;

        if (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE || frep.n_basins > 0) {
            for (int32_t a = 0; a < nat; ++a) {
                atoms[a].atom_index = a;
                atoms[a].nuclear_charge = NAN;
                atoms[a].center[0] = src.center_xyz[3 * a + 0];
                atoms[a].center[1] = src.center_xyz[3 * a + 1];
                atoms[a].center[2] = src.center_xyz[3 * a + 2];
                atoms[a].N = NAN;
                atoms[a].q = NAN;
                atoms[a].dipole[0] = NAN; atoms[a].dipole[1] = NAN; atoms[a].dipole[2] = NAN;
                atoms[a].volume = NAN;
                atoms[a].G = NAN; atoms[a].K = NAN; atoms[a].L = 0.0;
                atoms[a].E_virial = NAN;
                atoms[a].V_IQA = NAN; atoms[a].E_IQA = NAN;
                atoms[a].dV_surf = 0.0;
                atoms[a].lambda_loc = NAN;
                errs[a].n_unconverged_panels = 1;
                for (int32_t k = 0; k < frep.n_basins; ++k) {
                    if (fb[k].atom_index == a) {
                        atoms[a].nuclear_charge = fb[k].nuclear_charge;
                        atoms[a].N = fb[k].N;
                        atoms[a].q = fb[k].q;
                        memcpy(atoms[a].dipole, fb[k].dipole, sizeof(atoms[a].dipole));
                        errs[a].radial_error_N = fb[k].estimated_error[0];
                        errs[a].radial_error_L = 0.0;
                        errs[a].n_points = fb[k].n_flow_steps;
                        errs[a].n_unconverged_panels = fb[k].converged ? 0 : 1;
                        break;
                    }
                }
            }
            rc = aim_h5_write_basins(h5_path, nat, atoms, errs, 0);
            if (rc == AIM_OK && n_atoms_out) *n_atoms_out = nat;
        } else {
            rc = rc_bas;
        }
        free(fb);
    }

    timespec_get(&t1, TIME_UTC);
    double wall_s = aimh5_elapsed_sec(t0_total, &t1);
    (void)aimh5_write_debug_telemetry(
        h5_path, &cp_rep, &mad_rep, 1, aim_ctx_num_threads(use_ctx),
        aimh5_elapsed_sec(&tc0, &tc1), aimh5_elapsed_sec(&ta0, &ta1),
        aimh5_elapsed_sec(&tp0, &tp1), aimh5_elapsed_sec(&tb0, &tb1), wall_s, &rep4c);

    if (rc == AIM_OK) {
        aim_h5_io_lock();
        H5E_auto2_t old_func = NULL; void *old_client = NULL;
        aimh5_silence_h5_errors_begin(&old_func, &old_client);
        hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t wrc = AIM_OK;
        g_aim = aimh5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &wrc);
        if (g_aim >= 0) {
            char ver_buf[32];
            snprintf(ver_buf, sizeof(ver_buf), "%d.%d.%d",
                     aim_version_major(), aim_version_minor(), aim_version_patch());
            const char *stat_str = (rc_cp == AIM_OK && rc_bas == AIM_OK && rep4c.n_unconverged_basins == 0)
                                       ? "completed"
                                       : "completed_with_warning";
            int ok = aimh5_h5_replace_str_scalar(g_aim, "status", stat_str) &&
                     aimh5_h5_replace_str_scalar(g_aim, "engine_version", ver_buf) &&
                     aimh5_h5_replace_f64_scalar(g_aim, "wall_time_sec", wall_s);
            if (!ok) rc = AIM_ERR_IO;
        } else {
            rc = wrc;
        }
        aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
    }

    free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
    aim_wfx_4c_density_destroy(d4);
    if (rc != AIM_OK) return rc;
    return (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE)
               ? (rc_bas != AIM_OK ? rc_bas : rc_cp)
               : rc_bas;
}

int32_t aim_h5_run_project(
    aim_ctx *ctx, const char *h5_path, int32_t compute_iqa, int32_t populate_integrals,
    int32_t *n_cps_out, int32_t *n_atoms_out)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    if (n_cps_out) *n_cps_out = 0;
    if (n_atoms_out) *n_atoms_out = 0;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;

    struct timespec t0, tc0, tc1, ta0, ta1, tp0, tp1, tb0, tb1, t1;
    timespec_get(&t0, TIME_UTC);

    aim_ctx *own_ctx = NULL;
    aim_ctx *use_ctx = ctx;
    if (!use_ctx) {
        own_ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 0);
        use_ctx = own_ctx;
    }

    int32_t fmt = 0, perm_rep = 0, st = 0;
    double ortho_err = 0.0;
    aim_wfn *wfn = aim_wfn_load_file(h5_path, &fmt, &ortho_err, &perm_rep, &st);
    if (!wfn) {
        if (st == AIM_ERR_UNSUPPORTED) {
            int32_t rc4 = aimh5_run_project_4c(use_ctx, h5_path, compute_iqa, n_cps_out, n_atoms_out, &t0);
            if (own_ctx) aim_ctx_destroy(own_ctx);
            return rc4;
        }
        if (own_ctx) aim_ctx_destroy(own_ctx);
        return (st != AIM_OK) ? st : AIM_ERR_IO;
    }

    int32_t nat = aim_wfn_natoms(wfn);
    if (nat <= 0) {
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_wfn_destroy(wfn);
        return AIM_ERR_PARSE;
    }

    int32_t max_cps = 64 * nat + 256;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)nat, sizeof(aim_atom_result));
    aim_basin_error *errs = (aim_basin_error *)calloc((size_t)nat, sizeof(aim_basin_error));
    if (!cps || !atoms || !errs) {
        free(cps); free(atoms); free(errs);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_wfn_destroy(wfn);
        return AIM_ERR_NOMEM;
    }

    aim_multipole_approx_density_report mad_rep;
    memset(&mad_rep, 0, sizeof(mad_rep));
    aim_cp_search_report mad_cp_rep;
    memset(&mad_cp_rep, 0, sizeof(mad_cp_rep));
    (void)aim_search_critical_points_multipole_approx_density(
        use_ctx, wfn, NULL, NULL, max_cps, cps, &mad_cp_rep, &mad_rep);

    aim_cp_search_report cp_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    timespec_get(&tc0, TIME_UTC);
    int32_t rc_cp = aim_search_critical_points(use_ctx, wfn, NULL, max_cps, cps, &cp_rep);
    timespec_get(&tc1, TIME_UTC);
    if (rc_cp != AIM_OK && rc_cp != AIM_ERR_CONVERGE && rc_cp != AIM_ERR_RANGE) {
        free(cps); free(atoms); free(errs);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_wfn_destroy(wfn);
        return rc_cp;
    }
    int32_t rc = aim_h5_write_topology(h5_path, cp_rep.n_written, cps, &cp_rep);
    if (rc == AIM_OK && n_cps_out) *n_cps_out = cp_rep.n_written;
    if (rc != AIM_OK) {
        free(cps); free(atoms); free(errs);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_wfn_destroy(wfn);
        return rc;
    }

    timespec_get(&ta0, TIME_UTC);
    int32_t dummy_st = AIM_OK;
    aim_multipole_approx_density *ap = aim_multipole_approx_density_build_wfn(use_ctx, wfn, NULL, &dummy_st);
    if (ap) {
        (void)aim_h5_write_approx_density(h5_path, ap, &mad_rep, cp_rep.n_written, cps);
        int32_t max_pk = 32 * nat + 64;
        aim_persistence_peak *pks = (aim_persistence_peak *)calloc((size_t)max_pk, sizeof(aim_persistence_peak));
        aim_persistence_report prep;
        memset(&prep, 0, sizeof(prep));
        if (pks) {
            int32_t rc_p = aim_persistence_superbasins_wfn(
                use_ctx, wfn, NULL, NULL, 0.0, 0.0, max_pk, pks, &prep);
            if (rc_p == AIM_OK || rc_p == AIM_ERR_CONVERGE) {
                (void)aim_h5_write_persistence_tree(h5_path, prep.n_peaks, pks, &prep);
            }
            free(pks);
        }
        aim_multipole_approx_density_destroy(ap);
    }
    timespec_get(&ta1, TIME_UTC);

    timespec_get(&tp0, TIME_UTC);
    {
        aim_density_source wsrc;
        memset(&wsrc, 0, sizeof(wsrc));
        wsrc.eval = aim_mad_wfn_eval;
        wsrc.user = (void *)wfn;
        wsrc.n_scratch = 10 * (aim_int)(wfn->nao > 0 ? wfn->nao : 1);
        wsrc.n_centers = nat;
        wsrc.center_xyz = wfn->atom_xyz;
        (void)aimh5_trace_source_paths_and_write(
            h5_path, &wsrc, nat, wfn->atom_xyz, cp_rep.n_written, cps);
    }
    timespec_get(&tp1, TIME_UTC);

    int32_t try_iqa = (compute_iqa != AIM_H5_IQA_OFF) ? 1 : 0;
    int32_t got_iqa = try_iqa;
    timespec_get(&tb0, TIME_UTC);
    int32_t rc_bas = aim_integrate_basins_tol(use_ctx, wfn, 14, 28, 1e-4, 1e-4, try_iqa, atoms, errs);
    if (rc_bas == AIM_ERR_UNSUPPORTED && compute_iqa == AIM_H5_IQA_AUTO) {
        got_iqa = 0;
        rc_bas = aim_integrate_basins_tol(use_ctx, wfn, 14, 28, 1e-4, 1e-4, 0, atoms, errs);
    }
    timespec_get(&tb1, TIME_UTC);
    if (rc_bas != AIM_OK && rc_bas != AIM_ERR_CONVERGE) {
        free(cps); free(atoms); free(errs);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_wfn_destroy(wfn);
        return rc_bas;
    }
    rc = aim_h5_write_basins(h5_path, nat, atoms, errs, got_iqa);
    if (rc == AIM_OK && n_atoms_out) *n_atoms_out = nat;

    if (rc == AIM_OK && got_iqa) {
        double *e_intra = (double *)malloc((size_t)nat * sizeof(double));
        if (!e_intra) {
            rc = AIM_ERR_NOMEM;
        } else {
            for (int32_t a = 0; a < nat; ++a) e_intra[a] = atoms[a].E_IQA;
            aim_h5_iqa_data iqa_d;
            memset(&iqa_d, 0, sizeof(iqa_d));
            iqa_d.n_atoms = nat;
            iqa_d.is_four_component = 0;
            iqa_d.e_intra = e_intra;
            rc = aim_h5_write_iqa(h5_path, &iqa_d);
            free(e_intra);
        }
    }

    if (rc == AIM_OK && populate_integrals > 0) {
        rc = aim_h5_populate_md_integrals(use_ctx, wfn, h5_path, (populate_integrals > 1) ? 1 : 0, 1, 1e-13);
    }

    timespec_get(&t1, TIME_UTC);
    double wall_s = aimh5_elapsed_sec(&t0, &t1);
    if (rc == AIM_OK) {
        (void)aimh5_write_debug_telemetry(
            h5_path, &cp_rep, &mad_rep, 0, aim_ctx_num_threads(use_ctx),
            aimh5_elapsed_sec(&tc0, &tc1), aimh5_elapsed_sec(&ta0, &ta1),
            aimh5_elapsed_sec(&tp0, &tp1), aimh5_elapsed_sec(&tb0, &tb1), wall_s, NULL);
    }

    if (rc == AIM_OK) {
        aim_h5_io_lock();
        H5E_auto2_t old_func = NULL; void *old_client = NULL;
        aimh5_silence_h5_errors_begin(&old_func, &old_client);
        hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0;
        g_aim = aimh5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
        if (g_aim >= 0) {
            char ver_buf[32];
            snprintf(ver_buf, sizeof(ver_buf), "%d.%d.%d",
                     aim_version_major(), aim_version_minor(), aim_version_patch());
            const char *stat_str = (rc_cp == AIM_OK && rc_bas == AIM_OK) ? "completed" : "completed_with_warning";
            int ok = aimh5_h5_replace_str_scalar(g_aim, "status", stat_str) &&
                     aimh5_h5_replace_str_scalar(g_aim, "engine_version", ver_buf) &&
                     aimh5_h5_replace_f64_scalar(g_aim, "wall_time_sec", wall_s);
            if (!ok) rc = AIM_ERR_IO;
        }
        aimh5_close_mol_handles(fid, mol, close_mol, g_aim);
        aimh5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
    }

    free(cps); free(atoms); free(errs);
    if (own_ctx) aim_ctx_destroy(own_ctx);
    aim_wfn_destroy(wfn);
    return (rc != AIM_OK) ? rc : (rc_bas != AIM_OK ? rc_bas : rc_cp);
}

int32_t aim_h5_run_all_molecules(
    aim_ctx *ctx, const char *h5_path, int32_t compute_iqa, int32_t populate_integrals,
    int32_t *n_done_out)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    if (n_done_out) *n_done_out = 0;
    int32_t cnt = 0;
    int32_t rc = aim_h5_molecule_count(h5_path, &cnt);
    if (rc != AIM_OK) return rc;
    if (cnt <= 0) return AIM_OK;

    aim_ctx *own_ctx = NULL;
    aim_ctx *use_ctx = ctx;
    if (!use_ctx) {
        own_ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 0);
        use_ctx = own_ctx;
    }

    int32_t done = 0;
    int32_t first_err = AIM_OK;
    for (int32_t i = 0; i < cnt; ++i) {
        char mid[260] = {0};
        rc = aim_h5_molecule_id(h5_path, i, (int32_t)sizeof(mid), mid);
        if (rc != AIM_OK) { if (first_err == AIM_OK) first_err = rc; continue; }
        char spec[1400];
        if (strcmp(mid, "default") == 0) {
            snprintf(spec, sizeof(spec), "%s", h5_path);
        } else {
            snprintf(spec, sizeof(spec), "%s#%s", h5_path, mid);
        }
        int32_t ncps = 0, nat = 0;
        int32_t rcm = aim_h5_run_project(use_ctx, spec, compute_iqa, populate_integrals, &ncps, &nat);
        if (rcm == AIM_OK || rcm == AIM_ERR_CONVERGE) {
            ++done;
        }
        if (rcm != AIM_OK && (first_err == AIM_OK || first_err == AIM_ERR_CONVERGE)) {
            first_err = rcm;
        }
    }
    if (own_ctx) aim_ctx_destroy(own_ctx);
    if (n_done_out) *n_done_out = done;
    return first_err;
}

#endif /* AIM_HAVE_HDF5 */
