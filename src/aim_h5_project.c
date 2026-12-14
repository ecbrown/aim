/*
 * aim_h5_project.c — aim_h5 v1.0 /integrals, /approx_density, /aim & Project Drivers
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#ifdef AIM_HAVE_HDF5

static int aim_h5_set_integrals_header(
    hid_t gint, const char *basis_space, int32_t n_basis, const char *provider_opt, double core_energy_opt)
{
    int ok = aim_h5_h5_replace_i32_scalar(gint, "has_integrals", 1) &&
             aim_h5_h5_replace_str_scalar(gint, "basis_space", basis_space) &&
             aim_h5_h5_replace_i32_scalar(gint, "n_basis", n_basis) &&
             aim_h5_h5_replace_str_scalar(gint, "eri_notation", "chemist_pq_rs");
    if (ok && provider_opt && *provider_opt) {
        ok = aim_h5_h5_replace_str_scalar(gint, "provider", provider_opt);
    }
    if (ok && isfinite(core_energy_opt)) {
        ok = aim_h5_h5_replace_f64_scalar(gint, "core_energy_hartree", core_energy_opt);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gint = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    gint = aim_h5_open_mol_subgroup_rw_locked(h5_path, "integrals", &fid, &mol, &close_mol, &rc);
    if (gint < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    int ok = aim_h5_set_integrals_header(
        gint, ints1e->basis_space, ints1e->n_basis, ints1e->provider, ints1e->core_energy_hartree);
    hid_t g1e = ok ? aim_h5_h5_ensure_group(gint, "one_electron") : -1;
    if (g1e < 0) ok = 0;

    hsize_t d2[2] = {(hsize_t)ints1e->n_basis, (hsize_t)ints1e->n_basis};
    hsize_t d3_vec[3] = {3, (hsize_t)ints1e->n_basis, (hsize_t)ints1e->n_basis};
    hsize_t d3_quad[3] = {6, (hsize_t)ints1e->n_basis, (hsize_t)ints1e->n_basis};
    hsize_t d_org[1] = {3};
    if (ok && ints1e->overlap)            ok = aim_h5_h5_replace_f64_arr(g1e, "overlap", 2, d2, ints1e->overlap);
    if (ok && ints1e->kinetic)            ok = aim_h5_h5_replace_f64_arr(g1e, "kinetic", 2, d2, ints1e->kinetic);
    if (ok && ints1e->nuclear_attraction) ok = aim_h5_h5_replace_f64_arr(g1e, "nuclear_attraction", 2, d2, ints1e->nuclear_attraction);
    if (ok && ints1e->ecp)                ok = aim_h5_h5_replace_f64_arr(g1e, "ecp", 2, d2, ints1e->ecp);
    if (ok && ints1e->core_hamiltonian)   ok = aim_h5_h5_replace_f64_arr(g1e, "core_hamiltonian", 2, d2, ints1e->core_hamiltonian);
    if (ok && ints1e->fock)               ok = aim_h5_h5_replace_f64_arr(g1e, "fock", 2, d2, ints1e->fock);
    if (ok && ints1e->multipole_origin)   ok = aim_h5_h5_replace_f64_arr(g1e, "multipole_origin_bohr", 1, d_org, ints1e->multipole_origin);
    if (ok && ints1e->dipole)             ok = aim_h5_h5_replace_f64_arr(g1e, "dipole", 3, d3_vec, ints1e->dipole);
    if (ok && ints1e->quadrupole)         ok = aim_h5_h5_replace_f64_arr(g1e, "quadrupole", 3, d3_quad, ints1e->quadrupole);

    if (g1e >= 0) H5Gclose(g1e);
    aim_h5_close_mol_handles(fid, mol, close_mol, gint);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

int32_t aim_h5_read_core_energy(const char *h5_path, double *core_energy_out)
{
    if (!h5_path || !*h5_path || !core_energy_out) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t gint = aim_h5_open_mol_subgroup_ro_locked(h5_path, "integrals", &fid, &mol, &close_mol, &open_rc);
    if (gint < 0 && fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    if (gint >= 0) {
        double val = 0.0;
        if (aim_h5_h5_get_f64_scalar(gint, "core_energy_hartree", &val)) {
            *core_energy_out = val;
            rc = AIM_OK;
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, gint);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t gint = aim_h5_open_mol_subgroup_ro_locked(h5_path, "integrals", &fid, &mol, &close_mol, &open_rc);
    if (gint < 0 && fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    if (gint >= 0) {
        int is_rel = (strcmp(matrix_name, "overlap_large") == 0 ||
                      strcmp(matrix_name, "overlap_small") == 0 ||
                      strcmp(matrix_name, "linear_momentum_ls") == 0);
        hid_t gsub = aim_h5_h5_group_open_opt(gint, is_rel ? "relativistic" : "one_electron");
        if (gsub < 0 && !is_rel) gsub = aim_h5_h5_group_open_opt(gint, "relativistic");
        if (gsub >= 0) {
            int rk = 0;
            hsize_t dims[8] = {0};
            size_t tot = 0;
            if (aim_h5_h5_get_dset_dims(gsub, matrix_name, &rk, dims, &tot) && (rk == 2 || rk == 3)) {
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
                    double *tmp = aim_h5_h5_read_f64_all(gsub, matrix_name, NULL, NULL, &tot);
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
    aim_h5_close_mol_handles(fid, mol, close_mol, gint);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gint = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    gint = aim_h5_open_mol_subgroup_rw_locked(h5_path, "integrals", &fid, &mol, &close_mol, &rc);
    if (gint < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    int ok = aim_h5_set_integrals_header(gint, basis_space, n_basis, NULL, NAN);
    aim_h5_h5_delete_if_exists(gint, "two_electron");
    hid_t g2e = ok ? aim_h5_h5_group_create(gint, "two_electron") : -1;
    if (g2e < 0) ok = 0;
    if (ok) {
        ok = aim_h5_h5_put_str_scalar(g2e, "storage_mode", "sparse_coo") &&
             aim_h5_h5_put_f64_scalar(g2e, "screening_threshold", tau) &&
             aim_h5_h5_replace_i64_scalar(g2e, "n_nonzero", (int64_t)n_nonzero) &&
             aim_h5_h5_put_i32_scalar(g2e, "symmetry_fold", symmetry_fold);
        if (ok && n_nonzero > 0) {
            hsize_t d_idx[2] = {(hsize_t)n_nonzero, 4};
            hsize_t d_val[1] = {(hsize_t)n_nonzero};
            ok = aim_h5_h5_put_i32_arr(g2e, "indices", 2, d_idx, indices_pqrs_0based) &&
                 aim_h5_h5_put_f64_arr(g2e, "values_re", 1, d_val, values_re);
            if (ok && values_im) {
                ok = aim_h5_h5_put_f64_arr(g2e, "values_im", 1, d_val, values_im);
            }
        }
    }
    if (g2e >= 0) H5Gclose(g2e);
    aim_h5_close_mol_handles(fid, mol, close_mol, gint);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gint = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    gint = aim_h5_open_mol_subgroup_rw_locked(h5_path, "integrals", &fid, &mol, &close_mol, &rc);
    if (gint < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    int ok = aim_h5_set_integrals_header(gint, basis_space, n_basis, NULL, NAN);
    aim_h5_h5_delete_if_exists(gint, "two_electron");
    hid_t g2e = ok ? aim_h5_h5_group_create(gint, "two_electron") : -1;
    if (g2e < 0) ok = 0;
    if (ok) {
        hsize_t d4[4] = {(hsize_t)n_basis, (hsize_t)n_basis, (hsize_t)n_basis, (hsize_t)n_basis};
        ok = aim_h5_h5_put_str_scalar(g2e, "storage_mode", "dense") &&
             aim_h5_h5_put_f64_scalar(g2e, "screening_threshold", tau) &&
             aim_h5_h5_put_f64_arr(g2e, "eri_re", 4, d4, eri_dense_chemist);
    }
    if (g2e >= 0) H5Gclose(g2e);
    aim_h5_close_mol_handles(fid, mol, close_mol, gint);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gint = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    gint = aim_h5_open_mol_subgroup_rw_locked(h5_path, "integrals", &fid, &mol, &close_mol, &rc);
    if (gint < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    int ok = aim_h5_set_integrals_header(gint, basis_space, n_basis, NULL, NAN);
    aim_h5_h5_delete_if_exists(gint, "two_electron");
    hid_t g2e = ok ? aim_h5_h5_group_create(gint, "two_electron") : -1;
    if (g2e < 0) ok = 0;
    if (ok) {
        hsize_t df[3] = {(hsize_t)n_fit, (hsize_t)n_basis, (hsize_t)n_basis};
        ok = aim_h5_h5_put_str_scalar(g2e, "storage_mode", "cholesky_df") &&
             aim_h5_h5_put_i32_scalar(g2e, "n_fit", n_fit) &&
             aim_h5_h5_put_f64_scalar(g2e, "max_residual", max_residual) &&
             aim_h5_h5_put_f64_arr(g2e, "factors_re", 3, df, factors_re);
    }
    if (g2e >= 0) H5Gclose(g2e);
    aim_h5_close_mol_handles(fid, mol, close_mol, gint);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

static void aim_h5_set_eri_8fold(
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t gint = aim_h5_open_mol_subgroup_ro_locked(h5_path, "integrals", &fid, &mol, &close_mol, &open_rc);
    if (gint < 0 && fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    if (gint >= 0) {
        int32_t n_basis = 0;
        if (aim_h5_h5_get_i32_scalar(gint, "n_basis", &n_basis) && n_basis > 0) {
            hid_t g2e = aim_h5_h5_group_open_opt(gint, "two_electron");
            if (g2e >= 0) {
                char mode[32] = {0};
                if (aim_h5_h5_get_str_scalar(g2e, "storage_mode", mode, sizeof(mode)) &&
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
                        double *buf = aim_h5_h5_read_f64_all(g2e, "eri_re", NULL, NULL, &nr);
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
                        if (!aim_h5_h5_get_i64_scalar(g2e, "n_nonzero", &nnz)) {
                            int32_t nnz32 = 0;
                            if (aim_h5_h5_get_i32_scalar(g2e, "n_nonzero", &nnz32)) nnz = nnz32;
                            else nnz = -1;
                        }
                        (void)aim_h5_h5_get_i32_scalar(g2e, "symmetry_fold", &fold);
                        if (nnz < 0 || (fold != 1 && fold != 8)) {
                            rc = AIM_ERR_PARSE;
                        } else if (nnz == 0) {
                            memset(eri_out, 0, n4 * sizeof(double));
                            rc = AIM_OK;
                        } else {
                            size_t ni = 0, nv = 0;
                            int32_t *idx = aim_h5_h5_read_i32_all(g2e, "indices", NULL, NULL, &ni);
                            double *val = aim_h5_h5_read_f64_all(g2e, "values_re", NULL, NULL, &nv);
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
                                        aim_h5_set_eri_8fold(eri_out, un, p, q, r, s, val[k]);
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
                        double *B = aim_h5_h5_read_f64_all(g2e, "factors_re", NULL, NULL, &nf);
                        if (aim_h5_h5_get_i32_scalar(g2e, "n_fit", &n_fit) && n_fit > 0 && B &&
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
    aim_h5_close_mol_handles(fid, mol, close_mol, gint);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, gint = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    gint = aim_h5_open_mol_subgroup_rw_locked(h5_path, "integrals", &fid, &mol, &close_mol, &rc);
    if (gint < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    aim_h5_h5_delete_if_exists(gint, "atomic_overlap");
    hid_t gaom = aim_h5_h5_group_create(gint, "atomic_overlap");
    int ok = (gaom >= 0);
    if (ok) {
        hsize_t da[3] = {(hsize_t)n_basins, (hsize_t)n_orb, (hsize_t)n_orb};
        ok = aim_h5_h5_replace_i32_scalar(gint, "has_integrals", 1) &&
             aim_h5_h5_put_str_scalar(gaom, "basis_space", basis_space) &&
             aim_h5_h5_put_i32_scalar(gaom, "n_basins", n_basins) &&
             aim_h5_h5_put_i32_scalar(gaom, "n_orb", n_orb) &&
             aim_h5_h5_put_f64_arr(gaom, "aom_re", 3, da, aom_re);
        if (ok && aom_im) {
            ok = aim_h5_h5_put_f64_arr(gaom, "aom_im", 3, da, aom_im);
        }
    }
    if (gaom >= 0) H5Gclose(gaom);
    aim_h5_close_mol_handles(fid, mol, close_mol, gint);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t gint = aim_h5_open_mol_subgroup_ro_locked(h5_path, "integrals", &fid, &mol, &close_mol, &open_rc);
    if (gint < 0 && fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    if (gint >= 0) {
        hid_t gaom = aim_h5_h5_group_open_opt(gint, "atomic_overlap");
        if (gaom >= 0) {
            int32_t nb = 0, no = 0;
            if (aim_h5_h5_get_i32_scalar(gaom, "n_basins", &nb) && nb > 0 &&
                aim_h5_h5_get_i32_scalar(gaom, "n_orb", &no) && no > 0) {
                int has_im = aim_h5_h5_link_exists(gaom, "aom_im") ? 1 : 0;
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
                    double *re = aom_re_out ? aim_h5_h5_read_f64_all(gaom, "aom_re", NULL, NULL, &nre) : NULL;
                    double *im = (aom_im_out && has_im) ? aim_h5_h5_read_f64_all(gaom, "aom_im", NULL, NULL, &nim) : NULL;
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
    aim_h5_close_mol_handles(fid, mol, close_mol, gint);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_report_progress(ctx, "integrals", 0.0, 0, include_2e ? 2 : 1, "1e McMurchie-Davidson");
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
    if (rc != AIM_OK || !include_2e) {
        if (rc == AIM_OK) aim_report_progress(ctx, "integrals", 1.0, 1, 1, "1e integrals written");
        return rc;
    }

    if ((uint64_t)nao > 128u) return AIM_ERR_RANGE;
    aim_report_progress(ctx, "integrals", 0.4, 1, 2, "2e ERI tensor");
    size_t n4 = n2 * n2;
    double *eri = (double *)calloc(n4, sizeof(double));
    if (!eri) return AIM_ERR_NOMEM;
    rc = aim_md_int2e_full(ctx, wfn, eri);
    if (rc == AIM_OK) {
        rc = aim_h5_write_eri(h5_path, bspace, nao, tau, as_sparse_coo, eri);
    }
    free(eri);
    if (rc == AIM_OK) aim_report_progress(ctx, "integrals", 1.0, 2, 2, "1e + 2e integrals written");
    return rc;
}


int32_t aim_h5_write_topology(
    const char *h5_path, int32_t n_cps, const aim_cp *cps, const aim_cp_search_report *report_opt)
{
    if (!h5_path || !*h5_path || n_cps < 0 || (n_cps > 0 && !cps)) return AIM_ERR_ARG;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    aim_h5_h5_delete_if_exists(g_aim, "topology");
    hid_t gtop = aim_h5_h5_group_create(g_aim, "topology");
    int ok = (gtop >= 0) && aim_h5_h5_replace_i32_scalar(g_aim, "has_topology", 1) &&
             aim_h5_h5_replace_i32_scalar(gtop, "n_cps", n_cps);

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
            ok = aim_h5_h5_replace_f64_arr(gtop, "xyz", 2, d2, xyz) &&
                 aim_h5_h5_replace_f64_arr(gtop, "rho", 1, d1, rho) &&
                 aim_h5_h5_replace_f64_arr(gtop, "grad_norm", 1, d1, gn) &&
                 aim_h5_h5_replace_f64_arr(gtop, "hess_eig", 2, d2, he) &&
                 aim_h5_h5_replace_f64_arr(gtop, "laplacian", 1, d1, lap) &&
                 aim_h5_h5_replace_f64_arr(gtop, "krawczyk_radius", 1, d1, kr) &&
                 aim_h5_h5_replace_i32_arr(gtop, "rank", 1, d1, rk) &&
                 aim_h5_h5_replace_i32_arr(gtop, "signature", 1, d1, sig) &&
                 aim_h5_h5_replace_i32_arr(gtop, "type", 1, d1, tp) &&
                 aim_h5_h5_replace_i32_arr(gtop, "local_test_passed", 1, d1, lt);
        }
        free(xyz); free(rho); free(gn); free(he); free(lap); free(kr);
        free(rk); free(sig); free(tp); free(lt);
    }

    if (ok && report_opt) {
        hsize_t d4[1] = {4};
        ok = aim_h5_h5_replace_i32_scalar(gtop, "report_present", 1) &&
             aim_h5_h5_replace_i32_scalar(gtop, "status_flags", report_opt->status_flags) &&
             aim_h5_h5_replace_i32_scalar(gtop, "n_found", report_opt->n_found) &&
             aim_h5_h5_replace_i32_scalar(gtop, "n_written", report_opt->n_written) &&
             aim_h5_h5_replace_i32_arr(gtop, "counts_nbrc", 1, d4, report_opt->counts_nbrc) &&
             aim_h5_h5_replace_i32_scalar(gtop, "poincare_hopf_euler", report_opt->euler) &&
             aim_h5_h5_replace_i32_scalar(gtop, "n_degenerate", report_opt->n_degenerate) &&
             aim_h5_h5_replace_i32_scalar(gtop, "n_local_test_failed", report_opt->n_local_test_failed) &&
             aim_h5_h5_replace_i32_scalar(gtop, "rounds", report_opt->rounds) &&
             aim_h5_h5_replace_i32_scalar(gtop, "n_new_last_round", report_opt->n_new_last_round) &&
             aim_h5_h5_replace_i32_scalar(gtop, "source_status", report_opt->source_status) &&
             aim_h5_h5_replace_i64_scalar(gtop, "n_seeds", report_opt->n_seeds) &&
             aim_h5_h5_replace_i64_scalar(gtop, "n_unconverged", report_opt->n_unconverged) &&
             aim_h5_h5_replace_i64_scalar(gtop, "n_left_region", report_opt->n_left_region) &&
             aim_h5_h5_replace_i64_scalar(gtop, "n_below_floor", report_opt->n_below_floor);
    } else if (ok) {
        int32_t nbrc[4] = {0, 0, 0, 0};
        for (int32_t i = 0; i < n_cps; ++i) {
            if (cps[i].signature == -3) nbrc[0]++;
            else if (cps[i].signature == -1) nbrc[1]++;
            else if (cps[i].signature == 1) nbrc[2]++;
            else if (cps[i].signature == 3) nbrc[3]++;
        }
        hsize_t d4[1] = {4};
        ok = aim_h5_h5_replace_i32_scalar(gtop, "report_present", 0) &&
             aim_h5_h5_replace_i32_arr(gtop, "counts_nbrc", 1, d4, nbrc) &&
             aim_h5_h5_replace_i32_scalar(gtop, "poincare_hopf_euler", nbrc[0] - nbrc[1] + nbrc[2] - nbrc[3]);
    }

    if (gtop >= 0) H5Gclose(gtop);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim < 0 && fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t gtop = (g_aim >= 0) ? aim_h5_h5_group_open_opt(g_aim, "topology") : -1;
    if (gtop >= 0) {
        int32_t n_cps = 0;
        if (!aim_h5_h5_get_i32_scalar(gtop, "n_cps", &n_cps) || n_cps < 0) {
            rc = AIM_ERR_PARSE;
        } else {
            *n_cps_out = n_cps;
            rc = AIM_OK;
            if (report_out) {
                memset(report_out, 0, sizeof(*report_out));
                int32_t rep_pres = 0;
                (void)aim_h5_h5_get_i32_scalar(gtop, "report_present", &rep_pres);
                (void)aim_h5_h5_get_i32_scalar(gtop, "poincare_hopf_euler", &report_out->euler);
                size_t nc = 0;
                int32_t *nb = aim_h5_h5_read_i32_all(gtop, "counts_nbrc", NULL, NULL, &nc);
                if (nb && nc >= 4) {
                    for (int k = 0; k < 4; ++k) report_out->counts_nbrc[k] = nb[k];
                }
                free(nb);
                if (rep_pres) {
                    (void)aim_h5_h5_get_i32_scalar(gtop, "status_flags", &report_out->status_flags);
                    (void)aim_h5_h5_get_i32_scalar(gtop, "n_found", &report_out->n_found);
                    (void)aim_h5_h5_get_i32_scalar(gtop, "n_written", &report_out->n_written);
                    (void)aim_h5_h5_get_i32_scalar(gtop, "n_degenerate", &report_out->n_degenerate);
                    (void)aim_h5_h5_get_i32_scalar(gtop, "n_local_test_failed", &report_out->n_local_test_failed);
                    (void)aim_h5_h5_get_i32_scalar(gtop, "rounds", &report_out->rounds);
                    (void)aim_h5_h5_get_i32_scalar(gtop, "n_new_last_round", &report_out->n_new_last_round);
                    (void)aim_h5_h5_get_i32_scalar(gtop, "source_status", &report_out->source_status);
                    (void)aim_h5_h5_get_i64_scalar(gtop, "n_seeds", &report_out->n_seeds);
                    (void)aim_h5_h5_get_i64_scalar(gtop, "n_unconverged", &report_out->n_unconverged);
                    (void)aim_h5_h5_get_i64_scalar(gtop, "n_left_region", &report_out->n_left_region);
                    (void)aim_h5_h5_get_i64_scalar(gtop, "n_below_floor", &report_out->n_below_floor);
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
                    double *xyz = aim_h5_h5_read_f64_all(gtop, "xyz", NULL, NULL, &n_xyz);
                    double *rho = aim_h5_h5_read_f64_all(gtop, "rho", NULL, NULL, &n_rho);
                    double *gn = aim_h5_h5_read_f64_all(gtop, "grad_norm", NULL, NULL, &n_gn);
                    double *he = aim_h5_h5_read_f64_all(gtop, "hess_eig", NULL, NULL, &n_he);
                    double *lap = aim_h5_h5_read_f64_all(gtop, "laplacian", NULL, NULL, &n_lap);
                    double *kr = aim_h5_h5_read_f64_all(gtop, "krawczyk_radius", NULL, NULL, &n_kr);
                    int32_t *rk = aim_h5_h5_read_i32_all(gtop, "rank", NULL, NULL, &n_rk);
                    int32_t *sig = aim_h5_h5_read_i32_all(gtop, "signature", NULL, NULL, &n_sig);
                    int32_t *tp = aim_h5_h5_read_i32_all(gtop, "type", NULL, NULL, &n_tp);
                    int32_t *lt = aim_h5_h5_read_i32_all(gtop, "local_test_passed", NULL, NULL, &n_lt);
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
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    aim_h5_h5_delete_if_exists(g_aim, "basins");
    hid_t gbas = aim_h5_h5_group_create(g_aim, "basins");
    int32_t iqa_flag = has_iqa ? 1 : 0;
    int ok = (gbas >= 0) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_basins", 1) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_iqa", iqa_flag) &&
             aim_h5_h5_replace_i32_scalar(gbas, "n_atoms", n_atoms) &&
             aim_h5_h5_replace_i32_scalar(gbas, "has_iqa", iqa_flag) &&
             aim_h5_h5_replace_i32_scalar(gbas, "errors_present", errors_opt ? 1 : 0);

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
        ok = aim_h5_h5_replace_i32_arr(gbas, "atom_index", 1, d1, aidx) &&
             aim_h5_h5_replace_f64_arr(gbas, "nuclear_charge", 1, d1, nz) &&
             aim_h5_h5_replace_f64_arr(gbas, "center", 2, d2, ctr) &&
             aim_h5_h5_replace_f64_arr(gbas, "N", 1, d1, N) &&
             aim_h5_h5_replace_f64_arr(gbas, "q", 1, d1, q) &&
             aim_h5_h5_replace_f64_arr(gbas, "dipole", 2, d2, dip) &&
             aim_h5_h5_replace_f64_arr(gbas, "volume", 1, d1, vol) &&
             aim_h5_h5_replace_f64_arr(gbas, "G", 1, d1, G) &&
             aim_h5_h5_replace_f64_arr(gbas, "K", 1, d1, K) &&
             aim_h5_h5_replace_f64_arr(gbas, "L", 1, d1, L) &&
             aim_h5_h5_replace_f64_arr(gbas, "E_virial", 1, d1, Ev) &&
             aim_h5_h5_replace_f64_arr(gbas, "V_IQA", 1, d1, Vi) &&
             aim_h5_h5_replace_f64_arr(gbas, "E_IQA", 1, d1, Ei) &&
             aim_h5_h5_replace_f64_arr(gbas, "dV_surf", 1, d1, dVs) &&
             aim_h5_h5_replace_f64_arr(gbas, "lambda_loc", 1, d1, lam);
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
            ok = aim_h5_h5_replace_f64_arr(gbas, "radial_error_N", 1, d1, eN) &&
                 aim_h5_h5_replace_f64_arr(gbas, "radial_error_L", 1, d1, eL) &&
                 aim_h5_h5_replace_i64_arr(gbas, "n_points", 1, d1, npt) &&
                 aim_h5_h5_replace_i32_arr(gbas, "n_unconverged_panels", 1, d1, nun);
        }
        free(eN); free(eL); free(npt); free(nun);
    }

    if (gbas >= 0) H5Gclose(gbas);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim < 0 && fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t gbas = (g_aim >= 0) ? aim_h5_h5_group_open_opt(g_aim, "basins") : -1;
    if (gbas >= 0) {
        int32_t nat = 0, hiqa = 0, epres = 0;
        if (!aim_h5_h5_get_i32_scalar(gbas, "n_atoms", &nat) || nat <= 0) {
            rc = AIM_ERR_PARSE;
        } else {
            (void)aim_h5_h5_get_i32_scalar(gbas, "has_iqa", &hiqa);
            (void)aim_h5_h5_get_i32_scalar(gbas, "errors_present", &epres);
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
                    int32_t *aidx = aim_h5_h5_read_i32_all(gbas, "atom_index", NULL, NULL, &n_ai);
                    double *nz = aim_h5_h5_read_f64_all(gbas, "nuclear_charge", NULL, NULL, &n_nz);
                    double *ctr = aim_h5_h5_read_f64_all(gbas, "center", NULL, NULL, &n_ctr);
                    double *N = aim_h5_h5_read_f64_all(gbas, "N", NULL, NULL, &n_N);
                    double *q = aim_h5_h5_read_f64_all(gbas, "q", NULL, NULL, &n_q);
                    double *dip = aim_h5_h5_read_f64_all(gbas, "dipole", NULL, NULL, &n_dip);
                    double *vol = aim_h5_h5_read_f64_all(gbas, "volume", NULL, NULL, &n_vol);
                    double *G = aim_h5_h5_read_f64_all(gbas, "G", NULL, NULL, &n_G);
                    double *K = aim_h5_h5_read_f64_all(gbas, "K", NULL, NULL, &n_K);
                    double *L = aim_h5_h5_read_f64_all(gbas, "L", NULL, NULL, &n_L);
                    double *Ev = aim_h5_h5_read_f64_all(gbas, "E_virial", NULL, NULL, &n_Ev);
                    double *Vi = aim_h5_h5_read_f64_all(gbas, "V_IQA", NULL, NULL, &n_Vi);
                    double *Ei = aim_h5_h5_read_f64_all(gbas, "E_IQA", NULL, NULL, &n_Ei);
                    double *dVs = aim_h5_h5_read_f64_all(gbas, "dV_surf", NULL, NULL, &n_dV);
                    double *lam = aim_h5_h5_read_f64_all(gbas, "lambda_loc", NULL, NULL, &n_lam);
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
                    double *eN = aim_h5_h5_read_f64_all(gbas, "radial_error_N", NULL, NULL, &neN);
                    double *eL = aim_h5_h5_read_f64_all(gbas, "radial_error_L", NULL, NULL, &neL);
                    int64_t *npt = aim_h5_h5_read_i64_all(gbas, "n_points", NULL, NULL, &nnpt);
                    int32_t *nun = aim_h5_h5_read_i32_all(gbas, "n_unconverged_panels", NULL, NULL, &nnun);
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
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_write_iqa(const char *h5_path, const aim_h5_iqa_data *iqa)
{
    if (!h5_path || !*h5_path || !iqa || iqa->n_atoms <= 0) return AIM_ERR_ARG;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }
    aim_h5_h5_delete_if_exists(g_aim, "iqa");
    hid_t giqa = aim_h5_h5_group_create(g_aim, "iqa");
    int ok = (giqa >= 0) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_iqa", 1) &&
             aim_h5_h5_replace_i32_scalar(giqa, "n_atoms", iqa->n_atoms) &&
             aim_h5_h5_replace_i32_scalar(giqa, "is_four_component", iqa->is_four_component ? 1 : 0);

    size_t n = (size_t)iqa->n_atoms;
    hsize_t d1[1] = {(hsize_t)n};
    hsize_t d2[2] = {(hsize_t)n, (hsize_t)n};
    if (ok && iqa->e_intra)               ok = aim_h5_h5_replace_f64_arr(giqa, "e_intra", 1, d1, iqa->e_intra);
    if (ok && iqa->e_inter_matrix)        ok = aim_h5_h5_replace_f64_arr(giqa, "e_inter_matrix", 2, d2, iqa->e_inter_matrix);
    if (ok && iqa->v_coul_matrix)         ok = aim_h5_h5_replace_f64_arr(giqa, "v_coul_matrix", 2, d2, iqa->v_coul_matrix);
    if (ok && iqa->v_xc_matrix)           ok = aim_h5_h5_replace_f64_arr(giqa, "v_xc_matrix", 2, d2, iqa->v_xc_matrix);
    if (ok && iqa->v_gaunt_matrix)        ok = aim_h5_h5_replace_f64_arr(giqa, "v_gaunt_matrix", 2, d2, iqa->v_gaunt_matrix);
    if (ok && iqa->v_breit_retard_matrix) ok = aim_h5_h5_replace_f64_arr(giqa, "v_breit_retard_matrix", 2, d2, iqa->v_breit_retard_matrix);
    if (ok && iqa->v_nuc_rep_matrix)      ok = aim_h5_h5_replace_f64_arr(giqa, "v_nuc_rep_matrix", 2, d2, iqa->v_nuc_rep_matrix);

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
            ok = aim_h5_h5_replace_i32_arr(giqa, "4c_converged", 1, d1, conv) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_T_dirac", 1, d1, td) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ne_self", 1, d1, vns) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ne_other", 1, d1, vno) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ne_total", 1, d1, vnt) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_nn_half", 1, d1, vnn) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ee_coulomb_hartree", 1, d1, vch) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ee_coulomb_xc", 1, d1, vcx) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ee_coulomb_total", 1, d1, vct) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ee_gaunt_hartree", 1, d1, vgh) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ee_gaunt_xc", 1, d1, vgx) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ee_gaunt_total", 1, d1, vgt) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ee_breit_retard_hartree", 1, d1, vbh) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ee_breit_retard_xc", 1, d1, vbx) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ee_breit_retard_total", 1, d1, vbr) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_V_ee_breit_total", 1, d1, vbt) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_E_coulomb", 1, d1, ec) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_E_dcg", 1, d1, edcg) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_E_dcb", 1, d1, edcb) &&
                 aim_h5_h5_replace_f64_arr(giqa, "4c_lambda_loc", 1, d1, lam);
        }
        free(conv); free(td); free(vns); free(vno); free(vnt); free(vnn);
        free(vch); free(vcx); free(vct); free(vgh); free(vgx); free(vgt);
        free(vbh); free(vbx); free(vbr); free(vbt); free(ec); free(edcg); free(edcb); free(lam);
    }

    if (ok && iqa->report_4c) {
        const aim_4c_iqa_report *r = iqa->report_4c;
        ok = aim_h5_h5_replace_i32_scalar(giqa, "4c_xc_tier", r->xc_tier) &&
             aim_h5_h5_replace_i32_scalar(giqa, "4c_finite_nucleus", r->finite_nucleus) &&
             aim_h5_h5_replace_i32_scalar(giqa, "4c_closure_verified", r->closure_verified) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_N", r->sum_N) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_T_dirac", r->sum_T_dirac) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_V_ne", r->sum_V_ne) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_V_nn", r->sum_V_nn) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_V_ee_coulomb", r->sum_V_ee_coulomb) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_V_ee_gaunt", r->sum_V_ee_gaunt) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_V_ee_breit_retard", r->sum_V_ee_breit_retard) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_V_ee_breit_total", r->sum_V_ee_breit_total) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_E_coulomb", r->sum_E_coulomb) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_E_dcg", r->sum_E_dcg) &&
             aim_h5_h5_replace_f64_scalar(giqa, "4c_sum_E_dcb", r->sum_E_dcb);
    }

    if (giqa >= 0) H5Gclose(giqa);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim < 0 && fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }
    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t giqa = (g_aim >= 0) ? aim_h5_h5_group_open_opt(g_aim, "iqa") : -1;
    if (giqa >= 0 && aim_h5_h5_link_exists(giqa, name)) {
        int rank = 0;
        hsize_t dims[8] = {0};
        size_t total = 0;
        double *vals = aim_h5_h5_read_f64_all(giqa, name, &rank, dims, &total);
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
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}


/* -------------------------------------------------------------------------
 * /approx_density ("Cartoon") & Superlevel Persistence Tree Codec
 * ------------------------------------------------------------------------- */

AIM_INTERNAL int32_t aim_h5_write_approx_density_gid(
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

    int ok = aim_h5_h5_replace_i32_attr(g_ap, "present", 1) &&
             aim_h5_h5_replace_str_attr(g_ap, "model_kind", "becke_multipole_cubic_spline_v1") &&
             aim_h5_h5_replace_i32_attr(g_ap, "n_centers", n_atoms) &&
             aim_h5_h5_replace_i32_attr(g_ap, "lmax", lmax) &&
             aim_h5_h5_replace_i32_attr(g_ap, "nlm", nlm) &&
             aim_h5_h5_replace_i32_attr(g_ap, "n_angular", n_ang) &&
             aim_h5_h5_replace_i32_attr(g_ap, "n_total_nodes", (int32_t)total_nodes) &&
             aim_h5_h5_replace_f64_arr(g_ap, "centers_bohr", 2, d_xyz, xyz) &&
             aim_h5_h5_replace_i32_arr(g_ap, "n_nodes", 1, d_na, n_node) &&
             aim_h5_h5_replace_i32_arr(g_ap, "t_offsets", 1, d_no, t_off32) &&
             aim_h5_h5_replace_f64_arr(g_ap, "t_nodes", 1, d_tn, t) &&
             aim_h5_h5_replace_f64_arr(g_ap, "spline_coeffs", 3, d_cf, coef) &&
             aim_h5_h5_replace_f64_arr(g_ap, "tail_kappa", 1, d_na, kappa);
    free(t_off32);
    if (!ok) return AIM_ERR_IO;

    aim_h5_h5_delete_if_exists(g_ap, "cartoon_cps");
    if (report_opt || (n_cartoon_cps > 0 && cartoon_cps_opt)) {
        hid_t gcp = aim_h5_h5_group_create(g_ap, "cartoon_cps");
        if (gcp < 0) return AIM_ERR_IO;
        ok = 1;
        if (report_opt) {
            ok = aim_h5_h5_put_i32_attr(gcp, "report_present", 1) &&
                 aim_h5_h5_put_i32_attr(gcp, "used", report_opt->used) &&
                 aim_h5_h5_put_i32_attr(gcp, "lmax", report_opt->lmax) &&
                 aim_h5_h5_put_i32_attr(gcp, "fallback", report_opt->fallback) &&
                 aim_h5_h5_put_i32_attr(gcp, "fallback_reason", report_opt->fallback_reason) &&
                 aim_h5_h5_put_i32_attr(gcp, "n_candidates", report_opt->n_candidates) &&
                 aim_h5_h5_put_i32_attr(gcp, "n_candidates_refined", report_opt->n_candidates_refined) &&
                 aim_h5_h5_put_i32_attr(gcp, "n_pairs", report_opt->n_pairs) &&
                 aim_h5_h5_put_i32_attr(gcp, "n_pairs_guaranteed", report_opt->n_pairs_guaranteed) &&
                 aim_h5_h5_put_i32_attr(gcp, "n_pairs_matched", report_opt->n_pairs_matched) &&
                 aim_h5_h5_put_i32_attr(gcp, "n_loops", report_opt->n_loops) &&
                 aim_h5_h5_put_i32_attr(gcp, "n_zone_found", report_opt->n_zone_found) &&
                 aim_h5_h5_put_i32_attr(gcp, "multipole_approx_consistent", report_opt->multipole_approx_consistent) &&
                 aim_h5_h5_put_i64_attr(gcp, "n_eval_build", report_opt->n_eval_build) &&
                 aim_h5_h5_put_i64_attr(gcp, "n_eval_validation", report_opt->n_eval_validation) &&
                 aim_h5_h5_put_i64_attr(gcp, "n_eval_refine", report_opt->n_eval_refine) &&
                 aim_h5_h5_put_i64_attr(gcp, "n_eval_zone", report_opt->n_eval_zone) &&
                 aim_h5_h5_put_i64_attr(gcp, "n_eval_fallback", report_opt->n_eval_fallback) &&
                 aim_h5_h5_put_i64_attr(gcp, "n_eval_total", report_opt->n_eval_total) &&
                 aim_h5_h5_put_i64_attr(gcp, "n_seeds_refused", report_opt->n_seeds_refused) &&
                 aim_h5_h5_put_i64_attr(gcp, "n_face_points_refused", report_opt->n_face_points_refused) &&
                 aim_h5_h5_put_f64_attr(gcp, "error_rho", report_opt->error_rho) &&
                 aim_h5_h5_put_f64_attr(gcp, "error_grad", report_opt->error_grad) &&
                 aim_h5_h5_put_f64_attr(gcp, "error_length", report_opt->error_length) &&
                 aim_h5_h5_put_f64_attr(gcp, "zone_length", report_opt->zone_length) &&
                 aim_h5_h5_put_f64_attr(gcp, "max_point_gradient", report_opt->max_point_gradient) &&
                 aim_h5_h5_put_f64_attr(gcp, "min_pair_persistence", report_opt->min_pair_persistence);
        } else {
            ok = aim_h5_h5_put_i32_attr(gcp, "report_present", 0);
        }
        if (ok) ok = aim_h5_h5_put_i32_attr(gcp, "count", n_cartoon_cps);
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
                ok = aim_h5_h5_put_f64_arr(gcp, "xyz_bohr", 2, dc3, cxyz) &&
                     aim_h5_h5_put_f64_arr(gcp, "rho", 1, dc1, crho) &&
                     aim_h5_h5_put_f64_arr(gcp, "hess_eigvals", 2, dc3, ceig) &&
                     aim_h5_h5_put_i32_arr(gcp, "types", 1, dc1, ctyp);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_ap = -1; int close_mol = 0;
    int32_t rc = AIM_OK;
    g_ap = aim_h5_open_mol_subgroup_rw_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &rc);
    if (g_ap >= 0) {
        rc = aim_h5_write_approx_density_gid(g_ap, approx, report_opt, n_cartoon_cps, cartoon_cps_opt);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_ap);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_ap = -1; int close_mol = 0; int32_t rc = AIM_ERR_IO;
    g_ap = aim_h5_open_mol_subgroup_ro_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &rc);
    aim_multipole_approx_density *res = NULL;
    if (g_ap < 0) {
        if (fid >= 0) rc = AIM_ERR_UNSUPPORTED;
    } else {
        int32_t present = 0, n_atoms = 0, lmax = 0, nlm = 0, n_ang = 0, n_tot = 0;
        if (!aim_h5_h5_get_i32_attr(g_ap, "present", &present) || !present) {
            rc = AIM_ERR_UNSUPPORTED;
        } else if (!aim_h5_h5_get_i32_attr(g_ap, "n_centers", &n_atoms) ||
                   !aim_h5_h5_get_i32_attr(g_ap, "lmax", &lmax) ||
                   !aim_h5_h5_get_i32_attr(g_ap, "nlm", &nlm) ||
                   !aim_h5_h5_get_i32_attr(g_ap, "n_angular", &n_ang) ||
                   !aim_h5_h5_get_i32_attr(g_ap, "n_total_nodes", &n_tot)) {
            rc = AIM_ERR_PARSE;
        } else {
            size_t n1 = 0, n2 = 0, n3 = 0, n4 = 0, n5 = 0, n6 = 0;
            double *xyz = aim_h5_h5_read_f64_all(g_ap, "centers_bohr", NULL, NULL, &n1);
            int32_t *n_node = aim_h5_h5_read_i32_all(g_ap, "n_nodes", NULL, NULL, &n2);
            int32_t *t_off32 = aim_h5_h5_read_i32_all(g_ap, "t_offsets", NULL, NULL, &n3);
            double *t = aim_h5_h5_read_f64_all(g_ap, "t_nodes", NULL, NULL, &n4);
            double *coef = aim_h5_h5_read_f64_all(g_ap, "spline_coeffs", NULL, NULL, &n5);
            double *kappa = aim_h5_h5_read_f64_all(g_ap, "tail_kappa", NULL, NULL, &n6);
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
                hid_t gcp = aim_h5_h5_group_open_opt(g_ap, "cartoon_cps");
                if (gcp >= 0) {
                    int32_t rp = 0;
                    if (aim_h5_h5_get_i32_attr(gcp, "report_present", &rp) && rp) {
                        (void)aim_h5_h5_get_i32_attr(gcp, "used", &report_out_opt->used);
                        (void)aim_h5_h5_get_i32_attr(gcp, "lmax", &report_out_opt->lmax);
                        (void)aim_h5_h5_get_i32_attr(gcp, "fallback", &report_out_opt->fallback);
                        (void)aim_h5_h5_get_i32_attr(gcp, "fallback_reason", &report_out_opt->fallback_reason);
                        (void)aim_h5_h5_get_i32_attr(gcp, "n_candidates", &report_out_opt->n_candidates);
                        (void)aim_h5_h5_get_i32_attr(gcp, "n_candidates_refined", &report_out_opt->n_candidates_refined);
                        (void)aim_h5_h5_get_i32_attr(gcp, "n_pairs", &report_out_opt->n_pairs);
                        (void)aim_h5_h5_get_i32_attr(gcp, "n_pairs_guaranteed", &report_out_opt->n_pairs_guaranteed);
                        (void)aim_h5_h5_get_i32_attr(gcp, "n_pairs_matched", &report_out_opt->n_pairs_matched);
                        (void)aim_h5_h5_get_i32_attr(gcp, "n_loops", &report_out_opt->n_loops);
                        (void)aim_h5_h5_get_i32_attr(gcp, "n_zone_found", &report_out_opt->n_zone_found);
                        (void)aim_h5_h5_get_i32_attr(gcp, "multipole_approx_consistent", &report_out_opt->multipole_approx_consistent);
                        (void)aim_h5_h5_get_i64_attr(gcp, "n_eval_build", &report_out_opt->n_eval_build);
                        (void)aim_h5_h5_get_i64_attr(gcp, "n_eval_validation", &report_out_opt->n_eval_validation);
                        (void)aim_h5_h5_get_i64_attr(gcp, "n_eval_refine", &report_out_opt->n_eval_refine);
                        (void)aim_h5_h5_get_i64_attr(gcp, "n_eval_zone", &report_out_opt->n_eval_zone);
                        (void)aim_h5_h5_get_i64_attr(gcp, "n_eval_fallback", &report_out_opt->n_eval_fallback);
                        (void)aim_h5_h5_get_i64_attr(gcp, "n_eval_total", &report_out_opt->n_eval_total);
                        (void)aim_h5_h5_get_i64_attr(gcp, "n_seeds_refused", &report_out_opt->n_seeds_refused);
                        (void)aim_h5_h5_get_i64_attr(gcp, "n_face_points_refused", &report_out_opt->n_face_points_refused);
                        (void)aim_h5_h5_get_f64_attr(gcp, "error_rho", &report_out_opt->error_rho);
                        (void)aim_h5_h5_get_f64_attr(gcp, "error_grad", &report_out_opt->error_grad);
                        (void)aim_h5_h5_get_f64_attr(gcp, "error_length", &report_out_opt->error_length);
                        (void)aim_h5_h5_get_f64_attr(gcp, "zone_length", &report_out_opt->zone_length);
                        (void)aim_h5_h5_get_f64_attr(gcp, "max_point_gradient", &report_out_opt->max_point_gradient);
                        (void)aim_h5_h5_get_f64_attr(gcp, "min_pair_persistence", &report_out_opt->min_pair_persistence);
                    }
                    H5Gclose(gcp);
                }
            }
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_ap);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (status_out) *status_out = res ? AIM_OK : rc;
    return res;
}

AIM_INTERNAL int32_t aim_h5_write_persistence_tree_gid(
    hid_t g_ap, int32_t n_peaks, const aim_persistence_peak *peaks,
    const aim_persistence_report *report_opt)
{
    aim_h5_h5_delete_if_exists(g_ap, "persistence");
    hid_t gp = aim_h5_h5_group_create(g_ap, "persistence");
    if (gp < 0) return AIM_ERR_IO;
    int ok = aim_h5_h5_put_i32_attr(gp, "n_peaks", n_peaks);
    if (ok && report_opt) {
        ok = aim_h5_h5_put_i32_attr(gp, "report_present", 1) &&
             aim_h5_h5_put_i32_attr(gp, "n_superbasin_maxima", report_opt->n_superbasin_maxima) &&
             aim_h5_h5_put_i32_attr(gp, "n_folded_ripples", report_opt->n_folded_ripples) &&
             aim_h5_h5_put_i32_attr(gp, "n_loop_bonds", report_opt->n_loop_bonds) &&
             aim_h5_h5_put_i32_attr(gp, "n_loop_rings", report_opt->n_loop_rings) &&
             aim_h5_h5_put_i32_attr(gp, "graph_consistent", report_opt->graph_consistent) &&
             aim_h5_h5_put_f64_attr(gp, "persistence_tol", report_opt->persistence_tol) &&
             aim_h5_h5_put_f64_attr(gp, "atom_capture_bohr", report_opt->atom_capture_bohr);
    } else if (ok) {
        ok = aim_h5_h5_put_i32_attr(gp, "report_present", 0);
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
            ok = aim_h5_h5_put_i32_arr(gp, "cp_index", 1, d1, cp_i) &&
                 aim_h5_h5_put_i32_arr(gp, "parent_peak", 1, d1, par) &&
                 aim_h5_h5_put_i32_arr(gp, "saddle_cp_index", 1, d1, sad) &&
                 aim_h5_h5_put_i32_arr(gp, "superbasin_maximum_peak", 1, d1, sbm) &&
                 aim_h5_h5_put_i32_arr(gp, "nearest_atom", 1, d1, nat) &&
                 aim_h5_h5_put_i32_arr(gp, "is_superbasin_maximum", 1, d1, ism) &&
                 aim_h5_h5_put_f64_arr(gp, "xyz_bohr", 2, d3, xyz) &&
                 aim_h5_h5_put_f64_arr(gp, "rho", 1, d1, rho) &&
                 aim_h5_h5_put_f64_arr(gp, "persistence", 1, d1, pers);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_ap = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_ap = aim_h5_open_mol_subgroup_rw_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &rc);
    if (g_ap >= 0) {
        rc = aim_h5_write_persistence_tree_gid(g_ap, n_peaks, peaks, report_opt);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_ap);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_ap = -1; int close_mol = 0; int32_t rc = AIM_ERR_IO;
    g_ap = aim_h5_open_mol_subgroup_ro_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &rc);
    if (g_ap < 0) {
        if (fid >= 0) rc = AIM_ERR_UNSUPPORTED;
    } else {
        hid_t gp = aim_h5_h5_group_open_opt(g_ap, "persistence");
        if (gp < 0) {
            rc = AIM_ERR_UNSUPPORTED;
        } else {
            int32_t n_peaks = 0;
            if (!aim_h5_h5_get_i32_attr(gp, "n_peaks", &n_peaks) || n_peaks < 0) {
                rc = AIM_ERR_PARSE;
            } else {
                *n_peaks_out = n_peaks;
                rc = AIM_OK;
                if (report_out_opt) {
                    memset(report_out_opt, 0, sizeof(*report_out_opt));
                    report_out_opt->n_peaks = n_peaks;
                    int32_t rp = 0;
                    if (aim_h5_h5_get_i32_attr(gp, "report_present", &rp) && rp) {
                        (void)aim_h5_h5_get_i32_attr(gp, "n_superbasin_maxima", &report_out_opt->n_superbasin_maxima);
                        (void)aim_h5_h5_get_i32_attr(gp, "n_folded_ripples", &report_out_opt->n_folded_ripples);
                        (void)aim_h5_h5_get_i32_attr(gp, "n_loop_bonds", &report_out_opt->n_loop_bonds);
                        (void)aim_h5_h5_get_i32_attr(gp, "n_loop_rings", &report_out_opt->n_loop_rings);
                        (void)aim_h5_h5_get_i32_attr(gp, "graph_consistent", &report_out_opt->graph_consistent);
                        (void)aim_h5_h5_get_f64_attr(gp, "persistence_tol", &report_out_opt->persistence_tol);
                        (void)aim_h5_h5_get_f64_attr(gp, "atom_capture_bohr", &report_out_opt->atom_capture_bohr);
                    }
                }
                if (peaks_out && n_peaks > 0) {
                    if (capacity < n_peaks) {
                        rc = AIM_ERR_RANGE;
                    } else {
                        size_t n1=0, n2=0, n3=0, n4=0, n5=0, n6=0, n7=0, n8=0, n9=0;
                        int32_t *cp_i = aim_h5_h5_read_i32_all(gp, "cp_index", NULL, NULL, &n1);
                        int32_t *par  = aim_h5_h5_read_i32_all(gp, "parent_peak", NULL, NULL, &n2);
                        int32_t *sad  = aim_h5_h5_read_i32_all(gp, "saddle_cp_index", NULL, NULL, &n3);
                        int32_t *sbm  = aim_h5_h5_read_i32_all(gp, "superbasin_maximum_peak", NULL, NULL, &n4);
                        int32_t *nat  = aim_h5_h5_read_i32_all(gp, "nearest_atom", NULL, NULL, &n5);
                        int32_t *ism  = aim_h5_h5_read_i32_all(gp, "is_superbasin_maximum", NULL, NULL, &n6);
                        double *xyz   = aim_h5_h5_read_f64_all(gp, "xyz_bohr", NULL, NULL, &n7);
                        double *rho   = aim_h5_h5_read_f64_all(gp, "rho", NULL, NULL, &n8);
                        double *pers  = aim_h5_h5_read_f64_all(gp, "persistence", NULL, NULL, &n9);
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
    aim_h5_close_mol_handles(fid, mol, close_mol, g_ap);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

static int aim_h5_read_str_arr_elem(const char *buf, size_t stride, size_t idx, char *out, size_t cap)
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

static int aim_h5_detect_4c_default_state(
    const char *h5_path, int32_t *wfx_state_out, char *kind_out, size_t kind_cap)
{
    if (!h5_path || !wfx_state_out || !kind_out || kind_cap < 2u) return 0;
    *wfx_state_out = 0;
    kind_out[0] = '\0';

    aim_h5_io_lock();
    H5E_auto2_t old_f = NULL; void *old_c = NULL;
    aim_h5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fid = -1, mol = -1, grdm = -1; int close_mol = 0; int32_t r_rc = AIM_OK;
    int found = 0;
    grdm = aim_h5_open_mol_subgroup_ro_locked(h5_path, "rdm", &fid, &mol, &close_mol, &r_rc);
    if (grdm >= 0) {
        hid_t gk1 = aim_h5_h5_group_open_opt(grdm, "kramers_1rdm");
        if (gk1 >= 0) {
            int32_t nblk = 0;
            (void)aim_h5_h5_get_i32_scalar(gk1, "block_count", &nblk);
            size_t ns = 0, nk = 0, kstr = 0;
            int32_t *st_idx = aim_h5_h5_read_i32_all(gk1, "state_index", NULL, NULL, &ns);
            char *kinds = aim_h5_h5_read_str_arr(gk1, "kind", &nk, &kstr);
            int has_k2 = aim_h5_h5_link_exists(grdm, "kramers_active_2rdm");
            if (nblk > 0 && st_idx && kinds && ns == (size_t)nblk && nk == (size_t)nblk) {
                int32_t idx_base = 0;
                if (mol >= 0 && !aim_h5_h5_get_i32_attr(mol, "index_base", &idx_base)) {
                    (void)aim_h5_h5_get_i32_attr(fid, "index_base", &idx_base);
                }
                int32_t shift = (idx_base == 0) ? 1 : 0;
                int32_t chosen = -1;
                if (has_k2) {
                    for (int32_t b = 0; b < nblk; ++b) {
                        char kb[64] = {0};
                        if (aim_h5_read_str_arr_elem(kinds, kstr, (size_t)b, kb, sizeof(kb)) &&
                            st_idx[b] + shift == 1 && strcmp(kb, "CI_UNRELAXED") == 0) {
                            chosen = b;
                            break;
                        }
                    }
                }
                if (chosen < 0) {
                    for (int32_t b = 0; b < nblk; ++b) {
                        char kb[64] = {0};
                        if (aim_h5_read_str_arr_elem(kinds, kstr, (size_t)b, kb, sizeof(kb)) &&
                            st_idx[b] + shift == 1 && strcmp(kb, "ZVEC_RELAXED") == 0) {
                            chosen = b;
                            break;
                        }
                    }
                }
                if (chosen < 0) {
                    for (int32_t b = 0; b < nblk; ++b) {
                        char kb[64] = {0};
                        if (aim_h5_read_str_arr_elem(kinds, kstr, (size_t)b, kb, sizeof(kb)) &&
                            st_idx[b] + shift == 1 && strcmp(kb, "CI_UNRELAXED") == 0) {
                            chosen = b;
                            break;
                        }
                    }
                }
                if (chosen < 0) chosen = 0;
                if (aim_h5_read_str_arr_elem(kinds, kstr, (size_t)chosen, kind_out, kind_cap) && kind_out[0]) {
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
    aim_h5_close_mol_handles(fid, mol, close_mol, grdm);
    aim_h5_silence_h5_errors_end(old_f, old_c);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }

    hid_t gdbg = aim_h5_h5_ensure_group(g_aim, "debug");
    if (gdbg < 0) {
        aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return AIM_ERR_IO;
    }

    aim_h5_h5_delete_if_exists(gdbg, "traced_paths");
    hid_t gtp = aim_h5_h5_group_create(gdbg, "traced_paths");
    int ok = (gtp >= 0) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_debug", 1) &&
             aim_h5_h5_replace_i32_scalar(gdbg, "n_traced_paths", n_paths) &&
             aim_h5_h5_replace_i32_scalar(gdbg, "total_traced_points", total_points) &&
             aim_h5_h5_replace_i32_scalar(gtp, "n_paths", n_paths) &&
             aim_h5_h5_replace_i32_scalar(gtp, "total_points", total_points) &&
             aim_h5_h5_replace_i32_scalar(gtp, "has_points_rho", points_rho_opt ? 1 : 0) &&
             aim_h5_h5_replace_i32_scalar(gtp, "has_points_grad_norm", points_grad_norm_opt ? 1 : 0);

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
            ok = aim_h5_h5_replace_i32_arr(gtp, "path_kind", 1, dp1, pk) &&
                 aim_h5_h5_replace_i32_arr(gtp, "source_cp_index", 1, dp1, scpi) &&
                 aim_h5_h5_replace_i32_arr(gtp, "branch_sign", 1, dp1, bsgn) &&
                 aim_h5_h5_replace_i32_arr(gtp, "terminus_atom_index", 1, dp1, tati) &&
                 aim_h5_h5_replace_i32_arr(gtp, "terminus_cp_index", 1, dp1, tcpi) &&
                 aim_h5_h5_replace_i32_arr(gtp, "n_points", 1, dp1, npts) &&
                 aim_h5_h5_replace_i32_arr(gtp, "point_offset", 1, dp1, poff) &&
                 aim_h5_h5_replace_i32_arr(gtp, "converged", 1, dp1, conv) &&
                 aim_h5_h5_replace_f64_arr(gtp, "arc_length_bohr", 1, dp1, arc) &&
                 aim_h5_h5_replace_f64_arr(gtp, "min_rho", 1, dp1, rmin) &&
                 aim_h5_h5_replace_f64_arr(gtp, "max_rho", 1, dp1, rmax);
        }
        free(pk); free(scpi); free(bsgn); free(tati); free(tcpi); free(npts);
        free(poff); free(conv); free(arc); free(rmin); free(rmax);
    }

    if (ok && total_points > 0) {
        hsize_t dpx[2] = {(hsize_t)total_points, 3};
        hsize_t dp1[1] = {(hsize_t)total_points};
        ok = aim_h5_h5_replace_f64_arr(gtp, "points_xyz", 2, dpx, points_xyz);
        if (ok && points_rho_opt) ok = aim_h5_h5_replace_f64_arr(gtp, "points_rho", 1, dp1, points_rho_opt);
        if (ok && points_grad_norm_opt) ok = aim_h5_h5_replace_f64_arr(gtp, "points_grad_norm", 1, dp1, points_grad_norm_opt);
    }

    if (gtp >= 0) H5Gclose(gtp);
    H5Gclose(gdbg);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    if (g_aim < 0 && fid < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return open_rc;
    }

    int32_t rc = AIM_ERR_UNSUPPORTED;
    hid_t gdbg = (g_aim >= 0) ? aim_h5_h5_group_open_opt(g_aim, "debug") : -1;
    hid_t gtp  = (gdbg >= 0) ? aim_h5_h5_group_open_opt(gdbg, "traced_paths") : -1;
    if (gtp >= 0) {
        int32_t n_paths = 0, tot_pts = 0, has_rho = 0, has_gn = 0;
        if (!aim_h5_h5_get_i32_scalar(gtp, "n_paths", &n_paths) ||
            !aim_h5_h5_get_i32_scalar(gtp, "total_points", &tot_pts) ||
            n_paths < 0 || tot_pts < 0) {
            rc = AIM_ERR_PARSE;
        } else {
            (void)aim_h5_h5_get_i32_scalar(gtp, "has_points_rho", &has_rho);
            (void)aim_h5_h5_get_i32_scalar(gtp, "has_points_grad_norm", &has_gn);
            *n_paths_out = n_paths;
            *total_points_out = tot_pts;
            rc = AIM_OK;

            if (paths_out && n_paths > 0) {
                if (max_paths < n_paths) {
                    rc = AIM_ERR_RANGE;
                } else {
                    size_t n1=0,n2=0,n3=0,n4=0,n5=0,n6=0,n7=0,n8=0,n9=0,n10=0,n11=0;
                    int32_t *pk   = aim_h5_h5_read_i32_all(gtp, "path_kind", NULL, NULL, &n1);
                    int32_t *scpi = aim_h5_h5_read_i32_all(gtp, "source_cp_index", NULL, NULL, &n2);
                    int32_t *bsgn = aim_h5_h5_read_i32_all(gtp, "branch_sign", NULL, NULL, &n3);
                    int32_t *tati = aim_h5_h5_read_i32_all(gtp, "terminus_atom_index", NULL, NULL, &n4);
                    int32_t *tcpi = aim_h5_h5_read_i32_all(gtp, "terminus_cp_index", NULL, NULL, &n5);
                    int32_t *npts = aim_h5_h5_read_i32_all(gtp, "n_points", NULL, NULL, &n6);
                    int32_t *poff = aim_h5_h5_read_i32_all(gtp, "point_offset", NULL, NULL, &n7);
                    int32_t *conv = aim_h5_h5_read_i32_all(gtp, "converged", NULL, NULL, &n8);
                    double  *arc  = aim_h5_h5_read_f64_all(gtp, "arc_length_bohr", NULL, NULL, &n9);
                    double  *rmin = aim_h5_h5_read_f64_all(gtp, "min_rho", NULL, NULL, &n10);
                    double  *rmax = aim_h5_h5_read_f64_all(gtp, "max_rho", NULL, NULL, &n11);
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
                        double *pxyz = aim_h5_h5_read_f64_all(gtp, "points_xyz", NULL, NULL, &nxyz);
                        if (!pxyz || nxyz != 3u * (size_t)tot_pts) rc = AIM_ERR_PARSE;
                        else memcpy(points_xyz_out, pxyz, nxyz * sizeof(double));
                        free(pxyz);
                    }
                }
                if (rc == AIM_OK && points_rho_out_opt) {
                    if (max_points < (size_t)tot_pts) rc = AIM_ERR_RANGE;
                    else if (has_rho) {
                        size_t nr = 0;
                        double *pr = aim_h5_h5_read_f64_all(gtp, "points_rho", NULL, NULL, &nr);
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
                        double *pg = aim_h5_h5_read_f64_all(gtp, "points_grad_norm", NULL, NULL, &ng);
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
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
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

static int32_t aim_h5_trace_one_rk2(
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
    (void)src->eval(src->user, cur, 1, scr, &r0, g0, NULL);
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
        if (src->eval(src->user, next_p, 1, scr, &r1, g1, NULL) == AIM_OK) {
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
            if (src->eval(src->user, tx, 1, scr, &r_end, g_end, NULL) == AIM_OK) {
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
        if (src->eval(src->user, cur, 1, scr, &r1, g1, NULL) != AIM_OK) break;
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
        if (src->eval(src->user, mid, 1, scr, &r2, g2, NULL) == AIM_OK) {
            double gn2 = sqrt(g2[0] * g2[0] + g2[1] * g2[1] + g2[2] * g2[2]);
            if (gn2 > 1e-14 && isfinite(gn2)) {
                dx_u = g2[0] / gn2; dy_u = g2[1] / gn2; dz_u = g2[2] / gn2;
            }
        }
        cur[0] += h * dx_u;
        cur[1] += h * dy_u;
        cur[2] += h * dz_u;
        double r_n = 0.0, g_n[3] = {0.0, 0.0, 0.0};
        if (src->eval(src->user, cur, 1, scr, &r_n, g_n, NULL) != AIM_OK) break;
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

static int32_t aim_h5_trace_source_paths_and_write(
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
            (void)aim_h5_trace_one_rk2(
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
                (void)aim_h5_trace_one_rk2(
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

static int32_t aim_h5_write_debug_telemetry(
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
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim < 0) {
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return rc;
    }

    hid_t gdbg = aim_h5_h5_ensure_group(g_aim, "debug");
    int ok = (gdbg >= 0) && aim_h5_h5_replace_i32_scalar(g_aim, "has_debug", 1);
    if (ok) {
        aim_h5_h5_delete_if_exists(gdbg, "cp_search");
        hid_t gcp = aim_h5_h5_group_create(gdbg, "cp_search");
        if (gcp < 0) {
            ok = 0;
        } else {
            hsize_t d3[1] = {3};
            ok = aim_h5_h5_replace_i32_scalar(gcp, "status_flags", cp_rep->status_flags) &&
                 aim_h5_h5_replace_i32_scalar(gcp, "rounds", cp_rep->rounds) &&
                 aim_h5_h5_replace_i64_scalar(gcp, "n_seeds", cp_rep->n_seeds) &&
                 aim_h5_h5_replace_i64_scalar(gcp, "n_unconverged", cp_rep->n_unconverged) &&
                 aim_h5_h5_replace_i64_scalar(gcp, "n_left_region", cp_rep->n_left_region) &&
                 aim_h5_h5_replace_i64_scalar(gcp, "n_below_floor", cp_rep->n_below_floor) &&
                 aim_h5_h5_replace_f64_scalar(gcp, "rho_floor", cp_rep->rho_floor) &&
                 aim_h5_h5_replace_f64_arr(gcp, "box_lo", 1, d3, cp_rep->box_lo) &&
                 aim_h5_h5_replace_f64_arr(gcp, "box_hi", 1, d3, cp_rep->box_hi) &&
                 aim_h5_h5_replace_f64_scalar(gcp, "box_face_rho_max", cp_rep->box_face_rho_max);
            if (ok && mad_rep) {
                ok = aim_h5_h5_replace_i32_scalar(gcp, "mad_used", mad_rep->used) &&
                     aim_h5_h5_replace_i32_scalar(gcp, "mad_lmax", mad_rep->lmax) &&
                     aim_h5_h5_replace_i32_scalar(gcp, "mad_fallback", mad_rep->fallback) &&
                     aim_h5_h5_replace_i32_scalar(gcp, "mad_fallback_reason", mad_rep->fallback_reason) &&
                     aim_h5_h5_replace_i64_scalar(gcp, "mad_n_eval_build", mad_rep->n_eval_build) &&
                     aim_h5_h5_replace_i64_scalar(gcp, "mad_n_eval_validation", mad_rep->n_eval_validation) &&
                     aim_h5_h5_replace_i64_scalar(gcp, "mad_n_eval_refine", mad_rep->n_eval_refine) &&
                     aim_h5_h5_replace_i64_scalar(gcp, "mad_n_eval_zone", mad_rep->n_eval_zone) &&
                     aim_h5_h5_replace_i64_scalar(gcp, "mad_n_eval_fallback", mad_rep->n_eval_fallback) &&
                     aim_h5_h5_replace_i64_scalar(gcp, "mad_n_eval_total", mad_rep->n_eval_total) &&
                     aim_h5_h5_replace_f64_scalar(gcp, "mad_error_rho", mad_rep->error_rho) &&
                     aim_h5_h5_replace_f64_scalar(gcp, "mad_error_grad", mad_rep->error_grad) &&
                     aim_h5_h5_replace_f64_scalar(gcp, "mad_zone_length", mad_rep->zone_length);
            }
            H5Gclose(gcp);
        }
    }
    if (ok) {
        aim_h5_h5_delete_if_exists(gdbg, "basin_integration");
        hid_t gbi = aim_h5_h5_group_create(gdbg, "basin_integration");
        if (gbi < 0) {
            ok = 0;
        } else {
            ok = aim_h5_h5_replace_i32_scalar(gbi, "is_four_component", is_4c) &&
                 aim_h5_h5_replace_i32_scalar(gbi, "n_threads", n_threads) &&
                 aim_h5_h5_replace_f64_scalar(gbi, "wall_time_cp_sec", t_cp) &&
                 aim_h5_h5_replace_f64_scalar(gbi, "wall_time_approx_sec", t_ap) &&
                 aim_h5_h5_replace_f64_scalar(gbi, "wall_time_paths_sec", t_paths) &&
                 aim_h5_h5_replace_f64_scalar(gbi, "wall_time_basins_sec", t_basins) &&
                 aim_h5_h5_replace_f64_scalar(gbi, "wall_time_total_sec", t_tot);
            if (ok && r4c_opt) {
                ok = aim_h5_h5_replace_i32_scalar(gbi, "n_sample_points", r4c_opt->n_sample_points) &&
                     aim_h5_h5_replace_i32_scalar(gbi, "n_unconverged_basins", r4c_opt->n_unconverged_basins) &&
                     aim_h5_h5_replace_f64_scalar(gbi, "closure_residual_N", r4c_opt->closure_residual_N) &&
                     aim_h5_h5_replace_f64_scalar(gbi, "closure_residual_T_dirac", r4c_opt->closure_residual_T_dirac) &&
                     aim_h5_h5_replace_f64_scalar(gbi, "closure_residual_V_ne", r4c_opt->closure_residual_V_ne) &&
                     aim_h5_h5_replace_f64_scalar(gbi, "closure_residual_V_ee_coulomb", r4c_opt->closure_residual_V_ee_coulomb) &&
                     aim_h5_h5_replace_f64_scalar(gbi, "closure_residual_V_ee_gaunt", r4c_opt->closure_residual_V_ee_gaunt) &&
                     aim_h5_h5_replace_f64_scalar(gbi, "closure_residual_V_ee_breit_retard", r4c_opt->closure_residual_V_ee_breit_retard);
            }
            H5Gclose(gbi);
        }
    }
    if (gdbg >= 0) H5Gclose(gdbg);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

static void aim_h5_write_4c_extra_iqa(
    const char *h5_path, int32_t nat, const double *delta_ab, const aim_4c_iqa_report *r)
{
    if (!h5_path || nat <= 0) return;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) {
        hid_t giqa = aim_h5_h5_group_open_opt(g_aim, "iqa");
        if (giqa >= 0) {
            if (delta_ab) {
                hsize_t d2[2] = {(hsize_t)nat, (hsize_t)nat};
                (void)aim_h5_h5_replace_f64_arr(giqa, "4c_delta_ab", 2, d2, delta_ab);
            }
            if (r) {
                (void)aim_h5_h5_replace_f64_scalar(giqa, "4c_ref_energy_total", r->ref_energy_total);
                (void)aim_h5_h5_replace_f64_scalar(giqa, "4c_closure_residual_N", r->closure_residual_N);
                (void)aim_h5_h5_replace_f64_scalar(giqa, "4c_closure_residual_T_dirac", r->closure_residual_T_dirac);
                (void)aim_h5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ne", r->closure_residual_V_ne);
                (void)aim_h5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ee_coulomb", r->closure_residual_V_ee_coulomb);
                (void)aim_h5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ee_gaunt", r->closure_residual_V_ee_gaunt);
                (void)aim_h5_h5_replace_f64_scalar(giqa, "4c_closure_residual_V_ee_breit_retard", r->closure_residual_V_ee_breit_retard);
            }
            H5Gclose(giqa);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
}

static double aim_h5_elapsed_sec(const struct timespec *t0, const struct timespec *t1)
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
        if (aim_h5_detect_4c_default_state(h5_path, &st_4c, kind, sizeof(kind))) {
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

static double aim_h5_cp_box_margin_from_alpha(double alpha_min)
{
    if (alpha_min > 0.0 && alpha_min < 0.11) {
        return fmax(12.0, fmin(48.0, sqrt(16.0 / alpha_min)));
    }
    return 12.0;
}

static double aim_h5_wfn_min_alpha(const aim_wfn *wfn)
{
    if (!wfn || !wfn->ao_term_off || !wfn->terms || wfn->nao <= 0) return 0.0;
    double min_a = 0.0;
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    for (int32_t i = 0; i < n_terms; ++i) {
        double a = wfn->terms[i].alpha;
        if (a > 0.0 && (min_a == 0.0 || a < min_a)) min_a = a;
    }
    return min_a;
}

static int aim_h5_wfn_is_hollow_ecp(const aim_wfn *wfn)
{
    if (!wfn || wfn->n_edf > 0 || wfn->n_atoms < 1 || wfn->nao <= 0) return 0;
    double *scr = (double *)malloc((size_t)(10 * wfn->nao) * sizeof(double));
    if (!scr) return 0;
    static const double dirs6[6][3] = {
        {1,0,0}, {-1,0,0}, {0,1,0}, {0,-1,0}, {0,0,1}, {0,0,-1}
    };
    int hollow = 0;
    for (int32_t a = 0; a < wfn->n_atoms && !hollow; ++a) {
        if (wfn->atomic_Z[a] < 2.0) continue;
        const double *ra = &wfn->atom_xyz[3 * a];
        double rho0 = 0.0, g0[3] = {0.0}, lap0 = 0.0;
        aim_eval_density_point_buf(wfn, ra, 2, scr, &rho0, g0, NULL, &lap0, NULL, NULL);
        if (!(lap0 >= 0.0 || rho0 < 0.05)) continue;
        double r_max = 2.20;
        if (wfn->n_atoms >= 2) {
            double nn = 1e30;
            for (int32_t b = 0; b < wfn->n_atoms; ++b) {
                if (b == a) continue;
                double dx = ra[0] - wfn->atom_xyz[3 * b + 0];
                double dy = ra[1] - wfn->atom_xyz[3 * b + 1];
                double dz = ra[2] - wfn->atom_xyz[3 * b + 2];
                double d = sqrt(dx * dx + dy * dy + dz * dz);
                if (d < nn) nn = d;
            }
            if (0.48 * nn < r_max) r_max = 0.48 * nn;
        }
        if (r_max <= 0.16) continue;
        for (int32_t k = 1; k < 32; ++k) {
            double r = 0.10 + (r_max - 0.10) * (double)k / 31.0;
            if (r <= 0.15) continue;
            double avg = 0.0;
            for (int d = 0; d < 6; ++d) {
                double pt[3] = {ra[0] + r * dirs6[d][0], ra[1] + r * dirs6[d][1], ra[2] + r * dirs6[d][2]};
                double rv = 0.0;
                aim_eval_density_point_buf(wfn, pt, 0, scr, &rv, NULL, NULL, NULL, NULL, NULL);
                avg += rv;
            }
            if (avg / 6.0 > 1.05 * rho0) { hollow = 1; break; }
        }
    }
    free(scr);
    return hollow;
}

static double aim_h5_vnn_half_wfn(const aim_wfn *wfn, int32_t a)
{
    if (!wfn || a < 0 || a >= wfn->n_atoms || wfn->atomic_Z[a] == 0.0) return 0.0;
    double za = wfn->atomic_Z[a], vnn = 0.0;
    for (int32_t b = 0; b < wfn->n_atoms; ++b) {
        if (b == a || wfn->atomic_Z[b] == 0.0) continue;
        double dx = wfn->atom_xyz[3 * a + 0] - wfn->atom_xyz[3 * b + 0];
        double dy = wfn->atom_xyz[3 * a + 1] - wfn->atom_xyz[3 * b + 1];
        double dz = wfn->atom_xyz[3 * a + 2] - wfn->atom_xyz[3 * b + 2];
        double rab = sqrt(dx * dx + dy * dy + dz * dz);
        if (rab > 0.0) vnn += 0.5 * za * wfn->atomic_Z[b] / rab;
    }
    return vnn;
}

static void aim_h5_retry_diffuse_cp_search(
    aim_ctx *ctx,
    const aim_density_source *src_opt,
    const aim_wfn *wfn_opt,
    const aim_multipole_approx_density_options *mad_opt_opt,
    double n_elec,
    int32_t max_cps,
    aim_cp *cps,
    aim_cp_search_options *cp_opt_io,
    aim_cp_search_report *cp_rep_io,
    aim_multipole_approx_density_report *mad_rep_opt,
    int32_t *rc_cp_io)
{
    if (n_elec <= 1e-14 && cp_rep_io->n_written == 0) {
        *rc_cp_io = AIM_OK;
        return;
    }
    if (*rc_cp_io == AIM_ERR_CONVERGE &&
        (cp_rep_io->status_flags & AIM_CPS_PH_MISMATCH) &&
        (cp_rep_io->status_flags & (AIM_CPS_DENSITY_AT_BOX | AIM_CPS_BELOW_FLOOR_ZEROS | AIM_CPS_SEPARATE_REGIONS))) {
        aim_cp_search_options retry_opt = *cp_opt_io;
        retry_opt.box_margin = fmax(cp_opt_io->box_margin, 28.0);
        retry_opt.rho_floor = fmin(1e-5, fmax(1e-7, 10.0 * cp_rep_io->box_face_rho_max));
        aim_cp *rcps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
        if (!rcps) return;
        aim_cp_search_report rrep;
        aim_multipole_approx_density_report rmrep;
        memset(&rrep, 0, sizeof(rrep));
        memset(&rmrep, 0, sizeof(rmrep));
        int32_t rc2 = AIM_ERR_ARG;
        if (src_opt && mad_opt_opt) {
            rc2 = aim_search_critical_points_multipole_approx_density_source(
                ctx, src_opt, &retry_opt, mad_opt_opt, max_cps, rcps, &rrep, &rmrep);
        } else if (wfn_opt) {
            rc2 = aim_search_critical_points(ctx, wfn_opt, &retry_opt, max_cps, rcps, &rrep);
        }
        if (rc2 == AIM_OK || (rrep.euler == 1 && !(rrep.status_flags & AIM_CPS_DENSITY_AT_BOX))) {
            int32_t nw = rrep.n_written < max_cps ? rrep.n_written : max_cps;
            if (nw > 0) memcpy(cps, rcps, (size_t)nw * sizeof(aim_cp));
            *cp_opt_io = retry_opt;
            *cp_rep_io = rrep;
            if (mad_rep_opt && src_opt && mad_opt_opt) *mad_rep_opt = rmrep;
            *rc_cp_io = AIM_OK;
        }
        free(rcps);
    }
    if (*rc_cp_io == AIM_ERR_CONVERGE && (cp_rep_io->status_flags & AIM_CPS_PH_MISMATCH) && n_elec > 1e-14) {
        static const double tail_floors[] = {1e-7, 1e-6, 1e-5, 1e-4};
        for (size_t fk = 0; fk < sizeof(tail_floors) / sizeof(tail_floors[0]); ++fk) {
            double fl = tail_floors[fk];
            if (cp_opt_io->rho_floor >= fl) continue;
            int has_tail_cp = 0;
            for (int32_t i = 0; i < cp_rep_io->n_written; ++i) {
                if (cps[i].rho < fl) { has_tail_cp = 1; break; }
            }
            if (!has_tail_cp) continue;
            aim_cp_search_options retry_opt = *cp_opt_io;
            retry_opt.rho_floor = fl;
            aim_cp *rcps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
            if (!rcps) break;
            aim_cp_search_report rrep;
            memset(&rrep, 0, sizeof(rrep));
            int32_t rc2 = AIM_ERR_ARG;
            if (src_opt) {
                rc2 = aim_search_critical_points_source(ctx, src_opt, &retry_opt, max_cps, rcps, &rrep);
            } else if (wfn_opt) {
                rc2 = aim_search_critical_points(ctx, wfn_opt, &retry_opt, max_cps, rcps, &rrep);
            }
            if (rrep.counts_nbrc[0] >= 1 &&
                (rc2 == AIM_OK || (rrep.euler == 1 && !(rrep.status_flags & AIM_CPS_DENSITY_AT_BOX)))) {
                int32_t nw = rrep.n_written < max_cps ? rrep.n_written : max_cps;
                if (nw > 0) memcpy(cps, rcps, (size_t)nw * sizeof(aim_cp));
                *cp_opt_io = retry_opt;
                *cp_rep_io = rrep;
                *rc_cp_io = AIM_OK;
                free(rcps);
                break;
            }
            free(rcps);
        }
    }
}

static int aim_h5_eval_density_rg(
    const aim_density_source *src_opt,
    const aim_wfn *wfn_opt,
    const double pt[3],
    double *scr,
    double *rho_out,
    double grad_out[3])
{
    int32_t order = grad_out ? 1 : 0;
    double r = 0.0;
    double g[3] = {0.0, 0.0, 0.0};
    int32_t rc = AIM_ERR_ARG;
    if (src_opt && src_opt->eval) {
        rc = src_opt->eval(src_opt->user, pt, order, scr, &r, grad_out ? g : NULL, NULL);
    } else if (wfn_opt) {
        aim_eval_density_point_buf(wfn_opt, pt, order, scr, &r, grad_out ? g : NULL, NULL, NULL, NULL, NULL);
        rc = AIM_OK;
    }
    if (rc != AIM_OK || !isfinite(r)) return 0;
    if (grad_out) {
        if (!isfinite(g[0]) || !isfinite(g[1]) || !isfinite(g[2])) return 0;
        grad_out[0] = g[0];
        grad_out[1] = g[1];
        grad_out[2] = g[2];
    }
    *rho_out = r;
    return 1;
}

/* Account for verified SO(3)-isotropic S^2 radial maximum shells enclosing isolated Cage CPs. */
static void aim_h5_resolve_spherical_shell_morse_bott(
    const aim_density_source *src_opt,
    const aim_wfn *wfn_opt,
    const aim_cp *cps,
    aim_cp_search_report *cp_rep_io,
    int32_t *rc_cp_io)
{
    if (!cps || !cp_rep_io || !rc_cp_io || *rc_cp_io != AIM_ERR_CONVERGE) return;
    const int32_t bad_flags = AIM_CPS_TRUNCATED | AIM_CPS_LOCAL_TEST_FAILED | AIM_CPS_STILL_FINDING |
                              AIM_CPS_DENSITY_AT_BOX | AIM_CPS_SEPARATE_REGIONS | AIM_CPS_SOURCE_FAILED;
    if (cp_rep_io->n_degenerate <= 0 || cp_rep_io->n_written <= 0 ||
        (cp_rep_io->status_flags & AIM_CPS_PH_MISMATCH) == 0 ||
        (cp_rep_io->status_flags & bad_flags) != 0 ||
        cp_rep_io->euler >= 1 || ((1 - cp_rep_io->euler) % 2) != 0) {
        return;
    }

    size_t n_scr = 10u;
    if (src_opt) {
        n_scr = (src_opt->n_scratch > 0) ? (size_t)src_opt->n_scratch : 1u;
    } else if (wfn_opt && wfn_opt->nao > 0) {
        n_scr = 10u * (size_t)wfn_opt->nao;
    }
    double *scr = (double *)calloc(n_scr, sizeof(double));
    if (!scr) return;

    const double inv_s3 = 1.0 / sqrt(3.0);
    const double dirs14[14][3] = {
        { 1.0,  0.0,  0.0}, {-1.0,  0.0,  0.0},
        { 0.0,  1.0,  0.0}, { 0.0, -1.0,  0.0},
        { 0.0,  0.0,  1.0}, { 0.0,  0.0, -1.0},
        { inv_s3,  inv_s3,  inv_s3}, { inv_s3,  inv_s3, -inv_s3},
        { inv_s3, -inv_s3,  inv_s3}, { inv_s3, -inv_s3, -inv_s3},
        {-inv_s3,  inv_s3,  inv_s3}, {-inv_s3,  inv_s3, -inv_s3},
        {-inv_s3, -inv_s3,  inv_s3}, {-inv_s3, -inv_s3, -inv_s3}
    };
    const double inv_phi = 0.6180339887498948482;

    int32_t euler_mb = cp_rep_io->euler;
    for (int32_t i = 0; i < cp_rep_io->n_written; ++i) {
        if (cps[i].type != AIM_CP_CAGE) continue;
        const double *c = cps[i].xyz;
        const double rho_c = fmax(0.0, cps[i].rho);

        double r_grid[166];
        double rho_grid[166];
        int ok_scan = 1;
        double r_val = 0.004;
        for (int m = 0; m <= 165; ++m) {
            r_grid[m] = r_val;
            double pt[3] = {c[0], c[1], c[2] + r_val};
            if (!aim_h5_eval_density_rg(src_opt, wfn_opt, pt, scr, &rho_grid[m], NULL)) {
                ok_scan = 0;
                break;
            }
            r_val *= 1.05;
        }
        if (!ok_scan) continue;

        int best_m = -1;
        double best_rho = fmax(1.02 * rho_c, 10.0 * cp_rep_io->rho_floor);
        for (int m = 1; m <= 164; ++m) {
            if (rho_grid[m] >= rho_grid[m - 1] && rho_grid[m] >= rho_grid[m + 1] &&
                rho_grid[m] > best_rho) {
                best_rho = rho_grid[m];
                best_m = m;
            }
        }
        if (best_m < 0) continue;

        double a = r_grid[best_m - 1], b = r_grid[best_m + 1];
        double x1 = b - inv_phi * (b - a);
        double x2 = a + inv_phi * (b - a);
        double f1 = 0.0, f2 = 0.0;
        double pt1[3] = {c[0], c[1], c[2] + x1};
        double pt2[3] = {c[0], c[1], c[2] + x2};
        if (!aim_h5_eval_density_rg(src_opt, wfn_opt, pt1, scr, &f1, NULL) ||
            !aim_h5_eval_density_rg(src_opt, wfn_opt, pt2, scr, &f2, NULL)) {
            continue;
        }
        for (int it = 0; it < 36; ++it) {
            if (f1 < f2) {
                a = x1; x1 = x2; f1 = f2;
                x2 = a + inv_phi * (b - a);
                double pt_n[3] = {c[0], c[1], c[2] + x2};
                if (!aim_h5_eval_density_rg(src_opt, wfn_opt, pt_n, scr, &f2, NULL)) break;
            } else {
                b = x2; x2 = x1; f2 = f1;
                x1 = b - inv_phi * (b - a);
                double pt_n[3] = {c[0], c[1], c[2] + x1};
                if (!aim_h5_eval_density_rg(src_opt, wfn_opt, pt_n, scr, &f1, NULL)) break;
            }
        }
        const double r_star = 0.5 * (a + b);
        double rho_star = 0.0, rho_in = 0.0, rho_out = 0.0;
        double pt_s[3] = {c[0], c[1], c[2] + r_star};
        double pt_i[3] = {c[0], c[1], c[2] + 0.92 * r_star};
        double pt_o[3] = {c[0], c[1], c[2] + 1.08 * r_star};
        if (!aim_h5_eval_density_rg(src_opt, wfn_opt, pt_s, scr, &rho_star, NULL) ||
            !aim_h5_eval_density_rg(src_opt, wfn_opt, pt_i, scr, &rho_in, NULL) ||
            !aim_h5_eval_density_rg(src_opt, wfn_opt, pt_o, scr, &rho_out, NULL)) {
            continue;
        }
        if (!(rho_star > 1.02 * rho_c) ||
            !(rho_in < rho_star - 1e-6 * rho_star) ||
            !(rho_out < rho_star - 1e-6 * rho_star)) {
            continue;
        }

        int has_attr_in_shell = 0;
        for (int32_t j = 0; j < cp_rep_io->n_written; ++j) {
            if (cps[j].type != AIM_CP_ATTRACTOR) continue;
            const double dx = cps[j].xyz[0] - c[0];
            const double dy = cps[j].xyz[1] - c[1];
            const double dz = cps[j].xyz[2] - c[2];
            const double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d >= 0.5 * r_star && d <= 1.5 * r_star) {
                has_attr_in_shell = 1;
                break;
            }
        }
        if (has_attr_in_shell) continue;

        const double g_tol = 1e-3 * (rho_star / fmax(r_star, 1e-3));
        int iso_ok = 1;
        for (int d = 0; d < 14; ++d) {
            double ptd[3] = {
                c[0] + r_star * dirs14[d][0],
                c[1] + r_star * dirs14[d][1],
                c[2] + r_star * dirs14[d][2]
            };
            double rho_d = 0.0, gd[3] = {0.0, 0.0, 0.0};
            if (!aim_h5_eval_density_rg(src_opt, wfn_opt, ptd, scr, &rho_d, gd)) {
                iso_ok = 0;
                break;
            }
            const double gn_d = hypot(hypot(gd[0], gd[1]), gd[2]);
            if (fabs(rho_d - rho_star) > 1e-4 * rho_star || gn_d > g_tol) {
                iso_ok = 0;
                break;
            }
        }
        if (iso_ok) euler_mb += 2;
    }

    free(scr);
    if (euler_mb == 1) {
        cp_rep_io->euler = 1;
        cp_rep_io->status_flags &= ~AIM_CPS_PH_MISMATCH;
        *rc_cp_io = AIM_OK;
    }
}

static int32_t aim_h5_uf_find(int32_t *parent, int32_t x)
{
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}

static void aim_h5_uf_union(int32_t *parent, int32_t a, int32_t b)
{
    int32_t ra = aim_h5_uf_find(parent, a);
    int32_t rb = aim_h5_uf_find(parent, b);
    if (ra != rb) {
        if (ra < rb) parent[rb] = ra;
        else parent[ra] = rb;
    }
}

/* Verify per-component Poincare-Hopf closure (chi_r == 1) when fragments are disconnected above rho_floor. */
static int32_t aim_h5_resolve_disconnected_components(
    const aim_density_source *src_opt,
    const aim_wfn *wfn_opt,
    const aim_cp *cps,
    aim_cp_search_report *cp_rep_io,
    int32_t *rc_cp_io)
{
    if (!cps || !cp_rep_io || !rc_cp_io || *rc_cp_io != AIM_ERR_CONVERGE) return 1;
    const int32_t bad_flags = AIM_CPS_TRUNCATED | AIM_CPS_LOCAL_TEST_FAILED | AIM_CPS_STILL_FINDING |
                              AIM_CPS_DENSITY_AT_BOX | AIM_CPS_SOURCE_FAILED | AIM_CPS_DEGENERATE_POINTS;
    if (cp_rep_io->n_written < 2 || cp_rep_io->euler < 2 ||
        cp_rep_io->n_written != cp_rep_io->n_found ||
        cp_rep_io->n_degenerate != 0 || cp_rep_io->n_unconverged != 0 ||
        cp_rep_io->n_local_test_failed != 0 ||
        (cp_rep_io->status_flags & AIM_CPS_PH_MISMATCH) == 0 ||
        (cp_rep_io->status_flags & AIM_CPS_SEPARATE_REGIONS) == 0 ||
        (cp_rep_io->status_flags & bad_flags) != 0) {
        return 1;
    }

    size_t n_scr = 10u;
    if (src_opt) {
        n_scr = (src_opt->n_scratch > 0) ? (size_t)src_opt->n_scratch : 1u;
    } else if (wfn_opt && wfn_opt->nao > 0) {
        n_scr = 10u * (size_t)wfn_opt->nao;
    }
    double *scr = (double *)calloc(n_scr, sizeof(double));
    if (!scr) return 1;

    const int32_t nw = cp_rep_io->n_written;
    const int32_t nat = src_opt ? src_opt->n_centers : (wfn_opt ? aim_wfn_natoms(wfn_opt) : 0);
    const double *axyz = src_opt ? src_opt->center_xyz : (wfn_opt ? wfn_opt->atom_xyz : NULL);
    const int32_t max_nodes = nw + ((nat > 0 && axyz) ? nat : 0);

    double *pts = (double *)malloc(3u * (size_t)max_nodes * sizeof(double));
    int32_t *parent = (int32_t *)malloc((size_t)max_nodes * sizeof(int32_t));
    int32_t *roots = (int32_t *)malloc((size_t)nw * sizeof(int32_t));
    int32_t *comp_n = (int32_t *)calloc((size_t)nw, sizeof(int32_t));
    int32_t *comp_chi = (int32_t *)calloc((size_t)nw, sizeof(int32_t));
    if (!pts || !parent || !roots || !comp_n || !comp_chi) {
        free(scr); free(pts); free(parent); free(roots); free(comp_n); free(comp_chi);
        return 1;
    }

    const double floor_cut = fmax(cp_rep_io->rho_floor, 1e-12);
    for (int32_t i = 0; i < nw; ++i) {
        memcpy(pts + 3u * (size_t)i, cps[i].xyz, 3u * sizeof(double));
    }
    int32_t n_nodes = nw;
    if (nat > 0 && axyz) {
        for (int32_t a = 0; a < nat; ++a) {
            double ra = 0.0;
            if (aim_h5_eval_density_rg(src_opt, wfn_opt, axyz + 3u * (size_t)a, scr, &ra, NULL) &&
                ra >= floor_cut) {
                memcpy(pts + 3u * (size_t)n_nodes, axyz + 3u * (size_t)a, 3u * sizeof(double));
                ++n_nodes;
            }
        }
    }
    for (int32_t i = 0; i < n_nodes; ++i) parent[i] = i;

    int eval_ok = 1;
    for (int32_t i = 0; i < n_nodes && eval_ok; ++i) {
        for (int32_t j = i + 1; j < n_nodes && eval_ok; ++j) {
            if (aim_h5_uf_find(parent, i) == aim_h5_uf_find(parent, j)) continue;
            const double *p0 = pts + 3u * (size_t)i;
            const double *p1 = pts + 3u * (size_t)j;
            const double dx = p1[0] - p0[0];
            const double dy = p1[1] - p0[1];
            const double dz = p1[2] - p0[2];
            const double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d <= 1e-8) {
                aim_h5_uf_union(parent, i, j);
                continue;
            }
            int connected = 1;
            for (int m = 1; m <= 15; ++m) {
                const double t = (double)m / 16.0;
                double pmid[3] = {p0[0] + t * dx, p0[1] + t * dy, p0[2] + t * dz};
                double rmid = 0.0;
                if (!aim_h5_eval_density_rg(src_opt, wfn_opt, pmid, scr, &rmid, NULL)) {
                    eval_ok = 0;
                    connected = 0;
                    break;
                }
                if (rmid < floor_cut) {
                    connected = 0;
                    break;
                }
            }
            if (connected) aim_h5_uf_union(parent, i, j);
        }
    }

    int32_t k_comps = 0;
    int all_valid = eval_ok;
    if (all_valid) {
        for (int32_t i = 0; i < nw; ++i) {
            int32_t r = aim_h5_uf_find(parent, i);
            int32_t cid = -1;
            for (int32_t c = 0; c < k_comps; ++c) {
                if (roots[c] == r) { cid = c; break; }
            }
            if (cid < 0) {
                cid = k_comps;
                roots[k_comps++] = r;
            }
            int32_t sgn = 0;
            if (cps[i].type == AIM_CP_ATTRACTOR) {
                ++comp_n[cid];
                sgn = 1;
            } else if (cps[i].type == AIM_CP_BOND) {
                sgn = -1;
            } else if (cps[i].type == AIM_CP_RING) {
                sgn = 1;
            } else if (cps[i].type == AIM_CP_CAGE) {
                sgn = -1;
            } else {
                all_valid = 0;
                break;
            }
            comp_chi[cid] += sgn;
        }
    }

    if (all_valid && k_comps >= 2 && k_comps == cp_rep_io->euler) {
        for (int32_t c = 0; c < k_comps; ++c) {
            if (comp_n[c] < 1 || comp_chi[c] != 1) {
                all_valid = 0;
                break;
            }
        }
    } else {
        all_valid = 0;
    }

    int32_t ret_euler = 1;
    if (all_valid) {
        cp_rep_io->status_flags &= ~AIM_CPS_PH_MISMATCH;
        *rc_cp_io = AIM_OK;
        ret_euler = k_comps;
    }

    free(scr); free(pts); free(parent); free(roots); free(comp_n); free(comp_chi);
    return ret_euler;
}

typedef struct aim_h5_1c_bucket {
    double *xyz;
    double *wts;
    int32_t *basin;
    size_t len;
    size_t cap;
} aim_h5_1c_bucket;

typedef struct aim_h5_1c_collector {
    int32_t n_threads;
    aim_h5_1c_bucket *buckets;
} aim_h5_1c_collector;

static int32_t aim_h5_1c_sample_sink(
    int32_t basin_idx, int32_t atom_idx, int32_t tid,
    aim_int n_pts, const double *xyz, const double *wts, void *user)
{
    (void)atom_idx;
    if (n_pts <= 0) return AIM_OK;
    aim_h5_1c_collector *col = (aim_h5_1c_collector *)user;
    int32_t use_tid = (tid >= 0 && tid < col->n_threads) ? tid : 0;
    aim_h5_1c_bucket *b = &col->buckets[use_tid];
    size_t add = (size_t)n_pts;
    if (b->len + add > b->cap) {
        size_t ncap = b->cap ? b->cap : 4096u;
        while (ncap < b->len + add) ncap *= 2u;
        double *nx = (double *)realloc(b->xyz, 3u * ncap * sizeof(double));
        double *nw = (double *)realloc(b->wts, ncap * sizeof(double));
        int32_t *nb = (int32_t *)realloc(b->basin, ncap * sizeof(int32_t));
        if (!nx || !nw || !nb) {
            if (nx) b->xyz = nx;
            if (nw) b->wts = nw;
            if (nb) b->basin = nb;
            return AIM_ERR_NOMEM;
        }
        b->xyz = nx; b->wts = nw; b->basin = nb;
        b->cap = ncap;
    }
    memcpy(b->xyz + 3u * b->len, xyz, 3u * add * sizeof(double));
    memcpy(b->wts + b->len, wts, add * sizeof(double));
    for (size_t i = 0; i < add; ++i) b->basin[b->len + i] = basin_idx;
    b->len += add;
    return AIM_OK;
}

typedef struct aim_h5_1c_iqa_worker_ctx {
    const aim_wfn *wfn;
    const int *idx_xp1;
    const int *idx_yp1;
    const int *idx_zp1;
    const double *xyz;
    const double *wts;
    int32_t n_threads;
    double *t_vne;
    double *t_vh;
    double *t_vxc;
} aim_h5_1c_iqa_worker_ctx;

static void aim_h5_1c_iqa_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_h5_1c_iqa_worker_ctx *wc = (aim_h5_1c_iqa_worker_ctx *)arg;
    const aim_wfn *wfn = wc->wfn;
    int32_t use_tid = (tid >= 0 && tid < wc->n_threads) ? tid : 0;
    size_t scr_len = (size_t)wfn->nao + (size_t)(1 + wfn->n_xc_modes);
    double *scr = (double *)calloc(scr_len, sizeof(double));
    if (!scr) return;
    double acc_vne = 0.0, acc_vh = 0.0, acc_vxc = 0.0;
    for (aim_int i = begin; i < end; ++i) {
        double rho = 0.0, vne = 0.0, vh = 0.0, vxc = 0.0;
        aim_eval_wfn_iqa_potentials_point(
            wfn, wc->xyz + 3u * (size_t)i, wc->idx_xp1, wc->idx_yp1, wc->idx_zp1,
            scr, &rho, &vne, &vh, &vxc);
        double w = wc->wts[i];
        acc_vne += w * vne;
        acc_vh  += w * vh;
        acc_vxc += w * vxc;
    }
    wc->t_vne[use_tid] += acc_vne;
    wc->t_vh[use_tid]  += acc_vh;
    wc->t_vxc[use_tid] += acc_vxc;
    free(scr);
}

typedef struct aim_h5_1c_kd_cell {
    size_t beg;
    size_t end;
    double xyz[3];
    double score;
    int32_t ax;
    double cut;
} aim_h5_1c_kd_cell;

static void aim_h5_1c_kd_eval_cell(
    const double *xyz, const double *bw, const double *pt_rho, const double *pt_mchi2,
    const size_t *perm, size_t beg, size_t end, aim_h5_1c_kd_cell *out)
{
    out->beg = beg;
    out->end = end;
    double wsum = 0.0, sx = 0.0, sy = 0.0, sz = 0.0;
    for (size_t k = beg; k < end; ++k) {
        size_t i = perm[k];
        double wabs = fabs(bw[i]) * (pt_rho[i] + 1e-4);
        if (!(wabs > 0.0)) wabs = fabs(bw[i]) * pt_mchi2[i] + 1e-18;
        wsum += wabs;
        sx += wabs * xyz[3u * i + 0u];
        sy += wabs * xyz[3u * i + 1u];
        sz += wabs * xyz[3u * i + 2u];
    }
    double mx = (wsum > 0.0) ? (sx / wsum) : 0.0;
    double my = (wsum > 0.0) ? (sy / wsum) : 0.0;
    double mz = (wsum > 0.0) ? (sz / wsum) : 0.0;
    out->xyz[0] = mx;
    out->xyz[1] = my;
    out->xyz[2] = mz;
    double vx = 0.0, vy = 0.0, vz = 0.0;
    for (size_t k = beg; k < end; ++k) {
        size_t i = perm[k];
        double wabs = fabs(bw[i]) * (pt_rho[i] + 1e-4);
        if (!(wabs > 0.0)) wabs = fabs(bw[i]) * pt_mchi2[i] + 1e-18;
        double dx = xyz[3u * i + 0u] - mx;
        double dy = xyz[3u * i + 1u] - my;
        double dz = xyz[3u * i + 2u] - mz;
        vx += wabs * dx * dx;
        vy += wabs * dy * dy;
        vz += wabs * dz * dz;
    }
    if (vx >= vy && vx >= vz) {
        out->ax = 0; out->cut = mx; out->score = vx;
    } else if (vy >= vz) {
        out->ax = 1; out->cut = my; out->score = vy;
    } else {
        out->ax = 2; out->cut = mz; out->score = vz;
    }
}

static void aim_h5_1c_kd_heap_push(aim_h5_1c_kd_cell *heap, size_t *n_io, const aim_h5_1c_kd_cell *c)
{
    size_t i = (*n_io)++;
    while (i > 0u) {
        size_t p = (i - 1u) / 2u;
        if (heap[p].score >= c->score) break;
        heap[i] = heap[p];
        i = p;
    }
    heap[i] = *c;
}

static aim_h5_1c_kd_cell aim_h5_1c_kd_heap_pop(aim_h5_1c_kd_cell *heap, size_t *n_io)
{
    aim_h5_1c_kd_cell top = heap[0];
    size_t n = --(*n_io);
    if (n > 0u) {
        aim_h5_1c_kd_cell x = heap[n];
        size_t i = 0u;
        while (2u * i + 1u < n) {
            size_t l = 2u * i + 1u, r = l + 1u;
            size_t m = (r < n && heap[r].score > heap[l].score) ? r : l;
            if (x.score >= heap[m].score) break;
            heap[i] = heap[m];
            i = m;
        }
        heap[i] = x;
    }
    return top;
}

typedef struct aim_h5_1c_pass1_ctx {
    const aim_wfn *wfn;
    const double *xyz;
    const double *bw;
    double *pt_rho;
    double *pt_mchi2;
    int32_t n_threads;
    double *t_vne;
} aim_h5_1c_pass1_ctx;

static void aim_h5_1c_pass1_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_h5_1c_pass1_ctx *p1 = (aim_h5_1c_pass1_ctx *)arg;
    const aim_wfn *wfn = p1->wfn;
    int32_t use_tid = (tid >= 0 && tid < p1->n_threads) ? tid : 0;
    double *scr = (double *)calloc((size_t)(wfn->nao > 0 ? wfn->nao : 1), sizeof(double));
    if (!scr) return;
    double acc_vne = 0.0;
    for (aim_int i = begin; i < end; ++i) {
        double rho = 0.0, vne = 0.0, mc2 = 0.0;
        aim_eval_wfn_iqa_rho_vne_point(wfn, p1->xyz + 3u * (size_t)i, scr, &rho, &vne, &mc2);
        p1->pt_rho[i] = rho;
        p1->pt_mchi2[i] = mc2;
        acc_vne += p1->bw[i] * vne;
    }
    p1->t_vne[use_tid] += acc_vne;
    free(scr);
}

typedef struct aim_h5_1c_pass2_ctx {
    const aim_wfn *wfn;
    const int *idx_xp1;
    const int *idx_yp1;
    const int *idx_zp1;
    const double *xyz;
    const double *bw;
    const double *pt_rho;
    const size_t *perm;
    const aim_h5_1c_kd_cell *cells;
    int32_t n_threads;
    double *t_vh;
    double *t_vxc;
} aim_h5_1c_pass2_ctx;

static void aim_h5_1c_pass2_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_h5_1c_pass2_ctx *p2 = (aim_h5_1c_pass2_ctx *)arg;
    const aim_wfn *wfn = p2->wfn;
    int32_t use_tid = (tid >= 0 && tid < p2->n_threads) ? tid : 0;
    size_t jet_len = (size_t)4 * (size_t)(1 + wfn->n_xc_modes);
    double *jet4 = (double *)calloc(jet_len, sizeof(double));
    double *scr = (double *)calloc((size_t)(wfn->nao > 0 ? wfn->nao : 1), sizeof(double));
    if (!jet4 || !scr) {
        free(jet4); free(scr);
        return;
    }
    double acc_vh = 0.0, acc_vxc = 0.0;
    for (aim_int c = begin; c < end; ++c) {
        const aim_h5_1c_kd_cell *cell = &p2->cells[c];
        aim_eval_wfn_hermite_potentials_jet1(
            wfn, cell->xyz, p2->idx_xp1, p2->idx_yp1, p2->idx_zp1, jet4);
        for (size_t k = cell->beg; k < cell->end; ++k) {
            size_t idx = p2->perm[k];
            double vh = 0.0, vxc = 0.0;
            aim_eval_wfn_iqa_vee_from_jet1_point(
                wfn, p2->xyz + 3u * idx, cell->xyz, jet4, p2->pt_rho[idx], scr, &vh, &vxc);
            double w = p2->bw[idx];
            acc_vh  += w * vh;
            acc_vxc += w * vxc;
        }
    }
    p2->t_vh[use_tid]  += acc_vh;
    p2->t_vxc[use_tid] += acc_vxc;
    free(jet4);
    free(scr);
}

static int aim_h5_1c_kd_cmp_count_desc(const void *a, const void *b)
{
    const aim_h5_1c_kd_cell *ca = (const aim_h5_1c_kd_cell *)a;
    const aim_h5_1c_kd_cell *cb = (const aim_h5_1c_kd_cell *)b;
    size_t na = ca->end - ca->beg;
    size_t nb = cb->end - cb->beg;
    if (na > nb) return -1;
    if (na < nb) return 1;
    return 0;
}

static int32_t aim_h5_run_1c_topological_bk(
    aim_ctx *use_ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *cp_opt,
    int32_t expected_euler,
    int32_t has_nna,
    int32_t try_iqa,
    int32_t *got_iqa_io,
    int32_t max_basins,
    aim_atom_result *atoms_out,
    aim_basin_error *errs_out,
    int32_t *n_out_basins)
{
    const int32_t nat = aim_wfn_natoms(wfn);
    *n_out_basins = nat;
    int32_t do_iqa = try_iqa;
    if (do_iqa && wfn->pair_unavailable) {
        if (*got_iqa_io == -1) return AIM_ERR_UNSUPPORTED; /* strict ON caller indicated via *got_iqa_io == -1 */
        do_iqa = 0;
    }
    *got_iqa_io = do_iqa;

    aim_basin_flow_result *fb = (aim_basin_flow_result *)calloc((size_t)max_basins, sizeof(*fb));
    if (!fb) return AIM_ERR_NOMEM;
    aim_basin_flow_options fo1;
    memset(&fo1, 0, sizeof(fo1));
    fo1.density_cutoff = 1e-12;
    fo1.population_tolerance = 1e-4;
    fo1.max_angular_patches = (do_iqa && !has_nna) ? 512 : 1024;
    aim_density_basins_report frep;
    memset(&frep, 0, sizeof(frep));

    int32_t nth = aim_ctx_num_threads(use_ctx);
    if (nth < 1) nth = 1;
    aim_h5_1c_collector col;
    memset(&col, 0, sizeof(col));
    col.n_threads = nth;
    if (do_iqa) {
        col.buckets = (aim_h5_1c_bucket *)calloc((size_t)nth, sizeof(aim_h5_1c_bucket));
        if (!col.buckets) { free(fb); return AIM_ERR_NOMEM; }
    }

    int32_t rc_bas = do_iqa
        ? aim_integrate_wfn_basins_flow_sampled(use_ctx, wfn, cp_opt, &fo1, max_basins, fb, &frep, aim_h5_1c_sample_sink, &col)
        : aim_integrate_density_basins_flow(use_ctx, wfn, cp_opt, &fo1, max_basins, fb, &frep);

    int32_t nb = frep.n_basins;
    double *b_vne = NULL, *b_vh = NULL, *b_vxc = NULL;
    size_t *b_pts = NULL;
    if (do_iqa && nb > 0 && (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE)) {
        int32_t saved_pidx = use_ctx->progress_phase_idx;
        int32_t saved_pcnt = use_ctx->progress_phase_cnt;
        aim_ctx_set_progress_phase(use_ctx, saved_pidx + 1, saved_pcnt);
        aim_report_progress(use_ctx, "iqa", 0.0, 0, nb, "starting 3D IQA quadrature");
        b_vne = (double *)calloc((size_t)nb, sizeof(double));
        b_vh  = (double *)calloc((size_t)nb, sizeof(double));
        b_vxc = (double *)calloc((size_t)nb, sizeof(double));
        b_pts = (size_t *)calloc((size_t)nb, sizeof(size_t));
        int idx_xp1[560], idx_yp1[560], idx_zp1[560];
        for (int s = 0; s <= 12; ++s) {
            for (int t = s; t >= 0; --t) {
                for (int w = s - t; w >= 0; --w) {
                    int v = s - t - w;
                    int id0 = aim_tuv_idx(t, w, v);
                    idx_xp1[id0] = aim_tuv_idx(t + 1, w, v);
                    idx_yp1[id0] = aim_tuv_idx(t, w + 1, v);
                    idx_zp1[id0] = aim_tuv_idx(t, w, v + 1);
                }
            }
        }
        double *t_vne = (double *)calloc((size_t)nth, sizeof(double));
        double *t_vh  = (double *)calloc((size_t)nth, sizeof(double));
        double *t_vxc = (double *)calloc((size_t)nth, sizeof(double));
        if (b_vne && b_vh && b_vxc && b_pts && t_vne && t_vh && t_vxc) {
            for (int32_t t = 0; t < nth; ++t) {
                for (size_t i = 0; i < col.buckets[t].len; ++i) {
                    int32_t bi = col.buckets[t].basin[i];
                    if (bi >= 0 && bi < nb) ++b_pts[bi];
                }
            }
            for (int32_t b = 0; b < nb; ++b) {
                if (b_pts[b] == 0u) {
                    aim_report_progress(use_ctx, "iqa", (double)(b + 1) / (double)nb, b + 1, nb, NULL);
                    continue;
                }
                if (use_ctx && use_ctx->progress_fn) {
                    char ibuf[96];
                    (void)snprintf(ibuf, sizeof(ibuf), "basin %d/%d (%zu pts)",
                                   (int)(b + 1), (int)nb, b_pts[b]);
                    aim_report_progress(use_ctx, "iqa", (double)b / (double)nb, b, nb, ibuf);
                }
                double *bx = (double *)malloc(3u * b_pts[b] * sizeof(double));
                double *bw = (double *)malloc(b_pts[b] * sizeof(double));
                if (bx && bw) {
                    size_t pos = 0u;
                    for (int32_t t = 0; t < nth; ++t) {
                        for (size_t i = 0; i < col.buckets[t].len; ++i) {
                            if (col.buckets[t].basin[i] == b) {
                                memcpy(bx + 3u * pos, col.buckets[t].xyz + 3u * i, 3u * sizeof(double));
                                bw[pos++] = col.buckets[t].wts[i];
                            }
                        }
                    }
                    memset(t_vne, 0, (size_t)nth * sizeof(double));
                    memset(t_vh,  0, (size_t)nth * sizeof(double));
                    memset(t_vxc, 0, (size_t)nth * sizeof(double));
                    if (pos <= 49152u) {
                        aim_h5_1c_iqa_worker_ctx wc = {
                            wfn, idx_xp1, idx_yp1, idx_zp1, bx, bw, nth, t_vne, t_vh, t_vxc
                        };
                        aim_parallel_for(use_ctx, (aim_int)pos, aim_h5_1c_iqa_worker, &wc);
                    } else {
                        double *pt_rho = (double *)calloc(pos, sizeof(double));
                        double *pt_mc2 = (double *)calloc(pos, sizeof(double));
                        size_t *perm = (size_t *)malloc(pos * sizeof(size_t));
                        size_t max_cells = 16384u;
                        if (max_cells > pos / 4u) max_cells = pos / 4u;
                        if (max_cells < 64u) max_cells = 64u;
                        aim_h5_1c_kd_cell *heap = (aim_h5_1c_kd_cell *)malloc((max_cells + 64u) * sizeof(*heap));
                        aim_h5_1c_kd_cell *leaves = (aim_h5_1c_kd_cell *)malloc((max_cells + 64u) * sizeof(*leaves));
                        if (pt_rho && pt_mc2 && perm && heap && leaves) {
                            aim_h5_1c_pass1_ctx p1 = {wfn, bx, bw, pt_rho, pt_mc2, nth, t_vne};
                            aim_parallel_for(use_ctx, (aim_int)pos, aim_h5_1c_pass1_worker, &p1);
                            aim_report_progress(use_ctx, "iqa", ((double)b + 0.35) / (double)nb, b, nb, "building KD-tree");
                            size_t n_act = 0u;
                            for (size_t i = 0u; i < pos; ++i) {
                                if (fabs(bw[i]) * (pt_rho[i] + pt_mc2[i]) > 1e-18) perm[n_act++] = i;
                            }
                            if (n_act > 0u) {
                                size_t heap_n = 0u, leaf_n = 0u;
                                aim_h5_1c_kd_cell root;
                                aim_h5_1c_kd_eval_cell(bx, bw, pt_rho, pt_mc2, perm, 0u, n_act, &root);
                                if (root.end - root.beg > 1u && root.score > 0.0) {
                                    aim_h5_1c_kd_heap_push(heap, &heap_n, &root);
                                } else {
                                    leaves[leaf_n++] = root;
                                }
                                while (heap_n > 0u && (heap_n + leaf_n) < max_cells) {
                                    aim_h5_1c_kd_cell c = aim_h5_1c_kd_heap_pop(heap, &heap_n);
                                    size_t lo = c.beg, hi = c.end;
                                    while (lo < hi) {
                                        size_t pi = perm[lo];
                                        if (bx[3u * pi + (size_t)c.ax] <= c.cut) {
                                            ++lo;
                                        } else {
                                            --hi;
                                            perm[lo] = perm[hi];
                                            perm[hi] = pi;
                                        }
                                    }
                                    if (lo == c.beg || lo == c.end) lo = c.beg + (c.end - c.beg) / 2u;
                                    aim_h5_1c_kd_cell lc, rc_c;
                                    aim_h5_1c_kd_eval_cell(bx, bw, pt_rho, pt_mc2, perm, c.beg, lo, &lc);
                                    aim_h5_1c_kd_eval_cell(bx, bw, pt_rho, pt_mc2, perm, lo, c.end, &rc_c);
                                    if (lc.end - lc.beg > 1u && lc.score > 0.0) aim_h5_1c_kd_heap_push(heap, &heap_n, &lc);
                                    else leaves[leaf_n++] = lc;
                                    if (rc_c.end - rc_c.beg > 1u && rc_c.score > 0.0) aim_h5_1c_kd_heap_push(heap, &heap_n, &rc_c);
                                    else leaves[leaf_n++] = rc_c;
                                }
                                for (size_t i = 0u; i < heap_n; ++i) leaves[leaf_n++] = heap[i];
                                if (leaf_n > (size_t)nth && nth > 1) {
                                    qsort(leaves, leaf_n, sizeof(*leaves), aim_h5_1c_kd_cmp_count_desc);
                                    aim_h5_1c_kd_cell *bal = (aim_h5_1c_kd_cell *)malloc(leaf_n * sizeof(*bal));
                                    if (bal) {
                                        size_t q = leaf_n / (size_t)nth;
                                        size_t rem = leaf_n % (size_t)nth;
                                        for (size_t r = 0u; r < leaf_n; ++r) {
                                            size_t t = r % (size_t)nth;
                                            size_t row = r / (size_t)nth;
                                            size_t off_t = t * q + (t < rem ? t : rem);
                                            bal[off_t + row] = leaves[r];
                                        }
                                        memcpy(leaves, bal, leaf_n * sizeof(*leaves));
                                        free(bal);
                                    }
                                }
                                aim_report_progress(use_ctx, "iqa", ((double)b + 0.55) / (double)nb, b, nb, "Vee Hermite pass");
                                aim_h5_1c_pass2_ctx p2 = {
                                    wfn, idx_xp1, idx_yp1, idx_zp1, bx, bw, pt_rho, perm, leaves, nth, t_vh, t_vxc
                                };
                                aim_parallel_for(use_ctx, (aim_int)leaf_n, aim_h5_1c_pass2_worker, &p2);
                            }
                        } else {
                            aim_h5_1c_iqa_worker_ctx wc = {
                                wfn, idx_xp1, idx_yp1, idx_zp1, bx, bw, nth, t_vne, t_vh, t_vxc
                            };
                            aim_parallel_for(use_ctx, (aim_int)pos, aim_h5_1c_iqa_worker, &wc);
                        }
                        free(pt_rho); free(pt_mc2); free(perm); free(heap); free(leaves);
                    }
                    for (int32_t t = 0; t < nth; ++t) {
                        b_vne[b] += t_vne[t];
                        b_vh[b]  += t_vh[t];
                        b_vxc[b] += t_vxc[t];
                    }
                }
                free(bx); free(bw);
                aim_report_progress(use_ctx, "iqa", (double)(b + 1) / (double)nb, b + 1, nb, NULL);
            }
        }
        free(t_vne); free(t_vh); free(t_vxc);
        aim_report_progress(use_ctx, "iqa", 1.0, nb, nb, "IQA complete");
        aim_ctx_set_progress_phase(use_ctx, saved_pidx, saved_pcnt);
    }
    if (col.buckets) {
        for (int32_t t = 0; t < nth; ++t) {
            free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
        }
        free(col.buckets);
    }

    const int32_t allow_sep_euler = (expected_euler >= 2 && frep.search.euler == expected_euler &&
                                     (frep.search.status_flags & AIM_CPS_SEPARATE_REGIONS) != 0);
    const int32_t eff_ph_flag = allow_sep_euler ? 0 : AIM_DBAS_PH_MISMATCH;
    const int32_t fatal_dbas = eff_ph_flag | AIM_DBAS_UNCONVERGED_BASIN |
                               AIM_DBAS_NUCLEUS_WITH_SEVERAL | AIM_DBAS_NO_ROOM;
    const int32_t non_conv_fatal = eff_ph_flag | AIM_DBAS_NUCLEUS_WITH_SEVERAL | AIM_DBAS_NO_ROOM;
    if (rc_bas == AIM_ERR_CONVERGE && (frep.search.euler == 1 || allow_sep_euler) &&
        (frep.status_flags & non_conv_fatal) == 0 && nb > 0) {
        int all_clean = 1;
        double sum_abs_G = 0.0;
        for (int32_t k = 0; k < nb; ++k) {
            if (!fb[k].launch_samples_passed || fb[k].n_failed_streams != 0) { all_clean = 0; break; }
            if (isfinite(fb[k].G)) sum_abs_G += fabs(fb[k].G);
        }
        const double tol_sum_N = fmax(5e-3, fmax(2e-4 * fmax(1.0, wfn->nelec), 4.0 * (double)nb * fo1.population_tolerance));
        const double tol_sum_L = fmax(1e-3, 2e-5 * fmax(1.0, wfn->nelec));
        const double tol_max_L = fmax(fmax(5e-3, 50.0 * fo1.population_tolerance), 5e-3 * sum_abs_G);
        if (all_clean &&
            fabs(frep.sum_N - wfn->nelec) <= tol_sum_N &&
            fabs(frep.sum_L) <= tol_sum_L &&
            frep.max_abs_L <= tol_max_L) {
            for (int32_t k = 0; k < nb; ++k) fb[k].converged = 1;
            frep.n_unconverged_basins = 0;
            rc_bas = AIM_OK;
        }
    }
    const int32_t topo_ok = (frep.n_unconverged_basins == 0) &&
                            ((rc_bas == AIM_OK) ||
                             (rc_bas == AIM_ERR_CONVERGE && (frep.status_flags & fatal_dbas) == 0 &&
                              (frep.search.euler == 1 || allow_sep_euler)));
    if (rc_bas == AIM_ERR_CONVERGE && topo_ok) rc_bas = AIM_OK;

    if (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE || nb > 0) {
        uint8_t *atom_used = (uint8_t *)calloc((size_t)(nat > 0 ? nat : 1), sizeof(uint8_t));
        int32_t n_nna = 0;
        for (int32_t k = 0; k < nb; ++k) {
            int32_t a = fb[k].atom_index;
            if (a < 0 || a >= nat || (atom_used && atom_used[a])) ++n_nna;
            else if (atom_used) atom_used[a] = 1;
        }
        if (atom_used) memset(atom_used, 0, (size_t)(nat > 0 ? nat : 1) * sizeof(uint8_t));
        int32_t write_nna = (max_basins >= nat + n_nna) ? n_nna : 0;
        int32_t n_out = nat + write_nna;
        memset(atoms_out, 0, (size_t)n_out * sizeof(aim_atom_result));
        memset(errs_out, 0, (size_t)n_out * sizeof(aim_basin_error));
        for (int32_t a = 0; a < nat; ++a) {
            double vnn_a = aim_h5_vnn_half_wfn(wfn, a);
            atoms_out[a].atom_index = a;
            atoms_out[a].nuclear_charge = wfn->atomic_Z[a];
            memcpy(atoms_out[a].center, &wfn->atom_xyz[3 * a], 3 * sizeof(double));
            atoms_out[a].q = wfn->atomic_Z[a];
            atoms_out[a].volume = NAN;
            atoms_out[a].V_IQA = do_iqa ? vnn_a : NAN;
            atoms_out[a].E_IQA = do_iqa ? vnn_a : NAN;
            atoms_out[a].lambda_loc = NAN;
            errs_out[a].n_unconverged_panels = topo_ok ? 0 : 1;
        }
        int32_t nna_pos = nat;
        for (int32_t k = 0; k < nb; ++k) {
            int32_t orig_a = fb[k].atom_index;
            int32_t dst = orig_a;
            int is_nuc = (orig_a >= 0 && orig_a < nat && (!atom_used || !atom_used[orig_a]));
            if (is_nuc) {
                if (atom_used) atom_used[orig_a] = 1;
            } else {
                if (write_nna > 0 && nna_pos < n_out) dst = nna_pos++;
                else continue;
            }
            double vnn_d = is_nuc ? aim_h5_vnn_half_wfn(wfn, orig_a) : 0.0;
            atoms_out[dst].atom_index = is_nuc ? orig_a : -1;
            atoms_out[dst].nuclear_charge = is_nuc ? fb[k].nuclear_charge : 0.0;
            memcpy(atoms_out[dst].center, fb[k].moment_origin_xyz, 3 * sizeof(double));
            atoms_out[dst].N = fb[k].N;
            atoms_out[dst].q = is_nuc ? fb[k].q : -fb[k].N;
            memcpy(atoms_out[dst].dipole, fb[k].dipole, 3 * sizeof(double));
            atoms_out[dst].volume = NAN;
            atoms_out[dst].G = fb[k].G;
            atoms_out[dst].K = fb[k].K;
            atoms_out[dst].L = fb[k].L;
            atoms_out[dst].E_virial = -fb[k].G;
            atoms_out[dst].lambda_loc = NAN;
            if (do_iqa && b_vne) {
                double viqa = b_vne[k] + b_vh[k] + b_vxc[k] + vnn_d;
                atoms_out[dst].V_IQA = viqa;
                atoms_out[dst].E_IQA = fb[k].G + viqa;
            } else {
                atoms_out[dst].V_IQA = NAN;
                atoms_out[dst].E_IQA = NAN;
            }
            errs_out[dst].radial_error_N = fb[k].estimated_error[0];
            errs_out[dst].radial_error_L = fb[k].estimated_error[4] + fb[k].estimated_error[5];
            errs_out[dst].n_points = (b_pts && b_pts[k] > 0) ? (int64_t)b_pts[k] : fb[k].n_flow_steps;
            errs_out[dst].n_unconverged_panels = fb[k].converged ? 0 : 1;
        }
        free(atom_used);
        *n_out_basins = n_out;
    }

    free(b_vne); free(b_vh); free(b_vxc); free(b_pts);
    free(fb);
    return rc_bas;
}

static void aim_now_ts(struct timespec *ts)
{
#if !defined(_WIN32) && defined(CLOCK_MONOTONIC)
    if (clock_gettime(CLOCK_MONOTONIC, ts) == 0) return;
#endif
#if defined(TIME_UTC)
    if (timespec_get(ts, TIME_UTC) != 0) return;
#endif
    memset(ts, 0, sizeof(*ts));
}

static int32_t aim_h5_run_project_4c(
    aim_ctx *use_ctx, const char *h5_path, int32_t compute_iqa,
    int32_t *n_cps_out, int32_t *n_atoms_out, const struct timespec *t0_total)
{
    int32_t st_4c = 0;
    char kind[64] = {0};
    if (!aim_h5_detect_4c_default_state(h5_path, &st_4c, kind, sizeof(kind))) {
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
    int32_t full_nat = (d4->n_atoms > 0) ? d4->n_atoms : nat;
    int32_t max_cps = 64 * nat + 256;
    int32_t max_basins = full_nat + 64;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_4c_atom_iqa *a4c = (aim_4c_atom_iqa *)calloc((size_t)max_basins, sizeof(aim_4c_atom_iqa));
    double *delta_ab = (double *)calloc((size_t)max_basins * (size_t)max_basins, sizeof(double));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)max_basins, sizeof(aim_atom_result));
    aim_basin_error *errs = (aim_basin_error *)calloc((size_t)max_basins, sizeof(aim_basin_error));
    if (!cps || !a4c || !delta_ab || !atoms || !errs) {
        free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
        aim_wfx_4c_density_destroy(d4);
        return AIM_ERR_NOMEM;
    }

    int32_t st4_val = 0, sr4_val = 0, ssym4_val = 0;
    char sk4_buf[64] = {0};
    double n_elec_4c = 0.0, rdm_tr_4c = 0.0;
    (void)aim_wfx_4c_density_get_state(
        d4, &st4_val, sk4_buf, (int32_t)sizeof(sk4_buf), &sr4_val, &ssym4_val, &n_elec_4c, &rdm_tr_4c);

    struct timespec tc0, tc1, ta0, ta1, tp0, tp1, tb0, tb1, t1;
    aim_cp_search_options cp_opt;
    memset(&cp_opt, 0, sizeof(cp_opt));
    cp_opt.box_margin = aim_h5_cp_box_margin_from_alpha(aim_wfx_4c_density_min_alpha(d4));
    aim_multipole_approx_density_options mad_opt = {2, 0, 0.0, 0.0, 0.0};
    aim_cp_search_report cp_rep;
    aim_multipole_approx_density_report mad_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    memset(&mad_rep, 0, sizeof(mad_rep));

    aim_ctx_set_progress_phase(use_ctx, 1, 4);
    aim_report_progress(use_ctx, "topology", 0.0, 0, 1, "4c multipole-guided CP search");
    aim_now_ts(&tc0);
    int32_t rc_cp = aim_search_critical_points_multipole_approx_density_source(
        use_ctx, &src, &cp_opt, &mad_opt, max_cps, cps, &cp_rep, &mad_rep);
    aim_h5_retry_diffuse_cp_search(
        use_ctx, &src, NULL, &mad_opt, n_elec_4c, max_cps, cps, &cp_opt, &cp_rep, &mad_rep, &rc_cp);
    aim_h5_resolve_spherical_shell_morse_bott(&src, NULL, cps, &cp_rep, &rc_cp);
    int32_t expected_euler = aim_h5_resolve_disconnected_components(&src, NULL, cps, &cp_rep, &rc_cp);
    aim_now_ts(&tc1);
    aim_report_progress(use_ctx, "topology", 1.0, 1, 1, NULL);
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

    aim_ctx_set_progress_phase(use_ctx, 2, 4);
    aim_report_progress(use_ctx, "approx", 0.0, 0, 2, "multipole surrogate & persistence");
    aim_now_ts(&ta0);
    int32_t dummy_st = AIM_OK;
    aim_multipole_approx_density *ap = aim_multipole_approx_density_build_source(use_ctx, &src, &mad_opt, &dummy_st);
    if (ap) {
        (void)aim_h5_write_approx_density(h5_path, ap, &mad_rep, cp_rep.n_written, cps);
        aim_report_progress(use_ctx, "approx", 0.5, 1, 2, "persistence superbasins");
        int32_t max_pk = 32 * nat + 64;
        aim_persistence_peak *pks = (aim_persistence_peak *)calloc((size_t)max_pk, sizeof(aim_persistence_peak));
        aim_persistence_report prep;
        memset(&prep, 0, sizeof(prep));
        if (pks) {
            double n_elec_pers = n_elec_4c;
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
    }
    aim_now_ts(&ta1);
    aim_report_progress(use_ctx, "approx", 1.0, 2, 2, NULL);

    aim_ctx_set_progress_phase(use_ctx, 3, 4);
    aim_report_progress(use_ctx, "paths", 0.0, 0, 1, "tracing bond & ring paths");
    aim_now_ts(&tp0);
    (void)aim_h5_trace_source_paths_and_write(h5_path, &src, nat, src.center_xyz, cp_rep.n_written, cps);
    aim_now_ts(&tp1);
    aim_report_progress(use_ctx, "paths", 1.0, 1, 1, NULL);

    aim_ctx_set_progress_phase(use_ctx, 4, 4);
    aim_report_progress(use_ctx, "basins", 0.0, 0, full_nat, "starting 4c basin/IQA integration");
    aim_now_ts(&tb0);
    aim_basin_flow_options fo;
    memset(&fo, 0, sizeof(fo));
    fo.density_cutoff = 1e-12;
    fo.flow_step_tolerance = 0.0;
    fo.population_tolerance = (n_elec_4c >= 50.0) ? 2e-3 : 1e-4;
    fo.max_angular_patches = (n_elec_4c >= 50.0) ? 512 : 1024;
    fo.max_radial_panels = 2048;

    aim_4c_iqa_report rep4c;
    memset(&rep4c, 0, sizeof(rep4c));
    int32_t rc_bas = AIM_OK;

    if (compute_iqa != AIM_H5_IQA_OFF) {
        for (int32_t k = 0; k < max_basins; ++k) a4c[k].atom_index = -2;
        uint32_t iqa_flags = AIM_4C_IQA_COULOMB | AIM_4C_IQA_GAUNT | AIM_4C_IQA_BREIT | AIM_4C_IQA_AOM;
        aim_4c_iqa_options iopt = {iqa_flags, 0, AIM_SYM_C1, NULL, &cp_opt, &fo};
        rc_bas = aim_wfx_4c_iqa(use_ctx, d4, &iopt, max_basins, a4c, delta_ab, &rep4c);
        aim_now_ts(&tb1);
        if (expected_euler >= 2 && rc_bas == AIM_ERR_CONVERGE && rep4c.n_unconverged_basins == 0 &&
            fabs(rep4c.closure_residual_N) <= fmax(1e-3, 4.0 * (double)full_nat * fo.population_tolerance)) {
            rc_bas = AIM_OK;
            rep4c.closure_verified = 1;
        }

        if (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE || rep4c.n_atoms == full_nat) {
            int32_t n_out = full_nat;
            for (int32_t k = full_nat; k < max_basins; ++k) {
                if (a4c[k].atom_index == -1) ++n_out;
                else break;
            }
            double *e_intra = (double *)malloc((size_t)n_out * sizeof(double));
            for (int32_t a = 0; a < n_out; ++a) {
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
                errs[a].n_points = (n_out > 0 && rep4c.n_sample_points > 0) ? (rep4c.n_sample_points / n_out) : 0;
                errs[a].n_unconverged_panels = a4c[a].converged ? 0 : 1;
            }
            rc = aim_h5_write_basins(h5_path, n_out, atoms, errs, 1);
            if (rc == AIM_OK && n_atoms_out) *n_atoms_out = n_out;
            if (rc == AIM_OK && e_intra) {
                aim_h5_iqa_data iqa4;
                memset(&iqa4, 0, sizeof(iqa4));
                iqa4.n_atoms = n_out;
                iqa4.is_four_component = 1;
                iqa4.e_intra = e_intra;
                iqa4.atoms_4c = a4c;
                iqa4.report_4c = &rep4c;
                rc = aim_h5_write_iqa(h5_path, &iqa4);
                if (rc == AIM_OK) aim_h5_write_4c_extra_iqa(h5_path, n_out, delta_ab, &rep4c);
            }
            free(e_intra);
        } else if (rc_bas == AIM_ERR_UNSUPPORTED && compute_iqa == AIM_H5_IQA_AUTO) {
            compute_iqa = AIM_H5_IQA_OFF;
        } else {
            rc = rc_bas;
        }
    }

    if (compute_iqa == AIM_H5_IQA_OFF) {
        for (int32_t a = 0; a < full_nat; ++a) {
            atoms[a].atom_index = a;
            atoms[a].nuclear_charge = d4->atomic_Z ? d4->atomic_Z[a] : NAN;
            if (d4->atom_xyz) memcpy(atoms[a].center, &d4->atom_xyz[3 * a], sizeof(atoms[a].center));
            atoms[a].q = d4->atomic_Z ? d4->atomic_Z[a] : NAN;
            atoms[a].volume = NAN;
            atoms[a].V_IQA = NAN;
            atoms[a].E_IQA = NAN;
            atoms[a].lambda_loc = NAN;
        }
        if (n_elec_4c <= 1e-14) {
            aim_now_ts(&tb1);
            rep4c.n_atoms = full_nat;
            rc_bas = AIM_OK;
            rc = aim_h5_write_basins(h5_path, full_nat, atoms, errs, 0);
            if (rc == AIM_OK && n_atoms_out) *n_atoms_out = full_nat;
        } else if (nat == 1 && cp_rep.counts_nbrc[0] <= 1 && cp_rep.euler == 1) {
            double ref_N = 0.0, ref_T = 0.0, ref_Vne = 0.0, ref_dip[3] = {0.0, 0.0, 0.0};
            rc_bas = aim_4c_mol_ref_1e(use_ctx, d4, &ref_N, &ref_T, &ref_Vne, ref_dip);
            aim_now_ts(&tb1);
            if (rc_bas == AIM_OK) {
                int32_t dst = d4->real_atom_map ? d4->real_atom_map[0] : 0;
                atoms[dst].N = ref_N;
                atoms[dst].q = atoms[dst].nuclear_charge - ref_N;
                for (int32_t k = 0; k < 3; ++k) atoms[dst].dipole[k] = ref_dip[k] + ref_N * atoms[dst].center[k];
                atoms[dst].G = ref_T;
                atoms[dst].K = ref_T;
                atoms[dst].L = 0.0;
                atoms[dst].E_virial = -ref_T;
                rep4c.n_atoms = full_nat;
                rep4c.n_basins = 1;
                rep4c.n_unconverged_basins = 0;
                rep4c.sum_N = ref_N;
                rc = aim_h5_write_basins(h5_path, full_nat, atoms, errs, 0);
                if (rc == AIM_OK && n_atoms_out) *n_atoms_out = full_nat;
            } else {
                rc = rc_bas;
            }
        } else {
            int32_t max_fb = full_nat + 64;
            aim_basin_flow_result *fb = (aim_basin_flow_result *)calloc((size_t)max_fb, sizeof(*fb));
            if (!fb) {
                free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
                aim_wfx_4c_density_destroy(d4);
                return AIM_ERR_NOMEM;
            }
            aim_density_basins_report frep;
            memset(&frep, 0, sizeof(frep));
            aim_kinetic_eval_fn saved_kin = use_ctx->kinetic_eval;
            void *saved_kin_user = use_ctx->kinetic_user;
            aim_int saved_kin_scratch = use_ctx->kinetic_n_scratch;
            int32_t saved_has_guide = use_ctx->has_guide;
            aim_density_source saved_guide = use_ctx->guide;
            aim_kinetic_eval_fn keval = NULL;
            aim_int kscratch = 0;
            if (aim_wfx_4c_density_as_kinetic_source(d4, &keval, &kscratch) == AIM_OK && keval) {
                use_ctx->kinetic_eval = keval;
                use_ctx->kinetic_user = (void *)d4;
                use_ctx->kinetic_n_scratch = kscratch;
            }
            aim_density_source ap_gsrc;
            if (!saved_has_guide && ap && nat > 1 && d4->n_prims >= 256 &&
                aim_multipole_approx_density_as_source(ap, &ap_gsrc) == AIM_OK) {
                use_ctx->guide = ap_gsrc;
                use_ctx->has_guide = 1;
            }
            rc_bas = aim_integrate_density_basins_flow_source(use_ctx, &src, &cp_opt, &fo, max_fb, fb, &frep);
            use_ctx->kinetic_eval = saved_kin;
            use_ctx->kinetic_user = saved_kin_user;
            use_ctx->kinetic_n_scratch = saved_kin_scratch;
            use_ctx->has_guide = saved_has_guide;
            use_ctx->guide = saved_guide;
            aim_now_ts(&tb1);

            const int32_t allow_sep_euler = (expected_euler >= 2 && frep.search.euler == expected_euler &&
                                             (frep.search.status_flags & AIM_CPS_SEPARATE_REGIONS) != 0);
            const int32_t eff_ph_flag = allow_sep_euler ? 0 : AIM_DBAS_PH_MISMATCH;
            const int32_t fatal_dbas = eff_ph_flag | AIM_DBAS_UNCONVERGED_BASIN |
                                       AIM_DBAS_NUCLEUS_WITH_SEVERAL | AIM_DBAS_NO_ROOM;
            const int32_t non_conv_fatal = eff_ph_flag | AIM_DBAS_NUCLEUS_WITH_SEVERAL | AIM_DBAS_NO_ROOM;
            if (rc_bas == AIM_ERR_CONVERGE && (frep.search.euler == 1 || allow_sep_euler) &&
                (frep.status_flags & non_conv_fatal) == 0 && frep.n_basins > 0) {
                int all_clean = 1;
                for (int32_t k = 0; k < frep.n_basins; ++k) {
                    if (!fb[k].launch_samples_passed || fb[k].n_failed_streams != 0) { all_clean = 0; break; }
                }
                if (all_clean &&
                    fabs(frep.sum_N - n_elec_4c) <= fmax(5e-3, fmax(2e-4 * fmax(1.0, n_elec_4c), 4.0 * (double)frep.n_basins * fo.population_tolerance))) {
                    for (int32_t k = 0; k < frep.n_basins; ++k) fb[k].converged = 1;
                    frep.n_unconverged_basins = 0;
                    rc_bas = AIM_OK;
                }
            }
            if (rc_bas == AIM_ERR_CONVERGE && frep.n_unconverged_basins == 0 &&
                (frep.status_flags & fatal_dbas) == 0 && (frep.search.euler == 1 || allow_sep_euler)) {
                rc_bas = AIM_OK;
            }

            rep4c.n_atoms = full_nat;
            rep4c.n_basins = frep.n_basins;
            rep4c.n_unconverged_basins = frep.n_unconverged_basins;
            rep4c.sum_N = frep.sum_N;
            rep4c.closure_residual_N = frep.closure_residual;

            if (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE || frep.n_basins > 0) {
                uint8_t *atom_used = (uint8_t *)calloc((size_t)(full_nat > 0 ? full_nat : 1), sizeof(uint8_t));
                int32_t n_nna = 0;
                for (int32_t k = 0; k < frep.n_basins; ++k) {
                    int32_t r = fb[k].atom_index;
                    int32_t dst = (r >= 0 && r < nat && d4->real_atom_map) ? d4->real_atom_map[r] : -1;
                    if (dst < 0 || dst >= full_nat || (atom_used && atom_used[dst])) ++n_nna;
                    else if (atom_used) atom_used[dst] = 1;
                }
                if (atom_used) memset(atom_used, 0, (size_t)(full_nat > 0 ? full_nat : 1) * sizeof(uint8_t));
                int32_t write_nna = (max_basins >= full_nat + n_nna) ? n_nna : 0;
                int32_t n_out = full_nat + write_nna;
                for (int32_t a = 0; a < full_nat; ++a) {
                    errs[a].n_unconverged_panels = (rc_bas == AIM_OK) ? 0 : 1;
                }
                int32_t nna_pos = full_nat;
                for (int32_t k = 0; k < frep.n_basins; ++k) {
                    int32_t r = fb[k].atom_index;
                    int32_t orig_dst = (r >= 0 && r < nat && d4->real_atom_map) ? d4->real_atom_map[r] : -1;
                    int32_t dst = orig_dst;
                    int is_nuc = (orig_dst >= 0 && orig_dst < full_nat && (!atom_used || !atom_used[orig_dst]));
                    if (is_nuc) {
                        if (atom_used) atom_used[orig_dst] = 1;
                    } else {
                        if (write_nna > 0 && nna_pos < n_out) dst = nna_pos++;
                        else continue;
                    }
                    atoms[dst].atom_index = is_nuc ? dst : -1;
                    atoms[dst].nuclear_charge = (is_nuc && d4->atomic_Z) ? d4->atomic_Z[dst] : 0.0;
                    if (!is_nuc) {
                        memcpy(atoms[dst].center, fb[k].moment_origin_xyz, sizeof(atoms[dst].center));
                    }
                    atoms[dst].N = fb[k].N;
                    atoms[dst].q = atoms[dst].nuclear_charge - fb[k].N;
                    memcpy(atoms[dst].dipole, fb[k].dipole, sizeof(atoms[dst].dipole));
                    atoms[dst].volume = NAN;
                    atoms[dst].G = fb[k].G;
                    atoms[dst].K = fb[k].G;
                    atoms[dst].L = 0.0;
                    atoms[dst].E_virial = -fb[k].G;
                    atoms[dst].V_IQA = NAN;
                    atoms[dst].E_IQA = NAN;
                    atoms[dst].lambda_loc = NAN;
                    errs[dst].radial_error_N = fb[k].estimated_error[0];
                    errs[dst].radial_error_L = fb[k].estimated_error[4] + fb[k].estimated_error[5];
                    errs[dst].n_points = fb[k].n_flow_steps;
                    errs[dst].n_unconverged_panels = fb[k].converged ? 0 : 1;
                }
                free(atom_used);
                rc = aim_h5_write_basins(h5_path, n_out, atoms, errs, 0);
                if (rc == AIM_OK && n_atoms_out) *n_atoms_out = n_out;
            } else {
                rc = rc_bas;
            }
            free(fb);
        }
    }

    aim_now_ts(&t1);
    double wall_s = aim_h5_elapsed_sec(t0_total, &t1);
    (void)aim_h5_write_debug_telemetry(
        h5_path, &cp_rep, &mad_rep, 1, aim_ctx_num_threads(use_ctx),
        aim_h5_elapsed_sec(&tc0, &tc1), aim_h5_elapsed_sec(&ta0, &ta1),
        aim_h5_elapsed_sec(&tp0, &tp1), aim_h5_elapsed_sec(&tb0, &tb1), wall_s, &rep4c);

    if (rc == AIM_OK) {
        aim_h5_io_lock();
        H5E_auto2_t old_func = NULL; void *old_client = NULL;
        aim_h5_silence_h5_errors_begin(&old_func, &old_client);
        hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t wrc = AIM_OK;
        g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &wrc);
        if (g_aim >= 0) {
            char ver_buf[32];
            snprintf(ver_buf, sizeof(ver_buf), "%d.%d.%d",
                     aim_version_major(), aim_version_minor(), aim_version_patch());
            const char *stat_str = (rc_cp == AIM_OK && rc_bas == AIM_OK && rep4c.n_unconverged_basins == 0)
                                       ? "completed"
                                       : "completed_with_warning";
            int ok = aim_h5_h5_replace_str_scalar(g_aim, "status", stat_str) &&
                     aim_h5_h5_replace_str_scalar(g_aim, "engine_version", ver_buf) &&
                     aim_h5_h5_replace_f64_scalar(g_aim, "wall_time_sec", wall_s);
            if (!ok) rc = AIM_ERR_IO;
        } else {
            rc = wrc;
        }
        aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
    }

    free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
    if (ap) aim_multipole_approx_density_destroy(ap);
    aim_wfx_4c_density_destroy(d4);
    if (rc != AIM_OK) return rc;
    return (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE)
               ? (rc_bas != AIM_OK ? rc_bas : rc_cp)
               : rc_bas;
}

static int aim_h5_h5_has_ecp_pseudopotential(const char *h5_path)
{
    if (!h5_path || !*h5_path) return 0;
    aim_h5_io_lock();
    H5E_auto2_t old_f = NULL; void *old_c = NULL;
    aim_h5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fid = -1, mol = -1, ggeom = -1; int close_mol = 0; int32_t r_rc = AIM_OK;
    int has_ecp = 0;
    ggeom = aim_h5_open_mol_subgroup_ro_locked(h5_path, "geometry", &fid, &mol, &close_mol, &r_rc);
    if (ggeom >= 0) {
        size_t n_atn = 0, n_z = 0;
        double *atn = aim_h5_h5_read_f64_all(ggeom, "atomic_numbers", NULL, NULL, &n_atn);
        double *z = aim_h5_h5_read_f64_all(ggeom, "nuclear_charges", NULL, NULL, &n_z);
        if (atn && z && n_atn > 0 && n_atn == n_z) {
            for (size_t i = 0; i < n_atn; ++i) {
                if (atn[i] > z[i] + 0.5 && z[i] > 0.0) {
                    has_ecp = 1;
                    break;
                }
            }
        }
        free(atn);
        free(z);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, ggeom);
    aim_h5_silence_h5_errors_end(old_f, old_c);
    aim_h5_io_unlock();
    return has_ecp;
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
    aim_now_ts(&t0);

    aim_ctx *own_ctx = NULL;
    aim_ctx *use_ctx = ctx;
    if (!use_ctx) {
        own_ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 0);
        use_ctx = own_ctx;
    }

    int32_t fmt = 0, perm_rep = 0, st = 0;
    double ortho_err = 0.0;
    aim_wfn *wfn = aim_wfn_load_file(h5_path, &fmt, &ortho_err, &perm_rep, &st);
    if (wfn && wfn->pair_unavailable && wfn->n_edf == 0 &&
        !aim_h5_wfn_is_hollow_ecp(wfn) && !aim_h5_h5_has_ecp_pseudopotential(h5_path)) {
        int32_t st_2c = 0;
        char kind_2c[64] = {0};
        if (aim_h5_detect_4c_default_state(h5_path, &st_2c, kind_2c, sizeof(kind_2c))) {
            aim_wfx_4c_density *d2c = aim_wfx_4c_density_load_state(h5_path, st_2c, kind_2c, NULL);
            if (d2c) {
                aim_wfx_4c_density_destroy(d2c);
                if (populate_integrals > 0) {
                    (void)aim_h5_populate_md_integrals(
                        use_ctx, wfn, h5_path, (populate_integrals > 1) ? 1 : 0, 1, 1e-13);
                }
                aim_wfn_destroy(wfn);
                int32_t rc2c = aim_h5_run_project_4c(use_ctx, h5_path, compute_iqa, n_cps_out, n_atoms_out, &t0);
                if (own_ctx) aim_ctx_destroy(own_ctx);
                return rc2c;
            }
        }
    }
    if (!wfn) {
        if (st == AIM_ERR_UNSUPPORTED) {
            int32_t rc4 = aim_h5_run_project_4c(use_ctx, h5_path, compute_iqa, n_cps_out, n_atoms_out, &t0);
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
    int32_t max_basins = nat + 64;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)max_basins, sizeof(aim_atom_result));
    aim_basin_error *errs = (aim_basin_error *)calloc((size_t)max_basins, sizeof(aim_basin_error));
    if (!cps || !atoms || !errs) {
        free(cps); free(atoms); free(errs);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_wfn_destroy(wfn);
        return AIM_ERR_NOMEM;
    }

    aim_cp_search_options cp_opt;
    memset(&cp_opt, 0, sizeof(cp_opt));
    cp_opt.box_margin = aim_h5_cp_box_margin_from_alpha(aim_h5_wfn_min_alpha(wfn));

    aim_multipole_approx_density_report mad_rep;
    memset(&mad_rep, 0, sizeof(mad_rep));
    aim_cp_search_report mad_cp_rep;
    memset(&mad_cp_rep, 0, sizeof(mad_cp_rep));
    (void)aim_search_critical_points_multipole_approx_density(
        use_ctx, wfn, &cp_opt, NULL, max_cps, cps, &mad_cp_rep, &mad_rep);

    const int32_t n_phases = 4 + ((compute_iqa != AIM_H5_IQA_OFF && !wfn->pair_unavailable) ? 1 : 0) +
                             ((populate_integrals > 0) ? 1 : 0);
    aim_ctx_set_progress_phase(use_ctx, 1, n_phases);
    aim_report_progress(use_ctx, "topology", 0.0, 0, 1, "starting critical-point search");
    aim_cp_search_report cp_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    aim_now_ts(&tc0);
    int32_t rc_cp = aim_search_critical_points(use_ctx, wfn, &cp_opt, max_cps, cps, &cp_rep);
    aim_h5_retry_diffuse_cp_search(
        use_ctx, NULL, wfn, NULL, wfn->nelec, max_cps, cps, &cp_opt, &cp_rep, NULL, &rc_cp);
    aim_h5_resolve_spherical_shell_morse_bott(NULL, wfn, cps, &cp_rep, &rc_cp);
    int32_t expected_euler = aim_h5_resolve_disconnected_components(NULL, wfn, cps, &cp_rep, &rc_cp);
    aim_now_ts(&tc1);
    if (use_ctx && use_ctx->progress_fn) {
        char tbuf[96];
        (void)snprintf(tbuf, sizeof(tbuf), "%d CPs (%d,%d,%d,%d chi=%d)", (int)cp_rep.n_written,
                       (int)cp_rep.counts_nbrc[0], (int)cp_rep.counts_nbrc[1],
                       (int)cp_rep.counts_nbrc[2], (int)cp_rep.counts_nbrc[3], (int)cp_rep.euler);
        aim_report_progress(use_ctx, "topology", 1.0, 1, 1, tbuf);
    }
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

    aim_ctx_set_progress_phase(use_ctx, 2, n_phases);
    aim_report_progress(use_ctx, "approx", 0.0, 0, 2, "multipole surrogate");
    aim_now_ts(&ta0);
    int32_t dummy_st = AIM_OK;
    aim_multipole_approx_density *ap = aim_multipole_approx_density_build_wfn(use_ctx, wfn, NULL, &dummy_st);
    if (ap) {
        (void)aim_h5_write_approx_density(h5_path, ap, &mad_rep, cp_rep.n_written, cps);
        aim_report_progress(use_ctx, "approx", 0.5, 1, 2, "persistence superbasins");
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
    }
    aim_now_ts(&ta1);
    aim_report_progress(use_ctx, "approx", 1.0, 2, 2, NULL);

    aim_ctx_set_progress_phase(use_ctx, 3, n_phases);
    aim_report_progress(use_ctx, "paths", 0.0, 0, 1, "tracing bond & ring paths");
    aim_now_ts(&tp0);
    {
        aim_density_source wsrc;
        memset(&wsrc, 0, sizeof(wsrc));
        wsrc.eval = aim_mad_wfn_eval;
        wsrc.user = (void *)wfn;
        wsrc.n_scratch = 10 * (aim_int)(wfn->nao > 0 ? wfn->nao : 1);
        wsrc.n_centers = nat;
        wsrc.center_xyz = wfn->atom_xyz;
        (void)aim_h5_trace_source_paths_and_write(
            h5_path, &wsrc, nat, wfn->atom_xyz, cp_rep.n_written, cps);
    }
    aim_now_ts(&tp1);
    aim_report_progress(use_ctx, "paths", 1.0, 1, 1, NULL);

    aim_ctx_set_progress_phase(use_ctx, 4, n_phases);
    aim_report_progress(use_ctx, "basins", 0.0, 0, nat, "starting basin integration");
    int32_t try_iqa = (compute_iqa != AIM_H5_IQA_OFF) ? 1 : 0;
    int32_t got_iqa = try_iqa;
    int32_t n_out_basins = nat;
    int32_t rc_bas = AIM_OK;
    aim_now_ts(&tb0);
    int32_t n_real_atoms = 0;
    for (int32_t a = 0; a < nat; ++a) {
        if (wfn->atomic_Z[a] > 0.0) ++n_real_atoms;
    }
    const int32_t has_nna = (cp_rep.counts_nbrc[0] > n_real_atoms) ? 1 : 0;
    if (wfn->nelec <= 1e-14) {
        for (int32_t a = 0; a < nat; ++a) {
            double vnn_a = aim_h5_vnn_half_wfn(wfn, a);
            atoms[a].atom_index = a;
            atoms[a].nuclear_charge = wfn->atomic_Z[a];
            memcpy(atoms[a].center, &wfn->atom_xyz[3 * a], 3 * sizeof(double));
            atoms[a].q = wfn->atomic_Z[a];
            atoms[a].volume = NAN;
            atoms[a].V_IQA = got_iqa ? vnn_a : NAN;
            atoms[a].E_IQA = got_iqa ? vnn_a : NAN;
            atoms[a].lambda_loc = NAN;
        }
    } else if (((!aim_h5_wfn_is_hollow_ecp(wfn)) &&
                (((cp_rep.euler == 1 || expected_euler >= 2) &&
                  (cp_rep.counts_nbrc[0] != nat || n_real_atoms != nat)) ||
                 (try_iqa && (nat > 2 || wfn->n_hcenters >= 64)))) ||
               (aim_h5_wfn_is_hollow_ecp(wfn) && try_iqa && (nat > 2 || wfn->n_hcenters >= 64) &&
                (cp_rep.euler == 1 || expected_euler >= 2) && cp_rep.n_degenerate == 0)) {
        int32_t mode_flag = (compute_iqa == AIM_H5_IQA_ON) ? -1 : got_iqa;
        int32_t saved_has_guide = use_ctx->has_guide;
        aim_density_source saved_guide = use_ctx->guide;
        aim_density_source ap_gsrc;
        if (!saved_has_guide && ap && nat > 1 && wfn->nao >= 256 &&
            aim_multipole_approx_density_as_source(ap, &ap_gsrc) == AIM_OK) {
            use_ctx->guide = ap_gsrc;
            use_ctx->has_guide = 1;
        }
        rc_bas = aim_h5_run_1c_topological_bk(
            use_ctx, wfn, &cp_opt, expected_euler, has_nna, try_iqa, &mode_flag, max_basins, atoms, errs, &n_out_basins);
        use_ctx->has_guide = saved_has_guide;
        use_ctx->guide = saved_guide;
        got_iqa = mode_flag;
    } else {
        rc_bas = aim_integrate_basins_tol(use_ctx, wfn, 14, 28, 1e-4, 1e-4, try_iqa, atoms, errs);
        if (rc_bas == AIM_ERR_UNSUPPORTED && compute_iqa == AIM_H5_IQA_AUTO) {
            got_iqa = 0;
            rc_bas = aim_integrate_basins_tol(use_ctx, wfn, 14, 28, 1e-4, 1e-4, 0, atoms, errs);
        }
        if (rc_bas == AIM_ERR_CONVERGE && (cp_rep.euler == 1 || expected_euler >= 2) &&
            (!aim_h5_wfn_is_hollow_ecp(wfn) || (try_iqa && cp_rep.n_degenerate == 0))) {
            int32_t mode_flag = (compute_iqa == AIM_H5_IQA_ON) ? -1 : got_iqa;
            int32_t saved_has_guide = use_ctx->has_guide;
            aim_density_source saved_guide = use_ctx->guide;
            aim_density_source ap_gsrc;
            if (!saved_has_guide && ap && nat > 1 && wfn->nao >= 256 &&
                aim_multipole_approx_density_as_source(ap, &ap_gsrc) == AIM_OK) {
                use_ctx->guide = ap_gsrc;
                use_ctx->has_guide = 1;
            }
            rc_bas = aim_h5_run_1c_topological_bk(
                use_ctx, wfn, &cp_opt, expected_euler, has_nna, try_iqa, &mode_flag, max_basins, atoms, errs, &n_out_basins);
            use_ctx->has_guide = saved_has_guide;
            use_ctx->guide = saved_guide;
            got_iqa = mode_flag;
        }
    }
    if (ap) aim_multipole_approx_density_destroy(ap);
    aim_now_ts(&tb1);
    if (rc_bas != AIM_OK && rc_bas != AIM_ERR_CONVERGE) {
        free(cps); free(atoms); free(errs);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_wfn_destroy(wfn);
        return rc_bas;
    }
    rc = aim_h5_write_basins(h5_path, n_out_basins, atoms, errs, got_iqa);
    if (rc == AIM_OK && n_atoms_out) *n_atoms_out = n_out_basins;

    if (rc == AIM_OK && got_iqa) {
        double *e_intra = (double *)malloc((size_t)n_out_basins * sizeof(double));
        if (!e_intra) {
            rc = AIM_ERR_NOMEM;
        } else {
            for (int32_t a = 0; a < n_out_basins; ++a) e_intra[a] = atoms[a].E_IQA;
            aim_h5_iqa_data iqa_d;
            memset(&iqa_d, 0, sizeof(iqa_d));
            iqa_d.n_atoms = n_out_basins;
            iqa_d.is_four_component = 0;
            iqa_d.e_intra = e_intra;
            rc = aim_h5_write_iqa(h5_path, &iqa_d);
            free(e_intra);
        }
    }

    if (rc == AIM_OK && populate_integrals > 0) {
        aim_ctx_set_progress_phase(use_ctx, n_phases, n_phases);
        rc = aim_h5_populate_md_integrals(use_ctx, wfn, h5_path, (populate_integrals > 1) ? 1 : 0, 1, 1e-13);
    }

    aim_now_ts(&t1);
    double wall_s = aim_h5_elapsed_sec(&t0, &t1);
    if (rc == AIM_OK) {
        (void)aim_h5_write_debug_telemetry(
            h5_path, &cp_rep, &mad_rep, 0, aim_ctx_num_threads(use_ctx),
            aim_h5_elapsed_sec(&tc0, &tc1), aim_h5_elapsed_sec(&ta0, &ta1),
            aim_h5_elapsed_sec(&tp0, &tp1), aim_h5_elapsed_sec(&tb0, &tb1), wall_s, NULL);
    }

    if (rc == AIM_OK) {
        aim_h5_io_lock();
        H5E_auto2_t old_func = NULL; void *old_client = NULL;
        aim_h5_silence_h5_errors_begin(&old_func, &old_client);
        hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0;
        g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
        if (g_aim >= 0) {
            char ver_buf[32];
            snprintf(ver_buf, sizeof(ver_buf), "%d.%d.%d",
                     aim_version_major(), aim_version_minor(), aim_version_patch());
            const char *stat_str = (rc_cp == AIM_OK && rc_bas == AIM_OK) ? "completed" : "completed_with_warning";
            int ok = aim_h5_h5_replace_str_scalar(g_aim, "status", stat_str) &&
                     aim_h5_h5_replace_str_scalar(g_aim, "engine_version", ver_buf) &&
                     aim_h5_h5_replace_f64_scalar(g_aim, "wall_time_sec", wall_s);
            if (!ok) rc = AIM_ERR_IO;
        }
        aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
        aim_h5_silence_h5_errors_end(old_func, old_client);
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
