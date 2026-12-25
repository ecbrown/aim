/*
 * aim_h5_io.c — aim_h5 v1.0 HDF5 Locking, libver Bounds, Project Containers & Helpers
 *
 * Implements:
 *   - Process-wide recursive mutex serializing all libhdf5 calls ("one thread access at a time");
 *   - Explicit HDF5 libver bounds via H5Pset_libver_bounds (default V110..V110);
 *   - Multi-molecule project containers (/project + /molecules/<mol_id>/...) & "#mol_id" addressing;
 *   - Clean AIM_ERR_UNSUPPORTED stubs when built without libhdf5.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

/* -------------------------------------------------------------------------
 * Process-Wide Recursive HDF5 I/O Mutex & Path#MolId Resolver
 * ------------------------------------------------------------------------- */

#if defined(_WIN32)
static INIT_ONCE g_aim_h5_mu_once = INIT_ONCE_STATIC_INIT;
static CRITICAL_SECTION g_aim_h5_io_cs;
static BOOL CALLBACK aim_h5_init_mu_win(PINIT_ONCE once, PVOID param, PVOID *ctx)
{
    (void)once; (void)param; (void)ctx;
    InitializeCriticalSection(&g_aim_h5_io_cs);
    return TRUE;
}
void aim_h5_io_lock(void)
{
    InitOnceExecuteOnce(&g_aim_h5_mu_once, aim_h5_init_mu_win, NULL, NULL);
    EnterCriticalSection(&g_aim_h5_io_cs);
}
void aim_h5_io_unlock(void)
{
    InitOnceExecuteOnce(&g_aim_h5_mu_once, aim_h5_init_mu_win, NULL, NULL);
    LeaveCriticalSection(&g_aim_h5_io_cs);
}
#elif defined(__wasm__) || defined(AIM_DISABLE_PTHREADS)
void aim_h5_io_lock(void) {}
void aim_h5_io_unlock(void) {}
#else
static pthread_once_t g_aim_h5_mu_once = PTHREAD_ONCE_INIT;
static pthread_mutex_t g_aim_h5_io_mu;
static void aim_h5_init_mu_posix(void)
{
    pthread_mutexattr_t attr;
    pthread_mutexattr_init(&attr);
    pthread_mutexattr_settype(&attr, PTHREAD_MUTEX_RECURSIVE);
    pthread_mutex_init(&g_aim_h5_io_mu, &attr);
    pthread_mutexattr_destroy(&attr);
}
void aim_h5_io_lock(void)
{
    (void)pthread_once(&g_aim_h5_mu_once, aim_h5_init_mu_posix);
    (void)pthread_mutex_lock(&g_aim_h5_io_mu);
}
void aim_h5_io_unlock(void)
{
    (void)pthread_once(&g_aim_h5_mu_once, aim_h5_init_mu_posix);
    (void)pthread_mutex_unlock(&g_aim_h5_io_mu);
}
#endif

/* Reserve a unique sibling for an atomic rename on the destination filesystem. */
AIM_INTERNAL int32_t aim_h5_reserve_sibling(const char *dst, const char *suffix, char **path)
{
    /* An exclusive open determines ownership even on platforms without a PID. */
#if defined(__wasm__) || defined(AIM_DISABLE_PTHREADS)
    const int pid = 0;
#elif defined(_WIN32)
    const int pid = (int)_getpid();
#else
    const int pid = (int)getpid();
#endif
    size_t n = strlen(dst);
    if (n > SIZE_MAX - 96u - strlen(suffix)) return AIM_ERR_RANGE;
    size_t cap = n + strlen(suffix) + 96u;
    char *p = (char *)malloc(cap);
    if (!p) return AIM_ERR_NOMEM;
    for (unsigned i = 0; i < 1024; ++i) {
        (void)snprintf(p, cap, "%s.tmp.%d.%u%s", dst, pid, i, suffix);
        FILE *f = fopen(p, "wbx");
        if (f) {
            if (fclose(f) == 0) { *path = p; return AIM_OK; }
            remove(p);
            break;
        }
        if (errno != EEXIST) break;
    }
    free(p);
    return AIM_ERR_IO;
}

/* Publish a completed sibling without deleting the current destination first. */
AIM_INTERNAL int32_t aim_h5_replace_file(const char *stage, const char *dst)
{
#ifdef _WIN32
    return MoveFileExA(stage, dst, MOVEFILE_REPLACE_EXISTING) ? AIM_OK : AIM_ERR_IO;
#else
    return rename(stage, dst) == 0 ? AIM_OK : AIM_ERR_IO;
#endif
}

static int aim_h5_ends_with_ci(const char *s, size_t n, const char *suf)
{
    size_t sn = strlen(suf);
    if (n < sn) return 0;
    for (size_t i = 0; i < sn; ++i) {
        if (tolower((unsigned char)s[n - sn + i]) != tolower((unsigned char)suf[i])) return 0;
    }
    return 1;
}

static int aim_h5_valid_mol_id(const char *m)
{
    if (!m || !*m || strlen(m) > 255u) return 0;
    if (strcmp(m, ".") == 0 || strcmp(m, "..") == 0) return 0;
    for (const char *p = m; *p; ++p) {
        unsigned char c = (unsigned char)*p;
        if (c == '/' || c == '\\' || c == '#' || c < 0x20) return 0;
    }
    return 1;
}

/* HDF5 permits a user block before the superblock. */
static int aim_h5_stream_has_magic(FILE *fp)
{
    char hdr[8];
    for (long offset = 0; ; offset = offset ? 2 * offset : 512) {
        if (fseek(fp, offset, SEEK_SET) != 0 || fread(hdr, 1, sizeof(hdr), fp) != sizeof(hdr)) return 0;
        if (aim_h5_buf_has_magic(hdr, sizeof(hdr))) return 1;
        if (offset > LONG_MAX / 2) return 0;
    }
}

AIM_INTERNAL int32_t aim_h5_split_path_target(
    const char *spec, char **file_path_out, char **mol_id_out)
{
    if (file_path_out) *file_path_out = NULL;
    if (mol_id_out) *mol_id_out = NULL;
    if (!spec || !*spec || !file_path_out || !mol_id_out) return AIM_ERR_ARG;

    const char *hash = strrchr(spec, '#');
    size_t full_len = strlen(spec);
    if (hash && hash > spec && hash[1] != '\0') {
        size_t prefix_len = (size_t)(hash - spec);
        const char *mol = hash + 1;
        int looks_h5 = aim_h5_ends_with_ci(spec, prefix_len, ".aimh5") ||
                       aim_h5_ends_with_ci(spec, prefix_len, ".h5");
        if (!looks_h5) {
            char *probe = (char *)malloc(prefix_len + 1u);
            if (probe) {
                memcpy(probe, spec, prefix_len);
                probe[prefix_len] = '\0';
                FILE *fp = fopen(probe, "rb");
                if (fp) {
                    looks_h5 = aim_h5_stream_has_magic(fp);
                    fclose(fp);
                }
                free(probe);
            }
        }
        if (looks_h5) {
            if (!aim_h5_valid_mol_id(mol)) return AIM_ERR_ARG;
            char *fp = (char *)malloc(prefix_len + 1u);
            size_t mlen = strlen(mol);
            char *mid = (char *)malloc(mlen + 1u);
            if (!fp || !mid) { free(fp); free(mid); return AIM_ERR_NOMEM; }
            memcpy(fp, spec, prefix_len);
            fp[prefix_len] = '\0';
            memcpy(mid, mol, mlen + 1u);
            *file_path_out = fp;
            *mol_id_out = mid;
            return AIM_OK;
        }
    }
    char *fp = (char *)malloc(full_len + 1u);
    if (!fp) return AIM_ERR_NOMEM;
    memcpy(fp, spec, full_len + 1u);
    *file_path_out = fp;
    *mol_id_out = NULL;
    return AIM_OK;
}

static const unsigned char aim_hdf5_magic_bytes[8] = {
    0x89u, 'H', 'D', 'F', '\r', '\n', 0x1au, '\n'
};

AIM_INTERNAL int aim_h5_buf_has_magic(const char *buf, size_t len)
{
    return buf && len >= 8 && memcmp(buf, aim_hdf5_magic_bytes, 8) == 0;
}

AIM_INTERNAL int aim_h5_file_has_magic(const char *path)
{
    if (!path || !*path) return 0;
    char *fpath = NULL, *mid = NULL;
    if (aim_h5_split_path_target(path, &fpath, &mid) != AIM_OK || !fpath) {
        free(fpath); free(mid);
        return 0;
    }
    FILE *fp = fopen(fpath, "rb");
    free(fpath);
    free(mid);
    if (!fp) return 0;
    int matched = aim_h5_stream_has_magic(fp);
    fclose(fp);
    return matched;
}

void aim_native_energy_terms_free(aim_native_energy_terms *terms)
{
    if (!terms) return;
    free(terms->state);
    free(terms->identity);
    free(terms->names);
    free(terms->values);
    memset(terms, 0, sizeof(*terms));
}

int32_t aim_has_hdf5(void)
{
#ifdef AIM_HAVE_HDF5
    return 1;
#else
    return 0;
#endif
}

static int32_t g_aim_h5_libver_low  = AIM_H5_LIBVER_V110;
static int32_t g_aim_h5_libver_high = AIM_H5_LIBVER_V110;

int32_t aim_h5_set_libver(int32_t low_bound, int32_t high_bound)
{
    if (low_bound < AIM_H5_LIBVER_V18 || low_bound > AIM_H5_LIBVER_LATEST ||
        high_bound < AIM_H5_LIBVER_V18 || high_bound > AIM_H5_LIBVER_LATEST ||
        low_bound > high_bound) {
        return AIM_ERR_ARG;
    }
#ifdef AIM_HAVE_HDF5
#  if !H5_VERSION_GE(1, 12, 0)
    if (low_bound == AIM_H5_LIBVER_V112 || high_bound == AIM_H5_LIBVER_V112) return AIM_ERR_UNSUPPORTED;
#  endif
#  if !H5_VERSION_GE(1, 14, 0)
    if (low_bound == AIM_H5_LIBVER_V114 || high_bound == AIM_H5_LIBVER_V114) return AIM_ERR_UNSUPPORTED;
#  endif
#endif
    aim_h5_io_lock();
    g_aim_h5_libver_low = low_bound;
    g_aim_h5_libver_high = high_bound;
    aim_h5_io_unlock();
    return AIM_OK;
}

int32_t aim_h5_get_libver(int32_t *low_bound_out, int32_t *high_bound_out)
{
    if (!low_bound_out || !high_bound_out) return AIM_ERR_ARG;
    aim_h5_io_lock();
    *low_bound_out = g_aim_h5_libver_low;
    *high_bound_out = g_aim_h5_libver_high;
    aim_h5_io_unlock();
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_h5_read_topology_checked(
    const char *h5_path, int32_t expected_n_cps, aim_cp *cps_out, aim_cp_search_report *report_out)
{
    if (!h5_path || !*h5_path || expected_n_cps < 0 || (expected_n_cps > 0 && !cps_out)) return AIM_ERR_ARG;
    int32_t n_read = expected_n_cps;
    const int32_t rc = aim_h5_read_topology(h5_path, &n_read, expected_n_cps, cps_out, report_out);
    if (rc != AIM_OK) return rc;
    return n_read == expected_n_cps ? AIM_OK : AIM_ERR_RANGE;
}

#ifndef AIM_HAVE_HDF5

int32_t aim_h5_get_file_libver(
    const char *h5_path, int32_t *low_bound_out, int32_t *high_bound_out)
{
    if (!h5_path || !*h5_path || !low_bound_out || !high_bound_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_is_h5_file(const char *path)
{
    return aim_h5_file_has_magic(path) ? 1 : 0;
}

int32_t aim_wfx_to_h5(const char *wfx_path, const char *h5_path)
{
    if (!wfx_path || !*wfx_path || !h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_to_wfx(const char *h5_path, const char *wfx_path)
{
    if (!h5_path || !*h5_path || !wfx_path || !*wfx_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_wfx_augment_from_h5(
    const char *in_wfx_path, const char *h5_path, const char *out_wfx_path)
{
    if (!in_wfx_path || !*in_wfx_path || !h5_path || !*h5_path || !out_wfx_path || !*out_wfx_path) {
        return AIM_ERR_ARG;
    }
    return AIM_ERR_UNSUPPORTED;
}

AIM_INTERNAL char *aim_h5_read_as_wfx_buf(const char *h5_path, size_t *len_out, int32_t *status_out)
{
    (void)h5_path;
    if (len_out) *len_out = 0;
    if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
    return NULL;
}

AIM_INTERNAL int32_t aim_h5_validate_exact_state_path(const char *path)
{
    if (!path || !*path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_project_create(const char *h5_path, const char *project_title)
{
    (void)project_title;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_molecule_count(const char *h5_path, int32_t *count_out)
{
    if (!h5_path || !*h5_path || !count_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_molecule_id(
    const char *h5_path, int32_t mol_index, int32_t id_capacity, char *mol_id_out)
{
    (void)mol_index; (void)id_capacity;
    if (!h5_path || !*h5_path || !mol_id_out || id_capacity < 1) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_set_active_molecule(const char *h5_path, const char *mol_id)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_get_active_molecule(
    const char *h5_path, int32_t id_capacity, char *mol_id_out)
{
    if (!h5_path || !*h5_path || !mol_id_out || id_capacity < 1) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_add_wfx_molecule(
    const char *h5_path, const char *mol_id, const char *wfx_path)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id || !wfx_path || !*wfx_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_add_wfn_molecule(
    const char *h5_path, const char *mol_id, const aim_wfn *wfn, const char *title)
{
    (void)title;
    if (!h5_path || !*h5_path || !mol_id || !*mol_id || !wfn) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_extract_molecule_wfx(
    const char *h5_path, const char *mol_id, const char *wfx_out_path)
{
    if (!h5_path || !*h5_path || !mol_id || !*mol_id || !wfx_out_path || !*wfx_out_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

aim_wfn *aim_h5_load_molecule(
    const char *h5_path, const char *mol_id, double *ortho_err_out, int32_t *status_out)
{
    (void)h5_path; (void)mol_id; (void)ortho_err_out;
    if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
    return NULL;
}

int32_t aim_h5_run_all_molecules(
    aim_ctx *ctx, const char *h5_path, int32_t compute_bie, int32_t populate_integrals,
    int32_t *n_done_out)
{
    (void)ctx; (void)compute_bie; (void)populate_integrals; (void)n_done_out;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_int1e(const char *h5_path, const aim_h5_int1e *ints1e)
{
    if (!h5_path || !*h5_path || !ints1e) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_core_energy(const char *h5_path, double *core_energy_out)
{
    if (!h5_path || !*h5_path || !core_energy_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_source_energy(const char *h5_path, double *energy_out)
{
    if (!h5_path || !*h5_path || !energy_out) return AIM_ERR_ARG;
    *energy_out = NAN;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_spinor_basin_flag(const char *h5_path, int32_t *spinor_out)
{
    if (!h5_path || !*h5_path || !spinor_out) return AIM_ERR_ARG;
    *spinor_out = 0;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_basin_errors_present(const char *h5_path, int32_t *present_out)
{
    if (!h5_path || !*h5_path || !present_out) return AIM_ERR_ARG;
    *present_out = 0;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_4c_energy_operator(const char *h5_path, uint32_t *operator_out)
{
    if (!h5_path || !*h5_path || !operator_out) return AIM_ERR_ARG;
    *operator_out = 0;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_4c_field_record(const char *h5_path, aim_h5_4c_field_record *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_4c_field_regions(
    const char *h5_path, int32_t capacity, aim_h5_4c_adaptive_region *regions_out,
    int32_t *n_regions_out)
{
    if (!h5_path || !*h5_path || capacity < 0 || !n_regions_out ||
        (capacity > 0 && !regions_out) || (capacity == 0 && regions_out)) return AIM_ERR_ARG;
    *n_regions_out = 0;
    if (regions_out && (size_t)capacity > SIZE_MAX / sizeof(*regions_out)) return AIM_ERR_RANGE;
    if (regions_out && capacity > 0) memset(regions_out, 0, (size_t)capacity * sizeof(*regions_out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_4c_native(const char *h5_path, aim_h5_4c_native_record *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_native_energy_terms(const char *h5_path, aim_native_energy_terms *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_xc_definition(const char *h5_path, aim_ks_xc_definition *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_import_record(const char *h5_path, aim_import_record *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_species_count(const char *h5_path, int32_t *n_species_out)
{
    if (!h5_path || !*h5_path || !n_species_out) return AIM_ERR_ARG;
    *n_species_out = 0;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_two_electron_approximation(const char *h5_path, aim_two_electron_approximation *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_one_electron_operator(const char *h5_path, aim_one_electron_operator *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_audit_native_terms(
    const char *h5_path, const double aim_terms[4], const char *one_electron_reason, aim_native_terms_audit *out)
{
    (void)aim_terms; (void)one_electron_reason;
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_audit_native_terms_ks(
    const char *h5_path, const double aim_terms[4], double xc_term, double xc_limit,
    const char *one_electron_reason, aim_native_terms_audit *out)
{
    (void)aim_terms; (void)xc_term; (void)xc_limit; (void)one_electron_reason;
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_external_charge_self_energy(
    const char *h5_path, double *energy_out, int32_t *n_external_out)
{
    if (!h5_path || !*h5_path || !energy_out) return AIM_ERR_ARG;
    *energy_out = NAN;
    if (n_external_out) *n_external_out = 0;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_int1e_matrix(
    const char *h5_path, const char *matrix_name,
    int32_t *n_comp_out, int32_t *n_row_out, int32_t *n_col_out, size_t capacity, double *out)
{
    (void)capacity; (void)out;
    if (!h5_path || !*h5_path || !matrix_name || !*matrix_name ||
        !n_comp_out || !n_row_out || !n_col_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_eri(
    const char *h5_path, const char *basis_space, int32_t n_basis, double tau,
    int32_t as_sparse_coo, const double *eri_dense_chemist)
{
    (void)tau; (void)as_sparse_coo;
    if (!h5_path || !*h5_path || !basis_space || n_basis <= 0 || !eri_dense_chemist) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_eri_coo(
    const char *h5_path, const char *basis_space, int32_t n_basis, int32_t symmetry_fold,
    double tau, aim_int n_nonzero, const int32_t *indices_pqrs_0based,
    const double *values_re, const double *values_im)
{
    (void)symmetry_fold; (void)tau; (void)n_nonzero; (void)indices_pqrs_0based; (void)values_re; (void)values_im;
    if (!h5_path || !*h5_path || !basis_space || n_basis <= 0) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_cholesky_df(
    const char *h5_path, const char *basis_space, int32_t n_basis, int32_t n_fit,
    double max_residual, const double *factors_re)
{
    (void)max_residual;
    if (!h5_path || !*h5_path || !basis_space || n_basis <= 0 || n_fit <= 0 || !factors_re) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_eri_dense(const char *h5_path, int32_t *n_basis_out, size_t capacity, double *eri_out)
{
    (void)capacity; (void)eri_out;
    if (!h5_path || !*h5_path || !n_basis_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_aom(
    const char *h5_path, const char *basis_space, int32_t n_basins, int32_t n_orb,
    const double *aom_re, const double *aom_im)
{
    (void)aom_im;
    if (!h5_path || !*h5_path || !basis_space || n_basins <= 0 || n_orb <= 0 || !aom_re) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_aom(
    const char *h5_path, int32_t *n_basins_out, int32_t *n_orb_out, int32_t *has_im_out,
    size_t capacity, double *aom_re_out, double *aom_im_out)
{
    (void)has_im_out; (void)capacity; (void)aom_re_out; (void)aom_im_out;
    if (!h5_path || !*h5_path || !n_basins_out || !n_orb_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_aom_status(
    const char *h5_path, int32_t max_groups, aim_h5_aom_status_group *groups_out, int32_t *n_groups_out)
{
    if (!h5_path || !*h5_path || !n_groups_out || max_groups < 0 || (max_groups > 0 && !groups_out)) return AIM_ERR_ARG;
    *n_groups_out = 0;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_populate_md_integrals(
    aim_ctx *ctx, const aim_wfn *wfn, const char *h5_path,
    int32_t include_2e, int32_t as_sparse_coo, double tau)
{
    (void)ctx; (void)include_2e; (void)as_sparse_coo; (void)tau;
    if (!wfn || !h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_topology(
    const char *h5_path, int32_t n_cps, const aim_cp *cps, const aim_cp_search_report *report_opt)
{
    (void)report_opt;
    if (!h5_path || !*h5_path || n_cps < 0 || (n_cps > 0 && !cps)) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_topology(
    const char *h5_path, int32_t *n_cps_out, int32_t max_cps, aim_cp *cps_out,
    aim_cp_search_report *report_out)
{
    (void)max_cps; (void)cps_out; (void)report_out;
    if (!h5_path || !*h5_path || !n_cps_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_basins(
    const char *h5_path, int32_t n_atoms, const aim_atom_result *atoms,
    const aim_basin_error *errors_opt, int32_t has_bie)
{
    (void)errors_opt; (void)has_bie;
    if (!h5_path || !*h5_path || n_atoms <= 0 || !atoms) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_basins(
    const char *h5_path, int32_t *n_atoms_out, int32_t *has_bie_out, int32_t max_atoms,
    aim_atom_result *atoms_out, aim_basin_error *errors_out)
{
    (void)has_bie_out;
    if (!h5_path || !*h5_path || !n_atoms_out || ((atoms_out || errors_out) && max_atoms < 0)) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_bie(const char *h5_path, const aim_h5_bie_data *bie)
{
    if (!h5_path || !*h5_path || !bie || bie->n_atoms <= 0) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_bie_matrix(
    const char *h5_path, const char *name, int32_t *n_row_out, int32_t *n_col_out,
    size_t capacity, double *out)
{
    (void)capacity; (void)out;
    if (!h5_path || !*h5_path || !name || !*name || !n_row_out || !n_col_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_run_project(
    aim_ctx *ctx, const char *h5_path, int32_t compute_bie, int32_t populate_integrals,
    int32_t *n_cps_out, int32_t *n_atoms_out)
{
    (void)ctx; (void)compute_bie; (void)populate_integrals; (void)n_cps_out; (void)n_atoms_out;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_approx_density(
    const char *h5_path, const aim_multipole_approx_density *approx,
    const aim_multipole_approx_density_report *report_opt,
    int32_t n_cartoon_cps, const aim_cp *cartoon_cps_opt)
{
    (void)report_opt; (void)n_cartoon_cps; (void)cartoon_cps_opt;
    if (!h5_path || !*h5_path || !approx) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

aim_multipole_approx_density *aim_h5_load_approx_density(
    const char *h5_path, aim_multipole_approx_density_report *report_out_opt, int32_t *status_out)
{
    (void)h5_path; (void)report_out_opt;
    if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
    return NULL;
}

int32_t aim_h5_build_and_store_approx_density(
    aim_ctx *ctx, const char *h5_path, const aim_multipole_approx_density_options *options_opt)
{
    (void)ctx; (void)options_opt;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_gaussian_df(const char *h5_path, const aim_gaussian_df *gdf)
{
    if (!h5_path || !*h5_path || !gdf) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

aim_gaussian_df *aim_h5_load_gaussian_df(const char *h5_path, int32_t *status_out)
{
    (void)h5_path;
    if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
    return NULL;
}

int32_t aim_h5_read_eval_mode(const char *h5_path, int32_t *df_mode_out, int32_t *research_grade_out)
{
    (void)df_mode_out; (void)research_grade_out;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_multinuclear_basins(
    const char *h5_path, int32_t capacity, aim_multinuclear_basin *out, int32_t *n_out)
{
    (void)capacity; (void)out; (void)n_out;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_bie_partition(const char *h5_path, const char *partition)
{
    (void)partition;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_bie_partition(const char *h5_path, char *out, size_t capacity, int32_t *inferred_out)
{
    if (!h5_path || !*h5_path || !out || capacity < 32u) return AIM_ERR_ARG;
    out[0] = '\0';
    if (inferred_out) *inferred_out = 0;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_project_refusal(
    const char *h5_path, char *code_out, size_t code_capacity,
    char *reason_out, size_t reason_capacity, int32_t *n_degenerate_out)
{
    (void)code_out; (void)code_capacity; (void)reason_out; (void)reason_capacity; (void)n_degenerate_out;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_project_tolerances(
    const char *h5_path,
    double *density_cutoff_out_opt,
    double *population_tolerance_out_opt,
    double *scale_factor_out_opt,
    int32_t *cutoff_override_out_opt,
    int32_t *pop_tol_override_out_opt)
{
    if (!h5_path || !*h5_path ||
        (!density_cutoff_out_opt && !population_tolerance_out_opt && !scale_factor_out_opt &&
         !cutoff_override_out_opt && !pop_tol_override_out_opt)) {
        return AIM_ERR_ARG;
    }
    (void)density_cutoff_out_opt;
    (void)population_tolerance_out_opt;
    (void)scale_factor_out_opt;
    (void)cutoff_override_out_opt;
    (void)pop_tol_override_out_opt;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_persistence_tree(
    const char *h5_path, int32_t n_peaks, const aim_persistence_peak *peaks,
    const aim_persistence_report *report_opt)
{
    (void)report_opt;
    if (!h5_path || !*h5_path || n_peaks < 0 || (n_peaks > 0 && !peaks)) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_persistence_tree(
    const char *h5_path, int32_t *n_peaks_out, int32_t capacity,
    aim_persistence_peak *peaks_out, aim_persistence_report *report_out_opt)
{
    (void)capacity; (void)peaks_out; (void)report_out_opt;
    if (!h5_path || !*h5_path || !n_peaks_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_traced_paths(
    const char *h5_path, int32_t n_paths, const aim_h5_traced_path_meta *paths,
    int32_t total_points, const double *points_xyz, const double *points_rho_opt,
    const double *points_grad_norm_opt)
{
    (void)paths; (void)points_xyz; (void)points_rho_opt; (void)points_grad_norm_opt;
    if (!h5_path || !*h5_path || n_paths < 0 || total_points < 0) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_traced_paths(
    const char *h5_path, int32_t *n_paths_out, int32_t *total_points_out,
    int32_t max_paths, aim_h5_traced_path_meta *paths_out,
    size_t max_points, double *points_xyz_out,
    double *points_rho_out_opt, double *points_grad_norm_out_opt)
{
    (void)max_paths; (void)paths_out; (void)max_points; (void)points_xyz_out;
    (void)points_rho_out_opt; (void)points_grad_norm_out_opt;
    if (!h5_path || !*h5_path || !n_paths_out || !total_points_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_write_molecular_graph(
    const char *h5_path, int32_t n_cps, const aim_cp *cps,
    int32_t n_bonds, const int32_t *bond_pairs2, const int32_t *bcp_indices_opt)
{
    (void)cps; (void)n_bonds; (void)bond_pairs2; (void)bcp_indices_opt;
    if (!h5_path || !*h5_path || n_cps < 0) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_molecular_graph(
    const char *h5_path, int32_t *n_cps_out, int32_t *n_bonds_out,
    int32_t max_bonds, int32_t *bond_pairs2_out, int32_t *bcp_indices_out_opt)
{
    (void)max_bonds; (void)bond_pairs2_out; (void)bcp_indices_out_opt;
    if (!h5_path || !*h5_path || !n_cps_out || !n_bonds_out) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_run_project_ext(
    aim_ctx *ctx, const char *h5_path, const aim_h5_project_options *options_opt,
    int32_t *n_cps_out, int32_t *n_atoms_out)
{
    (void)ctx; (void)options_opt; (void)n_cps_out; (void)n_atoms_out;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_generate_grid(
    aim_ctx *ctx, const char *h5_path, const char *grid_name,
    const char *field_name, double spacing_bohr, const char *cube_out_path_opt)
{
    (void)ctx; (void)grid_name; (void)field_name; (void)spacing_bohr; (void)cube_out_path_opt;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

#else /* AIM_HAVE_HDF5 */

static H5F_libver_t aim_h5_map_h5_libver(int32_t lv)
{
    switch (lv) {
    case AIM_H5_LIBVER_V18:
        return H5F_LIBVER_V18;
    case AIM_H5_LIBVER_V110:
        return H5F_LIBVER_V110;
#if H5_VERSION_GE(1, 12, 0)
    case AIM_H5_LIBVER_V112:
        return H5F_LIBVER_V112;
#endif
#if H5_VERSION_GE(1, 14, 0)
    case AIM_H5_LIBVER_V114:
        return H5F_LIBVER_V114;
#endif
    case AIM_H5_LIBVER_LATEST:
    default:
        return H5F_LIBVER_LATEST;
    }
}

AIM_INTERNAL const char *aim_h5_libver_tag(int32_t lv)
{
    switch (lv) {
    case AIM_H5_LIBVER_V18:    return "v18";
    case AIM_H5_LIBVER_V110:   return "v110";
    case AIM_H5_LIBVER_V112:   return "v112";
    case AIM_H5_LIBVER_V114:   return "v114";
    case AIM_H5_LIBVER_LATEST: return "latest";
    default:                        return "v110";
    }
}

static int32_t aim_h5_parse_libver_tag(const char *tag)
{
    if (!tag) return 0;
    if (strcmp(tag, "v18") == 0)    return AIM_H5_LIBVER_V18;
    if (strcmp(tag, "v110") == 0)   return AIM_H5_LIBVER_V110;
    if (strcmp(tag, "v112") == 0)   return AIM_H5_LIBVER_V112;
    if (strcmp(tag, "v114") == 0)   return AIM_H5_LIBVER_V114;
    if (strcmp(tag, "latest") == 0) return AIM_H5_LIBVER_LATEST;
    return 0;
}

AIM_INTERNAL hid_t aim_h5_make_fapl(int for_write)
{
    hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
    if (fapl < 0) return -1;
    (void)H5Pset_fclose_degree(fapl, H5F_CLOSE_STRONG);
    if (for_write) {
        H5F_libver_t lo = aim_h5_map_h5_libver(g_aim_h5_libver_low);
        H5F_libver_t hi = aim_h5_map_h5_libver(g_aim_h5_libver_high);
        if (H5Pset_libver_bounds(fapl, lo, hi) < 0) {
            H5Pclose(fapl);
            return -1;
        }
    }
    return fapl;
}

AIM_INTERNAL hid_t aim_h5_make_fcpl(void)
{
    hid_t fcpl = H5Pcreate(H5P_FILE_CREATE);
    if (fcpl < 0) return -1;
    (void)H5Pset_link_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    (void)H5Pset_attr_creation_order(fcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    return fcpl;
}

AIM_INTERNAL hid_t aim_h5_make_gcpl(void)
{
    hid_t gcpl = H5Pcreate(H5P_GROUP_CREATE);
    if (gcpl < 0) return -1;
    (void)H5Pset_link_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    (void)H5Pset_attr_creation_order(gcpl, H5P_CRT_ORDER_TRACKED | H5P_CRT_ORDER_INDEXED);
    return gcpl;
}

AIM_INTERNAL void aim_h5_silence_h5_errors_begin(H5E_auto2_t *old_func, void **old_client)
{
    *old_func = NULL;
    *old_client = NULL;
    (void)H5Eget_auto2(H5E_DEFAULT, old_func, old_client);
    (void)H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
}

AIM_INTERNAL void aim_h5_silence_h5_errors_end(H5E_auto2_t old_func, void *old_client)
{
    (void)H5Eset_auto2(H5E_DEFAULT, old_func, old_client);
}

int32_t aim_h5_get_file_libver(
    const char *h5_path, int32_t *low_bound_out, int32_t *high_bound_out)
{
    if (!h5_path || !*h5_path || !low_bound_out || !high_bound_out) return AIM_ERR_ARG;
    *low_bound_out = 0;
    *high_bound_out = 0;
    char *fpath = NULL, *mid = NULL;
    int32_t src = aim_h5_split_path_target(h5_path, &fpath, &mid);
    free(mid);
    if (src != AIM_OK) { free(fpath); return src; }
    if (!aim_h5_file_has_magic(fpath)) { free(fpath); return AIM_ERR_IO; }

    aim_h5_io_lock();
    H5E_auto2_t old_f; void *old_c;
    aim_h5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    int32_t rc = AIM_ERR_IO;
    if (fid >= 0) {
        char tag[32] = {0};
        if (aim_h5_h5_get_str_attr(fid, "hdf5_libver", tag, sizeof(tag))) {
            int32_t lv = aim_h5_parse_libver_tag(tag);
            if (lv > 0) {
                *low_bound_out = lv;
                *high_bound_out = lv;
                rc = AIM_OK;
                if (aim_h5_h5_get_str_attr(fid, "hdf5_libver_high", tag, sizeof(tag))) {
                    *high_bound_out = aim_h5_parse_libver_tag(tag);
                    if (*high_bound_out < lv) rc = AIM_ERR_PARSE;
                }
            }
        }
        if (rc != AIM_OK) {
            H5F_info2_t finfo;
            memset(&finfo, 0, sizeof(finfo));
            if (H5Fget_info2(fid, &finfo) >= 0) {
                if (finfo.super.version >= 3u) {
                    *low_bound_out = AIM_H5_LIBVER_V110;
                    *high_bound_out = AIM_H5_LIBVER_V110;
                } else {
                    *low_bound_out = AIM_H5_LIBVER_V18;
                    *high_bound_out = AIM_H5_LIBVER_V18;
                }
                rc = AIM_OK;
            }
        }
        H5Fclose(fid);
    }
    aim_h5_silence_h5_errors_end(old_f, old_c);
    aim_h5_io_unlock();
    free(fpath);
    return rc;
}

/* -------------------------------------------------------------------------
 * Portable Dynamic String Buffer & Tag Helpers (ISO C17)
 * ------------------------------------------------------------------------- */

AIM_INTERNAL void aim_h5_sbuf_free(aim_h5_sbuf *sb)
{
    if (!sb) return;
    free(sb->data);
    sb->data = NULL;
    sb->len = 0;
    sb->cap = 0;
}

static int aim_h5_sbuf_reserve(aim_h5_sbuf *sb, size_t add)
{
    if (sb->oom) return 0;
    if (add > SIZE_MAX - sb->len - 1u) {
        sb->oom = 1;
        return 0;
    }
    size_t need = sb->len + add + 1u;
    if (need <= sb->cap) return 1;
    size_t ncap = sb->cap ? sb->cap : 4096u;
    while (ncap < need) {
        if (ncap > SIZE_MAX / 2u) {
            ncap = need;
            break;
        }
        ncap *= 2u;
    }
    char *nb = (char *)realloc(sb->data, ncap);
    if (!nb) {
        sb->oom = 1;
        return 0;
    }
    sb->data = nb;
    sb->cap = ncap;
    return 1;
}

AIM_INTERNAL void aim_h5_sbuf_append_n(aim_h5_sbuf *sb, const char *s, size_t n)
{
    if (!s || n == 0 || sb->oom) return;
    if (!aim_h5_sbuf_reserve(sb, n)) return;
    memcpy(sb->data + sb->len, s, n);
    sb->len += n;
    sb->data[sb->len] = '\0';
}

AIM_INTERNAL void aim_h5_sbuf_printf(aim_h5_sbuf *sb, const char *fmt, ...)
{
    if (sb->oom) return;
    va_list ap, ap2;
    va_start(ap, fmt);
    va_copy(ap2, ap);
    char stack[1024];
    int n = vsnprintf(stack, sizeof(stack), fmt, ap);
    va_end(ap);
    if (n < 0) {
        va_end(ap2);
        sb->oom = 1;
        return;
    }
    if ((size_t)n < sizeof(stack)) {
        va_end(ap2);
        aim_h5_sbuf_append_n(sb, stack, (size_t)n);
        return;
    }
    if (aim_h5_sbuf_reserve(sb, (size_t)n)) {
        (void)vsnprintf(sb->data + sb->len, (size_t)n + 1u, fmt, ap2);
        sb->len += (size_t)n;
    }
    va_end(ap2);
}

static const char *aim_h5_find_substr_span(const char *buf, const char *end, const char *needle)
{
    if (!buf || !end || !needle || !*needle || end < buf) return NULL;
    size_t nlen = strlen(needle);
    size_t slen = (size_t)(end - buf);
    if (slen < nlen) return NULL;
    size_t last = slen - nlen;
    for (size_t i = 0; i <= last; ++i) {
        if (buf[i] == needle[0] && memcmp(buf + i, needle, nlen) == 0) {
            return buf + i;
        }
    }
    return NULL;
}

AIM_INTERNAL const char *aim_h5_find_tag_span(
    const char *buf, const char *end, const char *tag, const char **end_out)
{
    if (end_out) *end_out = NULL;
    if (!buf || !tag) return NULL;
    const char *limit = end ? end : (buf + strlen(buf));
    if (limit < buf) return NULL;
    char open[128], close[128];
    if (snprintf(open, sizeof(open), "<%s>", tag) >= (int)sizeof(open) ||
        snprintf(close, sizeof(close), "</%s>", tag) >= (int)sizeof(close)) return NULL;
    const char *p = aim_h5_find_substr_span(buf, limit, open);
    if (!p) return NULL;
    p += strlen(open);
    const char *q = aim_h5_find_substr_span(p, limit, close);
    if (!q) return NULL;
    if (end_out) *end_out = q;
    return p;
}

AIM_INTERNAL int aim_h5_copy_trimmed_tag(
    const char *buf, const char *end, const char *tag, char *out, size_t cap)
{
    if (!out || cap == 0) return 0;
    out[0] = '\0';
    const char *tag_end = NULL;
    const char *p = aim_h5_find_tag_span(buf, end, tag, &tag_end);
    if (!p || !tag_end) return 0;
    while (p < tag_end && isspace((unsigned char)*p)) ++p;
    while (tag_end > p && isspace((unsigned char)tag_end[-1])) --tag_end;
    size_t n = (size_t)(tag_end - p);
    if (n >= cap) n = cap - 1u;
    memcpy(out, p, n);
    out[n] = '\0';
    return 1;
}

AIM_INTERNAL int aim_h5_read_ints_cur(const char **cur, const char *end, size_t n, int32_t *out)
{
    const char *p = *cur;
    for (size_t i = 0; i < n; ++i) {
        while (p < end && isspace((unsigned char)*p)) ++p;
        if (p >= end) return 0;
        char *e = NULL;
        long v = strtol(p, &e, 10);
        if (e == p || (e < end && !isspace((unsigned char)*e) && *e != '<')) return 0;
        if (v < -2000000000L || v > 2000000000L) return 0;
        out[i] = (int32_t)v;
        p = e;
    }
    *cur = p;
    return 1;
}

AIM_INTERNAL int aim_h5_read_reals_cur(const char **cur, const char *end, size_t n, double *out)
{
    const char *p = *cur;
    for (size_t i = 0; i < n; ++i) {
        while (p < end && isspace((unsigned char)*p)) ++p;
        if (p >= end || *p == '<') return 0;
        char *e = NULL;
        double v = aim_wfx_strtod_fortran(p, &e);
        if (e == p || !isfinite(v)) return 0;
        out[i] = v;
        p = e;
    }
    *cur = p;
    return 1;
}

AIM_INTERNAL int aim_h5_read_reals_allow_unavail_cur(
    const char **cur, const char *end, size_t n, double *out)
{
    const char *p = *cur;
    for (size_t i = 0; i < n; ++i) {
        while (p < end && isspace((unsigned char)*p)) ++p;
        if (p >= end || *p == '<') return 0;
        if (end - p >= 11 && strncmp(p, "UNAVAILABLE", 11) == 0 &&
            (p + 11 == end || isspace((unsigned char)p[11]) || p[11] == '<')) {
            out[i] = 0.0;
            p += 11;
            continue;
        }
        char *e = NULL;
        double v = aim_wfx_strtod_fortran(p, &e);
        if (e == p || !isfinite(v)) return 0;
        out[i] = v;
        p = e;
    }
    *cur = p;
    return 1;
}

AIM_INTERNAL int aim_h5_read_token_cur(const char **cur, const char *end, char *tok, size_t cap)
{
    if (!cur || !*cur || !end || !tok || cap < 2u) return 0;
    const char *p = *cur;
    while (p < end && isspace((unsigned char)*p)) ++p;
    const char *s = p;
    while (p < end && !isspace((unsigned char)*p) && *p != '<') ++p;
    size_t n = (size_t)(p - s);
    if (n == 0 || n >= cap) return 0;
    memcpy(tok, s, n);
    tok[n] = '\0';
    *cur = p;
    return 1;
}

/* n values of the block <tag> in [buf, end); a block that is there and cannot be read says why (aim_last_error_detail) */
static int aim_h5_block_span(
    const char *buf, const char *end, const char *tag, size_t n, int is_real, void *out)
{
    const char *tag_end = NULL;
    const char *p = aim_h5_find_tag_span(buf, end, tag, &tag_end);
    if (!p) return 0;
    const char *values = p;
    const int read = is_real ? aim_h5_read_reals_cur(&p, tag_end, n, (double *)out)
                             : aim_h5_read_ints_cur(&p, tag_end, n, (int32_t *)out);
    if (read) {
        while (p < tag_end && isspace((unsigned char)*p)) ++p;
        if (p == tag_end) return 1;
    }
    char open[160];
    (void)snprintf(open, sizeof(open), "<%.150s>", tag);
    aim_wfx_block_fail_detail(open, values, tag_end, n, is_real);
    return 0;
}

AIM_INTERNAL int aim_h5_block_ints_span(
    const char *buf, const char *end, const char *tag, size_t n, int32_t *out)
{
    return aim_h5_block_span(buf, end, tag, n, 0, out);
}

AIM_INTERNAL int aim_h5_block_reals_span(
    const char *buf, const char *end, const char *tag, size_t n, double *out)
{
    return aim_h5_block_span(buf, end, tag, n, 1, out);
}

/* -------------------------------------------------------------------------
 * HDF5 v2 C API Safe Wrappers (Explicit v2 Symbols, Zero Deprecated Macros)
 * ------------------------------------------------------------------------- */

AIM_INTERNAL hid_t aim_h5_h5_group_create(hid_t loc, const char *name)
{
    hid_t gcpl = aim_h5_make_gcpl();
    hid_t g = (gcpl >= 0) ? H5Gcreate2(loc, name, H5P_DEFAULT, gcpl, H5P_DEFAULT)
                          : H5Gcreate2(loc, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (gcpl >= 0) H5Pclose(gcpl);
    return g;
}

AIM_INTERNAL hid_t aim_h5_h5_group_open_opt(hid_t loc, const char *name)
{
    htri_t ex = H5Lexists(loc, name, H5P_DEFAULT);
    if (ex <= 0) return -1;
    return H5Gopen2(loc, name, H5P_DEFAULT);
}

AIM_INTERNAL int aim_h5_h5_link_exists(hid_t loc, const char *name)
{
    return H5Lexists(loc, name, H5P_DEFAULT) > 0;
}

AIM_INTERNAL const char *aim_h5_bie_path(hid_t loc, const char *leaf, char *buf, size_t cap)
{
    if (!leaf || !buf || cap == 0u) return leaf;
    const char *grp = (H5Lexists(loc, "bie", H5P_DEFAULT) <= 0 && H5Lexists(loc, "iqa", H5P_DEFAULT) > 0) ? "iqa" : "bie";
    int n = snprintf(buf, cap, "%s/%s", grp, leaf);
    return (n > 0 && (size_t)n < cap) ? buf : leaf;
}

AIM_INTERNAL const char *aim_h5_compat_name(hid_t loc, const char *name, char *buf, size_t cap)
{
    if (!name || !buf || cap == 0u) return name;
    if (H5Lexists(loc, name, H5P_DEFAULT) > 0 || H5Aexists(loc, name) > 0) return name;
    size_t n = strlen(name);
    if (n + 1u > cap) return name;
    int changed = 0;
    for (size_t i = 0; i <= n; ++i) buf[i] = name[i];
    for (size_t i = 0; i + 2u < n; ++i) {
        if (buf[i] == 'b' && buf[i + 1u] == 'i' && buf[i + 2u] == 'e') {
            buf[i] = 'i'; buf[i + 1u] = 'q'; buf[i + 2u] = 'a'; changed = 1;
        } else if (buf[i] == 'B' && buf[i + 1u] == 'I' && buf[i + 2u] == 'E') {
            buf[i] = 'I'; buf[i + 1u] = 'Q'; buf[i + 2u] = 'A'; changed = 1;
        }
    }
    if (changed && (H5Lexists(loc, buf, H5P_DEFAULT) > 0 || H5Aexists(loc, buf) > 0)) return buf;
    return name;
}

AIM_INTERNAL hid_t aim_h5_h5_ensure_group(hid_t loc, const char *name)
{
    if (H5Lexists(loc, name, H5P_DEFAULT) > 0) {
        return H5Gopen2(loc, name, H5P_DEFAULT);
    }
    return aim_h5_h5_group_create(loc, name);
}

AIM_INTERNAL void aim_h5_h5_delete_if_exists(hid_t loc, const char *name)
{
    if (H5Lexists(loc, name, H5P_DEFAULT) > 0) {
        (void)H5Ldelete(loc, name, H5P_DEFAULT);
    }
}

AIM_INTERNAL int aim_h5_h5_put_str_attr(hid_t loc, const char *name, const char *val)
{
    const char *s = val ? val : "";
    size_t len = strlen(s) + 1u;
    hid_t tid = H5Tcopy(H5T_C_S1);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (tid < 0 || sid < 0) {
        if (tid >= 0) H5Tclose(tid);
        if (sid >= 0) H5Sclose(sid);
        return 0;
    }
    herr_t st = H5Tset_size(tid, len);
    if (st >= 0) st = H5Tset_strpad(tid, H5T_STR_NULLTERM);
    hid_t aid = (st >= 0) ? H5Acreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (aid >= 0) {
        st = H5Awrite(aid, tid, s);
        H5Aclose(aid);
    } else {
        st = -1;
    }
    H5Sclose(sid);
    H5Tclose(tid);
    return st >= 0;
}

AIM_INTERNAL int aim_h5_h5_replace_str_attr(hid_t loc, const char *name, const char *val)
{
    if (H5Aexists(loc, name) > 0) (void)H5Adelete(loc, name);
    return aim_h5_h5_put_str_attr(loc, name, val);
}

AIM_INTERNAL int aim_h5_h5_put_i32_attr(hid_t loc, const char *name, int32_t val)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t aid = H5Acreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (aid >= 0) ? H5Awrite(aid, H5T_NATIVE_INT32, &val) : -1;
    if (aid >= 0) H5Aclose(aid);
    H5Sclose(sid);
    return aid >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_replace_i32_attr(hid_t loc, const char *name, int32_t val)
{
    if (H5Aexists(loc, name) > 0) (void)H5Adelete(loc, name);
    return aim_h5_h5_put_i32_attr(loc, name, val);
}

AIM_INTERNAL int aim_h5_h5_put_i64_attr(hid_t loc, const char *name, int64_t val)
{
    if (H5Aexists(loc, name) > 0) (void)H5Adelete(loc, name);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t aid = H5Acreate2(loc, name, H5T_STD_I64LE, sid, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (aid >= 0) ? H5Awrite(aid, H5T_NATIVE_INT64, &val) : -1;
    if (aid >= 0) H5Aclose(aid);
    H5Sclose(sid);
    return aid >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_put_f64_attr(hid_t loc, const char *name, double val)
{
    if (H5Aexists(loc, name) > 0) (void)H5Adelete(loc, name);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t aid = H5Acreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (aid >= 0) ? H5Awrite(aid, H5T_NATIVE_DOUBLE, &val) : -1;
    if (aid >= 0) H5Aclose(aid);
    H5Sclose(sid);
    return aid >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_put_i32_scalar(hid_t loc, const char *name, int32_t val)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_put_f64_scalar(hid_t loc, const char *name, double val)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_put_str_scalar(hid_t loc, const char *name, const char *val)
{
    const char *s = val ? val : "";
    size_t len = strlen(s) + 1u;
    hid_t tid = H5Tcopy(H5T_C_S1);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (tid < 0 || sid < 0) {
        if (tid >= 0) H5Tclose(tid);
        if (sid >= 0) H5Sclose(sid);
        return 0;
    }
    herr_t st = H5Tset_size(tid, len);
    if (st >= 0) st = H5Tset_strpad(tid, H5T_STR_NULLTERM);
    hid_t did = (st >= 0) ? H5Dcreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (did >= 0) {
        st = H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, s);
        H5Dclose(did);
    } else {
        st = -1;
    }
    H5Sclose(sid);
    H5Tclose(tid);
    return st >= 0;
}

AIM_INTERNAL int aim_h5_h5_put_i32_arr(
    hid_t loc, const char *name, int rank, const hsize_t *dims, const int32_t *buf)
{
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_put_i64_arr(
    hid_t loc, const char *name, int rank, const hsize_t *dims, const int64_t *buf)
{
    if (rank <= 0 || !dims || !buf) return 0;
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_put_u8_arr(
    hid_t loc, const char *name, int rank, const hsize_t *dims, const uint8_t *buf)
{
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_U8LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_UINT8, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_put_f64_arr(
    hid_t loc, const char *name, int rank, const hsize_t *dims, const double *buf)
{
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_put_str_arr(
    hid_t loc, const char *name, size_t n, size_t stride, const char *fixed_buf)
{
    if (n == 0 || stride == 0 || !fixed_buf) return 0;
    hsize_t dims[1] = { (hsize_t)n };
    hid_t tid = H5Tcopy(H5T_C_S1);
    hid_t sid = H5Screate_simple(1, dims, NULL);
    if (tid < 0 || sid < 0) {
        if (tid >= 0) H5Tclose(tid);
        if (sid >= 0) H5Sclose(sid);
        return 0;
    }
    herr_t st = H5Tset_size(tid, stride);
    if (st >= 0) st = H5Tset_strpad(tid, H5T_STR_NULLTERM);
    hid_t did = (st >= 0) ? H5Dcreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (did >= 0) {
        st = H5Dwrite(did, tid, H5S_ALL, H5S_ALL, H5P_DEFAULT, fixed_buf);
        H5Dclose(did);
    } else {
        st = -1;
    }
    H5Sclose(sid);
    H5Tclose(tid);
    return st >= 0;
}

AIM_INTERNAL int aim_h5_h5_replace_i32_scalar(hid_t loc, const char *name, int32_t val)
{
    aim_h5_h5_delete_if_exists(loc, name);
    return aim_h5_h5_put_i32_scalar(loc, name, val);
}

AIM_INTERNAL int aim_h5_h5_replace_i64_scalar(hid_t loc, const char *name, int64_t val)
{
    aim_h5_h5_delete_if_exists(loc, name);
    hid_t sid = H5Screate(H5S_SCALAR);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0) ? H5Dwrite(did, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, &val) : -1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_replace_f64_scalar(hid_t loc, const char *name, double val)
{
    aim_h5_h5_delete_if_exists(loc, name);
    return aim_h5_h5_put_f64_scalar(loc, name, val);
}

AIM_INTERNAL int aim_h5_h5_replace_str_scalar(hid_t loc, const char *name, const char *val)
{
    aim_h5_h5_delete_if_exists(loc, name);
    return aim_h5_h5_put_str_scalar(loc, name, val);
}

AIM_INTERNAL int aim_h5_h5_replace_i32_arr(
    hid_t loc, const char *name, int rank, const hsize_t *dims, const int32_t *buf)
{
    aim_h5_h5_delete_if_exists(loc, name);
    return aim_h5_h5_put_i32_arr(loc, name, rank, dims, buf);
}

AIM_INTERNAL int aim_h5_h5_replace_i64_arr(
    hid_t loc, const char *name, int rank, const hsize_t *dims, const int64_t *buf)
{
    aim_h5_h5_delete_if_exists(loc, name);
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    if (sid < 0) return 0;
    hid_t did = H5Dcreate2(loc, name, H5T_STD_I64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    herr_t st = (did >= 0 && buf) ? H5Dwrite(did, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) : 0;
    if (did >= 0) H5Dclose(did);
    H5Sclose(sid);
    return did >= 0 && st >= 0;
}

AIM_INTERNAL int aim_h5_h5_replace_f64_arr(
    hid_t loc, const char *name, int rank, const hsize_t *dims, const double *buf)
{
    aim_h5_h5_delete_if_exists(loc, name);
    return aim_h5_h5_put_f64_arr(loc, name, rank, dims, buf);
}

/* Every H5S_ALL read into a scalar needs exactly one element in the file. */
static int aim_h5_has_one_element(hid_t obj, int is_attr)
{
    hid_t space = is_attr ? H5Aget_space(obj) : H5Dget_space(obj);
    if (space < 0) return 0;
    hssize_t count = H5Sget_simple_extent_npoints(space);
    H5Sclose(space);
    return count == 1;
}

static int aim_h5_h5_get_str_from_obj(hid_t obj, int is_attr, char *out, size_t cap)
{
    if (!out || cap == 0 || !aim_h5_has_one_element(obj, is_attr)) return 0;
    out[0] = '\0';
    hid_t ftype = is_attr ? H5Aget_type(obj) : H5Dget_type(obj);
    if (ftype < 0) return 0;
    htri_t is_vstr = H5Tis_variable_str(ftype);
    int ok = 0;
    if (is_vstr > 0) {
        hid_t mtype = H5Tcopy(H5T_C_S1);
        if (mtype < 0 || H5Tset_size(mtype, H5T_VARIABLE) < 0 ||
            H5Tset_cset(mtype, H5Tget_cset(ftype)) < 0) {
            if (mtype >= 0) H5Tclose(mtype);
            H5Tclose(ftype);
            return 0;
        }
        char *vptr = NULL;
        herr_t st = is_attr ? H5Aread(obj, mtype, &vptr)
                            : H5Dread(obj, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, &vptr);
        if (st >= 0 && vptr) {
            (void)snprintf(out, cap, "%s", vptr);
            ok = 1;
        }
        hid_t sid = is_attr ? H5Aget_space(obj) : H5Dget_space(obj);
        if (sid >= 0) {
#if AIM_H5_HAS_RECLAIM
            if (vptr) (void)H5Treclaim(mtype, sid, H5P_DEFAULT, &vptr);
#else
            if (vptr) (void)H5Dvlen_reclaim(mtype, sid, H5P_DEFAULT, &vptr);
#endif
            H5Sclose(sid);
        }
        H5Tclose(mtype);
    } else if (H5Tget_class(ftype) == H5T_STRING) {
        size_t sz = H5Tget_size(ftype);
        if (sz > 0 && sz < SIZE_MAX) {
            char *tmp = (char *)calloc(sz + 1u, 1u);
            if (tmp) {
                hid_t mtype = H5Tcopy(H5T_C_S1);
                H5Tset_size(mtype, sz);
                H5Tset_cset(mtype, H5Tget_cset(ftype));
                H5Tset_strpad(mtype, H5Tget_strpad(ftype));
                herr_t st = is_attr ? H5Aread(obj, mtype, tmp)
                                    : H5Dread(obj, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp);
                if (st >= 0) {
                    tmp[sz] = '\0';
                    size_t n = strlen(tmp);
                    while (n > 0 && isspace((unsigned char)tmp[n - 1u])) tmp[--n] = '\0';
                    (void)snprintf(out, cap, "%s", tmp);
                    ok = 1;
                }
                H5Tclose(mtype);
                free(tmp);
            }
        }
    }
    H5Tclose(ftype);
    return ok;
}

AIM_INTERNAL int aim_h5_h5_get_str_attr(hid_t loc, const char *name, char *out, size_t cap)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    int ok = aim_h5_h5_get_str_from_obj(aid, 1, out, cap);
    H5Aclose(aid);
    return ok;
}

/* Libhdf5 saturates narrowing integer conversions by default. Read packed
 * counts/indices through a lossless native type before narrowing the C ABI. */
static herr_t aim_h5_read_integers(hid_t obj, int attr, size_t n, int wide, void *out)
{
    hid_t type = attr ? H5Aget_type(obj) : H5Dget_type(obj);
    if (type < 0) return -1;
    if (H5Tget_class(type) == H5T_ENUM) {
        hid_t base = H5Tget_super(type);
        H5Tclose(type);
        type = base;
        if (type < 0) return -1;
    }
    H5T_class_t cls = H5Tget_class(type);
    size_t precision = H5Tget_precision(type);
    H5T_sign_t sign = cls == H5T_INTEGER ? H5Tget_sign(type) : H5T_SGN_ERROR;
    H5Tclose(type);
    if (cls != H5T_INTEGER || !precision || precision > 64 || sign == H5T_SGN_ERROR) return -1;
    size_t limit = wide ? 64u : 32u;
    if (precision < limit || (precision == limit && sign == H5T_SGN_2)) {
        hid_t native_type = wide ? H5T_NATIVE_INT64 : H5T_NATIVE_INT32;
        return attr ? H5Aread(obj, native_type, out) :
                      H5Dread(obj, native_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, out);
    }
    int is_unsigned = sign == H5T_SGN_NONE;
    hid_t native_type = is_unsigned ? H5T_NATIVE_UINT64 : H5T_NATIVE_INT64;
    union { uint64_t u; int64_t i; } scalar;
    void *values = &scalar;
    if (n > 1) {
        values = calloc(n, sizeof(uint64_t));
        if (!values) return -1;
    }
    herr_t rc = attr ? H5Aread(obj, native_type, values) :
                       H5Dread(obj, native_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, values);
    for (size_t i = 0; rc >= 0 && i < n; ++i) {
        int64_t v;
        if (is_unsigned) {
            uint64_t u = ((uint64_t *)values)[i];
            if (u > INT64_MAX) { rc = -1; break; }
            v = (int64_t)u;
        } else v = ((int64_t *)values)[i];
        if (wide) ((int64_t *)out)[i] = v;
        else if (v < INT32_MIN || v > INT32_MAX) rc = -1;
        else ((int32_t *)out)[i] = (int32_t)v;
    }
    if (n > 1) free(values);
    return rc;
}

AIM_INTERNAL int aim_h5_h5_get_i32_attr(hid_t loc, const char *name, int32_t *out)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    herr_t st = out && aim_h5_has_one_element(aid, 1) ? aim_h5_read_integers(aid, 1, 1, 0, out) : -1;
    H5Aclose(aid);
    return st >= 0;
}

AIM_INTERNAL int aim_h5_h5_get_i64_attr(hid_t loc, const char *name, int64_t *out)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    herr_t st = out && aim_h5_has_one_element(aid, 1) ? aim_h5_read_integers(aid, 1, 1, 1, out) : -1;
    H5Aclose(aid);
    return st >= 0;
}

AIM_INTERNAL int aim_h5_h5_get_f64_attr(hid_t loc, const char *name, double *out)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    herr_t st = out && aim_h5_has_one_element(aid, 1) ? H5Aread(aid, H5T_NATIVE_DOUBLE, out) : -1;
    H5Aclose(aid);
    return st >= 0;
}

AIM_INTERNAL int aim_h5_h5_get_str_scalar(hid_t loc, const char *name, char *out, size_t cap)
{
    if (!aim_h5_h5_link_exists(loc, name)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    int ok = aim_h5_h5_get_str_from_obj(did, 0, out, cap);
    H5Dclose(did);
    return ok;
}

/* The whole string of a scalar string dataset, in memory the caller frees; NULL when it is absent or unreadable. The
 * buffer grows until the string no longer fills it, so no length is cut. */
AIM_INTERNAL char *aim_h5_h5_get_str_scalar_alloc(hid_t loc, const char *name)
{
    for (size_t cap = 256u; cap <= ((size_t)1u << 28); cap *= 4u) {
        char *s = (char *)malloc(cap);
        if (!s) return NULL;
        if (!aim_h5_h5_get_str_scalar(loc, name, s, cap)) {
            free(s);
            return NULL;
        }
        if (strlen(s) + 1u < cap) return s;
        free(s);
    }
    return NULL;
}

AIM_INTERNAL int aim_h5_h5_get_i32_scalar(hid_t loc, const char *name, int32_t *out)
{
    if (!aim_h5_h5_link_exists(loc, name)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    herr_t st = out && aim_h5_has_one_element(did, 0) ? aim_h5_read_integers(did, 0, 1, 0, out) : -1;
    H5Dclose(did);
    return st >= 0;
}

AIM_INTERNAL int aim_h5_h5_get_i64_scalar(hid_t loc, const char *name, int64_t *out)
{
    if (!aim_h5_h5_link_exists(loc, name)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    herr_t st = out && aim_h5_has_one_element(did, 0) ? aim_h5_read_integers(did, 0, 1, 1, out) : -1;
    H5Dclose(did);
    return st >= 0;
}

AIM_INTERNAL int aim_h5_h5_get_f64_scalar(hid_t loc, const char *name, double *out)
{
    if (!aim_h5_h5_link_exists(loc, name)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    herr_t st = out && aim_h5_has_one_element(did, 0) ? H5Dread(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) : -1;
    H5Dclose(did);
    return st >= 0;
}

AIM_INTERNAL int aim_h5_h5_get_dset_dims(
    hid_t loc, const char *name, int *rank_out, hsize_t dims_out[8], size_t *total_out)
{
    if (!aim_h5_h5_link_exists(loc, name)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    hid_t sid = H5Dget_space(did);
    int ok = 0;
    if (sid >= 0) {
        int nd = H5Sget_simple_extent_ndims(sid);
        hssize_t n = H5Sget_simple_extent_npoints(sid);
        if (nd >= 0 && nd <= 8 && n >= 0 && (uintmax_t)n <= SIZE_MAX &&
            (nd == 0 || !dims_out || H5Sget_simple_extent_dims(sid, dims_out, NULL) == nd)) {
            if (rank_out) *rank_out = nd;
            if (total_out) *total_out = (size_t)n;
            ok = 1;
        }
        H5Sclose(sid);
    }
    H5Dclose(did);
    return ok;
}

AIM_INTERNAL int32_t *aim_h5_h5_read_i32_all(
    hid_t loc, const char *name, int *rank_out, hsize_t dims_out[8], size_t *n_out)
{
    int rk = 0;
    hsize_t dm[8] = {0};
    size_t n = 0;
    if (!aim_h5_h5_get_dset_dims(loc, name, &rk, dm, &n)) return NULL;
    int32_t *buf = (int32_t *)calloc(n > 0 ? n : 1u, sizeof(int32_t));
    if (!buf) return NULL;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) { free(buf); return NULL; }
    herr_t st = aim_h5_read_integers(did, 0, n, 0, buf);
    H5Dclose(did);
    if (st < 0) { free(buf); return NULL; }
    if (rank_out) *rank_out = rk;
    if (dims_out) memcpy(dims_out, dm, sizeof(dm));
    if (n_out) *n_out = n;
    return buf;
}

AIM_INTERNAL int64_t *aim_h5_h5_read_i64_all(
    hid_t loc, const char *name, int *rank_out, hsize_t dims_out[8], size_t *n_out)
{
    int rank = 0;
    size_t total = 0;
    hsize_t dims[8] = {0};
    if (!aim_h5_h5_get_dset_dims(loc, name, &rank, dims, &total)) return NULL;
    if (rank_out) *rank_out = rank;
    if (dims_out) memcpy(dims_out, dims, sizeof(hsize_t) * 8);
    if (n_out) *n_out = total;
    size_t alloc_n = total ? total : 1u;
    int64_t *buf = (int64_t *)calloc(alloc_n, sizeof(int64_t));
    if (!buf) return NULL;
    if (total > 0) {
        hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
        herr_t st = (did >= 0) ? aim_h5_read_integers(did, 0, total, 1, buf) : -1;
        if (did >= 0) H5Dclose(did);
        if (st < 0) {
            free(buf);
            return NULL;
        }
    }
    return buf;
}

AIM_INTERNAL double *aim_h5_h5_read_f64_all(
    hid_t loc, const char *name, int *rank_out, hsize_t dims_out[8], size_t *n_out)
{
    int rk = 0;
    hsize_t dm[8] = {0};
    size_t n = 0;
    if (!aim_h5_h5_get_dset_dims(loc, name, &rk, dm, &n)) return NULL;
    double *buf = (double *)calloc(n > 0 ? n : 1u, sizeof(double));
    if (!buf) return NULL;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) { free(buf); return NULL; }
    herr_t st = H5Dread(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
    H5Dclose(did);
    if (st < 0) { free(buf); return NULL; }
    if (rank_out) *rank_out = rk;
    if (dims_out) memcpy(dims_out, dm, sizeof(dm));
    if (n_out) *n_out = n;
    return buf;
}

AIM_INTERNAL uint8_t *aim_h5_h5_read_u8_all(hid_t loc, const char *name, size_t *n_out)
{
    int rk = 0;
    hsize_t dm[8] = {0};
    size_t n = 0;
    if (!aim_h5_h5_get_dset_dims(loc, name, &rk, dm, &n)) return NULL;
    if (n == SIZE_MAX) return NULL;
    uint8_t *buf = (uint8_t *)calloc(n + 1u, 1u);
    if (!buf) return NULL;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) { free(buf); return NULL; }
    herr_t st = H5Dread(did, H5T_NATIVE_UINT8, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf);
    H5Dclose(did);
    if (st < 0) { free(buf); return NULL; }
    buf[n] = '\0';
    if (n_out) *n_out = n;
    return buf;
}

AIM_INTERNAL char *aim_h5_h5_read_str_arr(hid_t loc, const char *name, size_t *n_out, size_t *stride_out)
{
    if (!aim_h5_h5_link_exists(loc, name)) return NULL;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return NULL;
    hid_t sid = H5Dget_space(did);
    hid_t ftype = H5Dget_type(did);
    char *out = NULL;
    if (sid >= 0 && ftype >= 0 && H5Sget_simple_extent_ndims(sid) == 1 && H5Tget_class(ftype) == H5T_STRING) {
        hsize_t dims[1] = {0};
        H5Sget_simple_extent_dims(sid, dims, NULL);
        size_t n = (size_t)dims[0];
        if (n > 0 && (hsize_t)n == dims[0]) {
            if (H5Tis_variable_str(ftype) > 0) {
                hid_t mtype = H5Tcopy(H5T_C_S1);
                H5Tset_size(mtype, H5T_VARIABLE);
                char **vptrs = (char **)calloc(n, sizeof(char *));
                if (vptrs && H5Dread(did, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, vptrs) >= 0) {
                    size_t maxl = 1u;
                    for (size_t i = 0; i < n; ++i) {
                        if (vptrs[i]) {
                            size_t l = strlen(vptrs[i]);
                            if (l > maxl) maxl = l;
                        }
                    }
                    size_t stride = maxl + 1u;
                    out = stride ? (char *)calloc(n, stride) : NULL;
                    if (out) {
                        for (size_t i = 0; i < n; ++i) {
                            if (vptrs[i]) (void)snprintf(out + i * stride, stride, "%s", vptrs[i]);
                        }
                        *n_out = n;
                        *stride_out = stride;
                    }
                }
                if (vptrs) {
#if AIM_H5_HAS_RECLAIM
                    (void)H5Treclaim(mtype, sid, H5P_DEFAULT, vptrs);
#else
                    (void)H5Dvlen_reclaim(mtype, sid, H5P_DEFAULT, vptrs);
#endif
                    free(vptrs);
                }
                H5Tclose(mtype);
            } else {
                size_t sz = H5Tget_size(ftype);
                size_t stride = sz + 1u;
                char *raw = (char *)calloc(n, sz);
                out = stride ? (char *)calloc(n, stride) : NULL;
                if (raw && out) {
                    hid_t mtype = H5Tcopy(H5T_C_S1);
                    H5Tset_size(mtype, sz);
                    H5Tset_cset(mtype, H5Tget_cset(ftype));
                    H5Tset_strpad(mtype, H5Tget_strpad(ftype));
                    if (H5Dread(did, mtype, H5S_ALL, H5S_ALL, H5P_DEFAULT, raw) >= 0) {
                        for (size_t i = 0; i < n; ++i) {
                            memcpy(out + i * stride, raw + i * sz, sz);
                            out[i * stride + sz] = '\0';
                            size_t nl = strlen(out + i * stride);
                            while (nl > 0 && isspace((unsigned char)out[i * stride + nl - 1u])) {
                                out[i * stride + --nl] = '\0';
                            }
                        }
                        *n_out = n;
                        *stride_out = stride;
                    } else {
                        free(out);
                        out = NULL;
                    }
                    H5Tclose(mtype);
                } else {
                    free(out);
                    out = NULL;
                }
                free(raw);
            }
        }
    }
    if (ftype >= 0) H5Tclose(ftype);
    if (sid >= 0) H5Sclose(sid);
    H5Dclose(did);
    return out;
}

/* One text field of the approximation record: a 1-D string array (LSDalton) or a string scalar (BAGEL, PySCF,
 * PyBERTHA) as a table of n rows of stride bytes; NULL when the dataset is absent or unreadable. */
static char *aim_h5_approx_text(hid_t g, const char *name, size_t *n_out, size_t *stride_out)
{
    *n_out = 0;
    *stride_out = 0;
    char *table = aim_h5_h5_read_str_arr(g, name, n_out, stride_out);
    if (table) return table;
    *n_out = 0;
    *stride_out = 0;
    char one[256];
    one[0] = '\0';
    if (!aim_h5_h5_link_exists(g, name) || !aim_h5_h5_get_str_scalar(g, name, one, sizeof(one))) return NULL;
    const size_t len = strlen(one);
    table = (char *)calloc(len + 1u, 1u);
    if (!table) return NULL;
    memcpy(table, one, len);
    *n_out = 1u;
    *stride_out = len + 1u;
    return table;
}

/* Row k of a text table into a fixed field: truncated, not rejected, and without trailing blanks */
static void aim_h5_approx_copy(char *dst, size_t cap, const char *table, size_t n, size_t stride, size_t k)
{
    dst[0] = '\0';
    if (!table || k >= n || stride == 0) return;
    size_t len = strnlen(table + k * stride, stride);
    if (len >= cap) len = cap - 1u;
    memcpy(dst, table + k * stride, len);
    dst[len] = '\0';
    while (len > 0 && isspace((unsigned char)dst[len - 1u])) dst[--len] = '\0';
}

AIM_INTERNAL int aim_h5_read_two_electron_approximation_group(hid_t g_sys, aim_two_electron_approximation *out)
{
    memset(out, 0, sizeof(*out));
    for (int k = 0; k < AIM_TWO_ELECTRON_APPROX_MAX; ++k) out->robust[k] = -1;
    if (!aim_h5_h5_link_exists(g_sys, "two_electron_approximation")) return 0;
    out->n_records = 1; /* the group is the declaration, even when nothing in it can be read */
    hid_t g = aim_h5_h5_group_open_opt(g_sys, "two_electron_approximation");
    if (g < 0) return 1;
    size_t nc = 0, sc = 0, nm = 0, sm = 0, na = 0, sa = 0, nr = 0;
    char *component = aim_h5_approx_text(g, "component", &nc, &sc);
    char *method = aim_h5_approx_text(g, "method", &nm, &sm);
    char *aux = aim_h5_approx_text(g, "auxiliary_basis", &na, &sa);
    if (!aux) aux = aim_h5_approx_text(g, "aux_basis", &na, &sa);
    int64_t *robust = aim_h5_h5_link_exists(g, "robust") ? aim_h5_h5_read_i64_all(g, "robust", NULL, NULL, &nr) : NULL;
    if (!robust) nr = 0;
    int32_t stated = 0;
    (void)aim_h5_h5_get_i32_scalar(g, "n_records", &stated);
    size_t n = nm;
    if (nc > n) n = nc;
    if (na > n) n = na;
    if (nr > n) n = nr;
    if (stated > 0 && (size_t)stated > n) n = (size_t)stated;
    if (n == 0) n = 1u;
    out->n_records = n > (size_t)INT32_MAX ? INT32_MAX : (int32_t)n;
    for (size_t k = 0; k < n && k < (size_t)AIM_TWO_ELECTRON_APPROX_MAX; ++k) {
        aim_h5_approx_copy(out->component[k], sizeof(out->component[k]), component, nc, sc, k);
        aim_h5_approx_copy(out->method[k], sizeof(out->method[k]), method, nm, sm, k);
        aim_h5_approx_copy(out->auxiliary_basis[k], sizeof(out->auxiliary_basis[k]), aux, na, sa, k);
        if (robust && k < nr && robust[k] >= 0 && robust[k] <= 1) out->robust[k] = (int32_t)robust[k];
    }
    free(component);
    free(method);
    free(aux);
    free(robust);
    H5Gclose(g);
    return 1;
}

/* A text field of the definition group: whole when it fits, truncated (the field's own limit) when it does not */
static void aim_h5_xc_text(hid_t g, const char *name, char *dst, size_t cap)
{
    dst[0] = '\0';
    if (!aim_h5_h5_link_exists(g, name)) return;
    char tmp[512];
    if (!aim_h5_h5_get_str_scalar(g, name, tmp, sizeof(tmp))) return;
    tmp[sizeof(tmp) - 1u] = '\0';
    size_t len = strlen(tmp);
    if (len >= cap) len = cap - 1u;
    memcpy(dst, tmp, len);
    dst[len] = '\0';
    while (len > 0 && isspace((unsigned char)dst[len - 1u])) dst[--len] = '\0';
}

AIM_INTERNAL int aim_h5_read_xc_definition_group(hid_t g_sys, aim_ks_xc_definition *out)
{
    memset(out, 0, sizeof(*out));
    if (!aim_h5_h5_link_exists(g_sys, "xc_definition")) return 0;
    hid_t g = aim_h5_h5_group_open_opt(g_sys, "xc_definition");
    if (g < 0) return -1;
    int status = -1;
    int32_t version = -1;
    if (!aim_h5_h5_get_i32_scalar(g, "version", &version) || version < 0) goto done;
    out->version = version;
    if (version != 1) { status = 1; goto done; } /* another version is kept as its number alone */
    {
        size_t nx = 0, nid = 0, nc = 0, nn = 0, stride = 0;
        double *exx = aim_h5_h5_link_exists(g, "exact_exchange") ? aim_h5_h5_read_f64_all(g, "exact_exchange", NULL, NULL, &nx) : NULL;
        int32_t *ids = aim_h5_h5_link_exists(g, "component_libxc_id") ? aim_h5_h5_read_i32_all(g, "component_libxc_id", NULL, NULL, &nid) : NULL;
        double *coef = aim_h5_h5_link_exists(g, "component_coefficient") ? aim_h5_h5_read_f64_all(g, "component_coefficient", NULL, NULL, &nc) : NULL;
        char *names = aim_h5_h5_link_exists(g, "component_name") ? aim_h5_h5_read_str_arr(g, "component_name", &nn, &stride) : NULL;
        int32_t exch = -1, spin_ok = 0;
        char spin[32];
        aim_h5_xc_text(g, "spin_form", spin, sizeof(spin));
        if (strcmp(spin, "collinear") == 0) spin_ok = 1;
        else if (strcmp(spin, "noncollinear") == 0) { spin_ok = 1; out->noncollinear = 1; }
        const int have_exch = aim_h5_h5_get_i32_scalar(g, "exchange_in_two_electron", &exch) && (exch == 0 || exch == 1);
        if (exx && nx == 3u && ids && coef && nid == nc && nid >= 1u && nid <= (size_t)AIM_KS_MAX_COMPONENTS &&
            names && nn == nid && stride > 0 && spin_ok && have_exch) {
            out->n_components = (int32_t)nid;
            out->exchange_in_two_electron = exch;
            for (int k = 0; k < 3; ++k) out->exact_exchange[k] = exx[k];
            for (size_t k = 0; k < nid; ++k) {
                out->component_number[k] = ids[k];
                out->component_coefficient[k] = coef[k];
                size_t len = strnlen(names + k * stride, stride);
                if (len >= sizeof(out->component_name[k])) len = sizeof(out->component_name[k]) - 1u;
                memcpy(out->component_name[k], names + k * stride, len);
                out->component_name[k][len] = '\0';
                while (len > 0 && isspace((unsigned char)out->component_name[k][len - 1u])) out->component_name[k][--len] = '\0';
            }
            aim_h5_xc_text(g, "name", out->name, sizeof(out->name));
            aim_h5_xc_text(g, "evaluator", out->evaluator, sizeof(out->evaluator));
            aim_h5_xc_text(g, "quadrature", out->quadrature, sizeof(out->quadrature));
            aim_h5_xc_text(g, "unknown_keys", out->unknown_keys, sizeof(out->unknown_keys));
            status = out->evaluator[0] ? 1 : -1;
        }
        free(exx); free(ids); free(coef); free(names);
    }
done:
    H5Gclose(g);
    if (status < 0) memset(out, 0, sizeof(*out));
    return status;
}

/* -------------------------------------------------------------------------
 * Multi-Molecule Project Management & Unified Mol-Root Resolution
 * ------------------------------------------------------------------------- */

int32_t aim_is_h5_file(const char *path)
{
    if (!aim_h5_file_has_magic(path)) return 0;
    char *fpath = NULL, *mid = NULL;
    if (aim_h5_split_path_target(path, &fpath, &mid) != AIM_OK || !fpath) {
        free(fpath); free(mid);
        return 0;
    }
    aim_h5_io_lock();
    H5E_auto2_t old_func; void *old_client;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    int is_aim = 0;
    if (fid >= 0) {
        char fmt[64];
        if (aim_h5_h5_get_str_attr(fid, "format", fmt, sizeof(fmt)) &&
            aim_h5_format_attr_ok(fmt)) {
            if (!mid || (strcmp(mid, "default") == 0 && aim_h5_is_root_single_mol_nolock(fid))) {
                is_aim = 1;
            } else if (aim_h5_h5_link_exists(fid, "molecules")) {
                hid_t gm = aim_h5_h5_group_open_opt(fid, "molecules");
                if (gm >= 0) {
                    is_aim = aim_h5_h5_link_exists(gm, mid) ? 1 : 0;
                    H5Gclose(gm);
                }
            }
        }
        H5Fclose(fid);
    }
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    free(fpath);
    free(mid);
    return is_aim;
}

AIM_INTERNAL int32_t aim_h5_is_root_single_mol_nolock(hid_t fid)
{
    return aim_h5_h5_link_exists(fid, "geometry") || aim_h5_h5_link_exists(fid, "multicomponent");
}

AIM_INTERNAL int32_t aim_h5_init_project_root_nolock(hid_t fid, const char *title_opt)
{
    const char *lv = aim_h5_libver_tag(g_aim_h5_libver_low);
    int ok = aim_h5_h5_replace_str_attr(fid, "format", "aim_h5") &&
             aim_h5_h5_replace_str_attr(fid, "format_name", "AIM HDF5") &&
             aim_h5_h5_replace_str_attr(fid, "format_version", "1.0.0") &&
             aim_h5_h5_replace_str_attr(fid, "container_kind", "project") &&
             aim_h5_h5_replace_str_attr(fid, "units", "hartree_atomic_units") &&
             aim_h5_h5_replace_i32_attr(fid, "index_base", 0) &&
             aim_h5_h5_replace_str_attr(fid, "producer", "libaim") &&
             aim_h5_h5_replace_str_attr(fid, "hdf5_libver", lv) &&
             aim_h5_h5_replace_str_attr(fid, "hdf5_libver_high", aim_h5_libver_tag(g_aim_h5_libver_high));
    if (!ok) return AIM_ERR_IO;
    hid_t gp = aim_h5_h5_ensure_group(fid, "project");
    hid_t gm = aim_h5_h5_ensure_group(fid, "molecules");
    if (gp < 0 || gm < 0) {
        if (gp >= 0) H5Gclose(gp);
        if (gm >= 0) H5Gclose(gm);
        return AIM_ERR_IO;
    }
    ok = aim_h5_h5_replace_str_attr(gp, "title", title_opt ? title_opt : "") &&
         aim_h5_h5_replace_str_attr(gp, "active_molecule", "") &&
         aim_h5_h5_replace_i32_attr(gp, "molecule_count", 0);
    H5Gclose(gp);
    H5Gclose(gm);
    return ok ? AIM_OK : AIM_ERR_IO;
}

AIM_INTERNAL int32_t aim_h5_list_molecules_nolock(hid_t fid, char ***ids_out, int32_t *count_out)
{
    *ids_out = NULL;
    *count_out = 0;
    if (aim_h5_is_root_single_mol_nolock(fid)) {
        char **ids = (char **)calloc(1, sizeof(char *));
        if (!ids) return AIM_ERR_NOMEM;
        ids[0] = (char *)malloc(8);
        if (!ids[0]) { free(ids); return AIM_ERR_NOMEM; }
        memcpy(ids[0], "default", 8);
        *ids_out = ids;
        *count_out = 1;
        return AIM_OK;
    }
    hid_t gm = aim_h5_h5_group_open_opt(fid, "molecules");
    if (gm < 0) return AIM_OK;
    H5G_info_t ginfo;
    memset(&ginfo, 0, sizeof(ginfo));
    if (H5Gget_info(gm, &ginfo) < 0) {
        H5Gclose(gm);
        return AIM_ERR_IO;
    }
    if (ginfo.nlinks == 0) {
        H5Gclose(gm);
        return AIM_OK;
    }
    H5_index_t idx_type = H5_INDEX_CRT_ORDER;
    hid_t gcpl = H5Gget_create_plist(gm);
    if (gcpl >= 0) {
        unsigned crt_flags = 0;
        if (H5Pget_link_creation_order(gcpl, &crt_flags) < 0 ||
            !(crt_flags & H5P_CRT_ORDER_INDEXED)) {
            idx_type = H5_INDEX_NAME;
        }
        H5Pclose(gcpl);
    }
    hsize_t n = ginfo.nlinks;
    if (n > INT32_MAX || n > SIZE_MAX / sizeof(char *)) {
        H5Gclose(gm);
        return AIM_ERR_RANGE;
    }
    char **ids = (char **)calloc((size_t)n, sizeof(char *));
    if (!ids) { H5Gclose(gm); return AIM_ERR_NOMEM; }
    int32_t cnt = 0;
    for (hsize_t i = 0; i < n; ++i) {
        ssize_t need = H5Lget_name_by_idx(gm, ".", idx_type, H5_ITER_INC, i, NULL, 0, H5P_DEFAULT);
        if (need < 0 && idx_type == H5_INDEX_CRT_ORDER) {
            idx_type = H5_INDEX_NAME;
            need = H5Lget_name_by_idx(gm, ".", idx_type, H5_ITER_INC, i, NULL, 0, H5P_DEFAULT);
        }
        if (need <= 0) continue;
        char *buf = (char *)malloc((size_t)need + 1u);
        if (!buf) {
            aim_h5_free_molecule_list(ids, cnt);
            H5Gclose(gm);
            return AIM_ERR_NOMEM;
        }
        if (H5Lget_name_by_idx(gm, ".", idx_type, H5_ITER_INC, i, buf, (size_t)need + 1u, H5P_DEFAULT) != need) {
            free(buf);
            aim_h5_free_molecule_list(ids, cnt);
            H5Gclose(gm);
            return AIM_ERR_IO;
        }
        hid_t obj = H5Oopen(gm, buf, H5P_DEFAULT);
        if (obj >= 0 && H5Iget_type(obj) == H5I_GROUP) ids[cnt++] = buf;
        else free(buf);
        if (obj >= 0) H5Oclose(obj);
    }
    H5Gclose(gm);
    *ids_out = ids;
    *count_out = cnt;
    return AIM_OK;
}

AIM_INTERNAL void aim_h5_free_molecule_list(char **ids, int32_t count)
{
    if (!ids) return;
    for (int32_t i = 0; i < count; ++i) free(ids[i]);
    free(ids);
}

AIM_INTERNAL hid_t aim_h5_open_mol_root_ro_nolock(
    hid_t fid, const char *mol_id_opt, int *close_mol_out, int32_t *status_out)
{
    *close_mol_out = 0;
    if (mol_id_opt && *mol_id_opt) {
        if (strcmp(mol_id_opt, "default") == 0 && aim_h5_is_root_single_mol_nolock(fid)) return fid;
        if (aim_h5_h5_link_exists(fid, "molecules")) {
            hid_t gm = aim_h5_h5_group_open_opt(fid, "molecules");
            if (gm < 0) {
                if (status_out) *status_out = AIM_ERR_IO;
                return -1;
            }
            hid_t mol = aim_h5_h5_group_open_opt(gm, mol_id_opt);
            H5Gclose(gm);
            if (mol < 0) {
                if (status_out) *status_out = AIM_ERR_PARSE;
                return -1;
            }
            *close_mol_out = 1;
            return mol;
        }
        if (status_out) *status_out = AIM_ERR_PARSE;
        return -1;
    }
    if (aim_h5_is_root_single_mol_nolock(fid)) {
        return fid;
    }
    if (aim_h5_h5_link_exists(fid, "molecules")) {
        char active[256] = {0};
        hid_t gp = aim_h5_h5_group_open_opt(fid, "project");
        if (gp >= 0) {
            (void)aim_h5_h5_get_str_attr(gp, "active_molecule", active, sizeof(active));
            H5Gclose(gp);
        }
        hid_t gm = aim_h5_h5_group_open_opt(fid, "molecules");
        if (gm >= 0 && active[0] && aim_h5_h5_link_exists(gm, active)) {
            hid_t mol = aim_h5_h5_group_open_opt(gm, active);
            H5Gclose(gm);
            if (mol >= 0) { *close_mol_out = 1; return mol; }
        }
        if (gm >= 0) H5Gclose(gm);
        char **ids = NULL;
        int32_t cnt = 0;
        if (aim_h5_list_molecules_nolock(fid, &ids, &cnt) == AIM_OK && cnt > 0) {
            gm = aim_h5_h5_group_open_opt(fid, "molecules");
            hid_t mol = (gm >= 0) ? aim_h5_h5_group_open_opt(gm, ids[0]) : -1;
            if (gm >= 0) H5Gclose(gm);
            aim_h5_free_molecule_list(ids, cnt);
            if (mol >= 0) { *close_mol_out = 1; return mol; }
        } else {
            aim_h5_free_molecule_list(ids, cnt);
        }
    }
    if (status_out) *status_out = AIM_ERR_PARSE;
    return -1;
}

AIM_INTERNAL int32_t aim_h5_validate_exact_state_path(const char *path)
{
    if (!path || !*path) return AIM_ERR_ARG;

    char *fpath = NULL, *mid = NULL;
    int32_t rc = aim_h5_split_path_target(path, &fpath, &mid);
    if (rc != AIM_OK) {
        free(fpath);
        free(mid);
        return rc;
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func;
    void *old_client;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = fapl >= 0 ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    free(fpath);

    if (fid < 0) {
        rc = AIM_ERR_IO;
    } else {
        char fmt[64] = {0};
        if (!aim_h5_h5_get_str_attr(fid, "format", fmt, sizeof(fmt)) || !aim_h5_format_attr_ok(fmt)) {
            rc = AIM_ERR_PARSE;
        } else if (!mid) {
            /* A project container has an implicit active/first-molecule fallback in the general reader.
             * Exact-state loading requires an explicit molecule ID before using that reader. */
            rc = aim_h5_is_root_single_mol_nolock(fid) && !aim_h5_h5_link_exists(fid, "molecules")
                ? AIM_OK : AIM_ERR_UNSUPPORTED;
        } else {
            int close_mol = 0;
            int32_t resolve_status = AIM_OK;
            hid_t mol = aim_h5_open_mol_root_ro_nolock(fid, mid, &close_mol, &resolve_status);
            if (mol < 0) rc = resolve_status != AIM_OK ? resolve_status : AIM_ERR_PARSE;
            else {
                if (close_mol && mol != fid) H5Gclose(mol);
                rc = AIM_OK;
            }
        }
        H5Fclose(fid);
    }

    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    free(mid);
    return rc;
}

AIM_INTERNAL hid_t aim_h5_open_mol_subgroup_ro_locked(
    const char *h5_spec, const char *subgroup,
    hid_t *fid_out, hid_t *mol_out, int *close_mol_out, int32_t *status_out)
{
    if (fid_out) *fid_out = -1;
    if (mol_out) *mol_out = -1;
    if (close_mol_out) *close_mol_out = 0;
    char *fpath = NULL, *mid = NULL;
    int32_t rc = aim_h5_split_path_target(h5_spec, &fpath, &mid);
    if (rc != AIM_OK) {
        free(fpath); free(mid);
        if (status_out) *status_out = rc;
        return -1;
    }
    if (!aim_h5_file_has_magic(fpath)) {
        free(fpath); free(mid);
        if (status_out) *status_out = AIM_ERR_IO;
        return -1;
    }
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    free(fpath);
    if (fid < 0) {
        free(mid);
        if (status_out) *status_out = AIM_ERR_IO;
        return -1;
    }
    char fmt[64] = {0};
    if (!aim_h5_h5_get_str_attr(fid, "format", fmt, sizeof(fmt)) || !aim_h5_format_attr_ok(fmt)) {
        H5Fclose(fid);
        free(mid);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return -1;
    }
    int close_mol = 0;
    hid_t mol = aim_h5_open_mol_root_ro_nolock(fid, mid, &close_mol, status_out);
    free(mid);
    if (mol < 0) {
        H5Fclose(fid);
        return -1;
    }
    hid_t sub = aim_h5_h5_group_open_opt(mol, subgroup);
    if (sub < 0) {
        if (close_mol) H5Gclose(mol);
        H5Fclose(fid);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return -1;
    }
    if (fid_out) *fid_out = fid;
    if (mol_out) *mol_out = mol;
    if (close_mol_out) *close_mol_out = close_mol;
    return sub;
}

AIM_INTERNAL hid_t aim_h5_open_mol_subgroup_rw_locked(
    const char *h5_spec, const char *subgroup,
    hid_t *fid_out, hid_t *mol_out, int *close_mol_out, int32_t *status_out)
{
    if (fid_out) *fid_out = -1;
    if (mol_out) *mol_out = -1;
    if (close_mol_out) *close_mol_out = 0;
    char *fpath = NULL, *mid = NULL;
    int32_t rc = aim_h5_split_path_target(h5_spec, &fpath, &mid);
    if (rc != AIM_OK) {
        free(fpath); free(mid);
        if (status_out) *status_out = rc;
        return -1;
    }
    if (!aim_h5_file_has_magic(fpath)) {
        free(fpath); free(mid);
        if (status_out) *status_out = AIM_ERR_IO;
        return -1;
    }
    hid_t fapl = aim_h5_make_fapl(1);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDWR, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    free(fpath);
    if (fid < 0) {
        free(mid);
        if (status_out) *status_out = AIM_ERR_IO;
        return -1;
    }
    char fmt[64] = {0};
    if (!aim_h5_h5_get_str_attr(fid, "format", fmt, sizeof(fmt)) || !aim_h5_format_attr_ok(fmt)) {
        H5Fclose(fid);
        free(mid);
        if (status_out) *status_out = AIM_ERR_PARSE;
        return -1;
    }
    int close_mol = 0;
    hid_t mol = aim_h5_open_mol_root_ro_nolock(fid, mid, &close_mol, status_out);
    free(mid);
    if (mol < 0) {
        H5Fclose(fid);
        return -1;
    }
    hid_t sub = aim_h5_h5_ensure_group(mol, subgroup);
    if (sub < 0) {
        if (close_mol) H5Gclose(mol);
        H5Fclose(fid);
        if (status_out) *status_out = AIM_ERR_IO;
        return -1;
    }
    if (fid_out) *fid_out = fid;
    if (mol_out) *mol_out = mol;
    if (close_mol_out) *close_mol_out = close_mol;
    return sub;
}

AIM_INTERNAL void aim_h5_close_mol_handles(
    hid_t fid, hid_t mol, int close_mol, hid_t sub)
{
    if (sub >= 0) H5Gclose(sub);
    if (close_mol && mol >= 0 && mol != fid) H5Gclose(mol);
    if (fid >= 0) H5Fclose(fid);
}

/* ---------------------------------------------------------------------------------------------------------------
 * The status of the AOM-derived outputs (AIM_AOM_STATUS: approximate, no error estimate in 0.0.2)
 *
 * Whatever writes a dataset that is built from the atomic overlap matrices labels it with the string attribute "status"
 * (and "quantity_group"); aim_h5_read_aom_status lists the quantity groups that a file holds, for the command line and
 * the JSON. The table is the list of those datasets.
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct aim_h5_aom_item {
    int         under_mol; /* 0: below /aim, 1: below the molecule group */
    const char *path;      /* the group or dataset */
    const char *group;     /* its quantity group */
    int         need;      /* 0: it exists; 1: it holds a finite value (NaN where the AOM was not computed); 2: it exists and
                            * bie/4c_lambda_loc holds a finite value (the matrix is zero where the AOM was not asked for) */
} aim_h5_aom_item;

static const aim_h5_aom_item aim_h5_aom_items[] = {
    {0, "localization/aom",                  "aom_matrices",       0},
    {1, "integrals/atomic_overlap",          "aom_matrices",       0},
    {0, "localization/lambda",               "localization",       0},
    {0, "localization/percent_loc",          "localization",       0},
    {0, "localization/variance",             "localization",       0},
    {0, "localization/quadrupole_traceless", "localization",       0},
    {0, "localization/deloc_total",          "delocalization",     0},
    {0, "localization/delta",                "delocalization",     0},
    {0, "localization/vxc_pair",             "xc_pairs",           0},
    {0, "aromaticity",                       "aromaticity",        0},
    {0, "basins/lambda_loc",                 "basin_lambda",       1},
    {0, "bie/4c_lambda_loc",                 "four_component_aom", 1},
    {0, "bie/4c_delta_ab",                   "four_component_aom", 2}
};

static int aim_h5_aom_has_finite(hid_t base, const char *path)
{
    size_t n = 0;
    double *v = aim_h5_h5_read_f64_all(base, path, NULL, NULL, &n);
    int any = 0;
    for (size_t i = 0; v && i < n && !any; ++i) any = isfinite(v[i]);
    free(v);
    return any;
}

/* the path of an item as it is spelled in this file (bie is iqa in a file written before 0.0.2), or 0 when it is not there */
static int aim_h5_aom_resolve(hid_t g_aim, hid_t mol, const aim_h5_aom_item *it, hid_t *base_out, char *path, size_t cap)
{
    const hid_t base = it->under_mol ? mol : g_aim;
    if (base < 0 || strlen(it->path) + 1u > cap) return 0;
    memcpy(path, it->path, strlen(it->path) + 1u);
    if (strncmp(path, "bie/", 4) == 0 && H5Lexists(base, "bie", H5P_DEFAULT) <= 0 && H5Lexists(base, "iqa", H5P_DEFAULT) > 0) {
        path[0] = 'i'; path[1] = 'q'; path[2] = 'a';
    }
    if (H5Lexists(base, path, H5P_DEFAULT) <= 0) return 0;
    if (it->need == 1 && !aim_h5_aom_has_finite(base, path)) return 0;
    if (it->need == 2) {
        char lam[64];
        snprintf(lam, sizeof(lam), "%.3s/4c_lambda_loc", path);
        if (H5Lexists(base, lam, H5P_DEFAULT) <= 0 || !aim_h5_aom_has_finite(base, lam)) return 0;
    }
    *base_out = base;
    return 1;
}

AIM_INTERNAL void aim_h5_label_aom_outputs(hid_t g_aim, hid_t mol)
{
    for (size_t i = 0; i < sizeof(aim_h5_aom_items) / sizeof(aim_h5_aom_items[0]); ++i) {
        const aim_h5_aom_item *it = &aim_h5_aom_items[i];
        hid_t base = -1;
        char path[96];
        if (!aim_h5_aom_resolve(g_aim, mol, it, &base, path, sizeof(path))) continue;
        hid_t o = H5Oopen(base, path, H5P_DEFAULT);
        if (o < 0) continue;
        (void)aim_h5_h5_replace_str_attr(o, "status", AIM_AOM_STATUS);
        (void)aim_h5_h5_replace_str_attr(o, "quantity_group", it->group);
        H5Oclose(o);
    }
}

int32_t aim_h5_read_aom_status(
    const char *h5_path, int32_t max_groups, aim_h5_aom_status_group *groups_out, int32_t *n_groups_out)
{
    if (!h5_path || !*h5_path || !n_groups_out || max_groups < 0 || (max_groups > 0 && !groups_out)) return AIM_ERR_ARG;
    *n_groups_out = 0;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t orc = AIM_OK;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &orc);
    hid_t g_sub = g_aim;
    if (g_aim < 0 && orc != AIM_ERR_IO) { /* no /aim: the integrals may still hold an AOM */
        orc = AIM_OK;
        g_sub = aim_h5_open_mol_subgroup_ro_locked(h5_path, "integrals", &fid, &mol, &close_mol, &orc);
    }
    int32_t rc = AIM_OK;
    if (g_sub < 0) {
        rc = (orc == AIM_ERR_IO) ? AIM_ERR_IO : AIM_OK; /* a container without these groups has no AOM-derived output */
    } else {
        int32_t n = 0;
        const char *seen[AIM_H5_AOM_STATUS_MAX];
        for (size_t i = 0; i < sizeof(aim_h5_aom_items) / sizeof(aim_h5_aom_items[0]); ++i) {
            const aim_h5_aom_item *it = &aim_h5_aom_items[i];
            hid_t base = -1;
            char path[96];
            if (!aim_h5_aom_resolve(g_aim, mol, it, &base, path, sizeof(path))) continue;
            int32_t k = 0;
            while (k < n && strcmp(seen[k], it->group) != 0) ++k;
            if (k == n) {            /* a group not seen yet: counted whether or not there is room to store it */
                if (n >= AIM_H5_AOM_STATUS_MAX) continue;
                seen[n++] = it->group;
                if (k < max_groups) {
                    aim_h5_aom_status_group *g = &groups_out[k];
                    memset(g, 0, sizeof(*g));
                    snprintf(g->name, sizeof(g->name), "%s", it->group);
                    snprintf(g->status, sizeof(g->status), "%s", AIM_AOM_STATUS);
                }
            }
            if (k >= max_groups) continue;
            aim_h5_aom_status_group *g = &groups_out[k];
            hid_t o = H5Oopen(base, path, H5P_DEFAULT);
            if (o >= 0) {
                char st[sizeof(g->status)];
                if (!g->recorded && aim_h5_h5_get_str_attr(o, "status", st, sizeof(st))) {
                    memcpy(g->status, st, sizeof(st));
                    g->recorded = 1;
                }
                H5Oclose(o);
            }
            const size_t used = strlen(g->datasets);
            const char *pre = it->under_mol ? "" : "aim/";
            snprintf(g->datasets + used, sizeof(g->datasets) - used, "%s%s%s", used ? "," : "", pre, path);
        }
        *n_groups_out = n;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_sub);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_project_create(const char *h5_path, const char *project_title)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    char *fpath = NULL, *mid = NULL;
    int32_t src = aim_h5_split_path_target(h5_path, &fpath, &mid);
    free(mid);
    if (src != AIM_OK) { free(fpath); return src; }

    if (aim_h5_file_has_magic(fpath) && !aim_is_h5_file(fpath)) {
        free(fpath);
        return AIM_ERR_UNSUPPORTED;
    }

    aim_h5_io_lock();
    H5E_auto2_t old_f; void *old_c;
    aim_h5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fcpl = aim_h5_make_fcpl();
    hid_t fapl = aim_h5_make_fapl(1);
    hid_t fid = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(fpath, H5F_ACC_TRUNC, fcpl, fapl) : -1;
    if (fcpl >= 0) H5Pclose(fcpl);
    if (fapl >= 0) H5Pclose(fapl);
    int32_t rc = (fid >= 0) ? aim_h5_init_project_root_nolock(fid, project_title) : AIM_ERR_IO;
    if (fid >= 0) H5Fclose(fid);
    aim_h5_silence_h5_errors_end(old_f, old_c);
    aim_h5_io_unlock();
    free(fpath);
    return rc;
}

int32_t aim_h5_molecule_count(const char *h5_path, int32_t *count_out)
{
    if (!h5_path || !*h5_path || !count_out) return AIM_ERR_ARG;
    *count_out = 0;
    char *fpath = NULL, *mid = NULL;
    int32_t src = aim_h5_split_path_target(h5_path, &fpath, &mid);
    free(mid);
    if (src != AIM_OK) { free(fpath); return src; }
    if (!aim_h5_file_has_magic(fpath)) { free(fpath); return AIM_ERR_IO; }

    aim_h5_io_lock();
    H5E_auto2_t old_f; void *old_c;
    aim_h5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    int32_t rc = AIM_ERR_IO;
    if (fid >= 0) {
        char fmt[64] = {0};
        if (!aim_h5_h5_get_str_attr(fid, "format", fmt, sizeof(fmt)) || !aim_h5_format_attr_ok(fmt)) {
            rc = AIM_ERR_PARSE;
        } else {
            char **ids = NULL;
            int32_t cnt = 0;
            rc = aim_h5_list_molecules_nolock(fid, &ids, &cnt);
            if (rc == AIM_OK) *count_out = cnt;
            aim_h5_free_molecule_list(ids, cnt);
        }
        H5Fclose(fid);
    }
    aim_h5_silence_h5_errors_end(old_f, old_c);
    aim_h5_io_unlock();
    free(fpath);
    return rc;
}

int32_t aim_h5_molecule_id(
    const char *h5_path, int32_t mol_index, int32_t id_capacity, char *mol_id_out)
{
    if (!h5_path || !*h5_path || mol_index < 0 || id_capacity < 1 || !mol_id_out) return AIM_ERR_ARG;
    mol_id_out[0] = '\0';
    char *fpath = NULL, *mid = NULL;
    int32_t src = aim_h5_split_path_target(h5_path, &fpath, &mid);
    free(mid);
    if (src != AIM_OK) { free(fpath); return src; }
    if (!aim_h5_file_has_magic(fpath)) { free(fpath); return AIM_ERR_IO; }

    aim_h5_io_lock();
    H5E_auto2_t old_f; void *old_c;
    aim_h5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    int32_t rc = AIM_ERR_IO;
    if (fid >= 0) {
        char **ids = NULL;
        int32_t cnt = 0;
        rc = aim_h5_list_molecules_nolock(fid, &ids, &cnt);
        if (rc == AIM_OK) {
            if (mol_index >= cnt) {
                rc = AIM_ERR_RANGE;
            } else {
                size_t len = strlen(ids[mol_index]);
                if (len + 1u > (size_t)id_capacity) {
                    rc = AIM_ERR_RANGE;
                } else {
                    memcpy(mol_id_out, ids[mol_index], len + 1u);
                }
            }
        }
        aim_h5_free_molecule_list(ids, cnt);
        H5Fclose(fid);
    }
    aim_h5_silence_h5_errors_end(old_f, old_c);
    aim_h5_io_unlock();
    free(fpath);
    return rc;
}

int32_t aim_h5_set_active_molecule(const char *h5_path, const char *mol_id)
{
    if (!h5_path || !*h5_path || !aim_h5_valid_mol_id(mol_id)) return AIM_ERR_ARG;
    char *fpath = NULL, *mid = NULL;
    int32_t src = aim_h5_split_path_target(h5_path, &fpath, &mid);
    free(mid);
    if (src != AIM_OK) { free(fpath); return src; }
    if (!aim_h5_file_has_magic(fpath)) { free(fpath); return AIM_ERR_IO; }

    aim_h5_io_lock();
    H5E_auto2_t old_f; void *old_c;
    aim_h5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fapl = aim_h5_make_fapl(1);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDWR, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    int32_t rc = AIM_ERR_IO;
    if (fid >= 0) {
        hid_t gm = aim_h5_h5_group_open_opt(fid, "molecules");
        if (gm >= 0 && aim_h5_h5_link_exists(gm, mol_id)) {
            hid_t gp = aim_h5_h5_ensure_group(fid, "project");
            rc = (gp >= 0 && aim_h5_h5_replace_str_attr(gp, "active_molecule", mol_id)) ? AIM_OK : AIM_ERR_IO;
            if (gp >= 0) H5Gclose(gp);
        } else {
            rc = AIM_ERR_PARSE;
        }
        if (gm >= 0) H5Gclose(gm);
        H5Fclose(fid);
    }
    aim_h5_silence_h5_errors_end(old_f, old_c);
    aim_h5_io_unlock();
    free(fpath);
    return rc;
}

int32_t aim_h5_get_active_molecule(
    const char *h5_path, int32_t id_capacity, char *mol_id_out)
{
    if (!h5_path || !*h5_path || id_capacity < 1 || !mol_id_out) return AIM_ERR_ARG;
    mol_id_out[0] = '\0';
    char *fpath = NULL, *mid = NULL;
    int32_t src = aim_h5_split_path_target(h5_path, &fpath, &mid);
    free(mid);
    if (src != AIM_OK) { free(fpath); return src; }
    if (!aim_h5_file_has_magic(fpath)) { free(fpath); return AIM_ERR_IO; }

    aim_h5_io_lock();
    H5E_auto2_t old_f; void *old_c;
    aim_h5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fapl = aim_h5_make_fapl(0);
    hid_t fid = (fapl >= 0) ? H5Fopen(fpath, H5F_ACC_RDONLY, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    int32_t rc = AIM_ERR_IO;
    if (fid >= 0) {
        if (aim_h5_is_root_single_mol_nolock(fid)) {
            if ((size_t)id_capacity < 8u) rc = AIM_ERR_RANGE;
            else { memcpy(mol_id_out, "default", 8); rc = AIM_OK; }
        } else {
            char active[256] = {0};
            hid_t gp = aim_h5_h5_group_open_opt(fid, "project");
            if (gp >= 0) {
                (void)aim_h5_h5_get_str_attr(gp, "active_molecule", active, sizeof(active));
                H5Gclose(gp);
            }
            if (!active[0]) {
                char **ids = NULL;
                int32_t cnt = 0;
                if (aim_h5_list_molecules_nolock(fid, &ids, &cnt) == AIM_OK && cnt > 0) {
                    (void)snprintf(active, sizeof(active), "%s", ids[0]);
                }
                aim_h5_free_molecule_list(ids, cnt);
            }
            if (!active[0]) {
                rc = AIM_ERR_PARSE;
            } else if (strlen(active) + 1u > (size_t)id_capacity) {
                rc = AIM_ERR_RANGE;
            } else {
                memcpy(mol_id_out, active, strlen(active) + 1u);
                rc = AIM_OK;
            }
        }
        H5Fclose(fid);
    }
    aim_h5_silence_h5_errors_end(old_f, old_c);
    aim_h5_io_unlock();
    free(fpath);
    return rc;
}

/* -------------------------------------------------------------------------
 * Shared /fields & /rdm Scalar Extension Writer
 * ------------------------------------------------------------------------- */

AIM_INTERNAL const char *aim_h5_envelope_name(int32_t env)
{
    switch (env) {
    case AIM_EM_ENV_STATIC:      return "STATIC";
    case AIM_EM_ENV_CW:          return "CW";
    case AIM_EM_ENV_GAUSSIAN:    return "GAUSSIAN";
    case AIM_EM_ENV_SIN2:        return "SIN2";
    case AIM_EM_ENV_TRAPEZOIDAL: return "TRAPEZOIDAL";
    default:                       return "STATIC";
    }
}

AIM_INTERNAL int32_t aim_h5_parse_envelope_name(const char *s)
{
    if (!s) return AIM_EM_ENV_STATIC;
    if (strcmp(s, "CW") == 0) return AIM_EM_ENV_CW;
    if (strcmp(s, "GAUSSIAN") == 0) return AIM_EM_ENV_GAUSSIAN;
    if (strcmp(s, "SIN2") == 0) return AIM_EM_ENV_SIN2;
    if (strcmp(s, "TRAPEZOIDAL") == 0) return AIM_EM_ENV_TRAPEZOIDAL;
    return AIM_EM_ENV_STATIC;
}

AIM_INTERNAL int aim_h5_write_wfn_fields(hid_t gf, const aim_wfn *wfn)
{
    if (!wfn) return 1;
    hsize_t d3[1] = {3};
    if (!aim_h5_h5_put_i32_scalar(gf, "has_ext_field_frame", wfn->has_ext_field_frame ? 1 : 0)) return 0;
    if (!aim_h5_h5_put_f64_arr(gf, "ext_efield_au", 1, d3, wfn->ext_efield)) return 0;
    if (!aim_h5_h5_put_f64_arr(gf, "ext_bfield_au", 1, d3, wfn->ext_bfield)) return 0;
    if (wfn->em_has_gauge_origin) {
        if (!aim_h5_h5_put_f64_arr(gf, "gauge_origin_bohr", 1, d3, wfn->em_gauge_origin)) return 0;
    }
    if (wfn->em_has_vec_potential) {
        if (!aim_h5_h5_put_f64_arr(gf, "vector_potential_au", 1, d3, wfn->em_vec_potential)) return 0;
    }
    if (!aim_h5_h5_put_i32_scalar(gf, "london_giao", wfn->em_london_giao ? 1 : 0)) return 0;
    if (wfn->has_ext_field_frame || wfn->em_time_step_index != 0 || wfn->em_time_au != 0.0) {
        if (!aim_h5_h5_put_f64_scalar(gf, "time_au", wfn->em_time_au)) return 0;
        if (!aim_h5_h5_put_i32_scalar(gf, "time_step_index", wfn->em_time_step_index)) return 0;
    }
    if (wfn->em_n_pulse_modes > 0 && wfn->em_pulse_modes) {
        hid_t gp = aim_h5_h5_group_create(gf, "pulse_modes");
        if (gp < 0) return 0;
        int32_t m = wfn->em_n_pulse_modes;
        size_t um = (size_t)m;
        int32_t *env = (int32_t *)calloc(um, sizeof(int32_t));
        double *p5 = (double *)calloc(um * 5u, sizeof(double));
        double *ere = (double *)calloc(um * 3u, sizeof(double));
        double *eim = (double *)calloc(um * 3u, sizeof(double));
        double *bre = (double *)calloc(um * 3u, sizeof(double));
        double *bim = (double *)calloc(um * 3u, sizeof(double));
        double *are = (double *)calloc(um * 3u, sizeof(double));
        double *aim = (double *)calloc(um * 3u, sizeof(double));
        int ok = env && p5 && ere && eim && bre && bim && are && aim;
        if (ok) {
            for (int32_t i = 0; i < m; ++i) {
                const aim_em_pulse_mode *pm = &wfn->em_pulse_modes[i];
                env[i] = pm->envelope;
                p5[5 * i + 0] = pm->omega_au;
                p5[5 * i + 1] = pm->damping_au;
                p5[5 * i + 2] = pm->t0_au;
                p5[5 * i + 3] = pm->duration_au;
                p5[5 * i + 4] = pm->phase_rad;
                memcpy(ere + 3 * i, pm->e_re, 3u * sizeof(double));
                memcpy(eim + 3 * i, pm->e_im, 3u * sizeof(double));
                memcpy(bre + 3 * i, pm->b_re, 3u * sizeof(double));
                memcpy(bim + 3 * i, pm->b_im, 3u * sizeof(double));
                memcpy(are + 3 * i, pm->a_re, 3u * sizeof(double));
                memcpy(aim + 3 * i, pm->a_im, 3u * sizeof(double));
            }
            hsize_t dm1[1] = {(hsize_t)m};
            hsize_t dm5[2] = {(hsize_t)m, 5};
            hsize_t dm3[2] = {(hsize_t)m, 3};
            ok = aim_h5_h5_put_i32_scalar(gp, "mode_count", m) &&
                 aim_h5_h5_put_i32_arr(gp, "envelope", 1, dm1, env) &&
                 aim_h5_h5_put_f64_arr(gp, "params", 2, dm5, p5) &&
                 aim_h5_h5_put_f64_arr(gp, "e_re", 2, dm3, ere) &&
                 aim_h5_h5_put_f64_arr(gp, "e_im", 2, dm3, eim) &&
                 aim_h5_h5_put_f64_arr(gp, "b_re", 2, dm3, bre) &&
                 aim_h5_h5_put_f64_arr(gp, "b_im", 2, dm3, bim) &&
                 aim_h5_h5_put_f64_arr(gp, "a_re", 2, dm3, are) &&
                 aim_h5_h5_put_f64_arr(gp, "a_im", 2, dm3, aim);
        }
        free(env); free(p5); free(ere); free(eim); free(bre); free(bim); free(are); free(aim);
        H5Gclose(gp);
        if (!ok) return 0;
    }
    for (int k = 0; k < 2; ++k) {
        int32_t cnt = (k == 0) ? wfn->n_freq1 : wfn->n_freq2;
        const aim_freq_rdm_block *blks = (const aim_freq_rdm_block *)((k == 0) ? wfn->freq1_blocks : wfn->freq2_blocks);
        if (cnt > 0 && blks) {
            hid_t gr = aim_h5_h5_group_create(gf, (k == 0) ? "freq_response_1rdm" : "freq_response_2rdm");
            if (gr < 0) return 0;
            int ok = aim_h5_h5_put_i32_scalar(gr, "block_count", cnt);
            for (int32_t b = 0; ok && b < cnt; ++b) {
                char bname[32];
                (void)snprintf(bname, sizeof(bname), "block_%d", (int)b);
                hid_t gb = aim_h5_h5_group_create(gr, bname);
                if (gb < 0) { ok = 0; break; }
                size_t d = (size_t)blks[b].dim;
                size_t nvals = (k == 0) ? (d * d) : (d * d * d * d);
                hsize_t dv[1] = {(hsize_t)nvals};
                ok = aim_h5_h5_put_i32_scalar(gb, "block_index", blks[b].block_index) &&
                     aim_h5_h5_put_str_scalar(gb, "label", blks[b].label) &&
                     aim_h5_h5_put_f64_scalar(gb, "omega_au", blks[b].omega_au) &&
                     aim_h5_h5_put_f64_scalar(gb, "damping_au", blks[b].damping_au) &&
                     aim_h5_h5_put_i32_scalar(gb, "is_4c", blks[b].is_4c) &&
                     aim_h5_h5_put_i32_scalar(gb, "dim", blks[b].dim);
                if (ok && nvals > 0 && blks[b].re) {
                    ok = aim_h5_h5_put_f64_arr(gb, "re", 1, dv, blks[b].re);
                }
                if (ok && nvals > 0 && blks[b].im) {
                    ok = aim_h5_h5_put_f64_arr(gb, "im", 1, dv, blks[b].im);
                }
                H5Gclose(gb);
            }
            H5Gclose(gr);
            if (!ok) return 0;
        }
    }
    return 1;
}

#endif /* AIM_HAVE_HDF5 */
