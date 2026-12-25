/*
 * aim_h5_project.c — aim_h5 v1.0 /integrals, /approx_density, /aim & Project Drivers
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"
#include "aim_4c_internal.h"

#ifdef AIM_HAVE_HDF5
#include "aim_wfx_internal.h"

enum {
    AIM_H5_BIE_PARTITION_SELECT_AUTO = 0,
    AIM_H5_BIE_PARTITION_SELECT_PUNCTURED_MAXWELL_RAY = 1,
    AIM_H5_BIE_PARTITION_SELECT_TOPOLOGICAL_COMPONENT_SUM = 2,
    AIM_H5_BIE_PARTITION_SELECT_PUNCTURED_MAXWELL_FIELD = 3
};

static int aim_h5_h5_has_ecp_pseudopotential(const char *h5_path);

static int32_t aim_h5_bie_partition_selection(const aim_ctx *ctx)
{
    return (int32_t)aim_ctx_param_i64_or(ctx, "basin.bie_partition", AIM_H5_BIE_PARTITION_SELECT_AUTO);
}

static int aim_h5_size_mul(size_t a, size_t b, size_t *product_out)
{
    if (!product_out || (a != 0 && b > SIZE_MAX / a)) return 0;
    *product_out = a * b;
    return 1;
}

typedef struct aim_h5_1c_bie_components {
    int32_t n_basins;
    double *v_ne_electron;
    double *v_ee_hartree;
    double *v_ee_xc;
    double *v_nn_half;
    double *error_v_ee_hartree;
    double *error_v_ee_xc;
    int32_t *error_estimate_available;
    int32_t *vee_converged;
    int32_t *method;
} aim_h5_1c_bie_components;

static void aim_h5_1c_bie_components_free(aim_h5_1c_bie_components *c)
{
    if (!c) return;
    free(c->v_ne_electron);
    free(c->v_ee_hartree);
    free(c->v_ee_xc);
    free(c->v_nn_half);
    free(c->error_v_ee_hartree);
    free(c->error_v_ee_xc);
    free(c->error_estimate_available);
    free(c->vee_converged);
    free(c->method);
    memset(c, 0, sizeof(*c));
}

static int32_t aim_h5_1c_bie_components_alloc(aim_h5_1c_bie_components *c, int32_t n_basins)
{
    if (!c || n_basins <= 0) return AIM_ERR_ARG;
    if ((size_t)n_basins > SIZE_MAX / sizeof(double) ||
        (size_t)n_basins > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    aim_h5_1c_bie_components_free(c);
    const size_t n = (size_t)n_basins;
    c->v_ne_electron = (double *)calloc(n, sizeof(double));
    c->v_ee_hartree = (double *)calloc(n, sizeof(double));
    c->v_ee_xc = (double *)calloc(n, sizeof(double));
    c->v_nn_half = (double *)calloc(n, sizeof(double));
    c->error_v_ee_hartree = (double *)malloc(n * sizeof(double));
    c->error_v_ee_xc = (double *)malloc(n * sizeof(double));
    c->error_estimate_available = (int32_t *)calloc(n, sizeof(int32_t));
    c->vee_converged = (int32_t *)calloc(n, sizeof(int32_t));
    c->method = (int32_t *)calloc(n, sizeof(int32_t));
    if (!c->v_ne_electron || !c->v_ee_hartree || !c->v_ee_xc || !c->v_nn_half ||
        !c->error_v_ee_hartree || !c->error_v_ee_xc || !c->error_estimate_available ||
        !c->vee_converged || !c->method) {
        aim_h5_1c_bie_components_free(c);
        return AIM_ERR_NOMEM;
    }
    c->n_basins = n_basins;
    for (size_t i = 0; i < n; ++i) {
        c->error_v_ee_hartree[i] = NAN;
        c->error_v_ee_xc[i] = NAN;
    }
    return AIM_OK;
}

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

static int32_t aim_h5_read_optional_scalar(
    const char *h5_path, const char *group, const char *field, double *energy_out, int32_t *flag_out)
{
    if (!h5_path || !*h5_path || (!energy_out && !flag_out)) return AIM_ERR_ARG;
    if (energy_out) *energy_out = NAN;
    if (flag_out) *flag_out = 0;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g = aim_h5_open_mol_subgroup_ro_locked(h5_path, group, &fid, &mol, &close_mol, &open_rc);
    int32_t rc = g < 0 ? open_rc : AIM_ERR_UNSUPPORTED;
    if (g >= 0 && aim_h5_h5_link_exists(g, field)) {
        rc = AIM_ERR_PARSE;
        int32_t flag = -1;
        double value = NAN;
        if (energy_out && aim_h5_h5_get_f64_scalar(g, field, &value) && isfinite(value)) {
            *energy_out = value;
            rc = AIM_OK;
        } else if (flag_out && aim_h5_h5_get_i32_scalar(g, field, &flag) && (flag == 0 || flag == 1)) {
            *flag_out = flag;
            rc = AIM_OK;
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_core_energy(const char *h5_path, double *core_energy_out)
{
    return aim_h5_read_optional_scalar(h5_path, "integrals", "core_energy_hartree", core_energy_out, NULL);
}

int32_t aim_h5_read_source_energy(const char *h5_path, double *energy_out)
{
    return aim_h5_read_optional_scalar(h5_path, "system", "energy_hartree", energy_out, NULL);
}

int32_t aim_h5_read_spinor_basin_flag(const char *h5_path, int32_t *spinor_out)
{
    return aim_h5_read_optional_scalar(h5_path, "aim", "debug/basin_integration/is_four_component", NULL, spinor_out);
}

int32_t aim_h5_read_basin_errors_present(const char *h5_path, int32_t *present_out)
{
    return aim_h5_read_optional_scalar(h5_path, "aim", "basins/errors_present", NULL, present_out);
}

AIM_INTERNAL uint32_t aim_h5_4c_operator_flag(const char *label)
{
    if (strcmp(label, "4C-DC") == 0) return AIM_4C_BIE_COULOMB;
    if (strcmp(label, "4C-DCG") == 0) return AIM_4C_BIE_GAUNT;
    if (strcmp(label, "4C-DCB") == 0) return AIM_4C_BIE_BREIT;
    return 0;
}

int32_t aim_h5_read_4c_energy_operator(const char *h5_path, uint32_t *operator_out)
{
    if (!h5_path || !*h5_path || !operator_out) return AIM_ERR_ARG;
    *operator_out = 0;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t rc = AIM_ERR_IO;
    hid_t group = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (group >= 0) {
        char bpath[96];
        const char *field = aim_h5_bie_path(group, "4c_energy_operator", bpath, sizeof(bpath));
        rc = AIM_ERR_UNSUPPORTED;
        if (aim_h5_h5_link_exists(group, field)) {
            char label[32];
            if (aim_h5_h5_get_str_scalar(group, field, label, sizeof(label)))
                *operator_out = aim_h5_4c_operator_flag(label);
            rc = *operator_out ? AIM_OK : AIM_ERR_PARSE;
        } else {
            char cnb_bie[8];
            hid_t gbie = aim_h5_h5_group_open_opt(
                group, aim_h5_compat_name(group, "bie", cnb_bie, sizeof(cnb_bie)));
            hid_t gfield = gbie >= 0 ? aim_h5_h5_group_open_opt(
                gbie, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) : -1;
            if (gfield >= 0) {
                char label[32];
                if (aim_h5_h5_get_str_scalar(gfield, "operator", label, sizeof(label)))
                    *operator_out = aim_h5_4c_operator_flag(label);
                rc = *operator_out ? AIM_OK : AIM_ERR_PARSE;
                H5Gclose(gfield);
            }
            if (gbie >= 0) H5Gclose(gbie);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, group);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

static const char aim_h5_4c_mirror_method[] = "compactified_mirror_halfspace_gauss_v1";
static const char aim_h5_4c_adaptive_method[] = "adaptive_vector_ray_v2";
static const char aim_h5_4c_adaptive_error_method[] =
    "embedded_gauss_kronrod_radial_angular_difference";
static const char aim_h5_4c_mirror_geometry[] = "orbital_mirror_with_sampled_J0_and_flux_checks";
static const char *const aim_h5_4c_channel_names[AIM_H5_4C_FIELD_VALUE_COUNT] = {
    "N", "T_dirac_signed", "V_ne_endpoint", "V_ne_field", "C_endpoint", "C_volume",
    "G_endpoint", "G_volume", "R_endpoint", "R_volume", "Breit_endpoint", "Breit_volume"
};

/* Field rows have a fixed, small extent. Reject a transposed matrix or a flat
 * replacement even when its element count happens to agree. */
static int aim_h5_4c_field_pair_io(hid_t group, const char *name, int write_values, int width,
                                  double *first, double *second)
{
    const int rank = width == 1 ? 1 : 2;
    const hsize_t dims[2] = {2, (hsize_t)width};
    if (width != 1 && width != 3) return 0;
    const size_t bytes = (size_t)width * sizeof(double);
    if (write_values) {
        double data[6];
        memcpy(data, first, bytes);
        memcpy(data + width, second, bytes);
        return aim_h5_h5_replace_f64_arr(group, name, rank, dims, data);
    }
    int read_rank = 0;
    hsize_t shape[8] = {0};
    size_t count = 0;
    double *data = aim_h5_h5_read_f64_all(group, name, &read_rank, shape, &count);
    const int ok = data && read_rank == rank && shape[0] == 2 && (rank == 1 || shape[1] == dims[1]) &&
                   count == 2u * (size_t)width && aim_all_finite(data, count);
    if (ok) {
        memcpy(first, data, bytes);
        memcpy(second, data + width, bytes);
    }
    free(data);
    return ok;
}

static int aim_h5_4c_field_rows_io(hid_t group, int write_values, aim_h5_4c_field_region row[2])
{
    if (write_values) {
        const hsize_t dims[1] = {2};
        const int32_t index[2] = {row[0].atom_index, row[1].atom_index};
        if (!aim_h5_h5_replace_i32_arr(group, "atom_index", 1, dims, index)) return 0;
    } else {
        int rank = 0;
        hsize_t shape[8] = {0};
        size_t n = 0;
        int32_t *index = aim_h5_h5_read_i32_all(group, "atom_index", &rank, shape, &n);
        const int ok = index && rank == 1 && shape[0] == 2 && n == 2 && index[0] == 0 && index[1] == 1;
        free(index);
        if (!ok) return 0;
        row[0].atom_index = 0;
        row[1].atom_index = 1;
    }
    for (int k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
        char name[64];
        const int n = snprintf(name, sizeof(name), "successive_error_%s", aim_h5_4c_channel_names[k]);
        if (n <= 0 || (size_t)n >= sizeof(name) ||
            !aim_h5_4c_field_pair_io(group, aim_h5_4c_channel_names[k], write_values, 1,
                                     &row[0].value[k], &row[1].value[k]) ||
            !aim_h5_4c_field_pair_io(group, name, write_values, 1, &row[0].error[k], &row[1].error[k])) return 0;
    }
    return aim_h5_4c_field_pair_io(group, "V_nn_field", write_values, 1, &row[0].V_nn_field, &row[1].V_nn_field) &&
           aim_h5_4c_field_pair_io(group, "successive_error_V_nn_field", write_values, 1,
                                    &row[0].V_nn_error, &row[1].V_nn_error) &&
           aim_h5_4c_field_pair_io(group, "V_BIE", write_values, 1, &row[0].V_BIE, &row[1].V_BIE) &&
           aim_h5_4c_field_pair_io(group, "E_BIE", write_values, 1, &row[0].E_BIE, &row[1].E_BIE) &&
           aim_h5_4c_field_pair_io(group, "dipole", write_values, 3, row[0].dipole, row[1].dipole) &&
           aim_h5_4c_field_pair_io(group, "successive_error_dipole", write_values, 3,
                                    row[0].dipole_error, row[1].dipole_error);
}

static int aim_h5_4c_region_array_io(
    hid_t group, const char *name, int write_values, int type, int rank,
    const hsize_t *dims, size_t count, void *values)
{
    if (write_values) {
        if (type == 0) return aim_h5_h5_replace_i32_arr(group, name, rank, dims, (const int32_t *)values);
        if (type == 1) return aim_h5_h5_replace_i64_arr(group, name, rank, dims, (const int64_t *)values);
        return aim_h5_h5_replace_f64_arr(group, name, rank, dims, (const double *)values);
    }
    int read_rank = 0;
    hsize_t shape[8] = {0};
    size_t read_count = 0;
    void *read_values = type == 0
        ? (void *)aim_h5_h5_read_i32_all(group, name, &read_rank, shape, &read_count)
        : type == 1
            ? (void *)aim_h5_h5_read_i64_all(group, name, &read_rank, shape, &read_count)
            : (void *)aim_h5_h5_read_f64_all(group, name, &read_rank, shape, &read_count);
    int ok = read_values && read_rank == rank && read_count == count;
    for (int i = 0; ok && i < rank; ++i) if (shape[i] != dims[i]) ok = 0;
    if (ok) {
        const size_t element_size = type == 0 ? sizeof(int32_t) : type == 1 ? sizeof(int64_t) : sizeof(double);
        memcpy(values, read_values, count * element_size);
    }
    free(read_values);
    return ok;
}

/* General adaptive rows are stored with one axis per basin-table row. The
 * fixed record keeps only aggregate values; this table is the authoritative
 * source for every regional value and its raw estimator diagnostics. */
static int aim_h5_4c_adaptive_regions_io(
    hid_t group, int write_values, int32_t n_regions,
    const aim_h5_4c_adaptive_region *regions_in, aim_h5_4c_adaptive_region *regions_out)
{
    if (n_regions <= 0 || (write_values ? !regions_in : !regions_out)) return 0;
    size_t n = (size_t)n_regions, n12 = 0, n3 = 0, n9 = 0;
    if (!aim_h5_size_mul(n, AIM_H5_4C_FIELD_VALUE_COUNT, &n12) ||
        !aim_h5_size_mul(n, 3u, &n3) || !aim_h5_size_mul(n, 9u, &n9) ||
        n > SIZE_MAX / sizeof(int32_t) || n > SIZE_MAX / sizeof(int64_t) ||
        n12 > SIZE_MAX / sizeof(double) || n9 > SIZE_MAX / sizeof(double)) return 0;
    int32_t *i32 = (int32_t *)malloc(n * sizeof(*i32));
    int64_t *i64 = (int64_t *)malloc(n * sizeof(*i64));
    double *f64 = (double *)malloc((n12 > n9 ? n12 : n9) * sizeof(*f64));
    if (!i32 || !i64 || !f64) { free(i32); free(i64); free(f64); return 0; }
    const hsize_t d1[1] = {(hsize_t)n};
    const hsize_t d12[2] = {(hsize_t)n, AIM_H5_4C_FIELD_VALUE_COUNT};
    const hsize_t d3[2] = {(hsize_t)n, 3};
    const hsize_t d33[3] = {(hsize_t)n, 3, 3};
    int ok = 1;

#define AIM_H5_REGION_I32(member, dataset) do { \
    if (write_values) for (size_t i = 0; i < n; ++i) i32[i] = regions_in[i].member; \
    if (ok) ok = aim_h5_4c_region_array_io(group, dataset, write_values, 0, 1, d1, n, i32); \
    if (ok && !write_values) for (size_t i = 0; i < n; ++i) regions_out[i].member = i32[i]; \
} while (0)
#define AIM_H5_REGION_F64_SCALAR(member, dataset) do { \
    if (write_values) for (size_t i = 0; i < n; ++i) f64[i] = regions_in[i].member; \
    if (ok) ok = aim_h5_4c_region_array_io(group, dataset, write_values, 2, 1, d1, n, f64); \
    if (ok && !write_values) for (size_t i = 0; i < n; ++i) regions_out[i].member = f64[i]; \
} while (0)

    AIM_H5_REGION_I32(field.atom_index, "atom_index");
    AIM_H5_REGION_I32(basin_row_index, "basin_row_index");
    AIM_H5_REGION_I32(host_basin, "host_basin");
    AIM_H5_REGION_I32(active_region, "active_region");
    AIM_H5_REGION_I32(representative_region_index, "representative_region_index");
    AIM_H5_REGION_I32(symmetry_operation_index, "symmetry_operation_index");
    AIM_H5_REGION_I32(convergence_status, "convergence_status");
    AIM_H5_REGION_I32(n_unconverged, "n_unconverged");
    AIM_H5_REGION_I32(radial_order, "radial_order");
    AIM_H5_REGION_I32(angular_points, "angular_points");
    if (write_values) for (size_t i = 0; i < n; ++i) i32[i] = (int32_t)regions_in[i].metadata_flags;
    if (ok) ok = aim_h5_4c_region_array_io(group, "metadata_flags", write_values, 0, 1, d1, n, i32);
    if (ok && !write_values) for (size_t i = 0; i < n; ++i) {
        if (i32[i] < 0) ok = 0;
        regions_out[i].metadata_flags = (uint32_t)i32[i];
    }
    if (write_values) for (size_t i = 0; i < n; ++i) i64[i] = regions_in[i].n_points;
    if (ok) ok = aim_h5_4c_region_array_io(group, "n_points", write_values, 1, 1, d1, n, i64);
    if (ok && !write_values) for (size_t i = 0; i < n; ++i) regions_out[i].n_points = i64[i];

    if (write_values) for (size_t i = 0; i < n; ++i)
        memcpy(f64 + i * AIM_H5_4C_FIELD_VALUE_COUNT, regions_in[i].field.value,
               AIM_H5_4C_FIELD_VALUE_COUNT * sizeof(double));
    if (ok) ok = aim_h5_4c_region_array_io(group, "field_value", write_values, 2, 2, d12, n12, f64);
    if (ok && !write_values) for (size_t i = 0; i < n; ++i)
        memcpy(regions_out[i].field.value, f64 + i * AIM_H5_4C_FIELD_VALUE_COUNT,
               AIM_H5_4C_FIELD_VALUE_COUNT * sizeof(double));
    if (write_values) for (size_t i = 0; i < n; ++i)
        memcpy(f64 + i * AIM_H5_4C_FIELD_VALUE_COUNT, regions_in[i].field.error,
               AIM_H5_4C_FIELD_VALUE_COUNT * sizeof(double));
    if (ok) ok = aim_h5_4c_region_array_io(group, "field_error", write_values, 2, 2, d12, n12, f64);
    if (ok && !write_values) for (size_t i = 0; i < n; ++i)
        memcpy(regions_out[i].field.error, f64 + i * AIM_H5_4C_FIELD_VALUE_COUNT,
               AIM_H5_4C_FIELD_VALUE_COUNT * sizeof(double));
    AIM_H5_REGION_F64_SCALAR(field.V_nn_field, "V_nn_field");
    AIM_H5_REGION_F64_SCALAR(field.V_nn_error, "successive_error_V_nn_field");
    AIM_H5_REGION_F64_SCALAR(field.V_BIE, "V_BIE");
    AIM_H5_REGION_F64_SCALAR(field.E_BIE, "E_BIE");
    if (write_values) for (size_t i = 0; i < n; ++i) {
        memcpy(f64 + i * 3u, regions_in[i].field.dipole, 3u * sizeof(double));
    }
    if (ok) ok = aim_h5_4c_region_array_io(group, "dipole", write_values, 2, 2, d3, n3, f64);
    if (ok && !write_values) for (size_t i = 0; i < n; ++i)
        memcpy(regions_out[i].field.dipole, f64 + i * 3u, 3u * sizeof(double));
    if (write_values) for (size_t i = 0; i < n; ++i)
        memcpy(f64 + i * 3u, regions_in[i].field.dipole_error, 3u * sizeof(double));
    if (ok) ok = aim_h5_4c_region_array_io(group, "successive_error_dipole", write_values, 2, 2, d3, n3, f64);
    if (ok && !write_values) for (size_t i = 0; i < n; ++i)
        memcpy(regions_out[i].field.dipole_error, f64 + i * 3u, 3u * sizeof(double));
    if (write_values) for (size_t i = 0; i < n; ++i)
        memcpy(f64 + i * 3u, regions_in[i].dipole_origin, 3u * sizeof(double));
    if (ok) ok = aim_h5_4c_region_array_io(group, "dipole_origin", write_values, 2, 2, d3, n3, f64);
    if (ok && !write_values) for (size_t i = 0; i < n; ++i)
        memcpy(regions_out[i].dipole_origin, f64 + i * 3u, 3u * sizeof(double));
    if (write_values) for (size_t i = 0; i < n; ++i)
        memcpy(f64 + i * 9u, regions_in[i].symmetry_R, 9u * sizeof(double));
    if (ok) ok = aim_h5_4c_region_array_io(group, "symmetry_R", write_values, 2, 3, d33, n9, f64);
    if (ok && !write_values) for (size_t i = 0; i < n; ++i)
        memcpy(regions_out[i].symmetry_R, f64 + i * 9u, 9u * sizeof(double));

    static const char *const estimator_names[AIM_H5_4C_FIELD_ESTIMATE_COUNT] = {
        "radial", "angular", "trajectory", "outer"
    };
    for (int32_t e = 0; ok && e < AIM_H5_4C_FIELD_ESTIMATE_COUNT; ++e) {
        char name[64];
        int printed = snprintf(name, sizeof(name), "%s_error", estimator_names[e]);
        if (printed <= 0 || (size_t)printed >= sizeof(name)) { ok = 0; break; }
        if (write_values) for (size_t i = 0; i < n; ++i)
            memcpy(f64 + i * AIM_H5_4C_FIELD_VALUE_COUNT, regions_in[i].estimator_error[e],
                   AIM_H5_4C_FIELD_VALUE_COUNT * sizeof(double));
        if (ok) ok = aim_h5_4c_region_array_io(group, name, write_values, 2, 2, d12, n12, f64);
        if (ok && !write_values) for (size_t i = 0; i < n; ++i)
            memcpy(regions_out[i].estimator_error[e], f64 + i * AIM_H5_4C_FIELD_VALUE_COUNT,
                   AIM_H5_4C_FIELD_VALUE_COUNT * sizeof(double));
        printed = snprintf(name, sizeof(name), "%s_V_nn_error", estimator_names[e]);
        if (printed <= 0 || (size_t)printed >= sizeof(name)) { ok = 0; break; }
        if (write_values) for (size_t i = 0; i < n; ++i) f64[i] = regions_in[i].estimator_V_nn_error[e];
        if (ok) ok = aim_h5_4c_region_array_io(group, name, write_values, 2, 1, d1, n, f64);
        if (ok && !write_values) for (size_t i = 0; i < n; ++i) regions_out[i].estimator_V_nn_error[e] = f64[i];
        printed = snprintf(name, sizeof(name), "%s_dipole_error", estimator_names[e]);
        if (printed <= 0 || (size_t)printed >= sizeof(name)) { ok = 0; break; }
        if (write_values) for (size_t i = 0; i < n; ++i)
            memcpy(f64 + i * 3u, regions_in[i].estimator_dipole_error[e], 3u * sizeof(double));
        if (ok) ok = aim_h5_4c_region_array_io(group, name, write_values, 2, 2, d3, n3, f64);
        if (ok && !write_values) for (size_t i = 0; i < n; ++i)
            memcpy(regions_out[i].estimator_dipole_error[e], f64 + i * 3u, 3u * sizeof(double));
    }
#undef AIM_H5_REGION_I32
#undef AIM_H5_REGION_F64_SCALAR
    free(i32); free(i64); free(f64);
    return ok;
}

static int aim_h5_4c_adaptive_rows_read(
    const char *h5_path, int32_t expected_n, aim_h5_4c_adaptive_region *regions)
{
    if (!h5_path || !*h5_path || expected_n <= 0 || !regions || !aim_is_h5_file(h5_path)) return 0;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    int ok = 0;
    if (g_aim >= 0) {
        char cnb_bie[8];
        hid_t gbie = aim_h5_h5_group_open_opt(
            g_aim, aim_h5_compat_name(g_aim, "bie", cnb_bie, sizeof(cnb_bie)));
        hid_t gfield = gbie >= 0
            ? aim_h5_h5_group_open_opt(gbie, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) : -1;
        if (gfield >= 0) {
            hid_t rows = aim_h5_h5_group_open_opt(gfield, "regions");
            int32_t n_regions = 0;
            char method[96] = {0};
            ok = rows >= 0 && aim_h5_h5_get_str_scalar(gfield, "method", method, sizeof(method)) &&
                strcmp(method, aim_h5_4c_adaptive_method) == 0 &&
                aim_h5_h5_get_i32_scalar(gfield, "n_regions", &n_regions) && n_regions == expected_n &&
                aim_h5_4c_adaptive_regions_io(rows, 0, expected_n, NULL, regions);
            if (rows >= 0) H5Gclose(rows);
            H5Gclose(gfield);
        }
        if (gbie >= 0) H5Gclose(gbie);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok;
}

static int aim_h5_4c_adaptive_equal(double a, double b)
{
    return isfinite(a) && isfinite(b) &&
           fabs(a - b) <= 1e-12 + 64.0 * DBL_EPSILON * fmax(1.0, fmax(fabs(a), fabs(b)));
}

static int aim_h5_4c_adaptive_region_valid(const aim_h5_4c_adaptive_region *r)
{
    const uint32_t known = AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW |
        AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN | AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP |
        AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR | AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR |
        AIM_H5_4C_FIELD_REGION_HAS_TRAJECTORY_ERROR | AIM_H5_4C_FIELD_REGION_HAS_OUTER_ERROR |
        AIM_H5_4C_FIELD_REGION_HAS_CONVERGENCE;
    if (!r || (r->metadata_flags & ~known) || r->basin_row_index < 0 ||
        (r->active_region != 0 && r->active_region != 1) ||
        r->representative_region_index < -1 || r->symmetry_operation_index < -1 ||
        r->convergence_status < AIM_H5_4C_FIELD_REGION_UNAVAILABLE ||
        r->convergence_status > AIM_H5_4C_FIELD_REGION_FAILED || r->n_unconverged < 0 || r->n_points < 0)
        return 0;
    if (!(r->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW) ||
        !(r->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN) ||
        !(r->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_CONVERGENCE)) return 0;
    for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
        if (!isfinite(r->field.value[k]) || !isfinite(r->field.error[k]) || r->field.error[k] < 0.0) return 0;
    }
    if (!isfinite(r->field.V_nn_field) || !isfinite(r->field.V_nn_error) || r->field.V_nn_error < 0.0 ||
        !isfinite(r->field.V_BIE) || !isfinite(r->field.E_BIE)) return 0;
    for (int32_t k = 0; k < 3; ++k) {
        if (!isfinite(r->field.dipole[k]) || !isfinite(r->field.dipole_error[k]) ||
            r->field.dipole_error[k] < 0.0 || !isfinite(r->dipole_origin[k])) return 0;
    }
    if (r->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP) {
        double det = r->symmetry_R[0] * (r->symmetry_R[4] * r->symmetry_R[8] - r->symmetry_R[5] * r->symmetry_R[7]) -
            r->symmetry_R[1] * (r->symmetry_R[3] * r->symmetry_R[8] - r->symmetry_R[5] * r->symmetry_R[6]) +
            r->symmetry_R[2] * (r->symmetry_R[3] * r->symmetry_R[7] - r->symmetry_R[4] * r->symmetry_R[6]);
        if (!isfinite(det) || fabs(fabs(det) - 1.0) > 1e-10) return 0;
        for (int32_t i = 0; i < 3; ++i) for (int32_t j = 0; j < 3; ++j) {
            double dot = 0.0;
            for (int32_t k = 0; k < 3; ++k) dot += r->symmetry_R[3 * k + i] * r->symmetry_R[3 * k + j];
            if (!isfinite(dot) || fabs(dot - (i == j ? 1.0 : 0.0)) > 1e-10) return 0;
        }
    } else {
        int all_nan = 1, identity = 1;
        for (int32_t i = 0; i < 3; ++i) for (int32_t j = 0; j < 3; ++j) {
            const double v = r->symmetry_R[3 * i + j];
            if (!isnan(v)) all_nan = 0;
            if (!isfinite(v) || fabs(v - (i == j ? 1.0 : 0.0)) > 1e-12) identity = 0;
        }
        if (!all_nan && !identity) return 0;
    }
    const uint32_t estimator_bits[AIM_H5_4C_FIELD_ESTIMATE_COUNT] = {
        AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR, AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR,
        AIM_H5_4C_FIELD_REGION_HAS_TRAJECTORY_ERROR, AIM_H5_4C_FIELD_REGION_HAS_OUTER_ERROR
    };
    for (int32_t e = 0; e < AIM_H5_4C_FIELD_ESTIMATE_COUNT; ++e) {
        const int present = (r->metadata_flags & estimator_bits[e]) != 0;
        for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
            const double v = r->estimator_error[e][k];
            if (present ? (!isfinite(v) || v < 0.0) : !isnan(v)) return 0;
        }
        const double vnn = r->estimator_V_nn_error[e];
        if (present ? (!isfinite(vnn) || vnn < 0.0) : !isnan(vnn)) return 0;
        for (int32_t k = 0; k < 3; ++k) {
            const double dip = r->estimator_dipole_error[e][k];
            if (present ? (!isfinite(dip) || dip < 0.0) : !isnan(dip)) return 0;
        }
    }
    if (r->active_region) {
        const int copied = (r->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP) != 0;
        if (!(r->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR) ||
            !(r->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR) ||
            r->convergence_status != AIM_H5_4C_FIELD_REGION_CONVERGED || r->host_basin != 0 ||
            r->radial_order != -1 || r->angular_points != -1 ||
            (copied ? r->n_points != 0 : r->n_points <= 0)) return 0;
        double errors[AIM_H5_4C_FIELD_VALUE_COUNT] = {0.0}, vnn_error = 0.0, dipole_error[3] = {0.0};
        for (int32_t e = 0; e < AIM_H5_4C_FIELD_ESTIMATE_COUNT; ++e) {
            if (!(r->metadata_flags & estimator_bits[e])) continue;
            for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) errors[k] += r->estimator_error[e][k];
            vnn_error += r->estimator_V_nn_error[e];
            for (int32_t k = 0; k < 3; ++k) dipole_error[k] += r->estimator_dipole_error[e][k];
        }
        for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
            if (!aim_h5_4c_adaptive_equal(errors[k], r->field.error[k])) return 0;
        if (!aim_h5_4c_adaptive_equal(vnn_error, r->field.V_nn_error)) return 0;
        for (int32_t k = 0; k < 3; ++k)
            if (!aim_h5_4c_adaptive_equal(dipole_error[k], r->field.dipole_error[k])) return 0;
    } else {
        if (r->convergence_status != AIM_H5_4C_FIELD_REGION_INACTIVE || r->n_points != 0 || r->host_basin <= 0 ||
            r->radial_order != 0 || r->angular_points != 0 || r->n_unconverged != 0) return 0;
        if (r->metadata_flags & (AIM_H5_4C_FIELD_REGION_HAS_RADIAL_ERROR |
                                 AIM_H5_4C_FIELD_REGION_HAS_ANGULAR_ERROR |
                                 AIM_H5_4C_FIELD_REGION_HAS_TRAJECTORY_ERROR |
                                 AIM_H5_4C_FIELD_REGION_HAS_OUTER_ERROR |
                                 AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP)) return 0;
        for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
            if (r->field.value[k] != 0.0 || r->field.error[k] != 0.0) return 0;
        if (r->field.V_nn_field != 0.0 || r->field.V_nn_error != 0.0 ||
            r->field.V_BIE != 0.0 || r->field.E_BIE != 0.0 ||
            r->field.dipole[0] != 0.0 || r->field.dipole[1] != 0.0 || r->field.dipole[2] != 0.0 ||
            r->field.dipole_error[0] != 0.0 || r->field.dipole_error[1] != 0.0 ||
            r->field.dipole_error[2] != 0.0) return 0;
    }
    return 1;
}

static void aim_h5_4c_field_region_init_nan(aim_h5_4c_field_region *r)
{
    if (!r) return;
    memset(r, 0, sizeof(*r));
    r->atom_index = -1;
    for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
        r->value[k] = NAN;
        r->error[k] = NAN;
    }
    r->V_nn_field = r->V_nn_error = r->V_BIE = r->E_BIE = NAN;
    for (int32_t k = 0; k < 3; ++k) r->dipole[k] = r->dipole_error[k] = NAN;
}

/* Recheck the same channel and native-aggregate comparisons when reading
 * a mirror result. The two-electron manifest does not resolve C/G/R. */
static int aim_h5_4c_mirror_matches(
    const aim_h5_4c_field_region rows[2], double n, double t, double ne, double nn,
    double dc, double dcg, double dcb, const double host[4], double host_total)
{
    const double c = dc - t - ne - nn, g = dcg - dc, r = dcb - dcg, b = dcb - dc;
    const double targets[AIM_H5_4C_FIELD_VALUE_COUNT] = {n, t, ne, ne, c, c, g, g, r, r, b, b};
    if (!(fabs(n - 2.0) <= 1e-8) || !isfinite(host_total) || host[3] != 0.0) return 0;
    for (int i = 0; i < 2; ++i) {
        const aim_h5_4c_field_region *row = &rows[i];
        for (int k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
            const double tol = k >= AIM_H5_4C_FIELD_G_ENDPOINT ? 1e-10 : 2.5e-8;
            if (!(fabs(row->value[k] - 0.5 * targets[k]) <= tol + 8.0 * row->error[k])) return 0;
        }
        const double one = row->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + row->value[AIM_H5_4C_FIELD_VNE_FIELD];
        const double two = row->value[AIM_H5_4C_FIELD_C_VOLUME] + row->value[AIM_H5_4C_FIELD_B_VOLUME];
        if (!(fabs(2.0 * one - host[0]) <= 1e-7 && fabs(2.0 * row->V_nn_field - host[1]) <= 1e-7 &&
              fabs(2.0 * two - host[2]) <= 1e-7 && fabs(2.0 * row->E_BIE - host_total) <= 1e-7 &&
              fabs(2.0 * row->E_BIE - dcb) <= 8e-8)) return 0;
    }
    return 1;
}

static int aim_h5_4c_read_mirror(hid_t g, aim_h5_4c_field_record *out)
{
    if (out->operator_flag != AIM_4C_BIE_BREIT || out->native_status != 1 || out->spherical_radial ||
        out->radial_order != out->angular_points ||
        (out->radial_order != 16 && out->radial_order != 32 && out->radial_order != 64)) return 0;
    int64_t points = 0;
    for (int order = 8; order <= out->radial_order; order *= 2) points += 5 * order * order;
    if (out->n_points != points) return 0;
    char geometry[96];
    int32_t representative = -1;
    if (!aim_h5_h5_get_i32_scalar(g, "n_regions", &out->n_regions) || out->n_regions != 2 ||
        !aim_h5_h5_get_f64_scalar(g, "native_host_total", &out->native_host_total) ||
        !aim_h5_h5_get_f64_scalar(g, "V_nn_field", &out->V_nn_field) ||
        !aim_h5_h5_get_f64_scalar(g, "successive_error_V_nn_field", &out->V_nn_error) ||
        !aim_h5_h5_get_f64_scalar(g, "reference_V_nn", &out->reference_V_nn)) return 0;
    hid_t rows = aim_h5_h5_group_open_opt(g, "regions");
    if (rows < 0) return 0;
    const int ok = aim_h5_h5_get_str_scalar(rows, "geometry", geometry, sizeof(geometry)) &&
        strcmp(geometry, aim_h5_4c_mirror_geometry) == 0 &&
        aim_h5_h5_get_i32_scalar(rows, "representative_atom_index", &representative) && representative == 0 &&
        aim_h5_h5_get_i32_scalar(rows, "dipole_integrated", &out->dipole_integrated) && out->dipole_integrated == 1 &&
        aim_h5_h5_get_f64_scalar(rows, "plane_max_abs_grad", &out->plane_max_abs_grad) &&
        aim_h5_h5_get_f64_scalar(rows, "plane_max_abs_flux", &out->plane_max_abs_flux) &&
        aim_h5_h5_get_f64_scalar(rows, "orbital_tolerance", &out->orbital_tolerance) &&
        aim_h5_h5_get_f64_scalar(rows, "representative_V_nn_beyond_8_bohr", &out->representative_V_nn_beyond_8_bohr) &&
        aim_h5_h5_get_f64_scalar(rows, "representative_V_ne_symmetric_endpoint",
                                 &out->representative_V_ne_symmetric_endpoint) &&
        aim_h5_4c_field_rows_io(rows, 0, out->region);
    H5Gclose(rows);
    if (!ok || !isfinite(out->reference_V_nn) || !(out->reference_V_nn > 0.0) ||
        !(out->plane_max_abs_grad >= 0.0 && out->plane_max_abs_grad <= 2e-9) ||
        !(out->plane_max_abs_flux >= 0.0 && out->plane_max_abs_flux <= 2e-9) ||
        !isfinite(out->orbital_tolerance) || !(out->orbital_tolerance > 0.0) ||
        !(fabs(out->representative_V_ne_symmetric_endpoint -
               out->region[0].value[AIM_H5_4C_FIELD_VNE_FIELD]) <= 1e-8)) return 0;

    /* A single representative was integrated. The errors of symmetry copies
     * are fully correlated, so both sums and errors double exactly. */
    for (int i = 0; i < 2; ++i) {
        const aim_h5_4c_field_region *r = &out->region[i];
        for (int k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
            const double tol = k >= AIM_H5_4C_FIELD_G_ENDPOINT ? 2e-11 : 2e-9;
            if (r->error[k] < 0.0 || r->error[k] > tol * (1.0 + fabs(r->value[k])) ||
                2.0 * r->value[k] != out->value[k] || 2.0 * r->error[k] != out->error[k]) return 0;
        }
        const double potential = r->value[AIM_H5_4C_FIELD_VNE_FIELD] + r->V_nn_field +
            r->value[AIM_H5_4C_FIELD_C_VOLUME] + r->value[AIM_H5_4C_FIELD_B_VOLUME];
        if (r->V_nn_error < 0.0 || r->V_nn_error > 2e-9 * (1.0 + fabs(r->V_nn_field)) ||
            2.0 * r->V_nn_error != out->V_nn_error || 2.0 * r->V_nn_field != out->V_nn_field ||
            fabs(r->V_nn_field - 0.5 * out->reference_V_nn) > 2.5e-8 + 8.0 * r->V_nn_error ||
            !(fabs(potential - r->V_BIE) <= 1e-12) ||
            !(fabs(r->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + r->V_BIE - r->E_BIE) <= 1e-12) ||
            !(fabs(2.0 * r->E_BIE - out->field_E_dcb) <= 1e-12)) return 0;
        for (int k = 0; k < 3; ++k)
            if (r->dipole_error[k] < 0.0 || r->dipole[k] != -out->region[1-i].dipole[k] ||
                r->dipole_error[k] != out->region[1-i].dipole_error[k]) return 0;
    }
    return aim_h5_4c_mirror_matches(out->region, out->reference_N, out->reference_T_dirac, out->reference_V_ne,
        out->reference_V_nn, out->reference_E_coulomb, out->reference_E_dcg, out->reference_E_dcb,
        out->native_host_terms, out->native_host_total);
}

/* This runs after the field subgroup has been closed and the HDF5 lock
 * released. The generic rows and the named signed channels must agree. */
static int aim_h5_4c_field_check_basins(const char *path, aim_h5_4c_field_record *out)
{
    if (strcmp(out->method, aim_h5_4c_adaptive_method) == 0) {
        if (out->n_regions <= 0 || (size_t)out->n_regions > SIZE_MAX / sizeof(aim_atom_result) ||
            (size_t)out->n_regions > SIZE_MAX / sizeof(aim_h5_4c_adaptive_region)) return 0;
        aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)out->n_regions, sizeof(*atoms));
        aim_h5_4c_adaptive_region *regions =
            (aim_h5_4c_adaptive_region *)calloc((size_t)out->n_regions, sizeof(*regions));
        if (!atoms || !regions) { free(atoms); free(regions); return 0; }
        int32_t count = 0, has_bie = 0;
        int good = aim_h5_4c_adaptive_rows_read(path, out->n_regions, regions) &&
            aim_h5_read_basins(path, &count, &has_bie, out->n_regions, atoms, NULL) == AIM_OK &&
            has_bie && count == out->n_regions;
        double sum_n = 0.0, sum_vnn = 0.0, sum_v = 0.0, sum_e = 0.0;
        double sum[AIM_H5_4C_FIELD_VALUE_COUNT] = {0.0}, sum_error[AIM_H5_4C_FIELD_VALUE_COUNT] = {0.0};
        double dipole[3] = {0.0, 0.0, 0.0}, dipole_error[3] = {0.0, 0.0, 0.0}, sum_vnn_error = 0.0;
        int64_t sum_points = 0;
        for (int32_t i = 0; good && i < out->n_regions; ++i) {
            const aim_h5_4c_adaptive_region *r = &regions[i];
            const aim_atom_result *a = &atoms[i];
            good = aim_h5_4c_adaptive_region_valid(r) && r->basin_row_index == i &&
                r->field.atom_index == a->atom_index && r->host_basin == a->host_basin &&
                fabs(a->N - r->field.value[AIM_H5_4C_FIELD_N]) <= 1e-12 &&
                fabs(a->V_BIE - r->field.V_BIE) <= 1e-12 &&
                fabs(a->E_BIE - r->field.E_BIE) <= 1e-12;
            if (good && (r->metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP)) {
                const int32_t rep = r->representative_region_index;
                good = rep >= 0 && rep < out->n_regions && rep != i && r->symmetry_operation_index >= 0 &&
                    regions[rep].active_region == 1 && regions[rep].representative_region_index == rep;
                if (good) {
                    for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
                        good = good && aim_h5_4c_adaptive_equal(r->field.value[k], regions[rep].field.value[k]) &&
                               aim_h5_4c_adaptive_equal(r->field.error[k], regions[rep].field.error[k]);
                    good = good && aim_h5_4c_adaptive_equal(r->field.V_nn_field, regions[rep].field.V_nn_field) &&
                           aim_h5_4c_adaptive_equal(r->field.V_nn_error, regions[rep].field.V_nn_error);
                    for (int32_t k = 0; good && k < 3; ++k) {
                        double rotated = 0.0, rotated_error = 0.0;
                        for (int32_t j = 0; j < 3; ++j) {
                            rotated += r->symmetry_R[3 * k + j] * regions[rep].field.dipole[j];
                            rotated_error += fabs(r->symmetry_R[3 * k + j]) * regions[rep].field.dipole_error[j];
                        }
                        good = aim_h5_4c_adaptive_equal(r->field.dipole[k], rotated) &&
                               aim_h5_4c_adaptive_equal(r->field.dipole_error[k], rotated_error);
                    }
                }
            } else if (good) {
                good = r->representative_region_index == i && r->symmetry_operation_index == -1;
            }
            for (int32_t k = 0; good && k < 3; ++k) {
                good = fabs(a->dipole[k] - r->field.dipole[k]) <= 1e-12 &&
                       aim_h5_4c_adaptive_equal(a->center[k], r->dipole_origin[k]);
                dipole[k] += r->field.dipole[k] - r->field.value[AIM_H5_4C_FIELD_N] * r->dipole_origin[k];
                dipole_error[k] += r->field.dipole_error[k] +
                    r->field.error[AIM_H5_4C_FIELD_N] * fabs(r->dipole_origin[k]);
            }
            if (good && r->active_region) {
                const double regional_v = r->field.value[AIM_H5_4C_FIELD_VNE_FIELD] +
                    r->field.V_nn_field + r->field.value[AIM_H5_4C_FIELD_C_VOLUME] +
                    (out->operator_flag == AIM_4C_BIE_GAUNT ? r->field.value[AIM_H5_4C_FIELD_G_VOLUME] :
                     out->operator_flag == AIM_4C_BIE_BREIT ? r->field.value[AIM_H5_4C_FIELD_B_VOLUME] : 0.0);
                const double regional_e = r->field.value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] + r->field.V_BIE;
                good = fabs(regional_v - r->field.V_BIE) <= 1e-10 +
                    64.0 * DBL_EPSILON * fmax(1.0, fabs(regional_v)) &&
                    fabs(regional_e - r->field.E_BIE) <= 1e-10 +
                    64.0 * DBL_EPSILON * fmax(1.0, fabs(regional_e));
                sum_n += r->field.value[AIM_H5_4C_FIELD_N];
                sum_vnn += r->field.V_nn_field;
                sum_vnn_error += r->field.V_nn_error;
                sum_v += r->field.V_BIE;
                sum_e += r->field.E_BIE;
                if (r->n_points > INT64_MAX - sum_points) good = 0;
                else sum_points += r->n_points;
                for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
                    sum[k] += r->field.value[k];
                    sum_error[k] += r->field.error[k];
                }
            } else if (good && (a->N != 0.0 || a->V_BIE != 0.0 || a->E_BIE != 0.0 ||
                               r->host_basin > out->n_regions || !regions[r->host_basin - 1].active_region)) {
                good = 0;
            }
        }
        if (good) {
            for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
                const double scale = fmax(1.0, fmax(fabs(sum[k]), fabs(out->value[k])));
                if (fabs(sum[k] - out->value[k]) > 1e-10 + 64.0 * DBL_EPSILON * scale ||
                    !aim_h5_4c_adaptive_equal(sum_error[k], out->error[k])) good = 0;
            }
            const double dc = out->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED] +
                out->value[AIM_H5_4C_FIELD_VNE_FIELD] + out->value[AIM_H5_4C_FIELD_C_VOLUME] + out->V_nn_field;
            const double dcg = dc + out->value[AIM_H5_4C_FIELD_G_VOLUME];
            const double dcb = dc + out->value[AIM_H5_4C_FIELD_B_VOLUME];
            if (sum_points != out->n_points || !aim_h5_4c_adaptive_equal(sum_vnn_error, out->V_nn_error) ||
                fabs(sum_n - out->value[AIM_H5_4C_FIELD_N]) > 1e-10 ||
                fabs(sum_vnn - out->V_nn_field) > 1e-10 ||
                fabs(dc - out->field_E_coulomb) > 1e-10 ||
                fabs(dcg - out->field_E_dcg) > 1e-10 ||
                fabs(dcb - out->field_E_dcb) > 1e-10 ||
                fabs(sum_e - (out->operator_flag == AIM_4C_BIE_COULOMB ? dc :
                              out->operator_flag == AIM_4C_BIE_GAUNT ? dcg : dcb)) > 1e-10 ||
                fabs(sum_v - (sum_e - out->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED])) > 1e-10)
                good = 0;
            for (int32_t k = 0; k < 3; ++k)
                if (!isfinite(dipole[k]) || !isfinite(out->reference_dipole[k]) || !isfinite(dipole_error[k]) ||
                    fabs(dipole[k] - out->reference_dipole[k]) > 5e-8 + dipole_error[k]) good = 0;
        }
        free(atoms); free(regions);
        return good;
    }
    aim_atom_result atom[2];
    int32_t count = 0, has_bie = 0;
    if (aim_h5_read_basins(path, &count, &has_bie, 2, atom, NULL) != AIM_OK ||
        !has_bie || count != out->n_regions) return 0;
    if (count == 1) {
        /* Legacy one-centre files contain the molecular channels. Translate
         * their reference dipole, without claiming an independent integration. */
        aim_h5_4c_field_region *r = &out->region[0];
        memcpy(r->value, out->value, sizeof(r->value));
        memcpy(r->error, out->error, sizeof(r->error));
        r->atom_index = 0;
        r->E_BIE = out->operator_flag == AIM_4C_BIE_COULOMB ? out->field_E_coulomb :
                   out->operator_flag == AIM_4C_BIE_GAUNT ? out->field_E_dcg : out->field_E_dcb;
        r->V_BIE = r->E_BIE - r->value[AIM_H5_4C_FIELD_T_DIRAC_SIGNED];
        r->V_nn_field = 0.0;
        r->V_nn_error = 0.0;
        for (int k = 0; k < 3; ++k) {
            r->dipole[k] = out->reference_dipole[k] + r->value[AIM_H5_4C_FIELD_N] * atom[0].center[k];
            r->dipole_error[k] = NAN;
        }
    } else {
        const double z = atom[0].nuclear_charge;
        double dist2 = 0.0;
        for (int k = 0; k < 3; ++k) {
            const double delta = atom[1].center[k] - atom[0].center[k];
            dist2 += delta * delta;
        }
        if (!(z > 0.0 && z == atom[1].nuclear_charge && dist2 > 0.0 && dist2 < 16.0) ||
            !(fabs(z * z / sqrt(dist2) - out->reference_V_nn) <= 1e-12) ||
            !(fabs(z * z * (1.0 / 16.0 - sqrt(dist2) / 512.0) -
                   out->representative_V_nn_beyond_8_bohr) <= 2e-10)) return 0;
        for (int k = 0; k < 3; ++k) {
            double electronic = 0.0;
            for (int i = 0; i < 2; ++i)
                electronic += out->region[i].dipole[k] - out->region[i].value[AIM_H5_4C_FIELD_N] * atom[i].center[k];
            if (!(fabs(electronic - out->reference_dipole[k]) <= 5e-8)) return 0;
        }
    }
    for (int i = 0; i < count; ++i) {
        const aim_h5_4c_field_region *r = &out->region[i];
        if (atom[i].atom_index != r->atom_index || atom[i].N != r->value[AIM_H5_4C_FIELD_N] ||
            atom[i].V_BIE != r->V_BIE || atom[i].E_BIE != r->E_BIE) return 0;
        for (int k = 0; k < 3; ++k) {
            const double tol = count == 1 ? 64.0 * DBL_EPSILON * fmax(1.0, fabs(out->reference_dipole[k])) : 0.0;
            if (!(fabs(atom[i].dipole[k] - r->dipole[k]) <= tol)) return 0;
        }
    }
    return 1;
}

int32_t aim_h5_read_4c_field_record(const char *h5_path, aim_h5_4c_field_record *out)
{
    static const char *const host_names[4] = {
        "native_host_one_electron", "native_host_nuclear_repulsion",
        "native_host_two_electron", "native_host_small_small_model"
    };
    static const char *const aim_names[4] = {
        "native_aim_one_electron", "native_aim_nuclear_repulsion",
        "native_aim_two_electron", "native_aim_small_small_model"
    };
    static const char *const residual_names[4] = {
        "native_host_minus_aim_one_electron", "native_host_minus_aim_nuclear_repulsion",
        "native_host_minus_aim_two_electron", "native_host_minus_aim_small_small_model"
    };
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->plane_max_abs_grad = out->plane_max_abs_flux = out->orbital_tolerance = NAN;
    out->representative_V_nn_beyond_8_bohr = out->representative_V_ne_symmetric_endpoint = NAN;
    out->native_host_total = NAN;
    for (int32_t i = 0; i < 2; ++i) aim_h5_4c_field_region_init_nan(&out->region[i]);
    for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
        out->value[k] = NAN;
        out->error[k] = NAN;
    }
    for (int32_t k = 0; k < 4; ++k) {
        out->native_host_terms[k] = NAN;
        out->native_aim_terms[k] = NAN;
        out->native_host_minus_aim[k] = NAN;
    }
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    int32_t rc = open_rc;
    if (g_aim >= 0) {
        char cnb_bie[8];
        hid_t g_bie = aim_h5_h5_group_open_opt(
            g_aim, aim_h5_compat_name(g_aim, "bie", cnb_bie, sizeof(cnb_bie)));
        hid_t g_field = g_bie >= 0
            ? aim_h5_h5_group_open_opt(g_bie, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) : -1;
        hid_t g_selector = aim_h5_h5_group_open_opt(g_aim, "selector");
        rc = g_field >= 0 ? AIM_ERR_PARSE : AIM_ERR_UNSUPPORTED;
        if (g_field >= 0) {
            int32_t is_four_component = 0;
            char partition[64] = {0};
            int ok = g_selector >= 0 && aim_h5_h5_get_str_attr(g_bie, "partition", partition, sizeof(partition)) &&
                strcmp(partition, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0 &&
                aim_h5_h5_get_i32_scalar(g_bie, "is_four_component", &is_four_component) && is_four_component == 1;
            ok = ok && aim_h5_h5_get_str_scalar(g_field, "operator", out->operator_name,
                                                sizeof(out->operator_name));
            out->operator_flag = aim_h5_4c_operator_flag(out->operator_name);
            ok = ok && out->operator_flag != 0 &&
                 aim_h5_h5_get_str_scalar(g_selector, "effective_id", out->selector_effective_id,
                                          sizeof(out->selector_effective_id)) &&
                 aim_h5_h5_get_str_scalar(g_selector, "representation_id", out->selector_representation_id,
                                          sizeof(out->selector_representation_id)) &&
                 aim_h5_h5_get_str_scalar(g_field, "kinetic", out->kinetic, sizeof(out->kinetic)) &&
                 aim_h5_h5_get_str_scalar(g_field, "kinetic_convention", out->kinetic_convention,
                                          sizeof(out->kinetic_convention)) &&
                 aim_h5_h5_get_str_scalar(g_field, "state_density_kind", out->density_kind,
                                          sizeof(out->density_kind)) &&
                 aim_h5_h5_get_str_scalar(g_field, "method", out->method, sizeof(out->method)) &&
                 aim_h5_h5_get_str_scalar(g_field, "error_estimate_method", out->error_estimate_method,
                                          sizeof(out->error_estimate_method)) &&
                 aim_h5_h5_get_str_scalar(g_field, "aom_status", out->aom_status, sizeof(out->aom_status)) &&
                 aim_h5_h5_get_str_scalar(g_field, "aom_reason", out->aom_reason, sizeof(out->aom_reason)) &&
                 aim_h5_h5_get_str_scalar(g_field, "regional_K2_status", out->regional_K2_status,
                                          sizeof(out->regional_K2_status)) &&
                 aim_h5_h5_get_str_scalar(g_field, "J0_selector_M1_status", out->J0_selector_M1_status,
                                          sizeof(out->J0_selector_M1_status));
            struct { const char *name; int32_t *value; } i32_fields[] = {
                {"selected_wfx_state", &out->selected_wfx_state}, {"source_root", &out->source_root},
                {"source_symmetry", &out->source_symmetry}, {"closure_verified", &out->closure_verified},
                {"error_estimate_certified", &out->error_estimate_certified},
                {"radial_order", &out->radial_order}, {"angular_points", &out->angular_points},
                {"spherical_radial", &out->spherical_radial}, {"native_status", &out->native_status},
                {"native_state_matches", &out->native_state_matches}
            };
            for (size_t k = 0; ok && k < sizeof(i32_fields) / sizeof(i32_fields[0]); ++k)
                ok = aim_h5_h5_get_i32_scalar(g_field, i32_fields[k].name, i32_fields[k].value);
            if (ok) {
                ok = aim_h5_h5_get_i32_scalar(g_selector, "marks_met", &out->selector_marks_met);
            }
            if (ok) {
                size_t n_marks = 0;
                int32_t *marks = aim_h5_h5_read_i32_all(g_selector, "registry_marks", NULL, NULL, &n_marks);
                if (!marks || n_marks != 5) ok = 0;
                else memcpy(out->selector_registry_marks, marks, sizeof(out->selector_registry_marks));
                free(marks);
            }
            struct { const char *name; double *value; } f64_fields[] = {
                {"electron_count", &out->electron_count}, {"rdm_trace", &out->rdm_trace},
                {"reference_N", &out->reference_N}, {"reference_T_dirac", &out->reference_T_dirac},
                {"reference_V_ne", &out->reference_V_ne},
                {"reference_E_coulomb", &out->reference_E_coulomb},
                {"reference_E_dcg", &out->reference_E_dcg}, {"reference_E_dcb", &out->reference_E_dcb},
                {"E_coulomb", &out->field_E_coulomb}, {"E_dcg", &out->field_E_dcg},
                {"E_dcb", &out->field_E_dcb}
            };
            for (size_t k = 0; ok && k < sizeof(f64_fields) / sizeof(f64_fields[0]); ++k)
                ok = aim_h5_h5_get_f64_scalar(g_field, f64_fields[k].name, f64_fields[k].value);
            ok = ok && aim_h5_h5_get_i64_scalar(g_field, "n_points", &out->n_points);
            /* reference_dipole is stored as one length-3 vector. */
            if (ok) {
                size_t n_dipole = 0;
                double *dipole = aim_h5_h5_read_f64_all(g_field, "reference_dipole", NULL, NULL, &n_dipole);
                if (!dipole || n_dipole != 3) ok = 0;
                else memcpy(out->reference_dipole, dipole, sizeof(out->reference_dipole));
                free(dipole);
            }
            for (int32_t k = 0; ok && k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
                char error_name[64];
                const int n = snprintf(error_name, sizeof(error_name), "successive_error_%s", aim_h5_4c_channel_names[k]);
                ok = n > 0 && (size_t)n < sizeof(error_name) &&
                     aim_h5_h5_get_f64_scalar(g_field, aim_h5_4c_channel_names[k], &out->value[k]) &&
                     aim_h5_h5_get_f64_scalar(g_field, error_name, &out->error[k]);
            }
            for (int32_t k = 0; ok && k < 4; ++k) {
                ok = aim_h5_h5_get_f64_scalar(g_field, host_names[k], &out->native_host_terms[k]) &&
                     aim_h5_h5_get_f64_scalar(g_field, aim_names[k], &out->native_aim_terms[k]) &&
                     aim_h5_h5_get_f64_scalar(g_field, residual_names[k], &out->native_host_minus_aim[k]);
            }
            const int adaptive_v2 = strcmp(out->method, aim_h5_4c_adaptive_method) == 0;
            if (ok && adaptive_v2) {
                ok = aim_h5_h5_get_i32_scalar(g_field, "n_regions", &out->n_regions) && out->n_regions > 0 &&
                     aim_h5_h5_get_f64_scalar(g_field, "V_nn_field", &out->V_nn_field) &&
                     aim_h5_h5_get_f64_scalar(g_field, "successive_error_V_nn_field", &out->V_nn_error) &&
                     aim_h5_h5_get_f64_scalar(g_field, "reference_V_nn", &out->reference_V_nn);
                if (ok && out->native_status == 1)
                    ok = aim_h5_h5_get_f64_scalar(g_field, "native_host_total", &out->native_host_total);
                out->dipole_integrated = 1;
            }
            if (!ok || !out->density_kind[0] || out->selected_wfx_state < 0 ||
                !isfinite(out->electron_count) || !(out->electron_count > 0.0) ||
                !isfinite(out->rdm_trace) || fabs(out->electron_count - out->rdm_trace) > 1e-6 ||
                out->closure_verified != 1 || out->error_estimate_certified != 0 ||
                (adaptive_v2 ? (out->radial_order != -1 || out->angular_points != -1) :
                 (out->radial_order <= 0 || out->angular_points < 0)) || out->n_points <= 0 ||
                out->selector_marks_met < 0 || out->selector_marks_met > 5 ||
                (out->spherical_radial != 0 && out->spherical_radial != 1) ||
                !isfinite(out->reference_N) || !isfinite(out->reference_T_dirac) ||
                !isfinite(out->reference_V_ne) || !isfinite(out->reference_E_coulomb) ||
                !isfinite(out->reference_E_dcg) || !isfinite(out->reference_E_dcb) ||
                !isfinite(out->field_E_coulomb) || !isfinite(out->field_E_dcg) ||
                !isfinite(out->field_E_dcb) ||
                strcmp(out->kinetic, "signed_rest_subtracted_Dirac") != 0 ||
                strcmp(out->selector_effective_id, "J0_space") != 0 ||
                strcmp(out->selector_representation_id, "dirac_4c") != 0 ||
                out->selector_registry_marks[0] != AIM_MARK_OPEN ||
                strcmp(out->kinetic_convention, "signed_rest_subtracted_Dirac") != 0 ||
                (strcmp(out->method, "compactified_radial_positive_lebedev_successive_rule_v1") != 0 &&
                 strcmp(out->method, aim_h5_4c_mirror_method) != 0 && !adaptive_v2) ||
                (adaptive_v2
                    ? strcmp(out->error_estimate_method, aim_h5_4c_adaptive_error_method) != 0
                    : strcmp(out->error_estimate_method,
                             "absolute difference between successive radial/angular rules") != 0) ||
                strcmp(out->aom_status, "omitted") != 0 || !out->aom_reason[0] ||
                strcmp(out->regional_K2_status, "open") != 0 ||
                strcmp(out->J0_selector_M1_status, "open") != 0) {
                rc = AIM_ERR_PARSE;
            } else {
                rc = AIM_OK;
                for (int32_t k = 0; k < 5; ++k) {
                    if (out->selector_registry_marks[k] < AIM_MARK_NO ||
                        out->selector_registry_marks[k] > AIM_MARK_OPEN) rc = AIM_ERR_PARSE;
                }
                for (int32_t k = 0; k < 3; ++k) {
                    if (!isfinite(out->reference_dipole[k])) rc = AIM_ERR_PARSE;
                }
                for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k) {
                    if (!isfinite(out->value[k]) || !isfinite(out->error[k]) || out->error[k] < 0.0) rc = AIM_ERR_PARSE;
                }
                if (out->native_status == 1) {
                    if (out->native_state_matches != 1) rc = AIM_ERR_PARSE;
                    for (int32_t k = 0; k < 4; ++k) {
                        const double scale = fmax(1.0, fmax(fabs(out->native_host_terms[k]),
                                                           fabs(out->native_aim_terms[k])));
                        if (!isfinite(out->native_host_terms[k]) || !isfinite(out->native_aim_terms[k]) ||
                            !isfinite(out->native_host_minus_aim[k]) ||
                            fabs(out->native_host_minus_aim[k] -
                                 (out->native_host_terms[k] - out->native_aim_terms[k])) >
                                1e-12 + 64.0 * DBL_EPSILON * scale ||
                            fabs(out->native_host_minus_aim[k]) > 1e-6) rc = AIM_ERR_PARSE;
                    }
                } else if (out->native_status == 0) {
                    if (out->native_state_matches != -1) rc = AIM_ERR_PARSE;
                    for (int32_t k = 0; k < 4; ++k) {
                        if (!isnan(out->native_host_terms[k]) || !isnan(out->native_aim_terms[k]) ||
                            !isnan(out->native_host_minus_aim[k])) rc = AIM_ERR_PARSE;
                    }
                } else {
                    rc = AIM_ERR_PARSE;
                }
            }
            if (rc == AIM_OK) {
                if (strcmp(out->method, aim_h5_4c_mirror_method) == 0) {
                    if (!aim_h5_4c_read_mirror(g_field, out)) rc = AIM_ERR_PARSE;
                } else if (adaptive_v2) {
                    if (!isfinite(out->V_nn_field) || !isfinite(out->V_nn_error) || out->V_nn_error < 0.0 ||
                        !isfinite(out->reference_V_nn) || out->reference_V_nn < 0.0 ||
                        (out->native_status == 1 && !isfinite(out->native_host_total))) rc = AIM_ERR_PARSE;
                } else if (aim_h5_h5_link_exists(g_field, "regions") || aim_h5_h5_link_exists(g_field, "n_regions")) {
                    rc = AIM_ERR_PARSE;
                } else {
                    out->n_regions = 1;
                }
            }
            H5Gclose(g_field);
        }
        if (g_selector >= 0) H5Gclose(g_selector);
        if (g_bie >= 0) H5Gclose(g_bie);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (rc == AIM_OK && !aim_h5_4c_field_check_basins(h5_path, out)) return AIM_ERR_PARSE;
    return rc;
}

int32_t aim_h5_read_4c_field_regions(
    const char *h5_path, int32_t capacity, aim_h5_4c_adaptive_region *regions_out,
    int32_t *n_regions_out)
{
    if (!h5_path || !*h5_path || capacity < 0 || !n_regions_out ||
        (capacity > 0 && !regions_out) || (capacity == 0 && regions_out)) return AIM_ERR_ARG;
    *n_regions_out = 0;
    aim_h5_4c_field_record record;
    int32_t rc = aim_h5_read_4c_field_record(h5_path, &record);
    if (rc != AIM_OK) return rc;
    if (record.n_regions <= 0) return AIM_ERR_PARSE;
    *n_regions_out = record.n_regions;
    if (capacity == 0) return AIM_OK;
    if (capacity < record.n_regions) return AIM_ERR_RANGE;
    if (strcmp(record.method, aim_h5_4c_adaptive_method) == 0)
        return aim_h5_4c_adaptive_rows_read(h5_path, record.n_regions, regions_out) ? AIM_OK : AIM_ERR_PARSE;

    if (record.n_regions > 2) return AIM_ERR_PARSE;
    if ((size_t)record.n_regions > SIZE_MAX / sizeof(aim_atom_result)) return AIM_ERR_RANGE;
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)record.n_regions, sizeof(*atoms));
    if (!atoms) return AIM_ERR_NOMEM;
    int32_t count = 0, has_bie = 0;
    rc = aim_h5_read_basins(h5_path, &count, &has_bie, record.n_regions, atoms, NULL);
    if (rc != AIM_OK || !has_bie || count != record.n_regions) {
        free(atoms);
        return rc == AIM_OK ? AIM_ERR_PARSE : rc;
    }
    for (int32_t i = 0; i < record.n_regions; ++i) {
        aim_h5_4c_adaptive_region *region = &regions_out[i];
        memset(region, 0, sizeof(*region));
        aim_h5_4c_field_region_init_nan(&region->field);
        region->field = record.region[i];
        region->basin_row_index = i;
        region->host_basin = atoms[i].host_basin;
        region->active_region = 1;
        region->representative_region_index = -1;
        region->symmetry_operation_index = -1;
        region->convergence_status = AIM_H5_4C_FIELD_REGION_UNAVAILABLE;
        region->n_unconverged = -1;
        region->radial_order = -1;
        region->angular_points = -1;
        region->n_points = -1;
        region->metadata_flags = AIM_H5_4C_FIELD_REGION_HAS_BASIN_ROW |
            AIM_H5_4C_FIELD_REGION_HAS_DIPOLE_ORIGIN;
        for (int32_t j = 0; j < 9; ++j) region->symmetry_R[j] = NAN;
        for (int32_t k = 0; k < 3; ++k) {
            region->dipole_origin[k] = atoms[i].center[k];
            for (int32_t e = 0; e < AIM_H5_4C_FIELD_ESTIMATE_COUNT; ++e) {
                region->estimator_dipole_error[e][k] = NAN;
            }
        }
        for (int32_t e = 0; e < AIM_H5_4C_FIELD_ESTIMATE_COUNT; ++e) {
            region->estimator_V_nn_error[e] = NAN;
            for (int32_t k = 0; k < AIM_H5_4C_FIELD_VALUE_COUNT; ++k)
                region->estimator_error[e][k] = NAN;
        }
    }
    free(atoms);
    return AIM_OK;
}

static double *aim_h5_read_f64_flat(hid_t loc, const char *name, size_t *n_out)
{
    int rank = 0;
    hsize_t dims[8];
    return aim_h5_h5_read_f64_all(loc, name, &rank, dims, n_out);
}

int32_t aim_h5_read_4c_native(const char *h5_path, aim_h5_4c_native_record *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->host_total = NAN; out->sum_E_native = NAN; out->ref_E_native = NAN; out->native_minus_host = NAN;
    for (int k = 0; k < 4; ++k) { out->term_aim[k] = NAN; out->term_host[k] = NAN; }
    out->state_matches = -1;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t rc = AIM_ERR_IO;
    hid_t group = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (group >= 0) {
        rc = AIM_ERR_UNSUPPORTED;
        char bpath[96];
        if (aim_h5_h5_link_exists(group, aim_h5_bie_path(group, "4c_native_status", bpath, sizeof(bpath)))) {
            rc = aim_h5_h5_get_i32_scalar(group, aim_h5_bie_path(group, "4c_native_status", bpath, sizeof(bpath)), &out->status) ? AIM_OK : AIM_ERR_PARSE;
            (void)aim_h5_h5_get_str_scalar(group, aim_h5_bie_path(group, "4c_native_operator", bpath, sizeof(bpath)), out->op, sizeof(out->op));
            (void)aim_h5_h5_get_str_scalar(group, aim_h5_bie_path(group, "4c_native_reason", bpath, sizeof(bpath)), out->reason, sizeof(out->reason));
            (void)aim_h5_h5_get_str_scalar(group, aim_h5_bie_path(group, "4c_native_unevaluated", bpath, sizeof(bpath)), out->unevaluated, sizeof(out->unevaluated));
            (void)aim_h5_h5_get_f64_scalar(group, aim_h5_bie_path(group, "4c_host_native_total", bpath, sizeof(bpath)), &out->host_total);
            (void)aim_h5_h5_get_f64_scalar(group, aim_h5_bie_path(group, "4c_sum_E_native", bpath, sizeof(bpath)), &out->sum_E_native);
            (void)aim_h5_h5_get_f64_scalar(group, aim_h5_bie_path(group, "4c_ref_E_native", bpath, sizeof(bpath)), &out->ref_E_native);
            (void)aim_h5_h5_get_f64_scalar(group, aim_h5_bie_path(group, "4c_native_minus_host", bpath, sizeof(bpath)), &out->native_minus_host);
            (void)aim_h5_h5_get_i32_scalar(group, aim_h5_bie_path(group, "4c_native_state_matches", bpath, sizeof(bpath)), &out->state_matches);
            size_t nv = 0;
            double *ta = aim_h5_h5_link_exists(group, aim_h5_bie_path(group, "4c_native_term_aim", bpath, sizeof(bpath)))
                             ? aim_h5_read_f64_flat(group, aim_h5_bie_path(group, "4c_native_term_aim", bpath, sizeof(bpath)), &nv) : NULL;
            if (ta && nv == 4u) memcpy(out->term_aim, ta, sizeof(out->term_aim));
            free(ta);
            double *th = aim_h5_h5_link_exists(group, aim_h5_bie_path(group, "4c_native_term_host", bpath, sizeof(bpath)))
                             ? aim_h5_read_f64_flat(group, aim_h5_bie_path(group, "4c_native_term_host", bpath, sizeof(bpath)), &nv) : NULL;
            if (th && nv == 4u) memcpy(out->term_host, th, sizeof(out->term_host));
            free(th);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, group);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_xc_definition(const char *h5_path, aim_ks_xc_definition *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t rc = AIM_ERR_IO;
    hid_t group = aim_h5_open_mol_subgroup_ro_locked(h5_path, "system", &fid, &mol, &close_mol, &rc);
    if (group >= 0) {
        const int found = aim_h5_read_xc_definition_group(group, out);
        rc = found > 0 ? AIM_OK : (found == 0 ? AIM_ERR_UNSUPPORTED : AIM_ERR_PARSE);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, group);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_native_energy_terms(const char *h5_path, aim_native_energy_terms *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t rc = AIM_ERR_IO;
    hid_t group = aim_h5_open_mol_subgroup_ro_locked(h5_path, "system", &fid, &mol, &close_mol, &rc);
    if (group >= 0) {
        rc = AIM_ERR_UNSUPPORTED;
        if (aim_h5_h5_link_exists(group, "native_energy_terms/values_hartree")) {
            size_t nv = 0, nn = 0, stride = 0;
            double *vals = aim_h5_read_f64_flat(group, "native_energy_terms/values_hartree", &nv);
            char *names = aim_h5_h5_read_str_arr(group, "native_energy_terms/names", &nn, &stride);
            rc = AIM_ERR_PARSE;
            if (vals && names && nn == nv && nv > 0 && nv <= (size_t)INT32_MAX && stride > 0 &&
                nv <= (SIZE_MAX / (stride + 1u + sizeof(char *)))) {
                /* the names and their rows in one block: any number of terms, a name of any length */
                const size_t row = stride + 1u;
                char **ptrs = (char **)calloc(1u, nv * sizeof(char *) + nv * row);
                if (!ptrs) {
                    rc = AIM_ERR_NOMEM;
                } else {
                    char *chars = (char *)(ptrs + nv);
                    for (size_t k = 0; k < nv; ++k) {
                        size_t len = strnlen(names + k * stride, stride);
                        while (len > 0 && names[k * stride + len - 1] == ' ') --len;
                        ptrs[k] = chars + k * row;
                        memcpy(ptrs[k], names + k * stride, len);
                        ptrs[k][len] = '\0';
                    }
                    char *state = aim_h5_h5_get_str_scalar_alloc(group, "native_energy_terms/state");
                    char *identity = aim_h5_h5_get_str_scalar_alloc(group, "native_energy_terms/identity");
                    if (!state) state = (char *)calloc(1u, 1u); /* a manifest without a STATE line */
                    if (!identity) identity = (char *)calloc(1u, 1u);
                    if (!state || !identity) {
                        free(state); free(identity); free(ptrs);
                        rc = AIM_ERR_NOMEM;
                    } else {
                        out->n_terms = (int32_t)nv;
                        out->names = ptrs;
                        out->values = vals;
                        out->state = state;
                        out->identity = identity;
                        vals = NULL;
                        rc = AIM_OK;
                    }
                }
            }
            free(vals); free(names);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, group);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_import_record(const char *h5_path, aim_import_record *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t open_rc = AIM_ERR_IO, rc = AIM_ERR_IO;
    hid_t group = aim_h5_open_mol_subgroup_ro_locked(h5_path, "system", &fid, &mol, &close_mol, &open_rc);
    if (group >= 0) {
        int present = 0;
        rc = aim_h5_get_import_record(group, out, &present) ? AIM_OK : AIM_ERR_PARSE;
    } else {
        rc = open_rc != AIM_OK ? open_rc : AIM_ERR_IO;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, group);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_species_count(const char *h5_path, int32_t *n_species_out)
{
    if (!h5_path || !*h5_path || !n_species_out) return AIM_ERR_ARG;
    *n_species_out = 0;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t open_rc = AIM_ERR_IO, rc = AIM_ERR_UNSUPPORTED;
    hid_t group = aim_h5_open_mol_subgroup_ro_locked(h5_path, "multicomponent", &fid, &mol, &close_mol, &open_rc);
    if (group >= 0) {
        int32_t n = 0;
        if (aim_h5_h5_get_i32_scalar(group, "n_species", &n) && n > 0) {
            *n_species_out = n;
            rc = AIM_OK;
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, group);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_two_electron_approximation(const char *h5_path, aim_two_electron_approximation *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t rc = AIM_ERR_IO;
    hid_t group = aim_h5_open_mol_subgroup_ro_locked(h5_path, "system", &fid, &mol, &close_mol, &rc);
    if (group >= 0) rc = aim_h5_read_two_electron_approximation_group(group, out) ? AIM_OK : AIM_ERR_UNSUPPORTED;
    aim_h5_close_mol_handles(fid, mol, close_mol, group);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_one_electron_operator(const char *h5_path, aim_one_electron_operator *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t rc = AIM_ERR_IO;
    hid_t group = aim_h5_open_mol_subgroup_ro_locked(h5_path, "system", &fid, &mol, &close_mol, &rc);
    if (group >= 0) {
        rc = AIM_ERR_UNSUPPORTED;
        if (aim_h5_h5_link_exists(group, "one_electron_operator")) {
            char *body = aim_h5_h5_get_str_scalar_alloc(group, "one_electron_operator");
            /* a record that is there and cannot be read is a malformed file, not an absent declaration */
            rc = body ? aim_wfx_parse_one_electron_operator(body, body + strlen(body), out) : AIM_ERR_PARSE;
            free(body);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, group);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

/* The comparison, once the host's manifest is read */
static int32_t aim_h5_audit_manifest(const char *h5_path, const double aim_terms[4], double xc_term, double xc_limit,
                                     const char *one_electron_reason,
                                     const aim_native_energy_terms *man, aim_native_terms_audit *out)
{
    static const char *const names[4] = {"one_electron", "nuclear_repulsion", "two_electron", "small_small_model"};
    double host[4] = {NAN, NAN, NAN, NAN}, total = NAN, host_xc = NAN;
    const int xc_supplied = isfinite(xc_term) && xc_limit > 0.0;
    for (int32_t k = 0; k < man->n_terms; ++k) {
        int audited = 0;
        for (int q = 0; q < 4; ++q) if (strcmp(man->names[k], names[q]) == 0) { host[q] = man->values[k]; audited = 1; }
        if (strcmp(man->names[k], "total") == 0) { total = man->values[k]; audited = 1; }
        if (xc_supplied && strcmp(man->names[k], "exchange_correlation") == 0) { host_xc = man->values[k]; audited = 1; }
        if (!audited && man->values[k] != 0.0) {
            const size_t used = strlen(out->unevaluated), cap = sizeof(out->unevaluated);
            const size_t need = strlen(man->names[k]) + (used ? 1u : 0u);
            if (used + need + 4u <= cap) {
                (void)snprintf(out->unevaluated + used, cap - used, "%s%s", used ? "," : "", man->names[k]);
            } else if (!strstr(out->unevaluated, "...") && used + 4u <= cap) {
                /* a list that does not fit says so */
                (void)snprintf(out->unevaluated + used, cap - used, "%s...", used ? "," : "");
            }
        }
    }
    out->manifest_total = total;
    double state_e = NAN;
    const int have_state_energy = aim_h5_read_source_energy(h5_path, &state_e) == AIM_OK && isfinite(state_e);
    if (!have_state_energy || !isfinite(total) || fabs(total - state_e) > 1e-8 * fmax(1.0, fabs(state_e))) {
        /* the manifest describes the energy of the exported state: without that energy, or its own total, or with
         * a total that is another state's, no term can be assigned to the state */
        (void)snprintf(out->reason, sizeof(out->reason), "%s",
                       !have_state_energy ? "state_energy_absent"
                       : !isfinite(total) ? "manifest_state_total_absent"
                                          : "manifest_state_differs_from_exported_state");
        out->unevaluated[0] = '\0';
        return AIM_OK;
    }
    /* A host that solved with an approximated two-electron operator (density fitting, ADMM, ...) and declared it:
     * AIM evaluates that term with exact integrals, so the two terms are not the same quantity */
    aim_two_electron_approximation approx;
    const int approximated = aim_h5_read_two_electron_approximation(h5_path, &approx) == AIM_OK && approx.n_records > 0;
    if (approximated) {
        const int32_t shown = approx.n_records < AIM_TWO_ELECTRON_APPROX_MAX ? approx.n_records : AIM_TWO_ELECTRON_APPROX_MAX;
        for (int32_t k = 0; k < shown; ++k) {
            const size_t used = strlen(out->approximation);
            const char *meth = approx.method[k][0] ? approx.method[k] : "UNSPECIFIED";
            if (approx.component[k][0]) {
                (void)snprintf(out->approximation + used, sizeof(out->approximation) - used, "%s%s:%s", used ? "," : "",
                               approx.component[k], meth);
            } else {
                (void)snprintf(out->approximation + used, sizeof(out->approximation) - used, "%s%s", used ? "," : "", meth);
            }
        }
    }
    int failed = 0, unresolved = out->unevaluated[0] != '\0';
    for (int q = 0; q < 4; ++q) {
        const double r = aim_terms[q] - host[q];
        if (q == 2 && approximated && isfinite(host[q]) && host[q] != 0.0) {
            /* not judged, whatever AIM supplied: the difference is the approximation's, reported for information */
            if (isfinite(r)) out->approximation_difference = r;
            (void)snprintf(out->two_electron_reason, sizeof(out->two_electron_reason), "%s",
                           "two_electron_approximation_not_evaluated");
            unresolved = 1;
            continue;
        }
        if (isfinite(r)) {
            out->residual[q] = r;
            if (fabs(r) > 1e-6) failed = 1;
        } else if (isfinite(host[q]) && host[q] != 0.0) {
            size_t used = strlen(out->aim_unavailable);
            (void)snprintf(out->aim_unavailable + used, sizeof(out->aim_unavailable) - used, "%s%s", used ? "," : "",
                           names[q]);
            unresolved = 1;
        }
    }
    if (one_electron_reason && strstr(out->aim_unavailable, "one_electron")) {
        (void)snprintf(out->one_electron_reason, sizeof(out->one_electron_reason), "%s", one_electron_reason);
    }
    if (xc_supplied) {
        /* a quadrature, not an analytic integral: held to the limit the caller derived, not to 1e-6 hartree */
        if (isfinite(host_xc)) {
            out->xc_residual = xc_term - host_xc;
            out->xc_limit = xc_limit;
            if (fabs(out->xc_residual) > xc_limit) failed = 1;
        } else {
            size_t used = strlen(out->aim_unavailable);
            (void)snprintf(out->aim_unavailable + used, sizeof(out->aim_unavailable) - used, "%sexchange_correlation",
                           used ? "," : "");
            unresolved = 1;
        }
    }
    out->status = failed ? AIM_NATIVE_TERMS_FAILED : (unresolved ? AIM_NATIVE_TERMS_UNRESOLVED : AIM_NATIVE_TERMS_PASSED);
    return AIM_OK;
}

int32_t aim_h5_audit_native_terms_ks(
    const char *h5_path, const double aim_terms[4], double xc_term, double xc_limit,
    const char *one_electron_reason, aim_native_terms_audit *out)
{
    if (!h5_path || !*h5_path || !aim_terms || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->manifest_total = NAN;
    out->approximation_difference = NAN;
    out->xc_residual = NAN;
    out->xc_limit = NAN;
    for (int q = 0; q < 4; ++q) out->residual[q] = NAN;
    out->status = AIM_NATIVE_TERMS_UNRESOLVED;
    aim_native_energy_terms man;
    if (aim_h5_read_native_energy_terms(h5_path, &man) != AIM_OK || man.n_terms <= 0) {
        aim_native_energy_terms_free(&man);
        (void)snprintf(out->reason, sizeof(out->reason), "host_energy_manifest_absent");
        return AIM_OK;
    }
    const int32_t rc = aim_h5_audit_manifest(h5_path, aim_terms, xc_term, xc_limit, one_electron_reason, &man, out);
    aim_native_energy_terms_free(&man);
    return rc;
}

int32_t aim_h5_audit_native_terms(
    const char *h5_path, const double aim_terms[4], const char *one_electron_reason, aim_native_terms_audit *out)
{
    if (!h5_path || !*h5_path || !aim_terms || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    out->manifest_total = NAN;
    out->approximation_difference = NAN;
    out->xc_residual = NAN;
    out->xc_limit = NAN;
    for (int q = 0; q < 4; ++q) out->residual[q] = NAN;
    out->status = AIM_NATIVE_TERMS_UNRESOLVED;

    aim_native_energy_terms man;
    if (aim_h5_read_native_energy_terms(h5_path, &man) != AIM_OK || man.n_terms <= 0) {
        /* without a host manifest the native total cannot be localized term by term */
        aim_native_energy_terms_free(&man);
        (void)snprintf(out->reason, sizeof(out->reason), "host_energy_manifest_absent");
        return AIM_OK;
    }
    const int32_t rc = aim_h5_audit_manifest(h5_path, aim_terms, NAN, 0.0, one_electron_reason, &man, out);
    aim_native_energy_terms_free(&man);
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
            int shaped = aim_h5_h5_get_dset_dims(gsub, matrix_name, &rk, dims, &tot) && (rk == 2 || rk == 3);
            if (shaped && (dims[0] > INT32_MAX || dims[1] > INT32_MAX || dims[2] > INT32_MAX)) {
                rc = AIM_ERR_RANGE;
            } else if (shaped) {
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
                    size_t un = (size_t)n_basis, n2 = 0, n4 = 0;
                    if (!aim_h5_size_mul(un, un, &n2) || !aim_h5_size_mul(n2, n2, &n4) ||
                        n4 > SIZE_MAX / sizeof(double)) {
                        rc = AIM_ERR_RANGE;
                    } else {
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
                        int have_n_fit = aim_h5_h5_get_i32_scalar(g2e, "n_fit", &n_fit);
                        if (!have_n_fit || n_fit <= 0 || !B) {
                            rc = AIM_ERR_PARSE;
                        } else if (n2 > (size_t)INT32_MAX) {
                            rc = AIM_ERR_RANGE;
                        } else if (n2 > SIZE_MAX / (size_t)n_fit || nf != (size_t)n_fit * n2) {
                            rc = AIM_ERR_PARSE;
                        } else {
                            rc = aim_dgemm(1, 0, (int32_t)n2, (int32_t)n2, n_fit,
                                           1.0, B, B, 0.0, eri_out);
                        }
                        free(B);
                    }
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
    if (ok) aim_h5_label_aom_outputs(-1, mol); /* integrals/atomic_overlap */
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

    /* the core energy is the classical repulsion of the Hamiltonian the host solved: the nuclei with each other and
     * with the external point charges, not the charges among themselves (CONVENTIONS.md 4.2) */
    double vnn = 0.0, vnn_external = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        for (int32_t b = a + 1; b < nat; ++b) {
            double dx = wfn->atom_xyz[3 * a + 0] - wfn->atom_xyz[3 * b + 0];
            double dy = wfn->atom_xyz[3 * a + 1] - wfn->atom_xyz[3 * b + 1];
            double dz = wfn->atom_xyz[3 * a + 2] - wfn->atom_xyz[3 * b + 2];
            double r = sqrt(dx * dx + dy * dy + dz * dz);
            if (!(r > 1e-12)) return AIM_ERR_RANGE;
        }
    }
    {
        int32_t rep_rc = aim_center_repulsion(nat, wfn->atomic_Z, wfn->atom_xyz, wfn->center_role, &vnn,
                                              &vnn_external, NULL);
        if (rep_rc != AIM_OK) return rep_rc;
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

static int aim_h5_scene_project_status(const char *status)
{
    return strcmp(status, "completed") == 0 || strcmp(status, "completed_with_warning") == 0 ||
           strcmp(status, "graph_completed") == 0 || strcmp(status, "graph_completed_with_warning") == 0;
}

static int aim_h5_scene_cp_valid(const aim_cp *cp)
{
    if (!cp || cp->rank != 3 || cp->local_test_passed != 1 ||
        !isfinite(cp->rho) || !(cp->rho > 0.0) ||
        !isfinite(cp->grad_norm) || cp->grad_norm < 0.0 ||
        !isfinite(cp->laplacian) || !isfinite(cp->krawczyk_radius) || cp->krawczyk_radius < 0.0) return 0;
    int32_t n_pos = 0, n_neg = 0;
    for (int32_t d = 0; d < 3; ++d) {
        if (!isfinite(cp->xyz[d]) || !isfinite(cp->hess_eig[d]) || cp->hess_eig[d] == 0.0) return 0;
        if (cp->hess_eig[d] > 0.0) ++n_pos;
        else ++n_neg;
    }
    if (cp->hess_eig[0] > cp->hess_eig[1] || cp->hess_eig[1] > cp->hess_eig[2]) return 0;
    return cp->signature == n_pos - n_neg &&
           ((cp->signature == -3 && cp->type == AIM_CP_ATTRACTOR) ||
            (cp->signature == -1 && cp->type == AIM_CP_BOND) ||
            (cp->signature == 1 && cp->type == AIM_CP_RING) ||
            (cp->signature == 3 && cp->type == AIM_CP_CAGE));
}

int32_t aim_h5_read_project_nuclei(
    const char *h5_path, int32_t *n_out, double **atomic_numbers_out, double **xyz_out)
{
    if (!h5_path || !*h5_path || !n_out || !atomic_numbers_out || !xyz_out) return AIM_ERR_ARG;
    *n_out = 0;
    *atomic_numbers_out = NULL;
    *xyz_out = NULL;
    aim_h5_io_lock();
    H5E_auto2_t old_f = NULL; void *old_c = NULL;
    aim_h5_silence_h5_errors_begin(&old_f, &old_c);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t ggeom = aim_h5_open_mol_subgroup_ro_locked(h5_path, "geometry", &fid, &mol, &close_mol, &open_rc);
    int32_t rc = ggeom >= 0 ? AIM_ERR_PARSE : (fid >= 0 ? AIM_ERR_UNSUPPORTED : open_rc);
    double *z = NULL, *xyz = NULL;
    if (ggeom >= 0) {
        size_t n_z = 0, n_xyz = 0;
        int rank = 0;
        hsize_t dims[8] = {0};
        z = aim_h5_h5_read_f64_all(ggeom, "atomic_numbers", NULL, NULL, &n_z);
        xyz = aim_h5_h5_read_f64_all(ggeom, "coordinates_bohr", &rank, dims, &n_xyz);
        if (z && xyz && n_z > 0 && n_z <= (size_t)INT32_MAX && rank == 2 && dims[0] == (hsize_t)n_z && dims[1] == 3 &&
            n_xyz == 3u * n_z && aim_all_finite(z, n_z) && aim_all_finite(xyz, n_xyz)) {
            *n_out = (int32_t)n_z;
            *atomic_numbers_out = z;
            *xyz_out = xyz;
            z = xyz = NULL;
            rc = AIM_OK;
        }
    }
    free(z);
    free(xyz);
    aim_h5_close_mol_handles(fid, mol, close_mol, ggeom);
    aim_h5_silence_h5_errors_end(old_f, old_c);
    aim_h5_io_unlock();
    return rc;
}

/* Read only a completed scalar/Pauli-2c rho topology with a complete report and intact CP records. Files without
 * this compatible saved form retain the historical scene path, which searches the loaded WFN. */
int32_t aim_h5_read_completed_scene_topology(
    const char *h5_spec, aim_cp **cps_out, int32_t *n_cps_out,
    int32_t *saved_out, int32_t *eval_mode_out, int32_t *pauli_2c_out)
{
    if (!h5_spec || !*h5_spec || !cps_out || !n_cps_out || !saved_out || !eval_mode_out || !pauli_2c_out)
        return AIM_ERR_ARG;
    *cps_out = NULL;
    *n_cps_out = 0;
    *saved_out = 0;
    *eval_mode_out = -1;
    *pauli_2c_out = 0;
    if (!aim_is_h5_file(h5_spec)) return AIM_ERR_IO;

    char project_status[64] = {0};
    char effective_id[AIM_H5_SELECTOR_ID_CAP] = {0};
    char representation_id[AIM_H5_SELECTOR_REPRESENTATION_CAP] = {0};
    char eval_mode[32] = {0};
    int32_t report_present = -1;
    int32_t n_cps_meta = -1;
    aim_cp_search_report report_meta;
    memset(&report_meta, 0, sizeof(report_meta));

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_spec, "aim", &fid, &mol, &close_mol, &open_rc);
    int32_t rc = AIM_OK;
    if (g_aim >= 0) {
        if (!aim_h5_h5_get_str_scalar(g_aim, "status", project_status, sizeof(project_status)) ||
            !aim_h5_scene_project_status(project_status)) {
            /* Raw H5 containers and incomplete/legacy projects keep the existing fresh-search behavior. */
            rc = AIM_OK;
        } else {
            int selector_compatible = 0;
            hid_t g_selector = aim_h5_h5_group_open_opt(g_aim, "selector");
            if (g_selector >= 0) {
                int selector_ok = aim_h5_h5_get_str_scalar(
                        g_selector, "effective_id", effective_id, sizeof(effective_id)) &&
                    aim_h5_h5_get_str_scalar(
                        g_selector, "representation_id", representation_id, sizeof(representation_id));
                if (selector_ok && strcmp(effective_id, "rho") == 0 &&
                    (strcmp(representation_id, "scalar") == 0 ||
                     strcmp(representation_id, "pauli_2c") == 0)) {
                    if (!aim_h5_h5_get_str_scalar(g_aim, "eval_mode", eval_mode, sizeof(eval_mode))) {
                        rc = AIM_ERR_PARSE;
                    } else if (strcmp(eval_mode, "exact") == 0 || strcmp(eval_mode, "df_polish") == 0) {
                        *eval_mode_out = strcmp(eval_mode, "exact") == 0 ? AIM_DF_MODE_EXACT : AIM_DF_MODE_POLISH;
                        *pauli_2c_out = strcmp(representation_id, "pauli_2c") == 0;
                        selector_compatible = 1;
                    } else if (strcmp(eval_mode, "df_only") == 0) {
                        *eval_mode_out = AIM_DF_MODE_ONLY;
                        *pauli_2c_out = strcmp(representation_id, "pauli_2c") == 0;
                        selector_compatible = 1;
                    } else {
                        rc = AIM_ERR_PARSE;
                    }
                }
                H5Gclose(g_selector);
            }

            if (rc == AIM_OK && selector_compatible) {
                hid_t gtop = aim_h5_h5_group_open_opt(g_aim, "topology");
                if (gtop < 0) {
                    rc = AIM_ERR_PARSE;
                } else {
                    int32_t have_report = aim_h5_h5_get_i32_scalar(gtop, "report_present", &report_present);
                    int32_t have_count = aim_h5_h5_get_i32_scalar(gtop, "n_cps", &n_cps_meta);
                    if (!have_count || n_cps_meta < 0) {
                        rc = AIM_ERR_PARSE;
                        H5Gclose(gtop);
                    } else if (!have_report) {
                        /* Older project files have no report-presence marker, so their topology is not trusted. */
                        report_present = 0;
                        H5Gclose(gtop);
                    } else if (report_present != 0 && report_present != 1) {
                        rc = AIM_ERR_PARSE;
                        H5Gclose(gtop);
                    } else if (report_present == 1) {
                        int rank = 0;
                        hsize_t dims[8] = {0};
                        size_t n_counts = 0;
                        int32_t *counts = aim_h5_h5_read_i32_all(gtop, "counts_nbrc", &rank, dims, &n_counts);
                        int32_t status_flags = 0, n_found = 0, n_written = 0;
                        int32_t n_degenerate = 0, n_local_failed = 0, rounds = 0, n_new = 0, source_status = 0;
                        int64_t n_seeds = 0, n_unconverged = 0, n_left = 0, n_below = 0;
                        int32_t scalars_ok =
                            aim_h5_h5_get_i32_scalar(gtop, "status_flags", &status_flags) &&
                            aim_h5_h5_get_i32_scalar(gtop, "n_found", &n_found) &&
                            aim_h5_h5_get_i32_scalar(gtop, "n_written", &n_written) &&
                            aim_h5_h5_get_i32_scalar(gtop, "n_degenerate", &n_degenerate) &&
                            aim_h5_h5_get_i32_scalar(gtop, "n_local_test_failed", &n_local_failed) &&
                            aim_h5_h5_get_i32_scalar(gtop, "rounds", &rounds) &&
                            aim_h5_h5_get_i32_scalar(gtop, "n_new_last_round", &n_new) &&
                            aim_h5_h5_get_i32_scalar(gtop, "source_status", &source_status) &&
                            aim_h5_h5_get_i32_scalar(gtop, "poincare_hopf_euler", &report_meta.euler) &&
                            aim_h5_h5_get_i64_scalar(gtop, "n_seeds", &n_seeds) &&
                            aim_h5_h5_get_i64_scalar(gtop, "n_unconverged", &n_unconverged) &&
                            aim_h5_h5_get_i64_scalar(gtop, "n_left_region", &n_left) &&
                            aim_h5_h5_get_i64_scalar(gtop, "n_below_floor", &n_below);
                        if (!counts || rank != 1 || dims[0] != (hsize_t)4 || n_counts != 4 || !scalars_ok) {
                            rc = AIM_ERR_PARSE;
                        } else {
                            for (int32_t k = 0; k < 4; ++k) report_meta.counts_nbrc[k] = counts[k];
                            report_meta.status_flags = status_flags;
                            report_meta.n_found = n_found;
                            report_meta.n_written = n_written;
                            report_meta.n_degenerate = n_degenerate;
                            report_meta.n_local_test_failed = n_local_failed;
                            report_meta.rounds = rounds;
                            report_meta.n_new_last_round = n_new;
                            report_meta.source_status = source_status;
                            report_meta.n_seeds = n_seeds;
                            report_meta.n_unconverged = n_unconverged;
                            report_meta.n_left_region = n_left;
                            report_meta.n_below_floor = n_below;
                        }
                        free(counts);
                        H5Gclose(gtop);
                    } else {
                        H5Gclose(gtop);
                    }
                }
            } else if (rc == AIM_OK) {
                /* A different stored selector/representation is not this scene's evaluator; keep the old path. */
                report_present = 0;
            }
        }
    } else if (fid < 0 && open_rc != AIM_ERR_UNSUPPORTED) {
        rc = open_rc;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (rc != AIM_OK || report_present != 1) return rc;

    int32_t n_read = 0;
    aim_cp_search_report report = {0};
    rc = aim_h5_read_topology(h5_spec, &n_read, 0, NULL, &report);
    if (rc != AIM_OK) return rc;
    if (n_read != n_cps_meta || n_read <= 0 || report.status_flags != report_meta.status_flags ||
        report.n_found != report_meta.n_found || report.n_written != report_meta.n_written ||
        report.euler != report_meta.euler || report.n_degenerate != report_meta.n_degenerate ||
        report.n_local_test_failed != report_meta.n_local_test_failed || report.rounds != report_meta.rounds ||
        report.n_new_last_round != report_meta.n_new_last_round ||
        report.source_status != report_meta.source_status ||
        report.n_seeds != report_meta.n_seeds || report.n_unconverged != report_meta.n_unconverged ||
        report.n_left_region != report_meta.n_left_region || report.n_below_floor != report_meta.n_below_floor ||
        memcmp(report.counts_nbrc, report_meta.counts_nbrc, sizeof(report.counts_nbrc)) != 0) return AIM_ERR_PARSE;

    int64_t count_sum = 0;
    int32_t derived_counts[4] = {0, 0, 0, 0};
    for (int32_t k = 0; k < 4; ++k) {
        if (report.counts_nbrc[k] < 0) return AIM_ERR_PARSE;
        count_sum += report.counts_nbrc[k];
    }
    const int64_t euler_from_counts = (int64_t)report.counts_nbrc[0] - report.counts_nbrc[1] +
                                      report.counts_nbrc[2] - report.counts_nbrc[3];
    if (report.status_flags != 0 || report.source_status != 0 || report.n_found != n_read ||
        report.n_written != n_read || report.n_local_test_failed != 0 ||
        count_sum != n_read || euler_from_counts != report.euler || report.euler != 1) return AIM_ERR_CONVERGE;

    aim_cp *saved = (aim_cp *)calloc((size_t)n_read, sizeof(*saved));
    if (!saved) return AIM_ERR_NOMEM;
    int32_t n_loaded = 0;
    aim_cp_search_report loaded_report = {0};
    rc = aim_h5_read_topology(h5_spec, &n_loaded, n_read, saved, &loaded_report);
    if (rc != AIM_OK || n_loaded != n_read || loaded_report.status_flags != report.status_flags ||
        loaded_report.n_found != report.n_found || loaded_report.n_written != report.n_written ||
        loaded_report.euler != report.euler || loaded_report.n_degenerate != report.n_degenerate ||
        loaded_report.n_local_test_failed != report.n_local_test_failed || loaded_report.rounds != report.rounds ||
        loaded_report.n_new_last_round != report.n_new_last_round ||
        loaded_report.source_status != report.source_status || loaded_report.n_seeds != report.n_seeds ||
        loaded_report.n_unconverged != report.n_unconverged || loaded_report.n_left_region != report.n_left_region ||
        loaded_report.n_below_floor != report.n_below_floor ||
        memcmp(loaded_report.counts_nbrc, report.counts_nbrc, sizeof(report.counts_nbrc)) != 0) {
        free(saved);
        return rc != AIM_OK ? rc : AIM_ERR_PARSE;
    }
    int valid = 1;
    for (int32_t i = 0; i < n_read; ++i) {
        if (!aim_h5_scene_cp_valid(&saved[i])) {
            valid = 0;
            break;
        }
        int32_t index = saved[i].signature == -3 ? 0 : saved[i].signature == -1 ? 1 :
                        saved[i].signature == 1 ? 2 : 3;
        ++derived_counts[index];
    }
    if (!valid || memcmp(derived_counts, report.counts_nbrc, sizeof(derived_counts)) != 0) {
        free(saved);
        return AIM_ERR_PARSE;
    }
    *cps_out = saved;
    *n_cps_out = n_read;
    *saved_out = 1;
    return AIM_OK;
}

static int32_t aim_h5_write_basins_with_energy_errors(
    const char *h5_path, int32_t n_atoms, const aim_atom_result *atoms,
    const aim_basin_error *errors_opt, int32_t has_bie,
    const double *radial_error_E, const double *angular_error_E)
{
    if (!h5_path || !*h5_path || n_atoms <= 0 || !atoms || (!radial_error_E != !angular_error_E))
        return AIM_ERR_ARG;
    if ((size_t)n_atoms > SIZE_MAX / sizeof(*atoms) ||
        (errors_opt && (size_t)n_atoms > SIZE_MAX / sizeof(*errors_opt))) return AIM_ERR_RANGE;
    int energy_errors_present = has_bie && radial_error_E;
    if (energy_errors_present) {
        for (int32_t a = 0; a < n_atoms; ++a) {
            const double radial = radial_error_E[a], angular = angular_error_E[a];
            if ((!isnan(radial) && (!isfinite(radial) || radial < 0.0)) ||
                (!isnan(angular) && (!isfinite(angular) || angular < 0.0))) return AIM_ERR_RANGE;
            if (isnan(radial) || isnan(angular)) energy_errors_present = 0;
        }
    }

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
    int32_t bie_flag = has_bie ? 1 : 0;
    int ok = (gbas >= 0) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_basins", 1) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_bie", bie_flag) &&
             aim_h5_h5_replace_i32_scalar(gbas, "n_atoms", n_atoms) &&
             aim_h5_h5_replace_i32_scalar(gbas, "has_bie", bie_flag) &&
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
    double *Vi = (double *)malloc(n * sizeof(double));
    double *Ei = (double *)malloc(n * sizeof(double));
    double *dVs = (double *)malloc(n * sizeof(double));
    double *lam = (double *)malloc(n * sizeof(double));
    int32_t *host = (int32_t *)malloc(n * sizeof(int32_t));
    int any_host = 0;
    if (!aidx || !nz || !ctr || !N || !q || !dip || !vol || !G || !K || !L || !Vi || !Ei || !dVs || !lam || !host) {
        ok = 0;
        rc = AIM_ERR_NOMEM;
    } else if (ok) {
        for (size_t i = 0; i < n; ++i) {
            aidx[i] = atoms[i].atom_index;
            host[i] = atoms[i].host_basin;
            if (host[i] != 0) any_host = 1;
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
            Vi[i] = atoms[i].V_BIE;
            Ei[i] = atoms[i].E_BIE;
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
             aim_h5_h5_replace_f64_arr(gbas, "V_BIE", 1, d1, Vi) &&
             aim_h5_h5_replace_f64_arr(gbas, "E_BIE", 1, d1, Ei) &&
             aim_h5_h5_replace_f64_arr(gbas, "dV_surf", 1, d1, dVs) &&
             aim_h5_h5_replace_f64_arr(gbas, "lambda_loc", 1, d1, lam);
        /* K3 host column, present only when some nucleus lies in the basin of another attractor */
        if (ok && any_host) ok = aim_h5_h5_replace_i32_arr(gbas, "host_basin", 1, d1, host);
    }
    free(aidx); free(nz); free(ctr); free(N); free(q); free(dip); free(vol);
    free(G); free(K); free(L); free(Vi); free(Ei); free(dVs); free(lam); free(host);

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

    if (ok && energy_errors_present) {
        hsize_t dims[1] = {(hsize_t)n};
        ok = aim_h5_h5_replace_f64_arr(gbas, "radial_error_E_estimate", 1, dims, radial_error_E) &&
             aim_h5_h5_replace_f64_arr(gbas, "angular_error_E_estimate", 1, dims, angular_error_E) &&
             aim_h5_h5_replace_i32_scalar(gbas, "energy_error_estimates_certified", 0) &&
             aim_h5_h5_replace_str_scalar(gbas, "energy_error_estimate_method", "embedded_gauss_kronrod_difference") &&
             aim_h5_h5_replace_i32_scalar(gbas, "energy_error_estimates_present", 1);
    }
    if (ok && !bie_flag && aim_h5_h5_link_exists(g_aim, "bie"))
        ok = H5Ldelete(g_aim, "bie", H5P_DEFAULT) >= 0;
    if (ok && aim_h5_h5_link_exists(g_aim, "iqa"))
        ok = H5Ldelete(g_aim, "iqa", H5P_DEFAULT) >= 0; /* pre-0.0.2 name of the same group */
    if (gbas >= 0) H5Gclose(gbas);
    if (ok) aim_h5_label_aom_outputs(g_aim, mol); /* lambda_loc where it is not NaN */
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    if (rc == AIM_OK) {
        rc = has_bie ? aim_h5_write_bie_status(h5_path, "available", "")
                     : aim_h5_write_bie_status(h5_path, NULL, NULL);
    }
    return rc;
}

int32_t aim_h5_write_basins(
    const char *h5_path, int32_t n_atoms, const aim_atom_result *atoms,
    const aim_basin_error *errors_opt, int32_t has_bie)
{
    return aim_h5_write_basins_with_energy_errors(h5_path, n_atoms, atoms, errors_opt, has_bie, NULL, NULL);
}

static int aim_h5_read_optional_flag(hid_t group, const char *field, int32_t *flag)
{
    *flag = 0;
    return !aim_h5_h5_link_exists(group, field) ||
           (aim_h5_h5_get_i32_scalar(group, field, flag) && (*flag == 0 || *flag == 1));
}

static int32_t aim_h5_read_basin_errors(hid_t group, size_t count, aim_basin_error *errors)
{
    const char *const columns[] = {"radial_error_N", "radial_error_L", "n_points", "n_unconverged_panels"};
    for (size_t i = 0; i < sizeof(columns) / sizeof(columns[0]); ++i) {
        int rank = 0;
        size_t length = 0;
        if (!aim_h5_h5_get_dset_dims(group, columns[i], &rank, NULL, &length) ||
            rank != 1 || length != count) return AIM_ERR_PARSE;
    }
    double *en = aim_h5_h5_read_f64_all(group, columns[0], NULL, NULL, NULL);
    double *el = aim_h5_h5_read_f64_all(group, columns[1], NULL, NULL, NULL);
    int64_t *points = aim_h5_h5_read_i64_all(group, columns[2], NULL, NULL, NULL);
    int32_t *panels = aim_h5_h5_read_i32_all(group, columns[3], NULL, NULL, NULL);
    int ok = en && el && points && panels;
    for (size_t i = 0; ok && i < count; ++i) {
        /* Periodic grid integration has no radial error estimate. */
        ok = !(en[i] < 0 || el[i] < 0 || isinf(en[i]) || isinf(el[i])) &&
             points[i] >= 0 && panels[i] >= 0;
    }
    if (ok) {
        for (size_t i = 0; i < count; ++i) {
            errors[i].radial_error_N = en[i];
            errors[i].radial_error_L = el[i];
            errors[i].n_points = points[i];
            errors[i].n_unconverged_panels = panels[i];
        }
    }
    free(en); free(el); free(points); free(panels);
    return ok ? AIM_OK : AIM_ERR_PARSE;
}

int32_t aim_h5_read_basins(
    const char *h5_path, int32_t *n_atoms_out, int32_t *has_bie_out, int32_t max_atoms,
    aim_atom_result *atoms_out, aim_basin_error *errors_out)
{
    if (!h5_path || !*h5_path || !n_atoms_out || ((atoms_out || errors_out) && max_atoms < 0)) return AIM_ERR_ARG;
    *n_atoms_out = 0;
    if (has_bie_out) *has_bie_out = 0;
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
        int32_t nat = 0, hbie = 0, epres = 0;
        char cnb_hb[32], cnb_v[32], cnb_e[32];
        if (!aim_h5_h5_get_i32_scalar(gbas, "n_atoms", &nat) || nat <= 0 ||
            !aim_h5_read_optional_flag(gbas, aim_h5_compat_name(gbas, "has_bie", cnb_hb, sizeof(cnb_hb)), &hbie) ||
            !aim_h5_read_optional_flag(gbas, "errors_present", &epres)) {
            rc = AIM_ERR_PARSE;
        } else {
            *n_atoms_out = nat;
            if (has_bie_out) *has_bie_out = hbie ? 1 : 0;
            rc = AIM_OK;
            if (((atoms_out || errors_out) && max_atoms < nat) ||
                (atoms_out && (size_t)nat > SIZE_MAX / sizeof(*atoms_out)) ||
                (errors_out && (size_t)nat > SIZE_MAX / sizeof(*errors_out))) {
                rc = AIM_ERR_RANGE;
            }
            if (rc == AIM_OK && atoms_out) {
                size_t n = (size_t)nat;
                size_t n_ai = 0, n_nz = 0, n_ctr = 0, n_N = 0, n_q = 0, n_dip = 0, n_vol = 0;
                size_t n_G = 0, n_K = 0, n_L = 0, n_Vi = 0, n_Ei = 0, n_dV = 0, n_lam = 0;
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
                double *Vi = aim_h5_h5_read_f64_all(gbas, aim_h5_compat_name(gbas, "V_BIE", cnb_v, sizeof(cnb_v)), NULL, NULL, &n_Vi);
                double *Ei = aim_h5_h5_read_f64_all(gbas, aim_h5_compat_name(gbas, "E_BIE", cnb_e, sizeof(cnb_e)), NULL, NULL, &n_Ei);
                double *dVs = aim_h5_h5_read_f64_all(gbas, "dV_surf", NULL, NULL, &n_dV);
                double *lam = aim_h5_h5_read_f64_all(gbas, "lambda_loc", NULL, NULL, &n_lam);
                if (!aidx || !nz || !ctr || !N || !q || !dip || !vol || !G || !K || !L || !Vi || !Ei || !dVs || !lam ||
                    n_ai != n || n_nz != n || n_ctr != 3 * n || n_N != n || n_q != n || n_dip != 3 * n ||
                    n_vol != n || n_G != n || n_K != n || n_L != n || n_Vi != n ||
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
                        atoms_out[i].reserved_energy = NAN;
                        atoms_out[i].V_BIE = Vi[i];
                        atoms_out[i].E_BIE = Ei[i];
                        atoms_out[i].dV_surf = dVs[i];
                        atoms_out[i].lambda_loc = lam[i];
                    }
                }
                free(aidx); free(nz); free(ctr); free(N); free(q); free(dip); free(vol);
                free(G); free(K); free(L); free(Vi); free(Ei); free(dVs); free(lam);
                if (rc == AIM_OK) {
                    for (size_t i = 0; i < n; ++i) atoms_out[i].host_basin = 0;
                    if (aim_h5_h5_link_exists(gbas, "host_basin")) {
                        size_t n_host = 0;
                        int32_t *host = aim_h5_h5_read_i32_all(gbas, "host_basin", NULL, NULL, &n_host);
                        if (!host || n_host != n) rc = AIM_ERR_PARSE;
                        else for (size_t i = 0; i < n; ++i) atoms_out[i].host_basin = host[i];
                        free(host);
                    }
                }
            }
            if (rc == AIM_OK && errors_out) {
                if (epres) rc = aim_h5_read_basin_errors(gbas, (size_t)nat, errors_out);
                else memset(errors_out, 0, sizeof(*errors_out) * (size_t)nat);
            }
        }
        H5Gclose(gbas);
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

/* 1 when the import record of the molecule root `mol` says that the caller declared the state a single Hartree-Fock determinant */
static int aim_h5_declared_determinant(hid_t mol)
{
    hid_t gs = aim_h5_h5_group_open_opt(mol, "system");
    if (gs < 0) return 0;
    aim_import_record rec;
    int present = 0;
    const int yes = aim_h5_get_import_record(gs, &rec, &present) && present && rec.declared_determinant == 1;
    H5Gclose(gs);
    return yes;
}

int32_t aim_h5_write_bie(const char *h5_path, const aim_h5_bie_data *bie)
{
    if (!h5_path || !*h5_path || !bie || bie->n_atoms <= 0) return AIM_ERR_ARG;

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
    aim_h5_h5_delete_if_exists(g_aim, "bie");
    aim_h5_h5_delete_if_exists(g_aim, "iqa"); /* pre-0.0.2 name of the same group */
    hid_t gbie = aim_h5_h5_group_create(g_aim, "bie");
    int ok = (gbie >= 0) &&
             aim_h5_h5_replace_i32_scalar(g_aim, "has_bie", 1) &&
             aim_h5_h5_replace_i32_scalar(gbie, "n_atoms", bie->n_atoms) &&
             aim_h5_h5_replace_i32_scalar(gbie, "is_four_component", bie->is_four_component ? 1 : 0);
    /* a Molden state names no method: the pair density of its energies is the one that the caller declared at the import */
    if (ok && aim_h5_declared_determinant(mol)) {
        ok = aim_h5_h5_replace_str_scalar(gbie, "pair_density_basis", "user_declared_single_determinant");
    }

    size_t n = (size_t)bie->n_atoms;
    hsize_t d1[1] = {(hsize_t)n};
    hsize_t d2[2] = {(hsize_t)n, (hsize_t)n};
    if (ok && bie->e_intra)               ok = aim_h5_h5_replace_f64_arr(gbie, "e_intra", 1, d1, bie->e_intra);
    if (ok && bie->e_inter_matrix)        ok = aim_h5_h5_replace_f64_arr(gbie, "e_inter_matrix", 2, d2, bie->e_inter_matrix);
    if (ok && bie->v_coul_matrix)         ok = aim_h5_h5_replace_f64_arr(gbie, "v_coul_matrix", 2, d2, bie->v_coul_matrix);
    if (ok && bie->v_xc_matrix)           ok = aim_h5_h5_replace_f64_arr(gbie, "v_xc_matrix", 2, d2, bie->v_xc_matrix);
    if (ok && bie->v_gaunt_matrix)        ok = aim_h5_h5_replace_f64_arr(gbie, "v_gaunt_matrix", 2, d2, bie->v_gaunt_matrix);
    if (ok && bie->v_breit_retard_matrix) ok = aim_h5_h5_replace_f64_arr(gbie, "v_breit_retard_matrix", 2, d2, bie->v_breit_retard_matrix);
    if (ok && bie->v_nuc_rep_matrix)      ok = aim_h5_h5_replace_f64_arr(gbie, "v_nuc_rep_matrix", 2, d2, bie->v_nuc_rep_matrix);

    if (ok && bie->atoms_4c) {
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
                const aim_4c_atom_bie *a = &bie->atoms_4c[i];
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
            ok = aim_h5_h5_replace_i32_arr(gbie, "4c_converged", 1, d1, conv) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_T_dirac", 1, d1, td) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ne_self", 1, d1, vns) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ne_other", 1, d1, vno) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ne_total", 1, d1, vnt) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_nn_half", 1, d1, vnn) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_coulomb_hartree", 1, d1, vch) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_coulomb_xc", 1, d1, vcx) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_coulomb_total", 1, d1, vct) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_gaunt_hartree", 1, d1, vgh) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_gaunt_xc", 1, d1, vgx) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_gaunt_total", 1, d1, vgt) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_breit_retard_hartree", 1, d1, vbh) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_breit_retard_xc", 1, d1, vbx) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_breit_retard_total", 1, d1, vbr) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_breit_total", 1, d1, vbt) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_E_coulomb", 1, d1, ec) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_E_dcg", 1, d1, edcg) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_E_dcb", 1, d1, edcb) &&
                 aim_h5_h5_replace_f64_arr(gbie, "4c_lambda_loc", 1, d1, lam);
        }
        free(conv); free(td); free(vns); free(vno); free(vnt); free(vnn);
        free(vch); free(vcx); free(vct); free(vgh); free(vgx); free(vgt);
        free(vbh); free(vbx); free(vbr); free(vbt); free(ec); free(edcg); free(edcb); free(lam);
    }

    if (ok && bie->report_4c) {
        const aim_4c_bie_report *r = bie->report_4c;
        ok = aim_h5_h5_replace_i32_scalar(gbie, "4c_xc_tier", r->xc_tier) &&
             aim_h5_h5_replace_i32_scalar(gbie, "4c_finite_nucleus", r->finite_nucleus) &&
             aim_h5_h5_replace_i32_scalar(gbie, "4c_closure_verified", r->closure_verified) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_N", r->sum_N) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_T_dirac", r->sum_T_dirac) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_V_ne", r->sum_V_ne) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_V_nn", r->sum_V_nn) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_V_ee_coulomb", r->sum_V_ee_coulomb) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_V_ee_gaunt", r->sum_V_ee_gaunt) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_V_ee_breit_retard", r->sum_V_ee_breit_retard) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_V_ee_breit_total", r->sum_V_ee_breit_total) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_E_coulomb", r->sum_E_coulomb) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_E_dcg", r->sum_E_dcg) &&
             aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_E_dcb", r->sum_E_dcb);
    }

    if (gbie >= 0) H5Gclose(gbie);
    if (ok) aim_h5_label_aom_outputs(g_aim, mol); /* 4c_lambda_loc where it is not NaN */
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    return rc;
}

static int32_t aim_h5_write_1c_bie_components(
    const char *h5_path, const aim_h5_1c_bie_components *components)
{
    if (!h5_path || !*h5_path || !components || components->n_basins <= 0 ||
        !components->v_ne_electron || !components->v_ee_hartree || !components->v_ee_xc ||
        !components->v_nn_half || !components->error_v_ee_hartree || !components->error_v_ee_xc ||
        !components->error_estimate_available || !components->vee_converged || !components->method ||
        (size_t)components->n_basins > SIZE_MAX / sizeof(double) ||
        (size_t)components->n_basins > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_ARG;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1, gbie = -1;
    int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    char cnb_grp[8];
    if (g_aim >= 0) gbie = aim_h5_h5_group_open_opt(g_aim, aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp)));
    if (gbie < 0 && rc == AIM_OK) rc = AIM_ERR_PARSE;
    int ok = gbie >= 0;
    if (ok) {
        const hsize_t d1[1] = {(hsize_t)components->n_basins};
        int32_t n_bie = 0;
        ok = aim_h5_h5_get_i32_scalar(gbie, "n_atoms", &n_bie) && n_bie == components->n_basins &&
             aim_h5_h5_replace_f64_arr(gbie, "V_ne_electron", 1, d1, components->v_ne_electron) &&
             aim_h5_h5_replace_f64_arr(gbie, "V_ee_hartree", 1, d1, components->v_ee_hartree) &&
             aim_h5_h5_replace_f64_arr(gbie, "V_ee_xc", 1, d1, components->v_ee_xc) &&
             aim_h5_h5_replace_f64_arr(gbie, "V_nn_half", 1, d1, components->v_nn_half) &&
             aim_h5_h5_replace_f64_arr(gbie, "error_estimate_V_ee_hartree", 1, d1,
                                       components->error_v_ee_hartree) &&
             aim_h5_h5_replace_f64_arr(gbie, "error_estimate_V_ee_xc", 1, d1,
                                       components->error_v_ee_xc) &&
             aim_h5_h5_replace_i32_arr(gbie, "error_estimate_available", 1, d1,
                                       components->error_estimate_available) &&
             aim_h5_h5_replace_i32_arr(gbie, "V_ee_converged", 1, d1, components->vee_converged) &&
             aim_h5_h5_replace_i32_arr(gbie, "V_ee_quadrature_method", 1, d1, components->method) &&
             aim_h5_h5_replace_str_scalar(gbie, "V_ee_quadrature_method_labels",
                "0=direct_point_path;1=quadratic_parent_child;2=exact_point_fallback;3=no_sampled_electron_basin") &&
             aim_h5_h5_replace_str_scalar(gbie, "V_ee_error_estimator",
                "method 1: componentwise sum of absolute parent-child quadratic differences on identical samples; method 2: absolute exact-point correction to the quadratic result; estimates exclude basin-sample quadrature error") &&
             aim_h5_h5_replace_str_scalar(gbie, "V_ee_convergence_scope",
                "fixed basin samples and potential representation only; basin-sample error remains reported by the flow integrator") &&
             aim_h5_h5_replace_str_scalar(gbie, "V_ee_regional_convention",
                "Hartree contribution is one half rho times the electron potential; exchange-correlation modes use the stored lambda-weighted pair density; V_ne_electron and V_nn_half are separate raw terms; no residual correction");
    }
    if (gbie >= 0) H5Gclose(gbie);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    return rc;
}

/* The repulsion among external point charges, omitted from the basin energies of this file like the host's energy
 * omits it, is recorded next to them so no term disappears (CONVENTIONS.md 4.2). */
static int32_t aim_h5_write_external_charge_self_energy(const char *h5_path, double energy, int32_t n_external)
{
    if (!h5_path || !*h5_path || !isfinite(energy) || n_external < 0) return AIM_ERR_ARG;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1, gbie = -1;
    int close_mol = 0;
    int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    char cnb_grp[8];
    if (g_aim >= 0) gbie = aim_h5_h5_group_open_opt(g_aim, aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp)));
    if (gbie < 0 && rc == AIM_OK) rc = AIM_ERR_PARSE;
    int ok = gbie >= 0 &&
             aim_h5_h5_replace_f64_scalar(gbie, "external_charge_self_energy", energy) &&
             aim_h5_h5_replace_i32_scalar(gbie, "n_external_charges", n_external) &&
             aim_h5_h5_replace_str_scalar(gbie, "external_charge_self_energy_convention",
                "signed sum over pairs of external point charges of q_k q_l / R_kl in hartree; a centre with charge and no function centred on it is an external point charge; excluded from E_BIE and from the molecular energy, as the host's nuclear repulsion excludes it");
    if (gbie >= 0) H5Gclose(gbie);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    return rc;
}

int32_t aim_h5_read_external_charge_self_energy(
    const char *h5_path, double *energy_out, int32_t *n_external_out)
{
    if (!h5_path || !*h5_path || !energy_out) return AIM_ERR_ARG;
    *energy_out = NAN;
    if (n_external_out) *n_external_out = 0;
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
    char cnb_grp[8];
    hid_t gbie = (g_aim >= 0) ? aim_h5_h5_group_open_opt(g_aim, aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp))) : -1;
    if (gbie >= 0 && aim_h5_h5_link_exists(gbie, "external_charge_self_energy")) {
        double e = NAN;
        int32_t n = 0;
        if (aim_h5_h5_get_f64_scalar(gbie, "external_charge_self_energy", &e) &&
            aim_h5_h5_get_i32_scalar(gbie, "n_external_charges", &n) && isfinite(e) && n >= 0) {
            *energy_out = e;
            if (n_external_out) *n_external_out = n;
            rc = AIM_OK;
        } else {
            rc = AIM_ERR_PARSE;
        }
    }
    if (gbie >= 0) H5Gclose(gbie);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_bie_matrix(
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
    char cnb_grp[8];
    hid_t gbie = (g_aim >= 0) ? aim_h5_h5_group_open_opt(g_aim, aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp))) : -1;
    if (gbie >= 0 && aim_h5_h5_link_exists(gbie, name)) {
        int rank = 0;
        hsize_t dims[8] = {0};
        size_t total = 0;
        double *vals = aim_h5_h5_read_f64_all(gbie, name, &rank, dims, &total);
        if (!vals || (rank != 1 && rank != 2)) {
            rc = AIM_ERR_PARSE;
        } else if (dims[0] > INT32_MAX || (rank == 2 && dims[1] > INT32_MAX)) {
            rc = AIM_ERR_RANGE;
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
    if (gbie >= 0) H5Gclose(gbie);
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

    if (n_atoms <= 0 || n_ang <= 0 || lmax < 0 || lmax > AIM_MAD_LMAX_MAX ||
        nlm != (lmax + 1) * (lmax + 1) || !xyz || !n_node || !t_off || !t || !coef || !kappa ||
        n_cartoon_cps < 0 || (n_cartoon_cps > 0 && !cartoon_cps_opt)) return AIM_ERR_ARG;
    const size_t n_offsets = (size_t)n_atoms + 1u;
    aim_int total_nodes = t_off[n_atoms];
    size_t offsets_bytes, cp_xyz_bytes;
    if (t_off[0] != 0 || total_nodes <= 0 || total_nodes > INT32_MAX ||
        !aim_h5_size_mul(n_offsets, sizeof(int32_t), &offsets_bytes) ||
        !aim_h5_size_mul((size_t)n_cartoon_cps, 3u * sizeof(double), &cp_xyz_bytes)) return AIM_ERR_RANGE;
    int32_t *t_off32 = (int32_t *)malloc(offsets_bytes);
    if (!t_off32) return AIM_ERR_NOMEM;
    for (size_t a = 0; a < n_offsets; ++a) {
        if (t_off[a] < 0 || t_off[a] > total_nodes ||
            (a > 0 && (n_node[a - 1] < 2 || t_off[a] - t_off[a - 1] != n_node[a - 1]))) {
            free(t_off32);
            return AIM_ERR_RANGE;
        }
        t_off32[a] = (int32_t)t_off[a];
    }

    hsize_t d_xyz[2] = {(hsize_t)n_atoms, 3};
    hsize_t d_na[1]  = {(hsize_t)n_atoms};
    hsize_t d_no[1]  = {(hsize_t)n_atoms + 1u};
    hsize_t d_tn[1]  = {(hsize_t)total_nodes};
    hsize_t d_cf[3]  = {(hsize_t)total_nodes, (hsize_t)nlm, 4};

    int ok = aim_h5_h5_replace_i32_attr(g_ap, "present", 0) &&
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
            double *cxyz = (double *)malloc(cp_xyz_bytes);
            double *crho = (double *)malloc(nc * sizeof(double));
            double *ceig = (double *)malloc(cp_xyz_bytes);
            int32_t *ctyp = (int32_t *)malloc(nc * sizeof(int32_t));
            if (!cxyz || !crho || !ceig || !ctyp) {
                ok = 0;
            } else {
                for (size_t i = 0; i < nc; ++i) {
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
    return aim_h5_h5_replace_i32_attr(g_ap, "present", 1) ? AIM_OK : AIM_ERR_IO;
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

static int aim_h5_dataset_matches_shape(
    hid_t group, const char *name, int expected_rank, const hsize_t *expected_dims)
{
    int rank = 0;
    size_t n = 0;
    hsize_t dims[8] = {0};
    if (!aim_h5_h5_get_dset_dims(group, name, &rank, dims, &n) || rank != expected_rank) return 0;
    for (int d = 0; d < expected_rank; ++d) {
        if (dims[d] != expected_dims[d]) return 0;
    }
    return 1;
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
        size_t xyz_count = 0, coef_count = 0, offset_bytes = 0;
        if (!aim_h5_h5_get_i32_attr(g_ap, "present", &present) || !present) {
            rc = AIM_ERR_UNSUPPORTED;
        } else if (!aim_h5_h5_get_i32_attr(g_ap, "n_centers", &n_atoms) ||
                   !aim_h5_h5_get_i32_attr(g_ap, "lmax", &lmax) ||
                   !aim_h5_h5_get_i32_attr(g_ap, "nlm", &nlm) ||
                   !aim_h5_h5_get_i32_attr(g_ap, "n_angular", &n_ang) ||
                   !aim_h5_h5_get_i32_attr(g_ap, "n_total_nodes", &n_tot)) {
            rc = AIM_ERR_PARSE;
        } else if (n_atoms <= 0 || lmax < 0 || lmax > AIM_MAD_LMAX_MAX ||
                   nlm != (lmax + 1) * (lmax + 1) || n_ang <= 0 || n_tot <= 0) {
            rc = AIM_ERR_PARSE;
        } else if (!aim_h5_size_mul((size_t)n_atoms, 3u, &xyz_count) ||
                   !aim_h5_size_mul((size_t)n_tot, 4u * (size_t)nlm, &coef_count) ||
                   !aim_h5_size_mul((size_t)n_atoms + 1u, sizeof(aim_int), &offset_bytes)) {
            rc = AIM_ERR_RANGE;
        } else {
            const hsize_t dims_xyz[2] = {(hsize_t)n_atoms, 3};
            const hsize_t dims_na[1] = {(hsize_t)n_atoms};
            const hsize_t dims_no[1] = {(hsize_t)n_atoms + 1u};
            const hsize_t dims_tn[1] = {(hsize_t)n_tot};
            const hsize_t dims_cf[3] = {(hsize_t)n_tot, (hsize_t)nlm, 4};
            const int shapes_ok =
                aim_h5_dataset_matches_shape(g_ap, "centers_bohr", 2, dims_xyz) &&
                aim_h5_dataset_matches_shape(g_ap, "n_nodes", 1, dims_na) &&
                aim_h5_dataset_matches_shape(g_ap, "t_offsets", 1, dims_no) &&
                aim_h5_dataset_matches_shape(g_ap, "t_nodes", 1, dims_tn) &&
                aim_h5_dataset_matches_shape(g_ap, "spline_coeffs", 3, dims_cf) &&
                aim_h5_dataset_matches_shape(g_ap, "tail_kappa", 1, dims_na);
            if (!shapes_ok) {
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
                    n1 != xyz_count || n2 != (size_t)n_atoms ||
                    n3 != (size_t)n_atoms + 1u || t_off32[n_atoms] != n_tot || n4 != (size_t)n_tot ||
                    n5 != coef_count || n6 != (size_t)n_atoms) {
                    rc = AIM_ERR_PARSE;
                } else {
                    aim_int *t_off = (aim_int *)malloc(offset_bytes);
                    if (!t_off) {
                        rc = AIM_ERR_NOMEM;
                    } else {
                        for (size_t a = 0; a < n3; ++a) t_off[a] = (aim_int)t_off32[a];
                        res = aim_mad_import_raw(n_atoms, lmax, n_ang, xyz, n_node, t_off, t, coef, kappa, &rc);
                        free(t_off);
                    }
                }
                free(xyz); free(n_node); free(t_off32); free(t); free(coef); free(kappa);
            }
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
    int32_t                       status;
} h5_path_buf;

static void h5_path_buf_free(h5_path_buf *pb)
{
    free(pb->paths); free(pb->xyz); free(pb->rho); free(pb->gn);
    memset(pb, 0, sizeof(*pb));
}

static void h5_path_buf_push_pt(h5_path_buf *pb, const double x[3], double r, double g)
{
    if (pb->status) return;
    if (pb->n_pts >= pb->cap_pts) {
        if (pb->cap_pts > INT32_MAX / 2 ||
            (size_t)pb->cap_pts > SIZE_MAX / (6u * sizeof(double))) {
            pb->status = AIM_ERR_RANGE;
            return;
        }
        int32_t ncap = pb->cap_pts ? (pb->cap_pts * 2) : 256;
        double *nx = (double *)realloc(pb->xyz, 3u * (size_t)ncap * sizeof(double));
        double *nr = (double *)realloc(pb->rho, (size_t)ncap * sizeof(double));
        double *ng = (double *)realloc(pb->gn,  (size_t)ncap * sizeof(double));
        if (!nx || !nr || !ng) {
            pb->xyz = nx ? nx : pb->xyz;
            pb->rho = nr ? nr : pb->rho;
            pb->gn  = ng ? ng : pb->gn;
            pb->status = AIM_ERR_NOMEM;
            return;
        }
        pb->xyz = nx; pb->rho = nr; pb->gn = ng; pb->cap_pts = ncap;
    }
    size_t idx = (size_t)pb->n_pts++;
    pb->xyz[3 * idx + 0] = x[0];
    pb->xyz[3 * idx + 1] = x[1];
    pb->xyz[3 * idx + 2] = x[2];
    pb->rho[idx] = r;
    pb->gn[idx]  = g;
}

static int32_t aim_h5_trace_one_adaptive(
    aim_ctx *ctx, const aim_density_source *src, double *scr,
    const double x0[3], const double dir0_opt[3], double init_step, int32_t max_steps,
    int32_t n_atoms, const double *atom_xyz, int32_t n_cps, const aim_cp *cps,
    int32_t path_kind, int32_t source_cp_index, int32_t branch_sign, h5_path_buf *pb)
{
    const double atom_cap_bohr = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", 0.30);
    if (!src || !src->eval || !(init_step > 0.0) || !isfinite(init_step) || max_steps < 0) return AIM_ERR_ARG;
    if (pb->status) return pb->status;
    if (pb->n_paths >= pb->cap_paths) {
        if (pb->cap_paths > INT32_MAX / 2 ||
            (size_t)pb->cap_paths > SIZE_MAX / (2u * sizeof(*pb->paths))) return AIM_ERR_RANGE;
        int32_t ncap = pb->cap_paths ? (pb->cap_paths * 2) : 64;
        aim_h5_traced_path_meta *np = (aim_h5_traced_path_meta *)realloc(
            pb->paths, (size_t)ncap * sizeof(*np));
        if (!np) { pb->status = AIM_ERR_NOMEM; return AIM_ERR_NOMEM; }
        pb->paths = np;
        pb->cap_paths = ncap;
    }

    int32_t pt_off = pb->n_pts;
    double cur[3] = {x0[0], x0[1], x0[2]};
    double r0 = 0.0, g0[3] = {0.0, 0.0, 0.0};
    int32_t rc = src->eval(src->user, cur, 1, scr, &r0, g0, NULL);
    if (rc != AIM_OK) return rc;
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
        rc = src->eval(src->user, next_p, 1, scr, &r1, g1, NULL);
        if (rc != AIM_OK) return rc;
        double gn1 = sqrt(g1[0] * g1[0] + g1[1] * g1[1] + g1[2] * g1[2]);
        arc += init_step;
        cur[0] = next_p[0]; cur[1] = next_p[1]; cur[2] = next_p[2];
        h5_path_buf_push_pt(pb, cur, r1, gn1);
        if (r1 < rmin) rmin = r1;
        if (r1 > rmax) rmax = r1;
    }

    int32_t term_atom = -1, term_cp = -1, converged = 0;
    double adaptive_step = init_step;
    int32_t explicit_rejections = 0;
    for (int32_t st = 0; st < max_steps && !pb->status; ++st) {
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
            rc = src->eval(src->user, tx, 1, scr, &r_end, g_end, NULL);
            if (rc != AIM_OK) return rc;
            double gn_end = sqrt(g_end[0] * g_end[0] + g_end[1] * g_end[1] + g_end[2] * g_end[2]);
            double seg = sqrt((tx[0] - cur[0]) * (tx[0] - cur[0]) +
                              (tx[1] - cur[1]) * (tx[1] - cur[1]) +
                              (tx[2] - cur[2]) * (tx[2] - cur[2]));
            arc += seg;
            h5_path_buf_push_pt(pb, tx, r_end, gn_end);
            if (r_end < rmin) rmin = r_end;
            if (r_end > rmax) rmax = r_end;
            term_cp = best_cp_i;
            term_atom = (best_at_i >= 0 && best_at_d <= fmax(0.35, atom_cap_bohr)) ? best_at_i : -1;
            if (term_atom < 0 && best_cp_i >= 0 && atom_xyz) {
                for (int32_t a = 0; a < n_atoms; ++a) {
                    double dx = cps[best_cp_i].xyz[0] - atom_xyz[3 * a + 0];
                    double dy = cps[best_cp_i].xyz[1] - atom_xyz[3 * a + 1];
                    double dz = cps[best_cp_i].xyz[2] - atom_xyz[3 * a + 2];
                    if (sqrt(dx * dx + dy * dy + dz * dz) <= atom_cap_bohr) { term_atom = a; break; }
                }
            }
            converged = 1;
            break;
        }

        const double hmax = fmin(init_step, fmax(0.004, 0.35 * dmin));
        double next[3], accepted_step = 0.0;
        rc = aim_topology_flow_advance(src, scr, cur, 1, hmax, &adaptive_step,
                                       &explicit_rejections, next, &accepted_step);
        if (rc == AIM_ERR_CONVERGE) break;
        if (rc != AIM_OK) return rc;
        memcpy(cur, next, sizeof(cur));
        double r_n = 0.0, g_n[3] = {0.0, 0.0, 0.0};
        rc = src->eval(src->user, cur, 1, scr, &r_n, g_n, NULL);
        if (rc != AIM_OK) return rc;
        double gn_n = sqrt(g_n[0] * g_n[0] + g_n[1] * g_n[1] + g_n[2] * g_n[2]);
        arc += accepted_step;
        h5_path_buf_push_pt(pb, cur, r_n, gn_n);
        if (r_n < rmin) rmin = r_n;
        if (r_n > rmax) rmax = r_n;
    }

    if (pb->status) return pb->status;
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
    aim_ctx *ctx, const char *h5_path, const aim_density_source *src,
    int32_t n_atoms, const double *atom_xyz, int32_t n_cps, const aim_cp *cps)
{
    if (!src || !src->eval) return AIM_ERR_ARG;
    if (src->n_scratch > 0 && (uint64_t)src->n_scratch > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if ((size_t)n_cps > SIZE_MAX / (2u * sizeof(int32_t))) return AIM_ERR_RANGE;
    size_t nscr = (size_t)(src->n_scratch > 0 ? src->n_scratch : 1);
    double *scr = (double *)calloc(nscr, sizeof(double));
    if (!scr) return AIM_ERR_NOMEM;

    const double path_max_step = aim_ctx_param_is_set_key(ctx, "cp.path_max_step")
        ? aim_ctx_param_f64_or(ctx, "cp.path_max_step", 0.02) : 0.02;
    const int32_t path_max_steps = aim_ctx_param_is_set_key(ctx, "cp.path_max_steps")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "cp.path_max_steps", 2000) : 2000;

    aim_sym_group sym_grp;
    aim_sym_orbits bcp_orb, at_orb;
    memset(&sym_grp, 0, sizeof(sym_grp));
    memset(&bcp_orb, 0, sizeof(bcp_orb));
    memset(&at_orb, 0, sizeof(at_orb));
    int have_bcp_orb = 0, have_at_orb = 0;
    int32_t *bcp_cp_ids = NULL;
    int32_t n_bcp = 0;
    if (aim_sym_get_source(ctx, src, &sym_grp) == AIM_OK && sym_grp.n_ops > 1) {
        if (atom_xyz && n_atoms > 1 &&
            aim_sym_build_orbits(&sym_grp, n_atoms, atom_xyz, 0.0, &at_orb) == AIM_OK &&
            at_orb.n_orbits < n_atoms) {
            have_at_orb = 1;
        }
        if (cps && n_cps > 1) {
            bcp_cp_ids = (int32_t *)malloc((size_t)n_cps * sizeof(int32_t));
            double *bcp_xyz = (double *)malloc((size_t)n_cps * 3u * sizeof(double));
            if (bcp_cp_ids && bcp_xyz) {
                for (int32_t i = 0; i < n_cps; ++i) {
                    if (cps[i].type == AIM_CP_BOND) {
                        bcp_cp_ids[n_bcp] = i;
                        memcpy(bcp_xyz + 3 * n_bcp, cps[i].xyz, 3u * sizeof(double));
                        ++n_bcp;
                    }
                }
                if (n_bcp > 1 &&
                    aim_sym_build_orbits(&sym_grp, n_bcp, bcp_xyz, 0.0, &bcp_orb) == AIM_OK &&
                    bcp_orb.n_orbits < n_bcp) {
                    have_bcp_orb = 1;
                }
            }
            free(bcp_xyz);
        }
    }

    h5_path_buf pb;
    memset(&pb, 0, sizeof(pb));

    /* 1. Trace both ascending branches (-1 and +1) per representative (3,-1) BCP and unfold orbits */
    for (int32_t bi = 0; bi < (have_bcp_orb ? n_bcp : n_cps) && !pb.status; ++bi) {
        int32_t i = have_bcp_orb ? bcp_cp_ids[bi] : bi;
        if (cps[i].type != AIM_CP_BOND) continue;
        if (have_bcp_orb && bcp_orb.site_rep[bi] != bi) continue;
        int32_t path_start = pb.n_paths;
        double r_bcp = 0.0, g_bcp[3] = {0.0}, H[9] = {0.0}, eigs[3] = {0.0}, V[9] = {0.0};
        pb.status = src->eval(src->user, cps[i].xyz, 2, scr, &r_bcp, g_bcp, H);
        if (pb.status != AIM_OK) break;
        aim_jacobi_sym(3, H, eigs, V);
        double dir[3] = {V[0 * 3 + 2], V[1 * 3 + 2], V[2 * 3 + 2]};
        double dn = sqrt(dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2]);
        if (dn <= 1e-14) { dir[0] = 0.0; dir[1] = 0.0; dir[2] = 1.0; }
        else { dir[0] /= dn; dir[1] /= dn; dir[2] /= dn; }
        for (int sgn_i = 0; sgn_i < 2 && !pb.status; ++sgn_i) {
            int32_t bsgn = (sgn_i == 0) ? -1 : 1;
            double dvec[3] = {bsgn * dir[0], bsgn * dir[1], bsgn * dir[2]};
            pb.status = aim_h5_trace_one_adaptive(
                ctx, src, scr, cps[i].xyz, dvec, path_max_step, path_max_steps,
                n_atoms, atom_xyz, n_cps, cps,
                AIM_H5_PATH_BOND_BRANCH, i, bsgn, &pb);
        }
        if (have_bcp_orb && !pb.status) {
            int32_t path_end = pb.n_paths;
            for (int32_t bj = 0; bj < n_bcp && !pb.status; ++bj) {
                if (bj == bi || bcp_orb.site_rep[bj] != bi) continue;
                int32_t cp_j = bcp_cp_ids[bj];
                const aim_sym_op *op = &sym_grp.ops[bcp_orb.site_rep_op[bj]];
                for (int32_t pi = path_start; pi < path_end && !pb.status; ++pi) {
                    if (pb.n_paths >= pb.cap_paths) {
                        int32_t ncap = pb.cap_paths ? pb.cap_paths * 2 : 64;
                        aim_h5_traced_path_meta *np = (aim_h5_traced_path_meta *)realloc(
                            pb.paths, (size_t)ncap * sizeof(*pb.paths));
                        if (!np) { pb.status = AIM_ERR_NOMEM; break; }
                        pb.paths = np;
                        pb.cap_paths = ncap;
                    }
                    aim_h5_traced_path_meta orig = pb.paths[pi];
                    int32_t new_off = pb.n_pts;
                    for (int32_t q = 0; q < orig.n_points && !pb.status; ++q) {
                        double img[3];
                        aim_sym_apply_point(op, sym_grp.com, pb.xyz + 3u * (size_t)(orig.point_offset + q), img);
                        h5_path_buf_push_pt(&pb, img, pb.rho[orig.point_offset + q], pb.gn[orig.point_offset + q]);
                    }
                    if (pb.status) break;
                    aim_h5_traced_path_meta m = orig;
                    m.source_cp_index = cp_j;
                    m.point_offset = new_off;
                    if (orig.terminus_atom_index >= 0 && op->atom_perm &&
                        orig.terminus_atom_index < sym_grp.n_atoms) {
                        m.terminus_atom_index = op->atom_perm[orig.terminus_atom_index];
                    }
                    if (orig.terminus_cp_index >= 0 && orig.terminus_cp_index < n_cps) {
                        double cimg[3];
                        aim_sym_apply_point(op, sym_grp.com, cps[orig.terminus_cp_index].xyz, cimg);
                        int32_t best_c = -1; double best_d = 1e30;
                        for (int32_t ci = 0; ci < n_cps; ++ci) {
                            double d = hypot(hypot(cimg[0]-cps[ci].xyz[0], cimg[1]-cps[ci].xyz[1]),
                                             cimg[2]-cps[ci].xyz[2]);
                            if (d < best_d) { best_d = d; best_c = ci; }
                        }
                        m.terminus_cp_index = (best_d < 1e-2) ? best_c : -1;
                    }
                    pb.paths[pb.n_paths++] = m;
                }
            }
        }
    }

    /* 2. Trace 6 cardinal basin-flow diagnostic rays per unique orbit atom */
    static const double dirs6[6][3] = {
        {1,0,0}, {-1,0,0}, {0,1,0}, {0,-1,0}, {0,0,1}, {0,0,-1}
    };
    if (atom_xyz && n_atoms > 0) {
        for (int32_t a = 0; a < n_atoms && !pb.status; ++a) {
            if (have_at_orb && at_orb.site_rep[a] != a) continue;
            for (int d = 0; d < 6 && !pb.status; ++d) {
                double x0[3] = {
                    atom_xyz[3 * a + 0] + 0.40 * dirs6[d][0],
                    atom_xyz[3 * a + 1] + 0.40 * dirs6[d][1],
                    atom_xyz[3 * a + 2] + 0.40 * dirs6[d][2]
                };
                pb.status = aim_h5_trace_one_adaptive(
                    ctx, src, scr, x0, NULL, 0.05, 400,
                    n_atoms, atom_xyz, n_cps, cps,
                    AIM_H5_PATH_BASIN_FLOW_RAY, a, d, &pb);
            }
        }
    }
    free(bcp_cp_ids);
    aim_sym_orbits_free(&bcp_orb);
    aim_sym_orbits_free(&at_orb);
    aim_sym_group_free(&sym_grp);

    int32_t rc = AIM_OK;
    if (pb.status) {
        rc = pb.status;
    } else {
        rc = aim_h5_write_traced_paths(
            h5_path, pb.n_paths, pb.paths, pb.n_pts, pb.xyz, pb.rho, pb.gn);
        if (rc == AIM_OK && n_cps == 0) rc = aim_h5_write_molecular_graph(h5_path, 0, NULL, 0, NULL, NULL);
        if (rc == AIM_OK && n_cps > 0 && cps) {
            int32_t *bpairs = (int32_t *)calloc((size_t)n_cps * 2u, sizeof(int32_t));
            int32_t *bcpi   = (int32_t *)calloc((size_t)n_cps, sizeof(int32_t));
            int32_t nbonds = 0;
            if (bpairs && bcpi) {
                for (int32_t ci = 0; ci < n_cps; ++ci) {
                    if (cps[ci].type != AIM_CP_BOND) continue;
                    int32_t a_m = -1, a_p = -1;
                    for (int32_t pi = 0; pi < pb.n_paths; ++pi) {
                        if (pb.paths[pi].path_kind != AIM_H5_PATH_BOND_BRANCH) continue;
                        if (pb.paths[pi].source_cp_index != ci) continue;
                        if (pb.paths[pi].branch_sign < 0) a_m = pb.paths[pi].terminus_atom_index;
                        else if (pb.paths[pi].branch_sign > 0) a_p = pb.paths[pi].terminus_atom_index;
                    }
                    if (a_m >= 0 && a_p >= 0 && a_m != a_p) {
                        bpairs[2u * (size_t)nbonds + 0] = a_m;
                        bpairs[2u * (size_t)nbonds + 1] = a_p;
                        bcpi[nbonds] = ci;
                        ++nbonds;
                    }
                }
                rc = aim_h5_write_molecular_graph(h5_path, n_cps, cps, nbonds, bpairs, bcpi);
            } else {
                rc = AIM_ERR_NOMEM;
            }
            free(bpairs);
            free(bcpi);
        }
    }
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
    const aim_4c_bie_report *r4c_opt)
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

/* /aim/debug/stage_times: where the time of the stages after the basin integration went, in seconds, and what the group
 * saved there (grid points at which the orbitals were evaluated, ownership ascents, overlap blocks made by rotation). Only
 * the stages that ran are written. */
static int32_t aim_h5_write_stage_times(const char *h5_path, const aim_ctx *ctx)
{
    if (!h5_path || !ctx || !ctx->sym_count) return AIM_ERR_ARG;
    const int64_t *ns = ctx->sym_count->stage_ns, *wk = ctx->sym_count->work;
    if (ns[AIM_SYM_STAGE_AOM] <= 0 && ns[AIM_SYM_STAGE_INTS] <= 0) return AIM_OK;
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
    int ok = gdbg >= 0;
    if (ok) {
        aim_h5_h5_delete_if_exists(gdbg, "stage_times");
        hid_t g = aim_h5_h5_group_create(gdbg, "stage_times");
        if (g < 0) {
            ok = 0;
        } else {
            ok = aim_h5_h5_replace_f64_scalar(g, "aom_total_sec", 1e-9 * (double)ns[AIM_SYM_STAGE_AOM]) &&
                 aim_h5_h5_replace_f64_scalar(g, "aom_setup_sec", 1e-9 * (double)ns[AIM_SYM_STAGE_AOM_SETUP]) &&
                 aim_h5_h5_replace_f64_scalar(g, "aom_grid_tuning_sec", 1e-9 * (double)ns[AIM_SYM_STAGE_AOM_TUNE]) &&
                 aim_h5_h5_replace_f64_scalar(g, "aom_ownership_and_orbitals_sec", 1e-9 * (double)ns[AIM_SYM_STAGE_AOM_GRID]) &&
                 aim_h5_h5_replace_f64_scalar(g, "aom_partner_points_sec", 1e-9 * (double)ns[AIM_SYM_STAGE_AOM_PARTNER]) &&
                 aim_h5_h5_replace_f64_scalar(g, "aom_accumulation_sec", 1e-9 * (double)ns[AIM_SYM_STAGE_AOM_ACCUM]) &&
                 aim_h5_h5_replace_f64_scalar(g, "aom_critical_points_sec", 1e-9 * (double)ns[AIM_SYM_STAGE_AOM_CPS]) &&
                 aim_h5_h5_replace_f64_scalar(g, "integrals_1e_sec", 1e-9 * (double)ns[AIM_SYM_STAGE_INTS]) &&
                 aim_h5_h5_replace_i64_scalar(g, "aom_points_with_orbitals", wk[AIM_SYM_WORK_AOM_PSI]) &&
                 aim_h5_h5_replace_i64_scalar(g, "aom_points_with_ownership_ascent", wk[AIM_SYM_WORK_AOM_OWNER]) &&
                 aim_h5_h5_replace_i64_scalar(g, "aom_blocks_rotated", wk[AIM_SYM_WORK_AOM_ROTATED]);
            H5Gclose(g);
        }
    }
    if (gdbg >= 0) H5Gclose(gdbg);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
}

static int32_t aim_h5_write_4c_extra_bie(
    const char *h5_path, int32_t nat, const double *delta_ab, const aim_4c_bie_report *r, const char *energy_operator)
{
    if (!h5_path || nat <= 0) return AIM_ERR_ARG;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) {
        char cnb_grp[8];
        hid_t gbie = aim_h5_h5_group_open_opt(g_aim, aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp)));
        if (gbie < 0) rc = AIM_ERR_IO;
        else {
            if (delta_ab) {
                hsize_t d2[2] = {(hsize_t)nat, (hsize_t)nat};
                if (!aim_h5_h5_replace_f64_arr(gbie, "4c_delta_ab", 2, d2, delta_ab)) rc = AIM_ERR_IO;
            }
            if (rc == AIM_OK && r) {
                int ok = aim_h5_h5_replace_str_scalar(gbie, "4c_energy_operator", energy_operator) &&
                         aim_h5_h5_replace_f64_scalar(gbie, "4c_ref_energy_total", r->ref_energy_total) &&
                         aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_N", r->closure_residual_N) &&
                         aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_T_dirac", r->closure_residual_T_dirac) &&
                         aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_V_ne", r->closure_residual_V_ne) &&
                         aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_V_ee_coulomb", r->closure_residual_V_ee_coulomb) &&
                         aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_V_ee_gaunt", r->closure_residual_V_ee_gaunt) &&
                         aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_V_ee_breit_retard", r->closure_residual_V_ee_breit_retard);
                if (!ok) rc = AIM_ERR_IO;
            }
            H5Gclose(gbie);
        }
        if (rc == AIM_OK) aim_h5_label_aom_outputs(g_aim, mol); /* 4c_delta_ab */
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

/* Native host operator datasets under /aim/bie (CONVENTIONS.md 4.8). Rows follow the 4c BIE rows;
 * 4c_V_ss_model_pairs holds the full host small-small model pair terms q_A q_B / R_AB between
 * nuclear rows (zero for non-nuclear rows and on the diagonal); each row's 4c_V_ss_model_half is
 * half of its row sum. Quantities are NAN when the native operator was not evaluated. */
static int32_t aim_h5_write_4c_native_bie(
    const char *h5_path, int32_t nat, const aim_4c_atom_bie *a4c, const aim_4c_bie_report *r,
    const aim_wfx_4c_density *d)
{
    if (!h5_path || nat <= 0 || !a4c || !r || !d) return AIM_ERR_ARG;
    const size_t n = (size_t)nat;
    double *buf = (double *)malloc(8u * n * sizeof(double));
    double *pairs = (double *)calloc(n * n, sizeof(double));
    if (!buf || !pairs) { free(buf); free(pairs); return AIM_ERR_NOMEM; }
    double *llh = buf, *llx = buf + n, *ssh = buf + 2u * n, *ssx = buf + 3u * n;
    double *ls = buf + 4u * n, *vn = buf + 5u * n, *vs = buf + 6u * n, *en = buf + 7u * n;
    for (size_t i = 0; i < n; ++i) {
        llh[i] = a4c[i].V_ee_coulomb_ll_hartree; llx[i] = a4c[i].V_ee_coulomb_ll_xc;
        ssh[i] = a4c[i].V_ee_coulomb_ss_hartree; ssx[i] = a4c[i].V_ee_coulomb_ss_xc;
        ls[i] = a4c[i].V_ee_coulomb_ls_total; vn[i] = a4c[i].V_ee_native;
        vs[i] = a4c[i].V_ss_model_half; en[i] = a4c[i].E_native;
    }
    const int have_model = r->native_status == 1 && d->native_sc_charges &&
                           strcmp(r->native_ss_model, "LVCORR_TABULATED") == 0;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j < n; ++j) {
            int32_t a = a4c[i].atom_index, b = a4c[j].atom_index;
            if (!have_model) { pairs[i * n + j] = r->native_status == 1 ? 0.0 : NAN; continue; }
            if (i == j || a < 0 || b < 0 || a >= d->n_atoms || b >= d->n_atoms) continue;
            const double *ra = &d->atom_xyz[3 * a], *rb = &d->atom_xyz[3 * b];
            double dx = ra[0] - rb[0], dy = ra[1] - rb[1], dz = ra[2] - rb[2];
            double rr = sqrt(dx * dx + dy * dy + dz * dz);
            if (rr > 0.0) pairs[i * n + j] = d->native_sc_charges[a] * d->native_sc_charges[b] / rr;
        }
    }
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) {
        char cnb_grp[8];
        hid_t gbie = aim_h5_h5_group_open_opt(g_aim, aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp)));
        if (gbie < 0) rc = AIM_ERR_IO;
        else {
            hsize_t d1[1] = {(hsize_t)n}, d2[2] = {(hsize_t)n, (hsize_t)n}, d4[1] = {4};
            int32_t cls[4];
            memcpy(cls, r->native_classes, sizeof(cls));
            int ok = aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_coulomb_ll_hartree", 1, d1, llh) &&
                     aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_coulomb_ll_xc", 1, d1, llx) &&
                     aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_coulomb_ss_hartree", 1, d1, ssh) &&
                     aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_coulomb_ss_xc", 1, d1, ssx) &&
                     aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_coulomb_ls_total", 1, d1, ls) &&
                     aim_h5_h5_replace_f64_arr(gbie, "4c_V_ee_native", 1, d1, vn) &&
                     aim_h5_h5_replace_f64_arr(gbie, "4c_V_ss_model_half", 1, d1, vs) &&
                     aim_h5_h5_replace_f64_arr(gbie, "4c_E_native", 1, d1, en) &&
                     aim_h5_h5_replace_f64_arr(gbie, "4c_V_ss_model_pairs", 2, d2, pairs) &&
                     aim_h5_h5_replace_i32_scalar(gbie, "4c_native_status", r->native_status) &&
                     aim_h5_h5_replace_str_scalar(gbie, "4c_native_reason", r->native_reason) &&
                     aim_h5_h5_replace_str_scalar(gbie, "4c_native_operator", r->native_operator) &&
                     aim_h5_h5_replace_i32_arr(gbie, "4c_native_classes", 1, d4, cls) &&
                     aim_h5_h5_replace_str_scalar(gbie, "4c_native_ss_model", r->native_ss_model) &&
                     aim_h5_h5_replace_str_scalar(gbie, "4c_V_ss_model_label",
                                                  have_model ? "model-derived: host tabulated small-component charges" : "") &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_V_ee_native", r->sum_V_ee_native) &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_V_ss_model", r->sum_V_ss_model) &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_sum_E_native", r->sum_E_native) &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_ref_V_ee_coulomb_ll", r->ref_V_ee_coulomb_ll) &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_ref_V_ee_coulomb_ss", r->ref_V_ee_coulomb_ss) &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_ref_V_ee_native", r->ref_V_ee_native) &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_ref_E_native", r->ref_E_native) &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_closure_residual_E_native", r->closure_residual_E_native) &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_host_ss_model_energy", r->host_ss_model_energy) &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_host_native_total", r->host_native_total) &&
                     aim_h5_h5_replace_f64_scalar(gbie, "4c_native_minus_host", r->native_minus_host) &&
                     aim_h5_h5_replace_str_scalar(gbie, "4c_basin_energy_operator",
                                                  r->native_status == 1 ? "NATIVE" : "FULL") &&
                     aim_h5_h5_replace_f64_arr(gbie, "4c_native_term_aim", 1, d4, r->native_term_aim) &&
                     aim_h5_h5_replace_f64_arr(gbie, "4c_native_term_host", 1, d4, r->native_term_host) &&
                     aim_h5_h5_replace_i32_scalar(gbie, "4c_native_state_matches", r->native_state_matches) &&
                     aim_h5_h5_replace_str_scalar(gbie, "4c_native_unevaluated", r->native_unevaluated);
            if (!ok) rc = AIM_ERR_IO;
            H5Gclose(gbie);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    free(buf); free(pairs);
    return rc;
}

typedef struct aim_h5_4c_field_diagnostics {
    const char *operator_name;
    int32_t selected_wfx_state;
    char density_kind[64];
    int32_t source_root;
    int32_t source_symmetry;
    double electron_count;
    double rdm_trace;
    double reference_N;
    double reference_T_dirac;
    double reference_V_ne;
    double reference_dipole[3];
    double reference_E_coulomb;
    double reference_E_dcg;
    double reference_E_dcb;
    double field_E_coulomb;
    double field_E_dcg;
    double field_E_dcb;
    int32_t native_status;
    int32_t native_state_matches;
    double native_host_terms[4];
    double native_aim_terms[4];
    double native_host_minus_aim[4];
    double native_host_total;
    double breit_decomposition_residual;
    double field_minus_aim_one_electron;
    double field_minus_aim_two_electron;
    double field_minus_aim_total;
    int32_t closure_verified;
} aim_h5_4c_field_diagnostics;

static int aim_h5_4c_field_value_matches(double error_scale, double got, double reference, double error)
{
    return isfinite(got) && isfinite(reference) && isfinite(error) && error >= 0.0 &&
           fabs(got - reference) <= 5e-8 + error_scale * error;
}

static int aim_h5_4c_field_native_manifest_matches_state(
    const aim_wfx_4c_density *density, double host_terms_out[4])
{
    if (!density || !host_terms_out || density->n_native_terms <= 0 || !density->native_term_names ||
        !density->native_term_values || density->native_term_stride <= 0) return 0;
    double one = NAN, nuclear = NAN, two = NAN, model = 0.0, total = NAN;
    int has_one = 0, has_nuclear = 0, has_two = 0, has_model = 0, has_total = 0;
    for (int32_t k = 0; k < density->n_native_terms; ++k) {
        const char *name = density->native_term_names + (size_t)k * density->native_term_stride;
        const double value = density->native_term_values[k];
        if (!isfinite(value)) return 0;
        double *destination = NULL;
        int *present = NULL;
        if (strcmp(name, "one_electron") == 0) { destination = &one; present = &has_one; }
        else if (strcmp(name, "nuclear_repulsion") == 0) { destination = &nuclear; present = &has_nuclear; }
        else if (strcmp(name, "two_electron") == 0) { destination = &two; present = &has_two; }
        else if (strcmp(name, "small_small_model") == 0) { destination = &model; present = &has_model; }
        else if (strcmp(name, "total") == 0) { destination = &total; present = &has_total; }
        else if (value != 0.0) return 0;
        if (destination) {
            if (*present) return 0;
            *destination = value;
            *present = 1;
        }
    }
    if (!has_one || !has_nuclear || !has_two || !has_total || (has_model && model != 0.0)) return 0;
    const double state_energy = isfinite(density->state_energy) ? density->state_energy : density->total_energy;
    const double sum = one + nuclear + two + model;
    if (!isfinite(state_energy) || fabs(total - state_energy) > 1e-8 * fmax(1.0, fabs(state_energy)) ||
        fabs(sum - total) > 1e-6) return 0;
    host_terms_out[0] = one;
    host_terms_out[1] = nuclear;
    host_terms_out[2] = two;
    host_terms_out[3] = model;
    return 1;
}

/* The state declares an X2C one-electron operator: by the one-electron operator record, or by a Hamiltonian label that
 * names X2C (aim_hamiltonian_one_electron_evaluated names the family) */
static int aim_h5_declares_x2c_operator(const char *h5_path, const aim_wfx_4c_density *d)
{
    aim_one_electron_operator record;
    if (aim_h5_read_one_electron_operator(h5_path, &record) == AIM_OK) return strcmp(record.kind, "X2C_ONE_ELECTRON") == 0;
    char reason[96];
    return d && aim_hamiltonian_one_electron_evaluated(d->hamiltonian, NULL, reason, sizeof(reason)) == 0 &&
           strcmp(reason, "host_one_electron_operator_x2c_not_evaluated") == 0;
}

static int32_t aim_h5_4c_field_native_scope(
    aim_ctx *ctx, const aim_wfx_4c_density *density, uint32_t source_op,
    double native_host_terms_out[4], double native_aim_terms_out[4], double native_residual_out[4])
{
    if (!ctx || !density || !native_host_terms_out || !native_aim_terms_out || !native_residual_out)
        return AIM_ERR_ARG;
    for (int32_t k = 0; k < 4; ++k) {
        native_host_terms_out[k] = NAN;
        native_aim_terms_out[k] = NAN;
        native_residual_out[k] = NAN;
    }
    if (density->rdm_trace <= 1.0 + 1e-8) return AIM_OK;
    const int32_t expected_gaunt = source_op == AIM_4C_BIE_COULOMB ? 0 : 1;
    if (!density->native_op_has_classes || density->native_op_classes[0] != 1 ||
        density->native_op_classes[1] != 1 || density->native_op_classes[2] != 1 ||
        density->native_op_classes[3] != expected_gaunt || strcmp(density->native_ss_model, "NONE") != 0 ||
        density->native_two_electron_approximation_present)
        return AIM_ERR_UNSUPPORTED;
    if (!aim_h5_4c_field_native_manifest_matches_state(density, native_host_terms_out))
        return AIM_ERR_UNSUPPORTED;
    const int32_t rc = aim_4c_mol_ref_native_terms(ctx, density, native_aim_terms_out);
    if (rc != AIM_OK) return rc;
    for (int32_t k = 0; k < 4; ++k) {
        if (!isfinite(native_host_terms_out[k]) || !isfinite(native_aim_terms_out[k])) return AIM_ERR_PARSE;
        native_residual_out[k] = native_host_terms_out[k] - native_aim_terms_out[k];
        if (fabs(native_residual_out[k]) > 1e-6) return AIM_ERR_CONVERGE;
    }
    return AIM_OK;
}

/* The independent analytic molecular references that close the twelve field channels: the
 * population, signed kinetic, nuclear attraction and electronic dipole, and the whole-molecule
 * DC, DCG and DCB energies. */
typedef struct aim_h5_4c_field_references {
    double n, t, vne, dipole[3];
    double dc, dcg, dcb;
} aim_h5_4c_field_references;

/* Evaluate every reference before any field integration. The channels of the field record are
 * closed against all of them (Coulomb against DC, Gaunt against DCG - DC, retardation against
 * DCB - DCG and the direct Breit channel against DCB - DC), so a reference the analytic
 * contraction cannot supply refuses the partition. That is known in seconds, so it is decided
 * here and not after an integration that can take hours. A refusal names the reference and, when
 * the contraction was refused for its size, the limit it exceeded; it is never reduced to the
 * references that could be evaluated. */
static int32_t aim_h5_4c_field_references_evaluate(
    aim_ctx *ctx, const aim_wfx_4c_density *density, aim_h5_4c_field_references *refs,
    const char **code_out, char *reason, size_t reason_cap)
{
    if (!ctx || !density || !refs || !code_out || !reason || reason_cap == 0u) return AIM_ERR_ARG;
    memset(refs, 0, sizeof(*refs));
    refs->n = refs->t = refs->vne = refs->dc = refs->dcg = refs->dcb = NAN;
    for (int32_t k = 0; k < 3; ++k) refs->dipole[k] = NAN;
    *code_out = NULL;
    reason[0] = '\0';
    aim_error_detail_clear();
    const char *failed = NULL;
    /* These are the first long contractions of the integration (primitive-pair quartets: tens of minutes to hours at the size of a heavy-element
     * state), so they report as phase 4 of 4, the integration, each operator with its blocks done of the total, the elapsed time and the rate
     * (aim_4c_ref_eri_run); the native terms, which repeat the contraction, report the same way from aim_h5_4c_field_native_scope. */
    aim_ctx_set_progress_phase(ctx, 4, 4);
    if (ctx->progress_fn)
        fprintf(stderr, "\naim: 4c field references: one-electron, then DC, DCG and DCB by exact primitive-pair quartets"
                        " (the native terms follow for a correlated pair density)\n");
    int32_t rc = aim_4c_mol_ref_1e(ctx, density, &refs->n, &refs->t, &refs->vne, refs->dipole);
    if (rc != AIM_OK) failed = "one-electron (population, kinetic, nuclear attraction and dipole)";
    if (!failed) {
        rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_COULOMB, &refs->dc);
        if (rc != AIM_OK) failed = "Dirac-Coulomb (DC)";
    }
    if (!failed) {
        rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_GAUNT, &refs->dcg);
        if (rc != AIM_OK) failed = "Dirac-Coulomb-Gaunt (DCG)";
    }
    if (!failed) {
        rc = aim_4c_mol_ref_energy(ctx, density, AIM_4C_BIE_BREIT, &refs->dcb);
        if (rc != AIM_OK) failed = "Dirac-Coulomb-Breit (DCB)";
    }
    if (!failed && !(isfinite(refs->n) && isfinite(refs->t) && isfinite(refs->vne) && isfinite(refs->dc) &&
                     isfinite(refs->dcg) && isfinite(refs->dcb) && isfinite(refs->dipole[0]) &&
                     isfinite(refs->dipole[1]) && isfinite(refs->dipole[2]))) {
        rc = AIM_ERR_RANGE;
        failed = "molecular";
    }
    if (!failed) return AIM_OK;
    const char *detail = aim_last_error_detail();
    const int limited = rc == AIM_ERR_UNSUPPORTED && detail && detail[0] != '\0';
    *code_out = limited ? "field_reference_too_large" : "field_reference_unavailable";
    if (limited)
        (void)snprintf(reason, reason_cap,
                       "punctured_maxwell_field closes its field channels against independent molecular references "
                       "and the %s reference could not be evaluated: %s", failed, detail);
    else
        (void)snprintf(reason, reason_cap,
                       "punctured_maxwell_field closes its field channels against independent molecular references "
                       "and the %s reference could not be evaluated (status %d)", failed, (int)rc);
    return rc;
}

static int32_t aim_h5_4c_field_prepare(
    aim_ctx *ctx, const aim_wfx_4c_density *density, uint32_t source_op,
    const aim_4c_allspace_field_result *field, const aim_h5_4c_adaptive_region *regions,
    const aim_h5_4c_field_references *refs,
    const double native_host_terms[4],
    const double native_aim_terms[4], const double native_host_minus_aim[4],
    int32_t native_status, int32_t native_state_matches,
    aim_h5_4c_field_diagnostics *diag, double *selected_energy_out)
{
    if (!ctx || !density || !field || !refs || !native_host_terms || !native_aim_terms || !native_host_minus_aim ||
        !diag || !selected_energy_out) return AIM_ERR_ARG;
    if (source_op != AIM_4C_BIE_COULOMB && source_op != AIM_4C_BIE_GAUNT && source_op != AIM_4C_BIE_BREIT)
        return AIM_ERR_UNSUPPORTED;
    const double error_scale = regions ? 1.0 : 8.0;
    const int has_pair_interaction = density->rdm_trace > 1.0 + 1e-8;
    if (has_pair_interaction && (native_status != 1 || native_state_matches != 1)) return AIM_ERR_UNSUPPORTED;

    /* Evaluated by aim_h5_4c_field_references_evaluate before the integration. */
    const double ref_n = refs->n, ref_t = refs->t, ref_vne = refs->vne;
    const double dipole[3] = {refs->dipole[0], refs->dipole[1], refs->dipole[2]};
    const double ref_dc = refs->dc, ref_dcg = refs->dcg, ref_dcb = refs->dcb;
    int32_t rc = AIM_OK;

    const double ref_c = ref_dc - ref_t - ref_vne - field->reference_V_nn;
    const double ref_g = ref_dcg - ref_dc;
    const double ref_r = ref_dcb - ref_dcg;
    const double ref_b = ref_dcb - ref_dc;
    int closure =
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_N], ref_n,
                                      field->error[AIM_4C_ALLSPACE_N]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_T_DIRAC_SIGNED], ref_t,
                                      field->error[AIM_4C_ALLSPACE_T_DIRAC_SIGNED]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_VNE_ENDPOINT], ref_vne,
                                      field->error[AIM_4C_ALLSPACE_VNE_ENDPOINT]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_VNE_FIELD], ref_vne,
                                      field->error[AIM_4C_ALLSPACE_VNE_FIELD]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_C_ENDPOINT], ref_c,
                                      field->error[AIM_4C_ALLSPACE_C_ENDPOINT]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_C_VOLUME], ref_c,
                                      field->error[AIM_4C_ALLSPACE_C_VOLUME]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_G_ENDPOINT], ref_g,
                                      field->error[AIM_4C_ALLSPACE_G_ENDPOINT]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_G_VOLUME], ref_g,
                                      field->error[AIM_4C_ALLSPACE_G_VOLUME]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_R_ENDPOINT], ref_r,
                                      field->error[AIM_4C_ALLSPACE_R_ENDPOINT]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_R_VOLUME], ref_r,
                                      field->error[AIM_4C_ALLSPACE_R_VOLUME]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_B_ENDPOINT], ref_b,
                                      field->error[AIM_4C_ALLSPACE_B_ENDPOINT]) &&
        aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_B_VOLUME], ref_b,
                                      field->error[AIM_4C_ALLSPACE_B_VOLUME]);

    const double energy_dc = field->value[AIM_4C_ALLSPACE_T_DIRAC_SIGNED] +
                             field->value[AIM_4C_ALLSPACE_VNE_FIELD] +
                             field->value[AIM_4C_ALLSPACE_C_VOLUME] + field->V_nn_field;
    const double energy_dcg = energy_dc + field->value[AIM_4C_ALLSPACE_G_VOLUME];
    const double energy_dcb = energy_dc + field->value[AIM_4C_ALLSPACE_B_VOLUME];
    const double error_dc = field->error[AIM_4C_ALLSPACE_T_DIRAC_SIGNED] +
                            field->error[AIM_4C_ALLSPACE_VNE_FIELD] +
                            field->error[AIM_4C_ALLSPACE_C_VOLUME] + field->V_nn_error;
    const double error_dcg = error_dc + field->error[AIM_4C_ALLSPACE_G_VOLUME];
    const double error_dcb = error_dc + field->error[AIM_4C_ALLSPACE_B_VOLUME];
    closure = closure && aim_h5_4c_field_value_matches(error_scale, energy_dc, ref_dc, error_dc) &&
              aim_h5_4c_field_value_matches(error_scale, energy_dcg, ref_dcg, error_dcg) &&
              aim_h5_4c_field_value_matches(error_scale, energy_dcb, ref_dcb, error_dcb) &&
              aim_h5_4c_field_value_matches(error_scale, field->value[AIM_4C_ALLSPACE_B_VOLUME],
                  field->value[AIM_4C_ALLSPACE_G_VOLUME] + field->value[AIM_4C_ALLSPACE_R_VOLUME],
                  field->error[AIM_4C_ALLSPACE_B_VOLUME] + field->error[AIM_4C_ALLSPACE_G_VOLUME] +
                      field->error[AIM_4C_ALLSPACE_R_VOLUME]);

    if (has_pair_interaction) {
        const double field_pair = field->value[AIM_4C_ALLSPACE_C_VOLUME] +
            (source_op == AIM_4C_BIE_GAUNT ? field->value[AIM_4C_ALLSPACE_G_VOLUME] :
             source_op == AIM_4C_BIE_BREIT ? field->value[AIM_4C_ALLSPACE_B_VOLUME] : 0.0);
        const double pair_error = field->error[AIM_4C_ALLSPACE_C_VOLUME] +
            (source_op == AIM_4C_BIE_GAUNT ? field->error[AIM_4C_ALLSPACE_G_VOLUME] :
             source_op == AIM_4C_BIE_BREIT ? field->error[AIM_4C_ALLSPACE_B_VOLUME] : 0.0);
        const double one_electron = field->value[AIM_4C_ALLSPACE_T_DIRAC_SIGNED] +
                                    field->value[AIM_4C_ALLSPACE_VNE_FIELD];
        const double one_error = field->error[AIM_4C_ALLSPACE_T_DIRAC_SIGNED] +
                                 field->error[AIM_4C_ALLSPACE_VNE_FIELD];
        closure = closure && aim_h5_4c_field_value_matches(error_scale, native_aim_terms[0], one_electron, one_error) &&
                  aim_h5_4c_field_value_matches(error_scale, native_aim_terms[1], field->V_nn_field, field->V_nn_error) &&
                  aim_h5_4c_field_value_matches(error_scale, native_aim_terms[2], field_pair, pair_error) &&
                  aim_h5_4c_field_value_matches(error_scale, native_aim_terms[3], 0.0, 0.0);
    }

    double host_total = NAN;
    if (regions) {
        /* The adaptive values cover each actual region, in its recorded
         * coordinates. Summing the electronic dipole translates its origin;
         * nuclear terms are independently checked by the molecular reference. */
        double electronic[3] = {0.0}, dipole_error[3] = {0.0};
        for (int32_t i = 0; i < field->n_regions; ++i) {
            const aim_h5_4c_adaptive_region *r = &regions[i];
            if (!r->active_region) continue;
            for (int32_t k = 0; k < 3; ++k) {
                electronic[k] += r->field.dipole[k] - r->field.value[AIM_H5_4C_FIELD_N] * r->dipole_origin[k];
                dipole_error[k] += r->field.dipole_error[k] + r->field.error[AIM_H5_4C_FIELD_N] *
                                                            fabs(r->dipole_origin[k]);
            }
        }
        for (int32_t k = 0; k < 3; ++k)
            closure = closure && aim_h5_4c_field_value_matches(error_scale, electronic[k], dipole[k], dipole_error[k]);
        closure = closure && aim_h5_4c_field_value_matches(error_scale, field->V_nn_field,
                                                         field->reference_V_nn, field->V_nn_error);
        if (has_pair_interaction) {
            for (int32_t k = 0; k < density->n_native_terms; ++k) {
                const char *name = density->native_term_names + (size_t)k * density->native_term_stride;
                if (strcmp(name, "total") == 0) host_total = density->native_term_values[k];
            }
            const double selected_energy = source_op == AIM_4C_BIE_COULOMB ? energy_dc :
                                           source_op == AIM_4C_BIE_GAUNT ? energy_dcg : energy_dcb;
            const double selected_error = source_op == AIM_4C_BIE_COULOMB ? error_dc :
                                          source_op == AIM_4C_BIE_GAUNT ? error_dcg : error_dcb;
            /* The independently validated native terms may differ by their
             * recorded numerical residuals. Carry those differences into the
             * host comparison in addition to the regional quadrature estimate. */
            double native_error = 0.0, host_terms_sum = 0.0;
            for (int32_t k = 0; k < 4; ++k) {
                native_error += fabs(native_host_minus_aim[k]);
                host_terms_sum += native_host_terms[k];
            }
            native_error += fabs(host_terms_sum - host_total);
            closure = closure && aim_h5_4c_field_value_matches(error_scale, selected_energy, host_total,
                                                             selected_error + native_error);
        }
    } else if (field->n_regions == 2) {
        if (source_op != AIM_4C_BIE_BREIT || !has_pair_interaction) return AIM_ERR_UNSUPPORTED;
        /* The manifest gate above already checked uniqueness and selected-state binding.
         * Preserve its actual total alongside the separately reconstructed terms. */
        for (int32_t k = 0; k < density->n_native_terms; ++k) {
            const char *name = density->native_term_names + (size_t)k * density->native_term_stride;
            if (strcmp(name, "total") == 0) host_total = density->native_term_values[k];
        }
        closure = closure && aim_h5_4c_mirror_matches(field->region, ref_n, ref_t, ref_vne, field->reference_V_nn,
            ref_dc, ref_dcg, ref_dcb, native_host_terms, host_total);
        double electronic[3] = {0.0};
        for (int i = 0; i < 2; ++i) {
            const aim_h5_4c_field_region *row = &field->region[i];
            for (int k = 0; k < 3; ++k)
                electronic[k] += row->dipole[k] - row->value[AIM_4C_ALLSPACE_N] * density->atom_xyz[3 * i + k];
        }
        for (int k = 0; k < 3; ++k)
            closure = closure && isfinite(dipole[k]) && fabs(electronic[k] - dipole[k]) <= 5e-8;
    }

    memset(diag, 0, sizeof(*diag));
    diag->field_minus_aim_one_electron = NAN;
    diag->field_minus_aim_two_electron = NAN;
    diag->field_minus_aim_total = NAN;
    diag->operator_name = source_op == AIM_4C_BIE_COULOMB ? "4C-DC" :
                          source_op == AIM_4C_BIE_GAUNT ? "4C-DCG" : "4C-DCB";
    int32_t wfx_state = -1, source_root = -1, source_symmetry = -1;
    char density_kind[64] = {0};
    double electron_count = NAN, rdm_trace = NAN;
    rc = aim_wfx_4c_density_get_state(density, &wfx_state, density_kind, (int32_t)sizeof(density_kind),
                                      &source_root, &source_symmetry, &electron_count, &rdm_trace);
    if (rc != AIM_OK || wfx_state < 0 || !density_kind[0] || !isfinite(electron_count) || !isfinite(rdm_trace))
        return AIM_ERR_UNSUPPORTED;
    diag->selected_wfx_state = wfx_state;
    (void)snprintf(diag->density_kind, sizeof(diag->density_kind), "%s", density_kind);
    diag->source_root = source_root;
    diag->source_symmetry = source_symmetry;
    diag->electron_count = electron_count;
    diag->rdm_trace = rdm_trace;
    diag->reference_N = ref_n;
    diag->reference_T_dirac = ref_t;
    diag->reference_V_ne = ref_vne;
    memcpy(diag->reference_dipole, dipole, sizeof(diag->reference_dipole));
    diag->reference_E_coulomb = ref_dc;
    diag->reference_E_dcg = ref_dcg;
    diag->reference_E_dcb = ref_dcb;
    diag->field_E_coulomb = energy_dc;
    diag->field_E_dcg = energy_dcg;
    diag->field_E_dcb = energy_dcb;
    diag->native_status = native_status;
    diag->native_state_matches = native_state_matches;
    diag->native_host_total = host_total;
    memcpy(diag->native_host_terms, native_host_terms, sizeof(diag->native_host_terms));
    memcpy(diag->native_aim_terms, native_aim_terms, sizeof(diag->native_aim_terms));
    memcpy(diag->native_host_minus_aim, native_host_minus_aim, sizeof(diag->native_host_minus_aim));
    diag->breit_decomposition_residual = field->value[AIM_4C_ALLSPACE_B_VOLUME] -
        field->value[AIM_4C_ALLSPACE_G_VOLUME] - field->value[AIM_4C_ALLSPACE_R_VOLUME];
    if (has_pair_interaction) {
        const double field_pair = field->value[AIM_4C_ALLSPACE_C_VOLUME] +
            (source_op == AIM_4C_BIE_GAUNT ? field->value[AIM_4C_ALLSPACE_G_VOLUME] :
             source_op == AIM_4C_BIE_BREIT ? field->value[AIM_4C_ALLSPACE_B_VOLUME] : 0.0);
        const double one_electron = field->value[AIM_4C_ALLSPACE_T_DIRAC_SIGNED] +
                                    field->value[AIM_4C_ALLSPACE_VNE_FIELD];
        const double selected_energy = source_op == AIM_4C_BIE_COULOMB ? energy_dc :
                                       source_op == AIM_4C_BIE_GAUNT ? energy_dcg : energy_dcb;
        diag->field_minus_aim_one_electron = one_electron - native_aim_terms[0];
        diag->field_minus_aim_two_electron = field_pair - native_aim_terms[2];
        diag->field_minus_aim_total = selected_energy -
            (native_aim_terms[0] + native_aim_terms[1] + native_aim_terms[2] + native_aim_terms[3]);
    }
    diag->closure_verified = closure;
    *selected_energy_out = source_op == AIM_4C_BIE_COULOMB ? energy_dc :
                           source_op == AIM_4C_BIE_GAUNT ? energy_dcg : energy_dcb;
    if (!closure) {
        const double selected_reference = source_op == AIM_4C_BIE_COULOMB ? ref_dc :
                                          source_op == AIM_4C_BIE_GAUNT ? ref_dcg : ref_dcb;
        const double selected_error = source_op == AIM_4C_BIE_COULOMB ? error_dc :
                                      source_op == AIM_4C_BIE_GAUNT ? error_dcg : error_dcb;
        const double expected[AIM_4C_ALLSPACE_N_VALUES] = {
            ref_n, ref_t, ref_vne, ref_vne, ref_c, ref_c, ref_g, ref_g, ref_r, ref_r, ref_b, ref_b
        };
        int32_t worst = 0;
        double ratio = 0.0;
        for (int32_t k = 0; k < AIM_4C_ALLSPACE_N_VALUES; ++k) {
            const double r = fabs(field->value[k] - expected[k]) / (5e-8 + error_scale * field->error[k]);
            if (!isfinite(r) || r > ratio) { worst = k; ratio = r; }
        }
        aim_error_detail_set("4c molecular closure failed: worst channel %d residual %.9g estimate %.9g ratio %.9g; selected energy residual %.9g estimate %.9g",
                             (int)worst, field->value[worst] - expected[worst], field->error[worst], ratio,
                             *selected_energy_out - selected_reference, selected_error);
    }
    return closure ? AIM_OK : AIM_ERR_CONVERGE;
}

static int aim_h5_4c_write_mirror(hid_t g, const aim_4c_allspace_field_result *field)
{
    if (!aim_h5_h5_replace_i32_scalar(g, "n_regions", 2) ||
        !aim_h5_h5_replace_f64_scalar(g, "V_nn_field", field->V_nn_field) ||
        !aim_h5_h5_replace_f64_scalar(g, "successive_error_V_nn_field", field->V_nn_error) ||
        !aim_h5_h5_replace_f64_scalar(g, "reference_V_nn", field->reference_V_nn)) return 0;
    hid_t rows = aim_h5_h5_group_create(g, "regions");
    if (rows < 0) return 0;
    aim_h5_4c_field_region copy[2];
    memcpy(copy, field->region, sizeof(copy));
    const int ok = aim_h5_h5_replace_str_scalar(rows, "geometry", aim_h5_4c_mirror_geometry) &&
        aim_h5_h5_replace_i32_scalar(rows, "representative_atom_index", 0) &&
        aim_h5_h5_replace_i32_scalar(rows, "dipole_integrated", 1) &&
        aim_h5_h5_replace_f64_scalar(rows, "plane_max_abs_grad", field->plane_max_abs_grad) &&
        aim_h5_h5_replace_f64_scalar(rows, "plane_max_abs_flux", field->plane_max_abs_flux) &&
        aim_h5_h5_replace_f64_scalar(rows, "orbital_tolerance", field->orbital_tolerance) &&
        aim_h5_h5_replace_f64_scalar(rows, "representative_V_nn_beyond_8_bohr", field->exterior_V_nn) &&
        aim_h5_h5_replace_f64_scalar(rows, "representative_V_ne_symmetric_endpoint", field->symmetric_V_ne) &&
        aim_h5_4c_field_rows_io(rows, 1, copy);
    H5Gclose(rows);
    return ok;
}

static int32_t aim_h5_write_4c_field_bie(
    const char *h5_path, const aim_4c_allspace_field_result *field,
    const aim_h5_4c_field_diagnostics *diag,
    const aim_h5_4c_adaptive_region *region_details_opt, int32_t n_region_details)
{
    if (!h5_path || !field || !diag || !diag->operator_name || !diag->density_kind[0])
        return AIM_ERR_ARG;
    const int adaptive_v2 = region_details_opt != NULL;
    if ((!adaptive_v2 && n_region_details != 0) ||
        (adaptive_v2 && (n_region_details <= 0 || n_region_details != field->n_regions ||
                         field->n_regions <= 0))) return AIM_ERR_ARG;
    for (int32_t i = 0; adaptive_v2 && i < n_region_details; ++i) {
        if (!aim_h5_4c_adaptive_region_valid(&region_details_opt[i]) ||
            region_details_opt[i].basin_row_index != i) return AIM_ERR_PARSE;
        if (region_details_opt[i].metadata_flags & AIM_H5_4C_FIELD_REGION_HAS_SYMMETRY_MAP) {
            const int32_t rep = region_details_opt[i].representative_region_index;
            if (rep < 0 || rep >= n_region_details || rep == i ||
                region_details_opt[i].symmetry_operation_index < 0 ||
                !region_details_opt[rep].active_region) return AIM_ERR_PARSE;
        } else if (region_details_opt[i].representative_region_index != i ||
                   region_details_opt[i].symmetry_operation_index != -1) return AIM_ERR_PARSE;
    }
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) {
        char cnb_grp[8];
        hid_t gbie = aim_h5_h5_group_open_opt(g_aim, aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp)));
        if (gbie < 0) {
            rc = AIM_ERR_PARSE;
        } else {
            aim_h5_h5_delete_if_exists(gbie, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD);
            hid_t gfield = aim_h5_h5_group_create(gbie, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD);
            if (gfield < 0) {
                rc = AIM_ERR_IO;
            } else {
                int ok = aim_h5_h5_replace_str_scalar(gfield, "method",
                         adaptive_v2 ? aim_h5_4c_adaptive_method :
                         field->n_regions == 2 ? aim_h5_4c_mirror_method :
                         "compactified_radial_positive_lebedev_successive_rule_v1") &&
                         aim_h5_h5_replace_str_scalar(gfield, "operator", diag->operator_name) &&
                         aim_h5_h5_replace_str_scalar(gfield, "kinetic_convention",
                                                      "signed_rest_subtracted_Dirac") &&
                         aim_h5_h5_replace_str_scalar(gfield, "kinetic",
                                                      "signed_rest_subtracted_Dirac") &&
                         aim_h5_h5_replace_str_scalar(gfield, "regional_K2_status", "open") &&
                         aim_h5_h5_replace_str_scalar(gfield, "J0_selector_M1_status", "open") &&
                         aim_h5_h5_replace_str_scalar(gfield, "state_density_kind", diag->density_kind) &&
                         aim_h5_h5_replace_i32_scalar(gfield, "selected_wfx_state", diag->selected_wfx_state) &&
                         aim_h5_h5_replace_i32_scalar(gfield, "source_root", diag->source_root) &&
                         aim_h5_h5_replace_i32_scalar(gfield, "source_symmetry", diag->source_symmetry) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "electron_count", diag->electron_count) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "rdm_trace", diag->rdm_trace) &&
                         aim_h5_h5_replace_i32_scalar(gfield, "radial_order", field->radial_order) &&
                         aim_h5_h5_replace_i32_scalar(gfield, "angular_points", field->angular_points) &&
                         aim_h5_h5_replace_i32_scalar(gfield, "spherical_radial", field->spherical_radial) &&
                         aim_h5_h5_replace_i64_scalar(gfield, "n_points", field->n_points) &&
                         aim_h5_h5_replace_i32_scalar(gfield, "error_estimate_certified", 0) &&
                         aim_h5_h5_replace_str_scalar(gfield, "error_estimate_method",
                                                      adaptive_v2 ? aim_h5_4c_adaptive_error_method :
                                                      "absolute difference between successive radial/angular rules") &&
                         aim_h5_h5_replace_i32_scalar(gfield, "closure_verified", diag->closure_verified) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "reference_N", diag->reference_N) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "reference_T_dirac", diag->reference_T_dirac) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "reference_V_ne", diag->reference_V_ne) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "reference_E_coulomb", diag->reference_E_coulomb) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "reference_E_dcg", diag->reference_E_dcg) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "reference_E_dcb", diag->reference_E_dcb) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "E_coulomb", diag->field_E_coulomb) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "E_dcg", diag->field_E_dcg) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "E_dcb", diag->field_E_dcb) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "Breit_volume_minus_G_plus_R",
                                                      diag->breit_decomposition_residual) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "field_minus_aim_one_electron",
                                                      diag->field_minus_aim_one_electron) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "field_minus_aim_two_electron",
                                                      diag->field_minus_aim_two_electron) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "field_minus_aim_total",
                                                      diag->field_minus_aim_total) &&
                         aim_h5_h5_replace_i32_scalar(gfield, "native_status", diag->native_status) &&
                         aim_h5_h5_replace_i32_scalar(gfield, "native_state_matches", diag->native_state_matches) &&
                         aim_h5_h5_replace_str_scalar(gfield, "aom_status", "omitted") &&
                         aim_h5_h5_replace_str_scalar(gfield, "aom_reason",
                             adaptive_v2 ? "adaptive vector-ray field quadrature omits atomic-overlap AOM quantities" :
                             field->n_regions == 2 ? "mirror field quadrature omits atomic-overlap AOM quantities" :
                             "the all-space field route does not compute atomic-overlap AOM quantities");
                for (int32_t k = 0; ok && k < AIM_4C_ALLSPACE_N_VALUES; ++k) {
                    char error_name[64];
                    int n = snprintf(error_name, sizeof(error_name), "successive_error_%s", aim_h5_4c_channel_names[k]);
                    ok = n > 0 && (size_t)n < sizeof(error_name) &&
                         aim_h5_h5_replace_f64_scalar(gfield, aim_h5_4c_channel_names[k], field->value[k]) &&
                         aim_h5_h5_replace_f64_scalar(gfield, error_name, field->error[k]);
                }
                const char *const host_names[4] = {
                    "native_host_one_electron", "native_host_nuclear_repulsion",
                    "native_host_two_electron", "native_host_small_small_model"
                };
                const char *const aim_names[4] = {
                    "native_aim_one_electron", "native_aim_nuclear_repulsion",
                    "native_aim_two_electron", "native_aim_small_small_model"
                };
                const char *const residual_names[4] = {
                    "native_host_minus_aim_one_electron", "native_host_minus_aim_nuclear_repulsion",
                    "native_host_minus_aim_two_electron", "native_host_minus_aim_small_small_model"
                };
                hsize_t dipole_dim[1] = {3};
                if (ok) ok = aim_h5_h5_replace_f64_arr(gfield, "reference_dipole", 1, dipole_dim,
                                                       diag->reference_dipole);
                for (int32_t k = 0; ok && k < 4; ++k) {
                    ok = aim_h5_h5_replace_f64_scalar(gfield, host_names[k], diag->native_host_terms[k]) &&
                         aim_h5_h5_replace_f64_scalar(gfield, aim_names[k], diag->native_aim_terms[k]) &&
                         aim_h5_h5_replace_f64_scalar(gfield, residual_names[k], diag->native_host_minus_aim[k]);
                }
                if (ok && adaptive_v2) {
                    ok = aim_h5_h5_replace_i32_scalar(gfield, "n_regions", field->n_regions) &&
                         aim_h5_h5_replace_i32_scalar(gfield, "dipole_integrated", 1) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "V_nn_field", field->V_nn_field) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "successive_error_V_nn_field", field->V_nn_error) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "reference_V_nn", field->reference_V_nn) &&
                         aim_h5_h5_replace_f64_scalar(gfield, "native_host_total", diag->native_host_total);
                    hid_t rows = ok ? aim_h5_h5_group_create(gfield, "regions") : -1;
                    if (rows < 0) ok = 0;
                    else {
                        ok = aim_h5_4c_adaptive_regions_io(
                            rows, 1, n_region_details, region_details_opt, NULL);
                        H5Gclose(rows);
                    }
                } else if (ok && field->n_regions == 2) {
                    ok = aim_h5_h5_replace_f64_scalar(gfield, "native_host_total", diag->native_host_total) &&
                         aim_h5_4c_write_mirror(gfield, field);
                }
                if (!ok) rc = AIM_ERR_IO;
                H5Gclose(gfield);
            }
            H5Gclose(gbie);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

static double aim_h5_elapsed_sec(const struct timespec *t0, const struct timespec *t1)
{
    return (double)(t1->tv_sec - t0->tv_sec) + 1e-9 * (double)(t1->tv_nsec - t0->tv_nsec);
}

static void aim_h5_load_explicit_parameters(aim_ctx *ctx, const char *h5_path);

int32_t aim_h5_build_and_store_approx_density(
    aim_ctx *ctx, const char *h5_path, const aim_multipole_approx_density_options *options_opt)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    if (ctx) aim_h5_load_explicit_parameters(ctx, h5_path);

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
        d4 = aim_wfx_4c_density_load_project_state(h5_path, &st);
        if (d4) {
            aim_density_source src;
            if (aim_wfx_4c_density_as_source(d4, &src) == AIM_OK) {
                nat = src.n_centers;
                ap = aim_multipole_approx_density_build_source(use_ctx, &src, options_opt, &st);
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

static int aim_h5_read_contracted_shell_archive_gid(
    hid_t g_sector,
    int32_t *n_shells_out,
    int32_t *n_prims_out,
    int32_t **center_out,
    int32_t **l_out,
    int32_t **cart_out,
    int32_t **group_out,
    int32_t **norm_out,
    int32_t **off_out,
    double **exp_out,
    double **coef_out)
{
    hid_t g_sh = aim_h5_h5_group_open_opt(g_sector, "contracted_shells");
    if (g_sh < 0) return 0;
    int32_t n_shells = 0, n_prims = 0;
    int ok = aim_h5_h5_get_i32_scalar(g_sh, "n_shell_records", &n_shells) &&
             aim_h5_h5_get_i32_scalar(g_sh, "n_primitives", &n_prims) &&
             n_shells > 0 && n_prims > 0;
    int32_t *c = NULL, *l = NULL, *ca = NULL, *gr = NULL, *no = NULL, *of = NULL;
    double *ex = NULL, *co = NULL;
    if (ok) {
        size_t nc = 0, nl = 0, nca = 0, ngr = 0, nno = 0, nof = 0, nex = 0, nco = 0;
        c = aim_h5_h5_read_i32_all(g_sh, "center_index", NULL, NULL, &nc);
        l = aim_h5_h5_read_i32_all(g_sh, "angular_momentum", NULL, NULL, &nl);
        ca = aim_h5_h5_read_i32_all(g_sh, "is_cartesian", NULL, NULL, &nca);
        gr = aim_h5_h5_read_i32_all(g_sh, "group_index", NULL, NULL, &ngr);
        no = aim_h5_h5_read_i32_all(g_sh, "coefficients_are_normalized", NULL, NULL, &nno);
        of = aim_h5_h5_read_i32_all(g_sh, "primitive_offsets", NULL, NULL, &nof);
        ex = aim_h5_h5_read_f64_all(g_sh, "exponents", NULL, NULL, &nex);
        co = aim_h5_h5_read_f64_all(g_sh, "contraction_coefficients", NULL, NULL, &nco);
        ok = c && l && ca && gr && no && of && ex && co &&
             nc == (size_t)n_shells && nl == (size_t)n_shells && nca == (size_t)n_shells &&
             ngr == (size_t)n_shells && nno == (size_t)n_shells &&
             nof == (size_t)n_shells + 1u && nex == (size_t)n_prims && nco == (size_t)n_prims &&
             of[0] == 0 && of[n_shells] == n_prims;
    }
    H5Gclose(g_sh);
    if (!ok) {
        free(c); free(l); free(ca); free(gr); free(no); free(of); free(ex); free(co);
        return 0;
    }
    *n_shells_out = n_shells; *n_prims_out = n_prims;
    *center_out = c; *l_out = l; *cart_out = ca; *group_out = gr;
    *norm_out = no; *off_out = of; *exp_out = ex; *coef_out = co;
    return 1;
}

static aim_wfn *aim_h5_try_load_host_aux_wfn(
    const char *h5_path, int32_t n_atoms, const double *atomic_Z, const double *atom_xyz)
{
    if (!h5_path || !*h5_path || !aim_is_h5_file(h5_path) || n_atoms <= 0 || !atomic_Z || !atom_xyz) return NULL;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_basis = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_basis = aim_h5_open_mol_subgroup_ro_locked(h5_path, "basis", &fid, &mol, &close_mol, &rc);
    int32_t ns = 0, np = 0;
    int32_t *c = NULL, *l = NULL, *ca = NULL, *gr = NULL, *no = NULL, *of = NULL;
    double *ex = NULL, *co = NULL;
    int ok = 0;
    if (g_basis >= 0) {
        hid_t g_aux = aim_h5_h5_group_open_opt(g_basis, "auxiliary_density");
        if (g_aux >= 0) {
            ok = aim_h5_read_contracted_shell_archive_gid(g_aux, &ns, &np, &c, &l, &ca, &gr, &no, &of, &ex, &co);
            H5Gclose(g_aux);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_basis);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok) return NULL;

    for (int32_t s = 0; s < ns; ++s) {
        if (c[s] < 0 || c[s] >= n_atoms) { ok = 0; break; }
    }
    int32_t *snp = ok ? (int32_t *)malloc((size_t)ns * sizeof(int32_t)) : NULL;
    int32_t nao = 0;
    for (int32_t s = 0; ok && snp && s < ns; ++s) {
        snp[s] = of[s + 1] - of[s];
        nao += ca[s] ? ((l[s] + 1) * (l[s] + 2) / 2) : (2 * l[s] + 1);
    }
    double occ0 = 0.0;
    double *zC = (ok && snp && nao > 0) ? (double *)calloc((size_t)nao, sizeof(double)) : NULL;
    aim_wfn *res = zC ? aim_wfn_create_gto(
        n_atoms, atomic_Z, atom_xyz, ns, c, l, snp, ex, co, ca[0], no[0], 1, &occ0, zC) : NULL;
    if (res) {
        aim_wfn_basis_shells sh = {ns, np, c, l, ca, gr, no, of, ex, co};
        (void)aim_wfn_set_basis_shells(res, &sh);
    }
    free(zC); free(snp); free(c); free(l); free(ca); free(gr); free(no); free(of); free(ex); free(co);
    return res;
}

int32_t aim_h5_write_gaussian_df(const char *h5_path, const aim_gaussian_df *gdf)
{
    if (!h5_path || !*h5_path || !gdf) return AIM_ERR_ARG;

    const aim_wfn *aux_wfn = NULL;
    aim_gaussian_df_options df_opt;
    aim_gaussian_df_options_default(&df_opt);
    const double *c_coul = NULL, *c_sob = NULL, *xc_lam = NULL, *c_xc = NULL;
    const double *t2_occ = NULL, *t2_C = NULL, *c_cur = NULL;
    int32_t n_xc = 0, n_t2 = 0;
    aim_gaussian_df_get_raw_arrays(
        gdf, &aux_wfn, &df_opt, &c_coul, &c_sob, &n_xc, &xc_lam, &c_xc,
        &n_t2, &t2_occ, &t2_C, &c_cur);
    aim_gaussian_df_report rep;
    if (!aux_wfn || !c_coul || !c_sob || aim_gaussian_df_get_report(gdf, &rep) != AIM_OK) {
        return AIM_ERR_ARG;
    }
    aim_wfn_basis_shells sh;
    if (aim_wfn_get_basis_shells(aux_wfn, &sh) != AIM_OK || sh.n_shells <= 0 || sh.n_primitives <= 0) {
        return AIM_ERR_UNSUPPORTED;
    }

    int create_standalone = 0;
    if (strchr(h5_path, '#') != NULL) {
        if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    } else {
        FILE *probe = fopen(h5_path, "rb");
        if (probe) {
            fclose(probe);
            if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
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
        hid_t fid_new = (fcpl >= 0 && fapl >= 0) ? H5Fcreate(h5_path, H5F_ACC_TRUNC, fcpl, fapl) : -1;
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
            hid_t g_geom   = ok ? aim_h5_h5_group_create(fid_new, "geometry") : -1;
            hid_t g_sys    = ok ? aim_h5_h5_group_create(fid_new, "system") : -1;
            hid_t g_bas    = ok ? aim_h5_h5_group_create(fid_new, "basis") : -1;
            hid_t g_int    = ok ? aim_h5_h5_group_create(fid_new, "integrals") : -1;
            hid_t g_approx = ok ? aim_h5_h5_group_create(fid_new, "approx_density") : -1;
            hid_t g_aim    = ok ? aim_h5_h5_group_create(fid_new, "aim") : -1;
            hid_t g_meta   = ok ? aim_h5_h5_group_create(fid_new, "metadata") : -1;
            hid_t g_fld    = ok ? aim_h5_h5_group_create(fid_new, "fields") : -1;
            hid_t g_mc     = ok ? aim_h5_h5_group_create(fid_new, "multicomponent") : -1;
            hid_t g_traj   = ok ? aim_h5_h5_group_create(fid_new, "trajectory") : -1;
            hid_t g_resp   = ok ? aim_h5_h5_group_create(fid_new, "response") : -1;
            hid_t g_pass   = ok ? aim_h5_h5_group_create(fid_new, "wfx_passthrough") : -1;
            if (g_geom < 0 || g_sys < 0 || g_bas < 0 || g_int < 0 || g_approx < 0 ||
                g_aim < 0 || g_meta < 0 || g_fld < 0 || g_mc < 0 || g_traj < 0 ||
                g_resp < 0 || g_pass < 0) {
                ok = 0;
            }
            if (ok) {
                int32_t nat = aux_wfn->n_atoms;
                hsize_t da[1] = {(hsize_t)nat};
                hsize_t dc[2] = {(hsize_t)nat, 3u};
                ok = (nat > 0 && aux_wfn->atomic_Z && aux_wfn->atom_xyz) &&
                     aim_h5_h5_put_i32_scalar(g_geom, "n_atoms", nat) &&
                     aim_h5_h5_put_f64_arr(g_geom, "nuclear_charges", 1, da, aux_wfn->atomic_Z) &&
                     aim_h5_h5_put_f64_arr(g_geom, "coordinates_bohr", 2, dc, aux_wfn->atom_xyz) &&
                     aim_h5_h5_put_f64_scalar(g_sys, "n_electrons", rep.charge_exact) &&
                     aim_h5_h5_put_i32_scalar(g_int, "has_integrals", 0) &&
                     aim_h5_h5_put_i32_attr(g_approx, "present", 1) &&
                     aim_h5_h5_put_str_scalar(g_aim, "status", "pending") &&
                     aim_h5_h5_put_i32_scalar(g_aim, "has_topology", 0) &&
                     aim_h5_h5_put_i32_scalar(g_aim, "has_basins", 0) &&
                     aim_h5_h5_put_i32_scalar(g_aim, "has_bie", 0) &&
                     aim_h5_h5_put_str_scalar(g_meta, "producer", "libaim") &&
                     aim_h5_h5_put_str_scalar(g_meta, "format_version", "1.0.0") &&
                     aim_h5_h5_put_i32_scalar(g_traj, "wfx_frame_count", 0);
            }
            if (g_geom >= 0) H5Gclose(g_geom);
            if (g_sys >= 0) H5Gclose(g_sys);
            if (g_bas >= 0) H5Gclose(g_bas);
            if (g_int >= 0) H5Gclose(g_int);
            if (g_approx >= 0) H5Gclose(g_approx);
            if (g_aim >= 0) H5Gclose(g_aim);
            if (g_meta >= 0) H5Gclose(g_meta);
            if (g_fld >= 0) H5Gclose(g_fld);
            if (g_mc >= 0) H5Gclose(g_mc);
            if (g_traj >= 0) H5Gclose(g_traj);
            if (g_resp >= 0) H5Gclose(g_resp);
            if (g_pass >= 0) H5Gclose(g_pass);
            if (H5Fclose(fid_new) < 0) ok = 0;
        }
        aim_h5_silence_h5_errors_end(old_f, old_c);
        aim_h5_io_unlock();
        if (!ok) {
            (void)remove(h5_path);
            return AIM_ERR_IO;
        }
    }

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    int32_t rc = AIM_OK;
    hid_t fid = -1, mol = -1, g_basis = -1, g_ap = -1;
    int close_mol = 0;

    g_basis = aim_h5_open_mol_subgroup_rw_locked(h5_path, "basis", &fid, &mol, &close_mol, &rc);
    if (g_basis >= 0) {
        aim_h5_h5_delete_if_exists(g_basis, "auxiliary_density");
        hid_t g_aux = aim_h5_h5_group_create(g_basis, "auxiliary_density");
        hid_t g_sh = g_aux >= 0 ? aim_h5_h5_group_create(g_aux, "contracted_shells") : -1;
        int ok = 0;
        if (g_sh >= 0) {
            hsize_t ds[1] = {(hsize_t)sh.n_shells};
            hsize_t doff[1] = {(hsize_t)sh.n_shells + 1u};
            hsize_t dp[1] = {(hsize_t)sh.n_primitives};
            ok = aim_h5_h5_put_i32_scalar(g_sh, "n_shell_records", sh.n_shells) &&
                 aim_h5_h5_put_i32_scalar(g_sh, "n_primitives", sh.n_primitives) &&
                 aim_h5_h5_put_i32_arr(g_sh, "center_index", 1, ds, sh.center_index) &&
                 aim_h5_h5_put_i32_arr(g_sh, "angular_momentum", 1, ds, sh.angular_momentum) &&
                 aim_h5_h5_put_i32_arr(g_sh, "is_cartesian", 1, ds, sh.is_cartesian) &&
                 aim_h5_h5_put_i32_arr(g_sh, "group_index", 1, ds, sh.group_index) &&
                 aim_h5_h5_put_i32_arr(g_sh, "coefficients_are_normalized", 1, ds, sh.coefficients_are_normalized) &&
                 aim_h5_h5_put_i32_arr(g_sh, "primitive_offsets", 1, doff, sh.primitive_offsets) &&
                 aim_h5_h5_put_f64_arr(g_sh, "exponents", 1, dp, sh.exponents) &&
                 aim_h5_h5_put_f64_arr(g_sh, "contraction_coefficients", 1, dp, sh.contraction_coefficients);
            H5Gclose(g_sh);
        }
        if (g_aux >= 0) H5Gclose(g_aux);
        if (!ok) rc = AIM_ERR_IO;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_basis);

    if (rc == AIM_OK) {
        fid = -1; mol = -1; close_mol = 0;
        g_ap = aim_h5_open_mol_subgroup_rw_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &rc);
        if (g_ap >= 0) {
            aim_h5_h5_delete_if_exists(g_ap, "gaussian_df");
            hid_t g_df = aim_h5_h5_group_create(g_ap, "gaussian_df");
            int ok = 0;
            if (g_df >= 0) {
                int32_t nat = aux_wfn->n_atoms;
                int32_t naux = aux_wfn->nao;
                hsize_t d_na[1] = {(hsize_t)nat};
                hsize_t d_n3[2] = {(hsize_t)nat, 3u};
                hsize_t d_3[1]  = {3u};
                hsize_t d_aux[1] = {(hsize_t)naux};
                ok = aim_h5_h5_put_i32_scalar(g_df, "schema_version", 1) &&
                     aim_h5_h5_put_i32_scalar(g_df, "present", 1) &&
                     aim_h5_h5_put_i32_scalar(g_df, "max_l_aux", df_opt.max_l_aux) &&
                     aim_h5_h5_put_i32_scalar(g_df, "disable_tier2", df_opt.disable_tier2) &&
                     aim_h5_h5_put_i32_scalar(g_df, "validate_samples", df_opt.validate_samples) &&
                     aim_h5_h5_put_f64_scalar(g_df, "aux_lindep", df_opt.aux_lindep) &&
                     aim_h5_h5_put_f64_scalar(g_df, "metric_lindep", df_opt.metric_lindep) &&
                     aim_h5_h5_put_f64_scalar(g_df, "sobolev_tau_bohr2", df_opt.sobolev_tau_bohr2) &&
                     aim_h5_h5_put_f64_scalar(g_df, "xc_eig_tol", df_opt.xc_eig_tol) &&
                     aim_h5_h5_put_f64_scalar(g_df, "tier2_occ_tol", df_opt.tier2_occ_tol) &&
                     aim_h5_h5_put_i32_scalar(g_df, "used_host_aux", rep.used_host_aux) &&
                     aim_h5_h5_put_i32_scalar(g_df, "is_four_component", rep.is_four_component) &&
                     aim_h5_h5_put_i32_scalar(g_df, "n_centers", rep.n_centers) &&
                     aim_h5_h5_put_i32_scalar(g_df, "n_aux_shells", rep.n_aux_shells) &&
                     aim_h5_h5_put_i32_scalar(g_df, "n_aux_funcs", rep.n_aux_funcs) &&
                     aim_h5_h5_put_i32_scalar(g_df, "n_coulomb_fit", rep.n_coulomb_fit) &&
                     aim_h5_h5_put_i32_scalar(g_df, "n_sobolev_fit", rep.n_sobolev_fit) &&
                     aim_h5_h5_put_i32_scalar(g_df, "n_xc_input_modes", rep.n_xc_input_modes) &&
                     aim_h5_h5_put_i32_scalar(g_df, "n_xc_compressed_modes", n_xc) &&
                     aim_h5_h5_put_i32_scalar(g_df, "n_tier2_modes", n_t2) &&
                     aim_h5_h5_put_i32_scalar(g_df, "n_validate_pts", rep.n_validate_pts) &&
                     aim_h5_h5_put_i32_scalar(g_df, "n_extra_rhs", rep.n_extra_rhs) &&
                     aim_h5_h5_put_f64_scalar(g_df, "charge_exact", rep.charge_exact) &&
                     aim_h5_h5_put_f64_scalar(g_df, "charge_coulomb_fit", rep.charge_coulomb_fit) &&
                     aim_h5_h5_put_f64_scalar(g_df, "charge_sobolev_fit", rep.charge_sobolev_fit) &&
                     aim_h5_h5_put_f64_scalar(g_df, "coulomb_self_exact_ha", rep.coulomb_self_exact_ha) &&
                     aim_h5_h5_put_f64_scalar(g_df, "coulomb_self_fit_ha", rep.coulomb_self_fit_ha) &&
                     aim_h5_h5_put_f64_scalar(g_df, "coulomb_residual_ha", rep.coulomb_residual_ha) &&
                     aim_h5_h5_put_f64_scalar(g_df, "schwarz_max_pair_diag_ha", rep.schwarz_max_pair_diag_ha) &&
                     aim_h5_h5_put_f64_scalar(g_df, "sobolev_h1_residual", rep.sobolev_h1_residual) &&
                     aim_h5_h5_put_f64_scalar(g_df, "tier2_trace", rep.tier2_trace) &&
                     aim_h5_h5_put_f64_scalar(g_df, "tier2_kinetic_residual_ha", rep.tier2_kinetic_residual_ha) &&
                     aim_h5_h5_put_f64_scalar(g_df, "sample_max_err_rho", rep.sample_max_err_rho) &&
                     aim_h5_h5_put_f64_scalar(g_df, "sample_max_err_grad", rep.sample_max_err_grad) &&
                     aim_h5_h5_put_f64_scalar(g_df, "sample_max_err_hess", rep.sample_max_err_hess) &&
                     aim_h5_h5_put_i32_scalar(g_df, "has_current_4c", c_cur != NULL) &&
                     aim_h5_h5_put_f64_arr(g_df, "atoms_Z", 1, d_na, aux_wfn->atomic_Z) &&
                     aim_h5_h5_put_f64_arr(g_df, "atoms_xyz_bohr", 2, d_n3, aux_wfn->atom_xyz) &&
                     aim_h5_h5_put_f64_arr(g_df, "dipole_exact", 1, d_3, rep.dipole_exact) &&
                     aim_h5_h5_put_f64_arr(g_df, "dipole_coulomb_fit", 1, d_3, rep.dipole_coulomb_fit) &&
                     aim_h5_h5_put_f64_arr(g_df, "c_coulomb", 1, d_aux, c_coul) &&
                     aim_h5_h5_put_f64_arr(g_df, "c_sobolev", 1, d_aux, c_sob);
                if (ok && n_xc > 0 && xc_lam && c_xc) {
                    hsize_t d_x1[1] = {(hsize_t)n_xc};
                    hsize_t d_x2[2] = {(hsize_t)n_xc, (hsize_t)naux};
                    ok = aim_h5_h5_put_f64_arr(g_df, "xc_lambdas", 1, d_x1, xc_lam) &&
                         aim_h5_h5_put_f64_arr(g_df, "c_xc_modes", 2, d_x2, c_xc);
                }
                if (ok && n_t2 > 0 && t2_occ && t2_C) {
                    hsize_t d_t1[1] = {(hsize_t)n_t2};
                    hsize_t d_t2[2] = {(hsize_t)n_t2, (hsize_t)naux};
                    ok = aim_h5_h5_put_f64_arr(g_df, "tier2_occ", 1, d_t1, t2_occ) &&
                         aim_h5_h5_put_f64_arr(g_df, "tier2_coeffs", 2, d_t2, t2_C);
                }
                if (ok && c_cur) {
                    hsize_t d_c4[2] = {3u, (hsize_t)naux};
                    ok = aim_h5_h5_put_f64_arr(g_df, "c_current_4c", 2, d_c4, c_cur);
                }
                H5Gclose(g_df);
            }
            if (!ok) rc = AIM_ERR_IO;
        }
        aim_h5_close_mol_handles(fid, mol, close_mol, g_ap);
    }

    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

aim_gaussian_df *aim_h5_load_gaussian_df(const char *h5_path, int32_t *status_out)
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

    int32_t rc = AIM_OK;
    int32_t ns = 0, np = 0;
    int32_t *sh_c = NULL, *sh_l = NULL, *sh_ca = NULL, *sh_gr = NULL, *sh_no = NULL, *sh_of = NULL;
    double *sh_ex = NULL, *sh_co = NULL;
    int have_sh = 0;

    hid_t fid = -1, mol = -1, g_basis = -1; int close_mol = 0;
    g_basis = aim_h5_open_mol_subgroup_ro_locked(h5_path, "basis", &fid, &mol, &close_mol, &rc);
    if (g_basis >= 0) {
        hid_t g_aux = aim_h5_h5_group_open_opt(g_basis, "auxiliary_density");
        if (g_aux >= 0) {
            have_sh = aim_h5_read_contracted_shell_archive_gid(
                g_aux, &ns, &np, &sh_c, &sh_l, &sh_ca, &sh_gr, &sh_no, &sh_of, &sh_ex, &sh_co);
            H5Gclose(g_aux);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_basis);

    aim_gaussian_df_report rep;
    memset(&rep, 0, sizeof(rep));
    aim_gaussian_df_options df_opt;
    aim_gaussian_df_options_default(&df_opt);
    double *at_Z = NULL, *at_xyz = NULL, *dip_e = NULL, *dip_f = NULL;
    double *c_coul = NULL, *c_sob = NULL, *xc_lam = NULL, *c_xc = NULL;
    double *t2_occ = NULL, *t2_C = NULL, *c_cur = NULL;
    int32_t n_atoms = 0, naux = 0, n_xc = 0, n_t2 = 0, has_cur = 0;
    int df_ok = 0;

    if (have_sh) {
        fid = -1; mol = -1; close_mol = 0; rc = AIM_OK;
        hid_t g_ap = aim_h5_open_mol_subgroup_ro_locked(h5_path, "approx_density", &fid, &mol, &close_mol, &rc);
        hid_t g_df = (g_ap >= 0) ? aim_h5_h5_group_open_opt(g_ap, "gaussian_df") : -1;
        if (g_df >= 0) {
            int32_t sv = 0, pres = 0;
            if (aim_h5_h5_get_i32_scalar(g_df, "schema_version", &sv) && sv == 1 &&
                aim_h5_h5_get_i32_scalar(g_df, "present", &pres) && pres == 1 &&
                aim_h5_h5_get_f64_scalar(g_df, "sobolev_tau_bohr2", &df_opt.sobolev_tau_bohr2) &&
                aim_h5_h5_get_i32_scalar(g_df, "used_host_aux", &rep.used_host_aux) &&
                aim_h5_h5_get_i32_scalar(g_df, "is_four_component", &rep.is_four_component) &&
                aim_h5_h5_get_i32_scalar(g_df, "n_centers", &rep.n_centers) &&
                aim_h5_h5_get_i32_scalar(g_df, "n_aux_shells", &rep.n_aux_shells) &&
                aim_h5_h5_get_i32_scalar(g_df, "n_aux_funcs", &rep.n_aux_funcs) &&
                aim_h5_h5_get_i32_scalar(g_df, "n_coulomb_fit", &rep.n_coulomb_fit) &&
                aim_h5_h5_get_i32_scalar(g_df, "n_sobolev_fit", &rep.n_sobolev_fit) &&
                aim_h5_h5_get_i32_scalar(g_df, "n_xc_input_modes", &rep.n_xc_input_modes) &&
                aim_h5_h5_get_i32_scalar(g_df, "n_xc_compressed_modes", &n_xc) &&
                aim_h5_h5_get_i32_scalar(g_df, "n_tier2_modes", &n_t2) &&
                aim_h5_h5_get_i32_scalar(g_df, "n_validate_pts", &rep.n_validate_pts) &&
                aim_h5_h5_get_i32_scalar(g_df, "n_extra_rhs", &rep.n_extra_rhs) &&
                aim_h5_h5_get_f64_scalar(g_df, "charge_exact", &rep.charge_exact) &&
                aim_h5_h5_get_f64_scalar(g_df, "charge_coulomb_fit", &rep.charge_coulomb_fit) &&
                aim_h5_h5_get_f64_scalar(g_df, "charge_sobolev_fit", &rep.charge_sobolev_fit) &&
                aim_h5_h5_get_f64_scalar(g_df, "coulomb_self_exact_ha", &rep.coulomb_self_exact_ha) &&
                aim_h5_h5_get_f64_scalar(g_df, "coulomb_self_fit_ha", &rep.coulomb_self_fit_ha) &&
                aim_h5_h5_get_f64_scalar(g_df, "coulomb_residual_ha", &rep.coulomb_residual_ha) &&
                aim_h5_h5_get_f64_scalar(g_df, "schwarz_max_pair_diag_ha", &rep.schwarz_max_pair_diag_ha) &&
                aim_h5_h5_get_f64_scalar(g_df, "sobolev_h1_residual", &rep.sobolev_h1_residual) &&
                aim_h5_h5_get_f64_scalar(g_df, "tier2_trace", &rep.tier2_trace) &&
                aim_h5_h5_get_f64_scalar(g_df, "tier2_kinetic_residual_ha", &rep.tier2_kinetic_residual_ha) &&
                aim_h5_h5_get_f64_scalar(g_df, "sample_max_err_rho", &rep.sample_max_err_rho) &&
                aim_h5_h5_get_f64_scalar(g_df, "sample_max_err_grad", &rep.sample_max_err_grad) &&
                aim_h5_h5_get_f64_scalar(g_df, "sample_max_err_hess", &rep.sample_max_err_hess) &&
                aim_h5_h5_get_i32_scalar(g_df, "has_current_4c", &has_cur) &&
                rep.n_aux_funcs > 0 && n_xc >= 0 && n_t2 >= 0) {
                int32_t max_l_tmp = 0, dis_t2 = 0, vsamp = 0;
                double ax_l = 0.0, met_l = 0.0, xc_t = 0.0, t2_t = 0.0;
                if (aim_h5_h5_get_i32_scalar(g_df, "max_l_aux", &max_l_tmp)) {
                    df_opt.max_l_aux = max_l_tmp;
                    df_opt.max_l_aux_explicit = 1;
                }
                if (aim_h5_h5_get_i32_scalar(g_df, "disable_tier2", &dis_t2)) df_opt.disable_tier2 = dis_t2;
                if (aim_h5_h5_get_i32_scalar(g_df, "validate_samples", &vsamp)) df_opt.validate_samples = vsamp;
                if (aim_h5_h5_get_f64_scalar(g_df, "aux_lindep", &ax_l)) df_opt.aux_lindep = ax_l;
                if (aim_h5_h5_get_f64_scalar(g_df, "metric_lindep", &met_l)) df_opt.metric_lindep = met_l;
                if (aim_h5_h5_get_f64_scalar(g_df, "xc_eig_tol", &xc_t)) df_opt.xc_eig_tol = xc_t;
                if (aim_h5_h5_get_f64_scalar(g_df, "tier2_occ_tol", &t2_t)) df_opt.tier2_occ_tol = t2_t;
                rep.n_xc_compressed_modes = n_xc;
                rep.n_tier2_modes = n_t2;
                naux = rep.n_aux_funcs;
                size_t n_az = 0, n_ax = 0, n_de = 0, n_df = 0, n_cc = 0, n_cs = 0;
                at_Z = aim_h5_h5_read_f64_all(g_df, "atoms_Z", NULL, NULL, &n_az);
                at_xyz = aim_h5_h5_read_f64_all(g_df, "atoms_xyz_bohr", NULL, NULL, &n_ax);
                dip_e = aim_h5_h5_read_f64_all(g_df, "dipole_exact", NULL, NULL, &n_de);
                dip_f = aim_h5_h5_read_f64_all(g_df, "dipole_coulomb_fit", NULL, NULL, &n_df);
                c_coul = aim_h5_h5_read_f64_all(g_df, "c_coulomb", NULL, NULL, &n_cc);
                c_sob = aim_h5_h5_read_f64_all(g_df, "c_sobolev", NULL, NULL, &n_cs);
                if (at_Z && at_xyz && dip_e && dip_f && c_coul && c_sob &&
                    n_az > 0 && n_ax == 3u * n_az && n_de == 3u && n_df == 3u &&
                    n_cc == (size_t)naux && n_cs == (size_t)naux) {
                    n_atoms = (int32_t)n_az;
                    memcpy(rep.dipole_exact, dip_e, 3u * sizeof(double));
                    memcpy(rep.dipole_coulomb_fit, dip_f, 3u * sizeof(double));
                    df_ok = 1;
                    if (n_xc > 0) {
                        size_t n1 = 0, n2 = 0;
                        xc_lam = aim_h5_h5_read_f64_all(g_df, "xc_lambdas", NULL, NULL, &n1);
                        c_xc = aim_h5_h5_read_f64_all(g_df, "c_xc_modes", NULL, NULL, &n2);
                        if (!xc_lam || !c_xc || n1 != (size_t)n_xc || n2 != (size_t)n_xc * (size_t)naux) df_ok = 0;
                    }
                    if (df_ok && n_t2 > 0) {
                        size_t n1 = 0, n2 = 0;
                        t2_occ = aim_h5_h5_read_f64_all(g_df, "tier2_occ", NULL, NULL, &n1);
                        t2_C = aim_h5_h5_read_f64_all(g_df, "tier2_coeffs", NULL, NULL, &n2);
                        if (!t2_occ || !t2_C || n1 != (size_t)n_t2 || n2 != (size_t)n_t2 * (size_t)naux) df_ok = 0;
                    }
                    if (df_ok && has_cur) {
                        size_t n1 = 0;
                        c_cur = aim_h5_h5_read_f64_all(g_df, "c_current_4c", NULL, NULL, &n1);
                        if (!c_cur || n1 != 3u * (size_t)naux) df_ok = 0;
                    }
                }
            }
            H5Gclose(g_df);
        }
        aim_h5_close_mol_handles(fid, mol, close_mol, g_ap);
    }
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    aim_gaussian_df *res = NULL;
    if (have_sh && df_ok) {
        aim_wfn_basis_shells sh = {ns, np, sh_c, sh_l, sh_ca, sh_gr, sh_no, sh_of, sh_ex, sh_co};
        res = aim_gaussian_df_from_raw(
            n_atoms, at_Z, at_xyz, &sh, &rep, &df_opt, c_coul, c_sob,
            n_xc, xc_lam, c_xc, n_t2, t2_occ, t2_C, c_cur, &rc);
    } else {
        rc = have_sh ? AIM_ERR_PARSE : AIM_ERR_UNSUPPORTED;
    }

    free(sh_c); free(sh_l); free(sh_ca); free(sh_gr); free(sh_no); free(sh_of); free(sh_ex); free(sh_co);
    free(at_Z); free(at_xyz); free(dip_e); free(dip_f); free(c_coul); free(c_sob);
    free(xc_lam); free(c_xc); free(t2_occ); free(t2_C); free(c_cur);
    if (status_out) *status_out = rc;
    return res;
}

int32_t aim_h5_read_eval_mode(const char *h5_path, int32_t *df_mode_out, int32_t *research_grade_out)
{
    if (!h5_path || !*h5_path || (!df_mode_out && !research_grade_out)) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    int32_t mode = AIM_DF_MODE_EXACT;
    int32_t rg = 1;
    if (g_aim >= 0) {
        char mbuf[64] = {0};
        if (aim_h5_h5_get_str_scalar(g_aim, "eval_mode", mbuf, sizeof(mbuf))) {
            if (strcmp(mbuf, "df_only") == 0) mode = AIM_DF_MODE_ONLY;
            else if (strcmp(mbuf, "df_polish") == 0) mode = AIM_DF_MODE_POLISH;
            else mode = AIM_DF_MODE_EXACT;
        }
        int32_t rg_val = 1;
        if (aim_h5_h5_get_i32_scalar(g_aim, "research_grade", &rg_val)) {
            rg = (rg_val != 0);
        } else {
            rg = (mode != AIM_DF_MODE_ONLY);
        }
    } else if (fid < 0) {
        rc = AIM_ERR_IO;
    } else {
        rc = AIM_OK;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (rc == AIM_OK) {
        if (df_mode_out) *df_mode_out = mode;
        if (research_grade_out) *research_grade_out = rg;
    }
    return rc;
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
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);

    double dc = NAN, pt = NAN, sf = NAN;
    int32_t dc_ov = 0, pt_ov = 0;
    if (g_aim >= 0) {
        rc = AIM_OK;
        if (density_cutoff_out_opt && !aim_h5_h5_get_f64_scalar(g_aim, "density_cutoff", &dc)) {
            rc = AIM_ERR_UNSUPPORTED;
        }
        if (rc == AIM_OK && population_tolerance_out_opt &&
            !aim_h5_h5_get_f64_scalar(g_aim, "population_tolerance", &pt)) {
            rc = AIM_ERR_UNSUPPORTED;
        }
        if (rc == AIM_OK && scale_factor_out_opt &&
            !aim_h5_h5_get_f64_scalar(g_aim, "scale_factor", &sf)) {
            rc = AIM_ERR_UNSUPPORTED;
        }
        if (rc == AIM_OK && cutoff_override_out_opt) {
            int32_t v = 0;
            if (aim_h5_h5_get_i32_scalar(g_aim, "density_cutoff_override", &v)) dc_ov = (v != 0);
        }
        if (rc == AIM_OK && pop_tol_override_out_opt) {
            int32_t v = 0;
            if (aim_h5_h5_get_i32_scalar(g_aim, "population_tolerance_override", &v)) pt_ov = (v != 0);
        }
    } else if (fid < 0) {
        rc = AIM_ERR_IO;
    } else {
        rc = AIM_ERR_UNSUPPORTED;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    if (rc == AIM_OK) {
        if (density_cutoff_out_opt) *density_cutoff_out_opt = dc;
        if (population_tolerance_out_opt) *population_tolerance_out_opt = pt;
        if (scale_factor_out_opt) *scale_factor_out_opt = sf;
        if (cutoff_override_out_opt) *cutoff_override_out_opt = dc_ov;
        if (pop_tol_override_out_opt) *pop_tol_override_out_opt = pt_ov;
    }
    return rc;
}

/* The cusp test of aim_multinuclear_basin at the nuclei that the listed basins hold, from the wavefunction stored in the
 * file. Nothing is evaluated, and every held nucleus keeps cusp -1, when the file holds no nonrelativistic wavefunction
 * that loads: a relativistic state has no Kato cusp to compare with. */
static void aim_h5_multinuclear_cusp(const char *h5_path, int32_t n, aim_multinuclear_basin *out)
{
    if (n <= 0) return;
    aim_wfn *wfn = aim_wfn_load_file(h5_path, NULL, NULL, NULL, NULL);
    if (!wfn) return;
    double *scratch = (double *)malloc((size_t)(wfn->nao > 0 ? wfn->nao : 1) * 10u * sizeof(double));
    if (scratch) {
        for (int32_t i = 0; i < n; ++i) {
            aim_multinuclear_basin *m = &out[i];
            const int32_t listed = m->n_nuclei < AIM_MULTINUCLEAR_MAX_NUCLEI ? m->n_nuclei : AIM_MULTINUCLEAR_MAX_NUCLEI;
            for (int32_t k = 0; k < listed; ++k) {
                const int32_t a = m->nuclei[k];
                if (m->cusp[k] == 0 || a < 0 || a >= wfn->n_atoms) continue;
                double rho = 0.0, g[3] = {0.0, 0.0, 0.0};
                aim_eval_density_point_buf(wfn, &wfn->atom_xyz[3 * (size_t)a], 1, scratch, &rho, g, NULL, NULL, NULL, NULL);
                const double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
                const double z = wfn->atomic_Z[a];
                if (!isfinite(rho) || !isfinite(gn) || !(z > 0.0)) continue;
                m->rho[k] = rho;
                m->grad[k] = gn;
                m->two_z_rho[k] = 2.0 * z * rho;
                m->cusp[k] = (2.0 * z * rho > gn) ? 1 : 2;
            }
        }
    }
    free(scratch);
    aim_wfn_destroy(wfn);
}

int32_t aim_h5_read_multinuclear_basins(
    const char *h5_path, int32_t capacity, aim_multinuclear_basin *out, int32_t *n_out)
{
    if (!h5_path || !*h5_path || !n_out || capacity < 0 || (capacity > 0 && !out)) return AIM_ERR_ARG;
    *n_out = 0;
    int32_t nb = 0, has_bie = 0;
    int32_t rc = aim_h5_read_basins(h5_path, &nb, &has_bie, 0, NULL, NULL);
    if (rc != AIM_OK) return rc;
    if (nb <= 0 || (size_t)nb > SIZE_MAX / sizeof(aim_atom_result)) return AIM_ERR_PARSE;
    aim_atom_result *rows = (aim_atom_result *)calloc((size_t)nb, sizeof(*rows));
    int32_t *count = (int32_t *)calloc((size_t)nb, sizeof(int32_t));
    if (!rows || !count) { free(rows); free(count); return AIM_ERR_NOMEM; }
    rc = aim_h5_read_basins(h5_path, &nb, &has_bie, nb, rows, NULL);
    if (rc != AIM_OK) { free(rows); free(count); return rc; }
    for (int32_t r = 0; r < nb; ++r) {
        const int32_t h = rows[r].host_basin;
        if (h > 0 && h <= nb) ++count[h - 1];
    }
    /* element symbols of the nuclei, from the stored geometry, for the names */
    double *atn = NULL;
    size_t n_atn = 0;
    if (aim_is_h5_file(h5_path)) {
        aim_h5_io_lock();
        H5E_auto2_t old_func = NULL; void *old_client = NULL;
        aim_h5_silence_h5_errors_begin(&old_func, &old_client);
        hid_t fid = -1, mol = -1, ggeom = -1; int close_mol = 0; int32_t g_rc = AIM_OK;
        ggeom = aim_h5_open_mol_subgroup_ro_locked(h5_path, "geometry", &fid, &mol, &close_mol, &g_rc);
        if (ggeom >= 0) atn = aim_h5_h5_read_f64_all(ggeom, "atomic_numbers", NULL, NULL, &n_atn);
        aim_h5_close_mol_handles(fid, mol, close_mol, ggeom);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
    }
    int32_t total = 0;
    for (int32_t r = 0; r < nb; ++r) {
        if (count[r] <= 0) continue;
        if (total < capacity) {
            aim_multinuclear_basin *m = &out[total];
            memset(m, 0, sizeof(*m));
            m->basin_row = r;
            m->nuclear_charge = rows[r].nuclear_charge;
            m->N = rows[r].N;
            m->q = rows[r].q;
            for (int32_t k = 0; k < AIM_MULTINUCLEAR_MAX_NUCLEI; ++k) {
                m->rho[k] = m->grad[k] = m->two_z_rho[k] = NAN;
                m->cusp[k] = -1;
            }
            if (rows[r].atom_index >= 0 && m->n_nuclei < AIM_MULTINUCLEAR_MAX_NUCLEI) {
                m->nuclei[m->n_nuclei] = rows[r].atom_index;
                m->cusp[m->n_nuclei] = 0; /* its own attractor */
            }
            if (rows[r].atom_index >= 0) ++m->n_nuclei;
            for (int32_t q = 0; q < nb; ++q) {
                if (rows[q].host_basin != r + 1) continue;
                if (m->n_nuclei < AIM_MULTINUCLEAR_MAX_NUCLEI) m->nuclei[m->n_nuclei] = rows[q].atom_index;
                ++m->n_nuclei;
            }
            size_t used = 0;
            const int32_t listed = m->n_nuclei < AIM_MULTINUCLEAR_MAX_NUCLEI ? m->n_nuclei : AIM_MULTINUCLEAR_MAX_NUCLEI;
            for (int32_t k = 0; k < listed && used + 1u < sizeof(m->name); ++k) {
                const int32_t ni = m->nuclei[k];
                const char *sym = (atn && ni >= 0 && (size_t)ni < n_atn) ? aim_element_symbol((int32_t)llround(atn[ni])) : NULL;
                const int w = snprintf(m->name + used, sizeof(m->name) - used, "%s%s%d", k ? "+" : "",
                                       sym ? sym : "A", (int)(ni + 1));
                if (w < 0 || (size_t)w >= sizeof(m->name) - used) break;
                used += (size_t)w;
            }
        }
        ++total;
    }
    free(atn); free(rows); free(count);
    if (total > 0) aim_h5_multinuclear_cusp(h5_path, total < capacity ? total : capacity, out);
    *n_out = total;
    return AIM_OK;
}

static int aim_h5_bie_partition_known(const char *name)
{
    return name && (strcmp(name, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY) == 0 ||
                    strcmp(name, AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM) == 0 ||
                    strcmp(name, AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD) == 0);
}

int32_t aim_h5_write_bie_partition(const char *h5_path, const char *partition)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    const int clear = (!partition || !*partition);
    if (!clear && !aim_h5_bie_partition_known(partition)) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t rc = AIM_OK;
    hid_t g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    int labelled = 0, ok = 1;
    if (g_aim >= 0) {
        char cnb_grp[8];
        const char *names[2] = {"basins", aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp))};
        for (int k = 0; k < 2; ++k) {
            hid_t grp = aim_h5_h5_group_open_opt(g_aim, names[k]);
            if (grp < 0) continue;
            if (clear) {
                if (H5Aexists(grp, "partition") > 0) (void)H5Adelete(grp, "partition");
            } else if (aim_h5_h5_replace_str_attr(grp, "partition", partition)) {
                if (k == 0) labelled = 1;
            } else {
                ok = 0;
            }
            H5Gclose(grp);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (g_aim < 0 && rc == AIM_OK) rc = AIM_ERR_IO;
    if (rc != AIM_OK) return rc;
    if (!ok) return AIM_ERR_IO;
    return (clear || labelled) ? AIM_OK : AIM_ERR_PARSE;
}

int32_t aim_h5_read_bie_partition(
    const char *h5_path, char *out, size_t capacity, int32_t *inferred_out)
{
    if (!h5_path || !*h5_path || !out || capacity < 32u) return AIM_ERR_ARG;
    out[0] = '\0';
    if (inferred_out) *inferred_out = 0;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    int32_t rc = AIM_ERR_UNSUPPORTED;
    if (g_aim >= 0) {
        int32_t has_bie = 0;
        const int have_flag = aim_h5_h5_get_i32_scalar(g_aim, "has_bie", &has_bie);
        char cnb_grp[8];
        hid_t gbie = aim_h5_h5_group_open_opt(g_aim, aim_h5_compat_name(g_aim, "bie", cnb_grp, sizeof(cnb_grp)));
        hid_t gbas = aim_h5_h5_group_open_opt(g_aim, "basins");
        if ((have_flag && has_bie) || (!have_flag && gbie >= 0)) {
            char name[64] = {0};
            if ((gbie >= 0 && aim_h5_h5_get_str_attr(gbie, "partition", name, sizeof(name)) && aim_h5_bie_partition_known(name)) ||
                (gbas >= 0 && aim_h5_h5_get_str_attr(gbas, "partition", name, sizeof(name)) && aim_h5_bie_partition_known(name))) {
                (void)snprintf(out, capacity, "%s", name);
                rc = AIM_OK;
            } else if (gbie >= 0) {
                /* written before the partition was recorded: the datasets imply it */
                int32_t is4c = 0;
                const int field = aim_h5_h5_link_exists(gbie, "punctured_maxwell_field");
                const int topological = aim_h5_h5_link_exists(gbie, "V_ne_electron") ||
                                        aim_h5_h5_link_exists(gbie, "4c_E_coulomb") ||
                                        (aim_h5_h5_get_i32_scalar(gbie, "is_four_component", &is4c) && is4c);
                if (field || topological || aim_h5_h5_link_exists(gbie, "e_intra")) {
                    const char *inferred = field ? AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD :
                                           (topological ? AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM :
                                                          AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY);
                    (void)snprintf(out, capacity, "%s", inferred);
                    if (inferred_out) *inferred_out = 1;
                    rc = AIM_OK;
                }
            }
        }
        if (gbie >= 0) H5Gclose(gbie);
        if (gbas >= 0) H5Gclose(gbas);
    } else {
        rc = open_rc != AIM_OK ? open_rc : AIM_ERR_UNSUPPORTED;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_bie_status(const char *h5_path, aim_h5_bie_status_record *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t open_rc = AIM_ERR_IO;
    hid_t g = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    int32_t rc = AIM_ERR_UNSUPPORTED;
    if (g >= 0) {
        char status[32] = {0}, reason[128] = {0};
        if (aim_h5_h5_link_exists(g, "bie_status")) {
            if (!aim_h5_h5_get_str_scalar(g, "bie_status", status, sizeof(status))) {
                rc = AIM_ERR_PARSE;
            } else if (strcmp(status, "available") != 0 && strcmp(status, "unavailable") != 0 &&
                       strcmp(status, "unsupported") != 0 && strcmp(status, "convergence_unresolved") != 0 &&
                       strcmp(status, "not_requested") != 0) {
                rc = AIM_ERR_PARSE;
            } else if (aim_h5_h5_link_exists(g, "bie_reason") &&
                       !aim_h5_h5_get_str_scalar(g, "bie_reason", reason, sizeof(reason))) {
                rc = AIM_ERR_PARSE;
            } else {
                memcpy(out->status, status, strlen(status) + 1u);
                memcpy(out->reason, reason, strlen(reason) + 1u);
                out->recorded = 1;
                rc = AIM_OK;
            }
        } else {
            int32_t has_bie = 0;
            const int have_flag = aim_h5_h5_get_i32_scalar(g, "has_bie", &has_bie);
            char cnb_grp[8];
            hid_t gbie = aim_h5_h5_group_open_opt(g, aim_h5_compat_name(g, "bie", cnb_grp, sizeof(cnb_grp)));
            hid_t gbas = aim_h5_h5_group_open_opt(g, "basins");
            char cnb_energy[16];
            const int has_energy = (gbie >= 0 && (aim_h5_h5_link_exists(gbie, "e_intra") ||
                                                   aim_h5_h5_link_exists(gbie, "E_BIE"))) ||
                (gbas >= 0 && aim_h5_h5_link_exists(gbas,
                    aim_h5_compat_name(gbas, "E_BIE", cnb_energy, sizeof(cnb_energy))));
            if (have_flag && has_bie != 0 && has_bie != 1) {
                rc = AIM_ERR_PARSE;
            } else if (has_energy && (!have_flag || has_bie != 0)) {
                memcpy(out->status, "available", sizeof("available"));
                out->inferred = 1;
                rc = AIM_OK;
            }
            if (gbie >= 0) H5Gclose(gbie);
            if (gbas >= 0) H5Gclose(gbas);
        }
    } else {
        rc = open_rc != AIM_OK ? open_rc : AIM_ERR_UNSUPPORTED;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

int32_t aim_h5_read_project_refusal(
    const char *h5_path, char *code_out, size_t code_capacity,
    char *reason_out, size_t reason_capacity, int32_t *n_degenerate_out)
{
    if (!h5_path || !*h5_path || (code_out && code_capacity == 0) || (reason_out && reason_capacity == 0))
        return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0; int32_t rc = AIM_OK;
    g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    char status[64] = {0}, code[64] = {0}, reason[1024] = {0};
    int32_t n_deg = 0;
    if (g_aim >= 0) {
        rc = AIM_OK;
        if (!aim_h5_h5_get_str_scalar(g_aim, "status", status, sizeof(status)) || strcmp(status, "refused") != 0) {
            rc = AIM_ERR_UNSUPPORTED;
        } else {
            (void)aim_h5_h5_get_str_scalar(g_aim, "refusal_code", code, sizeof(code));
            (void)aim_h5_h5_get_str_scalar(g_aim, "refusal_reason", reason, sizeof(reason));
            (void)aim_h5_h5_get_i32_scalar(g_aim, "refusal_degenerate_points", &n_deg);
        }
    } else if (fid < 0) {
        rc = AIM_ERR_IO;
    } else {
        rc = AIM_ERR_UNSUPPORTED;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (rc != AIM_OK) return rc;
    if ((code_out && strlen(code) >= code_capacity) || (reason_out && strlen(reason) >= reason_capacity))
        return AIM_ERR_RANGE;
    if (code_out) memcpy(code_out, code, strlen(code) + 1u);
    if (reason_out) memcpy(reason_out, reason, strlen(reason) + 1u);
    if (n_degenerate_out) *n_degenerate_out = n_deg;
    return AIM_OK;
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

/* 1 when every centre is a nucleus with a maximum of the density within the capture radius. The field energy density is
 * singular (r^-2) at a nucleus: the lines of the flow start at the maximum and resolve that singularity there only, and a
 * nucleus held by the basin of another maximum would be refined without end. */
static int aim_h5_field_flow_supported(
    const aim_wfn *wfn, const aim_cp_search_report *cp_rep, const aim_cp *cps, const aim_ctx *ctx)
{
    const double capture = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", 0.30);
    /* The list of maxima must be complete: a remote one without electrons may own half a hartree of field energy, and no
     * sum over the populations shows that it is missing. Rings of degenerate points, and regions that no bond point
     * joins, say nothing against the maxima; every other flag of the search does. */
    if (cp_rep->euler != 1 || cp_rep->n_written != cp_rep->n_found ||
        (cp_rep->status_flags & (AIM_CPS_PH_MISMATCH | AIM_CPS_TRUNCATED | AIM_CPS_LOCAL_TEST_FAILED | AIM_CPS_STILL_FINDING |
                                 AIM_CPS_DENSITY_AT_BOX | AIM_CPS_SOURCE_FAILED)) != 0) return 0;
    for (int32_t j = 0; j < cp_rep->n_written; ++j)
        if (cps[j].type == AIM_CP_ATTRACTOR && (!cps[j].local_test_passed || cps[j].rank != 3)) return 0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        if (!(wfn->atomic_Z[a] > 0.0) || aim_wfn_center_role(wfn, a) != AIM_CENTER_NUCLEUS) return 0;
        int owned = 0;
        for (int32_t j = 0; j < cp_rep->n_written && !owned; ++j) {
            if (cps[j].type != AIM_CP_ATTRACTOR) continue;
            const double *x = cps[j].xyz, *r = &wfn->atom_xyz[3u * (size_t)a];
            owned = hypot(hypot(x[0] - r[0], x[1] - r[1]), x[2] - r[2]) < capture;
        }
        if (!owned) return 0;
    }
    return 1;
}

static int32_t aim_h5_p2_legacy_map_is_one_to_one(
    const aim_wfn *wfn, const aim_cp_search_report *cp_rep, const aim_cp *cps,
    const aim_ctx *ctx, int32_t *one_to_one_out)
{
    if (!wfn || !cp_rep || !cps || !one_to_one_out) return AIM_ERR_ARG;
    *one_to_one_out = 0;
    int32_t n_real = 0;
    for (int32_t a = 0; a < wfn->n_atoms; ++a) if (wfn->atomic_Z[a] > 0.0) ++n_real;
    if (cp_rep->counts_nbrc[0] != n_real || n_real <= 0) return AIM_OK;
    double capture = aim_ctx_param_f64_or(ctx, "cp.atom_capture_bohr", 0.30);
    if (!(capture > 0.0) || !isfinite(capture)) return AIM_ERR_ARG;
    const double capture2 = capture * capture;
    if (!isfinite(capture2)) return AIM_ERR_ARG;
    uint8_t *seen = (uint8_t *)calloc((size_t)n_real, sizeof(*seen));
    if (!seen) return AIM_ERR_NOMEM;
    int one_to_one = 1;
    int32_t n_attr = 0;
    for (int32_t j = 0; j < cp_rep->n_written && one_to_one; ++j) {
        if (cps[j].type != AIM_CP_ATTRACTOR) continue;
        ++n_attr;
        if (!cps[j].local_test_passed || cps[j].rank != 3 || cps[j].signature != -3 ||
            !aim_coords_ok(cps[j].xyz, 3)) { one_to_one = 0; break; }
        int32_t match = -1, n_match = 0;
        for (int32_t a = 0; a < n_real; ++a) {
            const double dx = cps[j].xyz[0] - wfn->atom_xyz[3u * (size_t)a];
            const double dy = cps[j].xyz[1] - wfn->atom_xyz[3u * (size_t)a + 1u];
            const double dz = cps[j].xyz[2] - wfn->atom_xyz[3u * (size_t)a + 2u];
            if (dx * dx + dy * dy + dz * dz < capture2) { match = a; ++n_match; }
        }
        if (n_match != 1 || match < 0 || seen[match]) one_to_one = 0;
        else seen[match] = 1;
    }
    if (n_attr != cp_rep->counts_nbrc[0]) one_to_one = 0;
    if (one_to_one) *one_to_one_out = 1;
    free(seen);
    return AIM_OK;
}

/* The general regional ray route accepts any complete list of tested rank-3 attractors. Exact nuclear ownership and held
 * centre neighbourhoods are verified again by the regional integrator. This sampled CP check is not a completeness proof;
 * reuse the completed project search so the route decision does not start a second CP search. */
static int32_t aim_h5_p2_ray_attractor_map(
    const aim_wfn *wfn,
    const aim_cp_search_report *cp_rep,
    const aim_cp *cps,
    int32_t cp_status,
    int32_t expected_euler,
    const aim_ctx *ctx,
    int32_t *eligible_out,
    int32_t *legacy_one_to_one_out)
{
    if (!wfn || !cp_rep || !cps || !eligible_out || !legacy_one_to_one_out) return AIM_ERR_ARG;
    *eligible_out = 0;
    *legacy_one_to_one_out = 0;
    if (cp_status != AIM_OK) return AIM_ERR_CONVERGE;
    const int32_t incomplete_flags = AIM_CPS_PH_MISMATCH | AIM_CPS_TRUNCATED | AIM_CPS_DEGENERATE_POINTS |
                                     AIM_CPS_LOCAL_TEST_FAILED | AIM_CPS_STILL_FINDING | AIM_CPS_DENSITY_AT_BOX |
                                     AIM_CPS_SOURCE_FAILED | AIM_CPS_SEPARATE_REGIONS;
    if (cp_rep->euler != 1 || expected_euler >= 2 || cp_rep->n_degenerate != 0 ||
        (cp_rep->status_flags & incomplete_flags) != 0 || cp_rep->n_written != cp_rep->n_found) {
        return AIM_ERR_CONVERGE;
    }
    if (wfn->n_atoms < 1 || !wfn->atomic_Z || !wfn->atom_xyz || wfn->nelec <= 1e-14 || wfn->pair_unavailable ||
        wfn->wfx_is_spinor || wfn->n_edf != 0 || wfn->xc_trunc_residual != 0.0) {
        return AIM_ERR_UNSUPPORTED;
    }
    for (int32_t a = 0; a < wfn->n_atoms; ++a) {
        if (!(wfn->atomic_Z[a] > 0.0) ||
            (wfn->center_role && wfn->center_role[a] != AIM_CENTER_NUCLEUS)) {
            return AIM_ERR_UNSUPPORTED; /* ghosts and external point charges are not nuclear basin targets */
        }
    }
    if (cp_rep->counts_nbrc[0] <= 0 || cp_rep->counts_nbrc[0] > cp_rep->n_written) return AIM_ERR_CONVERGE;

    int32_t n_attractors = 0;
    int32_t status = AIM_OK;
    for (int32_t j = 0; j < cp_rep->n_written; ++j) {
        if (cps[j].type != AIM_CP_ATTRACTOR) continue;
        ++n_attractors;
        if (!cps[j].local_test_passed || cps[j].rank != 3 || !isfinite(cps[j].xyz[0]) ||
            !isfinite(cps[j].xyz[1]) || !isfinite(cps[j].xyz[2])) {
            status = AIM_ERR_CONVERGE;
            break;
        }
    }
    if (status == AIM_OK && n_attractors != cp_rep->counts_nbrc[0]) status = AIM_ERR_CONVERGE;
    if (status == AIM_OK) {
        *eligible_out = 1;
        const int32_t map_status = aim_h5_p2_legacy_map_is_one_to_one(wfn, cp_rep, cps, ctx,
                                                                      legacy_one_to_one_out);
        if (map_status != AIM_OK) return map_status;
    }
    return status;
}

static void aim_h5_p2_ray_gate_reason(
    const aim_wfn *wfn, const char *h5_path, int gdf_only, double density_cutoff,
    int32_t gate_status, char *reason, size_t reason_capacity)
{
    char pair_reason[64] = {0};
    const char *value = gate_status == AIM_ERR_UNSUPPORTED
        ? "regional_field_state_unsupported" : "canonical_topology_unverified";
    if (gate_status == AIM_ERR_CONVERGE) {
        value = "canonical_topology_unverified";
    } else if (!wfn) {
        value = "wavefunction_unavailable";
    } else if (wfn->nelec <= 1e-14) {
        value = "zero_electron_state";
    } else if (gdf_only) {
        value = "density_fit_only";
    } else if (density_cutoff > 0.0) {
        value = "density_cutoff";
    } else if (wfn->pair_unavailable) {
        if (aim_wfn_pair_density_unavailable(wfn, pair_reason, sizeof(pair_reason)) == 1 && pair_reason[0])
            value = pair_reason;
        else
            value = "pair_density_unavailable";
    } else if (wfn->n_edf != 0) {
        value = "edf_density";
    } else if (wfn->wfx_is_spinor) {
        value = "spinor_density";
    } else if (wfn->xc_trunc_residual != 0.0) {
        value = "xc_truncation_residual";
    } else if (aim_h5_h5_has_ecp_pseudopotential(h5_path)) {
        value = "ecp_or_pseudopotential";
    } else {
        for (int32_t a = 0; a < wfn->n_atoms; ++a) {
            if (!(wfn->atomic_Z[a] > 0.0) || aim_wfn_center_role(wfn, a) != AIM_CENTER_NUCLEUS) {
                value = "non_nuclear_center";
                break;
            }
        }
    }
    if (reason && reason_capacity > 0) {
        (void)snprintf(reason, reason_capacity, "%s", value);
    }
}

/* Half of the repulsion of centre a with every other charged centre, without the repulsion between two external point
 * charges (CONVENTIONS.md 4.2): the sum over centres is the nuclear repulsion of the host's energy. */
static double aim_h5_vnn_half_wfn(const aim_wfn *wfn, int32_t a)
{
    if (!wfn || a < 0 || a >= wfn->n_atoms || wfn->atomic_Z[a] == 0.0) return 0.0;
    double za = wfn->atomic_Z[a], vnn = 0.0;
    const int a_external = aim_wfn_is_external_charge(wfn, a);
    for (int32_t b = 0; b < wfn->n_atoms; ++b) {
        if (b == a || wfn->atomic_Z[b] == 0.0) continue;
        if (a_external && aim_wfn_is_external_charge(wfn, b)) continue;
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
        if (!aim_ctx_param_is_set_key(ctx, "cp.box_margin")) {
            retry_opt.box_margin = fmax(cp_opt_io->box_margin, 28.0);
        }
        if (!aim_ctx_param_is_set_key(ctx, "cp.rho_floor")) {
            double adapt_floor = fmin(1e-5, fmax(1e-7, 10.0 * cp_rep_io->box_face_rho_max));
            retry_opt.rho_floor = fmax(cp_opt_io->rho_floor, adapt_floor);
        }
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
    if (*rc_cp_io == AIM_ERR_CONVERGE && (cp_rep_io->status_flags & AIM_CPS_PH_MISMATCH) &&
        n_elec > 1e-14 && !aim_ctx_param_is_set_key(ctx, "cp.rho_floor")) {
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

        double r_grid[240];
        double rho_grid[240];
        int ok_scan = 1;
        double r_val = 2e-4;
        for (int m = 0; m < 240; ++m) {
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
        double best_rho = fmax(1.0002 * rho_c, 10.0 * cp_rep_io->rho_floor);
        for (int m = 1; m < 239; ++m) {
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
        if (!(rho_star > 1.0002 * rho_c) ||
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

        const double g_tol = 5e-3 * (rho_star / fmax(r_star, 2e-4));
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
    if (!col || tid < 0 || tid >= col->n_threads) return AIM_ERR_ARG;
    aim_h5_1c_bucket *b = &col->buckets[tid];
    const size_t max_points = SIZE_MAX / (3u * sizeof(double));
    if ((uint64_t)n_pts > max_points - b->len) return AIM_ERR_RANGE;
    size_t add = (size_t)n_pts;
    if (b->len + add > b->cap) {
        size_t ncap = b->cap ? b->cap : 4096u;
        while (ncap < b->len + add) ncap = ncap <= max_points / 2u ? 2u * ncap : max_points;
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

/* The sums over a basin's samples are formed over fixed blocks of consecutive samples, whatever the number of threads: block k
 * holds the sums of the samples [k b, (k + 1) b) in sample order and the blocks are added in block order, so that a term of the
 * BIE is the same, bit for bit, for every number of threads and every schedule (a sum per thread adds the samples in the order
 * that the schedule gave each thread). b is a function of the number of samples alone. */
enum { AIM_H5_1C_MAX_BLOCKS = 4096 };

static size_t aim_h5_1c_block_size(size_t n)
{
    return n < (size_t)AIM_H5_1C_MAX_BLOCKS ? 1u : (n + (size_t)AIM_H5_1C_MAX_BLOCKS - 1u) / (size_t)AIM_H5_1C_MAX_BLOCKS;
}

typedef struct aim_h5_1c_bie_worker_ctx {
    const aim_wfn *wfn;
    const aim_gaussian_df *gdf_only;
    const double *xyz;
    const double *wts;
    int32_t n_threads;
    int32_t *status;
    size_t n_pts;
    size_t block_size;
    double *blk_vne;
    double *blk_vh;
    double *blk_vxc;
    double *blk_n;      /* the sum of w rho, which is the basin's population when the weights are right; may be NULL */
} aim_h5_1c_bie_worker_ctx;

static void aim_h5_1c_bie_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_h5_1c_bie_worker_ctx *wc = (aim_h5_1c_bie_worker_ctx *)arg;
    const aim_wfn *wfn = wc->wfn;
    int32_t use_tid = (tid >= 0 && tid < wc->n_threads) ? tid : 0;
    double *scr = NULL;
    if (!wc->gdf_only) {
        size_t scr_len = (size_t)wfn->nao + (1u + (size_t)wfn->n_xc_modes);
        scr = (double *)calloc(scr_len, sizeof(double));
        if (!scr) { wc->status[use_tid] = AIM_ERR_NOMEM; return; }
    }
    for (aim_int blk = begin; blk < end; ++blk) {
        double acc_vne = 0.0, acc_vh = 0.0, acc_vxc = 0.0, acc_n = 0.0;
        const size_t lo = (size_t)blk * wc->block_size;
        const size_t hi = (lo + wc->block_size < wc->n_pts) ? lo + wc->block_size : wc->n_pts;
        for (size_t i = lo; i < hi; ++i) {
            double rho = 0.0, vne = 0.0, vh = 0.0, vxc = 0.0;
            if (wc->gdf_only) {
                int32_t rcp = aim_gaussian_df_eval_bie_point(
                    wc->gdf_only, wc->xyz + 3u * i, &rho, &vne, &vh, &vxc);
                if (rcp != AIM_OK) { wc->status[use_tid] = rcp; break; }
            } else {
                aim_eval_wfn_bie_potentials_point(
                    wfn, wc->xyz + 3u * i, scr, &rho, &vne, &vh, &vxc);
            }
            double w = wc->wts[i];
            acc_vne += w * vne;
            acc_vh  += w * vh;
            acc_vxc += w * vxc;
            acc_n   += w * rho;
        }
        wc->blk_vne[blk] = acc_vne;
        wc->blk_vh[blk] = acc_vh;
        wc->blk_vxc[blk] = acc_vxc;
        if (wc->blk_n) wc->blk_n[blk] = acc_n;
        if (wc->status[use_tid] != AIM_OK) break;
    }
    free(scr);
}

/* The sums of w vne, w vh, w vxc and w rho over n samples, added in block order into t_*[0] (the other entries are cleared:
 * the callers add the entries of the per-thread arrays, as they did before the sums were formed by block). */
static int32_t aim_h5_1c_bie_sums(
    aim_ctx *ctx, const aim_wfn *wfn, const aim_gaussian_df *gdf_only, const double *xyz, const double *wts, size_t n,
    int32_t nth, int32_t *status, double *t_vne, double *t_vh, double *t_vxc, double *t_n)
{
    const size_t bs = aim_h5_1c_block_size(n);
    const size_t nblk = n > 0u ? (n + bs - 1u) / bs : 0u;
    double *blk = (double *)calloc(4u * (nblk > 0u ? nblk : 1u), sizeof(double));
    if (!blk) return AIM_ERR_NOMEM;
    aim_h5_1c_bie_worker_ctx wc = {wfn, gdf_only, xyz, wts, nth, status, n, bs, blk, blk + nblk, blk + 2u * nblk,
                                   t_n ? blk + 3u * nblk : NULL};
    if (nblk > 0u) aim_parallel_for(ctx, (aim_int)nblk, aim_h5_1c_bie_worker, &wc);
    double sv = 0.0, sh = 0.0, sx = 0.0, sn = 0.0;
    for (size_t k = 0; k < nblk; ++k) {
        sv += blk[k];
        sh += blk[nblk + k];
        sx += blk[2u * nblk + k];
        if (t_n) sn += blk[3u * nblk + k];
    }
    for (int32_t t = 0; t < nth; ++t) {
        t_vne[t] = 0.0; t_vh[t] = 0.0; t_vxc[t] = 0.0;
        if (t_n) t_n[t] = 0.0;
    }
    t_vne[0] = sv; t_vh[0] = sh; t_vxc[0] = sx;
    if (t_n) t_n[0] = sn;
    free(blk);
    return AIM_OK;
}

typedef struct aim_h5_1c_kd_cell {
    size_t beg;
    size_t end;
    size_t parent;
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
    out->parent = SIZE_MAX;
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

static int32_t aim_h5_1c_kd_split_cell(
    const double *xyz, const double *bw, const double *pt_rho, const double *pt_mc2,
    size_t *perm, const aim_h5_1c_kd_cell *src,
    aim_h5_1c_kd_cell children[2], size_t *n_children_out)
{
    if (!xyz || !bw || !pt_rho || !pt_mc2 || !perm || !src || !children || !n_children_out ||
        src->end < src->beg) return AIM_ERR_ARG;
    const size_t n = src->end - src->beg;
    if (n < 2u) {
        children[0] = *src;
        *n_children_out = 1u;
        return AIM_OK;
    }
    size_t lo = src->beg, hi = src->end;
    while (lo < hi) {
        size_t pi = perm[lo];
        if (xyz[3u * pi + (size_t)src->ax] <= src->cut) {
            ++lo;
        } else {
            --hi;
            perm[lo] = perm[hi];
            perm[hi] = pi;
        }
    }
    if (lo == src->beg || lo == src->end) lo = src->beg + n / 2u;
    aim_h5_1c_kd_eval_cell(xyz, bw, pt_rho, pt_mc2, perm, src->beg, lo, &children[0]);
    aim_h5_1c_kd_eval_cell(xyz, bw, pt_rho, pt_mc2, perm, lo, src->end, &children[1]);
    *n_children_out = 2u;
    return AIM_OK;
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
    int32_t *status;
    size_t n_pts;
    size_t block_size;
    double *blk_vne;
} aim_h5_1c_pass1_ctx;

static void aim_h5_1c_pass1_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_h5_1c_pass1_ctx *p1 = (aim_h5_1c_pass1_ctx *)arg;
    const aim_wfn *wfn = p1->wfn;
    int32_t use_tid = (tid >= 0 && tid < p1->n_threads) ? tid : 0;
    double *scr = (double *)calloc((size_t)(wfn->nao > 0 ? wfn->nao : 1), sizeof(double));
    if (!scr) { p1->status[use_tid] = AIM_ERR_NOMEM; return; }
    for (aim_int blk = begin; blk < end; ++blk) {
        double acc_vne = 0.0;
        const size_t lo = (size_t)blk * p1->block_size;
        const size_t hi = (lo + p1->block_size < p1->n_pts) ? lo + p1->block_size : p1->n_pts;
        for (size_t i = lo; i < hi; ++i) {
            double rho = 0.0, vne = 0.0, mc2 = 0.0;
            aim_eval_wfn_bie_rho_vne_point(wfn, p1->xyz + 3u * i, scr, &rho, &vne, &mc2);
            p1->pt_rho[i] = rho;
            p1->pt_mchi2[i] = mc2;
            acc_vne += p1->bw[i] * vne;
        }
        p1->blk_vne[blk] = acc_vne;
    }
    free(scr);
}

/* the point densities and the sum of w vne over n samples, added in block order into t_vne[0] */
static int32_t aim_h5_1c_pass1_sums(
    aim_ctx *ctx, const aim_wfn *wfn, const double *xyz, const double *bw, double *pt_rho, double *pt_mchi2, size_t n,
    int32_t nth, int32_t *status, double *t_vne)
{
    const size_t bs = aim_h5_1c_block_size(n);
    const size_t nblk = n > 0u ? (n + bs - 1u) / bs : 0u;
    double *blk = (double *)calloc(nblk > 0u ? nblk : 1u, sizeof(double));
    if (!blk) return AIM_ERR_NOMEM;
    aim_h5_1c_pass1_ctx p1 = {wfn, xyz, bw, pt_rho, pt_mchi2, nth, status, n, bs, blk};
    if (nblk > 0u) aim_parallel_for(ctx, (aim_int)nblk, aim_h5_1c_pass1_worker, &p1);
    double sv = 0.0;
    for (size_t k = 0; k < nblk; ++k) sv += blk[k];
    for (int32_t t = 0; t < nth; ++t) t_vne[t] = 0.0;
    t_vne[0] = sv;
    free(blk);
    return AIM_OK;
}

typedef struct aim_h5_1c_pass2_ctx {
    const aim_wfn *wfn;
    const double *xyz;
    const double *bw;
    const double *pt_rho;
    const size_t *perm;
    const aim_h5_1c_kd_cell *coarse_cells;
    const aim_h5_1c_kd_cell *fine_cells;
    const size_t *coarse_fine_off;
    double *fine_vh;
    double *fine_vxc;
    double *fine_delta_vh;
    double *fine_delta_vxc;
    size_t n_coarse_cells;
    size_t n_fine_cells;
    int32_t n_threads;
    int32_t *status;
} aim_h5_1c_pass2_ctx;

static void aim_h5_1c_pass2_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_h5_1c_pass2_ctx *p2 = (aim_h5_1c_pass2_ctx *)arg;
    const aim_wfn *wfn = p2->wfn;
    int32_t use_tid = (tid >= 0 && tid < p2->n_threads) ? tid : 0;
    if (wfn->n_xc_modes < 0 || wfn->n_no < 0 || wfn->nao <= 0 ||
        (size_t)wfn->n_xc_modes >= SIZE_MAX / (10u * sizeof(double))) {
        p2->status[use_tid] = AIM_ERR_RANGE;
        return;
    }
    size_t jet_len = 10u * (1u + (size_t)wfn->n_xc_modes);
    size_t n_orb = (size_t)wfn->n_no;
    size_t n_modes = (size_t)wfn->n_xc_modes;
    size_t n_ao = (size_t)wfn->nao;
    if (n_orb > SIZE_MAX / 2u || n_ao > SIZE_MAX - n_modes ||
        n_ao + n_modes > SIZE_MAX - 2u * n_orb) {
        p2->status[use_tid] = AIM_ERR_RANGE;
        return;
    }
    size_t scratch_len = n_ao + n_modes + 2u * n_orb;
    if (jet_len > SIZE_MAX / (2u * sizeof(double)) || scratch_len > SIZE_MAX / sizeof(double) ||
        n_ao > SIZE_MAX / sizeof(int32_t)) {
        p2->status[use_tid] = AIM_ERR_RANGE;
        return;
    }
    double *jets = (double *)calloc(2u * jet_len, sizeof(double));
    double *scr = (double *)calloc(scratch_len > 0u ? scratch_len : 1u, sizeof(double));
    int32_t *ao_indices = (int32_t *)malloc(n_ao * sizeof(int32_t));
    if (!jets || !scr || !ao_indices) {
        free(jets); free(scr); free(ao_indices);
        p2->status[use_tid] = AIM_ERR_NOMEM;
        return;
    }
    double *parent_jet = jets;
    double *fine_jet = jets + jet_len;
    for (aim_int c = begin; c < end; ++c) {
        const size_t parent_idx = (size_t)c;
        if (parent_idx >= p2->n_coarse_cells) {
            p2->status[use_tid] = AIM_ERR_RANGE;
            break;
        }
        const size_t f_beg = p2->coarse_fine_off[parent_idx];
        const size_t f_end = p2->coarse_fine_off[parent_idx + 1u];
        if (f_beg >= f_end) continue;
        if (f_end > p2->n_fine_cells) {
            p2->status[use_tid] = AIM_ERR_RANGE;
            break;
        }
        const aim_h5_1c_kd_cell *parent = &p2->coarse_cells[parent_idx];
        int32_t rc = aim_eval_wfn_hermite_potentials_jet2(wfn, parent->xyz, parent_jet);
        if (rc != AIM_OK) {
            p2->status[use_tid] = rc;
            break;
        }
        for (size_t ci = f_beg; ci < f_end; ++ci) {
            const aim_h5_1c_kd_cell *cell = &p2->fine_cells[ci];
            rc = aim_eval_wfn_hermite_potentials_jet2(wfn, cell->xyz, fine_jet);
            if (rc != AIM_OK) {
                p2->status[use_tid] = rc;
                break;
            }
            double acc_vh = 0.0, acc_vxc = 0.0, acc_coarse_vh = 0.0, acc_coarse_vxc = 0.0;
            for (size_t k = cell->beg; k < cell->end; ++k) {
                size_t idx = p2->perm[k];
                double vh_parent = 0.0, vxc_parent = 0.0, vh_fine = 0.0, vxc_fine = 0.0;
                rc = aim_eval_wfn_bie_vee_from_jet2_pair_point(
                    wfn, p2->xyz + 3u * idx, parent->xyz, parent_jet, cell->xyz, fine_jet,
                    p2->pt_rho[idx], scr, ao_indices, &vh_parent, &vxc_parent, &vh_fine, &vxc_fine);
                if (rc != AIM_OK) {
                    p2->status[use_tid] = rc;
                    break;
                }
                double w = p2->bw[idx];
                acc_vh += w * vh_fine;
                acc_vxc += w * vxc_fine;
                acc_coarse_vh += w * vh_parent;
                acc_coarse_vxc += w * vxc_parent;
            }
            if (p2->status[use_tid] != AIM_OK) break;
            p2->fine_vh[ci] = acc_vh;
            p2->fine_vxc[ci] = acc_vxc;
            p2->fine_delta_vh[ci] = acc_vh - acc_coarse_vh;
            p2->fine_delta_vxc[ci] = acc_vxc - acc_coarse_vxc;
        }
        if (p2->status[use_tid] != AIM_OK) break;
    }
    free(jets);
    free(scr);
    free(ao_indices);
}

/* The map by which the scalar BIE stage gives a basin that is the image of another that basin's values, and the guard
 * that nothing else is ever zero. rep_out[b] is the basin whose values basin b takes: the flow's own map when it covers
 * the nb basins (a basin that the flow integrated on its own takes its own), and b itself when the flow wrote none. A
 * basin that takes its own values and has a population (more than 1e-3 electrons) must have samples: if it has none, and
 * no basin stands for it, the flow did not deliver its points, and writing the zero potentials of "no electrons here" as
 * its energy would be silent. bad_out[b] marks such a basin; the return is AIM_ERR_CONVERGE when there is one. */
AIM_INTERNAL int32_t aim_h5_1c_bie_resolve_map(
    const aim_flow_sink_contract *contract, int32_t nb, const double *pop, const size_t *n_pts,
    int32_t *rep_out, uint8_t *bad_out, int32_t *n_bad_out)
{
    if (nb < 0 || (nb > 0 && (!pop || !n_pts || !rep_out))) return AIM_ERR_ARG;
    const int map_ok = contract && contract->map_valid && contract->n_basins == nb && contract->representative;
    int32_t n_bad = 0;
    for (int32_t b = 0; b < nb; ++b) {
        int32_t rep = map_ok ? contract->representative[b] : b;
        if (rep < 0 || rep > b) rep = b; /* the flow maps an image to its lowest-numbered representative */
        if (rep != b && contract->representative[rep] != rep) rep = b; /* a representative is a basin of its own */
        rep_out[b] = rep;
        const int bad = (rep == b && n_pts[b] == 0u && fabs(pop[b]) > 1e-3) ? 1 : 0;
        if (bad_out) bad_out[b] = (uint8_t)bad;
        n_bad += bad;
    }
    if (n_bad_out) *n_bad_out = n_bad;
    return n_bad > 0 ? AIM_ERR_CONVERGE : AIM_OK;
}

static int32_t aim_h5_scaled_count(int32_t base, double scale, int32_t minimum, int32_t maximum)
{
    return (int32_t)llround(fmin((double)maximum, fmax((double)minimum, (double)base * scale)));
}

static int32_t aim_h5_project_wfn_source_eval(
    void *user, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho, double grad[3], double hess[9]);

/* The partition that the field energy integrated on the natural flow is recorded as: the basins and the energy of a
 * basin are those of the ray route, the cubature is not. */
#define AIM_H5_FIELD_FLOW_PARTITION AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY
#define AIM_H5_FIELD_FLOW_TOL_E 1e-3 /* hartree for each basin, basin.energy_tol overrides it */

static int32_t aim_h5_run_1c_topological_bk(
    aim_ctx *use_ctx, const aim_wfn *wfn, const aim_cp_search_options *cp_opt,
    int has_nna, double scale, double eff_density_cutoff, double eff_population_tolerance,
    int32_t try_bie, int32_t *got_bie_io,
    int32_t max_basins, aim_atom_result *atoms_out, aim_basin_error *errs_out,
    aim_h5_1c_bie_components *components_out, int32_t *n_out_basins,
    int32_t force_c1_symmetry, const aim_gaussian_df *gdf_only_opt,
    double *field_radial_E_opt, double *field_angular_E_opt)
{
    /* With the two error arrays the energy is that of the field in the basin (its exterior included), an integral of the
     * flow itself; try_bie is then 0, since the component sum on the samples of the flow is another partition. */
    const int field_flow = field_radial_E_opt != NULL && field_angular_E_opt != NULL;
    if (field_flow && (try_bie || gdf_only_opt)) return AIM_ERR_ARG;
    (void)force_c1_symmetry; /* the run's symmetry mode reaches the flow, whose map this stage uses */
    if (components_out) memset(components_out, 0, sizeof(*components_out));
    const int32_t nat = aim_wfn_natoms(wfn);
    *n_out_basins = nat;
    aim_int df_kscr = 0;
    const int has_df_kin = (!gdf_only_opt) ||
        (aim_gaussian_df_kinetic_n_scratch(gdf_only_opt, &df_kscr) == AIM_OK);
    int32_t do_bie = try_bie;
    if (do_bie && (wfn->pair_unavailable || !has_df_kin)) {
        if (*got_bie_io == -1) return AIM_ERR_UNSUPPORTED; /* strict ON caller indicated via *got_bie_io == -1 */
        do_bie = 0;
    }
    *got_bie_io = do_bie;

    aim_basin_flow_result *fb = (aim_basin_flow_result *)calloc((size_t)max_basins, sizeof(*fb));
    if (!fb) return AIM_ERR_NOMEM;
    aim_basin_flow_options fo1;
    memset(&fo1, 0, sizeof(fo1));
    fo1.density_cutoff = eff_density_cutoff;
    fo1.population_tolerance = eff_population_tolerance;
    fo1.max_angular_patches = aim_h5_scaled_count(
        gdf_only_opt ? 128 : ((do_bie && !has_nna) ? 512 : 1024), scale, 32, 4096);
    aim_density_basins_report frep;
    memset(&frep, 0, sizeof(frep));

    int32_t nth = aim_ctx_num_threads(use_ctx);
    if (nth < 1) nth = 1;
    aim_h5_1c_collector col;
    memset(&col, 0, sizeof(col));
    col.n_threads = nth;
    if (do_bie) {
        col.buckets = (aim_h5_1c_bucket *)calloc((size_t)nth, sizeof(aim_h5_1c_bucket));
        if (!col.buckets) { free(fb); return AIM_ERR_NOMEM; }
    }

    aim_kinetic_eval_fn saved_kin = use_ctx->kinetic_eval;
    void *saved_kin_user = use_ctx->kinetic_user;
    aim_int saved_kin_n = use_ctx->kinetic_n_scratch;
    if (gdf_only_opt && has_df_kin) {
        use_ctx->kinetic_eval = aim_gaussian_df_kinetic_eval;
        use_ctx->kinetic_user = (void *)gdf_only_opt;
        use_ctx->kinetic_n_scratch = df_kscr;
    }
    const double flow_scale = gdf_only_opt ? fmax(0.1, 0.5 * scale) : scale;
    /* The scalar BIE takes each basin's sector samples once, with the weight of their images (V_ne, V_H and V_xc of a
     * basin are scalar invariants of its stabilizer and the points are targets only), and copies the values of a basin
     * that is the image of another from the flow's own map. basin.bie_sector_fold off asks for the full image set of
     * every basin instead, which is the reference that the folded set is tested against. */
    aim_flow_sink_contract contract;
    memset(&contract, 0, sizeof(contract));
    int32_t *map_rep = NULL, *map_op = NULL, *map_fold = NULL;
    if (do_bie) {
        map_rep = (int32_t *)calloc((size_t)max_basins, sizeof(*map_rep));
        map_op = (int32_t *)calloc((size_t)max_basins, sizeof(*map_op));
        map_fold = (int32_t *)calloc((size_t)max_basins, sizeof(*map_fold));
        if (!map_rep || !map_op || !map_fold) {
            free(map_rep); free(map_op); free(map_fold);
            if (col.buckets) free(col.buckets);
            free(fb);
            return AIM_ERR_NOMEM;
        }
        contract.sector_folded = (aim_ctx_param_i64_or(use_ctx, "basin.bie_sector_fold", 1) != 0) ? 1 : 0;
        contract.capacity = max_basins;
        contract.representative = map_rep;
        contract.operation_index = map_op;
        contract.fold = map_fold;
    }
    aim_flow_scalar_bie_result *field = NULL;
    aim_flow_scalar_bie_control field_control;
    memset(&field_control, 0, sizeof(field_control));
    if (field_flow) {
        field = (aim_flow_scalar_bie_result *)calloc((size_t)max_basins, sizeof(*field));
        if (!field) { free(fb); return AIM_ERR_NOMEM; }
        field_control.enabled = 1;
        field_control.close_exterior = 1;
        field_control.absolute_tolerance = aim_ctx_param_f64_or(use_ctx, "basin.energy_tol", AIM_H5_FIELD_FLOW_TOL_E);
        field_control.tail_radius = 1.0; /* no common sphere: the exterior is integrated */
        field_control.outer_field_abs_bound = NAN;
        field_control.capacity = max_basins;
        field_control.basins = field;
    }
    int32_t rc_bas = field_flow
        ? aim_integrate_wfn_basins_flow_scalar_bie(
              use_ctx, wfn, cp_opt, &fo1, max_basins, fb, &frep, &field_control)
        : do_bie
        ? aim_integrate_wfn_basins_flow_sampled_contract(
              use_ctx, wfn, cp_opt, &fo1, max_basins, fb, &frep,
              aim_h5_1c_sample_sink, &col, flow_scale, &contract)
        : aim_integrate_density_basins_flow_scaled(
              use_ctx, wfn, cp_opt, &fo1, max_basins, fb, &frep, flow_scale);
    use_ctx->kinetic_eval = saved_kin;
    use_ctx->kinetic_user = saved_kin_user;
    use_ctx->kinetic_n_scratch = saved_kin_n;
    int32_t flow_rc = rc_bas;
    if (rc_bas == AIM_ERR_CONVERGE) rc_bas = AIM_OK;

    int32_t nb = frep.n_basins;
    if (nb < 0 || nb > max_basins) rc_bas = AIM_ERR_RANGE;
    double *b_vne = NULL, *b_vh = NULL, *b_vxc = NULL;
    double *b_err_vh = NULL, *b_err_vxc = NULL;
    int32_t *b_err_available = NULL, *b_vee_converged = NULL, *b_method = NULL;
    size_t *b_pts = NULL;
    if (do_bie && nb > 0 && (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE)) {
        int32_t saved_pidx = use_ctx->progress_phase_idx;
        int32_t saved_pcnt = use_ctx->progress_phase_cnt;
        aim_ctx_set_progress_phase(use_ctx, saved_pidx + 1, saved_pcnt);
        aim_report_progress(use_ctx, "bie", 0.0, 0, nb, "starting 3D BIE quadrature");
        b_vne = (double *)calloc((size_t)nb, sizeof(double));
        b_vh  = (double *)calloc((size_t)nb, sizeof(double));
        b_vxc = (double *)calloc((size_t)nb, sizeof(double));
        b_err_vh = (double *)malloc((size_t)nb * sizeof(double));
        b_err_vxc = (double *)malloc((size_t)nb * sizeof(double));
        b_err_available = (int32_t *)calloc((size_t)nb, sizeof(int32_t));
        b_vee_converged = (int32_t *)calloc((size_t)nb, sizeof(int32_t));
        b_method = (int32_t *)calloc((size_t)nb, sizeof(int32_t));
        b_pts = (size_t *)calloc((size_t)nb, sizeof(size_t));
        double *t_vne = (double *)calloc((size_t)nth, sizeof(double));
        double *t_vh  = (double *)calloc((size_t)nth, sizeof(double));
        double *t_vxc = (double *)calloc((size_t)nth, sizeof(double));
        double *t_n = (double *)calloc((size_t)nth, sizeof(double));
        int32_t *status = calloc((size_t)nth, sizeof(*status));
        if (!b_vne || !b_vh || !b_vxc || !b_err_vh || !b_err_vxc || !b_err_available ||
            !b_vee_converged || !b_method || !b_pts || !t_vne || !t_vh || !t_vxc || !t_n || !status) rc_bas = AIM_ERR_NOMEM;
        else {
            for (int32_t b = 0; b < nb; ++b) b_err_vh[b] = b_err_vxc[b] = NAN;
            for (int32_t t = 0; t < nth; ++t) {
                for (size_t i = 0; i < col.buckets[t].len; ++i) {
                    int32_t bi = col.buckets[t].basin[i];
                    if (bi >= 0 && bi < nb) ++b_pts[bi];
                }
            }
            /* The flow's own map and nothing else: a basin that is the image of another takes that basin's values. The map
             * is the one the flow used to decide which basins to integrate, so there is no second derivation that can
             * disagree with it and leave an image without samples and without a source. */
            int32_t *rep_map = (int32_t *)malloc((size_t)nb * sizeof(int32_t));
            uint8_t *bad_map = (uint8_t *)calloc((size_t)nb, sizeof(uint8_t));
            double *pop_map = (double *)malloc((size_t)nb * sizeof(double));
            if (!rep_map || !bad_map || !pop_map) {
                free(rep_map); free(bad_map); free(pop_map);
                rep_map = NULL; bad_map = NULL;
                rc_bas = AIM_ERR_NOMEM;
            } else {
                for (int32_t b = 0; b < nb; ++b) pop_map[b] = fb[b].N;
                int32_t n_bad_map = 0;
                (void)aim_h5_1c_bie_resolve_map(&contract, nb, pop_map, b_pts, rep_map, bad_map, &n_bad_map);
                free(pop_map);
            }
            for (int32_t b = 0; rc_bas != AIM_ERR_NOMEM && b < nb; ++b) {
                const int32_t rep_b = rep_map[b];
                if (rep_b != b) {
                    b_pts[b] = b_pts[rep_b];
                    b_vne[b] = b_vne[rep_b];
                    b_vh[b] = b_vh[rep_b];
                    b_vxc[b] = b_vxc[rep_b];
                    b_err_vh[b] = b_err_vh[rep_b];
                    b_err_vxc[b] = b_err_vxc[rep_b];
                    b_err_available[b] = b_err_available[rep_b];
                    b_vee_converged[b] = b_vee_converged[rep_b];
                    b_method[b] = b_method[rep_b];
                    aim_report_progress(use_ctx, "bie", (double)(b + 1) / (double)nb, b + 1, nb, NULL);
                    continue;
                }
                if (b_pts[b] == 0u) {
                    if (bad_map[b]) {
                        /* A population without a single sample and without a representative: the flow did not
                         * deliver this basin's points. Zeros would be written as a converged energy; they are not. */
                        char mbuf[160];
                        (void)snprintf(mbuf, sizeof(mbuf),
                                       "ERROR: basin %d has N = %.6f and no samples and is the image of no basin: BIE not computed",
                                       (int)(b + 1), fb[b].N);
                        aim_report_progress(use_ctx, "bie", (double)b / (double)nb, b, nb, mbuf);
                        b_vne[b] = b_vh[b] = b_vxc[b] = NAN;
                        b_err_vh[b] = b_err_vxc[b] = NAN;
                        b_err_available[b] = 0;
                        b_vee_converged[b] = 0;
                        b_method[b] = 3;
                        rc_bas = AIM_ERR_CONVERGE;
                        continue;
                    }
                    b_vee_converged[b] = 1;
                    b_method[b] = 3;
                    aim_report_progress(use_ctx, "bie", (double)(b + 1) / (double)nb, b + 1, nb, NULL);
                    continue;
                }
                if (use_ctx && use_ctx->progress_fn) {
                    char ibuf[96];
                    (void)snprintf(ibuf, sizeof(ibuf), "basin %d/%d (%zu pts)",
                                   (int)(b + 1), (int)nb, b_pts[b]);
                    aim_report_progress(use_ctx, "bie", (double)b / (double)nb, b, nb, ibuf);
                }
                if (b_pts[b] > SIZE_MAX / (3u * sizeof(double))) { rc_bas = AIM_ERR_RANGE; break; }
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
                    memset(t_n, 0, (size_t)nth * sizeof(double));
                    double wsum_rho = NAN; /* the sum of w rho over this basin's samples: its population if the weights are right */
                    if (gdf_only_opt || pos <= 49152u) {
                        const int32_t srt = aim_h5_1c_bie_sums(use_ctx, wfn, gdf_only_opt, bx, bw, pos, nth, status, t_vne,
                                                               t_vh, t_vxc, t_n);
                        if (srt != AIM_OK) status[0] = srt;
                        wsum_rho = t_n[0];
                        b_method[b] = gdf_only_opt ? 2 : 0;
                        b_vee_converged[b] = 1;
                    } else {
                        double *pt_rho = (double *)calloc(pos, sizeof(double));
                        double *pt_mc2 = (double *)calloc(pos, sizeof(double));
                        size_t *perm = (size_t *)malloc(pos * sizeof(size_t));
                        size_t max_coarse_cells = 16384u;
                        if (max_coarse_cells > pos / 4u) max_coarse_cells = pos / 4u;
                        if (max_coarse_cells < 64u) max_coarse_cells = 64u;
                        size_t target_coarse_cells = max_coarse_cells;
                        if (eff_population_tolerance >= 1e-4) {
                            if (fb[b].nuclear_charge <= 0.0 && fabs(fb[b].N) < 1e-2) {
                                target_coarse_cells = 512u;
                            } else if (fb[b].nuclear_charge <= 2.0 && fabs(fb[b].N) <= 2.5) {
                                target_coarse_cells = 4096u;
                            } else if (fb[b].nuclear_charge <= 10.0 && fabs(fb[b].N) <= 12.0 && nb >= 4) {
                                target_coarse_cells = 8192u;
                            }
                        }
                        if (target_coarse_cells > max_coarse_cells) target_coarse_cells = max_coarse_cells;
                        if (target_coarse_cells < 64u) target_coarse_cells = 64u;
                        if (max_coarse_cells > (SIZE_MAX / sizeof(aim_h5_1c_kd_cell) - 64u)) {
                            rc_bas = AIM_ERR_RANGE;
                        }
                        aim_h5_1c_kd_cell *heap = (rc_bas == AIM_OK)
                            ? (aim_h5_1c_kd_cell *)malloc((max_coarse_cells + 64u) * sizeof(*heap)) : NULL;
                        aim_h5_1c_kd_cell *leaves = (rc_bas == AIM_OK)
                            ? (aim_h5_1c_kd_cell *)malloc((max_coarse_cells + 64u) * sizeof(*leaves)) : NULL;
                        if (pt_rho && pt_mc2 && perm && heap && leaves && rc_bas == AIM_OK) {
                            const int32_t p1rc = aim_h5_1c_pass1_sums(use_ctx, wfn, bx, bw, pt_rho, pt_mc2, pos, nth, status, t_vne);
                            if (p1rc != AIM_OK) status[0] = p1rc;
                            wsum_rho = 0.0;
                            for (size_t i = 0u; i < pos; ++i) wsum_rho += bw[i] * pt_rho[i];
                            aim_report_progress(use_ctx, "bie", ((double)b + 0.35) / (double)nb, b, nb, "building KD-tree");
                            size_t n_act = 0u;
                            for (size_t i = 0u; i < pos; ++i) {
                                if (fabs(bw[i]) * (pt_rho[i] + pt_mc2[i]) > 1e-18) perm[n_act++] = i;
                            }
                            if (n_act > 0u) {
                                const double tol_component = 3e-3 / (2.0 * (double)nb);
                                const double early_score_tol = 1e-4 * tol_component;
                                for (int attempt = 0; attempt < 2 && rc_bas == AIM_OK; ++attempt) {
                                    if (attempt > 0) {
                                        size_t n_act2 = 0u;
                                        for (size_t i = 0u; i < pos; ++i) {
                                            if (fabs(bw[i]) * (pt_rho[i] + pt_mc2[i]) > 1e-18) perm[n_act2++] = i;
                                        }
                                    }
                                    const size_t cap_cells = (attempt == 0) ? target_coarse_cells : max_coarse_cells;
                                    const int use_early_stop = (attempt == 0 && eff_population_tolerance >= 1e-4) ? 1 : 0;
                                    int stopped_early = 0;
                                    size_t heap_n = 0u, leaf_n = 0u;
                                    aim_h5_1c_kd_cell root;
                                    aim_h5_1c_kd_eval_cell(bx, bw, pt_rho, pt_mc2, perm, 0u, n_act, &root);
                                    double rem_score = 0.0;
                                    if (root.end - root.beg > 1u && root.score > 0.0) {
                                        aim_h5_1c_kd_heap_push(heap, &heap_n, &root);
                                        rem_score += root.score;
                                    } else {
                                        leaves[leaf_n++] = root;
                                    }
                                    while (heap_n > 0u && (heap_n + leaf_n) < cap_cells) {
                                        if (use_early_stop && (heap_n + leaf_n) >= 64u && rem_score <= early_score_tol) {
                                            stopped_early = 1;
                                            break;
                                        }
                                        aim_h5_1c_kd_cell c = aim_h5_1c_kd_heap_pop(heap, &heap_n);
                                        rem_score -= c.score;
                                        aim_h5_1c_kd_cell lc, rc_c;
                                        aim_h5_1c_kd_cell children[2];
                                        size_t n_children = 0u;
                                        if (aim_h5_1c_kd_split_cell(
                                                bx, bw, pt_rho, pt_mc2, perm, &c, children, &n_children) != AIM_OK ||
                                            n_children != 2u) {
                                            leaves[leaf_n++] = c;
                                            continue;
                                        }
                                        lc = children[0];
                                        rc_c = children[1];
                                        if (lc.end - lc.beg > 1u && lc.score > 0.0) {
                                            aim_h5_1c_kd_heap_push(heap, &heap_n, &lc);
                                            rem_score += lc.score;
                                        } else {
                                            leaves[leaf_n++] = lc;
                                        }
                                        if (rc_c.end - rc_c.beg > 1u && rc_c.score > 0.0) {
                                            aim_h5_1c_kd_heap_push(heap, &heap_n, &rc_c);
                                            rem_score += rc_c.score;
                                        } else {
                                            leaves[leaf_n++] = rc_c;
                                        }
                                    }
                                    for (size_t i = 0u; i < heap_n; ++i) leaves[leaf_n++] = heap[i];
                                    size_t fine_cap = 0u;
                                    if (leaf_n > SIZE_MAX / 4u || leaf_n * 4u > SIZE_MAX / sizeof(aim_h5_1c_kd_cell)) {
                                        rc_bas = AIM_ERR_RANGE;
                                    } else {
                                        fine_cap = leaf_n * 4u;
                                    }
                                    aim_h5_1c_kd_cell *fine = (fine_cap > 0u)
                                        ? (aim_h5_1c_kd_cell *)malloc(fine_cap * sizeof(*fine)) : NULL;
                                    size_t *coarse_fine_off = (leaf_n > 0u)
                                        ? (size_t *)malloc((leaf_n + 1u) * sizeof(size_t)) : NULL;
                                    size_t fine_n = 0u;
                                    if (fine && coarse_fine_off && rc_bas == AIM_OK) {
                                        for (size_t ci = 0u; ci < leaf_n && rc_bas == AIM_OK; ++ci) {
                                            coarse_fine_off[ci] = fine_n;
                                            aim_h5_1c_kd_cell mid[2];
                                            size_t n_mid = 0u;
                                            rc_bas = aim_h5_1c_kd_split_cell(
                                                bx, bw, pt_rho, pt_mc2, perm, &leaves[ci], mid, &n_mid);
                                            for (size_t mi = 0u; mi < n_mid && rc_bas == AIM_OK; ++mi) {
                                                aim_h5_1c_kd_cell child[2];
                                                size_t n_child = 0u;
                                                rc_bas = aim_h5_1c_kd_split_cell(
                                                    bx, bw, pt_rho, pt_mc2, perm, &mid[mi], child, &n_child);
                                                for (size_t ki = 0u; ki < n_child; ++ki) {
                                                    if (fine_n >= fine_cap) { rc_bas = AIM_ERR_RANGE; break; }
                                                    child[ki].parent = ci;
                                                    fine[fine_n++] = child[ki];
                                                }
                                            }
                                        }
                                        coarse_fine_off[leaf_n] = fine_n;
                                    } else if (rc_bas == AIM_OK) rc_bas = AIM_ERR_NOMEM;
                                    int need_retry_full = 0;
                                    if (rc_bas == AIM_OK && fine_n > 0u) {
                                        if (fine_n > SIZE_MAX / (4u * sizeof(double))) rc_bas = AIM_ERR_RANGE;
                                        double *fine_vals = (rc_bas == AIM_OK)
                                            ? (double *)calloc(4u * fine_n, sizeof(double)) : NULL;
                                        if (rc_bas == AIM_OK && !fine_vals) rc_bas = AIM_ERR_NOMEM;
                                        if (rc_bas == AIM_OK) {
                                            aim_report_progress(use_ctx, "bie", ((double)b + 0.55) / (double)nb,
                                                                b, nb, "quadratic Vee refinement");
                                            aim_h5_1c_pass2_ctx p2;
                                            memset(&p2, 0, sizeof(p2));
                                            p2.wfn = wfn;
                                            p2.xyz = bx;
                                            p2.bw = bw;
                                            p2.pt_rho = pt_rho;
                                            p2.perm = perm;
                                            p2.coarse_cells = leaves;
                                            p2.fine_cells = fine;
                                            p2.coarse_fine_off = coarse_fine_off;
                                            p2.fine_vh = fine_vals;
                                            p2.fine_vxc = fine_vals + fine_n;
                                            p2.fine_delta_vh = fine_vals + 2u * fine_n;
                                            p2.fine_delta_vxc = fine_vals + 3u * fine_n;
                                            p2.n_coarse_cells = leaf_n;
                                            p2.n_fine_cells = fine_n;
                                            p2.n_threads = nth;
                                            p2.status = status;
                                            aim_parallel_for(use_ctx, (aim_int)leaf_n, aim_h5_1c_pass2_worker, &p2);
                                            for (int32_t t = 0; t < nth; ++t) {
                                                if (status[t] != AIM_OK) { rc_bas = status[t]; break; }
                                            }
                                            if (rc_bas == AIM_OK) {
                                                double err_h = 0.0, err_xc = 0.0;
                                                double quad_vh = 0.0, quad_vxc = 0.0;
                                                for (size_t fi = 0u; fi < fine_n; ++fi) {
                                                    quad_vh += p2.fine_vh[fi];
                                                    quad_vxc += p2.fine_vxc[fi];
                                                    err_h += fabs(p2.fine_delta_vh[fi]);
                                                    err_xc += fabs(p2.fine_delta_vxc[fi]);
                                                }
                                                b_vee_converged[b] = (err_h <= tol_component && err_xc <= tol_component);
                                                b_err_available[b] = 1;
                                                if (b_vee_converged[b]) {
                                                    b_vh[b] = quad_vh;
                                                    b_vxc[b] = quad_vxc;
                                                    b_err_vh[b] = err_h;
                                                    b_err_vxc[b] = err_xc;
                                                    b_method[b] = 1;
                                                } else if (attempt == 0 && (cap_cells < max_coarse_cells || stopped_early)) {
                                                    need_retry_full = 1;
                                                } else {
                                                    /* The fixed basin samples are already in memory.  If the
                                                     * quadratic parent/child comparison does not meet tolerance,
                                                     * contract the same samples with the exact point potential. */
                                                    double pass1_vne = 0.0;
                                                    for (int32_t t = 0; t < nth; ++t) pass1_vne += t_vne[t];
                                                    memset(t_vne, 0, (size_t)nth * sizeof(double));
                                                    memset(t_vh, 0, (size_t)nth * sizeof(double));
                                                    memset(t_vxc, 0, (size_t)nth * sizeof(double));
                                                    memset(status, 0, (size_t)nth * sizeof(*status));
                                                    aim_report_progress(use_ctx, "bie",
                                                        ((double)b + 0.75) / (double)nb, b, nb,
                                                        "exact Vee fallback on fixed basin samples");
                                                    {
                                                        const int32_t xrc = aim_h5_1c_bie_sums(use_ctx, wfn, NULL, bx, bw, pos, nth, status,
                                                                                               t_vne, t_vh, t_vxc, NULL);
                                                        if (xrc != AIM_OK) status[0] = xrc;
                                                    }
                                                    double exact_vh = 0.0, exact_vxc = 0.0;
                                                    for (int32_t t = 0; t < nth; ++t) {
                                                        if (status[t] != AIM_OK) { rc_bas = status[t]; break; }
                                                        exact_vh += t_vh[t];
                                                        exact_vxc += t_vxc[t];
                                                    }
                                                    if (rc_bas == AIM_OK) {
                                                        b_vh[b] = exact_vh;
                                                        b_vxc[b] = exact_vxc;
                                                        b_err_vh[b] = fabs(exact_vh - quad_vh);
                                                        b_err_vxc[b] = fabs(exact_vxc - quad_vxc);
                                                        b_vee_converged[b] = 1;
                                                        b_method[b] = 2;
                                                        memset(t_vne, 0, (size_t)nth * sizeof(double));
                                                        t_vne[0] = pass1_vne;
                                                        memset(t_vh, 0, (size_t)nth * sizeof(double));
                                                        memset(t_vxc, 0, (size_t)nth * sizeof(double));
                                                    }
                                                }
                                            }
                                        }
                                        free(fine_vals);
                                    }
                                    free(coarse_fine_off);
                                    free(fine);
                                    if (!need_retry_full) break;
                                }
                            } else {
                                b_vee_converged[b] = 1;
                                b_method[b] = 3;
                            }
                        } else if (rc_bas == AIM_OK) {
                            memset(t_vne, 0, (size_t)nth * sizeof(double));
                            memset(t_vh, 0, (size_t)nth * sizeof(double));
                            memset(t_vxc, 0, (size_t)nth * sizeof(double));
                            memset(status, 0, (size_t)nth * sizeof(*status));
                            {
                                const int32_t xrc = aim_h5_1c_bie_sums(use_ctx, wfn, NULL, bx, bw, pos, nth, status, t_vne, t_vh,
                                                                       t_vxc, NULL);
                                if (xrc != AIM_OK) status[0] = xrc;
                            }
                            b_err_vh[b] = NAN;
                            b_err_vxc[b] = NAN;
                            b_err_available[b] = 0;
                            b_method[b] = 2;
                            b_vee_converged[b] = 1;
                        }
                        free(pt_rho); free(pt_mc2); free(perm); free(heap); free(leaves);
                    }
                    for (int32_t t = 0; t < nth; ++t) {
                        if (status[t] != AIM_OK) rc_bas = status[t];
                        b_vne[b] += t_vne[t];
                        b_vh[b]  += t_vh[t];
                        b_vxc[b] += t_vxc[t];
                    }
                    /* The weights must integrate the density over the basin to its population: a sector sample that
                     * lost the weight of its images, or kept it twice, is caught here, where it would otherwise become
                     * a wrong energy. The sum and the flow's N are the same integral with two evaluations of the
                     * density; they agree to 1e-5 relative at the coarsest tolerance, and a missing image is 25 to
                     * 100 percent, so the threshold is 1e-3. */
                    if (isfinite(wsum_rho) && !(fabs(wsum_rho - fb[b].N) <= 1e-3 * fmax(1.0, fabs(fb[b].N)))) {
                        char mbuf[192];
                        (void)snprintf(mbuf, sizeof(mbuf),
                                       "ERROR: basin %d: the sample weights integrate the density to %.6f, its population is %.6f: BIE not computed",
                                       (int)(b + 1), wsum_rho, fb[b].N);
                        aim_report_progress(use_ctx, "bie", (double)b / (double)nb, b, nb, mbuf);
                        b_vne[b] = b_vh[b] = b_vxc[b] = NAN;
                        b_err_vh[b] = b_err_vxc[b] = NAN;
                        b_err_available[b] = 0;
                        b_vee_converged[b] = 0;
                        if (rc_bas == AIM_OK) rc_bas = AIM_ERR_CONVERGE;
                    }
                } else rc_bas = AIM_ERR_NOMEM;
                free(bx); free(bw);
                if (rc_bas != AIM_OK && rc_bas != AIM_ERR_CONVERGE) break;
                aim_report_progress(use_ctx, "bie", (double)(b + 1) / (double)nb, b + 1, nb, NULL);
            }
            free(rep_map); free(bad_map);
        }
        free(status); free(t_vne); free(t_vh); free(t_vxc); free(t_n);
        aim_report_progress(use_ctx, "bie", 1.0, nb, nb, "BIE complete");
        aim_ctx_set_progress_phase(use_ctx, saved_pidx, saved_pcnt);
    }
    if (col.buckets) {
        for (int32_t t = 0; t < nth; ++t) {
            free(col.buckets[t].xyz); free(col.buckets[t].wts); free(col.buckets[t].basin);
        }
        free(col.buckets);
    }

    if (rc_bas == AIM_OK && flow_rc == AIM_ERR_CONVERGE) rc_bas = AIM_ERR_CONVERGE;

    if (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE) {
        uint8_t *atom_used = (uint8_t *)calloc((size_t)nat, sizeof(uint8_t));
        if (!atom_used) { rc_bas = AIM_ERR_NOMEM; goto cleanup_1c; }
        int32_t n_nna = 0;
        for (int32_t k = 0; k < nb; ++k) {
            int32_t a = fb[k].atom_index;
            if (a < 0 || a >= nat || atom_used[a]) ++n_nna;
            else atom_used[a] = 1;
        }
        memset(atom_used, 0, (size_t)nat * sizeof(*atom_used));
        if (n_nna > max_basins - nat) {
            free(atom_used); rc_bas = AIM_ERR_RANGE; goto cleanup_1c;
        }
        int32_t n_out = nat + n_nna;
        if (do_bie && components_out) {
            int32_t component_rc = aim_h5_1c_bie_components_alloc(components_out, n_out);
            if (component_rc != AIM_OK) {
                rc_bas = component_rc;
                free(atom_used);
                goto cleanup_1c;
            }
        }
        memset(atoms_out, 0, (size_t)n_out * sizeof(aim_atom_result));
        memset(errs_out, 0, (size_t)n_out * sizeof(aim_basin_error));
        for (int32_t a = 0; a < nat; ++a) {
            double vnn_a = aim_h5_vnn_half_wfn(wfn, a);
            atoms_out[a].atom_index = a;
            atoms_out[a].nuclear_charge = wfn->atomic_Z[a];
            memcpy(atoms_out[a].center, &wfn->atom_xyz[3 * a], 3 * sizeof(double));
            atoms_out[a].q = wfn->atomic_Z[a];
            atoms_out[a].volume = NAN;
            atoms_out[a].V_BIE = do_bie ? vnn_a : (field_flow ? 0.0 : NAN);
            atoms_out[a].reserved_energy = NAN;
            atoms_out[a].E_BIE = do_bie ? vnn_a : (field_flow ? 0.0 : NAN);
            atoms_out[a].lambda_loc = NAN;
            if (field_flow) field_radial_E_opt[a] = field_angular_E_opt[a] = 0.0;
            if (do_bie && components_out) {
                components_out->v_nn_half[a] = vnn_a;
                components_out->vee_converged[a] = 1;
                components_out->method[a] = 3;
            }
        }
        int32_t nna_pos = nat;
        int32_t *slot_of = (int32_t *)calloc((size_t)(nb > 0 ? nb : 1), sizeof(int32_t));
        if (!slot_of) { free(atom_used); rc_bas = AIM_ERR_NOMEM; goto cleanup_1c; }
        for (int32_t k = 0; k < nb; ++k) {
            int32_t orig_a = fb[k].atom_index;
            int32_t dst = orig_a;
            int is_nuc = (orig_a >= 0 && orig_a < nat && !atom_used[orig_a]);
            if (is_nuc) atom_used[orig_a] = 1;
            else dst = nna_pos++;
            slot_of[k] = dst;
            double vnn_d = is_nuc ? aim_h5_vnn_half_wfn(wfn, orig_a) : 0.0;
            atoms_out[dst].reserved_energy = NAN;
            atoms_out[dst].atom_index = is_nuc ? orig_a : -1;
            atoms_out[dst].nuclear_charge = is_nuc ? fb[k].nuclear_charge : 0.0;
            memcpy(atoms_out[dst].center, fb[k].moment_origin_xyz, 3 * sizeof(double));
            atoms_out[dst].N = fb[k].N;
            atoms_out[dst].q = is_nuc ? fb[k].q : -fb[k].N;
            memcpy(atoms_out[dst].dipole, fb[k].dipole, 3 * sizeof(double));
            atoms_out[dst].volume = NAN;
            atoms_out[dst].G = has_df_kin ? fb[k].G : NAN;
            atoms_out[dst].K = has_df_kin ? fb[k].K : NAN;
            atoms_out[dst].L = has_df_kin ? fb[k].L : NAN;
            atoms_out[dst].lambda_loc = NAN;
            if (do_bie && b_vne) {
                double vbie = b_vne[k] + b_vh[k] + b_vxc[k] + vnn_d;
                atoms_out[dst].V_BIE = vbie;
                atoms_out[dst].E_BIE = fb[k].G + vbie;
                if (components_out) {
                    components_out->v_ne_electron[dst] = b_vne[k];
                    components_out->v_ee_hartree[dst] = b_vh[k];
                    components_out->v_ee_xc[dst] = b_vxc[k];
                    components_out->v_nn_half[dst] = vnn_d;
                    components_out->error_v_ee_hartree[dst] = b_err_vh[k];
                    components_out->error_v_ee_xc[dst] = b_err_vxc[k];
                    components_out->error_estimate_available[dst] = b_err_available[k];
                    components_out->vee_converged[dst] = b_vee_converged[k];
                    components_out->method[dst] = b_method[k];
                }
            } else if (field_flow) {
                /* the repulsion of the nuclei is in the field: no term is added for a nucleus */
                atoms_out[dst].V_BIE = field[k].finite_volume;
                atoms_out[dst].E_BIE = fb[k].G + field[k].finite_volume;
                field_radial_E_opt[dst] = field[k].radial_error_estimate + field[k].trajectory_error_estimate;
                field_angular_E_opt[dst] = field[k].angular_error_estimate;
            } else {
                atoms_out[dst].V_BIE = NAN;
                atoms_out[dst].E_BIE = NAN;
            }
            /* The estimates of the flow are differences of embedded rules over the streams that completed: a stream that
             * failed adds nothing to the rule or to either embedded rule, and the difference cannot see what is missing
             * (water with a radial budget that no line can meet wrote errors of 0 to 8e-6 for a shortfall of 9.17
             * electrons, the carbons of tetrahedrane 0.15 for 0.33 each). A basin that the flow
             * leaves unconverged reports at least the closure residual of the run as its error (CONVENTIONS.md,
             * Principle 4); the populations stay the raw results. */
            double error_n = fb[k].estimated_error[0];
            if (!fb[k].converged && isfinite(frep.closure_residual) && fabs(frep.closure_residual) > error_n)
                error_n = fabs(frep.closure_residual);
            errs_out[dst].radial_error_N = error_n;
            errs_out[dst].radial_error_L = fb[k].estimated_error[4] + fb[k].estimated_error[5];
            errs_out[dst].n_points = (b_pts && b_pts[k] > 0) ? (int64_t)b_pts[k] : fb[k].n_streams;
            errs_out[dst].n_unconverged_panels = (fb[k].converged && (!field_flow || field[k].converged)) ? 0 : 1;
        }
        /* CONVENTIONS.md K3. A nucleus that owns no attractor lies inside the basin of the attractor that the
         * steepest ascent from it reaches: that basin is multi-nuclear, and the charge and the nuclear repulsion of
         * the nucleus are its. The row of the nucleus keeps only the nucleus: no population and no energy, so that no
         * empty basin carries any. A nucleus that cannot be shown to lie in one basin is not assigned and keeps its
         * own nuclear terms (host_basin < 0). The sums over the rows are unchanged. */
        if (nb > 0) {
            int32_t *owns = (int32_t *)calloc((size_t)nat, sizeof(int32_t));
            int32_t *host = (int32_t *)calloc((size_t)nat, sizeof(int32_t));
            double *att_xyz = (double *)malloc(3u * (size_t)nb * sizeof(double));
            if (!owns || !host || !att_xyz) {
                free(owns); free(host); free(att_xyz); free(slot_of); free(atom_used);
                rc_bas = AIM_ERR_NOMEM;
                goto cleanup_1c;
            }
            /* a centre of either sign without an attractor of its own is held (an external point charge may be negative);
             * only a ghost, which has no charge, keeps its own row */
            for (int32_t a = 0; a < nat; ++a) owns[a] = atom_used[a] || !(fabs(wfn->atomic_Z[a]) > 0.0);
            for (int32_t k = 0; k < nb; ++k) memcpy(att_xyz + 3u * (size_t)k, fb[k].attractor_xyz, 3u * sizeof(double));
            aim_density_source hsrc;
            memset(&hsrc, 0, sizeof(hsrc));
            hsrc.eval = aim_h5_project_wfn_source_eval;
            hsrc.user = (void *)wfn;
            hsrc.n_scratch = (aim_int)(wfn->nao > 0 ? wfn->nao : 1) * 10;
            hsrc.n_centers = nat;
            hsrc.center_xyz = wfn->atom_xyz;
            const int32_t hrc = aim_flow_nucleus_hosts(&hsrc, nb, att_xyz, nat, wfn->atom_xyz, owns, host);
            int32_t n_unassigned = 0;
            if (hrc == AIM_OK) {
                for (int32_t a = 0; a < nat; ++a) {
                    if (owns[a]) continue;
                    if (host[a] < 0) { atoms_out[a].host_basin = -1; ++n_unassigned; continue; }
                    const int32_t r = slot_of[host[a]];
                    const double za = wfn->atomic_Z[a];
                    const double vnn_a = aim_h5_vnn_half_wfn(wfn, a);
                    atoms_out[r].nuclear_charge += za;
                    atoms_out[r].q = atoms_out[r].nuclear_charge - atoms_out[r].N;
                    if (do_bie && b_vne) {
                        atoms_out[r].V_BIE += vnn_a;
                        atoms_out[r].E_BIE += vnn_a;
                        atoms_out[a].V_BIE = 0.0;
                        atoms_out[a].E_BIE = 0.0;
                        if (components_out) {
                            components_out->v_nn_half[r] += vnn_a;
                            components_out->v_nn_half[a] = 0.0;
                        }
                    }
                    atoms_out[a].nuclear_charge = 0.0;
                    atoms_out[a].q = 0.0;
                    atoms_out[a].host_basin = r + 1;
                }
                /* A nucleus that a basin holds is a state to report, not a failure: the flow flags it, and the
                 * report names the basin. Anything else the flow flagged, and any nucleus left unassigned, still
                 * makes the run a warning. */
                int32_t field_unconverged = 0; /* not counted by the report of the flow */
                for (int32_t k = 0; field_flow && k < nb; ++k) if (!field[k].converged) ++field_unconverged;
                if (rc_bas == AIM_ERR_CONVERGE && flow_rc == AIM_ERR_CONVERGE && n_unassigned == 0 && field_unconverged == 0 &&
                    frep.n_unconverged_basins == 0 &&
                    (frep.status_flags & ~AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR) == 0) {
                    rc_bas = AIM_OK;
                }
            } else {
                rc_bas = hrc;
            }
            free(owns); free(host); free(att_xyz);
        }
        free(slot_of);
        free(atom_used);
        *n_out_basins = n_out;
    }

cleanup_1c:
    free(map_rep); free(map_op); free(map_fold);
    free(b_vne); free(b_vh); free(b_vxc);
    free(b_err_vh); free(b_err_vxc); free(b_err_available);
    free(b_vee_converged); free(b_method); free(b_pts);
    free(field);
    free(fb);
    return rc_bas;
}

static void aim_now_ts(struct timespec *ts)
{
#if !defined(_WIN32) && !defined(AIM_DISABLE_POSIX) && defined(CLOCK_MONOTONIC)
    if (clock_gettime(CLOCK_MONOTONIC, ts) == 0) return;
#endif
#if defined(TIME_UTC)
    if (timespec_get(ts, TIME_UTC) != 0) return;
#endif
    memset(ts, 0, sizeof(*ts));
}

static int32_t aim_h5_write_ias_rays(
    aim_ctx *ctx, const char *h5_path, const aim_density_source *src);

static int32_t aim_h5_project_wfn_source_eval(
    void *user, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho, double grad[3], double hess[9])
{
    const aim_wfn *wfn = (const aim_wfn *)user;
    if (!wfn || !xyz || !rho) return AIM_ERR_ARG;
    aim_eval_density_point_buf(wfn, xyz, deriv_order, scratch, rho, grad, hess, NULL, NULL, NULL);
    return AIM_OK;
}

static int32_t aim_h5_read_selector_dispatch(
    const char *h5_path, char effective_id[AIM_H5_SELECTOR_ID_CAP],
    char representation_id[AIM_H5_SELECTOR_REPRESENTATION_CAP], int32_t *has_selector_out)
{
    if (!h5_path || !*h5_path || !effective_id || !representation_id || !has_selector_out) return AIM_ERR_ARG;
    effective_id[0] = '\0';
    representation_id[0] = '\0';
    *has_selector_out = 0;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t open_rc = AIM_ERR_IO;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(
        h5_path, "aim", &fid, &mol, &close_mol, &open_rc);
    int32_t rc = g_aim < 0 ? open_rc : AIM_ERR_UNSUPPORTED;
    if (g_aim >= 0) {
        hid_t g_selector = aim_h5_h5_group_open_opt(g_aim, "selector");
        if (g_selector >= 0) {
            if (aim_h5_h5_get_str_scalar(g_selector, "effective_id", effective_id, AIM_H5_SELECTOR_ID_CAP) &&
                aim_h5_h5_get_str_scalar(g_selector, "representation_id", representation_id,
                                         AIM_H5_SELECTOR_REPRESENTATION_CAP)) {
                *has_selector_out = 1;
                rc = AIM_OK;
            } else {
                rc = AIM_ERR_PARSE;
            }
            H5Gclose(g_selector);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

static const char *aim_h5_eval_mode_name(int32_t df_mode)
{
    if (df_mode == AIM_DF_MODE_ONLY) return "df_only";
    if (df_mode == AIM_DF_MODE_EXACT) return "exact";
    return "df_polish";
}

static double aim_h5_df_min_alpha(const aim_gaussian_df *gdf)
{
    const aim_wfn *aux = aim_gaussian_df_aux_wfn(gdf);
    double amin = aim_h5_wfn_min_alpha(aux);
    return (amin > 0.0) ? (0.5 * amin) : 0.0;
}

static int32_t aim_h5_collect_df_seeds(
    aim_ctx *ctx,
    const aim_gaussian_df *gdf,
    const aim_cp_search_options *cp_opt,
    int32_t max_cps,
    double **seeds_out,
    int32_t *n_seeds_out)
{
    *seeds_out = NULL;
    *n_seeds_out = 0;
    const aim_wfn *cw = aim_gaussian_df_cartoon_wfn(gdf);
    if (!cw || max_cps <= 0) return AIM_ERR_ARG;
    aim_cp *df_cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    if (!df_cps) return AIM_ERR_NOMEM;
    aim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = aim_search_critical_points(ctx, cw, cp_opt, max_cps, df_cps, &rep);
    if (rep.n_written > 0) {
        double *pts = (double *)malloc(3u * (size_t)rep.n_written * sizeof(double));
        if (!pts) { free(df_cps); return AIM_ERR_NOMEM; }
        for (int32_t i = 0; i < rep.n_written; ++i) {
            memcpy(pts + 3 * i, df_cps[i].xyz, 3u * sizeof(double));
        }
        *seeds_out = pts;
        *n_seeds_out = rep.n_written;
    }
    free(df_cps);
    return rc;
}

static int aim_h5_publish_group(hid_t parent, const char *name, hid_t group);

static int aim_h5_write_parameters_gid(aim_ctx *ctx, hid_t g_aim)
{
    int32_t np = aim_param_count();
    if (np <= 0) return 1;
    char *kbuf = (char *)calloc((size_t)np, 64u);
    char *vbuf = (char *)calloc((size_t)np, 64u);
    int32_t *ebuf = (int32_t *)calloc((size_t)np, sizeof(int32_t));
    if (!kbuf || !vbuf || !ebuf) {
        free(kbuf); free(vbuf); free(ebuf);
        return 0;
    }
    for (int32_t i = 0; i < np; ++i) {
        aim_param_spec sp;
        if (aim_param_get_spec(i, &sp) == AIM_OK && sp.key) {
            (void)snprintf(kbuf + (size_t)i * 64u, 64u, "%s", sp.key);
            if (ctx) (void)aim_ctx_get_param_str(ctx, sp.key, vbuf + (size_t)i * 64u, 64);
            else (void)snprintf(vbuf + (size_t)i * 64u, 64u, "%s", sp.default_str ? sp.default_str : "");
            ebuf[i] = (ctx && aim_ctx_param_is_set(ctx, i)) ? 1 : 0;
        }
    }
    hid_t gp = H5Gcreate_anon(g_aim, H5P_DEFAULT, H5P_DEFAULT);
    hsize_t d1[1] = {(hsize_t)np};
    int ok = gp >= 0 &&
             aim_h5_h5_put_i32_scalar(gp, "n_parameters", np) &&
             aim_h5_h5_put_str_arr(gp, "keys", (size_t)np, 64u, kbuf) &&
             aim_h5_h5_put_str_arr(gp, "values", (size_t)np, 64u, vbuf) &&
             aim_h5_h5_put_i32_arr(gp, "is_explicit", 1, d1, ebuf) &&
             aim_h5_publish_group(g_aim, "parameters", gp);
    if (gp >= 0 && H5Gclose(gp) < 0) ok = 0;
    free(kbuf); free(vbuf); free(ebuf);
    return ok;
}

static void aim_h5_load_explicit_parameters(aim_ctx *ctx, const char *h5_path)
{
    if (!ctx || !h5_path || !*h5_path || !aim_is_h5_file(h5_path)) return;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t rc = AIM_OK;
    hid_t g_aim = aim_h5_open_mol_subgroup_ro_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) {
        hid_t gp = aim_h5_h5_group_open_opt(g_aim, "parameters");
        if (gp >= 0) {
            size_t nk = 0, ks = 0, nv = 0, vs = 0, ne = 0;
            char *kbuf = aim_h5_h5_read_str_arr(gp, "keys", &nk, &ks);
            char *vbuf = aim_h5_h5_read_str_arr(gp, "values", &nv, &vs);
            int32_t *ebuf = aim_h5_h5_read_i32_all(gp, "is_explicit", NULL, NULL, &ne);
            if (kbuf && vbuf && ebuf && ks > 0 && vs > 0 && nk == nv && nk == ne) {
                for (size_t i = 0; i < nk; ++i) {
                    if (!ebuf[i]) continue;
                    const char *k = kbuf + i * ks;
                    const char *v = vbuf + i * vs;
                    if (!k[0] || !v[0] || aim_ctx_param_is_set_key(ctx, k)) continue;
                    (void)aim_ctx_set_param_str(ctx, k, v, NULL, 0);
                }
            }
            free(kbuf); free(vbuf); free(ebuf);
            H5Gclose(gp);
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
}

static int32_t aim_h5_write_project_status(
    aim_ctx *ctx, const char *h5_path, const char *status, const struct timespec *start,
    const aim_h5_project_options *options, int32_t eff_df_mode,
    double eff_density_cutoff, double eff_population_tolerance)
{
    struct timespec now;
    aim_now_ts(&now);
    const char *version = aim_version_string();
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    int32_t rc = AIM_OK;
    hid_t fid = -1, mol = -1; int close_mol = 0;
    hid_t g = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g >= 0) {
        int ok = aim_h5_h5_replace_str_scalar(g, "engine_version", version) &&
                 aim_h5_h5_replace_f64_scalar(g, "wall_time_sec", aim_h5_elapsed_sec(start, &now)) &&
                 aim_h5_h5_replace_i32_scalar(g, "force_c1_symmetry", options->force_c1_symmetry != 0) &&
                 aim_h5_h5_replace_f64_scalar(g, "scale_factor", options->scale_factor) &&
                 aim_h5_h5_replace_f64_scalar(g, "density_cutoff", eff_density_cutoff) &&
                 aim_h5_h5_replace_f64_scalar(g, "population_tolerance", eff_population_tolerance) &&
                 aim_h5_h5_replace_i32_scalar(g, "density_cutoff_override", options->density_cutoff > 0.0) &&
                 aim_h5_h5_replace_i32_scalar(g, "population_tolerance_override", options->population_tolerance > 0.0) &&
                 aim_h5_h5_replace_str_scalar(g, "eval_mode", aim_h5_eval_mode_name(eff_df_mode)) &&
                 aim_h5_h5_replace_i32_scalar(g, "research_grade", eff_df_mode != AIM_DF_MODE_ONLY) &&
                 aim_h5_h5_replace_str_scalar(g, "status", status) &&
                 aim_h5_write_parameters_gid(ctx, g);
        if (!ok) rc = AIM_ERR_IO;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

AIM_INTERNAL int32_t aim_h5_write_bie_status(const char *h5_path, const char *status, const char *reason)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0; int32_t rc = AIM_OK;
    hid_t g = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g >= 0) {
        int ok = 1;
        if (status && *status) {
            ok = aim_h5_h5_replace_str_scalar(g, "bie_status", status) &&
                 aim_h5_h5_replace_str_scalar(g, "bie_reason", (reason && *reason) ? reason : "");
        } else {
            aim_h5_h5_delete_if_exists(g, "bie_status");
            aim_h5_h5_delete_if_exists(g, "bie_reason");
        }
        if (!ok) rc = AIM_ERR_IO;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

/* CONVENTIONS.md K3: a basin contains exactly one attractor of the density. A search that finds no isolated maximum
 * leaves nothing to partition. The run is then refused after the critical-point graph is written: /aim/status
 * "refused" with the code, the sentence and the count of degenerate points that explain it, and no basin table.
 * *refused_out is set when it was refused. */
static int32_t aim_h5_refuse_without_attractor(
    aim_ctx *ctx, const char *h5_path, const aim_cp_search_report *rep, double n_electrons,
    const struct timespec *start, const aim_h5_project_options *options, int32_t eff_df_mode,
    double eff_density_cutoff, double eff_population_tolerance, int *refused_out)
{
    *refused_out = 0;
    if (!rep || !(n_electrons > 1e-14) || rep->counts_nbrc[0] > 0 || (rep->status_flags & AIM_CPS_SOURCE_FAILED))
        return AIM_OK;
    const int degenerate = rep->n_degenerate > 0 || (rep->status_flags & AIM_CPS_DEGENERATE_POINTS) != 0;
    char reason[640];
    if (degenerate) {
        (void)snprintf(reason, sizeof(reason),
                       "no isolated attractor: degenerate maximum manifold; the search reached %d degenerate zeros of "
                       "the gradient and found no isolated maximum (n=%d b=%d r=%d c=%d), so the density has no basin "
                       "with exactly one attractor (CONVENTIONS K3)",
                       (int)rep->n_degenerate, (int)rep->counts_nbrc[0], (int)rep->counts_nbrc[1],
                       (int)rep->counts_nbrc[2], (int)rep->counts_nbrc[3]);
    } else {
        (void)snprintf(reason, sizeof(reason),
                       "no isolated attractor: the search found no maximum of the density (n=%d b=%d r=%d c=%d), so "
                       "the density has no basin with exactly one attractor (CONVENTIONS K3)",
                       (int)rep->counts_nbrc[0], (int)rep->counts_nbrc[1], (int)rep->counts_nbrc[2],
                       (int)rep->counts_nbrc[3]);
    }
    int32_t rc = aim_h5_write_project_status(ctx, h5_path, "refused", start, options, eff_df_mode,
                                             eff_density_cutoff, eff_population_tolerance);
    if (rc != AIM_OK) return rc;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0;
    hid_t g = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g >= 0) {
        aim_h5_h5_delete_if_exists(g, "basins");
        aim_h5_h5_delete_if_exists(g, "bie");
        aim_h5_h5_delete_if_exists(g, "iqa");
        const int bie_requested = options->compute_bie != AIM_H5_BIE_OFF;
        const int ok = aim_h5_h5_replace_str_scalar(g, "refusal_code", "no_isolated_attractor") &&
                       aim_h5_h5_replace_str_scalar(g, "refusal_reason", reason) &&
                       aim_h5_h5_replace_i32_scalar(g, "refusal_degenerate_points", (int32_t)rep->n_degenerate) &&
                       aim_h5_h5_replace_i32_scalar(g, "has_basins", 0) &&
                       aim_h5_h5_replace_i32_scalar(g, "has_bie", 0) &&
                       aim_h5_h5_replace_str_scalar(g, "bie_status", bie_requested ? "unsupported" : "not_requested") &&
                       aim_h5_h5_replace_str_scalar(g, "bie_reason", bie_requested ? "no_isolated_attractor" : "bie_disabled");
        if (!ok) rc = AIM_ERR_IO;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (rc == AIM_OK) *refused_out = 1;
    return rc;
}

static int32_t aim_h5_refuse_partition(
    aim_ctx *ctx, const char *h5_path, const char *code, const char *reason,
    const struct timespec *start, const aim_h5_project_options *options, int32_t eff_df_mode,
    double eff_density_cutoff, double eff_population_tolerance)
{
    if (!h5_path || !code || !reason || !start || !options) return AIM_ERR_ARG;
    int32_t rc = aim_h5_write_project_status(ctx, h5_path, "refused", start, options, eff_df_mode,
                                             eff_density_cutoff, eff_population_tolerance);
    if (rc != AIM_OK) return rc;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0;
    hid_t g = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g >= 0) {
        aim_h5_h5_delete_if_exists(g, "basins");
        aim_h5_h5_delete_if_exists(g, "bie");
        aim_h5_h5_delete_if_exists(g, "iqa");
        const int ok = aim_h5_h5_replace_i32_scalar(g, "has_basins", 0) &&
                       aim_h5_h5_replace_i32_scalar(g, "has_bie", 0) &&
                       aim_h5_h5_replace_str_scalar(g, "refusal_code", code) &&
                       aim_h5_h5_replace_str_scalar(g, "refusal_reason", reason) &&
                       aim_h5_h5_replace_i32_scalar(g, "refusal_degenerate_points", 0);
        if (!ok) rc = AIM_ERR_IO;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

/* London (GIAO) spinors in a magnetic field: the two- and four-component evaluators (the spinor amplitudes, the low-rank
 * J0 factorizations and shifted-Gaussian log-density caches built from the real Gaussian jets, the spinor symmetry
 * proofs) do not apply the phase factors, so no observable of such a state is reported (CONVENTIONS.md Section 4.12). */
static int aim_h5_4c_london_active(const aim_wfx_4c_density *d)
{
    return d && d->em_london_giao && (d->em_bfield[0] != 0.0 || d->em_bfield[1] != 0.0 || d->em_bfield[2] != 0.0);
}

static int32_t aim_h5_refuse_london_spinor(aim_ctx *ctx, const char *h5_path, const aim_h5_project_options *opt,
                                           const struct timespec *t0, int32_t eff_df_mode, int32_t compute_bie,
                                           const double bfield[3])
{
    char why[256];
    (void)snprintf(why, sizeof(why), "London (GIAO) spinors in a magnetic field (B = %.6g, %.6g, %.6g au): the "
                   "two- and four-component evaluators do not apply the phase factors of the basis functions, so no "
                   "observable is reported", bfield[0], bfield[1], bfield[2]);
    const double cutoff = (opt->density_cutoff > 0.0) ? opt->density_cutoff : 1e-12;
    const double tolerance = (opt->population_tolerance > 0.0) ? opt->population_tolerance : 1e-4;
    int32_t rc = aim_h5_refuse_partition(ctx, h5_path, "london_spinor_unsupported", why, t0, opt, eff_df_mode, cutoff,
                                         tolerance);
    if (rc == AIM_OK) {
        rc = aim_h5_write_bie_status(h5_path, compute_bie != AIM_H5_BIE_OFF ? "unsupported" : "not_requested",
                                     compute_bie != AIM_H5_BIE_OFF ? "london_spinor_unsupported" : "bie_disabled");
    }
    aim_error_detail_set("London (GIAO) spinors in a magnetic field are not supported");
    return rc != AIM_OK ? rc : AIM_ERR_UNSUPPORTED;
}

static int32_t aim_h5_selector_report_set(
    const char *requested_selector, const char *representation_id,
    aim_h5_selector_report *report)
{
    if (!representation_id || !report) return AIM_ERR_ARG;
    memset(report, 0, sizeof(*report));
    const char *requested = (requested_selector && *requested_selector) ? requested_selector : "auto";
    if (strlen(requested) >= sizeof(report->requested_id) ||
        strlen(representation_id) >= sizeof(report->representation_id)) return AIM_ERR_RANGE;
    memcpy(report->requested_id, requested, strlen(requested) + 1u);
    memcpy(report->representation_id, representation_id, strlen(representation_id) + 1u);

    const int is_dirac_4c = strcmp(representation_id, "dirac_4c") == 0;
    const int is_scalar_rho = strcmp(representation_id, "scalar") == 0 ||
                              strcmp(representation_id, "pauli_2c") == 0 ||
                              strcmp(representation_id, "periodic_scalar") == 0 ||
                              strcmp(representation_id, "uniform_grid_scalar") == 0;
    const char *effective = NULL;
    const char *registry_id = NULL;
    if (strcmp(requested, "auto") == 0) {
        effective = is_dirac_4c ? "J0_space" : (is_scalar_rho ? "rho" : NULL);
        registry_id = effective;
    } else if (strcmp(requested, "rho") == 0) {
        if (is_dirac_4c) {
            effective = "J0_space";
            registry_id = effective;
            report->rho_alias_to_J0_space = 1;
        } else if (is_scalar_rho) {
            effective = "rho";
            registry_id = effective;
        }
    } else if (strcmp(requested, "f_of_rho") == 0) {
        if (is_scalar_rho) {
            effective = "rho";
            registry_id = "f_of_rho";
            (void)snprintf(report->descriptor_id, sizeof(report->descriptor_id), "%s", "ln1p_rho");
            (void)snprintf(report->transform_id, sizeof(report->transform_id), "%s", "ln1p");
        }
    } else if (strcmp(requested, "J0_space") == 0) {
        if (is_dirac_4c) {
            effective = "J0_space";
            registry_id = effective;
        }
    } else {
        int32_t ridx = aim_selector_find(requested);
        return ridx < 0 ? AIM_ERR_ARG : AIM_ERR_UNSUPPORTED;
    }
    if (!effective || !registry_id) {
        int32_t ridx = aim_selector_find(requested);
        return ridx < 0 ? AIM_ERR_ARG : AIM_ERR_UNSUPPORTED;
    }
    if (strlen(effective) >= sizeof(report->effective_id)) return AIM_ERR_RANGE;
    memcpy(report->effective_id, effective, strlen(effective) + 1u);
    if (strcmp(effective, "J0_space") == 0) {
        (void)snprintf(report->slice_frame, sizeof(report->slice_frame), "%s", "nuclear_rest");
    } else {
        (void)snprintf(report->slice_frame, sizeof(report->slice_frame), "%s", "none");
    }
    int32_t reg_index = aim_selector_find(registry_id);
    aim_selector_info info;
    if (reg_index < 0 || aim_selector_get(reg_index, &info) != AIM_OK) return AIM_ERR_UNSUPPORTED;
    memcpy(report->registry_marks, info.marks, sizeof(report->registry_marks));
    report->marks_met = info.marks_met;
    report->tier = info.tier;
    report->best_case_tier = info.best_case_tier;
    return AIM_OK;
}

static int32_t aim_h5_write_selector_result(
    const char *h5_path, const aim_h5_project_options *options,
    const aim_h5_selector_report *report)
{
    if (!h5_path || !*h5_path || !options || !report || !report->effective_id[0]) return AIM_ERR_ARG;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t rc = AIM_OK;
    hid_t g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    int ok = g_aim >= 0;
    if (ok) {
        /* Re-running a partition invalidates diagnostics made against its old basins. */
        aim_h5_h5_delete_if_exists(g_aim, "diagnostics");
        aim_h5_h5_delete_if_exists(g_aim, "selector");
        /* The transform descriptor belongs to the partition just replaced. */
        hid_t previous_topology = aim_h5_h5_group_open_opt(g_aim, "topology");
        if (previous_topology >= 0) {
            aim_h5_h5_delete_if_exists(previous_topology, "descriptor_value");
            aim_h5_h5_delete_if_exists(previous_topology, "descriptor_id");
            aim_h5_h5_delete_if_exists(previous_topology, "descriptor_transform");
            aim_h5_h5_delete_if_exists(previous_topology, "descriptor_formula");
            aim_h5_h5_delete_if_exists(previous_topology, "descriptor_units");
            H5Gclose(previous_topology);
        }
        hid_t g_selector = aim_h5_h5_group_create(g_aim, "selector");
        if (g_selector < 0) {
            ok = 0;
        } else {
            const int is_graph_only = options->graph_only != 0;
            const char *basin_selection = is_graph_only ? "not_integrated" :
                (report->n_selected_basins > 0 ? "subset" : "all");
            ok = aim_h5_h5_replace_str_scalar(g_selector, "requested_id", report->requested_id) &&
                 aim_h5_h5_replace_str_scalar(g_selector, "effective_id", report->effective_id) &&
                 aim_h5_h5_replace_str_scalar(g_selector, "descriptor_id", report->descriptor_id) &&
                 aim_h5_h5_replace_str_scalar(g_selector, "transform_id", report->transform_id) &&
                 aim_h5_h5_replace_str_scalar(g_selector, "slice_frame", report->slice_frame) &&
                 aim_h5_h5_replace_str_scalar(g_selector, "representation_id", report->representation_id) &&
                 aim_h5_h5_replace_str_scalar(g_selector, "descriptor_formula",
                    report->transform_id[0] ? "ln(1 + rho[bohr^-3])" : "") &&
                 aim_h5_h5_replace_str_scalar(g_selector, "descriptor_units",
                    report->transform_id[0] ? "1" : "") &&
                 aim_h5_h5_replace_str_scalar(g_selector, "basin_selection", basin_selection) &&
                 aim_h5_h5_replace_i32_arr(g_selector, "registry_marks", 1,
                                           (hsize_t[1]){5}, report->registry_marks) &&
                 aim_h5_h5_replace_i32_scalar(g_selector, "marks_met", report->marks_met) &&
                 aim_h5_h5_replace_i32_scalar(g_selector, "tier", report->tier) &&
                 aim_h5_h5_replace_i32_scalar(g_selector, "best_case_tier", report->best_case_tier) &&
                 aim_h5_h5_replace_i32_scalar(g_selector, "rho_alias_to_J0_space",
                                              report->rho_alias_to_J0_space) &&
                 aim_h5_h5_replace_i32_scalar(g_selector, "n_selected_basins",
                                              report->n_selected_basins) &&
                 aim_h5_h5_replace_i32_scalar(g_selector, "populate_integrals",
                                              report->populate_integrals);
            if (ok && report->n_selected_basins > 0) {
                hsize_t dim[1] = {(hsize_t)report->n_selected_basins};
                ok = options->selected_basins &&
                     aim_h5_h5_replace_i32_arr(g_selector, "selected_basins_1based", 1, dim,
                                               options->selected_basins);
            }
            if (ok && report->transform_id[0]) {
                hid_t g_topology = aim_h5_h5_group_open_opt(g_aim, "topology");
                int32_t n_cps = -1;
                int rank = 0;
                hsize_t dims[8] = {0};
                size_t n_rho = 0u;
                int topology_present = g_topology >= 0 &&
                    aim_h5_h5_get_i32_scalar(g_topology, "n_cps", &n_cps) && n_cps >= 0;
                double *rho = topology_present && n_cps > 0 ?
                    aim_h5_h5_read_f64_all(g_topology, "rho", &rank, dims, &n_rho) : NULL;
                if (!topology_present) {
                    ok = 0;
                } else if (n_cps > 0 && (!rho || rank != 1 || (size_t)dims[0] != n_rho ||
                                         n_rho != (size_t)n_cps)) {
                    ok = 0;
                } else if (n_rho > 0) {
                    double *descriptor = (double *)malloc(n_rho * sizeof(double));
                    if (!descriptor) {
                        rc = AIM_ERR_NOMEM;
                        ok = 0;
                    } else {
                        for (size_t i = 0; i < n_rho; ++i) {
                            if (!(rho[i] > -1.0) || !isfinite(rho[i])) {
                                ok = 0;
                                break;
                            }
                            descriptor[i] = log1p(rho[i]);
                            if (!isfinite(descriptor[i])) ok = 0;
                        }
                        hsize_t dim[1] = {(hsize_t)n_rho};
                        if (ok) {
                            ok = aim_h5_h5_replace_f64_arr(g_topology, "descriptor_value", 1, dim, descriptor) &&
                                 aim_h5_h5_replace_str_scalar(g_topology, "descriptor_id", report->descriptor_id) &&
                                 aim_h5_h5_replace_str_scalar(g_topology, "descriptor_transform", report->transform_id) &&
                                 aim_h5_h5_replace_str_scalar(g_topology, "descriptor_formula",
                                                               "ln(1 + rho[bohr^-3])") &&
                                 aim_h5_h5_replace_str_scalar(g_topology, "descriptor_units", "1");
                        }
                        free(descriptor);
                    }
                } else if (topology_present) {
                    ok = aim_h5_h5_replace_str_scalar(g_topology, "descriptor_id", report->descriptor_id) &&
                         aim_h5_h5_replace_str_scalar(g_topology, "descriptor_transform", report->transform_id) &&
                         aim_h5_h5_replace_str_scalar(g_topology, "descriptor_formula",
                                                       "ln(1 + rho[bohr^-3])") &&
                         aim_h5_h5_replace_str_scalar(g_topology, "descriptor_units", "1");
                }
                free(rho);
                if (g_topology >= 0) H5Gclose(g_topology);
            }
            H5Gclose(g_selector);
            if (!ok) {
                aim_h5_h5_delete_if_exists(g_aim, "selector");
                hid_t failed_topology = aim_h5_h5_group_open_opt(g_aim, "topology");
                if (failed_topology >= 0) {
                    aim_h5_h5_delete_if_exists(failed_topology, "descriptor_value");
                    aim_h5_h5_delete_if_exists(failed_topology, "descriptor_id");
                    aim_h5_h5_delete_if_exists(failed_topology, "descriptor_transform");
                    aim_h5_h5_delete_if_exists(failed_topology, "descriptor_formula");
                    aim_h5_h5_delete_if_exists(failed_topology, "descriptor_units");
                    H5Gclose(failed_topology);
                }
            }
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    return rc;
}

/* The wall-clock budget of the BIE stage of a project run (basin.max_seconds, basin.bie_auto_seconds; CONVENTIONS.md 4.15,
 * item 9): one deadline in the context that every basin field made during the stage reads. */
static double aim_h5_bie_budget_begin(aim_ctx *ctx, int32_t compute_bie, int32_t *from_default_out)
{
    const double seconds = aim_ctx_bie_budget_seconds(ctx, compute_bie == AIM_H5_BIE_AUTO, from_default_out);
    ctx->bie_budget_cut = 0;
    ctx->bie_deadline_ns = seconds > 0.0 ? aim_sym_now_ns() + (int64_t)(seconds * 1.0e9) : 0;
    return seconds;
}

/* A trace of the stage was answered unresolved because the deadline had passed: its BIE is not converged. A route that
 * ends after the deadline without a trace being cut (a flow-based integrator, or the last accumulation of a ray route) is
 * complete, and keeps its result. */
static int aim_h5_bie_budget_hit(const aim_ctx *ctx)
{
    return ctx->bie_deadline_ns > 0 && ctx->bie_budget_cut != 0;
}

static void aim_h5_bie_budget_reason(char *buf, size_t cap, double seconds, int32_t from_default)
{
    if (from_default)
        (void)snprintf(buf, cap, "bie_budget_spent: no BIE within %g s, the default of --bie auto (--max-seconds 0 or off removes it)",
                       seconds);
    else
        (void)snprintf(buf, cap, "bie_budget_spent: no BIE within --max-seconds %g", seconds);
}

static int32_t aim_h5_run_project_4c(
    aim_ctx *use_ctx, const char *h5_path, const aim_h5_project_options *opt,
    int32_t *n_cps_out, int32_t *n_atoms_out, const struct timespec *t0_total)
{
    const int32_t bie_partition_selection = aim_h5_bie_partition_selection(use_ctx);
    int32_t compute_bie = opt->compute_bie;
    const int explicit_field_partition = !opt->graph_only &&
        bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_PUNCTURED_MAXWELL_FIELD;
    const int automatic_field_candidate = !opt->graph_only &&
        bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_AUTO && compute_bie != AIM_H5_BIE_OFF;
    const int automatic_field_optional = automatic_field_candidate && compute_bie == AIM_H5_BIE_AUTO;
    int field_partition_requested = explicit_field_partition || automatic_field_candidate;
    const char *bie_status_result = !opt->graph_only && compute_bie == AIM_H5_BIE_OFF ? "not_requested" : NULL;
    const char *bie_status_reason = bie_status_result ? "bie_disabled" : NULL;
    if (!opt->graph_only && bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_PUNCTURED_MAXWELL_RAY)
        return AIM_ERR_UNSUPPORTED;
    if (!opt->graph_only && opt->n_selected_basins) return AIM_ERR_UNSUPPORTED;
    int32_t st = AIM_OK;
    aim_wfx_4c_density *d4 = aim_wfx_4c_density_load_project_state(h5_path, &st);
    if (!d4) return (st != AIM_OK) ? st : AIM_ERR_PARSE;
    if (aim_h5_4c_london_active(d4)) {
        const double bf[3] = {d4->em_bfield[0], d4->em_bfield[1], d4->em_bfield[2]};
        const int32_t refuse_rc = aim_h5_refuse_london_spinor(
            use_ctx, h5_path, opt, t0_total, aim_ctx_df_mode(use_ctx), opt->compute_bie, bf);
        aim_wfx_4c_density_destroy(d4);
        return refuse_rc;
    }
    int population_closure_ok = 0;
    int field_closure_ok = 0;

    aim_density_source src;
    memset(&src, 0, sizeof(src));
    if (aim_wfx_4c_density_as_source(d4, &src) != AIM_OK || src.n_centers <= 0) {
        aim_wfx_4c_density_destroy(d4);
        return AIM_ERR_PARSE;
    }

    /* one symmetry certificate for the run: installed on the context, every stage takes its group from it */
    const int32_t sym_mode_run = aim_sym_mode(use_ctx);
    const int64_t sym_cert0 = aim_sym_certificate_count(use_ctx);
    if (sym_mode_run != AIM_SYM_MODE_OFF) {
        aim_sym_state *sym4 = NULL;
        if (aim_sym_state_build_4c(use_ctx, d4, &sym4) == AIM_OK) aim_sym_state_install(use_ctx, sym4);
    }

    int32_t nat = src.n_centers;
    int32_t full_nat = (d4->n_atoms > 0) ? d4->n_atoms : nat;
    if (nat > (INT32_MAX - 256) / 64 || full_nat > INT32_MAX / 3 ||
        (!opt->graph_only && (size_t)(full_nat + 64) > SIZE_MAX / sizeof(double) / (size_t)(full_nat + 64))) {
        aim_wfx_4c_density_destroy(d4);
        return AIM_ERR_RANGE;
    }
    int32_t max_cps = 64 * nat + 256;
    if (aim_ctx_param_is_set_key(use_ctx, "cp.max_cps")) {
        int32_t pcap = (int32_t)aim_ctx_param_i64_or(use_ctx, "cp.max_cps", 0);
        if (pcap > 0) max_cps = pcap;
    }
    int32_t max_basins = full_nat + 64;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_4c_atom_bie *a4c = NULL;
    double *delta_ab = NULL;
    aim_atom_result *atoms = NULL;
    aim_basin_error *errs = NULL;
    if (!opt->graph_only) {
        a4c = calloc((size_t)max_basins, sizeof(*a4c));
        delta_ab = calloc((size_t)max_basins * (size_t)max_basins, sizeof(*delta_ab));
        atoms = calloc((size_t)max_basins, sizeof(*atoms));
        errs = calloc((size_t)max_basins, sizeof(*errs));
    }
    if (!cps || (!opt->graph_only && (!a4c || !delta_ab || !atoms || !errs))) {
        free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
        aim_wfx_4c_density_destroy(d4);
        return AIM_ERR_NOMEM;
    }

    int32_t st4_val = 0, sr4_val = 0, ssym4_val = 0;
    char sk4_buf[64] = {0};
    double n_elec_4c = 0.0, rdm_tr_4c = 0.0;
    (void)aim_wfx_4c_density_get_state(
        d4, &st4_val, sk4_buf, (int32_t)sizeof(sk4_buf), &sr4_val, &ssym4_val, &n_elec_4c, &rdm_tr_4c);
    const uint32_t source_op = d4->n_prim_s ? aim_wfx_4c_operator(d4->hamiltonian) : 0u;
    double field_native_host_terms[4] = {NAN, NAN, NAN, NAN};
    double field_native_aim_terms[4] = {NAN, NAN, NAN, NAN};
    double field_native_residual[4] = {NAN, NAN, NAN, NAN};
    int32_t field_native_status = 0;
    int32_t field_native_state_matches = -1;

    struct timespec tc0, tc1, ta0, ta1, tp0, tp1, tb0, tb1, t1;
    memset(&tc0, 0, sizeof(tc0)); memset(&tc1, 0, sizeof(tc1));
    memset(&ta0, 0, sizeof(ta0)); memset(&ta1, 0, sizeof(ta1));
    memset(&tp0, 0, sizeof(tp0)); memset(&tp1, 0, sizeof(tp1));
    memset(&tb0, 0, sizeof(tb0)); memset(&tb1, 0, sizeof(tb1));
    aim_cp_search_options cp_opt;
    memset(&cp_opt, 0, sizeof(cp_opt));
    cp_opt.box_margin = aim_ctx_param_is_set_key(use_ctx, "cp.box_margin")
        ? aim_ctx_param_f64_or(use_ctx, "cp.box_margin", 12.0)
        : aim_h5_cp_box_margin_from_alpha(aim_wfx_4c_density_min_alpha(d4));
    aim_multipole_approx_density_options mad_opt = {2, 0, 0.0, 0.0, 0.0};
    aim_cp_search_report cp_rep;
    aim_multipole_approx_density_report mad_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    memset(&mad_rep, 0, sizeof(mad_rep));

    const int32_t caller_has_df_opts = aim_ctx_has_df_options(use_ctx);
    const int32_t req_df_mode = aim_ctx_df_mode(use_ctx);
    const int32_t exp_df_mode = aim_ctx_df_mode_is_explicit(use_ctx);
    int32_t eff_df_mode = (!exp_df_mode && caller_has_df_opts) ? AIM_DF_MODE_POLISH : req_df_mode;
    aim_gaussian_df *gdf4 = NULL;
    aim_density_source df4_src;
    memset(&df4_src, 0, sizeof(df4_src));
    if (eff_df_mode == AIM_DF_MODE_POLISH || eff_df_mode == AIM_DF_MODE_ONLY) {
        if (!caller_has_df_opts) gdf4 = aim_h5_load_gaussian_df(h5_path, NULL);
        if (!gdf4) {
            aim_wfn *host_aux = aim_h5_try_load_host_aux_wfn(h5_path, full_nat, d4->atomic_Z, d4->atom_xyz);
            gdf4 = aim_gaussian_df_build_4c(use_ctx, d4, host_aux, NULL, NULL, NULL);
            aim_wfn_destroy(host_aux);
            if (gdf4) (void)aim_h5_write_gaussian_df(h5_path, gdf4);
        }
        if (gdf4) {
            (void)aim_gaussian_df_as_source(gdf4, &df4_src);
        } else if (eff_df_mode == AIM_DF_MODE_ONLY) {
            free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
            aim_wfx_4c_density_destroy(d4);
            return AIM_ERR_NOMEM;
        } else {
            eff_df_mode = AIM_DF_MODE_EXACT;
        }
    }
    aim_density_source active_src = (eff_df_mode == AIM_DF_MODE_ONLY && gdf4) ? df4_src : src;
    if (aim_ctx_param_is_set_key(use_ctx, "cp.rho_floor")) {
        cp_opt.rho_floor = aim_ctx_param_f64_or(use_ctx, "cp.rho_floor", 1e-10);
    } else if (eff_df_mode == AIM_DF_MODE_ONLY) {
        cp_opt.rho_floor = 1e-4;
    }
    const double opt_dc = (opt->density_cutoff > 0.0) ? opt->density_cutoff
        : (aim_ctx_param_is_set_key(use_ctx, "basin.density_cutoff")
            ? aim_ctx_param_f64_or(use_ctx, "basin.density_cutoff", 0.0) : 0.0);
    const double opt_pt = (opt->population_tolerance > 0.0) ? opt->population_tolerance
        : (aim_ctx_param_is_set_key(use_ctx, "basin.population_tolerance")
            ? aim_ctx_param_f64_or(use_ctx, "basin.population_tolerance", 0.0) : 0.0);
    const double eff_density_cutoff = (opt_dc > 0.0) ? opt_dc
        : ((eff_df_mode == AIM_DF_MODE_ONLY) ? 1e-4 : 1e-12);
    const double eff_population_tolerance = (opt_pt > 0.0) ? opt_pt
        : ((eff_df_mode == AIM_DF_MODE_ONLY) ? 5e-3 : ((n_elec_4c >= 50.0) ? 2e-3 : 1e-4));

    aim_ctx_set_progress_phase(use_ctx, 1, 4);
    aim_report_progress(use_ctx, "topology", 0.0, 0, 1,
        (eff_df_mode == AIM_DF_MODE_ONLY) ? "4c gaussian-DF CP search" : "4c multipole-guided CP search");
    aim_now_ts(&tc0);
    aim_multipole_approx_density *ap = NULL;
    int32_t rc_cp = AIM_OK;
    if (eff_df_mode == AIM_DF_MODE_ONLY) {
        rc_cp = aim_search_critical_points_source(use_ctx, &active_src, &cp_opt, max_cps, cps, &cp_rep);
        aim_h5_retry_diffuse_cp_search(
            use_ctx, &active_src, NULL, NULL, n_elec_4c, max_cps, cps, &cp_opt, &cp_rep, NULL, &rc_cp);
    } else if (eff_df_mode == AIM_DF_MODE_POLISH && gdf4) {
        double *df_seeds = NULL;
        int32_t n_df_seeds = 0;
        (void)aim_h5_collect_df_seeds(use_ctx, gdf4, &cp_opt, max_cps, &df_seeds, &n_df_seeds);
        aim_density_source seeded_src = active_src;
        seeded_src.extra_seed_xyz = df_seeds;
        seeded_src.n_extra_seeds = n_df_seeds;
        rc_cp = aim_search_critical_points_source(use_ctx, &seeded_src, &cp_opt, max_cps, cps, &cp_rep);
        aim_h5_retry_diffuse_cp_search(
            use_ctx, &active_src, NULL, &mad_opt, n_elec_4c, max_cps, cps, &cp_opt, &cp_rep, &mad_rep, &rc_cp);
        free(df_seeds);
    } else {
        const double pre_floor = cp_opt.rho_floor;
        const double pre_margin = cp_opt.box_margin;
        rc_cp = aim_mad_search_source_retain(
            use_ctx, &active_src, &cp_opt, &mad_opt, max_cps, cps, &cp_rep, &mad_rep, &ap);
        aim_h5_retry_diffuse_cp_search(
            use_ctx, &active_src, NULL, &mad_opt, n_elec_4c, max_cps, cps, &cp_opt, &cp_rep, &mad_rep, &rc_cp);
        if (ap && (cp_opt.rho_floor != pre_floor || cp_opt.box_margin != pre_margin)) {
            aim_multipole_approx_density_destroy(ap);
            ap = NULL;
            mad_opt.rho_floor = cp_opt.rho_floor;
            mad_opt.box_margin = cp_opt.box_margin;
        }
    }
    aim_h5_resolve_spherical_shell_morse_bott(&active_src, NULL, cps, &cp_rep, &rc_cp);
    (void)aim_h5_resolve_disconnected_components(&active_src, NULL, cps, &cp_rep, &rc_cp);
    aim_now_ts(&tc1);
    aim_report_progress(use_ctx, "topology", 1.0, 1, 1, NULL);
    if (rc_cp != AIM_OK && rc_cp != AIM_ERR_CONVERGE && rc_cp != AIM_ERR_RANGE) {
        free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
        if (ap) aim_multipole_approx_density_destroy(ap);
        aim_gaussian_df_destroy(gdf4);
        aim_wfx_4c_density_destroy(d4);
        return rc_cp;
    }

    int32_t rc = aim_h5_write_topology(h5_path, cp_rep.n_written, cps, &cp_rep);
    if (rc == AIM_OK && n_cps_out) *n_cps_out = cp_rep.n_written;
    if (rc != AIM_OK) {
        free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
        if (ap) aim_multipole_approx_density_destroy(ap);
        aim_gaussian_df_destroy(gdf4);
        aim_wfx_4c_density_destroy(d4);
        return rc;
    }

    aim_ctx_set_progress_phase(use_ctx, 2, 4);
    aim_report_progress(use_ctx, "approx", 0.0, 0, 2, "multipole surrogate & persistence");
    aim_now_ts(&ta0);
    int32_t dummy_st = AIM_OK;
    if (!ap && eff_df_mode != AIM_DF_MODE_ONLY) {
        ap = aim_multipole_approx_density_build_source(use_ctx, &active_src, &mad_opt, &dummy_st);
    }
    if (ap || eff_df_mode == AIM_DF_MODE_ONLY) {
        if (ap) rc = aim_h5_write_approx_density(h5_path, ap, &mad_rep, cp_rep.n_written, cps);
        aim_report_progress(use_ctx, "approx", 0.5, 1, 2, "persistence superbasins");
        int32_t max_pk = 32 * nat + 64;
        aim_persistence_peak *pks = (aim_persistence_peak *)calloc((size_t)max_pk, sizeof(aim_persistence_peak));
        aim_persistence_report prep;
        memset(&prep, 0, sizeof(prep));
        if (!pks && rc == AIM_OK) rc = AIM_ERR_NOMEM;
        if (pks && rc == AIM_OK) {
            double n_elec_pers = n_elec_4c;
            aim_density_source ap_src;
            const aim_density_source *pers_src = &active_src;
            if (ap && n_elec_pers >= 50.0 && aim_multipole_approx_density_as_source(ap, &ap_src) == AIM_OK) {
                ap_src.n_centers = active_src.n_centers;
                ap_src.center_xyz = active_src.center_xyz;
                pers_src = &ap_src;
            }
            int32_t rc_p = aim_persistence_superbasins(
                use_ctx, pers_src, ap, NULL, NULL, cp_rep.n_written, cps, 0.0, 0.0, max_pk, pks, &prep);
            if (rc_p == AIM_OK || rc_p == AIM_ERR_CONVERGE) {
                rc = aim_h5_write_persistence_tree(h5_path, prep.n_peaks, pks, &prep);
            }
        }
        free(pks);
    }
    aim_now_ts(&ta1);
    aim_report_progress(use_ctx, "approx", 1.0, 2, 2, NULL);

    aim_ctx_set_progress_phase(use_ctx, 3, 4);
    aim_report_progress(use_ctx, "paths", 0.0, 0, 1, "tracing bond & ring paths");
    aim_now_ts(&tp0);
    if (rc == AIM_OK) rc = aim_h5_trace_source_paths_and_write(use_ctx, h5_path, &active_src, nat, active_src.center_xyz, cp_rep.n_written, cps);
    int32_t ias_status = AIM_OK;
    const int32_t store_ias = aim_ctx_param_is_set_key(use_ctx, "ias.store")
        ? (aim_ctx_param_i64_or(use_ctx, "ias.store", 1) != 0) : (opt->store_cartesian_ias != 0);
    if (rc == AIM_OK && store_ias) {
        ias_status = aim_h5_write_ias_rays(use_ctx, h5_path, &active_src);
        if (ias_status != AIM_ERR_CONVERGE) rc = ias_status;
    }
    aim_now_ts(&tp1);
    aim_report_progress(use_ctx, "paths", 1.0, 1, 1, NULL);

    if (rc != AIM_OK || opt->graph_only) {
        int32_t graph_status = (rc_cp != AIM_OK) ? rc_cp : ias_status;
        if (rc == AIM_OK) {
            rc = aim_h5_write_symmetry(h5_path, aim_sym_state_installed(use_ctx), sym_mode_run,
                                       aim_sym_certificate_count(use_ctx) - sym_cert0);
        }
        if (rc == AIM_OK) {
            rc = aim_h5_write_project_status(use_ctx, h5_path,
                graph_status == AIM_OK ? "graph_completed" : "graph_completed_with_warning",
                t0_total, opt, eff_df_mode, eff_density_cutoff, eff_population_tolerance);
        }
        free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
        if (ap) aim_multipole_approx_density_destroy(ap);
        aim_gaussian_df_destroy(gdf4);
        aim_wfx_4c_density_destroy(d4);
        return rc != AIM_OK ? rc : graph_status;
    }

    {
        int refused = 0;
        const int32_t refuse_rc = aim_h5_refuse_without_attractor(
            use_ctx, h5_path, &cp_rep, n_elec_4c, t0_total, opt, eff_df_mode,
            eff_density_cutoff, eff_population_tolerance, &refused);
        if (refuse_rc != AIM_OK || refused) {
            free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
            if (ap) aim_multipole_approx_density_destroy(ap);
            aim_gaussian_df_destroy(gdf4);
            aim_wfx_4c_density_destroy(d4);
            return refuse_rc != AIM_OK ? refuse_rc : AIM_ERR_UNSUPPORTED;
        }
    }

    int field_one_candidate = 0, field_mirror_candidate = 0;
    aim_h5_4c_field_references field_refs;
    memset(&field_refs, 0, sizeof(field_refs));
    int32_t gate_rc = AIM_ERR_UNSUPPORTED;
    char field_reference_reason[768]; /* the sentence and an error detail of 511 characters */
    field_reference_reason[0] = '\0';
    if (field_partition_requested) {
        field_one_candidate = rc_cp == AIM_OK && nat == 1 && full_nat == 1 && d4->real_n_atoms == 1 &&
            cp_rep.n_written == 1 && cp_rep.n_found == 1 && cp_rep.euler == 1 && cp_rep.n_degenerate == 0 &&
            cp_rep.counts_nbrc[0] == 1 && cp_rep.counts_nbrc[1] == 0 && cp_rep.counts_nbrc[2] == 0 &&
            cp_rep.counts_nbrc[3] == 0 && cps[0].type == AIM_CP_ATTRACTOR;
        field_mirror_candidate = rc_cp == AIM_OK && nat == 2 && full_nat == 2 && d4->real_n_atoms == 2 &&
            cp_rep.n_written == 3 && cp_rep.n_found == 3 && cp_rep.euler == 1 && cp_rep.status_flags == 0 &&
            cp_rep.counts_nbrc[0] == 2 && cp_rep.counts_nbrc[1] == 1 && sym_mode_run == AIM_SYM_MODE_AUTO &&
            source_op == AIM_4C_BIE_BREIT && d4->n_active_spinors == 2 && d4->n_prims <= 48;
        const int has_supported_pair = eff_df_mode != AIM_DF_MODE_ONLY &&
                                       aim_4c_field_pair_density_supported(d4);
        const int state_source_valid = st4_val >= 0 && sk4_buf[0] != '\0' && isfinite(n_elec_4c) &&
                                       isfinite(rdm_tr_4c) && fabs(n_elec_4c - rdm_tr_4c) <= 1e-6;
        const int supported_operator = source_op == AIM_4C_BIE_COULOMB ||
                                       source_op == AIM_4C_BIE_GAUNT || source_op == AIM_4C_BIE_BREIT;
        const char *code = NULL;
        const char *reason = NULL;
        const int topology_unresolved = rc_cp != AIM_OK;
        if (topology_unresolved) {
            code = "field_topology_unresolved";
            reason = "critical-point search did not establish topology required by punctured_maxwell_field";
        } else if (opt_dc > 0.0) {
            code = "field_density_cutoff_unsupported";
            reason = "punctured_maxwell_field does not accept an explicit density cutoff";
        } else if (aim_h5_declares_x2c_operator(h5_path, d4)) {
            /* The state of an X2C one-electron operator is no four-component state: there is no J^0 of the Dirac
             * operator to partition, whatever the variant (CONVENTIONS.md 4.11.15), so the refusal names the operator
             * and not a missing pair density that a four-component state would have. */
            code = "x2c_operator_not_partitionable";
            reason = "the one-electron operator of this state is an X2C operator: its picture change is not undone, and no Dirac "
                     "four-current of the operator exists to partition";
        } else if (!has_supported_pair) {
            code = "field_pair_density_unsupported";
            reason = "punctured_maxwell_field requires the exact pair density of the selected state: the determinant pair density of its spinor 1-RDM, plus a loaded exact active 2-RDM cumulant when the state has one; unavailable, approximated or inconsistent pair data are refused";
            aim_ks_xc_definition ks_definition;
            if (d4->pair_unavailable && aim_h5_read_xc_definition(h5_path, &ks_definition) == AIM_OK) {
                /* a Kohn-Sham state of spinors: its host gave a functional definition, and the model of CONVENTIONS.md
                 * 4.11.14 is a collinear one-component model; the refusal names the state, not the pair density */
                code = "ks_noncollinear_spinor_functional_unsupported";
                reason = "a two- or four-component Kohn-Sham state has no collinear semilocal model that aim partitions";
            }
        } else if (!state_source_valid) {
            code = "field_selected_state_unresolved";
            reason = "punctured_maxwell_field requires a selected WFX state ordinal, density kind, and matching finite RDM trace";
        } else if (!supported_operator) {
            code = "field_operator_unresolved";
            reason = "punctured_maxwell_field requires a recognized 4C-DC, 4C-DCG, or fully supported 4C-DCB operator";
        }
        if (!reason) {
            /* Before the native scope, which runs the same contraction and would otherwise report
             * a size refusal as an operator-scope failure. */
            const int32_t refs_rc = aim_h5_4c_field_references_evaluate(
                use_ctx, d4, &field_refs, &code, field_reference_reason, sizeof(field_reference_reason));
            if (refs_rc != AIM_OK) {
                reason = field_reference_reason;
                if (refs_rc != AIM_ERR_UNSUPPORTED) gate_rc = refs_rc;
            }
        }
        if (!reason && rdm_tr_4c > 1.0 + 1e-8) {
            const int32_t native_rc = aim_h5_4c_field_native_scope(
                use_ctx, d4, source_op, field_native_host_terms, field_native_aim_terms, field_native_residual);
            if (native_rc != AIM_OK) {
                code = native_rc == AIM_ERR_CONVERGE ? "field_native_terms_mismatch" :
                       (source_op == AIM_4C_BIE_BREIT ? "field_dcb_operator_not_state_bound"
                                                      : "field_operator_scope_or_state_unresolved");
                reason = native_rc == AIM_ERR_CONVERGE
                    ? "punctured_maxwell_field native host terms differ from the independently contracted AIM terms by more than 1e-6 Ha"
                    : source_op == AIM_4C_BIE_BREIT
                    ? "punctured_maxwell_field requires state-bound full LL+LS+SS DCB terms with no small-small model or approximation"
                    : "punctured_maxwell_field requires state-bound full LL+LS+SS operator terms with no approximation";
            } else {
                field_native_status = 1;
                field_native_state_matches = 1;
            }
        }
        if (reason) {
            aim_error_detail_set("%s", reason);
            const int native_terms_mismatch = strcmp(code, "field_native_terms_mismatch") == 0;
            if (automatic_field_optional && !native_terms_mismatch && gate_rc == AIM_ERR_UNSUPPORTED) {
                field_partition_requested = 0;
                compute_bie = AIM_H5_BIE_OFF;
                bie_status_result = topology_unresolved ? "convergence_unresolved" : "unavailable";
                bie_status_reason = topology_unresolved ? "field_topology_unresolved" : code;
            } else {
                const char *status = topology_unresolved ? "convergence_unresolved" : "unsupported";
                const char *status_reason = topology_unresolved ? "field_topology_unresolved" : code;
                const int32_t status_rc = aim_h5_write_bie_status(h5_path, status, status_reason);
                const int32_t refuse_rc = aim_h5_refuse_partition(
                    use_ctx, h5_path, code, reason, t0_total, opt, eff_df_mode,
                    eff_density_cutoff, eff_population_tolerance);
                free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
                if (ap) aim_multipole_approx_density_destroy(ap);
                aim_gaussian_df_destroy(gdf4);
                aim_wfx_4c_density_destroy(d4);
                if (status_rc != AIM_OK) return status_rc;
                if (native_terms_mismatch) return refuse_rc == AIM_OK ? AIM_ERR_UNSUPPORTED : refuse_rc;
                if (topology_unresolved && rc_cp == AIM_ERR_CONVERGE)
                    return refuse_rc == AIM_OK ? AIM_ERR_CONVERGE : refuse_rc;
                return refuse_rc == AIM_OK ? gate_rc : refuse_rc;
            }
        }
    }

    aim_ctx_set_progress_phase(use_ctx, 4, 4);
    aim_report_progress(use_ctx, "basins", 0.0, 0, full_nat, "starting 4c basin/BIE integration");
    aim_now_ts(&tb0);
    aim_basin_flow_options fo;
    memset(&fo, 0, sizeof(fo));
    fo.density_cutoff = eff_density_cutoff;
    fo.flow_step_tolerance = 0.0;
    fo.population_tolerance = eff_population_tolerance;
    fo.max_angular_patches = aim_h5_scaled_count(n_elec_4c >= 50.0 ? 512 : 1024, opt->scale_factor, 32, 4096);
    fo.max_radial_panels = aim_h5_scaled_count(2048, opt->scale_factor, 7, 8192);

    aim_4c_bie_report rep4c;
    memset(&rep4c, 0, sizeof(rep4c));
    aim_4c_allspace_field_result field_result;
    memset(&field_result, 0, sizeof(field_result));
    aim_4c_regional_field_result regional_result = {0};
    aim_h5_4c_field_diagnostics field_diag;
    memset(&field_diag, 0, sizeof(field_diag));
    double field_energy_selected = NAN;
    int32_t rc_bas = AIM_OK;
    if (eff_df_mode == AIM_DF_MODE_ONLY && compute_bie == AIM_H5_BIE_AUTO) {
        compute_bie = AIM_H5_BIE_OFF;
    }
    if (eff_df_mode == AIM_DF_MODE_ONLY && compute_bie == AIM_H5_BIE_ON) {
        free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
        if (ap) aim_multipole_approx_density_destroy(ap);
        aim_gaussian_df_destroy(gdf4);
        aim_wfx_4c_density_destroy(d4);
        return AIM_ERR_UNSUPPORTED;
    }

    int32_t bie4_budget_default = 0;
    char bie4_budget_reason[160] = {0};
    const double bie4_budget_s = compute_bie != AIM_H5_BIE_OFF
        ? aim_h5_bie_budget_begin(use_ctx, compute_bie, &bie4_budget_default) : 0.0;
    if (compute_bie != AIM_H5_BIE_OFF) {
        const int32_t saved_has_guide4 = use_ctx->has_guide;
        const aim_density_source saved_guide4 = use_ctx->guide;
        aim_density_source ap_gsrc4;
        if (!saved_has_guide4 && ap && nat > 1 && d4->n_prims >= 64 &&
            aim_multipole_approx_density_as_source(ap, &ap_gsrc4) == AIM_OK) {
            use_ctx->guide = ap_gsrc4;
            use_ctx->has_guide = 1;
        }
        for (int32_t k = 0; k < max_basins; ++k) a4c[k].atom_index = -2;
        uint32_t bie_flags = AIM_4C_BIE_COULOMB | AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT | AIM_4C_BIE_AOM;
        int32_t sym_4c = (opt && opt->force_c1_symmetry) ? AIM_SYM_C1 : AIM_SYM_MAXIMAL;
        aim_4c_bie_options iopt = {bie_flags, 0, sym_4c, NULL, &cp_opt, &fo};
        rc_bas = field_partition_requested ? AIM_OK :
            (source_op ? aim_wfx_4c_bie_basin_errors(use_ctx, d4, &iopt, max_basins,
                                                     a4c, delta_ab, &rep4c, errs)
                       : AIM_ERR_UNSUPPORTED);
        if (field_partition_requested) {
            int32_t field_rc = AIM_ERR_UNSUPPORTED;
            if (field_one_candidate)
                field_rc = aim_wfx_4c_bie_allspace_field(d4, &field_result);
            else if (field_mirror_candidate)
                field_rc = aim_wfx_4c_bie_mirror_field(use_ctx, d4, cps, &cp_rep, &field_result);
            if (field_rc == AIM_ERR_UNSUPPORTED) {
                const double per_region_N = aim_basin_effective_population_tolerance(use_ctx, eff_population_tolerance);
                const double per_region_E = aim_ctx_param_f64_or(use_ctx, "basin.energy_tol", 3e-3);
                const int64_t max_rays = aim_ctx_param_i64_or(use_ctx, "basin.max_rays", 400000);
                field_rc = aim_wfx_4c_bie_regional_field(use_ctx, d4, cps, &cp_rep, source_op,
                    per_region_N * cp_rep.counts_nbrc[0], per_region_E * cp_rep.counts_nbrc[0],
                    max_rays, &regional_result);
                if (field_rc == AIM_OK) field_result = regional_result.aggregate;
            }
            if (field_rc == AIM_OK) {
                field_rc = aim_h5_4c_field_prepare(use_ctx, d4, source_op, &field_result, regional_result.regions,
                                                   &field_refs,
                                                   field_native_host_terms, field_native_aim_terms,
                                                   field_native_residual, field_native_status,
                                                   field_native_state_matches, &field_diag,
                                                   &field_energy_selected);
            }
            if (field_rc != AIM_OK) {
                const int32_t result_rc = field_rc;
                const int budget_hit = field_rc == AIM_ERR_CONVERGE && aim_h5_bie_budget_hit(use_ctx);
                const char *code = result_rc == AIM_ERR_CONVERGE ? "field_reference_closure_failed" :
                                   "field_integration_unavailable";
                const char *reason = result_rc == AIM_ERR_CONVERGE
                    ? "punctured_maxwell_field did not establish converged regional ownership, quadrature and independent molecular closure"
                    : "punctured_maxwell_field could not evaluate the selected operator and state with its supported field kernels";
                char detailed_reason[1024];
                const char *detail = aim_last_error_detail();
                if (result_rc == AIM_ERR_CONVERGE && detail && detail[0] != '\0') {
                    (void)snprintf(detailed_reason, sizeof(detailed_reason), "%s: %s", reason, detail);
                    reason = detailed_reason;
                }
                aim_error_detail_set("%s", reason);
                if (automatic_field_optional && (field_rc == AIM_ERR_UNSUPPORTED || budget_hit)) {
                    /* a field that the kernels cannot evaluate, or a stage that spent its budget: the populations stay and the
                     * BIE is unavailable, with the reason */
                    field_partition_requested = 0;
                    rc_bas = AIM_ERR_UNSUPPORTED;
                    bie_status_result = "unavailable";
                    if (budget_hit) {
                        aim_h5_bie_budget_reason(bie4_budget_reason, sizeof(bie4_budget_reason), bie4_budget_s,
                                                 bie4_budget_default);
                        bie_status_reason = bie4_budget_reason;
                    } else {
                        bie_status_reason = code;
                    }
                } else {
                    use_ctx->has_guide = saved_has_guide4;
                    use_ctx->guide = saved_guide4;
                    const char *status = field_rc == AIM_ERR_CONVERGE
                        ? "convergence_unresolved" : "unsupported";
                    const int32_t status_rc = aim_h5_write_bie_status(
                        h5_path, status, code);
                    const int32_t refuse_rc = aim_h5_refuse_partition(
                        use_ctx, h5_path, code, reason, t0_total, opt, eff_df_mode,
                        eff_density_cutoff, eff_population_tolerance);
                    if (status_rc != AIM_OK) rc = status_rc;
                    else if (refuse_rc != AIM_OK) rc = refuse_rc;
                    else rc = result_rc;
                    goto cleanup_4c;
                }
            }
            if (field_partition_requested) {
                field_closure_ok = field_diag.closure_verified != 0;
                rc_bas = AIM_OK;
            }
        }
        use_ctx->has_guide = saved_has_guide4;
        use_ctx->guide = saved_guide4;
        use_ctx->bie_deadline_ns = 0;
        aim_now_ts(&tb1);
        if (field_partition_requested || rc_bas == AIM_OK ||
            (rc_bas == AIM_ERR_CONVERGE && rep4c.n_atoms == full_nat)) {
            int32_t n_out = field_partition_requested ? field_result.n_regions : full_nat;
            if (!field_partition_requested) {
                for (int32_t k = full_nat; k < max_basins; ++k) {
                    if (a4c[k].atom_index == -1) ++n_out;
                    else break;
                }
            }
            double *e_intra = (double *)malloc((size_t)n_out * sizeof(double));
            if (!e_intra) { rc = AIM_ERR_NOMEM; goto cleanup_4c; }
            for (int32_t a = 0; a < n_out; ++a) {
                if (field_partition_requested && regional_result.regions) {
                    e_intra[a] = regional_result.atoms[a].E_BIE;
                    continue;
                }
                double energy = field_energy_selected;
                if (field_partition_requested) {
                    atoms[a].atom_index = a;
                    atoms[a].nuclear_charge = d4->atomic_Z[a];
                    memcpy(atoms[a].center, &d4->atom_xyz[3 * (size_t)a], sizeof(atoms[a].center));
                    if (field_result.n_regions == 2) {
                        const aim_h5_4c_field_region *row = &field_result.region[a];
                        atoms[a].N = row->value[AIM_4C_ALLSPACE_N];
                        memcpy(atoms[a].dipole, row->dipole, sizeof(atoms[a].dipole));
                        energy = row->E_BIE;
                    } else {
                        atoms[a].N = field_result.value[AIM_4C_ALLSPACE_N];
                        for (int32_t k = 0; k < 3; ++k)
                            atoms[a].dipole[k] = field_diag.reference_dipole[k] + atoms[a].N * atoms[a].center[k];
                    }
                    atoms[a].q = atoms[a].nuclear_charge - atoms[a].N;
                    atoms[a].volume = NAN;
                    /* The signed Dirac channel is recorded only in the named field result. */
                    atoms[a].G = NAN;
                    atoms[a].K = NAN;
                    atoms[a].L = NAN;
                    atoms[a].lambda_loc = NAN;
                } else {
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
                    energy = a4c[a].E_coulomb;
                    if (source_op == AIM_4C_BIE_GAUNT) energy = a4c[a].E_dcg;
                    if (source_op == AIM_4C_BIE_BREIT) energy = a4c[a].E_dcb;
                    /* The primary basin energy partitions the operator the host SCF used. */
                    if (rep4c.native_status == 1) energy = a4c[a].E_native;
                    atoms[a].lambda_loc = a4c[a].lambda_loc;
                }
                atoms[a].V_BIE = field_partition_requested && field_result.n_regions == 2
                    ? field_result.region[a].V_BIE
                    : energy - (field_partition_requested ? field_result.value[AIM_4C_ALLSPACE_T_DIRAC_SIGNED]
                                                          : a4c[a].T_dirac);
                atoms[a].reserved_energy = NAN;
                atoms[a].E_BIE = energy;
                atoms[a].dV_surf = 0.0;
                if (!field_partition_requested) atoms[a].host_basin = a4c[a].host_basin;
                e_intra[a] = energy;
            }
            const aim_atom_result *write_atoms = field_partition_requested && regional_result.regions
                ? regional_result.atoms : atoms;
            const aim_basin_error *write_errors = field_partition_requested
                ? regional_result.errors : errs;
            rc = aim_h5_write_basins(h5_path, n_out, write_atoms, write_errors, 1);
            if (rc == AIM_OK && n_atoms_out) *n_atoms_out = n_out;
            if (rc == AIM_OK) {
                aim_h5_bie_data bie4;
                memset(&bie4, 0, sizeof(bie4));
                bie4.n_atoms = n_out;
                bie4.is_four_component = 1;
                bie4.e_intra = e_intra;
                bie4.atoms_4c = field_partition_requested ? NULL : a4c;
                bie4.report_4c = field_partition_requested ? NULL : &rep4c;
                rc = aim_h5_write_bie(h5_path, &bie4);
                const char *partition = field_partition_requested ? AIM_BIE_PARTITION_PUNCTURED_MAXWELL_FIELD
                                                                  : AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM;
                if (rc == AIM_OK) rc = aim_h5_write_bie_partition(h5_path, partition);
                if (rc == AIM_OK && field_partition_requested)
                    rc = aim_h5_write_4c_field_bie(h5_path, &field_result, &field_diag,
                        regional_result.regions, regional_result.n_rows);
                if (rc == AIM_OK && !field_partition_requested) {
                    const char *operator_name = source_op == AIM_4C_BIE_COULOMB ? "4C-DC" :
                                                source_op == AIM_4C_BIE_GAUNT ? "4C-DCG" : "4C-DCB";
                    rc = aim_h5_write_4c_extra_bie(h5_path, n_out, delta_ab, &rep4c, operator_name);
                }
                if (rc == AIM_OK && !field_partition_requested)
                    rc = aim_h5_write_4c_native_bie(h5_path, n_out, a4c, &rep4c, d4);
                if (rc == AIM_OK && d4) {
                    double e_ext = 0.0;
                    int32_t n_ext = 0;
                    if (aim_wfx_4c_density_external_charge_self_energy(d4, &e_ext, &n_ext) == AIM_OK && n_ext > 0) {
                        rc = aim_h5_write_external_charge_self_energy(h5_path, e_ext, n_ext);
                    }
                }
            }
            free(e_intra);
        } else if (rc_bas == AIM_ERR_UNSUPPORTED && compute_bie == AIM_H5_BIE_AUTO) {
            compute_bie = AIM_H5_BIE_OFF;
        } else {
            rc = rc_bas;
        }
    }

    if (compute_bie == AIM_H5_BIE_OFF) {
        for (int32_t a = 0; a < full_nat; ++a) {
            atoms[a].atom_index = a;
            atoms[a].nuclear_charge = d4->atomic_Z ? d4->atomic_Z[a] : NAN;
            if (d4->atom_xyz) memcpy(atoms[a].center, &d4->atom_xyz[3 * a], sizeof(atoms[a].center));
            atoms[a].q = d4->atomic_Z ? d4->atomic_Z[a] : NAN;
            atoms[a].volume = NAN;
            if (d4->n_prim_s == 0) {
                atoms[a].G = NAN;
                atoms[a].K = NAN;
                atoms[a].L = NAN;
            }
            atoms[a].V_BIE = NAN;
            atoms[a].reserved_energy = NAN;
            atoms[a].E_BIE = NAN;
            atoms[a].lambda_loc = NAN;
        }
        if (n_elec_4c <= 1e-14) {
            aim_now_ts(&tb1);
            rep4c.n_atoms = full_nat;
            rc_bas = AIM_OK;
            rc = aim_h5_write_basins(h5_path, full_nat, atoms, errs, 0);
            if (rc == AIM_OK && n_atoms_out) *n_atoms_out = full_nat;
        } else if (eff_df_mode != AIM_DF_MODE_ONLY && nat == 1 && rc_cp == AIM_OK &&
                   cp_rep.n_written == 1 && cp_rep.counts_nbrc[0] == 1 &&
                   aim_flow_center_for_attractor(&src, cps[0].xyz) == 0) {
            double ref_N = 0.0, ref_T = 0.0, ref_Vne = 0.0, ref_dip[3] = {0.0, 0.0, 0.0};
            rc_bas = aim_4c_mol_ref_1e(use_ctx, d4, &ref_N, &ref_T, &ref_Vne, ref_dip);
            aim_now_ts(&tb1);
            if (rc_bas == AIM_OK) {
                int32_t dst = d4->real_atom_map ? d4->real_atom_map[0] : 0;
                atoms[dst].N = ref_N;
                atoms[dst].q = atoms[dst].nuclear_charge - ref_N;
                for (int32_t k = 0; k < 3; ++k) atoms[dst].dipole[k] = ref_dip[k] + ref_N * atoms[dst].center[k];
                atoms[dst].G = d4->n_prim_s > 0 ? ref_T : NAN;
                atoms[dst].K = atoms[dst].G;
                atoms[dst].L = d4->n_prim_s > 0 ? 0.0 : NAN;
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
            if (!fb) { rc = AIM_ERR_NOMEM; goto cleanup_4c; }
            aim_density_basins_report frep;
            memset(&frep, 0, sizeof(frep));
            aim_kinetic_eval_fn saved_kin = use_ctx->kinetic_eval;
            void *saved_kin_user = use_ctx->kinetic_user;
            aim_int saved_kin_scratch = use_ctx->kinetic_n_scratch;
            int32_t saved_has_guide = use_ctx->has_guide;
            aim_density_source saved_guide = use_ctx->guide;
            aim_kinetic_eval_fn keval = NULL;
            aim_int kscratch = 0;
            if (eff_df_mode == AIM_DF_MODE_ONLY && gdf4) {
                if (aim_gaussian_df_kinetic_n_scratch(gdf4, &kscratch) == AIM_OK) {
                    keval = aim_gaussian_df_kinetic_eval;
                }
            } else if (d4->n_prim_s > 0) {
                rc = aim_wfx_4c_density_as_kinetic_source(d4, &keval, &kscratch);
                if (rc != AIM_OK) { free(fb); goto cleanup_4c; }
            }
            use_ctx->kinetic_eval = keval;
            use_ctx->kinetic_user = (eff_df_mode == AIM_DF_MODE_ONLY && gdf4) ? (void *)gdf4 : (keval ? (void *)d4 : NULL);
            use_ctx->kinetic_n_scratch = kscratch;
            aim_density_source ap_gsrc;
            if (!saved_has_guide && eff_df_mode == AIM_DF_MODE_POLISH && gdf4 && nat > 1) {
                use_ctx->guide = df4_src;
                use_ctx->has_guide = 1;
            } else if (!saved_has_guide && ap && nat > 1 && d4->n_prims >= 256 &&
                       aim_multipole_approx_density_as_source(ap, &ap_gsrc) == AIM_OK) {
                use_ctx->guide = ap_gsrc;
                use_ctx->has_guide = 1;
            }
            rc_bas = aim_integrate_density_basins_flow_source_scaled(
                use_ctx, &active_src, &cp_opt, &fo, max_fb, fb, &frep, opt->scale_factor);
            use_ctx->kinetic_eval = saved_kin;
            use_ctx->kinetic_user = saved_kin_user;
            use_ctx->kinetic_n_scratch = saved_kin_scratch;
            use_ctx->has_guide = saved_has_guide;
            use_ctx->guide = saved_guide;
            aim_now_ts(&tb1);
            if (frep.n_basins < 0 || frep.n_basins > max_fb) rc_bas = AIM_ERR_RANGE;

            rep4c.n_atoms = full_nat;
            rep4c.n_basins = frep.n_basins;
            rep4c.n_unconverged_basins = frep.n_unconverged_basins;
            rep4c.sum_N = frep.sum_N;
            rep4c.closure_residual_N = frep.sum_N - n_elec_4c;

            if (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE) {
                uint8_t *atom_used = (uint8_t *)calloc((size_t)(full_nat > 0 ? full_nat : 1), sizeof(uint8_t));
                if (!atom_used) { free(fb); rc = AIM_ERR_NOMEM; goto cleanup_4c; }
                int32_t n_nna = 0;
                for (int32_t k = 0; k < frep.n_basins; ++k) {
                    int32_t r = fb[k].atom_index;
                    int32_t dst = (r >= 0 && r < nat && d4->real_atom_map) ? d4->real_atom_map[r] : -1;
                    if (dst < 0 || dst >= full_nat || atom_used[dst]) ++n_nna;
                    else atom_used[dst] = 1;
                }
                memset(atom_used, 0, (size_t)(full_nat > 0 ? full_nat : 1) * sizeof(uint8_t));
                if (n_nna > max_basins - full_nat) {
                    free(atom_used); free(fb); rc = AIM_ERR_RANGE; goto cleanup_4c;
                }
                int32_t n_out = full_nat + n_nna;
                int32_t nna_pos = full_nat;
                int32_t *slot_of = (int32_t *)calloc((size_t)(frep.n_basins > 0 ? frep.n_basins : 1), sizeof(int32_t));
                if (!slot_of) { free(atom_used); free(fb); rc = AIM_ERR_NOMEM; goto cleanup_4c; }
                for (int32_t k = 0; k < frep.n_basins; ++k) {
                    int32_t r = fb[k].atom_index;
                    int32_t orig_dst = (r >= 0 && r < nat && d4->real_atom_map) ? d4->real_atom_map[r] : -1;
                    int32_t dst = orig_dst;
                    int is_nuc = (orig_dst >= 0 && orig_dst < full_nat && !atom_used[orig_dst]);
                    if (is_nuc) atom_used[orig_dst] = 1;
                    else dst = nna_pos++;
                    slot_of[k] = dst;
                    atoms[dst].atom_index = is_nuc ? dst : -1;
                    atoms[dst].nuclear_charge = (is_nuc && d4->atomic_Z) ? d4->atomic_Z[dst] : 0.0;
                    if (!is_nuc) {
                        memcpy(atoms[dst].center, fb[k].moment_origin_xyz, sizeof(atoms[dst].center));
                    }
                    atoms[dst].N = fb[k].N;
                    atoms[dst].q = atoms[dst].nuclear_charge - fb[k].N;
                    memcpy(atoms[dst].dipole, fb[k].dipole, sizeof(atoms[dst].dipole));
                    atoms[dst].volume = NAN;
                    atoms[dst].G = keval ? fb[k].G : NAN;
                    atoms[dst].K = atoms[dst].G;
                    atoms[dst].L = keval ? 0.0 : NAN;
                    atoms[dst].V_BIE = NAN;
                    atoms[dst].reserved_energy = NAN;
                    atoms[dst].E_BIE = NAN;
                    atoms[dst].lambda_loc = NAN;
                    errs[dst].radial_error_N = fb[k].estimated_error[0];
                    errs[dst].radial_error_L = fb[k].estimated_error[4] + fb[k].estimated_error[5];
                    errs[dst].n_points = fb[k].n_streams;
                    errs[dst].n_unconverged_panels = fb[k].converged ? 0 : 1;
                }
                /* K3: the charge of a nucleus without an attractor of its own goes to the basin that holds it. */
                if (frep.n_basins > 0 && nat > 0 && d4->real_atom_map && d4->atomic_Z) {
                    int32_t *owns = (int32_t *)calloc((size_t)nat, sizeof(int32_t));
                    int32_t *host = (int32_t *)calloc((size_t)nat, sizeof(int32_t));
                    double *att_xyz = (double *)malloc(3u * (size_t)frep.n_basins * sizeof(double));
                    if (!owns || !host || !att_xyz) {
                        free(owns); free(host); free(att_xyz); free(slot_of); free(atom_used); free(fb);
                        rc = AIM_ERR_NOMEM;
                        goto cleanup_4c;
                    }
                    /* a centre of either sign without an attractor of its own is held, as in the one-component path */
                    for (int32_t r = 0; r < nat; ++r) {
                        const int32_t a = d4->real_atom_map[r];
                        owns[r] = (a < 0 || a >= full_nat) || atom_used[a] || !(fabs(d4->atomic_Z[a]) > 0.0);
                    }
                    for (int32_t k = 0; k < frep.n_basins; ++k)
                        memcpy(att_xyz + 3u * (size_t)k, fb[k].attractor_xyz, 3u * sizeof(double));
                    if (aim_flow_nucleus_hosts(&active_src, frep.n_basins, att_xyz, nat, active_src.center_xyz,
                                               owns, host) == AIM_OK) {
                        int32_t n_held = 0, n_unassigned = 0;
                        for (int32_t r = 0; r < nat; ++r) {
                            if (owns[r]) continue;
                            const int32_t a = d4->real_atom_map[r];
                            if (host[r] < 0) { atoms[a].host_basin = -1; ++n_unassigned; continue; }
                            const int32_t h = slot_of[host[r]];
                            atoms[h].nuclear_charge += d4->atomic_Z[a];
                            atoms[h].q = atoms[h].nuclear_charge - atoms[h].N;
                            atoms[a].nuclear_charge = 0.0;
                            atoms[a].q = 0.0;
                            atoms[a].host_basin = h + 1;
                            ++n_held;
                        }
                        /* A nucleus that a basin holds is a state to report, not a failed run: the flow flags it, and
                         * when that is all it flags and every such nucleus has its basin there is nothing to warn of. */
                        if (rc_bas == AIM_ERR_CONVERGE && n_held > 0 && n_unassigned == 0 &&
                            frep.n_unconverged_basins == 0 &&
                            (frep.status_flags & ~AIM_DBAS_NUCLEUS_WITHOUT_ATTRACTOR) == 0) {
                            rc_bas = AIM_OK;
                        }
                    }
                    free(owns); free(host); free(att_xyz);
                }
                free(slot_of);
                free(atom_used);
                rc = aim_h5_write_basins(h5_path, n_out, atoms, errs, 0);
                if (rc == AIM_OK && n_atoms_out) *n_atoms_out = n_out;
            } else {
                rc = rc_bas;
            }
            free(fb);
        }
    }

    /* Keep the density's analytic basin population tied to the independently
     * declared electron count.  A trace-normalized RDM does not prove that the
     * supplied spinor coefficients represent normalized orbitals. */
    const double integrated_population = field_partition_requested
        ? field_result.value[AIM_4C_ALLSPACE_N] : rep4c.sum_N;
    const double population_residual = integrated_population - n_elec_4c;
    const double population_tolerance = fmax(
        eff_population_tolerance * (double)full_nat, fmax(5e-3, 2e-4 * fabs(n_elec_4c)));
    population_closure_ok = isfinite(population_residual) && isfinite(population_tolerance) &&
                            fabs(population_residual) <= population_tolerance;

    aim_now_ts(&t1);
    double wall_s = aim_h5_elapsed_sec(t0_total, &t1);
    if (rc == AIM_OK) {
        rc = aim_h5_write_symmetry(h5_path, aim_sym_state_installed(use_ctx), sym_mode_run,
                                   aim_sym_certificate_count(use_ctx) - sym_cert0);
    }
    if (rc == AIM_OK) rc = aim_h5_write_debug_telemetry(
        h5_path, &cp_rep, &mad_rep, 1, aim_ctx_num_threads(use_ctx),
        aim_h5_elapsed_sec(&tc0, &tc1), aim_h5_elapsed_sec(&ta0, &ta1),
        aim_h5_elapsed_sec(&tp0, &tp1), aim_h5_elapsed_sec(&tb0, &tb1), wall_s,
        field_partition_requested ? NULL : &rep4c);

    if (rc == AIM_OK && !opt->graph_only) {
        if (!bie_status_result) {
            if (compute_bie == AIM_H5_BIE_OFF) {
                bie_status_result = "not_requested";
                bie_status_reason = "bie_disabled";
            } else if (rc_bas == AIM_ERR_CONVERGE) {
                bie_status_result = "convergence_unresolved";
                bie_status_reason = "basin_quadrature_unconverged";
            } else if (rc_bas == AIM_ERR_UNSUPPORTED) {
                bie_status_result = "unsupported";
                bie_status_reason = "operator_or_pair_density_unsupported";
            } else if (rc_bas == AIM_OK && (!field_partition_requested || field_closure_ok)) {
                bie_status_result = "available";
                bie_status_reason = "";
            }
        }
        if (bie_status_result) rc = aim_h5_write_bie_status(h5_path, bie_status_result, bie_status_reason);
    }

    if (rc == AIM_OK) {
        int complete = rc_cp == AIM_OK && ias_status == AIM_OK && population_closure_ok &&
                       (field_partition_requested ? field_closure_ok
                                                  : (rc_bas == AIM_OK && rep4c.n_unconverged_basins == 0));
        rc = aim_h5_write_project_status(
            use_ctx, h5_path, complete ? "completed" : "completed_with_warning",
            t0_total, opt, eff_df_mode, eff_density_cutoff, eff_population_tolerance);
    }

cleanup_4c:
    aim_4c_regional_field_result_free(&regional_result);
    free(cps); free(a4c); free(delta_ab); free(atoms); free(errs);
    if (ap) aim_multipole_approx_density_destroy(ap);
    aim_gaussian_df_destroy(gdf4);
    aim_wfx_4c_density_destroy(d4);
    if (rc != AIM_OK) return rc;
    if (eff_df_mode == AIM_DF_MODE_ONLY) {
        if (rc_bas != AIM_OK && rc_bas != AIM_ERR_CONVERGE) return rc_bas;
        if (rc_cp != AIM_OK && rc_cp != AIM_ERR_CONVERGE) return rc_cp;
        if (ias_status != AIM_OK && ias_status != AIM_ERR_CONVERGE) return ias_status;
        return AIM_OK;
    }
    if (field_partition_requested) {
        if (!field_closure_ok || !population_closure_ok) return AIM_ERR_CONVERGE;
        if (rc_cp != AIM_OK) return rc_cp;
        return ias_status;
    }
    if (rc_bas != AIM_OK) return rc_bas;
    if (!population_closure_ok) return AIM_ERR_CONVERGE;
    return rc_cp != AIM_OK ? rc_cp : ias_status;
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

/* Keep the prior object alive until the replacement link has been installed. */
static int aim_h5_publish_group(hid_t parent, const char *name, hid_t group)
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

int32_t aim_h5_write_molecular_graph(
    const char *h5_path, int32_t n_cps, const aim_cp *cps,
    int32_t n_bonds, const int32_t *bond_pairs2, const int32_t *bcp_indices_opt)
{
    if (!h5_path || !*h5_path || n_cps < 0 || n_bonds < 0 ||
        (n_cps > 0 && !cps) || (n_bonds > 0 && !bond_pairs2)) {
        return AIM_ERR_ARG;
    }

    if ((size_t)n_cps > SIZE_MAX / (3u * sizeof(double)) ||
        (size_t)n_bonds > SIZE_MAX / (2u * sizeof(int32_t))) return AIM_ERR_RANGE;
    for (int32_t i = 0; i < n_bonds; ++i) {
        const int32_t *edge = bond_pairs2 + 2u * (size_t)i;
        if (edge[0] < 0 || edge[1] < 0 || edge[0] == edge[1] ||
            (bcp_indices_opt && (bcp_indices_opt[i] < 0 || bcp_indices_opt[i] >= n_cps))) return AIM_ERR_ARG;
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

    hid_t gmg = H5Gcreate_anon(g_aim, H5P_DEFAULT, H5P_DEFAULT);
    int ok = (gmg >= 0) &&
             aim_h5_h5_replace_i32_scalar(gmg, "n_cps", n_cps) &&
             aim_h5_h5_replace_i32_scalar(gmg, "n_bonds", n_bonds) &&
             aim_h5_h5_replace_i32_scalar(gmg, "has_bcp_indices", bcp_indices_opt ? 1 : 0);

    if (ok && n_cps > 0) {
        int32_t *sigs = (int32_t *)malloc((size_t)n_cps * sizeof(int32_t));
        double  *cxyz = (double *)malloc((size_t)n_cps * 3u * sizeof(double));
        double  *crho = (double *)malloc((size_t)n_cps * sizeof(double));
        if (!sigs || !cxyz || !crho) {
            ok = 0;
            rc = AIM_ERR_NOMEM;
        } else {
            for (int32_t i = 0; i < n_cps; ++i) {
                sigs[i] = cps[i].signature;
                memcpy(cxyz + 3u * (size_t)i, cps[i].xyz, 3u * sizeof(double));
                crho[i] = cps[i].rho;
            }
            hsize_t d1[1] = {(hsize_t)n_cps};
            hsize_t d2[2] = {(hsize_t)n_cps, 3};
            ok = aim_h5_h5_replace_i32_arr(gmg, "cp_signature", 1, d1, sigs) &&
                 aim_h5_h5_replace_f64_arr(gmg, "cp_xyz", 2, d2, cxyz) &&
                 aim_h5_h5_replace_f64_arr(gmg, "cp_rho", 1, d1, crho);
        }
        free(sigs); free(cxyz); free(crho);
    }
    if (ok && n_bonds > 0) {
        hsize_t db2[2] = {(hsize_t)n_bonds, 2};
        hsize_t db1[1] = {(hsize_t)n_bonds};
        ok = aim_h5_h5_replace_i32_arr(gmg, "bond_pairs", 2, db2, bond_pairs2);
        if (ok && bcp_indices_opt) {
            ok = aim_h5_h5_replace_i32_arr(gmg, "bcp_indices", 1, db1, bcp_indices_opt);
        }
    }

    if (ok) ok = aim_h5_publish_group(g_aim, "molecular_graph", gmg) &&
                 aim_h5_h5_replace_i32_scalar(g_aim, "has_molecular_graph", 1);
    if (gmg >= 0 && H5Gclose(gmg) < 0) ok = 0;
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (!ok && rc == AIM_OK) rc = AIM_ERR_IO;
    return rc;
}

int32_t aim_h5_read_molecular_graph(
    const char *h5_path, int32_t *n_cps_out, int32_t *n_bonds_out,
    int32_t max_bonds, int32_t *bond_pairs2_out, int32_t *bcp_indices_out_opt)
{
    if (!h5_path || !*h5_path || !n_cps_out || !n_bonds_out || max_bonds < 0) {
        return AIM_ERR_ARG;
    }
    *n_cps_out = 0;
    *n_bonds_out = 0;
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
    hid_t gmg = (g_aim >= 0) ? aim_h5_h5_group_open_opt(g_aim, "molecular_graph") : -1;
    if (gmg >= 0) {
        int32_t ncps = 0, nbonds = 0;
        if (!aim_h5_h5_get_i32_scalar(gmg, "n_cps", &ncps) ||
            !aim_h5_h5_get_i32_scalar(gmg, "n_bonds", &nbonds) ||
            ncps < 0 || nbonds < 0 || (size_t)nbonds > SIZE_MAX / (2u * sizeof(int32_t))) {
            rc = AIM_ERR_PARSE;
        } else {
            *n_cps_out = ncps;
            *n_bonds_out = nbonds;
            rc = AIM_OK;
            if (nbonds > 0 && (bond_pairs2_out || bcp_indices_out_opt)) {
                if (max_bonds < nbonds) {
                    rc = AIM_ERR_RANGE;
                } else {
                    if (bond_pairs2_out) {
                        int rank = 0;
                        hsize_t dims[8] = {0};
                        size_t nb2 = 0;
                        int32_t *bp = aim_h5_h5_read_i32_all(gmg, "bond_pairs", &rank, dims, &nb2);
                        if (!bp || rank != 2 || dims[0] != (hsize_t)nbonds || dims[1] != 2 ||
                            nb2 != (size_t)nbonds * 2u) rc = AIM_ERR_PARSE;
                        else memcpy(bond_pairs2_out, bp, (size_t)nbonds * 2u * sizeof(int32_t));
                        free(bp);
                    }
                    if (rc == AIM_OK && bcp_indices_out_opt) {
                        int32_t has_bcp = 0;
                        if (!aim_h5_h5_get_i32_scalar(gmg, "has_bcp_indices", &has_bcp)) {
                            rc = AIM_ERR_PARSE;
                        } else if (!has_bcp) {
                            for (int32_t k = 0; k < nbonds; ++k) bcp_indices_out_opt[k] = -1;
                        } else {
                            int rank = 0;
                            hsize_t dims[8] = {0};
                            size_t nbi = 0;
                            int32_t *bi = aim_h5_h5_read_i32_all(gmg, "bcp_indices", &rank, dims, &nbi);
                            if (!bi || rank != 1 || nbi != (size_t)nbonds) rc = AIM_ERR_PARSE;
                            else memcpy(bcp_indices_out_opt, bi, nbi * sizeof(int32_t));
                            free(bi);
                        }
                    }
                }
            }
        }
        H5Gclose(gmg);
    }

    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return rc;
}

/* Product rule has configurable polar x azimuthal samples per patch (default 24 x 32). */
static int32_t aim_h5_write_ias_rays(
    aim_ctx *ctx, const char *h5_path, const aim_density_source *src)
{
    int32_t ias_npolar = (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_polar", 24);
    int32_t ias_nazimuth = (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_azimuth", 32);
    if (ias_npolar < 4) ias_npolar = 4;
    if (ias_npolar > 512) ias_npolar = 512;
    if (ias_nazimuth < 4) ias_nazimuth = 4;
    if (ias_nazimuth > 1024) ias_nazimuth = 1024;
    size_t npts = 0;
    const int32_t ias_ncheb = (int32_t)aim_ctx_param_i64_or(ctx, "ias.n_cheb", 8);
    const int32_t ias_mfourier = (int32_t)aim_ctx_param_i64_or(ctx, "ias.m_fourier", 6);
    const double ias_rball = aim_ctx_param_is_set_key(ctx, "ias.r_ball")
        ? aim_ctx_param_f64_or(ctx, "ias.r_ball", 0.0) : 0.0;
    int32_t ncps = 0, nbonds = 0;
    int32_t rc = aim_h5_read_molecular_graph(h5_path, &ncps, &nbonds, 0, NULL, NULL);
    if (rc != AIM_OK) return rc;

    int32_t *pairs = NULL;
    double *ang = NULL, *xyz = NULL, *normals = NULL, *bcp = NULL;
    int32_t n_written = 0;
    if (nbonds > 0) {
        pairs = calloc((size_t)nbonds * 2u, sizeof(*pairs));
        bcp = calloc((size_t)nbonds * 3u, sizeof(*bcp));
        if (!pairs || !bcp) { rc = AIM_ERR_NOMEM; goto cleanup; }
        int32_t n_read = 0;
        rc = aim_h5_read_molecular_graph(h5_path, &ncps, &n_read, nbonds, pairs, NULL);
        if (rc != AIM_OK) goto cleanup;
        if (n_read != nbonds) { rc = AIM_ERR_PARSE; goto cleanup; }
    }
    aim_sym_group ias_grp;
    aim_sym_pair_orbits ias_porb;
    memset(&ias_grp, 0, sizeof(ias_grp));
    memset(&ias_porb, 0, sizeof(ias_porb));
    int have_ias_porb = 0;
    if (nbonds > 1 && src && src->n_centers > 1 &&
        aim_sym_get_source(ctx, src, &ias_grp) == AIM_OK && ias_grp.n_ops > 1 &&
        aim_sym_build_pair_orbits(&ias_grp, src->n_centers, &ias_porb) == AIM_OK) {
        have_ias_porb = 1;
    }

    for (int32_t i = 0; i < nbonds; ++i) {
        int32_t a = pairs[2u * (size_t)i], b = pairs[2u * (size_t)i + 1];
        if (a < 0 || a >= src->n_centers || b < 0 || b >= src->n_centers || a == b) {
            rc = AIM_ERR_PARSE;
            goto cleanup;
        }
        const double *ra = src->center_xyz + 3u * (size_t)a;
        /* Reuse already-solved IAS patch from an earlier symmetry-equivalent bond if available */
        int reused = 0;
        if (have_ias_porb) {
            size_t ab_ij = (size_t)a * (size_t)src->n_centers + (size_t)b;
            int32_t rep_a = ias_porb.pair_rep_a[ab_ij], rep_b = ias_porb.pair_rep_b[ab_ij];
            for (int32_t prev = 0; prev < n_written && !reused; ++prev) {
                int32_t pa = pairs[2u * (size_t)prev], pb_at = pairs[2u * (size_t)prev + 1];
                size_t prev_ij = (size_t)pa * (size_t)src->n_centers + (size_t)pb_at;
                if (ias_porb.pair_rep_a[prev_ij] != rep_a || ias_porb.pair_rep_b[prev_ij] != rep_b) continue;
                int32_t match_op = -1, swapped_from_prev = 0;
                for (int32_t g = 0; g < ias_grp.n_ops; ++g) {
                    const int32_t *ap = ias_grp.ops[g].atom_perm;
                    if (!ap) continue;
                    if (ap[pa] == a && ap[pb_at] == b) { match_op = g; swapped_from_prev = 0; break; }
                    if (ap[pa] == b && ap[pb_at] == a) { match_op = g; swapped_from_prev = 1; break; }
                }
                if (match_op >= 0) {
                    const aim_sym_op *op = &ias_grp.ops[match_op];
                    size_t dst_off = 3u * (size_t)n_written * npts;
                    size_t src_off = 3u * (size_t)prev * npts;
                    pairs[2u * (size_t)n_written] = a;
                    pairs[2u * (size_t)n_written + 1u] = b;
                    aim_sym_apply_point(op, ias_grp.com, bcp + 3u * (size_t)prev, bcp + 3u * (size_t)n_written);
                    for (size_t q = 0; q < npts; ++q) {
                        aim_sym_apply_point(op, ias_grp.com, xyz + src_off + 3u * q, xyz + dst_off + 3u * q);
                        aim_sym_apply_vec(op, normals + src_off + 3u * q, normals + dst_off + 3u * q);
                        if (swapped_from_prev) {
                            normals[dst_off + 3u * q + 0] = -normals[dst_off + 3u * q + 0];
                            normals[dst_off + 3u * q + 1] = -normals[dst_off + 3u * q + 1];
                            normals[dst_off + 3u * q + 2] = -normals[dst_off + 3u * q + 2];
                        }
                        const double *point = xyz + dst_off + 3u * q;
                        double vx = point[0] - ra[0], vy = point[1] - ra[1], vz = point[2] - ra[2];
                        double rxy = hypot(vx, vy);
                        ang[dst_off + 3u * q] = atan2(rxy, vz);
                        ang[dst_off + 3u * q + 1u] = atan2(vy, vx);
                        ang[dst_off + 3u * q + 2u] = hypot(rxy, vz);
                    }
                    ++n_written;
                    reused = 1;
                }
            }
        }
        if (reused) continue;

        const double *rb = src->center_xyz + 3u * (size_t)b;
        double distance = hypot(hypot(ra[0] - rb[0], ra[1] - rb[1]), ra[2] - rb[2]);
        double radius = (ias_rball > 0.0) ? ias_rball : fmin(6.0, fmax(2.2, 1.4 * distance));
        aim_ias_patch_geometry geom = {0};
        rc = aim_ias_solve_patch_source(ctx, src, a, b, radius, ias_ncheb, ias_mfourier, &geom);
        if (rc == AIM_ERR_CONVERGE || rc == AIM_ERR_UNSUPPORTED) {
            aim_ias_patch_geometry_free(&geom);
            continue;
        }
        if (rc == AIM_OK && (geom.nq_exp <= 0 || !geom.Pq_exp || !geom.Nq_exp)) rc = AIM_ERR_RANGE;
        if (rc == AIM_OK && npts == 0) {
            npts = (size_t)geom.nq_exp;
            if ((size_t)nbonds > SIZE_MAX / (npts * 3u * sizeof(double))) {
                rc = AIM_ERR_RANGE;
            } else {
                const size_t coords = (size_t)nbonds * npts * 3u;
                ang = calloc(coords, sizeof(*ang));
                xyz = calloc(coords, sizeof(*xyz));
                normals = calloc(coords, sizeof(*normals));
                if (!ang || !xyz || !normals) rc = AIM_ERR_NOMEM;
            }
        } else if (rc == AIM_OK && (size_t)geom.nq_exp != npts) {
            rc = AIM_ERR_RANGE;
        }
        if (rc != AIM_OK) {
            aim_ias_patch_geometry_free(&geom);
            goto cleanup;
        }
        size_t offset = 3u * (size_t)n_written * npts;
        pairs[2u * (size_t)n_written] = a;
        pairs[2u * (size_t)n_written + 1u] = b;
        memcpy(bcp + 3u * (size_t)n_written, geom.bcp_xyz, 3u * sizeof(*bcp));
        memcpy(xyz + offset, geom.Pq_exp, 3u * npts * sizeof(*xyz));
        memcpy(normals + offset, geom.Nq_exp, 3u * npts * sizeof(*normals));
        for (size_t q = 0; q < npts; ++q) {
            const double *point = geom.Pq_exp + 3u * q;
            double vx = point[0] - ra[0], vy = point[1] - ra[1], vz = point[2] - ra[2];
            double rxy = hypot(vx, vy);
            ang[offset + 3u * q] = atan2(rxy, vz);
            ang[offset + 3u * q + 1u] = atan2(vy, vx);
            ang[offset + 3u * q + 2u] = hypot(rxy, vz);
        }
        ++n_written;
        aim_ias_patch_geometry_free(&geom);
    }
    aim_sym_pair_orbits_free(&ias_porb);
    aim_sym_group_free(&ias_grp);

    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1; int close_mol = 0;
    rc = AIM_OK;
    hid_t g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) {
        hid_t gias = H5Gcreate_anon(g_aim, H5P_DEFAULT, H5P_DEFAULT);
        hsize_t dp2[2] = {(hsize_t)n_written, 2};
        hsize_t db3[2] = {(hsize_t)n_written, 3};
        hsize_t dpts[2] = {(hsize_t)n_written * npts, 3};
        int ok = gias >= 0 &&
                 aim_h5_h5_replace_i32_scalar(gias, "n_patches", n_written) &&
                 aim_h5_h5_replace_i32_scalar(gias, "n_unconverged", nbonds - n_written) &&
                 aim_h5_h5_replace_i32_scalar(
                     gias, "points_per_patch",
                     (int32_t)(npts > 0 ? npts : (size_t)ias_npolar * (size_t)ias_nazimuth)) &&
                 aim_h5_h5_replace_i32_scalar(gias, "has_cartesian_xyz", n_written > 0);
        if (ok && n_written > 0) {
            ok = aim_h5_h5_replace_i32_arr(gias, "atom_pairs", 2, dp2, pairs) &&
                 aim_h5_h5_replace_f64_arr(gias, "bcp_xyz", 2, db3, bcp) &&
                 aim_h5_h5_replace_f64_arr(gias, "ias_theta_phi_r", 2, dpts, ang) &&
                 aim_h5_h5_replace_f64_arr(gias, "ias_xyz", 2, dpts, xyz) &&
                 aim_h5_h5_replace_f64_arr(gias, "ias_normals_xyz", 2, dpts, normals);
        }
        if (ok) ok = aim_h5_publish_group(g_aim, "ias", gias);
        if (gias >= 0 && H5Gclose(gias) < 0) ok = 0;
        if (!ok) rc = AIM_ERR_IO;
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (rc == AIM_OK && n_written < nbonds) rc = AIM_ERR_CONVERGE;
cleanup:
    free(ang); free(xyz); free(normals); free(bcp); free(pairs);
    return rc;
}

int32_t aim_h5_generate_cartesian_ias(aim_ctx *ctx, const char *h5_path)
{
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    if (ctx) aim_h5_load_explicit_parameters(ctx, h5_path);
    if (aim_h5_periodic_grid_info(h5_path, NULL, NULL) == AIM_OK) return AIM_ERR_UNSUPPORTED;

    char effective_id[AIM_H5_SELECTOR_ID_CAP] = {0};
    char representation_id[AIM_H5_SELECTOR_REPRESENTATION_CAP] = {0};
    int32_t has_selector = 0;
    int32_t meta_rc = aim_h5_read_selector_dispatch(
        h5_path, effective_id, representation_id, &has_selector);
    if (meta_rc != AIM_OK && meta_rc != AIM_ERR_UNSUPPORTED) return meta_rc;

    int use_spinor = 0;
    int expect_pauli = 0;
    if (has_selector) {
        if (strcmp(representation_id, "scalar") == 0) {
            if (strcmp(effective_id, "rho") != 0) return AIM_ERR_PARSE;
        } else if (strcmp(representation_id, "pauli_2c") == 0) {
            if (strcmp(effective_id, "rho") != 0) return AIM_ERR_PARSE;
            expect_pauli = 1;
        } else if (strcmp(representation_id, "dirac_4c") == 0) {
            if (strcmp(effective_id, "J0_space") != 0) return AIM_ERR_PARSE;
            use_spinor = 1;
        } else {
            return AIM_ERR_UNSUPPORTED;
        }
    }

    aim_wfn *wfn = NULL;
    aim_wfx_4c_density *d4 = NULL;
    int32_t load_status = AIM_OK;
    if (!use_spinor) {
        wfn = aim_wfn_load_file(h5_path, NULL, NULL, NULL, &load_status);
        if (expect_pauli && wfn && !wfn->wfx_is_spinor) {
            aim_wfn_destroy(wfn);
            return AIM_ERR_PARSE;
        }
        if (!wfn && has_selector && !expect_pauli) return (load_status != AIM_OK) ? load_status : AIM_ERR_PARSE;
        if (!has_selector && wfn && wfn->pair_unavailable && wfn->n_edf == 0) {
            d4 = aim_wfx_4c_density_load_project_state(h5_path, NULL);
            if (d4) use_spinor = 1;
        } else if (!wfn) {
            d4 = aim_wfx_4c_density_load_project_state(h5_path, &load_status);
            if (d4) use_spinor = 1;
        }
    }
    if (use_spinor && !d4) d4 = aim_wfx_4c_density_load_project_state(h5_path, &load_status);
    if (use_spinor) {
        if (!d4) {
            if (wfn) aim_wfn_destroy(wfn);
            return (load_status != AIM_OK) ? load_status : AIM_ERR_PARSE;
        }
        if (has_selector &&
            ((strcmp(representation_id, "dirac_4c") == 0 && d4->n_prim_s <= 0) ||
             (strcmp(representation_id, "pauli_2c") == 0 && d4->n_prim_s > 0))) {
            aim_wfx_4c_density_destroy(d4);
            if (wfn) aim_wfn_destroy(wfn);
            return AIM_ERR_PARSE;
        }
        aim_density_source source;
        memset(&source, 0, sizeof(source));
        int32_t rc = aim_wfx_4c_density_as_source(d4, &source);
        if (rc == AIM_OK) rc = aim_h5_write_ias_rays(ctx, h5_path, &source);
        aim_wfx_4c_density_destroy(d4);
        if (wfn) aim_wfn_destroy(wfn);
        return rc;
    }
    if (!wfn) return (load_status != AIM_OK) ? load_status : AIM_ERR_PARSE;

    aim_density_source source;
    memset(&source, 0, sizeof(source));
    source.eval = aim_h5_project_wfn_source_eval;
    source.user = wfn;
    source.n_scratch = (aim_int)(wfn->nao > 0 ? wfn->nao : 1) * 10;
    source.n_centers = wfn->n_atoms;
    source.center_xyz = wfn->atom_xyz;
    int32_t rc = aim_h5_write_ias_rays(ctx, h5_path, &source);
    aim_wfn_destroy(wfn);
    return rc;
}

static int32_t aim_h5_run_project_selected_core_impl(
    aim_ctx *ctx, const char *h5_path, const aim_h5_project_options *options_opt,
    const char *requested_selector, aim_h5_selector_report *selector_report,
    int32_t *n_cps_out, int32_t *n_atoms_out)
{
    if (!selector_report) return AIM_ERR_ARG;
    memset(selector_report, 0, sizeof(*selector_report));
    aim_h5_project_options opt;
    memset(&opt, 0, sizeof(opt));
    if (options_opt) opt = *options_opt;
    else opt.compute_bie = AIM_H5_BIE_AUTO;
    if (opt.compute_bie < AIM_H5_BIE_OFF || opt.compute_bie > AIM_H5_BIE_AUTO ||
        opt.populate_integrals < -1 || opt.populate_integrals > 2 ||
        !isfinite(opt.scale_factor) || !isfinite(opt.density_cutoff) ||
        !isfinite(opt.population_tolerance) || opt.n_selected_basins < 0 ||
        (opt.n_selected_basins > 0 && !opt.selected_basins)) return AIM_ERR_ARG;
    if (opt.scale_factor <= 0.0) opt.scale_factor = 1.0;

    int32_t compute_bie = opt.compute_bie;
    const int populate_integrals_auto = opt.populate_integrals == -1;
    int32_t populate_integrals = populate_integrals_auto ? 0 : opt.populate_integrals;
    opt.populate_integrals = populate_integrals;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    if (n_cps_out) *n_cps_out = 0;
    if (n_atoms_out) *n_atoms_out = 0;
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    const int32_t caller_has_df_opts = ctx ? aim_ctx_has_df_options(ctx) : 0;
    const int32_t caller_has_bie_partition = ctx ? aim_ctx_param_is_set_key(ctx, "basin.bie_partition") : 0;
    if (ctx) aim_h5_load_explicit_parameters(ctx, h5_path);

    struct timespec t0, tc0, tc1, ta0, ta1, tp0, tp1, tb0, tb1, t1;
    aim_now_ts(&t0);

    aim_ctx *own_ctx = NULL;
    aim_ctx *use_ctx = ctx;
    if (!use_ctx) {
        own_ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 0);
        if (!own_ctx) return AIM_ERR_NOMEM;
        use_ctx = own_ctx;
    }
    if (opt.scale_factor == 1.0 && aim_ctx_param_is_set_key(use_ctx, "basin.scale_factor")) {
        opt.scale_factor = aim_ctx_param_f64_or(use_ctx, "basin.scale_factor", 1.0);
    }
    if (opt.density_cutoff <= 0.0 && aim_ctx_param_is_set_key(use_ctx, "basin.density_cutoff")) {
        opt.density_cutoff = aim_ctx_param_f64_or(use_ctx, "basin.density_cutoff", 0.0);
    }
    if (opt.population_tolerance <= 0.0 && aim_ctx_param_is_set_key(use_ctx, "basin.population_tolerance")) {
        opt.population_tolerance = aim_ctx_param_f64_or(use_ctx, "basin.population_tolerance", 0.0);
    }
    if (!opt.force_c1_symmetry && aim_ctx_param_is_set_key(use_ctx, "basin.c1_symmetry")) {
        opt.force_c1_symmetry = (aim_ctx_param_i64_or(use_ctx, "basin.c1_symmetry", 0) != 0);
    }
    /* The mode of the run: the project option force_c1_symmetry is the explicit request for the independent C1
     * calculation, which is --symmetry off; report computes in C1 as well. Every stage reads the mode from the context. */
    {
        const int32_t sym_mode_req = aim_sym_mode(use_ctx);
        if (opt.force_c1_symmetry && sym_mode_req == AIM_SYM_MODE_AUTO) aim_sym_run_mode_set(use_ctx, AIM_SYM_MODE_OFF);
        else if (sym_mode_req != AIM_SYM_MODE_AUTO) opt.force_c1_symmetry = 1;
    }
    const int32_t sym_mode_run = aim_sym_mode(use_ctx);
    const int64_t sym_cert0 = aim_sym_certificate_count(use_ctx);
    if (compute_bie == AIM_H5_BIE_AUTO && aim_ctx_param_is_set_key(use_ctx, "basin.bie_mode")) {
        int64_t im = aim_ctx_param_i64_or(use_ctx, "basin.bie_mode", 0);
        compute_bie = (im == 1) ? AIM_H5_BIE_ON : ((im == 2) ? AIM_H5_BIE_OFF : AIM_H5_BIE_AUTO);
        opt.compute_bie = compute_bie;
    }
    int32_t bie_partition_selection = aim_h5_bie_partition_selection(use_ctx);
    if (opt.graph_only && !caller_has_bie_partition) {
        /* An energy partition saved in the input project does not constrain a graph-only run. */
        bie_partition_selection = AIM_H5_BIE_PARTITION_SELECT_AUTO;
    }
    if (opt.n_selected_basins > 0 && !caller_has_bie_partition &&
        bie_partition_selection != AIM_H5_BIE_PARTITION_SELECT_AUTO) {
        /* Selected refinement uses the ray route. A partition inherited from the input
         * table does not select the method of the new refinement. */
        const int32_t reset_rc = aim_ctx_set_param_str(use_ctx, "basin.bie_partition", "auto", NULL, 0);
        if (reset_rc != AIM_OK) {
            if (own_ctx) aim_ctx_destroy(own_ctx);
            return reset_rc;
        }
        bie_partition_selection = AIM_H5_BIE_PARTITION_SELECT_AUTO;
    }
    if (bie_partition_selection != AIM_H5_BIE_PARTITION_SELECT_AUTO) {
        if (compute_bie == AIM_H5_BIE_OFF || opt.graph_only) {
            if (own_ctx) aim_ctx_destroy(own_ctx);
            return AIM_ERR_ARG;
        }
        compute_bie = AIM_H5_BIE_ON;
        opt.compute_bie = AIM_H5_BIE_ON;
    }
    const int32_t store_ias = aim_ctx_param_is_set_key(use_ctx, "ias.store")
        ? (aim_ctx_param_i64_or(use_ctx, "ias.store", 1) != 0) : (opt.store_cartesian_ias != 0);
    opt.store_cartesian_ias = store_ias;

    int32_t fmt = 0, perm_rep = 0, st = 0;
    double ortho_err = 0.0;
    aim_wfn *wfn = aim_wfn_load_file(h5_path, &fmt, &ortho_err, &perm_rep, &st);
    if (wfn && aim_ctx_param_is_set_key(use_ctx, "ints.max_angular_momentum") && wfn->ao_term_off && wfn->nao > 0) {
        int32_t lim_l = (int32_t)aim_ctx_param_i64_or(use_ctx, "ints.max_angular_momentum", AIM_MAX_ANGULAR_MOMENTUM);
        int32_t n_terms = wfn->ao_term_off[wfn->nao];
        for (int32_t ip = 0; ip < n_terms; ++ip) {
            const int32_t *e = wfn->terms[ip].exp_xyz;
            if (e[0] + e[1] + e[2] > lim_l) {
                aim_wfn_destroy(wfn);
                if (own_ctx) aim_ctx_destroy(own_ctx);
                return AIM_ERR_UNSUPPORTED;
            }
        }
    }
    if (wfn && aim_ctx_param_is_set_key(use_ctx, "ints.det_ortho_tol") && !aim_wfn_london_active(wfn) &&
        isfinite(ortho_err) && fabs(wfn->nelec - 1.0) >= 1e-10 && wfn->n_edf == 0) {
        double det_tol = aim_ctx_param_f64_or(use_ctx, "ints.det_ortho_tol", 1e-3);
        if (ortho_err > det_tol && !wfn->pair_unavailable) {
            wfn->no_exchange = 1;
            aim_wfn_mark_pair_unavailable(wfn);
        } else if (ortho_err <= det_tol && wfn->no_exchange) {
            wfn->no_exchange = 0;
            (void)aim_wfn_set_rhf_exchange_cumulant(wfn);
        }
    }
    aim_gaussian_df *gdf = NULL;
    const aim_gaussian_df *gdf_only = NULL;
    aim_wfn *eval_wfn = NULL;
    int standalone_df = 0;
    const int32_t req_df_mode = aim_ctx_df_mode(use_ctx);
    const int32_t exp_df_mode = aim_ctx_df_mode_is_explicit(use_ctx);
    int32_t eff_df_mode = (!exp_df_mode && caller_has_df_opts) ? AIM_DF_MODE_POLISH : req_df_mode;

    if (wfn && wfn->pair_unavailable && wfn->n_edf == 0 &&
        !aim_h5_wfn_is_hollow_ecp(wfn) && !aim_h5_h5_has_ecp_pseudopotential(h5_path)) {
        aim_wfx_4c_density *d2c = aim_wfx_4c_density_load_project_state(h5_path, NULL);
        if (d2c && aim_h5_4c_london_active(d2c)) {
            const double bf[3] = {d2c->em_bfield[0], d2c->em_bfield[1], d2c->em_bfield[2]};
            aim_wfx_4c_density_destroy(d2c);
            aim_wfn_destroy(wfn);
            const int32_t refuse_rc = aim_h5_refuse_london_spinor(use_ctx, h5_path, &opt, &t0, eff_df_mode,
                                                                  compute_bie, bf);
            if (own_ctx) aim_ctx_destroy(own_ctx);
            return refuse_rc;
        }
        if (d2c) {
            const int32_t is_dirac_4c = d2c->n_prim_s > 0;
            int32_t select_rc = aim_h5_selector_report_set(
                requested_selector, is_dirac_4c ? "dirac_4c" : "pauli_2c", selector_report);
            if (populate_integrals_auto) populate_integrals = is_dirac_4c ? 0 : 1;
            opt.populate_integrals = populate_integrals;
            selector_report->n_selected_basins = opt.graph_only ? 0 : opt.n_selected_basins;
            selector_report->populate_integrals = populate_integrals;
            aim_wfx_4c_density_destroy(d2c);
            if (select_rc != AIM_OK) {
                aim_wfn_destroy(wfn);
                if (own_ctx) aim_ctx_destroy(own_ctx);
                return select_rc;
            }
            if (populate_integrals > 0) {
                int32_t irc = aim_h5_populate_md_integrals(
                    use_ctx, wfn, h5_path, (populate_integrals > 1) ? 1 : 0, 1,
                    aim_ctx_param_f64_or(use_ctx, "ints.eri_threshold", 1e-13));
                if (irc != AIM_OK) {
                    aim_wfn_destroy(wfn);
                    if (own_ctx) aim_ctx_destroy(own_ctx);
                    return irc;
                }
            }
            aim_wfn_destroy(wfn);
            int32_t rc2c = aim_h5_run_project_4c(use_ctx, h5_path, &opt, n_cps_out, n_atoms_out, &t0);
            if (own_ctx) aim_ctx_destroy(own_ctx);
            return rc2c;
        }
    }
    if (wfn && bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_PUNCTURED_MAXWELL_FIELD) {
        aim_wfn_destroy(wfn);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        return AIM_ERR_UNSUPPORTED;
    }
    /* London (GIAO) orbitals in a magnetic field (CONVENTIONS.md Section 4.12). The topology and the populations are
     * those of the phased orbitals (aim_london.c, the density evaluators) and are reported. What needs more than the
     * density is refused, each with its own code: the pair density and the energy terms of the London orbitals, the field-free
     * integrals that would be stored as theirs, the Gaussian density fit built from the field-free density matrix, a
     * state that the evaluators cannot phase (an explicit vector potential or pulse, an effective-core density, a basis
     * function on more than one centre), and the quantum species of a multicomponent state, whose phases are those of
     * their own charge. */
    if (wfn && aim_wfn_london_active(wfn)) {
        char support[128];
        int32_t n_species = 0;
        const char *london_code = NULL;
        const char *london_why = NULL;
        char why[300];
        if (aim_wfn_london_supported(wfn, support, sizeof(support)) != AIM_OK) {
            (void)snprintf(why, sizeof(why), "London (GIAO) orbitals in a magnetic field cannot be phased: %s", support);
            london_code = "london_orbitals_unsupported";
            london_why = why;
        } else if (aim_h5_read_species_count(h5_path, &n_species) == AIM_OK && n_species > 0) {
            london_code = "london_multicomponent_unsupported";
            london_why = "London (GIAO) orbitals of a multicomponent state: the quantum species carry the phases of their "
                         "own charge, which are not applied";
        } else if (eff_df_mode == AIM_DF_MODE_POLISH || eff_df_mode == AIM_DF_MODE_ONLY) {
            london_code = "london_density_fit_unsupported";
            london_why = "London (GIAO) orbitals in a magnetic field: the Gaussian density fit is built from the "
                         "field-free density matrix, which has no phases";
        } else if (compute_bie == AIM_H5_BIE_ON || bie_partition_selection != AIM_H5_BIE_PARTITION_SELECT_AUTO) {
            london_code = AIM_LONDON_BIE_CODE;
            london_why = "basin interaction energies of London (GIAO) orbitals in a magnetic field: the pair density of the "
                         "phased orbitals and the energy terms of the field (kinetic energy of the mechanical momentum, "
                         "Zeeman terms) are not evaluated; run without --bie on";
        } else if (!populate_integrals_auto && populate_integrals > 0) {
            london_code = "london_integrals_unsupported";
            london_why = "London (GIAO) orbitals in a magnetic field: the stored overlap, kinetic and potential integrals "
                         "would be those of the field-free basis, not the London one";
        }
        if (london_code) {
            const double london_cutoff = (opt.density_cutoff > 0.0) ? opt.density_cutoff : 1e-12;
            const double london_tolerance = (opt.population_tolerance > 0.0) ? opt.population_tolerance : 1e-4;
            int32_t refuse_rc = aim_h5_refuse_partition(use_ctx, h5_path, london_code, london_why, &t0, &opt,
                                                        eff_df_mode, london_cutoff, london_tolerance);
            if (refuse_rc == AIM_OK) {
                refuse_rc = aim_h5_write_bie_status(h5_path, compute_bie != AIM_H5_BIE_OFF ? "unsupported" : "not_requested",
                                                    compute_bie != AIM_H5_BIE_OFF ? london_code : "bie_disabled");
            }
            if (own_ctx) aim_ctx_destroy(own_ctx);
            aim_wfn_destroy(wfn);
            if (n_atoms_out) *n_atoms_out = 0;
            if (n_cps_out) *n_cps_out = 0;
            aim_error_detail_set("%s", london_why);
            return refuse_rc != AIM_OK ? refuse_rc : AIM_ERR_UNSUPPORTED;
        }
        /* the pair density of the state was withheld by the loader (aim_wfn_london_refresh), so an automatic BIE request
         * is answered unavailable with its reason by the pair gate below */
    }
    if (!wfn) {
        if (aim_h5_periodic_grid_info(h5_path, NULL, NULL) == AIM_OK) {
            if (bie_partition_selection != AIM_H5_BIE_PARTITION_SELECT_AUTO) {
                if (own_ctx) aim_ctx_destroy(own_ctx);
                return AIM_ERR_UNSUPPORTED;
            }
            int32_t select_rc = aim_h5_selector_report_set(
                requested_selector, "periodic_scalar", selector_report);
            if (populate_integrals_auto) populate_integrals = 0;
            opt.populate_integrals = populate_integrals;
            selector_report->n_selected_basins = 0;
            selector_report->populate_integrals = populate_integrals;
            if (select_rc != AIM_OK) {
                if (own_ctx) aim_ctx_destroy(own_ctx);
                return select_rc;
            }
            int32_t rcp = AIM_ERR_UNSUPPORTED;
            /* the periodic route honours --symmetry itself (aim_grid_sym.c): report and off search and integrate the cell whole */
            if (compute_bie != AIM_H5_BIE_ON && populate_integrals == 0 && !opt.graph_only &&
                !opt.store_cartesian_ias && !opt.n_selected_basins &&
                opt.scale_factor == 1.0 && opt.density_cutoff <= 0.0 && opt.population_tolerance <= 0.0 &&
                !aim_ctx_has_df_options(use_ctx)) {
                rcp = aim_h5_run_periodic_project(use_ctx, h5_path, n_cps_out, n_atoms_out);
            }
            if (own_ctx) aim_ctx_destroy(own_ctx);
            return rcp;
        }
        /* A two-component X2C spinor WFX can contain scalar-looking MO blocks
         * whose occupations are not a scalar determinant. The scalar loader
         * reports AIM_ERR_PARSE for those blocks, while the spinor-density
         * loader can read their Kramers 1-RDM. Probe that representation before
         * returning the scalar parse status. */
        if (st == AIM_ERR_PARSE) {
            int32_t spinor_st = AIM_OK;
            aim_wfx_4c_density *spinor = aim_wfx_4c_density_load_project_state(h5_path, &spinor_st);
            if (spinor) {
                int32_t select_rc = aim_h5_selector_report_set(
                    requested_selector, spinor->n_prim_s > 0 ? "dirac_4c" : "pauli_2c", selector_report);
                if (populate_integrals_auto) populate_integrals = 0;
                opt.populate_integrals = populate_integrals;
                selector_report->n_selected_basins = opt.graph_only ? 0 : opt.n_selected_basins;
                selector_report->populate_integrals = populate_integrals;
                aim_wfx_4c_density_destroy(spinor);
                if (select_rc != AIM_OK) {
                    if (own_ctx) aim_ctx_destroy(own_ctx);
                    return select_rc;
                }
                int32_t rc_spinor = populate_integrals ? AIM_ERR_UNSUPPORTED :
                    aim_h5_run_project_4c(use_ctx, h5_path, &opt, n_cps_out, n_atoms_out, &t0);
                if (own_ctx) aim_ctx_destroy(own_ctx);
                return rc_spinor;
            }
        }
        if (st == AIM_ERR_UNSUPPORTED) {
            int32_t spinor_st = AIM_OK;
            aim_wfx_4c_density *spinor = aim_wfx_4c_density_load_project_state(h5_path, &spinor_st);
            if (spinor) {
                int32_t select_rc = aim_h5_selector_report_set(
                    requested_selector, spinor->n_prim_s > 0 ? "dirac_4c" : "pauli_2c", selector_report);
                if (populate_integrals_auto) populate_integrals = 0;
                opt.populate_integrals = populate_integrals;
                selector_report->n_selected_basins = opt.graph_only ? 0 : opt.n_selected_basins;
                selector_report->populate_integrals = populate_integrals;
                aim_wfx_4c_density_destroy(spinor);
                if (select_rc != AIM_OK) {
                    if (own_ctx) aim_ctx_destroy(own_ctx);
                    return select_rc;
                }
                int32_t rc4 = populate_integrals ? AIM_ERR_UNSUPPORTED :
                    aim_h5_run_project_4c(use_ctx, h5_path, &opt, n_cps_out, n_atoms_out, &t0);
                if (own_ctx) aim_ctx_destroy(own_ctx);
                return rc4;
            }
        }
        if (bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_PUNCTURED_MAXWELL_FIELD) {
            if (own_ctx) aim_ctx_destroy(own_ctx);
            return AIM_ERR_UNSUPPORTED;
        }
        if (aim_h5_uniform_grid_info(h5_path, NULL, NULL, NULL) == AIM_OK) {
            if (bie_partition_selection != AIM_H5_BIE_PARTITION_SELECT_AUTO) {
                if (own_ctx) aim_ctx_destroy(own_ctx);
                return AIM_ERR_UNSUPPORTED;
            }
            int32_t select_rc = aim_h5_selector_report_set(
                requested_selector, "uniform_grid_scalar", selector_report);
            if (populate_integrals_auto) populate_integrals = 0;
            opt.populate_integrals = populate_integrals;
            selector_report->n_selected_basins = 0;
            selector_report->populate_integrals = populate_integrals;
            if (select_rc != AIM_OK) {
                if (own_ctx) aim_ctx_destroy(own_ctx);
                return select_rc;
            }
            int32_t rcu = AIM_ERR_UNSUPPORTED;
            if (compute_bie != AIM_H5_BIE_ON && populate_integrals == 0 && !opt.graph_only &&
                !opt.store_cartesian_ias && !opt.n_selected_basins &&
                !aim_ctx_has_df_options(use_ctx)) {
                rcu = aim_h5_run_uniform_grid_project(use_ctx, h5_path, n_cps_out, n_atoms_out);
            }
            if (own_ctx) aim_ctx_destroy(own_ctx);
            return rcu;
        }
        /* Standalone DF-only container (stripped /orbitals and /rdm) */
        gdf = aim_h5_load_gaussian_df(h5_path, NULL);
        if (!gdf) {
            if (own_ctx) aim_ctx_destroy(own_ctx);
            return (st != AIM_OK) ? st : AIM_ERR_IO;
        }
        if ((exp_df_mode && req_df_mode != AIM_DF_MODE_ONLY) || aim_ctx_has_df_options(use_ctx)) {
            aim_gaussian_df_destroy(gdf);
            if (own_ctx) aim_ctx_destroy(own_ctx);
            return AIM_ERR_UNSUPPORTED;
        }
        standalone_df = 1;
        eff_df_mode = AIM_DF_MODE_ONLY;
        gdf_only = gdf;
        eval_wfn = (aim_wfn *)aim_gaussian_df_cartoon_wfn(gdf);
    }

    if (wfn) {
        if (eff_df_mode == AIM_DF_MODE_POLISH || eff_df_mode == AIM_DF_MODE_ONLY) {
            if (!caller_has_df_opts) gdf = aim_h5_load_gaussian_df(h5_path, NULL);
            if (!gdf) {
                aim_wfn *host_aux = aim_h5_try_load_host_aux_wfn(h5_path, wfn->n_atoms, wfn->atomic_Z, wfn->atom_xyz);
                gdf = aim_gaussian_df_build_wfn(use_ctx, wfn, host_aux, NULL, NULL, NULL);
                aim_wfn_destroy(host_aux);
                if (gdf) (void)aim_h5_write_gaussian_df(h5_path, gdf);
            }
            if (!gdf) {
                if (eff_df_mode == AIM_DF_MODE_ONLY) {
                    if (own_ctx) aim_ctx_destroy(own_ctx);
                    aim_wfn_destroy(wfn);
                    return AIM_ERR_NOMEM;
                }
                eff_df_mode = AIM_DF_MODE_EXACT;
            }
        }
        eval_wfn = (eff_df_mode == AIM_DF_MODE_ONLY && gdf)
            ? (aim_wfn *)aim_gaussian_df_cartoon_wfn(gdf) : wfn;
        gdf_only = (eff_df_mode == AIM_DF_MODE_ONLY) ? gdf : NULL;
    }

    int32_t select_rc = aim_h5_selector_report_set(
        requested_selector, (wfn && wfn->wfx_is_spinor) ? "pauli_2c" : "scalar", selector_report);
    /* the integrals of a London state are not the field-free ones that the engine evaluates: none are stored on request of
     * the default (an explicit request was refused above) */
    if (populate_integrals_auto) populate_integrals = (wfn && !gdf_only && !aim_wfn_london_active(wfn)) ? 1 : 0;
    if (standalone_df) populate_integrals = 0;
    opt.populate_integrals = populate_integrals;
    selector_report->n_selected_basins = opt.graph_only ? 0 : opt.n_selected_basins;
    selector_report->populate_integrals = populate_integrals;
    if (select_rc != AIM_OK) {
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        return select_rc;
    }

    int32_t nat = aim_wfn_natoms(eval_wfn);
    if (nat <= 0) {
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        return AIM_ERR_PARSE;
    }
    /* one symmetry certificate for the run: installed on the context, every stage takes its group from it */
    if (sym_mode_run != AIM_SYM_MODE_OFF) {
        aim_sym_state *sym_built = NULL;
        if (aim_sym_state_build_wfn(use_ctx, eval_wfn, &sym_built) == AIM_OK) aim_sym_state_install(use_ctx, sym_built);
    }

    if (nat > (INT32_MAX - 256) / 64) {
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        return AIM_ERR_RANGE;
    }
    int32_t max_cps = 64 * nat + 256;
    if (aim_ctx_param_is_set_key(use_ctx, "cp.max_cps")) {
        int32_t pcap = (int32_t)aim_ctx_param_i64_or(use_ctx, "cp.max_cps", 0);
        if (pcap > 0) max_cps = pcap;
    }
    int32_t max_basins = nat + 64;
    if ((size_t)max_basins > SIZE_MAX / (2u * sizeof(double))) {
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        return AIM_ERR_RANGE;
    }
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps, sizeof(aim_cp));
    aim_atom_result *atoms = (aim_atom_result *)calloc((size_t)max_basins, sizeof(aim_atom_result));
    aim_basin_error *errs = (aim_basin_error *)calloc((size_t)max_basins, sizeof(aim_basin_error));
    double *energy_error_estimates = (double *)malloc(2u * (size_t)max_basins * sizeof(double));
    aim_h5_1c_bie_components bie_components;
    memset(&bie_components, 0, sizeof(bie_components));
    if (!cps || !atoms || !errs || !energy_error_estimates) {
        free(cps); free(atoms); free(errs); free(energy_error_estimates);
        aim_h5_1c_bie_components_free(&bie_components);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        return AIM_ERR_NOMEM;
    }
    double *radial_error_E_estimate = energy_error_estimates;
    double *angular_error_E_estimate = energy_error_estimates + max_basins;
    for (int32_t a = 0; a < max_basins; ++a) {
        radial_error_E_estimate[a] = NAN;
        angular_error_E_estimate[a] = NAN;
    }

    aim_cp_search_options cp_opt;
    memset(&cp_opt, 0, sizeof(cp_opt));
    cp_opt.box_margin = aim_ctx_param_is_set_key(use_ctx, "cp.box_margin")
        ? aim_ctx_param_f64_or(use_ctx, "cp.box_margin", 12.0)
        : aim_h5_cp_box_margin_from_alpha(wfn ? aim_h5_wfn_min_alpha(wfn) : aim_h5_df_min_alpha(gdf));
    if (aim_ctx_param_is_set_key(use_ctx, "cp.rho_floor")) {
        cp_opt.rho_floor = aim_ctx_param_f64_or(use_ctx, "cp.rho_floor", 1e-10);
    } else if (eff_df_mode == AIM_DF_MODE_ONLY) {
        cp_opt.rho_floor = 1e-4;
    }

    aim_multipole_approx_density_report mad_rep;
    memset(&mad_rep, 0, sizeof(mad_rep));

    const int32_t n_phases = 4 + ((compute_bie != AIM_H5_BIE_OFF && !eval_wfn->pair_unavailable) ? 1 : 0) +
                             ((wfn && !gdf_only && populate_integrals > 0) ? 1 : 0);
    aim_ctx_set_progress_phase(use_ctx, 1, n_phases);
    if (compute_bie != AIM_H5_BIE_OFF && eval_wfn->pair_unavailable && eval_wfn->xc_herm_bytes_refused) {
        char why[160];
        snprintf(why, sizeof(why), "basin interaction energies unavailable: exchange-mode Hermite tables need %.3g GB "
                 "(budget %.3g GB)", (double)eval_wfn->xc_herm_bytes_refused / 1e9,
                 (double)AIM_XC_HERM_MODE_BUDGET_BYTES / 1e9);
        aim_report_progress(use_ctx, "bie", 0.0, 0, 1, why);
    }
    aim_report_progress(use_ctx, "topology", 0.0, 0, 1, "starting critical-point search");
    aim_cp_search_report cp_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    aim_now_ts(&tc0);
    int32_t rc_cp = AIM_OK;
    if (eff_df_mode == AIM_DF_MODE_POLISH && gdf) {
        double *df_seeds = NULL;
        int32_t n_df_seeds = 0;
        (void)aim_h5_collect_df_seeds(use_ctx, gdf, &cp_opt, max_cps, &df_seeds, &n_df_seeds);
        aim_density_source wsrc;
        memset(&wsrc, 0, sizeof(wsrc));
        wsrc.eval = aim_h5_project_wfn_source_eval;
        wsrc.user = (void *)eval_wfn;
        wsrc.n_scratch = (aim_int)(10 * (eval_wfn->nao > 0 ? eval_wfn->nao : 1));
        wsrc.n_centers = nat;
        wsrc.center_xyz = eval_wfn->atom_xyz;
        wsrc.n_extra_seeds = n_df_seeds;
        wsrc.extra_seed_xyz = df_seeds;
        rc_cp = aim_search_critical_points_source(use_ctx, &wsrc, &cp_opt, max_cps, cps, &cp_rep);
        free(df_seeds);
    } else if (eff_df_mode == AIM_DF_MODE_ONLY) {
        rc_cp = aim_search_critical_points(use_ctx, eval_wfn, &cp_opt, max_cps, cps, &cp_rep);
    } else {
        rc_cp = aim_search_critical_points_multipole_approx_density(
            use_ctx, eval_wfn, &cp_opt, NULL, max_cps, cps, &cp_rep, &mad_rep);
    }
    aim_h5_retry_diffuse_cp_search(
        use_ctx, NULL, eval_wfn, NULL, eval_wfn->nelec, max_cps, cps, &cp_opt, &cp_rep, NULL, &rc_cp);
    aim_h5_resolve_spherical_shell_morse_bott(NULL, eval_wfn, cps, &cp_rep, &rc_cp);
    int32_t expected_euler = aim_h5_resolve_disconnected_components(NULL, eval_wfn, cps, &cp_rep, &rc_cp);
    aim_now_ts(&tc1);
    if (use_ctx && use_ctx->progress_fn) {
        char tbuf[96];
        (void)snprintf(tbuf, sizeof(tbuf), "%d CPs (%d,%d,%d,%d chi=%d)", (int)cp_rep.n_written,
                       (int)cp_rep.counts_nbrc[0], (int)cp_rep.counts_nbrc[1],
                       (int)cp_rep.counts_nbrc[2], (int)cp_rep.counts_nbrc[3], (int)cp_rep.euler);
        aim_report_progress(use_ctx, "topology", 1.0, 1, 1, tbuf);
    }
    if (rc_cp != AIM_OK && rc_cp != AIM_ERR_CONVERGE && rc_cp != AIM_ERR_RANGE) {
        free(cps); free(atoms); free(errs); free(energy_error_estimates);
        aim_h5_1c_bie_components_free(&bie_components);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        return rc_cp;
    }
    int32_t rc = aim_h5_write_topology(h5_path, cp_rep.n_written, cps, &cp_rep);
    if (rc == AIM_OK && n_cps_out) *n_cps_out = cp_rep.n_written;
    if (rc != AIM_OK) {
        free(cps); free(atoms); free(errs); free(energy_error_estimates);
        aim_h5_1c_bie_components_free(&bie_components);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        return rc;
    }

    aim_density_source df_src;
    memset(&df_src, 0, sizeof(df_src));
    if (gdf) (void)aim_gaussian_df_as_source(gdf, &df_src);

    aim_ctx_set_progress_phase(use_ctx, 2, n_phases);
    aim_report_progress(use_ctx, "approx", 0.0, 0, 2,
                        gdf_only ? "gaussian DF persistence" : "multipole surrogate");
    aim_now_ts(&ta0);
    int32_t dummy_st = AIM_OK;
    aim_multipole_approx_density *ap = (eff_df_mode == AIM_DF_MODE_ONLY)
        ? NULL : aim_multipole_approx_density_build_wfn(use_ctx, eval_wfn, NULL, &dummy_st);
    if (ap || gdf_only) {
        if (ap) rc = aim_h5_write_approx_density(h5_path, ap, &mad_rep, cp_rep.n_written, cps);
        aim_report_progress(use_ctx, "approx", 0.5, 1, 2, "persistence superbasins");
        int32_t max_pk = 32 * nat + 64;
        aim_persistence_peak *pks = (aim_persistence_peak *)calloc((size_t)max_pk, sizeof(aim_persistence_peak));
        aim_persistence_report prep;
        memset(&prep, 0, sizeof(prep));
        if (!pks && rc == AIM_OK) rc = AIM_ERR_NOMEM;
        if (pks && rc == AIM_OK) {
            int32_t rc_p = gdf_only
                ? aim_persistence_superbasins(
                      use_ctx, &df_src, NULL, NULL, NULL, cp_rep.n_written, cps, 0.0, 0.0, max_pk, pks, &prep)
                : aim_persistence_superbasins_wfn(
                      use_ctx, eval_wfn, NULL, NULL, 0.0, 0.0, max_pk, pks, &prep);
            if (rc_p == AIM_OK || rc_p == AIM_ERR_CONVERGE) {
                rc = aim_h5_write_persistence_tree(h5_path, prep.n_peaks, pks, &prep);
            }
        }
        free(pks);
    }
    aim_now_ts(&ta1);
    aim_report_progress(use_ctx, "approx", 1.0, 2, 2, NULL);

    aim_ctx_set_progress_phase(use_ctx, 3, n_phases);
    aim_report_progress(use_ctx, "paths", 0.0, 0, 1, "tracing bond & ring paths");
    aim_now_ts(&tp0);
    int32_t ias_status = AIM_OK;
    if (rc == AIM_OK) {
        aim_density_source wsrc;
        if (gdf_only) {
            wsrc = df_src;
        } else {
            memset(&wsrc, 0, sizeof(wsrc));
            wsrc.eval = aim_mad_wfn_eval;
            wsrc.user = (void *)eval_wfn;
            wsrc.n_scratch = 10 * (aim_int)(eval_wfn->nao > 0 ? eval_wfn->nao : 1);
            wsrc.n_centers = nat;
            wsrc.center_xyz = eval_wfn->atom_xyz;
        }
        rc = aim_h5_trace_source_paths_and_write(use_ctx, h5_path, &wsrc, nat, eval_wfn->atom_xyz, cp_rep.n_written, cps);
        if (rc == AIM_OK && opt.store_cartesian_ias) {
            ias_status = aim_h5_write_ias_rays(use_ctx, h5_path, &wsrc);
            if (ias_status != AIM_ERR_CONVERGE) rc = ias_status;
        }
    }
    aim_now_ts(&tp1);
    aim_report_progress(use_ctx, "paths", 1.0, 1, 1, NULL);

    const double eff_density_cutoff = (opt.density_cutoff > 0.0) ? opt.density_cutoff
        : ((eff_df_mode == AIM_DF_MODE_ONLY) ? 1e-4 : 1e-12);
    const double eff_population_tolerance = (opt.population_tolerance > 0.0) ? opt.population_tolerance
        : ((eff_df_mode == AIM_DF_MODE_ONLY) ? 5e-3
           : ((opt.n_selected_basins > 0) ? 5e-3 : 1e-4));

    if (rc != AIM_OK || opt.graph_only) {
        int32_t graph_status = (rc_cp != AIM_OK) ? rc_cp : ias_status;
        if (rc == AIM_OK) {
            rc = aim_h5_write_symmetry(h5_path, aim_sym_state_installed(use_ctx), sym_mode_run,
                                       aim_sym_certificate_count(use_ctx) - sym_cert0);
        }
        if (rc == AIM_OK && wfn && !gdf_only && populate_integrals > 0) {
            rc = aim_h5_populate_md_integrals(use_ctx, wfn, h5_path, (populate_integrals > 1) ? 1 : 0, 1,
                aim_ctx_param_f64_or(use_ctx, "ints.eri_threshold", 1e-13));
        }
        if (rc == AIM_OK) {
            rc = aim_h5_write_project_status(use_ctx, h5_path,
                graph_status == AIM_OK ? "graph_completed" : "graph_completed_with_warning",
                &t0, &opt, eff_df_mode, eff_density_cutoff, eff_population_tolerance);
        }
        if (ap) aim_multipole_approx_density_destroy(ap);
        free(cps); free(atoms); free(errs); free(energy_error_estimates);
        aim_h5_1c_bie_components_free(&bie_components);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        if (n_atoms_out) *n_atoms_out = 0;
        return rc != AIM_OK ? rc : graph_status;
    }

    if (opt.n_selected_basins <= 0) {
        int refused = 0;
        const int32_t refuse_rc = aim_h5_refuse_without_attractor(
            use_ctx, h5_path, &cp_rep, eval_wfn->nelec, &t0, &opt, eff_df_mode,
            eff_density_cutoff, eff_population_tolerance, &refused);
        if (refuse_rc != AIM_OK || refused) {
            if (ap) aim_multipole_approx_density_destroy(ap);
            free(cps); free(atoms); free(errs); free(energy_error_estimates);
            aim_h5_1c_bie_components_free(&bie_components);
            if (own_ctx) aim_ctx_destroy(own_ctx);
            aim_gaussian_df_destroy(gdf);
            aim_wfn_destroy(wfn);
            if (n_atoms_out) *n_atoms_out = 0;
            return refuse_rc != AIM_OK ? refuse_rc : AIM_ERR_UNSUPPORTED;
        }
    }

    aim_ctx_set_progress_phase(use_ctx, 4, n_phases);
    aim_report_progress(use_ctx, "basins", 0.0, 0, nat, "starting basin integration");
    int32_t try_bie = (compute_bie != AIM_H5_BIE_OFF) ? 1 : 0;
    int32_t got_bie = try_bie;
    int32_t n_out_basins = nat;
    int32_t rc_bas = AIM_OK;
    /* the partition of the energy of the rows: the ray integrator (a subset, a molecule of two atoms with a maximum on
     * each) gives the punctured-Maxwell one; the topological integrator below the component sum */
    const char *bie_partition = AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY;
    aim_now_ts(&tb0);
    int32_t n_real_atoms = 0;
    for (int32_t a = 0; a < nat; ++a) {
        if (eval_wfn->atomic_Z[a] > 0.0) ++n_real_atoms;
    }
    const int32_t has_nna = (cp_rep.counts_nbrc[0] > n_real_atoms) ? 1 : 0;
    const int32_t hollow_ecp = aim_h5_wfn_is_hollow_ecp(eval_wfn);
    const int topological_route_required =
        eval_wfn->nelec <= 1e-14 || gdf_only || opt.density_cutoff > 0.0 ||
        ((!hollow_ecp) &&
         (((cp_rep.euler == 1 || expected_euler >= 2) &&
           (cp_rep.counts_nbrc[0] != nat || n_real_atoms != nat)) ||
          ((cp_rep.euler == 1 || expected_euler >= 2) && (nat > 2 || eval_wfn->n_hcenters >= 64)))) ||
        (hollow_ecp && try_bie && (nat > 2 || eval_wfn->n_hcenters >= 64) &&
         (cp_rep.euler == 1 || expected_euler >= 2) && cp_rep.n_degenerate == 0);
    int32_t p2_ray_eligible = 0;
    int32_t p2_legacy_one_to_one = 0;
    int32_t p2_ray_gate_status = AIM_OK;
    const int p2_route_requested = bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_PUNCTURED_MAXWELL_RAY ||
        (bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_AUTO && compute_bie != AIM_H5_BIE_OFF);
    if (p2_route_requested && opt.n_selected_basins <= 0) {
        if (eval_wfn->nelec <= 1e-14 || gdf_only || opt.density_cutoff > 0.0 || eval_wfn->pair_unavailable ||
            eval_wfn->n_edf != 0 || eval_wfn->wfx_is_spinor || eval_wfn->xc_trunc_residual != 0.0 ||
            aim_h5_h5_has_ecp_pseudopotential(h5_path)) {
            p2_ray_gate_status = AIM_ERR_UNSUPPORTED;
        } else if (!topological_route_required) {
            /* Preserve the existing supported low-centre route. Its direct ray evaluator retains the established
             * local basin-capture checks; the complete project map is required for the newly admitted polyatomic route. */
            p2_ray_eligible = 1;
            p2_legacy_one_to_one = 1;
            for (int32_t a = 0; a < nat; ++a) {
                if (!(eval_wfn->atomic_Z[a] > 0.0) || aim_wfn_center_role(eval_wfn, a) != AIM_CENTER_NUCLEUS) {
                    p2_ray_eligible = 0;
                    p2_ray_gate_status = AIM_ERR_UNSUPPORTED;
                    break;
                }
            }
            if (p2_ray_eligible && cp_rep.euler == 1 && cp_rep.n_written == cp_rep.n_found &&
                cp_rep.n_degenerate == 0) {
                int32_t legacy_map = 0;
                const int32_t map_status = aim_h5_p2_legacy_map_is_one_to_one(
                    eval_wfn, &cp_rep, cps, use_ctx, &legacy_map);
                if (map_status != AIM_OK) {
                    p2_ray_gate_status = map_status;
                    p2_ray_eligible = 0;
                } else {
                    p2_legacy_one_to_one = legacy_map;
                }
            }
        } else if (hollow_ecp) {
            p2_ray_gate_status = AIM_ERR_UNSUPPORTED;
        } else {
            p2_ray_gate_status = aim_h5_p2_ray_attractor_map(
                eval_wfn, &cp_rep, cps, rc_cp, expected_euler, use_ctx,
                &p2_ray_eligible, &p2_legacy_one_to_one);
        }
    }
    int32_t bie_status_code = compute_bie == AIM_H5_BIE_OFF ? 0 : 1; /* 0: not requested; 1: pending; 2: unavailable */
    char bie_status_reason[128] = {0};
    /* A Kohn-Sham model has the canonical punctured-Maxwell partition (the semilocal energy density is one more term of
     * the field energy density located in each basin); the component sum is not defined for it, and is refused by name
     * rather than computed without that term (CONVENTIONS.md 4.11.14) */
    const int ks_component_sum_refused = eval_wfn->ks_defined && try_bie &&
        bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_TOPOLOGICAL_COMPONENT_SUM;
    if (ks_component_sum_refused) {
        p2_ray_gate_status = AIM_ERR_UNSUPPORTED;
        (void)snprintf(bie_status_reason, sizeof(bie_status_reason), "ks_component_sum_partition_unsupported");
    }
    /* The rays need a complete list of isolated critical points; the flow needs the maxima only. A supported state whose
     * graph the gate cannot accept (rings of minima in LiF) has its field energy integrated on the flow. */
    const int field_flow_supported = aim_h5_field_flow_supported(eval_wfn, &cp_rep, cps, use_ctx);
    int p2_field_flow = p2_route_requested && opt.n_selected_basins <= 0 && !p2_ray_eligible && try_bie &&
        !ks_component_sum_refused && p2_ray_gate_status == AIM_ERR_CONVERGE && field_flow_supported;
    if (p2_route_requested && opt.n_selected_basins <= 0 && !p2_ray_eligible && !p2_field_flow &&
        (p2_ray_gate_status == AIM_ERR_UNSUPPORTED || p2_ray_gate_status == AIM_ERR_CONVERGE)) {
        aim_h5_p2_ray_gate_reason(eval_wfn, h5_path, gdf_only != NULL, opt.density_cutoff,
                                        p2_ray_gate_status, bie_status_reason, sizeof(bie_status_reason));
        if (compute_bie == AIM_H5_BIE_AUTO && bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_AUTO) {
            /* BIE_AUTO keeps the valid topology/population route, but it does not silently switch to the historical
             * component-sum energy partition when the canonical route cannot be established. */
            bie_status_code = 2; /* unavailable */
            try_bie = 0;
            got_bie = 0;
        }
    }
    int strict_p2_gate_refusal = ks_component_sum_refused ||
        (p2_route_requested && opt.n_selected_basins <= 0 && !p2_ray_eligible && !p2_field_flow &&
         (bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_PUNCTURED_MAXWELL_RAY ||
          compute_bie == AIM_H5_BIE_ON));
    int p2_general_regional = p2_ray_eligible && !p2_legacy_one_to_one && opt.n_selected_basins <= 0;
    int p2_regional_retried = 0;
    int32_t bie_budget_default = 0;
    const double bie_budget_s = try_bie ? aim_h5_bie_budget_begin(use_ctx, compute_bie, &bie_budget_default) : 0.0;
p2_route_retry:
    if (p2_ray_gate_status != AIM_OK && p2_ray_gate_status != AIM_ERR_UNSUPPORTED &&
        p2_ray_gate_status != AIM_ERR_CONVERGE) {
        rc_bas = p2_ray_gate_status;
    } else if (bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_TOPOLOGICAL_COMPONENT_SUM &&
        opt.n_selected_basins > 0) {
        rc_bas = AIM_ERR_UNSUPPORTED;
    } else if (strict_p2_gate_refusal) {
        rc_bas = AIM_ERR_UNSUPPORTED;
    } else if (opt.n_selected_basins > 0 && opt.selected_basins != NULL) {
        if (opt.n_selected_basins > max_basins) {
            if (ap) aim_multipole_approx_density_destroy(ap);
            free(cps); free(atoms); free(errs); free(energy_error_estimates);
            aim_h5_1c_bie_components_free(&bie_components);
            if (own_ctx) aim_ctx_destroy(own_ctx);
            aim_gaussian_df_destroy(gdf);
            aim_wfn_destroy(wfn);
            return AIM_ERR_RANGE;
        }
        int64_t mr = aim_h5_scaled_count(96, opt.scale_factor, 32, 512);
        /* CONVENTIONS.md K3. The rows are the nuclei that were asked for, once each. A nucleus that owns no attractor has
         * no basin to integrate: it lies inside the basin of the attractor that the steepest ascent from it reaches, so
         * that basin is integrated too (its nucleus is added to the rows) and holds the charge of the nucleus, whose
         * own row stays empty, as in the full table (aim_k3_hold_nucleus_rows). Without a maximum in the search every
         * nucleus is integrated as it was. */
        int32_t *host_nuc = (int32_t *)malloc((size_t)nat * sizeof(int32_t));
        int32_t *row_atom = (int32_t *)malloc((size_t)max_basins * sizeof(int32_t));
        if (!host_nuc || !row_atom) {
            free(host_nuc); free(row_atom);
            if (ap) aim_multipole_approx_density_destroy(ap);
            free(cps); free(atoms); free(errs); free(energy_error_estimates);
            aim_h5_1c_bie_components_free(&bie_components);
            if (own_ctx) aim_ctx_destroy(own_ctx);
            aim_gaussian_df_destroy(gdf);
            aim_wfn_destroy(wfn);
            return AIM_ERR_NOMEM;
        }
        for (int32_t a = 0; a < nat; ++a) host_nuc[a] = -2;
        {
            int32_t n_att = 0;
            double *att_xyz = (double *)malloc(3u * (size_t)(cp_rep.n_written > 0 ? cp_rep.n_written : 1) * sizeof(double));
            for (int32_t i = 0; att_xyz && i < cp_rep.n_written; ++i) {
                if (cps[i].type != AIM_CP_ATTRACTOR) continue;
                memcpy(att_xyz + 3u * (size_t)n_att, cps[i].xyz, 3u * sizeof(double));
                ++n_att;
            }
            if (att_xyz && n_att >= 1) {
                aim_density_source hsrc;
                memset(&hsrc, 0, sizeof(hsrc));
                hsrc.eval = aim_h5_project_wfn_source_eval;
                hsrc.user = (void *)eval_wfn;
                hsrc.n_scratch = (aim_int)(eval_wfn->nao > 0 ? eval_wfn->nao : 1) * 10;
                hsrc.n_centers = nat;
                hsrc.center_xyz = eval_wfn->atom_xyz;
                if (aim_flow_nuclear_hosts(&hsrc, n_att, att_xyz, nat, eval_wfn->atom_xyz, eval_wfn->atomic_Z,
                                           host_nuc) != AIM_OK) {
                    for (int32_t a = 0; a < nat; ++a) host_nuc[a] = -2;
                }
            }
            free(att_xyz);
        }
        int32_t n_rows = 0;
        for (int32_t si = 0; si < opt.n_selected_basins && rc_bas == AIM_OK; ++si) {
            if (opt.selected_basins[si] < 1 || opt.selected_basins[si] > nat) {
                rc_bas = AIM_ERR_ARG;
                break;
            }
            const int32_t a0 = opt.selected_basins[si] - 1;
            int32_t listed = 0;
            for (int32_t r = 0; r < n_rows; ++r) if (row_atom[r] == a0) listed = 1;
            if (!listed) row_atom[n_rows++] = a0;
        }
        for (int32_t r = 0; rc_bas == AIM_OK && r < n_rows; ++r) {
            const int32_t h = host_nuc[row_atom[r]];
            if (h < 0) continue;
            int32_t listed = 0;
            for (int32_t q = 0; q < n_rows; ++q) if (row_atom[q] == h) listed = 1;
            if (!listed) row_atom[n_rows++] = h;
        }
        /* and the nuclei that those basins hold, so that the table names the multi-nuclear basin */
        for (int32_t a = 0; rc_bas == AIM_OK && a < nat; ++a) {
            const int32_t h = host_nuc[a];
            if (h < 0) continue;
            int32_t host_listed = 0, listed = 0;
            for (int32_t q = 0; q < n_rows; ++q) {
                if (row_atom[q] == h) host_listed = 1;
                if (row_atom[q] == a) listed = 1;
            }
            if (host_listed && !listed) row_atom[n_rows++] = a;
        }
        n_out_basins = n_rows;
        for (int32_t si = 0; si < n_rows && rc_bas != AIM_ERR_ARG; ++si) {
            const int32_t a0 = row_atom[si];
            if (host_nuc[a0] != -2) {
                /* held, or on a zero-flux surface: no basin of its own to integrate */
                aim_k3_empty_nucleus_row(a0, eval_wfn->atomic_Z[a0], &eval_wfn->atom_xyz[3 * (size_t)a0], 1, &atoms[si]);
                memset(&errs[si], 0, sizeof(errs[si]));
                continue;
            }
            aim_basin_report rep;
            memset(&rep, 0, sizeof(rep));
            int32_t rca = aim_integrate_atom_adaptive(use_ctx, eval_wfn, a0, eff_population_tolerance, 1e-2, mr, try_bie, &atoms[si], &rep);
            if (rca == AIM_ERR_UNSUPPORTED && compute_bie == AIM_H5_BIE_AUTO &&
                bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_AUTO) {
                got_bie = 0;
                try_bie = 0;
                bie_status_code = 2;
                aim_h5_p2_ray_gate_reason(eval_wfn, h5_path, gdf_only != NULL, opt.density_cutoff,
                                                AIM_ERR_UNSUPPORTED, bie_status_reason, sizeof(bie_status_reason));
                rca = aim_integrate_atom_adaptive(use_ctx, eval_wfn, a0, eff_population_tolerance, 1e-2, mr, 0, &atoms[si], &rep);
            }
            if (rca != AIM_OK && rca != AIM_ERR_CONVERGE) {
                rc_bas = rca;
                break;
            }
            if (rca == AIM_ERR_CONVERGE) rc_bas = AIM_ERR_CONVERGE;
            errs[si].radial_error_N = rep.radial_error_N;
            errs[si].radial_error_L = rep.radial_error_L;
            errs[si].n_points = rep.n_points;
            errs[si].n_unconverged_panels = rep.n_unconverged_panels;
            if (got_bie) {
                radial_error_E_estimate[si] = rep.radial_error_E;
                angular_error_E_estimate[si] = rep.angular_error_E;
            }
        }
        if (rc_bas == AIM_OK || rc_bas == AIM_ERR_CONVERGE) {
            for (int32_t si = 0; si < n_rows; ++si) {
                if (host_nuc[row_atom[si]] == -2) continue;
                if (!got_bie) atoms[si].V_BIE = atoms[si].E_BIE = NAN;
                if (got_bie) radial_error_E_estimate[si] = angular_error_E_estimate[si] = 0.0;
            }
            aim_k3_hold_nucleus_rows(nat, eval_wfn->atomic_Z, host_nuc, n_rows, atoms);
        }
        free(host_nuc);
        free(row_atom);
    } else if (p2_field_flow) {
        bie_partition = AIM_H5_FIELD_FLOW_PARTITION;
        int32_t no_component_sum = 0;
        rc_bas = aim_h5_run_1c_topological_bk(
            use_ctx, eval_wfn, &cp_opt, has_nna, opt.scale_factor, eff_density_cutoff,
            eff_population_tolerance, 0, &no_component_sum, max_basins,
            atoms, errs, NULL, &n_out_basins, opt.force_c1_symmetry, NULL,
            radial_error_E_estimate, angular_error_E_estimate);
        got_bie = 1;
    } else if (p2_general_regional) {
        /* The regional ray cubature counts traced rays, including angular refinement. */
        const int64_t mr = aim_ctx_param_i64_or(use_ctx, "basin.max_rays", 400000);
        int32_t regional_rows = 0;
        const aim_sym_state *regional_state = aim_sym_state_installed(use_ctx);
        const aim_sym_group *regional_group = NULL;
        if (regional_state && regional_state->kind == AIM_SYM_KIND_WFN && regional_state->object == eval_wfn &&
            regional_state->certificate_kind >= AIM_SYM_CERT_SAMPLING && regional_state->n_used > 1)
            regional_group = &regional_state->used;
        rc_bas = aim_integrate_wfn_regional_adaptive(
            use_ctx, eval_wfn, regional_group, cps, &cp_rep, eff_population_tolerance, 1e-2, mr, max_basins,
            AIM_WFN_REGIONAL_TOL_TOTAL_BUDGET, atoms, NULL, errs, radial_error_E_estimate,
            angular_error_E_estimate, &regional_rows, NULL);
        n_out_basins = regional_rows;
        got_bie = try_bie;
        if (got_bie) bie_partition = AIM_BIE_PARTITION_PUNCTURED_MAXWELL_RAY;
    } else if (eval_wfn->nelec <= 1e-14) {
        bie_partition = AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM; /* only the nuclear halves are there */
        for (int32_t a = 0; a < nat; ++a) {
            double vnn_a = aim_h5_vnn_half_wfn(eval_wfn, a);
            atoms[a].atom_index = a;
            atoms[a].nuclear_charge = eval_wfn->atomic_Z[a];
            memcpy(atoms[a].center, &eval_wfn->atom_xyz[3 * a], 3 * sizeof(double));
            atoms[a].q = eval_wfn->atomic_Z[a];
            atoms[a].volume = NAN;
            atoms[a].V_BIE = got_bie ? vnn_a : NAN;
            atoms[a].reserved_energy = NAN;
            atoms[a].E_BIE = got_bie ? vnn_a : NAN;
            atoms[a].lambda_loc = NAN;
        }
    } else if (bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_TOPOLOGICAL_COMPONENT_SUM ||
               (bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_AUTO && topological_route_required &&
                !p2_ray_eligible)) {
        bie_partition = AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM;
        int32_t mode_flag = (compute_bie == AIM_H5_BIE_ON ||
                             bie_partition_selection != AIM_H5_BIE_PARTITION_SELECT_AUTO) ? -1 : got_bie;
        int32_t saved_has_guide = use_ctx->has_guide;
        aim_density_source saved_guide = use_ctx->guide;
        aim_density_source ap_gsrc;
        if (!saved_has_guide && !gdf_only && eff_df_mode == AIM_DF_MODE_POLISH && gdf && nat > 1) {
            use_ctx->guide = df_src;
            use_ctx->has_guide = 1;
        } else if (!saved_has_guide && ap && nat > 1 && eval_wfn->nao >= 256 &&
                   aim_multipole_approx_density_as_source(ap, &ap_gsrc) == AIM_OK) {
            use_ctx->guide = ap_gsrc;
            use_ctx->has_guide = 1;
        }
        rc_bas = aim_h5_run_1c_topological_bk(
            use_ctx, eval_wfn, &cp_opt, has_nna, opt.scale_factor, eff_density_cutoff,
            eff_population_tolerance, try_bie, &mode_flag, max_basins,
            atoms, errs, &bie_components, &n_out_basins, opt.force_c1_symmetry, gdf_only, NULL, NULL);
        use_ctx->has_guide = saved_has_guide;
        use_ctx->guide = saved_guide;
        got_bie = mode_flag;
    } else {
        int32_t saved_has_guide = use_ctx->has_guide;
        aim_density_source saved_guide = use_ctx->guide;
        aim_density_source ap_gsrc_ray;
        if (!saved_has_guide && eff_df_mode == AIM_DF_MODE_POLISH && gdf && nat > 1) {
            use_ctx->guide = df_src;
            use_ctx->has_guide = 1;
        } else if (!saved_has_guide && ap && nat > 1 && eval_wfn->nao >= 256 &&
                   aim_multipole_approx_density_as_source(ap, &ap_gsrc_ray) == AIM_OK) {
            use_ctx->guide = ap_gsrc_ray;
            use_ctx->has_guide = 1;
        }
        rc_bas = aim_integrate_basins_tol_estimates(
            use_ctx, eval_wfn, eff_population_tolerance, 1e-4, try_bie, atoms, errs,
            radial_error_E_estimate, angular_error_E_estimate);
        if (rc_bas == AIM_ERR_UNSUPPORTED && compute_bie == AIM_H5_BIE_AUTO &&
            bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_AUTO) {
            got_bie = 0;
            try_bie = 0;
            bie_status_code = 2;
            aim_h5_p2_ray_gate_reason(eval_wfn, h5_path, gdf_only != NULL, opt.density_cutoff,
                                            AIM_ERR_UNSUPPORTED, bie_status_reason, sizeof(bie_status_reason));
            rc_bas = aim_integrate_basins_tol_estimates(
                use_ctx, eval_wfn, eff_population_tolerance, 1e-4, 0, atoms, errs,
                radial_error_E_estimate, angular_error_E_estimate);
        }
        use_ctx->has_guide = saved_has_guide;
        use_ctx->guide = saved_guide;
        if (rc_bas == AIM_ERR_CONVERGE && bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_AUTO &&
            !p2_ray_eligible &&
            (cp_rep.euler == 1 || expected_euler >= 2) &&
            (!hollow_ecp || (try_bie && cp_rep.n_degenerate == 0))) {
            for (int32_t a = 0; a < max_basins; ++a) {
                radial_error_E_estimate[a] = NAN;
                angular_error_E_estimate[a] = NAN;
            }
            bie_partition = AIM_BIE_PARTITION_TOPOLOGICAL_COMPONENT_SUM;
            int32_t mode_flag = (compute_bie == AIM_H5_BIE_ON) ? -1 : got_bie;
            aim_density_source ap_gsrc;
            if (!saved_has_guide && eff_df_mode == AIM_DF_MODE_POLISH && gdf && nat > 1) {
                use_ctx->guide = df_src;
                use_ctx->has_guide = 1;
            } else if (!saved_has_guide && ap && nat > 1 && eval_wfn->nao >= 256 &&
                       aim_multipole_approx_density_as_source(ap, &ap_gsrc) == AIM_OK) {
                use_ctx->guide = ap_gsrc;
                use_ctx->has_guide = 1;
            }
            rc_bas = aim_h5_run_1c_topological_bk(
                use_ctx, eval_wfn, &cp_opt, has_nna, opt.scale_factor, eff_density_cutoff,
                eff_population_tolerance, try_bie, &mode_flag, max_basins,
                atoms, errs, &bie_components, &n_out_basins, opt.force_c1_symmetry, NULL, NULL, NULL);
            use_ctx->has_guide = saved_has_guide;
            use_ctx->guide = saved_guide;
            got_bie = mode_flag;
        }
    }
    /* The stage ran past its budget: the owner traces after the deadline were answered unresolved, so the BIE of any route
     * is not converged (and the populations that came with it are not either). Or the regional ray route refused the
     * topology with a reason (the integrator's own detail, e.g. a left-handed wedge frame at the centre of a tetrahedron
     * whose held nuclei share one basin). Either way the run ends in a named outcome and not in a bare status: an
     * automatic request keeps the topology and the populations of the K3 route and records the BIE as unavailable with the
     * reason; an explicit request is refused by name. */
    if (p2_general_regional && field_flow_supported && !p2_regional_retried && rc_bas == AIM_ERR_UNSUPPORTED && try_bie &&
        !aim_h5_bie_budget_hit(use_ctx)) {
        p2_general_regional = 0;
        p2_field_flow = 1;
        rc_bas = AIM_OK;
        goto p2_route_retry;
    }
    if (p2_field_flow && rc_bas != AIM_OK && !aim_h5_bie_budget_hit(use_ctx) && compute_bie == AIM_H5_BIE_AUTO &&
        bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_AUTO && (rc_bas == AIM_ERR_CONVERGE || rc_bas == AIM_ERR_UNSUPPORTED)) {
        /* an automatic run keeps its populations, which the flow without the field energy gives */
        (void)snprintf(bie_status_reason, sizeof(bie_status_reason), "field_flow_not_converged");
        for (int32_t a = 0; a < max_basins; ++a) radial_error_E_estimate[a] = angular_error_E_estimate[a] = NAN;
        bie_status_code = 2;
        try_bie = got_bie = 0;
        p2_field_flow = 0;
        p2_ray_eligible = 0;
        rc_bas = AIM_OK;
        goto p2_route_retry;
    }
    const int bie_budget_hit = !p2_regional_retried && rc_bas != AIM_ERR_NOMEM && aim_h5_bie_budget_hit(use_ctx);
    use_ctx->bie_deadline_ns = 0; /* the stage is over; later stages and a retry are not budgeted */
    if (!p2_regional_retried && (((p2_general_regional || p2_field_flow) && rc_bas == AIM_ERR_UNSUPPORTED) || bie_budget_hit)) {
        const char *detail = aim_last_error_detail();
        if (bie_budget_hit)
            aim_h5_bie_budget_reason(bie_status_reason, sizeof(bie_status_reason), bie_budget_s, bie_budget_default);
        else
            (void)snprintf(bie_status_reason, sizeof(bie_status_reason), "%s%s%.96s",
                           p2_field_flow ? "field_flow_refused" : "regional_ray_route_refused",
                           (detail && detail[0]) ? ": " : "", (detail && detail[0]) ? detail : "");
        p2_regional_retried = 1;
        if (compute_bie == AIM_H5_BIE_AUTO && bie_partition_selection == AIM_H5_BIE_PARTITION_SELECT_AUTO) {
            bie_status_code = 2; /* unavailable */
            try_bie = 0;
            got_bie = 0;
            p2_general_regional = 0;
            p2_field_flow = 0;
            p2_ray_eligible = 0;
            for (int32_t a = 0; a < max_basins; ++a) radial_error_E_estimate[a] = angular_error_E_estimate[a] = NAN;
            rc_bas = AIM_OK;
            goto p2_route_retry;
        }
        strict_p2_gate_refusal = 1;
        p2_ray_gate_status = AIM_ERR_UNSUPPORTED;
        rc_bas = AIM_ERR_UNSUPPORTED; /* routed to the refusal below, which names the reason */
    }
    if (ap) aim_multipole_approx_density_destroy(ap);
    aim_now_ts(&tb1);
    if (rc_bas != AIM_OK && rc_bas != AIM_ERR_CONVERGE) {
        if (strict_p2_gate_refusal) {
            char refusal[256];
            const char *code = p2_ray_gate_status == AIM_ERR_CONVERGE
                ? "canonical_bie_topology_unverified" : "canonical_bie_unsupported";
            if (ks_component_sum_refused) {
                (void)snprintf(refusal, sizeof(refusal),
                               "the component-sum partition does not cover a Kohn-Sham model: %s", bie_status_reason);
            } else {
                (void)snprintf(refusal, sizeof(refusal),
                               "canonical punctured-Maxwell BIE route refused: %s",
                               bie_status_reason[0] ? bie_status_reason : "route_not_supported");
            }
            const int32_t refuse_rc = aim_h5_refuse_partition(
                use_ctx, h5_path, code, refusal, &t0, &opt, eff_df_mode,
                eff_density_cutoff, eff_population_tolerance);
            if (refuse_rc == AIM_OK) {
                const char *status = p2_ray_gate_status == AIM_ERR_CONVERGE
                    ? "convergence_unresolved" : "unsupported";
                const int32_t status_rc = aim_h5_write_bie_status(h5_path, status, bie_status_reason);
                if (status_rc != AIM_OK) rc_bas = status_rc;
                else rc_bas = (p2_ray_gate_status == AIM_ERR_CONVERGE) ? AIM_ERR_CONVERGE : AIM_ERR_UNSUPPORTED;
            } else {
                rc_bas = refuse_rc;
            }
        }
        free(cps); free(atoms); free(errs); free(energy_error_estimates);
        aim_h5_1c_bie_components_free(&bie_components);
        if (own_ctx) aim_ctx_destroy(own_ctx);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        return rc_bas;
    }
    {
        int64_t aom_mode = aim_ctx_param_i64_or(use_ctx, "obs.aom_mode", 0);
        int32_t aom_max_atoms = (int32_t)aim_ctx_param_i64_or(use_ctx, "obs.aom_max_atoms", 24);
        int32_t aom_max_orbitals = (int32_t)aim_ctx_param_i64_or(use_ctx, "obs.aom_max_orbitals", 200);
        /* the automatic AOM stage keeps to determinants and one-electron states; the exact pair density of a correlated state is asked
         * for (obs.aom_mode = 1), as aim_compute_aom_localization takes it from 1.1.1 */
        const int aom_correlated = wfn && !wfn->xc_is_det_exchange && wfn->nelec > 1.0 + 1e-6;
        int run_aom = (aom_mode == 1) ||
                      (aom_mode == 0 && !aom_correlated && nat <= aom_max_atoms && wfn && wfn->n_no <= aom_max_orbitals);
        if (wfn && !gdf_only && run_aom && wfn->n_no > 0 && wfn->nelec > 1e-14 && n_out_basins == nat) {
            aim_aom_atom_result *aom_res = (aim_aom_atom_result *)calloc((size_t)nat, sizeof(aim_aom_atom_result));
            double *aom_mat = (double *)calloc((size_t)nat * (size_t)wfn->n_no * (size_t)wfn->n_no, sizeof(double));
            double *del_mat = (double *)calloc((size_t)nat * (size_t)nat, sizeof(double));
            if (aom_res && aom_mat && del_mat &&
                aim_compute_aom_localization(use_ctx, wfn, nat, atoms,
                                             aom_res, aom_mat, del_mat, NULL) == AIM_OK) {
                for (int32_t a = 0; a < nat; ++a) {
                    atoms[a].lambda_loc = aom_res[a].lambda_loc;
                }
                (void)aim_h5_write_localization_and_aromaticity(
                    h5_path, nat, wfn->n_no, aom_res, aom_mat, del_mat, NULL, 0, NULL);
            }
            free(aom_res);
            free(aom_mat);
            free(del_mat);
        }
    }
    rc = aim_h5_write_basins_with_energy_errors(
        h5_path, n_out_basins, atoms, errs, got_bie, radial_error_E_estimate, angular_error_E_estimate);
    if (rc == AIM_OK && n_atoms_out) *n_atoms_out = n_out_basins;

    if (rc == AIM_OK && got_bie) {
        double *e_intra = (double *)malloc((size_t)n_out_basins * sizeof(double));
        if (!e_intra) {
            rc = AIM_ERR_NOMEM;
        } else {
            for (int32_t a = 0; a < n_out_basins; ++a) e_intra[a] = atoms[a].E_BIE;
            aim_h5_bie_data bie_d;
            memset(&bie_d, 0, sizeof(bie_d));
            bie_d.n_atoms = n_out_basins;
            bie_d.is_four_component = 0;
            bie_d.e_intra = e_intra;
            rc = aim_h5_write_bie(h5_path, &bie_d);
            free(e_intra);
            if (rc == AIM_OK && bie_components.n_basins > 0) {
                rc = aim_h5_write_1c_bie_components(h5_path, &bie_components);
            }
            if (rc == AIM_OK && wfn) {
                double e_ext = 0.0;
                int32_t n_ext = 0;
                if (aim_wfn_external_charge_self_energy(wfn, &e_ext, &n_ext) == AIM_OK && n_ext > 0) {
                    rc = aim_h5_write_external_charge_self_energy(h5_path, e_ext, n_ext);
                }
            }
        }
    }
    /* every table of energies names its partition; a project without them has none */
    if (rc == AIM_OK) rc = aim_h5_write_bie_partition(h5_path, got_bie ? bie_partition : NULL) == AIM_ERR_IO
                                ? AIM_ERR_IO : AIM_OK;

    if (rc == AIM_OK) {
        const char *stored_bie_status = "not_requested";
        const char *stored_bie_reason = "bie_disabled";
        if (compute_bie != AIM_H5_BIE_OFF) {
            if (got_bie && rc_bas == AIM_ERR_CONVERGE) {
                stored_bie_status = "convergence_unresolved";
                stored_bie_reason = "basin_quadrature_unconverged";
            } else if (got_bie) {
                stored_bie_status = "available";
                stored_bie_reason = "";
            } else if (bie_status_code == 2) {
                stored_bie_status = p2_ray_gate_status == AIM_ERR_CONVERGE
                    ? "convergence_unresolved" : "unavailable";
                stored_bie_reason = bie_status_reason[0] ? bie_status_reason : "canonical_route_unavailable";
            } else {
                stored_bie_status = "unavailable";
                aim_h5_p2_ray_gate_reason(eval_wfn, h5_path, gdf_only != NULL, opt.density_cutoff,
                                                AIM_ERR_UNSUPPORTED, bie_status_reason, sizeof(bie_status_reason));
                stored_bie_reason = bie_status_reason[0] ? bie_status_reason : "canonical_route_unavailable";
            }
        }
        rc = aim_h5_write_bie_status(h5_path, stored_bie_status, stored_bie_reason);
    }

    if (rc == AIM_OK && wfn && !gdf_only && populate_integrals > 0) {
        aim_ctx_set_progress_phase(use_ctx, n_phases, n_phases);
        const int64_t t_ints = aim_sym_now_ns();
        rc = aim_h5_populate_md_integrals(use_ctx, wfn, h5_path, (populate_integrals > 1) ? 1 : 0, 1,
            aim_ctx_param_f64_or(use_ctx, "ints.eri_threshold", 1e-13));
        aim_sym_stage_add(use_ctx, AIM_SYM_STAGE_INTS, t_ints);
    }

    aim_now_ts(&t1);
    double wall_s = aim_h5_elapsed_sec(&t0, &t1);
    if (rc == AIM_OK) {
        rc = aim_h5_write_symmetry(h5_path, aim_sym_state_installed(use_ctx), sym_mode_run,
                                   aim_sym_certificate_count(use_ctx) - sym_cert0);
    }
    if (rc == AIM_OK) {
        rc = aim_h5_write_debug_telemetry(
            h5_path, &cp_rep, &mad_rep, 0, aim_ctx_num_threads(use_ctx),
            aim_h5_elapsed_sec(&tc0, &tc1), aim_h5_elapsed_sec(&ta0, &ta1),
            aim_h5_elapsed_sec(&tp0, &tp1), aim_h5_elapsed_sec(&tb0, &tb1), wall_s, NULL);
    }
    if (rc == AIM_OK) rc = aim_h5_write_stage_times(h5_path, use_ctx);

    if (rc == AIM_OK) {
        int complete = rc_cp == AIM_OK && rc_bas == AIM_OK && ias_status == AIM_OK;
        rc = aim_h5_write_project_status(
            use_ctx, h5_path, complete ? "completed" : "completed_with_warning",
            &t0, &opt, eff_df_mode, eff_density_cutoff, eff_population_tolerance);
    }

    free(cps); free(atoms); free(errs); free(energy_error_estimates);
    aim_h5_1c_bie_components_free(&bie_components);
    if (own_ctx) aim_ctx_destroy(own_ctx);
    aim_gaussian_df_destroy(gdf);
    aim_wfn_destroy(wfn);
    if (rc != AIM_OK) return rc;
    if (eff_df_mode == AIM_DF_MODE_ONLY) {
        if (rc_bas != AIM_OK && rc_bas != AIM_ERR_CONVERGE) return rc_bas;
        if (rc_cp != AIM_OK && rc_cp != AIM_ERR_CONVERGE) return rc_cp;
        if (ias_status != AIM_OK && ias_status != AIM_ERR_CONVERGE) return ias_status;
        return AIM_OK;
    }
    if (rc_bas != AIM_OK) return rc_bas;
    return rc_cp != AIM_OK ? rc_cp : ias_status;
}

/* The run owns the symmetry state of the context while it lasts: it is built after the load, installed for the stages,
 * and removed with the run's mode override when the run ends, so that a later call on the same context starts clean. */
static int32_t aim_h5_run_project_selected_core(
    aim_ctx *ctx, const char *h5_path, const aim_h5_project_options *options_opt,
    const char *requested_selector, aim_h5_selector_report *selector_report,
    int32_t *n_cps_out, int32_t *n_atoms_out)
{
    if (ctx) {
        aim_sym_state_clear(ctx);
        ctx->bie_deadline_ns = 0;
    }
    int32_t rc = aim_h5_run_project_selected_core_impl(
        ctx, h5_path, options_opt, requested_selector, selector_report, n_cps_out, n_atoms_out);
    if (ctx) {
        aim_sym_run_mode_set(ctx, -1);
        aim_sym_state_clear(ctx);
        ctx->bie_deadline_ns = 0; /* a later call on the context has no stage of this run */
    }
    return rc;
}

int32_t aim_h5_run_project_selected(
    aim_ctx *ctx, const char *h5_path, const aim_h5_project_options *options_opt,
    const char *requested_selector_opt, aim_h5_selector_report *selector_report_opt,
    int32_t *n_cps_out, int32_t *n_atoms_out)
{
    aim_h5_selector_report report;
    memset(&report, 0, sizeof(report));
    int32_t rc = aim_h5_run_project_selected_core(
        ctx, h5_path, options_opt, requested_selector_opt, &report, n_cps_out, n_atoms_out);
    if (selector_report_opt) *selector_report_opt = report;
    if (rc == AIM_OK) {
        aim_h5_project_options meta_options;
        memset(&meta_options, 0, sizeof(meta_options));
        if (options_opt) meta_options = *options_opt;
        else meta_options.compute_bie = AIM_H5_BIE_AUTO;
        if (meta_options.scale_factor <= 0.0) meta_options.scale_factor = 1.0;
        rc = aim_h5_write_selector_result(h5_path, &meta_options, &report);
    }
    /* The stamp of the run in the theory census (CONVENTIONS.md 4.13), written whatever the outcome, a refusal included:
     * it is metadata of the run, read from the records of the container, and it never changes the result. */
    (void)aim_h5_write_theory_cell(h5_path);
    return rc;
}

int32_t aim_h5_run_project_ext(
    aim_ctx *ctx, const char *h5_path, const aim_h5_project_options *options_opt,
    int32_t *n_cps_out, int32_t *n_atoms_out)
{
    /* Preserve the original option range on the ABI-stable entry point; -1 is
     * the representation-aware auto value of aim_h5_run_project_selected. */
    if (options_opt && options_opt->populate_integrals < 0) return AIM_ERR_ARG;
    return aim_h5_run_project_selected(
        ctx, h5_path, options_opt, NULL, NULL, n_cps_out, n_atoms_out);
}

int32_t aim_h5_run_project(
    aim_ctx *ctx, const char *h5_path, int32_t compute_bie, int32_t populate_integrals,
    int32_t *n_cps_out, int32_t *n_atoms_out)
{
    aim_h5_project_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.compute_bie = compute_bie;
    opt.populate_integrals = populate_integrals;
    opt.scale_factor = 1.0;
    return aim_h5_run_project_ext(ctx, h5_path, &opt, n_cps_out, n_atoms_out);
}

int32_t aim_h5_generate_grid(
    aim_ctx *ctx, const char *h5_path, const char *grid_name,
    const char *field_name, double spacing_bohr, const char *cube_out_path_opt)
{
    if (!h5_path || !*h5_path || !grid_name || !*grid_name || !field_name || !*field_name ||
        strchr(grid_name, '/') || strcmp(grid_name, ".") == 0 || strcmp(grid_name, "..") == 0 ||
        !(spacing_bohr > 0.0) || !isfinite(spacing_bohr)) {
        return AIM_ERR_ARG;
    }
    if (!aim_is_h5_file(h5_path)) return AIM_ERR_IO;
    const int32_t caller_has_df_opts = ctx ? aim_ctx_has_df_options(ctx) : 0;
    if (ctx) aim_h5_load_explicit_parameters(ctx, h5_path);

    int32_t fmt = 0, pr = 0, st = AIM_OK;
    double oe = 0.0;
    aim_wfn *wfn = aim_wfn_load_file(h5_path, &fmt, &oe, &pr, &st);
    aim_gaussian_df *gdf = NULL;
    aim_wfn *eval_wfn = wfn;
    const int32_t req_df_mode = aim_ctx_df_mode(ctx);
    const int32_t exp_df_mode = aim_ctx_df_mode_is_explicit(ctx);
    int use_df_only = 0;

    if (!wfn) {
        gdf = aim_h5_load_gaussian_df(h5_path, &st);
        if (!gdf) return (st != AIM_OK) ? st : AIM_ERR_PARSE;
        if ((exp_df_mode && req_df_mode != AIM_DF_MODE_ONLY) || caller_has_df_opts) {
            aim_gaussian_df_destroy(gdf);
            return AIM_ERR_UNSUPPORTED;
        }
        use_df_only = 1;
        eval_wfn = (aim_wfn *)aim_gaussian_df_cartoon_wfn(gdf);
    } else if (req_df_mode == AIM_DF_MODE_ONLY) {
        if (!caller_has_df_opts) gdf = aim_h5_load_gaussian_df(h5_path, NULL);
        if (!gdf) {
            aim_wfn *host_aux = aim_h5_try_load_host_aux_wfn(h5_path, wfn->n_atoms, wfn->atomic_Z, wfn->atom_xyz);
            gdf = aim_gaussian_df_build_wfn(ctx, wfn, host_aux, NULL, NULL, NULL);
            aim_wfn_destroy(host_aux);
            if (!gdf) { aim_wfn_destroy(wfn); return AIM_ERR_NOMEM; }
            (void)aim_h5_write_gaussian_df(h5_path, gdf);
        }
        use_df_only = 1;
        eval_wfn = (aim_wfn *)aim_gaussian_df_cartoon_wfn(gdf);
    }

    int32_t nat = eval_wfn->n_atoms;
    double bmin[3] = {eval_wfn->atom_xyz[0], eval_wfn->atom_xyz[1], eval_wfn->atom_xyz[2]};
    double bmax[3] = {eval_wfn->atom_xyz[0], eval_wfn->atom_xyz[1], eval_wfn->atom_xyz[2]};
    for (int32_t a = 1; a < nat; ++a) {
        for (int d = 0; d < 3; ++d) {
            double v = eval_wfn->atom_xyz[3 * a + d];
            if (v < bmin[d]) bmin[d] = v;
            if (v > bmax[d]) bmax[d] = v;
        }
    }
    double origin[3];
    int32_t dims[3];
    const double pad = aim_ctx_param_f64_or(ctx, "grid.padding", 3.5);
    const int64_t max_grid_pts = aim_ctx_param_i64_or(ctx, "grid.max_points", 16777216);
    for (int d = 0; d < 3; ++d) {
        origin[d] = bmin[d] - pad;
        double span = (bmax[d] + pad) - origin[d];
        double intervals = ceil(span / spacing_bohr);
        if (!isfinite(intervals) || intervals > (double)INT32_MAX - 2.0) {
            aim_gaussian_df_destroy(gdf);
            aim_wfn_destroy(wfn);
            return AIM_ERR_RANGE;
        }
        int32_t n = (int32_t)fmax(3.0, intervals) + 1;
        dims[d] = n;
    }

    if ((uint64_t)dims[0] > (uint64_t)max_grid_pts / (uint64_t)dims[1] ||
        (uint64_t)dims[0] * (uint64_t)dims[1] > (uint64_t)max_grid_pts / (uint64_t)dims[2] ||
        (uint64_t)dims[0] * (uint64_t)dims[1] * (uint64_t)dims[2] > SIZE_MAX / (3u * sizeof(double))) {
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        return AIM_ERR_RANGE;
    }
    size_t ntot = (size_t)dims[0] * (size_t)dims[1] * (size_t)dims[2];
    double *pts = (double *)malloc(ntot * 3u * sizeof(double));
    double *vals = (double *)calloc(ntot, sizeof(double));
    if (!pts || !vals) {
        free(pts); free(vals);
        aim_gaussian_df_destroy(gdf);
        aim_wfn_destroy(wfn);
        return AIM_ERR_NOMEM;
    }
    for (int32_t ix = 0; ix < dims[0]; ++ix) {
        for (int32_t iy = 0; iy < dims[1]; ++iy) {
            for (int32_t iz = 0; iz < dims[2]; ++iz) {
                size_t p = ((size_t)ix * (size_t)dims[1] + (size_t)iy) * (size_t)dims[2] + (size_t)iz;
                pts[3 * p + 0] = origin[0] + (double)ix * spacing_bohr;
                pts[3 * p + 1] = origin[1] + (double)iy * spacing_bohr;
                pts[3 * p + 2] = origin[2] + (double)iz * spacing_bohr;
            }
        }
    }

    int32_t rc = AIM_OK;
    int is_no = (strncmp(field_name, "no_", 3) == 0);
    if (is_no) {
        if (use_df_only || !wfn) {
            free(pts); free(vals); aim_gaussian_df_destroy(gdf); aim_wfn_destroy(wfn);
            return AIM_ERR_UNSUPPORTED;
        }
        char *end = NULL;
        long orbital = strtol(field_name + 3, &end, 10);
        if (end == field_name + 3 || *end || orbital < 1 || orbital > wfn->n_no) {
            free(pts); free(vals); aim_gaussian_df_destroy(gdf); aim_wfn_destroy(wfn);
            return AIM_ERR_RANGE;
        }
        double *ao = (double *)malloc((size_t)(wfn->nao > 0 ? wfn->nao : 1) * sizeof(double));
        if (!ao) { free(pts); free(vals); aim_gaussian_df_destroy(gdf); aim_wfn_destroy(wfn); return AIM_ERR_NOMEM; }
        const double *Ck = wfn->no_C + (size_t)(orbital - 1) * (size_t)wfn->nao;
        for (size_t p = 0; p < ntot; ++p) {
            rc = aim_eval_ao_jet(wfn, pts + 3 * p, 0, ao);
            if (rc != AIM_OK) break;
            {
                double s = 0.0;
                for (int32_t mu = 0; mu < wfn->nao; ++mu) s += Ck[mu] * ao[mu];
                vals[p] = s;
            }
        }
        free(ao);
    } else if (strcmp(field_name, "laplacian") == 0 || strcmp(field_name, "negative_laplacian") == 0) {
        rc = aim_eval_density_batch(ctx, eval_wfn, (aim_int)ntot, pts, 2, 0, NULL, NULL, NULL, vals, NULL, NULL);
        if (rc == AIM_OK && strcmp(field_name, "negative_laplacian") == 0) {
            for (size_t p = 0; p < ntot; ++p) vals[p] = -vals[p];
        }
    } else if (strcmp(field_name, "elf") == 0 || strcmp(field_name, "dori") == 0 ||
               strcmp(field_name, "esp") == 0 || strcmp(field_name, "grad_norm") == 0) {
        if (use_df_only && gdf) {
            if (strcmp(field_name, "esp") == 0) {
                for (size_t p = 0; p < ntot && rc == AIM_OK; ++p) {
                    rc = aim_gaussian_df_eval_maxwell(gdf, pts + 3u * p, -1, &vals[p], NULL, NULL, NULL, NULL);
                }
            } else if (strcmp(field_name, "grad_norm") == 0) {
                double *grad = (double *)malloc(ntot * 3u * sizeof(double));
                if (!grad) rc = AIM_ERR_NOMEM;
                else {
                    rc = aim_gaussian_df_eval_batch(ctx, gdf, (aim_int)ntot, pts, 1, 0, NULL, grad, NULL, NULL, NULL);
                    for (size_t p = 0; p < ntot && rc == AIM_OK; ++p) {
                        vals[p] = hypot(hypot(grad[3u * p + 0], grad[3u * p + 1]), grad[3u * p + 2]);
                    }
                    free(grad);
                }
            } else if (strcmp(field_name, "elf") == 0) {
                double *rho_b = (double *)malloc(ntot * sizeof(double));
                double *grad_b = (double *)malloc(ntot * 3u * sizeof(double));
                double *g_b = (double *)malloc(ntot * sizeof(double));
                if (!rho_b || !grad_b || !g_b) rc = AIM_ERR_NOMEM;
                else {
                    const double tf_pref = 0.3 * pow(3.0 * AIM_PI * AIM_PI, 2.0 / 3.0);
                    rc = aim_gaussian_df_eval_batch(ctx, gdf, (aim_int)ntot, pts, 1, 1, rho_b, grad_b, NULL, g_b, NULL);
                    for (size_t p = 0; p < ntot && rc == AIM_OK; ++p) {
                        double rv = rho_b[p];
                        if (rv > 1e-30) {
                            double gx = grad_b[3u * p + 0], gy = grad_b[3u * p + 1], gz = grad_b[3u * p + 2];
                            double g2 = gx * gx + gy * gy + gz * gz;
                            double dp = fmax(0.0, g_b[p] - g2 / (8.0 * rv));
                            double gtf = tf_pref * pow(rv, 5.0 / 3.0);
                            if (gtf > 1e-30) {
                                double ratio = dp / gtf;
                                vals[p] = 1.0 / (1.0 + ratio * ratio);
                            }
                        }
                    }
                }
                free(rho_b); free(grad_b); free(g_b);
            } else { /* dori */
                double *rho_b = (double *)malloc(ntot * sizeof(double));
                double *grad_b = (double *)malloc(ntot * 3u * sizeof(double));
                double *hess_b = (double *)malloc(ntot * 9u * sizeof(double));
                if (!rho_b || !grad_b || !hess_b) rc = AIM_ERR_NOMEM;
                else {
                    rc = aim_gaussian_df_eval_batch(ctx, gdf, (aim_int)ntot, pts, 2, 0, rho_b, grad_b, hess_b, NULL, NULL);
                    for (size_t p = 0; p < ntot && rc == AIM_OK; ++p) {
                        double rv = rho_b[p];
                        if (rv > 1e-24) {
                            const double *g = grad_b + 3u * p;
                            const double *h = hess_b + 9u * p;
                            double g2 = g[0] * g[0] + g[1] * g[1] + g[2] * g[2];
                            double w_d = g2 / (rv * rv);
                            double w3 = w_d * w_d * w_d;
                            if (w3 > 1e-60) {
                                double gw2 = 0.0;
                                for (int a = 0; a < 3; ++a) {
                                    double hg = h[3 * a + 0] * g[0] + h[3 * a + 1] * g[1] + h[3 * a + 2] * g[2];
                                    double gwa = (2.0 * hg) / (rv * rv) - (2.0 * g2 * g[a]) / (rv * rv * rv);
                                    gw2 += gwa * gwa;
                                }
                                vals[p] = gw2 / (gw2 + w3);
                            }
                        }
                    }
                }
                free(rho_b); free(grad_b); free(hess_b);
            }
        } else {
            aim_point_observables *obs = (aim_point_observables *)calloc(ntot, sizeof(aim_point_observables));
            if (!obs) { free(pts); free(vals); aim_gaussian_df_destroy(gdf); aim_wfn_destroy(wfn); return AIM_ERR_NOMEM; }
            int32_t inc_esp = (strcmp(field_name, "esp") == 0) ? 1 : 0;
            rc = aim_eval_observables_batch(ctx, eval_wfn, (aim_int)ntot, pts, inc_esp, obs);
            if (rc == AIM_OK) {
                for (size_t p = 0; p < ntot; ++p) {
                    if (strcmp(field_name, "elf") == 0) vals[p] = obs[p].elf;
                    else if (strcmp(field_name, "dori") == 0) vals[p] = obs[p].dori;
                    else if (strcmp(field_name, "esp") == 0) vals[p] = obs[p].esp;
                    else vals[p] = obs[p].grad_norm;
                }
            }
            free(obs);
        }
    } else if (strcmp(field_name, "rho") == 0) {
        rc = aim_eval_density_batch(ctx, eval_wfn, (aim_int)ntot, pts, 0, 0, vals, NULL, NULL, NULL, NULL, NULL);
    } else {
        rc = AIM_ERR_UNSUPPORTED;
    }
    if (rc != AIM_OK) {
        free(pts); free(vals); aim_gaussian_df_destroy(gdf); aim_wfn_destroy(wfn);
        return rc;
    }
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL; void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1, g_aim = -1; int close_mol = 0;
    g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &rc);
    if (g_aim >= 0) {
        hid_t ggr = aim_h5_h5_ensure_group(g_aim, "grids");
        if (ggr >= 0) {
            aim_h5_h5_delete_if_exists(ggr, grid_name);
            hid_t gn = aim_h5_h5_group_create(ggr, grid_name);
            if (gn >= 0) {
                hsize_t d3[1] = {3};
                hsize_t dv[3] = {(hsize_t)dims[0], (hsize_t)dims[1], (hsize_t)dims[2]};
                int ok = aim_h5_h5_replace_str_scalar(gn, "field", field_name) &&
                         aim_h5_h5_replace_f64_scalar(gn, "spacing_bohr", spacing_bohr) &&
                         aim_h5_h5_replace_f64_arr(gn, "origin_bohr", 1, d3, origin) &&
                         aim_h5_h5_replace_i32_arr(gn, "dims", 1, d3, dims) &&
                         aim_h5_h5_replace_f64_arr(gn, "values", 3, dv, vals);
                if (!ok) rc = AIM_ERR_IO;
                H5Gclose(gn);
            } else {
                rc = AIM_ERR_IO;
            }
            H5Gclose(ggr);
        } else {
            rc = AIM_ERR_IO;
        }
    }
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();

    if (rc == AIM_OK && cube_out_path_opt && *cube_out_path_opt) {
        FILE *cf = fopen(cube_out_path_opt, "wb");
        if (!cf) {
            rc = AIM_ERR_IO;
        } else {
            fprintf(cf, "AIM CUBE (%s)\nField=%s spacing=%.6f bohr\n", grid_name, field_name, spacing_bohr);
            fprintf(cf, "%5d %12.6f %12.6f %12.6f\n", (int)nat, origin[0], origin[1], origin[2]);
            fprintf(cf, "%5d %12.6f %12.6f %12.6f\n", (int)dims[0], spacing_bohr, 0.0, 0.0);
            fprintf(cf, "%5d %12.6f %12.6f %12.6f\n", (int)dims[1], 0.0, spacing_bohr, 0.0);
            fprintf(cf, "%5d %12.6f %12.6f %12.6f\n", (int)dims[2], 0.0, 0.0, spacing_bohr);
            for (int32_t a = 0; a < nat; ++a) {
                int z = (int)llround(eval_wfn->atomic_Z[a]);
                fprintf(cf, "%5d %12.6f %12.6f %12.6f %12.6f\n",
                        z, eval_wfn->atomic_Z[a], eval_wfn->atom_xyz[3 * a + 0], eval_wfn->atom_xyz[3 * a + 1], eval_wfn->atom_xyz[3 * a + 2]);
            }
            for (size_t ix = 0; ix < (size_t)dims[0]; ++ix) {
                for (size_t iy = 0; iy < (size_t)dims[1]; ++iy) {
                    for (size_t iz = 0; iz < (size_t)dims[2]; ++iz) {
                        size_t idx = (ix * (size_t)dims[1] + iy) * (size_t)dims[2] + iz;
                        fprintf(cf, "%13.5E ", vals[idx]);
                        if ((iz % 6u) == 5u || iz + 1u == (size_t)dims[2]) fputc('\n', cf);
                    }
                }
            }
            if (ferror(cf)) rc = AIM_ERR_IO;
            if (fclose(cf) != 0) rc = AIM_ERR_IO;
        }
    }

    free(pts); free(vals);
    aim_gaussian_df_destroy(gdf);
    aim_wfn_destroy(wfn);
    return rc;
}

int32_t aim_h5_run_all_molecules(
    aim_ctx *ctx, const char *h5_path, int32_t compute_bie, int32_t populate_integrals,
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
        int32_t rcm = aim_h5_run_project(use_ctx, spec, compute_bie, populate_integrals, &ncps, &nat);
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

#else /* AIM_HAVE_HDF5 */

int32_t aim_h5_read_project_nuclei(
    const char *h5_path, int32_t *n_out, double **atomic_numbers_out, double **xyz_out)
{
    if (!h5_path || !*h5_path || !n_out || !atomic_numbers_out || !xyz_out) return AIM_ERR_ARG;
    *n_out = 0;
    *atomic_numbers_out = NULL;
    *xyz_out = NULL;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_completed_scene_topology(
    const char *h5_spec, aim_cp **cps_out, int32_t *n_cps_out,
    int32_t *saved_out, int32_t *eval_mode_out, int32_t *pauli_2c_out)
{
    if (!h5_spec || !*h5_spec || !cps_out || !n_cps_out || !saved_out || !eval_mode_out || !pauli_2c_out)
        return AIM_ERR_ARG;
    *cps_out = NULL;
    *n_cps_out = 0;
    *saved_out = 0;
    *eval_mode_out = -1;
    *pauli_2c_out = 0;
    return AIM_OK;
}

int32_t aim_h5_run_project_selected(
    aim_ctx *ctx, const char *h5_path, const aim_h5_project_options *options_opt,
    const char *requested_selector_opt, aim_h5_selector_report *selector_report_opt,
    int32_t *n_cps_out, int32_t *n_atoms_out)
{
    (void)ctx; (void)options_opt; (void)requested_selector_opt; (void)selector_report_opt;
    (void)n_cps_out; (void)n_atoms_out;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_generate_cartesian_ias(aim_ctx *ctx, const char *h5_path)
{
    (void)ctx;
    if (!h5_path || !*h5_path) return AIM_ERR_ARG;
    return AIM_ERR_UNSUPPORTED;
}

int32_t aim_h5_read_bie_status(const char *h5_path, aim_h5_bie_status_record *out)
{
    if (!h5_path || !*h5_path || !out) return AIM_ERR_ARG;
    memset(out, 0, sizeof(*out));
    return AIM_ERR_UNSUPPORTED;
}

#endif /* AIM_HAVE_HDF5 */
