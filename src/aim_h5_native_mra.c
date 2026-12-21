/*
 * aim_h5_native_mra.c — Native real 3D reconstructed multiwavelet density reader
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"
#include "aim_h5_native_mra_internal.h"

#include <float.h>

#define AIM_NATIVE_MRA_MAX_ORDER 30
#define AIM_NATIVE_MRA_BC_FREE 2

typedef struct aim_native_mra_node {
    int64_t key[4];
    size_t original_index;
    size_t coefficient_row;
    uint8_t has_children;
    uint8_t has_coefficients;
} aim_native_mra_node;

struct aim_native_mra_density {
    int64_t state_id;
    int32_t basis_order;
    int32_t n_centers;
    int64_t n_nodes_i64;
    int64_t n_coeff_nodes_i64;
    size_t n_nodes;
    size_t n_coeff_nodes;
    size_t coeff_block_size;
    double mra_threshold;
    double cell[6];
    int32_t boundary_codes[6];
    double *center_xyz;
    aim_native_mra_node *nodes;
    double *coefficients;
    int32_t orbitals_in_file;
    int64_t orbital_count_in_file;
};

static void aim_native_mra_free_members(aim_native_mra_density *density)
{
    if (!density) return;
    free(density->center_xyz);
    free(density->nodes);
    free(density->coefficients);
    density->center_xyz = NULL;
    density->nodes = NULL;
    density->coefficients = NULL;
}

void aim_native_mra_density_destroy(aim_native_mra_density *density)
{
    if (!density) return;
    aim_native_mra_free_members(density);
    free(density);
}

int32_t aim_native_mra_density_get_info(
    const aim_native_mra_density *density,
    aim_native_mra_density_info *info_out)
{
    if (!density || !info_out) return AIM_ERR_ARG;
    memset(info_out, 0, sizeof(*info_out));
    info_out->state_id = density->state_id;
    info_out->basis_order = density->basis_order;
    info_out->n_centers = density->n_centers;
    info_out->n_nodes = density->n_nodes_i64;
    info_out->n_coeff_nodes = density->n_coeff_nodes_i64;
    info_out->mra_threshold = density->mra_threshold;
    info_out->native_orbitals_in_file = density->orbitals_in_file;
    info_out->native_orbital_count_in_file = density->orbital_count_in_file;
    info_out->pair_density_available = 0;
    info_out->integrals_available = 0;
    info_out->bie_available = 0;
    memcpy(info_out->cell_bohr, density->cell, sizeof(info_out->cell_bohr));
    memcpy(info_out->boundary_condition_codes, density->boundary_codes, sizeof(info_out->boundary_condition_codes));
    return AIM_OK;
}

#ifdef AIM_HAVE_HDF5
static int aim_native_mra_node_compare(const void *left, const void *right)
{
    const aim_native_mra_node *a = (const aim_native_mra_node *)left;
    const aim_native_mra_node *b = (const aim_native_mra_node *)right;
    for (int d = 0; d < 4; ++d) {
        if (a->key[d] < b->key[d]) return -1;
        if (a->key[d] > b->key[d]) return 1;
    }
    return 0;
}
#endif

static size_t aim_native_mra_find_node(
    const aim_native_mra_density *density,
    int64_t level,
    int64_t tx,
    int64_t ty,
    int64_t tz)
{
    size_t lo = 0u;
    size_t hi = density->n_nodes;
    const int64_t key[4] = {level, tx, ty, tz};
    while (lo < hi) {
        const size_t mid = lo + (hi - lo) / 2u;
        int cmp = 0;
        for (int d = 0; d < 4; ++d) {
            if (density->nodes[mid].key[d] < key[d]) { cmp = -1; break; }
            if (density->nodes[mid].key[d] > key[d]) { cmp = 1; break; }
        }
        if (cmp < 0) lo = mid + 1u;
        else if (cmp > 0) hi = mid;
        else return mid;
    }
    return SIZE_MAX;
}

static void aim_native_mra_legendre(
    int32_t order,
    double z,
    double value[AIM_NATIVE_MRA_MAX_ORDER],
    double deriv[AIM_NATIVE_MRA_MAX_ORDER],
    double second[AIM_NATIVE_MRA_MAX_ORDER])
{
    value[0] = 1.0;
    deriv[0] = 0.0;
    second[0] = 0.0;
    if (order > 1) {
        value[1] = z;
        deriv[1] = 1.0;
        second[1] = 0.0;
    }
    for (int32_t n = 1; n + 1 < order; ++n) {
        const double nd = (double)n;
        const double den = nd + 1.0;
        const double a = 2.0 * nd + 1.0;
        value[n + 1] = (a * z * value[n] - nd * value[n - 1]) / den;
        deriv[n + 1] = (a * (value[n] + z * deriv[n]) - nd * deriv[n - 1]) / den;
        second[n + 1] = (a * (2.0 * deriv[n] + z * second[n]) - nd * second[n - 1]) / den;
    }
    for (int32_t n = 0; n < order; ++n) {
        const double normalization = sqrt(2.0 * (double)n + 1.0);
        value[n] *= normalization;
        deriv[n] *= normalization;
        second[n] *= normalization;
    }
}

static int32_t aim_native_mra_eval_leaf(
    const aim_native_mra_density *density,
    const aim_native_mra_node *leaf,
    const double normalized[3],
    int32_t deriv_order,
    aim_native_mra_incident_leaf_jet *jet)
{
    if (!density || !leaf || !normalized || !jet) return AIM_ERR_ARG;
    if (!leaf->has_coefficients || leaf->coefficient_row >= density->n_coeff_nodes) return AIM_ERR_PARSE;
    const int64_t level = leaf->key[0];
    if (level < 0 || level > 52 || density->basis_order < 1 || density->basis_order > AIM_NATIVE_MRA_MAX_ORDER)
        return AIM_ERR_PARSE;
    const double cell_scale = ldexp(1.0, (int)level);
    double basis[3][AIM_NATIVE_MRA_MAX_ORDER];
    double dbasis[3][AIM_NATIVE_MRA_MAX_ORDER];
    double d2basis[3][AIM_NATIVE_MRA_MAX_ORDER];
    for (int d = 0; d < 3; ++d) {
        double u = normalized[d] * cell_scale - (double)leaf->key[d + 1];
        if (u < 0.0 && u >= -64.0 * DBL_EPSILON) u = 0.0;
        if (u > 1.0 && u <= 1.0 + 64.0 * DBL_EPSILON) u = 1.0;
        if (u < 0.0 || u > 1.0) return AIM_ERR_RANGE;
        const double z = 2.0 * u - 1.0;
        const double width = density->cell[2 * d + 1] - density->cell[2 * d];
        const double dz_dx = 2.0 * cell_scale / width;
        const double scale_factor = sqrt(cell_scale / width);
        double p[AIM_NATIVE_MRA_MAX_ORDER];
        double dp[AIM_NATIVE_MRA_MAX_ORDER];
        double ddp[AIM_NATIVE_MRA_MAX_ORDER];
        aim_native_mra_legendre(density->basis_order, z, p, dp, ddp);
        for (int32_t n = 0; n < density->basis_order; ++n) {
            basis[d][n] = scale_factor * p[n];
            dbasis[d][n] = scale_factor * dp[n] * dz_dx;
            d2basis[d][n] = scale_factor * ddp[n] * dz_dx * dz_dx;
        }
    }

    double rho = 0.0;
    double grad[3] = {0.0, 0.0, 0.0};
    double hess[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const double *coeff = density->coefficients + leaf->coefficient_row * density->coeff_block_size;
    const int32_t k = density->basis_order;
    for (int32_t ix = 0; ix < k; ++ix) {
        for (int32_t iy = 0; iy < k; ++iy) {
            for (int32_t iz = 0; iz < k; ++iz) {
                const double c = coeff[((size_t)ix * (size_t)k + (size_t)iy) * (size_t)k + (size_t)iz];
                const double bx = basis[0][ix];
                const double by = basis[1][iy];
                const double bz = basis[2][iz];
                rho += c * bx * by * bz;
                if (deriv_order >= 1) {
                    grad[0] += c * dbasis[0][ix] * by * bz;
                    grad[1] += c * bx * dbasis[1][iy] * bz;
                    grad[2] += c * bx * by * dbasis[2][iz];
                }
                if (deriv_order >= 2) {
                    hess[0] += c * d2basis[0][ix] * by * bz;
                    hess[4] += c * bx * d2basis[1][iy] * bz;
                    hess[8] += c * bx * by * d2basis[2][iz];
                    hess[1] += c * dbasis[0][ix] * dbasis[1][iy] * bz;
                    hess[2] += c * dbasis[0][ix] * by * dbasis[2][iz];
                    hess[5] += c * bx * dbasis[1][iy] * dbasis[2][iz];
                }
            }
        }
    }
    hess[3] = hess[1];
    hess[6] = hess[2];
    hess[7] = hess[5];
    if (!isfinite(rho) || (deriv_order >= 1 && (!isfinite(grad[0]) || !isfinite(grad[1]) || !isfinite(grad[2]))) ||
        (deriv_order >= 2 && (!isfinite(hess[0]) || !isfinite(hess[1]) || !isfinite(hess[2]) ||
                              !isfinite(hess[3]) || !isfinite(hess[4]) || !isfinite(hess[5]) ||
                              !isfinite(hess[6]) || !isfinite(hess[7]) || !isfinite(hess[8])))) return AIM_ERR_RANGE;
    memset(jet, 0, sizeof(*jet));
    memcpy(jet->key, leaf->key, sizeof(jet->key));
    jet->rho = rho;
    if (deriv_order >= 1) memcpy(jet->grad, grad, sizeof(jet->grad));
    if (deriv_order >= 2) memcpy(jet->hess, hess, sizeof(jet->hess));
    return AIM_OK;
}

#ifndef AIM_HOSTED_TU
int32_t aim_native_mra_density_incident_leaf_jets(
    const aim_native_mra_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    int32_t capacity,
    aim_native_mra_incident_leaf_jet *jets_out,
    int32_t *n_jets_out)
{
    if (n_jets_out) *n_jets_out = 0;
    if (!density || !xyz_bohr || !jets_out || !n_jets_out || capacity < 1 || deriv_order < 0 || deriv_order > 2)
        return AIM_ERR_ARG;

    double normalized[3];
    for (int d = 0; d < 3; ++d) {
        if (!isfinite(xyz_bohr[d])) return AIM_ERR_ARG;
        const double lo = density->cell[2 * d];
        const double hi = density->cell[2 * d + 1];
        if (xyz_bohr[d] < lo || xyz_bohr[d] > hi) return AIM_ERR_RANGE;
        normalized[d] = (xyz_bohr[d] - lo) / (hi - lo);
        if (normalized[d] < 0.0) normalized[d] = 0.0;
        if (normalized[d] > 1.0) normalized[d] = 1.0;
    }

    aim_native_mra_incident_leaf_jet found[AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES];
    int32_t count = 0;
    for (size_t i = 0u; i < density->n_nodes; ++i) {
        const aim_native_mra_node *leaf = &density->nodes[i];
        if (!leaf->has_coefficients) continue;
        const int64_t level = leaf->key[0];
        if (level < 0 || level > 52) return AIM_ERR_PARSE;
        int8_t side[3] = {0, 0, 0};
        int contains = 1;
        for (int d = 0; d < 3; ++d) {
            const double scaled = ldexp(normalized[d], (int)level);
            const double lower = (double)leaf->key[d + 1];
            const double upper = lower + 1.0;
            if (scaled < lower || scaled > upper) {
                contains = 0;
                break;
            }
            if (scaled == lower) side[d] = 1;
            else if (scaled == upper) side[d] = -1;
        }
        if (!contains) continue;
        if (count >= AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES) return AIM_ERR_PARSE;
        const int32_t rc = aim_native_mra_eval_leaf(density, leaf, normalized, deriv_order, &found[count]);
        if (rc != AIM_OK) return rc;
        memcpy(found[count].side, side, sizeof(side));
        ++count;
    }
    if (count < 1) return AIM_ERR_PARSE;
    *n_jets_out = count;
    if (count > capacity) return AIM_ERR_RANGE;
    memcpy(jets_out, found, (size_t)count * sizeof(*jets_out));
    return AIM_OK;
}
#endif

int32_t aim_native_mra_density_eval_point(
    const aim_native_mra_density *density,
    const double xyz_bohr[3],
    int32_t deriv_order,
    double *rho_out,
    double grad_out[3],
    double hess_out[9])
{
    if (!density || !xyz_bohr || !rho_out || deriv_order < 0 || deriv_order > 2 ||
        (deriv_order >= 1 && !grad_out) || (deriv_order >= 2 && !hess_out)) return AIM_ERR_ARG;
    double normalized[3];
    int64_t target[3] = {0, 0, 0};
    for (int d = 0; d < 3; ++d) {
        if (!isfinite(xyz_bohr[d])) return AIM_ERR_ARG;
        const double lo = density->cell[2 * d];
        const double hi = density->cell[2 * d + 1];
        if (xyz_bohr[d] < lo || xyz_bohr[d] > hi) return AIM_ERR_RANGE;
        normalized[d] = (xyz_bohr[d] - lo) / (hi - lo);
        if (normalized[d] < 0.0) normalized[d] = 0.0;
        if (normalized[d] > 1.0) normalized[d] = 1.0;
    }

    size_t node_index = aim_native_mra_find_node(density, 0, 0, 0, 0);
    if (node_index == SIZE_MAX) return AIM_ERR_PARSE;
    int64_t level = 0;
    for (;;) {
        const aim_native_mra_node *node = &density->nodes[node_index];
        if (!node->has_children) break;
        if (level >= 62) return AIM_ERR_PARSE;
        const int64_t child_level = level + 1;
        const double cells = ldexp(1.0, (int)child_level);
        for (int d = 0; d < 3; ++d) {
            double scaled = normalized[d] * cells;
            int64_t cell_index = (int64_t)floor(scaled);
            const int64_t limit = INT64_C(1) << child_level;
            if (cell_index >= limit) cell_index = limit - 1;
            if (cell_index < 0) cell_index = 0;
            target[d] = cell_index;
        }
        if (target[0] / 2 != node->key[1] || target[1] / 2 != node->key[2] || target[2] / 2 != node->key[3])
            return AIM_ERR_RANGE;
        const int64_t child_tx = target[0];
        const int64_t child_ty = target[1];
        const int64_t child_tz = target[2];
        node_index = aim_native_mra_find_node(density, child_level, child_tx, child_ty, child_tz);
        if (node_index == SIZE_MAX) return AIM_ERR_PARSE;
        level = child_level;
    }

    const aim_native_mra_node *leaf = &density->nodes[node_index];
    aim_native_mra_incident_leaf_jet jet;
    const int32_t jet_rc = aim_native_mra_eval_leaf(density, leaf, normalized, deriv_order, &jet);
    if (jet_rc != AIM_OK) return jet_rc;
    *rho_out = jet.rho;
    if (deriv_order >= 1) memcpy(grad_out, jet.grad, sizeof(jet.grad));
    if (deriv_order >= 2) memcpy(hess_out, jet.hess, sizeof(jet.hess));
    return AIM_OK;
}

static int32_t aim_native_mra_source_eval(
    void *user, const double xyz[3], int32_t deriv_order, double *scratch,
    double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    return aim_native_mra_density_eval_point((const aim_native_mra_density *)user, xyz, deriv_order, rho, grad, hess);
}

int32_t aim_native_mra_density_as_source(
    const aim_native_mra_density *density,
    aim_density_source *source_out)
{
    if (!density || !source_out) return AIM_ERR_ARG;
    memset(source_out, 0, sizeof(*source_out));
    source_out->eval = aim_native_mra_source_eval;
    source_out->user = (void *)density;
    source_out->n_scratch = 0;
    source_out->n_centers = density->n_centers;
    source_out->center_xyz = density->center_xyz;
    return AIM_OK;
}

#ifdef AIM_HAVE_HDF5

static int aim_native_mra_file_type_is(hid_t actual, hid_t expected)
{
    return H5Tequal(actual, expected) > 0;
}

static int aim_native_mra_dataset_exact(
    hid_t loc,
    const char *name,
    hid_t expected_type,
    int expected_rank,
    const hsize_t *expected_dims,
    size_t *count_out)
{
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    hid_t type = H5Dget_type(did);
    hid_t space = H5Dget_space(did);
    int ok = 0;
    if (type >= 0 && space >= 0 && aim_native_mra_file_type_is(type, expected_type) &&
        H5Sget_simple_extent_ndims(space) == expected_rank) {
        hsize_t dims[4] = {0, 0, 0, 0};
        hssize_t count = H5Sget_simple_extent_npoints(space);
        if (count >= 0 && (uintmax_t)count <= SIZE_MAX &&
            (expected_rank == 0 || H5Sget_simple_extent_dims(space, dims, NULL) == expected_rank)) {
            ok = 1;
            for (int d = 0; d < expected_rank; ++d)
                if (dims[d] != expected_dims[d]) ok = 0;
            if (ok && count_out) *count_out = (size_t)count;
        }
    }
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    H5Dclose(did);
    return ok;
}

static int aim_native_mra_read_array(
    hid_t loc,
    const char *name,
    hid_t file_type,
    hid_t memory_type,
    int rank,
    const hsize_t *dims,
    void *out)
{
    if (!out || !aim_native_mra_dataset_exact(loc, name, file_type, rank, dims, NULL)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    const herr_t rc = H5Dread(did, memory_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, out);
    H5Dclose(did);
    return rc >= 0;
}

static int aim_native_mra_read_i32(hid_t loc, const char *name, int32_t *out)
{
    if (!aim_native_mra_dataset_exact(loc, name, H5T_STD_I32LE, 0, NULL, NULL)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    const herr_t rc = H5Dread(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, out);
    H5Dclose(did);
    return rc >= 0;
}

static int aim_native_mra_read_i64(hid_t loc, const char *name, int64_t *out)
{
    if (!aim_native_mra_dataset_exact(loc, name, H5T_STD_I64LE, 0, NULL, NULL)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    const herr_t rc = H5Dread(did, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, out);
    H5Dclose(did);
    return rc >= 0;
}

static int aim_native_mra_read_f64(hid_t loc, const char *name, double *out)
{
    if (!aim_native_mra_dataset_exact(loc, name, H5T_IEEE_F64LE, 0, NULL, NULL)) return 0;
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    const herr_t rc = H5Dread(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out);
    H5Dclose(did);
    return rc >= 0;
}

static int aim_native_mra_read_i32_attr(hid_t loc, const char *name, int32_t *out)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    hid_t type = H5Aget_type(aid);
    hid_t space = H5Aget_space(aid);
    int ok = type >= 0 && space >= 0 && aim_native_mra_file_type_is(type, H5T_STD_I32LE) &&
             H5Sget_simple_extent_type(space) == H5S_SCALAR &&
             H5Aread(aid, H5T_NATIVE_INT32, out) >= 0;
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    H5Aclose(aid);
    return ok;
}

static int aim_native_mra_read_i64_attr(hid_t loc, const char *name, int64_t *out)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    hid_t type = H5Aget_type(aid);
    hid_t space = H5Aget_space(aid);
    int ok = type >= 0 && space >= 0 && aim_native_mra_file_type_is(type, H5T_STD_I64LE) &&
             H5Sget_simple_extent_type(space) == H5S_SCALAR &&
             H5Aread(aid, H5T_NATIVE_INT64, out) >= 0;
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    H5Aclose(aid);
    return ok;
}

static int aim_native_mra_read_string(hid_t loc, const char *name, char *out, size_t capacity)
{
    hid_t did = H5Dopen2(loc, name, H5P_DEFAULT);
    if (did < 0) return 0;
    hid_t type = H5Dget_type(did);
    hid_t space = H5Dget_space(did);
    const int ok = type >= 0 && space >= 0 && H5Tget_class(type) == H5T_STRING &&
                   H5Sget_simple_extent_type(space) == H5S_SCALAR &&
                   aim_h5_h5_get_str_scalar(loc, name, out, capacity);
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    H5Dclose(did);
    return ok;
}

static int aim_native_mra_read_string_attr(hid_t loc, const char *name, char *out, size_t capacity)
{
    if (H5Aexists(loc, name) <= 0) return 0;
    hid_t aid = H5Aopen(loc, name, H5P_DEFAULT);
    if (aid < 0) return 0;
    hid_t type = H5Aget_type(aid);
    hid_t space = H5Aget_space(aid);
    int ok = 0;
    if (type >= 0 && space >= 0 && H5Tget_class(type) == H5T_STRING &&
        H5Sget_simple_extent_type(space) == H5S_SCALAR) {
        ok = aim_h5_h5_get_str_attr(loc, name, out, capacity);
    }
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    H5Aclose(aid);
    return ok;
}

static int aim_native_mra_string_is(hid_t loc, const char *name, const char *expected)
{
    char value[128];
    return aim_native_mra_read_string(loc, name, value, sizeof(value)) && strcmp(value, expected) == 0;
}

static int aim_native_mra_attr_is(hid_t loc, const char *name, const char *expected)
{
    char value[128];
    return aim_native_mra_read_string_attr(loc, name, value, sizeof(value)) && strcmp(value, expected) == 0;
}

static int aim_native_mra_read_tree(
    hid_t function_group,
    int32_t basis_order,
    int32_t max_refine_level,
    int64_t expected_state_id,
    aim_native_mra_density *density)
{
    int64_t function_state = -1;
    int64_t orbital_index = -2;
    int32_t has_occupation = -1;
    int64_t n_nodes_i64 = 0;
    int64_t n_coeff_i64 = 0;
    if (!aim_native_mra_string_is(function_group, "role", "density") ||
        !aim_native_mra_read_i64(function_group, "state_id", &function_state) ||
        !aim_native_mra_read_i64(function_group, "orbital_index", &orbital_index) ||
        !aim_native_mra_read_i32(function_group, "has_occupation", &has_occupation) ||
        !aim_native_mra_read_i64(function_group, "n_nodes", &n_nodes_i64) ||
        !aim_native_mra_read_i64(function_group, "n_coeff_nodes", &n_coeff_i64)) return AIM_ERR_PARSE;
    if (function_state != expected_state_id || orbital_index != -1 || has_occupation != 0) return AIM_ERR_PARSE;
    if (n_nodes_i64 <= 0 || n_coeff_i64 <= 0 || n_coeff_i64 > n_nodes_i64 ||
        (uint64_t)n_nodes_i64 > (uint64_t)SIZE_MAX || (uint64_t)n_coeff_i64 > (uint64_t)SIZE_MAX ||
        (uint64_t)n_nodes_i64 > (uint64_t)(SIZE_MAX / sizeof(aim_native_mra_node))) return AIM_ERR_RANGE;
    const size_t n_nodes = (size_t)n_nodes_i64;
    const size_t n_coeff = (size_t)n_coeff_i64;
    size_t block_size = 1u;
    for (int d = 0; d < 3; ++d) {
        if (block_size > SIZE_MAX / (size_t)basis_order) return AIM_ERR_RANGE;
        block_size *= (size_t)basis_order;
    }
    if (n_coeff > SIZE_MAX / block_size || n_coeff * block_size > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;

    size_t key_count = 0u;
    size_t flag_count = 0u;
    size_t map_count = 0u;
    size_t coeff_count = 0u;
    size_t coefficient_nodes_seen = 0u;
    const hsize_t key_dims[2] = {(hsize_t)n_nodes, 4u};
    const hsize_t flag_dims[2] = {(hsize_t)n_nodes, 2u};
    const hsize_t map_dims[1] = {(hsize_t)n_coeff};
    const hsize_t coeff_dims[4] = {(hsize_t)n_coeff, (hsize_t)basis_order, (hsize_t)basis_order, (hsize_t)basis_order};
    if (!aim_native_mra_dataset_exact(function_group, "keys", H5T_STD_I64LE, 2, key_dims, &key_count) ||
        !aim_native_mra_dataset_exact(function_group, "node_flags", H5T_STD_U8LE, 2, flag_dims, &flag_count) ||
        !aim_native_mra_dataset_exact(function_group, "coeff_node_index", H5T_STD_I64LE, 1, map_dims, &map_count) ||
        !aim_native_mra_dataset_exact(function_group, "coefficients", H5T_IEEE_F64LE, 4, coeff_dims, &coeff_count)) return AIM_ERR_PARSE;
    if (key_count != n_nodes * 4u || flag_count != n_nodes * 2u || map_count != n_coeff ||
        coeff_count != n_coeff * block_size) return AIM_ERR_PARSE;

    if (n_nodes > SIZE_MAX / (4u * sizeof(int64_t)) || n_nodes > SIZE_MAX / (2u * sizeof(uint8_t))) return AIM_ERR_RANGE;
    int64_t *keys = (int64_t *)malloc(n_nodes * 4u * sizeof(int64_t));
    uint8_t *flags = (uint8_t *)malloc(n_nodes * 2u * sizeof(uint8_t));
    int64_t *map = (int64_t *)malloc(n_coeff * sizeof(int64_t));
    density->nodes = (aim_native_mra_node *)calloc(n_nodes, sizeof(aim_native_mra_node));
    density->coefficients = (double *)malloc(n_coeff * block_size * sizeof(double));
    size_t *original_to_sorted = (size_t *)malloc(n_nodes * sizeof(size_t));
    if (!keys || !flags || !map || !density->nodes || !density->coefficients || !original_to_sorted) {
        free(keys); free(flags); free(map); free(original_to_sorted);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = AIM_ERR_PARSE;
    if (!aim_native_mra_read_array(function_group, "keys", H5T_STD_I64LE, H5T_NATIVE_INT64, 2, key_dims, keys) ||
        !aim_native_mra_read_array(function_group, "node_flags", H5T_STD_U8LE, H5T_NATIVE_UINT8, 2, flag_dims, flags) ||
        !aim_native_mra_read_array(function_group, "coeff_node_index", H5T_STD_I64LE, H5T_NATIVE_INT64, 1, map_dims, map) ||
        !aim_native_mra_read_array(function_group, "coefficients", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 4, coeff_dims,
                                   density->coefficients)) goto done;

    for (size_t i = 0u; i < n_nodes; ++i) {
        aim_native_mra_node *node = &density->nodes[i];
        for (int d = 0; d < 4; ++d) node->key[d] = keys[4u * i + (size_t)d];
        node->original_index = i;
        node->coefficient_row = SIZE_MAX;
        node->has_children = flags[2u * i];
        node->has_coefficients = flags[2u * i + 1u];
        if (node->key[0] < 0 || node->key[0] > 62 || node->key[0] > max_refine_level ||
            node->has_children > 1u || node->has_coefficients > 1u ||
            node->has_children == node->has_coefficients) goto done;
        const int64_t limit = INT64_C(1) << node->key[0];
        for (int d = 1; d < 4; ++d)
            if (node->key[d] < 0 || node->key[d] >= limit) goto done;
    }
    qsort(density->nodes, n_nodes, sizeof(aim_native_mra_node), aim_native_mra_node_compare);
    density->n_nodes = n_nodes;
    for (size_t i = 0u; i < n_nodes; ++i) {
        if (i > 0u && aim_native_mra_node_compare(&density->nodes[i - 1u], &density->nodes[i]) == 0) goto done;
        original_to_sorted[density->nodes[i].original_index] = i;
    }
    if (density->nodes[0].key[0] != 0 || density->nodes[0].key[1] != 0 ||
        density->nodes[0].key[2] != 0 || density->nodes[0].key[3] != 0) goto done;
    for (size_t row = 0u; row < n_coeff; ++row) {
        if (map[row] < 0 || (uint64_t)map[row] >= (uint64_t)n_nodes) goto done;
        aim_native_mra_node *node = &density->nodes[original_to_sorted[(size_t)map[row]]];
        if (node->coefficient_row != SIZE_MAX) goto done;
        node->coefficient_row = row;
    }
    for (size_t i = 0u; i < n_nodes; ++i) {
        aim_native_mra_node *node = &density->nodes[i];
        if ((node->has_coefficients != 0u) != (node->coefficient_row != SIZE_MAX)) goto done;
        if (node->has_coefficients) ++coefficient_nodes_seen;
        if (node->key[0] > 0) {
            const int64_t parent_level = node->key[0] - 1;
            const size_t parent_index = aim_native_mra_find_node(
                density, parent_level, node->key[1] / 2, node->key[2] / 2, node->key[3] / 2);
            if (parent_index == SIZE_MAX || !density->nodes[parent_index].has_children) goto done;
        }
        if (node->has_children) {
            if (node->key[0] >= 62) goto done;
            for (int bx = 0; bx < 2; ++bx) for (int by = 0; by < 2; ++by) for (int bz = 0; bz < 2; ++bz) {
                const size_t child_index = aim_native_mra_find_node(
                    density, node->key[0] + 1, 2 * node->key[1] + bx, 2 * node->key[2] + by,
                    2 * node->key[3] + bz);
                if (child_index == SIZE_MAX) goto done;
            }
        }
    }
    if (coefficient_nodes_seen != n_coeff) goto done;
    for (size_t i = 0u; i < n_coeff * block_size; ++i)
        if (!isfinite(density->coefficients[i])) goto done;

    density->n_nodes = n_nodes;
    density->n_coeff_nodes = n_coeff;
    density->n_nodes_i64 = n_nodes_i64;
    density->n_coeff_nodes_i64 = n_coeff_i64;
    density->coeff_block_size = block_size;
    rc = AIM_OK;
done:
    free(keys);
    free(flags);
    free(map);
    free(original_to_sorted);
    if (rc != AIM_OK) {
        free(density->nodes);
        free(density->coefficients);
        density->nodes = NULL;
        density->coefficients = NULL;
        density->n_nodes = 0u;
    }
    return rc;
}

static int aim_native_mra_selected_state(hid_t rdm_group, int64_t requested_state_id)
{
    hid_t states = H5Gopen2(rdm_group, "state_catalog", H5P_DEFAULT);
    if (states < 0) return AIM_ERR_PARSE;
    hid_t state = -1;
    int32_t rc = AIM_ERR_PARSE;
    int64_t record_count = 0;
    int64_t state_id = -1;
    int32_t selected = -1;
    int32_t solved = -1;
    int32_t converged = -1;
    H5G_info_t group_info;
    int valid = 0;
    if (!aim_native_mra_read_i64_attr(states, "record_count", &record_count) || record_count != 1 ||
        H5Gget_info(states, &group_info) < 0 || group_info.nlinks != 1u) goto done;
    state = H5Gopen2(states, "state_00000000000000000000", H5P_DEFAULT);
    if (state < 0) goto done;
    valid = aim_native_mra_read_i64(state, "state_id", &state_id) &&
            aim_native_mra_read_i32(state, "selected", &selected) &&
            aim_native_mra_read_i32(state, "solved", &solved) &&
            aim_native_mra_read_i32(state, "converged", &converged);
    H5Gclose(state);
    state = -1;
    if (!valid || (selected != 0 && selected != 1) || (solved != 0 && solved != 1) ||
        (converged != 0 && converged != 1)) goto done;
    if (state_id != requested_state_id || selected != 1 || solved != 1 || converged != 1) {
        rc = AIM_ERR_UNSUPPORTED;
        goto done;
    }
    rc = AIM_OK;
done:
    if (state >= 0) H5Gclose(state);
    H5Gclose(states);
    return rc;
}

aim_native_mra_density *aim_h5_load_native_mra_density(
    const char *h5_path,
    int64_t state_id,
    int32_t *status_out)
{
    if (status_out) *status_out = AIM_ERR_ARG;
    if (!h5_path || !*h5_path || state_id < 0) return NULL;

    aim_native_mra_density *density = NULL;
    int32_t rc = AIM_ERR_PARSE;
    hid_t fid = -1, mol = -1, fields = -1;
    hid_t basis = -1, system = -1, rdm = -1, integrals = -1, aim = -1, geometry = -1;
    hid_t orbitals = -1, metadata = -1;
    hid_t mw_basis = -1, native_fields = -1, native_orbitals = -1, native_metadata = -1;
    hid_t density_group = -1;
    int close_mol = 0;
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    int32_t index_base = -1;
    int32_t is_density_source = -1;
    int32_t system_pair_unavailable = -1;
    int32_t rdm_pair_unavailable = -1;
    int32_t no_exchange = -1;
    int32_t has_integrals = -1;
    int32_t has_bie = -1;
    int32_t representation_version = 0;
    int32_t field_schema_version = 0;
    int32_t orbital_schema_version = 0;
    int32_t basis_order = 0;
    int32_t initial_level = 0;
    int32_t max_refine_level = 0;
    int32_t truncate_mode = -1;
    int32_t autorefine = -1;
    int32_t truncate_on_project = -1;
    int32_t orbitals_in_file = 0;
    int32_t n_atoms = 0;
    int64_t orbital_count = -1;
    double threshold = 0.0;
    double cell[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    int32_t boundary_codes[6] = {0, 0, 0, 0, 0, 0};
    hsize_t cell_dims[2] = {3u, 2u};
    hsize_t bc_dims[2] = {3u, 2u};
    hsize_t coord_dims[2] = {0u, 3u};
    char status[64] = {0};
    char orbital_status[64] = {0};
    char unavailable_reason[256] = {0};

    aim_h5_io_lock();
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    fields = aim_h5_open_mol_subgroup_ro_locked(h5_path, "fields", &fid, &mol, &close_mol, &rc);
    if (fields < 0) goto done;
    if (!aim_native_mra_attr_is(fid, "format", "aim_h5") ||
        !aim_native_mra_attr_is(fid, "format_version", "1.0.0") ||
        !aim_native_mra_attr_is(fid, "units", "hartree_atomic_units")) { rc = AIM_ERR_UNSUPPORTED; goto done; }
    if (!aim_native_mra_read_i32_attr(fid, "index_base", &index_base)) { rc = AIM_ERR_PARSE; goto done; }
    if (index_base != 0) { rc = AIM_ERR_UNSUPPORTED; goto done; }

    basis = H5Gopen2(mol, "basis", H5P_DEFAULT);
    system = H5Gopen2(mol, "system", H5P_DEFAULT);
    rdm = H5Gopen2(mol, "rdm", H5P_DEFAULT);
    integrals = H5Gopen2(mol, "integrals", H5P_DEFAULT);
    aim = H5Gopen2(mol, "aim", H5P_DEFAULT);
    geometry = H5Gopen2(mol, "geometry", H5P_DEFAULT);
    orbitals = H5Gopen2(mol, "orbitals", H5P_DEFAULT);
    metadata = H5Gopen2(mol, "metadata", H5P_DEFAULT);
    if (basis < 0 || system < 0 || rdm < 0 || integrals < 0 || aim < 0 || geometry < 0 ||
        orbitals < 0 || metadata < 0) { rc = AIM_ERR_PARSE; goto groups_done; }
    mw_basis = H5Gopen2(basis, "multiwavelet", H5P_DEFAULT);
    native_fields = H5Gopen2(fields, "native_mra", H5P_DEFAULT);
    native_orbitals = H5Gopen2(orbitals, "native_mra", H5P_DEFAULT);
    native_metadata = H5Gopen2(metadata, "native_mra", H5P_DEFAULT);
    if (mw_basis < 0 || native_fields < 0 || native_orbitals < 0 || native_metadata < 0) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }

    if (!aim_native_mra_read_i32(system, "is_density_source", &is_density_source) ||
        !aim_native_mra_read_i32(system, "pair_density_unavailable", &system_pair_unavailable) ||
        !aim_native_mra_read_i32(system, "no_exchange", &no_exchange) ||
        !aim_native_mra_read_i32(rdm, "pair_density_unavailable", &rdm_pair_unavailable) ||
        !aim_native_mra_read_i32(integrals, "has_integrals", &has_integrals) ||
        !aim_native_mra_read_i32(aim, "has_bie", &has_bie)) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (is_density_source != 1 || system_pair_unavailable != 1 || rdm_pair_unavailable != 1 ||
        no_exchange != 1 || has_integrals != 0 || has_bie != 0) {
        rc = AIM_ERR_UNSUPPORTED;
        goto groups_done;
    }
    rc = aim_native_mra_selected_state(rdm, state_id);
    if (rc != AIM_OK) goto groups_done;

    if (!aim_native_mra_read_i32(mw_basis, "native_representation_version", &representation_version) ||
        !aim_native_mra_read_i32(native_fields, "schema_version", &field_schema_version) ||
        !aim_native_mra_read_i32(native_orbitals, "schema_version", &orbital_schema_version) ||
        !aim_native_mra_read_i32(mw_basis, "basis_order", &basis_order) ||
        !aim_native_mra_read_i32(mw_basis, "initial_level", &initial_level) ||
        !aim_native_mra_read_i32(mw_basis, "max_refine_level", &max_refine_level) ||
        !aim_native_mra_read_i32(mw_basis, "truncate_mode", &truncate_mode) ||
        !aim_native_mra_read_i32(mw_basis, "autorefine", &autorefine) ||
        !aim_native_mra_read_i32(mw_basis, "truncate_on_project", &truncate_on_project) ||
        !aim_native_mra_read_f64(mw_basis, "mra_threshold", &threshold) ||
        !aim_native_mra_read_i64(native_orbitals, "orbital_count", &orbital_count)) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (representation_version != 1 || field_schema_version != 1 || orbital_schema_version != 1 ||
        !aim_native_mra_string_is(mw_basis, "native_representation", "madness.mra.function") ||
        !aim_native_mra_string_is(mw_basis, "scaling_basis", "normalized_shifted_legendre") ||
        !aim_native_mra_string_is(mw_basis, "coordinate_frame", "madness_oriented_cartesian") ||
        !aim_native_mra_string_is(mw_basis, "coefficient_layout", "C_row_major_xyz_z_fastest") ||
        !aim_native_mra_string_is(mw_basis, "tree_state", "reconstructed") ||
        !aim_native_mra_string_is(native_fields, "representation", "madness.mra.function") ||
        !aim_native_mra_string_is(native_fields, "coordinate_frame", "madness_oriented_cartesian") ||
        !aim_native_mra_string_is(native_orbitals, "representation", "madness.mra.function") ||
        !aim_native_mra_string_is(native_orbitals, "coordinate_frame", "madness_oriented_cartesian") ||
        !aim_native_mra_string_is(native_metadata, "producer", "MADNESS")) {
        rc = AIM_ERR_UNSUPPORTED;
        goto groups_done;
    }
    if (!isfinite(threshold) || threshold <= 0.0 || basis_order < 1 || initial_level < 0 ||
        max_refine_level < initial_level || truncate_mode < 0 || truncate_mode > 3 ||
        (autorefine != 0 && autorefine != 1) || (truncate_on_project != 0 && truncate_on_project != 1) ||
        orbital_count < 0) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    /* Cell addressing is computed from binary64 source coordinates. Deeper dyadic cells are not reliably
     * distinguishable after normalization and multiplication, even though their integer keys still fit. */
    if (basis_order > AIM_NATIVE_MRA_MAX_ORDER || max_refine_level > 52) {
        rc = AIM_ERR_UNSUPPORTED;
        goto groups_done;
    }
    if (!aim_native_mra_read_string(native_fields, "status", status, sizeof(status))) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (strcmp(status, "available") != 0) {
        if (strcmp(status, "unavailable") != 0 ||
            !aim_native_mra_read_string(native_fields, "unavailable_reason", unavailable_reason,
                                        sizeof(unavailable_reason)) || unavailable_reason[0] == '\0') {
            rc = AIM_ERR_PARSE;
        } else {
            rc = AIM_ERR_UNSUPPORTED;
        }
        goto groups_done;
    }
    if (!aim_native_mra_read_string(native_orbitals, "status", orbital_status, sizeof(orbital_status))) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (strcmp(orbital_status, "available") == 0) {
        if (orbital_count <= 0) { rc = AIM_ERR_PARSE; goto groups_done; }
        orbitals_in_file = 1;
    } else if (strcmp(orbital_status, "unavailable") != 0) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (!orbitals_in_file) {
        unavailable_reason[0] = '\0';
        if (orbital_count != 0 ||
            !aim_native_mra_read_string(native_orbitals, "unavailable_reason", unavailable_reason,
                                        sizeof(unavailable_reason)) || unavailable_reason[0] == '\0') {
            rc = AIM_ERR_PARSE;
            goto groups_done;
        }
    }

    if (!aim_native_mra_string_is(native_metadata, "producer_license", "GPL-2.0-or-later")) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    if (!aim_native_mra_read_array(mw_basis, "cell_bohr", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, cell_dims, cell) ||
        !aim_native_mra_read_array(mw_basis, "boundary_condition_codes", H5T_STD_I32LE, H5T_NATIVE_INT32,
                                   2, bc_dims, boundary_codes)) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    for (int d = 0; d < 3; ++d) {
        if (!isfinite(cell[2 * d]) || !isfinite(cell[2 * d + 1]) || !(cell[2 * d + 1] > cell[2 * d]) ||
            !isfinite(cell[2 * d + 1] - cell[2 * d])) { rc = AIM_ERR_PARSE; goto groups_done; }
        if (boundary_codes[2 * d] != AIM_NATIVE_MRA_BC_FREE ||
            boundary_codes[2 * d + 1] != AIM_NATIVE_MRA_BC_FREE) {
            rc = AIM_ERR_UNSUPPORTED;
            goto groups_done;
        }
    }
    if (!aim_native_mra_read_i32(geometry, "n_atoms", &n_atoms)) { rc = AIM_ERR_PARSE; goto groups_done; }
    if (n_atoms <= 0 || (size_t)n_atoms > SIZE_MAX / (3u * sizeof(double))) { rc = AIM_ERR_RANGE; goto groups_done; }
    coord_dims[0] = (hsize_t)n_atoms;
    density = (aim_native_mra_density *)calloc(1u, sizeof(*density));
    if (!density) { rc = AIM_ERR_NOMEM; goto groups_done; }
    density->n_centers = n_atoms;
    density->center_xyz = (double *)malloc((size_t)n_atoms * 3u * sizeof(double));
    if (!density->center_xyz) { rc = AIM_ERR_NOMEM; goto groups_done; }
    if (!aim_native_mra_read_array(geometry, "coordinates_bohr", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE,
                                   2, coord_dims, density->center_xyz)) {
        rc = AIM_ERR_PARSE;
        goto groups_done;
    }
    for (int32_t a = 0; a < n_atoms; ++a) for (int d = 0; d < 3; ++d) {
        const double x = density->center_xyz[3 * (size_t)a + (size_t)d];
        if (!isfinite(x) || x < cell[2 * d] || x > cell[2 * d + 1]) { rc = AIM_ERR_PARSE; goto groups_done; }
    }
    density->state_id = state_id;
    density->basis_order = basis_order;
    density->mra_threshold = threshold;
    memcpy(density->cell, cell, sizeof(cell));
    memcpy(density->boundary_codes, boundary_codes, sizeof(boundary_codes));
    density->orbitals_in_file = orbitals_in_file;
    density->orbital_count_in_file = orbital_count;
    density_group = H5Gopen2(native_fields, "density", H5P_DEFAULT);
    if (density_group < 0) { rc = AIM_ERR_PARSE; goto groups_done; }
    rc = aim_native_mra_read_tree(density_group, basis_order, max_refine_level, state_id, density);
    H5Gclose(density_group);
    density_group = -1;

groups_done:
    if (density_group >= 0) H5Gclose(density_group);
    if (metadata >= 0) H5Gclose(metadata);
    if (orbitals >= 0) H5Gclose(orbitals);
    if (geometry >= 0) H5Gclose(geometry);
    if (aim >= 0) H5Gclose(aim);
    if (integrals >= 0) H5Gclose(integrals);
    if (rdm >= 0) H5Gclose(rdm);
    if (system >= 0) H5Gclose(system);
    if (basis >= 0) H5Gclose(basis);
    if (native_metadata >= 0) H5Gclose(native_metadata);
    if (native_orbitals >= 0) H5Gclose(native_orbitals);
    if (native_fields >= 0) H5Gclose(native_fields);
done:
    aim_h5_close_mol_handles(fid, mol, close_mol, fields);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    if (rc != AIM_OK) {
        aim_native_mra_density_destroy(density);
        density = NULL;
    }
    if (status_out) *status_out = rc;
    return density;
}

#else

aim_native_mra_density *aim_h5_load_native_mra_density(
    const char *h5_path,
    int64_t state_id,
    int32_t *status_out)
{
    if (!h5_path || !*h5_path || state_id < 0) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    if (status_out) *status_out = AIM_ERR_UNSUPPORTED;
    return NULL;
}

#endif
