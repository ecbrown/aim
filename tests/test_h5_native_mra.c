/*
 * test_h5_native_mra.c — Independent native-MRA density reader fixtures
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#ifdef AIM_NATIVE_MRA_INTERNAL_TEST
#include "aim_h5_native_mra_internal.h"
#endif

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef AIM_HAVE_HDF5
#include <hdf5.h>

typedef enum native_mra_fixture_kind {
    FIXTURE_VALID = 0,
    FIXTURE_CUSP,
    FIXTURE_VALUE_JUMP,
    FIXTURE_GRADIENT_JUMP,
    FIXTURE_HESSIAN_JUMP,
    FIXTURE_DEEP_SMOOTH,
    FIXTURE_CANCELLATION_SMOOTH,
    FIXTURE_TINY_LINEAR,
    FIXTURE_ZERO_FIELD,
    FIXTURE_DUPLICATE_KEY,
    FIXTURE_DUPLICATE_COEFF_MAP,
    FIXTURE_EMPTY_LEAF,
    FIXTURE_MISSING_CHILD,
    FIXTURE_BAD_COEFF_MAP,
    FIXTURE_NONFINITE_COEFF,
    FIXTURE_WRONG_KEY_TYPE,
    FIXTURE_DENSITY_UNAVAILABLE,
    FIXTURE_CONTRADICTORY_PAIR_STATUS,
    FIXTURE_UNSUPPORTED_VERSION,
    FIXTURE_UNSUPPORTED_BOUNDARY
} native_mra_fixture_kind;

static void fill_quadratic_coefficients(double *coefficients, const int64_t key[4], double alpha)
{
    const double width = ldexp(1.0, -(int)key[0]);
    const double width_3_2 = width * sqrt(width);
    const double width_5_2 = width * width * sqrt(width);
    const double width_7_2 = width * width * width * sqrt(width);
    double delta[3];
    double mean_square = 0.0;
    for (int d = 0; d < 3; ++d) {
        delta[d] = ((double)key[d + 1] + 0.5) * width - 0.5;
        mean_square += delta[d] * delta[d] + width * width / 12.0;
    }
    coefficients[0] = width_3_2 * (2.0 - alpha * mean_square);
    for (int d = 0; d < 3; ++d) {
        const size_t linear_index = d == 0 ? 9u : (d == 1 ? 3u : 1u);
        const size_t quadratic_index = d == 0 ? 18u : (d == 1 ? 6u : 2u);
        coefficients[linear_index] = -alpha * delta[d] * width_5_2 / sqrt(3.0);
        coefficients[quadratic_index] = -alpha * width_7_2 * sqrt(5.0) / 30.0;
    }
}

static void fill_piecewise_cusp_coefficients(
    double *coefficients, const int64_t key[4], double alpha, double beta)
{
    const double width = ldexp(1.0, -(int)key[0]);
    const double width_3_2 = width * sqrt(width);
    const double width_5_2 = width * width * sqrt(width);
    const double width_7_2 = width * width * width * sqrt(width);
    double delta[3];
    double mean_square = 0.0;
    double cusp_mean = 0.0;
    for (int d = 0; d < 3; ++d) {
        delta[d] = ((double)key[d + 1] + 0.5) * width - 0.5;
        mean_square += delta[d] * delta[d] + width * width / 12.0;
        cusp_mean += fabs(delta[d]);
    }
    coefficients[0] = width_3_2 * (2.0 - beta * cusp_mean - alpha * mean_square);
    for (int d = 0; d < 3; ++d) {
        const size_t linear_index = d == 0 ? 9u : (d == 1 ? 3u : 1u);
        const size_t quadratic_index = d == 0 ? 18u : (d == 1 ? 6u : 2u);
        const double slope = -beta * (delta[d] < 0.0 ? -1.0 : 1.0) - 2.0 * alpha * delta[d];
        coefficients[linear_index] = slope * width_5_2 / (2.0 * sqrt(3.0));
        coefficients[quadratic_index] = -alpha * width_7_2 * sqrt(5.0) / 30.0;
    }
}

static int put_string(hid_t group, const char *name, const char *value)
{
    hid_t type = H5Tcopy(H5T_C_S1);
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t did = -1;
    const size_t length = strlen(value) + 1u;
    int ok = 0;
    if (type < 0 || space < 0 || H5Tset_size(type, length) < 0 ||
        H5Tset_strpad(type, H5T_STR_NULLTERM) < 0) goto done;
    did = H5Dcreate2(group, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (did >= 0 && H5Dwrite(did, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, value) >= 0) ok = 1;
done:
    if (did >= 0) H5Dclose(did);
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    return ok;
}

static int put_i32_scalar(hid_t group, const char *name, int32_t value)
{
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t did = -1;
    int ok = 0;
    if (space < 0) return 0;
    did = H5Dcreate2(group, name, H5T_STD_I32LE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (did >= 0 && H5Dwrite(did, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &value) >= 0) ok = 1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(space);
    return ok;
}

static int put_i64_scalar(hid_t group, const char *name, int64_t value)
{
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t did = -1;
    int ok = 0;
    if (space < 0) return 0;
    did = H5Dcreate2(group, name, H5T_STD_I64LE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (did >= 0 && H5Dwrite(did, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, &value) >= 0) ok = 1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(space);
    return ok;
}

static int put_f64_scalar(hid_t group, const char *name, double value)
{
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t did = -1;
    int ok = 0;
    if (space < 0) return 0;
    did = H5Dcreate2(group, name, H5T_IEEE_F64LE, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (did >= 0 && H5Dwrite(did, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &value) >= 0) ok = 1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(space);
    return ok;
}

static int put_array(
    hid_t group, const char *name, hid_t file_type, hid_t memory_type, int rank,
    const hsize_t *dims, const void *values)
{
    hid_t space = H5Screate_simple(rank, dims, NULL);
    hid_t did = -1;
    int ok = 0;
    if (space < 0) return 0;
    did = H5Dcreate2(group, name, file_type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (did >= 0 && H5Dwrite(did, memory_type, H5S_ALL, H5S_ALL, H5P_DEFAULT, values) >= 0) ok = 1;
    if (did >= 0) H5Dclose(did);
    H5Sclose(space);
    return ok;
}

static int put_string_attr(hid_t loc, const char *name, const char *value)
{
    hid_t type = H5Tcopy(H5T_C_S1);
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t aid = -1;
    int ok = 0;
    if (type < 0 || space < 0 || H5Tset_size(type, strlen(value) + 1u) < 0 ||
        H5Tset_strpad(type, H5T_STR_NULLTERM) < 0) goto done;
    aid = H5Acreate2(loc, name, type, space, H5P_DEFAULT, H5P_DEFAULT);
    if (aid >= 0 && H5Awrite(aid, type, value) >= 0) ok = 1;
done:
    if (aid >= 0) H5Aclose(aid);
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    return ok;
}

static int put_i32_attr(hid_t loc, const char *name, int32_t value)
{
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t aid = -1;
    int ok = 0;
    if (space < 0) return 0;
    aid = H5Acreate2(loc, name, H5T_STD_I32LE, space, H5P_DEFAULT, H5P_DEFAULT);
    if (aid >= 0 && H5Awrite(aid, H5T_NATIVE_INT32, &value) >= 0) ok = 1;
    if (aid >= 0) H5Aclose(aid);
    H5Sclose(space);
    return ok;
}

static int put_i64_attr(hid_t loc, const char *name, int64_t value)
{
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t aid = -1;
    int ok = 0;
    if (space < 0) return 0;
    aid = H5Acreate2(loc, name, H5T_STD_I64LE, space, H5P_DEFAULT, H5P_DEFAULT);
    if (aid >= 0 && H5Awrite(aid, H5T_NATIVE_INT64, &value) >= 0) ok = 1;
    if (aid >= 0) H5Aclose(aid);
    H5Sclose(space);
    return ok;
}

static hid_t make_group(hid_t parent, const char *name)
{
    return H5Gcreate2(parent, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
}

static int write_fixture(const char *path, native_mra_fixture_kind kind)
{
    hid_t file = -1;
    hid_t geometry = -1, system = -1, basis = -1, mw = -1;
    hid_t orbitals = -1, native_orbitals = -1, rdm = -1, states = -1, state = -1;
    hid_t fields = -1, native_fields = -1, density = -1, integrals = -1, aim_group = -1;
    hid_t metadata = -1, native_metadata = -1;
    int ok = 0;
    const int32_t atom_count = 2;
    const double coords[6] = {0.4, 0.5, 0.5, 0.6, 0.5, 0.5};
    const int32_t pair_unavailable = kind == FIXTURE_CONTRADICTORY_PAIR_STATUS ? 0 : 1;
    const hsize_t coord_dims[2] = {2u, 3u};
    hsize_t dims32[2] = {3u, 2u};
    const double cell[6] = {0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
    int32_t boundary_codes[6] = {2, 2, 2, 2, 2, 2};
    if (kind == FIXTURE_UNSUPPORTED_BOUNDARY) boundary_codes[1] = 1;
    file = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    if (file < 0 || !put_string_attr(file, "format", "aim_h5") ||
        !put_string_attr(file, "format_version", "1.0.0") ||
        !put_string_attr(file, "units", "hartree_atomic_units") || !put_i32_attr(file, "index_base", 0)) goto done;
    geometry = make_group(file, "geometry");
    system = make_group(file, "system");
    basis = make_group(file, "basis");
    orbitals = make_group(file, "orbitals");
    rdm = make_group(file, "rdm");
    fields = make_group(file, "fields");
    integrals = make_group(file, "integrals");
    aim_group = make_group(file, "aim");
    metadata = make_group(file, "metadata");
    if (geometry < 0 || system < 0 || basis < 0 || orbitals < 0 || rdm < 0 || fields < 0 ||
        integrals < 0 || aim_group < 0 || metadata < 0) goto done;

    if (!put_i32_scalar(geometry, "n_atoms", atom_count) ||
        !put_array(geometry, "coordinates_bohr", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, coord_dims, coords) ||
        !put_i32_scalar(system, "is_density_source", 1) ||
        !put_i32_scalar(system, "pair_density_unavailable", pair_unavailable) ||
        !put_i32_scalar(system, "no_exchange", 1) ||
        !put_i32_scalar(rdm, "pair_density_unavailable", pair_unavailable) ||
        !put_i32_scalar(integrals, "has_integrals", 0) || !put_i32_scalar(aim_group, "has_bie", 0)) goto done;

    states = make_group(rdm, "state_catalog");
    if (states < 0 || !put_i64_attr(states, "record_count", 1)) goto done;
    state = make_group(states, "state_00000000000000000000");
    if (state < 0 || !put_i64_scalar(state, "state_id", 0) || !put_i32_scalar(state, "selected", 1) ||
        !put_i32_scalar(state, "solved", 1) || !put_i32_scalar(state, "converged", 1)) goto done;

    mw = make_group(basis, "multiwavelet");
    if (mw < 0 || !put_i32_scalar(mw, "native_representation_version",
                                   kind == FIXTURE_UNSUPPORTED_VERSION ? 2 : 1) ||
        !put_i32_scalar(mw, "basis_order", 3) || !put_i32_scalar(mw, "initial_level", 1) ||
        !put_i32_scalar(mw, "max_refine_level", 5) || !put_i32_scalar(mw, "truncate_mode", 0) ||
        !put_i32_scalar(mw, "autorefine", 1) || !put_i32_scalar(mw, "truncate_on_project", 0) ||
        !put_f64_scalar(mw, "mra_threshold", 1.0e-6) ||
        !put_string(mw, "native_representation", "madness.mra.function") ||
        !put_string(mw, "scaling_basis", "normalized_shifted_legendre") ||
        !put_string(mw, "coordinate_frame", "madness_oriented_cartesian") ||
        !put_string(mw, "coefficient_layout", "C_row_major_xyz_z_fastest") ||
        !put_string(mw, "tree_state", "reconstructed") ||
        !put_array(mw, "cell_bohr", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 2, dims32, cell) ||
        !put_array(mw, "boundary_condition_codes", H5T_STD_I32LE, H5T_NATIVE_INT32, 2, dims32,
                   boundary_codes)) goto done;

    native_fields = make_group(fields, "native_mra");
    native_orbitals = make_group(orbitals, "native_mra");
    if (native_fields < 0 || native_orbitals < 0 || !put_i32_scalar(native_fields, "schema_version", 1) ||
        !put_string(native_fields, "representation", "madness.mra.function") ||
        !put_string(native_fields, "coordinate_frame", "madness_oriented_cartesian") ||
        !put_string(native_fields, "status", kind == FIXTURE_DENSITY_UNAVAILABLE ? "unavailable" : "available") ||
        !put_i32_scalar(native_orbitals, "schema_version", 1) ||
        !put_string(native_orbitals, "representation", "madness.mra.function") ||
        !put_string(native_orbitals, "coordinate_frame", "madness_oriented_cartesian") ||
        !put_string(native_orbitals, "status", "unavailable") ||
        !put_i64_scalar(native_orbitals, "orbital_count", 0) ||
        !put_string(native_orbitals, "unavailable_reason", "not included in fixture")) goto done;
    if (kind == FIXTURE_DENSITY_UNAVAILABLE &&
        !put_string(native_fields, "unavailable_reason", "native density unavailable")) goto done;

    if (kind != FIXTURE_DENSITY_UNAVAILABLE) {
        density = make_group(native_fields, "density");
        if (density < 0 || !put_string(density, "role", "density") ||
            !put_i64_scalar(density, "state_id", 0) || !put_i64_scalar(density, "orbital_index", -1) ||
            !put_i32_scalar(density, "has_occupation", 0)) goto done;
        int64_t keys[25u * 4u] = {0};
        uint8_t flags[25u * 2u] = {0u};
        int64_t map[24] = {0};
        size_t n_nodes = 1u;
        size_t n_coeff = 1u;
        flags[1] = 1u;
        if (kind == FIXTURE_DUPLICATE_KEY) {
            n_nodes = 2u;
            flags[3] = 1u;
        } else if (kind == FIXTURE_MISSING_CHILD) {
            n_nodes = 2u;
            keys[4] = 1; keys[5] = 0; keys[6] = 0; keys[7] = 0;
            flags[0] = 1u; flags[1] = 0u;
            flags[2] = 0u; flags[3] = 1u;
            map[0] = 1;
        } else if (kind == FIXTURE_BAD_COEFF_MAP) {
            map[0] = 2;
        } else if (kind == FIXTURE_EMPTY_LEAF) {
            n_nodes = 9u;
            n_coeff = 7u;
            flags[0] = 1u;
            flags[1] = 0u;
            for (size_t node = 1u; node <= 8u; ++node) {
                keys[4u * node] = 1;
                keys[4u * node + 1u] = (int64_t)((node - 1u) / 4u);
                keys[4u * node + 2u] = (int64_t)(((node - 1u) / 2u) % 2u);
                keys[4u * node + 3u] = (int64_t)((node - 1u) % 2u);
                if (node <= 7u) {
                    flags[2u * node + 1u] = 1u;
                    map[node - 1u] = (int64_t)node;
                }
            }
        } else if (kind == FIXTURE_VALID || kind == FIXTURE_CUSP || kind == FIXTURE_VALUE_JUMP ||
                   kind == FIXTURE_GRADIENT_JUMP || kind == FIXTURE_HESSIAN_JUMP || kind == FIXTURE_TINY_LINEAR ||
                   kind == FIXTURE_ZERO_FIELD || kind == FIXTURE_DUPLICATE_COEFF_MAP) {
            n_nodes = 17u;
            n_coeff = 15u;
            flags[0] = 1u;
            flags[1] = 0u;
            for (size_t node = 1u; node <= 8u; ++node) {
                const int bx = (int)((node - 1u) / 4u);
                const int by = (int)(((node - 1u) / 2u) % 2u);
                const int bz = (int)((node - 1u) % 2u);
                keys[4u * node] = 1;
                keys[4u * node + 1u] = bx;
                keys[4u * node + 2u] = by;
                keys[4u * node + 3u] = bz;
                if (node == 1u) flags[2u * node] = 1u;
                else flags[2u * node + 1u] = 1u;
            }
            for (size_t child = 0u; child < 8u; ++child) {
                const size_t node = 9u + child;
                keys[4u * node] = 2;
                keys[4u * node + 1u] = (int64_t)((child >> 2u) & 1u);
                keys[4u * node + 2u] = (int64_t)((child >> 1u) & 1u);
                keys[4u * node + 3u] = (int64_t)(child & 1u);
                flags[2u * node + 1u] = 1u;
            }
            size_t leaf = 0u;
            for (size_t node = 2u; node <= 16u; ++node) map[leaf++] = (int64_t)node;
            for (size_t row = 0u; row < n_coeff / 2u; ++row) {
                const int64_t tmp = map[row];
                map[row] = map[n_coeff - row - 1u];
                map[n_coeff - row - 1u] = tmp;
            }
            if (kind == FIXTURE_DUPLICATE_COEFF_MAP) map[1] = map[0];
        } else if (kind == FIXTURE_DEEP_SMOOTH || kind == FIXTURE_CANCELLATION_SMOOTH) {
            n_nodes = 25u;
            n_coeff = 22u;
            flags[0] = 1u;
            flags[1] = 0u;
            for (size_t child = 0u; child < 8u; ++child) {
                const size_t node = child + 1u;
                const int bx = (int)((child >> 2u) & 1u);
                const int by = (int)((child >> 1u) & 1u);
                const int bz = (int)(child & 1u);
                keys[4u * node] = 1;
                keys[4u * node + 1u] = bx;
                keys[4u * node + 2u] = by;
                keys[4u * node + 3u] = bz;
                flags[2u * node + (child == 4u ? 0u : 1u)] = 1u;
            }
            for (size_t child = 0u; child < 8u; ++child) {
                const size_t node = 9u + child;
                const int bx = (int)((child >> 2u) & 1u);
                const int by = (int)((child >> 1u) & 1u);
                const int bz = (int)(child & 1u);
                keys[4u * node] = 2;
                keys[4u * node + 1u] = 2 + bx;
                keys[4u * node + 2u] = by;
                keys[4u * node + 3u] = bz;
                flags[2u * node + (child == 0u ? 0u : 1u)] = 1u;
            }
            for (size_t child = 0u; child < 8u; ++child) {
                const size_t node = 17u + child;
                const int bx = (int)((child >> 2u) & 1u);
                const int by = (int)((child >> 1u) & 1u);
                const int bz = (int)(child & 1u);
                keys[4u * node] = 3;
                keys[4u * node + 1u] = 4 + bx;
                keys[4u * node + 2u] = by;
                keys[4u * node + 3u] = bz;
                flags[2u * node + 1u] = 1u;
            }
            size_t row = 0u;
            for (size_t node = 1u; node < n_nodes; ++node)
                if (flags[2u * node + 1u]) map[row++] = (int64_t)node;
            if (row != n_coeff) goto done;
        }
        if (!put_i64_scalar(density, "n_nodes", (int64_t)n_nodes) ||
            !put_i64_scalar(density, "n_coeff_nodes", (int64_t)n_coeff)) goto done;
        const hsize_t key_dims[2] = {(hsize_t)n_nodes, 4u};
        const hsize_t flag_dims[2] = {(hsize_t)n_nodes, 2u};
        const hsize_t map_dims[1] = {(hsize_t)n_coeff};
        if (kind == FIXTURE_WRONG_KEY_TYPE) {
            const int32_t keys32[4] = {0, 0, 0, 0};
            const hsize_t wrong_dims[2] = {4u, 1u};
            if (!put_array(density, "keys", H5T_STD_I32LE, H5T_NATIVE_INT32, 2, wrong_dims, keys32)) goto done;
        } else if (!put_array(density, "keys", H5T_STD_I64LE, H5T_NATIVE_INT64, 2, key_dims, keys)) goto done;
        if (!put_array(density, "node_flags", H5T_STD_U8LE, H5T_NATIVE_UINT8, 2, flag_dims, flags) ||
            !put_array(density, "coeff_node_index", H5T_STD_I64LE, H5T_NATIVE_INT64, 1, map_dims, map)) goto done;
        double coefficients[24u * 27u] = {0.0};
        if (kind == FIXTURE_VALID || kind == FIXTURE_CUSP || kind == FIXTURE_VALUE_JUMP ||
            kind == FIXTURE_GRADIENT_JUMP || kind == FIXTURE_HESSIAN_JUMP || kind == FIXTURE_TINY_LINEAR ||
            kind == FIXTURE_ZERO_FIELD || kind == FIXTURE_DEEP_SMOOTH || kind == FIXTURE_CANCELLATION_SMOOTH) {
            const double alpha = kind == FIXTURE_TINY_LINEAR ? 0.0 :
                                 kind == FIXTURE_CANCELLATION_SMOOTH ? -1.0e4 : 0.25;
            const double beta = 0.125;
            for (size_t row = 0u; row < n_coeff; ++row) {
                const size_t node = (size_t)map[row];
                double *co = coefficients + row * 27u;
                if (kind == FIXTURE_CUSP)
                    fill_piecewise_cusp_coefficients(co, keys + 4u * node, alpha, beta);
                else if (kind != FIXTURE_ZERO_FIELD)
                    fill_quadratic_coefficients(co, keys + 4u * node, alpha);
                if (kind == FIXTURE_TINY_LINEAR) {
                    const int64_t level = keys[4u * node];
                    const double width = ldexp(1.0, -(int)level);
                    const double width_3_2 = width * sqrt(width);
                    const double width_5_2 = width * width * sqrt(width);
                    const double center_x = ((double)keys[4u * node + 1u] + 0.5) * width;
                    const double slope = 1.0e-18;
                    co[0] += slope * center_x * width_3_2;
                    co[9] += slope * width_5_2 / (2.0 * sqrt(3.0));
                }
            }
            if (kind == FIXTURE_VALUE_JUMP || kind == FIXTURE_GRADIENT_JUMP || kind == FIXTURE_HESSIAN_JUMP) {
                const double width = 0.5;
                const double width_3_2 = width * sqrt(width);
                const double width_5_2 = width * width * sqrt(width);
                const double width_7_2 = width * width * width * sqrt(width);
                const double jump = 0.125;
                for (size_t row = 0u; row < n_coeff; ++row) {
                    const size_t node = (size_t)map[row];
                    if (keys[4u * node] != 1 || keys[4u * node + 1u] != 1) continue;
                    double *co = coefficients + row * 27u;
                    if (kind == FIXTURE_VALUE_JUMP) co[0] += jump * width_3_2;
                    else if (kind == FIXTURE_GRADIENT_JUMP) {
                        co[0] += jump * width_5_2 / 2.0;
                        co[9] += jump * width_5_2 / (2.0 * sqrt(3.0));
                    } else {
                        co[0] += jump * width_7_2 / 3.0;
                        co[9] += jump * width_7_2 / (2.0 * sqrt(3.0));
                        co[18] += jump * width_7_2 / (6.0 * sqrt(5.0));
                    }
                }
            }
        } else {
            coefficients[0] = 2.0 - 0.25 / 4.0;
            const double quadratic = -0.25 / (6.0 * sqrt(5.0));
            coefficients[18] = quadratic;
            coefficients[6] = quadratic;
            coefficients[2] = quadratic;
        }
        if (kind == FIXTURE_NONFINITE_COEFF) coefficients[0] = NAN;
        const hsize_t coeff_dims[4] = {(hsize_t)n_coeff, 3u, 3u, 3u};
        if (!put_array(density, "coefficients", H5T_IEEE_F64LE, H5T_NATIVE_DOUBLE, 4, coeff_dims,
                       coefficients)) goto done;
    }

    native_metadata = make_group(metadata, "native_mra");
    if (native_metadata < 0 || !put_string(native_metadata, "producer", "MADNESS") ||
        !put_string(native_metadata, "producer_license", "GPL-2.0-or-later")) goto done;
    ok = 1;
done:
    if (native_metadata >= 0) H5Gclose(native_metadata);
    if (density >= 0) H5Gclose(density);
    if (native_orbitals >= 0) H5Gclose(native_orbitals);
    if (native_fields >= 0) H5Gclose(native_fields);
    if (mw >= 0) H5Gclose(mw);
    if (state >= 0) H5Gclose(state);
    if (states >= 0) H5Gclose(states);
    if (metadata >= 0) H5Gclose(metadata);
    if (aim_group >= 0) H5Gclose(aim_group);
    if (integrals >= 0) H5Gclose(integrals);
    if (fields >= 0) H5Gclose(fields);
    if (rdm >= 0) H5Gclose(rdm);
    if (orbitals >= 0) H5Gclose(orbitals);
    if (basis >= 0) H5Gclose(basis);
    if (system >= 0) H5Gclose(system);
    if (geometry >= 0) H5Gclose(geometry);
    if (file >= 0) H5Fclose(file);
    return ok;
}

static int close_enough(double actual, double expected, double tol)
{
    return isfinite(actual) && fabs(actual - expected) <= tol;
}

static int check_quadratic_value(const aim_native_mra_density *density, const double xyz[3])
{
    const double dx = xyz[0] - 0.5;
    const double dy = xyz[1] - 0.5;
    const double dz = xyz[2] - 0.5;
    const double expected_rho = 2.0 - 0.25 * (dx * dx + dy * dy + dz * dz);
    const double expected_grad[3] = {-0.5 * dx, -0.5 * dy, -0.5 * dz};
    const double expected_hess[9] = {-0.5, 0.0, 0.0, 0.0, -0.5, 0.0, 0.0, 0.0, -0.5};
    double rho = 0.0;
    double grad[3] = {0.0, 0.0, 0.0};
    double hess[9] = {0.0};
    if (aim_native_mra_density_eval_point(density, xyz, 2, &rho, grad, hess) != AIM_OK ||
        !close_enough(rho, expected_rho, 4.0e-13)) return 0;
    for (int i = 0; i < 3; ++i) if (!close_enough(grad[i], expected_grad[i], 4.0e-13)) return 0;
    for (int i = 0; i < 9; ++i) if (!close_enough(hess[i], expected_hess[i], 6.0e-13)) return 0;
    return 1;
}

#ifdef AIM_NATIVE_MRA_INTERNAL_TEST
typedef struct expected_incident_leaf {
    int64_t key[4];
    int8_t side[3];
} expected_incident_leaf;

static int check_smooth_incident_case(
    const aim_native_mra_density *density,
    const double xyz[3],
    const expected_incident_leaf *expected,
    int32_t expected_count,
    const char *name)
{
    aim_native_mra_incident_leaf_jet jets[AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES];
    int32_t count = 0;
    const int32_t rc = aim_native_mra_density_incident_leaf_jets(
        density, xyz, 2, AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES, jets, &count);
    if (rc != AIM_OK || count != expected_count) {
        fprintf(stderr, "%s incident enumeration rc=%d count=%d expected=%d\n", name, rc, count, expected_count);
        return 0;
    }
    const double dx = xyz[0] - 0.5;
    const double dy = xyz[1] - 0.5;
    const double dz = xyz[2] - 0.5;
    const double expected_rho = 2.0 - 0.25 * (dx * dx + dy * dy + dz * dz);
    const double expected_grad[3] = {-0.5 * dx, -0.5 * dy, -0.5 * dz};
    const double expected_hess[9] = {-0.5, 0.0, 0.0, 0.0, -0.5, 0.0, 0.0, 0.0, -0.5};
    for (int32_t i = 0; i < count; ++i) {
        if (memcmp(jets[i].key, expected[i].key, sizeof(jets[i].key)) != 0 ||
            memcmp(jets[i].side, expected[i].side, sizeof(jets[i].side)) != 0 ||
            !close_enough(jets[i].rho, expected_rho, 8.0e-13)) {
            fprintf(stderr, "%s incident key/side/value mismatch at row %d\n", name, i);
            return 0;
        }
        for (size_t d = 0u; d < 3u; ++d) {
            if (!close_enough(jets[i].grad[d], expected_grad[d], 8.0e-13)) {
                fprintf(stderr, "%s one-sided gradient mismatch at row %d axis %zu\n", name, i, d);
                return 0;
            }
        }
        for (size_t d = 0u; d < 9u; ++d) {
            if (!close_enough(jets[i].hess[d], expected_hess[d], 2.0e-12)) {
                fprintf(stderr, "%s one-sided Hessian mismatch at row %d component %zu\n", name, i, d);
                return 0;
            }
        }
    }

    double rho = 0.0;
    double grad[3] = {0.0, 0.0, 0.0};
    double hess[9] = {0.0};
    if (aim_native_mra_density_eval_point(density, xyz, 2, &rho, grad, hess) != AIM_OK ||
        !close_enough(rho, expected_rho, 8.0e-13)) {
        fprintf(stderr, "%s ordinary positive-side evaluator changed at interface\n", name);
        return 0;
    }
    for (size_t d = 0u; d < 3u; ++d)
        if (!close_enough(grad[d], expected_grad[d], 8.0e-13)) return 0;
    for (size_t d = 0u; d < 9u; ++d)
        if (!close_enough(hess[d], expected_hess[d], 2.0e-12)) return 0;
    return 1;
}

static int run_smooth_incident_checks(const aim_native_mra_density *density)
{
    static const expected_incident_leaf center[] = {
        {{1, 0, 0, 1}, {-1, -1, 1}}, {{1, 0, 1, 0}, {-1, 1, -1}},
        {{1, 0, 1, 1}, {-1, 1, 1}}, {{1, 1, 0, 0}, {1, -1, -1}},
        {{1, 1, 0, 1}, {1, -1, 1}}, {{1, 1, 1, 0}, {1, 1, -1}},
        {{1, 1, 1, 1}, {1, 1, 1}}, {{2, 1, 1, 1}, {-1, -1, -1}}
    };
    /* At level 2, key 1 covers [1/4,1/2], so x=1/2 is its upper face (-1).
     * The y=1/4 hanging subface is upper for key 0 and lower for key 1. */
    static const expected_incident_leaf face[] = {
        {{1, 1, 0, 0}, {1, 0, 0}}, {{2, 1, 0, 0}, {-1, 0, 0}}
    };
    static const expected_incident_leaf hanging_subface[] = {
        {{1, 1, 0, 0}, {1, 0, 0}}, {{2, 1, 0, 0}, {-1, -1, 0}},
        {{2, 1, 1, 0}, {-1, 1, 0}}
    };
    static const expected_incident_leaf edge[] = {
        {{1, 0, 1, 0}, {-1, 1, 0}}, {{1, 1, 0, 0}, {1, -1, 0}},
        {{1, 1, 1, 0}, {1, 1, 0}}, {{2, 1, 1, 0}, {-1, -1, 0}}
    };
    static const expected_incident_leaf lower_corner[] = {{{2, 0, 0, 0}, {1, 1, 1}}};
    static const expected_incident_leaf upper_corner[] = {{{1, 1, 1, 1}, {-1, -1, -1}}};
    const double center_xyz[3] = {0.5, 0.5, 0.5};
    const double face_xyz[3] = {0.5, 0.125, 0.125};
    const double hanging_xyz[3] = {0.5, 0.25, 0.125};
    const double edge_xyz[3] = {0.5, 0.5, 0.125};
    const double lower_xyz[3] = {0.0, 0.0, 0.0};
    const double upper_xyz[3] = {1.0, 1.0, 1.0};
    if (!check_smooth_incident_case(density, center_xyz, center, 8, "mixed-depth vertex") ||
        !check_smooth_incident_case(density, face_xyz, face, 2, "mixed-depth face") ||
        !check_smooth_incident_case(density, hanging_xyz, hanging_subface, 3, "hanging subface") ||
        !check_smooth_incident_case(density, edge_xyz, edge, 4, "mixed-depth edge") ||
        !check_smooth_incident_case(density, lower_xyz, lower_corner, 1, "closed lower boundary") ||
        !check_smooth_incident_case(density, upper_xyz, upper_corner, 1, "closed upper boundary")) return 0;

    aim_native_mra_incident_leaf_jet one[AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES];
    int32_t count = 0;
    if (aim_native_mra_density_incident_leaf_jets(density, center_xyz, 2, 1, one, &count) != AIM_ERR_RANGE ||
        count != 8) {
        fprintf(stderr, "incident capacity preflight did not report the required count\n");
        return 0;
    }
    return 1;
}

static int run_piecewise_cusp_fixture(const char *path)
{
    static const expected_incident_leaf expected[] = {
        {{1, 0, 0, 1}, {-1, -1, 1}}, {{1, 0, 1, 0}, {-1, 1, -1}},
        {{1, 0, 1, 1}, {-1, 1, 1}}, {{1, 1, 0, 0}, {1, -1, -1}},
        {{1, 1, 0, 1}, {1, -1, 1}}, {{1, 1, 1, 0}, {1, 1, -1}},
        {{1, 1, 1, 1}, {1, 1, 1}}, {{2, 1, 1, 1}, {-1, -1, -1}}
    };
    if (!write_fixture(path, FIXTURE_CUSP)) return 0;
    int32_t status = AIM_ERR_PARSE;
    aim_native_mra_density *density = aim_h5_load_native_mra_density(path, 0, &status);
    if (!density || status != AIM_OK) {
        fprintf(stderr, "piecewise cusp fixture did not load: %d\n", status);
        aim_native_mra_density_destroy(density);
        return 0;
    }

    aim_native_mra_incident_leaf_jet jets[AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES];
    const double origin[3] = {0.5, 0.5, 0.5};
    int32_t count = 0;
    const int32_t rc = aim_native_mra_density_incident_leaf_jets(
        density, origin, 2, AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES, jets, &count);
    double min_grad[3] = {DBL_MAX, DBL_MAX, DBL_MAX};
    double max_grad[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    double min_rho = DBL_MAX;
    double max_rho = -DBL_MAX;
    if (rc != AIM_OK || count != 8) {
        fprintf(stderr, "piecewise cusp incident enumeration rc=%d count=%d\n", rc, count);
        aim_native_mra_density_destroy(density);
        return 0;
    }
    for (int32_t i = 0; i < count; ++i) {
        if (memcmp(jets[i].key, expected[i].key, sizeof(jets[i].key)) != 0 ||
            memcmp(jets[i].side, expected[i].side, sizeof(jets[i].side)) != 0) {
            fprintf(stderr, "piecewise cusp incident key/side mismatch at row=%d\n", i);
            aim_native_mra_density_destroy(density);
            return 0;
        }
        const double width = ldexp(1.0, -(int)jets[i].key[0]);
        for (int d = 0; d < 3; ++d) {
            const double delta = ((double)jets[i].key[d + 1] + 0.5) * width - 0.5;
            const double sign = delta < 0.0 ? -1.0 : 1.0;
            const double expected_grad = -0.125 * sign;
            if (!close_enough(jets[i].grad[d], expected_grad, 1.0e-12)) {
                fprintf(stderr, "piecewise cusp analytic one-sided gradient mismatch row=%d axis=%d\n", i, d);
                aim_native_mra_density_destroy(density);
                return 0;
            }
            if (jets[i].grad[d] < min_grad[d]) min_grad[d] = jets[i].grad[d];
            if (jets[i].grad[d] > max_grad[d]) max_grad[d] = jets[i].grad[d];
        }
        const double expected_hess[9] = {-0.5, 0.0, 0.0, 0.0, -0.5, 0.0, 0.0, 0.0, -0.5};
        for (size_t d = 0u; d < 9u; ++d) {
            if (!close_enough(jets[i].hess[d], expected_hess[d], 2.0e-12)) {
                fprintf(stderr, "piecewise cusp analytic one-sided Hessian mismatch row=%d component=%zu\n",
                        i, d);
                aim_native_mra_density_destroy(density);
                return 0;
            }
        }
        if (!close_enough(jets[i].rho, 2.0, 1.0e-12)) {
            fprintf(stderr, "piecewise cusp fixture is not value-continuous at the vertex\n");
            aim_native_mra_density_destroy(density);
            return 0;
        }
        if (jets[i].rho < min_rho) min_rho = jets[i].rho;
        if (jets[i].rho > max_rho) max_rho = jets[i].rho;
    }
    if (max_rho - min_rho > 1.0e-12 || !close_enough(max_grad[0] - min_grad[0], 0.25, 2.0e-12) ||
        !close_enough(max_grad[1] - min_grad[1], 0.25, 2.0e-12) ||
        !close_enough(max_grad[2] - min_grad[2], 0.25, 2.0e-12)) {
        fprintf(stderr, "piecewise cusp did not produce a common value and distinct one-sided gradients\n");
        aim_native_mra_density_destroy(density);
        return 0;
    }
    double ordinary_rho = 0.0;
    double ordinary_grad[3] = {0.0, 0.0, 0.0};
    double ordinary_hess[9] = {0.0};
    if (aim_native_mra_density_eval_point(density, origin, 2, &ordinary_rho, ordinary_grad, ordinary_hess) != AIM_OK ||
        !close_enough(ordinary_rho, 2.0, 1.0e-12) || !close_enough(ordinary_grad[0], -0.125, 1.0e-12) ||
        !close_enough(ordinary_grad[1], -0.125, 1.0e-12) || !close_enough(ordinary_grad[2], -0.125, 1.0e-12)) {
        fprintf(stderr, "ordinary positive-side cusp evaluator no longer chooses the high-side leaf\n");
        aim_native_mra_density_destroy(density);
        return 0;
    }
    printf("piecewise cusp witness: incident=%d rho_spread=%.3e gradient_spread=(%.6g,%.6g,%.6g); "
           "smooth C1 classification refused\n",
           count, max_rho - min_rho, max_grad[0] - min_grad[0], max_grad[1] - min_grad[1],
           max_grad[2] - min_grad[2]);
    aim_native_mra_density_destroy(density);
    return 1;
}

static void report_native_mra_c2_worst_patch(
    const aim_native_mra_density_info *info,
    const aim_native_mra_face_c2_report *report,
    int32_t component,
    const double nucleus_bohr[3])
{
    static const char *const axes[3] = {"x", "y", "z"};
    static const char *const components[AIM_NATIVE_MRA_C2_COMPONENTS] = {
        "rho", "gx", "gy", "gz", "hxx", "hxy", "hxz", "hyy", "hyz", "hzz"};
    if (!info || !report || !nucleus_bohr || component < 0 || component >= AIM_NATIVE_MRA_C2_COMPONENTS ||
        report->worst_axis[component] < 0 || report->worst_axis[component] > 2) return;
    const int32_t axis = report->worst_axis[component];
    const int64_t *left = report->left_key[component];
    const int64_t *right = report->right_key[component];
    const int64_t *patch = left[0] >= right[0] ? left : right;
    const double face_fraction = ldexp((double)(left[axis + 1] + 1), -(int)left[0]);
    const double face_coordinate = info->cell_bohr[2 * axis] +
                                   (info->cell_bohr[2 * axis + 1] - info->cell_bohr[2 * axis]) * face_fraction;
    const int32_t tangent0 = (axis + 1) % 3;
    const int32_t tangent1 = (axis + 2) % 3;
    double patch_lower[3] = {0.0, 0.0, 0.0};
    double patch_upper[3] = {0.0, 0.0, 0.0};
    int nucleus_touches_closed_patch = nucleus_bohr[axis] == face_coordinate;
    for (int32_t d = 0; d < 3; ++d) {
        const double cell_lower = info->cell_bohr[2 * d];
        const double cell_width = info->cell_bohr[2 * d + 1] - cell_lower;
        const double lower_fraction = ldexp((double)patch[d + 1], -(int)patch[0]);
        const double upper_fraction = ldexp((double)(patch[d + 1] + 1), -(int)patch[0]);
        patch_lower[d] = cell_lower + cell_width * lower_fraction;
        patch_upper[d] = cell_lower + cell_width * upper_fraction;
        if (d != axis && (nucleus_bohr[d] < patch_lower[d] || nucleus_bohr[d] > patch_upper[d]))
            nucleus_touches_closed_patch = 0;
    }
    printf("C2 partial-worst component=%s axis=%s left_key=(%lld,%lld,%lld,%lld) "
           "right_key=(%lld,%lld,%lld,%lld) face=%.17g tangent_%s=[%.17g,%.17g] "
           "tangent_%s=[%.17g,%.17g] "
           "nucleus_on_closed_patch=%d ratio=%.17g residual=%.17g roundoff=%.17g tolerance=%.17g\n",
           components[component], axes[axis], (long long)left[0], (long long)left[1], (long long)left[2],
           (long long)left[3], (long long)right[0], (long long)right[1], (long long)right[2],
           (long long)right[3], face_coordinate, axes[tangent0], patch_lower[tangent0], patch_upper[tangent0],
           axes[tangent1], patch_lower[tangent1], patch_upper[tangent1], nucleus_touches_closed_patch,
           report->worst_ratio[component], report->worst_residual_bound[component],
           report->worst_roundoff_bound[component], report->worst_total_tolerance[component]);
}

static int run_native_mra_incident_probe(const char *path)
{
    /* Independent 192-bit endpoint limits from the exact archive and its coefficient oracle.
     * The opt-in caller must verify the named input SHA before invocation. max_abs_terms comes from
     * the independent coefficient oracle; 2048*DBL_EPSILON bounds the fixed 512-term contraction. */
    static const struct {
        int64_t key[4];
        int8_t side[3];
        double jet[10]; /* rho, gx, gy, gz, xx, xy, xz, yy, yz, zz */
    } expected[8] = {
        {{12, 2047, 2047, 2047}, {-1, -1, -1},
         {3.5922263907568171, 8.0064593909364105, 8.006459390920276, 8.0064593909143051,
          -5418.6227918332982, 4936.5121902826472, 4936.5121902808655, -5418.622791855997,
          4936.5121902476063, -5418.6227918649736}},
        {{12, 2047, 2047, 2048}, {-1, -1, 1},
         {3.5922263907568457, 8.0064593909680741, 8.0064593909714476, -8.0064593909878804,
          -5418.6227918141844, 4936.5121903485294, -4936.5121903551785, -5418.6227918092361,
          -4936.5121903719373, -5418.6227917895924}},
        {{12, 2047, 2048, 2047}, {-1, 1, -1},
         {3.5922263907567967, 8.0064593909218621, -8.0064593909237708, 8.0064593909490638,
          -5418.6227918580995, -4936.5121902519358, 4936.5121902862141, -5418.6227918486963,
          -4936.5121902943636, -5418.6227918219243}},
        {{12, 2047, 2048, 2048}, {-1, 1, 1},
         {3.5922263907567997, 8.0064593909162059, -8.0064593909378291, -8.006459390952112,
          -5418.6227918625635, -4936.512190247689, -4936.5121902650094, -5418.6227918344226,
          4936.512190282529, -5418.6227918185222}},
        {{12, 2048, 2047, 2047}, {1, -1, -1},
         {3.5922263907568111, -8.006459390936106, 8.0064593909407457, 8.0064593909405543,
          -5418.6227918432676, -4936.5121902833389, -4936.512190300117, -5418.6227918351527,
          4936.5121902901678, -5418.6227918311427}},
        {{12, 2048, 2047, 2048}, {1, -1, 1},
         {3.5922263907568402, -8.006459390971554, 8.0064593909625638, -8.0064593909740346,
          -5418.6227918024882, -4936.5121903198338, 4936.5121903323984, -5418.6227918169935,
          -4936.5121903087491, -5418.6227917989583}},
        {{12, 2048, 2048, 2047}, {1, 1, -1},
         {3.5922263907567896, -8.0064593909051273, -8.0064593909052124, 8.0064593909207542,
          -5418.6227918724479, 4936.5121902061548, -4936.5121902631513, -5418.6227918697338,
          -4936.5121902496971, -5418.6227918506915}},
        {{12, 2048, 2048, 2048}, {1, 1, 1},
         {3.5922263907567966, -8.0064593909485848, -8.006459390930492, -8.0064593909574002,
          -5418.6227918154576, 4936.5121902918909, 4936.5121902957143, -5418.6227918396722,
          4936.5121902972611, -5418.6227918193134}}
    };
    static const double max_abs_terms[10] = {
        3.837488112615469, 67.538650770347778, 67.538650770375166, 67.538650770375166,
        20733.540174827616, 18470.367450073287, 18470.367450069415,
        20733.540174862488, 18470.367450072545, 20733.540174822766
    };
    int32_t status = AIM_ERR_PARSE;
    aim_native_mra_density *density = aim_h5_load_native_mra_density(path, 0, &status);
    if (!density || status != AIM_OK) {
        fprintf(stderr, "native MRA incident probe load failed: status=%d path=%s\n", status, path);
        aim_native_mra_density_destroy(density);
        return 1;
    }
    aim_native_mra_density_info info;
    aim_native_mra_incident_leaf_jet jets[AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES];
    const double origin[3] = {0.0, 0.0, 0.0};
    int32_t count = 0;
    if (aim_native_mra_density_get_info(density, &info) != AIM_OK || info.state_id != 0 ||
        info.basis_order != 8 || info.n_nodes != 713 || info.n_coeff_nodes != 624 ||
        info.mra_threshold != 1.0e-6 || info.cell_bohr[0] != -50.0 || info.cell_bohr[1] != 50.0 ||
        info.cell_bohr[2] != -50.0 || info.cell_bohr[3] != 50.0 ||
        info.cell_bohr[4] != -50.0 || info.cell_bohr[5] != 50.0 ||
        aim_native_mra_density_incident_leaf_jets(
            density, origin, 2, AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES, jets, &count) != AIM_OK || count != 8) {
        fprintf(stderr, "native MRA archive metadata or origin incident count mismatch: count=%d\n", count);
        aim_native_mra_density_destroy(density);
        return 1;
    }
    for (size_t i = 0u; i < 6u; ++i) {
        if (info.boundary_condition_codes[i] != 2) {
            fprintf(stderr, "native MRA He archive boundary code mismatch at face %zu\n", i);
            aim_native_mra_density_destroy(density);
            return 1;
        }
    }
    double rho_min = DBL_MAX;
    double rho_max = -DBL_MAX;
    double grad_min[3] = {DBL_MAX, DBL_MAX, DBL_MAX};
    double grad_max[3] = {-DBL_MAX, -DBL_MAX, -DBL_MAX};
    for (int32_t i = 0; i < count; ++i) {
        double actual[10] = {jets[i].rho, jets[i].grad[0], jets[i].grad[1], jets[i].grad[2],
                             jets[i].hess[0], jets[i].hess[1], jets[i].hess[2], jets[i].hess[4],
                             jets[i].hess[5], jets[i].hess[8]};
        if (memcmp(jets[i].key, expected[i].key, sizeof(jets[i].key)) != 0 ||
            memcmp(jets[i].side, expected[i].side, sizeof(jets[i].side)) != 0) {
            fprintf(stderr, "native MRA incident key or side differs from oracle row %d\n", i);
            aim_native_mra_density_destroy(density);
            return 1;
        }
        for (size_t j = 0u; j < 10u; ++j) {
            const double tol = 2048.0 * DBL_EPSILON * max_abs_terms[j] + 8.0 * DBL_MIN;
            if (!isfinite(actual[j]) || fabs(actual[j] - expected[i].jet[j]) > tol) {
                fprintf(stderr, "native MRA incident oracle mismatch row=%d component=%zu actual=%.17g "
                                "expected=%.17g tolerance=%.3e\n",
                        i, j, actual[j], expected[i].jet[j], tol);
                aim_native_mra_density_destroy(density);
                return 1;
            }
        }
        if (jets[i].rho < rho_min) rho_min = jets[i].rho;
        if (jets[i].rho > rho_max) rho_max = jets[i].rho;
        for (size_t d = 0u; d < 3u; ++d) {
            if (jets[i].grad[d] < grad_min[d]) grad_min[d] = jets[i].grad[d];
            if (jets[i].grad[d] > grad_max[d]) grad_max[d] = jets[i].grad[d];
        }
    }
    double selected_rho = 0.0;
    double selected_grad[3] = {0.0, 0.0, 0.0};
    double selected_hess[9] = {0.0};
    if (aim_native_mra_density_eval_point(density, origin, 2, &selected_rho, selected_grad, selected_hess) != AIM_OK ||
        !close_enough(selected_rho, expected[7].jet[0],
                      2048.0 * DBL_EPSILON * max_abs_terms[0] + 8.0 * DBL_MIN)) {
        fprintf(stderr, "native MRA ordinary evaluator did not select the expected positive-side origin leaf\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    for (size_t d = 0u; d < 3u; ++d) {
        if (!close_enough(selected_grad[d], expected[7].jet[d + 1u],
                          2048.0 * DBL_EPSILON * max_abs_terms[d + 1u] + 8.0 * DBL_MIN)) {
            fprintf(stderr, "native MRA ordinary origin gradient differs from positive-side oracle\n");
            aim_native_mra_density_destroy(density);
            return 1;
        }
    }
    const double selected_unique_hess[6] = {
        selected_hess[0], selected_hess[1], selected_hess[2],
        selected_hess[4], selected_hess[5], selected_hess[8]
    };
    for (size_t d = 0u; d < 6u; ++d) {
        const double tol = 2048.0 * DBL_EPSILON * max_abs_terms[d + 4u] + 8.0 * DBL_MIN;
        if (!close_enough(selected_unique_hess[d], expected[7].jet[d + 4u], tol)) {
            fprintf(stderr, "native MRA ordinary origin Hessian differs from positive-side oracle component=%zu\n", d);
            aim_native_mra_density_destroy(density);
            return 1;
        }
    }
    aim_native_mra_face_c2_report c2_report;
    const int32_t c2_rc = aim_native_mra_density_certify_c2(density, &c2_report);
    const uint64_t face_work_per_patch = (uint64_t)c2_report.basis_order *
                                         (uint64_t)c2_report.basis_order *
                                         (uint64_t)c2_report.basis_order;
    const uint64_t max_face_patches = face_work_per_patch == 0u ? 0u :
                                      AIM_NATIVE_MRA_C2_MAX_CUBIC_FACE_WORK / face_work_per_patch;
    const int expected_work_limit = c2_rc == AIM_ERR_RANGE && c2_report.certified == 0 &&
                                    c2_report.failure_code == AIM_NATIVE_MRA_C2_FAILURE_WORK_LIMIT &&
                                    face_work_per_patch != 0u &&
                                    (uint64_t)c2_report.n_face_patches == max_face_patches;
    const int expected_arithmetic_unavailable = c2_rc == AIM_ERR_UNSUPPORTED && c2_report.certified == 0 &&
                                                c2_report.failure_code == AIM_NATIVE_MRA_C2_FAILURE_ARITHMETIC &&
                                                c2_report.n_face_patches == 0;
    const char *c2_status = expected_work_limit ? "work_limit" :
                            (expected_arithmetic_unavailable ? "arithmetic_unavailable" :
                             (c2_report.certified ? "certified" : "incomplete"));
    printf("native MRA C2 coverage: status=%s rc=%d failure=%d visited_faces=%lld face_work=%llu/%d "
           "complete=%d; the six finite-cell exterior faces are excluded\n",
           c2_status, c2_rc, c2_report.failure_code,
           (long long)c2_report.n_face_patches,
           (unsigned long long)((uint64_t)c2_report.n_face_patches * face_work_per_patch),
           AIM_NATIVE_MRA_C2_MAX_CUBIC_FACE_WORK, c2_report.certified);
    for (int32_t component = 0; component < AIM_NATIVE_MRA_C2_COMPONENTS; ++component)
        report_native_mra_c2_worst_patch(&info, &c2_report, component, origin);
    if (!expected_work_limit && !expected_arithmetic_unavailable) {
        fprintf(stderr, "native He archive C2 diagnostic did not return an expected incomplete status: "
                        "rc=%d certified=%d failure=%d faces=%lld expected_faces=%llu\n",
                c2_rc, c2_report.certified, c2_report.failure_code, (long long)c2_report.n_face_patches,
                (unsigned long long)max_face_patches);
        aim_native_mra_density_destroy(density);
        return 1;
    }
    printf("native He archive C2 result: %s; no complete continuity certificate is available\n", c2_status);
    printf("native MRA incident diagnostic: state=%lld basis_order=%d nodes=%lld coefficient_nodes=%lld "
           "threshold=%.17g leaves=%d expected_input_sha256=f94c5cce488170905ac190646468ec8e01cd7f3aa8e84481a0366f34352f73f1 "
           "oracle_sha256=6fcaddc8cf054af395c17bacca6ac96524b5186b1d5e345563784a5056d27feb "
           "limits_sha256=4bf23e1a64cf6b752f763a5ab9e0a6534497d9b242967ad232634d0030017497\n",
           (long long)info.state_id, info.basis_order, (long long)info.n_nodes,
           (long long)info.n_coeff_nodes, info.mra_threshold, count);
    printf("native MRA C2 face diagnostic: rc=%d faces=%lld worst_x_gradient_ratio=%.17g "
           "residual=%.17g roundoff=%.17g absolute_tolerance=%.17g relative_tolerance=%.17g\n",
           c2_rc, (long long)c2_report.n_face_patches, c2_report.worst_ratio[1],
           c2_report.worst_residual_bound[1], c2_report.worst_roundoff_bound[1],
           c2_report.worst_absolute_tolerance[1], c2_report.worst_relative_tolerance[1]);
    printf("origin density spread=%.17g gradient spread=(%.17g,%.17g,%.17g); selected positive-side="
           "(%.17g,%.17g,%.17g)\n",
           rho_max - rho_min, grad_max[0] - grad_min[0], grad_max[1] - grad_min[1],
           grad_max[2] - grad_min[2], selected_grad[0], selected_grad[1], selected_grad[2]);
    printf("side convention: +1 lower face, -1 upper face, 0 interior; Hessian columns xx,xy,xz,yy,yz,zz\n");
    for (int32_t i = 0; i < count; ++i) {
        printf("leaf level=%lld tx=%lld ty=%lld tz=%lld side=(%d,%d,%d) rho=%.17g "
               "grad=(%.17g,%.17g,%.17g) hess=(%.17g,%.17g,%.17g,%.17g,%.17g,%.17g)\n",
               (long long)jets[i].key[0], (long long)jets[i].key[1], (long long)jets[i].key[2],
               (long long)jets[i].key[3], (int)jets[i].side[0], (int)jets[i].side[1], (int)jets[i].side[2],
               jets[i].rho, jets[i].grad[0], jets[i].grad[1], jets[i].grad[2], jets[i].hess[0],
               jets[i].hess[1], jets[i].hess[2], jets[i].hess[4], jets[i].hess[5], jets[i].hess[8]);
    }
    aim_native_mra_density_destroy(density);
    return 0;
}

static int run_native_mra_gx_face_probe(const char *path)
{
    static const int64_t expected_left[4] = {11, 1023, 1024, 1022};
    static const int64_t expected_right[4] = {11, 1024, 1024, 1022};
    static const int8_t expected_left_side[3] = {-1, 0, 0};
    static const int8_t expected_right_side[3] = {1, 0, 0};
    /* Exact dyadic face point (0, 25/1024, -75/1024) bohr. */
    const double xyz[3] = {0.0, 0x1.9p-6, -0x1.2cp-4};
    int32_t status = AIM_ERR_PARSE;
    aim_native_mra_density *density = aim_h5_load_native_mra_density(path, 0, &status);
    if (!density || status != AIM_OK) {
        fprintf(stderr, "native MRA gx-face probe load failed: status=%d path=%s\n", status, path);
        aim_native_mra_density_destroy(density);
        return 1;
    }

    aim_native_mra_density_info info;
    if (aim_native_mra_density_get_info(density, &info) != AIM_OK || info.state_id != 0 ||
        info.basis_order != 8 || info.n_nodes != 713 || info.n_coeff_nodes != 624 ||
        info.mra_threshold != 1.0e-6 || info.cell_bohr[0] != -50.0 || info.cell_bohr[1] != 50.0 ||
        info.cell_bohr[2] != -50.0 || info.cell_bohr[3] != 50.0 ||
        info.cell_bohr[4] != -50.0 || info.cell_bohr[5] != 50.0) {
        fprintf(stderr, "native MRA gx-face archive metadata mismatch\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    for (size_t i = 0u; i < 6u; ++i) {
        if (info.boundary_condition_codes[i] != 2) {
            fprintf(stderr, "native MRA gx-face boundary code mismatch at face %zu\n", i);
            aim_native_mra_density_destroy(density);
            return 1;
        }
    }

    aim_native_mra_incident_leaf_jet jets[AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES];
    int32_t count = 0;
    const int32_t rc = aim_native_mra_density_incident_leaf_jets(
        density, xyz, 2, AIM_NATIVE_MRA_MAX_INCIDENT_LEAVES, jets, &count);
    if (rc != AIM_OK || count != 2) {
        fprintf(stderr, "native MRA gx-face incident enumeration rc=%d count=%d expected=2\n", rc, count);
        aim_native_mra_density_destroy(density);
        return 1;
    }

    const aim_native_mra_incident_leaf_jet *left = NULL;
    const aim_native_mra_incident_leaf_jet *right = NULL;
    for (int32_t i = 0; i < count; ++i) {
        if (memcmp(jets[i].key, expected_left, sizeof(expected_left)) == 0) {
            if (left || memcmp(jets[i].side, expected_left_side, sizeof(expected_left_side)) != 0) {
                fprintf(stderr, "native MRA gx-face left key or side mismatch\n");
                aim_native_mra_density_destroy(density);
                return 1;
            }
            left = &jets[i];
        } else if (memcmp(jets[i].key, expected_right, sizeof(expected_right)) == 0) {
            if (right || memcmp(jets[i].side, expected_right_side, sizeof(expected_right_side)) != 0) {
                fprintf(stderr, "native MRA gx-face right key or side mismatch\n");
                aim_native_mra_density_destroy(density);
                return 1;
            }
            right = &jets[i];
        } else {
            fprintf(stderr, "native MRA gx-face returned an unexpected incident leaf\n");
            aim_native_mra_density_destroy(density);
            return 1;
        }
    }
    if (!left || !right) {
        fprintf(stderr, "native MRA gx-face did not return both expected leaves\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }

    double selected_rho = 0.0;
    double selected_grad[3] = {0.0, 0.0, 0.0};
    double selected_hess[9] = {0.0};
    if (aim_native_mra_density_eval_point(density, xyz, 2, &selected_rho, selected_grad, selected_hess) != AIM_OK ||
        selected_rho != right->rho || memcmp(selected_grad, right->grad, sizeof(selected_grad)) != 0 ||
        memcmp(selected_hess, right->hess, sizeof(selected_hess)) != 0) {
        fprintf(stderr, "native MRA ordinary positive-side evaluator differs from the exact-point right jet\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }

    printf("native MRA gx-face point bohr=(0,25/1024,-75/1024) state=%lld k=%d\n",
           (long long)info.state_id, info.basis_order);
    printf("incident_leaf=left key=(%lld,%lld,%lld,%lld) side=(%d,%d,%d) rho=%.17g "
           "grad=(%.17g,%.17g,%.17g) hess=(%.17g,%.17g,%.17g,%.17g,%.17g,%.17g)\n",
           (long long)left->key[0], (long long)left->key[1], (long long)left->key[2], (long long)left->key[3],
           (int)left->side[0], (int)left->side[1], (int)left->side[2], left->rho,
           left->grad[0], left->grad[1], left->grad[2], left->hess[0], left->hess[1], left->hess[2],
           left->hess[4], left->hess[5], left->hess[8]);
    printf("incident_leaf=right key=(%lld,%lld,%lld,%lld) side=(%d,%d,%d) rho=%.17g "
           "grad=(%.17g,%.17g,%.17g) hess=(%.17g,%.17g,%.17g,%.17g,%.17g,%.17g)\n",
           (long long)right->key[0], (long long)right->key[1], (long long)right->key[2], (long long)right->key[3],
           (int)right->side[0], (int)right->side[1], (int)right->side[2], right->rho,
           right->grad[0], right->grad[1], right->grad[2], right->hess[0], right->hess[1], right->hess[2],
           right->hess[4], right->hess[5], right->hess[8]);
    puts("ordinary_positive_side_matches_right=1; no finite differences or topology calculation performed");
    aim_native_mra_density_destroy(density);
    return 0;
}
#endif

static int run_valid_fixture(const char *path)
{
    if (!write_fixture(path, FIXTURE_VALID)) return 1;
    int32_t status = AIM_ERR_PARSE;
    aim_native_mra_density *density = aim_h5_load_native_mra_density(path, 0, &status);
    if (!density || status != AIM_OK) {
        fprintf(stderr, "native MRA valid fixture did not load: %d\n", status);
        aim_native_mra_density_destroy(density);
        return 1;
    }
    aim_native_mra_density_info info;
    if (aim_native_mra_density_get_info(density, &info) != AIM_OK || info.state_id != 0 ||
        info.basis_order != 3 || info.n_centers != 2 || info.n_nodes != 17 || info.n_coeff_nodes != 15 ||
        !close_enough(info.mra_threshold, 1.0e-6, 0.0) || info.native_orbitals_in_file != 0 ||
        info.native_orbital_count_in_file != 0 || info.pair_density_available != 0 ||
        info.integrals_available != 0 || info.bie_available != 0 || info.cell_bohr[0] != 0.0 ||
        info.cell_bohr[1] != 1.0 || info.cell_bohr[2] != 0.0 || info.cell_bohr[3] != 1.0 ||
        info.cell_bohr[4] != 0.0 || info.cell_bohr[5] != 1.0) {
        fprintf(stderr, "native MRA info mismatch\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    for (size_t i = 0u; i < 6u; ++i) if (info.boundary_condition_codes[i] != 2) {
        fprintf(stderr, "native MRA boundary metadata mismatch\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    const double probes[3][3] = {{0.31, 0.22, 0.47}, {0.25, 0.22, 0.47}, {0.5, 0.22, 0.47}};
    for (size_t i = 0u; i < 3u; ++i) if (!check_quadratic_value(density, probes[i])) {
        fprintf(stderr, "native MRA mixed-depth polynomial jet mismatch at probe %zu\n", i);
        aim_native_mra_density_destroy(density);
        return 1;
    }
#ifdef AIM_NATIVE_MRA_INTERNAL_TEST
    if (!run_smooth_incident_checks(density)) {
        aim_native_mra_density_destroy(density);
        return 1;
    }
#endif
    const double *xyz = probes[0];
    const double dx = xyz[0] - 0.5;
    const double dy = xyz[1] - 0.5;
    const double dz = xyz[2] - 0.5;
    const double expected_rho = 2.0 - 0.25 * (dx * dx + dy * dy + dz * dz);
    const double expected_grad[3] = {-0.5 * dx, -0.5 * dy, -0.5 * dz};
    const double expected_hess[9] = {-0.5, 0.0, 0.0, 0.0, -0.5, 0.0, 0.0, 0.0, -0.5};
    double rho = 0.0;
    double grad[3] = {0.0, 0.0, 0.0};
    double hess[9] = {0.0};
    if (aim_native_mra_density_eval_point(density, xyz, 2, &rho, grad, hess) != AIM_OK ||
        !close_enough(rho, expected_rho, 4.0e-13)) {
        fprintf(stderr, "native MRA polynomial value mismatch: %.17g expected %.17g\n", rho, expected_rho);
        aim_native_mra_density_destroy(density);
        return 1;
    }
    for (int i = 0; i < 3; ++i) if (!close_enough(grad[i], expected_grad[i], 2.0e-13)) {
        fprintf(stderr, "native MRA polynomial gradient mismatch on axis %d\n", i);
        aim_native_mra_density_destroy(density);
        return 1;
    }
    for (int i = 0; i < 9; ++i) if (!close_enough(hess[i], expected_hess[i], 3.0e-13)) {
        fprintf(stderr, "native MRA polynomial Hessian mismatch at element %d\n", i);
        aim_native_mra_density_destroy(density);
        return 1;
    }
    const double outside[3] = {-1.0e-6, 0.5, 0.5};
    if (aim_native_mra_density_eval_point(density, outside, 0, &rho, NULL, NULL) != AIM_ERR_RANGE) {
        fprintf(stderr, "native MRA accepted a point outside its cell\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    aim_density_source source;
    if (aim_native_mra_density_as_source(density, &source) != AIM_OK || source.n_centers != 2 ||
        source.eval(source.user, xyz, 2, NULL, &rho, grad, hess) != AIM_OK ||
        !close_enough(rho, expected_rho, 4.0e-13)) {
        fprintf(stderr, "native MRA source adapter failed\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, 1);
    if (!ctx) { aim_native_mra_density_destroy(density); return 1; }
    const aim_cp_search_options options = {1.0e-10, 0.3, 4, 0};
    aim_cp cps[8];
    aim_cp_search_report report;
    const double source_lo[3] = {info.cell_bohr[0], info.cell_bohr[2], info.cell_bohr[4]};
    const double source_hi[3] = {info.cell_bohr[1], info.cell_bohr[3], info.cell_bohr[5]};
    const int32_t cp_rc = aim_search_critical_points_bounded_source(
        ctx, &source, source_lo, source_hi, &options, 8, cps, &report);
    aim_ctx_destroy(ctx);
    aim_native_mra_density_destroy(density);
    if (cp_rc != AIM_OK || report.n_found != 1 || report.counts_nbrc[0] != 1 ||
        !close_enough(cps[0].xyz[0], 0.5, 1.0e-7) || !close_enough(cps[0].xyz[1], 0.5, 1.0e-7) ||
        !close_enough(cps[0].xyz[2], 0.5, 1.0e-7)) {
        fprintf(stderr, "native MRA bounded source search mismatch: rc=%d n=%d\n", cp_rc, report.n_found);
        return 1;
    }
#ifdef AIM_NATIVE_MRA_INTERNAL_TEST
    char cusp_path[1024];
    (void)snprintf(cusp_path, sizeof(cusp_path), "%s/test_h5_native_mra_piecewise_cusp.aimh5", AIM_BINARY_DIR);
    if (!run_piecewise_cusp_fixture(cusp_path)) {
        (void)remove(cusp_path);
        return 1;
    }
    (void)remove(cusp_path);
#endif
    status = AIM_OK;
    density = aim_h5_load_native_mra_density(path, 7, &status);
    if (density || status != AIM_ERR_UNSUPPORTED) {
        fprintf(stderr, "native MRA accepted an unrecorded state id\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    return 0;
}

static int run_rejection_fixture(const char *path, native_mra_fixture_kind kind, int32_t expected_status)
{
    if (!write_fixture(path, kind)) return 1;
    int32_t status = AIM_OK;
    aim_native_mra_density *density = aim_h5_load_native_mra_density(path, 0, &status);
    if (density || status != expected_status) {
        fprintf(stderr, "native MRA malformed fixture %d status=%d expected=%d\n", (int)kind, status,
                expected_status);
        aim_native_mra_density_destroy(density);
        return 1;
    }
    return 0;
}

#ifdef AIM_NATIVE_MRA_INTERNAL_TEST
static int run_c2_fixture(
    const char *path,
    native_mra_fixture_kind kind,
    const char *name,
    int32_t expected_status,
    int32_t expected_component,
    int64_t expected_face_patches)
{
    if (!write_fixture(path, kind)) {
        fprintf(stderr, "%s C2 fixture write failed\n", name);
        return 0;
    }
    int32_t status = AIM_ERR_PARSE;
    aim_native_mra_density *density = aim_h5_load_native_mra_density(path, 0, &status);
    if (!density || status != AIM_OK) {
        fprintf(stderr, "%s C2 fixture load failed: %d\n", name, status);
        aim_native_mra_density_destroy(density);
        return 0;
    }
    aim_native_mra_face_c2_report report;
    const int32_t rc = aim_native_mra_density_certify_c2(density, &report);
    if (kind == FIXTURE_VALID && rc == AIM_ERR_UNSUPPORTED &&
        report.failure_code == AIM_NATIVE_MRA_C2_FAILURE_ARITHMETIC && report.certified == 0 &&
        report.n_face_patches == 0) {
        printf("native MRA C2 arithmetic preflight unavailable: rc=%d failure=%d; interval fixtures skipped\n",
               rc, report.failure_code);
        aim_native_mra_density_destroy(density);
        return 2;
    }
    int ok = rc == expected_status && report.n_face_patches == expected_face_patches;
    if (expected_status == AIM_OK) {
        ok = ok && report.certified == 1 && report.failure_code == AIM_NATIVE_MRA_C2_FAILURE_NONE;
        for (int32_t component = 0; component < AIM_NATIVE_MRA_C2_COMPONENTS; ++component)
            if (report.worst_ratio[component] > 1.0) ok = 0;
    } else {
        ok = ok && report.certified == 0 && report.failure_code == AIM_NATIVE_MRA_C2_FAILURE_INTERFACE &&
             expected_component >= 0 && expected_component < AIM_NATIVE_MRA_C2_COMPONENTS &&
             report.worst_ratio[expected_component] > 1.0 && report.worst_axis[expected_component] == 0;
    }
    if (!ok) {
        fprintf(stderr, "%s C2 result rc=%d certified=%d failure=%d faces=%lld expected_rc=%d expected_faces=%lld\n",
                name, rc, report.certified, report.failure_code, (long long)report.n_face_patches,
                expected_status, (long long)expected_face_patches);
        if (expected_component >= 0 && expected_component < AIM_NATIVE_MRA_C2_COMPONENTS)
            fprintf(stderr, "%s component=%d ratio=%.17g residual=%.17g roundoff=%.17g abs_tol=%.17g "
                            "rel_tol=%.17g total_tol=%.17g\n",
                    name, expected_component, report.worst_ratio[expected_component],
                    report.worst_residual_bound[expected_component],
                    report.worst_roundoff_bound[expected_component],
                    report.worst_absolute_tolerance[expected_component],
                    report.worst_relative_tolerance[expected_component],
                    report.worst_total_tolerance[expected_component]);
        aim_native_mra_density_destroy(density);
        return 0;
    }
    if (kind == FIXTURE_ZERO_FIELD &&
        (report.density_reference_rms_lower != 0.0 || report.density_reference_rms_upper != 0.0)) {
        fprintf(stderr, "%s zero-field RMS reference is not exactly zero\n", name);
        aim_native_mra_density_destroy(density);
        return 0;
    }
    if (kind == FIXTURE_ZERO_FIELD) {
        for (int32_t component = 0; component < AIM_NATIVE_MRA_C2_COMPONENTS; ++component) {
            if (report.worst_residual_bound[component] != 0.0 ||
                report.worst_roundoff_bound[component] != 0.0 ||
                report.worst_total_tolerance[component] != 0.0 || report.worst_ratio[component] != 0.0) {
                fprintf(stderr, "%s exact-zero component %d has nonzero bound/tolerance/ratio\n", name, component);
                aim_native_mra_density_destroy(density);
                return 0;
            }
        }
    }
    if (kind == FIXTURE_TINY_LINEAR && !(report.density_reference_rms_lower > 0.0)) {
        fprintf(stderr, "%s tiny-derivative fixture lost its positive density scale\n", name);
        aim_native_mra_density_destroy(density);
        return 0;
    }
    printf("native MRA C2 fixture: %s rc=%d certified=%d faces=%lld rho_rms=[%.6e,%.6e] "
           "relative_tolerance=%.1e\n",
           name, rc, report.certified, (long long)report.n_face_patches,
           report.density_reference_rms_lower, report.density_reference_rms_upper, report.relative_tolerance);
    aim_native_mra_density_destroy(density);
    return 1;
}

static int run_c2_fixture_controls(const char *path)
{
    static const struct {
        native_mra_fixture_kind kind;
        const char *name;
        int32_t expected_status;
        int32_t expected_component;
        int64_t expected_faces;
    } cases[] = {
        {FIXTURE_VALID, "smooth mixed-depth", AIM_OK, -1, 33},
        /* Refine the level-2 corner: 12 internal + 9 same-level hanging + 3 coarse-neighbor patches. */
        {FIXTURE_DEEP_SMOOTH, "two-level hanging subfaces", AIM_OK, -1, 57},
        {FIXTURE_CANCELLATION_SMOOTH, "large modal cancellation", AIM_OK, -1, 57},
        {FIXTURE_TINY_LINEAR, "tiny derivative", AIM_OK, -1, 33},
        {FIXTURE_ZERO_FIELD, "exact zero field", AIM_OK, -1, 33},
        {FIXTURE_CUSP, "gradient cusp", AIM_ERR_CONVERGE, 1, 33},
        {FIXTURE_VALUE_JUMP, "value mismatch", AIM_ERR_CONVERGE, 0, 33},
        {FIXTURE_GRADIENT_JUMP, "first derivative mismatch", AIM_ERR_CONVERGE, 1, 33},
        {FIXTURE_HESSIAN_JUMP, "second derivative mismatch", AIM_ERR_CONVERGE, 4, 33}
    };
    const int first = run_c2_fixture(path, cases[0].kind, cases[0].name, cases[0].expected_status,
                                     cases[0].expected_component, cases[0].expected_faces);
    if (first == 2) {
        (void)remove(path);
        return 1;
    }
    if (first != 1) return 0;
    (void)remove(path);
    for (size_t i = 1u; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        if (!run_c2_fixture(path, cases[i].kind, cases[i].name, cases[i].expected_status,
                            cases[i].expected_component, cases[i].expected_faces)) return 0;
        (void)remove(path);
    }
    return 1;
}
#endif

static int run_writer_artifact_probe(const char *path)
{
    int32_t status = AIM_ERR_PARSE;
    aim_native_mra_density *density = aim_h5_load_native_mra_density(path, 7, &status);
    if (!density || status != AIM_OK) {
        fprintf(stderr, "native MRA writer artifact did not load: status=%d path=%s\n", status, path);
        aim_native_mra_density_destroy(density);
        return 1;
    }

    aim_native_mra_density_info info;
    if (aim_native_mra_density_get_info(density, &info) != AIM_OK || info.state_id != 7 ||
        info.basis_order != 4 || info.n_centers <= 0 || info.n_nodes <= 0 || info.n_coeff_nodes <= 0 ||
        !close_enough(info.mra_threshold, 1.0e-12, 1.0e-24) || info.native_orbitals_in_file != 0 ||
        info.native_orbital_count_in_file != 0 || info.pair_density_available != 0 ||
        info.integrals_available != 0 || info.bie_available != 0) {
        fprintf(stderr, "native MRA writer artifact metadata mismatch\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    for (size_t d = 0u; d < 3u; ++d) {
        if (info.cell_bohr[2u * d] != -1.0 || info.cell_bohr[2u * d + 1u] != 1.0 ||
            info.boundary_condition_codes[2u * d] != 2 || info.boundary_condition_codes[2u * d + 1u] != 2) {
            fprintf(stderr, "native MRA writer artifact cell or BC metadata mismatch\n");
            aim_native_mra_density_destroy(density);
            return 1;
        }
    }

    aim_density_source source;
    if (aim_native_mra_density_as_source(density, &source) != AIM_OK || !source.eval ||
        source.n_scratch != 0 || source.n_centers != info.n_centers || !source.center_xyz) {
        fprintf(stderr, "native MRA writer artifact source adapter mismatch\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    const double probes[2][3] = {{0.25, -0.5, 0.75}, {-0.75, 0.25, -0.5}};
    const double expected_rho[2] = {2.903515625, 1.37578125};
    const double expected_grad[2][3] = {{0.2625, -0.5375, 0.796875}, {0.0875, -0.54375, 0.71875}};
    const double expected_hess[9] = {0.25, 0.1, 0.0, 0.1, 0.125, 0.0, 0.0, 0.0, 0.0625};
    double rho_values[2] = {0.0, 0.0};
    for (size_t p = 0u; p < 2u; ++p) {
        double grad[3] = {0.0, 0.0, 0.0};
        double hess[9] = {0.0};
        if (source.eval(source.user, probes[p], 2, NULL, &rho_values[p], grad, hess) != AIM_OK ||
            !close_enough(rho_values[p], expected_rho[p], 1.0e-10)) {
            fprintf(stderr, "native MRA writer artifact density mismatch at probe %zu\n", p);
            aim_native_mra_density_destroy(density);
            return 1;
        }
        for (size_t d = 0u; d < 3u; ++d) {
            if (!close_enough(grad[d], expected_grad[p][d], 1.0e-10)) {
                fprintf(stderr, "native MRA writer artifact gradient mismatch at probe %zu\n", p);
                aim_native_mra_density_destroy(density);
                return 1;
            }
        }
        for (size_t d = 0u; d < 9u; ++d) {
            if (!close_enough(hess[d], expected_hess[d], 1.0e-10)) {
                fprintf(stderr, "native MRA writer artifact Hessian mismatch at probe %zu\n", p);
                aim_native_mra_density_destroy(density);
                return 1;
            }
        }
    }

    double rho = 0.0;
    const double upper_corner[3] = {1.0, 1.0, 1.0};
    if (source.eval(source.user, upper_corner, 0, NULL, &rho, NULL, NULL) != AIM_OK) {
        fprintf(stderr, "native MRA writer artifact rejected the closed cell boundary\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    const double outside[3] = {1.0001, 0.0, 0.0};
    if (source.eval(source.user, outside, 0, NULL, &rho, NULL, NULL) != AIM_ERR_RANGE) {
        fprintf(stderr, "native MRA writer artifact accepted a point outside its closed cell\n");
        aim_native_mra_density_destroy(density);
        return 1;
    }
    printf("native MRA writer probe passed: path=%s state_id=7 basis_order=4 nodes=%lld coefficient_nodes=%lld "
           "rho_a=%.12g rho_b=%.12g\n",
           path, (long long)info.n_nodes, (long long)info.n_coeff_nodes, rho_values[0], rho_values[1]);
    aim_native_mra_density_destroy(density);
    return 0;
}

int main(int argc, char **argv)
{
#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif
    if (argc == 3 && strcmp(argv[1], "--writer-probe") == 0)
        return run_writer_artifact_probe(argv[2]);
#ifdef AIM_NATIVE_MRA_INTERNAL_TEST
    if (argc == 3 && strcmp(argv[1], "--incident-origin") == 0)
        return run_native_mra_incident_probe(argv[2]);
    if (argc == 3 && strcmp(argv[1], "--incident-gx-face") == 0)
        return run_native_mra_gx_face_probe(argv[2]);
#endif
    if (argc != 1) {
        fprintf(stderr, "usage: %s [--writer-probe ARTIFACT.aimh5]", argv[0]);
#ifdef AIM_NATIVE_MRA_INTERNAL_TEST
        fprintf(stderr, " [--incident-origin NATIVE.aimh5]");
        fprintf(stderr, " [--incident-gx-face NATIVE.aimh5]");
#endif
        fputc('\n', stderr);
        return 2;
    }
    char path[1024];
    const struct {
        native_mra_fixture_kind kind;
        const char *tag;
        int32_t expected_status;
    } failures[] = {
        {FIXTURE_DUPLICATE_KEY, "duplicate", AIM_ERR_PARSE},
        {FIXTURE_DUPLICATE_COEFF_MAP, "duplicate-map", AIM_ERR_PARSE},
        {FIXTURE_EMPTY_LEAF, "empty-leaf", AIM_ERR_PARSE},
        {FIXTURE_MISSING_CHILD, "missing-child", AIM_ERR_PARSE},
        {FIXTURE_BAD_COEFF_MAP, "bad-map", AIM_ERR_PARSE},
        {FIXTURE_NONFINITE_COEFF, "nonfinite", AIM_ERR_PARSE},
        {FIXTURE_WRONG_KEY_TYPE, "wrong-type", AIM_ERR_PARSE},
        {FIXTURE_DENSITY_UNAVAILABLE, "unavailable", AIM_ERR_UNSUPPORTED},
        {FIXTURE_CONTRADICTORY_PAIR_STATUS, "pair-status", AIM_ERR_UNSUPPORTED},
        {FIXTURE_UNSUPPORTED_VERSION, "version", AIM_ERR_UNSUPPORTED},
        {FIXTURE_UNSUPPORTED_BOUNDARY, "boundary", AIM_ERR_UNSUPPORTED}
    };
    (void)snprintf(path, sizeof(path), "%s/test_h5_native_mra_valid.aimh5", AIM_BINARY_DIR);
    if (run_valid_fixture(path) != 0) { (void)remove(path); return 1; }
    (void)remove(path);
#ifdef AIM_NATIVE_MRA_INTERNAL_TEST
    (void)snprintf(path, sizeof(path), "%s/test_h5_native_mra_c2.aimh5", AIM_BINARY_DIR);
    if (!run_c2_fixture_controls(path)) { (void)remove(path); return 1; }
    (void)remove(path);
#endif
    for (size_t i = 0u; i < sizeof(failures) / sizeof(failures[0]); ++i) {
        (void)snprintf(path, sizeof(path), "%s/test_h5_native_mra_%s.aimh5", AIM_BINARY_DIR, failures[i].tag);
        if (run_rejection_fixture(path, failures[i].kind, failures[i].expected_status) != 0) {
            (void)remove(path);
            return 1;
        }
        (void)remove(path);
    }
    return 0;
}

#else

int main(int argc, char **argv)
{
    (void)argv;
    if (argc != 1) {
        fprintf(stderr, "native MRA writer artifact probe requires an HDF5-enabled build\n");
        return 2;
    }
    int32_t status = AIM_OK;
    aim_native_mra_density *density = aim_h5_load_native_mra_density("native-mra-unavailable.aimh5", 0, &status);
    if (density || status != AIM_ERR_UNSUPPORTED) {
        aim_native_mra_density_destroy(density);
        return 1;
    }
    status = AIM_OK;
    density = aim_h5_load_native_mra_density(NULL, 0, &status);
    if (density || status != AIM_ERR_ARG) {
        aim_native_mra_density_destroy(density);
        return 1;
    }
    return 0;
}

#endif
