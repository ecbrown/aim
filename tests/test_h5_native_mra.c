/*
 * test_h5_native_mra.c — Independent native-MRA density reader fixtures
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef AIM_HAVE_HDF5
#include <hdf5.h>

typedef enum native_mra_fixture_kind {
    FIXTURE_VALID = 0,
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
        int64_t keys[17u * 4u] = {0};
        uint8_t flags[17u * 2u] = {0u};
        int64_t map[16] = {0};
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
        } else if (kind == FIXTURE_VALID || kind == FIXTURE_DUPLICATE_COEFF_MAP) {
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
        double coefficients[16u * 27u] = {0.0};
        if (kind == FIXTURE_VALID) {
            const double alpha = 0.25;
            for (size_t row = 0u; row < n_coeff; ++row) {
                const size_t node = (size_t)map[row];
                double *co = coefficients + row * 27u;
                fill_quadratic_coefficients(co, keys + 4u * node, alpha);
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
    if (argc != 1) {
        fprintf(stderr, "usage: %s [--writer-probe ARTIFACT.aimh5]\n", argv[0]);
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
