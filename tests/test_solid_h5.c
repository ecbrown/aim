/*
 * test_solid_h5.c — Bidirectional Solid-State Open-Standard HDF5 Tests:
 *                   ES-HDF (ESHDF v2.1.0), QE QEH5 (charge-density.hdf5 + XML), TREXIO HDF5,
 *                   and 3-torus periodic AIM topology/basin verification.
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
#  include <hdf5.h>

static int set_eshdf_spin_counts(const char *path, const int32_t counts[2])
{
    hid_t f = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    if (f < 0) return 0;
    const char *field = "electrons/number_of_electrons";
    int ok = H5Lexists(f, field, H5P_DEFAULT) == 0 || H5Ldelete(f, field, H5P_DEFAULT) >= 0;
    if (ok && counts) {
        hsize_t n = 2;
        hid_t space = H5Screate_simple(1, &n, NULL);
        hid_t d = space < 0 ? -1 : H5Dcreate2(f, field, H5T_STD_I32LE, space,
                                              H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, counts) >= 0;
        if (d >= 0) H5Dclose(d);
        if (space >= 0) H5Sclose(space);
    }
    H5Fclose(f);
    return ok;
}

static int set_periodic_reference_count(const char *path, double count, int32_t reported)
{
    hid_t f = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t n = f >= 0 ? H5Dopen2(f, "periodic/nelec", H5P_DEFAULT) : -1;
    hid_t r = f >= 0 ? H5Dopen2(f, "periodic/nelec_source_reported", H5P_DEFAULT) : -1;
    int ok = n >= 0 && r >= 0 && H5Dwrite(n, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &count) >= 0 &&
             H5Dwrite(r, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &reported) >= 0;
    if (n >= 0) H5Dclose(n);
    if (r >= 0) H5Dclose(r);
    if (f >= 0) H5Fclose(f);
    return ok;
}

static int write_f64_array(hid_t group, const char *name, size_t n, const double *values)
{
    if (H5Lexists(group, name, H5P_DEFAULT) > 0) (void)H5Ldelete(group, name, H5P_DEFAULT);
    hsize_t dims[1] = {(hsize_t)n};
    hid_t space = H5Screate_simple(1, dims, NULL);
    hid_t dset = space >= 0 ? H5Dcreate2(group, name, H5T_IEEE_F64LE, space,
                                         H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = dset >= 0 && H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                                    H5P_DEFAULT, values) >= 0;
    if (dset >= 0) H5Dclose(dset);
    if (space >= 0) H5Sclose(space);
    return ok;
}

static int write_fixed_string_scalar(hid_t group, const char *name, const char *value)
{
    if (H5Lexists(group, name, H5P_DEFAULT) > 0) (void)H5Ldelete(group, name, H5P_DEFAULT);
    char value_buf[64] = {0};
    (void)snprintf(value_buf, sizeof(value_buf), "%s", value ? value : "");
    hid_t type = H5Tcopy(H5T_C_S1);
    hid_t space = H5Screate(H5S_SCALAR);
    int ok = type >= 0 && space >= 0 && H5Tset_size(type, 64u) >= 0 &&
             H5Tset_strpad(type, H5T_STR_NULLTERM) >= 0;
    hid_t dset = ok ? H5Dcreate2(group, name, type, space, H5P_DEFAULT, H5P_DEFAULT,
                                 H5P_DEFAULT) : -1;
    ok = dset >= 0 && H5Dwrite(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, value_buf) >= 0;
    if (dset >= 0) H5Dclose(dset);
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    return ok;
}

static int write_i32_scalar(hid_t group, const char *name, int32_t value)
{
    if (H5Lexists(group, name, H5P_DEFAULT) > 0) (void)H5Ldelete(group, name, H5P_DEFAULT);
    hid_t space = H5Screate(H5S_SCALAR);
    hid_t dset = space >= 0 ? H5Dcreate2(group, name, H5T_STD_I32LE, space,
                                         H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    int ok = dset >= 0 && H5Dwrite(dset, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL,
                                    H5P_DEFAULT, &value) >= 0;
    if (dset >= 0) H5Dclose(dset);
    if (space >= 0) H5Sclose(space);
    return ok;
}

static int set_pseudo_charge_metadata(
    const char *path, size_t n_species, const double *valence_charges, int paw_core_restored)
{
    if (!path || !valence_charges || n_species == 0 || n_species > 2) return 0;
    hid_t file = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t fields = (file >= 0 && H5Lexists(file, "fields", H5P_DEFAULT) > 0)
        ? H5Gopen2(file, "fields", H5P_DEFAULT)
        : (file >= 0 ? H5Gcreate2(file, "fields", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1);
    hid_t geometry = file >= 0 ? H5Gopen2(file, "geometry", H5P_DEFAULT) : -1;
    hid_t basis = (file >= 0 && H5Lexists(file, "basis", H5P_DEFAULT) > 0)
        ? H5Gopen2(file, "basis", H5P_DEFAULT)
        : (file >= 0 ? H5Gcreate2(file, "basis", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1);
    hid_t metadata = (file >= 0 && H5Lexists(file, "metadata", H5P_DEFAULT) > 0)
        ? H5Gopen2(file, "metadata", H5P_DEFAULT)
        : (file >= 0 ? H5Gcreate2(file, "metadata", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1);
    hid_t species = (basis >= 0 && H5Lexists(basis, "upf_species", H5P_DEFAULT) > 0)
        ? H5Gopen2(basis, "upf_species", H5P_DEFAULT)
        : (basis >= 0 ? H5Gcreate2(basis, "upf_species", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1);
    const double atomic_numbers[2] = {1.0, 1.0};
    char symbols[2][16] = {{0}};
    (void)snprintf(symbols[0], sizeof(symbols[0]), "H");
    if (n_species > 1) (void)snprintf(symbols[1], sizeof(symbols[1]), "H");
    int ok = fields >= 0 && geometry >= 0 && species >= 0 &&
             write_fixed_string_scalar(fields, "field_kind", "pseudo") &&
             metadata >= 0 && write_i32_scalar(metadata, "paw_core_restoration", paw_core_restored ? 1 : 0) &&
             write_f64_array(geometry, "atomic_numbers", 2u, atomic_numbers) &&
             write_f64_array(species, "valence_charges", n_species, valence_charges);
    if (ok) {
        if (H5Lexists(species, "species_symbols", H5P_DEFAULT) > 0)
            (void)H5Ldelete(species, "species_symbols", H5P_DEFAULT);
        hsize_t dims[1] = {(hsize_t)n_species};
        hid_t type = H5Tcopy(H5T_C_S1);
        hid_t space = H5Screate_simple(1, dims, NULL);
        if (type >= 0) {
            (void)H5Tset_size(type, 16u);
            (void)H5Tset_strpad(type, H5T_STR_NULLTERM);
        }
        hid_t dset = type >= 0 && space >= 0
            ? H5Dcreate2(species, "species_symbols", type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT)
            : -1;
        ok = dset >= 0 && H5Dwrite(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, symbols) >= 0;
        if (dset >= 0) H5Dclose(dset);
        if (space >= 0) H5Sclose(space);
        if (type >= 0) H5Tclose(type);
    }
    if (species >= 0) H5Gclose(species);
    if (basis >= 0) H5Gclose(basis);
    if (geometry >= 0) H5Gclose(geometry);
    if (fields >= 0) H5Gclose(fields);
    if (metadata >= 0) H5Gclose(metadata);
    if (file >= 0) H5Fclose(file);
    return ok;
}

static int read_i32_scalar(hid_t group, const char *name, int32_t *value)
{
    hid_t d = H5Dopen2(group, name, H5P_DEFAULT);
    int ok = d >= 0 && H5Dread(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, value) >= 0;
    if (d >= 0) H5Dclose(d);
    return ok;
}

static int read_i64_scalar(hid_t group, const char *name, int64_t *value)
{
    hid_t d = H5Dopen2(group, name, H5P_DEFAULT);
    int ok = d >= 0 && H5Dread(d, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, value) >= 0;
    if (d >= 0) H5Dclose(d);
    return ok;
}

static int read_f64_scalar(hid_t group, const char *name, double *value)
{
    hid_t d = H5Dopen2(group, name, H5P_DEFAULT);
    int ok = d >= 0 && H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, value) >= 0;
    if (d >= 0) H5Dclose(d);
    return ok;
}

static int read_string_scalar(hid_t group, const char *name, char *value, size_t cap)
{
    hid_t d = H5Dopen2(group, name, H5P_DEFAULT);
    hid_t type = H5Tcopy(H5T_C_S1);
    int ok = d >= 0 && type >= 0 && H5Tset_size(type, cap) >= 0 &&
             H5Dread(d, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, value) >= 0;
    if (ok) value[cap - 1u] = '\0';
    if (type >= 0) H5Tclose(type);
    if (d >= 0) H5Dclose(d);
    return ok;
}

/* cos(u) + cos(v) + cos(w) has eight stationary points per cell. Its
 * positive background leaves the topology unchanged. The periodic cubic
 * spline preserves the stationary coordinates by reflection symmetry. */
static double periodic_torus_distance(const double cell[9], const double a[3], const double b[3])
{
    double best = HUGE_VAL;
    for (int n0 = -1; n0 <= 1; ++n0) {
        for (int n1 = -1; n1 <= 1; ++n1) {
            for (int n2 = -1; n2 <= 1; ++n2) {
                double d[3];
                for (int j = 0; j < 3; ++j) {
                    d[j] = a[j] - b[j] - (double)n0 * cell[j] -
                           (double)n1 * cell[3 + j] - (double)n2 * cell[6 + j];
                }
                best = fmin(best, hypot(hypot(d[0], d[1]), d[2]));
            }
        }
    }
    return best;
}

static int test_periodic_cosines(const char *path, const double cell[9])
{
    enum { N = 16 };
    double samples[N * N * N];
    const double angle = 2.0 * acos(-1.0) / N;
    for (int x = 0; x < N; ++x)
        for (int y = 0; y < N; ++y)
            for (int z = 0; z < N; ++z)
                samples[(x * N + y) * N + z] = 4.0 + cos(angle*x) + cos(angle*y) + cos(angle*z);
    hid_t f = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t d = f >= 0 ? H5Dopen2(f, "periodic/rho_grid", H5P_DEFAULT) : -1;
    int ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, samples) >= 0;
    if (d >= 0) H5Dclose(d);
    if (f >= 0) H5Fclose(f);
    ok = ok && set_periodic_reference_count(path, 4.0 * cell[0] * cell[4] * cell[8], 1);
    int32_t n = 0, basins = 0, bie = 0;
    aim_cp_search_report rep;
    aim_cp cp[8];
    aim_atom_result atom;
    if (!ok || aim_h5_run_project(NULL, path, AIM_H5_BIE_OFF, 0, &n, &basins) != AIM_ERR_CONVERGE ||
        n != 8 || basins != 1 || aim_h5_read_topology(path, &n, 8, cp, &rep) != AIM_OK ||
        rep.status_flags != 0 || rep.euler != 0 || rep.counts_nbrc[0] != 1 || rep.counts_nbrc[1] != 3 ||
        rep.counts_nbrc[2] != 3 || rep.counts_nbrc[3] != 1 ||
        aim_h5_read_basins(path, &basins, &bie, 1, &atom, NULL) != AIM_OK ||
        fabs(atom.N - 4.0 * cell[0] * cell[4] * cell[8]) > 1e-9 ||
        fabs(atom.nuclear_charge - 2.0) > 1e-12) return 0;
    for (int i = 0; i < 8; ++i) {
        for (int j = i + 1; j < 8; ++j) {
            if (cp[i].type == cp[j].type && cp[i].rank == cp[j].rank &&
                cp[i].signature == cp[j].signature &&
                periodic_torus_distance(cell, cp[i].xyz, cp[j].xyz) < 1e-3) return 0;
        }
    }
    hid_t file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    hid_t periodic = file >= 0 ? H5Gopen2(file, "aim/basins/periodic", H5P_DEFAULT) : -1;
    int32_t native_reported = 0, topology_consistent = 0, exhaustive = 1;
    int32_t quadrature_ok = 0, rescaled = 1;
    int64_t unresolved = -1;
    double closure = NAN;
    int periodic_report_ok = periodic >= 0 &&
        read_i32_scalar(periodic, "independent_native_count_available", &native_reported) &&
        read_i32_scalar(periodic, "topology_count_consistency_ok", &topology_consistent) &&
        read_i32_scalar(periodic, "topology_search_exhaustive", &exhaustive) &&
        read_i32_scalar(periodic, "quadrature_converged", &quadrature_ok) &&
        read_i32_scalar(periodic, "population_rescaling_applied", &rescaled) &&
        read_i64_scalar(periodic, "n_unresolved", &unresolved) &&
        read_f64_scalar(periodic, "raw_closure_residual_electrons", &closure);
    if (periodic >= 0) H5Gclose(periodic);
    if (file >= 0) H5Fclose(file);
    if (!periodic_report_ok || !native_reported || !topology_consistent || exhaustive ||
        !quadrature_ok || unresolved != 0 ||
        rescaled != 0 || fabs(closure) > 1e-9) return 0;
    for (int i = 0; i < 8; ++i) {
        double rho = 0.0, grad[3];
        if (!cp[i].local_test_passed || cp[i].krawczyk_radius < 0.0 ||
            aim_h5_eval_periodic_density(path, 1, cp[i].xyz, 1, &rho, grad, NULL) != AIM_OK ||
            fabs(cp[i].rho-rho) > 1e-12 || hypot(hypot(grad[0], grad[1]), grad[2]) > 1e-9)
            return 0;
    }
    return 1;
}

static int test_periodic_degenerate(const char *path, const double cell[9])
{
    enum { N = 16 };
    double samples[N * N * N];
    const double angle = 2.0 * acos(-1.0) / N;
    /* Seed an older, internally consistent basin/BIE result so the zero-
     * attractor rerun below proves stale partition data is removed. */
    int32_t old_n_basins = 0, old_has_bie = 0;
    aim_atom_result old_atom;
    if (aim_h5_read_basins(path, &old_n_basins, &old_has_bie, 1, &old_atom, NULL) != AIM_OK ||
        old_n_basins != 1 || aim_h5_write_basins(path, 1, &old_atom, NULL, 1) != AIM_OK) return 0;
    const double old_e_intra[1] = {0.5};
    aim_h5_bie_data old_bie;
    memset(&old_bie, 0, sizeof(old_bie));
    old_bie.n_atoms = 1;
    old_bie.e_intra = old_e_intra;
    if (aim_h5_write_bie(path, &old_bie) != AIM_OK) return 0;

    for (int x = 0; x < N; ++x)
        for (int y = 0; y < N; ++y)
            for (int z = 0; z < N; ++z)
                samples[(x * N + y) * N + z] = 4.0 + cos(angle * x);
    hid_t f = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t d = f >= 0 ? H5Dopen2(f, "periodic/rho_grid", H5P_DEFAULT) : -1;
    int ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, samples) >= 0;
    if (d >= 0) H5Dclose(d);
    if (f >= 0) H5Fclose(f);
    ok = ok && set_periodic_reference_count(path, 4.0 * cell[0] * cell[4] * cell[8], 1);
    int32_t n = -1, basins = -1, n_degenerate = 0, status_flags = 0;
    aim_cp_search_report rep;
    if (!ok || aim_h5_run_project(NULL, path, AIM_H5_BIE_OFF, 0, &n, &basins) != AIM_ERR_CONVERGE ||
        n != 0 || basins != 0 || aim_h5_read_topology(path, &n, 0, NULL, &rep) != AIM_OK ||
        rep.n_degenerate <= 0 || (rep.status_flags & AIM_CPS_DEGENERATE_POINTS) == 0 || rep.euler != 0)
        return 0;
    int32_t cleared_basins = -1, cleared_bie = -1, bie_rows = -1, bie_cols = -1;
    if (aim_h5_read_basins(path, &cleared_basins, &cleared_bie, 0, NULL, NULL) != AIM_ERR_UNSUPPORTED ||
        cleared_basins != 0 || cleared_bie != 0 ||
        aim_h5_read_bie_matrix(path, "e_intra", &bie_rows, &bie_cols, 0, NULL) != AIM_ERR_UNSUPPORTED)
        return 0;
    hid_t file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    hid_t aim = file >= 0 ? H5Gopen2(file, "aim", H5P_DEFAULT) : -1;
    hid_t topology = file >= 0 ? H5Gopen2(file, "aim/topology", H5P_DEFAULT) : -1;
    int report_ok = topology >= 0 && read_i32_scalar(topology, "n_degenerate", &n_degenerate) &&
                    read_i32_scalar(topology, "status_flags", &status_flags);
    int32_t has_topology = 0, has_basins = -1, has_bie_flag = -1;
    char status[96] = {0};
    int invalidation_ok = aim >= 0 &&
        read_i32_scalar(aim, "has_topology", &has_topology) &&
        read_i32_scalar(aim, "has_basins", &has_basins) &&
        read_i32_scalar(aim, "has_bie", &has_bie_flag) &&
        read_string_scalar(aim, "status", status, sizeof(status)) &&
        has_topology == 1 && has_basins == 0 && has_bie_flag == 0 &&
        H5Lexists(aim, "basins", H5P_DEFAULT) == 0 &&
        H5Lexists(aim, "bie", H5P_DEFAULT) == 0 &&
        strcmp(status, "completed_with_warning") == 0;
    hid_t coord_dset = topology >= 0
        ? H5Dopen2(topology, "degenerate_critical_points_xyz_bohr", H5P_DEFAULT) : -1;
    hid_t rank_dset = topology >= 0
        ? H5Dopen2(topology, "degenerate_critical_points_rank", H5P_DEFAULT) : -1;
    hid_t coord_space = coord_dset >= 0 ? H5Dget_space(coord_dset) : -1;
    hid_t rank_space = rank_dset >= 0 ? H5Dget_space(rank_dset) : -1;
    hsize_t coord_dims[2] = {0, 0}, rank_dims[1] = {0};
    double coords[256 * 3];
    int32_t ranks[256];
    int candidates_ok = n_degenerate > 0 && n_degenerate <= 256 && coord_space >= 0 && rank_space >= 0 &&
        H5Sget_simple_extent_ndims(coord_space) == 2 &&
        H5Sget_simple_extent_dims(coord_space, coord_dims, NULL) == 2 &&
        coord_dims[0] == (hsize_t)n_degenerate && coord_dims[1] == 3 &&
        H5Sget_simple_extent_ndims(rank_space) == 1 &&
        H5Sget_simple_extent_dims(rank_space, rank_dims, NULL) == 1 &&
        rank_dims[0] == (hsize_t)n_degenerate &&
        H5Dread(coord_dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, coords) >= 0 &&
        H5Dread(rank_dset, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, ranks) >= 0;
    for (int32_t k = 0; candidates_ok && k < n_degenerate; ++k)
        if (ranks[k] >= 3 || !isfinite(coords[3 * k]) || !isfinite(coords[3 * k + 1]) ||
            !isfinite(coords[3 * k + 2])) candidates_ok = 0;
    if (coord_space >= 0) H5Sclose(coord_space);
    if (rank_space >= 0) H5Sclose(rank_space);
    if (coord_dset >= 0) H5Dclose(coord_dset);
    if (rank_dset >= 0) H5Dclose(rank_dset);
    if (topology >= 0) H5Gclose(topology);
    if (aim >= 0) H5Gclose(aim);
    if (file >= 0) H5Fclose(file);
    return report_ok && invalidation_ok && candidates_ok && n_degenerate > 0 &&
           (status_flags & AIM_CPS_DEGENERATE_POINTS) != 0;
}

static int test_periodic_pseudo_charges(
    const char *path, const double cell[9], int ambiguous, int paw_core_restored)
{
    enum { N = 16 };
    double samples[N * N * N];
    const double angle = 2.0 * acos(-1.0) / N;
    for (int x = 0; x < N; ++x)
        for (int y = 0; y < N; ++y)
            for (int z = 0; z < N; ++z)
                samples[(x * N + y) * N + z] = 4.0 + cos(angle*x) + cos(angle*y) + cos(angle*z);
    hid_t file = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t dset = file >= 0 ? H5Dopen2(file, "periodic/rho_grid", H5P_DEFAULT) : -1;
    int ok = dset >= 0 && H5Dwrite(dset, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL,
                                    H5P_DEFAULT, samples) >= 0;
    if (dset >= 0) H5Dclose(dset);
    if (file >= 0) H5Fclose(file);
    ok = ok && set_periodic_reference_count(path, 4.0 * cell[0] * cell[4] * cell[8], 1);
    const double valence[2] = {0.75, 0.50};
    ok = ok && set_pseudo_charge_metadata(path, ambiguous ? 2u : 1u, valence, paw_core_restored);

    int32_t n_cps = 0, n_basins = 0, n_bie = 0;
    aim_atom_result basin;
    int32_t rc = ok ? aim_h5_run_project(NULL, path, AIM_H5_BIE_OFF, 0, &n_cps, &n_basins) : AIM_ERR_IO;
    if (rc != AIM_ERR_CONVERGE ||
        n_cps != 8 || n_basins != 1 ||
        aim_h5_read_basins(path, &n_basins, &n_bie, 1, &basin, NULL) != AIM_OK ||
        !isfinite(basin.N)) return 0;

    file = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    hid_t report = file >= 0 ? H5Gopen2(file, "aim/basins/periodic", H5P_DEFAULT) : -1;
    int32_t charge_available = -1, quadrature_converged = 0;
    char charge_model[96] = {0};
    int report_ok = report >= 0 &&
        read_i32_scalar(report, "charge_reference_available", &charge_available) &&
        read_i32_scalar(report, "quadrature_converged", &quadrature_converged) &&
        read_string_scalar(report, "charge_model", charge_model, sizeof(charge_model));
    if (report >= 0) H5Gclose(report);
    if (file >= 0) H5Fclose(file);
    if (!report_ok || !quadrature_converged) return 0;
    if (ambiguous)
        return !charge_available && isnan(basin.nuclear_charge) && isnan(basin.q) &&
               strstr(charge_model, "unresolved") != NULL;
    double expected = paw_core_restored ? 2.0 : valence[0] * 2.0;
    const char *expected_model = paw_core_restored
        ? "paw_core_restored_geometry_nuclear_charges" : "pseudopotential_valence_ionic_charges";
    return charge_available && fabs(basin.nuclear_charge - expected) < 1e-12 &&
           fabs(basin.q - (expected - basin.N)) < 1e-12 &&
           strcmp(charge_model, expected_model) == 0;
}
#endif

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

int main(void)
{
    if (!aim_has_hdf5()) {
        int32_t sch = -1;
        if (!expect(aim_h5_detect_schema("missing.h5", &sch) == AIM_ERR_UNSUPPORTED,
                    "stub detect_schema without HDF5")) {
            return 1;
        }
        double value;
        int32_t flag;
        uint32_t op;
        if (!expect(aim_h5_read_periodic_electron_count("missing.h5", &value, &flag) == AIM_ERR_UNSUPPORTED &&
                    isnan(value) && flag == 0 &&
                    aim_h5_read_source_energy("missing.h5", &value) == AIM_ERR_UNSUPPORTED && isnan(value) &&
                    aim_h5_read_4c_energy_operator("missing.h5", &op) == AIM_ERR_UNSUPPORTED && !op &&
                    aim_h5_read_spinor_basin_flag("missing.h5", &flag) == AIM_ERR_UNSUPPORTED && !flag &&
                    aim_h5_read_basin_errors_present("missing.h5", &flag) == AIM_ERR_UNSUPPORTED && !flag,
                    "audit metadata without HDF5")) return 1;
        printf("PASS: solid_h5 clean AIM_ERR_UNSUPPORTED without HDF5.\n");
        return 0;
    }

    char dir_tpl[1024];
    snprintf(dir_tpl, sizeof(dir_tpl), "%s", AIM_BINARY_DIR);

    char aim_mol_h5[1100], eshdf_p[1100], aim_imp_eshdf[1100], qe_dir[1100], aim_imp_qe[1100], trx_p[1100], aim_imp_trx[1100];
    snprintf(aim_mol_h5, sizeof(aim_mol_h5), "%s/solid_h5_mol.aimh5", dir_tpl);
    snprintf(eshdf_p, sizeof(eshdf_p), "%s/solid_h5_test.eshdf.h5", dir_tpl);
    snprintf(aim_imp_eshdf, sizeof(aim_imp_eshdf), "%s/solid_h5_imp_eshdf.aimh5", dir_tpl);
    snprintf(qe_dir, sizeof(qe_dir), "%s/solid_h5_qe.save", dir_tpl);
    snprintf(aim_imp_qe, sizeof(aim_imp_qe), "%s/solid_h5_imp_qe.aimh5", dir_tpl);
    snprintf(trx_p, sizeof(trx_p), "%s/solid_h5_test.trexio.h5", dir_tpl);
    snprintf(aim_imp_trx, sizeof(aim_imp_trx), "%s/solid_h5_imp_trx.aimh5", dir_tpl);

    remove(aim_mol_h5);
    remove(eshdf_p);
    remove(aim_imp_eshdf);
    remove(aim_imp_qe);
    remove(trx_p);
    remove(aim_imp_trx);

    /* 1. Build H2 GTO wavefunction -> export .aimh5 -> TREXIO -> .aimh5 round-trip */
    const double Z[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const int32_t sa[4] = {0, 0, 1, 1}, sl[4] = {0, 1, 0, 1}, sn[4] = {1, 1, 1, 1};
    const double exps[4] = {0.95, 0.65, 0.95, 0.65};
    const double cfs[4]  = {1.0, 1.0, 1.0, 1.0};
    const double occ[1]  = {2.0};
    const double C[8]    = {0.56, 0.0, 0.0, 0.09,  0.56, 0.0, 0.0, -0.09};
    aim_wfn *wfn = aim_wfn_create_gto(2, Z, xyz, 4, sa, sl, sn, exps, cfs, 0, 1, 1, occ, C);
    if (!expect(wfn != NULL, "create H2 GTO wfn")) return 1;

    char tmp_wfx[1100];
    snprintf(tmp_wfx, sizeof(tmp_wfx), "%s/solid_h5_mol.wfx", dir_tpl);
    if (!expect(aim_wfn_write_wfx3(wfn, tmp_wfx) == AIM_OK, "export H2 wfx")) return 1;
    if (!expect(aim_wfx_to_h5(tmp_wfx, aim_mol_h5) == AIM_OK, "wfx_to_h5")) return 1;
    remove(tmp_wfx);

    int32_t schema = -1;
    if (!expect(aim_h5_detect_schema(aim_mol_h5, &schema) == AIM_OK && schema == AIM_H5_SCHEMA_AIMH5,
                "detect AIMH5 schema")) {
        aim_wfn_destroy(wfn);
        return 1;
    }

    if (!expect(aim_h5_export_trexio(NULL, aim_mol_h5, trx_p) == AIM_OK, "export TREXIO")) {
        aim_wfn_destroy(wfn);
        return 1;
    }
    if (!expect(aim_h5_detect_schema(trx_p, &schema) == AIM_OK && schema == AIM_H5_SCHEMA_TREXIO,
                "detect TREXIO schema")) {
        aim_wfn_destroy(wfn);
        return 1;
    }
    if (!expect(aim_h5_import_trexio(NULL, trx_p, aim_imp_trx) == AIM_OK, "import TREXIO")) {
        aim_wfn_destroy(wfn);
        return 1;
    }
    aim_wfn *wfn_trx = aim_wfn_load_file(aim_imp_trx, NULL, NULL, NULL, NULL);
    if (!expect(wfn_trx != NULL, "load TREXIO-imported aimh5")) {
        aim_wfn_destroy(wfn);
        return 1;
    }
    const double qpt[6] = {0.0, 0.0, 0.0, 0.12, -0.08, 0.41};
    double r_orig[2] = {0.0}, r_trx[2] = {0.0};
    if (!expect(aim_eval_density_batch(NULL, wfn, 2, qpt, 0, 0, r_orig, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                aim_eval_density_batch(NULL, wfn_trx, 2, qpt, 0, 0, r_trx, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                fabs(r_orig[0] - r_trx[0]) < 1e-10 && fabs(r_orig[1] - r_trx[1]) < 1e-10,
                "TREXIO round-trip exact density match")) {
        aim_wfn_destroy(wfn);
        aim_wfn_destroy(wfn_trx);
        return 1;
    }
    aim_wfn_destroy(wfn);
    aim_wfn_destroy(wfn_trx);

    /* 2. ES-HDF (ESHDF v2.1.0) export -> detect -> import -> periodic eval -> 3-torus topology */
    const int32_t mesh16[3] = {16, 16, 16};
    if (!expect(aim_h5_export_eshdf(NULL, aim_mol_h5, eshdf_p, mesh16) == AIM_OK, "export ESHDF")) return 1;
    if (!expect(aim_h5_detect_schema(eshdf_p, &schema) == AIM_OK && schema == AIM_H5_SCHEMA_ESHDF,
                "detect ESHDF schema")) {
        return 1;
    }
#ifdef AIM_HAVE_HDF5
    /* Independent metadata deliberately disagrees with the two-electron density. */
    const int32_t source_spins[2] = {7, 5};
    if (!expect(set_eshdf_spin_counts(eshdf_p, source_spins), "set independent ES-HDF spin counts")) return 1;
#endif
    if (!expect(aim_h5_import_eshdf(NULL, eshdf_p, aim_imp_eshdf) == AIM_OK, "import ESHDF")) return 1;

    int32_t gm[3] = {0};
    double glat[9] = {0.0};
    if (!expect(aim_h5_periodic_grid_info(aim_imp_eshdf, gm, glat) == AIM_OK &&
                gm[0] == 16 && gm[1] == 16 && gm[2] == 16 && glat[0] >= 12.0,
                "periodic_grid_info ESHDF")) {
        return 1;
    }
    double ep_rho = 0.0, ep_grad[3] = {0}, ep_hess[9] = {0};
    const double mid[3] = {0.5 * glat[0], 0.5 * glat[4], 0.5 * glat[8]};
    if (!expect(aim_h5_eval_periodic_density(aim_imp_eshdf, 1, mid, 2, &ep_rho, ep_grad, ep_hess) == AIM_OK &&
                ep_rho > 0.0 && isfinite(ep_hess[0]),
                "eval_periodic_density ESHDF")) {
        return 1;
    }
    /* 3. QE native QEH5 (charge-density.hdf5 + data-file-schema.xml) export -> detect -> import */
    if (!expect(aim_h5_export_qeh5(NULL, aim_imp_eshdf, qe_dir, mesh16) == AIM_OK, "export QEH5 save dir")) {
        return 1;
    }
    if (!expect(aim_h5_detect_schema(qe_dir, &schema) == AIM_OK && schema == AIM_H5_SCHEMA_QEH5,
                "detect QEH5 schema from save dir")) {
        return 1;
    }
    if (!expect(aim_h5_import_qeh5(NULL, qe_dir, aim_imp_qe) == AIM_OK, "import QEH5 save dir")) return 1;
    double qe_rho = 0.0;
    if (!expect(aim_h5_eval_periodic_density(aim_imp_qe, 1, mid, 0, &qe_rho, NULL, NULL) == AIM_OK &&
                fabs(qe_rho - ep_rho) < 1e-10,
                "QEH5 <-> ESHDF round-trip density parity")) {
        return 1;
    }

#ifdef AIM_HAVE_HDF5
    double ne;
    int32_t reported;
    if (!expect(aim_h5_read_periodic_electron_count(aim_imp_eshdf, &ne, &reported) == AIM_OK && ne == 12 && reported &&
                aim_h5_read_periodic_electron_count(aim_imp_qe, &ne, &reported) == AIM_OK && ne == 12 && reported,
                "independent ES-HDF counts survive QE XML round trip")) return 1;
    if (!expect(set_eshdf_spin_counts(eshdf_p, NULL) &&
                aim_h5_import_eshdf(NULL, eshdf_p, aim_imp_eshdf) == AIM_OK &&
                aim_h5_read_periodic_electron_count(aim_imp_eshdf, &ne, &reported) == AIM_OK &&
                !reported && ne > 0 && fabs(ne - 12.0) > 1.0,
                "absent ES-HDF count stays distinct from zero Fourier mode")) return 1;
    double derived = ne;
    if (!expect(aim_h5_export_qeh5(NULL, aim_imp_eshdf, qe_dir, mesh16) == AIM_OK &&
                aim_h5_import_qeh5(NULL, qe_dir, aim_imp_qe) == AIM_OK &&
                aim_h5_read_periodic_electron_count(aim_imp_qe, &ne, &reported) == AIM_OK &&
                !reported && fabs(ne - derived) < 1e-10, "QE export preserves density-derived count provenance")) return 1;
    if (!expect(test_periodic_cosines(aim_imp_eshdf, glat), "analytic torus topology, local tests and cell integral"))
        return 1;
    if (!expect(test_periodic_pseudo_charges(aim_imp_eshdf, glat, 0, 0),
                "pseudo basin charges use matched UPF valence charges")) return 1;
    if (!expect(test_periodic_pseudo_charges(aim_imp_eshdf, glat, 1, 0),
                "ambiguous UPF valence mapping leaves basin charges unresolved")) return 1;
    if (!expect(test_periodic_pseudo_charges(aim_imp_eshdf, glat, 0, 1),
                "PAW core-restored density uses full nuclear charges")) return 1;
    if (!expect(test_periodic_degenerate(aim_imp_eshdf, glat), "periodic flat critical loci are reported as degenerate"))
        return 1;
#endif

    remove(aim_mol_h5);
    remove(eshdf_p);
    remove(aim_imp_eshdf);
    remove(aim_imp_qe);
    remove(trx_p);
    remove(aim_imp_trx);
    char qe_h5[1150], qe_xml[1150];
    snprintf(qe_h5, sizeof(qe_h5), "%s/charge-density.hdf5", qe_dir);
    snprintf(qe_xml, sizeof(qe_xml), "%s/data-file-schema.xml", qe_dir);
    remove(qe_h5);
    remove(qe_xml);

    printf("PASS: Solid-state HDF5 (ESHDF v2.1.0, QEH5 + XML, TREXIO) and chi(T^3)=0 verified (rho_mid=%.6f).\n",
           ep_rho);
    return 0;
}
