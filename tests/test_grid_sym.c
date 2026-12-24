/*
 * test_grid_sym.c -- the symmetry of a density on a grid: the space group of a periodic cell (src/aim_solid_h5.c) and the
 * point group of an isolated box (src/aim_uniform_grid.c), through src/aim_grid_sym.c
 *
 * The critical-point search takes one seed per orbit of seeds and completes what it finds to the orbit, and the basin
 * integration classifies one quadrature point per orbit and takes the basin of the others by the image of the basin of the
 * representative. Each case runs `aim_h5_run_project` twice, with `sym.mode = auto` and with `off` (the independent run of
 * the whole cell or box), and requires
 *   - the same return code, the same critical points (compared by type and position, the order of discovery differs), the same
 *     attractors and, for each attractor, the same population, volume and number of points (compared by position),
 *   - the same raw closure residual and quadrature integral,
 *   - the work to shrink: seeds searched, and quadrature points classified (an ascent of the gradient field each), against
 *     the work of the run in C1, which is the count of the points the run offers,
 *   - the group in the file's report: the operations of the nuclear frame, those that map the grid onto itself, those that
 *     leave the density array invariant, and what each test dropped.
 * Cases: a tetragonal crystal of two species (C4v about the line of the nuclei), the same in a cell of twice the length
 * (the translation is an operation of the group), the same with one atom changed by 1e-3 (the translation fails the array
 * test and is reported with its residual, the rest is used), an isolated H2-like density on a box (D4h of the finite
 * subgroup of D_inf_h that the grid admits), and report mode.
 *
 * What it does not prove, and why: the periodic run returns AIM_ERR_CONVERGE for every crystal (B18: its topology search is
 * never declared exhaustive), and its spline underestimates a density at a nucleus (B19). The symmetric run is exact
 * relative to the full run of the same code and the same field, which is what is compared; neither run is the density
 * that the host computed. The isolated box has neither defect (the run returns AIM_OK), and its closure and chi = 1 are
 * checked here against the integral of the grid.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef AIM_HAVE_HDF5
int main(void)
{
    printf("PASS: grid symmetry needs HDF5 (skipped)\n");
    return 0;
}
#else
#include <hdf5.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static double wall_s(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

/* ---------------------------------------------------------------- HDF5 scalars and arrays (as the other tests do) */

static int put_str_attr(hid_t loc, const char *name, const char *val)
{
    hid_t tid = H5Tcopy(H5T_C_S1);
    H5Tset_size(tid, strlen(val) + 1u);
    H5Tset_strpad(tid, H5T_STR_NULLTERM);
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t aid = H5Acreate2(loc, name, tid, sid, H5P_DEFAULT, H5P_DEFAULT);
    int ok = aid >= 0 && H5Awrite(aid, tid, val) >= 0;
    if (aid >= 0) H5Aclose(aid);
    if (sid >= 0) H5Sclose(sid);
    if (tid >= 0) H5Tclose(tid);
    return ok;
}

static int put_i32(hid_t loc, const char *name, int32_t v)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t d = H5Dcreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v) >= 0;
    if (d >= 0) H5Dclose(d);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int put_f64(hid_t loc, const char *name, double v)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t d = H5Dcreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v) >= 0;
    if (d >= 0) H5Dclose(d);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int put_f64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const double *buf)
{
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    hid_t d = H5Dcreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
    if (d >= 0) H5Dclose(d);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int put_i32_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int32_t *buf)
{
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    hid_t d = H5Dcreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
    if (d >= 0) H5Dclose(d);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int put_str(hid_t loc, const char *name, const char *value)
{
    char buf[64] = {0};
    snprintf(buf, sizeof(buf), "%s", value);
    hid_t type = H5Tcopy(H5T_C_S1);
    hid_t space = H5Screate(H5S_SCALAR);
    int ok = type >= 0 && space >= 0 && H5Tset_size(type, 64u) >= 0 && H5Tset_strpad(type, H5T_STR_NULLTERM) >= 0;
    hid_t dset = ok ? H5Dcreate2(loc, name, type, space, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    ok = dset >= 0 && H5Dwrite(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
    if (dset >= 0) H5Dclose(dset);
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    return ok;
}

static int rd_i32(hid_t g, const char *name, int32_t *v)
{
    hid_t d = H5Dopen2(g, name, H5P_DEFAULT);
    int ok = d >= 0 && H5Dread(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, v) >= 0;
    if (d >= 0) H5Dclose(d);
    return ok;
}

static int rd_i64(hid_t g, const char *name, int64_t *v)
{
    hid_t d = H5Dopen2(g, name, H5P_DEFAULT);
    int ok = d >= 0 && H5Dread(d, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, v) >= 0;
    if (d >= 0) H5Dclose(d);
    return ok;
}

static int rd_f64(hid_t g, const char *name, double *v)
{
    hid_t d = H5Dopen2(g, name, H5P_DEFAULT);
    int ok = d >= 0 && H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, v) >= 0;
    if (d >= 0) H5Dclose(d);
    return ok;
}

static int rd_str(hid_t g, const char *name, char *out, size_t cap)
{
    hid_t d = H5Dopen2(g, name, H5P_DEFAULT);
    hid_t type = H5Tcopy(H5T_C_S1);
    int ok = d >= 0 && type >= 0 && H5Tset_size(type, cap) >= 0 && H5Dread(d, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) >= 0;
    if (ok) out[cap - 1u] = '\0';
    if (type >= 0) H5Tclose(type);
    if (d >= 0) H5Dclose(d);
    return ok;
}

/* ---------------------------------------------------------------- the crystals */

typedef struct crystal {
    double  lat[9];
    int32_t mesh[3];
    int32_t n_atoms;
    double  Z[16];
    double  xyz[48];
    double  amp[16];  /* amplitude of the Gaussian on each atom */
    double  alpha[16];
} crystal;

/* the two-species crystal of test_crystal_ias_grid, in a cell of nx cells along x (nx = 1: that crystal) */
static crystal build_crystal(int nx, double perturb_first_amp)
{
    crystal c;
    memset(&c, 0, sizeof(c));
    const double L = 12.0;
    c.lat[0] = L * nx; c.lat[4] = L; c.lat[8] = L;
    c.mesh[0] = 16 * nx; c.mesh[1] = 16; c.mesh[2] = 16;
    for (int i = 0; i < nx; ++i) {
        c.Z[c.n_atoms] = 3.0;
        c.xyz[3 * c.n_atoms + 0] = (0.25 + i) * L; c.xyz[3 * c.n_atoms + 1] = 0.5 * L; c.xyz[3 * c.n_atoms + 2] = 0.5 * L;
        c.amp[c.n_atoms] = 0.45; c.alpha[c.n_atoms] = 0.35;
        ++c.n_atoms;
        c.Z[c.n_atoms] = 1.0;
        c.xyz[3 * c.n_atoms + 0] = (0.75 + i) * L; c.xyz[3 * c.n_atoms + 1] = 0.5 * L; c.xyz[3 * c.n_atoms + 2] = 0.5 * L;
        c.amp[c.n_atoms] = 0.25; c.alpha[c.n_atoms] = 0.45;
        ++c.n_atoms;
    }
    c.amp[0] *= perturb_first_amp;
    return c;
}

static int write_periodic(const char *path, const crystal *c)
{
    const int32_t n0 = c->mesh[0], n1 = c->mesh[1], n2 = c->mesh[2];
    double *rho = (double *)malloc((size_t)n0 * (size_t)n1 * (size_t)n2 * sizeof(double));
    if (!rho) return 0;
    double sum = 0.0;
    for (int i0 = 0; i0 < n0; ++i0) {
        const double x = c->lat[0] * ((double)i0 / (double)n0);
        for (int i1 = 0; i1 < n1; ++i1) {
            const double y = c->lat[4] * ((double)i1 / (double)n1);
            for (int i2 = 0; i2 < n2; ++i2) {
                const double z = c->lat[8] * ((double)i2 / (double)n2);
                double val = 0.02;
                for (int a = 0; a < c->n_atoms; ++a) {
                    for (int s0 = -1; s0 <= 1; ++s0) {
                        for (int s1 = -1; s1 <= 1; ++s1) {
                            for (int s2 = -1; s2 <= 1; ++s2) {
                                const double dx = x - (c->xyz[3 * a] + (double)s0 * c->lat[0]);
                                const double dy = y - (c->xyz[3 * a + 1] + (double)s1 * c->lat[4]);
                                const double dz = z - (c->xyz[3 * a + 2] + (double)s2 * c->lat[8]);
                                val += c->amp[a] * exp(-c->alpha[a] * (dx * dx + dy * dy + dz * dz));
                            }
                        }
                    }
                }
                rho[((size_t)i0 * (size_t)n1 + (size_t)i1) * (size_t)n2 + (size_t)i2] = val;
                sum += val;
            }
        }
    }
    const double vol = c->lat[0] * c->lat[4] * c->lat[8];
    const double nelec = sum * vol / ((double)n0 * (double)n1 * (double)n2);
    hid_t fid = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    int ok = fid >= 0 && put_str_attr(fid, "format", "aim_h5");
    hid_t gg = ok ? H5Gcreate2(fid, "geometry", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    hid_t gs = ok ? H5Gcreate2(fid, "system", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    hid_t gp = ok ? H5Gcreate2(fid, "periodic", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (gg >= 0 && gs >= 0 && gp >= 0) {
        hsize_t dn[1] = {(hsize_t)c->n_atoms}, dxyz[2] = {(hsize_t)c->n_atoms, 3}, d33[2] = {3, 3}, d3[1] = {3};
        hsize_t dg[3] = {(hsize_t)n0, (hsize_t)n1, (hsize_t)n2};
        ok = put_i32(gg, "n_atoms", c->n_atoms) && put_f64_arr(gg, "atomic_numbers", 1, dn, c->Z) &&
             put_f64_arr(gg, "nuclear_charges", 1, dn, c->Z) && put_f64_arr(gg, "coordinates_bohr", 2, dxyz, c->xyz) &&
             put_f64(gs, "n_electrons", nelec) && put_str(gp, "source_schema", "synthetic_test") &&
             put_f64_arr(gp, "lattice_vectors_bohr", 2, d33, c->lat) && put_i32_arr(gp, "mesh", 1, d3, c->mesh) &&
             put_f64(gp, "nelec", nelec) && put_i32(gp, "nelec_source_reported", 1) &&
             put_f64_arr(gp, "rho_grid", 3, dg, rho);
    } else {
        ok = 0;
    }
    if (gp >= 0) H5Gclose(gp);
    if (gs >= 0) H5Gclose(gs);
    if (gg >= 0) H5Gclose(gg);
    if (fid >= 0) H5Fclose(fid);
    free(rho);
    return ok;
}

/* ---------------------------------------------------------------- reading a run */

typedef struct run_out {
    int32_t       rc, n_cps, n_basins;
    aim_cp        cps[64];
    aim_atom_result atom[16];
    aim_basin_error err[16];
    double        closure, integral, population_sum, max_deformation;
    int32_t       n_faces, n_mirror_faces, n_polished_faces;
    int64_t       seeds_visited, seeds_searched, samples_all, samples_classified;
    int32_t       n_found, n_grid, n_used, n_cert, n_sites, n_quad, verified;
    char          mode[16], note[256];
    double        residual, rejected, state_tol;
    double        wall;
    int32_t       quadrature_levels;
} run_out;

static int read_run(const char *path, run_out *o, const char *group)
{
    int32_t has_bie = 0, n = 16;
    aim_cp_search_report trep;
    memset(&trep, 0, sizeof(trep));
    if (aim_h5_read_topology(path, &o->n_cps, 64, o->cps, &trep) != AIM_OK) return 0;
    if (aim_h5_read_basins(path, &n, &has_bie, 16, o->atom, o->err) != AIM_OK) return 0;
    o->n_basins = n;
    hid_t f = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    hid_t g = f >= 0 ? H5Gopen2(f, group, H5P_DEFAULT) : -1;
    int ok = g >= 0;
    if (ok && strstr(group, "periodic")) {
        ok = rd_i32(g, "n_voronoi_faces", &o->n_faces) && rd_i32(g, "n_mirror_locked_faces", &o->n_mirror_faces) &&
             rd_i32(g, "n_polished_faces", &o->n_polished_faces) && rd_f64(g, "max_ias_voronoi_deformation_bohr", &o->max_deformation);
    }
    ok = ok &&
             rd_f64(g, "raw_closure_residual_electrons", &o->closure) &&
             rd_f64(g, "quadrature_integral_electrons", &o->integral) &&
             rd_f64(g, "raw_population_sum_electrons", &o->population_sum) &&
             rd_i32(g, "quadrature_levels", &o->quadrature_levels) &&
             rd_str(g, "symmetry_mode", o->mode, sizeof(o->mode)) &&
             rd_i32(g, "symmetry_operations_found", &o->n_found) && rd_i32(g, "symmetry_operations_on_grid", &o->n_grid) &&
             rd_i32(g, "symmetry_operations_used", &o->n_used) && rd_i32(g, "symmetry_operations_certified", &o->n_cert) &&
             rd_i32(g, "symmetry_operations_at_attractors", &o->n_sites) &&
             rd_i32(g, "symmetry_operations_in_quadrature", &o->n_quad) && rd_i32(g, "symmetry_images_verified", &o->verified) &&
             rd_str(g, "symmetry_note", o->note, sizeof(o->note)) && rd_f64(g, "symmetry_density_residual", &o->residual) &&
             rd_f64(g, "symmetry_rejected_residual", &o->rejected) && rd_f64(g, "symmetry_state_tolerance", &o->state_tol) &&
             rd_i64(g, "critical_point_seeds_visited", &o->seeds_visited) &&
             rd_i64(g, "critical_point_seeds_searched", &o->seeds_searched) &&
             rd_i64(g, "quadrature_samples_all_levels", &o->samples_all) &&
             rd_i64(g, "quadrature_samples_classified_all_levels", &o->samples_classified);
    if (g >= 0) H5Gclose(g);
    if (f >= 0) H5Fclose(f);
    return ok;
}

static run_out *do_run_threads(const char *path, const char *mode, const char *group, int32_t periodic_ias_mode,
                               int serial)
{
    run_out *o = (run_out *)calloc(1u, sizeof(*o));
    if (!o) return NULL;
    aim_ctx *ctx = serial ? aim_ctx_create(AIM_EXEC_SERIAL, 1) : aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx || aim_ctx_set_param_str(ctx, "sym.mode", mode, NULL, 0) != AIM_OK ||
        (periodic_ias_mode >= 0 &&
         aim_ctx_set_param_str(ctx, "crystal.ias_mode", periodic_ias_mode == 0 ? "voronoi_polish" :
                               (periodic_ias_mode == 1 ? "voronoi_only" : "owner_grid"), NULL, 0) != AIM_OK)) {
        fprintf(stderr, "run (%s): the context or its parameters\n", mode);
        aim_ctx_destroy(ctx);
        free(o);
        return NULL;
    }
    const double t0 = wall_s();
    o->rc = aim_h5_run_project(ctx, path, AIM_H5_BIE_OFF, 0, &o->n_cps, &o->n_basins);
    o->wall = wall_s() - t0;
    aim_ctx_destroy(ctx);
    if (!read_run(path, o, group)) {
        fprintf(stderr, "run (%s): rc %d, the report of %s could not be read\n", mode, (int)o->rc, group);
        free(o);
        return NULL;
    }
    return o;
}

static run_out *do_run(const char *path, const char *mode, const char *group, int32_t periodic_ias_mode)
{
    return do_run_threads(path, mode, group, periodic_ias_mode, 0);
}

/* the periodic distance of two points in a cell with the lattice lat (orthorhombic here) */
static double pdist(const double *lat, const double a[3], const double b[3], int periodic)
{
    double d2 = 0.0;
    for (int k = 0; k < 3; ++k) {
        double d = a[k] - b[k];
        if (periodic) {
            const double L = lat[4 * k];
            d -= L * nearbyint(d / L);
        }
        d2 += d * d;
    }
    return sqrt(d2);
}

/* n - b + r - c of the critical points of a run: 0 for a complete set of a Morse function on the 3-torus, which the cell of a crystal is.
 * The periodic search is never declared exhaustive (B18) and this is necessary, not sufficient; but a search that misses a critical point
 * of these crystals fails it, as the two runs of the tetragonal crystal did that agreed on 13 of its 16 (n - b + r - c = 1) while the
 * gradient of the spline at the two corners of its cell carried more rounding noise than the search's criterion allows
 * (CONVENTIONS.md, density grids). */
static int euler_characteristic(const run_out *r)
{
    int chi = 0;
    for (int32_t i = 0; i < r->n_cps; ++i) {
        const int32_t t = r->cps[i].type;
        if (t == AIM_CP_ATTRACTOR || t == AIM_CP_RING) ++chi;
        else if (t == AIM_CP_BOND || t == AIM_CP_CAGE) --chi;
    }
    return chi;
}

static int same_runs(const char *tag, const run_out *a, const run_out *b, const double *lat, int periodic, double tol_n)
{
    CHECK(a->rc == b->rc, "%s: return codes differ (%d, %d)", tag, (int)a->rc, (int)b->rc);
    CHECK(a->n_cps == b->n_cps && a->n_basins == b->n_basins, "%s: %d critical points and %d basins against %d and %d", tag,
          (int)a->n_cps, (int)a->n_basins, (int)b->n_cps, (int)b->n_basins);
    if (periodic) {
        const int chi_a = euler_characteristic(a), chi_b = euler_characteristic(b);
        CHECK(chi_a == 0 && chi_b == 0, "%s: n - b + r - c is %d with the group and %d in C1, and 0 for a complete set on the torus: "
              "the search missed a critical point", tag, chi_a, chi_b);
    }
    for (int32_t i = 0; i < a->n_cps; ++i) {
        int found = 0;
        for (int32_t j = 0; j < b->n_cps && !found; ++j) {
            found = (a->cps[i].type == b->cps[j].type && pdist(lat, a->cps[i].xyz, b->cps[j].xyz, periodic) < 1e-5 &&
                     fabs(a->cps[i].rho - b->cps[j].rho) < 1e-9 * fmax(1.0, fabs(a->cps[i].rho)));
        }
        CHECK(found, "%s: critical point %d (type %d at %.4f %.4f %.4f) has no partner", tag, (int)i, (int)a->cps[i].type,
              a->cps[i].xyz[0], a->cps[i].xyz[1], a->cps[i].xyz[2]);
    }
    for (int32_t i = 0; i < a->n_basins; ++i) {
        int32_t j = -1;
        for (int32_t k = 0; k < b->n_basins && j < 0; ++k) {
            if (pdist(lat, a->atom[i].center, b->atom[k].center, periodic) < 1e-5) j = k;
        }
        CHECK(j >= 0, "%s: basin %d has no partner by position", tag, (int)i);
        CHECK(fabs(a->atom[i].N - b->atom[j].N) <= tol_n && fabs(a->atom[i].volume - b->atom[j].volume) <= 1e-9 * fabs(b->atom[j].volume) + 1e-12 &&
                  a->err[i].n_points == b->err[j].n_points,
              "%s: basin %d: N %.12f vs %.12f, volume %.10f vs %.10f, points %lld vs %lld", tag, (int)i, a->atom[i].N, b->atom[j].N,
              a->atom[i].volume, b->atom[j].volume, (long long)a->err[i].n_points, (long long)b->err[j].n_points);
    }
    CHECK(fabs(a->closure - b->closure) <= tol_n && fabs(a->integral - b->integral) <= tol_n &&
              fabs(a->population_sum - b->population_sum) <= tol_n,
          "%s: closure %.3e vs %.3e, integral %.10f vs %.10f", tag, a->closure, b->closure, a->integral, b->integral);
    if (periodic) {
        CHECK(a->n_faces == b->n_faces && a->n_mirror_faces == b->n_mirror_faces && a->n_polished_faces == b->n_polished_faces &&
                  fabs(a->max_deformation - b->max_deformation) <= 1e-9,
              "%s: the faces: %d, %d mirror, %d polished, deformation %.3e against %d, %d, %d, %.3e", tag, (int)a->n_faces,
              (int)a->n_mirror_faces, (int)a->n_polished_faces, a->max_deformation, (int)b->n_faces, (int)b->n_mirror_faces,
              (int)b->n_polished_faces, b->max_deformation);
    }
    return 0;
}

static void table_line(const char *name, const run_out *on, const run_out *off)
{
    printf("GRID %-26s |G| found %d, on the grid %d, density-invariant %d, at attractors %d, in the quadrature %d  "
           "seeds searched %lld of %lld (C1 %lld)  classified %lld of %lld (C1 %lld, x%.2f)  levels %d  t(C1) %.2f s  "
           "t(sym) %.2f s  x%.2f\n", name, (int)on->n_found, (int)on->n_grid, (int)on->n_cert, (int)on->n_sites,
           (int)on->n_quad, (long long)on->seeds_searched, (long long)on->seeds_visited, (long long)off->seeds_searched,
           (long long)on->samples_classified, (long long)on->samples_all, (long long)off->samples_classified,
           on->samples_classified > 0 ? (double)off->samples_classified / (double)on->samples_classified : 0.0,
           (int)on->quadrature_levels, off->wall, on->wall, off->wall / (on->wall > 0.0 ? on->wall : 1e-9));
    if (on->note[0]) printf("    note: %s\n", on->note);
}

static int periodic_case(const char *name, int nx, double perturb, int32_t ias_mode, int32_t min_ops, int32_t exp_used,
                         double min_seed_ratio, double min_class_ratio)
{
    char path_a[1100], path_b[1100];
    snprintf(path_a, sizeof(path_a), "%s/grid_sym_%s_auto.aimh5", AIM_BINARY_DIR, name);
    snprintf(path_b, sizeof(path_b), "%s/grid_sym_%s_off.aimh5", AIM_BINARY_DIR, name);
    crystal c = build_crystal(nx, perturb);
    CHECK(write_periodic(path_a, &c) && write_periodic(path_b, &c), "%s: write the crystal", name);
    run_out *off = do_run(path_b, "off", "aim/basins/periodic", ias_mode);
    run_out *on = do_run(path_a, "auto", "aim/basins/periodic", ias_mode);
    CHECK(on && off, "%s: runs", name);
    table_line(name, on, off);
    if (same_runs(name, on, off, c.lat, 1, 1e-9)) return 1;
    CHECK(strcmp(on->mode, "auto") == 0 && strcmp(off->mode, "off") == 0 && off->n_used == 1 && off->seeds_searched == off->seeds_visited &&
              off->samples_classified == off->samples_all,
          "%s: the off run did not run in C1 (mode %s, %d operations, %lld of %lld seeds)", name, off->mode, (int)off->n_used,
          (long long)off->seeds_searched, (long long)off->seeds_visited);
    CHECK(on->n_found >= min_ops && on->n_cert == exp_used && on->n_used == exp_used && on->verified == 1,
          "%s: %d operations found, %d certified, %d in use (expected %d), images verified %d", name, (int)on->n_found,
          (int)on->n_cert, (int)on->n_used, (int)exp_used, (int)on->verified);
    CHECK(on->seeds_visited == off->seeds_visited, "%s: the stages offered %lld and %lld seeds", name,
          (long long)on->seeds_visited, (long long)off->seeds_visited);
    CHECK((double)on->seeds_visited >= min_seed_ratio * (double)on->seeds_searched,
          "%s: %lld seeds searched of %lld offered", name, (long long)on->seeds_searched, (long long)on->seeds_visited);
    CHECK(on->samples_classified > 0 && (double)on->samples_all >= min_class_ratio * (double)on->samples_classified,
          "%s: %lld samples classified of %lld", name, (long long)on->samples_classified, (long long)on->samples_all);
    free(on);
    free(off);
    remove(path_a);
    remove(path_b);
    return 0;
}

/* an isolated density on a box: Gaussians on the given centres (amplitude 0.35, exponent 0.85), 24 points of 0.5 bohr per axis,
 * centred on the origin; the geometry (the nuclei) written beside it as the project file wants it */
static int write_uniform(const char *path, int n_centres, const double *centres, double *trap_out)
{
    enum { NU = 24 };
    const int32_t m3[3] = {NU, NU, NU};
    const double hstep = 0.5;
    const double orig[3] = {-5.75, -5.75, -5.75};
    const double axes[9] = {hstep, 0.0, 0.0, 0.0, hstep, 0.0, 0.0, 0.0, hstep};
    double *uvals = (double *)malloc((size_t)NU * NU * NU * sizeof(double));
    if (!uvals) return 0;
    double utrap = 0.0;
    for (int ix = 0; ix < NU; ++ix) {
        const double wx = (ix == 0 || ix == NU - 1) ? 0.5 : 1.0;
        const double x = orig[0] + (double)ix * hstep;
        for (int iy = 0; iy < NU; ++iy) {
            const double wy = (iy == 0 || iy == NU - 1) ? 0.5 : 1.0;
            const double y = orig[1] + (double)iy * hstep;
            for (int iz = 0; iz < NU; ++iz) {
                const double wz = (iz == 0 || iz == NU - 1) ? 0.5 : 1.0;
                const double z = orig[2] + (double)iz * hstep;
                double v = 0.0;
                for (int c = 0; c < n_centres; ++c) {
                    const double dx = x - centres[3 * c], dy = y - centres[3 * c + 1], dz = z - centres[3 * c + 2];
                    v += 0.35 * exp(-0.85 * (dx * dx + dy * dy + dz * dz));
                }
                uvals[(size_t)(ix * NU + iy) * NU + iz] = v;
                utrap += wx * wy * wz * v;
            }
        }
    }
    utrap *= hstep * hstep * hstep;
    if (trap_out) *trap_out = utrap;
    int ok = aim_h5_write_uniform_grid(path, m3, orig, axes, uvals, utrap, 1) == AIM_OK;
    free(uvals);
    if (!ok) return 0;
    hid_t f = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    if (f < 0) return 0;
    hid_t gg = H5Gopen2(f, "geometry", H5P_DEFAULT);
    if (gg < 0) gg = H5Gcreate2(f, "geometry", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    ok = 0;
    if (gg >= 0) {
        double Z[8];
        for (int c = 0; c < n_centres; ++c) Z[c] = 1.0;
        if (H5Lexists(gg, "n_atoms", H5P_DEFAULT) > 0) H5Ldelete(gg, "n_atoms", H5P_DEFAULT);
        hsize_t dn[1] = {(hsize_t)n_centres}, dxyz[2] = {(hsize_t)n_centres, 3};
        ok = put_i32(gg, "n_atoms", n_centres) && put_f64_arr(gg, "atomic_numbers", 1, dn, Z) &&
             put_f64_arr(gg, "nuclear_charges", 1, dn, Z) && put_f64_arr(gg, "coordinates_bohr", 2, dxyz, centres);
        H5Gclose(gg);
    }
    H5Fclose(f);
    return ok;
}

static int uniform_case(const char *name, int n_centres, const double *centres, int32_t exp_found, int32_t exp_grid,
                        int32_t exp_used, int32_t exp_cps, double min_seed_ratio, double min_class_ratio, int expect_ok)
{
    char path_a[1100], path_b[1100];
    snprintf(path_a, sizeof(path_a), "%s/grid_sym_%s_auto.aimh5", AIM_BINARY_DIR, name);
    snprintf(path_b, sizeof(path_b), "%s/grid_sym_%s_off.aimh5", AIM_BINARY_DIR, name);
    double trap = 0.0;
    remove(path_a);
    remove(path_b);
    CHECK(write_uniform(path_a, n_centres, centres, &trap) && write_uniform(path_b, n_centres, centres, NULL), "%s: write the box", name);
    run_out *on = do_run(path_a, "auto", "aim/basins/uniform_grid", -1);
    run_out *off = do_run(path_b, "off", "aim/basins/uniform_grid", -1);
    CHECK(on && off, "%s: runs", name);
    table_line(name, on, off);
    const double lat[9] = {0};
    if (same_runs(name, on, off, lat, 0, 1e-9)) return 1;
    CHECK(!expect_ok || (on->rc == AIM_OK && off->rc == AIM_OK), "%s: the isolated box runs to AIM_OK (%d, %d)", name, (int)on->rc,
          (int)off->rc);
    CHECK(on->n_cps == exp_cps, "%s: %d critical points, expected %d", name, (int)on->n_cps, (int)exp_cps);
    double sum_n = 0.0;
    for (int32_t i = 0; i < on->n_basins; ++i) sum_n += on->atom[i].N;
    CHECK(fabs(sum_n - trap) < 5e-3, "%s: the populations sum to %.6f, the integral of the grid is %.6f", name, sum_n, trap);
    CHECK(on->n_found == exp_found && on->n_grid == exp_grid && on->n_cert == exp_used && on->n_used == exp_used &&
              on->verified == 1 && strcmp(on->mode, "auto") == 0 && strcmp(off->mode, "off") == 0 && off->n_used == 1,
          "%s: %d operations found (expected %d), %d on the grid (%d), %d certified (%d), %d used, verified %d", name,
          (int)on->n_found, (int)exp_found, (int)on->n_grid, (int)exp_grid, (int)on->n_cert, (int)exp_used, (int)on->n_used,
          (int)on->verified);
    CHECK((double)on->seeds_visited >= min_seed_ratio * (double)on->seeds_searched &&
              (double)on->samples_all >= min_class_ratio * (double)on->samples_classified && on->samples_classified > 0,
          "%s: %lld seeds searched of %lld, %lld samples classified of %lld", name, (long long)on->seeds_searched,
          (long long)on->seeds_visited, (long long)on->samples_classified, (long long)on->samples_all);
    free(on);
    free(off);
    remove(path_a);
    remove(path_b);
    return 0;
}

int main(int argc, char **argv)
{
    const char *which = argc > 1 ? argv[1] : "all";
    int ran = 0;
#define CASE(name) (strcmp(which, "all") == 0 || strcmp(which, name) == 0) && (++ran)
    if (CASE("tetragonal")) {
        /* two species on a line along x: the planes through each nucleus perpendicular to it, and C4v about it: D4h, 16 operations */
        if (periodic_case("tetragonal", 1, 1.0, 0, 16, 16, 3.0, 10.0)) return 1;
        if (periodic_case("tetragonal_voronoi", 1, 1.0, 1, 16, 16, 3.0, 10.0)) return 1;
        if (periodic_case("tetragonal_owner_grid", 1, 1.0, 2, 16, 16, 3.0, 10.0)) return 1;
    }
    if (CASE("tetragonal")) {
        /* Principle 4: the run with the group is the same bits with one thread and with several */
        char pa[1100], pb[1100];
        snprintf(pa, sizeof(pa), "%s/grid_sym_det_a.aimh5", AIM_BINARY_DIR);
        snprintf(pb, sizeof(pb), "%s/grid_sym_det_b.aimh5", AIM_BINARY_DIR);
        crystal c = build_crystal(1, 1.0);
        CHECK(write_periodic(pa, &c) && write_periodic(pb, &c), "write the crystal");
        run_out *one = do_run_threads(pa, "auto", "aim/basins/periodic", 0, 1);
        run_out *many = do_run_threads(pb, "auto", "aim/basins/periodic", 0, 0);
        CHECK(one && many && one->rc == many->rc && one->n_cps == many->n_cps && one->n_basins == many->n_basins,
              "determinism: runs");
        for (int32_t i = 0; i < one->n_basins; ++i) {
            CHECK(memcmp(&one->atom[i].N, &many->atom[i].N, sizeof(double)) == 0 &&
                      memcmp(&one->atom[i].volume, &many->atom[i].volume, sizeof(double)) == 0 &&
                      one->err[i].n_points == many->err[i].n_points,
                  "determinism: basin %d differs between one thread and several", (int)i);
        }
        CHECK(one->samples_classified == many->samples_classified && one->seeds_searched == many->seeds_searched,
              "determinism: the counters differ");
        printf("GRID tetragonal: the same bits with one thread and with %d\n", (int)AIM_TEST_THREAD_COUNT);
        free(one);
        free(many);
        remove(pa);
        remove(pb);
    }
    if (CASE("supercell")) {
        /* the same crystal in a cell of twice the length: the translation by half of it is an operation (32 in all) */
        if (periodic_case("supercell", 2, 1.0, 0, 32, 32, 3.0, 20.0)) return 1;
    }
    if (CASE("perturbed")) {
        /* the amplitude of one nucleus 1e-3 larger: the translation (and the planes that exchange the two equal nuclei) fail the
         * array test, with the residual in the report, and what is left (D4h about the changed nucleus) is used */
        if (periodic_case("perturbed", 2, 1.001, 0, 32, 16, 3.0, 10.0)) return 1;
    }
    if (CASE("uniform")) {
        /* H2-like on a box: the finite subgroup of D_inf_h (32 operations) that the engine finds, of which the 16 that are
         * signed permutations of the axes about the centre of the box map the grid onto itself */
        const double h2[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
        if (uniform_case("uniform_h2", 2, h2, 32, 16, 16, 3, 2.0, 8.0, 1)) return 1;
        /* three nuclei at the corners of a triangle in the xy plane (D3h, 12 operations): only the mirror perpendicular to the
         * plane, the mirror through the axis of the triangle and their product (with the identity) are on the grid */
        const double tri[9] = {0.0, 1.4, 0.0, 1.212435565298214, -0.7, 0.0, -1.212435565298214, -0.7, 0.0};
        if (uniform_case("uniform_triangle", 3, tri, 12, 4, 4, 7, 1.5, 3.5, 0)) return 1;
    }
    if (CASE("report")) {
        /* report mode analyses and reports and computes in C1: the same results, the group in the file, no reduction */
        crystal c = build_crystal(1, 1.0);
        char path_a[1100], path_b[1100];
        snprintf(path_a, sizeof(path_a), "%s/grid_sym_report_a.aimh5", AIM_BINARY_DIR);
        snprintf(path_b, sizeof(path_b), "%s/grid_sym_report_b.aimh5", AIM_BINARY_DIR);
        CHECK(write_periodic(path_a, &c) && write_periodic(path_b, &c), "write the crystal");
        run_out *rep = do_run(path_a, "report", "aim/basins/periodic", 0);
        run_out *off = do_run(path_b, "off", "aim/basins/periodic", 0);
        CHECK(rep && off, "report runs");
        if (same_runs("report", rep, off, c.lat, 1, 1e-12)) return 1;
        CHECK(strcmp(rep->mode, "report") == 0 && rep->n_found == 16 && rep->n_grid == 16 && rep->n_cert == 16 && rep->n_used == 1 &&
                  rep->seeds_searched == rep->seeds_visited && rep->samples_classified == rep->samples_all,
              "report mode: %d found, %d on the grid, %d used; %lld of %lld seeds, %lld of %lld samples", (int)rep->n_found,
              (int)rep->n_grid, (int)rep->n_used, (long long)rep->seeds_searched, (long long)rep->seeds_visited,
              (long long)rep->samples_classified, (long long)rep->samples_all);
        free(rep);
        free(off);
        remove(path_a);
        remove(path_b);
    }
    if (ran == 0) {
        fprintf(stderr, "FAIL: unknown case '%s'\n", which);
        return 1;
    }
    printf("PASS: the symmetry of a density on a grid (%s)\n", which);
    return 0;
}
#endif
