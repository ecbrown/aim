/*
 * test_grid_route.c -- the density-grid routes are EXPERIMENTAL and every run says so, with the reasons
 *
 *   The periodic cell (/periodic/rho_grid) cannot return AIM_OK (B18: its critical-point search is a sampled multistart that
 *   is never declared exhaustive), and the spline of either route takes the grid samples as B-spline coefficients, which
 *   filters the density at grid scale and cannot represent a nuclear cusp (B19). A run records both in /aim/route, next to the
 *   populations in /aim/basins, in the summary of the CLI and in its JSON; nothing from these routes is presented as qualified.
 *
 *   - a periodic Gaussian lattice with one nucleus off every node: the run returns AIM_ERR_CONVERGE, the record names B18 and
 *     B19, the criterion of B18 that is unmet is the exhaustive flag and nothing else, and the mismatch of the evaluator with the
 *     stored samples at the eight nodes around the nucleus is the one that the (1,4,1)/6 weights of a cubic B-spline at a node
 *     give from the samples (computed here from the samples; the shipped evaluator agrees with it too, and does not return the
 *     samples: that is B19);
 *   - an isolated box (/fields/uniform_grid): AIM_OK, the record names B19 only;
 *   - a periodic field with no attractor (a plane wave): the record is written on that exit as well;
 *   - a file without a record (before a run): AIM_ERR_UNSUPPORTED; /aim/status keeps its vocabulary;
 *   - the container JSON carries the record, and the flag next to the basins;
 *   - research_grade is 0 for both routes, although the quadrature of these clean fixtures converged and their topology is
 *     consistent (quadrature_converged and topology_count_consistency_ok say so): an experimental route claims no research grade;
 *   - with the CLI: the ROUTE line of the summary, the notice on stderr (and not the cartoon notice, which names a Gaussian
 *     density fit that these routes do not use), the JSON of the run, the audit, and the notice of a run without basins, whose
 *     summary cannot be collected. The audit of an experimental route is unresolved quality, not a mismatch: it checks what it
 *     can (the topology, the populations against the electron count), ends in status=partial with exit 0 and the reason
 *     experimental_grid_route when nothing fails, and never says passed; a population that misses the producer's electron count
 *     is a mismatch and still ends in status=failed (exit 1), label or not.
 *
 *   The return code AIM_ERR_CONVERGE of the periodic runs, research_grade = 0 and status=partial are pinned here, as in c_solid_h5
 *   and c_crystal_ias_grid; they change with B18 and B19 in a later release, and then the record says so (b18 = 0).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#if !defined(_WIN32) && !defined(_POSIX_C_SOURCE)
#  define _POSIX_C_SOURCE 200809L
#endif
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if !defined(_WIN32)
#  include <sys/wait.h>
#endif

#ifndef AIM_HAVE_HDF5
int main(void)
{
    printf("PASS: grid route record needs HDF5 (skipped)\n");
    return 0;
}
#else
#include <hdf5.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

/* ---------------------------------------------------------------- HDF5 helpers (as the other tests do) */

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

static int rewrite_str(hid_t loc, const char *name, const char *value)
{
    hid_t dset = H5Dopen2(loc, name, H5P_DEFAULT);
    hid_t type = dset >= 0 ? H5Dget_type(dset) : -1;
    const size_t n = type >= 0 ? H5Tget_size(type) : 0;
    char *buf = n ? (char *)calloc(n, 1u) : NULL;
    const int ok = buf && snprintf(buf, n, "%s", value) >= 0 &&
                   H5Dwrite(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
    free(buf);
    if (type >= 0) H5Tclose(type);
    if (dset >= 0) H5Dclose(dset);
    return ok;
}

#ifdef AIM_CLI_BIN_PATH
static int delete_route_record(const char *path)
{
    hid_t f = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    const int ok = f >= 0 && H5Ldelete(f, "aim/route", H5P_DEFAULT) >= 0;
    if (f >= 0) H5Fclose(f);
    return ok;
}
#endif

/* a string dataset of any length, into buf (NUL-terminated, cut at cap) */
static int rd_str(hid_t g, const char *name, char *buf, size_t cap)
{
    hid_t d = H5Dopen2(g, name, H5P_DEFAULT);
    if (d < 0) return 0;
    hid_t t = H5Dget_type(d);
    const size_t n = t >= 0 ? H5Tget_size(t) : 0;
    char *tmp = n ? (char *)calloc(n + 1u, 1u) : NULL;
    int ok = tmp && H5Dread(d, t, H5S_ALL, H5S_ALL, H5P_DEFAULT, tmp) >= 0;
    if (ok) snprintf(buf, cap, "%s", tmp);
    free(tmp);
    if (t >= 0) H5Tclose(t);
    H5Dclose(d);
    return ok;
}

static int rd_f64_arr(hid_t g, const char *name, double *buf, size_t n)
{
    hid_t d = H5Dopen2(g, name, H5P_DEFAULT);
    if (d < 0) return 0;
    hid_t sp = H5Dget_space(d);
    const hssize_t have = sp >= 0 ? H5Sget_simple_extent_npoints(sp) : -1;
    int ok = have == (hssize_t)n && H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
    if (sp >= 0) H5Sclose(sp);
    H5Dclose(d);
    return ok;
}

static int rd_i32(hid_t g, const char *name, int32_t *v)
{
    hid_t d = H5Dopen2(g, name, H5P_DEFAULT);
    int ok = d >= 0 && H5Dread(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, v) >= 0;
    if (d >= 0) H5Dclose(d);
    return ok;
}

/* what research_grade says at /aim and in the report group of a route, next to what the quadrature itself established */
static int read_research_grade(const char *path, const char *report_group, int32_t *rg_aim, int32_t *rg_report,
                               int32_t *converged, int32_t *topology_ok)
{
    hid_t f = H5Fopen(path, H5F_ACC_RDONLY, H5P_DEFAULT);
    hid_t ga = f >= 0 ? H5Gopen2(f, "aim", H5P_DEFAULT) : -1;
    hid_t gr = f >= 0 ? H5Gopen2(f, report_group, H5P_DEFAULT) : -1;
    const int ok = ga >= 0 && gr >= 0 && rd_i32(ga, "research_grade", rg_aim) && rd_i32(gr, "research_grade", rg_report) &&
                   rd_i32(gr, "quadrature_converged", converged) && rd_i32(gr, "topology_count_consistency_ok", topology_ok);
    if (gr >= 0) H5Gclose(gr);
    if (ga >= 0) H5Gclose(ga);
    if (f >= 0) H5Fclose(f);
    return ok;
}

#ifdef AIM_CLI_BIN_PATH
/* the producer's electron count of a periodic fixture, moved by delta (a count that the samples do not integrate to) */
static int shift_periodic_count(const char *path, double delta)
{
    hid_t f = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t d = f >= 0 ? H5Dopen2(f, "periodic/nelec", H5P_DEFAULT) : -1;
    double v = NAN;
    int ok = d >= 0 && H5Dread(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v) >= 0;
    v += delta;
    ok = ok && H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v) >= 0;
    if (d >= 0) H5Dclose(d);
    if (f >= 0) H5Fclose(f);
    return ok;
}
#endif

/* ---------------------------------------------------------------- the fixtures */

/* periodic cell: a cubic cell of edge LP on an NP^3 mesh, one nucleus at XN that every node misses by a third of a step or more */
enum { NP = 24 };
static const double LP = 6.0;
static const double XN[3] = {3.0 + 0.3 * 0.25, 3.0 + 0.2 * 0.25, 3.0 - 0.4 * 0.25};

static double gaussian_lattice(double x, double y, double z)
{
    double v = 0.05;
    for (int a = -1; a <= 1; ++a)
        for (int b = -1; b <= 1; ++b)
            for (int c = -1; c <= 1; ++c) {
                const double dx = x - (XN[0] + a * LP), dy = y - (XN[1] + b * LP), dz = z - (XN[2] + c * LP);
                v += 0.4 * exp(-0.5 * (dx * dx + dy * dy + dz * dz));
            }
    return v;
}

/* what[0]: the Gaussian lattice (one attractor, three bond, three ring, one cage point on the torus), what[1]: a plane wave,
 * 4 + cos(2 pi x / L), which has no isolated critical point and so no attractor */
static int write_periodic(const char *path, int plane_wave, double *samples_out)
{
    const double h = LP / (double)NP;
    double *rho = (double *)malloc((size_t)NP * NP * NP * sizeof(double));
    if (!rho) return 0;
    double sum = 0.0;
    for (int i = 0; i < NP; ++i)
        for (int j = 0; j < NP; ++j)
            for (int k = 0; k < NP; ++k) {
                const double v = plane_wave ? 4.0 + cos(2.0 * acos(-1.0) * (double)i / (double)NP)
                                            : gaussian_lattice(i * h, j * h, k * h);
                rho[((size_t)i * NP + j) * NP + k] = v;
                sum += v;
            }
    const double nelec = sum * (LP * LP * LP) / (double)(NP * NP * NP);
    const double lat[9] = {LP, 0.0, 0.0, 0.0, LP, 0.0, 0.0, 0.0, LP};
    const int32_t mesh[3] = {NP, NP, NP};
    remove(path);
    /* the file format of the container (the CLI checks it): HDF5 1.10 objects, and the tags that aim writes */
    hid_t fapl = H5Pcreate(H5P_FILE_ACCESS);
    if (fapl >= 0) (void)H5Pset_libver_bounds(fapl, H5F_LIBVER_V110, H5F_LIBVER_V110);
    hid_t fid = fapl >= 0 ? H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, fapl) : -1;
    if (fapl >= 0) H5Pclose(fapl);
    int ok = fid >= 0 && put_str_attr(fid, "format", "aim_h5") && put_str_attr(fid, "hdf5_libver", "v110") &&
             put_str_attr(fid, "hdf5_libver_high", "v110");
    hid_t gg = ok ? H5Gcreate2(fid, "geometry", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    hid_t gs = ok ? H5Gcreate2(fid, "system", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    hid_t gp = ok ? H5Gcreate2(fid, "periodic", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (gg >= 0 && gs >= 0 && gp >= 0) {
        const hsize_t d1[1] = {1}, d13[2] = {1, 3}, d33[2] = {3, 3}, d3[1] = {3}, dg[3] = {NP, NP, NP};
        const double Z = 1.0;
        ok = put_i32(gg, "n_atoms", 1) && put_f64_arr(gg, "atomic_numbers", 1, d1, &Z) &&
             put_f64_arr(gg, "nuclear_charges", 1, d1, &Z) && put_f64_arr(gg, "coordinates_bohr", 2, d13, XN) &&
             put_f64(gs, "n_electrons", nelec) && put_str(gp, "source_schema", "synthetic_test") &&
             put_f64_arr(gp, "lattice_vectors_bohr", 2, d33, lat) && put_i32_arr(gp, "mesh", 1, d3, mesh) &&
             put_f64(gp, "nelec", nelec) && put_i32(gp, "nelec_source_reported", 1) &&
             put_f64_arr(gp, "rho_grid", 3, dg, rho);
    } else {
        ok = 0;
    }
    if (gp >= 0) H5Gclose(gp);
    if (gs >= 0) H5Gclose(gs);
    if (gg >= 0) H5Gclose(gg);
    if (fid >= 0) H5Fclose(fid);
    if (samples_out) memcpy(samples_out, rho, (size_t)NP * NP * NP * sizeof(double));
    free(rho);
    return ok;
}

/* isolated box: two Gaussians on the axis of an NU^3 box, the nuclei of an H2-like molecule at z = -1 and +1 */
enum { NU = 24 };

static int write_box(const char *path)
{
    const int32_t m3[3] = {NU, NU, NU};
    const double hstep = 0.5, orig[3] = {-5.75, -5.75, -5.75};
    const double axes[9] = {hstep, 0.0, 0.0, 0.0, hstep, 0.0, 0.0, 0.0, hstep};
    double *v = (double *)malloc((size_t)NU * NU * NU * sizeof(double));
    if (!v) return 0;
    double trap = 0.0;
    for (int ix = 0; ix < NU; ++ix) {
        const double wx = (ix == 0 || ix == NU - 1) ? 0.5 : 1.0, x = orig[0] + ix * hstep;
        for (int iy = 0; iy < NU; ++iy) {
            const double wy = (iy == 0 || iy == NU - 1) ? 0.5 : 1.0, y = orig[1] + iy * hstep;
            for (int iz = 0; iz < NU; ++iz) {
                const double wz = (iz == 0 || iz == NU - 1) ? 0.5 : 1.0, z = orig[2] + iz * hstep;
                const double r1 = x * x + y * y + (z + 1.0) * (z + 1.0), r2 = x * x + y * y + (z - 1.0) * (z - 1.0);
                const double val = 0.35 * exp(-0.85 * r1) + 0.35 * exp(-0.85 * r2);
                v[((size_t)ix * NU + iy) * NU + iz] = val;
                trap += wx * wy * wz * val;
            }
        }
    }
    trap *= hstep * hstep * hstep;
    remove(path);
    int ok = aim_h5_write_uniform_grid(path, m3, orig, axes, v, trap, 1) == AIM_OK;
    free(v);
    if (!ok) return 0;
    const double Z[2] = {1.0, 1.0}, xyz[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
    hid_t f = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    hid_t gg = f >= 0 ? H5Gopen2(f, "geometry", H5P_DEFAULT) : -1;
    ok = 0;
    if (gg >= 0) {
        const hsize_t d2[1] = {2}, d23[2] = {2, 3};
        if (H5Lexists(gg, "n_atoms", H5P_DEFAULT) > 0) H5Ldelete(gg, "n_atoms", H5P_DEFAULT);
        ok = put_i32(gg, "n_atoms", 2) && put_f64_arr(gg, "atomic_numbers", 1, d2, Z) &&
             put_f64_arr(gg, "nuclear_charges", 1, d2, Z) && put_f64_arr(gg, "coordinates_bohr", 2, d23, xyz);
        H5Gclose(gg);
    }
    if (f >= 0) H5Fclose(f);
    return ok;
}

/* ---------------------------------------------------------------- the measurement, from the samples */

static size_t at(int i, int j, int k)
{
    const int a = ((i % NP) + NP) % NP, b = ((j % NP) + NP) % NP, c = ((k % NP) + NP) % NP;
    return ((size_t)a * NP + b) * NP + c;
}

/* The cubic B-spline whose coefficients are the samples, at a node: the (1,4,1)/6 weights of the three axes on the 27 samples
 * around it. The largest |value - sample| / |sample| over the 8 nodes of the cell of the nucleus, and the signed figure at the
 * nearest node, with the nearest node. */
static void expected_mismatch(const double *rho, double *rel_max_out, double *rel_nearest_out, double *abs_max_out)
{
    const double h = LP / (double)NP;
    double u[3];
    for (int d = 0; d < 3; ++d) u[d] = XN[d] / h;
    const int base[3] = {(int)floor(u[0]), (int)floor(u[1]), (int)floor(u[2])};
    const int near_[3] = {(int)floor(u[0] + 0.5), (int)floor(u[1] + 0.5), (int)floor(u[2] + 0.5)};
    static const double w[3] = {1.0 / 6.0, 4.0 / 6.0, 1.0 / 6.0};
    double rel_max = 0.0, abs_max = 0.0, rel_nearest = NAN;
    for (int c = 0; c < 8; ++c) {
        const int i = base[0] + (c & 1), j = base[1] + ((c >> 1) & 1), k = base[2] + ((c >> 2) & 1);
        double ev = 0.0;
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                for (int e = 0; e < 3; ++e) ev += w[a] * w[b] * w[e] * rho[at(i + a - 1, j + b - 1, k + e - 1)];
        const double s = rho[at(i, j, k)], diff = ev - s;
        if (fabs(diff) / fabs(s) > rel_max) rel_max = fabs(diff) / fabs(s);
        if (fabs(diff) > abs_max) abs_max = fabs(diff);
        if (i == near_[0] && j == near_[1] && k == near_[2]) rel_nearest = diff / fabs(s);
    }
    *rel_max_out = rel_max;
    *rel_nearest_out = rel_nearest;
    *abs_max_out = abs_max;
}

/* ---------------------------------------------------------------- the CLI (when the test has its path) */

#ifdef AIM_CLI_BIN_PATH
static int run_logged(const char *cmd, const char *out, const char *err)
{
    char full[8192];
    snprintf(full, sizeof(full), "%s >\"%s\" 2>\"%s\"", cmd, out, err);
    const int st = system(full);
#if !defined(_WIN32)
    return WIFEXITED(st) ? WEXITSTATUS(st) : -1;
#else
    return st;
#endif
}

static char *slurp(const char *path)
{
    FILE *fp = fopen(path, "rb");
    if (!fp) return NULL;
    char *buf = (char *)calloc(1u << 17, 1u);
    if (buf) {
        const size_t n = fread(buf, 1u, (1u << 17) - 1u, fp);
        buf[n] = '\0';
    }
    fclose(fp);
    return buf;
}

/* the line of text that starts at the first occurrence of key (up to the end of the line) */
static const char *line_with(const char *text, const char *key, char *line, size_t cap)
{
    const char *p = text ? strstr(text, key) : NULL;
    if (!p) return NULL;
    size_t n = 0;
    while (p[n] && p[n] != '\n' && n + 1u < cap) { line[n] = p[n]; ++n; }
    line[n] = '\0';
    return line;
}
#endif

/* ---------------------------------------------------------------- */

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    char per[512], box[512], pw[512], out_json[512], out_container[512];
    snprintf(per, sizeof(per), "%s/grid_route_periodic.aimh5", AIM_BINARY_DIR);
    snprintf(box, sizeof(box), "%s/grid_route_box.aimh5", AIM_BINARY_DIR);
    snprintf(pw, sizeof(pw), "%s/grid_route_planewave.aimh5", AIM_BINARY_DIR);
    snprintf(out_json, sizeof(out_json), "%s/grid_route_run.json", AIM_BINARY_DIR);
    snprintf(out_container, sizeof(out_container), "%s/grid_route_container.json", AIM_BINARY_DIR);

    /* 1. the periodic Gaussian lattice */
    static double samples[NP * NP * NP];
    CHECK(write_periodic(per, 0, samples), "write the periodic fixture");
    aim_h5_grid_route r;
    CHECK(aim_h5_read_grid_route(per, &r) == AIM_ERR_UNSUPPORTED && !r.present, "a file before any run has no route record");
    int32_t n_cps = 0, n_bas = 0;
    int32_t rc = aim_h5_run_project(ctx, per, AIM_H5_BIE_OFF, 0, &n_cps, &n_bas);
    CHECK(rc == AIM_ERR_CONVERGE, "the periodic route returns AIM_ERR_CONVERGE while B18 is open: rc = %d", (int)rc);
    CHECK(n_bas >= 1, "the periodic run integrated basins: %d", (int)n_bas);
    CHECK(aim_h5_read_grid_route(per, &r) == AIM_OK && r.present, "the periodic run wrote /aim/route");
    CHECK(strcmp(r.route, "periodic_scalar") == 0 && strcmp(r.status, "experimental") == 0 &&
              strcmp(r.release, AIM_VERSION_STRING) == 0 && strcmp(r.blockers, "B18,B19") == 0 && r.b18 == 1 && r.b19 == 1,
          "periodic record: route %s status %s release %s blockers %s b18 %d b19 %d", r.route, r.status, r.release,
          r.blockers, (int)r.b18, (int)r.b19);
    CHECK(rc != AIM_OK, "the record claims B18 only for a run that did not return AIM_OK");
    CHECK(strstr(r.summary, "EXPERIMENTAL in aim " AIM_VERSION_STRING) != NULL && strstr(r.summary, "B18") != NULL &&
              strstr(r.summary, "B19") != NULL && strstr(r.summary, "not qualified") != NULL &&
              strstr(r.summary, "Not evaluated") != NULL,
          "the summary says what it must:\n%s", r.summary);
    /* B18: the exhaustive flag is the unmet criterion of this run, and the only one */
    CHECK(strncmp(r.unmet, "topology_search_exhaustive = 0", 30) == 0 && strchr(r.unmet, ';') == NULL,
          "the unmet criteria of B18 are the exhaustive flag alone:\n%s", r.unmet);
    /* B19: the mismatch of the evaluator with the samples at the nucleus, measured, and equal to the one from the samples */
    double rel_max = 0.0, rel_nearest = 0.0, abs_max = 0.0;
    expected_mismatch(samples, &rel_max, &rel_nearest, &abs_max);
    CHECK(rel_max > 1e-3, "the fixture is resolved at 0.25 bohr but the filter still moves a node by 1e-3: %.3e", rel_max);
    CHECK(r.nuclear_evaluated == 1 && r.nuclear_atom == 0 && fabs(r.nuclear_relative_max - rel_max) <= 1e-9 * rel_max &&
              fabs(r.nuclear_absolute_max - abs_max) <= 1e-9 * abs_max,
          "nuclear mismatch: reported %.12e (%.12e e/bohr^3) against %.12e (%.12e) from the samples",
          r.nuclear_relative_max, r.nuclear_absolute_max, rel_max, abs_max);
    CHECK(fabs(r.grid_minus_count) < 1e-9, "the grid integrates to the count that the producer gave: %.3e", r.grid_minus_count);
    /* A stored historical release value remains a stored historical value when read. */
    {
        hid_t f = H5Fopen(per, H5F_ACC_RDWR, H5P_DEFAULT);
        hid_t g = f >= 0 ? H5Gopen2(f, "aim/route", H5P_DEFAULT) : -1;
        const int wrote_old_release = g >= 0 && rewrite_str(g, "release", "0.0.2");
        if (g >= 0) H5Gclose(g);
        if (f >= 0) H5Fclose(f);
        CHECK(wrote_old_release && aim_h5_read_grid_route(per, &r) == AIM_OK && strcmp(r.release, "0.0.2") == 0,
              "the reader preserves the release recorded by an older route file");
    }
    {
        double near_dataset[1] = {NAN};
        hid_t f = H5Fopen(per, H5F_ACC_RDONLY, H5P_DEFAULT);
        hid_t g = f >= 0 ? H5Gopen2(f, "aim/route", H5P_DEFAULT) : -1;
        const int arr_ok = g >= 0 && rd_f64_arr(g, "nuclear_mismatch_relative_nearest_node", near_dataset, 1);
        CHECK(arr_ok && fabs(near_dataset[0] - rel_nearest) <= 1e-9 * fabs(rel_nearest),
              "signed mismatch at the nearest node: file %.12e, samples %.12e", near_dataset[0], rel_nearest);
        if (g >= 0) H5Gclose(g);
        /* next to the populations, and /aim/status keeps its vocabulary */
        hid_t gb = f >= 0 ? H5Gopen2(f, "aim/basins", H5P_DEFAULT) : -1;
        char flag[512] = "", status[64] = "";
        CHECK(gb >= 0 && rd_str(gb, "route_status", flag, sizeof(flag)) &&
                  strstr(flag, "experimental in aim " AIM_VERSION_STRING) != NULL &&
                  strstr(flag, "B18,B19") != NULL,
              "/aim/basins/route_status: \"%s\"", flag);
        hid_t ga = f >= 0 ? H5Gopen2(f, "aim", H5P_DEFAULT) : -1;
        CHECK(ga >= 0 && rd_str(ga, "status", status, sizeof(status)) && strcmp(status, "completed_with_warning") == 0,
              "/aim/status: \"%s\"", status);
        if (ga >= 0) H5Gclose(ga);
        if (gb >= 0) H5Gclose(gb);
        if (f >= 0) H5Fclose(f);
    }
    /* the shipped evaluator at the node of the nucleus' cell nearest to it is the one the samples give, and not the sample */
    {
        const double h = LP / (double)NP;
        const int ni = (int)floor(XN[0] / h + 0.5), nj = (int)floor(XN[1] / h + 0.5), nk = (int)floor(XN[2] / h + 0.5);
        const double node[3] = {ni * h, nj * h, nk * h};
        double ev = 0.0;
        CHECK(aim_h5_eval_periodic_density(per, 1, node, 0, &ev, NULL, NULL) == AIM_OK, "evaluator at the node");
        const double s = samples[at(ni, nj, nk)];
        CHECK(fabs((ev - s) / s - rel_nearest) <= 1e-9 * fabs(rel_nearest) && fabs(ev - s) > 1e-3 * s,
              "the evaluator at the nearest node (%.12e) is not the sample (%.12e): B19", ev, s);
    }
    /* research_grade is 0 although this clean cell's quadrature converged and its topology is consistent */
    {
        int32_t rg_aim = -1, rg_rep = -1, conv = 0, topo = 0;
        CHECK(read_research_grade(per, "aim/basins/periodic", &rg_aim, &rg_rep, &conv, &topo),
              "read research_grade of the periodic result");
        CHECK(rg_aim == 0 && rg_rep == 0 && conv == 1 && topo == 1,
              "periodic: research_grade /aim %d, report %d (experimental route), quadrature_converged %d, topology %d",
              (int)rg_aim, (int)rg_rep, (int)conv, (int)topo);
    }
    /* the container JSON carries the record, and the flag next to the basins */
    CHECK(aim_convert_container(per, out_container) == AIM_OK, "container JSON of the periodic result");
    {
        FILE *fp = fopen(out_container, "rb");
        char *txt = fp ? (char *)calloc(1u << 17, 1u) : NULL;
        if (fp && txt) { const size_t n = fread(txt, 1u, (1u << 17) - 1u, fp); txt[n] = '\0'; }
        if (fp) fclose(fp);
        CHECK(txt && strstr(txt, "\"grid_route\"") != NULL && strstr(txt, "\"blockers\": \"B18,B19\"") != NULL &&
                  strstr(txt, "\"status\": \"experimental\"") != NULL && strstr(txt, "\"route_status\": \"experimental\"") != NULL &&
                  strstr(txt, "\"nuclear_evaluated\": 1") != NULL,
              "the container JSON carries the route record and the flag next to the basins");
        free(txt);
    }

    /* 2. the isolated box: AIM_OK, B19 only */
    CHECK(write_box(box), "write the box fixture");
    n_cps = n_bas = 0;
    rc = aim_h5_run_project(ctx, box, AIM_H5_BIE_OFF, 0, &n_cps, &n_bas);
    CHECK(rc == AIM_OK && n_bas == 2, "the box run: rc %d, %d basins", (int)rc, (int)n_bas);
    CHECK(aim_h5_read_grid_route(box, &r) == AIM_OK && strcmp(r.route, "uniform_grid_scalar") == 0 &&
              strcmp(r.status, "experimental") == 0 && strcmp(r.blockers, "B19") == 0 && r.b18 == 0 && r.b19 == 1 &&
              r.unmet[0] == '\0' && strstr(r.summary, "B18") == NULL && strstr(r.summary, "B19") != NULL &&
              r.nuclear_evaluated == 1 && r.nuclear_atom >= 0 && r.nuclear_relative_max > 0.0 && isfinite(r.nuclear_absolute_max) &&
              isnan(r.grid_minus_count),
          "the box record: route %s blockers %s b18 %d\n%s", r.route, r.blockers, (int)r.b18, r.summary);
    {
        int32_t rg_aim = -1, rg_rep = -1, conv = 0, topo = 0;
        CHECK(read_research_grade(box, "aim/basins/uniform_grid", &rg_aim, &rg_rep, &conv, &topo),
              "read research_grade of the box result");
        CHECK(rg_aim == 0 && rg_rep == 0 && conv == 1 && topo == 1,
              "box: research_grade /aim %d, report %d (experimental route), quadrature_converged %d, topology %d",
              (int)rg_aim, (int)rg_rep, (int)conv, (int)topo);
    }

    /* 3. a field with no attractor: the record is written on that exit too */
    CHECK(write_periodic(pw, 1, NULL), "write the plane wave");
    n_cps = n_bas = 0;
    rc = aim_h5_run_project(ctx, pw, AIM_H5_BIE_OFF, 0, &n_cps, &n_bas);
    CHECK(rc == AIM_ERR_CONVERGE && n_bas == 0, "the plane wave has no attractor: rc %d, %d basins", (int)rc, (int)n_bas);
    CHECK(aim_h5_read_grid_route(pw, &r) == AIM_OK && strcmp(r.blockers, "B18,B19") == 0 &&
              strstr(r.unmet, "attractors = 0") != NULL && strstr(r.unmet, "topology_search_exhaustive = 0") != NULL,
          "the record of a run without basins:\n%s", r.unmet);

#ifdef AIM_CLI_BIN_PATH
    /* 4. the CLI */
    {
        const char *bin = AIM_CLI_BIN_PATH;
        char cmd[4096], so[512], se[512], out_h5[512], line[4096];
        snprintf(so, sizeof(so), "%s/grid_route_stdout.log", AIM_BINARY_DIR);
        snprintf(se, sizeof(se), "%s/grid_route_stderr.log", AIM_BINARY_DIR);
        snprintf(out_h5, sizeof(out_h5), "%s/grid_route_cli_out.aimh5", AIM_BINARY_DIR);
        CHECK(write_periodic(per, 0, NULL), "rewrite the periodic fixture for the CLI");
        remove(out_h5);
        remove(out_json);
        snprintf(cmd, sizeof(cmd),
                 "\"%s\" run --in-h5 \"%s\" --out-aimh5 \"%s\" --json \"%s\" --bie off --ints 0 --cpus %d -q", bin, per, out_h5,
                 out_json, (int)AIM_TEST_THREAD_COUNT);
        const int crc = run_logged(cmd, so, se);
        char *out = slurp(so), *err = slurp(se);
        CHECK(out && err, "read the logs");
        CHECK(crc == 0, "aim run on the periodic cell: exit %d\n%s", crc, err);
        CHECK(line_with(out, "  ROUTE ", line, sizeof(line)) != NULL &&
                  strstr(line, "EXPERIMENTAL in aim " AIM_VERSION_STRING) != NULL &&
                  strstr(line, "B18,B19") != NULL && strstr(line, "periodic_scalar") != NULL && strstr(line, "not qualified") != NULL,
              "the summary has the ROUTE line:\n%s", out);
        CHECK(strstr(out, "run_rc=-6") != NULL, "the FILE line still says run_rc=-6:\n%s", out);
        CHECK(strstr(err, "NOTICE [EXPERIMENTAL ROUTE]:") != NULL && strstr(err, "CARTOON MODE") == NULL,
              "the notice names the route, not the Gaussian density fit:\n%s", err);
        free(out);
        free(err);
        char *js = slurp(out_json);
        CHECK(js && strstr(js, "\"grid_route\": {\"route\": \"periodic_scalar\", \"status\": \"experimental\", \"release\": \"" AIM_VERSION_STRING "\", "
                               "\"blockers\": \"B18,B19\"") != NULL &&
                  strstr(js, "\"status\": \"completed_with_warning\"") != NULL,
              "the JSON of the run carries the record and keeps its status vocabulary:\n%s", js ? js : "(none)");
        free(js);
        /* the audit of an experimental route: it checks what it can, and ends in partial (exit 0), never passed */
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\"", bin, out_h5);
        const int arc = run_logged(cmd, so, se);
        out = slurp(so);
        CHECK(out && arc == 0 && strstr(out, "route=periodic_scalar") != NULL && strstr(out, "route_status=experimental") != NULL &&
                  strstr(out, "blockers=B18,B19") != NULL && strstr(out, "dN=") != NULL &&
                  strstr(out, "reason=experimental_grid_route") != NULL && strstr(out, "unresolved=experimental_grid_route") != NULL &&
                  strstr(out, "status=partial") != NULL && strstr(out, "status=passed") == NULL &&
                  strstr(out, "status=failed") == NULL && strstr(out, "non_research_df_only") == NULL,
              "the audit checks, names the route and ends in partial with exit 0 (exit %d):\n%s", arc, out ? out : "(none)");
        free(out);
        /* A legacy periodic file without /aim/route has unknown provenance, not a guessed release. */
        CHECK(delete_route_record(out_h5), "remove /aim/route to model an older saved result");
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\"", bin, out_h5);
        const int legacy_rc = run_logged(cmd, so, se);
        out = slurp(so);
        CHECK(out && legacy_rc == 0 && strstr(out, "route=periodic_scalar") != NULL &&
                  strstr(out, "release=unknown") != NULL && strstr(out, "release=0.0.2") == NULL,
              "a route-less legacy file reports unknown release provenance (exit %d):\n%s", legacy_rc, out ? out : "(none)");
        free(out);
        /* a population that misses the producer's electron count is a mismatch: failed, exit 1, label or not */
        {
            char bad[512], bad_out[512];
            snprintf(bad, sizeof(bad), "%s/grid_route_cli_bad_in.aimh5", AIM_BINARY_DIR);
            snprintf(bad_out, sizeof(bad_out), "%s/grid_route_cli_bad.aimh5", AIM_BINARY_DIR);
            CHECK(write_periodic(bad, 0, NULL) && shift_periodic_count(bad, 0.5), "a periodic fixture whose count is 0.5 e too high");
            remove(bad_out);
            snprintf(cmd, sizeof(cmd), "\"%s\" run --in-h5 \"%s\" --out-aimh5 \"%s\" --bie off --ints 0 --cpus %d -q", bin, bad,
                     bad_out, (int)AIM_TEST_THREAD_COUNT);
            CHECK(run_logged(cmd, so, se) == 0, "aim run on the fixture with the wrong count");
            snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\"", bin, bad_out);
            const int brc = run_logged(cmd, so, se);
            out = slurp(so);
            CHECK(out && brc == 1 && strstr(out, "route=periodic_scalar") != NULL && strstr(out, "unresolved=experimental_grid_route") != NULL &&
                      strstr(out, "status=failed") != NULL && strstr(out, "status=partial") == NULL &&
                      strstr(out, "status=passed") == NULL,
                  "a mismatch of the count fails the audit, with the route named, exit 1 (exit %d):\n%s", brc, out ? out : "(none)");
            free(out);
            remove(bad);
            remove(bad_out);
        }

        /* the box, through the CLI: B19 only */
        snprintf(out_h5, sizeof(out_h5), "%s/grid_route_cli_box.aimh5", AIM_BINARY_DIR);
        CHECK(write_box(box), "rewrite the box fixture");
        remove(out_h5);
        snprintf(cmd, sizeof(cmd), "\"%s\" run --in-h5 \"%s\" --out-aimh5 \"%s\" --bie off --ints 0 --cpus %d -q", bin, box,
                 out_h5, (int)AIM_TEST_THREAD_COUNT);
        CHECK(run_logged(cmd, so, se) == 0, "aim run on the box");
        out = slurp(so);
        err = slurp(se);
        CHECK(out && err && line_with(out, "  ROUTE ", line, sizeof(line)) != NULL &&
                  strstr(line, "uniform_grid_scalar") != NULL && strstr(line, "blockers B19)") != NULL && strstr(line, "B18") == NULL &&
                  strstr(out, "run_rc=0") != NULL && strstr(err, "NOTICE [EXPERIMENTAL ROUTE]:") != NULL,
              "the box summary: B19 only, run_rc 0:\n%s\n%s", out ? out : "", err ? err : "");
        free(out);
        free(err);
        /* its audit: the box has no reader of its electron count in the audit, which is unresolved and not a mismatch */
        snprintf(cmd, sizeof(cmd), "\"%s\" verify --audit \"%s\"", bin, out_h5);
        const int xrc = run_logged(cmd, so, se);
        out = slurp(so);
        CHECK(out && xrc == 0 && strstr(out, "route=uniform_grid_scalar") != NULL && strstr(out, "blockers=B19") != NULL &&
                  strstr(out, "domain=uniform_grid") != NULL && strstr(out, "reason=experimental_grid_route") != NULL &&
                  strstr(out, "unresolved=experimental_grid_route,reference_electron_count") != NULL &&
                  strstr(out, "status=partial") != NULL && strstr(out, "status=passed") == NULL && strstr(out, "status=failed") == NULL,
              "the box audit ends in partial with exit 0 (exit %d):\n%s", xrc, out ? out : "(none)");
        free(out);

        /* a run without basins cannot collect its summary; the notice comes before it */
        snprintf(out_h5, sizeof(out_h5), "%s/grid_route_cli_pw.aimh5", AIM_BINARY_DIR);
        CHECK(write_periodic(pw, 1, NULL), "rewrite the plane wave");
        remove(out_h5);
        snprintf(cmd, sizeof(cmd), "\"%s\" run --in-h5 \"%s\" --out-aimh5 \"%s\" --bie off --ints 0 --cpus %d -q", bin, pw,
                 out_h5, (int)AIM_TEST_THREAD_COUNT);
        (void)run_logged(cmd, so, se);
        err = slurp(se);
        CHECK(err && strstr(err, "NOTICE [EXPERIMENTAL ROUTE]:") != NULL && strstr(err, "attractors = 0") != NULL,
              "a run without basins still prints the notice:\n%s", err ? err : "(none)");
        free(err);
    }
#endif

    aim_ctx_destroy(ctx);
    remove(per);
    remove(box);
    remove(pw);
    remove(out_json);
    remove(out_container);
    printf("PASS: density-grid routes in aim %s are experimental and say so (B18, B19)\n", AIM_VERSION_STRING);
    return 0;
}
#endif
