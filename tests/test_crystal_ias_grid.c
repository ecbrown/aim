/*
 * test_crystal_ias_grid.c -- Three-mode periodic crystal IAS (voronoi_polish / voronoi_only /
 *                            owner_grid) on Bloch crystals and periodic .aimh5 fields, plus
 *                            isolated /fields/uniform_grid C2 cubic B-spline derivatives,
 *                            Poincare-Hopf topology (chi = 1), and zero-flux basin closure.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef AIM_HAVE_HDF5
#  include <hdf5.h>

static int ugrid_put_str_attr(hid_t loc, const char *name, const char *val)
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

static int ugrid_put_i32_scalar(hid_t loc, const char *name, int32_t v)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t d = H5Dcreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v) >= 0;
    if (d >= 0) H5Dclose(d);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int ugrid_put_f64_scalar(hid_t loc, const char *name, double v)
{
    hid_t sid = H5Screate(H5S_SCALAR);
    hid_t d = H5Dcreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, &v) >= 0;
    if (d >= 0) H5Dclose(d);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int ugrid_put_f64_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const double *buf)
{
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    hid_t d = H5Dcreate2(loc, name, H5T_IEEE_F64LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
    if (d >= 0) H5Dclose(d);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int ugrid_put_i32_arr(hid_t loc, const char *name, int rank, const hsize_t *dims, const int32_t *buf)
{
    hid_t sid = H5Screate_simple(rank, dims, NULL);
    hid_t d = H5Dcreate2(loc, name, H5T_STD_I32LE, sid, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    int ok = d >= 0 && H5Dwrite(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, buf) >= 0;
    if (d >= 0) H5Dclose(d);
    if (sid >= 0) H5Sclose(sid);
    return ok;
}

static int ugrid_read_i32_scalar(hid_t loc, const char *name, int32_t *out)
{
    hid_t d = H5Dopen2(loc, name, H5P_DEFAULT);
    int ok = d >= 0 && H5Dread(d, H5T_NATIVE_INT32, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) >= 0;
    if (d >= 0) H5Dclose(d);
    return ok;
}

static int ugrid_put_str_scalar(hid_t loc, const char *name, const char *value)
{
    if (H5Lexists(loc, name, H5P_DEFAULT) > 0) (void)H5Ldelete(loc, name, H5P_DEFAULT);
    char value_buf[64] = {0};
    (void)snprintf(value_buf, sizeof(value_buf), "%s", value ? value : "");
    hid_t type = H5Tcopy(H5T_C_S1);
    hid_t space = H5Screate(H5S_SCALAR);
    int ok = type >= 0 && space >= 0 && H5Tset_size(type, 64u) >= 0 &&
             H5Tset_strpad(type, H5T_STR_NULLTERM) >= 0;
    hid_t dset = ok ? H5Dcreate2(loc, name, type, space, H5P_DEFAULT, H5P_DEFAULT,
                                 H5P_DEFAULT) : -1;
    ok = dset >= 0 && H5Dwrite(dset, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, value_buf) >= 0;
    if (dset >= 0) H5Dclose(dset);
    if (space >= 0) H5Sclose(space);
    if (type >= 0) H5Tclose(type);
    return ok;
}

static int ugrid_read_str_scalar(hid_t loc, const char *name, char *out, size_t cap)
{
    hid_t d = H5Dopen2(loc, name, H5P_DEFAULT);
    hid_t type = H5Tcopy(H5T_C_S1);
    int ok = d >= 0 && type >= 0 && H5Tset_size(type, cap) >= 0 &&
             H5Dread(d, type, H5S_ALL, H5S_ALL, H5P_DEFAULT, out) >= 0;
    if (ok) out[cap - 1u] = '\0';
    if (type >= 0) H5Tclose(type);
    if (d >= 0) H5Dclose(d);
    return ok;
}

static int write_periodic_heteroatomic_h5(const char *path)
{
    enum { N = 16 };
    const double L = 12.0;
    const double lat[9] = {L, 0.0, 0.0,  0.0, L, 0.0,  0.0, 0.0, L};
    const int32_t mesh[3] = {N, N, N};
    const double Z[2] = {3.0, 1.0};
    const double coords[6] = {0.25 * L, 0.5 * L, 0.5 * L,  0.75 * L, 0.5 * L, 0.5 * L};
    double *rho = (double *)malloc((size_t)N * N * N * sizeof(double));
    if (!rho) return 0;

    double sum = 0.0;
    for (int i0 = 0; i0 < N; ++i0) {
        double x = L * ((double)i0 / (double)N);
        for (int i1 = 0; i1 < N; ++i1) {
            double y = L * ((double)i1 / (double)N);
            for (int i2 = 0; i2 < N; ++i2) {
                double z = L * ((double)i2 / (double)N);
                double val = 0.02;
                for (int s0 = -1; s0 <= 1; ++s0) {
                    for (int s1 = -1; s1 <= 1; ++s1) {
                        for (int s2 = -1; s2 <= 1; ++s2) {
                            double dx0 = x - (coords[0] + (double)s0 * L);
                            double dy0 = y - (coords[1] + (double)s1 * L);
                            double dz0 = z - (coords[2] + (double)s2 * L);
                            double dx1 = x - (coords[3] + (double)s0 * L);
                            double dy1 = y - (coords[4] + (double)s1 * L);
                            double dz1 = z - (coords[5] + (double)s2 * L);
                            val += 0.45 * exp(-0.35 * (dx0 * dx0 + dy0 * dy0 + dz0 * dz0));
                            val += 0.25 * exp(-0.45 * (dx1 * dx1 + dy1 * dy1 + dz1 * dz1));
                        }
                    }
                }
                rho[(size_t)(i0 * N + i1) * N + i2] = val;
                sum += val;
            }
        }
    }
    const double nelec = sum * (L * L * L) / (double)(N * N * N);

    hid_t fid = H5Fcreate(path, H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    int ok = fid >= 0 && ugrid_put_str_attr(fid, "format", "aim_h5");
    hid_t gg = ok ? H5Gcreate2(fid, "geometry", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    hid_t gs = ok ? H5Gcreate2(fid, "system", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    hid_t gp = ok ? H5Gcreate2(fid, "periodic", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT) : -1;
    if (gg >= 0 && gs >= 0 && gp >= 0) {
        hsize_t d2[1] = {2}, d23[2] = {2, 3}, d33[2] = {3, 3}, d3[1] = {3}, dg[3] = {N, N, N};
        ok = ugrid_put_i32_scalar(gg, "n_atoms", 2) &&
             ugrid_put_f64_arr(gg, "atomic_numbers", 1, d2, Z) &&
             ugrid_put_f64_arr(gg, "nuclear_charges", 1, d2, Z) &&
             ugrid_put_f64_arr(gg, "coordinates_bohr", 2, d23, coords) &&
             ugrid_put_f64_scalar(gs, "n_electrons", nelec) &&
             ugrid_put_str_scalar(gp, "source_schema", "synthetic_test") &&
             ugrid_put_f64_arr(gp, "lattice_vectors_bohr", 2, d33, lat) &&
             ugrid_put_i32_arr(gp, "mesh", 1, d3, mesh) &&
             ugrid_put_f64_scalar(gp, "nelec", nelec) &&
             ugrid_put_i32_scalar(gp, "nelec_source_reported", 1) &&
             ugrid_put_f64_arr(gp, "rho_grid", 3, dg, rho);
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

static int seed_isolated_h2_geometry(const char *path)
{
    const double Z[2] = {1.0, 1.0};
    const double coords[6] = {0.0, 0.0, -1.0,  0.0, 0.0, 1.0};
    hid_t f = H5Fopen(path, H5F_ACC_RDWR, H5P_DEFAULT);
    if (f < 0) return 0;
    hid_t gg = H5Gopen2(f, "geometry", H5P_DEFAULT);
    int ok = 0;
    if (gg >= 0) {
        if (H5Lexists(gg, "n_atoms", H5P_DEFAULT) > 0) H5Ldelete(gg, "n_atoms", H5P_DEFAULT);
        hsize_t d2[1] = {2}, d23[2] = {2, 3};
        ok = ugrid_put_i32_scalar(gg, "n_atoms", 2) &&
             ugrid_put_f64_arr(gg, "atomic_numbers", 1, d2, Z) &&
             ugrid_put_f64_arr(gg, "nuclear_charges", 1, d2, Z) &&
             ugrid_put_f64_arr(gg, "coordinates_bohr", 2, d23, coords);
        H5Gclose(gg);
    }
    H5Fclose(f);
    return ok;
}
#endif

static int expect_cond(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

int main(void)
{
    /* an experimental route in 0.0.2 (CTest label experimental): Skipped unless AIM_RUN_EXPERIMENTAL=1 */
    if (aim_test_experimental_skipped("periodic/crystal route experimental in 0.0.2 (B27, B18/B19); "
                                      "set AIM_RUN_EXPERIMENTAL=1 to run it"))
        return aim_test_status(0);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ctx *ctx_ser = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!expect_cond(ctx != NULL && ctx_ser != NULL, "create contexts")) return 1;

    /* 1. Three-mode crystal.ias_mode on analytic Bloch crystals (BCC Li + Rock-Salt LiH) */
    {
        aim_crystal *bcc = aim_crystal_create_bcc_li(6.597, AIM_KGRID_AUTO);
        aim_crystal *lih = aim_crystal_create_rocksalt_lih(7.716, AIM_KGRID_AUTO);
        if (!expect_cond(bcc != NULL && lih != NULL, "create BCC Li and Rock-Salt LiH crystals")) return 1;

        double bcc_pol[8], bcc_vor[8], bcc_og[8], sum_pol[3], sum_vor[3], sum_og[3];
        if (!expect_cond(aim_ctx_set_param_str(ctx, "crystal.ias_mode", "voronoi_polish", NULL, 0) == AIM_OK &&
                         aim_crystal_integrate_cell_flat(ctx, bcc, AIM_SYM_MAXIMAL, bcc_pol, sum_pol) == AIM_OK &&
                         aim_ctx_set_param_str(ctx, "crystal.ias_mode", "voronoi_only", NULL, 0) == AIM_OK &&
                         aim_crystal_integrate_cell_flat(ctx, bcc, AIM_SYM_MAXIMAL, bcc_vor, sum_vor) == AIM_OK &&
                         aim_ctx_set_param_str(ctx, "crystal.ias_mode", "owner_grid", NULL, 0) == AIM_OK &&
                         aim_crystal_integrate_cell_flat(ctx, bcc, AIM_SYM_MAXIMAL, bcc_og, sum_og) == AIM_OK &&
                         fabs(bcc_pol[1] - 3.0) < 2e-2 && fabs(bcc_pol[6]) < 5e-3 &&
                         fabs(bcc_vor[1] - 3.0) < 2e-2 && fabs(bcc_og[1] - 3.0) < 6e-2,
                         "BCC Li crystal integration across voronoi_polish/voronoi_only/owner_grid")) {
            return 1;
        }

        double og_t[8], og_s[8], ogs_t[3], ogs_s[3];
        if (!expect_cond(aim_ctx_set_param_str(ctx_ser, "crystal.ias_mode", "owner_grid", NULL, 0) == AIM_OK &&
                         aim_crystal_integrate_cell_flat(ctx, bcc, AIM_SYM_C1, og_t, ogs_t) == AIM_OK &&
                         aim_crystal_integrate_cell_flat(ctx_ser, bcc, AIM_SYM_C1, og_s, ogs_s) == AIM_OK &&
                         memcmp(og_t, og_s, sizeof(og_t)) == 0 && memcmp(ogs_t, ogs_s, sizeof(ogs_t)) == 0,
                         "owner_grid bit-exact serial vs threaded deterministic parity")) {
            return 1;
        }

        double lih_pol[16], lih_vor[16], lih_og[16], lsum_pol[3], lsum_vor[3], lsum_og[3];
        if (!expect_cond(aim_ctx_set_param_str(ctx, "crystal.ias_mode", "voronoi_polish", NULL, 0) == AIM_OK &&
                         aim_crystal_integrate_cell_flat(ctx, lih, AIM_SYM_MAXIMAL, lih_pol, lsum_pol) == AIM_OK &&
                         aim_ctx_set_param_str(ctx, "crystal.ias_mode", "voronoi_only", NULL, 0) == AIM_OK &&
                         aim_crystal_integrate_cell_flat(ctx, lih, AIM_SYM_MAXIMAL, lih_vor, lsum_vor) == AIM_OK &&
                         aim_ctx_set_param_str(ctx, "crystal.ias_mode", "owner_grid", NULL, 0) == AIM_OK &&
                         aim_crystal_integrate_cell_flat(ctx, lih, AIM_SYM_MAXIMAL, lih_og, lsum_og) == AIM_OK &&
                         lih_pol[2] > 0.5 && fabs(lih_pol[1] + lih_pol[9] - 4.0) < 4e-2 &&
                         fabs(lih_vor[1] + lih_vor[9] - 4.0) < 4e-2 &&
                         lih_og[2] > 0.5 && fabs(lih_og[1] + lih_og[9] - 4.0) < 8e-2,
                         "Rock-Salt LiH crystal integration across voronoi_polish/voronoi_only/owner_grid")) {
            return 1;
        }
        aim_crystal_destroy(bcc);
        aim_crystal_destroy(lih);
    }

#ifndef AIM_HAVE_HDF5
    {
        const int32_t m3[3] = {8, 8, 8};
        const double o3[3] = {0.0, 0.0, 0.0};
        const double a9[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        double rho_stub = 1.0, out_rho = 0.0;
        if (!expect_cond(aim_h5_write_uniform_grid("missing.aimh5", m3, o3, a9, &rho_stub, 1.0, 1) == AIM_ERR_UNSUPPORTED &&
                         aim_h5_uniform_grid_info("missing.aimh5", NULL, NULL, NULL) == AIM_ERR_UNSUPPORTED &&
                         aim_h5_eval_uniform_grid_density("missing.aimh5", 1, o3, 0, &out_rho, NULL, NULL) == AIM_ERR_UNSUPPORTED,
                         "uniform_grid clean AIM_ERR_UNSUPPORTED without HDF5")) {
            return 1;
        }
    }
#else
    {
        char per_path[1100], ug_path[1100];
        snprintf(per_path, sizeof(per_path), "%s/crystal_ias_per_het.aimh5", AIM_BINARY_DIR);
        snprintf(ug_path, sizeof(ug_path), "%s/crystal_ias_uniform_grid.aimh5", AIM_BINARY_DIR);
        remove(per_path);
        remove(ug_path);

        /* 2. Periodic heteroatomic 2-site .aimh5 across crystal.ias_mode */
        if (!expect_cond(write_periodic_heteroatomic_h5(per_path), "create periodic heteroatomic aimh5")) return 1;
        aim_atom_result res_pol[2], res_vor[2], res_og[2];
        int32_t n_cp = 0, n_at = 0, has_bie = 0;

        if (!expect_cond(aim_ctx_set_param_str(ctx, "crystal.ias_mode", "voronoi_only", NULL, 0) == AIM_OK &&
                         aim_h5_run_project(ctx, per_path, AIM_H5_BIE_OFF, 0, &n_cp, &n_at) == AIM_ERR_CONVERGE &&
                         n_at == 2 && aim_h5_read_basins(per_path, &n_at, &has_bie, 2, res_vor, NULL) == AIM_OK,
                         "periodic heteroatomic voronoi_only run")) return 1;
        if (!expect_cond(aim_ctx_set_param_str(ctx, "crystal.ias_mode", "voronoi_polish", NULL, 0) == AIM_OK &&
                         aim_h5_run_project(ctx, per_path, AIM_H5_BIE_OFF, 0, &n_cp, &n_at) == AIM_ERR_CONVERGE &&
                         n_at == 2 && aim_h5_read_basins(per_path, &n_at, &has_bie, 2, res_pol, NULL) == AIM_OK,
                         "periodic heteroatomic voronoi_polish run")) return 1;
        {
            hid_t f = H5Fopen(per_path, H5F_ACC_RDONLY, H5P_DEFAULT);
            hid_t g_p = f >= 0 ? H5Gopen2(f, "aim/basins/periodic", H5P_DEFAULT) : -1;
            int32_t rg = -1, nvf = 0, npf = 0;
            char mode_s[64] = {0};
            int ok_meta = g_p >= 0 && ugrid_read_i32_scalar(g_p, "research_grade", &rg) &&
                          ugrid_read_i32_scalar(g_p, "n_voronoi_faces", &nvf) &&
                          ugrid_read_i32_scalar(g_p, "n_polished_faces", &npf) &&
                          ugrid_read_str_scalar(g_p, "ias_mode", mode_s, sizeof(mode_s));
            if (g_p >= 0) H5Gclose(g_p);
            if (f >= 0) H5Fclose(f);
            /* The periodic route is experimental in 0.0.2 (B18, B19): research_grade is 0 whatever its quadrature did, and the file
             * carries the record that says why. The fixture's 16^3 mesh is too coarse for the critical-point search to be complete
             * (quadrature_converged is 0 for it); that is the quality of this fixture and no longer what research_grade reports. */
            aim_h5_grid_route route;
            if (!expect_cond(ok_meta && rg == 0 && nvf > 0 && npf > 0 &&
                             strcmp(mode_s, "voronoi_polish") == 0 &&
                             aim_h5_read_grid_route(per_path, &route) == AIM_OK && route.b18 == 1 &&
                             strcmp(route.status, "experimental") == 0 && strcmp(route.blockers, "B18,B19") == 0,
                             "periodic heteroatomic voronoi_polish metadata: research_grade 0 and the experimental route record")) return 1;
        }
        if (!expect_cond(aim_ctx_set_param_str(ctx, "crystal.ias_mode", "owner_grid", NULL, 0) == AIM_OK &&
                         aim_h5_run_project(ctx, per_path, AIM_H5_BIE_OFF, 0, &n_cp, &n_at) == AIM_ERR_CONVERGE &&
                         n_at == 2 && aim_h5_read_basins(per_path, &n_at, &has_bie, 2, res_og, NULL) == AIM_OK &&
                         fabs(res_pol[0].N - res_og[0].N) < 2e-2 &&
                         fabs(res_pol[1].N - res_og[1].N) < 2e-2,
                         "periodic voronoi_polish matches owner_grid")) return 1;

        /* 3. Isolated /fields/uniform_grid B-spline derivatives, chi(B^3)=1 topology, & basin closure */
        enum { NU = 24 };
        const int32_t m3[3] = {NU, NU, NU};
        const double hstep = 0.5;
        const double orig[3] = {-5.75, -5.75, -5.75};
        const double axes[9] = {hstep, 0.0, 0.0,  0.0, hstep, 0.0,  0.0, 0.0, hstep};
        double *uvals = (double *)malloc((size_t)NU * NU * NU * sizeof(double));
        if (!uvals) return 1;
        double utrap = 0.0;
        for (int ix = 0; ix < NU; ++ix) {
            double wx = (ix == 0 || ix == NU - 1) ? 0.5 : 1.0;
            double x = orig[0] + (double)ix * hstep;
            for (int iy = 0; iy < NU; ++iy) {
                double wy = (iy == 0 || iy == NU - 1) ? 0.5 : 1.0;
                double y = orig[1] + (double)iy * hstep;
                for (int iz = 0; iz < NU; ++iz) {
                    double wz = (iz == 0 || iz == NU - 1) ? 0.5 : 1.0;
                    double z = orig[2] + (double)iz * hstep;
                    double r1 = x * x + y * y + (z + 1.0) * (z + 1.0);
                    double r2 = x * x + y * y + (z - 1.0) * (z - 1.0);
                    double v = 0.35 * exp(-0.85 * r1) + 0.35 * exp(-0.85 * r2);
                    uvals[(size_t)(ix * NU + iy) * NU + iz] = v;
                    utrap += wx * wy * wz * v;
                }
            }
        }
        utrap *= hstep * hstep * hstep;

        if (!expect_cond(aim_h5_write_uniform_grid(ug_path, m3, orig, axes, uvals, utrap, 1) == AIM_OK &&
                         seed_isolated_h2_geometry(ug_path),
                         "write isolated uniform_grid and seed geometry")) {
            free(uvals);
            return 1;
        }
        free(uvals);

        int32_t gm[3] = {0};
        double go[3] = {0.0}, ga[9] = {0.0};
        if (!expect_cond(aim_h5_uniform_grid_info(ug_path, gm, go, ga) == AIM_OK &&
                         gm[0] == NU && gm[1] == NU && gm[2] == NU &&
                         fabs(go[0] - orig[0]) < 1e-12 && fabs(ga[0] - hstep) < 1e-12,
                         "query uniform_grid_info")) return 1;

        {
            const double pt[3] = {0.17, -0.29, 0.63};
            double rho_c = 0.0, g_c[3] = {0.0}, h_c[9] = {0.0};
            if (!expect_cond(aim_h5_eval_uniform_grid_density(ug_path, 1, pt, 2, &rho_c, g_c, h_c) == AIM_OK,
                             "evaluate uniform_grid density jet")) return 1;
            const double fd_h = 1e-4;
            for (int a = 0; a < 3; ++a) {
                double pp[3] = {pt[0], pt[1], pt[2]}, pm[3] = {pt[0], pt[1], pt[2]};
                pp[a] += fd_h; pm[a] -= fd_h;
                double rp = 0.0, rm = 0.0, gp[3], gm3[3];
                if (!expect_cond(aim_h5_eval_uniform_grid_density(ug_path, 1, pp, 1, &rp, gp, NULL) == AIM_OK &&
                                 aim_h5_eval_uniform_grid_density(ug_path, 1, pm, 1, &rm, gm3, NULL) == AIM_OK,
                                 "finite-difference jet check")) return 1;
                double fd_g = (rp - rm) / (2.0 * fd_h);
                if (!expect_cond(fabs(fd_g - g_c[a]) < 1e-6, "uniform_grid analytic gradient matches FD")) return 1;
                for (int b = 0; b < 3; ++b) {
                    double fd_h_ab = (gp[b] - gm3[b]) / (2.0 * fd_h);
                    if (!expect_cond(fabs(fd_h_ab - h_c[3 * a + b]) < 1e-5, "uniform_grid analytic Hessian matches FD")) return 1;
                }
            }
        }

        aim_ctx_reset_params(ctx);
        int32_t u_cps = 0, u_atoms = 0, u_has_bie = 0;
        aim_cp u_cp_arr[16];
        aim_cp_search_report u_rep;
        aim_atom_result u_res[2];
        if (!expect_cond(aim_h5_run_project(ctx, ug_path, AIM_H5_BIE_OFF, 0, &u_cps, &u_atoms) == AIM_OK &&
                         u_cps == 3 && u_atoms == 2 &&
                         aim_h5_read_topology(ug_path, &u_cps, 16, u_cp_arr, &u_rep) == AIM_OK &&
                         u_rep.euler == 1 && u_rep.counts_nbrc[0] == 2 && u_rep.counts_nbrc[1] == 1 &&
                         aim_h5_read_basins(ug_path, &u_atoms, &u_has_bie, 2, u_res, NULL) == AIM_OK &&
                         fabs(u_res[0].N + u_res[1].N - utrap) < 5e-3 &&
                         fabs(u_res[0].N - u_res[1].N) < 5e-3,
                         "isolated uniform_grid H2-like chi=1 topology & zero-flux closure")) return 1;

        {
            hid_t f = H5Fopen(ug_path, H5F_ACC_RDONLY, H5P_DEFAULT);
            hid_t g_u = f >= 0 ? H5Gopen2(f, "aim/basins/uniform_grid", H5P_DEFAULT) : -1;
            char method[96] = {0};
            int32_t rg = -1;
            int ok_u = g_u >= 0 && ugrid_read_str_scalar(g_u, "integration_method", method, sizeof(method)) &&
                       ugrid_read_i32_scalar(g_u, "research_grade", &rg);
            if (g_u >= 0) H5Gclose(g_u);
            if (f >= 0) H5Fclose(f);
            /* experimental in 0.0.2 (B19), and AIM_OK all the same: research_grade is 0 and the record names B19 only */
            aim_h5_grid_route route;
            if (!expect_cond(ok_u && rg == 0 &&
                             strcmp(method, "isolated_uniform_grid_bspline_flow") == 0 &&
                             aim_h5_read_grid_route(ug_path, &route) == AIM_OK && route.b18 == 0 && route.b19 == 1 &&
                             strcmp(route.status, "experimental") == 0 && strcmp(route.blockers, "B19") == 0,
                             "isolated uniform_grid report metadata: research_grade 0 and the experimental route record")) return 1;
        }

        remove(per_path);
        remove(ug_path);
    }
#endif

    aim_ctx_destroy(ctx_ser);
    aim_ctx_destroy(ctx);
    printf("PASS: Three-mode periodic crystal IAS & isolated /fields/uniform_grid verified.\n");
    return 0;
}
