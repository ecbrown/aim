/*
 * test_solid_h5.c — Bidirectional Solid-State Open-Standard HDF5 Tests:
 *                   ES-HDF (ESHDF v2.1.0), QE QEH5 (charge-density.hdf5 + XML), TREXIO HDF5,
 *                   and 3-torus periodic AIM topology/basin verification.
 *
 * Copyright (C) 2026 Eric Brown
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

/* cos(u) + cos(v) + cos(w) has eight stationary points per cell. Its
 * positive background leaves the topology unchanged. The periodic cubic
 * spline preserves the stationary coordinates by reflection symmetry. */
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
    int32_t n = 0, basins = 0, iqa = 0;
    aim_cp_search_report rep;
    aim_cp cp[8];
    aim_atom_result atom;
    if (!ok || aim_h5_run_project(NULL, path, AIM_H5_IQA_OFF, 0, &n, &basins) != AIM_OK ||
        n != 8 || basins != 1 || aim_h5_read_topology(path, &n, 8, cp, &rep) != AIM_OK ||
        rep.status_flags != 0 || rep.euler != 0 || rep.counts_nbrc[0] != 1 || rep.counts_nbrc[1] != 3 ||
        rep.counts_nbrc[2] != 3 || rep.counts_nbrc[3] != 1 ||
        aim_h5_read_basins(path, &basins, &iqa, 1, &atom, NULL) != AIM_OK ||
        fabs(atom.N - 4.0 * cell[0] * cell[4] * cell[8]) > 1e-9 ||
        fabs(atom.nuclear_charge - 2.0) > 1e-12) return 0;
    for (int i = 0; i < 8; ++i) {
        double rho = 0.0, grad[3];
        if (!cp[i].local_test_passed || cp[i].krawczyk_radius < 0.0 ||
            aim_h5_eval_periodic_density(path, 1, cp[i].xyz, 1, &rho, grad, NULL) != AIM_OK ||
            fabs(cp[i].rho-rho) > 1e-12 || hypot(hypot(grad[0], grad[1]), grad[2]) > 1e-9)
            return 0;
    }
    return 1;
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
