/*
 * test_legacy_wall.c — Verify E_virial removal from canonical results and walled-off
 *                      Bader / Oviedo / Keith-Bader legacy literature reconciliations.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <string.h>
#if defined(_WIN32)
#  include <process.h>
#  define AIM_TEST_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_TEST_PID() ((int)getpid())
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
#ifndef AIM_ENABLE_LEGACY_LITERATURE
    /* The default build has no legacy API: aim/legacy.h declares nothing, src/aim_legacy.c is empty, and the library says
     * so. That is all this configuration can assert; the Bader, Oviedo and Keith reconciliations and their HDF5 record
     * (the rest of this file) are not built, and the case is listed as Skipped and not as Passed. */
    const int rc_wall = expect(aim_has_legacy_literature() == 0, "legacy wall disabled") ? 0 : 1;
    aim_test_skip("legacy reconciliations not run: AIM_ENABLE_LEGACY_LITERATURE is OFF "
                  "(configure with -DAIM_ENABLE_LEGACY_LITERATURE=ON)");
    return aim_test_status(rc_wall);
#else
    if (!expect(aim_has_legacy_literature() == 1, "the opt-in literature comparison build must expose its API")) {
        return 1;
    }

    /* Compact 3-AO stretched polar LiH GTO (3 AOs -> ~1000x faster BIE cubature, non-equilibrium so 2G+V != 0) */
    const double z_lih[2] = {3.0, 1.0};
    const double xyz_lih[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 3.6};
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    const int32_t sh_atom[3] = {0, 0, 1};
    const int32_t sh_l[3]    = {0, 0, 0};
    const int32_t sh_n[3]    = {1, 1, 1};
    const double  exps[3]    = {7.90, 0.55, 0.42};
    const double  cfs[3]     = {1.0,  1.0,  1.0};
    const double  occ[2]     = {2.0,  2.0};
    const double  rawC[6]    = {0.99, 0.08, 0.02, -0.18, 0.42, 0.86};
    aim_wfn *w0 = aim_wfn_create_gto(2, z_lih, xyz_lih, 3, sh_atom, sh_l, sh_n, exps, cfs, 0, 1, 2, occ, rawC);
    if (!expect(w0 != NULL, "seed 3-AO LiH")) return 1;
    double S[9];
    if (!expect(aim_md_int1e(w0, S, NULL, NULL) == AIM_OK, "LiH AO overlap")) return 1;
    aim_wfn_destroy(w0);

    /* Lowdin orthonormalize 2 occupied MOs on S so density matrix is exact idempotent RHF */
    double C_mo[6];
    memcpy(C_mo, rawC, sizeof(C_mo));
    for (int m = 0; m < 2; ++m) {
        if (m == 1) {
            double ov = 0.0;
            for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) ov += C_mo[0 * 3 + i] * S[3 * i + j] * C_mo[1 * 3 + j];
            for (int i = 0; i < 3; ++i) C_mo[1 * 3 + i] -= ov * C_mo[0 * 3 + i];
        }
        double n2 = 0.0;
        for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) n2 += C_mo[m * 3 + i] * S[3 * i + j] * C_mo[m * 3 + j];
        double inv = 1.0 / sqrt(n2);
        for (int i = 0; i < 3; ++i) C_mo[m * 3 + i] *= inv;
    }
    aim_wfn *wfn = aim_wfn_create_gto(2, z_lih, xyz_lih, 3, sh_atom, sh_l, sh_n, exps, cfs, 0, 1, 2, occ, C_mo);
    if (!expect(wfn != NULL && aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK, "create compact LiH wfn")) return 1;

    aim_atom_result atoms[2];
    for (int32_t a = 0; a < 2; ++a) {
        int32_t rc = aim_integrate_atom_adaptive(ctx, wfn, a, 5e-3, 1e-2, 200, 1, &atoms[a], NULL);
        if (!expect(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "integrate stretched LiH basin")) return 1;
    }

    /* Guarded opt-in enforcement */
    aim_legacy_bader_reconcile bad[2];
    if (!expect(aim_legacy_reconcile_bader(0, 2, atoms, bad) == AIM_ERR_LEGACY_WALLED,
                "legacy bader reconciliation refused without explicit opt-in")) {
        return 1;
    }
    if (!expect(aim_legacy_reconcile_bader(1, 2, atoms, bad) == AIM_OK,
                "legacy bader reconciliation succeeds with explicit opt-in")) {
        return 1;
    }
    double sum_virial_def = 0.0, sum_bie = 0.0, sum_vir = 0.0;
    for (int a = 0; a < 2; ++a) {
        if (!expect(isfinite(bad[a].reconciliation_residual) && bad[a].reconciliation_residual < 1e-12,
                    "Bader virial reconciliation identity exact")) {
            return 1;
        }
        sum_virial_def += bad[a].virial_defect;
        sum_bie += bad[a].E_bie_canonical;
        sum_vir += bad[a].E_virial_assumed;
    }
    if (!expect(fabs((sum_bie - sum_vir) - sum_virial_def) < 1e-12,
                "molecular stretched virial defect sum matches E_BIE - (-G)")) {
        return 1;
    }

    /* Oviedo pairwise IQA reconciliation (molecular sum parity) */
    const double e_intra[2] = {atoms[0].E_BIE - 0.12, atoms[1].E_BIE + 0.08};
    const double e_inter[4] = {0.0, 0.04, 0.04, 0.0};
    aim_legacy_oviedo_reconcile ov[2];
    if (!expect(aim_legacy_reconcile_oviedo(1, 2, atoms, e_intra, e_inter, ov) == AIM_OK,
                "legacy oviedo reconciliation")) {
        return 1;
    }
    if (!expect(fabs((ov[0].E_eff_oviedo + ov[1].E_eff_oviedo) - sum_bie) < 1e-12,
                "Oviedo half-sum molecular total matches canonical BIE")) {
        return 1;
    }

    /* Keith-Bader origin dependence vs AIM origin-invariant Kirchhoff bond flux on charged cation LiH+ mockup */
    aim_atom_result charged[2] = {atoms[0], atoms[1]};
    charged[0].q = +0.75;
    charged[1].q = +0.25;
    const double orig0[3] = {0.0, 0.0, 0.0};
    const double orig1[3] = {0.0, 0.0, 10.0};
    const int32_t bp[2] = {0, 1};
    aim_legacy_keith_reconcile k0[2], k1[2];
    if (!expect(aim_legacy_reconcile_keith(1, 2, charged, orig0, 1, bp, k0) == AIM_OK &&
                aim_legacy_reconcile_keith(1, 2, charged, orig1, 1, bp, k1) == AIM_OK,
                "legacy keith reconciliation")) {
        return 1;
    }
    if (!expect(fabs((k0[0].mu_ct_legacy[2] + k0[1].mu_ct_legacy[2]) -
                     (k1[0].mu_ct_legacy[2] + k1[1].mu_ct_legacy[2])) > 9.0,
                "Keith CT dipole depends strongly on origin for net charge +1")) {
        return 1;
    }
    if (!expect(fabs((k0[0].mu_bond_flux_aim[2] + k0[1].mu_bond_flux_aim[2]) -
                     (k1[0].mu_bond_flux_aim[2] + k1[1].mu_bond_flux_aim[2])) < 1e-12,
                "AIM Kirchhoff bond flux dipole is strictly origin-invariant")) {
        return 1;
    }

    if (aim_has_hdf5()) {
        char h5p[1024];
        snprintf(h5p, sizeof(h5p), "%s/legacy_wall_test_%d.aimh5", AIM_BINARY_DIR, AIM_TEST_PID());
        remove(h5p);
        if (!expect(aim_h5_project_create(h5p, "Stretched LiH") == AIM_OK &&
                    aim_h5_add_wfn_molecule(h5p, "lih", wfn, "Stretched LiH") == AIM_OK, "write h5") ||
            !expect(aim_h5_write_basins(h5p, 2, atoms, NULL, 1) == AIM_OK, "write canonical basins without E_virial") ||
            !expect(aim_legacy_write_h5(0, h5p, 2, bad, ov, k0) == AIM_ERR_LEGACY_WALLED, "refuse legacy write without opt-in") ||
            !expect(aim_legacy_write_h5(1, h5p, 2, bad, ov, k0) == AIM_OK, "write /aim/legacy_literature")) {
            aim_wfn_destroy(wfn); aim_ctx_destroy(ctx);
            return 1;
        }
        aim_atom_result rd[2];
        int32_t nr = 0, hi = 0;
        if (!expect(aim_h5_read_basins(h5p, &nr, &hi, 2, rd, NULL) == AIM_OK && nr == 2 &&
                    fabs(rd[0].E_BIE - atoms[0].E_BIE) < 1e-12, "read canonical basins")) {
            aim_wfn_destroy(wfn); aim_ctx_destroy(ctx);
            return 1;
        }
        remove(h5p);
    }

    aim_wfn_destroy(wfn);
    aim_ctx_destroy(ctx);
    printf("PASS: Legacy wall quarantined, E_virial absent from canonical basins, and reconciliations verified.\n");
    return 0;
#endif
}
