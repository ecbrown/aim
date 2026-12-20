/*
 * test_h2p_lchem.c -- The H2+ and HD+ L_chem summit model (aim_h2p_lchem_max): the H2+ energy, polarizabilities
 * and Dirac shift at R = 2 bohr; OpenMP against serial bit for bit; NaN for the HD+ terms it does not compute; the
 * zero-flux field response against an independent variational finite-field calculation; the HD+ rungs it supports;
 * the flat interface; and refusal of a QED Bethe-log request outside the published range.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

int main(void)
{
    if (!aim_test_serial_openblas()) return 1;
#ifdef _OPENMP
    omp_set_num_threads(AIM_TEST_THREAD_COUNT);
#endif
    /* 10. v1.5.0 15-Rung L_chem Summit Model (H2+ & HD+) */
    {
        aim_h2p_lchem_params ph2 = {0}, phd = {0};
        aim_h2p_lchem_result rh2, rhd;
        ph2.is_hd_plus = 0;
        ph2.rung_flags = AIM_LCHEM_ALL_MAX;
        ph2.J_rot      = 0;
        ph2.R_bohr     = 2.0;

        phd.is_hd_plus    = 1;
        phd.rung_flags    = AIM_LCHEM_ALL_MAX;
        phd.J_rot         = 1;
        phd.R_bohr        = 2.0;
        phd.F_z_au        = 0.01;
        phd.F_x_au        = 0.01;
        phd.B_z_au        = 0.01;
        phd.omega_au      = 0.20;
        phd.gamma_damp_au = 0.01;
        phd.lambda_cav_au = 0.05;
        phd.omega_cav_au  = 0.435;

        if (aim_h2p_lchem_max(&ph2, &rh2) != AIM_OK ||
            aim_h2p_lchem_max(&phd, &rhd) != AIM_OK) {
            fprintf(stderr, "FAIL: aim_h2p_lchem_max returned error\n");
            return 1;
        }
        if (fabs(rh2.E_BO - (-0.6026342144949)) > 1e-9 ||
            fabs(rh2.alpha_par - 5.0776490) > 1e-5 ||
            fabs(rh2.alpha_perp - 1.7576486) > 1e-5 ||
            fabs(rh2.E_Dirac_shift - (-7.3678e-6)) > 5e-9 ||
            fabs(rh2.beta_zzz) > 1e-15 ||
            fabs(rh2.NQCC_D_kHz) > 1e-15) {
            fprintf(stderr, "FAIL: H2+ L_chem summit accuracy gate E_BO=%.12f a_par=%.7f E_Dirac=%.8e\n",
                    rh2.E_BO, rh2.alpha_par, rh2.E_Dirac_shift);
            return 1;
        }
#ifdef _OPENMP
        {
            aim_h2p_lchem_result rh2_serial;
            int n_threads = omp_get_max_threads();
            int was_dynamic = omp_get_dynamic();
            if (n_threads > 1) {
                omp_set_dynamic(0);
                omp_set_num_threads(1);
                if (aim_h2p_lchem_max(&ph2, &rh2_serial) != AIM_OK) {
                    fprintf(stderr, "FAIL: serial H2+ summit solve returned error\n");
                    return 1;
                }
                omp_set_num_threads(n_threads);
                omp_set_dynamic(was_dynamic);
                if (memcmp(&rh2, &rh2_serial, sizeof(rh2)) != 0) {
                    fprintf(stderr, "FAIL: H2+ OpenMP and serial summit results differ\n");
                    return 1;
                }
            } else {
                aim_test_skip("test_h2p_lchem: the OpenMP-against-serial comparison needs more than one OpenMP thread");
            }
        }
#else
        aim_test_skip("test_h2p_lchem: the OpenMP-against-serial comparison needs an OpenMP build");
#endif
        if (!isnan(rhd.N_atom1) || !isnan(rhd.E_DBOC) || !isnan(rhd.E_nonBO_shift) || !isnan(rhd.E_total_max) ||
            !isnan(rhd.E_BIE_atom1) || !isnan(rhd.n_photon)) {
            fprintf(stderr, "FAIL: HD+ all-rungs unsupported terms must be NaN\n");
            return 1;
        }
        {
            /* independent variational finite-field H2+ at R = 2 bohr: dN/dF = 3.874138, dz_BCP/dF = 3.66190 */
            aim_h2p_lchem_params pf = {0};
            aim_h2p_lchem_result rp, rm, r0;
            aim_h2p_lchem_diag dp;
            pf.R_bohr = 2.0;
            pf.rung_flags = AIM_LCHEM_E_PAR;
            pf.F_z_au = 0.0005;
            if (aim_h2p_lchem_max_diag(&pf, &rp, &dp) != AIM_OK) return 1;
            pf.F_z_au = -0.0005;
            if (aim_h2p_lchem_max(&pf, &rm) != AIM_OK) return 1;
            pf.F_z_au = 0.0;
            if (aim_h2p_lchem_max(&pf, &r0) != AIM_OK) return 1;
            double dNdF = (rp.N_atom2 - rm.N_atom2) / 0.001;
            double dzdF = (rp.z_bcp - rm.z_bcp) / 0.001;
            double stark = rp.E_total_max - r0.E_total_max + 0.5 * r0.alpha_par * 0.0005 * 0.0005;
            printf("H2+ summit: dN/dF=%.7f dz/dF=%.6f Nres=%.2e BIEres=%.2e\n", dNdF, dzdF, dp.N_residual,
                   dp.E_BIE_residual);
            if (fabs(dNdF - 3.874138) > 2e-5 || fabs(fabs(dzdF) - 3.66190) > 2e-5 || fabs(dp.N_residual) > 1e-10 ||
                fabs(dp.E_BIE_residual) > 1e-10 || fabs(stark) > 1e-14 || dp.unsupported_flags != 0u ||
                fabs(r0.N_atom1 - 0.5) > 1e-10) {
                fprintf(stderr, "FAIL: H2+ summit zero-flux gates\n");
                return 1;
            }
        }
        phd.rung_flags = AIM_LCHEM_ALL_MAX & ~(uint32_t)(AIM_LCHEM_MASS_DBOC | AIM_LCHEM_NUCLEI_3B |
                                                           AIM_LCHEM_E_PERP);
        {
            aim_h2p_lchem_diag dh;
            if (aim_h2p_lchem_max_diag(&phd, &rhd, &dh) != AIM_OK || !(fabs(dh.N_residual) < 1e-10) ||
                !(rhd.NQCC_D_kHz > 55.0 && rhd.NQCC_D_kHz < 62.0) || !isfinite(rhd.E_total_max) ||
                !isnan(rhd.E_BIE_atom1) || !(rhd.n_photon > 1e-4) || dh.unsupported_flags != 0u || dh.empirical_flags == 0u) {
                fprintf(stderr, "FAIL: HD+ summit gate N res=%.3e NQCC=%.3f\n", dh.N_residual, rhd.NQCC_D_kHz);
                return 1;
            }
        }
        phd.rung_flags = AIM_LCHEM_ALL_MAX;
        double dials9[9] = {2.0, 0.01, 0.01, 0.01, 0.20, 0.01, 0.05, 0.435, 0.0};
        double buf30[30] = {0.0};
        if (aim_h2p_lchem_max_flat(1, AIM_LCHEM_ALL_MAX, 1, dials9, buf30) != AIM_OK ||
            !isnan(buf30[15]) || fabs(buf30[0] - rhd.E_BO) > 1e-15) {
            fprintf(stderr, "FAIL: aim_h2p_lchem_max_flat mismatch\n");
            return 1;
        }

        /* aim_h2p_lchem_max_diag_flat is aim_h2p_lchem_max_diag for the foreign-function caller: the ten members of
         * aim_h2p_lchem_diag in order, for the same params. H2+ at 2 bohr in a field, and the HD+ all-rungs case above. */
        {
            const double dials_f[9] = {2.0, 0.0005, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
            aim_h2p_lchem_params pq = {0};
            aim_h2p_lchem_result rq;
            aim_h2p_lchem_diag dq;
            double flat[10] = {0.0};
            pq.R_bohr = 2.0;
            pq.rung_flags = AIM_LCHEM_E_PAR;
            pq.F_z_au = 0.0005;
            if (aim_h2p_lchem_max_diag(&pq, &rq, &dq) != AIM_OK ||
                aim_h2p_lchem_max_diag_flat(0, AIM_LCHEM_E_PAR, 0, dials_f, flat) != AIM_OK ||
                flat[0] != dq.N_residual || flat[1] != dq.N_error_estimate || flat[2] != dq.E_el_atom1 || flat[3] != dq.E_el_atom2 ||
                flat[4] != dq.E_el_residual || flat[5] != dq.E_BIE_residual || flat[6] != dq.surface_eta_end ||
                flat[7] != dq.surface_xi_frozen || flat[8] != (double)dq.unsupported_flags || flat[9] != (double)dq.empirical_flags ||
                !(fabs(flat[0]) < 1e-10) || !isfinite(flat[2]) || !isfinite(flat[3]) || !(flat[7] > 0.0)) {
                fprintf(stderr, "FAIL: aim_h2p_lchem_max_diag_flat differs from aim_h2p_lchem_max_diag for H2+\n");
                return 1;
            }
            /* HD+ with every rung but the three the summit model cannot supply: NaN members are the structure's NaN */
            aim_h2p_lchem_params ph = {0};
            aim_h2p_lchem_result rh;
            aim_h2p_lchem_diag dh2;
            const uint32_t rungs = AIM_LCHEM_ALL_MAX & ~(uint32_t)(AIM_LCHEM_MASS_DBOC | AIM_LCHEM_NUCLEI_3B | AIM_LCHEM_E_PERP);
            ph.is_hd_plus = 1;
            ph.rung_flags = rungs;
            ph.J_rot = 1;
            ph.R_bohr = dials9[0]; ph.F_z_au = dials9[1]; ph.F_x_au = dials9[2]; ph.B_z_au = dials9[3]; ph.omega_au = dials9[4];
            ph.gamma_damp_au = dials9[5]; ph.lambda_cav_au = dials9[6]; ph.omega_cav_au = dials9[7]; ph.c_au = dials9[8];
            double flat_h[10] = {0.0};
            if (aim_h2p_lchem_max_diag(&ph, &rh, &dh2) != AIM_OK ||
                aim_h2p_lchem_max_diag_flat(1, rungs, 1, dials9, flat_h) != AIM_OK ||
                !(flat_h[0] == dh2.N_residual || (isnan(flat_h[0]) && isnan(dh2.N_residual))) ||
                !(flat_h[2] == dh2.E_el_atom1 || (isnan(flat_h[2]) && isnan(dh2.E_el_atom1))) ||
                flat_h[8] != (double)dh2.unsupported_flags || flat_h[9] != (double)dh2.empirical_flags || dh2.empirical_flags == 0u) {
                fprintf(stderr, "FAIL: aim_h2p_lchem_max_diag_flat differs from aim_h2p_lchem_max_diag for HD+\n");
                return 1;
            }
            if (aim_h2p_lchem_max_diag_flat(0, AIM_LCHEM_E_PAR, 0, NULL, flat) != AIM_ERR_ARG ||
                aim_h2p_lchem_max_diag_flat(0, AIM_LCHEM_E_PAR, 0, dials_f, NULL) != AIM_ERR_ARG ||
                aim_h2p_lchem_max_diag_flat(0, AIM_LCHEM_E_PAR, 0, (const double[9]){0.0}, flat) == AIM_OK) {
                fprintf(stderr, "FAIL: aim_h2p_lchem_max_diag_flat accepted a missing array or R = 0\n");
                return 1;
            }
        }

        aim_h2p_lchem_params p_out_of_range = {0};
        aim_h2p_lchem_result r_out_of_range;
        p_out_of_range.rung_flags = AIM_LCHEM_QED_LAMB;
        p_out_of_range.R_bohr = 7.01;
        if (aim_h2p_lchem_max(&p_out_of_range, &r_out_of_range) != AIM_ERR_ARG) {
            fprintf(stderr, "FAIL: QED Bethe-log request outside published R range was accepted\n");
            return 1;
        }
    }

    printf("PASS: H2+ and HD+ L_chem summit model\n");
    return aim_test_status(0);
}
