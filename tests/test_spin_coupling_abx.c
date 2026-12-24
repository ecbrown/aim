/*
 * test_spin_coupling_abx.c — Spin-Pure GASSCF (replacing UHF), EPR Hyperfine A_N
 *                            (HSF Solid-Angle Flux Partition), Ramsey NMR J_AB / K_AB
 *                            (RHF + GASSCF), and Full-Hilbert AB / ABX Spectra
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

static int test_isotopes(void)
{
    aim_nuclear_isotope_info h1, h2, c13, n15, o17, f19, p31, bad;
    if (!expect(aim_nuclear_isotope_lookup(1, 1, &h1) == AIM_OK &&
                h1.two_spin_I == 1 && fabs(h1.g_nuclear - AIM_G_PROTON) < 1e-6 &&
                fabs(h1.gamma_mhz_per_t - 42.5774785) < 1e-3,
                "CODATA-2022 1H isotope parameters")) return 0;
    if (!expect(aim_nuclear_isotope_lookup(1, 2, &h2) == AIM_OK &&
                h2.two_spin_I == 2 && fabs(h2.g_nuclear - AIM_G_DEUTERON) < 1e-6,
                "CODATA-2022 2H (deuterium) isotope parameters")) return 0;
    if (!expect(aim_nuclear_isotope_lookup(6, 0, &c13) == AIM_OK &&
                c13.mass_number == 13 && c13.two_spin_I == 1,
                "Default active Carbon isotope is 13C")) return 0;
    if (!expect(aim_nuclear_isotope_lookup(7, 15, &n15) == AIM_OK &&
                n15.g_nuclear < 0.0 && n15.gamma_mhz_per_t < 0.0,
                "15N negative nuclear g factor")) return 0;
    if (!expect(aim_nuclear_isotope_lookup(8, 0, &o17) == AIM_OK &&
                o17.mass_number == 17 && o17.two_spin_I == 5 && o17.g_nuclear < 0.0,
                "Default active Oxygen isotope is 17O (I=5/2)")) return 0;
    if (!expect(aim_nuclear_isotope_lookup(9, 19, &f19) == AIM_OK && f19.two_spin_I == 1,
                "19F isotope lookup")) return 0;
    if (!expect(aim_nuclear_isotope_lookup(15, 31, &p31) == AIM_OK && p31.two_spin_I == 1,
                "31P isotope lookup")) return 0;
    if (!expect(aim_nuclear_isotope_lookup(0, 1, &bad) == AIM_ERR_ARG &&
                aim_nuclear_isotope_lookup(1, 999, &bad) == AIM_ERR_UNSUPPORTED,
                "Invalid isotope requests rejected cleanly")) return 0;
    return 1;
}

static int test_ab_and_abx_spectra(void)
{
    /* 1. Exact AB quartet across three magnetic fields: 1e-4, 0.40, 14.1 T */
    const double fields[3] = {1e-4, 0.40, 14.1};
    aim_nmr_spin_site ab_sites[2];
    memset(ab_sites, 0, sizeof(ab_sites));
    ab_sites[0].atomic_number = 1; ab_sites[0].mass_number = 1; ab_sites[0].sigma_iso_ppm = 30.0;
    ab_sites[1].atomic_number = 1; ab_sites[1].mass_number = 1; ab_sites[1].sigma_iso_ppm = 29.95;
    const double j_ab_val = 12.0;
    const double j_ab[4] = {0.0, j_ab_val, j_ab_val, 0.0};
    aim_nmr_transition_line lines[256];
    aim_nmr_spectrum_report rep;

    for (int f = 0; f < 3; ++f) {
        if (!expect(aim_solve_nmr_spin_spectrum(2, ab_sites, j_ab, fields[f], 256, lines, &rep) == AIM_OK,
                    "Solve 2-spin AB quartet")) return 0;
        double dnu = fabs(rep.site_larmor_hz[0] - rep.site_larmor_hz[1]);
        double c = 0.5 * sqrt(dnu * dnu + j_ab_val * j_ab_val);
        double sin2t = j_ab_val / (2.0 * c);
        if (!expect(rep.n_lines == 4 && fabs(rep.total_intensity - 2.0) < 1e-10,
                    "AB quartet has 4 lines summing to Parseval intensity 2.0")) return 0;
        double expect_i_out = 0.5 * (1.0 - sin2t);
        double expect_i_in = 0.5 * (1.0 + sin2t);
        if (!expect(fabs(lines[0].intensity - expect_i_out) < 1e-9 &&
                    fabs(lines[1].intensity - expect_i_in) < 1e-9 &&
                    fabs(lines[2].intensity - expect_i_in) < 1e-9 &&
                    fabs(lines[3].intensity - expect_i_out) < 1e-9,
                    "AB quartet intensities match analytical 0.5*(1 +/- sin 2theta)")) return 0;
        double split_outer = lines[3].frequency_hz - lines[0].frequency_hz;
        double split_inner = lines[2].frequency_hz - lines[1].frequency_hz;
        if (!expect(fabs(split_outer - (2.0 * c + j_ab_val)) < 1e-6 &&
                    fabs(split_inner - (2.0 * c - j_ab_val)) < 1e-6,
                    "AB quartet line splittings match sqrt(dnu^2 + J^2) +/- J")) return 0;
    }

    /* Equivalent A2 system */
    aim_nmr_spin_site a2_sites[2] = {ab_sites[0], ab_sites[0]};
    if (!expect(aim_solve_nmr_spin_spectrum(2, a2_sites, j_ab, 14.1, 256, lines, &rep) == AIM_OK &&
                strcmp(rep.regime_label, "A2") == 0 && fabs(rep.total_intensity - 2.0) < 1e-10,
                "A2 equivalent spin classification and singlet intensity")) return 0;

    /* 2. Exact 3-spin ABX (1H-1H-19F) -> 14 allowed transitions, Parseval sum = 3.0 */
    aim_nmr_spin_site abx[3];
    memset(abx, 0, sizeof(abx));
    abx[0].atomic_number = 1; abx[0].mass_number = 1;  abx[0].sigma_iso_ppm = 30.00;
    abx[1].atomic_number = 1; abx[1].mass_number = 1;  abx[1].sigma_iso_ppm = 29.96;
    abx[2].atomic_number = 9; abx[2].mass_number = 19; abx[2].sigma_iso_ppm = 180.0;
    const double j_abx[9] = {
         0.0, 14.0, 18.0,
        14.0,  0.0,  6.0,
        18.0,  6.0,  0.0
    };
    if (!expect(aim_solve_nmr_spin_spectrum(3, abx, j_abx, 14.1, 256, lines, &rep) == AIM_OK &&
                rep.hilbert_dim == 8 && strcmp(rep.regime_label, "ABX") == 0 &&
                rep.n_lines == 14 && fabs(rep.total_intensity - 3.0) < 1e-9,
                "3-spin ABX spectrum produces 14 lines with Parseval sum 3.0")) return 0;
    return 1;
}

/* eigenvalues, ascending, of the symmetric part of a 3x3 tensor, by cyclic Jacobi rotations; and the size of its antisymmetric part */
static void tensor_eigenvalues(const double A[9], double ev[3])
{
    double a[3][3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) a[i][j] = 0.5 * (A[3 * i + j] + A[3 * j + i]);
    for (int sweep = 0; sweep < 60; ++sweep) {
        if (fabs(a[0][1]) + fabs(a[0][2]) + fabs(a[1][2]) < 1e-14) break;
        for (int p = 0; p < 2; ++p) {
            for (int q = p + 1; q < 3; ++q) {
                if (fabs(a[p][q]) < 1e-300) continue;
                const double th = 0.5 * atan2(2.0 * a[p][q], a[q][q] - a[p][p]);
                const double c = cos(th), sn = sin(th);
                for (int k = 0; k < 3; ++k) {
                    const double akp = a[k][p], akq = a[k][q];
                    a[k][p] = c * akp - sn * akq;
                    a[k][q] = sn * akp + c * akq;
                }
                for (int k = 0; k < 3; ++k) {
                    const double apk = a[p][k], aqk = a[q][k];
                    a[p][k] = c * apk - sn * aqk;
                    a[q][k] = sn * apk + c * aqk;
                }
            }
        }
    }
    ev[0] = a[0][0]; ev[1] = a[1][1]; ev[2] = a[2][2];
    for (int i = 0; i < 2; ++i) {
        for (int j = i + 1; j < 3; ++j) {
            if (ev[j] < ev[i]) { const double t = ev[i]; ev[i] = ev[j]; ev[j] = t; }
        }
    }
}

static double tensor_antisymmetric_norm(const double A[9])
{
    double s = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = i + 1; j < 3; ++j) s += pow(0.5 * (A[3 * i + j] - A[3 * j + i]), 2);
    return sqrt(s);
}

/* The components of a hyperfine tensor in the frame of the lab are those of one of the two degenerate components of a 2Pi radical:
 * which of them the SOMO is (pi_x or pi_y, or any combination of the two) is set by rounding, so two runs of the same molecule
 * differ by a rotation about the axis. What a translation must leave alone is what the rotation leaves alone: the contact term, the
 * isotropic coupling, the eigenvalues of the dipolar and the paramagnetic tensors, and the size of the antisymmetric part. */
static int hyperfine_invariants_agree(const aim_epr_nucleus_result *a, const aim_epr_nucleus_result *b, double tol)
{
    if (fabs(a->A_fc_mhz - b->A_fc_mhz) > tol || fabs(a->A_iso_mhz - b->A_iso_mhz) > tol) return 0;
    double ea[3], eb[3];
    tensor_eigenvalues(a->A_sd_mhz, ea);
    tensor_eigenvalues(b->A_sd_mhz, eb);
    for (int k = 0; k < 3; ++k) if (fabs(ea[k] - eb[k]) > tol) return 0;
    tensor_eigenvalues(a->A_pso_mhz, ea);
    tensor_eigenvalues(b->A_pso_mhz, eb);
    for (int k = 0; k < 3; ++k) if (fabs(ea[k] - eb[k]) > tol) return 0;
    return fabs(tensor_antisymmetric_norm(a->A_sd_mhz) - tensor_antisymmetric_norm(b->A_sd_mhz)) <= tol &&
           fabs(tensor_antisymmetric_norm(a->A_pso_mhz) - tensor_antisymmetric_norm(b->A_pso_mhz)) <= tol;
}

static int test_epr_h_ch3_and_oh(aim_ctx *ctx)
{
    /* 1. H(1s) doublet EPR hyperfine */
    const double z_h[1] = {1.0}, xyz_h[3] = {0.0, 0.0, 0.0};
    aim_wfn *w_h = aim_wfn_from_geometry(ctx, 1, z_h, xyz_h, 0, 2, NULL);
    aim_epr_nucleus_result h_nuc;
    aim_epr_hyperfine_report h_rep;
    double h_bmat[16] = {0.0};
    int ok_h = w_h && aim_eval_epr_hyperfine(ctx, w_h, NULL, 16, &h_nuc, h_bmat, &h_rep) == AIM_OK &&
               h_rep.two_spin_S == 1 && h_rep.spin_contamination < 1e-12 &&
               h_nuc.A_fc_mhz > 800.0 && fabs(h_nuc.A_sd_mhz[0] + h_nuc.A_sd_mhz[4] + h_nuc.A_sd_mhz[8]) < 1e-10 &&
               h_rep.hsf_vs_cusp_max_err_mhz < 15.0 && h_rep.max_closure_error_mhz < 15.0;
    aim_wfn_destroy(w_h);
    if (!expect(ok_h, "H(1s) doublet EPR hyperfine and HSF cusp agreement")) return 0;

    /* 2. Planar methyl radical CH3: spin-pure GASSCF vs seed ROHF */
    const double r_ch = 2.040;
    const double z_ch3[4] = {6.0, 1.0, 1.0, 1.0};
    const double xyz_ch3[12] = {
        0.0, 0.0, 0.0,
        r_ch, 0.0, 0.0,
        -0.5 * r_ch, 0.8660254037844386 * r_ch, 0.0,
        -0.5 * r_ch, -0.8660254037844386 * r_ch, 0.0
    };
    aim_gasscf_solve_report grep;
    aim_wfn *g_ch3 = aim_wfn_gasscf_from_geometry(ctx, 4, z_ch3, xyz_ch3, 0, 2, NULL, &grep);
    if (!g_ch3) fprintf(stderr, "GASSCF of CH3 returned NULL (status %d): %s\n", (int)grep.status, grep.detail);
    aim_epr_nucleus_result ch3_nucs[4];
    double ch3_bmat[4 * 20];
    aim_epr_hyperfine_report ch3_rep;
    int ok_ch3_gas = g_ch3 && grep.converged == 1 && grep.two_spin_S == 1 && grep.spin_contamination < 1e-10 &&
                     fabs(grep.s2_expectation - 0.75) < 1e-10 &&
                     grep.correlation_energy_ha < -1e-4 &&
                     aim_eval_epr_hyperfine(ctx, g_ch3, NULL, 20, ch3_nucs, ch3_bmat, &ch3_rep) == AIM_OK &&
                     ch3_rep.spin_contamination < 1e-10 &&
                     ch3_nucs[0].A_fc_mhz > 0.0 &&
                     ch3_nucs[1].A_fc_mhz < 0.0 && ch3_nucs[2].A_fc_mhz < 0.0 && ch3_nucs[3].A_fc_mhz < 0.0 &&
                     fabs(ch3_nucs[1].A_fc_mhz - ch3_nucs[2].A_fc_mhz) < 1e-2 &&
                     fabs(ch3_nucs[1].A_fc_mhz - ch3_nucs[3].A_fc_mhz) < 1e-2 &&
                     ch3_rep.max_closure_error_mhz < 5.0;

    aim_wfn *rohf_ch3 = aim_wfn_from_geometry(ctx, 4, z_ch3, xyz_ch3, 0, 2, NULL);
    aim_epr_nucleus_result rohf_nucs[4];
    aim_epr_hyperfine_report rohf_rep;
    int ok_ch3_rohf = rohf_ch3 &&
                      aim_eval_epr_hyperfine(ctx, rohf_ch3, NULL, 16, rohf_nucs, NULL, &rohf_rep) == AIM_OK &&
                      rohf_nucs[0].A_fc_mhz > 0.0;

    aim_wfn_destroy(g_ch3);
    aim_wfn_destroy(rohf_ch3);
    if (!expect(ok_ch3_gas && ok_ch3_rohf,
                "Planar CH3 GASSCF achieves exact S^2=0.75, positive 13C and negative McConnell 1H polarization")) return 0;

    /* 3. OH radical GASSCF rigid-translation origin invariance. The contact term is not stationary in the state: its error is
     * linear in the orbital gradient at which the GASSCF stops, and the default of 1e-5 leaves the 17O coupling 2e-4 MHz apart in
     * two translated copies (6e-7 of its size) and 0.025 MHz from the converged value. The translation is exact, so what the test
     * measures is convergence: it asks for the gradient of 1e-8, at which the copies agree to 1e-6 MHz (CONVENTIONS.md, GASSCF
     * convergence of a property that is not stationary). */
    const double z_oh[2] = {8.0, 1.0};
    const double xyz_oh1[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.832};
    const double shift[3] = {3.7, -2.1, 4.5};
    const double xyz_oh2[6] = {shift[0], shift[1], shift[2], shift[0], shift[1], 1.832 + shift[2]};
    aim_gasscf_spec oh_spec;
    memset(&oh_spec, 0, sizeof(oh_spec));
    oh_spec.n_inactive = -1;
    oh_spec.grad_tol = 1e-8;
    oh_spec.max_iterations = 200;
    aim_gasscf_solve_report gr1, gr2;
    aim_wfn *oh1 = aim_wfn_gasscf_from_geometry(ctx, 2, z_oh, xyz_oh1, 0, 2, &oh_spec, &gr1);
    aim_wfn *oh2 = aim_wfn_gasscf_from_geometry(ctx, 2, z_oh, xyz_oh2, 0, 2, &oh_spec, &gr2);
    if (!oh1) fprintf(stderr, "GASSCF of OH returned NULL (status %d): %s\n", (int)gr1.status, gr1.detail);
    if (!oh2) fprintf(stderr, "GASSCF of the shifted OH returned NULL (status %d): %s\n", (int)gr2.status, gr2.detail);
    aim_epr_nucleus_result on1[2], on2[2];
    aim_epr_hyperfine_report or1, or2;
    int ok_oh = oh1 && oh2 &&
                aim_eval_epr_hyperfine(ctx, oh1, NULL, 12, on1, NULL, &or1) == AIM_OK &&
                aim_eval_epr_hyperfine(ctx, oh2, NULL, 12, on2, NULL, &or2) == AIM_OK &&
                or1.spin_contamination < 1e-10 && or2.spin_contamination < 1e-10;
    for (int a = 0; a < 2 && ok_oh; ++a) {
        if (!hyperfine_invariants_agree(&on1[a], &on2[a], 1e-5)) ok_oh = 0;
    }
    aim_wfn_destroy(oh1);
    aim_wfn_destroy(oh2);
    if (!expect(ok_oh, "OH radical GASSCF EPR hyperfine (FC, isotropic, and the invariants of the SD and PSO tensors) is translationally invariant")) return 0;
    return 1;
}

static int test_nmr_j_h2_hd_h2o_and_abx_hook(aim_ctx *ctx)
{
    /* 1. H2 / HD RHF and GASSCF Ramsey J and isotope-invariant K */
    const double z_h2[2] = {1.0, 1.0};
    const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    aim_wfn *h2_rhf = aim_wfn_from_geometry(ctx, 2, z_h2, xyz_h2, 0, 1, NULL);
    aim_gasscf_solve_report gr_h2;
    aim_wfn *h2_gas = aim_wfn_gasscf_from_geometry(ctx, 2, z_h2, xyz_h2, 0, 1, NULL, &gr_h2);
    if (!h2_gas) fprintf(stderr, "GASSCF of H2 returned NULL (status %d): %s\n", (int)gr_h2.status, gr_h2.detail);

    const int32_t m_h2[2] = {1, 1}, m_hd[2] = {1, 2};
    aim_nmr_j_pair_result p_rhf, p_hd_rhf, p_gas;
    aim_nmr_j_report r_rhf, r_hd_rhf, r_gas;
    double b_rhf[12], b_gas[12];
    int ok_h2 = h2_rhf && h2_gas &&
                aim_eval_nmr_j_coupling(ctx, h2_rhf, m_h2, 1, 12, &p_rhf, b_rhf, &r_rhf) == AIM_OK &&
                aim_eval_nmr_j_coupling(ctx, h2_rhf, m_hd, 1, 12, &p_hd_rhf, NULL, &r_hd_rhf) == AIM_OK &&
                aim_eval_nmr_j_coupling(ctx, h2_gas, m_h2, 1, 12, &p_gas, b_gas, &r_gas) == AIM_OK &&
                p_rhf.J_iso_hz > 0.0 && p_gas.J_iso_hz > 0.0 &&
                fabs(p_gas.J_fc_sd_cross_hz[0] + p_gas.J_fc_sd_cross_hz[4] + p_gas.J_fc_sd_cross_hz[8]) < 1e-10 &&
                fabs(p_rhf.K_iso_si_1e19 - p_hd_rhf.K_iso_si_1e19) < 1e-6 &&
                fabs((p_rhf.J_iso_hz / p_hd_rhf.J_iso_hz) - (AIM_G_PROTON / AIM_G_DEUTERON)) < 1e-5 &&
                r_rhf.max_closure_error_hz < 1.0 && r_gas.max_closure_error_hz < 1.0;
    aim_wfn_destroy(h2_rhf);
    aim_wfn_destroy(h2_gas);
    if (!expect(ok_h2, "H2/HD RHF & GASSCF J_AB, reduced K_AB invariance, and closure")) return 0;

    /* 2. H2O oxygen-bridge contribution to 2J(H1-H2) and internal A2 ABX spectrum */
    const double z_w[3] = {8.0, 1.0, 1.0};
    const double xyz_w[9] = {0.0, 0.0, 0.0, 0.0, 1.43, 1.11, 0.0, -1.43, 1.11};
    aim_wfn *w_h2o = aim_wfn_from_geometry(ctx, 3, z_w, xyz_w, 0, 1, NULL);
    aim_nmr_j_pair_result pairs_w[3];
    aim_nmr_j_report rep_w;
    int ok_h2o = w_h2o && aim_eval_nmr_j_coupling(ctx, w_h2o, NULL, 3, 12, pairs_w, NULL, &rep_w) == AIM_OK &&
                 rep_w.n_pairs == 3 && fabs(pairs_w[2].J_bridge_other_iso_hz) > 1e-3 &&
                 rep_w.max_closure_error_hz < 2.0;

    const int32_t sel_h[2] = {1, 2};
    aim_nmr_spin_site h_sites[2];
    aim_nmr_transition_line h_lines[32];
    aim_nmr_spectrum_report h_srep;
    int ok_mol_int = ok_h2o &&
                     aim_eval_nmr_abx_molecule(ctx, w_h2o, 2, sel_h, NULL, NULL, NULL,
                                               14.1, 32, h_sites, h_lines, &h_srep) == AIM_OK &&
                     strcmp(h_srep.regime_label, "A2") == 0;
    aim_wfn_destroy(w_h2o);
    if (!expect(ok_mol_int, "H2O bridge J(H1-H2) through Omega_O and internal A2 ABX call")) return 0;

    /* 3. Host-tensor hook aim_eval_nmr_abx_molecule with wfn_opt == NULL */
    const int32_t idx3[3] = {0, 1, 2};
    const double h_sig[3] = {30.0, 29.96, 180.0};
    const double h_j[9] = {0.0, 14.0, 18.0, 14.0, 0.0, 6.0, 18.0, 6.0, 0.0};
    aim_nmr_spin_site hook_sites[3];
    memset(hook_sites, 0, sizeof(hook_sites));
    hook_sites[0].atomic_number = 1; hook_sites[0].mass_number = 1;
    hook_sites[1].atomic_number = 1; hook_sites[1].mass_number = 1;
    hook_sites[2].atomic_number = 9; hook_sites[2].mass_number = 19;
    aim_nmr_transition_line hook_lines[64];
    aim_nmr_spectrum_report hook_rep;
    int ok_hook = aim_eval_nmr_abx_molecule(ctx, NULL, 3, idx3, NULL, h_sig, h_j,
                                            14.1, 64, hook_sites, hook_lines, &hook_rep) == AIM_OK &&
                  strcmp(hook_rep.regime_label, "ABX") == 0 &&
                  hook_rep.n_lines == 14 && fabs(hook_rep.total_intensity - 3.0) < 1e-9;
    if (!expect(ok_hook, "Host-tensor hook aim_eval_nmr_abx_molecule solves ABX cleanly")) return 0;

    return 1;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(ctx != NULL, "create aim context")) return 1;

    int ok = test_isotopes() &&
             test_ab_and_abx_spectra() &&
             test_epr_h_ch3_and_oh(ctx) &&
             test_nmr_j_h2_hd_h2o_and_abx_hook(ctx);

    aim_ctx_destroy(ctx);
    if (!ok) return 1;
    printf("PASS: spin-pure GASSCF, CODATA-2022 isotopes, HSF EPR hyperfine, Ramsey J/K, and AB/ABX spectra verified.\n");
    return 0;
}
