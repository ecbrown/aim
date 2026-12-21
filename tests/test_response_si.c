/*
 * test_response_si.c — Verifies State Interaction <Psi_0|Op|Psi_1> & Flux-Corrected
 *                      GIAO Magnetic Susceptibility / NMR Shielding Basin Closure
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
#if defined(_WIN32)
#  include <process.h>
#  define AIM_RSP_TEST_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_RSP_TEST_PID() ((int)getpid())
#endif

static int expect(int cond, const char *msg)
{
    if (!cond) {
        fprintf(stderr, "FAIL: %s\n", msg);
        return 0;
    }
    return 1;
}

static int test_stationary_one_electron_p_null_mode(aim_ctx *ctx)
{
    const double z = 1.0, xyz[3] = {0.0, 0.0, 0.0};
    const int32_t shell_atom[2] = {0, 0}, shell_l[2] = {0, 1}, shell_nprim[2] = {1, 1};
    const double exponents[2] = {1e-6, 0.045}, coefficients[2] = {1.0, 1.0};
    const double occupations[4] = {1.0, 0.0, 0.0, 0.0};
    /* AO order is one diffuse s function followed by the three real p functions. */
    const double orbitals[16] = {
        0.0, 1.0, 0.0, 0.0,
        0.0, 0.0, 1.0, 0.0,
        0.0, 0.0, 0.0, 1.0,
        1.0, 0.0, 0.0, 0.0
    };
    aim_wfn *w = aim_wfn_create_gto(1, &z, xyz, 2, shell_atom, shell_l, shell_nprim,
                                    exponents, coefficients, 0, 1, 4, occupations, orbitals);
    if (!expect(w != NULL, "construct exact one-electron p-shell fixture")) return 0;

    double S[16] = {0.0}, T[16] = {0.0}, V[16] = {0.0};
    int32_t integral_rc = aim_md_int1e(w, S, T, V);
    int stationarity_ok = integral_rc == AIM_OK;
    double energy_s = NAN, energy_px = NAN, energy_py = NAN, energy_pz = NAN, residual = INFINITY;
    if (stationarity_ok) {
        const double h_s = T[0] + V[0];
        const double h_px = T[5] + V[5];
        const double h_py = T[10] + V[10];
        const double h_pz = T[15] + V[15];
        energy_s = h_s / S[0];
        energy_px = h_px / S[5];
        energy_py = h_py / S[10];
        energy_pz = h_pz / S[15];
        residual = 0.0;
        for (int32_t mu = 0; mu < 4; ++mu) {
            const double h_mu_px = T[(size_t)mu * 4u + 1u] + V[(size_t)mu * 4u + 1u];
            const double s_mu_px = S[(size_t)mu * 4u + 1u];
            residual = fmax(residual, fabs(h_mu_px - energy_px * s_mu_px));
        }
        stationarity_ok = S[5] > 0.0 && fabs(S[5] - 1.0) <= 1e-10 &&
                          fabs(energy_px - energy_py) <= 1e-10 &&
                          fabs(energy_px - energy_pz) <= 1e-10 &&
                          energy_px + 1e-4 < energy_s && residual <= 1e-10;
    }
    if (!stationarity_ok) {
        fprintf(stderr, "FAIL: exact one-electron p fixture is not an S-normalized lowest Fock eigenvector "
                        "(integral rc %d, s/px/py/pz %.12g/%.12g/%.12g/%.12g Ha, residual %.3e)\n",
                (int)integral_rc, energy_s, energy_px, energy_py, energy_pz, residual);
        aim_wfn_destroy(w);
        return 0;
    }

    aim_electric_response_report rep;
    memset(&rep, 0, sizeof(rep));
    const int32_t rc = aim_eval_electric_response(ctx, w, 0, NULL, NULL, &rep);
    const int null_mode_ok = rc == AIM_ERR_PRECISION && rep.null_mode_occupied == 0 &&
                             rep.null_mode_virtual >= 0 && rep.null_mode_virtual < 2 &&
                             isfinite(rep.null_mode_eigenvalue_ha) && fabs(rep.null_mode_eigenvalue_ha) <= 1e-12 &&
                             isfinite(rep.null_mode_ratio) && rep.null_mode_ratio >= 0.0 &&
                             rep.null_mode_ratio < 1e-8;
    if (!null_mode_ok)
        fprintf(stderr, "FAIL: exact p-shell rotational null mode was not identified "
                        "(rc %d, occupied/virtual %d/%d, eigenvalue %.3e Ha, ratio %.3e)\n",
                (int)rc, (int)rep.null_mode_occupied, (int)rep.null_mode_virtual,
                rep.null_mode_eigenvalue_ha, rep.null_mode_ratio);
    aim_wfn_destroy(w);
    return null_mode_ok;
}

static int32_t response_test_workers(void)
{
    int32_t workers = AIM_TEST_THREAD_COUNT;
    if (workers > AIM_TEST_THREAD_RESERVATION) workers = AIM_TEST_THREAD_RESERVATION;
    return workers;
}

static int32_t response_test_outer_workers(int32_t task_count)
{
    const int32_t workers = response_test_workers();
    return workers < task_count ? workers : task_count;
}

static int copy_wfx_without_basis_shell_archive(const char *input_path, const char *output_path)
{
    static const char *const tags[] = {
        "AIM Basis Shell Record Count", "AIM Basis Shell Records", "AIM Basis Shell Primitive Offsets",
        "AIM Basis Shell Primitive Exponents", "AIM Basis Shell Contraction Coefficients",
        "AIM Large Basis Shell Record Count", "AIM Large Basis Shell Records",
        "AIM Large Basis Shell Primitive Offsets", "AIM Large Basis Shell Primitive Exponents",
        "AIM Large Basis Shell Contraction Coefficients"};
    FILE *input = fopen(input_path, "rb");
    FILE *output = input ? fopen(output_path, "wb") : NULL;
    if (!input || !output) {
        if (input) fclose(input);
        if (output) fclose(output);
        return 0;
    }
    char line[4096];
    int skipping = -1, ok = 1;
    while (fgets(line, sizeof(line), input)) {
        if (skipping >= 0) {
            char close[160];
            int n = snprintf(close, sizeof(close), "</%s>", tags[skipping]);
            if (n < 0 || (size_t)n >= sizeof(close)) { ok = 0; break; }
            if (strstr(line, close)) skipping = -1;
            continue;
        }
        int removed = 0;
        for (size_t i = 0; i < sizeof(tags) / sizeof(tags[0]); ++i) {
            char open[160], close[160];
            int no = snprintf(open, sizeof(open), "<%s>", tags[i]);
            int nc = snprintf(close, sizeof(close), "</%s>", tags[i]);
            if (no < 0 || (size_t)no >= sizeof(open) || nc < 0 || (size_t)nc >= sizeof(close)) {
                ok = 0;
                break;
            }
            if (strstr(line, open)) {
                if (!strstr(line, close)) skipping = (int)i;
                removed = 1;
                break;
            }
        }
        if (!ok) break;
        if (!removed && fputs(line, output) == EOF) { ok = 0; break; }
    }
    if (ferror(input) || skipping >= 0) ok = 0;
    if (fclose(input) != 0) ok = 0;
    if (fclose(output) != 0) ok = 0;
    return ok;
}

int main(int argc, char **argv)
{
    if (argc != 1 && (argc != 3 || strcmp(argv[1], "--fixture-wfx") != 0)) return 2;
    if (!expect(aim_test_serial_openblas(), "serial OpenBLAS test budget")) return 1;

    const double z_w[3] = {8.0, 1.0, 1.0};
    const double x_w[9] = {0.0, 0.0, 0.0, 0.0, 1.43, 1.11, 0.0, -1.43, 1.11};
    if (argc == 3) {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, response_test_workers());
        if (!expect(ctx != NULL, "create context")) return 1;
        aim_wfn *fixture = aim_wfn_from_geometry(ctx, 3, z_w, x_w, 0, 0, NULL);
        int ok = fixture && aim_wfn_write_wfx3(fixture, argv[2]) == AIM_OK;
        aim_wfn_destroy(fixture);
        aim_ctx_destroy(ctx);
        return !ok;
    }

    /* Normalized co-centered exp(-r^2) s and Cartesian p orbitals have a
     * dipole magnitude of 1/2 bohr and a derivative matrix element of 1. */
    {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, response_test_workers());
        if (!expect(ctx != NULL, "create context")) return 1;
        const double z[] = {1.0}, xyz[3] = {0.0, 0.0, 0.0};
        const int32_t at[] = {0, 0}, l[] = {0, 1}, np[] = {1, 1};
        const double alpha[] = {1.0, 1.0}, cf[] = {1.0, 1.0}, occ[] = {1.0}, mo[] = {1.0, 0.0, 0.0, 0.0};
        aim_wfn *atom = aim_wfn_create_gto(1, z, xyz, 2, at, l, np, alpha, cf, 1, 1, 1, occ, mo);
        double tdm[16] = {0.0};
        tdm[1] = 1.0;
        aim_state_interaction_atom si_atom;
        aim_state_interaction_report r;
        if (!expect(atom && aim_eval_state_interaction(ctx, atom, atom, tdm, 1.0, &si_atom, &r) == AIM_OK &&
                    fabs(r.sum_q_trans) < 1e-10 && r.closure_error_mu < 1e-10 && r.closure_error_mag < 1e-10 &&
                    fabs(r.mu_length_exact[0] + 0.5) < 1e-10 &&
                    fabs(si_atom.dipole_local[0] + 0.5) < 1e-10 &&
                    fabs(si_atom.dipole_flux_ct[0]) < 1e-10 &&
                    fabs(r.oscillator_strength_len - 1.0/6.0) < 1e-10,
                    "one-center s-p electronic transition-dipole sign, oscillator strength and closure")) return 1;

        double density_tdm[16] = {0.0};
        density_tdm[0] = 1.0;
        aim_state_interaction_atom density_atom;
        aim_state_interaction_report density_rep;
        if (!expect(aim_eval_state_interaction(ctx, atom, atom, density_tdm, 1.0,
                                               &density_atom, &density_rep) == AIM_OK &&
                    fabs(density_rep.overlap_01 - 1.0) < 1e-10 &&
                    fabs(density_atom.q_trans + 1.0) < 1e-8 &&
                    fabs(density_rep.sum_q_trans + density_rep.overlap_01) < 1e-8 &&
                    fabs(density_atom.dipole_local[0]) < 1e-8 &&
                    fabs(density_atom.dipole_local[1]) < 1e-8 &&
                    fabs(density_atom.dipole_local[2]) < 1e-8,
                    "one-center analytic electronic transition-charge sign and overlap relation")) return 1;
        aim_wfn_destroy(atom);

        atom = aim_wfn_create_gto(1, z, xyz, 1, at, l, np, alpha, cf, 1, 1, 1, occ, mo);
        aim_magnetic_atom_result mag;
        double sigma_ppm = 1e6 * 2.0 * sqrt(2.0 / acos(-1.0)) / (3.0 * AIM_C_AU * AIM_C_AU);
        if (!expect(atom &&
                    aim_eval_state_interaction(ctx, atom, atom, NULL, 0.0, NULL, &r) == AIM_ERR_UNSUPPORTED &&
                    aim_eval_magnetic_response(ctx, atom, &mag, NULL, NULL) == AIM_OK &&
                    fabs(mag.nmr_sigma_iso_ppm - sigma_ppm) < 1e-8,
                    "one-orbital atom has no frontier transition and has analytic diamagnetic shielding")) return 1;
        aim_wfn_destroy(atom);
        aim_ctx_destroy(ctx);
    }
    /* The null-mode contract is tested on an exact stationary one-electron p shell below:
     * its occupied p orbital is a lowest Fock eigenvector and its two rotations into the
     * degenerate virtual p partners have zero curvature. Keep the compact OH- point as a
     * separate root-selection diagnostic. Its ordinary LOWEST route may withhold the
     * stationary broken-symmetry root when exact Hessian stability is unclassified; that
     * refusal must not be mistaken for a response-null-mode result. */
    aim_ctx *p_ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, response_test_workers());
    if (!expect(p_ctx != NULL, "create stationary p-shell response context")) return 1;
    const int p_null_mode_ok = test_stationary_one_electron_p_null_mode(p_ctx);
    aim_ctx_destroy(p_ctx);
    if (!p_null_mode_ok) return 1;
    {
        const double z_oh[2] = {8.0, 1.0};
        const double x_oh[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.83};
        aim_ctx *oh_ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
        if (!expect(oh_ctx != NULL, "create OH- root-selection context")) return 1;
        aim_wfn *oh = aim_wfn_from_geometry(oh_ctx, 2, z_oh, x_oh, -1, 1, NULL);
        if (!oh) {
            const char *detail = aim_last_error_detail();
            const int exact_lowest_refusal = detail &&
                strstr(detail, "LOWEST no eligible Newton") != NULL &&
                strstr(detail, "core rc0") != NULL &&
                strstr(detail, "A1 gap") != NULL &&
                strstr(detail, "H0/") != NULL;
            if (!expect(exact_lowest_refusal,
                        "OH- LOWEST refuses only its stationary Aufbau branch with unclassified stability")) {
                fprintf(stderr, "OH- LOWEST detail: %s\n", detail ? detail : "unavailable");
                aim_ctx_destroy(oh_ctx);
                return 1;
            }
            fprintf(stderr, "NOTE: OH- at 1.83 bohr is a stationary Aufbau root with unclassified stability; "
                            "LOWEST withholds it, so no OH- response mode is claimed.\n");
        } else {
            aim_electric_response_report oh_rep;
            memset(&oh_rep, 0, sizeof(oh_rep));
            const int32_t oh_rc = aim_eval_electric_response(oh_ctx, oh, 0, NULL, NULL, &oh_rep);
            if (!expect(oh_rc == AIM_OK ||
                        (oh_rc == AIM_ERR_PRECISION && oh_rep.null_mode_occupied >= 0),
                        "eligible OH- branch reaches a stationary response result or names its null mode")) {
                aim_wfn_destroy(oh);
                aim_ctx_destroy(oh_ctx);
                return 1;
            }
            aim_wfn_destroy(oh);
        }
        aim_ctx_destroy(oh_ctx);
    }
    /* 1. H2O State Interaction <Psi_0|Op|Psi_1> over state-averaged selector basins */
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, response_test_workers());
    if (!expect(ctx != NULL, "create context")) return 1;
    double e0 = 0.0;
    aim_wfn *w_h2o = aim_wfn_from_geometry(ctx, 3, z_w, x_w, 0, 0, &e0);
    if (!expect(w_h2o != NULL, "SCF H2O")) return 1;

    aim_state_interaction_atom si_at[3];
    aim_state_interaction_report si_rep;
    aim_state_interaction_report coarse;
    if (!expect(aim_ctx_set_param_f64(ctx, "quad.tol", 1e-3) == AIM_OK &&
                aim_eval_state_interaction(ctx, w_h2o, w_h2o, NULL, 0.0, NULL, &coarse) == AIM_OK &&
                aim_ctx_set_param_f64(ctx, "quad.tol", 1e-7) == AIM_OK &&
                aim_eval_state_interaction(ctx, w_h2o, w_h2o, NULL, 0.0, si_at, &si_rep) == AIM_OK &&
                si_rep.closure_error_mu < 0.1 * coarse.closure_error_mu &&
                si_rep.n_atoms == 3 &&
                fabs(si_rep.overlap_01) < 1e-10 &&
                fabs(si_rep.sum_q_trans) < 1e-5 &&
                si_rep.closure_error_mu < 1e-5 &&
                si_rep.closure_error_mag < 1e-10,
                "H2O <Psi_0|Op|Psi_1> orthogonality, CT sum=0, and dipole/magnetic closure")) {
        return 1;
    }

    /* Repeat under 3D translation (+7, -5, +10) bohr to verify transition invariance */
    double x_shift[9];
    for (int i = 0; i < 3; ++i) {
        x_shift[3 * i + 0] = x_w[3 * i + 0] + 7.0;
        x_shift[3 * i + 1] = x_w[3 * i + 1] - 5.0;
        x_shift[3 * i + 2] = x_w[3 * i + 2] + 10.0;
    }
    aim_wfn *w_shift = aim_wfn_from_geometry(ctx, 3, z_w, x_shift, 0, 0, NULL);
    if (!expect(w_shift != NULL, "SCF shifted H2O")) return 1;

    aim_state_interaction_atom si_sh[3];
    aim_state_interaction_report si_rep_sh;
    if (!expect(aim_eval_state_interaction(ctx, w_shift, w_shift, NULL, 0.0, si_sh, &si_rep_sh) == AIM_OK &&
                fabs(si_rep_sh.oscillator_strength_len - si_rep.oscillator_strength_len) < 1e-7 &&
                fabs(si_rep_sh.closure_error_mu - si_rep.closure_error_mu) < 1e-10,
                "<Psi_0|Op|Psi_1> oscillator strength & basin closure invariant under (+7,-5,+10) shift")) {
        return 1;
    }

    /* 2. Flux-Corrected GIAO Magnetic Susceptibility & NMR Shielding on H2O vs shifted H2O */
    aim_magnetic_atom_result mag_at[3], mag_sh[3];
    double nmr_mat[9], nmr_mat_sh[9];
    aim_magnetic_response_report mrep, mrep_sh;
    if (!expect(aim_eval_magnetic_response(ctx, w_h2o, mag_at, nmr_mat, &mrep) == AIM_OK &&
                aim_eval_magnetic_response(ctx, w_shift, mag_sh, nmr_mat_sh, &mrep_sh) == AIM_OK &&
                aim_ctx_set_param_f64(ctx, "quad.tol", 1e-6) == AIM_OK,
                "evaluate GIAO magnetic susceptibility and NMR shielding")) {
        return 1;
    }
    /* Independent restricted HF GIAO control (PySCF 2.15.1, pyscf-properties,
     * matching compact contracted basis, nuclear geometry and charge). */
    const double c2 = AIM_C_AU * AIM_C_AU;
    const double native_chi[2] = {-1.3781441215182, -1.7029683717056};
    const double molecular_chi[2] = {c2 * mrep.chi_iso_mol_au, c2 * mrep.chi_zz_mol_au};
    double regional_chi[2] = {0.0, 0.0};
    for (int a = 0; a < 3; ++a) {
        regional_chi[0] += c2 * mag_at[a].chi_iso_total_au;
        regional_chi[1] += c2 * mag_at[a].chi_zz_total_au;
    }
    const char *const components[2] = {"iso", "zz"};
    int chi_closure_ok = 1;
    for (int k = 0; k < 2; ++k) {
        double d_mol = molecular_chi[k] - native_chi[k];
        double d_reg = regional_chi[k] - molecular_chi[k];
        double d_native = regional_chi[k] - native_chi[k];
        printf("H2O GIAO current moment chi_%s (field au): PySCF=%.10f AIM molecular=%.10f AIM regional=%.10f\n"
               "  molecular-native=%+.3e regional-molecular=%+.3e regional-native=%+.3e\n",
               components[k], native_chi[k], molecular_chi[k], regional_chi[k], d_mol, d_reg, d_native);
        if (!(fabs(d_mol) < 1e-6 && fabs(d_reg) < 2e-4 && fabs(d_native) < 2.01e-4))
            chi_closure_ok = 0;
    }
    int response_ref_ok = fabs(e0 + 72.90978663651613) < 1e-9 &&
                fabs(mag_at[0].nmr_sigma_iso_ppm + 1104.883409377351) < 0.02 &&
                fabs(mag_at[1].nmr_sigma_iso_ppm - 19.649302450557) < 0.02 &&
                fabs(mag_at[2].nmr_sigma_iso_ppm - 19.649302450558) < 0.02 &&
                chi_closure_ok &&
                mrep.closure_error_chi < 1e-8 && mrep_sh.closure_error_chi < 1e-8 &&
                fabs(mrep_sh.chi_iso_mol_au - mrep.chi_iso_mol_au) < 1e-8 &&
                fabs(mrep_sh.chi_zz_mol_au - mrep.chi_zz_mol_au) < 1e-8 &&
                fabs(mag_sh[0].nmr_sigma_iso_ppm - mag_at[0].nmr_sigma_iso_ppm) < 1e-5 &&
                fabs(mag_sh[1].nmr_sigma_iso_ppm - mag_at[1].nmr_sigma_iso_ppm) < 1e-5;
    if (!response_ref_ok) {
        fprintf(stderr, "GIAO ref diagnostics: E=%.12f; sigma=(%.9f, %.9f, %.9f) ppm; "
                        "chi_iso*c2=%.12f chi_zz*c2=%.12f; closures=(%.3e, %.3e); "
                        "shift dchi=(%.3e, %.3e), dSigma=(%.3e, %.3e)\n",
                e0, mag_at[0].nmr_sigma_iso_ppm, mag_at[1].nmr_sigma_iso_ppm,
                mag_at[2].nmr_sigma_iso_ppm, mrep.chi_iso_mol_au*AIM_C_AU*AIM_C_AU,
                mrep.chi_zz_mol_au*AIM_C_AU*AIM_C_AU, mrep.closure_error_chi,
                mrep_sh.closure_error_chi, mrep_sh.chi_iso_mol_au - mrep.chi_iso_mol_au,
                mrep_sh.chi_zz_mol_au - mrep.chi_zz_mol_au,
                mag_sh[0].nmr_sigma_iso_ppm - mag_at[0].nmr_sigma_iso_ppm,
                mag_sh[1].nmr_sigma_iso_ppm - mag_at[1].nmr_sigma_iso_ppm);
        fprintf(stderr, "NMR basin-matrix translation diagnostics (target row, source-basin column; ppm):\n");
        for (int target = 0; target < 3; ++target) {
            for (int source = 0; source < 3; ++source) {
                size_t p = (size_t)target * 3u + (size_t)source;
                fprintf(stderr, "  (%d,%d): %.12g -> %.12g  delta=%+.3e\n", target, source,
                        nmr_mat[p], nmr_mat_sh[p], nmr_mat_sh[p] - nmr_mat[p]);
            }
        }
        /* Failure-only C1 comparison isolates point-group folding from the
         * target-nucleus Biot-Savart quadrature without changing the normal gate. */
        aim_ctx *c1_ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, response_test_workers());
        if (c1_ctx && aim_ctx_set_param_str(c1_ctx, "sym.mode", "off", NULL, 0) == AIM_OK &&
            aim_ctx_set_param_f64(c1_ctx, "quad.tol", 1e-7) == AIM_OK) {
            aim_magnetic_atom_result c1_at[3], c1_sh[3];
            double c1_mat[9], c1_mat_sh[9];
            aim_magnetic_response_report c1_rep, c1_rep_sh;
            int32_t c1_rc = aim_eval_magnetic_response(c1_ctx, w_h2o, c1_at, c1_mat, &c1_rep);
            if (c1_rc == AIM_OK)
                c1_rc = aim_eval_magnetic_response(c1_ctx, w_shift, c1_sh, c1_mat_sh, &c1_rep_sh);
            fprintf(stderr, "sym.mode=off translation diagnostic: status=%d", (int)c1_rc);
            if (c1_rc == AIM_OK) {
                fprintf(stderr, " dSigma(O)=%+.3e ppm; O,O basin delta=%+.3e ppm\n",
                        c1_sh[0].nmr_sigma_iso_ppm - c1_at[0].nmr_sigma_iso_ppm,
                        c1_mat_sh[0] - c1_mat[0]);
            } else {
                fprintf(stderr, "\n");
            }
        }
        if (c1_ctx) aim_ctx_destroy(c1_ctx);
    }
    if (!expect(response_ref_ok,
                "independent GIAO shielding, analytic molecular current moment and translation invariance")) {
        return 1;
    }

    /* Exported WFX and AIM-H5 retain the primitive density representation.
     * The response bridge must prove the archived shells span those orbitals,
     * then evaluate in the native contracted AO virtual space. */
    {
        const int pid = AIM_RSP_TEST_PID();
        char wfx_path[512], bare_wfx_path[512], h5_path[512];
        snprintf(wfx_path, sizeof(wfx_path), "%s/response_si_%d.wfx", AIM_BINARY_DIR, pid);
        snprintf(bare_wfx_path, sizeof(bare_wfx_path), "%s/response_si_bare_%d.wfx", AIM_BINARY_DIR, pid);
        snprintf(h5_path, sizeof(h5_path), "%s/response_si_%d.aimh5", AIM_BINARY_DIR, pid);
        remove(wfx_path); remove(bare_wfx_path); remove(h5_path);
        if (!expect(aim_wfn_write_wfx3(w_h2o, wfx_path) == AIM_OK,
                    "export contracted H2O response fixture with shell archive")) return 1;

        aim_wfn *from_wfx = aim_wfn_load_file(wfx_path, NULL, NULL, NULL, NULL);
        aim_wfn_basis_shells basis;
        aim_magnetic_atom_result direct_coarse_atoms[3], wfx_atoms[3];
        aim_magnetic_response_report direct_coarse, wfx_rep;
        int wfx_ok = from_wfx && aim_wfn_get_basis_shells(from_wfx, &basis) == AIM_OK && basis.n_shells > 0 &&
                     aim_ctx_set_param_f64(ctx, "quad.tol", 1e-3) == AIM_OK &&
                     aim_eval_magnetic_response(ctx, w_h2o, direct_coarse_atoms, NULL, &direct_coarse) == AIM_OK &&
                     aim_eval_magnetic_response(ctx, from_wfx, wfx_atoms, NULL, &wfx_rep) == AIM_OK &&
                     fabs(wfx_rep.chi_iso_mol_au - direct_coarse.chi_iso_mol_au) < 1e-10 &&
                     fabs(wfx_rep.chi_zz_mol_au - direct_coarse.chi_zz_mol_au) < 1e-10 &&
                     fabs(wfx_rep.closure_error_chi - direct_coarse.closure_error_chi) < 1e-9;
        for (int a = 0; a < 3 && wfx_ok; ++a) {
            if (fabs(wfx_atoms[a].chi_iso_total_au - direct_coarse_atoms[a].chi_iso_total_au) > 1e-9 ||
                fabs(wfx_atoms[a].chi_zz_total_au - direct_coarse_atoms[a].chi_zz_total_au) > 1e-9)
                wfx_ok = 0;
        }
        if (!expect(wfx_ok, "WFX shell archive restores contracted response and preserves regional current moments"))
            return 1;
        aim_wfn_destroy(from_wfx);

        if (!expect(copy_wfx_without_basis_shell_archive(wfx_path, bare_wfx_path),
                    "write WFX response fixture without shell archive")) return 1;
        aim_wfn *without_archive = aim_wfn_load_file(bare_wfx_path, NULL, NULL, NULL, NULL);
        aim_magnetic_response_report rejected_rep;
        int reject_ok = without_archive &&
            aim_eval_magnetic_response(ctx, without_archive, NULL, NULL, &rejected_rep) == AIM_ERR_UNSUPPORTED;
        if (!expect(reject_ok, "reject imported raw WFX response when its contracted shell archive is absent"))
            return 1;
        aim_wfn_destroy(without_archive);

        if (aim_has_hdf5()) {
            if (!expect(aim_wfx_to_h5(wfx_path, h5_path) == AIM_OK,
                        "round-trip contracted response fixture through AIM-H5")) return 1;
            aim_wfn *from_h5 = aim_wfn_load_file(h5_path, NULL, NULL, NULL, NULL);
            aim_magnetic_atom_result h5_atoms[3];
            aim_magnetic_response_report h5_rep;
            int h5_ok = from_h5 && aim_wfn_get_basis_shells(from_h5, &basis) == AIM_OK && basis.n_shells > 0 &&
                        aim_eval_magnetic_response(ctx, from_h5, h5_atoms, NULL, &h5_rep) == AIM_OK &&
                        fabs(h5_rep.chi_iso_mol_au - direct_coarse.chi_iso_mol_au) < 1e-10 &&
                        fabs(h5_rep.chi_zz_mol_au - direct_coarse.chi_zz_mol_au) < 1e-10 &&
                        fabs(h5_rep.closure_error_chi - direct_coarse.closure_error_chi) < 1e-9;
            for (int a = 0; a < 3 && h5_ok; ++a) {
                if (fabs(h5_atoms[a].chi_iso_total_au - direct_coarse_atoms[a].chi_iso_total_au) > 1e-9 ||
                    fabs(h5_atoms[a].chi_zz_total_au - direct_coarse_atoms[a].chi_zz_total_au) > 1e-9)
                    h5_ok = 0;
            }
            if (!expect(h5_ok, "AIM-H5 shell archive restores contracted response and preserves regional current moments"))
                return 1;
            aim_wfn_destroy(from_h5);
        }
        remove(wfx_path); remove(bare_wfx_path); remove(h5_path);
    }

    aim_wfn_destroy(w_shift);
    aim_wfn_destroy(w_h2o);
    aim_ctx_destroy(ctx);
    printf("PASS: <Psi_0|Op|Psi_1> state interaction (closure=%.2e) & GIAO chi/NMR (closure=%.2e, keith_frac=%.3f) verified.\n",
           si_rep.closure_error_mu, mrep.closure_error_chi, mrep.keith_local_fraction);
    return 0;
}
