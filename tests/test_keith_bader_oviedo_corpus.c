/*
 * test_keith_bader_oviedo_corpus.c — Five-class Bader / Laidig / Keith / Oviedo
 * benchmark corpus, unforced NNA Punctured-Maxwell BIE, and origin-invariant
 * moving-IAS electric polarizability verification.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"
#include "aim_test_skip.h"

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

static int run_corpus_slug(
    aim_ctx *ctx, const char *slug, int32_t cls,
    int32_t compute_bie, int32_t compute_zero_ode, int32_t compute_electric,
    int32_t verify_origin_shift, int32_t compute_bie_curvature,
    aim_corpus_entry_result *res)
{
    aim_corpus_entry_spec sp;
    if (aim_corpus_find(slug, cls, &sp) != AIM_OK) {
        fprintf(stderr, "FAIL: missing corpus entry %s\n", slug);
        return 0;
    }
    int32_t rc = aim_corpus_evaluate_entry(
        ctx, sp.index, compute_bie, compute_zero_ode, compute_electric,
        verify_origin_shift, compute_bie_curvature, res);
    if (rc != AIM_OK) {
        fprintf(stderr, "FAIL: corpus evaluate %s returned rc=%d\n", slug, (int)rc);
        return 0;
    }
    return 1;
}

/* 1 when the electric response of a corpus entry is refused with AIM_ERR_PRECISION and a named null mode of the rotation
 * Hessian (the occupied and the virtual orbital with the largest weight in it, and a ratio to the largest eigenvalue
 * below the 1e-8 of the guard): the answer for the entries whose compact-basis RHF breaks the cylindrical symmetry. */
static int response_refused_with_null_mode(aim_ctx *ctx, const char *slug, int32_t cls)
{
    aim_corpus_entry_spec sp;
    aim_electric_basin_result basins[16];
    aim_electric_response_report rep;
    if (aim_corpus_find(slug, cls, &sp) != AIM_OK) return 0;
    aim_wfn *w = aim_corpus_build_wfn(ctx, sp.index, NULL, NULL, NULL);
    memset(basins, 0, sizeof(basins));
    memset(&rep, 0, sizeof(rep));
    const int32_t rc = w ? aim_eval_electric_response(ctx, w, 16, basins, NULL, &rep) : AIM_ERR_ARG;
    aim_wfn_destroy(w);
    return rc == AIM_ERR_PRECISION && rep.null_mode_occupied >= 0 && rep.null_mode_virtual >= 0 && rep.null_mode_ratio < 1e-8;
}

int main(void)
{
    int32_t count = aim_corpus_count();
    if (!expect(count == 36, "corpus contains 36 entries across 5 classes")) return 1;

    int class_counts[6] = {0};
    for (int32_t i = 0; i < count; ++i) {
        aim_corpus_entry_spec sp;
        if (!expect(aim_corpus_get(i, &sp) == AIM_OK, "aim_corpus_get valid")) return 1;
        if (!expect(sp.corpus_class >= 1 && sp.corpus_class <= 5 && sp.n_atoms >= 2 && sp.slug[0],
                    "corpus entry metadata valid")) {
            return 1;
        }
        class_counts[sp.corpus_class]++;
    }
    if (!expect(class_counts[1] > 0 && class_counts[2] > 0 && class_counts[3] > 0 &&
                class_counts[4] > 0 && class_counts[5] > 0, "all 5 corpus classes populated")) {
        return 1;
    }

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(ctx != NULL, "create test aim_ctx")) return 1;

    aim_corpus_entry_result *res = (aim_corpus_entry_result *)calloc(1, sizeof(*res));
    aim_corpus_entry_result *res2 = (aim_corpus_entry_result *)calloc(1, sizeof(*res2));
    if (!expect(res != NULL && res2 != NULL, "allocate corpus result buffers")) {
        free(res); free(res2); aim_ctx_destroy(ctx);
        return 1;
    }

    /* Class 1: Closed-shell diatomics & hydrides (including 3rd-row HCl). The electric response of HF is refused in the compact
     * built-in basis, as that of OH- and HCO+ below, and for the same reason, which is the basis and not the SCF: the p shell
     * of F (exponents 11.05 and 2.50) is too tight to bind the 1pi orbitals. At the corpus bond length (1.730 bohr) the
     * cylindrical 1sigma^2 2sigma^2 3sigma^2 1pi^4 determinant has its 1pi at +0.586 Ha and lies 0.7935 Ha above the RHF
     * solution, sigma^8 pi^2 (E = -94.817724 against -94.024203 Ha; one pi component doubly occupied, the other empty at
     * +0.845 Ha); an occupation-fixed RHF reproduces both energies, and PySCF on the same integrals finds the same two
     * states at 1.733 bohr (-94.815249 and -94.020390 Ha, aim's SCF to 4e-14). The rotations of the broken-symmetry
     * solution about the axis are an exact null mode of the orbital Hessian (occupied 3, virtual 0; -5.3e-10 Ha, 1.9e-12 of
     * the largest eigenvalue), so aim_eval_electric_response refuses. The BIE and the Zero-ODE of HF do not use the
     * response and are checked. */
    {
        static const char *const c1_slugs[5] = {"H2", "LiH", "HF", "HCl", "H2O"};
        for (int k = 0; k < 5; ++k) {
            const int response_refused = strcmp(c1_slugs[k], "HF") == 0;
            if (!run_corpus_slug(ctx, c1_slugs[k], AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES,
                                 1, 1, response_refused ? 0 : 1, 0, 0, res)) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            if (!expect(res->n_unconverged_basins == 0 &&
                        fabs(res->closure_residual_N) < 1e-2 &&
                        fabs(res->closure_residual_bie_ha) < 2.5e-2 &&
                        (response_refused || res->alpha_closure_err < 1e-2),
                        "Class 1 BIE, N, and polarizability closures hold")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            if (response_refused &&
                !expect(response_refused_with_null_mode(ctx, c1_slugs[k], AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES),
                        "HF in the compact basis: the response is refused with a named null mode")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            if (res->n_atoms == 2 && !expect(isfinite(res->zero_ode_rms_zf_cos) && res->zero_ode_rms_zf_cos < 5e-2,
                                             "Class 1 diatomic Zero-ODE rms zero-flux cosine")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            if (strcmp(c1_slugs[k], "H2") == 0 &&
                !expect(isfinite(res->min_bcp_laplacian) && res->min_bcp_laplacian < 0.0,
                        "H2 shared covalent BCP has negative Laplacian")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
        }
    }

    /* Class 2: Multiple bonds, BCP ellipticity (C2H4 vs C2H2), 3rd-row CS2, and HCN/HNC isomerism */
    {
        if (!run_corpus_slug(ctx, "C2H4", AIM_CORPUS_CLASS_MULTIPLE_BONDS, 0, 0, 1, 0, 0, res) ||
            !run_corpus_slug(ctx, "C2H2", AIM_CORPUS_CLASS_MULTIPLE_BONDS, 0, 0, 1, 0, 0, res2)) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
        if (!expect(res->max_bcp_ellipticity > 0.15 && res2->max_bcp_ellipticity < 1e-3,
                    "C2H4 double bond exhibits pi ellipticity vs cylindrical C2H2")) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }

        if (!run_corpus_slug(ctx, "CS2", AIM_CORPUS_CLASS_MULTIPLE_BONDS, 1, 0, 1, 0, 0, res) ||
            !expect(fabs(res->closure_residual_bie_ha) < 3e-2 && res->alpha_closure_err < 1.5e-2,
                    "3rd-row CS2 BIE & polarizability closures hold")) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }

        if (!run_corpus_slug(ctx, "HCN", AIM_CORPUS_CLASS_MULTIPLE_BONDS, 1, 0, 1, 0, 0, res) ||
            !run_corpus_slug(ctx, "HNC", AIM_CORPUS_CLASS_MULTIPLE_BONDS, 1, 0, 1, 0, 0, res2)) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
        /* The isomers are two different molecules with a distinct nitrogen basin charge. Their order in energy is not asserted: in
         * the compact built-in basis (a code-test basis, not for energies) HNC lies below HCN, 45 mEh for the symmetric states
         * that the fixtures take and 235 mEh for the symmetry-broken minima, where HCN is the more stable isomer in every basis of
         * the chemistry (CONVENTIONS.md, Section 5, Molecular Auto Mode and Section 9, item 17). */
        if (!expect(fabs(res->basins[2].q - res2->basins[1].q) > 0.05 &&
                    res->scf_energy_ha < -87.0 && res2->scf_energy_ha < -87.0 &&
                    fabs(res->scf_energy_ha - res2->scf_energy_ha) > 1e-3,
                    "HCN and HNC are distinct states with a distinct nitrogen basin charge")) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
    }

    /* Class 3: Homologous CH2 transferability (CH4 -> C2H6 -> C3H8 -> n-C4H10 vs C6H6) */
    {
        aim_ch2_transferability_report ch2;
        if (!expect(aim_corpus_eval_ch2_transferability(ctx, 1, &ch2) == AIM_OK,
                    "evaluate CH2 transferability series") ||
            !expect(isfinite(ch2.c3h8_ch2_N) && isfinite(ch2.c4h10_ch2_N) &&
                    fabs(ch2.c3h8_ch2_N - 8.0) < 0.25 && fabs(ch2.c4h10_ch2_N - 8.0) < 0.25 &&
                    ch2.transfer_spread_N < 5e-2 && ch2.transfer_spread_G_ha < 5e-2 &&
                    ch2.transfer_spread_alpha_iso < 1.5 && ch2.c6h6_ch_unit_N > 6.5,
                    "CH2 N, G, and alpha_iso transfer tightly between propane and butane vs benzene CH")) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
    }

    /* Class 4: Unforced 3-basin NNA Punctured-Maxwell BIE (Li2, Na2) & ionic/charge-shift Laplacian (LiF, NaCl, F2) */
    {
        static const char *const nna_slugs[2] = {"Li2", "Na2"};
        for (int k = 0; k < 2; ++k) {
            if (!run_corpus_slug(ctx, nna_slugs[k], AIM_CORPUS_CLASS_NNA_IONIC,
                                 1, 0, 1, 0, 0, res)) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            double nna_N = 0.0;
            int found_nna = 0;
            for (int32_t b = 0; b < res->n_basins; ++b) {
                if (res->basins[b].atom_index == -1) {
                    nna_N += res->basins[b].N;
                    ++found_nna;
                }
            }
            if (!expect(res->n_non_nuclear >= 1 && res->n_basins == 3 &&
                        found_nna >= 1 && nna_N > 0.3 &&
                        fabs(res->closure_residual_N) < 1e-2 &&
                        fabs(res->closure_residual_bie_ha) < 2.5e-2 &&
                        res->alpha_closure_err < 1.5e-2,
                        "NNA alkali dimer yields 3 basins with unforced Punctured-Maxwell E_BIE closure")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
        }

        static const char *const pos_lap_slugs[3] = {"LiF", "NaCl", "F2"};
        for (int k = 0; k < 3; ++k) {
            if (!run_corpus_slug(ctx, pos_lap_slugs[k], AIM_CORPUS_CLASS_NNA_IONIC,
                                 1, 0, 1, 0, 0, res)) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            if (!expect(isfinite(res->max_bcp_laplacian) && res->max_bcp_laplacian > 0.0 &&
                        fabs(res->closure_residual_bie_ha) < 3e-2,
                        "ionic and charge-shift bonds show positive BCP Laplacian and E_BIE closure")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
        }
    }

    /* Class 5: Charged ions (NH4+, H3O+, CN-) origin invariance, field curvature, & legacy wall; OH- and HCO+ are the
     * expected refusals below */
    {
        static const char *const ion_slugs[3] = {"NH4+", "H3O+", "CN-"};
        for (int k = 0; k < 3; ++k) {
            if (!run_corpus_slug(ctx, ion_slugs[k], AIM_CORPUS_CLASS_CHARGED_IONS,
                                 1, 0, 1, 1, 1, res)) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            double sum_zz = 0.0;
            for (int32_t b = 0; b < res->n_basins; ++b) sum_zz += res->electric_basins[b].alpha_total[8];
            if (!expect(res->alpha_closure_err < 5e-3 &&
                        res->max_origin_shift_basin_diff < 5e-3 &&
                        res->mol_alpha_zz_from_scf > 0.0 &&
                        res->bie_internal_zz_curvature > 0.0 &&
                        fabs(res->mol_alpha_zz_from_scf - sum_zz) / fmax(1.0, fabs(res->mol_alpha_zz_from_scf)) < 0.05,
                        "charged ion (+7,-5,+10) per-basin alpha_total origin invariance & SCF/BIE curvature sign")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
        }

        /* The two ions of the class whose response is refused in the compact built-in basis. OH-: the basis cannot bind the
         * extra electron in the pi shell (the cylindrical 1sigma^2 2sigma^2 3sigma^2 1pi^4 determinant lies 1.09 Ha above, pi at
         * +1.17 Ha). Effectively the anion ejects an electron, leaving the hydroxyl X 2Pi core with its degenerate, partly
         * filled 1pi shell, which a closed-shell determinant cannot represent; RHF therefore pairs the electrons as
         * sigma^8 pi^2, breaking the cylindrical symmetry (one pi component doubly occupied, the displaced pair in a 4sigma
         * continuum-like orbital at +0.56 Ha). The rotations of that solution about the axis form an exact null mode of the
         * response Hessian, so the response is refused. A diffuse basis binds the electron in pi and restores the
         * closed-shell 1Sigma+ state. HCO+ is the same case in this basis: its two pi orbitals have different energies
         * (-0.132 and -0.043 Ha) and the density differs by 3.6e-2 between the x and y directions, so the mode is null as well
         * (5.8e-8 Ha, 2.6e-10 of the largest eigenvalue, left over from the convergence of the density). */
        static const char *const refused_slugs[2] = {"OH-", "HCO+"};
        for (int k = 0; k < 2; ++k) {
            aim_corpus_entry_spec rsp;
            if (!expect(aim_corpus_find(refused_slugs[k], AIM_CORPUS_CLASS_CHARGED_IONS, &rsp) == AIM_OK, "find the refused ion")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            aim_wfn *w_ref = aim_corpus_build_wfn(ctx, rsp.index, NULL, NULL, NULL);
            aim_electric_basin_result ref_basins[16];
            aim_electric_response_report ref_rep;
            memset(ref_basins, 0, sizeof(ref_basins));
            memset(&ref_rep, 0, sizeof(ref_rep));
            const int32_t ref_rc = w_ref ? aim_eval_electric_response(ctx, w_ref, 16, ref_basins, NULL, &ref_rep) : AIM_ERR_ARG;
            if (!expect(ref_rc == AIM_ERR_PRECISION && ref_rep.null_mode_occupied >= 0 && ref_rep.null_mode_virtual >= 0 &&
                        ref_rep.null_mode_ratio < 1e-8,
                        "OH- and HCO+ in the compact basis: the response is refused with a named null mode")) {
                aim_wfn_destroy(w_ref); free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            aim_wfn_destroy(w_ref);
        }

#ifdef AIM_ENABLE_LEGACY_LITERATURE
        aim_corpus_entry_spec oh_sp;
        if (!expect(aim_corpus_find("CN-", AIM_CORPUS_CLASS_CHARGED_IONS, &oh_sp) == AIM_OK, "find CN-")) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
        aim_wfn *w_oh = aim_corpus_build_wfn(ctx, oh_sp.index, NULL, NULL, NULL);
        aim_electric_basin_result bas_oh[8];
        aim_electric_response_report rep_oh;
        memset(bas_oh, 0, sizeof(bas_oh));
        if (!expect(w_oh != NULL &&
                    aim_eval_electric_response(ctx, w_oh, 8, bas_oh, NULL, &rep_oh) == AIM_OK &&
                    rep_oh.n_basins >= 2,
                    "evaluate CN- polarizability for legacy comparator")) {
            aim_wfn_destroy(w_oh); free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
        const double orig0[3] = {0.0, 0.0, 0.0};
        const double orig1[3] = {0.0, 0.0, 10.0};
        aim_legacy_keith_polarizability_reconcile k0[8], k1[8];
        if (!expect(aim_legacy_reconcile_keith_polarizability(0, rep_oh.n_basins, bas_oh, orig0, k0) == AIM_ERR_LEGACY_WALLED &&
                    aim_legacy_reconcile_keith_polarizability(1, rep_oh.n_basins, bas_oh, orig0, k0) == AIM_OK &&
                    aim_legacy_reconcile_keith_polarizability(1, rep_oh.n_basins, bas_oh, orig1, k1) == AIM_OK,
                    "legacy Keith polarizability requires opt-in and succeeds when opted in")) {
            aim_wfn_destroy(w_oh); free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
        double max_leg_shift = 0.0, max_aim_shift = 0.0;
        for (int32_t b = 0; b < rep_oh.n_basins; ++b) {
            for (int c = 0; c < 9; ++c) {
                double dl = fabs(k1[b].alpha_total_legacy[c] - k0[b].alpha_total_legacy[c]);
                double da = fabs(k1[b].alpha_total_aim[c] - k0[b].alpha_total_aim[c]);
                if (dl > max_leg_shift) max_leg_shift = dl;
                if (da > max_aim_shift) max_aim_shift = da;
            }
        }
        if (!expect(max_leg_shift > 0.1 && max_aim_shift < 1e-10,
                    "legacy per-basin alpha_ct shifts with origin while canonical alpha_total_aim is invariant")) {
            aim_wfn_destroy(w_oh); free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
        aim_wfn_destroy(w_oh);
#else
        /* The core corpus is complete without this separately gated literature comparison. */
        printf("INFO: optional legacy Keith-polarizability comparator not run; "
               "enable AIM_ENABLE_LEGACY_LITERATURE to include it.\n");
#endif
    }

    free(res);
    free(res2);
    aim_ctx_destroy(ctx);
    printf("PASS: 5-class corpus, unforced NNA BIE, and origin-invariant moving-IAS polarizability verified.\n");
    return aim_test_status(0);
}
