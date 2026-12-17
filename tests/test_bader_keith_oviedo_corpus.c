/*
 * test_bader_keith_oviedo_corpus.c — Five-class Bader / Laidig / Keith / Oviedo
 * benchmark corpus, unforced NNA Punctured-Maxwell IQA, and origin-invariant
 * moving-IAS electric polarizability verification.
 *
 * Copyright (C) 2026 Eric Brown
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

static int run_corpus_slug(
    aim_ctx *ctx, const char *slug, int32_t cls,
    int32_t compute_iqa, int32_t compute_zero_ode, int32_t compute_electric,
    int32_t verify_origin_shift, int32_t compute_iqa_curvature,
    int32_t radial_n, int32_t lebedev_n, aim_corpus_entry_result *res)
{
    aim_corpus_entry_spec sp;
    if (aim_corpus_find(slug, cls, &sp) != AIM_OK) {
        fprintf(stderr, "FAIL: missing corpus entry %s\n", slug);
        return 0;
    }
    int32_t rc = aim_corpus_evaluate_entry(
        ctx, sp.index, compute_iqa, compute_zero_ode, compute_electric,
        verify_origin_shift, compute_iqa_curvature, radial_n, lebedev_n, res);
    if (rc != AIM_OK) {
        fprintf(stderr, "FAIL: corpus evaluate %s returned rc=%d\n", slug, (int)rc);
        return 0;
    }
    return 1;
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

    /* Class 1: Closed-shell diatomics & hydrides (including 3rd-row HCl) */
    {
        static const char *const c1_slugs[5] = {"H2", "LiH", "HF", "HCl", "H2O"};
        for (int k = 0; k < 5; ++k) {
            if (!run_corpus_slug(ctx, c1_slugs[k], AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES,
                                 1, 1, 1, 0, 0, 20, 74, res)) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            if (!expect(res->n_unconverged_basins == 0 &&
                        fabs(res->closure_residual_N) < 1e-2 &&
                        fabs(res->closure_residual_iqa_ha) < 2.5e-2 &&
                        res->alpha_closure_err < 1e-2,
                        "Class 1 IQA, N, and polarizability closures hold")) {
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
        if (!run_corpus_slug(ctx, "C2H4", AIM_CORPUS_CLASS_MULTIPLE_BONDS, 0, 0, 1, 0, 0, 20, 74, res) ||
            !run_corpus_slug(ctx, "C2H2", AIM_CORPUS_CLASS_MULTIPLE_BONDS, 0, 0, 1, 0, 0, 20, 74, res2)) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
        if (!expect(res->max_bcp_ellipticity > 0.15 && res2->max_bcp_ellipticity < 1e-3,
                    "C2H4 double bond exhibits pi ellipticity vs cylindrical C2H2")) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }

        if (!run_corpus_slug(ctx, "CS2", AIM_CORPUS_CLASS_MULTIPLE_BONDS, 1, 0, 1, 0, 0, 20, 74, res) ||
            !expect(fabs(res->closure_residual_iqa_ha) < 3e-2 && res->alpha_closure_err < 1.5e-2,
                    "3rd-row CS2 IQA & polarizability closures hold")) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }

        if (!run_corpus_slug(ctx, "HCN", AIM_CORPUS_CLASS_MULTIPLE_BONDS, 1, 0, 1, 0, 0, 20, 74, res) ||
            !run_corpus_slug(ctx, "HNC", AIM_CORPUS_CLASS_MULTIPLE_BONDS, 1, 0, 1, 0, 0, 20, 74, res2)) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
        if (!expect(res->scf_energy_ha < res2->scf_energy_ha &&
                    fabs(res->basins[2].q - res2->basins[1].q) > 0.05,
                    "HCN more stable than HNC with distinct nitrogen basin charge")) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
    }

    /* Class 3: Homologous CH2 transferability (CH4 -> C2H6 -> C3H8 -> n-C4H10 vs C6H6) */
    {
        aim_ch2_transferability_report ch2;
        if (!expect(aim_corpus_eval_ch2_transferability(ctx, 1, 20, 74, &ch2) == AIM_OK,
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

    /* Class 4: Unforced 3-basin NNA Punctured-Maxwell IQA (Li2, Na2) & ionic/charge-shift Laplacian (LiF, NaCl, F2) */
    {
        static const char *const nna_slugs[2] = {"Li2", "Na2"};
        for (int k = 0; k < 2; ++k) {
            if (!run_corpus_slug(ctx, nna_slugs[k], AIM_CORPUS_CLASS_NNA_IONIC,
                                 1, 0, 1, 0, 0, 20, 74, res)) {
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
                        fabs(res->closure_residual_iqa_ha) < 2.5e-2 &&
                        res->alpha_closure_err < 1.5e-2,
                        "NNA alkali dimer yields 3 basins with unforced Punctured-Maxwell E_IQA closure")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
        }

        static const char *const pos_lap_slugs[3] = {"LiF", "NaCl", "F2"};
        for (int k = 0; k < 3; ++k) {
            if (!run_corpus_slug(ctx, pos_lap_slugs[k], AIM_CORPUS_CLASS_NNA_IONIC,
                                 1, 0, 1, 0, 0, 20, 74, res)) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            if (!expect(isfinite(res->max_bcp_laplacian) && res->max_bcp_laplacian > 0.0 &&
                        fabs(res->closure_residual_iqa_ha) < 3e-2,
                        "ionic and charge-shift bonds show positive BCP Laplacian and E_IQA closure")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
        }
    }

    /* Class 5: Charged ions (OH-, NH4+, H3O+, CN-, HCO+) origin invariance, field curvature, & legacy wall */
    {
        static const char *const ion_slugs[5] = {"OH-", "NH4+", "H3O+", "CN-", "HCO+"};
        for (int k = 0; k < 5; ++k) {
            if (!run_corpus_slug(ctx, ion_slugs[k], AIM_CORPUS_CLASS_CHARGED_IONS,
                                 1, 0, 1, 1, 1, 24, 110, res)) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
            double sum_zz = 0.0;
            for (int32_t b = 0; b < res->n_basins; ++b) sum_zz += res->electric_basins[b].alpha_total[8];
            if (!expect(res->alpha_closure_err < 5e-3 &&
                        res->max_origin_shift_basin_diff < 5e-3 &&
                        res->mol_alpha_zz_from_scf > 0.0 &&
                        res->iqa_internal_zz_curvature > 0.0 &&
                        fabs(res->mol_alpha_zz_from_scf - sum_zz) / fmax(1.0, fabs(res->mol_alpha_zz_from_scf)) < 0.05,
                        "charged ion (+7,-5,+10) per-basin alpha_total origin invariance & SCF/IQA curvature sign")) {
                free(res); free(res2); aim_ctx_destroy(ctx);
                return 1;
            }
        }

#ifdef AIM_ENABLE_LEGACY_LITERATURE
        aim_corpus_entry_spec oh_sp;
        if (!expect(aim_corpus_find("OH-", AIM_CORPUS_CLASS_CHARGED_IONS, &oh_sp) == AIM_OK, "find OH-")) {
            free(res); free(res2); aim_ctx_destroy(ctx);
            return 1;
        }
        aim_wfn *w_oh = aim_corpus_build_wfn(ctx, oh_sp.index, NULL, NULL, NULL);
        aim_electric_basin_result bas_oh[8];
        aim_electric_response_report rep_oh;
        memset(bas_oh, 0, sizeof(bas_oh));
        if (!expect(w_oh != NULL &&
                    aim_eval_electric_response(ctx, w_oh, 24, 110, 8, bas_oh, NULL, &rep_oh) == AIM_OK &&
                    rep_oh.n_basins >= 2,
                    "evaluate OH- polarizability for legacy comparator")) {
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
#endif
    }

    free(res);
    free(res2);
    aim_ctx_destroy(ctx);
    printf("PASS: 5-class corpus, unforced NNA IQA, and origin-invariant moving-IAS polarizability verified.\n");
    return 0;
}
