/*
 * aim_gasscf.c — AIM-Guided GASSCF / CASSCF Active-Space Selection via Real-Space Basin Overlap S_ij(Omega_A)
 *
 * Works without requiring atom-centered basis functions: discovers topological attractors and their
 * zero-flux basins directly from electron density, evaluates full MO/NO + overlap-metric orthogonalized virtual
 * basin overlap matrices S_ij(Omega_A), and ranks occupied/correlating orbitals by target-basin localization
 * and inter-basin boundary entanglement 4 w_i (1 - w_i) to generate host-ready GASSCF input cards.
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/observables.h"

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int aim_gas_is_selected(int32_t atom_idx, int32_t n_sel, const int32_t *sel_1based)
{
    if (n_sel <= 0 || !sel_1based) return 1;
    for (int32_t i = 0; i < n_sel; ++i) {
        if (sel_1based[i] == atom_idx + 1) return 1;
    }
    return 0;
}

static int32_t aim_gas_build_full_orthonormal_orbitals(
    const aim_wfn *wfn, int32_t n_orb_tot, const double *S_ao, double *C_full_out)
{
    int32_t nao = wfn->nao;
    int32_t n_no = wfn->n_no;
    /* Copy existing MO/NOs first (rows 0 .. n_no - 1) */
    for (int32_t i = 0; i < n_no && i < n_orb_tot; ++i) {
        memcpy(C_full_out + (size_t)i * (size_t)nao,
               wfn->no_C + (size_t)i * (size_t)nao,
               (size_t)nao * sizeof(double));
    }
    if (n_no >= n_orb_tot) return AIM_OK;

    /* Complete the AO complement by two-pass Gram-Schmidt in the overlap metric */
    int32_t cur = n_no;
    if ((size_t)nao > SIZE_MAX / (2u * sizeof(double))) return AIM_ERR_RANGE;
    if ((size_t)n_orb_tot > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    double *work = (double *)malloc(2u * (size_t)nao * sizeof(double));
    double *s_orb = (double *)calloc((size_t)n_orb_tot * (size_t)nao, sizeof(double));
    if (!work || !s_orb) { free(work); free(s_orb); return AIM_ERR_NOMEM; }
    double *vec = work, *svec = work + nao;

    /* Cache S*C for the existing orthonormal orbitals. Each cached row stores
     * (S*C_j)^T so every Gram-Schmidt subtraction updates both vectors with
     * Level-1 BLAS instead of recomputing a full matrix-vector product. */
    int32_t rc = aim_dgemm(0, 1, cur, nao, nao, 1.0, C_full_out, S_ao, 0.0, s_orb);
    if (rc != AIM_OK) { free(work); free(s_orb); return rc; }

    for (int32_t mu = 0; mu < nao && cur < n_orb_tot; ++mu) {
        memset(vec, 0, (size_t)nao * sizeof(double));
        vec[mu] = 1.0;
        rc = aim_dgemv(0, nao, nao, 1.0, S_ao, vec, 0.0, svec);
        if (rc != AIM_OK) { free(work); free(s_orb); return rc; }
        for (int pass = 0; pass < 2; ++pass) {
            for (int32_t j = 0; j < cur; ++j) {
                const double *Cj = C_full_out + (size_t)j * (size_t)nao;
                const double *SCj = s_orb + (size_t)j * (size_t)nao;
                double dot = 0.0;
                rc = aim_ddot(nao, Cj, svec, &dot);
                if (rc == AIM_OK) rc = aim_daxpy(nao, -dot, Cj, vec);
                if (rc == AIM_OK) rc = aim_daxpy(nao, -dot, SCj, svec);
                if (rc != AIM_OK) { free(work); free(s_orb); return rc; }
            }
        }
        double norm2 = 0.0;
        rc = aim_ddot(nao, vec, svec, &norm2);
        if (rc != AIM_OK) { free(work); free(s_orb); return rc; }
        if (norm2 > 1e-10 * S_ao[(size_t)mu * (size_t)nao + (size_t)mu]) {
            double inv = 1.0 / sqrt(norm2);
            double *Cnew = C_full_out + (size_t)cur * (size_t)nao;
            double *SCnew = s_orb + (size_t)cur * (size_t)nao;
            rc = aim_dcopy(nao, vec, Cnew);
            if (rc == AIM_OK) rc = aim_dscal(nao, inv, Cnew);
            if (rc == AIM_OK) rc = aim_dcopy(nao, svec, SCnew);
            if (rc == AIM_OK) rc = aim_dscal(nao, inv, SCnew);
            if (rc != AIM_OK) { free(work); free(s_orb); return rc; }
            ++cur;
        }
    }
    free(work);
    free(s_orb);
    return cur == n_orb_tot ? AIM_OK : AIM_ERR_PRECISION;
}

int32_t aim_select_gasscf_active_space(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t n_selected_basins,
    const int32_t *selected_basins_1based,
    int32_t max_active_orb,
    const char *host_slug_opt,
    aim_gasscf_plan *plan_out,
    int32_t orb_cap,
    aim_gasscf_orbital_entry *orbs_out)
{
    if (!wfn || !plan_out || n_selected_basins < 0 || orb_cap < 0 ||
        (n_selected_basins && !selected_basins_1based) || (orb_cap > 0 && !orbs_out)) return AIM_ERR_ARG;
    const char *host = host_slug_opt && *host_slug_opt ? host_slug_opt : "dirac";
    if (strcmp(host, "dirac") && strcmp(host, "dirac_neo") && strcmp(host, "dirac-neo") && strcmp(host, "openmolcas") &&
        strcmp(host, "pyscf") && strcmp(host, "pyscf_cneo")) return AIM_ERR_UNSUPPORTED;
    int32_t nao = wfn->nao;
    int32_t nat = wfn->n_atoms;
    if (nao <= 0 || nat <= 0 || !wfn->no_C || !wfn->no_occ) return AIM_ERR_ARG;

    if (wfn->mo_C_im || wfn->n_no > nao) return AIM_ERR_UNSUPPORTED;
    if ((size_t)nat > SIZE_MAX / (size_t)nao / (size_t)nao / sizeof(double) ||
        (size_t)nat > SIZE_MAX / (size_t)nat / sizeof(double)) return AIM_ERR_RANGE;
    for (int32_t i = 0; i < n_selected_basins; ++i) {
        if (selected_basins_1based[i] < 1 || selected_basins_1based[i] > nat) return AIM_ERR_RANGE;
    }
    memset(plan_out, 0, sizeof(*plan_out));

    /* Compute AO overlap S_ao to guarantee complete orthonormal occupied + virtual space */
    size_t n2 = (size_t)nao * (size_t)nao;
    double *S_ao = (double *)calloc(n2, sizeof(double));
    if (!S_ao) return AIM_ERR_NOMEM;
    int32_t rc = aim_md_int1e(wfn, S_ao, NULL, NULL);
    if (rc != AIM_OK) { free(S_ao); return rc; }

    int32_t n_orb = nao;
    double *C_full = (double *)calloc((size_t)n_orb * (size_t)nao, sizeof(double));
    double *occ_full = (double *)calloc((size_t)n_orb, sizeof(double));
    if (!C_full || !occ_full) {
        free(S_ao); free(C_full); free(occ_full);
        return AIM_ERR_NOMEM;
    }

    for (int32_t i = 0; i < wfn->n_no && i < n_orb; ++i) occ_full[i] = wfn->no_occ[i];
    rc = aim_gas_build_full_orthonormal_orbitals(wfn, n_orb, S_ao, C_full);
    if (rc != AIM_OK) {
        free(S_ao); free(C_full); free(occ_full);
        return rc;
    }

    /* Zero-occupation virtuals leave the physical density and all primitive centers
     * unchanged. Borrow the AO basis while evaluating the completed orbital set. */
    aim_wfn full = *wfn;
    full.n_no = n_orb;
    full.no_C = C_full;
    full.no_occ = occ_full;
    aim_aom_atom_result *aom_res = (aim_aom_atom_result *)calloc((size_t)nat, sizeof(aim_aom_atom_result));
    double *aom_full = (double *)calloc((size_t)nat * (size_t)n_orb * (size_t)n_orb, sizeof(double));
    double *del_full = (double *)calloc((size_t)nat * (size_t)nat, sizeof(double));
    if (!aom_res || !aom_full || !del_full) {
        free(aom_res); free(aom_full); free(del_full);
        free(S_ao); free(C_full); free(occ_full);
        return AIM_ERR_NOMEM;
    }

    int32_t gas_radial = aim_ctx_param_is_set_key(ctx, "obs.aom_radial")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "obs.aom_radial", 28) : 28;
    int32_t gas_lebedev = aim_ctx_param_is_set_key(ctx, "obs.aom_lebedev")
        ? (int32_t)aim_ctx_param_i64_or(ctx, "obs.aom_lebedev", 98) : 98;
    rc = aim_compute_aom_localization(ctx, &full, nat, NULL, gas_radial, gas_lebedev,
                                      aom_res, aom_full, del_full, NULL);

    aim_gasscf_orbital_entry *entries = (aim_gasscf_orbital_entry *)calloc((size_t)n_orb, sizeof(aim_gasscf_orbital_entry));
    double *scores = (double *)calloc((size_t)n_orb, sizeof(double));
    if (!entries || !scores) {
        free(entries); free(scores); free(aom_res); free(aom_full); free(del_full);
        free(S_ao); free(C_full); free(occ_full);
        return AIM_ERR_NOMEM;
    }

    if (rc == AIM_OK) {
        int32_t sel_cnt = 0;
        double sel_e = 0.0, inter_di = 0.0;
        for (int32_t a = 0; a < nat; ++a) {
            if (aim_gas_is_selected(a, n_selected_basins, selected_basins_1based)) {
                ++sel_cnt;
                sel_e += aom_res[a].N;
                for (int32_t b = 0; b < nat; ++b) {
                    if (!aim_gas_is_selected(b, n_selected_basins, selected_basins_1based)) {
                        inter_di += del_full[(size_t)a * (size_t)nat + (size_t)b];
                    }
                }
            }
        }
        plan_out->n_orb = n_orb;
        plan_out->n_selected_basins = sel_cnt;
        plan_out->target_electron_sum = sel_e;
        plan_out->inter_region_deloc = inter_di;

        for (int32_t i = 0; i < n_orb; ++i) {
            double w_sel = 0.0, w_tot = 0.0;
            for (int32_t a = 0; a < nat; ++a) {
                double s_ii = aom_full[((size_t)a * (size_t)n_orb + (size_t)i) * (size_t)n_orb + (size_t)i];
                if (s_ii < 0.0) s_ii = 0.0;
                w_tot += s_ii;
                if (aim_gas_is_selected(a, n_selected_basins, selected_basins_1based)) w_sel += s_ii;
            }
            double w_norm = (w_tot > 1e-12) ? (w_sel / w_tot) : 0.0;
            if (w_norm > 1.0) w_norm = 1.0;
            double ent = 4.0 * w_norm * (1.0 - w_norm);

            entries[i].mo_index = i;
            entries[i].occupation = occ_full[i];
            entries[i].target_basin_weight = w_norm;
            entries[i].boundary_entanglement = ent;
            entries[i].gas_space = (occ_full[i] > 1e-3) ? AIM_GAS_INACTIVE_CORE : AIM_GAS_SECONDARY_VIRT;

            /* Score combines target-basin localization + covalent boundary entanglement + near-Fermi fractional occ */
            double frac = occ_full[i] * (2.0 - occ_full[i]);
            scores[i] = w_norm + 0.55 * ent + 0.35 * frac;
        }

        int use_cut = aim_ctx_param_is_set_key(ctx, "obs.gasscf_cutoff");
        double loc_cutoff = use_cut ? aim_ctx_param_f64_or(ctx, "obs.gasscf_cutoff", 0.20) : 0.0;
        int32_t eff_max_active = (max_active_orb > 0) ? max_active_orb
            : (aim_ctx_param_is_set_key(ctx, "obs.gasscf_max_active")
               ? (int32_t)aim_ctx_param_i64_or(ctx, "obs.gasscf_max_active", 6) : 0);
        int32_t budget = (eff_max_active > 0 && eff_max_active <= n_orb) ? eff_max_active
                       : ((eff_max_active > n_orb) ? n_orb : ((n_orb >= 6) ? 6 : n_orb));
        int32_t occ_budget = (budget + 1) / 2;
        int32_t virt_budget = budget - occ_budget;

        /* Select highest-scoring occupied orbitals -> GAS1 */
        for (int32_t pick = 0; pick < occ_budget; ++pick) {
            int32_t best = -1;
            double bval = -1.0;
            for (int32_t i = 0; i < n_orb; ++i) {
                if (entries[i].occupation > 1e-3 && entries[i].gas_space == AIM_GAS_INACTIVE_CORE &&
                    (!use_cut || entries[i].target_basin_weight >= loc_cutoff) &&
                    scores[i] > bval) {
                    bval = scores[i];
                    best = i;
                }
            }
            if (best < 0 && use_cut) {
                for (int32_t i = 0; i < n_orb; ++i) {
                    if (entries[i].occupation > 1e-3 && entries[i].gas_space == AIM_GAS_INACTIVE_CORE &&
                        scores[i] > bval) {
                        bval = scores[i];
                        best = i;
                    }
                }
            }
            if (best < 0) break;
            entries[best].gas_space = AIM_GAS1_ACTIVE_OCC;
        }

        /* Select highest-scoring correlating virtuals/weak NOs -> GAS2 */
        for (int32_t pick = 0; pick < virt_budget; ++pick) {
            int32_t best = -1;
            double bval = -1.0;
            for (int32_t i = 0; i < n_orb; ++i) {
                if (entries[i].occupation <= 1e-3 && entries[i].gas_space == AIM_GAS_SECONDARY_VIRT &&
                    (!use_cut || entries[i].target_basin_weight >= loc_cutoff) &&
                    scores[i] > bval) {
                    bval = scores[i];
                    best = i;
                }
            }
            if (best < 0 && use_cut) {
                for (int32_t i = 0; i < n_orb; ++i) {
                    if (entries[i].occupation <= 1e-3 && entries[i].gas_space == AIM_GAS_SECONDARY_VIRT &&
                        scores[i] > bval) {
                        bval = scores[i];
                        best = i;
                    }
                }
            }
            if (best < 0) break;
            entries[best].gas_space = AIM_GAS2_ACTIVE_CORR;
        }

        double e_act = 0.0;
        for (int32_t i = 0; i < n_orb; ++i) {
            if (entries[i].gas_space == AIM_GAS_INACTIVE_CORE) plan_out->n_inactive_orb += 1;
            else if (entries[i].gas_space == AIM_GAS1_ACTIVE_OCC) {
                plan_out->n_gas1_orb += 1;
                e_act += entries[i].occupation;
            } else if (entries[i].gas_space == AIM_GAS2_ACTIVE_CORR) {
                plan_out->n_gas2_orb += 1;
                e_act += entries[i].occupation;
            }
        }
        plan_out->n_active_orb = plan_out->n_gas1_orb + plan_out->n_gas2_orb;
        plan_out->n_active_elec = (int32_t)llround(e_act);

        if (strcmp(host, "openmolcas") == 0) {
            snprintf(plan_out->deck_snippet, sizeof(plan_out->deck_snippet),
                     "&RASSCF\n  Spin= 1\n  NactEl= %d 0 0\n  Inactive= %d\n  GAS= 2\n  %d / 0\n  %d / %d\n",
                     (int)plan_out->n_active_elec, (int)plan_out->n_inactive_orb,
                     (int)plan_out->n_gas1_orb, (int)plan_out->n_gas2_orb, (int)plan_out->n_active_elec);
        } else if (strcmp(host, "pyscf") == 0 || strcmp(host, "pyscf_cneo") == 0) {
            snprintf(plan_out->deck_snippet, sizeof(plan_out->deck_snippet),
                     "mc = mcscf.CASSCF(mf, %d, %d) # AIM basins: %d, N_target=%.3f, GAS1=%d GAS2=%d",
                     (int)plan_out->n_active_orb, (int)plan_out->n_active_elec,
                     (int)plan_out->n_selected_basins, plan_out->target_electron_sum,
                     (int)plan_out->n_gas1_orb, (int)plan_out->n_gas2_orb);
        } else {
            snprintf(plan_out->deck_snippet, sizeof(plan_out->deck_snippet),
                     "**WAVE FUNCTIONS\n.KRMCSCF\n*KRMCSCF\n.GAS SHELLS\n2\n%d %d / %d\n%d %d / %d\n.INACTIVE\n%d\n",
                     (int)(2 * plan_out->n_gas1_orb - 2), (int)(2 * plan_out->n_gas1_orb), (int)plan_out->n_gas1_orb,
                     (int)plan_out->n_active_elec, (int)plan_out->n_active_elec, (int)plan_out->n_gas2_orb,
                     (int)plan_out->n_inactive_orb);
        }

        if (orbs_out && orb_cap > 0) {
            int32_t nw = (n_orb < orb_cap) ? n_orb : orb_cap;
            memcpy(orbs_out, entries, (size_t)nw * sizeof(aim_gasscf_orbital_entry));
        }
    }

    free(entries); free(scores); free(aom_res); free(aom_full); free(del_full);
    free(S_ao); free(C_full); free(occ_full);
    return rc;
}
