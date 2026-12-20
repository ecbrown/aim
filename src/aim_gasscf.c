/*
 * aim_gasscf.c — AIM-Guided GASSCF / CASSCF Active-Space Selection via Real-Space Basin Overlap S_ij(Omega_A)
 *
 * Works without requiring atom-centered basis functions: discovers topological attractors and their
 * zero-flux basins directly from electron density, evaluates full MO/NO + overlap-metric orthogonalized virtual
 * basin overlap matrices S_ij(Omega_A), and ranks occupied/correlating orbitals by target-basin localization
 * and inter-basin boundary entanglement 4 w_i (1 - w_i) to generate host-ready GASSCF input cards.
 *
 * Copyright (C) 2026 Eric C. Brown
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

    rc = aim_compute_aom_localization(ctx, &full, nat, NULL,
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

/* -------------------------------------------------------------------------
 * Spin-Pure Generalized Active Space SCF (GASSCF / CASSCF / RASSCF) Solver
 * ------------------------------------------------------------------------- */

#define AIM_GAS_MAX_DETS      4096
#define AIM_GAS_SPIN_PENALTY  2.0 /* Ha*(S^2 - S(S+1)); preserves pure-spin eigenstates exactly */
#define AIM_GAS_SQRT2         1.41421356237309504880168872420969808

typedef struct aim_gas_pair1 {
    int32_t i;
    int32_t j;
    int8_t  p;
    int8_t  q;
    int8_t  ph;
} aim_gas_pair1;

typedef struct aim_gas_pair2 {
    int32_t i;
    int32_t j;
    int8_t  p;
    int8_t  r;
    int8_t  q;
    int8_t  s;
    int8_t  ph;
} aim_gas_pair2;

typedef struct aim_gas_pair_ab {
    int32_t i;
    int32_t j;
    int8_t  pa;
    int8_t  qa;
    int8_t  pb;
    int8_t  qb;
    int8_t  ph;
} aim_gas_pair_ab;

typedef struct aim_gas_pair_sf {
    int32_t i;
    int32_t j;
    int8_t  ph;
} aim_gas_pair_sf;

typedef struct aim_gas_ci_topo {
    int32_t          n_act;
    int32_t          n_det;
    double          *s2_diag;
    size_t           n_a1, n_b1, n_aa2, n_bb2, n_ab2, n_sf;
    aim_gas_pair1   *a1;
    aim_gas_pair1   *b1;
    aim_gas_pair2   *aa2;
    aim_gas_pair2   *bb2;
    aim_gas_pair_ab *ab2;
    aim_gas_pair_sf *sf;
} aim_gas_ci_topo;

static int aim_gas_popcnt32(uint32_t x)
{
    int c = 0;
    while (x) {
        x &= (x - 1u);
        ++c;
    }
    return c;
}

static int aim_gas_ctz32(uint32_t x)
{
    int n = 0;
    if (!x) return 32;
    while ((x & 1u) == 0u) {
        x >>= 1;
        ++n;
    }
    return n;
}

static int aim_gas_phase_before(uint32_t str, int orb)
{
    uint32_t mask = (orb > 0) ? ((1u << orb) - 1u) : 0u;
    return (aim_gas_popcnt32(str & mask) & 1) ? -1 : 1;
}

static int aim_gas_diff1(uint32_t sa, uint32_t sb, int *p_out, int *q_out)
{
    uint32_t x = sa ^ sb;
    if (aim_gas_popcnt32(x) != 2) return 0;
    uint32_t rem = sa & x;
    uint32_t add = sb & x;
    if (aim_gas_popcnt32(rem) != 1 || aim_gas_popcnt32(add) != 1) return 0;
    int p = aim_gas_ctz32(rem);
    int q = aim_gas_ctz32(add);
    int ph = aim_gas_phase_before(sa, p);
    uint32_t mid = sa & ~(1u << p);
    ph *= aim_gas_phase_before(mid, q);
    *p_out = p;
    *q_out = q;
    return ph;
}

static int aim_gas_diff2(uint32_t sa, uint32_t sb, int *p_out, int *r_out, int *q_out, int *s_out)
{
    uint32_t x = sa ^ sb;
    if (aim_gas_popcnt32(x) != 4) return 0;
    uint32_t rem = sa & x;
    uint32_t add = sb & x;
    if (aim_gas_popcnt32(rem) != 2 || aim_gas_popcnt32(add) != 2) return 0;
    int p = aim_gas_ctz32(rem);
    int r = aim_gas_ctz32(rem & ~(1u << p));
    int q = aim_gas_ctz32(add);
    int s = aim_gas_ctz32(add & ~(1u << q));
    int ph = aim_gas_phase_before(sa, p);
    uint32_t t1 = sa & ~(1u << p);
    ph *= aim_gas_phase_before(t1, r);
    uint32_t t2 = t1 & ~(1u << r);
    ph *= aim_gas_phase_before(t2, s);
    uint32_t t3 = t2 | (1u << s);
    ph *= aim_gas_phase_before(t3, q);
    *p_out = p; *r_out = r; *q_out = q; *s_out = s;
    return ph;
}

static void aim_gas_ci_topo_free(aim_gas_ci_topo *tp)
{
    if (!tp) return;
    free(tp->s2_diag);
    free(tp->a1);
    free(tp->b1);
    free(tp->aa2);
    free(tp->bb2);
    free(tp->ab2);
    free(tp->sf);
    memset(tp, 0, sizeof(*tp));
}

static int32_t aim_gas_enumerate_dets(
    int32_t n_act, int32_t n_gas, const int32_t *gas_norb,
    const int32_t *cum_min, const int32_t *cum_max,
    int32_t n_a, int32_t n_b, int32_t max_dets,
    uint32_t **det_a_out, uint32_t **det_b_out, int32_t *n_det_out)
{
    if (n_act < 1 || n_act > AIM_GASSCF_MAX_ACT_ORBITALS || n_a < 0 || n_b < 0 ||
        n_a > n_act || n_b > n_act) {
        return AIM_ERR_RANGE;
    }
    uint32_t cum_mask[AIM_GASSCF_MAX_SPACES];
    int32_t sh = 0;
    for (int32_t g = 0; g < n_gas; ++g) {
        sh += gas_norb[g];
        cum_mask[g] = (sh >= 32) ? UINT32_MAX : ((1u << sh) - 1u);
    }

    int32_t n_str_a = 1, n_str_b = 1;
    uint32_t str_a[924], str_b[924]; /* max C(12, 6) = 924 */
    if (n_a == 0) {
        str_a[0] = 0u;
    } else {
        uint32_t limit = 1u << n_act;
        uint32_t cur = (1u << n_a) - 1u;
        int32_t cnt = 0;
        while (cur < limit) {
            str_a[cnt++] = cur;
            uint32_t c = cur & (uint32_t)(-(int32_t)cur);
            uint32_t r = cur + c;
            cur = (((r ^ cur) >> 2) / c) | r;
        }
        n_str_a = cnt;
    }
    if (n_b == 0) {
        str_b[0] = 0u;
    } else {
        uint32_t limit = 1u << n_act;
        uint32_t cur = (1u << n_b) - 1u;
        int32_t cnt = 0;
        while (cur < limit) {
            str_b[cnt++] = cur;
            uint32_t c = cur & (uint32_t)(-(int32_t)cur);
            uint32_t r = cur + c;
            cur = (((r ^ cur) >> 2) / c) | r;
        }
        n_str_b = cnt;
    }

    uint32_t *da = (uint32_t *)malloc((size_t)max_dets * sizeof(uint32_t));
    uint32_t *db = (uint32_t *)malloc((size_t)max_dets * sizeof(uint32_t));
    if (!da || !db) { free(da); free(db); return AIM_ERR_NOMEM; }

    int32_t nd = 0;
    for (int32_t ia = 0; ia < n_str_a; ++ia) {
        uint32_t ba = str_a[ia];
        for (int32_t ib = 0; ib < n_str_b; ++ib) {
            uint32_t bb = str_b[ib];
            int ok = 1;
            for (int32_t g = 0; g < n_gas; ++g) {
                int ce = aim_gas_popcnt32(ba & cum_mask[g]) + aim_gas_popcnt32(bb & cum_mask[g]);
                if (ce < cum_min[g] || ce > cum_max[g]) { ok = 0; break; }
            }
            if (!ok) continue;
            if (nd >= max_dets) {
                free(da); free(db);
                return AIM_ERR_RANGE;
            }
            da[nd] = ba;
            db[nd] = bb;
            ++nd;
        }
    }
    if (nd < 1) { free(da); free(db); return AIM_ERR_ARG; }
    *det_a_out = da;
    *det_b_out = db;
    *n_det_out = nd;
    return AIM_OK;
}

static int32_t aim_gas_build_ci_topo(
    int32_t n_act, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b,
    int32_t two_spin_S, int32_t n_b_elec, aim_gas_ci_topo *tp)
{
    memset(tp, 0, sizeof(*tp));
    tp->n_act = n_act;
    tp->n_det = n_det;
    tp->s2_diag = (double *)malloc((size_t)n_det * sizeof(double));
    if (!tp->s2_diag) return AIM_ERR_NOMEM;

    double ms = 0.5 * (double)two_spin_S;
    double ms_term = ms * (ms + 1.0);
    for (int32_t i = 0; i < n_det; ++i) {
        int n_doub = aim_gas_popcnt32(det_a[i] & det_b[i]);
        tp->s2_diag[i] = ms_term + (double)(n_b_elec - n_doub);
    }

    size_t ca1 = 0, cb1 = 0, caa2 = 0, cbb2 = 0, cab2 = 0, csf = 0;
    for (int pass = 0; pass < 2; ++pass) {
        if (pass == 1) {
            tp->a1  = ca1  ? (aim_gas_pair1 *)malloc(ca1 * sizeof(*tp->a1))   : NULL;
            tp->b1  = cb1  ? (aim_gas_pair1 *)malloc(cb1 * sizeof(*tp->b1))   : NULL;
            tp->aa2 = caa2 ? (aim_gas_pair2 *)malloc(caa2 * sizeof(*tp->aa2)) : NULL;
            tp->bb2 = cbb2 ? (aim_gas_pair2 *)malloc(cbb2 * sizeof(*tp->bb2)) : NULL;
            tp->ab2 = cab2 ? (aim_gas_pair_ab *)malloc(cab2 * sizeof(*tp->ab2)) : NULL;
            tp->sf  = csf  ? (aim_gas_pair_sf *)malloc(csf * sizeof(*tp->sf)) : NULL;
            if ((ca1 && !tp->a1) || (cb1 && !tp->b1) || (caa2 && !tp->aa2) ||
                (cbb2 && !tp->bb2) || (cab2 && !tp->ab2) || (csf && !tp->sf)) {
                aim_gas_ci_topo_free(tp);
                return AIM_ERR_NOMEM;
            }
            tp->n_a1 = ca1; tp->n_b1 = cb1;
            tp->n_aa2 = caa2; tp->n_bb2 = cbb2; tp->n_ab2 = cab2; tp->n_sf = csf;
            ca1 = cb1 = caa2 = cbb2 = cab2 = csf = 0;
        }
        for (int32_t i = 0; i < n_det; ++i) {
            uint32_t ia = det_a[i], ib = det_b[i];
            for (int32_t j = i + 1; j < n_det; ++j) {
                uint32_t ja = det_a[j], jb = det_b[j];
                uint32_t xa = ia ^ ja, xb = ib ^ jb;
                int ka = aim_gas_popcnt32(xa);
                int kb = aim_gas_popcnt32(xb);
                if (ka + kb > 4) continue;
                if (kb == 0 && ka == 2) {
                    int p, q;
                    int ph = aim_gas_diff1(ia, ja, &p, &q);
                    if (pass) tp->a1[ca1] = (aim_gas_pair1){i, j, (int8_t)p, (int8_t)q, (int8_t)ph};
                    ++ca1;
                } else if (ka == 0 && kb == 2) {
                    int p, q;
                    int ph = aim_gas_diff1(ib, jb, &p, &q);
                    if (pass) tp->b1[cb1] = (aim_gas_pair1){i, j, (int8_t)p, (int8_t)q, (int8_t)ph};
                    ++cb1;
                } else if (kb == 0 && ka == 4) {
                    int p, r, q, s;
                    int ph = aim_gas_diff2(ia, ja, &p, &r, &q, &s);
                    if (pass) tp->aa2[caa2] = (aim_gas_pair2){i, j, (int8_t)p, (int8_t)r, (int8_t)q, (int8_t)s, (int8_t)ph};
                    ++caa2;
                } else if (ka == 0 && kb == 4) {
                    int p, r, q, s;
                    int ph = aim_gas_diff2(ib, jb, &p, &r, &q, &s);
                    if (pass) tp->bb2[cbb2] = (aim_gas_pair2){i, j, (int8_t)p, (int8_t)r, (int8_t)q, (int8_t)s, (int8_t)ph};
                    ++cbb2;
                } else if (ka == 2 && kb == 2) {
                    int pa, qa, pb, qb;
                    int pha = aim_gas_diff1(ia, ja, &pa, &qa);
                    int phb = aim_gas_diff1(ib, jb, &pb, &qb);
                    int ph = pha * phb;
                    if (pass) tp->ab2[cab2] = (aim_gas_pair_ab){i, j, (int8_t)pa, (int8_t)qa, (int8_t)pb, (int8_t)qb, (int8_t)ph};
                    ++cab2;
                }
            }
        }
    }
    /* Collect S_- S_+ spin-flip pairs directly from ab2 list */
    for (size_t k = 0; k < tp->n_ab2; ++k) {
        if (tp->ab2[k].pa == tp->ab2[k].qb && tp->ab2[k].qa == tp->ab2[k].pb) ++csf;
    }
    if (csf > 0) {
        tp->sf = (aim_gas_pair_sf *)malloc(csf * sizeof(*tp->sf));
        if (!tp->sf) { aim_gas_ci_topo_free(tp); return AIM_ERR_NOMEM; }
        size_t w = 0;
        for (size_t k = 0; k < tp->n_ab2; ++k) {
            if (tp->ab2[k].pa == tp->ab2[k].qb && tp->ab2[k].qa == tp->ab2[k].pb) {
                tp->sf[w++] = (aim_gas_pair_sf){tp->ab2[k].i, tp->ab2[k].j, (int8_t)(-tp->ab2[k].ph)};
            }
        }
        tp->n_sf = w;
    }
    return AIM_OK;
}

static double aim_gas_eri_val(int32_t na, const double *eri, int t, int u, int v, int w)
{
    size_t n = (size_t)na;
    return eri[((((size_t)t * n + (size_t)u) * n + (size_t)v) * n + (size_t)w)];
}

static void aim_gas_ci_build_diag(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *h_eff, const double *eri, double spin_shift, double s2_target,
    double *diag_out)
{
    int32_t na = tp->n_act;
    for (int32_t i = 0; i < tp->n_det; ++i) {
        uint32_t ia = det_a[i], ib = det_b[i];
        double e = 0.0;
        for (int t = 0; t < na; ++t) {
            int ta = (int)((ia >> t) & 1u);
            int tb = (int)((ib >> t) & 1u);
            if (!ta && !tb) continue;
            if (ta) e += h_eff[(size_t)t * (size_t)na + (size_t)t];
            if (tb) e += h_eff[(size_t)t * (size_t)na + (size_t)t];
            for (int u = t + 1; u < na; ++u) {
                int ua = (int)((ia >> u) & 1u);
                int ub = (int)((ib >> u) & 1u);
                double cuu = aim_gas_eri_val(na, eri, t, t, u, u);
                double exu = aim_gas_eri_val(na, eri, t, u, u, t);
                if (ta && ua) e += cuu - exu;
                if (tb && ub) e += cuu - exu;
                if (ta && ub) e += cuu;
                if (tb && ua) e += cuu;
            }
            if (ta && tb) e += aim_gas_eri_val(na, eri, t, t, t, t);
        }
        e += spin_shift * (tp->s2_diag[i] - s2_target);
        diag_out[i] = e;
    }
}

static void aim_gas_ci_matvec(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *diag, const double *h_eff, const double *eri,
    double spin_shift, int32_t n_rhs, const double *vec, double *out)
{
    int32_t na = tp->n_act, nd = tp->n_det;
    for (int32_t r = 0; r < n_rhs; ++r) {
        const double *vr = vec + (size_t)r * (size_t)nd;
        double *or_ = out + (size_t)r * (size_t)nd;
        for (int32_t i = 0; i < nd; ++i) or_[i] = diag[i] * vr[i];
    }
    for (size_t k = 0; k < tp->n_a1; ++k) {
        int32_t i = tp->a1[k].i, j = tp->a1[k].j;
        int p = tp->a1[k].p, q = tp->a1[k].q;
        uint32_t shared_a = det_a[i] & det_a[j];
        uint32_t shared_b = det_b[i];
        double v = h_eff[(size_t)q * (size_t)na + (size_t)p];
        for (int u = 0; u < na; ++u) {
            if ((shared_a >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u) - aim_gas_eri_val(na, eri, q, u, u, p);
            if ((shared_b >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u);
        }
        v *= (double)tp->a1[k].ph;
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] += v * vr[j];
        }
    }
    for (size_t k = 0; k < tp->n_b1; ++k) {
        int32_t i = tp->b1[k].i, j = tp->b1[k].j;
        int p = tp->b1[k].p, q = tp->b1[k].q;
        uint32_t shared_a = det_a[i];
        uint32_t shared_b = det_b[i] & det_b[j];
        double v = h_eff[(size_t)q * (size_t)na + (size_t)p];
        for (int u = 0; u < na; ++u) {
            if ((shared_b >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u) - aim_gas_eri_val(na, eri, q, u, u, p);
            if ((shared_a >> u) & 1u) v += aim_gas_eri_val(na, eri, q, p, u, u);
        }
        v *= (double)tp->b1[k].ph;
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] += v * vr[j];
        }
    }
    for (size_t k = 0; k < tp->n_aa2; ++k) {
        int32_t i = tp->aa2[k].i, j = tp->aa2[k].j;
        double v = (double)tp->aa2[k].ph * (
            aim_gas_eri_val(na, eri, tp->aa2[k].q, tp->aa2[k].p, tp->aa2[k].s, tp->aa2[k].r) -
            aim_gas_eri_val(na, eri, tp->aa2[k].q, tp->aa2[k].r, tp->aa2[k].s, tp->aa2[k].p));
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] += v * vr[j];
        }
    }
    for (size_t k = 0; k < tp->n_bb2; ++k) {
        int32_t i = tp->bb2[k].i, j = tp->bb2[k].j;
        double v = (double)tp->bb2[k].ph * (
            aim_gas_eri_val(na, eri, tp->bb2[k].q, tp->bb2[k].p, tp->bb2[k].s, tp->bb2[k].r) -
            aim_gas_eri_val(na, eri, tp->bb2[k].q, tp->bb2[k].r, tp->bb2[k].s, tp->bb2[k].p));
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] += v * vr[j];
        }
    }
    for (size_t k = 0; k < tp->n_ab2; ++k) {
        int32_t i = tp->ab2[k].i, j = tp->ab2[k].j;
        double v = (double)tp->ab2[k].ph * aim_gas_eri_val(
            na, eri, tp->ab2[k].qa, tp->ab2[k].pa, tp->ab2[k].qb, tp->ab2[k].pb);
        for (int32_t r = 0; r < n_rhs; ++r) {
            const double *vr = vec + (size_t)r * (size_t)nd;
            double *or_ = out + (size_t)r * (size_t)nd;
            or_[j] += v * vr[i];
            or_[i] += v * vr[j];
        }
    }
    if (spin_shift != 0.0) {
        for (size_t k = 0; k < tp->n_sf; ++k) {
            int32_t i = tp->sf[k].i, j = tp->sf[k].j;
            double v = spin_shift * (double)tp->sf[k].ph;
            for (int32_t r = 0; r < n_rhs; ++r) {
                const double *vr = vec + (size_t)r * (size_t)nd;
                double *or_ = out + (size_t)r * (size_t)nd;
                or_[j] += v * vr[i];
                or_[i] += v * vr[j];
            }
        }
    }
}

static double aim_gas_ci_eval_s2(const aim_gas_ci_topo *tp, const double *c0)
{
    double s2 = 0.0;
    for (int32_t i = 0; i < tp->n_det; ++i) s2 += tp->s2_diag[i] * c0[i] * c0[i];
    for (size_t k = 0; k < tp->n_sf; ++k) {
        s2 += 2.0 * (double)tp->sf[k].ph * c0[tp->sf[k].i] * c0[tp->sf[k].j];
    }
    return s2;
}

static int32_t aim_gas_ci_solve_ground(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *h_eff, const double *eri, double spin_shift, double s2_target,
    double *c0_io, double *e_out, double *s2_out)
{
    int32_t nd = tp->n_det;
    double *diag = (double *)malloc((size_t)nd * sizeof(double));
    if (!diag) return AIM_ERR_NOMEM;
    aim_gas_ci_build_diag(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, diag);

    int32_t rc = AIM_OK;
    if (nd <= 256) {
        size_t nn = (size_t)nd * (size_t)nd;
        double *H = (double *)calloc(nn, sizeof(double));
        double *ev = (double *)malloc((size_t)nd * sizeof(double));
        double *U = (double *)malloc(nn * sizeof(double));
        double *basis = (double *)calloc(nn, sizeof(double));
        double *Hbasis = (double *)calloc(nn, sizeof(double));
        if (!H || !ev || !U || !basis || !Hbasis) {
            free(H); free(ev); free(U); free(basis); free(Hbasis); free(diag);
            return AIM_ERR_NOMEM;
        }
        for (int32_t i = 0; i < nd; ++i) basis[(size_t)i * (size_t)nd + (size_t)i] = 1.0;
        aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, nd, basis, Hbasis);
        for (int32_t i = 0; i < nd; ++i) {
            for (int32_t j = 0; j < nd; ++j) {
                H[(size_t)i * (size_t)nd + (size_t)j] = 0.5 * (
                    Hbasis[(size_t)j * (size_t)nd + (size_t)i] +
                    Hbasis[(size_t)i * (size_t)nd + (size_t)j]);
            }
        }
        rc = aim_dsyev(nd, H, ev, U);
        if (rc == AIM_OK) {
            for (int32_t i = 0; i < nd; ++i) c0_io[i] = U[(size_t)i * (size_t)nd];
            double s2v = aim_gas_ci_eval_s2(tp, c0_io);
            *s2_out = s2v;
            *e_out = ev[0] - spin_shift * (s2v - s2_target);
        }
        free(H); free(ev); free(U); free(basis); free(Hbasis);
        free(diag);
        return rc;
    }

    /* Davidson ground-state CI solver for 257 <= n_det <= 4096 */
    int32_t max_sub = 24;
    if (max_sub > nd) max_sub = nd;
    double *B = (double *)calloc((size_t)max_sub * (size_t)nd, sizeof(double));
    double *HB = (double *)calloc((size_t)max_sub * (size_t)nd, sizeof(double));
    double *Gsub = (double *)calloc((size_t)max_sub * (size_t)max_sub, sizeof(double));
    double *ev = (double *)malloc((size_t)max_sub * sizeof(double));
    double *Usub = (double *)calloc((size_t)max_sub * (size_t)max_sub, sizeof(double));
    double *rvec = (double *)malloc((size_t)nd * sizeof(double));
    if (!B || !HB || !Gsub || !ev || !Usub || !rvec) {
        free(B); free(HB); free(Gsub); free(ev); free(Usub); free(rvec); free(diag);
        return AIM_ERR_NOMEM;
    }

    double c0_n2 = 0.0;
    for (int32_t i = 0; i < nd; ++i) c0_n2 += c0_io[i] * c0_io[i];
    if (c0_n2 > 0.5) {
        double inv = 1.0 / sqrt(c0_n2);
        for (int32_t i = 0; i < nd; ++i) B[i] = c0_io[i] * inv;
    } else {
        int32_t best = 0;
        for (int32_t i = 1; i < nd; ++i) if (diag[i] < diag[best]) best = i;
        B[best] = 1.0;
    }

    int32_t k_sub = 1;
    aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, 1, B, HB);
    double e0 = 0.0;
    for (int iter = 0; iter < 80; ++iter) {
        memset(Gsub, 0, (size_t)k_sub * (size_t)k_sub * sizeof(double));
        for (int32_t p = 0; p < k_sub; ++p) {
            for (int32_t q = p; q < k_sub; ++q) {
                double dot = 0.0;
                for (int32_t i = 0; i < nd; ++i) {
                    dot += B[(size_t)p * (size_t)nd + (size_t)i] * HB[(size_t)q * (size_t)nd + (size_t)i];
                }
                Gsub[(size_t)p * (size_t)k_sub + (size_t)q] = dot;
                Gsub[(size_t)q * (size_t)k_sub + (size_t)p] = dot;
            }
        }
        rc = aim_dsyev(k_sub, Gsub, ev, Usub);
        if (rc != AIM_OK) break;
        e0 = ev[0];
        memset(c0_io, 0, (size_t)nd * sizeof(double));
        memset(rvec, 0, (size_t)nd * sizeof(double));
        for (int32_t p = 0; p < k_sub; ++p) {
            double u = Usub[(size_t)p * (size_t)k_sub];
            const double *bp = B + (size_t)p * (size_t)nd;
            const double *hbp = HB + (size_t)p * (size_t)nd;
            for (int32_t i = 0; i < nd; ++i) {
                c0_io[i] += u * bp[i];
                rvec[i] += u * hbp[i];
            }
        }
        double rnorm2 = 0.0;
        for (int32_t i = 0; i < nd; ++i) {
            rvec[i] -= e0 * c0_io[i];
            rnorm2 += rvec[i] * rvec[i];
        }
        if (sqrt(rnorm2) < 1e-10) break;

        if (k_sub >= max_sub) {
            memcpy(B, c0_io, (size_t)nd * sizeof(double));
            aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, 1, B, HB);
            k_sub = 1;
        }
        double *tnew = B + (size_t)k_sub * (size_t)nd;
        for (int32_t i = 0; i < nd; ++i) {
            double den = e0 - diag[i];
            if (fabs(den) < 0.05) den = (den >= 0.0) ? 0.05 : -0.05;
            tnew[i] = rvec[i] / den;
        }
        for (int pass = 0; pass < 2; ++pass) {
            for (int32_t p = 0; p < k_sub; ++p) {
                const double *bp = B + (size_t)p * (size_t)nd;
                double dot = 0.0;
                for (int32_t i = 0; i < nd; ++i) dot += bp[i] * tnew[i];
                for (int32_t i = 0; i < nd; ++i) tnew[i] -= dot * bp[i];
            }
        }
        double n2 = 0.0;
        for (int32_t i = 0; i < nd; ++i) n2 += tnew[i] * tnew[i];
        if (!(n2 > 1e-24)) break;
        double inv = 1.0 / sqrt(n2);
        for (int32_t i = 0; i < nd; ++i) tnew[i] *= inv;
        aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, 1, tnew,
                          HB + (size_t)k_sub * (size_t)nd);
        ++k_sub;
    }

    if (rc == AIM_OK) {
        double s2v = aim_gas_ci_eval_s2(tp, c0_io);
        *s2_out = s2v;
        *e_out = e0 - spin_shift * (s2v - s2_target);
    }
    free(B); free(HB); free(Gsub); free(ev); free(Usub); free(rvec); free(diag);
    return rc;
}

/* The CI density derivative in a normalized coefficient direction x is the bilinear
 * density of c and x plus its transpose. Keeping this operation beside the ordinary
 * density builder makes the mixed orbital/CI Hessian use the same Slater-Condon
 * topology and signs as the energy and response paths. */
static double aim_gas_ci_rdm_diag_weight(const double *c0, const double *dc, int32_t i)
{
    return dc ? 2.0 * c0[i] * dc[i] : c0[i] * c0[i];
}

static double aim_gas_ci_rdm_pair_weight(const double *c0, const double *dc, int32_t i, int32_t j)
{
    return dc ? c0[i] * dc[j] + dc[i] * c0[j] : c0[i] * c0[j];
}

static void aim_gas_ci_build_rdms(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *c0, const double *dc, double *gamma1_out, double *gamma_spin_out, double *gamma2_out)
{
    int32_t na = tp->n_act;
    size_t n2 = (size_t)na * (size_t)na;
    size_t n4 = n2 * n2;
    memset(gamma1_out, 0, n2 * sizeof(double));
    memset(gamma_spin_out, 0, n2 * sizeof(double));
    memset(gamma2_out, 0, n4 * sizeof(double));

    for (int32_t i = 0; i < tp->n_det; ++i) {
        double w = aim_gas_ci_rdm_diag_weight(c0, dc, i);
        if (w == 0.0) continue;
        uint32_t ia = det_a[i], ib = det_b[i];
        for (int t = 0; t < na; ++t) {
            int ta = (int)((ia >> t) & 1u);
            int tb = (int)((ib >> t) & 1u);
            if (!ta && !tb) continue;
            gamma1_out[(size_t)t * (size_t)na + (size_t)t] += w * (double)(ta + tb);
            gamma_spin_out[(size_t)t * (size_t)na + (size_t)t] += w * (double)(ta - tb);
            for (int u = t + 1; u < na; ++u) {
                int ua = (int)((ia >> u) & 1u);
                int ub = (int)((ib >> u) & 1u);
                double coul = w * (double)(ta * ua + tb * ub + ta * ub + tb * ua);
                double exch = w * (double)(ta * ua + tb * ub);
                if (coul != 0.0) {
                    gamma2_out[((((size_t)t * (size_t)na + (size_t)t) * (size_t)na + (size_t)u) * (size_t)na + (size_t)u)] += coul;
                    gamma2_out[((((size_t)u * (size_t)na + (size_t)u) * (size_t)na + (size_t)t) * (size_t)na + (size_t)t)] += coul;
                }
                if (exch != 0.0) {
                    gamma2_out[((((size_t)t * (size_t)na + (size_t)u) * (size_t)na + (size_t)u) * (size_t)na + (size_t)t)] -= exch;
                    gamma2_out[((((size_t)u * (size_t)na + (size_t)t) * (size_t)na + (size_t)t) * (size_t)na + (size_t)u)] -= exch;
                }
            }
            if (ta && tb) {
                gamma2_out[((((size_t)t * (size_t)na + (size_t)t) * (size_t)na + (size_t)t) * (size_t)na + (size_t)t)] += 2.0 * w;
            }
        }
    }

    for (size_t k = 0; k < tp->n_a1; ++k) {
        int32_t i = tp->a1[k].i, j = tp->a1[k].j;
        int p = tp->a1[k].p, q = tp->a1[k].q;
        double cij = (double)tp->a1[k].ph * aim_gas_ci_rdm_pair_weight(c0, dc, i, j);
        if (cij == 0.0) continue;
        gamma1_out[(size_t)q * (size_t)na + (size_t)p] += cij;
        gamma1_out[(size_t)p * (size_t)na + (size_t)q] += cij;
        gamma_spin_out[(size_t)q * (size_t)na + (size_t)p] += cij;
        gamma_spin_out[(size_t)p * (size_t)na + (size_t)q] += cij;
        uint32_t sa = det_a[i] & det_a[j], sb = det_b[i];
        for (int u = 0; u < na; ++u) {
            int nu = (int)(((sa >> u) & 1u) + ((sb >> u) & 1u));
            if (nu > 0) {
                double vc = cij * (double)nu;
                gamma2_out[((((size_t)q * (size_t)na + (size_t)p) * (size_t)na + (size_t)u) * (size_t)na + (size_t)u)] += vc;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)u) * (size_t)na + (size_t)q) * (size_t)na + (size_t)p)] += vc;
                gamma2_out[((((size_t)p * (size_t)na + (size_t)q) * (size_t)na + (size_t)u) * (size_t)na + (size_t)u)] += vc;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)u) * (size_t)na + (size_t)p) * (size_t)na + (size_t)q)] += vc;
            }
            if ((sa >> u) & 1u) {
                gamma2_out[((((size_t)q * (size_t)na + (size_t)u) * (size_t)na + (size_t)u) * (size_t)na + (size_t)p)] -= cij;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)p) * (size_t)na + (size_t)q) * (size_t)na + (size_t)u)] -= cij;
                gamma2_out[((((size_t)p * (size_t)na + (size_t)u) * (size_t)na + (size_t)u) * (size_t)na + (size_t)q)] -= cij;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)q) * (size_t)na + (size_t)p) * (size_t)na + (size_t)u)] -= cij;
            }
        }
    }

    for (size_t k = 0; k < tp->n_b1; ++k) {
        int32_t i = tp->b1[k].i, j = tp->b1[k].j;
        int p = tp->b1[k].p, q = tp->b1[k].q;
        double cij = (double)tp->b1[k].ph * aim_gas_ci_rdm_pair_weight(c0, dc, i, j);
        if (cij == 0.0) continue;
        gamma1_out[(size_t)q * (size_t)na + (size_t)p] += cij;
        gamma1_out[(size_t)p * (size_t)na + (size_t)q] += cij;
        gamma_spin_out[(size_t)q * (size_t)na + (size_t)p] -= cij;
        gamma_spin_out[(size_t)p * (size_t)na + (size_t)q] -= cij;
        uint32_t sa = det_a[i], sb = det_b[i] & det_b[j];
        for (int u = 0; u < na; ++u) {
            int nu = (int)(((sa >> u) & 1u) + ((sb >> u) & 1u));
            if (nu > 0) {
                double vc = cij * (double)nu;
                gamma2_out[((((size_t)q * (size_t)na + (size_t)p) * (size_t)na + (size_t)u) * (size_t)na + (size_t)u)] += vc;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)u) * (size_t)na + (size_t)q) * (size_t)na + (size_t)p)] += vc;
                gamma2_out[((((size_t)p * (size_t)na + (size_t)q) * (size_t)na + (size_t)u) * (size_t)na + (size_t)u)] += vc;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)u) * (size_t)na + (size_t)p) * (size_t)na + (size_t)q)] += vc;
            }
            if ((sb >> u) & 1u) {
                gamma2_out[((((size_t)q * (size_t)na + (size_t)u) * (size_t)na + (size_t)u) * (size_t)na + (size_t)p)] -= cij;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)p) * (size_t)na + (size_t)q) * (size_t)na + (size_t)u)] -= cij;
                gamma2_out[((((size_t)p * (size_t)na + (size_t)u) * (size_t)na + (size_t)u) * (size_t)na + (size_t)q)] -= cij;
                gamma2_out[((((size_t)u * (size_t)na + (size_t)q) * (size_t)na + (size_t)p) * (size_t)na + (size_t)u)] -= cij;
            }
        }
    }

    for (size_t k = 0; k < tp->n_aa2; ++k) {
        double cij = (double)tp->aa2[k].ph * aim_gas_ci_rdm_pair_weight(c0, dc, tp->aa2[k].i, tp->aa2[k].j);
        if (cij == 0.0) continue;
        int p = tp->aa2[k].p, r = tp->aa2[k].r, q = tp->aa2[k].q, s = tp->aa2[k].s;
        gamma2_out[((((size_t)q * (size_t)na + (size_t)p) * (size_t)na + (size_t)s) * (size_t)na + (size_t)r)] += cij;
        gamma2_out[((((size_t)s * (size_t)na + (size_t)r) * (size_t)na + (size_t)q) * (size_t)na + (size_t)p)] += cij;
        gamma2_out[((((size_t)p * (size_t)na + (size_t)q) * (size_t)na + (size_t)r) * (size_t)na + (size_t)s)] += cij;
        gamma2_out[((((size_t)r * (size_t)na + (size_t)s) * (size_t)na + (size_t)p) * (size_t)na + (size_t)q)] += cij;

        gamma2_out[((((size_t)q * (size_t)na + (size_t)r) * (size_t)na + (size_t)s) * (size_t)na + (size_t)p)] -= cij;
        gamma2_out[((((size_t)s * (size_t)na + (size_t)p) * (size_t)na + (size_t)q) * (size_t)na + (size_t)r)] -= cij;
        gamma2_out[((((size_t)r * (size_t)na + (size_t)q) * (size_t)na + (size_t)p) * (size_t)na + (size_t)s)] -= cij;
        gamma2_out[((((size_t)p * (size_t)na + (size_t)s) * (size_t)na + (size_t)r) * (size_t)na + (size_t)q)] -= cij;
    }

    for (size_t k = 0; k < tp->n_bb2; ++k) {
        double cij = (double)tp->bb2[k].ph * aim_gas_ci_rdm_pair_weight(c0, dc, tp->bb2[k].i, tp->bb2[k].j);
        if (cij == 0.0) continue;
        int p = tp->bb2[k].p, r = tp->bb2[k].r, q = tp->bb2[k].q, s = tp->bb2[k].s;
        gamma2_out[((((size_t)q * (size_t)na + (size_t)p) * (size_t)na + (size_t)s) * (size_t)na + (size_t)r)] += cij;
        gamma2_out[((((size_t)s * (size_t)na + (size_t)r) * (size_t)na + (size_t)q) * (size_t)na + (size_t)p)] += cij;
        gamma2_out[((((size_t)p * (size_t)na + (size_t)q) * (size_t)na + (size_t)r) * (size_t)na + (size_t)s)] += cij;
        gamma2_out[((((size_t)r * (size_t)na + (size_t)s) * (size_t)na + (size_t)p) * (size_t)na + (size_t)q)] += cij;

        gamma2_out[((((size_t)q * (size_t)na + (size_t)r) * (size_t)na + (size_t)s) * (size_t)na + (size_t)p)] -= cij;
        gamma2_out[((((size_t)s * (size_t)na + (size_t)p) * (size_t)na + (size_t)q) * (size_t)na + (size_t)r)] -= cij;
        gamma2_out[((((size_t)r * (size_t)na + (size_t)q) * (size_t)na + (size_t)p) * (size_t)na + (size_t)s)] -= cij;
        gamma2_out[((((size_t)p * (size_t)na + (size_t)s) * (size_t)na + (size_t)r) * (size_t)na + (size_t)q)] -= cij;
    }

    for (size_t k = 0; k < tp->n_ab2; ++k) {
        double cij = (double)tp->ab2[k].ph * aim_gas_ci_rdm_pair_weight(c0, dc, tp->ab2[k].i, tp->ab2[k].j);
        if (cij == 0.0) continue;
        int pa = tp->ab2[k].pa, qa = tp->ab2[k].qa, pb = tp->ab2[k].pb, qb = tp->ab2[k].qb;
        gamma2_out[((((size_t)qa * (size_t)na + (size_t)pa) * (size_t)na + (size_t)qb) * (size_t)na + (size_t)pb)] += cij;
        gamma2_out[((((size_t)qb * (size_t)na + (size_t)pb) * (size_t)na + (size_t)qa) * (size_t)na + (size_t)pa)] += cij;
        gamma2_out[((((size_t)pa * (size_t)na + (size_t)qa) * (size_t)na + (size_t)pb) * (size_t)na + (size_t)qb)] += cij;
        gamma2_out[((((size_t)pb * (size_t)na + (size_t)qb) * (size_t)na + (size_t)pa) * (size_t)na + (size_t)qa)] += cij;
    }
}

/* ---------------------------------------------------------------------------------------------------------------
 * the CI blocked by the irrep of the determinants
 *
 * With the orbitals labelled (aim_gasscf_sym.c) the Hamiltonian, the spin penalty and S^2 do not couple determinants of
 * different irreps: the irrep of a determinant is the product of the labels of its occupied spin orbitals (their exclusive
 * or), and (tu|vw) and h_tu that the labels say are zero are exactly zero. The CI is then solved in the determinants of one
 * irrep, a "sector", with the topology, the solvers and the density matrices of the full space, and the state returned is the
 * one the full-space solver returns. That solver finds the lowest root of the whole space when the space is small enough for
 * its dense branch (every sector is solved at every call here, and the lowest root is the state, so that a change of the
 * lowest sector along the macro-iteration is followed as it is in C1); above that it starts from the determinant of lowest
 * diagonal and stays in its irrep (that sector is followed). Two sectors with the same lowest root, a spatially degenerate
 * state whose C1 vector is an arbitrary combination, end the blocking: the full-space solver from then on. The state
 * exported to the response code is always in the full space (zero outside its sector).
 * ------------------------------------------------------------------------------------------------------------ */

#define AIM_GAS_BLK_TIE   1e-9 /* Ha: lowest roots of two sectors this close are degenerate */
#define AIM_GAS_ROT_TOL   1e-8 /* the orbital gradient between orbitals of different irreps is zero by symmetry to this */
#define AIM_GAS_DENSE_MAX 256  /* the dense branch of aim_gas_ci_solve_ground */

typedef struct aim_gas_sector {
    int32_t         irrep, n;
    int32_t        *idx;     /* [n] positions in the full determinant list */
    uint32_t       *da, *db; /* [n] */
    double         *c;       /* [n] work vector */
    aim_gas_ci_topo tp;
} aim_gas_sector;

typedef struct aim_gas_blk {
    int32_t        n_sec, n_full, dense, off, cur;
    aim_gas_sector sec[8];
    int32_t        n_solves, n_changes, n_ties;
    double         tie_gap;
    double         e_pen[8];   /* the lowest root of each sector at the last solve or scan, with the spin penalty as the solver has it */
    int32_t        have_e[8];
    double         spin_shift, s2_target;
} aim_gas_blk;

static int aim_gas_blk_is_off(const aim_gas_blk *b) { return b && b->off; }

static void aim_gas_blk_free(aim_gas_blk *b)
{
    if (!b) return;
    for (int32_t s = 0; s < 8; ++s) {
        free(b->sec[s].idx); free(b->sec[s].da); free(b->sec[s].db); free(b->sec[s].c);
        aim_gas_ci_topo_free(&b->sec[s].tp);
    }
    free(b);
}

static int32_t aim_gas_det_irrep(uint32_t a, uint32_t b, const int32_t *lab, int32_t n_act)
{
    int32_t g = 0;
    for (int32_t t = 0; t < n_act; ++t) {
        if ((a >> t) & 1u) g ^= lab[t];
        if ((b >> t) & 1u) g ^= lab[t];
    }
    return g;
}

/* NULL (the full space) when the determinants fall into one irrep or the orbitals are not labelled */
static aim_gas_blk *aim_gas_blk_build(
    int32_t n_act, int32_t n_det, const uint32_t *det_a, const uint32_t *det_b, const int32_t *lab, int32_t n_irrep,
    int32_t two_spin_S, int32_t n_b_elec)
{
    if (n_irrep < 2 || n_irrep > 8) return NULL;
    int32_t count[8] = {0, 0, 0, 0, 0, 0, 0, 0}, n_sec = 0;
    int32_t *irr = (int32_t *)malloc((size_t)n_det * sizeof(int32_t));
    if (!irr) return NULL;
    for (int32_t i = 0; i < n_det; ++i) {
        irr[i] = aim_gas_det_irrep(det_a[i], det_b[i], lab, n_act);
        if (irr[i] < 0 || irr[i] >= n_irrep) { free(irr); return NULL; }
        ++count[irr[i]];
    }
    for (int32_t g = 0; g < n_irrep; ++g) n_sec += count[g] > 0 ? 1 : 0;
    if (n_sec < 2) { free(irr); return NULL; }
    aim_gas_blk *b = (aim_gas_blk *)calloc(1u, sizeof(*b));
    if (!b) { free(irr); return NULL; }
    b->n_full = n_det;
    b->dense = (n_det <= AIM_GAS_DENSE_MAX);
    b->cur = -1;
    int32_t k = 0;
    for (int32_t g = 0; g < n_irrep; ++g) {
        if (count[g] == 0) continue;
        aim_gas_sector *sc = &b->sec[k++];
        sc->irrep = g;
        sc->n = count[g];
        sc->idx = (int32_t *)malloc((size_t)sc->n * sizeof(int32_t));
        sc->da = (uint32_t *)malloc((size_t)sc->n * sizeof(uint32_t));
        sc->db = (uint32_t *)malloc((size_t)sc->n * sizeof(uint32_t));
        sc->c = (double *)calloc((size_t)sc->n, sizeof(double));
        if (!sc->idx || !sc->da || !sc->db || !sc->c) { aim_gas_blk_free(b); free(irr); return NULL; }
        int32_t w = 0;
        for (int32_t i = 0; i < n_det; ++i) {
            if (irr[i] != g) continue;
            sc->idx[w] = i; sc->da[w] = det_a[i]; sc->db[w] = det_b[i];
            ++w;
        }
        if (aim_gas_build_ci_topo(n_act, sc->n, sc->da, sc->db, two_spin_S, n_b_elec, &sc->tp) != AIM_OK) {
            aim_gas_blk_free(b); free(irr); return NULL;
        }
        ++b->n_sec;
    }
    free(irr);
    return b;
}

static void aim_gas_blk_scatter(const aim_gas_sector *sc, int32_t n_full, double *c_full)
{
    memset(c_full, 0, (size_t)n_full * sizeof(double));
    for (int32_t k = 0; k < sc->n; ++k) c_full[sc->idx[k]] = sc->c[k];
}

static void aim_gas_blk_gather(aim_gas_sector *sc, const double *c_full)
{
    for (int32_t k = 0; k < sc->n; ++k) sc->c[k] = c_full[sc->idx[k]];
}

/* aim_gas_ci_solve_ground in the sector(s) of the blocked CI; c0_io is in the full space */
static int32_t aim_gas_blk_solve(
    aim_gas_blk *b, const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b, const double *h_eff,
    const double *eri, double spin_shift, double s2_target, double *c0_io, double *e_out, double *s2_out)
{
    if (!b || b->off) {
        return aim_gas_ci_solve_ground(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, c0_io, e_out, s2_out);
    }
    ++b->n_solves;
    b->spin_shift = spin_shift;
    b->s2_target = s2_target;
    int32_t rc = AIM_OK;
    if (b->dense) {
        double e_s[8], s2_s[8];
        int32_t best = -1, second = -1;
        for (int32_t s = 0; s < b->n_sec; ++s) {
            aim_gas_sector *sc = &b->sec[s];
            memset(sc->c, 0, (size_t)sc->n * sizeof(double));
            rc = aim_gas_ci_solve_ground(&sc->tp, sc->da, sc->db, h_eff, eri, spin_shift, s2_target, sc->c, &e_s[s], &s2_s[s]);
            if (rc != AIM_OK) return rc;
            b->e_pen[s] = e_s[s] + spin_shift * (s2_s[s] - s2_target);
            b->have_e[s] = 1;
            if (best < 0 || b->e_pen[s] < b->e_pen[best]) { second = best; best = s; }
            else if (second < 0 || b->e_pen[s] < b->e_pen[second]) second = s;
        }
        if (second >= 0 && b->e_pen[second] - b->e_pen[best] <= AIM_GAS_BLK_TIE) {
            const double gap = b->e_pen[second] - b->e_pen[best];
            ++b->n_ties;
            if (b->tie_gap == 0.0 || gap < b->tie_gap) b->tie_gap = gap;
            b->off = 1;
            return aim_gas_ci_solve_ground(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, c0_io, e_out, s2_out);
        }
        if (b->cur >= 0 && b->cur != best) ++b->n_changes;
        b->cur = best;
        aim_gas_blk_scatter(&b->sec[best], b->n_full, c0_io);
        *e_out = e_s[best];
        *s2_out = s2_s[best];
        return AIM_OK;
    }
    if (b->cur < 0) {
        /* the solver started from the determinant of lowest diagonal stays in its irrep */
        double *diag = (double *)malloc((size_t)tp->n_det * sizeof(double));
        if (!diag) return AIM_ERR_NOMEM;
        aim_gas_ci_build_diag(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, diag);
        int32_t best = 0;
        for (int32_t i = 1; i < tp->n_det; ++i) if (diag[i] < diag[best]) best = i;
        free(diag);
        for (int32_t s = 0; s < b->n_sec; ++s) {
            if (b->sec[s].n > 0 && b->sec[s].idx[0] <= best) {
                for (int32_t k = 0; k < b->sec[s].n; ++k) if (b->sec[s].idx[k] == best) b->cur = s;
            }
        }
        if (b->cur < 0) return AIM_ERR_ARG;
    }
    aim_gas_sector *sc = &b->sec[b->cur];
    aim_gas_blk_gather(sc, c0_io);
    rc = aim_gas_ci_solve_ground(&sc->tp, sc->da, sc->db, h_eff, eri, spin_shift, s2_target, sc->c, e_out, s2_out);
    if (rc != AIM_OK) return rc;
    b->e_pen[b->cur] = *e_out + spin_shift * (*s2_out - s2_target);
    b->have_e[b->cur] = 1;
    aim_gas_blk_scatter(sc, b->n_full, c0_io);
    return AIM_OK;
}

/* aim_gas_ci_build_rdms for the state of the sector it is in */
static void aim_gas_blk_rdms(
    aim_gas_blk *b, const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b, const double *c0,
    double *gamma1_out, double *gamma_spin_out, double *gamma2_out)
{
    if (!b || b->off || b->cur < 0) {
        aim_gas_ci_build_rdms(tp, det_a, det_b, c0, NULL, gamma1_out, gamma_spin_out, gamma2_out);
        return;
    }
    aim_gas_sector *sc = &b->sec[b->cur];
    aim_gas_blk_gather(sc, c0);
    aim_gas_ci_build_rdms(&sc->tp, sc->da, sc->db, sc->c, NULL, gamma1_out, gamma_spin_out, gamma2_out);
}

/* The blocked solver and the full-space solver on a Hamiltonian that is given (h [n_act^2], chemist (tu|vw) [n_act^4], orbitals
 * with the labels label[n_act] of n_irrep irreps, one GAS space): a model on which the tests put the choices of the blocked CI
 * that a molecule does not reach (a tie, a start sector that is not the lowest). Two solves, the second from the vector of the
 * first at a slightly different Hamiltonian, as the macro-iteration makes them. info[0..3]: blocked at the end (1/0), ties, the
 * dense branch (1/0), determinants; e_blk and e_full: the energies of the second solve, c_blk and c_full [n_det]: its vectors. */
AIM_INTERNAL int32_t aim_gasscf_ci_probe(
    int32_t n_act, int32_t n_a, int32_t n_b, const int32_t *label, int32_t n_irrep, const double *h, const double *eri, int32_t *info,
    double *e_blk, double *e_full, double *c_blk, double *c_full)
{
    if (n_act < 1 || n_act > AIM_GASSCF_MAX_ACT_ORBITALS || !label || !h || !eri || !info || !e_blk || !e_full) return AIM_ERR_ARG;
    const int32_t gas_norb[1] = {n_act}, cum[1] = {n_a + n_b};
    uint32_t *da = NULL, *db = NULL;
    int32_t nd = 0;
    int32_t rc = aim_gas_enumerate_dets(n_act, 1, gas_norb, cum, cum, n_a, n_b, AIM_GAS_MAX_DETS, &da, &db, &nd);
    if (rc != AIM_OK) return rc;
    const int32_t two_spin_S = n_a - n_b;
    const double ms = 0.5 * (double)two_spin_S, s2t = ms * (ms + 1.0);
    aim_gas_ci_topo tp;
    rc = aim_gas_build_ci_topo(n_act, nd, da, db, two_spin_S, n_b, &tp);
    aim_gas_blk *blk = rc == AIM_OK ? aim_gas_blk_build(n_act, nd, da, db, label, n_irrep, two_spin_S, n_b) : NULL;
    const size_t nh = (size_t)n_act * (size_t)n_act, ne = nh * nh;
    double *h2 = (double *)malloc(nh * sizeof(double)), *eri2 = (double *)malloc(ne * sizeof(double));
    double *cb = (double *)calloc((size_t)nd, sizeof(double)), *cf = (double *)calloc((size_t)nd, sizeof(double));
    if (rc == AIM_OK && (!h2 || !eri2 || !cb || !cf)) rc = AIM_ERR_NOMEM;
    double eb = 0.0, ef = 0.0, sb = 0.0, sf = 0.0;
    for (int pass = 0; pass < 2 && rc == AIM_OK; ++pass) {
        const double f = pass ? 1.0 + 1e-3 : 1.0;
        for (size_t i = 0; i < nh; ++i) h2[i] = h[i] * f;
        for (size_t i = 0; i < ne; ++i) eri2[i] = eri[i] * f;
        rc = aim_gas_blk_solve(blk, &tp, da, db, h2, eri2, AIM_GAS_SPIN_PENALTY, s2t, cb, &eb, &sb);
        if (rc == AIM_OK) rc = aim_gas_ci_solve_ground(&tp, da, db, h2, eri2, AIM_GAS_SPIN_PENALTY, s2t, cf, &ef, &sf);
    }
    if (rc == AIM_OK) {
        info[0] = (blk && !blk->off) ? 1 : 0;
        info[1] = blk ? blk->n_ties : 0;
        info[2] = blk ? blk->dense : (nd <= AIM_GAS_DENSE_MAX);
        info[3] = nd;
        *e_blk = eb; *e_full = ef;
        if (c_blk) memcpy(c_blk, cb, (size_t)nd * sizeof(double));
        if (c_full) memcpy(c_full, cf, (size_t)nd * sizeof(double));
    }
    free(h2); free(eri2); free(cb); free(cf); free(da); free(db);
    aim_gas_ci_topo_free(&tp);
    aim_gas_blk_free(blk);
    return rc;
}

/* what the blocked CI did, into the report of the state */
static int aim_gas_eq_ci(const char *a, const char *b)
{
    if (!a || !b || !a[0] || !b[0]) return 0;
    while (*a && *b) {
        const int ca = (*a >= 'A' && *a <= 'Z') ? *a - 'A' + 'a' : *a, cb = (*b >= 'A' && *b <= 'Z') ? *b - 'A' + 'a' : *b;
        if (ca != cb) return 0;
        ++a; ++b;
    }
    return *a == '\0' && *b == '\0';
}

static void aim_gas_blk_fill_report(const aim_gas_blk *b, int32_t n_det, const char *declared, aim_gasscf_sym_report *rep)
{
    rep->n_det_full = n_det;
    rep->n_det_ci = n_det;
    rep->ci_irrep = -1;
    rep->ci_lowest_irrep = -1;
    if (b) {
        rep->n_sector = b->n_sec;
        rep->ci_dense = b->dense;
        rep->ci_solves = b->n_solves;
        rep->ci_changes = b->n_changes;
        rep->ci_ties = b->n_ties;
        rep->ci_tie_gap = b->tie_gap;
        double lowest = 0.0;
        for (int32_t s = 0; s < b->n_sec; ++s) {
            const int32_t g = b->sec[s].irrep;
            rep->sector_dim[g] = b->sec[s].n;
            rep->sector_energy[g] = b->have_e[s] ? b->e_pen[s] : 0.0;
            if (b->have_e[s] && (rep->ci_lowest_irrep < 0 || b->e_pen[s] < lowest)) { lowest = b->e_pen[s]; rep->ci_lowest_irrep = g; }
        }
        if (!b->off && b->cur >= 0) {
            rep->ci_blocked = 1;
            rep->n_det_ci = b->sec[b->cur].n;
            rep->ci_irrep = b->sec[b->cur].irrep;
            snprintf(rep->ci_irrep_name, sizeof(rep->ci_irrep_name), "%s", rep->irrep_name[rep->ci_irrep]);
            if (!b->dense && rep->ci_lowest_irrep >= 0 && rep->ci_lowest_irrep != rep->ci_irrep && !rep->note[0]) {
                /* the full-space solver above its dense branch stays in the irrep of its start determinant: so does the blocked CI,
                 * and the state is not the lowest root of the space; the report says where that is */
                snprintf(rep->note, sizeof(rep->note),
                         "the CI follows irrep %s, the irrep of the lowest-diagonal determinant, as the full-space solver does; the lowest root of the space is in %s",
                         rep->irrep_name[rep->ci_irrep], rep->irrep_name[rep->ci_lowest_irrep]);
            }
        }
    }
    snprintf(rep->declared, sizeof(rep->declared), "%.23s", declared ? declared : "");
    for (int32_t g = 0; g < rep->n_irrep && g < 8; ++g) {
        if (aim_gas_eq_ci(rep->declared, rep->irrep_name[g])) {
            rep->declared_is_irrep = 1;
            if (g == rep->ci_irrep) rep->declared_is_state = 1;
        }
    }
}

/* the lowest root of every sector at the integrals of the final state: the sector of the state is the lowest in C1 when the
 * dense branch decides, and is where the solver started when it does not (the report says which, and by how much) */
static void aim_gas_blk_scan(aim_gas_blk *b, const double *h_eff, const double *eri)
{
    if (!b) return;
    for (int32_t s = 0; s < b->n_sec; ++s) {
        aim_gas_sector *sc = &b->sec[s];
        double e = 0.0, s2 = 0.0;
        memset(sc->c, 0, (size_t)sc->n * sizeof(double));
        if (aim_gas_ci_solve_ground(&sc->tp, sc->da, sc->db, h_eff, eri, b->spin_shift, b->s2_target, sc->c, &e, &s2) == AIM_OK) {
            b->e_pen[s] = e + b->spin_shift * (s2 - b->s2_target);
            b->have_e[s] = 1;
        }
    }
}

AIM_INTERNAL void aim_gasscf_state_destroy(aim_gasscf_state *st)
{
    if (!st) return;
    free(st->C_mo);
    free(st->F_inact_ao);
    free(st->F_act_ao);
    free(st->F_gen_mo);
    free(st->h_eff_act);
    free(st->eri_act);
    free(st->det_a);
    free(st->det_b);
    free(st->ci_c0);
    free(st->gamma1_act);
    free(st->gamma_spin_act);
    free(st->gamma2_act);
    free(st);
}

AIM_INTERNAL int32_t aim_gasscf_ci_solve_linear(
    const aim_gasscf_state *st, int apply_spin_shift,
    int32_t n_rhs, const double *rhs_det, double *sol_det)
{
    if (!st || n_rhs < 1 || !rhs_det || !sol_det || st->n_det < 1) return AIM_ERR_ARG;
    int32_t nd = st->n_det;
    int32_t n_act_e = 0;
    for (int32_t t = 0; t < st->n_act; ++t) n_act_e += (int32_t)llround(st->gamma1_act[(size_t)t * (size_t)st->n_act + (size_t)t]);
    int32_t n_b = (n_act_e - st->two_spin_S) / 2;

    aim_gas_ci_topo tp;
    int32_t rc = aim_gas_build_ci_topo(st->n_act, nd, st->det_a, st->det_b, st->two_spin_S, n_b, &tp);
    if (rc != AIM_OK) return rc;

    double spin_shift = apply_spin_shift ? AIM_GAS_SPIN_PENALTY : 0.0;
    double ms = 0.5 * (double)st->two_spin_S;
    double s2_target = ms * (ms + 1.0);
    double *diag = (double *)malloc((size_t)nd * sizeof(double));
    double *Hc0 = (double *)malloc((size_t)nd * sizeof(double));
    double *R = (double *)malloc((size_t)n_rhs * (size_t)nd * sizeof(double));
    double *Z = (double *)malloc((size_t)n_rhs * (size_t)nd * sizeof(double));
    double *P = (double *)malloc((size_t)n_rhs * (size_t)nd * sizeof(double));
    double *AP = (double *)malloc((size_t)n_rhs * (size_t)nd * sizeof(double));
    if (!diag || !Hc0 || !R || !Z || !P || !AP) {
        free(diag); free(Hc0); free(R); free(Z); free(P); free(AP);
        aim_gas_ci_topo_free(&tp);
        return AIM_ERR_NOMEM;
    }

    aim_gas_ci_build_diag(&tp, st->det_a, st->det_b, st->h_eff_act, st->eri_act,
                          spin_shift, s2_target, diag);
    aim_gas_ci_matvec(&tp, st->det_a, st->det_b, diag, st->h_eff_act, st->eri_act,
                      spin_shift, 1, st->ci_c0, Hc0);
    double e0_pen = 0.0;
    for (int32_t i = 0; i < nd; ++i) e0_pen += st->ci_c0[i] * Hc0[i];
    for (int32_t i = 0; i < nd; ++i) diag[i] -= e0_pen;

    memset(sol_det, 0, (size_t)n_rhs * (size_t)nd * sizeof(double));
    for (int32_t r = 0; r < n_rhs; ++r) {
        double *rr = R + (size_t)r * (size_t)nd;
        double *zr = Z + (size_t)r * (size_t)nd;
        double *pr = P + (size_t)r * (size_t)nd;
        const double *rhs_r = rhs_det + (size_t)r * (size_t)nd;
        double ov = 0.0;
        for (int32_t i = 0; i < nd; ++i) ov += st->ci_c0[i] * rhs_r[i];
        for (int32_t i = 0; i < nd; ++i) {
            double v = rhs_r[i] - ov * st->ci_c0[i];
            rr[i] = v;
            double d = (diag[i] > 0.05) ? diag[i] : 0.05;
            zr[i] = v / d;
        }
        double oz = 0.0;
        for (int32_t i = 0; i < nd; ++i) oz += st->ci_c0[i] * zr[i];
        for (int32_t i = 0; i < nd; ++i) {
            zr[i] -= oz * st->ci_c0[i];
            pr[i] = zr[i];
        }
    }

    int max_cg = (nd < 200) ? (nd + 20) : 200;
    for (int it = 0; it < max_cg; ++it) {
        aim_gas_ci_matvec(&tp, st->det_a, st->det_b, diag, st->h_eff_act, st->eri_act,
                          spin_shift, n_rhs, P, AP);
        int any_active = 0;
        for (int32_t r = 0; r < n_rhs; ++r) {
            double *xr = sol_det + (size_t)r * (size_t)nd;
            double *rr = R + (size_t)r * (size_t)nd;
            double *zr = Z + (size_t)r * (size_t)nd;
            double *pr = P + (size_t)r * (size_t)nd;
            double *apr = AP + (size_t)r * (size_t)nd;
            double r2 = 0.0, rz = 0.0, pAp = 0.0;
            for (int32_t i = 0; i < nd; ++i) {
                r2 += rr[i] * rr[i];
                rz += rr[i] * zr[i];
                pAp += pr[i] * apr[i];
            }
            if (!(sqrt(r2) > 1e-11) || !(pAp > 1e-24)) continue;
            any_active = 1;
            double alpha = rz / pAp;
            double rz_new = 0.0;
            for (int32_t i = 0; i < nd; ++i) {
                xr[i] += alpha * pr[i];
                rr[i] -= alpha * apr[i];
                double d = (diag[i] > 0.05) ? diag[i] : 0.05;
                zr[i] = rr[i] / d;
            }
            double ox = 0.0, oz = 0.0;
            for (int32_t i = 0; i < nd; ++i) {
                ox += st->ci_c0[i] * xr[i];
                oz += st->ci_c0[i] * zr[i];
            }
            for (int32_t i = 0; i < nd; ++i) {
                xr[i] -= ox * st->ci_c0[i];
                zr[i] -= oz * st->ci_c0[i];
                rz_new += rr[i] * zr[i];
            }
            double beta = (fabs(rz) > 1e-30) ? (rz_new / rz) : 0.0;
            for (int32_t i = 0; i < nd; ++i) pr[i] = zr[i] + beta * pr[i];
        }
        if (!any_active) break;
    }

    free(diag); free(Hc0); free(R); free(Z); free(P); free(AP);
    aim_gas_ci_topo_free(&tp);
    return AIM_OK;
}

/* The ground state of the full space of determinants of a state, with the integrals the state holds and by the solver of the
 * macro-iteration: the reference that a CI blocked by irrep is compared with (c0_out [n_det], the energy of the active
 * space as aim_gasscf_state.e_act_0, <S^2>). */
AIM_INTERNAL int32_t aim_gasscf_ci_ground_full(const aim_gasscf_state *st, double *c0_out, double *e_out, double *s2_out)
{
    if (!st || !c0_out || !e_out || !s2_out || st->n_det < 1 || !st->det_a || !st->det_b || !st->h_eff_act || !st->eri_act) return AIM_ERR_ARG;
    int32_t n_act_e = 0;
    for (int32_t t = 0; t < st->n_act; ++t) n_act_e += (int32_t)llround(st->gamma1_act[(size_t)t * (size_t)st->n_act + (size_t)t]);
    aim_gas_ci_topo tp;
    int32_t rc = aim_gas_build_ci_topo(st->n_act, st->n_det, st->det_a, st->det_b, st->two_spin_S, (n_act_e - st->two_spin_S) / 2, &tp);
    if (rc != AIM_OK) return rc;
    const double ms = 0.5 * (double)st->two_spin_S;
    memset(c0_out, 0, (size_t)st->n_det * sizeof(double));
    rc = aim_gas_ci_solve_ground(&tp, st->det_a, st->det_b, st->h_eff_act, st->eri_act, AIM_GAS_SPIN_PENALTY, ms * (ms + 1.0), c0_out,
                                 e_out, s2_out);
    aim_gas_ci_topo_free(&tp);
    return rc;
}

AIM_INTERNAL void aim_gasscf_build_1rdm_transition(
    const aim_gasscf_state *st, const double *vec_r, int spin_diff, double *tdm_act_out)
{
    int32_t na = st->n_act, nd = st->n_det;
    memset(tdm_act_out, 0, (size_t)na * (size_t)na * sizeof(double));
    int32_t n_act_e = 0;
    for (int32_t t = 0; t < na; ++t) n_act_e += (int32_t)llround(st->gamma1_act[(size_t)t * (size_t)na + (size_t)t]);
    int32_t n_b = (n_act_e - st->two_spin_S) / 2;
    aim_gas_ci_topo tp;
    if (aim_gas_build_ci_topo(na, nd, st->det_a, st->det_b, st->two_spin_S, n_b, &tp) != AIM_OK) return;

    double sgn_b = spin_diff ? -1.0 : 1.0;
    for (int32_t i = 0; i < nd; ++i) {
        double w = st->ci_c0[i] * vec_r[i];
        if (w == 0.0) continue;
        uint32_t ia = st->det_a[i], ib = st->det_b[i];
        for (int t = 0; t < na; ++t) {
            double c = ((ia >> t) & 1u ? 1.0 : 0.0) + sgn_b * ((ib >> t) & 1u ? 1.0 : 0.0);
            tdm_act_out[(size_t)t * (size_t)na + (size_t)t] += w * c;
        }
    }
    for (size_t k = 0; k < tp.n_a1; ++k) {
        int32_t i = tp.a1[k].i, j = tp.a1[k].j;
        int p = tp.a1[k].p, q = tp.a1[k].q;
        double ph = (double)tp.a1[k].ph;
        tdm_act_out[(size_t)q * (size_t)na + (size_t)p] += ph * vec_r[j] * st->ci_c0[i];
        tdm_act_out[(size_t)p * (size_t)na + (size_t)q] += ph * vec_r[i] * st->ci_c0[j];
    }
    for (size_t k = 0; k < tp.n_b1; ++k) {
        int32_t i = tp.b1[k].i, j = tp.b1[k].j;
        int p = tp.b1[k].p, q = tp.b1[k].q;
        double ph = sgn_b * (double)tp.b1[k].ph;
        tdm_act_out[(size_t)q * (size_t)na + (size_t)p] += ph * vec_r[j] * st->ci_c0[i];
        tdm_act_out[(size_t)p * (size_t)na + (size_t)q] += ph * vec_r[i] * st->ci_c0[j];
    }
    aim_gas_ci_topo_free(&tp);
}

AIM_INTERNAL int32_t aim_gasscf_ci_apply_1e(
    const aim_gasscf_state *st, const double *M_act, int spin_diff, double *out_det)
{
    if (!st || !M_act || !out_det) return AIM_ERR_ARG;
    int32_t na = st->n_act, nd = st->n_det;
    memset(out_det, 0, (size_t)nd * sizeof(double));
    int32_t n_act_e = 0;
    for (int32_t t = 0; t < na; ++t) n_act_e += (int32_t)llround(st->gamma1_act[(size_t)t * (size_t)na + (size_t)t]);
    int32_t n_b = (n_act_e - st->two_spin_S) / 2;
    aim_gas_ci_topo tp;
    int32_t rc = aim_gas_build_ci_topo(na, nd, st->det_a, st->det_b, st->two_spin_S, n_b, &tp);
    if (rc != AIM_OK) return rc;

    double sgn_b = spin_diff ? -1.0 : 1.0;
    for (int32_t i = 0; i < nd; ++i) {
        double d = 0.0;
        uint32_t ia = st->det_a[i], ib = st->det_b[i];
        for (int t = 0; t < na; ++t) {
            double c = ((ia >> t) & 1u ? 1.0 : 0.0) + sgn_b * ((ib >> t) & 1u ? 1.0 : 0.0);
            d += M_act[(size_t)t * (size_t)na + (size_t)t] * c;
        }
        out_det[i] += d * st->ci_c0[i];
    }
    for (size_t k = 0; k < tp.n_a1; ++k) {
        int32_t i = tp.a1[k].i, j = tp.a1[k].j;
        int p = tp.a1[k].p, q = tp.a1[k].q;
        double ph = (double)tp.a1[k].ph;
        out_det[j] += ph * M_act[(size_t)q * (size_t)na + (size_t)p] * st->ci_c0[i];
        out_det[i] += ph * M_act[(size_t)p * (size_t)na + (size_t)q] * st->ci_c0[j];
    }
    for (size_t k = 0; k < tp.n_b1; ++k) {
        int32_t i = tp.b1[k].i, j = tp.b1[k].j;
        int p = tp.b1[k].p, q = tp.b1[k].q;
        double ph = sgn_b * (double)tp.b1[k].ph;
        out_det[j] += ph * M_act[(size_t)q * (size_t)na + (size_t)p] * st->ci_c0[i];
        out_det[i] += ph * M_act[(size_t)p * (size_t)na + (size_t)q] * st->ci_c0[j];
    }
    aim_gas_ci_topo_free(&tp);
    return AIM_OK;
}

static int32_t aim_gas_eval_ao_and_eri(
    aim_ctx *ctx, const aim_ints *ints, aim_gas_sym *gs, int32_t nao, int32_t n_mo,
    int32_t n_inact, int32_t n_act, const double *C_mo,
    const double *h_ao, double v_nn, const double *gamma1_act,
    double *F_inact_ao, double *F_act_ao, double *h_eff_act,
    double *eri_act, double *J_ap_out, double *e_inact_vnn_out)
{
    size_t nn = (size_t)nao * (size_t)nao;
    size_t na = (size_t)n_act;
    const double *C_in = C_mo;
    const double *C_ac = C_mo + (size_t)n_inact * (size_t)nao;

    double *D_pack = (double *)calloc(2u * nn, sizeof(double));
    double *J_pack = (double *)calloc(2u * nn, sizeof(double));
    double *K_pack = (double *)calloc(2u * nn, sizeof(double));
    double *tmp = (double *)malloc((size_t)nao * na * sizeof(double));
    if (!D_pack || !J_pack || !K_pack || !tmp) {
        free(D_pack); free(J_pack); free(K_pack); free(tmp);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = AIM_OK;
    if (n_inact > 0) rc = aim_dgemm(1, 0, nao, nao, n_inact, 2.0, C_in, C_in, 0.0, D_pack);
    if (rc == AIM_OK && n_act > 0) {
        rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gamma1_act, C_ac, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_ac, tmp, 0.0, D_pack + nn);
    }
    if (rc == AIM_OK && ints) {
        rc = aim_gas_sym_jk(gs, ctx, ints, AIM_GAS_PASS_FOCK, 2, D_pack, J_pack, K_pack);
    }
    if (rc == AIM_OK) {
        memcpy(F_inact_ao, h_ao, nn * sizeof(double));
        for (size_t u = 0; u < nn; ++u) {
            F_inact_ao[u] += J_pack[u] - 0.5 * K_pack[u];
            F_act_ao[u] = J_pack[nn + u] - 0.5 * K_pack[nn + u];
        }
        double e_in = 0.0;
        for (size_t u = 0; u < nn; ++u) e_in += 0.5 * D_pack[u] * (h_ao[u] + F_inact_ao[u]);
        *e_inact_vnn_out = v_nn + e_in;

        if (n_act > 0) {
            rc = aim_dgemm(0, 0, n_act, nao, nao, 1.0, C_ac, F_inact_ao, 0.0, tmp);
            if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_act, n_act, nao, 1.0, tmp, C_ac, 0.0, h_eff_act);
            if (rc == AIM_OK) (void)aim_gas_sym_mask_h(gs, n_act, h_eff_act); /* orbitals of different irreps: zero */
        }
    }
    free(D_pack); free(J_pack); free(K_pack);

    int32_t n_ap = (n_act * (n_act + 1)) / 2;
    if (rc == AIM_OK && n_ap > 0 && ints) {
        double *M_ap = (double *)calloc((size_t)n_ap * nn, sizeof(double));
        double *B_vw = (double *)malloc(na * na * sizeof(double));
        if (!M_ap || !B_vw) { free(M_ap); free(B_vw); free(tmp); return AIM_ERR_NOMEM; }
        int32_t ap = 0;
        for (int v = 0; v < n_act; ++v) {
            const double *cv = C_ac + (size_t)v * (size_t)nao;
            for (int w = v; w < n_act; ++w) {
                const double *cw = C_ac + (size_t)w * (size_t)nao;
                double *M = M_ap + (size_t)ap * nn;
                if (v == w) {
                    rc = aim_dger(nao, nao, 1.0, cv, cv, M, nao);
                } else {
                    rc = aim_dger(nao, nao, 0.5, cv, cw, M, nao);
                    if (rc == AIM_OK) rc = aim_dger(nao, nao, 0.5, cw, cv, M, nao);
                }
                if (rc != AIM_OK) break;
                ++ap;
            }
            if (rc != AIM_OK) break;
        }
        if (rc == AIM_OK) rc = aim_gas_sym_pair_j(gs, ctx, ints, n_act, C_ac, n_ap, M_ap, J_ap_out);
        free(M_ap);
        if (rc == AIM_OK) {
            memset(eri_act, 0, na * na * na * na * sizeof(double));
            ap = 0;
            for (int v = 0; v < n_act && rc == AIM_OK; ++v) {
                for (int w = v; w < n_act && rc == AIM_OK; ++w) {
                    const double *Jvw = J_ap_out + (size_t)ap * nn;
                    rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_ac, 0.0, tmp);
                    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, n_act, nao, 1.0, C_ac, tmp, 0.0, B_vw);
                    if (rc == AIM_OK) {
                        for (int t = 0; t < n_act; ++t) {
                            for (int u = 0; u < n_act; ++u) {
                                double val = B_vw[(size_t)t * na + (size_t)u];
                                eri_act[((((size_t)t * na + (size_t)u) * na + (size_t)v) * na + (size_t)w)] = val;
                                eri_act[((((size_t)t * na + (size_t)u) * na + (size_t)w) * na + (size_t)v)] = val;
                            }
                        }
                    }
                    ++ap;
                }
            }
        }
        free(B_vw);
        /* (tu|vw) vanishes unless the product of the four irreps is the totally symmetric one */
        if (rc == AIM_OK) (void)aim_gas_sym_mask_eri(gs, n_act, eri_act);
    } else if (rc == AIM_OK && n_act > 0) {
        memset(eri_act, 0, na * na * na * na * sizeof(double));
    }
    free(tmp);
    (void)n_mo;
    return rc;
}

static int32_t aim_gas_build_fock_gen(
    int32_t nao, int32_t n_mo, int32_t n_inact, int32_t n_act,
    const double *C_mo, const double *F_inact_ao, const double *F_act_ao,
    const double *gamma1_act, const double *gamma2_act, const double *J_ap,
    double *F_tot_mo, double *F_gen_mo)
{
    size_t nn = (size_t)nao * (size_t)nao;
    size_t na = (size_t)n_act;
    const double *C_ac = C_mo + (size_t)n_inact * (size_t)nao;

    double *tmp = (double *)malloc((size_t)n_mo * (size_t)nao * sizeof(double));
    double *FI_mo = (double *)malloc((size_t)n_mo * (size_t)n_mo * sizeof(double));
    double *Q_mo = (double *)calloc((size_t)n_mo * (na > 0 ? na : 1u), sizeof(double));
    double *t_mat = (double *)malloc((size_t)nao * (na > 0 ? na : 1u) * sizeof(double));
    double *T_pu = (double *)malloc((size_t)n_mo * (na > 0 ? na : 1u) * sizeof(double));
    if (!tmp || !FI_mo || !Q_mo || !t_mat || !T_pu) {
        free(tmp); free(FI_mo); free(Q_mo); free(t_mat); free(T_pu);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_inact_ao, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, C_mo, 0.0, FI_mo);
    if (rc == AIM_OK) {
        rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_act_ao, 0.0, tmp);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, C_mo, 0.0, F_tot_mo);
    }
    if (rc == AIM_OK) {
        for (size_t u = 0; u < (size_t)n_mo * (size_t)n_mo; ++u) F_tot_mo[u] += FI_mo[u];
    }

    if (rc == AIM_OK && n_act > 0 && J_ap) {
        int32_t ap = 0;
        for (int v = 0; v < n_act && rc == AIM_OK; ++v) {
            for (int w = v; w < n_act && rc == AIM_OK; ++w) {
                const double *Jvw = J_ap + (size_t)ap * nn;
                rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_ac, 0.0, t_mat);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_act, nao, 1.0, C_mo, t_mat, 0.0, T_pu);
                if (rc == AIM_OK) {
                    for (int t = 0; t < n_act; ++t) {
                        for (int32_t p = 0; p < n_mo; ++p) {
                            double acc = 0.0;
                            for (int u = 0; u < n_act; ++u) {
                                double gval = (v == w)
                                    ? aim_gas_eri_val(n_act, gamma2_act, t, u, v, v)
                                    : (aim_gas_eri_val(n_act, gamma2_act, t, u, v, w) +
                                       aim_gas_eri_val(n_act, gamma2_act, t, u, w, v));
                                acc += T_pu[(size_t)p * na + (size_t)u] * gval;
                            }
                            Q_mo[(size_t)p * na + (size_t)t] += acc;
                        }
                    }
                }
                ++ap;
            }
        }
    }

    if (rc == AIM_OK) {
        memset(F_gen_mo, 0, (size_t)n_mo * (size_t)n_mo * sizeof(double));
        for (int32_t p = 0; p < n_mo; ++p) {
            for (int32_t i = 0; i < n_inact; ++i) {
                F_gen_mo[(size_t)p * (size_t)n_mo + (size_t)i] = 2.0 * F_tot_mo[(size_t)p * (size_t)n_mo + (size_t)i];
            }
            for (int32_t t = 0; t < n_act; ++t) {
                double acc = Q_mo[(size_t)p * na + (size_t)t];
                for (int32_t u = 0; u < n_act; ++u) {
                    acc += FI_mo[(size_t)p * (size_t)n_mo + (size_t)(n_inact + u)] *
                           gamma1_act[(size_t)t * na + (size_t)u];
                }
                F_gen_mo[(size_t)p * (size_t)n_mo + (size_t)(n_inact + t)] = acc;
            }
        }
    }

    free(tmp); free(FI_mo); free(Q_mo); free(t_mat); free(T_pu);
    return rc;
}

/* Mixed CI/orbital derivative of the generalized Fock matrix. The core Fock
 * belongs in the active one-body block, while only the transition active Fock
 * belongs in inactive-orbital columns; including the reference core Fock in
 * those columns would add a spurious CI-independent term. */
static int32_t aim_gas_build_fock_gen_cross(
    int32_t nao, int32_t n_mo, int32_t n_inact, int32_t n_act,
    const double *C_mo, const double *F_core_ao, const double *F_act_transition_ao,
    const double *gamma1_transition, const double *gamma2_transition, const double *J_ap,
    double *F_gen_out)
{
    size_t nn = (size_t)nao * (size_t)nao;
    size_t na = (size_t)n_act;
    const double *C_act = C_mo + (size_t)n_inact * (size_t)nao;
    double *tmp = (double *)malloc((size_t)n_mo * (size_t)nao * sizeof(double));
    double *FI_mo = (double *)malloc((size_t)n_mo * (size_t)n_mo * sizeof(double));
    double *FA_mo = (double *)malloc((size_t)n_mo * (size_t)n_mo * sizeof(double));
    double *Q_mo = (double *)calloc((size_t)n_mo * na, sizeof(double));
    double *t_mat = (double *)malloc((size_t)nao * na * sizeof(double));
    double *T_pu = (double *)malloc((size_t)n_mo * na * sizeof(double));
    if (!tmp || !FI_mo || !FA_mo || !Q_mo || !t_mat || !T_pu) {
        free(tmp); free(FI_mo); free(FA_mo); free(Q_mo); free(t_mat); free(T_pu);
        return AIM_ERR_NOMEM;
    }
    int32_t rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_core_ao, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, C_mo, 0.0, FI_mo);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_act_transition_ao, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp, C_mo, 0.0, FA_mo);

    int32_t ap = 0;
    for (int32_t v = 0; rc == AIM_OK && v < n_act; ++v) {
        for (int32_t w = v; rc == AIM_OK && w < n_act; ++w, ++ap) {
            const double *Jvw = J_ap + (size_t)ap * nn;
            rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_act, 0.0, t_mat);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_act, nao, 1.0, C_mo, t_mat, 0.0, T_pu);
            if (rc == AIM_OK) {
                for (int32_t t = 0; t < n_act; ++t) {
                    for (int32_t p = 0; p < n_mo; ++p) {
                        double acc = 0.0;
                        for (int32_t u = 0; u < n_act; ++u) {
                            double gval = (v == w)
                                ? aim_gas_eri_val(n_act, gamma2_transition, t, u, v, v)
                                : (aim_gas_eri_val(n_act, gamma2_transition, t, u, v, w) +
                                   aim_gas_eri_val(n_act, gamma2_transition, t, u, w, v));
                            acc += T_pu[(size_t)p * na + (size_t)u] * gval;
                        }
                        Q_mo[(size_t)p * na + (size_t)t] += acc;
                    }
                }
            }
        }
    }
    if (rc == AIM_OK) {
        memset(F_gen_out, 0, (size_t)n_mo * (size_t)n_mo * sizeof(double));
        for (int32_t p = 0; p < n_mo; ++p) {
            for (int32_t i = 0; i < n_inact; ++i) {
                F_gen_out[(size_t)p * (size_t)n_mo + (size_t)i] =
                    2.0 * FA_mo[(size_t)p * (size_t)n_mo + (size_t)i];
            }
            for (int32_t t = 0; t < n_act; ++t) {
                double acc = Q_mo[(size_t)p * na + (size_t)t];
                for (int32_t u = 0; u < n_act; ++u) {
                    acc += FI_mo[(size_t)p * (size_t)n_mo + (size_t)(n_inact + u)] *
                           gamma1_transition[(size_t)t * na + (size_t)u];
                }
                F_gen_out[(size_t)p * (size_t)n_mo + (size_t)(n_inact + t)] = acc;
            }
        }
    }
    free(tmp); free(FI_mo); free(FA_mo); free(Q_mo); free(t_mat); free(T_pu);
    return rc;
}

/* Riemannian CI gradient and Hessian on the normalized real coefficient sphere.
 * The coefficient phase/normalization direction is removed by the projector
 * P = I - c c^T; `energy_penalty_out` is the Rayleigh quotient of the actual
 * spin-penalized CI Hamiltonian, not the unpenalized reported energy. */
static int32_t aim_gas_ci_tangent_hessian_apply(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *h_eff, const double *eri, double spin_shift, double s2_target,
    const double *c0, const double *x_in, double *gradient_out, double *hessian_x_out,
    double *energy_penalty_out)
{
    if (!tp || !det_a || !det_b || !h_eff || !eri || !c0 || !x_in ||
        !gradient_out || !hessian_x_out || tp->n_det < 1) return AIM_ERR_ARG;
    const int32_t nd = tp->n_det;
    double norm2 = 0.0;
    for (int32_t i = 0; i < nd; ++i) norm2 += c0[i] * c0[i];
    if (!(norm2 > 1e-24) || fabs(norm2 - 1.0) > 1e-8) return AIM_ERR_PRECISION;

    double *diag = (double *)malloc((size_t)nd * sizeof(double));
    double *hc = (double *)malloc((size_t)nd * sizeof(double));
    double *hx = (double *)malloc((size_t)nd * sizeof(double));
    double *xt = (double *)malloc((size_t)nd * sizeof(double));
    if (!diag || !hc || !hx || !xt) {
        free(diag); free(hc); free(hx); free(xt);
        return AIM_ERR_NOMEM;
    }
    aim_gas_ci_build_diag(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, diag);
    aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, 1, c0, hc);
    double rayleigh = 0.0;
    for (int32_t i = 0; i < nd; ++i) rayleigh += c0[i] * hc[i];
    if (energy_penalty_out) *energy_penalty_out = rayleigh;

    double x_overlap = 0.0;
    for (int32_t i = 0; i < nd; ++i) x_overlap += c0[i] * x_in[i];
    for (int32_t i = 0; i < nd; ++i) xt[i] = x_in[i] - x_overlap * c0[i];

    double c_residual = 0.0;
    for (int32_t i = 0; i < nd; ++i) c_residual += c0[i] * hc[i];
    for (int32_t i = 0; i < nd; ++i) hc[i] -= c_residual * c0[i];
    double hc_overlap = 0.0;
    for (int32_t i = 0; i < nd; ++i) hc_overlap += c0[i] * hc[i];
    for (int32_t i = 0; i < nd; ++i) gradient_out[i] = 2.0 * (hc[i] - hc_overlap * c0[i]);

    aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, 1, xt, hx);
    double hx_overlap = 0.0;
    for (int32_t i = 0; i < nd; ++i) hx_overlap += c0[i] * hx[i];
    for (int32_t i = 0; i < nd; ++i) {
        hx[i] -= rayleigh * xt[i];
        hx[i] -= c0[i] * hx_overlap;
        hessian_x_out[i] = 2.0 * hx[i];
    }
    free(diag); free(hc); free(hx); free(xt);
    return AIM_OK;
}

/* Apply the analytic CI Hamiltonian derivative dH(K) to a root vector once
 * the orbital derivative engine has formed d h_eff and d eri_act. */
static int32_t aim_gas_ci_integral_derivative_apply(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *dh_eff, const double *deri_act, const double *c0, double *out)
{
    if (!tp || !det_a || !det_b || !dh_eff || !deri_act || !c0 || !out || tp->n_det < 1) return AIM_ERR_ARG;
    double *diag = (double *)malloc((size_t)tp->n_det * sizeof(double));
    if (!diag) return AIM_ERR_NOMEM;
    aim_gas_ci_build_diag(tp, det_a, det_b, dh_eff, deri_act, 0.0, 0.0, diag);
    aim_gas_ci_matvec(tp, det_a, det_b, diag, dh_eff, deri_act, 0.0, 1, c0, out);
    free(diag);
    return AIM_OK;
}

static int32_t aim_gas_ci_expectation(
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *h_eff, const double *eri, double spin_shift, double s2_target,
    const double *c0, double *energy_out, double *s2_out, double *residual_max_out)
{
    if (!tp || !det_a || !det_b || !h_eff || !eri || !c0 || !energy_out || !s2_out || tp->n_det < 1) return AIM_ERR_ARG;
    double norm2 = 0.0;
    for (int32_t i = 0; i < tp->n_det; ++i) norm2 += c0[i] * c0[i];
    if (!(norm2 > 1e-24) || fabs(norm2 - 1.0) > 1e-8) return AIM_ERR_PRECISION;
    double *diag = (double *)malloc((size_t)tp->n_det * sizeof(double));
    double *hc = (double *)malloc((size_t)tp->n_det * sizeof(double));
    if (!diag || !hc) { free(diag); free(hc); return AIM_ERR_NOMEM; }
    aim_gas_ci_build_diag(tp, det_a, det_b, h_eff, eri, spin_shift, s2_target, diag);
    aim_gas_ci_matvec(tp, det_a, det_b, diag, h_eff, eri, spin_shift, 1, c0, hc);
    double e_pen = 0.0;
    for (int32_t i = 0; i < tp->n_det; ++i) e_pen += c0[i] * hc[i];
    const double s2 = aim_gas_ci_eval_s2(tp, c0);
    double residual_max = 0.0;
    for (int32_t i = 0; i < tp->n_det; ++i) {
        const double r = hc[i] - e_pen * c0[i];
        if (fabs(r) > residual_max) residual_max = fabs(r);
    }
    *energy_out = e_pen - spin_shift * (s2 - s2_target);
    *s2_out = s2;
    if (residual_max_out) *residual_max_out = residual_max;
    free(diag); free(hc);
    return AIM_OK;
}

/* Exact derivative of the shared-orbital gradient with respect to one CI
 * tangent vector. `dc` is a coefficient-space tangent, and the density builder
 * forms d gamma1 and d gamma2 analytically from the Slater-Condon graph. The
 * same function can be accumulated with state weights for a state average. */
static int32_t aim_gas_ci_mixed_orbital_gradient(
    aim_ctx *ctx, const aim_ints *ints, aim_gas_sym *gs, int32_t nao, int32_t n_mo,
    int32_t n_inact, int32_t n_act, const double *C_mo, const double *F_core_ao,
    const aim_gas_ci_topo *tp, const uint32_t *det_a, const uint32_t *det_b,
    const double *c0, const double *dc, const double *J_ap,
    size_t n_pair, const int32_t *pair_p, const int32_t *pair_q,
    double *gradient_out)
{
    if (!ctx || !C_mo || !F_core_ao || !tp || !det_a || !det_b || !c0 || !dc ||
        !J_ap || (n_pair > 0 && (!pair_p || !pair_q || !gradient_out)) ||
        nao < 1 || n_mo < 1 || n_inact < 0 || n_act < 1) return AIM_ERR_ARG;
    size_t na = (size_t)n_act;
    size_t nn = (size_t)nao * (size_t)nao;
    size_t n2 = na * na;
    size_t n4 = n2 * n2;
    double *gamma1_dot = (double *)calloc(n2, sizeof(double));
    double *gamma_spin_dot = (double *)calloc(n2, sizeof(double));
    double *gamma2_dot = (double *)calloc(n4, sizeof(double));
    double *D_dot = (double *)calloc(nn, sizeof(double));
    double *J_dot = (double *)calloc(nn, sizeof(double));
    double *K_dot = (double *)calloc(nn, sizeof(double));
    double *F_act_dot = (double *)calloc(nn, sizeof(double));
    double *F_gen_dot = (double *)calloc((size_t)n_mo * (size_t)n_mo, sizeof(double));
    double *tmp = (double *)calloc(na * (size_t)nao, sizeof(double));
    if (!gamma1_dot || !gamma_spin_dot || !gamma2_dot || !D_dot || !J_dot || !K_dot ||
        !F_act_dot || !F_gen_dot || !tmp) {
        free(gamma1_dot); free(gamma_spin_dot); free(gamma2_dot); free(D_dot); free(J_dot); free(K_dot);
        free(F_act_dot); free(F_gen_dot); free(tmp);
        return AIM_ERR_NOMEM;
    }

    aim_gas_ci_build_rdms(tp, det_a, det_b, c0, dc, gamma1_dot, gamma_spin_dot, gamma2_dot);
    const double *C_act = C_mo + (size_t)n_inact * (size_t)nao;
    int32_t rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gamma1_dot, C_act, 0.0, tmp);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_act, tmp, 0.0, D_dot);
    if (rc == AIM_OK && ints) rc = aim_gas_sym_jk(gs, ctx, ints, AIM_GAS_PASS_FOCK, 1, D_dot, J_dot, K_dot);
    if (rc == AIM_OK) {
        for (size_t i = 0; i < nn; ++i) F_act_dot[i] = J_dot[i] - 0.5 * K_dot[i];
        rc = aim_gas_build_fock_gen_cross(nao, n_mo, n_inact, n_act, C_mo, F_core_ao, F_act_dot,
                                          gamma1_dot, gamma2_dot, J_ap, F_gen_dot);
    }
    if (rc == AIM_OK) {
        for (size_t k = 0; k < n_pair; ++k) {
            const int32_t p = pair_p[k], q = pair_q[k];
            gradient_out[k] = 2.0 * (F_gen_dot[(size_t)q * (size_t)n_mo + (size_t)p] -
                                     F_gen_dot[(size_t)p * (size_t)n_mo + (size_t)q]);
        }
    }
    free(gamma1_dot); free(gamma_spin_dot); free(gamma2_dot); free(D_dot); free(J_dot); free(K_dot);
    free(F_act_dot); free(F_gen_dot); free(tmp);
    return rc;
}

/* First derivatives of the active Hamiltonian integrals and generalized-Fock
 * gradient along a nonredundant orbital generator K. All derivatives are
 * analytic contractions of K C, the current AO integrals and the fixed CI
 * RDMs. This is the orbital Hessian-vector primitive and supplies dH(K)c for
 * the opposite mixed block; it contains no perturbed-energy sampling. */
static int32_t aim_gas_orbital_directional_derivatives(
    aim_ctx *ctx, const aim_ints *ints, aim_gas_sym *gs,
    int32_t nao, int32_t n_mo, int32_t n_inact, int32_t n_act,
    const double *C_mo, const double *F_inact_ao, const double *F_act_ao,
    const double *gamma1_act, const double *gamma2_act, const double *J_ap,
    const double *K_mo, double *dh_eff_out, double *deri_act_out, double *dF_gen_out)
{
    if (!ctx || !C_mo || !F_inact_ao || !F_act_ao || !gamma1_act || !gamma2_act ||
        !J_ap || !K_mo || !dh_eff_out || !deri_act_out || !dF_gen_out ||
        nao < 1 || n_mo < 1 || n_inact < 0 || n_act < 1) return AIM_ERR_ARG;
    const size_t nn = (size_t)nao * (size_t)nao;
    const size_t na = (size_t)n_act;
    const size_t n_mo2 = (size_t)n_mo * (size_t)n_mo;
    const size_t n_pair_act = (na * (na + 1u)) / 2u;
    const size_t n_pair_act_ao = n_pair_act * nn;
    const size_t n_active4 = na * na * na * na;
    const double *C_act = C_mo + (size_t)n_inact * (size_t)nao;

    double *C_dot = (double *)calloc((size_t)n_mo * (size_t)nao, sizeof(double));
    double *D_dot = (double *)calloc(2u * nn, sizeof(double));
    double *J_dot = (double *)calloc(2u * nn, sizeof(double));
    double *K_dot = (double *)calloc(2u * nn, sizeof(double));
    double *F_in_dot = (double *)calloc(nn, sizeof(double));
    double *F_act_dot = (double *)calloc(nn, sizeof(double));
    double *F_tot_ao = (double *)malloc(nn * sizeof(double));
    double *F_tot_dot_ao = (double *)malloc(nn * sizeof(double));
    double *M_dot = (double *)calloc(n_pair_act_ao, sizeof(double));
    double *J_pair_dot = (double *)calloc(n_pair_act_ao, sizeof(double));
    double *tmp_ao_act = (double *)malloc((size_t)nao * na * sizeof(double));
    double *tmp_mo_ao = (double *)malloc((size_t)n_mo * (size_t)nao * sizeof(double));
    double *FI_dot = (double *)calloc(n_mo2, sizeof(double));
    double *F_tot_dot = (double *)calloc(n_mo2, sizeof(double));
    double *T_dot = (double *)calloc((size_t)n_mo * na, sizeof(double));
    double *Q_dot = (double *)calloc((size_t)n_mo * na, sizeof(double));
    double *B_dot = (double *)calloc(na * na, sizeof(double));
    if (!C_dot || !D_dot || !J_dot || !K_dot || !F_in_dot || !F_act_dot || !F_tot_ao ||
        !F_tot_dot_ao || !M_dot || !J_pair_dot || !tmp_ao_act || !tmp_mo_ao || !FI_dot ||
        !F_tot_dot || !T_dot || !Q_dot || !B_dot) {
        free(C_dot); free(D_dot); free(J_dot); free(K_dot); free(F_in_dot); free(F_act_dot);
        free(F_tot_ao); free(F_tot_dot_ao); free(M_dot); free(J_pair_dot); free(tmp_ao_act);
        free(tmp_mo_ao); free(FI_dot); free(F_tot_dot); free(T_dot); free(Q_dot); free(B_dot);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_dgemm(0, 0, n_mo, nao, n_mo, 1.0, K_mo, C_mo, 0.0, C_dot);
    if (rc == AIM_OK) {
        for (int32_t i = 0; i < n_inact; ++i) {
            const double *ci = C_mo + (size_t)i * (size_t)nao;
            const double *di = C_dot + (size_t)i * (size_t)nao;
            for (int32_t mu = 0; mu < nao; ++mu) {
                for (int32_t nu = 0; nu < nao; ++nu) {
                    D_dot[(size_t)mu * (size_t)nao + (size_t)nu] +=
                        2.0 * (di[mu] * ci[nu] + ci[mu] * di[nu]);
                }
            }
        }
        double *D_act_dot = D_dot + nn;
        double *tmp_act = (double *)malloc(na * (size_t)nao * sizeof(double));
        double *tmp_act_dot = (double *)malloc(na * (size_t)nao * sizeof(double));
        if (!tmp_act || !tmp_act_dot) {
            free(tmp_act); free(tmp_act_dot); rc = AIM_ERR_NOMEM;
        } else {
            const double *C_act_dot = C_dot + (size_t)n_inact * (size_t)nao;
            rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gamma1_act, C_act, 0.0, tmp_act);
            if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gamma1_act, C_act_dot, 0.0, tmp_act_dot);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_act_dot, tmp_act, 0.0, D_act_dot);
            if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_act, tmp_act_dot, 1.0, D_act_dot);
            free(tmp_act); free(tmp_act_dot);
        }
    }
    if (rc == AIM_OK && ints) rc = aim_gas_sym_jk(gs, ctx, ints, AIM_GAS_PASS_FOCK, 2, D_dot, J_dot, K_dot);
    if (rc == AIM_OK) {
        if (ints) {
            for (size_t u = 0; u < nn; ++u) {
                F_in_dot[u] = J_dot[u] - 0.5 * K_dot[u];
                F_act_dot[u] = J_dot[nn + u] - 0.5 * K_dot[nn + u];
            }
        }
        for (size_t u = 0; u < nn; ++u) {
            F_tot_ao[u] = F_inact_ao[u] + F_act_ao[u];
            F_tot_dot_ao[u] = F_in_dot[u] + F_act_dot[u];
        }
    }

    if (rc == AIM_OK) {
        int32_t ap = 0;
        const double *C_act_dot = C_dot + (size_t)n_inact * (size_t)nao;
        for (int32_t v = 0; v < n_act; ++v) {
            const double *cv = C_act + (size_t)v * (size_t)nao;
            const double *dv = C_act_dot + (size_t)v * (size_t)nao;
            for (int32_t w = v; w < n_act; ++w, ++ap) {
                const double *cw = C_act + (size_t)w * (size_t)nao;
                const double *dw = C_act_dot + (size_t)w * (size_t)nao;
                double *M = M_dot + (size_t)ap * nn;
                if (v == w) {
                    rc = aim_dger(nao, nao, 1.0, dv, cv, M, nao);
                    if (rc == AIM_OK) rc = aim_dger(nao, nao, 1.0, cv, dv, M, nao);
                } else {
                    rc = aim_dger(nao, nao, 0.5, dv, cw, M, nao);
                    if (rc == AIM_OK) rc = aim_dger(nao, nao, 0.5, cv, dw, M, nao);
                    if (rc == AIM_OK) rc = aim_dger(nao, nao, 0.5, dw, cv, M, nao);
                    if (rc == AIM_OK) rc = aim_dger(nao, nao, 0.5, cw, dv, M, nao);
                }
                if (rc != AIM_OK) break;
            }
            if (rc != AIM_OK) break;
        }
    }
    if (rc == AIM_OK && ints) rc = aim_gas_sym_pair_j(gs, ctx, ints, n_act, C_act,
                                                      (int32_t)n_pair_act, M_dot, J_pair_dot);

    if (rc == AIM_OK) {
        const double *C_act_dot = C_dot + (size_t)n_inact * (size_t)nao;
        rc = aim_dgemm(0, 0, n_act, nao, nao, 1.0, C_act_dot, F_inact_ao, 0.0, tmp_ao_act);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_act, n_act, nao, 1.0, tmp_ao_act, C_act, 0.0, dh_eff_out);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, nao, nao, 1.0, C_act, F_in_dot, 0.0, tmp_ao_act);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_act, n_act, nao, 1.0, tmp_ao_act, C_act, 1.0, dh_eff_out);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, nao, nao, 1.0, C_act, F_inact_ao, 0.0, tmp_ao_act);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_act, n_act, nao, 1.0, tmp_ao_act, C_act_dot, 1.0, dh_eff_out);
    }

    if (rc == AIM_OK) {
        memset(deri_act_out, 0, n_active4 * sizeof(double));
        int32_t ap = 0;
        const double *C_act_dot = C_dot + (size_t)n_inact * (size_t)nao;
        for (int32_t v = 0; v < n_act && rc == AIM_OK; ++v) {
            for (int32_t w = v; w < n_act && rc == AIM_OK; ++w, ++ap) {
                const double *Jvw = J_ap + (size_t)ap * nn;
                const double *dJvw = J_pair_dot + (size_t)ap * nn;
                rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_act, 0.0, tmp_ao_act);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, n_act, nao, 1.0, C_act_dot, tmp_ao_act, 0.0, B_dot);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, dJvw, C_act, 0.0, tmp_mo_ao);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_act_dot, 1.0, tmp_mo_ao);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_act, n_act, nao, 1.0, C_act, tmp_mo_ao, 1.0, B_dot);
                if (rc == AIM_OK) {
                    for (int32_t t = 0; t < n_act; ++t) {
                        for (int32_t u = 0; u < n_act; ++u) {
                            double val = B_dot[(size_t)t * na + (size_t)u];
                            deri_act_out[((((size_t)t * na + (size_t)u) * na + (size_t)v) * na + (size_t)w)] = val;
                            deri_act_out[((((size_t)t * na + (size_t)u) * na + (size_t)w) * na + (size_t)v)] = val;
                        }
                    }
                }
            }
        }
        if (rc == AIM_OK && gs) {
            (void)aim_gas_sym_mask_h(gs, n_act, dh_eff_out);
            (void)aim_gas_sym_mask_eri(gs, n_act, deri_act_out);
        }
    }

    if (rc == AIM_OK) {
        memset(FI_dot, 0, n_mo2 * sizeof(double));
        memset(F_tot_dot, 0, n_mo2 * sizeof(double));
        rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_dot, F_inact_ao, 0.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_mo, 0.0, FI_dot);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_in_dot, 1.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_mo, 1.0, FI_dot);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_inact_ao, 0.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_dot, 1.0, FI_dot);

        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_dot, F_tot_ao, 0.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_mo, 0.0, F_tot_dot);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_tot_dot_ao, 1.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_mo, 1.0, F_tot_dot);
        if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, nao, nao, 1.0, C_mo, F_tot_ao, 0.0, tmp_mo_ao);
        if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, nao, 1.0, tmp_mo_ao, C_dot, 1.0, F_tot_dot);
    }

    if (rc == AIM_OK && ints) {
        int32_t ap = 0;
        const double *C_act_dot = C_dot + (size_t)n_inact * (size_t)nao;
        for (int32_t v = 0; v < n_act && rc == AIM_OK; ++v) {
            for (int32_t w = v; w < n_act && rc == AIM_OK; ++w, ++ap) {
                const double *Jvw = J_ap + (size_t)ap * nn;
                const double *dJvw = J_pair_dot + (size_t)ap * nn;
                rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, dJvw, C_act, 0.0, tmp_ao_act);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_act, nao, 1.0, C_mo, tmp_ao_act, 0.0, T_dot);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_act_dot, 0.0, tmp_ao_act);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_act, nao, 1.0, C_mo, tmp_ao_act, 1.0, T_dot);
                if (rc == AIM_OK) rc = aim_dgemm(0, 1, nao, n_act, nao, 1.0, Jvw, C_act, 0.0, tmp_ao_act);
                if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, n_act, nao, 1.0, C_dot, tmp_ao_act, 1.0, T_dot);
                if (rc == AIM_OK) {
                    for (int32_t t = 0; t < n_act; ++t) {
                        for (int32_t p = 0; p < n_mo; ++p) {
                            double acc = 0.0;
                            for (int32_t u = 0; u < n_act; ++u) {
                                double gval = (v == w)
                                    ? aim_gas_eri_val(n_act, gamma2_act, t, u, v, v)
                                    : (aim_gas_eri_val(n_act, gamma2_act, t, u, v, w) +
                                       aim_gas_eri_val(n_act, gamma2_act, t, u, w, v));
                                acc += T_dot[(size_t)p * na + (size_t)u] * gval;
                            }
                            Q_dot[(size_t)p * na + (size_t)t] += acc;
                        }
                    }
                }
            }
        }
    }
    if (rc == AIM_OK) {
        memset(dF_gen_out, 0, n_mo2 * sizeof(double));
        for (int32_t p = 0; p < n_mo; ++p) {
            for (int32_t i = 0; i < n_inact; ++i) {
                dF_gen_out[(size_t)p * (size_t)n_mo + (size_t)i] = 2.0 * F_tot_dot[(size_t)p * (size_t)n_mo + (size_t)i];
            }
            for (int32_t t = 0; t < n_act; ++t) {
                double acc = Q_dot[(size_t)p * na + (size_t)t];
                for (int32_t u = 0; u < n_act; ++u) {
                    acc += FI_dot[(size_t)p * (size_t)n_mo + (size_t)(n_inact + u)] *
                           gamma1_act[(size_t)t * na + (size_t)u];
                }
                dF_gen_out[(size_t)p * (size_t)n_mo + (size_t)(n_inact + t)] = acc;
            }
        }
    }

    free(C_dot); free(D_dot); free(J_dot); free(K_dot); free(F_in_dot); free(F_act_dot);
    free(F_tot_ao); free(F_tot_dot_ao); free(M_dot); free(J_pair_dot); free(tmp_ao_act);
    free(tmp_mo_ao); free(FI_dot); free(F_tot_dot); free(T_dot); free(Q_dot); free(B_dot);
    return rc;
}

typedef struct aim_gas_coupled_hvp_work {
    aim_ctx *ctx;
    const aim_ints *ints;
    aim_gas_sym *sym;
    int32_t nao, n_mo, n_inact, n_act, n_ci;
    int32_t project_sym, restrict_irrep;
    size_t n_pair;
    const int32_t *pair_p, *pair_q, *orb_labels;
    const double *C_mo, *F_inact_ao, *F_act_ao, *h_eff, *eri_act, *F_gen_mo;
    const double *gamma1_act, *gamma2_act, *J_ap, *ci_root;
    const uint32_t *det_a, *det_b;
    const unsigned char *ci_allowed; /* optional exact determinant-sector mask */
    const aim_gas_ci_topo *topo;
    double spin_shift, s2_target;
    double *K_mo, *dh_eff, *deri_act, *dF_gen;
    double *ci_gradient, *ci_integral_work, *mixed_orbital_work;
} aim_gas_coupled_hvp_work;

static int32_t aim_gas_coupled_sym_project_vector(aim_gas_coupled_hvp_work *w, double *orb)
{
    if (!w || (w->n_pair > 0 && (!orb || !w->K_mo || !w->pair_p || !w->pair_q))) return AIM_ERR_ARG;
    if (w->restrict_irrep) {
        if (!w->orb_labels) return AIM_ERR_ARG;
        for (size_t k = 0; k < w->n_pair; ++k) {
            if (w->orb_labels[w->pair_p[k]] != w->orb_labels[w->pair_q[k]]) orb[k] = 0.0;
        }
    }
    if (!w->project_sym || w->n_pair == 0) return AIM_OK;
    size_t mm = (size_t)w->n_mo * (size_t)w->n_mo;
    memset(w->K_mo, 0, mm * sizeof(double));
    for (size_t k = 0; k < w->n_pair; ++k) {
        const int32_t p = w->pair_p[k], q = w->pair_q[k];
        w->K_mo[(size_t)p * (size_t)w->n_mo + (size_t)q] = orb[k] / AIM_GAS_SQRT2;
        w->K_mo[(size_t)q * (size_t)w->n_mo + (size_t)p] = -orb[k] / AIM_GAS_SQRT2;
    }
    int32_t rc = aim_gas_sym_proj_apply(w->sym, w->K_mo);
    if (rc == AIM_OK) {
        for (size_t k = 0; k < w->n_pair; ++k) {
            orb[k] = AIM_GAS_SQRT2 * w->K_mo[(size_t)w->pair_p[k] * (size_t)w->n_mo + (size_t)w->pair_q[k]];
        }
    }
    return rc;
}

static int32_t aim_gas_coupled_project(void *user, int32_t n, double *v)
{
    aim_gas_coupled_hvp_work *w = (aim_gas_coupled_hvp_work *)user;
    if (!w || !v || w->n_pair > (size_t)INT32_MAX || n != (int32_t)w->n_pair + w->n_ci) return AIM_ERR_ARG;
    int32_t rc = aim_gas_coupled_sym_project_vector(w, v);
    if (rc != AIM_OK) return rc;
    if (w->ci_allowed) {
        for (int32_t i = 0; i < w->n_ci; ++i) {
            if (!w->ci_allowed[i]) v[(int32_t)w->n_pair + i] = 0.0;
        }
    }
    double overlap = 0.0;
    double norm2 = 0.0;
    for (int32_t i = 0; i < w->n_ci; ++i) {
        const double ci = v[(int32_t)w->n_pair + i];
        overlap += w->ci_root[i] * ci;
        norm2 += w->ci_root[i] * w->ci_root[i];
    }
    if (!(norm2 > 1e-24)) return AIM_ERR_PRECISION;
    overlap /= norm2;
    for (int32_t i = 0; i < w->n_ci; ++i) v[(int32_t)w->n_pair + i] -= overlap * w->ci_root[i];
    return AIM_OK;
}

/* Matrix-free Hessian action on the packed nonredundant product tangent
 * [interspace orbital rotations, normalized CI tangent]. The CI block and both
 * mixed blocks are exact; the orbital block is the analytic derivative of the
 * generalized-Fock gradient with the exponential-chart commutator correction. */
static int32_t aim_gas_coupled_hvp_apply(void *user, int32_t n, const double *v, double *Hv)
{
    aim_gas_coupled_hvp_work *w = (aim_gas_coupled_hvp_work *)user;
    if (!w || !v || !Hv || w->n_pair > (size_t)INT32_MAX ||
        n != (int32_t)w->n_pair + w->n_ci || !w->topo || !w->ci_root || !w->F_gen_mo) return AIM_ERR_ARG;
    memset(Hv, 0, (size_t)n * sizeof(double));
    memset(w->K_mo, 0, (size_t)w->n_mo * (size_t)w->n_mo * sizeof(double));
    for (size_t k = 0; k < w->n_pair; ++k) {
        const int32_t p = w->pair_p[k], q = w->pair_q[k];
        const double vk = (w->restrict_irrep && w->orb_labels[p] != w->orb_labels[q]) ? 0.0 : v[k];
        w->K_mo[(size_t)p * (size_t)w->n_mo + (size_t)q] = vk / AIM_GAS_SQRT2;
        w->K_mo[(size_t)q * (size_t)w->n_mo + (size_t)p] = -vk / AIM_GAS_SQRT2;
    }
    int32_t rc = AIM_OK;
    if (w->project_sym && w->n_pair > 0) rc = aim_gas_sym_proj_apply(w->sym, w->K_mo);
    if (rc == AIM_OK && w->n_pair > 0) {
        rc = aim_gas_orbital_directional_derivatives(
            w->ctx, w->ints, w->sym, w->nao, w->n_mo, w->n_inact, w->n_act,
            w->C_mo, w->F_inact_ao, w->F_act_ao, w->gamma1_act, w->gamma2_act, w->J_ap,
            w->K_mo, w->dh_eff, w->deri_act, w->dF_gen);
    }
    if (rc == AIM_OK && w->n_pair > 0) {
        for (size_t k = 0; k < w->n_pair; ++k) {
            const int32_t p = w->pair_p[k], q = w->pair_q[k];
            Hv[k] = (2.0 / AIM_GAS_SQRT2) * (w->dF_gen[(size_t)q * (size_t)w->n_mo + (size_t)p] -
                                       w->dF_gen[(size_t)p * (size_t)w->n_mo + (size_t)q]);
        }
        /* exp coordinates use a symmetric second derivative, while the
         * right-trivialized gradient derivative above follows exp(X)exp(K). */
        for (size_t k = 0; k < w->n_pair; ++k) {
            const int32_t p = w->pair_p[k], q = w->pair_q[k];
            double comm_gradient = 0.0;
            for (int32_t a = 0; a < w->n_mo; ++a) {
                for (int32_t b = a + 1; b < w->n_mo; ++b) {
                    double z_ab = 0.0;
                    if (a == p) z_ab += w->K_mo[(size_t)q * (size_t)w->n_mo + (size_t)b];
                    if (a == q) z_ab -= w->K_mo[(size_t)p * (size_t)w->n_mo + (size_t)b];
                    if (b == q) z_ab -= w->K_mo[(size_t)a * (size_t)w->n_mo + (size_t)p];
                    if (b == p) z_ab += w->K_mo[(size_t)a * (size_t)w->n_mo + (size_t)q];
                    const double g_ab = 2.0 * (w->F_gen_mo[(size_t)b * (size_t)w->n_mo + (size_t)a] -
                                               w->F_gen_mo[(size_t)a * (size_t)w->n_mo + (size_t)b]);
                    comm_gradient += g_ab * z_ab;
                }
            }
            Hv[k] -= 0.5 * comm_gradient / AIM_GAS_SQRT2;
        }
    }

    const double *ci_v = v + (int32_t)w->n_pair;
    double *ci_hv = Hv + (int32_t)w->n_pair;
    if (rc == AIM_OK) {
        rc = aim_gas_ci_tangent_hessian_apply(
            w->topo, w->det_a, w->det_b, w->h_eff, w->eri_act, w->spin_shift, w->s2_target,
            w->ci_root, ci_v, w->ci_gradient, ci_hv, NULL);
    }
    if (rc == AIM_OK && w->n_pair > 0) {
        rc = aim_gas_ci_integral_derivative_apply(
            w->topo, w->det_a, w->det_b, w->dh_eff, w->deri_act, w->ci_root, w->ci_integral_work);
        if (rc == AIM_OK) {
            double overlap = 0.0;
            for (int32_t i = 0; i < w->n_ci; ++i) overlap += w->ci_root[i] * w->ci_integral_work[i];
            for (int32_t i = 0; i < w->n_ci; ++i) {
                if (!w->ci_allowed || w->ci_allowed[i]) {
                    ci_hv[i] += 2.0 * (w->ci_integral_work[i] - overlap * w->ci_root[i]);
                }
            }
        }
    }
    if (rc == AIM_OK && w->n_pair > 0) {
        rc = aim_gas_ci_mixed_orbital_gradient(
            w->ctx, w->ints, w->sym, w->nao, w->n_mo, w->n_inact, w->n_act, w->C_mo, w->F_inact_ao,
            w->topo, w->det_a, w->det_b, w->ci_root, ci_v, w->J_ap,
            w->n_pair, w->pair_p, w->pair_q, w->mixed_orbital_work);
        if (rc == AIM_OK) {
            for (size_t k = 0; k < w->n_pair; ++k) Hv[k] += w->mixed_orbital_work[k] / AIM_GAS_SQRT2;
        }
    }
    if (rc == AIM_OK) rc = aim_gas_coupled_project(user, n, Hv);
    return rc;
}

/* A zero projected gradient is only a stationary point. At a ground-root
 * candidate, use matrix-free Lanczos starts to look for a physical negative
 * mode. A found mode is returned for an energy-tested trust-boundary escape;
 * the input state itself is never perturbed by this diagnostic. */
static int32_t aim_gas_coupled_curvature_probe(
    int32_t n, aim_newton_hvp_fn hvp, aim_newton_project_fn project, void *user,
    int32_t max_krylov, double curvature_tol, double *mode_out,
    double *curvature_out, int32_t *negative_out, int32_t *certified_out)
{
    if (n < 1 || !hvp || !mode_out || !curvature_out || !negative_out || !certified_out || max_krylov < 1 ||
        curvature_tol < 0.0) return AIM_ERR_ARG;
    memset(mode_out, 0, (size_t)n * sizeof(double));
    *curvature_out = 0.0; *negative_out = 0; *certified_out = 0;

    /* For small product tangents form the complete projected Hessian. Projected
     * coordinate vectors provide an explicit orthonormal basis, including the
     * zero-dimensional case after CI phase and symmetry redundancies are removed. */
    if (n <= 128) {
        const size_t nn = (size_t)n * (size_t)n;
        double *Qd = (double *)calloc(nn, sizeof(double));
        double *Hd = (double *)calloc(nn, sizeof(double));
        double *x = (double *)calloc((size_t)n, sizeof(double));
        double *hx = (double *)calloc((size_t)n, sizeof(double));
        if (!Qd || !Hd || !x || !hx) {
            free(Qd); free(Hd); free(x); free(hx);
            return AIM_ERR_NOMEM;
        }
        int32_t rank = 0, rc = AIM_OK;
        for (int32_t col = 0; col < n && rc == AIM_OK; ++col) {
            memset(x, 0, (size_t)n * sizeof(double));
            x[col] = 1.0;
            if (project) rc = project(user, n, x);
            for (int32_t pass = 0; rc == AIM_OK && pass < 2; ++pass) {
                for (int32_t j = 0; j < rank; ++j) {
                    const double *qj = Qd + (size_t)j * (size_t)n;
                    double overlap = 0.0;
                    rc = aim_ddot(n, qj, x, &overlap);
                    if (rc == AIM_OK) rc = aim_daxpy(n, -overlap, qj, x);
                    if (rc != AIM_OK) break;
                }
            }
            double norm = 0.0;
            if (rc == AIM_OK) rc = aim_dnrm2(n, x, &norm);
            if (rc != AIM_OK) break;
            if (norm <= 1e-12) continue;
            rc = aim_dscal(n, 1.0 / norm, x);
            if (rc == AIM_OK) memcpy(Qd + (size_t)rank * (size_t)n, x, (size_t)n * sizeof(double));
            if (rc == AIM_OK) ++rank;
        }
        if (rc == AIM_OK && rank > 0) {
            for (int32_t j = 0; j < rank && rc == AIM_OK; ++j) {
                const double *qj = Qd + (size_t)j * (size_t)n;
                memset(hx, 0, (size_t)n * sizeof(double));
                rc = hvp(user, n, qj, hx);
                if (rc == AIM_OK && project) rc = project(user, n, hx);
                for (int32_t i = 0; i < rank && rc == AIM_OK; ++i) {
                    const double *qi = Qd + (size_t)i * (size_t)n;
                    rc = aim_ddot(n, qi, hx, &Hd[(size_t)i * (size_t)n + (size_t)j]);
                }
            }
            double asymmetry = 0.0, scale = 1.0;
            for (int32_t i = 0; i < rank; ++i) {
                for (int32_t j = i + 1; j < rank; ++j) {
                    const double hij = Hd[(size_t)i * (size_t)n + (size_t)j];
                    const double hji = Hd[(size_t)j * (size_t)n + (size_t)i];
                    asymmetry = fmax(asymmetry, fabs(hij - hji));
                    scale = fmax(scale, fmax(fabs(hij), fabs(hji)));
                }
            }
            if (rc == AIM_OK && asymmetry > 1e-7 * scale) rc = AIM_ERR_PRECISION;
            if (rc == AIM_OK) {
                double *Hsmall = (double *)calloc((size_t)rank * (size_t)rank, sizeof(double));
                double *Usmall = (double *)calloc((size_t)rank * (size_t)rank, sizeof(double));
                double *Esmall = (double *)calloc((size_t)rank, sizeof(double));
                if (!Hsmall || !Usmall || !Esmall) rc = AIM_ERR_NOMEM;
                if (rc == AIM_OK) {
                    for (int32_t i = 0; i < rank; ++i) {
                        for (int32_t j = 0; j < rank; ++j) {
                            Hsmall[(size_t)i * (size_t)rank + (size_t)j] = Hd[(size_t)i * (size_t)n + (size_t)j];
                        }
                    }
                    rc = aim_dsyev(rank, Hsmall, Esmall, Usmall);
                }
                if (rc == AIM_OK) {
                    for (int32_t j = 0; j < rank; ++j) {
                        const double weight = Usmall[(size_t)j * (size_t)rank];
                        const double *qj = Qd + (size_t)j * (size_t)n;
                        for (int32_t i = 0; i < n; ++i) mode_out[i] += weight * qj[i];
                    }
                    *curvature_out = Esmall[0];
                    *negative_out = (Esmall[0] < -curvature_tol) ? 1 : 0;
                    *certified_out = 1;
                }
                free(Hsmall); free(Usmall); free(Esmall);
            }
        } else if (rc == AIM_OK) {
            *curvature_out = 0.0; *negative_out = 0; *certified_out = 1;
        }
        free(Qd); free(Hd); free(x); free(hx);
        return rc;
    }

    const int32_t kmax = (max_krylov < n) ? max_krylov : n;
    if ((size_t)n > SIZE_MAX / (size_t)kmax ||
        (size_t)n * (size_t)kmax > SIZE_MAX / sizeof(double) ||
        (size_t)kmax > SIZE_MAX / (size_t)kmax ||
        (size_t)kmax * (size_t)kmax > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    const size_t nq = (size_t)n * (size_t)kmax;
    const size_t kk = (size_t)kmax * (size_t)kmax;
    double *Q = (double *)calloc(nq, sizeof(double));
    double *Hq = (double *)calloc((size_t)n, sizeof(double));
    double *r = (double *)calloc((size_t)n, sizeof(double));
    double *qprev = (double *)calloc((size_t)n, sizeof(double));
    double *T = (double *)calloc(kk, sizeof(double));
    double *candidate = (double *)calloc((size_t)n, sizeof(double));
    double *best_mode = (double *)calloc((size_t)n, sizeof(double));
    if (!Q || !Hq || !r || !qprev || !T || !candidate || !best_mode) {
        free(Q); free(Hq); free(r); free(qprev); free(T); free(candidate); free(best_mode);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = AIM_OK;
    int32_t zero_tangent = 0;
    double best_curvature = INFINITY;
    int32_t n_start = (kmax == n) ? 1 : 3;
    for (int32_t start = 0; start < n_start && rc == AIM_OK; ++start) {
        uint32_t state = UINT32_C(0x9e3779b9) ^ (uint32_t)(start + 1) * UINT32_C(0x85ebca6b);
        double *q0 = Q;
        for (int32_t i = 0; i < n; ++i) {
            state = state * UINT32_C(1664525) + UINT32_C(1013904223);
            q0[i] = ((double)(state >> 8) / 8388608.0) - 1.0;
        }
        if (project) rc = project(user, n, q0);
        double qnorm = 0.0;
        if (rc == AIM_OK) rc = aim_dnrm2(n, q0, &qnorm);
        if (rc != AIM_OK) break;
        if (!isfinite(qnorm)) { rc = AIM_ERR_PRECISION; break; }
        if (!(qnorm > 1e-14)) {
            int32_t found_direction = 0;
            for (int32_t col = 0; col < n && rc == AIM_OK && !found_direction; ++col) {
                memset(q0, 0, (size_t)n * sizeof(double)); q0[col] = 1.0;
                if (project) rc = project(user, n, q0);
                if (rc == AIM_OK) rc = aim_dnrm2(n, q0, &qnorm);
                if (rc == AIM_OK && qnorm > 1e-14) found_direction = 1;
            }
            if (rc != AIM_OK) break;
            if (!found_direction) {
                *curvature_out = 0.0; *negative_out = 0; *certified_out = 1;
                zero_tangent = 1;
                break;
            }
        }
        rc = aim_dscal(n, 1.0 / qnorm, q0);
        if (rc != AIM_OK) break;

        memset(qprev, 0, (size_t)n * sizeof(double));
        memset(T, 0, kk * sizeof(double));
        double beta_prev = 0.0;
        int32_t k_used = 0;
        for (int32_t j = 0; j < kmax && rc == AIM_OK; ++j) {
            double *qj = Q + (size_t)j * (size_t)n;
            memset(Hq, 0, (size_t)n * sizeof(double));
            rc = hvp(user, n, qj, Hq);
            if (rc == AIM_OK && project) rc = project(user, n, Hq);
            double alpha = 0.0;
            if (rc == AIM_OK) rc = aim_ddot(n, qj, Hq, &alpha);
            if (rc != AIM_OK) break;
            for (int32_t i = 0; i < n; ++i) r[i] = Hq[i] - alpha * qj[i] - beta_prev * qprev[i];
            for (int32_t pass = 0; pass < 2; ++pass) {
                for (int32_t l = 0; l <= j; ++l) {
                    const double *ql = Q + (size_t)l * (size_t)n;
                    double overlap = 0.0;
                    rc = aim_ddot(n, ql, r, &overlap);
                    if (rc == AIM_OK) rc = aim_daxpy(n, -overlap, ql, r);
                    if (rc != AIM_OK) break;
                }
                if (rc != AIM_OK) break;
            }
            if (rc != AIM_OK) break;
            double beta = 0.0;
            rc = aim_dnrm2(n, r, &beta);
            if (rc != AIM_OK) break;
            T[(size_t)j * (size_t)kmax + (size_t)j] = alpha;
            if (j > 0) {
                T[(size_t)j * (size_t)kmax + (size_t)(j - 1)] = beta_prev;
                T[(size_t)(j - 1) * (size_t)kmax + (size_t)j] = beta_prev;
            }
            k_used = j + 1;
            if (!(beta > 1e-13) || j + 1 >= kmax) break;
            memcpy(qprev, qj, (size_t)n * sizeof(double));
            double *qnext = Q + (size_t)(j + 1) * (size_t)n;
            for (int32_t i = 0; i < n; ++i) qnext[i] = r[i] / beta;
            beta_prev = beta;
        }
        if (rc != AIM_OK || k_used < 1) break;

        double *T_small = (double *)calloc((size_t)k_used * (size_t)k_used, sizeof(double));
        double *U_small = (double *)calloc((size_t)k_used * (size_t)k_used, sizeof(double));
        double *eval_small = (double *)calloc((size_t)k_used, sizeof(double));
        if (!T_small || !U_small || !eval_small) {
            free(T_small); free(U_small); free(eval_small); rc = AIM_ERR_NOMEM; break;
        }
        for (int32_t i = 0; i < k_used; ++i) {
            for (int32_t j = 0; j < k_used; ++j) T_small[(size_t)i * (size_t)k_used + (size_t)j] = T[(size_t)i * (size_t)kmax + (size_t)j];
        }
        rc = aim_dsyev(k_used, T_small, eval_small, U_small);
        if (rc == AIM_OK) {
            memset(candidate, 0, (size_t)n * sizeof(double));
            for (int32_t j = 0; j < k_used; ++j) {
                const double weight = U_small[(size_t)j * (size_t)k_used];
                const double *qj = Q + (size_t)j * (size_t)n;
                for (int32_t i = 0; i < n; ++i) candidate[i] += weight * qj[i];
            }
            if (project) rc = project(user, n, candidate);
            double cnorm = 0.0;
            if (rc == AIM_OK) rc = aim_dnrm2(n, candidate, &cnorm);
            if (rc == AIM_OK && (!(cnorm > 1e-14) || !isfinite(cnorm))) rc = AIM_ERR_PRECISION;
            if (rc == AIM_OK) rc = aim_dscal(n, 1.0 / cnorm, candidate);
            if (rc == AIM_OK) rc = hvp(user, n, candidate, Hq);
            if (rc == AIM_OK && project) rc = project(user, n, Hq);
            double rayleigh = 0.0;
            if (rc == AIM_OK) rc = aim_ddot(n, candidate, Hq, &rayleigh);
            if (rc == AIM_OK && rayleigh < best_curvature) {
                best_curvature = rayleigh;
                memcpy(best_mode, candidate, (size_t)n * sizeof(double));
            }
        }
        free(T_small); free(U_small); free(eval_small);
    }
    if (rc == AIM_OK && !zero_tangent && !isfinite(best_curvature)) rc = AIM_ERR_PRECISION;
    if (rc == AIM_OK) {
        if (!zero_tangent) {
            memcpy(mode_out, best_mode, (size_t)n * sizeof(double));
            *curvature_out = best_curvature;
            *negative_out = (best_curvature < -curvature_tol) ? 1 : 0;
            *certified_out = 0;
        }
    }
    free(Q); free(Hq); free(r); free(qprev); free(T); free(candidate); free(best_mode);
    return rc;
}

static int32_t aim_gas_rotate_mos_exp(
    int32_t n_mo, int32_t nao, const double *C_in, const double *K_skew,
    double alpha, const double *S_ao, double *C_out)
{
    size_t mm = (size_t)n_mo * (size_t)n_mo;
    double *T = (double *)malloc(mm * sizeof(double));
    double *A = (double *)malloc(mm * sizeof(double));
    double *B = (double *)malloc(mm * sizeof(double));
    double *svec = (double *)malloc((size_t)nao * sizeof(double));
    if (!T || !A || !B || !svec) {
        free(T); free(A); free(B); free(svec);
        return AIM_ERR_NOMEM;
    }

    /* Scaling & squaring of U = exp((alpha / 2^k) * K_skew) */
    double knorm = 0.0;
    for (size_t i = 0; i < mm; ++i) knorm = fmax(knorm, fabs(alpha * K_skew[i]));
    int n_sq = 0;
    double s = 1.0;
    while (knorm * s > 0.125 && n_sq < 8) { s *= 0.5; ++n_sq; }

    for (size_t i = 0; i < mm; ++i) T[i] = (alpha * s) * K_skew[i];
    memset(A, 0, mm * sizeof(double));
    for (int32_t i = 0; i < n_mo; ++i) A[(size_t)i * (size_t)n_mo + (size_t)i] = 1.0;
    memcpy(B, A, mm * sizeof(double));
    for (int term = 1; term <= 10; ++term) {
        int32_t rc = aim_dgemm(0, 0, n_mo, n_mo, n_mo, 1.0 / (double)term, T, B, 0.0, C_out);
        if (rc != AIM_OK) { free(T); free(A); free(B); free(svec); return rc; }
        memcpy(B, C_out, mm * sizeof(double));
        for (size_t i = 0; i < mm; ++i) A[i] += B[i];
    }
    for (int q = 0; q < n_sq; ++q) {
        int32_t rc = aim_dgemm(0, 0, n_mo, n_mo, n_mo, 1.0, A, A, 0.0, B);
        if (rc != AIM_OK) { free(T); free(A); free(B); free(svec); return rc; }
        memcpy(A, B, mm * sizeof(double));
    }
    int32_t rc = aim_dgemm(0, 0, n_mo, nao, n_mo, 1.0, A, C_in, 0.0, C_out);
    if (rc == AIM_OK) {
        /* 2-pass S-metric Gram-Schmidt cleanup against floating drift */
        for (int32_t i = 0; i < n_mo && rc == AIM_OK; ++i) {
            double *ci = C_out + (size_t)i * (size_t)nao;
            for (int pass = 0; pass < 2 && rc == AIM_OK; ++pass) {
                rc = aim_dgemv(0, nao, nao, 1.0, S_ao, ci, 0.0, svec);
                for (int32_t j = 0; j < i && rc == AIM_OK; ++j) {
                    const double *cj = C_out + (size_t)j * (size_t)nao;
                    double dot = 0.0;
                    rc = aim_ddot(nao, cj, svec, &dot);
                    if (rc == AIM_OK) rc = aim_daxpy(nao, -dot, cj, ci);
                }
            }
            if (rc == AIM_OK) rc = aim_dgemv(0, nao, nao, 1.0, S_ao, ci, 0.0, svec);
            double n2 = 0.0;
            if (rc == AIM_OK) rc = aim_ddot(nao, ci, svec, &n2);
            if (rc == AIM_OK && n2 > 1e-24) rc = aim_dscal(nao, 1.0 / sqrt(n2), ci);
            else if (rc == AIM_OK) rc = AIM_ERR_CONVERGE;
        }
    }

    free(T); free(A); free(B); free(svec);
    return rc;
}

/* The product tangent contains only rotations between distinct orbital spaces
 * and the normalized CI coefficient tangent. Its full Hessian action is
 * evaluated by the coupled callbacks above. */

/* a vector over the pairs of rotations, projected on the rotations that commute with the point group of the spaces */
static int32_t aim_gas_project_pairs(const aim_gas_sym *gs, int32_t m, size_t n_pair, const int32_t *pp, const int32_t *pq, double *Kbuf,
                                     double *vec)
{
    if (m < 1 || !pp || !pq || !Kbuf || !vec) return AIM_ERR_ARG;
    memset(Kbuf, 0, (size_t)m * (size_t)m * sizeof(double));
    for (size_t k = 0; k < n_pair; ++k) {
        Kbuf[(size_t)pp[k] * (size_t)m + (size_t)pq[k]] = vec[k];
        Kbuf[(size_t)pq[k] * (size_t)m + (size_t)pp[k]] = -vec[k];
    }
    const int32_t rc = aim_gas_sym_proj_apply(gs, Kbuf);
    if (rc != AIM_OK) return rc;
    for (size_t k = 0; k < n_pair; ++k) vec[k] = Kbuf[(size_t)pp[k] * (size_t)m + (size_t)pq[k]];
    return AIM_OK;
}

static void aim_gas_projection_error(aim_gasscf_solve_report *report_out, int32_t status)
{
    char detail[96];
    snprintf(detail, sizeof(detail), "GASSCF symmetry projection failed with status %d", (int)status);
    aim_error_detail_set("%s", detail);
    if (report_out) {
        report_out->status = status;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", detail);
    }
}

static int32_t aim_gas_build_shell_or_prim_copy(
    const aim_wfn *proto, int32_t n_no, const double *occ, const double *no_C,
    aim_wfn **out_wfn)
{
    aim_wfn_basis_shells sh;
    if (aim_wfn_get_basis_shells(proto, &sh) == AIM_OK && sh.n_shells > 0 && sh.n_primitives > 0) {
        int32_t *sh_n = (int32_t *)malloc((size_t)sh.n_shells * sizeof(int32_t));
        if (!sh_n) return AIM_ERR_NOMEM;
        for (int32_t s = 0; s < sh.n_shells; ++s) sh_n[s] = sh.primitive_offsets[s + 1] - sh.primitive_offsets[s];
        *out_wfn = aim_wfn_create_gto(
            proto->n_atoms, proto->atomic_Z, proto->atom_xyz,
            sh.n_shells, sh.center_index, sh.angular_momentum, sh_n,
            sh.exponents, sh.contraction_coefficients,
            sh.is_cartesian[0], sh.coefficients_are_normalized[0],
            n_no, occ, no_C);
        free(sh_n);
        return (*out_wfn != NULL) ? AIM_OK : AIM_ERR_CONVERGE;
    }

    /* Fallback: unarchived primitive AOs via raw-primitive constructor */
    int32_t nao = proto->nao;
    int32_t *ctr = (int32_t *)malloc((size_t)nao * sizeof(int32_t));
    int32_t *lxyz = (int32_t *)malloc(3u * (size_t)nao * sizeof(int32_t));
    double *exps = (double *)malloc((size_t)nao * sizeof(double));
    double *C_raw = (double *)malloc((size_t)n_no * (size_t)nao * sizeof(double));
    if (!ctr || !lxyz || !exps || !C_raw) {
        free(ctr); free(lxyz); free(exps); free(C_raw);
        return AIM_ERR_NOMEM;
    }
    for (int32_t a = 0; a < nao; ++a) {
        const aim_prim_term *t = &proto->terms[proto->ao_term_off[a]];
        if (proto->ao_term_off[a + 1] - proto->ao_term_off[a] != 1) {
            free(ctr); free(lxyz); free(exps); free(C_raw);
            return AIM_ERR_UNSUPPORTED;
        }
        int32_t best_at = 0;
        double best_d2 = 1e30;
        for (int32_t at = 0; at < proto->n_atoms; ++at) {
            double dx = t->center[0] - proto->atom_xyz[3 * at + 0];
            double dy = t->center[1] - proto->atom_xyz[3 * at + 1];
            double dz = t->center[2] - proto->atom_xyz[3 * at + 2];
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < best_d2) { best_d2 = d2; best_at = at; }
        }
        ctr[a] = best_at;
        lxyz[3 * a + 0] = t->exp_xyz[0];
        lxyz[3 * a + 1] = t->exp_xyz[1];
        lxyz[3 * a + 2] = t->exp_xyz[2];
        exps[a] = t->alpha;
        for (int32_t k = 0; k < n_no; ++k) {
            C_raw[(size_t)k * (size_t)nao + (size_t)a] = no_C[(size_t)k * (size_t)nao + (size_t)a] * t->weight;
        }
    }
    int32_t st = AIM_OK;
    *out_wfn = aim_wfn_create_raw_prims(
        proto->n_atoms, proto->atomic_Z, proto->atom_xyz, nao, ctr, NULL, lxyz, exps,
        n_no, occ, C_raw, NULL, 1, NULL, NULL, &st);
    free(ctr); free(lxyz); free(exps); free(C_raw);
    return (*out_wfn != NULL) ? AIM_OK : (st != AIM_OK ? st : AIM_ERR_CONVERGE);
}

/* The default active space takes the first n_take orbitals of a list that is ordered by a key (the highest closed orbitals by energy, the
 * virtual orbitals by their exchange with the occupied ones). A set of orbitals of equal key is a degenerate set of the molecule,
 * and a space that holds one of its members and not the other is not closed under the point group: the energy of the state in
 * it is not that of the symmetric molecule, and the optimum breaks the symmetry. The count is moved to the end of the set when
 * the room allows, and to its start when it does not (so the whole set is outside). tol is relative to the size of the keys. */
#define AIM_GAS_DEGEN_TOL 1e-5
#define AIM_GAS_CORE_ENERGY (-3.0) /* Ha: a closed orbital below this energy is a core orbital of the default space */

static int32_t aim_gas_whole_sets(const double *key, int32_t n_key, int32_t n_take, int32_t room)
{
    if (!key || n_take <= 0 || n_take >= n_key) return n_take;
#define AIM_GAS_SAME_KEY(a, b) (fabs((a) - (b)) <= AIM_GAS_DEGEN_TOL * fmax(1.0, fmax(fabs(a), fabs(b))))
    if (!AIM_GAS_SAME_KEY(key[n_take - 1], key[n_take])) return n_take;
    int32_t hi = n_take;
    while (hi < n_key && AIM_GAS_SAME_KEY(key[hi - 1], key[hi])) ++hi;
    if (hi - n_take <= room) return hi;
    int32_t lo = n_take - 1;
    while (lo > 0 && AIM_GAS_SAME_KEY(key[lo - 1], key[lo])) --lo;
#undef AIM_GAS_SAME_KEY
    return lo;
}

static aim_wfn *aim_gasscf_run_impl(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_spec *spec_opt,
    aim_gasscf_solve_report *report_out)
{
    if (!seed_wfn || seed_wfn->n_atoms <= 0 || seed_wfn->nao <= 0 ||
        !seed_wfn->no_C || !seed_wfn->no_occ || seed_wfn->wfx_is_spinor ||
        seed_wfn->mo_C_im || seed_wfn->n_edf) {
        return NULL;
    }
    if (spec_opt && (spec_opt->multiplicity < 0 || spec_opt->n_gas < 0 ||
                     spec_opt->n_gas > AIM_GASSCF_MAX_SPACES)) {
        return NULL;
    }
    if (report_out) memset(report_out, 0, sizeof(*report_out));

    aim_wfn *owned_seed = NULL;
    const aim_wfn *rw = NULL;
    if (aim_rsp_recontract_wfx_basis_ext(seed_wfn, 1, &owned_seed, &rw) != AIM_OK) return NULL;

    int32_t nat = rw->n_atoms, nao = rw->nao;
    int32_t n_elec = (int32_t)llround(rw->nelec);
    if (n_elec < 1 || fabs(rw->nelec - (double)n_elec) > 1e-3 || nao > AIM_MAX_SQUARE) {
        aim_wfn_destroy(owned_seed);
        return NULL;
    }

    int32_t mult = (spec_opt && spec_opt->multiplicity >= 1) ? spec_opt->multiplicity : 0;
    if (mult == 0) {
        if (rw->has_spin_1rdm) mult = rw->spin_two_S + 1;
        else {
            int32_t n_somo = 0;
            for (int32_t i = 0; i < rw->n_no; ++i) {
                if (fabs(rw->no_occ[i] - 1.0) <= 0.35) ++n_somo;
            }
            if (n_somo > 0 && ((n_elec - n_somo) & 1) == 0) mult = n_somo + 1;
            else mult = (n_elec & 1) ? 2 : 1;
        }
    }
    int32_t two_spin_S = mult - 1;
    if (two_spin_S < 0 || two_spin_S > n_elec || ((n_elec - two_spin_S) & 1) != 0) {
        aim_wfn_destroy(owned_seed);
        return NULL;
    }

    double v_nn = 0.0;
    for (int32_t a = 0; a < nat; ++a) {
        for (int32_t b = a + 1; b < nat; ++b) {
            double dx = rw->atom_xyz[3 * a + 0] - rw->atom_xyz[3 * b + 0];
            double dy = rw->atom_xyz[3 * a + 1] - rw->atom_xyz[3 * b + 1];
            double dz = rw->atom_xyz[3 * a + 2] - rw->atom_xyz[3 * b + 2];
            double r = sqrt(dx * dx + dy * dy + dz * dz);
            if (!(r > 0.0)) { aim_wfn_destroy(owned_seed); return NULL; }
            v_nn += rw->atomic_Z[a] * rw->atomic_Z[b] / r;
        }
    }

    size_t nn = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *Vn = (double *)calloc(nn, sizeof(double));
    double *h_ao = (double *)calloc(nn, sizeof(double));
    double *s_ev = (double *)malloc((size_t)nao * sizeof(double));
    double *s_U = (double *)malloc(nn * sizeof(double));
    double *C_seed = (double *)calloc(nn, sizeof(double));
    double *svec = (double *)malloc((size_t)nao * sizeof(double));
    aim_ints *ints = (n_elec >= 2) ? aim_ints_create(rw) : NULL;
    if (!S || !T || !Vn || !h_ao || !s_ev || !s_U || !C_seed || !svec || (n_elec >= 2 && !ints)) {
        free(S); free(T); free(Vn); free(h_ao); free(s_ev); free(s_U); free(C_seed); free(svec);
        aim_ints_destroy(ints); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    if (aim_md_int1e(rw, S, T, Vn) != AIM_OK || aim_dsyev(nao, S, s_ev, s_U) != AIM_OK) {
        free(S); free(T); free(Vn); free(h_ao); free(s_ev); free(s_U); free(C_seed); free(svec);
        aim_ints_destroy(ints); aim_wfn_destroy(owned_seed);
        return NULL;
    }
    for (size_t u = 0; u < nn; ++u) h_ao[u] = T[u] + Vn[u];

    /* Build full m-dimensional orthonormal seed space [m * nao], row-major */
    double s_max = (s_ev[nao - 1] > 0.0) ? s_ev[nao - 1] : 1.0;
    int32_t m = 0;
    for (int32_t i = 0; i < nao; ++i) if (s_ev[i] > 1e-9 * s_max) ++m;
    int32_t n_closed_s = (n_elec - two_spin_S) / 2;
    int32_t n_somo_s = two_spin_S;
    int32_t n_occ_s = n_closed_s + n_somo_s;
    if (m < n_occ_s || m < 1) {
        free(S); free(T); free(Vn); free(h_ao); free(s_ev); free(s_U); free(C_seed); free(svec);
        aim_ints_destroy(ints); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    int32_t cur = 0;
    for (int32_t pass = 0; pass < 2 && cur < m; ++pass) {
        int32_t src_cnt = (pass == 0) ? rw->n_no : nao;
        for (int32_t r = 0; r < src_cnt && cur < m; ++r) {
            double *dst = C_seed + (size_t)cur * (size_t)nao;
            if (pass == 0) {
                memcpy(dst, rw->no_C + (size_t)r * (size_t)nao, (size_t)nao * sizeof(double));
            } else {
                if (!(s_ev[r] > 1e-9 * s_max)) continue;
                double inv_rt = 1.0 / sqrt(s_ev[r]);
                for (int32_t mu = 0; mu < nao; ++mu) dst[mu] = s_U[(size_t)mu * (size_t)nao + (size_t)r] * inv_rt;
            }
            for (int gs = 0; gs < 2; ++gs) {
                if (aim_dgemv(0, nao, nao, 1.0, S, dst, 0.0, svec) != AIM_OK) break;
                for (int32_t j = 0; j < cur; ++j) {
                    const double *cj = C_seed + (size_t)j * (size_t)nao;
                    double dot = 0.0;
                    aim_ddot(nao, cj, svec, &dot);
                    aim_daxpy(nao, -dot, cj, dst);
                }
            }
            double n2 = 0.0;
            if (aim_dgemv(0, nao, nao, 1.0, S, dst, 0.0, svec) == AIM_OK) aim_ddot(nao, dst, svec, &n2);
            if (n2 > 1e-10) {
                aim_dscal(nao, 1.0 / sqrt(n2), dst);
                ++cur;
            }
        }
    }
    if (cur != m) {
        free(S); free(T); free(Vn); free(h_ao); free(s_ev); free(s_U); free(C_seed); free(svec);
        aim_ints_destroy(ints); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    /* the point group of the integrals: the Fock passes below build one shell quartet per orbit of it when their densities
     * are invariant (aim_gasscf_sym.c); sym.mode report and off build as always */
    aim_gas_sym *gs = aim_gas_sym_create(ctx, rw, ints, S, h_ao);

    /* Evaluate seed SCF energy and canonicalize closed + IVO virtual orbitals */
    double closed_key[AIM_GASSCF_MAX_ACT_ORBITALS + 2], virt_key[AIM_GASSCF_MAX_ACT_ORBITALS + 2];
    int32_t n_closed_key = 0, n_virt_key = 0;
    /* the closed orbitals of the core (below AIM_GAS_CORE_ENERGY) are not taken into the default active space, and the correlating
     * virtuals of the default space are ranked by their exchange with the valence orbitals: with the core among the occupied
     * ones the first of them is the orbital that correlates the 1s shell (the exchange with the shell it is near is the
     * largest), which puts the polarization of the core into the contact density that the valence correlation should give.
     * An explicit space is not changed. */
    const int explicit_space = (spec_opt && spec_opt->n_gas > 0);
    int32_t n_core = 0;
    double e_seed = v_nn;
    double *D_a = (double *)calloc(nn, sizeof(double));
    double *D_b = (double *)calloc(nn, sizeof(double));
    double *J_s = (double *)calloc(2u * nn, sizeof(double));
    double *K_s = (double *)calloc(2u * nn, sizeof(double));
    double *F_avg = (double *)calloc(nn, sizeof(double));
    if (D_a && D_b && J_s && K_s && F_avg) {
        if (n_occ_s > 0) aim_dgemm(1, 0, nao, nao, n_occ_s, 1.0, C_seed, C_seed, 0.0, D_a);
        if (n_closed_s > 0) aim_dgemm(1, 0, nao, nao, n_closed_s, 1.0, C_seed, C_seed, 0.0, D_b);
        double *Da_pair = (double *)malloc(2u * nn * sizeof(double));
        if (Da_pair) {
            memcpy(Da_pair, D_a, nn * sizeof(double));
            memcpy(Da_pair + nn, D_b, nn * sizeof(double));
            if (ints) aim_gas_sym_jk(gs, ctx, ints, AIM_GAS_PASS_FOCK, 2, Da_pair, J_s, K_s);
            free(Da_pair);
        }
        for (size_t u = 0; u < nn; ++u) {
            double fa = h_ao[u] + J_s[u] + J_s[nn + u] - K_s[u];
            double fb = h_ao[u] + J_s[u] + J_s[nn + u] - K_s[nn + u];
            e_seed += 0.5 * (D_a[u] * (h_ao[u] + fa) + D_b[u] * (h_ao[u] + fb));
            F_avg[u] = 0.5 * (fa + fb);
        }
        /* Semicanonicalize closed MOs by ascending energy so frontier MOs lie adjacent to SOMO */
        if (n_closed_s > 1) {
            size_t nc = (size_t)n_closed_s;
            double *tmp = (double *)malloc(nc * (size_t)nao * sizeof(double));
            double *fsub = (double *)malloc(nc * nc * sizeof(double));
            double *fev = (double *)malloc(nc * sizeof(double));
            double *fU = (double *)malloc(nc * nc * sizeof(double));
            double *cnew = (double *)malloc(nc * (size_t)nao * sizeof(double));
            if (tmp && fsub && fev && fU && cnew) {
                if (aim_dgemm(0, 0, n_closed_s, nao, nao, 1.0, C_seed, F_avg, 0.0, tmp) == AIM_OK &&
                    aim_dgemm(0, 1, n_closed_s, n_closed_s, nao, 1.0, tmp, C_seed, 0.0, fsub) == AIM_OK &&
                    aim_dsyev(n_closed_s, fsub, fev, fU) == AIM_OK &&
                    aim_dgemm(1, 0, n_closed_s, nao, n_closed_s, 1.0, fU, C_seed, 0.0, cnew) == AIM_OK) {
                    memcpy(C_seed, cnew, nc * (size_t)nao * sizeof(double));
                    if (!explicit_space) {
                        while (n_core < n_closed_s - 1 && fev[n_core] < AIM_GAS_CORE_ENERGY) ++n_core;
                    }
                    /* the energies from the HOMO down, for the default space not to cut a degenerate set */
                    for (int32_t t = 0; t < n_closed_s && t < AIM_GASSCF_MAX_ACT_ORBITALS + 2; ++t) closed_key[n_closed_key++] = fev[n_closed_s - 1 - t];
                }
            }
            free(tmp); free(fsub); free(fev); free(fU); free(cnew);
        }
        /* Rank correlating virtuals by descending K[D_occ] exchange coupling (IVO localized virtuals) */
        int32_t n_virt = m - n_occ_s;
        if (n_virt > 1 && ints) {
            size_t nv = (size_t)n_virt;
            double *Kv = (double *)calloc(nn, sizeof(double));
            double *tmp = (double *)malloc(nv * (size_t)nao * sizeof(double));
            double *ksub = (double *)malloc(nv * nv * sizeof(double));
            double *kev = (double *)malloc(nv * sizeof(double));
            double *kU = (double *)malloc(nv * nv * sizeof(double));
            double *cnew = (double *)malloc(nv * (size_t)nao * sizeof(double));
            double *D_val = NULL;
            const double *D_ivo = D_a;
            if (n_core > 0) {
                D_val = (double *)malloc(nn * sizeof(double));
                if (D_val) {
                    memcpy(D_val, D_a, nn * sizeof(double));
                    if (aim_dgemm(1, 0, nao, nao, n_core, -1.0, C_seed, C_seed, 1.0, D_val) == AIM_OK) D_ivo = D_val;
                }
            }
            if (Kv && tmp && ksub && kev && kU && cnew) {
                const double *C_virt = C_seed + (size_t)n_occ_s * (size_t)nao;
                if (aim_gas_sym_jk(gs, ctx, ints, AIM_GAS_PASS_FOCK, 1, D_ivo, NULL, Kv) == AIM_OK &&
                    aim_dgemm(0, 0, n_virt, nao, nao, 1.0, C_virt, Kv, 0.0, tmp) == AIM_OK &&
                    aim_dgemm(0, 1, n_virt, n_virt, nao, 1.0, tmp, C_virt, 0.0, ksub) == AIM_OK) {
                    /* Negate so aim_dsyev ascending order places highest-exchange correlating virtuals first */
                    for (size_t u = 0; u < nv * nv; ++u) ksub[u] = -ksub[u];
                    if (aim_dsyev(n_virt, ksub, kev, kU) == AIM_OK &&
                        aim_dgemm(1, 0, n_virt, nao, n_virt, 1.0, kU, C_virt, 0.0, cnew) == AIM_OK) {
                        for (int32_t t = 0; t < n_virt && t < AIM_GASSCF_MAX_ACT_ORBITALS + 2; ++t) virt_key[n_virt_key++] = -kev[t];
                        memcpy(C_seed + (size_t)n_occ_s * (size_t)nao, cnew, nv * (size_t)nao * sizeof(double));
                    }
                }
            }
            free(Kv); free(tmp); free(ksub); free(kev); free(kU); free(cnew); free(D_val);
        }
    }
    free(D_a); free(D_b); free(J_s); free(K_s); free(F_avg);
    free(T); free(Vn); free(s_ev); free(s_U); free(svec);

    /* Configure GAS specification */
    int32_t n_inact = 0, n_gas = 0, n_act = 0, n_act_e = 0;
    int32_t gas_norb[AIM_GASSCF_MAX_SPACES] = {0};
    int32_t cum_min[AIM_GASSCF_MAX_SPACES] = {0};
    int32_t cum_max[AIM_GASSCF_MAX_SPACES] = {0};
    int32_t max_iter = (spec_opt && spec_opt->max_iterations > 0) ? spec_opt->max_iterations : 200;
    double grad_tol = (spec_opt && spec_opt->grad_tol > 0.0) ? spec_opt->grad_tol : 1e-5;

    if (spec_opt && spec_opt->n_gas > 0) {
        n_gas = spec_opt->n_gas;
        for (int32_t g = 0; g < n_gas; ++g) {
            if (spec_opt->gas_norb[g] < 1 || spec_opt->cum_min[g] < 0 ||
                spec_opt->cum_max[g] < spec_opt->cum_min[g]) {
                free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
                return NULL;
            }
            gas_norb[g] = spec_opt->gas_norb[g];
            cum_min[g] = spec_opt->cum_min[g];
            cum_max[g] = spec_opt->cum_max[g];
            n_act += gas_norb[g];
        }
        if (cum_min[n_gas - 1] != cum_max[n_gas - 1]) {
            free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
            return NULL;
        }
        n_act_e = cum_min[n_gas - 1];
        if (spec_opt->n_inactive >= 0) n_inact = spec_opt->n_inactive;
        else {
            if (n_elec < n_act_e || ((n_elec - n_act_e) & 1) != 0) {
                free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
                return NULL;
            }
            n_inact = (n_elec - n_act_e) / 2;
        }
    } else {
        int32_t n_virt = m - n_occ_s;
        if (n_elec == 1) {
            n_inact = 0;
            n_gas = 1;
            gas_norb[0] = (m < 4) ? m : 4;
            cum_min[0] = cum_max[0] = 1;
            n_act = gas_norb[0];
            n_act_e = 1;
        } else if (n_somo_s > 0) {
            int32_t m1 = (n_closed_s - n_core < 4) ? n_closed_s - n_core : 4;
            int32_t m2 = (n_somo_s < 4) ? n_somo_s : 4;
            int32_t m3 = (n_virt < 4) ? n_virt : 4;
            /* the spaces are closed under the point group of the molecule: a degenerate set is in a space whole or not at all */
            m1 = aim_gas_whole_sets(closed_key, n_closed_key, m1, AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2 - m3);
            int32_t rem = AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2;
            if (m3 > rem) m3 = rem;
            m3 = aim_gas_whole_sets(virt_key, n_virt_key, m3, rem - m3);
            n_inact = n_closed_s - m1;
            n_act_e = 2 * m1 + n_somo_s;
            if (m1 > 0 && m3 > 0) {
                n_gas = 3;
                gas_norb[0] = m1; cum_min[0] = (2 * m1 >= 2) ? (2 * m1 - 2) : 0; cum_max[0] = 2 * m1;
                gas_norb[1] = m2; cum_min[1] = (n_act_e >= 2) ? (n_act_e - 2) : 0; cum_max[1] = n_act_e;
                gas_norb[2] = m3; cum_min[2] = n_act_e; cum_max[2] = n_act_e;
            } else if (m3 > 0) {
                n_gas = 2;
                gas_norb[0] = m2; cum_min[0] = (n_act_e >= 1) ? (n_act_e - 1) : 0; cum_max[0] = n_act_e;
                gas_norb[1] = m3; cum_min[1] = n_act_e; cum_max[1] = n_act_e;
            } else {
                n_gas = 1;
                gas_norb[0] = m1 + m2; cum_min[0] = n_act_e; cum_max[0] = n_act_e;
            }
            n_act = m1 + m2 + m3;
        } else {
            int32_t m1 = (n_closed_s - n_core < 3) ? n_closed_s - n_core : 3;
            int32_t m2 = (n_virt < 3) ? n_virt : 3;
            m1 = aim_gas_whole_sets(closed_key, n_closed_key, m1, AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2);
            m2 = aim_gas_whole_sets(virt_key, n_virt_key, m2, AIM_GASSCF_MAX_ACT_ORBITALS - m1 - m2);
            n_inact = n_closed_s - m1;
            n_act_e = 2 * m1;
            if (m2 > 0) {
                n_gas = 2;
                gas_norb[0] = m1; cum_min[0] = (2 * m1 >= 2) ? (2 * m1 - 2) : 0; cum_max[0] = 2 * m1;
                gas_norb[1] = m2; cum_min[1] = n_act_e; cum_max[1] = n_act_e;
            } else {
                n_gas = 1;
                gas_norb[0] = m1; cum_min[0] = n_act_e; cum_max[0] = n_act_e;
            }
            n_act = m1 + m2;
        }
    }

    int32_t n_act_a = (n_act_e + two_spin_S) / 2;
    int32_t n_act_b = (n_act_e - two_spin_S) / 2;
    if (n_act < 1 || n_act > AIM_GASSCF_MAX_ACT_ORBITALS ||
        n_inact < 0 || n_inact + n_act > m ||
        2 * n_inact + n_act_e != n_elec ||
        n_act_a + n_act_b != n_act_e || n_act_a < 0 || n_act_b < 0 ||
        n_act_a > n_act || n_act_b > n_act) {
        free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    uint32_t *det_a = NULL, *det_b = NULL;
    int32_t n_det = 0;
    if (aim_gas_enumerate_dets(n_act, n_gas, gas_norb, cum_min, cum_max, n_act_a, n_act_b,
                               AIM_GAS_MAX_DETS, &det_a, &det_b, &n_det) != AIM_OK) {
        free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
        return NULL;
    }
    aim_gas_ci_topo tp;
    if (aim_gas_build_ci_topo(n_act, n_det, det_a, det_b, two_spin_S, n_act_b, &tp) != AIM_OK) {
        free(det_a); free(det_b); free(S); free(h_ao); free(C_seed);
        aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
        return NULL;
    }
    const aim_gasscf_state *seed_gasscf = rw->gasscf_state;
    int reuse_seed_ci = seed_gasscf && seed_gasscf->nao == nao && seed_gasscf->n_mo == m &&
        seed_gasscf->n_inact == n_inact && seed_gasscf->n_act == n_act &&
        seed_gasscf->n_gas == n_gas && seed_gasscf->n_det == n_det &&
        seed_gasscf->two_spin_S == two_spin_S && seed_gasscf->C_mo && seed_gasscf->ci_c0 &&
        seed_gasscf->det_a && seed_gasscf->det_b &&
        memcmp(seed_gasscf->gas_norb, gas_norb, sizeof(gas_norb)) == 0 &&
        memcmp(seed_gasscf->cum_min, cum_min, sizeof(cum_min)) == 0 &&
        memcmp(seed_gasscf->cum_max, cum_max, sizeof(cum_max)) == 0 &&
        memcmp(seed_gasscf->det_a, det_a, (size_t)n_det * sizeof(uint32_t)) == 0 &&
        memcmp(seed_gasscf->det_b, det_b, (size_t)n_det * sizeof(uint32_t)) == 0;

    /* Label GAS shell ID for each MO 0..m-1 (-1 inactive, 0..n_gas-1 GAS, n_gas secondary) */
    int32_t *orb_space = (int32_t *)malloc((size_t)m * sizeof(int32_t));
    for (int32_t p = 0; p < n_inact; ++p) orb_space[p] = -1;
    int32_t ap_cur = n_inact;
    for (int32_t g = 0; g < n_gas; ++g) {
        for (int32_t k = 0; k < gas_norb[g]; ++k) orb_space[ap_cur++] = g;
    }
    for (; ap_cur < m; ++ap_cur) orb_space[ap_cur] = n_gas;

    size_t mm = (size_t)m * (size_t)m;
    size_t na = (size_t)n_act;
    size_t n_ap = (na * (na + 1u)) / 2u;
    double *C_mo = (double *)malloc((size_t)m * (size_t)nao * sizeof(double));
    double *C_try = (double *)malloc((size_t)m * (size_t)nao * sizeof(double));
    double *F_in = (double *)calloc(nn, sizeof(double));
    double *F_ac = (double *)calloc(nn, sizeof(double));
    double *h_eff = (double *)calloc(na * na, sizeof(double));
    double *eri_act = (double *)calloc(na * na * na * na, sizeof(double));
    double *J_ap = (double *)calloc((n_ap > 0 ? n_ap : 1u) * nn, sizeof(double));
    double *c0 = (double *)calloc((size_t)n_det, sizeof(double));
    double *c0_try = (double *)calloc((size_t)n_det, sizeof(double));
    double *gamma1 = (double *)calloc(na * na, sizeof(double));
    double *gspin = (double *)calloc(na * na, sizeof(double));
    double *gamma2 = (double *)calloc(na * na * na * na, sizeof(double));
    double *F_tot = (double *)calloc(mm, sizeof(double));
    double *F_gen = (double *)calloc(mm, sizeof(double));
    double *K_step = (double *)calloc(mm, sizeof(double));
    if (!orb_space || !C_mo || !C_try || !F_in || !F_ac || !h_eff || !eri_act || !J_ap ||
        !c0 || !c0_try || !gamma1 || !gspin || !gamma2 || !F_tot || !F_gen || !K_step) {
        free(orb_space); free(C_mo); free(C_try); free(F_in); free(F_ac); free(h_eff); free(eri_act);
        free(J_ap); free(c0); free(c0_try); free(gamma1); free(gspin); free(gamma2);
        free(F_tot); free(F_gen); free(K_step);
        aim_gas_ci_topo_free(&tp); free(det_a); free(det_b);
        free(S); free(h_ao); free(C_seed); aim_ints_destroy(ints); aim_gas_sym_destroy(gs); aim_wfn_destroy(owned_seed);
        return NULL;
    }

    memcpy(C_mo, reuse_seed_ci ? seed_gasscf->C_mo : C_seed,
           (size_t)m * (size_t)nao * sizeof(double));
    if (reuse_seed_ci) memcpy(c0, seed_gasscf->ci_c0, (size_t)n_det * sizeof(double));
    free(C_seed);
    /* the orbitals of each space adapted to the irreps of the Abelian subgroup that the spaces are closed under, and labelled */
    (void)aim_gas_sym_adapt(gs, S, m, n_inact, n_act, orb_space, C_mo);
    if (reuse_seed_ci) {
        double change_max = 0.0, seed_max = 0.0;
        for (size_t i = 0; i < (size_t)m * (size_t)nao; ++i) {
            change_max = fmax(change_max, fabs(C_mo[i] - seed_gasscf->C_mo[i]));
            seed_max = fmax(seed_max, fabs(seed_gasscf->C_mo[i]));
        }
        if (change_max > 1e-12 * fmax(seed_max, 1e-12)) {
            reuse_seed_ci = 0;
            memset(c0, 0, (size_t)n_det * sizeof(double));
        }
    }
    /* used by tests/test_gasscf_sym.c; referenced so that the single-file copy, where they are static, does not warn */
    (void)aim_gasscf_ci_ground_full;
    (void)aim_gasscf_ci_probe;
    /* Keep the private Newton primitives warning-free in modular and hosted subset builds while dispatch is integrated. */
    (void)aim_gas_ci_tangent_hessian_apply;
    (void)aim_gas_ci_integral_derivative_apply;
    (void)aim_gas_ci_mixed_orbital_gradient;
    (void)aim_gas_orbital_directional_derivatives;
    /* the CI by irrep: with the orbitals labelled, the determinants of one irrep per solve */
    aim_gas_blk *blk = NULL;
    if (aim_gas_sym_n_irrep(gs) > 1 && n_act <= AIM_GASSCF_MAX_ACT_ORBITALS) {
        int32_t lab[AIM_GASSCF_MAX_ACT_ORBITALS];
        for (int32_t t = 0; t < n_act; ++t) lab[t] = aim_gas_sym_label(gs, n_inact + t);
        blk = aim_gas_blk_build(n_act, n_det, det_a, det_b, lab, aim_gas_sym_n_irrep(gs), two_spin_S, n_act_b);
    }
    if (reuse_seed_ci && blk) {
        int32_t seed_sector = -1;
        if (seed_gasscf->sym.ci_blocked) {
            for (int32_t s = 0; s < blk->n_sec; ++s) {
                if (blk->sec[s].irrep == seed_gasscf->sym.ci_irrep) seed_sector = s;
            }
        }
        if (seed_sector >= 0) {
            blk->cur = seed_sector;
            aim_gas_blk_gather(&blk->sec[seed_sector], n_det, c0);
        } else {
            blk->off = 1;
        }
    }
    for (int32_t t = 0; t < n_act && t < n_act_e; ++t) {
        /* Safe initial diagonal gamma1 weights for F_act before first CI */
        gamma1[(size_t)t * na + (size_t)t] = (t * 2 + 2 <= n_act_e) ? 2.0 : ((double)(n_act_e - 2 * t) > 0 ? 1.0 : 0.0);
    }

    double ms = 0.5 * (double)two_spin_S;
    double s2_target = ms * (ms + 1.0);
    double spin_shift = (two_spin_S >= 0) ? AIM_GAS_SPIN_PENALTY : 0.0;
    double e_in_vnn = v_nn, e_act = 0.0, e_tot = 0.0, s2_val = s2_target, g_max = 0.0, orbital_g_max = 0.0;
    int converged = 0, macro_it = 0;

    int32_t rc = aim_gas_eval_ao_and_eri(ctx, ints, gs, nao, m, n_inact, n_act, C_mo,
                                         h_ao, v_nn, gamma1, F_in, F_ac, h_eff, eri_act,
                                         J_ap, &e_in_vnn);
    if (rc == AIM_OK && reuse_seed_ci) {
        double ci_residual = 0.0;
        rc = aim_gas_ci_expectation(&tp, det_a, det_b, h_eff, eri_act, spin_shift, s2_target,
                                    c0, &e_act, &s2_val, &ci_residual);
    } else if (rc == AIM_OK) {
        rc = aim_gas_blk_solve(blk, &tp, det_a, det_b, h_eff, eri_act,
                               spin_shift, s2_target, c0, &e_act, &s2_val);
    }
    if (rc == AIM_OK) {
        aim_gas_blk_rdms(blk, &tp, det_a, det_b, c0, gamma1, gspin, gamma2);
        rc = aim_gas_eval_ao_and_eri(ctx, ints, gs, nao, m, n_inact, n_act, C_mo,
                                     h_ao, v_nn, gamma1, F_in, F_ac, h_eff, eri_act,
                                     J_ap, &e_in_vnn);
        e_tot = e_in_vnn + e_act;
    }

    /* The rotations of the macro-iteration. The state is of one irrep of A (a state whose C1 vector is a combination of degenerate
     * members, a tie of the CI, is not: the restriction ends there), so its density is invariant under A and the orbital gradient
     * between orbitals of different irreps is zero. Those pairs are left out of the step, and the orbitals keep their irreps to
     * rounding for the whole run: the symmetry-breaking rotations that rounding noise puts into the C1 step, which the macro-iteration
     * amplifies by a factor of ten per step, are not taken. What is left out is measured at every step, and the restriction is dropped
     * if it is not zero. */
    int32_t *lab_all = NULL;
    int rot_sym = 0, rot_dropped = 0;
    int32_t rot_iters = 0;
    int64_t rot_pairs = 0;
    double rot_forb_max = 0.0;
    if (aim_gas_sym_n_irrep(gs) > 1) {
        lab_all = (int32_t *)malloc((size_t)m * sizeof(int32_t));
        if (lab_all) {
            for (int32_t p = 0; p < m; ++p) lab_all[p] = aim_gas_sym_label(gs, p);
            rot_sym = 1;
        }
    }
    /* the rotations of the macro-iteration: the pairs of orbitals of different spaces, in a fixed order */
    size_t n_pair = 0;
    for (int32_t p = 0; p < m; ++p) {
        for (int32_t q = p + 1; q < m; ++q) {
            if (orb_space[p] != orb_space[q]) ++n_pair;
        }
    }
    const size_t n_pair_alloc = n_pair > 0 ? n_pair : 1u;
    int32_t *pair_p = (int32_t *)malloc(n_pair_alloc * sizeof(int32_t));
    int32_t *pair_q = (int32_t *)malloc(n_pair_alloc * sizeof(int32_t));
    if (n_pair > (size_t)INT32_MAX || n_pair + (size_t)n_det > (size_t)INT32_MAX) rc = AIM_ERR_RANGE;
    const int32_t n_var = (rc == AIM_OK) ? (int32_t)(n_pair + (size_t)n_det) : 0;
    double *gradient = (double *)calloc((size_t)(n_var > 0 ? n_var : 1), sizeof(double));
    double *step = (double *)calloc((size_t)(n_var > 0 ? n_var : 1), sizeof(double));
    double *curvature_mode = (double *)calloc((size_t)(n_var > 0 ? n_var : 1), sizeof(double));
    double *curvature_hv = (double *)calloc((size_t)(n_var > 0 ? n_var : 1), sizeof(double));
    double *orb_gradient_raw = (double *)calloc(n_pair_alloc, sizeof(double));
    double *K_dot = (double *)calloc(mm, sizeof(double));
    double *dh_eff_dot = (double *)calloc(na * na, sizeof(double));
    double *deri_act_dot = (double *)calloc(na * na * na * na, sizeof(double));
    double *dF_gen = (double *)calloc(mm, sizeof(double));
    double *ci_gradient = (double *)calloc((size_t)n_det, sizeof(double));
    double *ci_integral_work = (double *)calloc((size_t)n_det, sizeof(double));
    double *mixed_orbital_work = (double *)calloc(n_pair_alloc, sizeof(double));
    unsigned char *ci_allowed = (unsigned char *)calloc((size_t)n_det, sizeof(unsigned char));
    double *gamma1_try = (double *)calloc(na * na, sizeof(double));
    double *gspin_try = (double *)calloc(na * na, sizeof(double));
    double *gamma2_try = (double *)calloc(na * na * na * na, sizeof(double));
    double *F_in_try = (double *)calloc(nn, sizeof(double));
    double *F_ac_try = (double *)calloc(nn, sizeof(double));
    double *h_eff_try = (double *)calloc(na * na, sizeof(double));
    double *eri_try = (double *)calloc(na * na * na * na, sizeof(double));
    double *J_ap_try = (double *)calloc((n_ap > 0 ? n_ap : 1u) * nn, sizeof(double));
    if (!pair_p || !pair_q || !gradient || !step || !curvature_mode || !curvature_hv || !orb_gradient_raw || !K_dot || !dh_eff_dot || !deri_act_dot ||
        !dF_gen || !ci_gradient || !ci_integral_work || !mixed_orbital_work || !ci_allowed ||
        !gamma1_try || !gspin_try || !gamma2_try || !F_in_try || !F_ac_try || !h_eff_try ||
        !eri_try || !J_ap_try) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        size_t kk = 0;
        for (int32_t p = 0; p < m; ++p) {
            for (int32_t q = p + 1; q < m; ++q) {
                if (orb_space[p] == orb_space[q]) continue;
                pair_p[kk] = p; pair_q[kk] = q; ++kk;
            }
        }
    }
    if (rc == AIM_OK && blk && !aim_gas_blk_is_off(blk) && blk->cur >= 0) {
        const aim_gas_sector *sc = &blk->sec[blk->cur];
        for (int32_t k = 0; k < sc->n; ++k) ci_allowed[sc->idx[k]] = 1u;
    } else if (ci_allowed) {
        memset(ci_allowed, 1, (size_t)n_det * sizeof(unsigned char));
    }
    /* The group Reynolds projector is checked against each current ensemble density before use. */
    int proj_dropped = 0;
    int32_t proj_ops = 0, proj_iters = 0, proj_skipped = 0;
    double proj_defect = 0.0;
    double trust_radius = 0.25;
    aim_gas_coupled_hvp_work hwork;
    memset(&hwork, 0, sizeof(hwork));
    hwork.ctx = ctx; hwork.ints = ints; hwork.sym = gs;
    hwork.nao = nao; hwork.n_mo = m; hwork.n_inact = n_inact; hwork.n_act = n_act;
    hwork.n_ci = n_det; hwork.n_pair = n_pair; hwork.pair_p = pair_p; hwork.pair_q = pair_q;
    hwork.orb_labels = lab_all; hwork.C_mo = C_mo; hwork.F_inact_ao = F_in; hwork.F_act_ao = F_ac;
    hwork.h_eff = h_eff; hwork.eri_act = eri_act; hwork.gamma1_act = gamma1; hwork.gamma2_act = gamma2;
    hwork.F_gen_mo = F_gen;
    hwork.J_ap = J_ap; hwork.ci_root = c0; hwork.det_a = det_a; hwork.det_b = det_b; hwork.topo = &tp;
    hwork.spin_shift = spin_shift; hwork.s2_target = s2_target; hwork.K_mo = K_dot;
    hwork.dh_eff = dh_eff_dot; hwork.deri_act = deri_act_dot; hwork.dF_gen = dF_gen;
    hwork.ci_gradient = ci_gradient;
    hwork.ci_integral_work = ci_integral_work; hwork.mixed_orbital_work = mixed_orbital_work;
    hwork.ci_allowed = ci_allowed;

    for (macro_it = 0; rc == AIM_OK && macro_it <= max_iter; ++macro_it) {
        int negative_escape = 0;
        rc = aim_gas_build_fock_gen(nao, m, n_inact, n_act, C_mo, F_in, F_ac,
                                    gamma1, gamma2, J_ap, F_tot, F_gen);
        if (rc != AIM_OK) break;

        int restrict_now = rot_sym && !aim_gas_blk_is_off(blk);
        double g_forb = 0.0;
        int64_t n_excl = 0;
        memset(orb_gradient_raw, 0, n_pair_alloc * sizeof(double));
        for (size_t k = 0; k < n_pair; ++k) {
            const int32_t p = pair_p[k], q = pair_q[k];
            const double g_pq = 2.0 * (F_gen[(size_t)q * (size_t)m + (size_t)p] -
                                       F_gen[(size_t)p * (size_t)m + (size_t)q]);
            if (restrict_now && lab_all[p] != lab_all[q]) {
                g_forb = fmax(g_forb, fabs(g_pq));
                ++n_excl;
            } else {
                orb_gradient_raw[k] = g_pq;
            }
        }
        if (restrict_now && g_forb > AIM_GAS_ROT_TOL) {
            rot_sym = 0; rot_dropped = 1; restrict_now = 0;
            for (size_t k = 0; k < n_pair; ++k) {
                const int32_t p = pair_p[k], q = pair_q[k];
                orb_gradient_raw[k] = 2.0 * (F_gen[(size_t)q * (size_t)m + (size_t)p] -
                                             F_gen[(size_t)p * (size_t)m + (size_t)q]);
            }
        }
        if (restrict_now) {
            ++rot_iters; rot_pairs = n_excl; rot_forb_max = fmax(rot_forb_max, g_forb);
        }

        int proj_now = 0;
        if (restrict_now && !proj_dropped) {
            double dfx = 0.0;
            const int32_t nops = aim_gas_sym_proj_prepare(gs, S, m, n_inact, n_act, orb_space, C_mo, gamma1, &dfx);
            proj_defect = fmax(proj_defect, dfx);
            if (nops > 1) {
                for (size_t k = 0; k < n_pair; ++k) gradient[k] = orb_gradient_raw[k] / AIM_GAS_SQRT2;
                rc = aim_gas_project_pairs(gs, m, n_pair, pair_p, pair_q, K_step, gradient);
                if (rc != AIM_OK) { aim_gas_projection_error(report_out, rc); break; }
                double removed = 0.0;
                for (size_t k = 0; k < n_pair; ++k) removed = fmax(removed, fabs(orb_gradient_raw[k] / AIM_GAS_SQRT2 - gradient[k]));
                proj_defect = fmax(proj_defect, removed);
                if (removed > fmax(AIM_GAS_ROT_TOL, aim_gas_sym_state_tol(gs))) {
                    proj_dropped = 1;
                } else {
                    proj_now = 1; proj_ops = nops; ++proj_iters;
                    for (size_t k = 0; k < n_pair; ++k) orb_gradient_raw[k] = AIM_GAS_SQRT2 * gradient[k];
                }
            } else if (nops < 0) {
                ++proj_skipped;
            }
        }

        if (blk && !aim_gas_blk_is_off(blk) && blk->cur >= 0) {
            memset(ci_allowed, 0, (size_t)n_det * sizeof(unsigned char));
            const aim_gas_sector *sc = &blk->sec[blk->cur];
            for (int32_t k = 0; k < sc->n; ++k) ci_allowed[sc->idx[k]] = 1u;
        } else {
            memset(ci_allowed, 1, (size_t)n_det * sizeof(unsigned char));
        }
        hwork.C_mo = C_mo; hwork.F_inact_ao = F_in; hwork.F_act_ao = F_ac;
        hwork.h_eff = h_eff; hwork.eri_act = eri_act; hwork.gamma1_act = gamma1; hwork.gamma2_act = gamma2;
        hwork.F_gen_mo = F_gen; hwork.J_ap = J_ap; hwork.ci_root = c0;
        hwork.restrict_irrep = restrict_now; hwork.project_sym = proj_now;
        hwork.ci_allowed = ci_allowed;
        memset(gradient, 0, (size_t)n_var * sizeof(double));
        for (size_t k = 0; k < n_pair; ++k) gradient[k] = orb_gradient_raw[k] / AIM_GAS_SQRT2;
        memset(step, 0, (size_t)n_var * sizeof(double));
        double ci_residual = 0.0;
        rc = aim_gas_ci_tangent_hessian_apply(&tp, det_a, det_b, h_eff, eri_act, spin_shift, s2_target,
                                              c0, step + (int32_t)n_pair, ci_gradient, ci_integral_work,
                                              NULL);
        if (rc != AIM_OK) break;
        for (int32_t i = 0; i < n_det; ++i) gradient[(int32_t)n_pair + i] = ci_gradient[i];
        rc = aim_gas_coupled_project(&hwork, n_var, gradient);
        if (rc != AIM_OK) break;
        for (size_t k = 0; k < n_pair; ++k) orb_gradient_raw[k] = AIM_GAS_SQRT2 * gradient[k];
        g_max = 0.0; orbital_g_max = 0.0;
        double gradient_norm2 = 0.0, ci_gradient_norm2 = 0.0;
        for (int32_t i = 0; i < n_var; ++i) {
            g_max = fmax(g_max, fabs(gradient[i]));
            if ((size_t)i < n_pair) orbital_g_max = fmax(orbital_g_max, AIM_GAS_SQRT2 * fabs(gradient[i]));
            gradient_norm2 += gradient[i] * gradient[i];
            if ((size_t)i >= n_pair) ci_gradient_norm2 += gradient[i] * gradient[i];
        }
        double e_actual = 0.0;
        rc = aim_gas_ci_expectation(&tp, det_a, det_b, h_eff, eri_act, spin_shift, s2_target,
                                    c0, &e_actual, &s2_val, &ci_residual);
        if (rc != AIM_OK) break;
        e_act = e_actual;
        e_tot = e_in_vnn + e_act;

        if (g_max < grad_tol && sqrt(gradient_norm2) <= grad_tol &&
            sqrt(ci_gradient_norm2) <= grad_tol && ci_residual <= fmax(1e-8, 0.1 * grad_tol) &&
            fabs(s2_val - s2_target) <= 1e-8 * fmax(1.0, s2_target)) {
            /* Validate the requested ground root at fixed orbitals. The vector is not replaced by this diagnostic solve. */
            double e_ref = INFINITY, s2_ref = s2_target, ref_residual = 0.0;
            if (blk && !aim_gas_blk_is_off(blk) && blk->dense) {
                for (int32_t s = 0; s < blk->n_sec && rc == AIM_OK; ++s) {
                    const aim_gas_sector *sc = &blk->sec[s];
                    double *c_ref = (double *)calloc((size_t)sc->n, sizeof(double));
                    if (!c_ref) { rc = AIM_ERR_NOMEM; break; }
                    double e_s = 0.0, s2_s = s2_target, residual_s = 0.0;
                    rc = aim_gas_ci_solve_ground(&sc->tp, sc->da, sc->db, h_eff, eri_act,
                                                 spin_shift, s2_target, c_ref, &e_s, &s2_s);
                    if (rc == AIM_OK) rc = aim_gas_ci_expectation(&sc->tp, sc->da, sc->db, h_eff, eri_act,
                                                                  spin_shift, s2_target, c_ref,
                                                                  &e_s, &s2_s, &residual_s);
                    free(c_ref);
                    if (rc == AIM_OK && e_s < e_ref) {
                        e_ref = e_s; s2_ref = s2_s; ref_residual = residual_s;
                    }
                }
            } else if (blk && !aim_gas_blk_is_off(blk) && blk->cur >= 0) {
                const aim_gas_sector *sc = &blk->sec[blk->cur];
                double *c_ref = (double *)calloc((size_t)sc->n, sizeof(double));
                if (!c_ref) { rc = AIM_ERR_NOMEM; break; }
                rc = aim_gas_ci_solve_ground(&sc->tp, sc->da, sc->db, h_eff, eri_act,
                                             spin_shift, s2_target, c_ref, &e_ref, &s2_ref);
                if (rc == AIM_OK) rc = aim_gas_ci_expectation(&sc->tp, sc->da, sc->db, h_eff, eri_act,
                                                              spin_shift, s2_target, c_ref,
                                                              &e_ref, &s2_ref, &ref_residual);
                free(c_ref);
            } else {
                double *c_ref = (double *)calloc((size_t)n_det, sizeof(double));
                if (!c_ref) { rc = AIM_ERR_NOMEM; break; }
                rc = aim_gas_ci_solve_ground(&tp, det_a, det_b, h_eff, eri_act,
                                             spin_shift, s2_target, c_ref, &e_ref, &s2_ref);
                if (rc == AIM_OK) rc = aim_gas_ci_expectation(&tp, det_a, det_b, h_eff, eri_act,
                                                              spin_shift, s2_target, c_ref,
                                                              &e_ref, &s2_ref, &ref_residual);
                free(c_ref);
            }
            if (rc != AIM_OK) break;
            const double root_tol = fmax(1e-8, 0.01 * grad_tol);
            if (!isfinite(e_ref) || ref_residual > root_tol || e_actual > e_ref + root_tol ||
                fabs(s2_ref - s2_target) > 1e-8 * fmax(1.0, s2_target)) {
                rc = AIM_ERR_CONVERGE;
                aim_error_detail_set("GASSCF stationary CI vector is not the selected lowest root of the current Hamiltonian");
                if (report_out) {
                    report_out->status = rc;
                    snprintf(report_out->detail, sizeof(report_out->detail),
                             "GASSCF stationary CI vector is not the selected lowest root of the current Hamiltonian");
                }
                break;
            }
            double minimum_curvature = 0.0;
            int32_t has_negative_mode = 0, stability_certified = 0;
            rc = aim_gas_coupled_curvature_probe(n_var, aim_gas_coupled_hvp_apply,
                                                 aim_gas_coupled_project, &hwork,
                                                 (n_var < 64) ? n_var : 64, 1e-9,
                                                 curvature_mode, &minimum_curvature, &has_negative_mode,
                                                 &stability_certified);
            if (rc != AIM_OK) break;
            if (has_negative_mode && minimum_curvature < -1e-9) {
                negative_escape = 1;
                trust_radius = fmin(trust_radius, 0.25);
            } else if (!stability_certified) {
                rc = AIM_ERR_CONVERGE;
                aim_error_detail_set("GASSCF reached a stationary ground-root candidate, but the projected Hessian stability probe is inconclusive");
                if (report_out) {
                    report_out->status = rc;
                    snprintf(report_out->detail, sizeof(report_out->detail),
                             "GASSCF reached a stationary ground-root candidate, but the projected Hessian stability probe is inconclusive");
                }
                break;
            } else {
                converged = 1;
                break;
            }
        }
        if (macro_it >= max_iter) break;

        int accepted = 0;
        for (int attempt = 0; attempt < 10 && !accepted; ++attempt) {
            aim_newton_trust_report trust_report;
            memset(&trust_report, 0, sizeof(trust_report));
            if (negative_escape) {
                double *Hmode = curvature_hv;
                rc = aim_gas_coupled_hvp_apply(&hwork, n_var, curvature_mode, Hmode);
                double gm = 0.0, mhm = 0.0;
                if (rc == AIM_OK) rc = aim_ddot(n_var, gradient, curvature_mode, &gm);
                if (rc == AIM_OK) rc = aim_ddot(n_var, curvature_mode, Hmode, &mhm);
                if (rc != AIM_OK) break;
                const double direction_sign = (gm > 0.0) ? -1.0 : 1.0;
                for (int32_t i = 0; i < n_var; ++i) step[i] = direction_sign * trust_radius * curvature_mode[i];
                trust_report.status = AIM_OK;
                trust_report.boundary_hit = 1;
                trust_report.negative_curvature = 1;
                trust_report.step_norm = trust_radius;
                trust_report.predicted_reduction = -direction_sign * trust_radius * gm - 0.5 * trust_radius * trust_radius * mhm;
            } else {
                aim_newton_trust_options options;
                options.radius = trust_radius;
                options.gradient_tol = grad_tol;
                options.curvature_tol = 1e-12;
                options.max_iterations = (n_var < 80) ? n_var : 80;
                if (options.max_iterations < 1) options.max_iterations = 1;
                rc = aim_newton_trust_step(n_var, gradient, aim_gas_coupled_hvp_apply,
                                           aim_gas_coupled_project, &hwork, &options, step, &trust_report);
            }
            if (rc != AIM_OK) break;
            if (!negative_escape && trust_report.stationary_candidate) break;
            if (!(trust_report.predicted_reduction > 0.0) || !(trust_report.step_norm > 0.0)) {
                trust_radius *= 0.25;
                if (trust_radius < 1e-9) break;
                continue;
            }
            memset(K_step, 0, mm * sizeof(double));
            for (size_t k = 0; k < n_pair; ++k) {
                const double val = step[k] / AIM_GAS_SQRT2;
                K_step[(size_t)pair_p[k] * (size_t)m + (size_t)pair_q[k]] = val;
                K_step[(size_t)pair_q[k] * (size_t)m + (size_t)pair_p[k]] = -val;
            }
            rc = aim_gas_rotate_mos_exp(m, nao, C_mo, K_step, 1.0, S, C_try);
            if (rc != AIM_OK) break;
            double norm2 = 0.0;
            for (int32_t i = 0; i < n_det; ++i) {
                c0_try[i] = c0[i] + step[(int32_t)n_pair + i];
                norm2 += c0_try[i] * c0_try[i];
            }
            if (!(norm2 > 1e-24) || !isfinite(norm2)) {
                trust_radius *= 0.25;
                if (trust_radius < 1e-9) break;
                continue;
            }
            const double inv_norm = 1.0 / sqrt(norm2);
            for (int32_t i = 0; i < n_det; ++i) c0_try[i] *= inv_norm;
            aim_gas_ci_build_rdms(&tp, det_a, det_b, c0_try, NULL, gamma1_try, gspin_try, gamma2_try);
            double ein_try = 0.0, eact_try = 0.0, s2_try = s2_target;
            rc = aim_gas_eval_ao_and_eri(ctx, ints, gs, nao, m, n_inact, n_act, C_try,
                                         h_ao, v_nn, gamma1_try, F_in_try, F_ac_try, h_eff_try,
                                         eri_try, J_ap_try, &ein_try);
            if (rc == AIM_OK) rc = aim_gas_ci_expectation(&tp, det_a, det_b, h_eff_try, eri_try,
                                                         spin_shift, s2_target, c0_try,
                                                         &eact_try, &s2_try, NULL);
            if (rc != AIM_OK) break;
            const double e_try = ein_try + eact_try;
            const double rho = (e_tot - e_try) / trust_report.predicted_reduction;
            if (isfinite(rho) && rho > 0.1) {
                accepted = 1;
                memcpy(C_mo, C_try, (size_t)m * (size_t)nao * sizeof(double));
                memcpy(c0, c0_try, (size_t)n_det * sizeof(double));
                memcpy(gamma1, gamma1_try, na * na * sizeof(double));
                memcpy(gspin, gspin_try, na * na * sizeof(double));
                memcpy(gamma2, gamma2_try, na * na * na * na * sizeof(double));
                memcpy(F_in, F_in_try, nn * sizeof(double)); memcpy(F_ac, F_ac_try, nn * sizeof(double));
                memcpy(h_eff, h_eff_try, na * na * sizeof(double));
                memcpy(eri_act, eri_try, na * na * na * na * sizeof(double));
                memcpy(J_ap, J_ap_try, (n_ap > 0 ? n_ap : 1u) * nn * sizeof(double));
                e_in_vnn = ein_try; e_act = eact_try; e_tot = e_try; s2_val = s2_try;
                if (blk && !aim_gas_blk_is_off(blk) && blk->cur >= 0) {
                    aim_gas_blk_gather(&blk->sec[blk->cur], c0);
                }
                if (rho > 0.75 && trust_report.boundary_hit) trust_radius = fmin(1.0, 2.0 * trust_radius);
            } else {
                trust_radius *= 0.25;
                if (trust_radius < 1e-9) break;
            }
        }
        if (rc != AIM_OK || !accepted) break;
    }
    free(pair_p); free(pair_q); free(gradient); free(step); free(curvature_mode); free(curvature_hv); free(orb_gradient_raw);
    free(K_dot); free(dh_eff_dot); free(deri_act_dot); free(dF_gen); free(ci_gradient); free(ci_integral_work);
    free(mixed_orbital_work); free(ci_allowed); free(gamma1_try); free(gspin_try); free(gamma2_try);
    free(F_in_try); free(F_ac_try); free(h_eff_try); free(eri_try); free(J_ap_try);
    if (rc == AIM_OK) {
        rc = aim_gas_build_fock_gen(nao, m, n_inact, n_act, C_mo, F_in, F_ac,
                                    gamma1, gamma2, J_ap, F_tot, F_gen);
    }

    aim_gas_sym_final_check(gs, S, m, C_mo);
    if (blk) aim_gas_blk_scan(blk, h_eff, eri_act);

    /* Assemble natural orbitals in [0..n_inact+n_act-1] for the exported aim_wfn */
    aim_wfn *res = NULL;
    if (rc == AIM_OK) {
        int32_t n_occ_no = n_inact + n_act;
        double *no_occ = (double *)calloc((size_t)n_occ_no, sizeof(double));
        double *no_C = (double *)calloc((size_t)n_occ_no * (size_t)nao, sizeof(double));
        double *ev1 = (double *)calloc(na, sizeof(double));
        double *U1 = (double *)calloc(na * na, sizeof(double));
        if (!no_occ || !no_C || !ev1 || !U1) rc = AIM_ERR_NOMEM;
        if (rc == AIM_OK) {
            for (int32_t i = 0; i < n_inact; ++i) {
                no_occ[i] = 2.0;
                memcpy(no_C + (size_t)i * (size_t)nao, C_mo + (size_t)i * (size_t)nao, (size_t)nao * sizeof(double));
            }
            rc = aim_dsyev(n_act, gamma1, ev1, U1);
            if (rc == AIM_OK) {
                for (int32_t k = 0; k < n_act; ++k) {
                    int32_t src_col = n_act - 1 - k; /* descending natural occupation order */
                    double occ_k = ev1[src_col];
                    no_occ[n_inact + k] = (occ_k > 0.0) ? occ_k : 0.0;
                    double *dst = no_C + (size_t)(n_inact + k) * (size_t)nao;
                    for (int32_t u = 0; u < n_act; ++u) {
                        double c_uk = U1[(size_t)u * na + (size_t)src_col];
                        const double *cu = C_mo + (size_t)(n_inact + u) * (size_t)nao;
                        for (int32_t mu = 0; mu < nao; ++mu) dst[mu] += c_uk * cu[mu];
                    }
                }
            }
        }
        if (rc == AIM_OK) rc = aim_gas_build_shell_or_prim_copy(rw, n_occ_no, no_occ, no_C, &res);
        if (rc == AIM_OK && res) {
            if (n_elec == 1) {
                rc = aim_wfn_set_1e_exact_cumulant(res);
            } else {
                rc = aim_wfn_set_active_2rdm(res, n_inact, NULL, n_act, NULL, C_mo, gamma1, gamma2);
            }
            if (rc == AIM_OK && two_spin_S > 0) {
                double *dm_s = (double *)calloc(nn, sizeof(double));
                double *tmp_s = (double *)malloc(na * (size_t)nao * sizeof(double));
                if (!dm_s || !tmp_s) rc = AIM_ERR_NOMEM;
                else {
                    const double *C_ac = C_mo + (size_t)n_inact * (size_t)nao;
                    rc = aim_dgemm(0, 0, n_act, nao, n_act, 1.0, gspin, C_ac, 0.0, tmp_s);
                    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_act, 1.0, C_ac, tmp_s, 0.0, dm_s);
                    if (rc == AIM_OK) rc = aim_wfn_set_spin_1rdm(res, two_spin_S, s2_val, dm_s);
                }
                free(dm_s); free(tmp_s);
            }
            if (rc == AIM_OK) {
                aim_gasscf_state *st = (aim_gasscf_state *)calloc(1, sizeof(*st));
                if (!st) rc = AIM_ERR_NOMEM;
                else {
                    st->nao = nao;
                    st->n_mo = m;
                    st->n_inact = n_inact;
                    st->n_act = n_act;
                    st->n_gas = n_gas;
                    st->n_det = n_det;
                    st->two_spin_S = two_spin_S;
                    memcpy(st->gas_norb, gas_norb, sizeof(st->gas_norb));
                    memcpy(st->cum_min, cum_min, sizeof(st->cum_min));
                    memcpy(st->cum_max, cum_max, sizeof(st->cum_max));
                    st->s2_val = s2_val;
                    st->e_inact_plus_vnn = e_in_vnn;
                    st->e_act_0 = e_act;
                    st->C_mo = C_mo; C_mo = NULL;
                    st->F_inact_ao = F_in; F_in = NULL;
                    st->F_act_ao = F_ac; F_ac = NULL;
                    st->F_gen_mo = F_gen; F_gen = NULL;
                    st->h_eff_act = h_eff; h_eff = NULL;
                    st->eri_act = eri_act; eri_act = NULL;
                    st->det_a = det_a; det_a = NULL;
                    st->det_b = det_b; det_b = NULL;
                    st->ci_c0 = c0; c0 = NULL;
                    st->gamma1_act = gamma1; gamma1 = NULL;
                    st->gamma_spin_act = gspin; gspin = NULL;
                    st->gamma2_act = gamma2; gamma2 = NULL;
                    if (gs) {
                        st->sym = *aim_gas_sym_report_get(gs);
                        aim_gas_blk_fill_report(blk, n_det, seed_wfn->wfx_identity.symmetry, &st->sym);
                        st->sym.rot_restricted = rot_iters;
                        st->sym.rot_pairs = rot_pairs;
                        st->sym.rot_forbidden_max = rot_forb_max;
                        st->sym.rot_dropped = rot_dropped;
                        st->sym.rot_full_ops = proj_ops;
                        st->sym.rot_full_iters = proj_iters;
                        st->sym.rot_full_skipped = proj_skipped;
                        st->sym.rot_full_defect = proj_defect;
                    }
                    /* a symmetry-adapted GASSCF is a constrained optimization, and the result says to what */
                    aim_gas_sym_constraint_text(&st->sym, macro_it);
                    snprintf(res->gasscf_constraint, sizeof(res->gasscf_constraint), "%s", st->sym.constraint);
                    res->gasscf_state = st;
                }
            }
            if (rc != AIM_OK) { aim_wfn_destroy(res); res = NULL; }
        }
        free(no_occ); free(no_C); free(ev1); free(U1);
    }

    char not_converged[sizeof(report_out->detail)];
    not_converged[0] = '\0';
    if (res && !converged) {
        snprintf(not_converged, sizeof(not_converged),
                 "GASSCF did not converge: %d macro-iterations ended at a projected joint tangent gradient of %.3e, above the tolerance %.1e (E = %.10f Ha)",
                 (int)macro_it, g_max, grad_tol, e_tot);
        aim_error_detail_set("%s", not_converged);
    }
    if (res && report_out) {
        report_out->status = converged ? AIM_OK : AIM_ERR_CONVERGE;
        snprintf(report_out->detail, sizeof(report_out->detail), "%s", not_converged);
        report_out->converged = converged ? 1 : 0;
        report_out->iterations = macro_it;
        report_out->nao = nao;
        report_out->n_mo = m;
        report_out->n_inactive = n_inact;
        report_out->n_active_orb = n_act;
        report_out->n_active_elec = n_act_e;
        report_out->n_gas = n_gas;
        report_out->n_det = n_det;
        report_out->two_spin_S = two_spin_S;
        report_out->seed_energy_ha = e_seed;
        report_out->total_energy_ha = e_tot;
        report_out->correlation_energy_ha = e_tot - e_seed;
        report_out->s2_expectation = s2_val;
        report_out->spin_contamination = fabs(s2_val - s2_target);
        report_out->orbital_grad_max = orbital_g_max;
        if (res->gasscf_state) {
            const aim_gasscf_sym_report *q = &res->gasscf_state->sym;
            report_out->sym_constrained = q->constrained;
            snprintf(report_out->sym_group, sizeof(report_out->sym_group), "%s", q->label[0] ? q->label : "C1");
            snprintf(report_out->sym_subgroup, sizeof(report_out->sym_subgroup), "%s", q->blocks ? q->abelian : "");
            report_out->sym_ops_projected = (q->rot_full_iters > 0) ? q->rot_full_ops : 0;
            report_out->sym_ci_dim = q->ci_blocked ? q->n_det_ci : n_det;
            snprintf(report_out->sym_constraint, sizeof(report_out->sym_constraint), "%s", q->constraint);
        }
    }
    /* an unconverged state is not handed back as if it were a solution */
    const int refuse = res && !converged && !(spec_opt && spec_opt->accept_unconverged);
    if (refuse) { aim_wfn_destroy(res); res = NULL; }
    if (!res && rc != AIM_OK && report_out && report_out->status == AIM_OK) report_out->status = rc;

    free(orb_space); free(C_mo); free(C_try); free(F_in); free(F_ac); free(h_eff); free(eri_act);
    free(J_ap); free(c0); free(c0_try); free(gamma1); free(gspin); free(gamma2);
    free(F_tot); free(F_gen); free(K_step);
    aim_gas_ci_topo_free(&tp); free(det_a); free(det_b);
    aim_gas_blk_free(blk);
    free(lab_all);
    free(S); free(h_ao);
    aim_ints_destroy(ints); aim_gas_sym_destroy(gs);
    aim_wfn_destroy(owned_seed);
    return res;
}

/* a call that returns NULL before it solved anything says so in the report, which no earlier code has written */
static void aim_gasscf_not_run(aim_gasscf_solve_report *report_out, int32_t status, const char *what)
{
    aim_error_detail_set("%s", what);
    if (!report_out) return;
    report_out->status = status;
    snprintf(report_out->detail, sizeof(report_out->detail), "%s", what);
}

aim_wfn *aim_wfn_run_gasscf(
    aim_ctx *ctx,
    const aim_wfn *seed_wfn,
    const aim_gasscf_spec *spec_opt,
    aim_gasscf_solve_report *report_out)
{
    aim_error_detail_clear();
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    aim_wfn *res = aim_gasscf_run_impl(ctx, seed_wfn, spec_opt, report_out);
    if (!res && (!report_out || report_out->status == AIM_OK)) {
        aim_gasscf_not_run(report_out, AIM_ERR_UNSUPPORTED,
                           "GASSCF did not run: the seed wavefunction or the active-space specification is not supported");
    }
    return res;
}

aim_wfn *aim_wfn_gasscf_from_geometry(
    aim_ctx *ctx,
    int32_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int32_t net_charge,
    int32_t multiplicity,
    const aim_gasscf_spec *spec_opt,
    aim_gasscf_solve_report *report_out)
{
    aim_error_detail_clear();
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    double e_seed = 0.0;
    aim_wfn *seed = aim_wfn_from_geometry(ctx, n_atoms, nuclear_charges, atom_xyz, net_charge, multiplicity, &e_seed);
    if (!seed) {
        char why[sizeof(report_out->detail)];
        const char *detail = aim_last_error_detail();
        if (!detail[0]) detail = "GASSCF did not run: the Hartree-Fock seed of the geometry did not converge";
        size_t why_len = strlen(detail);
        if (why_len >= sizeof(why)) why_len = sizeof(why) - 1u;
        memcpy(why, detail, why_len);
        why[why_len] = '\0';
        aim_gasscf_not_run(report_out, AIM_ERR_CONVERGE, why);
        return NULL;
    }
    aim_gasscf_spec loc_spec;
    if (spec_opt) {
        loc_spec = *spec_opt;
        if (loc_spec.multiplicity <= 0 && multiplicity >= 1) loc_spec.multiplicity = multiplicity;
    } else {
        memset(&loc_spec, 0, sizeof(loc_spec));
        loc_spec.multiplicity = multiplicity;
    }
    aim_wfn *res = aim_wfn_run_gasscf(ctx, seed, &loc_spec, report_out);
    if (res && report_out) {
        report_out->seed_energy_ha = e_seed;
        report_out->correlation_energy_ha = report_out->total_energy_ha - e_seed;
    }
    aim_wfn_destroy(seed);
    return res;
}
