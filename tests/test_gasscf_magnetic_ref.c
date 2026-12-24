/*
 * test_gasscf_magnetic_ref.c — magnetic CP-SA-GASSCF engine against independent references
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * T4 of CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF: a CAS(2,1) of a closed-shell determinant is the Hartree-Fock determinant, and the response of the
 * engine (London orbitals, extended-basis first-order density, induced current, shielding, current-moment magnetizability) equals the
 * coupled-perturbed Hartree-Fock one of aim_eval_magnetic_response.
 * T3/T5: the first-order density of a correlated state (CI response, state average, zero-weight roots, split GAS) against
 * the numpy harness (not in the tree) on the same Hamiltonian family (analytic CP of the harness, itself checked against
 * finite-field complex SA-CASSCF to 1e-8); the constants below are its entries, with the engine's tolerance 3e-8 set by
 * the finite-difference orbital Hessian of the harness.
 * T7: gauge-origin covariance of the London response (chi and the basin shielding matrix at two origins).
 * T9: the density of the average is the weighted sum of the densities of its states.
 * T10: a degenerate partner outside the ensemble is refused by name.
 */

#include "aim.h"
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct molecule {
    const char *name;
    int32_t nat;
    double Z[3];
    double xyz[9];
} molecule;

static const molecule g_molecules[] = {
    {"H2",  2, {1.0, 1.0, 0.0}, {0.0, 0.0, -0.7,  0.0, 0.0,  0.7,  0.0, 0.0, 0.0}},
    {"LiH", 2, {3.0, 1.0, 0.0}, {0.0, 0.0,  0.0,  0.0, 0.0,  3.01, 0.0, 0.0, 0.0}},
    {"H2O", 3, {8.0, 1.0, 1.0}, {0.0, 0.0,  0.0,  0.0, 1.43, 1.11, 0.0, -1.43, 1.11}}
};

static aim_gasscf_ensemble_spec *cas21_spec(int32_t n_electrons)
{
    aim_gasscf_spec common = {
        .n_gas = 1, .gas_norb = {1}, .cum_min = {2}, .cum_max = {2}, .n_inactive = n_electrons / 2 - 1, .grad_tol = 1e-8,
        .max_iterations = 200
    };
    aim_gasscf_state_request request = {
        .has_state_id = 1, .state_id = 1, .has_multiplicity = 1, .multiplicity = 1,
        .irrep_component = -1, .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0,
        .raw_weight = 1.0, .selected = 1
    };
    aim_gasscf_ensemble_spec *spec = NULL;
    const aim_gasscf_ensemble_options options = {.require_symmetry_restored = 0};
    if (aim_gasscf_ensemble_spec_create(&common, 1, &request, &options, &spec) != AIM_OK) return NULL;
    return spec;
}

/* the first-order density of the engine against the coupled-perturbed Hartree-Fock one, matrix element by matrix element */
static int cas21_vs_cphf(aim_ctx *ctx, const molecule *m, double tol, int consumer)
{
    double e_rhf = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, m->nat, m->Z, m->xyz, 0, 0, &e_rhf);
    if (!w) { fprintf(stderr, "%s: no RHF wavefunction\n", m->name); return 0; }
    int32_t n_el = 0;
    for (int32_t a = 0; a < m->nat; ++a) n_el += (int32_t)lround(m->Z[a]);
    aim_gasscf_ensemble_spec *spec = cas21_spec(n_el);
    aim_gasscf_magnetic_options opt;
    aim_gasscf_magnetic_options_default(&opt);
    aim_gasscf_magnetic_report mrep;
    aim_gasscf_ensemble_report solve;
    aim_gasscf_ensemble_result *result = spec ? aim_wfn_run_gasscf_ensemble_magnetic(ctx, w, spec, &opt, &mrep, &solve) : NULL;
    if (!result) {
        fprintf(stderr, "%s: GASSCF magnetic run failed: status %d %s | %s\n", m->name, spec ? (int)mrep.status : -1,
                spec ? mrep.detail : "no spec", spec ? solve.detail : "");
        aim_gasscf_ensemble_spec_destroy(spec);
        aim_wfn_destroy(w);
        return 0;
    }
    const aim_wfn *sw = aim_gasscf_ensemble_result_state_wfn(result, 0);
    const aim_mag_response *r = sw ? sw->mag_response : NULL;
    int ok = r != NULL;
    double d_d1 = 0.0, d1_max = 0.0, d_chi = 0.0, d_energy = fabs(solve.aggregate_energy_hartree - e_rhf), d_sigma = 0.0, d_mat = 0.0;
    if (r) {
        const size_t mm = (size_t)(4 * r->nao) * (size_t)(4 * r->nao);
        double *D1 = malloc(3u * mm * sizeof(double)), chi[9], min_c = 0.0;
        int32_t neg = 0;
        const int32_t rc = D1 ? aim_rsp_hf_london_response(ctx, w, r->gauge_origin, D1, chi, &min_c, &neg) : AIM_ERR_NOMEM;
        if (rc != AIM_OK) ok = 0;
        else {
            for (size_t i = 0; i < 3u * mm; ++i) { d_d1 = fmax(d_d1, fabs(D1[i] - r->D1[i])); d1_max = fmax(d1_max, fabs(D1[i])); }
            for (int i = 0; i < 9; ++i) d_chi = fmax(d_chi, fabs(chi[i] - r->chi[i]));
            printf("%-4s CAS(2,1) vs CPHF: %d pairs  E %.1e  max|D1| %.3e  |dD1| %.1e  |dchi| %.1e  curvature min %.5f (CPHF %.5f, %d neg)  "
                   "A asym %.1e  integrals %.1e  density %.1e  residual %.1e\n",
                   m->name, (int)mrep.n_orbital_pairs, d_energy, d1_max, d_d1, d_chi, r->min_curvature, min_c, (int)neg,
                   mrep.hessian_asymmetry, mrep.max_integral_defect, mrep.max_density_defect, mrep.max_equation_residual);
        }
        free(D1);
    }
    ok = ok && d_energy < 1e-8 && d_d1 < tol * fmax(1.0, d1_max) && d_chi < tol;
    if (ok && consumer) {
        aim_magnetic_atom_result at_hf[3], at_gas[3];
        aim_magnetic_response_report rep_hf, rep_gas;
        double mat_hf[9], mat_gas[9];
        memset(at_hf, 0, sizeof(at_hf)); memset(at_gas, 0, sizeof(at_gas));
        int32_t rc = aim_eval_magnetic_response(ctx, w, at_hf, mat_hf, &rep_hf);
        if (rc == AIM_OK) rc = aim_eval_magnetic_response(ctx, sw, at_gas, mat_gas, &rep_gas);
        if (rc != AIM_OK) ok = 0;
        else {
            for (int32_t a = 0; a < m->nat; ++a) d_sigma = fmax(d_sigma, fabs(at_gas[a].nmr_sigma_iso_ppm - at_hf[a].nmr_sigma_iso_ppm));
            for (int32_t i = 0; i < m->nat * m->nat; ++i) d_mat = fmax(d_mat, fabs(mat_gas[i] - mat_hf[i]));
            printf("     consumer: chi_iso %.6e (%.1e)  sigma_iso ppm (%.1e)  basin matrix (%.1e)\n", rep_gas.chi_iso_mol_au,
                   fabs(rep_gas.chi_iso_mol_au - rep_hf.chi_iso_mol_au), d_sigma, d_mat);
            ok = fabs(rep_gas.chi_iso_mol_au - rep_hf.chi_iso_mol_au) < tol && d_sigma < 1e-5 && d_mat < 1e-5;
        }
    }
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_wfn_destroy(w);
    return ok;
}

/* ---- T3/T5: entries of the first-order density from the numpy harness (analytic CP on the dumped family) ---- */
typedef struct entry_ref { int32_t state; int32_t i, j; double mine; } entry_ref;   /* state -1: the average */
typedef struct harness_case {
    const char *name;
    const molecule *mol;
    int32_t n_inactive, n_gas, gas_norb[2], cum_min[2], cum_max[2];
    size_t n_states;
    int32_t two_S[3];
    int64_t ordinal[3];
    double weight[3];
    size_t n_entries;
    entry_ref entries[24];
} harness_case;

static aim_gasscf_ensemble_spec *harness_spec(const harness_case *c)
{
    aim_gasscf_spec common = {.n_gas = c->n_gas, .n_inactive = c->n_inactive, .grad_tol = 1e-8, .max_iterations = 300};
    for (int g = 0; g < c->n_gas; ++g) { common.gas_norb[g] = c->gas_norb[g]; common.cum_min[g] = c->cum_min[g]; common.cum_max[g] = c->cum_max[g]; }
    aim_gasscf_state_request req[3];
    memset(req, 0, sizeof(req));
    for (size_t i = 0; i < c->n_states; ++i)
        req[i] = (aim_gasscf_state_request){
            .has_multiplicity = 1, .multiplicity = c->two_S[i] + 1, .irrep_component = -1,
            .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = c->ordinal[i], .ordinal_index_base = 0,
            .raw_weight = c->weight[i], .selected = i == 0
        };
    aim_gasscf_ensemble_spec *spec = NULL;
    const aim_gasscf_ensemble_options eo = {.require_symmetry_restored = 0};
    return aim_gasscf_ensemble_spec_create(&common, c->n_states, req, &eo, &spec) == AIM_OK ? spec : NULL;
}

static int harness_entries(aim_ctx *ctx, const harness_case *c, double tol)
{
    aim_wfn *w = aim_wfn_from_geometry(ctx, c->mol->nat, c->mol->Z, c->mol->xyz, 0, 0, NULL);
    aim_gasscf_ensemble_spec *spec = w ? harness_spec(c) : NULL;
    if (!spec) { fprintf(stderr, "%s: no seed or specification\n", c->name); aim_wfn_destroy(w); return 0; }
    aim_gasscf_magnetic_options opt;
    aim_gasscf_magnetic_options_default(&opt);
    aim_gasscf_magnetic_report mrep;
    aim_gasscf_ensemble_report solve;
    aim_gasscf_ensemble_result *res = aim_wfn_run_gasscf_ensemble_magnetic(ctx, w, spec, &opt, &mrep, &solve);
    if (!res) {
        fprintf(stderr, "%s: failed: %d %s | %s\n", c->name, (int)mrep.status, mrep.detail, solve.detail);
        aim_gasscf_ensemble_spec_destroy(spec); aim_wfn_destroy(w); return 0;
    }
    int ok = 1;
    double worst = 0.0, scale = 0.0;
    const aim_wfn *agg = aim_gasscf_ensemble_result_aggregate_wfn(res);
    for (size_t e = 0; e < c->n_entries && ok; ++e) {
        const entry_ref *er = c->entries + e;
        const aim_wfn *sw = er->state < 0 ? agg : aim_gasscf_ensemble_result_state_wfn(res, (size_t)er->state);
        const aim_mag_response *r = sw ? sw->mag_response : NULL;
        if (!r) { ok = 0; break; }
        const size_t m = (size_t)(4 * r->nao);
        const double mine = -r->c_au * r->D1[(size_t)er->i * m + (size_t)er->j];       /* x-direction block: the first m^2 entries */
        worst = fmax(worst, fabs(mine - er->mine));
        scale = fmax(scale, fabs(er->mine));
        if (fabs(mine - er->mine) > tol) ok = 0;
    }
    /* T9: the average is the weighted sum of its states (every entry of every direction) */
    double sa_defect = 0.0;
    if (ok && c->n_states > 1) {
        const aim_mag_response *ra = agg->mag_response;
        const size_t mm = (size_t)(4 * ra->nao) * (size_t)(4 * ra->nao);
        for (size_t k = 0; k < 3u * mm; ++k) {
            double sum = 0.0;
            for (size_t i = 0; i < c->n_states; ++i)
                sum += aim_gasscf_ensemble_spec_normalized_weight(spec, i) * aim_gasscf_ensemble_result_state_wfn(res, i)->mag_response->D1[k];
            sa_defect = fmax(sa_defect, fabs(sum - ra->D1[k]));
        }
        if (sa_defect > 1e-12) ok = 0;
    }
    printf("%-18s harness entries: %zu, largest %.2e, worst |C - harness| %.2e%s  pairs %d  curvature min %.4f  A asym %.1e  SA = sum w_i D1_i: %.1e  %s\n",
           c->name, c->n_entries, scale, worst, ok ? "" : " (FAILED)", (int)mrep.n_orbital_pairs, mrep.minimum_abs_orbital_curvature,
           mrep.hessian_asymmetry, sa_defect, ok ? "ok" : "FAILED");
    aim_gasscf_ensemble_result_destroy(res);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_wfn_destroy(w);
    return ok;
}

/* ---- T7: the same state with the gauge origin moved: London orbitals make chi and the shieldings independent of it ---- */
static int gauge_origin_covariance(aim_ctx *ctx, const harness_case *c)
{
    aim_wfn *w = aim_wfn_from_geometry(ctx, c->mol->nat, c->mol->Z, c->mol->xyz, 0, 0, NULL);
    aim_gasscf_ensemble_spec *spec = w ? harness_spec(c) : NULL;
    if (!spec) { aim_wfn_destroy(w); return 0; }
    double chi[2][9], sigma[2][3], matrix[2][9], origin[3];
    int ok = 1;
    for (int pass = 0; pass < 2 && ok; ++pass) {
        aim_gasscf_magnetic_options opt;
        aim_gasscf_magnetic_options_default(&opt);
        if (pass) {
            opt.use_gauge_origin = 1;
            for (int d = 0; d < 3; ++d) opt.gauge_origin[d] = origin[d] + (d == 0 ? 0.31 : d == 1 ? -0.72 : 1.13);
        }
        aim_gasscf_magnetic_report mrep;
        aim_gasscf_ensemble_report solve;
        aim_gasscf_ensemble_result *res = aim_wfn_run_gasscf_ensemble_magnetic(ctx, w, spec, &opt, &mrep, &solve);
        if (!res) { ok = 0; break; }
        if (!pass) for (int d = 0; d < 3; ++d) origin[d] = mrep.gauge_origin[d];
        const aim_wfn *agg = aim_gasscf_ensemble_result_aggregate_wfn(res);
        memcpy(chi[pass], agg->mag_response->chi, sizeof(chi[pass]));
        aim_magnetic_atom_result at[3];
        aim_magnetic_response_report rep;
        memset(at, 0, sizeof(at));
        if (aim_eval_magnetic_response(ctx, agg, at, matrix[pass], &rep) != AIM_OK) ok = 0;
        for (int a = 0; a < c->mol->nat; ++a) sigma[pass][a] = at[a].nmr_sigma_iso_ppm;
        aim_gasscf_ensemble_result_destroy(res);
    }
    double dchi = 0.0, dsig = 0.0, dmat = 0.0;
    if (ok) {
        for (int i = 0; i < 9; ++i) dchi = fmax(dchi, fabs(chi[0][i] - chi[1][i]));
        for (int a = 0; a < c->mol->nat; ++a) dsig = fmax(dsig, fabs(sigma[0][a] - sigma[1][a]));
        for (int i = 0; i < c->mol->nat * c->mol->nat; ++i) dmat = fmax(dmat, fabs(matrix[0][i] - matrix[1][i]));
        ok = dchi < 1e-12 && dsig < 1e-6 && dmat < 1e-6;
    }
    printf("%-18s gauge origin moved by (0.31, -0.72, 1.13): |d chi| %.2e  |d sigma| %.2e ppm  |d basin matrix| %.2e ppm  %s\n",
           c->name, dchi, dsig, dmat, ok ? "ok" : "FAILED");
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_wfn_destroy(w);
    return ok;
}

/* ---- T10: the lowest root of the singlet sector of HF in CAS(8,5) of the compact basis is a degenerate Delta pair, and
 * only one of its two members is requested: the request is refused, by one name, whatever the rounding of the solve.
 * The state of one component of an exactly degenerate multiplet is not determined (its density and orbital gradient depend on the
 * rotation inside the pair), and a re-solve of the pair returns it in an order and a rotation that the last digits of the start decide:
 * the refusal must not depend on them. It is asked at three bond lengths (the first and the last 1e-7 bohr apart, on either side of
 * the rounding that used to decide it) and with one and with eight workers, each with a seed of its own, and it is a refusal of the solve
 * before any Newton step (the report says zero iterations), the name that the magnetic report carries ---- */
static int refuses_delta_partner(void)
{
    static const double R_hf[3] = {1.73, 1.72, 1.7300001};
    static const int32_t workers[2] = {1, 8};
    int ok = 1;
    for (int w_i = 0; w_i < 2; ++w_i) {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, workers[w_i]);
        if (!ctx) { ok = 0; continue; }
        for (int r_i = 0; r_i < 3; ++r_i) {
            const double Z[2] = {9.0, 1.0}, xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, R_hf[r_i]};
            aim_wfn *w = aim_wfn_from_geometry(ctx, 2, Z, xyz, 0, 0, NULL);
            aim_gasscf_spec common = {.n_gas = 1, .gas_norb = {5}, .cum_min = {8}, .cum_max = {8}, .n_inactive = 1, .grad_tol = 1e-7, .max_iterations = 300};
            aim_gasscf_state_request req = {.has_multiplicity = 1, .multiplicity = 1, .irrep_component = -1,
                .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0, .raw_weight = 1.0, .selected = 1};
            aim_gasscf_ensemble_spec *spec = NULL;
            const aim_gasscf_ensemble_options eo = {.require_symmetry_restored = 0};
            int one = w && aim_gasscf_ensemble_spec_create(&common, 1, &req, &eo, &spec) == AIM_OK;
            aim_gasscf_magnetic_options opt;
            aim_gasscf_magnetic_options_default(&opt);
            aim_gasscf_magnetic_report mrep;
            memset(&mrep, 0, sizeof(mrep));
            aim_gasscf_ensemble_report solve;
            memset(&solve, 0, sizeof(solve));
            aim_gasscf_ensemble_result *res = one ? aim_wfn_run_gasscf_ensemble_magnetic(ctx, w, spec, &opt, &mrep, &solve) : NULL;
            one = one && !res && mrep.status == AIM_ERR_PRECISION && !strncmp(mrep.detail, "degenerate_partner_outside_ensemble", 35) &&
                  solve.status == AIM_ERR_PRECISION && !strncmp(solve.detail, "degenerate_partner_outside_ensemble", 35) && solve.iterations == 0;
            /* the solver of the ensemble refuses it by itself, with the same status and name, and its refusal is what the magnetic report carries */
            aim_gasscf_ensemble_report plain;
            memset(&plain, 0, sizeof(plain));
            aim_gasscf_ensemble_result *pres = one ? aim_wfn_run_gasscf_ensemble(ctx, w, spec, &plain) : NULL;
            one = one && !pres && plain.status == AIM_ERR_PRECISION && !strncmp(plain.detail, "degenerate_partner_outside_ensemble", 35) &&
                  plain.iterations == 0;
            aim_gasscf_ensemble_result_destroy(pres);
            printf("%-18s lowest singlet root of HF CAS(8,5), R = %.7f bohr, %d worker%s, one of two degenerate partners: %s%.60s\n", "refusal",
                   R_hf[r_i], (int)workers[w_i], workers[w_i] == 1 ? " " : "s", one ? "refused: " : "NOT REFUSED ", one ? mrep.detail : mrep.detail);
            ok &= one;
            aim_gasscf_ensemble_result_destroy(res);
            aim_gasscf_ensemble_spec_destroy(spec);
            aim_wfn_destroy(w);
        }
        aim_ctx_destroy(ctx);
    }
    return ok;
}

/* ---- the matrix-free resolvent (Davidson gaps, projected MINRES) against the dense one (the full spectrum) ---- */
static double *aggregate_d1(aim_ctx *ctx, const harness_case *c, int resolvent, size_t *n_out)
{
    aim_wfn *w = aim_wfn_from_geometry(ctx, c->mol->nat, c->mol->Z, c->mol->xyz, 0, 0, NULL);
    aim_gasscf_ensemble_spec *spec = w ? harness_spec(c) : NULL;
    double *out = NULL;
    if (spec) {
        aim_gasscf_magnetic_options opt;
        aim_gasscf_magnetic_options_default(&opt);
        opt.resolvent = resolvent;
        aim_gasscf_magnetic_report mrep;
        aim_gasscf_ensemble_report solve;
        aim_gasscf_ensemble_result *res = aim_wfn_run_gasscf_ensemble_magnetic(ctx, w, spec, &opt, &mrep, &solve);
        const aim_wfn *agg = res ? aim_gasscf_ensemble_result_aggregate_wfn(res) : NULL;
        if (agg && agg->mag_response) {
            const size_t m = (size_t)(4 * agg->mag_response->nao);
            *n_out = 3u * m * m;
            out = malloc(*n_out * sizeof(double));
            if (out) memcpy(out, agg->mag_response->D1, *n_out * sizeof(double));
        } else fprintf(stderr, "%s: resolvent %d failed: %d %s\n", c->name, resolvent, (int)mrep.status, mrep.detail);
        aim_gasscf_ensemble_result_destroy(res);
    }
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_wfn_destroy(w);
    return out;
}

static int resolvent_agreement(aim_ctx *ctx, const harness_case *c)
{
    size_t n1 = 0, n2 = 0;
    double *dense = aggregate_d1(ctx, c, 1, &n1), *free_ = aggregate_d1(ctx, c, 2, &n2);
    double worst = 0.0, scale = 0.0;
    int ok = dense && free_ && n1 == n2;
    for (size_t i = 0; ok && i < n1; ++i) { worst = fmax(worst, fabs(dense[i] - free_[i])); scale = fmax(scale, fabs(dense[i])); }
    ok = ok && worst < 1e-10 * fmax(1.0, scale);
    printf("%-18s dense and matrix-free CI resolvent: max |dD1| %.2e of %.2e  %s\n", c->name, worst, scale, ok ? "ok" : "FAILED");
    free(dense); free(free_);
    return ok;
}

static const harness_case g_h2_sa = {
    "h2_cas22_sa", &g_molecules[0], 0, 1, {2, 0}, {2, 0}, {2, 0}, 3, {0, 0, 2}, {0, 1, 0}, {0.6, 0.4, 0.0}, 12,
    {{-1, 5, 10, -7.822371641833e-02}, {-1, 3, 5, -6.222880385848e-02}, {-1, 2, 5, 9.789134713908e-03}, {-1, 10, 12, 6.222880385848e-02},
     {0, 5, 10, -1.126466795562e-02}, {0, 2, 5, 1.097573032617e-02}, {1, 5, 10, -1.786622891124e-01}, {1, 3, 5, -1.686378229168e-01},
     {2, 5, 10, -1.786622891124e-01}, {2, 3, 5, -1.686378229168e-01}, {0, 3, 12, -1.126466795562e-02}, {1, 3, 12, -1.786622891124e-01}}
};
static const harness_case g_lih_split = {
    "lih_cas22_split", &g_molecules[1], 1, 2, {1, 1}, {1, 2}, {1, 2}, 1, {0, 0, 0}, {0, 0, 0}, {1.0, 0.0, 0.0}, 6,
    {{-1, 3, 8, -1.894039208897e+00}, {-1, 2, 8, 7.664515115037e-01}, {-1, 8, 18, -4.497374758053e-01},
     {-1, 8, 9, -3.039505911306e-01}, {-1, 1, 8, 1.510059383873e-01}, {-1, 8, 17, -1.036406848723e-01}}
};
static const harness_case g_h2_eq = {
    "h2_cas22_equal", &g_molecules[0], 0, 1, {2, 0}, {2, 0}, {2, 0}, 3, {0, 0, 2}, {0, 1, 0}, {0.5, 0.5, 0.0}, 0, {{0}}
};
static const harness_case g_lih44 = {
    "lih_cas44", &g_molecules[1], 0, 1, {4, 0}, {4, 0}, {4, 0}, 1, {0, 0, 0}, {0, 0, 0}, {1.0, 0.0, 0.0}, 0, {{0}}
};
static const harness_case g_h2_gs = {
    "h2_cas22", &g_molecules[0], 0, 1, {2, 0}, {2, 0}, {2, 0}, 1, {0, 0, 0}, {0, 0, 0}, {1.0, 0.0, 0.0}, 4,
    {{-1, 2, 5, 1.020597776392e-02}, {-1, 3, 5, 9.493513988922e-03}, {-1, 5, 10, -6.751224136092e-03}, {-1, 9, 12, -1.020597776392e-02}}
};

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 2;
    int ok = 1;
    for (size_t i = 0; i < sizeof(g_molecules) / sizeof(g_molecules[0]); ++i) ok &= cas21_vs_cphf(ctx, g_molecules + i, 1e-8, i == 1);
    ok &= harness_entries(ctx, &g_h2_gs, 3e-8);
    ok &= harness_entries(ctx, &g_h2_sa, 3e-8);
    ok &= harness_entries(ctx, &g_lih_split, 6e-8);
    ok &= gauge_origin_covariance(ctx, &g_h2_sa);
    ok &= resolvent_agreement(ctx, &g_h2_eq);   /* equal weights: the other roots of the sector are removed from the resolvent */
    ok &= resolvent_agreement(ctx, &g_lih44);   /* 36 determinants: the Davidson gap certificate */
    ok &= refuses_delta_partner();
    aim_ctx_destroy(ctx);
    if (!ok) fprintf(stderr, "magnetic CP-SA-GASSCF engine tests failed\n");
    return ok ? 0 : 1;
}
