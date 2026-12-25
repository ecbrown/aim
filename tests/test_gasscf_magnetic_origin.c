/*
 * test_gasscf_magnetic_origin.c — the current-moment magnetizability and the basin partition do not depend on the gauge origin
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * CONVENTIONS.md, Section 9, Magnetic coupled-perturbed state-averaged GASSCF. The induced current of a London (GIAO) response is
 * a property of the state alone, whatever the gauge origin O of the field's vector potential. Its integral over space does not
 * vanish in a finite basis, so a moment of it taken about O would follow O: the library takes the moment of the current, chi_ab =
 * (1/2c) int (r - R_charge) x j^(b) d3r, and the lever arm (R_A - R_charge) of the flux term of the Keith-Bader partition, about the
 * centre of nuclear charge always. O enters the London phases, the Zeeman term and the diamagnetic term of the current only.
 *
 * The state is the symmetric sigma-bond state of HF, CAS(2,2) with 1sigma, 2sigma and the 1pi pair inactive, F (0, 0, 0) and H
 * (0, 0, 1.73) bohr in the built-in compact basis: the state of Part II of examples/example_keith_bader_revisited.c. A heteronuclear
 * molecule has a non-zero integrated current (about 0.7 field au per bohr of origin shift along the axis in chi_xx); on H2 or any
 * molecule with a centre of symmetry at the origin the defect that this test guards cannot show.
 *
 * The same converged state is solved at three gauge origins (the default, the centre of charge; one bohr along the axis; an
 * off-axis point nine bohr away). Everything that is a property of the current must agree between them: the 9 entries of chi,
 * the local and flux parts of chi_iso and chi_zz of each basin, the shielding at each nucleus and the basin matrix, the closure of
 * local plus flux against the molecular moment. A control makes the test able to fail for what it is named: the moment of the
 * same first-order density taken about O (the definition that this test replaces) is evaluated too and must differ from the
 * invariant value by far more than the bounds below.
 */

#include "aim.h"
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { N_ORIGINS = 3 };

typedef struct run_result {
    double origin[3];
    double chi[9];                     /* Gaussian atomic units (no c^2) */
    aim_magnetic_atom_result at[2];
    double matrix[4];                  /* basin matrix of the shielding, ppm */
    aim_magnetic_response_report rep;
    double chi_about_gauge_origin[9];  /* the moment of the same current about O: the control */
    double chi_check[9];               /* the moment about the centre of charge, recomputed from the stored first-order density */
    double c_au;
} run_result;

static int run_one(aim_ctx *ctx, int use_origin, const double *origin_in, run_result *out)
{
    static const double Z[2] = {9.0, 1.0};
    static const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.73};
    aim_wfn *seed = aim_wfn_from_geometry_target(ctx, 2, Z, xyz, 0, 0, AIM_SCF_TARGET_FULL_GROUP, NULL);
    if (!seed) { fprintf(stderr, "no cylindrical determinant for HF\n"); return 0; }
    aim_gasscf_spec common;
    memset(&common, 0, sizeof(common));
    common.n_gas = 1;
    common.gas_norb[0] = 2;
    common.cum_min[0] = common.cum_max[0] = 2;
    common.n_inactive = 4;
    common.grad_tol = 1e-8;
    common.max_iterations = 300;
    aim_gasscf_ensemble_spec *spec = NULL;
    if (aim_gasscf_ensemble_spec_create_symmetric_ground(seed, &common, 1, &spec) != AIM_OK) {
        fprintf(stderr, "symmetric ground state request refused: %s\n", aim_last_error_detail());
        aim_wfn_destroy(seed);
        return 0;
    }
    aim_gasscf_magnetic_options opt;
    aim_gasscf_magnetic_options_default(&opt);
    if (use_origin) {
        opt.use_gauge_origin = 1;
        for (int d = 0; d < 3; ++d) opt.gauge_origin[d] = origin_in[d];
    }
    aim_gasscf_magnetic_report mrep;
    aim_gasscf_ensemble_report solve;
    memset(&mrep, 0, sizeof(mrep));
    memset(&solve, 0, sizeof(solve));
    aim_gasscf_ensemble_result *res = aim_wfn_run_gasscf_ensemble_magnetic(ctx, seed, spec, &opt, &mrep, &solve);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_wfn_destroy(seed);
    if (!res) {
        fprintf(stderr, "HF CAS(2,2) magnetic response failed: status %d: %s | %s\n", (int)mrep.status, mrep.detail, solve.detail);
        return 0;
    }
    const aim_wfn *agg = aim_gasscf_ensemble_result_aggregate_wfn(res);
    const aim_mag_response *r = agg ? agg->mag_response : NULL;
    int ok = r != NULL && r->nao > 0;
    if (ok) {
        for (int d = 0; d < 3; ++d) out->origin[d] = mrep.gauge_origin[d];
        memcpy(out->chi, r->chi, sizeof(out->chi));
        out->c_au = r->c_au;
        memset(out->at, 0, sizeof(out->at));
        ok = aim_eval_magnetic_response(ctx, agg, out->at, out->matrix, &out->rep) == AIM_OK;
        /* the moment of the stored first-order density about the centre of charge and, as the control, about the gauge origin */
        double coc[3];
        aim_rsp_center_of_charge_wfn(agg, coc);
        for (int pass = 0; pass < 2 && ok; ++pass) {
            aim_london_family fam;
            const double *moment = pass ? r->gauge_origin : coc;
            if (aim_london_family_build(ctx, agg, r->gauge_origin, moment, 1, (size_t)2 << 30, &fam) != AIM_OK) { ok = 0; break; }
            aim_london_chi(&fam, r->D1, r->D0, pass ? out->chi_about_gauge_origin : out->chi_check);
            aim_london_family_destroy(&fam);
        }
    }
    aim_gasscf_ensemble_result_destroy(res);
    return ok;
}

static double maxabs(const double *v, int n)
{
    double m = 0.0;
    for (int i = 0; i < n; ++i) m = fmax(m, fabs(v[i]));
    return m;
}

static double maxdiff(const double *a, const double *b, int n)
{
    double m = 0.0;
    for (int i = 0; i < n; ++i) m = fmax(m, fabs(a[i] - b[i]));
    return m;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 2;
    static const double origins[N_ORIGINS][3] = {{0.0, 0.0, 0.0}, {0.0, 0.0, 1.173}, {0.7, -0.4, 9.1}};
    run_result run[N_ORIGINS];
    memset(run, 0, sizeof(run));
    int ok = 1;
    for (int k = 0; k < N_ORIGINS && ok; ++k) ok = run_one(ctx, k > 0, origins[k], run + k);
    if (!ok) { aim_ctx_destroy(ctx); fprintf(stderr, "HF CAS(2,2) gauge-origin runs failed\n"); return 1; }

    /* the default numbers are the pins of Part II of the example (field au = chi c^2) */
    const double c2 = run[0].c_au * run[0].c_au;
    const double chi_iso0 = c2 * (run[0].chi[0] + run[0].chi[4] + run[0].chi[8]) / 3.0;
    const double chi_zz0 = c2 * run[0].chi[8];
    int pins = fabs(chi_iso0 + 1.276720) < 2e-6 && fabs(chi_zz0 + 1.329786695) < 2e-5;
    printf("%-30s chi_iso %.7f (pin -1.276720)  chi_zz %.7f (Dalton -1.329786695)  %s\n", "default origin (0, 0, 0.173)", chi_iso0, chi_zz0,
           pins ? "ok" : "FAILED");
    ok &= pins;

    /* the flux term is a large part of chi here: the test is not vacuous */
    const double flux_fraction = fabs(run[0].rep.chi_iso_flux_corr_sum_au / run[0].rep.chi_iso_mol_au);
    printf("%-30s flux/chi_iso %.3f  closure %.2e  %s\n", "flux term", flux_fraction, run[0].rep.closure_error_chi,
           flux_fraction > 0.1 ? "ok" : "FAILED");
    ok &= flux_fraction > 0.1;

    const double chi_scale = maxabs(run[0].chi, 9);
    for (int k = 1; k < N_ORIGINS; ++k) {
        const run_result *a = run, *b = run + k;
        const double d_chi = maxdiff(a->chi, b->chi, 9) / chi_scale;
        double d_part = 0.0, d_part_scale = 0.0, d_sigma = 0.0;
        for (int i = 0; i < 2; ++i) {
            const double pa[6] = {a->at[i].chi_iso_local_au, a->at[i].chi_iso_flux_au, a->at[i].chi_iso_total_au,
                                  a->at[i].chi_zz_local_au, a->at[i].chi_zz_flux_au, a->at[i].chi_zz_total_au};
            const double pb[6] = {b->at[i].chi_iso_local_au, b->at[i].chi_iso_flux_au, b->at[i].chi_iso_total_au,
                                  b->at[i].chi_zz_local_au, b->at[i].chi_zz_flux_au, b->at[i].chi_zz_total_au};
            d_part = fmax(d_part, maxdiff(pa, pb, 6));
            d_part_scale = fmax(d_part_scale, maxabs(pa, 6));
            const double sa[3] = {a->at[i].nmr_sigma_iso_ppm, a->at[i].nmr_sigma_intra_basin_ppm, a->at[i].nmr_sigma_neighbor_flux_ppm};
            const double sb[3] = {b->at[i].nmr_sigma_iso_ppm, b->at[i].nmr_sigma_intra_basin_ppm, b->at[i].nmr_sigma_neighbor_flux_ppm};
            d_sigma = fmax(d_sigma, maxdiff(sa, sb, 3));
        }
        d_part /= d_part_scale;
        const double d_matrix = maxdiff(a->matrix, b->matrix, 4);
        const double d_mol = fabs(a->rep.chi_iso_mol_au - b->rep.chi_iso_mol_au) / fabs(a->rep.chi_iso_mol_au);
        const double d_flux = fabs(a->rep.chi_iso_flux_corr_sum_au - b->rep.chi_iso_flux_corr_sum_au) / fabs(a->rep.chi_iso_mol_au);
        const double d_zz = fabs(a->rep.chi_zz_mol_au - b->rep.chi_zz_mol_au) / fabs(a->rep.chi_zz_mol_au);
        const double d_closure = fmax(a->rep.closure_error_chi, b->rep.closure_error_chi);
        /* the control: the moment about the gauge origin of the same current, and the recomputed one about the centre of charge */
        const double d_wrong = maxdiff(a->chi, b->chi_about_gauge_origin, 9) / chi_scale;
        const double d_recomputed = maxdiff(b->chi, b->chi_check, 9) / chi_scale;
        const int pass = d_chi < 1e-10 && d_part < 1e-9 && d_sigma < 1e-6 && d_matrix < 1e-6 && d_mol < 1e-10 && d_flux < 1e-9 &&
                         d_zz < 1e-10 && d_closure < 1e-10 && d_recomputed < 1e-12 && d_wrong > 1e-2;
        printf("origin (%.3f, %.3f, %.3f): |d chi|/max %.1e  basin parts %.1e  |d sigma| %.1e ppm  |d basin matrix| %.1e ppm  "
               "chi_iso %.1e  chi_zz %.1e  flux %.1e  closure %.1e  moment-about-O control %.2e  %s\n",
               b->origin[0], b->origin[1], b->origin[2], d_chi, d_part, d_sigma, d_matrix, d_mol, d_zz, d_flux, d_closure, d_wrong,
               pass ? "ok" : "FAILED");
        ok &= pass;
    }
    aim_ctx_destroy(ctx);
    if (!ok) fprintf(stderr, "gauge-origin invariance of the current-moment magnetizability failed\n");
    return ok ? 0 : 1;
}
