/*
 * mag_family_dump.c — writes the London Hamiltonian family of a molecule and the response of this library's magnetic
 * CP-SA-GASSCF to a directory of raw little-endian doubles, for the offline numpy reference (finite-field
 * complex SA-CASSCF in London orbitals, analytic CP of the harness). Not a CTest: the reference lives outside the tree.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * usage: mag_family_dump <case> <directory>
 */

#include "aim.h"
#include "aim_internal.h"
#include "aim_sym_axial.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct dump_case {
    const char *name;
    int32_t nat;
    double Z[3];
    double xyz[9];
    int32_t n_inactive, n_gas, gas_norb[4], cum_min[4], cum_max[4];
    size_t n_states;
    int32_t two_S[4];
    int64_t ordinal[4];
    double weight[4];
    int32_t full_group;   /* seed: the cylindrical RHF determinant instead of the lowest one */
    int32_t labelled;     /* request the totally symmetric (Sigma+) irrep of the exact axial group */
} dump_case;

static const dump_case g_cases[] = {
    {"h2_cas22", 2, {1.0, 1.0, 0.0}, {0.0, 0.0, -0.7, 0.0, 0.0, 0.7, 0.0, 0.0, 0.0}, 0, 1, {2}, {2}, {2}, 1, {0}, {0}, {1.0}, 0, 0},
    {"h2_cas22_sa", 2, {1.0, 1.0, 0.0}, {0.0, 0.0, -0.7, 0.0, 0.0, 0.7, 0.0, 0.0, 0.0}, 0, 1, {2}, {2}, {2}, 3,
     {0, 0, 2}, {0, 1, 0}, {0.6, 0.4, 0.0}, 0, 0},
    {"lih_cas22", 2, {3.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 3.01, 0.0, 0.0, 0.0}, 1, 1, {2}, {2}, {2}, 1, {0}, {0}, {1.0}, 0, 0},
    {"lih_cas22_split", 2, {3.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 3.01, 0.0, 0.0, 0.0}, 1, 2, {1, 1}, {1, 2}, {1, 2}, 1,
     {0}, {0}, {1.0}, 0, 0},
    {"lih_cas44", 2, {3.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 3.01, 0.0, 0.0, 0.0}, 0, 1, {4}, {4}, {4}, 1, {0}, {0}, {1.0}, 0, 0},
    {"lih_cas44_sa", 2, {3.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 3.01, 0.0, 0.0, 0.0}, 0, 1, {4}, {4}, {4}, 3,
     {0, 0, 2}, {0, 1, 0}, {0.5, 0.5, 0.0}, 0, 0},
    {"lih_cas44_sa2", 2, {3.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 3.01, 0.0, 0.0, 0.0}, 0, 1, {4}, {4}, {4}, 2,
     {0, 0}, {0, 1}, {0.6, 0.4}, 0, 0},
    {"lih_cas44_eq", 2, {3.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 3.01, 0.0, 0.0, 0.0}, 0, 1, {4}, {4}, {4}, 2,
     {0, 0}, {0, 1}, {0.5, 0.5}, 0, 0},
    {"h2_cas22_equal", 2, {1.0, 1.0, 0.0}, {0.0, 0.0, -0.7, 0.0, 0.0, 0.7, 0.0, 0.0, 0.0}, 0, 1, {2}, {2}, {2}, 3,
     {0, 0, 2}, {0, 1, 0}, {0.5, 0.5, 0.0}, 0, 0},
    {"co_cas108_z", 2, {6.0, 8.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 2.13, 0.0, 0.0, 0.0}, 2, 1, {8}, {10}, {10}, 2,
     {0, 0}, {0, 1}, {1.0, 0.0}, 0, 0},
    {"co_cas66_z", 2, {6.0, 8.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 2.13, 0.0, 0.0, 0.0}, 4, 1, {6}, {6}, {6}, 2,
     {0, 0}, {0, 1}, {1.0, 0.0}, 0, 0},
    {"hf_cas85_z", 2, {9.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.73, 0.0, 0.0, 0.0}, 1, 1, {5}, {8}, {8}, 2,
     {0, 0}, {0, 1}, {1.0, 0.0}, 0, 0},
    {"hf_cas85", 2, {9.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.73, 0.0, 0.0, 0.0}, 1, 1, {5}, {8}, {8}, 1, {0}, {0}, {1.0}, 0, 0},
    {"hf_cas85_sym", 2, {9.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.73, 0.0, 0.0, 0.0}, 1, 1, {5}, {8}, {8}, 1, {0}, {0}, {1.0}, 1, 0},
    {"hf_cas85_sig", 2, {9.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.73, 0.0, 0.0, 0.0}, 1, 1, {5}, {8}, {8}, 1, {0}, {0}, {1.0}, 1, 1},
    {"co_cas66", 2, {6.0, 8.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 2.13, 0.0, 0.0, 0.0}, 4, 1, {6}, {6}, {6}, 1, {0}, {0}, {1.0}, 0, 0},
    {"co_cas66_sig", 2, {6.0, 8.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 2.13, 0.0, 0.0, 0.0}, 4, 1, {6}, {6}, {6}, 1, {0}, {0}, {1.0}, 1, 1},
    {"hf_cas22_sig", 2, {9.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.73, 0.0, 0.0, 0.0}, 4, 1, {2}, {2}, {2}, 1, {0}, {0}, {1.0}, 1, 1},
    {"hf_cas85_sig2", 2, {9.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.73, 0.0, 0.0, 0.0}, 1, 1, {5}, {8}, {8}, 2,
     {0, 0}, {0, 1}, {1.0, 0.0}, 1, 1},
    {"co_cas108_sig2", 2, {6.0, 8.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 2.13, 0.0, 0.0, 0.0}, 2, 1, {8}, {10}, {10}, 2,
     {0, 0}, {0, 1}, {1.0, 0.0}, 1, 1},
    {"co_cas108_sig", 2, {6.0, 8.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 2.13, 0.0, 0.0, 0.0}, 2, 1, {8}, {10}, {10}, 1, {0}, {0}, {1.0}, 1, 1},
    {"h2o_cas44", 3, {8.0, 1.0, 1.0}, {0.0, 0.0, 0.0, 0.0, 1.43, 1.11, 0.0, -1.43, 1.11}, 3, 1, {4}, {4}, {4}, 1, {0}, {0}, {1.0}, 0, 0},
    {"h2o_cas44_sa", 3, {8.0, 1.0, 1.0}, {0.0, 0.0, 0.0, 0.0, 1.43, 1.11, 0.0, -1.43, 1.11}, 3, 1, {4}, {4}, {4}, 2,
     {0, 0}, {0, 1}, {0.7, 0.3}, 0, 0}
};

static int write_f64(const char *dir, const char *name, const double *v, size_t n)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s/%s.f64", dir, name);
    FILE *f = fopen(path, "wb");
    if (!f) { fprintf(stderr, "cannot write %s\n", path); return 0; }
    const size_t w = fwrite(v, sizeof(double), n, f);
    fclose(f);
    return w == n;
}

int main(int argc, char **argv)
{
    if (argc != 3) { fprintf(stderr, "usage: %s <case> <directory>\n", argv[0]); return 2; }
    const dump_case *c = NULL;
    for (size_t i = 0; i < sizeof(g_cases) / sizeof(g_cases[0]); ++i) if (!strcmp(g_cases[i].name, argv[1])) c = g_cases + i;
    if (!c) { fprintf(stderr, "unknown case %s\n", argv[1]); return 2; }
    const char *dir = argv[2];
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return 2;
    double e_rhf = 0.0;
    aim_wfn *w = c->full_group
        ? aim_wfn_from_geometry_target_field(ctx, c->nat, c->Z, c->xyz, 0, 0, AIM_SCF_TARGET_FULL_GROUP, NULL, &e_rhf)
        : aim_wfn_from_geometry(ctx, c->nat, c->Z, c->xyz, 0, 0, &e_rhf);
    if (!w) { fprintf(stderr, "no RHF\n"); return 1; }
    const int32_t n = w->nao;
    double origin[3];
    aim_rsp_center_of_charge_wfn(w, origin);
    aim_london_family fam;
    int32_t rc = aim_london_family_build(ctx, w, origin, origin, 1, (size_t)6 << 30, &fam);
    if (rc != AIM_OK) { fprintf(stderr, "family: %d %s\n", (int)rc, aim_last_error_detail()); return 1; }
    double e_kept = 0.0, e_ext = 0.0;
    int32_t n_ext = 0;
    aim_center_repulsion(w->n_atoms, w->atomic_Z, w->atom_xyz, NULL, &e_kept, &e_ext, &n_ext);
    const size_t nn = (size_t)n * (size_t)n, n4 = nn * nn;
    int ok = write_f64(dir, "S0", fam.S0, nn) && write_f64(dir, "h0", fam.h0, nn) && write_f64(dir, "g0", fam.g0, n4);
    for (int b = 0; b < 3; ++b) {
        char name[16];
        snprintf(name, sizeof(name), "s%d", b); ok = ok && write_f64(dir, name, fam.s[b], nn);
        snprintf(name, sizeof(name), "t%d", b); ok = ok && write_f64(dir, name, fam.t[b], nn);
        snprintf(name, sizeof(name), "G%d", b); ok = ok && write_f64(dir, name, fam.G[b], n4);
    }
    ok = ok && write_f64(dir, "C_rhf", w->no_C, (size_t)w->n_no * (size_t)n) && write_f64(dir, "occ_rhf", w->no_occ, (size_t)w->n_no);
    const double meta[8] = {(double)n, (double)w->n_no, e_kept, e_rhf, fam.c_au, origin[0], origin[1], origin[2]};
    ok = ok && write_f64(dir, "meta", meta, 8);

    double grad_tol = 1e-8;
    if (getenv("AIM_DUMP_GRAD_TOL")) grad_tol = atof(getenv("AIM_DUMP_GRAD_TOL"));
    aim_gasscf_spec common = {.n_gas = c->n_gas, .n_inactive = c->n_inactive, .grad_tol = grad_tol, .max_iterations = 300};
    for (int g = 0; g < c->n_gas; ++g) { common.gas_norb[g] = c->gas_norb[g]; common.cum_min[g] = c->cum_min[g]; common.cum_max[g] = c->cum_max[g]; }
    aim_gasscf_state_request req[4];
    memset(req, 0, sizeof(req));
    for (size_t i = 0; i < c->n_states; ++i)
        req[i] = (aim_gasscf_state_request){
            .has_multiplicity = 1, .multiplicity = c->two_S[i] + 1,
            .irrep_component = -1, .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = c->ordinal[i],
            .ordinal_index_base = 0, .raw_weight = c->weight[i], .selected = i == 0
        };
    char fingerprint[AIM_SYM_REP_FINGERPRINT_CAP], token[AIM_SYM_REP_IDENTITY_CAP];
    aim_axial_orbitals *plan = NULL;
    if (c->labelled) {
        /* the Sigma+ irrep of the exact axial group, bound to the geometry and the AO basis */
        int32_t dimension = 0;
        rc = aim_axial_orbitals_create(w, fam.S0, fam.h0, w->n_no, w->no_C, NULL, 1e-10, &plan);
        if (rc == AIM_OK) rc = aim_axial_identity(plan, 0, 0, 1, fingerprint, sizeof(fingerprint), token, sizeof(token), &dimension);
        if (rc != AIM_OK) { fprintf(stderr, "axial identity: %d %s\n", (int)rc, aim_last_error_detail()); return 1; }
        for (size_t i = 0; i < c->n_states; ++i) {
            req[i].symmetry_group = "Cinfv"; req[i].symmetry_fingerprint = fingerprint; req[i].irrep = token;
            req[i].irrep_dimension = 1; req[i].irrep_component = 0;
        }
    }
    aim_gasscf_ensemble_spec *spec = NULL;
    const aim_gasscf_ensemble_options eo = {.require_symmetry_restored = 0};
    if (aim_gasscf_ensemble_spec_create(&common, c->n_states, req, &eo, &spec) != AIM_OK) { fprintf(stderr, "spec\n"); return 1; }
    if (getenv("AIM_DUMP_ELECTRIC_ONLY")) {
        aim_gasscf_electric_state estates[4];
        aim_gasscf_electric_report erep;
        aim_gasscf_ensemble_report esolve;
        memset(estates, 0, sizeof(estates));
        aim_gasscf_ensemble_result *eres = aim_wfn_run_gasscf_ensemble_electric(ctx, w, spec, c->n_states, estates, &erep, &esolve);
        if (!eres) { printf("electric response failed: status %d %s | %s\n", (int)erep.status, esolve.detail, aim_last_error_detail()); return 1; }
        printf("%s electric CP: alpha_xx %.9f alpha_yy %.9f alpha_zz %.9f  pairs %d negative curvatures %d  residual %.1e  E %.12f\n", c->name,
               erep.polarizability_au[0], erep.polarizability_au[4], erep.polarizability_au[8], (int)erep.n_orbital_pairs,
               (int)erep.negative_orbital_curvatures, erep.max_equation_residual, esolve.aggregate_energy_hartree);
        return 0;
    }
    aim_gasscf_magnetic_options opt;
    aim_gasscf_magnetic_options_default(&opt);
    if (getenv("AIM_DUMP_RESOLVENT")) opt.resolvent = atoi(getenv("AIM_DUMP_RESOLVENT"));
    if (getenv("AIM_DUMP_LONDON")) opt.london = atoi(getenv("AIM_DUMP_LONDON"));
    aim_gasscf_magnetic_report mrep;
    aim_gasscf_ensemble_report solve;
    aim_gasscf_ensemble_result *result = aim_wfn_run_gasscf_ensemble_magnetic(ctx, w, spec, &opt, &mrep, &solve);
    if (!result) { fprintf(stderr, "GAS failed: %d %s | %s\n", (int)mrep.status, mrep.detail, solve.detail); return 1; }
    printf("%s: E_agg %.12f  pairs %d  negative curvatures %d  min|curv| %.5e  multiplets %d  residual %.2e  asym %.2e  "
           "grad %.2e  integrals %.1e  density %.1e\n", c->name, solve.aggregate_energy_hartree, (int)mrep.n_orbital_pairs,
           (int)mrep.negative_orbital_curvatures, mrep.minimum_abs_orbital_curvature, (int)mrep.n_multiplets,
           mrep.max_equation_residual, mrep.hessian_asymmetry, mrep.orbital_gradient_max, mrep.max_integral_defect,
           mrep.max_density_defect);
    const size_t ns = aim_gasscf_ensemble_result_state_count(result);
    double *energies = calloc(ns + 1, sizeof(double));
    for (size_t i = 0; i < ns; ++i) {
        aim_gasscf_ensemble_state_info info;
        aim_gasscf_ensemble_result_state_info(result, i, &info);
        energies[i] = info.physical_energy_hartree;
        printf("  state %zu: E %.12f  w %.4f  S2 %.3f\n", i, info.physical_energy_hartree, info.normalized_weight, info.s2_expectation);
        const aim_wfn *sw = aim_gasscf_ensemble_result_state_wfn(result, i);
        char name[32];
        snprintf(name, sizeof(name), "D1_state%zu", i);
        const size_t mm = (size_t)((opt.london ? 4 : 1) * n) * (size_t)((opt.london ? 4 : 1) * n);
        if (sw && sw->mag_response) ok = ok && write_f64(dir, name, sw->mag_response->D1, 3u * mm);
    }
    ok = ok && write_f64(dir, "E_states", energies, ns);
    const aim_wfn *agg = aim_gasscf_ensemble_result_aggregate_wfn(result);
    if (agg && agg->mag_response) {
        const size_t mm = (size_t)((opt.london ? 4 : 1) * n) * (size_t)((opt.london ? 4 : 1) * n);
        ok = ok && write_f64(dir, "D1_sa", agg->mag_response->D1, 3u * mm) && write_f64(dir, "chi_sa", agg->mag_response->chi, 9);
    }
    if (agg && getenv("AIM_DUMP_CONSUMER")) {
        const double c2 = fam.c_au * fam.c_au;
        printf("  engine chi (Dalton au = chi c^2): xx %.6f yy %.6f zz %.6f  iso %.6f\n", agg->mag_response->chi[0] * c2,
               agg->mag_response->chi[4] * c2, agg->mag_response->chi[8] * c2,
               (agg->mag_response->chi[0] + agg->mag_response->chi[4] + agg->mag_response->chi[8]) * c2 / 3.0);
        aim_magnetic_atom_result at[3];
        aim_magnetic_response_report mr;
        double mat[9];
        memset(at, 0, sizeof(at));
        const int32_t crc = aim_eval_magnetic_response(ctx, agg, at, mat, &mr);
        if (crc != AIM_OK) printf("  consumer failed: %d\n", (int)crc);
        else {
            printf("  consumer: chi_iso %.6f  chi_zz %.6f (Dalton au)  Keith-local sum %.6f  flux-corr %.6f  closure %.2e  curvature min %.5f (%d negative)\n",
                   mr.chi_iso_mol_au * c2, mr.chi_zz_mol_au * c2, mr.chi_iso_keith_local_sum_au * c2, mr.chi_iso_flux_corr_sum_au * c2,
                   mr.closure_error_chi * c2, mr.smallest_rotation_curvature_ha, (int)mr.n_negative_rotation_curvatures);
            for (int32_t a = 0; a < c->nat; ++a)
                printf("  atom %d: sigma_iso %.4f ppm (intra %.4f, neighbours %.4f)\n", (int)a, at[a].nmr_sigma_iso_ppm,
                       at[a].nmr_sigma_intra_basin_ppm, at[a].nmr_sigma_neighbor_flux_ppm);
        }
    }
    if (getenv("AIM_DUMP_ELECTRIC")) {
        aim_gasscf_electric_state estates[4];
        aim_gasscf_electric_report erep;
        aim_gasscf_ensemble_report esolve;
        memset(estates, 0, sizeof(estates));
        aim_gasscf_ensemble_result *eres = aim_wfn_run_gasscf_ensemble_electric(ctx, w, spec, c->n_states, estates, &erep, &esolve);
        if (!eres) printf("  electric response failed: status %d %s | %s\n", (int)erep.status, esolve.detail, aim_last_error_detail());
        else {
            printf("  electric CP: alpha_xx %.9f alpha_yy %.9f alpha_zz %.9f  pairs %d negative curvatures %d  residual %.1e  E %.12f\n",
                   erep.polarizability_au[0], erep.polarizability_au[4], erep.polarizability_au[8], (int)erep.n_orbital_pairs,
                   (int)erep.negative_orbital_curvatures, erep.max_equation_residual, esolve.aggregate_energy_hartree);
            aim_gasscf_ensemble_result_destroy(eres);
        }
    }
    const double wts[1] = {solve.aggregate_energy_hartree};
    ok = ok && write_f64(dir, "E_agg", wts, 1);
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_axial_orbitals_destroy(plan);
    aim_london_family_destroy(&fam);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    free(energies);
    return ok ? 0 : 1;
}
