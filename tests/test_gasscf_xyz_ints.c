/*
 * test_gasscf_xyz_ints.c — Verifies Flexible .xyz Parser (0/1/2/N comment lines),
 *                          Scoured Integral Operator Catalog + MVD Relativistic 1e + Energy Recomputation,
 *                          and Basis-Agnostic AIM-Guided GASSCF Active-Space Selection (HF & Atomless).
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

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!expect(ctx != NULL, "create context")) return 1;

    /* 1. Flexible .xyz parser across 0, 1, 2, and 4 comment/header lines + units + isotopes */
    static const char *const xyz_0 = "H 0.0 0.0 0.0\nH 0.0 0.0 0.74\n";
    static const char *const xyz_1 = "2\nH 0.0 0.0 0.0\nH 0.0 0.0 0.74\n";
    static const char *const xyz_2 = "2\ncharge=0 mult=1 HF molecule\nH 0.0 0.0 0.0\nF 0.0 0.0 0.92\n";
    static const char *const xyz_4 =
        "2\n# Comment line 1\n# Comment line 2 (bohr)\n# Comment line 3 charge=1 mult=2\nH 0.0 0.0 -1.0\nD 0.0 0.0 1.0\n";

    aim_xyz_geometry g0, g1, g2, g4;
    if (!expect(aim_xyz_parse_buffer(xyz_0, strlen(xyz_0), 0, &g0) == AIM_OK && g0.n_atoms == 2 && !g0.units_were_bohr &&
                g0.multiplicity == 0 &&
                fabs(g0.atom_xyz_bohr[5] - 0.74 * AIM_ANGSTROM_TO_BOHR) < 1e-10,
                "0-header .xyz converts Angstroms to Bohr")) {
        return 1;
    }
    if (!expect(aim_xyz_parse_buffer(xyz_1, strlen(xyz_1), 0, &g1) == AIM_OK && g1.n_atoms == 2 &&
                fabs(g1.atom_xyz_bohr[5] - g0.atom_xyz_bohr[5]) < 1e-12,
                "1-header .xyz parses cleanly")) {
        return 1;
    }
    if (!expect(aim_xyz_parse_buffer(xyz_2, strlen(xyz_2), 0, &g2) == AIM_OK &&
                g2.multiplicity == 1 && fabs(g2.atomic_Z[0] - 1.0) < 1e-12 && fabs(g2.atomic_Z[1] - 9.0) < 1e-12 && isnan(g2.nuclear_mass_au[1]),
                "standard 2-line .xyz parses H + F")) {
        return 1;
    }
    if (!expect(aim_xyz_parse_buffer(xyz_4, strlen(xyz_4), 0, &g4) == AIM_OK &&
                g4.units_were_bohr == 1 && g4.net_charge == 1 && g4.multiplicity == 2 &&
                fabs(g4.atom_xyz_bohr[5] - 1.0) < 1e-12 && g4.nuclear_mass_au[1] > 3600.0,
                "4-header-line .xyz parses bohr units, charge, mult, and D isotope mass")) {
        return 1;
    }
    const char oversized[] = "1\ncharge=4294967296\nH 0 0 0\n";
    aim_xyz_geometry invalid;
    if (!expect(aim_xyz_parse_buffer(oversized, sizeof(oversized)-1u, 0, &invalid) == AIM_ERR_PARSE,
                "out-of-range XYZ charge is rejected")) return 1;
    aim_xyz_geometry_free(&g0);
    aim_xyz_geometry_free(&g1);
    aim_xyz_geometry_free(&g2);
    aim_xyz_geometry_free(&g4);

    /* 2. Integral inventory, MD multipole/momentum/rel_scalar & energy recomputation */
    if (!expect(aim_ints_operator_count() >= 20, "scoured operator catalog contains >= 20 operators")) return 1;
    aim_int_operator_info op0;
    if (!expect(aim_ints_operator_get(0, &op0) == AIM_OK && strcmp(op0.id, "overlap") == 0, "query operator 0")) {
        return 1;
    }

    const double z_h2[2] = {1.0, 1.0};
    const double x_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    double e_scf = 0.0;
    aim_wfn *w_h2 = aim_wfn_from_geometry(ctx, 2, z_h2, x_h2, 0, 1, &e_scf);
    if (!expect(w_h2 != NULL, "SCF H2")) return 1;

    aim_energy_breakdown eb;
    aim_ints *cached = aim_ints_create(w_h2);
    if (!expect(cached && aim_recompute_total_energy(ctx, w_h2, cached, &eb) == AIM_OK &&
                fabs(eb.e_total - e_scf) < 1e-8 && eb.e_mvd_rel_corr < 0.0,
                "recomputed E_total matches SCF energy within 1e-8 Ha with negative MVD correction")) {
        return 1;
    }
    const double displaced[6] = {0,0,-0.8,0,0,0.8};
    aim_wfn *stretched = aim_wfn_from_geometry(ctx, 2, z_h2, displaced, 0, 1, NULL);
    if (!expect(stretched && aim_recompute_total_energy(ctx, stretched, cached, &eb) == AIM_ERR_ARG,
                "a cached integral handle with the same AO count must match the molecular geometry")) return 1;
    aim_wfn_destroy(stretched);
    aim_ints_destroy(cached);
    const int32_t shell_at[2] = {0,1}, angular[2] = {0,0}, nprim[2] = {1,1};
    const double exponents[2] = {.8,1.2}, other_exponents[2] = {.8,1.5};
    const double coefficient[2] = {1,1}, occ_one = 1.0, c_one[2] = {1,0};
    aim_wfn *basis = aim_wfn_create_gto(2, z_h2, x_h2, 2, shell_at, angular, nprim, other_exponents,
                                        coefficient, 1, 1, 1, &occ_one, c_one);
    cached = aim_ints_create(basis);
    aim_wfn *recontracted = aim_wfn_create_gto(2, z_h2, x_h2, 2, shell_at, angular, nprim, exponents,
                                                coefficient, 1, 1, 1, &occ_one, c_one);
    if (!expect(cached && recontracted && aim_wfn_nao(recontracted) == aim_ints_nao(cached) &&
                aim_recompute_total_energy(ctx, recontracted, cached, &eb) == AIM_ERR_ARG,
                "cached integrals must match the contracted functions at each center")) return 1;
    aim_wfn_destroy(recontracted);
    aim_wfn_destroy(basis);
    aim_ints_destroy(cached);
    /* For a normalized s Gaussian exp(-alpha r^2), <p^4> = 15 alpha^2
     * and the point Darwin term is pi Z |phi(0)|^2/(2 c^2). */
    for (int sign = -1; sign <= 1; sign += 2) {
        double z = sign, center[3] = {0,0,0}, mv, dw;
        aim_wfn *atom = aim_wfn_create_gto(1, &z, center, 1, shell_at, angular, nprim, exponents,
                                           coefficient, 1, 1, 1, &occ_one, c_one);
        double c2 = AIM_C_AU * AIM_C_AU, pi = acos(-1.0);
        if (!expect(atom && aim_md_int1e_rel_scalar(atom, &mv, &dw) == AIM_OK &&
                    fabs(c2 * mv + 15.0 * exponents[0] * exponents[0] / 8.0) < 1e-11 &&
                    fabs(c2 * dw - .5 * pi * z * pow(2.0 * exponents[0] / pi, 1.5)) < 1e-11,
                    "signed Coulomb Darwin and mass-velocity integrals of a normalized s Gaussian")) return 1;
        aim_wfn_destroy(atom);
    }

    int32_t nao = aim_wfn_nao(w_h2);
    double *dip = (double *)calloc((size_t)(3 * nao * nao), sizeof(double));
    double *quad = (double *)calloc((size_t)(6 * nao * nao), sizeof(double));
    double *lin = (double *)calloc((size_t)(3 * nao * nao), sizeof(double));
    double *ang = (double *)calloc((size_t)(3 * nao * nao), sizeof(double));
    const double origin[3] = {0.0, 0.0, 0.0};
    const double invalid_origin[3] = {0.0, NAN, 0.0};
    if (!expect(aim_md_int1e_multipole(w_h2, invalid_origin, 1, dip, NULL) == AIM_ERR_ARG &&
                aim_md_int1e_momentum(w_h2, invalid_origin, NULL, ang) == AIM_ERR_ARG,
                "integral moments require a finite coordinate origin")) return 1;
    if (!expect(dip && quad && lin && ang &&
                aim_md_int1e_multipole(w_h2, origin, 2, dip, quad) == AIM_OK &&
                aim_md_int1e_momentum(w_h2, origin, lin, ang) == AIM_OK,
                "compute MD multipole and momentum matrices")) {
        return 1;
    }
    free(dip); free(quad); free(lin); free(ang);
    /* The net charge controls how the absolute dipole transforms. */
    const double displaced_origin[3] = {3.0, -2.0, 11.0};
    double mu0[3], mud[3];
    if (!expect(aim_md_molecular_dipole(w_h2, origin, mu0) == AIM_OK &&
                aim_md_molecular_dipole(w_h2, displaced_origin, mud) == AIM_OK &&
                fabs(mu0[2]) < 1e-10 && fabs(mud[2] - mu0[2]) < 1e-10,
                "neutral H2 dipole at two origins")) return 1;
    aim_wfn *w_ion = aim_wfn_from_geometry(ctx, 2, z_h2, x_h2, 1, 2, NULL);
    if (!expect(w_ion != NULL && aim_md_molecular_dipole(w_ion, origin, mu0) == AIM_OK &&
                aim_md_molecular_dipole(w_ion, displaced_origin, mud) == AIM_OK,
                "evaluate the charged molecule at two origins")) return 1;
    for (int axis = 0; axis < 3; ++axis) {
        if (!expect(fabs(mud[axis] - mu0[axis] + displaced_origin[axis]) < 1e-10,
                    "H2+ dipole shifts by minus Q times the origin displacement")) return 1;
    }
    if (!expect(aim_recompute_total_energy(ctx, w_ion, NULL, &eb) == AIM_OK && fabs(eb.e_2e) < 1e-12,
                "one-electron H2+ has no electron-electron self energy")) return 1;
    const double field[3] = {0.0, 0.0, 0.01};
    double field_energy;
    aim_wfn *polarized = aim_wfn_from_geometry_field(ctx, 2, z_h2, x_h2, 1, 2, field, &field_energy);
    if (!expect(polarized && aim_recompute_total_energy(ctx, polarized, NULL, &eb) == AIM_OK &&
                fabs(eb.e_total - field_energy) < 1e-9 && eb.e_uniform_electric < 0.0,
                "uniform-field energy recomputation includes electron and nuclear dipoles")) return 1;
    aim_wfn_destroy(polarized);
    aim_wfn_destroy(w_ion);
    aim_wfn_destroy(w_h2);

    /* 3. AIM-guided GASSCF active-space selector on compact HF (selecting fluorine basin #2) */
    const double z_hf[2] = {1.0, 9.0};
    const double x_hf[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.73};
    char sym_mode_error[256] = {0};
    if (!expect(aim_ctx_set_param_str(ctx, "sym.mode", "off", sym_mode_error,
                                      (int32_t)sizeof(sym_mode_error)) == AIM_OK,
                "select an explicit C1 HF seed for the symmetry-broken code-test basis")) return 1;
    double e_hf = 0.0;
    aim_wfn *w_hf = aim_wfn_from_geometry(ctx, 2, z_hf, x_hf, 0, 1, &e_hf);
    sym_mode_error[0] = '\0';
    if (!expect(aim_ctx_set_param_str(ctx, "sym.mode", "auto", sym_mode_error,
                                      (int32_t)sizeof(sym_mode_error)) == AIM_OK,
                "restore AUTO symmetry before the GASSCF active-space selector")) return 1;
    if (!expect(w_hf != NULL, "SCF HF for GASSCF")) return 1;
    if (!expect(aim_wfn_nao(w_hf) == 22 && fabs(aim_wfn_nelec(w_hf) - 10.0) < 1e-12 &&
                fabs(e_hf + 94.817723614961210) < 1e-8,
                "C1 HF seed matches the expected 10-electron, 22-AO broken-symmetry code-basis state")) return 1;

    const int32_t sel_f[1] = {2};
    aim_gasscf_plan plan;
    aim_gasscf_orbital_entry orbs[32];
    if (!expect(aim_select_gasscf_active_space(ctx, w_hf, 1, sel_f, 4, "dirac", &plan, 32, orbs) == AIM_OK &&
                plan.n_active_orb >= 2 && plan.n_active_elec >= 2 &&
                plan.target_electron_sum > 8.5 && strstr(plan.deck_snippet, ".GAS SHELLS") != NULL,
                "AIM real-space basin GASSCF selects active orbitals on HF fluorine basin")) {
        return 1;
    }
    int virtual_in_basin = 0;
    for (int32_t i = 0; i < plan.n_orb; ++i) {
        if (orbs[i].occupation == 0.0 && orbs[i].target_basin_weight > 0.0) virtual_in_basin = 1;
    }
    if (!expect(virtual_in_basin, "zero-occupation orbitals have real-space basin weights")) return 1;
    aim_wfn_destroy(w_hf);

    aim_ctx_destroy(ctx);
    printf("PASS: Flexible .xyz (0/1/2/4 headers), integral inventory + E_tot recomputation, and AIM GASSCF verified.\n");
    return 0;
}
