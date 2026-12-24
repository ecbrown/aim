/*
 * Tensor-product NEO-FCI of one electron and up to four quantum protons: the matrix-free Davidson route against the dense
 * route (one and two quantum nuclei), and the Td tetrahedron H4^3+ with four distinguishable protons
 * (CONVENTIONS.md Section 4.15).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static const double proton_mass = AIM_M_PROTON_AU;

#define CHECK(test, description) do {                                   \
    if (!(test)) {                                                      \
        fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, description); \
        goto cleanup;                                                   \
    }                                                                   \
} while (0)

static aim_fci_config neo_config(const char *basis, int net_charge, int solver)
{
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = basis;
    cfg.neo_basis_name = "prot-sp-iso";
    cfg.net_charge = net_charge;
    cfg.multiplicity = 2;
    cfg.n_roots = 1;
    cfg.clamped_bo = 1;
    cfg.enable_neo_fci = 1;
    cfg.neo_solver = solver;
    return cfg;
}

static void tetrahedron(double xyz[12], double edge)
{
    const double s = edge / (2.0 * sqrt(2.0));
    const double v[4][3] = {{s, s, s}, {s, -s, -s}, {-s, s, -s}, {-s, -s, s}};
    memcpy(xyz, v, sizeof(v));
}

static int32_t h4(aim_ctx *ctx, const double f[3], aim_fci_result *out)
{
    const double z[4] = {1, 1, 1, 1}, m[4] = {proton_mass, proton_mass, proton_mass, proton_mass};
    double xyz[12];
    tetrahedron(xyz, 3.2);
    aim_fci_config cfg = neo_config("cc-pvdz", 3, 0);
    if (f) memcpy(cfg.e_field_au, f, sizeof(cfg.e_field_au));
    return aim_run_fci(ctx, 4, z, m, xyz, &cfg, out);
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_fci_result dense = {0}, free_run = {0}, h = {0}, hf = {0}, three = {0}, d1 = {0}, f1 = {0};
    int result = 1;
    CHECK(ctx, "create serial context");

    /* 1. the matrix-free route is the dense route: H2+ (two quantum protons) and the H atom (one) */
    {
        const double z[2] = {1.0, 1.0}, m[2] = {proton_mass, proton_mass}, xyz[6] = {0, 0, -1.0, 0, 0, 1.0};
        aim_fci_config cfg = neo_config("cc-pvdz", 1, 0);
        cfg.e_field_au[2] = 0.003;
        CHECK(aim_run_fci(ctx, 2, z, m, xyz, &cfg, &dense) == AIM_OK, "dense two-nucleus route");
        cfg.neo_solver = 1;
        CHECK(aim_run_fci(ctx, 2, z, m, xyz, &cfg, &free_run) == AIM_OK, "matrix-free two-nucleus route");
        printf("H2+ NEO: dense %.12f, matrix-free %.12f (n_det %d), residual %.1e, site overlap %.3e\n", dense.energies_ha[0],
               free_run.energies_ha[0], (int)free_run.n_det, free_run.neo_solver_residual, free_run.nuclear_site_overlap_max);
        CHECK(dense.n_det == free_run.n_det && fabs(dense.energies_ha[0] - free_run.energies_ha[0]) < 2e-10,
              "the two routes give the same ground energy to 2e-10 Ha");
        CHECK(fabs(dense.electronic_kinetic_ha - free_run.electronic_kinetic_ha) < 1e-8 &&
              fabs(dense.nuclear_kinetic_ha - free_run.nuclear_kinetic_ha) < 1e-8 &&
              fabs(dense.dipole_au[2] - free_run.dipole_au[2]) < 1e-8 &&
              fabs(dense.nuclear_species_kinetic_ha[1] - free_run.nuclear_species_kinetic_all_ha[1]) < 1e-8,
              "kinetic energies and dipole agree");
        const double probes[3][3] = {{0.1, -0.2, 0.3}, {0.0, 0.0, 1.0}, {0.9, 0.4, -1.4}};
        for (int i = 0; i < 3; ++i) {
            double rd = 0.0, rf = 0.0;
            CHECK(aim_eval_density_batch(ctx, dense.root_wfn[0], 1, probes[i], 0, 0, &rd, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                  aim_eval_density_batch(ctx, free_run.root_wfn[0], 1, probes[i], 0, 0, &rf, NULL, NULL, NULL, NULL, NULL) == AIM_OK,
                  "electronic densities");
            CHECK(fabs(rd - rf) < 1e-8 * fmax(1.0, rd), "the electronic densities agree");
        }
        const double zh = 1.0, o[3] = {0, 0, 0};
        aim_fci_config c1 = neo_config("cc-pvdz", 0, 0);
        CHECK(aim_run_fci(ctx, 1, &zh, &proton_mass, o, &c1, &d1) == AIM_OK, "dense one-nucleus route");
        c1.neo_solver = 1;
        CHECK(aim_run_fci(ctx, 1, &zh, &proton_mass, o, &c1, &f1) == AIM_OK, "matrix-free one-nucleus route");
        CHECK(fabs(d1.energies_ha[0] - f1.energies_ha[0]) < 2e-10, "one quantum nucleus: the routes agree");
    }

    /* 2. H4^3+: one electron, four distinguishable protons, dimension n_mo * 4^4 */
    CHECK(h4(ctx, NULL, &h) == AIM_OK, "four-proton NEO-FCI");
    printf("H4^3+ NEO (nonrelativistic): n_det %d, E0 = %.10f Ha, T_e %.8f, T_nuc (4) = %.8f %.8f %.8f %.8f, residual %.1e,"
           " max inter-site overlap %.3e\n", (int)h.n_det, h.energies_ha[0], h.electronic_kinetic_ha,
           h.nuclear_species_kinetic_all_ha[0], h.nuclear_species_kinetic_all_ha[1], h.nuclear_species_kinetic_all_ha[2],
           h.nuclear_species_kinetic_all_ha[3], h.neo_solver_residual, h.nuclear_site_overlap_max);
    CHECK(h.n_quantum_nuclei == 4 && h.mc_state && h.root_wfn[0], "four species and an MC state");
    CHECK(h.n_det % 4 == 0 && h.n_det >= 4 * 4 * 4 * 4, "the dimension is a multiple of 4^4");
    CHECK(h.neo_solver_residual < 1e-8, "the iteration converged to a residual below 1e-8");
    aim_mc_state_info info;
    CHECK(aim_mc_state_get_info(h.mc_state, &info) == AIM_OK && info.n_quantum_species == 4 && info.total_species == 5,
          "an electron and four quantum nuclei");
    for (int s = 1; s < 4; ++s)
        CHECK(fabs(h.nuclear_species_kinetic_all_ha[s] - h.nuclear_species_kinetic_all_ha[0]) < 1e-7,
              "the four protons are equivalent in Td: equal kinetic energies");
    CHECK(h.nuclear_site_overlap_max > 0.0 && h.nuclear_site_overlap_max < 1e-6,
          "the Hartree product of sites leaves out an exchange bounded by the inter-site overlap");
    {
        /* Td symmetry of the electronic density: the images of one point under the S4 about z and a C3 about (111) */
        const double p[3] = {0.31, -0.22, 0.47}, s4[3] = {0.22, 0.31, -0.47}, c3[3] = {0.47, 0.31, -0.22};
        double r0 = 0.0, r1 = 0.0, r2 = 0.0;
        CHECK(aim_eval_density_batch(ctx, h.root_wfn[0], 1, p, 0, 0, &r0, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
              aim_eval_density_batch(ctx, h.root_wfn[0], 1, s4, 0, 0, &r1, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
              aim_eval_density_batch(ctx, h.root_wfn[0], 1, c3, 0, 0, &r2, NULL, NULL, NULL, NULL, NULL) == AIM_OK, "densities");
        CHECK(fabs(r0 - r1) < 1e-8 * r0 && fabs(r0 - r2) < 1e-8 * r0, "the electronic density has the Td symmetry of the state");
    }
    /* a field along a C3 axis keeps the three protons on the other vertices equivalent */
    {
        const double f[3] = {1e-3, 1e-3, 1e-3};
        CHECK(h4(ctx, f, &hf) == AIM_OK, "four-proton NEO-FCI in a field along (111)");
        const double *t = hf.nuclear_species_kinetic_all_ha;
        printf("H4^3+ NEO in F || (111): T_nuc %.9f %.9f %.9f %.9f, E0 %.10f\n", t[0], t[1], t[2], t[3], hf.energies_ha[0]);
        int equal = 0;
        for (int a = 0; a < 4; ++a) {
            int n = 0;
            for (int b = 0; b < 4; ++b) if (fabs(t[a] - t[b]) < 1e-7) ++n;
            if (n == 3) ++equal;
        }
        CHECK(equal == 3, "the field along C3 leaves three equivalent protons and one distinct");
        CHECK(hf.energies_ha[0] < h.energies_ha[0], "the field lowers the energy (polarization)");
    }

    /* 3. three quantum nuclei: the first three Z = 1 atoms; the fourth stays classical, so the molecule has 4 atoms but
     * only three of them are quantum when the route is asked for three: use a linear H3^2+ */
    {
        const double z[3] = {1.0, 1.0, 1.0}, m[3] = {proton_mass, proton_mass, proton_mass};
        const double xyz[9] = {0, 0, -2.0, 0, 0, 0, 0, 0, 2.0};
        aim_fci_config cfg = neo_config("cc-pvdz", 2, 0);
        CHECK(aim_run_fci(ctx, 3, z, m, xyz, &cfg, &three) == AIM_OK && three.n_quantum_nuclei == 3, "three quantum nuclei");
        printf("H3^2+ linear NEO: n_det %d, E0 = %.10f Ha\n", (int)three.n_det, three.energies_ha[0]);
        CHECK(fabs(three.nuclear_species_kinetic_all_ha[0] - three.nuclear_species_kinetic_all_ha[2]) < 1e-7,
              "the end protons of the linear molecule are equivalent");
    }

    /* 4. the relativistic Dirac-Coulomb-Gaunt route: the dense Hamiltonian (dimension 256) against the matrix-free one, at a
     * speed of light where the Gaunt splitting of the nuclear-spin cluster is resolved; then three Dirac protons (2048) */
    {
        const double z[2] = {1.0, 1.0}, m[2] = {proton_mass, proton_mass}, xyz[6] = {0, 0, -1.0, 0, 0, 1.0};
        aim_fci_config cfg = neo_config("sto-3g", 1, 0);
        cfg.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
        cfg.c_au = 40.0;
        cfg.finite_nucleus = 0;
        cfg.n_roots = 1;
        aim_fci_result rd = {0}, rf = {0};
        CHECK(aim_run_fci(ctx, 2, z, m, xyz, &cfg, &rd) == AIM_OK, "dense Dirac-Coulomb-Gaunt NEO-FCI");
        cfg.neo_solver = 1;
        CHECK(aim_run_fci(ctx, 2, z, m, xyz, &cfg, &rf) == AIM_OK, "matrix-free Dirac-Coulomb-Gaunt NEO-FCI");
        printf("H2+ Dirac NEO (sto-3g, c=40): dense %.12f, matrix-free %.12f (n_det %d, residual %.1e)\n", rd.energies_ha[0],
               rf.energies_ha[0], (int)rf.n_det, rf.neo_solver_residual);
        CHECK(rd.n_det == rf.n_det && fabs(rd.energies_ha[0] - rf.energies_ha[0]) < 1e-9,
              "the dense and matrix-free relativistic routes give the same ground energy to 1e-9 Ha");
        CHECK(fabs(rd.small_comp_elec - rf.small_comp_elec) < 1e-8 && fabs(rd.nuclear_kinetic_ha - rf.nuclear_kinetic_ha) < 1e-7,
              "small-component weight and nuclear kinetic energy agree");
        /* the Breit retardation on the same pair kernels: a small shift, the same in the two solvers */
        aim_fci_result bd = {0}, bf = {0};
        cfg.neo_solver = 0;
        cfg.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_BREIT;
        CHECK(aim_run_fci(ctx, 2, z, m, xyz, &cfg, &bd) == AIM_OK, "dense Dirac-Coulomb-Breit NEO-FCI");
        cfg.neo_solver = 1;
        CHECK(aim_run_fci(ctx, 2, z, m, xyz, &cfg, &bf) == AIM_OK, "matrix-free Dirac-Coulomb-Breit NEO-FCI");
        const double breit_shift = bd.energies_ha[0] - rd.energies_ha[0];
        printf("H2+ Dirac NEO (sto-3g, c=40): Breit retardation shifts the energy by %.3e Ha\n", breit_shift);
        CHECK(fabs(bd.energies_ha[0] - bf.energies_ha[0]) < 1e-9, "the Breit energy agrees between the dense and matrix-free routes");
        CHECK(fabs(breit_shift) > 1e-10 && fabs(breit_shift) < 1e-6, "the retardation is a small, nonzero term (order alpha^2 of the Gaunt term)");
        aim_fci_result_free(&bd); aim_fci_result_free(&bf);
        aim_fci_result_free(&rd); aim_fci_result_free(&rf);
        /* the retardation is an order 1/c^2 operator (it is part of the Breit interaction of the electron-proton and the
         * proton-proton pairs, each with its product of charges), and a heavier nucleus moves less: the shift falls with c
         * as 1/c^2, and with the mass of the nuclei as 1/M */
        double shift[3];
        const double speeds[3] = {40.0, 80.0, 40.0}, mass_scale[3] = {1.0, 1.0, 10.0};
        for (int ic = 0; ic < 3; ++ic) {
            aim_fci_config cc = cfg;
            cc.neo_solver = 0;
            cc.c_au = speeds[ic];
            const double mh[2] = {proton_mass * mass_scale[ic], proton_mass * mass_scale[ic]};
            aim_fci_result g = {0}, b = {0};
            cc.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
            CHECK(aim_run_fci(ctx, 2, z, mh, xyz, &cc, &g) == AIM_OK, "Dirac-Coulomb-Gaunt reference of the retardation scaling");
            cc.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_BREIT;
            CHECK(aim_run_fci(ctx, 2, z, mh, xyz, &cc, &b) == AIM_OK, "Dirac-Coulomb-Breit of the retardation scaling");
            shift[ic] = b.energies_ha[0] - g.energies_ha[0];
            aim_fci_result_free(&g);
            aim_fci_result_free(&b);
        }
        printf("H2+ Dirac NEO Breit retardation shift: c=40 %.4e, c=80 %.4e (ratio %.3f), c=40 with 10 M %.4e (ratio %.3f)\n",
               shift[0], shift[1], shift[0] / shift[1], shift[2], shift[0] / shift[2]);
        CHECK(fabs(shift[0] / shift[1] - 4.0) < 0.15, "the retardation shift scales as 1/c^2");
        CHECK(shift[0] / shift[2] > 3.0 && shift[0] / shift[2] < 30.0, "the retardation shift falls with the nuclear mass");
        const double z3[3] = {1.0, 1.0, 1.0}, m3[3] = {proton_mass, proton_mass, proton_mass};
        const double x3[9] = {0, 0, -2.0, 0, 0, 0, 0, 0, 2.0};
        aim_fci_config c3 = neo_config("sto-3g", 2, 0);
        c3.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
        c3.c_au = 40.0;
        c3.finite_nucleus = 0;
        c3.n_roots = 1;
        aim_fci_result r3 = {0};
        CHECK(aim_run_fci(ctx, 3, z3, m3, x3, &c3, &r3) == AIM_OK && r3.n_quantum_nuclei == 3 && r3.mc_state, "three Dirac protons");
        printf("H3^2+ Dirac NEO (sto-3g, c=40): n_det %d, E0 %.10f, small(e) %.3e, residual %.1e\n", (int)r3.n_det, r3.energies_ha[0],
               r3.small_comp_elec, r3.neo_solver_residual);
        CHECK(r3.n_det == 6 * 8 * 8 * 8 && r3.small_comp_elec > 0.0 && r3.neo_solver_residual < 1e-6, "dimension and convergence of the three-proton space");
        aim_mc_state_info i3;
        CHECK(aim_mc_state_get_info(r3.mc_state, &i3) == AIM_OK && i3.total_species == 4, "an electron and three nuclei in the MC state");
        CHECK(fabs(r3.nuclear_species_kinetic_all_ha[0] - r3.nuclear_species_kinetic_all_ha[2]) < 1e-6, "the end protons are equivalent");
        aim_fci_result_free(&r3);
    }

    /* 5. the guard: a product space whose vectors would pass the cap is refused before any integral */
    {
        const double z[4] = {1, 1, 1, 1}, m[4] = {proton_mass, proton_mass, proton_mass, proton_mass};
        double xyz[12];
        tetrahedron(xyz, 3.2);
        aim_fci_config cfg = neo_config("cc-pvdz", 3, 0);
        cfg.neo_basis_name = "prot-pb4-d";
        aim_fci_result r = {0};
        CHECK(aim_run_fci(ctx, 4, z, m, xyz, &cfg, &r) == AIM_ERR_RANGE && strstr(aim_last_error_detail(), "cap 4 GB"),
              "a space of 20 x 23^4 elements is refused by name against the 4 GB rule");
    }

    /* 6. five quantum protons are refused by name */
    {
        const double z[5] = {1, 1, 1, 1, 1}, m[5] = {proton_mass, proton_mass, proton_mass, proton_mass, proton_mass};
        const double xyz[15] = {0, 0, 0, 3, 0, 0, 0, 3, 0, 0, 0, 3, 3, 3, 3};
        aim_fci_config cfg = neo_config("sto-3g", 4, 0);
        aim_fci_result r = {0};
        CHECK(aim_run_fci(ctx, 5, z, m, xyz, &cfg, &r) == AIM_ERR_UNSUPPORTED && strstr(aim_last_error_detail(), "at most 4 quantum nuclei"),
              "five quantum protons are refused by name");
    }
    result = 0;
cleanup:
    aim_fci_result_free(&dense); aim_fci_result_free(&free_run); aim_fci_result_free(&h); aim_fci_result_free(&hf);
    aim_fci_result_free(&three); aim_fci_result_free(&d1); aim_fci_result_free(&f1);
    aim_ctx_destroy(ctx);
    return result;
}
