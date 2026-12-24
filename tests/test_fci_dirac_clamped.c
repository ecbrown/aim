/*
 * Clamped one-electron Dirac FCI (the J^0 corner): classical nuclei, the no-pair restricted-kinetic-balance spinor span,
 * a static electric field on all four components, the four-component state exported for `aim run`.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

static const double pi = 3.14159265358979323846;
static const double proton_mass = AIM_M_PROTON_AU;

#define CHECK(test, description) do {                                   \
    if (!(test)) {                                                      \
        fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, description); \
        goto cleanup;                                                   \
    }                                                                   \
} while (0)

static aim_fci_config clamped_config(const char *basis, double c, int rel, int roots)
{
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = basis;
    cfg.net_charge = 0;
    cfg.multiplicity = 2;
    cfg.n_roots = roots;
    cfg.clamped_bo = 1;
    cfg.enable_neo_fci = 0;
    cfg.enable_relativistic = rel ? AIM_FCI_REL_DIRAC_COULOMB_GAUNT : AIM_FCI_REL_NONE;
    cfg.finite_nucleus = 0;
    cfg.c_au = c;
    return cfg;
}

/* the hydrogen atom, clamped: the Dirac 1s level is c^2 (sqrt(1 - 1/c^2) - 1) */
static int32_t hydrogen(aim_ctx *ctx, const char *basis, double c, int rel, int roots, aim_fci_result *out)
{
    const double charge = 1.0, origin[3] = {0.0, 0.0, 0.0};
    aim_fci_config cfg = clamped_config(basis, c, rel, roots);
    return aim_run_fci(ctx, 1, &charge, &proton_mass, origin, &cfg, out);
}

/* H2+ at R bohr along z, one electron, with a static field F_z */
static int32_t h2plus(aim_ctx *ctx, const char *basis, double R, double c, double field, int roots, aim_fci_result *out)
{
    const double z[2] = {1.0, 1.0}, m[2] = {proton_mass, proton_mass};
    const double xyz[6] = {0.0, 0.0, -0.5 * R, 0.0, 0.0, 0.5 * R};
    aim_fci_config cfg = clamped_config(basis, c, 1, roots);
    cfg.net_charge = 1;
    cfg.e_field_au[2] = field;
    return aim_run_fci(ctx, 2, z, m, xyz, &cfg, out);
}

/* The electron count of a spherical density: Simpson in x with r = x^3, which resolves the steep s primitives of the
 * epr-iii basis at the nucleus. */
static double radial_count(aim_ctx *ctx, const aim_wfn *w)
{
    enum { intervals = 4000 };
    const double xmax = cbrt(30.0), dx = xmax / intervals;
    double count = 0.0;
    for (int i = 0; i <= intervals; ++i) {
        const double x = i * dx, r = x * x * x, p[3] = {r, 0.0, 0.0};
        double rho = 0.0;
        if (aim_eval_density_batch(ctx, w, 1, p, 0, 0, &rho, NULL, NULL, NULL, NULL, NULL) != AIM_OK) return NAN;
        const int weight = i == 0 || i == intervals ? 1 : (i % 2 ? 4 : 2);
        count += (dx / 3.0) * weight * 12.0 * pi * pow(x, 8.0) * rho;
    }
    return count;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_fci_result nr = {0}, dirac = {0}, pauli = {0}, fast = {0}, slow = {0};
    aim_fci_result plus = {0}, minus = {0}, field = {0};
    aim_wfx_4c_density *loaded = NULL;
    int result = 1;
    CHECK(ctx, "create serial context");

    /* 1. The hydrogen atom against the analytic Dirac 1s level, and against the nonrelativistic control. */
    const double c = AIM_C_AU;
    const double exact_shift = c * c * (sqrt(1.0 - 1.0 / (c * c)) - 1.0) + 0.5;
    CHECK(hydrogen(ctx, "epr-iii", c, 0, 1, &nr) == AIM_OK, "nonrelativistic clamped control");
    CHECK(hydrogen(ctx, "epr-iii", c, 1, 4, &dirac) == AIM_OK, "clamped Dirac hydrogen");
    CHECK(dirac.n_roots == 4 && dirac.n_quantum_nuclei == 0 && dirac.n_alpha == -1 && dirac.n_beta == -1 &&
          dirac.root_wfn[0] && dirac.state_4c && !dirac.mc_state, "four spinor roots, a state, no quantum nuclei");
    const double shift = dirac.energies_ha[0] - nr.energies_ha[0];
    printf("H atom epr-iii: Dirac shift %.9g Ha, analytic %.9g Ha (%.3f%%), reported %.9g Ha\n",
           shift, exact_shift, 100.0 * (shift / exact_shift - 1.0), dirac.rel_energy_shift_ha);
    CHECK(shift < 0.0 && fabs(shift / exact_shift - 1.0) < 0.01,
          "the finite-c shift of the 1s level is the analytic Dirac value to 1% in this basis");
    CHECK(fabs(dirac.rel_energy_shift_ha - shift) < 1e-12, "the reported relativistic shift is the same difference");
    CHECK(fabs(dirac.energies_ha[1] - dirac.energies_ha[0]) < 1e-10 && fabs(dirac.energies_ha[3] - dirac.energies_ha[2]) < 1e-10 &&
          dirac.energies_ha[2] > dirac.energies_ha[0] + 0.1, "Kramers doublets: roots 0,1 and 2,3 are degenerate pairs");

    /* 2. The nonrelativistic limit: no small component, the energy of the Schrodinger problem in the same basis. */
    CHECK(hydrogen(ctx, "epr-iii", 1e9, 1, 2, &pauli) == AIM_OK, "Dirac route at c = 1e9");
    CHECK(fabs(pauli.energies_ha[0] - nr.energies_ha[0]) < 1e-10 && pauli.small_comp_elec == 0.0 &&
          pauli.rel_energy_shift_ha == 0.0 && !pauli.state_4c, "c >= 1e7 reproduces the Schrodinger energy, with no small component");
    CHECK(aim_fci_write_state_wfx(&pauli, 0, AIM_BINARY_DIR "/fci_dirac_clamped_none.wfx") == AIM_ERR_UNSUPPORTED,
          "the nonrelativistic limit has no four-component state to write");

    /* 3. 1/c^2 scaling of the energy shift and of the small-component weight, and unit charge of the J^0 density. */
    CHECK(hydrogen(ctx, "epr-iii", 60.0, 1, 1, &slow) == AIM_OK && hydrogen(ctx, "epr-iii", 120.0, 1, 1, &fast) == AIM_OK,
          "doubled speed of light");
    const double s60 = slow.energies_ha[0] - nr.energies_ha[0], s120 = fast.energies_ha[0] - nr.energies_ha[0];
    CHECK(fabs(s60 / s120 - 4.0) < 0.02, "the energy shift scales as 1/c^2");
    CHECK(slow.small_comp_elec > 0.0 && slow.small_comp_elec < 1e-3 &&
          fabs(slow.small_comp_elec / fast.small_comp_elec - 4.0) < 0.02, "the small-component norm scales as 1/c^2");
    CHECK(fabs(radial_count(ctx, dirac.root_wfn[0]) - 1.0) < 1e-7, "the J^0 density integrates to one electron");
    CHECK(aim_wfn_speed_of_light(dirac.root_wfn[0]) == c, "the density is stamped with its speed of light");

    /* 4. H2+ at R = 2: the shift of the independent prolate-spheroidal Dirac solver (aim_run_eto_dirac_maxwell, clamped,
     * point nuclei, c = AIM_C_AU against c = 1e8; two solves of about 15 s each, measured 2026-12-23 and stored so
     * that this test stays quick) is reproduced by the Gaussian spinor span. */
    {
        const double eto_shift = -7.36587153e-06;
        aim_fci_result gnr = {0}, grel = {0};
        const double z[2] = {1.0, 1.0}, m[2] = {proton_mass, proton_mass};
        const double xyz[6] = {0.0, 0.0, -1.0, 0.0, 0.0, 1.0};
        aim_fci_config cfg = clamped_config("epr-iii", c, 0, 1);
        cfg.net_charge = 1;
        CHECK(aim_run_fci(ctx, 2, z, m, xyz, &cfg, &gnr) == AIM_OK, "H2+ nonrelativistic");
        cfg.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
        CHECK(aim_run_fci(ctx, 2, z, m, xyz, &cfg, &grel) == AIM_OK, "H2+ Dirac");
        const double gto_shift = grel.energies_ha[0] - gnr.energies_ha[0];
        printf("H2+ R=2 shift: spinor span %.9g Ha, prolate-spheroidal Dirac %.9g Ha (%.2f%%)\n",
               gto_shift, eto_shift, 100.0 * (gto_shift / eto_shift - 1.0));
        aim_fci_result_free(&gnr);
        aim_fci_result_free(&grel);
        CHECK(gto_shift < 0.0 && fabs(gto_shift / eto_shift - 1.0) < 0.02,
              "the relativistic shift of H2+ agrees with the independent two-centre Dirac solver to 2% (finite Gaussian basis)");
    }

    /* 5. A static field acts on all four components: -dE/dF is the dipole, with both field signs on one zero-field span. */
    {
        const double F = 2e-4, h = 1e-5;
        CHECK(h2plus(ctx, "cc-pvdz", 2.0, c, F + h, 1, &plus) == AIM_OK && h2plus(ctx, "cc-pvdz", 2.0, c, F - h, 1, &minus) == AIM_OK &&
              h2plus(ctx, "cc-pvdz", 2.0, c, F, 4, &field) == AIM_OK, "H2+ in a field");
        const double mu_fd = -(plus.energies_ha[0] - minus.energies_ha[0]) / (2.0 * h);
        printf("H2+ Dirac dipole %.9g au, -dE/dF %.9g au\n", field.dipole_au[2], mu_fd);
        CHECK(fabs(field.dipole_au[2]) > 1e-4 && fabs(field.dipole_au[2] - mu_fd) < 5e-9,
              "the dipole of the J^0 density is -dE/dF (Hellmann-Feynman, four-component)");
        CHECK(field.energies_ha[0] < field.energies_ha[2] && fabs(field.energies_ha[1] - field.energies_ha[0]) < 1e-10,
              "the field keeps the Kramers degeneracy (time reversal is not broken by an electric field)");
    }

    /* 6. The exported four-component state is the state of the run: its J^0 equals the scalar handle's. */
    {
        const char *path = AIM_BINARY_DIR "/fci_dirac_clamped_h2p.wfx";
        int32_t status = AIM_ERR_ARG;
        CHECK(aim_fci_write_state_wfx(&field, 0, path) == AIM_OK, "write the four-component state");
        loaded = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &status);
        CHECK(loaded && status == AIM_OK, "the four-component loader accepts the exported state");
        const double probes[5][3] = {{0.0, 0.0, 0.0}, {0.3, -0.2, 0.9}, {0.0, 0.0, 1.0}, {-0.7, 0.4, -1.3}, {1.1, 0.2, 2.5}};
        for (int i = 0; i < 5; ++i) {
            double rho_state = 0.0, rho_scalar = 0.0;
            CHECK(aim_wfx_4c_density_eval_point(loaded, probes[i], 0, &rho_state, NULL, NULL) == AIM_OK &&
                  aim_eval_density_batch(ctx, field.root_wfn[0], 1, probes[i], 0, 0, &rho_scalar,
                                         NULL, NULL, NULL, NULL, NULL) == AIM_OK, "evaluate both densities");
            CHECK(rho_state > 0.0 && fabs(rho_state - rho_scalar) < 1e-10 * fmax(1.0, rho_scalar),
                  "J^0 of the exported spinor equals the density handle of the run");
        }
        CHECK(aim_fci_write_state_wfx(&field, 4, path) == AIM_ERR_ARG, "a root that is not in the run is refused");
    }

    /* 7. Named refusals, each with the reason of the request that the route does not carry. */
    {
        aim_fci_config cfg = clamped_config("sto-3g", c, 1, 1);
        const double z = 1.0, origin[3] = {0.0, 0.0, 0.0};
        aim_fci_result r = {0};
        cfg.b_field_au[2] = 0.1;
        CHECK(aim_run_fci(ctx, 1, &z, &proton_mass, origin, &cfg, &r) == AIM_ERR_UNSUPPORTED &&
              strstr(aim_last_error_detail(), "magnetically balanced"), "a magnetic field is refused by name");
        cfg.b_field_au[2] = 0.0;
        cfg.clamped_bo = 0;
        CHECK(aim_run_fci(ctx, 1, &z, &proton_mass, origin, &cfg, &r) == AIM_ERR_UNSUPPORTED &&
              strstr(aim_last_error_detail(), "lab-frame"), "centre-of-mass charges are refused by name");
        cfg.clamped_bo = 1;
        cfg.net_charge = -1;
        CHECK(aim_run_fci(ctx, 1, &z, &proton_mass, origin, &cfg, &r) == AIM_ERR_UNSUPPORTED &&
              strstr(aim_last_error_detail(), "one-electron"), "two electrons are refused by name");
    }
    result = 0;
cleanup:
    aim_wfx_4c_density_destroy(loaded);
    aim_fci_result_free(&nr); aim_fci_result_free(&dirac); aim_fci_result_free(&pauli);
    aim_fci_result_free(&fast); aim_fci_result_free(&slow);
    aim_fci_result_free(&plus); aim_fci_result_free(&minus); aim_fci_result_free(&field);
    aim_ctx_destroy(ctx);
    return result;
}
