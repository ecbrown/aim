/*
 * One-electron clamped nonrelativistic FCI in a uniform magnetic field with London (GIAO) orbitals
 * (CONVENTIONS.md Sections 4.12 and 4.15): the overlap, the kinetic energy of the mechanical momentum, the nuclear
 * attraction and the position operator of the phased functions, solved in the complex canonically orthonormalized span.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static const double pi = 3.14159265358979323846;
static const double proton_mass = AIM_M_PROTON_AU;

#define CHECK(test, description) do {                                   \
    if (!(test)) {                                                      \
        fprintf(stderr, "%s:%d: %s\n", __FILE__, __LINE__, description); \
        goto cleanup;                                                   \
    }                                                                   \
} while (0)

static aim_fci_config base_config(const char *basis, int net_charge)
{
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = basis;
    cfg.net_charge = net_charge;
    cfg.multiplicity = 2;
    cfg.n_roots = 1;
    cfg.clamped_bo = 1;
    return cfg;
}

/* Td H4^3+ with edge 3.2 bohr: the vertices (+-s, +-s, +-s) with an even number of minus signs, s = edge / (2 sqrt 2) */
static void tetrahedron(double xyz[12])
{
    const double s = 3.2 / (2.0 * sqrt(2.0));
    const double v[4][3] = {{s, s, s}, {s, -s, -s}, {-s, s, -s}, {-s, -s, s}};
    memcpy(xyz, v, sizeof(v));
}

static int32_t h4(aim_ctx *ctx, const double b[3], const double origin[3], const double f[3], aim_fci_result *out)
{
    const double z[4] = {1, 1, 1, 1}, m[4] = {proton_mass, proton_mass, proton_mass, proton_mass};
    double xyz[12];
    tetrahedron(xyz);
    aim_fci_config cfg = base_config("cc-pvdz", 3);
    if (b) memcpy(cfg.b_field_au, b, sizeof(cfg.b_field_au));
    if (origin) memcpy(cfg.gauge_origin_bohr, origin, sizeof(cfg.gauge_origin_bohr));
    if (f) memcpy(cfg.e_field_au, f, sizeof(cfg.e_field_au));
    return aim_run_fci(ctx, 4, z, m, xyz, &cfg, out);
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_fci_result zero = {0}, tiny = {0}, a = {0}, b = {0}, plus = {0}, minus = {0}, mid = {0};
    aim_fci_result atom0 = {0}, atomb = {0};
    int result = 1;
    CHECK(ctx, "create serial context");

    /* 1. B -> 0: the London integrals reduce to the field-free ones (overlap, kinetic, nuclear attraction by the
     * quadrature of the Coulomb kernel, position) and the energy is the Schrodinger one plus the spin Zeeman -|B|/2. */
    const double btiny[3] = {2e-6, -1e-6, 2e-6}; /* |B| = 3e-6 */
    CHECK(h4(ctx, NULL, NULL, NULL, &zero) == AIM_OK && h4(ctx, btiny, NULL, NULL, &tiny) == AIM_OK, "H4 with and without a field");
    const double bn = sqrt(btiny[0] * btiny[0] + btiny[1] * btiny[1] + btiny[2] * btiny[2]);
    const double parity = tiny.energies_ha[0] - zero.energies_ha[0] + 0.5 * bn;
    printf("H4^3+ B->0: E(B)-E(0)+|B|/2 = %.3e Ha (the diamagnetic term is O(B^2) = %.1e)\n", parity, bn * bn);
    CHECK(fabs(parity) < 5e-11, "the London energy at a vanishing field is the Schrodinger energy, to 5e-11 Ha");
    CHECK(fabs(tiny.cusp_slope_ratio - zero.cusp_slope_ratio) < 1e-4 && tiny.root_wfn[0], "the London density keeps the cusp");

    /* 2. gauge-origin independence: an oblique, strong field and an origin far from the molecule */
    {
        const double bf[3] = {0.07, -0.11, 0.23}, o1[3] = {0, 0, 0}, o2[3] = {3.7, -2.1, 1.3};
        CHECK(h4(ctx, bf, o1, NULL, &a) == AIM_OK && h4(ctx, bf, o2, NULL, &b) == AIM_OK, "two gauge origins");
        printf("H4^3+ oblique B: E = %.12f, shifted origin %.12f (diff %.2e)\n",
               a.energies_ha[0], b.energies_ha[0], a.energies_ha[0] - b.energies_ha[0]);
        CHECK(fabs(a.energies_ha[0] - b.energies_ha[0]) < 1e-10, "the energy does not depend on the gauge origin");
        const double probes[4][3] = {{0.2, -0.3, 0.4}, {1.5, 1.4, 1.6}, {-0.8, 2.1, -1.2}, {4.0, 0.0, 1.0}};
        for (int i = 0; i < 4; ++i) {
            double ra = 0.0, rb = 0.0;
            CHECK(aim_eval_density_batch(ctx, a.root_wfn[0], 1, probes[i], 0, 0, &ra, NULL, NULL, NULL, NULL, NULL) == AIM_OK &&
                  aim_eval_density_batch(ctx, b.root_wfn[0], 1, probes[i], 0, 0, &rb, NULL, NULL, NULL, NULL, NULL) == AIM_OK,
                  "London densities");
            CHECK(ra > 0.0 && fabs(ra - rb) < 1e-9 * fmax(1.0, ra), "the density does not depend on the gauge origin");
        }
        CHECK(a.energies_ha[0] - zero.energies_ha[0] + 0.5 * sqrt(0.07 * 0.07 + 0.11 * 0.11 + 0.23 * 0.23) > 0.0,
              "the orbital energy rises in a field (the diamagnetic term)");
    }

    /* 3. the diamagnetic shift of the hydrogen atom, off the gauge origin: (B^2 / 8) <x^2 + y^2> = (B^2 / 12) <r^2> */
    {
        const double charge = 1.0, where[3] = {2.3, -1.1, 0.7}, field = 0.01;
        aim_fci_config cfg = base_config("epr-iii", 0);
        CHECK(aim_run_fci(ctx, 1, &charge, &proton_mass, where, &cfg, &atom0) == AIM_OK, "hydrogen atom, field-free");
        cfg.b_field_au[2] = field;
        CHECK(aim_run_fci(ctx, 1, &charge, &proton_mass, where, &cfg, &atomb) == AIM_OK, "hydrogen atom in B_z");
        /* <r^2> about the nucleus of the field-free density: the atom is at `where`, so evaluate on a line from it */
        aim_wfn *w = atom0.root_wfn[0];
        enum { intervals = 4000 };
        const double xmax = cbrt(30.0), dx = xmax / intervals;
        double r2 = 0.0;
        for (int i = 0; i <= intervals; ++i) {
            const double x = i * dx, r = x * x * x, p[3] = {where[0] + r, where[1], where[2]};
            double rho = 0.0;
            CHECK(aim_eval_density_batch(ctx, w, 1, p, 0, 0, &rho, NULL, NULL, NULL, NULL, NULL) == AIM_OK, "density on a ray");
            const int weight = i == 0 || i == intervals ? 1 : (i % 2 ? 4 : 2);
            r2 += (dx / 3.0) * weight * 12.0 * pi * pow(x, 14.0) * rho;
        }
        const double dia = atomb.energies_ha[0] - atom0.energies_ha[0] + 0.5 * field;
        const double expected = field * field / 12.0 * r2;
        printf("H atom diamagnetic shift %.9e Ha, (B^2/12)<r^2> = %.9e Ha (<r^2> = %.6f)\n", dia, expected, r2);
        CHECK(fabs(dia / expected - 1.0) < 5e-4, "the diamagnetic energy is (B^2/8)<x^2+y^2> for an s state, off the gauge origin");
    }

    /* 4. Hellmann-Feynman with complex orbitals: -dE/dF is the dipole of the London density */
    {
        const double bf[3] = {0.05, 0.1, 0.2}, fz[3] = {0.0, 0.0, 3e-4}, fp[3] = {0.0, 0.0, 3e-4 + 1e-5}, fm[3] = {0.0, 0.0, 3e-4 - 1e-5};
        CHECK(h4(ctx, bf, NULL, fz, &mid) == AIM_OK && h4(ctx, bf, NULL, fp, &plus) == AIM_OK && h4(ctx, bf, NULL, fm, &minus) == AIM_OK,
              "H4^3+ in B and F");
        /* the tetrahedron has no dipole along z at F = 0; the field makes one: use the component along the field */
        const double mu_fd = -(plus.energies_ha[0] - minus.energies_ha[0]) / 2e-5;
        printf("H4^3+ London dipole %.9e au, -dE/dF %.9e au\n", mid.dipole_au[2], mu_fd);
        CHECK(fabs(mid.dipole_au[2] - mu_fd) < 5e-9, "the dipole of the London density is -dE/dF");
    }

    /* 5. named refusals */
    {
        const double z[2] = {1.0, 1.0}, m[2] = {proton_mass, proton_mass}, xyz[6] = {0, 0, -1, 0, 0, 1};
        aim_fci_config cfg = base_config("sto-3g", 0);
        aim_fci_result r = {0};
        cfg.b_field_au[2] = 0.1;
        CHECK(aim_run_fci(ctx, 2, z, m, xyz, &cfg, &r) == AIM_ERR_UNSUPPORTED && strstr(aim_last_error_detail(), "many-electron"),
              "two electrons in a field are refused by name");
        cfg.net_charge = 1;
        cfg.enable_neo_fci = 1;
        CHECK(aim_run_fci(ctx, 2, z, m, xyz, &cfg, &r) == AIM_ERR_UNSUPPORTED && strstr(aim_last_error_detail(), "london_multicomponent_unsupported"),
              "quantum nuclei in a field are refused by name");
    }
    result = 0;
cleanup:
    aim_fci_result_free(&zero); aim_fci_result_free(&tiny); aim_fci_result_free(&a); aim_fci_result_free(&b);
    aim_fci_result_free(&plus); aim_fci_result_free(&minus); aim_fci_result_free(&mid);
    aim_fci_result_free(&atom0); aim_fci_result_free(&atomb);
    aim_ctx_destroy(ctx);
    return result;
}
