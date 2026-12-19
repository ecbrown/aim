/*
 * test_hyperfine_4c.c - aim_eval_4c_epr_hyperfine on a one-electron Dirac spinor with a known Fermi contact.
 *
 * The fixture is written here: a hydrogen nucleus at the origin and one Kramers pair of the hydrogenic spinor
 * psi = (phi chi, (sigma.p / 2c) phi chi) with phi = N exp(-a r^2), a kinetically balanced Gaussian (the large
 * component an s function, the small component the p functions x, y, z of the same exponent). Only the first
 * spinor of the pair is occupied (spin up); the second occupied instead gives the time-reversed state.
 *
 * Reference. The small component vanishes at the nucleus, so the Biot-Savart partition of the Dirac current has to give
 * the Fermi contact A = (4 pi / 3) g_N (m_e / m_p) rho(0) / c^2 (g_e = 2, atomic units, times E_h / h in MHz) with the
 * analytic rho(0) = (2 a / pi)^(3/2), for every a. The values below are the CODATA ones the library is built on; they
 * differ between the 2018 and the 2022 set by less than 1e-9 relative, and the bound is 1e-6.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(_WIN32)
#  include <process.h>
#  define AIM_TEST_PID() ((int)_getpid())
#else
#  include <unistd.h>
#  define AIM_TEST_PID() ((int)getpid())
#endif

#define PI_ 3.14159265358979323846

static int expect(int cond, const char *msg)
{
    if (!cond) fprintf(stderr, "FAIL: %s\n", msg);
    return cond;
}

/* The hydrogenic spinor pair of exponent a, with spinor `occupied` (1 or 2) occupied; returns 0 when the file cannot be
 * written. */
static int write_spinor_wfx(const char *path, double a, int occupied)
{
    const double c = AIM_C_AU;
    const double n = pow(2.0 * a / PI_, 0.75);
    const double s = a * n / c; /* the small-component amplitude of sigma.p / (2c) on exp(-a r^2) */
    FILE *f = fopen(path, "wb");
    if (!f) return 0;
    fprintf(f,
            "<Title>\nhydrogenic Dirac spinor\n</Title>\n<Keywords>\nGTO\n</Keywords>\n"
            "<Number of Nuclei>\n1\n</Number of Nuclei>\n<Number of Primitives>\n1\n</Number of Primitives>\n"
            "<Number of Occupied Molecular Orbitals>\n1\n</Number of Occupied Molecular Orbitals>\n"
            "<Model>\n4C-DHF\n</Model>\n<Net Charge>\n0\n</Net Charge>\n"
            "<Number of Electrons>\n1\n</Number of Electrons>\n"
            "<Nuclear Names>\nH1\n</Nuclear Names>\n<Atomic Numbers>\n1\n</Atomic Numbers>\n"
            "<Nuclear Charges>\n1\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n0 0 0\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n1\n</Primitive Centers>\n<Primitive Types>\n1\n</Primitive Types>\n"
            "<Primitive Exponents>\n%.17g\n</Primitive Exponents>\n"
            "<Molecular Orbital Occupation Numbers>\n1\n</Molecular Orbital Occupation Numbers>\n"
            "<Molecular Orbital Energies>\n0\n</Molecular Orbital Energies>\n"
            "<Molecular Orbital Spin Types>\nAlpha and Beta\n</Molecular Orbital Spin Types>\n"
            "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n1\n</MO Number>\n%.17g\n"
            "</Molecular Orbital Primitive Coefficients>\n"
            "<PGA Extended WFX Version>\nPGA-WFX-2.0  test\n</PGA Extended WFX Version>\n"
            "<Relativistic 4c and X2C Spinor Blocks>\n<Relativistic Hamiltonian>\n4C-DC\n</Relativistic Hamiltonian>\n"
            "<Speed of Light au>\n%.17g\n</Speed of Light au>\n"
            "<Small Component Primitive Count>\n3\n</Small Component Primitive Count>\n"
            "<Small Component Primitive Centers>\n1 1 1\n</Small Component Primitive Centers>\n"
            "<Small Component Primitive Types>\n2 3 4\n</Small Component Primitive Types>\n"
            "<Small Component Primitive Exponents>\n%.17g %.17g %.17g\n</Small Component Primitive Exponents>\n"
            "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
            "<Kramers Pair Spinor Count>\n1\n</Kramers Pair Spinor Count>\n<Quaternion Kramers Spinor Basis>\n",
            a, n, c, a, a, a);
    /* spinor 1 = (phi, 0) with small (i s z, i s (x + i y)): px beta i s, py beta -s, pz alpha i s;
     * spinor 2 = its time reverse (-beta*, alpha*) */
    fprintf(f,
            "<Spinor Number>\n1\n</Spinor Number>\n 1 1 -0.5 1.0 1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 %.17g\n0 0 %.17g 0\n0 %.17g 0 0\n"
            "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n",
            n, s, -s, s);
    fprintf(f,
            "<Spinor Number>\n2\n</Spinor Number>\n 1 -1 -0.5 1.0 1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 %.17g 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 %.17g 0 0\n%.17g 0 0 0\n0 0 0 %.17g\n"
            "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n",
            n, s, s, -s);
    fprintf(f,
            "</Quaternion Kramers Spinor Basis>\n<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n"
            "1 CI_UNRELAXED 2\n<Real Part>\n%s\n</Real Part>\n<Imag Part>\n0 0 0 0\n</Imag Part>\n</KRDM Block>\n"
            "</Kramers State Specific Spinor 1-RDMs>\n</Relativistic 4c and X2C Spinor Blocks>\n<End of WFX File>\n",
            occupied == 1 ? "1 0 0 0" : "0 0 0 1");
    return fclose(f) == 0;
}

/* The Fermi contact of one electron of spin density rho0 at a proton: (4 pi / 3) g_N (m_e / m_p) rho0 / c^2, in
 * hartree, times E_h / h in MHz (g_e = 2). */
static double fermi_contact_mhz(double g_nuclear, double rho0)
{
    const double eh_over_h_mhz = 6.579683920502e9;
    const double mp_over_me = 1836.152673426;
    return (4.0 * PI_ / 3.0) * g_nuclear / mp_over_me * rho0 / (AIM_C_AU * AIM_C_AU) * eh_over_h_mhz;
}

int main(void)
{
    const double a = 1.0;
    const double rho0 = pow(2.0 * a / PI_, 1.5);
    const double g_proton = 5.5856946893; /* CODATA g of the proton */
    const double g_deuteron = 0.8574382335; /* CODATA g of the deuteron */
    const double a_ref = fermi_contact_mhz(g_proton, rho0);
    char up[512], down[512];
    snprintf(up, sizeof(up), "%s/hyperfine_4c_up_%d.wfx", AIM_BINARY_DIR, AIM_TEST_PID());
    snprintf(down, sizeof(down), "%s/hyperfine_4c_down_%d.wfx", AIM_BINARY_DIR, AIM_TEST_PID());
    if (!expect(write_spinor_wfx(up, a, 1) && write_spinor_wfx(down, a, 2), "write the two spinor fixtures")) return 1;

    int rc_main = 1;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    int32_t st_up = 0, st_down = 0;
    aim_wfx_4c_density *d_up = aim_wfx_4c_density_load_state(up, 1, "CI_UNRELAXED", &st_up);
    aim_wfx_4c_density *d_down = aim_wfx_4c_density_load_state(down, 1, "CI_UNRELAXED", &st_down);
    aim_4c_epr_nucleus_result nuc, nuc_down, nuc_s1, nuc_d, nuc_host, nuc_nohost;
    aim_epr_hyperfine_report rep, rep_down, rep_s1, rep_d, rep_host;
    double basin_iso[8];
    memset(&nuc, 0, sizeof(nuc));
    if (!ctx || !expect(d_up != NULL && st_up == AIM_OK && d_down != NULL && st_down == AIM_OK,
                        "load both hydrogenic spinors as 4c densities")) goto done;

    /* the density at the nucleus is the analytic one: the check that the fixture is the state intended */
    double rho = 0.0;
    const double origin[3] = {0.0, 0.0, 0.0};
    if (!expect(aim_wfx_4c_density_eval_point(d_up, origin, 0, &rho, NULL, NULL) == AIM_OK &&
                fabs(rho - rho0) < 1e-12 * rho0, "4c density at the nucleus is the analytic (2a/pi)^(3/2)")) goto done;

    /* argument validation */
    if (!expect(aim_eval_4c_epr_hyperfine(NULL, d_up, 0.5, NULL, NULL, 8, &nuc, NULL, &rep) == AIM_ERR_ARG &&
                aim_eval_4c_epr_hyperfine(ctx, NULL, 0.5, NULL, NULL, 8, &nuc, NULL, &rep) == AIM_ERR_ARG &&
                aim_eval_4c_epr_hyperfine(ctx, d_up, 0.5, NULL, NULL, 8, NULL, NULL, &rep) == AIM_ERR_ARG &&
                aim_eval_4c_epr_hyperfine(ctx, d_up, 0.5, NULL, NULL, 8, &nuc, NULL, NULL) == AIM_ERR_ARG,
                "refuse a missing context, density or output")) goto done;
    if (!expect(aim_eval_4c_epr_hyperfine(ctx, d_up, 0.0, NULL, NULL, 8, &nuc, NULL, &rep) == AIM_ERR_ARG &&
                aim_eval_4c_epr_hyperfine(ctx, d_up, -0.5, NULL, NULL, 8, &nuc, NULL, &rep) == AIM_ERR_ARG &&
                aim_eval_4c_epr_hyperfine(ctx, d_up, NAN, NULL, NULL, 8, &nuc, NULL, &rep) == AIM_ERR_ARG,
                "refuse an effective spin that is not positive")) goto done;
    if (!expect(aim_eval_4c_epr_hyperfine(ctx, d_up, 0.5, NULL, NULL, -1, &nuc, NULL, &rep) == AIM_ERR_ARG &&
                aim_eval_4c_epr_hyperfine(ctx, d_up, 0.5, NULL, NULL, 0, &nuc, basin_iso, &rep) == AIM_ERR_ARG,
                "refuse a negative basin cap, and a basin table without room")) goto done;
    const int32_t bad_mass[1] = {99};
    if (!expect(aim_eval_4c_epr_hyperfine(ctx, d_up, 0.5, bad_mass, NULL, 8, &nuc, NULL, &rep) != AIM_OK,
                "refuse a mass number that is not an isotope of hydrogen")) goto done;

    /* spin up, S = 1/2: the Fermi contact of the analytic density, as a scalar tensor in one basin */
    int32_t rc = aim_eval_4c_epr_hyperfine(ctx, d_up, 0.5, NULL, NULL, 8, &nuc, basin_iso, &rep);
    if (!expect(rc == AIM_OK && rep.n_atoms == 1 && rep.n_basins == 1 && rep.n_non_nuclear == 0 &&
                rep.two_spin_S == 1 && fabs(rep.s2_expectation - 0.75) < 1e-14 && rep.spin_contamination == 0.0,
                "report of the one-atom one-basin doublet")) goto done;
    if (!expect(nuc.atom_index == 0 && nuc.mass_number == 1 && fabs(nuc.g_nuclear - g_proton) < 1e-8 * g_proton,
                "default isotope is the proton with its CODATA g")) goto done;
    const double iso = nuc.A_4c_iso_mol_mhz;
    if (!expect(fabs(iso - a_ref) < 1e-6 * a_ref,
                "4c Biot-Savart hyperfine equals the Fermi contact (4pi/3) g_N (m_e/m_p) rho(0)/c^2 of the analytic spinor")) {
        fprintf(stderr, "      A = %.10g MHz, Fermi contact = %.10g MHz, ratio - 1 = %.3e\n", iso, a_ref, iso / a_ref - 1.0);
        goto done;
    }
    if (!expect(fabs(nuc.A_4c_mol_mhz[0] - iso) < 1e-12 * a_ref && fabs(nuc.A_4c_mol_mhz[4] - iso) < 1e-12 * a_ref &&
                fabs(nuc.A_4c_mol_mhz[8] - iso) < 1e-12 * a_ref && nuc.A_4c_mol_mhz[1] == 0.0 &&
                nuc.A_4c_mol_mhz[2] == 0.0 && nuc.A_4c_mol_mhz[3] == 0.0 && nuc.A_4c_mol_mhz[5] == 0.0 &&
                nuc.A_4c_mol_mhz[6] == 0.0 && nuc.A_4c_mol_mhz[7] == 0.0,
                "the tensor is the scalar A on the diagonal")) goto done;
    if (!expect(fabs(nuc.A_4c_iso_reg_sum_mhz - iso) < 1e-12 * a_ref && fabs(nuc.A_4c_intra_iso_mhz - iso) < 1e-12 * a_ref &&
                nuc.A_4c_ias_flux_iso_mhz == 0.0 && fabs(nuc.d_reg_mol_iso_mhz) < 1e-12 * a_ref &&
                fabs(basin_iso[0] - iso) < 1e-12 * a_ref && rep.max_closure_error_mhz < 1e-12 * a_ref,
                "one basin holds all of A: no flux through an interatomic surface, closure exact")) goto done;
    if (!expect(isnan(nuc.d_mol_native_iso_mhz) && isnan(nuc.d_reg_native_iso_mhz) && isnan(rep.hsf_vs_cusp_max_err_mhz),
                "without a host tensor the differences to it are NaN")) goto done;

    /* the time-reversed spinor reverses A (the hyperfine field is odd under time reversal), S = 1 halves it */
    rc = aim_eval_4c_epr_hyperfine(ctx, d_down, 0.5, NULL, NULL, 8, &nuc_down, NULL, &rep_down);
    if (!expect(rc == AIM_OK && fabs(nuc_down.A_4c_iso_mol_mhz + iso) < 1e-9 * a_ref,
                "the Kramers partner has the opposite hyperfine coupling")) {
        fprintf(stderr, "      A(up) = %.10g, A(down) = %.10g\n", iso, nuc_down.A_4c_iso_mol_mhz);
        goto done;
    }
    rc = aim_eval_4c_epr_hyperfine(ctx, d_up, 1.0, NULL, NULL, 8, &nuc_s1, NULL, &rep_s1);
    if (!expect(rc == AIM_OK && rep_s1.two_spin_S == 2 && fabs(rep_s1.s2_expectation - 2.0) < 1e-14 &&
                fabs(nuc_s1.A_4c_iso_mol_mhz - 0.5 * iso) < 1e-12 * a_ref,
                "A is inversely proportional to the effective spin S")) goto done;

    /* isotope: the deuteron, through the mass-number argument; A is proportional to the nuclear g */
    const int32_t deuterium[1] = {2};
    rc = aim_eval_4c_epr_hyperfine(ctx, d_up, 0.5, deuterium, NULL, 8, &nuc_d, NULL, &rep_d);
    if (!expect(rc == AIM_OK && nuc_d.mass_number == 2 && fabs(nuc_d.g_nuclear - g_deuteron) < 1e-7 &&
                fabs(nuc_d.A_4c_iso_mol_mhz - fermi_contact_mhz(g_deuteron, rho0)) < 1e-6 * a_ref &&
                fabs(nuc_d.A_4c_iso_mol_mhz / iso - nuc_d.g_nuclear / nuc.g_nuclear) < 1e-12,
                "mass number 2 selects the deuteron: A scales with its g")) goto done;

    /* a host tensor (9 numbers per atom, row-major, MHz): the differences are A minus the isotropic part of the host */
    const double host[9] = {a_ref, 0.0, 0.0, 0.0, a_ref, 0.0, 0.0, 0.0, a_ref};
    rc = aim_eval_4c_epr_hyperfine(ctx, d_up, 0.5, NULL, host, 8, &nuc_host, NULL, &rep_host);
    if (!expect(rc == AIM_OK && fabs(nuc_host.d_mol_native_iso_mhz - (nuc_host.A_4c_iso_mol_mhz - a_ref)) < 1e-12 * a_ref &&
                fabs(nuc_host.d_reg_native_iso_mhz - (nuc_host.A_4c_iso_reg_sum_mhz - a_ref)) < 1e-12 * a_ref &&
                fabs(nuc_host.d_mol_native_iso_mhz) < 1e-6 * a_ref,
                "the host difference is A - tr(A_host)/3, and the host Fermi contact agrees to 1e-6")) goto done;
    rc = aim_eval_4c_epr_hyperfine(ctx, d_up, 0.5, NULL, NULL, 8, &nuc_nohost, NULL, &rep);
    if (!expect(rc == AIM_OK && nuc_nohost.A_4c_iso_mol_mhz == iso, "the evaluation is repeatable bit for bit")) goto done;

    printf("PASS: 4c hyperfine of a hydrogenic spinor: A = %.8f MHz (Fermi contact %.8f MHz, ratio-1 %.1e)\n", iso, a_ref,
           iso / a_ref - 1.0);
    rc_main = 0;
done:
    aim_wfx_4c_density_destroy(d_up);
    aim_wfx_4c_density_destroy(d_down);
    aim_ctx_destroy(ctx);
    remove(up);
    remove(down);
    return rc_main;
}
