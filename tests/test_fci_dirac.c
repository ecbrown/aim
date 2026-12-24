/*
 * Projected Dirac-Coulomb-Gaunt CI for H and HD+ with spin-1/2 nuclear species.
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

/* In the nonrelativistic positive-parity ground state, the electronic space
 * is one contracted s orbital and the prot-sp nuclear packet is an s
 * Gaussian of exponent 4. Compute their contact density analytically. */
static double atomic_contact(void)
{
    const double alpha[3] = {3.425250914, 0.6239137298, 0.168855404};
    const double coeff[3] = {0.1543289673, 0.5353281423, 0.4446345422};
    double norm = 0.0, integral = 0.0;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) {
        double product = coeff[i] * coeff[j] * pow(4*alpha[i]*alpha[j]/(pi*pi), 0.75);
        double p = alpha[i] + alpha[j];
        norm += product * pow(pi/p, 1.5);
        integral += product * pow(8.0/(8.0+p), 1.5);
    }
    return integral/norm;
}

static int32_t atomic_root(aim_ctx *ctx, const double xyz[3], double mass, double c,
                           int mode, aim_fci_result *out)
{
    const double charge = 1.0;
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = "sto-3g";
    cfg.neo_basis_name = "prot-sp";
    cfg.net_charge = 0;
    cfg.multiplicity = 2;
    cfg.n_roots = 4;
    cfg.clamped_bo = 0;
    cfg.enable_neo_fci = 1;
    cfg.enable_relativistic = mode;
    cfg.finite_nucleus = 0;
    cfg.c_au = c;
    return aim_run_fci(ctx, 1, &charge, &mass, xyz, &cfg, out);
}

/* The ground state is a rotational singlet. A radial integral of each
 * exported marginal checks the large plus small component normalization
 * independently of stored occupations. */
static int32_t integrated_densities(const aim_fci_result *root, double counts[2])
{
    enum { intervals = 320 };
    const double dr = 16.0/intervals;
    counts[0] = counts[1] = 0.0;
    aim_mc_state_info info;
    int32_t rc = aim_mc_state_get_info(root->mc_state, &info);
    if (rc != AIM_OK || info.total_species != 2) return AIM_ERR_ARG;
    for (int i = 0; i <= intervals; ++i) {
        double r = i*dr, xyz[3] = {r, 0, 0}, rho[2];
        rc = aim_mc_state_eval_point(root->mc_state, xyz, NULL, NULL, NULL, rho, NULL, NULL);
        if (rc != AIM_OK) return rc;
        int weight = i == 0 || i == intervals ? 1 : (i%2 ? 4 : 2);
        for (int s = 0; s < 2; ++s)
            counts[s] += (4*pi*dr/3) * weight*r*r * rho[s];
    }
    return AIM_OK;
}

/* The field Hamiltonian is H(F)=H(0)-F mu_z in the same positive-energy
 * subspace at every probe. Translating just the electric origin by d gives
 * mu_z' = mu_z - Q_eff d and E' = E + F Q_eff d. */
static int32_t molecular_probe(aim_ctx *ctx, int lab, double field, double origin,
                               double *energy, double *dipole)
{
    const double z[2] = {1, 1}, m[2] = {proton_mass, AIM_M_DEUTERON_AU};
    const double xyz[6] = {0, 0, -1, 0, 0, 1};
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = "sto-3g";
    cfg.neo_basis_name = "nakai-3-s";
    cfg.net_charge = 1;
    cfg.multiplicity = 2;
    cfg.n_roots = 1;
    cfg.clamped_bo = lab;
    cfg.enable_neo_fci = 1;
    cfg.enable_relativistic = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
    cfg.finite_nucleus = 0;
    cfg.c_au = 64.0;
    cfg.e_field_au[2] = field;
    cfg.gauge_origin_bohr[2] = origin;
    aim_fci_result res = {0};
    int32_t rc = aim_run_fci(ctx, 2, z, m, xyz, &cfg, &res);
    if (rc == AIM_OK) {
        *energy = res.energies_ha[0];
        *dipole = res.dipole_au[2];
        if (!(res.two_rdm_energy_err_ha < 1e-9)) rc = AIM_ERR_PRECISION;
    }
    aim_fci_result_free(&res);
    return rc;
}

static int molecular_field_check(aim_ctx *ctx)
{
    const double field = 0.001, step = 0.00001, displacement = 3.25;
    double low, high, unused;
    if (molecular_probe(ctx,0,field-step,0,&low,&unused) != AIM_OK ||
        molecular_probe(ctx,0,field+step,0,&high,&unused) != AIM_OK) return 0;
    double finite_difference = -(high-low)/(2*step);
    for (int lab = 0; lab <= 1; ++lab) {
        double energy, mu, moved_energy, moved_mu;
        if (molecular_probe(ctx,lab,field,0,&energy,&mu) != AIM_OK ||
            molecular_probe(ctx,lab,field,displacement,&moved_energy,&moved_mu) != AIM_OK) return 0;
        double charge = lab ? 1.0 : 0.0;
        if (!(fabs((moved_energy-energy)-charge*field*displacement) < 1e-9 &&
              fabs((moved_mu-mu)+charge*displacement) < 1e-8)) return 0;
        if (!lab) {
            printf("HD+ CM dipole %.9g au, -dE/dF %.9g au\n", mu, finite_difference);
            if (!(fabs(mu) > 0.1 && fabs(mu-finite_difference) < 3e-7)) return 0;
        }
    }
    return 1;
}

int main(void)
{
    const int dcg = AIM_FCI_REL_DIRAC_COULOMB_GAUNT;
    const double origin[3] = {0}, shifted[3] = {3.25,-1.5,2.125};
    /* At c=32 the Gaunt splitting is well resolved even with internal
     * eigensolvers; scaling to 64 tests the leading 1/c² dependence. */
    const double c = 32.0;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    aim_fci_result nr = {0}, h = {0}, faster = {0}, moved = {0}, heavy = {0};
    aim_fci_result pauli = {0};
    int result = 1;
    CHECK(ctx, "create serial context");
    {
        /* the two refusals that `aim fci` prints with their words: the relativistic full CI is the NEO-FCI, and its dense space is
         * capped (the electronic spinors times the nuclear functions, 1600), so that the electronic basis epr-iii of the command
         * line does not fit while cc-pvdz (1280 for H2+ and HD+) does */
        const double charges[2] = {1.0, 1.0}, masses[2] = {proton_mass, AIM_M_DEUTERON_AU}, ion[6] = {0, 0, -1.0, 0, 0, 1.0};
        aim_fci_config refusal;
        aim_fci_config_default(&refusal);
        refusal.basis_name = "cc-pvdz";
        refusal.net_charge = 1;
        refusal.multiplicity = 2;
        refusal.enable_relativistic = dcg;
        aim_fci_result refused = {0};
        int32_t rc_refused = aim_run_fci(ctx, 2, charges, masses, ion, &refusal, &refused);
        aim_fci_result_free(&refused);
        CHECK(rc_refused == AIM_ERR_UNSUPPORTED && strstr(aim_last_error_detail(), "--rel needs --neo") != NULL,
              "--rel without --neo is refused with its words");
        refusal.enable_neo_fci = 1;
        refusal.clamped_bo = 0;
        refusal.basis_name = "epr-iii";
        refusal.neo_basis_name = "prot-sp-iso";
        memset(&refused, 0, sizeof(refused));
        rc_refused = aim_run_fci(ctx, 2, charges, masses, ion, &refusal, &refused);
        aim_fci_result_free(&refused);
        CHECK(rc_refused == AIM_ERR_RANGE && strstr(aim_last_error_detail(), "1600") != NULL &&
              strstr(aim_last_error_detail(), "--basis cc-pvdz") != NULL,
              "the relativistic NEO-FCI over the epr-iii basis exceeds its dense space and says so");
    }
    CHECK(atomic_root(ctx, origin, proton_mass, c, AIM_FCI_REL_NONE, &nr) == AIM_OK,
          "nonrelativistic finite-basis control");
    CHECK(atomic_root(ctx, origin, proton_mass, 1e9, dcg, &pauli) == AIM_OK &&
          pauli.n_det == 16 && pauli.n_roots == 4 && pauli.small_comp_elec == 0 &&
          pauli.small_comp_nuc == 0, "full spin multiplicity at the nonrelativistic limit");
    for (int root = 0; root < pauli.n_roots; ++root) {
        double count = 0.0;
        for (int i = 0; i <= 320; ++i) {
            double r = 0.05*i, point[3] = {r,0,0}, rho;
            CHECK(aim_eval_density_batch(ctx, pauli.root_wfn[root], 1, point, 0, 0, &rho,
                                         NULL, NULL, NULL, NULL, NULL) == AIM_OK, "Pauli root density");
            int weight = i == 0 || i == 320 ? 1 : (i%2 ? 4 : 2);
            count += (4*pi*0.05/3)*weight*r*r*rho;
        }
        CHECK(fabs(pauli.energies_ha[root] - nr.energies_ha[0]) < 1e-10 &&
              fabs(count-1.0) < 1e-7, "each degenerate Pauli root has the NR energy and unit charge");
    }
    CHECK(atomic_root(ctx, origin, proton_mass, c, dcg, &h) == AIM_OK, "Dirac-Coulomb-Gaunt solve");
    CHECK(atomic_root(ctx, origin, proton_mass, 2*c, dcg, &faster) == AIM_OK, "doubled light speed");
    CHECK(h.n_roots == 4 && h.n_det == 16 && h.n_quantum_nuclei == 1, "both spin sectors participate");
    CHECK(h.root_wfn[0] && h.mc_state, "electronic and nuclear marginal handles");
    double electrons_and_nuclei[2];
    CHECK(integrated_densities(&h, electrons_and_nuclei) == AIM_OK, "integrate both marginals");
    CHECK(fabs(electrons_and_nuclei[0]-1) < 1e-7 && fabs(electrons_and_nuclei[1]-1) < 1e-7,
          "both integrated densities normalize to one");
    CHECK(h.small_comp_elec > 0 && h.small_comp_nuc > 0 && h.small_comp_elec < 0.01 &&
          h.small_comp_nuc < h.small_comp_elec, "mass ordering of RKB small-component norms");
    CHECK(fabs(h.small_comp_elec/faster.small_comp_elec-4) < 0.02 &&
          fabs(h.small_comp_nuc/faster.small_comp_nuc-4) < 0.02, "small-component norms scale as 1/c²");
    double shift = h.energies_ha[0] - nr.energies_ha[0];
    double fast_shift = faster.energies_ha[0] - nr.energies_ha[0];
    CHECK(shift < 0 && fast_shift < 0 && fabs(shift/fast_shift-4) < 0.02,
          "finite-c ground energy converges to the independent Schrodinger calculation");

    /* Fermi contact interaction g_e=g_p=2, <s_e.s_p> = -3/4 or +1/4.
     * Coulomb is spin independent in the single electronic s orbital.
     * The gap thus probes the sign and normalization of the Gaunt current. */
    const double expected_gap = 8*pi*atomic_contact()/(3*proton_mass*c*c);
    double gap = h.energies_ha[1] - h.energies_ha[0];
    CHECK(fabs(gap/expected_gap-1) < 0.005, "positive singlet-triplet gap matches the Pauli contact limit");
    CHECK(fabs(h.energies_ha[3]-h.energies_ha[1]) < 1e-10, "rotational triplet degeneracy");
    double inv_r = 3*c*c*h.nmr_sigma_dia_ppm[0]*1e-6;
    double gaunt = h.energies_ha[0] - h.electronic_kinetic_ha - h.nuclear_kinetic_ha + inv_r;
    CHECK(fabs(gaunt/expected_gap + 0.75) < 0.005, "attractive ground-state Gaunt expectation");

    CHECK(atomic_root(ctx, origin, 2*proton_mass, c, dcg, &heavy) == AIM_OK, "doubled mass control");
    double heavy_gap = heavy.energies_ha[1] - heavy.energies_ha[0];
    CHECK(heavy.energies_ha[0] < h.energies_ha[0] && fabs(heavy_gap/gap-0.5) < 0.005,
          "fixed spatial basis gives the 1/M spin coupling for a heavier spin-1/2 nucleus");

    CHECK(atomic_root(ctx, shifted, proton_mass, c, dcg, &moved) == AIM_OK, "translated coordinates");
    for (int i = 0; i < 4; ++i)
        CHECK(fabs(moved.energies_ha[i]-h.energies_ha[i]) < 1e-10, "all four energies are translation invariant");
    const double local[3] = {0.125,-0.375,0.25};
    double probe[3], rho = 0.0, rho_shifted = 0.0;
    for (int d = 0; d < 3; ++d) probe[d] = local[d] + shifted[d];
    CHECK(aim_eval_density_batch(ctx,h.root_wfn[0],1,local,0,0,&rho,NULL,NULL,NULL,NULL,NULL) == AIM_OK &&
          aim_eval_density_batch(ctx,moved.root_wfn[0],1,probe,0,0,&rho_shifted,NULL,NULL,NULL,NULL,NULL) == AIM_OK &&
          rho > 0 && fabs(rho-rho_shifted) < 1e-9, "translated four-component electronic density");
    printf("Dirac-Coulomb-Gaunt gap %.9g Ha, Pauli contact %.9g Ha, Gaunt %.9g Ha\n", gap, expected_gap, gaunt);
    CHECK(molecular_field_check(ctx), "HD+ Hellmann-Feynman dipole, origin transformations and 2-RDM energy closure");
    result = 0;
cleanup:
    aim_fci_result_free(&nr); aim_fci_result_free(&h); aim_fci_result_free(&faster);
    aim_fci_result_free(&pauli);
    aim_fci_result_free(&moved); aim_fci_result_free(&heavy); aim_ctx_destroy(ctx);
    return result;
}
