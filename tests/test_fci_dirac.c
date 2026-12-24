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

/* The ion of the checks below: one electron and two quantum nuclei, a proton and a deuteron treated as spin-1/2 Dirac particles, at
 * +-1 bohr (the geometry of the molecular probe above), the nuclear basis prot-sp-iso (four functions per nucleus), over the
 * electronic basis that is passed. model: AIM_FCI_REL_NONE (the independent Schrodinger NEO-FCI), the Dirac-Coulomb-Gaunt or the
 * Breit model (the spinor spaces of one electron and two nuclei: 4 x 8 x 8 = 256 determinants in STO-3G, 44 x 8 x 8 = 2816 in
 * epr-iii) or AIM_FCI_REL_RKB_LL (the large-component comparator with a frozen nuclear spin sector: 4 x 4 x 4 and 44 x 4 x 4 = 704).
 * solver 1 forces the matrix-free Davidson iteration on a space that the dense route holds; spaces above 1600 use it on their own. */
static int32_t ion_solve(aim_ctx *ctx, const char *basis, int model, double c, int solver, aim_fci_result *out)
{
    const double z[2] = {1, 1}, m[2] = {proton_mass, AIM_M_DEUTERON_AU};
    const double xyz[6] = {0, 0, -1, 0, 0, 1};
    aim_fci_config cfg;
    aim_fci_config_default(&cfg);
    cfg.basis_name = basis;
    cfg.neo_basis_name = "prot-sp-iso";
    cfg.net_charge = 1;
    cfg.multiplicity = 2;
    cfg.clamped_bo = 0;
    cfg.enable_neo_fci = 1;
    cfg.enable_relativistic = model;
    cfg.finite_nucleus = 0;
    cfg.c_au = c;
    cfg.neo_solver = solver;
    memset(out, 0, sizeof(*out));
    return aim_run_fci(ctx, 2, z, m, xyz, &cfg, out);
}

/* The matrix-free iteration of the Dirac-Coulomb-Gaunt and Breit models against the dense CI of the same Hamiltonian, on a space that
 * both hold (STO-3G, 256 determinants). The tolerances are measured and recorded here, not physical: the energies of the two solvers
 * differ by 3.2e-10 Ha for both models (the Davidson residual is 3e-7), bound 1e-8; the Breit increment E(Breit) - E(Gaunt) = 2.5e-10 Ha
 * is a difference of two energies of one solver, in which the iteration error is common, and the two solvers agree on it to 1e-12,
 * bound 2e-11. */
static int solver_agreement(aim_ctx *ctx)
{
    const int models[2] = {AIM_FCI_REL_DIRAC_COULOMB_GAUNT, AIM_FCI_REL_DIRAC_COULOMB_BREIT};
    const char *names[2] = {"Dirac-Coulomb-Gaunt", "Breit"};
    double energy[2][2] = {{0}};
    int ok = 1;
    for (int mi = 0; mi < 2; ++mi)
        for (int solver = 0; solver < 2; ++solver) {
            aim_fci_result r;
            int32_t rc = ion_solve(ctx, "sto-3g", models[mi], AIM_C_AU, solver, &r);
            int good = rc == AIM_OK && r.n_det == 256 && r.energies_ha &&
                       r.two_rdm_energy_err_ha < 1e-10 &&
                       (solver == 0 ? r.neo_solver_residual == 0.0 : (r.neo_solver_residual > 0.0 && r.neo_solver_residual < 1e-5));
            if (good) energy[mi][solver] = r.energies_ha[0];
            else fprintf(stderr, "%s, %s solver: rc %d, %d determinants, closure %.2e, residual %.2e\n", names[mi],
                         solver ? "matrix-free" : "dense", (int)rc, (int)r.n_det, r.two_rdm_energy_err_ha, r.neo_solver_residual);
            aim_fci_result_free(&r);
            if (!good) ok = 0;
        }
    if (!ok) return 0;
    for (int mi = 0; mi < 2; ++mi) {
        printf("STO-3G %-19s dense %.12f, matrix-free %.12f, difference %.3e Ha\n", names[mi], energy[mi][0], energy[mi][1],
               energy[mi][0]-energy[mi][1]);
        if (!(fabs(energy[mi][0]-energy[mi][1]) < 1e-8)) return 0;
    }
    double increment_dense = energy[1][0]-energy[0][0], increment_free = energy[1][1]-energy[0][1];
    printf("STO-3G Breit increment dense %.4e, matrix-free %.4e Ha\n", increment_dense, increment_free);
    return fabs(increment_dense-increment_free) < 2e-11 && increment_free > 0.0;
}

/* The relativistic NEO-FCI over the epr-iii basis, a space of 2816 determinants that the dense route does not hold (1600): the
 * matrix-free solutions of the Dirac-Coulomb-Gaunt and Breit models against independent references on the same space. The tolerances
 * are measured and recorded here, not physical.
 *   1. The nonrelativistic limit. At c = 1e9 the small components are zero and the operator is the Schrodinger one in the RKB large
 *      span, so the energy must be that of the independent nonrelativistic NEO-FCI of the same bases (a different space, 352
 *      determinants, a dense CI): measured 4e-15 Ha apart; bound 1e-10.
 *   2. The matrix-free iteration converged: the residual norm of the Davidson vector is 6.7e-7 at c = 137 and 6.7e-10 at the
 *      nonrelativistic limit; bounds 1e-5 and 1e-8.
 *   3. The closure of the energy through the reduced matrices, an identity of the eigenvector that does not depend on the
 *      iteration having converged: measured 1.4e-13 Ha (Gaunt) and 2.0e-13 (Breit); bound 1e-10.
 *   4. The relativistic shift E(c) - E(nonrelativistic) = -4.332e-6 Ha at c = 137.036 is negative, equals the shift that the route
 *      reports, and scales as c^-2: -1.078e-6 at 2c, a ratio of 4.02; bound 0.05 on the ratio's distance from 4.
 *   5. The Breit retardation, E(Breit) - E(Gaunt) = +1.04e-8 Ha, is positive and smaller than the Gaunt interaction of one pair of
 *      particles (-3.5e-8 Ha in STO-3G); bound 3e-8, about three times the measured value.
 *   6. The dense large-component comparator (RKB-LL, nuclear spin frozen, 704 determinants, which the dense route holds) is an
 *      independent solver of the same bases whose operator leaves out the Gaunt interaction and the small-component Coulomb terms:
 *      its relativistic shift, -4.511e-6 Ha, is within 4.1% of the full model's; bound 10%.
 * The solves take 2.4 s each (the Breit one 8.4 s, the comparator 5.9 s) on one core. */
static int epr_iii_checks(aim_ctx *ctx)
{
    aim_fci_result nr = {0}, limit = {0}, gaunt = {0}, faster = {0}, breit = {0}, comparator = {0};
    int result = 0;
    const double c = AIM_C_AU;
    CHECK(ion_solve(ctx, "epr-iii", AIM_FCI_REL_NONE, 0.0, 0, &nr) == AIM_OK && nr.energies_ha, "nonrelativistic NEO-FCI over epr-iii");
    CHECK(ion_solve(ctx, "epr-iii", AIM_FCI_REL_DIRAC_COULOMB_GAUNT, 1e9, 0, &limit) == AIM_OK && limit.energies_ha,
          "Dirac-Coulomb-Gaunt NEO-FCI over epr-iii at the nonrelativistic limit");
    CHECK(limit.n_det > 1600 && limit.neo_solver_residual > 0.0 && limit.neo_solver_residual < 1e-8 &&
          limit.small_comp_elec == 0.0 && limit.small_comp_nuc == 0.0,
          "the space over epr-iii is above the dense limit and iterated matrix-free to convergence");
    printf("epr-iii, %d determinants (Schrodinger NEO-FCI %d): Gaunt model at c = 1e9 %.12f, Schrodinger %.12f, difference %.2e Ha, residual %.2e\n",
           (int)limit.n_det, (int)nr.n_det, limit.energies_ha[0], nr.energies_ha[0], limit.energies_ha[0]-nr.energies_ha[0],
           limit.neo_solver_residual);
    CHECK(fabs(limit.energies_ha[0]-nr.energies_ha[0]) < 1e-10,
          "matrix-free Dirac-Coulomb-Gaunt at c = 1e9 equals the independent Schrodinger NEO-FCI");
    CHECK(ion_solve(ctx, "epr-iii", AIM_FCI_REL_DIRAC_COULOMB_GAUNT, c, 0, &gaunt) == AIM_OK && gaunt.energies_ha,
          "Dirac-Coulomb-Gaunt NEO-FCI over epr-iii");
    const double shift = gaunt.energies_ha[0]-nr.energies_ha[0];
    printf("epr-iii, c = %.3f: Gaunt model %.12f, shift %.6e Ha (route %.6e), residual %.2e, closure %.2e, small components %.4e / %.4e\n",
           c, gaunt.energies_ha[0], shift, gaunt.rel_energy_shift_ha, gaunt.neo_solver_residual, gaunt.two_rdm_energy_err_ha,
           gaunt.small_comp_elec, gaunt.small_comp_nuc);
    CHECK(gaunt.n_det == limit.n_det && gaunt.neo_solver_residual > 0.0 && gaunt.neo_solver_residual < 1e-5 &&
          gaunt.two_rdm_energy_err_ha < 1e-10, "the finite-c solution is converged and closes through the reduced matrices");
    CHECK(shift < 0.0 && fabs(gaunt.rel_energy_shift_ha-shift) < 1e-10 && gaunt.small_comp_elec > 0.0 && gaunt.small_comp_nuc > 0.0,
          "the relativistic shift is negative and is the one that the route reports");
    CHECK(ion_solve(ctx, "epr-iii", AIM_FCI_REL_DIRAC_COULOMB_GAUNT, 2.0*c, 0, &faster) == AIM_OK && faster.energies_ha,
          "Dirac-Coulomb-Gaunt NEO-FCI over epr-iii at twice the speed of light");
    printf("epr-iii, 2c: shift %.6e Ha, ratio %.4f\n", faster.rel_energy_shift_ha, shift/faster.rel_energy_shift_ha);
    CHECK(faster.rel_energy_shift_ha < 0.0 && fabs(shift/faster.rel_energy_shift_ha-4.0) < 0.05,
          "the relativistic shift scales as c^-2 over epr-iii");
    CHECK(ion_solve(ctx, "epr-iii", AIM_FCI_REL_DIRAC_COULOMB_BREIT, c, 0, &breit) == AIM_OK && breit.energies_ha,
          "Breit NEO-FCI over epr-iii");
    const double retardation = breit.energies_ha[0]-gaunt.energies_ha[0];
    printf("epr-iii, c = %.3f: Breit model %.12f, retardation %.4e Ha, residual %.2e, closure %.2e\n", c, breit.energies_ha[0], retardation,
           breit.neo_solver_residual, breit.two_rdm_energy_err_ha);
    CHECK(breit.n_det == gaunt.n_det && breit.neo_solver_residual > 0.0 && breit.neo_solver_residual < 1e-5 &&
          breit.two_rdm_energy_err_ha < 1e-10, "the Breit solution is converged and closes through the reduced matrices");
    CHECK(retardation > 0.0 && retardation < 3e-8, "the Breit retardation is positive and smaller than the Gaunt interaction");
    CHECK(ion_solve(ctx, "epr-iii", AIM_FCI_REL_RKB_LL, c, 0, &comparator) == AIM_OK && comparator.energies_ha &&
          comparator.n_det == 704 && comparator.neo_solver_residual == 0.0, "the dense large-component comparator over epr-iii");
    printf("epr-iii, c = %.3f: dense comparator (%d determinants) shift %.6e Ha, full model %.6e Ha, ratio %.4f\n", c, (int)comparator.n_det,
           comparator.rel_energy_shift_ha, shift, comparator.rel_energy_shift_ha/shift);
    CHECK(comparator.rel_energy_shift_ha < 0.0 && fabs(comparator.rel_energy_shift_ha/shift-1.0) < 0.10,
          "the dense comparator's relativistic shift is the full model's to 10%");
    result = 1;
cleanup:
    aim_fci_result_free(&nr); aim_fci_result_free(&limit); aim_fci_result_free(&gaunt);
    aim_fci_result_free(&faster); aim_fci_result_free(&breit); aim_fci_result_free(&comparator);
    return result;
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
        /* the refusal that `aim fci` prints with its words. 1.2.0: --rel without --neo is the clamped one-electron Dirac route
         * (CONVENTIONS.md 4.15 item 1), so what is refused is a second electron. The Dirac-Coulomb-Gaunt and Breit models of the
         * NEO-FCI have no dense cap any more (a space above 1600 is iterated matrix-free), so that the refusal of the relativistic
         * NEO-FCI over the epr-iii basis, which 1.1.1 tested, is gone: epr-iii is solved and checked against independent references
         * in epr_iii_checks. The cap remains in the dense route of the RKB-LL comparator, and is tested below */
        const double charges[2] = {1.0, 1.0}, masses[2] = {proton_mass, AIM_M_DEUTERON_AU}, ion[6] = {0, 0, -1.0, 0, 0, 1.0};
        aim_fci_config refusal;
        aim_fci_config_default(&refusal);
        refusal.basis_name = "cc-pvdz";
        refusal.net_charge = 0;
        refusal.multiplicity = 1;
        refusal.enable_relativistic = dcg;
        aim_fci_result refused = {0};
        int32_t rc_refused = aim_run_fci(ctx, 2, charges, masses, ion, &refusal, &refused);
        aim_fci_result_free(&refused);
        CHECK(rc_refused == AIM_ERR_UNSUPPORTED && strstr(aim_last_error_detail(), "electron count must be one") != NULL,
              "--rel without --neo and with two electrons is refused with its words");
        /* the one dense cap that remains, in the large-component comparator (RKB-LL, nuclear spin frozen: electronic spinors times
         * nuclear functions, at most 1600): a nuclear basis of 12 functions per nucleus over cc-pvdz is 20 x 12 x 12 = 2880, which
         * is refused with its limit and its model named. The Dirac-Coulomb-Gaunt and Breit models iterate such a space matrix-free,
         * and epr_iii_checks below solves one. */
        refusal.net_charge = 1;
        refusal.multiplicity = 2;
        refusal.enable_relativistic = AIM_FCI_REL_RKB_LL;
        refusal.enable_neo_fci = 1;
        refusal.clamped_bo = 0;
        refusal.basis_name = "cc-pvdz";
        refusal.neo_basis_name = "nakai-3-sp";
        memset(&refused, 0, sizeof(refused));
        rc_refused = aim_run_fci(ctx, 2, charges, masses, ion, &refusal, &refused);
        aim_fci_result_free(&refused);
        CHECK(rc_refused == AIM_ERR_RANGE && strstr(aim_last_error_detail(), "1600") != NULL &&
              strstr(aim_last_error_detail(), "RKB-LL") != NULL,
              "the dense comparator above its 1600 determinants is refused with its limit");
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
    CHECK(solver_agreement(ctx), "dense and matrix-free Dirac-Coulomb-Gaunt and Breit CI agree on the same space");
    CHECK(epr_iii_checks(ctx), "matrix-free Dirac-Coulomb-Gaunt and Breit NEO-FCI over epr-iii against independent references");
    result = 0;
cleanup:
    aim_fci_result_free(&nr); aim_fci_result_free(&h); aim_fci_result_free(&faster);
    aim_fci_result_free(&pauli);
    aim_fci_result_free(&moved); aim_fci_result_free(&heavy); aim_ctx_destroy(ctx);
    return result;
}
