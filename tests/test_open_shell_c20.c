/*
 * test_open_shell_c20.c -- neutral dodecahedral C20 (Ih): the open g_u shell, its average-of-configuration reference and the GASSCF
 *                          state of the whole group
 *
 * Neutral C20 in STO-3G (edge 2.70 bohr, the geometry of c_geometry_basis_c20-sto3g) has 120 electrons in 60 doubly occupied
 * orbitals. The orbitals of the Ih Fock operator fall into shells of 1, 3, 4 and 5 degenerate orbitals, and the 60th is the first of
 * the four-fold degenerate g_u shell (the Hueckel HOMO: a_g, t_1u and h_g hold 18 pi electrons, the last two are in g_u). The shells
 * end at the 59th and the 63rd orbital, never at the 60th, so no closed-shell determinant has the group: the full-group target
 * refuses by name (tests/test_geometry_basis.c, c20-sto3g). The state of the whole group is multiconfigurational. The terms of g_u^2
 * are 1A_g + 1G_g + 1H_g and 3T_1g + 3T_2g; PySCF 2.15 CASCI(2,4) over the quartet of the average-of-configuration orbitals gives, in Ha,
 *
 *     3T_1g, 3T_2g (6 states, equal to 1e-10)  -747.1456194150   ground term (Hund)
 *     1H_g (5)                                  -747.1203883361   lowest singlet term, 25.2 mEh above
 *     1G_g (4)                                  -747.1172876518
 *     1A_g (1)                                  -747.0657919325
 *
 * and the orbitals optimized for the average over each complete multiplet (SA-CASSCF(2,4), spin-adapted, the five states of 1H_g and
 * the six of the triplet term, the orbital optimum of each stays in the whole group: the five and the six states stay degenerate) give
 * -747.1205799031 for 1H_g and -747.1458838860 for the triplet term. The cases:
 *
 *   reference  the average-of-configuration reference (the electrons of the shell shared equally by its four members): the energy of
 *              PySCF's fractional-occupation RHF, -746.972983912891 Ha, the shell and its gaps, the occupations of the rows, and the
 *              whole group (120 operations) of its density;
 *   singlet_h  the lowest singlet multiplet, 1H_g, as the equal-weight average of its five states, by the joint GASSCF with the
 *              orbitals kept in the whole group: the energy against PySCF, the certificate of the group (the complete multiplet of
 *              equal weights, the density with 120 operations), the natural occupations (59 doubly occupied orbitals, four of 1/2:
 *              a one-electron density of the whole group is a multiple of the identity on an irreducible shell) and the states by term.
 *
 *   dication   the same cage with the quartet emptied: 59 closed orbitals end at a shell boundary, and the full-group target of C20 2+ returns
 *              its closed-shell determinant (2419 rotations, above the former tangent cap of 512), E = -746.7024560 Ha as PySCF's RHF.
 *
 * Usage: test_open_shell_c20 <reference|singlet_h|dication>
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_test_threads.h"
#include "aim/gasscf_ensemble.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static double wall_s(void)
{
#if defined(TIME_UTC)
    struct timespec t;
    if (timespec_get(&t, TIME_UTC) != TIME_UTC) return 0.0;
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
#else
    return (double)time(NULL); /* DragonFly has no timespec_get */
#endif
}

/* Vertices of the regular dodecahedron, edge length 2.70 bohr (the same as tests/test_geometry_basis.c). */
static void c20_geometry(double *z, double *xyz)
{
    const double phi = 0.5 * (1.0 + sqrt(5.0)), scale = 1.35 * phi;
    for (int i = 0; i < 60; ++i) xyz[i] = 0.0;
    for (int i = 0; i < 8; ++i)
        for (int j = 0; j < 3; ++j) xyz[3 * i + j] = (i & (1 << j)) ? scale : -scale;
    for (int j = 0; j < 3; ++j)
        for (int k = 0; k < 4; ++k) {
            double *x = xyz + 3 * (8 + 4 * j + k);
            x[(j + 1) % 3] = (k & 1 ? scale : -scale) / phi;
            x[(j + 2) % 3] = (k & 2 ? scale : -scale) * phi;
        }
    for (int i = 0; i < 20; ++i) z[i] = 6.0;
}

static aim_wfn *make_reference(aim_ctx *ctx, double *energy)
{
    double z[20], xyz[60];
    c20_geometry(z, xyz);
    return aim_wfn_from_geometry_basis_average(ctx, 20, z, xyz, 0, "sto-3g", energy);
}

/* The reference: energy, shell, occupations and group */
static int run_reference(aim_ctx *ctx)
{
    const double t0 = wall_s();
    double e_avg = NAN;
    aim_wfn *ref = make_reference(ctx, &e_avg);
    CHECK(ref != NULL, "the average-of-configuration reference of C20: %s", aim_last_error_detail());
    const aim_scf_sym_report *r = &ref->scf_sym;
    printf("average-of-configuration reference of neutral C20 (STO-3G), %.1f s\n", wall_s() - t0);
    printf("  E = %.10f Ha (PySCF fractional-occupation RHF -746.9729839129), %d iterations\n", e_avg, (int)r->rohf_target_open_iterations);
    printf("  shell: %d orbitals at %.8f Ha (PySCF +0.0436242026), %d electron pairs; gaps %.6f below, %.6f above\n",
           (int)r->rohf_target_open_dim, r->rohf_target_open_energy, (int)r->rohf_target_open_pairs,
           r->rohf_target_open_gap_below, r->rohf_target_open_gap_above);
    printf("  %s\n", r->flag);
    CHECK(fabs(aim_wfn_nelec(ref) - 120.0) < 1e-9, "the reference holds %.10f electrons", aim_wfn_nelec(ref));
    CHECK(r->rohf_target_open_converged == 1, "the average-of-configuration iteration converged");
    /* the two STO-3G tables agree to a few 1e-9 Ha per atom (their exponents and coefficients differ in the ninth digit) */
    CHECK(fabs(e_avg - (-746.972983912891)) < 5e-7, "energy %.10f against PySCF -746.9729839129", e_avg);
    CHECK(r->rohf_target_open_dim == 4 && r->rohf_target_open_pairs == 1,
          "the shell of the cutoff has %d orbitals and %d pairs: the four-fold g_u shell with one pair", (int)r->rohf_target_open_dim,
          (int)r->rohf_target_open_pairs);
    CHECK(fabs(r->rohf_target_open_energy - 0.0436242026) < 2e-7, "shell energy %.9f against 0.0436242026", r->rohf_target_open_energy);
    CHECK(fabs(r->rohf_target_open_gap_below - 0.292600) < 2e-5 && fabs(r->rohf_target_open_gap_above - 0.186925) < 2e-5,
          "gaps %.6f and %.6f against 0.292600 and 0.186925 (PySCF)", r->rohf_target_open_gap_below, r->rohf_target_open_gap_above);
    int n_two = 0, n_half = 0, n_zero = 0;
    for (int32_t i = 0; i < ref->n_no; ++i) {
        const double o = ref->no_occ[i];
        if (fabs(o - 2.0) < 1e-12) ++n_two;
        else if (fabs(o - 0.5) < 1e-12) ++n_half;
        else if (fabs(o) < 1e-12) ++n_zero;
    }
    CHECK(n_two == 59 && n_half == 4 && n_two + n_half + n_zero == ref->n_no,
          "occupations: %d of 2, %d of 1/2, %d of 0, of %d rows", n_two, n_half, n_zero, (int)ref->n_no);
    aim_sym_group grp;
    memset(&grp, 0, sizeof(grp));
    CHECK(aim_sym_get_wfn(ctx, ref, &grp) == AIM_OK, "the group of the reference density");
    printf("  group of the density: %s, %d operations\n", grp.schoenflies, (int)grp.n_ops);
    const int n_ops = grp.n_ops;
    aim_sym_group_free(&grp);
    CHECK(n_ops == 120, "the density of the reference has %d of the 120 operations of Ih", n_ops);
    aim_wfn_destroy(ref);
    printf("PASS: the average-of-configuration reference of C20\n");
    return 0;
}

/* The same cage with the g_u quartet emptied: the dication has 59 closed orbitals, a boundary between shells, and a closed-shell
 * determinant of the whole group that is aufbau. It is the target that the tangent cap of 512 rotations refused (59 occupied times 41
 * virtual orbitals are 2419), and the contrast with the neutral molecule, whose count ends inside the shell. PySCF's RHF of the
 * dication (C1, no symmetry; the orbital energies of its Fermi region are h_g -0.640493 Ha, g_u -0.313565 and 3 x -0.156255) is
 * -746.7024560100 Ha. About 8 minutes at two threads. */
static int run_dication(aim_ctx *ctx)
{
    double z[20], xyz[60];
    c20_geometry(z, xyz);
    const double t0 = wall_s();
    double e = NAN;
    aim_wfn *w = aim_wfn_from_geometry_basis_target(ctx, 20, z, xyz, 2, 1, AIM_SCF_TARGET_FULL_GROUP, "sto-3g", &e);
    CHECK(w != NULL, "the closed-shell full-group target of C20 2+: %s", aim_last_error_detail());
    const aim_scf_sym_report *r = &w->scf_sym;
    printf("C20 2+, full-group target: E = %.10f Ha (PySCF -746.7024560100), %.0f s\n  %s\n", e, wall_s() - t0, aim_wfn_scf_flag(w));
    CHECK(fabs(aim_wfn_nelec(w) - 118.0) < 1e-9, "the dication holds %.10f electrons", aim_wfn_nelec(w));
    CHECK(fabs(e - (-746.7024560100)) < 5e-7, "energy %.10f against PySCF -746.7024560100", e);
    CHECK(r->rohf_target_status == 3 && r->rohf_target_used == 1 && r->rohf_target_aufbau_ok == 1,
          "the target is certified, returned and aufbau (status %d, used %d, aufbau %d)", (int)r->rohf_target_status,
          (int)r->rohf_target_used, (int)r->rohf_target_aufbau_ok);
    CHECK(r->rohf_target_alpha_defect < 1e-10 && r->rohf_target_beta_defect < 1e-10,
          "the density has the whole group: defects %.2e and %.2e", r->rohf_target_alpha_defect, r->rohf_target_beta_defect);
    CHECK(r->rohf_target_open_dim == 0, "the cutoff of 59 closed orbitals is a boundary between shells (no open shell)");
    const int rotations = 59 * (w->nao - 59);
    printf("  %d occupied-virtual rotations, symmetry-preserving tangent stability %d\n", rotations, (int)r->rohf_target_constrained_stability);
    CHECK(rotations > 512, "above the former cap of the tangent");
    CHECK(r->rohf_target_constrained_stability == AIM_SCF_STABILITY_STABLE, "the state is stable in the symmetry-preserving tangent");
    aim_sym_group grp;
    memset(&grp, 0, sizeof(grp));
    CHECK(aim_sym_get_wfn(ctx, w, &grp) == AIM_OK, "the group of the dication density");
    const int n_ops = grp.n_ops;
    aim_sym_group_free(&grp);
    CHECK(n_ops == 120, "the density has %d of the 120 operations of Ih", n_ops);
    aim_wfn_destroy(w);
    printf("PASS: the closed-shell full-group target of the C20 dication\n");
    return 0;
}

/* The multiplet request of the lowest singlet term of g_u^2: the five states of the five-dimensional gerade irrep. The tokens of the
 * catalog are opaque (the two five-dimensional irreps of Ih, h_g and h_u, differ only by parity, and g_u^2 has no ungerade state):
 * the solver names the one whose singlet sector the active space has. */
static int run_singlet_h(aim_ctx *ctx, size_t first_irrep)
{
    const double t0 = wall_s();
    double e_ref = NAN;
    aim_wfn *seed = make_reference(ctx, &e_ref);
    CHECK(seed != NULL, "the reference seed: %s", aim_last_error_detail());
    fprintf(stderr, "c20-gasscf singlet_h: phase 1 of 2, the reference seed, %.0f s (%d AIM threads)\n", wall_s() - t0, (int)AIM_TEST_THREAD_COUNT);
    CHECK(aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0) == AIM_OK, "symmetry mode");
    aim_gasscf_ensemble_symmetry_catalog *catalog = NULL;
    CHECK(aim_gasscf_ensemble_symmetry_catalog_create(ctx, seed, &catalog) == AIM_OK && catalog, "catalog: %s", aim_last_error_detail());
    printf("catalog: group %s, %d operations, %zu irreps\n", aim_gasscf_ensemble_symmetry_catalog_parent_group(catalog),
           (int)aim_gasscf_ensemble_symmetry_catalog_operation_count(catalog), aim_gasscf_ensemble_symmetry_catalog_irrep_count(catalog));
    for (size_t i = 0; i < aim_gasscf_ensemble_symmetry_catalog_irrep_count(catalog); ++i) {
        aim_gasscf_ensemble_symmetry_identity id;
        CHECK(aim_gasscf_ensemble_symmetry_catalog_identity(catalog, i, &id) == AIM_OK, "identity %zu", i);
        printf("  irrep %zu: dimension %d, partners %d, components %d, token %s\n", i, (int)id.irrep_dimension, (int)id.partner_count,
               (int)id.component_count, id.irrep);
    }
    /* the joint GASSCF of the complete g_u quartet: CAS(2,4) on the 59 doubly occupied rows below it, in the whole group */
    aim_gasscf_spec common;
    memset(&common, 0, sizeof(common));
    common.n_inactive = 59;
    common.n_gas = 1;
    common.gas_norb[0] = 4;
    common.cum_min[0] = common.cum_max[0] = 2;
    common.max_iterations = 200;
    common.grad_tol = 1e-7;
    aim_gasscf_ensemble_result *result = NULL;
    aim_gasscf_ensemble_report report;
    size_t chosen = (size_t)-1;
    for (size_t i = 0; i < aim_gasscf_ensemble_symmetry_catalog_irrep_count(catalog) && !result; ++i) {
        aim_gasscf_ensemble_symmetry_identity id;
        CHECK(aim_gasscf_ensemble_symmetry_catalog_identity(catalog, i, &id) == AIM_OK, "identity %zu", i);
        if (id.irrep_dimension != 5 || i < first_irrep) continue;
        /* the complete multiplet: one gauge-free request for the five states of the irrep, equal weights (the request of the five
         * partner components fails the weighted restoration check of the solver for this irrep, status -9) */
        aim_gasscf_multiplet_request req;
        memset(&req, 0, sizeof(req));
        req.has_multiplicity = 1;
        req.multiplicity = 1;
        req.symmetry_group = id.symmetry_group;
        req.symmetry_fingerprint = id.symmetry_fingerprint;
        req.irrep = id.irrep;
        req.irrep_dimension = 5;
        req.multiplet_ordinal = 0;
        req.raw_weight = 1.0;
        aim_gasscf_ensemble_spec *spec = NULL;
        CHECK(aim_gasscf_ensemble_spec_create_multiplets(&common, 1u, &req, &spec) == AIM_OK && spec, "spec: %s", aim_last_error_detail());
        memset(&report, 0, sizeof(report));
        fprintf(stderr, "c20-gasscf singlet_h: phase 2 of 2, the joint GASSCF of the five-dimensional irrep %zu\n", i);
        const double t1 = wall_s();
        result = aim_wfn_run_gasscf_ensemble(ctx, seed, spec, &report);
        printf("irrep %zu: %s, status %d, %d iterations, E_ens %.10f, gradient %.2e, %.0f s: %s\n", i, result ? "solved" : "refused",
               (int)report.status, (int)report.iterations, report.aggregate_energy_hartree, report.orbital_grad_max, wall_s() - t1,
               report.detail);
        aim_gasscf_ensemble_spec_destroy(spec);
        if (result) chosen = i;
    }
    CHECK(result != NULL, "no five-dimensional irrep gave the singlet multiplet of g_u^2");
    printf("1H_g multiplet of the g_u quartet, CAS(2,4) on %d closed rows, irrep %zu of the catalog, %d joint Newton iterations, %.0f s\n",
           (int)report.n_inactive, chosen, (int)report.iterations, wall_s() - t0);

    /* the certificate of the solve: converged, the complete equal-weight multiplet verified, the space of the quartet and its electrons */
    CHECK(report.converged == 1 && report.status == AIM_OK && report.symmetry_restored == 1 && report.n_states == 5u,
          "the solve is converged (%d), with the complete multiplet verified (%d) of %zu states", (int)report.converged,
          (int)report.symmetry_restored, report.n_states);
    CHECK(report.n_inactive == 59 && report.n_active_orbitals == 4 && report.n_active_electrons == 2,
          "CAS(%d,%d) on %d closed rows", (int)report.n_active_electrons, (int)report.n_active_orbitals, (int)report.n_inactive);
    CHECK(report.has_orbital_grad_max && report.orbital_grad_max <= common.grad_tol, "orbital gradient %.3e above %.1e",
          report.orbital_grad_max, common.grad_tol);
    CHECK(aim_gasscf_ensemble_result_multiplet_count(result) == 1u && aim_gasscf_ensemble_result_state_count(result) == 5u,
          "one multiplet of five states");

    /* the five states of the multiplet have one energy (the orbitals of the average are in the whole group, so that the members
     * are degenerate), the weight 1/5, S = 0 and no partner label */
    double e_min = INFINITY, e_max = -INFINITY, e_mean = 0.0;
    for (size_t k = 0; k < 5u; ++k) {
        aim_gasscf_ensemble_state_info info;
        CHECK(aim_gasscf_ensemble_result_state_info(result, k, &info) == AIM_OK, "state info %zu", k);
        printf("  state %zu: E %.10f Ha, <S^2> %.1e, weight %.3f\n", k, info.physical_energy_hartree, info.s2_expectation,
               info.normalized_weight);
        CHECK(info.solved && info.converged && info.status == AIM_OK && info.irrep_dimension == 5 && info.irrep_component == -1 &&
              info.has_multiplicity && info.multiplicity == 1 && fabs(info.s2_expectation) < 1e-8 &&
              fabs(info.normalized_weight - 0.2) < 1e-14 && aim_gasscf_ensemble_result_state_wfn(result, k) != NULL,
              "state %zu is a solved singlet of the five-dimensional irrep with weight 1/5", k);
        e_min = fmin(e_min, info.physical_energy_hartree);
        e_max = fmax(e_max, info.physical_energy_hartree);
        e_mean += 0.2 * info.physical_energy_hartree;
    }
    printf("  average %.10f Ha (PySCF SA-CASSCF(2,4) of the five states: -747.1205799031), spread of the five states %.2e Ha\n",
           report.aggregate_energy_hartree, e_max - e_min);
    CHECK(e_max - e_min < 1e-7, "the five members of the multiplet are degenerate to %.2e Ha", e_max - e_min);
    CHECK(fabs(e_mean - report.aggregate_energy_hartree) < 1e-10, "the weighted mean of the states is the aggregate energy");
    /* PySCF takes the same STO-3G through its own table (the energies of the reference differ by 5.5e-8 Ha, as that of the
     * average-of-configuration density), and its orbitals are free to leave the group, which they did not */
    CHECK(fabs(report.aggregate_energy_hartree - (-747.1205799031)) < 5e-7, "SA-CASSCF energy %.10f against PySCF -747.1205799031",
          report.aggregate_energy_hartree);
    /* the lowest term of g_u^2 is the triplet, 25.3 mEh below this multiplet (PySCF SA-CASSCF -747.1458838860 for its six states, 3T_1g
     * and 3T_2g degenerate to 1e-10 by the hidden symmetry of the exchange integrals of the quartet): the state of this case is the
     * lowest singlet term, not the ground term of the molecule in Ih */
    printf("  ground term of g_u^2: the triplet 3T_1g + 3T_2g, PySCF -747.1458838860 Ha (%.1f mEh below this multiplet); next singlets "
           "1G_g -747.1175842 and 1A_g -747.0659950 Ha\n", 1000.0 * (report.aggregate_energy_hartree - (-747.1458838860)));

    /* the density of the average has the whole group, and its natural orbitals say it: 59 doubly occupied rows and the quartet at 1/2
     * (a one-electron density of the group is a multiple of the identity on an irreducible shell) */
    const aim_wfn *aggregate = aim_gasscf_ensemble_result_aggregate_wfn(result);
    CHECK(aggregate != NULL && aggregate->n_no == 63, "the aggregate holds the 59 inactive and the 4 active natural orbitals");
    int n_two = 0, n_half = 0;
    for (int32_t i = 0; i < aggregate->n_no; ++i) {
        if (fabs(aggregate->no_occ[i] - 2.0) < 1e-9) ++n_two;
        else if (fabs(aggregate->no_occ[i] - 0.5) < 1e-7) ++n_half;
    }
    printf("  natural occupations of the average: %d of 2 and %d of 1/2 (the active ones: %.8f %.8f %.8f %.8f)\n", n_two, n_half,
           aggregate->no_occ[59], aggregate->no_occ[60], aggregate->no_occ[61], aggregate->no_occ[62]);
    CHECK(n_two == 59 && n_half == 4, "natural occupations: %d of 2 and %d of 1/2", n_two, n_half);
    aim_sym_group grp;
    memset(&grp, 0, sizeof(grp));
    CHECK(aim_sym_get_wfn(ctx, aggregate, &grp) == AIM_OK, "the group of the aggregate density");
    printf("  group of the density of the average: %s, %d operations\n", grp.schoenflies, (int)grp.n_ops);
    const int n_ops = grp.n_ops;
    aim_sym_group_free(&grp);
    CHECK(n_ops == 120, "the density of the average has %d of the 120 operations of Ih", n_ops);
    printf("PASS: the Ih GASSCF state of neutral C20, 1H_g\n");
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_symmetry_catalog_destroy(catalog);
    aim_wfn_destroy(seed);
    return 0;
}

int main(int argc, char **argv)
{
    const char *which = argc > 1 ? argv[1] : "reference";
    setvbuf(stdout, NULL, _IOLBF, 0); /* a long case reports its progress as it goes */
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    int rc = 2;
    if (strcmp(which, "reference") == 0) rc = run_reference(ctx);
    else if (strcmp(which, "singlet_h") == 0) rc = run_singlet_h(ctx, argc > 2 ? (size_t)atoi(argv[2]) : 0u);
    else if (strcmp(which, "dication") == 0) rc = run_dication(ctx);
    else fprintf(stderr, "unknown case: %s\n", which);
    aim_ctx_destroy(ctx);
    return rc;
}
