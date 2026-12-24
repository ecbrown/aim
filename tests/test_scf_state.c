/*
 * test_scf_state.c -- what the native SCF says about the state it converged to.
 *
 * The iteration occupies the lowest orbitals of the Fock operator of each step, so a converged state is aufbau unless the
 * operator the energies come from differs from the converged one; the SCF refuses a state whose occupied orbital lies above a
 * virtual one (AIM_SCF_AUFBAU_TOL). A shell of degenerate orbitals that the closed-shell density occupies unlike one another is
 * a broken symmetry: it is flagged, never refused (it can be the ground state), and the SCF is repeated with whole levels
 * occupied, the symmetric configuration, whose energy against that of the broken state says which it is.
 *
 *   clean   CH4, NH3, H2O, HCl, benzene and Li2 at 20 bohr: no shell is split, the state is aufbau, nothing is flagged, and
 *           aim_last_error_detail() is empty after the call.
 *   broken  OH- (R = 1.83 bohr), HF (R = 1.733 bohr), CO (2.13) and HCO+ (the corpus geometry) in the compact basis of the library:
 *           the sigma^8 pi^2 determinant is the RHF ground state of OH- and HF there (the basis does not bind the pi shell), below
 *           the cylindrical sigma^6 pi^4 (1.09 Ha for OH-); the cylindrical state of CO and HCO+ is a saddle with a broken minimum
 *           19 mEh below it. The shell of the pi pair is flagged, the symmetric configuration is converged and higher, and the
 *           words, in the report, in aim_wfn_scf_flag() and in aim_last_error_detail(), say so and name the GASSCF route. N2
 *           (2.074 bohr, 16 mEh) breaks the axial group without splitting the occupation of a level: said, in its orientation.
 *           N2 and CO in cc-pVDZ, where the cylindrical state is the minimum, come back cylindrical with no flag, an empty
 *           detail and the certificate of D_infinity_h and C_infinity_v, and cylindrical to rounding (the range of the
 *           orientation functional of the state at most 1e-12; the density itself is measured by c_scf_linear_symmetry).
 *   annulene  [4]annulene in the planar rectangle of tests/test_observables_aromaticity.c (D2h, 8 operations), compact basis: the
 *           lowest closed-shell determinant that the solver finds is invariant under 4 of them (orbital certificate C2v) with no
 *           shell of the core Hamiltonian split and no continuous group: it is flagged as a broken symmetry that was not compared,
 *           in the report, in aim_wfn_scf_flag() and in aim_last_error_detail(), with the GASSCF route named, and the count of
 *           operations of the flag is that of the orbital certificate.
 *   symmetric  the cylindrical state of CO, asked for by name (AIM_SCF_TARGET_FULL_GROUP): the saddle that PySCF's default start
 *           reaches, flagged as the symmetric stationary state that was asked for and not the lowest, with its two certified
 *           negative modes and the energy of the lowest reference.
 *   layout  a basis with a linear dependence (HF and a copy of the valence p shell of F: the overlap loses three vectors): the
 *           effective-Fock start of the LOWEST route is read in the layout of the solver and is already the stationary state.
 *   ROHF    triplet O2: ordinary geometry LOWEST selects the independently matched lower C1 root and records its analytic
 *           Newton route. The older D2h core-H root is a distinct, internally unstable state; unseeded C1 instability-correction
 *           and second-order attempts did not converge. A separate explicit-shell full-group call runs the analytic Newton
 *           target; its returned state and the broken reference are checked independently under the continuous axial group,
 *           including the symmetry-preserving Hessian classification.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_test_skip.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(cond, ...) do { if (!(cond)) { fprintf(stderr, "FAIL: "); fprintf(stderr, __VA_ARGS__); fprintf(stderr, "\n"); return 1; } } while (0)

static int clean_case(aim_ctx *ctx, const char *name, int32_t n, const double *Z, const double *xyz, int32_t charge)
{
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, n, Z, xyz, charge, 0, &e);
    CHECK(w != NULL, "%s: the SCF returned nothing: %s", name, aim_last_error_detail());
    const aim_scf_sym_report *r = &w->scf_sym;
    printf("%-8s E %.9f  aufbau %d (gap %+.2e)  split shells %d  Newton route %d start %d\n"
           "         core status/stationary/aufbau/stability %d/%d/%d/%d E %.12f gradient %.3e Hessian-min %.3e split %d\n"
           "              overlap %.3e HVP-linearity %.3e stabilizer %s (%d ops) (%s)\n"
           "         Fock status/stationary/aufbau/stability %d/%d/%d/%d E %.12f gradient %.3e Hessian-min %.3e split %d\n"
           "              overlap %.3e HVP-linearity %.3e stabilizer %s (%d ops) (%s)\n"
           "         selected status %d overlap %.3e HVP %.3e stabilizer %s (%d ops) (%s)\n"
           "         iterations core/Fock %d/%d, legacy reason %d, root dE %.3e projector defect %.3e, flag '%s'\n",
           name, e, (int)r->aufbau_ok, r->aufbau_gap, (int)r->n_split,
           (int)r->normal_newton_route, (int)r->normal_newton_selected_start,
           (int)r->normal_newton_core_status, (int)r->normal_newton_core_stationary,
           (int)r->normal_newton_core_aufbau, (int)r->normal_newton_core_stability,
           r->normal_newton_core_energy, r->normal_newton_core_gradient, r->normal_newton_core_hessian_min,
           (int)r->normal_newton_core_split, r->normal_newton_core_overlap_defect, r->normal_newton_core_hvp_error,
           r->normal_newton_core_symmetry_group, (int)r->normal_newton_core_symmetry_ops, r->normal_newton_core_detail,
           (int)r->normal_newton_fock_status, (int)r->normal_newton_fock_stationary,
           (int)r->normal_newton_fock_aufbau, (int)r->normal_newton_fock_stability,
           r->normal_newton_fock_energy, r->normal_newton_fock_gradient, r->normal_newton_fock_hessian_min,
           (int)r->normal_newton_fock_split, r->normal_newton_fock_overlap_defect, r->normal_newton_fock_hvp_error,
           r->normal_newton_fock_symmetry_group, (int)r->normal_newton_fock_symmetry_ops, r->normal_newton_fock_detail,
           (int)r->normal_newton_status, r->normal_newton_overlap_defect, r->normal_newton_hvp_error,
           r->normal_newton_symmetry_group, (int)r->normal_newton_symmetry_ops, r->normal_newton_detail,
           (int)r->normal_newton_core_iterations, (int)r->normal_newton_fock_iterations,
           (int)r->normal_newton_root_search_reason, r->normal_newton_root_energy_delta,
           r->normal_newton_root_density_defect, r->flag);
    CHECK(r->aufbau_checked == 1 && r->aufbau_ok == 1 && r->aufbau_gap <= 1e-5, "%s: not aufbau (gap %.2e)", name, r->aufbau_gap);
    CHECK(r->normal_newton_route != 0 && r->normal_newton_core_attempts > 0 &&
          r->normal_newton_selected_start >= 1 && r->normal_newton_selected_start <= 3 &&
          r->normal_newton_status == AIM_OK && r->normal_newton_overlap_defect <= 1e-9 &&
          r->normal_newton_hvp_error <= 1e-10 && r->normal_newton_symmetry_group[0] != '\0' &&
          r->normal_newton_symmetry_ops >= 1 &&
          r->normal_newton_stability != AIM_SCF_STABILITY_UNSTABLE &&
          isfinite(r->normal_newton_gradient_max) && r->normal_newton_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL,
          "%s: normal geometry entry lacks an analytic Newton stationarity certificate", name);
    if (r->normal_newton_route == 1 && r->normal_newton_core_status == AIM_OK &&
        r->normal_newton_fock_status == AIM_OK && r->normal_newton_core_stationary &&
        r->normal_newton_fock_stationary && r->normal_newton_core_aufbau && r->normal_newton_fock_aufbau &&
        r->normal_newton_core_split == 0 && r->normal_newton_fock_split == 0 &&
        r->normal_newton_core_stability != AIM_SCF_STABILITY_UNSTABLE &&
        r->normal_newton_fock_stability != AIM_SCF_STABILITY_UNSTABLE) {
        int expected_start = 1;
        if (r->normal_newton_fock_energy < r->normal_newton_core_energy - 1e-10 ||
            (fabs(r->normal_newton_fock_energy - r->normal_newton_core_energy) <= 1e-10 &&
             r->normal_newton_core_stability != AIM_SCF_STABILITY_STABLE &&
             r->normal_newton_fock_stability == AIM_SCF_STABILITY_STABLE)) expected_start = 2;
        CHECK(r->normal_newton_selected_start == expected_start,
              "%s: direct LOWEST did not select the lower candidate or deterministic energy-tie winner (%d, expected %d)",
              name, (int)r->normal_newton_selected_start, expected_start);
        const double selected_energy = (expected_start == 1) ? r->normal_newton_core_energy : r->normal_newton_fock_energy;
        CHECK(fabs(e - selected_energy) <= 1e-9,
              "%s: returned energy %.12f differs from selected Newton start %.12f", name, e, selected_energy);
        CHECK(r->normal_newton_core_overlap_defect <= 1e-9 && r->normal_newton_fock_overlap_defect <= 1e-9 &&
              r->normal_newton_core_hvp_error <= 1e-10 && r->normal_newton_fock_hvp_error <= 1e-10,
              "%s: one direct Newton root lacks its overlap/HVP certificate (overlap %.3e/%.3e, HVP %.3e/%.3e)",
              name, r->normal_newton_core_overlap_defect, r->normal_newton_fock_overlap_defect,
              r->normal_newton_core_hvp_error, r->normal_newton_fock_hvp_error);
    }
    CHECK(r->n_split == 0 && r->symmetric_tried == 0 && r->flag[0] == '\0', "%s: a shell is flagged: %s", name, r->flag);
    CHECK(aim_last_error_detail()[0] == '\0' && aim_wfn_scf_flag(w)[0] == '\0', "%s: the detail is not empty: %s", name, aim_last_error_detail());
    aim_wfn_destroy(w);
    return 0;
}

static int broken_case(aim_ctx *ctx, const char *name, int32_t n, const double *Z, const double *xyz, int32_t charge, double min_gap)
{
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, n, Z, xyz, charge, 0, &e);
    CHECK(w != NULL, "%s: the SCF returned nothing: %s", name, aim_last_error_detail());
    const aim_scf_sym_report *r = &w->scf_sym;
    printf("%-8s E %.9f  aufbau %d  split shells %d (%d of %d occupied, spread %.3f)  symmetric %d: E_sym %.9f E_broken %.9f  used %d\n"
           "         Newton route %d, core/Fock %d/%d starts, legacy reason %d (%d attempts)\n"
           "         flag: %s\n", name, e, (int)r->aufbau_ok, (int)r->n_split, (int)r->split_occupied, (int)r->split_members, r->split_spread,
           (int)r->symmetric_tried, r->e_symmetric, r->e_broken, (int)r->symmetric_used,
           (int)r->normal_newton_route, (int)r->normal_newton_core_attempts,
           (int)r->normal_newton_fock_attempts, (int)r->normal_newton_root_search_reason,
           (int)r->normal_newton_legacy_attempts, r->flag);
    CHECK(r->normal_newton_route != 0 && r->normal_newton_core_attempts > 0 &&
          r->normal_newton_selected_start >= 1 && r->normal_newton_selected_start <= 3 &&
          r->normal_newton_status == AIM_OK && r->normal_newton_overlap_defect <= 1e-9 &&
          r->normal_newton_hvp_error <= 1e-10 && r->normal_newton_symmetry_group[0] != '\0' &&
          r->normal_newton_symmetry_ops >= 1 &&
          r->normal_newton_stability != AIM_SCF_STABILITY_UNSTABLE &&
          isfinite(r->normal_newton_gradient_max) && r->normal_newton_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL,
          "%s: normal geometry entry lacks an analytic Newton stationarity certificate", name);
    CHECK(r->aufbau_ok == 1, "%s: not aufbau", name);
    CHECK(r->n_split >= 1 && r->split_members == 2 && r->split_occupied == 1 && r->split_spread > 0.5, "%s: the pi pair is not flagged as split", name);
    CHECK(r->symmetric_tried == 1 && r->e_symmetric != 0.0 && r->symmetric_used == 0, "%s: the symmetric configuration was not compared", name);
    CHECK(r->e_symmetric > r->e_broken + min_gap, "%s: the symmetric configuration (%.6f) is not above the broken state (%.6f) by %.3f Ha", name, r->e_symmetric, r->e_broken, min_gap);
    CHECK((r->e_sym_filled == 0.0 || r->e_sym_filled > r->e_broken) && (r->e_sym_emptied == 0.0 || r->e_sym_emptied > r->e_broken),
          "%s: a symmetric configuration (%.6f, %.6f) is below the broken state (%.6f)", name, r->e_sym_filled, r->e_sym_emptied, r->e_broken);
    CHECK(fabs(e - r->e_broken) < 1e-9, "%s: the energy returned is not that of the broken state", name);
    CHECK(strstr(r->flag, "symmetry-broken solution") != NULL && strstr(r->flag, "the symmetric configurations are not lower") != NULL &&
          strstr(r->flag, "higher by") != NULL, "%s: the flag does not say what it found: %s", name, r->flag);
    CHECK(strcmp(aim_last_error_detail(), r->flag) == 0 && strcmp(aim_wfn_scf_flag(w), r->flag) == 0,
          "%s: aim_last_error_detail() and aim_wfn_scf_flag() are not the flag of the report", name);
    aim_wfn_destroy(w);
    return 0;
}

/* CO and HCO+: the cylindrical state is a saddle, the lowest state breaks the symmetry; energies of PySCF 2.15.1 on the same
 * integrals, the stability-followed minimum (two rounds) and the state that its default start reaches. */
static int minimum_case(aim_ctx *ctx, const char *name, int32_t n, const double *Z, const double *xyz, int32_t charge,
                        double e_minimum, double e_saddle)
{
    /* the symmetric configurations of the shell are above the minimum, by less than for the sigma^8 pi^2 states (the saddle is 19 mEh) */
    if (broken_case(ctx, name, n, Z, xyz, charge, 0.01)) return 1;
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, n, Z, xyz, charge, 0, &e);
    CHECK(w != NULL, "%s: the SCF returned nothing: %s", name, aim_last_error_detail());
    CHECK(fabs(e - e_minimum) < 2e-9, "%s: E %.12f, the minimum of PySCF %.12f", name, e, e_minimum);
    CHECK(e < e_saddle - 0.015, "%s: E %.12f is not below the cylindrical saddle %.12f by 15 mEh", name, e, e_saddle);
    CHECK(strstr(w->scf_sym.flag, "available through GASSCF") != NULL, "%s: the flag does not name the GASSCF route: %s", name, w->scf_sym.flag);
    CHECK(w->scf_sym.axial_orbit == 1 && w->scf_sym.axial_oriented == 1 && w->scf_sym.axial_polished == 1 && w->scf_sym.axial_variation > 1e-3,
          "%s: the state of a continuous orbit was not polished and oriented (orbit %d, polished %d, variation %.2e)", name,
          (int)w->scf_sym.axial_orbit, (int)w->scf_sym.axial_polished, w->scf_sym.axial_variation);
    aim_wfn_destroy(w);
    return 0;
}

/* N2: the lowest state breaks the axial group and no level of the core Hamiltonian is occupied unlike its members: no shell is
 * flagged as split, and the state says that it breaks the symmetry, in its canonical orientation. */
static int axial_case(aim_ctx *ctx)
{
    const double Z[2] = {7, 7}, X[6] = {0, 0, 0, 0, 0, 2.074};
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, 2, Z, X, 0, 0, &e);
    CHECK(w != NULL, "N2: the SCF returned nothing: %s", aim_last_error_detail());
    const aim_scf_sym_report *r = &w->scf_sym;
    printf("N2       E %.9f (PySCF minimum -102.141132374, cylindrical saddle -102.125155507)  axial orbit %d polished %d variation %.3e angle %.6f\n"
           "         flag: %s\n", e, (int)r->axial_orbit, (int)r->axial_polished, r->axial_variation, r->axial_angle, r->flag);
    CHECK(fabs(e + 102.14113237391612) < 2e-9, "N2: E %.12f, the minimum of PySCF -102.141132373916", e);
    CHECK(e < -102.125155507084 - 0.015, "N2: E %.12f is not below the cylindrical saddle by 15 mEh", e);
    CHECK(r->aufbau_ok == 1 && r->n_split == 0 && r->axial_orbit == 1 && r->axial_oriented == 1 && r->axial_polished == 1 && r->axial_variation > 1e-3 &&
          r->symmetric_tried == 0, "N2: aufbau %d, split shells %d, orbit %d, polished %d, variation %.2e", (int)r->aufbau_ok,
          (int)r->n_split, (int)r->axial_orbit, (int)r->axial_polished, r->axial_variation);
    CHECK(strstr(r->flag, "symmetry-broken solution") != NULL && strstr(r->flag, "continuous axial symmetry") != NULL &&
          strstr(r->flag, "available through GASSCF") != NULL && strcmp(aim_wfn_scf_flag(w), r->flag) == 0 &&
          strcmp(aim_last_error_detail(), r->flag) == 0, "N2: the flag does not say that the density breaks the axial symmetry: %s", r->flag);
    aim_wfn_destroy(w);
    return 0;
}

/* The same molecules in cc-pVDZ, where the cylindrical RHF state is the lowest state (the search for a negative mode of the orbital
 * Hessian finds none): it has no flag (the report, aim_wfn_scf_flag and aim_last_error_detail() are empty), no continuous orbit of
 * states, and the orbital certificate keeps the whole group of the molecule, D_infinity_h (32 finite operations) for N2 and C_infinity_v (16)
 * for CO. The state that meets the declared convergence is cylindrical to a few 1e-9 only (N2: a range of the orientation functional of
 * 1.8e-10 at the orbital gradient of 2e-10 where the iteration stops, 1.4e-9 in another run), the size of the tolerance of an invariant
 * state, and the broken states of the compact basis have a range of 0.2 (N2) and more: a flag on the cylindrical state is a false claim
 * that its symmetry is broken, and the state is returned polished (aim_scf_axial_orientation), cylindrical to rounding: the range of the
 * orientation functional of the state that comes back is at most 1e-12 (4.6e-14 for N2, 1.2e-13 for CO). */
static int cylindrical_case(aim_ctx *ctx, const char *name, int32_t n, const double *Z, const double *xyz, const char *group,
                            int32_t n_ops)
{
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry_basis(ctx, n, Z, xyz, 0, 0, "cc-pvdz", &e);
    CHECK(w != NULL, "%s/cc-pVDZ: the SCF returned nothing: %s", name, aim_last_error_detail());
    const aim_scf_sym_report *r = &w->scf_sym;
    printf("%-8s cc-pVDZ E %.9f  aufbau %d  split shells %d  axial orbit %d variation %.2e  flag '%s'\n", name, e, (int)r->aufbau_ok,
           (int)r->n_split, (int)r->axial_orbit, r->axial_variation, r->flag);
    CHECK(r->aufbau_ok == 1 && r->n_split == 0 && r->axial_orbit == 0 && r->axial_oriented == 0 && r->symmetric_tried == 0 &&
          r->flag[0] == '\0', "%s/cc-pVDZ: the cylindrical minimum is flagged or oriented (aufbau %d, split shells %d, orbit %d, variation %.2e): %s",
          name, (int)r->aufbau_ok, (int)r->n_split, (int)r->axial_orbit, r->axial_variation, r->flag);
    CHECK(aim_wfn_scf_flag(w)[0] == '\0' && aim_last_error_detail()[0] == '\0',
          "%s/cc-pVDZ: the detail is not empty: '%s' / '%s'", name, aim_wfn_scf_flag(w), aim_last_error_detail());
    CHECK(r->axial_variation <= 1e-12, "%s/cc-pVDZ: the cylindrical minimum is cylindrical to %.2e only (range of the orientation functional), not to rounding", name,
          r->axial_variation);
    aim_sym_state *st = NULL;
    CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st != NULL, "%s/cc-pVDZ: the symmetry certificate", name);
    CHECK(st->certificate_kind == AIM_SYM_CERT_ORBITAL && strcmp(st->used.schoenflies, group) == 0 && st->n_found == n_ops &&
          st->n_used == n_ops, "%s/cc-pVDZ: the orbital certificate keeps %d of %d operations, %s; expected %s of %d", name,
          (int)st->n_used, (int)st->n_found, st->used.schoenflies, group, (int)n_ops);
    printf("         certificate: %s, %d of %d operations, worst leakage %.2e\n", st->used.schoenflies, (int)st->n_used, (int)st->n_found,
           st->worst_kept_ratio * st->tols.state_tol);
    aim_sym_state_free(st);
    aim_wfn_destroy(w);
    return 0;
}

/* [4]annulene in the planar rectangle of tests/test_observables_aromaticity.c, built there by build_ring_annulene(4, 0, 2.53, 2.96, 0, 2.04):
 * the carbons on a circle at the angles k pi/2 +- 0.28 alt pi/2 (alt the alternation of the two bond lengths), the hydrogens beyond them. */
static void annulene_geometry(double *Z, double *X)
{
    const double r1 = 2.53, r2 = 2.96, r_ch = 2.04;
    const double dtheta = (2.0 * 3.14159265358979323846) / 4.0;
    const double radius = 0.5 * (r1 + r2) / (2.0 * sin(0.5 * dtheta));
    const double alt = (r2 - r1) / (r1 + r2);
    for (int k = 0; k < 4; ++k) {
        const double th = (double)k * dtheta + ((k & 1) ? (-0.28 * alt * dtheta) : (0.28 * alt * dtheta));
        Z[k] = 6.0;
        X[3 * k + 0] = radius * cos(th);
        X[3 * k + 1] = radius * sin(th);
        X[3 * k + 2] = 0.0;
        Z[4 + k] = 1.0;
        X[3 * (4 + k) + 0] = (radius + r_ch) * cos(th);
        X[3 * (4 + k) + 1] = (radius + r_ch) * sin(th);
        X[3 * (4 + k) + 2] = 0.0;
    }
}

/* The lowest closed-shell determinant of the compact basis for that rectangle (E = -147.0303394806 Ha, 88 AOs) is invariant under 4 of the
 * 8 operations of D2h, its orbital certificate is C2v, no shell of the core Hamiltonian is split (aufbau gap 0.198 Ha) and the group is not
 * continuous: it came back with no flag. A broken symmetry of the density is said, with the numbers of the operations and of the
 * defects, whichever way the state is broken, and the orbital certificate agrees with the count. */
static int annulene_case(aim_ctx *ctx)
{
    double Z[8], X[24];
    annulene_geometry(Z, X);
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, 8, Z, X, 0, 0, &e);
    CHECK(w != NULL, "[4]annulene: the SCF returned nothing: %s", aim_last_error_detail());
    const aim_scf_sym_report *r = &w->scf_sym;
    printf("C4H4     E %.10f  aufbau %d (gap %.3f)  split shells %d  group of the integrals %s (%d operations)  density group %d of %d operations,\n"
           "         defect of the kept operations %.2e, of the group %.2e, tolerance %.2e  stability %d  gradient %.2e\n"
           "         flag: %s\n", e, (int)r->aufbau_ok, r->aufbau_gap, (int)r->n_split, r->label, (int)r->n_verified, (int)r->density_group_ops,
           (int)r->density_group_total, r->density_group_defect, r->density_group_lost, r->density_group_tol, (int)r->normal_newton_stability,
           r->normal_newton_gradient_max, r->flag);
    CHECK(fabs(e + 147.0303394806) < 1e-8, "[4]annulene: E %.10f, the state of 1.1.0 is -147.0303394806", e);
    CHECK(r->aufbau_ok == 1 && r->n_split == 0 && r->axial_orbit == 0 && r->symmetric_tried == 0 && strcmp(r->label, "D2h") == 0 &&
          strcmp(r->density_group_label, "D2h") == 0 && r->n_verified == 8, "[4]annulene: the group of the integrals is %s (%d operations), split shells %d, axial orbit %d", r->label,
          (int)r->n_verified, (int)r->n_split, (int)r->axial_orbit);
    CHECK(r->density_group_checked == 1 && r->density_group_total == 8 && r->density_group_ops == 4 && r->density_group_broken == 1,
          "[4]annulene: the density is invariant under %d of %d operations (checked %d, broken %d), not 4 of 8", (int)r->density_group_ops,
          (int)r->density_group_total, (int)r->density_group_checked, (int)r->density_group_broken);
    /* the verdict is not borderline: the operations that the density keeps are invariances to the tolerance of the builds, the ones that it
     * loses are not invariances to any tolerance of the iteration */
    CHECK(r->density_group_defect <= r->density_group_tol && r->density_group_lost > 1e3 * r->density_group_tol,
          "[4]annulene: the defect of the kept operations %.2e and of the group %.2e are not separated by the tolerance %.2e",
          r->density_group_defect, r->density_group_lost, r->density_group_tol);
    CHECK(strstr(r->flag, "symmetry-broken solution") != NULL && strstr(r->flag, "lower symmetry than the nuclear frame") != NULL &&
          strstr(r->flag, "4 of the 8 operations") != NULL && strstr(r->flag, "not compared") != NULL &&
          strstr(r->flag, "available through GASSCF") != NULL, "[4]annulene: the flag does not say that the density breaks the group: '%s'",
          r->flag);
    CHECK(strcmp(aim_wfn_scf_flag(w), r->flag) == 0 && strcmp(aim_last_error_detail(), r->flag) == 0,
          "[4]annulene: aim_last_error_detail() and aim_wfn_scf_flag() are not the flag of the report");
    aim_sym_state *st = NULL;
    CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st != NULL, "[4]annulene: the symmetry certificate");
    CHECK(st->certificate_kind == AIM_SYM_CERT_ORBITAL && st->n_found == 8 && st->n_used == r->density_group_ops &&
          strcmp(st->used.schoenflies, "C2v") == 0, "[4]annulene: the orbital certificate keeps %d of %d operations, %s: the flag says %d of 8",
          (int)st->n_used, (int)st->n_found, st->used.schoenflies, (int)r->density_group_ops);
    printf("         certificate: %s, %d of %d operations, worst leakage of the kept operations %.2e\n", st->used.schoenflies, (int)st->n_used,
           (int)st->n_found, st->worst_kept_ratio * st->tols.state_tol);
    aim_sym_state_free(st);
    aim_wfn_destroy(w);
    return 0;
}

/* The symmetric state of CO, asked for by name, with its labels. */
static int symmetric_case(aim_ctx *ctx)
{
    const double Z[2] = {6, 8}, X[6] = {0, 0, 0, 0, 0, 2.13};
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry_target_field(ctx, 2, Z, X, 0, 0, AIM_SCF_TARGET_FULL_GROUP, NULL, &e);
    CHECK(w != NULL, "CO: the full-group target returned nothing: %s", aim_last_error_detail());
    const aim_scf_sym_report *r = &w->scf_sym;
    printf("CO       full-group E %.12f (PySCF default start -105.753519805951)  reference E %.12f  negative modes %d (lowest curvature %.4f Ha)\n"
           "         flag: %s\n", e, r->rohf_reference_energy, (int)r->rohf_target_unrestricted_negative_modes,
           r->rohf_target_unrestricted_hessian_min, r->flag);
    CHECK(fabs(e + 105.753519805951) < 2e-9, "CO: the symmetric state has E %.12f, PySCF's default start -105.753519805951", e);
    CHECK(r->rohf_target_used == 1 && r->rohf_target_status == 3 && r->axial_orbit == 0 && r->n_split == 0,
          "CO: the full-group state was not returned as the target (used %d, status %d, axial orbit %d)", (int)r->rohf_target_used,
          (int)r->rohf_target_status, (int)r->axial_orbit);
    CHECK(r->rohf_target_unrestricted_stability == AIM_SCF_STABILITY_UNSTABLE && r->rohf_target_unrestricted_negative_modes == 2 &&
          r->rohf_target_unrestricted_hessian_min < -0.34 && r->rohf_target_unrestricted_hessian_min > -0.36,
          "CO: the saddle is not certified with its two negative modes of -0.353 Ha (stability %d, modes %d, lowest %.4f)",
          (int)r->rohf_target_unrestricted_stability, (int)r->rohf_target_unrestricted_negative_modes, r->rohf_target_unrestricted_hessian_min);
    CHECK(fabs(r->rohf_reference_energy + 105.772603696322) < 2e-9 && r->rohf_reference_energy < e - 0.019,
          "CO: the ordinary reference %.12f is not the broken minimum of PySCF -105.772603696322", r->rohf_reference_energy);
    CHECK(strstr(r->flag, "full-group closed-shell HF candidate returned") != NULL &&
          strstr(r->flag, "the symmetric stationary state that was asked for, not the lowest state") != NULL &&
          strstr(r->flag, "a saddle of the energy with 2 certified negative orbital-Hessian modes") != NULL &&
          strcmp(aim_wfn_scf_flag(w), r->flag) == 0 && strcmp(aim_last_error_detail(), r->flag) == 0,
          "CO: the full-group state is not labelled as the symmetric state and a saddle: %s", r->flag);
    aim_wfn_destroy(w);
    return 0;
}

/* A linear dependence of three vectors: HF in the compact basis and an exact copy of the valence p shell of F. */
static int layout_case(aim_ctx *ctx)
{
    enum { NSH = 13, NPRIM = 18 };
    int32_t center[NSH], l[NSH], cart[NSH], group[NSH], norm[NSH], off[NSH + 1];
    double ex[NPRIM], cf[NPRIM];
    int ns = 0, np = 0;
#define SHELL(c_, l_) do { center[ns] = (c_); l[ns] = (l_); cart[ns] = 0; group[ns] = ns; norm[ns] = 1; off[ns] = np; ++ns; } while (0)
#define PRIM(e_, c_) do { ex[np] = (e_); cf[np] = (c_); ++np; } while (0)
    const double z = 9.0, z2 = z * z, zeff = 0.35 * (z - 2.0) + 0.65, zv2 = zeff * zeff;
    SHELL(0, 0); PRIM(180 * z2, 0.0045); PRIM(27 * z2, 0.034); PRIM(5.8 * z2, 0.185); PRIM(1.4 * z2, 0.56);
    SHELL(0, 0); PRIM(0.45 * z2, 1.0);
    SHELL(0, 0); PRIM(0.52 * zv2, 1.0);
    SHELL(0, 0); PRIM(0.14 * zv2, 1.0);
    SHELL(0, 1); PRIM(1.15 * zv2, 1.0);
    SHELL(0, 1); PRIM(0.26 * zv2, 1.0);
    SHELL(0, 2); PRIM(0.55 * zv2, 1.0);
    SHELL(0, 1); PRIM(1.15 * zv2, 1.0);
    SHELL(1, 0); PRIM(260.0, 0.0062); PRIM(39.0, 0.046); PRIM(8.8, 0.22);
    SHELL(1, 0); PRIM(2.10, 1.0);
    SHELL(1, 0); PRIM(0.58, 1.0);
    SHELL(1, 0); PRIM(0.165, 1.0);
    SHELL(1, 1); PRIM(0.85, 1.0);
    off[ns] = np;
#undef SHELL
#undef PRIM
    CHECK(ns == NSH && np == NPRIM, "layout: the test basis has %d shells and %d primitives", ns, np);
    aim_wfn_basis_shells basis = {ns, np, center, l, cart, group, norm, off, ex, cf};
    const double Zn[2] = {9.0, 1.0}, X[6] = {0, 0, 0, 0, 0, 1.73};
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry_shells_field(ctx, 2, Zn, X, 0, 0, &basis, NULL, &e);
    CHECK(w != NULL, "layout: the SCF returned nothing: %s", aim_last_error_detail());
    const aim_scf_sym_report *r = &w->scf_sym;
    printf("HF+p     nao %d  E %.12f  core %d it, effective-Fock start %d it (status %d) E %.12f\n", (int)w->nao, e,
           (int)r->normal_newton_core_iterations, (int)r->normal_newton_fock_iterations, (int)r->normal_newton_fock_status,
           r->normal_newton_fock_energy);
    CHECK(w->nao == 25 && fabs(e + 94.817723614961) < 2e-9, "layout: nao %d, E %.12f (the state of the basis without the copy is -94.817723614961)", (int)w->nao, e);
    /* the effective-Fock determinant of the core-Newton density is already the stationary state; read with the wrong stride (the
     * overlap keeps m = nao - 3 vectors, the start has the leading dimension m) it was a scrambled determinant that took 15 steps */
    CHECK(r->normal_newton_fock_status == AIM_OK && r->normal_newton_fock_iterations <= 6,
          "layout: the effective-Fock start needed %d steps (status %d): it is read in the wrong layout", (int)r->normal_newton_fock_iterations,
          (int)r->normal_newton_fock_status);
    aim_wfn_destroy(w);
    return 0;
}

static int same_basis_expansion(const aim_wfn *left, const aim_wfn *right)
{
    if (!left || !right || left->nao != right->nao || left->n_atoms != right->n_atoms ||
        !left->atomic_Z || !right->atomic_Z || !left->atom_xyz || !right->atom_xyz ||
        !left->ao_term_off || !right->ao_term_off || !left->terms || !right->terms ||
        memcmp(left->atomic_Z, right->atomic_Z, (size_t)left->n_atoms * sizeof(*left->atomic_Z)) != 0 ||
        memcmp(left->atom_xyz, right->atom_xyz, 3u * (size_t)left->n_atoms * sizeof(*left->atom_xyz)) != 0 ||
        memcmp(left->ao_term_off, right->ao_term_off, ((size_t)left->nao + 1u) * sizeof(*left->ao_term_off)) != 0) return 0;
    const int32_t n_terms = left->ao_term_off[left->nao];
    if (n_terms < 0 || right->ao_term_off[right->nao] != n_terms) return 0;
    for (int32_t i = 0; i < n_terms; ++i) {
        const aim_prim_term *a = &left->terms[i], *b = &right->terms[i];
        if (a->alpha != b->alpha || a->weight != b->weight ||
            memcmp(a->center, b->center, sizeof(a->center)) != 0 ||
            memcmp(a->exp_xyz, b->exp_xyz, sizeof(a->exp_xyz)) != 0) return 0;
    }
    return 1;
}

static int same_basis_archive(const aim_wfn_basis_shells *expected, const aim_wfn_basis_shells *actual)
{
    if (!expected || !actual || expected->n_shells != actual->n_shells ||
        expected->n_primitives != actual->n_primitives) return 0;
    const size_t ns = (size_t)expected->n_shells, np = (size_t)expected->n_primitives;
    if (ns == 0 || np == 0 || !expected->center_index || !actual->center_index ||
        !expected->angular_momentum || !actual->angular_momentum || !expected->is_cartesian || !actual->is_cartesian ||
        !expected->group_index || !actual->group_index || !expected->coefficients_are_normalized ||
        !actual->coefficients_are_normalized || !expected->primitive_offsets || !actual->primitive_offsets ||
        !expected->exponents || !actual->exponents || !expected->contraction_coefficients ||
        !actual->contraction_coefficients) return 0;
    return memcmp(expected->center_index, actual->center_index, ns * sizeof(*expected->center_index)) == 0 &&
           memcmp(expected->angular_momentum, actual->angular_momentum, ns * sizeof(*expected->angular_momentum)) == 0 &&
           memcmp(expected->is_cartesian, actual->is_cartesian, ns * sizeof(*expected->is_cartesian)) == 0 &&
           memcmp(expected->group_index, actual->group_index, ns * sizeof(*expected->group_index)) == 0 &&
           memcmp(expected->coefficients_are_normalized, actual->coefficients_are_normalized,
                  ns * sizeof(*expected->coefficients_are_normalized)) == 0 &&
           memcmp(expected->primitive_offsets, actual->primitive_offsets,
                  (ns + 1u) * sizeof(*expected->primitive_offsets)) == 0 &&
           memcmp(expected->exponents, actual->exponents, np * sizeof(*expected->exponents)) == 0 &&
           memcmp(expected->contraction_coefficients, actual->contraction_coefficients,
                  np * sizeof(*expected->contraction_coefficients)) == 0;
}

static int spin_density_difference(const aim_wfn *left, const aim_wfn *right,
                                   double *alpha_max_out, double *beta_max_out)
{
    if (!left || !right || !alpha_max_out || !beta_max_out || left->nao < 1 || left->nao != right->nao ||
        left->n_no < 1 || right->n_no < 1 || !left->no_C || !right->no_C ||
        !left->no_occ || !right->no_occ || left->no_exchange || right->no_exchange ||
        left->mo_C_im || right->mo_C_im) return 0;
    const size_t nao = (size_t)left->nao;
    if (nao > SIZE_MAX / nao / (4u * sizeof(double))) return 0;
    const size_t nn = nao * nao;
    double *density = (double *)calloc(4u * nn, sizeof(*density));
    if (!density) return 0;
    double *Da_left = density;
    double *Db_left = density + nn;
    double *Da_right = density + 2u * nn;
    double *Db_right = density + 3u * nn;
    const aim_wfn *wfns[2] = {left, right};
    double *spin_density[2][2] = {{Da_left, Db_left}, {Da_right, Db_right}};
    int ok = 1;
    for (int w = 0; w < 2 && ok; ++w) {
        const aim_wfn *wfn = wfns[w];
        for (int32_t p = 0; p < wfn->n_no && ok; ++p) {
            const double occ = wfn->no_occ[p];
            int alpha = 0, beta = 0;
            if (fabs(occ) <= 1e-12) continue;
            if (fabs(occ - 2.0) <= 1e-12) {
                alpha = 1;
                beta = 1;
            } else if (fabs(occ - 1.0) <= 1e-12) {
                const uint8_t spin = wfn->no_spin ? wfn->no_spin[p] : AIM_SPIN_ALPHA;
                if (spin == AIM_SPIN_ALPHA) alpha = 1;
                else if (spin == AIM_SPIN_BETA) beta = 1;
                else ok = 0;
            } else {
                ok = 0;
            }
            if (!ok) break;
            for (int32_t mu = 0; mu < wfn->nao; ++mu) {
                const double cmu = wfn->no_C[(size_t)p * nao + (size_t)mu];
                for (int32_t nu = 0; nu < wfn->nao; ++nu) {
                    const double product = cmu * wfn->no_C[(size_t)p * nao + (size_t)nu];
                    const size_t k = (size_t)mu * nao + (size_t)nu;
                    if (alpha) spin_density[w][0][k] += product;
                    if (beta) spin_density[w][1][k] += product;
                }
            }
        }
    }
    double alpha_max = 0.0, beta_max = 0.0;
    if (ok) {
        for (size_t k = 0; k < nn; ++k) {
            alpha_max = fmax(alpha_max, fabs(Da_left[k] - Da_right[k]));
            beta_max = fmax(beta_max, fabs(Db_left[k] - Db_right[k]));
        }
        *alpha_max_out = alpha_max;
        *beta_max_out = beta_max;
    }
    free(density);
    return ok;
}

static int rohf_full_group_case(aim_ctx *ctx)
{
    const double Z[2] = {8.0, 8.0};
    const double xyz[6] = {0.0, 0.0, -1.14, 0.0, 0.0, 1.14};
    double e_default = 0.0, e_target = 0.0;
    aim_wfn *ordinary = aim_wfn_from_geometry(ctx, 2, Z, xyz, 0, 3, &e_default);
    CHECK(ordinary != NULL, "O2 triplet: ordinary lowest-state SCF failed: %s", aim_last_error_detail());
    CHECK(fabs(e_default - (-138.93568829403114)) <= 1e-9,
          "O2 triplet: ordinary LOWEST differs from the independently matched C1 reference (%.15f; route %d start %d; "
          "core E/grad/status/stability %.15f/%.3e/%d/%d; Fock %.15f/%.3e/%d/%d)",
          e_default, (int)ordinary->scf_sym.normal_newton_route,
          (int)ordinary->scf_sym.normal_newton_selected_start,
          ordinary->scf_sym.normal_newton_core_energy, ordinary->scf_sym.normal_newton_core_gradient,
          (int)ordinary->scf_sym.normal_newton_core_status, (int)ordinary->scf_sym.normal_newton_core_stability,
          ordinary->scf_sym.normal_newton_fock_energy, ordinary->scf_sym.normal_newton_fock_gradient,
          (int)ordinary->scf_sym.normal_newton_fock_status, (int)ordinary->scf_sym.normal_newton_fock_stability);
    CHECK(ordinary->scf_sym.normal_newton_route >= 1 && ordinary->scf_sym.normal_newton_route <= 3 &&
          ordinary->scf_sym.normal_newton_selected_start >= 1 && ordinary->scf_sym.normal_newton_selected_start <= 3 &&
          ordinary->scf_sym.normal_newton_core_attempts > 0 &&
          (ordinary->scf_sym.normal_newton_root_search_reason & AIM_SCF_NORMAL_ROOT_SEARCH_OPEN_SHELL) != 0 &&
          isfinite(ordinary->scf_sym.normal_newton_gradient_max) &&
          ordinary->scf_sym.normal_newton_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
          ordinary->scf_sym.normal_newton_status == AIM_OK &&
          ordinary->scf_sym.normal_newton_overlap_defect <= 1e-9 &&
          ordinary->scf_sym.normal_newton_hvp_error <= 1e-10 &&
          ordinary->scf_sym.normal_newton_symmetry_group[0] != '\0' &&
          ordinary->scf_sym.normal_newton_symmetry_ops >= 1 &&
          ordinary->scf_sym.normal_newton_stability != AIM_SCF_STABILITY_UNSTABLE &&
          (ordinary->scf_sym.normal_newton_route == 1 || ordinary->scf_sym.normal_newton_legacy_attempts > 0),
          "O2 triplet: normal LOWEST route did not select an eligible analytic Newton candidate for the signed default state "
          "(route %d, selected start %d, reason %d, legacy starts %d, core/Fock trials %d/%d, refinement trials %d, "
          "gradient %.3e, stability %d minimum %.3e, energy delta %.3e, density defect %.3e)",
          (int)ordinary->scf_sym.normal_newton_route,
          (int)ordinary->scf_sym.normal_newton_selected_start,
          (int)ordinary->scf_sym.normal_newton_root_search_reason,
          (int)ordinary->scf_sym.normal_newton_legacy_attempts,
          (int)ordinary->scf_sym.normal_newton_core_iterations,
          (int)ordinary->scf_sym.normal_newton_fock_iterations,
          (int)ordinary->scf_sym.normal_newton_refinement_iterations,
          ordinary->scf_sym.normal_newton_gradient_max,
          (int)ordinary->scf_sym.normal_newton_stability,
          ordinary->scf_sym.normal_newton_hessian_min,
          ordinary->scf_sym.normal_newton_root_energy_delta,
          ordinary->scf_sym.normal_newton_root_density_defect);

    aim_wfn_basis_shells default_basis;
    CHECK(aim_wfn_get_basis_shells(ordinary, &default_basis) == AIM_OK &&
          default_basis.n_shells == 14 && default_basis.n_primitives == 20 &&
          default_basis.center_index && default_basis.angular_momentum && default_basis.is_cartesian &&
          default_basis.group_index && default_basis.coefficients_are_normalized && default_basis.primitive_offsets &&
          default_basis.exponents && default_basis.contraction_coefficients,
          "O2 triplet: ordinary geometry entry did not expose its exact default shell archive");
    aim_wfn *w = aim_wfn_from_geometry_shells_target(
        ctx, 2, Z, xyz, 0, 3, AIM_SCF_TARGET_FULL_GROUP, &default_basis, &e_target);
    if (!w) fprintf(stderr, "O2 triplet full-group target: %s\n", aim_last_error_detail());
    CHECK(w != NULL, "O2 triplet: explicit full-group Newton target failed: %s", aim_last_error_detail());
    CHECK(same_basis_expansion(ordinary, w),
          "O2 triplet: full-group target AO expansion differs from the ordinary geometry default basis");
    aim_wfn_basis_shells retained_basis;
    CHECK(aim_wfn_get_basis_shells(w, &retained_basis) == AIM_OK &&
          same_basis_archive(&default_basis, &retained_basis),
          "O2 triplet: full-group target did not retain the exact shell archive used by the call");

    const aim_scf_sym_report *r = &w->scf_sym;
    printf("O2 ordinary LOWEST C1 root E %.15f (independent PySCF 2.15.1 reference -138.935688294031140 Ha); analytic Newton route %d, "
           "core/Fock attempts/trials %d/%d/%d/%d, legacy reason/attempts %d/%d, fallback trials %d, root energy/density deltas %.3e/%.3e\n",
           e_default, (int)ordinary->scf_sym.normal_newton_route,
           (int)ordinary->scf_sym.normal_newton_core_attempts,
           (int)ordinary->scf_sym.normal_newton_core_iterations,
           (int)ordinary->scf_sym.normal_newton_fock_attempts,
           (int)ordinary->scf_sym.normal_newton_fock_iterations,
           (int)ordinary->scf_sym.normal_newton_root_search_reason,
           (int)ordinary->scf_sym.normal_newton_legacy_attempts,
           (int)ordinary->scf_sym.normal_newton_refinement_iterations,
           ordinary->scf_sym.normal_newton_root_energy_delta,
           ordinary->scf_sym.normal_newton_root_density_defect);
    printf("O2 triplet full-group E %.12f  broken reference %.12f (sym %d, alpha/beta %.2e/%.2e)  target %.12f (status %d, used %d)\n"
           "         unrestricted stability %d (min %.3e), symmetry-preserving tangent stability %d (min %.3e)\n"
           "         flag: %s\n", e_target, r->rohf_reference_energy, (int)r->rohf_reference_symmetry,
           r->rohf_reference_alpha_defect, r->rohf_reference_beta_defect, r->rohf_target_energy,
           (int)r->rohf_target_status, (int)r->rohf_target_used,
           (int)r->rohf_target_unrestricted_stability, r->rohf_target_unrestricted_hessian_min,
           (int)r->rohf_target_constrained_stability, r->rohf_target_constrained_hessian_min, r->flag);
    printf("         target root aufbau %d, reseed candidates %d: %s\n",
           (int)r->rohf_target_aufbau_ok, (int)r->rohf_target_reoccupation_candidates,
           r->rohf_target_reoccupation_trace);
    printf("         rank-0 core-H trust attempts: %s\n", r->rohf_target_core_rank0_attempts);
    printf("         rank-0 effective-Fock trust attempts: %s\n", r->rohf_target_rank0_attempts);
    if (r->rohf_target_status != 3) {
        printf("Full-group start status %d, seed status %d, seed defects %.3e/%.3e\n"
               "Normalized start checks %d, failures %d, defects %.3e/%.3e\n"
               "Cayley steps %d, defects %.3e/%.3e, failure step %d status %d defects %.3e/%.3e\n"
               "Unit map: %s\nStart detail: %s\nSolver status %d: %s\n",
               (int)r->rohf_target_irrep_start_status, (int)r->rohf_target_seed_certificate_status,
               r->rohf_target_seed_alpha_defect, r->rohf_target_seed_beta_defect,
               (int)r->rohf_target_solver_start_checks, (int)r->rohf_target_solver_start_failures,
               r->rohf_target_solver_start_alpha_defect, r->rohf_target_solver_start_beta_defect,
               (int)r->rohf_target_cayley_accepted_steps,
               r->rohf_target_cayley_alpha_defect, r->rohf_target_cayley_beta_defect,
               (int)r->rohf_target_covariance_failure_step, (int)r->rohf_target_covariance_failure_status,
               r->rohf_target_covariance_failure_alpha_defect, r->rohf_target_covariance_failure_beta_defect,
               r->rohf_target_unit_map,
               r->rohf_target_start_detail, (int)r->rohf_target_last_solver_status,
               r->rohf_target_last_solver_detail);
    }
    CHECK(r->rohf_symmetry_group_kind == 2, "O2 triplet: the continuous axial full-group plan was not used");
    CHECK(r->rohf_reference_symmetry == 0 && isfinite(r->rohf_reference_alpha_defect) &&
          isfinite(r->rohf_reference_beta_defect) &&
          (r->rohf_reference_alpha_defect > 1e-7 || r->rohf_reference_beta_defect > 1e-7),
          "O2 triplet: the ordinary ROHF reference was not independently identified as broken");
    CHECK(r->rohf_target_status == 3 && r->rohf_target_aufbau_ok == 1 && r->rohf_target_used == 1,
          "O2 triplet: the explicit full-group target was not certified and returned as an aufbau state");
    CHECK(r->rohf_target_reoccupation_candidates > 0 && r->rohf_target_reoccupation_trace[0] != '\0',
          "O2 triplet: no complete-irrep reseed candidates were recorded");
    CHECK(r->rohf_target_unrestricted_stability == AIM_SCF_STABILITY_UNCLASSIFIED &&
          isnan(r->rohf_target_unrestricted_hessian_min) &&
          r->rohf_target_constrained_stability == AIM_SCF_STABILITY_STABLE &&
          isfinite(r->rohf_target_constrained_hessian_min) && r->rohf_target_constrained_hessian_min > 0.0,
          "O2 triplet: expected unclassified unrestricted stability and a positive exact constrained Hessian (statuses %d/%d, minima %.3e/%.3e)",
          (int)r->rohf_target_unrestricted_stability, (int)r->rohf_target_constrained_stability,
          r->rohf_target_unrestricted_hessian_min, r->rohf_target_constrained_hessian_min);
    CHECK(r->rohf_target_alpha_defect <= 1e-7 && r->rohf_target_beta_defect <= 1e-7,
          "O2 triplet: the target's alpha or beta density does not pass continuous axial covariance");
    CHECK(fabs(r->rohf_reference_energy - (-138.93568829403114)) <= 1e-8 &&
          fabs(r->rohf_target_energy - (-138.67650305900065)) <= 1e-8,
          "O2 triplet: native roots differ from the independently matched energies (reference %.12f, target %.12f)",
          r->rohf_reference_energy, r->rohf_target_energy);
    CHECK(fabs(e_target - r->rohf_target_energy) <= 1e-10 &&
          r->rohf_target_energy > r->rohf_reference_energy,
          "O2 triplet: the returned target energy does not match the higher full-group root");
    CHECK(strstr(r->flag, "full-group ROHF candidate returned") != NULL &&
          strstr(r->flag, "ordinary symmetry-broken reference") != NULL &&
          strstr(r->flag, "unrestricted stability unclassified") != NULL &&
          strstr(r->flag, "symmetry-preserving tangent stability stable") != NULL &&
          strcmp(aim_last_error_detail(), r->flag) == 0 && strcmp(aim_wfn_scf_flag(w), r->flag) == 0,
          "O2 triplet: the public target flag does not distinguish the two states: %s", r->flag);

    /* Re-evaluate the selected ordinary C1 root with the experimental analytic solver and verify seed immutability. */
    const size_t nmo = (size_t)ordinary->n_no, nao = (size_t)ordinary->nao;
    CHECK(nmo > 0 && nao > 0 && ordinary->no_C && ordinary->no_occ && !ordinary->mo_C_im && !ordinary->no_exchange,
          "O2 triplet: ordinary root is not a supported real scalar determinant seed");
    const size_t ncoeff = nmo * nao;
    double *seed_C = (double *)malloc(ncoeff * sizeof(*seed_C));
    double *seed_occ = (double *)malloc(nmo * sizeof(*seed_occ));
    uint8_t *seed_spin = ordinary->no_spin ? (uint8_t *)malloc(nmo * sizeof(*seed_spin)) : NULL;
    double *seed_dm1 = ordinary->dm1_ao ? (double *)malloc(nao * nao * sizeof(*seed_dm1)) : NULL;
    CHECK(seed_C && seed_occ && (!ordinary->no_spin || seed_spin) && (!ordinary->dm1_ao || seed_dm1),
          "O2 triplet: cannot snapshot the ordinary root for the seed-immutability check");
    memcpy(seed_C, ordinary->no_C, ncoeff * sizeof(*seed_C));
    memcpy(seed_occ, ordinary->no_occ, nmo * sizeof(*seed_occ));
    if (seed_spin) memcpy(seed_spin, ordinary->no_spin, nmo * sizeof(*seed_spin));
    if (seed_dm1) memcpy(seed_dm1, ordinary->dm1_ao, nao * nao * sizeof(*seed_dm1));
    aim_scf_solve_report seed_report = {0};
    aim_wfn *seed_refined = aim_wfn_run_scf(ctx, ordinary, 3, &seed_report);
    double alpha_density_defect = NAN, beta_density_defect = NAN;
    const int density_comparable = seed_refined && spin_density_difference(ordinary, seed_refined,
                                                                            &alpha_density_defect, &beta_density_defect);
    const double seed_energy_delta = seed_refined ? seed_report.energy_ha - e_default : NAN;
    const int seed_immutable = memcmp(seed_C, ordinary->no_C, ncoeff * sizeof(*seed_C)) == 0 &&
                               memcmp(seed_occ, ordinary->no_occ, nmo * sizeof(*seed_occ)) == 0 &&
                               (!seed_spin || memcmp(seed_spin, ordinary->no_spin, nmo * sizeof(*seed_spin)) == 0) &&
                               (!seed_dm1 || memcmp(seed_dm1, ordinary->dm1_ao, nao * nao * sizeof(*seed_dm1)) == 0);
    const int root_match = density_comparable && fabs(seed_energy_delta) <= 1e-8 &&
                           alpha_density_defect <= 1e-7 && beta_density_defect <= 1e-7;
    const int inertia_consistent =
        (seed_report.stability_status == AIM_SCF_STABILITY_UNCLASSIFIED &&
         isnan(seed_report.hessian_min_eigenvalue) && isnan(seed_report.hessian_symmetry_error)) ||
        (seed_report.stability_status == AIM_SCF_STABILITY_STABLE &&
         isfinite(seed_report.hessian_min_eigenvalue) && seed_report.hessian_min_eigenvalue > 0.0 &&
         isfinite(seed_report.hessian_symmetry_error) && seed_report.hessian_symmetry_error <= 1e-7) ||
        (seed_report.stability_status == AIM_SCF_STABILITY_UNSTABLE &&
         isfinite(seed_report.hessian_min_eigenvalue) && seed_report.hessian_min_eigenvalue < 0.0 &&
         isfinite(seed_report.hessian_symmetry_error) && seed_report.hessian_symmetry_error <= 1e-7);
    printf("O2 imported-seed Newton status %d, stationary %d, iterations %d, E %.15f, dE %+.3e, root-match %d\n"
           "         spin-density max defects %.3e/%.3e, seed immutable %d, gradient %.3e, overlap %.3e (seed %.3e)\n"
           "         HVP linearity %.3e, Hessian symmetry %.3e, inertia %d (min %.3e), symmetry %s (%d ops; %d reduced/%d full builds)\n"
           "         detail: %s\n",
           (int)seed_report.status, (int)seed_report.stationary, (int)seed_report.iterations,
           seed_report.energy_ha, seed_energy_delta, root_match,
           alpha_density_defect, beta_density_defect, seed_immutable,
           seed_report.orbital_gradient_max, seed_report.overlap_defect, seed_report.seed_overlap_defect,
           seed_report.hvp_linearity_error, seed_report.hessian_symmetry_error,
           (int)seed_report.stability_status, seed_report.hessian_min_eigenvalue,
           seed_report.symmetry_group, (int)seed_report.symmetry_ops_used,
           (int)seed_report.symmetry_builds_reduced, (int)seed_report.symmetry_builds_full,
           seed_report.detail);
    const int seed_quality_ok = seed_refined && seed_report.status == AIM_OK && seed_report.converged &&
                                seed_report.stationary && isfinite(seed_report.energy_ha) &&
                                seed_report.orbital_gradient_max <= AIM_NATIVE_SCF_GRADIENT_TOL &&
                                seed_report.overlap_defect <= 1e-9 && seed_report.seed_overlap_defect <= 1e-9 &&
                                isfinite(seed_report.hvp_linearity_error) && seed_report.hvp_linearity_error <= 1e-10 &&
                                inertia_consistent && density_comparable && seed_immutable;
    if (!seed_quality_ok)
        fprintf(stderr, "FAIL: O2 imported-seed Newton control did not return an analytically verified immutable stationary state\n");
    free(seed_C); free(seed_occ); free(seed_spin); free(seed_dm1);
    aim_wfn_destroy(seed_refined);
    CHECK(seed_quality_ok, "O2 triplet: imported-seed Newton failed its gradient/overlap/HVP/inertia/immutability checks");
    aim_wfn_destroy(ordinary);
    aim_wfn_destroy(w);
    return 0;
}

int main(int argc, char **argv)
{
    const char *mode = argc == 2 ? argv[1] : "all";
    const int all = strcmp(mode, "all") == 0;
    const int small = all || strcmp(mode, "small") == 0;
    const int rohf = all || strcmp(mode, "rohf") == 0;
    const int benzene = all || strcmp(mode, "benzene") == 0;
    const int broken = all || strcmp(mode, "broken") == 0;
    const int symmetric = all || strcmp(mode, "symmetric") == 0;
    const int layout = all || strcmp(mode, "layout") == 0;
    const int annulene = all || strcmp(mode, "annulene") == 0;
    CHECK(argc <= 2 && (small || rohf || benzene || broken || symmetric || layout || annulene), "unknown SCF state test case");
    if (strcmp(mode, "rohf") == 0 &&
        aim_test_experimental_skipped("axial ROHF full-group preview deferred to v0.0.5; set AIM_RUN_EXPERIMENTAL=1 to run")) {
        return aim_test_status(0);
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    int rc = 0;
    if (small) {
        {
            const double t = 2.05 / sqrt(3.0);
            const double Z[5] = {6, 1, 1, 1, 1}, X[15] = {0, 0, 0, t, t, t, t, -t, -t, -t, t, -t, -t, -t, t};
            rc |= clean_case(ctx, "CH4", 5, Z, X, 0);
        }
        {
            const double Z[4] = {7, 1, 1, 1}, h = 0.40, rho = 1.80;
            const double X[12] = {0, 0, 0, rho, 0, -h, rho * cos(2.0943951023931953), rho * sin(2.0943951023931953), -h,
                                  rho * cos(4.1887902047863905), rho * sin(4.1887902047863905), -h};
            rc |= clean_case(ctx, "NH3", 4, Z, X, 0);
        }
        {
            const double Z[3] = {8, 1, 1}, X[9] = {0, 0, 0.2217, 0, 1.4309, -0.8867, 0, -1.4309, -0.8867};
            rc |= clean_case(ctx, "H2O", 3, Z, X, 0);
        }
        {
            const double Z[2] = {17, 1}, X[6] = {0, 0, 0, 0, 0, 2.41};
            rc |= clean_case(ctx, "HCl", 2, Z, X, 0);
        }
        {
            /* two atoms far apart: the 2s combinations are a level of the core Hamiltonian to 1e-9, a level and not a shell of the
             * group (sigma_g and sigma_u are of different irreps), and the density that occupies the first is symmetric */
            const double Z[2] = {3, 3}, X[6] = {0, 0, 0, 0, 0, 20.0};
            rc |= clean_case(ctx, "Li2_R20", 2, Z, X, 0);
        }
    }
    if (rohf) rc |= rohf_full_group_case(ctx);
    if (benzene) {
        double Z[12], X[36];
        const double rc_c = 2.64, rc_h = 2.64 + 2.03;
        for (int k = 0; k < 6; ++k) {
            const double a = (double)k * 3.14159265358979323846 / 3.0;
            Z[k] = 6.0; Z[6 + k] = 1.0;
            X[3 * k] = rc_c * cos(a); X[3 * k + 1] = rc_c * sin(a); X[3 * k + 2] = 0.0;
            X[3 * (6 + k)] = rc_h * cos(a); X[3 * (6 + k) + 1] = rc_h * sin(a); X[3 * (6 + k) + 2] = 0.0;
        }
        rc |= clean_case(ctx, "C6H6", 12, Z, X, 0);
    }
    /* the broken state is the ground state */
    if (broken) {
        {
            const double Z[2] = {8, 1}, X[6] = {0, 0, 0, 0, 0, 1.83};
            rc |= broken_case(ctx, "OH-", 2, Z, X, -1, 0.1);
        }
        {
            const double Z[2] = {9, 1}, X[6] = {0, 0, 0, 0, 0, 1.733};
            rc |= broken_case(ctx, "HF", 2, Z, X, 0, 0.1);
        }
        {
            /* the cylindrical state is a saddle (two modes of -0.353 Ha), the minimum 19.1 mEh below it */
            const double Z[2] = {6, 8}, X[6] = {0, 0, 0, 0, 0, 2.13};
            rc |= minimum_case(ctx, "CO", 2, Z, X, 0, -105.772603696322, -105.753519805951);
        }
        {
            const double Z[3] = {1, 6, 8}, X[9] = {0, 0, -2.06, 0, 0, 0, 0, 0, 2.09};
            rc |= minimum_case(ctx, "HCO+", 3, Z, X, +1, -107.385436196284, -107.366325890071);
        }
        rc |= axial_case(ctx);
        {
            /* and the same molecules where the cylindrical state is the minimum */
            const double Zn[2] = {7, 7}, Xn[6] = {0, 0, 0, 0, 0, 2.074};
            rc |= cylindrical_case(ctx, "N2", 2, Zn, Xn, "Dinfh", 32);
            const double Zc[2] = {6, 8}, Xc[6] = {0, 0, 0, 0, 0, 2.13};
            rc |= cylindrical_case(ctx, "CO", 2, Zc, Xc, "Cinfv", 16);
        }
    }
    if (annulene) rc |= annulene_case(ctx);
    if (symmetric) rc |= symmetric_case(ctx);
    if (layout) rc |= layout_case(ctx);
    aim_ctx_destroy(ctx);
    if (rc) return rc;
    printf("PASS: the native SCF reports the aufbau state and the split shells of what it converged to.\n");
    return 0;
}
