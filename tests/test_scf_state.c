/*
 * test_scf_state.c -- what the native SCF says about the state it converged to.
 *
 * The iteration occupies the lowest orbitals of the Fock operator of each step, so a converged state is aufbau unless the
 * operator the energies come from differs from the converged one; the SCF refuses a state whose occupied orbital lies above a
 * virtual one (AIM_SCF_AUFBAU_TOL). A shell of degenerate orbitals that the closed-shell density occupies unlike one another is
 * a broken symmetry: it is flagged, never refused (it can be the ground state), and the SCF is repeated with whole levels
 * occupied, the symmetric configuration, whose energy against that of the broken state says which it is.
 *
 *   clean   CH4, NH3, H2O, N2, benzene and Li2 at 20 bohr: no shell is split, the state is aufbau, nothing is flagged, and
 *           aim_last_error_detail() is empty after the call.
 *   broken  OH- (R = 1.83 bohr) and HF (R = 1.733 bohr) in the compact basis of the library: the sigma^8 pi^2 determinant is the
 *           RHF ground state there (the basis does not bind the pi shell), below the cylindrical sigma^6 pi^4 (1.09 Ha for OH-).
 *           The shell of the pi pair is flagged, the symmetric configuration is converged and higher, and the words, in the report,
 *           in aim_wfn_scf_flag() and in aim_last_error_detail(), say so.
 *   ROHF    triplet O2: the ordinary geometry entry retains its lower default root. A separate explicit-shell full-group call
 *           runs the analytic Newton target; its returned state and the broken reference are checked independently under the
 *           continuous axial group, including the symmetry-preserving Hessian classification.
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
    printf("%-8s E %.9f  aufbau %d (gap %+.2e)  split shells %d  flag '%s'\n", name, e, (int)r->aufbau_ok, r->aufbau_gap, (int)r->n_split, r->flag);
    CHECK(r->aufbau_checked == 1 && r->aufbau_ok == 1 && r->aufbau_gap <= 1e-5, "%s: not aufbau (gap %.2e)", name, r->aufbau_gap);
    CHECK(r->n_split == 0 && r->symmetric_tried == 0 && r->flag[0] == '\0', "%s: a shell is flagged: %s", name, r->flag);
    CHECK(aim_last_error_detail()[0] == '\0' && aim_wfn_scf_flag(w)[0] == '\0', "%s: the detail is not empty: %s", name, aim_last_error_detail());
    aim_wfn_destroy(w);
    return 0;
}

static int broken_case(aim_ctx *ctx, const char *name, int32_t n, const double *Z, const double *xyz, int32_t charge)
{
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, n, Z, xyz, charge, 0, &e);
    CHECK(w != NULL, "%s: the SCF returned nothing: %s", name, aim_last_error_detail());
    const aim_scf_sym_report *r = &w->scf_sym;
    printf("%-8s E %.9f  aufbau %d  split shells %d (%d of %d occupied, spread %.3f)  symmetric %d: E_sym %.9f E_broken %.9f  used %d\n"
           "         flag: %s\n", name, e, (int)r->aufbau_ok, (int)r->n_split, (int)r->split_occupied, (int)r->split_members, r->split_spread,
           (int)r->symmetric_tried, r->e_symmetric, r->e_broken, (int)r->symmetric_used, r->flag);
    CHECK(r->aufbau_ok == 1, "%s: not aufbau", name);
    CHECK(r->n_split >= 1 && r->split_members == 2 && r->split_occupied == 1 && r->split_spread > 0.5, "%s: the pi pair is not flagged as split", name);
    CHECK(r->symmetric_tried == 1 && r->e_symmetric != 0.0 && r->symmetric_used == 0, "%s: the symmetric configuration was not compared", name);
    CHECK(r->e_symmetric > r->e_broken + 0.1, "%s: the symmetric configuration (%.6f) is not above the broken state (%.6f)", name, r->e_symmetric, r->e_broken);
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

static int rohf_full_group_case(aim_ctx *ctx)
{
    const double Z[2] = {8.0, 8.0};
    const double xyz[6] = {0.0, 0.0, -1.14, 0.0, 0.0, 1.14};
    double e_default = 0.0, e_target = 0.0;
    aim_wfn *ordinary = aim_wfn_from_geometry(ctx, 2, Z, xyz, 0, 3, &e_default);
    CHECK(ordinary != NULL, "O2 triplet: ordinary lowest-state SCF failed: %s", aim_last_error_detail());
    CHECK(fabs(e_default - (-138.927878766466847)) <= 1e-9,
          "O2 triplet: ordinary geometry entry changed its signed default-root energy (%.15f)", e_default);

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
    printf("O2 ordinary lowest-state E %.15f (signed default reference -138.927878766466847 Ha)\n", e_default);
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
    CHECK(fabs(r->rohf_reference_energy - (-138.93568829403137)) <= 1e-8 &&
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
    CHECK(argc <= 2 && (small || rohf || benzene || broken), "unknown SCF state test case");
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
            const double Z[2] = {7, 7}, X[6] = {0, 0, 0, 0, 0, 2.074};
            rc |= clean_case(ctx, "N2", 2, Z, X, 0);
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
            rc |= broken_case(ctx, "OH-", 2, Z, X, -1);
        }
        {
            const double Z[2] = {9, 1}, X[6] = {0, 0, 0, 0, 0, 1.733};
            rc |= broken_case(ctx, "HF", 2, Z, X, 0);
        }
    }
    aim_ctx_destroy(ctx);
    if (rc) return rc;
    printf("PASS: the native SCF reports the aufbau state and the split shells of what it converged to.\n");
    return 0;
}
