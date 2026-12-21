/*
 * Native spherical Gaussian CI controls, independent of an imported Hamiltonian.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define REQUIRE(c) do { if (!(c)) { \
    fprintf(stderr, "atomic CI failed at %s:%d (%s)\n", __FILE__, __LINE__, #c); \
    return 1; \
} } while (0)

static int check_resolution(const aim_atomic_ci_result *r, int count)
{
    REQUIRE(r->n_det == count && r->n_states == count && r->complete_roots);
    REQUIRE(r->overlap_min_ratio > 0.0 && r->overlap_defect < 1e-11);
    REQUIRE(r->scalar_defect < 1e-10 && r->reconstruction_defect < 1e-10);
    REQUIRE(r->identity_defect < 1e-11);
    int nr = 0, i = 0;
    while (i < count) {
        const aim_atomic_spectrum_state *s = r->state + i;
        const int n = (2*s->l+1)*(s->two_s+1);
        REQUIRE(s->l >= 0 && s->two_s >= 0 && s->two_j == -1 && n <= count-i);
        REQUIRE(s->parity == 1 || s->parity == -1);
        REQUIRE(isfinite(s->energy_hartree) && (!i || s->energy_hartree >= r->state[i-1].energy_hartree));
        for (int k = 0; k < n; ++k) {
            REQUIRE(s[k].multiplet_id == nr && s[k].member_index == k && s[k].state_id == i+k);
            REQUIRE(s[k].energy_hartree == s->energy_hartree && s[k].converged && s[k].solved);
            REQUIRE(s[k].l == s->l && s[k].two_s == s->two_s && s[k].parity == s->parity);
        }
        ++nr;
        i += n;
    }
    REQUIRE(nr == r->n_multiplets);
    return 0;
}

#define TRANSITION_REQUIRE(c) do { if (!(c)) { \
    fprintf(stderr, "atomic transition RDM failed at %s:%d (%s)\n", \
            __FILE__, __LINE__, #c); \
    goto cleanup; \
} } while (0)

static int transition_pair_matches_archive(const aim_atomic_ci_result *r,
                                           int64_t bra_id, int64_t ket_id)
{
    const size_t n = (size_t)r->n_spin_orbitals, n2 = n*n;
    double *re = (double *)calloc(n2, sizeof(*re));
    double *im = (double *)calloc(n2, sizeof(*im));
    aim_rdm_archive *archive = NULL;
    int status = 1;
    TRANSITION_REQUIRE(re && im);
    for (size_t i = 0; i < n2; ++i) {
        re[i] = 0.25;
        im[i] = -0.5;
    }
    aim_rdm_record view = {0};
    TRANSITION_REQUIRE(aim_atomic_ci_transition_rdm(r, -1, ket_id, n2, re, im, &view) == AIM_ERR_ARG);
    TRANSITION_REQUIRE(re[0] == 0.25 && re[n2-1] == 0.25 && im[0] == -0.5 && im[n2-1] == -0.5);
    TRANSITION_REQUIRE(!view.real_values && !view.imag_values);
    TRANSITION_REQUIRE(aim_atomic_ci_transition_rdm(r, bra_id, ket_id, n2-1, re, im, &view) == AIM_ERR_RANGE);
    TRANSITION_REQUIRE(re[0] == 0.25 && re[n2-1] == 0.25 && im[0] == -0.5 && im[n2-1] == -0.5);
    TRANSITION_REQUIRE(!view.real_values && !view.imag_values);
    TRANSITION_REQUIRE(aim_atomic_ci_transition_rdm(r, bra_id, ket_id, n2, re, im, &view) == AIM_OK);
    TRANSITION_REQUIRE(view.bra_state_id == bra_id && view.ket_state_id == ket_id);
    TRANSITION_REQUIRE(view.rank == 1 && view.n_axes == 2 && view.value_count == n2);
    TRANSITION_REQUIRE(view.real_values == re && view.imag_values == im &&
                       view.dimensions[0] == n && view.dimensions[1] == n);
    TRANSITION_REQUIRE(!strcmp(view.density_kind, "transition") &&
                       !strcmp(view.normalization, "particle_number"));
    TRANSITION_REQUIRE(!strcmp(view.basis_scope, "full") &&
                       !strcmp(view.representation, "complex_spin_orbital"));
    TRANSITION_REQUIRE(!strcmp(view.basis_by_axis[0], r->basis_id) &&
                       !strcmp(view.basis_by_axis[1], r->basis_id));
    TRANSITION_REQUIRE(view.trace_verified && view.has_expected_trace);
    const int64_t ids[2] = {bra_id, ket_id};
    TRANSITION_REQUIRE(aim_atomic_ci_archive(r, 2, ids, &archive) == AIM_OK);
    TRANSITION_REQUIRE(aim_rdm_archive_record_count(archive) == 4);
    aim_rdm_record archived;
    TRANSITION_REQUIRE(aim_rdm_archive_record_info(archive, 1, &archived) == AIM_OK);
    TRANSITION_REQUIRE(view.record_id == archived.record_id &&
                       view.bra_state_id == archived.bra_state_id &&
                       view.ket_state_id == archived.ket_state_id);
    TRANSITION_REQUIRE(view.trace_real == archived.trace_real && view.trace_imag == archived.trace_imag &&
                       view.expected_trace_real == archived.expected_trace_real &&
                       view.expected_trace_imag == archived.expected_trace_imag);
    for (size_t i = 0; i < n2; ++i)
        TRANSITION_REQUIRE(re[i] == archived.real_values[i] && im[i] == archived.imag_values[i]);
    status = 0;
cleanup:
    if (archive) aim_rdm_archive_destroy(archive);
    free(im);
    free(re);
    return status;
}

#undef TRANSITION_REQUIRE

static int analytic_pair(aim_ctx *ctx)
{
    const double a = 0.8, c = 1.0, pi = acos(-1.0), js = 2.0*sqrt(a/pi);
    const int32_t np = 1;
    int32_t l = 0;
    aim_atomic_ci_config cfg = {
        .atomic_number = 2, .n_electrons = 2, .n_shells = 1, .n_primitives = 1,
        .shell_l = &l, .shell_nprim = &np, .prim_exponents = &a, .prim_coeffs = &c
    };
    aim_atomic_ci_result result = {0};
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &result) == AIM_OK);
    REQUIRE(!check_resolution(&result, 1));
    REQUIRE(result.nuclear_mass_me == 0.0 &&
            !strcmp(result.nuclear_mass_source, "clamped_point_nucleus") &&
            !strcmp(result.hamiltonian, "nonrelativistic_coulomb_point_clamped"));
    const double hs = 1.5*a - 2.0*cfg.atomic_number*sqrt(2.0*a/pi);
    REQUIRE(fabs(result.state[0].energy_hartree - (2.0*hs + js)) < 2e-12);
    REQUIRE(result.state[0].l == 0 && result.state[0].two_s == 0);
    aim_rdm_archive *archive = NULL;
    REQUIRE(aim_atomic_ci_archive(&result, 0, NULL, &archive) == AIM_OK);
    aim_atomic_ci_result_free(&result);
    aim_rdm_record rec;
    REQUIRE(aim_rdm_archive_record_info(archive, 0, &rec) == AIM_OK);
    REQUIRE(rec.value_count == 4 && rec.trace_verified && fabs(rec.trace_real - 2.0) < 1e-12);
    for (int i = 0; i < 4; ++i) {
        REQUIRE(fabs(rec.real_values[i] - (i % 3 == 0 ? 1.0 : 0.0)) < 1e-12);
        REQUIRE(fabs(rec.imag_values[i]) < 1e-12);
    }
    aim_rdm_archive_destroy(archive);

    /* Pure p^2. Fourier transforming p_x^2 gives
     * (1-k_x^2/(4a)) exp(-k^2/(8a)). The angular factors 1/3,1/5,1/15
     * give Jxx=49 Js/60, Jxy=43 Js/60, Kxy=3 Js/60. Antisymmetric,
     * traceless symmetric and trace states have interaction Jxy-Kxy,
     * Jxy+Kxy and Jxx+2Kxy, respectively. */
    l = 1;
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &result) == AIM_OK);
    REQUIRE(!check_resolution(&result, 15));
    REQUIRE(result.n_multiplets == 3 && result.full_dimension == 15 && !result.gas_restricted);
    const double hp = 2.5*a - (4.0/3.0)*cfg.atomic_number*sqrt(2.0*a/pi);
    for (int i = 0; i < result.n_states; ++i) {
        const aim_atomic_spectrum_state *s = result.state + i;
        const double f = i < 9 ? 40.0 : (i < 14 ? 46.0 : 55.0);
        REQUIRE(s->l == (i < 9 ? 1 : (i < 14 ? 2 : 0)) && s->two_s == (i < 9 ? 2 : 0));
        REQUIRE(s->parity == 1 && fabs(s->energy_hartree - (2.0*hp + f*js/60.0)) < 2e-11);
    }
    aim_atomic_ci_result_free(&result);
    return 0;
}

static int dipoles(aim_ctx *ctx)
{
    const int32_t l[2] = {0, 1}, np[2] = {1, 1};
    const double a[2] = {0.63, 0.63}, c[2] = {1.0, 1.0};
    const aim_atomic_ci_config cfg = {
        .atomic_number = 1, .n_electrons = 1, .n_shells = 2, .n_primitives = 2,
        .shell_l = l, .shell_nprim = np, .prim_exponents = a, .prim_coeffs = c
    };
    aim_atomic_ci_result r = {0};
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &r) == AIM_OK);
    REQUIRE(!check_resolution(&r, 8));
    REQUIRE(!strcmp(r.m1_status, "clamped_electronic_relative"));
    REQUIRE(r.n_multiplets == 2 && r.state[0].l == 0 && r.state[2].l == 1 && r.state[2].parity == -1);
    const double amp = 0.5 / sqrt(a[0]); /* <p_x|x|s> */
    for (int t = 0; t < 3; ++t) {
        const aim_atomic_operator_component *op = r.e1 + t;
        REQUIRE(op->rank == 1 && op->q == t-1 && op->parity == -1 && op->n_basis == 8);
        REQUIRE(op->kind == AIM_ATOMIC_OPERATOR_ELECTRIC && !strcmp(op->units, "e_bohr"));
        REQUIRE(!strcmp(op->normalization, "Condon_Shortley_spherical_vector"));
        REQUIRE(!strcmp(op->coordinate_frame, "electron_nucleus_relative_origin_at_point_nucleus"));
        REQUIRE(!strcmp(op->basis_id, r.basis_id) && !strcmp(op->operator_id, r.e1[0].operator_id));
        for (int m = 0; m < 3; ++m) {
            const int k = (2+2*m)*8;
            REQUIRE(fabs(op->real_matrix[k] + (m == t ? amp : 0.0)) < 2e-12 && fabs(op->imag_matrix[k]) < 2e-12);
        }
    }
    for (int t = 0; t < 3; ++t) {
        const aim_atomic_operator_component *op = r.m1 + t;
        REQUIRE(op->rank == 1 && op->q == t-1 && op->parity == 1 && op->n_basis == 8);
        REQUIRE(op->kind == AIM_ATOMIC_OPERATOR_MAGNETIC && !strcmp(op->units, "mu_B"));
        REQUIRE(!strcmp(op->operator_id, "electronic_magnetic_dipole_minus_L_gS"));
        REQUIRE(!strcmp(op->normalization, "Condon_Shortley_spherical_vector"));
        REQUIRE(!strcmp(op->coordinate_frame, "electron_nucleus_relative_origin_at_point_nucleus"));
    }
    REQUIRE(fabs(r.m1[1].real_matrix[2*8+2] - (1.0 - 0.5*AIM_G_ELECTRON)) < 2e-12);
    REQUIRE(fabs(r.m1[1].imag_matrix[2*8+2]) < 2e-12);
    REQUIRE(fabs(r.m1[2].real_matrix[1] - AIM_G_ELECTRON/sqrt(2.0)) < 2e-12);
    REQUIRE(fabs(r.m1[0].real_matrix[8] + AIM_G_ELECTRON/sqrt(2.0)) < 2e-12);
    for (int i = 0; i < 64; ++i) {
        const int ti = 8*(i%8) + i/8;
        REQUIRE(fabs(r.m1[2].real_matrix[i] + r.m1[0].real_matrix[ti]) < 2e-12);
        REQUIRE(fabs(r.m1[2].imag_matrix[i] - r.m1[0].imag_matrix[ti]) < 2e-12);
    }
    REQUIRE(r.r2[0].rank == 0 && r.r2[0].q == 0 && r.r2[0].parity == 1);
    REQUIRE(!strcmp(r.r2[0].operator_id, "position_r2_scalar") && !strcmp(r.r2[0].units, "bohr2"));
    REQUIRE(!strcmp(r.r2[0].normalization, "scalar_r_squared"));
    REQUIRE(fabs(r.r2[0].real_matrix[0] - 3.0/(4.0*a[0])) < 2e-12);
    REQUIRE(fabs(r.r2[3].real_matrix[0]) < 2e-12);
    REQUIRE(fabs(r.r2[3].real_matrix[4*8+4] - 1.0/(a[1]*sqrt(6.0))) < 2e-12);
    REQUIRE(fabs(r.r2[3].real_matrix[2*8+2] + 1.0/(2.0*a[1]*sqrt(6.0))) < 2e-12);
    for (int q = -2; q <= 2; ++q) {
        const aim_atomic_operator_component *op = r.r2 + q + 3;
        REQUIRE(op->rank == 2 && op->q == q && op->parity == 1);
        REQUIRE(!strcmp(op->operator_id, "position_r2_quadrupole"));
        REQUIRE(!strcmp(op->normalization, "Condon_Shortley_r_tensor_r_rank2"));
        REQUIRE(!strcmp(op->units, "bohr2"));
    }
    REQUIRE(fabs(r.r2[0].real_matrix[2*8+2] - 5.0/(4.0*a[1])) < 2e-12);
    /* For normalized p_m Gaussians with the same exponent, the Condon–Shortley
     * tensors give <p_+|T_+1|p_0> = -<p_0|T_+1|p_-> = 1/(2 sqrt(2) a)
     * and <p_+|T_+2|p_-> = -1/(2 a). Both spin blocks are identical. */
    REQUIRE(fabs(r.r2[4].real_matrix[6*8+4] - 1.0/(2.0*sqrt(2.0)*a[1])) < 2e-12);
    REQUIRE(fabs(r.r2[4].real_matrix[4*8+2] + 1.0/(2.0*sqrt(2.0)*a[1])) < 2e-12);
    REQUIRE(fabs(r.r2[5].real_matrix[6*8+2] + 1.0/(2.0*a[1])) < 2e-12);
    for (int i = 0; i < 64; ++i) {
        const int ti = 8*(i%8) + i/8;
        REQUIRE(fabs(r.r2[5].real_matrix[i] - r.r2[1].real_matrix[ti]) < 2e-12);
        REQUIRE(fabs(r.r2[5].imag_matrix[i] + r.r2[1].imag_matrix[ti]) < 2e-12);
        REQUIRE(fabs(r.r2[4].real_matrix[i] + r.r2[2].real_matrix[ti]) < 2e-12);
        REQUIRE(fabs(r.r2[4].imag_matrix[i] - r.r2[2].imag_matrix[ti]) < 2e-12);
    }
    aim_rdm_archive *archive = NULL;
    const int64_t bad_ids[2] = {2, 2}, subset[2] = {5, 1};
    REQUIRE(aim_atomic_ci_archive(&r, 2, bad_ids, &archive) == AIM_ERR_ARG && !archive);
    REQUIRE(aim_atomic_ci_archive(&r, 2, subset, &archive) == AIM_OK);
    REQUIRE(aim_rdm_archive_state_count(archive) == 8 && aim_rdm_archive_record_count(archive) == 4);
    aim_rdm_state excluded;
    REQUIRE(aim_rdm_archive_state_info(archive, 0, &excluded) == AIM_OK && excluded.state_id == 0);
    REQUIRE(excluded.solved && excluded.converged && excluded.data_status);
    aim_rdm_record sub;
    REQUIRE(aim_rdm_archive_record_info(archive, 1, &sub) == AIM_OK);
    REQUIRE(sub.bra_state_id == 5 && sub.ket_state_id == 1 && sub.record_id == 41);
    aim_rdm_archive_destroy(archive);
    archive = NULL;
    REQUIRE(!transition_pair_matches_archive(&r, 5, 1));
    REQUIRE(aim_atomic_ci_archive(&r, 0, NULL, &archive) == AIM_OK);
    REQUIRE(aim_rdm_archive_state_count(archive) == 8 && aim_rdm_archive_record_count(archive) == 64);
    aim_rdm_basis_map map;
    REQUIRE(aim_rdm_archive_basis_map_info(archive, 0, &map) == AIM_OK);
    REQUIRE(map.n_parent_functions == 8 && map.n_functions == 8 && !strcmp(map.basis_id, r.basis_id));
    REQUIRE(fabs(map.coefficients_imag[4*8+2] + 1.0/sqrt(2.0)) < 1e-12);
    for (int i = 0; i < 8; ++i) {
        aim_rdm_state state;
        REQUIRE(aim_rdm_archive_state_info(archive, (size_t)i, &state) == AIM_OK);
        REQUIRE(state.state_id == i && state.solved && state.converged && state.energy == r.state[i].energy_hartree);
        for (int j = 0; j < 8; ++j) {
            aim_rdm_record ab, ba;
            REQUIRE(aim_rdm_archive_record_info(archive, (size_t)(i*8+j), &ab) == AIM_OK);
            REQUIRE(aim_rdm_archive_record_info(archive, (size_t)(j*8+i), &ba) == AIM_OK);
            REQUIRE(ab.bra_state_id == i && ab.ket_state_id == j && ab.trace_verified);
            REQUIRE(!strcmp(ab.density_kind, "transition") && !strcmp(ab.basis_by_axis[0], r.basis_id));
            REQUIRE(fabs(ab.trace_real - (i == j ? 1.0 : 0.0)) < 1e-12 && fabs(ab.trace_imag) < 1e-12);
            double norm2 = 0.0;
            for (int k = 0; k < 64; ++k) {
                const int kt = 8*(k%8) + k/8;
                REQUIRE(fabs(ab.real_values[k] - ba.real_values[kt]) < 1e-12);
                REQUIRE(fabs(ab.imag_values[k] + ba.imag_values[kt]) < 1e-12);
                norm2 += ab.real_values[k]*ab.real_values[k] + ab.imag_values[k]*ab.imag_values[k];
            }
            REQUIRE(fabs(norm2 - 1.0) < 2e-12);
            if (i < 2 || j >= 2) continue;
            for (int t = 0; t < 3; ++t) {
                double re = 0.0, im = 0.0;
                for (int k = 0; k < 64; ++k) {
                    re += ab.real_values[k]*r.e1[t].real_matrix[k] - ab.imag_values[k]*r.e1[t].imag_matrix[k];
                    im += ab.real_values[k]*r.e1[t].imag_matrix[k] + ab.imag_values[k]*r.e1[t].real_matrix[k];
                }
                const int allowed = (i-2)/2 == t && i%2 == j;
                REQUIRE(fabs(hypot(re, im) - (allowed ? amp : 0.0)) < 2e-12);
            }
        }
    }
    aim_rdm_archive_destroy(archive);
    aim_atomic_ci_result_free(&r);
    return 0;
}

static int hydrogen_isotope_scaling(aim_ctx *ctx)
{
    const int32_t isotope[3] = {1, 2, 3};
    const double alpha0 = 0.71, coeff = 1.0, pi = acos(-1.0);
    int32_t l = 0, np = 1;
    double reference = 0.0;
    for (int k = 0; k < 3; ++k) {
        aim_nuclear_mass_info mass;
        REQUIRE(aim_nuclear_mass_lookup(1, isotope[k], &mass) == AIM_OK);
        const double reduced = mass.nuclear_mass_me / (mass.nuclear_mass_me + 1.0);
        const double alpha = alpha0 * reduced * reduced;
        aim_atomic_ci_config cfg = {
            .atomic_number = 1, .n_electrons = 1, .mass_number = isotope[k],
            .n_shells = 1, .n_primitives = 1, .shell_l = &l, .shell_nprim = &np,
            .prim_exponents = &alpha, .prim_coeffs = &coeff
        };
        aim_atomic_ci_result result = {0};
        REQUIRE(aim_run_atomic_ci(ctx, &cfg, &result) == AIM_OK);
        REQUIRE(!check_resolution(&result, 2));
        const double clamped = 1.5*alpha0 - 2.0*sqrt(2.0*alpha0/pi);
        REQUIRE(fabs(result.state[0].energy_hartree - reduced*clamped) < 3e-12);
        REQUIRE(fabs(result.state[0].recoil_kinetic_hartree - 1.5*alpha/mass.nuclear_mass_me) < 3e-12);
        REQUIRE(fabs(result.state[0].recoil_mass_polarization_hartree) < 1e-14);
        REQUIRE(result.mass_number == isotope[k] && result.nuclear_mass_me == mass.nuclear_mass_me);
        REQUIRE(result.nuclear_mass_source && strcmp(result.nuclear_mass_source, "clamped_point_nucleus"));
        REQUIRE(!strcmp(result.m1_status, "finite_mass_magnetic_operator_unsupported"));
        REQUIRE(!result.m1[0].real_matrix && !result.m1[1].real_matrix && !result.m1[2].real_matrix);
        REQUIRE(!strcmp(result.e1[0].coordinate_frame,
                        "electron_nucleus_relative_origin_at_point_nucleus"));
        if (k == 0) reference = result.state[0].energy_hartree / reduced;
        else REQUIRE(fabs(result.state[0].energy_hartree / reduced - reference) < 3e-12);
        aim_atomic_ci_result_free(&result);
    }
    const int32_t no_isotope = 0;
    const double alpha = alpha0;
    aim_atomic_ci_config cfg = {
        .atomic_number = 1, .n_electrons = 1, .n_shells = 1, .n_primitives = 1,
        .shell_l = &l, .shell_nprim = &np, .prim_exponents = &alpha, .prim_coeffs = &coeff,
        .nuclear_mass_me = 1836.0
    };
    aim_atomic_ci_result explicit_mass = {0};
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &explicit_mass) == AIM_OK);
    REQUIRE(explicit_mass.mass_number == no_isotope &&
            !strcmp(explicit_mass.nuclear_mass_source, "explicit_input"));
    REQUIRE(explicit_mass.nuclear_mass_uncertainty_me == 0.0 && isnan(explicit_mass.atomic_mass_u));
    aim_atomic_ci_result_free(&explicit_mass);
    cfg.atomic_number = 1;
    cfg.n_electrons = 1;
    cfg.mass_number = 999;
    cfg.nuclear_mass_me = 0.0;
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &explicit_mass) == AIM_ERR_UNSUPPORTED && !explicit_mass.data);
    cfg.atomic_number = 6;
    cfg.n_electrons = 1;
    cfg.mass_number = 12;
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &explicit_mass) == AIM_OK);
    REQUIRE(!strcmp(explicit_mass.nuclear_mass_source,
                    aim_nuclear_mass_source_name(AIM_NUCLEAR_MASS_SOURCE_AME2020_CONVERTED)));
    REQUIRE(explicit_mass.atomic_mass_u == 12.0 && explicit_mass.atomic_mass_uncertainty_u == 0.0);
    REQUIRE(explicit_mass.electron_binding_ha > 0.0 &&
            explicit_mass.electron_binding_model_rms_ha > 0.0 &&
            (explicit_mass.nuclear_mass_flags & AIM_NUCLEAR_MASS_FLAG_ELECTRON_BINDING_APPROX) != 0u);
    aim_atomic_ci_result_free(&explicit_mass);
    return 0;
}

static int helium_recoil_mixing(aim_ctx *ctx)
{
    const int32_t isotope[2] = {3, 4}, l[2] = {0, 1}, np[2] = {1, 1};
    const double alpha = 0.8, coeff[2] = {1.0, 1.0}, pi = acos(-1.0);
    const double z = 2.0, js = 2.0*sqrt(alpha/pi);
    for (int k = 0; k < 2; ++k) {
        aim_nuclear_mass_info mass;
        REQUIRE(aim_nuclear_mass_lookup(2, isotope[k], &mass) == AIM_OK);
        aim_atomic_ci_config cfg = {
            .atomic_number = 2, .n_electrons = 2, .mass_number = isotope[k],
            .n_shells = 2, .n_primitives = 2, .shell_l = l, .shell_nprim = np,
            .prim_exponents = (const double[2]){alpha, alpha}, .prim_coeffs = coeff
        };
        aim_atomic_ci_result result = {0};
        REQUIRE(aim_run_atomic_ci(ctx, &cfg, &result) == AIM_OK);
        REQUIRE(!check_resolution(&result, 28));
        REQUIRE(result.state[0].l == 0 && result.state[0].two_s == 0);
        const double hs = 1.5*alpha - 2.0*z*sqrt(2.0*alpha/pi);
        const double hp = 2.5*alpha - (4.0/3.0)*z*sqrt(2.0*alpha/pi);
        const double es = 2.0*hs + js + 3.0*alpha/mass.nuclear_mass_me;
        const double ep = 2.0*hp + 55.0*js/60.0 + 5.0*alpha/mass.nuclear_mass_me;
        const double v_coul = sqrt(alpha/pi)/sqrt(3.0);
        const double v_mass = -sqrt(3.0)*alpha/mass.nuclear_mass_me;
        const double v = v_coul + v_mass;
        const double gap = hypot(es - ep, 2.0*v);
        const double expected = 0.5*(es + ep - gap);
        const double weight_s = 0.5*(1.0 + (ep - es)/gap);
        const double expected_kinetic = weight_s*(3.0*alpha/mass.nuclear_mass_me) +
                                        (1.0-weight_s)*(5.0*alpha/mass.nuclear_mass_me);
        const double expected_pair = (-2.0*v/gap)*v_mass;
        REQUIRE(fabs(result.state[0].energy_hartree - expected) < 3e-11);
        REQUIRE(fabs(result.state[0].recoil_kinetic_hartree - expected_kinetic) < 3e-11);
        REQUIRE(fabs(result.state[0].recoil_mass_polarization_hartree - expected_pair) < 3e-11);
        REQUIRE(fabs(result.state[0].energy_hartree -
                     (2.0*hs + js + result.state[0].recoil_kinetic_hartree +
                      result.state[0].recoil_mass_polarization_hartree)) > 1e-5);
        aim_atomic_ci_result_free(&result);
    }
    return 0;
}

/* A separate real-AO, fixed M_S implementation diagonalizes a different
 * determinant representation. Compare its lowest states with that slice
 * of the complete LS resolution in the same finite radial basis. */
static int named_basis(aim_ctx *ctx, int z, const char *name, int dim, int ms0_dim)
{
    aim_atomic_ci_config cfg = {.atomic_number = z, .n_electrons = z, .basis_name = name};
    aim_atomic_ci_result r = {0};
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &r) == AIM_OK);
    REQUIRE(!check_resolution(&r, dim));
    REQUIRE(!r.gas_restricted && r.full_dimension == (uint64_t)dim && r.basis.n_shells == 3);
    REQUIRE(r.basis.angular_momentum[2] == 1 && r.basis.n_primitives >= 3);
    REQUIRE(r.n_spin_orbitals == 10 && r.overlap_min_ratio < 1.0);
    const double ground = r.state[0].energy_hartree;
    REQUIRE(!transition_pair_matches_archive(&r, r.state[0].state_id,
                                              r.state[r.n_states-1].state_id));
    aim_fci_config ref;
    aim_fci_config_default(&ref);
    ref.basis_name = name;
    ref.multiplicity = 1;
    ref.n_roots = 5;
    ref.finite_nucleus = 0;
    const double charge = z, origin[3] = {0};
    aim_fci_result fci = {0};
    REQUIRE(aim_run_fci(ctx, 1, &charge, NULL, origin, &ref, &fci) == AIM_OK);
    REQUIRE(fci.n_det == ms0_dim && fci.n_roots == 5 && fci.n_mo == 5);
    int seen = 0;
    for (int i = 0; i < r.n_states; ++i) {
        const aim_atomic_spectrum_state *s = r.state + i;
        if (2*(s->member_index % (s->two_s+1)) != s->two_s) continue;
        if (seen < fci.n_roots) REQUIRE(fabs(fci.energies_ha[seen] - s->energy_hartree) < 2e-10);
        ++seen;
    }
    REQUIRE(seen == ms0_dim);
    aim_fci_result_free(&fci);
    aim_atomic_ci_result_free(&r);

    const int32_t groups[2] = {2, 3}, bound[2] = {z == 2 ? 2 : 4, z};
    cfg.n_gas = 2;
    cfg.gas_norb = groups;
    cfg.cum_min = cfg.cum_max = bound;
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &r) == AIM_OK);
    /* He has 2 electrons in 4 spin-s orbitals. C has a closed s core
     * and 2 electrons in the complete p shell. */
    REQUIRE(!check_resolution(&r, z == 2 ? 6 : 15));
    REQUIRE(r.gas_restricted && r.full_dimension == (uint64_t)dim && r.n_gas == 2);
    REQUIRE(r.gas_norb[1] == 3 && r.cum_min[0] == bound[0] && r.cum_max[1] == z);
    REQUIRE(r.state[0].energy_hartree >= ground - 1e-11);
    REQUIRE(!transition_pair_matches_archive(&r, r.state[0].state_id,
                                              r.state[r.n_states-1].state_id));
    if (z == 6) REQUIRE(r.n_multiplets == 3 && r.state[0].l == 1 && r.state[0].two_s == 2);
    aim_atomic_ci_result_free(&r);

    const int32_t partial[2] = {3, 2};
    cfg.gas_norb = partial;
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &r) == AIM_ERR_ARG && !r.data);
    const int32_t all[1] = {5}, electrons[1] = {z};
    cfg.gas_norb = all;
    cfg.n_gas = 1;
    cfg.cum_min = cfg.cum_max = electrons;
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &r) == AIM_OK);
    REQUIRE(!r.gas_restricted && r.n_det == dim && fabs(r.state[0].energy_hartree - ground) < 1e-11);
    aim_atomic_ci_result_free(&r);
    return 0;
}

/* Cross-check the embedded Dyall v2z registry through two public solver
 * representations. The atomic path resolves complete LS multiplets, while
 * aim_run_fci diagonalizes the one-centre real-AO determinant space. Energies
 * are compared only within this same finite Gaussian model; this is not an
 * exact-atom or basis-limit claim. */
static int dyall_atomic_crosscheck_one(aim_ctx *ctx, int z)
{
    aim_atomic_ci_config atomic_cfg = {
        .atomic_number = z, .n_electrons = z, .basis_name = "dyall-v2z"
    };
    aim_atomic_ci_result atomic = {0};
    aim_fci_config fci_cfg;
    aim_fci_config_default(&fci_cfg);
    fci_cfg.basis_name = "dyall-v2z";
    fci_cfg.net_charge = 0;
    fci_cfg.multiplicity = z == 1 ? 2 : 1;
    fci_cfg.n_roots = 1;
    fci_cfg.finite_nucleus = 0;
    const double charge = (double)z;
    const double origin[3] = {0.0, 0.0, 0.0};
    aim_fci_result molecular = {0};
    int status = 1;
    const int expected_atomic_dimension = z == 1 ? 18 : 153;
    const int expected_molecular_dimension = z == 1 ? 9 : 81;

    if (aim_run_atomic_ci(ctx, &atomic_cfg, &atomic) != AIM_OK ||
        check_resolution(&atomic, expected_atomic_dimension) != 0 ||
        atomic.n_spin_orbitals != 18 || atomic.basis.n_shells != 7 ||
        atomic.basis.n_primitives != 7 || atomic.n_electrons != z ||
        !atomic.hamiltonian ||
        strcmp(atomic.hamiltonian, "nonrelativistic_coulomb_point_clamped") != 0 ||
        atomic.state[0].l != 0 || atomic.state[0].two_s != (z == 1 ? 1 : 0)) {
        fprintf(stderr, "Dyall v2z atomic CI failed its complete-space checks for Z=%d\n", z);
        goto cleanup;
    }
    if (aim_run_fci(ctx, 1, &charge, NULL, origin, &fci_cfg, &molecular) != AIM_OK ||
        molecular.n_det != expected_molecular_dimension || molecular.n_roots != 1 ||
        molecular.n_mo != 9 || !molecular.energies_ha ||
        !isfinite(molecular.energies_ha[0]) ||
        fabs(molecular.energies_ha[0] - atomic.state[0].energy_hartree) > 2e-10) {
        fprintf(stderr, "Dyall v2z general FCI cross-check failed for Z=%d\n", z);
        goto cleanup;
    }
    status = 0;
cleanup:
    aim_fci_result_free(&molecular);
    aim_atomic_ci_result_free(&atomic);
    return status;
}

static int dyall_atomic_crosscheck(aim_ctx *ctx)
{
    REQUIRE(!dyall_atomic_crosscheck_one(ctx, 1));
    REQUIRE(!dyall_atomic_crosscheck_one(ctx, 2));
    return 0;
}

static int matched_helium_triplet(aim_ctx *ctx)
{
    /* The compact seven-orbital He case in the ChronusQ rolling Zoo
     * (host d69bc938, selected CASCI(2,7) triplet, clamped Coulomb).
     * Recompute all 91 determinants from the published contracted basis. */
    const int32_t l[5] = {0, 0, 0, 0, 1}, np[5] = {3, 1, 1, 1, 1};
    const double a[7] = {1040, 156, 35.2, 8.4, 2.32, 0.66, 3.4};
    const double c[7] = {0.0062, 0.046, 0.22, 1, 1, 1, 1};
    aim_atomic_ci_config cfg = {
        .atomic_number = 2, .n_electrons = 2, .n_shells = 5, .n_primitives = 7,
        .shell_l = l, .shell_nprim = np, .prim_exponents = a, .prim_coeffs = c
    };
    aim_atomic_ci_result r = {0};
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &r) == AIM_OK);
    REQUIRE(!check_resolution(&r, 91));
    REQUIRE(r.n_spin_orbitals == 14 && r.n_multiplets == 27 && !r.gas_restricted);
    int i = 0;
    while (i < r.n_states && r.state[i].two_s != 2) ++i;
    REQUIRE(i+2 < r.n_states && r.state[i].member_index == 0 &&
            r.state[i].l == 0 && r.state[i].parity == 1);
    REQUIRE(fabs(r.state[i].energy_hartree - (-0.047129669803292251)) < 1e-9);
    double re[14*14], im[14*14], alpha = 0, beta = 0;
    aim_rdm_record record = {0};
    const int64_t id = r.state[i+2].state_id; /* M_S=+1 member. */
    REQUIRE(aim_atomic_ci_transition_rdm(&r, id, id, 14*14, re, im, &record) == AIM_OK);
    for (int p = 0; p < 14; p += 2) {
        alpha += re[p*14+p];
        beta += re[(p+1)*14+p+1];
    }
    REQUIRE(record.trace_verified && fabs(record.trace_real - 2) < 1e-10 &&
            fabs(alpha - 2) < 1e-10 && fabs(beta) < 1e-10);
    aim_atomic_ci_result_free(&r);
    return 0;
}

/* A small oxygen model with four s contractions and one p shell. The
 * full parent has C(14,8) states. Keep four electrons in the first two
 * orthonormal s shells, then admit one excitation from p to either extra s.
 * These nested approximations must use exactly the same radial transform. */
static int oxygen_ladder(aim_ctx *ctx)
{
    const int32_t l[5] = {0, 0, 1, 0, 0}, np[5] = {1, 1, 1, 1, 1};
    const double a[5] = {12.0, 2.1, 0.8, 0.4, 0.16}, c[5] = {1, 1, 1, 1, 1};
    aim_atomic_ci_config cfg = {
        .atomic_number = 8, .n_electrons = 8, .n_shells = 5, .n_primitives = 5,
        .shell_l = l, .shell_nprim = np, .prim_exponents = a, .prim_coeffs = c
    };
    aim_atomic_ci_result r = {0};
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &r) == AIM_ERR_RANGE && !r.data);
    const int32_t group[3] = {2, 3, 2}, hi[3] = {4, 8, 8};
    int32_t lo[3] = {4, 8, 8};
    cfg.n_gas = 3;
    cfg.gas_norb = group;
    cfg.cum_min = lo;
    cfg.cum_max = hi;
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &r) == AIM_OK);
    REQUIRE(!check_resolution(&r, 15) && r.gas_restricted && r.full_dimension == 3003);
    const double e0 = r.state[0].energy_hartree;
    lo[1] = 7;
    REQUIRE(r.cum_min[1] == 8);
    aim_atomic_ci_result_free(&r);
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &r) == AIM_OK);
    REQUIRE(!check_resolution(&r, 95) && r.gas_restricted && r.full_dimension == 3003);
    REQUIRE(r.state[0].energy_hartree <= e0 + 2e-11);
    aim_atomic_ci_result_free(&r);
    return 0;
}

static int refusals(aim_ctx *ctx)
{
    aim_atomic_ci_result result = {0};
    aim_atomic_ci_config cfg = {.atomic_number = 6, .n_electrons = 6, .basis_name = "cc-pvdz"};
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &result) == AIM_ERR_RANGE && !result.data);
    cfg.basis_name = "unavailable";
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &result) == AIM_ERR_UNSUPPORTED && !result.data);
    const int32_t l[2] = {0, 0}, np[2] = {1, 1};
    const double a[2] = {1.0, 1.0}, c[2] = {1.0, 1.0};
    cfg = (aim_atomic_ci_config){
        .atomic_number = 2, .n_electrons = 2, .n_shells = 2, .n_primitives = 2,
        .shell_l = l, .shell_nprim = np, .prim_exponents = a, .prim_coeffs = c
    };
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &result) == AIM_ERR_PRECISION && !result.data);
    cfg.n_primitives = 1;
    REQUIRE(aim_run_atomic_ci(ctx, &cfg, &result) == AIM_ERR_ARG && !result.data);
    return 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    REQUIRE(ctx);
    REQUIRE(!analytic_pair(ctx));
    REQUIRE(!dipoles(ctx));
    REQUIRE(!hydrogen_isotope_scaling(ctx));
    REQUIRE(!helium_recoil_mixing(ctx));
    REQUIRE(!named_basis(ctx, 2, "cc-pvdz", 45, 25));
    REQUIRE(!named_basis(ctx, 6, "sto-3g", 210, 100));
    REQUIRE(!dyall_atomic_crosscheck(ctx));
    REQUIRE(!matched_helium_triplet(ctx));
    REQUIRE(!oxygen_ladder(ctx));
    REQUIRE(!refusals(ctx));
    aim_ctx_destroy(ctx);
    puts("Native atomic LS FCI, isotope recoil, analytic operator tensors and ordered transition densities passed.");
    return 0;
}
