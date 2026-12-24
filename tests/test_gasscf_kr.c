/*
 * test_gasscf_kr.c — Kramers spinor transition RDM and antisymmetrized energy contract
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int expect(int condition, const char *message)
{
    if (!condition) fprintf(stderr, "FAIL: %s\n", message);
    return condition;
}

static size_t i4(size_t n, size_t p, size_t r, size_t q, size_t s)
{
    return (((p * n + r) * n + q) * n + s);
}

static int check_stable_trial_energy_change(void)
{
    const double phi = 0.37, theta = 2.0e-6;
    const double cp = cos(phi), sp = sin(phi);
    const double ct = cos(phi + theta), st = sin(phi + theta);
    const double h0_re[4] = {
        -cp * cp + 2.0 * sp * sp, 0.0,
        0.0, -sp * sp + 2.0 * cp * cp
    };
    const double h0_im[4] = {0.0, 3.0 * cp * sp, -3.0 * cp * sp, 0.0};
    double h1_re[4], h1_im[4];
    memcpy(h1_re, h0_re, sizeof(h1_re));
    memcpy(h1_im, h0_im, sizeof(h1_im));
    h1_re[0] += 4.0e-12;
    h1_re[3] -= 1.0e-12;
    h1_re[1] += 1.5e-12;
    h1_re[2] += 1.5e-12;
    h1_im[1] -= 2.0e-12;
    h1_im[2] += 2.0e-12;
    const double c0_re[4] = {cp, 0.0, 0.0, cp};
    const double c0_im[4] = {0.0, sp, sp, 0.0};
    const double c1_re[4] = {ct, 0.0, 0.0, ct};
    const double c1_im[4] = {0.0, st, st, 0.0};
    const double weights[2] = {0.75, 0.25};
    double delta = NAN, bound = NAN;
    const int32_t rc = aim_gasscf_kr_ci_energy_change(
        2, 2, h0_re, h0_im, h1_re, h1_im, c0_re, c0_im, c1_re, c1_im,
        weights, &delta, &bound);

    /* H0 is U diag(-1,2) U^dagger for the two columns of C0. The
     * state rotation changes its weighted energy by this closed form; the
     * trial-only delta-H term is contracted independently in long double. */
    long double expected = 3.0L * ((long double)weights[0] - (long double)weights[1]) *
                          sinl((long double)theta) * sinl((long double)theta);
    for (int32_t root = 0; root < 2; ++root)
        for (int32_t i = 0; i < 2; ++i)
            for (int32_t j = 0; j < 2; ++j) {
                const size_t ci = (size_t)i * 2u + (size_t)root;
                const size_t cj = (size_t)j * 2u + (size_t)root;
                const size_t hij = (size_t)i * 2u + (size_t)j;
                const long double hr = (long double)h1_re[hij] - (long double)h0_re[hij];
                const long double hi = (long double)h1_im[hij] - (long double)h0_im[hij];
                const long double ar = (long double)c1_re[ci], ai = (long double)c1_im[ci];
                const long double br = (long double)c1_re[cj], bi = (long double)c1_im[cj];
                const long double product_re = hr * br - hi * bi;
                const long double product_im = hr * bi + hi * br;
                expected += (long double)weights[root] * (ar * product_re + ai * product_im);
            }
    int ok = expect(rc == AIM_OK && isfinite(delta) && isfinite(bound) && bound >= 0.0,
                    "stable complex finite-trial energy delta returns a finite value and bound");
    if (rc == AIM_OK) {
        ok &= expect(expected > 0.0L && delta > 0.0 && bound < 0.2 * delta,
                     "the small signed energy increase is resolved against the full operator-scale bound");
        ok &= expect(fabsl((long double)delta - expected) <= 2.0L * (long double)bound,
                     "factored complex weighted CI change matches an independent long-double contraction");
    }

    {
        const double h_re[1] = {-1.0}, h_im[1] = {0.0};
        const double c0_re[1] = {1.0}, c0_im[1] = {0.0};
        const double c1_re[1] = {1.0 + 0x1p-34}, c1_im[1] = {0.0};
        const double w[1] = {1.0};
        double norm_delta = NAN, norm_bound = NAN;
        const int32_t norm_rc = aim_gasscf_kr_ci_energy_change(
            1, 1, h_re, h_im, h_re, h_im, c0_re, c0_im, c1_re, c1_im,
            w, &norm_delta, &norm_bound);
        ok &= expect(norm_rc == AIM_OK && norm_delta < 0.0 && -norm_delta <= norm_bound,
                     "full-H normalization bound covers a small one-column norm defect");
    }

    {
        const double h_re[4] = {0.0, -1.0, -1.0, 0.0};
        const double h_im[4] = {0.0, 0.0, 0.0, 0.0};
        const double c0_re[4] = {1.0, 0.0, 0.0, 1.0};
        const double c0_im[4] = {0.0, 0.0, 0.0, 0.0};
        const double overlap = 0x1p-34;
        const double c1_re[4] = {1.0, overlap, 0.0, sqrt(1.0 - overlap * overlap)};
        const double c1_im[4] = {0.0, 0.0, 0.0, 0.0};
        const double w[2] = {0.5, 0.5};
        double gram_delta = NAN, gram_bound = NAN;
        const int32_t gram_rc = aim_gasscf_kr_ci_energy_change(
            2, 2, h_re, h_im, h_re, h_im, c0_re, c0_im, c1_re, c1_im,
            w, &gram_delta, &gram_bound);
        const long double expected_gram_delta = -(long double)overlap *
            sqrtl(1.0L - (long double)overlap * (long double)overlap);
        ok &= expect(gram_rc == AIM_OK && gram_delta < 0.0 &&
                         fabsl((long double)gram_delta - expected_gram_delta) <=
                             2.0L * (long double)gram_bound &&
                         -gram_delta <= gram_bound,
                     "full Stiefel Gram bound covers the off-diagonal overlap energy counterexample");
    }

    double scaled = NAN, scaled_bound = NAN;
    const int32_t scaled_rc = aim_gasscf_kr_model_scaled_prediction(
        -2.0, 0.75, 1e-15, 0.25, &scaled, &scaled_bound);
    ok &= expect(scaled_rc == AIM_OK && fabs(scaled - 0.453125) < 1e-14 && scaled_bound > 0.0,
                 "backtracked quadratic prediction evaluates -alpha L-alpha squared Q, not alpha P");
    return ok;
}

/* Full two-electron CI in two Kramers pairs of opposite inversion parity.
 * The even, T-invariant subspace has the two closed pairs. An antisymmetric
 * pair transfer of strength lambda/2 gives the exact even-sector matrix
 * [ 0 lambda/2 ; lambda/2 4 ]. Thus dC_ex/dlambda = -1/8 at lambda = 0.
 * The one GAS block has no orbital coordinates and inversion excludes
 * all four singly excited determinants from this response. */
static int check_pair_transfer(void)
{
    const uint64_t det[6] = {3u, 5u, 6u, 9u, 10u, 12u};
    const int32_t partner[4] = {1, 0, 3, 2}, root[1] = {0};
    const double phase[4] = {1.0, -1.0, 1.0, -1.0};
    const double one[1] = {1.0}, zero[256] = {0.0};
    const double ci[6] = {1.0}, tangent[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    double h[16] = {0.0}, dh[16] = {0.0}, dg[256] = {0.0}, op[64] = {0.0};
    int32_t product[16];
    h[10] = h[15] = 2.0;
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b) {
            product[4 * a + b] = a ^ b;
            /* The four matrices are I, -I, inversion, -inversion. */
            op[16 * a + 5 * b] = ((a & 1) ? -1.0 : 1.0) * (a >= 2 && b >= 2 ? -1.0 : 1.0);
        }
    const aim_gasscf_kr_group_action group = {4, product, op, zero};
    for (size_t a = 0u; a < 2u; ++a)
        for (size_t b = 0u; b < 2u; ++b) {
            const double transfer = a == b ? 0.5 : -0.5;
            dg[i4(4u, a, 1u - a, 2u + b, 3u - b)] = transfer;
            dg[i4(4u, 2u + b, 3u - b, a, 1u - a)] = transfer;
        }
    int ok = 1;
    for (int trial = 0; trial < 3; ++trial) {
        /* Next add a T-odd splitting, then a T-even inversion-odd term. */
        if (trial == 1) {
            dh[0] = 1.0;
            dh[5] = -1.0;
        } else if (trial == 2) {
            dh[0] = dh[5] = 0.0;
            dh[2] = dh[8] = dh[7] = dh[13] = 1.0;
        }
        double re[6], im[6], rhs = NAN, residual = NAN;
        const int32_t rc = aim_gasscf_kr_joint_response_from_operator(
            4, 6, 1, 0, 1, partner, phase, zero, det, h, zero, zero, zero,
            dh, zero, dg, zero, NULL, NULL, root, one, zero, ci, zero, one,
            tangent, zero, &group, 1e-10, 1e-10, NULL, re, im, &rhs, &residual);
        if (trial == 0) {
            ok &= expect(rc == AIM_OK && fabs(rhs - 1.0) < 1e-12 && residual < 1e-12,
                         "even pair-transfer perturbation has unit CI RHS and zero residual");
            if (rc == AIM_OK)
                for (int d = 0; d < 6; ++d)
                    ok &= expect(hypot(re[d] + 0.125 * tangent[d], im[d]) < 1e-12,
                                 "exact two-pair response follows the signed even-sector eigenvector derivative");
        } else {
            ok &= expect(rc == AIM_ERR_UNSUPPORTED,
                         trial == 1 ? "T-odd perturbation refused" : "inversion-odd perturbation refused");
        }
    }
    return ok;
}

/* H = diag(0,1,4), selected roots e0 and i e1 with weights (1,0).
 * The weighted step has already supplied the 0/1 rotation. A real symmetric
 * perturbation couples the zero root to the excluded determinant through
 * V21=3/4, giving its missing derivative -i e2/4. */
static int check_zero_root_cp(void)
{
    double h[9] = {0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 4.0};
    double v[9] = {0.0, 0.5, 0.0, 0.5, 0.25, 0.75, 0.0, 0.75, 0.25};
    const double zero[9] = {0.0}, weights[3] = {1.0, 0.0, 0.0};
    const double ci_re[6] = {1.0}, ci_im[6] = {0.0, 0.0, 0.0, 1.0};
    const double dc_re[6] = {0.0, 0.0, -0.5}, dc_im[6] = {0.0, 0.5};
    double re[9], im[9], residual = NAN;
    const int32_t rc = aim_gasscf_kr_ci_zero_weight_cp(
        3, 2, h, zero, v, zero, ci_re, ci_im, dc_re, dc_im, weights,
        1e-9, 1e-11, re, im, &residual);
    int ok = expect(rc == AIM_OK && residual < 1e-12, "isolated zero root satisfies its full linearized CP equation");
    if (rc == AIM_OK) {
        for (int ix = 0; ix < 6; ++ix)
            ok &= expect(hypot(re[ix], im[ix] + (ix == 5 ? 0.25 : 0.0)) < 1e-12,
                         "zero-root correction occupies only the excluded determinant with the exact signed phase");
        for (int row = 0; row < 3; ++row) {
            const int k = 2 * row + 1;
            const double gap = h[4 * row] - 1.0;
            const double forcing = v[3 * row + 1] - (row == 1 ? 0.25 : 0.0);
            ok &= expect(hypot(gap * (dc_re[k] + re[k]), gap * (dc_im[k] + im[k]) + forcing) < 1e-12,
                         "independent componentwise differentiated eigen-equation for the zero-weight root");
        }
    }
    h[8] = 1.0 + 1e-12;
    ok &= expect(aim_gasscf_kr_ci_zero_weight_cp(
                     3, 2, h, zero, v, zero, ci_re, ci_im, dc_re, dc_im, weights,
                     1e-9, 1e-11, re, im, &residual) == AIM_ERR_UNSUPPORTED,
                 "a nearly singular excluded zero-root direction is refused");

    /* Both degenerate roots are now requested and have zero weight. */
    const double eye[9] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
    h[8] = 1.0;
    v[1] = v[3] = 0.0;
    ok &= expect(aim_gasscf_kr_ci_zero_weight_cp(
                     3, 3, h, zero, v, zero, eye, zero, zero, zero, weights,
                     1e-9, 1e-11, re, im, &residual) == AIM_ERR_UNSUPPORTED,
                 "forced mixing of unresolved degenerate zero roots is refused");
    v[5] = v[7] = 0.0;
    ok &= expect(aim_gasscf_kr_ci_zero_weight_cp(
                     3, 3, h, zero, v, zero, eye, zero, zero, zero, weights,
                     1e-9, 1e-11, re, im, &residual) == AIM_OK && residual < 1e-12,
                 "a uniform shift within the degenerate zero block needs no mixing");
    return ok;
}

/* Two real T-even roots in a rotated determinant frame. The identity and
 * central sheet both act as +I on these even-electron determinants. Compare
 * the entire tangent projector, independently of the numerical basis order. */
static int check_weighted_tangents(void)
{
    const int32_t partner[3] = {0, 1, 2};
    const double phase[3] = {1.0, 1.0, 1.0}, zero[18] = {0.0};
    const double action[18] = {1,0,0, 0,1,0, 0,0,1, 1,0,0, 0,1,0, 0,0,1};
    const double a = 1.0 / sqrt(2.0), b = 1.0 / sqrt(6.0), c = 1.0 / sqrt(3.0);
    const double ci[6] = {a, -b, a, b, 0.0, 2.0 * b};
    const double q[3] = {c, -c, c};
    const double weights[4][2] = {{0.5, 0.5}, {0.75, 0.25}, {1.0, 0.0}, {0.0, 1.0}};
    double rotation[6], h[9];
    for (int i = 0; i < 3; ++i) {
        rotation[2 * i] = -a * ci[2 * i + 1];
        rotation[2 * i + 1] = a * ci[2 * i];
        for (int j = 0; j < 3; ++j)
            h[3 * i + j] = ci[2 * i + 1] * ci[2 * j + 1] + 3.0 * q[i] * q[j];
    }
    int ok = 1;
    for (int trial = 0; trial < 4; ++trial) {
        const double *w = weights[trial];
        double tr[18], ti[18];
        int32_t nt = 0;
        const int32_t rc = aim_kr_group_ci_tangent_basis(
            3, 2, 1, partner, phase, zero, partner, phase, zero, 2, action, zero,
            w, ci, zero, 3, 1e-11, tr, ti, &nt);
        const int32_t count = (w[0] > 0.0) + (w[1] > 0.0) + (w[0] != w[1]);
        if (!expect(rc == AIM_OK && nt == count, "only unequal-weight rotations and positive external modes survive"))
            return 0;
        double defect = 0.0;
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j) {
                double expected = w[0] == w[1] ? 0.0 : rotation[i] * rotation[j];
                if (i % 2 == j % 2 && w[i % 2] > 0.0) expected += q[i / 2] * q[j / 2];
                double projected = 0.0;
                for (int k = 0; k < nt; ++k) {
                    projected += tr[6 * k + i] * tr[6 * k + j];
                    defect += fabs(ti[6 * k + i]);
                }
                defect += fabs(projected - expected);
            }
        ok &= expect(defect < 1e-10, "the weighted CI projector retains both sides of physical root rotations");
        if (w[0] == w[1]) continue;

        /* dH_01 = 1/2 and E1-E0 = 1, so Cdot = (-C1/2,C0/2).
         * Differentiate both normalized root expectations in each tangent. */
        double rhs[3] = {0.0}, re[6], im[6], norm = NAN, residual = NAN;
        for (int k = 0; k < nt; ++k)
            for (int i = 0; i < 3; ++i)
                rhs[k] += w[0] * tr[6 * k + 2 * i] * ci[2 * i + 1] +
                          w[1] * tr[6 * k + 2 * i + 1] * ci[2 * i];
        const int32_t response = aim_gasscf_kr_joint_response_step(
            3, 2, 0, nt, 1, partner, phase, zero, partner, phase, zero, h, zero,
            NULL, NULL, NULL, ci, zero, w, tr, ti, rhs, 1e-10, 1e-10,
            NULL, re, im, &norm, &residual);
        ok &= expect(response == AIM_OK && residual < 1e-10 && fabs(norm - a * fabs(w[0] - w[1])) < 1e-10,
                     "the projected response solves the unequal-weight root coupling");
        if (response == AIM_OK)
            for (int i = 0; i < 6; ++i)
                ok &= expect(hypot(re[i] - a * rotation[i], im[i]) < 1e-10,
                             "the physical rotation includes a zero-weight partner in either request position");
    }
    return ok;
}

int main(void)
{
    const int32_t n_spinors = 2;
    const int32_t n_det = 1;
    const uint64_t det[1] = {UINT64_C(3)};
    const double one_re[1] = {1.0}, one_im[1] = {0.0};
    double gamma1_re[4] = {0.0}, gamma1_im[4] = {0.0};
    double gamma2_re[16] = {0.0}, gamma2_im[16] = {0.0};
    double h_re[4] = {0.0}, h_im[4] = {0.0};
    double g_re[16] = {0.0}, g_im[16] = {0.0};
    double tangent_re[4] = {0.0}, tangent_im[4] = {0.0};
    double energy = -1.0, first = -1.0, second = -1.0;
    const double pair_coulomb = 0.375;
    const int32_t pair_partner[2] = {1, 0};
    const double pair_phase_re[2] = {1.0, -1.0}, pair_phase_im[2] = {0.0, 0.0};
    int ok = check_stable_trial_energy_change();
    ok &= check_pair_transfer();
    ok &= check_zero_root_cp();
    ok &= check_weighted_tangents();

    ok &= expect(aim_gasscf_kr_ci_transition_rdm1(n_spinors, n_det, det, one_re, one_im, one_re, one_im,
                                                   gamma1_re, gamma1_im) == AIM_OK,
                 "closed Kramers pair transition 1-RDM builds");
    ok &= expect(aim_gasscf_kr_ci_transition_rdm2(n_spinors, n_det, det, one_re, one_im, one_re, one_im,
                                                   gamma2_re, gamma2_im) == AIM_OK,
                 "closed Kramers pair transition 2-RDM builds");
    ok &= expect(fabs(gamma1_re[0] - 1.0) < 1e-14 && fabs(gamma1_re[3] - 1.0) < 1e-14 &&
                     fabs(gamma1_re[1]) < 1e-14 && fabs(gamma1_re[2]) < 1e-14,
                 "transition 1-RDM is the occupied spinor projector");

    g_re[i4(2u, 0u, 1u, 0u, 1u)] = pair_coulomb;
    g_re[i4(2u, 1u, 0u, 0u, 1u)] = -pair_coulomb;
    g_re[i4(2u, 0u, 1u, 1u, 0u)] = -pair_coulomb;
    g_re[i4(2u, 1u, 0u, 1u, 0u)] = pair_coulomb;
    ok &= expect(fabs(gamma2_re[i4(2u, 0u, 1u, 0u, 1u)] - 1.0) < 1e-14 &&
                     fabs(gamma2_re[i4(2u, 1u, 0u, 0u, 1u)] + 1.0) < 1e-14 &&
                     fabs(gamma2_re[i4(2u, 0u, 1u, 1u, 0u)] + 1.0) < 1e-14 &&
                     fabs(gamma2_re[i4(2u, 1u, 0u, 1u, 0u)] - 1.0) < 1e-14,
                 "transition 2-RDM has the canonical antisymmetric index signs");

    ok &= expect(aim_gasscf_kr_rdm_directional_hessian(n_spinors, pair_partner, pair_phase_re, pair_phase_im,
                                                        h_re, h_im, g_re, g_im,
                                                        gamma1_re, gamma1_im, gamma2_re, gamma2_im,
                                                        tangent_re, tangent_im, 1e-12,
                                                        &energy, &first, &second) == AIM_OK,
                 "Kramers directional energy accepts antisymmetrized integrals");
    ok &= expect(fabs(energy - pair_coulomb) < 1e-13 && fabs(first) < 1e-13 && fabs(second) < 1e-13,
                 "one occupied Kramers pair contracts four antisymmetric terms with the one-quarter factor");

    double ci_h_re[1] = {0.0}, ci_h_im[1] = {0.0};
    ok &= expect(aim_gasscf_kr_ci_build_hamiltonian(n_spinors, n_det, det, h_re, h_im, g_re, g_im,
                                                     1e-12, ci_h_re, ci_h_im) == AIM_OK,
                 "Slater determinant Hamiltonian builds from the antisymmetrized tensor");
    ok &= expect(fabs(ci_h_re[0] - pair_coulomb) < 1e-13 && fabs(ci_h_im[0]) < 1e-13,
                 "determinant Hamiltonian uses the same one-quarter tensor contract");

    {
        const int32_t spinor_partner[2] = {1, 0};
        const double spinor_phase_re[2] = {1.0, -1.0}, spinor_phase_im[2] = {0.0, 0.0};
        const double generator_re[4] = {0.0, 0.2, -0.2, 0.0};
        const double generator_im[4] = {0.0, 0.0, 0.0, 0.0};
        double dh_re[4] = {0.0}, dh_im[4] = {0.0}, dg_re[16] = {0.0}, dg_im[16] = {0.0};
        double unitary_re[4] = {0.0}, unitary_im[4] = {0.0};
        double rotated_h_re[4] = {0.0}, rotated_h_im[4] = {0.0};
        double rotated_g_re[16] = {0.0}, rotated_g_im[16] = {0.0};
        ok &= expect(aim_gasscf_kr_operator_direction(
                         n_spinors, spinor_partner, spinor_phase_re, spinor_phase_im,
                         h_re, h_im, g_re, g_im, generator_re, generator_im, 1e-11,
                         dh_re, dh_im, dg_re, dg_im) == AIM_OK,
                     "complex operator derivative preserves Hermiticity, antisymmetry, and time reversal");
        ok &= expect(aim_gasscf_kr_orbital_retract_transform(
                         n_spinors, spinor_partner, spinor_phase_re, spinor_phase_im,
                         generator_re, generator_im, h_re, h_im, g_re, g_im, 1e-11,
                         unitary_re, unitary_im, rotated_h_re, rotated_h_im, rotated_g_re, rotated_g_im) == AIM_OK,
                     "Cayley orbital retraction transforms the exact spinor Hamiltonian");
        ok &= expect(fabs(unitary_re[1]) > 1e-3 && fabs(rotated_g_re[i4(2u, 0u, 1u, 0u, 1u)] - pair_coulomb) < 1e-12,
                     "nonzero Kramers rotation is unitary and preserves the filled-pair interaction energy");
    }

    const int32_t pair_first[2] = {0, 2}, pair_second[2] = {1, 3}, pair_space[2] = {0, 0};
    const int32_t gas_norb[1] = {2}, cum_min[1] = {2}, cum_max[1] = {2};
    uint64_t *gas_determinants = NULL;
    int32_t n_gas_det = 0;
    ok &= expect(aim_gasscf_kr_gas_enumerate(2, 2, 1, pair_first, pair_second, pair_space,
                                              gas_norb, cum_min, cum_max, 16,
                                              &gas_determinants, &n_gas_det) == AIM_OK && n_gas_det == 6,
                 "bounded GAS enumeration includes the complete two-electron Kramers-pair configuration space");
    if (gas_determinants && n_gas_det == 6) {
        const int32_t spinor_tr_partner[4] = {1, 0, 3, 2};
        const double spinor_tr_re[4] = {1.0, -1.0, 1.0, -1.0};
        const double spinor_tr_im[4] = {0.0, 0.0, 0.0, 0.0};
        int32_t det_tr_partner[6];
        double det_tr_re[6], det_tr_im[6];
        const int map_ok = aim_gasscf_kr_ci_build_time_reverse_map(
                               4, n_gas_det, gas_determinants, spinor_tr_partner, spinor_tr_re, spinor_tr_im,
                               det_tr_partner, det_tr_re, det_tr_im) == AIM_OK;
        ok &= expect(map_ok, "GAS configurations produce a complete many-electron time-reversal map");
        if (map_ok)
            for (int32_t i = 0; i < n_gas_det; ++i)
                ok &= expect(det_tr_partner[det_tr_partner[i]] == i, "many-electron Kramers map is an involution");
    }
    free(gas_determinants);

    {
        const int32_t spinor_partner[4] = {1, 0, 3, 2};
        const double spinor_phase_re[4] = {1.0, -1.0, 1.0, -1.0};
        const double spinor_phase_im[4] = {0.0, 0.0, 0.0, 0.0};
        const int32_t spaces[4] = {0, 0, 1, 1};
        double basis_re[8u * 16u], basis_im[8u * 16u];
        int32_t n_basis = 0;
        ok &= expect(aim_gasscf_kr_build_orbital_tangent_basis(
                         4, spinor_partner, spinor_phase_re, spinor_phase_im, spaces,
                         8, 1e-10, basis_re, basis_im, &n_basis) == AIM_OK && n_basis == 4,
                     "projected orbital coordinates are the four real Kramers-paired interspace rotations");
    }

    {
        const int32_t tr_partner[2] = {0, 1}, root_partner[1] = {0};
        const double tr_phase_re[2] = {1.0, 1.0}, tr_phase_im[2] = {0.0, 0.0};
        const double root_phase_re[1] = {1.0}, root_phase_im[1] = {0.0};
        const double joint_h_re[4] = {0.0, 0.0, 0.0, 2.0};
        const double joint_h_im[4] = {0.0, 0.0, 0.0, 0.0};
        const double joint_h1_re[4] = {0.0, 0.5, 0.5, 0.0};
        const double joint_h1_im[4] = {0.0, 0.0, 0.0, 0.0};
        const double joint_fixed_hess[1] = {2.0};
        const double theta = 0.2;
        const double joint_ci_re[2] = {cos(theta), sin(theta)};
        const double joint_ci_im[2] = {0.0, 0.0};
        double joint_tangent_re[8] = {0.0}, joint_tangent_im[8] = {0.0};
        int32_t n_joint_tangents = 0;
        const double joint_weights[1] = {1.0};
        double orbital_step[1] = {0.0}, ci_step_re[2] = {0.0, 0.0}, ci_step_im[2] = {0.0, 0.0};
        double joint_gradient = 0.0, joint_prediction = 0.0, joint_shift = 0.0;
        const int tangent_basis_ok = aim_gasscf_kr_ci_tangent_basis(
                                         2, 1, 1, tr_partner, tr_phase_re, tr_phase_im,
                                         root_partner, root_phase_re, root_phase_im,
                                         joint_ci_re, joint_ci_im, 4, 1e-10,
                                         joint_tangent_re, joint_tangent_im, &n_joint_tangents) == AIM_OK;
        ok &= expect(tangent_basis_ok && n_joint_tangents == 1,
                     "automatic CI tangent basis spans the normalized time-reversal-even root tangent");
        ok &= expect(aim_gasscf_kr_joint_newton_step(
                         2, 1, 1, n_joint_tangents, 1, tr_partner, tr_phase_re, tr_phase_im,
                         root_partner, root_phase_re, root_phase_im,
                         joint_h_re, joint_h_im, joint_h1_re, joint_h1_im, joint_fixed_hess,
                         joint_ci_re, joint_ci_im, joint_weights, joint_tangent_re, joint_tangent_im,
                         1e-10, 1e-10, 0.25, orbital_step, ci_step_re, ci_step_im,
                         &joint_gradient, &joint_prediction, &joint_shift) == AIM_OK,
                     "joint Newton proposal accepts a nonstationary CI state with paired tangent data");
        ok &= expect(joint_gradient > 1e-6 && joint_prediction > 0.0 &&
                         fabs(orbital_step[0]) < 1e-8 && fabs(ci_step_re[0]) + fabs(ci_step_re[1]) > 1e-8,
                     "one-electron two-determinant fixture resolves the redundant orbital motion through its CI tangent");
        ok &= expect(fabs(ci_step_re[0] * joint_ci_re[0] + ci_step_re[1] * joint_ci_re[1]) < 1e-10,
                     "joint CI proposal stays tangent to the Stiefel normalization constraint");
        double ci_trial_re[2] = {0.0, 0.0}, ci_trial_im[2] = {0.0, 0.0};
        const int retract_ok = aim_gasscf_kr_ci_stiefel_retract(
                                   2, 1, 1, tr_partner, tr_phase_re, tr_phase_im,
                                   root_partner, root_phase_re, root_phase_im,
                                   joint_ci_re, joint_ci_im, ci_step_re, ci_step_im,
                                   1.0, 1e-10, ci_trial_re, ci_trial_im) == AIM_OK;
        ok &= expect(retract_ok, "simultaneous CI trial uses a time-reversal preserving polar retraction");
        if (retract_ok)
            ok &= expect(fabs(ci_trial_re[0] * ci_trial_re[0] + ci_trial_re[1] * ci_trial_re[1] - 1.0) < 1e-10,
                         "polar CI trial remains normalized after a finite step");
    }

    {
        const int32_t spinor_partner[2] = {1, 0}, root_partner[1] = {0};
        const double spinor_phase_re[2] = {1.0, -1.0}, spinor_phase_im[2] = {0.0, 0.0};
        const double root_phase_re[1] = {1.0}, root_phase_im[1] = {0.0};
        const double orbital_basis_re[4] = {0.0, 0.7071067811865475, -0.7071067811865475, 0.0};
        const double orbital_basis_im[4] = {0.0, 0.0, 0.0, 0.0};
        const double ci_re[1] = {1.0}, ci_im[1] = {0.0}, weights[1] = {1.0};
        double orbital_step[1] = {1.0}, gradient = 1.0, prediction = 1.0, shift = 1.0;
        aim_gasscf_kr_model_report model = {NAN, NAN, NAN};
        ok &= expect(aim_gasscf_kr_joint_step_from_operator(
                         2, 1, 1, 1, 0, spinor_partner, spinor_phase_re, spinor_phase_im, det,
                         h_re, h_im, g_re, g_im, orbital_basis_re, orbital_basis_im,
                         root_partner, root_phase_re, root_phase_im, ci_re, ci_im, weights,
                         NULL, NULL, 1e-10, 1e-10, 0.2, orbital_step, NULL, NULL,
                         &gradient, &prediction, &shift, &model) == AIM_OK,
                     "operator-to-joint step assembles exact determinant and projected orbital Hessians");
        ok &= expect(gradient < 1e-10 && prediction == 0.0 && fabs(orbital_step[0]) < 1e-12,
                     "a stationary filled Kramers pair gives a zero joint Newton proposal");
        ok &= expect(model.linear_term == 0.0 && model.quadratic_term == 0.0 && model.roundoff_bound == 0.0,
                     "stationary joint proposal reports zero finite-model terms");
    }

    {
        enum { N_SPINORS = 6, N2 = 36, N4 = 1296, MAX_DET = 64 };
        const int32_t spinor_partner[N_SPINORS] = {1, 0, 3, 2, 5, 4};
        const double spinor_phase_re[N_SPINORS] = {1.0, -1.0, 1.0, -1.0, 1.0, -1.0};
        const double spinor_phase_im[N_SPINORS] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
        const int32_t pair_first[3] = {0, 2, 4}, pair_second[3] = {1, 3, 5};
        const int32_t pair_space[3] = {0, 0, 1};
        const double orbital_energy[3] = {-1.1, -0.45, 0.2};
        const double hopping[3][3] = {{0.0, 0.13, 0.21}, {0.13, 0.0, 0.09}, {0.21, 0.09, 0.0}};
        const double coulomb[3][3] = {{0.48, 0.21, 0.13}, {0.21, 0.39, 0.16}, {0.13, 0.16, 0.34}};
        double h1_re[N2] = {0.0}, h1_im[N2] = {0.0};
        double eri_re[N4] = {0.0}, eri_im[N4] = {0.0};
        for (int32_t p = 0; p < 3; ++p)
            for (int spin = 0; spin < 2; ++spin)
                h1_re[(size_t)(2 * p + spin) * N_SPINORS + (size_t)(2 * p + spin)] = orbital_energy[p];
        for (int32_t p = 0; p < 3; ++p)
            for (int32_t q = p + 1; q < 3; ++q)
                for (int spin = 0; spin < 2; ++spin) {
                    const size_t pq = (size_t)(2 * p + spin) * N_SPINORS + (size_t)(2 * q + spin);
                    const size_t qp = (size_t)(2 * q + spin) * N_SPINORS + (size_t)(2 * p + spin);
                    h1_re[pq] = hopping[p][q];
                    h1_re[qp] = hopping[p][q];
                }
        for (int32_t p = 0; p < N_SPINORS; ++p)
            for (int32_t r = 0; r < N_SPINORS; ++r)
                for (int32_t q = 0; q < N_SPINORS; ++q)
                    for (int32_t s = 0; s < N_SPINORS; ++s) {
                        double value = 0.0;
                        if (p == q && r == s) value += coulomb[p / 2][r / 2];
                        if (p == s && r == q) value -= coulomb[p / 2][r / 2];
                        eri_re[i4(N_SPINORS, (size_t)p, (size_t)r, (size_t)q, (size_t)s)] = value;
                    }
        aim_gasscf_kr_operator_spec spec;
        memset(&spec, 0, sizeof(spec));
        spec.n_electrons = 2;
        spec.n_gas = 1;
        spec.gas_norb[0] = 2;
        spec.cum_min[0] = 2;
        spec.cum_max[0] = 2;
        spec.n_states = 1;
        spec.max_determinants = MAX_DET;
        spec.max_iterations = 1;
        spec.max_backtracks = 12;
        spec.grad_tolerance = 1e-8;
        spec.residual_tolerance = 1e-8;
        spec.degeneracy_tolerance = 1e-8;
        spec.numerical_tolerance = 1e-9;
        spec.initial_trust_radius = 0.1;
        const double weights[1] = {1.0};
        uint64_t optimized_determinants[MAX_DET];
        double unitary_re[N2], unitary_im[N2];
        double optimized_ci_re[MAX_DET], optimized_ci_im[MAX_DET];
        int32_t root_tr_partner[1];
        double root_tr_phase_re[1], root_tr_phase_im[1];
        const int32_t group_product[4] = {0, 1, 1, 0};
        double group_re[2 * N2] = {0.0}, group_im[2 * N2] = {0.0};
        for (int32_t p = 0; p < N_SPINORS; ++p) {
            group_re[(size_t)p * N_SPINORS + (size_t)p] = 1.0;
            group_re[N2 + (size_t)p * N_SPINORS + (size_t)p] = -1.0;
        }
        const aim_gasscf_kr_group_action group = {2, group_product, group_re, group_im};
        aim_gasscf_kr_operator_report report;
        const int32_t solve_status = aim_gasscf_kr_solve_operator_group(
            1, 1, N_SPINORS, 1, 1, 1e-12, 1e-10, 0.0, N_SPINORS,
            spinor_partner, spinor_phase_re, spinor_phase_im, 3,
            pair_first, pair_second, pair_space, &group, h1_re, h1_im, eri_re, eri_im,
            &spec, weights, optimized_determinants, unitary_re, unitary_im,
            optimized_ci_re, optimized_ci_im, root_tr_partner,
            root_tr_phase_re, root_tr_phase_im, &report);
        ok &= expect((solve_status == AIM_OK || solve_status == AIM_ERR_CONVERGE) &&
                         report.iterations > 0 && report.n_determinants == 6,
                     "certified small DC no-pair model executes an accepted native KR-SA-GASSCF macro step");
        ok &= expect(report.weighted_energy_ha < report.initial_weighted_energy_ha - 1e-9,
                     "transactional exact-operator trial reduces the actual state-average energy");
        ok &= expect(report.last_orbital_step_norm > 1e-8 && report.last_ci_step_norm > 1e-8,
                     "accepted KR step changes orbital and CI coordinates simultaneously");
        ok &= expect(report.spin_label_valid == 0 && report.time_reversal_defect < 1e-8,
                     "relativistic state reports no exact spin label and preserves time reversal");
        ok &= expect(report.n_group_elements == 2,
                     "accepted orbital and CI updates preserve the supplied full central double-group action");
    }

    {
        const int32_t det_partner[3] = {0, 1, 2}, root_partner[2] = {0, 1};
        const double det_phase_re[3] = {1.0, 1.0, 1.0}, det_phase_im[3] = {0.0, 0.0, 0.0};
        const double root_phase_re[2] = {1.0, 1.0}, root_phase_im[2] = {0.0, 0.0};
        const double h_re[9] = {0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 2.0};
        const double h_im[9] = {0.0};
        const double h1_re[9] = {0.0}, h1_im[9] = {0.0}, fixed_hessian[1] = {1.0};
        const double ci_re[6] = {1.0, 0.0, 0.0, 1.0, 0.0, 0.0};
        const double ci_im[6] = {0.0};
        const double weights[2] = {0.5, 0.5};
        double orbital_step[1] = {1.0}, gradient = -1.0, prediction = -1.0, shift = -1.0;
        ok &= expect(aim_gasscf_kr_joint_newton_step(
                         3, 2, 1, 0, 1, det_partner, det_phase_re, det_phase_im,
                         root_partner, root_phase_re, root_phase_im, h_re, h_im,
                         h1_re, h1_im, fixed_hessian, ci_re, ci_im, weights,
                         NULL, NULL, 1e-10, 1e-10, 0.2, orbital_step, NULL, NULL,
                         &gradient, &prediction, &shift) == AIM_OK,
                     "state-averaged KR kernel handles a rectangular determinant-by-root CI matrix");
        ok &= expect(fabs(gradient) < 1e-12 && fabs(orbital_step[0]) < 1e-12 && prediction == 0.0,
                     "multi-root orthogonality and stationary residual use the root stride, not determinant stride");
        const double response_rhs[1] = {1.0};
        double orbital_response[1] = {0.0}, rhs_norm = 0.0, response_residual = INFINITY;
        ok &= expect(aim_gasscf_kr_joint_response_step(
                         3, 2, 1, 0, 1, det_partner, det_phase_re, det_phase_im,
                         root_partner, root_phase_re, root_phase_im, h_re, h_im,
                         h1_re, h1_im, fixed_hessian, ci_re, ci_im, weights,
                         NULL, NULL, response_rhs, 1e-10, 1e-10,
                         orbital_response, NULL, NULL, &rhs_norm, &response_residual) == AIM_OK,
                     "coupled CP linear solve uses the analytic projected Hessian without trust clipping");
        ok &= expect(fabs(orbital_response[0] + 1.0) < 1e-12 && fabs(rhs_norm - 1.0) < 1e-12 &&
                         response_residual < 1e-12,
                     "analytical joint response satisfies H x = -d(gradient)/d(parameter)");
        /* A small CP forcing is still physical. The same homogeneous
         * equation has no unique response when its tangent is singular. */
        for (int singular = 0; singular <= 1; ++singular) {
            const double curvature[1] = {singular ? 0.0 : 1e-6};
            const double forcing[1] = {singular ? 0.0 : 1e-12};
            const int32_t rc = aim_gasscf_kr_joint_response_step(
                3, 2, 1, 0, 1, det_partner, det_phase_re, det_phase_im,
                root_partner, root_phase_re, root_phase_im, h_re, h_im,
                h1_re, h1_im, curvature, ci_re, ci_im, weights,
                NULL, NULL, forcing, 1e-10, 1e-10, orbital_response, NULL, NULL,
                &rhs_norm, &response_residual);
            if (singular)
                ok &= expect(rc == AIM_ERR_PRECISION, "singular homogeneous KR response is refused");
            else
                ok &= expect(rc == AIM_OK && fabs(orbital_response[0] + 1e-6) < 1e-17 &&
                                 fabs(rhs_norm - 1e-12) < 1e-23 && response_residual < 1e-23,
                             "a soft mode amplifies a forcing smaller than the stationarity tolerance");
        }
    }

    {
        const int32_t det_partner[3] = {0, 1, 2};
        const double det_phase_re[3] = {1.0, 1.0, 1.0};
        const double det_phase_im[3] = {0.0, 0.0, 0.0};
        const double h_re[9] = {0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 2.0};
        const double h_im[9] = {0.0};
        const double weights[2] = {0.5, 0.5};
        double ci_re[6] = {0.0}, ci_im[6] = {0.0};
        double energy[2] = {NAN, NAN}, residual[2] = {NAN, NAN}, gap = NAN;
        int32_t root_partner[2] = {-1, -1};
        double root_phase_re[2] = {0.0, 0.0}, root_phase_im[2] = {0.0, 0.0};
        ok &= expect(aim_gasscf_kr_ci_lowest_bundle(
                         3, 2, 1, det_partner, det_phase_re, det_phase_im,
                         h_re, h_im, 1e-12, 1e-10, weights, ci_re, ci_im,
                         root_partner, root_phase_re, root_phase_im, energy, residual, &gap) == AIM_OK,
                     "full finite-CI spectrum selects the global lowest KR-compatible root bundle");
        ok &= expect(fabs(energy[0]) < 1e-12 && fabs(energy[1] - 1.0) < 1e-12 &&
                         residual[0] < 1e-12 && residual[1] < 1e-12 && fabs(gap - 1.0) < 1e-12,
                     "lowest-root certificate reports per-root eigen residuals and the excluded-complement gap");
        const double cutoff_h_re[9] = {0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0};
        ok &= expect(aim_gasscf_kr_ci_lowest_bundle(
                         3, 2, 1, det_partner, det_phase_re, det_phase_im,
                         cutoff_h_re, h_im, 1e-12, 1e-8, weights, ci_re, ci_im,
                         root_partner, root_phase_re, root_phase_im, energy, residual, &gap) == AIM_OK &&
                         fabs(gap) < 1e-12,
                     "final full-spectrum oracle exposes a degeneracy crossing the requested root cutoff");
        {
            /* Three levels 1e-6 apart whose eigenvectors are odd under T = -K (real vectors, T v = -v), with a time-reversal
             * breaking of 1e-12 in the Hamiltonian (an imaginary antisymmetric part). The vector v + Tv of the first
             * combination is then not zero but the cancellation residue of v with its image: 2e-6, above the tolerance of the
             * call, a mixture of the two other eigenvectors. It is not a root: the roots are the T-even combination -i (v - Tv)
             * of each eigenvector, with a residual of the breaking, 1e-12, not of the splitting, 1e-6. */
            const int32_t odd_partner[3] = {0, 1, 2};
            const double odd_phase_re[3] = {-1.0, -1.0, -1.0};
            const double odd_phase_im[3] = {0.0, 0.0, 0.0};
            const double cluster_h_re[9] = {0.0, 0.0, 0.0, 0.0, 1e-6, 0.0, 0.0, 0.0, 3e-6};
            const double cluster_h_im[9] = {
                0.0, 1e-12, 0.7e-12,
               -1e-12, 0.0, 0.4e-12,
               -0.7e-12, -0.4e-12, 0.0};
            const double cluster_weights[3] = {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};
            double cluster_ci_re[9] = {0.0}, cluster_ci_im[9] = {0.0};
            double cluster_energy[3] = {NAN, NAN, NAN}, cluster_residual[3] = {NAN, NAN, NAN}, cluster_gap = NAN;
            int32_t cluster_partner[3] = {-1, -1, -1};
            double cluster_phase_re[3] = {0.0, 0.0, 0.0}, cluster_phase_im[3] = {0.0, 0.0, 0.0};
            ok &= expect(aim_gasscf_kr_ci_lowest_bundle(
                             3, 3, 1, odd_partner, odd_phase_re, odd_phase_im,
                             cluster_h_re, cluster_h_im, 1e-12, 1e-10, cluster_weights, cluster_ci_re, cluster_ci_im,
                             cluster_partner, cluster_phase_re, cluster_phase_im,
                             cluster_energy, cluster_residual, &cluster_gap) == AIM_OK &&
                             fabs(cluster_energy[0]) < 1e-9 && fabs(cluster_energy[1] - 1e-6) < 1e-9 &&
                             fabs(cluster_energy[2] - 3e-6) < 1e-9 &&
                             cluster_residual[0] < 1e-10 && cluster_residual[1] < 1e-10 && cluster_residual[2] < 1e-10,
                         "the cancellation residue of a T-odd eigenvector of a close cluster is not taken for a root");
        }
        const int32_t kramers_partner[2] = {1, 0};
        const double kramers_phase_re[2] = {1.0, -1.0};
        const double kramers_phase_im[2] = {0.0, 0.0};
        const double kramers_h_re[4] = {0.0, 0.0, 0.0, 0.0};
        const double kramers_h_im[4] = {0.0};
        const double unequal_weights[2] = {0.5, nextafter(0.5, 1.0)};
        double kramers_ci_re[4] = {0.0}, kramers_ci_im[4] = {0.0};
        double kramers_energy[2] = {NAN, NAN}, kramers_residual[2] = {NAN, NAN};
        double kramers_gap = NAN;
        ok &= expect(aim_gasscf_kr_ci_lowest_bundle(
                         2, 2, -1, kramers_partner, kramers_phase_re, kramers_phase_im,
                         kramers_h_re, kramers_h_im, 1e-12, 1e-10, unequal_weights,
                         kramers_ci_re, kramers_ci_im, root_partner, root_phase_re,
                         root_phase_im, kramers_energy, kramers_residual, &kramers_gap) == AIM_ERR_UNSUPPORTED,
                     "a one-ULP weight difference is not treated as an equal-weight Kramers gauge block");
        const double reference_ci_re[4] = {1.0, 0.0, 0.0, 1.0};
        const double reference_ci_im[4] = {0.0};
        const double inv_sqrt_two = 0.70710678118654752440;
        const double rotated_ci_re[4] = {
            inv_sqrt_two, -inv_sqrt_two, inv_sqrt_two, inv_sqrt_two
        };
        const double rotated_ci_im[4] = {0.0};
        const double equal_weights[2] = {0.5, 0.5};
        const double unequal_weights_for_rotation[2] = {0.25, 0.75};
        double projector_defect = INFINITY, cross_weight_norm = INFINITY;
        ok &= expect(aim_gasscf_kr_ci_bundle_gauge_check(
                         2, 2, equal_weights, reference_ci_re, reference_ci_im,
                         rotated_ci_re, rotated_ci_im, 1e-12,
                         &projector_defect, &cross_weight_norm) == AIM_OK &&
                         projector_defect < 1e-12 && cross_weight_norm == 0.0,
                     "a gauge rotation within an exactly equal-weight bundle leaves the weighted projector unchanged");
        ok &= expect(aim_gasscf_kr_ci_bundle_gauge_check(
                         2, 2, unequal_weights_for_rotation, reference_ci_re, reference_ci_im,
                         rotated_ci_re, rotated_ci_im, 1e-12,
                         &projector_defect, &cross_weight_norm) == AIM_ERR_UNSUPPORTED,
                     "a rotation between unequal-weight roots changes the weighted projector and is refused");
    }

    {
        const int32_t pair_space[1] = {0};
        const aim_gasscf_state_request requests[2] = {
            {.ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 0, .ordinal_index_base = 0,
             .raw_weight = 1.0, .selected = 1},
            {.ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL, .ordinal = 1, .ordinal_index_base = 0,
             .raw_weight = 0.0, .selected = 0}
        };
        aim_gasscf_ensemble_spec *states = NULL;
        const int32_t states_status = aim_gasscf_ensemble_spec_create(NULL, 2u, requests, NULL, &states);
        aim_kr_gasscf_spec public_spec;
        memset(&public_spec, 0, sizeof(public_spec));
        public_spec.operator_kind = AIM_KR_GASSCF_DC;
        public_spec.n_electrons = 1;
        public_spec.n_kramers_pairs = 1;
        public_spec.pair_space = pair_space;
        public_spec.n_gas = 1;
        public_spec.gas_norb[0] = 1;
        public_spec.cum_min[0] = 1;
        public_spec.cum_max[0] = 1;
        public_spec.max_determinants = 2;
        public_spec.basis_name = "sto-3g";
        const double charges[1] = {2.0}, xyz[3] = {0.0};
        aim_kr_gasscf_report public_report;
        aim_kr_gasscf_result *public_result = NULL;
        if (states_status == AIM_OK)
            public_result = aim_kr_gasscf_from_geometry(NULL, 1, charges, xyz, &public_spec,
                                                        states, &public_report);
        ok &= expect(states_status == AIM_OK && public_result == NULL &&
                         public_report.ensemble.status == AIM_ERR_UNSUPPORTED &&
                         public_report.n_certified_spatial_operations == 48,
                     "a complete He+ Kramers doublet cannot assign weight zero to just one partner");
        aim_kr_gasscf_result_destroy(public_result);
        aim_gasscf_ensemble_spec_destroy(states);

        const aim_gasscf_state_request unnamed = {.raw_weight = 1.0, .selected = 1};
        states = NULL;
        const int32_t unnamed_status = aim_gasscf_ensemble_spec_create(NULL, 1u, &unnamed, NULL, &states);
        public_result = NULL;
        if (unnamed_status == AIM_OK)
            public_result = aim_kr_gasscf_from_geometry(NULL, 0, NULL, NULL, &public_spec,
                                                        states, &public_report);
        ok &= expect(unnamed_status == AIM_OK && public_result == NULL &&
                         public_report.ensemble.status == AIM_ERR_UNSUPPORTED &&
                         strstr(public_report.detail, "sector-local") != NULL,
                     "native KR requires an explicit zero-based full-GAS sector ordinal for each root");
        aim_kr_gasscf_result_destroy(public_result);
        aim_gasscf_ensemble_spec_destroy(states);
    }

    if (!ok) return 1;
    puts("Kramers GASSCF source contract checks passed.");
    return 0;
}
