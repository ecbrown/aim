/*
 * test_4c_pair_modes.c — Real 4c transition modes and Gaussian pair fields
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_4c_internal.h"
#include "aim_test_spinor.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_fail;

#define CHECK(cond, ...)                                                        \
    do {                                                                        \
        if (!(cond)) {                                                          \
            fprintf(stderr, "FAIL %s:%d: ", __FILE__, __LINE__);               \
            fprintf(stderr, __VA_ARGS__);                                       \
            fputc('\n', stderr);                                               \
            g_fail = 1;                                                         \
        }                                                                       \
    } while (0)

typedef struct test_complex {
    double re;
    double im;
} test_complex;

static test_complex z_add(test_complex a, test_complex b)
{
    test_complex r = {a.re + b.re, a.im + b.im};
    return r;
}

static test_complex z_sub(test_complex a, test_complex b)
{
    test_complex r = {a.re - b.re, a.im - b.im};
    return r;
}

static test_complex z_mul(test_complex a, test_complex b)
{
    test_complex r = {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
    return r;
}

static int close_to(double got, double want, double tol)
{
    return isfinite(got) && isfinite(want) && fabs(got - want) <= tol * fmax(1.0, fmax(fabs(got), fabs(want)));
}

static void check_close(const char *what, double got, double want, double tol)
{
    CHECK(close_to(got, want, tol), "%s: got %.17g, expected %.17g", what, got, want);
}

static double dot3(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

static void test_one_electron_analytic_fields(void)
{
    const double a = 0.73;
    const double beta = 2.0 * a;
    const double large = 0.81;
    const double small = 0.29;
    const double xyz[3] = {0.31, -0.27, 0.43};
    const double r = sqrt(dot3(xyz, xyz));
    aim_prim_term terms[2] = {{{0.0, 0.0, 0.0}, a, 1.0, {0, 0, 0}},
                              {{0.0, 0.0, 0.0}, a, 1.0, {0, 0, 0}}};
    const uint8_t comp_base[2] = {0u, 2u};
    const size_t c_off[5] = {0u, 1u, 1u, 2u, 2u};
    const int32_t c_ai[2] = {0, 0};
    const double c_re[2] = {large, small};
    const double c_im[2] = {0.0, 0.0};
    aim_wfx_4c_density d;
    memset(&d, 0, sizeof(d));
    d.n_active_spinors = 1;
    d.n_prims = 2;
    d.n_prim_l = 1;
    d.n_prim_s = 1;
    d.electron_count = 1.0;
    d.fixed_number_zero_pair = 1;
    d.xc_tier = AIM_XC_NONE;
    d.terms = terms;
    d.prim_comp_base = (uint8_t *)comp_base;
    d.nz_c_off = (size_t *)c_off;
    d.nz_c_ai = (int32_t *)c_ai;
    d.nz_c_re = (double *)c_re;
    d.nz_c_im = (double *)c_im;

    aim_4c_pair_mode_basis basis = {0};
    int32_t rc = aim_4c_pair_mode_basis_build(&d, &basis);
    CHECK(rc == AIM_OK && basis.n_modes == 1u, "one-electron real mode basis builds (%d)", rc);
    if (rc != AIM_OK) return;
    check_close("fixed-number one-electron pair weight is exactly zero", basis.ordered_pair_weights[0], 0.0, 0.0);

    aim_4c_pair_field_mode mode;
    memset(&mode, 0x5a, sizeof(mode));
    rc = aim_4c_pair_mode_fields_at(&d, &basis, xyz, 1, &mode);
    CHECK(rc == AIM_OK, "analytic Gaussian mode fields build (%d)", rc);
    if (rc == AIM_OK) {
        const double amp_charge = -(large * large + small * small);
        const double amp_current = -2.0 * large * small;
        const double erfz = erf(sqrt(beta) * r);
        const double ex = exp(-beta * r * r);
        const double pref = pow(AIM_PI / beta, 1.5);
        const double phi_shape = erfz / r;
        const double dphi_shape = 2.0 * sqrt(beta / AIM_PI) * ex / r - erfz / (r * r);
        const double charge_phi = amp_charge * pref * phi_shape;
        const double charge_e_rad = -amp_charge * pref * dphi_shape;
        const double current_phi = amp_current * pref * phi_shape;
        const double current_grad = amp_current * pref * dphi_shape;
        const double norm = pow(beta / AIM_PI, 1.5);
        const double scale = amp_current / norm;
        const double wprime = (1.0 - 1.0 / (2.0 * beta * r * r)) * erfz +
                              ex / (sqrt(beta * AIM_PI) * r);
        const double wsecond = erfz / (beta * r * r * r) -
                               2.0 * ex / (sqrt(beta * AIM_PI) * r * r);
        const double h_iso = scale * wprime / r;
        const double h_aniso = scale * (wsecond - wprime / r);
        check_close("one-electron charge source", mode.charge_source, amp_charge * ex, 2e-13);
        check_close("one-electron charge potential", mode.charge_potential, charge_phi, 3e-12);
        check_close("one-electron charge E.z", mode.electric_field[2], charge_e_rad * xyz[2] / r, 3e-12);
        check_close("one-electron current source z", mode.current_source_over_c[2], amp_current * ex, 2e-13);
        check_close("one-electron current potential z", mode.current_potential[2], current_phi, 3e-12);
        check_close("one-electron current divergence", mode.current_divergence, current_grad * xyz[2] / r, 3e-12);
        check_close("one-electron current curl x", mode.current_curl[0], current_grad * xyz[1] / r, 3e-12);
        check_close("one-electron current curl y", mode.current_curl[1], -current_grad * xyz[0] / r, 3e-12);
        check_close("one-electron retardation xz", mode.retardation_potential[0],
                    0.5 * h_aniso * xyz[0] * xyz[2] / (r * r), 4e-12);
        check_close("one-electron retardation zz", mode.retardation_potential[2],
                    0.5 * (h_iso + h_aniso * xyz[2] * xyz[2] / (r * r)), 4e-12);

        aim_4c_pair_field_result pair;
        CHECK(aim_4c_pair_field_contract(1, basis.ordered_pair_weights, &mode, &pair) == AIM_OK,
              "zero one-electron pair field contracts");
        check_close("one-electron Coulomb endpoint vanishes", pair.coulomb.endpoint, 0.0, 0.0);
        check_close("one-electron Gaunt endpoint vanishes", pair.gaunt.endpoint, 0.0, 0.0);
        check_close("one-electron retardation endpoint vanishes", pair.retardation.endpoint, 0.0, 0.0);
    }
    aim_4c_pair_mode_basis_free(&basis);
}

static void test_loaded_one_electron_zero_pair(void)
{
    char path[1024];
    (void)snprintf(path, sizeof(path), "%s/test_4c_pair_modes_one.wfx", AIM_BINARY_DIR);
    CHECK(aim_test_write_hydrogenic_spinor(path, 0.71, 1, 0.0), "write parsed one-electron spinor fixture");
    int32_t status = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &status);
    CHECK(d != NULL && status == AIM_OK, "parsed one-electron spinor loads (%d)", status);
    if (!d) { remove(path); return; }
    aim_4c_pair_mode_basis basis = {0};
    int32_t rc = aim_4c_pair_mode_basis_build(d, &basis);
    CHECK(rc == AIM_OK, "parsed one-electron mode basis builds (%d)", rc);
    if (rc == AIM_OK) {
        for (size_t a = 0; a < basis.n_modes; ++a) {
            for (size_t b = 0; b < basis.n_modes; ++b) {
                check_close("parsed fixed-number one-electron W is zero",
                            basis.ordered_pair_weights[a * basis.n_modes + b], 0.0, 0.0);
            }
        }
        const double point[3] = {0.16, -0.08, 0.21};
        aim_4c_pair_field_mode *modes = (aim_4c_pair_field_mode *)calloc(basis.n_modes, sizeof(*modes));
        CHECK(modes != NULL, "parsed one-electron field workspace allocates");
        if (modes) {
            rc = aim_4c_pair_mode_fields_at(d, &basis, point, (aim_int)basis.n_modes, modes);
            CHECK(rc == AIM_OK, "parsed one-electron fields evaluate (%d)", rc);
            double rho2 = NAN;
            CHECK(aim_wfx_4c_density_eval_pair_density(d, 1, point, point, &rho2, NULL, NULL) == AIM_OK,
                  "parsed one-electron independent pair density succeeds");
            /* The independent direct evaluator subtracts Hartree and exchange in floating point. */
            check_close("parsed one-electron pair density is zero to roundoff", rho2, 0.0, 8.0 * DBL_EPSILON);
            aim_4c_pair_field_result pair;
            if (rc == AIM_OK && aim_4c_pair_field_contract((aim_int)basis.n_modes,
                    basis.ordered_pair_weights, modes, &pair) == AIM_OK) {
                check_close("parsed one-electron Coulomb endpoint is zero", pair.coulomb.endpoint, 0.0, 0.0);
                check_close("parsed one-electron Gaunt endpoint is zero", pair.gaunt.endpoint, 0.0, 0.0);
                check_close("parsed one-electron retardation endpoint is zero", pair.retardation.endpoint, 0.0, 0.0);
            } else if (rc == AIM_OK) CHECK(0, "parsed one-electron field contraction succeeds");
        }
        free(modes);
    }
    aim_4c_pair_mode_basis_free(&basis);
    aim_wfx_4c_density_destroy(d);
    remove(path);
}

static test_complex transition(const double *psi_re, const double *psi_im,
                               int32_t p, int32_t q, int32_t op)
{
    static const int32_t alpha_row[3][4] = {{3, 2, 1, 0}, {3, 2, 1, 0}, {2, 3, 0, 1}};
    static const int8_t alpha_re[3][4] = {{1, 1, 1, 1}, {0, 0, 0, 0}, {1, -1, 1, -1}};
    static const int8_t alpha_im[3][4] = {{0, 0, 0, 0}, {-1, 1, -1, 1}, {0, 0, 0, 0}};
    test_complex sum = {0.0, 0.0};
    for (int32_t c = 0; c < 4; ++c) {
        const int32_t d = op == 0 ? c : alpha_row[op - 1][c];
        const size_t ip = (size_t)p * 4u + (size_t)c;
        const size_t iq = (size_t)q * 4u + (size_t)d;
        test_complex a = {psi_re[ip], -psi_im[ip]};
        test_complex b = {psi_re[iq], psi_im[iq]};
        if (op == 0) {
            sum = z_sub(sum, z_mul(a, b));
        } else {
            test_complex alpha = {(double)alpha_re[op - 1][c], (double)alpha_im[op - 1][c]};
            sum = z_sub(sum, z_mul(z_mul(a, alpha), b));
        }
    }
    return sum;
}

static void direct_transition_matrix(const aim_wfx_4c_density *d, const double xyz[3],
                                     test_complex *out)
{
    const size_t n = (size_t)d->n_active_spinors;
    const size_t span = n * 4u;
    double *pr = (double *)calloc(span, sizeof(double));
    double *pi = (double *)calloc(span, sizeof(double));
    if (!pr || !pi || aim_wfx_4c_eval_amplitudes(d, xyz, pr, pi, NULL) != AIM_OK) {
        CHECK(0, "direct transition amplitudes evaluate");
        free(pr); free(pi);
        return;
    }
    for (int32_t p = 0; p < d->n_active_spinors; ++p) {
        for (int32_t q = 0; q < d->n_active_spinors; ++q) {
            const size_t i = ((size_t)p * n + (size_t)q) * 4u;
            out[i] = transition(pr, pi, p, q, 0);
            out[i + 1u] = transition(pr, pi, p, q, 1);
            out[i + 2u] = transition(pr, pi, p, q, 2);
            out[i + 3u] = transition(pr, pi, p, q, 3);
        }
    }
    free(pr); free(pi);
}

static test_complex density_matrix_value(const aim_wfx_4c_density *d,
                                         int32_t p, int32_t q)
{
    test_complex v = {0.0, 0.0};
    for (size_t k = 0; k < d->n_nz; ++k) {
        if (d->nz_ai_p[k] == p && d->nz_ai_q[k] == q) {
            v.re = d->nz_re[k];
            v.im = d->nz_im[k];
            break;
        }
    }
    return v;
}

static test_complex direct_gamma(const aim_wfx_4c_density *d,
                                 int32_t p, int32_t q, int32_t r, int32_t s)
{
    test_complex dpq = density_matrix_value(d, p, q);
    test_complex drs = density_matrix_value(d, r, s);
    test_complex dps = density_matrix_value(d, p, s);
    test_complex drq = density_matrix_value(d, r, q);
    test_complex gamma = z_sub(z_mul(dpq, drs), z_mul(dps, drq));
    if (d->has_active_2rdm) {
        int32_t kp = -1, kq = -1, kr = -1, ks = -1;
        for (int32_t i = 0; i < d->n_k2_act; ++i) {
            if (d->k2_act_spinors[i] == p) kp = i;
            if (d->k2_act_spinors[i] == q) kq = i;
            if (d->k2_act_spinors[i] == r) kr = i;
            if (d->k2_act_spinors[i] == s) ks = i;
        }
        if (kp >= 0 && kq >= 0 && kr >= 0 && ks >= 0) {
            const size_t n = (size_t)d->n_k2_act;
            const size_t i = (((size_t)kp * n + (size_t)kq) * n + (size_t)kr) * n + (size_t)ks;
            gamma.re += d->k2_cum_re[i];
            gamma.im += d->k2_cum_im[i];
        }
    }
    return gamma;
}

static test_complex direct_pair_contract(const aim_wfx_4c_density *d,
                                         const test_complex *left, const test_complex *right)
{
    const size_t n = (size_t)d->n_active_spinors;
    test_complex sum = {0.0, 0.0};
    for (int32_t p = 0; p < d->n_active_spinors; ++p) {
        for (int32_t q = 0; q < d->n_active_spinors; ++q) {
            for (int32_t r = 0; r < d->n_active_spinors; ++r) {
                for (int32_t s = 0; s < d->n_active_spinors; ++s) {
                    const size_t pq = (size_t)p * n + (size_t)q;
                    const size_t rs = (size_t)r * n + (size_t)s;
                    sum = z_add(sum, z_mul(direct_gamma(d, p, q, r, s), z_mul(left[pq], right[rs])));
                }
            }
        }
    }
    return sum;
}

static double mode_field_value(const aim_4c_pair_field_mode *mode, int32_t kind, int32_t axis)
{
    if (kind == 0) return mode->charge_source;
    if (kind == 1) return mode->charge_potential;
    if (kind == 2) return mode->current_source_over_c[axis];
    if (kind == 3) return mode->current_potential[axis];
    return mode->retardation_potential[axis];
}

static size_t find_mode(const aim_4c_pair_mode_basis *basis, int32_t p, int32_t q, int32_t imaginary)
{
    for (size_t m = 0; m < basis->n_modes; ++m) {
        const aim_4c_pair_mode_transition *tr = &basis->transitions[m];
        if (p == q && tr->n_terms == 1u && tr->p[0] == p && tr->q[0] == q) return m;
        if (p < q && tr->n_terms == 2u && tr->p[0] == p && tr->q[0] == q &&
            tr->p[1] == q && tr->q[1] == p) {
            if (!imaginary && tr->coefficient_re[0] == 1.0 && tr->coefficient_re[1] == 1.0) return m;
            if (imaginary && tr->coefficient_im[0] == 1.0 && tr->coefficient_im[1] == -1.0) return m;
        }
    }
    return SIZE_MAX;
}

static int mode_transition_matrix(const aim_4c_pair_mode_basis *basis,
                                  const aim_4c_pair_field_mode *modes, int32_t kind, int32_t axis,
                                  test_complex *out)
{
    const size_t n = (size_t)basis->n_spinors;
    for (int32_t p = 0; p < basis->n_spinors; ++p) {
        const size_t m = find_mode(basis, p, p, 0);
        if (m == SIZE_MAX) return 0;
        out[(size_t)p * n + (size_t)p].re = mode_field_value(&modes[m], kind, axis);
    }
    for (int32_t p = 0; p < basis->n_spinors; ++p) {
        for (int32_t q = p + 1; q < basis->n_spinors; ++q) {
            const size_t mr = find_mode(basis, p, q, 0), mi = find_mode(basis, p, q, 1);
            if (mr == SIZE_MAX || mi == SIZE_MAX) return 0;
            const double re = mode_field_value(&modes[mr], kind, axis);
            const double im = mode_field_value(&modes[mi], kind, axis);
            out[(size_t)p * n + (size_t)q].re = re;
            out[(size_t)p * n + (size_t)q].im = im;
            out[(size_t)q * n + (size_t)p].re = re;
            out[(size_t)q * n + (size_t)p].im = -im;
        }
    }
    return 1;
}

static void test_two_electron_state(void)
{
    int32_t status = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(
        AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", 1, "CI_UNRELAXED", &status);
    CHECK(d != NULL && status == AIM_OK, "two-electron fixture loads (%d)", status);
    if (!d) return;
    aim_4c_pair_mode_basis basis = {0};
    int32_t rc = aim_4c_pair_mode_basis_build(d, &basis);
    CHECK(rc == AIM_OK && basis.n_modes == (size_t)d->n_active_spinors * (size_t)d->n_active_spinors,
          "two-electron real mode basis builds (%d)", rc);
    if (rc != AIM_OK) { aim_wfx_4c_density_destroy(d); return; }
    CHECK(d->n_active_spinors == 2, "two-electron reference has two active spinors");
    if (d->n_active_spinors == 2) {
        check_close("determinant direct cross-mode weight", basis.ordered_pair_weights[1], 1.0, 0.0);
        check_close("determinant real exchange-mode weight", basis.ordered_pair_weights[2u * basis.n_modes + 2u], -2.0, 0.0);
        check_close("determinant imaginary exchange-mode weight", basis.ordered_pair_weights[3u * basis.n_modes + 3u], -2.0, 0.0);
    }
    for (size_t a = 0; a < basis.n_modes; ++a) {
        for (size_t b = 0; b < basis.n_modes; ++b) {
            CHECK(basis.ordered_pair_weights[a * basis.n_modes + b] ==
                      basis.ordered_pair_weights[b * basis.n_modes + a],
                  "W is exactly symmetric at (%zu,%zu)", a, b);
        }
    }
    const double x[3] = {0.013, -0.021, 0.034};
    const double y[3] = {-0.009, 0.027, 0.018};
    aim_4c_pair_field_mode *mx = (aim_4c_pair_field_mode *)calloc(basis.n_modes, sizeof(*mx));
    aim_4c_pair_field_mode *my = (aim_4c_pair_field_mode *)calloc(basis.n_modes, sizeof(*my));
    CHECK(mx && my, "two-electron field workspace allocates");
    if (!mx || !my) goto done;
    rc = aim_4c_pair_mode_fields_at(d, &basis, x, (aim_int)basis.n_modes, mx);
    CHECK(rc == AIM_OK, "two-electron fields at x evaluate (%d)", rc);
    if (rc != AIM_OK) goto done;
    rc = aim_4c_pair_mode_fields_at(d, &basis, y, (aim_int)basis.n_modes, my);
    CHECK(rc == AIM_OK, "two-electron fields at y evaluate (%d)", rc);
    if (rc != AIM_OK) goto done;

    double pair_expected = 0.0, pair_modes = 0.0;
    CHECK(aim_wfx_4c_density_eval_pair_density(d, 1, x, y, &pair_expected, NULL, NULL) == AIM_OK,
          "independent pair-density evaluator succeeds");
    for (size_t a = 0; a < basis.n_modes; ++a) {
        for (size_t b = 0; b < basis.n_modes; ++b) {
            pair_modes += basis.ordered_pair_weights[a * basis.n_modes + b] *
                          mx[a].charge_source * my[b].charge_source;
        }
    }
    check_close("real-mode pair density equals independent 4c pair-density path", pair_modes, pair_expected, 2e-10);

    const size_t n2 = (size_t)d->n_active_spinors * (size_t)d->n_active_spinors;
    test_complex *tx = (test_complex *)calloc(n2 * 4u, sizeof(*tx));
    test_complex *ty = (test_complex *)calloc(n2 * 4u, sizeof(*ty));
    test_complex *left = (test_complex *)calloc(n2, sizeof(*left));
    test_complex *right = (test_complex *)calloc(n2, sizeof(*right));
    CHECK(tx && ty && left && right, "direct ordered-transition workspaces allocate");
    if (!tx || !ty || !left || !right) { free(tx); free(ty); free(left); free(right); goto done; }
    direct_transition_matrix(d, x, tx);
    direct_transition_matrix(d, y, ty);

    for (int32_t i = 0; i < 3; ++i) {
        for (int32_t j = 0; j < 3; ++j) {
            double mode_pair = 0.0;
            for (size_t a = 0; a < basis.n_modes; ++a) {
                for (size_t b = 0; b < basis.n_modes; ++b) {
                    mode_pair += basis.ordered_pair_weights[a * basis.n_modes + b] *
                                 mx[a].current_source_over_c[i] * my[b].current_source_over_c[j];
                }
            }
            for (size_t pq = 0; pq < n2; ++pq) {
                left[pq] = tx[4u * pq + 1u + (size_t)i];
                right[pq] = ty[4u * pq + 1u + (size_t)j];
            }
            const test_complex direct = direct_pair_contract(d, left, right);
            check_close("current pair tensor from modes equals direct Gamma contraction", mode_pair, direct.re, 3e-10);
            CHECK(fabs(direct.im) < 3e-10, "current pair tensor is real (%d,%d)", i, j);
        }
    }

    aim_4c_pair_field_result field;
    memset(&field, 0, sizeof(field));
    rc = aim_4c_pair_field_contract((aim_int)basis.n_modes, basis.ordered_pair_weights, mx, &field);
    CHECK(rc == AIM_OK, "two-electron local field contractions succeed");
    if (rc != AIM_OK) goto done;
    if (mode_transition_matrix(&basis, mx, 0, 0, left) && mode_transition_matrix(&basis, mx, 1, 0, right)) {
        const test_complex direct = direct_pair_contract(d, left, right);
        check_close("Coulomb endpoint equals direct Gamma contraction", field.coulomb.endpoint, 0.5 * direct.re, 3e-10);
        CHECK(fabs(direct.im) < 3e-10, "Coulomb endpoint contraction is real");
    } else CHECK(0, "Coulomb transition potential reconstruction succeeds");
    double direct_gaunt = 0.0, direct_retardation = 0.0;
    for (int32_t axis = 0; axis < 3; ++axis) {
        if (!mode_transition_matrix(&basis, mx, 2, axis, left) ||
            !mode_transition_matrix(&basis, mx, 3, axis, right)) {
            CHECK(0, "current transition-potential reconstruction succeeds");
            break;
        }
        test_complex direct = direct_pair_contract(d, left, right);
        direct_gaunt -= 0.5 * direct.re;
        CHECK(fabs(direct.im) < 3e-10, "Gaunt endpoint contraction is real");
        if (!mode_transition_matrix(&basis, mx, 2, axis, left) ||
            !mode_transition_matrix(&basis, mx, 4, axis, right)) {
            CHECK(0, "retardation transition-potential reconstruction succeeds");
            break;
        }
        direct = direct_pair_contract(d, left, right);
        direct_retardation += 0.5 * direct.re;
        CHECK(fabs(direct.im) < 3e-10, "retardation endpoint contraction is real");
    }
    check_close("Gaunt endpoint equals direct Gamma contraction", field.gaunt.endpoint, direct_gaunt, 3e-10);
    check_close("retardation endpoint equals direct Gamma contraction", field.retardation.endpoint,
                direct_retardation, 3e-10);

    free(tx); free(ty); free(left); free(right);
done:
    free(mx); free(my);
    aim_4c_pair_mode_basis_free(&basis);
    aim_wfx_4c_density_destroy(d);
}

static void test_mode_builder_refusals(void)
{
    aim_wfx_4c_density d;
    memset(&d, 0, sizeof(d));
    aim_4c_pair_mode_basis out;
    memset(&out, 0, sizeof(out));
    out.n_spinors = 17;
    d.pair_unavailable = 1;
    CHECK(aim_4c_pair_mode_basis_build(&d, &out) == AIM_ERR_UNSUPPORTED,
          "unavailable pair data is refused");
    CHECK(out.n_spinors == 17 && out.transitions == NULL && out.ordered_pair_weights == NULL,
          "pair-data refusal leaves output untouched");

    const aim_prim_term term = {{0.0, 0.0, 0.0}, 1.0, 1.0, {0, 0, 0}};
    d.pair_unavailable = 0;
    d.xc_tier = AIM_XC_NONE;
    d.n_active_spinors = 54;
    d.n_prims = 1;
    d.terms = (aim_prim_term *)&term;
    d.electron_count = 54.0;
    CHECK(aim_4c_pair_mode_basis_build(&d, &out) == AIM_ERR_RANGE,
          "oversized dense reference matrix is refused before allocation");
    CHECK(out.n_spinors == 17 && out.transitions == NULL && out.ordered_pair_weights == NULL,
          "dense-size refusal leaves output untouched");
}

int main(void)
{
    test_one_electron_analytic_fields();
    test_loaded_one_electron_zero_pair();
    test_two_electron_state();
    test_mode_builder_refusals();
    if (g_fail) return 1;
    puts("4c pair transition modes passed");
    return 0;
}
