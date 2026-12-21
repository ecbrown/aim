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

typedef aim_4c_pair_complex test_complex;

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

static void check_field_channel_parity(const char *name,
                                       const aim_4c_pair_field_channel *got,
                                       const aim_4c_pair_field_channel *want,
                                       double tolerance)
{
    check_close(name, got->endpoint, want->endpoint, tolerance);
    check_close(name, got->volume, want->volume, tolerance);
    check_close(name, got->flux[0], want->flux[0], tolerance);
    check_close(name, got->flux[1], want->flux[1], tolerance);
    check_close(name, got->flux[2], want->flux[2], tolerance);
}

static void check_field_result_parity(const aim_4c_pair_field_result *got,
                                      const aim_4c_pair_field_result *want,
                                      double tolerance)
{
    check_field_channel_parity("direct transition Coulomb endpoint/volume/flux parity",
                               &got->coulomb, &want->coulomb, tolerance);
    check_field_channel_parity("direct transition Gaunt endpoint/volume/flux parity",
                               &got->gaunt, &want->gaunt, tolerance);
    check_field_channel_parity("direct transition retardation endpoint/volume/flux parity",
                               &got->retardation, &want->retardation, tolerance);
    check_field_channel_parity("direct transition Breit endpoint/volume/flux parity",
                               &got->breit, &want->breit, tolerance);
}

static double dot3(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/* Compare every complex transition matrix, including the electric derivative,
 * curl, divergence and distance Hessian contraction, before the field contract
 * borrows the Kahan corrections as scratch. A tiny budget forces the direct path. */
static void check_pair_preparation(const aim_wfx_4c_density *d, const aim_4c_bie_engine *eng,
                                   int radial_cache)
{
    aim_4c_pair_transition_basis direct = {0}, prepared = {0};
    aim_4c_pair_transition_fields a = {0}, b = {0};
    int32_t rc = aim_4c_pair_transition_basis_build(d, &direct);
    if (rc == AIM_OK) rc = aim_4c_pair_transition_basis_build(d, &prepared);
    if (rc == AIM_OK) rc = aim_4c_pair_transition_fields_init(d->n_active_spinors, &a);
    if (rc == AIM_OK) rc = aim_4c_pair_transition_fields_init(d->n_active_spinors, &b);
    CHECK(rc == AIM_OK, "allocate independent pair workspaces (%d)", rc);
    if (rc != AIM_OK) goto done;
    aim_4c_pair_transition_basis_prepare(&direct, 1u);
    aim_4c_pair_transition_basis_prepare(&prepared, SIZE_MAX);
    CHECK(!direct.prepared && prepared.prepared, "tiny and ordinary preparation budgets select distinct paths");
    if (direct.prepared || !prepared.prepared) goto done;
    if (radial_cache) {
        aim_4c_pair_transition_fields_prepare_radial(&b, d);
        CHECK(b.radial_density == d && b.radial_pairs && b.radial_values,
              "nonzero-pair fixture prepares the bounded per-worker radial cache");
        if (b.radial_density != d || !b.radial_pairs || !b.radial_values) goto done;
    }
    const size_t n = (size_t)d->n_active_spinors;
    const size_t bytes = (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT * n * n * sizeof(*a.values);
    const double tilt[3] = {0.013, -0.021, 0.034}, far[3] = {3.0, -7.0, 120.0};
    const double *points[] = {d->terms[0].center, tilt, far, tilt};
    const aim_wfx_4c_density other = *d;
    CHECK(aim_4c_pair_transition_fields_at(&other, &prepared, tilt, &b) == AIM_ERR_ARG,
          "equal dimensions cannot substitute a different state");
    CHECK(aim_4c_pair_transition_basis_build(&other, &prepared) == AIM_ERR_ARG,
          "a live preparation must be released before rebuilding");
    for (size_t k = 0; k < sizeof(points) / sizeof(points[0]); ++k) {
        rc = aim_4c_pair_transition_fields_at(d, &direct, points[k], &a);
        if (rc == AIM_OK) rc = aim_4c_pair_transition_fields_at(d, &prepared, points[k], &b);
        CHECK(rc == AIM_OK, "direct and prepared fields at point %zu (%d)", k, rc);
        if (rc != AIM_OK) break;
        CHECK(memcmp(a.values, b.values, bytes) == 0 && memcmp(a.correction, b.correction, bytes) == 0,
              "bitwise transition matrices and compensation at point %zu", k);
        if (eng) {
            aim_4c_pair_field_result x, y;
            rc = aim_4c_pair_transition_field_contract(eng, &a, &x);
            if (rc == AIM_OK) rc = aim_4c_pair_transition_field_contract(eng, &b, &y);
            CHECK(rc == AIM_OK, "direct and prepared C/G/R/B contractions at point %zu (%d)", k, rc);
            if (rc == AIM_OK) {
                check_field_result_parity(&x, &y, 0.0);
                if (radial_cache && k == 1u)
                    CHECK(x.coulomb.endpoint != 0.0,
                          "radial-cache parity covers a nonzero electron-pair contraction");
            }
        }
    }
done:
    aim_4c_pair_transition_fields_free(&a);
    aim_4c_pair_transition_fields_free(&b);
    aim_4c_pair_transition_basis_free(&direct);
    aim_4c_pair_transition_basis_free(&prepared);
    CHECK(!prepared.prepared && !prepared.density, "release drops all prepared state");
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
    double c_re[2] = {large, small};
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
    d.nz_c_re = c_re;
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

        double density_re[1] = {1.0}, density_im[1] = {0.0};
        aim_4c_bie_engine eng;
        memset(&eng, 0, sizeof(eng));
        eng.d = &d;
        eng.d_dense_re = density_re;
        eng.d_dense_im = density_im;
        const test_complex left = {0.37, -0.21}, right = {-0.14, 0.63};
        test_complex direct = {NAN, NAN};
        CHECK(aim_4c_pair_density_bilinear(&eng, &left, &right, &direct) == AIM_OK,
              "one-electron direct pair contraction succeeds");
        check_close("one-electron direct pair contraction is exactly zero", direct.re, 0.0, 0.0);
        check_close("one-electron direct pair contraction has zero imaginary part", direct.im, 0.0, 0.0);

        aim_4c_pair_transition_basis transition_basis = {0};
        aim_4c_pair_transition_fields transition_fields = {0};
        rc = aim_4c_pair_transition_basis_build(&d, &transition_basis);
        CHECK(rc == AIM_OK, "one-electron transition basis builds without dense W (%d)", rc);
        if (rc == AIM_OK) {
            rc = aim_4c_pair_transition_fields_init(1, &transition_fields);
            CHECK(rc == AIM_OK, "one-electron transition workspace allocates (%d)", rc);
            if (rc == AIM_OK) {
                rc = aim_4c_pair_transition_fields_at(&d, &transition_basis, xyz, &transition_fields);
                CHECK(rc == AIM_OK, "one-electron complex transition fields evaluate (%d)", rc);
                if (rc == AIM_OK) {
                    aim_4c_pair_field_result direct_fields;
                    aim_4c_pair_field_result zero_fields;
                    memset(&zero_fields, 0, sizeof(zero_fields));
                    rc = aim_4c_pair_transition_field_contract(&eng, &transition_fields, &direct_fields);
                    CHECK(rc == AIM_OK, "one-electron direct field contraction succeeds (%d)", rc);
                    if (rc == AIM_OK) check_field_result_parity(&direct_fields, &zero_fields, 0.0);
                }
            }
        }
        aim_4c_pair_transition_fields_free(&transition_fields);
        aim_4c_pair_transition_basis_free(&transition_basis);
    }
    aim_4c_pair_mode_basis_free(&basis);

    /* Reuse the same density address only after every previous basis has
     * been destroyed. The new state has a displaced Cartesian d primitive
     * and a changed small-component sign. */
    check_pair_preparation(&d, NULL, 0);
    terms[1].center[2] = 0.24;
    terms[1].exp_xyz[0] = 2;
    c_re[1] = -small;
    check_pair_preparation(&d, NULL, 0);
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
    check_pair_preparation(d, NULL, 0);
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

static double mode_pair_value(const aim_4c_pair_mode_basis *basis,
                              const aim_4c_pair_field_mode *left,
                              int32_t left_kind, int32_t left_axis,
                              const aim_4c_pair_field_mode *right,
                              int32_t right_kind, int32_t right_axis)
{
    double sum = 0.0;
    for (size_t a = 0; a < basis->n_modes; ++a) {
        const double av = mode_field_value(&left[a], left_kind, left_axis);
        for (size_t b = 0; b < basis->n_modes; ++b) {
            const double bv = mode_field_value(&right[b], right_kind, right_axis);
            sum += basis->ordered_pair_weights[a * basis->n_modes + b] * av * bv;
        }
    }
    return sum;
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
    aim_4c_bie_engine eng;
    memset(&eng, 0, sizeof(eng));
    int engine_ready = 0;
    aim_4c_pair_mode_basis basis = {0};
    aim_4c_pair_transition_basis transition_basis = {0};
    aim_4c_pair_transition_fields transition_fields = {0};
    int transition_basis_ready = 0;
    int transition_fields_ready = 0;
    aim_4c_pair_field_mode *mx = NULL, *my = NULL;
    test_complex *tx = NULL, *ty = NULL, *left = NULL, *right = NULL;
    size_t n2 = 0u;
    int32_t rc = aim_4c_pair_mode_basis_build(d, &basis);
    CHECK(rc == AIM_OK && basis.n_modes == (size_t)d->n_active_spinors * (size_t)d->n_active_spinors,
          "two-electron real mode basis builds (%d)", rc);
    if (rc != AIM_OK) { aim_wfx_4c_density_destroy(d); return; }
    rc = aim_4c_bie_engine_build(d, AIM_4C_BIE_COULOMB, &eng);
    CHECK(rc == AIM_OK, "direct pair contraction engine builds (%d)", rc);
    if (rc != AIM_OK) goto done;
    engine_ready = 1;
    check_pair_preparation(d, &eng, 1);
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
    mx = (aim_4c_pair_field_mode *)calloc(basis.n_modes, sizeof(*mx));
    my = (aim_4c_pair_field_mode *)calloc(basis.n_modes, sizeof(*my));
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

    n2 = (size_t)d->n_active_spinors * (size_t)d->n_active_spinors;
    tx = (test_complex *)calloc(n2 * 4u, sizeof(*tx));
    ty = (test_complex *)calloc(n2 * 4u, sizeof(*ty));
    left = (test_complex *)calloc(n2, sizeof(*left));
    right = (test_complex *)calloc(n2, sizeof(*right));
    CHECK(tx && ty && left && right, "direct ordered-transition workspaces allocate");
    if (!tx || !ty || !left || !right) goto done;
    direct_transition_matrix(d, x, tx);
    direct_transition_matrix(d, y, ty);

    for (int32_t i = 0; i < 3; ++i) {
        for (int32_t j = 0; j < 3; ++j) {
            const double mode_pair = mode_pair_value(&basis, mx, 2, i, my, 2, j);
            for (size_t pq = 0; pq < n2; ++pq) {
                left[pq] = tx[4u * pq + 1u + (size_t)i];
                right[pq] = ty[4u * pq + 1u + (size_t)j];
            }
            const test_complex direct = direct_pair_contract(d, left, right);
            check_close("current pair tensor from modes equals direct Gamma contraction", mode_pair, direct.re, 3e-10);
            CHECK(fabs(direct.im) < 3e-10, "current pair tensor is real (%d,%d)", i, j);
            test_complex fast = {NAN, NAN};
            const int32_t fast_rc = aim_4c_pair_density_bilinear(&eng, left, right, &fast);
            CHECK(fast_rc == AIM_OK, "direct matrix current pair contraction succeeds (%d,%d): %d", i, j, fast_rc);
            if (fast_rc == AIM_OK) {
                check_close("direct matrix current pair real part", fast.re, direct.re, 3e-10);
                check_close("direct matrix current pair imaginary part", fast.im, direct.im, 3e-10);
            }
        }
    }

    aim_4c_pair_field_result field;
    memset(&field, 0, sizeof(field));
    rc = aim_4c_pair_field_contract((aim_int)basis.n_modes, basis.ordered_pair_weights, mx, &field);
    CHECK(rc == AIM_OK, "two-electron local field contractions succeed");
    if (rc != AIM_OK) goto done;
    rc = aim_4c_pair_transition_basis_build(d, &transition_basis);
    CHECK(rc == AIM_OK, "complex transition basis builds without dense W (%d)", rc);
    if (rc == AIM_OK) {
        transition_basis_ready = 1;
        rc = aim_4c_pair_transition_fields_init(d->n_active_spinors, &transition_fields);
        CHECK(rc == AIM_OK, "complex transition point workspace allocates (%d)", rc);
        if (rc == AIM_OK) {
            transition_fields_ready = 1;
            rc = aim_4c_pair_transition_fields_at(d, &transition_basis, x, &transition_fields);
            CHECK(rc == AIM_OK, "complex transition point fields evaluate (%d)", rc);
            if (rc == AIM_OK) {
                aim_4c_pair_field_result direct_field;
                rc = aim_4c_pair_transition_field_contract(&eng, &transition_fields, &direct_field);
                CHECK(rc == AIM_OK, "direct complex C/G/R/B contraction succeeds (%d)", rc);
                if (rc == AIM_OK) check_field_result_parity(&direct_field, &field, 3e-10);
            }
        }
    }
    if (mode_transition_matrix(&basis, mx, 0, 0, left) && mode_transition_matrix(&basis, mx, 1, 0, right)) {
        const test_complex direct = direct_pair_contract(d, left, right);
        check_close("Coulomb endpoint equals direct Gamma contraction", field.coulomb.endpoint, 0.5 * direct.re, 3e-10);
        CHECK(fabs(direct.im) < 3e-10, "Coulomb endpoint contraction is real");
        test_complex fast = {NAN, NAN};
        const int32_t fast_rc = aim_4c_pair_density_bilinear(&eng, left, right, &fast);
        CHECK(fast_rc == AIM_OK, "direct matrix Coulomb contraction succeeds (%d)", fast_rc);
        if (fast_rc == AIM_OK) {
            check_close("direct matrix Coulomb endpoint", field.coulomb.endpoint, 0.5 * fast.re, 3e-10);
            check_close("direct matrix Coulomb imaginary part", fast.im, 0.0, 3e-10);
        }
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
        test_complex fast = {NAN, NAN};
        int32_t fast_rc = aim_4c_pair_density_bilinear(&eng, left, right, &fast);
        CHECK(fast_rc == AIM_OK, "direct matrix Gaunt contraction succeeds (%d)", fast_rc);
        if (fast_rc == AIM_OK) {
            check_close("direct matrix Gaunt endpoint component", -0.5 * fast.re,
                        -0.5 * direct.re, 3e-10);
            check_close("direct matrix Gaunt imaginary part", fast.im, 0.0, 3e-10);
        }
        if (!mode_transition_matrix(&basis, mx, 2, axis, left) ||
            !mode_transition_matrix(&basis, mx, 4, axis, right)) {
            CHECK(0, "retardation transition-potential reconstruction succeeds");
            break;
        }
        direct = direct_pair_contract(d, left, right);
        direct_retardation += 0.5 * direct.re;
        CHECK(fabs(direct.im) < 3e-10, "retardation endpoint contraction is real");
        fast_rc = aim_4c_pair_density_bilinear(&eng, left, right, &fast);
        CHECK(fast_rc == AIM_OK, "direct matrix retardation contraction succeeds (%d)", fast_rc);
        if (fast_rc == AIM_OK) {
            check_close("direct matrix retardation endpoint component", 0.5 * fast.re,
                        0.5 * direct.re, 3e-10);
            check_close("direct matrix retardation imaginary part", fast.im, 0.0, 3e-10);
        }
    }
    check_close("Gaunt endpoint equals direct Gamma contraction", field.gaunt.endpoint, direct_gaunt, 3e-10);
    check_close("retardation endpoint equals direct Gamma contraction", field.retardation.endpoint,
                direct_retardation, 3e-10);

    for (int32_t p = 0; p < d->n_active_spinors; ++p) {
        for (int32_t q = 0; q < d->n_active_spinors; ++q) {
            const size_t pq = (size_t)p * (size_t)d->n_active_spinors + (size_t)q;
            left[pq].re = 0.17 + 0.19 * (double)(p + 1) - 0.08 * (double)q;
            left[pq].im = -0.11 + 0.07 * (double)(q + 1) + 0.03 * (double)p;
            right[pq].re = -0.23 + 0.05 * (double)(p + 2) + 0.16 * (double)q;
            right[pq].im = 0.29 - 0.04 * (double)p + 0.09 * (double)(q + 1);
        }
    }
    const test_complex arbitrary_reference = direct_pair_contract(d, left, right);
    test_complex arbitrary_fast = {NAN, NAN};
    rc = aim_4c_pair_density_bilinear(&eng, left, right, &arbitrary_fast);
    CHECK(rc == AIM_OK, "arbitrary complex bilinear contraction succeeds (%d)", rc);
    if (rc == AIM_OK) {
        check_close("arbitrary complex bilinear real parity", arbitrary_fast.re, arbitrary_reference.re, 3e-10);
        check_close("arbitrary complex bilinear imaginary parity", arbitrary_fast.im, arbitrary_reference.im, 3e-10);
    }

    for (size_t pq = 0; pq < n2; ++pq) tx[pq] = (test_complex){left[pq].re, -left[pq].im};
    const test_complex conjugated_reference = direct_pair_contract(d, tx, right);
    CHECK(hypot(conjugated_reference.re - arbitrary_reference.re,
                conjugated_reference.im - arbitrary_reference.im) > 1e-9,
          "complex control distinguishes bilinear contraction from left conjugation");
    for (int32_t p = 0; p < d->n_active_spinors; ++p) {
        for (int32_t q = 0; q < d->n_active_spinors; ++q) {
            tx[(size_t)p * (size_t)d->n_active_spinors + (size_t)q] =
                left[(size_t)q * (size_t)d->n_active_spinors + (size_t)p];
        }
    }
    const test_complex transposed_reference = direct_pair_contract(d, tx, right);
    CHECK(hypot(transposed_reference.re - arbitrary_reference.re,
                transposed_reference.im - arbitrary_reference.im) > 1e-9,
          "complex control distinguishes ordered p,q indices from a transposed field");

done:
    if (engine_ready) aim_4c_bie_engine_free(&eng);
    free(mx); free(my);
    free(tx); free(ty); free(left); free(right);
    if (transition_fields_ready) aim_4c_pair_transition_fields_free(&transition_fields);
    if (transition_basis_ready) aim_4c_pair_transition_basis_free(&transition_basis);
    aim_4c_pair_mode_basis_free(&basis);
    aim_wfx_4c_density_destroy(d);
}

static void test_pair_bilinear_active_map_and_refusals(void)
{
    enum { n_spinors = 3, n2 = n_spinors * n_spinors, n_k2 = 2, n_k2_4 = n_k2 * n_k2 * n_k2 * n_k2 };
    double d_re[n2], d_im[n2];
    int32_t nz_p[n2], nz_q[n2];
    double nz_re[n2], nz_im[n2];
    double k2_re[n_k2_4], k2_im[n_k2_4];
    int32_t active_map[n_k2] = {2, 0};
    aim_4c_k2_nz k2_nz[n_k2_4];
    test_complex left[n2], right[n2];

    for (int32_t p = 0; p < n_spinors; ++p) {
        for (int32_t q = 0; q < n_spinors; ++q) {
            const size_t pq = (size_t)p * n_spinors + (size_t)q;
            double re, im;
            if (p == q) {
                static const double diagonal[3] = {0.42, 0.63, 0.95};
                re = diagonal[p];
                im = 0.0;
            } else if (p < q) {
                re = 0.025 * (double)(p + q + 1);
                im = 0.031 * (double)(2 * p - q + 1);
            } else {
                re = d_re[(size_t)q * n_spinors + (size_t)p];
                im = -d_im[(size_t)q * n_spinors + (size_t)p];
            }
            d_re[pq] = re;
            d_im[pq] = im;
            nz_p[pq] = p;
            nz_q[pq] = q;
            nz_re[pq] = re;
            nz_im[pq] = im;
            left[pq] = (test_complex){0.16 + 0.11 * (double)p - 0.04 * (double)q,
                                      -0.12 + 0.03 * (double)p + 0.08 * (double)q};
            right[pq] = (test_complex){-0.19 + 0.07 * (double)p + 0.14 * (double)q,
                                       0.21 - 0.05 * (double)p + 0.06 * (double)q};
        }
    }

    static const double kappa_by_pair_class[3][3] = {
        {0.031, -0.017, 0.009},
        {-0.017, 0.043, 0.022},
        {0.009, 0.022, -0.028}
    };
    size_t knz_count = 0u;
    for (int32_t u = 0; u < n_k2; ++u) {
        for (int32_t v = 0; v < n_k2; ++v) {
            const int32_t uv_class = (u == v) ? u * 2 : 1;
            for (int32_t x = 0; x < n_k2; ++x) {
                for (int32_t y = 0; y < n_k2; ++y) {
                    const int32_t xy_class = (x == y) ? x * 2 : 1;
                    const size_t k = (((size_t)u * n_k2 + (size_t)v) * n_k2 + (size_t)x) * n_k2 + (size_t)y;
                    k2_re[k] = kappa_by_pair_class[uv_class][xy_class];
                    k2_im[k] = 0.0;
                    k2_nz[knz_count].u = (uint16_t)u;
                    k2_nz[knz_count].v = (uint16_t)v;
                    k2_nz[knz_count].x = (uint16_t)x;
                    k2_nz[knz_count].y = (uint16_t)y;
                    k2_nz[knz_count].lr = k2_re[k];
                    k2_nz[knz_count].li = k2_im[k];
                    ++knz_count;
                }
            }
        }
    }

    aim_wfx_4c_density d;
    memset(&d, 0, sizeof(d));
    d.n_active_spinors = n_spinors;
    d.electron_count = 2.0;
    d.xc_tier = AIM_XC_EXACT_2RDM;
    d.has_active_2rdm = 1;
    d.n_k2_act = n_k2;
    d.k2_act_spinors = active_map;
    d.k2_cum_re = k2_re;
    d.k2_cum_im = k2_im;
    d.n_nz = n2;
    d.nz_ai_p = nz_p;
    d.nz_ai_q = nz_q;
    d.nz_re = nz_re;
    d.nz_im = nz_im;
    aim_4c_bie_engine eng;
    memset(&eng, 0, sizeof(eng));
    eng.d = &d;
    eng.d_dense_re = d_re;
    eng.d_dense_im = d_im;
    eng.n_k2_act = n_k2;
    eng.k2_nz = k2_nz;
    eng.n_k2_nz = knz_count;

    const test_complex reference = direct_pair_contract(&d, left, right);
    test_complex got = {NAN, NAN};
    int32_t rc = aim_4c_pair_density_bilinear(&eng, left, right, &got);
    CHECK(rc == AIM_OK, "active-map direct pair contraction succeeds (%d)", rc);
    if (rc == AIM_OK) {
        check_close("active-map pair contraction real parity", got.re, reference.re, 3e-12);
        check_close("active-map pair contraction imaginary parity", got.im, reference.im, 3e-12);
    }

    aim_wfx_4c_density unit_count_d = d;
    unit_count_d.electron_count = 1.0;
    aim_4c_bie_engine unit_count_eng = eng;
    unit_count_eng.d = &unit_count_d;
    const test_complex unit_count_reference = direct_pair_contract(&unit_count_d, left, right);
    CHECK(hypot(unit_count_reference.re, unit_count_reference.im) > 1e-9,
          "active cumulant control at unit electron count has a nonzero pair contraction");
    test_complex unit_count_got = {NAN, NAN};
    rc = aim_4c_pair_density_bilinear(&unit_count_eng, left, right, &unit_count_got);
    CHECK(rc == AIM_OK, "unit-count active-cumulant contraction succeeds (%d)", rc);
    if (rc == AIM_OK) {
        check_close("unit-count active-cumulant real parity", unit_count_got.re,
                    unit_count_reference.re, 3e-12);
        check_close("unit-count active-cumulant imaginary parity", unit_count_got.im,
                    unit_count_reference.im, 3e-12);
    }

    int32_t swapped_map[n_k2] = {0, 2};
    aim_wfx_4c_density swapped_d = d;
    swapped_d.k2_act_spinors = swapped_map;
    aim_4c_bie_engine swapped_eng = eng;
    swapped_eng.d = &swapped_d;
    const test_complex swapped_reference = direct_pair_contract(&swapped_d, left, right);
    CHECK(hypot(swapped_reference.re - reference.re, swapped_reference.im - reference.im) > 1e-9,
          "active-map control distinguishes state-local K2 indices from global spinor indices");
    got = (test_complex){NAN, NAN};
    rc = aim_4c_pair_density_bilinear(&swapped_eng, left, right, &got);
    CHECK(rc == AIM_OK, "permuted active-map contraction succeeds (%d)", rc);
    if (rc == AIM_OK) {
        check_close("permuted active-map real parity", got.re, swapped_reference.re, 3e-12);
        check_close("permuted active-map imaginary parity", got.im, swapped_reference.im, 3e-12);
    }

    test_complex sentinel = {17.25, -8.5};
    aim_wfx_4c_density unavailable_d = d;
    unavailable_d.pair_unavailable = 1;
    aim_4c_bie_engine unavailable_eng = eng;
    unavailable_eng.d = &unavailable_d;
    rc = aim_4c_pair_density_bilinear(&unavailable_eng, left, right, &sentinel);
    CHECK(rc == AIM_ERR_UNSUPPORTED, "unavailable exact pair data are refused");
    check_close("pair-data refusal preserves real output", sentinel.re, 17.25, 0.0);
    check_close("pair-data refusal preserves imaginary output", sentinel.im, -8.5, 0.0);

    test_complex invalid_left[n2];
    memcpy(invalid_left, left, sizeof(invalid_left));
    invalid_left[0].re = NAN;
    rc = aim_4c_pair_density_bilinear(&eng, invalid_left, right, &sentinel);
    CHECK(rc == AIM_ERR_RANGE, "non-finite transition value is refused");
    check_close("non-finite input refusal preserves real output", sentinel.re, 17.25, 0.0);
    check_close("non-finite input refusal preserves imaginary output", sentinel.im, -8.5, 0.0);

    aim_4c_k2_nz invalid_k2[n_k2_4];
    memcpy(invalid_k2, k2_nz, sizeof(invalid_k2));
    invalid_k2[0].u = (uint16_t)n_k2;
    aim_4c_bie_engine invalid_eng = eng;
    invalid_eng.k2_nz = invalid_k2;
    rc = aim_4c_pair_density_bilinear(&invalid_eng, left, right, &sentinel);
    CHECK(rc == AIM_ERR_PARSE, "out-of-range active cumulant index is refused");
    check_close("malformed cumulant refusal preserves real output", sentinel.re, 17.25, 0.0);
    check_close("malformed cumulant refusal preserves imaginary output", sentinel.im, -8.5, 0.0);

    const size_t transition_count = (size_t)AIM_4C_PAIR_TRANSITION_FIELD_COUNT * (size_t)n2;
    aim_4c_pair_transition_fields nonreal_fields = {0};
    nonreal_fields.density = &d;
    nonreal_fields.n_spinors = n_spinors;
    nonreal_fields.values = (aim_4c_pair_complex *)calloc(transition_count, sizeof(*nonreal_fields.values));
    nonreal_fields.correction = (aim_4c_pair_complex *)calloc(transition_count, sizeof(*nonreal_fields.correction));
    CHECK(nonreal_fields.values && nonreal_fields.correction,
          "synthetic transition-field imaginary-residue workspace allocates");
    if (nonreal_fields.values && nonreal_fields.correction) {
        test_complex complex_left[n2] = {{0.0, 0.0}};
        test_complex complex_right[n2] = {{0.0, 0.0}};
        complex_left[1] = (test_complex){0.2, 0.3};
        complex_left[n_spinors] = (test_complex){0.2, -0.3};
        complex_right[2u * (size_t)n_spinors] = (test_complex){0.4, -0.15};
        complex_right[2u] = (test_complex){0.4, 0.15};
        memcpy(nonreal_fields.values, complex_left, sizeof(complex_left));
        memcpy(nonreal_fields.values + n2, complex_right, sizeof(complex_right));
        const test_complex complex_reference = direct_pair_contract(&d, complex_left, complex_right);
        CHECK(fabs(complex_reference.re) > 1e-9, "active cumulant gives a nonzero mixed-complex control");
        aim_4c_pair_field_result complex_result;
        rc = aim_4c_pair_transition_field_contract(&eng, &nonreal_fields, &complex_result);
        CHECK(rc == AIM_OK, "Hermitian mixed-complex transition fields contract (%d)", rc);
        if (rc == AIM_OK) {
            check_close("mixed-complex Coulomb endpoint from direct Gamma",
                        complex_result.coulomb.endpoint, 0.5 * complex_reference.re, 3e-12);
            CHECK(fabs(complex_reference.im) < 3e-12,
                  "mixed-complex Coulomb endpoint reference has no imaginary residue");
        }

        memset(nonreal_fields.values, 0, transition_count * sizeof(*nonreal_fields.values));
        test_complex curl_control[n2] = {{0.0, 0.0}};
        curl_control[0].re = 1.0;
        nonreal_fields.values[(size_t)AIM_4C_PAIR_TRANSITION_CURRENT_CURL_X * n2] = curl_control[0];
        nonreal_fields.values[(size_t)AIM_4C_PAIR_TRANSITION_CURRENT_DIVERGENCE * n2] =
            (aim_4c_pair_complex){1.0e8, 0.0};
        const test_complex curl_pair = direct_pair_contract(&d, curl_control, curl_control);
        aim_4c_pair_field_result breit_control;
        rc = aim_4c_pair_transition_field_contract(&eng, &nonreal_fields, &breit_control);
        CHECK(rc == AIM_OK, "large longitudinal Breit control contracts (%d)", rc);
        if (rc == AIM_OK) {
            const double expected_breit_volume = -curl_pair.re / (8.0 * AIM_PI);
            check_close("Breit volume uses direct transverse curl square",
                        breit_control.breit.volume, expected_breit_volume, 3e-12);
            CHECK(fabs(breit_control.breit.volume) > 1e-4,
                  "direct Breit volume preserves a small transverse term");
            CHECK(fabs(breit_control.gaunt.volume + breit_control.retardation.volume -
                       breit_control.breit.volume) > 1e-5,
                  "longitudinal Gaunt and retardation cancellation is not used to form Breit");
        }

        memset(nonreal_fields.values, 0, transition_count * sizeof(*nonreal_fields.values));
        nonreal_fields.values[0] = (aim_4c_pair_complex){0.0, 1.0};
        nonreal_fields.values[n2] = (aim_4c_pair_complex){1.0, 0.0};
        aim_4c_pair_field_result field_sentinel;
        memset(&field_sentinel, 0x5a, sizeof(field_sentinel));
        unsigned char before[sizeof(field_sentinel)];
        memcpy(before, &field_sentinel, sizeof(before));
        rc = aim_4c_pair_transition_field_contract(&eng, &nonreal_fields, &field_sentinel);
        CHECK(rc == AIM_ERR_PARSE, "non-real physical-channel residue is refused");
        CHECK(memcmp(&field_sentinel, before, sizeof(before)) == 0,
              "imaginary-residue refusal preserves the field result");
    }
    free(nonreal_fields.values);
    free(nonreal_fields.correction);

    aim_4c_pair_transition_fields oversized_fields = {0};
    rc = aim_4c_pair_transition_fields_init(INT32_MAX, &oversized_fields);
    CHECK(rc == AIM_ERR_RANGE, "oversized transition workspace is refused before allocation");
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
    test_pair_bilinear_active_map_and_refusals();
    test_mode_builder_refusals();
    if (g_fail) return 1;
    puts("4c pair transition modes passed");
    return 0;
}
