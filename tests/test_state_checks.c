/*
 * test_state_checks.c - The selected-state accessor and the three state checks
 *
 * Cases: accessor (the loaded 1-RDM is the file's matrix, in the file's order), rdm (the spinor 1-RDM check in both
 * source forms, with a control and a transposed source that must fail), spectral (the COSCI eigensystem check),
 * scf (the SCF reference check against a reference written in this file, and each of its four verdicts failing alone),
 * scf_gauge (a Kramers phase rotation of the WFX pairs must not matter, a wrong rotation must), scf_ties (a number
 * on its tolerance passes, just beyond it fails), scf_input (invalid input, huge and overflowing entries).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(cond, ...)                      \
    do {                                      \
        if (!(cond)) {                        \
            fprintf(stderr, "FAIL: ");        \
            fprintf(stderr, __VA_ARGS__);     \
            fprintf(stderr, "\n");            \
            return 1;                         \
        }                                     \
    } while (0)

/* Two spinors; the selected block is Hermitian with an imaginary off-diagonal pair, so a transposed copy differs */
static const char COMPLEX_D_WFX[] =
    "<Number of Nuclei>\n1\n</Number of Nuclei>\n"
    "<Number of Primitives>\n2\n</Number of Primitives>\n"
    "<Number of Electrons>\n1\n</Number of Electrons>\n"
    "<Nuclear Charges>\n1.0\n</Nuclear Charges>\n"
    "<Nuclear Cartesian Coordinates>\n0 0 0\n</Nuclear Cartesian Coordinates>\n"
    "<Primitive Centers>\n1 1\n</Primitive Centers>\n"
    "<Primitive Types>\n1 2\n</Primitive Types>\n"
    "<Primitive Exponents>\n1.0 1.0\n</Primitive Exponents>\n"
    "<Relativistic 4c and X2C Spinor Blocks>\n"
    "<Relativistic Hamiltonian>\n4C-DC 137.0\n</Relativistic Hamiltonian>\n"
    "<Small Component Primitive Count>\n1\n</Small Component Primitive Count>\n"
    "</Relativistic 4c and X2C Spinor Blocks>\n"
    "<Small Component Primitive Centers>\n1\n</Small Component Primitive Centers>\n"
    "<Small Component Primitive Types>\n1\n</Small Component Primitive Types>\n"
    "<Small Component Primitive Exponents>\n1.0\n</Small Component Primitive Exponents>\n"
    "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
    "<Quaternion Kramers Spinor Basis>\n"
    "<Spinor Number>\n1\n</Spinor Number>\n"
    "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n1 0 0 0 0 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
    "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
    "<Spinor Number>\n2\n</Spinor Number>\n"
    "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0 0 1 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
    "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
    "</Quaternion Kramers Spinor Basis>\n"
    "<Kramers State Specific Spinor 1-RDMs>\n"
    "<KRDM Block>\n1 STATE_TEST 2\n"
    "<Real Part>\n0.5 0.3 0.3 0.5\n</Real Part>\n"
    "<Imag Part>\n0 0.2 -0.2 0\n</Imag Part>\n"
    "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n";

static int test_accessor(void)
{
    const char *path = AIM_BINARY_DIR "/test_state_checks_4c.wfx";
    FILE *fp = fopen(path, "wb");
    CHECK(fp != NULL, "open %s", path);
    size_t len = strlen(COMPLEX_D_WFX);
    int written = fwrite(COMPLEX_D_WFX, 1, len, fp) == len;
    CHECK(fclose(fp) == 0 && written, "write %s", path);

    int32_t st = 0;
    aim_wfx_4c_density *density = aim_wfx_4c_density_load_state(path, 1, "STATE_TEST", &st);
    CHECK(density != NULL && st == AIM_OK, "load the selected state (status %d)", (int)st);
    int32_t n = 0;
    CHECK(aim_wfx_4c_density_get_rdm(density, &n, 0, NULL, NULL) == AIM_OK && n == 2, "query n (%d)", (int)n);
    double re[4] = {0}, im[4] = {0};
    CHECK(aim_wfx_4c_density_get_rdm(density, &n, 3, re, im) == AIM_ERR_RANGE, "capacity below n * n");
    CHECK(aim_wfx_4c_density_get_rdm(density, &n, 4, re, NULL) == AIM_ERR_ARG, "one array without the other");
    CHECK(aim_wfx_4c_density_get_rdm(density, &n, 4, re, im) == AIM_OK, "copy the matrix");
    /* row-major, in the file's order: element (0, 1) is 0.3 + 0.2 i and element (1, 0) is 0.3 - 0.2 i */
    const double want_re[4] = {0.5, 0.3, 0.3, 0.5}, want_im[4] = {0.0, 0.2, -0.2, 0.0};
    for (int k = 0; k < 4; ++k) {
        CHECK(re[k] == want_re[k] && im[k] == want_im[k], "element %d: %.17g %+.17g i", k, re[k], im[k]);
    }
    aim_kinetic_eval_fn k_eval = NULL;
    aim_int k_nscratch = 0;
    CHECK(aim_wfx_4c_density_as_kinetic_source(density, &k_eval, &k_nscratch) == AIM_OK && k_eval != NULL,
          "4c kinetic source");
    double *k_scratch = (double *)malloc((size_t)k_nscratch * sizeof(double));
    CHECK(k_scratch != NULL, "alloc kinetic scratch");
    double G = NAN, K = NAN;
    const double pt[3] = {0.1, 0.2, 0.3};
    CHECK(k_eval(density, pt, k_scratch, &G, &K) == AIM_OK && isfinite(G) && G == K, "eval 4c kinetic");
    free(k_scratch);
    double j_vec[3] = {NAN, NAN, NAN};
    CHECK(aim_wfx_4c_density_eval_current(density, pt, j_vec) == AIM_OK &&
          isfinite(j_vec[0]) && isfinite(j_vec[1]) && isfinite(j_vec[2]), "eval 4c current");
    aim_wfx_4c_density_destroy(density);
    CHECK(aim_wfx_4c_density_get_rdm(NULL, &n, 4, re, im) == AIM_ERR_ARG, "null handle");
    return 0;
}

static int test_rdm(void)
{
    aim_state_rdm_report r;
    /* spinor form: a 2 x 2 Hermitian matrix against itself, a control that differs in one element, and the transpose */
    const double w_re[4] = {0.5, 0.3, 0.3, 0.5}, w_im[4] = {0.0, 0.2, -0.2, 0.0};
    const double c_re[4] = {0.5, 0.3, 0.3, 0.5 + 1e-9}, c_im[4] = {0.0, 0.2, -0.2, 0.0};
    const double t_im[4] = {0.0, -0.2, 0.2, 0.0};
    CHECK(aim_state_check_rdm(2, w_re, w_im, AIM_STATE_NATIVE_SPINOR, w_re, w_im, c_re, c_im, 1e-12, &r) ==
              AIM_OK, "spinor form");
    CHECK(r.matches && r.max_abs_difference == 0.0 && r.control_supplied && r.control_rejected,
          "match %d (%.3g), control rejected %d (%.3g)", (int)r.matches, r.max_abs_difference,
          (int)r.control_rejected, r.control_max_abs_difference);
    CHECK(r.wfx_hermiticity == 0.0 && r.native_hermiticity == 0.0, "Hermitian inputs");
    CHECK(r.wfx_trace_re == 1.0 && r.wfx_trace_im == 0.0 && r.native_trace_re == 1.0, "traces");
    CHECK(aim_state_check_rdm(2, w_re, w_im, AIM_STATE_NATIVE_SPINOR, w_re, t_im, NULL, NULL, 1e-12, &r) ==
              AIM_OK, "transposed source");
    CHECK(!r.matches && fabs(r.max_abs_difference - 0.4) < 1e-15 && !r.control_supplied,
          "a transposed source must fail (difference %.17g)", r.max_abs_difference);

    /* Kramers-pair form: P (2 x 2, real) against the 4 x 4 spinor matrix of the documented expansion */
    const double p[4] = {1.9, 0.1, 0.1, 0.1};
    double s_re[16] = {0}, s_im[16] = {0}, bad[16] = {0};
    for (int a = 0; a < 2; ++a) {
        for (int b = 0; b < 2; ++b) {
            s_re[(2 * a) * 4 + 2 * b] = p[a * 2 + b] / 2.0;
            s_re[(2 * a + 1) * 4 + 2 * b + 1] = p[a * 2 + b] / 2.0;
            bad[(2 * a) * 4 + 2 * b + 1] = p[a * 2 + b] / 2.0; /* the pair placed in the alpha-beta block */
            bad[(2 * a + 1) * 4 + 2 * b] = p[a * 2 + b] / 2.0;
        }
    }
    const double control_p[4] = {1.8, 0.1, 0.1, 0.2};
    CHECK(aim_state_check_rdm(4, s_re, s_im, AIM_STATE_NATIVE_KRAMERS_PAIR, p, NULL, control_p, NULL, 1e-15, &r) ==
              AIM_OK, "Kramers-pair form");
    CHECK(r.matches && r.max_abs_difference == 0.0 && r.control_rejected, "expansion %.3g, control %.3g",
          r.max_abs_difference, r.control_max_abs_difference);
    CHECK(fabs(r.native_trace_re - 2.0) < 1e-15 && fabs(r.wfx_trace_re - 2.0) < 1e-15, "pair trace %.17g",
          r.native_trace_re);
    CHECK(aim_state_check_rdm(4, bad, s_im, AIM_STATE_NATIVE_KRAMERS_PAIR, p, NULL, NULL, NULL, 1e-15, &r) ==
              AIM_OK && !r.matches, "a pair matrix in the wrong block must fail");

    /* a non-Hermitian WFX matrix: the report measures it and the comparison stays separate */
    const double h_im[4] = {0.0, 0.2, 0.1, 0.0};
    CHECK(aim_state_check_rdm(2, w_re, h_im, AIM_STATE_NATIVE_SPINOR, w_re, h_im, NULL, NULL, 1e-12, &r) ==
              AIM_OK && r.matches && fabs(r.wfx_hermiticity - 0.3) < 1e-15, "Hermiticity %.17g", r.wfx_hermiticity);

    /* invalid input */
    const double nan_re[4] = {0.5, NAN, 0.3, 0.5};
    CHECK(aim_state_check_rdm(2, nan_re, w_im, AIM_STATE_NATIVE_SPINOR, w_re, w_im, NULL, NULL, 1e-12, &r) ==
              AIM_ERR_ARG, "non-finite input");
    CHECK(aim_state_check_rdm(3, s_re, s_im, AIM_STATE_NATIVE_KRAMERS_PAIR, p, NULL, NULL, NULL, 1e-12, &r) ==
              AIM_ERR_ARG, "odd dimension in the Kramers-pair form");
    CHECK(aim_state_check_rdm(4, s_re, s_im, AIM_STATE_NATIVE_KRAMERS_PAIR, p, p, NULL, NULL, 1e-12, &r) ==
              AIM_ERR_ARG, "imaginary part in the Kramers-pair form");
    CHECK(aim_state_check_rdm(2, w_re, w_im, 3, w_re, w_im, NULL, NULL, 1e-12, &r) == AIM_ERR_ARG, "unknown form");
    CHECK(aim_state_check_rdm(2, w_re, w_im, AIM_STATE_NATIVE_SPINOR, w_re, w_im, NULL, NULL, 0.0, &r) ==
              AIM_ERR_ARG, "zero tolerance");
    CHECK(aim_state_check_rdm(2, w_re, w_im, AIM_STATE_NATIVE_SPINOR, w_re, w_im, NULL, c_im, 1e-12, &r) ==
              AIM_ERR_ARG, "control imaginary part without its real part");
    return 0;
}

static int test_spectral(void)
{
    aim_state_spectral_report r;
    /* D = 1.5 v1 v1^H + 0.5 v2 v2^H with v1 = (1, i)/sqrt 2 and v2 = (1, -i)/sqrt 2, so D = [[1, -i/2], [i/2, 1]] */
    const double h = sqrt(0.5);
    const double v_re[4] = {h, h, 0.0, 0.0}, v_im[4] = {0.0, 0.0, h, -h};
    const double d_re[4] = {1.0, 0.0, 0.0, 1.0}, d_im[4] = {0.0, -0.5, 0.5, 0.0};
    const double occ[2] = {1.5, 0.5};
    const double weights[4] = {0.7, -0.2, 0.5, -0.05};
    CHECK(aim_state_check_spectral(2, 2, d_re, d_im, v_re, v_im, occ, 1e-12, 4, weights, &r) == AIM_OK,
          "spectral check");
    CHECK(r.within_bound && r.residual_max <= 1e-15 && r.residual_frobenius <= 1e-15,
          "rebuild residual %.3g (Frobenius %.3g) against the bound %.3g", r.residual_max, r.residual_frobenius,
          r.residual_bound);
    CHECK(r.residual_bound == 100.0 * DBL_EPSILON * 2.0, "bound %.17g", r.residual_bound);
    CHECK(r.occupations_admissible && r.n_negative_occupations == 0 && r.occupation_min == 0.5 &&
              r.occupation_max == 1.5 && r.negative_occupation_l1 == 0.0, "occupations");
    CHECK(r.n_negative_weights == 2 && fabs(r.negative_weight_sum + 0.25) < 1e-15, "negative weights %d, %.17g",
          (int)r.n_negative_weights, r.negative_weight_sum);

    /* a source matrix that the eigensystem does not rebuild */
    const double d_off[4] = {1.0, 1e-10, 1e-10, 1.0};
    CHECK(aim_state_check_spectral(2, 2, d_off, d_im, v_re, v_im, occ, 1e-12, 0, NULL, &r) == AIM_OK &&
              !r.within_bound, "a perturbed source must fail (residual %.3g)", r.residual_max);

    /* a negative occupation beyond roundoff */
    const double occ_neg[2] = {2.1, -0.1};
    CHECK(aim_state_check_spectral(2, 2, d_re, d_im, v_re, v_im, occ_neg, 1e-12, 0, NULL, &r) == AIM_OK &&
              !r.occupations_admissible && r.n_negative_occupations == 1 && r.occupation_min == -0.1 &&
              r.negative_occupation_l1 == 0.1, "negative occupation");

    /* no negative occupation gives +0, not -0 */
    CHECK(aim_state_check_spectral(2, 2, d_re, d_im, v_re, v_im, occ, 1e-12, 0, NULL, &r) == AIM_OK &&
              r.negative_occupation_l1 == 0.0 && !signbit(r.negative_occupation_l1), "sign of a zero l1 norm");

    /* entries near 1e170: the Frobenius norm must not overflow before the norm itself does */
    const double big_d[1] = {1e170}, big_zero[1] = {0.0}, big_v[1] = {1.0}, big_occ[1] = {1.000000000000001e170};
    CHECK(aim_state_check_spectral(1, 1, big_d, big_zero, big_v, big_zero, big_occ, 1e-12, 0, NULL, &r) == AIM_OK &&
              isfinite(r.residual_frobenius) && r.within_bound && r.residual_frobenius <= r.residual_bound,
          "large entries: Frobenius %.3g, bound %.3g", r.residual_frobenius, r.residual_bound);

    /* invalid input */
    CHECK(aim_state_check_spectral(2, 3, d_re, d_im, v_re, v_im, occ, 1e-12, 0, NULL, &r) == AIM_ERR_ARG,
          "support larger than the dimension");
    CHECK(aim_state_check_spectral(2, 2, d_re, d_im, v_re, v_im, occ, 0.0, 0, NULL, &r) == AIM_ERR_ARG,
          "zero occupation bound");
    CHECK(aim_state_check_spectral(2, 2, d_re, d_im, v_re, v_im, occ, 1e-12, 2, NULL, &r) == AIM_ERR_ARG,
          "weights missing");
    return 0;
}

/* ------------------------------------------------------------------------------------------------------------- *
 * The SCF reference check
 * ------------------------------------------------------------------------------------------------------------- */

#define SCF_PAIRS 4
#define SCF_LARGE 3
#define SCF_SMALL 2
#define SCF_PROBES 4

/* the report is read by the Wolfram bridge as six int32 and twelve doubles with no padding */
_Static_assert(sizeof(aim_state_scf_report) == 6 * sizeof(int32_t) + 12 * sizeof(double), "SCF report layout");
_Static_assert(sizeof(aim_state_scf_tolerances) == 7 * sizeof(double), "SCF tolerances layout");

/* One side of the check: the pair occupations and energies, and the quaternion coefficients [pair][primitive][component] */
typedef struct scf_side {
    double occupations[SCF_PAIRS];
    double energies[SCF_PAIRS];
    double large[SCF_PAIRS][SCF_LARGE][4];
    double small[SCF_PAIRS][SCF_SMALL][4];
} scf_side;

/* The primitives at the probe points, [probe][primitive] */
typedef struct scf_values {
    double large[SCF_PROBES][SCF_LARGE];
    double small[SCF_PROBES][SCF_SMALL];
} scf_values;

/* Pairs 0 and 1 carry weight on the first two primitives of both components. Pair 2 carries it on the third large
 * primitive alone (D(2, 2) = 0.01), and pair 3 is empty: its occupation is in the report and in no 1-RDM. The last probe
 * lies where only the third large primitive is not zero, and there it is 1e4, so that a tiny change of D(2, 2) is a
 * large change of the density. By hand: D_large = [[1.63, -0.29, 0], [-0.29, 1.65, 0], [0, 0, 0.01]] and
 * D_small = [[0.0092, -0.0041], [-0.0041, 0.0084]]. */
static const scf_side SCF_BASE = {
    {2.0, 1.0, 1.0, 0.0},
    {-1.5, -0.25, 0.75, 1.25},
    {{{0.6, 0.3, -0.2, 0.1}, {0.2, -0.4, 0.5, 0.3}, {0.0, 0.0, 0.0, 0.0}},
     {{-0.1, 0.7, 0.2, -0.3}, {0.4, 0.1, -0.6, 0.2}, {0.0, 0.0, 0.0, 0.0}},
     {{0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.1, 0.0, 0.0, 0.0}},
     {{0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}}},
    {{{0.05, -0.02, 0.03, 0.01}, {0.0, 0.04, -0.01, 0.02}},
     {{0.02, 0.0, 0.01, -0.03}, {-0.04, 0.01, 0.0, 0.05}},
     {{0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}},
     {{0.0, 0.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0}}}};

static const scf_values SCF_PROBE_VALUES = {
    {{1.0, 0.5, 0.0}, {0.2, -0.3, 0.0}, {-0.7, 0.9, 0.0}, {0.0, 0.0, 1e4}},
    {{0.1, 0.2}, {0.0, 0.0}, {-0.3, 0.1}, {0.0, 0.0}}};

static const aim_state_scf_tolerances SCF_PUBLISHED = {1e-13, 1e-13, 1e-10, 1e-12, 1e-12, 2e-10, 2e-11};

static int32_t scf_call(const scf_side *w, const scf_side *n, const aim_state_scf_tolerances *tol,
                        aim_state_scf_report *r)
{
    return aim_state_check_scf(SCF_PAIRS, SCF_LARGE, SCF_SMALL, SCF_PROBES, w->occupations, n->occupations,
                                 w->energies, n->energies, &w->large[0][0][0], &n->large[0][0][0], &w->small[0][0][0],
                                 &n->small[0][0][0], &SCF_PROBE_VALUES.large[0][0], &SCF_PROBE_VALUES.small[0][0], tol,
                                 r);
}

/* One pair, one primitive in each component and one probe, so that the numbers of a single 1-RDM element can be set by
 * hand: the large coefficient is (q, 0, 0, 0), the small one is zero, and chi is the large primitive at the probe. */
static int32_t scf_tiny(double occ_w, double occ_n, double en_w, double en_n, double q_w, double q_n, double chi,
                        const aim_state_scf_tolerances *tol, aim_state_scf_report *r)
{
    const double wl[4] = {q_w, 0.0, 0.0, 0.0}, nl[4] = {q_n, 0.0, 0.0, 0.0}, zero[4] = {0.0, 0.0, 0.0, 0.0};
    const double chi_large[1] = {chi}, chi_small[1] = {0.0};
    return aim_state_check_scf(1, 1, 1, 1, &occ_w, &occ_n, &en_w, &en_n, wl, nl, zero, zero, chi_large, chi_small, tol,
                                 r);
}

typedef struct scf_ref {
    double occupation_abs, occupation_scaled, energy_abs, energy_scaled, large_abs, large_relative, small_abs,
        small_relative, density_abs, density_scaled, electrons_w, electrons_n;
} scf_ref;

static double scf_scaled(double a, double b, double atol, double rtol)
{
    return fabs(a - b) / (atol + rtol * fmax(fabs(a), fabs(b)));
}

/* One component, written with whole matrices: D = sum over the pairs of the occupation times Q Q^T, the norms of D_W,
 * D_N and their difference as plain square roots of sums of squares, and the density at every probe from the full double
 * sum. The library builds the same numbers one row at a time. */
static void scf_block_reference(int n, const double *occ_w, const double *occ_n, const double *qw, const double *qn,
                                const double *chi, double *max_abs, double *relative, double *rho_w, double *rho_n)
{
    double dw[SCF_LARGE][SCF_LARGE], dn[SCF_LARGE][SCF_LARGE];
    double sw = 0.0, sn = 0.0, sd = 0.0, mx = 0.0;
    for (int p = 0; p < n; ++p) {
        for (int q = 0; q < n; ++q) {
            dw[p][q] = 0.0;
            dn[p][q] = 0.0;
            for (int k = 0; k < SCF_PAIRS; ++k) {
                double gw = 0.0, gn = 0.0;
                for (int c = 0; c < 4; ++c) {
                    gw += qw[(k * n + p) * 4 + c] * qw[(k * n + q) * 4 + c];
                    gn += qn[(k * n + p) * 4 + c] * qn[(k * n + q) * 4 + c];
                }
                dw[p][q] += occ_w[k] * gw;
                dn[p][q] += occ_n[k] * gn;
            }
            sw += dw[p][q] * dw[p][q];
            sn += dn[p][q] * dn[p][q];
            sd += (dw[p][q] - dn[p][q]) * (dw[p][q] - dn[p][q]);
            mx = fmax(mx, fabs(dw[p][q] - dn[p][q]));
        }
    }
    *max_abs = mx;
    *relative = sqrt(sd) / fmax(1.0, fmax(sqrt(sw), sqrt(sn)));
    for (int j = 0; j < SCF_PROBES; ++j) {
        for (int p = 0; p < n; ++p) {
            for (int q = 0; q < n; ++q) {
                rho_w[j] += chi[j * n + p] * dw[p][q] * chi[j * n + q];
                rho_n[j] += chi[j * n + p] * dn[p][q] * chi[j * n + q];
            }
        }
    }
}

static void scf_reference(const scf_side *w, const scf_side *n, const aim_state_scf_tolerances *tol, scf_ref *ref)
{
    const aim_state_scf_tolerances *t = tol ? tol : &SCF_PUBLISHED;
    double rho_w[SCF_PROBES] = {0.0}, rho_n[SCF_PROBES] = {0.0};
    memset(ref, 0, sizeof *ref);
    for (int k = 0; k < SCF_PAIRS; ++k) {
        ref->occupation_abs = fmax(ref->occupation_abs, fabs(w->occupations[k] - n->occupations[k]));
        ref->occupation_scaled = fmax(ref->occupation_scaled,
                                      scf_scaled(w->occupations[k], n->occupations[k], t->occupation_atol,
                                                 t->occupation_rtol));
        ref->energy_abs = fmax(ref->energy_abs, fabs(w->energies[k] - n->energies[k]));
        ref->energy_scaled = fmax(ref->energy_scaled,
                                  scf_scaled(w->energies[k], n->energies[k], t->energy_atol, t->energy_rtol));
        ref->electrons_w += w->occupations[k];
        ref->electrons_n += n->occupations[k];
    }
    scf_block_reference(SCF_LARGE, w->occupations, n->occupations, &w->large[0][0][0], &n->large[0][0][0],
                        &SCF_PROBE_VALUES.large[0][0], &ref->large_abs, &ref->large_relative, rho_w, rho_n);
    scf_block_reference(SCF_SMALL, w->occupations, n->occupations, &w->small[0][0][0], &n->small[0][0][0],
                        &SCF_PROBE_VALUES.small[0][0], &ref->small_abs, &ref->small_relative, rho_w, rho_n);
    for (int j = 0; j < SCF_PROBES; ++j) {
        ref->density_abs = fmax(ref->density_abs, fabs(rho_w[j] - rho_n[j]));
        ref->density_scaled = fmax(ref->density_scaled, scf_scaled(rho_w[j], rho_n[j], t->density_atol, t->density_rtol));
    }
}

/* Numbers that come from the same operations in the library and in the reference agree to 1e-13. A difference of two
 * nearly equal sums (the density at a probe, which the two build in different orders) agrees to 1e-6 of itself plus a
 * floor, the roundoff of the sums it is the difference of: a mistake in a formula moves such a number by a factor, not by
 * a millionth, and the hand-computed numbers below are tested much more tightly. */
static int scf_equal(double a, double b)
{
    return fabs(a - b) <= 1e-13 * fmax(fabs(a), fabs(b));
}

static int scf_near(double a, double b, double floor)
{
    return fabs(a - b) <= 1e-6 * fmax(fabs(a), fabs(b)) + floor;
}

#define SCF_EQUAL(field, want) \
    CHECK(scf_equal((field), (want)), "%s: %s is %.17g, the reference %.17g", label, #field, (double)(field), (double)(want))
#define SCF_NEAR(field, want, floor) \
    CHECK(scf_near((field), (want), (floor)), "%s: %s is %.17g, the reference %.17g", label, #field, (double)(field), \
          (double)(want))

/* The library against the reference written above, on every number of the report and on the four verdicts */
static int scf_agrees(const char *label, const scf_side *w, const scf_side *n, const aim_state_scf_tolerances *tol,
                      aim_state_scf_report *r)
{
    scf_ref ref;
    CHECK(scf_call(w, n, tol, r) == AIM_OK, "%s: the check runs", label);
    scf_reference(w, n, tol, &ref);
    CHECK(r->n_pairs == SCF_PAIRS && r->n_probes == SCF_PROBES, "%s: counts %d and %d", label, (int)r->n_pairs,
          (int)r->n_probes);
    SCF_EQUAL(r->occupation_max_abs, ref.occupation_abs);
    SCF_EQUAL(r->occupation_max_scaled, ref.occupation_scaled);
    SCF_EQUAL(r->energy_max_abs, ref.energy_abs);
    SCF_EQUAL(r->energy_max_scaled, ref.energy_scaled);
    SCF_NEAR(r->large_max_abs, ref.large_abs, 1e-15);
    SCF_NEAR(r->large_relative_frobenius, ref.large_relative, 1e-15);
    SCF_NEAR(r->small_max_abs, ref.small_abs, 1e-15);
    SCF_NEAR(r->small_relative_frobenius, ref.small_relative, 1e-15);
    SCF_NEAR(r->density_max_abs, ref.density_abs, 1e-14);
    SCF_NEAR(r->density_max_scaled, ref.density_scaled, 1e-4);
    SCF_EQUAL(r->wfx_electrons, ref.electrons_w);
    SCF_EQUAL(r->native_electrons, ref.electrons_n);
    const aim_state_scf_tolerances *t = tol ? tol : &SCF_PUBLISHED;
    CHECK(r->occupations_match == (ref.occupation_scaled <= 1.0) && r->energies_match == (ref.energy_scaled <= 1.0) &&
              r->rdm_match == (ref.large_relative <= t->rdm_relative_frobenius &&
                               ref.small_relative <= t->rdm_relative_frobenius) &&
              r->density_match == (ref.density_scaled <= 1.0),
          "%s: verdicts %d %d %d %d", label, (int)r->occupations_match, (int)r->energies_match, (int)r->rdm_match,
          (int)r->density_match);
    return 0;
}

static int scf_report_has_nan(const aim_state_scf_report *r)
{
    const double v[12] = {r->occupation_max_abs, r->occupation_max_scaled, r->energy_max_abs, r->energy_max_scaled,
                          r->large_max_abs, r->large_relative_frobenius, r->small_max_abs, r->small_relative_frobenius,
                          r->density_max_abs, r->density_max_scaled, r->wfx_electrons, r->native_electrons};
    for (int i = 0; i < 12; ++i) {
        if (isnan(v[i])) return 1;
    }
    return 0;
}

static int test_scf(void)
{
    aim_state_scf_report r;
    scf_side w = SCF_BASE;

    /* the same pairs on both sides: every difference is exactly zero and every verdict is a match */
    if (scf_agrees("identical sides", &w, &SCF_BASE, NULL, &r)) return 1;
    CHECK(r.occupations_match && r.energies_match && r.rdm_match && r.density_match, "identical sides must match");
    CHECK(r.occupation_max_abs == 0.0 && r.energy_max_abs == 0.0 && r.large_max_abs == 0.0 && r.small_max_abs == 0.0 &&
              r.large_relative_frobenius == 0.0 && r.small_relative_frobenius == 0.0 && r.density_max_abs == 0.0 &&
              r.density_max_scaled == 0.0 && r.occupation_max_scaled == 0.0 && r.energy_max_scaled == 0.0,
          "identical sides: every difference is zero");
    CHECK(r.wfx_electrons == 4.0 && r.native_electrons == 4.0 && r.n_pairs == 4 && r.n_probes == 4,
          "electrons %.17g and %.17g, %d pairs, %d probes", r.wfx_electrons, r.native_electrons, (int)r.n_pairs,
          (int)r.n_probes);

    /* hand-computed numbers: 0.01 more occupation in WFX pair 0 changes each 1-RDM by 0.01 times the Gram matrix of that
       pair, whose largest elements are 0.54 (large, primitive 1) and 0.0039 (small, primitive 0); the largest change of
       a density is 0.00771026, at the probe (-0.7, 0.9, 0 | -0.3, 0.1) */
    w = SCF_BASE;
    w.occupations[0] += 0.01;
    if (scf_agrees("occupation of pair 0 plus 0.01", &w, &SCF_BASE, NULL, &r)) return 1;
    CHECK(fabs(r.large_max_abs - 0.0054) < 1e-13 && fabs(r.small_max_abs - 3.9e-5) < 1e-14 &&
              fabs(r.density_max_abs - 0.00771026) < 1e-12 && fabs(r.occupation_max_abs - 0.01) < 1e-15 &&
              fabs(r.wfx_electrons - 4.01) < 1e-14,
          "hand-computed differences: %.17g %.17g %.17g", r.large_max_abs, r.small_max_abs, r.density_max_abs);
    CHECK(!r.occupations_match && !r.rdm_match && !r.density_match && r.energies_match, "the occupation moves three verdicts");
    /* the other sign: every difference is the WFX side minus the native side, and the report holds absolute values */
    w = SCF_BASE;
    w.occupations[0] -= 0.01;
    if (scf_agrees("occupation of pair 0 minus 0.01", &w, &SCF_BASE, NULL, &r)) return 1;
    CHECK(fabs(r.large_max_abs - 0.0054) < 1e-13 && fabs(r.small_max_abs - 3.9e-5) < 1e-14 &&
              fabs(r.density_max_abs - 0.00771026) < 1e-12 && fabs(r.occupation_max_abs - 0.01) < 1e-15 &&
              fabs(r.wfx_electrons - 3.99) < 1e-14 && r.native_electrons == 4.0,
          "hand-computed differences of the other sign: %.17g %.17g %.17g", r.large_max_abs, r.small_max_abs,
          r.density_max_abs);

    /* each verdict fails on its own, by one change in one input */
    w = SCF_BASE;
    w.occupations[3] += 1e-9; /* the empty pair: it is in no 1-RDM */
    if (scf_agrees("occupation of the empty pair", &w, &SCF_BASE, NULL, &r)) return 1;
    CHECK(!r.occupations_match && r.energies_match && r.rdm_match && r.density_match && r.occupation_max_scaled > 1e3,
          "only the occupations fail: %d %d %d %d", (int)r.occupations_match, (int)r.energies_match, (int)r.rdm_match,
          (int)r.density_match);
    w = SCF_BASE;
    w.energies[0] += 1e-9; /* the pair energies are in no 1-RDM either */
    if (scf_agrees("energy of pair 0", &w, &SCF_BASE, NULL, &r)) return 1;
    CHECK(r.occupations_match && !r.energies_match && r.rdm_match && r.density_match && r.energy_max_scaled > 5.0 &&
              r.energy_max_scaled < 20.0,
          "only the energies fail: %d %d %d %d, scaled %.6g", (int)r.occupations_match, (int)r.energies_match,
          (int)r.rdm_match, (int)r.density_match, r.energy_max_scaled);
    w = SCF_BASE;
    w.large[0][0][0] += 1e-11; /* D(0, 0) moves by 2.4e-11: about 1e-11 of the norm, but a density change of 3e-11 */
    if (scf_agrees("coefficient of pair 0", &w, &SCF_BASE, NULL, &r)) return 1;
    CHECK(r.occupations_match && r.energies_match && !r.rdm_match && r.density_match &&
              r.large_relative_frobenius > 1e-12 && r.small_relative_frobenius == 0.0 && r.density_max_scaled < 1.0,
          "only the 1-RDM fails: %d %d %d %d, %.6g, density %.6g", (int)r.occupations_match, (int)r.energies_match,
          (int)r.rdm_match, (int)r.density_match, r.large_relative_frobenius, r.density_max_scaled);
    w = SCF_BASE;
    w.large[2][2][0] += 5e-12; /* D(2, 2) moves by 1e-12, which the norm does not see, but it is multiplied by 1e8 */
    if (scf_agrees("coefficient of pair 2", &w, &SCF_BASE, NULL, &r)) return 1;
    CHECK(r.occupations_match && r.energies_match && r.rdm_match && !r.density_match && r.large_relative_frobenius < 1e-12 &&
              r.density_max_scaled > 2.0,
          "only the density fails: %d %d %d %d, %.6g, density %.6g", (int)r.occupations_match, (int)r.energies_match,
          (int)r.rdm_match, (int)r.density_match, r.large_relative_frobenius, r.density_max_scaled);

    /* the small component alone fails the 1-RDM verdict too */
    w = SCF_BASE;
    w.small[1][1][3] += 1e-9;
    if (scf_agrees("small coefficient", &w, &SCF_BASE, NULL, &r)) return 1;
    CHECK(!r.rdm_match && r.large_relative_frobenius == 0.0 && r.small_relative_frobenius > 1e-12,
          "the small component alone fails the 1-RDM verdict (%.6g)", r.small_relative_frobenius);

    /* a NULL tolerances pointer is the published bounds, and a tolerance that is supplied governs its own verdict */
    aim_state_scf_report r_null, r_published, r_loose;
    w = SCF_BASE;
    w.large[0][0][0] += 1e-11;
    CHECK(scf_call(&w, &SCF_BASE, NULL, &r_null) == AIM_OK &&
              scf_call(&w, &SCF_BASE, &SCF_PUBLISHED, &r_published) == AIM_OK &&
              memcmp(&r_null, &r_published, sizeof r_null) == 0 && !r_null.rdm_match,
          "NULL tolerances must give the report of the published values");
    aim_state_scf_tolerances loose = SCF_PUBLISHED;
    loose.rdm_relative_frobenius = 1e-9;
    CHECK(scf_call(&w, &SCF_BASE, &loose, &r_loose) == AIM_OK && r_loose.rdm_match &&
              r_loose.large_relative_frobenius == r_null.large_relative_frobenius,
          "a looser 1-RDM bound accepts the same difference");
    loose = SCF_PUBLISHED;
    loose.density_atol = 1e-12;
    loose.density_rtol = 1e-13;
    CHECK(scf_call(&w, &SCF_BASE, &loose, &r_loose) == AIM_OK && !r_loose.density_match && !r_loose.rdm_match &&
              r_loose.occupations_match,
          "a tighter density bound rejects it");

    /* two calls on the same input agree bit for bit */
    CHECK(scf_call(&w, &SCF_BASE, NULL, &r_published) == AIM_OK && memcmp(&r_null, &r_published, sizeof r_null) == 0,
          "repeated calls must agree bit for bit");
    return 0;
}

/* A Kramers phase rotates the two planes of the quaternion (Q0, Q1) and (Q2, Q3) of a pair, as in the verifier's phase
 * regression. phase_step moves the phase from one primitive to the next; zero is a gauge change of the pair. */
static void scf_rotate(scf_side *s, double first_phase, double pair_step, double phase_step)
{
    for (int k = 0; k < SCF_PAIRS; ++k) {
        for (int part = 0; part < 2; ++part) {
            const int count = part == 0 ? SCF_LARGE : SCF_SMALL;
            for (int p = 0; p < count; ++p) {
                double *q = part == 0 ? s->large[k][p] : s->small[k][p];
                const double phase = first_phase + pair_step * k + phase_step * p;
                const double c = cos(phase), sn = sin(phase);
                const double q0 = q[0], q1 = q[1], q2 = q[2], q3 = q[3];
                q[0] = c * q0 - sn * q1;
                q[1] = sn * q0 + c * q1;
                q[2] = c * q2 + sn * q3;
                q[3] = -sn * q2 + c * q3;
            }
        }
    }
}

static int test_scf_gauge(void)
{
    aim_state_scf_report r;
    scf_side w = SCF_BASE;
    scf_rotate(&w, 0.35, 0.9, 0.0);
    double moved = 0.0;
    for (int k = 0; k < SCF_PAIRS; ++k) {
        for (int p = 0; p < SCF_LARGE; ++p) {
            for (int c = 0; c < 4; ++c) moved = fmax(moved, fabs(w.large[k][p][c] - SCF_BASE.large[k][p][c]));
        }
    }
    CHECK(moved > 0.1, "the rotation must change the coefficients (by %.3g)", moved);

    /* the rotated pairs against the unrotated native pairs: the same 1-RDMs to roundoff, so every verdict matches */
    CHECK(scf_call(&w, &SCF_BASE, NULL, &r) == AIM_OK, "rotated pairs");
    CHECK(r.occupations_match && r.energies_match && r.rdm_match && r.density_match, "a phase rotation must not matter");
    CHECK(r.large_max_abs < 1e-14 && r.small_max_abs < 1e-15 && r.large_relative_frobenius < 1e-14 &&
              r.small_relative_frobenius < 1e-14 && r.density_max_scaled < 1e-3,
          "differences of roundoff only: %.3g %.3g %.3g %.3g %.3g", r.large_max_abs, r.small_max_abs,
          r.large_relative_frobenius, r.small_relative_frobenius, r.density_max_scaled);

    /* a rotation by a different angle for each primitive of a pair is not a gauge change: it moves D(0, 1) and the rest */
    w = SCF_BASE;
    scf_rotate(&w, 0.35, 0.9, 0.5);
    CHECK(scf_call(&w, &SCF_BASE, NULL, &r) == AIM_OK && !r.rdm_match && r.large_relative_frobenius > 1e-3,
          "a phase that depends on the primitive must fail (%.3g)", r.large_relative_frobenius);

    /* so is a sign that differs between primitives: the whole of primitive 1 in pair 0 flipped */
    w = SCF_BASE;
    for (int c = 0; c < 4; ++c) w.large[0][1][c] = -w.large[0][1][c];
    CHECK(scf_call(&w, &SCF_BASE, NULL, &r) == AIM_OK && !r.rdm_match && r.large_relative_frobenius > 1e-3,
          "a sign flip of one primitive must fail (%.3g)", r.large_relative_frobenius);

    /* what the 1-RDM sees is n Q Q: pair 0 with occupation 1 instead of 2 and its coefficients scaled by sqrt 2 gives the
       same 1-RDMs, but not the same occupations */
    w = SCF_BASE;
    w.occupations[0] = 1.0;
    for (int p = 0; p < SCF_LARGE; ++p) {
        for (int c = 0; c < 4; ++c) w.large[0][p][c] *= sqrt(2.0);
    }
    for (int p = 0; p < SCF_SMALL; ++p) {
        for (int c = 0; c < 4; ++c) w.small[0][p][c] *= sqrt(2.0);
    }
    CHECK(scf_call(&w, &SCF_BASE, NULL, &r) == AIM_OK && r.rdm_match && r.density_match && !r.occupations_match &&
              r.large_relative_frobenius < 1e-14 && r.wfx_electrons == 3.0,
          "the weight n Q Q is what the 1-RDM sees (relative %.3g)", r.large_relative_frobenius);
    return 0;
}

static int test_scf_ties(void)
{
    aim_state_scf_report r;
    aim_state_scf_tolerances t = SCF_PUBLISHED;

    /* every number here is a binary fraction, so each limit and each ratio is computed exactly: |a - b| = 0.5 against
       0.25 + 0.5 * 0.5 is a ratio of exactly 1, which passes (<=); a limit smaller by a part in 1e12 does not */
    t.occupation_atol = 0.25;
    t.occupation_rtol = 0.5;
    CHECK(scf_tiny(0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &t, &r) == AIM_OK && r.occupation_max_abs == 0.5 &&
              r.occupation_max_scaled == 1.0 && r.occupations_match && r.energies_match && r.rdm_match && r.density_match,
          "an occupation difference on its tolerance passes (scaled %.17g)", r.occupation_max_scaled);
    CHECK(scf_tiny(0.5 * (1.0 + 1e-12), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, &t, &r) == AIM_OK && r.occupation_max_scaled > 1.0 &&
              !r.occupations_match,
          "an occupation difference just beyond its tolerance fails (scaled %.17g)", r.occupation_max_scaled);

    t = SCF_PUBLISHED;
    t.energy_atol = 0.25;
    t.energy_rtol = 0.5;
    CHECK(scf_tiny(1.0, 1.0, 0.5, 0.0, 0.0, 0.0, 0.0, &t, &r) == AIM_OK && r.energy_max_abs == 0.5 &&
              r.energy_max_scaled == 1.0 && r.energies_match && r.occupations_match,
          "an energy difference on its tolerance passes (scaled %.17g)", r.energy_max_scaled);
    CHECK(scf_tiny(1.0, 1.0, 0.5 * (1.0 + 1e-12), 0.0, 0.0, 0.0, 0.0, &t, &r) == AIM_OK && !r.energies_match &&
              r.energy_max_scaled > 1.0,
          "an energy difference just beyond its tolerance fails");

    /* a 1-RDM element 0.25 against 0: the relative Frobenius difference is 0.25 / max(1, 0.25, 0) = 0.25 exactly */
    t = SCF_PUBLISHED;
    t.rdm_relative_frobenius = 0.25;
    CHECK(scf_tiny(1.0, 1.0, 0.0, 0.0, 0.5, 0.0, 0.0, &t, &r) == AIM_OK && r.large_max_abs == 0.25 &&
              r.large_relative_frobenius == 0.25 && r.small_relative_frobenius == 0.0 && r.rdm_match && r.density_match,
          "a relative Frobenius difference on its bound passes (%.17g)", r.large_relative_frobenius);
    t.rdm_relative_frobenius = 0.25 * (1.0 - 1e-12);
    CHECK(scf_tiny(1.0, 1.0, 0.0, 0.0, 0.5, 0.0, 0.0, &t, &r) == AIM_OK && !r.rdm_match,
          "a relative Frobenius difference just beyond its bound fails");

    /* a density 0.25 against 0 at a probe where the primitive is 1: 0.25 / (0.125 + 0.5 * 0.25) is exactly 1 */
    t = SCF_PUBLISHED;
    t.rdm_relative_frobenius = 1.0;
    t.density_atol = 0.125;
    t.density_rtol = 0.5;
    CHECK(scf_tiny(1.0, 1.0, 0.0, 0.0, 0.5, 0.0, 1.0, &t, &r) == AIM_OK && r.density_max_abs == 0.25 &&
              r.density_max_scaled == 1.0 && r.density_match && r.rdm_match,
          "a density difference on its tolerance passes (scaled %.17g)", r.density_max_scaled);
    t.density_atol = 0.125 * (1.0 - 1e-12);
    CHECK(scf_tiny(1.0, 1.0, 0.0, 0.0, 0.5, 0.0, 1.0, &t, &r) == AIM_OK && !r.density_match && r.rdm_match &&
              r.density_max_scaled > 1.0,
          "a density difference just beyond its tolerance fails");
    return 0;
}

static int test_scf_input(void)
{
    aim_state_scf_report r, zero;
    scf_side w = SCF_BASE, n = SCF_BASE;
    scf_values v = SCF_PROBE_VALUES;
    memset(&zero, 0, sizeof zero);

    /* every array in turn: NaN, Inf and a null pointer are refused, and the refused report is all zero */
    double *mutable_arrays[10] = {w.occupations, n.occupations, w.energies, n.energies, &w.large[0][0][0],
                                  &n.large[0][0][0], &w.small[0][0][0], &n.small[0][0][0], &v.large[0][0], &v.small[0][0]};
    for (int a = 0; a < 10; ++a) {
        const double saved = mutable_arrays[a][0];
        const double bad[3] = {NAN, INFINITY, -INFINITY};
        for (int b = 0; b < 3; ++b) {
            mutable_arrays[a][0] = bad[b];
            memset(&r, 0xFF, sizeof r);
            CHECK(aim_state_check_scf(SCF_PAIRS, SCF_LARGE, SCF_SMALL, SCF_PROBES, mutable_arrays[0], mutable_arrays[1],
                                        mutable_arrays[2], mutable_arrays[3], mutable_arrays[4], mutable_arrays[5],
                                        mutable_arrays[6], mutable_arrays[7], mutable_arrays[8], mutable_arrays[9], NULL,
                                        &r) == AIM_ERR_ARG && memcmp(&r, &zero, sizeof r) == 0,
                  "array %d with a non-finite entry (%d)", a, b);
        }
        mutable_arrays[a][0] = saved;
        const double *pointers[10];
        for (int i = 0; i < 10; ++i) pointers[i] = mutable_arrays[i];
        pointers[a] = NULL;
        CHECK(aim_state_check_scf(SCF_PAIRS, SCF_LARGE, SCF_SMALL, SCF_PROBES, pointers[0], pointers[1], pointers[2],
                                    pointers[3], pointers[4], pointers[5], pointers[6], pointers[7], pointers[8],
                                    pointers[9], NULL, &r) == AIM_ERR_ARG,
              "array %d null", a);
    }
    CHECK(scf_call(&w, &n, NULL, &r) == AIM_OK && r.rdm_match, "the arrays are restored");

    /* counts below 1, a null report, and sizes whose product does not fit in memory */
    const double *a = w.occupations, *b = n.occupations, *e = w.energies, *f = n.energies;
    const double *wl = &w.large[0][0][0], *nl = &n.large[0][0][0], *ws = &w.small[0][0][0], *ns = &n.small[0][0][0];
    const double *cl = &v.large[0][0], *cs = &v.small[0][0];
    CHECK(aim_state_check_scf(0, SCF_LARGE, SCF_SMALL, SCF_PROBES, a, b, e, f, wl, nl, ws, ns, cl, cs, NULL, &r) ==
              AIM_ERR_ARG, "no pairs");
    CHECK(aim_state_check_scf(SCF_PAIRS, 0, SCF_SMALL, SCF_PROBES, a, b, e, f, wl, nl, ws, ns, cl, cs, NULL, &r) ==
              AIM_ERR_ARG, "no large primitives");
    CHECK(aim_state_check_scf(SCF_PAIRS, SCF_LARGE, 0, SCF_PROBES, a, b, e, f, wl, nl, ws, ns, cl, cs, NULL, &r) ==
              AIM_ERR_ARG, "no small primitives");
    CHECK(aim_state_check_scf(SCF_PAIRS, SCF_LARGE, SCF_SMALL, 0, a, b, e, f, wl, nl, ws, ns, cl, cs, NULL, &r) ==
              AIM_ERR_ARG, "no probes");
    CHECK(aim_state_check_scf(-1, SCF_LARGE, SCF_SMALL, SCF_PROBES, a, b, e, f, wl, nl, ws, ns, cl, cs, NULL, &r) ==
              AIM_ERR_ARG, "a negative count");
    CHECK(aim_state_check_scf(SCF_PAIRS, SCF_LARGE, SCF_SMALL, SCF_PROBES, a, b, e, f, wl, nl, ws, ns, cl, cs, NULL,
                                NULL) == AIM_ERR_ARG, "no report");
    CHECK(aim_state_check_scf(INT32_MAX, INT32_MAX, SCF_SMALL, SCF_PROBES, a, b, e, f, wl, nl, ws, ns, cl, cs, NULL, &r) ==
              AIM_ERR_ARG, "a coefficient array larger than memory");
    CHECK(aim_state_check_scf(1, INT32_MAX, SCF_SMALL, INT32_MAX, a, b, e, f, wl, nl, ws, ns, cl, cs, NULL, &r) ==
              AIM_ERR_ARG, "an array of primitives at the probes larger than memory");

    /* each tolerance, if supplied, must be finite and positive */
    for (int field = 0; field < 7; ++field) {
        const double bad[4] = {0.0, -1e-12, NAN, INFINITY};
        for (int k = 0; k < 4; ++k) {
            aim_state_scf_tolerances t = SCF_PUBLISHED;
            double *fields[7] = {&t.occupation_atol, &t.occupation_rtol, &t.energy_atol, &t.energy_rtol,
                                 &t.rdm_relative_frobenius, &t.density_atol, &t.density_rtol};
            *fields[field] = bad[k];
            CHECK(scf_call(&w, &n, &t, &r) == AIM_ERR_ARG, "tolerance %d set to %g", field, bad[k]);
        }
    }

    /* huge entries: the norm must not overflow before the 1-RDM does. D = 1e200 on both sides matches; moved by 1e-6
       of itself it fails by 2e-6 (a norm built from plain sums of squares would be infinite and call it a match) */
    aim_state_scf_report big;
    CHECK(scf_tiny(1.0, 1.0, 0.0, 0.0, 1e100, 1e100, 1.0, NULL, &big) == AIM_OK && big.rdm_match &&
              big.large_relative_frobenius == 0.0 && big.density_match && big.density_max_scaled == 0.0,
          "equal 1-RDM elements of 1e200 match");
    CHECK(scf_tiny(1.0, 1.0, 0.0, 0.0, 1.000001e100, 1e100, 1.0, NULL, &big) == AIM_OK && !big.rdm_match &&
              fabs(big.large_relative_frobenius - 2e-6) < 1e-10 && !big.density_match,
          "1-RDM elements of 1e200 that differ by 2e-6 fail (%.6g)", big.large_relative_frobenius);

    /* elements that overflow: the report says infinity, never NaN, and no verdict is a match, even for equal sides;
       a zero occupation times an infinite element is NaN inside and must not reach the report */
    CHECK(scf_tiny(1.0, 1.0, 0.0, 0.0, 1e200, 1e200, 1.0, NULL, &big) == AIM_OK && !scf_report_has_nan(&big) &&
              isinf(big.large_max_abs) && isinf(big.large_relative_frobenius) && !big.rdm_match && !big.density_match,
          "an overflowing 1-RDM: infinite, not NaN");
    CHECK(scf_tiny(0.0, 0.0, 0.0, 0.0, 1e200, 1e200, 1.0, NULL, &big) == AIM_OK && !scf_report_has_nan(&big) &&
              !big.rdm_match && !big.density_match,
          "zero occupation times an overflowing element: no NaN");
    CHECK(scf_tiny(1e308, -1e308, 0.0, 0.0, 0.0, 0.0, 0.0, NULL, &big) == AIM_OK && !scf_report_has_nan(&big) &&
              isinf(big.occupation_max_abs) && !big.occupations_match,
          "an occupation difference that overflows: infinite, not NaN");
    return 0;
}

/* With no argument every case runs in turn; with the name of a case only that one runs, which is how CTest runs them. */
int main(int argc, char **argv)
{
    const char *only = argc > 1 ? argv[1] : NULL;
    int rc = 0, ran = 0;
#define CASE(label, call)                                                \
    do {                                                                 \
        if (rc == 0 && (only == NULL || strcmp(only, (label)) == 0)) {   \
            ++ran;                                                       \
            rc = (call);                                                 \
        }                                                                \
    } while (0)
    CASE("accessor", test_accessor());
    CASE("rdm", test_rdm());
    CASE("spectral", test_spectral());
    CASE("scf", test_scf());
    CASE("scf_gauge", test_scf_gauge());
    CASE("scf_ties", test_scf_ties());
    CASE("scf_input", test_scf_input());
#undef CASE
    CHECK(ran > 0, "no case named %s", only);
    if (rc == 0) printf("PASS: state checks (%s)\n", only ? only : "every case");
    return rc;
}
