/*
 * test_logdensity_active_support.c - an inactive primitive group must not hide occupied Gaussian tails.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "bie_partition_fixtures.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Require the same scaled primitives, AO jets, log density and gradient, even
 * where the unscaled density or individual shifted Gaussians underflow. */
static int same_s_jet(const aim_wfn *wfn, const int32_t *group, const int32_t *lead,
                      int32_t n_group, const double x[3])
{
    double generic[60], special[60], a[4], b[4];
    if (wfn->nao > 12 || n_group > 12) return 0;
    const size_t n = 4u * (size_t)wfn->nao + (size_t)n_group;
    return aim_eval_logdensity(wfn, group, lead, n_group, NULL, NULL, x, generic, a, a + 1) == 1 &&
           aim_eval_logdensity_ext(wfn, group, lead, n_group, NULL, NULL, 1, 0, NULL,
                                   x, special, b, b + 1) == 1 &&
           memcmp(a, b, sizeof(a)) == 0 && memcmp(generic, special, n * sizeof(double)) == 0;
}

static int h4_s_jets(void)
{
    const char *path = "test_logdensity_active_support_h4.wfx";
    if (!bp_write_h4_tetra_nna(path)) return 0;
    int32_t fmt = 0, status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_load_file(path, &fmt, NULL, NULL, &status);
    remove(path);
    if (!wfn) return 0;
    int ok = status == AIM_OK && wfn->ao_term_off[wfn->nao] == 12;
    int32_t group[12], lead[12];
    for (int32_t i = 0; ok && i < 12; ++i) {
        group[i] = i; /* Each (centre, exponent) is distinct in the H4 fixture. */
        for (int q = 0; q < 3; ++q) ok = ok && wfn->terms[i].exp_xyz[q] == 0;
    }
    ok = ok && aim_logdensity_mark_active_groups(wfn, group, lead, 12) == AIM_OK;
    /* The cyclic permutations are proper tetrahedral rotations. */
    const double points[][3] = {{0.0, 0.0, 0.0}, {0.37, -0.29, 0.11}, {0.11, 0.37, -0.29},
                                {-0.29, 0.11, 0.37}, {13.8, -4.9, 1.3}, {120.0, 0.0, 0.0}};
    for (size_t i = 0; ok && i < sizeof(points) / sizeof(points[0]); ++i)
        ok = same_s_jet(wfn, group, lead, 12, points[i]);
    /* A borrowed synthetic view checks the imaginary contraction and signed
     * diffuse EDF scale independently of the physical H4 test input. */
    if (ok && wfn->nao == 12 && wfn->n_no == 1) {
        double imag[12] = {0.25, -0.125};
        aim_edf_term edf[2] = {{.alpha = 0.1, .coeff = 1.0}, {.alpha = 0.1, .coeff = -0.25}};
        aim_wfn view = *wfn;
        view.mo_C_im = imag;
        view.edf_terms = edf;
        view.n_edf = 2;
        ok = same_s_jet(&view, group, lead, 12, points[1]) && same_s_jet(&view, group, lead, 12, points[5]);
    } else {
        ok = 0;
    }
    aim_wfn_destroy(wfn);
    return ok;
}

int main(void)
{
    if (!h4_s_jets()) {
        fprintf(stderr, "FAIL: tetrahedral H4 all-s log-density jet parity\n");
        return 1;
    }
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = bp_create_single_nna_c1(&status);
    if (!wfn || status != AIM_OK) {
        if (wfn) aim_wfn_destroy(wfn);
        fprintf(stderr, "FAIL: create active-support tail fixture (%d)\n", (int)status);
        return 1;
    }

    const int32_t n_terms = wfn->ao_term_off[wfn->nao];
    int32_t *group = calloc((size_t)n_terms, sizeof(*group));
    int32_t *lead = calloc((size_t)n_terms, sizeof(*lead));
    if (!group || !lead) {
        free(group); free(lead); aim_wfn_destroy(wfn);
        fprintf(stderr, "FAIL: allocate group map\n");
        return 1;
    }
    int32_t n_group = 0;
    for (int32_t it = 0; it < n_terms; ++it) {
        const aim_prim_term *t = &wfn->terms[it];
        int32_t k = 0;
        for (; k < n_group; ++k) {
            const aim_prim_term *s = &wfn->terms[lead[k]];
            if (s->alpha == t->alpha && s->center[0] == t->center[0] &&
                s->center[1] == t->center[1] && s->center[2] == t->center[2]) break;
        }
        if (k == n_group) lead[n_group++] = it;
        group[it] = k;
    }
    status = aim_logdensity_mark_active_groups(wfn, group, lead, n_group);
    int32_t active_groups = 0;
    for (int32_t k = 0; k < n_group; ++k) active_groups += lead[k] >= 0;
    if (status != AIM_OK || active_groups != 2) {
        free(group); free(lead); aim_wfn_destroy(wfn);
        fprintf(stderr, "FAIL: exact occupied support leaves two of four primitive groups active\n");
        return 1;
    }

    const size_t n_scratch = 4u * (size_t)wfn->nao + (size_t)n_group;
    double *scratch = calloc(n_scratch, sizeof(*scratch));
    if (!scratch) {
        free(group); free(lead); aim_wfn_destroy(wfn);
        fprintf(stderr, "FAIL: allocate log-density scratch\n");
        return 1;
    }
    const double x[3] = {120.0, 0.0, 0.0};
    double ln_rho = NAN, grad[3] = {NAN, NAN, NAN};
    const int32_t valid = aim_eval_logdensity(wfn, group, lead, n_group, NULL, NULL, x, scratch, &ln_rho, grad);
    const double alpha = 0.25, d = 0.6;
    const double overlap = exp(-2.0 * alpha * d * d);
    const double norm = pow(2.0 * alpha / M_PI, 0.75);
    const double c = norm / sqrt(2.0 * (1.0 + overlap));
    const double expected_ln_rho = log(4.0 * c * c) - 2.0 * alpha * (120.0 * 120.0 + d * d);
    if (valid != 1 || !same_s_jet(wfn, group, lead, n_group, x) ||
        !isfinite(ln_rho) || fabs(ln_rho - expected_ln_rho) > 2e-11 ||
        fabs(grad[0] + 120.0) > 2e-12 || fabs(grad[1]) > 2e-12 || fabs(grad[2]) > 2e-12) {
        fprintf(stderr, "FAIL: active tail log-density mismatch: valid=%d log=%.17g expected=%.17g "
                        "grad=(%.17g,%.17g,%.17g)\n",
                (int)valid, ln_rho, expected_ln_rho, grad[0], grad[1], grad[2]);
        free(scratch); free(group); free(lead); aim_wfn_destroy(wfn);
        return 1;
    }

    free(scratch); free(group); free(lead); aim_wfn_destroy(wfn);
    return 0;
}
