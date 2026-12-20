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

int main(void)
{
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
    if (valid != 1 || !isfinite(ln_rho) || fabs(ln_rho - expected_ln_rho) > 2e-11 ||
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
