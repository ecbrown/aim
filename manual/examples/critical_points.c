/*
 * Copyright (C) 2026 Eric C. Brown
 */

#include "aim.h"

#include <inttypes.h>
#include <stdio.h>

#ifndef AIM_MANUAL_EXAMPLE_THREAD_COUNT
#define AIM_MANUAL_EXAMPLE_THREAD_COUNT 0
#endif

int main(void)
{
    const double nuclear_charge[] = {1.0};
    const double center[] = {0.0, 0.0, 0.0};
    const int32_t shell_center[] = {0};
    const int32_t angular_momentum[] = {0};
    const int32_t primitives_per_shell[] = {1};
    const double exponent[] = {1.0};
    const double contraction[] = {1.0};
    const double occupation[] = {1.0};
    const double orbital_coefficient[] = {1.0};

    aim_ctx *context = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_MANUAL_EXAMPLE_THREAD_COUNT);
    if (context == NULL) {
        fprintf(stderr, "Could not create a AIM context.\n");
        return 1;
    }
    aim_wfn *wavefunction = aim_wfn_create_gto(
        1, nuclear_charge, center, 1, shell_center, angular_momentum,
        primitives_per_shell, exponent, contraction, 0, 1, 1, occupation,
        orbital_coefficient);
    if (wavefunction == NULL) {
        fprintf(stderr, "Could not construct the one-electron Gaussian state.\n");
        aim_ctx_destroy(context);
        return 1;
    }

    aim_cp points[8];
    aim_cp_search_report report = {0};
    const int32_t status = aim_search_critical_points(
        context, wavefunction, NULL, 8, points, &report);
    printf("status=%" PRId32 " flags=0x%" PRIx32 " found=%" PRId32
           " written=%" PRId32 " euler=%" PRId32 "\n", status,
           (uint32_t)report.status_flags, report.n_found, report.n_written,
           report.euler);

    const int has_results = status == AIM_OK || status == AIM_ERR_RANGE ||
                            status == AIM_ERR_CONVERGE;
    if (has_results &&
        !(report.status_flags & AIM_CPS_SOURCE_FAILED)) {
        for (int32_t i = 0; i < report.n_written; ++i) {
            const aim_cp *point = &points[i];
            printf("type=%" PRId32 " xyz=(%.8f, %.8f, %.8f) rho=%.8g"
                   " local_test_passed=%" PRId32 "\n", point->type,
                   point->xyz[0], point->xyz[1], point->xyz[2], point->rho,
                   point->local_test_passed);
        }
    }

    const int passed = status == AIM_OK && report.status_flags == 0 &&
                       report.n_written == 1 && report.euler == 1 &&
                       points[0].type == AIM_CP_ATTRACTOR &&
                       points[0].local_test_passed == 1;
    aim_wfn_destroy(wavefunction);
    aim_ctx_destroy(context);
    return passed ? 0 : 1;
}
