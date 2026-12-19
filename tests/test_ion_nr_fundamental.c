/* Finite-mass J=0 spectrum of the one-electron molecular ions.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
    /* Hijikata, Nakashima and Nakatsuji, JCP 130, 024102 (2009),
     * Table III. The positive interval uses the same J in both states. */
    const struct {
        const char *ion;
        double ground_ha;
        double fundamental_cm1;
    } reference[] = {
        {"H2+", -0.597139063079175, 2191.099519},
        {"HD+", -0.597897968608955, 1912.971405},
    };
    for (int32_t i = 0; i < 2; ++i) {
        double ground, fundamental;
        int32_t rc = aim_eto_joint_nr_fundamental(i, &ground, &fundamental);
        if (rc != AIM_OK) {
            fprintf(stderr, "%s: joint spectrum failed (%d)\n", reference[i].ion, (int)rc);
            return EXIT_FAILURE;
        }
        const double energy_error = ground - reference[i].ground_ha;
        const double interval_error = fundamental - reference[i].fundamental_cm1;
        printf("%s NR J=0: E0=%.15f Ha (error %+.3e Ha), nu01=%.9f cm^-1 (error %+.3e cm^-1)\n",
               reference[i].ion, ground, energy_error, fundamental, interval_error);
        if (!(fabs(energy_error) < 1e-10 && fabs(interval_error) < 2e-4))
            return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
