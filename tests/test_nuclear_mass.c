/*
 * test_nuclear_mass.c -- explicit CODATA and AME2020 nuclear mass lookup
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int expect(int condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "FAIL: %s\n", message);
        return 0;
    }
    return 1;
}

static int close_relative(double actual, double expected, double tolerance)
{
    const double scale = fmax(1.0, fabs(expected));
    return isfinite(actual) && fabs(actual - expected) <= tolerance * scale;
}

int main(void)
{
    aim_nuclear_mass_info mass;
    if (!expect(aim_nuclear_mass_lookup(1, 1, &mass) == AIM_OK &&
                mass.source == AIM_NUCLEAR_MASS_SOURCE_CODATA_2022_BARE &&
                mass.nuclear_mass_me == AIM_M_PROTON_AU &&
                mass.nuclear_mass_uncertainty_me == AIM_U_M_PROTON_AU,
                "1H returns the exact CODATA 2022 bare proton mass and uncertainty")) return 1;
    if (!expect(aim_nuclear_mass_lookup(1, 2, &mass) == AIM_OK &&
                mass.source == AIM_NUCLEAR_MASS_SOURCE_CODATA_2022_BARE &&
                mass.nuclear_mass_me == AIM_M_DEUTERON_AU &&
                mass.nuclear_mass_uncertainty_me == AIM_U_M_DEUTERON_AU,
                "2H returns the exact CODATA 2022 bare deuteron mass and uncertainty")) return 1;
    if (!expect(aim_nuclear_mass_lookup(1, 3, &mass) == AIM_OK &&
                mass.nuclear_mass_me == AIM_M_TRITON_AU &&
                mass.nuclear_mass_uncertainty_me == AIM_U_M_TRITON_AU,
                "3H returns the exact CODATA 2022 bare triton mass and uncertainty")) return 1;
    if (!expect(aim_nuclear_mass_lookup(2, 3, &mass) == AIM_OK &&
                mass.nuclear_mass_me == AIM_M_HELION_AU &&
                mass.nuclear_mass_uncertainty_me == AIM_U_M_HELION_AU,
                "3He returns the exact CODATA 2022 bare helion mass and uncertainty")) return 1;
    if (!expect(aim_nuclear_mass_lookup(2, 4, &mass) == AIM_OK &&
                mass.nuclear_mass_me == AIM_M_ALPHA_AU &&
                mass.nuclear_mass_uncertainty_me == AIM_U_M_ALPHA_AU,
                "4He returns the exact CODATA 2022 bare alpha mass and uncertainty")) return 1;

    if (!expect(aim_nuclear_mass_lookup(6, 12, &mass) == AIM_OK &&
                mass.source == AIM_NUCLEAR_MASS_SOURCE_AME2020_CONVERTED &&
                mass.atomic_mass_u == 12.0 && mass.atomic_mass_uncertainty_u == 0.0 &&
                (mass.flags & AIM_NUCLEAR_MASS_FLAG_ELECTRON_BINDING_APPROX) != 0u,
                "12C preserves the AME2020 atomic mass and names the modeled correction")) return 1;
    const double be_c12_ev = 14.4381 * pow(6.0, 2.39) + 1.55468e-6 * pow(6.0, 5.35);
    const double expected_c12_me = 12.0 * AIM_AMU_AU - 6.0 +
                                   (be_c12_ev / AIM_HARTREE_TO_EV) /
                                       (AIM_C_AU * AIM_C_AU);
    if (!expect(close_relative(mass.nuclear_mass_me, expected_c12_me, 2e-15) &&
                close_relative(mass.electron_binding_model_rms_ha,
                               150.0 / AIM_HARTREE_TO_EV, 2e-15),
                "12C conversion applies the published binding formula and separate 150 eV RMS diagnostic")) return 1;
    if (!expect(close_relative(mass.nuclear_mass_systematic_rms_me,
                               (150.0 / AIM_HARTREE_TO_EV) / (AIM_C_AU * AIM_C_AU), 2e-15),
                "12C binding-model RMS converts to electron masses with one c-squared factor")) return 1;

    if (!expect(aim_nuclear_mass_lookup(92, 238, &mass) == AIM_OK &&
                mass.atomic_mass_u == 238.050786936 && mass.atomic_mass_uncertainty_u == 0.000001601 &&
                mass.source == AIM_NUCLEAR_MASS_SOURCE_AME2020_CONVERTED &&
                (mass.flags & AIM_NUCLEAR_MASS_FLAG_AME_ESTIMATED) == 0u &&
                isfinite(mass.nuclear_mass_uncertainty_me) && mass.nuclear_mass_uncertainty_me > 0.0,
                "238U retains the selected AME2020 value and standard uncertainty")) return 1;
    const double be_u_ev = 14.4381 * pow(92.0, 2.39) + 1.55468e-6 * pow(92.0, 5.35);
    const double expected_u_me = 238.050786936 * AIM_AMU_AU - 92.0 +
                                 (be_u_ev / AIM_HARTREE_TO_EV) / (AIM_C_AU * AIM_C_AU);
    if (!expect(close_relative(mass.nuclear_mass_me, expected_u_me, 2e-15),
                "238U nuclear mass follows the AME atomic-to-nuclear conversion")) return 1;

    if (!expect(aim_nuclear_mass_lookup(3, 3, &mass) == AIM_OK &&
                mass.atomic_mass_u == 3.030775 && mass.atomic_mass_uncertainty_u == 0.002147 &&
                (mass.flags & AIM_NUCLEAR_MASS_FLAG_AME_ESTIMATED) != 0u,
                "3Li preserves AME's estimated-value marker and uncertainty")) return 1;
    if (!expect(aim_nuclear_mass_lookup(118, 295, &mass) == AIM_OK &&
                (mass.flags & AIM_NUCLEAR_MASS_FLAG_AME_ESTIMATED) != 0u &&
                (mass.flags & AIM_NUCLEAR_MASS_FLAG_ELECTRON_BINDING_MODEL_OUTSIDE_RANGE) != 0u &&
                isnan(mass.electron_binding_model_rms_ha) && isnan(mass.nuclear_mass_systematic_rms_me),
                "295Og marks AME estimate and binding-model extrapolation without inventing an RMS")) return 1;

    if (!expect(aim_nuclear_mass_lookup(1, 0, &mass) == AIM_ERR_ARG &&
                aim_nuclear_mass_lookup(1, 999, &mass) == AIM_ERR_UNSUPPORTED &&
                aim_nuclear_mass_lookup(119, 1, &mass) == AIM_ERR_ARG &&
                aim_nuclear_mass_lookup(1, 1, NULL) == AIM_ERR_ARG,
                "explicit invalid and unavailable isotope requests are refused")) return 1;
    if (!expect(strcmp(aim_nuclear_mass_source_name(AIM_NUCLEAR_MASS_SOURCE_CODATA_2022_BARE),
                       "CODATA-2022 bare nuclear mass") == 0 &&
                strcmp(aim_nuclear_mass_source_name(AIM_NUCLEAR_MASS_SOURCE_AME2020_CONVERTED),
                       "AME2020 atomic mass with approximate electron-binding correction") == 0,
                "source names are available for result provenance")) return 1;
    return 0;
}
