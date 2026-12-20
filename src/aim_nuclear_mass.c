/*
 * aim_nuclear_mass.c -- explicit nuclide mass lookup
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/observables.h"

#include <math.h>
#include <string.h>

typedef struct aim_nm_ame_entry {
    int32_t atomic_number;
    int32_t mass_number;
    double atomic_mass_u;
    double atomic_mass_uncertainty_u;
    uint32_t flags;
} aim_nm_ame_entry;

#include "aim_nuclear_mass_ame2020.inc"

static const aim_nm_ame_entry *aim_nm_find_ame_entry(int32_t atomic_number, int32_t mass_number)
{
    size_t low = 0;
    size_t high = sizeof(aim_nm_ame_entries) / sizeof(aim_nm_ame_entries[0]);
    while (low < high) {
        size_t middle = low + (high - low) / 2;
        const aim_nm_ame_entry *entry = &aim_nm_ame_entries[middle];
        if (entry->atomic_number < atomic_number ||
            (entry->atomic_number == atomic_number && entry->mass_number < mass_number)) {
            low = middle + 1;
        } else {
            high = middle;
        }
    }
    if (low < sizeof(aim_nm_ame_entries) / sizeof(aim_nm_ame_entries[0]) &&
        aim_nm_ame_entries[low].atomic_number == atomic_number &&
        aim_nm_ame_entries[low].mass_number == mass_number) {
        return &aim_nm_ame_entries[low];
    }
    return NULL;
}

static int32_t aim_nm_codata_bare_mass(
    int32_t atomic_number, int32_t mass_number, double *mass_me_out, double *uncertainty_me_out)
{
    if (atomic_number == 1 && mass_number == 1) {
        *mass_me_out = AIM_M_PROTON_AU;
        *uncertainty_me_out = AIM_U_M_PROTON_AU;
    } else if (atomic_number == 1 && mass_number == 2) {
        *mass_me_out = AIM_M_DEUTERON_AU;
        *uncertainty_me_out = AIM_U_M_DEUTERON_AU;
    } else if (atomic_number == 1 && mass_number == 3) {
        *mass_me_out = AIM_M_TRITON_AU;
        *uncertainty_me_out = AIM_U_M_TRITON_AU;
    } else if (atomic_number == 2 && mass_number == 3) {
        *mass_me_out = AIM_M_HELION_AU;
        *uncertainty_me_out = AIM_U_M_HELION_AU;
    } else if (atomic_number == 2 && mass_number == 4) {
        *mass_me_out = AIM_M_ALPHA_AU;
        *uncertainty_me_out = AIM_U_M_ALPHA_AU;
    } else {
        return 0;
    }
    return 1;
}

int32_t aim_nuclear_mass_lookup(
    int32_t atomic_number, int32_t mass_number, aim_nuclear_mass_info *info_out)
{
    if (!info_out || atomic_number <= 0 || atomic_number > 118 || mass_number <= 0) return AIM_ERR_ARG;
    const aim_nm_ame_entry *entry = aim_nm_find_ame_entry(atomic_number, mass_number);
    if (!entry) return AIM_ERR_UNSUPPORTED;

    memset(info_out, 0, sizeof(*info_out));
    info_out->atomic_number = atomic_number;
    info_out->mass_number = mass_number;
    info_out->atomic_mass_u = entry->atomic_mass_u;
    info_out->atomic_mass_uncertainty_u = entry->atomic_mass_uncertainty_u;

    double codata_mass_me = 0.0;
    double codata_uncertainty_me = 0.0;
    if (aim_nm_codata_bare_mass(atomic_number, mass_number, &codata_mass_me, &codata_uncertainty_me)) {
        info_out->source = AIM_NUCLEAR_MASS_SOURCE_CODATA_2022_BARE;
        info_out->nuclear_mass_me = codata_mass_me;
        info_out->nuclear_mass_uncertainty_me = codata_uncertainty_me;
        return AIM_OK;
    }

    const double z = (double)atomic_number;
    const double electron_binding_ev = 14.4381 * pow(z, 2.39) + 1.55468e-6 * pow(z, 5.35);
    const double electron_binding_ha = electron_binding_ev / AIM_HARTREE_TO_EV;
    const double mass_ratio_uncertainty = AIM_U_ME_U / (AIM_ME_U * AIM_ME_U);
    const double atomic_mass_component_uncertainty = entry->atomic_mass_uncertainty_u * AIM_AMU_AU;
    const double mass_ratio_component_uncertainty = entry->atomic_mass_u * mass_ratio_uncertainty;

    info_out->source = AIM_NUCLEAR_MASS_SOURCE_AME2020_CONVERTED;
    info_out->flags = entry->flags | AIM_NUCLEAR_MASS_FLAG_ELECTRON_BINDING_APPROX;
    info_out->nuclear_mass_me = entry->atomic_mass_u * AIM_AMU_AU - z +
                                (2.0 * electron_binding_ha) / (AIM_C_AU * AIM_C_AU);
    info_out->nuclear_mass_uncertainty_me = hypot(atomic_mass_component_uncertainty,
                                                  mass_ratio_component_uncertainty);
    info_out->electron_binding_ha = electron_binding_ha;
    if (atomic_number <= 106) {
        info_out->electron_binding_model_rms_ha = 150.0 / AIM_HARTREE_TO_EV;
        info_out->nuclear_mass_systematic_rms_me =
            (2.0 * info_out->electron_binding_model_rms_ha) / (AIM_C_AU * AIM_C_AU);
    } else {
        info_out->electron_binding_model_rms_ha = NAN;
        info_out->nuclear_mass_systematic_rms_me = NAN;
        info_out->flags |= AIM_NUCLEAR_MASS_FLAG_ELECTRON_BINDING_MODEL_OUTSIDE_RANGE;
    }
    return AIM_OK;
}

const char *aim_nuclear_mass_source_name(uint32_t source)
{
    switch (source) {
        case AIM_NUCLEAR_MASS_SOURCE_CODATA_2022_BARE:
            return "CODATA-2022 bare nuclear mass";
        case AIM_NUCLEAR_MASS_SOURCE_AME2020_CONVERTED:
            return "AME2020 atomic mass with approximate electron-binding correction";
        default:
            return "unknown nuclear-mass source";
    }
}
