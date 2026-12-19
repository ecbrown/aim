/*
 * basins_refusal_fixture.h - a small wavefunction for the refusal tests of CONVENTIONS.md K3.
 *
 * p shell  One centre (Z = 6), three p Gaussians (x, y, z; exponent 0.5) each doubly occupied: the density is
 *          proportional to r^2 exp(-r^2), a sphere of maxima around a nucleus without density. No maximum is
 *          isolated, so no basin contains exactly one attractor.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_TEST_BASINS_REFUSAL_FIXTURE_H
#define AIM_TEST_BASINS_REFUSAL_FIXTURE_H

#include "aim.h"

#include <math.h>
#include <stdint.h>

#ifndef M_PI
#  define M_PI 3.14159265358979323846
#endif

/* Writes the p shell as a WFX file. Returns 1 on success. */
static inline int k3_write_p_shell(const char *wfx_path)
{
    const double charge[1] = {6.0};
    const double xyz[3] = {0.0, 0.0, 0.0};
    const int32_t centers[3] = {0, 0, 0}, types[3] = {2, 3, 4};
    const double alpha[3] = {0.5, 0.5, 0.5};
    const double norm = pow(2.0 * alpha[0] / M_PI, 0.75) * sqrt(4.0 * alpha[0]);
    const double mo[9] = {norm, 0.0, 0.0, 0.0, norm, 0.0, 0.0, 0.0, norm};
    const double occupation[3] = {2.0, 2.0, 2.0};
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_create_raw_prims(1, charge, xyz, 3, centers, types, NULL, alpha, 3, occupation, mo, NULL,
                                            1, NULL, NULL, &status);
    int ok = wfn && status == AIM_OK && aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK &&
             aim_wfn_write_wfx3(wfn, wfx_path) == AIM_OK;
    if (wfn) aim_wfn_destroy(wfn);
    return ok;
}

/* Writes a closed-shell one-centre s state (Z = 2, exponent 1.5), which completes: one maximum, on the nucleus. */
static inline int k3_write_s_atom(const char *wfx_path)
{
    const double charge[1] = {2.0};
    const double xyz[3] = {0.0, 0.0, 0.0};
    const int32_t centers[1] = {0}, types[1] = {1};
    const double alpha[1] = {1.5};
    const double mo[1] = {pow(2.0 * alpha[0] / M_PI, 0.75)};
    const double occupation[1] = {2.0};
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_create_raw_prims(1, charge, xyz, 1, centers, types, NULL, alpha, 1, occupation, mo, NULL,
                                            1, NULL, NULL, &status);
    int ok = wfn && status == AIM_OK && aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK &&
             aim_wfn_write_wfx3(wfn, wfx_path) == AIM_OK;
    if (wfn) aim_wfn_destroy(wfn);
    return ok;
}

#endif
