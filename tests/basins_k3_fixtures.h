/*
 * basins_k3_fixtures.h - a small wavefunction for the basin bookkeeping tests of CONVENTIONS.md K3.
 *
 * shoulder proton  A closed-shell, two-electron state of He (Z = 2) and H (Z = 1), 1.5 bohr apart, one s Gaussian on each
 *                  centre (exponents 2.0 and 0.5), mixed 1 : 1. The density has a single maximum, on He. The proton
 *                  lies on the slope of that maximum: along the axis the density keeps falling from He through H, so H
 *                  has no attractor of its own and lies inside the He basin, which is multi-nuclear (He1+H2).
 *
 * shoulder pair  The shoulder proton and, 7 bohr from it on the axis, a second He (Z = 2) with its own pair of electrons:
 *                  three nuclei and two maxima, He1+H2 (multi-nuclear) and He3. For the selected-basins refinement.
 *
 * surface proton Three protons on the axis at z = -1.5, +1.5 and 0, and one s Gaussian (exponent 1.0) on each of the outer
 *                  two, mixed 1 : 1, two electrons. The density has a maximum on each outer proton; the middle proton
 *                  sits on the saddle between them, on the zero-flux surface of the two basins, which hold it
 *                  neither: it is reported, not assigned.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_TEST_BASINS_K3_FIXTURES_H
#define AIM_TEST_BASINS_K3_FIXTURES_H

#include "aim.h"

#include <math.h>
#include <stdint.h>

#ifndef M_PI
#  define M_PI 3.14159265358979323846
#endif

/* Writes the shoulder-proton state as a WFX file. Returns 1 on success. */
static inline int k3_write_shoulder_proton(const char *wfx_path)
{
    const double charges[2] = {2.0, 1.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.5};
    const int32_t centers[2] = {0, 1}, types[2] = {1, 1};
    const double alpha[2] = {2.0, 0.5};
    const double norm_a = pow(2.0 * alpha[0] / M_PI, 0.75), norm_b = pow(2.0 * alpha[1] / M_PI, 0.75);
    const double p = alpha[0] + alpha[1];
    const double overlap = pow(4.0 * alpha[0] * alpha[1] / (p * p), 0.75) *
                           exp(-alpha[0] * alpha[1] / p * 1.5 * 1.5);
    const double scale = sqrt(2.0 + 2.0 * overlap); /* unit norm of (g_A + g_B) */
    const double mo[2] = {norm_a / scale, norm_b / scale};
    const double occupation[1] = {2.0};
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_create_raw_prims(2, charges, xyz, 2, centers, types, NULL, alpha, 1, occupation, mo, NULL,
                                            1, NULL, NULL, &status);
    int ok = wfn && status == AIM_OK && aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK &&
             aim_wfn_write_wfx3(wfn, wfx_path) == AIM_OK;
    if (wfn) aim_wfn_destroy(wfn);
    return ok;
}

/* Writes the shoulder pair as a WFX file. Returns 1 on success. */
static inline int k3_write_shoulder_pair(const char *wfx_path)
{
    const double charges[3] = {2.0, 1.0, 2.0};
    const double xyz[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.5, 0.0, 0.0, 7.0};
    const int32_t centers[3] = {0, 1, 2}, types[3] = {1, 1, 1};
    const double alpha[3] = {2.0, 0.5, 2.0};
    double norm[3];
    for (int i = 0; i < 3; ++i) norm[i] = pow(2.0 * alpha[i] / M_PI, 0.75);
    const double p = alpha[0] + alpha[1];
    const double overlap = pow(4.0 * alpha[0] * alpha[1] / (p * p), 0.75) * exp(-alpha[0] * alpha[1] / p * 1.5 * 1.5);
    const double scale = sqrt(2.0 + 2.0 * overlap); /* unit norm of (g_A + g_B) */
    const double mo[6] = {norm[0] / scale, norm[1] / scale, 0.0, 0.0, 0.0, norm[2]};
    const double occupation[2] = {2.0, 2.0};
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_create_raw_prims(3, charges, xyz, 3, centers, types, NULL, alpha, 2, occupation, mo, NULL,
                                            1, NULL, NULL, &status);
    int ok = wfn && status == AIM_OK && aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK &&
             aim_wfn_write_wfx3(wfn, wfx_path) == AIM_OK;
    if (wfn) aim_wfn_destroy(wfn);
    return ok;
}

/* Writes the surface-proton state as a WFX file. Returns 1 on success. */
static inline int k3_write_surface_proton(const char *wfx_path)
{
    const double charges[3] = {1.0, 1.0, 1.0};
    const double xyz[9] = {0.0, 0.0, -1.5, 0.0, 0.0, 1.5, 0.0, 0.0, 0.0};
    const int32_t centers[2] = {0, 1}, types[2] = {1, 1};
    const double alpha[2] = {1.0, 1.0};
    const double norm = pow(2.0 * alpha[0] / M_PI, 0.75);
    const double overlap = exp(-alpha[0] * 0.5 * 3.0 * 3.0); /* two equal s Gaussians 3 bohr apart */
    const double scale = sqrt(2.0 + 2.0 * overlap);
    const double mo[2] = {norm / scale, norm / scale};
    const double occupation[1] = {2.0};
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_create_raw_prims(3, charges, xyz, 2, centers, types, NULL, alpha, 1, occupation, mo, NULL,
                                            1, NULL, NULL, &status);
    int ok = wfn && status == AIM_OK && aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK &&
             aim_wfn_write_wfx3(wfn, wfx_path) == AIM_OK;
    if (wfn) aim_wfn_destroy(wfn);
    return ok;
}

#endif
