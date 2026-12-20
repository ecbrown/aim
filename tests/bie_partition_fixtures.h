/*
 * bie_partition_fixtures.h - a small wavefunction for the tests of the partition of the basin energies.
 *
 * helium and hydride  Two closed-shell atoms 7 bohr apart on the axis, one s Gaussian each: He (Z = 2, exponent 2.0, two
 *                     electrons) and an H- like atom (Z = 1, exponent 0.5, two electrons). Two maxima, no held nucleus.
 *                     Every term of the energy has a closed form here (CONVENTIONS.md, partitions of the BIE): the kinetic
 *                     energies 3 alpha per pair, the attraction of an electron pair to its own nucleus, the repulsion of the
 *                     pair with itself and the exchange of the pair, and the interaction of the two atoms at 7 bohr, where
 *                     the overlap of the Gaussians is 1e-9.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_TEST_BIE_PARTITION_FIXTURES_H
#define AIM_TEST_BIE_PARTITION_FIXTURES_H

#include "aim.h"

#include <math.h>
#include <stdint.h>

#ifndef M_PI
#  define M_PI 3.14159265358979323846
#endif

/* Writes the helium and hydride state as a WFX file. Returns 1 on success. */
static inline int bp_write_he_hydride(const char *wfx_path)
{
    const double charges[2] = {2.0, 1.0};
    const double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 7.0};
    const int32_t centers[2] = {0, 1}, types[2] = {1, 1};
    const double alpha[2] = {2.0, 0.5};
    const double n_he = pow(2.0 * alpha[0] / M_PI, 0.75), n_h = pow(2.0 * alpha[1] / M_PI, 0.75);
    const double mo[4] = {n_he, 0.0, 0.0, n_h}; /* one orbital per atom */
    const double occupation[2] = {2.0, 2.0};
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_create_raw_prims(2, charges, xyz, 2, centers, types, NULL, alpha, 2, occupation, mo, NULL,
                                            1, NULL, NULL, &status);
    int ok = wfn && status == AIM_OK && aim_wfn_set_rhf_exchange_cumulant(wfn) == AIM_OK &&
             aim_wfn_write_wfx3(wfn, wfx_path) == AIM_OK;
    if (wfn) aim_wfn_destroy(wfn);
    return ok;
}

/* The ChronusQ CORE guess for tetrahedral H4^3+ in STO-3G: one occupied real orbital, four nuclear maxima, and a
 * central non-nuclear attractor. The primitive coefficients are copied from the exported state. */
static inline int bp_write_h4_tetra_nna(const char *wfx_path)
{
    const double z = 0.70710678118654752440;
    const double charges[4] = {1.0, 1.0, 1.0, 1.0};
    const double xyz[12] = { z,  z,  z,  z, -z, -z, -z,  z, -z, -z, -z,  z};
    const int32_t centers[12] = {0,0,0,1,1,1,2,2,2,3,3,3};
    const int32_t types[12] = {1,1,1,1,1,1,1,1,1,1,1,1};
    const double alpha[12] = {
        3.42525091, 0.62391373, 0.16885540,
        3.42525091, 0.62391373, 0.16885540,
        3.42525091, 0.62391373, 0.16885540,
        3.42525091, 0.62391373, 0.16885540
    };
    const double mo[12] = {
        -0.08959822404783653, -0.086655499756281743, -0.027006733749847643,
        -0.089598224047835753, -0.086655499756280993, -0.027006733749847408,
        -0.089598224047836614, -0.086655499756281826, -0.027006733749847668,
        -0.089598224047836433, -0.086655499756281645, -0.027006733749847613
    };
    const double occupation[1] = {1.0};
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_create_raw_prims(4, charges, xyz, 12, centers, types, NULL, alpha, 1,
                                             occupation, mo, NULL, 1, NULL, NULL, &status);
    const int ok = wfn && status == AIM_OK && aim_wfn_write_wfx3(wfn, wfx_path) == AIM_OK;
    if (wfn) aim_wfn_destroy(wfn);
    return ok;
}

#endif
