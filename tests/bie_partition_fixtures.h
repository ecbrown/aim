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

/* A one-electron C1 control with one non-nuclear maximum and four held protons. Two normalized s primitives at
 * z = +/- d form the occupied orbital; the other two positive centres carry zero-coefficient s primitives so they
 * remain nuclei in the Hamiltonian and state symmetry. With alpha = 0.25 and d = 0.6, 2 alpha d^2 < 1 makes the
 * two-Gaussian orbital strictly unimodal at the midpoint. The two off-axis nuclei make the nuclear frame C1. */
static inline aim_wfn *bp_create_single_nna_c1(int32_t *status_out)
{
    const double charges[4] = {1.0, 1.0, 1.0, 1.0};
    const double xyz[12] = {
         0.0, 0.0, -0.6,
         0.0, 0.0,  0.6,
         1.1, 0.2,  0.9,
        -0.4, 1.5, -0.8
    };
    const int32_t centers[4] = {0, 1, 2, 3}, types[4] = {1, 1, 1, 1};
    const double alpha = 0.25;
    const double exponent[4] = {alpha, alpha, alpha, alpha};
    const double overlap = exp(-2.0 * alpha * 0.6 * 0.6);
    const double norm = pow(2.0 * alpha / M_PI, 0.75);
    const double c = norm / sqrt(2.0 * (1.0 + overlap));
    const double occupation[1] = {1.0};
    const double mo[4] = {c, c, 0.0, 0.0};
    return aim_wfn_create_raw_prims(4, charges, xyz, 4, centers, types, NULL, exponent, 1, occupation, mo, NULL,
                                    1, NULL, NULL, status_out);
}

/* The exact one-electron determinant energy for bp_create_single_nna_c1: two normalized equal-exponent primitives
 * in a normalized symmetric MO, four unit point nuclei, and no electron-electron term. */
static inline double bp_single_nna_c1_reference_energy(void)
{
    const double xyz[12] = {
         0.0, 0.0, -0.6,
         0.0, 0.0,  0.6,
         1.1, 0.2,  0.9,
        -0.4, 1.5, -0.8
    };
    const double alpha = 0.25, d = 0.6, distance = 2.0 * d;
    const double overlap = exp(-0.5 * alpha * distance * distance);
    const double t_diag = 1.5 * alpha;
    const double t_off = overlap * (t_diag - 0.5 * alpha * alpha * distance * distance);
    const double kinetic = (t_diag + t_off) / (1.0 + overlap);
    const double coulomb_prefactor = 2.0 * sqrt(2.0 * alpha / M_PI);
    double potential = 0.0, nuclear_repulsion = 0.0;
    for (int32_t atom = 0; atom < 4; ++atom) {
        double r_a2 = 0.0, r_b2 = 0.0, r_mid2 = 0.0;
        for (int32_t q = 0; q < 3; ++q) {
            const double da = xyz[q] - xyz[3 * (size_t)atom + (size_t)q];
            const double db = xyz[3 + (size_t)q] - xyz[3 * (size_t)atom + (size_t)q];
            const double dm = xyz[3 * (size_t)atom + (size_t)q];
            r_a2 += da * da;
            r_b2 += db * db;
            r_mid2 += dm * dm;
        }
        const double t_a = 2.0 * alpha * r_a2, t_b = 2.0 * alpha * r_b2, t_mid = 2.0 * alpha * r_mid2;
        const double f_a = (t_a == 0.0) ? 1.0 : 0.5 * sqrt(M_PI / t_a) * erf(sqrt(t_a));
        const double f_b = (t_b == 0.0) ? 1.0 : 0.5 * sqrt(M_PI / t_b) * erf(sqrt(t_b));
        const double f_mid = (t_mid == 0.0) ? 1.0 : 0.5 * sqrt(M_PI / t_mid) * erf(sqrt(t_mid));
        potential -= coulomb_prefactor * (f_a + f_b + 2.0 * overlap * f_mid) / (2.0 + 2.0 * overlap);
        for (int32_t other = 0; other < atom; ++other) {
            double r2 = 0.0;
            for (int32_t q = 0; q < 3; ++q) {
                const double delta = xyz[3 * (size_t)atom + (size_t)q] - xyz[3 * (size_t)other + (size_t)q];
                r2 += delta * delta;
            }
            nuclear_repulsion += 1.0 / sqrt(r2);
        }
    }
    return kinetic + potential + nuclear_repulsion;
}

#endif
