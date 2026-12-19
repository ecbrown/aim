/*
 * basins_k3_fixtures.h - a small wavefunction for the basin bookkeeping tests of CONVENTIONS.md K3.
 *
 * shoulder proton  A closed-shell, two-electron state of He (Z = 2) and H (Z = 1), 1.5 bohr apart, one s Gaussian on each
 *                  centre (exponents 2.0 and 0.5), mixed 1 : 1. The density has a single maximum, on He. The proton
 *                  lies on the slope of that maximum: along the axis the density keeps falling from He through H, so H
 *                  has no attractor of its own and lies inside the He basin, which is multi-nuclear (He1+H2).
 *
 * shoulder proton, four-component  The same state as a Dirac-Coulomb state: closed-shell Kramers pair of spinors, the large
 *                  component the 1 : 1 mixture of the two Gaussians, the small component the large one scaled by 1e-3 and
 *                  rotated by i, c = 137.036. For the four-component rows and the four-component project paths.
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
#include <stdio.h>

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

/* Writes the four-component shoulder-proton state as a WFX file. Returns 1 on success. */
static inline int k3_write_shoulder_proton_4c(const char *wfx_path)
{
    const double alpha_a = 2.0, alpha_b = 0.5, r = 1.5, eps = 1e-3;
    const double norm_a = pow(2.0 * alpha_a / M_PI, 0.75), norm_b = pow(2.0 * alpha_b / M_PI, 0.75);
    const double p = alpha_a + alpha_b;
    const double overlap = pow(4.0 * alpha_a * alpha_b / (p * p), 0.75) * exp(-alpha_a * alpha_b / p * r * r);
    const double scale = sqrt(2.0 + 2.0 * overlap); /* unit norm of (g_A + g_B) */
    const double ca = norm_a / scale, cb = norm_b / scale;
    FILE *fp = fopen(wfx_path, "wb");
    if (!fp) return 0;
    fprintf(fp,
        "<Title>\n Shoulder proton, four-component\n</Title>\n<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n2\n</Number of Nuclei>\n<Number of Primitives>\n2\n</Number of Primitives>\n"
        "<Number of Occupied Molecular Orbitals>\n2\n</Number of Occupied Molecular Orbitals>\n"
        "<Model>\n4C-DHF\n</Model>\n<Net Charge>\n1\n</Net Charge>\n<Number of Electrons>\n2\n</Number of Electrons>\n"
        "<Nuclear Names>\n He1 H2\n</Nuclear Names>\n<Atomic Numbers>\n2 1\n</Atomic Numbers>\n"
        "<Nuclear Charges>\n2 1\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n0 0 0\n0 0 1.5\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 2\n</Primitive Centers>\n<Primitive Types>\n1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n2 0.5\n</Primitive Exponents>\n"
        "<Molecular Orbital Occupation Numbers>\n1 1\n</Molecular Orbital Occupation Numbers>\n"
        "<Molecular Orbital Energies>\n0 0\n</Molecular Orbital Energies>\n"
        "<Molecular Orbital Spin Types>\nAlpha\nBeta\n</Molecular Orbital Spin Types>\n"
        "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n1\n</MO Number>\n%.17g %.17g\n"
        "<MO Number>\n2\n</MO Number>\n%.17g %.17g\n</Molecular Orbital Primitive Coefficients>\n"
        "<PGA Extended WFX Version>\nPGA-WFX-2.0  test\n</PGA Extended WFX Version>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n<Relativistic Hamiltonian>\n4C-DC\n</Relativistic Hamiltonian>\n"
        "<Speed of Light au>\n%.17g\n</Speed of Light au>\n"
        "<Small Component Primitive Count>\n2\n</Small Component Primitive Count>\n"
        "<Small Component Primitive Centers>\n1 2\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n1 1\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n2 0.5\n</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n<Kramers Pair Spinor Count>\n1\n</Kramers Pair Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n1\n</Spinor Number>\n 1 1 -0.5 1.0 1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g 0 0 0\n%.17g 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 %.17g 0 0\n0 %.17g 0 0\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n2\n</Spinor Number>\n 1 -1 -0.5 1.0 1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 %.17g 0\n0 0 %.17g 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 %.17g\n0 0 0 %.17g\n</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n"
        "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED 2\n<Real Part>\n1 0 0 1\n</Real Part>\n"
        "<Imag Part>\n0 0 0 0\n</Imag Part>\n</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n<End of WFX File>\n",
        ca, cb, ca, cb, AIM_C_AU, ca, cb, eps * ca, eps * cb, ca, cb, -eps * ca, -eps * cb);
    return !ferror(fp) && fclose(fp) == 0;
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

/* Writes two bare protons (no electron) as a WFX file: no basin exists, and the nuclear repulsion stays on the nuclei.
 * Returns 1 on success. */
static inline int k3_write_bare_protons(const char *wfx_path)
{
    const double charges[2] = {1.0, 1.0};
    const double xyz[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const int32_t centers[2] = {0, 1}, types[2] = {1, 1};
    const double alpha[2] = {1.1, 1.1};
    const double mo[2] = {0.0, 0.0};
    const double occupation[1] = {0.0};
    int32_t status = AIM_ERR_ARG;
    aim_wfn *wfn = aim_wfn_create_raw_prims(2, charges, xyz, 2, centers, types, NULL, alpha, 1, occupation, mo, NULL,
                                            1, NULL, NULL, &status);
    int ok = wfn && status == AIM_OK && aim_wfn_write_wfx3(wfn, wfx_path) == AIM_OK;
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
