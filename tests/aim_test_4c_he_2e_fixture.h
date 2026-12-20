/*
 * aim_test_4c_he_2e_fixture.h — Closed-shell two-electron Gaussian 4c reference state
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_TEST_4C_HE_2E_FIXTURE_H
#define AIM_TEST_4C_HE_2E_FIXTURE_H

#include <stddef.h>
#include <stdio.h>

/* Write the one-center, two-electron 4C-DCB fixture used by loader tests. The return
 * value is one on success and zero on truncation or formatting failure. */
static inline int aim_test_4c_he_2e_breit_wfx(char *buffer, size_t capacity)
{
    if (!buffer || capacity == 0u) return 0;
    const double alpha = 1.5, kL = 1.0 / 3.0, kS1 = 0.25, kS2 = 1.0 / 6.0;
    const double norm = 0.9480673409303200907;
    const int n = snprintf(buffer, capacity,
        "<Number of Nuclei>\n1\n</Number of Nuclei>\n"
        "<Number of Primitives>\n4\n</Number of Primitives>\n"
        "<Number of Electrons>\n2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n2.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 1 1 1\n</Primitive Centers>\n"
        "<Primitive Types>\n1 2 3 4\n</Primitive Types>\n"
        "<Primitive Exponents>\n%.16e %.16e %.16e %.16e\n</Primitive Exponents>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DCB 10.0\n</Relativistic Hamiltonian>\n"
        "<Small Component Primitive Count>\n4\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<Small Component Primitive Centers>\n1 1 1 1\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n1 2 3 4\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n%.16e %.16e %.16e %.16e\n</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n"
        "<Spinor Number>\n1\n</Spinor Number>\n"
        " 1 1 -0.5 1.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " %.16e 0.0 0.0 0.0  0.0 0.0 0.0 0.0  0.0 0.0 0.0 0.0  %.16e 0.0 0.0 0.0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 0.0 0.0 0.0  0.0 0.0 0.0 %.16e  0.0 0.0 %.16e 0.0  0.0 %.16e 0.0 0.0\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Spinor Number>\n2\n</Spinor Number>\n"
        " 1 -1 -0.5 1.0 -1\n"
        "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 0.0 %.16e 0.0  0.0 0.0 0.0 0.0  0.0 0.0 0.0 0.0  0.0 0.0 %.16e 0.0\n"
        "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        " 0.0 0.0 0.0 0.0  0.0 %.16e 0.0 0.0  %.16e 0.0 0.0 0.0  0.0 0.0 0.0 %.16e\n"
        "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
        "</Quaternion Kramers Spinor Basis>\n",
        alpha, alpha, alpha, alpha, alpha, alpha, alpha, alpha,
        norm, norm * kL, norm * kS2, -norm * kS2, norm * kS1,
        norm, norm * kL, norm * kS2, norm * kS2, -norm * kS1);
    return n >= 0 && (size_t)n < capacity;
}

#endif
