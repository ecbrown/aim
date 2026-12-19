/*
 * aim_test_spinor.h - the one-electron hydrogenic Dirac spinor as a 4c WFX file, for the tests that need a four-component
 * density with a known answer.
 *
 * A proton at (0, 0, z) and one Kramers pair of the kinetically balanced Gaussian spinor psi = (phi chi, (sigma.p / 2c) phi chi),
 * phi = (2a/pi)^(3/4) exp(-a r^2): the large component an s Gaussian, the small component the p functions x, y, z of the
 * same exponent. `occupied` is 1 for the first spinor of the pair (spin up) and 2 for the second (its time reverse).
 * The density at the nucleus is the analytic (2a/pi)^(3/2) (the small component vanishes there).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_TEST_SPINOR_H
#define AIM_TEST_SPINOR_H

#include "aim.h"

#include <math.h>
#include <stdio.h>

/* Returns 1 when the file was written. */
static inline int aim_test_write_hydrogenic_spinor(const char *path, double a, int occupied, double z)
{
    const double c = AIM_C_AU;
    const double n = pow(2.0 * a / 3.14159265358979323846, 0.75);
    const double s = a * n / c; /* the small-component amplitude of sigma.p / (2c) on exp(-a r^2) */
    FILE *f = fopen(path, "wb");
    if (!f) return 0;
    fprintf(f,
            "<Title>\nhydrogenic Dirac spinor\n</Title>\n<Keywords>\nGTO\n</Keywords>\n"
            "<Number of Nuclei>\n1\n</Number of Nuclei>\n<Number of Primitives>\n1\n</Number of Primitives>\n"
            "<Number of Occupied Molecular Orbitals>\n1\n</Number of Occupied Molecular Orbitals>\n"
            "<Model>\n4C-DHF\n</Model>\n<Net Charge>\n0\n</Net Charge>\n"
            "<Number of Electrons>\n1\n</Number of Electrons>\n"
            "<Nuclear Names>\nH1\n</Nuclear Names>\n<Atomic Numbers>\n1\n</Atomic Numbers>\n"
            "<Nuclear Charges>\n1\n</Nuclear Charges>\n"
            "<Nuclear Cartesian Coordinates>\n0 0 %.17g\n</Nuclear Cartesian Coordinates>\n"
            "<Primitive Centers>\n1\n</Primitive Centers>\n<Primitive Types>\n1\n</Primitive Types>\n"
            "<Primitive Exponents>\n%.17g\n</Primitive Exponents>\n"
            "<Molecular Orbital Occupation Numbers>\n1\n</Molecular Orbital Occupation Numbers>\n"
            "<Molecular Orbital Energies>\n0\n</Molecular Orbital Energies>\n"
            "<Molecular Orbital Spin Types>\nAlpha and Beta\n</Molecular Orbital Spin Types>\n"
            "<Molecular Orbital Primitive Coefficients>\n<MO Number>\n1\n</MO Number>\n%.17g\n"
            "</Molecular Orbital Primitive Coefficients>\n"
            "<PGA Extended WFX Version>\nPGA-WFX-2.0  test\n</PGA Extended WFX Version>\n"
            "<Relativistic 4c and X2C Spinor Blocks>\n<Relativistic Hamiltonian>\n4C-DC\n</Relativistic Hamiltonian>\n"
            "<Speed of Light au>\n%.17g\n</Speed of Light au>\n"
            "<Small Component Primitive Count>\n3\n</Small Component Primitive Count>\n"
            "<Small Component Primitive Centers>\n1 1 1\n</Small Component Primitive Centers>\n"
            "<Small Component Primitive Types>\n2 3 4\n</Small Component Primitive Types>\n"
            "<Small Component Primitive Exponents>\n%.17g %.17g %.17g\n</Small Component Primitive Exponents>\n"
            "<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
            "<Kramers Pair Spinor Count>\n1\n</Kramers Pair Spinor Count>\n<Quaternion Kramers Spinor Basis>\n",
            z, a, n, c, a, a, a);
    /* spinor 1 = (phi, 0) with small (i s z, i s (x + i y)): px beta i s, py beta -s, pz alpha i s;
     * spinor 2 = its time reverse (-beta*, alpha*) */
    fprintf(f,
            "<Spinor Number>\n1\n</Spinor Number>\n 1 1 -0.5 1.0 1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n%.17g 0 0 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 0 %.17g\n0 0 %.17g 0\n0 %.17g 0 0\n"
            "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n",
            n, s, -s, s);
    fprintf(f,
            "<Spinor Number>\n2\n</Spinor Number>\n 1 -1 -0.5 1.0 1\n"
            "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 0 %.17g 0\n</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n"
            "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n0 %.17g 0 0\n%.17g 0 0 0\n0 0 0 %.17g\n"
            "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n",
            n, s, s, -s);
    fprintf(f,
            "</Quaternion Kramers Spinor Basis>\n<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n"
            "1 CI_UNRELAXED 2\n<Real Part>\n%s\n</Real Part>\n<Imag Part>\n0 0 0 0\n</Imag Part>\n</KRDM Block>\n"
            "</Kramers State Specific Spinor 1-RDMs>\n</Relativistic 4c and X2C Spinor Blocks>\n<End of WFX File>\n",
            occupied == 1 ? "1 0 0 0" : "0 0 0 1");
    return fclose(f) == 0;
}

#endif
