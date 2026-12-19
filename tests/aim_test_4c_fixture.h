/*
 * aim_test_4c_fixture.h -- a four-component state with a known point group, written as an AIM-WFX-3.0 file
 *
 * Three atoms in the C2v arrangement of water (O at (0, 0, 0.22), H at (+-1.43, 0, -0.89) bohr) with an s Gaussian on each in
 * the large component and the kinetically balanced small component built from its gradient,
 *
 *     psi_1 = ( phi |alpha> ;  (-i / 2c) (sigma . grad phi) |alpha> ),    phi = sum_a c_a g_a   (real, totally symmetric),
 *     psi_2 = T psi_1 = (-psi_beta^*, psi_alpha^*)                        (the Kramers partner),
 *
 * with the small component on the p primitives (x, y, z) of each atom. That is an exact Dirac spinor, so it transforms under
 * the double group of C2v exactly: C2(z) turns psi_1 into a phase times itself, a mirror turns it into psi_2 (the spin
 * flips, and the small component is odd under the parity that a mirror contains). A closed shell (both spinors occupied,
 * D = diag(1, 1)) is invariant under all four operations; the spin-polarized state (psi_1 alone, D = diag(1, 0)) only
 * under {E, C2(z)}, which a certificate that ignored the spin, or the parity of the small component, would not find.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_TEST_4C_FIXTURE_H
#define AIM_TEST_4C_FIXTURE_H

#include "aim.h"

#include <math.h>
#include <stdio.h>

/* open_shell: 0 closed shell (two electrons), 1 the spinor psi_1 alone (one electron). rot: nullable row-major rotation applied to
 * the nuclear positions only (the spinors are written in terms of the primitives, which follow the nuclei; the spin frame stays
 * the laboratory's, which a closed shell does not see and the spin-polarized spinor does). Returns 0 on success. */
static inline int aim_test_write_spinors_c2v(const char *path, int open_shell, const double *rot, int two_comp)
{
    const double pi = 3.14159265358979323846, clight = AIM_C_AU;
    const double X0[3][3] = {{0.0, 0.0, 0.22}, {1.43, 0.0, -0.89}, {-1.43, 0.0, -0.89}};
    double X[3][3];
    for (int a = 0; a < 3; ++a)
        for (int i = 0; i < 3; ++i)
            X[a][i] = rot ? rot[3 * i] * X0[a][0] + rot[3 * i + 1] * X0[a][1] + rot[3 * i + 2] * X0[a][2] : X0[a][i];
    const double alpha[3] = {6.0, 1.6, 1.6};
    double coef[3] = {0.8, 0.35, 0.35};
    double nrm[3];
    for (int a = 0; a < 3; ++a) nrm[a] = pow(2.0 * alpha[a] / pi, 0.75);
    /* <phi|phi> + <S|S> = sum c_a c_b (S_ab + T_ab / (2 c^2)) for normalized s Gaussians (<S|S> = <sigma.grad phi|...>/4c^2) */
    double norm = 0.0;
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            const double d2 = (X[a][0] - X[b][0]) * (X[a][0] - X[b][0]) + (X[a][1] - X[b][1]) * (X[a][1] - X[b][1]) +
                              (X[a][2] - X[b][2]) * (X[a][2] - X[b][2]);
            const double mu = alpha[a] * alpha[b] / (alpha[a] + alpha[b]);
            const double s = pow(2.0 * sqrt(alpha[a] * alpha[b]) / (alpha[a] + alpha[b]), 1.5) * exp(-mu * d2);
            const double t = mu * (3.0 - 2.0 * mu * d2) * s;
            norm += coef[a] * coef[b] * (s + (two_comp ? 0.0 : t / (2.0 * clight * clight)));
        }
    }
    for (int a = 0; a < 3; ++a) coef[a] /= sqrt(norm);

    FILE *fp = fopen(path, "w");
    if (!fp) return 1;
    fprintf(fp,
        "<Title>\n C2v Kramers pair (spin-%s) for the symmetry tests\n</Title>\n"
        "<Keywords>\n GTO\n</Keywords>\n"
        "<Number of Nuclei>\n 3\n</Number of Nuclei>\n"
        "<Number of Primitives>\n 3\n</Number of Primitives>\n"
        "<Number of Electrons>\n %d\n</Number of Electrons>\n"
        "<Net Charge>\n %.1f\n</Net Charge>\n"
        "<Nuclear Names>\n O1 H2 H3\n</Nuclear Names>\n"
        "<Atomic Numbers>\n 8 1 1\n</Atomic Numbers>\n"
        "<Nuclear Charges>\n 8.0 1.0 1.0\n</Nuclear Charges>\n"
        "<Nuclear Cartesian Coordinates>\n %.15f %.15f %.15f\n %.15f %.15f %.15f\n %.15f %.15f %.15f\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n 1 2 3\n</Primitive Centers>\n"
        "<Primitive Types>\n 1 1 1\n</Primitive Types>\n"
        "<Primitive Exponents>\n %.15f %.15f %.15f\n</Primitive Exponents>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n %s\n</Relativistic Hamiltonian>\n"
        "<Speed of Light au>\n %.9f\n</Speed of Light au>\n"
        "<Nuclear Charge Distribution>\n GAUSSIAN\n</Nuclear Charge Distribution>\n"
        "<Nuclear Gaussian Exponents>\n 1.0E+09 3.0E+09 3.0E+09\n</Nuclear Gaussian Exponents>\n"
        "<Kramers Symmetry Mode>\n KR\n</Kramers Symmetry Mode>\n",
        open_shell ? "polarized" : "closed", open_shell ? 1 : 2, open_shell ? 9.0 : 8.0,
        X[0][0], X[0][1], X[0][2], X[1][0], X[1][1], X[1][2], X[2][0], X[2][1], X[2][2],
        alpha[0], alpha[1], alpha[2], two_comp ? "X2C" : "4C-DC", clight);
    if (two_comp) {
        fprintf(fp, "<Small Component Primitive Count>\n 0\n</Small Component Primitive Count>\n");
    } else {
        fprintf(fp,
            "<Small Component Primitive Count>\n 9\n</Small Component Primitive Count>\n"
            "<Small Component Primitive Centers>\n 1 1 1 2 2 2 3 3 3\n</Small Component Primitive Centers>\n"
            "<Small Component Primitive Types>\n 2 3 4 2 3 4 2 3 4\n</Small Component Primitive Types>\n"
            "<Small Component Primitive Exponents>\n %.15f %.15f %.15f %.15f %.15f %.15f %.15f %.15f %.15f\n</Small Component Primitive Exponents>\n",
            alpha[0], alpha[0], alpha[0], alpha[1], alpha[1], alpha[1], alpha[2], alpha[2], alpha[2]);
    }
    fprintf(fp, "<Kramers Spinor Count>\n 2\n</Kramers Spinor Count>\n<Kramers Pair Spinor Count>\n 1\n</Kramers Pair Spinor Count>\n");

    /* F_a = alpha_a c_a N_a / c: the small component of the s Gaussian g_a = N_a exp(-alpha r^2) is
     * (-i / 2c) sigma . grad g_a = (i alpha_a N_a / c) (z |alpha> + (x + i y) |beta>) exp(-alpha r^2) per unit c_a */
    double F[3];
    for (int a = 0; a < 3; ++a) F[a] = alpha[a] * coef[a] * nrm[a] / clight;

    fprintf(fp, "<Quaternion Kramers Spinor Basis>\n<Spinor Number>\n 1\n</Spinor Number>\n"
                "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
    for (int a = 0; a < 3; ++a) fprintf(fp, " %.15E 0.0 0.0 0.0\n", coef[a] * nrm[a]);
    fprintf(fp, "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
    if (!two_comp) {
        fprintf(fp, "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
        for (int a = 0; a < 3; ++a) {
            fprintf(fp, " 0.0 0.0 0.0 %.15E\n", F[a]);    /* p_x: beta, i F */
            fprintf(fp, " 0.0 0.0 %.15E 0.0\n", -F[a]);   /* p_y: beta, i (i F) = -F */
            fprintf(fp, " 0.0 %.15E 0.0 0.0\n", F[a]);    /* p_z: alpha, i F */
        }
        fprintf(fp, "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
    }
    fprintf(fp, "<Spinor Number>\n 2\n</Spinor Number>\n<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
    for (int a = 0; a < 3; ++a) fprintf(fp, " 0.0 0.0 %.15E 0.0\n", coef[a] * nrm[a]);
    fprintf(fp, "</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
    if (!two_comp) {
        fprintf(fp, "<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
        for (int a = 0; a < 3; ++a) {
            fprintf(fp, " 0.0 %.15E 0.0 0.0\n", F[a]);    /* p_x: alpha' = -beta^* = i F */
            fprintf(fp, " %.15E 0.0 0.0 0.0\n", F[a]);    /* p_y: alpha' = -beta^* = F */
            fprintf(fp, " 0.0 0.0 0.0 %.15E\n", -F[a]);   /* p_z: beta' = alpha^* = -i F */
        }
        fprintf(fp, "</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
    }
    fprintf(fp, "</Quaternion Kramers Spinor Basis>\n");
    fprintf(fp, "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED 2\n<Real Part>\n 1.0 0.0 0.0 %.1f\n</Real Part>\n"
                "<Imag Part>\n 0.0 0.0 0.0 0.0\n</Imag Part>\n</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n"
                "</Relativistic 4c and X2C Spinor Blocks>\n<End of WFX File>\n", open_shell ? 0.0 : 1.0);
    fclose(fp);
    return 0;
}

static inline int aim_test_write_4c_c2v_rot(const char *path, int open_shell, const double *rot)
{
    return aim_test_write_spinors_c2v(path, open_shell, rot, 0);
}
static inline int aim_test_write_4c_c2v(const char *path, int open_shell) { return aim_test_write_spinors_c2v(path, open_shell, NULL, 0); }
/* the same pair without a small component: a two-component state (n_prim_s = 0) */
static inline int aim_test_write_2c_c2v_rot(const char *path, int open_shell, const double *rot)
{
    return aim_test_write_spinors_c2v(path, open_shell, rot, 1);
}

#endif
