/*
 * aim_test_4c_chain.h -- synthetic Gaussian spinors and a one-electron reference
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#ifndef AIM_TEST_4C_CHAIN_H
#define AIM_TEST_4C_CHAIN_H

#include <math.h>
#include <stdio.h>

static const double chain_pi = 3.14159265358979323846264338327950288;
static const double alpha = 1.5, light_speed = 10.0, kappa = 0.375;

typedef struct chain {
    int n, held;
    double z[3], charge[3], w[3], overlap;
} chain;

static chain held_model(void)
{
    return (chain){2, 1, {-0.625, 0.625}, {1.0, 2.0}, {1.0, 0.0}, 0.0};
}

/* Test-authored determinants. In coordinates relative to the common axis,
 * L = norm sum_i w_i exp(-alpha |r-R_i|^2), S = i kappa (sigma_x x + sigma_y y) L.
 * The Kramers pair has J0 = 2 (1 + kappa^2 s^2) L^2 with s^2 = x^2 + y^2.
 * The transverse factor decreases strictly for s>0. The normal gradient vanishes on
 * each plane through a bond saddle. The anisotropy gives a nonzero longitudinal current
 * contribution even though the net current vanishes. For the held control only the spin-up
 * member is occupied and the small component instead uses all three axes (see held_reference).
 * These are static model determinants. No native calculation or SCF solution is implied. */
static double product_weight(const chain *c, int i, int j)
{
    const double dz = c->z[i] - c->z[j];
    return c->w[i] * c->w[j] * exp(-0.5 * alpha * dz * dz);
}

static int write_chain(const char *path, chain *c)
{
    for (int i = 0; i < c->n; ++i)
        for (int j = 0; j < c->n; ++j) c->overlap += product_weight(c, i, j);
    const double beta = 2.0 * alpha;
    const double k = c->held ? alpha / light_speed : kappa;
    const double norm = 1.0 / sqrt(pow(chain_pi / beta, 1.5) * (1.0 + (2 + c->held) * k * k / (2.0 * beta)) * c->overlap);
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    fprintf(fp, "<Title>\nSynthetic Gaussian chain for regional field verification\n</Title>\n"
        "<Number of Nuclei>\n%d\n</Number of Nuclei>\n"
        "<Number of Primitives>\n%d\n</Number of Primitives>\n"
        "<Number of Electrons>\n%d\n</Number of Electrons>\n<Nuclear Charges>\n", c->n, c->n, 2 - c->held);
    for (int i = 0; i < c->n; ++i) fprintf(fp, "%.17g\n", c->charge[i]);
    fputs("</Nuclear Charges>\n<Nuclear Charge Distribution>\nPOINT\n</Nuclear Charge Distribution>\n"
          "<Nuclear Cartesian Coordinates>\n", fp);
    for (int i = 0; i < c->n; ++i) fprintf(fp, "0.125 -0.25 %.17g\n", c->z[i]);
    fputs("</Nuclear Cartesian Coordinates>\n<Primitive Centers>\n", fp);
    for (int i = 0; i < c->n; ++i) fprintf(fp, "%d\n", i + 1);
    fputs("</Primitive Centers>\n<Primitive Types>\n", fp);
    for (int i = 0; i < c->n; ++i) fputs("1\n", fp);
    fputs("</Primitive Types>\n<Primitive Exponents>\n", fp);
    for (int i = 0; i < c->n; ++i) fprintf(fp, "%.17g\n", alpha);
    fprintf(fp, "</Primitive Exponents>\n<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DCB\n</Relativistic Hamiltonian>\n"
        "<Speed of Light au>\n%.17g\n</Speed of Light au>\n"
        "<Small Component Primitive Count>\n%d\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n<Small Component Primitive Centers>\n",
        light_speed, 3 * c->n);
    for (int i = 1; i <= c->n; ++i) fprintf(fp, "%d %d %d\n", i, i, i);
    fputs("</Small Component Primitive Centers>\n<Small Component Primitive Types>\n", fp);
    for (int i = 0; i < c->n; ++i) fputs("2 3 4\n", fp);
    fputs("</Small Component Primitive Types>\n<Small Component Primitive Exponents>\n", fp);
    for (int i = 0; i < 3 * c->n; ++i) fprintf(fp, "%.17g\n", alpha);
    fputs("</Small Component Primitive Exponents>\n<Kramers Spinor Count>\n2\n</Kramers Spinor Count>\n"
          "<Quaternion Kramers Spinor Basis>\n", fp);
    for (int p = 0; p < 2; ++p) {
        fprintf(fp, "<Spinor Number>\n%d\n</Spinor Number>\n1 %d -0.5 %d.0 -1\n"
                    "<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", p + 1, 1 - 2 * p, 1 - c->held * p);
        for (int i = 0; i < c->n; ++i) {
            const double a = norm * c->w[i];
            fprintf(fp, "%.17g 0 %.17g 0\n", p == 0 ? a : 0.0, p == 1 ? a : 0.0);
        }
        fputs("</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", fp);
        for (int i = 0; i < c->n; ++i) {
            const double a = k * norm * c->w[i];
            const double up = p == 0 ? a : 0.0, down = p == 1 ? a : 0.0;
            fprintf(fp, "0 %.17g 0 %.17g\n%.17g 0 %.17g 0\n0 %.17g 0 %.17g\n",
                    down, up, down, -up, c->held * up, -c->held * down);
        }
        fputs("</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n", fp);
    }
    fputs("</Quaternion Kramers Spinor Basis>\n", fp);
    const int ok = !ferror(fp);
    return fclose(fp) == 0 && ok;
}

/* One spinor at A with S = i k sigma.r L, k = alpha/c. Its density is
 * G_beta (1 + k^2 r^2)/D for normalized G_beta and beta = 2 alpha.
 * Since k^2 < beta, the only maximum is A and B lies in its basin.
 * With F(R) = erf(sqrt(beta) R)/R, differentiating G_beta gives the
 * attraction kernel F - (k^2/D) dF/d beta, also finite at A.
 * The transverse and longitudinal small components give T = 3 alpha/(2 D). */
static double held_reference(const chain *c, double *kinetic, double *attraction, double dipole[3])
{
    const double beta = 2.0 * alpha, k = alpha / light_speed;
    const double norm = 1.0 + 3.0 * k * k / (2.0 * beta);
    const double r = c->z[1] - c->z[0], correction = k * k / (norm * sqrt(chain_pi * beta));
    const double phi_a = 2.0 * sqrt(beta / chain_pi) - correction;
    const double phi_b = erf(sqrt(beta) * r) / r - correction * exp(-beta * r * r);
    *kinetic = 1.5 * alpha / norm;
    *attraction = -c->charge[0] * phi_a - c->charge[1] * phi_b;
    dipole[0] = -0.125;
    dipole[1] = 0.25;
    dipole[2] = -c->z[0];
    return *kinetic + *attraction + c->charge[0] * c->charge[1] / r;
}

#endif
