/*
 * aim_test_4c_cumulant_fixture.h -- a one-center J = 0 CI of two Kramers pairs with a radial Coulomb known answer
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 *
 * One point nucleus (Z = 2) carries two exact, kinetically balanced Dirac spinor pairs on Gaussian primitives,
 * S = (-i / 2c) sigma.grad L in each (test-authored; no SCF or CI solution is implied):
 *
 *   A (kappa = -1, j = 1/2, "1s"):  L = N exp(-a r^2) chi,           chi = (1, 0) or (0, 1)
 *   B (kappa = +1, j = 1/2, "2p"):  L = M exp(-b r^2) (sigma.r) chi
 *
 * The second member of each pair is the time-reversed partner of the first. The four spinors are orthonormal by
 * angular momentum alone. The state is the J = 0 CI of two closed pairs,  Psi = c0 |A+ A-| + c1 |B+ B-|. Its
 * 1-RDM is diag(c0^2, c0^2, c1^2, c1^2) and its exact active 2-RDM has the four pair elements of each determinant
 * and the eight pair-transfer elements c0 c1 (the table of tests/test_4c_native_operator.c). Gamma is a rotational
 * scalar, so every field channel depends on r only (the all-space route takes its spherical radial rule).
 *
 * Known answer. With the transition densities rho_pq = psi_p^+ psi_q one finds
 *   rho_{A+A+} = rho_{A-A-} = rho_A(r),  rho_{B+B+} = rho_{B-B-} = rho_B(r),  rho_{A+A-} = rho_{B+B-} = 0,
 *   rho_{A+B+} = rho_{A-B-} = z F(r),  rho_{A+B-} = -(x - i y) F(r),  rho_{A-B+} = (x + i y) F(r),
 * so the Coulomb pair energy of the state, E_C = <Psi| 1/r12 |Psi>, is
 *   E_C = c0^2 J_A + c1^2 J_B + 2 Re(c0* c1) [ (A+B+|A-B-) - (A+B-|A-B+) ] = c0^2 J_A + c1^2 J_B + 6 Re(c0* c1) P,
 * J_X = (X+X+|X-X-) and P = int int z1 F(r1) z2 F(r2) / r12 d1 d2. The three radial integrals below do not use the
 * library. Dropping the cumulant, that is using D_pq D_rs - D_ps D_rq with this D alone, moves the pair channels of
 * the plus variant by C -0.184, G +0.0204, R -0.0021 and Breit +0.0182 hartree (measured with the cumulant zeroed in
 * the field kernel and in the independent molecular contraction, which agree to 1e-15), so no channel can pass on
 * the determinant part. The Gaunt, retardation and Breit channels are compared with that independent contraction,
 * which treats the cumulant by its own spectral modes.
 *
 * Variants. plus: c1 = +0.6. minus: c1 = -0.6 (same 1-RDM, pair-transfer elements reversed). gauge: the same physical
 * state as plus, written with the phase exp(i 0.7) on spinor 3 and c1 exp(-i 0.7). zero: c1 = 0, which is the
 * determinant |A+ A-| with an explicit active-space cumulant that vanishes identically.
 */
#ifndef AIM_TEST_4C_CUMULANT_FIXTURE_H
#define AIM_TEST_4C_CUMULANT_FIXTURE_H

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>

static const double k_pi = 3.14159265358979323846264338327950288;
static const double k_a = 1.5, k_b = 0.9, k_c = 10.0, k_z = 2.0;

/* ---- the radial known answer, independent of the library ----------------------------------------------------- */

enum { GL_ORDER = 24 };
static double gl_x[GL_ORDER], gl_w[GL_ORDER];

static inline void cum_gauss_legendre(void)
{
    for (int i = 0; i < GL_ORDER; ++i) {
        double z = cos(k_pi * ((double)i + 0.75) / ((double)GL_ORDER + 0.5)), pp = 1.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 0; j < GL_ORDER; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * (double)j + 1.0) * z * p2 - (double)j * p3) / ((double)j + 1.0);
            }
            pp = (double)GL_ORDER * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / pp;
            z -= dz;
            if (fabs(dz) < 1e-16) break;
        }
        gl_x[i] = z;
        gl_w[i] = 2.0 / ((1.0 - z * z) * pp * pp);
    }
}

static inline double norm_n(void) { return 1.0 / sqrt(pow(k_pi / (2.0 * k_a), 1.5) * (1.0 + 3.0 * k_a / (4.0 * k_c * k_c))); }
static inline double norm_m(void)
{
    return 1.0 / sqrt(pow(k_pi / (2.0 * k_b), 1.5) * (3.0 / (4.0 * k_b) + 15.0 / (16.0 * k_c * k_c)));
}
/* rho_A = N^2 e^{-2 a r^2} (1 + k^2 r^2), k = a / c: L^2 plus |S|^2 of the first spinor */
static inline double rho_a(double r)
{
    const double n = norm_n(), k = k_a / k_c;
    return n * n * exp(-2.0 * k_a * r * r) * (1.0 + k * k * r * r);
}
/* rho_B = M^2 e^{-2 b r^2} (r^2 + (3 - 2 b r^2)^2 / 4 c^2) */
static inline double rho_b(double r)
{
    const double m = norm_m(), s = 3.0 - 2.0 * k_b * r * r;
    return m * m * exp(-2.0 * k_b * r * r) * (r * r + s * s / (4.0 * k_c * k_c));
}
/* rho_{A+B+} = z F(r), F = N M e^{-(a+b) r^2} [1 - a (3 - 2 b r^2) / 2 c^2] */
static inline double cross_f(double r)
{
    return norm_n() * norm_m() * exp(-(k_a + k_b) * r * r) *
           (1.0 - k_a * (3.0 - 2.0 * k_b * r * r) / (2.0 * k_c * k_c));
}

/* composite Gauss-Legendre of f(s) s^power on [0, upper], panels no wider than 0.4 */
static inline double radial_integral(double (*f)(double), int power, double upper)
{
    if (!(upper > 0.0)) return 0.0;
    const int panels = (int)ceil(upper / 0.4);
    const double width = upper / (double)panels;
    double sum = 0.0;
    for (int p = 0; p < panels; ++p) {
        const double mid = ((double)p + 0.5) * width, half = 0.5 * width;
        for (int i = 0; i < GL_ORDER; ++i) {
            const double s = mid + half * gl_x[i];
            sum += gl_w[i] * half * f(s) * pow(s, (double)power);
        }
    }
    return sum;
}

/* 2 int_0^R f(r2) r2 [ int_0^{r2} f(r1) r1^inner dr1 ] dr2: the l-th multipole of 1/r12 for two densities
 * f(r) r^l Y_lm (here l = 0 with inner = 2, and l = 1 with inner = 4), the factor r</r>^(l+1) removed. */
static inline double radial_pair(double (*f)(double), int inner)
{
    const double upper = 10.0;
    const int panels = (int)ceil(upper / 0.4);
    const double width = upper / (double)panels;
    double sum = 0.0;
    for (int p = 0; p < panels; ++p) {
        const double mid = ((double)p + 0.5) * width, half = 0.5 * width;
        for (int i = 0; i < GL_ORDER; ++i) {
            const double r2 = mid + half * gl_x[i];
            sum += gl_w[i] * half * f(r2) * r2 * radial_integral(f, inner, r2);
        }
    }
    return 2.0 * sum;
}

/* c0^2 J_A + |c1|^2 J_B + 6 Re(c0* c1) P with the physical c1 */
static inline double cum_analytic_coulomb(double c0, double c1_re, double c1_im, double *j_a, double *j_b, double *p_out)
{
    const double ja = 16.0 * k_pi * k_pi * radial_pair(rho_a, 2);
    const double jb = 16.0 * k_pi * k_pi * radial_pair(rho_b, 2);
    const double p = (16.0 * k_pi * k_pi / 9.0) * radial_pair(cross_f, 4);
    if (j_a) *j_a = ja;
    if (j_b) *j_b = jb;
    if (p_out) *p_out = p;
    return c0 * c0 * ja + (c1_re * c1_re + c1_im * c1_im) * jb + 6.0 * c0 * c1_re * p;
}

/* ---- the state ---------------------------------------------------------------------------------------------- */

typedef struct cum_variant {
    const char *tag;
    double c0, c1_re, c1_im; /* the CI coefficient of |B+ B-| in the written basis */
    double gauge;            /* spinor 3 is multiplied by exp(i gauge); the physical c1 is c1 exp(i gauge) */
} cum_variant;

typedef struct cum_manifest {
    int bound;
    double total, one, nuclear, two;
} cum_manifest;

static inline void phase_row(double gauge, double row[4])
{
    const double cp = cos(gauge), sp = sin(gauge);
    for (int h = 0; h < 2; ++h) {
        const double re = row[2 * h], im = row[2 * h + 1];
        row[2 * h] = re * cp - im * sp;
        row[2 * h + 1] = re * sp + im * cp;
    }
}

/* Large rows: [s_a, px_b, py_b, pz_b]. Small rows: [px_a, py_a, pz_a, s_b, xx_b, yy_b, zz_b]. Each row is
 * (alpha re, alpha im, beta re, beta im). Spinors 1, 2 are A+ and A-; spinors 3, 4 are B+ and B-. */
static inline void spinor_rows(int spinor, double gauge, double large[4][4], double small[7][4])
{
    memset(large, 0, 16u * sizeof(double));
    memset(small, 0, 28u * sizeof(double));
    const double n = norm_n(), m = norm_m(), kn = (k_a / k_c) * n, c = k_c, b = k_b;
    switch (spinor) {
    case 0:
        large[0][0] = n;
        small[0][3] = kn; small[1][2] = -kn; small[2][1] = kn;
        break;
    case 1:
        large[0][2] = n;
        small[0][1] = kn; small[1][0] = kn; small[2][3] = -kn;
        break;
    case 2:
        large[1][2] = m; large[2][3] = m; large[3][0] = m;
        small[3][1] = -1.5 * m / c;
        small[4][1] = small[5][1] = small[6][1] = m * b / c;
        for (int i = 0; i < 4; ++i) phase_row(gauge, large[i]);
        for (int i = 0; i < 7; ++i) phase_row(gauge, small[i]);
        break;
    default:
        large[1][0] = -m; large[2][1] = m; large[3][2] = m;
        small[3][3] = 1.5 * m / c;
        small[4][3] = small[5][3] = small[6][3] = -m * b / c;
        break;
    }
}

static inline int put_block(FILE *fp, const char *tag, const double *rows, int n_rows)
{
    int ok = fprintf(fp, "<%s>\n", tag) > 0;
    for (int i = 0; ok && i < n_rows; ++i)
        ok = fprintf(fp, "%.17g %.17g %.17g %.17g\n", rows[4 * i], rows[4 * i + 1], rows[4 * i + 2],
                     rows[4 * i + 3]) > 0;
    return ok && fprintf(fp, "</%s>\n", tag) > 0;
}

/* The two-electron CI 2-RDM Gamma_pqrs = <a+_p a+_r a_s a_q> of c0 |1 2| + c1 |3 4| in the written basis,
 * p, q, r, s zero-based. */
static inline void ci_two_rdm(const cum_variant *v, double re[256], double im[256])
{
    memset(re, 0, 256u * sizeof(double));
    memset(im, 0, 256u * sizeof(double));
    const double d0 = v->c0 * v->c0, d1 = v->c1_re * v->c1_re + v->c1_im * v->c1_im;
    const double gr = v->c0 * v->c1_re, gi = v->c0 * v->c1_im;
#define K2(p, q, r, s, vr, vi) do { re[(((p) * 4 + (q)) * 4 + (r)) * 4 + (s)] = (vr); \
                                    im[(((p) * 4 + (q)) * 4 + (r)) * 4 + (s)] = (vi); } while (0)
    K2(0, 0, 1, 1, d0, 0.0); K2(1, 1, 0, 0, d0, 0.0); K2(0, 1, 1, 0, -d0, 0.0); K2(1, 0, 0, 1, -d0, 0.0);
    K2(2, 2, 3, 3, d1, 0.0); K2(3, 3, 2, 2, d1, 0.0); K2(2, 3, 3, 2, -d1, 0.0); K2(3, 2, 2, 3, -d1, 0.0);
    K2(0, 2, 1, 3, gr, gi); K2(1, 3, 0, 2, gr, gi); K2(0, 3, 1, 2, -gr, -gi); K2(1, 2, 0, 3, -gr, -gi);
    K2(2, 0, 3, 1, gr, -gi); K2(3, 1, 2, 0, gr, -gi); K2(3, 0, 2, 1, -gr, gi); K2(2, 1, 3, 0, -gr, gi);
#undef K2
}

static inline int put_numbers(FILE *fp, const double *x, size_t count)
{
    int ok = 1;
    for (size_t k = 0; ok && k < count; ++k) ok = fprintf(fp, " %.17g%c", x[k], (k % 8u == 7u) ? '\n' : ' ') > 0;
    return ok;
}

/* The state-bound manifest: energy terms, the state identity, the rank-1 and rank-2 tensors of the catalog and the
 * exact DCB operator record. The terms are the independent molecular references of the raw state. */
static inline int put_manifest(FILE *fp, const cum_manifest *t, const double d_diag[4], const double k2r[256],
                        const double k2i[256])
{
    int ok = fprintf(fp,
        "<Energy = T + Vne + Vee + Vnn>\n%.17g\n</Energy = T + Vne + Vee + Vnn>\n"
        "<AIM Native Energy Terms>\n STATE CI_UNRELAXED_ROOT_0\n IDENTITY exact correlated DCB test\n"
        " total %.17g\n nuclear_repulsion %.17g\n one_electron %.17g\n two_electron %.17g\n"
        " exchange_correlation 0.0\n</AIM Native Energy Terms>\n"
        "<AIM RDM State Catalog>\n<AIM State Identity Record>\n"
        "<AIM State ID>\n0\n</AIM State ID>\n<AIM Has Native Root>\n1\n</AIM Has Native Root>\n"
        "<AIM Native Root>\n0\n</AIM Native Root>\n<AIM Native Root Index Base>\n0\n</AIM Native Root Index Base>\n"
        "<AIM Native Root Resolved>\n1\n</AIM Native Root Resolved>\n"
        "<AIM State Symmetry>\nA\n</AIM State Symmetry>\n<AIM State Spin Sector>\nKRAMERS\n</AIM State Spin Sector>\n"
        "<AIM Has State Multiplicity>\n0\n</AIM Has State Multiplicity>\n"
        "<AIM Has State Spin Projection>\n0\n</AIM Has State Spin Projection>\n"
        "<AIM Has State Energy>\n1\n</AIM Has State Energy>\n<AIM State Energy Hartree>\n%.17g\n</AIM State Energy Hartree>\n"
        "<AIM Has Ensemble ID>\n0\n</AIM Has Ensemble ID>\n<AIM Has Ensemble Member>\n0\n</AIM Has Ensemble Member>\n"
        "<AIM Has Ensemble Weight>\n0\n</AIM Has Ensemble Weight>\n"
        "<AIM State Solved>\n1\n</AIM State Solved>\n<AIM State Converged>\n1\n</AIM State Converged>\n"
        "<AIM State Selected>\n1\n</AIM State Selected>\n<AIM Method>\nCASCI\n</AIM Method>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n0\n</AIM RDM Record ID>\n"
        "<AIM RDM Rank>\n1\n</AIM RDM Rank>\n<AIM WFX State Ordinal>\n1\n</AIM WFX State Ordinal>\n"
        "<AIM Density Kind>\nCI_UNRELAXED\n</AIM Density Kind>\n"
        "<AIM RDM Storage>\nRDM_BLOCK\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
        "<AIM RDM Block Link>\n<AIM RDM Record ID>\n1\n</AIM RDM Record ID>\n"
        "<AIM RDM Rank>\n2\n</AIM RDM Rank>\n<AIM WFX State Ordinal>\n1\n</AIM WFX State Ordinal>\n"
        "<AIM Density Kind>\nCI_UNRELAXED\n</AIM Density Kind>\n"
        "<AIM RDM Storage>\nRDM_BLOCK\n</AIM RDM Storage>\n</AIM RDM Block Link>\n"
        "</AIM State Identity Record>\n</AIM RDM State Catalog>\n"
        "<AIM RDM Basis Maps>\n<AIM RDM Basis Root>\n"
        "<AIM RDM Basis ID>\ncumulant_electron_spinors\n</AIM RDM Basis ID>\n"
        "<AIM RDM Basis Function Count>\n4\n</AIM RDM Basis Function Count>\n"
        "</AIM RDM Basis Root>\n</AIM RDM Basis Maps>\n"
        "<AIM RDM Tensor Blocks>\n<AIM RDM Tensor Block>\n"
        "<AIM RDM Record ID>\n0\n</AIM RDM Record ID>\n<AIM Bra State ID>\n0\n</AIM Bra State ID>\n"
        "<AIM Ket State ID>\n0\n</AIM Ket State ID>\n<AIM RDM Rank>\n1\n</AIM RDM Rank>\n",
        t->total, t->total, t->nuclear, t->one, t->two, t->total) > 0;
    for (int axis = 0; ok && axis < 2; ++axis)
        ok = fputs("<AIM RDM Species Axis>\nelectron\n</AIM RDM Species Axis>\n"
                   "<AIM RDM Basis Axis>\ncumulant_electron_spinors\n</AIM RDM Basis Axis>\n"
                   "<AIM RDM Spin Component Axis>\nspinor\n</AIM RDM Spin Component Axis>\n"
                   "<AIM RDM Axis Dimension>\n4\n</AIM RDM Axis Dimension>\n", fp) >= 0;
    if (ok) ok = fprintf(fp,
        "<AIM RDM Density Kind>\nCI_UNRELAXED\n</AIM RDM Density Kind>\n"
        "<AIM RDM Normalization>\nPARTICLE_COUNTING\n</AIM RDM Normalization>\n"
        "<AIM RDM Basis Scope>\nfull_space\n</AIM RDM Basis Scope>\n"
        "<AIM RDM Representation>\nCOMPLEX\n</AIM RDM Representation>\n"
        "<AIM RDM Index Convention>\naim.rdm.normal_ordered.v1\n</AIM RDM Index Convention>\n"
        "<AIM RDM Metric Convention>\northonormal_delta\n</AIM RDM Metric Convention>\n"
        "<AIM RDM Label>\ncumulant test 1-RDM\n</AIM RDM Label>\n"
        "<AIM RDM Has Trace>\n1\n</AIM RDM Has Trace>\n<AIM RDM Trace>\n2 0\n</AIM RDM Trace>\n"
        "<AIM RDM Has Expected Trace>\n1\n</AIM RDM Has Expected Trace>\n"
        "<AIM RDM Expected Trace>\n2 0\n</AIM RDM Expected Trace>\n"
        "<AIM RDM Trace Tolerance>\n1e-8\n</AIM RDM Trace Tolerance>\n"
        "<AIM RDM Trace Verified>\n1\n</AIM RDM Trace Verified>\n"
        "<AIM RDM Real Values>\n%.17g 0 0 0 0 %.17g 0 0 0 0 %.17g 0 0 0 0 %.17g\n</AIM RDM Real Values>\n"
        "<AIM RDM Imag Values>\n0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0\n</AIM RDM Imag Values>\n"
        "</AIM RDM Tensor Block>\n"
        "<AIM RDM Tensor Block>\n"
        "<AIM RDM Record ID>\n1\n</AIM RDM Record ID>\n<AIM Bra State ID>\n0\n</AIM Bra State ID>\n"
        "<AIM Ket State ID>\n0\n</AIM Ket State ID>\n<AIM RDM Rank>\n2\n</AIM RDM Rank>\n",
        d_diag[0], d_diag[1], d_diag[2], d_diag[3]) > 0;
    for (int axis = 0; ok && axis < 4; ++axis)
        ok = fputs("<AIM RDM Species Axis>\nelectron\n</AIM RDM Species Axis>\n"
                   "<AIM RDM Basis Axis>\ncumulant_electron_spinors\n</AIM RDM Basis Axis>\n"
                   "<AIM RDM Spin Component Axis>\nspinor\n</AIM RDM Spin Component Axis>\n"
                   "<AIM RDM Axis Dimension>\n4\n</AIM RDM Axis Dimension>\n", fp) >= 0;
    if (ok) ok = fputs(
        "<AIM RDM Density Kind>\nCI_UNRELAXED\n</AIM RDM Density Kind>\n"
        "<AIM RDM Normalization>\nPARTICLE_COUNTING\n</AIM RDM Normalization>\n"
        "<AIM RDM Basis Scope>\nactive_space\n</AIM RDM Basis Scope>\n"
        "<AIM RDM Representation>\nCOMPLEX\n</AIM RDM Representation>\n"
        "<AIM RDM Index Convention>\naim.rdm.normal_ordered.v1\n</AIM RDM Index Convention>\n"
        "<AIM RDM Metric Convention>\northonormal_delta\n</AIM RDM Metric Convention>\n"
        "<AIM RDM Label>\ncumulant test 2-RDM\n</AIM RDM Label>\n"
        "<AIM RDM Has Trace>\n0\n</AIM RDM Has Trace>\n"
        "<AIM RDM Has Expected Trace>\n0\n</AIM RDM Has Expected Trace>\n"
        "<AIM RDM Trace Tolerance>\n1e-8\n</AIM RDM Trace Tolerance>\n"
        "<AIM RDM Trace Verified>\n0\n</AIM RDM Trace Verified>\n"
        "<AIM RDM Real Values>\n", fp) >= 0;
    /* the tensor block lists (p, r, q, s); the WFX block lists (p, q, r, s) */
    double real_leg[256], imag_leg[256];
    for (size_t k = 0; k < 256u; ++k) {
        const size_t p = (k >> 6) & 3u, r = (k >> 4) & 3u, q = (k >> 2) & 3u, s = k & 3u;
        const size_t leg = ((p * 4u + q) * 4u + r) * 4u + s;
        real_leg[k] = k2r[leg];
        imag_leg[k] = k2i[leg];
    }
    if (ok) ok = put_numbers(fp, real_leg, 256u);
    if (ok) ok = fputs("</AIM RDM Real Values>\n<AIM RDM Imag Values>\n", fp) >= 0;
    if (ok) ok = put_numbers(fp, imag_leg, 256u);
    if (ok) ok = fprintf(fp,
        "</AIM RDM Imag Values>\n</AIM RDM Tensor Block>\n</AIM RDM Tensor Blocks>\n"
        "<AIM Native 4C Operator Metadata>\n"
        "VERSION 1\nOPERATOR 4C-DCB\nKERNEL AIM_4C_BREIT_INSTANTANEOUS_V1\n"
        "FREQUENCY_MODEL INSTANTANEOUS\nSIGN_CONVENTION AIM_4C_BIE_V1\nTREATMENT VARIATIONAL\n"
        "TERM_SOURCE AIM_NATIVE_ENERGY_TERMS\nWFX_STATE 1\nSTATE_ID 0\nDENSITY_KIND CI_UNRELAXED\n"
        "MANIFEST_STATE CI_UNRELAXED_ROOT_0\nNATIVE_ROOT 0\nROOT_INDEX_BASE 0\nMETHOD CASCI\nSYMMETRY A\n"
        "SPIN_SECTOR KRAMERS\nSTATE_ENERGY_HARTREE %.17g\nC_AU %.17g\nSCALE 1\n"
        "GAUNT_CURRENT_SCOPE FULL_4C\nRETARDATION_CURRENT_SCOPE FULL_4C\n"
        "GAUNT_INCLUDED 1\nRETARDATION_INCLUDED 1\nOPERATOR_MATCH EXACT\nCOMPLETE 1\n"
        "</AIM Native 4C Operator Metadata>\n"
        "<AIM Two-Electron Integral Classes>\n1 1 1 1\n</AIM Two-Electron Integral Classes>\n"
        "<AIM Small-Small Model>\nNONE\n</AIM Small-Small Model>\n",
        t->total, k_c) > 0;
    return ok;
}

static inline int cum_write_state(const char *path, const cum_variant *v, const cum_manifest *t)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return 0;
    const double d0 = v->c0 * v->c0, d1 = v->c1_re * v->c1_re + v->c1_im * v->c1_im;
    const double d_diag[4] = {d0, d0, d1, d1};
    double k2r[256], k2i[256];
    ci_two_rdm(v, k2r, k2i);
    int ok = fputs("<Title>\nSynthetic one-center J = 0 CI of two Kramers pairs for the cumulant field test\n</Title>\n", fp) >= 0;
    if (ok && t && t->bound) ok = put_manifest(fp, t, d_diag, k2r, k2i);
    if (ok) ok = fprintf(fp,
        "<Number of Nuclei>\n1\n</Number of Nuclei>\n"
        "<Number of Primitives>\n4\n</Number of Primitives>\n"
        "<Number of Electrons>\n2\n</Number of Electrons>\n"
        "<Nuclear Charges>\n%.17g\n</Nuclear Charges>\n"
        "<Nuclear Charge Distribution>\nPOINT\n</Nuclear Charge Distribution>\n"
        "<Nuclear Cartesian Coordinates>\n0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
        "<Primitive Centers>\n1 1 1 1\n</Primitive Centers>\n"
        "<Primitive Types>\n1 2 3 4\n</Primitive Types>\n"
        "<Primitive Exponents>\n%.17g %.17g %.17g %.17g\n</Primitive Exponents>\n"
        "<Relativistic 4c and X2C Spinor Blocks>\n"
        "<Relativistic Hamiltonian>\n4C-DCB\n</Relativistic Hamiltonian>\n"
        "<Speed of Light au>\n%.17g\n</Speed of Light au>\n"
        "<Small Component Primitive Count>\n7\n</Small Component Primitive Count>\n"
        "</Relativistic 4c and X2C Spinor Blocks>\n"
        "<Small Component Primitive Centers>\n1 1 1 1 1 1 1\n</Small Component Primitive Centers>\n"
        "<Small Component Primitive Types>\n2 3 4 1 5 6 7\n</Small Component Primitive Types>\n"
        "<Small Component Primitive Exponents>\n%.17g %.17g %.17g %.17g %.17g %.17g %.17g\n"
        "</Small Component Primitive Exponents>\n"
        "<Kramers Spinor Count>\n4\n</Kramers Spinor Count>\n"
        "<Quaternion Kramers Spinor Basis>\n",
        k_z, k_a, k_b, k_b, k_b, k_c, k_a, k_a, k_a, k_b, k_b, k_b, k_b) > 0;
    static const int sign[4] = {1, -1, 1, -1};
    static const int pair[4] = {1, 1, 2, 2};
    static const double mj[4] = {-0.5, -0.5, 0.5, 0.5};
    for (int s = 0; ok && s < 4; ++s) {
        double large[4][4], small[7][4];
        spinor_rows(s, v->gauge, large, small);
        ok = fprintf(fp, "<Spinor Number>\n%d\n</Spinor Number>\n %d %d %.1f %.17g 1\n", s + 1, pair[s], sign[s], mj[s],
                     d_diag[s]) > 0 &&
             put_block(fp, "Large Spinor AlphaRe AlphaIm BetaRe BetaIm", &large[0][0], 4) &&
             put_block(fp, "Small Spinor AlphaRe AlphaIm BetaRe BetaIm", &small[0][0], 7);
    }
    if (ok) ok = fprintf(fp,
        "</Quaternion Kramers Spinor Basis>\n"
        "<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n 1 CI_UNRELAXED 4\n<Real Part>\n"
        " %.17g 0 0 0\n 0 %.17g 0 0\n 0 0 %.17g 0\n 0 0 0 %.17g\n</Real Part>\n"
        "<Imag Part>\n 0 0 0 0\n 0 0 0 0\n 0 0 0 0\n 0 0 0 0\n</Imag Part>\n"
        "</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n"
        "<Kramers State Specific Active 2-RDMs>\n 1 4 4\n<Active Spinor Map>\n 1 2 3 4\n</Active Spinor Map>\n"
        "<K2RDM Block>\n 1 CI_UNRELAXED 4\n<Real Part>\n",
        d_diag[0], d_diag[1], d_diag[2], d_diag[3]) > 0;
    if (ok) ok = put_numbers(fp, k2r, 256u);
    if (ok) ok = fputs("</Real Part>\n<Imag Part>\n", fp) >= 0;
    if (ok) ok = put_numbers(fp, k2i, 256u);
    if (ok) ok = fputs("</Imag Part>\n</K2RDM Block>\n</Kramers State Specific Active 2-RDMs>\n"
                       "<End of WFX File>\n", fp) >= 0;
    if (fclose(fp) != 0) ok = 0;
    return ok;
}


#endif
