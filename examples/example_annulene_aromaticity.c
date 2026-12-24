/*
 * example_annulene_aromaticity.c — AIM Energy-Tied Aromaticity Across [4], [6], [8]
 *                                  Annulenes & Heterocyclic Pyridine
 *
 * Demonstrates atomic decomposition E_arom(A) in hartrees answering:
 *   "Which atoms contribute to aromaticity, and by how much energy?"
 *
 * The state of an annulene is not a single determinant. Square cyclobutadiene is a diradical (two electrons in the degenerate
 * pair e_g of its pi orbitals, so no closed-shell determinant has the symmetry of the molecule), the lowest RHF determinant of the
 * rectangle breaks the symmetry of the molecule in the compact basis, and the tub of [8]annulene has near-degenerate frontier
 * orbitals. Each [4], [6] and [8]annulene state here is the complete pi space by GASSCF, CAS(4,4), CAS(6,6) and CAS(8,8) of the
 * STO-3G basis (the full-CI of the pi electrons in it), the singlet state of the lowest root, from the lowest determinant (the high-spin
 * ROHF determinant of a diradical, whose density has the whole group of the nuclei); its localization and delocalization indices come from the exact pair density of the state (the
 * 2-RDM) and its ring indices are the natural-orbital form (CONVENTIONS.md, Section 9, the annulene-states item). Pyridine, a closed shell
 * with no near-degenerate frontier shell, stays an RHF determinant (STO-3G), at its experimental C2v structure.
 *
 * This example uses the internal pi-space placement of 1.1.1 (aim_wfn_place_pi_space, which rotates the closed rows of the seed
 * into sigma and pi rows so that the explicit GASSCF partition is the pi space), and is therefore linked with the static library
 * and the private header; the entry becomes public in 1.2.0. tests/test_annulene_gasscf.c asserts the states.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_example_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_EXAMPLE_THREAD_COUNT
#define AIM_EXAMPLE_THREAD_COUNT 0
#endif

#define PI_CONST 3.14159265358979323846
#define ANGSTROM AIM_BOHR_TO_ANGSTROM   /* the library constant: a_0 in angstrom (CODATA 2022) */

/* the hydrogens on the exterior bisector of each CCC angle at the C-H distance rch */
static void add_hydrogens(int n, double *Z, double *xyz, double rch)
{
    for (int k = 0; k < n; ++k) {
        const int kp = (k + n - 1) % n, kn = (k + 1) % n;
        double a[3], b[3], s[3], ls = 0.0, la = 0.0, lb = 0.0;
        for (int c = 0; c < 3; ++c) {
            a[c] = xyz[3 * kp + c] - xyz[3 * k + c];
            b[c] = xyz[3 * kn + c] - xyz[3 * k + c];
            la += a[c] * a[c];
            lb += b[c] * b[c];
        }
        la = sqrt(la);
        lb = sqrt(lb);
        for (int c = 0; c < 3; ++c) { s[c] = -(a[c] / la + b[c] / lb); ls += s[c] * s[c]; }
        ls = sqrt(ls);
        Z[n + k] = 1.0;
        for (int c = 0; c < 3; ++c) xyz[3 * (n + k) + c] = xyz[3 * k + c] + rch * s[c] / ls;
    }
}

/* planar ring of n carbons whose chords alternate between r1 and r2 (regular for r1 = r2), exactly */
static void planar_ring(int n, double r1, double r2, double rch, double *Z, double *xyz)
{
    const double beta = 2.0 * PI_CONST / (double)n, rho = r1 / r2;
    const double u = atan(rho * sin(beta) / (1.0 + rho * cos(beta)));
    const double radius = r1 / (2.0 * sin(u)), span1 = 2.0 * u, span2 = 2.0 * (beta - u);
    double th = -0.5 * span1;
    for (int k = 0; k < n; ++k) {
        Z[k] = 6.0;
        xyz[3 * k + 0] = radius * cos(th);
        xyz[3 * k + 1] = radius * sin(th);
        xyz[3 * k + 2] = 0.0;
        th += (k & 1) ? span2 : span1;
    }
    add_hydrogens(n, Z, xyz, rch);
}

/* the D2d tub of [8]annulene: double bonds dA (same height, alternately up and down), single bonds dB, C=C-C angle angle_deg */
static void tub_ring(double dA, double dB, double angle_deg, double rch, double *Z, double *xyz)
{
    double lo = 0.2, hi = 0.7853, al = 0.0, rc = 0.0, hh = 0.0;
    const double target = angle_deg * PI_CONST / 180.0;
    for (int it = 0; it < 200; ++it) {
        al = 0.5 * (lo + hi);
        rc = dA / (2.0 * sin(al));
        const double h2 = 0.25 * (dB * dB - 4.0 * rc * rc * sin(PI_CONST / 4.0 - al) * sin(PI_CONST / 4.0 - al));
        if (h2 < 0.0) { lo = al; continue; }
        hh = sqrt(h2);
        const double p1[3] = {rc * cos(al), rc * sin(al), hh}, p0[3] = {rc * cos(-al), rc * sin(-al), hh};
        const double p2[3] = {rc * cos(PI_CONST / 2.0 - al), rc * sin(PI_CONST / 2.0 - al), -hh};
        double na = 0.0, nb = 0.0, dot = 0.0;
        for (int c = 0; c < 3; ++c) {
            const double a = p0[c] - p1[c], b = p2[c] - p1[c];
            na += a * a;
            nb += b * b;
            dot += a * b;
        }
        if (acos(dot / sqrt(na * nb)) > target) lo = al; else hi = al;
    }
    for (int j = 0; j < 4; ++j) {
        const double phi = (double)j * PI_CONST / 2.0, z = (j & 1) ? -hh : hh;
        for (int s = 0; s < 2; ++s) {
            const int k = 2 * j + s;
            const double a = phi + (s ? al : -al);
            Z[k] = 6.0;
            xyz[3 * k + 0] = rc * cos(a);
            xyz[3 * k + 1] = rc * sin(a);
            xyz[3 * k + 2] = z;
        }
    }
    add_hydrogens(8, Z, xyz, rch);
}

/* Pyridine at its gas-phase experimental C2v structure (the microwave structure of Mata, Quintana and Sorensen, J. Mol. Struct. 42, 1
 * (1977), "Revised molecular structure of pyridine"): N-C2 1.338, C2-C3 1.394, C3-C4 1.392 Angstrom, the angles C6-N-C2 116.9 and N-C2-C3 123.8
 * degrees; the angles at C3 and C4 follow from the closure of the ring (118.61 and 118.28 degrees against 118.5 and 118.4 measured);
 * C-H 1.08 Angstrom on the exterior bisector of each CCC angle. Atom 0 is the nitrogen, 1 to 5 are C2 to C6, 6 to 10 their hydrogens; the
 * C2 axis is y (it runs through N and C4) and the molecule is in the xy plane. The atoms on the left of the axis are the exact mirror
 * images of those on the right. Z [11] and xyz [33], in bohr. */
static void build_pyridine_c2v(double *Z, double *xyz)
{
    const double pi = 3.14159265358979323846, d1 = 1.338, d2 = 1.394, d3 = 1.392, ch = 1.08;
    const double t1 = 0.5 * 116.9 * pi / 180.0, a2 = 123.8 * pi / 180.0;
    double p[6][2], h[6][2];
    p[0][0] = 0.0;               p[0][1] = 0.0;                 /* N */
    p[1][0] = d1 * sin(t1);      p[1][1] = -d1 * cos(t1);       /* C2 */
    const double dir = atan2(cos(t1), -sin(t1)) + a2;           /* the direction C2 -> N, turned by the angle at C2 */
    p[2][0] = p[1][0] + d2 * cos(dir);
    p[2][1] = p[1][1] + d2 * sin(dir);                          /* C3 */
    p[3][0] = 0.0;               p[3][1] = p[2][1] - sqrt(d3 * d3 - p[2][0] * p[2][0]);   /* C4 on the axis */
    p[4][0] = -p[2][0];          p[4][1] = p[2][1];             /* C5 */
    p[5][0] = -p[1][0];          p[5][1] = p[1][1];             /* C6 */
    for (int k = 1; k <= 3; ++k) {                              /* the hydrogens of C2, C3 and C4 (C5 and C6 are their mirror images) */
        const int a = (k + 5) % 6, b = (k + 1) % 6;
        double sx = 0.0, sy = 0.0;
        const int nb[2] = {a, b};
        for (int m = 0; m < 2; ++m) {
            const double vx = p[nb[m]][0] - p[k][0], vy = p[nb[m]][1] - p[k][1], l = sqrt(vx * vx + vy * vy);
            sx -= vx / l;
            sy -= vy / l;
        }
        const double l = sqrt(sx * sx + sy * sy);
        h[k][0] = (k == 3) ? 0.0 : p[k][0] + ch * sx / l;
        h[k][1] = p[k][1] + ch * sy / l;
    }
    h[4][0] = -h[2][0]; h[4][1] = h[2][1];
    h[5][0] = -h[1][0]; h[5][1] = h[1][1];
    for (int k = 0; k < 6; ++k) {
        Z[k] = (k == 0) ? 7.0 : 6.0;
        xyz[3 * k + 0] = p[k][0] * AIM_ANGSTROM_TO_BOHR;
        xyz[3 * k + 1] = p[k][1] * AIM_ANGSTROM_TO_BOHR;
        xyz[3 * k + 2] = 0.0;
    }
    for (int k = 1; k < 6; ++k) {
        Z[5 + k] = 1.0;
        xyz[3 * (5 + k) + 0] = h[k][0] * AIM_ANGSTROM_TO_BOHR;
        xyz[3 * (5 + k) + 1] = h[k][1] * AIM_ANGSTROM_TO_BOHR;
        xyz[3 * (5 + k) + 2] = 0.0;
    }
}

/* the pyridine of the example: the C2v structure above, an RHF determinant in STO-3G (the compact code-test basis puts it 7.9 Ha
 * higher and its lowest state is flagged symmetry-broken: CONVENTIONS.md, Section 9, the annulene-states item) */
static int pyridine(double *Z, double *xyz)
{
    build_pyridine_c2v(Z, xyz);
    return 11;
}

typedef struct example_case {
    const char *label;
    int         kind;      /* 0: planar ring, GASSCF; 1: tub, GASSCF; 2: pyridine, RHF */
    int         n_ring;
    double      r1, r2;
    int         seed_mult;
} example_case;

int main(void)
{
    const int32_t thread_count = aim_example_thread_count(AIM_EXAMPLE_THREAD_COUNT);
    if (thread_count < 0) return 2;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, thread_count);
    if (!ctx) return 1;

    static const example_case cases[5] = {
        {"[4]annulene (D4h)",  0, 4, 2.745, 2.745, 3},
        {"[4]annulene (D2h)",  0, 4, 2.53, 2.96, 1},
        {"[6]annulene (D6h)",  0, 6, 2.636, 2.636, 1},
        {"[8]annulene (D2d)",  1, 8, 1.34 / ANGSTROM, 1.47 / ANGSTROM, 1},
        {"pyridine (C2v)",     2, 6, 0.0, 0.0, 0}
    };

    printf("%-20s  %-12s  m  I_ring      I_ring^(1/m)  PDI      E_arom(Eh)   Per-Atom Weights\n", "System", "State");
    for (int c = 0; c < 5; ++c) {
        double Z[32], xyz[96];
        int n_at = 2 * cases[c].n_ring;
        aim_wfn *wfn = NULL;
        const char *state = "RHF";
        if (cases[c].kind == 2) {
            n_at = pyridine(Z, xyz);
            double e_scf = 0.0;
            wfn = aim_wfn_from_geometry_basis_target(ctx, n_at, Z, xyz, 0, 1, AIM_SCF_TARGET_LOWEST, "sto-3g", &e_scf);
            if (wfn && aim_wfn_scf_flag(wfn)[0]) {   /* a flagged determinant is not an RHF state of the molecule: named refusal */
                fprintf(stderr, "the determinant of %s is flagged: %s\n", cases[c].label, aim_wfn_scf_flag(wfn));
                aim_wfn_destroy(wfn);
                aim_ctx_destroy(ctx);
                return 1;
            }
        } else {
            if (cases[c].kind == 1) tub_ring(cases[c].r1, cases[c].r2, 126.0, 2.04, Z, xyz);
            else planar_ring(cases[c].n_ring, cases[c].r1, cases[c].r2, cases[c].n_ring == 6 ? 2.05 : 2.04, Z, xyz);
            double e_seed = 0.0;
            aim_wfn *seed = aim_wfn_from_geometry_basis_target(ctx, n_at, Z, xyz, 0, cases[c].seed_mult, AIM_SCF_TARGET_LOWEST,
                                                                "sto-3g", &e_seed);
            if (!seed) {
                fprintf(stderr, "seed failed on %s: %s\n", cases[c].label, aim_last_error_detail());
                aim_ctx_destroy(ctx);
                return 1;
            }
            if (aim_wfn_scf_flag(seed)[0]) {   /* a broken-symmetry or saddle determinant is not a seed of the pi space: named refusal */
                fprintf(stderr, "the determinant of %s is flagged: %s\n", cases[c].label, aim_wfn_scf_flag(seed));
                aim_wfn_destroy(seed);
                aim_ctx_destroy(ctx);
                return 1;
            }
            const int n_act = cases[c].n_ring;
            aim_gasscf_spec spec;
            memset(&spec, 0, sizeof(spec));
            spec.multiplicity = 1;
            spec.n_gas = 1;
            spec.gas_norb[0] = n_act;
            spec.grad_tol = 1e-7;
            int32_t rc = AIM_OK;
            if (cases[c].kind == 1) {
                int32_t n_closed = 0;
                rc = aim_wfn_order_closed_rows(ctx, seed, &n_closed);
                spec.n_inactive = n_closed - n_act / 2;
                spec.cum_min[0] = spec.cum_max[0] = n_act;
            } else {
                aim_pi_space_report pr;
                rc = aim_wfn_place_pi_space(ctx, seed, 2, &pr);
                if (rc == AIM_OK && pr.n_pi_electrons == n_act &&
                    pr.n_pi_virtual_lead >= n_act - pr.n_pi_closed - pr.n_pi_open) {
                    spec.n_inactive = pr.n_inactive;
                    spec.cum_min[0] = spec.cum_max[0] = pr.n_pi_electrons;
                } else if (rc == AIM_OK) {
                    rc = AIM_ERR_UNSUPPORTED;
                }
            }
            aim_gasscf_solve_report rep;
            memset(&rep, 0, sizeof(rep));
            if (rc == AIM_OK) wfn = aim_wfn_run_gasscf(ctx, seed, &spec, &rep);
            aim_wfn_destroy(seed);
            state = "GASSCF pi";
        }
        if (!wfn) {
            fprintf(stderr, "state failed on %s: %s\n", cases[c].label, aim_last_error_detail());
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_ring_aromaticity rings[4] = {0};
        int32_t nr = 0;
        if (aim_compute_aromaticity(ctx, wfn, 4, rings, &nr) != AIM_OK || nr < 1) {
            fprintf(stderr, "Aromaticity analysis failed on %s: %s\n", cases[c].label, aim_last_error_detail());
            aim_ring_aromaticity_free(4, rings);
            aim_wfn_destroy(wfn);
            aim_ctx_destroy(ctx);
            return 1;
        }
        printf("%-20s  %-12s %2d  %+.6f  %.6f      %7.4f  %+.6f  [",
               cases[c].label, state, (int)rings[0].n_members, rings[0].I_ring, rings[0].I_ring_norm,
               rings[0].PDI, rings[0].E_arom_total);
        for (int32_t p = 0; p < rings[0].n_members; ++p) {
            printf("%s%.3f", p ? "," : "", rings[0].per_atom_weight[p]);
        }
        printf("]\n");
        fflush(stdout);
        aim_ring_aromaticity_free(4, rings);
        aim_wfn_destroy(wfn);
    }

    aim_ctx_destroy(ctx);
    return 0;
}
