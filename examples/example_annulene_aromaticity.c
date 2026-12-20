/*
 * example_annulene_aromaticity.c — AIM Energy-Tied Aromaticity Across [4], [6], [8]
 *                                  Annulenes & Heterocyclic Pyridine
 *
 * Demonstrates atomic decomposition E_arom(A) in hartrees answering:
 *   "Which atoms contribute to aromaticity, and by how much energy?"
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_example_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_EXAMPLE_THREAD_COUNT
#define AIM_EXAMPLE_THREAD_COUNT 0
#endif

static void build_ring(int n_ring, int is_pyridine, double r1, double r2, double z_alt, double *Z, double *xyz)
{
    const double pi = 3.14159265358979323846;
    const double dth = (2.0 * pi) / (double)n_ring;
    double radius = 0.5 * (r1 + r2) / (2.0 * sin(0.5 * dth));
    double alt = (r2 - r1) / (r1 + r2);
    int hpos = n_ring;
    for (int k = 0; k < n_ring; ++k) {
        double th = (double)k * dth + ((k & 1) ? (-0.28 * alt * dth) : (0.28 * alt * dth));
        double z = (k & 1) ? z_alt : -z_alt;
        Z[k] = (is_pyridine && k == 0) ? 7.0 : 6.0;
        xyz[3 * k + 0] = radius * cos(th);
        xyz[3 * k + 1] = radius * sin(th);
        xyz[3 * k + 2] = z;
        if (!(is_pyridine && k == 0)) {
            double rh = radius + 2.05;
            Z[hpos] = 1.0;
            xyz[3 * hpos + 0] = rh * cos(th);
            xyz[3 * hpos + 1] = rh * sin(th);
            xyz[3 * hpos + 2] = 1.35 * z;
            ++hpos;
        }
    }
}

int main(void)
{
    const int32_t thread_count = aim_example_thread_count(AIM_EXAMPLE_THREAD_COUNT);
    if (thread_count < 0) return 2;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, thread_count);
    if (!ctx) return 1;

    static const struct {
        const char *label;
        int n_ring;
        int is_pyr;
        double r1, r2, z_alt;
    } cases[4] = {
        {"[4]annulene (D2h)",  4, 0, 2.53, 2.96, 0.00},
        {"[6]annulene (D6h)",  6, 0, 2.636, 2.636, 0.00},
        {"[8]annulene (D2d)",  8, 0, 2.53, 2.78, 0.42},
        {"pyridine (C2v)",     6, 1, 2.61, 2.64, 0.00}
    };

    printf("%-22s  m  I_ring      I_ring^(1/m)  PDI      E_arom(Eh)   Per-Atom Weights\n", "System");
    for (int c = 0; c < 4; ++c) {
        int n_at = 2 * cases[c].n_ring - (cases[c].is_pyr ? 1 : 0);
        double Z[24], xyz[72];
        build_ring(cases[c].n_ring, cases[c].is_pyr, cases[c].r1, cases[c].r2, cases[c].z_alt, Z, xyz);
        double e_scf = 0.0;
        aim_wfn *wfn = aim_wfn_from_geometry(ctx, n_at, Z, xyz, 0, 0, &e_scf);
        if (!wfn) {
            fprintf(stderr, "SCF failed on %s\n", cases[c].label);
            aim_ctx_destroy(ctx);
            return 1;
        }
        aim_ring_aromaticity rings[4] = {0};
        int32_t nr = 0;
        if (aim_compute_aromaticity(ctx, wfn, 4, rings, &nr) != AIM_OK || nr < 1) {
            fprintf(stderr, "Aromaticity analysis failed on %s\n", cases[c].label);
            aim_ring_aromaticity_free(4, rings);
            aim_wfn_destroy(wfn);
            aim_ctx_destroy(ctx);
            return 1;
        }
        printf("%-22s %2d  %+.6f  %.6f      %7.4f  %+.6f  [",
               cases[c].label, (int)rings[0].n_members, rings[0].I_ring, rings[0].I_ring_norm,
               rings[0].PDI, rings[0].E_arom_total);
        for (int32_t p = 0; p < rings[0].n_members; ++p) {
            printf("%s%.3f", p ? "," : "", rings[0].per_atom_weight[p]);
        }
        printf("]\n");
        aim_ring_aromaticity_free(4, rings);
        aim_wfn_destroy(wfn);
    }

    aim_ctx_destroy(ctx);
    return 0;
}
