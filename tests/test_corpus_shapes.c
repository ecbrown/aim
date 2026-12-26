/* Every molecule of the corpus has the point group of its equilibrium structure, held to 1e-8 bohr. The alkanes are staggered and
 * all-trans (ethane D3d, propane C2v, butane C2h): every bond has its tabulated length, every angle at a carbon is tetrahedral, and every
 * H-C-C-X dihedral is 60 or 180 degrees.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static void diff(const double *a, const double *b, double v[3]) { for (int q = 0; q < 3; ++q) v[q] = a[q] - b[q]; }
static double dot(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

int main(void)
{
    static const struct { const char *slug, *group; } groups[] = {
        {"H2", "Dinfh"}, {"N2", "Dinfh"}, {"CO", "Cinfv"}, {"HF", "Cinfv"}, {"HCl", "Cinfv"}, {"LiH", "Cinfv"}, {"BeH2", "Dinfh"},
        {"BH3", "D3h"}, {"CH4", "Td"}, {"NH3", "C3v"}, {"H2O", "C2v"}, {"CO2", "Dinfh"}, {"CS2", "Dinfh"}, {"OCS", "Cinfv"},
        {"N2O", "Cinfv"}, {"HCN", "Cinfv"}, {"HNC", "Cinfv"}, {"C2H2", "Dinfh"}, {"C2H4", "D2h"}, {"C2H6", "D3d"}, {"H2CO", "C2v"},
        {"C3H8", "C2v"}, {"n-C4H10", "C2h"}, {"C6H6", "D6h"}, {"Li2", "Dinfh"}, {"Na2", "Dinfh"}, {"LiF", "Cinfv"}, {"NaCl", "Cinfv"},
        {"F2", "Dinfh"}, {"OH-", "Cinfv"}, {"NH4+", "Td"}, {"H3O+", "C3v"}, {"CN-", "Cinfv"}, {"HCO+", "Cinfv"}};
    int bad = 0, seen = 0;
    for (int32_t i = 0; i < aim_corpus_count(); ++i) {
        aim_corpus_entry_spec s;
        if (aim_corpus_get(i, &s) != AIM_OK) { ++bad; continue; }
        const double *x = s.coordinates_bohr;
        const int32_t n = s.n_atoms;
        size_t e = 0;
        while (e < sizeof(groups) / sizeof(groups[0]) && strcmp(s.slug, groups[e].slug) != 0) ++e;
        aim_sym_group g;
        memset(&g, 0, sizeof(g));
        const int32_t rc = aim_sym_detect_atoms(s.nuclear_charges, NULL, NULL, NULL, n, x, 1e-8, 1e-8, &g);
        const char *group = e < sizeof(groups) / sizeof(groups[0]) ? groups[e].group : "no group in the table of this test";
        if (rc != AIM_OK || strcmp(g.schoenflies, group) != 0) {
            fprintf(stderr, "FAIL %s: point group %s of %d operations (rc %d), expected %s\n", s.slug, g.schoenflies, (int)g.n_ops, (int)rc, group);
            ++bad;
        }
        aim_sym_group_free(&g);
        const int32_t n_c = !strcmp(s.slug, "C2H6") ? 2 : !strcmp(s.slug, "C3H8") ? 3 : !strcmp(s.slug, "n-C4H10") ? 4 : 0;
        if (!n_c) continue;
        ++seen;
        int n_dihedral = 0;
        for (int32_t c = 0; c < n_c; ++c) {
            int32_t nb[16];
            int m = 0;
            for (int32_t a = 0; a < n; ++a) {
                double v[3];
                diff(x + 3 * a, x + 3 * c, v);
                const double d = sqrt(dot(v, v)), bond = a < n_c ? 2.89 : 2.06;
                if (a == c || d > 3.2) continue;
                if (fabs(d - bond) > 1e-12) { fprintf(stderr, "FAIL %s: bond %d-%d of %.12f bohr\n", s.slug, (int)c, (int)a, d); ++bad; }
                nb[m++] = a;
            }
            if (m != 4) { fprintf(stderr, "FAIL %s: carbon %d has %d neighbours\n", s.slug, (int)c, m); ++bad; continue; }
            for (int p = 0; p < 4; ++p)
                for (int q = 0; q < p; ++q) {
                    double u[3], v[3];
                    diff(x + 3 * nb[p], x + 3 * c, u);
                    diff(x + 3 * nb[q], x + 3 * c, v);
                    if (fabs(dot(u, v) / sqrt(dot(u, u) * dot(v, v)) + 1.0 / 3.0) > 1e-12) {
                        fprintf(stderr, "FAIL %s: the angle %d-%d-%d is not tetrahedral\n", s.slug, (int)nb[p], (int)c, (int)nb[q]);
                        ++bad;
                    }
                }
            /* the bond to the next carbon: the substituents of its two ends */
            if (c + 1 >= n_c) continue;
            double axis[3];
            diff(x + 3 * (c + 1), x + 3 * c, axis);
            const double a2 = dot(axis, axis);
            for (int p = 0; p < 4; ++p) {
                if (nb[p] == c + 1) continue;
                double u[3];
                diff(x + 3 * nb[p], x + 3 * c, u);
                const double ua = dot(u, axis) / a2;
                for (int q = 0; q < 3; ++q) u[q] -= ua * axis[q];
                for (int32_t b = 0; b < n; ++b) {
                    double v[3];
                    diff(x + 3 * b, x + 3 * (c + 1), v);
                    if (b == c || b == c + 1 || dot(v, v) > 3.2 * 3.2) continue;
                    const double va = dot(v, axis) / a2;
                    for (int q = 0; q < 3; ++q) v[q] -= va * axis[q];
                    const double cosine = dot(u, v) / sqrt(dot(u, u) * dot(v, v));
                    ++n_dihedral;
                    if (fabs(cosine - 0.5) > 1e-12 && fabs(cosine + 1.0) > 1e-12) {
                        fprintf(stderr, "FAIL %s: the dihedral %d-%d-%d-%d is %.4f degrees\n", s.slug, (int)nb[p], (int)c, (int)(c + 1), (int)b,
                                acos(fmax(-1.0, fmin(1.0, cosine))) * 180.0 / 3.14159265358979323846);
                        ++bad;
                    }
                }
            }
        }
        if (n_dihedral != 9 * (n_c - 1)) { fprintf(stderr, "FAIL %s: %d dihedrals\n", s.slug, n_dihedral); ++bad; }
    }
    if (seen != 4) { fprintf(stderr, "FAIL: %d alkane entries, expected 4 (ethane is in two classes)\n", seen); ++bad; }
    if (!bad) puts("corpus shapes: every molecule has its point group; the alkanes are tetrahedral and staggered at every bond");
    return bad != 0;
}
