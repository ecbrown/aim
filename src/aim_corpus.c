/*
 * aim_corpus.c — Five-Class Classic AIM Literature Benchmark Corpus
 *                (Bader, Laidig, Keith, & Oviedo Revisited)
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/observables.h"

#include <ctype.h>
#include <stdarg.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct aim_corpus_def {
    int32_t     corpus_class;
    int32_t     n_atoms;
    int32_t     net_charge;
    int32_t     multiplicity;
    int32_t     expected_nna;
    const char *slug;
    const char *formula;
    const char *focus_note;
    double      Z[16];
    double      xyz[48];
} aim_corpus_def;

static int aim_corpus_strieq(const char *a, const char *b)
{
    if (!a || !b) return 0;
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
        ++a;
        ++b;
    }
    return *a == '\0' && *b == '\0';
}

/* Tetrahedral, staggered, all-trans alkanes in bohr (r_CC=2.89, r_CH=2.06): ethane D3d, propane C2v, butane C2h.
 * Carbon backbone sits in the yz plane; interior -CH2- atoms precede terminal methyls cleanly:
 *   n_c=2 -> C2H6   (8 atoms):  C1..C2, H1a..c, H2a..c
 *   n_c=3 -> C3H8   (11 atoms): C1..C3, H1a..c(3..5), H2a..b(6..7), H3a..c(8..10)
 *   n_c=4 -> C4H10  (14 atoms): C1..C4, H1a..c(4..6), H2a..b(7..8), H3a..b(9..10), H4a..c(11..13) */
static void aim_corpus_fill_alkane(int32_t n_c, double Z[16], double xyz[48])
{
    const double r_cc = 2.89;
    const double r_ch = 2.06;
    const double inv_sqrt3 = 0.57735026918962576; /* 1 / sqrt(3) */
    const double sqrt_2_3 = 0.81649658092772603;  /* sqrt(2 / 3) */
    const double dy = r_cc * inv_sqrt3;
    const double dz = r_cc * sqrt_2_3;
    double c_pts[4][3];

    memset(Z, 0, 16u * sizeof(double));
    memset(xyz, 0, 48u * sizeof(double));
    for (int32_t k = 0; k < n_c; ++k) {
        double y = (k & 1) ? (0.5 * dy) : (-0.5 * dy);
        double z = ((double)k - 0.5 * (double)(n_c - 1)) * dz;
        c_pts[k][0] = 0.0;
        c_pts[k][1] = y;
        c_pts[k][2] = z;
        Z[k] = 6.0;
        xyz[3 * k + 0] = c_pts[k][0];
        xyz[3 * k + 1] = c_pts[k][1];
        xyz[3 * k + 2] = c_pts[k][2];
    }

    int32_t idx = n_c;
    for (int32_t k = 0; k < n_c; ++k) {
        if (k == 0 || k == n_c - 1) {
            /* Terminal methyl: u points along bonded C-C toward neighbor */
            int32_t nbr = (k == 0) ? 1 : (n_c - 2);
            double u[3] = {
                c_pts[nbr][0] - c_pts[k][0],
                c_pts[nbr][1] - c_pts[k][1],
                c_pts[nbr][2] - c_pts[k][2]
            };
            double un = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]);
            u[0] /= un; u[1] /= un; u[2] /= un;
            /* The first hydrogen lies in the plane of the carbons (yz), anti to the next bond of the chain; the other two follow at
             * +-120 degrees. In ethane, which has no next bond, the hydrogen of one end is anti to the hydrogen of the other. */
            double t0[3], t1[3] = {1.0, 0.0, 0.0};
            const int32_t next = (k == 0) ? 2 : (n_c - 3);
            for (int d = 0; d < 3; ++d) t0[d] = (n_c > 2) ? c_pts[nbr][d] - c_pts[next][d] : (k == 0 ? 1.0 : -1.0) * (d == 1 ? 1.0 : 0.0);
            const double along = t0[0] * u[0] + t0[1] * u[1] + t0[2] * u[2];
            for (int d = 0; d < 3; ++d) t0[d] -= along * u[d];
            const double tn = sqrt(t0[0] * t0[0] + t0[1] * t0[1] + t0[2] * t0[2]);
            for (int d = 0; d < 3; ++d) t0[d] /= tn;
            for (int m = 0; m < 3; ++m) {
                double ang = (AIM_TWO_PI * (double)m) / 3.0;
                double ca = cos(ang), sa = sin(ang);
                double dir[3];
                for (int d = 0; d < 3; ++d) {
                    dir[d] = (-1.0 / 3.0) * u[d] + (2.0 * sqrt(2.0) / 3.0) * (ca * t0[d] + sa * t1[d]);
                }
                Z[idx] = 1.0;
                for (int d = 0; d < 3; ++d) xyz[3 * idx + d] = c_pts[k][d] + r_ch * dir[d];
                ++idx;
            }
        } else {
            /* Interior -CH2-: bisector in yz plane points opposite to bonded neighbors */
            double bdir = (k & 1) ? 1.0 : -1.0; /* C at +0.5*dy has bisector pointing +y */
            double hx = r_ch * sqrt_2_3;
            double hy = r_ch * inv_sqrt3 * bdir;
            Z[idx] = 1.0;
            xyz[3 * idx + 0] = c_pts[k][0] + hx;
            xyz[3 * idx + 1] = c_pts[k][1] + hy;
            xyz[3 * idx + 2] = c_pts[k][2];
            ++idx;
            Z[idx] = 1.0;
            xyz[3 * idx + 0] = c_pts[k][0] - hx;
            xyz[3 * idx + 1] = c_pts[k][1] + hy;
            xyz[3 * idx + 2] = c_pts[k][2];
            ++idx;
        }
    }
}

static void aim_corpus_build_catalog_item(int32_t index, aim_corpus_entry_spec *out)
{
#define AIM_CORPUS_CH4_T (2.05 * 0.57735026918962576)
#define AIM_CORPUS_NH4_T (1.94 * 0.57735026918962576)
#define AIM_CORPUS_BZ_C 2.639
#define AIM_CORPUS_BZ_H (2.639 + 2.049)

    static const aim_corpus_def defs[36] = {
        /* Class 1 (0..10): Closed-shell diatomics & hydrides */
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 2, 0, 1, 0, "H2", "H2",
         "Covalent homonuclear diatomic (Zero-ODE 2D IAS & BIE)",
         {1, 1}, {0, 0, -0.70,  0, 0, 0.70}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 2, 0, 1, 0, "N2", "N2",
         "Triple-bond homonuclear diatomic (shared-shell IAS)",
         {7, 7}, {0, 0, -1.035,  0, 0, 1.035}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 2, 0, 1, 0, "CO", "CO",
         "Polar triple-bond diatomic (curved IAS + Punctured-Maxwell BIE)",
         {6, 8}, {0, 0, 0.0,  0, 0, 2.13}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 2, 0, 1, 0, "HF", "HF",
         "Strongly polar hydride (curved IAS + Zero-ODE Gauss-Maxwell flux)",
         {9, 1}, {0, 0, 0.0,  0, 0, 1.73}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 2, 0, 1, 0, "HCl", "HCl",
         "Third-row polar hydride (Cl auto-basis + curved IAS flux)",
         {17, 1}, {0, 0, 0.0,  0, 0, 2.41}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 2, 0, 1, 0, "LiH", "LiH",
         "Ionic hydride (charge transfer + dipole polarizability)",
         {3, 1}, {0, 0, 0.0,  0, 0, 3.01}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 3, 0, 1, 0, "BeH2", "BeH2",
         "Linear polar alkaline-earth hydride (Lagrangian closure)",
         {4, 1, 1}, {0, 0, 0.0,  0, 0, -2.51,  0, 0, 2.51}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 4, 0, 1, 0, "BH3", "BH3",
         "Trigonal planar electron-deficient hydride",
         {5, 1, 1, 1},
         {0, 0, 0,  2.25, 0, 0,  -1.125, 1.9485571585, 0,  -1.125, -1.9485571585, 0}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 5, 0, 1, 0, "CH4", "CH4",
         "Tetrahedral saturated hydride baseline",
         {6, 1, 1, 1, 1},
         {0, 0, 0,  1.18356805, 1.18356805, 1.18356805,  1.18356805, -1.18356805, -1.18356805,
          -1.18356805, 1.18356805, -1.18356805,  -1.18356805, -1.18356805, 1.18356805}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 4, 0, 1, 0, "NH3", "NH3",
         "Trigonal pyramidal hydride with VSCC lone-pair",
         {7, 1, 1, 1},
         {0, 0, 0,  1.774, 0, -0.715,  -0.887, 1.536329066313594, -0.715,  -0.887, -1.536329066313594, -0.715}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 3, 0, 1, 0, "H2O", "H2O",
         "Bent triatomic hydride (energy closure & polarizability)",
         {8, 1, 1}, {0, 0, 0,  0, 1.43, 1.11,  0, -1.43, 1.11}},

        /* Class 2 (11..20): Cumulenes, carbonyls, & multiple bonds */
        {AIM_CORPUS_CLASS_MULTIPLE_BONDS, 3, 0, 1, 0, "CO2", "CO2",
         "Linear cumulene C=O multiple bond",
         {6, 8, 8}, {0, 0, 0,  0, 0, -2.19,  0, 0, 2.19}},
        {AIM_CORPUS_CLASS_MULTIPLE_BONDS, 3, 0, 1, 0, "CS2", "CS2",
         "Third-row linear C=S chalcogenide",
         {6, 16, 16}, {0, 0, 0,  0, 0, -2.935,  0, 0, 2.935}},
        {AIM_CORPUS_CLASS_MULTIPLE_BONDS, 3, 0, 1, 0, "OCS", "OCS",
         "Asymmetric carbonyl sulfide dipole & bond-dipole partition",
         {6, 8, 16}, {0, 0, 0,  0, 0, -2.185,  0, 0, 2.950}},
        {AIM_CORPUS_CLASS_MULTIPLE_BONDS, 3, 0, 1, 0, "N2O", "N2O",
         "Asymmetric linear nitrous oxide",
         {7, 7, 8}, {0, 0, -2.13,  0, 0, 0.0,  0, 0, 2.24}},
        {AIM_CORPUS_CLASS_MULTIPLE_BONDS, 3, 0, 1, 0, "HCN", "HCN",
         "Nitrile triple-bond isomer",
         {1, 6, 7}, {0, 0, -2.01,  0, 0, 0.0,  0, 0, 2.18}},
        {AIM_CORPUS_CLASS_MULTIPLE_BONDS, 3, 0, 1, 0, "HNC", "HNC",
         "Isonitrile isomer comparison vs HCN",
         {1, 7, 6}, {0, 0, -1.88,  0, 0, 0.0,  0, 0, 2.21}},
        {AIM_CORPUS_CLASS_MULTIPLE_BONDS, 4, 0, 1, 0, "C2H2", "C2H2",
         "Cylindrical triple-bond acetylene (zero BCP ellipticity)",
         {6, 6, 1, 1}, {0, 0, -1.137,  0, 0, 1.137,  0, 0, -3.145,  0, 0, 3.145}},
        {AIM_CORPUS_CLASS_MULTIPLE_BONDS, 6, 0, 1, 0, "C2H4", "C2H4",
         "Planar double-bond ethylene (large C=C BCP pi ellipticity)",
         {6, 6, 1, 1, 1, 1},
         {0, 0, -1.258,  0, 0, 1.258,
          0, 1.755, -2.318,  0, -1.755, -2.318,  0, 1.755, 2.318,  0, -1.755, 2.318}},
        {AIM_CORPUS_CLASS_MULTIPLE_BONDS, 8, 0, 1, 0, "C2H6", "C2H6",
         "Staggered single-bond ethane baseline (cylindrical C-C)",
         {6, 6, 1, 1, 1, 1, 1, 1}, {0}},
        {AIM_CORPUS_CLASS_MULTIPLE_BONDS, 4, 0, 1, 0, "H2CO", "H2CO",
         "Formaldehyde C=O carbonyl bond polarity & ellipticity",
         {6, 8, 1, 1}, {0, 0, 0,  0, 0, -2.28,  0, 1.77, 1.09,  0, -1.77, 1.09}},

        /* Class 3 (21..25): Homologous CH2 transferability series */
        {AIM_CORPUS_CLASS_CH2_TRANSFER, 5, 0, 1, 0, "CH4", "CH4",
         "Alkane C1 baseline for CH4 -> C2H6 -> C3H8 -> n-C4H10 transferability",
         {6, 1, 1, 1, 1},
         {0, 0, 0,  AIM_CORPUS_CH4_T, AIM_CORPUS_CH4_T, AIM_CORPUS_CH4_T,
          AIM_CORPUS_CH4_T, -AIM_CORPUS_CH4_T, -AIM_CORPUS_CH4_T,
          -AIM_CORPUS_CH4_T, AIM_CORPUS_CH4_T, -AIM_CORPUS_CH4_T,
          -AIM_CORPUS_CH4_T, -AIM_CORPUS_CH4_T, AIM_CORPUS_CH4_T}},
        {AIM_CORPUS_CLASS_CH2_TRANSFER, 8, 0, 1, 0, "C2H6", "C2H6",
         "Alkane C2 baseline in CH2 transferability series",
         {6, 6, 1, 1, 1, 1, 1, 1}, {0}},
        {AIM_CORPUS_CLASS_CH2_TRANSFER, 11, 0, 1, 0, "C3H8", "C3H8",
         "Propane single interior -CH2- group additivity (N, G, E_BIE, alpha)",
         {6, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1}, {0}},
        {AIM_CORPUS_CLASS_CH2_TRANSFER, 14, 0, 1, 0, "n-C4H10", "n-C4H10",
         "All-trans n-butane twin interior -CH2- group additivity",
         {6, 6, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1}, {0}},
        {AIM_CORPUS_CLASS_CH2_TRANSFER, 12, 0, 1, 0, "C6H6", "C6H6",
         "Benzene D6h aromatic ring (6x CH unit + RCP ring critical point)",
         {6, 6, 6, 6, 6, 6, 1, 1, 1, 1, 1, 1},
         {AIM_CORPUS_BZ_C, 0, 0,  0.5 * AIM_CORPUS_BZ_C, 0.86602540378 * AIM_CORPUS_BZ_C, 0,
          -0.5 * AIM_CORPUS_BZ_C, 0.86602540378 * AIM_CORPUS_BZ_C, 0,  -AIM_CORPUS_BZ_C, 0, 0,
          -0.5 * AIM_CORPUS_BZ_C, -0.86602540378 * AIM_CORPUS_BZ_C, 0,
          0.5 * AIM_CORPUS_BZ_C, -0.86602540378 * AIM_CORPUS_BZ_C, 0,
          AIM_CORPUS_BZ_H, 0, 0,  0.5 * AIM_CORPUS_BZ_H, 0.86602540378 * AIM_CORPUS_BZ_H, 0,
          -0.5 * AIM_CORPUS_BZ_H, 0.86602540378 * AIM_CORPUS_BZ_H, 0,  -AIM_CORPUS_BZ_H, 0, 0,
          -0.5 * AIM_CORPUS_BZ_H, -0.86602540378 * AIM_CORPUS_BZ_H, 0,
          0.5 * AIM_CORPUS_BZ_H, -0.86602540378 * AIM_CORPUS_BZ_H, 0}},

        /* Class 4 (26..30): Non-nuclear attractors & ionic/charge-shift classics */
        {AIM_CORPUS_CLASS_NNA_IONIC, 2, 0, 1, 1, "Li2", "Li2",
         "Midpoint (3,-3) non-nuclear attractor (separate NNA basin + Punctured-Maxwell BIE)",
         {3, 3}, {0, 0, -2.5255,  0, 0, 2.5255}},
        {AIM_CORPUS_CLASS_NNA_IONIC, 2, 0, 1, 0, "Na2", "Na2",
         "Third-row alkali dimer, a closure case: its midpoint NNA is a compact-basis feature (a BCP in 6-31G* and cc-pVDZ)",
         {11, 11}, {0, 0, -2.909,  0, 0, 2.909}},
        {AIM_CORPUS_CLASS_NNA_IONIC, 2, 0, 1, 0, "LiF", "LiF",
         "Closed-shell ionic pair (sharp cation/anion BIE transfer)",
         {3, 9}, {0, 0, 0.0,  0, 0, 2.95}},
        {AIM_CORPUS_CLASS_NNA_IONIC, 2, 0, 1, 0, "NaCl", "NaCl",
         "Third-row closed-shell ionic halide",
         {11, 17}, {0, 0, 0.0,  0, 0, 4.46}},
        {AIM_CORPUS_CLASS_NNA_IONIC, 2, 0, 1, 0, "F2", "F2",
         "Prototypical charge-shift bond (del^2 rho_BCP > 0 despite covalent binding)",
         {9, 9}, {0, 0, -1.34,  0, 0, 1.34}},

        /* Class 5 (31..35): Charged ions (origin-dependence testbed) */
        {AIM_CORPUS_CLASS_CHARGED_IONS, 2, -1, 1, 0, "OH-", "OH-",
         "Anionic diatomic: response refused in the compact basis (RHF sigma8 pi2, null mode)",
         {8, 1}, {0, 0, 0.0,  0, 0, 1.83}},
        {AIM_CORPUS_CLASS_CHARGED_IONS, 5, +1, 1, 0, "NH4+", "NH4+",
         "Tetrahedral ammonium cation origin-invariance testbed",
         {7, 1, 1, 1, 1},
         {0, 0, 0,  AIM_CORPUS_NH4_T, AIM_CORPUS_NH4_T, AIM_CORPUS_NH4_T,
          AIM_CORPUS_NH4_T, -AIM_CORPUS_NH4_T, -AIM_CORPUS_NH4_T,
          -AIM_CORPUS_NH4_T, AIM_CORPUS_NH4_T, -AIM_CORPUS_NH4_T,
          -AIM_CORPUS_NH4_T, -AIM_CORPUS_NH4_T, AIM_CORPUS_NH4_T}},
        {AIM_CORPUS_CLASS_CHARGED_IONS, 4, +1, 1, 0, "H3O+", "H3O+",
         "Hydronium cation origin-invariance testbed",
         {8, 1, 1, 1},
         {0, 0, 0,  1.748, 0, -0.575,  -0.874, 1.5138124058151987, -0.575,  -0.874, -1.5138124058151987, -0.575}},
        {AIM_CORPUS_CLASS_CHARGED_IONS, 2, -1, 1, 0, "CN-", "CN-",
         "Cyanide anion origin-invariance testbed",
         {6, 7}, {0, 0, 0.0,  0, 0, 2.22}},
        {AIM_CORPUS_CLASS_CHARGED_IONS, 3, +1, 1, 0, "HCO+", "HCO+",
         "Formyl cation 3-center: response refused in the compact basis (RHF breaks the pi symmetry)",
         {1, 6, 8}, {0, 0, -2.06,  0, 0, 0.0,  0, 0, 2.09}}
    };

#undef AIM_CORPUS_CH4_T
#undef AIM_CORPUS_NH4_T
#undef AIM_CORPUS_BZ_C
#undef AIM_CORPUS_BZ_H

    memset(out, 0, sizeof(*out));
    const aim_corpus_def *d = &defs[index];
    out->index = index;
    out->corpus_class = d->corpus_class;
    out->n_atoms = d->n_atoms;
    out->net_charge = d->net_charge;
    out->multiplicity = d->multiplicity;
    out->expected_nna = d->expected_nna;
    snprintf(out->slug, sizeof(out->slug), "%s", d->slug);
    snprintf(out->formula, sizeof(out->formula), "%s", d->formula);
    snprintf(out->focus_note, sizeof(out->focus_note), "%s", d->focus_note);

    if (strcmp(d->slug, "C2H6") == 0) {
        aim_corpus_fill_alkane(2, out->nuclear_charges, out->coordinates_bohr);
    } else if (strcmp(d->slug, "C3H8") == 0) {
        aim_corpus_fill_alkane(3, out->nuclear_charges, out->coordinates_bohr);
    } else if (strcmp(d->slug, "n-C4H10") == 0) {
        aim_corpus_fill_alkane(4, out->nuclear_charges, out->coordinates_bohr);
    } else {
        memcpy(out->nuclear_charges, d->Z, (size_t)d->n_atoms * sizeof(double));
        memcpy(out->coordinates_bohr, d->xyz, 3u * (size_t)d->n_atoms * sizeof(double));
    }
}

int32_t aim_corpus_count(void)
{
    return 36;
}

int32_t aim_corpus_get(int32_t index, aim_corpus_entry_spec *spec_out)
{
    if (!spec_out || index < 0 || index >= 36) return AIM_ERR_ARG;
    aim_corpus_build_catalog_item(index, spec_out);
    return AIM_OK;
}

int32_t aim_corpus_find(const char *slug, int32_t corpus_class_opt, aim_corpus_entry_spec *spec_out)
{
    if (!slug || !*slug || !spec_out || corpus_class_opt < 0 || corpus_class_opt > 5) return AIM_ERR_ARG;
    for (int32_t i = 0; i < 36; ++i) {
        aim_corpus_entry_spec s;
        aim_corpus_build_catalog_item(i, &s);
        if (corpus_class_opt != 0 && s.corpus_class != corpus_class_opt) continue;
        if (aim_corpus_strieq(s.slug, slug) || aim_corpus_strieq(s.formula, slug)) {
            *spec_out = s;
            return AIM_OK;
        }
    }
    return AIM_ERR_ARG;
}

/* Standard 6-31G(d) Li shells preserve the physical midpoint (3,-3) non-nuclear attractor in Li2. */
static aim_wfn *aim_corpus_build_li2(
    aim_ctx *ctx, const double Z[2], const double xyz[6],
    const double field_opt[3], double *scf_energy_out)
{
    static const int32_t sh_l_atom[6] = {0, 0, 1, 0, 1, 2};
    static const int32_t sh_n_atom[6] = {6, 3, 3, 1, 1, 1};
    static const double exps_atom[15] = {
        642.41892, 96.798515, 22.091121, 6.2010703, 1.9351177, 0.6367358,
        2.3249184, 0.6324306, 0.0790534,
        2.3249184, 0.6324306, 0.0790534,
        0.0359620,
        0.0359620,
        0.2000000
    };
    static const double cfs_atom[15] = {
        0.0021426, 0.0162089, 0.0773156, 0.2457860, 0.4701890, 0.3454708,
        -0.0350917, -0.1912328, 1.0839878,
        0.0089415,  0.1410095, 0.9453637,
        1.0,
        1.0,
        1.0
    };
    int32_t sh_a[12], sh_l[12], sh_n[12];
    double exps[30], cfs[30];
    for (int a = 0; a < 2; ++a) {
        for (int s = 0; s < 6; ++s) {
            sh_a[6 * a + s] = a;
            sh_l[6 * a + s] = sh_l_atom[s];
            sh_n[6 * a + s] = sh_n_atom[s];
        }
        memcpy(exps + 15 * a, exps_atom, sizeof(exps_atom));
        memcpy(cfs + 15 * a, cfs_atom, sizeof(cfs_atom));
    }
    return aim_wfn_scf_shells_field(
        ctx, 2, Z, xyz, 12, sh_a, sh_l, sh_n, exps, cfs, 0, 1, 0, 1, field_opt, scf_energy_out);
}

/* In the compact built-in basis (a code-test basis) the cylindrical RHF state of these entries is a saddle of the orbital energy
 * with a symmetry-broken minimum below it (PySCF stability analysis, mEh below the cylindrical state: N2 14.6, CO2 116.5, N2O 73.3,
 * HCN 70.6, C2H2 8.6, H2CO 18.0, CN- 12.5, LiF 221.6; HNC's lowest state is itself broken, 260.4 below its symmetric state; CO 19.1
 * and HCO+ 19.1 as well; CONVENTIONS.md, Section 5, Molecular Auto Mode). The fixtures that partition a density or take a response
 * on the symmetric density ask for that state by name: AIM_SCF_TARGET_FULL_GROUP, flagged by the SCF as the symmetric stationary
 * state that was asked for and not the lowest. HF, OH- and HCO+ stay on the lowest state, which breaks the symmetry, as their
 * tests describe, and so does CO (the state of examples/example_keith_bader_revisited.c). OCS is not in the list: it takes the lowest,
 * a broken minimum (56.7 mEh below its cylindrical state), whose response the evaluation refuses with the named null mode. (Its
 * full-group target was refused until 1.1.1, status 2: the 592 rotations of its symmetry-preserving tangent were above a cap of 512;
 * it returns its cylindrical state, E = -492.8779387750 Ha, from 1.1.1; CONVENTIONS.md, Section 9, the open-shell C20 item.) */
static int aim_corpus_wants_symmetric_state(const char *slug)
{
    static const char *const names[] = {"N2", "CO2", "N2O", "HCN", "HNC", "C2H2", "H2CO", "CN-", "LiF"};
    for (size_t k = 0; k < sizeof(names) / sizeof(names[0]); ++k)
        if (strcmp(slug, names[k]) == 0) return 1;
    return 0;
}

/* The entry in a named Gaussian basis (basis_name_opt, as aim_wfn_from_geometry_basis_field takes it: sto-3g, cc-pvdz, aug-cc-pvdz,
 * 6-31g**, ...; an element is supported only where the catalog has an entry, and cc-pvdz has H to Ne), or in the compact built-in
 * basis of aim_wfn_from_geometry (NULL or an empty name: the entry as aim_corpus_build_wfn builds it, with its own shells for Li2 and
 * the named full-group state of the entries of aim_corpus_wants_symmetric_state). In a standard basis the closed-shell state of every
 * entry of the corpus that has elements the catalog covers is the stable lowest one (PySCF, CONVENTIONS.md, Section 9, item 18), so
 * the lowest state is the state. */
aim_wfn *aim_corpus_build_wfn_basis(
    aim_ctx *ctx,
    int32_t index,
    const char *basis_name_opt,
    const double shift_bohr_opt[3],
    const double electric_field_opt[3],
    double *scf_energy_out)
{
    aim_corpus_entry_spec spec;
    if (aim_corpus_get(index, &spec) != AIM_OK) return NULL;
    if (shift_bohr_opt && !aim_all_finite(shift_bohr_opt, 3)) return NULL;
    if (electric_field_opt && !aim_all_finite(electric_field_opt, 3)) return NULL;
    if (shift_bohr_opt) {
        for (int32_t a = 0; a < spec.n_atoms; ++a) {
            for (int d = 0; d < 3; ++d) spec.coordinates_bohr[3 * a + d] += shift_bohr_opt[d];
        }
    }
    if (basis_name_opt && *basis_name_opt) {
        return aim_wfn_from_geometry_basis_field(
            ctx, spec.n_atoms, spec.nuclear_charges, spec.coordinates_bohr,
            spec.net_charge, spec.multiplicity, basis_name_opt, electric_field_opt, scf_energy_out);
    }
    if (strcmp(spec.slug, "Li2") == 0) {
        return aim_corpus_build_li2(ctx, spec.nuclear_charges, spec.coordinates_bohr,
                                    electric_field_opt, scf_energy_out);
    }
    if (aim_corpus_wants_symmetric_state(spec.slug)) {
        aim_wfn *symmetric = aim_wfn_from_geometry_target_field(
            ctx, spec.n_atoms, spec.nuclear_charges, spec.coordinates_bohr,
            spec.net_charge, spec.multiplicity, AIM_SCF_TARGET_FULL_GROUP, electric_field_opt, scf_energy_out);
        if (symmetric || aim_sym_mode(ctx) == AIM_SYM_MODE_AUTO) return symmetric;
        /* the full-group state is certified under the group of the integrals; with the symmetry off (sym.mode=off or report,
         * --c1) there is none, and the lowest state is built, with its flag */
    }
    return aim_wfn_from_geometry_field(
        ctx, spec.n_atoms, spec.nuclear_charges, spec.coordinates_bohr,
        spec.net_charge, spec.multiplicity, electric_field_opt, scf_energy_out);
}

aim_wfn *aim_corpus_build_wfn(
    aim_ctx *ctx,
    int32_t index,
    const double shift_bohr_opt[3],
    const double electric_field_opt[3],
    double *scf_energy_out)
{
    return aim_corpus_build_wfn_basis(ctx, index, NULL, shift_bohr_opt, electric_field_opt, scf_energy_out);
}

/* The stages of an evaluation, for the progress observer of the context (aim_ctx_set_progress; silent when none is set): the phase
 * "corpus", the step the number of the stage of 7 (1 SCF, 2 critical points, 3 basin integration, 4 Zero-ODE, 5 electric
 * response, 6 response at the shifted geometry, 7 curvature), and a line of what has begun or ended, so that a long evaluation says
 * where it is. The integrators report their own phases ("topology", "basins") inside the stages. */
#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 3, 4)))
#endif
static void aim_corpus_stage(aim_ctx *ctx, int32_t stage, const char *fmt, ...)
{
    if (!ctx || !ctx->progress_fn) return;
    char buf[192];
    va_list ap;
    va_start(ap, fmt);
    (void)vsnprintf(buf, sizeof(buf), fmt, ap);
    va_end(ap);
    aim_report_progress(ctx, "corpus", (double)stage / 7.0, stage, 7, buf);
}

/* aim_corpus_evaluate_entry in the basis of aim_corpus_build_wfn_basis (NULL or an empty name: the compact basis, as ever). */
int32_t aim_corpus_evaluate_entry_basis(
    aim_ctx *ctx,
    int32_t index,
    const char *basis_name_opt,
    int32_t compute_bie,
    int32_t compute_zero_ode,
    int32_t compute_electric,
    int32_t verify_origin_shift,
    int32_t compute_bie_curvature,
    aim_corpus_entry_result *res_out)
{
    if (!res_out) return AIM_ERR_ARG;
    aim_corpus_entry_spec spec;
    if (aim_corpus_get(index, &spec) != AIM_OK) return AIM_ERR_ARG;

    memset(res_out, 0, sizeof(*res_out));
    res_out->index = spec.index;
    res_out->corpus_class = spec.corpus_class;
    res_out->n_atoms = spec.n_atoms;
    res_out->min_bcp_laplacian = NAN;
    res_out->max_bcp_laplacian = NAN;
    res_out->zero_ode_rms_zf_cos = NAN;
    res_out->zero_ode_N_elec = NAN;
    res_out->zero_ode_closure_N = NAN;
    res_out->sum_E_bie_ha = NAN;
    res_out->closure_residual_bie_ha = NAN;
    res_out->alpha_iso_mol_au = NAN;
    res_out->alpha_closure_err = NAN;
    res_out->max_origin_shift_basin_diff = NAN;
    res_out->mol_alpha_zz_from_scf = NAN;
    res_out->bie_internal_zz_curvature = NAN;

    const char *basis_label = (basis_name_opt && *basis_name_opt) ? basis_name_opt : "compact";
    aim_corpus_stage(ctx, 1, "SCF %s (%s basis, %d atoms): start", spec.slug, basis_label, (int)spec.n_atoms);
    aim_wfn *wfn = aim_corpus_build_wfn_basis(ctx, index, basis_name_opt, NULL, NULL, &res_out->scf_energy_ha);
    if (!wfn) {
        aim_corpus_stage(ctx, 1, "SCF %s: no wavefunction (the SCF did not converge or the basis has no entry)", spec.slug);
        return AIM_ERR_CONVERGE;
    }
    aim_corpus_stage(ctx, 1, "SCF %s: done, E=%.9f Ha, %.0f electrons, %d AOs", spec.slug, res_out->scf_energy_ha, aim_wfn_nelec(wfn),
                     (int)wfn->nao);
    res_out->n_electrons = aim_wfn_nelec(wfn);

    int32_t max_cps = 512 + 32 * spec.n_atoms;
    aim_cp *cps = calloc((size_t)max_cps, sizeof(aim_cp));
    if (!cps) { aim_wfn_destroy(wfn); return AIM_ERR_NOMEM; }
    aim_cp_search_report cp_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    aim_corpus_stage(ctx, 2, "critical points %s: start", spec.slug);
    int32_t rc = aim_search_critical_points(ctx, wfn, NULL, max_cps, cps, &cp_rep);
    aim_corpus_stage(ctx, 2, "critical points %s: done rc=%d, (n,b,r,c)=(%d,%d,%d,%d), %d rounds", spec.slug, (int)rc,
                     (int)cp_rep.counts_nbrc[0], (int)cp_rep.counts_nbrc[1], (int)cp_rep.counts_nbrc[2], (int)cp_rep.counts_nbrc[3],
                     (int)cp_rep.rounds);
    if (rc == AIM_OK || rc == AIM_ERR_CONVERGE) {
        memcpy(res_out->cp_counts_nbrc, cp_rep.counts_nbrc, sizeof(res_out->cp_counts_nbrc));
        res_out->cp_euler = cp_rep.euler;
        int first_bcp = 1;
        for (int32_t j = 0; j < cp_rep.n_written; ++j) {
            if (cps[j].type != AIM_CP_BOND) continue;
            double ell = (cps[j].hess_eig[1] < -1e-12) ? (cps[j].hess_eig[0] / cps[j].hess_eig[1] - 1.0) : 0.0;
            if (ell > res_out->max_bcp_ellipticity) res_out->max_bcp_ellipticity = ell;
            if (first_bcp || cps[j].laplacian < res_out->min_bcp_laplacian) res_out->min_bcp_laplacian = cps[j].laplacian;
            if (first_bcp || cps[j].laplacian > res_out->max_bcp_laplacian) res_out->max_bcp_laplacian = cps[j].laplacian;
            first_bcp = 0;
        }
    }
    free(cps);

    aim_density_basins_report drep;
    memset(&drep, 0, sizeof(drep));
    aim_basin_report basin_reports[16];
    memset(basin_reports, 0, sizeof(basin_reports));
    /* compute_bie: 1 the rays with the basin interaction energies, 0 the natural flow (the rays without the energies for an entry with a
     * non-nuclear attractor), 2 the rays without the energies for any entry (1.1.1) */
    const int energies = compute_bie == 1;
    const int ray_route = compute_bie != 0 || spec.expected_nna > 0;
    aim_corpus_stage(ctx, 3, "basin integration %s: start (%s%s)", spec.slug, ray_route ? "rays" : "natural flow",
                     energies ? " with the basin interaction energies" : "");
    if (ray_route) {
        double tol_n = compute_bie != 0 ? 1e-4 : 5e-4;
        double tol_e = 5e-3;
        rc = aim_integrate_density_basins_bie(ctx, wfn, NULL, tol_n, tol_e, 200000,
                                              energies ? 1 : 0, 16, res_out->basins, basin_reports, &drep);
    } else {
        rc = aim_integrate_density_basins(ctx, wfn, NULL, 1e-4, 0, 16,
                                          res_out->basins, NULL, &drep);
    }
    /* a row with no work is not a second integration: the image of its representative under an operation of the certified group
     * of the state (aim_integrate_density_basins_bie), or a nucleus that another basin holds */
    int32_t n_no_work = 0;
    for (int32_t b = 0; ray_route && b < drep.n_basins && b < 16; ++b)
        if (basin_reports[b].n_rays == 0 && basin_reports[b].n_points == 0) ++n_no_work;
    aim_corpus_stage(ctx, 3,
                     "basin integration %s: done rc=%d, %d basins (%d non-nuclear), %d unconverged, sum N closure %.2e, max |L| %.2e Ha, "
                     "%d without integration work (images by the certified symmetry, or held nuclei)",
                     spec.slug, (int)rc, (int)drep.n_basins, (int)drep.n_non_nuclear, (int)drep.n_unconverged_basins, drep.closure_residual,
                     drep.max_abs_L, (int)n_no_work);
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) {
        aim_wfn_destroy(wfn);
        return rc;
    }

    res_out->n_basins = drep.n_basins;
    res_out->n_non_nuclear = drep.n_non_nuclear;
    res_out->n_unconverged_basins = drep.n_unconverged_basins;
    res_out->sum_N = drep.sum_N;
    res_out->closure_residual_N = drep.closure_residual;
    res_out->sum_L_ha = drep.sum_L;
    res_out->max_abs_L_ha = drep.max_abs_L;

    if (energies && drep.n_basins > 0) {
        double sum_e = 0.0;
        for (int32_t b = 0; b < drep.n_basins; ++b) sum_e += res_out->basins[b].E_BIE;
        res_out->sum_E_bie_ha = sum_e;
        res_out->closure_residual_bie_ha = sum_e - res_out->scf_energy_ha;
    }

    if (compute_zero_ode && spec.n_atoms == 2 && drep.n_non_nuclear == 0 && drep.n_basins == 2) {
        int32_t cup = (spec.nuclear_charges[0] > spec.nuclear_charges[1]) ? 1 : 0;
        double d12 = hypot(
            hypot(spec.coordinates_bohr[3] - spec.coordinates_bohr[0],
                  spec.coordinates_bohr[4] - spec.coordinates_bohr[1]),
            spec.coordinates_bohr[5] - spec.coordinates_bohr[2]);
        aim_zero_ode_ias_result zr;
        aim_corpus_stage(ctx, 4, "Zero-ODE flux %s: start", spec.slug);
        int32_t zrc = aim_ias_gauss_maxwell_zero_ode(ctx, wfn, cup, 1 - cup, d12 + 3.8, 10, 2, &zr);
        aim_corpus_stage(ctx, 4, "Zero-ODE flux %s: done rc=%d", spec.slug, (int)zrc);
        if (zrc == AIM_OK) {
            res_out->zero_ode_rms_zf_cos = zr.rms_zero_flux_cos;
            res_out->zero_ode_N_elec = zr.N_elec;
            res_out->zero_ode_closure_N = zr.N_elec - res_out->basins[cup].N;
        }
    }

    aim_electric_response_report erep_cache;
    memset(&erep_cache, 0, sizeof(erep_cache)); /* a response that fails writes none of it; the stage lines read it */
    int have_erep_cache = 0;

    if (compute_electric) {
        aim_corpus_stage(ctx, 5, "electric response %s: start", spec.slug);
        int32_t erc = aim_eval_electric_response(ctx, wfn, 16,
                                                 res_out->electric_basins, NULL, &erep_cache);
        aim_corpus_stage(ctx, 5, "electric response %s: done rc=%d, %d basins, closure %.2e", spec.slug, (int)erc, (int)erep_cache.n_basins,
                         erep_cache.closure_error_alpha);
        if (erc != AIM_OK) { aim_wfn_destroy(wfn); return erc; }
        have_erep_cache = 1;
        res_out->alpha_iso_mol_au = erep_cache.alpha_iso_mol_exact;
        res_out->alpha_closure_err = erep_cache.closure_error_alpha;

        if (verify_origin_shift) {
            static const double shift[3] = {7.0, -5.0, 10.0};
            aim_corpus_stage(ctx, 6, "origin shift %s: SCF at the shifted geometry, start", spec.slug);
            aim_wfn *wsh = aim_corpus_build_wfn_basis(ctx, index, basis_name_opt, shift, NULL, NULL);
            if (!wsh) { aim_wfn_destroy(wfn); return AIM_ERR_CONVERGE; }
            aim_corpus_stage(ctx, 6, "origin shift %s: electric response at the shifted geometry, start", spec.slug);
            aim_electric_basin_result sbas[16];
            aim_electric_response_report srep;
            erc = aim_eval_electric_response(ctx, wsh, 16, sbas, NULL, &srep);
            aim_wfn_destroy(wsh);
            aim_corpus_stage(ctx, 6, "origin shift %s: done rc=%d", spec.slug, (int)erc);
            if (erc != AIM_OK) { aim_wfn_destroy(wfn); return erc; }
            double max_d = 0.0;
            if (srep.n_basins != erep_cache.n_basins) {
                max_d = INFINITY;
            } else {
                for (int32_t b = 0; b < erep_cache.n_basins; ++b) {
                    for (int k = 0; k < 9; ++k) {
                        double d = fabs(sbas[b].alpha_total[k] - res_out->electric_basins[b].alpha_total[k]);
                        if (d > max_d) max_d = d;
                    }
                }
            }
            res_out->max_origin_shift_basin_diff = max_d;
        }
    }

    if (compute_bie_curvature) {
        aim_corpus_stage(ctx, 7, "curvature %s: %s", spec.slug, have_erep_cache ? "from the response" : "response needed");
        if (!have_erep_cache) {
            int32_t erc = aim_eval_electric_response(ctx, wfn, 16,
                                                     res_out->electric_basins, NULL, &erep_cache);
            if (erc != AIM_OK) { aim_wfn_destroy(wfn); return erc; }
            have_erep_cache = 1;
        }
        res_out->mol_alpha_zz_from_scf = erep_cache.alpha_mol_exact[8];
        if (energies) {
            double sum_zz = 0.0;
            for (int32_t b = 0; b < erep_cache.n_basins && b < 16; ++b) {
                sum_zz += res_out->electric_basins[b].alpha_total[8];
            }
            res_out->bie_internal_zz_curvature = sum_zz;
        }
    }

    aim_wfn_destroy(wfn);
    aim_corpus_stage(ctx, 7, "evaluation %s: done", spec.slug);
    return AIM_OK;
}

int32_t aim_corpus_evaluate_entry(
    aim_ctx *ctx,
    int32_t index,
    int32_t compute_bie,
    int32_t compute_zero_ode,
    int32_t compute_electric,
    int32_t verify_origin_shift,
    int32_t compute_bie_curvature,
    aim_corpus_entry_result *res_out)
{
    return aim_corpus_evaluate_entry_basis(ctx, index, NULL, compute_bie, compute_zero_ode, compute_electric,
                                           verify_origin_shift, compute_bie_curvature, res_out);
}

static void aim_corpus_sum_subset(
    const aim_corpus_entry_result *er, int32_t n_idx, const int32_t *atom_ids,
    int has_bie, int has_elec, double *N_out, double *G_out, double *E_out, double *a_iso_out)
{
    double sN = 0.0, sG = 0.0, sE = 0.0, sA = 0.0;
    for (int32_t q = 0; q < n_idx; ++q) {
        int32_t aid = atom_ids[q];
        if (aid >= 0 && aid < er->n_basins) {
            sN += er->basins[aid].N;
            sG += er->basins[aid].G;
            if (has_bie) sE += er->basins[aid].E_BIE;
            if (has_elec) sA += er->electric_basins[aid].alpha_iso;
        }
    }
    *N_out = sN;
    *G_out = sG;
    if (has_bie) *E_out = sE;
    if (has_elec) *a_iso_out = sA;
}

int32_t aim_corpus_eval_ch2_transferability(
    aim_ctx *ctx,
    int32_t compute_bie,
    aim_ch2_transferability_report *rep_out)
{
    if (!rep_out) return AIM_ERR_ARG;
    memset(rep_out, 0, sizeof(*rep_out));

    aim_corpus_entry_spec s1, s2, s3, s4, sb;
    if (aim_corpus_find("CH4", AIM_CORPUS_CLASS_CH2_TRANSFER, &s1) != AIM_OK ||
        aim_corpus_find("C2H6", AIM_CORPUS_CLASS_CH2_TRANSFER, &s2) != AIM_OK ||
        aim_corpus_find("C3H8", AIM_CORPUS_CLASS_CH2_TRANSFER, &s3) != AIM_OK ||
        aim_corpus_find("n-C4H10", AIM_CORPUS_CLASS_CH2_TRANSFER, &s4) != AIM_OK ||
        aim_corpus_find("C6H6", AIM_CORPUS_CLASS_CH2_TRANSFER, &sb) != AIM_OK) {
        return AIM_ERR_ARG;
    }

    aim_corpus_entry_result *r = calloc(5u, sizeof(*r));
    if (!r) return AIM_ERR_NOMEM;
    const int32_t ids[5] = {s1.index, s2.index, s3.index, s4.index, sb.index};
    int32_t rc = AIM_OK;
    for (int k = 0; k < 5 && rc == AIM_OK; ++k) {
        rc = aim_corpus_evaluate_entry(ctx, ids[k], compute_bie, 0, 1, 0, 0, &r[k]);
    }
    if (rc != AIM_OK) {
        free(r);
        return rc;
    }

    rep_out->ch4_scf_ha = r[0].scf_energy_ha;
    rep_out->c2h6_scf_ha = r[1].scf_energy_ha;
    rep_out->c3h8_scf_ha = r[2].scf_energy_ha;
    rep_out->c4h10_scf_ha = r[3].scf_energy_ha;
    rep_out->c6h6_scf_ha = r[4].scf_energy_ha;

    double G_mol[5] = {0}, E_mol[5] = {0}, A_mol[5] = {0};
    for (int k = 0; k < 5; ++k) {
        for (int32_t b = 0; b < r[k].n_basins; ++b) {
            G_mol[k] += r[k].basins[b].G;
            if (compute_bie) E_mol[k] += r[k].basins[b].E_BIE;
            A_mol[k] += r[k].electric_basins[b].alpha_iso;
        }
    }

    /* C3H8 interior -CH2-: C2 (idx 1), H6, H7 (idx 6, 7) */
    const int32_t ch2_c3[3] = {1, 6, 7};
    aim_corpus_sum_subset(&r[2], 3, ch2_c3, compute_bie, 1,
                          &rep_out->c3h8_ch2_N, &rep_out->c3h8_ch2_G_ha,
                          &rep_out->c3h8_ch2_E_bie_ha, &rep_out->c3h8_ch2_alpha_iso);

    /* n-C4H10 twin interior -CH2- groups: {1,7,8} and {2,9,10} */
    const int32_t ch2_c4a[3] = {1, 7, 8};
    const int32_t ch2_c4b[3] = {2, 9, 10};
    double n4a = 0, g4a = 0, e4a = 0, a4a = 0, n4b = 0, g4b = 0, e4b = 0, a4b = 0;
    aim_corpus_sum_subset(&r[3], 3, ch2_c4a, compute_bie, 1, &n4a, &g4a, &e4a, &a4a);
    aim_corpus_sum_subset(&r[3], 3, ch2_c4b, compute_bie, 1, &n4b, &g4b, &e4b, &a4b);
    rep_out->c4h10_ch2_N = 0.5 * (n4a + n4b);
    rep_out->c4h10_ch2_G_ha = 0.5 * (g4a + g4b);
    rep_out->c4h10_ch2_E_bie_ha = compute_bie ? 0.5 * (e4a + e4b) : NAN;
    rep_out->c4h10_ch2_alpha_iso = 0.5 * (a4a + a4b);

    rep_out->diff_32_N = r[2].sum_N - r[1].sum_N;
    rep_out->diff_43_N = r[3].sum_N - r[2].sum_N;
    rep_out->diff_32_G_ha = G_mol[2] - G_mol[1];
    rep_out->diff_43_G_ha = G_mol[3] - G_mol[2];
    rep_out->diff_32_E_bie_ha = compute_bie ? (E_mol[2] - E_mol[1]) : NAN;
    rep_out->diff_43_E_bie_ha = compute_bie ? (E_mol[3] - E_mol[2]) : NAN;
    rep_out->diff_32_alpha_iso = A_mol[2] - A_mol[1];
    rep_out->diff_43_alpha_iso = A_mol[3] - A_mol[2];
    if (!compute_bie) {
        rep_out->c3h8_ch2_E_bie_ha = NAN;
        rep_out->c4h10_ch2_E_bie_ha = NAN;
    }

    const int32_t bz_ch[2] = {0, 6};
    aim_corpus_sum_subset(&r[4], 2, bz_ch, compute_bie, 1,
                          &rep_out->c6h6_ch_unit_N, &rep_out->c6h6_ch_unit_G_ha,
                          &rep_out->c6h6_ch_unit_E_bie_ha, &rep_out->c6h6_ch_unit_alpha_iso);
    if (!compute_bie) rep_out->c6h6_ch_unit_E_bie_ha = NAN;

    rep_out->transfer_spread_N = fabs(rep_out->c4h10_ch2_N - rep_out->c3h8_ch2_N);
    rep_out->transfer_spread_G_ha = fabs(rep_out->c4h10_ch2_G_ha - rep_out->c3h8_ch2_G_ha);
    rep_out->transfer_spread_alpha_iso = fabs(rep_out->c4h10_ch2_alpha_iso - rep_out->c3h8_ch2_alpha_iso);

    free(r);
    return AIM_OK;
}
