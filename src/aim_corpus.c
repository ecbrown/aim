/*
 * aim_corpus.c — Five-Class Classic AIM Literature Benchmark Corpus
 *                (Bader, Laidig, Keith, & Oviedo Revisited)
 *
 * Copyright (C) 2026 Eric Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim/observables.h"

#include <ctype.h>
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

/* Exact sp3 staggered all-trans alkane coordinates in bohr (r_CC=2.89, r_CH=2.06).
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
            /* Orthogonal frame in yz plane (t0) and +x (t1); flip y sign so staggered with inner C */
            double sgn_y = (k == 0) ? -1.0 : 1.0;
            double t0[3] = {0.0, sgn_y * u[2], -sgn_y * u[1]};
            double t1[3] = {1.0, 0.0, 0.0};
            /* Rotate t0 anti-aligned with next C-C staggered trans vector when k==0 or k==n_c-1 */
            if ((k == n_c - 1) && (n_c & 1)) { t0[1] = -t0[1]; t0[2] = -t0[2]; }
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
    static const double ch4_t = 2.05 * 0.57735026918962576;
    static const double nh4_t = 1.94 * 0.57735026918962576;
    static const double bz_c = 2.639;
    static const double bz_h = 2.639 + 2.049;

    static const aim_corpus_def defs[36] = {
        /* Class 1 (0..10): Closed-shell diatomics & hydrides */
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 2, 0, 1, 0, "H2", "H2",
         "Covalent homonuclear diatomic (Zero-ODE 2D IAS & IQA)",
         {1, 1}, {0, 0, -0.70,  0, 0, 0.70}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 2, 0, 1, 0, "N2", "N2",
         "Triple-bond homonuclear diatomic (shared-shell IAS)",
         {7, 7}, {0, 0, -1.035,  0, 0, 1.035}},
        {AIM_CORPUS_CLASS_DIATOMICS_HYDRIDES, 2, 0, 1, 0, "CO", "CO",
         "Polar triple-bond diatomic (curved IAS + Punctured-Maxwell IQA)",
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
         {0, 0, 0,  1.774, 0, -0.715,  -0.887, 1.536329, -0.715,  -0.887, -1.536329, -0.715}},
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
         {0, 0, 0,  ch4_t, ch4_t, ch4_t,  ch4_t, -ch4_t, -ch4_t,
          -ch4_t, ch4_t, -ch4_t,  -ch4_t, -ch4_t, ch4_t}},
        {AIM_CORPUS_CLASS_CH2_TRANSFER, 8, 0, 1, 0, "C2H6", "C2H6",
         "Alkane C2 baseline in CH2 transferability series",
         {6, 6, 1, 1, 1, 1, 1, 1}, {0}},
        {AIM_CORPUS_CLASS_CH2_TRANSFER, 11, 0, 1, 0, "C3H8", "C3H8",
         "Propane single interior -CH2- group additivity (N, G, E_IQA, alpha)",
         {6, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1}, {0}},
        {AIM_CORPUS_CLASS_CH2_TRANSFER, 14, 0, 1, 0, "n-C4H10", "n-C4H10",
         "All-trans n-butane twin interior -CH2- group additivity",
         {6, 6, 6, 6, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1}, {0}},
        {AIM_CORPUS_CLASS_CH2_TRANSFER, 12, 0, 1, 0, "C6H6", "C6H6",
         "Benzene D6h aromatic ring (6x CH unit + RCP ring critical point)",
         {6, 6, 6, 6, 6, 6, 1, 1, 1, 1, 1, 1},
         {bz_c, 0, 0,  0.5 * bz_c, 0.86602540378 * bz_c, 0,  -0.5 * bz_c, 0.86602540378 * bz_c, 0,
          -bz_c, 0, 0, -0.5 * bz_c, -0.86602540378 * bz_c, 0,  0.5 * bz_c, -0.86602540378 * bz_c, 0,
          bz_h, 0, 0,  0.5 * bz_h, 0.86602540378 * bz_h, 0,  -0.5 * bz_h, 0.86602540378 * bz_h, 0,
          -bz_h, 0, 0, -0.5 * bz_h, -0.86602540378 * bz_h, 0,  0.5 * bz_h, -0.86602540378 * bz_h, 0}},

        /* Class 4 (26..30): Non-nuclear attractors & ionic/charge-shift classics */
        {AIM_CORPUS_CLASS_NNA_IONIC, 2, 0, 1, 1, "Li2", "Li2",
         "Midpoint (3,-3) non-nuclear attractor (separate NNA basin + Punctured-Maxwell IQA)",
         {3, 3}, {0, 0, -2.5255,  0, 0, 2.5255}},
        {AIM_CORPUS_CLASS_NNA_IONIC, 2, 0, 1, 1, "Na2", "Na2",
         "Third-row alkali dimer with midpoint (3,-3) NNA",
         {11, 11}, {0, 0, -2.909,  0, 0, 2.909}},
        {AIM_CORPUS_CLASS_NNA_IONIC, 2, 0, 1, 0, "LiF", "LiF",
         "Closed-shell ionic pair (sharp cation/anion IQA transfer)",
         {3, 9}, {0, 0, 0.0,  0, 0, 2.95}},
        {AIM_CORPUS_CLASS_NNA_IONIC, 2, 0, 1, 0, "NaCl", "NaCl",
         "Third-row closed-shell ionic halide",
         {11, 17}, {0, 0, 0.0,  0, 0, 4.46}},
        {AIM_CORPUS_CLASS_NNA_IONIC, 2, 0, 1, 0, "F2", "F2",
         "Prototypical charge-shift bond (del^2 rho_BCP > 0 despite covalent binding)",
         {9, 9}, {0, 0, -1.34,  0, 0, 1.34}},

        /* Class 5 (31..35): Charged ions (origin-dependence testbed) */
        {AIM_CORPUS_CLASS_CHARGED_IONS, 2, -1, 1, 0, "OH-", "OH-",
         "Anionic diatomic origin-invariance testbed",
         {8, 1}, {0, 0, 0.0,  0, 0, 1.83}},
        {AIM_CORPUS_CLASS_CHARGED_IONS, 5, +1, 1, 0, "NH4+", "NH4+",
         "Tetrahedral ammonium cation origin-invariance testbed",
         {7, 1, 1, 1, 1},
         {0, 0, 0,  nh4_t, nh4_t, nh4_t,  nh4_t, -nh4_t, -nh4_t,
          -nh4_t, nh4_t, -nh4_t,  -nh4_t, -nh4_t, nh4_t}},
        {AIM_CORPUS_CLASS_CHARGED_IONS, 4, +1, 1, 0, "H3O+", "H3O+",
         "Hydronium cation origin-invariance testbed",
         {8, 1, 1, 1},
         {0, 0, 0,  1.748, 0, -0.575,  -0.874, 1.5138124, -0.575,  -0.874, -1.5138124, -0.575}},
        {AIM_CORPUS_CLASS_CHARGED_IONS, 2, -1, 1, 0, "CN-", "CN-",
         "Cyanide anion origin-invariance testbed",
         {6, 7}, {0, 0, 0.0,  0, 0, 2.22}},
        {AIM_CORPUS_CLASS_CHARGED_IONS, 3, +1, 1, 0, "HCO+", "HCO+",
         "Formyl cation 3-center origin-invariance testbed",
         {1, 6, 8}, {0, 0, -2.06,  0, 0, 0.0,  0, 0, 2.09}}
    };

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

aim_wfn *aim_corpus_build_wfn(
    aim_ctx *ctx,
    int32_t index,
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
    if (strcmp(spec.slug, "Li2") == 0) {
        return aim_corpus_build_li2(ctx, spec.nuclear_charges, spec.coordinates_bohr,
                                    electric_field_opt, scf_energy_out);
    }
    return aim_wfn_from_geometry_field(
        ctx, spec.n_atoms, spec.nuclear_charges, spec.coordinates_bohr,
        spec.net_charge, spec.multiplicity, electric_field_opt, scf_energy_out);
}

int32_t aim_corpus_evaluate_entry(
    aim_ctx *ctx,
    int32_t index,
    int32_t compute_iqa,
    int32_t compute_zero_ode,
    int32_t compute_electric,
    int32_t verify_origin_shift,
    int32_t compute_iqa_curvature,
    int32_t radial_n,
    int32_t lebedev_n,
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
    res_out->sum_E_iqa_ha = NAN;
    res_out->closure_residual_iqa_ha = NAN;
    res_out->alpha_iso_mol_au = NAN;
    res_out->alpha_closure_err = NAN;
    res_out->max_origin_shift_basin_diff = NAN;
    res_out->mol_alpha_zz_from_scf = NAN;
    res_out->iqa_internal_zz_curvature = NAN;

    aim_wfn *wfn = aim_corpus_build_wfn(ctx, index, NULL, NULL, &res_out->scf_energy_ha);
    if (!wfn) return AIM_ERR_CONVERGE;

    res_out->n_electrons = aim_wfn_nelec(wfn);

    int32_t max_cps = 512 + 32 * spec.n_atoms;
    aim_cp *cps = calloc((size_t)max_cps, sizeof(aim_cp));
    if (!cps) { aim_wfn_destroy(wfn); return AIM_ERR_NOMEM; }
    aim_cp_search_report cp_rep;
    memset(&cp_rep, 0, sizeof(cp_rep));
    int32_t rc = aim_search_critical_points(ctx, wfn, NULL, max_cps, cps, &cp_rep);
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
    if (compute_iqa || spec.expected_nna > 0) {
        int32_t nt = compute_iqa ? 16 : 12;
        int32_t np = compute_iqa ? 32 : 24;
        double tol_n = compute_iqa ? 1e-4 : 5e-4;
        double tol_e = 5e-3;
        rc = aim_integrate_density_basins_iqa(ctx, wfn, NULL, nt, np, tol_n, tol_e, 200000,
                                              compute_iqa ? 1 : 0, 16, res_out->basins, NULL, &drep);
    } else {
        rc = aim_integrate_density_basins(ctx, wfn, NULL, 12, 24, 1e-4, 0, 16,
                                          res_out->basins, NULL, &drep);
    }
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

    if (compute_iqa && drep.n_basins > 0) {
        double sum_e = 0.0;
        for (int32_t b = 0; b < drep.n_basins; ++b) sum_e += res_out->basins[b].E_IQA;
        res_out->sum_E_iqa_ha = sum_e;
        res_out->closure_residual_iqa_ha = sum_e - res_out->scf_energy_ha;
    }

    if (compute_zero_ode && spec.n_atoms == 2 && drep.n_non_nuclear == 0 && drep.n_basins == 2) {
        int32_t cup = (spec.nuclear_charges[0] > spec.nuclear_charges[1]) ? 1 : 0;
        double d12 = hypot(
            hypot(spec.coordinates_bohr[3] - spec.coordinates_bohr[0],
                  spec.coordinates_bohr[4] - spec.coordinates_bohr[1]),
            spec.coordinates_bohr[5] - spec.coordinates_bohr[2]);
        aim_zero_ode_ias_result zr;
        int32_t zrc = aim_ias_gauss_maxwell_zero_ode(ctx, wfn, cup, 1 - cup, d12 + 3.8, 10, 2, &zr);
        if (zrc == AIM_OK) {
            res_out->zero_ode_rms_zf_cos = zr.rms_zero_flux_cos;
            res_out->zero_ode_N_elec = zr.N_elec;
            res_out->zero_ode_closure_N = zr.N_elec - res_out->basins[cup].N;
        }
    }

    int32_t rn = (radial_n > 0) ? radial_n : 20;
    int32_t ln = (lebedev_n > 0) ? lebedev_n : 50;

    if (compute_electric) {
        aim_electric_response_report erep;
        int32_t erc = aim_eval_electric_response(ctx, wfn, rn, ln, 16,
                                                 res_out->electric_basins, NULL, &erep);
        if (erc != AIM_OK) { aim_wfn_destroy(wfn); return erc; }
        res_out->alpha_iso_mol_au = erep.alpha_iso_mol_exact;
        res_out->alpha_closure_err = erep.closure_error_alpha;

        if (verify_origin_shift) {
            static const double shift[3] = {7.0, -5.0, 10.0};
            aim_wfn *wsh = aim_corpus_build_wfn(ctx, index, shift, NULL, NULL);
            if (!wsh) { aim_wfn_destroy(wfn); return AIM_ERR_CONVERGE; }
            aim_electric_basin_result sbas[16];
            aim_electric_response_report srep;
            erc = aim_eval_electric_response(ctx, wsh, rn, ln, 16, sbas, NULL, &srep);
            aim_wfn_destroy(wsh);
            if (erc != AIM_OK) { aim_wfn_destroy(wfn); return erc; }
            double max_d = 0.0;
            if (srep.n_basins != erep.n_basins) {
                max_d = INFINITY;
            } else {
                for (int32_t b = 0; b < erep.n_basins; ++b) {
                    for (int k = 0; k < 9; ++k) {
                        double d = fabs(sbas[b].alpha_total[k] - res_out->electric_basins[b].alpha_total[k]);
                        if (d > max_d) max_d = d;
                    }
                }
            }
            res_out->max_origin_shift_basin_diff = max_d;
        }
    }

    if (compute_iqa_curvature) {
        const double h = 0.002;
        const double fp[3] = {0.0, 0.0, +h}, fm[3] = {0.0, 0.0, -h};
        double ep = 0.0, em = 0.0;
        aim_wfn *wp = aim_corpus_build_wfn(ctx, index, NULL, fp, &ep);
        aim_wfn *wm = aim_corpus_build_wfn(ctx, index, NULL, fm, &em);
        if (!wp || !wm) {
            aim_wfn_destroy(wp); aim_wfn_destroy(wm); aim_wfn_destroy(wfn);
            return AIM_ERR_CONVERGE;
        }
        res_out->mol_alpha_zz_from_scf = -(ep - 2.0 * res_out->scf_energy_ha + em) / (h * h);

        if (compute_iqa) {
            aim_atom_result bp[16], bm[16];
            aim_density_basins_report dp, dm;
            int32_t rcp = aim_integrate_density_basins_iqa(ctx, wp, NULL, 14, 28, 1e-4, 5e-3, 150000,
                                                           1, 16, bp, NULL, &dp);
            int32_t rcm = aim_integrate_density_basins_iqa(ctx, wm, NULL, 14, 28, 1e-4, 5e-3, 150000,
                                                           1, 16, bm, NULL, &dm);
            if ((rcp == AIM_OK || rcp == AIM_ERR_CONVERGE) && (rcm == AIM_OK || rcm == AIM_ERR_CONVERGE) &&
                dp.n_basins == drep.n_basins && dm.n_basins == drep.n_basins) {
                double sp = 0.0, sm = 0.0;
                for (int32_t b = 0; b < dp.n_basins; ++b) {
                    sp += bp[b].E_IQA;
                    sm += bm[b].E_IQA;
                }
                res_out->iqa_internal_zz_curvature = (sp - 2.0 * res_out->sum_E_iqa_ha + sm) / (h * h);
            }
        }
        aim_wfn_destroy(wp);
        aim_wfn_destroy(wm);
    }

    aim_wfn_destroy(wfn);
    return AIM_OK;
}

static void aim_corpus_sum_subset(
    const aim_corpus_entry_result *er, int32_t n_idx, const int32_t *atom_ids,
    int has_iqa, int has_elec, double *N_out, double *G_out, double *E_out, double *a_iso_out)
{
    double sN = 0.0, sG = 0.0, sE = 0.0, sA = 0.0;
    for (int32_t q = 0; q < n_idx; ++q) {
        int32_t aid = atom_ids[q];
        if (aid >= 0 && aid < er->n_basins) {
            sN += er->basins[aid].N;
            sG += er->basins[aid].G;
            if (has_iqa) sE += er->basins[aid].E_IQA;
            if (has_elec) sA += er->electric_basins[aid].alpha_iso;
        }
    }
    *N_out = sN;
    *G_out = sG;
    if (has_iqa) *E_out = sE;
    if (has_elec) *a_iso_out = sA;
}

int32_t aim_corpus_eval_ch2_transferability(
    aim_ctx *ctx,
    int32_t compute_iqa,
    int32_t radial_n,
    int32_t lebedev_n,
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
        rc = aim_corpus_evaluate_entry(ctx, ids[k], compute_iqa, 0, 1, 0, 0, radial_n, lebedev_n, &r[k]);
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
            if (compute_iqa) E_mol[k] += r[k].basins[b].E_IQA;
            A_mol[k] += r[k].electric_basins[b].alpha_iso;
        }
    }

    /* C3H8 interior -CH2-: C2 (idx 1), H6, H7 (idx 6, 7) */
    const int32_t ch2_c3[3] = {1, 6, 7};
    aim_corpus_sum_subset(&r[2], 3, ch2_c3, compute_iqa, 1,
                          &rep_out->c3h8_ch2_N, &rep_out->c3h8_ch2_G_ha,
                          &rep_out->c3h8_ch2_E_iqa_ha, &rep_out->c3h8_ch2_alpha_iso);

    /* n-C4H10 twin interior -CH2- groups: {1,7,8} and {2,9,10} */
    const int32_t ch2_c4a[3] = {1, 7, 8};
    const int32_t ch2_c4b[3] = {2, 9, 10};
    double n4a = 0, g4a = 0, e4a = 0, a4a = 0, n4b = 0, g4b = 0, e4b = 0, a4b = 0;
    aim_corpus_sum_subset(&r[3], 3, ch2_c4a, compute_iqa, 1, &n4a, &g4a, &e4a, &a4a);
    aim_corpus_sum_subset(&r[3], 3, ch2_c4b, compute_iqa, 1, &n4b, &g4b, &e4b, &a4b);
    rep_out->c4h10_ch2_N = 0.5 * (n4a + n4b);
    rep_out->c4h10_ch2_G_ha = 0.5 * (g4a + g4b);
    rep_out->c4h10_ch2_E_iqa_ha = compute_iqa ? 0.5 * (e4a + e4b) : NAN;
    rep_out->c4h10_ch2_alpha_iso = 0.5 * (a4a + a4b);

    rep_out->diff_32_N = r[2].sum_N - r[1].sum_N;
    rep_out->diff_43_N = r[3].sum_N - r[2].sum_N;
    rep_out->diff_32_G_ha = G_mol[2] - G_mol[1];
    rep_out->diff_43_G_ha = G_mol[3] - G_mol[2];
    rep_out->diff_32_E_iqa_ha = compute_iqa ? (E_mol[2] - E_mol[1]) : NAN;
    rep_out->diff_43_E_iqa_ha = compute_iqa ? (E_mol[3] - E_mol[2]) : NAN;
    rep_out->diff_32_alpha_iso = A_mol[2] - A_mol[1];
    rep_out->diff_43_alpha_iso = A_mol[3] - A_mol[2];
    if (!compute_iqa) {
        rep_out->c3h8_ch2_E_iqa_ha = NAN;
        rep_out->c4h10_ch2_E_iqa_ha = NAN;
    }

    const int32_t bz_ch[2] = {0, 6};
    aim_corpus_sum_subset(&r[4], 2, bz_ch, compute_iqa, 1,
                          &rep_out->c6h6_ch_unit_N, &rep_out->c6h6_ch_unit_G_ha,
                          &rep_out->c6h6_ch_unit_E_iqa_ha, &rep_out->c6h6_ch_unit_alpha_iso);
    if (!compute_iqa) rep_out->c6h6_ch_unit_E_iqa_ha = NAN;

    rep_out->transfer_spread_N = fabs(rep_out->c4h10_ch2_N - rep_out->c3h8_ch2_N);
    rep_out->transfer_spread_G_ha = fabs(rep_out->c4h10_ch2_G_ha - rep_out->c3h8_ch2_G_ha);
    rep_out->transfer_spread_alpha_iso = fabs(rep_out->c4h10_ch2_alpha_iso - rep_out->c3h8_ch2_alpha_iso);

    free(r);
    return AIM_OK;
}
