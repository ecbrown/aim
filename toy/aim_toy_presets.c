/*
 * aim_toy_presets.c -- named parameter sets of the toy density. The molecular names are analogies of shape only.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_toy.h"

#include <math.h>
#include <string.h>

static const char *const qtoy_names[] = {
    "h2plus-swing", "h2plus-smooth", "h2-bond", "h3-ring", "h4-cage", "nna-birth", "path-switch", "umbilic",
    "node-point", "hyd-1s2pz", "hyd-rotating", "hyd-shells", "node-event", "swallowtail", "cage-minimum"};

static const char *const qtoy_abouts[] = {
    "two point nuclei, one-exponent LCAO of the two lowest states, equal superposition (the H2+ swing)",
    "the same swing with finite nuclei (smoothing length 0.15), so that the maxima are smooth",
    "two clamped Gaussian centres, stationary: the plain two-atom graph",
    "three Gaussian centres in a triangle, two-state superposition: a ring point",
    "four Gaussian centres in a tetrahedron, two-state superposition: a cage point",
    "two centres with s and inward p functions: a non-nuclear maximum is born and dies",
    "two fixed centres and a third that swings past them: a bond path changes partner",
    "three-fold symmetric superposition of tight and diffuse functions: both in-plane curvatures vanish together",
    "three incoherent real p states on one centre pair: isolated zeros of the density",
    "one centre, hydrogenic 1s + 2p0 superposition (an exact solution of the one-centre Schroedinger equation)",
    "one centre, hydrogenic 1s + 2p(+1): a rigidly rotating density (exact solution; a control)",
    "one centre, incoherent hydrogenic 1s and 2s shells: spherical zero-flux surfaces (stationary control)",
    "the node-point model with the two centres at different state energies: zeros of the density isolated in space and time",
    "three collinear Gaussian centres at the parameters of a swallowtail point found by toy_scan swallowtail",
    "four centres in a tetrahedron, tight minus diffuse functions half a period on: a cage point that is a minimum in space and time"};

#define QTOY_NPRESET ((int32_t)(sizeof(qtoy_names) / sizeof(qtoy_names[0])))

int32_t qtoy_preset_count(void) { return QTOY_NPRESET; }
const char *qtoy_preset_name(int32_t i) { return (i >= 0 && i < QTOY_NPRESET) ? qtoy_names[i] : NULL; }
const char *qtoy_preset_about(int32_t i) { return (i >= 0 && i < QTOY_NPRESET) ? qtoy_abouts[i] : NULL; }

int32_t qtoy_preset_index(const char *name)
{
    for (int32_t i = 0; i < QTOY_NPRESET; ++i) {
        if (!strcmp(name, qtoy_names[i])) return i;
    }
    return -1;
}

static void qtoy_two_state(qtoy_model *md, double E0, double E1)
{
    qtoy_add_mode(md, 0, E0);
    qtoy_add_mode(md, 0, E1);
}

static void qtoy_h2_swing(qtoy_model *md, double smooth)
{
    const double R = 2.0, zg = 1.238, zu = 0.9; /* exponents chosen by hand, not optimised here */
    qtoy_add_center(md, 0.0, 0.0, -0.5 * R, 1.0, HUGE_VAL);
    qtoy_add_center(md, 0.0, 0.0, 0.5 * R, 1.0, HUGE_VAL);
    md->center[0].smooth = md->center[1].smooth = smooth;
    for (int c = 0; c < 2; ++c) qtoy_add_orbital(md, c, QTOY_SLATER_1S, 0, zg);
    for (int c = 0; c < 2; ++c) qtoy_add_orbital(md, c, QTOY_SLATER_1S, 0, zu);
    /* the energies are inputs of the model: the exact 1sigma_g and 1sigma_u electronic energies at R = 2 */
    qtoy_two_state(md, -1.1026342145, -0.6675343922);
    double Sg = exp(-zg * R) * (1.0 + zg * R + zg * zg * R * R / 3.0);
    double Su = exp(-zu * R) * (1.0 + zu * R + zu * zu * R * R / 3.0);
    double ng = sqrt(0.5) / sqrt(2.0 + 2.0 * Sg), nu = sqrt(0.5) / sqrt(2.0 - 2.0 * Su);
    qtoy_set_coef(md, 0, 0, ng, 0.0);
    qtoy_set_coef(md, 0, 1, ng, 0.0);
    qtoy_set_coef(md, 1, 2, -nu, 0.0);
    qtoy_set_coef(md, 1, 3, nu, 0.0);
}

/* centres at the given points, each with a tight and a diffuse Gaussian; mode 0 uses the tight set with amplitudes
 * c0[i], mode 1 the diffuse set with c1[i] */
static void qtoy_gauss_cluster(qtoy_model *md, int n, const double (*R)[3], double s0, double s1, const double *c0,
                               const double *c1, double E0, double E1)
{
    for (int c = 0; c < n; ++c) qtoy_add_center(md, R[c][0], R[c][1], R[c][2], 1.0, HUGE_VAL);
    for (int c = 0; c < n; ++c) qtoy_add_orbital(md, c, QTOY_GAUSS_S, 0, s0);
    for (int c = 0; c < n; ++c) qtoy_add_orbital(md, c, QTOY_GAUSS_S, 0, s1);
    qtoy_two_state(md, E0, E1);
    for (int c = 0; c < n; ++c) {
        qtoy_set_coef(md, 0, c, c0[c], 0.0);
        qtoy_set_coef(md, 1, n + c, c1[c], 0.0);
    }
}

int32_t qtoy_preset(int32_t i, qtoy_model *md, double *t0, double *t1)
{
    if (i < 0 || i >= QTOY_NPRESET) return -1;
    const char *nm = qtoy_names[i];
    qtoy_model_init(md, 1.0, -1.0);
    double w = 0.0;
    if (!strcmp(nm, "h2plus-swing")) {
        qtoy_h2_swing(md, 0.0);
        w = md->mode[1].energy - md->mode[0].energy;
    } else if (!strcmp(nm, "h2plus-smooth")) {
        qtoy_h2_swing(md, 0.15);
        w = md->mode[1].energy - md->mode[0].energy;
    } else if (!strcmp(nm, "h2-bond")) {
        qtoy_add_center(md, 0.0, 0.0, -0.9, 1.0, HUGE_VAL);
        qtoy_add_center(md, 0.0, 0.0, 0.9, 1.0, HUGE_VAL);
        for (int c = 0; c < 2; ++c) qtoy_add_orbital(md, c, QTOY_GAUSS_S, 0, 0.9);
        qtoy_add_mode(md, 0, -1.0);
        qtoy_set_coef(md, 0, 0, 0.6, 0.0);
        qtoy_set_coef(md, 0, 1, 0.6, 0.0);
    } else if (!strcmp(nm, "h3-ring")) {
        const double h = sqrt(3.0), R[3][3] = {{1.3, 0.0, 0.0}, {-0.65, 0.65 * h, 0.0}, {-0.65, -0.65 * h, 0.0}};
        const double c0[3] = {0.6, 0.6, 0.6}, c1[3] = {0.35, -0.1, -0.25};
        qtoy_gauss_cluster(md, 3, R, 0.9, 0.7, c0, c1, -1.0, -0.6);
        w = 0.4;
    } else if (!strcmp(nm, "h4-cage")) {
        const double a = 0.95, R[4][3] = {{a, a, a}, {a, -a, -a}, {-a, a, -a}, {-a, -a, a}};
        const double c0[4] = {0.55, 0.55, 0.55, 0.55}, c1[4] = {0.3, 0.05, -0.15, -0.2};
        qtoy_gauss_cluster(md, 4, R, 0.9, 0.7, c0, c1, -1.0, -0.6);
        w = 0.4;
    } else if (!strcmp(nm, "nna-birth")) {
        qtoy_add_center(md, 0.0, 0.0, -2.0, 1.0, HUGE_VAL);
        qtoy_add_center(md, 0.0, 0.0, 2.0, 1.0, HUGE_VAL);
        for (int c = 0; c < 2; ++c) qtoy_add_orbital(md, c, QTOY_GAUSS_S, 0, 1.0);
        for (int c = 0; c < 2; ++c) qtoy_add_orbital(md, c, QTOY_GAUSS_P, 2, 0.55);
        qtoy_two_state(md, -0.7, -0.3);
        qtoy_set_coef(md, 0, 0, 0.55, 0.0);
        qtoy_set_coef(md, 0, 1, 0.55, 0.0);
        qtoy_set_coef(md, 0, 2, 0.22, 0.0);
        qtoy_set_coef(md, 0, 3, -0.22, 0.0);
        qtoy_set_coef(md, 1, 2, 0.25, 0.0);
        qtoy_set_coef(md, 1, 3, -0.25, 0.0);
        w = 0.4;
    } else if (!strcmp(nm, "path-switch")) {
        qtoy_add_center(md, -1.25, 0.0, 0.0, 1.0, HUGE_VAL);
        qtoy_add_center(md, 1.25, 0.0, 0.0, 1.0, HUGE_VAL);
        qtoy_add_center(md, 0.0, 2.3, 0.0, 1.0, 1836.15267343);
        md->center[2].amp[0] = 1.4;
        md->center[2].omega = 0.01;
        for (int c = 0; c < 3; ++c) qtoy_add_orbital(md, c, QTOY_GAUSS_S, 0, 0.75);
        for (int c = 0; c < 3; ++c) {
            qtoy_add_mode(md, c, 0.0);
            md->weight[c] = c == 2 ? 0.5 : 1.0;
            qtoy_set_coef(md, c, c, 1.0, 0.0);
        }
        w = 0.01;
    } else if (!strcmp(nm, "umbilic")) {
        const double h = sqrt(3.0), R[3][3] = {{1.25, 0.0, 0.0}, {-0.625, 0.625 * h, 0.0}, {-0.625, -0.625 * h, 0.0}};
        const double c0[3] = {0.6, 0.6, 0.6}, c1[3] = {0.8, 0.8, 0.8};
        qtoy_gauss_cluster(md, 3, R, 1.0, 0.55, c0, c1, -1.0, -0.6);
        w = 0.4;
    } else if (!strcmp(nm, "node-point")) {
        qtoy_add_center(md, 0.0, 0.0, -0.8, 1.0, HUGE_VAL);
        qtoy_add_center(md, 0.0, 0.0, 0.8, 1.0, HUGE_VAL);
        for (int c = 0; c < 2; ++c) {
            for (int a = 0; a < 3; ++a) qtoy_add_orbital(md, c, QTOY_GAUSS_P, a, 0.8);
        }
        for (int a = 0; a < 3; ++a) {
            int k = qtoy_add_mode(md, a, 0.0);
            qtoy_set_coef(md, k, a, 0.5, 0.0);
            qtoy_set_coef(md, k, 3 + a, a == 2 ? -0.5 : 0.5, 0.0);
        }
    } else if (!strcmp(nm, "node-event")) {
        qtoy_add_center(md, 0.0, 0.0, -0.8, 1.0, HUGE_VAL);
        qtoy_add_center(md, 0.0, 0.0, 0.8, 1.0, HUGE_VAL);
        for (int c = 0; c < 2; ++c) {
            for (int a = 0; a < 3; ++a) qtoy_add_orbital(md, c, QTOY_GAUSS_P, a, 0.8);
        }
        for (int a = 0; a < 3; ++a) {
            qtoy_set_coef(md, qtoy_add_mode(md, a, 0.0), a, 0.5, 0.0);
            qtoy_set_coef(md, qtoy_add_mode(md, a, 0.4), 3 + a, a == 2 ? -0.5 : 0.5, 0.0);
        }
        w = 0.4;
    } else if (!strcmp(nm, "swallowtail")) {
        const double z[3] = {-1.0, 1.0, 0.94776266};
        for (int c = 0; c < 3; ++c) qtoy_add_center(md, 0.0, 0.0, z[c], 1.0, HUGE_VAL);
        for (int c = 0; c < 3; ++c) qtoy_add_orbital(md, c, QTOY_GAUSS_S, 0, 1.0);
        qtoy_two_state(md, -1.0, -0.6);
        qtoy_set_coef(md, 0, 0, 0.6, 0.0);
        qtoy_set_coef(md, 0, 1, 0.6, 0.0);
        qtoy_set_coef(md, 0, 2, -0.45885535, 0.0);
        qtoy_set_coef(md, 1, 0, 0.15, 0.0);
        qtoy_set_coef(md, 1, 1, -0.15, 0.0);
        w = 0.4;
    } else if (!strcmp(nm, "cage-minimum")) {
        const double a = 0.9, R[4][3] = {{a, a, a}, {a, -a, -a}, {-a, a, -a}, {-a, -a, a}};
        const double c0[4] = {0.6, 0.6, 0.6, 0.6}, c1[4] = {0.2, 0.2, 0.2, 0.2};
        qtoy_gauss_cluster(md, 4, R, 1.0, 0.55, c0, c1, -1.0, -0.6);
        w = 0.4;
    } else if (!strcmp(nm, "hyd-1s2pz")) {
        qtoy_add_center(md, 0.0, 0.0, 0.0, 1.0, HUGE_VAL);
        qtoy_add_orbital(md, 0, QTOY_SLATER_1S, 0, 1.0);
        qtoy_add_orbital(md, 0, QTOY_SLATER_2P, 2, 1.0);
        qtoy_two_state(md, qtoy_level(md, 0, 1), qtoy_level(md, 0, 2));
        qtoy_set_coef(md, 0, 0, sqrt(0.5), 0.0);
        qtoy_set_coef(md, 1, 1, sqrt(0.5), 0.0);
        w = 0.375;
    } else if (!strcmp(nm, "hyd-rotating")) {
        qtoy_add_center(md, 0.0, 0.0, 0.0, 1.0, HUGE_VAL);
        qtoy_add_orbital(md, 0, QTOY_SLATER_1S, 0, 1.0);
        qtoy_add_orbital(md, 0, QTOY_SLATER_2P, 0, 1.0);
        qtoy_add_orbital(md, 0, QTOY_SLATER_2P, 1, 1.0);
        qtoy_two_state(md, qtoy_level(md, 0, 1), qtoy_level(md, 0, 2));
        qtoy_set_coef(md, 0, 0, sqrt(0.5), 0.0);
        qtoy_set_coef(md, 1, 1, 0.5, 0.0);
        qtoy_set_coef(md, 1, 2, 0.0, 0.5);
        w = 0.375;
    } else { /* hyd-shells */
        qtoy_add_center(md, 0.0, 0.0, 0.0, 1.0, HUGE_VAL);
        qtoy_add_orbital(md, 0, QTOY_SLATER_1S, 0, 1.0);
        qtoy_add_orbital(md, 0, QTOY_SLATER_2S, 0, 1.0);
        int a = qtoy_add_mode(md, 0, qtoy_level(md, 0, 1));
        int b = qtoy_add_mode(md, 1, qtoy_level(md, 0, 2));
        qtoy_set_coef(md, a, 0, 1.0, 0.0);
        qtoy_set_coef(md, b, 1, 1.0, 0.0);
        md->weight[0] = 0.1;
        md->weight[1] = 0.9;
    }
    if (t0) *t0 = 0.0;
    if (t1) *t1 = w > 0.0 ? 2.0 * 3.14159265358979323846 / w : 1.0;
    return 0;
}
