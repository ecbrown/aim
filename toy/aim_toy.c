/*
 * aim_toy.c -- the toy density model of aim_toy.h. Pure functions of their arguments: no global state.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_toy.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define QTOY_PI 3.14159265358979323846

/* ---- construction ---- */

void qtoy_model_init(qtoy_model *md, double m, double q)
{
    memset(md, 0, sizeof(*md));
    md->m = m;
    md->q = q;
    for (int g = 0; g < QTOY_MAX_GROUPS; ++g) md->weight[g] = 1.0;
}

int32_t qtoy_add_center(qtoy_model *md, double x, double y, double z, double Z, double M)
{
    if (md->n_center >= QTOY_MAX_CENTERS) return -1;
    qtoy_center *c = &md->center[md->n_center];
    memset(c, 0, sizeof(*c));
    c->R0[0] = x; c->R0[1] = y; c->R0[2] = z;
    c->Z = Z;
    c->M = M;
    return md->n_center++;
}

int32_t qtoy_add_orbital(qtoy_model *md, int32_t center, int32_t kind, int32_t axis, double scale)
{
    if (md->n_orbital >= QTOY_MAX_ORBITALS) return -1;
    qtoy_orbital *o = &md->orbital[md->n_orbital];
    o->center = center;
    o->kind = kind;
    o->axis = axis;
    o->scale = scale;
    return md->n_orbital++;
}

int32_t qtoy_add_mode(qtoy_model *md, int32_t group, double energy)
{
    if (md->n_mode >= QTOY_MAX_MODES || group < 0 || group >= QTOY_MAX_GROUPS) return -1;
    qtoy_mode *k = &md->mode[md->n_mode];
    memset(k, 0, sizeof(*k));
    k->group = group;
    k->energy = energy;
    if (group + 1 > md->n_group) md->n_group = group + 1;
    return md->n_mode++;
}

int32_t qtoy_set_coef(qtoy_model *md, int32_t mode, int32_t orbital, double re, double im)
{
    if (mode < 0 || mode >= md->n_mode || orbital < 0 || orbital >= md->n_orbital) return -1;
    md->mode[mode].re[orbital] = re;
    md->mode[mode].im[orbital] = im;
    return 0;
}

int32_t qtoy_check(const qtoy_model *md)
{
    if (!(md->m > 0.0) || !(fabs(md->q) > 0.0)) return -1;
    if (md->n_center < 1 || md->n_center > QTOY_MAX_CENTERS || md->n_orbital < 1 ||
        md->n_orbital > QTOY_MAX_ORBITALS || md->n_mode < 1 || md->n_mode > QTOY_MAX_MODES || md->n_group < 1 ||
        md->n_group > QTOY_MAX_GROUPS) {
        return -1;
    }
    for (int i = 0; i < md->n_center; ++i) {
        const qtoy_center *c = &md->center[i];
        if (!(c->Z > 0.0) || !(c->M > 0.0) || !(c->smooth >= 0.0)) return -1;
    }
    for (int i = 0; i < md->n_orbital; ++i) {
        const qtoy_orbital *o = &md->orbital[i];
        if (o->center < 0 || o->center >= md->n_center || o->kind < 0 || o->kind > QTOY_GAUSS_P || o->axis < 0 ||
            o->axis > 2 || !(o->scale > 0.0)) {
            return -1;
        }
    }
    for (int k = 0; k < md->n_mode; ++k) {
        if (md->mode[k].group < 0 || md->mode[k].group >= md->n_group) return -1;
    }
    for (int g = 0; g < md->n_group; ++g) {
        if (!(md->weight[g] >= 0.0)) return -1;
    }
    return 0;
}

double qtoy_reduced_mass(const qtoy_model *md, int32_t c)
{
    double M = md->center[c].M;
    return isinf(M) ? md->m : md->m * M / (md->m + M);
}

double qtoy_length(const qtoy_model *md, int32_t c)
{
    return 1.0 / (qtoy_reduced_mass(md, c) * fabs(md->q) * md->center[c].Z);
}

double qtoy_level(const qtoy_model *md, int32_t c, int n)
{
    double qz = md->q * md->center[c].Z;
    return -0.5 * qtoy_reduced_mass(md, c) * qz * qz / ((double)n * n);
}

double qtoy_vibration_frequency(double spring, double M) { return sqrt(spring / M); }

static void qtoy_motion(const qtoy_center *c, double t, double R[3], double V[3], double A[3])
{
    double s = sin(c->omega * t + c->phase), co = cos(c->omega * t + c->phase);
    for (int k = 0; k < 3; ++k) {
        R[k] = c->R0[k] + c->amp[k] * s;
        V[k] = c->amp[k] * c->omega * co;
        A[k] = -c->amp[k] * c->omega * c->omega * s;
    }
}

void qtoy_center_position(const qtoy_model *md, int32_t c, double t, double R[3])
{
    double V[3], A[3];
    qtoy_motion(&md->center[c], t, R, V, A);
}

static double qtoy_orbital_length(const qtoy_model *md, const qtoy_orbital *o)
{
    double a = qtoy_length(md, o->center) / o->scale;
    return (o->kind == QTOY_SLATER_2S || o->kind == QTOY_SLATER_2P) ? 2.0 * a : a;
}

double qtoy_extent(const qtoy_model *md)
{
    double e = 1e300;
    for (int i = 0; i < md->n_orbital; ++i) {
        double l = qtoy_orbital_length(md, &md->orbital[i]);
        if (l < e) e = l;
    }
    return e;
}

static double qtoy_longest(const qtoy_model *md)
{
    double e = 0.0;
    for (int i = 0; i < md->n_orbital; ++i) {
        double l = qtoy_orbital_length(md, &md->orbital[i]);
        if (l > e) e = l;
    }
    return e;
}

/* ---- jets ---- */

static const int qtoy_i2[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {0, 2}, {1, 2}};
static const int qtoy_i3[10][3] = {{0, 0, 0}, {1, 1, 1}, {2, 2, 2}, {0, 0, 1}, {0, 0, 2},
                                   {0, 1, 1}, {1, 1, 2}, {0, 2, 2}, {1, 2, 2}, {0, 1, 2}};
static const int qtoy_s2[3][3] = {{0, 3, 4}, {3, 1, 5}, {4, 5, 2}};
static const int qtoy_s3[3][3][3] = {{{0, 3, 4}, {3, 5, 9}, {4, 9, 7}},
                                     {{3, 5, 9}, {5, 1, 6}, {9, 6, 8}},
                                     {{4, 9, 7}, {9, 6, 8}, {7, 8, 2}}};

double qtoy_third(const qtoy_jet *j, int a, int b, int c) { return j->d3[qtoy_s3[a][b][c]]; }

void qtoy_hessian3(const qtoy_jet *j, double H[9])
{
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) H[3 * a + b] = j->h[qtoy_s2[a][b]];
    }
}

void qtoy_hessian4(const qtoy_jet *j, double H[16])
{
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) H[4 * a + b] = j->h[qtoy_s2[a][b]];
        H[4 * a + 3] = H[12 + a] = j->gt[a];
    }
    H[15] = j->rtt;
}

/* one orbital: value and spatial derivatives to order 3, [0] value, [1..3] first, [4..9] second, [10..19] third */
typedef struct qtoy_ao {
    double s[20];
    double t[10]; /* d/dt: value, first, second */
    double tt;
} qtoy_ao;

/* radial part as a function of s = |d|^2 + b^2: g, dg/ds, d2g/ds2, d3g/ds3, all with exp(-shift) factored out */
static void qtoy_radial(const qtoy_model *md, const qtoy_orbital *o, double s, double shift, double g[4])
{
    double inv_a = o->scale / qtoy_length(md, o->center);
    if (o->kind == QTOY_GAUSS_S || o->kind == QTOY_GAUSS_P) {
        double al = inv_a * inv_a;
        double N = pow(2.0 * al / QTOY_PI, 0.75);
        if (o->kind == QTOY_GAUSS_P) N *= 2.0 * sqrt(al);
        g[0] = N * exp(-al * s - shift);
        g[1] = -al * g[0];
        g[2] = al * al * g[0];
        g[3] = -al * al * al * g[0];
        return;
    }
    double r = sqrt(s), h[4];
    if (o->kind == QTOY_SLATER_1S) {
        double v = sqrt(inv_a * inv_a * inv_a / QTOY_PI) * exp(-inv_a * r - shift);
        h[0] = v;
        h[1] = -inv_a * v;
        h[2] = inv_a * inv_a * v;
        h[3] = -inv_a * inv_a * inv_a * v;
    } else if (o->kind == QTOY_SLATER_2S) {
        double k = 0.5 * inv_a, N = pow(inv_a, 1.5) / (4.0 * sqrt(2.0 * QTOY_PI)), e = N * exp(-k * r - shift);
        h[0] = e * (2.0 - 2.0 * k * r);
        h[1] = e * (-4.0 * k + 2.0 * k * k * r);
        h[2] = e * (6.0 * k * k - 2.0 * k * k * k * r);
        h[3] = e * (-8.0 * k * k * k + 2.0 * k * k * k * k * r);
    } else {
        double k = 0.5 * inv_a, N = pow(inv_a, 2.5) / (4.0 * sqrt(2.0 * QTOY_PI)), v = N * exp(-k * r - shift);
        h[0] = v;
        h[1] = -k * v;
        h[2] = k * k * v;
        h[3] = -k * k * k * v;
    }
    double ir = 1.0 / r;
    g[0] = h[0];
    g[1] = 0.5 * h[1] * ir;
    g[2] = 0.25 * (h[2] - h[1] * ir) * ir * ir;
    g[3] = 0.125 * (h[3] - 3.0 * h[2] * ir + 3.0 * h[1] * ir * ir) * ir * ir * ir;
}

static double qtoy_exponent(const qtoy_model *md, const qtoy_orbital *o, double s)
{
    double inv_a = o->scale / qtoy_length(md, o->center);
    if (o->kind >= QTOY_GAUSS_S) return -inv_a * inv_a * s;
    return (o->kind == QTOY_SLATER_1S ? -1.0 : -0.5) * inv_a * sqrt(s);
}

static void qtoy_ao_eval(const qtoy_model *md, const qtoy_orbital *o, const double d[3], double s, double shift,
                         qtoy_ao *ao)
{
    double g[4], S[20];
    qtoy_radial(md, o, s, shift, g);
    S[0] = g[0];
    for (int i = 0; i < 3; ++i) S[1 + i] = 2.0 * d[i] * g[1];
    for (int k = 0; k < 6; ++k) {
        int i = qtoy_i2[k][0], j = qtoy_i2[k][1];
        S[4 + k] = (i == j ? 2.0 * g[1] : 0.0) + 4.0 * d[i] * d[j] * g[2];
    }
    for (int k = 0; k < 10; ++k) {
        int i = qtoy_i3[k][0], j = qtoy_i3[k][1], l = qtoy_i3[k][2];
        double lin = (i == j ? d[l] : 0.0) + (i == l ? d[j] : 0.0) + (j == l ? d[i] : 0.0);
        S[10 + k] = 4.0 * lin * g[2] + 8.0 * d[i] * d[j] * d[l] * g[3];
    }
    if (o->kind != QTOY_SLATER_2P && o->kind != QTOY_GAUSS_P) {
        memcpy(ao->s, S, sizeof(S));
        return;
    }
    int a = o->axis;
    double P = d[a];
    ao->s[0] = P * S[0];
    for (int i = 0; i < 3; ++i) ao->s[1 + i] = (i == a ? S[0] : 0.0) + P * S[1 + i];
    for (int k = 0; k < 6; ++k) {
        int i = qtoy_i2[k][0], j = qtoy_i2[k][1];
        ao->s[4 + k] = (i == a ? S[1 + j] : 0.0) + (j == a ? S[1 + i] : 0.0) + P * S[4 + k];
    }
    for (int k = 0; k < 10; ++k) {
        int i = qtoy_i3[k][0], j = qtoy_i3[k][1], l = qtoy_i3[k][2];
        ao->s[10 + k] = (i == a ? S[4 + qtoy_s2[j][l]] : 0.0) + (j == a ? S[4 + qtoy_s2[i][l]] : 0.0) +
                        (l == a ? S[4 + qtoy_s2[i][j]] : 0.0) + P * S[10 + k];
    }
}

typedef struct qtoy_cplx {
    double re, im;
} qtoy_cplx;

static inline double qtoy_dot(qtoy_cplx a, qtoy_cplx b) { return a.re * b.re + a.im * b.im; }

static inline void qtoy_axpy(qtoy_cplx *y, qtoy_cplx c, double x)
{
    y->re += c.re * x;
    y->im += c.im * x;
}

void qtoy_eval(const qtoy_model *md, const double r[3], double t, int order, int with_time, int scaled, qtoy_jet *j)
{
    double d[QTOY_MAX_CENTERS][3], V[QTOY_MAX_CENTERS][3], A[QTOY_MAX_CENTERS][3], s[QTOY_MAX_ORBITALS];
    int moving[QTOY_MAX_CENTERS];
    memset(j, 0, sizeof(*j));
    for (int c = 0; c < md->n_center; ++c) {
        double R[3];
        qtoy_motion(&md->center[c], t, R, V[c], A[c]);
        for (int k = 0; k < 3; ++k) d[c][k] = r[k] - R[k];
        moving[c] = md->center[c].omega != 0.0 &&
                    (md->center[c].amp[0] != 0.0 || md->center[c].amp[1] != 0.0 || md->center[c].amp[2] != 0.0);
    }
    double shift = -1e300;
    for (int i = 0; i < md->n_orbital; ++i) {
        const qtoy_orbital *o = &md->orbital[i];
        int c = o->center;
        double b = (o->kind < QTOY_GAUSS_S) ? md->center[c].smooth : 0.0;
        s[i] = d[c][0] * d[c][0] + d[c][1] * d[c][1] + d[c][2] * d[c][2] + b * b;
        if (o->kind < QTOY_GAUSS_S) {
            double floor_r = 1e-10 * qtoy_length(md, c) / o->scale;
            if (s[i] < floor_r * floor_r) {
                /* on a point-nucleus cusp the derivatives do not exist; report the values just beside it */
                s[i] = floor_r * floor_r;
                d[c][0] = floor_r; d[c][1] = 0.0; d[c][2] = 0.0;
                j->at_cusp = 1;
            }
        }
        if (scaled) {
            double e = qtoy_exponent(md, o, s[i]);
            if (e > shift) shift = e;
        }
    }
    if (!scaled) shift = 0.0;
    j->log_shift = 2.0 * shift;
    int need = order + (with_time ? 1 : 0);
    if (need > 3) need = 3;
    if (need < 1) need = 1;

    qtoy_ao ao[QTOY_MAX_ORBITALS];
    for (int i = 0; i < md->n_orbital; ++i) {
        int c = md->orbital[i].center;
        qtoy_ao_eval(md, &md->orbital[i], d[c], s[i], shift, &ao[i]);
        if (with_time && moving[c]) {
            const double *v = V[c], *a = A[c], *S = ao[i].s;
            ao[i].t[0] = -(v[0] * S[1] + v[1] * S[2] + v[2] * S[3]);
            for (int k = 0; k < 3; ++k) {
                ao[i].t[1 + k] = -(v[0] * S[4 + qtoy_s2[0][k]] + v[1] * S[4 + qtoy_s2[1][k]] +
                                   v[2] * S[4 + qtoy_s2[2][k]]);
            }
            for (int k = 0; k < 6; ++k) {
                int p = qtoy_i2[k][0], q = qtoy_i2[k][1];
                ao[i].t[4 + k] = -(v[0] * S[10 + qtoy_s3[0][p][q]] + v[1] * S[10 + qtoy_s3[1][p][q]] +
                                   v[2] * S[10 + qtoy_s3[2][p][q]]);
            }
            double tt = -(a[0] * S[1] + a[1] * S[2] + a[2] * S[3]);
            for (int p = 0; p < 3; ++p) {
                for (int q = 0; q < 3; ++q) tt += v[p] * v[q] * S[4 + qtoy_s2[p][q]];
            }
            ao[i].tt = tt;
        } else {
            memset(ao[i].t, 0, sizeof(ao[i].t));
            ao[i].tt = 0.0;
        }
    }

    int ns = order >= 3 ? 20 : (order == 2 ? 10 : 4);
    if (need >= 2 && ns < 10) ns = 10;
    for (int g = 0; g < md->n_group; ++g) {
        double w = md->weight[g];
        if (w == 0.0) continue;
        qtoy_cplx C0[QTOY_MAX_ORBITALS], C1[QTOY_MAX_ORBITALS], C2[QTOY_MAX_ORBITALS];
        memset(C0, 0, sizeof(C0));
        memset(C1, 0, sizeof(C1));
        memset(C2, 0, sizeof(C2));
        int any = 0;
        for (int k = 0; k < md->n_mode; ++k) {
            const qtoy_mode *md_k = &md->mode[k];
            if (md_k->group != g) continue;
            any = 1;
            double E = md_k->energy, co = cos(E * t), si = sin(E * t);
            for (int i = 0; i < md->n_orbital; ++i) {
                double re = md_k->re[i] * co + md_k->im[i] * si, im = md_k->im[i] * co - md_k->re[i] * si;
                C0[i].re += re;
                C0[i].im += im;
                C1[i].re += E * im;
                C1[i].im -= E * re;
                C2[i].re -= E * E * re;
                C2[i].im -= E * E * im;
            }
        }
        if (!any) continue;
        qtoy_cplx p[20], pt[10], ptt = {0.0, 0.0};
        double ab[20], abt[10], abtt = 0.0; /* absolute sums for the roundoff bounds */
        memset(p, 0, sizeof(p));
        memset(pt, 0, sizeof(pt));
        memset(ab, 0, sizeof(ab));
        memset(abt, 0, sizeof(abt));
        for (int i = 0; i < md->n_orbital; ++i) {
            if (C0[i].re == 0.0 && C0[i].im == 0.0 && C1[i].re == 0.0 && C1[i].im == 0.0) continue;
            double c0 = fabs(C0[i].re) + fabs(C0[i].im), c1 = fabs(C1[i].re) + fabs(C1[i].im);
            for (int k = 0; k < ns; ++k) {
                qtoy_axpy(&p[k], C0[i], ao[i].s[k]);
                ab[k] += c0 * fabs(ao[i].s[k]);
            }
            if (with_time) {
                for (int k = 0; k < 10; ++k) {
                    qtoy_axpy(&pt[k], C1[i], ao[i].s[k]);
                    qtoy_axpy(&pt[k], C0[i], ao[i].t[k]);
                    abt[k] += c1 * fabs(ao[i].s[k]) + c0 * fabs(ao[i].t[k]);
                }
                qtoy_axpy(&ptt, C2[i], ao[i].s[0]);
                qtoy_axpy(&ptt, C1[i], 2.0 * ao[i].t[0]);
                qtoy_axpy(&ptt, C0[i], ao[i].tt);
                abtt += (fabs(C2[i].re) + fabs(C2[i].im)) * fabs(ao[i].s[0]) + 2.0 * c1 * fabs(ao[i].t[0]) +
                        c0 * fabs(ao[i].tt);
            }
        }
        j->rho += w * qtoy_dot(p[0], p[0]);
        j->abs_rho += w * ab[0] * ab[0];
        for (int a = 0; a < 3; ++a) j->g[a] += 2.0 * w * qtoy_dot(p[0], p[1 + a]);
        j->G += 0.5 * w * (qtoy_dot(p[1], p[1]) + qtoy_dot(p[2], p[2]) + qtoy_dot(p[3], p[3])) / md->m;
        if (ns >= 10) {
            for (int k = 0; k < 6; ++k) {
                int a = qtoy_i2[k][0], b = qtoy_i2[k][1];
                j->h[k] += 2.0 * w * (qtoy_dot(p[1 + a], p[1 + b]) + qtoy_dot(p[0], p[4 + k]));
                j->abs_h[k] += 2.0 * w * (ab[1 + a] * ab[1 + b] + ab[0] * ab[4 + k]);
            }
            j->K -= 0.5 * w * (qtoy_dot(p[0], p[4]) + qtoy_dot(p[0], p[5]) + qtoy_dot(p[0], p[6])) / md->m;
        }
        if (order >= 3) {
            for (int k = 0; k < 10; ++k) {
                int a = qtoy_i3[k][0], b = qtoy_i3[k][1], c = qtoy_i3[k][2];
                j->d3[k] += 2.0 * w * (qtoy_dot(p[4 + qtoy_s2[a][b]], p[1 + c]) +
                                       qtoy_dot(p[4 + qtoy_s2[a][c]], p[1 + b]) +
                                       qtoy_dot(p[4 + qtoy_s2[b][c]], p[1 + a]) + qtoy_dot(p[0], p[10 + k]));
            }
        }
        if (with_time) {
            j->rt += 2.0 * w * qtoy_dot(p[0], pt[0]);
            j->abs_t[0] += 2.0 * w * ab[0] * abt[0];
            j->rtt += 2.0 * w * (qtoy_dot(pt[0], pt[0]) + qtoy_dot(p[0], ptt));
            j->abs_t[1] += 2.0 * w * (abt[0] * abt[0] + ab[0] * abtt);
            for (int a = 0; a < 3; ++a) {
                j->gt[a] += 2.0 * w * (qtoy_dot(pt[0], p[1 + a]) + qtoy_dot(p[0], pt[1 + a]));
                j->abs_t[2 + a] += 2.0 * w * (abt[0] * ab[1 + a] + ab[0] * abt[1 + a]);
            }
            for (int k = 0; k < 6; ++k) {
                int a = qtoy_i2[k][0], b = qtoy_i2[k][1];
                j->ht[k] += 2.0 * w * (qtoy_dot(pt[0], p[4 + k]) + qtoy_dot(pt[1 + a], p[1 + b]) +
                                       qtoy_dot(pt[1 + b], p[1 + a]) + qtoy_dot(p[0], pt[4 + k]));
            }
        }
    }
}

/* ---- small linear algebra ---- */

void qtoy_sym_eig(int n, const double *Ain, double *w, double *V)
{
    double A[64], U[64];
    for (int i = 0; i < n * n; ++i) { A[i] = Ain[i]; U[i] = 0.0; }
    for (int i = 0; i < n; ++i) U[i * n + i] = 1.0;
    for (int sweep = 0; sweep < 60; ++sweep) {
        double off = 0.0, diag = 0.0;
        for (int p = 0; p < n; ++p) {
            diag += fabs(A[p * n + p]);
            for (int q = p + 1; q < n; ++q) off += fabs(A[p * n + q]);
        }
        if (off <= 1e-300 || off <= 1e-18 * diag) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p * n + q];
                if (apq == 0.0) continue;
                double th = (A[q * n + q] - A[p * n + p]) / (2.0 * apq);
                double tn = (th >= 0.0 ? 1.0 : -1.0) / (fabs(th) + hypot(1.0, th));
                double c = 1.0 / hypot(1.0, tn), sn = tn * c;
                for (int k = 0; k < n; ++k) {
                    double akp = A[k * n + p], akq = A[k * n + q];
                    A[k * n + p] = c * akp - sn * akq;
                    A[k * n + q] = sn * akp + c * akq;
                }
                for (int k = 0; k < n; ++k) {
                    double apk = A[p * n + k], aqk = A[q * n + k];
                    A[p * n + k] = c * apk - sn * aqk;
                    A[q * n + k] = sn * apk + c * aqk;
                }
                for (int k = 0; k < n; ++k) {
                    double ukp = U[k * n + p], ukq = U[k * n + q];
                    U[k * n + p] = c * ukp - sn * ukq;
                    U[k * n + q] = sn * ukp + c * ukq;
                }
            }
        }
    }
    for (int i = 0; i < n; ++i) w[i] = A[i * n + i];
    for (int i = 0; i < n; ++i) {
        int best = i;
        for (int k = i + 1; k < n; ++k) {
            if (w[k] < w[best]) best = k;
        }
        if (best != i) {
            double t = w[i]; w[i] = w[best]; w[best] = t;
            for (int k = 0; k < n; ++k) {
                double u = U[k * n + i]; U[k * n + i] = U[k * n + best]; U[k * n + best] = u;
            }
        }
    }
    if (V) memcpy(V, U, (size_t)(n * n) * sizeof(double));
}

void qtoy_inertia(int n, const double *Ain, const double *abs_a, double rtol, int *n_pos, int *n_neg, double *w)
{
    double A[16], E[16], D[4], S[16] = {0.0}, ev[4], V[16];
    for (int i = 0; i < n * n; ++i) {
        E[i] = 64.0 * DBL_EPSILON * (abs_a ? abs_a[i] : fabs(Ain[i]));
        A[i] = fabs(Ain[i]) <= E[i] ? 0.0 : Ain[i];
    }
    /* equilibrate on the larger of each entry and its roundoff bound, so that noise is never scaled up */
    for (int i = 0; i < n; ++i) D[i] = 1.0;
    for (int it = 0; it < 12; ++it) {
        double f[4];
        for (int i = 0; i < n; ++i) {
            double m = 0.0;
            for (int k = 0; k < n; ++k) m = fmax(m, D[i] * fmax(fabs(A[i * n + k]), E[i * n + k]) * D[k]);
            f[i] = m > 0.0 ? 1.0 / sqrt(m) : 1.0;
        }
        for (int i = 0; i < n; ++i) D[i] *= f[i];
    }
    double norm = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int k = 0; k < n; ++k) {
            S[i * n + k] = D[i] * A[i * n + k] * D[k];
            norm = fmax(norm, fabs(S[i * n + k]));
        }
    }
    qtoy_sym_eig(n, S, ev, V);
    *n_pos = *n_neg = 0;
    for (int m = 0; m < n; ++m) {
        double bound = 0.0;
        for (int i = 0; i < n; ++i) {
            for (int k = 0; k < n; ++k) bound += fabs(V[i * n + m] * V[k * n + m]) * D[i] * E[i * n + k] * D[k];
        }
        double thr = fmax(bound, rtol * norm);
        if (ev[m] > thr) ++*n_pos;
        else if (ev[m] < -thr) ++*n_neg;
    }
    if (w) qtoy_sym_eig(n, Ain, w, NULL);
}

/* solves A x = b with partial pivoting, n <= 8; returns -1 when singular */
static int qtoy_solve(int n, double *A, double *b)
{
    for (int c = 0; c < n; ++c) {
        int p = c;
        for (int r = c + 1; r < n; ++r) {
            if (fabs(A[r * n + c]) > fabs(A[p * n + c])) p = r;
        }
        if (!(fabs(A[p * n + c]) > 1e-300)) return -1;
        if (p != c) {
            for (int k = 0; k < n; ++k) { double t = A[c * n + k]; A[c * n + k] = A[p * n + k]; A[p * n + k] = t; }
            double t = b[c]; b[c] = b[p]; b[p] = t;
        }
        for (int r = c + 1; r < n; ++r) {
            double f = A[r * n + c] / A[c * n + c];
            for (int k = c; k < n; ++k) A[r * n + k] -= f * A[c * n + k];
            b[r] -= f * b[c];
        }
    }
    for (int r = n - 1; r >= 0; --r) {
        for (int k = r + 1; k < n; ++k) b[r] -= A[r * n + k] * b[k];
        b[r] /= A[r * n + r];
    }
    return 0;
}

/* ---- critical points ---- */

static double qtoy_energy_scale(const qtoy_model *md)
{
    double lo = 1e300, hi = -1e300;
    for (int k = 0; k < md->n_mode; ++k) {
        lo = fmin(lo, md->mode[k].energy);
        hi = fmax(hi, md->mode[k].energy);
    }
    double w = hi - lo;
    for (int c = 0; c < md->n_center; ++c) w = fmax(w, fabs(md->center[c].omega));
    return w;
}

void qtoy_search_default(const qtoy_model *md, qtoy_search *s)
{
    double margin = 2.5 * qtoy_longest(md);
    for (int k = 0; k < 3; ++k) {
        s->box_lo[k] = 1e300;
        s->box_hi[k] = -1e300;
        for (int c = 0; c < md->n_center; ++c) {
            double a = fabs(md->center[c].amp[k]);
            s->box_lo[k] = fmin(s->box_lo[k], md->center[c].R0[k] - a);
            s->box_hi[k] = fmax(s->box_hi[k], md->center[c].R0[k] + a);
        }
        s->box_lo[k] -= margin;
        s->box_hi[k] += margin;
    }
    s->n_grid = 9;
    s->n_time = 13;
    s->t0 = 0.0;
    double w = qtoy_energy_scale(md);
    s->t1 = w > 0.0 ? 2.0 * QTOY_PI / w : 1.0;
    s->rtol = 1e-7;
    double l = qtoy_extent(md);
    s->rho_floor = 1e-9 / (l * l * l);
}

static int qtoy_inside(const qtoy_search *s, const double x[3])
{
    for (int k = 0; k < 3; ++k) {
        if (!(x[k] >= s->box_lo[k] && x[k] <= s->box_hi[k])) return 0;
    }
    return 1;
}

static int qtoy_near_point_nucleus(const qtoy_model *md, double t, const double x[3], double tol)
{
    for (int i = 0; i < md->n_orbital; ++i) {
        const qtoy_orbital *o = &md->orbital[i];
        if (o->kind >= QTOY_GAUSS_S || md->center[o->center].smooth > 0.0) continue;
        double R[3];
        qtoy_center_position(md, o->center, t, R);
        if (hypot(hypot(x[0] - R[0], x[1] - R[1]), x[2] - R[2]) < tol) return 1;
    }
    return 0;
}

static void qtoy_classify(const qtoy_model *md, const qtoy_search *s, int dim, const double x[4], qtoy_cp *cp)
{
    qtoy_jet j;
    qtoy_eval(md, x, x[3], 2, 1, 0, &j);
    double H[16], Ab[16];
    int np, nn;
    memset(cp, 0, sizeof(*cp));
    if (dim == 3) {
        qtoy_hessian3(&j, H);
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) Ab[3 * a + b] = j.abs_h[qtoy_s2[a][b]];
        }
    } else {
        qtoy_hessian4(&j, H);
        for (int a = 0; a < 3; ++a) {
            for (int b = 0; b < 3; ++b) Ab[4 * a + b] = j.abs_h[qtoy_s2[a][b]];
            Ab[4 * a + 3] = Ab[12 + a] = j.abs_t[2 + a];
        }
        Ab[15] = j.abs_t[1];
    }
    qtoy_inertia(dim, H, Ab, s->rtol, &np, &nn, cp->eig);
    for (int k = 0; k < 3; ++k) cp->x[k] = x[k];
    cp->t = x[3];
    cp->rho = j.rho;
    cp->rank = np + nn;
    cp->signature = np - nn;
    cp->center = -1;
    if (j.rho <= 1e-18 * j.abs_rho && j.abs_rho >= s->rho_floor) cp->flags |= QTOY_CP_NODE;
    if (cp->rank < dim) cp->flags |= QTOY_CP_DEGENERATE;
}

/* damped Newton iteration for grad rho = 0 (dim 3) or (grad rho, d rho/dt) = 0 (dim 4), with a pseudo-inverse that
 * drops null directions, so that it also converges on degenerate sets. Returns 0 when converged inside the box. */
int32_t qtoy_newton(const qtoy_model *md, const qtoy_search *s, int dim, double x[4], qtoy_cp *out)
{
    double L = qtoy_extent(md), W = qtoy_energy_scale(md);
    double T = W > 0.0 ? 1.0 / W : 1.0;
    double sc[4] = {L, L, L, T};
    double prev = 1e300;
    int small = 0;
    for (int it = 0; it < 60; ++it) {
        qtoy_jet j;
        qtoy_eval(md, x, x[3], 2, dim == 4, 0, &j);
        if (j.at_cusp) return -1;
        double H[16], g[4], ev[4], V[16], step[4] = {0.0, 0.0, 0.0, 0.0};
        if (dim == 3) qtoy_hessian3(&j, H);
        else qtoy_hessian4(&j, H);
        for (int a = 0; a < 3; ++a) g[a] = j.g[a];
        g[3] = j.rt;
        /* in units of the length and time scales */
        double big = 0.0;
        for (int a = 0; a < dim; ++a) {
            g[a] *= sc[a];
            for (int b = 0; b < dim; ++b) {
                H[a * dim + b] *= sc[a] * sc[b];
                big = fmax(big, fabs(H[a * dim + b]));
            }
        }
        if (!(big > 0.0)) return -1;
        qtoy_sym_eig(dim, H, ev, V);
        for (int k = 0; k < dim; ++k) {
            if (fabs(ev[k]) <= 1e-11 * big) continue;
            double p = 0.0;
            for (int a = 0; a < dim; ++a) p += V[a * dim + k] * g[a];
            for (int a = 0; a < dim; ++a) step[a] -= V[a * dim + k] * p / ev[k];
        }
        double len = 0.0, gn = 0.0;
        for (int a = 0; a < dim; ++a) { len += step[a] * step[a]; gn += g[a] * g[a]; }
        len = sqrt(len);
        gn = sqrt(gn);
        double cap = 0.35;
        double f = len > cap ? cap / len : 1.0;
        for (int a = 0; a < dim; ++a) x[a] += f * step[a] * sc[a];
        if (!qtoy_inside(s, x)) return -1;
        if (dim == 4) {
            double span = s->t1 - s->t0;
            if (x[3] < s->t0 - span || x[3] > s->t1 + span) return -1;
        }
        /* converged: the step is small and the gradient is small beside the curvature */
        if (len < 1e-9 && gn <= 1e-7 * big) {
            if (++small >= 2 || len < 1e-13 || len >= prev) {
                if (qtoy_near_point_nucleus(md, x[3], x, 1e-6 * L)) return -1;
                if (out) qtoy_classify(md, s, dim, x, out);
                return 0;
            }
        }
        prev = len;
    }
    return -1;
}

static int qtoy_same(const qtoy_model *md, const qtoy_cp *a, const qtoy_cp *b, int dim)
{
    double L = qtoy_extent(md), W = qtoy_energy_scale(md);
    double tol = ((a->flags | b->flags) & QTOY_CP_DEGENERATE) ? 3e-3 : 2e-5;
    double d = hypot(hypot(a->x[0] - b->x[0], a->x[1] - b->x[1]), a->x[2] - b->x[2]);
    if (d > tol * L) return 0;
    if (dim == 4 && fabs(a->t - b->t) * (W > 0.0 ? W : 1.0) > tol) return 0;
    return 1;
}

static void qtoy_keep(const qtoy_model *md, const qtoy_search *s, int dim, const qtoy_cp *c, qtoy_cp *cp,
                      int32_t max_cp, int32_t *n)
{
    if (!(c->flags & QTOY_CP_NODE) && c->rho < s->rho_floor) return;
    for (int i = 0; i < *n && i < max_cp; ++i) {
        if (qtoy_same(md, c, &cp[i], dim)) return;
    }
    if (*n < max_cp) cp[(*n)++] = *c;
}

/* near a point nucleus rho = rho0 + gs . d + slope |d|: a cusp maximum when |gs| < -slope */
int32_t qtoy_cusp_kind(const qtoy_model *md, int32_t c, double t, double *rho, double *margin)
{
    if (md->center[c].smooth > 0.0) return 0;
    int slater = 0;
    for (int i = 0; i < md->n_orbital; ++i) {
        if (md->orbital[i].center == c && md->orbital[i].kind < QTOY_SLATER_2P) slater = 1;
    }
    if (!slater) return 0;
    double R[3];
    qtoy_center_position(md, c, t, R);
    /* symmetric differences cancel the linear and the cusp part separately */
    double e = 1e-6 * qtoy_length(md, c);
    double gs[3], sum = 0.0;
    qtoy_jet j0;
    qtoy_eval(md, R, t, 1, 0, 0, &j0);
    for (int k = 0; k < 3; ++k) {
        double x[3] = {R[0], R[1], R[2]};
        qtoy_jet p, m;
        x[k] = R[k] + e;
        qtoy_eval(md, x, t, 1, 0, 0, &p);
        x[k] = R[k] - e;
        qtoy_eval(md, x, t, 1, 0, 0, &m);
        gs[k] = (p.rho - m.rho) / (2.0 * e);
        sum += (p.rho + m.rho - 2.0 * j0.rho) / (2.0 * e);
    }
    double slope = sum / 3.0, g = sqrt(gs[0] * gs[0] + gs[1] * gs[1] + gs[2] * gs[2]);
    double scale = j0.abs_rho / qtoy_length(md, c);
    if (rho) *rho = j0.rho;
    if (margin) *margin = scale > 0.0 ? (fabs(slope) - g) / scale : 0.0;
    if (!(fabs(slope) > 1e-4 * scale) || !(g < fabs(slope))) return 0;
    return slope < 0.0 ? -3 : 3;
}

static void qtoy_cusps(const qtoy_model *md, const qtoy_search *s, double t, qtoy_cp *cp, int32_t max_cp, int32_t *n)
{
    for (int c = 0; c < md->n_center; ++c) {
        double rho = 0.0;
        int32_t kind = qtoy_cusp_kind(md, c, t, &rho, NULL);
        if (!kind || rho < s->rho_floor || *n >= max_cp) continue;
        qtoy_cp q;
        memset(&q, 0, sizeof(q));
        qtoy_center_position(md, c, t, q.x);
        q.t = t;
        q.rho = rho;
        q.rank = 3;
        q.signature = kind;
        q.flags = QTOY_CP_CUSP;
        q.center = c;
        cp[(*n)++] = q;
    }
}

/* seed i of the geometric and grid seeds; returns 0 past the end */
static int qtoy_seed(const qtoy_model *md, const qtoy_search *s, double t, int64_t i, double x[3])
{
    int nc = md->n_center;
    double R[QTOY_MAX_CENTERS][3];
    for (int c = 0; c < nc; ++c) qtoy_center_position(md, c, t, R[c]);
    /* centres and points between pairs */
    int64_t np = (int64_t)nc * nc;
    if (i < 3 * np) {
        int a = (int)(i % nc), b = (int)((i / nc) % nc), f = (int)(i / np);
        double w = f == 0 ? 0.5 : (f == 1 ? 0.3 : 0.9);
        double L = qtoy_extent(md);
        for (int k = 0; k < 3; ++k) x[k] = w * R[a][k] + (1.0 - w) * R[b][k] + (a == b ? 0.07 * L * (f - 1) : 0.0);
        return 1;
    }
    i -= 3 * np;
    /* centroids of every subset of three or four centres */
    if (i < ((int64_t)1 << nc)) {
        int cnt = 0;
        double c[3] = {0.0, 0.0, 0.0};
        for (int a = 0; a < nc; ++a) {
            if (i & ((int64_t)1 << a)) {
                ++cnt;
                for (int k = 0; k < 3; ++k) c[k] += R[a][k];
            }
        }
        for (int k = 0; k < 3; ++k) x[k] = cnt ? c[k] / cnt : R[0][k];
        return 1;
    }
    i -= ((int64_t)1 << nc);
    int n = s->n_grid;
    if (i >= (int64_t)n * n * n) return 0;
    int64_t ix[3] = {i % n, (i / n) % n, i / ((int64_t)n * n)};
    static const double off[3] = {0.4871, 0.5093, 0.4967}; /* off the symmetry planes */
    for (int k = 0; k < 3; ++k) x[k] = s->box_lo[k] + (s->box_hi[k] - s->box_lo[k]) * ((double)ix[k] + off[k]) / n;
    return 1;
}

int32_t qtoy_find_cps(const qtoy_model *md, const qtoy_search *s, double t, qtoy_cp *cp, int32_t max_cp)
{
    int32_t n = 0;
    qtoy_cusps(md, s, t, cp, max_cp, &n);
    double x[4];
    for (int64_t i = 0; qtoy_seed(md, s, t, i, x); ++i) {
        qtoy_cp c;
        x[3] = t;
        if (qtoy_newton(md, s, 3, x, &c) == 0) qtoy_keep(md, s, 3, &c, cp, max_cp, &n);
    }
    /* seeds along the eigenvectors of every point found: neighbours of a point close to a fold have small Newton
     * basins that a grid misses */
    double L = qtoy_extent(md);
    static const double dist[6] = {0.03, 0.08, 0.2, 0.45, 0.9, 1.8};
    for (int32_t i = 0; i < n && i < max_cp; ++i) {
        if (cp[i].flags) continue;
        qtoy_jet j;
        double H[9], ev[3], V[9];
        qtoy_eval(md, cp[i].x, t, 2, 0, 0, &j);
        qtoy_hessian3(&j, H);
        qtoy_sym_eig(3, H, ev, V);
        for (int a = 0; a < 3; ++a) {
            for (int k = 0; k < 12; ++k) {
                qtoy_cp c;
                for (int q = 0; q < 3; ++q) x[q] = cp[i].x[q] + ((k & 1) ? -1.0 : 1.0) * dist[k / 2] * L * V[3 * q + a];
                x[3] = t;
                if (qtoy_newton(md, s, 3, x, &c) == 0) qtoy_keep(md, s, 3, &c, cp, max_cp, &n);
            }
        }
    }
    return n;
}

int32_t qtoy_find_spacetime_cps(const qtoy_model *md, const qtoy_search *s, qtoy_cp *cp, int32_t max_cp)
{
    int32_t n = 0;
    qtoy_cp slice[64];
    double span = s->t1 - s->t0;
    for (int it = 0; it < s->n_time; ++it) {
        double t = s->t0 + span * (double)it / s->n_time;
        int32_t ns = qtoy_find_cps(md, s, t, slice, 64);
        qtoy_search coarse = *s;
        coarse.n_grid = s->n_grid > 5 ? 5 : s->n_grid;
        for (int64_t i = 0;; ++i) {
            double x[4];
            if (i < ns) {
                for (int k = 0; k < 3; ++k) x[k] = slice[i].x[k];
                if (slice[i].flags & QTOY_CP_CUSP) continue;
            } else if (!qtoy_seed(md, &coarse, t, i - ns, x)) {
                break;
            }
            x[3] = t;
            qtoy_cp c;
            if (qtoy_newton(md, s, 4, x, &c) != 0) continue;
            if (c.t < s->t0 - 1e-9 * span || c.t >= s->t1 - 1e-9 * span) continue;
            qtoy_keep(md, s, 4, &c, cp, max_cp, &n);
        }
    }
    return n;
}

int32_t qtoy_fold_newton(const qtoy_model *md, const qtoy_search *s, double x[3], double *t, double v[3],
                         qtoy_fold *out)
{
    double L = qtoy_extent(md), W = qtoy_energy_scale(md);
    double T = W > 0.0 ? 1.0 / W : 1.0;
    for (int it = 0; it < 60; ++it) {
        qtoy_jet j;
        qtoy_eval(md, x, *t, 3, 1, 0, &j);
        if (j.at_cusp) return -1;
        double H[9], J[49], F[7];
        qtoy_hessian3(&j, H);
        double big = 0.0;
        for (int i = 0; i < 9; ++i) big = fmax(big, fabs(H[i]) * L * L);
        if (!(big > 0.0)) return -1;
        memset(J, 0, sizeof(J));
        for (int a = 0; a < 3; ++a) {
            F[a] = j.g[a] * L / big;
            double hv = 0.0, htv = 0.0;
            for (int b = 0; b < 3; ++b) {
                hv += H[3 * a + b] * v[b];
                J[7 * a + b] = H[3 * a + b] * L * L / big;
                J[7 * (3 + a) + 4 + b] = H[3 * a + b] * L * L / big;
                double d = 0.0;
                for (int c = 0; c < 3; ++c) d += qtoy_third(&j, a, c, b) * v[c];
                J[7 * (3 + a) + b] = d * L * L * L / big;
                htv += j.ht[qtoy_s2[a][b]] * v[b];
            }
            J[7 * a + 3] = j.gt[a] * L * T / big;
            J[7 * (3 + a) + 3] = htv * L * L * T / big;
            F[3 + a] = hv * L * L / big;
        }
        F[6] = 0.5 * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2] - 1.0);
        for (int b = 0; b < 3; ++b) J[7 * 6 + 4 + b] = v[b];
        double res = 0.0;
        for (int i = 0; i < 7; ++i) res = fmax(res, fabs(F[i]));
        if (qtoy_solve(7, J, F) != 0) return -1;
        double len = 0.0;
        for (int i = 0; i < 4; ++i) len = fmax(len, fabs(F[i]));
        double f = len > 0.25 ? 0.25 / len : 1.0;
        for (int a = 0; a < 3; ++a) { x[a] -= f * F[a] * L; v[a] -= f * F[4 + a]; }
        *t -= f * F[3] * T;
        double nv = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        if (!(nv > 1e-8)) return -1;
        for (int a = 0; a < 3; ++a) v[a] /= nv;
        if (!qtoy_inside(s, x)) return -1;
        if (len < 1e-8 && res < 1e-8) {
            if (!out) return 0;
            qtoy_eval(md, x, *t, 3, 1, 0, &j);
            memset(out, 0, sizeof(*out));
            double a3 = 0.0, b1 = 0.0;
            for (int a = 0; a < 3; ++a) {
                out->x[a] = x[a];
                out->v[a] = v[a];
                b1 += v[a] * j.gt[a];
                for (int b = 0; b < 3; ++b) {
                    for (int c = 0; c < 3; ++c) a3 += v[a] * v[b] * v[c] * qtoy_third(&j, a, b, c);
                }
            }
            out->t = *t;
            out->rho = j.rho;
            out->a = a3;
            out->b = b1;
            /* the spatial Hessian restricted to the plane across the null direction */
            qtoy_hessian3(&j, H);
            double e1[3] = {0.0, 0.0, 0.0}, e2[3], M[4] = {0.0}, ev[2];
            int ax = fabs(v[0]) < 0.6 ? 0 : (fabs(v[1]) < 0.6 ? 1 : 2);
            for (int k = 0; k < 3; ++k) e1[k] = (k == ax ? 1.0 : 0.0) - v[ax] * v[k];
            double n1 = sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
            for (int k = 0; k < 3; ++k) e1[k] /= n1;
            e2[0] = v[1] * e1[2] - v[2] * e1[1];
            e2[1] = v[2] * e1[0] - v[0] * e1[2];
            e2[2] = v[0] * e1[1] - v[1] * e1[0];
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    M[0] += e1[a] * H[3 * a + b] * e1[b];
                    M[1] += e1[a] * H[3 * a + b] * e2[b];
                    M[3] += e2[a] * H[3 * a + b] * e2[b];
                }
            }
            M[2] = M[1];
            qtoy_sym_eig(2, M, ev, NULL);
            double hs = 0.0;
            for (int i = 0; i < 9; ++i) hs = fmax(hs, fabs(H[i]));
            int s2 = 0, extra = 0;
            for (int k = 0; k < 2; ++k) {
                if (fabs(ev[k]) <= 1e-6 * hs) ++extra;
                else s2 += ev[k] > 0.0 ? 1 : -1;
            }
            out->nullity = 1 + extra;
            out->sig_lo = s2 - 1;
            out->sig_hi = s2 + 1;
            if (fabs(a3) * L <= 1e-5 * hs || fabs(b1) * T <= 1e-5 * hs * L) out->birth = -1;
            else out->birth = (-b1 / a3) > 0.0;
            return 0;
        }
    }
    return -1;
}

static void qtoy_fold_try(const qtoy_model *md, const qtoy_search *s, const double x0[3], double t0, qtoy_fold *f,
                          int32_t max_f, int32_t *n)
{
    double span = s->t1 - s->t0, L = qtoy_extent(md), W = qtoy_energy_scale(md);
    double x[3] = {x0[0], x0[1], x0[2]}, v[3], tt = t0, H[9], ev[3], V[9];
    qtoy_jet j;
    qtoy_eval(md, x, t0, 2, 0, 0, &j);
    qtoy_hessian3(&j, H);
    qtoy_sym_eig(3, H, ev, V);
    int m = 0;
    for (int a = 1; a < 3; ++a) {
        if (fabs(ev[a]) < fabs(ev[m])) m = a;
    }
    for (int a = 0; a < 3; ++a) v[a] = V[3 * a + m];
    qtoy_fold q;
    if (qtoy_fold_newton(md, s, x, &tt, v, &q) != 0) return;
    if (q.t < s->t0 - 1e-9 * span || q.t >= s->t1 - 1e-9 * span || !(q.rho > s->rho_floor)) return;
    for (int r = 0; r < *n; ++r) {
        double d = hypot(hypot(q.x[0] - f[r].x[0], q.x[1] - f[r].x[1]), q.x[2] - f[r].x[2]);
        if (d < 1e-3 * L && fabs(q.t - f[r].t) * W < 1e-3) return;
    }
    if (*n < max_f) f[(*n)++] = q;
}

/* the regular points of one slice */
static void qtoy_slice(const qtoy_model *md, const qtoy_search *s, double t, qtoy_cp *cp, int32_t *n)
{
    int32_t k = 0;
    int32_t m = qtoy_find_cps(md, s, t, cp, 64);
    for (int i = 0; i < m; ++i) {
        if (!(cp[i].flags & (QTOY_CP_CUSP | QTOY_CP_NODE | QTOY_CP_DEGENERATE))) cp[k++] = cp[i];
    }
    *n = k;
}

/* whether some point of either slice has no partner of its signature nearby in the other */
static int qtoy_slices_differ(const qtoy_model *md, const qtoy_cp *a, int32_t na, const qtoy_cp *b, int32_t nb)
{
    if (na != nb) return 1;
    double reach = 0.3 * qtoy_extent(md);
    for (int side = 0; side < 2; ++side) {
        const qtoy_cp *p = side ? b : a, *q = side ? a : b;
        for (int i = 0; i < na; ++i) {
            int met = 0;
            for (int k = 0; k < nb && !met; ++k) {
                met = p[i].signature == q[k].signature &&
                      hypot(hypot(p[i].x[0] - q[k].x[0], p[i].x[1] - q[k].x[1]), p[i].x[2] - q[k].x[2]) < reach;
            }
            if (!met) return 1;
        }
    }
    return 0;
}

static void qtoy_fold_events(const qtoy_model *md, const qtoy_search *s, double lo, const qtoy_cp *a, int32_t na,
                             double hi, const qtoy_cp *b, int32_t nb, int depth, qtoy_fold *f, int32_t max_f,
                             int32_t *n)
{
    if (depth < 9) {
        qtoy_cp m[64];
        int32_t nm;
        double mid = 0.5 * (lo + hi);
        qtoy_slice(md, s, mid, m, &nm);
        if (qtoy_slices_differ(md, a, na, m, nm)) {
            qtoy_fold_events(md, s, lo, a, na, mid, m, nm, depth + 1, f, max_f, n);
        }
        if (qtoy_slices_differ(md, m, nm, b, nb)) {
            qtoy_fold_events(md, s, mid, m, nm, hi, b, nb, depth + 1, f, max_f, n);
        }
        return;
    }
    for (int side = 0; side < 2; ++side) {
        const qtoy_cp *c = side ? b : a;
        int32_t nc = side ? nb : na;
        double t = side ? hi : lo;
        for (int i = 0; i < nc; ++i) {
            for (int k = i + 1; k < nc; ++k) {
                double d = hypot(hypot(c[i].x[0] - c[k].x[0], c[i].x[1] - c[k].x[1]), c[i].x[2] - c[k].x[2]);
                if (abs(c[i].signature - c[k].signature) != 2 || d > 1.5 * qtoy_extent(md)) continue;
                double x[3];
                for (int q = 0; q < 3; ++q) x[q] = 0.5 * (c[i].x[q] + c[k].x[q]);
                qtoy_fold_try(md, s, x, t, f, max_f, n);
            }
        }
    }
}

int32_t qtoy_find_folds(const qtoy_model *md, const qtoy_search *s, qtoy_fold *f, int32_t max_f)
{
    int32_t n = 0;
    double span = s->t1 - s->t0, W = qtoy_energy_scale(md);
    qtoy_cp a[64], b[64];
    int32_t na, nb;
    if (!(W > 0.0)) return 0;
    int M = 3 * s->n_time;
    double ta = s->t0 + span * 0.31 / M;
    qtoy_slice(md, s, ta, a, &na);
    for (int it = 1; it <= M; ++it) {
        double tb = s->t0 + span * ((double)it + 0.31) / M;
        qtoy_slice(md, s, tb, b, &nb);
        /* seeds from every point of every third slice, and midpoints of pairs whose signatures differ by 2 */
        if (it % 3 == 0) {
            for (int i = 0; i < nb; ++i) {
                for (int k = i; k < nb; ++k) {
                    if (k > i && abs(b[i].signature - b[k].signature) != 2) continue;
                    double x[3];
                    for (int q = 0; q < 3; ++q) x[q] = 0.5 * (b[i].x[q] + b[k].x[q]);
                    qtoy_fold_try(md, s, x, tb, f, max_f, &n);
                }
            }
        }
        /* where the two slices do not correspond, close in on the events and seed from their sides */
        if (qtoy_slices_differ(md, a, na, b, nb)) qtoy_fold_events(md, s, ta, a, na, tb, b, nb, 0, f, max_f, &n);
        memcpy(a, b, sizeof(a));
        na = nb;
        ta = tb;
    }
    return n;
}

int32_t qtoy_poincare_hopf(const qtoy_cp *cp, int32_t n, int32_t counts[4])
{
    int32_t c[4] = {0, 0, 0, 0};
    for (int i = 0; i < n; ++i) {
        if (cp[i].flags & QTOY_CP_DEGENERATE) continue;
        if ((cp[i].flags & QTOY_CP_CUSP) && cp[i].signature != -3) continue;
        int k = (cp[i].signature + 3) / 2;
        if (k >= 0 && k < 4) ++c[k];
    }
    if (counts) memcpy(counts, c, sizeof(c));
    return c[0] - c[1] + c[2] - c[3];
}

/* ---- gradient paths ---- */

static void qtoy_unit_gradient(const qtoy_model *md, double t, const double x[3], double u[3], double *lnr)
{
    qtoy_jet j;
    qtoy_eval(md, x, t, 1, 0, 1, &j);
    double n = sqrt(j.g[0] * j.g[0] + j.g[1] * j.g[1] + j.g[2] * j.g[2]);
    for (int k = 0; k < 3; ++k) u[k] = n > 0.0 ? j.g[k] / n : 0.0;
    if (lnr) *lnr = j.rho > 0.0 ? log(j.rho) + j.log_shift : -1e300;
}

int32_t qtoy_ascend(const qtoy_model *md, double t, const double x0[3], const qtoy_cp *cp, int32_t n_cp,
                    double end[3])
{
    double x[3] = {x0[0], x0[1], x0[2]}, L = qtoy_extent(md), h = 0.1 * L, u[3], lnr;
    int32_t found = -1;
    qtoy_unit_gradient(md, t, x, u, &lnr);
    for (int step = 0; step < 4000; ++step) {
        double nearest = 1e300;
        for (int i = 0; i < n_cp; ++i) {
            if (cp[i].signature != -3 || (cp[i].flags & QTOY_CP_DEGENERATE)) continue;
            double d = hypot(hypot(x[0] - cp[i].x[0], x[1] - cp[i].x[1]), x[2] - cp[i].x[2]);
            if (d < nearest) { nearest = d; found = i; }
        }
        if (nearest < 0.04 * L) break;
        double sl = fmin(h, fmax(0.5 * nearest, 0.01 * L));
        if (nearest > 8.0 * L) sl = fmin(0.2 * nearest, h);
        double m[3], um[3], y[3], uy[3], ly;
        for (int k = 0; k < 3; ++k) m[k] = x[k] + 0.5 * sl * u[k];
        qtoy_unit_gradient(md, t, m, um, NULL);
        for (int k = 0; k < 3; ++k) y[k] = x[k] + sl * um[k];
        qtoy_unit_gradient(md, t, y, uy, &ly);
        double turn = 1.0 - (uy[0] * u[0] + uy[1] * u[1] + uy[2] * u[2]);
        if ((ly < lnr || turn > 0.05) && sl > 1e-5 * L) {
            h = 0.5 * sl;
            continue;
        }
        if (ly < lnr) { found = -1; break; }
        for (int k = 0; k < 3; ++k) { x[k] = y[k]; u[k] = uy[k]; }
        lnr = ly;
        h = turn < 0.01 ? fmin(1.6 * sl, 0.25 * fmax(L, 0.2 * nearest)) : sl;
        found = -1;
    }
    if (end) memcpy(end, x, 3 * sizeof(double));
    return found;
}

void qtoy_bond_path(const qtoy_model *md, double t, const qtoy_cp *cp, int32_t n_cp, int32_t b, int32_t ends[2])
{
    qtoy_jet j;
    double H[9], ev[3], V[9], L = qtoy_extent(md);
    qtoy_eval(md, cp[b].x, t, 2, 0, 0, &j);
    qtoy_hessian3(&j, H);
    qtoy_sym_eig(3, H, ev, V);
    for (int side = 0; side < 2; ++side) {
        double x[3];
        for (int k = 0; k < 3; ++k) x[k] = cp[b].x[k] + (side ? -1.0 : 1.0) * 1e-3 * L * V[3 * k + 2];
        ends[side] = qtoy_ascend(md, t, x, cp, n_cp, NULL);
    }
}

/* ---- spacetime flows ---- */

void qtoy_flow4_rhs(const qtoy_model *md, int metric, double c, const double X[4], double F[4])
{
    qtoy_jet j;
    qtoy_eval(md, X, X[3], 1, 1, 0, &j);
    for (int k = 0; k < 3; ++k) F[k] = j.g[k];
    F[3] = (metric == QTOY_EUCLIDEAN ? 1.0 : -1.0) * j.rt / (c * c);
}

/* characteristic polynomial by Faddeev-LeVerrier, roots by Durand-Kerner in real pairs */
void qtoy_flow4_spectrum(const double H[16], int metric, double c, double re[4], double im[4])
{
    double A[16], M[16] = {0.0}, coef[5] = {1.0, 0.0, 0.0, 0.0, 0.0};
    /* g^{-1/2} H g^{-1/2} up to the sign of the time row: same spectrum as g^{-1} H */
    for (int a = 0; a < 4; ++a) {
        for (int b = 0; b < 4; ++b) {
            double v = H[4 * a + b];
            if (a == 3) v /= c;
            if (b == 3) v /= c;
            if (a == 3 && metric == QTOY_LORENTZIAN) v = -v;
            A[4 * a + b] = v;
        }
    }
    double norm = 0.0;
    for (int i = 0; i < 16; ++i) norm = fmax(norm, fabs(A[i]));
    if (!(norm > 0.0)) {
        for (int i = 0; i < 4; ++i) re[i] = im[i] = 0.0;
        return;
    }
    if (metric == QTOY_EUCLIDEAN) { /* similar to a symmetric matrix: the eigenvalues are real */
        qtoy_sym_eig(4, A, re, NULL);
        for (int i = 0; i < 4; ++i) im[i] = 0.0;
        return;
    }
    for (int i = 0; i < 16; ++i) A[i] /= norm;
    for (int k = 1; k <= 4; ++k) {
        double N[16];
        for (int a = 0; a < 4; ++a) {
            for (int b = 0; b < 4; ++b) {
                double s = 0.0;
                for (int m = 0; m < 4; ++m) s += A[4 * a + m] * (M[4 * m + b] + (m == b ? coef[k - 1] : 0.0));
                N[4 * a + b] = s;
            }
        }
        memcpy(M, N, sizeof(M));
        coef[k] = -(M[0] + M[5] + M[10] + M[15]) / k;
    }
    qtoy_cplx z[4] = {{0.9, 0.4}, {-0.7, 0.6}, {-0.5, -0.8}, {0.6, -0.7}};
    for (int it = 0; it < 500; ++it) {
        double moved = 0.0;
        for (int i = 0; i < 4; ++i) {
            qtoy_cplx p = {1.0, 0.0}, q = {1.0, 0.0};
            for (int k = 1; k <= 4; ++k) {
                double pr = p.re * z[i].re - p.im * z[i].im + coef[k];
                p.im = p.re * z[i].im + p.im * z[i].re;
                p.re = pr;
            }
            for (int k = 0; k < 4; ++k) {
                if (k == i) continue;
                double dr = z[i].re - z[k].re, di = z[i].im - z[k].im;
                double qr = q.re * dr - q.im * di;
                q.im = q.re * di + q.im * dr;
                q.re = qr;
            }
            double den = q.re * q.re + q.im * q.im;
            if (!(den > 1e-300)) { z[i].re += 1e-6; moved = 1.0; continue; }
            double sr = (p.re * q.re + p.im * q.im) / den, si = (p.im * q.re - p.re * q.im) / den;
            z[i].re -= sr;
            z[i].im -= si;
            moved = fmax(moved, fabs(sr) + fabs(si));
        }
        if (moved < 1e-15) break;
    }
    for (int i = 0; i < 4; ++i) {
        re[i] = z[i].re * norm;
        /* repeated roots are only found to the square root of the machine precision */
        im[i] = fabs(z[i].im) < 1e-6 ? 0.0 : z[i].im * norm;
    }
}

/* ---- closed-form integrals ---- */

/* int x^n exp(-k x) dx from 0 to R (R < 0: to infinity) */
static double qtoy_moment(int n, double k, double R)
{
    double full = 1.0 / k;
    for (int i = 1; i <= n; ++i) full *= i / k;
    if (R < 0.0) return full;
    double x = k * R;
    if (x < 1.0) {
        /* the series of the lower incomplete gamma function, free of cancellation */
        double term = 1.0 / (n + 1), sum = term;
        for (int i = 1; i < 40; ++i) {
            term *= x / (n + 1 + i);
            sum += term;
        }
        return sum * exp(-x) * pow(R, n + 1);
    }
    double t = 1.0, s = 1.0;
    for (int i = 1; i <= n; ++i) { t *= x / i; s += t; }
    return full * (1.0 - exp(-x) * s);
}

/* a Slater radial factor as sum c[n] r^n exp(-k r), n <= 1 */
static void qtoy_slater_poly(const qtoy_model *md, const qtoy_orbital *o, double c[2], double *k)
{
    double z = o->scale / qtoy_length(md, o->center);
    c[0] = c[1] = 0.0;
    if (o->kind == QTOY_SLATER_1S) {
        c[0] = sqrt(z * z * z / QTOY_PI);
        *k = z;
    } else if (o->kind == QTOY_SLATER_2S) {
        double N = pow(z, 1.5) / (4.0 * sqrt(2.0 * QTOY_PI));
        c[0] = 2.0 * N;
        c[1] = -z * N;
        *k = 0.5 * z;
    } else {
        c[1] = pow(z, 2.5) / (4.0 * sqrt(2.0 * QTOY_PI));
        *k = 0.5 * z;
    }
}

static void qtoy_slater_same(const qtoy_model *md, const qtoy_orbital *a, const qtoy_orbital *b, double *S,
                             double *T)
{
    int pa = a->kind == QTOY_SLATER_2P, pb = b->kind == QTOY_SLATER_2P;
    *S = *T = 0.0;
    if (pa != pb || (pa && a->axis != b->axis)) return;
    double ca[2], cb[2], ka, kb;
    qtoy_slater_poly(md, a, ca, &ka);
    qtoy_slater_poly(md, b, cb, &kb);
    double ang = pa ? 4.0 * QTOY_PI / 3.0 : 4.0 * QTOY_PI;
    /* derivative of c0 + c1 r times exp(-k r) = (c1 - k c0) - k c1 r */
    double da[2] = {ca[1] - ka * ca[0], -ka * ca[1]}, db[2] = {cb[1] - kb * cb[0], -kb * cb[1]};
    for (int n = 0; n < 2; ++n) {
        for (int m = 0; m < 2; ++m) {
            *S += ang * ca[n] * cb[m] * qtoy_moment(n + m + 2, ka + kb, -1.0);
            *T += 0.5 * ang * da[n] * db[m] * qtoy_moment(n + m + 2, ka + kb, -1.0);
            if (pa && ca[n] != 0.0 && cb[m] != 0.0) *T += ang * ca[n] * cb[m] * qtoy_moment(n + m, ka + kb, -1.0);
        }
    }
}

/* two unsmoothed 1s Slaters a distance R apart; -1 where the unequal-exponent form would cancel badly */
static int qtoy_slater_pair(double a, double b, double R, double *S, double *T)
{
    double N = sqrt(a * a * a / QTOY_PI) * sqrt(b * b * b / QTOY_PI);
    double s, v; /* int exp(-a rA - b rB), and the same over rB */
    if (fabs(a - b) <= 1e-13 * (a + b)) {
        double z = 0.5 * (a + b);
        s = QTOY_PI * exp(-z * R) * (1.0 + z * R + z * z * R * R / 3.0) / (z * z * z);
        v = QTOY_PI * exp(-z * R) * (1.0 + z * R) / (z * z);
    } else {
        if (fabs(a - b) < 0.04 * (a + b)) return -1;
        double D = a * a - b * b, ea = exp(-a * R), eb = exp(-b * R), f = eb - ea;
        s = 4.0 * QTOY_PI / R * (2.0 * b * R * ea / (D * D) + 2.0 * a * R * eb / (D * D) - 8.0 * a * b * f / (D * D * D));
        v = -4.0 * QTOY_PI / R * (R * ea / D - 2.0 * a * f / (D * D));
    }
    *S = N * s;
    *T = N * (-0.5 * b * b * s + b * v);
    return 0;
}

static double qtoy_gauss_1d(int i, int j, double PA, double PB, double p)
{
    if (i < 0 || j < 0) return 0.0;
    if (i == 0 && j == 0) return 1.0;
    if (i > 0) {
        return PA * qtoy_gauss_1d(i - 1, j, PA, PB, p) +
               ((i - 1) * qtoy_gauss_1d(i - 2, j, PA, PB, p) + j * qtoy_gauss_1d(i - 1, j - 1, PA, PB, p)) / (2.0 * p);
    }
    return PB * qtoy_gauss_1d(0, j - 1, PA, PB, p) + (j - 1) * qtoy_gauss_1d(0, j - 2, PA, PB, p) / (2.0 * p);
}

static void qtoy_gauss_pair(const qtoy_model *md, const qtoy_orbital *oa, const double A[3], const qtoy_orbital *ob,
                            const double B[3], double *S, double *T)
{
    double ia = oa->scale / qtoy_length(md, oa->center), ib = ob->scale / qtoy_length(md, ob->center);
    double a = ia * ia, b = ib * ib, p = a + b;
    double Na = pow(2.0 * a / QTOY_PI, 0.75) * (oa->kind == QTOY_GAUSS_P ? 2.0 * ia : 1.0);
    double Nb = pow(2.0 * b / QTOY_PI, 0.75) * (ob->kind == QTOY_GAUSS_P ? 2.0 * ib : 1.0);
    double s1[3], t1[3];
    for (int k = 0; k < 3; ++k) {
        int la = oa->kind == QTOY_GAUSS_P && oa->axis == k, lb = ob->kind == QTOY_GAUSS_P && ob->axis == k;
        double P = (a * A[k] + b * B[k]) / p;
        double pref = exp(-a * b / p * (A[k] - B[k]) * (A[k] - B[k])) * sqrt(QTOY_PI / p);
        double PA = P - A[k], PB = P - B[k];
        s1[k] = pref * qtoy_gauss_1d(la, lb, PA, PB, p);
        /* d/dx x^l e^{-a x^2} = l x^{l-1} - 2a x^{l+1} */
        t1[k] = pref * ((la && lb ? qtoy_gauss_1d(0, 0, PA, PB, p) : 0.0) -
                        (la ? 2.0 * b * qtoy_gauss_1d(0, lb + 1, PA, PB, p) : 0.0) -
                        (lb ? 2.0 * a * qtoy_gauss_1d(la + 1, 0, PA, PB, p) : 0.0) +
                        4.0 * a * b * qtoy_gauss_1d(la + 1, lb + 1, PA, PB, p));
    }
    *S = Na * Nb * s1[0] * s1[1] * s1[2];
    *T = 0.5 * Na * Nb * (t1[0] * s1[1] * s1[2] + s1[0] * t1[1] * s1[2] + s1[0] * s1[1] * t1[2]);
}

int32_t qtoy_whole_space(const qtoy_model *md, double t, double *N, double *G)
{
    double Ns = 0.0, Gs = 0.0;
    for (int g = 0; g < md->n_group; ++g) {
        double cr[QTOY_MAX_ORBITALS] = {0.0}, ci[QTOY_MAX_ORBITALS] = {0.0};
        for (int k = 0; k < md->n_mode; ++k) {
            const qtoy_mode *m = &md->mode[k];
            if (m->group != g) continue;
            double co = cos(m->energy * t), si = sin(m->energy * t);
            for (int i = 0; i < md->n_orbital; ++i) {
                cr[i] += m->re[i] * co + m->im[i] * si;
                ci[i] += m->im[i] * co - m->re[i] * si;
            }
        }
        for (int i = 0; i < md->n_orbital; ++i) {
            for (int j = 0; j < md->n_orbital; ++j) {
                double w = md->weight[g] * (cr[i] * cr[j] + ci[i] * ci[j]);
                if (w == 0.0) continue;
                const qtoy_orbital *a = &md->orbital[i], *b = &md->orbital[j];
                double A[3], B[3], S, T;
                qtoy_center_position(md, a->center, t, A);
                qtoy_center_position(md, b->center, t, B);
                double R = hypot(hypot(A[0] - B[0], A[1] - B[1]), A[2] - B[2]);
                int ga = a->kind >= QTOY_GAUSS_S, gb = b->kind >= QTOY_GAUSS_S;
                if (ga && gb) {
                    qtoy_gauss_pair(md, a, A, b, B, &S, &T);
                } else if (ga || gb || md->center[a->center].smooth > 0.0 || md->center[b->center].smooth > 0.0) {
                    return -1;
                } else if (R == 0.0) {
                    qtoy_slater_same(md, a, b, &S, &T);
                } else if (a->kind == QTOY_SLATER_1S && b->kind == QTOY_SLATER_1S) {
                    if (qtoy_slater_pair(a->scale / qtoy_length(md, a->center),
                                         b->scale / qtoy_length(md, b->center), R, &S, &T) != 0) {
                        return -1;
                    }
                } else {
                    return -1;
                }
                Ns += w * S;
                Gs += w * T / md->m;
            }
        }
    }
    *N = Ns;
    *G = Gs;
    return 0;
}

int32_t qtoy_ball_population(const qtoy_model *md, double t, double R, double *N)
{
    for (int i = 0; i < md->n_orbital; ++i) {
        const qtoy_orbital *o = &md->orbital[i];
        if (o->center != 0 || o->kind > QTOY_SLATER_2S || md->center[0].smooth > 0.0) return -1;
    }
    double sum = 0.0;
    for (int g = 0; g < md->n_group; ++g) {
        double cr[QTOY_MAX_ORBITALS] = {0.0}, ci[QTOY_MAX_ORBITALS] = {0.0};
        for (int k = 0; k < md->n_mode; ++k) {
            const qtoy_mode *m = &md->mode[k];
            if (m->group != g) continue;
            double co = cos(m->energy * t), si = sin(m->energy * t);
            for (int i = 0; i < md->n_orbital; ++i) {
                cr[i] += m->re[i] * co + m->im[i] * si;
                ci[i] += m->im[i] * co - m->re[i] * si;
            }
        }
        for (int i = 0; i < md->n_orbital; ++i) {
            for (int j = 0; j < md->n_orbital; ++j) {
                double w = md->weight[g] * (cr[i] * cr[j] + ci[i] * ci[j]);
                if (w == 0.0) continue;
                double ca[2], cb[2], ka, kb;
                qtoy_slater_poly(md, &md->orbital[i], ca, &ka);
                qtoy_slater_poly(md, &md->orbital[j], cb, &kb);
                for (int n = 0; n < 2; ++n) {
                    for (int m = 0; m < 2; ++m) {
                        sum += w * 4.0 * QTOY_PI * ca[n] * cb[m] * qtoy_moment(n + m + 2, ka + kb, R);
                    }
                }
            }
        }
    }
    *N = sum;
    return 0;
}

/* ---- text form ---- */

void qtoy_model_write(const qtoy_model *md, FILE *f)
{
    fprintf(f, "qtoy 1\nparticle %.17g %.17g\n", md->m, md->q);
    for (int i = 0; i < md->n_center; ++i) {
        const qtoy_center *c = &md->center[i];
        fprintf(f, "center %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", c->R0[0], c->R0[1],
                c->R0[2], c->Z, isinf(c->M) ? -1.0 : c->M, c->amp[0], c->amp[1], c->amp[2], c->omega, c->phase,
                c->smooth);
    }
    for (int i = 0; i < md->n_orbital; ++i) {
        const qtoy_orbital *o = &md->orbital[i];
        fprintf(f, "orbital %d %d %d %.17g\n", (int)o->center, (int)o->kind, (int)o->axis, o->scale);
    }
    for (int g = 0; g < md->n_group; ++g) fprintf(f, "weight %d %.17g\n", g, md->weight[g]);
    for (int k = 0; k < md->n_mode; ++k) {
        fprintf(f, "mode %d %.17g\n", (int)md->mode[k].group, md->mode[k].energy);
        for (int i = 0; i < md->n_orbital; ++i) {
            if (md->mode[k].re[i] != 0.0 || md->mode[k].im[i] != 0.0) {
                fprintf(f, "coef %d %d %.17g %.17g\n", k, i, md->mode[k].re[i], md->mode[k].im[i]);
            }
        }
    }
    fprintf(f, "end\n");
}

/* the next number of a line; returns 0 when there is none */
static int qtoy_num(char **p, double *v)
{
    char *end;
    *v = strtod(*p, &end);
    if (end == *p) return 0;
    *p = end;
    return 1;
}

int32_t qtoy_model_read(qtoy_model *md, FILE *f)
{
    char line[512];
    qtoy_model_init(md, 1.0, -1.0);
    while (fgets(line, sizeof(line), f)) {
        char *p = line;
        while (*p && *p != ' ' && *p != '\n') ++p;
        size_t len = (size_t)(p - line);
        double v[11] = {0.0};
        int n = 0;
        while (n < 11 && qtoy_num(&p, &v[n])) ++n;
        if (len == 3 && !strncmp(line, "end", 3)) return qtoy_check(md);
        if (len == 8 && !strncmp(line, "particle", 8) && n == 2) {
            md->m = v[0];
            md->q = v[1];
        } else if (len == 6 && !strncmp(line, "center", 6) && n == 11) {
            int32_t i = qtoy_add_center(md, v[0], v[1], v[2], v[3], v[4] < 0.0 ? HUGE_VAL : v[4]);
            if (i < 0) return -1;
            for (int k = 0; k < 3; ++k) md->center[i].amp[k] = v[5 + k];
            md->center[i].omega = v[8];
            md->center[i].phase = v[9];
            md->center[i].smooth = v[10];
        } else if (len == 7 && !strncmp(line, "orbital", 7) && n == 4) {
            if (qtoy_add_orbital(md, (int32_t)v[0], (int32_t)v[1], (int32_t)v[2], v[3]) < 0) return -1;
        } else if (len == 6 && !strncmp(line, "weight", 6) && n == 2) {
            if (v[0] < 0.0 || v[0] >= QTOY_MAX_GROUPS) return -1;
            md->weight[(int)v[0]] = v[1];
        } else if (len == 4 && !strncmp(line, "mode", 4) && n == 2) {
            if (qtoy_add_mode(md, (int32_t)v[0], v[1]) < 0) return -1;
        } else if (len == 4 && !strncmp(line, "coef", 4) && n == 4) {
            if (qtoy_set_coef(md, (int32_t)v[0], (int32_t)v[1], v[2], v[3]) != 0) return -1;
        }
    }
    return -1;
}
