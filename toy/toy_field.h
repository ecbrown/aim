/*
 * toy_field.h -- the toy density behind the library's callbacks, shared by the two test beds.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#ifndef AIM_TOY_FIELD_H
#define AIM_TOY_FIELD_H

#include "aim_toy.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#define TOY_MAXCP 192
#define TOY_PI 3.14159265358979323846

typedef struct toy_snapshot {
    const qtoy_model *md;
    double            t;
} toy_snapshot;

static inline uint64_t toy_rng_next(uint64_t *s)
{
    uint64_t z = (*s += 0x9E3779B97F4A7C15u);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9u;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBu;
    return z ^ (z >> 31);
}

static inline double toy_rng(uint64_t *s, double a, double b)
{
    return a + (b - a) * ((double)(toy_rng_next(s) >> 11) / 9007199254740992.0);
}

/* rotation by the angles (a, b, c) about x, y, z followed by a translation, applied to centres, their motion and
 * the coefficients of p functions. Every p function must come in a complete x, y, z set with one scale per centre;
 * sets that are incomplete are completed with zero coefficients. Returns -1 when that does not fit. */
static inline int toy_rigid_motion(qtoy_model *md, const double angle[3], const double shift[3], double R[9])
{
    double ca = cos(angle[0]), sa = sin(angle[0]), cb = cos(angle[1]), sb = sin(angle[1]), cc = cos(angle[2]),
           sc = sin(angle[2]);
    double r[9] = {cb * cc, sa * sb * cc - ca * sc, ca * sb * cc + sa * sc,
                   cb * sc, sa * sb * sc + ca * cc, ca * sb * sc - sa * cc,
                   -sb,     sa * cb,                ca * cb};
    memcpy(R, r, sizeof(r));
    int n0 = md->n_orbital;
    int done[QTOY_MAX_ORBITALS] = {0};
    for (int i = 0; i < n0; ++i) {
        const qtoy_orbital o = md->orbital[i];
        if ((o.kind != QTOY_SLATER_2P && o.kind != QTOY_GAUSS_P) || done[i]) continue;
        int idx[3] = {-1, -1, -1};
        for (int k = i; k < md->n_orbital; ++k) {
            const qtoy_orbital *p = &md->orbital[k];
            if (p->center == o.center && p->kind == o.kind && p->scale == o.scale && idx[p->axis] < 0 &&
                (k >= n0 || !done[k])) {
                idx[p->axis] = k;
            }
        }
        for (int a = 0; a < 3; ++a) {
            if (idx[a] < 0) idx[a] = qtoy_add_orbital(md, o.center, o.kind, a, o.scale);
            if (idx[a] < 0) return -1;
            done[idx[a]] = 1;
        }
        for (int m = 0; m < md->n_mode; ++m) {
            double re[3], im[3];
            for (int a = 0; a < 3; ++a) { re[a] = md->mode[m].re[idx[a]]; im[a] = md->mode[m].im[idx[a]]; }
            for (int a = 0; a < 3; ++a) {
                md->mode[m].re[idx[a]] = r[3 * a] * re[0] + r[3 * a + 1] * re[1] + r[3 * a + 2] * re[2];
                md->mode[m].im[idx[a]] = r[3 * a] * im[0] + r[3 * a + 1] * im[1] + r[3 * a + 2] * im[2];
            }
        }
    }
    for (int c = 0; c < md->n_center; ++c) {
        double p[3], u[3];
        memcpy(p, md->center[c].R0, sizeof(p));
        memcpy(u, md->center[c].amp, sizeof(u));
        for (int a = 0; a < 3; ++a) {
            md->center[c].R0[a] = r[3 * a] * p[0] + r[3 * a + 1] * p[1] + r[3 * a + 2] * p[2] + shift[a];
            md->center[c].amp[a] = r[3 * a] * u[0] + r[3 * a + 1] * u[1] + r[3 * a + 2] * u[2];
        }
    }
    return 0;
}

#endif
