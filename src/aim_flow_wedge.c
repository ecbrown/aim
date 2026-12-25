/*
 * aim_flow_wedge.c -- the fundamental wedge of the stabilizer of a site, in the angular chart of the basin flow.
 *
 * The flow integrates a basin over the directions from its attractor, with a polar coordinate z = 2 t^4 - 1 about a pole
 * e3 and an azimuth phi from e1. A site fixed by a group H of operations needs only one image of every direction: a
 * region of the sphere that the images of H tile exactly once. For the groups with one distinguished axis (C_n, C_nv,
 * C_nh, S_2n, D_n, D_nh, D_nd, C_i and the reflection C_s) that region is a (z, phi) rectangle of the chart whose pole
 * is the axis, so its patches are patches of the chart. The groups with several axes (T, Td, Th, O, Oh, I, Ih) have no
 * such region; the largest of their subgroups that fixes an axis as a line does (Td: D2d, order 8 of 24, Oh: D4h, 16 of
 * 48, Ih: D5d, 20 of 120), and the integral over its wedge is multiplied by its order. Vector quantities are projected
 * with the whole stabilizer afterwards (the dipole of a Td site is zero, not the one of the D2d wedge).
 *
 * Of the wedges of the largest size the one that holds a direction towards another attractor at the pole z = -1 of its
 * chart is taken (the chart resolves its pole with few streams, and the integrand of the flow is singular along such a
 * direction: it diverges as a power of the angular distance), and aim_flow_sector_cuts gives the lines of the chart
 * through the directions that are not at the pole, along which the flow cuts its grid of initial patches.
 *
 * A wedge is accepted only if every sampled direction has exactly one image in it (checked here), and by the flow only
 * if streams launched along the images of a direction agree (aim_basin_flow.c); otherwise the stabilizer is reduced
 * and the wedge rebuilt.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

enum { AIM_FW_ID = 0, AIM_FW_ROT = 1, AIM_FW_MIRROR = 2, AIM_FW_INV = 3, AIM_FW_ROTOREF = 4 };

static double fw_dot(const double a[3], const double b[3]) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

static void fw_cross(const double a[3], const double b[3], double out[3])
{
    out[0] = a[1] * b[2] - a[2] * b[1];
    out[1] = a[2] * b[0] - a[0] * b[2];
    out[2] = a[0] * b[1] - a[1] * b[0];
}

static int fw_normalize(double v[3])
{
    const double n = sqrt(fw_dot(v, v));
    if (!(n > 1e-12) || !isfinite(n)) return 0;
    v[0] /= n; v[1] /= n; v[2] /= n;
    return 1;
}

static void fw_matvec(const double R[9], const double v[3], double out[3])
{
    out[0] = R[0] * v[0] + R[1] * v[1] + R[2] * v[2];
    out[1] = R[3] * v[0] + R[4] * v[1] + R[5] * v[2];
    out[2] = R[6] * v[0] + R[7] * v[1] + R[8] * v[2];
}

static double fw_det(const double R[9])
{
    return R[0] * (R[4] * R[8] - R[5] * R[7]) - R[1] * (R[3] * R[8] - R[5] * R[6]) + R[2] * (R[3] * R[7] - R[4] * R[6]);
}

/* Kind of one operation and its axis: the rotation axis, the mirror normal, or the axis of the rotoreflection. */
static int32_t fw_classify(const double R[9], double axis[3])
{
    const double det = fw_det(R);
    double Q[9];
    for (int i = 0; i < 9; ++i) Q[i] = det > 0.0 ? R[i] : -R[i];  /* Q: the proper rotation of R (R = -Q for improper R) */
    const double tr = Q[0] + Q[4] + Q[8];
    const double c = fmax(-1.0, fmin(1.0, 0.5 * (tr - 1.0)));
    const double ang = acos(c);
    if (ang < 1e-6) {
        axis[0] = 0.0; axis[1] = 0.0; axis[2] = 1.0;
        return det > 0.0 ? AIM_FW_ID : AIM_FW_INV;
    }
    if (ang < 3.14159265358979323846 - 1e-4) {
        axis[0] = Q[7] - Q[5]; axis[1] = Q[2] - Q[6]; axis[2] = Q[3] - Q[1];
        if (!fw_normalize(axis)) { axis[0] = 0.0; axis[1] = 0.0; axis[2] = 1.0; }
        return det > 0.0 ? AIM_FW_ROT : AIM_FW_ROTOREF;
    }
    /* a half turn: Q = 2 n n^T - I, so (Q + I) / 2 = n n^T; the largest column carries n */
    double best = -1.0;
    for (int col = 0; col < 3; ++col) {
        double v[3] = {0.5 * (Q[col] + (col == 0 ? 1.0 : 0.0)), 0.5 * (Q[3 + col] + (col == 1 ? 1.0 : 0.0)),
                       0.5 * (Q[6 + col] + (col == 2 ? 1.0 : 0.0))};
        const double n = fw_dot(v, v);
        if (n > best) { best = n; axis[0] = v[0]; axis[1] = v[1]; axis[2] = v[2]; }
    }
    if (!fw_normalize(axis)) { axis[0] = 0.0; axis[1] = 0.0; axis[2] = 1.0; }
    return det > 0.0 ? AIM_FW_ROT : AIM_FW_MIRROR;
}

/* does every sampled direction have exactly one image in the wedge? (the images of the points of the Fibonacci sphere
 * under the operations that are a group; directions within 1e-6 of a boundary are not counted) */
static int fw_wedge_tiles(const aim_flow_sector *sec)
{
    enum { N = 96 };
    const double golden = 2.399963229728653;
    int32_t used = 0;
    for (int32_t i = 0; i < N; ++i) {
        const double z = 1.0 - (2.0 * (double)i + 1.0) / (double)N;
        const double r = sqrt(fmax(0.0, 1.0 - z * z));
        const double ph = golden * (double)i + 0.123;
        const double u[3] = {r * cos(ph), r * sin(ph), z};
        int32_t count = 0, near_boundary = 0;
        for (int32_t k = 0; k < sec->n_ops; ++k) {
            double v[3];
            fw_matvec(&sec->ops[9 * k], u, v);
            const double zl = fw_dot(v, &sec->frame[6]);
            double ph_l = atan2(fw_dot(v, &sec->frame[3]), fw_dot(v, &sec->frame[0]));
            if (ph_l < 0.0) ph_l += 2.0 * 3.14159265358979323846;
            const double eps = 1e-6;
            if (fabs(zl - sec->z_lo) < eps || fabs(zl - sec->z_hi) < eps || fabs(ph_l - sec->phi_lo) < eps ||
                fabs(ph_l - sec->phi_hi) < eps || fabs(ph_l - sec->phi_lo - 2.0 * 3.14159265358979323846) < eps) {
                near_boundary = 1;
            }
            if (zl > sec->z_lo && zl < sec->z_hi && ph_l > sec->phi_lo && ph_l < sec->phi_hi) ++count;
        }
        if (near_boundary) continue;
        ++used;
        if (count != 1) return 0;
    }
    return used >= 24;
}

/* The polar map of the chart. A line launched at the angle theta from a bond path leaves the saddle at a distance
 * theta^q from the interatomic surface, q = lambda_parallel / |lambda_perp| at the bond critical point, so the integrand
 * diverges as theta^(q - 2) along every bond direction. The map z = 2 I_t(a, b) - 1, with the regularized incomplete beta
 * function I_t, has theta ~ t^(a/2) at z = -1 and (1 - t)^(b/2) at z = +1 and leaves t^(a q / 2 - 1) and
 * (1 - t)^(b q / 2 - 1) of the singularity: a pole with a bond takes the power that makes this exponent nonnegative. The
 * basic map z = 2 t^4 - 1 is (4, 1): right for one bond with q >= 1/2, at z = -1. An atom with bonds in opposite directions
 * needs both poles, and a flat bond critical point a higher power (acetylene in cc-pVDZ has q = 0.20 between the carbons). */
static double fw_beta_i(int32_t a, int32_t b, double t, double s)
{
    /* sum over j = a .. a + b - 1 of C(n, j) t^j s^(n - j), n = a + b - 1, s = 1 - t: every term is positive */
    const int32_t n = a + b - 1;
    double c = 1.0;
    for (int32_t j = 1; j <= b - 1; ++j) c *= (double)(n - b + 1 + j) / (double)j; /* C(n, a) = C(n, b - 1) */
    double sum = 0.0, tj = pow(t, (double)a);
    for (int32_t j = a; j <= n; ++j) {
        sum += c * tj * pow(s, (double)(n - j));
        tj *= t;
        c *= (double)(n - j) / (double)(j + 1);
    }
    return sum;
}

AIM_INTERNAL void aim_flow_chart_polar(int32_t n_lo, int32_t n_hi, double t, double *z, double *r, double *dz_dt)
{
    if (n_lo == 4 && n_hi == 1) {
        const double t2 = t * t, t4 = t2 * t2;
        *z = 2.0 * t4 - 1.0;
        *r = 2.0 * t2 * sqrt(fmax(0.0, 1.0 - t4));
        *dz_dt = 8.0 * t * t2;
        return;
    }
    if (!(t > 0.0) || !(t < 1.0)) { /* the poles exactly */
        *z = t > 0.0 ? 1.0 : -1.0;
        *r = 0.0;
        *dz_dt = (t > 0.0 ? n_hi : n_lo) > 1 ? 0.0 : 2.0 * (double)(t > 0.0 ? n_lo : n_hi);
        return;
    }
    const double s = 1.0 - t;
    const double p = fw_beta_i(n_lo, n_hi, t, s), q = fw_beta_i(n_hi, n_lo, s, t);
    double inv_beta = (double)n_lo; /* 1 / B(a, b) = a C(a + b - 1, b - 1) */
    for (int32_t j = 1; j <= n_hi - 1; ++j) inv_beta *= (double)(n_lo + j) / (double)j;
    *z = p - q;
    *r = 2.0 * sqrt(fmax(0.0, p * q));
    *dz_dt = 2.0 * inv_beta * pow(t, (double)(n_lo - 1)) * pow(s, (double)(n_hi - 1));
}

AIM_INTERNAL int32_t aim_flow_chart_power(double q)
{
    if (!(q > 0.0) || !isfinite(q)) return 4;
    const double n = ceil(2.0 / q - 1e-6);
    return n <= 4.0 ? 4 : (n >= (double)AIM_FLOW_CHART_MAX_POWER ? AIM_FLOW_CHART_MAX_POWER : (int32_t)n);
}

static double fw_chart_t(const aim_flow_sector *sec, double z)
{
    if (sec->n_lo == 4 && sec->n_hi == 1) return pow(0.5 * (1.0 + (z < -1.0 ? -1.0 : (z > 1.0 ? 1.0 : z))), 0.25);
    if (!(z > -1.0)) return 0.0;
    if (!(z < 1.0)) return 1.0;
    double lo = 0.0, hi = 1.0;
    for (int i = 0; i < 80; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (mid <= lo || mid >= hi) break;
        double zm, r, d;
        aim_flow_chart_polar(sec->n_lo, sec->n_hi, mid, &zm, &r, &d);
        if (zm < z) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

static void fw_chart_range(aim_flow_sector *sec)
{
    if (sec->n_lo < 1) { sec->n_lo = 4; sec->n_hi = 1; }
    sec->t_lo = fw_chart_t(sec, sec->z_lo);
    sec->t_hi = fw_chart_t(sec, sec->z_hi);
}

AIM_INTERNAL void aim_flow_sector_set_chart(aim_flow_sector *sec, int32_t n_lo, int32_t n_hi)
{
    if (!sec || n_lo < 1 || n_hi < 1 || n_lo > AIM_FLOW_CHART_MAX_POWER || n_hi > AIM_FLOW_CHART_MAX_POWER) return;
    sec->n_lo = n_lo;
    sec->n_hi = n_hi;
    fw_chart_range(sec);
}

/* the projector onto the vectors that every operation of the stabilizer fixes, and the same with |.| for the errors */
static void fw_projector(const aim_sym_group *grp, const int32_t *stab, int32_t n_stab, aim_flow_sector *sec)
{
    double P[9] = {0.0};
    for (int32_t k = 0; k < n_stab; ++k) {
        for (int i = 0; i < 9; ++i) P[i] += grp->ops[stab[k]].R[i];
    }
    for (int i = 0; i < 9; ++i) {
        sec->proj[i] = P[i] / (double)n_stab;
        sec->abs_proj[i] = fabs(sec->proj[i]);
    }
}

AIM_INTERNAL void aim_flow_sector_full(const double center[3], const double prefer[3], aim_flow_sector *out)
{
    memset(out, 0, sizeof(*out));
    out->fold = 1;
    out->n_ops = 1;
    out->ops[0] = 1.0; out->ops[4] = 1.0; out->ops[8] = 1.0;
    out->z_lo = -1.0; out->z_hi = 1.0;
    out->phi_lo = 0.0; out->phi_hi = 2.0 * 3.14159265358979323846;
    if (center) memcpy(out->center, center, sizeof(out->center));
    out->proj[0] = out->proj[4] = out->proj[8] = 1.0;
    out->abs_proj[0] = out->abs_proj[4] = out->abs_proj[8] = 1.0;
    /* the chart of the whole sphere: the pole opposite the nearest other attractor, the frame as the flow always built it */
    double pole[3] = {0.0, 0.0, 1.0};
    if (prefer) {
        pole[0] = -prefer[0]; pole[1] = -prefer[1]; pole[2] = -prefer[2];
        if (!fw_normalize(pole)) { pole[0] = 0.0; pole[1] = 0.0; pole[2] = 1.0; }
    }
    int axis = 0;
    if (fabs(pole[1]) < fabs(pole[axis])) axis = 1;
    if (fabs(pole[2]) < fabs(pole[axis])) axis = 2;
    double right[3];
    for (int k = 0; k < 3; ++k) right[k] = (k == axis ? 1.0 : 0.0) - pole[axis] * pole[k];
    (void)fw_normalize(right);
    double up[3];
    fw_cross(pole, right, up);
    memcpy(&out->frame[0], right, sizeof(right));
    memcpy(&out->frame[3], up, sizeof(up));
    memcpy(&out->frame[6], pole, sizeof(pole));
    fw_chart_range(out);
    snprintf(out->label, sizeof(out->label), "C1");
}

/* The number of the directions towards the other attractors (the singular directions of the flow, see aim_flow_sector_cuts)
 * that lie at the pole z = -1 of the chart of a wedge, after the operations of the wedge have taken them there. The chart
 * is z = 2 t^4 - 1: at t = 0 the angular distance to the pole goes as t^2, so the patches that refine towards the pole
 * resolve a singular direction there with few streams; one anywhere else needs its own refinement. */
static int32_t fw_count_pole_directions(const aim_flow_sector *sec, const double *sing, int32_t n_sing)
{
    int32_t count = 0;
    for (int32_t i = 0; i < n_sing; ++i) {
        int at_pole = 0;
        for (int32_t k = 0; k < sec->n_ops && !at_pole; ++k) {
            double v[3];
            fw_matvec(&sec->ops[9 * k], &sing[3 * i], v);
            if (fw_dot(v, &sec->frame[6]) < -1.0 + 1e-8) at_pole = 1;
        }
        count += at_pole;
    }
    return count;
}

typedef struct fw_candidate {
    aim_flow_sector sec;
    int32_t n_pole;
    double align;
} fw_candidate;

enum { FW_MAX_CANDIDATES = 48 };

/* A wedge from the operations (positions in the stabilizer list) with the frame (e1, e2, e3): z from -1 to z_hi, phi from 0
 * to width. */
static int fw_make_wedge(const aim_sym_group *grp, const int32_t *stab, const int32_t *members, int32_t n_members,
                         const double e1[3], const double e2[3], const double e3[3], double z_hi, double width,
                         aim_flow_sector *out)
{
    if (n_members < 2 || n_members > AIM_FLOW_WEDGE_MAX_OPS) return 0;
    memset(out, 0, sizeof(*out));
    int32_t id = -1;
    for (int32_t m = 0; m < n_members; ++m) {
        if (grp->ops[stab[members[m]]].is_identity) { id = m; break; }
    }
    if (id < 0) return 0;
    out->fold = n_members;
    out->n_ops = n_members;
    int32_t order[AIM_FLOW_WEDGE_MAX_OPS];
    order[0] = members[id];
    int32_t n = 1;
    for (int32_t m = 0; m < n_members; ++m) if (m != id) order[n++] = members[m];
    for (int32_t m = 0; m < n_members; ++m) {
        memcpy(&out->ops[9 * m], grp->ops[stab[order[m]]].R, 9u * sizeof(double));
        out->stab_pos[m] = order[m];
    }
    memcpy(&out->frame[0], e1, 3u * sizeof(double));
    memcpy(&out->frame[3], e2, 3u * sizeof(double));
    memcpy(&out->frame[6], e3, 3u * sizeof(double));
    out->z_lo = -1.0;
    out->z_hi = z_hi;
    out->phi_lo = 0.0;
    out->phi_hi = width;
    fw_chart_range(out);
    return fw_wedge_tiles(out);
}

static void fw_add_candidate(fw_candidate *list, int32_t *n_list, const aim_flow_sector *sec, const double *sing,
                             int32_t n_sing, double align)
{
    if (*n_list >= FW_MAX_CANDIDATES) return;
    fw_candidate *c = &list[*n_list];
    c->sec = *sec;
    c->align = align;
    c->n_pole = n_sing > 0 ? fw_count_pole_directions(sec, sing, n_sing) : 0;
    ++*n_list;
}

/* The wedge of the subgroup of the stabilizer that keeps one axis as a line: the rotations about it, the mirror planes through
 * it, and, if there are operations that reverse it (the rotation by pi about a perpendicular axis, a mirror plane
 * perpendicular to it, the inversion, the rotoreflections), the z range is halved. */
static void fw_axis_candidate(const aim_sym_group *grp, const int32_t *stab, int32_t n_stab, const double axis_in[3],
                              const double prefer[3], const double *sing, int32_t n_sing, double atol,
                              fw_candidate *list, int32_t *n_list)
{
    double a[3] = {axis_in[0], axis_in[1], axis_in[2]};
    if (!fw_normalize(a)) return;
    int32_t all[AIM_FLOW_WEDGE_MAX_OPS];
    int32_t n_all = 0, n_plus = 0, n_rot = 0, n_minus = 0, first_ref = -1;
    for (int32_t k = 0; k < n_stab; ++k) {
        const double *R = grp->ops[stab[k]].R;
        double Ra[3];
        fw_matvec(R, a, Ra);
        const double d = fw_dot(Ra, a);
        if (fabs(d - 1.0) < atol) {
            if (n_all >= AIM_FLOW_WEDGE_MAX_OPS) return;
            all[n_all++] = k;
            ++n_plus;
            if (fw_det(R) > 0.0) ++n_rot;
            else if (first_ref < 0) first_ref = k;
        } else if (fabs(d + 1.0) < atol) {
            if (n_all >= AIM_FLOW_WEDGE_MAX_OPS) return;
            all[n_all++] = k;
            ++n_minus;
        }
    }
    if (n_all < 2) return;
    const int z_flip = n_minus > 0;
    if (z_flip && n_minus != n_plus) return;                                  /* not a group of one axis */
    if (n_plus != n_rot && n_plus != 2 * n_rot) return;                       /* C_n or C_nv about the axis */
    /* the fine end of the chart, z = -1: a direction towards another attractor that lies on the axis goes there (the
     * nearest one when both ends have one); with none on it, the end opposite the nearest attractor, as the chart of the
     * whole sphere has it */
    double e3[3] = {a[0], a[1], a[2]};
    {
        double best_dot = 2.0;
        int found = 0;
        for (int32_t i = 0; i < n_sing; ++i) {
            const double d = fw_dot(&sing[3 * i], a);
            if (fabs(fabs(d) - 1.0) < 1e-6) {
                /* the first such direction in the list is the nearest attractor's (the list is ordered by distance) */
                best_dot = d;
                found = 1;
                break;
            }
        }
        if (found) {
            if (best_dot > 0.0) { e3[0] = -e3[0]; e3[1] = -e3[1]; e3[2] = -e3[2]; }
        } else if (prefer && fw_dot(e3, prefer) > 0.0) {
            e3[0] = -e3[0]; e3[1] = -e3[1]; e3[2] = -e3[2];
        }
    }
    const double align = prefer ? fabs(fw_dot(a, prefer)) : 0.0;
    const double twopi = 2.0 * 3.14159265358979323846;
    const double z_hi = z_flip ? 0.0 : 1.0;
    const double dphi = twopi / (double)n_plus;
    /* the azimuth origin: the neighbour's projection when it has one, else any direction perpendicular to the axis */
    double eb[3] = {0.0, 0.0, 0.0};
    {
        double pp[3] = {0.0, 0.0, 0.0};
        if (prefer) {
            const double d = fw_dot(prefer, e3);
            pp[0] = prefer[0] - d * e3[0]; pp[1] = prefer[1] - d * e3[1]; pp[2] = prefer[2] - d * e3[2];
        }
        if (!fw_normalize(pp)) {
            int ax = 0;
            if (fabs(e3[1]) < fabs(e3[ax])) ax = 1;
            if (fabs(e3[2]) < fabs(e3[ax])) ax = 2;
            for (int k = 0; k < 3; ++k) pp[k] = (k == ax ? 1.0 : 0.0) - e3[ax] * e3[k];
            if (!fw_normalize(pp)) return;
        }
        memcpy(eb, pp, sizeof(eb));
    }
    double e1[3], e2[3];
    if (first_ref >= 0) {
        /* the mirror planes are every dphi in azimuth and any of them can be the edge of the wedge: the one nearest to the
         * azimuth of the neighbour is, whichever way the molecule is oriented in the laboratory */
        double nm[3], m1[3], m2[3];
        if (fw_classify(grp->ops[stab[first_ref]].R, nm) != AIM_FW_MIRROR) return;
        fw_cross(e3, nm, m1);
        if (!fw_normalize(m1)) return;
        fw_cross(e3, m1, m2);
        const double px = fw_dot(eb, m1), py = fw_dot(eb, m2);
        const double phi0 = floor(atan2(py, px) / dphi + 0.5) * dphi;
        const double c0 = cos(phi0), s0 = sin(phi0);
        for (int k = 0; k < 3; ++k) { e1[k] = c0 * m1[k] + s0 * m2[k]; e2[k] = -s0 * m1[k] + c0 * m2[k]; }
        if (fw_dot(eb, e2) < 0.0) { e2[0] = -e2[0]; e2[1] = -e2[1]; e2[2] = -e2[2]; }
    } else {
        memcpy(e1, eb, sizeof(e1));
        fw_cross(e3, e1, e2);
    }
    aim_flow_sector sec;
    if (fw_make_wedge(grp, stab, all, n_all, e1, e2, e3, z_hi, dphi, &sec)) {
        fw_add_candidate(list, n_list, &sec, sing, n_sing, align);
    }
}

/* the hemisphere bounded by a mirror plane, with the pole in the plane towards the neighbour */
static void fw_mirror_candidates(const aim_sym_group *grp, const int32_t *stab, int32_t n_stab, const double prefer[3],
                                 const double *sing, int32_t n_sing, fw_candidate *list, int32_t *n_list)
{
    double seen[8][3];
    int32_t n_seen = 0;
    for (int32_t k = 0; k < n_stab; ++k) {
        double nm[3];
        if (fw_classify(grp->ops[stab[k]].R, nm) != AIM_FW_MIRROR) continue;
        int dup = 0;
        for (int32_t j = 0; j < n_seen; ++j) if (fabs(fw_dot(seen[j], nm)) > 1.0 - 1e-8) dup = 1;
        if (dup || n_seen >= 8) continue;
        memcpy(seen[n_seen++], nm, sizeof(nm));
        double e3[3] = {0.0, 0.0, 0.0};
        if (prefer) {
            const double d = fw_dot(prefer, nm);
            e3[0] = -(prefer[0] - d * nm[0]); e3[1] = -(prefer[1] - d * nm[1]); e3[2] = -(prefer[2] - d * nm[2]);
        }
        if (!fw_normalize(e3)) {
            int ax = 0;
            if (fabs(nm[1]) < fabs(nm[ax])) ax = 1;
            if (fabs(nm[2]) < fabs(nm[ax])) ax = 2;
            for (int m = 0; m < 3; ++m) e3[m] = (m == ax ? 1.0 : 0.0) - nm[ax] * nm[m];
            if (!fw_normalize(e3)) continue;
        }
        double e1[3], e2[3];
        fw_cross(nm, e3, e1);
        if (!fw_normalize(e1)) continue;
        fw_cross(e3, e1, e2);
        int32_t members[2] = {0, k};
        for (int32_t q = 0; q < n_stab; ++q) if (grp->ops[stab[q]].is_identity) { members[0] = q; break; }
        aim_flow_sector sec;
        if (fw_make_wedge(grp, stab, members, 2, e1, e2, e3, 1.0, 3.14159265358979323846, &sec)) {
            fw_add_candidate(list, n_list, &sec, sing, n_sing, prefer ? fabs(fw_dot(e3, prefer)) : 0.0);
        }
    }
}

/* The wedge of the stabilizer of a site: an exact fundamental domain of a subgroup of it that is a rectangle of the chart
 * (z from -1 to z_hi, phi from 0 to a width), the largest there is; `sing` are the unit directions from the site towards
 * the other attractors, nearest first (the singular directions of the flow). Among the wedges of the same size the one with
 * more of them at the fine pole of the chart is chosen, then the axis nearest the nearest attractor. The wedge is verified to
 * tile the sphere; the whole sphere (fold 1) is the answer when none does. */
AIM_INTERNAL int32_t aim_flow_sector_build(
    const aim_sym_group *grp, const int32_t *stab, int32_t n_stab, const double center[3], const double prefer_in[3],
    const double *sing, int32_t n_sing, aim_flow_sector *out)
{
    if (!out) return AIM_ERR_ARG;
    double prefer_buf[3] = {0.0, 0.0, 0.0};
    const double *prefer = NULL;
    if (prefer_in) {
        memcpy(prefer_buf, prefer_in, sizeof(prefer_buf));
        if (fw_normalize(prefer_buf)) prefer = prefer_buf;
    }
    aim_flow_sector_full(center, prefer, out);
    if (!grp || !stab || n_stab < 2 || grp->n_ops < 2) return AIM_OK;
    const double atol = fmax(1e-5, 10.0 * (grp->op_tol > 0.0 ? grp->op_tol : 1e-5));
    fw_candidate *list = (fw_candidate *)malloc(FW_MAX_CANDIDATES * sizeof(*list));
    double *axes = (double *)malloc(3u * 2u * AIM_FLOW_WEDGE_MAX_OPS * sizeof(double));
    if (!list || !axes) { free(list); free(axes); return AIM_ERR_NOMEM; }
    int32_t n_list = 0, n_axes = 0;
    for (int32_t k = 0; k < n_stab; ++k) {
        double ax[3];
        const int32_t kind = fw_classify(grp->ops[stab[k]].R, ax);
        if (kind == AIM_FW_ID || kind == AIM_FW_INV) continue;
        int dup = 0;
        for (int32_t j = 0; j < n_axes && !dup; ++j) if (fabs(fw_dot(&axes[3 * j], ax)) > 1.0 - 1e-8) dup = 1;
        if (!dup && n_axes < 2 * AIM_FLOW_WEDGE_MAX_OPS) { memcpy(&axes[3 * n_axes], ax, sizeof(ax)); ++n_axes; }
    }
    for (int32_t j = 0; j < n_axes; ++j) {
        fw_axis_candidate(grp, stab, n_stab, &axes[3 * j], prefer, sing, n_sing, atol, list, &n_list);
    }
    fw_mirror_candidates(grp, stab, n_stab, prefer, sing, n_sing, list, &n_list);
    /* the inversion alone: the hemisphere about the neighbour */
    for (int32_t k = 0; k < n_stab; ++k) {
        double ax[3];
        if (fw_classify(grp->ops[stab[k]].R, ax) != AIM_FW_INV) continue;
        double e3[3] = {0.0, 0.0, 1.0}, e1[3], e2[3];
        if (prefer) { e3[0] = -prefer[0]; e3[1] = -prefer[1]; e3[2] = -prefer[2]; }
        int ax_i = 0;
        if (fabs(e3[1]) < fabs(e3[ax_i])) ax_i = 1;
        if (fabs(e3[2]) < fabs(e3[ax_i])) ax_i = 2;
        for (int m = 0; m < 3; ++m) e1[m] = (m == ax_i ? 1.0 : 0.0) - e3[ax_i] * e3[m];
        if (!fw_normalize(e1)) continue;
        fw_cross(e3, e1, e2);
        int32_t members[2] = {0, k};
        for (int32_t q = 0; q < n_stab; ++q) if (grp->ops[stab[q]].is_identity) { members[0] = q; break; }
        aim_flow_sector sec;
        if (fw_make_wedge(grp, stab, members, 2, e1, e2, e3, 0.0, 2.0 * 3.14159265358979323846, &sec)) {
            fw_add_candidate(list, &n_list, &sec, sing, n_sing, 0.0);
        }
        break;
    }
    int32_t best = -1;
    for (int32_t i = 0; i < n_list; ++i) {
        if (best < 0) { best = i; continue; }
        const fw_candidate *c = &list[i], *b = &list[best];
        if (c->sec.fold != b->sec.fold) { if (c->sec.fold > b->sec.fold) best = i; continue; }
        if (c->n_pole != b->n_pole) { if (c->n_pole > b->n_pole) best = i; continue; }
        if (c->align > b->align + 1e-9) best = i;
    }
    if (best >= 0) {
        *out = list[best].sec;
        if (center) memcpy(out->center, center, sizeof(out->center));
        fw_projector(grp, stab, n_stab, out);
        snprintf(out->label, sizeof(out->label), "H%d", (int)out->fold);
    }
    free(list);
    free(axes);
    return AIM_OK;
}

static double fw_angle_distance(double a, double b)
{
    return fabs(atan2(sin(a - b), cos(a - b)));
}

/* Prove that the same subgroup can be integrated by aim_basin's full-theta, phi-only chart. In a frame that preserves the
 * z-axis line, each operation induces an O(2) action on azimuth. A faithful finite subgroup of O(2) has one orbit point per
 * operation at generic phi; its fundamental interval has width 2*pi/|H|. For a dihedral action, prove that both ends of this
 * exact interval are reflection axes in the supplied frame. */
AIM_INTERNAL int32_t aim_flow_sector_phi_only_fold(const aim_flow_sector *sec, int32_t *fold_out)
{
    if (!sec || !fold_out || sec->fold <= 0 || sec->fold > AIM_FLOW_WEDGE_MAX_OPS || sec->n_ops != sec->fold ||
        !aim_all_finite(sec->frame, 9) || !aim_all_finite(sec->ops, 9u * (size_t)sec->n_ops)) return AIM_ERR_ARG;
    *fold_out = 0;
    const double tol = 2e-8;
    const double twopi = 2.0 * 3.14159265358979323846;
    const double width = twopi / (double)sec->fold;
    for (int32_t a = 0; a < 3; ++a) {
        for (int32_t b = 0; b < 3; ++b) {
            double dot = 0.0;
            for (int32_t q = 0; q < 3; ++q) dot += sec->frame[3 * a + q] * sec->frame[3 * b + q];
            if (fabs(dot - (a == b ? 1.0 : 0.0)) > tol) return AIM_ERR_UNSUPPORTED;
        }
    }
    for (int32_t q = 0; q < 9; ++q)
        if (fabs(sec->ops[q] - (q == 0 || q == 4 || q == 8 ? 1.0 : 0.0)) > tol)
            return AIM_ERR_UNSUPPORTED;
    for (int32_t left = 0; left < sec->n_ops; ++left) {
        for (int32_t right = 0; right < sec->n_ops; ++right) {
            double product[9];
            for (int32_t a = 0; a < 3; ++a) {
                for (int32_t b = 0; b < 3; ++b) {
                    product[3 * a + b] = 0.0;
                    for (int32_t q = 0; q < 3; ++q)
                        product[3 * a + b] += sec->ops[9u * (size_t)left + (size_t)(3 * a + q)] *
                                              sec->ops[9u * (size_t)right + (size_t)(3 * q + b)];
                }
            }
            int closed = 0;
            for (int32_t image = 0; image < sec->n_ops && !closed; ++image) {
                double defect = 0.0;
                for (int32_t q = 0; q < 9; ++q)
                    defect = fmax(defect, fabs(product[q] - sec->ops[9u * (size_t)image + (size_t)q]));
                if (defect <= tol) closed = 1;
            }
            if (!closed) return AIM_ERR_UNSUPPORTED;
        }
    }
    int has_reflection = 0, has_left_boundary = 0, has_right_boundary = 0;
    int has_cyclic_generator = sec->fold == 1;
    int has_dihedral_generator = sec->fold == 2;
    for (int32_t op = 0; op < sec->n_ops; ++op) {
        double local[9];
        for (int32_t a = 0; a < 3; ++a) {
            for (int32_t b = 0; b < 3; ++b) {
                const double *ea = &sec->frame[3 * a];
                const double *eb = &sec->frame[3 * b];
                double image[3];
                fw_matvec(&sec->ops[9 * op], eb, image);
                local[3 * a + b] = fw_dot(ea, image);
            }
        }
        if (fabs(local[2]) > tol || fabs(local[5]) > tol || fabs(local[6]) > tol || fabs(local[7]) > tol ||
            fabs(fabs(local[8]) - 1.0) > tol) return AIM_ERR_UNSUPPORTED;
        const double a00 = local[0], a01 = local[1], a10 = local[3], a11 = local[4];
        const double det2 = a00 * a11 - a01 * a10;
        if (fabs(fabs(det2) - 1.0) > tol ||
            fabs(a00 * a00 + a10 * a10 - 1.0) > tol ||
            fabs(a01 * a01 + a11 * a11 - 1.0) > tol ||
            fabs(a00 * a01 + a10 * a11) > tol) return AIM_ERR_UNSUPPORTED;
        for (int32_t previous = 0; previous < op; ++previous) {
            double prior[9];
            for (int32_t a = 0; a < 3; ++a) {
                for (int32_t b = 0; b < 3; ++b) {
                    const double *ea = &sec->frame[3 * a];
                    const double *eb = &sec->frame[3 * b];
                    double image[3];
                    fw_matvec(&sec->ops[9 * previous], eb, image);
                    prior[3 * a + b] = fw_dot(ea, image);
                }
            }
            if (fabs(a00 - prior[0]) <= tol && fabs(a01 - prior[1]) <= tol &&
                fabs(a10 - prior[3]) <= tol && fabs(a11 - prior[4]) <= tol) return AIM_ERR_UNSUPPORTED;
        }
        if (det2 > 0.0) {
            const double angle = atan2(a10, a00);
            if (sec->fold > 1 &&
                (fw_angle_distance(angle, width) <= tol || fw_angle_distance(angle, -width) <= tol))
                has_cyclic_generator = 1;
            if (sec->fold > 2 &&
                (fw_angle_distance(angle, 2.0 * width) <= tol || fw_angle_distance(angle, -2.0 * width) <= tol))
                has_dihedral_generator = 1;
        } else {
            has_reflection = 1;
            const double delta = atan2(a10, a00); /* phi -> delta - phi */
            if (fw_angle_distance(delta, 0.0) <= tol) has_left_boundary = 1;
            if (fw_angle_distance(delta, 2.0 * width) <= tol) has_right_boundary = 1;
        }
    }
    if ((!has_reflection && !has_cyclic_generator) ||
        (has_reflection && (!has_dihedral_generator || !has_left_boundary || !has_right_boundary)))
        return AIM_ERR_UNSUPPORTED;
    *fold_out = sec->fold;
    return AIM_OK;
}

/* The coordinates (t, phi) of the images, inside the wedge, of the directions `dirs` (n of them, unit vectors): the lines of
 * the chart that run through them. A direction towards another attractor is a singular direction of the flow (the streams
 * that run along the bond path to its critical point carry a density per unit solid angle that diverges like a power of
 * the angular distance, r^-1.9 for the carbon of methane); a patch with such a direction in its interior samples it at
 * whatever distance the nodes happen to be from it, and the rule and its embedded rule can then both miss the peak, while a
 * patch with it at a corner samples it at the distance of the end nodes, 0.025 of the patch, which shrinks with every
 * bisection. The initial grid is cut along these lines. A direction on the boundary of the wedge or at the pole needs no
 * cut. The cuts are sorted and distinct; *n_t and *n_az say how many (at most cap each). */
AIM_INTERNAL void aim_flow_sector_cuts(const aim_flow_sector *sec, const double *dirs, int32_t n_dirs, double *t_cuts,
                                       int32_t *n_t, double *phi_cuts, int32_t *n_az, int32_t cap)
{
    const double twopi = 2.0 * 3.14159265358979323846;
    const double eps = 1e-7;
    *n_t = 0;
    *n_az = 0;
    if (!sec || !dirs || n_dirs <= 0) return;
    const int32_t n_ops = sec->n_ops > 0 ? sec->n_ops : 1;
    for (int32_t i = 0; i < n_dirs; ++i) {
        const double *u = &dirs[3 * i];
        for (int32_t k = 0; k < n_ops; ++k) {
            double v[3];
            if (sec->n_ops > 0) fw_matvec(&sec->ops[9 * k], u, v);
            else memcpy(v, u, sizeof(v));
            const double zl = fw_dot(v, &sec->frame[6]);
            if (zl < sec->z_lo - eps || zl > sec->z_hi + eps) continue;
            double ph = atan2(fw_dot(v, &sec->frame[3]), fw_dot(v, &sec->frame[0]));
            while (ph < sec->phi_lo - eps) ph += twopi;
            while (ph > sec->phi_lo + twopi - eps) ph -= twopi;
            if (ph > sec->phi_hi + eps) continue;
            if (1.0 - zl * zl < 1e-10) continue;                            /* at a pole of the chart */
            const double t = fw_chart_t(sec, zl);
            if (t > sec->t_lo + 1e-6 && t < sec->t_hi - 1e-6 && *n_t < cap) {
                int dup = 0;
                for (int32_t j = 0; j < *n_t; ++j) if (fabs(t_cuts[j] - t) < 1e-6) dup = 1;
                if (!dup) t_cuts[(*n_t)++] = t;
            }
            if (ph > sec->phi_lo + 1e-6 && ph < sec->phi_hi - 1e-6 && *n_az < cap) {
                int dup = 0;
                for (int32_t j = 0; j < *n_az; ++j) if (fabs(phi_cuts[j] - ph) < 1e-6) dup = 1;
                if (!dup) phi_cuts[(*n_az)++] = ph;
            }
        }
    }
    for (int32_t a = 1; a < *n_t; ++a) {
        const double x = t_cuts[a];
        int32_t b = a - 1;
        while (b >= 0 && t_cuts[b] > x) { t_cuts[b + 1] = t_cuts[b]; --b; }
        t_cuts[b + 1] = x;
    }
    for (int32_t a = 1; a < *n_az; ++a) {
        const double x = phi_cuts[a];
        int32_t b = a - 1;
        while (b >= 0 && phi_cuts[b] > x) { phi_cuts[b + 1] = phi_cuts[b]; --b; }
        phi_cuts[b + 1] = x;
    }
}

/* Gauss-Legendre nodes (ascending) and weights on [-1, 1] by Newton's method on P_n. */
static void fw_legendre_nodes(int32_t n, double *x, double *w)
{
    const double pi = 3.14159265358979323846;
    for (int32_t i = 0; i < (n + 1) / 2; ++i) {
        double z = cos(pi * ((double)i + 0.75) / ((double)n + 0.5));
        double dp = 1.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int32_t j = 0; j < n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * (double)j + 1.0) * z * p2 - (double)j * p3) / ((double)j + 1.0);
            }
            dp = (double)n * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / dp;
            z -= dz;
            if (fabs(dz) < 1e-15) break;
        }
        x[n - 1 - i] = z;
        x[i] = -z;
        w[i] = w[n - 1 - i] = 2.0 / ((1.0 - z * z) * dp * dp);
    }
}

/* A quadrature rule on the wedge: a product of Gauss-Legendre nodes in z and midpoints in phi, the nodes of the wedge's
 * share of a rule of the whole sphere that the group leaves invariant, exact for polynomials of the given degree: n_z
 * = degree/2 + 1 nodes (an even number, and the nodes at z < 0 only, when the group reverses the axis: the nodes at +z
 * are their images) and ceil((degree + 1) / n) midpoints in phi, n being the number of wedges about the axis. variant 1
 * is a second rule of the same exactness with other nodes (two more in z, one more in phi), the independent estimate of
 * its error. The directions are unit vectors (3 n numbers), the weights sum to the solid angle of the wedge. The caller
 * frees both. */
AIM_INTERNAL int32_t aim_flow_sector_rule(const aim_flow_sector *sec, int32_t degree, int32_t variant, int32_t *n_out,
                                          double **dir3_out, double **wts_out)
{
    if (!sec || !n_out || !dir3_out || !wts_out || degree < 1 || degree > 400) return AIM_ERR_ARG;
    const double twopi = 2.0 * 3.14159265358979323846;
    const int flip = sec->z_hi < 0.5 && sec->z_lo < -0.5; /* the wedge is the lower hemisphere: z -> -z is an operation */
    int32_t n_z = degree / 2 + 1 + (variant ? 2 : 0);
    if (flip && (n_z & 1)) ++n_z;
    const double width = sec->phi_hi - sec->phi_lo;
    if (!(width > 0.0)) return AIM_ERR_ARG;
    const int32_t n_wedges = (int32_t)floor(twopi / width + 0.5);
    int32_t n_az = (degree + 1 + n_wedges - 1) / n_wedges + (variant ? 1 : 0);
    if (n_az < 1) n_az = 1;
    double *gx = (double *)malloc(2u * (size_t)n_z * sizeof(double));
    if (!gx) return AIM_ERR_NOMEM;
    double *gw = gx + n_z;
    fw_legendre_nodes(n_z, gx, gw);
    int32_t n_keep = 0;
    for (int32_t i = 0; i < n_z; ++i) {
        if (gx[i] > sec->z_lo - 1e-12 && gx[i] < sec->z_hi + 1e-12) ++n_keep;
    }
    if (n_keep < 1) { free(gx); return AIM_ERR_ARG; }
    const int32_t n = n_keep * n_az;
    double *d3 = (double *)malloc(3u * (size_t)n * sizeof(double));
    double *w = (double *)malloc((size_t)n * sizeof(double));
    if (!d3 || !w) { free(gx); free(d3); free(w); return AIM_ERR_NOMEM; }
    int32_t m = 0;
    for (int32_t i = 0; i < n_z; ++i) {
        if (!(gx[i] > sec->z_lo - 1e-12 && gx[i] < sec->z_hi + 1e-12)) continue;
        const double z = gx[i], r = sqrt(fmax(0.0, 1.0 - z * z));
        for (int32_t j = 0; j < n_az; ++j, ++m) {
            const double ph = sec->phi_lo + (((double)j + 0.5) / (double)n_az) * width;
            const double c = r * cos(ph), s = r * sin(ph);
            for (int k = 0; k < 3; ++k) d3[3 * m + k] = z * sec->frame[6 + k] + c * sec->frame[k] + s * sec->frame[3 + k];
            w[m] = gw[i] * width / (double)n_az;
        }
    }
    free(gx);
    *n_out = n;
    *dir3_out = d3;
    *wts_out = w;
    return AIM_OK;
}

AIM_INTERNAL void aim_flow_sector_point(const aim_flow_sector *sec, int32_t k, const double p[3], double out[3])
{
    const double d[3] = {p[0] - sec->center[0], p[1] - sec->center[1], p[2] - sec->center[2]};
    double r[3];
    fw_matvec(&sec->ops[9 * k], d, r);
    out[0] = sec->center[0] + r[0]; out[1] = sec->center[1] + r[1]; out[2] = sec->center[2] + r[2];
}

AIM_INTERNAL void aim_flow_sector_project(const aim_flow_sector *sec, const double v[3], double out[3])
{
    fw_matvec(sec->proj, v, out);
}

AIM_INTERNAL void aim_flow_sector_project_error(const aim_flow_sector *sec, const double e[3], double out[3])
{
    fw_matvec(sec->abs_proj, e, out);
}

/* the direction of the chart point (t, phi) */
AIM_INTERNAL void aim_flow_sector_direction(const aim_flow_sector *sec, double t, double phi, double out[3])
{
    double z, r, dz_dt;
    aim_flow_chart_polar(sec->n_lo, sec->n_hi, t, &z, &r, &dz_dt);
    const double x = r * cos(phi), y = r * sin(phi);
    for (int k = 0; k < 3; ++k) out[k] = z * sec->frame[6 + k] + x * sec->frame[k] + y * sec->frame[3 + k];
}
