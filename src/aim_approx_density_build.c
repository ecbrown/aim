/*
 * aim_multipole_approx_density.c - The multipole approximate density, and the critical-point search it seeds
 *
 * The multipole approximate density rho~ of a density rho is a sum over the centers A of the density's Becke-partitioned atomic pieces,
 * each expanded about its center in real solid harmonics up to lmax:
 *
 *     rho~(x) = sum_A sum_{l <= lmax} sum_m  g_{A,lm}(t) S_lm(x - R_A),     t = |x - R_A|^2,
 *
 * with S_lm = r^l Y_lm the orthonormal real solid harmonics. The radial functions are cubic splines in t on nodes
 * r_i = r_min q^i (and t = 0): g_{A,00} as exp of a spline of its logarithm, g_{A,lm} as a spline of the ratio
 * g_{A,lm} / g_{A,00}, with an exponential tail beyond the last node (the multipole approximate density is continuous there; its gradient and
 * Hessian are not in general, for the ratios stay at their last values). Everything is built from values of rho
 * (order 0) on atom-centered grids (radial logarithmic nodes with adaptive positive-weight Lebedev spherical quadrature on each sphere), and evaluated, with its
 * first and second derivatives, in closed form. The multipole approximate density is cheap, and wrong by an amount that the search
 * estimates by sampling; no reported result ever comes from it. The search uses it only to propose starting points
 * (Newton on the exact density decides every point) and to say where the exact search can be skipped.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

#define AIM_MAD_BATCH       8     /* radial nodes sampled together */
#define AIM_MAD_MIN_RNODES  6     /* radial nodes kept at least (the node at t = 0 comes besides) */
#define AIM_MAD_MAX_RNODES  4000
#define AIM_MAD_F_MIN       1e-290 /* the profile is not followed below this spherical average */
#define AIM_MAD_STOP_BELOW  1e-12 /* ... nor below this multiple of the density floor */
#define AIM_MAD_RMIN_SOURCE 1e-3  /* innermost radius, bohr, when the exponents of the basis are not known */
#define AIM_MAD_RMIN_PER_SQRT_ALPHA 0.02 /* innermost radius = this / sqrt(2 alpha_max) of the center's primitives */
#define AIM_MAD_KAPPA_MIN   1e-3
#define AIM_MAD_RC_PER_L    0.01  /* below this radius per l, g_lm is not f_lm / r^l but its value at the first node past it */
#define AIM_MAD_RHO_FLOOR   1e-10
#define AIM_MAD_BOX_MARGIN  12.0

/* ------------------------------------------------------------------------------------------------------------ *
 * Real solid harmonics as polynomials in x, y, z, with their first and second derivatives, as sparse rows         *
 * ------------------------------------------------------------------------------------------------------------ */

static inline int aim_mad_pidx(int exps, int a, int b, int c) { return (a * exps + b) * exps + c; }

static void aim_mad_poly_clear(int exps, double *p)
{
    size_t np = (size_t)exps * (size_t)exps * (size_t)exps;
    memset(p, 0, np * sizeof(double));
}

/* out += s * in * x_axis */
static void aim_mad_poly_add_shift(int exps, double *out, double s, const double *in, int axis)
{
    for (int a = 0; a < exps; ++a) {
        for (int b = 0; b < exps; ++b) {
            for (int c = 0; c < exps; ++c) {
                double v = in[aim_mad_pidx(exps, a, b, c)];
                if (v == 0.0) continue;
                int e[3] = {a, b, c};
                if (++e[axis] >= exps) continue;
                out[aim_mad_pidx(exps, e[0], e[1], e[2])] += s * v;
            }
        }
    }
}

/* out += s * in * (x^2 + y^2 + z^2) */
static void aim_mad_poly_add_r2(int exps, double *out, double s, const double *in)
{
    for (int a = 0; a < exps; ++a) {
        for (int b = 0; b < exps; ++b) {
            for (int c = 0; c < exps; ++c) {
                double v = in[aim_mad_pidx(exps, a, b, c)];
                if (v == 0.0) continue;
                if (a + 2 < exps) out[aim_mad_pidx(exps, a + 2, b, c)] += s * v;
                if (b + 2 < exps) out[aim_mad_pidx(exps, a, b + 2, c)] += s * v;
                if (c + 2 < exps) out[aim_mad_pidx(exps, a, b, c + 2)] += s * v;
            }
        }
    }
}

/* out = p * q */
static void aim_mad_poly_mul(int exps, double *out, const double *p, const double *q)
{
    aim_mad_poly_clear(exps, out);
    for (int a = 0; a < exps; ++a) {
        for (int b = 0; b < exps; ++b) {
            for (int c = 0; c < exps; ++c) {
                double v = p[aim_mad_pidx(exps, a, b, c)];
                if (v == 0.0) continue;
                for (int d = 0; d + a < exps; ++d) {
                    for (int e = 0; e + b < exps; ++e) {
                        for (int f = 0; f + c < exps; ++f) {
                            double w = q[aim_mad_pidx(exps, d, e, f)];
                            if (w != 0.0) out[aim_mad_pidx(exps, a + d, b + e, c + f)] += v * w;
                        }
                    }
                }
            }
        }
    }
}

static void aim_mad_poly_deriv(int exps, double *out, const double *in, int axis)
{
    aim_mad_poly_clear(exps, out);
    for (int a = 0; a < exps; ++a) {
        for (int b = 0; b < exps; ++b) {
            for (int c = 0; c < exps; ++c) {
                double v = in[aim_mad_pidx(exps, a, b, c)];
                int e[3] = {a, b, c};
                if (v == 0.0 || e[axis] == 0) continue;
                double k = (double)e[axis];
                --e[axis];
                out[aim_mad_pidx(exps, e[0], e[1], e[2])] += k * v;
            }
        }
    }
}

typedef struct aim_mad_rows {
    int32_t *mi;
    double  *cf;
    int32_t  n, cap;
    int      oom;
} aim_mad_rows;

static void aim_mad_rows_add(aim_mad_rows *r, int32_t m, double v)
{
    if (r->oom) return;
    if (r->n == r->cap) {
        int32_t cap = r->cap ? 2 * r->cap : 4096;
        int32_t *mi = (int32_t *)realloc(r->mi, (size_t)cap * sizeof(int32_t));
        if (!mi) { r->oom = 1; return; }
        r->mi = mi;
        double *cf = (double *)realloc(r->cf, (size_t)cap * sizeof(double));
        if (!cf) { r->oom = 1; return; }
        r->cf = cf;
        r->cap = cap;
    }
    r->mi[r->n] = m;
    r->cf[r->n] = v;
    ++r->n;
}

/* Tables of S_lm, l <= lmax: monomials, and CSR rows of the ten polynomials of each lm. S_lm has no Condon-Shortley
 * phase: S_{l,m} = N_lm Q_l^|m|(z, r^2) Re (x + i y)^|m| for m >= 0 and the Im part for m < 0, with
 * N_lm = sqrt((2l+1)/(4 pi) (l-|m|)!/(l+|m|)!) (times sqrt 2 for m /= 0) and Q_l^m = r^l P_l^m(cos t) / sin^m t. */
static int32_t aim_mad_tables(aim_multipole_approx_density *c, int32_t lmax)
{
    static const int pairs[6][2] = {{0, 0}, {0, 1}, {0, 2}, {1, 1}, {1, 2}, {2, 2}};
    const int exps = lmax + 1;
    const size_t np = (size_t)exps * (size_t)exps * (size_t)exps;
    const int32_t nmon = (lmax + 1) * (lmax + 2) * (lmax + 3) / 6;
    const int32_t nlm = (lmax + 1) * (lmax + 1);
    /* (x + i y)^m for m <= lmax, then 3 work polynomials for Q, the product, and S with its ten rows */
    double *pool = (double *)calloc((size_t)(2 * (lmax + 1) + 3 + 1 + 10) * np, sizeof(double));
    int32_t *midx = (int32_t *)malloc(np * sizeof(int32_t));
    c->mon = (int32_t *)malloc((size_t)(3 * nmon) * sizeof(int32_t));
    c->ptr = (int32_t *)malloc((size_t)(10 * nlm + 1) * sizeof(int32_t));
    if (!pool || !midx || !c->mon || !c->ptr) {
        free(pool);
        free(midx);
        return AIM_ERR_NOMEM;
    }
    int32_t k = 0;
    for (int d = 0; d <= lmax; ++d) {
        for (int a = d; a >= 0; --a) {
            for (int b = d - a; b >= 0; --b) {
                int cc = d - a - b;
                c->mon[3 * k] = a;
                c->mon[3 * k + 1] = b;
                c->mon[3 * k + 2] = cc;
                midx[aim_mad_pidx(exps, a, b, cc)] = k++;
            }
        }
    }
    c->nmon = nmon;
    c->nlm = nlm;
    c->lmax = lmax;
    double *re = pool, *im = pool + (size_t)(lmax + 1) * np;
    double *qb[3] = {pool + (size_t)(2 * (lmax + 1)) * np, pool + (size_t)(2 * (lmax + 1) + 1) * np,
                     pool + (size_t)(2 * (lmax + 1) + 2) * np};
    double *prod = pool + (size_t)(2 * (lmax + 1) + 3) * np;
    double *dp = pool + (size_t)(2 * (lmax + 1) + 4) * np; /* S, Sx, Sy, Sz, Sxx, Sxy, Sxz, Syy, Syz, Szz */
    re[aim_mad_pidx(exps, 0, 0, 0)] = 1.0;
    for (int m = 1; m <= lmax; ++m) {
        double *rn = re + (size_t)m * np, *in = im + (size_t)m * np;
        const double *r0 = re + (size_t)(m - 1) * np, *i0 = im + (size_t)(m - 1) * np;
        aim_mad_poly_add_shift(exps, rn, 1.0, r0, 0);
        aim_mad_poly_add_shift(exps, rn, -1.0, i0, 1);
        aim_mad_poly_add_shift(exps, in, 1.0, r0, 1);
        aim_mad_poly_add_shift(exps, in, 1.0, i0, 0);
    }
    aim_mad_rows rows = {NULL, NULL, 0, 0, 0};
    int32_t row = 0;
    c->ptr[0] = 0;
    for (int l = 0; l <= lmax; ++l) {
        for (int m = -l; m <= l; ++m) {
            const int am = abs(m);
            /* Q_ll^am for ll = am .. l, each in the buffer (ll - am) mod 3 */
            double df = 1.0;
            for (int j = 1; j <= 2 * am - 1; j += 2) df *= (double)j;
            aim_mad_poly_clear(exps, qb[0]);
            qb[0][aim_mad_pidx(exps, 0, 0, 0)] = df;
            if (l > am) {
                aim_mad_poly_clear(exps, qb[1]);
                aim_mad_poly_add_shift(exps, qb[1], (double)(2 * am + 1), qb[0], 2);
            }
            for (int ll = am + 2; ll <= l; ++ll) {
                double *o = qb[(ll - am) % 3], *b1 = qb[(ll - 1 - am) % 3], *a1 = qb[(ll - 2 - am) % 3];
                aim_mad_poly_clear(exps, o);
                aim_mad_poly_add_shift(exps, o, (double)(2 * ll - 1) / (double)(ll - am), b1, 2);
                aim_mad_poly_add_r2(exps, o, -(double)(ll + am - 1) / (double)(ll - am), a1);
            }
            const double *ang = ((m >= 0) ? re : im) + (size_t)am * np;
            aim_mad_poly_mul(exps, prod, qb[(l - am) % 3], ang);
            double fac = 1.0;
            for (int j = l - am + 1; j <= l + am; ++j) fac /= (double)j; /* (l - |m|)! / (l + |m|)! */
            const double nrm = sqrt((double)(2 * l + 1) / (4.0 * AIM_PI) * fac) * (m != 0 ? sqrt(2.0) : 1.0);
            for (size_t e = 0; e < np; ++e) dp[e] = nrm * prod[e];
            double *d1[3] = {dp + np, dp + 2 * np, dp + 3 * np};
            for (int ax = 0; ax < 3; ++ax) aim_mad_poly_deriv(exps, d1[ax], dp, ax);
            for (int h = 0; h < 6; ++h) aim_mad_poly_deriv(exps, dp + (size_t)(4 + h) * np, d1[pairs[h][0]], pairs[h][1]);
            for (int d = 0; d < 10; ++d) {
                const double *p = dp + (size_t)d * np;
                for (int a = 0; a < exps; ++a) {
                    for (int b = 0; b < exps; ++b) {
                        for (int cc = 0; cc < exps; ++cc) {
                            double v = p[aim_mad_pidx(exps, a, b, cc)];
                            if (v != 0.0) aim_mad_rows_add(&rows, midx[aim_mad_pidx(exps, a, b, cc)], v);
                        }
                    }
                }
                c->ptr[++row] = rows.n;
            }
        }
    }
    free(pool);
    free(midx);
    if (rows.oom) {
        free(rows.mi);
        free(rows.cf);
        return AIM_ERR_NOMEM;
    }
    c->mi = rows.mi;
    c->cf = rows.cf;
    c->nterm = rows.n;
    return AIM_OK;
}

/* ------------------------------------------------------------------------------------------------------------ *
 * Spherical angular rule: positive-weight Lebedev-Laikov quadrature of exact polynomial degree >= 2 lmax + 3   *
 * via aim_quad_s2_rule_for_degree. `shifted` applies a deterministic proper SO(3) rotation so validation       *
 * points do not coincide with construction nodes. Weights sum to 4 pi.                                        *
 * ------------------------------------------------------------------------------------------------------------ */

/* ------------------------------------------------------------------------------------------------------------ *
 * Becke's partition of unity, with size adjustment from the Bragg-Slater radii (Becke, J. Chem. Phys. 88, 2547,    *
 * 1988; Slater, J. Chem. Phys. 41, 3199, 1964, with Becke's 0.35 Angstrom for hydrogen; the table is the one of    *
 * PySCF, pyscf/data/radii.py, indexed by the nuclear charge, 0 for a center without one). Only the ratios matter.  *
 * Any partition of unity gives a valid multipole approximate density; this one makes the pieces look like atoms.                          *
 * ------------------------------------------------------------------------------------------------------------ */

static const double aim_mad_bragg[131] = {
    2.00, 0.35, 1.40, 1.45, 1.05, 0.85, 0.70, 0.65, 0.60, 0.50,
    1.50, 1.80, 1.50, 1.25, 1.10, 1.00, 1.00, 1.00, 1.80, 2.20,
    1.80, 1.60, 1.40, 1.35, 1.40, 1.40, 1.40, 1.35, 1.35, 1.35,
    1.35, 1.30, 1.25, 1.15, 1.15, 1.15, 1.90, 2.35, 2.00, 1.80,
    1.55, 1.45, 1.45, 1.35, 1.30, 1.35, 1.40, 1.60, 1.55, 1.55,
    1.45, 1.45, 1.40, 1.40, 2.10, 2.60, 2.15, 1.95, 1.85, 1.85,
    1.85, 1.85, 1.85, 1.85, 1.80, 1.75, 1.75, 1.75, 1.75, 1.75,
    1.75, 1.75, 1.55, 1.45, 1.35, 1.35, 1.30, 1.35, 1.35, 1.35,
    1.50, 1.90, 1.80, 1.60, 1.90, 1.45, 2.10, 1.80, 2.15, 1.95,
    1.80, 1.80, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
    1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
    1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
    1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75, 1.75,
    1.75};

typedef struct aim_mad_partition {
    int32_t       n;
    const double *xyz;
    double       *rab; /* [n n] distances between the centers */
    double       *aab; /* [n n] size-adjustment parameter of the pair, antisymmetric */
} aim_mad_partition;

static double aim_mad_bragg_radius(double z)
{
    if (!(z >= 0.0) || z > 130.5) return 1.75;
    const long k = lround(z); /* rounds half away from zero: 130.5 gives 131, one past the end of the table */
    if (k < 0 || k >= (long)(sizeof(aim_mad_bragg) / sizeof(aim_mad_bragg[0]))) return 1.75;
    return aim_mad_bragg[k];
}

AIM_INTERNAL double aim_bragg_slater_radius_bohr(double z)
{
    return aim_mad_bragg_radius(z) / AIM_BOHR_TO_ANGSTROM;
}

static int32_t aim_mad_partition_init(aim_mad_partition *p, int32_t n, const double *xyz, const double *Z)
{
    p->n = n;
    p->xyz = xyz;
    p->rab = (double *)calloc((size_t)n * (size_t)n, sizeof(double));
    p->aab = (double *)calloc((size_t)n * (size_t)n, sizeof(double));
    if (!p->rab || !p->aab) {
        free(p->rab);
        free(p->aab);
        p->rab = p->aab = NULL;
        return AIM_ERR_NOMEM;
    }
    for (int32_t a = 0; a < n; ++a) {
        for (int32_t b = a + 1; b < n; ++b) {
            const double dx = xyz[3 * b] - xyz[3 * a], dy = xyz[3 * b + 1] - xyz[3 * a + 1];
            const double dz = xyz[3 * b + 2] - xyz[3 * a + 2];
            const double r = sqrt(dx * dx + dy * dy + dz * dz);
            if (!(r > 1e-8)) { /* the weights divide by the distance between centers */
                free(p->rab);
                free(p->aab);
                p->rab = p->aab = NULL;
                return AIM_ERR_RANGE;
            }
            p->rab[a * n + b] = p->rab[b * n + a] = r;
            double adj = 0.0;
            if (Z) {
                const double chi = aim_mad_bragg_radius(Z[a]) / aim_mad_bragg_radius(Z[b]);
                const double u = (chi - 1.0) / (chi + 1.0);
                adj = (chi != 1.0) ? u / (u * u - 1.0) : 0.0;
                adj = fmax(-0.5, fmin(0.5, adj));
            }
            p->aab[a * n + b] = adj;
            p->aab[b * n + a] = -adj;
        }
    }
    return AIM_OK;
}

static void aim_mad_partition_free(aim_mad_partition *p)
{
    free(p->rab);
    free(p->aab);
    p->rab = p->aab = NULL;
}

static inline double aim_mad_becke_f(double x) { return 1.5 * x - 0.5 * x * x * x; }

/* The weight of center a at x; work holds 2 n doubles */
static double aim_mad_weight(const aim_mad_partition *p, const double x[3], int32_t a, double *work)
{
    const int32_t n = p->n;
    if (n == 1) return 1.0;
    double *dist = work, *P = work + n;
    for (int32_t b = 0; b < n; ++b) {
        const double dx = x[0] - p->xyz[3 * b], dy = x[1] - p->xyz[3 * b + 1], dz = x[2] - p->xyz[3 * b + 2];
        dist[b] = sqrt(dx * dx + dy * dy + dz * dz);
        P[b] = 1.0;
    }
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = i + 1; j < n; ++j) {
            const double mu = (dist[i] - dist[j]) / p->rab[i * n + j];
            const double nu = mu + p->aab[i * n + j] * (1.0 - mu * mu);
            const double s = 0.5 * (1.0 - aim_mad_becke_f(aim_mad_becke_f(aim_mad_becke_f(nu))));
            P[i] *= s;
            P[j] *= 1.0 - s;
        }
    }
    double sum = 0.0;
    for (int32_t b = 0; b < n; ++b) sum += P[b];
    return P[a] / sum;
}

/* ------------------------------------------------------------------------------------------------------------ *
 * Cubic spline with not-a-knot ends (the default of scipy's CubicSpline): value, linear, quadratic and cubic      *
 * coefficients in x - x_i for each interval, and the value alone at the last node. The slopes solve a              *
 * tridiagonal system by Gaussian elimination with row interchanges (the algorithm of LAPACK's dgtsv).              *
 * ------------------------------------------------------------------------------------------------------------ */

/* aim_spline1d_fit in src/AIM.c handles the cubic not-a-knot spline cleanly */
static int32_t aim_mad_spline(int n, const double *x, const double *y, double *c)
{
    return aim_spline1d_fit((int32_t)n, x, y, c);
}

/* ------------------------------------------------------------------------------------------------------------ *
 * Evaluation: value, gradient and Hessian in closed form                                                           *
 * ------------------------------------------------------------------------------------------------------------ */

static void aim_mad_eval_point_subset(const aim_multipole_approx_density *c, int32_t only_atom, const double xyz[3],
                                         int32_t order, double *rho, double g[3], double H[9])
{
    double r0 = 0.0, g0[3] = {0.0, 0.0, 0.0}, h0[9] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    const int32_t L = c->lmax, nlm = c->nlm, nmon = c->nmon;
    const int32_t a_begin = (only_atom >= 0) ? only_atom : 0;
    const int32_t a_end   = (only_atom >= 0) ? (only_atom + 1) : c->n_atoms;
    for (int32_t A = a_begin; A < a_end; ++A) {
        const double *R = &c->xyz[3 * A];
        const double x[3] = {xyz[0] - R[0], xyz[1] - R[1], xyz[2] - R[2]};
        const double t = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        const int32_t N = c->n_node[A];
        const double *tn = c->t + c->t_off[A];
        const double *cf = c->coef + 4 * (aim_int)nlm * c->t_off[A];
        double mon[AIM_MAD_NMON_MAX];
        if (L == 0) {
            mon[0] = 1.0;
        } else {
            double px[3][AIM_MAD_LMAX_MAX + 1];
            for (int q = 0; q < 3; ++q) {
                px[q][0] = 1.0;
                for (int j = 1; j <= L; ++j) px[q][j] = px[q][j - 1] * x[q];
            }
            for (int32_t k = 0; k < nmon; ++k) mon[k] = px[0][c->mon[3 * k]] * px[1][c->mon[3 * k + 1]] * px[2][c->mon[3 * k + 2]];
        }
        const int tail = (t >= tn[N - 1]);
        int32_t iv = N - 1;
        double dt = 0.0;
        if (!tail) {
            int32_t lo = 0, hi = N - 1;
            while (hi - lo > 1) {
                const int32_t mid = (lo + hi) >> 1;
                if (tn[mid] <= t) lo = mid; else hi = mid;
            }
            iv = lo;
            dt = t - tn[iv];
        }
        /* channel 0 is the spline of ln g_00; every other channel the spline of g_lm / g_00 */
        double s0, s1, s2;
        {
            const double *q = cf + 4 * (aim_int)iv;
            if (tail) {
                s0 = q[0] - c->kappa[A] * (t - tn[N - 1]);
                s1 = -c->kappa[A];
                s2 = 0.0;
            } else {
                s0 = q[0] + dt * (q[1] + dt * (q[2] + dt * q[3]));
                s1 = q[1] + dt * (2.0 * q[2] + dt * 3.0 * q[3]);
                s2 = 2.0 * q[2] + 6.0 * q[3] * dt;
            }
        }
        const double G0 = exp(s0), G1 = s1 * G0, G2 = (s2 + s1 * s1) * G0;
        for (int32_t lm = 0; lm < nlm; ++lm) {
            double gv, g1 = 0.0, g2 = 0.0;
            if (lm == 0) {
                gv = G0;
                g1 = G1;
                g2 = G2;
            } else {
                const double *q = cf + 4 * ((aim_int)lm * N + iv);
                double hv, h1 = 0.0, h2 = 0.0;
                if (tail) {
                    hv = q[0];
                } else {
                    hv = q[0] + dt * (q[1] + dt * (q[2] + dt * q[3]));
                    h1 = q[1] + dt * (2.0 * q[2] + dt * 3.0 * q[3]);
                    h2 = 2.0 * q[2] + 6.0 * q[3] * dt;
                }
                gv = hv * G0;
                g1 = h1 * G0 + hv * G1;
                g2 = h2 * G0 + 2.0 * h1 * G1 + hv * G2;
            }
            const int32_t *pp = &c->ptr[10 * lm];
            double S = 0.0;
            for (int32_t u = pp[0]; u < pp[1]; ++u) S += c->cf[u] * mon[c->mi[u]];
            r0 += gv * S;
            if (order < 1) continue;
            double Sd[3] = {0.0, 0.0, 0.0};
            for (int d = 0; d < 3; ++d) {
                for (int32_t u = pp[1 + d]; u < pp[2 + d]; ++u) Sd[d] += c->cf[u] * mon[c->mi[u]];
            }
            for (int d = 0; d < 3; ++d) g0[d] += 2.0 * x[d] * g1 * S + gv * Sd[d];
            if (order < 2) continue;
            double Sh[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0}; /* xx xy xz yy yz zz */
            for (int d = 0; d < 6; ++d) {
                for (int32_t u = pp[4 + d]; u < pp[5 + d]; ++u) Sh[d] += c->cf[u] * mon[c->mi[u]];
            }
            const double Hs[9] = {Sh[0], Sh[1], Sh[2], Sh[1], Sh[3], Sh[4], Sh[2], Sh[4], Sh[5]};
            for (int i = 0; i < 3; ++i) {
                for (int j = 0; j < 3; ++j) {
                    double v = 4.0 * x[i] * x[j] * g2 * S + 2.0 * g1 * (x[i] * Sd[j] + x[j] * Sd[i]) + gv * Hs[3 * i + j];
                    if (i == j) v += 2.0 * g1 * S;
                    h0[3 * i + j] += v;
                }
            }
        }
    }
    *rho = r0;
    if (order >= 1 && g) memcpy(g, g0, sizeof(g0));
    if (order >= 2 && H) memcpy(H, h0, sizeof(h0));
}

static void aim_mad_eval_point(const aim_multipole_approx_density *c, const double xyz[3], int32_t order, double *rho,
                                  double g[3], double H[9])
{
    aim_mad_eval_point_subset(c, -1, xyz, order, rho, g, H);
}

/* The l = 0 part of the multipole approximate density, the spherical average of each center's share: positive, whatever lmax is */
static double aim_mad_eval_spherical(const aim_multipole_approx_density *c, const double xyz[3])
{
    double r0 = 0.0;
    const double s00 = c->cf[c->ptr[0]]; /* S_00 is a constant, the first term of the first row */
    for (int32_t A = 0; A < c->n_atoms; ++A) {
        const double *R = &c->xyz[3 * A];
        const double t = (xyz[0] - R[0]) * (xyz[0] - R[0]) + (xyz[1] - R[1]) * (xyz[1] - R[1]) + (xyz[2] - R[2]) * (xyz[2] - R[2]);
        const int32_t N = c->n_node[A];
        const double *tn = c->t + c->t_off[A];
        const double *q0 = c->coef + 4 * (aim_int)c->nlm * c->t_off[A]; /* channel 0 */
        double s0;
        if (t >= tn[N - 1]) {
            s0 = q0[4 * (aim_int)(N - 1)] - c->kappa[A] * (t - tn[N - 1]);
        } else {
            int32_t lo = 0, hi = N - 1;
            while (hi - lo > 1) {
                const int32_t mid = (lo + hi) >> 1;
                if (tn[mid] <= t) lo = mid; else hi = mid;
            }
            const double dt = t - tn[lo];
            const double *q = q0 + 4 * (aim_int)lo;
            s0 = q[0] + dt * (q[1] + dt * (q[2] + dt * q[3]));
        }
        r0 += exp(s0) * s00;
    }
    return r0;
}

void aim_multipole_approx_density_destroy(aim_multipole_approx_density *c)
{
    if (!c) return;
    free(c->xyz);
    free(c->n_node);
    free(c->t_off);
    free(c->t);
    free(c->coef);
    free(c->kappa);
    free(c->mon);
    free(c->ptr);
    free(c->mi);
    free(c->cf);
    free(c->rep);
    free(c);
}

static int32_t aim_mad_eval_impl(const aim_multipole_approx_density *c, int32_t only_atom, aim_int n_pts,
                                    const double *xyz, int32_t deriv_order,
                                    double *rho_out, double *grad_out, double *hess_out)
{
    if (!c || n_pts < 0 || (n_pts > 0 && (!xyz || !rho_out)) || deriv_order < 0 || deriv_order > 2 ||
        (deriv_order >= 1 && n_pts > 0 && !grad_out) || (deriv_order >= 2 && n_pts > 0 && !hess_out)) {
        return AIM_ERR_ARG;
    }
    for (aim_int i = 0; i < n_pts; ++i) {
        if (!aim_all_finite(xyz + 3 * i, 3)) return AIM_ERR_ARG;
        aim_mad_eval_point_subset(
            c, only_atom, xyz + 3 * i, deriv_order, rho_out + i,
            deriv_order >= 1 ? grad_out + 3 * i : NULL,
            deriv_order >= 2 ? hess_out + 9 * i : NULL);
        /* a point so far out that its squared distance overflows has values that are not numbers */
        if (!isfinite(rho_out[i]) || (deriv_order >= 1 && !aim_all_finite(grad_out + 3 * i, 3)) ||
            (deriv_order >= 2 && !aim_all_finite(hess_out + 9 * i, 9))) {
            return AIM_ERR_RANGE;
        }
    }
    return AIM_OK;
}

int32_t aim_multipole_approx_density_eval_center(const aim_multipole_approx_density *c, int32_t center_idx, aim_int n_pts,
                                  const double *xyz, int32_t deriv_order,
                                  double *rho_out, double *grad_out, double *hess_out)
{
    if (!c || center_idx < 0 || center_idx >= c->n_atoms) return AIM_ERR_ARG;
    return aim_mad_eval_impl(c, center_idx, n_pts, xyz, deriv_order, rho_out, grad_out, hess_out);
}

int32_t aim_multipole_approx_density_eval(const aim_multipole_approx_density *c, aim_int n_pts, const double *xyz, int32_t deriv_order,
                           double *rho_out, double *grad_out, double *hess_out)
{
    return aim_mad_eval_impl(c, -1, n_pts, xyz, deriv_order, rho_out, grad_out, hess_out);
}

/* the multipole approximate density as the density source of the cheap search; the multipole approximate density must outlive every use */
static int32_t aim_mad_source_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                                      double *rho, double grad[3], double hess[9])
{
    (void)scratch;
    aim_mad_eval_point((const aim_multipole_approx_density *)user, xyz, deriv_order, rho, grad, hess);
    return AIM_OK;
}

int32_t aim_multipole_approx_density_as_source(const aim_multipole_approx_density *c, aim_density_source *source_out)
{
    if (!c || !source_out) return AIM_ERR_ARG;
    memset(source_out, 0, sizeof(*source_out));
    source_out->eval = aim_mad_source_eval;
    source_out->user = (void *)c;
    source_out->n_scratch = 0;
    source_out->n_centers = c->n_atoms;
    source_out->center_xyz = c->xyz;
    return AIM_OK;
}

/* ------------------------------------------------------------------------------------------------------------ *
 * Build: sample rho (order 0) on atom-centered shells, project on the harmonics, fit the splines                    *
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct aim_mad_job {
    const aim_density_source *src;
    const aim_mad_partition *part;
    int32_t        nlm, n_ang, n_max;
    const double  *dir, *wang, *Y; /* [3 n_ang], [n_ang], [n_ang nlm] */
    const double  *r;              /* [n_atoms n_max] node radii */
    const double  *xyz;
    const int32_t *item_atom;      /* work list of this batch */
    const int32_t *item_node;
    double        *f;              /* [n_atoms n_max nlm] */
    int32_t       *status;         /* per item: the status of the density callback (0 for none) */
    int64_t       *calls;          /* per item: the calls of the callback that were made */
    char          *oom;            /* per item: 1 when the worker could not allocate (not a failure of the callback) */
} aim_mad_job;

static void aim_mad_sample_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_mad_job *jb = (const aim_mad_job *)arg;
    const int32_t n = jb->part->n;
    /* every scratch of the density callback in this module comes from aim_cps_scratch_new: n_scratch doubles and,
     * after them, the call counter of the search, which the direct calls of the callback here leave alone */
    double *scratch = aim_cps_scratch_new(jb->src);
    double *work = (double *)malloc((size_t)(2 * n) * sizeof(double));
    double *val = (double *)malloc((size_t)jb->n_ang * sizeof(double));
    for (aim_int k = begin; k < end; ++k) {
        jb->calls[k] = 0;
        jb->oom[k] = 0;
        if (!scratch || !work || !val) {
            jb->status[k] = AIM_ERR_NOMEM;
            jb->oom[k] = 1; /* the library's own failure, whatever status a callback may return */
            continue;
        }
        const int32_t A = jb->item_atom[k], i = jb->item_node[k];
        const double rad = jb->r[(aim_int)A * jb->n_max + i];
        int32_t st = AIM_OK;
        for (int32_t j = 0; j < jb->n_ang && st == AIM_OK; ++j) {
            const double x[3] = {jb->xyz[3 * A] + rad * jb->dir[3 * j], jb->xyz[3 * A + 1] + rad * jb->dir[3 * j + 1],
                                 jb->xyz[3 * A + 2] + rad * jb->dir[3 * j + 2]};
            double rho = 0.0;
            ++jb->calls[k];
            st = jb->src->eval(jb->src->user, x, 0, scratch, &rho, NULL, NULL);
            if (st == AIM_OK && !isfinite(rho)) st = AIM_ERR_RANGE;
            if (st == AIM_OK) val[j] = aim_mad_weight(jb->part, x, A, work) * rho;
        }
        if (st != AIM_OK) {
            jb->status[k] = st;
            continue;
        }
        double *f = jb->f + ((aim_int)A * jb->n_max + i) * jb->nlm;
        for (int32_t lm = 0; lm < jb->nlm; ++lm) {
            double s = 0.0;
            for (int32_t j = 0; j < jb->n_ang; ++j) s += jb->wang[j] * val[j] * jb->Y[(aim_int)j * jb->nlm + lm];
            f[lm] = s;
        }
        jb->status[k] = AIM_OK;
    }
    free(scratch);
    free(work);
    free(val);
}

typedef struct aim_mad_spec {
    int32_t       lmax;
    int32_t       max_rnodes;
    double        ratio;     /* ratio of consecutive radial nodes */
    double        rho_floor;
    double        margin;
    const double *Z;         /* nuclear charges for the size adjustment of the partition, or NULL */
    const double *r_min;     /* [n_atoms] innermost radius, or NULL for AIM_MAD_RMIN_SOURCE */
    const aim_sym_group *grp; /* the certified group of the density, or NULL: the centers of an orbit but one are not sampled */
} aim_mad_spec;

static double aim_mad_default_ratio(int32_t lmax) { return lmax == 0 ? 1.46 : (lmax <= 2 ? 1.33 : 1.21); }

/* The real solid harmonics S_lm of the tables of c at x, all nlm of them */
static void aim_mad_harmonics_at(const aim_multipole_approx_density *c, const double x[3], double *S)
{
    double mon[AIM_MAD_NMON_MAX];
    for (int32_t k = 0; k < c->nmon; ++k) {
        mon[k] = pow(x[0], c->mon[3 * k]) * pow(x[1], c->mon[3 * k + 1]) * pow(x[2], c->mon[3 * k + 2]);
    }
    for (int32_t lm = 0; lm < c->nlm; ++lm) {
        double sv = 0.0;
        for (int32_t u = c->ptr[10 * lm]; u < c->ptr[10 * lm + 1]; ++u) sv += c->cf[u] * mon[c->mi[u]];
        S[lm] = sv;
    }
}

/* The matrix D (nlm x nlm, block diagonal in l, row-major) that rotates the harmonics, S_lm(R^{-1} z) = sum_m' D[m', m]
 * S_lm'(z), for the orthogonal matrix R (proper or improper), from the tables of the harmonics themselves: the angular rule
 * of the build (n_ang directions dir, weights wang, the harmonics Y at them) integrates the product of two harmonics of one
 * l exactly, so D[m', m] = sum_j w_j S_lm'(dir_j) S_lm(R^{-1} dir_j). Returns 0 when the rule does not make the harmonics
 * orthonormal to 1e-9 (the blocks of D are then not rotations), 1 otherwise. */
static int aim_mad_rotation_matrix(const aim_multipole_approx_density *c, int32_t n_ang, const double *dir, const double *wang,
                                   const double *Y, const double R[9], double *D)
{
    const int32_t nlm = c->nlm;
    double *Sr = (double *)malloc((size_t)nlm * sizeof(double));
    if (!Sr) return 0;
    memset(D, 0, (size_t)nlm * (size_t)nlm * sizeof(double));
    for (int32_t j = 0; j < n_ang; ++j) {
        const double *u = &dir[3 * (aim_int)j];
        const double v[3] = {R[0] * u[0] + R[3] * u[1] + R[6] * u[2], R[1] * u[0] + R[4] * u[1] + R[7] * u[2],
                             R[2] * u[0] + R[5] * u[1] + R[8] * u[2]};
        aim_mad_harmonics_at(c, v, Sr);
        for (int32_t l = 0; l <= c->lmax; ++l) {
            for (int32_t a = l * l; a < (l + 1) * (l + 1); ++a) {
                const double ya = wang[j] * Y[(aim_int)j * nlm + a];
                for (int32_t b = l * l; b < (l + 1) * (l + 1); ++b) D[(aim_int)a * nlm + b] += ya * Sr[b];
            }
        }
    }
    free(Sr);
    /* a rotation: orthogonal blocks */
    for (int32_t l = 0; l <= c->lmax; ++l) {
        for (int32_t a = l * l; a < (l + 1) * (l + 1); ++a) {
            for (int32_t b = l * l; b < (l + 1) * (l + 1); ++b) {
                double dot = 0.0;
                for (int32_t m = l * l; m < (l + 1) * (l + 1); ++m) dot += D[(aim_int)a * nlm + m] * D[(aim_int)b * nlm + m];
                if (!(fabs(dot - (a == b ? 1.0 : 0.0)) < 1e-9)) return 0;
            }
        }
    }
    return 1;
}

/* Build the multipole approximate density in src. *n_eval receives the number of values of rho the build used; a failure of
 * the density callback gives its status in *src_status (else 0). */
static aim_multipole_approx_density *aim_mad_build(aim_ctx *ctx, const aim_density_source *src, const aim_mad_spec *sp,
                                       int64_t *n_eval, int32_t *src_status, int32_t *status)
{
    *status = AIM_OK;
    *src_status = 0;
    *n_eval = 0;
    const int32_t n_atoms = src->n_centers, lmax = sp->lmax;
    aim_multipole_approx_density *c = (aim_multipole_approx_density *)calloc(1, sizeof(aim_multipole_approx_density));
    aim_mad_partition part = {0, NULL, NULL, NULL};
    double *dir = NULL, *wang = NULL, *Y = NULL, *r = NULL, *f = NULL, *rho0 = NULL, *scratch0 = NULL;
    int32_t *nr = NULL, *item_atom = NULL, *item_node = NULL, *istat = NULL, *n_max_a = NULL;
    double *ratio_a = NULL, *rmax_a = NULL;
    int64_t *icalls = NULL;
    char *done = NULL, *ioom = NULL;
    aim_sym_orbits orb;
    int32_t *rep_of = NULL, *rep_op = NULL; /* [n_atoms] the center that this one is the image of (itself: it is sampled), and the operation */
    double *rotD = NULL;                    /* [nlm nlm] the rotation of the harmonics for one operation */
    int32_t rc = AIM_OK;
    memset(&orb, 0, sizeof(orb));
    if (!c) { *status = AIM_ERR_NOMEM; return NULL; }
    rc = aim_mad_tables(c, lmax);
    if (rc != AIM_OK) goto fail;
    c->n_atoms = n_atoms;
    c->xyz = (double *)malloc((size_t)(3 * n_atoms) * sizeof(double));
    c->n_node = (int32_t *)calloc((size_t)n_atoms, sizeof(int32_t));
    c->t_off = (aim_int *)calloc((size_t)n_atoms + 1, sizeof(aim_int));
    c->kappa = (double *)calloc((size_t)n_atoms, sizeof(double));
    if (!c->xyz || !c->n_node || !c->t_off || !c->kappa) { rc = AIM_ERR_NOMEM; goto fail; }
    memcpy(c->xyz, src->center_xyz, (size_t)(3 * n_atoms) * sizeof(double));
    rc = aim_mad_partition_init(&part, n_atoms, c->xyz, sp->Z);
    if (rc != AIM_OK) goto fail;

    const int32_t nlm = c->nlm;
    int32_t n_ang = 0;
    rc = aim_quad_s2_rule_for_degree(2 * lmax + 3, 0, &n_ang, &dir, &wang);
    if (rc != AIM_OK) goto fail;
    c->n_angular = n_ang;
    Y = (double *)malloc((size_t)n_ang * (size_t)nlm * sizeof(double));
    if (!dir || !wang || !Y) { rc = AIM_ERR_NOMEM; goto fail; }
    for (int32_t j = 0; j < n_ang; ++j) {
        double mon[AIM_MAD_NMON_MAX];
        for (int32_t k = 0; k < c->nmon; ++k) {
            mon[k] = pow(dir[3 * j], c->mon[3 * k]) * pow(dir[3 * j + 1], c->mon[3 * k + 1]) * pow(dir[3 * j + 2], c->mon[3 * k + 2]);
        }
        for (int32_t lm = 0; lm < nlm; ++lm) {
            double s = 0.0;
            for (int32_t u = c->ptr[10 * lm]; u < c->ptr[10 * lm + 1]; ++u) s += c->cf[u] * mon[c->mi[u]];
            Y[(aim_int)j * nlm + lm] = s;
        }
    }

    /* The centers of an orbit of the group but one are not sampled: the shells about the image of a center are the
     * rotation of the shells about the center (the density is invariant, and so is the partition into centers), so that
     * the radial functions of a partner are those of its representative with the harmonics rotated. The partners are the
     * centers of an orbit of the certified group that have the representative's innermost radius and nuclear charge. */
    rep_of = (int32_t *)malloc((size_t)n_atoms * sizeof(int32_t));
    rep_op = (int32_t *)calloc((size_t)n_atoms, sizeof(int32_t));
    rotD = (double *)malloc((size_t)nlm * (size_t)nlm * sizeof(double));
    if (!rep_of || !rep_op || !rotD) { rc = AIM_ERR_NOMEM; goto fail; }
    for (int32_t A = 0; A < n_atoms; ++A) rep_of[A] = A;
    if (sp->grp && sp->grp->n_ops > 1 && sp->grp->n_ops <= AIM_SYM_MAX_OPS &&
        aim_sym_build_orbits(sp->grp, n_atoms, c->xyz, 0.0, &orb) == AIM_OK) {
        for (int32_t A = 0; A < n_atoms; ++A) {
            const int32_t Rr = orb.site_rep[A];
            if (Rr == A) continue;
            const double ra = sp->r_min ? sp->r_min[A] : AIM_MAD_RMIN_SOURCE, rr = sp->r_min ? sp->r_min[Rr] : AIM_MAD_RMIN_SOURCE;
            if (fabs(ra - rr) > 1e-12 * rr) continue;
            if (sp->Z && fabs(sp->Z[A] - sp->Z[Rr]) > 1e-12) continue;
            /* the harmonics rotate by this operation (an orthogonal D within the tolerance), or the center is sampled */
            if (!aim_mad_rotation_matrix(c, n_ang, dir, wang, Y, sp->grp->ops[orb.site_rep_op[A]].R, rotD)) continue;
            rep_of[A] = Rr;
            rep_op[A] = orb.site_rep_op[A];
        }
    }

    /* radii of the nodes of each center: r_i = r_min q^i, the last one on the nearest face of the search box at most */
    const double lq = log(sp->ratio);
    n_max_a = (int32_t *)calloc((size_t)n_atoms, sizeof(int32_t));
    ratio_a = (double *)calloc((size_t)n_atoms, sizeof(double));
    rmax_a = (double *)calloc((size_t)n_atoms, sizeof(double));
    rho0 = (double *)calloc((size_t)n_atoms, sizeof(double));
    nr = (int32_t *)calloc((size_t)n_atoms, sizeof(int32_t));
    done = (char *)calloc((size_t)n_atoms, 1);
    scratch0 = aim_cps_scratch_new(src);
    if (!n_max_a || !ratio_a || !rmax_a || !rho0 || !nr || !done || !scratch0) { rc = AIM_ERR_NOMEM; goto fail; }
    /* the density is not asked for beyond the search box: a sphere about a center reaches at most to the nearest face */
    double box_lo[3], box_hi[3];
    for (int i = 0; i < 3; ++i) {
        double lo = c->xyz[i], hi = c->xyz[i];
        for (int32_t A = 1; A < n_atoms; ++A) {
            lo = fmin(lo, c->xyz[3 * A + i]);
            hi = fmax(hi, c->xyz[3 * A + i]);
        }
        box_lo[i] = lo - sp->margin;
        box_hi[i] = hi + sp->margin;
    }
    int32_t n_max = 0;
    for (int32_t A = 0; A < n_atoms; ++A) {
        double rmax = 1e300;
        for (int i = 0; i < 3; ++i) rmax = fmin(rmax, fmin(c->xyz[3 * A + i] - box_lo[i], box_hi[i] - c->xyz[3 * A + i]));
        rmax_a[A] = rmax;
    }
    /* the shells of the centers of an orbit are those of one: the box does not map onto itself in general, and the nearest
     * face is nearer to some of them, so the shells stop at the nearest face of the orbit */
    for (int32_t A = 0; A < n_atoms; ++A) {
        if (rep_of[A] != A) rmax_a[rep_of[A]] = fmin(rmax_a[rep_of[A]], rmax_a[A]);
    }
    for (int32_t A = 0; A < n_atoms; ++A) {
        if (rep_of[A] != A) rmax_a[A] = rmax_a[rep_of[A]];
    }
    for (int32_t A = 0; A < n_atoms; ++A) {
        const double rmax = rmax_a[A];
        const double rmin = sp->r_min ? sp->r_min[A] : AIM_MAD_RMIN_SOURCE;
        /* a box that does not reach twice the innermost radius holds no shells to speak of */
        if (!(rmax >= 2.0 * rmin)) { rc = AIM_ERR_RANGE; goto fail; }
        double q = sp->ratio, nn = ceil(log(rmax / rmin) / lq) + 1.0;
        if (!(nn >= (double)AIM_MAD_MIN_RNODES)) { /* a small box: the least number of shells, at a finer ratio */
            nn = (double)AIM_MAD_MIN_RNODES;
            q = pow(rmax / rmin, 1.0 / (nn - 1.0));
        }
        int32_t max_rnodes = sp->max_rnodes > 0 ? sp->max_rnodes : AIM_MAD_MAX_RNODES;
        if (nn > (double)max_rnodes) { rc = AIM_ERR_RANGE; goto fail; }
        n_max_a[A] = (int32_t)nn;
        ratio_a[A] = q;
        rmax_a[A] = rmax;
        if (n_max_a[A] > n_max) n_max = n_max_a[A];
    }
    r = (double *)malloc((size_t)n_atoms * (size_t)n_max * sizeof(double));
    f = (double *)calloc((size_t)n_atoms * (size_t)n_max * (size_t)nlm, sizeof(double));
    item_atom = (int32_t *)malloc((size_t)n_atoms * AIM_MAD_BATCH * sizeof(int32_t));
    item_node = (int32_t *)malloc((size_t)n_atoms * AIM_MAD_BATCH * sizeof(int32_t));
    istat = (int32_t *)malloc((size_t)n_atoms * AIM_MAD_BATCH * sizeof(int32_t));
    icalls = (int64_t *)malloc((size_t)n_atoms * AIM_MAD_BATCH * sizeof(int64_t));
    ioom = (char *)malloc((size_t)n_atoms * AIM_MAD_BATCH);
    if (!r || !f || !item_atom || !item_node || !istat || !icalls || !ioom) { rc = AIM_ERR_NOMEM; goto fail; }
    for (int32_t A = 0; A < n_atoms; ++A) {
        const double rmin = sp->r_min ? sp->r_min[A] : AIM_MAD_RMIN_SOURCE;
        for (int32_t i = 0; i < n_max; ++i) r[(aim_int)A * n_max + i] = rmin * pow(ratio_a[A], (double)i);
        double *last = &r[(aim_int)A * n_max + n_max_a[A] - 1];
        *last = fmin(*last, rmax_a[A]); /* the last shell lies on the face of the box at most, never beyond it */
    }

    /* the value of rho at each center (a partner has the value of its representative) */
    for (int32_t A = 0; A < n_atoms; ++A) {
        if (rep_of[A] != A) continue;
        int32_t st = src->eval(src->user, &c->xyz[3 * A], 0, scratch0, &rho0[A], NULL, NULL);
        if (st == AIM_OK && !isfinite(rho0[A])) st = AIM_ERR_RANGE;
        ++*n_eval;
        if (st != AIM_OK) { *src_status = st; rc = (st > 0) ? AIM_ERR_ARG : st; goto fail; }
        /* the logarithm of the spherical part is splined, and the ratios of the other parts to it: a density that is
         * not positive at a center, a node of it, is not a multipole approximate density that this construction can hold */
        if (!(rho0[A] > 0.0)) { rc = AIM_ERR_RANGE; goto fail; }
    }
    for (int32_t A = 0; A < n_atoms; ++A) {
        if (rep_of[A] != A) rho0[A] = rho0[rep_of[A]];
    }

    aim_mad_job jb;
    memset(&jb, 0, sizeof(jb));
    jb.src = src; jb.part = &part; jb.nlm = nlm; jb.n_ang = n_ang; jb.n_max = n_max;
    jb.dir = dir; jb.wang = wang; jb.Y = Y; jb.r = r; jb.xyz = c->xyz;
    jb.item_atom = item_atom; jb.item_node = item_node; jb.f = f; jb.status = istat; jb.calls = icalls; jb.oom = ioom;
    const double f_stop = fmax(AIM_MAD_F_MIN, sp->rho_floor * AIM_MAD_STOP_BELOW);
    for (int32_t A = 0; A < n_atoms; ++A) done[A] = (char)(rep_of[A] != A);
    for (int32_t first = 0; first < n_max; first += AIM_MAD_BATCH) {
        aim_int ni = 0;
        for (int32_t A = 0; A < n_atoms; ++A) {
            if (done[A]) continue;
            for (int32_t i = first; i < first + AIM_MAD_BATCH && i < n_max_a[A]; ++i) {
                item_atom[ni] = A;
                item_node[ni] = i;
                ++ni;
            }
        }
        if (ni == 0) break;
        aim_parallel_for(ctx, ni, aim_mad_sample_worker, &jb);
        /* every call that was made, whether or not an item failed (the workers have all finished) */
        for (aim_int k = 0; k < ni; ++k) *n_eval += icalls[k];
        for (aim_int k = 0; k < ni; ++k) {
            if (ioom[k]) { rc = AIM_ERR_NOMEM; goto fail; }
            if (istat[k] != AIM_OK) {
                *src_status = istat[k];
                rc = (istat[k] > 0) ? AIM_ERR_ARG : istat[k];
                goto fail;
            }
        }
        for (int32_t A = 0; A < n_atoms; ++A) {
            if (done[A]) continue;
            for (int32_t i = first; i < first + AIM_MAD_BATCH && i < n_max_a[A] && !done[A]; ++i) {
                const double f00 = f[((aim_int)A * n_max + i) * nlm];
                if (i + 1 >= AIM_MAD_MIN_RNODES && f00 < f_stop) {
                    nr[A] = (f00 >= AIM_MAD_F_MIN) ? i + 1 : i;
                    done[A] = 1;
                } else if (i + 1 == n_max_a[A]) {
                    nr[A] = i + 1;
                    done[A] = 1;
                }
            }
        }
    }

    /* The shells about a center that an operation of the group fixes are invariant under it: the angular rule of the build is
     * not invariant under every operation of the group (a rotation by 120 degrees takes it to another rule), so that the
     * radial functions of the harmonics of a sampled center are projected onto the invariant ones, f <- (1/n) sum_g D_g f
     * over its stabilizer. The multipole approximate density, which is not the density, is then invariant under the group. */
    if (sp->grp && sp->grp->n_ops > 1 && sp->grp->n_ops <= AIM_SYM_MAX_OPS) {
        const double site = (sp->grp->site_tol > 0.0) ? sp->grp->site_tol
                          : 10.0 * ((sp->grp->geom_tol > 0.0) ? sp->grp->geom_tol : 1e-7);
        double *proj = (double *)malloc((size_t)nlm * (size_t)nlm * sizeof(double));
        double *row = (double *)malloc((size_t)nlm * sizeof(double));
        if (!proj || !row) { free(proj); free(row); rc = AIM_ERR_NOMEM; goto fail; }
        for (int32_t A = 0; A < n_atoms; ++A) {
            if (rep_of[A] != A) continue;
            int32_t n_stab = 0;
            memset(proj, 0, (size_t)nlm * (size_t)nlm * sizeof(double));
            for (int32_t a = 0; a < nlm; ++a) proj[(aim_int)a * nlm + a] = 1.0; /* the identity */
            for (int32_t g = 1; g < sp->grp->n_ops; ++g) {
                double img[3];
                aim_sym_apply_point(&sp->grp->ops[g], sp->grp->com, &c->xyz[3 * A], img);
                const double d = sqrt((img[0] - c->xyz[3 * A]) * (img[0] - c->xyz[3 * A]) +
                                      (img[1] - c->xyz[3 * A + 1]) * (img[1] - c->xyz[3 * A + 1]) +
                                      (img[2] - c->xyz[3 * A + 2]) * (img[2] - c->xyz[3 * A + 2]));
                if (d > site) continue;
                if (!aim_mad_rotation_matrix(c, n_ang, dir, wang, Y, sp->grp->ops[g].R, rotD)) continue;
                for (aim_int q = 0; q < (aim_int)nlm * nlm; ++q) proj[q] += rotD[q];
                ++n_stab;
            }
            if (n_stab == 0) continue;
            for (aim_int q = 0; q < (aim_int)nlm * nlm; ++q) proj[q] /= (double)(n_stab + 1);
            for (int32_t i = 0; i < nr[A]; ++i) {
                double *fa = f + ((aim_int)A * n_max + i) * nlm;
                for (int32_t a = 0; a < nlm; ++a) {
                    double v = 0.0;
                    for (int32_t b = 0; b < nlm; ++b) v += proj[(aim_int)a * nlm + b] * fa[b];
                    row[a] = v;
                }
                memcpy(fa, row, (size_t)nlm * sizeof(double));
            }
        }
        free(proj);
        free(row);
    }

    /* the rows of a partner: those of its representative, the harmonics rotated */
    for (int32_t A = 0; A < n_atoms; ++A) {
        if (rep_of[A] == A) continue;
        const int32_t Rr = rep_of[A];
        nr[A] = nr[Rr];
        if (!aim_mad_rotation_matrix(c, n_ang, dir, wang, Y, sp->grp->ops[rep_op[A]].R, rotD)) { rc = AIM_ERR_RANGE; goto fail; }
        for (int32_t i = 0; i < nr[Rr]; ++i) {
            const double *fr = f + ((aim_int)Rr * n_max + i) * nlm;
            double *fa = f + ((aim_int)A * n_max + i) * nlm;
            for (int32_t a = 0; a < nlm; ++a) {
                int32_t l = 0;
                while ((l + 1) * (l + 1) <= a) ++l;
                double v = 0.0;
                for (int32_t b = l * l; b < (l + 1) * (l + 1); ++b) v += rotD[(aim_int)a * nlm + b] * fr[b];
                fa[a] = v;
            }
        }
    }

    /* the splines of every atom */
    aim_int total = 0;
    for (int32_t A = 0; A < n_atoms; ++A) {
        if (nr[A] < 3) { rc = AIM_ERR_RANGE; goto fail; }
        c->n_node[A] = nr[A] + 1;
        c->t_off[A] = total;
        total += c->n_node[A];
    }
    c->t_off[n_atoms] = total;
    c->t = (double *)malloc((size_t)total * sizeof(double));
    c->coef = (double *)calloc((size_t)(4 * (aim_int)nlm * total), sizeof(double));
    if (!c->t || !c->coef) { rc = AIM_ERR_NOMEM; goto fail; }
    for (int32_t A = 0; A < n_atoms; ++A) {
        const int32_t N = c->n_node[A];
        double *tn = c->t + c->t_off[A];
        double *cf = c->coef + 4 * (aim_int)nlm * c->t_off[A];
        double *y = (double *)malloc((size_t)N * sizeof(double));
        double *g00 = (double *)malloc((size_t)N * sizeof(double));
        if (!y || !g00) { free(y); free(g00); rc = AIM_ERR_NOMEM; goto fail; }
        tn[0] = 0.0;
        for (int32_t i = 0; i < nr[A]; ++i) tn[i + 1] = r[(aim_int)A * n_max + i] * r[(aim_int)A * n_max + i];
        g00[0] = sqrt(4.0 * AIM_PI) * rho0[A];
        for (int32_t i = 0; i < nr[A]; ++i) g00[i + 1] = f[((aim_int)A * n_max + i) * nlm];
        for (int32_t k = 0; k < N; ++k) {
            if (!(g00[k] > AIM_MAD_F_MIN)) g00[k] = AIM_MAD_F_MIN;
            y[k] = log(g00[k]);
        }
        rc = aim_mad_spline(N, tn, y, cf);
        if (rc != AIM_OK) { free(y); free(g00); goto fail; }
        {
            const double dxl = tn[N - 1] - tn[N - 2];
            const double *q = cf + 4 * (N - 2);
            c->kappa[A] = fmax(-(q[1] + dxl * (2.0 * q[2] + dxl * 3.0 * q[3])), AIM_MAD_KAPPA_MIN);
        }
        for (int32_t lm = 1; lm < nlm; ++lm) {
            int32_t l = 0;
            while ((l + 1) * (l + 1) <= lm) ++l;
            const double rc_l = AIM_MAD_RC_PER_L * (double)l;
            double *gl = (double *)malloc((size_t)nr[A] * sizeof(double));
            if (!gl) { free(y); free(g00); rc = AIM_ERR_NOMEM; goto fail; }
            int32_t first_valid = -1;
            for (int32_t i = 0; i < nr[A]; ++i) {
                const double ri = r[(aim_int)A * n_max + i];
                gl[i] = f[((aim_int)A * n_max + i) * nlm + lm] / pow(ri, (double)l);
                if (first_valid < 0 && ri >= rc_l) first_valid = i;
            }
            if (first_valid < 0) first_valid = nr[A] - 1;
            for (int32_t i = 0; i < first_valid; ++i) gl[i] = gl[first_valid];
            for (int32_t i = 0; i < nr[A]; ++i) y[i + 1] = gl[i] / g00[i + 1];
            y[0] = y[1]; /* the ratio at the center is that at the first node: the density at the center is not divided by */
            free(gl);
            rc = aim_mad_spline(N, tn, y, cf + 4 * (aim_int)lm * N);
            if (rc != AIM_OK) { free(y); free(g00); goto fail; }
        }
        free(y);
        free(g00);
    }
    aim_mad_partition_free(&part);
    free(dir); free(wang); free(Y); free(r); free(f); free(rho0); free(scratch0);
    free(nr); free(item_atom); free(item_node); free(istat); free(n_max_a); free(done);
    free(icalls); free(ioom); free(ratio_a); free(rmax_a);
    {
        int any_partner = 0;
        for (int32_t A = 0; A < n_atoms; ++A) any_partner |= (rep_of[A] != A);
        if (any_partner) { c->rep = rep_of; rep_of = NULL; } /* the validation samples the centers that were sampled */
    }
    free(rep_of); free(rep_op); free(rotD);
    aim_sym_orbits_free(&orb);
    return c;

fail:
    *status = rc;
    aim_mad_partition_free(&part);
    free(dir); free(wang); free(Y); free(r); free(f); free(rho0); free(scratch0);
    free(nr); free(item_atom); free(item_node); free(istat); free(n_max_a); free(done);
    free(icalls); free(ioom); free(ratio_a); free(rmax_a);
    free(rep_of); free(rep_op); free(rotD);
    aim_sym_orbits_free(&orb);
    aim_multipole_approx_density_destroy(c);
    return NULL;
}

/* ------------------------------------------------------------------------------------------------------------ *
 * Public builders                                                                                                  *
 * ------------------------------------------------------------------------------------------------------------ */

static int32_t aim_mad_spec_from_options(const aim_ctx *ctx, const aim_multipole_approx_density_options *o, aim_mad_spec *sp)
{
    memset(sp, 0, sizeof(*sp));
    if (o && o->lmax > 0) {
        sp->lmax = o->lmax;
    } else if (aim_ctx_param_is_set_key(ctx, "mad.lmax")) {
        sp->lmax = (int32_t)aim_ctx_param_i64_or(ctx, "mad.lmax", 0);
    } else {
        sp->lmax = 0;
    }
    if (sp->lmax < 0 || sp->lmax > AIM_MAD_LMAX_MAX) return AIM_ERR_ARG;
    sp->max_rnodes = (int32_t)aim_ctx_param_i64_or(ctx, "mad.max_rnodes", AIM_MAD_MAX_RNODES);
    sp->ratio = (o && o->radial_ratio > 0.0) ? o->radial_ratio : aim_mad_default_ratio(sp->lmax);
    if (o && o->rho_floor > 0.0) {
        sp->rho_floor = o->rho_floor;
    } else if (aim_ctx_param_is_set_key(ctx, "mad.rho_floor")) {
        sp->rho_floor = aim_ctx_param_f64_or(ctx, "mad.rho_floor", AIM_MAD_RHO_FLOOR);
    } else {
        sp->rho_floor = AIM_MAD_RHO_FLOOR;
    }
    if (o && o->box_margin > 0.0) {
        sp->margin = o->box_margin;
    } else if (aim_ctx_param_is_set_key(ctx, "mad.box_margin")) {
        sp->margin = aim_ctx_param_f64_or(ctx, "mad.box_margin", AIM_MAD_BOX_MARGIN);
    } else {
        sp->margin = AIM_MAD_BOX_MARGIN;
    }
    if (!(sp->ratio > 1.0 && sp->ratio <= 4.0) || !isfinite(sp->rho_floor) || !isfinite(sp->margin)) return AIM_ERR_ARG;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_mad_check_source(const aim_density_source *src)
{
    /* the arguments of the exact search, and a bound on the coordinates of the centers */
    const int32_t rc = aim_cps_check_source(src);
    if (rc != AIM_OK) return rc;
    for (aim_int i = 0; i < 3 * (aim_int)src->n_centers; ++i) {
        if (!(fabs(src->center_xyz[i]) <= AIM_COORD_MAX)) return AIM_ERR_ARG;
    }
    return AIM_OK;
}

aim_multipole_approx_density *aim_multipole_approx_density_build_source(aim_ctx *ctx, const aim_density_source *source,
                                          const aim_multipole_approx_density_options *options, int32_t *status_out)
{
    int32_t dummy = 0, src_status = 0;
    int64_t n_eval = 0;
    if (!status_out) status_out = &dummy;
    aim_mad_spec sp;
    int32_t rc = aim_mad_check_source(source);
    if (rc == AIM_OK) rc = aim_mad_spec_from_options(ctx, options, &sp);
    if (rc != AIM_OK) {
        *status_out = rc;
        return NULL;
    }
    /* The centers of an orbit of the group of the density but one are not sampled (aim_mad_build). The group is the run's:
     * a source that the run does not describe is not certified here, since a certificate asks the density at points that
     * the build does not (the box is the limit of where it asks). */
    aim_sym_group grp;
    memset(&grp, 0, sizeof(grp));
    if (aim_cps_seed_thinning(ctx)) { /* cp.seed_thinning: off, every center is sampled */
        (void)aim_sym_get_source_installed(ctx, source, &grp);
        (void)aim_sym_group_filter_sites(ctx, &grp, source->n_centers, source->center_xyz, "multipole surrogate");
    }
    sp.grp = &grp;
    aim_multipole_approx_density *c = aim_mad_build(ctx, source, &sp, &n_eval, &src_status, status_out);
    aim_sym_group_free(&grp);
    return c;
}

AIM_INTERNAL int32_t aim_mad_wfn_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch, double *rho,
                                   double grad[3], double hess[9])
{
    aim_eval_density_point_buf((const aim_wfn *)user, xyz, deriv_order, scratch, rho, grad, hess, NULL, NULL, NULL);
    return AIM_OK;
}

/* the innermost radius of a center from the tightest primitive on it */
static void aim_mad_wfn_rmin(const aim_wfn *wfn, double *r_min)
{
    for (int32_t A = 0; A < wfn->n_atoms; ++A) {
        double amax = 0.0;
        const int32_t n_terms = wfn->ao_term_off[wfn->nao];
        for (int32_t k = 0; k < n_terms; ++k) {
            const aim_prim_term *p = &wfn->terms[k];
            if (fabs(p->center[0] - wfn->atom_xyz[3 * A]) < 1e-8 && fabs(p->center[1] - wfn->atom_xyz[3 * A + 1]) < 1e-8 &&
                fabs(p->center[2] - wfn->atom_xyz[3 * A + 2]) < 1e-8 && p->alpha > amax) {
                amax = p->alpha;
            }
        }
        r_min[A] = (amax > 0.0) ? AIM_MAD_RMIN_PER_SQRT_ALPHA / sqrt(2.0 * amax) : AIM_MAD_RMIN_SOURCE;
    }
}

aim_multipole_approx_density *aim_multipole_approx_density_build_wfn(aim_ctx *ctx, const aim_wfn *wfn, const aim_multipole_approx_density_options *options,
                                       int32_t *status_out)
{
    int32_t dummy = 0, src_status = 0;
    int64_t n_eval = 0;
    if (!status_out) status_out = &dummy;
    aim_mad_spec sp;
    int32_t rc = (wfn && wfn->n_atoms >= 1) ? aim_mad_spec_from_options(ctx, options, &sp) : AIM_ERR_ARG;
    if (rc != AIM_OK) {
        *status_out = rc;
        return NULL;
    }
    double *r_min = (double *)malloc((size_t)wfn->n_atoms * sizeof(double));
    if (!r_min) {
        *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    aim_mad_wfn_rmin(wfn, r_min);
    sp.Z = wfn->atomic_Z;
    sp.r_min = r_min;
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = aim_mad_wfn_eval;
    src.user = (void *)wfn;
    src.n_scratch = 10 * (aim_int)wfn->nao;
    src.n_centers = wfn->n_atoms;
    src.center_xyz = wfn->atom_xyz;
    /* the centers of an orbit of the group of the density but one are not sampled (aim_mad_build) */
    aim_sym_group grp;
    memset(&grp, 0, sizeof(grp));
    if (aim_cps_seed_thinning(ctx)) { /* cp.seed_thinning: off, every center is sampled */
        (void)aim_sym_get_wfn(ctx, wfn, &grp);
        (void)aim_sym_group_filter_sites(ctx, &grp, wfn->n_atoms, wfn->atom_xyz, "multipole surrogate");
    }
    sp.grp = &grp;
    aim_multipole_approx_density *c = aim_mad_build(ctx, &src, &sp, &n_eval, &src_status, status_out);
    aim_sym_group_free(&grp);
    free(r_min);
    return c;
}

/* ------------------------------------------------------------------------------------------------------------ *
 * The multipole-approximate-density-seeded search                                                                                        *
 * ------------------------------------------------------------------------------------------------------------ */

#define AIM_MAD_SCREEN      1e-4 /* seeds and box-face points where rho~ is below this multiple of the floor do not run */
#define AIM_MAD_ZONE_FACTOR 1.5  /* safety factor on the sampled length of the multipole approximate density's gradient error */
#define AIM_MAD_NBIN        360  /* decades of rho~, 1e-330 to 1e30: the length of the error is sampled per decade */
#define AIM_MAD_BIN0        330
#define AIM_MAD_MATCH_DIST  1e-3 /* a refined point and a point listed by the search are the same one within this (bohr) */
#define AIM_MAD_NEAR        0.5  /* a point found is a counterpart of a point of the multipole approximate density within this (bohr) */

/* Validation: the density and its gradient at points that the build did not use, on the shells between its nodes */
typedef struct aim_mad_valid {
    aim_int n;
    double   *x;    /* [3 n] */
    double   *rho;  /* exact density */
    double   *grad; /* [3 n] exact gradient */
    int32_t  *status;
    char     *oom;  /* 1 where the worker could not allocate: that point's density was not asked for */
    const aim_density_source *src;
} aim_mad_valid;

static void aim_mad_valid_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_mad_valid *v = (aim_mad_valid *)arg;
    double *scratch = aim_cps_scratch_new(v->src);
    for (aim_int i = begin; i < end; ++i) {
        v->oom[i] = 0;
        if (!scratch) {
            v->status[i] = AIM_ERR_NOMEM;
            v->oom[i] = 1;
            continue;
        }
        double H[9];
        int32_t st = v->src->eval(v->src->user, &v->x[3 * i], 2, scratch, &v->rho[i], &v->grad[3 * i], H);
        if (st == AIM_OK && !(isfinite(v->rho[i]) && isfinite(v->grad[3 * i]) && isfinite(v->grad[3 * i + 1]) &&
                                isfinite(v->grad[3 * i + 2]))) {
            st = AIM_ERR_RANGE;
        }
        v->status[i] = st;
    }
    free(scratch);
}

static void aim_mad_valid_free(aim_mad_valid *v)
{
    free(v->x);
    free(v->rho);
    free(v->grad);
    free(v->status);
    free(v->oom);
    memset(v, 0, sizeof(*v));
}

/* One point at the geometric mean of every pair of neighboring nodes of every center, in each direction of the rule that
 * is shifted against the one of the build, along the six coordinate half-axes, and towards and away from each of the six
 * nearest other centers: the critical points of a molecule lie on its axes of symmetry and on the lines through its
 * centers (a maximum behind the end atom of a chain, the bond points between), which the shifted rule does not reach */
#define AIM_MAD_NEIGHBORS 6

static int32_t aim_mad_valid_points(const aim_multipole_approx_density *c, aim_mad_valid *v)
{
    const int32_t n_ang = c->n_angular, nat = c->n_atoms;
#define AIM_MAD_IS_PARTNER(A) (c->rep && c->rep[(A)] != (A))
    const int32_t n_pair = (nat - 1 < AIM_MAD_NEIGHBORS) ? nat - 1 : AIM_MAD_NEIGHBORS;
    const int32_t n_dir = n_ang + 6 + 2 * n_pair;
    static const double axes[6][3] = {{1.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, -1.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, -1.0}};
    int32_t n_val_ang = 0;
    double *val_dir = NULL, *val_w = NULL;
    if (aim_quad_s2_rule_for_degree(2 * c->lmax + 3, 1, &n_val_ang, &val_dir, &val_w) != AIM_OK ||
        n_val_ang != n_ang) {
        free(val_dir);
        free(val_w);
        return AIM_ERR_NOMEM;
    }
    double *dir = (double *)malloc((size_t)(3 * n_dir) * sizeof(double));
    double *w = (double *)malloc((size_t)n_ang * sizeof(double));
    int32_t *nbr = (int32_t *)malloc((size_t)(n_pair + 1) * sizeof(int32_t)); /* not "near": a windows.h macro */
    double *nbr_d = (double *)malloc((size_t)(n_pair + 1) * sizeof(double));
    aim_int n = 0;
    for (int32_t A = 0; A < nat; ++A) {
        if (!AIM_MAD_IS_PARTNER(A)) n += (aim_int)(c->n_node[A] - 2) * n_dir;
    }
    v->n = n;
    v->x = (double *)malloc((size_t)(3 * n) * sizeof(double));
    v->rho = (double *)malloc((size_t)n * sizeof(double));
    v->grad = (double *)malloc((size_t)(3 * n) * sizeof(double));
    v->status = (int32_t *)malloc((size_t)n * sizeof(int32_t));
    v->oom = (char *)calloc((size_t)n + 1, 1);
    if (!dir || !w || !nbr || !nbr_d || !v->x || !v->rho || !v->grad || !v->status || !v->oom) {
        free(val_dir);
        free(val_w);
        free(dir);
        free(w);
        free(nbr);
        free(nbr_d);
        aim_mad_valid_free(v);
        return AIM_ERR_NOMEM;
    }
    memcpy(dir, val_dir, (size_t)(3 * n_ang) * sizeof(double));
    memcpy(w, val_w, (size_t)n_ang * sizeof(double));
    free(val_dir);
    free(val_w);
    memcpy(dir + 3 * n_ang, axes, sizeof(axes));
    aim_int k = 0;
    for (int32_t A = 0; A < nat; ++A) {
        if (AIM_MAD_IS_PARTNER(A)) continue; /* its points are the images of its representative's */
        /* the nearest other centers, by distance and then by index */
        int32_t m = 0;
        for (int32_t B = 0; B < nat; ++B) {
            if (B == A) continue;
            const double d = sqrt((c->xyz[3 * B] - c->xyz[3 * A]) * (c->xyz[3 * B] - c->xyz[3 * A]) +
                                  (c->xyz[3 * B + 1] - c->xyz[3 * A + 1]) * (c->xyz[3 * B + 1] - c->xyz[3 * A + 1]) +
                                  (c->xyz[3 * B + 2] - c->xyz[3 * A + 2]) * (c->xyz[3 * B + 2] - c->xyz[3 * A + 2]));
            int32_t p = (m < n_pair) ? m : n_pair - 1;
            if (m == n_pair && d >= nbr_d[p]) continue;
            while (p > 0 && nbr_d[p - 1] > d) {
                nbr_d[p] = nbr_d[p - 1];
                nbr[p] = nbr[p - 1];
                --p;
            }
            nbr_d[p] = d;
            nbr[p] = B;
            if (m < n_pair) ++m;
        }
        for (int32_t q = 0; q < m; ++q) {
            const int32_t B = nbr[q];
            for (int i = 0; i < 3; ++i) {
                const double u = (c->xyz[3 * B + i] - c->xyz[3 * A + i]) / nbr_d[q];
                dir[3 * (n_ang + 6 + 2 * q) + i] = u;
                dir[3 * (n_ang + 6 + 2 * q + 1) + i] = -u;
            }
        }
        const double *tn = c->t + c->t_off[A];
        for (int32_t i = 1; i + 1 < c->n_node[A]; ++i) {
            const double r = pow(tn[i] * tn[i + 1], 0.25); /* sqrt(r_i r_{i+1}) with t = r^2 */
            for (int32_t j = 0; j < n_dir; ++j, ++k) {
                for (int q = 0; q < 3; ++q) v->x[3 * k + q] = c->xyz[3 * A + q] + r * dir[3 * j + q];
            }
        }
    }
    free(dir);
    free(w);
    free(nbr);
    free(nbr_d);
#undef AIM_MAD_IS_PARTNER
    return AIM_OK;
}

/* The danger zone: rho~ not far below the floor, and the multipole approximate density's gradient not larger than `length` times the
 * Frobenius norm of its Hessian (the length is a distance: where it holds, a zero of the gradient is within reach of
 * the multipole approximate density's own error) */
typedef struct aim_mad_zone {
    const aim_multipole_approx_density *c;
    double               rho_cut;               /* AIM_MAD_SCREEN times the floor */
    double               length[AIM_MAD_NBIN]; /* by decade of rho~: the zone length there */
} aim_mad_zone;

static int aim_mad_bin(double rho)
{
    const int b = (int)floor(log10(rho)) + AIM_MAD_BIN0;
    return b < 0 ? 0 : (b >= AIM_MAD_NBIN ? AIM_MAD_NBIN - 1 : b);
}

static int32_t aim_mad_zone_admit(void *user, const double x[3])
{
    const aim_mad_zone *z = (const aim_mad_zone *)user;
    double rho, g[3], H[9];
    aim_mad_eval_point(z->c, x, 2, &rho, g, H);
    /* The harmonics of degree 1 and up can take the multipole approximate density to zero or below where the density is small, so the
     * magnitude screen looks at the larger of the multipole approximate density and its spherical part; where the multipole approximate density itself is not
     * positive it says nothing about where a zero of the gradient is, and the seed runs */
    if (!(fmax(rho, aim_mad_eval_spherical(z->c, x)) >= z->rho_cut)) return 0;
    if (!(rho > 0.0)) return 1;
    double hn = 0.0;
    for (int i = 0; i < 9; ++i) hn += H[i] * H[i];
    return sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]) <= z->length[aim_mad_bin(rho)] * sqrt(hn);
}

static int32_t aim_mad_zone_face(void *user, const double x[3])
{
    const aim_mad_zone *z = (const aim_mad_zone *)user;
    double rho;
    aim_mad_eval_point(z->c, x, 0, &rho, NULL, NULL);
    return fmax(rho, aim_mad_eval_spherical(z->c, x)) >= z->rho_cut;
}

typedef struct aim_mad_errors {
    double rho;                        /* sup |rho - rho~| */
    double grad;                       /* sup |grad rho - grad rho~| */
    double length;                     /* sup |grad rho - grad rho~| / ||hess rho~||_F */
    double by_bin[AIM_MAD_NBIN];    /* the same, by decade of rho~ */
} aim_mad_errors;

/* The errors on the validation sample, where rho or rho~ is not far below the floor */
static void aim_mad_error_stats(const aim_multipole_approx_density *c, const aim_mad_valid *v, double rho_cut, aim_mad_errors *e)
{
    memset(e, 0, sizeof(*e));
    for (aim_int i = 0; i < v->n; ++i) {
        double rho, g[3], H[9];
        aim_mad_eval_point(c, &v->x[3 * i], 2, &rho, g, H);
        if (!(fmax(rho, v->rho[i]) >= rho_cut)) continue;
        const double dg = sqrt((g[0] - v->grad[3 * i]) * (g[0] - v->grad[3 * i]) + (g[1] - v->grad[3 * i + 1]) * (g[1] - v->grad[3 * i + 1]) +
                               (g[2] - v->grad[3 * i + 2]) * (g[2] - v->grad[3 * i + 2]));
        double hn = 0.0;
        for (int q = 0; q < 9; ++q) hn += H[q] * H[q];
        e->rho = fmax(e->rho, fabs(rho - v->rho[i]));
        e->grad = fmax(e->grad, dg);
        if (hn > 0.0) {
            const double len = dg / sqrt(hn);
            e->length = fmax(e->length, len);
            if (rho > 0.0) {
                const int b = aim_mad_bin(rho);
                e->by_bin[b] = fmax(e->by_bin[b], len);
            }
        }
    }
}

/* The length by decade for the zone: the neighboring decades count, and a decade without sample takes the
 * nearest one that has one */
static void aim_mad_zone_lengths(const double *by_bin, double factor, double *length)
{
    for (int b = 0; b < AIM_MAD_NBIN; ++b) {
        double m = 0.0;
        int b_near = -1;
        for (int d = 0; d < AIM_MAD_NBIN && b_near < 0; ++d) {
            if (b - d >= 0 && by_bin[b - d] > 0.0) b_near = b - d;
            else if (b + d < AIM_MAD_NBIN && by_bin[b + d] > 0.0) b_near = b + d;
        }
        if (b_near >= 0) m = by_bin[b_near];
        for (int d = -1; d <= 1; ++d) {
            if (b + d >= 0 && b + d < AIM_MAD_NBIN) m = fmax(m, by_bin[b + d]);
        }
        length[b] = factor * m;
    }
}

/* ------------------------------------------------------------------------------------------------------------ *
 * Persistence pairs of the multipole approximate density's critical points                                                               *
 *                                                                                                                  *
 * The superlevel sets of rho~ grow as the level falls: a maximum is born, a bond point joins two maxima (the        *
 * younger, the lower, dies with it: a pair of dimension 0), a ring point closes a cage. Seen from below the cages  *
 * are born and a ring point joins two of them, or one and the outside (the same pairs of dimension 2). The bond    *
 * points that join nothing and the ring points that join nothing close and fill cycles (dimension 1): they are     *
 * counted, not paired. The ends of each bond point are found by following the steepest ascent from either side     *
 * along the eigenvector of its positive eigenvalue; those of a ring point by the steepest descent along its         *
 * negative one.                                                                                                    *
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct aim_mad_pair {
    int32_t hi, lo;      /* candidates: the point of the higher value and the one of the lower */
    int32_t dim;         /* 0 or 2 */
    double  persistence;
} aim_mad_pair;

typedef struct aim_mad_graph {
    aim_mad_pair *pair;
    int32_t          n_pairs;
    int32_t          n_loop_bond, n_loop_ring;
    int              consistent; /* every path ended on a point of the list, and exactly one maximum is unpaired */
} aim_mad_graph;

/* The steepest ascent (sgn = +1) or descent (sgn = -1) of the multipole approximate density from x0 + d0 dir, in steps of at most hmax,
 * shortened near the stop points. It returns the index of the stop point within whose radius it comes, -2 when it goes
 * farther than rfar from every center or (for the descent) below rho_stop, and -1 when it stalls or runs out of steps */
static int32_t aim_mad_trace(const aim_multipole_approx_density *c, const double x0[3], const double dir[3], double sgn, double d0,
                                int32_t nstop, const double *stop_xyz, const double *stop_rad, double hmax,
                                int32_t max_steps, double rfar, double rho_stop)
{
    double x[3] = {x0[0] + d0 * dir[0], x0[1] + d0 * dir[1], x0[2] + d0 * dir[2]};
    aim_density_source source;
    if (aim_multipole_approx_density_as_source(c, &source) != AIM_OK) return -1;
    double scratch[1] = {0.0};
    double adaptive_step = hmax;
    int32_t explicit_rejections = 0;
    const int32_t direction_sign = sgn < 0.0 ? -1 : 1;
    for (int32_t it = 0; it < max_steps; ++it) {
        double dmin = 1e300;
        for (int32_t j = 0; j < nstop; ++j) {
            const double dd = sqrt((x[0] - stop_xyz[3 * j]) * (x[0] - stop_xyz[3 * j]) +
                                   (x[1] - stop_xyz[3 * j + 1]) * (x[1] - stop_xyz[3 * j + 1]) +
                                   (x[2] - stop_xyz[3 * j + 2]) * (x[2] - stop_xyz[3 * j + 2]));
            if (dd < stop_rad[j]) return j;
            dmin = fmin(dmin, dd);
        }
        double d_near = 1e300;
        for (int32_t a = 0; a < c->n_atoms; ++a) {
            const double dd = sqrt((x[0] - c->xyz[3 * a]) * (x[0] - c->xyz[3 * a]) + (x[1] - c->xyz[3 * a + 1]) * (x[1] - c->xyz[3 * a + 1]) +
                                   (x[2] - c->xyz[3 * a + 2]) * (x[2] - c->xyz[3 * a + 2]));
            d_near = fmin(d_near, dd);
        }
        if (d_near > rfar) return -2;
        double h = hmax;
        if (nstop > 0) h = fmin(h, 0.1 * dmin);
        h = fmax(h, 1e-7);
        double rho = 0.0, g[3] = {0.0, 0.0, 0.0};
        if (source.eval(source.user, x, 1, scratch, &rho, g, NULL) != AIM_OK) return -1;
        const double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        if (!(gn > 1e-14) || !isfinite(gn)) return -1;
        if (direction_sign < 0 && rho < rho_stop) return -2;
        double next[3], accepted_step = 0.0;
        int32_t rc = aim_topology_flow_advance(
            &source, scratch, x, direction_sign, h, &adaptive_step,
            &explicit_rejections, next, &accepted_step);
        if (rc != AIM_OK) return -1;
        (void)accepted_step;
        memcpy(x, next, sizeof(x));
    }
    return -1;
}

AIM_INTERNAL int32_t aim_mad_uf_find(int32_t *parent, int32_t a)
{
    while (parent[a] != a) {
        parent[a] = parent[parent[a]];
        a = parent[a];
    }
    return a;
}

/* index order of candidates by value, descending (stable on the index) */
static int aim_mad_cmp_desc(const double *v, int32_t a, int32_t b)
{
    if (v[a] != v[b]) return v[a] > v[b] ? -1 : 1;
    return (a > b) - (a < b);
}

AIM_INTERNAL void aim_mad_sort_idx(int32_t *idx, int32_t n, const double *v, int descending)
{
    /* insertion sort: the lists are short */
    for (int32_t i = 1; i < n; ++i) {
        const int32_t t = idx[i];
        int32_t j = i - 1;
        while (j >= 0 && (descending ? aim_mad_cmp_desc(v, idx[j], t) > 0 : aim_mad_cmp_desc(v, idx[j], t) < 0)) {
            idx[j + 1] = idx[j];
            --j;
        }
        idx[j + 1] = t;
    }
}

static void aim_mad_graph_free(aim_mad_graph *g)
{
    free(g->pair);
    memset(g, 0, sizeof(*g));
}

static int32_t aim_mad_graph_build_tree(
    const aim_multipole_approx_density *c, const aim_cp *cand, int32_t n, double rho_floor,
    aim_mad_graph *gr,
    int32_t **peak_cp_out, int32_t *n_peaks_out,
    int32_t **parent_peak_out, int32_t **saddle_cp_out, double **pers_out)
{
    memset(gr, 0, sizeof(*gr));
    gr->consistent = 1;
    if (peak_cp_out) *peak_cp_out = NULL;
    if (n_peaks_out) *n_peaks_out = 0;
    if (parent_peak_out) *parent_peak_out = NULL;
    if (saddle_cp_out) *saddle_cp_out = NULL;
    if (pers_out) *pers_out = NULL;
    if (n == 0) return AIM_OK;
    int32_t *kind[4], *ends = NULL, *parent = NULL;
    double *val = (double *)malloc((size_t)n * sizeof(double));
    double *xyz[4];
    int32_t cnt[4] = {0, 0, 0, 0};
    for (int t = 0; t < 4; ++t) {
        kind[t] = (int32_t *)malloc((size_t)n * sizeof(int32_t));
        xyz[t] = (double *)malloc((size_t)(3 * n) * sizeof(double));
    }
    ends = (int32_t *)malloc((size_t)(2 * n) * sizeof(int32_t));
    parent = (int32_t *)malloc((size_t)(n + 1) * sizeof(int32_t));
    gr->pair = (aim_mad_pair *)malloc((size_t)n * sizeof(aim_mad_pair));
    int ok = val && ends && parent && gr->pair;
    for (int t = 0; t < 4; ++t) ok = ok && kind[t] && xyz[t];
    if (!ok) {
        free(val); free(ends); free(parent);
        for (int t = 0; t < 4; ++t) { free(kind[t]); free(xyz[t]); }
        aim_mad_graph_free(gr);
        return AIM_ERR_NOMEM;
    }
    for (int32_t k = 0; k < n; ++k) {
        val[k] = cand[k].rho;
        if (cand[k].type >= 1 && cand[k].type <= 4) {
            const int t = cand[k].type - 1;
            kind[t][cnt[t]] = k;
            memcpy(&xyz[t][3 * cnt[t]], cand[k].xyz, 3 * sizeof(double));
            ++cnt[t];
        }
    }
    const int32_t nmax = cnt[0], nbcp = cnt[1], nring = cnt[2], ncage = cnt[3];
    int32_t *pk_parent = (int32_t *)malloc((size_t)(nmax > 0 ? nmax : 1) * sizeof(int32_t));
    int32_t *pk_saddle = (int32_t *)malloc((size_t)(nmax > 0 ? nmax : 1) * sizeof(int32_t));
    double  *pk_pers   = (double *)malloc((size_t)(nmax > 0 ? nmax : 1) * sizeof(double));
    double  *stop_rad  = (double *)malloc((size_t)(nmax + ncage + 1) * sizeof(double));
    if (!stop_rad || !pk_parent || !pk_saddle || !pk_pers) {
        free(pk_parent); free(pk_saddle); free(pk_pers); free(stop_rad);
        free(val); free(ends); free(parent);
        for (int t = 0; t < 4; ++t) { free(kind[t]); free(xyz[t]); }
        aim_mad_graph_free(gr);
        return AIM_ERR_NOMEM;
    }
    for (int32_t j = 0; j < nmax; ++j) {
        pk_parent[j] = -1;
        pk_saddle[j] = -1;
        pk_pers[j] = val[kind[0][j]];
    }
    /* the ends of the bond points: ascent along +-v3 */
    for (int32_t b = 0; b < nbcp; ++b) {
        double rho, g[3], H[9], e[3], V[9];
        aim_mad_eval_point(c, &xyz[1][3 * b], 2, &rho, g, H);
        aim_jacobi_sym(3, H, e, V);
        const double v[3] = {V[2], V[5], V[8]}; /* the eigenvector of the largest eigenvalue */
        for (int s = 0; s < 2; ++s) {
            double dmin = 1e300;
            for (int32_t j = 0; j < nmax; ++j) {
                const double d = sqrt(pow(xyz[0][3 * j] - xyz[1][3 * b], 2) + pow(xyz[0][3 * j + 1] - xyz[1][3 * b + 1], 2) +
                                      pow(xyz[0][3 * j + 2] - xyz[1][3 * b + 2], 2));
                stop_rad[j] = fmax(2e-3, 0.02 * d);
                dmin = fmin(dmin, d);
            }
            const double dir[3] = {(s ? -1.0 : 1.0) * v[0], (s ? -1.0 : 1.0) * v[1], (s ? -1.0 : 1.0) * v[2]};
            const int32_t r = aim_mad_trace(c, &xyz[1][3 * b], dir, 1.0, nmax ? fmin(2e-3, 0.2 * dmin) : 2e-3, nmax, xyz[0],
                                               stop_rad, 0.02, 20000, 1e300, -1e300);
            ends[2 * b + s] = r;
        }
    }
    /* superlevel sets: bond points by falling value; the younger of the two maxima dies */
    for (int32_t j = 0; j < nmax; ++j) parent[j] = j;
    int32_t *order = (int32_t *)malloc((size_t)(nbcp + nring + 1) * sizeof(int32_t));
    if (!order) {
        free(pk_parent); free(pk_saddle); free(pk_pers);
        free(stop_rad); free(val); free(ends); free(parent);
        for (int t = 0; t < 4; ++t) { free(kind[t]); free(xyz[t]); }
        aim_mad_graph_free(gr);
        return AIM_ERR_NOMEM;
    }
    double *bval = (double *)calloc((size_t)(nbcp + nring + 1), sizeof(double));
    if (!bval) {
        free(pk_parent); free(pk_saddle); free(pk_pers);
        free(order); free(stop_rad); free(val); free(ends); free(parent);
        for (int t = 0; t < 4; ++t) { free(kind[t]); free(xyz[t]); }
        aim_mad_graph_free(gr);
        return AIM_ERR_NOMEM;
    }
    for (int32_t b = 0; b < nbcp; ++b) { order[b] = b; bval[b] = val[kind[1][b]]; }
    aim_mad_sort_idx(order, nbcp, bval, 1);
    for (int32_t q = 0; q < nbcp; ++q) {
        const int32_t b = order[q];
        const int32_t a1 = ends[2 * b], a2 = ends[2 * b + 1];
        if (a1 < 0 || a2 < 0) { gr->consistent = 0; continue; }
        const int32_t r1 = aim_mad_uf_find(parent, a1), r2 = aim_mad_uf_find(parent, a2);
        if (r1 == r2) { ++gr->n_loop_bond; continue; }
        const int32_t el = (val[kind[0][r1]] >= val[kind[0][r2]]) ? r1 : r2, yo = (el == r1) ? r2 : r1;
        parent[yo] = el;
        pk_parent[yo] = el;
        pk_saddle[yo] = kind[1][b];
        pk_pers[yo] = val[kind[0][yo]] - val[kind[1][b]];
        aim_mad_pair *p = &gr->pair[gr->n_pairs++];
        p->hi = kind[0][yo];
        p->lo = kind[1][b];
        p->dim = 0;
        p->persistence = val[p->hi] - val[p->lo];
    }
    int32_t roots = 0;
    for (int32_t j = 0; j < nmax; ++j) roots += (aim_mad_uf_find(parent, j) == j);
    if (nmax > 0 && roots != 1) gr->consistent = 0;
    if (nmax == 0) gr->consistent = 0;

    /* sublevel sets: ring points by rising value; the younger (the higher) of the two cages dies, the outside never */
    const int32_t ext = ncage; /* the index of the outside among the cages */
    for (int32_t j = 0; j <= ncage; ++j) parent[j] = j;
    for (int32_t r = 0; r < nring; ++r) {
        double rho, g[3], H[9], e[3], V[9];
        aim_mad_eval_point(c, &xyz[2][3 * r], 2, &rho, g, H);
        aim_jacobi_sym(3, H, e, V);
        const double v[3] = {V[0], V[3], V[6]}; /* the eigenvector of the smallest (negative) eigenvalue */
        for (int s = 0; s < 2; ++s) {
            double dmin = 1e300;
            for (int32_t j = 0; j < ncage; ++j) {
                const double d = sqrt(pow(xyz[3][3 * j] - xyz[2][3 * r], 2) + pow(xyz[3][3 * j + 1] - xyz[2][3 * r + 1], 2) +
                                      pow(xyz[3][3 * j + 2] - xyz[2][3 * r + 2], 2));
                stop_rad[j] = fmax(2e-3, 0.02 * d);
                dmin = fmin(dmin, d);
            }
            const double dir[3] = {(s ? -1.0 : 1.0) * v[0], (s ? -1.0 : 1.0) * v[1], (s ? -1.0 : 1.0) * v[2]};
            const int32_t t = aim_mad_trace(c, &xyz[2][3 * r], dir, -1.0, ncage ? fmin(2e-3, 0.2 * dmin) : 2e-3, ncage,
                                               xyz[3], stop_rad, 0.05, 20000, 25.0, 1e-9 * rho);
            ends[2 * r + s] = (t == -2) ? ext : t;
        }
    }
    for (int32_t r = 0; r < nring; ++r) { order[r] = r; bval[r] = val[kind[2][r]]; }
    aim_mad_sort_idx(order, nring, bval, 0);
    for (int32_t q = 0; q < nring; ++q) {
        const int32_t r = order[q];
        const int32_t a1 = ends[2 * r], a2 = ends[2 * r + 1];
        if (a1 < 0 || a2 < 0) { gr->consistent = 0; continue; }
        const int32_t r1 = aim_mad_uf_find(parent, a1), r2 = aim_mad_uf_find(parent, a2);
        if (r1 == r2) { ++gr->n_loop_ring; continue; }
        /* the elder is the outside, else the lower cage */
        const int32_t yo = (r1 == ext) ? r2 : ((r2 == ext) ? r1 : (val[kind[3][r1]] <= val[kind[3][r2]] ? r2 : r1));
        const int32_t el = (yo == r1) ? r2 : r1;
        parent[yo] = el;
        aim_mad_pair *p = &gr->pair[gr->n_pairs++];
        p->hi = kind[2][r];
        p->lo = kind[3][yo];
        p->dim = 2;
        p->persistence = val[p->hi] - val[p->lo];
    }
    if (gr->n_loop_bond != gr->n_loop_ring) gr->consistent = 0;
    if (n_peaks_out) *n_peaks_out = nmax;
    if (peak_cp_out && nmax > 0) {
        *peak_cp_out = (int32_t *)malloc((size_t)nmax * sizeof(int32_t));
        if (*peak_cp_out) memcpy(*peak_cp_out, kind[0], (size_t)nmax * sizeof(int32_t));
    }
    if (parent_peak_out) { *parent_peak_out = pk_parent; pk_parent = NULL; }
    if (saddle_cp_out) { *saddle_cp_out = pk_saddle; pk_saddle = NULL; }
    if (pers_out) { *pers_out = pk_pers; pk_pers = NULL; }
    free(pk_parent); free(pk_saddle); free(pk_pers);
    free(bval); free(order); free(stop_rad); free(val); free(ends); free(parent);
    for (int t = 0; t < 4; ++t) { free(kind[t]); free(xyz[t]); }
    (void)rho_floor;
    return AIM_OK;
}

static int32_t aim_mad_graph_build(const aim_multipole_approx_density *c, const aim_cp *cand, int32_t n, double rho_floor,
                                      aim_mad_graph *gr)
{
    return aim_mad_graph_build_tree(c, cand, n, rho_floor, gr, NULL, NULL, NULL, NULL, NULL);
}

typedef struct aim_mad_refine_job {
    const aim_density_source *src;
    double                      rho_floor;
    const double               *lo, *hi;
    const double               *seed;  /* [3 n] */
    double                     *xyz;   /* [3 n] refined */
    int32_t                    *state; /* 1 converged, 0 not, -1 the density callback failed, AIM_MAD_REFINE_OOM */
    int64_t                    *n_eval;
    int32_t                    *src_status; /* the status that the callback returned, where it failed */
} aim_mad_refine_job;

#define AIM_MAD_REFINE_OOM (-2) /* the worker could not allocate: the library's own failure */

static void aim_mad_refine_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    aim_mad_refine_job *jb = (aim_mad_refine_job *)arg;
    double *scratch = aim_cps_scratch_new(jb->src);
    for (aim_int i = begin; i < end; ++i) {
        jb->n_eval[i] = 0;
        jb->src_status[i] = 0;
        if (!scratch) {
            jb->state[i] = AIM_MAD_REFINE_OOM;
            continue;
        }
        jb->state[i] = aim_cps_refine_point(jb->src, jb->rho_floor, jb->lo, jb->hi, &jb->seed[3 * i], scratch,
                                              &jb->xyz[3 * i], &jb->n_eval[i], &jb->src_status[i]);
    }
    free(scratch);
}

static int32_t aim_mad_source_failure(aim_cp_search_report *report, int32_t code)
{
    memset(report, 0, sizeof(*report));
    report->status_flags = AIM_CPS_SOURCE_FAILED;
    report->source_status = code;
    return (code < 0) ? code : AIM_ERR_ARG;
}

/* The search of the exact density alone, with its call count */
static int32_t aim_mad_exact_search(aim_ctx *ctx, const aim_density_source *src, const aim_wfn *wfn,
                                       const aim_cp_search_options *options, int32_t max_cps, aim_cp *cps_out,
                                       aim_cp_search_report *report, int64_t *n_eval, const aim_sym_group *grp)
{
    aim_cps_ext ext;
    memset(&ext, 0, sizeof(ext));
    ext.group = grp; /* the group that the caller certified and restricted to the centers, or NULL: the search asks the run */
    ext.group_sites_filtered = (grp != NULL);
    int32_t rc = wfn ? aim_cps_search_wfn_ext(ctx, wfn, options, max_cps, cps_out, report, &ext)
                     : aim_cps_search_ext(ctx, src, options, max_cps, cps_out, report, &ext);
    *n_eval = ext.n_eval;
    return rc;
}

/* Which pairs exceed twice the error of the multipole approximate density in their own window. The window of a pair reaches from the
 * lowest density up to its higher critical value plus its persistence: where the multipole approximate density and the density are both
 * above the window their clipped values agree, so the cores do not enter. s_exact and s_cart are the density and the
 * multipole approximate density at the same ns points. */
static void aim_mad_guarantee(const aim_mad_graph *gr, const aim_cp *cand, const double *s_exact,
                                 const double *s_cart, aim_int ns, int32_t *flag, double *eps_out)
{
    for (int32_t i = 0; i < gr->n_pairs; ++i) {
        const aim_mad_pair *p = &gr->pair[i];
        const double cut = cand[p->hi].rho + p->persistence;
        double eps = 0.0;
        for (aim_int s = 0; s < ns; ++s) eps = fmax(eps, fabs(fmin(s_exact[s], cut) - fmin(s_cart[s], cut)));
        eps_out[i] = eps;
        flag[i] = (gr->consistent && p->persistence > 2.0 * eps);
    }
}

/* A critical point of the multipole approximate density has a counterpart among the points found when one of them has its type, lies within
 * AIM_MAD_NEAR of it (or of the point its refinement reached) and has a density within twice the window error of
 * the multipole approximate density's value there: the pair of the density that the stability theorem promises is made of two such points */
static int aim_mad_counterpart(const aim_cp *cp, const double *ref_xyz, int refined, const aim_cp *found,
                                  int32_t n_found, double eps)
{
    for (int32_t j = 0; j < n_found; ++j) {
        if (found[j].type != cp->type) continue;
        if (fabs(found[j].rho - cp->rho) > 2.0 * eps) continue;
        double d2 = 0.0, d2r = 1e300;
        for (int q = 0; q < 3; ++q) d2 += (found[j].xyz[q] - cp->xyz[q]) * (found[j].xyz[q] - cp->xyz[q]);
        if (refined) {
            d2r = 0.0;
            for (int q = 0; q < 3; ++q) d2r += (found[j].xyz[q] - ref_xyz[q]) * (found[j].xyz[q] - ref_xyz[q]);
        }
        if (d2 <= AIM_MAD_NEAR * AIM_MAD_NEAR || d2r <= AIM_MAD_NEAR * AIM_MAD_NEAR) return 1;
    }
    return 0;
}

static void aim_mad_search_free(void **p, int n)
{
    for (int i = 0; i < n; ++i) free(p[i]);
}

static int32_t aim_mad_search_with_approx(aim_ctx *ctx, const aim_density_source *source, const aim_wfn *wfn,
                                              const aim_multipole_approx_density *existing_c, const aim_cp_search_options *options,
                                              const aim_multipole_approx_density_options *copts, int32_t max_cps, aim_cp *cps_out,
                                              aim_cp_search_report *report, aim_multipole_approx_density_report *crep_out,
                                              aim_multipole_approx_density **retained_out)
{
    if (retained_out) *retained_out = NULL;
    aim_multipole_approx_density_report crep;
    memset(&crep, 0, sizeof(crep));
    int32_t rc = AIM_OK, result = AIM_OK;
    if (!report || max_cps < 0 || (max_cps > 0 && !cps_out)) return AIM_ERR_ARG;
    /* the arguments the exact search checks, checked once for both */
    if (wfn ? (wfn->n_atoms < 1) : (aim_mad_check_source(source) != AIM_OK)) return AIM_ERR_ARG;
    if (!copts && !existing_c) {
        rc = aim_mad_exact_search(ctx, source, wfn, options, max_cps, cps_out, report, &crep.n_eval_fallback, NULL);
        crep.n_eval_total = crep.n_eval_fallback;
        if (crep_out) *crep_out = crep;
        return rc;
    }
    /* the options of the search that the multipole approximate density shares: the floor and the box */
    const double rho_floor = (options && options->rho_floor > 0.0) ? options->rho_floor : AIM_MAD_RHO_FLOOR;
    const double margin = (options && options->box_margin > 0.0) ? options->box_margin : AIM_MAD_BOX_MARGIN;
    if (!isfinite(rho_floor) || !isfinite(margin)) return AIM_ERR_ARG;

    aim_mad_spec sp;
    memset(&sp, 0, sizeof(sp));
    if (!existing_c) {
        rc = aim_mad_spec_from_options(ctx, copts, &sp);
        if (rc != AIM_OK) return rc;
        sp.rho_floor = rho_floor;
        sp.margin = margin;
    }

    aim_density_source wsrc;
    const aim_density_source *src = source;
    double *r_min = NULL;
    if (wfn) {
        memset(&wsrc, 0, sizeof(wsrc));
        wsrc.eval = aim_mad_wfn_eval;
        wsrc.user = (void *)wfn;
        wsrc.n_scratch = 10 * (aim_int)wfn->nao;
        wsrc.n_centers = wfn->n_atoms;
        wsrc.center_xyz = wfn->atom_xyz;
        wsrc.n_mirror_planes = wfn->n_mirror_planes;
        wsrc.mirror_point = wfn->mirror_cbar;
        wsrc.mirror_normals = &wfn->mirror_normals[0][0];
        src = &wsrc;
        if (!existing_c) {
            r_min = (double *)malloc((size_t)wfn->n_atoms * sizeof(double));
            if (!r_min) return AIM_ERR_NOMEM;
            aim_mad_wfn_rmin(wfn, r_min);
            sp.Z = wfn->atomic_Z;
            sp.r_min = r_min;
        }
    }

    /* The group of the density (the run's, or certified here for a library call), restricted to the centers. The centers of
     * an orbit but one are not sampled, the multipole approximate density is symmetric by its construction, and the points
     * that the search of it finds are the images of one point of each orbit, of which one is refined on the density. A
     * certificate of a source calls the density, and those calls are counted with the build's. */
    aim_sym_group grp;
    int64_t n_cert = 0;
    memset(&grp, 0, sizeof(grp));
    if (aim_cps_seed_thinning(ctx)) { /* cp.seed_thinning: off, the search and the build have no group */
        if (wfn) (void)aim_sym_get_wfn(ctx, wfn, &grp);
        else (void)aim_sym_get_source_n(ctx, source, &grp, &n_cert);
        (void)aim_sym_group_filter_sites(ctx, &grp, src->n_centers, src->center_xyz, "multipole surrogate");
    }
    sp.grp = &grp;

    int64_t n_eval_build = 0;
    int32_t src_status = 0, bst = AIM_OK;
    int own_c = (existing_c == NULL);
    aim_multipole_approx_density *c = own_c ? aim_mad_build(ctx, src, &sp, &n_eval_build, &src_status, &bst)
                             : (aim_multipole_approx_density *)existing_c;
    free(r_min);
    n_eval_build += n_cert;
    if (!c) {
        crep.n_eval_build = n_eval_build;
        crep.n_eval_total = n_eval_build;
        if (src_status != 0) {
            if (crep_out) *crep_out = crep;
            aim_sym_group_free(&grp);
            return aim_mad_source_failure(report, src_status);
        }
        if (bst == AIM_ERR_NOMEM) {
            aim_sym_group_free(&grp);
            return bst;
        }
        crep.fallback = 1;
        crep.fallback_reason = AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_BUILD;
        rc = aim_mad_exact_search(ctx, source, wfn, options, max_cps, cps_out, report, &crep.n_eval_fallback, &grp);
        aim_sym_group_free(&grp);
        /* the exact search alone certifies the density as part of its own count: the certificate is the fallback's */
        crep.n_eval_fallback += n_cert;
        crep.n_eval_build -= n_cert;
        crep.n_eval_total = crep.n_eval_build + crep.n_eval_fallback;
        if (crep_out) *crep_out = crep;
        return rc;
    }
    crep.lmax = c->lmax;
    crep.n_eval_build = n_eval_build;

    double box_lo[3], box_hi[3];
    for (int i = 0; i < 3; ++i) {
        double lo = src->center_xyz[i], hi = src->center_xyz[i];
        for (int32_t a = 1; a < src->n_centers; ++a) {
            lo = fmin(lo, src->center_xyz[3 * a + i]);
            hi = fmax(hi, src->center_xyz[3 * a + i]);
        }
        box_lo[i] = lo - margin;
        box_hi[i] = hi + margin;
    }

    /* everything allocated below is released at the end */
    aim_mad_valid val;
    memset(&val, 0, sizeof(val));
    val.src = src;
    aim_cp *cand = NULL, *zcps = NULL;
    double *seed = NULL, *ref = NULL, *extra = NULL, *s_exact = NULL, *s_cart = NULL, *vcart = NULL, *geps = NULL;
    double *cseed = NULL, *cref = NULL;
    int32_t *rst = NULL, *rsrc = NULL, *gflag = NULL;
    int32_t *cand_rep = NULL, *cand_op = NULL, *todo = NULL, *crst = NULL, *crsrc = NULL;
    int64_t *rev = NULL, *crev = NULL;
    char *orbit_ok = NULL;
    aim_mad_zone *zone = NULL;
    aim_mad_graph gr;
    memset(&gr, 0, sizeof(gr));
    aim_cp_search_report crp, zrep;
    memset(&crp, 0, sizeof(crp));
    memset(&zrep, 0, sizeof(zrep));
    int32_t n_cand = 0, n_ref = 0, zcap = 0, cap = 256, n_zfound = 0;
    double rho_cut = AIM_MAD_SCREEN * rho_floor, cp_len = 0.0, cp_grad = 0.0, minp = 0.0;
    aim_mad_errors *err = NULL;
    aim_density_source csrc;

    /* 1. the error of the multipole approximate density, at points the build did not use */
    rc = aim_mad_valid_points(c, &val);
    if (rc != AIM_OK) goto cleanup;
    aim_parallel_for(ctx, val.n, aim_mad_valid_worker, &val);
    for (aim_int i = 0; i < val.n; ++i) crep.n_eval_validation += val.oom[i] ? 0 : 1; /* the calls that were made */
    for (aim_int i = 0; i < val.n; ++i) {
        if (val.oom[i]) {
            rc = AIM_ERR_NOMEM;
            goto cleanup;
        }
        if (val.status[i] != AIM_OK) {
            rc = aim_mad_source_failure(report, val.status[i]);
            goto cleanup;
        }
    }
    err = (aim_mad_errors *)malloc(sizeof(aim_mad_errors));
    zone = (aim_mad_zone *)malloc(sizeof(aim_mad_zone));
    vcart = (double *)malloc((size_t)(val.n + 1) * sizeof(double));
    if (!err || !zone || !vcart) {
        rc = AIM_ERR_NOMEM;
        goto cleanup;
    }
    aim_mad_error_stats(c, &val, rho_cut, err);
    for (aim_int i = 0; i < val.n; ++i) aim_mad_eval_point(c, &val.x[3 * i], 0, &vcart[i], NULL, NULL);
    crep.error_rho = err->rho;
    crep.error_grad = err->grad;
    crep.error_length = err->length;

    /* 2. the critical points of the multipole approximate density: the same search, on the multipole approximate density, with
     * the group of the density (the multipole approximate density is symmetric under it by its construction); it says which
     * of the points are images of which */
    aim_multipole_approx_density_as_source(c, &csrc);
    for (;;) {
        aim_cp *p = (aim_cp *)realloc(cand, (size_t)cap * sizeof(aim_cp));
        if (!p) { rc = AIM_ERR_NOMEM; goto cleanup; }
        cand = p;
        int32_t *pr = (int32_t *)realloc(cand_rep, (size_t)cap * sizeof(int32_t));
        if (!pr) { rc = AIM_ERR_NOMEM; goto cleanup; }
        cand_rep = pr;
        int32_t *po = (int32_t *)realloc(cand_op, (size_t)cap * sizeof(int32_t));
        if (!po) { rc = AIM_ERR_NOMEM; goto cleanup; }
        cand_op = po;
        aim_cps_ext sext;
        memset(&sext, 0, sizeof(sext));
        sext.group = &grp;
        sext.group_sites_filtered = 1;
        sext.out_rep = cand_rep;
        sext.out_op = cand_op;
        sext.out_cap = cap;
        rc = aim_cps_search_ext(ctx, &csrc, options, cap, cand, &crp, &sext);
        if (rc == AIM_ERR_RANGE && crp.n_found > cap) { cap = crp.n_found + 16; continue; }
        break;
    }
    if (rc == AIM_ERR_NOMEM) goto cleanup;
    /* a multipole approximate density that gives a value that is not finite has failed to be a multipole approximate density: that is no result of its search */
    if ((crp.status_flags & AIM_CPS_SOURCE_FAILED) || !(rc == AIM_OK || rc == AIM_ERR_CONVERGE || rc == AIM_ERR_RANGE)) {
        crep.fallback = 1;
        crep.fallback_reason = AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_BUILD;
        rc = AIM_OK;
        goto fallback;
    }
    n_cand = crp.n_written;
    crep.n_candidates = n_cand;

    /* 3. each candidate, refined on the density: one of each orbit of the group, and the others are its images, of which one
     * is checked against the density (a candidate that is not a point of the density's group is refined on its own) */
    seed = (double *)malloc((size_t)(3 * (n_cand + 1)) * sizeof(double));
    ref = (double *)malloc((size_t)(3 * (n_cand + 1)) * sizeof(double));
    cseed = (double *)malloc((size_t)(3 * (n_cand + 1)) * sizeof(double));
    cref = (double *)malloc((size_t)(3 * (n_cand + 1)) * sizeof(double));
    rst = (int32_t *)malloc((size_t)(n_cand + 1) * sizeof(int32_t));
    rev = (int64_t *)malloc((size_t)(n_cand + 1) * sizeof(int64_t));
    rsrc = (int32_t *)malloc((size_t)(n_cand + 1) * sizeof(int32_t));
    crst = (int32_t *)malloc((size_t)(n_cand + 1) * sizeof(int32_t));
    crev = (int64_t *)malloc((size_t)(n_cand + 1) * sizeof(int64_t));
    crsrc = (int32_t *)malloc((size_t)(n_cand + 1) * sizeof(int32_t));
    todo = (int32_t *)malloc((size_t)(n_cand + 1) * sizeof(int32_t));
    orbit_ok = (char *)calloc((size_t)n_cand + 1, 1);
    if (!seed || !ref || !cseed || !cref || !rst || !rev || !rsrc || !crst || !crev || !crsrc || !todo || !orbit_ok) {
        rc = AIM_ERR_NOMEM;
        goto cleanup;
    }
    for (int32_t k = 0; k < n_cand; ++k) {
        memcpy(&seed[3 * k], cand[k].xyz, 3 * sizeof(double));
        memcpy(&ref[3 * k], cand[k].xyz, 3 * sizeof(double));
        rst[k] = 0;
        rev[k] = 0;
        rsrc[k] = 0;
    }
    {
        int32_t n_todo = 0;
        for (int32_t k = 0; k < n_cand; ++k) if (cand_rep[k] == k) todo[n_todo++] = k;
        for (int phase = 0; phase < 2; ++phase) {
            /* phase 0: the representatives; phase 1: the images of an orbit whose checked image failed */
            if (phase == 1) {
                double ptol = 0.0, rtol = 0.0;
                aim_cps_image_tolerances(&grp, &ptol, &rtol);
                n_todo = 0;
                for (int32_t k = 0; k < n_cand; ++k) {
                    const int32_t r = cand_rep[k];
                    if (r == k || rst[r] != 1) continue;
                    double img[3];
                    aim_sym_apply_point(&grp.ops[cand_op[k]], grp.com, &ref[3 * r], img);
                    if (!orbit_ok[r]) { /* the first image of the orbit is the one that is checked */
                        int ok = 0, from_src = 0;
                        rc = aim_cps_verify_image_of(src, &ref[3 * r], img, ptol, rtol, 0.0, &crep.n_eval_refine, &ok, &from_src);
                        if (rc != AIM_OK) {
                            /* an AIM_ERR_NOMEM of the callback is its status, not an allocation of the library */
                            if (rc != AIM_ERR_NOMEM || from_src) rc = aim_mad_source_failure(report, rc);
                            goto cleanup;
                        }
                        orbit_ok[r] = (char)(ok ? 1 : 2);
                    }
                    if (orbit_ok[r] == 1) {
                        memcpy(&ref[3 * k], img, sizeof(img));
                        rst[k] = 1;
                    } else {
                        todo[n_todo++] = k; /* refined from the image of the representative's point, on its own */
                        memcpy(&seed[3 * k], img, sizeof(img));
                    }
                }
            }
            if (n_todo == 0) continue;
            for (int32_t t = 0; t < n_todo; ++t) memcpy(&cseed[3 * t], &seed[3 * todo[t]], 3 * sizeof(double));
            aim_mad_refine_job rj;
            rj.src = src; rj.rho_floor = rho_floor; rj.lo = box_lo; rj.hi = box_hi; rj.seed = cseed; rj.xyz = cref;
            rj.state = crst; rj.n_eval = crev; rj.src_status = crsrc;
            aim_parallel_for(ctx, n_todo, aim_mad_refine_worker, &rj);
            for (int32_t t = 0; t < n_todo; ++t) {
                const int32_t k = todo[t];
                memcpy(&ref[3 * k], &cref[3 * t], 3 * sizeof(double));
                rst[k] = crst[t];
                rev[k] = crev[t];
                rsrc[k] = crsrc[t];
            }
            /* every call that was made, whether or not a candidate before it failed (the workers have all finished) */
            for (int32_t t = 0; t < n_todo; ++t) crep.n_eval_refine += crev[t];
            for (int32_t t = 0; t < n_todo; ++t) {
                const int32_t k = todo[t];
                if (rst[k] == AIM_MAD_REFINE_OOM) {
                    rc = AIM_ERR_NOMEM;
                    goto cleanup;
                }
                if (rst[k] < 0) {
                    rc = aim_mad_source_failure(report, rsrc[k]);
                    goto cleanup;
                }
            }
        }
    }
    for (int32_t k = 0; k < n_cand; ++k) if (rst[k] == 1) ++n_ref;
    crep.n_candidates_refined = n_ref;

    /* 4. the multipole approximate density's persistence pairs */
    rc = aim_mad_graph_build(c, cand, n_cand, rho_floor, &gr);
    if (rc != AIM_OK) goto cleanup;
    crep.n_pairs = gr.n_pairs;
    crep.n_loops = gr.n_loop_bond;
    crep.multipole_approx_consistent = (gr.consistent && crp.euler == 1 && crp.n_degenerate == 0 && gr.n_loop_bond == gr.n_loop_ring);
    gr.consistent = crep.multipole_approx_consistent;

    /* 5. the length of the danger zone, by decade of rho~: the error on the sample and at the refined points, where
     * the multipole approximate density's gradient is the error of the multipole approximate density's gradient */
    for (int32_t k = 0; k < n_cand; ++k) {
        if (rst[k] != 1) continue;
        double rho, g[3], H[9];
        aim_mad_eval_point(c, &ref[3 * k], 2, &rho, g, H);
        double hn = 0.0;
        for (int q = 0; q < 9; ++q) hn += H[q] * H[q];
        const double gn = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
        cp_grad = fmax(cp_grad, gn);
        if (hn > 0.0) {
            const double len = gn / sqrt(hn);
            cp_len = fmax(cp_len, len);
            if (rho > 0.0) err->by_bin[aim_mad_bin(rho)] = fmax(err->by_bin[aim_mad_bin(rho)], len);
        }
    }
    crep.max_point_gradient = cp_grad;
    zone->c = c;
    zone->rho_cut = rho_cut;
    aim_mad_zone_lengths(err->by_bin, AIM_MAD_ZONE_FACTOR, zone->length);
    crep.zone_length = AIM_MAD_ZONE_FACTOR * fmax(err->length, cp_len);

    /* 6. the search of the danger zone, with the refined points as extra seeds */
    {
        const int32_t n_user = src->n_extra_seeds;
        extra = (double *)malloc((size_t)(3 * (n_user + n_ref + 1)) * sizeof(double));
        if (!extra) { rc = AIM_ERR_NOMEM; goto cleanup; }
        if (n_user > 0) memcpy(extra, src->extra_seed_xyz, (size_t)(3 * n_user) * sizeof(double));
        int32_t m = 0;
        for (int32_t k = 0; k < n_cand; ++k) {
            if (rst[k] == 1) memcpy(&extra[3 * (n_user + m++)], &ref[3 * k], 3 * sizeof(double));
        }
        aim_density_source zsrc = *src;
        zsrc.n_extra_seeds = n_user + n_ref;
        zsrc.extra_seed_xyz = extra;
        zcap = (max_cps > 2 * n_cand + 64) ? max_cps : 2 * n_cand + 64;
        for (;;) {
            aim_cps_ext ext;
            memset(&ext, 0, sizeof(ext));
            ext.admit = aim_mad_zone_admit;
            ext.admit_user = zone;
            ext.screen_face = aim_mad_zone_face;
            ext.screen_user = zone;
            ext.group = &grp; /* the extra seeds are the refined points of every orbit: the search keeps one of each */
            ext.group_sites_filtered = 1;
            ext.stop_on_sum = 1; /* the fallback looks for the missing points; this attempt need not */
            aim_cp *p = (aim_cp *)realloc(zcps, (size_t)(zcap + 1) * sizeof(aim_cp));
            if (!p) { rc = AIM_ERR_NOMEM; goto cleanup; }
            zcps = p;
            rc = aim_cps_search_ext(ctx, &zsrc, options, zcap, zcps, &zrep, &ext);
            crep.n_eval_zone += ext.n_eval;
            crep.n_seeds_refused += ext.n_seed_refused;
            crep.n_face_points_refused += ext.n_face_refused;
            if (rc == AIM_ERR_RANGE && zrep.n_found > zcap) { zcap = zrep.n_found + 16; continue; }
            break;
        }
    }
    if (rc != AIM_OK && rc != AIM_ERR_RANGE && rc != AIM_ERR_CONVERGE) {
        /* an allocation or density failure: nothing to fall back on */
        *report = zrep;
        goto cleanup;
    }
    rc = AIM_OK;
    n_zfound = zrep.n_written;

    /* 7. which points came from the candidates, which from the zone search */
    for (int32_t j = 0; j < n_zfound; ++j) {
        int from_candidate = 0;
        for (int32_t k = 0; k < n_cand && !from_candidate; ++k) {
            if (rst[k] != 1) continue;
            const double dx = zcps[j].xyz[0] - ref[3 * k], dy = zcps[j].xyz[1] - ref[3 * k + 1];
            const double dz = zcps[j].xyz[2] - ref[3 * k + 2];
            from_candidate = (dx * dx + dy * dy + dz * dz < AIM_MAD_MATCH_DIST * AIM_MAD_MATCH_DIST);
        }
        if (!from_candidate) ++crep.n_zone_found;
    }

    /* 8. the guaranteed pairs: the error of the multipole approximate density on the validation sample and at the points found */
    if (gr.n_pairs > 0) {
        gflag = (int32_t *)malloc((size_t)gr.n_pairs * sizeof(int32_t));
        geps = (double *)malloc((size_t)gr.n_pairs * sizeof(double));
        s_exact = (double *)malloc((size_t)(val.n + n_zfound + 1) * sizeof(double));
        s_cart = (double *)malloc((size_t)(val.n + n_zfound + 1) * sizeof(double));
        if (!gflag || !geps || !s_exact || !s_cart) { rc = AIM_ERR_NOMEM; goto cleanup; }
        for (aim_int i = 0; i < val.n; ++i) { s_exact[i] = val.rho[i]; s_cart[i] = vcart[i]; }
        for (int32_t j = 0; j < n_zfound; ++j) {
            s_exact[val.n + j] = zcps[j].rho;
            aim_mad_eval_point(c, zcps[j].xyz, 0, &s_cart[val.n + j], NULL, NULL);
        }
        aim_mad_guarantee(&gr, cand, s_exact, s_cart, val.n + n_zfound, gflag, geps);
        for (int32_t i = 0; i < gr.n_pairs; ++i) {
            if (!gflag[i]) continue;
            ++crep.n_pairs_guaranteed;
            if (crep.n_pairs_guaranteed == 1 || gr.pair[i].persistence < minp) minp = gr.pair[i].persistence;
            const int32_t hi = gr.pair[i].hi, lo = gr.pair[i].lo;
            if (aim_mad_counterpart(&cand[hi], &ref[3 * hi], rst[hi] == 1, zcps, n_zfound, geps[i]) &&
                aim_mad_counterpart(&cand[lo], &ref[3 * lo], rst[lo] == 1, zcps, n_zfound, geps[i])) {
                ++crep.n_pairs_matched;
            }
        }
        crep.min_pair_persistence = minp;
    }

    /* 9. the checks, on every point found (the list is cut off at max_cps only afterwards) */
    if (zrep.euler != 1) {
        crep.fallback = 1;
        crep.fallback_reason = AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_SUM;
    } else if (crep.n_pairs_matched < crep.n_pairs_guaranteed) {
        crep.fallback = 1;
        crep.fallback_reason = AIM_MULTIPOLE_APPROX_DENSITY_FALLBACK_PAIR;
    }
    if (!crep.fallback) {
        /* the report of the exact search of the points returned: written for max_cps as that search writes it */
        zrep.n_written = (zrep.n_found < max_cps) ? zrep.n_found : max_cps;
        for (int32_t j = 0; j < zrep.n_written; ++j) cps_out[j] = zcps[j];
        if (zrep.n_written < zrep.n_found) zrep.status_flags |= AIM_CPS_TRUNCATED;
        *report = zrep;
        crep.used = 1;
        result = (zrep.status_flags & AIM_CPS_TRUNCATED) ? AIM_ERR_RANGE : AIM_OK;
        goto cleanup;
    }

fallback:
    result = aim_mad_exact_search(ctx, source, wfn, options, max_cps, cps_out, report, &crep.n_eval_fallback, &grp);
    /* the exact search alone certifies the density as part of its own count: the certificate is the fallback's */
    crep.n_eval_fallback += n_cert;
    crep.n_eval_build -= n_cert;
    crep.used = 0;
    crep.n_zone_found = 0;
    goto finish;

cleanup:
    if (rc != AIM_OK) result = rc;
finish:
    crep.n_eval_total = crep.n_eval_build + crep.n_eval_validation + crep.n_eval_refine + crep.n_eval_zone + crep.n_eval_fallback;
    {
        void *bufs[] = {cand, zcps, seed, ref, extra, s_exact, s_cart, vcart, geps, rst, rsrc, gflag, rev, zone, err,
                        cseed, cref, cand_rep, cand_op, todo, crst, crsrc, crev, orbit_ok};
        aim_mad_search_free(bufs, (int)(sizeof(bufs) / sizeof(bufs[0])));
    }
    aim_sym_group_free(&grp);
    aim_mad_valid_free(&val);
    aim_mad_graph_free(&gr);
    if (own_c && c) {
        if (retained_out && result == AIM_OK && !crep.fallback) *retained_out = c;
        else aim_multipole_approx_density_destroy(c);
    }
    if (crep_out) *crep_out = crep;
    return result;
}

static int32_t aim_mad_search(aim_ctx *ctx, const aim_density_source *source, const aim_wfn *wfn,
                                 const aim_cp_search_options *options, const aim_multipole_approx_density_options *copts,
                                 int32_t max_cps, aim_cp *cps_out, aim_cp_search_report *report,
                                 aim_multipole_approx_density_report *crep_out)
{
    return aim_mad_search_with_approx(ctx, source, wfn, NULL, options, copts, max_cps, cps_out, report, crep_out, NULL);
}

#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_mad_search_source_retain(
    aim_ctx *ctx, const aim_density_source *source, const aim_cp_search_options *options,
    const aim_multipole_approx_density_options *copts, int32_t max_cps, aim_cp *cps_out,
    aim_cp_search_report *report, aim_multipole_approx_density_report *crep_out,
    aim_multipole_approx_density **retained_out)
{
    return aim_mad_search_with_approx(ctx, source, NULL, NULL, options, copts, max_cps, cps_out, report, crep_out, retained_out);
}
#endif

AIM_INTERNAL int32_t aim_multipole_approx_density_search_guide(aim_ctx *ctx, const aim_density_source *source,
                                                  const aim_density_source *guide,
                                                  const aim_cp_search_options *options, int32_t max_cps,
                                                  aim_cp *cps_out, aim_cp_search_report *report)
{
    if (!source || !guide || guide->eval != aim_mad_source_eval || !guide->user) return AIM_ERR_UNSUPPORTED;
    const aim_multipole_approx_density *c = (const aim_multipole_approx_density *)guide->user;
    if (aim_mad_check_source(source) != AIM_OK || c->n_atoms != source->n_centers) return AIM_ERR_UNSUPPORTED;
    for (int32_t i = 0; i < 3 * c->n_atoms; ++i) {
        if (!(fabs(c->xyz[i] - source->center_xyz[i]) <= 1e-12)) return AIM_ERR_UNSUPPORTED;
    }
    return aim_mad_search_with_approx(ctx, source, NULL, c, options, NULL, max_cps, cps_out, report, NULL, NULL);
}

int32_t aim_search_critical_points_multipole_approx_density_source(aim_ctx *ctx, const aim_density_source *source,
                                                    const aim_cp_search_options *options,
                                                    const aim_multipole_approx_density_options *approx_options, int32_t max_cps,
                                                    aim_cp *cps_out, aim_cp_search_report *report,
                                                    aim_multipole_approx_density_report *approx_report)
{
    return aim_mad_search(ctx, source, NULL, options, approx_options, max_cps, cps_out, report, approx_report);
}

int32_t aim_search_critical_points_multipole_approx_density(aim_ctx *ctx, const aim_wfn *wfn, const aim_cp_search_options *options,
                                             const aim_multipole_approx_density_options *approx_options, int32_t max_cps,
                                             aim_cp *cps_out, aim_cp_search_report *report,
                                             aim_multipole_approx_density_report *approx_report)
{
    return aim_mad_search(ctx, NULL, wfn, options, approx_options, max_cps, cps_out, report, approx_report);
}


#ifdef AIM_HAVE_HDF5
AIM_INTERNAL int32_t aim_mad_export_raw(
    const aim_multipole_approx_density *c,
    int32_t *n_atoms_out,
    int32_t *lmax_out,
    int32_t *nlm_out,
    int32_t *n_angular_out,
    const double **xyz_out,
    const int32_t **n_node_out,
    const aim_int **t_off_out,
    const double **t_out,
    const double **coef_out,
    const double **kappa_out)
{
    if (!c || !n_atoms_out || !lmax_out || !nlm_out || !n_angular_out ||
        !xyz_out || !n_node_out || !t_off_out || !t_out || !coef_out || !kappa_out) {
        return AIM_ERR_ARG;
    }
    *n_atoms_out   = c->n_atoms;
    *lmax_out      = c->lmax;
    *nlm_out       = c->nlm;
    *n_angular_out = c->n_angular;
    *xyz_out       = c->xyz;
    *n_node_out    = c->n_node;
    *t_off_out     = c->t_off;
    *t_out         = c->t;
    *coef_out      = c->coef;
    *kappa_out     = c->kappa;
    return AIM_OK;
}

AIM_INTERNAL aim_multipole_approx_density *aim_mad_import_raw(
    int32_t n_atoms,
    int32_t lmax,
    int32_t n_angular,
    const double *xyz,
    const int32_t *n_node,
    const aim_int *t_off,
    const double *t,
    const double *coef,
    const double *kappa,
    int32_t *status_out)
{
    if (status_out) *status_out = AIM_OK;
    if (n_atoms <= 0 || lmax < 0 || lmax > AIM_MAD_LMAX_MAX || n_angular <= 0 ||
        !xyz || !n_node || !t_off || !t || !coef || !kappa || t_off[0] != 0) {
        if (status_out) *status_out = AIM_ERR_ARG;
        return NULL;
    }
    const aim_int total = t_off[n_atoms];
    const aim_int nlm = (lmax + 1) * (lmax + 1);
    const int64_t count_limit = sizeof(aim_int) == sizeof(int32_t) ? INT32_MAX : INT64_MAX;
    if (total <= 0 || (int64_t)n_atoms > count_limit / 3 || total > count_limit / (4 * nlm) ||
        (uint64_t)n_atoms + 1 > SIZE_MAX / sizeof(aim_int) ||
        (uint64_t)n_atoms > SIZE_MAX / (3u * sizeof(double)) ||
        (uint64_t)total > SIZE_MAX / (4u * (size_t)nlm * sizeof(double))) {
        if (status_out) *status_out = AIM_ERR_RANGE;
        return NULL;
    }
    for (int32_t a = 0; a < n_atoms; ++a) {
        const aim_int off = t_off[a];
        if (off < 0 || off > total || n_node[a] < 2 || n_node[a] > total - off ||
            t_off[a + 1] != off + (aim_int)n_node[a] ||
            !(kappa[a] > 0.0) || !isfinite(kappa[a])) {
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }
        if (t[off] != 0.0) {
            if (status_out) *status_out = AIM_ERR_PARSE;
            return NULL;
        }
        for (int32_t i = 0; i < n_node[a]; ++i) {
            if (!isfinite(t[off + i]) || (i > 0 && !(t[off + i] > t[off + i - 1]))) {
                if (status_out) *status_out = AIM_ERR_PARSE;
                return NULL;
            }
        }
    }
    const aim_int xyz_count = 3 * (aim_int)n_atoms;
    const aim_int coef_count = 4 * nlm * total;
    if (!aim_all_finite(xyz, xyz_count) || !aim_all_finite(coef, coef_count)) {
        if (status_out) *status_out = AIM_ERR_PARSE;
        return NULL;
    }
    aim_multipole_approx_density *c = (aim_multipole_approx_density *)calloc(1, sizeof(*c));
    if (!c) {
        if (status_out) *status_out = AIM_ERR_NOMEM;
        return NULL;
    }
    int32_t rc = aim_mad_tables(c, lmax);
    if (rc != AIM_OK) {
        if (status_out) *status_out = rc;
        aim_multipole_approx_density_destroy(c);
        return NULL;
    }
    c->n_atoms = n_atoms;
    c->n_angular = n_angular;
    c->xyz = (double *)malloc((size_t)xyz_count * sizeof(double));
    c->n_node = (int32_t *)malloc((size_t)n_atoms * sizeof(int32_t));
    c->t_off = (aim_int *)malloc(((size_t)n_atoms + 1u) * sizeof(aim_int));
    c->t = (double *)malloc((size_t)total * sizeof(double));
    c->coef = (double *)malloc((size_t)coef_count * sizeof(double));
    c->kappa = (double *)malloc((size_t)n_atoms * sizeof(double));
    if (!c->xyz || !c->n_node || !c->t_off || !c->t || !c->coef || !c->kappa) {
        if (status_out) *status_out = AIM_ERR_NOMEM;
        aim_multipole_approx_density_destroy(c);
        return NULL;
    }
    memcpy(c->xyz, xyz, (size_t)xyz_count * sizeof(double));
    memcpy(c->n_node, n_node, (size_t)n_atoms * sizeof(int32_t));
    memcpy(c->t_off, t_off, ((size_t)n_atoms + 1u) * sizeof(aim_int));
    memcpy(c->t, t, (size_t)total * sizeof(double));
    memcpy(c->coef, coef, (size_t)coef_count * sizeof(double));
    memcpy(c->kappa, kappa, (size_t)n_atoms * sizeof(double));
    return c;
}
#endif /* AIM_HAVE_HDF5 */
