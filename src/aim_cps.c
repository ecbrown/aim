/*
 * aim_cps.c — Critical-Point Search for the Molecular Electron Density
 *
 * A sampled multistart Newton search for the zeros of grad rho. It is not an exhaustive or interval method: it
 * reports the points it reached, and the Poincare-Hopf sum of those points as computed. When the superlevel set
 * rho >= floor is compact, the sum of a complete set of non-degenerate points in it is its Euler characteristic, 1 when
 * that region is a ball; a sum of 1 never shows completeness (missed points can cancel). The regions the listed bond
 * points join are found by rising paths from each (aim_cp_regions).
 *
 * The search sees the density only through a aim_density_source (rho, gradient and Hessian by callback, plus the
 * centres it seeds from), so any real density can use it; the aim_wfn entry points are one such source.
 *
 * Every seed is processed independently and writes only its own record; records are merged serially in seed order,
 * so the result does not depend on the backend or the thread count. No random numbers are used.
 *
 * With a certified symmetry group of more than one operation (the run's state, or the caller's through aim_cps_ext) the
 * search works on orbit representatives: it seeds one point of each orbit, refines and describes one point of each orbit,
 * unfolds the points it finds by the group and evaluates the density at one image of each orbit to check it; an orbit
 * that fails the check is searched at its images (see "The search on orbit representatives" below).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_internal.h"

#include <float.h>

#define AIM_CPS_RHO_FLOOR     1e-10  /* default density below which no point is reported */
#define AIM_CPS_BOX_MARGIN    12.0   /* default margin of the search box beyond the nuclei, bohr */
#define AIM_CPS_MAX_ROUNDS    6      /* default number of refinement rounds after the geometric round */
#define AIM_CPS_MIN_ROUNDS    3
#define AIM_CPS_QUIET_ROUNDS  2      /* rounds without a new point before an early stop */
#define AIM_CPS_NEWTON_ITS    140
#define AIM_CPS_STEP_TOL      1e-8   /* Newton step length in bohr: independent of the density's magnitude */
#define AIM_CPS_MERGE_DIST    1e-4   /* converged points closer than this are one point */
#define AIM_CPS_NSHELL_DIR    32
#define AIM_CPS_AXIS_STEP     0.25   /* bohr between the grid points of the scan of an axis of rotation */
#define AIM_CPS_AXIS_MAX      4000   /* most grid points of one axis */
#define AIM_CPS_AXIS_CLASSES  3      /* most classes of axes that are scanned */
#define AIM_CPS_PAIR_CUT      12.0
#define AIM_CPS_CLUSTER_CUT   9.0
#define AIM_CPS_NEIGHBOURS    8
#define AIM_CPS_FRAME_RADIUS  12     /* extent of the extra centroid rays, bohr */
#define AIM_CPS_ASCENT_STEPS  4000   /* steepest-ascent steps before a path from a bond point counts as lost */
#define AIM_CPS_ASCENT_BALL   0.01   /* bohr, at most: the ball about a listed maximum where such a path ends */
#define AIM_CPS_ASCENT_KICKS  8      /* saddles a path may leave along an ascending direction */

enum aim_cps_state {
    AIM_CPS_SKIPPED = 0,     /* seed below the density floor */
    AIM_CPS_CONVERGED,
    AIM_CPS_FLAT_ROOT,       /* zero gradient and Hessian at positive density */
    AIM_CPS_UNCONVERGED,
    AIM_CPS_LEFT,            /* left the box or the density region */
    AIM_CPS_BELOW_FLOOR,     /* converged to a point below the density floor */
    AIM_CPS_FAILED           /* allocation or density callback error, in the record's code */
};

typedef struct aim_cps_seeds {
    double   *xyz;
    aim_int n, cap;
    int       oom;
} aim_cps_seeds;

typedef struct aim_cps_hit {
    double  xyz[3];
    int32_t state;
    int32_t code;
    int32_t from_source;
    int64_t n_eval;
} aim_cps_hit;

typedef struct aim_cps_job {
    const aim_density_source *src;
    const double               *seeds;
    aim_cps_hit              *hits;
    double                      rho_floor;
    double                      step_tol;
    double                      merge_dist;
    double                      krawczyk_hw;
    double                      eigen_tol;
    int32_t                     newton_iters;
    double                      lo[3], hi[3];
    aim_cps_ext              *ext;
    char                       *admitted;
    aim_int                   n_exempt; /* the first seeds of a run that the admit function is not asked about */
} aim_cps_job;

/* The points found, in the order they were found. rep and op say which are images: the point j is the image of the point
 * rep[j] under the operation op[j] of the search's group (rep[j] = j, op[j] = 0 for a point that a Newton iteration
 * reached; the images of a point are appended after it). */
typedef struct aim_cps_list {
    aim_cp  *cp;
    int32_t *rep;
    int32_t *op;
    int32_t  n, cap;
} aim_cps_list;

/* a new point at the end of the list: its own representative, or the image of rep under operation op */
static int32_t aim_cps_list_slot(aim_cps_list *list, int32_t rep, int32_t op, aim_cp **out)
{
    if (list->n == list->cap) {
        const int32_t cap = list->cap ? 2 * list->cap : 64;
        aim_cp *p = (aim_cp *)realloc(list->cp, (size_t)cap * sizeof(aim_cp));
        if (!p) return AIM_ERR_NOMEM;
        list->cp = p;
        int32_t *r = (int32_t *)realloc(list->rep, (size_t)cap * sizeof(int32_t));
        if (!r) return AIM_ERR_NOMEM;
        list->rep = r;
        int32_t *o = (int32_t *)realloc(list->op, (size_t)cap * sizeof(int32_t));
        if (!o) return AIM_ERR_NOMEM;
        list->op = o;
        list->cap = cap;
    }
    const int32_t j = list->n++;
    list->rep[j] = (rep < 0) ? j : rep;
    list->op[j] = op;
    *out = &list->cp[j];
    return AIM_OK;
}

static void aim_cps_list_free(aim_cps_list *list)
{
    free(list->cp);
    free(list->rep);
    free(list->op);
    memset(list, 0, sizeof(*list));
}

static void aim_cps_push(aim_cps_seeds *s, double x, double y, double z)
{
    if (s->oom) return;
    if (s->n == s->cap) {
        aim_int cap = s->cap ? 2 * s->cap : 1024;
        double *p = (double *)realloc(s->xyz, (size_t)(3 * cap) * sizeof(double));
        if (!p) { s->oom = 1; return; }
        s->xyz = p;
        s->cap = cap;
    }
    s->xyz[3 * s->n + 0] = x;
    s->xyz[3 * s->n + 1] = y;
    s->xyz[3 * s->n + 2] = z;
    ++s->n;
}

/* Newton step -H^{-1} g in the eigenbasis of H, with relative threshold eig_tol on H: returns 0 if H vanishes */
static int aim_newton_step3_tol(const double H[9], const double g[3], double eig_tol, double step[3])
{
    double e[3], V[9];
    aim_jacobi_sym(3, H, e, V);
    double big = fmax(fabs(e[0]), fmax(fabs(e[1]), fabs(e[2])));
    if (!(big > 0.0)) return 0;
    const double rel = (eig_tol > 0.0) ? eig_tol : 1e-10;
    step[0] = step[1] = step[2] = 0.0;
    for (int k = 0; k < 3; ++k) {
        double lam = e[k];
        double gk = V[0 + k] * g[0] + V[3 + k] * g[1] + V[6 + k] * g[2];
        /* along a flat direction with a gradient at rounding level (a continuum of zeros) there is no step */
        if (fabs(lam) < rel * big && fabs(gk) < 1e-12 * big) continue;
        if (fabs(lam) < 1e-14 * big) lam = (lam < 0.0) ? -1e-14 * big : 1e-14 * big;
        double c = gk / lam;
        for (int i = 0; i < 3; ++i) step[i] -= V[3 * i + k] * c;
    }
    return 1;
}

AIM_INTERNAL int aim_newton_step3(const double H[9], const double g[3], double step[3])
{
    return aim_newton_step3_tol(H, g, 1e-10, step);
}

/* The scratch of a caller holds n_scratch doubles of the source and, after them, a count of its calls. Only calls through
 * aim_cps_jet are counted there; where the callback is called directly (the build and the validation of the multipole approximate density,
 * which are not searches) the worker that calls it counts its own calls. */
#define AIM_CPS_NCALL(src) ((size_t)((src)->n_scratch > 0 ? (src)->n_scratch : 1))

static int32_t aim_cps_jet(const aim_density_source *src, const double x[3], int32_t order, double *scratch,
                             double *rho, double g[3], double H[9])
{
    scratch[AIM_CPS_NCALL(src)] += 1.0;
    int32_t rc = src->eval(src->user, x, order, scratch, rho, g, H);
    if (rc != AIM_OK) return rc;
    /* a value that is not a number is a failure of the source, not a low density */
    int ok = isfinite(*rho);
    if (order >= 2) {
        for (int i = 0; i < 3; ++i) ok = ok && isfinite(g[i]);
        for (int i = 0; i < 9; ++i) ok = ok && isfinite(H[i]);
    }
    return ok ? AIM_OK : AIM_ERR_RANGE;
}

static double *aim_cps_scratch(const aim_density_source *src)
{
    aim_int n = src->n_scratch > 0 ? src->n_scratch : 1;
    /* a count whose byte size would wrap gives the callback less storage than it declared; the double after the n_scratch of
     * the callback counts its calls (AIM_CPS_NCALL), so that n + 1 doubles are asked for */
    if ((uint64_t)n >= (uint64_t)(SIZE_MAX / sizeof(double))) return NULL;
    return (double *)calloc((size_t)n + 1, sizeof(double));
}

AIM_INTERNAL double *aim_cps_scratch_new(const aim_density_source *src) { return aim_cps_scratch(src); }

static int aim_cps_exact_flat_root(double rho, const double g[3], const double H[9])
{
    if (!(rho > 0.0) || g[0] != 0.0 || g[1] != 0.0 || g[2] != 0.0) return 0;
    for (int i = 0; i < 9; ++i) if (H[i] != 0.0) return 0;
    return 1;
}

static void aim_cps_newton(const aim_cps_job *jb, const double seed[3], double *scratch, aim_cps_hit *hit)
{
    const aim_density_source *src = jb->src;
    double x[3] = {seed[0], seed[1], seed[2]};
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, s[3];
    int n_small = 0;
    const int32_t max_it = (jb->newton_iters > 0) ? jb->newton_iters : AIM_CPS_NEWTON_ITS;
    const double step_tol = (jb->step_tol > 0.0) ? jb->step_tol : AIM_CPS_STEP_TOL;
    const double eig_tol = (jb->eigen_tol > 0.0) ? jb->eigen_tol : 1e-10;
    hit->state = AIM_CPS_UNCONVERGED;
    for (int32_t it = 0; it < max_it; ++it) {
        hit->code = aim_cps_jet(src, x, 2, scratch, &rho, g, H);
        if (hit->code != AIM_OK) { hit->state = AIM_CPS_FAILED; hit->from_source = 1; return; }
        if (it == 0 && !(rho >= jb->rho_floor)) { hit->state = AIM_CPS_SKIPPED; return; }
        if (!(rho >= 1e-2 * jb->rho_floor)) { hit->state = AIM_CPS_LEFT; return; }
        if (!aim_newton_step3_tol(H, g, eig_tol, s)) {
            if (aim_cps_exact_flat_root(rho, g, H)) {
                memcpy(hit->xyz, x, sizeof(x));
                hit->state = (rho >= jb->rho_floor) ? AIM_CPS_FLAT_ROOT : AIM_CPS_BELOW_FLOOR;
            } else {
                hit->state = AIM_CPS_LEFT;
            }
            return;
        }
        double len = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
        if (!isfinite(len)) return;
        if (len < step_tol) {
            for (int i = 0; i < 3; ++i) x[i] += s[i];
            if (++n_small < 2) continue;
            hit->code = aim_cps_jet(src, x, 0, scratch, &rho, NULL, NULL);
            if (hit->code != AIM_OK) { hit->state = AIM_CPS_FAILED; hit->from_source = 1; return; }
            for (int i = 0; i < 3; ++i) hit->xyz[i] = x[i];
            hit->state = (rho >= jb->rho_floor) ? AIM_CPS_CONVERGED : AIM_CPS_BELOW_FLOOR;
            return;
        }
        n_small = 0;
        /* trust radius: short next to a centre, where the density is sharply curved */
        double dn = 1e30;
        for (int32_t a = 0; a < src->n_centers; ++a) {
            const double *R = &src->center_xyz[3 * a];
            double d = sqrt((x[0] - R[0]) * (x[0] - R[0]) + (x[1] - R[1]) * (x[1] - R[1]) +
                            (x[2] - R[2]) * (x[2] - R[2]));
            if (d < dn) dn = d;
        }
        double trust = (dn < 0.025) ? fmax(1e-5, 0.12 * dn) : fmin(0.3, fmax(0.01, 0.4 * dn));
        double sc = (len > trust) ? trust / len : 1.0;
        for (int i = 0; i < 3; ++i) {
            x[i] += sc * s[i];
            if (x[i] < jb->lo[i] || x[i] > jb->hi[i]) { hit->state = AIM_CPS_LEFT; return; }
        }
    }
}

/* Each call of the worker has a scratch of its own, so its counter counts the calls of this worker's seeds and no others. The
 * calls of the main thread (the seeds from the graph of the points, the box faces) are counted by the main scratch of
 * aim_cps_search_ext, which no worker uses, and are added to the total once, when the search ends. */
static void aim_cps_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_cps_job *jb = (const aim_cps_job *)arg;
    double *scratch = aim_cps_scratch(jb->src);
    for (aim_int i = begin; i < end; ++i) {
        if (!scratch) { jb->hits[i].state = AIM_CPS_FAILED; jb->hits[i].code = AIM_ERR_NOMEM; continue; }
        const double before = scratch[AIM_CPS_NCALL(jb->src)];
        aim_cps_newton(jb, &jb->seeds[3 * i], scratch, &jb->hits[i]);
        jb->hits[i].n_eval = (int64_t)(scratch[AIM_CPS_NCALL(jb->src)] - before);
    }
    free(scratch);
}

/* Record of a point: signature from the Hessian, and a contraction test sampled at 27 points of a box with the given
 * halfwidth, or, if that is <= 0, min(1e-4 bohr, 0.01 sqrt(rho / |largest eigenvalue|)). The box is halved when the
 * contraction estimate fails, down to a coordinate-resolution floor. No threshold is absolute in the density: rank is
 * relative to the largest eigenvalue (CONVENTIONS.md Principle 6). */
static int32_t aim_cps_describe(const aim_density_source *src, const double x[3], double box_halfwidth,
                                  double eigen_tol, double *scratch, aim_cp *cp)
{
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, e[3], V[9];
    int32_t rc = aim_cps_jet(src, x, 2, scratch, &rho, g, H);
    if (rc != AIM_OK) return rc;
    aim_jacobi_sym(3, H, e, V);
    double big = fmax(fabs(e[0]), fmax(fabs(e[1]), fabs(e[2])));
    const double rel_eig = (eigen_tol > 0.0) ? eigen_tol : 1e-10;
    int32_t rank = 0, sig = 0;
    for (int k = 0; k < 3; ++k) {
        if (big > 0.0 && fabs(e[k]) > rel_eig * big) { ++rank; sig += (e[k] > 0.0) ? 1 : -1; }
    }
    int32_t type = AIM_CP_DEGENERATE;
    if (rank == 3) {
        type = (sig == -3) ? AIM_CP_ATTRACTOR : (sig == -1) ? AIM_CP_BOND : (sig == 1) ? AIM_CP_RING : AIM_CP_CAGE;
    }
    double k_rad = -1.0;
    int32_t passed = 0;
    if (rank == 3 && rho > 0.0) {
        const double requested_rad =
            (box_halfwidth > 0.0) ? box_halfwidth : fmin(1e-4, 0.01 * sqrt(rho / big));
        double coord_scale = 1.0;
        for (int i = 0; i < 3; ++i) coord_scale = fmax(coord_scale, fabs(x[i]));
        const double rad_floor = 32.0 * DBL_EPSILON * coord_scale;
        double rad = fmax(requested_rad, rad_floor);
        /* Every quantity is divided by big, the largest eigenvalue in magnitude: the inverse is then of a matrix whose
         * eigenvalues lie between 1e-10 and 1 in magnitude, whatever the scale of the density. At a density of 1e-290
         * the eigenvalues themselves are near the bottom of the double range and their reciprocals overflow. A bound
         * that is not finite fails the test; fmax would discard a NaN and let it pass. */
        double inv[9], y_inf = 0.0;
        int inverse_finite = 1;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                inv[3 * i + j] = V[3 * i] * V[3 * j] / (e[0] / big) + V[3 * i + 1] * V[3 * j + 1] / (e[1] / big) +
                                 V[3 * i + 2] * V[3 * j + 2] / (e[2] / big);
            }
            double yi = fabs(inv[3 * i] * (g[0] / big) + inv[3 * i + 1] * (g[1] / big) +
                             inv[3 * i + 2] * (g[2] / big));
            inverse_finite = inverse_finite && isfinite(yi);
            y_inf = fmax(y_inf, yi);
        }
        if (inverse_finite && isfinite(y_inf) && y_inf < rad) {
            for (;;) {
                double max_norm = 0.0;
                int finite = 1;
                for (int m = 0; m < 27; ++m) {
                    double pt[3] = {
                        x[0] + (m / 9 - 1) * rad,
                        x[1] + (m / 3 % 3 - 1) * rad,
                        x[2] + (m % 3 - 1) * rad};
                    double rc0 = 0.0, gc[3], Hc[9];
                    rc = aim_cps_jet(src, pt, 2, scratch, &rc0, gc, Hc);
                    if (rc != AIM_OK) return rc;
                    for (int r = 0; r < 3; ++r) {
                        double rsum = 0.0;
                        for (int c = 0; c < 3; ++c) {
                            double v = 0.0;
                            for (int q = 0; q < 3; ++q)
                                v += inv[3 * r + q] * ((Hc[3 * q + c] - H[3 * q + c]) / big);
                            rsum += fabs(v);
                        }
                        finite = finite && isfinite(rsum);
                        max_norm = fmax(max_norm, rsum);
                    }
                }
                double bound = y_inf + 1.25 * max_norm * rad;
                if (finite && isfinite(bound) && bound < rad && 1.25 * max_norm < 1.0) {
                    passed = 1;
                    k_rad = bound;
                    break;
                }
                if (rad <= rad_floor) break;
                rad = fmax(rad_floor, 0.5 * rad);
            }
        }
    }
    for (int i = 0; i < 3; ++i) { cp->xyz[i] = x[i]; cp->hess_eig[i] = e[i]; }
    cp->rho = rho;
    cp->grad_norm = sqrt(g[0] * g[0] + g[1] * g[1] + g[2] * g[2]);
    cp->laplacian = e[0] + e[1] + e[2];
    cp->krawczyk_radius = k_rad;
    cp->rank = rank;
    cp->signature = sig;
    cp->type = type;
    cp->local_test_passed = passed;
    return AIM_OK;
}

static int32_t aim_cps_source_failure(aim_cp_search_report *rep, int32_t code)
{
    rep->status_flags = AIM_CPS_SOURCE_FAILED;
    rep->source_status = code;
    return (code < 0) ? code : AIM_ERR_ARG;
}

/* Whether the critical-point search and the multipole approximate density work on orbit representatives of the certified group
 * (cp.seed_thinning, off by default). Off, the search starts every seed of the search without symmetry and the group plays no
 * part in it: B48, a maximum and its bond point in the tail of LiH (def2-TZVP) that 2 of the 7787 starts of the full set reach and
 * that no start of the thinned set reaches, was missed with the Poincare-Hopf sum still 1. */
AIM_INTERNAL int32_t aim_cps_seed_thinning(const aim_ctx *ctx)
{
    return (ctx && aim_ctx_param_i64_or(ctx, "cp.seed_thinning", 0) != 0) ? 1 : 0;
}

/* ---------------------------------------------------------------------------------------------------------------
 * The search on orbit representatives (CONVENTIONS.md Principle 1)
 *
 * A density with a certified group G has |G| equivalent copies of a critical point, and the search looks for one of each.
 * What it seeds is a set of places and the points between them; a seed that names a place (a nucleus, a point on a line
 * between two nuclei, a centroid, a point on the Hessian axes of a point found) is pushed once for every orbit of such
 * places, because the Newton iteration from the image of a seed ends at the image of what it reaches from the seed, and
 * a seed that fills space (the shells about the nuclei, the Halton points of the box) is thinned to the fundamental domain
 * of G, or of the stabilizer of the point that it surrounds, which keeps the density of the seeds per unit of volume
 * of the domain that the full set has. The axes of rotation that at least half of the operations fix pointwise are
 * searched in one dimension as well: the points on them have 1/|G| of the starts there, in a basin that the group
 * leaves invariant. The points the iterations reach are unfolded by G; one image of each orbit is
 * checked against the density (the Newton step there, the density and the eigenvalues of the Hessian, at the tolerances of
 * the state that certified G), and an orbit whose image fails is not unfolded: its images are searched as seeds.
 * ------------------------------------------------------------------------------------------------------------ */

/* points that match within a tolerance: a hash of cells that size, 27 of them looked at for a query */
typedef struct aim_cps_phash {
    double   cell, tol2;
    double  *xyz;   /* [3 cap] the stored points */
    int64_t *key;   /* [3 cap] their cells */
    int32_t *next;  /* [cap] the next point of the bucket */
    int32_t *head;  /* [nbuck] the first point of a bucket, -1 for none */
    uint8_t *tag;   /* [cap] a mark of the caller on each point, 0 when stored */
    int32_t  n, cap, nbuck;
} aim_cps_phash;

static uint64_t aim_cps_cell_hash(int64_t a, int64_t b, int64_t c)
{
    uint64_t x = (uint64_t)a * 0x9E3779B97F4A7C15ULL;
    x ^= (uint64_t)b * 0xC2B2AE3D27D4EB4FULL + 0x165667B19E3779F9ULL + (x << 6) + (x >> 2);
    x ^= (uint64_t)c * 0x27D4EB2F165667C5ULL + 0x9E3779B97F4A7C15ULL + (x << 6) + (x >> 2);
    x ^= x >> 31;
    return x;
}

/* the cell of a coordinate: its index, held to the range of an int64 (a point that far from the origin is a point that far) */
static int64_t aim_cps_cell_coord(double v, double cell)
{
    const double q = floor(v / cell);
    if (!(q > -9e18)) return -(int64_t)9000000000000000000LL;
    if (!(q < 9e18)) return (int64_t)9000000000000000000LL;
    return (int64_t)q;
}

static int32_t aim_cps_phash_init(aim_cps_phash *h, double tol)
{
    memset(h, 0, sizeof(*h));
    h->cell = (tol > 0.0) ? tol : 1e-6;
    h->tol2 = h->cell * h->cell;
    h->nbuck = 256;
    h->head = (int32_t *)malloc((size_t)h->nbuck * sizeof(int32_t));
    if (!h->head) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < h->nbuck; ++i) h->head[i] = -1;
    return AIM_OK;
}

static void aim_cps_phash_free(aim_cps_phash *h)
{
    free(h->xyz);
    free(h->key);
    free(h->next);
    free(h->head);
    free(h->tag);
    memset(h, 0, sizeof(*h));
}

/* the stored point within the tolerance of p (the one stored first), or -1 */
static int32_t aim_cps_phash_find(const aim_cps_phash *h, const double p[3])
{
    if (h->n == 0) return -1;
    int64_t c[3];
    for (int i = 0; i < 3; ++i) c[i] = aim_cps_cell_coord(p[i], h->cell);
    int32_t best = -1;
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                const uint64_t b = aim_cps_cell_hash(c[0] + dx, c[1] + dy, c[2] + dz) & (uint64_t)(h->nbuck - 1);
                for (int32_t j = h->head[b]; j >= 0; j = h->next[j]) {
                    const double *q = &h->xyz[3 * (size_t)j];
                    const double d2 = (q[0] - p[0]) * (q[0] - p[0]) + (q[1] - p[1]) * (q[1] - p[1]) +
                                      (q[2] - p[2]) * (q[2] - p[2]);
                    if (d2 <= h->tol2 && (best < 0 || j < best)) best = j;
                }
            }
        }
    }
    return best;
}

static int32_t aim_cps_phash_add(aim_cps_phash *h, const double p[3])
{
    if (h->n == h->cap) {
        const int32_t cap = h->cap ? 2 * h->cap : 64;
        double *x = (double *)realloc(h->xyz, 3 * (size_t)cap * sizeof(double));
        if (!x) return AIM_ERR_NOMEM;
        h->xyz = x;
        int64_t *k = (int64_t *)realloc(h->key, 3 * (size_t)cap * sizeof(int64_t));
        if (!k) return AIM_ERR_NOMEM;
        h->key = k;
        int32_t *nx = (int32_t *)realloc(h->next, (size_t)cap * sizeof(int32_t));
        if (!nx) return AIM_ERR_NOMEM;
        h->next = nx;
        uint8_t *tg = (uint8_t *)realloc(h->tag, (size_t)cap);
        if (!tg) return AIM_ERR_NOMEM;
        h->tag = tg;
        h->cap = cap;
    }
    if (h->n >= h->nbuck) { /* the buckets double with the points */
        const int32_t nb = 2 * h->nbuck;
        int32_t *head = (int32_t *)malloc((size_t)nb * sizeof(int32_t));
        if (!head) return AIM_ERR_NOMEM;
        for (int32_t i = 0; i < nb; ++i) head[i] = -1;
        for (int32_t j = 0; j < h->n; ++j) {
            const uint64_t b = aim_cps_cell_hash(h->key[3 * (size_t)j], h->key[3 * (size_t)j + 1],
                                                 h->key[3 * (size_t)j + 2]) & (uint64_t)(nb - 1);
            h->next[j] = head[b];
            head[b] = j;
        }
        free(h->head);
        h->head = head;
        h->nbuck = nb;
    }
    const int32_t j = h->n++;
    h->tag[j] = 0;
    for (int i = 0; i < 3; ++i) {
        h->xyz[3 * (size_t)j + i] = p[i];
        h->key[3 * (size_t)j + i] = aim_cps_cell_coord(p[i], h->cell);
    }
    const uint64_t b = aim_cps_cell_hash(h->key[3 * (size_t)j], h->key[3 * (size_t)j + 1], h->key[3 * (size_t)j + 2]) &
                       (uint64_t)(h->nbuck - 1);
    h->next[j] = h->head[b];
    h->head[b] = j;
    return AIM_OK;
}

/* the group of the search, restricted to the centers, with what the search needs of it */
typedef struct aim_cps_sym {
    aim_sym_group  grp;
    aim_sym_orbits orb;         /* the orbits of the centers under it */
    int32_t        active;      /* more than one operation: the search works on representatives */
    double         v0[3];       /* the direction that picks the fundamental domain: its points have the largest component along it */
    double         dom_margin;  /* bohr: a point this close to the boundary of the domain belongs to it */
    double         match_tol;   /* bohr: images of one point, and points of one orbit, coincide within this (the site tolerance) */
    double         pos_tol;     /* bohr: the longest Newton step at an image of a critical point that is still one */
    double         rel_tol;     /* the density and the Hessian at an image agree to this, relative */
} aim_cps_sym;

static void aim_cps_sym_free(aim_cps_sym *sx)
{
    aim_sym_orbits_free(&sx->orb);
    aim_sym_group_free(&sx->grp);
    memset(sx, 0, sizeof(*sx));
}

/* A direction that no operation fixes (not on an axis of rotation, not in a plane), so that the point of an orbit with the
 * largest component along it is unique: of a few, the one that the operations move furthest. */
static void aim_cps_sym_pick_direction(aim_cps_sym *sx)
{
    static const double cand[6][3] = {
        {0.4139, 0.7281, 0.5463}, {0.8132, -0.3517, 0.4620}, {-0.2764, 0.5921, 0.7573},
        {0.6015, 0.2288, -0.7652}, {-0.5348, -0.6694, 0.5167}, {0.1789, -0.9034, -0.3912}};
    double best = -1.0;
    for (int c = 0; c < 6; ++c) {
        const double n = sqrt(cand[c][0] * cand[c][0] + cand[c][1] * cand[c][1] + cand[c][2] * cand[c][2]);
        const double v[3] = {cand[c][0] / n, cand[c][1] / n, cand[c][2] / n};
        double least = 1e300;
        for (int32_t k = 1; k < sx->grp.n_ops; ++k) {
            double r[3];
            aim_sym_apply_vec(&sx->grp.ops[k], v, r);
            const double d = sqrt((r[0] - v[0]) * (r[0] - v[0]) + (r[1] - v[1]) * (r[1] - v[1]) + (r[2] - v[2]) * (r[2] - v[2]));
            if (d < least) least = d;
        }
        if (least > best) {
            best = least;
            memcpy(sx->v0, v, sizeof(v));
        }
    }
}

/* Takes the group (the caller's is left empty). The search uses symmetry when more than one operation is left. */
static int32_t aim_cps_sym_init(aim_cps_sym *sx, aim_sym_group *grp, const aim_density_source *src)
{
    memset(sx, 0, sizeof(*sx));
    sx->grp = *grp;
    memset(grp, 0, sizeof(*grp));
    if (sx->grp.n_ops <= 1 || sx->grp.n_ops > AIM_SYM_MAX_OPS || !sx->grp.ops) return AIM_OK;
    const double geom_tol = (sx->grp.geom_tol > 0.0) ? sx->grp.geom_tol : 1e-7;
    const double site_tol = (sx->grp.site_tol > 0.0) ? sx->grp.site_tol : 10.0 * geom_tol;
    sx->match_tol = site_tol;
    aim_cps_image_tolerances(&sx->grp, &sx->pos_tol, &sx->rel_tol);
    sx->dom_margin = 1e-9;
    aim_cps_sym_pick_direction(sx);
    const int32_t rc = aim_sym_build_orbits(&sx->grp, src->n_centers, src->center_xyz, 0.0, &sx->orb);
    if (rc != AIM_OK) {
        aim_cps_sym_free(sx);
        return rc;
    }
    sx->active = 1;
    return AIM_OK;
}

/* the image of p in the fundamental domain: the one with the largest component along v0 (the first of equals) */
static void aim_cps_sym_fold(const aim_cps_sym *sx, const double p[3], double out[3])
{
    const aim_sym_group *g = &sx->grp;
    double best[3] = {p[0], p[1], p[2]};
    double best_s = sx->v0[0] * (p[0] - g->com[0]) + sx->v0[1] * (p[1] - g->com[1]) + sx->v0[2] * (p[2] - g->com[2]);
    for (int32_t k = 1; k < g->n_ops; ++k) {
        double img[3];
        aim_sym_apply_point(&g->ops[k], g->com, p, img);
        const double s = sx->v0[0] * (img[0] - g->com[0]) + sx->v0[1] * (img[1] - g->com[1]) + sx->v0[2] * (img[2] - g->com[2]);
        if (s > best_s + sx->dom_margin) {
            best_s = s;
            memcpy(best, img, sizeof(best));
        }
    }
    memcpy(out, best, sizeof(best));
}

/* x is in the fundamental domain of the group about its center: no image has a larger component along v0 */
static int aim_cps_sym_in_domain(const aim_cps_sym *sx, const double x[3])
{
    const aim_sym_group *g = &sx->grp;
    const double s0 = sx->v0[0] * (x[0] - g->com[0]) + sx->v0[1] * (x[1] - g->com[1]) + sx->v0[2] * (x[2] - g->com[2]);
    for (int32_t k = 1; k < g->n_ops; ++k) {
        double img[3];
        aim_sym_apply_point(&g->ops[k], g->com, x, img);
        const double s = sx->v0[0] * (img[0] - g->com[0]) + sx->v0[1] * (img[1] - g->com[1]) + sx->v0[2] * (img[2] - g->com[2]);
        if (s > s0 + sx->dom_margin) return 0;
    }
    return 1;
}

/* the operations that fix the point c (the identity left out): its stabilizer. ops needs n_ops entries. */
static int32_t aim_cps_sym_stabilizer(const aim_cps_sym *sx, const double c[3], int32_t *ops)
{
    int32_t n = 0;
    for (int32_t k = 1; k < sx->grp.n_ops; ++k) {
        double img[3];
        aim_sym_apply_point(&sx->grp.ops[k], sx->grp.com, c, img);
        const double d = sqrt((img[0] - c[0]) * (img[0] - c[0]) + (img[1] - c[1]) * (img[1] - c[1]) + (img[2] - c[2]) * (img[2] - c[2]));
        if (d <= sx->match_tol) ops[n++] = k;
    }
    return n;
}

/* p is in the fundamental domain of the stabilizer ops of the point c, about c */
static int aim_cps_sym_in_wedge(const aim_cps_sym *sx, const int32_t *ops, int32_t n, const double c[3], const double p[3])
{
    const double d[3] = {p[0] - c[0], p[1] - c[1], p[2] - c[2]};
    const double s0 = sx->v0[0] * d[0] + sx->v0[1] * d[1] + sx->v0[2] * d[2];
    for (int32_t k = 0; k < n; ++k) {
        double r[3];
        aim_sym_apply_vec(&sx->grp.ops[ops[k]], d, r);
        if (sx->v0[0] * r[0] + sx->v0[1] * r[1] + sx->v0[2] * r[2] > s0 + sx->dom_margin) return 0;
    }
    return 1;
}

/* A seed that names a place is pushed once for each orbit of such places: if the image of p in the domain is that of a seed
 * already pushed, p is not pushed. */
static void aim_cps_sym_named(const aim_cps_sym *sx, aim_cps_phash *h, aim_cps_seeds *s, const double p[3])
{
    double f[3];
    aim_cps_sym_fold(sx, p, f);
    if (aim_cps_phash_find(h, f) >= 0) return;
    if (aim_cps_phash_add(h, f) != AIM_OK) {
        s->oom = 1;
        return;
    }
    aim_cps_push(s, p[0], p[1], p[2]);
}

/* the seeds from index `from` of s, each once for its orbit (the first of the orbit stays) */
static void aim_cps_sym_dedupe_seeds(const aim_cps_sym *sx, aim_cps_seeds *s, aim_int from)
{
    aim_cps_phash h;
    if (s->oom || from >= s->n) return;
    if (aim_cps_phash_init(&h, sx->match_tol) != AIM_OK) {
        s->oom = 1;
        return;
    }
    aim_int w = from;
    for (aim_int i = from; i < s->n; ++i) {
        double f[3];
        aim_cps_sym_fold(sx, &s->xyz[3 * i], f);
        if (aim_cps_phash_find(&h, f) >= 0) continue;
        if (aim_cps_phash_add(&h, f) != AIM_OK) {
            s->oom = 1;
            break;
        }
        if (w != i) memcpy(&s->xyz[3 * w], &s->xyz[3 * i], 3 * sizeof(double));
        ++w;
    }
    if (!s->oom) s->n = w;
    aim_cps_phash_free(&h);
}

/* Is img (the image of a critical point) a critical point of the density of the same kind? One call of the density. */
AIM_INTERNAL int32_t aim_cps_check_image(const aim_density_source *src, const double img[3], double rho_ref,
                                         const double eig_ref[3], int32_t rank_ref, double pos_tol, double rel_tol,
                                         double eigen_tol, double *scratch, int *ok)
{
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, e[3], V[9], s[3];
    *ok = 0;
    const int32_t rc = aim_cps_jet(src, img, 2, scratch, &rho, g, H);
    if (rc != AIM_OK) return rc;
    if (rank_ref < 3) return AIM_OK; /* no Newton step at a point without a Hessian: the images are searched */
    double big = 0.0;
    for (int k = 0; k < 3; ++k) big = fmax(big, fabs(eig_ref[k]));
    if (!(big > 0.0) || !isfinite(big)) return AIM_OK;
    aim_jacobi_sym(3, H, e, V);
    double er[3] = {eig_ref[0], eig_ref[1], eig_ref[2]};
    for (int a = 0; a < 3; ++a) { /* ascending, whatever order the solvers return */
        for (int b = a + 1; b < 3; ++b) {
            if (e[b] < e[a]) { const double t = e[a]; e[a] = e[b]; e[b] = t; }
            if (er[b] < er[a]) { const double t = er[a]; er[a] = er[b]; er[b] = t; }
        }
    }
    for (int k = 0; k < 3; ++k) {
        if (!(fabs(e[k] - er[k]) <= rel_tol * big)) return AIM_OK;
    }
    if (!(fabs(rho - rho_ref) <= rel_tol * fmax(fabs(rho_ref), fabs(rho)))) return AIM_OK;
    if (!aim_newton_step3_tol(H, g, eigen_tol, s)) return AIM_OK;
    const double len = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
    if (!(len <= pos_tol)) return AIM_OK;
    *ok = 1;
    return AIM_OK;
}

/* The tolerances at which an image of a critical point is checked: the Newton step there (the site tolerance of the group) and
 * the relative agreement of the density and the Hessian (a million-th, or ten times the tolerance of the state). */
AIM_INTERNAL void aim_cps_image_tolerances(const aim_sym_group *grp, double *pos_tol, double *rel_tol)
{
    const double geom_tol = (grp && grp->geom_tol > 0.0) ? grp->geom_tol : 1e-7;
    const double site_tol = (grp && grp->site_tol > 0.0) ? grp->site_tol : 10.0 * geom_tol;
    const double state_tol = (grp && grp->state_tol > 0.0) ? grp->state_tol : 1e-8;
    *pos_tol = site_tol;
    *rel_tol = fmax(1e-6, 10.0 * state_tol);
}

/* A critical point at rep_xyz (found on the density) and a point img that the group takes it to: two calls of the density,
 * added to *n_calls, one at each; *ok = 1 when img is a critical point of the same kind (aim_cps_check_image), 0 when it is
 * not or the point has no Hessian of rank 3. A status other than AIM_OK is the callback's, except an AIM_ERR_NOMEM with
 * *from_source = 0 (the scratch of the callback could not be allocated: no call was made). */
AIM_INTERNAL int32_t aim_cps_verify_image_of(const aim_density_source *src, const double rep_xyz[3], const double img[3],
                                             double pos_tol, double rel_tol, double eigen_tol, int64_t *n_calls, int *ok,
                                             int *from_source)
{
    double rho = 0.0, g[3], H[9], e[3], V[9];
    *ok = 0;
    *from_source = 0;
    double *scratch = aim_cps_scratch(src);
    if (!scratch) return AIM_ERR_NOMEM;
    *from_source = 1;
    int32_t rc = aim_cps_jet(src, rep_xyz, 2, scratch, &rho, g, H);
    if (rc == AIM_OK) {
        aim_jacobi_sym(3, H, e, V);
        const double big = fmax(fabs(e[0]), fmax(fabs(e[1]), fabs(e[2])));
        const double rel_eig = (eigen_tol > 0.0) ? eigen_tol : 1e-10;
        int32_t rank = 0;
        for (int k = 0; k < 3; ++k) rank += (big > 0.0 && fabs(e[k]) > rel_eig * big) ? 1 : 0;
        rc = aim_cps_check_image(src, img, rho, e, rank, pos_tol, rel_tol, rel_eig, scratch, ok);
    }
    if (n_calls) *n_calls += (int64_t)scratch[AIM_CPS_NCALL(src)];
    free(scratch);
    return rc;
}

/* Unfold the points of list from start_idx (all of them representatives) by the group: for each, the images that are inside
 * the box and not yet in the list are checked at one of them (aim_cps_check_image); if it passes they are appended after the
 * list (rep and op saying whose images they are), and if it fails they are appended to explicit as seeds and the orbit is
 * counted in ext->n_orbits_explicit. A point within the merge distance of an image on its own symmetry element is moved
 * onto the element. A callback that fails at the check is the failure of the source, as it is anywhere else in the search
 * (rep says so, and the status is the callback's). */
static int32_t aim_cps_unfold_sym(const aim_cps_job *jb, const aim_cps_sym *sx, aim_cps_phash *oh, double *scratch,
                                  int32_t start_idx, aim_cps_list *list, aim_cps_seeds *explicit_seeds, aim_cp_search_report *rep,
                                  aim_cps_ext *ext)
{
    const aim_sym_group *grp = &sx->grp;
    if (!sx->active || !list || start_idx >= list->n) return AIM_OK;
    const double merge_d = (jb->merge_dist > 0.0) ? jb->merge_dist : AIM_CPS_MERGE_DIST;
    const double merge_d2 = merge_d * merge_d;
    /* The image of a point is a point of the same kind within the site tolerance of the state: a density that is
     * symmetric to 1e-3 puts the image of a maximum 1e-4 bohr from the maximum that the search found there, and that
     * is one maximum. A point of another kind that close is another point. */
    const double site_d = (grp->site_tol > merge_d) ? grp->site_tol : merge_d;
    const double site_d2 = site_d * site_d;
    const int32_t orig_end = list->n;
    for (int32_t j = start_idx; j < orig_end; ++j) {
        double snapped[3];
        aim_sym_project_point_to_group(grp, list->cp[j].xyz, snapped);
        const double ds2 = (snapped[0] - list->cp[j].xyz[0]) * (snapped[0] - list->cp[j].xyz[0]) +
                           (snapped[1] - list->cp[j].xyz[1]) * (snapped[1] - list->cp[j].xyz[1]) +
                           (snapped[2] - list->cp[j].xyz[2]) * (snapped[2] - list->cp[j].xyz[2]);
        if (ds2 <= merge_d2) memcpy(list->cp[j].xyz, snapped, sizeof(snapped));
    }
    int32_t cand_op[AIM_SYM_MAX_OPS];
    double cand_xyz[AIM_SYM_MAX_OPS][3];
    for (int32_t j = start_idx; j < orig_end; ++j) {
        if (list->rep[j] != j) continue;
        const aim_cp base_cp = list->cp[j];
        int32_t nc = 0;
        for (int32_t g = 1; g < grp->n_ops; ++g) {
            double img[3];
            aim_sym_apply_point(&grp->ops[g], grp->com, base_cp.xyz, img);
            if (img[0] < jb->lo[0] || img[0] > jb->hi[0] || img[1] < jb->lo[1] || img[1] > jb->hi[1] ||
                img[2] < jb->lo[2] || img[2] > jb->hi[2]) continue;
            int dup = 0;
            for (int32_t q = 0; q < list->n && !dup; ++q) {
                const double dx = img[0] - list->cp[q].xyz[0];
                const double dy = img[1] - list->cp[q].xyz[1];
                const double dz = img[2] - list->cp[q].xyz[2];
                const double d2 = dx * dx + dy * dy + dz * dz;
                dup = (d2 < merge_d2 ||
                       (d2 < site_d2 && list->cp[q].rank == base_cp.rank && list->cp[q].signature == base_cp.signature));
            }
            for (int32_t q = 0; q < nc && !dup; ++q) { /* two operations that agree on the point (its stabilizer) give one image */
                const double dx = img[0] - cand_xyz[q][0];
                const double dy = img[1] - cand_xyz[q][1];
                const double dz = img[2] - cand_xyz[q][2];
                dup = (dx * dx + dy * dy + dz * dz < site_d2);
            }
            if (dup) continue;
            cand_op[nc] = g;
            memcpy(cand_xyz[nc], img, sizeof(img));
            ++nc;
        }
        if (nc == 0) continue;
        /* one image of the orbit, against the density */
        int ok = 0;
        const double before = scratch[AIM_CPS_NCALL(jb->src)];
        int32_t rc = aim_cps_check_image(jb->src, cand_xyz[0], base_cp.rho, base_cp.hess_eig, base_cp.rank, sx->pos_tol,
                                         sx->rel_tol, jb->eigen_tol > 0.0 ? jb->eigen_tol : 1e-10, scratch, &ok);
        if (ext) ext->n_eval_verify += (int64_t)(scratch[AIM_CPS_NCALL(jb->src)] - before);
        if (rc != AIM_OK) return aim_cps_source_failure(rep, rc);
        if (!ok) {
            for (int32_t q = 0; q < nc; ++q) aim_cps_push(explicit_seeds, cand_xyz[q][0], cand_xyz[q][1], cand_xyz[q][2]);
            if (explicit_seeds->oom) return AIM_ERR_NOMEM;
            if (oh) { /* the group does not explain this orbit: points found near its images are points of their own */
                double f[3];
                aim_cps_sym_fold(sx, base_cp.xyz, f);
                const int32_t known = aim_cps_phash_find(oh, f);
                if (known >= 0) oh->tag[known] = 1;
            }
            if (ext) ++ext->n_orbits_explicit;
            continue;
        }
        for (int32_t q = 0; q < nc; ++q) {
            aim_cp *slot = NULL;
            rc = aim_cps_list_slot(list, j, cand_op[q], &slot);
            if (rc != AIM_OK) return rc;
            *slot = base_cp;
            memcpy(slot->xyz, cand_xyz[q], sizeof(cand_xyz[q]));
        }
        if (ext) ++ext->n_orbits_unfolded;
    }
    return AIM_OK;
}

/* Largest density on a mesh over the six faces of the box. The main thread walks the mesh in a fixed order, one point after
 * another, so the count of the points that the screen refused needs no reduction. */
static int32_t aim_cps_box_faces(const aim_density_source *src, const double lo[3], const double hi[3],
                                   double *scratch, double *rho_max, aim_cps_ext *ext)
{
    enum { N = 41 };
    *rho_max = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        int u = (axis + 1) % 3, v = (axis + 2) % 3;
        for (int side = 0; side < 2; ++side) {
            for (int i = 0; i < N * N; ++i) {
                double x[3], rho = 0.0;
                x[axis] = side ? hi[axis] : lo[axis];
                x[u] = lo[u] + (hi[u] - lo[u]) * (i / N) / (N - 1);
                x[v] = lo[v] + (hi[v] - lo[v]) * (i % N) / (N - 1);
                if (ext && ext->screen_face && !ext->screen_face(ext->screen_user, x)) {
                    ++ext->n_face_refused;
                    continue;
                }
                int32_t rc = aim_cps_jet(src, x, 0, scratch, &rho, NULL, NULL);
                if (rc != AIM_OK) return rc;
                *rho_max = fmax(*rho_max, rho);
            }
        }
    }
    return AIM_OK;
}

/* aim_cps_box_faces for a group of more than one operation: the same mesh, of which each orbit is evaluated once. A point of
 * the mesh whose image under an operation is a point of the mesh with a lower index (within the site tolerance) is left
 * out, since its density is that of the image; the box that the group does not map onto itself leaves most of the mesh in
 * orbits of one point. */
static int32_t aim_cps_box_faces_sym(const aim_density_source *src, const aim_cps_sym *sx, const double lo[3],
                                     const double hi[3], double *scratch, double *rho_max, aim_cps_ext *ext)
{
    enum { N = 41 };
    const int32_t M = 6 * N * N;
    *rho_max = 0.0;
    double *pts = (double *)malloc(3 * (size_t)M * sizeof(double));
    aim_cps_phash H;
    if (!pts) return AIM_ERR_NOMEM;
    if (aim_cps_phash_init(&H, sx->match_tol) != AIM_OK) {
        free(pts);
        return AIM_ERR_NOMEM;
    }
    int32_t k = 0, rc = AIM_OK;
    for (int axis = 0; axis < 3; ++axis) {
        const int u = (axis + 1) % 3, v = (axis + 2) % 3;
        for (int side = 0; side < 2; ++side) {
            for (int i = 0; i < N * N; ++i, ++k) {
                double *x = &pts[3 * (size_t)k];
                x[axis] = side ? hi[axis] : lo[axis];
                x[u] = lo[u] + (hi[u] - lo[u]) * (i / N) / (N - 1);
                x[v] = lo[v] + (hi[v] - lo[v]) * (i % N) / (N - 1);
                if (aim_cps_phash_add(&H, x) != AIM_OK) rc = AIM_ERR_NOMEM;
            }
        }
    }
    for (k = 0; k < M && rc == AIM_OK; ++k) {
        const double *x = &pts[3 * (size_t)k];
        /* a point on an edge of the box is a point of two faces, of three at a corner: it is evaluated once */
        const int32_t first = aim_cps_phash_find(&H, x);
        int dominated = (first >= 0 && first < k);
        for (int32_t g = 1; g < sx->grp.n_ops && !dominated; ++g) {
            double img[3];
            aim_sym_apply_point(&sx->grp.ops[g], sx->grp.com, x, img);
            const int32_t j = aim_cps_phash_find(&H, img);
            dominated = (j >= 0 && j < k);
        }
        if (dominated) continue;
        if (ext && ext->screen_face && !ext->screen_face(ext->screen_user, x)) {
            ++ext->n_face_refused;
            continue;
        }
        double rho = 0.0;
        rc = aim_cps_jet(src, x, 0, scratch, &rho, NULL, NULL);
        if (rc == AIM_OK) *rho_max = fmax(*rho_max, rho);
    }
    aim_cps_phash_free(&H);
    free(pts);
    return rc;
}

static void aim_cps_admit_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    (void)tid;
    const aim_cps_job *jb = (const aim_cps_job *)arg;
    for (aim_int i = begin; i < end; ++i) {
        jb->admitted[i] = (char)(i < jb->n_exempt || jb->ext->admit(jb->ext->admit_user, &jb->seeds[3 * i]) != 0);
    }
}

/* Refine every seed and append the new points in seed order. With the orbits of a group (sx, and oh, the hash of one point of
 * each orbit found so far, in the fundamental domain) a point that is the image of one already in the list or found by an
 * earlier seed of this run is not appended: its orbit has a representative, and the images are made by the unfolding. An
 * orbit that failed its check (tagged in oh) is not held to this. */
static int32_t aim_cps_run(aim_ctx *ctx, aim_cps_job *jb, const aim_cps_seeds *s, aim_cps_list *list,
                             double *scratch, aim_cp_search_report *rep, const aim_cps_sym *sx, aim_cps_phash *oh)
{
    if (s->oom) return AIM_ERR_NOMEM;
    if (s->n == 0) return AIM_OK;
    const double *seeds = s->xyz;
    aim_int n = s->n;
    double *filtered = NULL;
    if (jb->ext && jb->ext->admit) {
        /* the seeds that the caller refuses never start; the others keep their order */
        char *ok = (char *)malloc((size_t)n);
        filtered = (double *)malloc((size_t)(3 * n) * sizeof(double));
        if (!ok || !filtered) {
            free(ok);
            free(filtered);
            return AIM_ERR_NOMEM;
        }
        memset(ok, 1, (size_t)n); /* a slot that no worker wrote stays admitted: the filter may make the search cheaper, never lose a seed */
        jb->seeds = s->xyz;
        jb->admitted = ok;
        aim_parallel_for(ctx, n, aim_cps_admit_worker, jb);
        aim_int m = 0;
        for (aim_int i = 0; i < n; ++i) {
            if (!ok[i]) {
                ++jb->ext->n_seed_refused;
                continue;
            }
            memcpy(&filtered[3 * m], &s->xyz[3 * i], 3 * sizeof(double));
            ++m;
        }
        free(ok);
        jb->admitted = NULL;
        seeds = filtered;
        n = m;
        if (n == 0) {
            free(filtered);
            return AIM_OK;
        }
    }
    aim_cps_hit *hits = (aim_cps_hit *)calloc((size_t)n, sizeof(aim_cps_hit));
    if (!hits) {
        free(filtered);
        return AIM_ERR_NOMEM;
    }
    jb->seeds = seeds;
    jb->hits = hits;
    if (jb->ext) jb->ext->n_seeds_started += (int64_t)n;
    aim_parallel_for(ctx, n, aim_cps_worker, jb);
    /* every worker has finished, so every call that was made is counted, whether or not a record before it failed */
    if (jb->ext) {
        for (aim_int i = 0; i < n; ++i) {
            jb->ext->n_eval += hits[i].n_eval;
            jb->ext->n_eval_seeds += hits[i].n_eval;
        }
    }
    int32_t rc = AIM_OK;
    for (aim_int i = 0; i < n && rc == AIM_OK; ++i) {
        const aim_cps_hit *h = &hits[i];
        if (h->state == AIM_CPS_FAILED) {
            rc = h->code;
            if (rc != AIM_ERR_NOMEM || h->from_source) rc = aim_cps_source_failure(rep, rc);
            break;
        }
        if (h->state == AIM_CPS_SKIPPED) continue;
        ++rep->n_seeds;
        if (h->state == AIM_CPS_UNCONVERGED) ++rep->n_unconverged;
        if (h->state == AIM_CPS_LEFT) ++rep->n_left_region;
        if (h->state == AIM_CPS_BELOW_FLOOR) ++rep->n_below_floor;
        if (h->state != AIM_CPS_CONVERGED && h->state != AIM_CPS_FLAT_ROOT) continue;
        int32_t dup = -1;
        const double merge_d = (jb->merge_dist > 0.0) ? jb->merge_dist : AIM_CPS_MERGE_DIST;
        for (int32_t j = 0; j < list->n; ++j) {
            double dx = h->xyz[0] - list->cp[j].xyz[0], dy = h->xyz[1] - list->cp[j].xyz[1];
            double dz = h->xyz[2] - list->cp[j].xyz[2];
            if (dx * dx + dy * dy + dz * dz < merge_d * merge_d) { dup = j; break; }
        }
        if (dup >= 0) {
            /* Prefer an exact flat root to an unresolved iterate in the same merge neighbourhood. */
            if (h->state == AIM_CPS_FLAT_ROOT && !list->cp[dup].local_test_passed && list->cp[dup].rank > 0) {
                rc = aim_cps_describe(jb->src, h->xyz, jb->krawczyk_hw, jb->eigen_tol, scratch, &list->cp[dup]);
                if (rc != AIM_OK) rc = aim_cps_source_failure(rep, rc);
            }
            continue;
        }
        if (sx && oh && sx->active) {
            double f[3];
            aim_cps_sym_fold(sx, h->xyz, f);
            const int32_t known = aim_cps_phash_find(oh, f);
            if (known >= 0 && !oh->tag[known]) continue;
            if (known < 0 && aim_cps_phash_add(oh, f) != AIM_OK) { rc = AIM_ERR_NOMEM; break; }
        }
        aim_cp *slot = NULL;
        rc = aim_cps_list_slot(list, -1, 0, &slot);
        if (rc != AIM_OK) break;
        rc = aim_cps_describe(jb->src, h->xyz, jb->krawczyk_hw, jb->eigen_tol, scratch, slot);
        if (rc != AIM_OK) rc = aim_cps_source_failure(rep, rc);
    }
    free(hits);
    free(filtered);
    return rc;
}

static void aim_cps_centroid(const aim_density_source *src, double c[3])
{
    memset(c, 0, 3 * sizeof(double));
    for (int32_t a = 0; a < src->n_centers; ++a) {
        for (int i = 0; i < 3; ++i) c[i] += src->center_xyz[3 * a + i] / (double)src->n_centers;
    }
}

/* Seeds from the geometry: nuclei, density maxima near them, points on pair lines, centroids of near triples and
 * quadruples (rings and cages lie near them), and shells about every nucleus that reach into the density tail */
static void aim_cps_geometry_seeds(const aim_density_source *src, aim_cps_seeds *s)
{
    int32_t nat = src->n_centers;
    const double *R = src->center_xyz;
    for (int32_t a = 0; a < nat; ++a) aim_cps_push(s, R[3 * a], R[3 * a + 1], R[3 * a + 2]);

    for (int32_t k = 0; k < src->n_extra_seeds; ++k) {
        const double *p = &src->extra_seed_xyz[3 * k];
        aim_cps_push(s, p[0], p[1], p[2]);
    }

    static const double fracs[13] = {
        0.05, 0.10, 0.15, 0.20, 0.25, 0.38, 0.50, 0.62, 0.75, 0.80, 0.85, 0.90, 0.95
    };
    for (int32_t a = 0; a < nat; ++a) {
        int32_t nb[AIM_CPS_NEIGHBOURS];
        double  nd[AIM_CPS_NEIGHBOURS];
        int32_t nn = 0;
        for (int32_t b = a + 1; b < nat; ++b) {
            double dx = R[3 * b] - R[3 * a], dy = R[3 * b + 1] - R[3 * a + 1], dz = R[3 * b + 2] - R[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d > AIM_CPS_PAIR_CUT) continue;
            for (int f = 0; f < 13; ++f) {
                aim_cps_push(s, R[3 * a] + fracs[f] * dx, R[3 * a + 1] + fracs[f] * dy, R[3 * a + 2] + fracs[f] * dz);
            }
            if (d > AIM_CPS_CLUSTER_CUT) continue;
            /* keep the nearest higher-numbered neighbours, sorted by distance */
            int32_t k = (nn < AIM_CPS_NEIGHBOURS) ? nn : AIM_CPS_NEIGHBOURS - 1;
            if (nn == AIM_CPS_NEIGHBOURS && d >= nd[k]) continue;
            while (k > 0 && nd[k - 1] > d) { nd[k] = nd[k - 1]; nb[k] = nb[k - 1]; --k; }
            nd[k] = d;
            nb[k] = b;
            if (nn < AIM_CPS_NEIGHBOURS) ++nn;
        }
        for (int32_t i = 0; i < nn; ++i) {
            for (int32_t j = i + 1; j < nn; ++j) {
                double t[3];
                for (int c = 0; c < 3; ++c) t[c] = R[3 * a + c] + R[3 * nb[i] + c] + R[3 * nb[j] + c];
                aim_cps_push(s, t[0] / 3.0, t[1] / 3.0, t[2] / 3.0);
                for (int32_t k = j + 1; k < nn; ++k) {
                    aim_cps_push(s, 0.25 * (t[0] + R[3 * nb[k]]), 0.25 * (t[1] + R[3 * nb[k] + 1]),
                                   0.25 * (t[2] + R[3 * nb[k] + 2]));
                }
            }
        }
    }

    double c[3];
    aim_cps_centroid(src, c);
    aim_cps_push(s, c[0], c[1], c[2]);

    static const double radii[9] = {0.15, 0.5, 1.2, 2.2, 3.5, 5.0, 6.5, 8.0, 10.0};
    for (int32_t a = 0; a < nat; ++a) {
        for (int d = 0; d < AIM_CPS_NSHELL_DIR; ++d) {
            /* Fibonacci directions */
            double uz = 1.0 - (2.0 * d + 1.0) / AIM_CPS_NSHELL_DIR;
            double ur = sqrt(1.0 - uz * uz), ph = 2.399963229728653 * d;
            for (int k = 0; k < 9; ++k) {
                aim_cps_push(s, R[3 * a] + radii[k] * ur * cos(ph), R[3 * a + 1] + radii[k] * ur * sin(ph),
                               R[3 * a + 2] + radii[k] * uz);
            }
        }
    }
}

/* The seeds of aim_cps_geometry_seeds for a group of more than one operation: the same places, each once for its orbit
 * (the nuclei, the caller's extra seeds, the pair lines of the unique pairs, the centroids of triples and quadruples, the
 * centroid of the nuclei), and the shells about one nucleus of each orbit in the fundamental domain of that nucleus's
 * stabilizer. *n_named receives the number of seeds that name places before any pair line: the nuclei and the extra seeds,
 * which the admit function is not asked about. */
static void aim_cps_geometry_seeds_sym(const aim_density_source *src, const aim_cps_sym *sx, aim_cps_seeds *s,
                                       aim_int *n_named)
{
    const int32_t nat = src->n_centers;
    const double *R = src->center_xyz;
    aim_cps_phash H;
    aim_sym_pair_orbits po;
    int have_po = 0;
    memset(&po, 0, sizeof(po));
    if (aim_cps_phash_init(&H, sx->match_tol) != AIM_OK) {
        s->oom = 1;
        return;
    }
    for (int32_t a = 0; a < nat; ++a) aim_cps_sym_named(sx, &H, s, &R[3 * a]);
    for (int32_t k = 0; k < src->n_extra_seeds; ++k) aim_cps_sym_named(sx, &H, s, &src->extra_seed_xyz[3 * k]);
    *n_named = s->n;

    /* the pair lines of one pair of each orbit: with the group on the nuclei, only the unique pairs */
    if (nat <= 1024 && sx->grp.n_atoms == nat) have_po = (aim_sym_build_pair_orbits(&sx->grp, nat, &po) == AIM_OK);
    static const double fracs[13] = {
        0.05, 0.10, 0.15, 0.20, 0.25, 0.38, 0.50, 0.62, 0.75, 0.80, 0.85, 0.90, 0.95
    };
    for (int32_t a = 0; a < nat; ++a) {
        int32_t nb[AIM_CPS_NEIGHBOURS];
        double  nd[AIM_CPS_NEIGHBOURS];
        int32_t nn = 0;
        for (int32_t b = a + 1; b < nat; ++b) {
            double dx = R[3 * b] - R[3 * a], dy = R[3 * b + 1] - R[3 * a + 1], dz = R[3 * b + 2] - R[3 * a + 2];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d > AIM_CPS_PAIR_CUT) continue;
            if (!have_po || (po.pair_rep_a[(size_t)a * (size_t)nat + (size_t)b] == a &&
                             po.pair_rep_b[(size_t)a * (size_t)nat + (size_t)b] == b)) {
                for (int f = 0; f < 13; ++f) {
                    const double p[3] = {R[3 * a] + fracs[f] * dx, R[3 * a + 1] + fracs[f] * dy, R[3 * a + 2] + fracs[f] * dz};
                    aim_cps_sym_named(sx, &H, s, p);
                }
            }
            if (d > AIM_CPS_CLUSTER_CUT) continue;
            /* keep the nearest higher-numbered neighbours, sorted by distance */
            int32_t k = (nn < AIM_CPS_NEIGHBOURS) ? nn : AIM_CPS_NEIGHBOURS - 1;
            if (nn == AIM_CPS_NEIGHBOURS && d >= nd[k]) continue;
            while (k > 0 && nd[k - 1] > d) { nd[k] = nd[k - 1]; nb[k] = nb[k - 1]; --k; }
            nd[k] = d;
            nb[k] = b;
            if (nn < AIM_CPS_NEIGHBOURS) ++nn;
        }
        for (int32_t i = 0; i < nn; ++i) {
            for (int32_t j = i + 1; j < nn; ++j) {
                double t[3];
                for (int c = 0; c < 3; ++c) t[c] = R[3 * a + c] + R[3 * nb[i] + c] + R[3 * nb[j] + c];
                const double tri[3] = {t[0] / 3.0, t[1] / 3.0, t[2] / 3.0};
                aim_cps_sym_named(sx, &H, s, tri);
                for (int32_t k = j + 1; k < nn; ++k) {
                    const double quad[3] = {0.25 * (t[0] + R[3 * nb[k]]), 0.25 * (t[1] + R[3 * nb[k] + 1]),
                                            0.25 * (t[2] + R[3 * nb[k] + 2])};
                    aim_cps_sym_named(sx, &H, s, quad);
                }
            }
        }
    }
    aim_sym_pair_orbits_free(&po);

    double c[3];
    aim_cps_centroid(src, c);
    aim_cps_sym_named(sx, &H, s, c);
    aim_cps_phash_free(&H);

    /* the shells: one nucleus of each orbit, in the fundamental domain of its stabilizer, so that the density of the
     * seeds about it is that of the full set about any nucleus of the orbit */
    static const double radii[9] = {0.15, 0.5, 1.2, 2.2, 3.5, 5.0, 6.5, 8.0, 10.0};
    int32_t stab[AIM_SYM_MAX_OPS];
    for (int32_t a = 0; a < nat; ++a) {
        if (sx->orb.site_rep[a] != a) continue;
        const int32_t ns = aim_cps_sym_stabilizer(sx, &R[3 * a], stab);
        for (int d = 0; d < AIM_CPS_NSHELL_DIR; ++d) {
            /* Fibonacci directions */
            double uz = 1.0 - (2.0 * d + 1.0) / AIM_CPS_NSHELL_DIR;
            double ur = sqrt(1.0 - uz * uz), ph = 2.399963229728653 * d;
            for (int k = 0; k < 9; ++k) {
                const double p[3] = {R[3 * a] + radii[k] * ur * cos(ph), R[3 * a + 1] + radii[k] * ur * sin(ph),
                                     R[3 * a + 2] + radii[k] * uz};
                if (ns == 0 || aim_cps_sym_in_wedge(sx, stab, ns, &R[3 * a], p)) aim_cps_push(s, p[0], p[1], p[2]);
            }
        }
    }
}

/* ---------------------------------------------------------------------------------------------------------------
 * The axes of rotation
 *
 * A critical point that every operation of a subgroup H fixes lies in the fixed subspace of H, and the seeds that fill space
 * give it only 1/|G| of the starts that the full set gives: the basin of such a point is invariant under H, and the
 * fundamental domain of G holds 1/|G| of it. Where the subspace is a line, the axis of a rotation (with the mirror planes that
 * contain it), the points on it are looked for there, in one dimension: the component of the gradient along the axis is
 * evaluated on a grid of AIM_CPS_AXIS_STEP bohr over the part of the line that is in the box, and a Newton iteration starts at
 * every interval in which it changes sign. The axes are those that at least half of the operations fix pointwise (the axis of
 * a linear molecule, the principal axis of C_nv, D_nh and D_nd, each axis of D_2h), one for each class under the group: a point
 * on one has an orbit of one or two points, so that its basin is sampled by 1/|G| or 2/|G| of the seeds of the full set.
 * ------------------------------------------------------------------------------------------------------------ */

/* an axis that the search scans: a unit vector (a line through the center of the group), and whether an operation reverses it
 * (then the density is the same at t and -t from the center, and half of the line is scanned) */
typedef struct aim_cps_axis {
    double  a[3];
    int32_t flip;
} aim_cps_axis;

/* The axes that the search scans: one for each class of the axes of rotation that at least half of the operations fix pointwise
 * (the identity, the rotations about the axis and the mirrors that contain it): the axis of a linear molecule, the principal
 * axis of C_nv, D_nh and D_nd, each axis of D_2h. A point on such an axis has an orbit of one or two points. Returns how
 * many, at most cap. */
static int32_t aim_cps_sym_axes(const aim_cps_sym *sx, aim_cps_axis *axes, int32_t cap)
{
    const aim_sym_group *g = &sx->grp;
    enum { MAXAX = 64 };
    double a[MAXAX][3];
    int32_t nfix[MAXAX], cls[MAXAX], n = 0;
    for (int32_t k = 1; k < g->n_ops && n < MAXAX; ++k) {
        const double *R = g->ops[k].R;
        if (!(g->ops[k].det > 0.0) || R[0] + R[4] + R[8] > 3.0 - 1e-6) continue; /* a rotation that is not the identity */
        double v[3] = {R[7] - R[5], R[2] - R[6], R[3] - R[1]};
        double nv = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        if (nv <= 1e-6) { /* a half turn: R = 2 v v^T - I, v v^T = (R + I) / 2 */
            int c = 0;
            for (int i = 1; i < 3; ++i) if (R[4 * i] > R[4 * c]) c = i;
            const double d = 0.5 * (R[4 * c] + 1.0);
            if (!(d > 0.25)) continue;
            for (int j = 0; j < 3; ++j) v[j] = 0.5 * (R[3 * c + j] + (j == c ? 1.0 : 0.0));
            nv = sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        }
        if (!(nv > 0.0)) continue;
        for (int i = 0; i < 3; ++i) v[i] /= nv;
        for (int i = 0; i < 3; ++i) { /* the line has no sign: the first component that is not zero is positive */
            if (fabs(v[i]) <= 1e-6) continue;
            if (v[i] < 0.0) { v[0] = -v[0]; v[1] = -v[1]; v[2] = -v[2]; }
            break;
        }
        int dup = 0;
        for (int32_t m = 0; m < n && !dup; ++m) dup = (fabs(v[0] * a[m][0] + v[1] * a[m][1] + v[2] * a[m][2]) > 1.0 - 1e-7);
        if (!dup) memcpy(a[n++], v, sizeof(v));
    }
    int32_t flips[MAXAX];
    for (int32_t m = 0; m < n; ++m) {
        nfix[m] = 0;
        flips[m] = 0;
        cls[m] = m;
        for (int32_t k = 0; k < g->n_ops; ++k) {
            double r[3];
            aim_sym_apply_vec(&g->ops[k], a[m], r);
            if (fabs(r[0] - a[m][0]) + fabs(r[1] - a[m][1]) + fabs(r[2] - a[m][2]) <= 1e-4) ++nfix[m];
            if (fabs(r[0] + a[m][0]) + fabs(r[1] + a[m][1]) + fabs(r[2] + a[m][2]) <= 1e-4) flips[m] = 1;
        }
    }
    for (int32_t m = 0; m < n; ++m) { /* the classes: a line is the image of another under an operation */
        if (cls[m] != m) continue;
        for (int32_t k = 0; k < g->n_ops; ++k) {
            double r[3];
            aim_sym_apply_vec(&g->ops[k], a[m], r);
            for (int32_t q = m + 1; q < n; ++q) {
                if (cls[q] == q && fabs(r[0] * a[q][0] + r[1] * a[q][1] + r[2] * a[q][2]) > 1.0 - 1e-7) cls[q] = m;
            }
        }
    }
    int32_t out = 0;
    for (int32_t m = 0; m < n && out < cap; ++m) {
        if (cls[m] != m || 2 * nfix[m] < g->n_ops) continue;
        memcpy(axes[out].a, a[m], 3 * sizeof(double));
        axes[out].flip = flips[m];
        ++out;
    }
    return out;
}

/* The seeds on the axes: a seed where the component of the gradient along an axis changes sign between two points of its grid
 * that are both at or above the floor (at the root of the line through them), or at a grid point where it is zero. The
 * calls of the density are the scan's (ext->n_eval_scan); a callback that fails is the failure of the source (rep). */
static int32_t aim_cps_axis_seeds_sym(const aim_density_source *src, const aim_cps_sym *sx, const aim_cps_job *jb, double *scratch,
                                      aim_cps_seeds *s, aim_cp_search_report *rep, aim_cps_ext *ext)
{
    aim_cps_axis axes[AIM_CPS_AXIS_CLASSES];
    const int32_t na = aim_cps_sym_axes(sx, axes, AIM_CPS_AXIS_CLASSES);
    const aim_int from = s->n;
    const double *c = sx->grp.com;
    const double before = scratch[AIM_CPS_NCALL(src)];
    for (int32_t q = 0; q < na; ++q) {
        const double *a = axes[q].a;
        double t_lo = axes[q].flip ? 0.0 : -1e300, t_hi = 1e300;
        int inside = 1;
        for (int i = 0; i < 3; ++i) { /* the part of the line in the box */
            if (fabs(a[i]) < 1e-12) {
                if (c[i] < jb->lo[i] || c[i] > jb->hi[i]) inside = 0;
                continue;
            }
            double t1 = (jb->lo[i] - c[i]) / a[i], t2 = (jb->hi[i] - c[i]) / a[i];
            if (t1 > t2) { const double t = t1; t1 = t2; t2 = t; }
            if (t1 > t_lo) t_lo = t1;
            if (t2 < t_hi) t_hi = t2;
        }
        if (!inside || !(t_hi > t_lo)) continue;
        aim_int n = (aim_int)ceil((t_hi - t_lo) / AIM_CPS_AXIS_STEP);
        if (n < 1) n = 1;
        if (n > AIM_CPS_AXIS_MAX) n = AIM_CPS_AXIS_MAX;
        const double step = (t_hi - t_lo) / (double)n;
        double sp = 0.0, tp = 0.0;
        int vp = 0;
        for (aim_int i = 0; i <= n; ++i) {
            const double t = t_lo + step * (double)i;
            const double x[3] = {c[0] + t * a[0], c[1] + t * a[1], c[2] + t * a[2]};
            double rho = 0.0, g[3], H[9];
            const int32_t rc = aim_cps_jet(src, x, 2, scratch, &rho, g, H);
            if (rc != AIM_OK) {
                if (ext) ext->n_eval_scan += (int64_t)(scratch[AIM_CPS_NCALL(src)] - before);
                return aim_cps_source_failure(rep, rc);
            }
            const double sc = g[0] * a[0] + g[1] * a[1] + g[2] * a[2];
            const int v = (rho >= jb->rho_floor);
            if (v && sc == 0.0) {
                aim_cps_push(s, x[0], x[1], x[2]);
            } else if (v && vp && sp != 0.0 && ((sp < 0.0) != (sc < 0.0))) {
                const double tr = tp + (t - tp) * sp / (sp - sc);
                const double xr[3] = {c[0] + tr * a[0], c[1] + tr * a[1], c[2] + tr * a[2]};
                /* the gradient changes sign across a nucleus (its cusp): the nuclei are seeds of their own */
                int cusp = 0;
                for (int32_t k = 0; k < src->n_centers && !cusp; ++k) {
                    const double *Rk = &src->center_xyz[3 * k];
                    const double d2 = (xr[0] - Rk[0]) * (xr[0] - Rk[0]) + (xr[1] - Rk[1]) * (xr[1] - Rk[1]) + (xr[2] - Rk[2]) * (xr[2] - Rk[2]);
                    cusp = (d2 <= step * step);
                }
                if (!cusp) aim_cps_push(s, xr[0], xr[1], xr[2]);
            }
            sp = sc;
            tp = t;
            vp = v;
        }
    }
    if (s->oom) return AIM_ERR_NOMEM;
    aim_cps_sym_dedupe_seeds(sx, s, from);
    if (ext) {
        ext->n_axes_scanned += na;
        ext->n_eval_scan += (int64_t)(scratch[AIM_CPS_NCALL(src)] - before);
    }
    return s->oom ? AIM_ERR_NOMEM : AIM_OK;
}

/* Longest centre pair and most distant centre from its line define a geometry frame. Keep the first pair or
 * centre on a near tie to avoid swapping symmetric axes solely because a rotation changed rounding. */
static int aim_cps_geometry_frame(const aim_density_source *src, double frame[3][3])
{
    if (src->n_centers < 3) return 0;
    const double *R = src->center_xyz;
    int32_t origin = 0;
    double length2 = 0.0;
    for (int32_t a = 0; a < src->n_centers; ++a) {
        for (int32_t b = a + 1; b < src->n_centers; ++b) {
            const double d[3] = {R[3 * b] - R[3 * a], R[3 * b + 1] - R[3 * a + 1], R[3 * b + 2] - R[3 * a + 2]};
            double norm2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            if (norm2 <= length2 * (1.0 + 1e-12)) continue;
            length2 = norm2;
            origin = a;
            memcpy(frame[0], d, sizeof(d));
        }
    }
    if (!(length2 > 0.0) || !isfinite(length2)) return 0;
    double length = sqrt(length2);
    for (int i = 0; i < 3; ++i) frame[0][i] /= length;
    double height2 = 0.0;
    for (int32_t a = 0; a < src->n_centers; ++a) {
        double d[3], dot = 0.0, norm2 = 0.0;
        for (int i = 0; i < 3; ++i) {
            d[i] = R[3 * a + i] - R[3 * origin + i];
            dot += d[i] * frame[0][i];
        }
        for (int i = 0; i < 3; ++i) {
            d[i] -= dot * frame[0][i];
            norm2 += d[i] * d[i];
        }
        if (norm2 <= height2 * (1.0 + 1e-12)) continue;
        height2 = norm2;
        memcpy(frame[1], d, sizeof(d));
    }
    if (!(height2 > 1e-20 * length2)) return 0;
    double height = sqrt(height2);
    for (int i = 0; i < 3; ++i) frame[1][i] /= height;
    for (int i = 0; i < 3; ++i) {
        int j = (i + 1) % 3, k = (i + 2) % 3;
        frame[2][i] = frame[0][j] * frame[1][k] - frame[0][k] * frame[1][j];
    }
    return 1;
}

static void aim_cps_push_in_box(const aim_cps_job *jb, aim_cps_seeds *s, const double p[3])
{
    for (int i = 0; i < 3; ++i) if (!(p[i] >= jb->lo[i] && p[i] <= jb->hi[i])) return;
    aim_cps_push(s, p[0], p[1], p[2]);
}

/* A geometry frame provides new seeds even when the density breaks all its apparent symmetries.
 * Reflect the seed coordinates only. Every image is refined against the original density. */
static void aim_cps_frame_seeds(const aim_cps_job *jb, const aim_cps_list *list, aim_cps_seeds *s)
{
    double frame[3][3], c[3];
    if (!aim_cps_geometry_frame(jb->src, frame)) return;
    aim_cps_centroid(jb->src, c);
    for (int axis = 0; axis < 3; ++axis) {
        for (int sign = -1; sign <= 1; sign += 2) {
            for (int r = 1; r <= AIM_CPS_FRAME_RADIUS; ++r) {
                double p[3];
                for (int i = 0; i < 3; ++i) p[i] = c[i] + sign * r * frame[axis][i];
                aim_cps_push_in_box(jb, s, p);
            }
        }
    }
    for (int32_t j = 0; j < list->n; ++j) {
        const aim_cp *cp = &list->cp[j];
        if (cp->rank < 3) continue;
        double d[3] = {0.0, 0.0, 0.0};
        int axes = 0;
        const double merge_d = (jb->merge_dist > 0.0) ? jb->merge_dist : AIM_CPS_MERGE_DIST;
        for (int axis = 0; axis < 3; ++axis) {
            for (int i = 0; i < 3; ++i) d[axis] += (cp->xyz[i] - c[i]) * frame[axis][i];
            if (2.0 * fabs(d[axis]) >= merge_d) axes |= 1 << axis;
        }
        for (int mask = axes; mask; mask = (mask - 1) & axes) {
            double p[3];
            memcpy(p, cp->xyz, sizeof(p));
            for (int axis = 0; axis < 3; ++axis) {
                if (mask & (1 << axis)) {
                    for (int i = 0; i < 3; ++i) p[i] -= 2.0 * d[axis] * frame[axis][i];
                }
            }
            aim_cps_push_in_box(jb, s, p);
        }
    }
}

/* Seeds from the points found so far: along the Hessian eigenvectors of each new point, between it and its
 * neighbours, and at its images in mirror planes the caller of aim_search_critical_points_source gives (seeds only;
 * aim_search_critical_points passes none in 1.7.1) */
static int32_t aim_cps_graph_seeds(const aim_density_source *src, const aim_cps_list *list, int32_t first_new,
                                     double *scratch, aim_cps_seeds *s)
{
    static const double dist[3] = {0.15, 0.5, 1.2};
    for (int32_t i = first_new; i < list->n; ++i) {
        const aim_cp *p = &list->cp[i];
        if (p->rank < 3) continue;
        double rho = 0.0, g[3], H[9], e[3], V[9];
        int32_t rc = aim_cps_jet(src, p->xyz, 2, scratch, &rho, g, H);
        if (rc != AIM_OK) return rc;
        aim_jacobi_sym(3, H, e, V);
        for (int k = 0; k < 3; ++k) {
            for (int m = 0; m < 3; ++m) {
                for (int sg = -1; sg <= 1; sg += 2) {
                    double t = sg * dist[m];
                    aim_cps_push(s, p->xyz[0] + t * V[k], p->xyz[1] + t * V[3 + k], p->xyz[2] + t * V[6 + k]);
                }
            }
        }
        int near_center_non_att = 0;
        if (p->type != AIM_CP_ATTRACTOR) {
            for (int32_t a = 0; a < src->n_centers; ++a) {
                const double *R = &src->center_xyz[3 * a];
                double d2 = (p->xyz[0] - R[0]) * (p->xyz[0] - R[0]) +
                            (p->xyz[1] - R[1]) * (p->xyz[1] - R[1]) +
                            (p->xyz[2] - R[2]) * (p->xyz[2] - R[2]);
                if (d2 <= 0.03 * 0.03) { near_center_non_att = 1; break; }
            }
        }
        if (near_center_non_att) {
            static const double micro_r[5] = {0.0015, 0.003, 0.0057, 0.010, 0.022};
            const double ga = AIM_PI * (3.0 - sqrt(5.0));
            for (int dir = 0; dir < 64; ++dir) {
                double uz = 1.0 - 2.0 * ((double)dir + 0.5) / 64.0;
                double ur = sqrt(fmax(0.0, 1.0 - uz * uz));
                double phi = ga * (double)dir;
                double ux = ur * cos(phi), uy = ur * sin(phi);
                for (int mr = 0; mr < 5; ++mr) {
                    double r = micro_r[mr];
                    aim_cps_push(s, p->xyz[0] + r * ux, p->xyz[1] + r * uy, p->xyz[2] + r * uz);
                }
            }
        }
        for (int32_t j = 0; j < i; ++j) {
            const aim_cp *q = &list->cp[j];
            double dx = q->xyz[0] - p->xyz[0], dy = q->xyz[1] - p->xyz[1], dz = q->xyz[2] - p->xyz[2];
            if (q->rank < 3 || dx * dx + dy * dy + dz * dz > 36.0) continue;
            aim_cps_push(s, p->xyz[0] + 0.5 * dx, p->xyz[1] + 0.5 * dy, p->xyz[2] + 0.5 * dz);
        }
        for (int32_t im = 0; im < src->n_mirror_planes; ++im) {
            const double *n = &src->mirror_normals[3 * im], *c = src->mirror_point;
            double pr = (p->xyz[0] - c[0]) * n[0] + (p->xyz[1] - c[1]) * n[1] + (p->xyz[2] - c[2]) * n[2];
            aim_cps_push(s, p->xyz[0] - 2.0 * pr * n[0], p->xyz[1] - 2.0 * pr * n[1], p->xyz[2] - 2.0 * pr * n[2]);
        }
    }
    return AIM_OK;
}

/* The seeds of aim_cps_graph_seeds for a group of more than one operation: from the points that the search reached (the
 * representatives; the images of a point need no seeds of their own), each seed that names a place once for its orbit,
 * and the micro-shell about a point near a nucleus in the fundamental domain of the point's stabilizer. The seeds between
 * a representative and every other point of the list are made for the images too (a representative and the image of
 * another), and once for two representatives of this round. */
static int32_t aim_cps_graph_seeds_sym(const aim_density_source *src, const aim_cps_sym *sx, const aim_cps_list *list,
                                       int32_t first_new, double *scratch, aim_cps_seeds *s)
{
    static const double dist[3] = {0.15, 0.5, 1.2};
    aim_cps_phash H;
    int32_t stab[AIM_SYM_MAX_OPS];
    if (aim_cps_phash_init(&H, sx->match_tol) != AIM_OK) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK;
    for (int32_t i = first_new; i < list->n && rc == AIM_OK; ++i) {
        if (list->rep[i] != i) continue;
        const aim_cp *p = &list->cp[i];
        if (p->rank < 3) continue;
        double rho = 0.0, g[3], Hs[9], e[3], V[9];
        rc = aim_cps_jet(src, p->xyz, 2, scratch, &rho, g, Hs);
        if (rc != AIM_OK) break;
        aim_jacobi_sym(3, Hs, e, V);
        /* The seeds along the Hessian axes, in the fundamental domain of the point's stabilizer: an axis of a non-degenerate
         * eigenvalue is fixed or reversed by each operation of the stabilizer, so that it keeps its seeds or one of each
         * pair of them; the axes of a degenerate eigenvalue are a basis of an invariant plane or space that the solver
         * chose, and are thinned to the domain like the other seeds that fill space. */
        const int32_t ns_p = aim_cps_sym_stabilizer(sx, p->xyz, stab);
        for (int k = 0; k < 3; ++k) {
            for (int m = 0; m < 3; ++m) {
                for (int sg = -1; sg <= 1; sg += 2) {
                    const double t = sg * dist[m];
                    const double q[3] = {p->xyz[0] + t * V[k], p->xyz[1] + t * V[3 + k], p->xyz[2] + t * V[6 + k]};
                    if (ns_p > 0 && !aim_cps_sym_in_wedge(sx, stab, ns_p, p->xyz, q)) continue;
                    aim_cps_sym_named(sx, &H, s, q);
                }
            }
        }
        int near_center_non_att = 0;
        if (p->type != AIM_CP_ATTRACTOR) {
            for (int32_t a = 0; a < src->n_centers; ++a) {
                const double *R = &src->center_xyz[3 * a];
                double d2 = (p->xyz[0] - R[0]) * (p->xyz[0] - R[0]) +
                            (p->xyz[1] - R[1]) * (p->xyz[1] - R[1]) +
                            (p->xyz[2] - R[2]) * (p->xyz[2] - R[2]);
                if (d2 <= 0.03 * 0.03) { near_center_non_att = 1; break; }
            }
        }
        if (near_center_non_att) {
            static const double micro_r[5] = {0.0015, 0.003, 0.0057, 0.010, 0.022};
            const double ga = AIM_PI * (3.0 - sqrt(5.0));
            const int32_t ns = aim_cps_sym_stabilizer(sx, p->xyz, stab);
            for (int dir = 0; dir < 64; ++dir) {
                double uz = 1.0 - 2.0 * ((double)dir + 0.5) / 64.0;
                double ur = sqrt(fmax(0.0, 1.0 - uz * uz));
                double phi = ga * (double)dir;
                double ux = ur * cos(phi), uy = ur * sin(phi);
                for (int mr = 0; mr < 5; ++mr) {
                    double r = micro_r[mr];
                    const double q[3] = {p->xyz[0] + r * ux, p->xyz[1] + r * uy, p->xyz[2] + r * uz};
                    if (ns == 0 || aim_cps_sym_in_wedge(sx, stab, ns, p->xyz, q)) aim_cps_push(s, q[0], q[1], q[2]);
                }
            }
        }
        for (int32_t j = 0; j < list->n; ++j) {
            if (j == i) continue;
            if (j > i && j >= first_new && list->rep[j] == j) continue; /* two new representatives: from the later one */
            const aim_cp *q = &list->cp[j];
            double dx = q->xyz[0] - p->xyz[0], dy = q->xyz[1] - p->xyz[1], dz = q->xyz[2] - p->xyz[2];
            if (q->rank < 3 || dx * dx + dy * dy + dz * dz > 36.0) continue;
            const double mid[3] = {p->xyz[0] + 0.5 * dx, p->xyz[1] + 0.5 * dy, p->xyz[2] + 0.5 * dz};
            aim_cps_sym_named(sx, &H, s, mid);
        }
        for (int32_t im = 0; im < src->n_mirror_planes; ++im) {
            const double *n = &src->mirror_normals[3 * im], *c = src->mirror_point;
            double pr = (p->xyz[0] - c[0]) * n[0] + (p->xyz[1] - c[1]) * n[1] + (p->xyz[2] - c[2]) * n[2];
            const double q[3] = {p->xyz[0] - 2.0 * pr * n[0], p->xyz[1] - 2.0 * pr * n[1], p->xyz[2] - 2.0 * pr * n[2]};
            aim_cps_sym_named(sx, &H, s, q);
        }
    }
    aim_cps_phash_free(&H);
    return rc;
}

static double aim_cps_norm3(const double v[3])
{
    return hypot(v[0], hypot(v[1], v[2]));
}

static double aim_cps_distance(const double a[3], const double b[3])
{
    double d[3] = {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    return aim_cps_norm3(d);
}

/* distance from listed point a to the nearest other one */
static double aim_cps_gap(const aim_cp *cp, int32_t n, int32_t a)
{
    double best = 1e300;
    for (int32_t b = 0; b < n; ++b) {
        if (b != a) best = fmin(best, aim_cps_distance(cp[a].xyz, cp[b].xyz));
    }
    return best;
}

static int aim_cps_inside(const double x[3], const double lo[3], const double hi[3])
{
    return x[0] >= lo[0] && x[0] <= hi[0] && x[1] >= lo[1] && x[1] <= hi[1] && x[2] >= lo[2] && x[2] <= hi[2];
}

/* Cosine of the angle between a and b, 0 when either is the zero vector. Each vector is divided by its length before
 * the products are formed: the gradient of a density near the bottom of the double range (1e-150 and below) has
 * components whose product underflows to zero, and the sign of that product would then be lost. */
AIM_INTERNAL double aim_cps_cosine(const double a[3], const double b[3])
{
    double na = aim_cps_norm3(a), nb = aim_cps_norm3(b);
    if (!(na > 0.0) || !(nb > 0.0)) return 0.0;
    return (a[0] / na) * (b[0] / nb) + (a[1] / na) * (b[1] / nb) + (a[2] / na) * (b[2] / nb);
}

/* 1 when r1 > r0, or when r1 does not fall below r0 by more than 4 DBL_EPSILON |r0|, the first-order rise dr is at
 * most 8 DBL_EPSILON |r0|, and up != 0 confirms the gradient at the new point still points along the step. */
AIM_INTERNAL int aim_cps_step_up(double r0, double r1, double dr, int up)
{
    if (r1 > r0) return 1;
    double tol = 4.0 * DBL_EPSILON * fabs(r0);
    return up && r1 >= r0 - tol && dr <= 2.0 * tol;
}

/* Shrinks *r_io around maximum x_a so that all in-box sample points at 0.5 r and r along the 26 cube directions stay
 * at or above floor, with inward gradient on the sphere. Sets *r_io = 0 when x_a itself is below floor or no radius
 * down to 1e-9 bohr passes. */
AIM_INTERNAL int32_t aim_cps_fit_ball(const aim_density_source *src, const double x_a[3], double floor,
                                          const double lo[3], const double hi[3], double *r_io, double *scratch)
{
    double rho = 0.0, g[3], H[9];
    if (!aim_cps_inside(x_a, lo, hi)) {
        *r_io = 0.0;
        return AIM_OK;
    }
    int32_t rc = aim_cps_jet(src, x_a, 0, scratch, &rho, NULL, NULL);
    if (rc != AIM_OK) return rc;
    if (!(rho >= floor)) {
        *r_io = 0.0;
        return AIM_OK;
    }
    for (double r = *r_io; r >= 1e-9; r *= 0.5) {
        int ok = 1;
        for (int m = 0; m < 27 && ok; ++m) {
            int ix = m / 9 - 1, iy = m / 3 % 3 - 1, iz = m % 3 - 1;
            if (!ix && !iy && !iz) continue;
            double inv = 1.0 / sqrt((double)(ix * ix + iy * iy + iz * iz));
            double u[3] = {(double)ix * inv, (double)iy * inv, (double)iz * inv};
            double yh[3] = {x_a[0] + 0.5 * r * u[0], x_a[1] + 0.5 * r * u[1], x_a[2] + 0.5 * r * u[2]};
            double y[3] = {x_a[0] + r * u[0], x_a[1] + r * u[1], x_a[2] + r * u[2]};
            double rh = 0.0, ry = 0.0;
            if (aim_cps_inside(yh, lo, hi)) {
                rc = aim_cps_jet(src, yh, 0, scratch, &rh, NULL, NULL);
                if (rc != AIM_OK) return rc;
                if (!(rh >= floor)) { ok = 0; break; }
            }
            if (aim_cps_inside(y, lo, hi)) {
                rc = aim_cps_jet(src, y, 2, scratch, &ry, g, H);
                if (rc != AIM_OK) return rc;
                if (!(ry >= floor) || !(aim_cps_cosine(g, u) < 0.0)) { ok = 0; break; }
            }
        }
        if (ok) {
            *r_io = r;
            return AIM_OK;
        }
    }
    *r_io = 0.0;
    return AIM_OK;
}

/* Steps from critical point x (density rho >= floor) along unit eigenvector v of eigenvalue e2 > 0, halving step d
 * from step0 down to 1e-9 until both half-step and endpoint lie inside [lo, hi] with density >= floor and rise from
 * rho. Sets *ok = 1 and writes y, *ry_out and gy on success, else *ok = 0. Returns AIM_OK or the source error. */
AIM_INTERNAL int32_t aim_cps_eig_step(const aim_density_source *src, const double x[3], double rho,
                                          const double v[3], double e2, double step0, double floor,
                                          const double lo[3], const double hi[3], double *scratch, double y[3],
                                          double *ry_out, double gy[3], int *ok)
{
    double H[9];
    *ok = 0;
    if (!(e2 > 0.0) || !(rho >= floor) || !aim_cps_inside(x, lo, hi)) return AIM_OK;
    for (double d = step0; d >= 1e-9; d *= 0.5) {
        double ym[3] = {x[0] + 0.5 * d * v[0], x[1] + 0.5 * d * v[1], x[2] + 0.5 * d * v[2]};
        y[0] = x[0] + d * v[0];
        y[1] = x[1] + d * v[1];
        y[2] = x[2] + d * v[2];
        if (!aim_cps_inside(ym, lo, hi) || !aim_cps_inside(y, lo, hi)) continue;
        double rm = 0.0, ry = 0.0;
        int32_t rc = aim_cps_jet(src, ym, 0, scratch, &rm, NULL, NULL);
        if (rc != AIM_OK) return rc;
        /* The floor tests overlap the rise tests below: a point that rises from rho >= floor is at or above the floor,
         * and the tests differ only by the rounding-level tolerance of aim_cps_step_up. They are kept because they
         * say what the step is for. */
        if (!(rm >= floor)) continue;
        rc = aim_cps_jet(src, y, 2, scratch, &ry, gy, H);
        if (rc != AIM_OK) return rc;
        if (!(ry >= floor)) continue;
        /* The direction test is the cosine, as in aim_cps_ascend. The raw product gy . v of the unit vector v could
         * not lose its sign before the gradient itself is in the subnormal range, since each term is a gradient
         * component times a number of at most 1; the cosine does not depend on that. */
        int up = aim_cps_cosine(gy, v) > 0.0;
        if (aim_cps_step_up(rho, rm, 0.125 * e2 * d * d, 1) &&
            aim_cps_step_up(rm, ry, 0.375 * e2 * d * d, up) &&
            aim_cps_step_up(rho, ry, 0.5 * e2 * d * d, up)) {
            *ry_out = ry;
            *ok = 1;
            return AIM_OK;
        }
    }
    return AIM_OK;
}

typedef struct aim_cps_ode_ctx {
    const aim_density_source *src;
    double                    floor;
    double                    scale;   /* the density at the start of the path: the flow sees rho / scale */
    const double             *lo;
    const double             *hi;
    double                   *scratch;
} aim_cps_ode_ctx;

/* The unit tangent grad rho / |grad rho| that the path follows is the same for rho and for rho / scale, and the engine
 * of src/aim_ode.c compares |grad rho| with an absolute floor and rho with an absolute slack. The flow therefore sees
 * the density in units of its value at the start of the path, so that no threshold of the engine is absolute in the
 * density (CONVENTIONS.md Principle 6): a path at the scale 1e-300 or on a density whose gradient is a few
 * subnormal numbers is the path at the scale 1. A density callback is called with deriv_order 0 or 2 only
 * (include/aim/topology.h), so the gradient comes with the Hessian whatever order the engine asked for. */
static int32_t aim_cps_ode_jet(
    void *user, const double xyz[3], int32_t order,
    double *val_out, double grad_out[3], double hess_out[9])
{
    const aim_cps_ode_ctx *ctx = (const aim_cps_ode_ctx *)user;
    double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, H[9] = {0.0};
    const int32_t rc = aim_cps_jet(ctx->src, xyz, order >= 1 ? 2 : 0, ctx->scratch, &rho,
                                   order >= 1 ? g : NULL, order >= 1 ? H : NULL);
    if (rc != AIM_OK) return rc;
    if (!(rho >= ctx->floor)) return AIM_ERR_CONVERGE;
    if (val_out) *val_out = rho / ctx->scale;
    if (order >= 1 && grad_out) {
        for (int i = 0; i < 3; ++i) grad_out[i] = g[i] / ctx->scale;
    }
    if (order >= 2 && hess_out) {
        for (int i = 0; i < 9; ++i) hess_out[i] = H[i] / ctx->scale;
    }
    return AIM_OK;
}

static int32_t aim_cps_ode_guard(void *user, const double x_start[3], const double x_stage[3])
{
    const aim_cps_ode_ctx *ctx = (const aim_cps_ode_ctx *)user;
    (void)x_start;
    return aim_cps_inside(x_stage, ctx->lo, ctx->hi) ? 1 : 0;
}

/* A rising path from x0 to a listed maximum: *end receives the point whose ball (ball[a] > 0, the maxima at or above
 * the floor) it comes into without crossing below floor, or -1 when x0 is below floor, leaves the box, stalls where
 * rho has no way up above floor, or runs out of steps. Adaptive Tsit5(4) + Rodas5P follows grad rho / |grad rho| while
 * staying inside [lo, hi] and at or above floor. A path that stalls on a saddle, as along a symmetry axis from a bond
 * point into a ring point, leaves it along an ascending eigenvector. Returns AIM_OK or the density's error. */
static int32_t aim_cps_ascend(const aim_density_source *src, double floor, int32_t n, const aim_cp *cp,
                                const double *ball, const double lo[3], const double hi[3], const double x0[3],
                                double *scratch, int32_t *end)
{
    double x[3] = {x0[0], x0[1], x0[2]}, rho = 0.0, g[3] = {0.0}, H[9], h = 0.02;
    int kicks = 0;
    *end = -1;
    if (!aim_cps_inside(x, lo, hi)) return AIM_OK;
    int32_t rc = aim_cps_jet(src, x, 2, scratch, &rho, g, H);
    if (rc != AIM_OK) return rc;
    if (!(rho >= floor)) return AIM_OK;

    /* the flow runs on rho / rho(x0), and g, gn and rho below are in those units (aim_cps_ode_jet) */
    const double scale = (rho > 0.0 && isfinite(rho)) ? rho : 1.0;
    aim_cps_ode_ctx octx = {src, floor, scale, lo, hi, scratch};
    const aim_ode3_problem prob = {aim_cps_ode_jet, aim_cps_ode_guard, &octx, +1, DBL_MIN};
    rho = 1.0;
    for (int i = 0; i < 3; ++i) g[i] /= scale;
    double gn = aim_cps_norm3(g);
    double u[3] = {0.0, 0.0, 0.0};
    if (gn > DBL_MIN && isfinite(gn)) {
        u[0] = g[0] / gn; u[1] = g[1] / gn; u[2] = g[2] / gn;
    }
    int32_t rej = 0, rleft = 0;

    for (int it = 0; it < AIM_CPS_ASCENT_STEPS; ++it) {
        double d_near = 1e300;
        for (int32_t a = 0; a < n; ++a) {
            if (!(ball[a] > 0.0)) continue;
            double d = aim_cps_distance(x, cp[a].xyz);
            if (d <= ball[a]) {
                int joined = 1;
                for (int k = 1; k <= 3 && joined; ++k) {
                    double t = 0.25 * (double)k, rm = 0.0;
                    double p[3] = {x[0] + t * (cp[a].xyz[0] - x[0]), x[1] + t * (cp[a].xyz[1] - x[1]),
                                   x[2] + t * (cp[a].xyz[2] - x[2])};
                    rc = aim_cps_jet(src, p, 0, scratch, &rm, NULL, NULL);
                    if (rc != AIM_OK) return rc;
                    joined = rm >= floor;
                }
                if (joined) {
                    *end = a;
                    return AIM_OK;
                }
            }
            if (d < d_near) d_near = d;
        }
        int need_kick = !(gn > DBL_MIN) || !isfinite(gn);
        if (!need_kick) {
            double dc = 1e30;
            for (int32_t a = 0; a < src->n_centers; ++a) {
                dc = fmin(dc, aim_cps_distance(x, &src->center_xyz[3 * a]));
            }
            double l = (dc < 0.025) ? fmax(1e-5, 0.15 * dc) : fmin(0.3, fmax(0.01, 0.4 * dc));
            if (d_near < 1e300) l = fmin(l, 0.5 * d_near);
            const aim_ode3_ctrl ctrl = {
                1e-4, 0.0, 0.25, 1e-9, fmax(1e-9, l),
                64.0 * DBL_EPSILON, 64.0 * DBL_EPSILON, 3.0, 3, 2, 0, 1, 0
            };
            rc = aim_ode3_advance(
                &prob, &ctrl, x, x, &rho, g, &gn, u, &h, &rej, &rleft, NULL, NULL, NULL, NULL);
            if (rc == AIM_OK) continue;
            if (rc != AIM_ERR_CONVERGE) return rc;
            need_kick = 1;
        }
        if (need_kick) {
            /* stalled on a saddle or boundary: leave along ascending eigenvector of H */
            double rk = 0.0, ry = 0.0, gk[3], e[3], y[3], V[9];
            int up = 0;
            rc = aim_cps_jet(src, x, 2, scratch, &rk, g, H);
            if (rc != AIM_OK) return rc;
            if (!(rk >= floor)) return AIM_OK;
            aim_jacobi_sym(3, H, e, V);
            double step0 = (d_near < 1e300) ? fmin(1e-3, fmax(1e-8, 0.5 * d_near)) : 1e-3;
            for (int s = -1; s <= 1 && !up && e[2] > 0.0 && kicks < AIM_CPS_ASCENT_KICKS; s += 2) {
                double v[3] = {(double)s * V[2], (double)s * V[5], (double)s * V[8]};
                rc = aim_cps_eig_step(src, x, rk, v, e[2], step0, floor, lo, hi, scratch, y, &ry, gk, &up);
                if (rc != AIM_OK) return rc;
            }
            if (!up) return AIM_OK;
            ++kicks;
            memcpy(x, y, sizeof(x));
            for (int i = 0; i < 3; ++i) g[i] = gk[i] / scale;
            rho = ry / scale;
            gn = aim_cps_norm3(g);
            if (!(gn > DBL_MIN) || !isfinite(gn)) return AIM_OK;
            u[0] = g[0] / gn; u[1] = g[1] / gn; u[2] = g[2] / gn;
            h = 0.02;
            rej = 0;
            rleft = 0;
        }
    }
    return AIM_OK;
}

static int32_t aim_cps_root(int32_t *parent, int32_t a)
{
    while (parent[a] != a) a = parent[a] = parent[parent[a]];
    return a;
}

/* Regions as aim_cp_regions describes them, for n listed points; ball[n] and work[6 n] are workspace (region is the part of
 * work from 3 n). *n_open counts the paths from bond points at or above the floor that end on no listed maximum. With a
 * group (sx, and the list whose points they are, rep and op saying which are images) the balls and the paths are those of
 * the representatives, and the ends of the path of an image are the images of the ends of its representative's. Returns
 * AIM_OK or the density's error. */
static int32_t aim_cps_regions(const aim_density_source *src, double floor, int32_t n, const aim_cp *cp,
                                 const double lo[3], const double hi[3], double *scratch, double *ball, int32_t *work,
                                 int32_t *region, int32_t *n_regions, int32_t *n_open,
                                 const aim_cps_list *syml, const aim_cps_sym *sx)
{
    int32_t *parent = work, *id = work + n, *bond_end = work + 2 * (aim_int)n;
    int32_t *end_a = work + 4 * (aim_int)n, *end_b = work + 5 * (aim_int)n;
    const int sym = (syml && sx && sx->active);
    *n_regions = 0;
    *n_open = 0;
    for (int32_t a = 0; a < n; ++a) {
        parent[a] = a;
        id[a] = bond_end[a] = region[a] = -1;
        end_a[a] = end_b[a] = -1;
        ball[a] = 0.0;
        if (sym && syml->rep[a] != a && cp[a].type == AIM_CP_ATTRACTOR && cp[a].rho >= floor) {
            ball[a] = ball[syml->rep[a]]; /* the ball of an image is its representative's (the representative comes first) */
            continue;
        }
        if (cp[a].type == AIM_CP_ATTRACTOR && cp[a].rho >= floor) {
            double r = fmin(AIM_CPS_ASCENT_BALL, 0.25 * aim_cps_gap(cp, n, a));
            int32_t rc = aim_cps_fit_ball(src, cp[a].xyz, floor, lo, hi, &r, scratch);
            if (rc != AIM_OK) return rc;
            ball[a] = r;
        }
    }
    for (int32_t b = 0; b < n; ++b) {
        if (cp[b].type != AIM_CP_BOND || !(cp[b].rho >= floor)) continue;
        if (!aim_cps_inside(cp[b].xyz, lo, hi)) {
            *n_open += 2;
            continue;
        }
        if (sym && syml->rep[b] != b) continue; /* below: the ends of its representative's path, moved */
        double rho = 0.0, g[3], H[9], e[3], V[9];
        int32_t rc = aim_cps_jet(src, cp[b].xyz, 2, scratch, &rho, g, H);
        if (rc != AIM_OK) return rc;
        aim_jacobi_sym(3, H, e, V);
        /* the two paths leave along the eigenvector of the positive eigenvalue, the largest */
        double step = fmin(1e-3, 0.1 * aim_cps_gap(cp, n, b));
        int32_t ends[2] = {-1, -1};
        for (int s = 0; s < 2; ++s) {
            double sg = s ? -1.0 : 1.0, v[3] = {sg * V[2], sg * V[5], sg * V[8]};
            double x0[3], r0 = 0.0, g0[3];
            int ok = 0;
            rc = aim_cps_eig_step(src, cp[b].xyz, rho, v, e[2], step, floor, lo, hi, scratch, x0, &r0, g0, &ok);
            if (rc != AIM_OK) return rc;
            if (ok) {
                rc = aim_cps_ascend(src, floor, n, cp, ball, lo, hi, x0, scratch, &ends[s]);
                if (rc != AIM_OK) return rc;
            }
            if (ends[s] < 0) ++*n_open;
        }
        end_a[b] = ends[0];
        end_b[b] = ends[1];
        if (ends[0] >= 0 && ends[1] >= 0) {
            parent[aim_cps_root(parent, ends[0])] = aim_cps_root(parent, ends[1]);
            bond_end[b] = ends[0];
        }
    }
    if (sym) {
        for (int32_t b = 0; b < n; ++b) {
            if (cp[b].type != AIM_CP_BOND || !(cp[b].rho >= floor) || syml->rep[b] == b) continue;
            if (!aim_cps_inside(cp[b].xyz, lo, hi)) continue; /* counted above */
            const int32_t r = syml->rep[b];
            int32_t mapped[2] = {-1, -1};
            for (int s = 0; s < 2; ++s) {
                const int32_t e = s ? end_b[r] : end_a[r];
                if (e >= 0) {
                    double img[3];
                    aim_sym_apply_point(&sx->grp.ops[syml->op[b]], sx->grp.com, cp[e].xyz, img);
                    for (int32_t a = 0; a < n && mapped[s] < 0; ++a) {
                        if (cp[a].type != AIM_CP_ATTRACTOR || !(cp[a].rho >= floor)) continue;
                        const double d = aim_cps_distance(img, cp[a].xyz);
                        if (d <= sx->match_tol) mapped[s] = a;
                    }
                }
                if (mapped[s] < 0) ++*n_open;
            }
            if (mapped[0] >= 0 && mapped[1] >= 0) {
                parent[aim_cps_root(parent, mapped[0])] = aim_cps_root(parent, mapped[1]);
                bond_end[b] = mapped[0];
            }
        }
    }
    for (int32_t a = 0; a < n; ++a) {
        if (cp[a].type != AIM_CP_ATTRACTOR || !(cp[a].rho >= floor)) continue;
        int32_t r = aim_cps_root(parent, a);
        if (id[r] < 0) id[r] = (*n_regions)++;
        region[a] = id[r];
    }
    for (int32_t b = 0; b < n; ++b) {
        if (bond_end[b] >= 0) region[b] = region[bond_end[b]];
    }
    return AIM_OK;
}

static double aim_cps_halton(aim_int i, int base)
{
    double f = 1.0, r = 0.0;
    while (i > 0) {
        f /= (double)base;
        r += f * (double)(i % base);
        i /= base;
    }
    return r;
}

static void aim_cps_count(const aim_cps_list *list, int32_t counts[4], int32_t *n_deg, int32_t *n_failed)
{
    counts[0] = counts[1] = counts[2] = counts[3] = 0;
    *n_deg = 0;
    *n_failed = 0;
    for (int32_t j = 0; j < list->n; ++j) {
        if (list->cp[j].type == AIM_CP_DEGENERATE) { ++*n_deg; continue; }
        ++counts[list->cp[j].type - 1];
        if (!list->cp[j].local_test_passed) ++*n_failed;
    }
}

int32_t aim_cps_check_source(const aim_density_source *src)
{
    if (!src || !src->eval || src->n_scratch < 0 || src->n_centers < 1 || !src->center_xyz || src->n_extra_seeds < 0 ||
        (src->n_extra_seeds > 0 && !src->extra_seed_xyz) || src->n_mirror_planes < 0 ||
        (src->n_mirror_planes > 0 && (!src->mirror_point || !src->mirror_normals))) {
        return AIM_ERR_ARG;
    }
    for (aim_int i = 0; i < 3 * (aim_int)src->n_centers; ++i) {
        if (!isfinite(src->center_xyz[i])) return AIM_ERR_ARG;
    }
    for (aim_int i = 0; i < 3 * (aim_int)src->n_extra_seeds; ++i) {
        if (!isfinite(src->extra_seed_xyz[i])) return AIM_ERR_ARG;
    }
    for (aim_int i = 0; i < 3 * (aim_int)src->n_mirror_planes; ++i) {
        if (!isfinite(src->mirror_normals[i]) || !isfinite(src->mirror_point[i % 3])) return AIM_ERR_ARG;
    }
    return AIM_OK;
}

/* The source-based search and its bounded-source form must use exactly the same box. */
static int32_t aim_cps_source_box(const aim_ctx *ctx, const aim_density_source *src,
                                  const aim_cp_search_options *options, double lo[3], double hi[3])
{
    if (!src || !lo || !hi || aim_cps_check_source(src) != AIM_OK) return AIM_ERR_ARG;
    const double margin = (options && options->box_margin > 0.0) ? options->box_margin
        : aim_ctx_param_f64_or(ctx, "cp.box_margin", AIM_CPS_BOX_MARGIN);
    if (!isfinite(margin)) return AIM_ERR_ARG;
    for (int i = 0; i < 3; ++i) {
        double a = src->center_xyz[i], b = src->center_xyz[i];
        for (int32_t j = 1; j < src->n_centers; ++j) {
            const double x = src->center_xyz[3 * j + i];
            a = fmin(a, x);
            b = fmax(b, x);
        }
        lo[i] = a - margin;
        hi[i] = b + margin;
        if (!isfinite(lo[i]) || !isfinite(hi[i])) return AIM_ERR_RANGE;
    }
    return AIM_OK;
}

/* After the points that a run of seeds reached have been unfolded: the orbits that failed their check are searched at their
 * images, as seeds that start without being asked about (they are the points of an orbit that the group does not explain).
 * The points that this finds are representatives, and are not unfolded. */
static int32_t aim_cps_unfold_stage(aim_ctx *ctx, aim_cps_job *jb, const aim_cps_sym *sx, aim_cps_phash *oh, double *scratch,
                                    int32_t start_idx, aim_cps_list *list, aim_cps_seeds *ex, aim_cp_search_report *rep,
                                    aim_cps_ext *ext)
{
    if (!sx->active) return AIM_OK;
    int32_t rc = aim_cps_unfold_sym(jb, sx, oh, scratch, start_idx, list, ex, rep, ext);
    if (rc == AIM_OK && ex->n > 0) {
        const aim_int saved = jb->n_exempt;
        jb->n_exempt = ex->n;
        rc = aim_cps_run(ctx, jb, ex, list, scratch, rep, NULL, NULL);
        jb->n_exempt = saved;
    }
    ex->n = 0;
    return rc;
}

int32_t aim_cps_search_ext(
    aim_ctx *ctx,
    const aim_density_source *src,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report,
    aim_cps_ext *ext)
{
    if (ext) { /* the counts are results of this search: it sets them, from zero, whatever they held */
        ext->n_eval = 0;
        ext->n_seed_refused = 0;
        ext->n_face_refused = 0;
        ext->n_ops_used = 1;
        ext->n_orbits_unfolded = 0;
        ext->n_orbits_explicit = 0;
        ext->n_seeds_started = 0;
        ext->n_eval_seeds = 0;
        ext->n_eval_faces = 0;
        ext->n_eval_verify = 0;
        ext->n_eval_scan = 0;
        ext->n_axes_scanned = 0;
    }
    if (max_cps < 0 || (max_cps > 0 && !cps_out) || !report || aim_cps_check_source(src) != AIM_OK) {
        return AIM_ERR_ARG;
    }
    aim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    rep.rho_floor = (options && options->rho_floor > 0.0) ? options->rho_floor
        : aim_ctx_param_f64_or(ctx, "cp.rho_floor", AIM_CPS_RHO_FLOOR);
    int32_t max_rounds = (options && options->max_rounds > 0) ? options->max_rounds
        : (int32_t)aim_ctx_param_i64_or(ctx, "cp.max_rounds", AIM_CPS_MAX_ROUNDS);
    int32_t effective_max_cps = max_cps;
    if (ctx && aim_ctx_param_is_set_key(ctx, "cp.max_cps")) {
        int32_t param_cap = (int32_t)aim_ctx_param_i64_or(ctx, "cp.max_cps", 0);
        if (param_cap > 0 && param_cap < effective_max_cps) effective_max_cps = param_cap;
    }
    if (!isfinite(rep.rho_floor)) return AIM_ERR_ARG;
    memset(report, 0, sizeof(*report));

    aim_cps_job jb;
    memset(&jb, 0, sizeof(jb));
    jb.src = src;
    jb.ext = ext;
    jb.rho_floor = rep.rho_floor;
    jb.newton_iters = (int32_t)aim_ctx_param_i64_or(ctx, "cp.newton_iters", AIM_CPS_NEWTON_ITS);
    jb.step_tol = aim_ctx_param_f64_or(ctx, "cp.step_tol", AIM_CPS_STEP_TOL);
    jb.merge_dist = aim_ctx_param_f64_or(ctx, "cp.merge_dist", AIM_CPS_MERGE_DIST);
    jb.krawczyk_hw = aim_ctx_param_is_set_key(ctx, "cp.krawczyk_halfwidth")
        ? aim_ctx_param_f64_or(ctx, "cp.krawczyk_halfwidth", 1e-4) : 0.0;
    jb.eigen_tol = aim_ctx_param_f64_or(ctx, "cp.eigen_tol", 1e-10);
    int32_t box_rc = aim_cps_source_box(ctx, src, options, jb.lo, jb.hi);
    if (box_rc != AIM_OK) return box_rc;
    memcpy(rep.box_lo, jb.lo, sizeof(jb.lo));
    memcpy(rep.box_hi, jb.hi, sizeof(jb.hi));

    /* the group: the caller's, or the run's (the trivial group in report and off mode); the certificate of a source that
     * the run does not hold calls the density, and those calls are the search's */
    aim_sym_group sym_grp;
    int64_t n_cert_calls = 0;
    memset(&sym_grp, 0, sizeof(sym_grp));
    if (aim_cps_seed_thinning(ctx)) { /* without it the group plays no part: the search of --symmetry off */
        if (ext && ext->group) (void)aim_sym_group_copy(ext->group, &sym_grp);
        else (void)aim_sym_get_source_n(ctx, src, &sym_grp, &n_cert_calls);
        if (!(ext && ext->group && ext->group_sites_filtered)) {
            /* the images of the points found are points of the search: only operations that take the nuclei onto the nuclei */
            (void)aim_sym_group_filter_sites(ctx, &sym_grp, (int32_t)src->n_centers, src->center_xyz, "critical-point search");
        }
    }
    aim_cps_sym sx;
    int32_t rc = aim_cps_sym_init(&sx, &sym_grp, src);
    if (rc != AIM_OK) {
        aim_sym_group_free(&sym_grp);
        return rc;
    }
    if (ext) ext->n_ops_used = sx.active ? sx.grp.n_ops : 1;

    double *scratch = aim_cps_scratch(src);
    if (!scratch) { aim_cps_sym_free(&sx); return AIM_ERR_NOMEM; }
    aim_cps_list list = {NULL, NULL, NULL, 0, 0};
    aim_cps_seeds s = {NULL, 0, 0, 0};
    aim_cps_seeds ex = {NULL, 0, 0, 0};
    aim_cps_phash oh; /* one point of each orbit that the search has a representative of, in the fundamental domain */
    memset(&oh, 0, sizeof(oh));
    if (sx.active && aim_cps_phash_init(&oh, sx.match_tol) != AIM_OK) {
        aim_cps_sym_free(&sx);
        free(scratch);
        return AIM_ERR_NOMEM;
    }
    aim_int n_named = (aim_int)src->n_centers + (aim_int)src->n_extra_seeds;
    if (sx.active) aim_cps_geometry_seeds_sym(src, &sx, &s, &n_named);
    else aim_cps_geometry_seeds(src, &s);
    /* the axes of rotation, where the points that every operation of a subgroup fixes are looked for in one dimension */
    if (sx.active) {
        rc = aim_cps_axis_seeds_sym(src, &sx, &jb, scratch, &s, &rep, ext);
    }
    /* the nuclei and the caller's own seeds name places: the admit function is not asked about them */
    jb.n_exempt = n_named;
    aim_report_progress(ctx, "topology", 0.02, 0, max_rounds + 1, "seeding initial geometry");
    if (rc == AIM_OK) rc = aim_cps_run(ctx, &jb, &s, &list, scratch, &rep, &sx, &oh);
    if (rc == AIM_OK) rc = aim_cps_unfold_stage(ctx, &jb, &sx, &oh, scratch, 0, &list, &ex, &rep, ext);
    jb.n_exempt = 0;

    int32_t first_new = 0, quiet = 0, n_deg = 0, n_failed = 0, counts[4];
    /* Reserve the last rounds for checking new points found from the geometry frame. */
    int32_t frame_round = max_rounds > AIM_CPS_MIN_ROUNDS + AIM_CPS_QUIET_ROUNDS
                        ? max_rounds - AIM_CPS_QUIET_ROUNDS : AIM_CPS_MIN_ROUNDS;
    aim_int h_index = 1;
    aim_int batch = 1000 * (aim_int)((src->n_centers + 3) / 4);
    for (int32_t round = 1; rc == AIM_OK && round <= max_rounds; ++round) {
        s.n = 0;
        rc = sx.active ? aim_cps_graph_seeds_sym(src, &sx, &list, first_new, scratch, &s)
                       : aim_cps_graph_seeds(src, &list, first_new, scratch, &s);
        if (rc != AIM_OK) {
            rc = aim_cps_source_failure(&rep, rc);
            break;
        }
        for (aim_int k = 0; k < batch; ++k, ++h_index) {
            double hx = jb.lo[0] + (jb.hi[0] - jb.lo[0]) * aim_cps_halton(h_index, 2);
            double hy = jb.lo[1] + (jb.hi[1] - jb.lo[1]) * aim_cps_halton(h_index, 3);
            double hz = jb.lo[2] + (jb.hi[2] - jb.lo[2]) * aim_cps_halton(h_index, 5);
            double hp[3] = {hx, hy, hz};
            /* the box is filled in the fundamental domain only: the images of a point of the domain fill the rest */
            if (sx.active && !aim_cps_sym_in_domain(&sx, hp)) continue;
            aim_cps_push(&s, hx, hy, hz);
        }
        batch *= 2;
        first_new = list.n;
        rc = aim_cps_run(ctx, &jb, &s, &list, scratch, &rep, &sx, &oh);
        if (rc != AIM_OK) break;
        rc = aim_cps_unfold_stage(ctx, &jb, &sx, &oh, scratch, first_new, &list, &ex, &rep, ext);
        if (rc != AIM_OK) break;
        rep.rounds = round;
        aim_cps_count(&list, counts, &n_deg, &n_failed);
        if (ctx && ctx->progress_fn) {
            char pbuf[96];
            (void)snprintf(pbuf, sizeof(pbuf), "round %d/%d (%d CPs)", (int)round, (int)max_rounds, (int)list.n);
            aim_report_progress(ctx, "topology",
                                0.08 + 0.72 * ((double)round / (double)(max_rounds > 0 ? max_rounds : 1)),
                                round, max_rounds, pbuf);
        }
        if (round == frame_round && n_deg == 0 &&
            (list.n > first_new || counts[0] - counts[1] + counts[2] - counts[3] != 1)) {
            int32_t pre_frame = list.n;
            s.n = 0;
            aim_cps_frame_seeds(&jb, &list, &s);
            if (sx.active) aim_cps_sym_dedupe_seeds(&sx, &s, 0);
            rc = aim_cps_run(ctx, &jb, &s, &list, scratch, &rep, &sx, &oh);
            if (rc != AIM_OK) break;
            rc = aim_cps_unfold_stage(ctx, &jb, &sx, &oh, scratch, pre_frame, &list, &ex, &rep, ext);
            if (rc != AIM_OK) break;
            aim_cps_count(&list, counts, &n_deg, &n_failed);
        }
        rep.n_new_last_round = 0;
        for (int32_t j = first_new; j < list.n; ++j) {
            if (list.cp[j].type != AIM_CP_DEGENERATE) ++rep.n_new_last_round;
        }
        quiet = (rep.n_new_last_round == 0) ? quiet + 1 : 0;
        /* The sum only decides how long to keep looking; it never adds, drops or reclassifies a point */
        if (round >= AIM_CPS_MIN_ROUNDS && quiet >= AIM_CPS_QUIET_ROUNDS &&
            counts[0] - counts[1] + counts[2] - counts[3] == 1) {
            break;
        }
        if (ext && ext->stop_on_sum && round >= AIM_CPS_MIN_ROUNDS && counts[0] - counts[1] + counts[2] - counts[3] != 1) break;
    }
    if (rc == AIM_OK) {
        aim_report_progress(ctx, "topology", 0.85, max_rounds, max_rounds + 1, "checking box faces");
        const double before_faces = scratch[AIM_CPS_NCALL(src)];
        rc = sx.active ? aim_cps_box_faces_sym(src, &sx, jb.lo, jb.hi, scratch, &rep.box_face_rho_max, ext)
                       : aim_cps_box_faces(src, jb.lo, jb.hi, scratch, &rep.box_face_rho_max, ext);
        if (ext) ext->n_eval_faces += (int64_t)(scratch[AIM_CPS_NCALL(src)] - before_faces);
        if (rc != AIM_OK) rc = aim_cps_source_failure(&rep, rc);
    }
    int32_t n_regions = 0;
    aim_cps_count(&list, counts, &n_deg, &n_failed);
    if (rc == AIM_OK && counts[0] > 1) {
        aim_report_progress(ctx, "topology", 0.92, max_rounds, max_rounds + 1, "checking connectivity");
        double *ball = (double *)malloc((size_t)list.n * sizeof(double));
        int32_t *work = (int32_t *)malloc(6u * (size_t)list.n * sizeof(int32_t)), n_open = 0;
        if (!ball || !work) {
            rc = AIM_ERR_NOMEM;
        } else {
            rc = aim_cps_regions(src, rep.rho_floor, list.n, list.cp, jb.lo, jb.hi, scratch, ball, work,
                                   work + 3 * (aim_int)list.n, &n_regions, &n_open, &list, &sx);
            if (rc != AIM_OK) rc = aim_cps_source_failure(&rep, rc);
        }
        free(ball);
        free(work);
    }
    if (ext) ext->n_eval += (int64_t)scratch[AIM_CPS_NCALL(src)] + n_cert_calls;
    free(s.xyz);
    free(ex.xyz);
    free(scratch);
    aim_cps_phash_free(&oh);
    if (rc != AIM_OK) {
        aim_cps_list_free(&list);
        aim_cps_sym_free(&sx);
        if (rep.status_flags & AIM_CPS_SOURCE_FAILED) {
            report->status_flags = rep.status_flags;
            report->source_status = rep.source_status;
        }
        return rc;
    }

    aim_cps_count(&list, counts, &n_deg, &n_failed);
    memcpy(rep.counts_nbrc, counts, sizeof(counts));
    rep.euler = counts[0] - counts[1] + counts[2] - counts[3];
    rep.n_found = list.n - n_deg;
    rep.n_degenerate = n_deg;
    rep.n_local_test_failed = n_failed;
    int32_t *written = (ext && ext->out_rep && ext->out_op && list.n > 0) ? (int32_t *)malloc((size_t)list.n * sizeof(int32_t)) : NULL;
    for (int32_t j = 0; j < list.n && rep.n_written < effective_max_cps; ++j) {
        if (written) written[j] = -1;
        if (list.cp[j].type != AIM_CP_DEGENERATE) {
            if (written) written[j] = rep.n_written;
            cps_out[rep.n_written++] = list.cp[j];
        }
    }
    if (written) { /* who is an image of whom, in the order of the points written */
        for (int32_t j = 0; j < list.n; ++j) {
            const int32_t k = written[j];
            if (k < 0 || k >= ext->out_cap) continue;
            const int32_t r = written[list.rep[j]];
            ext->out_rep[k] = (r >= 0) ? r : k;
            ext->out_op[k] = (r >= 0) ? list.op[j] : 0;
        }
        free(written);
    }
    aim_cps_list_free(&list);
    aim_cps_sym_free(&sx);
    if (rep.euler != 1) rep.status_flags |= AIM_CPS_PH_MISMATCH;
    if (rep.n_written < rep.n_found) rep.status_flags |= AIM_CPS_TRUNCATED;
    if (rep.n_degenerate > 0) rep.status_flags |= AIM_CPS_DEGENERATE_POINTS;
    if (rep.n_local_test_failed > 0) rep.status_flags |= AIM_CPS_LOCAL_TEST_FAILED;
    if (rep.n_new_last_round > 0) rep.status_flags |= AIM_CPS_STILL_FINDING;
    if (rep.n_below_floor > 0) rep.status_flags |= AIM_CPS_BELOW_FLOOR_ZEROS;
    if (rep.box_face_rho_max >= rep.rho_floor) rep.status_flags |= AIM_CPS_DENSITY_AT_BOX;
    if (n_regions > 1) rep.status_flags |= AIM_CPS_SEPARATE_REGIONS;
    memcpy(report, &rep, sizeof(rep));
    if (rep.status_flags & AIM_CPS_TRUNCATED) return AIM_ERR_RANGE;
    if (rep.status_flags & AIM_CPS_PH_MISMATCH) return AIM_ERR_CONVERGE;
    return AIM_OK;
}

int32_t aim_search_critical_points_source(
    aim_ctx *ctx,
    const aim_density_source *src,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report)
{
    return aim_cps_search_ext(ctx, src, options, max_cps, cps_out, report, NULL);
}

typedef struct aim_cps_bounded_source {
    const aim_density_source *base;
    double source_lo[3];
    double source_hi[3];
    double cp_lo[3];
    double cp_hi[3];
} aim_cps_bounded_source;

static int aim_cps_point_in_box(const double xyz[3], const double lo[3], const double hi[3])
{
    if (!xyz || !lo || !hi) return 0;
    for (int i = 0; i < 3; ++i) {
        if (!isfinite(xyz[i]) || xyz[i] < lo[i] || xyz[i] > hi[i]) return 0;
    }
    return 1;
}

static int32_t aim_cps_bounded_source_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch,
                                            double *rho, double grad[3], double hess[9])
{
    const aim_cps_bounded_source *bounded = (const aim_cps_bounded_source *)user;
    if (!bounded || !bounded->base || !aim_cps_point_in_box(xyz, bounded->source_lo, bounded->source_hi))
        return AIM_ERR_RANGE;
    return bounded->base->eval(bounded->base->user, xyz, deriv_order, scratch, rho, grad, hess);
}

static int32_t aim_cps_bounded_seed_admit(void *user, const double xyz[3])
{
    const aim_cps_bounded_source *bounded = (const aim_cps_bounded_source *)user;
    return bounded && aim_cps_point_in_box(xyz, bounded->cp_lo, bounded->cp_hi) &&
           aim_cps_point_in_box(xyz, bounded->source_lo, bounded->source_hi);
}

int32_t aim_search_critical_points_bounded_source(
    aim_ctx *ctx,
    const aim_density_source *src,
    const double source_lo[3],
    const double source_hi[3],
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report)
{
    if (!report) return AIM_ERR_ARG;
    memset(report, 0, sizeof(*report));
    if (max_cps < 0 || (max_cps > 0 && !cps_out) || !source_lo || !source_hi || aim_cps_check_source(src) != AIM_OK)
        return AIM_ERR_ARG;

    aim_cps_bounded_source bounded;
    memset(&bounded, 0, sizeof(bounded));
    bounded.base = src;
    int32_t rc = aim_cps_source_box(ctx, src, options, bounded.cp_lo, bounded.cp_hi);
    if (rc != AIM_OK) return rc;
    for (int i = 0; i < 3; ++i) {
        if (!isfinite(source_lo[i]) || !isfinite(source_hi[i]) || source_lo[i] > source_hi[i]) return AIM_ERR_ARG;
        if (bounded.cp_lo[i] < source_lo[i] || bounded.cp_hi[i] > source_hi[i]) return AIM_ERR_RANGE;
        bounded.source_lo[i] = source_lo[i];
        bounded.source_hi[i] = source_hi[i];
    }

    /* Centres and caller-named seeds are exempt from aim_cps_ext.admit, so reject them before any callback. */
    const aim_int n_centres = (aim_int)src->n_centers;
    const aim_int n_named = n_centres + (aim_int)src->n_extra_seeds;
    for (aim_int i = 0; i < n_named; ++i) {
        const double *xyz = i < n_centres ? &src->center_xyz[3 * (size_t)i]
                                           : &src->extra_seed_xyz[3 * (size_t)(i - n_centres)];
        if (!aim_cps_point_in_box(xyz, bounded.cp_lo, bounded.cp_hi) ||
            !aim_cps_point_in_box(xyz, bounded.source_lo, bounded.source_hi)) return AIM_ERR_RANGE;
    }

    aim_density_source guarded = *src;
    guarded.eval = aim_cps_bounded_source_eval;
    guarded.user = &bounded;
    aim_cps_ext ext;
    memset(&ext, 0, sizeof(ext));
    ext.admit = aim_cps_bounded_seed_admit;
    ext.admit_user = &bounded;
    return aim_cps_search_ext(ctx, &guarded, options, max_cps, cps_out, report, &ext);
}

/* The aim_wfn density as a source */
static int32_t aim_cps_wfn_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch, double *rho,
                                  double grad[3], double hess[9])
{
    aim_eval_density_point_buf((const aim_wfn *)user, xyz, deriv_order, scratch, rho, grad, hess, NULL, NULL, NULL);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_cps_refine_certify_source(
    const aim_density_source *src, const double *seed_xyz, double krawczyk_box_halfwidth, aim_cp *cp_out)
{
    if (!src || !src->eval || !seed_xyz || !cp_out || !isfinite(krawczyk_box_halfwidth)) return AIM_ERR_ARG;
    double *scratch = aim_cps_scratch(src);
    if (!scratch) return AIM_ERR_NOMEM;

    double x[3] = {seed_xyz[0], seed_xyz[1], seed_xyz[2]};
    double rho = 0.0, g[3] = {0.0}, H[9] = {0.0}, s[3];
    int32_t eval_rc = AIM_OK;
    for (int it = 0; it < 35; ++it) {
        eval_rc = src->eval(src->user, x, 2, scratch, &rho, g, H);
        if (eval_rc != AIM_OK) {
            if (it == 0) { free(scratch); return eval_rc; }
            break;
        }
        if (!aim_newton_step3(H, g, s)) break;
        double len = sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
        if (!(len >= 1e-12) || !isfinite(len)) break;
        double sc = (len > 0.25) ? 0.25 / len : 1.0;
        for (int i = 0; i < 3; ++i) x[i] += sc * s[i];
    }
    /* converged: the Newton step left at the final point is small, a test independent of the density's magnitude */
    eval_rc = src->eval(src->user, x, 2, scratch, &rho, g, H);
    if (eval_rc != AIM_OK) {
        free(scratch);
        return eval_rc;
    }
    int converged = aim_cps_exact_flat_root(rho, g, H) ||
                    (aim_newton_step3(H, g, s) &&
                     sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]) < AIM_CPS_STEP_TOL);
    aim_cp cp;
    memset(&cp, 0, sizeof(cp));
    int32_t rc = aim_cps_describe(src, x, (krawczyk_box_halfwidth > 0.0) ? krawczyk_box_halfwidth : 1e-4, 1e-10,
                                  scratch, &cp);
    free(scratch);
    if (rc != AIM_OK) return rc;
    if (!converged) {
        cp.local_test_passed = 0;
        cp.krawczyk_radius = -1.0;
    }
    *cp_out = cp;
    return converged ? AIM_OK : AIM_ERR_CONVERGE;
}

int32_t aim_refine_and_certify_cp(
    const aim_wfn *wfn, const double *seed_xyz, double krawczyk_box_halfwidth, aim_cp *cp_out)
{
    if (!wfn || !seed_xyz || !cp_out || !isfinite(krawczyk_box_halfwidth)) return AIM_ERR_ARG;
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = aim_cps_wfn_eval;
    src.user = (void *)wfn; /* the callback only reads it */
    src.n_scratch = 10 * (aim_int)wfn->nao;
    return aim_cps_refine_certify_source(&src, seed_xyz, krawczyk_box_halfwidth, cp_out);
}

int32_t aim_certify_cp_flat(
    const aim_wfn *wfn, const double *seed_xyz, double krawczyk_box_halfwidth, double *out_buf14)
{
    if (!out_buf14) return AIM_ERR_ARG;
    aim_cp cp;
    int32_t rc = aim_refine_and_certify_cp(wfn, seed_xyz, krawczyk_box_halfwidth, &cp);
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE) return rc;
    const double v[14] = {cp.xyz[0], cp.xyz[1], cp.xyz[2], cp.rho, cp.grad_norm, cp.hess_eig[0], cp.hess_eig[1],
                          cp.hess_eig[2], cp.laplacian, cp.krawczyk_radius, (double)cp.rank, (double)cp.signature,
                          (double)cp.type, (double)cp.local_test_passed};
    memcpy(out_buf14, v, sizeof(v));
    return rc;
}

int32_t aim_cps_search_wfn_ext(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report,
    aim_cps_ext *ext)
{
    if (!wfn || wfn->n_atoms < 1) return AIM_ERR_ARG;
    double *att = (double *)malloc((size_t)(3 * wfn->n_atoms) * sizeof(double));
    double *cap = (double *)malloc((size_t)wfn->n_atoms * sizeof(double));
    if (!att || !cap) {
        free(att);
        free(cap);
        return AIM_ERR_NOMEM;
    }
    aim_cps_ext local;
    aim_cps_ext *x = ext;
    if (!x) {
        memset(&local, 0, sizeof(local));
        x = &local;
    }
    const aim_sym_group *saved_group = x->group;
    const int32_t saved_filtered = x->group_sites_filtered;
    /* The group first: the density maxima near the nuclei are looked for at one nucleus of each orbit and carried to the
     * others by the group. The state of the run holds the group (a library call outside a run certifies the wavefunction). */
    aim_sym_group grp;
    memset(&grp, 0, sizeof(grp));
    if (aim_cps_seed_thinning(ctx)) { /* without it the ascents are made at every nucleus and the search has no group */
        if (x->group) (void)aim_sym_group_copy(x->group, &grp);
        else (void)aim_sym_get_wfn(ctx, wfn, &grp);
        if (!(x->group && x->group_sites_filtered)) {
            (void)aim_sym_group_filter_sites(ctx, &grp, wfn->n_atoms, wfn->atom_xyz, "critical-point search");
        }
    }
    aim_sym_orbits orb;
    uint8_t *only = NULL;
    memset(&orb, 0, sizeof(orb));
    if (grp.n_ops > 1 && aim_sym_build_orbits(&grp, wfn->n_atoms, wfn->atom_xyz, 0.0, &orb) == AIM_OK) {
        only = (uint8_t *)calloc((size_t)wfn->n_atoms, sizeof(uint8_t));
        if (only) {
            for (int32_t a = 0; a < wfn->n_atoms; ++a) only[a] = (uint8_t)(orb.site_rep[a] == a);
        }
    }
    x->n_eval_attractors = 0;
    /* density maxima near the nuclei (off the nucleus for hydrogen) are good seeds */
    aim_find_basin_attractors_sel(wfn, only, att, cap, &x->n_eval_attractors);
    if (only) {
        for (int32_t b = 0; b < wfn->n_atoms; ++b) {
            if (only[b]) continue;
            aim_sym_apply_point(&grp.ops[orb.site_rep_op[b]], grp.com, &att[3 * orb.site_rep[b]], &att[3 * b]);
        }
    }
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = aim_cps_wfn_eval;
    src.user = (void *)wfn; /* the callback only reads it */
    src.n_scratch = 10 * (aim_int)wfn->nao;
    src.n_centers = wfn->n_atoms;
    src.center_xyz = wfn->atom_xyz;
    src.n_extra_seeds = wfn->n_atoms;
    src.extra_seed_xyz = att;
    src.n_mirror_planes = wfn->n_mirror_planes;
    src.mirror_point = wfn->mirror_cbar;
    src.mirror_normals = &wfn->mirror_normals[0][0];
    x->group = &grp;
    x->group_sites_filtered = 1;
    int32_t rc = aim_cps_search_ext(ctx, &src, options, max_cps, cps_out, report, x);
    x->group = saved_group;
    x->group_sites_filtered = saved_filtered;
    aim_sym_orbits_free(&orb);
    aim_sym_group_free(&grp);
    free(only);
    free(att);
    free(cap);
    return rc;
}

int32_t aim_search_critical_points(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    const aim_cp_search_options *options,
    int32_t max_cps,
    aim_cp *cps_out,
    aim_cp_search_report *report)
{
    return aim_cps_search_wfn_ext(ctx, wfn, options, max_cps, cps_out, report, NULL);
}

int32_t aim_search_critical_points_flat(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    double rho_floor,
    double box_margin,
    int32_t max_rounds,
    int32_t max_cps,
    double *cps_out14,
    double *report_out20)
{
    if (max_cps < 0 || (max_cps > 0 && !cps_out14) || !report_out20) return AIM_ERR_ARG;
    aim_cp *cps = (aim_cp *)calloc((size_t)max_cps + 1, sizeof(aim_cp));
    if (!cps) return AIM_ERR_NOMEM;
    aim_cp_search_options opt = {rho_floor, box_margin, max_rounds, 0};
    aim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = aim_search_critical_points(ctx, wfn, &opt, max_cps, cps, &rep);
    if (rc == AIM_OK || rc == AIM_ERR_CONVERGE || rc == AIM_ERR_RANGE) {
        for (int32_t j = 0; j < rep.n_written; ++j) {
            const aim_cp *p = &cps[j];
            double v[14] = {p->xyz[0], p->xyz[1], p->xyz[2], p->rho, p->grad_norm, p->hess_eig[0], p->hess_eig[1],
                            p->hess_eig[2], p->laplacian, p->krawczyk_radius, (double)p->rank, (double)p->signature,
                            (double)p->type, (double)p->local_test_passed};
            memcpy(&cps_out14[14 * j], v, sizeof(v));
        }
        double r[20] = {(double)rep.status_flags, (double)rep.n_found, (double)rep.n_written,
                        (double)rep.counts_nbrc[0], (double)rep.counts_nbrc[1], (double)rep.counts_nbrc[2],
                        (double)rep.counts_nbrc[3], (double)rep.euler, (double)rep.n_degenerate,
                        (double)rep.n_local_test_failed, (double)rep.rounds, (double)rep.n_new_last_round,
                        (double)rep.n_seeds, (double)rep.n_unconverged, (double)rep.n_left_region,
                        (double)rep.n_below_floor, rep.rho_floor, rep.box_lo[0], rep.box_hi[0], rep.box_face_rho_max};
        memcpy(report_out20, r, sizeof(r));
    }
    free(cps);
    return rc;
}

int32_t aim_cp_regions(
    const aim_wfn *wfn,
    double rho_floor,
    int32_t n_cps,
    const aim_cp *cps,
    int32_t *region_out,
    int32_t *n_regions_out)
{
    if (!wfn || wfn->n_atoms < 1 || n_cps < 0 || (n_cps > 0 && (!cps || !region_out)) || !n_regions_out ||
        !isfinite(rho_floor)) {
        return AIM_ERR_ARG;
    }
    for (int32_t a = 0; a < n_cps; ++a) {
        if (!aim_coords_ok(cps[a].xyz, 3) || !isfinite(cps[a].rho)) {
            return AIM_ERR_ARG;
        }
        for (int32_t b = 0; b < a; ++b) {
            double dx = cps[a].xyz[0] - cps[b].xyz[0];
            double dy = cps[a].xyz[1] - cps[b].xyz[1];
            double dz = cps[a].xyz[2] - cps[b].xyz[2];
            if (!(dx * dx + dy * dy + dz * dz >= AIM_CPS_MERGE_DIST * AIM_CPS_MERGE_DIST)) {
                return AIM_ERR_ARG;
            }
        }
    }
    if (n_cps == 0) {
        *n_regions_out = 0;
        return AIM_OK;
    }
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = aim_cps_wfn_eval;
    src.user = (void *)wfn; /* the callback only reads it */
    src.n_scratch = 10 * (aim_int)wfn->nao;
    src.n_centers = wfn->n_atoms;
    src.center_xyz = wfn->atom_xyz;
    double *scratch = aim_cps_scratch(&src);
    double *ball = (double *)malloc((size_t)n_cps * sizeof(double));
    int32_t *work = (int32_t *)malloc(6u * (size_t)n_cps * sizeof(int32_t));
    int32_t rc = (scratch && ball && work) ? AIM_OK : AIM_ERR_NOMEM;
    int32_t n_regions = 0, n_open = 0;
    if (rc == AIM_OK) {
        const double lo[3] = {-1e300, -1e300, -1e300}, hi[3] = {1e300, 1e300, 1e300};
        rc = aim_cps_regions(&src, (rho_floor > 0.0) ? rho_floor : AIM_CPS_RHO_FLOOR, n_cps, cps, lo, hi, scratch,
                               ball, work, work + 3 * (aim_int)n_cps, &n_regions, &n_open, NULL, NULL);
    }
    if (rc == AIM_OK) {
        memcpy(region_out, work + 3 * (aim_int)n_cps, (size_t)n_cps * sizeof(int32_t));
        *n_regions_out = n_regions;
        if (n_open > 0) rc = AIM_ERR_CONVERGE;
    }
    free(scratch);
    free(ball);
    free(work);
    return rc;
}

int32_t aim_find_critical_points(
    aim_ctx *ctx,
    const aim_wfn *wfn,
    int32_t max_cps,
    aim_cp *cps_out,
    int32_t *counts_nbrc_out,
    int32_t *euler_out)
{
    if (!wfn || max_cps <= 0 || !cps_out) return AIM_ERR_ARG;
    aim_cp_search_report rep;
    memset(&rep, 0, sizeof(rep));
    int32_t rc = aim_search_critical_points(ctx, wfn, NULL, max_cps, cps_out, &rep);
    if (rc != AIM_OK && rc != AIM_ERR_CONVERGE && rc != AIM_ERR_RANGE) return rc;
    if (counts_nbrc_out) memcpy(counts_nbrc_out, rep.counts_nbrc, 4 * sizeof(int32_t));
    if (euler_out) *euler_out = rep.euler;
    return rep.n_written;
}

/* Newton on the density from one seed, as the search runs it, for the multipole-approximate-density-seeded search */
AIM_INTERNAL int32_t aim_cps_refine_point(const aim_density_source *src, double rho_floor, const double lo[3],
                                              const double hi[3], const double seed[3], double *scratch,
                                              double xyz_out[3], int64_t *n_eval, int32_t *source_status)
{
    if (source_status) *source_status = 0;
    aim_cps_job jb;
    aim_cps_hit hit;
    memset(&jb, 0, sizeof(jb));
    memset(&hit, 0, sizeof(hit));
    jb.src = src;
    jb.rho_floor = rho_floor;
    memcpy(jb.lo, lo, sizeof(jb.lo));
    memcpy(jb.hi, hi, sizeof(jb.hi));
    const double before = scratch[AIM_CPS_NCALL(src)];
    aim_cps_newton(&jb, seed, scratch, &hit);
    if (n_eval) *n_eval += (int64_t)(scratch[AIM_CPS_NCALL(src)] - before);
    if (hit.state == AIM_CPS_FAILED) { /* the only failure in this routine is that of the density callback */
        if (source_status) *source_status = hit.code;
        return -1;
    }
    if (hit.state == AIM_CPS_CONVERGED || hit.state == AIM_CPS_FLAT_ROOT) {
        memcpy(xyz_out, hit.xyz, 3 * sizeof(double));
        return 1;
    }
    return 0;
}

/* -------------------------------------------------------------------------
 * 4D Spacetime Critical Points (grad_4 rho = 0, H_(4), continuity residual)
 * ------------------------------------------------------------------------- */

typedef struct aim_st_traj {
    int32_t                         n_frames;
    int32_t                         is_4c;
    const aim_wfn * const        *frames_wfn;
    const aim_wfx_4c_density * const *frames_4c;
    const double                   *times_au;
    double                         *t_owned;
    double                         *buf_vals;   /* [10 * n_frames] */
    double                         *buf_coef;   /* [10 * 4 * n_frames] */
    double                         *buf_cur;    /* [4 * n_frames] = jx, jy, jz, div_j */
    double                         *ao_scratch; /* shared scratch per thread */
} aim_st_traj;

static void aim_st_traj_free(aim_st_traj *tr)
{
    if (!tr) return;
    free(tr->t_owned);
    free(tr->buf_vals);
    free(tr->buf_coef);
    free(tr->buf_cur);
    free(tr->ao_scratch);
    memset(tr, 0, sizeof(*tr));
}

static int32_t aim_st_traj_init(
    aim_st_traj *tr,
    int32_t n_frames,
    int32_t is_4c,
    const aim_wfn * const *frames_wfn,
    const aim_wfx_4c_density * const *frames_4c,
    const double *times_au)
{
    memset(tr, 0, sizeof(*tr));
    if (n_frames < 2 || (!is_4c && !frames_wfn) || (is_4c && !frames_4c)) return AIM_ERR_ARG;
    tr->n_frames = n_frames;
    tr->is_4c = is_4c;
    tr->frames_wfn = frames_wfn;
    tr->frames_4c = frames_4c;
    tr->t_owned = (double *)malloc((size_t)n_frames * sizeof(double));
    tr->buf_vals = (double *)malloc(10u * (size_t)n_frames * sizeof(double));
    tr->buf_coef = (double *)malloc(40u * (size_t)n_frames * sizeof(double));
    tr->buf_cur = (double *)malloc(4u * (size_t)n_frames * sizeof(double));
    if (!tr->t_owned || !tr->buf_vals || !tr->buf_coef || !tr->buf_cur) {
        aim_st_traj_free(tr);
        return AIM_ERR_NOMEM;
    }

    size_t max_scr = 1u;
    for (int32_t k = 0; k < n_frames; ++k) {
        if (!is_4c) {
            if (!frames_wfn[k] || frames_wfn[k]->n_atoms < 1) {
                aim_st_traj_free(tr);
                return AIM_ERR_ARG;
            }
            size_t need = 10u * (size_t)(frames_wfn[k]->nao > 0 ? frames_wfn[k]->nao : 1);
            if (need > max_scr) max_scr = need;
            if (times_au) {
                tr->t_owned[k] = times_au[k];
            } else {
                aim_wfx_frame_meta meta;
                if (aim_wfn_get_frame_meta(frames_wfn[k], &meta, NULL) != AIM_OK) {
                    aim_st_traj_free(tr);
                    return AIM_ERR_ARG;
                }
                tr->t_owned[k] = meta.time_au;
            }
        } else {
            if (!frames_4c[k] || frames_4c[k]->n_atoms < 1) {
                aim_st_traj_free(tr);
                return AIM_ERR_ARG;
            }
            aim_density_source src4;
            if (aim_wfx_4c_density_as_source(frames_4c[k], &src4) != AIM_OK) {
                aim_st_traj_free(tr);
                return AIM_ERR_ARG;
            }
            size_t need = (size_t)(src4.n_scratch > 0 ? src4.n_scratch : 1);
            if (need > max_scr) max_scr = need;
            tr->t_owned[k] = times_au ? times_au[k] : (double)k;
        }
        if (!isfinite(tr->t_owned[k]) || (k > 0 && !(tr->t_owned[k] > tr->t_owned[k - 1]))) {
            aim_st_traj_free(tr);
            return AIM_ERR_ARG;
        }
    }
    tr->times_au = tr->t_owned;
    tr->ao_scratch = (double *)malloc(max_scr * sizeof(double));
    if (!tr->ao_scratch) {
        aim_st_traj_free(tr);
        return AIM_ERR_NOMEM;
    }
    return AIM_OK;
}

static int32_t aim_st_eval_tx(
    aim_st_traj *tr,
    const double tx[4],
    double eig_tol,
    int with_current,
    aim_spacetime_cp *out)
{
    const int32_t K = tr->n_frames;
    const double t = tx[0];
    const double xyz[3] = {tx[1], tx[2], tx[3]};
    if (!aim_all_finite(tx, 4) || !aim_coords_ok(xyz, 3)) return AIM_ERR_ARG;

    for (int32_t k = 0; k < K; ++k) {
        double rho = 0.0, g[3] = {0.0, 0.0, 0.0}, H[9] = {0.0};
        if (!tr->is_4c) {
            aim_eval_density_point_buf(tr->frames_wfn[k], xyz, 2, tr->ao_scratch, &rho, g, H, NULL, NULL, NULL);
        } else {
            aim_density_source src4;
            int32_t rc = aim_wfx_4c_density_as_source(tr->frames_4c[k], &src4);
            if (rc != AIM_OK) return rc;
            rc = src4.eval(src4.user, xyz, 2, tr->ao_scratch, &rho, g, H);
            if (rc != AIM_OK) return rc;
        }
        if (!isfinite(rho) || !aim_all_finite(g, 3) || !aim_all_finite(H, 9)) return AIM_ERR_RANGE;
        tr->buf_vals[0 * K + k] = rho;
        tr->buf_vals[1 * K + k] = g[0];
        tr->buf_vals[2 * K + k] = g[1];
        tr->buf_vals[3 * K + k] = g[2];
        tr->buf_vals[4 * K + k] = H[0];
        tr->buf_vals[5 * K + k] = H[1];
        tr->buf_vals[6 * K + k] = H[2];
        tr->buf_vals[7 * K + k] = H[4];
        tr->buf_vals[8 * K + k] = H[5];
        tr->buf_vals[9 * K + k] = H[8];
    }

    double val[10], d1[10], d2[10];
    for (int ch = 0; ch < 10; ++ch) {
        int32_t rc = aim_spline1d_fit(K, tr->times_au, tr->buf_vals + ch * K, tr->buf_coef + 4 * ch * K);
        if (rc != AIM_OK) return rc;
        aim_spline1d_eval(K, tr->times_au, tr->buf_coef + 4 * ch * K, t, &val[ch], &d1[ch], &d2[ch]);
    }

    memset(out, 0, sizeof(*out));
    for (int i = 0; i < 4; ++i) out->tx[i] = tx[i];
    out->rho = val[0];
    out->grad4[0] = d1[0];
    out->grad4[1] = val[1];
    out->grad4[2] = val[2];
    out->grad4[3] = val[3];
    out->hess4[0]  = d2[0];
    out->hess4[1]  = out->hess4[4]  = d1[1];
    out->hess4[2]  = out->hess4[8]  = d1[2];
    out->hess4[3]  = out->hess4[12] = d1[3];
    out->hess4[5]  = val[4];
    out->hess4[6]  = out->hess4[9]  = val[5];
    out->hess4[7]  = out->hess4[13] = val[6];
    out->hess4[10] = val[7];
    out->hess4[11] = out->hess4[14] = val[8];
    out->hess4[15] = val[9];

    aim_jacobi_sym(4, out->hess4, out->eig4, NULL);
    int32_t rank_sig[2] = {0, 0};
    int32_t s_rc = aim_spacetime_sylvester_4d(out->hess4, eig_tol, rank_sig);
    out->rank = rank_sig[0];
    out->signature = rank_sig[1];
    if (s_rc == AIM_OK && out->rank == 4) {
        if (out->signature == -4) out->type = AIM_STCP_MAXIMUM;
        else if (out->signature == -2) out->type = AIM_STCP_SADDLE_1;
        else if (out->signature == 0) out->type = AIM_STCP_SADDLE_2;
        else if (out->signature == 2) out->type = AIM_STCP_SADDLE_3;
        else if (out->signature == 4) out->type = AIM_STCP_MINIMUM;
        else out->type = AIM_STCP_DEGENERATE;
    } else {
        out->type = AIM_STCP_DEGENERATE;
    }

    if (with_current) {
        for (int32_t k = 0; k < K; ++k) {
            double j3[3] = {0.0, 0.0, 0.0}, dj = 0.0;
            int32_t rc = tr->is_4c
                ? aim_wfx_4c_density_eval_current_div(tr->frames_4c[k], xyz, j3, &dj)
                : aim_eval_wfn_current_point(tr->frames_wfn[k], tr->times_au[k], xyz, tr->ao_scratch,
                                               NULL, NULL, j3, &dj);
            if (rc != AIM_OK) return rc;
            tr->buf_cur[0 * K + k] = j3[0];
            tr->buf_cur[1 * K + k] = j3[1];
            tr->buf_cur[2 * K + k] = j3[2];
            tr->buf_cur[3 * K + k] = dj;
        }
        double cvals[4];
        for (int ch = 0; ch < 4; ++ch) {
            int32_t rc = aim_spline1d_fit(K, tr->times_au, tr->buf_cur + ch * K, tr->buf_coef + 4 * ch * K);
            if (rc != AIM_OK) return rc;
            aim_spline1d_eval(K, tr->times_au, tr->buf_coef + 4 * ch * K, t, &cvals[ch], NULL, NULL);
        }
        out->current3[0] = cvals[0];
        out->current3[1] = cvals[1];
        out->current3[2] = cvals[2];
        out->div_current = cvals[3];
        out->continuity_residual = out->grad4[0] + out->div_current;
    }
    return AIM_OK;
}

static int aim_st_newton(
    aim_st_traj *tr,
    const double seed_tx[4],
    double rho_floor,
    double grad4_tol,
    double step_tol,
    double eig_tol,
    int32_t max_newton,
    const double lo4[4],
    const double hi4[4],
    int32_t n_centers,
    const double *center_xyz,
    aim_spacetime_cp *out)
{
    double tx[4] = {seed_tx[0], seed_tx[1], seed_tx[2], seed_tx[3]};
    aim_spacetime_cp cur;
    const double t_span = hi4[0] - lo4[0];
    int n_small = 0;
    for (int32_t it = 0; it < max_newton; ++it) {
        if (aim_st_eval_tx(tr, tx, eig_tol, 0, &cur) != AIM_OK) return 0;
        if (it == 0 && !(cur.rho >= 0.1 * rho_floor)) return 0;
        if (!(cur.rho >= 1e-2 * rho_floor)) return 0;
        double gnorm = 0.0;
        for (int i = 0; i < 4; ++i) gnorm = fmax(gnorm, fabs(cur.grad4[i]));
        if (gnorm <= grad4_tol && n_small >= 1) {
            if (cur.rho < rho_floor) return 0;
            return (aim_st_eval_tx(tr, tx, eig_tol, 1, out) == AIM_OK) ? 1 : 0;
        }
        double rhs[4] = {-cur.grad4[0], -cur.grad4[1], -cur.grad4[2], -cur.grad4[3]};
        double s[4] = {0.0, 0.0, 0.0, 0.0};
        if (!aim_solve_linear4x4(cur.hess4, rhs, s)) {
            double H_reg[16];
            memcpy(H_reg, cur.hess4, sizeof(H_reg));
            for (int d = 0; d < 4; ++d) {
                double mag = fabs(H_reg[5 * d]);
                H_reg[5 * d] += (mag > 0.0 ? 1e-4 * mag : 1e-4) * (H_reg[5 * d] >= 0.0 ? 1.0 : -1.0);
            }
            if (!aim_solve_linear4x4(H_reg, rhs, s)) return 0;
        }
        double s_len3 = sqrt(s[1] * s[1] + s[2] * s[2] + s[3] * s[3]);
        double s_max = fmax(fabs(s[0]), s_len3);
        if (!isfinite(s_max)) return 0;
        if (s_max <= step_tol && gnorm <= fmax(10.0 * grad4_tol, 1e-7)) {
            n_small++;
        } else {
            n_small = 0;
        }
        double dn = 1e30;
        for (int32_t a = 0; a < n_centers; ++a) {
            const double *R = center_xyz + 3 * a;
            double d = sqrt((tx[1] - R[0]) * (tx[1] - R[0]) + (tx[2] - R[1]) * (tx[2] - R[1]) +
                            (tx[3] - R[2]) * (tx[3] - R[2]));
            if (d < dn) dn = d;
        }
        double trust_r = fmin(0.35, fmax(0.015, 0.4 * dn));
        double scale = 1.0;
        if (s_len3 > trust_r) scale = fmin(scale, trust_r / s_len3);
        if (fabs(s[0]) > 0.35 * t_span && t_span > 0.0) scale = fmin(scale, (0.35 * t_span) / fabs(s[0]));
        for (int i = 0; i < 4; ++i) {
            tx[i] += scale * s[i];
            if (i == 0) {
                if (tx[0] < lo4[0] - 0.1 * t_span || tx[0] > hi4[0] + 0.1 * t_span) return 0;
                if (tx[0] < lo4[0]) tx[0] = lo4[0];
                if (tx[0] > hi4[0]) tx[0] = hi4[0];
            } else if (tx[i] < lo4[i] || tx[i] > hi4[i]) {
                return 0;
            }
        }
        if (n_small >= 2 && gnorm <= grad4_tol) {
            if (cur.rho < rho_floor) return 0;
            return (aim_st_eval_tx(tr, tx, eig_tol, 1, out) == AIM_OK) ? 1 : 0;
        }
    }
    if (aim_st_eval_tx(tr, tx, eig_tol, 0, &cur) == AIM_OK) {
        double gnorm = 0.0;
        for (int i = 0; i < 4; ++i) gnorm = fmax(gnorm, fabs(cur.grad4[i]));
        if (gnorm <= grad4_tol && cur.rho >= rho_floor) {
            return (aim_st_eval_tx(tr, tx, eig_tol, 1, out) == AIM_OK) ? 1 : 0;
        }
    }
    return 0;
}

static int32_t aim_st_search_traj(
    aim_ctx *ctx,
    aim_st_traj *tr,
    const aim_spacetime_options *options,
    int32_t max_cps,
    aim_spacetime_cp *cps_out,
    int32_t *n_found_out)
{
    if (!tr || !n_found_out || max_cps < 0 || (max_cps > 0 && !cps_out)) return AIM_ERR_ARG;
    *n_found_out = 0;
    const double rho_floor = (options && options->rho_floor > 0.0) ? options->rho_floor
        : aim_ctx_param_f64_or(ctx, "cp.rho_floor", 1e-8);
    const double grad4_tol = (options && options->grad4_tol > 0.0) ? options->grad4_tol : 1e-8;
    const double step_tol = (options && options->step_tol > 0.0) ? options->step_tol
        : aim_ctx_param_f64_or(ctx, "cp.step_tol", 1e-9);
    const double eig_tol = (options && options->eig_tol > 0.0) ? options->eig_tol
        : aim_ctx_param_f64_or(ctx, "cp.eigen_tol", 1e-10);
    const double dup_tol = (options && options->dup_tol > 0.0) ? options->dup_tol : 1e-3;
    const double margin = (options && options->box_margin > 0.0) ? options->box_margin
        : aim_ctx_param_f64_or(ctx, "cp.box_margin", 12.0);
    const int32_t max_newton = (options && options->max_newton > 0) ? options->max_newton
        : (int32_t)aim_ctx_param_i64_or(ctx, "cp.newton_iters", 60);
    const int32_t n_sub = (options && options->n_time_substeps > 0) ? options->n_time_substeps : 3;

    const int32_t K = tr->n_frames;
    const int32_t n_centers = tr->is_4c ? tr->frames_4c[0]->n_atoms : tr->frames_wfn[0]->n_atoms;
    const double *c0 = tr->is_4c ? tr->frames_4c[0]->atom_xyz : tr->frames_wfn[0]->atom_xyz;
    double lo4[4] = {tr->times_au[0], c0[0], c0[1], c0[2]};
    double hi4[4] = {tr->times_au[K - 1], c0[0], c0[1], c0[2]};
    for (int32_t k = 0; k < K; ++k) {
        const int32_t nc = tr->is_4c ? tr->frames_4c[k]->n_atoms : tr->frames_wfn[k]->n_atoms;
        const double *ck = tr->is_4c ? tr->frames_4c[k]->atom_xyz : tr->frames_wfn[k]->atom_xyz;
        for (int32_t a = 0; a < nc; ++a) {
            for (int d = 0; d < 3; ++d) {
                lo4[1 + d] = fmin(lo4[1 + d], ck[3 * a + d]);
                hi4[1 + d] = fmax(hi4[1 + d], ck[3 * a + d]);
            }
        }
    }
    for (int d = 1; d < 4; ++d) { lo4[d] -= margin; hi4[d] += margin; }

    /* Collect time slices + spatial CP seeds from endpoint/midpoint frames + nuclear/midpoint/Halton 4D seeds */
    const int32_t n_ts = (K - 1) * (n_sub + 1) + 1;
    double *ts = (double *)malloc((size_t)n_ts * sizeof(double));
    if (!ts) return AIM_ERR_NOMEM;
    int32_t ti = 0;
    for (int32_t k = 0; k < K - 1; ++k) {
        for (int32_t s = 0; s <= n_sub; ++s) {
            double u = (double)s / (double)(n_sub + 1);
            ts[ti++] = (1.0 - u) * tr->times_au[k] + u * tr->times_au[k + 1];
        }
    }
    ts[ti++] = tr->times_au[K - 1];

    /* Sampled spatial CP points from representative frames (0, K/2, K-1) */
    const int32_t ref_frames[3] = {0, K / 2, K - 1};
    const int32_t max_spatial = 128;
    double *xseeds = (double *)malloc((size_t)(3 * max_spatial * 3 + 3 * n_centers + 3 * 64 + 600) * sizeof(double));
    if (!xseeds) { free(ts); return AIM_ERR_NOMEM; }
    int32_t nx = 0;
    for (int32_t a = 0; a < n_centers; ++a) {
        xseeds[3 * nx + 0] = c0[3 * a + 0];
        xseeds[3 * nx + 1] = c0[3 * a + 1];
        xseeds[3 * nx + 2] = c0[3 * a + 2];
        ++nx;
        for (int32_t b = a + 1; b < n_centers && nx < n_centers + 64; ++b) {
            xseeds[3 * nx + 0] = 0.5 * (c0[3 * a + 0] + c0[3 * b + 0]);
            xseeds[3 * nx + 1] = 0.5 * (c0[3 * a + 1] + c0[3 * b + 1]);
            xseeds[3 * nx + 2] = 0.5 * (c0[3 * a + 2] + c0[3 * b + 2]);
            ++nx;
        }
    }
    aim_cp *tmp_cp = (aim_cp *)malloc((size_t)max_spatial * sizeof(aim_cp));
    if (tmp_cp) {
        aim_cp_search_options copt;
        memset(&copt, 0, sizeof(copt));
        copt.rho_floor = rho_floor;
        copt.box_margin = margin;
        for (int rf = 0; rf < 3; ++rf) {
            int32_t kf = ref_frames[rf];
            if (rf > 0 && kf == ref_frames[rf - 1]) continue;
            aim_cp_search_report crep;
            memset(&crep, 0, sizeof(crep));
            int32_t src_rc = AIM_ERR_UNSUPPORTED;
            if (!tr->is_4c) {
                src_rc = aim_search_critical_points(ctx, tr->frames_wfn[kf], &copt, max_spatial, tmp_cp, &crep);
            } else {
                aim_density_source s4;
                if (aim_wfx_4c_density_as_source(tr->frames_4c[kf], &s4) == AIM_OK) {
                    src_rc = aim_search_critical_points_source(ctx, &s4, &copt, max_spatial, tmp_cp, &crep);
                }
            }
            if (src_rc == AIM_OK || src_rc == AIM_ERR_CONVERGE || src_rc == AIM_ERR_RANGE) {
                for (int32_t j = 0; j < crep.n_written && nx < 3 * max_spatial + n_centers + 64; ++j) {
                    xseeds[3 * nx + 0] = tmp_cp[j].xyz[0];
                    xseeds[3 * nx + 1] = tmp_cp[j].xyz[1];
                    xseeds[3 * nx + 2] = tmp_cp[j].xyz[2];
                    ++nx;
                }
            }
        }
        free(tmp_cp);
    }
    /* Local spatial Halton seeds around molecular box */
    double box_lo[3] = {c0[0], c0[1], c0[2]}, box_hi[3] = {c0[0], c0[1], c0[2]};
    for (int32_t a = 1; a < n_centers; ++a) {
        for (int d = 0; d < 3; ++d) {
            box_lo[d] = fmin(box_lo[d], c0[3 * a + d]);
            box_hi[d] = fmax(box_hi[d], c0[3 * a + d]);
        }
    }
    for (int d = 0; d < 3; ++d) { box_lo[d] -= 2.5; box_hi[d] += 2.5; }
    for (int32_t h = 1; h <= 64; ++h) {
        xseeds[3 * nx + 0] = box_lo[0] + (box_hi[0] - box_lo[0]) * aim_cps_halton(h, 2);
        xseeds[3 * nx + 1] = box_lo[1] + (box_hi[1] - box_lo[1]) * aim_cps_halton(h, 3);
        xseeds[3 * nx + 2] = box_lo[2] + (box_hi[2] - box_lo[2]) * aim_cps_halton(h, 5);
        ++nx;
    }

    int32_t cap = max_cps > 32 ? max_cps : 32;
    aim_spacetime_cp *found = (aim_spacetime_cp *)malloc((size_t)cap * sizeof(aim_spacetime_cp));
    if (!found) { free(ts); free(xseeds); return AIM_ERR_NOMEM; }
    int32_t n_found = 0;

    for (int32_t s = 0; s < n_ts; ++s) {
        for (int32_t ix = 0; ix < nx; ++ix) {
            double seed4[4] = {ts[s], xseeds[3 * ix + 0], xseeds[3 * ix + 1], xseeds[3 * ix + 2]};
            aim_spacetime_cp cand;
            if (!aim_st_newton(tr, seed4, rho_floor, grad4_tol, step_tol, eig_tol,
                                 max_newton, lo4, hi4, n_centers, c0, &cand)) {
                continue;
            }
            int dup = 0;
            for (int32_t j = 0; j < n_found; ++j) {
                double d2 = 0.0;
                for (int q = 0; q < 4; ++q) {
                    double dv = found[j].tx[q] - cand.tx[q];
                    d2 += dv * dv;
                }
                if (d2 <= dup_tol * dup_tol) { dup = 1; break; }
            }
            if (!dup) {
                if (n_found == cap) {
                    int32_t ncap = cap * 2;
                    aim_spacetime_cp *nf = (aim_spacetime_cp *)realloc(found, (size_t)ncap * sizeof(*found));
                    if (!nf) { free(found); free(ts); free(xseeds); return AIM_ERR_NOMEM; }
                    found = nf;
                    cap = ncap;
                }
                found[n_found++] = cand;
            }
        }
    }

    int32_t n_write = (n_found < max_cps) ? n_found : max_cps;
    if (n_write > 0 && cps_out) memcpy(cps_out, found, (size_t)n_write * sizeof(aim_spacetime_cp));
    *n_found_out = n_found;
    free(found);
    free(ts);
    free(xseeds);
    return (n_write < n_found) ? AIM_ERR_RANGE : AIM_OK;
}

int32_t aim_spacetime_eval_frames(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfn * const *frames,
    const double *times_au,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out)
{
    (void)ctx;
    if (!out || !tx) return AIM_ERR_ARG;
    aim_st_traj tr;
    int32_t rc = aim_st_traj_init(&tr, n_frames, 0, frames, NULL, times_au);
    if (rc != AIM_OK) return rc;
    rc = aim_st_eval_tx(&tr, tx, eig_tol, 1, out);
    aim_st_traj_free(&tr);
    return rc;
}

int32_t aim_search_spacetime_critical_points(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfn * const *frames,
    const double *times_au,
    const aim_spacetime_options *options,
    int32_t max_cps,
    aim_spacetime_cp *cps_out,
    int32_t *n_found_out)
{
    aim_st_traj tr;
    int32_t rc = aim_st_traj_init(&tr, n_frames, 0, frames, NULL, times_au);
    if (rc != AIM_OK) return rc;
    rc = aim_st_search_traj(ctx, &tr, options, max_cps, cps_out, n_found_out);
    aim_st_traj_free(&tr);
    return rc;
}

int32_t aim_spacetime_eval_4c_frames(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfx_4c_density * const *frames,
    const double *times_au,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out)
{
    (void)ctx;
    if (!out || !tx) return AIM_ERR_ARG;
    aim_st_traj tr;
    int32_t rc = aim_st_traj_init(&tr, n_frames, 1, NULL, frames, times_au);
    if (rc != AIM_OK) return rc;
    rc = aim_st_eval_tx(&tr, tx, eig_tol, 1, out);
    aim_st_traj_free(&tr);
    return rc;
}

int32_t aim_search_spacetime_4c_critical_points(
    aim_ctx *ctx,
    int32_t n_frames,
    const aim_wfx_4c_density * const *frames,
    const double *times_au,
    const aim_spacetime_options *options,
    int32_t max_cps,
    aim_spacetime_cp *cps_out,
    int32_t *n_found_out)
{
    aim_st_traj tr;
    int32_t rc = aim_st_traj_init(&tr, n_frames, 1, NULL, frames, times_au);
    if (rc != AIM_OK) return rc;
    rc = aim_st_search_traj(ctx, &tr, options, max_cps, cps_out, n_found_out);
    aim_st_traj_free(&tr);
    return rc;
}

static int32_t aim_st_eval_stationary(
    const aim_wfn *wfn,
    const aim_wfx_4c_density *density4,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out)
{
    if ((!wfn && !density4) || (wfn && density4) || !tx || !out || !isfinite(eig_tol) ||
        !aim_all_finite(tx, 4) || !aim_coords_ok(tx + 1, 3)) {
        return AIM_ERR_ARG;
    }

    const double *xyz = tx + 1;
    double rho = 0.0, grad[3] = {0.0, 0.0, 0.0}, hess[9] = {0.0};
    double current[3] = {0.0, 0.0, 0.0}, div_current = 0.0;
    int32_t rc = AIM_OK;
    if (wfn) {
        if (wfn->nao < 1 || (uint64_t)wfn->nao > (uint64_t)SIZE_MAX / (10u * sizeof(double))) {
            return AIM_ERR_RANGE;
        }
        size_t n_scratch = 10u * (size_t)wfn->nao;
        double *scratch = (double *)malloc(n_scratch * sizeof(double));
        if (!scratch) return AIM_ERR_NOMEM;
        aim_eval_density_point_buf(wfn, xyz, 2, scratch, &rho, grad, hess, NULL, NULL, NULL);
        rc = aim_eval_wfn_current_point(wfn, tx[0], xyz, scratch, NULL, NULL, current, &div_current);
        free(scratch);
    } else {
        rc = aim_wfx_4c_density_eval_point(density4, xyz, 2, &rho, grad, hess);
        if (rc == AIM_OK) rc = aim_wfx_4c_density_eval_current_div(density4, xyz, current, &div_current);
    }
    if (rc != AIM_OK) return rc;
    if (!isfinite(rho) || !aim_all_finite(grad, 3) || !aim_all_finite(hess, 9) ||
        !aim_all_finite(current, 3) || !isfinite(div_current)) {
        return AIM_ERR_RANGE;
    }

    aim_spacetime_cp value;
    memset(&value, 0, sizeof(value));
    memcpy(value.tx, tx, sizeof(value.tx));
    value.rho = rho;
    value.grad4[0] = 0.0;
    for (int i = 0; i < 3; ++i) value.grad4[i + 1] = grad[i];
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) value.hess4[4 * (i + 1) + (j + 1)] = hess[3 * i + j];
    }
    memcpy(value.current3, current, sizeof(value.current3));
    value.div_current = div_current;
    value.continuity_residual = value.grad4[0] + div_current;

    aim_jacobi_sym(4, value.hess4, value.eig4, NULL);
    if (!aim_all_finite(value.eig4, 4)) return AIM_ERR_RANGE;
    int32_t inertia[4] = {0, 0, 0, 0};
    int32_t inertia_rc = aim_symmetric_inertia(3, hess, NULL, eig_tol, inertia);
    if (inertia_rc != AIM_OK && inertia_rc != AIM_ERR_CONVERGE) return inertia_rc;
    value.rank = inertia[0] + inertia[1];
    value.signature = inertia[0] - inertia[1];
    value.type = (inertia_rc == AIM_OK && value.rank == 3) ? AIM_STCP_STATIONARY_RIDGE : AIM_STCP_DEGENERATE;
    *out = value;
    return inertia_rc;
}

int32_t aim_spacetime_eval_stationary(
    const aim_wfn *wfn,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out)
{
    return aim_st_eval_stationary(wfn, NULL, tx, eig_tol, out);
}

int32_t aim_spacetime_eval_4c_stationary(
    const aim_wfx_4c_density *density,
    const double tx[4],
    double eig_tol,
    aim_spacetime_cp *out)
{
    return aim_st_eval_stationary(NULL, density, tx, eig_tol, out);
}
