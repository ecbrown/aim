/*
 * test_cps.c — Critical-point search against independently computed point sets
 *
 * Reference points: a separate multistart Newton search over its own density evaluator (numpy on the primitives, no
 * libaim) on the same wavefunctions and model densities, with density floor 1e-10 and box margin 12, except that the
 * tabulated tetrahedrane (floor 1e-6, margin 8), H2CO (margin 8) and model sets (margin 6) used smaller boxes; the
 * first two were repeated at 1e-10 and 12 with the same sets. The reference is a sampled search too: with a 0.6 bohr
 * seed grid it missed both cages of the cluster model, found at 0.35 bohr. Agreement is evidence, not a proof of
 * completeness. Positions in bohr.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXCP 64

typedef struct ref_cp {
    int32_t signature;
    double  xyz[3];
} ref_cp;

static const ref_cp ref_tet[23] = {
    {-3, {-2.11340467, -2.11340467, 2.11340467}},
    {-3, {-2.11340467, 2.11340467, -2.11340467}},
    {-3, {-0.97579223, -0.97579223, 0.97579223}},
    {-3, {-0.97579223, 0.97579223, -0.97579223}},
    {-3, {0.97579223, -0.97579223, -0.97579223}},
    {-3, {0.97579223, 0.97579223, 0.97579223}},
    {-3, {2.11340467, -2.11340467, -2.11340467}},
    {-3, {2.11340467, 2.11340467, 2.11340467}},
    {-1, {-1.73326312, -1.73326312, 1.73326312}},
    {-1, {-1.73326312, 1.73326312, -1.73326312}},
    {-1, {-1.12852901, 0.00000000, 0.00000000}},
    {-1, {0.00000000, -1.12852901, 0.00000000}},
    {-1, {0.00000000, 0.00000000, -1.12852901}},
    {-1, {0.00000000, 0.00000000, 1.12852901}},
    {-1, {0.00000000, 1.12852901, 0.00000000}},
    {-1, {1.12852901, 0.00000000, 0.00000000}},
    {-1, {1.73326312, -1.73326312, -1.73326312}},
    {-1, {1.73326312, 1.73326312, 1.73326312}},
    { 1, {-0.38918510, -0.38918510, -0.38918510}},
    { 1, {-0.38918510, 0.38918510, 0.38918510}},
    { 1, {0.38918510, -0.38918510, 0.38918510}},
    { 1, {0.38918510, 0.38918510, -0.38918510}},
    { 3, {0.00000000, 0.00000000, 0.00000000}},
};
static const ref_cp ref_lih[7] = {
    {-3, {0.00000000, 0.00000000, -4.75229749}},
    {-3, {0.00000000, 0.00000000, -0.00002890}},
    {-3, {0.00000000, 0.00000000, 3.01889475}},
    {-1, {0.00000000, 0.00000000, -6.77208873}},
    {-1, {0.00000000, 0.00000000, -3.80467439}},
    {-1, {0.00000000, 0.00000000, 1.36874411}},
    { 1, {0.00000000, 0.00000000, -8.18459340}},
};
static const ref_cp ref_h2o[5] = {
    {-3, {0.00000000, -1.37884179, -0.84909340}},
    {-3, {0.00000000, 0.00000000, 0.22165490}},
    {-3, {0.00000000, 1.37884179, -0.84909340}},
    {-1, {0.00000000, -1.14271206, -0.67462880}},
    {-1, {0.00000000, 1.14271206, -0.67462880}},
};
static const ref_cp ref_h2co[7] = {
    {-3, {0.00000000, -1.75860649, -1.09700461}},
    {-3, {0.00000000, 0.00000000, 0.00000101}},
    {-3, {0.00000000, 0.00000000, 2.27711413}},
    {-3, {0.00000000, 1.75860649, -1.09700461}},
    {-1, {0.00000000, -1.16208145, -0.72843316}},
    {-1, {0.00000000, 0.00000000, 0.75958674}},
    {-1, {0.00000000, 1.16208145, -0.72843316}},
};
static const ref_cp ref_cube[27] = {
    {-3, {-1.29921663, -1.29921663, -1.29921663}},
    {-3, {-1.29921663, -1.29921663, 1.29921663}},
    {-3, {-1.29921663, 1.29921663, -1.29921663}},
    {-3, {-1.29921663, 1.29921663, 1.29921663}},
    {-3, {1.29921663, -1.29921663, -1.29921663}},
    {-3, {1.29921663, -1.29921663, 1.29921663}},
    {-3, {1.29921663, 1.29921663, -1.29921663}},
    {-3, {1.29921663, 1.29921663, 1.29921663}},
    {-1, {-1.29921663, -1.29921663, 0.00000000}},
    {-1, {-1.29921663, 0.00000000, -1.29921663}},
    {-1, {-1.29921663, 0.00000000, 1.29921663}},
    {-1, {-1.29921663, 1.29921663, 0.00000000}},
    {-1, {0.00000000, -1.29921663, -1.29921663}},
    {-1, {0.00000000, -1.29921663, 1.29921663}},
    {-1, {0.00000000, 1.29921663, -1.29921663}},
    {-1, {0.00000000, 1.29921663, 1.29921663}},
    {-1, {1.29921663, -1.29921663, 0.00000000}},
    {-1, {1.29921663, 0.00000000, -1.29921663}},
    {-1, {1.29921663, 0.00000000, 1.29921663}},
    {-1, {1.29921663, 1.29921663, 0.00000000}},
    { 1, {-1.29921663, 0.00000000, 0.00000000}},
    { 1, {0.00000000, -1.29921663, 0.00000000}},
    { 1, {0.00000000, 0.00000000, -1.29921663}},
    { 1, {0.00000000, 0.00000000, 1.29921663}},
    { 1, {0.00000000, 1.29921663, 0.00000000}},
    { 1, {1.29921663, 0.00000000, 0.00000000}},
    { 3, {0.00000000, 0.00000000, 0.00000000}},
};
static const ref_cp ref_cluster[25] = {
    {-3, {-1.46741589, 1.28778017, -1.17793690}},
    {-3, {0.00153827, 0.00547299, -0.00196605}},
    {-3, {1.01946641, 2.12404988, 0.11031109}},
    {-3, {1.12967783, 0.78020841, 2.03796437}},
    {-3, {2.30662313, 0.17096749, -0.08962272}},
    {-3, {3.21919762, 2.04965304, 1.36948699}},
    {-1, {-0.67305918, 0.59675817, -0.54172450}},
    {-1, {0.55291079, 1.04565896, 0.06068112}},
    {-1, {0.58393501, 0.41258317, 0.93627332}},
    {-1, {1.04006139, 0.10537228, -0.03372635}},
    {-1, {1.06853876, 1.45145677, 0.99162296}},
    {-1, {1.56818235, 1.20507722, 0.02851720}},
    {-1, {1.64508811, 0.51117524, 0.95443434}},
    {-1, {2.13111322, 2.04060834, 0.74447430}},
    {-1, {2.20175452, 1.44314636, 1.64502263}},
    {-1, {2.76191014, 1.18902579, 0.68684876}},
    { 1, {0.78434840, 0.89548748, 0.69238958}},
    { 1, {1.00560675, 0.85034304, 0.03754886}},
    { 1, {1.09000654, 0.45271682, 0.71618355}},
    { 1, {1.37327193, 0.96117107, 0.70588637}},
    { 1, {1.95063438, 1.62550829, 1.13882875}},
    { 1, {2.18502709, 1.19715374, 1.10163225}},
    { 1, {2.24082262, 1.57491848, 0.60102829}},
    { 3, {1.06812609, 0.77788984, 0.63197960}},
    { 3, {2.07538697, 1.35253556, 1.01600446}},
};

static int failures = 0;

static void check(int ok, const char *what, const char *name)
{
    if (!ok) {
        fprintf(stderr, "FAIL: %s: %s\n", name, what);
        ++failures;
    }
}

static aim_wfn *load(const char *name)
{
    char path[1024];
    int32_t fmt = 0, repaired = 0, status = 0;
    double oerr = 0.0;
    snprintf(path, sizeof(path), "%s/tests/data/%s", AIM_SOURCE_DIR, name);
    aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &repaired, &status);
    if (!w) {
        fprintf(stderr, "FAIL: cannot load %s (status %d)\n", path, (int)status);
        exit(1);
    }
    return w;
}

/* one s Gaussian per centre, each its own natural orbital: rho is a positive sum of atomic Gaussians */
static aim_wfn *s_model(int32_t n, const double *xyz, const double *alpha, const double *occ)
{
    double Z[8], coeff[8], C[64] = {0.0};
    int32_t atom[8], l[8], np[8];
    for (int32_t i = 0; i < n; ++i) {
        Z[i] = 1.0;
        coeff[i] = 1.0;
        atom[i] = i;
        l[i] = 0;
        np[i] = 1;
        C[i * n + i] = 1.0;
    }
    aim_wfn *w = aim_wfn_create_gto(n, Z, xyz, n, atom, l, np, alpha, coeff, 0, 1, n, occ, C);
    if (!w) {
        fprintf(stderr, "FAIL: cannot build model density\n");
        exit(1);
    }
    return w;
}

/* The search returns exactly the reference set: every reference point once, nothing else */
static void compare(aim_ctx *ctx, const aim_wfn *w, const ref_cp *ref, int32_t n_ref, const char *name)
{
    aim_cp cps[MAXCP];
    aim_cp_search_report rep;
    int32_t rc = aim_search_critical_points(ctx, w, NULL, MAXCP, cps, &rep);
    int32_t want[4] = {0, 0, 0, 0};
    for (int32_t i = 0; i < n_ref; ++i) ++want[(ref[i].signature + 3) / 2];
    printf("%-12s rc=%d flags=%d facerho=%.1e (n,b,r,c)=(%d,%d,%d,%d) sum=%d rounds=%d seeds=%lld\n", name, (int)rc,
           (int)rep.status_flags, rep.box_face_rho_max, (int)rep.counts_nbrc[0], (int)rep.counts_nbrc[1], (int)rep.counts_nbrc[2],
           (int)rep.counts_nbrc[3], (int)rep.euler, (int)rep.rounds, (long long)rep.n_seeds);
    check(rc == AIM_OK && rep.euler == 1, "status or Poincare-Hopf sum", name);
    check(rep.n_found == n_ref && rep.n_written == n_ref, "number of points", name);
    check(memcmp(want, rep.counts_nbrc, sizeof(want)) == 0, "counts by type", name);
    for (int32_t i = 0; i < n_ref; ++i) {
        int hits = 0;
        for (int32_t j = 0; j < rep.n_written; ++j) {
            double dx = cps[j].xyz[0] - ref[i].xyz[0], dy = cps[j].xyz[1] - ref[i].xyz[1];
            double dz = cps[j].xyz[2] - ref[i].xyz[2];
            if (sqrt(dx * dx + dy * dy + dz * dz) < 2e-5 && cps[j].signature == ref[i].signature) ++hits;
        }
        if (hits != 1) {
            fprintf(stderr, "FAIL: %s: reference point %d (%d at %.6f %.6f %.6f) matched %d times\n", name, (int)i,
                    (int)ref[i].signature, ref[i].xyz[0], ref[i].xyz[1], ref[i].xyz[2], hits);
            ++failures;
        }
    }
    /* one region: every maximum and bond point in region 0, no flag */
    int32_t region[MAXCP], n_regions = -1;
    rc = aim_cp_regions(w, rep.rho_floor, rep.n_written, cps, region, &n_regions);
    int whole = rc == AIM_OK && n_regions == 1 && !(rep.status_flags & AIM_CPS_SEPARATE_REGIONS);
    for (int32_t j = 0; j < rep.n_written; ++j) {
        int joined = cps[j].type == AIM_CP_ATTRACTOR || cps[j].type == AIM_CP_BOND;
        whole = whole && region[j] == (joined ? 0 : -1);
    }
    check(whole, "one region joined by the bond points", name);
}

/* Bit-for-bit identity of points and report across backends and thread counts */
static void determinism(const aim_wfn *w, const char *name)
{
    static const int32_t backend[3] = {AIM_EXEC_SERIAL, AIM_EXEC_OSTHREAD, AIM_EXEC_OPENMP};
    static const int32_t threads[3] = {1, AIM_TEST_THREAD_COUNT, AIM_TEST_THREAD_COUNT_ALT};
    static aim_cp cps[3][MAXCP];
    aim_cp_search_report rep[3];
    for (int k = 0; k < 3; ++k) {
        aim_ctx *ctx = aim_ctx_create(backend[k], threads[k]);
        memset(cps[k], 0, sizeof(cps[k]));
        memset(&rep[k], 0, sizeof(rep[k]));
        aim_search_critical_points(ctx, w, NULL, MAXCP, cps[k], &rep[k]);
        aim_ctx_destroy(ctx);
    }
    for (int k = 1; k < 3; ++k) {
        check(memcmp(&rep[0], &rep[k], sizeof(rep[0])) == 0, "report differs across thread counts", name);
        check(memcmp(cps[0], cps[k], sizeof(cps[0])) == 0, "points differ across thread counts", name);
    }
}

/* The cube model once more, through the density-source interface with its own analytic evaluator */
typedef struct gauss_sum {
    int32_t       n;
    const double *xyz, *alpha, *occ;
} gauss_sum;

static int32_t gauss_sum_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch, double *rho,
                              double grad[3], double hess[9])
{
    const gauss_sum *m = (const gauss_sum *)user;
    (void)scratch;
    *rho = 0.0;
    if (deriv_order >= 2) {
        memset(grad, 0, 3 * sizeof(double));
        memset(hess, 0, 9 * sizeof(double));
    }
    for (int32_t a = 0; a < m->n; ++a) {
        double d[3], r2 = 0.0;
        for (int i = 0; i < 3; ++i) {
            d[i] = xyz[i] - m->xyz[3 * a + i];
            r2 += d[i] * d[i];
        }
        double k = 2.0 * m->alpha[a];
        double v = m->occ[a] * pow(k / 3.14159265358979323846, 1.5) * exp(-k * r2);
        *rho += v;
        if (deriv_order < 2) continue;
        for (int i = 0; i < 3; ++i) {
            grad[i] += -2.0 * k * d[i] * v;
            for (int j = 0; j < 3; ++j) hess[3 * i + j] += (4.0 * k * k * d[i] * d[j] - (i == j ? 2.0 * k : 0.0)) * v;
        }
    }
    return AIM_OK;
}

static int32_t failing_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch, double *rho,
                            double grad[3], double hess[9])
{
    (void)user; (void)xyz; (void)deriv_order; (void)scratch; (void)rho; (void)grad; (void)hess;
    return AIM_ERR_RANGE;
}

/* rho = 1 / (1 + |x|^4) has a single, rank-zero stationary point. */
static int32_t flat_maximum_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch, double *rho,
                                 double grad[3], double hess[9])
{
    (void)user;
    (void)scratch;
    double r2 = xyz[0] * xyz[0] + xyz[1] * xyz[1] + xyz[2] * xyz[2];
    double value = 1.0 / (1.0 + r2 * r2);
    *rho = value;
    if (deriv_order >= 2) {
        double first = -2.0 * r2 * value * value;
        double second = (-2.0 + 8.0 * r2 * r2 * value) * value * value;
        for (int i = 0; i < 3; ++i) {
            grad[i] = 2.0 * first * xyz[i];
            for (int j = 0; j < 3; ++j) {
                hess[3 * i + j] = 4.0 * second * xyz[i] * xyz[j] + (i == j ? 2.0 * first : 0.0);
            }
        }
    }
    return AIM_OK;
}

static void flat_maximum_checks(aim_ctx *ctx)
{
    const double center[3] = {0.0, 0.0, 0.0};
    aim_density_source src = {0};
    src.eval = flat_maximum_eval;
    src.n_centers = 1;
    src.center_xyz = center;
    aim_cp_search_options opt = {0.02, 3.0, 1, 0};
    aim_cp cps[4];
    aim_cp_search_report rep;
    int32_t rc = aim_search_critical_points_source(ctx, &src, &opt, 4, cps, &rep);
    check(rc == AIM_ERR_CONVERGE && rep.n_degenerate == 1 && rep.n_found == 0 &&
              (rep.status_flags & AIM_CPS_DEGENERATE_POINTS),
          "positive-density stationary point has rank zero", "flat maximum");
}

/* A copy of the cluster density scaled by 2^-60, floor and all, has the same points: neither the search nor the
 * eigensolver under it may depend on the magnitude of the density */
static void scaled_checks(aim_ctx *ctx, const double *xyz, const double *alpha, const double *occ)
{
    double small_occ[6];
    for (int i = 0; i < 6; ++i) small_occ[i] = ldexp(occ[i], -60);
    gauss_sum m = {6, xyz, alpha, small_occ};
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = gauss_sum_eval;
    src.user = &m;
    src.n_centers = 6;
    src.center_xyz = xyz;
    aim_cp_search_options opt = {ldexp(1e-10, -60), 0.0, 0, 0};
    aim_cp cps[MAXCP];
    aim_cp_search_report rep;
    int32_t rc = aim_search_critical_points_source(ctx, &src, &opt, MAXCP, cps, &rep);
    printf("scaled       rc=%d (n,b,r,c)=(%d,%d,%d,%d) sum=%d\n", (int)rc, (int)rep.counts_nbrc[0],
           (int)rep.counts_nbrc[1], (int)rep.counts_nbrc[2], (int)rep.counts_nbrc[3], (int)rep.euler);
    check(rc == AIM_OK && rep.n_written == 25, "status and number of points", "scaled cluster");
    for (int32_t i = 0; i < 25; ++i) {
        int hits = 0;
        for (int32_t j = 0; j < rep.n_written; ++j) {
            double dx = cps[j].xyz[0] - ref_cluster[i].xyz[0], dy = cps[j].xyz[1] - ref_cluster[i].xyz[1];
            double dz = cps[j].xyz[2] - ref_cluster[i].xyz[2];
            if (sqrt(dx * dx + dy * dy + dz * dz) < 2e-5 && cps[j].signature == ref_cluster[i].signature) ++hits;
        }
        check(hits == 1, "reference point", "scaled cluster");
    }
}

static void source_checks(aim_ctx *ctx, const double *xyz, const double *alpha, const double *occ)
{
    gauss_sum m = {8, xyz, alpha, occ};
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = gauss_sum_eval;
    src.user = &m;
    src.n_centers = 8;
    src.center_xyz = xyz;
    aim_cp cps[MAXCP];
    aim_cp_search_report rep;
    int32_t rc = aim_search_critical_points_source(ctx, &src, NULL, MAXCP, cps, &rep);
    check(rc == AIM_OK && rep.n_written == 27 && rep.euler == 1 && rep.counts_nbrc[0] == 8 &&
              rep.counts_nbrc[1] == 12 && rep.counts_nbrc[2] == 6 && rep.counts_nbrc[3] == 1,
          "counts", "cube source");
    for (int32_t i = 0; i < 27; ++i) {
        int hits = 0;
        for (int32_t j = 0; j < rep.n_written; ++j) {
            double dx = cps[j].xyz[0] - ref_cube[i].xyz[0], dy = cps[j].xyz[1] - ref_cube[i].xyz[1];
            double dz = cps[j].xyz[2] - ref_cube[i].xyz[2];
            if (sqrt(dx * dx + dy * dy + dz * dz) < 2e-5 && cps[j].signature == ref_cube[i].signature) ++hits;
        }
        check(hits == 1, "reference point", "cube source");
    }
    src.eval = failing_eval;
    rc = aim_search_critical_points_source(ctx, &src, NULL, MAXCP, cps, &rep);
    check(rc == AIM_ERR_RANGE && rep.status_flags == AIM_CPS_SOURCE_FAILED && rep.source_status == AIM_ERR_RANGE &&
              rep.n_written == 0 && rep.n_found == 0,
          "callback failure is told apart from truncation", "cube source");
    src.eval = NULL;
    check(aim_search_critical_points_source(ctx, &src, NULL, MAXCP, cps, &rep) == AIM_ERR_ARG, "argument check",
          "cube source");
}

/* aim_refine_and_certify_cp: success only on convergence, a radius only with a passed local test */
static void refine_checks(const aim_wfn *h2o)
{
    const char *name = "refine";
    aim_cp cp;
    double flat[14];
    const double near_point[3] = {0.0, 1.14, -0.67};
    int32_t rc = aim_refine_and_certify_cp(h2o, near_point, 1e-4, &cp);
    check(rc == AIM_OK && cp.type == AIM_CP_BOND && cp.local_test_passed == 1 &&
              cp.krawczyk_radius >= 0.0 && cp.krawczyk_radius < 1e-4,
          "converged bond point", name);
    /* a large initial box is reduced until the local sampled test passes */
    rc = aim_refine_and_certify_cp(h2o, near_point, 2.0, &cp);
    check(rc == AIM_OK && cp.local_test_passed == 1 && cp.krawczyk_radius >= 0.0 && cp.krawczyk_radius < 2.0,
          "adaptive local test", name);
    /* far in the tail Newton does not get anywhere in its iteration budget */
    const double far[3] = {0.0, 6.0, 6.0};
    rc = aim_refine_and_certify_cp(h2o, far, 1e-4, &cp);
    check(rc == AIM_ERR_CONVERGE && cp.local_test_passed == 0 && cp.krawczyk_radius == -1.0, "no convergence", name);
    rc = aim_certify_cp_flat(h2o, far, 1e-4, flat);
    check(rc == AIM_ERR_CONVERGE && flat[13] == 0.0 && flat[9] == -1.0 && flat[0] == cp.xyz[0], "flat form", name);
    /* where the density has vanished altogether there is nothing to converge to */
    const double gone[3] = {400.0, 0.0, 0.0};
    check(aim_refine_and_certify_cp(h2o, gone, 1e-4, &cp) == AIM_ERR_CONVERGE, "empty space", name);
}

/* Two s Gaussians far apart: the bond point has a density near the default floor and a Hessian determinant far below
 * any absolute threshold. The refinement, the search and the zero-flux routine must all reach it (review M1) */
static void weak_bond_checks(aim_ctx *ctx)
{
    static const double alpha[2] = {0.5, 0.45};
    static const struct { double R, occ; } cases[4] = {{9.0, 2.0}, {9.4, 2.0}, {9.6, 2.0}, {8.0, 2e-9}};
    for (int k = 0; k < 4; ++k) {
        const char *name = "weak bond";
        double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, cases[k].R};
        double occ[2] = {cases[k].occ, cases[k].occ};
        aim_wfn *w = s_model(2, xyz, alpha, occ);
        aim_cp_search_options opt = {(cases[k].occ < 1.0) ? 1e-20 : 0.0, 0.0, 0, 0};
        aim_cp cps[MAXCP], q;
        aim_cp_search_report rep;
        int32_t rc = aim_search_critical_points(ctx, w, &opt, MAXCP, cps, &rep);
        check(rc == AIM_OK && rep.n_written == 3 && rep.counts_nbrc[1] == 1, "search", name);
        for (int32_t i = 0; i < rep.n_written; ++i) {
            if (cps[i].signature != -1) continue;
            for (int off = 0; off < 2; ++off) {
                double seed[3] = {cps[i].xyz[0], cps[i].xyz[1], cps[i].xyz[2] + 0.05 * off};
                rc = aim_refine_and_certify_cp(w, seed, 1e-4, &q);
                check(rc == AIM_OK && q.rank == 3 && q.type == AIM_CP_BOND && q.local_test_passed == 1 &&
                          fabs(q.xyz[2] - cps[i].xyz[2]) < 1e-7,
                      off ? "refinement from 0.05 away" : "refinement at the searched point", name);
            }
        }
        if (cases[k].occ > 1.0) {
            aim_zero_ode_ias_result ias;
            check(aim_ias_gauss_maxwell_zero_ode(ctx, w, 0, 1, 0.0, 6, 1, &ias) == AIM_OK, "zero-flux routine", name);
        }
        aim_wfn_destroy(w);
    }
}

static int32_t nan_eval(void *user, const double xyz[3], int32_t deriv_order, double *scratch, double *rho,
                        double grad[3], double hess[9])
{
    (void)user; (void)xyz; (void)scratch;
    *rho = NAN;
    if (deriv_order >= 2) {
        memset(grad, 0, 3 * sizeof(double));
        memset(hess, 0, 9 * sizeof(double));
    }
    return AIM_OK;
}

/* Values that are not numbers fail loudly (review L3) */
static void nan_checks(aim_ctx *ctx)
{
    double xyz[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = nan_eval;
    src.n_centers = 2;
    src.center_xyz = xyz;
    aim_cp cps[4];
    aim_cp_search_report rep;
    int32_t rc = aim_search_critical_points_source(ctx, &src, NULL, 4, cps, &rep);
    check(rc == AIM_ERR_RANGE && rep.status_flags == AIM_CPS_SOURCE_FAILED, "NaN density", "source");
    xyz[4] = NAN;
    check(aim_search_critical_points_source(ctx, &src, NULL, 4, cps, &rep) == AIM_ERR_ARG, "NaN centre", "source");
}

/* The index of the listed maximum within 0.01 bohr of (0, 0, z), or -1 */
static int32_t maximum_at(const aim_cp *cps, int32_t n, double z)
{
    for (int32_t j = 0; j < n; ++j) {
        if (cps[j].type == AIM_CP_ATTRACTOR && fabs(cps[j].xyz[0]) + fabs(cps[j].xyz[1]) + fabs(cps[j].xyz[2] - z) < 0.01)
            return j;
    }
    return -1;
}

/* H2+ in aug-cc-pVQZ (PySCF, R = 2 bohr): the orbital changes sign on a closed surface 7.2 to 9.5 bohr from the midpoint,
 * and beyond it lie maxima of 5.5e-10 on the axis. The region rho >= 1e-10 is three balls (the molecule and a cap beyond
 * each nucleus), so the sum is 3; no bond point joins them. Above 5.5e-10 the molecule is left alone */
static void nodal_checks(aim_ctx *ctx)
{
    const char *name = "H2+ aug-cc-pVQZ";
    aim_wfn *w = load("h2p_augccpvqz.wfx");
    aim_cp cps[MAXCP];
    aim_cp_search_report rep;
    int32_t region[MAXCP], n_regions = -1;
    int32_t rc = aim_search_critical_points(ctx, w, NULL, MAXCP, cps, &rep);
    int32_t need = AIM_CPS_PH_MISMATCH | AIM_CPS_BELOW_FLOOR_ZEROS | AIM_CPS_SEPARATE_REGIONS;
    printf("%s rc=%d flags=%d (n,b,r,c)=(%d,%d,%d,%d) sum=%d\n", name, (int)rc, (int)rep.status_flags,
           (int)rep.counts_nbrc[0], (int)rep.counts_nbrc[1], (int)rep.counts_nbrc[2], (int)rep.counts_nbrc[3], (int)rep.euler);
    check(rc == AIM_ERR_CONVERGE && (rep.status_flags & need) == need && rep.n_written == 5 && rep.euler == 3 &&
              rep.counts_nbrc[0] == 4 && rep.counts_nbrc[1] == 1,
          "two maxima beyond the zero surface, sum 3, separate regions", name);
    rc = aim_cp_regions(w, rep.rho_floor, rep.n_written, cps, region, &n_regions);
    int32_t a = maximum_at(cps, rep.n_written, 0.017), b = maximum_at(cps, rep.n_written, 1.983);
    int32_t up = maximum_at(cps, rep.n_written, 9.0328), down = maximum_at(cps, rep.n_written, -7.0328), bond = -1;
    for (int32_t j = 0; j < rep.n_written; ++j) {
        if (cps[j].type == AIM_CP_BOND) bond = j;
    }
    int found = rc == AIM_OK && n_regions == 3 && a >= 0 && b >= 0 && up >= 0 && down >= 0 && bond >= 0;
    check(found && region[a] == region[b] && region[bond] == region[a] && region[up] != region[a] &&
              region[down] != region[a] && region[up] != region[down],
          "the bond point joins the nuclear maxima, no other", name);
    /* a bond path that ends on no listed maximum is said so */
    if (found) {
        aim_cp fewer[MAXCP];
        int32_t m = 0;
        for (int32_t j = 0; j < rep.n_written; ++j) {
            if (j != b) fewer[m++] = cps[j];
        }
        rc = aim_cp_regions(w, 0.0, m, fewer, region, &n_regions);
        check(rc == AIM_ERR_CONVERGE && n_regions == 3, "a missing maximum", name);

        /* below-floor points in cps get -1 and are not counted as regions */
        rc = aim_cp_regions(w, 1e-9, rep.n_written, cps, region, &n_regions);
        check(rc == AIM_OK && n_regions == 1 && region[a] == 0 && region[b] == 0 && region[bond] == 0 &&
                  region[up] == -1 && region[down] == -1,
              "below-floor maxima in cps", name);
    }
    aim_cp_search_options opt = {1e-9, 0.0, 0, 0};
    rc = aim_search_critical_points(ctx, w, &opt, MAXCP, cps, &rep);
    check(rc == AIM_OK && rep.status_flags == 0 && rep.n_written == 3 && rep.euler == 1, "floor above the caps", name);
    rc = aim_cp_regions(w, 1e-9, rep.n_written, cps, region, &n_regions);
    check(rc == AIM_OK && n_regions == 1, "one region above the caps", name);

    aim_cp bad, dup[2];
    int32_t untouched_reg[2] = {-7, -7}, untouched_n = -7;
    bad = cps[0];
    bad.xyz[0] = NAN;
    check(aim_cp_regions(w, 0.0, 1, &bad, untouched_reg, &untouched_n) == AIM_ERR_ARG, "NaN xyz", "aim_cp_regions");
    bad = cps[0];
    bad.xyz[1] = INFINITY;
    check(aim_cp_regions(w, 0.0, 1, &bad, untouched_reg, &untouched_n) == AIM_ERR_ARG, "Inf xyz", "aim_cp_regions");
    bad = cps[0];
    bad.rho = NAN;
    check(aim_cp_regions(w, 0.0, 1, &bad, untouched_reg, &untouched_n) == AIM_ERR_ARG, "NaN rho", "aim_cp_regions");
    bad = cps[0];
    bad.xyz[0] = 1e62;
    check(aim_cp_regions(w, 0.0, 1, &bad, untouched_reg, &untouched_n) == AIM_ERR_ARG, "1e62 xyz", "aim_cp_regions");
    dup[0] = cps[0];
    dup[1] = cps[0];
    check(aim_cp_regions(w, 0.0, 2, dup, untouched_reg, &untouched_n) == AIM_ERR_ARG, "duplicate cps",
          "aim_cp_regions");
    dup[1].xyz[2] += 5e-5;
    check(aim_cp_regions(w, 0.0, 2, dup, untouched_reg, &untouched_n) == AIM_ERR_ARG &&
              untouched_reg[0] == -7 && untouched_n == -7,
          "near-duplicate cps", "aim_cp_regions");
    check(aim_cp_regions(w, 0.0, 0, NULL, NULL, &n_regions) == AIM_OK && n_regions == 0 &&
              aim_cp_regions(w, 0.0, -1, cps, region, &n_regions) == AIM_ERR_ARG &&
              aim_cp_regions(NULL, 0.0, 3, cps, region, &n_regions) == AIM_ERR_ARG &&
              aim_cp_regions(w, 0.0, 3, NULL, region, &n_regions) == AIM_ERR_ARG &&
              aim_cp_regions(w, 0.0, 3, cps, NULL, &n_regions) == AIM_ERR_ARG &&
              aim_cp_regions(w, 0.0, 3, cps, region, NULL) == AIM_ERR_ARG &&
              aim_cp_regions(w, NAN, 3, cps, region, &n_regions) == AIM_ERR_ARG,
          "argument checks", "aim_cp_regions");
    aim_wfn_destroy(w);

    /* two He atoms 34 bohr apart: no bond point is found, two regions */
    w = load("he2_34bohr_631g.wfx");
    rc = aim_search_critical_points(ctx, w, NULL, MAXCP, cps, &rep);
    check((rep.status_flags & AIM_CPS_SEPARATE_REGIONS) && rep.counts_nbrc[0] == 2, "separate regions", "He2 34 bohr");
    rc = aim_cp_regions(w, rep.rho_floor, rep.n_written, cps, region, &n_regions);
    check(rc == AIM_OK && n_regions == 2, "two regions", "He2 34 bohr");
    aim_wfn_destroy(w);
}

static int test_stationary_spacetime(aim_ctx *ctx)
{
    int failed = 0;
    const double origin[3] = {0.0, 0.0, 0.0};
    const double alpha[1] = {0.5}, occ[1] = {1.0};
    const double tx[4] = {0.75, 0.0, 0.0, 0.0};
    aim_wfn *w = s_model(1, origin, alpha, occ);
    aim_spacetime_cp cp;
    double rho = 0.0, grad[3] = {0.0}, hess[9] = {0.0};
    int32_t rc = aim_eval_density_batch(ctx, w, 1, tx + 1, 2, 0, &rho, grad, hess, NULL, NULL, NULL);
    check(rc == AIM_OK, "scalar spatial jet", "stationary spacetime");
    rc = aim_spacetime_eval_stationary(w, tx, 1e-10, &cp);
    check(rc == AIM_OK, "explicit stationary scalar evaluation", "stationary spacetime");
    const aim_wfn *one_frame[1] = {w};
    check(aim_spacetime_eval_frames(ctx, 1, one_frame, NULL, tx, 1e-10, &cp) == AIM_ERR_ARG,
          "one isolated WFX is not inferred to be stationary", "stationary spacetime");
    if (rc == AIM_OK) {
        check(cp.type == AIM_STCP_STATIONARY_RIDGE && cp.rank == 3 && cp.signature == -3,
              "rank-three maximum ridge classification", "stationary scalar");
        check(cp.tx[0] == tx[0] && fabs(cp.rho - rho) < 1e-14 && cp.grad4[0] == 0.0,
              "stationary value and exact temporal derivative", "stationary scalar");
        for (int i = 0; i < 3; ++i) {
            check(fabs(cp.grad4[i + 1] - grad[i]) < 1e-14, "embedded spatial gradient", "stationary scalar");
            for (int j = 0; j < 3; ++j) {
                check(fabs(cp.hess4[4 * (i + 1) + (j + 1)] - hess[3 * i + j]) < 1e-14,
                      "embedded spatial Hessian", "stationary scalar");
            }
        }
        int n_zero_eig = 0, n_spatial_eig = 0;
        for (int i = 0; i < 4; ++i) {
            check(cp.hess4[i] == 0.0 && cp.hess4[4 * i] == 0.0,
                  "exact zero time/mixed Hessian block", "stationary scalar");
            if (fabs(cp.eig4[i]) < 1e-12) ++n_zero_eig;
            else if (fabs(cp.eig4[i] - hess[0]) < 1e-12) ++n_spatial_eig;
        }
        check(n_zero_eig == 1 && n_spatial_eig == 3,
              "one temporal zero and three spatial eigenvalues", "stationary scalar");
        check(cp.current3[0] == 0.0 && cp.current3[1] == 0.0 && cp.current3[2] == 0.0 &&
                  cp.div_current == 0.0 && cp.continuity_residual == 0.0,
              "zero probability current and stationary continuity residual", "stationary scalar");
    }
    double bad_tx[4] = {NAN, 0.0, 0.0, 0.0};
    check(aim_spacetime_eval_stationary(w, bad_tx, 1e-10, &cp) == AIM_ERR_ARG,
          "reject non-finite spacetime coordinates", "stationary scalar");
    aim_wfn_destroy(w);

    int32_t status = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(
        AIM_SOURCE_DIR "/tests/data/tilted_gaussian_pair_4c.wfx", 1, "CI_UNRELAXED", &status);
    check(d != NULL && status == AIM_OK, "load stationary 4c control density", "stationary 4c");
    if (d) {
        double rho4 = 0.0, grad4[3] = {0.0}, hess4[9] = {0.0}, current[3] = {0.0};
        const double tx4[4] = {-1.25, 0.0, 0.0, 0.0};
        int32_t jet_rc = aim_wfx_4c_density_eval_point(d, tx4 + 1, 2, &rho4, grad4, hess4);
        int32_t cur_rc = aim_wfx_4c_density_eval_current(d, tx4 + 1, current);
        int32_t st_rc = aim_spacetime_eval_4c_stationary(d, tx4, 1e-10, &cp);
        check(jet_rc == AIM_OK && cur_rc == AIM_OK && st_rc == AIM_OK,
              "evaluate stationary 4c density, current, and spacetime jet", "stationary 4c");
        if (jet_rc == AIM_OK && cur_rc == AIM_OK && st_rc == AIM_OK) {
            int32_t inertia[4] = {0, 0, 0, 0};
            int32_t irc = aim_symmetric_inertia(3, hess4, NULL, 1e-10, inertia);
            int32_t rank = inertia[0] + inertia[1], signature = inertia[0] - inertia[1];
            check(irc == AIM_OK && cp.rank == rank && cp.signature == signature,
                  "4d inertia matches the analytic 3d Hessian inertia", "stationary 4c");
            check(cp.type == ((irc == AIM_OK && rank == 3) ? AIM_STCP_STATIONARY_RIDGE : AIM_STCP_DEGENERATE),
                  "4c ridge label follows the spatial Hessian rank", "stationary 4c");
            check(cp.tx[0] == tx4[0] && fabs(cp.rho - rho4) < 1e-14 && cp.grad4[0] == 0.0,
                  "4c value and exact temporal derivative", "stationary 4c");
            for (int i = 0; i < 3; ++i) {
                check(fabs(cp.grad4[i + 1] - grad4[i]) < 1e-14 &&
                          fabs(cp.current3[i] - current[i]) < 1e-14,
                      "4c spatial gradient and Dirac probability current", "stationary 4c");
                for (int j = 0; j < 3; ++j) {
                    check(fabs(cp.hess4[4 * (i + 1) + (j + 1)] - hess4[3 * i + j]) < 1e-14,
                          "embedded 4c spatial Hessian", "stationary 4c");
                }
            }
            for (int i = 0; i < 4; ++i) {
                check(cp.hess4[i] == 0.0 && cp.hess4[4 * i] == 0.0,
                      "exact 4c zero time/mixed Hessian block", "stationary 4c");
            }
            check(cp.continuity_residual == cp.div_current,
                  "stationary continuity residual equals div j", "stationary 4c");
        }
        aim_wfx_4c_density_destroy(d);
    } else {
        ++failed;
    }
    return failed;
}

static int test_spacetime_cps(aim_ctx *ctx)
{
    int local_fail = 0;
#ifdef AIM_FORCE_INTERNAL_MATHLIB
    const char *wfx_ho = "test_spacetime_ho_hosted.wfx";
    const char *wfx_bond = "test_spacetime_bond_hosted.wfx";
#else
    const char *wfx_ho = "test_spacetime_ho_mod.wfx";
    const char *wfx_bond = "test_spacetime_bond_mod.wfx";
#endif
    const double pi = 3.14159265358979323846;
    const double norm_s = pow(1.0 / pi, 0.75);
    const double norm_p = sqrt(2.0) * norm_s;
    const double amp = 1.0 / sqrt(2.0);
    const int K = 21;
    FILE *fp = fopen(wfx_ho, "w");
    if (!fp) return 1;
    fprintf(fp, "<Time-Dependent Wavefunction Frames>\n");
    for (int k = 0; k < K; ++k) {
        double t = -0.5 * pi + (2.0 * pi * (double)k) / (double)(K - 1);
        double c0_re = amp * norm_s * cos(-1.5 * t);
        double c0_im = amp * norm_s * sin(-1.5 * t);
        double c1_re = amp * norm_p * cos(-2.5 * t);
        double c1_im = amp * norm_p * sin(-2.5 * t);
        fprintf(fp,
                "<Frame>\n"
                "<Time Step Index>\n %d\n</Time Step Index>\n"
                "<Time>\n %.15f\n</Time>\n"
                "<Number of Nuclei>\n 1\n</Number of Nuclei>\n"
                "<Number of Primitives>\n 2\n</Number of Primitives>\n"
                "<Number of Occupied Molecular Orbitals>\n 1\n</Number of Occupied Molecular Orbitals>\n"
                "<Number of Electrons>\n 1.0\n</Number of Electrons>\n"
                "<Nuclear Charges>\n 1.0\n</Nuclear Charges>\n"
                "<Nuclear Cartesian Coordinates>\n 0.0 0.0 0.0\n</Nuclear Cartesian Coordinates>\n"
                "<Primitive Centers>\n 1 1\n</Primitive Centers>\n"
                "<Primitive Types>\n 1 4\n</Primitive Types>\n"
                "<Primitive Exponents>\n 0.5 0.5\n</Primitive Exponents>\n"
                "<Molecular Orbital Occupation Numbers>\n 1.0\n</Molecular Orbital Occupation Numbers>\n"
                "<Molecular Orbital Spin Types>\n Alpha\n</Molecular Orbital Spin Types>\n"
                "<Molecular Orbital Primitive Coefficients>\n"
                "<MO Number>\n 1\n</MO Number>\n"
                " %.16e %.16e\n"
                "</Molecular Orbital Primitive Coefficients>\n"
                "<Molecular Orbital Primitive Coefficients Imag>\n"
                "<MO Number>\n 1\n</MO Number>\n"
                " %.16e %.16e\n"
                "</Molecular Orbital Primitive Coefficients Imag>\n"
                "</Frame>\n",
                k, t, c0_re, c1_re, c0_im, c1_im);
    }
    fprintf(fp, "</Time-Dependent Wavefunction Frames>\n");
    fclose(fp);

    int32_t st = AIM_OK;
    int32_t nf = aim_wfx_frame_count(wfx_ho, &st);
    check(st == AIM_OK && nf == K, "wfx frame count", "spacetime HO");
    aim_wfn *frames[21] = {NULL};
    for (int k = 0; k < K; ++k) {
        aim_wfx_frame_meta meta;
        frames[k] = aim_wfx_load_frame(wfx_ho, k, &meta, &st);
        if (!frames[k] || st != AIM_OK) ++local_fail;
    }
    check(local_fail == 0, "load all HO frames", "spacetime HO");

    const double tx_cont[4] = {0.7, 0.25, -0.15, 0.40};
    aim_spacetime_cp ev;
    int32_t rc = aim_spacetime_eval_frames(ctx, K, (const aim_wfn * const *)frames, NULL, tx_cont, 1e-10, &ev);
    check(rc == AIM_OK && fabs(ev.continuity_residual) < 2e-4 && ev.rho > 0.01,
          "HO TDSE continuity residual", "spacetime continuity");

    aim_spacetime_cp st_cps[32];
    int32_t n_found = 0;
    aim_spacetime_options opt;
    memset(&opt, 0, sizeof(opt));
    opt.rho_floor = 1e-4;
    opt.grad4_tol = 1e-8;
    rc = aim_search_spacetime_critical_points(
        ctx, K, (const aim_wfn * const *)frames, NULL, &opt, 32, st_cps, &n_found);
    int found_max0 = 0, found_max_pi = 0;
    const double z_star = 1.0 / sqrt(2.0);
    for (int32_t i = 0; i < n_found; ++i) {
        if (st_cps[i].type == AIM_STCP_MAXIMUM &&
            st_cps[i].rank == 4 && st_cps[i].signature == -4 &&
            fabs(st_cps[i].tx[0]) < 1e-3 &&
            fabs(st_cps[i].tx[1]) < 1e-4 && fabs(st_cps[i].tx[2]) < 1e-4 &&
            fabs(st_cps[i].tx[3] - z_star) < 1e-3 &&
            fabs(st_cps[i].continuity_residual) < 2e-4) {
            found_max0 = 1;
        }
        if (st_cps[i].type == AIM_STCP_MAXIMUM &&
            st_cps[i].rank == 4 && st_cps[i].signature == -4 &&
            fabs(st_cps[i].tx[0] - pi) < 1e-3 &&
            fabs(st_cps[i].tx[1]) < 1e-4 && fabs(st_cps[i].tx[2]) < 1e-4 &&
            fabs(st_cps[i].tx[3] + z_star) < 1e-3 &&
            fabs(st_cps[i].continuity_residual) < 2e-4) {
            found_max_pi = 1;
        }
    }
    printf("spacetime HO: rc=%d n_found=%d cont_res=%.2e max0=%d max_pi=%d\n",
           (int)rc, (int)n_found, ev.continuity_residual, found_max0, found_max_pi);
    check(rc == AIM_OK && found_max0 && found_max_pi, "HO 4D maxima found", "spacetime HO");
    for (int k = 0; k < K; ++k) aim_wfn_destroy(frames[k]);
    remove(wfx_ho);

    /* Part B: Symmetric 2-center bond modulated at origin -> (4,-2) and (4,0) bond spacetime saddles */
    FILE *fb = fopen(wfx_bond, "w");
    if (!fb) return 1;
    fprintf(fb, "<Time-Dependent Wavefunction Frames>\n");
    const double Zb[2] = {1.0, 1.0};
    for (int k = 0; k < K; ++k) {
        double t = -0.5 * pi + (2.0 * pi * (double)k) / (double)(K - 1);
        double d_re = 0.25 * (1.0 + 0.5 * cos(t));
        double d_im = 0.25 * (0.5 * sin(t));
        (void)Zb;
        fprintf(fb,
                "<Frame>\n"
                "<Time Step Index>\n %d\n</Time Step Index>\n"
                "<Time>\n %.15f\n</Time>\n"
                "<Number of Nuclei>\n 2\n</Number of Nuclei>\n"
                "<Number of Primitives>\n 4\n</Number of Primitives>\n"
                "<Number of Occupied Molecular Orbitals>\n 3\n</Number of Occupied Molecular Orbitals>\n"
                "<Number of Electrons>\n 5.0\n</Number of Electrons>\n"
                "<Nuclear Charges>\n 1.0 1.0\n</Nuclear Charges>\n"
                "<Nuclear Cartesian Coordinates>\n 0.0 0.0 -1.5\n 0.0 0.0 1.5\n</Nuclear Cartesian Coordinates>\n"
                "<Primitive Centers>\n 1 2 1 2\n</Primitive Centers>\n"
                "<Primitive Types>\n 1 1 1 1\n</Primitive Types>\n"
                "<Primitive Exponents>\n 1.5 1.5 0.35 0.35\n</Primitive Exponents>\n"
                "<Molecular Orbital Occupation Numbers>\n 2.0 2.0 1.0\n</Molecular Orbital Occupation Numbers>\n"
                "<Molecular Orbital Spin Types>\n Alpha and Beta\n Alpha and Beta\n Alpha\n</Molecular Orbital Spin Types>\n"
                "<Molecular Orbital Primitive Coefficients>\n"
                "<MO Number>\n 1\n</MO Number>\n 1.0 0.0 0.0 0.0\n"
                "<MO Number>\n 2\n</MO Number>\n 0.0 1.0 0.0 0.0\n"
                "<MO Number>\n 3\n</MO Number>\n 0.0 0.0 %.16e %.16e\n"
                "</Molecular Orbital Primitive Coefficients>\n"
                "<Molecular Orbital Primitive Coefficients Imag>\n"
                "<MO Number>\n 1\n</MO Number>\n 0.0 0.0 0.0 0.0\n"
                "<MO Number>\n 2\n</MO Number>\n 0.0 0.0 0.0 0.0\n"
                "<MO Number>\n 3\n</MO Number>\n 0.0 0.0 %.16e %.16e\n"
                "</Molecular Orbital Primitive Coefficients Imag>\n"
                "</Frame>\n",
                k, t, d_re, d_re, d_im, d_im);
    }
    fprintf(fb, "</Time-Dependent Wavefunction Frames>\n");
    fclose(fb);

    aim_wfn *bframes[21] = {NULL};
    for (int k = 0; k < K; ++k) {
        aim_wfx_frame_meta meta;
        bframes[k] = aim_wfx_load_frame(wfx_bond, k, &meta, &st);
        if (!bframes[k] || st != AIM_OK) ++local_fail;
    }
    check(local_fail == 0, "load bond frames", "spacetime bond");
    opt.rho_floor = 1e-4;
    rc = aim_search_spacetime_critical_points(
        ctx, K, (const aim_wfn * const *)bframes, NULL, &opt, 32, st_cps, &n_found);
    int found_s1 = 0, found_s2 = 0, found_m = 0;
    for (int32_t i = 0; i < n_found; ++i) {
        double rxy = hypot(st_cps[i].tx[1], st_cps[i].tx[2]);
        if (st_cps[i].type == AIM_STCP_SADDLE_1 && st_cps[i].rank == 4 && st_cps[i].signature == -2 &&
            rxy < 1e-4 && fabs(st_cps[i].tx[3]) < 1e-4 &&
            fabs(st_cps[i].tx[0]) < 1e-3) {
            found_s1 = 1;
        }
        if (st_cps[i].type == AIM_STCP_SADDLE_2 && st_cps[i].rank == 4 && st_cps[i].signature == 0 &&
            rxy < 1e-4 && fabs(st_cps[i].tx[3]) < 1e-4 &&
            fabs(st_cps[i].tx[0] - pi) < 1e-3) {
            found_s2 = 1;
        }
        if (st_cps[i].type == AIM_STCP_MAXIMUM) found_m = 1;
    }
    printf("spacetime bond: rc=%d n_found=%d max=%d saddle1=%d saddle2=%d\n",
           (int)rc, (int)n_found, found_m, found_s1, found_s2);
    check(rc == AIM_OK && found_m && found_s1 && found_s2, "4D maxima & bond saddles (4,-2) (4,0)",
          "spacetime bond");
    for (int k = 0; k < K; ++k) aim_wfn_destroy(bframes[k]);
    remove(wfx_bond);
    return local_fail;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_wfn *tet = load("tetrahedrane_rhf_def2tzvp.wfx");
    aim_wfn *lih = load("lih_rhf_631gs.wfx");
    aim_wfn *h2o = load("h2o_rhf_631gs.wfx");
    aim_wfn *h2co = load("h2co_pbe0_def2tzvp.wfx");

    double cube_xyz[24], cube_al[8], cube_occ[8];
    for (int i = 0; i < 8; ++i) {
        cube_xyz[3 * i + 0] = (i & 4) ? 1.3 : -1.3;
        cube_xyz[3 * i + 1] = (i & 2) ? 1.3 : -1.3;
        cube_xyz[3 * i + 2] = (i & 1) ? 1.3 : -1.3;
        cube_al[i] = 0.6;
        cube_occ[i] = 1.0;
    }
    aim_wfn *cube = s_model(8, cube_xyz, cube_al, cube_occ);
    static const double clus_xyz[18] = {0.0,  0.0,  0.0,  2.31,  0.17, -0.09, 1.02, 2.13, 0.11,
                                        1.13, 0.78, 2.04, -1.47, 1.29, -1.18, 3.22, 2.05, 1.37};
    static const double clus_al[6] = {0.55, 0.70, 0.62, 0.81, 0.66, 0.74};
    static const double clus_occ[6] = {1.0, 1.3, 0.9, 1.1, 1.2, 0.8};
    aim_wfn *cluster = s_model(6, clus_xyz, clus_al, clus_occ);

    /* tetrahedrane: the four ring points lie near no nucleus or pair line */
    compare(ctx, tet, ref_tet, 23, "tetrahedrane");
    /* LiH: four points in the density tail beyond Li, down to rho = 2e-8 */
    compare(ctx, lih, ref_lih, 7, "LiH");
    compare(ctx, h2o, ref_h2o, 5, "H2O");
    compare(ctx, h2co, ref_h2co, 7, "H2CO");
    compare(ctx, cube, ref_cube, 27, "cube");
    compare(ctx, cluster, ref_cluster, 25, "cluster");

    source_checks(ctx, cube_xyz, cube_al, cube_occ);
    scaled_checks(ctx, clus_xyz, clus_al, clus_occ);
    refine_checks(h2o);
    weak_bond_checks(ctx);
    nan_checks(ctx);
    flat_maximum_checks(ctx);
    nodal_checks(ctx);

    determinism(tet, "tetrahedrane");
    determinism(lih, "LiH");

    aim_cp cps[MAXCP];
    aim_cp_search_report rep;
    int32_t counts[4] = {0}, euler = 0;
    int32_t n = aim_find_critical_points(ctx, tet, MAXCP, cps, counts, &euler);
    check(n == 23 && counts[2] == 4 && euler == 1, "aim_find_critical_points", "tetrahedrane");

    /* a box that cuts through the density says so */
    aim_cp_search_options tight = {0.0, 1.0, 0, 0};
    aim_search_critical_points(ctx, h2o, &tight, MAXCP, cps, &rep);
    check((rep.status_flags & AIM_CPS_DENSITY_AT_BOX) && rep.box_face_rho_max >= rep.rho_floor, "box flag", "H2O");

    /* truncation is reported, and counts still cover every point found */
    int32_t rc = aim_search_critical_points(ctx, tet, NULL, 3, cps, &rep);
    check(rc == AIM_ERR_RANGE && (rep.status_flags & AIM_CPS_TRUNCATED) && rep.n_written == 3 &&
              rep.n_found == 23 && rep.counts_nbrc[2] == 4 && rep.euler == 1,
          "truncation status", "tetrahedrane");

    /* a floor that cuts the tail between its points: the sum fails, is reported, and nothing is added or removed */
    aim_cp_search_options opt = {2e-7, 0.0, 0, 0};
    rc = aim_search_critical_points(ctx, lih, &opt, MAXCP, cps, &rep);
    check(rc == AIM_ERR_CONVERGE && (rep.status_flags & AIM_CPS_PH_MISMATCH) &&
              (rep.status_flags & AIM_CPS_BELOW_FLOOR_ZEROS) && rep.n_written == 6 && rep.euler == 2 &&
              rep.rounds == 6,
          "Poincare-Hopf mismatch status", "LiH floor 2e-7");
    int32_t region[MAXCP], n_regions = -1;
    /* here the floor drops the outermost bond point only: one region, with a cavity where it was, so the sum is 2 */
    rc = aim_cp_regions(lih, 2e-7, rep.n_written, cps, region, &n_regions);
    check(rc == AIM_OK && n_regions == 1 && !(rep.status_flags & AIM_CPS_SEPARATE_REGIONS), "one region with a cavity",
          "LiH floor 2e-7");
    /* a sum of 1 is not completeness: above 1e-5 the three-point graph also gives 1 */
    opt.rho_floor = 1e-5;
    rc = aim_search_critical_points(ctx, lih, &opt, MAXCP, cps, &rep);
    check(rc == AIM_OK && rep.n_found == 3 && rep.euler == 1 && (rep.status_flags & AIM_CPS_BELOW_FLOOR_ZEROS),
          "floor flag", "LiH floor 1e-5");
    rc = aim_search_critical_points(ctx, lih, NULL, MAXCP, cps, &rep);
    int lih_sub = rc == AIM_OK && rep.n_written == 7 &&
                  aim_cp_regions(lih, 1e-5, rep.n_written, cps, region, &n_regions) == AIM_OK && n_regions == 1;
    for (int32_t j = 0; j < rep.n_written; ++j) {
        int want = (cps[j].rho >= 1e-5 && (cps[j].type == AIM_CP_ATTRACTOR || cps[j].type == AIM_CP_BOND)) ? 0 : -1;
        lih_sub = lih_sub && region[j] == want;
    }
    check(lih_sub, "below-floor attractors and bond points in cps", "LiH floor 1e-5");

    /* a p_x^2 + p_y^2 shell has a circle of maxima: degenerate zeros are flagged, not listed */
    const double Z1[1] = {1.0}, origin[3] = {0.0, 0.0, 0.0}, al1[1] = {0.8}, c1[1] = {1.0};
    const double occ2[2] = {1.0, 1.0}, Cp[6] = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0};
    const int32_t at0[1] = {0}, l1[1] = {1}, np1[1] = {1};
    aim_wfn *ring = aim_wfn_create_gto(1, Z1, origin, 1, at0, l1, np1, al1, c1, 1, 1, 2, occ2, Cp);
    check(ring != NULL, "model", "p ring");
    if (ring) {
        rc = aim_search_critical_points(ctx, ring, NULL, MAXCP, cps, &rep);
        printf("p ring       rc=%d flags=%d degenerate=%d listed=%d sum=%d\n", (int)rc, (int)rep.status_flags,
               (int)rep.n_degenerate, (int)rep.n_written, (int)rep.euler);
        check(rc == AIM_ERR_CONVERGE && (rep.status_flags & AIM_CPS_DEGENERATE_POINTS) && rep.n_degenerate > 0,
              "degenerate status", "p ring");
    }

    double flat[14 * MAXCP], r20[20];
    rc = aim_search_critical_points_flat(ctx, h2o, 0.0, 0.0, 0, MAXCP, flat, r20);
    check(rc == AIM_OK && r20[2] == 5.0 && r20[7] == 1.0 && flat[12] >= 1.0, "flat form", "H2O");

    check(aim_search_critical_points(ctx, NULL, NULL, MAXCP, cps, &rep) == AIM_ERR_ARG &&
              aim_search_critical_points(ctx, h2o, NULL, MAXCP, NULL, &rep) == AIM_ERR_ARG &&
              aim_search_critical_points(ctx, h2o, NULL, MAXCP, cps, NULL) == AIM_ERR_ARG,
          "argument checks", "H2O");

    aim_wfn_destroy(ring);
    aim_wfn_destroy(cluster);
    aim_wfn_destroy(cube);
    aim_wfn_destroy(h2co);
    aim_wfn_destroy(h2o);
    aim_wfn_destroy(lih);
    aim_wfn_destroy(tet);
    (void)test_stationary_spacetime(ctx);
    (void)test_spacetime_cps(ctx);
    aim_ctx_destroy(ctx);
    if (failures) {
        fprintf(stderr, "%d failure(s)\n", failures);
        return 1;
    }
    printf("critical-point search: all checks passed\n");
    return 0;
}
