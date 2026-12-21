/*
 * test_cps_orbit.c -- the critical-point search on orbit representatives
 *
 * A density with a certified group has |G| equivalent copies of every critical point, and the search looks for one of each:
 * it seeds one point of each orbit of nuclei, pair lines, centroids and shell directions, thins the seeds that fill space
 * to the fundamental domain, follows graph seeds from representatives only, unfolds what it finds by the group, evaluates
 * the density at one image of every orbit it unfolds, and searches the images of an orbit that fails that check as seeds.
 * The multipole approximate density samples one center of each orbit and rotates the real-harmonic coefficients (Wigner
 * D, l <= lmax) to the others. Small fixtures retain their direct --symmetry off parity checks. The ordinary automatic-symmetry
 * path also has raw topology references for H2CO, tetrahedrane and H2+, plus certified-group, orbit and closure checks for every
 * molecule. The direct ethane and benzene C1 comparisons remain available only as historical diagnostics.
 *
 *   1. water, ammonia, methane and ethylene (the native SCF, in the frames of their point groups): the list of points (kind,
 *      signature, position within the merge distance, eigenvalues of the Hessian) is that of the C1 search, with the operations
 *      that the state certified (4, 6, 24, 8), no orbit searched explicitly, and the work shrinks
 *      by the order of the group (with the 30 percent that the points on symmetry elements and the description of each orbit
 *      cost): the Newton iterations from the seeds, and the search without the mesh of the box faces. The mesh is evaluated
 *      once for each of its orbits, which is all that the group can give (a box that the group does not map onto itself
 *      leaves most of its mesh in orbits of one point): the table says what the mesh costs.
 *      The axes that at least half of the operations fix pointwise are scanned in one dimension (water and ammonia: one;
 *      ethylene: three; methane: none), which is how the symmetric search finds the maximum behind the lithium of LiH in
 *      the def2-TZVP basis, and the bond point before it, that no seed in the fundamental domain reaches.
 *   1b. the small wavefunctions of tests/data (diatomics, helium, water, a model of three Gaussians): the points, statuses and
 *      Poincare-Hopf sums of the two searches are the same, and the axes that are scanned. H2CO and tetrahedrane use the fixed
 *      point references from test_cps.c; H2+ reuses its separate-region and tail-maximum checks there. Where the large C1
 *      searches are omitted, every automatic point is reevaluated from the exact WFN density jet and the distinct points in
 *      each certified orbit are checked against the transformed density Hessian.
 *   1c. a chain of Gaussians on an axis that is not an axis of the laboratory, and a density callback that fails on the axis
 *      where only the scan calls it.
 *   2. a rigidly rotated methane: the group is found in its frame, the points are those of C1, and the work is that of the
 *      aligned molecule (the box mesh excepted).
 *   3. eight Gaussians on a cube with a group forced on a density that breaks it: the check at one image of an orbit fails,
 *      and the orbit is searched at its images, which finds the points of the C1 search.
 *   4. the multipole approximate density: the one that samples one center of each orbit equals the one that samples every
 *      center where the angular rule is invariant under the group (the rotated coefficients are the sampled ones), is
 *      invariant under the group to rounding where it is not (ammonia, ethane), and the seeded search finds the points of
 *      the C1 search with fewer calls of the density.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef AIM_SOURCE_DIR
#define AIM_SOURCE_DIR "."
#endif

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static void record_failure(char *buffer, size_t capacity, const char *format, ...)
{
    va_list ap;
    if (!buffer || capacity == 0u) {
        va_start(ap, format);
        vfprintf(stderr, format, ap);
        va_end(ap);
        fputc('\n', stderr);
        return;
    }
    size_t used = strlen(buffer);
    if (used >= capacity) return;
    if (used > 0u) {
        if (used + 1u >= capacity) return;
        buffer[used++] = '\n';
        buffer[used] = '\0';
    }
    va_start(ap, format);
    (void)vsnprintf(buffer + used, capacity - used, format, ap);
    va_end(ap);
}

#define JOB_CHECK(c, error, error_capacity, ...) \
    do { if (!(c)) { record_failure((error), (error_capacity), "FAIL: " __VA_ARGS__); return 1; } } while (0)

#define ANG AIM_ANGSTROM_TO_BOHR
#define MAXCP 512
#define MERGE_DIST 1e-4 /* cp.merge_dist: points closer than this are one point */

typedef struct {
    double  Z[16];
    double  xyz[48];
    int32_t n;
} molecule;

static void add_atom(molecule *m, double z, double x, double y, double zc)
{
    m->Z[m->n] = z;
    m->xyz[3 * m->n + 0] = x * ANG;
    m->xyz[3 * m->n + 1] = y * ANG;
    m->xyz[3 * m->n + 2] = zc * ANG;
    ++m->n;
}

/* The geometries of the symmetry audit (angstrom, in the frames of their point groups) */
static int build_molecule(const char *name, molecule *m)
{
    memset(m, 0, sizeof(*m));
    const double pi = 3.14159265358979323846;
    if (!strcmp(name, "water")) {
        const double r = 0.9572, th = 104.52 * pi / 180.0;
        const double hy = r * sin(0.5 * th), hz = -r * cos(0.5 * th);
        add_atom(m, 8, 0, 0, 0);
        add_atom(m, 1, 0, hy, hz);
        add_atom(m, 1, 0, -hy, hz);
    } else if (!strcmp(name, "ammonia")) {
        const double r = 1.012, th = 106.7 * pi / 180.0;
        const double sa = (2.0 / sqrt(3.0)) * sin(0.5 * th), ca = sqrt(1.0 - sa * sa);
        add_atom(m, 7, 0, 0, 0);
        for (int k = 0; k < 3; ++k) {
            const double ph = 2.0 * pi * k / 3.0;
            add_atom(m, 1, r * sa * cos(ph), r * sa * sin(ph), -r * ca);
        }
    } else if (!strcmp(name, "methane")) {
        const double a = 1.0870 / sqrt(3.0);
        add_atom(m, 6, 0, 0, 0);
        add_atom(m, 1, a, a, a);
        add_atom(m, 1, a, -a, -a);
        add_atom(m, 1, -a, a, -a);
        add_atom(m, 1, -a, -a, a);
    } else if (!strcmp(name, "ethylene")) {
        const double cc = 1.339 / 2.0, ch = 1.087, hcc = 121.3 * pi / 180.0;
        const double hx = cc + ch * cos(pi - hcc), hy = ch * sin(pi - hcc);
        add_atom(m, 6, cc, 0, 0);
        add_atom(m, 6, -cc, 0, 0);
        add_atom(m, 1, hx, hy, 0);
        add_atom(m, 1, hx, -hy, 0);
        add_atom(m, 1, -hx, hy, 0);
        add_atom(m, 1, -hx, -hy, 0);
    } else if (!strcmp(name, "ethane")) {
        const double cc = 1.5351 / 2.0, ch = 1.0940, hcc = 111.17 * pi / 180.0;
        const double rho = ch * sin(hcc), dz = ch * cos(hcc);
        add_atom(m, 6, 0, 0, cc);
        add_atom(m, 6, 0, 0, -cc);
        for (int k = 0; k < 3; ++k) {
            const double ph = 2.0 * pi * k / 3.0;
            add_atom(m, 1, rho * cos(ph), rho * sin(ph), cc + dz);
            add_atom(m, 1, rho * cos(ph + pi / 3.0), rho * sin(ph + pi / 3.0), -cc - dz);
        }
    } else if (!strcmp(name, "benzene")) {
        const double rc = 1.397, rh = 1.397 + 1.084;
        for (int k = 0; k < 6; ++k) add_atom(m, 6, rc * cos(2.0 * pi * k / 6.0), rc * sin(2.0 * pi * k / 6.0), 0);
        for (int k = 0; k < 6; ++k) add_atom(m, 1, rh * cos(2.0 * pi * k / 6.0), rh * sin(2.0 * pi * k / 6.0), 0);
    } else {
        return 0;
    }
    return 1;
}

/* a rigid rotation of the whole molecule: the symmetry elements leave the Cartesian axes */
static void rotate_molecule(molecule *m)
{
    const double a = 0.37, b = 0.61, c = 0.23;
    const double ca = cos(a), sa = sin(a), cb = cos(b), sb = sin(b), cc = cos(c), sc = sin(c);
    const double R[9] = {ca * cb, ca * sb * sc - sa * cc, ca * sb * cc + sa * sc,
                         sa * cb, sa * sb * sc + ca * cc, sa * sb * cc - ca * sc,
                         -sb,     cb * sc,                cb * cc};
    for (int i = 0; i < m->n; ++i) {
        const double x = m->xyz[3 * i], y = m->xyz[3 * i + 1], z = m->xyz[3 * i + 2];
        m->xyz[3 * i + 0] = R[0] * x + R[1] * y + R[2] * z;
        m->xyz[3 * i + 1] = R[3] * x + R[4] * y + R[5] * z;
        m->xyz[3 * i + 2] = R[6] * x + R[7] * y + R[8] * z;
    }
}

/* One test-level pool owns at most eight workers. Its per-task AIM contexts
 * are serial while OpenMP is active; without OpenMP, the jobs run in sequence
 * and each context retains the configured AIM pool. */
static int32_t cps_runtime_threads(void)
{
    int32_t threads = AIM_TEST_THREAD_COUNT;
    return threads > 8 ? 8 : threads;
}

static int32_t cps_outer_workers(int32_t task_count)
{
    int32_t workers = cps_runtime_threads();
    return workers < task_count ? workers : task_count;
}

static int32_t cps_task_context_threads(int32_t outer_workers)
{
#ifdef _OPENMP
    return outer_workers > 1 ? 1 : cps_runtime_threads();
#else
    (void)outer_workers;
    return cps_runtime_threads();
#endif
}

static int32_t cps_task_backend(int32_t outer_workers)
{
#ifdef _OPENMP
    return outer_workers > 1 ? AIM_EXEC_SERIAL : AIM_EXEC_OSTHREAD;
#else
    (void)outer_workers;
    return AIM_EXEC_OSTHREAD;
#endif
}

static int cps_progress_enabled(void)
{
    const char *value = getenv("AIM_CPS_ORBIT_PROGRESS");
    return value && strcmp(value, "1") == 0;
}

static double cps_progress_now(void)
{
    if (!cps_progress_enabled()) return 0.0;
#ifdef TIME_UTC
    struct timespec now;
    if (timespec_get(&now, TIME_UTC) == TIME_UTC)
        return (double)now.tv_sec + 1e-9 * (double)now.tv_nsec;
#endif
    return (double)time(NULL);
}

static void cps_progress(const char *phase, int32_t index, const char *name, double seconds, int32_t status)
{
    if (!cps_progress_enabled()) return;
    fprintf(stderr, "cps-orbit-progress phase=%s index=%d case=%s elapsed_s=%.3f status=%d\n",
            phase, (int)index, name ? name : "-", seconds, (int)status);
    fflush(stderr);
}

/* the native RHF of a molecule, computed once for the run of this test */
static aim_wfn *molecule_wfn(const char *name, int rotated)
{
    static aim_wfn *cache[16];
    static char     keys[16][24];
    static int      n_cached = 0;
    char key[24];
    snprintf(key, sizeof(key), "%s%s", name, rotated ? "*" : "");
    for (int i = 0; i < n_cached; ++i) {
        if (!strcmp(keys[i], key)) return cache[i];
    }
    molecule m;
    if (!build_molecule(name, &m) || n_cached >= 16) return NULL;
    if (rotated) rotate_molecule(&m);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, cps_runtime_threads());
    if (!ctx) return NULL;
    double e = 0.0;
    const double started = cps_progress_now();
    cps_progress("native-rhf-start", n_cached, key, 0.0, -1);
    aim_wfn *w = aim_wfn_from_geometry(ctx, m.n, m.Z, m.xyz, 0, 1, &e);
    cps_progress("native-rhf-done", n_cached, key, cps_progress_now() - started, w ? 0 : 1);
    if (w && cps_progress_enabled()) {
        fprintf(stderr,
                "cps-orbit-progress phase=native-rhf-report index=%d case=%s mode=%d group=%s operations=%d/%d/%d/%d "
                "reduced-builds=%d full-builds=%d newton-status=%d gradient=%.3e\n",
                (int)n_cached, key, (int)w->scf_sym.mode, w->scf_sym.label, (int)w->scf_sym.n_found,
                (int)w->scf_sym.n_basis, (int)w->scf_sym.n_verified, (int)w->scf_sym.n_used,
                (int)w->scf_sym.n_builds_reduced, (int)w->scf_sym.n_builds_full,
                (int)w->scf_sym.normal_newton_status, w->scf_sym.normal_newton_gradient_max);
        fflush(stderr);
    }
    aim_ctx_destroy(ctx);
    if (!w) return NULL;
    cache[n_cached] = w;
    snprintf(keys[n_cached], sizeof(keys[n_cached]), "%s", key);
    ++n_cached;
    return w;
}

typedef struct {
    aim_cp               cp[MAXCP];
    aim_cp_search_report rep;
    aim_cps_ext          ext;
    int32_t              rc;
} run_t;

/* A context in a symmetry mode: "off", "report" and "auto" (the default of the run: cp.seed_thinning is off, so that the search
 * has no group), and "thin": sym.mode auto with cp.seed_thinning on, the search on orbit representatives that this test
 * measures */
static aim_ctx *make_ctx_backend(const char *mode, int32_t backend, int32_t threads)
{
    aim_ctx *ctx = aim_ctx_create(backend, threads);
    if (!ctx) return NULL;
    const int thin = (strcmp(mode, "thin") == 0);
    if (aim_ctx_set_param_str(ctx, "sym.mode", thin ? "auto" : mode, NULL, 0) != AIM_OK ||
        (thin && aim_ctx_set_param_i64(ctx, "cp.seed_thinning", 1) != AIM_OK)) {
        aim_ctx_destroy(ctx);
        return NULL;
    }
    return ctx;
}

static aim_ctx *make_ctx_threads(const char *mode, int32_t threads)
{
    return make_ctx_backend(mode, AIM_EXEC_OSTHREAD, threads);
}

static aim_ctx *make_ctx(const char *mode)
{
    return make_ctx_threads(mode, cps_runtime_threads());
}

/* the exhaustive search of the exact density, as aim run makes it, in a symmetry mode */
static void exact_search_backend(const aim_wfn *w, const char *mode, int32_t backend, int32_t threads, run_t *r)
{
    aim_ctx *ctx = make_ctx_backend(mode, backend, threads);
    memset(r, 0, sizeof(*r));
    r->rc = ctx ? aim_cps_search_wfn_ext(ctx, w, NULL, MAXCP, r->cp, &r->rep, &r->ext) : AIM_ERR_ARG;
    aim_ctx_destroy(ctx);
}

static void exact_search(const aim_wfn *w, const char *mode, run_t *r)
{
    exact_search_backend(w, mode, AIM_EXEC_OSTHREAD, cps_runtime_threads(), r);
}

/* the points of b are those of a: kind, signature, position within the merge distance, eigenvalues of the Hessian (relative
 * to the largest) and the density, each point of a matched by a point of b that is matched by no other */
static int same_points_task(const aim_cp *a, int32_t na, const aim_cp *b, int32_t nb, double eig_tol, const char *label,
                            double *worst_pos, double *worst_eig, char *error, size_t error_capacity)
{
    char used[MAXCP];
    memset(used, 0, sizeof(used));
    *worst_pos = 0.0;
    *worst_eig = 0.0;
    if (na != nb) {
        record_failure(error, error_capacity, "FAIL: %s: %d points against %d", label, (int)na, (int)nb);
        return 0;
    }
    for (int32_t i = 0; i < na; ++i) {
        int32_t best = -1;
        double bd = 1e300;
        for (int32_t j = 0; j < nb; ++j) {
            if (used[j] || a[i].type != b[j].type) continue;
            const double d = sqrt((a[i].xyz[0] - b[j].xyz[0]) * (a[i].xyz[0] - b[j].xyz[0]) +
                                  (a[i].xyz[1] - b[j].xyz[1]) * (a[i].xyz[1] - b[j].xyz[1]) +
                                  (a[i].xyz[2] - b[j].xyz[2]) * (a[i].xyz[2] - b[j].xyz[2]));
            if (d < bd) { bd = d; best = j; }
        }
        if (best < 0 || bd > MERGE_DIST) {
            record_failure(error, error_capacity,
                           "FAIL: %s: the point %d (type %d at %.6f %.6f %.6f) has no partner within %.1e (nearest %.3e)",
                           label, (int)i, (int)a[i].type, a[i].xyz[0], a[i].xyz[1], a[i].xyz[2], MERGE_DIST, bd);
            return 0;
        }
        used[best] = 1;
        const aim_cp *q = &b[best];
        if (a[i].signature != q->signature || a[i].rank != q->rank) {
            record_failure(error, error_capacity, "FAIL: %s: the point %d differs in signature or rank", label, (int)i);
            return 0;
        }
        double big = 0.0, de = 0.0;
        for (int k = 0; k < 3; ++k) {
            big = fmax(big, fabs(a[i].hess_eig[k]));
            de = fmax(de, fabs(a[i].hess_eig[k] - q->hess_eig[k]));
        }
        if (de > eig_tol * big || fabs(a[i].rho - q->rho) > 1e-5 * fabs(a[i].rho)) {
            record_failure(error, error_capacity, "FAIL: %s: the point %d differs in its Hessian (%.3e relative) or its density",
                    label, (int)i,
                    big > 0.0 ? de / big : de);
            return 0;
        }
        *worst_pos = fmax(*worst_pos, bd);
        *worst_eig = fmax(*worst_eig, big > 0.0 ? de / big : de);
    }
    return 1;
}

static int same_points(const aim_cp *a, int32_t na, const aim_cp *b, int32_t nb, double eig_tol, const char *label,
                       double *worst_pos, double *worst_eig)
{
    return same_points_task(a, na, b, nb, eig_tol, label, worst_pos, worst_eig, NULL, 0u);
}

typedef struct {
    double rho;
    double hess[9];
    double eig[3];
} exact_cp_jet;

static int eval_exact_cp_jet_task(const aim_wfn *w, const double xyz[3], exact_cp_jet *out, const char *label,
                                  char *error, size_t error_capacity)
{
    double d[10];
    int32_t mask = 0;
    const int32_t rc = aim_eval_density_jet(w, xyz, 2, d, NULL, NULL, &mask);
    /* AIM_ERR_PRECISION still writes the evaluated jet; the C1 parity check compared these same numeric quantities. */
    if (rc != AIM_OK && rc != AIM_ERR_PRECISION) {
        record_failure(error, error_capacity, "FAIL: %s: exact density jet status %d", label, (int)rc);
        return 0;
    }
    out->rho = d[0];
    out->hess[0] = d[4]; out->hess[1] = d[5]; out->hess[2] = d[6];
    out->hess[3] = d[5]; out->hess[4] = d[7]; out->hess[5] = d[8];
    out->hess[6] = d[6]; out->hess[7] = d[8]; out->hess[8] = d[9];
    aim_jacobi_sym(3, out->hess, out->eig, NULL);
    if (!isfinite(out->rho) || !isfinite(out->eig[0]) || !isfinite(out->eig[1]) || !isfinite(out->eig[2])) {
        record_failure(error, error_capacity, "FAIL: %s: non-finite exact density or Hessian eigenvalue", label);
        return 0;
    }
    return 1;
}

static int32_t cp_image_index_task(const aim_cp *cp, int32_t n, const double xyz[3], double *distance)
{
    int32_t best = -1;
    double best_d2 = 1e300;
    for (int32_t i = 0; i < n; ++i) {
        const double dx = cp[i].xyz[0] - xyz[0];
        const double dy = cp[i].xyz[1] - xyz[1];
        const double dz = cp[i].xyz[2] - xyz[2];
        const double d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < best_d2) { best_d2 = d2; best = i; }
    }
    if (distance) *distance = sqrt(best_d2);
    return best;
}

/* The direct C1 comparisons used to anchor both the CP inventory and the density values at those points. For the
 * large cases that no longer run a second search, reevaluate every reported CP from the WFN and verify each distinct
 * point in its certified orbit against an exact density/Hessian evaluation at the transformed coordinate. */
static int exact_auto_points_task(const aim_wfn *w, const aim_cp *cp, int32_t n, const aim_sym_group *grp,
                                  const char *label, char *error, size_t error_capacity)
{
    exact_cp_jet exact[MAXCP];
    int32_t representative[MAXCP];
    if (n < 0 || n > MAXCP || !grp || grp->n_ops <= 0 || grp->n_ops > AIM_SYM_MAX_OPS || !grp->ops) {
        record_failure(error, error_capacity, "FAIL: %s: invalid exact pointwise check dimensions", label);
        return 0;
    }
    for (int32_t i = 0; i < n; ++i) {
        if (!eval_exact_cp_jet_task(w, cp[i].xyz, &exact[i], label, error, error_capacity)) return 0;
        double big = 0.0, de = 0.0;
        for (int k = 0; k < 3; ++k) {
            big = fmax(big, fabs(cp[i].hess_eig[k]));
            de = fmax(de, fabs(cp[i].hess_eig[k] - exact[i].eig[k]));
        }
        if (de > 1e-5 * big || fabs(cp[i].rho - exact[i].rho) > 1e-5 * fabs(cp[i].rho)) {
            record_failure(error, error_capacity,
                           "FAIL: %s: point %d differs from its exact WFN density/Hessian (%.3e relative)",
                           label, (int)i, big > 0.0 ? de / big : de);
            return 0;
        }
        int32_t rank = 0, sig = 0;
        for (int k = 0; k < 3; ++k) {
            if (big > 0.0 && fabs(exact[i].eig[k]) > 1e-10 * big) {
                ++rank;
                sig += exact[i].eig[k] > 0.0 ? 1 : -1;
            }
        }
        int32_t type = AIM_CP_DEGENERATE;
        if (rank == 3) {
            type = (sig == -3) ? AIM_CP_ATTRACTOR : (sig == -1) ? AIM_CP_BOND :
                   (sig == 1) ? AIM_CP_RING : AIM_CP_CAGE;
        }
        if (rank != cp[i].rank || sig != cp[i].signature || type != cp[i].type) {
            record_failure(error, error_capacity,
                           "FAIL: %s: point %d exact Hessian has type/signature/rank %d/%d/%d, reported %d/%d/%d",
                           label, (int)i, (int)type, (int)sig, (int)rank,
                           (int)cp[i].type, (int)cp[i].signature, (int)cp[i].rank);
            return 0;
        }
    }

    const double merge2 = MERGE_DIST * MERGE_DIST;
    for (int32_t i = 0; i < n; ++i) {
        int32_t rep = i;
        for (int32_t g = 0; g < grp->n_ops; ++g) {
            double image[3], distance = 0.0;
            aim_sym_apply_point(&grp->ops[g], grp->com, cp[i].xyz, image);
            const int32_t hit = cp_image_index_task(cp, n, image, &distance);
            if (hit < 0 || distance > MERGE_DIST) {
                record_failure(error, error_capacity,
                               "FAIL: %s: point %d symmetry image %d has no reported CP within %.1e (nearest %.3e)",
                               label, (int)i, (int)g, MERGE_DIST, distance);
                return 0;
            }
            if (cp[hit].rank != cp[i].rank || cp[hit].signature != cp[i].signature || cp[hit].type != cp[i].type) {
                record_failure(error, error_capacity,
                               "FAIL: %s: point %d symmetry image %d has inconsistent CP type/signature/rank",
                               label, (int)i, (int)g);
                return 0;
            }
            if (hit < rep) rep = hit;
        }
        representative[i] = rep;
    }

    for (int32_t i = 0; i < n; ++i) {
        if (representative[i] != i) continue;
        double images[AIM_SYM_MAX_OPS][3];
        int32_t n_images = 1;
        memcpy(images[0], cp[i].xyz, 3u * sizeof(double));
        for (int32_t g = 0; g < grp->n_ops; ++g) {
            double image[3];
            aim_sym_apply_point(&grp->ops[g], grp->com, cp[i].xyz, image);
            int duplicate = 0;
            for (int32_t q = 0; q < n_images; ++q) {
                const double dx = images[q][0] - image[0];
                const double dy = images[q][1] - image[1];
                const double dz = images[q][2] - image[2];
                if (dx * dx + dy * dy + dz * dz <= merge2) { duplicate = 1; break; }
            }
            if (duplicate) continue;
            if (n_images >= AIM_SYM_MAX_OPS) {
                record_failure(error, error_capacity, "FAIL: %s: point %d has too many distinct symmetry images",
                               label, (int)i);
                return 0;
            }
            memcpy(images[n_images++], image, 3u * sizeof(double));
            exact_cp_jet image_jet;
            if (!eval_exact_cp_jet_task(w, image, &image_jet, label, error, error_capacity)) return 0;
            double expected_hess[9];
            aim_sym_apply_tensor2(&grp->ops[g], 0, exact[i].hess, expected_hess);
            double hess_scale = fmax(fabs(exact[i].eig[0]), fmax(fabs(exact[i].eig[1]), fabs(exact[i].eig[2])));
            double hess_diff = 0.0;
            for (int k = 0; k < 9; ++k) hess_diff = fmax(hess_diff, fabs(expected_hess[k] - image_jet.hess[k]));
            if (hess_diff > 1e-5 * hess_scale ||
                fabs(image_jet.rho - exact[i].rho) > 1e-5 * fabs(exact[i].rho)) {
                record_failure(error, error_capacity,
                               "FAIL: %s: symmetry image of point %d differs in exact density/Hessian (%.3e relative)",
                               label, (int)i, hess_scale > 0.0 ? hess_diff / hess_scale : hess_diff);
                return 0;
            }
        }
    }
    return 1;
}

typedef struct cp_reference {
    int32_t signature;
    double xyz[3];
} cp_reference;

/* Independent signature/coordinate references repeated from tests/test_cps.c. */
static const cp_reference ref_h2co[7] = {
    {-3, {0.00000000, -1.75860649, -1.09700461}}, {-3, {0.00000000, 0.00000000, 0.00000101}},
    {-3, {0.00000000, 0.00000000, 2.27711413}},   {-3, {0.00000000, 1.75860649, -1.09700461}},
    {-1, {0.00000000, -1.16208145, -0.72843316}}, {-1, {0.00000000, 0.00000000, 0.75958674}},
    {-1, {0.00000000, 1.16208145, -0.72843316}}};

static const cp_reference ref_tetrahedrane[23] = {
    {-3, {-2.11340467, -2.11340467, 2.11340467}},   {-3, {-2.11340467, 2.11340467, -2.11340467}},
    {-3, {-0.97579223, -0.97579223, 0.97579223}},   {-3, {-0.97579223, 0.97579223, -0.97579223}},
    {-3, {0.97579223, -0.97579223, -0.97579223}},   {-3, {0.97579223, 0.97579223, 0.97579223}},
    {-3, {2.11340467, -2.11340467, -2.11340467}},   {-3, {2.11340467, 2.11340467, 2.11340467}},
    {-1, {-1.73326312, -1.73326312, 1.73326312}},   {-1, {-1.73326312, 1.73326312, -1.73326312}},
    {-1, {-1.12852901, 0.00000000, 0.00000000}},    {-1, {0.00000000, -1.12852901, 0.00000000}},
    {-1, {0.00000000, 0.00000000, -1.12852901}},    {-1, {0.00000000, 0.00000000, 1.12852901}},
    {-1, {0.00000000, 1.12852901, 0.00000000}},     {-1, {1.12852901, 0.00000000, 0.00000000}},
    {-1, {1.73326312, -1.73326312, -1.73326312}},   {-1, {1.73326312, 1.73326312, 1.73326312}},
    {1, {-0.38918510, -0.38918510, -0.38918510}},   {1, {-0.38918510, 0.38918510, 0.38918510}},
    {1, {0.38918510, -0.38918510, 0.38918510}},     {1, {0.38918510, 0.38918510, -0.38918510}},
    {3, {0.00000000, 0.00000000, 0.00000000}}};

static int reference_points_task(const aim_cp *cps, int32_t n, const cp_reference *ref, int32_t n_ref,
                                 const int32_t want[4], int32_t want_euler, const char *label,
                                 char *error, size_t error_capacity)
{
    char used[MAXCP] = {0};
    int32_t counts[4] = {0, 0, 0, 0};
    if (n != n_ref) {
        record_failure(error, error_capacity, "FAIL: %s: %d critical points, expected %d", label, (int)n, (int)n_ref);
        return 0;
    }
    for (int32_t i = 0; i < n; ++i) {
        int32_t kind = (cps[i].signature + 3) / 2;
        if (kind < 0 || kind > 3 || (kind == 0 && cps[i].type != AIM_CP_ATTRACTOR) ||
            (kind == 1 && cps[i].type != AIM_CP_BOND) || (kind == 2 && cps[i].type != AIM_CP_RING) ||
            (kind == 3 && cps[i].type != AIM_CP_CAGE)) {
            record_failure(error, error_capacity, "FAIL: %s: point %d has inconsistent type/signature", label, (int)i);
            return 0;
        }
        ++counts[kind];
    }
    if (memcmp(counts, want, sizeof(counts)) != 0 || counts[0] - counts[1] + counts[2] - counts[3] != want_euler) {
        record_failure(error, error_capacity,
                       "FAIL: %s: topology (%d,%d,%d,%d), Euler %d; expected (%d,%d,%d,%d), Euler %d", label,
                       (int)counts[0], (int)counts[1], (int)counts[2], (int)counts[3],
                       (int)(counts[0] - counts[1] + counts[2] - counts[3]),
                       (int)want[0], (int)want[1], (int)want[2], (int)want[3], (int)want_euler);
        return 0;
    }
    for (int32_t i = 0; i < n_ref; ++i) {
        int32_t hit = -1;
        for (int32_t j = 0; j < n; ++j) {
            if (used[j] || cps[j].signature != ref[i].signature) continue;
            const double dx = cps[j].xyz[0] - ref[i].xyz[0];
            const double dy = cps[j].xyz[1] - ref[i].xyz[1];
            const double dz = cps[j].xyz[2] - ref[i].xyz[2];
            if (sqrt(dx * dx + dy * dy + dz * dz) < 2e-5) {
                if (hit >= 0) {
                    record_failure(error, error_capacity, "FAIL: %s: reference point %d matched more than once", label, (int)i);
                    return 0;
                }
                hit = j;
            }
        }
        if (hit < 0) {
            record_failure(error, error_capacity,
                           "FAIL: %s: reference point %d (%d at %.6f %.6f %.6f) is missing", label, (int)i,
                           (int)ref[i].signature, ref[i].xyz[0], ref[i].xyz[1], ref[i].xyz[2]);
            return 0;
        }
        used[hit] = 1;
    }
    return 1;
}

static void search_box(const double *xyz, int32_t n, double margin, double lo[3], double hi[3])
{
    for (int i = 0; i < 3; ++i) {
        lo[i] = hi[i] = xyz[i];
        for (int32_t a = 1; a < n; ++a) {
            lo[i] = fmin(lo[i], xyz[3 * a + i]);
            hi[i] = fmax(hi[i], xyz[3 * a + i]);
        }
        lo[i] -= margin;
        hi[i] += margin;
    }
}

/* the operations of grp that take the box of the search onto itself (its corners onto its corners) */
static int32_t box_group_order(const aim_sym_group *grp, const double *xyz, int32_t n, double margin)
{
    double lo[3], hi[3];
    search_box(xyz, n, margin, lo, hi);
    int32_t count = 0;
    for (int32_t g = 0; g < grp->n_ops; ++g) {
        int ok = 1;
        for (int c = 0; c < 8 && ok; ++c) {
            const double p[3] = {(c & 1) ? hi[0] : lo[0], (c & 2) ? hi[1] : lo[1], (c & 4) ? hi[2] : lo[2]};
            double img[3];
            aim_sym_apply_point(&grp->ops[g], grp->com, p, img);
            for (int i = 0; i < 3; ++i) {
                if (fabs(img[i] - lo[i]) > 1e-5 && fabs(img[i] - hi[i]) > 1e-5) ok = 0;
            }
        }
        count += ok ? 1 : 0;
    }
    return count;
}

typedef struct {
    double  x[3];
    int32_t idx;
} mesh_point;

static int cmp_mesh_x(const void *a, const void *b)
{
    const double d = ((const mesh_point *)a)->x[0] - ((const mesh_point *)b)->x[0];
    return (d > 0.0) - (d < 0.0);
}

/* The orbits of the mesh of 41 x 41 points on each of the six faces of the box under the group (a point on an edge or at a
 * corner belongs to two or three faces and is one point): the fewest points that give the density on the whole mesh. A
 * point counts when no operation (the identity included) takes it to a point of the mesh of a lower index. */
static int32_t mesh_orbits(const aim_sym_group *grp, const double *xyz, int32_t n, double margin, double tol)
{
    enum { N = 41 };
    const int32_t M = 6 * N * N;
    double lo[3], hi[3];
    search_box(xyz, n, margin, lo, hi);
    mesh_point *mesh = (mesh_point *)malloc((size_t)M * sizeof(mesh_point));
    mesh_point *sorted = (mesh_point *)malloc((size_t)M * sizeof(mesh_point));
    if (!mesh || !sorted) {
        free(mesh);
        free(sorted);
        return -1;
    }
    int32_t k = 0;
    for (int axis = 0; axis < 3; ++axis) {
        const int u = (axis + 1) % 3, v = (axis + 2) % 3;
        for (int side = 0; side < 2; ++side) {
            for (int i = 0; i < N * N; ++i, ++k) {
                mesh[k].x[axis] = side ? hi[axis] : lo[axis];
                mesh[k].x[u] = lo[u] + (hi[u] - lo[u]) * (i / N) / (N - 1);
                mesh[k].x[v] = lo[v] + (hi[v] - lo[v]) * (i % N) / (N - 1);
                mesh[k].idx = k;
            }
        }
    }
    memcpy(sorted, mesh, (size_t)M * sizeof(mesh_point));
    qsort(sorted, (size_t)M, sizeof(mesh_point), cmp_mesh_x);
    int32_t count = 0;
    for (int32_t a = 0; a < M; ++a) {
        int dominated = 0;
        for (int32_t g = 0; g < grp->n_ops && !dominated; ++g) {
            double img[3];
            aim_sym_apply_point(&grp->ops[g], grp->com, mesh[a].x, img);
            int32_t lo_i = 0, hi_i = M;
            while (lo_i < hi_i) { /* the first point whose first coordinate is within tol of the image's */
                const int32_t mid = (lo_i + hi_i) / 2;
                if (sorted[mid].x[0] < img[0] - tol) lo_i = mid + 1; else hi_i = mid;
            }
            for (int32_t q = lo_i; q < M && sorted[q].x[0] <= img[0] + tol && !dominated; ++q) {
                if (sorted[q].idx < a && fabs(sorted[q].x[1] - img[1]) <= tol && fabs(sorted[q].x[2] - img[2]) <= tol) dominated = 1;
            }
        }
        if (!dominated) ++count;
    }
    free(mesh);
    free(sorted);
    return count;
}

/* ---------------------------------------------------------------------------------------------------------------
 * 1 and 2. the molecules
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct {
    int64_t eval_off, eval_sym, seeds_off, seeds_sym, faces_off, faces_sym;
    int32_t n_ops, box_ops;
} counters;

static int test_molecule(const char *name, int expect_atoms, int expect_ops, int expect_c1_parity, int check_default_auto,
                         int rotated, const aim_wfn *w, int32_t backend, int32_t threads, counters *out,
                         char *report, size_t report_capacity, char *error, size_t error_capacity)
{
    JOB_CHECK(w != NULL, error, error_capacity, "%s: native RHF", name);
    JOB_CHECK(w->n_atoms == expect_atoms, error, error_capacity,
              "%s: %d nuclei, expected %d", name, (int)w->n_atoms, expect_atoms);
    /* the group the search is given: the certified group of the wavefunction, restricted to its centers */
    aim_ctx *ctx = make_ctx_backend("thin", backend, threads);
    JOB_CHECK(ctx != NULL, error, error_capacity, "context");
    aim_sym_group grp;
    JOB_CHECK(aim_sym_get_wfn(ctx, w, &grp) == AIM_OK, error, error_capacity, "%s: the group", name);
    (void)aim_sym_group_filter_sites(ctx, &grp, w->n_atoms, w->atom_xyz, "critical-point search");
    aim_ctx_destroy(ctx);

    run_t *off = expect_c1_parity ? (run_t *)malloc(sizeof(run_t)) : NULL;
    run_t *sym = (run_t *)malloc(sizeof(run_t));
    JOB_CHECK(sym && (!expect_c1_parity || off), error, error_capacity, "memory");
    if (off) exact_search_backend(w, "off", backend, threads, off);
    exact_search_backend(w, "thin", backend, threads, sym);
    JOB_CHECK(sym->rc == AIM_OK && (!off || off->rc == AIM_OK), error, error_capacity,
              "%s: search status %d (auto) %d (off)", name, (int)sym->rc, off ? (int)off->rc : -1);
    if (!off) {
        if (!exact_auto_points_task(w, sym->cp, sym->rep.n_written, &grp, name, error, error_capacity)) {
            aim_sym_group_free(&grp);
            free(sym);
            return 1;
        }
    }
    if (check_default_auto) {
        /* the default (cp.seed_thinning off): the group plays no part, and the search is that of --symmetry off, call for call */
        run_t *def = (run_t *)malloc(sizeof(run_t));
        JOB_CHECK(def != NULL && off != NULL, error, error_capacity, "memory");
        exact_search_backend(w, "auto", backend, threads, def);
        JOB_CHECK(def->rc == off->rc && def->ext.n_ops_used == 1 && def->ext.n_eval == off->ext.n_eval && def->ext.n_axes_scanned == 0 &&
                      def->rep.n_written == off->rep.n_written &&
                      memcmp(def->cp, off->cp, sizeof(aim_cp) * (size_t)off->rep.n_written) == 0,
                  error, error_capacity,
                  "%s: the default search is not that of --symmetry off: %lld evaluations against %lld, %d operations used", name,
                  (long long)def->ext.n_eval, (long long)off->ext.n_eval, (int)def->ext.n_ops_used);
        free(def);
    }
    const int32_t sym_euler = sym->rep.counts_nbrc[0] - sym->rep.counts_nbrc[1] +
                              sym->rep.counts_nbrc[2] - sym->rep.counts_nbrc[3];
    JOB_CHECK(sym->rep.euler == 1 && sym_euler == sym->rep.euler &&
                  sym->rep.counts_nbrc[0] + sym->rep.counts_nbrc[1] + sym->rep.counts_nbrc[2] +
                      sym->rep.counts_nbrc[3] == sym->rep.n_written,
              error, error_capacity,
              "%s: auto topology has %d points, counts (%d,%d,%d,%d), Euler %d", name, (int)sym->rep.n_written,
              (int)sym->rep.counts_nbrc[0], (int)sym->rep.counts_nbrc[1], (int)sym->rep.counts_nbrc[2],
              (int)sym->rep.counts_nbrc[3], (int)sym->rep.euler);
    if (off) {
        JOB_CHECK(off->rep.euler == 1, error, error_capacity, "%s: C1 Poincare-Hopf sum %d", name, (int)off->rep.euler);
    }
    double wp = 0.0, we = 0.0;
    if (off) {
        JOB_CHECK(same_points_task(off->cp, off->rep.n_written, sym->cp, sym->rep.n_written, 1e-5, name, &wp, &we,
                                   error, error_capacity),
                  error, error_capacity, "%s: the points of the symmetric search are not those of the C1 search", name);
    }
    JOB_CHECK(sym->ext.n_ops_used == expect_ops && grp.n_ops == expect_ops, error, error_capacity,
              "%s: %d operations used (%d certified), expected %d", name, (int)sym->ext.n_ops_used, (int)grp.n_ops, expect_ops);
    if (off) JOB_CHECK(off->ext.n_ops_used == 1, error, error_capacity, "%s: the C1 search used %d operations", name,
                       (int)off->ext.n_ops_used);
    JOB_CHECK(sym->ext.n_orbits_explicit == 0, error, error_capacity, "%s: %d orbits failed their check", name,
              (int)sym->ext.n_orbits_explicit);
    /* the axes that at least half of the operations fix pointwise: the C2 axis of water, the C3 axis of ammonia and of ethane, the
     * C6 axis of benzene, the three C2 axes of ethylene; none in methane (C3 axes: 6 of 24 operations) */
    {
        const int want = !strcmp(name, "ethylene") ? 3 : (!strcmp(name, "methane") ? 0 : 1);
        JOB_CHECK(sym->ext.n_axes_scanned == want && (!off || off->ext.n_axes_scanned == 0), error, error_capacity,
                  "%s: %d axes scanned (expected %d), %d in the C1 search", name,
                  (int)sym->ext.n_axes_scanned, want, off ? (int)off->ext.n_axes_scanned : 0);
    }
    JOB_CHECK(sym->ext.n_orbits_unfolded > 0 && sym->ext.n_eval_verify > 0, error, error_capacity,
              "%s: no orbit was unfolded and checked", name);

    const int64_t eo = off ? off->ext.n_eval : 0, es = sym->ext.n_eval;
    const int64_t so = off ? off->ext.n_eval_seeds : 0, ss = sym->ext.n_eval_seeds;
    const int64_t fo = off ? off->ext.n_eval_faces : 6 * 41 * 41, fs = sym->ext.n_eval_faces;
    const int32_t G = expect_ops;
    const int32_t box_ops = box_group_order(&grp, w->atom_xyz, w->n_atoms, 12.0);
    const int32_t orbits = mesh_orbits(&grp, w->atom_xyz, w->n_atoms, 12.0, grp.site_tol > 0.0 ? grp.site_tol : 1e-6);
    JOB_CHECK(!off || fo == 6 * 41 * 41, error, error_capacity, "%s: the C1 mesh has %lld evaluations", name, (long long)fo);
    JOB_CHECK(orbits > 0 && fs == orbits, error, error_capacity,
              "%s: the mesh is evaluated at %lld points, its orbits are %d", name, (long long)fs, (int)orbits);
    if (off) {
        (void)snprintf(report, report_capacity,
                       "%-8s%s |G|=%2d box %2d | seeds started %5lld -> %4lld | evaluations %7lld -> %6lld (%.4f; 1.3/|G| = %.4f) | seeds %7lld -> %6lld "
                       "(%.4f) | without the mesh %7lld -> %6lld (%.4f) | mesh %5lld -> %5lld | check %lld, ascents %lld -> %lld\n"
                       "         worst position difference %.2e bohr, worst eigenvalue difference %.2e (relative)\n",
                       name, rotated ? "*" : " ", (int)G, (int)box_ops, (long long)off->ext.n_seeds_started,
                       (long long)sym->ext.n_seeds_started, (long long)eo, (long long)es,
                       (double)es / (double)eo, 1.3 / (double)G, (long long)so, (long long)ss, (double)ss / (double)so,
                       (long long)(eo - fo), (long long)(es - fs), (double)(es - fs) / (double)(eo - fo), (long long)fo,
                       (long long)fs, (long long)sym->ext.n_eval_verify, (long long)off->ext.n_eval_attractors,
                       (long long)sym->ext.n_eval_attractors, wp, we);
    } else {
        (void)snprintf(report, report_capacity,
                       "%-8s auto |G|=%2d box %2d | points %2d (%d,%d,%d,%d), Euler %d | mesh %5lld / %5d | check %lld, axes %d\n",
                       name, (int)G, (int)box_ops, (int)sym->rep.n_written, (int)sym->rep.counts_nbrc[0],
                       (int)sym->rep.counts_nbrc[1], (int)sym->rep.counts_nbrc[2], (int)sym->rep.counts_nbrc[3],
                       (int)sym->rep.euler, (long long)fs, (int)orbits, (long long)sym->ext.n_eval_verify,
                       (int)sym->ext.n_axes_scanned);
    }
    /* the work divides by the order of the group, with the slack of the points on symmetry elements and of the description
     * of each orbit: the iterations from the seeds, and the search without the mesh of the box. The Halton points of the
     * fundamental domain are a count that depends on the orientation of the molecule, so a rotated one has 20 percent more. */
    const double slack = rotated ? 1.6 : 1.3;
    if (off) {
        JOB_CHECK((double)ss * (double)G <= slack * (double)so, error, error_capacity,
                  "%s: the iterations from the seeds are %lld against %lld (%.4f, bound %.4f)", name,
                  (long long)ss, (long long)so, (double)ss / (double)so, slack / (double)G);
        JOB_CHECK((double)(es - fs) * (double)G <= slack * (double)(eo - fo), error, error_capacity,
                  "%s: the search without the mesh is %lld against %lld (%.4f, bound %.4f)", name,
                  (long long)(es - fs), (long long)(eo - fo), (double)(es - fs) / (double)(eo - fo), slack / (double)G);
        JOB_CHECK(sym->ext.n_seeds_started * 2 <= off->ext.n_seeds_started, error, error_capacity,
                  "%s: %lld seeds started against %lld", name,
                  (long long)sym->ext.n_seeds_started, (long long)off->ext.n_seeds_started);
    }
    /* the whole search, mesh included, at 1.3/|G| of the C1 search: where the group maps the box onto itself (water, methane,
     * ethylene) the mesh divides by the order of the group, and in benzene (8 of 24) the mesh is a twentieth of the search.
     * The box of ammonia (2 of 6) and of ethane (4 of 12) leaves most of the mesh in orbits of one point, so that their total
     * is the printed ratio above the bound, 10 and 3 percent, and the bound is asserted on what the group does divide. */
    if (off && !rotated && strcmp(name, "ammonia") != 0 && strcmp(name, "ethane") != 0) {
        JOB_CHECK((double)es * (double)G <= 1.3 * (double)eo, error, error_capacity,
                  "%s: the search is %lld evaluations against %lld (%.4f, bound %.4f)", name,
                  (long long)es, (long long)eo, (double)es / (double)eo, 1.3 / (double)G);
    }
    out->eval_off = eo;
    out->eval_sym = es;
    out->seeds_off = so;
    out->seeds_sym = ss;
    out->faces_off = fo;
    out->faces_sym = fs;
    out->n_ops = G;
    out->box_ops = box_ops;
    aim_sym_group_free(&grp);
    free(off);
    free(sym);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------
 * 1b. WFX data: small fixtures keep direct C1 parity, while the larger H2CO and tetrahedrane auto searches use the independent
 *     raw critical-point references from test_cps.c. H2+ reuses its raw topology and separate-region invariants.
 * ------------------------------------------------------------------------------------------------------------ */

/* the flags that describe the density and not the seeds that happened to reach below the floor or a point without a Hessian */
#define STRUCTURAL_FLAGS (AIM_CPS_PH_MISMATCH | AIM_CPS_TRUNCATED | AIM_CPS_DENSITY_AT_BOX | AIM_CPS_SOURCE_FAILED | AIM_CPS_SEPARATE_REGIONS)

static int test_data_file(const char *file, int expect_atoms, int expect_n, int expect_axes,
                          int32_t backend, int32_t threads,
                          int expect_ops, int run_c1, int reference_kind,
                          char *report, size_t report_capacity, char *error, size_t error_capacity)
{
    char path[1024];
    int32_t fmt = 0, perm = 0, st = 0;
    double oerr = 1.0;
    snprintf(path, sizeof(path), "%s/tests/data/%s", AIM_SOURCE_DIR, file);
    aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &perm, &st);
    JOB_CHECK(w != NULL, error, error_capacity, "%s: cannot load (status %d)", file, (int)st);
    JOB_CHECK(w->n_atoms == expect_atoms, error, error_capacity,
              "%s: %d nuclei, expected %d", file, (int)w->n_atoms, expect_atoms);
    aim_ctx *ctx = make_ctx_backend("thin", backend, threads);
    JOB_CHECK(ctx != NULL, error, error_capacity, "%s: symmetry context", file);
    aim_sym_group grp;
    JOB_CHECK(aim_sym_get_wfn(ctx, w, &grp) == AIM_OK, error, error_capacity, "%s: certified group", file);
    (void)aim_sym_group_filter_sites(ctx, &grp, w->n_atoms, w->atom_xyz, "critical-point search");
    if (expect_ops > 0) {
        JOB_CHECK(grp.n_ops == expect_ops, error, error_capacity,
                  "%s: certified group has %d operations, expected %d", file, (int)grp.n_ops, expect_ops);
    }
    const int32_t expected_mesh_orbits = mesh_orbits(&grp, w->atom_xyz, w->n_atoms, 12.0,
                                                      grp.site_tol > 0.0 ? grp.site_tol : 1e-6);
    JOB_CHECK(expected_mesh_orbits > 0, error, error_capacity, "%s: the certified group has no box-face mesh orbits", file);
    aim_ctx_destroy(ctx);

    run_t *off = run_c1 ? (run_t *)malloc(sizeof(run_t)) : NULL;
    run_t *sym = (run_t *)malloc(sizeof(run_t));
    JOB_CHECK(sym && (!run_c1 || off), error, error_capacity, "memory");
    if (off) exact_search_backend(w, "off", backend, threads, off);
    exact_search_backend(w, "thin", backend, threads, sym);

    if (!off) {
        if (!exact_auto_points_task(w, sym->cp, sym->rep.n_written, &grp, file, error, error_capacity)) {
            aim_sym_group_free(&grp);
            free(sym);
            aim_wfn_destroy(w);
            return 1;
        }
    }
    aim_sym_group_free(&grp);

    if (off) {
        JOB_CHECK(off->rc == sym->rc && ((off->rep.status_flags ^ sym->rep.status_flags) & STRUCTURAL_FLAGS) == 0 &&
                      off->rep.euler == sym->rep.euler,
                  error, error_capacity,
                  "%s: status %d against %d, flags %d against %d, Poincare-Hopf sum %d against %d", file,
                  (int)sym->rc, (int)off->rc, (int)sym->rep.status_flags, (int)off->rep.status_flags,
                  (int)sym->rep.euler, (int)off->rep.euler);
        JOB_CHECK(off->ext.n_ops_used == 1 && off->ext.n_axes_scanned == 0, error, error_capacity,
                  "%s: C1 used %d operations and scanned %d axes", file,
                  (int)off->ext.n_ops_used, (int)off->ext.n_axes_scanned);
    }
    if (reference_kind == 1) {
        static const int32_t counts[4] = {4, 3, 0, 0};
        JOB_CHECK(sym->rc == AIM_OK && sym->rep.euler == 1 && (sym->rep.status_flags & STRUCTURAL_FLAGS) == 0 &&
                      sym->rep.n_written == expect_n &&
                      reference_points_task(sym->cp, sym->rep.n_written, ref_h2co, 7, counts, 1, file,
                                            error, error_capacity),
                  error, error_capacity, "%s: auto topology differs from the independent H2CO reference", file);
    } else if (reference_kind == 2) {
        static const int32_t counts[4] = {8, 10, 4, 1};
        JOB_CHECK(sym->rc == AIM_OK && sym->rep.euler == 1 && (sym->rep.status_flags & STRUCTURAL_FLAGS) == 0 &&
                      sym->rep.n_written == expect_n &&
                      reference_points_task(sym->cp, sym->rep.n_written, ref_tetrahedrane, 23, counts, 1, file,
                                            error, error_capacity),
                  error, error_capacity, "%s: auto topology differs from the independent tetrahedrane reference", file);
    } else if (reference_kind == 3) {
        static const int32_t counts[4] = {4, 1, 0, 0};
        const int32_t need = AIM_CPS_PH_MISMATCH | AIM_CPS_BELOW_FLOOR_ZEROS | AIM_CPS_SEPARATE_REGIONS;
        JOB_CHECK(sym->rc == AIM_ERR_CONVERGE && sym->rep.n_written == 5 && sym->rep.euler == 3 &&
                      memcmp(sym->rep.counts_nbrc, counts, sizeof(counts)) == 0 &&
                      (sym->rep.status_flags & need) == need,
                  error, error_capacity,
                  "%s: auto search status/flags/topology %d/%d/%d/%d/%d, expected H2+ separate-region reference",
                  file, (int)sym->rc, (int)sym->rep.status_flags, (int)sym->rep.n_written,
                  (int)sym->rep.counts_nbrc[0], (int)sym->rep.counts_nbrc[1]);
        int32_t region[MAXCP], n_regions = -1;
        int32_t rc_regions = aim_cp_regions(w, sym->rep.rho_floor, sym->rep.n_written, sym->cp, region, &n_regions);
        int32_t maxima[4] = {-1, -1, -1, -1}, bond = -1;
        const double target_z[4] = {0.017, 1.983, 9.0328, -7.0328};
        for (int32_t j = 0; j < sym->rep.n_written; ++j) {
            if (sym->cp[j].type == AIM_CP_ATTRACTOR) {
                for (int32_t k = 0; k < 4; ++k) {
                    if (fabs(sym->cp[j].xyz[0]) + fabs(sym->cp[j].xyz[1]) +
                            fabs(sym->cp[j].xyz[2] - target_z[k]) < 0.01) {
                        JOB_CHECK(maxima[k] < 0, error, error_capacity,
                                  "%s: more than one maximum at z %.4f", file, target_z[k]);
                        maxima[k] = j;
                    }
                }
            } else if (sym->cp[j].type == AIM_CP_BOND) {
                JOB_CHECK(bond < 0, error, error_capacity, "%s: more than one bond point", file);
                bond = j;
            }
        }
        JOB_CHECK(rc_regions == AIM_OK && n_regions == 3 && maxima[0] >= 0 && maxima[1] >= 0 && maxima[2] >= 0 &&
                      maxima[3] >= 0 && bond >= 0,
                  error, error_capacity, "%s: three-region / four-maximum reference is incomplete", file);
        JOB_CHECK(region[maxima[0]] == region[maxima[1]] && region[bond] == region[maxima[0]] &&
                      region[maxima[2]] != region[maxima[0]] && region[maxima[3]] != region[maxima[0]] &&
                      region[maxima[2]] != region[maxima[3]],
                  error, error_capacity, "%s: H2+ bond and tail maxima have the wrong basin regions", file);
    } else {
        JOB_CHECK((off || (sym->rc == AIM_OK && (sym->rep.status_flags & STRUCTURAL_FLAGS) == 0)) &&
                      (expect_n < 0 || sym->rep.n_written == expect_n), error, error_capacity,
                  "%s: auto search status %d flags %d lists %d points, expected %d", file,
                  (int)sym->rc, (int)sym->rep.status_flags, (int)sym->rep.n_written, expect_n);
        const int32_t euler = sym->rep.counts_nbrc[0] - sym->rep.counts_nbrc[1] +
                              sym->rep.counts_nbrc[2] - sym->rep.counts_nbrc[3];
        JOB_CHECK(sym->rep.euler == euler, error, error_capacity,
                  "%s: reported Euler %d differs from topology counts (%d,%d,%d,%d)", file,
                  (int)sym->rep.euler, (int)sym->rep.counts_nbrc[0], (int)sym->rep.counts_nbrc[1],
                  (int)sym->rep.counts_nbrc[2], (int)sym->rep.counts_nbrc[3]);
    }
    if (off) {
        JOB_CHECK(expect_n < 0 || off->rep.n_written == expect_n, error, error_capacity,
                  "%s: C1 search lists %d points, expected %d", file, (int)off->rep.n_written, expect_n);
        double wp = 0.0, we = 0.0;
        JOB_CHECK(same_points_task(off->cp, off->rep.n_written, sym->cp, sym->rep.n_written, 1e-5, file, &wp, &we,
                                   error, error_capacity),
                  error, error_capacity, "%s: the symmetric points differ from the C1 search", file);
        (void)snprintf(report, report_capacity,
                       "%-30s %2d operations | %2d points (%d,%d,%d,%d) | evaluations %7lld -> %6lld (%.4f) | scan %d axes, %lld | worst %.1e bohr, %.1e\n",
                       file, (int)sym->ext.n_ops_used, (int)off->rep.n_written, (int)off->rep.counts_nbrc[0],
                       (int)off->rep.counts_nbrc[1], (int)off->rep.counts_nbrc[2], (int)off->rep.counts_nbrc[3],
                       (long long)off->ext.n_eval, (long long)sym->ext.n_eval,
                       (double)sym->ext.n_eval / (double)off->ext.n_eval, (int)sym->ext.n_axes_scanned,
                       (long long)sym->ext.n_eval_scan, wp, we);
    } else {
        (void)snprintf(report, report_capacity,
                       "%-30s auto %2d operations | %2d points (%d,%d,%d,%d), Euler %d | scan %d axes, %lld | orbit checks %lld\n",
                       file, (int)sym->ext.n_ops_used, (int)sym->rep.n_written,
                       (int)sym->rep.counts_nbrc[0], (int)sym->rep.counts_nbrc[1],
                       (int)sym->rep.counts_nbrc[2], (int)sym->rep.counts_nbrc[3], (int)sym->rep.euler,
                       (int)sym->ext.n_axes_scanned, (long long)sym->ext.n_eval_scan,
                       (long long)sym->ext.n_eval_verify);
    }
    JOB_CHECK(expect_ops <= 0 || (sym->ext.n_ops_used == expect_ops), error, error_capacity,
              "%s: search used %d operations, expected %d", file, (int)sym->ext.n_ops_used, expect_ops);
    JOB_CHECK(sym->ext.n_eval_faces == expected_mesh_orbits, error, error_capacity,
              "%s: auto face mesh evaluated %lld points, expected %d symmetry orbits", file,
              (long long)sym->ext.n_eval_faces, (int)expected_mesh_orbits);
    JOB_CHECK(sym->ext.n_axes_scanned == expect_axes &&
                  (off || (sym->ext.n_orbits_explicit == 0 &&
                           (sym->ext.n_ops_used == 1 || sym->ext.n_eval_verify > 0))) &&
                  (!off || off->ext.n_eval_faces == 6 * 41 * 41),
              error, error_capacity,
              "%s: auto used %d operations, scanned %d axes, unfolded %d orbits, verified %lld, explicit %d",
              file, (int)sym->ext.n_ops_used, (int)sym->ext.n_axes_scanned,
              (int)sym->ext.n_orbits_unfolded, (long long)sym->ext.n_eval_verify,
              (int)sym->ext.n_orbits_explicit);
    free(off);
    free(sym);
    aim_wfn_destroy(w);
    return 0;
}

enum {
    ORBIT_JOB_MOLECULE = 0,
    ORBIT_JOB_DATA_FILE = 1,
    ORBIT_REF_NONE = 0,
    ORBIT_REF_H2CO = 1,
    ORBIT_REF_TETRAHEDRANE = 2,
    ORBIT_REF_H2P = 3,
    ORBIT_JOB_REPORT_CAP = 1024,
    ORBIT_JOB_ERROR_CAP = 2048
};

typedef struct {
    int32_t kind;
    const char *name;
    int expect_ops;
    int rotated;
    int expect_atoms;
    int c1_parity;
    int c1_diagnostic;
    int check_default_auto;
    int expect_n;
    int expect_axes;
    int reference_kind;
    int status;
    const aim_wfn *wfn;
    counters molecule_result;
    char report[ORBIT_JOB_REPORT_CAP];
    char error[ORBIT_JOB_ERROR_CAP];
} orbit_job;

static void run_orbit_jobs(orbit_job *jobs, int32_t task_count, int c1_diagnostic_enabled)
{
    const int32_t workers = cps_outer_workers(task_count);
    const int32_t task_threads = cps_task_context_threads(workers);
    const int32_t task_backend = cps_task_backend(workers);
    int32_t i;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(workers) if(workers > 1)
#else
    (void)workers;
#endif
    for (i = 0; i < task_count; ++i) {
        orbit_job *job = &jobs[i];
        const double started = cps_progress_now();
        cps_progress("job-start", i, job->name, 0.0, -1);
        if (job->kind == ORBIT_JOB_MOLECULE) {
            const int run_c1 = job->c1_parity || (job->c1_diagnostic && c1_diagnostic_enabled);
            job->status = test_molecule(job->name, job->expect_atoms, job->expect_ops, run_c1, job->check_default_auto,
                                        job->rotated, job->wfn, task_backend, task_threads,
                                        &job->molecule_result,
                                        job->report, sizeof(job->report), job->error, sizeof(job->error));
        } else {
            const int run_c1 = job->c1_parity || (job->c1_diagnostic && c1_diagnostic_enabled);
            job->status = test_data_file(job->name, job->expect_atoms, job->expect_n, job->expect_axes,
                                         task_backend, task_threads,
                                         job->expect_ops, run_c1, job->reference_kind,
                                         job->report, sizeof(job->report), job->error, sizeof(job->error));
        }
        cps_progress("job-done", i, job->name, cps_progress_now() - started, job->status);
    }
}

static int emit_orbit_job(const orbit_job *job)
{
    if (job->report[0]) {
        fputs(job->report, stdout);
        fflush(stdout);
    }
    if (job->error[0]) {
        fputs(job->error, stderr);
        fputc('\n', stderr);
        fflush(stderr);
    }
    return job->status;
}

/* B48. LiH in the def2-TZVP basis has 7 critical points, (n,b,r,c) = (3,2,1,1), with the default of the run: the maximum behind the
 * lithium (z = -5.7556 bohr, rho 9.3e-7) and its bond point (z = -4.6646) are reached by 2 of the 7787 starts of the full set of
 * seeds, and by none of the thinned set, which found 5 points with the Poincare-Hopf sum still 1. The public entry point of the
 * library, a context with no parameter set. */
static int test_b48(void)
{
    char path[1024];
    int32_t fmt = 0, perm = 0, st = 0;
    double oerr = 1.0;
    snprintf(path, sizeof(path), "%s/tests/data/lih_rhf_def2tzvp.wfx", AIM_SOURCE_DIR);
    aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &perm, &st);
    CHECK(w != NULL, "lih_rhf_def2tzvp.wfx: cannot load (status %d)", (int)st);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, cps_runtime_threads());
    CHECK(ctx != NULL, "context");
    static aim_cp cps[MAXCP];
    int32_t counts[4] = {0}, euler = 0;
    const int32_t n = aim_find_critical_points(ctx, w, MAXCP, cps, counts, &euler);
    CHECK(n == 7 && counts[0] == 3 && counts[1] == 2 && counts[2] == 1 && counts[3] == 1 && euler == 1,
          "LiH def2-TZVP, the default: %d points, (n,b,r,c) = (%d,%d,%d,%d), Poincare-Hopf sum %d", (int)n, (int)counts[0], (int)counts[1], (int)counts[2],
          (int)counts[3], (int)euler);
    int have_max = 0, have_bond = 0;
    for (int k = 0; k < n; ++k) {
        const double z = cps[k].xyz[2];
        have_max += (cps[k].type == AIM_CP_ATTRACTOR && fabs(z + 5.7556307) < 1e-4 && fabs(cps[k].rho - 9.2935e-7) < 1e-10);
        have_bond += (cps[k].type == AIM_CP_BOND && fabs(z + 4.6646272) < 1e-4);
    }
    CHECK(have_max == 1 && have_bond == 1, "LiH def2-TZVP, the default: the maximum at z = -5.7556 (%d) and its bond point at z = -4.6646 (%d)", have_max, have_bond);
    printf("LiH def2-TZVP, the default of the run (every seed of the C1 search): %d points (%d,%d,%d,%d), the maximum at z = -5.7556 and the bond point at z = -4.6646\n",
           (int)n, (int)counts[0], (int)counts[1], (int)counts[2], (int)counts[3]);
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(w);
    return 0;
}

/* A bounded quick control keeps the ordinary gate useful: one saved LiH tail
 * reference, water, methane and a rotated methane frame, plus the small H2+
 * high-symmetry file. The nonbenzene and benzene aggregates below retain the
 * complete historical coverage. */
static int test_quick_orbit_subset(void)
{
    if (test_b48()) return 1;

    orbit_job jobs[4] = {{0}};
    jobs[0].kind = ORBIT_JOB_MOLECULE;
    jobs[0].name = "water";
    jobs[0].expect_atoms = 3;
    jobs[0].expect_ops = 4;
    jobs[0].c1_parity = 1;
    jobs[0].check_default_auto = 1;
    jobs[0].wfn = molecule_wfn("water", 0);
    CHECK(jobs[0].wfn != NULL, "water: native RHF preparation");

    jobs[1].kind = ORBIT_JOB_MOLECULE;
    jobs[1].name = "methane";
    jobs[1].expect_atoms = 5;
    jobs[1].expect_ops = 24;
    jobs[1].c1_parity = 1;
    jobs[1].wfn = molecule_wfn("methane", 0);
    CHECK(jobs[1].wfn != NULL, "methane: native RHF preparation");

    jobs[2].kind = ORBIT_JOB_MOLECULE;
    jobs[2].name = "methane";
    jobs[2].expect_atoms = 5;
    jobs[2].expect_ops = 24;
    jobs[2].c1_parity = 1;
    jobs[2].rotated = 1;
    jobs[2].wfn = molecule_wfn("methane", 1);
    CHECK(jobs[2].wfn != NULL, "rotated methane: native RHF preparation");

    jobs[3].kind = ORBIT_JOB_DATA_FILE;
    jobs[3].name = "h2p_augccpvqz.wfx";
    jobs[3].expect_atoms = 2;
    jobs[3].expect_n = 5;
    jobs[3].expect_axes = 1;
    jobs[3].expect_ops = 32;
    jobs[3].reference_kind = ORBIT_REF_H2P;

    const char *c1_env = getenv("AIM_RUN_CPS_ORBIT_C1_DIAGNOSTIC");
    const int c1_diagnostic_enabled = c1_env && strcmp(c1_env, "1") == 0;
    run_orbit_jobs(jobs, (int32_t)(sizeof(jobs) / sizeof(jobs[0])), c1_diagnostic_enabled);
    for (size_t i = 0; i < sizeof(jobs) / sizeof(jobs[0]); ++i)
        if (emit_orbit_job(&jobs[i])) return 1;

    CHECK((double)jobs[0].molecule_result.faces_sym * (double)jobs[0].molecule_result.box_ops <=
              1.3 * (double)jobs[0].molecule_result.faces_off,
          "water: the mesh costs %lld, the box group has %d operations",
          (long long)jobs[0].molecule_result.faces_sym, (int)jobs[0].molecule_result.box_ops);
    CHECK((double)jobs[1].molecule_result.faces_sym * (double)jobs[1].molecule_result.box_ops <=
              1.3 * (double)jobs[1].molecule_result.faces_off,
          "methane: the mesh costs %lld, the box group has %d operations",
          (long long)jobs[1].molecule_result.faces_sym, (int)jobs[1].molecule_result.box_ops);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------
 * 1c. a chain of Gaussians on an axis that is not an axis of the laboratory: a maximum 7 bohr behind the first, in a tail that
 *     no seed of the full set is likely to reach, and the points between; the axis is scanned in its own direction
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct {
    double  c0[3], u[3];  /* the origin of the chain and its direction */
    double  xyz[9];
    double  amp[3], alpha[3];
    long    calls, hits;
    int     fail;         /* the order 2 call on the axis beyond fail_t from c0 fails with code */
    int32_t code;
    double  fail_t;
} chain_model;

static int32_t chain_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double grad[3], double hess[9])
{
    chain_model *m = (chain_model *)user;
    (void)scratch;
    AIM_TEST_COUNT(m->calls);
    if (m->fail && order == 2) {
        const double d[3] = {x[0] - m->c0[0], x[1] - m->c0[1], x[2] - m->c0[2]};
        const double t = d[0] * m->u[0] + d[1] * m->u[1] + d[2] * m->u[2];
        const double p[3] = {d[0] - t * m->u[0], d[1] - t * m->u[1], d[2] - t * m->u[2]};
        if (t > m->fail_t && fabs(p[0]) + fabs(p[1]) + fabs(p[2]) < 1e-9) {
            AIM_TEST_COUNT(m->hits);
            return m->code;
        }
    }
    *rho = 0.0;
    if (order >= 1) memset(grad, 0, 3 * sizeof(double));
    if (order >= 2) memset(hess, 0, 9 * sizeof(double));
    for (int a = 0; a < 3; ++a) {
        double d[3], r2 = 0.0;
        for (int i = 0; i < 3; ++i) {
            d[i] = x[i] - m->xyz[3 * a + i];
            r2 += d[i] * d[i];
        }
        const double k = m->alpha[a], v = m->amp[a] * exp(-k * r2);
        *rho += v;
        if (order < 1) continue;
        for (int i = 0; i < 3; ++i) {
            grad[i] += -2.0 * k * d[i] * v;
            if (order < 2) continue;
            for (int j = 0; j < 3; ++j) hess[3 * i + j] += (4.0 * k * k * d[i] * d[j] - (i == j ? 2.0 * k : 0.0)) * v;
        }
    }
    return AIM_OK;
}

static int test_chain(void)
{
    static const int32_t codes[3] = {AIM_ERR_RANGE, AIM_ERR_NOMEM, 7};
    chain_model m;
    memset(&m, 0, sizeof(m));
    const double un = sqrt(0.37 * 0.37 + 0.52 * 0.52 + 0.77 * 0.77);
    m.u[0] = 0.37 / un;
    m.u[1] = -0.52 / un;
    m.u[2] = 0.77 / un;
    m.c0[0] = 0.3;
    m.c0[1] = -0.7;
    m.c0[2] = 0.2;
    static const double tc[3] = {0.0, 3.0, -7.0}; /* two strong Gaussians, and a weak diffuse one in their tail */
    m.amp[0] = 1.0;
    m.amp[1] = 0.8;
    m.amp[2] = 3e-3;
    m.alpha[0] = 1.2;
    m.alpha[1] = 1.0;
    m.alpha[2] = 0.12;
    for (int a = 0; a < 3; ++a)
        for (int i = 0; i < 3; ++i) m.xyz[3 * a + i] = m.c0[i] + tc[a] * m.u[i];
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = chain_eval;
    src.user = &m;
    src.n_centers = 3;
    src.center_xyz = m.xyz;
    static run_t off, sym;
    aim_ctx *c0 = make_ctx("off"), *c1 = make_ctx("thin");
    CHECK(c0 && c1, "contexts");
    off.rc = aim_cps_search_ext(c0, &src, NULL, MAXCP, off.cp, &off.rep, &off.ext);
    sym.rc = aim_cps_search_ext(c1, &src, NULL, MAXCP, sym.cp, &sym.rep, &sym.ext);
    CHECK(off.rc == AIM_OK && sym.rc == AIM_OK && off.rep.euler == 1 && sym.rep.euler == 1, "chain: status %d (off) %d (sym), sums %d, %d", (int)off.rc,
          (int)sym.rc, (int)off.rep.euler, (int)sym.rep.euler);
    CHECK(off.rep.n_written == 5 && off.rep.counts_nbrc[0] == 3 && off.rep.counts_nbrc[1] == 2, "chain: the C1 search lists %d points (%d,%d,%d,%d)",
          (int)off.rep.n_written, (int)off.rep.counts_nbrc[0], (int)off.rep.counts_nbrc[1], (int)off.rep.counts_nbrc[2], (int)off.rep.counts_nbrc[3]);
    double wp = 0.0, we = 0.0;
    CHECK(same_points(off.cp, off.rep.n_written, sym.cp, sym.rep.n_written, 1e-5, "chain", &wp, &we), "chain: the points of the symmetric search are not those of C1");
    CHECK(sym.ext.n_ops_used == 16 && sym.ext.n_axes_scanned == 1 && sym.ext.n_eval_scan > 50, "chain: %d operations, %d axes, %lld calls of the scan",
          (int)sym.ext.n_ops_used, (int)sym.ext.n_axes_scanned, (long long)sym.ext.n_eval_scan);
    printf("chain on an oblique axis: %d points, evaluations %lld -> %lld, scan %lld calls, worst %.1e bohr\n", (int)sym.rep.n_written,
           (long long)off.ext.n_eval, (long long)sym.ext.n_eval, (long long)sym.ext.n_eval_scan, wp);
    /* a density callback that fails on the axis, beyond the last point that any other seed reaches: the scan is the only search
     * that calls it there, and its failure is the failure of the source (the C1 search never meets it) */
    for (int c = 0; c < 3; ++c) {
        for (int mode = 0; mode < 2; ++mode) {
            m.fail = 1;
            m.code = codes[c];
            m.fail_t = 14.0;
            m.calls = 0;
            m.hits = 0;
            run_t *r = mode ? &sym : &off;
            memset(&r->rep, 0, sizeof(r->rep));
            memset(&r->ext, 0, sizeof(r->ext));
            r->rc = aim_cps_search_ext(mode ? c1 : c0, &src, NULL, MAXCP, r->cp, &r->rep, &r->ext);
            m.fail = 0;
            if (mode == 0) {
                CHECK(m.hits == 0 && r->rc == AIM_OK && r->rep.n_written == 5, "chain: the C1 search met the failing region %ld times (status %d)", m.hits, (int)r->rc);
                CHECK(r->ext.n_eval == m.calls, "chain: %lld calls counted, %ld made", (long long)r->ext.n_eval, m.calls);
            } else {
                CHECK(m.hits > 0, "chain: the scan did not reach the failing region");
                const int32_t want = (m.code < 0) ? m.code : AIM_ERR_ARG;
                CHECK(r->rc == want && (r->rep.status_flags & AIM_CPS_SOURCE_FAILED) && r->rep.source_status == m.code && r->rep.n_written == 0,
                      "chain: status %d, flags %d, source status %d, %d points after a callback that fails with %d", (int)r->rc, (int)r->rep.status_flags,
                      (int)r->rep.source_status, (int)r->rep.n_written, (int)m.code);
                CHECK(r->ext.n_eval == m.calls, "chain: %lld calls counted, %ld made", (long long)r->ext.n_eval, m.calls);
            }
        }
    }
    aim_ctx_destroy(c0);
    aim_ctx_destroy(c1);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------
 * 3. eight Gaussians on a cube, the group forced on a density that breaks it
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct {
    double  xyz[24];
    double  amp[8];
    double  alpha;
    long    calls;
    int     fail;        /* the order 2 call within 1e-9 of fail_xyz fails with code (part 3b) */
    int32_t code;
    double  fail_xyz[3];
    long    hits;        /* the calls that failed */
} cube_model;

static int32_t cube_eval(void *user, const double x[3], int32_t order, double *scratch, double *rho, double grad[3], double hess[9])
{
    cube_model *m = (cube_model *)user;
    (void)scratch;
    AIM_TEST_COUNT(m->calls);
    if (m->fail && order == 2 && fabs(x[0] - m->fail_xyz[0]) <= 1e-9 && fabs(x[1] - m->fail_xyz[1]) <= 1e-9 &&
        fabs(x[2] - m->fail_xyz[2]) <= 1e-9) {
        AIM_TEST_COUNT(m->hits);
        return m->code;
    }
    *rho = 0.0;
    if (order >= 1) memset(grad, 0, 3 * sizeof(double));
    if (order >= 2) memset(hess, 0, 9 * sizeof(double));
    const double k = 2.0 * m->alpha;
    for (int a = 0; a < 8; ++a) {
        double d[3], r2 = 0.0;
        for (int i = 0; i < 3; ++i) {
            d[i] = x[i] - m->xyz[3 * a + i];
            r2 += d[i] * d[i];
        }
        const double v = m->amp[a] * pow(k / 3.14159265358979323846, 1.5) * exp(-k * r2);
        *rho += v;
        if (order < 1) continue;
        for (int i = 0; i < 3; ++i) {
            grad[i] += -2.0 * k * d[i] * v;
            if (order < 2) continue;
            for (int j = 0; j < 3; ++j) hess[3 * i + j] += (4.0 * k * k * d[i] * d[j] - (i == j ? 2.0 * k : 0.0)) * v;
        }
    }
    return AIM_OK;
}

static int test_cube(void)
{
    aim_ctx *ctx = make_ctx("thin");
    CHECK(ctx != NULL, "context");
    cube_model m;
    memset(&m, 0, sizeof(m));
    double Z[8];
    for (int i = 0; i < 8; ++i) {
        m.xyz[3 * i + 0] = (i & 4) ? 1.3 : -1.3;
        m.xyz[3 * i + 1] = (i & 2) ? 1.3 : -1.3;
        m.xyz[3 * i + 2] = (i & 1) ? 1.3 : -1.3;
        m.amp[i] = 1.0;
        Z[i] = 1.0;
    }
    m.alpha = 0.6;
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = cube_eval;
    src.user = &m;
    src.n_centers = 8;
    src.center_xyz = m.xyz;
    aim_sym_group grp;
    CHECK(aim_sym_detect_atoms(Z, NULL, NULL, NULL, 8, m.xyz, 1e-7, 1e-8, &grp) == AIM_OK && grp.n_ops == 48,
          "the group of the cube: %d operations", (int)grp.n_ops);

    static run_t off, sym;
    for (int broken = 0; broken < 3; ++broken) {
        /* 0: the cube; 1 and 2: the amplitude of one Gaussian off by 1e-3 and 3e-2, so that the group is not the group of the density */
        m.amp[0] = broken == 0 ? 1.0 : (broken == 1 ? 1.001 : 1.03);
        memset(&off, 0, sizeof(off));
        memset(&sym, 0, sizeof(sym));
        aim_ctx *c0 = make_ctx("off");
        CHECK(c0 != NULL, "context");
        m.calls = 0;
        off.rc = aim_cps_search_ext(c0, &src, NULL, MAXCP, off.cp, &off.rep, &off.ext);
        const long calls_off = m.calls;
        aim_ctx_destroy(c0);
        sym.ext.group = &grp; /* the group of the nuclei, whether or not the density has it */
        m.calls = 0;
        sym.rc = aim_cps_search_ext(ctx, &src, NULL, MAXCP, sym.cp, &sym.rep, &sym.ext);
        CHECK(off.rc == AIM_OK && sym.rc == AIM_OK, "cube %d: status %d (off) %d (sym)", broken, (int)off.rc, (int)sym.rc);
        CHECK(off.rep.n_written == 27 && off.rep.euler == 1, "cube %d: the C1 search lists %d points", broken, (int)off.rep.n_written);
        CHECK(off.ext.n_eval == calls_off && sym.ext.n_eval == m.calls, "cube %d: n_eval %lld and %lld against the calls %ld and %ld",
              broken, (long long)off.ext.n_eval, (long long)sym.ext.n_eval, calls_off, m.calls);
        double wp = 0.0, we = 0.0;
        CHECK(same_points(off.cp, off.rep.n_written, sym.cp, sym.rep.n_written, 1e-5, "cube", &wp, &we),
              "cube %d: the points of the search under the forced group are not those of C1", broken);
        printf("cube %d: forced Oh (48): evaluations %lld -> %lld (%.4f), orbits unfolded %d, searched explicitly %d, worst position difference %.2e\n",
               broken, (long long)off.ext.n_eval, (long long)sym.ext.n_eval, (double)sym.ext.n_eval / (double)off.ext.n_eval,
               (int)sym.ext.n_orbits_unfolded, (int)sym.ext.n_orbits_explicit, wp);
        if (broken == 0) {
            CHECK(sym.ext.n_orbits_explicit == 0 && sym.ext.n_orbits_unfolded >= 3, "the cube: %d orbits unfolded, %d explicit",
                  (int)sym.ext.n_orbits_unfolded, (int)sym.ext.n_orbits_explicit);
            CHECK(sym.ext.n_eval * 20 < off.ext.n_eval, "the cube: %lld evaluations against %lld", (long long)sym.ext.n_eval, (long long)off.ext.n_eval);
        } else {
            /* a density that breaks the group: the check at one image of an orbit fails and the orbit is searched at its images */
            CHECK(sym.ext.n_orbits_explicit >= 1, "the broken cube %d: no orbit failed its check", broken);
            CHECK(sym.ext.n_eval < off.ext.n_eval, "the broken cube %d: %lld evaluations against %lld", broken,
                  (long long)sym.ext.n_eval, (long long)off.ext.n_eval);
        }
    }
    aim_sym_group_free(&grp);
    aim_ctx_destroy(ctx);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------
 * 3b. a density callback that fails at one point of the cube: the evaluation of the representative, the evaluation at the
 *     image that the check of an orbit makes, and the evaluation at a seed of an orbit that failed its check
 * ------------------------------------------------------------------------------------------------------------ */

/* What a search that meets a failing callback owes: the callback's status (AIM_ERR_ARG for a positive one), the flag that the
 * source failed and its status, no points, and a count of calls that is the calls made. A search that the failing point never
 * reached (the callback is not asked for the density there) lists the 27 points. */
static int failure_contract(const char *label, int k, int32_t code, long hits, long calls, int32_t rc, const aim_cp_search_report *rep,
                            long long counted)
{
    const int32_t want = (code < 0) ? code : AIM_ERR_ARG;
    if (hits > 0) {
        CHECK(rc == want, "%s, point %d, status %d: the callback failed %ld times and the search returned %d, not %d", label, k,
              (int)code, hits, (int)rc, (int)want);
        CHECK((rep->status_flags & AIM_CPS_SOURCE_FAILED) && rep->source_status == code && rep->n_written == 0,
              "%s, point %d, status %d: flags %d, source status %d, %d points", label, k, (int)code, (int)rep->status_flags,
              (int)rep->source_status, (int)rep->n_written);
    } else {
        CHECK(rc == AIM_OK && rep->n_written == 27 && !(rep->status_flags & AIM_CPS_SOURCE_FAILED),
              "%s, point %d, status %d: the callback never failed and the search returned %d with %d points", label, k, (int)code,
              (int)rc, (int)rep->n_written);
    }
    CHECK(counted == (long long)calls, "%s, point %d, status %d: counted %lld calls, the callback made %ld", label, k, (int)code, counted,
          calls);
    return 0;
}

static int test_cube_failures(void)
{
    static const int32_t codes[3] = {AIM_ERR_RANGE, AIM_ERR_NOMEM, 7};
    aim_ctx *ctx = make_ctx("thin");
    CHECK(ctx != NULL, "context");
    cube_model m;
    memset(&m, 0, sizeof(m));
    double Z[8];
    for (int i = 0; i < 8; ++i) {
        m.xyz[3 * i + 0] = (i & 4) ? 1.3 : -1.3;
        m.xyz[3 * i + 1] = (i & 2) ? 1.3 : -1.3;
        m.xyz[3 * i + 2] = (i & 1) ? 1.3 : -1.3;
        m.amp[i] = 1.0;
        Z[i] = 1.0;
    }
    m.alpha = 0.6;
    aim_density_source src;
    memset(&src, 0, sizeof(src));
    src.eval = cube_eval;
    src.user = &m;
    src.n_centers = 8;
    src.center_xyz = m.xyz;
    static aim_cp ref[MAXCP], cps[MAXCP];
    static double pts[MAXCP][3];
    aim_cp_search_report rr, rep;
    aim_multipole_approx_density_report cr, crep;
    const aim_multipole_approx_density_options co = {0, 0, 0.0, 0.0, 0.0};
    int32_t rc = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, NULL, MAXCP, ref, &rr, &cr);
    CHECK(rc == AIM_OK && rr.n_written == 27, "the cube: %d points", (int)rr.n_written);
    for (int k = 0; k < 27; ++k) memcpy(pts[k], ref[k].xyz, sizeof(pts[k]));
    /* the search of the exact density under the group that its own certificate gives (Oh), and the seeded search (the
     * multipole approximate density, then the refinement and the check of each orbit on the density) */
    for (int guided = 0; guided < 2; ++guided) {
        int reached = 0;
        for (int k = 0; k < 27; ++k) {
            for (int c = 0; c < 3; ++c) {
                memcpy(m.fail_xyz, pts[k], sizeof(m.fail_xyz));
                m.fail = 1;
                m.code = codes[c];
                m.calls = 0;
                m.hits = 0;
                memset(&rep, 0, sizeof(rep));
                memset(&crep, 0, sizeof(crep));
                rc = aim_search_critical_points_multipole_approx_density_source(ctx, &src, NULL, guided ? &co : NULL, MAXCP, cps, &rep,
                                                                                &crep);
                m.fail = 0;
                if (failure_contract(guided ? "seeded search" : "exact search", k, codes[c], m.hits, m.calls, rc, &rep,
                                     (long long)crep.n_eval_total) != 0) return 1;
                if (c == 0 && m.hits > 0) ++reached;
            }
        }
        /* the representative of each of the four orbits is evaluated, and so is the image that the check of each orbit of more
         * than one point makes: more than the four representatives */
        CHECK(reached >= 7, "%s: the callback was reached at %d of the 27 points", guided ? "seeded search" : "exact search", reached);
    }
    /* the group forced on a cube that breaks it: the check of an orbit fails, its images are the seeds of an explicit search, and
     * the callback fails at one of them */
    aim_sym_group grp;
    CHECK(aim_sym_detect_atoms(Z, NULL, NULL, NULL, 8, m.xyz, 1e-7, 1e-8, &grp) == AIM_OK && grp.n_ops == 48, "the group of the cube");
    m.amp[0] = 1.001;
    {
        aim_cp_search_report rb;
        aim_cps_ext eb;
        memset(&eb, 0, sizeof(eb));
        aim_ctx *c0 = make_ctx("off");
        CHECK(c0 != NULL, "context");
        rc = aim_cps_search_ext(c0, &src, NULL, MAXCP, ref, &rb, &eb);
        aim_ctx_destroy(c0);
        CHECK(rc == AIM_OK && rb.n_written == 27, "the broken cube: %d points", (int)rb.n_written);
        for (int k = 0; k < 27; ++k) memcpy(pts[k], ref[k].xyz, sizeof(pts[k]));
    }
    int reached = 0, explicit_runs = 0;
    for (int k = 0; k < 27; ++k) {
        for (int c = 0; c < 3; ++c) {
            aim_cps_ext e;
            memset(&e, 0, sizeof(e));
            e.group = &grp;
            memcpy(m.fail_xyz, pts[k], sizeof(m.fail_xyz));
            m.fail = 1;
            m.code = codes[c];
            m.calls = 0;
            m.hits = 0;
            memset(&rep, 0, sizeof(rep));
            rc = aim_cps_search_ext(ctx, &src, NULL, MAXCP, cps, &rep, &e);
            m.fail = 0;
            if (failure_contract("forced group, explicit orbits", k, codes[c], m.hits, m.calls, rc, &rep, (long long)e.n_eval) != 0) return 1;
            if (c == 0 && m.hits > 0) ++reached;
            if (e.n_orbits_explicit > 0 && m.hits > 0) ++explicit_runs; /* the callback failed after an orbit failed its check */
        }
    }
    CHECK(reached >= 7 && explicit_runs > 0, "the broken cube: the callback was reached at %d points, %d failing searches had searched an orbit explicitly",
          reached, explicit_runs);
    printf("cube, a callback that fails at one point (27 points x 3 statuses): the exact search, the seeded search and the explicit "
           "search of a broken cube return the status of the callback, flag the source and count the calls that were made\n");
    aim_sym_group_free(&grp);
    aim_ctx_destroy(ctx);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------
 * 4. the multipole approximate density
 * ------------------------------------------------------------------------------------------------------------ */

static double lcg(uint64_t *s)
{
    *s = *s * 6364136223846793005ULL + 1442695040888963407ULL;
    return (double)(*s >> 11) / 9007199254740992.0;
}

static int test_surrogate(const char *name, int lmax, int exact_equal)
{
    aim_ctx *c_off = make_ctx("off"), *c_sym = make_ctx("thin");
    CHECK(c_off && c_sym, "contexts");
    aim_wfn *w = molecule_wfn(name, 0);
    CHECK(w != NULL, "%s: native RHF", name);
    const aim_multipole_approx_density_options co = {lmax, 0, 0.0, 0.0, 0.0};
    int32_t st0 = 0, st1 = 0;
    aim_multipole_approx_density *a = aim_multipole_approx_density_build_wfn(c_off, w, &co, &st0);
    aim_multipole_approx_density *b = aim_multipole_approx_density_build_wfn(c_sym, w, &co, &st1);
    CHECK(a && b, "%s: builds %d %d", name, (int)st0, (int)st1);
    aim_sym_group grp;
    CHECK(aim_sym_get_wfn(c_sym, w, &grp) == AIM_OK && grp.n_ops > 1, "%s: the group", name);
    int partners = 0;
    for (int32_t A = 0; b->rep && A < b->n_atoms; ++A) partners += (b->rep[A] != A);
    CHECK(partners > 0 && !a->rep, "%s: %d centers are not sampled", name, partners);

    uint64_t seed = 12345;
    double *scr = (double *)calloc((size_t)(10 * (aim_int)w->nao) + 4, sizeof(double));
    CHECK(scr != NULL, "memory");
    double d_ab = 0.0, d_sym = 0.0, err_a = 0.0, err_b = 0.0;
    int n = 0;
    for (int t = 0; t < 20000 && n < 150; ++t) {
        double x[3], rho, g[3];
        for (int i = 0; i < 3; ++i) x[i] = grp.com[i] + (6.0 * lcg(&seed) - 3.0);
        aim_eval_density_point_buf(w, x, 1, scr, &rho, g, NULL, NULL, NULL, NULL);
        if (rho < 1e-5) continue;
        double ra, rb;
        aim_multipole_approx_density_eval(a, 1, x, 0, &ra, NULL, NULL);
        aim_multipole_approx_density_eval(b, 1, x, 0, &rb, NULL, NULL);
        d_ab = fmax(d_ab, fabs(ra - rb) / rho);
        err_a = fmax(err_a, fabs(ra - rho) / rho);
        err_b = fmax(err_b, fabs(rb - rho) / rho);
        for (int32_t k = 1; k < grp.n_ops; ++k) {
            double y[3], rg;
            aim_sym_apply_point(&grp.ops[k], grp.com, x, y);
            aim_multipole_approx_density_eval(b, 1, y, 0, &rg, NULL, NULL);
            d_sym = fmax(d_sym, fabs(rg - rb) / fmax(fabs(rb), 1e-8));
        }
        ++n;
    }
    printf("%-8s lmax %d: %d of %d centers sampled; sym against C1 %.2e, invariance under %d operations %.2e, error against the "
           "density %.3f (C1) %.3f (sym)\n", name, lmax, (int)(b->n_atoms - partners), (int)b->n_atoms, d_ab, (int)grp.n_ops, d_sym, err_a, err_b);
    CHECK(n >= 100, "%s: %d sample points", name, n);
    CHECK(d_sym < 1e-10, "%s lmax %d: the surrogate is not invariant under the group (%.3e)", name, lmax, d_sym);
    if (exact_equal) {
        /* an angular rule that the group leaves invariant: the rotated coefficients are the sampled ones */
        CHECK(d_ab < 1e-10, "%s lmax %d: the rotated coefficients differ from the sampled ones (%.3e)", name, lmax, d_ab);
    }
    CHECK(err_b < 1.5 * err_a + 0.05, "%s lmax %d: the error against the density grew from %.3f to %.3f", name, lmax, err_a, err_b);
    free(scr);
    aim_sym_group_free(&grp);
    aim_multipole_approx_density_destroy(a);
    aim_multipole_approx_density_destroy(b);
    aim_ctx_destroy(c_off);
    aim_ctx_destroy(c_sym);
    return 0;
}

static int test_guided(const char *name, int lmax)
{
    aim_ctx *c_off = make_ctx("off"), *c_sym = make_ctx("thin");
    CHECK(c_off && c_sym, "contexts");
    aim_wfn *w = molecule_wfn(name, 0);
    CHECK(w != NULL, "%s: native RHF", name);
    const aim_multipole_approx_density_options co = {lmax, 0, 0.0, 0.0, 0.0};
    static aim_cp cp_off[MAXCP], cp_sym[MAXCP];
    aim_cp_search_report r_off, r_sym;
    aim_multipole_approx_density_report m_off, m_sym;
    memset(&r_off, 0, sizeof(r_off));
    memset(&r_sym, 0, sizeof(r_sym));
    memset(&m_off, 0, sizeof(m_off));
    memset(&m_sym, 0, sizeof(m_sym));
    int32_t rc0 = aim_search_critical_points_multipole_approx_density(c_off, w, NULL, &co, MAXCP, cp_off, &r_off, &m_off);
    int32_t rc1 = aim_search_critical_points_multipole_approx_density(c_sym, w, NULL, &co, MAXCP, cp_sym, &r_sym, &m_sym);
    CHECK(rc0 == AIM_OK && rc1 == AIM_OK, "%s: guided search status %d (off) %d (sym)", name, (int)rc0, (int)rc1);
    CHECK(m_off.used == 1 && m_sym.used == 1 && !m_off.fallback && !m_sym.fallback, "%s: the seeded search was not used (%d, %d; fallback %d, %d)",
          name, (int)m_off.used, (int)m_sym.used, (int)m_off.fallback, (int)m_sym.fallback);
    double wp = 0.0, we = 0.0;
    CHECK(same_points(cp_off, r_off.n_written, cp_sym, r_sym.n_written, 1e-5, name, &wp, &we),
          "%s: the points of the symmetric seeded search are not those of C1", name);
    printf("%-8s lmax %d, seeded search: calls of the density: build %lld -> %lld, validation %lld -> %lld, refinement %lld -> %lld, "
           "zone search %lld -> %lld, total %lld -> %lld (%.3f)\n", name, lmax, (long long)m_off.n_eval_build, (long long)m_sym.n_eval_build,
           (long long)m_off.n_eval_validation, (long long)m_sym.n_eval_validation, (long long)m_off.n_eval_refine,
           (long long)m_sym.n_eval_refine, (long long)m_off.n_eval_zone, (long long)m_sym.n_eval_zone, (long long)m_off.n_eval_total,
           (long long)m_sym.n_eval_total, (double)m_sym.n_eval_total / (double)m_off.n_eval_total);
    CHECK(m_sym.n_eval_build < m_off.n_eval_build && m_sym.n_eval_validation < m_off.n_eval_validation &&
              m_sym.n_eval_refine <= m_off.n_eval_refine && m_sym.n_eval_zone < m_off.n_eval_zone,
          "%s: the stages of the seeded search did not shrink", name);
    CHECK(m_sym.n_eval_total * 2 < m_off.n_eval_total, "%s: %lld calls against %lld", name, (long long)m_sym.n_eval_total,
          (long long)m_off.n_eval_total);
    aim_ctx_destroy(c_off);
    aim_ctx_destroy(c_sym);
    return 0;
}

int main(int argc, char **argv)
{
    int quick_only = 0;
    int without_benzene = 0;
    int benzene_only = 0;
    if (argc == 2 && strcmp(argv[1], "--quick") == 0) quick_only = 1;
    else if (argc == 2 && strcmp(argv[1], "--without-benzene") == 0) without_benzene = 1;
    else if (argc == 2 && strcmp(argv[1], "--benzene-only") == 0) benzene_only = 1;
    else if (argc != 1) {
        fprintf(stderr, "usage: %s [--quick|--without-benzene|--benzene-only]\n", argv[0]);
        return 2;
    }
    static const struct { const char *name; int atoms; int ops; int c1; int diagnostic; int default_auto; } mols[] = {
        {"water", 3, 4, 1, 0, 1}, {"ammonia", 4, 6, 1, 0, 0}, {"methane", 5, 24, 1, 0, 0},
        {"ethylene", 6, 8, 1, 0, 0}, {"ethane", 8, 12, 0, 1, 0}, {"benzene", 12, 24, 0, 1, 0}};
    static const struct {
        const char *file;
        int atoms;
        int n;
        int axes;
        int ops;
        int c1;
        int diagnostic;
        int reference_kind;
    } files[] = {
        {"lih_rhf_def2tzvp.wfx", 2, 7, 1, 0, 1, 0, ORBIT_REF_NONE},
        {"lih_rhf_631gs.wfx", 2, 7, 1, 0, 1, 0, ORBIT_REF_NONE},
        {"li2_rhf_def2tzvp.wfx", 2, 5, 1, 0, 1, 0, ORBIT_REF_NONE},
        {"lif_rhf_631gd.wfx", 2, 5, 1, 0, 1, 0, ORBIT_REF_NONE},
        {"h2p_augccpvqz.wfx", 2, 5, 1, 32, 0, 0, ORBIT_REF_H2P},
        {"he2_8bohr_631g.wfx", 2, 3, 1, 0, 1, 0, ORBIT_REF_NONE},
        {"he2_34bohr_631g.wfx", 2, 2, 1, 0, 1, 0, ORBIT_REF_NONE},
        {"he3_far_631g.wfx", 3, 3, 0, 0, 1, 0, ORBIT_REF_NONE},
        {"h2o_rhf_631gs.wfx", 3, 5, 1, 0, 1, 0, ORBIT_REF_NONE},
        {"toy_nna_0.0003.wfx", 3, 5, 1, 0, 1, 0, ORBIT_REF_NONE},
        {"toy_nna_0.002.wfx", 3, 5, 1, 0, 1, 0, ORBIT_REF_NONE},
        /* This saved density certifies C2h (4 of 12 D3d frame operations), not the full nuclear frame. */
        {"ethane_pyscf.wfx", 8, 15, 1, 4, 0, 1, ORBIT_REF_NONE},
        {"h2co_pbe0_def2tzvp.wfx", 4, 7, 1, 4, 0, 0, ORBIT_REF_H2CO},
        {"tetrahedrane_rhf_def2tzvp.wfx", 8, 23, 0, 24, 0, 0, ORBIT_REF_TETRAHEDRANE}};
    enum { N_MOLECULE_JOBS = 6, ROTATED_METHANE_JOB = 6, FIRST_DATA_JOB = 7 };
    /* Set this only to reproduce the historical large-fixture C1 comparison for ethane and benzene. */
    const char *c1_env = getenv("AIM_RUN_CPS_ORBIT_C1_DIAGNOSTIC");
    const int c1_diagnostic_enabled = c1_env && strcmp(c1_env, "1") == 0;
    counters c[6];
    orbit_job jobs[N_MOLECULE_JOBS + 1 + sizeof(files) / sizeof(files[0])] = {{0}};
    memset(c, 0, sizeof(c));
    if (quick_only) return test_quick_orbit_subset();
    if (benzene_only) {
        orbit_job job = {0};
        job.kind = ORBIT_JOB_MOLECULE;
        job.name = "benzene";
        job.expect_atoms = 12;
        job.expect_ops = 24;
        job.wfn = molecule_wfn("benzene", 0);
        CHECK(job.wfn != NULL, "benzene: native RHF preparation");
        run_orbit_jobs(&job, 1, c1_diagnostic_enabled);
        if (emit_orbit_job(&job)) return 1;
        return 0;
    }
    if (test_b48()) return 1;
    fflush(stdout);
    printf("automatic symmetry orbit checks; small C1 parity retained; historical ethane/benzene C1 diagnostic %s\n",
           c1_diagnostic_enabled ? "enabled" : "disabled");
    fflush(stdout);

    /* Fill the function-local cache and capture its immutable WFN handles
     * before workers start. No parallel task consults or mutates the cache. */
    for (size_t i = 0; i < sizeof(mols) / sizeof(mols[0]); ++i) {
        if (without_benzene && strcmp(mols[i].name, "benzene") == 0) continue;
        jobs[i].wfn = molecule_wfn(mols[i].name, 0);
        CHECK(jobs[i].wfn != NULL, "%s: native RHF preparation", mols[i].name);
        jobs[i].kind = ORBIT_JOB_MOLECULE;
        jobs[i].name = mols[i].name;
        jobs[i].expect_atoms = mols[i].atoms;
        jobs[i].expect_ops = mols[i].ops;
        jobs[i].c1_parity = mols[i].c1;
        jobs[i].c1_diagnostic = mols[i].diagnostic;
        jobs[i].check_default_auto = mols[i].default_auto;
    }
    jobs[ROTATED_METHANE_JOB].wfn = molecule_wfn("methane", 1);
    CHECK(jobs[ROTATED_METHANE_JOB].wfn != NULL, "rotated methane: native RHF preparation");
    jobs[ROTATED_METHANE_JOB].kind = ORBIT_JOB_MOLECULE;
    jobs[ROTATED_METHANE_JOB].name = "methane";
    jobs[ROTATED_METHANE_JOB].expect_atoms = 5;
    jobs[ROTATED_METHANE_JOB].expect_ops = 24;
    jobs[ROTATED_METHANE_JOB].rotated = 1;
    jobs[ROTATED_METHANE_JOB].c1_parity = 1;
    for (size_t i = 0; i < sizeof(files) / sizeof(files[0]); ++i) {
        orbit_job *job = &jobs[FIRST_DATA_JOB + i];
        job->kind = ORBIT_JOB_DATA_FILE;
        job->name = files[i].file;
        job->expect_atoms = files[i].atoms;
        job->expect_n = files[i].n;
        job->expect_axes = files[i].axes;
        job->expect_ops = files[i].ops;
        job->c1_parity = files[i].c1;
        job->c1_diagnostic = files[i].diagnostic;
        job->reference_kind = files[i].reference_kind;
    }

    if (without_benzene) {
        run_orbit_jobs(jobs, 5, c1_diagnostic_enabled);
        run_orbit_jobs(&jobs[ROTATED_METHANE_JOB],
                       (int32_t)(sizeof(jobs) / sizeof(jobs[0])) - ROTATED_METHANE_JOB,
                       c1_diagnostic_enabled);
    } else {
        run_orbit_jobs(jobs, (int32_t)(sizeof(jobs) / sizeof(jobs[0])), c1_diagnostic_enabled);
    }
    for (int i = 0; i < N_MOLECULE_JOBS; ++i) {
        if (without_benzene && i == 5) continue;
        if (emit_orbit_job(&jobs[i])) return 1;
        c[i] = jobs[i].molecule_result;
    }
    /* the box: the group maps the box of the search onto itself for water (4 of 4), methane (24 of 24), ethylene (8 of 8); of
     * the 6 operations of ammonia the box takes 2, of the 12 of ethane 4, and of benzene 8 of 24. */
    for (int i = 0; i < 6; ++i) {
        if (without_benzene && i == 5) continue;
        /* what the mesh costs: its orbits, against the box's own share of the group */
        CHECK((double)c[i].faces_sym * (double)c[i].box_ops <= 1.3 * (double)c[i].faces_off,
              "%s: the mesh costs %lld, the box group has %d operations", mols[i].name, (long long)c[i].faces_sym, (int)c[i].box_ops);
    }
    {
        counters rot, aligned = c[2];
        if (emit_orbit_job(&jobs[ROTATED_METHANE_JOB])) return 1;
        rot = jobs[ROTATED_METHANE_JOB].molecule_result;
        CHECK((double)rot.seeds_sym <= 1.25 * (double)aligned.seeds_sym && (double)rot.seeds_sym >= 0.75 * (double)aligned.seeds_sym,
              "the rotated methane takes %lld iterations from its seeds, the aligned one %lld", (long long)rot.seeds_sym,
              (long long)aligned.seeds_sym);
    }
    printf("the wavefunctions of tests/data: small C1 parity and auto topology references\n");
    fflush(stdout);
    for (size_t i = 0; i < sizeof(files) / sizeof(files[0]); ++i) {
        if (emit_orbit_job(&jobs[FIRST_DATA_JOB + i])) return 1;
    }
    if (test_chain()) return 1;
    fflush(stdout);
    {
        /* report certifies and searches in C1: the search of --symmetry off, call for call */
        aim_wfn *w = molecule_wfn("water", 0);
        CHECK(w != NULL, "water");
        run_t *a = (run_t *)malloc(sizeof(run_t)), *b = (run_t *)malloc(sizeof(run_t));
        CHECK(a && b, "memory");
        exact_search(w, "off", a);
        exact_search(w, "report", b);
        CHECK(a->rc == AIM_OK && b->rc == AIM_OK && a->ext.n_eval == b->ext.n_eval && b->ext.n_ops_used == 1 &&
                  a->rep.n_written == b->rep.n_written && memcmp(a->cp, b->cp, sizeof(aim_cp) * (size_t)a->rep.n_written) == 0,
              "--symmetry report: %lld evaluations against %lld of off, %d operations used", (long long)b->ext.n_eval,
              (long long)a->ext.n_eval, (int)b->ext.n_ops_used);
        free(a);
        free(b);
    }
    if (test_cube()) return 1;
    fflush(stdout);
    if (test_cube_failures()) return 1;
    fflush(stdout);
    /* the surrogate: aligned frames (the rotated coefficients are the sampled ones), and groups the angular rule does not preserve */
    if (test_surrogate("water", 2, 1) || test_surrogate("methane", 2, 1) || test_surrogate("methane", 4, 1) ||
        test_surrogate("ammonia", 2, 0) || test_surrogate("ammonia", 4, 0) || test_surrogate("ethane", 2, 0)) return 1;
    fflush(stdout);
    if (test_guided("water", 2) || test_guided("methane", 2) || test_guided("ammonia", 2) || test_guided("ethane", 2)) return 1;
    printf("ok: small C1 parity, independent raw topology references, and automatic symmetry orbit checks verified\n");
    return 0;
}
