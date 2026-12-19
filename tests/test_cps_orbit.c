/*
 * test_cps_orbit.c -- the critical-point search on orbit representatives
 *
 * A density with a certified group has |G| equivalent copies of every critical point, and the search looks for one of each:
 * it seeds one point of each orbit of nuclei, pair lines, centroids and shell directions, thins the seeds that fill space
 * to the fundamental domain, follows graph seeds from representatives only, unfolds what it finds by the group, evaluates
 * the density at one image of every orbit it unfolds, and searches the images of an orbit that fails that check as seeds.
 * The multipole approximate density samples one center of each orbit and rotates the real-harmonic coefficients (Wigner
 * D, l <= lmax) to the others. This test proves, against the search under --symmetry off:
 *
 *   1. water, ammonia, methane, ethylene, ethane and benzene (the native SCF, in the frames of their point groups): the list
 *      of points (kind, signature, position within the merge distance, eigenvalues of the Hessian) is that of the C1 search,
 *      with the operations that the state certified (4, 6, 24, 8, 12, 24), no orbit searched explicitly, and the work shrinks
 *      by the order of the group (with the 30 percent that the points on symmetry elements and the description of each orbit
 *      cost): the Newton iterations from the seeds, and the search without the mesh of the box faces. The mesh is evaluated
 *      once for each of its orbits, which is all that the group can give (a box that the group does not map onto itself
 *      leaves most of its mesh in orbits of one point): the table says what the mesh costs.
 *      The axes that at least half of the operations fix pointwise are scanned in one dimension (water, ammonia, ethane, benzene:
 *      one; ethylene: three; methane: none), which is how the symmetric search finds the maximum behind the lithium of LiH in
 *      the def2-TZVP basis, and the bond point before it, that no seed in the fundamental domain reaches.
 *   1b. the wavefunctions of tests/data (diatomics, helium, water, formaldehyde, ethane, tetrahedrane, a model of three
 *      Gaussians): the points, statuses and Poincare-Hopf sums of the two searches are the same, and the axes that are scanned.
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
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_SOURCE_DIR
#define AIM_SOURCE_DIR "."
#endif

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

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
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return NULL;
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, m.n, m.Z, m.xyz, 0, 1, &e);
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
static aim_ctx *make_ctx(const char *mode)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return NULL;
    const int thin = (strcmp(mode, "thin") == 0);
    if (aim_ctx_set_param_str(ctx, "sym.mode", thin ? "auto" : mode, NULL, 0) != AIM_OK ||
        (thin && aim_ctx_set_param_i64(ctx, "cp.seed_thinning", 1) != AIM_OK)) {
        aim_ctx_destroy(ctx);
        return NULL;
    }
    return ctx;
}

/* the exhaustive search of the exact density, as aim run makes it, in a symmetry mode */
static void exact_search(const aim_wfn *w, const char *mode, run_t *r)
{
    aim_ctx *ctx = make_ctx(mode);
    memset(r, 0, sizeof(*r));
    r->rc = ctx ? aim_cps_search_wfn_ext(ctx, w, NULL, MAXCP, r->cp, &r->rep, &r->ext) : AIM_ERR_ARG;
    aim_ctx_destroy(ctx);
}

/* the points of b are those of a: kind, signature, position within the merge distance, eigenvalues of the Hessian (relative
 * to the largest) and the density, each point of a matched by a point of b that is matched by no other */
static int same_points(const aim_cp *a, int32_t na, const aim_cp *b, int32_t nb, double eig_tol, const char *label,
                       double *worst_pos, double *worst_eig)
{
    char used[MAXCP];
    memset(used, 0, sizeof(used));
    *worst_pos = 0.0;
    *worst_eig = 0.0;
    if (na != nb) {
        fprintf(stderr, "FAIL: %s: %d points against %d\n", label, (int)na, (int)nb);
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
            fprintf(stderr, "FAIL: %s: the point %d (type %d at %.6f %.6f %.6f) has no partner within %.1e (nearest %.3e)\n",
                    label, (int)i, (int)a[i].type, a[i].xyz[0], a[i].xyz[1], a[i].xyz[2], MERGE_DIST, bd);
            return 0;
        }
        used[best] = 1;
        const aim_cp *q = &b[best];
        if (a[i].signature != q->signature || a[i].rank != q->rank) {
            fprintf(stderr, "FAIL: %s: the point %d differs in signature or rank\n", label, (int)i);
            return 0;
        }
        double big = 0.0, de = 0.0;
        for (int k = 0; k < 3; ++k) {
            big = fmax(big, fabs(a[i].hess_eig[k]));
            de = fmax(de, fabs(a[i].hess_eig[k] - q->hess_eig[k]));
        }
        if (de > eig_tol * big || fabs(a[i].rho - q->rho) > 1e-5 * fabs(a[i].rho)) {
            fprintf(stderr, "FAIL: %s: the point %d differs in its Hessian (%.3e relative) or its density\n", label, (int)i,
                    big > 0.0 ? de / big : de);
            return 0;
        }
        *worst_pos = fmax(*worst_pos, bd);
        *worst_eig = fmax(*worst_eig, big > 0.0 ? de / big : de);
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

static int test_molecule(const char *name, int expect_ops, int rotated, counters *out)
{
    aim_wfn *w = molecule_wfn(name, rotated);
    CHECK(w != NULL, "%s: native RHF", name);
    /* the group the search is given: the certified group of the wavefunction, restricted to its centers */
    aim_ctx *ctx = make_ctx("thin");
    CHECK(ctx != NULL, "context");
    aim_sym_group grp;
    CHECK(aim_sym_get_wfn(ctx, w, &grp) == AIM_OK, "%s: the group", name);
    (void)aim_sym_group_filter_sites(ctx, &grp, w->n_atoms, w->atom_xyz, "critical-point search");
    aim_ctx_destroy(ctx);

    run_t *off = (run_t *)malloc(sizeof(run_t)), *sym = (run_t *)malloc(sizeof(run_t));
    CHECK(off && sym, "memory");
    exact_search(w, "off", off);
    exact_search(w, "thin", sym);
    CHECK(off->rc == AIM_OK && sym->rc == AIM_OK, "%s: search status %d (off) %d (sym)", name, (int)off->rc, (int)sym->rc);
    if (!rotated) {
        /* the default (cp.seed_thinning off): the group plays no part, and the search is that of --symmetry off, call for call */
        run_t *def = (run_t *)malloc(sizeof(run_t));
        CHECK(def != NULL, "memory");
        exact_search(w, "auto", def);
        CHECK(def->rc == off->rc && def->ext.n_ops_used == 1 && def->ext.n_eval == off->ext.n_eval && def->ext.n_axes_scanned == 0 &&
                  def->rep.n_written == off->rep.n_written &&
                  memcmp(def->cp, off->cp, sizeof(aim_cp) * (size_t)off->rep.n_written) == 0,
              "%s: the default search is not that of --symmetry off: %lld evaluations against %lld, %d operations used", name,
              (long long)def->ext.n_eval, (long long)off->ext.n_eval, (int)def->ext.n_ops_used);
        free(def);
    }
    CHECK(off->rep.euler == 1 && sym->rep.euler == 1, "%s: Poincare-Hopf sum %d (off) %d (sym)", name, (int)off->rep.euler,
          (int)sym->rep.euler);
    double wp = 0.0, we = 0.0;
    CHECK(same_points(off->cp, off->rep.n_written, sym->cp, sym->rep.n_written, 1e-5, name, &wp, &we),
          "%s: the points of the symmetric search are not those of the C1 search", name);
    CHECK(sym->ext.n_ops_used == expect_ops && grp.n_ops == expect_ops, "%s: %d operations used (%d certified), expected %d", name,
          (int)sym->ext.n_ops_used, (int)grp.n_ops, expect_ops);
    CHECK(off->ext.n_ops_used == 1, "%s: the C1 search used %d operations", name, (int)off->ext.n_ops_used);
    CHECK(sym->ext.n_orbits_explicit == 0, "%s: %d orbits failed their check", name, (int)sym->ext.n_orbits_explicit);
    /* the axes that at least half of the operations fix pointwise: the C2 axis of water, the C3 axis of ammonia and of ethane, the
     * C6 axis of benzene, the three C2 axes of ethylene; none in methane (C3 axes: 6 of 24 operations) */
    {
        const int want = !strcmp(name, "ethylene") ? 3 : (!strcmp(name, "methane") ? 0 : 1);
        CHECK(sym->ext.n_axes_scanned == want && off->ext.n_axes_scanned == 0, "%s: %d axes scanned (expected %d), %d in the C1 search", name,
              (int)sym->ext.n_axes_scanned, want, (int)off->ext.n_axes_scanned);
    }
    CHECK(sym->ext.n_orbits_unfolded > 0 && sym->ext.n_eval_verify > 0, "%s: no orbit was unfolded and checked", name);

    const int64_t eo = off->ext.n_eval, es = sym->ext.n_eval;
    const int64_t so = off->ext.n_eval_seeds, ss = sym->ext.n_eval_seeds;
    const int64_t fo = off->ext.n_eval_faces, fs = sym->ext.n_eval_faces;
    const int32_t G = expect_ops;
    const int32_t box_ops = box_group_order(&grp, w->atom_xyz, w->n_atoms, 12.0);
    const int32_t orbits = mesh_orbits(&grp, w->atom_xyz, w->n_atoms, 12.0, grp.site_tol > 0.0 ? grp.site_tol : 1e-6);
    CHECK(fo == 6 * 41 * 41, "%s: the C1 mesh has %lld evaluations", name, (long long)fo);
    CHECK(orbits > 0 && fs == orbits, "%s: the mesh is evaluated at %lld points, its orbits are %d", name, (long long)fs, (int)orbits);
    printf("%-8s%s |G|=%2d box %2d | seeds started %5lld -> %4lld | evaluations %7lld -> %6lld (%.4f; 1.3/|G| = %.4f) | seeds %7lld -> %6lld "
           "(%.4f) | without the mesh %7lld -> %6lld (%.4f) | mesh %5lld -> %5lld | check %lld, ascents %lld -> %lld\n",
           name, rotated ? "*" : " ", (int)G, (int)box_ops, (long long)off->ext.n_seeds_started, (long long)sym->ext.n_seeds_started,
           (long long)eo, (long long)es, (double)es / (double)eo, 1.3 / (double)G, (long long)so, (long long)ss, (double)ss / (double)so,
           (long long)(eo - fo), (long long)(es - fs), (double)(es - fs) / (double)(eo - fo), (long long)fo, (long long)fs,
           (long long)sym->ext.n_eval_verify, (long long)off->ext.n_eval_attractors, (long long)sym->ext.n_eval_attractors);
    printf("         worst position difference %.2e bohr, worst eigenvalue difference %.2e (relative)\n", wp, we);
    /* the work divides by the order of the group, with the slack of the points on symmetry elements and of the description
     * of each orbit: the iterations from the seeds, and the search without the mesh of the box. The Halton points of the
     * fundamental domain are a count that depends on the orientation of the molecule, so a rotated one has 20 percent more. */
    const double slack = rotated ? 1.6 : 1.3;
    CHECK((double)ss * (double)G <= slack * (double)so, "%s: the iterations from the seeds are %lld against %lld (%.4f, bound %.4f)", name,
          (long long)ss, (long long)so, (double)ss / (double)so, slack / (double)G);
    CHECK((double)(es - fs) * (double)G <= slack * (double)(eo - fo), "%s: the search without the mesh is %lld against %lld (%.4f, bound %.4f)",
          name, (long long)(es - fs), (long long)(eo - fo), (double)(es - fs) / (double)(eo - fo), slack / (double)G);
    CHECK(sym->ext.n_seeds_started * 2 <= off->ext.n_seeds_started, "%s: %lld seeds started against %lld", name,
          (long long)sym->ext.n_seeds_started, (long long)off->ext.n_seeds_started);
    /* the whole search, mesh included, at 1.3/|G| of the C1 search: where the group maps the box onto itself (water, methane,
     * ethylene) the mesh divides by the order of the group, and in benzene (8 of 24) the mesh is a twentieth of the search.
     * The box of ammonia (2 of 6) and of ethane (4 of 12) leaves most of the mesh in orbits of one point, so that their total
     * is the printed ratio above the bound, 10 and 3 percent, and the bound is asserted on what the group does divide. */
    if (!rotated && strcmp(name, "ammonia") != 0 && strcmp(name, "ethane") != 0) {
        CHECK((double)es * (double)G <= 1.3 * (double)eo, "%s: the search is %lld evaluations against %lld (%.4f, bound %.4f)", name,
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
 * 1b. the wavefunctions of tests/data (diatomics whose tails have points that only a few seeds of the C1 search reach, small
 *     molecules with diffuse functions, the clusters of helium, a model of three Gaussians): the points of the symmetric search
 *     are those of the C1 search, and the statuses are the same
 * ------------------------------------------------------------------------------------------------------------ */

/* the flags that describe the density and not the seeds that happened to reach below the floor or a point without a Hessian */
#define STRUCTURAL_FLAGS (AIM_CPS_PH_MISMATCH | AIM_CPS_TRUNCATED | AIM_CPS_DENSITY_AT_BOX | AIM_CPS_SOURCE_FAILED | AIM_CPS_SEPARATE_REGIONS)

static int test_data_file(const char *file, int expect_n, int expect_axes, int *n_eval_off, int *n_eval_sym)
{
    char path[1024];
    int32_t fmt = 0, perm = 0, st = 0;
    double oerr = 1.0;
    snprintf(path, sizeof(path), "%s/tests/data/%s", AIM_SOURCE_DIR, file);
    aim_wfn *w = aim_wfn_load_file(path, &fmt, &oerr, &perm, &st);
    CHECK(w != NULL, "%s: cannot load (status %d)", file, (int)st);
    run_t *off = (run_t *)malloc(sizeof(run_t)), *sym = (run_t *)malloc(sizeof(run_t)), *def = (run_t *)malloc(sizeof(run_t));
    CHECK(off && sym && def, "memory");
    exact_search(w, "off", off);
    exact_search(w, "thin", sym);
    exact_search(w, "auto", def);
    /* the default: the search of --symmetry off, call for call (cp.seed_thinning is off) */
    CHECK(def->rc == off->rc && def->ext.n_ops_used == 1 && def->ext.n_eval == off->ext.n_eval && def->rep.n_written == off->rep.n_written &&
              memcmp(def->cp, off->cp, sizeof(aim_cp) * (size_t)off->rep.n_written) == 0,
          "%s: the default search is not that of --symmetry off: %lld evaluations against %lld, %d operations used", file, (long long)def->ext.n_eval,
          (long long)off->ext.n_eval, (int)def->ext.n_ops_used);
    CHECK(off->rc == sym->rc && ((off->rep.status_flags ^ sym->rep.status_flags) & STRUCTURAL_FLAGS) == 0 && off->rep.euler == sym->rep.euler,
          "%s: status %d against %d, flags %d against %d, Poincare-Hopf sum %d against %d", file, (int)sym->rc, (int)off->rc,
          (int)sym->rep.status_flags, (int)off->rep.status_flags, (int)sym->rep.euler, (int)off->rep.euler);
    CHECK(expect_n < 0 || off->rep.n_written == expect_n, "%s: the C1 search lists %d points, expected %d", file, (int)off->rep.n_written, expect_n);
    double wp = 0.0, we = 0.0;
    CHECK(same_points(off->cp, off->rep.n_written, sym->cp, sym->rep.n_written, 1e-5, file, &wp, &we),
          "%s: the points of the symmetric search are not those of the C1 search", file);
    CHECK(off->ext.n_ops_used == 1 && sym->ext.n_ops_used >= 1 && sym->ext.n_axes_scanned == expect_axes && off->ext.n_axes_scanned == 0,
          "%s: %d operations, %d axes scanned (expected %d)", file, (int)sym->ext.n_ops_used, (int)sym->ext.n_axes_scanned, expect_axes);
    printf("%-30s %2d operations | %2d points (%d,%d,%d,%d) | evaluations %7lld -> %6lld (%.4f) | scan %d axes, %lld | worst %.1e bohr, %.1e\n", file,
           (int)sym->ext.n_ops_used, (int)off->rep.n_written, (int)off->rep.counts_nbrc[0], (int)off->rep.counts_nbrc[1],
           (int)off->rep.counts_nbrc[2], (int)off->rep.counts_nbrc[3], (long long)off->ext.n_eval, (long long)sym->ext.n_eval,
           (double)sym->ext.n_eval / (double)off->ext.n_eval, (int)sym->ext.n_axes_scanned, (long long)sym->ext.n_eval_scan, wp, we);
    if (n_eval_off) *n_eval_off = (int)off->ext.n_eval;
    if (n_eval_sym) *n_eval_sym = (int)sym->ext.n_eval;
    free(off);
    free(sym);
    free(def);
    aim_wfn_destroy(w);
    return 0;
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
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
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

int main(void)
{
    static const struct { const char *name; int ops; } mols[] = {
        {"water", 4}, {"ammonia", 6}, {"methane", 24}, {"ethylene", 8}, {"ethane", 12}, {"benzene", 24}};
    counters c[6];
    memset(c, 0, sizeof(c));
    if (test_b48()) return 1;
    fflush(stdout);
    printf("the exhaustive search of the exact density, --symmetry off against auto (evaluations of the density; * rotated)\n");
    for (int i = 0; i < 6; ++i) {
        if (test_molecule(mols[i].name, mols[i].ops, 0, &c[i])) return 1;
        fflush(stdout);
    }
    /* the box: the group maps the box of the search onto itself for water (4 of 4), methane (24 of 24), ethylene (8 of 8); of
     * the 6 operations of ammonia the box takes 2, of the 12 of ethane 4 */
    for (int i = 0; i < 6; ++i) {
        /* what the mesh costs: its orbits, against the box's own share of the group */
        CHECK((double)c[i].faces_sym * (double)c[i].box_ops <= 1.3 * (double)c[i].faces_off,
              "%s: the mesh costs %lld, the box group has %d operations", mols[i].name, (long long)c[i].faces_sym, (int)c[i].box_ops);
    }
    {
        counters rot, aligned = c[2];
        if (test_molecule("methane", 24, 1, &rot)) return 1;
        CHECK((double)rot.seeds_sym <= 1.25 * (double)aligned.seeds_sym && (double)rot.seeds_sym >= 0.75 * (double)aligned.seeds_sym,
              "the rotated methane takes %lld iterations from its seeds, the aligned one %lld", (long long)rot.seeds_sym,
              (long long)aligned.seeds_sym);
    }
    {
        /* the wavefunctions of tests/data: name, points, axes scanned */
        static const struct { const char *file; int n; int axes; } files[] = {
            {"lih_rhf_def2tzvp.wfx", 7, 1}, {"lih_rhf_631gs.wfx", 7, 1},  {"li2_rhf_def2tzvp.wfx", 5, 1}, {"lif_rhf_631gd.wfx", 5, 1},
            {"h2p_augccpvqz.wfx", 5, 1},    {"he2_8bohr_631g.wfx", 3, 1}, {"he2_34bohr_631g.wfx", 2, 1},   {"he3_far_631g.wfx", 3, 0},
            {"h2o_rhf_631gs.wfx", 5, 1},    {"toy_nna_0.0003.wfx", 5, 1}, {"toy_nna_0.002.wfx", 5, 1},     {"ethane_pyscf.wfx", 15, 1},
            {"h2co_pbe0_def2tzvp.wfx", 7, 1}, {"tetrahedrane_rhf_def2tzvp.wfx", 23, 0}};
        printf("the wavefunctions of tests/data, the exhaustive search --symmetry off against auto\n");
        for (size_t i = 0; i < sizeof(files) / sizeof(files[0]); ++i) {
            if (test_data_file(files[i].file, files[i].n, files[i].axes, NULL, NULL)) return 1;
            fflush(stdout);
        }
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
    printf("ok: the points of the symmetric search are those of the C1 search at a fraction of its work\n");
    return 0;
}
