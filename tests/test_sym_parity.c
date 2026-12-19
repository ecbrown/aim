/*
 * test_sym_parity.c -- the run with the symmetry of the molecule against the run without it (--symmetry off), for the
 * modules that do the work of one atom of an orbit of equivalent atoms and give the others by the operation that maps
 * one onto the other.
 *
 * A module that reuses the work of equivalent atoms has to give what the run does when it computes every atom itself.
 * Each case builds the same input twice, in a context with the symmetry of the run (the default) and in a context with
 * sym.mode off, and compares every result of the two runs; where the reused path is exact (the operation is a rotation
 * of the stored work) the comparison is to rounding, otherwise within the error the module itself reports or the
 * accuracy it states. A case also checks that the saving is real (the unfolded atoms did no work of their own with the
 * symmetry on) and that sym.mode off did every atom.
 *
 *   df         the Gaussian density fit of water and ammonia: the auxiliary shells of equivalent centres are copies of
 *              the shells of the representative; the fit, its report and the density it gives are those of the run
 *              that builds every centre's shells itself, bit for bit.
 *   zero_ode   the Zero-ODE flux through the surface between the two atoms of a symmetric bond: the mirror disk (no
 *              iteration) against the collocation, within the zero-flux residual of the collocation; a polarised bond
 *              takes the iteration in both modes and gives the same numbers.
 *   scene      the critical points, the bond paths and the gradient lines of four s centres on a square and of water:
 *              the paths of equivalent bond critical points are carried by the operation, and are the paths traced
 *              by themselves, as curves.
 *   atoms      aim_integrate_basins_tol: the atoms of H2 (along z, and in a general direction): the second atom
 *              takes no samples with the symmetry on, and equals the atom integrated by itself to rounding.
 *   electric   the electric response of H2 (along z, general direction) to rounding, of water within the accuracy of
 *              the zero-flux surfaces of the response (about 1e-3 electron per basin, which is far above the
 *              quadrature tolerance, and which the response does not report per basin).
 *   magnetic   the magnetic response (the susceptibility of the basins and the shielding of the nuclei by the current of
 *              each basin), same fixtures and the same statement of accuracy.
 *
 * The cases are selected by their name on the command line; with none, all run. The test uses the public interface
 * only, so a hosted twin links the bundle.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

#define N_MODES 2 /* 0: the symmetry of the run, 1: sym.mode off */

static const char *const MODE_NAME[N_MODES] = {"auto", "off"};

static aim_ctx *context(int off, double quad_tol)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return NULL;
    if ((off && aim_ctx_set_param_str(ctx, "sym.mode", "off", NULL, 0) != AIM_OK) ||
        (quad_tol > 0.0 && aim_ctx_set_param_f64(ctx, "quad.tol", quad_tol) != AIM_OK)) {
        aim_ctx_destroy(ctx);
        return NULL;
    }
    return ctx;
}

/* the native RHF density of a geometry, from a context of its own (the wavefunction does not depend on it) */
static aim_wfn *native(int32_t n, const double *Z, const double *xyz)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    double e = 0.0;
    aim_wfn *w = ctx ? aim_wfn_from_geometry(ctx, n, Z, xyz, 0, 1, &e) : NULL;
    aim_ctx_destroy(ctx);
    return w;
}

static const double WATER_Z[3] = {8.0, 1.0, 1.0};
static const double WATER_XYZ[9] = {0.0, 0.0, 0.2217, 0.0, 1.4309, -0.8867, 0.0, -1.4309, -0.8867};
static const double AMMONIA_Z[4] = {7.0, 1.0, 1.0, 1.0};
static const double AMMONIA_XYZ[12] = {0.0, 0.0, 0.2,  1.7, 0.0, -0.5,
                                       -0.85, 1.47224318643355, -0.5, -0.85, -1.47224318643355, -0.5};
static const double H2_Z[2] = {1.0, 1.0};

/* H2 with the bond along z, or along the direction (1, 2, 2) / 3 */
static void h2_geometry(int rotated, double xyz[6])
{
    static const double u[3] = {1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0};
    for (int i = 0; i < 3; ++i) {
        const double d = rotated ? u[i] : (i == 2 ? 1.0 : 0.0);
        xyz[i] = -0.7 * d;
        xyz[3 + i] = 0.7 * d;
    }
}

static int same_bits(double a, double b)
{
    return memcmp(&a, &b, sizeof(double)) == 0;
}

/* the largest difference of two arrays, 0 when they are equal; NaN in one of them is reported as infinity */
static double max_diff(const double *a, const double *b, size_t n)
{
    double m = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (same_bits(a[i], b[i])) continue;
        const double d = fabs(a[i] - b[i]);
        if (!(d <= m)) m = isfinite(d) ? d : INFINITY;
    }
    return m;
}

/* ---------------------------------------------------------------------------------------------------------------- */

static int df_molecule(const char *name, int32_t n, const double *Z, const double *xyz)
{
    aim_wfn *w = native(n, Z, xyz);
    CHECK(w != NULL, "%s: native RHF", name);
    enum { NP = 24 };
    double pts[3 * NP], rho[N_MODES][NP], grad[N_MODES][3 * NP];
    for (int p = 0; p < NP; ++p) {
        const double s = (double)p;
        pts[3 * p] = 2.1 * sin(0.7 * s + 0.3);
        pts[3 * p + 1] = 1.9 * cos(1.1 * s + 0.2);
        pts[3 * p + 2] = 1.6 * sin(0.5 * s - 0.4) - 0.2;
    }
    aim_gaussian_df_report rep[N_MODES];
    memset(rep, 0, sizeof(rep));
    for (int mode = 0; mode < N_MODES; ++mode) {
        aim_ctx *ctx = context(mode, 0.0);
        CHECK(ctx != NULL, "%s: context", name);
        int32_t st = AIM_OK;
        aim_gaussian_df *g = aim_gaussian_df_build_wfn(ctx, w, NULL, NULL, &rep[mode], &st);
        CHECK(g != NULL && st == AIM_OK, "%s (%s): density fit status %d", name, MODE_NAME[mode], (int)st);
        const aim_wfn *cw = aim_gaussian_df_cartoon_wfn(g);
        CHECK(cw != NULL, "%s (%s): cartoon", name, MODE_NAME[mode]);
        CHECK(aim_eval_density_batch(ctx, cw, NP, pts, 1, 0, rho[mode], grad[mode], NULL, NULL, NULL, NULL) == AIM_OK,
              "%s (%s): cartoon density", name, MODE_NAME[mode]);
        aim_gaussian_df_destroy(g);
        aim_ctx_destroy(ctx);
    }
    const aim_gaussian_df_report *a = &rep[0], *b = &rep[1];
    CHECK(a->n_centers == b->n_centers && a->n_aux_shells == b->n_aux_shells && a->n_aux_funcs == b->n_aux_funcs &&
              a->n_coulomb_fit == b->n_coulomb_fit && a->n_sobolev_fit == b->n_sobolev_fit,
          "%s: auxiliary basis of the symmetric run (%d shells, %d functions) is not that of the run without symmetry "
          "(%d, %d)",
          name, (int)a->n_aux_shells, (int)a->n_aux_funcs, (int)b->n_aux_shells, (int)b->n_aux_funcs);
    const double ra[] = {a->charge_exact, a->charge_coulomb_fit, a->charge_sobolev_fit, a->coulomb_self_fit_ha,
                         a->coulomb_residual_ha, a->sobolev_h1_residual, a->tier2_trace, a->sample_max_err_rho,
                         a->sample_max_err_grad, a->sample_max_err_hess};
    const double rb[] = {b->charge_exact, b->charge_coulomb_fit, b->charge_sobolev_fit, b->coulomb_self_fit_ha,
                         b->coulomb_residual_ha, b->sobolev_h1_residual, b->tier2_trace, b->sample_max_err_rho,
                         b->sample_max_err_grad, b->sample_max_err_hess};
    const double dr = max_diff(ra, rb, sizeof(ra) / sizeof(ra[0]));
    CHECK(dr == 0.0, "%s: the fit report differs by %.3e", name, dr);
    const double dd = max_diff(rho[0], rho[1], NP), dg = max_diff(grad[0], grad[1], 3 * NP);
    CHECK(dd == 0.0 && dg == 0.0, "%s: the fitted density differs by %.3e, its gradient by %.3e", name, dd, dg);
    printf("density fit of %s: %d centres, %d auxiliary shells, %d functions; report, density and gradient identical "
           "with the symmetry on and off\n",
           name, (int)a->n_centers, (int)a->n_aux_shells, (int)a->n_aux_funcs);
    aim_wfn_destroy(w);
    return 0;
}

static int case_df(void)
{
    if (df_molecule("water", 3, WATER_Z, WATER_XYZ)) return 1;
    return df_molecule("ammonia", 4, AMMONIA_Z, AMMONIA_XYZ);
}

/* ---------------------------------------------------------------------------------------------------------------- */

/* the overlap of two normalised s Gaussians a distance R apart */
static double s_overlap(double a, double b, double R)
{
    const double p = a + b;
    return pow(4.0 * a * b / (p * p), 0.75) * exp(-a * b / p * R * R);
}

/* one orbital on two s functions of exponent al, 2 bohr apart, coefficients (c1, c2) normalised to one electron pair:
 * equal coefficients make a symmetric bond (a mirror exchanges the atoms), unequal ones a polarised bond */
static aim_wfn *bond_orbital(double al, double c1, double c2)
{
    const double R = 2.0, S = s_overlap(al, al, R);
    const double nrm = 1.0 / sqrt(c1 * c1 + c2 * c2 + 2.0 * c1 * c2 * S);
    const double Z[2] = {1.0, 1.0}, x[6] = {0.0, 0.0, -0.5 * R, 0.0, 0.0, 0.5 * R}, a[2] = {al, al};
    const double one[2] = {1.0, 1.0}, occ[1] = {1.0}, C[2] = {c1 * nrm, c2 * nrm};
    const int32_t at[2] = {0, 1}, l[2] = {0, 0}, np[2] = {1, 1};
    return aim_wfn_create_gto(2, Z, x, 2, at, l, np, a, one, 0, 1, 1, occ, C);
}

static int case_zero_ode(void)
{
    for (int polarised = 0; polarised < 2; ++polarised) {
        aim_wfn *w = polarised ? bond_orbital(1.2, 0.8, 0.5) : bond_orbital(0.65, 1.0, 1.0);
        CHECK(w != NULL, "bond orbital");
        aim_zero_ode_ias_result ias[N_MODES];
        memset(ias, 0, sizeof(ias));
        for (int mode = 0; mode < N_MODES; ++mode) {
            aim_ctx *ctx = context(mode, 0.0);
            CHECK(ctx != NULL, "context");
            const int32_t rc = aim_ias_gauss_maxwell_zero_ode(ctx, w, 0, 1, 5.2, 8, 2, &ias[mode]);
            CHECK(rc == AIM_OK, "%s bond (%s): zero-ODE status %d", polarised ? "polarised" : "symmetric",
                  MODE_NAME[mode], (int)rc);
            aim_ctx_destroy(ctx);
        }
        if (!polarised) {
            CHECK(ias[0].mirror_exact == 1 && ias[0].n_iters == 0,
                  "symmetric bond with the symmetry on: mirror disk expected (mirror %d, %d iterations)",
                  (int)ias[0].mirror_exact, (int)ias[0].n_iters);
            CHECK(ias[1].mirror_exact == 0 && ias[1].n_iters > 0,
                  "symmetric bond with sym.mode off: collocation expected (mirror %d, %d iterations)",
                  (int)ias[1].mirror_exact, (int)ias[1].n_iters);
            /* the collocation is the estimate: its surface has a zero-flux residual (rms cosine), and the flux
             * through a surface off the true one is wrong by about that much */
            const double bound = 2.0 * ias[1].rms_zero_flux_cos + 1e-12;
            const double d[] = {fabs(ias[0].Q_net - ias[1].Q_net), fabs(ias[0].N_elec - ias[1].N_elec),
                                fabs(ias[0].flux_ias - ias[1].flux_ias), fabs(ias[0].flux_cap - ias[1].flux_cap),
                                fabs(ias[0].L_defect_2d - ias[1].L_defect_2d)};
            for (size_t k = 0; k < sizeof(d) / sizeof(d[0]); ++k)
                CHECK(d[k] <= bound, "symmetric bond: quantity %d differs by %.3e, residual of the collocation %.3e",
                      (int)k, d[k], ias[1].rms_zero_flux_cos);
            CHECK(fabs(ias[0].ias_area - ias[1].ias_area) <= bound * (1.0 + ias[0].ias_area),
                  "symmetric bond: area of the surface differs by %.3e", fabs(ias[0].ias_area - ias[1].ias_area));
            printf("symmetric bond: mirror disk Q = %.12f in 0 iterations; collocation Q = %.12f in %d iterations "
                   "(residual %.2e); difference %.2e\n",
                   ias[0].Q_net, ias[1].Q_net, (int)ias[1].n_iters, ias[1].rms_zero_flux_cos, d[0]);
        } else {
            CHECK(ias[0].mirror_exact == 0 && ias[1].mirror_exact == 0 && ias[0].n_iters > 0 && ias[0].n_iters == ias[1].n_iters,
                  "polarised bond: the iteration in both modes (%d, %d iterations; mirror %d, %d)", (int)ias[0].n_iters,
                  (int)ias[1].n_iters, (int)ias[0].mirror_exact, (int)ias[1].mirror_exact);
            const double a[] = {ias[0].Q_net, ias[0].N_elec, ias[0].flux_ias, ias[0].flux_cap, ias[0].ias_area,
                                ias[0].rms_zero_flux_cos, ias[0].L_defect_2d};
            const double b[] = {ias[1].Q_net, ias[1].N_elec, ias[1].flux_ias, ias[1].flux_cap, ias[1].ias_area,
                                ias[1].rms_zero_flux_cos, ias[1].L_defect_2d};
            const double d = max_diff(a, b, sizeof(a) / sizeof(a[0]));
            CHECK(d == 0.0, "polarised bond: the two modes differ by %.3e", d);
            printf("polarised bond: collocation in both modes (%d iterations), Q = %.12f, identical\n",
                   (int)ias[0].n_iters, ias[0].Q_net);
        }
        aim_wfn_destroy(w);
    }
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- */

static double dist3(const double *p, const double *q)
{
    const double x = p[0] - q[0], y = p[1] - q[1], z = p[2] - q[2];
    return sqrt(x * x + y * y + z * z);
}

/* the distance of a point to the polyline of n points */
static double dist_to_polyline(const double *p, const double *pts, int32_t n)
{
    double best = INFINITY;
    for (int32_t k = 0; k + 1 < n; ++k) {
        const double *a = pts + 3 * k, *b = pts + 3 * (k + 1);
        double ab[3] = {b[0] - a[0], b[1] - a[1], b[2] - a[2]}, ap[3] = {p[0] - a[0], p[1] - a[1], p[2] - a[2]};
        const double len2 = ab[0] * ab[0] + ab[1] * ab[1] + ab[2] * ab[2];
        double t = len2 > 0.0 ? (ap[0] * ab[0] + ap[1] * ab[1] + ap[2] * ab[2]) / len2 : 0.0;
        t = t < 0.0 ? 0.0 : (t > 1.0 ? 1.0 : t);
        const double q[3] = {a[0] + t * ab[0], a[1] + t * ab[1], a[2] + t * ab[2]};
        const double d = dist3(p, q);
        if (d < best) best = d;
    }
    return best;
}

/* the scene of the symmetric run against the scene of sym.mode off: the same critical points (signature, place,
 * density), and every line of one is a line of the other as a curve (the ends in either order, every point of each on the
 * other within line_tol) */
static int compare_scenes(const char *name, const aim_scene *a, const aim_scene *b, double cp_tol, double line_tol)
{
    CHECK(a->n_atoms == b->n_atoms && a->n_cps == b->n_cps && a->n_lines == b->n_lines && a->n_meshes == b->n_meshes,
          "%s: %d/%d critical points, %d/%d lines, %d/%d meshes", name, (int)a->n_cps, (int)b->n_cps, (int)a->n_lines,
          (int)b->n_lines, (int)a->n_meshes, (int)b->n_meshes);
    CHECK(a->n_cps > 0 && a->n_lines > 0, "%s: the scene is empty", name);
    int32_t *used = (int32_t *)calloc((size_t)(a->n_cps + a->n_lines), sizeof(int32_t));
    CHECK(used != NULL, "memory");
    double worst_cp = 0.0, worst_rho = 0.0, worst_line = 0.0;
    for (int32_t i = 0; i < a->n_cps; ++i) {
        int32_t best = -1;
        double bd = INFINITY;
        for (int32_t j = 0; j < b->n_cps; ++j) {
            if (used[j] || b->cps[j].signature != a->cps[i].signature) continue;
            const double d = dist3(a->cps[i].xyz, b->cps[j].xyz);
            if (d < bd) { bd = d; best = j; }
        }
        CHECK(best >= 0 && bd <= cp_tol, "%s: critical point %d (signature %d) is not in the other scene (%.3e)", name,
              (int)i, (int)a->cps[i].signature, bd);
        used[best] = 1;
        if (bd > worst_cp) worst_cp = bd;
        const double dr = fabs(a->cps[i].rho - b->cps[best].rho) / (1.0 + fabs(a->cps[i].rho));
        if (dr > worst_rho) worst_rho = dr;
    }
    CHECK(worst_rho <= 1e-9, "%s: density at the critical points differs by %.3e", name, worst_rho);
    int32_t *line_used = used + a->n_cps;
    for (int32_t i = 0; i < a->n_lines; ++i) {
        const aim_scene_polyline *la = &a->lines[i];
        const double *pa = a->line_pts_xyz + 3 * (size_t)la->pt_offset;
        int32_t best = -1;
        double bd = INFINITY;
        for (int32_t j = 0; j < b->n_lines; ++j) {
            const aim_scene_polyline *lb = &b->lines[j];
            if (line_used[j] || lb->kind != la->kind) continue;
            const double *pb = b->line_pts_xyz + 3 * (size_t)lb->pt_offset;
            const double fwd = dist3(pa, pb) + dist3(pa + 3 * (la->n_pts - 1), pb + 3 * (lb->n_pts - 1));
            const double rev = dist3(pa, pb + 3 * (lb->n_pts - 1)) + dist3(pa + 3 * (la->n_pts - 1), pb);
            const double d = fwd < rev ? fwd : rev;
            if (d < bd) { bd = d; best = j; }
        }
        CHECK(best >= 0, "%s: line %d has no partner", name, (int)i);
        line_used[best] = 1;
        const aim_scene_polyline *lb = &b->lines[best];
        const double *pb = b->line_pts_xyz + 3 * (size_t)lb->pt_offset;
        double d = 0.0;
        for (int32_t k = 0; k < la->n_pts; ++k) {
            const double e = dist_to_polyline(pa + 3 * k, pb, lb->n_pts);
            if (e > d) d = e;
        }
        for (int32_t k = 0; k < lb->n_pts; ++k) {
            const double e = dist_to_polyline(pb + 3 * k, pa, la->n_pts);
            if (e > d) d = e;
        }
        CHECK(d <= line_tol, "%s: line %d (kind %d, %d points) differs from its partner (%d points) by %.3e", name,
              (int)i, (int)la->kind, (int)la->n_pts, (int)lb->n_pts, d);
        if (d > worst_line) worst_line = d;
    }
    printf("scene of %s: %d critical points (places agree to %.1e, densities to %.1e), %d lines agree as curves to %.1e\n",
           name, (int)a->n_cps, worst_cp, worst_rho, (int)a->n_lines, worst_line);
    free(used);
    return 0;
}

static int scene_pair(const char *name, const aim_wfn *w, uint32_t flags, double cp_tol, double line_tol)
{
    aim_scene sc[N_MODES];
    memset(sc, 0, sizeof(sc));
    for (int mode = 0; mode < N_MODES; ++mode) {
        aim_ctx *ctx = context(mode, 0.0);
        CHECK(ctx != NULL, "context");
        const int32_t rc = aim_scene_build(ctx, w, name, flags, &sc[mode]);
        CHECK(rc == AIM_OK, "%s (%s): scene status %d", name, MODE_NAME[mode], (int)rc);
        aim_ctx_destroy(ctx);
    }
    const int rc = compare_scenes(name, &sc[0], &sc[1], cp_tol, line_tol);
    aim_scene_free(&sc[0]);
    aim_scene_free(&sc[1]);
    return rc;
}

static int case_scene(void)
{
    /* four s centres on a square (2 bohr from its centre, exponent 0.8): four equivalent bond critical points, one ring */
    const double Zs[4] = {1.0, 1.0, 1.0, 1.0}, Rs[12] = {2, 0, 0, 0, 2, 0, -2, 0, 0, 0, -2, 0};
    const double occs[4] = {1.0, 1.0, 1.0, 1.0}, als[4] = {0.8, 0.8, 0.8, 0.8};
    const int32_t cens[4] = {0, 1, 2, 3}, lxyzs[12] = {0};
    double Cs[16] = {0.0};
    for (int i = 0; i < 4; ++i) Cs[i * 4 + i] = pow(1.6 / 3.14159265358979323846, 0.75);
    int32_t perm = 0, st = 0;
    double ortho = 0.0;
    aim_wfn *square = aim_wfn_create_raw_prims(4, Zs, Rs, 4, cens, NULL, lxyzs, als, 4, occs, Cs, NULL, 0, &ortho, &perm, &st);
    CHECK(square != NULL, "square: wavefunction");
    /* the critical points, the bond paths and the gradient lines; the surfaces between the atoms (AIM_SCENE_INCLUDE_IAS)
     * need the patch of the zero-flux solver to have n_polar x n_azimuth points, which the adaptive rule of the
     * solver does not give, so a scene that asks for them fails in either mode and has no pair to compare */
    const uint32_t flags = AIM_SCENE_INCLUDE_CPS | AIM_SCENE_INCLUDE_BONDS | AIM_SCENE_INCLUDE_GRADFLOW;
    if (scene_pair("square", square, flags, 1e-6, 1e-5)) return 1;
    aim_wfn_destroy(square);
    aim_wfn *water = native(3, WATER_Z, WATER_XYZ);
    CHECK(water != NULL, "water: native RHF");
    if (scene_pair("water", water, flags, 1e-6, 1e-5)) return 1;
    aim_wfn_destroy(water);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- */

static int case_atoms(void)
{
    for (int rotated = 0; rotated < 2; ++rotated) {
        double xyz[6];
        h2_geometry(rotated, xyz);
        aim_wfn *w = native(2, H2_Z, xyz);
        CHECK(w != NULL, "H2: native RHF");
        aim_atom_result at[N_MODES][2];
        aim_basin_error er[N_MODES][2];
        memset(at, 0, sizeof(at));
        memset(er, 0, sizeof(er));
        for (int mode = 0; mode < N_MODES; ++mode) {
            aim_ctx *ctx = context(mode, 0.0);
            CHECK(ctx != NULL, "context");
            const int32_t rc = aim_integrate_basins_tol(ctx, w, 1e-3, 1e-3, 0, at[mode], er[mode]);
            /* KNOWN FAILURE of 0.0.2 for the rotated H2 (both modes, symmetry on and off), cause B45 (blk/gate 80e2fa3, in
             * aim_basin_trace_stiff_tau: the stiff natural-time leg takes its steps with Rodas5P from the first stiff step):
             * aim_integrate_basins_tol leaves 30 panels per atom flagged unconverged and returns status -6. The populations
             * (N = 0.999999981), the error estimates (radial 7.3e-8) and every other number are those of a run that returns
             * 0; only the converged flag differs, and reverting 80e2fa3 alone restores status 0 with no unconverged panel.
             * The default `aim run` of the same molecule is not affected. The case stays slow (not quick, and not
             * experimental: it tests a shipping path) and the assertion is not relaxed, so it fails until the flag is
             * fixed, which is planned for a later release (CONVENTIONS.md, Section 9, item 15). */
            CHECK(rc == AIM_OK, "H2 %s (%s): atoms status %d", rotated ? "rotated" : "along z", MODE_NAME[mode], (int)rc);
            aim_ctx_destroy(ctx);
        }
        /* the saving: with the symmetry on the second atom took no samples; with it off it took as many as the first */
        CHECK(er[0][0].n_points > 0 && er[0][1].n_points == 0, "H2: with the symmetry on the atoms took %lld and %lld samples",
              (long long)er[0][0].n_points, (long long)er[0][1].n_points);
        CHECK(er[1][0].n_points > 0 && er[1][1].n_points > 0, "H2: with sym.mode off the atoms took %lld and %lld samples",
              (long long)er[1][0].n_points, (long long)er[1][1].n_points);
        double worst = 0.0;
        for (int a = 0; a < 2; ++a) {
            const double x[] = {at[0][a].N, at[0][a].q, at[0][a].G, at[0][a].K, at[0][a].L, at[0][a].volume,
                                at[0][a].dipole[0], at[0][a].dipole[1], at[0][a].dipole[2]};
            const double y[] = {at[1][a].N, at[1][a].q, at[1][a].G, at[1][a].K, at[1][a].L, at[1][a].volume,
                                at[1][a].dipole[0], at[1][a].dipole[1], at[1][a].dipole[2]};
            const double d = max_diff(x, y, sizeof(x) / sizeof(x[0]));
            if (d > worst) worst = d;
            CHECK(at[0][a].atom_index == a && at[1][a].atom_index == a, "atom index");
        }
        /* an exact path: the unfolded atom is the rotation of the stored one; the same integrals to rounding. The
         * dipole of the second atom is the inverse image of the first */
        CHECK(worst <= 1e-10, "H2 %s: the two modes differ by %.3e", rotated ? "rotated" : "along z", worst);
        double dsum = 0.0;
        for (int c = 0; c < 3; ++c) dsum = fmax(dsum, fabs(at[0][0].dipole[c] + at[0][1].dipole[c]));
        CHECK(dsum <= 1e-10, "H2: the dipoles of the two atoms add to %.3e", dsum);
        printf("atoms of H2 %s: the unfolded atom took 0 of %lld samples and equals the atom integrated by itself to %.1e "
               "(N = %.9f, dipole z %.9f)\n",
               rotated ? "in a general direction" : "along z", (long long)er[1][1].n_points, worst, at[0][1].N,
               at[0][1].dipole[2]);
        aim_wfn_destroy(w);
    }
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- */

typedef struct {
    double pop, dip, alpha, rest;
} electric_diff;

static int electric_pair(const char *name, const aim_wfn *w, double quad_tol, double tol_pop, double tol_alpha,
                         double tol_rest, int32_t expect_basins)
{
    aim_electric_basin_result bas[N_MODES][8];
    aim_electric_response_report rep[N_MODES];
    memset(bas, 0, sizeof(bas));
    memset(rep, 0, sizeof(rep));
    for (int mode = 0; mode < N_MODES; ++mode) {
        aim_ctx *ctx = context(mode, quad_tol);
        CHECK(ctx != NULL, "context");
        const int32_t rc = aim_eval_electric_response(ctx, w, 8, bas[mode], NULL, &rep[mode]);
        CHECK(rc == AIM_OK && rep[mode].n_basins == expect_basins, "%s (%s): electric response status %d, %d basins", name,
              MODE_NAME[mode], (int)rc, (int)rep[mode].n_basins);
        aim_ctx_destroy(ctx);
    }
    electric_diff worst = {0.0, 0.0, 0.0, 0.0};
    for (int32_t b = 0; b < expect_basins; ++b) {
        const aim_electric_basin_result *x = &bas[0][b], *y = &bas[1][b];
        CHECK(x->atom_index == y->atom_index && x->basin_index == y->basin_index, "%s: basin %d: atom %d against %d", name,
              (int)b, (int)x->atom_index, (int)y->atom_index);
        const double pop = fmax(fabs(x->N - y->N), fabs(x->q - y->q));
        const double dip = fmax(max_diff(x->dipole_pol, y->dipole_pol, 3), max_diff(x->dipole_bond_flux, y->dipole_bond_flux, 3));
        double alpha = 0.0;
        alpha = fmax(alpha, max_diff(x->alpha_bulk, y->alpha_bulk, 9));
        alpha = fmax(alpha, max_diff(x->alpha_ias_surface, y->alpha_ias_surface, 9));
        alpha = fmax(alpha, max_diff(x->alpha_pol, y->alpha_pol, 9));
        alpha = fmax(alpha, max_diff(x->alpha_ct_flux, y->alpha_ct_flux, 9));
        alpha = fmax(alpha, max_diff(x->alpha_total, y->alpha_total, 9));
        alpha = fmax(alpha, fabs(x->alpha_iso - y->alpha_iso));
        double rest = fmax(max_diff(x->dq_dE, y->dq_dE, 3), max_diff(x->dN_bulk_dE, y->dN_bulk_dE, 3));
        rest = fmax(rest, max_diff(x->dN_ias_dE, y->dN_ias_dE, 3));
        if (pop > worst.pop) worst.pop = pop;
        if (dip > worst.dip) worst.dip = dip;
        if (alpha > worst.alpha) worst.alpha = alpha;
        if (rest > worst.rest) worst.rest = rest;
    }
    CHECK(worst.pop <= tol_pop && worst.dip <= tol_alpha && worst.alpha <= tol_alpha && worst.rest <= tol_rest,
          "%s: the electric response differs between the modes: population %.3e (bound %.1e), dipole %.3e, alpha %.3e (bound "
          "%.1e), dq/dE %.3e (bound %.1e)",
          name, worst.pop, tol_pop, worst.dip, worst.alpha, tol_alpha, worst.rest, tol_rest);
    const double sums = fmax(max_diff(rep[0].alpha_basin_sum, rep[1].alpha_basin_sum, 9),
                             max_diff(rep[0].alpha_mol_exact, rep[1].alpha_mol_exact, 9));
    CHECK(sums <= tol_alpha && fabs(rep[0].closure_error_alpha - rep[1].closure_error_alpha) <= tol_alpha,
          "%s: the sum over the basins differs by %.3e", name, sums);
    printf("electric response of %s: %d basins, largest differences: population %.1e, dipole %.1e, alpha %.1e, dq/dE %.1e "
           "(closure %.1e and %.1e)\n",
           name, (int)expect_basins, worst.pop, worst.dip, worst.alpha, worst.rest, rep[0].closure_error_alpha,
           rep[1].closure_error_alpha);
    return 0;
}

static int case_electric(void)
{
    for (int rotated = 0; rotated < 2; ++rotated) {
        double xyz[6];
        h2_geometry(rotated, xyz);
        aim_wfn *w = native(2, H2_Z, xyz);
        CHECK(w != NULL, "H2: native RHF");
        if (electric_pair(rotated ? "H2 in a general direction" : "H2 along z", w, 0.0, 1e-10, 1e-10, 1e-10, 2)) return 1;
        aim_wfn_destroy(w);
    }
    aim_wfn *water = native(3, WATER_Z, WATER_XYZ);
    CHECK(water != NULL, "water: native RHF");
    /* the basins of the response are bounded by the surfaces of its collocation, accurate to a residual of about 1e-3, so
     * the populations of the two modes agree to a fraction of that (quad.tol only sets the quadrature on them) */
    if (electric_pair("water", water, 1e-3, 1e-3, 2e-2, 4e-3, 3)) return 1;
    aim_wfn_destroy(water);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- */

static int magnetic_pair(const char *name, const aim_wfn *w, double quad_tol, double tol_chi, double tol_sigma)
{
    const int32_t n = aim_wfn_natoms(w);
    aim_magnetic_atom_result at[N_MODES][8];
    aim_magnetic_response_report rep[N_MODES];
    double mat[N_MODES][64];
    memset(at, 0, sizeof(at));
    memset(rep, 0, sizeof(rep));
    memset(mat, 0, sizeof(mat));
    for (int mode = 0; mode < N_MODES; ++mode) {
        aim_ctx *ctx = context(mode, quad_tol);
        CHECK(ctx != NULL, "context");
        const int32_t rc = aim_eval_magnetic_response(ctx, w, at[mode], mat[mode], &rep[mode]);
        CHECK(rc == AIM_OK && rep[mode].n_atoms == n, "%s (%s): magnetic response status %d", name, MODE_NAME[mode], (int)rc);
        aim_ctx_destroy(ctx);
    }
    double chi = 0.0, sigma = 0.0;
    for (int32_t a = 0; a < n; ++a) {
        const aim_magnetic_atom_result *x = &at[0][a], *y = &at[1][a];
        const double c[] = {x->chi_iso_local_au, x->chi_iso_flux_au, x->chi_iso_total_au, x->chi_zz_local_au, x->chi_zz_flux_au,
                            x->chi_zz_total_au};
        const double d[] = {y->chi_iso_local_au, y->chi_iso_flux_au, y->chi_iso_total_au, y->chi_zz_local_au, y->chi_zz_flux_au,
                            y->chi_zz_total_au};
        chi = fmax(chi, max_diff(c, d, sizeof(c) / sizeof(c[0])));
        const double s[] = {x->nmr_sigma_iso_ppm, x->nmr_sigma_intra_basin_ppm, x->nmr_sigma_neighbor_flux_ppm};
        const double t[] = {y->nmr_sigma_iso_ppm, y->nmr_sigma_intra_basin_ppm, y->nmr_sigma_neighbor_flux_ppm};
        sigma = fmax(sigma, max_diff(s, t, sizeof(s) / sizeof(s[0])));
    }
    sigma = fmax(sigma, max_diff(mat[0], mat[1], (size_t)n * (size_t)n));
    const double mol[] = {rep[0].chi_iso_mol_au, rep[0].chi_iso_keith_local_sum_au, rep[0].chi_iso_flux_corr_sum_au,
                          rep[0].chi_zz_mol_au, rep[0].chi_zz_keith_local_sum_au, rep[0].chi_zz_flux_corr_sum_au};
    const double mol1[] = {rep[1].chi_iso_mol_au, rep[1].chi_iso_keith_local_sum_au, rep[1].chi_iso_flux_corr_sum_au,
                           rep[1].chi_zz_mol_au, rep[1].chi_zz_keith_local_sum_au, rep[1].chi_zz_flux_corr_sum_au};
    chi = fmax(chi, max_diff(mol, mol1, sizeof(mol) / sizeof(mol[0])));
    CHECK(chi <= tol_chi && sigma <= tol_sigma,
          "%s: the magnetic response differs between the modes: susceptibility %.3e (bound %.1e), shielding %.3e (bound %.1e)", name,
          chi, tol_chi, sigma, tol_sigma);
    printf("magnetic response of %s: %d atoms, largest differences: susceptibility %.1e, shielding %.1e (closure %.1e and %.1e)\n",
           name, (int)n, chi, sigma, rep[0].closure_error_chi, rep[1].closure_error_chi);
    return 0;
}

static int case_magnetic(void)
{
    for (int rotated = 0; rotated < 2; ++rotated) {
        double xyz[6];
        h2_geometry(rotated, xyz);
        aim_wfn *w = native(2, H2_Z, xyz);
        CHECK(w != NULL, "H2: native RHF");
        if (magnetic_pair(rotated ? "H2 in a general direction" : "H2 along z", w, 0.0, 1e-10, 1e-9)) return 1;
        aim_wfn_destroy(w);
    }
    aim_wfn *water = native(3, WATER_Z, WATER_XYZ);
    CHECK(water != NULL, "water: native RHF");
    if (magnetic_pair("water", water, 1e-3, 3e-7, 3e-3)) return 1;
    aim_wfn_destroy(water);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------- */

typedef struct {
    const char *name;
    int (*run)(void);
} parity_case;

int main(int argc, char **argv)
{
    static const parity_case cases[] = {{"df", case_df},           {"zero_ode", case_zero_ode}, {"scene", case_scene},
                                        {"atoms", case_atoms},     {"electric", case_electric}, {"magnetic", case_magnetic}};
    int ran = 0;
    for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); ++i) {
        int want = argc <= 1;
        for (int k = 1; k < argc; ++k)
            if (strcmp(argv[k], cases[i].name) == 0) want = 1;
        if (!want) continue;
        ++ran;
        if (cases[i].run()) return 1;
    }
    if (!ran) {
        fprintf(stderr, "FAIL: no case named");
        for (int k = 1; k < argc; ++k) fprintf(stderr, " %s", argv[k]);
        fputc('\n', stderr);
        return 1;
    }
    printf("test_sym_parity: ok\n");
    return 0;
}
