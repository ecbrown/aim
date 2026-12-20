/*
 * test_sym_4c_partner.c -- the partner basins of a four-component run (symmetry item G)
 *
 * A basin that is the image of another under the certified group has its representative's V_ne, V_ee and energies. The
 * four-component BIE used to give such a partner a density pass, a V_ne pass, a share of the compression budget and, in a
 * library call outside a run, a certificate of its own for the flow (the weaker test of rho and grad rho alone), for the
 * orbits and for the molecular reference. The fixture is four hydrogens on one orbit of D2, rotated off the axes, with a
 * Kramers-paired model state whose density, current and pair density have the whole of D2; D2 has no mirror, so the flow
 * keeps the full sphere of the representative and every partner's samples are the images of its samples.
 *
 *   1. one certificate. A library call certifies once, with the four-component test, for the flow, the orbits and the
 *      reference (before: one for the flow, with the weaker test, one for the orbits and one for each pass of the
 *      molecular reference); the state it installs is removed on return; a state installed by the caller (the run
 *      driver) is used and not replaced; the modes report and off evaluate none.
 *   2. what a partner skips and what it keeps. The density pass and V_ne run on the representative's points only (1/4 of
 *      the points the flow delivered), the compression and the two-electron pass are the representative's (1/4 of the
 *      cells of the calculation in C1), and the orbital-resolved overlap S_A(p,q), which rotates with the spinor
 *      representation (item H), is accumulated on every basin's own points, a partner taking the AOM-only pass of the
 *      worker. Every number of every basin equals the calculation in C1 (every basin computed on its own) within the
 *      closure tolerance of the flow, 8 x its population tolerance; the representative and the copies are the same to
 *      rounding, since the representative is integrated by the same procedure in both modes.
 *   3. the guards of the plan, with a group and points built by hand: a partner whose points are the images in order is
 *      verified; one whose points are permuted, imaged by another operation, differently weighted or fewer is a partner
 *      that is not verified (it keeps its representative's values and computes its own density pass); one whose
 *      population differs from the representative's by more than the flow's tolerance, which is a nucleus where the
 *      representative is not, whose nucleus the operation does not carry onto it, or whose charge differs, is refused
 *      and computed on its own, the rest of the orbit keeping its representative.
 *   4. ghost centres. The group of a four-component state is certified on all its centres; the flow sees the real ones.
 *      With a ghost centre first in the state the flow takes the restricted group of the state's certificate (not a
 *      second certificate of rho and grad rho alone: for a spin-polarized state whose current is not D2-symmetric the
 *      weaker test keeps all four operations and the state's certificate keeps none), and the BIE of the state with the
 *      ghost agrees with the one without.
 *   5. a project run (aim_h5_run_project_ext, the run driver) certifies once and records D2.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_4c_internal.h"
#include "aim_test_threads.h"
#ifdef AIM_HAVE_HDF5
#  include "aim_h5_internal.h"
#endif

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

/* ---- the fixture: four hydrogens on one orbit of D2, rotated off the axes -------------------------------------------- */

static void rot3(const double a[3], double R[9])
{
    const double ca = cos(a[0]), sa = sin(a[0]), cb = cos(a[1]), sb = sin(a[1]), cg = cos(a[2]), sg = sin(a[2]);
    /* Rz(a) Ry(b) Rx(g) */
    R[0] = ca * cb; R[1] = ca * sb * sg - sa * cg; R[2] = ca * sb * cg + sa * sg;
    R[3] = sa * cb; R[4] = sa * sb * sg + ca * cg; R[5] = sa * sb * cg - ca * sg;
    R[6] = -sb;     R[7] = cb * sg;                R[8] = cb * cg;
}

typedef struct h4_variant {
    int ghost_first;   /* a ghost centre (charge 0, no primitive) at the pivot, listed before the hydrogens */
    int polarized;     /* only the alpha spinors occupied: the spin density and the current point along the spinor's own axis */
    int pinned;        /* the model small component i eps sigma_z L (s primitives): not covariant under joint rotations */
} h4_variant;

typedef struct h4_fixture {
    int32_t n_centres;
    double xyz[15];
    double Z[5];
    int32_t first_h;   /* index of the first hydrogen among the centres */
} h4_fixture;

static void h4_geometry(h4_fixture *f, int ghost_first)
{
    /* a general point of D2 and its three images under the C2 axes x, y, z; the whole set rotated and displaced */
    const double p[3] = {1.10, 0.80, 0.45};
    const double img[4][3] = {{p[0], p[1], p[2]}, {-p[0], -p[1], p[2]}, {-p[0], p[1], -p[2]}, {p[0], -p[1], -p[2]}};
    const double ang[3] = {0.37, 0.61, 0.23};
    const double shift[3] = {0.30, -0.20, 0.50};
    double R[9];
    rot3(ang, R);
    memset(f, 0, sizeof(*f));
    f->first_h = ghost_first ? 1 : 0;
    for (int a = 0; a < 4; ++a) {
        for (int i = 0; i < 3; ++i) {
            f->xyz[3 * (a + f->first_h) + i] =
                shift[i] + R[3 * i + 0] * img[a][0] + R[3 * i + 1] * img[a][1] + R[3 * i + 2] * img[a][2];
        }
        f->Z[a + f->first_h] = 1.0;
    }
    f->n_centres = 4 + f->first_h;
    if (ghost_first) {
        /* the pivot of the group is the centroid of the centres: the ghost sits on the centroid of the hydrogens, where
         * every operation fixes it, and the centroid of all five is that same point */
        for (int i = 0; i < 3; ++i) {
            f->xyz[i] = 0.25 * (f->xyz[3 + i] + f->xyz[6 + i] + f->xyz[9 + i] + f->xyz[12 + i]);
        }
        f->Z[0] = 0.0;
    }
}

/* the WFX text of the state: one s primitive on each hydrogen for the large component; the two orbitals are the totally
 * symmetric combination and the one that is even under the C2 of the first axis and odd under the other two, so each is
 * one dimensional and the density has the whole of D2; both spins are occupied (Kramers pairs). The small component is the
 * restricted kinetically balanced one, i eps (sigma . r_A) phi_A on each centre A, written on the p primitives of the
 * centre: it rotates with the spin, so the state is covariant under the joint rotation of space and spin, which is what
 * makes the regional Gaunt and Breit terms of the images equal. Polarized: the alpha spinors only (the spin density along
 * the spinor's own axis, which the C2 axes of the rotated molecule do not preserve, while rho keeps D2). Pinned: the model
 * small component i eps sigma_z L on s primitives, whose spin frame is the laboratory's: rho, the current and the scalar
 * pair density have D2 and the Gaunt and Breit terms do not. */
static char *h4_wfx(const h4_fixture *f, const h4_variant *v)
{
    const double alpha = 0.9, eps = 0.05;
    const double nrm = pow(2.0 * alpha / 3.14159265358979323846, 0.75);
    const double c = 0.5 * nrm;
    const int np = 4, nc = f->n_centres, fh = f->first_h;
    const int ns = v->pinned ? 4 : 12; /* small primitives */
    const double comb[2][4] = {{1.0, 1.0, 1.0, 1.0}, {1.0, 1.0, -1.0, -1.0}};
    const int n_elec = v->polarized ? 2 : 4;
    size_t cap = 65536;
    char *t = (char *)malloc(cap);
    if (!t) return NULL;
    size_t n = 0;
#define PUT(...) do { n += (size_t)snprintf(t + n, cap - n, __VA_ARGS__); } while (0)
    PUT("<Title>\nD2 skew H4, four-component model (C) 2026 Eric C. Brown\n</Title>\n<Keywords>\nGTO\n</Keywords>\n");
    PUT("<Number of Nuclei>\n%d\n</Number of Nuclei>\n<Number of Primitives>\n%d\n</Number of Primitives>\n", nc, np);
    PUT("<Number of Occupied Molecular Orbitals>\n2\n</Number of Occupied Molecular Orbitals>\n");
    PUT("<Model>\n4C-DHF\n</Model>\n<Net Charge>\n0\n</Net Charge>\n<Number of Electrons>\n%d\n</Number of Electrons>\n", n_elec);
    PUT("<Nuclear Names>\n");
    for (int a = 0; a < nc; ++a) PUT(a < fh ? "Bq%d " : "H%d ", a + 1);
    PUT("\n</Nuclear Names>\n<Atomic Numbers>\n");
    for (int a = 0; a < nc; ++a) PUT("%d ", a < fh ? 0 : 1);
    PUT("\n</Atomic Numbers>\n<Nuclear Charges>\n");
    for (int a = 0; a < nc; ++a) PUT("%.1f ", f->Z[a]);
    PUT("\n</Nuclear Charges>\n<Nuclear Cartesian Coordinates>\n");
    for (int a = 0; a < nc; ++a) PUT("%.17g %.17g %.17g\n", f->xyz[3 * a], f->xyz[3 * a + 1], f->xyz[3 * a + 2]);
    PUT("</Nuclear Cartesian Coordinates>\n<Primitive Centers>\n");
    for (int a = 0; a < 4; ++a) PUT("%d ", a + 1 + fh);
    PUT("\n</Primitive Centers>\n<Primitive Types>\n1 1 1 1\n</Primitive Types>\n");
    PUT("<Primitive Exponents>\n%.17g %.17g %.17g %.17g\n</Primitive Exponents>\n", alpha, alpha, alpha, alpha);
    PUT("<Molecular Orbital Occupation Numbers>\n%s\n</Molecular Orbital Occupation Numbers>\n", v->polarized ? "1.0 1.0" : "2.0 2.0");
    PUT("<Molecular Orbital Energies>\n0 0\n</Molecular Orbital Energies>\n");
    PUT("<Molecular Orbital Spin Types>\n%s\n%s\n</Molecular Orbital Spin Types>\n",
        v->polarized ? "Alpha" : "Alpha and Beta", v->polarized ? "Alpha" : "Alpha and Beta");
    PUT("<Molecular Orbital Primitive Coefficients>\n");
    for (int m = 0; m < 2; ++m) {
        PUT("<MO Number>\n%d\n</MO Number>\n", m + 1);
        for (int a = 0; a < 4; ++a) PUT("%.17g ", comb[m][a] * c);
        PUT("\n");
    }
    PUT("</Molecular Orbital Primitive Coefficients>\n<PGA Extended WFX Version>\nPGA-WFX-2.0  test\n</PGA Extended WFX Version>\n");
    PUT("<Relativistic 4c and X2C Spinor Blocks>\n<Relativistic Hamiltonian>\n4C-DC\n</Relativistic Hamiltonian>\n");
    PUT("<Speed of Light au>\n%.17g\n</Speed of Light au>\n", AIM_C_AU);
    PUT("<Small Component Primitive Count>\n%d\n</Small Component Primitive Count>\n<Small Component Primitive Centers>\n", ns);
    for (int q = 0; q < ns; ++q) PUT("%d ", (v->pinned ? q : q / 3) + 1 + fh);
    PUT("\n</Small Component Primitive Centers>\n<Small Component Primitive Types>\n");
    for (int q = 0; q < ns; ++q) PUT("%d ", v->pinned ? 1 : 2 + q % 3); /* s; or px, py, pz (types 2, 3, 4) on each centre */
    PUT("\n</Small Component Primitive Types>\n<Small Component Primitive Exponents>\n");
    for (int q = 0; q < ns; ++q) PUT("%.17g ", alpha);
    PUT("\n</Small Component Primitive Exponents>\n");
    PUT("<Kramers Spinor Count>\n4\n</Kramers Spinor Count>\n<Kramers Pair Spinor Count>\n2\n</Kramers Pair Spinor Count>\n");
    PUT("<Quaternion Kramers Spinor Basis>\n");
    for (int m = 0; m < 2; ++m) {
        for (int half = 0; half < 2; ++half) { /* the spinor and its Kramers partner (alpha, beta) -> (-beta*, alpha*) */
            const double occ = (v->polarized && half == 1) ? 0.0 : 1.0;
            PUT("<Spinor Number>\n%d\n</Spinor Number>\n %d %d -0.5 %.1f 1\n", 2 * m + half + 1, m + 1, half == 0 ? 1 : -1, occ);
            PUT("<Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
            for (int a = 0; a < 4; ++a) {
                const double x = comb[m][a] * c;
                if (half == 0) PUT("%.17g 0 0 0\n", x); else PUT("0 0 %.17g 0\n", x);
            }
            PUT("</Large Spinor AlphaRe AlphaIm BetaRe BetaIm>\n<Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
            for (int q = 0; q < ns; ++q) {
                const int a = v->pinned ? q : q / 3;      /* the centre of the small primitive */
                const int k = v->pinned ? -1 : q % 3;      /* px, py, pz */
                const double x = eps * comb[m][a] * c;
                if (v->pinned) {
                    if (half == 0) PUT("0 %.17g 0 0\n", x); else PUT("0 0 0 %.17g\n", -x);
                } else if (half == 0) { /* S = i eps (sigma.r) phi chi_alpha = i eps (z, x + i y) phi */
                    if (k == 0) PUT("0 0 0 %.17g\n", x);          /* px: beta, i eps */
                    else if (k == 1) PUT("0 0 %.17g 0\n", -x);    /* py: beta, i.i eps = -eps */
                    else PUT("0 %.17g 0 0\n", x);                 /* pz: alpha, i eps */
                } else {                /* its Kramers partner (-S_beta*, S_alpha*) = i eps (x - i y, -z) phi */
                    if (k == 0) PUT("0 %.17g 0 0\n", x);          /* px: alpha, i eps */
                    else if (k == 1) PUT("%.17g 0 0 0\n", x);     /* py: alpha, eps */
                    else PUT("0 0 0 %.17g\n", -x);                /* pz: beta, -i eps */
                }
            }
            PUT("</Small Spinor AlphaRe AlphaIm BetaRe BetaIm>\n");
        }
    }
    PUT("</Quaternion Kramers Spinor Basis>\n<Kramers State Specific Spinor 1-RDMs>\n<KRDM Block>\n1 CI_UNRELAXED 4\n<Real Part>\n");
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            const double dg = (v->polarized && (i == 1 || i == 3)) ? 0.0 : 1.0;
            PUT("%.1f ", i == j ? dg : 0.0);
        }
    }
    PUT("\n</Real Part>\n<Imag Part>\n");
    for (int i = 0; i < 16; ++i) PUT("0 ");
    PUT("\n</Imag Part>\n</KRDM Block>\n</Kramers State Specific Spinor 1-RDMs>\n</Relativistic 4c and X2C Spinor Blocks>\n<End of WFX File>\n");
#undef PUT
    return t;
}

static char g_wfx_path[1024];

static aim_wfx_4c_density *h4_load(const char *tag, const h4_variant *v)
{
    h4_fixture f;
    h4_geometry(&f, v->ghost_first);
    char *text = h4_wfx(&f, v);
    if (!text) return NULL;
    snprintf(g_wfx_path, sizeof(g_wfx_path), "%s/test_sym_4c_partner_%s.wfx", AIM_BINARY_DIR, tag);
    FILE *fp = fopen(g_wfx_path, "wb");
    if (!fp) { free(text); return NULL; }
    fputs(text, fp);
    fclose(fp);
    free(text);
    int32_t st = AIM_OK;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(g_wfx_path, 1, "CI_UNRELAXED", &st);
    if (!d) fprintf(stderr, "load %s failed: %d\n", tag, (int)st);
    return d;
}

/* ---- one library call of the four-component BIE ------------------------------------------------------------------------ */

typedef struct run_out {
    aim_4c_atom_bie atoms[70];
    aim_4c_bie_report rep;
    aim_4c_bie_work wk;
    double delta[70 * 70];
    aim_basin_error errs[70];
    int32_t rc;
    int64_t certificates;
    int state_left;      /* a state is installed on the context after the call */
} run_out;

enum { RUN_SYM = 0, RUN_C1 = 1, RUN_REPORT = 2, RUN_PREINSTALLED = 3 };

/* a fresh context per call; pop_tol > 0 sets the flow's population tolerance (>= 1e-4 takes the compressed two-electron
 * pass, below it every point of a representative carries its own two-electron terms) */
static int run_bie(const aim_wfx_4c_density *d, int mode, double pop_tol, run_out *o)
{
    memset(o, 0, sizeof(*o));
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    if (mode == RUN_REPORT) CHECK(aim_ctx_set_param_str(ctx, "sym.mode", "report", NULL, 0) == AIM_OK, "sym.mode report");
    if (mode == RUN_PREINSTALLED) {
        aim_sym_state *st = NULL;
        CHECK(aim_sym_state_build_4c(ctx, d, &st) == AIM_OK && st, "state of the caller");
        aim_sym_state_install(ctx, st);
    }
    aim_basin_flow_options fo;
    memset(&fo, 0, sizeof(fo));
    fo.density_cutoff = 1e-12;
    fo.population_tolerance = pop_tol;
    fo.max_angular_patches = 256;
    fo.max_radial_panels = 128;
    const uint32_t flags = AIM_4C_BIE_COULOMB | AIM_4C_BIE_GAUNT | AIM_4C_BIE_BREIT | AIM_4C_BIE_AOM;
    aim_4c_bie_options opt = {flags, 0, mode == RUN_C1 ? AIM_SYM_C1 : AIM_SYM_MAXIMAL, NULL, NULL, pop_tol > 0.0 ? &fo : NULL};
    o->rc = aim_wfx_4c_bie_basin_errors_work(ctx, d, &opt, 66, o->atoms, o->delta, &o->rep, o->errs, &o->wk);
    o->certificates = aim_sym_certificate_count(ctx);
    o->state_left = aim_sym_state_installed(ctx) != NULL;
    aim_ctx_destroy(ctx);
    return 0;
}

/* |a - b| against 8 x pop_tol x max(1, |b|): the tolerance at which the run itself accepts its closure of V and T */
static int within(double a, double b, double pop_tol)
{
    return isfinite(a) && isfinite(b) && fabs(a - b) <= 8.0 * pop_tol * fmax(1.0, fabs(b));
}

/* the rows of the result are the centres of the state, a ghost centre's row empty, then the non-nuclear attractors; a
 * and b may differ by the rows before the first hydrogen (a_off, b_off) and so by the side of the delta matrix */
static const char *compare_rows(const run_out *a, int32_t a_off, int32_t a_dim, const run_out *b, int32_t b_off,
                                int32_t b_dim, int32_t n, double pop_tol)
{
    for (int32_t k = 0; k < n; ++k) {
        const aim_4c_atom_bie *x = &a->atoms[a_off + k], *y = &b->atoms[b_off + k];
#define F(name) if (!within(x->name, y->name, pop_tol)) return #name
        F(N); F(T_dirac); F(V_ne_self); F(V_ne_other); F(V_ne_total); F(V_ee_coulomb_hartree); F(V_ee_coulomb_xc);
        F(V_ee_coulomb_total); F(V_ee_gaunt_hartree); F(V_ee_gaunt_xc); F(V_ee_breit_retard_hartree); F(V_ee_breit_retard_xc);
        F(E_coulomb); F(E_dcg); F(E_dcb); F(lambda_loc);
#undef F
        for (int c = 0; c < 3; ++c) if (!within(x->dipole[c], y->dipole[c], pop_tol)) return "dipole";
    }
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            if (!within(a->delta[(size_t)(a_off + i) * (size_t)a_dim + (size_t)(a_off + j)],
                        b->delta[(size_t)(b_off + i) * (size_t)b_dim + (size_t)(b_off + j)], pop_tol)) {
                return "delta_ab";
            }
        }
    }
    return NULL;
}

static const char *compare_runs(const run_out *a, const run_out *b, double pop_tol)
{
    if (a->wk.n_basins != b->wk.n_basins) return "basin count";
    return compare_rows(a, 0, a->wk.n_basins, b, 0, b->wk.n_basins, a->wk.n_basins, pop_tol);
}

/* how far the basins of one orbit (rows first..first+3) are from each other in a calculation in which each is computed on its
 * own, relative to the largest value of the term over the orbit: the noise of the integration if the state is covariant, a
 * difference of the state if it is not */
static double orbit_spread(const run_out *o, int32_t first, const char **which)
{
    double worst = 0.0;
    *which = "";
#define T(name) do { double lo = o->atoms[first].name, hi = lo, sc = fabs(lo); \
        for (int k = 1; k < 4; ++k) { const double v = o->atoms[first + k].name; if (v < lo) lo = v; if (v > hi) hi = v; \
            if (fabs(v) > sc) sc = fabs(v); } \
        if (sc > 0.0 && (hi - lo) / sc > worst) { worst = (hi - lo) / sc; *which = #name; } } while (0)
    T(N); T(T_dirac); T(V_ne_total); T(V_ee_coulomb_hartree); T(V_ee_coulomb_xc); T(V_ee_gaunt_xc); T(V_ee_breit_retard_xc);
    T(E_coulomb); T(E_dcg); T(E_dcb); T(lambda_loc);
#undef T
    return worst;
}

/* the partners carry the representative's values: the regional energies, the potentials, the flow's projection */
static const char *partners_equal_representative(const run_out *a, int32_t rep)
{
    for (int32_t k = 0; k < a->wk.n_basins; ++k) {
        if (k == rep) continue;
        const aim_4c_atom_bie *x = &a->atoms[k], *r = &a->atoms[rep];
#define F(name) if (!(fabs(x->name - r->name) <= 1e-9 * fmax(1.0, fabs(r->name)))) return #name
        F(N); F(T_dirac); F(V_ne_self); F(V_ne_other); F(V_ne_total); F(V_ee_coulomb_hartree); F(V_ee_coulomb_xc);
        F(V_ee_gaunt_total); F(V_ee_breit_retard_total); F(E_coulomb); F(E_dcg); F(E_dcb);
#undef F
    }
    return NULL;
}

static void show(const char *tag, const run_out *o)
{
    const aim_4c_bie_work *w = &o->wk;
    printf("%-10s rc %d basins %d reps %d partners %d (verified %d refused %d) | points: flow %lld density %lld aom-only %lld "
           "aom %lld 2e %lld masked %lld cells %lld | certificates %lld installed %d compression %d\n",
           tag, (int)o->rc, (int)w->n_basins, (int)w->n_representatives, (int)w->n_partners, (int)w->n_partners_verified,
           (int)w->n_partners_refused, (long long)w->n_points_flow, (long long)w->n_points_density,
           (long long)w->n_points_aom_only, (long long)w->n_points_aom, (long long)w->n_points_2e,
           (long long)w->n_points_masked, (long long)w->n_cells_compressed, (long long)o->certificates,
           (int)w->installed_state, (int)w->used_compression);
}

static void show_basins(const char *tag, const run_out *o)
{
    for (int32_t k = 0; k < o->wk.n_basins; ++k) {
        const aim_4c_atom_bie *a = &o->atoms[k];
        printf("  %-10s basin %d (atom %d): N %.9f  V_ne self %.9f other %.9f  V_ee(DC) %.9f  E_DC %.9f  lambda %.9f\n", tag,
               (int)k, (int)a->atom_index, a->N, a->V_ne_self, a->V_ne_other, a->V_ee_coulomb_total, a->E_coulomb,
               a->lambda_loc);
    }
}

/* ---- the plan, with a group and samples built by hand ------------------------------------------------------------------ */

#define NPT 48

typedef struct hand_plan {
    aim_basin_flow_result basins[4];
    size_t counts[4];
    double xyz[4][3 * NPT];
    double wts[4][NPT];
    int32_t op_of[4];
} hand_plan;

static int hand_build(const aim_wfx_4c_density *d, const aim_sym_group *grp, hand_plan *h)
{
    memset(h, 0, sizeof(*h));
    unsigned long long s = 88172645463325252ull;
    const double *c0 = &d->atom_xyz[0];
    for (int k = 0; k < NPT; ++k) {
        for (int i = 0; i < 3; ++i) {
            s ^= s << 13; s ^= s >> 7; s ^= s << 17;
            h->xyz[0][3 * k + i] = c0[i] + 3.0 * ((double)(s % 2000001ull) / 1000000.0 - 1.0);
        }
        s ^= s << 13; s ^= s >> 7; s ^= s << 17;
        h->wts[0][k] = 0.01 + (double)(s % 1000ull) * 1e-4;
    }
    for (int b = 0; b < 4; ++b) {
        h->basins[b].atom_index = b;
        h->basins[b].N = 1.0;
        h->basins[b].converged = 1;
        memcpy(h->basins[b].attractor_xyz, &d->atom_xyz[3 * b], 3 * sizeof(double));
        h->counts[b] = NPT;
        h->op_of[b] = -1;
        for (int g = 0; g < grp->n_ops; ++g) if (grp->ops[g].atom_perm && grp->ops[g].atom_perm[0] == b) h->op_of[b] = g;
        if (h->op_of[b] < 0) return 0;
        for (int k = 0; k < NPT; ++k) {
            aim_sym_apply_point(&grp->ops[h->op_of[b]], grp->com, &h->xyz[0][3 * k], &h->xyz[b][3 * k]);
            h->wts[b][k] = h->wts[0][k];
        }
    }
    return 1;
}

static int hand_plan_run(const aim_wfx_4c_density *d, const aim_sym_group *grp, hand_plan *h, aim_4c_partner_plan *p)
{
    const double *xyz[4] = {h->xyz[0], h->xyz[1], h->xyz[2], h->xyz[3]};
    const double *wts[4] = {h->wts[0], h->wts[1], h->wts[2], h->wts[3]};
    return aim_4c_partner_plan_build(d, grp, 4, h->basins, 1e-4, h->counts, xyz, wts, p) == AIM_OK;
}

static int test_plan_guards(const aim_wfx_4c_density *d)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL, "context");
    aim_sym_state *st = NULL;
    CHECK(aim_sym_state_build_4c(ctx, d, &st) == AIM_OK && st, "state");
    aim_sym_state_install(ctx, st);
    aim_sym_group grp;
    CHECK(aim_sym_get_4c(ctx, d, &grp) == AIM_OK && grp.n_ops == 4, "D2: %d operations", (int)grp.n_ops);
    static hand_plan h;
    aim_4c_partner_plan p;
    CHECK(hand_build(d, &grp, &h), "samples of the images");

    /* the images in order: three verified partners of basin 0, each by the operation that carries atom 0 onto its own */
    CHECK(hand_plan_run(d, &grp, &h, &p), "plan");
    CHECK(p.n_partners == 3 && p.n_verified == 3 && p.n_refused == 0, "plan: %d partners, %d verified, %d refused",
          (int)p.n_partners, (int)p.n_verified, (int)p.n_refused);
    for (int b = 0; b < 4; ++b) {
        CHECK(p.rep[b] == 0 && (b == 0 || (p.verified[b] && p.op[b] == h.op_of[b])), "basin %d: rep %d op %d (expected %d)",
              b, (int)p.rep[b], (int)p.op[b], (int)h.op_of[b]);
    }
    aim_4c_partner_plan_free(&p);

    /* a partner whose points are not the images in order is a partner and not verified: two points exchanged, the images
     * by another operation, one weight changed in the sixth digit, one point fewer; the others stay verified */
    {
        hand_plan g = h;
        double tmp[3];
        memcpy(tmp, &g.xyz[1][3 * 3], sizeof(tmp));
        memcpy(&g.xyz[1][3 * 3], &g.xyz[1][3 * 4], sizeof(tmp));
        memcpy(&g.xyz[1][3 * 4], tmp, sizeof(tmp));
        memcpy(g.xyz[2], h.xyz[3], sizeof(g.xyz[2]));             /* basin 2's points are those of basin 3 */
        g.wts[3][7] *= 1.0 + 1e-6;                                  /* basin 3's weight */
        CHECK(hand_plan_run(d, &grp, &g, &p), "plan (disordered)");
        CHECK(p.n_partners == 3 && p.n_verified == 0 && p.rep[1] == 0 && p.rep[2] == 0 && p.rep[3] == 0,
              "disordered: %d partners, %d verified", (int)p.n_partners, (int)p.n_verified);
        aim_4c_partner_plan_free(&p);
        g = h;
        g.counts[2] = NPT - 1;
        CHECK(hand_plan_run(d, &grp, &g, &p), "plan (fewer points)");
        CHECK(p.n_partners == 3 && p.n_verified == 2 && !p.verified[2] && p.rep[2] == 0, "fewer points: %d verified",
              (int)p.n_verified);
        aim_4c_partner_plan_free(&p);
    }

    /* the guards: a population that differs by more than max(1e-3, 4 pop_tol); a nucleus where the representative has
     * none; a nucleus that the operation does not carry onto it; a charge that differs. A refused basin is its own
     * representative and the rest of its orbit keeps basin 0. */
    {
        hand_plan g = h;
        g.basins[2].N += 0.01;
        CHECK(hand_plan_run(d, &grp, &g, &p), "plan (population)");
        CHECK(p.n_refused == 1 && p.rep[2] == 2 && p.op[2] == 0 && p.n_partners == 2 && p.rep[1] == 0 && p.rep[3] == 0 &&
                  p.verified[1] && p.verified[3] && !p.verified[2],
              "population guard: refused %d, partners %d", (int)p.n_refused, (int)p.n_partners);
        aim_4c_partner_plan_free(&p);
        g = h;
        g.basins[2].N += 5e-4; /* inside the tolerance: still a partner */
        CHECK(hand_plan_run(d, &grp, &g, &p) && p.n_refused == 0 && p.n_partners == 3, "population inside the tolerance");
        aim_4c_partner_plan_free(&p);
        g = h;
        g.basins[3].atom_index = -1;
        CHECK(hand_plan_run(d, &grp, &g, &p), "plan (non-nuclear)");
        CHECK(p.n_refused == 1 && p.rep[3] == 3 && p.n_partners == 2, "nucleus against attractor: refused %d", (int)p.n_refused);
        aim_4c_partner_plan_free(&p);
        g = h;
        g.basins[1].atom_index = 2;
        g.basins[2].atom_index = 1;
        CHECK(hand_plan_run(d, &grp, &g, &p), "plan (nucleus not carried)");
        CHECK(p.n_refused == 2 && p.rep[1] == 1 && p.rep[2] == 2 && p.n_partners == 1 && p.rep[3] == 0,
              "operation does not carry the nucleus: refused %d", (int)p.n_refused);
        aim_4c_partner_plan_free(&p);
        aim_wfx_4c_density *dm = (aim_wfx_4c_density *)d;
        const double z1 = dm->atomic_Z[1];
        dm->atomic_Z[1] = 2.0;
        CHECK(hand_plan_run(d, &grp, &h, &p), "plan (charge)");
        CHECK(p.n_refused == 1 && p.rep[1] == 1 && p.n_partners == 2, "charge guard: refused %d", (int)p.n_refused);
        aim_4c_partner_plan_free(&p);
        dm->atomic_Z[1] = z1;
    }

    /* no group: no partner; every basin is its own representative */
    {
        const double *xyz[4] = {h.xyz[0], h.xyz[1], h.xyz[2], h.xyz[3]};
        const double *wts[4] = {h.wts[0], h.wts[1], h.wts[2], h.wts[3]};
        CHECK(aim_4c_partner_plan_build(d, NULL, 4, h.basins, 1e-4, h.counts, xyz, wts, &p) == AIM_OK &&
                  p.n_partners == 0 && p.rep[3] == 3 && p.op[3] == 0, "no group");
        aim_4c_partner_plan_free(&p);
    }
    aim_sym_group_free(&grp);
    aim_ctx_destroy(ctx);
    return 0;
}

/* ---- ghost centres: the flow takes the restricted group of the state's certificate ------------------------------------- */

static int test_ghost(void)
{
    const h4_variant sym_ghost = {1, 0, 0}, pol_ghost = {1, 1, 0}, pol_plain = {0, 1, 0};
    aim_wfx_4c_density *d = h4_load("h4g", &sym_ghost);
    CHECK(d != NULL && d->n_atoms == 5 && d->real_n_atoms == 4 && d->real_atom_map && d->real_atom_map[0] == 1,
          "ghost fixture: %d centres, %d real", d ? (int)d->n_atoms : -1, d ? (int)d->real_n_atoms : -1);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL, "context");
    aim_density_source src;
    CHECK(aim_wfx_4c_density_as_source(d, &src) == AIM_OK && src.n_centers == 4, "source of the real centres");
    aim_sym_state *st = NULL;
    CHECK(aim_sym_state_build_4c(ctx, d, &st) == AIM_OK && st && st->n_used == 4, "state of the ghost fixture");
    aim_sym_state_install(ctx, st);
    CHECK(aim_sym_certificate_count(ctx) == 1, "one certificate: %lld", (long long)aim_sym_certificate_count(ctx));
    aim_sym_group g;
    CHECK(aim_sym_get_source(ctx, &src, &g) == AIM_OK, "group for the flow");
    CHECK(g.n_ops == 4 && g.n_atoms == 4, "restricted group: %d operations on %d centres", (int)g.n_ops, (int)g.n_atoms);
    for (int op = 0; op < g.n_ops; ++op) {
        for (int a = 0; a < 4; ++a) {
            double img[3];
            aim_sym_apply_point(&g.ops[op], g.com, &src.center_xyz[3 * a], img);
            const int32_t t = g.ops[op].atom_perm[a];
            CHECK(t >= 0 && t < 4, "operation %d: centre %d goes to %d", op, a, (int)t);
            const double dd = fabs(img[0] - src.center_xyz[3 * t]) + fabs(img[1] - src.center_xyz[3 * t + 1]) +
                              fabs(img[2] - src.center_xyz[3 * t + 2]);
            CHECK(dd < 1e-9, "operation %d takes real centre %d onto %d within %.1e", op, a, (int)t, dd);
        }
    }
    CHECK(aim_sym_certificate_count(ctx) == 1, "asking for the group does not certify again");
    aim_sym_group_free(&g);
    aim_ctx_destroy(ctx);
    aim_wfx_4c_density_destroy(d);

    /* the weaker test and the state's: a spin-polarized state whose rho has D2 and whose current does not */
    d = h4_load("h4gp", &pol_ghost);
    CHECK(d != NULL, "polarized fixture");
    ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL && aim_wfx_4c_density_as_source(d, &src) == AIM_OK, "context and source");
    aim_sym_group weak;
    CHECK(aim_sym_detect_source(ctx, &src, &weak) == AIM_OK, "rho and grad rho test");
    st = NULL;
    CHECK(aim_sym_state_build_4c(ctx, d, &st) == AIM_OK && st, "state");
    const int32_t n_state = st->n_used;
    aim_sym_state_install(ctx, st);
    CHECK(aim_sym_get_source(ctx, &src, &g) == AIM_OK, "group for the flow");
    CHECK(weak.n_ops == 4 && n_state == 1 && g.n_ops == n_state && g.n_atoms == 4,
          "the test of rho and grad rho keeps %d operations, the state's certificate %d, the flow takes %d on %d centres",
          (int)weak.n_ops, (int)n_state, (int)g.n_ops, (int)g.n_atoms);
    aim_sym_group_free(&weak);
    aim_sym_group_free(&g);
    aim_ctx_destroy(ctx);
    aim_wfx_4c_density_destroy(d);

    /* and without a ghost the flow takes the state's group as well */
    d = h4_load("h4p", &pol_plain);
    CHECK(d != NULL, "polarized fixture without a ghost");
    ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL && aim_wfx_4c_density_as_source(d, &src) == AIM_OK, "context and source");
    st = NULL;
    CHECK(aim_sym_state_build_4c(ctx, d, &st) == AIM_OK && st, "state");
    aim_sym_state_install(ctx, st);
    CHECK(aim_sym_get_source(ctx, &src, &g) == AIM_OK && g.n_ops == 1 && g.n_atoms == 4, "state's group for the flow: %d",
          (int)g.n_ops);
    aim_sym_group_free(&g);
    aim_ctx_destroy(ctx);
    aim_wfx_4c_density_destroy(d);
    return 0;
}

int main(void)
{
    const h4_variant plain = {0, 0, 0};
    aim_wfx_4c_density *d = h4_load("h4", &plain);
    CHECK(d != NULL && d->n_atoms == 4 && d->n_active_spinors == 4, "fixture");

    static run_out sym, c1, rep_mode, pre;

    /* (1)+(2), every point carries its two-electron terms: the unified pass (flow tolerance 5e-5) */
    const double tol0 = 5e-5;
    CHECK(run_bie(d, RUN_SYM, 0.0, &sym) == 0 && run_bie(d, RUN_C1, 0.0, &c1) == 0, "runs");
    show("sym", &sym);
    show("C1", &c1);
    CHECK(sym.rc == AIM_OK && c1.rc == AIM_OK, "rc %d, %d", (int)sym.rc, (int)c1.rc);
    CHECK(sym.wk.n_basins == 4 && c1.wk.n_basins == 4, "four basins");
    CHECK(sym.wk.n_partners == 3 && sym.wk.n_partners_verified == 3 && sym.wk.n_partners_refused == 0 &&
              sym.wk.n_representatives == 1,
          "plan of the run: %d partners, %d verified", (int)sym.wk.n_partners, (int)sym.wk.n_partners_verified);
    CHECK(c1.wk.n_partners == 0 && c1.wk.n_representatives == 4, "C1 has no partner");
    /* the work: the density pass, V_ne and the two-electron terms on the representative's points (1/4 of the flow's), the
     * AOM on every basin's */
    CHECK(sym.wk.n_points_density * 4 == sym.wk.n_points_flow && sym.wk.n_points_2e == sym.wk.n_points_density,
          "density pass %lld of %lld flow points, 2e %lld", (long long)sym.wk.n_points_density,
          (long long)sym.wk.n_points_flow, (long long)sym.wk.n_points_2e);
    CHECK(sym.wk.n_points_aom_only == 3 * sym.wk.n_points_density && sym.wk.n_points_aom == sym.wk.n_points_flow,
          "AOM-only pass of the partners %lld, AOM points %lld", (long long)sym.wk.n_points_aom_only,
          (long long)sym.wk.n_points_aom);
    CHECK(c1.wk.n_points_density == c1.wk.n_points_flow && c1.wk.n_points_aom_only == 0 &&
              c1.wk.n_points_2e == c1.wk.n_points_flow && c1.wk.n_points_aom == c1.wk.n_points_flow,
          "C1 evaluates every point");
    CHECK(4 * sym.wk.n_points_density <= (int64_t)(1.05 * (double)c1.wk.n_points_density),
          "work shrinks by the order of the orbit: %lld against %lld", (long long)sym.wk.n_points_density,
          (long long)c1.wk.n_points_density);
    /* the state is covariant under the joint rotation of space and spin: the four basins agree with each other in C1, term
     * by term at its own scale (the Gaunt and Breit terms included), and the sentinel of the copy refuses nothing */
    const char *spread_term = "";
    const double spread0 = orbit_spread(&c1, 0, &spread_term);
    printf("C1: the four basins of the orbit differ by at most %.2e of the term (%s)\n", spread0, spread_term);
    CHECK(spread0 <= 1e-4, "the basins of an orbit differ in C1 by %.3e of %s", spread0, spread_term);
    const char *bad = compare_runs(&sym, &c1, tol0);
    CHECK(bad == NULL, "symmetric against C1: %s", bad ? bad : "");
    bad = partners_equal_representative(&sym, 0);
    CHECK(bad == NULL, "a partner does not carry its representative's %s", bad ? bad : "");
    /* the representative is integrated by the same procedure in both modes */
    {
        const aim_4c_atom_bie *x = &sym.atoms[0], *y = &c1.atoms[0];
        CHECK(fabs(x->V_ne_total - y->V_ne_total) <= 1e-9 && fabs(x->V_ee_coulomb_total - y->V_ee_coulomb_total) <= 1e-9 &&
                  fabs(x->E_dcb - y->E_dcb) <= 1e-9 && fabs(x->lambda_loc - y->lambda_loc) <= 1e-9,
              "representative %.12f vs %.12f", x->V_ee_coulomb_total, y->V_ee_coulomb_total);
    }
    /* one certificate, the state removed on return */
    CHECK(sym.certificates == 1 && sym.wk.installed_state == 1 && !sym.state_left,
          "library call: %lld certificates, installed %d, left %d", (long long)sym.certificates, (int)sym.wk.installed_state,
          (int)sym.state_left);
    CHECK(c1.certificates == 0 && c1.wk.installed_state == 0, "C1 certifies nothing: %lld", (long long)c1.certificates);

    /* the mode report certifies nothing in a library call and computes in C1; a state the caller installed is used */
    CHECK(run_bie(d, RUN_REPORT, 0.0, &rep_mode) == 0, "run (report)");
    show("report", &rep_mode);
    CHECK(rep_mode.wk.n_partners == 0 && rep_mode.certificates == 0, "report mode: C1 and no certificate");
    CHECK(run_bie(d, RUN_PREINSTALLED, 0.0, &pre) == 0, "run (state of the caller)");
    show("preinst.", &pre);
    CHECK(pre.certificates == 1 && pre.wk.installed_state == 0 && pre.state_left && pre.wk.n_partners_verified == 3,
          "a state of the caller is used, not replaced: %lld certificates, installed %d, left %d", (long long)pre.certificates,
          (int)pre.wk.installed_state, (int)pre.state_left);

    /* (2) again with the compressed two-electron pass (flow tolerance >= 1e-4): the representative has the cells that it
     * has in the calculation in C1 (a quarter of the budget), the partners none */
    const double tol1 = 2e-4;
    CHECK(run_bie(d, RUN_SYM, tol1, &sym) == 0 && run_bie(d, RUN_C1, tol1, &c1) == 0, "runs (compressed)");
    show("sym (cmp)", &sym);
    show("C1 (cmp)", &c1);
    CHECK(sym.rc == AIM_OK && c1.rc == AIM_OK && sym.wk.used_compression && c1.wk.used_compression, "compressed runs");
    CHECK(sym.wk.n_partners_verified == 3 && sym.wk.n_points_density * 4 == sym.wk.n_points_flow &&
              sym.wk.n_points_aom_only == 3 * sym.wk.n_points_density && sym.wk.n_points_aom == sym.wk.n_points_flow,
          "compressed: density %lld of %lld, AOM-only %lld", (long long)sym.wk.n_points_density,
          (long long)sym.wk.n_points_flow, (long long)sym.wk.n_points_aom_only);
    CHECK(c1.wk.n_points_density == c1.wk.n_points_flow, "C1 density pass on every point");
    CHECK(4 * sym.wk.n_cells_compressed <= (int64_t)(1.05 * (double)c1.wk.n_cells_compressed) &&
              4 * sym.wk.n_points_2e <= (int64_t)(1.05 * (double)c1.wk.n_points_2e) && sym.wk.n_points_2e > 0,
          "compressed cells %lld against %lld, two-electron points %lld against %lld", (long long)sym.wk.n_cells_compressed,
          (long long)c1.wk.n_cells_compressed, (long long)sym.wk.n_points_2e, (long long)c1.wk.n_points_2e);
    bad = compare_runs(&sym, &c1, tol1);
    CHECK(bad == NULL, "symmetric against C1 (compressed): %s", bad ? bad : "");
    bad = partners_equal_representative(&sym, 0);
    CHECK(bad == NULL, "a partner does not carry its representative's %s (compressed)", bad ? bad : "");

    /* (2b) a state that the certificate accepts and that is not covariant under the joint rotation of space and spin: the
     * model small component i eps sigma_z L has the spin frame of the laboratory. Its rho, current and scalar pair density have
     * D2 (the certificate keeps the group), its Gaunt and Breit terms do not: the basins of the orbit differ in C1 and the
     * sentinel of the copy refuses the operations, so that every basin is computed on its own and equals the C1 basin. */
    {
        const h4_variant pinned = {0, 0, 1};
        aim_wfx_4c_density *dpin = h4_load("h4pin", &pinned);
        static run_out ps, pc;
        CHECK(dpin != NULL && run_bie(dpin, RUN_SYM, 0.0, &ps) == 0 && run_bie(dpin, RUN_C1, 0.0, &pc) == 0, "runs (pinned)");
        show("pinned sym", &ps);
        show("pinned C1", &pc);
        const double spread_pin = orbit_spread(&pc, 0, &spread_term);
        printf("pinned C1: the four basins of the orbit differ by %.2e of the term (%s)\n", spread_pin, spread_term);
        CHECK(spread_pin > 1e-3, "the model is meant to break the covariance: spread %.3e", spread_pin);
        CHECK(ps.rc == AIM_OK && ps.wk.n_partners == 0 && ps.wk.n_partners_refused == 3 && ps.wk.n_partners_verified == 0,
              "pinned: %d partners, %d refused, %d verified", (int)ps.wk.n_partners, (int)ps.wk.n_partners_refused,
              (int)ps.wk.n_partners_verified);
        CHECK(ps.wk.n_points_density == ps.wk.n_points_flow && ps.wk.n_points_aom_only == 0,
              "refused partners compute their own density pass: %lld of %lld", (long long)ps.wk.n_points_density,
              (long long)ps.wk.n_points_flow);
        /* each basin of the symmetric run has its own sentinel-checked value: the Gaunt and Breit terms differ among the
         * four as in C1, and equal the C1 basin to the population tolerance */
        bad = compare_runs(&ps, &pc, tol0);
        CHECK(bad == NULL, "pinned, symmetric against C1: %s", bad ? bad : "");
        const double spread_ps = orbit_spread(&ps, 0, &spread_term);
        CHECK(spread_ps > 1e-3, "the refused partners are not copies of one another: spread %.3e", spread_ps);
        /* the same refusal under the compressed two-electron pass: every basin has its own cells, and the values are those of
         * the calculation without compression to the accuracy of the flow */
        {
            static run_out psc;
            const double tc = 2e-4;
            CHECK(run_bie(dpin, RUN_SYM, tc, &psc) == 0, "run (pinned, compressed)");
            show("pinned cmp", &psc);
            CHECK(psc.rc == AIM_OK && psc.wk.used_compression && psc.wk.n_partners_refused == 3 &&
                      psc.wk.n_points_density == psc.wk.n_points_flow && psc.wk.n_cells_compressed >= 196608 / 2,
                  "pinned, compressed: %d refused, density %lld of %lld, %lld cells", (int)psc.wk.n_partners_refused,
                  (long long)psc.wk.n_points_density, (long long)psc.wk.n_points_flow, (long long)psc.wk.n_cells_compressed);
            bad = compare_runs(&psc, &pc, tc);
            CHECK(bad == NULL, "pinned, compressed against C1: %s", bad ? bad : "");
        }
        aim_wfx_4c_density_destroy(dpin);
    }

    /* (3) the guards of the plan */
    if (test_plan_guards(d) != 0) return 1;
    aim_wfx_4c_density_destroy(d);

    /* (4) ghost centres: the group of the flow, and the BIE with the ghost agrees with the BIE without */
    if (test_ghost() != 0) return 1;
    {
        const h4_variant ghost = {1, 0, 0}, pl = {0, 0, 0};
        aim_wfx_4c_density *dg = h4_load("h4g2", &ghost);
        aim_wfx_4c_density *dp = h4_load("h4", &pl);
        static run_out gs, gp;
        CHECK(dg != NULL && dp != NULL && run_bie(dg, RUN_SYM, 0.0, &gs) == 0 && run_bie(dp, RUN_SYM, 0.0, &gp) == 0,
              "runs (ghost)");
        show("ghost", &gs);
        show_basins("ghost", &gs);
        show_basins("no ghost", &gp);
        CHECK(gs.rc == AIM_OK && gs.wk.n_basins == 4 && gs.wk.n_partners_verified == 3 && gs.certificates == 1,
              "ghost: %d partners verified, %lld certificates", (int)gs.wk.n_partners_verified, (long long)gs.certificates);
        /* the row of the ghost centre is empty; the hydrogens' rows are those of the state without it, one row on */
        CHECK(gs.atoms[0].N == 0.0 && gs.atoms[0].V_ne_total == 0.0, "the ghost centre has no basin");
        bad = compare_rows(&gs, 1, 5, &gp, 0, 4, 4, tol0);
        CHECK(bad == NULL, "state with a ghost centre against the state without: %s", bad ? bad : "");
        /* V_ne is attributed to the basin's own nucleus through the map of real centres, not through its own index */
        for (int32_t k = 0; k < 4; ++k) {
            CHECK(fabs(gs.atoms[k + 1].V_ne_self - gp.atoms[k].V_ne_self) <= 1e-9 &&
                      fabs(gs.atoms[k + 1].V_ne_other - gp.atoms[k].V_ne_other) <= 1e-9,
                  "basin %d: V_ne self %.9f other %.9f with the ghost, %.9f %.9f without", (int)k, gs.atoms[k + 1].V_ne_self,
                  gs.atoms[k + 1].V_ne_other, gp.atoms[k].V_ne_self, gp.atoms[k].V_ne_other);
        }
        aim_wfx_4c_density_destroy(dg);
        aim_wfx_4c_density_destroy(dp);
    }

#ifdef AIM_HAVE_HDF5
    /* (5) the run driver: one certificate for the run, the group in the file */
    {
        char h5[1024];
        snprintf(h5, sizeof(h5), "%s/test_sym_4c_partner_project.aimh5", AIM_BINARY_DIR);
        (void)remove(h5);
        const h4_variant pl = {0, 0, 0};
        aim_wfx_4c_density *dp = h4_load("h4", &pl);
        CHECK(dp != NULL, "fixture");
        aim_wfx_4c_density_destroy(dp);
        CHECK(aim_wfx_to_h5(g_wfx_path, h5) == AIM_OK, "WFX to AIM-H5");
        aim_ctx *run = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(run != NULL && aim_sym_certificate_count(run) == 0, "fresh context");
        CHECK(aim_ctx_set_param_str(run, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
              "select the component sum for the four-component symmetry run");
        aim_h5_project_options po;
        memset(&po, 0, sizeof(po));
        po.compute_bie = AIM_H5_BIE_ON;
        po.scale_factor = 0.5;
        int32_t ncp = 0, nat = 0;
        const int32_t rc = aim_h5_run_project_ext(run, h5, &po, &ncp, &nat);
        CHECK(rc == AIM_OK || rc == AIM_ERR_CONVERGE, "project run: rc %d", (int)rc);
        CHECK(aim_sym_certificate_count(run) == 1, "a four-component run evaluates one certificate: %lld",
              (long long)aim_sym_certificate_count(run));
        aim_h5_symmetry_report sr;
        CHECK(aim_h5_read_symmetry(h5, &sr) == AIM_OK, "read /aim/symmetry");
        printf("project: %s\n", sr.summary);
        CHECK(sr.n_found == 4 && sr.n_used == 4 && sr.certificate_evaluations == 1 && sr.mode == AIM_SYM_MODE_AUTO,
              "report: %d of %d operations, %lld certificates", (int)sr.n_used, (int)sr.n_found,
              (long long)sr.certificate_evaluations);
        aim_ctx_destroy(run);
        (void)remove(h5);

        /* a fallback is not silent: the state that is not covariant, through the run driver, says in the summary line of the
         * file that none of its three image basins has its representative's values and that the sentinel is why */
        const h4_variant pin = {0, 0, 1};
        aim_wfx_4c_density *dq = h4_load("h4pin2", &pin);
        CHECK(dq != NULL, "pinned fixture");
        aim_wfx_4c_density_destroy(dq);
        char h5p[1024];
        snprintf(h5p, sizeof(h5p), "%s/test_sym_4c_partner_pinned.aimh5", AIM_BINARY_DIR);
        (void)remove(h5p);
        CHECK(aim_wfx_to_h5(g_wfx_path, h5p) == AIM_OK, "WFX to AIM-H5 (pinned)");
        aim_ctx *runp = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(runp != NULL, "context");
        CHECK(aim_ctx_set_param_str(runp, "basin.bie_partition", "topological_component_sum", NULL, 0) == AIM_OK,
              "select the component sum for the pinned four-component run");
        const int32_t rcp = aim_h5_run_project_ext(runp, h5p, &po, &ncp, &nat);
        CHECK(rcp == AIM_OK || rcp == AIM_ERR_CONVERGE, "project run (pinned): rc %d", (int)rcp);
        CHECK(aim_sym_certificate_count(runp) == 1, "one certificate: %lld", (long long)aim_sym_certificate_count(runp));
        CHECK(aim_h5_read_symmetry(h5p, &sr) == AIM_OK, "read /aim/symmetry (pinned)");
        printf("project (pinned): %s\n", sr.summary);
        CHECK(sr.n_used == 4 && strstr(sr.summary, "4c BIE: 0 of 3 image basins") != NULL &&
                  strstr(sr.summary, "3 the two-electron sentinel") != NULL,
              "the summary line says that the sentinel refused the operations");
        aim_ctx_destroy(runp);
        (void)remove(h5p);
    }
#endif
    printf("PASS: test_sym_4c_partner\n");
    return 0;
}
