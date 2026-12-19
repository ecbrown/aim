/*
 * test_symmetry.c -- Universal O(3), axial, and crystallographic symmetry projection tests.
 * Verifies AIM_SYM_MAXIMAL defaults, quantum-state certification against false nuclear symmetries
 * (polarised bonds, localized electrons, core holes, split spin channels, arbitrary 3D orientations),
 * AOM + 6D V_xc(A,B) pair-orbit projection, exact Zero-ODE mirror shortcuts, and crystal space groups.
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim.h"
#include "aim_test_threads.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static void done(const char *what)
{
    static time_t t0 = 0;
    time_t t = time(NULL);
    printf("ok: %s (%ld s)\n", what, t0 ? (long)(t - t0) : 0L);
    fflush(stdout);
    t0 = t;
}

/* overlap of two normalised s Gaussians a distance r apart */
static double s_overlap(double a, double b, double r)
{
    return pow(2.0 * sqrt(a * b) / (a + b), 1.5) * exp(-a * b / (a + b) * r * r);
}

/* both modes on one wavefunction: certified orbits must match explicit C1 integration within numerical tolerance */
static int both_modes(aim_ctx *ctx, const aim_wfn *w, int32_t bie, int32_t exp_n_sym,
                      aim_atom_result *sym, const char *what)
{
    int32_t nat = aim_wfn_natoms(w), n_sym = -1, n_c1 = -1;
    aim_atom_result c1[8];
    double s_sym[4], s_c1[4];
    int32_t r1 = aim_integrate_basins_sym(ctx, w, bie, AIM_SYM_MAXIMAL, 1, sym, &n_sym, NULL, s_sym);
    int32_t r2 = aim_integrate_basins_sym(ctx, w, bie, AIM_SYM_C1, 1, c1, &n_c1, NULL, s_c1);
    CHECK(r1 == AIM_OK || r1 == AIM_ERR_CONVERGE, "%s: maximal rc %d", what, (int)r1);
    CHECK(r1 == r2, "%s: rc %d (maximal) against %d (C1)", what, (int)r1, (int)r2);
    CHECK(n_sym == exp_n_sym && n_c1 == nat, "%s: %d (expected %d) and %d of %d atoms integrated",
          what, (int)n_sym, (int)exp_n_sym, (int)n_c1, (int)nat);
    for (int32_t a = 0; a < nat; ++a) {
        CHECK(fabs(sym[a].N - c1[a].N) < 1e-8 &&
              fabs(sym[a].volume - c1[a].volume) < 1e-6 &&
              fabs(sym[a].G - c1[a].G) < 1e-7 &&
              fabs(sym[a].K - c1[a].K) < 1e-7 &&
              fabs(sym[a].dipole[0] - c1[a].dipole[0]) < 1e-7 &&
              fabs(sym[a].dipole[1] - c1[a].dipole[1]) < 1e-7 &&
              fabs(sym[a].dipole[2] - c1[a].dipole[2]) < 1e-7 &&
              (!bie || fabs(sym[a].V_BIE - c1[a].V_BIE) < 1e-6),
              "%s: AIM_SYM_MAXIMAL differs from AIM_SYM_C1 on atom %d", what, (int)a);
    }
    return 0;
}

int main(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_atom_result r[8];
    CHECK(ctx != NULL, "context");
    done("start");

    { /* two protons 20 bohr apart with the electron on the first: 1.7.0 gave N = 1, 1 */
        const double Z[2] = {1.0, 1.0}, x[6] = {0.0, 0.0, -10.0, 0.0, 0.0, 10.0}, a[2] = {0.5, 0.5};
        const double one[2] = {1.0, 1.0}, occ[1] = {1.0}, C[2] = {1.0, 0.0};
        const int32_t at[2] = {0, 1}, l[2] = {0, 0}, np[2] = {1, 1};
        aim_wfn *w = aim_wfn_create_gto(2, Z, x, 2, at, l, np, a, one, 0, 1, 1, occ, C);
        CHECK(w != NULL, "two protons");
        if (both_modes(ctx, w, 0, 2, r, "two protons")) return 1;
        CHECK(fabs(r[0].N - 1.0) < 1e-4 && fabs(r[1].N) < 1e-4, "two protons: N = %.6f, %.6f", r[0].N, r[1].N);
        aim_wfn_destroy(w);
    }
    done("two protons");
    { /* polarised as by a field: a homonuclear bond orbital with unequal weights (a maximum at each nucleus) */
        const double R = 2.0, al = 1.2, ca = 0.8, cb = 0.5, S = s_overlap(al, al, R);
        const double nrm = sqrt(ca * ca + cb * cb + 2.0 * ca * cb * S);
        const double Z[2] = {1.0, 1.0}, x[6] = {0.0, 0.0, -0.5 * R, 0.0, 0.0, 0.5 * R}, a[2] = {al, al};
        const double one[2] = {1.0, 1.0}, occ[1] = {1.0}, C[2] = {ca / nrm, cb / nrm};
        const int32_t at[2] = {0, 1}, l[2] = {0, 0}, np[2] = {1, 1};
        aim_wfn *w = aim_wfn_create_gto(2, Z, x, 2, at, l, np, a, one, 0, 1, 1, occ, C);
        CHECK(w != NULL, "polarised");
        if (both_modes(ctx, w, 1, 2, r, "polarised")) return 1;
        CHECK(r[0].N - r[1].N > 0.2 && r[1].N > 0.1, "polarised: N = %.6f, %.6f", r[0].N, r[1].N);
        aim_wfn_destroy(w);
    }
    done("polarised");
    { /* a symmetric bond orbital: certified reflection takes the mirror disk in 0 iterations */
        const double R = 2.0, al = 0.65, S = s_overlap(al, al, R), v = 1.0 / sqrt(2.0 * (1.0 + S));
        const double Z[2] = {1.0, 1.0}, x[6] = {0.0, 0.0, -0.5 * R, 0.0, 0.0, 0.5 * R}, a[2] = {al, al};
        const double one[2] = {1.0, 1.0}, occ[1] = {1.0}, C[2] = {v, v};
        const int32_t at[2] = {0, 1}, l[2] = {0, 0}, np[2] = {1, 1};
        aim_wfn *w = aim_wfn_create_gto(2, Z, x, 2, at, l, np, a, one, 0, 1, 1, occ, C);
        CHECK(w != NULL, "symmetric bond");
        aim_zero_ode_ias_result ias;
        CHECK(aim_ias_gauss_maxwell_zero_ode(ctx, w, 0, 1, 5.2, 8, 2, &ias) == AIM_OK, "symmetric bond: zero-ODE");
        CHECK(ias.mirror_exact == 1 && ias.n_iters == 0, "symmetric bond: mirror disk expected (mirror=%d, iters=%d)",
              (int)ias.mirror_exact, (int)ias.n_iters);
        CHECK(fabs(ias.Q_net - 0.5) < 2e-4, "symmetric bond: zero-ODE Q = %.8f", ias.Q_net);
        printf("symmetric bond, zero-ODE exact mirror: Q = %.12f (%d iterations, rms cos %.2e)\n", ias.Q_net,
               (int)ias.n_iters, ias.rms_zero_flux_cos);
        if (both_modes(ctx, w, 0, 1, r, "symmetric bond")) return 1;
        CHECK(fabs(r[0].N - 0.5) < 2e-4 && fabs(r[1].N - 0.5) < 2e-4, "symmetric bond: N = %.6f, %.6f", r[0].N, r[1].N);
        aim_wfn_destroy(w);
    }
    done("symmetric bond");
    { /* core-hole-like: three electrons, a tight orbital occupied on one atom only, far from the centre */
        const double Z[2] = {2.0, 2.0}, x[6] = {0.0, 0.0, -4.0, 0.0, 0.0, 4.0};
        const double a[4] = {6.0, 0.4, 6.0, 0.4}, one[4] = {1.0, 1.0, 1.0, 1.0};
        const int32_t at[4] = {0, 0, 1, 1}, l[4] = {0, 0, 0, 0}, np[4] = {1, 1, 1, 1};
        const double S = s_overlap(6.0, 0.4, 0.0), k = sqrt(1.0 - S * S);
        /* per atom: the tight function, and the diffuse one orthogonalised to it */
        const double C[12] = {1.0, 0.0, 0.0, 0.0,  -S / k, 1.0 / k, 0.0, 0.0,  0.0, 0.0, -S / k, 1.0 / k};
        const double occ[3] = {1.0, 1.0, 1.0};
        aim_wfn *w = aim_wfn_create_gto(2, Z, x, 4, at, l, np, a, one, 0, 1, 3, occ, C);
        CHECK(w != NULL, "core hole");
        if (both_modes(ctx, w, 0, 2, r, "core hole")) return 1;
        CHECK(r[0].N - r[1].N > 0.9, "core hole: N = %.6f, %.6f", r[0].N, r[1].N);
        aim_wfn_destroy(w);
    }
    done("core hole");
    { /* four centres with a false mirror x = 0 (review of the box search): atoms 2 and 3 have occupations 2 and 0.6
       * in unnormalised s functions; 1.7.0 gave 11.370 and 3.107 with equal charges and 11.424 and 3.053 when the
       * charges differed by 1e-6, which hid the plane. Now the charge must not matter. */
        double N_eq[2], N_split[2];
        for (int pass = 0; pass < 2; ++pass) {
            const double Z[4] = {2.0, 2.0, 2.0, pass ? 2.000001 : 2.0};
            const double x[12] = {-1.2, 0.0, 0.0, 1.2, 0.0, 0.0, -1.2, 14.0, 0.0, 1.2, 14.0, 0.0};
            const double occ[4] = {2.0, 2.0, 2.0, 0.6}, a[4] = {0.5, 0.5, 0.5, 0.5}, co[4] = {1.0, 1.0, 1.0, 1.0};
            const int32_t sa[4] = {0, 1, 2, 3}, sl[4] = {0, 0, 0, 0}, sn[4] = {1, 1, 1, 1};
            double C[16] = {0.0};
            for (int i = 0; i < 4; ++i) C[5 * i] = 1.0;
            aim_wfn *w = aim_wfn_create_gto(4, Z, x, 4, sa, sl, sn, a, co, 1, 0, 4, occ, C);
            CHECK(w != NULL, "four centres");
            for (int k = 0; k < 2; ++k) {
                aim_basin_report rep;
                aim_atom_result ar;
                int32_t rc = aim_integrate_atom_adaptive(ctx, w, 2 + k, 1e-3, 1e-1, 6000, 0, &ar, &rep);
                CHECK(rc == AIM_OK, "four centres: atom %d rc %d", 2 + k, (int)rc);
                (pass ? N_split : N_eq)[k] = ar.N;
            }
            aim_wfn_destroy(w);
        }
        CHECK(fabs(N_eq[0] - N_split[0]) < 2e-3 && fabs(N_eq[1] - N_split[1]) < 2e-3,
              "four centres: N = %.5f, %.5f with equal charges, %.5f, %.5f with split ones", N_eq[0], N_eq[1],
              N_split[0], N_split[1]);
        CHECK(N_eq[1] < 3.08, "four centres: N(atom 3) = %.5f, the false mirror's value is 3.107", N_eq[1]);
    }
    done("four centres");
    { /* two H2 molecules 30 bohr apart with unequal basis sets on the two atoms of each: the nuclei have D2h
       * symmetry, the density does not have the mirror that exchanges the atoms of a molecule */
        const double Z[4] = {1.0, 1.0, 1.0, 1.0};
        const double x[12] = {-15.0, 0.0, -0.7, -15.0, 0.0, 0.7, 15.0, 0.0, -0.7, 15.0, 0.0, 0.7};
        const int32_t at[6] = {0, 0, 1, 2, 2, 3}, l[6] = {0, 0, 0, 0, 0, 0}, np[6] = {1, 1, 1, 1, 1, 1};
        const double a[6] = {4.0, 1.0, 2.5, 4.0, 1.0, 2.5}, one[6] = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
        const double c[3] = {0.25, 0.45, 0.55};
        const double S01 = s_overlap(4.0, 1.0, 0.0), S02 = s_overlap(4.0, 2.5, 1.4), S12 = s_overlap(1.0, 2.5, 1.4);
        const double nrm = sqrt(c[0] * c[0] + c[1] * c[1] + c[2] * c[2] +
                                2.0 * (c[0] * c[1] * S01 + c[0] * c[2] * S02 + c[1] * c[2] * S12));
        double C[12] = {0.0};
        for (int k = 0; k < 3; ++k) {
            C[k] = c[k] / nrm;
            C[6 + 3 + k] = c[k] / nrm;
        }
        const double occ[2] = {2.0, 2.0};
        aim_wfn *w = aim_wfn_create_gto(4, Z, x, 6, at, l, np, a, one, 0, 1, 2, occ, C);
        CHECK(w != NULL, "two H2");
        if (both_modes(ctx, w, 0, 2, r, "two H2")) return 1;
        CHECK(fabs(r[0].N - r[1].N) > 0.01, "two H2: atoms of one molecule equal, N = %.6f, %.6f", r[0].N, r[1].N);
        /* the two molecules are images of each other: integrated separately, they agree */
        CHECK(fabs(r[0].N - r[2].N) < 2e-4 && fabs(r[1].N - r[3].N) < 2e-4, "two H2: molecules differ: %.6f %.6f %.6f %.6f",
              r[0].N, r[1].N, r[2].N, r[3].N);
        aim_wfn_destroy(w);
    }
    done("two H2");
    { /* crystals: the octants and the torus topology need the cubic group, which an even rock-salt grid breaks */
        double mx[16], c1[16], sm[3], sc[3];
        int32_t nbrc[4], euler;
        aim_crystal *cr = aim_crystal_create_rocksalt_lih(7.716, 4);
        CHECK(cr != NULL, "crystal");
        CHECK(aim_crystal_integrate_cell_flat(ctx, cr, AIM_SYM_MAXIMAL, mx, sm) == AIM_OK, "max");
        CHECK(aim_crystal_integrate_cell_flat(ctx, cr, AIM_SYM_C1, c1, sc) == AIM_OK, "c1");
        CHECK(memcmp(mx, c1, 7 * sizeof(double)) == 0 && memcmp(mx + 8, c1 + 8, 7 * sizeof(double)) == 0,
              "even grid: AIM_SYM_MAXIMAL is not integrated as AIM_SYM_C1");
        CHECK(isnan(mx[7]) && isnan(mx[15]), "even grid: a bond point is reported");
        CHECK(aim_crystal_torus_topology(cr, nbrc, &euler) == AIM_ERR_UNSUPPORTED, "even grid: topology");
        aim_crystal_destroy(cr);
        cr = aim_crystal_create_rocksalt_lih(7.716, 3);
        CHECK(cr != NULL && aim_crystal_torus_topology(cr, nbrc, &euler) == AIM_OK && euler == 0,
              "odd grid: topology");
        CHECK(aim_crystal_integrate_cell_flat(ctx, cr, AIM_SYM_MAXIMAL, mx, sm) == AIM_OK, "max");
        CHECK(aim_crystal_integrate_cell_flat(ctx, cr, AIM_SYM_C1, c1, sc) == AIM_OK, "c1");
        CHECK(!isnan(mx[7]) && fabs(mx[1] - c1[1]) < 1.5e-2 && fabs(mx[9] - c1[9]) < 1.5e-2, "odd grid: octants");
        aim_crystal_destroy(cr);
        cr = aim_crystal_create_bcc_li(6.597, 4);
        CHECK(cr != NULL && aim_crystal_torus_topology(cr, nbrc, &euler) == AIM_OK, "BCC even grid: cubic");
        aim_crystal_destroy(cr);
    }
    done("crystals");
    { /* cells whose lattice sums would be cut short (a vector of the 22 bohr sphere outside the index box, or more
       * than 512 in it) are refused at construction, in every k grid; 1.7.0 returned wrong numbers there with
       * AIM_OK (BCC a = 3.0: octants 724 electrons per cell, full sphere 531). The edges are 44/sqrt(59) =
       * 5.7283120832 (BCC) and 44/sqrt(38) = 7.1377425298 (rock salt); the header and README print 5.728312 and
       * 7.137742, which are refused. A constant that is not a positive finite number is refused too, and no default
       * replaces a small one (1.7.0 built the default cell for a <= 2 (BCC) or <= 3 (rock salt)). */
        static const double bcc_bad[2] = {3.0, 3.5}, lih_bad[2] = {3.5, 4.0};
        for (int i = 0; i < 2; ++i) {
            for (int32_t nk = 0; nk <= 3; nk += 3) {
                aim_crystal *cr = aim_crystal_create_bcc_li(bcc_bad[i], nk);
                CHECK(cr == NULL, "BCC a = %g, nk %d: built", bcc_bad[i], (int)nk);
                cr = aim_crystal_create_rocksalt_lih(lih_bad[i], nk);
                CHECK(cr == NULL, "rock salt a = %g, nk %d: built", lih_bad[i], (int)nk);
            }
        }
        const double small[8] = {-1.0, 0.0, 1e-300, 0.5, 1.5, 2.0, 2.5, 3.0};
        const double odd[3] = {NAN, INFINITY, -INFINITY};
        for (int32_t nk = 0; nk <= 3; nk += 3) {
            for (int i = 0; i < 11; ++i) {
                double a = i < 8 ? small[i] : odd[i - 8];
                aim_crystal *cr = aim_crystal_create_bcc_li(a, nk);
                CHECK(cr == NULL, "BCC a = %g, nk %d: built", a, (int)nk);
                cr = aim_crystal_create_rocksalt_lih(a, nk);
                CHECK(cr == NULL, "rock salt a = %g, nk %d: built", a, (int)nk);
            }
        }
        aim_crystal *cr = aim_crystal_create_bcc_li(5.728312, 3);
        CHECK(cr == NULL, "BCC a = 5.728312: built");
        cr = aim_crystal_create_bcc_li(5.728313, 3);
        CHECK(cr != NULL, "BCC a = 5.728313: refused");
        aim_crystal_destroy(cr);
        cr = aim_crystal_create_rocksalt_lih(7.137742, 3);
        CHECK(cr == NULL, "rock salt a = 7.137742: built");
        cr = aim_crystal_create_rocksalt_lih(7.137743, 3);
        CHECK(cr != NULL, "rock salt a = 7.137743: refused");
        aim_crystal_destroy(cr);
        /* the built-in crystal constructor takes a_bohr from the cell volume: cells too small for either model, a lattice of
         * zero volume included, are refused (1.7.0 built the default cell for volumes up to 1 bohr^3) */
        const double vols[4] = {0.0, 0.5, 1.5, 3.0};
        const double Zc[2] = {3.0, 1.0}, xc[6] = {0.0, 0.0, 0.0, 0.5, 0.5, 0.5};
        for (int i = 0; i < 4; ++i) {
            double s = cbrt(vols[i]), lat[9] = {s, 0.0, 0.0, 0.0, s, 0.0, 0.0, 0.0, s};
            for (int32_t na = 1; na <= 2; ++na) {
                cr = aim_crystal_model_from_geometry(na, Zc, xc, lat);
                CHECK(cr == NULL, "built-in crystal, %d atoms, volume %g: built", (int)na, vols[i]);
            }
        }
        double s = cbrt(0.5 * 6.597 * 6.597 * 6.597), lat[9] = {s, 0.0, 0.0, 0.0, s, 0.0, 0.0, 0.0, s};
        cr = aim_crystal_model_from_geometry(1, Zc, xc, lat);
        CHECK(cr != NULL, "built-in crystal, 1 atom, volume of the BCC cell a = 6.597: refused");
        aim_crystal_destroy(cr);
    }
    done("crystal cells cut short");
    { /* Li2: a density maximum midway between the nuclei, so no single surface between the two atoms; each meets it at
       * a saddle of its own, and which one the smallest sample picked was decided by rounding (1.7.0 took the mirror
       * disk). Refused in both orientations, for the def2-TZVP file and for an Auto mode Li2 with and without a 1e-3 bohr
       * tilt of one nucleus. */
        char path[1024];
        int32_t fmt = 0, rep = 0, st = 0;
        double oerr = 1.0, e = 0.0;
        snprintf(path, sizeof(path), "%s/tests/data/li2_rhf_def2tzvp.wfx", AIM_SOURCE_DIR);
        aim_wfn *w[3];
        w[0] = aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
        const double Z[2] = {3.0, 3.0}, x0[6] = {0.0, 0.0, -2.525, 0.0, 0.0, 2.525}, x1[6] = {0.0, 0.0, -2.525, 1e-3, 0.0, 2.525};
        w[1] = aim_wfn_from_geometry(ctx, 2, Z, x0, 0, 1, &e);
        w[2] = aim_wfn_from_geometry(ctx, 2, Z, x1, 0, 1, &e);
        static const char *name[3] = {"Li2 def2-TZVP", "Li2 Auto mode", "Li2 Auto mode, tilted"};
        for (int k = 0; k < 3; ++k) {
            CHECK(w[k] != NULL, "%s", name[k]);
            for (int a = 0; a < 2; ++a) {
                aim_zero_ode_ias_result ias;
                int32_t rc = aim_ias_gauss_maxwell_zero_ode(ctx, w[k], a, 1 - a, 8.0, 8, 2, &ias);
                CHECK(rc == AIM_ERR_UNSUPPORTED && ias.N_elec == 0.0, "%s, cup %d: zero-ODE rc %d, N %.6f", name[k], a,
                      (int)rc, ias.N_elec);
            }
            aim_wfn_destroy(w[k]);
        }
    }
    done("Li2 zero-ODE refused");
    { /* across a ring there is no bond saddle between the two atoms: four s centres on a square (2 bohr from its
       * centre, exponent 0.8). The first point refined on a diagonal is the ring point; 1.7.0 and earlier 1.7.1
       * candidates kept it, and the bond-path test from a ring point could pass (AIM_OK). Every diagonal pair
       * returns AIM_ERR_CONVERGE; every side pair is a bond and returns AIM_OK. */
        const double Zs[4] = {1.0, 1.0, 1.0, 1.0}, Rs[12] = {2, 0, 0, 0, 2, 0, -2, 0, 0, 0, -2, 0};
        const double occs[4] = {1.0, 1.0, 1.0, 1.0}, als[4] = {0.8, 0.8, 0.8, 0.8};
        const int32_t cens[4] = {0, 1, 2, 3}, lxyzs[12] = {0};
        double Cs[16] = {0.0};
        for (int i = 0; i < 4; ++i) Cs[i * 4 + i] = pow(1.6 / 3.14159265358979323846, 0.75);
        int32_t prs = 0, sts = 0;
        double oes = 0.0;
        aim_wfn *ws =
            aim_wfn_create_raw_prims(4, Zs, Rs, 4, cens, NULL, lxyzs, als, 4, occs, Cs, NULL, 0, &oes, &prs, &sts);
        CHECK(ws != NULL, "square: wavefunction");
        for (int a = 0; a < 4 && ws; ++a) {
            for (int b = 0; b < 4; ++b) {
                if (a == b) continue;
                aim_zero_ode_ias_result ias;
                int32_t rc = aim_ias_gauss_maxwell_zero_ode(ctx, ws, a, b, 0.0, 8, 2, &ias);
                if ((a + b) % 2 == 0) {
                    CHECK(rc == AIM_ERR_CONVERGE, "square, diagonal %d-%d: zero-ODE rc %d", a, b, (int)rc);
                } else {
                    CHECK(rc == AIM_OK, "square, side %d-%d: zero-ODE rc %d", a, b, (int)rc);
                }
            }
        }
        aim_wfn_destroy(ws);
    }
    done("zero-ODE across a ring");
    { /* Off-axis 3D rotated O(3) D3h triangular geometry + runtime sym tol + AOM V_xc pair parity */
        const double tri_r = 1.6;
        const double p_raw[9] = {
            tri_r, 0.0, 0.0,
            -0.5 * tri_r,  0.5 * sqrt(3.0) * tri_r, 0.0,
            -0.5 * tri_r, -0.5 * sqrt(3.0) * tri_r, 0.0
        };
        /* Rotate by non-axis-aligned Euler matrix around (0.4, 0.7, -0.58) so no plane aligns with x/y/z */
        const double ax = 0.4, ay = 0.7, az = -0.58;
        const double nrm_ax = sqrt(ax * ax + ay * ay + az * az);
        const double kx = ax / nrm_ax, ky = ay / nrm_ax, kz = az / nrm_ax;
        const double ang = 1.0471975511965976 + 0.37;
        const double ca = cos(ang), sa = sin(ang), va = 1.0 - ca;
        const double Rrot[9] = {
            ca + kx * kx * va,      kx * ky * va - kz * sa, kx * kz * va + ky * sa,
            ky * kx * va + kz * sa, ca + ky * ky * va,      ky * kz * va - kx * sa,
            kz * kx * va - ky * sa, kz * ky * va + kx * sa, ca + kz * kz * va
        };
        double pos[9];
        for (int a = 0; a < 3; ++a) {
            const double *pr = p_raw + 3 * a;
            pos[3 * a + 0] = 0.15 + Rrot[0] * pr[0] + Rrot[1] * pr[1] + Rrot[2] * pr[2];
            pos[3 * a + 1] = -0.25 + Rrot[3] * pr[0] + Rrot[4] * pr[1] + Rrot[5] * pr[2];
            pos[3 * a + 2] = 0.40 + Rrot[6] * pr[0] + Rrot[7] * pr[1] + Rrot[8] * pr[2];
        }
        const double Z3[3] = {1.0, 1.0, 1.0};
        const int32_t sat[3] = {0, 1, 2}, sl[3] = {0, 0, 0}, snp[3] = {1, 1, 1};
        const double salp[3] = {0.75, 0.75, 0.75}, scof[3] = {1.0, 1.0, 1.0}, occ3[1] = {2.0};
        const double sab = s_overlap(0.75, 0.75, tri_r * sqrt(3.0));
        const double cn = 1.0 / sqrt(3.0 + 6.0 * sab);
        const double C3[3] = {cn, cn, cn};
        aim_wfn *w_tri = aim_wfn_create_gto(3, Z3, pos, 3, sat, sl, snp, salp, scof, 0, 1, 1, occ3, C3);
        CHECK(w_tri != NULL, "off-axis H3+ rotated triangle");
        /* the AOM and the pair terms need the pair density: a doubly occupied orbital is a determinant, whose exchange
         * the setter installs (a wavefunction made from orbitals alone carries none and the AOM refuses it) */
        CHECK(aim_wfn_set_rhf_exchange_cumulant(w_tri) == AIM_OK, "H3+ determinant exchange");
        if (both_modes(ctx, w_tri, 1, 1, r, "off-axis rotated triangle")) return 1;

        /* AOM + 6D V_xc(A,B) pair-orbit projection parity */
        aim_aom_atom_result aom_sym[3], aom_c1[3];
        double d_sym[9], d_c1[9], vxc_sym[9], vxc_c1[9];
        CHECK(aim_compute_aom_localization(ctx, w_tri, 3, NULL, aom_sym, NULL, d_sym, vxc_sym) == AIM_OK,
              "AOM sym");
        CHECK(aim_ctx_set_param_str(ctx, "basin.c1_symmetry", "on", NULL, 0) == AIM_OK, "set c1");
        CHECK(aim_compute_aom_localization(ctx, w_tri, 3, NULL, aom_c1, NULL, d_c1, vxc_c1) == AIM_OK,
              "AOM c1");
        CHECK(aim_ctx_set_param_str(ctx, "basin.c1_symmetry", "off", NULL, 0) == AIM_OK, "reset c1");
        /* The two modes do not use the same grid: the angular rule is tuned on the orbit representatives only in
         * the symmetric mode, and on every atom in C1, so the C1 values carry the grid error of three independent
         * integrations (5.6e-5 in N here) and the symmetric ones are the exact values of the D3h triangle: each atom
         * holds 2/3 of an electron, lambda = 2/9, delta(A,B) = 4/9. The comparison is therefore made at the
         * accuracy of the AOM grid, and the symmetric values against the exact ones. */
        for (int a = 0; a < 3; ++a) {
            CHECK(fabs(aom_sym[a].N - 2.0 / 3.0) < 1e-6 && fabs(aom_sym[a].lambda_loc - 2.0 / 9.0) < 1e-6,
                  "AOM symmetric atom %d: N %.9f, lambda %.9f, the exact values are 2/3 and 2/9", a,
                  aom_sym[a].N, aom_sym[a].lambda_loc);
            CHECK(fabs(aom_sym[a].N - aom_c1[a].N) < 5e-4 &&
                  fabs(aom_sym[a].lambda_loc - aom_c1[a].lambda_loc) < 5e-4,
                  "AOM sym vs c1 atom %d mismatch", a);
            for (int b = 0; b < 3; ++b) {
                CHECK(fabs(d_sym[3 * a + b] - d_c1[3 * a + b]) < 5e-4 &&
                      fabs(vxc_sym[3 * a + b] - vxc_c1[3 * a + b]) < 5e-4,
                      "Vxc/delta sym vs c1 (%d,%d) mismatch", a, b);
            }
        }
        /* Runtime sym.geom_tol and sym.state_tol parameter roundtrip */
        double gt = 0.0, st_t = 0.0;
        CHECK(aim_ctx_set_param_f64(ctx, "sym.geom_tol", 1e-6) == AIM_OK &&
              aim_ctx_set_param_f64(ctx, "sym.state_tol", 1e-7) == AIM_OK &&
              aim_ctx_get_param_f64(ctx, "sym.geom_tol", &gt) == AIM_OK &&
              aim_ctx_get_param_f64(ctx, "sym.state_tol", &st_t) == AIM_OK &&
              fabs(gt - 1e-6) < 1e-14 && fabs(st_t - 1e-7) < 1e-15,
              "sym.geom_tol/state_tol roundtrip");
        aim_wfn_destroy(w_tri);
    }
    done("off-axis O(3) and AOM Vxc parity");
    aim_ctx_destroy(ctx);
    printf("PASS: universal symmetry projection and adversarial checks\n");
    return 0;
}
