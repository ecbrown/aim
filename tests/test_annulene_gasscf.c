/*
 * test_annulene_gasscf.c - The [4], [6] and [8]annulene states of the aromaticity analysis: the complete pi space by GASSCF,
 *                          the correlated AOM localization / delocalization and the ring indices of those states
 *
 * Square cyclobutadiene (D4h) and the regular octagon (D8h) are diradicals: two electrons in a degenerate nonbonding pair, so that
 * no single determinant of the symmetric molecule is closed-shell, and the lowest RHF determinant of a bond-alternated ring is a
 * broken-symmetry one (CONVENTIONS.md, Section 9, the annulene-states item). The state of each molecule is the CAS of its complete pi space,
 * CAS(4,4), CAS(6,6) and CAS(8,8), whose determinant counts are 36, 400 and 4900, in the STO-3G basis (a minimal basis: the CAS
 * of the pi space is the full-CI of the pi electrons in it; the cap of the solver on the determinants of a CAS, AIM_GAS_MAX_DETS, was
 * 4096 until 1.1.1, which refused CAS(8,8), and is 8192 from it). The seed is the lowest determinant (the high-spin ROHF determinant for the
 * diradicals, whose density has the whole group of the nuclei), the rows of the seed are
 * rotated into sigma and pi rows (aim_wfn_place_pi_space; the tub of [8]annulene has no sigma/pi separation and takes the frontier
 * window of whole degenerate sets, aim_wfn_order_closed_rows), and the singlet state is the lowest root of the CAS.
 *
 * The AOM indices of such a state come from its exact pair density (the cumulant modes of the 2-RDM), and the ring indices in the
 * natural-orbital form (CONVENTIONS.md, Section 9, the annulene-states item). Every case prints the numbers that it records there.
 *
 * Usage: test_annulene_gasscf <case>, with the case one of h2_correlated, rectangle_d2h, square_d4h, benzene_d6h, octagon_d8h,
 *        octagon_d4h, tub_d2d, ordering. The states write their indices to annulene_gasscf_<case>.txt in the binary directory,
 *        and ordering reads them (CTest fixture annulene_states).
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"
#include "aim_test_threads.h"
#include "aim_test_skip.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef AIM_BINARY_DIR
#define AIM_BINARY_DIR "."
#endif

#define PI_CONST 3.14159265358979323846
#define ANGSTROM AIM_BOHR_TO_ANGSTROM   /* the library constant: a_0 in angstrom (CODATA 2022) */

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static double wall_s(void)
{
#if defined(TIME_UTC)
    struct timespec t;
    if (timespec_get(&t, TIME_UTC) != TIME_UTC) return 0.0;
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
#else
    return (double)time(NULL); /* DragonFly has no timespec_get */
#endif
}

/* ---------------------------------------------------------------------------------------------------------------
 * Exact geometries. A planar ring of n carbons with the chords alternating between r1 and r2 (regular for r1 = r2): the angular
 * spans of the two bond types, 2u and 2(2 pi/n - u), solve sin(u) / sin(2 pi/n - u) = r1 / r2; the radius follows from the chord.
 * The hydrogens are on the exterior bisector of each CCC angle at the C-H distance rch (so that the substituents of every carbon
 * are coplanar with its ring neighbours, in the plane or not). The tub of [8]annulene (D2d) has the four double bonds (chord
 * dA, same height) alternately up and down: the atoms of pair j are at the azimuths j pi/2 -+ alpha at the radius dA / (2 sin
 * alpha) and the height +-h, h from the single-bond length dB, and alpha is found by bisection for the C=C-C angle.
 * ------------------------------------------------------------------------------------------------------------ */

static void add_hydrogens(int n, double *Z, double *xyz, double rch)
{
    for (int k = 0; k < n; ++k) {
        const int kp = (k + n - 1) % n, kn = (k + 1) % n;
        double a[3], b[3], s[3], ls = 0.0, la = 0.0, lb = 0.0;
        for (int c = 0; c < 3; ++c) {
            a[c] = xyz[3 * kp + c] - xyz[3 * k + c];
            b[c] = xyz[3 * kn + c] - xyz[3 * k + c];
            la += a[c] * a[c];
            lb += b[c] * b[c];
        }
        la = sqrt(la);
        lb = sqrt(lb);
        for (int c = 0; c < 3; ++c) { s[c] = -(a[c] / la + b[c] / lb); ls += s[c] * s[c]; }
        ls = sqrt(ls);
        Z[n + k] = 1.0;
        for (int c = 0; c < 3; ++c) xyz[3 * (n + k) + c] = xyz[3 * k + c] + rch * s[c] / ls;
    }
}

static void planar_ring(int n, double r1, double r2, double rch, double *Z, double *xyz)
{
    const double beta = 2.0 * PI_CONST / (double)n, rho = r1 / r2;
    const double u = atan(rho * sin(beta) / (1.0 + rho * cos(beta)));
    const double radius = r1 / (2.0 * sin(u)), span1 = 2.0 * u, span2 = 2.0 * (beta - u);
    double th = -0.5 * span1;
    for (int k = 0; k < n; ++k) {
        Z[k] = 6.0;
        xyz[3 * k + 0] = radius * cos(th);
        xyz[3 * k + 1] = radius * sin(th);
        xyz[3 * k + 2] = 0.0;
        th += (k & 1) ? span2 : span1;
    }
    add_hydrogens(n, Z, xyz, rch);
}

static void tub_ring(double dA, double dB, double angle_deg, double rch, double *Z, double *xyz)
{
    double lo = 0.2, hi = 0.7853, al = 0.0, rc = 0.0, hh = 0.0;
    const double target = angle_deg * PI_CONST / 180.0;
    for (int it = 0; it < 200; ++it) {
        al = 0.5 * (lo + hi);
        rc = dA / (2.0 * sin(al));
        const double h2 = 0.25 * (dB * dB - 4.0 * rc * rc * sin(PI_CONST / 4.0 - al) * sin(PI_CONST / 4.0 - al));
        if (h2 < 0.0) { lo = al; continue; }
        hh = sqrt(h2);
        const double p1[3] = {rc * cos(al), rc * sin(al), hh}, p0[3] = {rc * cos(-al), rc * sin(-al), hh};
        const double p2[3] = {rc * cos(PI_CONST / 2.0 - al), rc * sin(PI_CONST / 2.0 - al), -hh};
        double na = 0.0, nb = 0.0, dot = 0.0;
        for (int c = 0; c < 3; ++c) {
            const double a = p0[c] - p1[c], b = p2[c] - p1[c];
            na += a * a;
            nb += b * b;
            dot += a * b;
        }
        if (acos(dot / sqrt(na * nb)) > target) lo = al; else hi = al;   /* a larger alpha puckers the ring */
    }
    for (int j = 0; j < 4; ++j) {
        const double phi = (double)j * PI_CONST / 2.0, z = (j & 1) ? -hh : hh;
        for (int s = 0; s < 2; ++s) {
            const int k = 2 * j + s;
            const double a = phi + (s ? al : -al);
            Z[k] = 6.0;
            xyz[3 * k + 0] = rc * cos(a);
            xyz[3 * k + 1] = rc * sin(a);
            xyz[3 * k + 2] = z;
        }
    }
    add_hydrogens(8, Z, xyz, rch);
}

/* ---------------------------------------------------------------------------------------------------------------
 * The states. e_ref and occ_ref are PySCF CASSCF(n,n)/STO-3G (singlet, lowest root, fully optimized orbitals) of the same
 * geometry, converged to 1e-7 in the orbital gradient; e_seed_ref its RHF/ROHF energy. The tolerances are the agreement of two
 * independent solvers at stationary points of the same objective.
 * ------------------------------------------------------------------------------------------------------------ */

typedef struct state_def {
    const char *name, *label;
    int         n_ring;        /* carbons */
    double      r1, r2;        /* bohr: the chords of the planar ring */
    int         tub;           /* 1: the D2d tub */
    int         seed_mult;     /* 1: closed-shell determinant, 3: high-spin ROHF for the degenerate pair */
    const char *group;         /* group of the nuclear frame */
    int         n_ops;
    double      e_seed_ref, e_ref, e_tol;
    double      occ_ref[8];
    double      occ_tol;
} state_def;

static const state_def STATES[] = {
    {"rectangle_d2h", "[4]annulene D2h (rectangle, C=C 2.53 and C-C 2.96 bohr)", 4, 2.53, 2.96, 0, 1, "D2h", 8,
     -151.7458744520, -151.8468249189, 5e-6, {1.894838, 1.763579, 0.232249, 0.109334}, 1e-4},
    {"square_d4h", "[4]annulene D4h (square, C-C 2.745 bohr)", 4, 2.745, 2.745, 0, 3, "D4h", 16,
     -151.7494964427, -151.8423272817, 5e-6, {1.873091, 1.000000, 1.000000, 0.126909}, 1e-4},
    {"benzene_d6h", "[6]annulene (benzene) D6h (C-C 2.636 bohr)", 6, 2.636, 2.636, 0, 1, "D6h", 24,
     -227.8908604920, -227.9967619625, 5e-6, {1.941912, 1.862882, 1.862882, 0.137900, 0.137900, 0.056524}, 1e-4},
    {"octagon_d8h", "[8]annulene D8h (regular octagon, C-C 1.40 A)", 8, 1.40 / ANGSTROM, 1.40 / ANGSTROM, 0, 3, "D8h", 32,
     -303.7079924209, -303.8986187175, 5e-6, {1.918985, 1.864381, 1.864381, 1.001360, 1.001357, 0.135613, 0.135613, 0.078310}, 1e-4},
    {"octagon_d4h", "[8]annulene D4h (planar, C=C 1.34 and C-C 1.47 A)", 8, 1.34 / ANGSTROM, 1.47 / ANGSTROM, 0, 1, "D4h", 16,
     -303.7372049771, -303.9074835099, 5e-6, {1.921152, 1.886005, 1.886005, 1.752211, 0.257915, 0.111705, 0.111705, 0.073301}, 1e-4},
    {"tub_d2d", "[8]annulene D2d (tub, C=C 1.34, C-C 1.47 A, C=C-C 126 deg)", 8, 1.34 / ANGSTROM, 1.47 / ANGSTROM, 1, 1, "D2d", 8,
     -303.7516536157, -303.9208270922, 5e-6, {1.903390, 1.880667, 1.880667, 1.855062, 0.154468, 0.115091, 0.115091, 0.095563}, 1e-4},
};
#define N_STATES ((int)(sizeof(STATES) / sizeof(STATES[0])))

static const state_def *find_state(const char *name)
{
    for (int i = 0; i < N_STATES; ++i) if (strcmp(STATES[i].name, name) == 0) return &STATES[i];
    return NULL;
}

/* the numbers of one state that the ordering case reads */
typedef struct state_numbers {
    double e_gasscf, i_ring, i_ring_norm, mci, pdi, e12, etr, e_arom, sum_rule_max, n_unpaired, eta_min, eta_max;
} state_numbers;

static int write_numbers(const char *name, const state_numbers *s)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s/annulene_gasscf_%s.txt", AIM_BINARY_DIR, name);
    FILE *f = fopen(path, "w");
    if (!f) return 0;
    fprintf(f, "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", s->e_gasscf, s->i_ring, s->i_ring_norm, s->mci,
            s->pdi, s->e12, s->etr, s->e_arom, s->sum_rule_max, s->n_unpaired, s->eta_min, s->eta_max);
    return fclose(f) == 0;
}

static int read_numbers(const char *name, state_numbers *s)
{
    char path[1024];
    snprintf(path, sizeof(path), "%s/annulene_gasscf_%s.txt", AIM_BINARY_DIR, name);
    FILE *f = fopen(path, "r");
    if (!f) return 0;
    const int n = fscanf(f, "%lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf", &s->e_gasscf, &s->i_ring, &s->i_ring_norm, &s->mci, &s->pdi,
                         &s->e12, &s->etr, &s->e_arom, &s->sum_rule_max, &s->n_unpaired, &s->eta_min, &s->eta_max);
    fclose(f);
    return n == 12;
}

static int run_state(const state_def *sd)
{
    double Z[64], xyz[192];
    const int nat = 2 * sd->n_ring;
    if (sd->tub) tub_ring(1.34 / ANGSTROM, 1.47 / ANGSTROM, 126.0, 2.04, Z, xyz);
    else planar_ring(sd->n_ring, sd->r1, sd->r2, sd->n_ring == 6 ? 2.05 : 2.04, Z, xyz);
    printf("%s\n", sd->label);

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx, "context");
    double t0 = wall_s(), e_seed = 0.0;
    aim_wfn *seed = aim_wfn_from_geometry_basis_target(ctx, nat, Z, xyz, 0, sd->seed_mult, AIM_SCF_TARGET_LOWEST, "sto-3g", &e_seed);
    CHECK(seed, "the lowest determinant of %s: %s", sd->name, aim_last_error_detail());
    printf("  seed (multiplicity %d, lowest determinant): E = %.10f Ha (PySCF %.10f), %.0f s\n", sd->seed_mult, e_seed, sd->e_seed_ref,
           wall_s() - t0);
    /* the lowest determinant is the symmetric one here: it carries no broken-symmetry or saddle flag, and the partition below is closed
     * under the whole group of the nuclei (asserted by the solver's certificate); a flagged seed is refused by name */
    CHECK(aim_wfn_scf_flag(seed)[0] == '\0', "the lowest determinant of %s is flagged: %s", sd->name, aim_wfn_scf_flag(seed));
    CHECK(fabs(e_seed - sd->e_seed_ref) < 1e-6, "seed energy %.10f against the reference %.10f", e_seed, sd->e_seed_ref);

    /* the group of the nuclear frame, certified before anything is solved */
    aim_gasscf_ensemble_symmetry_catalog *cat = NULL;
    CHECK(aim_gasscf_ensemble_symmetry_catalog_create(ctx, seed, &cat) == AIM_OK && cat, "symmetry catalog: %s", aim_last_error_detail());
    const char *parent = aim_gasscf_ensemble_symmetry_catalog_parent_group(cat);
    const int32_t n_ops = aim_gasscf_ensemble_symmetry_catalog_operation_count(cat);
    printf("  group of the integrals: %s, %d operations\n", parent ? parent : "?", (int)n_ops);
    CHECK(parent && strcmp(parent, sd->group) == 0 && n_ops == sd->n_ops, "the geometry certifies as %s (%d operations), not %s (%d)", sd->group,
          sd->n_ops, parent ? parent : "?", (int)n_ops);
    aim_gasscf_ensemble_symmetry_catalog_destroy(cat);

    /* the active space: the complete pi space (the frontier window of whole sets for the tub) */
    const int n_act = sd->n_ring;
    aim_gasscf_spec spec;
    memset(&spec, 0, sizeof(spec));
    spec.multiplicity = 1;
    spec.n_gas = 1;
    spec.gas_norb[0] = n_act;
    spec.max_iterations = 200;
    spec.grad_tol = 1e-7;
    if (sd->tub) {
        int32_t n_closed = 0;
        CHECK(aim_wfn_order_closed_rows(ctx, seed, &n_closed) == AIM_OK, "closed rows by energy: %s", aim_last_error_detail());
        spec.n_inactive = n_closed - n_act / 2;
        spec.cum_min[0] = spec.cum_max[0] = n_act;
        printf("  active space: CAS(%d,%d), the frontier window of rows %d..%d by energy\n", n_act, n_act, (int)spec.n_inactive,
               (int)spec.n_inactive + n_act - 1);
    } else {
        aim_pi_space_report pr;
        CHECK(aim_wfn_place_pi_space(ctx, seed, 2, &pr) == AIM_OK, "pi space: %s", aim_last_error_detail());
        printf("  %s\n", pr.detail);
        const int n_virt = n_act - pr.n_pi_closed - pr.n_pi_open;
        CHECK(pr.n_pi_electrons == n_act, "the pi electrons (%d) fill the complete pi space of %d orbitals", (int)pr.n_pi_electrons, n_act);
        CHECK(n_virt >= 0 && pr.n_pi_virtual_lead >= n_virt,
              "the solver completes the frame with the lowest virtual orbitals of the determinant, %d of which are pi, and %d are needed",
              (int)pr.n_pi_virtual_lead, n_virt);
        spec.n_inactive = pr.n_inactive;
        spec.cum_min[0] = spec.cum_max[0] = pr.n_pi_electrons;
    }

    aim_gasscf_solve_report rep;
    memset(&rep, 0, sizeof(rep));
    t0 = wall_s();
    aim_wfn *w = aim_wfn_run_gasscf(ctx, seed, &spec, &rep);
    printf("  GASSCF CAS(%d,%d), %d determinants: E = %.10f Ha (PySCF %.10f), %d iterations, gradient %.2e, %.0f s\n", (int)rep.n_active_elec,
           (int)rep.n_active_orb, (int)rep.n_det, rep.total_energy_ha, sd->e_ref, (int)rep.iterations, rep.orbital_grad_max, wall_s() - t0);
    CHECK(w && rep.status == AIM_OK && rep.converged, "GASSCF of %s: status %d, %s", sd->name, (int)rep.status, rep.detail);
    printf("  %s\n", rep.sym_constraint);
    CHECK(rep.orbital_grad_max <= spec.grad_tol, "orbital gradient %.3e above %.1e", rep.orbital_grad_max, spec.grad_tol);
    CHECK(rep.sym_constrained && strcmp(rep.sym_group, sd->group) == 0, "the solve is constrained to %s, not %s", sd->group, rep.sym_group);
    CHECK(fabs(rep.s2_expectation) < 1e-8, "singlet: <S^2> = %.3e", rep.s2_expectation);
    CHECK(fabs(rep.total_energy_ha - sd->e_ref) < sd->e_tol, "GASSCF energy %.10f against PySCF %.10f (tolerance %.0e)", rep.total_energy_ha,
          sd->e_ref, sd->e_tol);

    /* the state: natural occupations against the reference, the electron number, the diradical count */
    CHECK(w->n_no == rep.n_inactive + rep.n_active_orb, "natural orbitals %d", (int)w->n_no);
    double occ_act[8], n_unpaired = 0.0, n_total = 0.0;
    for (int i = 0; i < n_act; ++i) occ_act[i] = w->no_occ[rep.n_inactive + i];
    printf("  active natural occupations:");
    for (int i = 0; i < n_act; ++i) {
        printf(" %.6f", occ_act[i]);
        CHECK(fabs(occ_act[i] - sd->occ_ref[i]) < sd->occ_tol, "occupation %d: %.6f against %.6f", i, occ_act[i], sd->occ_ref[i]);
        n_unpaired += occ_act[i] * (2.0 - occ_act[i]);     /* the effective number of unpaired electrons, sum n (2 - n) */
    }
    for (int i = 0; i < w->n_no; ++i) n_total += w->no_occ[i];
    printf("\n  effective unpaired electrons sum n(2-n) = %.4f; trace %.10f\n", n_unpaired, n_total);
    CHECK(fabs(n_total - w->nelec) < 1e-9, "the occupations sum to %.10f of %.10f electrons", n_total, w->nelec);

    /* the density of the state has the whole group */
    aim_sym_group grp;
    memset(&grp, 0, sizeof(grp));
    CHECK(aim_sym_get_wfn(ctx, w, &grp) == AIM_OK, "symmetry of the state");
    printf("  group of the state density: %s, %d operations\n", grp.schoenflies, (int)grp.n_ops);
    const int state_ops = grp.n_ops;
    aim_sym_group_free(&grp);
    CHECK(state_ops == sd->n_ops, "the density of the state has %d operations, the group of the nuclei %d", state_ops, sd->n_ops);

    /* the aromaticity analysis of the correlated state */
    aim_ring_aromaticity ring[4];
    memset(ring, 0, sizeof(ring));
    int32_t n_rings = 0;
    aim_aom_atom_result atoms[64];
    double delta[64 * 64], vxc[64 * 64];
    t0 = wall_s();
    const int32_t arc = aim_compute_aromaticity_atoms(ctx, w, 4, ring, &n_rings, atoms, delta, vxc);
    CHECK(arc == AIM_OK && n_rings == 1 && ring[0].n_members == sd->n_ring, "aromaticity of the correlated state: status %d, %d rings: %s",
          (int)arc, (int)n_rings, aim_last_error_detail());
    printf("  ring: I_ring = %.6e, I_ring^(1/m) = %.6f, MCI = %.6e, PDI = %.6f, E_xc(1,2) = %.6f, E_xc(trans) = %.6f, E_arom = %.6f Ha  (%.0f s)\n",
           ring[0].I_ring, ring[0].I_ring_norm, ring[0].MCI, ring[0].PDI, ring[0].E_xc_12_sum, ring[0].E_xc_trans_sum, ring[0].E_arom_total,
           wall_s() - t0);
    /* the localization sum rule with the correlated pair density, atom by atom, from the same integration */
    double sum_rule_max = 0.0, n_total_aom = 0.0;
    for (int a = 0; a < nat; ++a) {
        sum_rule_max = fmax(sum_rule_max, fabs(atoms[a].sum_rule_residual));
        n_total_aom += atoms[a].N;
        printf("  atom %2d  N = %.6f  lambda = %.6f  sum_B delta = %.6f  residual %+.2e\n", a, atoms[a].N, atoms[a].lambda_loc,
               atoms[a].deloc_total, atoms[a].sum_rule_residual);
    }
    printf("  sum of the basin populations %.6f of %.1f electrons; largest |lambda + delta/2 - N| = %.3e\n", n_total_aom, w->nelec, sum_rule_max);
    printf("  delta(C_k, C_k+1):");
    for (int k = 0; k < sd->n_ring; ++k) printf(" %.4f", delta[(size_t)k * (size_t)nat + (size_t)((k + 1) % sd->n_ring)]);
    printf("\n  delta(C_0, C_j):");
    for (int j = 1; j < sd->n_ring; ++j) printf(" %.4f", delta[(size_t)j]);
    printf("\n  V_xc(C_0, C_j):");
    for (int j = 1; j < sd->n_ring; ++j) printf(" %.5f", vxc[(size_t)j]);
    printf("\n");
    CHECK(sum_rule_max < 1e-6, "the localization sum rule lambda + delta/2 = N of the correlated pair density holds to %.3e (limit 1e-6)", sum_rule_max);
    CHECK(fabs(n_total_aom - w->nelec) < 1e-5, "the basin populations sum to %.8f of %.1f electrons", n_total_aom, w->nelec);
    state_numbers num;
    memset(&num, 0, sizeof(num));
    num.sum_rule_max = sum_rule_max;
    num.e_gasscf = rep.total_energy_ha;
    num.i_ring = ring[0].I_ring;
    num.i_ring_norm = ring[0].I_ring_norm;
    num.mci = ring[0].MCI;
    num.pdi = ring[0].PDI;
    num.e12 = ring[0].E_xc_12_sum;
    num.etr = ring[0].E_xc_trans_sum;
    num.e_arom = ring[0].E_arom_total;
    num.n_unpaired = n_unpaired;
    num.eta_min = 1e300;
    num.eta_max = -1e300;
    for (int p = 0; p < ring[0].n_members; ++p) {
        num.eta_min = fmin(num.eta_min, ring[0].per_atom_eta_eq[p]);
        num.eta_max = fmax(num.eta_max, ring[0].per_atom_eta_eq[p]);
    }
    printf("  bond equalization eta of the ring atoms: %.6f to %.6f\n", num.eta_min, num.eta_max);
    aim_ring_aromaticity_free(4, ring);
    CHECK(write_numbers(sd->name, &num), "write the numbers of %s", sd->name);
    aim_wfn_destroy(w);
    aim_wfn_destroy(seed);
    aim_ctx_destroy(ctx);
    printf("PASS: %s\n", sd->name);
    return 0;
}


/* ---------------------------------------------------------------------------------------------------------------
 * The correlated AOM indices against what the one-matrix and the AOM say by themselves. Stretched H2, CAS(2,2): the state is
 * a g^2 + b u^2 (a^2 = n_g / 2, b^2 = n_u / 2, ab < 0), so that its pair population between the two basins is
 * 2 (a^2 S^A_gg S^B_gg + b^2 S^A_uu S^B_uu + 2 a b S^A_gu S^B_gu) from the AOM in the natural orbitals alone, and
 *     delta(A,B) = 2 (N_A N_B - that),  lambda(A) = N_A - delta / 2.
 * The exchange of the one-matrix does not give this (it gives delta = 2 n_g n_u-weighted sums that differ at the second order of the
 * correlation), and the cumulant modes reach it only through the correlated path: this is the test of that path. The two basins
 * are the halves of the space on either side of the plane at the middle of the bond, and sum_B delta(A,B)/2 + lambda(A) = N(A).
 * ------------------------------------------------------------------------------------------------------------ */
static int run_h2_correlated(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx, "context");
    const double Z[2] = {1.0, 1.0};
    for (int stretch = 0; stretch < 2; ++stretch) {
        const double R = stretch ? 5.0 : 3.0;
        const double xyz[6] = {0.0, 0.0, -0.5 * R, 0.0, 0.0, 0.5 * R};
        double e_seed = 0.0;
        aim_wfn *seed = aim_wfn_from_geometry_basis(ctx, 2, Z, xyz, 0, 1, "6-31g**", &e_seed);
        CHECK(seed, "H2 seed: %s", aim_last_error_detail());
        aim_gasscf_spec spec;
        memset(&spec, 0, sizeof(spec));
        spec.multiplicity = 1;
        spec.n_inactive = 0;
        spec.n_gas = 1;
        spec.gas_norb[0] = 2;
        spec.cum_min[0] = spec.cum_max[0] = 2;
        spec.grad_tol = 1e-8;
        aim_gasscf_solve_report rep;
        memset(&rep, 0, sizeof(rep));
        aim_wfn *w = aim_wfn_run_gasscf(ctx, seed, &spec, &rep);
        CHECK(w && rep.status == AIM_OK && rep.converged, "H2 CAS(2,2) at R = %.1f: %s", R, rep.detail);
        CHECK(w->n_no == 2, "two natural orbitals, not %d", (int)w->n_no);
        const double n_g = w->no_occ[0], n_u = w->no_occ[1];
        aim_aom_atom_result atoms[2];
        double aom[2 * 2 * 2], delta[4], vxc[4];
        CHECK(aim_compute_aom_localization(ctx, w, 2, NULL, atoms, aom, delta, vxc) == AIM_OK, "AOM of the correlated H2: %s",
              aim_last_error_detail());
        /* the natural orbitals g (0) and u (1): the AOM of basin A, S^A = aom[0..3] */
        const double sgg = aom[0], sgu = aom[1], suu = aom[3];
        const double sgg_b = aom[4], sgu_b = aom[5], suu_b = aom[7];
        const double ab = -0.5 * sqrt(n_g * n_u);                       /* a b with a^2 = n_g / 2, b^2 = n_u / 2 */
        const double pair_ab = 2.0 * ((0.5 * n_g) * sgg * sgg_b + (0.5 * n_u) * suu * suu_b + 2.0 * ab * sgu * sgu_b);
        const double delta_ref = 2.0 * (atoms[0].N * atoms[1].N - pair_ab);
        printf("H2 R = %.1f bohr: n_g = %.6f, n_u = %.6f, N(A) = %.6f, delta(A,B) = %.6f (from the AOM and the occupations %.6f), "
               "lambda(A) = %.6f, V_xc(A,B) = %.6f\n", R, n_g, n_u, atoms[0].N, delta[1], delta_ref, atoms[0].lambda_loc, vxc[1]);
        CHECK(fabs(atoms[0].N - 1.0) < 1e-4 && fabs(atoms[1].N - 1.0) < 1e-4, "each H basin holds one electron");
        CHECK(fabs(delta[1] - delta_ref) < 2e-5, "delta(A,B) = %.8f against %.8f from the AOM and the occupations", delta[1], delta_ref);
        CHECK(fabs(delta[1] - delta[2]) < 1e-9, "delta is symmetric");
        for (int a = 0; a < 2; ++a)
            CHECK(fabs(atoms[a].sum_rule_residual) < 2e-5 && fabs(atoms[a].lambda_loc + 0.5 * atoms[a].deloc_total - atoms[a].N) < 2e-5,
                  "the localization sum rule of basin %d: residual %.3e", a, atoms[a].sum_rule_residual);
        /* the pair energy: at the middle of a stretched bond it is the leading monopole term, -delta / (2 R), of an exchange-correlation
         * hole that integrates to -delta / 2 between the basins (the multipole corrections of 1s densities are of order 1 / R^2) */
        const double v_mono = -0.5 * delta[1] / R;
        CHECK(vxc[1] < 0.0 && fabs(vxc[1]) > 0.5 * fabs(v_mono) && fabs(vxc[1]) < 2.0 * fabs(v_mono),
              "V_xc(A,B) = %.6f against the monopole estimate %.6f", vxc[1], v_mono);
        aim_wfn_destroy(w);
        aim_wfn_destroy(seed);
    }
    aim_ctx_destroy(ctx);
    printf("PASS: h2_correlated\n");
    return 0;
}


/* ---------------------------------------------------------------------------------------------------------------
 * The order of the indices over the six states, from the numbers that the cases wrote (the fixture annulene_states).
 * ------------------------------------------------------------------------------------------------------------ */
static int run_ordering(void)
{
    state_numbers num[N_STATES];
    int have[N_STATES];
    printf("%-16s %-14s %-12s %-12s %-10s %-10s %-10s %-10s %-9s %s\n", "state", "E (Ha)", "I_ring", "I_ring^(1/m)", "MCI", "PDI", "E_xc(1,2)", "E_arom",
           "eta", "sum n(2-n)");
    for (int i = 0; i < N_STATES; ++i) {
        have[i] = read_numbers(STATES[i].name, &num[i]);
        if (!have[i]) continue;
        printf("%-16s %-14.8f %-12.4e %-12.6f %-10.3e %-10.5f %-10.5f %-10.6f %-9.6f %.4f\n", STATES[i].name, num[i].e_gasscf, num[i].i_ring,
               num[i].i_ring_norm, num[i].mci, num[i].pdi, num[i].e12, num[i].e_arom, num[i].eta_min, num[i].n_unpaired);
    }
    const state_numbers *rc = &num[0], *sq = &num[1], *bz = &num[2];
    if (!(have[0] && have[1] && have[2])) {
        /* the cases of the fixture annulene_states write the numbers: a run that did not make them has nothing to order */
        aim_test_skip("the numbers of the [4] and [6] states are missing: run their cases first (CTest fixture annulene_states)");
        return aim_test_status(0);
    }

    /* benzene is aromatic: stabilizing trans-annular exchange, a positive multicenter index, para-delocalization above 0.04, equal bonds */
    CHECK(bz->e_arom < -0.01 && bz->i_ring > 0.0 && bz->i_ring_norm > 0.3 && bz->pdi > 0.04, "benzene is aromatic: E_arom %.4f, I_ring %.3e, PDI %.4f",
          bz->e_arom, bz->i_ring, bz->pdi);
    CHECK(fabs(bz->eta_min - 1.0) < 1e-6 && fabs(bz->eta_max - 1.0) < 1e-6, "the six bonds of D6h benzene are equal (eta %.6f to %.6f)", bz->eta_min, bz->eta_max);

    /* [4]annulene, in either geometry, has less of each index than benzene (the three are ring indices of the same family) */
    const state_numbers *four[2] = {sq, rc};
    const char *four_name[2] = {"square D4h", "rectangle D2h"};
    for (int k = 0; k < 2; ++k) {
        CHECK(four[k]->i_ring_norm < bz->i_ring_norm && four[k]->mci < bz->mci && fabs(four[k]->e_arom) < fabs(bz->e_arom),
              "[4]annulene %s is less aromatic than benzene: I_ring^(1/m) %.4f (%.4f), MCI %.4e (%.4e), |E_arom| %.4f (%.4f)", four_name[k],
              four[k]->i_ring_norm, bz->i_ring_norm, four[k]->mci, bz->mci, fabs(four[k]->e_arom), fabs(bz->e_arom));
    }
    /* the rectangle alternates its bonds (the equalization falls below one), the square does not, and the alternation removes
     * delocalization from each index */
    CHECK(rc->eta_max < 0.9 && fabs(sq->eta_min - 1.0) < 1e-6 && fabs(sq->eta_max - 1.0) < 1e-6,
          "bond alternation: rectangle eta %.4f to %.4f, square %.6f to %.6f", rc->eta_min, rc->eta_max, sq->eta_min, sq->eta_max);
    CHECK(rc->i_ring_norm < sq->i_ring_norm && rc->mci < sq->mci && fabs(rc->e_arom) < fabs(sq->e_arom),
          "the rectangle has less of each index than the square: I_ring^(1/m) %.4f (%.4f), MCI %.4e (%.4e), |E_arom| %.4f (%.4f)", rc->i_ring_norm,
          sq->i_ring_norm, rc->mci, sq->mci, fabs(rc->e_arom), fabs(sq->e_arom));
    /* the energies of the two [4] states: the square is the higher by the PySCF gap of the same geometries (the pseudo-Jahn-Teller
     * relaxation of the rectangle, 2.8 kcal/mol at this geometry and basis) */
    const double gap = sq->e_gasscf - rc->e_gasscf;
    printf("E(D4h) - E(D2h) = %.7f Ha (PySCF %.7f)\n", gap, 0.0044976372);
    CHECK(gap > 0.0 && fabs(gap - 0.0044976372) < 2e-6, "the D4h - D2h energy gap %.8f against the PySCF %.8f", gap, 0.0044976372);
    /* [8]annulene: the three states of one ring size are compared with one another, not with the [4] and [6] rings (the trans-annular sum
     * of an 8-ring counts more pairs of atoms than that of a 4-ring or a 6-ring). The regular octagon has equal bonds; the planar
     * bond-alternated ring and the tub do not, and the more the bonds alternate the less each index of delocalization is: the three
     * multicenter indices are positive, so the signs of the energies of aromaticity are those of the trans-annular sums. */
    if (have[3] && have[4] && have[5]) {
        const state_numbers *d8 = &num[3], *p4 = &num[4], *tb = &num[5];
        const double g_p4 = p4->e_gasscf - tb->e_gasscf, g_d8 = d8->e_gasscf - tb->e_gasscf;
        printf("[8]annulene: E(D4h planar) - E(tub) = %.7f Ha (PySCF %.7f), E(D8h) - E(tub) = %.7f Ha (PySCF %.7f)\n", g_p4, 0.0133435823, g_d8,
               0.0222083747);
        CHECK(g_p4 > 0.0 && g_d8 > g_p4 && fabs(g_p4 - 0.0133435823) < 1e-4 && fabs(g_d8 - 0.0222083747) < 1e-4,
              "the order of the [8] states by energy, tub < D4h < D8h, with the PySCF gaps: %.7f and %.7f Ha", g_p4, g_d8);
        CHECK(fabs(d8->eta_min - 1.0) < 1e-6 && fabs(d8->eta_max - 1.0) < 1e-6 && p4->eta_max < 0.9 && tb->eta_max < 0.9,
              "bond alternation of [8]: eta of the octagon %.6f to %.6f, of the planar ring %.4f, of the tub %.4f", d8->eta_min, d8->eta_max, p4->eta_max,
              tb->eta_max);
        CHECK(d8->i_ring > 0.0 && p4->i_ring > 0.0 && tb->i_ring > 0.0, "the multicenter index of each [8] state is positive: %.3e, %.3e, %.3e", d8->i_ring,
              p4->i_ring, tb->i_ring);
        CHECK(d8->i_ring_norm > p4->i_ring_norm && p4->i_ring_norm > tb->i_ring_norm && d8->mci > p4->mci && p4->mci > tb->mci && d8->i_ring > p4->i_ring &&
              p4->i_ring > tb->i_ring,
              "the less the bonds are equal, the smaller I_ring, I_ring^(1/8) and MCI: I_ring^(1/8) %.4f %.4f %.4f, MCI %.3e %.3e %.3e", d8->i_ring_norm,
              p4->i_ring_norm, tb->i_ring_norm, d8->mci, p4->mci, tb->mci);
        CHECK(fabs(d8->e_arom) > fabs(p4->e_arom) && fabs(d8->e_arom) > fabs(tb->e_arom),
              "|E_arom| of the regular octagon, %.5f, is the largest of the three [8] states (%.5f, %.5f)", fabs(d8->e_arom), fabs(p4->e_arom),
              fabs(tb->e_arom));
    }
    for (int i = 0; i < N_STATES; ++i) {
        if (!have[i]) {
            char reason[200];
            snprintf(reason, sizeof(reason), "%s: no numbers (its case was skipped or did not run), so no order of its indices is asserted", STATES[i].name);
            aim_test_skip(reason);
        }
    }
    printf("PASS: ordering\n");
    return aim_test_status(0);
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "usage: %s h2_correlated|rectangle_d2h|square_d4h|benzene_d6h|octagon_d8h|octagon_d4h|tub_d2d|ordering\n", argv[0]);
        return 2;
    }
    setvbuf(stdout, NULL, _IOLBF, 0);   /* the states run for hours: the log follows them */
    if (strcmp(argv[1], "h2_correlated") == 0) return run_h2_correlated();
    if (strcmp(argv[1], "ordering") == 0) return run_ordering();
    const state_def *sd = find_state(argv[1]);
    if (!sd) {
        fprintf(stderr, "unknown case %s\n", argv[1]);
        return 2;
    }
    return run_state(sd);
}
