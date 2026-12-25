/*
 * test_density_basins.c -- basins of the maxima listed by the critical-point search
 *
 * Li2 RHF/def2-TZVP has a density maximum midway between its nuclei, so it has three basins; the default BK entry
 * returns populations near the historical ray values. H2O has nuclear maxima only, and its populations are compared
 * with critic2 and the per-nucleus ray path. LiF RHF/6-31G* (R = 1.564 A) and
 * LiH RHF/6-31G* and RHF/def2-TZVP (all PySCF) have a small density maximum behind Li: the one-attractor-per-nucleus
 * partition is unconverged there, and the searched maxima give it a basin of its own. Two and three separated He
 * atoms (RHF/6-31G) keep two electrons each. The Li2 values are cross-method comparisons; whole-molecule closure is
 * not an independent basin reference.
 *
 * toy_nna_*.wfn are model densities (three s Gaussians, not molecules) just after a pitchfork: the central basin lies
 * between two saddles 0.011 and 0.03 bohr from its maximum, closer than the capture radius that the spacing of the
 * maxima alone suggests, which claimed 3.4 and 1.3 times the basin and reported it converged. Its population grows as
 * 0.581 sqrt(delta) with the distance delta from the pitchfork, which the two values obey.
 *
 * Each case is its own CTest test, c_density_basins_<case>, with the case named on the command line.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"
#include "aim_test_threads.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

#define CHECK(cond, ...)                      \
    do {                                      \
        if (!(cond)) {                        \
            fprintf(stderr, "FAIL: ");        \
            fprintf(stderr, __VA_ARGS__);     \
            fprintf(stderr, "\n");            \
            return 1;                         \
        }                                     \
    } while (0)

static aim_wfn *load(const char *name)
{
    char path[1024];
    int32_t fmt = 0, rep = 0, st = 0;
    double oerr = 1.0;
    snprintf(path, sizeof(path), "%s/tests/data/%s", AIM_SOURCE_DIR, name);
    return aim_wfn_load_file(path, &fmt, &oerr, &rep, &st);
}

/* The independently traced LiH meridian cuts this ray twice, at 3.63970820
 * and 3.76979665 bohr from H. Integrating the original WFN over the two H
 * intervals gives the reference population per steradian. Both coarse
 * radial probes adjacent to the intervening Li interval reach H. */
static int test_lih_grazing_ray(void)
{
    aim_wfn *w = load("lih_rhf_def2tzvp.wfx");
    CHECK(w, "LiH grazing-ray wavefunction");
    const double theta = 0.69975, phi = 0.35;
    double dir[3] = {sin(theta) * cos(phi), sin(theta) * sin(phi), -cos(theta)};
    double ray[11] = {0.0};
    int32_t rc = aim_ray_basin_integrals(w, 1, dir, 1e-9, 1e-8, 0, ray);
    aim_wfn_destroy(w);
    CHECK(rc == AIM_OK && fabs(ray[0] - 0.22470659843) < 5e-7,
          "LiH grazing ray N = %.12g, status %d", ray[0], (int)rc);
    return 0;
}

static int test_li2(aim_ctx *other, aim_ctx *threaded)
{
    aim_wfn *w = load("li2_rhf_def2tzvp.wfx");
    CHECK(w, "cannot load Li2");
    aim_atom_result b[3], b1[3];
    aim_basin_report r[3];
    aim_density_basins_report s, s1;

    /* too small a list is refused whole */
    memset(b, 0, sizeof(b));
    int32_t rc = aim_integrate_density_basins(threaded, w, NULL, 5e-5, 400000, 2, b, NULL, &s);
    CHECK(rc == AIM_ERR_RANGE && (s.status_flags & AIM_DBAS_NO_ROOM) && s.n_attractors == 3 && s.n_basins == 0 &&
              b[0].N == 0.0,
          "Li2 with room for two basins: rc=%d flags=%d n=%d", rc, s.status_flags, s.n_attractors);

    rc = aim_integrate_density_basins(threaded, w, NULL, 5e-5, 400000, 3, b, r, &s);
    CHECK(rc == AIM_OK, "Li2 density basins rc=%d flags=%d", rc, s.status_flags);
    printf("Li2: n=%d (%d nuclear) N=%.6f %.6f %.6f residual=%.1e max|L|=%.1e euler=%d flags=%d\n", s.n_basins,
           s.n_nuclear, b[0].N, b[1].N, b[2].N, s.closure_residual, s.max_abs_L, s.search.euler, s.status_flags);
    CHECK(s.n_basins == 3 && s.n_nuclear == 2 && s.n_non_nuclear == 1 && s.status_flags == 0 && s.search.euler == 1,
          "Li2 basin counts");
    CHECK(b[0].nuclear_charge == 3.0 && b[1].nuclear_charge == 3.0 && b[2].nuclear_charge == 0.0 &&
              b[0].center[2] < -2.5 && b[1].center[2] > 2.5 && fabs(b[2].center[2]) < 1e-6 && b[2].atom_index == 2,
          "Li2 basin order");
    CHECK(fabs(b[0].q - 0.527) < 2e-3 && fabs(b[1].q - 0.527) < 2e-3 && fabs(b[2].N - 1.053) < 3e-3,
          "Li2 populations");
    CHECK(fabs(s.closure_residual) < 1e-4 && s.max_abs_L < 1e-4 && s.closure_residual == s.sum_N - s.n_electrons &&
              s.sum_N == b[0].N + b[1].N + b[2].N,
          "Li2 closure");

    rc = aim_integrate_density_basins(other, w, NULL, 5e-5, 400000, 3, b1, NULL, &s1);
    CHECK(rc == AIM_OK && memcmp(b, b1, sizeof(b)) == 0 && s1.sum_N == s.sum_N,
          "Li2 basins differ between %d and %d threads", AIM_TEST_THREAD_COUNT_ALT, AIM_TEST_THREAD_COUNT);

    double flat[42], cen[9], rep[27], sum[14];
    rc = aim_integrate_density_basins_flat(threaded, w, 5e-5, 400000, 3, flat, cen, rep, sum);
    CHECK(rc == AIM_OK && sum[4] == 3.0 && sum[8] == s.sum_N && flat[0] == b[0].N && flat[28] == b[2].N &&
              cen[8] == b[2].center[2] && rep[5] == (double)r[0].n_rays,
          "Li2 flat density basins");

    /* the flat attractor call, given the maxima of the search in the same order, repeats the basin bit for bit */
    double att[9], one[14], one_rep[9];
    aim_cp cps[16];
    aim_cp_search_report sr;
    CHECK(aim_search_critical_points(threaded, w, NULL, 16, cps, &sr) == AIM_OK, "Li2 search");
    int n = 0;
    for (int pass = 0; pass < 2; ++pass) {
        for (int j = 0; j < sr.n_written; ++j) {
            if (cps[j].type != AIM_CP_ATTRACTOR || (fabs(cps[j].xyz[2]) > 1.0) != (pass == 0)) continue;
            CHECK(n < 3, "Li2 has more than three maxima");
            memcpy(&att[3 * n++], cps[j].xyz, sizeof(cps[j].xyz));
        }
    }
    CHECK(n == 3, "Li2 maxima");
    if (att[2] > att[5]) {
        for (int q = 0; q < 3; ++q) {
            double t = att[q];
            att[q] = att[3 + q];
            att[3 + q] = t;
        }
    }
    CHECK(aim_integrate_attractor_basin_flat(threaded, w, 3, att, 2, 5e-5, 400000, one, one_rep) == AIM_OK &&
              one[0] == b[2].N && one[8] == b[2].L && one_rep[5] == (double)r[2].n_rays,
          "Li2 flat attractor basin N=%.15f %.15f", one[0], b[2].N);

    /* the older entry point still returns one result per nucleus, and says that the partition is not topological */
    aim_atom_result old[3];
    memset(old, 0, sizeof(old));
    CHECK(aim_integrate_basins(threaded, w, 0, old, NULL, NULL) == AIM_ERR_CONVERGE && old[2].N == 0.0,
          "Li2 aim_integrate_basins");
    printf("Li2 nuclear partition: N=%.6f %.6f\n", old[0].N, old[1].N);
    CHECK(fabs(old[0].N + old[1].N - 6.0) < 2e-4 && fabs(old[0].N - 3.0) < 2e-4, "Li2 nuclear partition");
    aim_wfn_destroy(w);
    return 0;
}

static int test_h2o(aim_ctx *threaded)
{
    aim_wfn *w = load("h2o_rhf_631gs.wfx");
    CHECK(w, "cannot load H2O");
    aim_atom_result b[3], a;
    aim_basin_report r[3], ra;
    aim_density_basins_report s;
    int32_t rc = aim_integrate_density_basins(threaded, w, NULL, 5e-5, 400000, 3, b, r, &s);
    CHECK(rc == AIM_OK && s.n_basins == 3 && s.n_nuclear == 3 && s.n_non_nuclear == 0,
          "H2O density basins rc=%d flags=%d n=%d", rc, s.status_flags, s.n_attractors);
    CHECK(fabs(s.closure_residual) < 2e-4, "H2O closure %.2e", s.closure_residual);
    /* critic2 GAULEG 40 40 on the same WFN. Whole-space closure alone
     * would also pass if narrowing a bracket moved charge between basins. */
    const double ref_N[3] = {9.16582179, 0.417124423, 0.417125463};
    for (int k = 0; k < 3; ++k) {
        CHECK(aim_integrate_atom_adaptive(threaded, w, k, 5e-5, 3e-3, 400000, 0, &a, &ra) == AIM_OK,
              "H2O atom %d", k);
        printf("H2O atom %d: N=%.7f adaptive %.7f\n", k, b[k].N, a.N);
        CHECK(b[k].nuclear_charge == a.nuclear_charge && fabs(b[k].N - a.N) < 1e-4 && fabs(b[k].L - a.L) < 1e-4,
              "H2O atom %d differs", k);
        CHECK(fabs(a.N - ref_N[k]) < 1e-4, "H2O atom %d N=%.9f critic2=%.9f", k, a.N, ref_N[k]);
    }
    aim_wfn_destroy(w);
    return 0;
}

/* a molecule with a maximum in the tail of its basis behind Li: tail electrons in a basin of their own */
static int test_tail(aim_ctx *threaded, const char *name, double n_tail, double tol_tail, int expected_fallback)
{
    aim_wfn *w = load(name);
    CHECK(w, "cannot load %s", name);
    aim_atom_result old[2], b[3];
    aim_basin_report r[3], ra;
    aim_density_basins_report s;
    double sum[4] = {0.0}, flat[28], flat_sum[4];

    /* one attractor per nucleus: every result is written, and the status says that the basins are not converged */
    memset(old, 0, sizeof(old));
    int32_t rc = aim_integrate_basins(threaded, w, 0, old, NULL, sum);
    CHECK(rc == AIM_ERR_CONVERGE && old[0].N > 1.0 && old[1].N > 1.0 &&
              sum[0] == old[0].N + old[1].N - aim_wfn_nelec(w),
          "%s aim_integrate_basins rc=%d", name, rc);
    CHECK(aim_integrate_basins_flat(threaded, w, 0, flat, flat_sum) == AIM_ERR_CONVERGE &&
              flat[0] == old[0].N && flat[14] == old[1].N && flat_sum[0] == sum[0],
          "%s flat results under AIM_ERR_CONVERGE", name);
    aim_atom_result a;
    CHECK(aim_integrate_atom_adaptive(threaded, w, 0, 5e-5, 3e-3, 400000, 0, &a, &ra) == AIM_OK &&
              !ra.converged && ra.n_unconverged_panels > 0,
          "%s adaptive Li converged=%d", name, ra.converged);

    /* Request the same absolute tolerance used to judge the small tail basin; 5e-5 e allowed its NNA estimate to stop
     * at the initial angular mesh, well before this regression's 2e-6 to 2e-5 e reference tolerance. */
    rc = aim_integrate_density_basins(threaded, w, NULL, tol_tail, 400000, 3, b, r, &s);
    const int32_t fell_back = (s.status_flags & AIM_DBAS_FLOW_FALLBACK) != 0;
    CHECK(rc == AIM_OK && s.n_basins == 3 && s.n_nuclear == 2 && s.n_non_nuclear == 1 &&
              s.n_unconverged_basins == 0 && (s.status_flags & ~AIM_DBAS_FLOW_FALLBACK) == 0 &&
              (expected_fallback < 0 || fell_back == expected_fallback),
          "%s density basins rc=%d flags=%d n=%d unconverged=%d", name, rc, s.status_flags, s.n_attractors,
          s.n_unconverged_basins);
    printf("%s: N=%.6f %.6f tail=%.3e residual=%.1e (nuclear partition %.1e) fallback=%d\n", name, b[0].N,
           b[1].N, b[2].N, s.closure_residual, sum[0], fell_back);
    CHECK(b[2].center[2] < -4.0 && fabs(b[2].N - n_tail) < tol_tail && fabs(s.closure_residual) < 1e-4,
          "%s tail basin", name);

    /* The flow alone. Its estimates are embedded-rule differences over the streams that completed, and the basin of the hydrogen
     * (at 5e-6, 128 patches, estimate 5e-7) lacked 5e-5 electrons that no node of either rule saw. The populations must add up
     * to the integral of the density, which the loader computed from the overlap of the orbitals: a flow that misses it by more
     * than its estimates, its tolerance and the density below the cutoff reports no basin converged, and returns the status. */
    {
        aim_basin_flow_options fo = {1e-12, 2e-8, tol_tail, 4096, 1024};
        aim_basin_flow_result fr[3];
        aim_density_basins_report fr_rep;
        memset(fr, 0, sizeof(fr));
        const int32_t frc = aim_integrate_density_basins_flow(threaded, w, NULL, &fo, 3, fr, &fr_rep);
        double err_sum = 0.0;
        int any_converged = 0;
        for (int a = 0; a < fr_rep.n_basins; ++a) {
            err_sum += fr[a].estimated_error[0];
            any_converged = any_converged || fr[a].converged;
        }
        const int closes = fabs(fr_rep.closure_residual) <= err_sum + tol_tail + 1e-8;
        printf("%s: flow alone, rc %d, closure %.3e, sum of the estimates %.3e, %d basins unconverged\n", name, (int)frc,
               fr_rep.closure_residual, err_sum, (int)fr_rep.n_unconverged_basins);
        CHECK(fr_rep.n_basins == 3 && (closes || (frc == AIM_ERR_CONVERGE && !any_converged && fr_rep.n_unconverged_basins == 3 &&
                                                  (fr_rep.status_flags & AIM_DBAS_UNCONVERGED_BASIN) != 0)),
              "%s flow alone: closure %.3e against estimates %.3e is claimed converged (rc %d, %d unconverged)", name,
              fr_rep.closure_residual, err_sum, (int)frc, (int)fr_rep.n_unconverged_basins);
    }
    aim_wfn_destroy(w);
    return 0;
}

static int test_separated(aim_ctx *threaded, const char *name, int natom, int32_t expected)
{
    aim_wfn *w = load(name);
    CHECK(w, "cannot load %s", name);
    aim_atom_result b[3];
    memset(b, 0, sizeof(b));
    aim_density_basins_report s;
    int32_t rc = aim_integrate_density_basins(threaded, w, NULL, 5e-5, 400000, 3, b, NULL, &s);
    CHECK(rc == expected && s.n_basins == natom && s.n_nuclear == natom && s.n_unconverged_basins == 0 &&
              ((s.status_flags & AIM_DBAS_PH_MISMATCH) != 0) == (expected == AIM_ERR_CONVERGE),
          "%s rc=%d flags=%d n=%d euler=%d", name, rc, s.status_flags, s.n_basins, s.search.euler);
    for (int a = 0; a < natom; ++a) CHECK(fabs(b[a].N - 2.0) < 1e-5, "%s basin %d N=%.7f", name, a, b[a].N);
    if (expected == AIM_OK && aim_has_openmp()) {
        aim_ctx *omp = aim_ctx_create(AIM_EXEC_OPENMP, AIM_TEST_THREAD_COUNT);
        CHECK(omp, "OpenMP basin context");
        aim_atom_result omp_basins[3];
        aim_density_basins_report omp_report;
        memset(omp_basins, 0, sizeof(omp_basins));
        int32_t omp_rc = aim_integrate_density_basins(omp, w, NULL, 5e-5, 400000, 3,
                                                       omp_basins, NULL, &omp_report);
        aim_ctx_destroy(omp);
        CHECK(omp_rc == expected && memcmp(omp_basins, b, sizeof(b)) == 0 && omp_report.sum_N == s.sum_N,
              "%s OpenMP basin queue changed the results", name);
    }
    aim_wfn_destroy(w);
    return 0;
}

/* After a pitchfork the default path's flow and its ray fallback have been seen to disagree on the small central basin,
 * the flow claiming convergence for a population 10% or more too low. The default then reports that basin unconverged
 * (AIM_ERR_CONVERGE) instead of choosing; the ray population it writes is correct for these files. Either outcome
 * passes, provided success means a converged, correct central basin and a refusal flags it unconverged. */
static int test_pitchfork(aim_ctx *threaded, const char *name, double n_central, double n_total)
{
    aim_wfn *w = load(name);
    CHECK(w, "cannot load %s", name);
    aim_atom_result b[3], one, whole;
    aim_basin_report rb[3], r1, r2;
    aim_density_basins_report s;
    int32_t rc = aim_integrate_density_basins(threaded, w, NULL, 5e-5, 400000, 3, b, rb, &s);
    CHECK((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && s.n_basins == 3 && (s.status_flags & AIM_DBAS_FLOW_FALLBACK),
          "%s density basins rc=%d flags=%d n=%d", name, rc, s.status_flags, s.n_basins);
    printf("%s: rc=%d central N=%.7f converged=%d total error=%.1e flags=%d\n", name, rc, b[2].N, rb[2].converged,
           s.sum_N - n_total, s.status_flags);
    CHECK((rc == AIM_OK) == (rb[2].converged && !(s.status_flags & AIM_DBAS_UNCONVERGED_BASIN)),
          "%s: rc=%d disagrees with the central basin's converged=%d and flags=%d", name, rc, rb[2].converged,
          s.status_flags);
    /* The model orbitals are not normalized, so the occupations do not give the electron count: n_total is the exact
     * integral of the density of the file, sum of c^2 (pi / 2 alpha)^(3/2) over its one-primitive orbitals. */
    CHECK(fabs(b[2].N - n_central) < 5e-5 && fabs(s.sum_N - n_total) < 1e-4, "%s central basin N=%.7f sum=%.7f", name,
          b[2].N, s.sum_N);
    /* the same maxima handed to the single-basin entry, which uses the default path, and the nuclear partition */
    double att[9];
    for (int a = 0; a < 3; ++a) memcpy(&att[3 * a], b[a].center, sizeof(b[a].center));
    rc = aim_integrate_attractor_basin(threaded, w, 3, att, 2, 5e-5, 400000, &one, &r1);
    CHECK((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && (rc == AIM_OK) == (r1.converged != 0) &&
              fabs(one.N - n_central) < 5e-5,
          "%s attractor basin rc=%d N=%.7f converged=%d", name, rc, one.N, r1.converged);
    CHECK(aim_integrate_atom_adaptive(threaded, w, 2, 5e-5, 3e-3, 400000, 0, &whole, &r2) == AIM_OK &&
              r2.converged && fabs(whole.N - n_central) < 5e-5,
          "%s atom basin N=%.7f converged=%d", name, whole.N, r2.converged);
    aim_wfn_destroy(w);
    return 0;
}

/* Nearer the pitchfork (the three-Gaussian model of the toy_nna files at 3e-5 from it, saddles 0.0036 bohr from the
 * central maximum) the ray fallback's central population is 11% too high and the flow's 14% too low, each marked
 * converged. The default path must not report a wrong population as converged; the reference, 0.003178, comes from an
 * independent trace of the surface. The explicit ray and flow entry points have no such cross-check. */
static int test_pitchfork_near(aim_ctx *threaded)
{
    const double delta = 3e-5, exact = 0.003178;
    double Z[3] = {1.0, 1.0, 1.0}, X[9] = {0.0, 0.0, -2.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0}, occ[3] = {1.0, 1.0, 1.0};
    double alpha[3] = {0.81, 0.81, 0.2025}, C[9] = {0.0}, ortho = 0.0;
    C[0] = 0.425963019;
    C[4] = 0.425963019;
    C[8] = 0.163229491 + 0.163181 * (delta - 0.0003);
    int32_t centre[3] = {0, 1, 2}, type[3] = {1, 1, 1}, repaired = 0, status = 0;
    aim_wfn *w = aim_wfn_create_raw_prims(3, Z, X, 3, centre, type, NULL, alpha, 3, occ, C, NULL, 0, &ortho,
                                              &repaired, &status);
    CHECK(w, "near pitchfork: no wavefunction (status %d)", (int)status);
    aim_atom_result b[3];
    aim_basin_report rb[3];
    aim_density_basins_report s;
    int32_t rc = aim_integrate_density_basins(threaded, w, NULL, 1e-5, 400000, 3, b, rb, &s);
    CHECK((rc == AIM_OK || rc == AIM_ERR_CONVERGE) && s.n_basins == 3, "near pitchfork: rc=%d n=%d", rc,
          s.n_basins);
    printf("near pitchfork: rc=%d central N=%.7f (reference %.6f) converged=%d flags=%d\n", rc, b[2].N, exact,
           rb[2].converged, s.status_flags);
    CHECK(!(rb[2].converged && fabs(b[2].N - exact) > 3e-5), "near pitchfork: wrong central N=%.7f reported converged",
          b[2].N);
    CHECK((rc == AIM_OK) == (rb[2].converged && !(s.status_flags & AIM_DBAS_UNCONVERGED_BASIN)),
          "near pitchfork: rc=%d disagrees with converged=%d", rc, rb[2].converged);
    aim_wfn_destroy(w);
    return 0;
}

/* The flow alone, at its default options, on two linear molecules whose populations were computed without aim: Gauss
 * quadrature in cylindrical coordinates between the separatrices traced from the bond saddles.
 * LiF, RHF/6-31G(d,p), has a ring of density minima behind the lithium (radius 2.067 bohr, two positive eigenvalues of the
 * Hessian and a zero along the ring), on which a whole neighbourhood of flow lines ends. While such a line counted as
 * failed its electrons were left out, and the populations summed to 9.16 of 12. The reference does not separate the
 * diffuse region beyond the ring, hence the bound of 1e-3 on F.
 * C2H2, RHF/6-31G(d,p), has a carbon with bond paths in opposite directions, one at either pole of the angular chart (and a
 * maximum at the midpoint of the C-C bond, a property of this wavefunction). With nodes clustered at one pole the error
 * estimate stayed near 6e-3 however many patches were spent. */
static int test_flow_linear(aim_ctx *threaded, const char *name, int n, const double *z, const double *pop, const double *tol,
                            int32_t max_patches)
{
    aim_wfn *w = load(name);
    CHECK(w, "cannot load %s", name);
    aim_basin_flow_options fo = {0};
    aim_basin_flow_result fr[8];
    aim_density_basins_report rep;
    memset(fr, 0, sizeof(fr));
    const int32_t rc = aim_integrate_density_basins_flow(threaded, w, NULL, &fo, 8, fr, &rep);
    printf("%s: flow rc=%d closure %.3e\n", name, (int)rc, rep.closure_residual);
    CHECK(rc == AIM_OK && rep.n_basins == n && rep.n_unconverged_basins == 0 && fabs(rep.closure_residual) < 5e-4,
          "%s flow: rc=%d n=%d unconverged=%d closure=%.3e", name, (int)rc, (int)rep.n_basins,
          (int)rep.n_unconverged_basins, rep.closure_residual);
    for (int a = 0; a < n; ++a) {
        int found = 0;
        for (int b = 0; b < n; ++b) {
            if (fabs(fr[a].attractor_xyz[2] - z[b]) > 0.1) continue;
            found = 1;
            printf("  z=%.3f N=%.6f (reference %.6f) patches=%d failed=%d\n", z[b], fr[a].N, pop[b],
                   (int)fr[a].n_angular_patches, (int)fr[a].n_failed_streams);
            CHECK(fabs(fr[a].N - pop[b]) < tol[b] && fr[a].n_failed_streams == 0 && fr[a].n_angular_patches <= max_patches,
                  "%s basin at %.3f: N=%.6f, reference %.6f, %d patches, %d failed lines", name, z[b], fr[a].N, pop[b],
                  (int)fr[a].n_angular_patches, (int)fr[a].n_failed_streams);
        }
        CHECK(found, "%s: no reference for the basin at z=%.3f", name, fr[a].attractor_xyz[2]);
    }
    aim_wfn_destroy(w);
    return 0;
}

static int test_flow_ring_lif(aim_ctx *threaded)
{
    static const double z[3] = {0.0, 2.9555, -7.097}, pop[3] = {2.05323, 9.94622, 5.5e-4}, tol[3] = {1e-3, 1e-3, 5e-5};
    return test_flow_linear(threaded, "lif_rhf_631gdp.wfx", 3, z, pop, tol, 1024);
}

static int test_flow_two_poles_c2h2(aim_ctx *threaded)
{
    static const double z[5] = {1.1363, -1.1363, 3.096, -3.096, 0.0};
    static const double pop[5] = {5.359146, 5.359146, 0.872421, 0.872421, 1.536866}, tol[5] = {1e-4, 1e-4, 1e-4, 1e-4, 1e-4};
    return test_flow_linear(threaded, "c2h2_rhf_631gdp.wfx", 5, z, pop, tol, 256);
}

/* With no argument every case runs in turn; with the name of a case only that one runs, which is how CTest runs them. */
int main(int argc, char **argv)
{
    /* a real size: the C runtime of MSVC stops the program (0xC0000409) for _IOLBF with size 0 */
    (void)setvbuf(stdout, NULL, _IOLBF, BUFSIZ);
    const char *only = argc > 1 ? argv[1] : NULL;
    aim_ctx *other = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT_ALT);
    aim_ctx *threaded = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(other && threaded, "context");
    int rc = 0, ran = 0;
#define CASE(label, call)                                                \
    do {                                                                 \
        if (rc == 0 && (only == NULL || strcmp(only, (label)) == 0)) {   \
            ++ran;                                                       \
            rc = (call);                                                 \
        }                                                                \
    } while (0)
    CASE("lih_grazing_ray", test_lih_grazing_ray());
    CASE("li2", test_li2(other, threaded));
    CASE("h2o", test_h2o(threaded));
    CASE("pitchfork_0.0003", test_pitchfork(threaded, "toy_nna_0.0003.wfx", 0.010062, 1.5556248));
    CASE("pitchfork_0.002", test_pitchfork(threaded, "toy_nna_0.002.wfx", 0.025977, 1.5575830));
    CASE("pitchfork_near", test_pitchfork_near(threaded));
    CASE("tail_lif_631gd", test_tail(threaded, "lif_rhf_631gd.wfx", 5.5e-4, 2e-5, 0));
    CASE("tail_lih_631gs", test_tail(threaded, "lih_rhf_631gs.wfx", 8.84e-5, 5e-6, -1));
    CASE("tail_lih_def2tzvp", test_tail(threaded, "lih_rhf_def2tzvp.wfx", 1.71e-5, 2e-6, -1));
    CASE("flow_ring_lif", test_flow_ring_lif(threaded));
    CASE("flow_two_poles_c2h2", test_flow_two_poles_c2h2(threaded));
    CASE("separated_he2_8bohr", test_separated(threaded, "he2_8bohr_631g.wfx", 2, AIM_OK));
    /* far apart the search finds no bond point, and the status says so */
    CASE("separated_he2_34bohr", test_separated(threaded, "he2_34bohr_631g.wfx", 2, AIM_ERR_CONVERGE));
    CASE("separated_he3_far", test_separated(threaded, "he3_far_631g.wfx", 3, AIM_ERR_CONVERGE));
#undef CASE
    aim_ctx_destroy(other);
    aim_ctx_destroy(threaded);
    CHECK(ran > 0, "no case named %s", only);
    if (rc == 0) printf("PASS: density basins of the searched maxima (%s)\n", only ? only : "every case");
    return rc;
}
