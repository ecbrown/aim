/*
 * test_gasscf_many_dets.c - A CAS of more determinants than the old cap of the GASSCF solver
 *
 * The solver enumerates the determinants of a CAS under a cap (AIM_GAS_MAX_DETS in src/aim_gasscf.c): 4096 until 1.1.1 and 8192 from it,
 * for the complete pi space of [8]annulene, CAS(8,8), which has 4900 determinants. Two cases (the argument):
 *
 *  ci       the CI solvers on model Hamiltonians of 8 orbitals and 4 + 4 electrons, 4900 determinants: (a) the open Hubbard chain of 8
 *           sites, t = 1, U = 4, against the exact energy of the FCI of PySCF (-4.235806999130, a script outside the repository);
 *           (b) random integrals that vanish unless the product of the irreps of their four orbitals is the totally symmetric one,
 *           8 irreps, where the blocked CI (sectors of about 600 determinants) and the full-space Davidson solver of 4900 must give
 *           one energy and one vector; (c) the cap: 9 orbitals and 5 + 5 electrons, 15876 determinants, is refused by name
 *           (status AIM_ERR_RANGE), through the CI solvers and through the joint GASSCF solver of a molecule, CAS(10,9) of methane;
 *  methane  the joint GASSCF solver on the complete valence space of Td methane in STO-3G at a stretched C-H distance, CAS(8,8),
 *           4900 determinants, with the minimum certificate, against the CASSCF(8,8) of PySCF of the same geometry and basis
 *           (E = -39.5683336529 Ha, converged to the orbital gradient 1e-7) and its natural occupations.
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

#define ANGSTROM AIM_BOHR_TO_ANGSTROM   /* the library constant: a_0 in angstrom (CODATA 2022) */

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

static uint64_t rng_state = 88172645463325252ull;
static double rng_unit(void)
{
    rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17;
    return (double)(rng_state >> 11) / 9007199254740992.0 - 0.5; /* (-0.5, 0.5) */
}

static void eri_set8(double *eri, int32_t na, int32_t t, int32_t u, int32_t v, int32_t w, double x)
{
    const size_t n = (size_t)na;
#define ERI(a, b, c, d) eri[(((size_t)(a) * n + (size_t)(b)) * n + (size_t)(c)) * n + (size_t)(d)]
    ERI(t, u, v, w) = ERI(u, t, v, w) = ERI(t, u, w, v) = ERI(u, t, w, v) = x;
    ERI(v, w, t, u) = ERI(w, v, t, u) = ERI(v, w, u, t) = ERI(w, v, u, t) = x;
#undef ERI
}

static int run_ci(void)
{
    const int32_t na = 8;
    const size_t nh = (size_t)na * (size_t)na;
    double *h = (double *)calloc(nh, sizeof(double)), *eri = (double *)calloc(nh * nh, sizeof(double));
    double *cb = (double *)calloc(8192, sizeof(double)), *cf = (double *)calloc(8192, sizeof(double));
    CHECK(h && eri && cb && cf, "memory");
    int32_t info[4] = {0, 0, 0, 0};
    double eb = 0.0, ef = 0.0;

    /* (a) the open Hubbard chain: H = -t sum (a+_i a_i+1 + h.c.) + U sum n_i,alpha n_i,beta, in chemist notation (ii|ii) = U */
    int32_t label[AIM_GASSCF_MAX_ACT_ORBITALS] = {0};
    for (int32_t i = 0; i + 1 < na; ++i) h[(size_t)i * (size_t)na + (size_t)(i + 1)] = h[(size_t)(i + 1) * (size_t)na + (size_t)i] = -1.0;
    for (int32_t i = 0; i < na; ++i) eri_set8(eri, na, i, i, i, i, 4.0);
    const double e_hubbard = -4.235806999130;
    /* the probe returns the energies of its second solve, at the Hamiltonian scaled by 1 + 1e-3 (the macro-iteration's next step) */
    const double e_scaled = 1.001 * e_hubbard;
    CHECK(aim_gasscf_ci_probe(na, 4, 4, label, 1, h, eri, info, &eb, &ef, cb, cf) == AIM_OK, "the Hubbard chain: the probe failed");
    printf("8-site Hubbard chain, U = 4: %d determinants, E = %.12f (PySCF FCI %.12f, scaled by 1.001: %.12f)\n", (int)info[3], ef, e_hubbard,
           e_scaled);
    CHECK(info[3] == 4900 && info[3] > 4096, "determinants: %d, not 4900", (int)info[3]);
    CHECK(fabs(ef - e_scaled) < 1e-9 && fabs(eb - ef) < 1e-12, "the Hubbard chain: %.12f against %.12f", ef, e_scaled);

    /* (b) random integrals of 8 irreps (orbital t in irrep t): the blocked CI against the full-space CI, 4900 determinants */
    for (int trial = 0; trial < 3; ++trial) {
        memset(h, 0, nh * sizeof(double));
        memset(eri, 0, nh * nh * sizeof(double));
        for (int32_t t = 0; t < na; ++t) label[t] = t;
        for (int32_t t = 0; t < na; ++t) h[(size_t)t * (size_t)na + (size_t)t] = -2.0 + 0.45 * (double)t + 0.1 * rng_unit();
        for (int32_t t = 0; t < na; ++t) for (int32_t u = 0; u < na; ++u) for (int32_t v = 0; v < na; ++v) for (int32_t w = 0; w < na; ++w) {
            if ((label[t] ^ label[u] ^ label[v] ^ label[w]) != 0) continue;
            double x = 0.12 * rng_unit();
            if (t == u && v == w) x += 0.35;
            eri_set8(eri, na, t, u, v, w, x);
        }
        for (int32_t t = 0; t < na; ++t) for (int32_t u = 0; u < na; ++u) for (int32_t v = 0; v < na; ++v) for (int32_t w = 0; w < na; ++w) {
            if ((label[t] ^ label[u] ^ label[v] ^ label[w]) != 0) continue;
            const size_t n = (size_t)na;
            eri_set8(eri, na, t, u, v, w, eri[(((size_t)t * n + (size_t)u) * n + (size_t)v) * n + (size_t)w]);
        }
        memset(info, 0, sizeof(info));
        CHECK(aim_gasscf_ci_probe(na, 4, 4, label, 8, h, eri, info, &eb, &ef, cb, cf) == AIM_OK, "random model %d: the probe failed", trial);
        double ov = 0.0;
        for (int32_t i = 0; i < info[3]; ++i) ov += cb[i] * cf[i];
        printf("random model %d (8 irreps): %d determinants, blocked %.12f, full %.12f, blocked to the end %d, vectors overlap %.12f\n", trial,
               (int)info[3], eb, ef, (int)info[0], fabs(ov));
        CHECK(info[3] == 4900, "determinants: %d, not 4900", (int)info[3]);
        CHECK(fabs(eb - ef) <= 1e-9, "random model %d: blocked %.12f, full %.12f", trial, eb, ef);
        if (info[0]) CHECK(fabs(ov) >= 1.0 - 1e-8, "random model %d: the vectors overlap by %.12f", trial, fabs(ov));
    }
    free(h); free(eri); free(cb); free(cf);

    /* (c) the cap: C(9,5)^2 = 15876 determinants are refused by name, by the CI solvers and by the joint solver */
    {
        const size_t n9 = 9, h9n = n9 * n9, e9n = h9n * h9n;
        double *h9 = (double *)calloc(h9n, sizeof(double)), *e9 = (double *)calloc(e9n, sizeof(double));
        double c1[8], c2[8];
        CHECK(h9 && e9, "memory");
        int32_t lab9[AIM_GASSCF_MAX_ACT_ORBITALS] = {0};
        memset(info, 0, sizeof(info));
        const int32_t rc = aim_gasscf_ci_probe(9, 5, 5, lab9, 1, h9, e9, info, &eb, &ef, c1, c2);
        printf("9 orbitals, 5 + 5 electrons, 15876 determinants: status %d\n", (int)rc);
        CHECK(rc == AIM_ERR_RANGE, "the CI solvers must refuse 15876 determinants by name (status %d)", (int)rc);
        free(h9); free(e9);
    }
    {
        const double a = (1.50 / ANGSTROM) / sqrt(3.0);
        const double Z[5] = {6.0, 1.0, 1.0, 1.0, 1.0};
        const double xyz[15] = {0.0, 0.0, 0.0, a, a, a, a, -a, -a, -a, a, -a, -a, -a, a};
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx, "context");
        double e_seed = 0.0;
        aim_wfn *seed = aim_wfn_from_geometry_basis(ctx, 5, Z, xyz, 0, 1, "sto-3g", &e_seed);
        CHECK(seed, "RHF seed of methane: %s", aim_last_error_detail());
        aim_gasscf_spec big;
        memset(&big, 0, sizeof(big));
        big.multiplicity = 1;
        big.n_gas = 1;
        big.gas_norb[0] = 9;
        big.cum_min[0] = big.cum_max[0] = 10;
        big.max_iterations = 5;
        big.grad_tol = 1e-7;
        aim_gasscf_solve_report brep;
        memset(&brep, 0, sizeof(brep));
        aim_wfn *wb = aim_wfn_run_gasscf(ctx, seed, &big, &brep);
        printf("GASSCF CAS(10,9) of methane, 15876 determinants: %s (status %d: %s)\n", wb ? "returned" : "refused", (int)brep.status, brep.detail);
        CHECK(wb == NULL && brep.status == AIM_ERR_RANGE && strstr(brep.detail, "determinant enumeration") != NULL,
              "CAS(10,9) must be refused by name above the cap of 8192 determinants: status %d, %s", (int)brep.status, brep.detail);
        if (wb) aim_wfn_destroy(wb);
        aim_wfn_destroy(seed);
        aim_ctx_destroy(ctx);
    }
    printf("PASS: ci\n");
    return 0;
}

static int run_methane(void)
{
    /* Td methane, C-H 1.50 Angstrom: the hydrogens on the alternate corners of a cube */
    const double a = (1.50 / ANGSTROM) / sqrt(3.0);
    const double Z[5] = {6.0, 1.0, 1.0, 1.0, 1.0};
    const double xyz[15] = {0.0, 0.0, 0.0, a, a, a, a, -a, -a, -a, a, -a, -a, -a, a};
    const double e_rhf_ref = -39.3984854749, e_cas_ref = -39.5683336529;
    const double occ_ref[8] = {1.952624, 1.909055, 1.909055, 1.909055, 0.094133, 0.075359, 0.075359, 0.075359};

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx, "context");
    double e_seed = 0.0;
    aim_wfn *seed = aim_wfn_from_geometry_basis(ctx, 5, Z, xyz, 0, 1, "sto-3g", &e_seed);
    CHECK(seed, "RHF seed of methane: %s", aim_last_error_detail());
    printf("methane C-H 1.50 A, STO-3G: RHF E = %.10f Ha (PySCF %.10f)\n", e_seed, e_rhf_ref);
    CHECK(fabs(e_seed - e_rhf_ref) < 1e-6, "RHF energy %.10f against %.10f", e_seed, e_rhf_ref);

    /* the complete valence space: the core orbital inactive, the eight others active, 8 electrons */
    aim_gasscf_spec spec;
    memset(&spec, 0, sizeof(spec));
    spec.multiplicity = 1;
    spec.n_inactive = 1;
    spec.n_gas = 1;
    spec.gas_norb[0] = 8;
    spec.cum_min[0] = spec.cum_max[0] = 8;
    spec.max_iterations = 200;
    spec.grad_tol = 1e-7;
    aim_gasscf_solve_report rep;
    memset(&rep, 0, sizeof(rep));
    aim_wfn *w = aim_wfn_run_gasscf(ctx, seed, &spec, &rep);
    printf("GASSCF CAS(%d,%d), %d determinants: E = %.10f Ha (PySCF %.10f), %d iterations, gradient %.2e\n", (int)rep.n_active_elec,
           (int)rep.n_active_orb, (int)rep.n_det, rep.total_energy_ha, e_cas_ref, (int)rep.iterations, rep.orbital_grad_max);
    printf("  %s\n", rep.sym_constraint);
    CHECK(w && rep.status == AIM_OK && rep.converged, "CAS(8,8) of methane: status %d, %s", (int)rep.status, rep.detail);
    CHECK(rep.n_det == 4900, "the determinants of CAS(8,8): %d, not 4900", (int)rep.n_det);
    CHECK(rep.orbital_grad_max <= spec.grad_tol, "orbital gradient %.3e above %.1e", rep.orbital_grad_max, spec.grad_tol);
    CHECK(fabs(rep.s2_expectation) < 1e-8, "singlet: <S^2> = %.3e", rep.s2_expectation);
    CHECK(fabs(rep.total_energy_ha - e_cas_ref) < 5e-7, "CASSCF energy %.10f against PySCF %.10f", rep.total_energy_ha, e_cas_ref);
    CHECK(rep.sym_constrained && strcmp(rep.sym_group, "Td") == 0, "the solve is constrained to the group of the nuclei, Td, not %s", rep.sym_group);
    CHECK(w->n_no == rep.n_inactive + rep.n_active_orb, "natural orbitals: %d", (int)w->n_no);
    printf("  active natural occupations:");
    for (int i = 0; i < 8; ++i) {
        const double n = w->no_occ[rep.n_inactive + i];
        printf(" %.6f", n);
        CHECK(fabs(n - occ_ref[i]) < 1e-5, "natural occupation %d: %.6f against PySCF %.6f", i, n, occ_ref[i]);
    }
    printf("\n");
    aim_wfn_destroy(w);
    aim_wfn_destroy(seed);
    aim_ctx_destroy(ctx);
    printf("PASS: methane\n");
    return 0;
}

int main(int argc, char **argv)
{
    setvbuf(stdout, NULL, _IOLBF, 0);   /* the solve takes a long time: the log follows it */
    if (argc != 2) {
        fprintf(stderr, "usage: %s ci|methane\n", argv[0]);
        return 2;
    }
    if (strcmp(argv[1], "ci") == 0) return run_ci();
    if (strcmp(argv[1], "methane") == 0) return run_methane();
    fprintf(stderr, "unknown case %s\n", argv[1]);
    return 2;
}
