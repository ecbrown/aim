/*
 * test_gasscf_sym.c -- the point group in aim's own GASSCF (src/aim_gasscf_sym.c, src/aim_gasscf.c)
 *
 * Each case runs the GASSCF of aim_wfn_run_gasscf from one seed (the C1 SCF of the molecule) twice, with
 * `sym.mode = auto` and `off`, so that the runs differ in the GASSCF alone, and requires
 *   - the energies to agree to 1e-10, the natural occupations and the AO density matrices to 1e-8, and <S^2> to the
 *     spin purity of the run; the active 1-RDM and 2-RDM of the two runs, the 2-RDM of one rotated into the active orbitals of
 *     the other by V = C_sym^t S C_c1 (unitary when they span the same active space, which is the test of that) to agree to 1e-8,
 *   - the run in `off` and in `report` to be the plain build (no reduced pass), and the two to be the same bits,
 *   - the group of the integrals: its label and order, and the first reduced pass to agree with explicit integrals,
 *   - the Fock passes (the core Fock operators and the seed, built from the inactive and the active density) to evaluate
 *     fewer shell quartets, counted by the build against the quartets the same passes evaluate in C1,
 *   - a reduced pass of the density matrices of the converged state to equal the plain build to 1e-11, the same bits at one
 *     thread and at the configured count, and a density that the group does not leave invariant to be built in C1,
 *   - the orbitals labelled by the irreps of an Abelian subgroup of D2h (the labels of the active orbitals are the ones the
 *     case expects, U of the elements diagonal to 1e-10 in the adapted basis, the same group certified on the density of the
 *     final wavefunction by the sampling certificate of aim_sym.c), the active integrals (tu|vw) and h_tu that the labels say
 *     are zero to be exactly zero in the state and no larger than 1e-9 in an explicit C1 evaluation at its orbitals, and the
 *     allowed ones to equal that evaluation to 1e-11,
 *   - the Coulomb matrices of the pair densities of the active orbitals of every class (the irrep of the product) to equal the
 *     plain pass to 1e-11 with one quartet per orbit of the Abelian group,
 *   - the orbital rotations of the macro-iteration restricted to orbitals of the same irrep: the gradient between orbitals of
 *     different irreps that they leave out is zero (1e-9), the orbitals keep their irreps to rounding to the end of the run
 *     (U diagonal to 1e-11, the second adaptation changes nothing, the integrals that the labels make zero are zero in an
 *     explicit evaluation at the final orbitals to 1e-11), and every Fock and every pair pass of the run uses the group,
 *     where the C1 step lets the symmetry-breaking noise of rounding grow tenfold per macro-iteration until the densities
 *     are no longer invariant to 1e-9 and the passes fall back to C1,
 *   - the CI in the determinants of one irrep: the dimensions of the sectors add up to the GAS space, the state of the run
 *     (energy and vector, which has no weight outside its sector) to be the ground state of the full space at the integrals
 *     it holds, to 1e-10, and the irrep of the state to be the one the full-space solver finds (the lowest root, or the
 *     irrep of the lowest-diagonal determinant when the space is above the dense solver); a spatially degenerate state (the
 *     2Pi of OH, two sectors with the same lowest root) to end the blocking and keep the full-space CI.
 * Cases beyond the molecules of the table: a seed that carries the noise of its convergence (loaded from a host that is symmetric to
 * its SCF convergence), the two GAS spaces of methane (Td, whose t2 triplets the Abelian subgroup D2 resolves), and the default
 * active space of CH3 where only the plane of the molecule closes the spaces.
 * The macro-iteration of the GASSCF is the diagonal-Hessian step of aim_gasscf.c, which does not converge these small
 * active spaces within a few hundred iterations (water CAS(4,4) is at an orbital gradient of 1e-2 after 400); the cases
 * therefore compare the runs at a fixed number of macro-iterations, the same iterates, not at convergence. Each case
 * prints a line of the table that the report of the item quotes.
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
#include <time.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

typedef struct mol {
    char             name[32];
    int32_t          n;
    double           Z[64];
    double           xyz[192];
    int32_t          charge, mult;
    aim_gasscf_spec  spec;
    int32_t          iterations;     /* macro-iterations of the comparison */
    const char      *label;          /* the group of the integrals */
    int32_t          order;          /* its order */
    double           min_reduction;  /* of the two-density passes, against C1 */
    int32_t          same_path;      /* the C1 iteration is not chaotic for this case: the runs must follow the same iterates */
    const char      *abelian;        /* the Abelian subgroup of the labels */
    int32_t          order_abelian;
    const char      *has_labels;     /* irreps (space separated) that the active orbitals must include */
    int32_t          expect_blocked; /* the CI is solved by irrep to the end */
    int32_t          expect_reduction; /* the passes use a group that moves shells (0: only an operation that moves none is left) */
    double           seed_noise;     /* amplitude of symmetry-breaking noise added to the seed orbitals (0: none) */
    double           e_tol;          /* the energies of the two runs agree to this */
    int32_t          plain_passes;   /* Fock passes that are plain C1 ones: the seed's own, whose density has the noise of its SCF */
} mol;

static double wall_s(void)
{
    struct timespec t;
    if (timespec_get(&t, TIME_UTC) != TIME_UTC) return 0.0;
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static void add_atom(mol *m, double z, double x, double y, double zc)
{
    m->Z[m->n] = z;
    m->xyz[3 * m->n + 0] = x;
    m->xyz[3 * m->n + 1] = y;
    m->xyz[3 * m->n + 2] = zc;
    ++m->n;
}

static void cas(mol *m, int32_t n_inactive, int32_t n_orb, int32_t n_elec)
{
    m->spec.n_inactive = n_inactive;
    m->spec.n_gas = 1;
    m->spec.gas_norb[0] = n_orb;
    m->spec.cum_min[0] = m->spec.cum_max[0] = n_elec;
}

static int build_mol(mol *m, const char *name)
{
    memset(m, 0, sizeof(*m));
    snprintf(m->name, sizeof(m->name), "%s", name);
    m->mult = 1;
    m->spec.n_inactive = -1;
    m->spec.grad_tol = 1e-9; /* the runs are compared at a fixed number of macro-iterations, not stopped at a gradient */
    m->min_reduction = 1.0;
    m->same_path = 1;
    m->expect_blocked = 1;
    m->expect_reduction = 1;
    m->e_tol = 1e-10;
    if (strcmp(name, "water") == 0) {
        /* r(OH) = 1.81 bohr, 104.5 degrees; CAS(4,4) on 3 doubly occupied orbitals */
        const double hx = 1.81 * 0.7922, hz = -1.81 * 0.6103;
        add_atom(m, 8.0, 0.0, 0.0, 0.2);
        add_atom(m, 1.0, hx, 0.0, 0.2 + hz);
        add_atom(m, 1.0, -hx, 0.0, 0.2 + hz);
        /* CAS(6,6) on 2 doubly occupied orbitals (the SCF of this basis occupies 4 a1 and 1 b orbital: the active space has
         * orbitals of both) */
        cas(m, 2, 6, 6);
        m->iterations = 12; m->label = "C2v"; m->order = 4; m->min_reduction = 1.3;
        m->abelian = "C2v"; m->order_abelian = 4; m->has_labels = "A1 B1";
    } else if (strcmp(name, "ethylene") == 0) {
        /* the pi space: CAS(2,4) holds the pi (B3u, the p orbitals perpendicular to the molecular plane) and the pi* (B2g) */
        add_atom(m, 6.0, 0.0, 0.0, 1.2565);
        add_atom(m, 6.0, 0.0, 0.0, -1.2565);
        add_atom(m, 1.0, 0.0, 1.7437, 2.3205);
        add_atom(m, 1.0, 0.0, -1.7437, 2.3205);
        add_atom(m, 1.0, 0.0, 1.7437, -2.3205);
        add_atom(m, 1.0, 0.0, -1.7437, -2.3205);
        cas(m, 7, 4, 2);
        m->iterations = 3; m->label = "D2h"; m->order = 8; m->min_reduction = 3.5;
        m->abelian = "D2h"; m->order_abelian = 8; m->has_labels = "B3u B2g";
    } else if (strcmp(name, "n2") == 0 || strcmp(name, "n2_66") == 0) {
        /* the pi space CAS(4,4): the degenerate pi_u pair and its pi_g partners, 5 doubly occupied orbitals below. The
         * gradient is small from the start, so the steps are not clipped and the iteration does not depend on the
         * orientation of the pairs. n2_66, CAS(6,6) with the sigma pair, is a chaotic iteration of the diagonal Hessian (the
         * energy rises at the second macro-iteration, and a 1e-13 change of the first Fock operator changes it by 4e-4):
         * the runs there are compared at the same orbitals, not along the iteration */
        add_atom(m, 7.0, 0.0, 0.0, -1.04);
        add_atom(m, 7.0, 0.0, 0.0, 1.04);
        if (strcmp(name, "n2") == 0) { cas(m, 5, 4, 4); m->iterations = 5; }
        else { cas(m, 4, 6, 6); m->iterations = 6; m->same_path = 0; }
        m->label = "Dinfh"; m->order = 32; m->min_reduction = 1.5;
        if (strcmp(name, "n2") == 0) { m->abelian = "D2h"; m->order_abelian = 8; m->has_labels = "B3u B2u"; }
        else { m->abelian = "C2h"; m->order_abelian = 4; } /* the active space cuts the pi_g pair: only C2h leaves it closed */
    } else if (strcmp(name, "o2") == 0) {
        /* the triplet, CAS(6,6): pi_u^4 pi_g^2. The optimizer, run to its gradient, leaves the seed and the two runs end in different
         * stationary points (the C1 run 23 mEh lower than the run that keeps the group: the symmetric one is a saddle of the energy for
         * the symmetry-breaking rotations, which only the C1 run can take); they are compared along the first iterations */
        add_atom(m, 8.0, 0.0, 0.0, -1.14);
        add_atom(m, 8.0, 0.0, 0.0, 1.14);
        m->mult = 3;
        m->spec.multiplicity = 3;
        cas(m, 5, 6, 6);
        m->iterations = 6;
        m->label = "Dinfh"; m->order = 32; m->min_reduction = 1.5;
        m->abelian = "C2h"; m->order_abelian = 4; m->has_labels = "Ag Bu"; /* the active space cuts a pair: only C2h leaves it closed */
    } else if (strcmp(name, "ch2") == 0) {
        /* the triplet (3B1) at 134 degrees, CAS(6,6) on the 1a1 core: the sp2 lone pair, the two CH bonds, their partners */
        const double r = 2.04, a = 134.0 * 3.14159265358979323846 / 360.0;
        add_atom(m, 6.0, 0.0, 0.0, 0.0);
        add_atom(m, 1.0, r * sin(a), 0.0, r * cos(a));
        add_atom(m, 1.0, -r * sin(a), 0.0, r * cos(a));
        m->mult = 3;
        m->spec.multiplicity = 3;
        cas(m, 1, 6, 6);
        m->iterations = 6; m->label = "C2v"; m->order = 4; m->min_reduction = 1.3;
        m->abelian = "C2v"; m->order_abelian = 4; m->has_labels = "A1 B1";
    } else if (strcmp(name, "ethylene_noisy") == 0) {
        /* the pi space of ethylene from orbitals with the noise of a host SCF stopped on a gradient: 1e-8 in every coefficient,
         * within the state tolerance (1e-6, ten times the convergence the seed declares); the adaptation removes it and the C1 run
         * keeps it, which the macro-iteration amplifies tenfold per step in the symmetry-breaking directions */
        add_atom(m, 6.0, 0.0, 0.0, 1.2565);
        add_atom(m, 6.0, 0.0, 0.0, -1.2565);
        add_atom(m, 1.0, 0.0, 1.7437, 2.3205);
        add_atom(m, 1.0, 0.0, -1.7437, 2.3205);
        add_atom(m, 1.0, 0.0, 1.7437, -2.3205);
        add_atom(m, 1.0, 0.0, -1.7437, -2.3205);
        cas(m, 7, 4, 2);
        m->seed_noise = 1e-8;
        m->plain_passes = 2;
        m->e_tol = 1e-9;
        /* the two passes of the seed (its Fock operator and the exchange of the IVO ranking) are built from the noisy densities,
         * which are not invariant to 1e-9, before the orbitals are adapted: those two are plain */
        m->iterations = 2; m->label = "D2h"; m->order = 8; m->min_reduction = 2.0;
        m->abelian = "D2h"; m->order_abelian = 8; m->has_labels = "B3u B2g";
    } else if (strcmp(name, "methane_ras") == 0) {
        /* two GAS spaces, 2a1 and 1t2 against a1* and the three t2*: the Td group, whose Abelian subgroup D2 splits each t2
         * triplet into B1, B2 and B3, and an orientation of the triplets that the seed chooses by rounding: the step of the
         * macro-iteration is not covariant, so the runs are not compared along the iteration */
        const double a = 2.05 / sqrt(3.0);
        add_atom(m, 6.0, 0.0, 0.0, 0.0);
        add_atom(m, 1.0, a, a, a);
        add_atom(m, 1.0, a, -a, -a);
        add_atom(m, 1.0, -a, a, -a);
        add_atom(m, 1.0, -a, -a, a);
        m->spec.n_inactive = 1;
        m->spec.n_gas = 2;
        m->spec.gas_norb[0] = 4; m->spec.cum_min[0] = 6; m->spec.cum_max[0] = 8;
        m->spec.gas_norb[1] = 4; m->spec.cum_min[1] = 8; m->spec.cum_max[1] = 8;
        m->iterations = 3; m->label = "Td"; m->order = 24; m->min_reduction = 3.0; m->same_path = 0;
        m->abelian = "D2"; m->order_abelian = 4; m->has_labels = "A B1 B2 B3";
    } else if (strcmp(name, "ch3_default") == 0) {
        /* the default active space of the doublet CH3: the core 1s is inactive, three valence sigma orbitals (GAS 1), the SOMO (GAS 2)
         * and five correlating virtuals (GAS 3), the five from the exchange with the valence orbitals, whole degenerate sets (the
         * fourth and fifth are an e' pair that a count of four would cut). The spaces are closed under D3h, whose largest Abelian
         * subgroup, C2v, labels the orbitals; the first iterations are compared, and ch3_converged runs the default to its gradient */
        const double r = 2.040;
        add_atom(m, 6.0, 0.0, 0.0, 0.0);
        add_atom(m, 1.0, r, 0.0, 0.0);
        add_atom(m, 1.0, -0.5 * r, 0.8660254037844386 * r, 0.0);
        add_atom(m, 1.0, -0.5 * r, -0.8660254037844386 * r, 0.0);
        m->mult = 2;
        /* the steps of the first iterations are clipped (the largest rotation is bounded, and the damping is element by element), which
         * depends on the orientation of the e' pairs inside their spaces: the runs are compared at the same orbitals, not along the path */
        m->iterations = 6; m->label = "D3h"; m->order = 12; m->min_reduction = 1.5; m->same_path = 0; m->plain_passes = 2;
        m->abelian = "C2v"; m->order_abelian = 4; m->has_labels = "A1 A2 B1 B2";
    } else if (strcmp(name, "oh_pi") == 0) {
        /* the 2Pi of OH, CAS(3,3): the active space holds one component of the pi pair and the pair of the inactive one is
         * not closed under the mirrors of the axis; only the half turn about the axis is left, which moves no shell: the passes
         * are the plain ones, the labels (A, B of C2) and the sectors are used, and the state is a member of a degenerate pair */
        add_atom(m, 8.0, 0.0, 0.0, 0.0);
        add_atom(m, 1.0, 0.0, 0.0, 1.832);
        m->mult = 2;
        m->spec.multiplicity = 2;
        cas(m, 3, 3, 3);
        m->iterations = 4; m->label = "Cinfv"; m->order = 16; m->min_reduction = 1.0; m->same_path = 1; m->expect_reduction = 0;
        m->abelian = "C2"; m->order_abelian = 2; m->has_labels = "A B";
    } else {
        return 0;
    }
    if (m->iterations > 0) { m->spec.max_iterations = m->iterations; m->spec.accept_unconverged = 1; }
    else m->spec.grad_tol = 0.0; /* the defaults of the library */
    return 1;
}

typedef struct run {
    aim_wfn *w;
    double   t;
    aim_gasscf_solve_report rep;
} run;

static aim_wfn *make_seed(const mol *m)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return NULL;
    aim_wfn *w = NULL;
    if (aim_ctx_set_param_str(ctx, "sym.mode", "off", NULL, 0) == AIM_OK) {
        double e = 0.0;
        w = aim_wfn_from_geometry(ctx, m->n, m->Z, m->xyz, m->charge, m->mult, &e);
    }
    aim_ctx_destroy(ctx);
    return w;
}

/* symmetry-breaking noise of amplitude amp in every coefficient of the occupied orbitals of a wavefunction, which are made orthonormal
 * again (Gram-Schmidt in the S metric): what the orbitals of a host that stopped on a gradient carry */
static int perturb_seed(aim_wfn *w, double amp)
{
    const size_t nao = (size_t)w->nao, nn = nao * nao, no = (size_t)w->n_no;
    double *S = (double *)calloc(nn, sizeof(double)), *T = (double *)calloc(nn, sizeof(double)), *V = (double *)calloc(nn, sizeof(double));
    double *sv = (double *)malloc(nao * sizeof(double));
    CHECK(S && T && V && sv, "memory");
    CHECK(aim_md_int1e(w, S, T, V) == AIM_OK, "overlap");
    uint64_t st = 0x9E3779B97F4A7C15ull;
    for (size_t k = 0; k < no; ++k) {
        double *ck = w->no_C + k * nao;
        for (size_t mu = 0; mu < nao; ++mu) {
            st ^= st << 13; st ^= st >> 7; st ^= st << 17;
            ck[mu] += amp * ((double)(st >> 11) / 9007199254740992.0 - 0.5) * 2.0;
        }
        for (int pass = 0; pass < 2; ++pass) {
            for (size_t j = 0; j < k; ++j) {
                const double *cj = w->no_C + j * nao;
                double dot = 0.0;
                CHECK(aim_dgemv(0, w->nao, w->nao, 1.0, S, ck, 0.0, sv) == AIM_OK && aim_ddot(w->nao, cj, sv, &dot) == AIM_OK, "dot");
                for (size_t mu = 0; mu < nao; ++mu) ck[mu] -= dot * cj[mu];
            }
        }
        double n2 = 0.0;
        CHECK(aim_dgemv(0, w->nao, w->nao, 1.0, S, ck, 0.0, sv) == AIM_OK && aim_ddot(w->nao, ck, sv, &n2) == AIM_OK && n2 > 0.0, "norm");
        for (size_t mu = 0; mu < nao; ++mu) ck[mu] /= sqrt(n2);
    }
    free(S); free(T); free(V); free(sv);
    return 0;
}

static run gasscf(const mol *m, const aim_wfn *seed, const char *mode)
{
    run r;
    memset(&r, 0, sizeof(r));
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return r;
    if (aim_ctx_set_param_str(ctx, "sym.mode", mode, NULL, 0) != AIM_OK) { aim_ctx_destroy(ctx); return r; }
    const double t0 = wall_s();
    r.w = aim_wfn_run_gasscf(ctx, seed, &m->spec, &r.rep);
    r.t = wall_s() - t0;
    aim_ctx_destroy(ctx);
    return r;
}

static double max_diff(const double *a, const double *b, size_t n)
{
    double d = 0.0;
    for (size_t i = 0; i < n; ++i) d = fmax(d, fabs(a[i] - b[i]));
    return d;
}

/* The two-density pass of the converged state (the inactive and the active density of its orbitals) against the plain
 * build, at one thread and at the configured count, and a density that the group does not leave invariant. */
static int check_pass(const mol *m, const aim_wfn *w, double *err_out, double *reduction_out)
{
    const aim_gasscf_state *st = w->gasscf_state;
    CHECK(st != NULL, "%s: no GASSCF state", m->name);
    const size_t nao = (size_t)w->nao, nn = nao * nao, na = (size_t)st->n_act;
    double *S = (double *)calloc(nn, sizeof(double)), *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double)), *D = (double *)calloc(2u * nn, sizeof(double));
    double *tmp = (double *)calloc(na * nao, sizeof(double));
    double *J1 = (double *)calloc(2u * nn, sizeof(double)), *K1 = (double *)calloc(2u * nn, sizeof(double));
    double *J2 = (double *)calloc(2u * nn, sizeof(double)), *K2 = (double *)calloc(2u * nn, sizeof(double));
    double *J3 = (double *)calloc(2u * nn, sizeof(double)), *K3 = (double *)calloc(2u * nn, sizeof(double));
    CHECK(S && T && V && D && tmp && J1 && K1 && J2 && K2 && J3 && K3, "memory");
    CHECK(aim_md_int1e(w, S, T, V) == AIM_OK, "one-electron integrals");
    for (size_t i = 0; i < nn; ++i) T[i] += V[i];
    const double *C = st->C_mo, *Ca = st->C_mo + (size_t)st->n_inact * nao;
    CHECK(aim_dgemm(1, 0, w->nao, w->nao, st->n_inact, 2.0, C, C, 0.0, D) == AIM_OK, "inactive density");
    CHECK(aim_dgemm(0, 0, st->n_act, w->nao, st->n_act, 1.0, st->gamma1_act, Ca, 0.0, tmp) == AIM_OK &&
          aim_dgemm(1, 0, w->nao, w->nao, st->n_act, 1.0, Ca, tmp, 0.0, D + nn) == AIM_OK, "active density");
    aim_ctx *c6 = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ctx *c1 = aim_ctx_create(AIM_EXEC_OSTHREAD, 1);
    CHECK(c6 && c1, "contexts");
    aim_ints *in = aim_ints_create(w);
    CHECK(in != NULL, "integral handle");
    /* the densities of a state of the macro-iteration are invariant to the symmetry-breaking noise that the C1 iteration
     * amplifies, 1e-9 and more after a dozen steps; their projection onto the invariant matrices is invariant to rounding */
    {
        aim_sym_group grp;
        aim_ints_sym *sy = NULL;
        aim_scf_sym_report srep;
        memset(&srep, 0, sizeof(srep));
        CHECK(aim_sym_detect_atoms(w->atomic_Z, NULL, NULL, NULL, w->n_atoms, w->atom_xyz, 1e-7, 1e-8, &grp) == AIM_OK &&
              aim_ints_sym_create(in, &grp, w->atom_xyz, S, T, 1e-10, &sy, &srep) == AIM_OK && sy != NULL &&
              aim_ints_sym_project_density(sy, NULL, 2, D) == AIM_OK, "projection of the densities");
        aim_ints_sym_destroy(sy);
        aim_sym_group_free(&grp);
    }
    aim_gas_sym *gs = aim_gas_sym_create(c6, w, in, S, T);
    CHECK(gs != NULL, "the object of the group");
    CHECK(aim_ints_jk(c6, in, 2, D, 0.0, J1, K1, NULL) == AIM_OK, "plain pass");
    CHECK(aim_gas_sym_jk(gs, c6, in, AIM_GAS_PASS_FOCK, 2, D, J2, K2) == AIM_OK, "reduced pass");
    aim_gas_sym *g1 = aim_gas_sym_create(c1, w, in, S, T);
    CHECK(g1 != NULL && aim_gas_sym_jk(g1, c1, in, AIM_GAS_PASS_FOCK, 2, D, J3, K3) == AIM_OK, "reduced pass, one thread");
    const aim_gasscf_sym_report *q = aim_gas_sym_report_get(gs);
    double jmax = 0.0;
    for (size_t i = 0; i < 2u * nn; ++i) jmax = fmax(jmax, fabs(J1[i]));
    const double dj = max_diff(J1, J2, 2u * nn), dk = max_diff(K1, K2, 2u * nn);
    *err_out = fmax(dj, dk) / fmax(1.0, jmax);
    CHECK(q->fock_reduced == 1 && q->fock_computed > 0 && q->fock_equivalent >= q->fock_computed,
          "%s: the pass was not reduced (%d reduced, %lld for %lld quartets)", m->name, (int)q->fock_reduced,
          (long long)q->fock_computed, (long long)q->fock_equivalent);
    CHECK(*err_out < 1e-11, "%s: the reduced J and K of the converged densities differ from the plain build by %.2e / %.2e",
          m->name, dj, dk);
    CHECK(memcmp(J2, J3, 2u * nn * sizeof(double)) == 0 && memcmp(K2, K3, 2u * nn * sizeof(double)) == 0,
          "%s: the reduced pass is not the same bits with one thread and with %d", m->name, (int)AIM_TEST_THREAD_COUNT);
    *reduction_out = (double)q->fock_equivalent / (double)q->fock_computed;
    /* a density that the group does not leave invariant (a random symmetric matrix) is built in C1, bit for bit */
    double *Dr = (double *)calloc(nn, sizeof(double));
    double *Jr1 = (double *)calloc(nn, sizeof(double)), *Kr1 = (double *)calloc(nn, sizeof(double));
    double *Jr2 = (double *)calloc(nn, sizeof(double)), *Kr2 = (double *)calloc(nn, sizeof(double));
    CHECK(Dr && Jr1 && Kr1 && Jr2 && Kr2, "memory");
    uint64_t seed = 88172645463325252ull;
    for (size_t i = 0; i < nao; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17;
            Dr[i * nao + j] = Dr[j * nao + i] = ((double)(seed >> 11) / 9007199254740992.0 - 0.5) * 0.2;
        }
    }
    CHECK(aim_ints_jk(c6, in, 1, Dr, 0.0, Jr1, Kr1, NULL) == AIM_OK &&
          aim_gas_sym_jk(gs, c6, in, AIM_GAS_PASS_FOCK, 1, Dr, Jr2, Kr2) == AIM_OK &&
          memcmp(Jr1, Jr2, nn * sizeof(double)) == 0 && memcmp(Kr1, Kr2, nn * sizeof(double)) == 0,
          "%s: a density that is not invariant is not built in C1", m->name);
    free(Dr); free(Jr1); free(Kr1); free(Jr2); free(Kr2);
    aim_gas_sym_destroy(gs);
    aim_gas_sym_destroy(g1);
    aim_ints_destroy(in);
    aim_ctx_destroy(c6);
    aim_ctx_destroy(c1);
    free(S); free(T); free(V); free(D); free(tmp); free(J1); free(K1); free(J2); free(K2); free(J3); free(K3);
    return 0;
}

/* The label of orbital t of the active space by name, and whether the active labels include every name of a list */
static int has_labels(const aim_gasscf_sym_report *q, int32_t n_act, const char *list)
{
    char buf[128];
    snprintf(buf, sizeof(buf), "%s", list ? list : "");
    for (char *tok = strtok(buf, " "); tok; tok = strtok(NULL, " ")) {
        int found = 0;
        for (int32_t t = 0; t < n_act && t < AIM_GASSCF_MAX_ACT_ORBITALS; ++t) found |= (strcmp(q->active_label[t], tok) == 0);
        if (!found) return 0;
    }
    return 1;
}

/* the active integrals (tu|vw) and h_tu of the state against an explicit C1 evaluation at its orbitals: the allowed ones
 * equal, the forbidden ones zero in the state and no larger than 1e-9 in the evaluation */
static int check_active_ints(const mol *m, const aim_wfn *w, double *worst_allowed, double *worst_forbidden)
{
    const aim_gasscf_state *st = w->gasscf_state;
    const aim_gasscf_sym_report *q = &st->sym;
    const size_t nao = (size_t)w->nao, nn = nao * nao, na = (size_t)st->n_act;
    const size_t n_ap = na * (na + 1u) / 2u;
    const double *Ca = st->C_mo + (size_t)st->n_inact * nao;
    double *M = (double *)calloc(n_ap * nn, sizeof(double)), *Jm = (double *)calloc(n_ap * nn, sizeof(double));
    double *tmp = (double *)calloc(nao * na, sizeof(double)), *B = (double *)calloc(na * na, sizeof(double));
    double *hr = (double *)calloc(na * na, sizeof(double));
    CHECK(M && Jm && tmp && B && hr, "memory");
    size_t ap = 0;
    for (size_t v = 0; v < na; ++v) {
        for (size_t u = v; u < na; ++u, ++ap) {
            double *Md = M + ap * nn;
            for (size_t i = 0; i < nao; ++i) {
                for (size_t j = 0; j < nao; ++j) {
                    Md[i * nao + j] = (v == u) ? Ca[v * nao + i] * Ca[v * nao + j]
                                               : 0.5 * (Ca[v * nao + i] * Ca[u * nao + j] + Ca[u * nao + i] * Ca[v * nao + j]);
                }
            }
        }
    }
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ints *in = aim_ints_create(w);
    CHECK(ctx && in, "context and integral handle");
    CHECK(aim_ints_jk(ctx, in, (int32_t)n_ap, M, 0.0, Jm, NULL, NULL) == AIM_OK, "explicit pair pass");
    double wa = 0.0, wf = 0.0;
    int allowed_ok = 1;
    ap = 0;
    for (size_t v = 0; v < na; ++v) {
        for (size_t u = v; u < na; ++u, ++ap) {
            CHECK(aim_dgemm(0, 1, w->nao, st->n_act, w->nao, 1.0, Jm + ap * nn, Ca, 0.0, tmp) == AIM_OK &&
                  aim_dgemm(0, 0, st->n_act, st->n_act, w->nao, 1.0, Ca, tmp, 0.0, B) == AIM_OK, "transformation");
            for (size_t t = 0; t < na; ++t) {
                for (size_t x = 0; x < na; ++x) {
                    const double ref = B[t * na + x];
                    const int allowed = (q->active_irrep[t] ^ q->active_irrep[x] ^ q->active_irrep[v] ^ q->active_irrep[u]) == 0;
                    const double s1 = st->eri_act[((t * na + x) * na + v) * na + u], s2 = st->eri_act[((t * na + x) * na + u) * na + v];
                    if (allowed) wa = fmax(wa, fmax(fabs(s1 - ref), fabs(s2 - ref)));
                    else { wf = fmax(wf, fabs(ref)); if (s1 != 0.0 || s2 != 0.0) allowed_ok = 0; }
                }
            }
        }
    }
    CHECK(allowed_ok, "%s: a forbidden active integral is not exactly zero in the state", m->name);
    /* h_tu from the inactive Fock operator the state holds */
    CHECK(aim_dgemm(0, 0, st->n_act, w->nao, w->nao, 1.0, Ca, st->F_inact_ao, 0.0, tmp) == AIM_OK &&
          aim_dgemm(0, 1, st->n_act, st->n_act, w->nao, 1.0, tmp, Ca, 0.0, hr) == AIM_OK, "h transformation");
    for (size_t t = 0; t < na; ++t) {
        for (size_t x = 0; x < na; ++x) {
            const int allowed = q->active_irrep[t] == q->active_irrep[x];
            const double s = st->h_eff_act[t * na + x];
            if (allowed) wa = fmax(wa, fabs(s - hr[t * na + x]));
            else { wf = fmax(wf, fabs(hr[t * na + x])); CHECK(s == 0.0, "%s: a forbidden h_tu is not exactly zero", m->name); }
        }
    }
    *worst_allowed = wa;
    *worst_forbidden = wf;
    free(M); free(Jm); free(tmp); free(B); free(hr);
    aim_ints_destroy(in);
    aim_ctx_destroy(ctx);
    return 0;
}

/* The Coulomb matrices of the pair densities of the converged active orbitals, of every class, from the quartet orbits of A
 * against the plain pass: a fresh object adapts a copy of the orbitals (which must come out unchanged) and builds the pass. */
static int check_pairs(const mol *m, const aim_wfn *w, double *err_out, double *reduction_out)
{
    const aim_gasscf_state *st = w->gasscf_state;
    const size_t nao = (size_t)w->nao, nn = nao * nao, na = (size_t)st->n_act, mo = (size_t)st->n_mo;
    const size_t n_ap = na * (na + 1u) / 2u;
    double *S = (double *)calloc(nn, sizeof(double)), *T = (double *)calloc(nn, sizeof(double)), *V = (double *)calloc(nn, sizeof(double));
    double *C = (double *)malloc(mo * nao * sizeof(double));
    double *M = (double *)calloc(n_ap * nn, sizeof(double)), *J1 = (double *)calloc(n_ap * nn, sizeof(double));
    double *J2 = (double *)calloc(n_ap * nn, sizeof(double));
    int32_t *sp = (int32_t *)malloc(mo * sizeof(int32_t));
    CHECK(S && T && V && C && M && J1 && J2 && sp, "memory");
    CHECK(aim_md_int1e(w, S, T, V) == AIM_OK, "one-electron integrals");
    for (size_t i = 0; i < nn; ++i) T[i] += V[i];
    memcpy(C, st->C_mo, mo * nao * sizeof(double));
    for (size_t p = 0; p < mo; ++p) sp[p] = (int32_t)p < st->n_inact ? -1 : ((int32_t)p < st->n_inact + st->n_act ? 0 : 1);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ints *in = aim_ints_create(w);
    CHECK(ctx && in, "context and integral handle");
    aim_gas_sym *gs = aim_gas_sym_create(ctx, w, in, S, T);
    CHECK(gs != NULL && aim_gas_sym_adapt(gs, S, (int32_t)mo, st->n_inact, st->n_act, sp, C) == AIM_OK, "adaptation of a copy");
    const aim_gasscf_sym_report *q = aim_gas_sym_report_get(gs);
    CHECK(q->blocks == 1 && strcmp(q->abelian, m->abelian) == 0, "%s: the copy is labelled %s (%d)", m->name, q->abelian, (int)q->blocks);
    /* the rotations of the macro-iteration keep the irreps of the orbitals, so a second adaptation finds nothing to remove */
    CHECK(q->adapt_change <= 1e-11, "%s: the adapted orbitals of the state were changed by a second adaptation by %.1e (%d orbitals)",
          m->name, q->adapt_change, (int)q->n_adapted);
    const double *Ca = C + (size_t)st->n_inact * nao;
    size_t ap = 0;
    for (size_t v = 0; v < na; ++v) {
        for (size_t u = v; u < na; ++u, ++ap) {
            double *Md = M + ap * nn;
            for (size_t i = 0; i < nao; ++i) {
                for (size_t j = 0; j < nao; ++j) {
                    Md[i * nao + j] = (v == u) ? Ca[v * nao + i] * Ca[v * nao + j]
                                               : 0.5 * (Ca[v * nao + i] * Ca[u * nao + j] + Ca[u * nao + i] * Ca[v * nao + j]);
                }
            }
        }
    }
    CHECK(aim_ints_jk(ctx, in, (int32_t)n_ap, M, 0.0, J1, NULL, NULL) == AIM_OK, "plain pair pass");
    CHECK(aim_gas_sym_pair_j(gs, ctx, in, st->n_act, Ca, (int32_t)n_ap, M, J2) == AIM_OK, "reduced pair pass");
    double jmax = 0.0;
    for (size_t i = 0; i < n_ap * nn; ++i) jmax = fmax(jmax, fabs(J1[i]));
    *err_out = max_diff(J1, J2, n_ap * nn) / fmax(1.0, jmax);
    CHECK(q->pair_reduced == 1 && q->pair_sampled == 1 && q->pair_rejected == 0,
          "%s: the pair pass was not reduced (%d reduced, %d sampled, %d rejected)", m->name, (int)q->pair_reduced, (int)q->pair_sampled,
          (int)q->pair_rejected);
    CHECK(*err_out < 1e-11, "%s: the reduced pair Coulomb matrices differ from the plain pass by %.2e", m->name, *err_out);
    CHECK(q->pair_check_error < 1e-10 && q->eri_forbidden_explicit < 1e-9, "%s: the sampled explicit evaluation: matrices %.1e, forbidden integrals %.1e",
          m->name, q->pair_check_error, q->eri_forbidden_explicit);
    *reduction_out = (double)q->pair_equivalent / (double)q->pair_computed;
    aim_gas_sym_destroy(gs);
    aim_ints_destroy(in);
    aim_ctx_destroy(ctx);
    free(S); free(T); free(V); free(C); free(M); free(J1); free(J2); free(sp);
    return 0;
}

/* The active 1-RDM and 2-RDM of the run with the group against those of the C1 run, in one basis: V = C_sym S C_c1^t is the
 * matrix of the active orbitals of the C1 run in those of the run with the group (unitary when they span the same space), and
 * the 2-RDM of the C1 run transforms with V on each index */
static int check_rdm(const mol *m, const aim_wfn *a, const aim_wfn *b, double *d1, double *d2, double *vdev)
{
    const aim_gasscf_state *sa = a->gasscf_state, *sb = b->gasscf_state;
    CHECK(sa && sb && sa->n_act == sb->n_act && sa->gamma2_act && sb->gamma2_act, "%s: the active density matrices", m->name);
    const size_t na = (size_t)sa->n_act, nao = (size_t)a->nao, nn = nao * nao;
    double *S = (double *)calloc(nn, sizeof(double)), *T = (double *)calloc(nn, sizeof(double)), *U = (double *)calloc(nn, sizeof(double));
    double *tmp = (double *)calloc(na * nao, sizeof(double)), *V = (double *)calloc(na * na, sizeof(double));
    double *g1 = (double *)calloc(na * na, sizeof(double)), *g1t = (double *)calloc(na * na, sizeof(double));
    double *x = (double *)calloc(na * na * na * na, sizeof(double)), *y = (double *)calloc(na * na * na * na, sizeof(double));
    CHECK(S && T && U && tmp && V && g1 && g1t && x && y, "memory");
    CHECK(aim_md_int1e(a, S, T, U) == AIM_OK, "overlap");
    const double *Ca = sa->C_mo + (size_t)sa->n_inact * nao, *Cb = sb->C_mo + (size_t)sb->n_inact * nao;
    /* V[p][q] = <phi_p(sym)|phi_q(c1)>: a is the run with the group, b the C1 run */
    CHECK(aim_dgemm(0, 0, (int32_t)na, (int32_t)nao, (int32_t)nao, 1.0, Ca, S, 0.0, tmp) == AIM_OK &&
          aim_dgemm(0, 1, (int32_t)na, (int32_t)na, (int32_t)nao, 1.0, tmp, Cb, 0.0, V) == AIM_OK, "V");
    double dev = 0.0;
    for (size_t p = 0; p < na; ++p) {
        for (size_t q = 0; q < na; ++q) {
            double acc = 0.0;
            for (size_t r = 0; r < na; ++r) acc += V[p * na + r] * V[q * na + r];
            dev = fmax(dev, fabs(acc - (p == q ? 1.0 : 0.0)));
        }
    }
    *vdev = dev;
    /* gamma1' = V gamma1(c1) V^t */
    for (size_t p = 0; p < na; ++p) {
        for (size_t q = 0; q < na; ++q) {
            double acc = 0.0;
            for (size_t r = 0; r < na; ++r) for (size_t s2 = 0; s2 < na; ++s2) acc += V[p * na + r] * sb->gamma1_act[r * na + s2] * V[q * na + s2];
            g1t[p * na + q] = acc;
        }
    }
    *d1 = max_diff(g1t, sa->gamma1_act, na * na);
    /* gamma2'[p q r s] = sum V[p][p'] V[q][q'] V[r][r'] V[s][s'] gamma2[p' q' r' s']: one index at a time */
    memcpy(x, sb->gamma2_act, na * na * na * na * sizeof(double));
    for (int idx = 0; idx < 4; ++idx) {
        size_t stride = 1;
        for (int k = idx + 1; k < 4; ++k) stride *= na;
        for (size_t i = 0; i < na * na * na * na; ++i) {
            const size_t pos = (i / stride) % na, base = i - pos * stride;
            double acc = 0.0;
            for (size_t r = 0; r < na; ++r) acc += V[pos * na + r] * x[base + r * stride];
            y[i] = acc;
        }
        memcpy(x, y, na * na * na * na * sizeof(double));
    }
    *d2 = max_diff(x, sa->gamma2_act, na * na * na * na);
    free(S); free(T); free(U); free(tmp); free(V); free(g1); free(g1t); free(x); free(y);
    return 0;
}

/* the state of the blocked CI against the ground state of the full space at the integrals the state holds */
static int check_ci(const mol *m, const aim_wfn *w, double *de_out, double *ov_out)
{
    const aim_gasscf_state *st = w->gasscf_state;
    const aim_gasscf_sym_report *q = &st->sym;
    double *c = (double *)calloc((size_t)st->n_det, sizeof(double));
    CHECK(c != NULL, "memory");
    double e = 0.0, s2 = 0.0;
    CHECK(aim_gasscf_ci_ground_full(st, c, &e, &s2) == AIM_OK, "%s: the full-space CI", m->name);
    double ov = 0.0;
    for (int32_t i = 0; i < st->n_det; ++i) ov += c[i] * st->ci_c0[i];
    *de_out = fabs(e - st->e_act_0);
    *ov_out = fabs(ov);
    CHECK(*de_out <= 1e-10 && fabs(s2 - st->s2_val) <= 1e-9, "%s: the energy of the CI is %.12f, the full-space ground state %.12f (S^2 %.9f against %.9f)",
          m->name, st->e_act_0, e, st->s2_val, s2);
    CHECK(*ov_out >= 1.0 - 1e-8, "%s: the vector of the CI overlaps the full-space ground state by %.12f", m->name, *ov_out);
    /* the vector has no weight outside the sector of the state */
    double outside = 0.0;
    for (int32_t i = 0; i < st->n_det; ++i) {
        int32_t g = 0;
        for (int32_t t = 0; t < st->n_act; ++t) {
            if ((st->det_a[i] >> t) & 1u) g ^= q->active_irrep[t];
            if ((st->det_b[i] >> t) & 1u) g ^= q->active_irrep[t];
        }
        if (q->ci_blocked && g != q->ci_irrep) outside += st->ci_c0[i] * st->ci_c0[i];
    }
    CHECK(outside == 0.0, "%s: the vector has weight %.1e outside the sector of the state", m->name, outside);
    free(c);
    return 0;
}

/* the operations of A are symmetries of the density of the final wavefunction: the sampling certificate of aim_sym.c, which does
 * not use the orbitals, keeps at least that many operations */
static int check_certificate(const mol *m, const aim_wfn *w, int32_t order_abelian)
{
    aim_sym_group found;
    aim_sym_op_report *reports = (aim_sym_op_report *)calloc(AIM_SYM_MAX_OPS, sizeof(*reports));
    CHECK(reports != NULL, "memory");
    CHECK(aim_sym_certify_wfn(w, 1e-7, 1e-8, 1e-6, &found, reports) == AIM_OK, "%s: the sampling certificate", m->name);
    int32_t kept = 0;
    for (int32_t k = 0; k < found.n_ops; ++k) kept += reports[k].kept ? 1 : 0;
    CHECK(kept >= order_abelian, "%s: the sampling certificate keeps %d operations of %d found, the labels use %d", m->name, (int)kept,
          (int)found.n_ops, (int)order_abelian);
    aim_sym_group_free(&found);
    free(reports);
    return 0;
}

/* ---------------------------------------------------------------------------------------------------------------
 * the choices of the blocked CI that a molecule does not reach, on model Hamiltonians (aim_gasscf_ci_probe): random
 * integrals that vanish unless the product of the four irreps of their orbitals is the totally symmetric one, and a pair of
 * degenerate orbitals whose lowest singlets, the two components of 1Delta, are in different sectors
 * ------------------------------------------------------------------------------------------------------------ */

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

static int run_ci_model(void)
{
    static const struct { int32_t na, a, b, nirr; } cfg[] = {
        {4, 2, 2, 4}, {5, 3, 2, 4}, {6, 3, 3, 8}, {7, 4, 3, 4}, {7, 4, 3, 8}, {6, 3, 3, 2}, {7, 3, 3, 4}, {5, 2, 2, 8}};
    int n_dense = 0, n_follow = 0, n_blocked = 0, n_cases = 0;
    double worst = 0.0;
    for (size_t c = 0; c < sizeof(cfg) / sizeof(cfg[0]); ++c) {
        for (int trial = 0; trial < 12; ++trial) {
            const int32_t na = cfg[c].na;
            int32_t label[AIM_GASSCF_MAX_ACT_ORBITALS] = {0};
            int distinct = 0;
            for (int32_t t = 0; t < na; ++t) { label[t] = (int32_t)(((rng_unit() + 0.5) * 0.999999) * (double)cfg[c].nirr); distinct |= (label[t] != label[0]); }
            if (!distinct) label[na - 1] = (label[0] + 1) % cfg[c].nirr;
            const size_t nh = (size_t)na * (size_t)na;
            double *h = (double *)calloc(nh, sizeof(double)), *eri = (double *)calloc(nh * nh, sizeof(double));
            CHECK(h && eri, "memory");
            for (int32_t t = 0; t < na; ++t) {
                for (int32_t u = 0; u < na; ++u) {
                    if (label[t] != label[u]) continue;
                    h[(size_t)t * (size_t)na + (size_t)u] = (t == u) ? -2.0 + 0.45 * (double)t + 0.1 * rng_unit() : 0.1 * rng_unit();
                }
            }
            for (int32_t t = 0; t < na; ++t) for (int32_t u = 0; u < na; ++u) for (int32_t v = 0; v < na; ++v) for (int32_t w = 0; w < na; ++w) {
                if ((label[t] ^ label[u] ^ label[v] ^ label[w]) != 0) continue;
                double x = 0.12 * rng_unit();
                if (t == u && v == w) x += 0.35;
                eri_set8(eri, na, t, u, v, w, x);
            }
            /* the 8-fold symmetric fill above overwrites in the order of the loops: symmetrise what was written last */
            for (int32_t t = 0; t < na; ++t) for (int32_t u = 0; u < na; ++u) for (int32_t v = 0; v < na; ++v) for (int32_t w = 0; w < na; ++w) {
                if ((label[t] ^ label[u] ^ label[v] ^ label[w]) != 0) continue;
                const size_t n = (size_t)na;
                const double x = eri[(((size_t)t * n + (size_t)u) * n + (size_t)v) * n + (size_t)w];
                eri_set8(eri, na, t, u, v, w, x);
            }
            int32_t info[4] = {0, 0, 0, 0};
            double eb = 0.0, ef = 0.0;
            double *cb = (double *)calloc(4096, sizeof(double)), *cf = (double *)calloc(4096, sizeof(double));
            CHECK(cb && cf, "memory");
            const int32_t rc = aim_gasscf_ci_probe(na, cfg[c].a, cfg[c].b, label, cfg[c].nirr, h, eri, info, &eb, &ef, cb, cf);
            CHECK(rc == AIM_OK, "model %d.%d: the probe returned %d", (int)c, trial, (int)rc);
            ++n_cases;
            n_dense += info[2] ? 1 : 0;
            n_follow += info[2] ? 0 : 1;
            n_blocked += info[0] ? 1 : 0;
            worst = fmax(worst, fabs(eb - ef));
            CHECK(fabs(eb - ef) <= 1e-9, "model %d.%d (%d orbitals, %d+%d electrons, %d irreps, %d determinants, %s%s): blocked %.12f, full %.12f",
                  (int)c, trial, (int)na, (int)cfg[c].a, (int)cfg[c].b, (int)cfg[c].nirr, (int)info[3], info[2] ? "dense" : "follow",
                  info[0] ? ", blocked" : ", ended", eb, ef);
            if (info[0]) {
                /* the vector of the blocked CI is the full-space ground state, up to the phase */
                double ov = 0.0;
                for (int32_t i = 0; i < info[3]; ++i) ov += cb[i] * cf[i];
                CHECK(fabs(ov) >= 1.0 - 1e-8, "model %d.%d: the vectors overlap by %.12f", (int)c, trial, fabs(ov));
            }
            free(h); free(eri); free(cb); free(cf);
        }
    }
    CHECK(n_dense > 10 && n_follow > 10 && n_blocked > 40, "the models did not cover both solvers (%d dense, %d follow, %d blocked)", n_dense, n_follow, n_blocked);
    printf("model Hamiltonians: %d cases (%d with the dense solver, %d above it), %d blocked to the end, blocked and full-space energies differ by at most %.1e\n",
           n_cases, n_dense, n_follow, n_blocked, worst);
    /* two degenerate orbitals x, y of different irreps: the lowest singlets are the two components of 1Delta, one in each
     * sector (U = J + 2K makes the integrals invariant under the rotation of the pair). The blocking ends at the first solve, and
     * the energy is the full-space one bit for bit; a pair whose exchange is made different is not degenerate and stays blocked. */
    for (int degenerate = 1; degenerate >= 0; --degenerate) {
        const int32_t label[2] = {0, 1};
        const double U = 0.7, J = 0.5, K = degenerate ? 0.1 : 0.17;
        double h[4] = {-1.0, 0.0, 0.0, -1.0}, eri[16];
        memset(eri, 0, sizeof(eri));
        eri_set8(eri, 2, 0, 0, 0, 0, U);
        eri_set8(eri, 2, 1, 1, 1, 1, U);
        eri_set8(eri, 2, 0, 0, 1, 1, J);
        eri_set8(eri, 2, 0, 1, 0, 1, K);
        int32_t info[4] = {0, 0, 0, 0};
        double eb = 0.0, ef = 0.0, cb[4], cf[4];
        CHECK(aim_gasscf_ci_probe(2, 1, 1, label, 2, h, eri, info, &eb, &ef, cb, cf) == AIM_OK, "the degenerate model");
        printf("model pair of orbitals, %s: blocked at the end %d, ties %d, energy %.12f (full-space %.12f)\n", degenerate ? "degenerate" : "not degenerate",
               (int)info[0], (int)info[1], eb, ef);
        if (degenerate) CHECK(info[0] == 0 && info[1] >= 1 && eb == ef, "a degenerate pair of sectors must end the blocking and give the full-space energy");
        else CHECK(info[0] == 1 && info[1] == 0 && fabs(eb - ef) <= 1e-12, "a pair of sectors that is not degenerate must stay blocked");
    }
    return 0;
}

static int run_case(const char *name)
{
    mol m;
    CHECK(build_mol(&m, name), "unknown case %s", name);
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "%s: the seed SCF did not converge", name);
    if (m.seed_noise > 0.0 && perturb_seed(seed, m.seed_noise)) return 1;
    run on = gasscf(&m, seed, "auto"), off = gasscf(&m, seed, "off"), rp = gasscf(&m, seed, "report");
    CHECK(on.w && off.w && rp.w,
          "%s: the GASSCF returned no wavefunction (auto %s status %d iter %d g %.2e: %s; "
          "off %s status %d iter %d g %.2e: %s; report %s status %d iter %d g %.2e: %s)", name,
          on.w ? "ok" : "no", (int)on.rep.status, (int)on.rep.iterations,
          on.rep.orbital_grad_max, on.rep.detail,
          off.w ? "ok" : "no", (int)off.rep.status, (int)off.rep.iterations,
          off.rep.orbital_grad_max, off.rep.detail,
          rp.w ? "ok" : "no", (int)rp.rep.status, (int)rp.rep.iterations,
          rp.rep.orbital_grad_max, rp.rep.detail);
    const aim_gasscf_sym_report *a = &on.w->gasscf_state->sym, *o = &off.w->gasscf_state->sym, *r = &rp.w->gasscf_state->sym;
    const size_t nn = (size_t)on.w->nao * (size_t)on.w->nao;
    const double de = fabs(on.rep.total_energy_ha - off.rep.total_energy_ha);
    const double dn = max_diff(on.w->no_occ, off.w->no_occ, (size_t)on.w->n_no);
    const double dd = max_diff(on.w->dm1_ao, off.w->dm1_ao, nn);
    const double red = a->fock_computed > 0 ? (double)a->fock_equivalent / (double)a->fock_computed : 0.0;
    const double red_all = (double)(a->fock_equivalent + a->pair_equivalent) / (double)(a->fock_computed + a->pair_computed);
    printf("GASSCF %-9s nao %3d  CAS(%d,%d) n_det %4d  %d macro-iterations  group %s (%d found, %d map the basis, %d verified)  "
           "E %.10f  dE %.1e  dn %.1e  dD %.1e\n",
           m.name, (int)on.rep.nao, (int)on.rep.n_active_elec, (int)on.rep.n_active_orb, (int)on.rep.n_det, (int)on.rep.iterations,
           a->label, (int)a->n_found, (int)a->n_basis, (int)a->n_verified, on.rep.total_energy_ha, de, dn, dd);
    printf("    Fock passes %d (%d reduced): %lld quartets for %lld in C1, x%.2f; pair passes %d: %lld; all integral work x%.2f; "
           "t(C1) %.2f s  t(sym) %.2f s  x%.2f\n",
           (int)a->fock_builds, (int)a->fock_reduced, (long long)a->fock_computed, (long long)a->fock_equivalent, red,
           (int)a->pair_builds, (long long)a->pair_computed, red_all, off.t, on.t, off.t / (on.t > 0.0 ? on.t : 1e-9));
    if (a->note[0]) printf("    note: %s\n", a->note);
    CHECK(a->mode == AIM_SYM_MODE_AUTO && o->mode == AIM_SYM_MODE_OFF && r->mode == AIM_SYM_MODE_REPORT,
          "%s: modes %d %d %d", name, (int)a->mode, (int)o->mode, (int)r->mode);
    CHECK(o->fock_reduced == 0 && o->pair_reduced == 0 && o->fock_computed == o->fock_equivalent && o->fock_computed > 0,
          "%s: --symmetry off must build in C1 (%d reduced passes)", name, (int)o->fock_reduced);
    CHECK(r->fock_reduced == 0 && r->pair_reduced == 0 && strcmp(r->label, "C1") == 0,
          "%s: --symmetry report must build in C1 (%d reduced passes, group %s)", name, (int)r->fock_reduced, r->label);
    CHECK(rp.rep.total_energy_ha == off.rep.total_energy_ha && memcmp(rp.w->dm1_ao, off.w->dm1_ao, nn * sizeof(double)) == 0,
          "%s: report and off are not the same bits", name);
    /* a symmetry-adapted GASSCF is a constrained optimization, and the result says to what: the report, the state and the wavefunction */
    printf("    %s\n    %s\n    %s\n", on.rep.sym_constraint, off.rep.sym_constraint, rp.rep.sym_constraint);
    CHECK(on.rep.sym_constrained == 1 && strncmp(on.rep.sym_constraint, "constrained to ", 15) == 0 && strcmp(on.rep.sym_group, m.label) == 0 &&
          strcmp(on.rep.sym_subgroup, m.abelian) == 0 && strcmp(on.rep.sym_constraint, a->constraint) == 0 &&
          strcmp(on.w->gasscf_constraint, on.rep.sym_constraint) == 0, "%s: the report does not say what the run was constrained to: '%s' (group %s, subgroup %s)",
          name, on.rep.sym_constraint, on.rep.sym_group, on.rep.sym_subgroup);
    CHECK(off.rep.sym_constrained == 0 && strncmp(off.rep.sym_constraint, "unconstrained: --symmetry off", 29) == 0 &&
          strcmp(off.rep.sym_group, "C1") == 0 && off.rep.sym_subgroup[0] == '\0' && strcmp(off.w->gasscf_constraint, off.rep.sym_constraint) == 0,
          "%s: the run with --symmetry off must say that it was not constrained: '%s'", name, off.rep.sym_constraint);
    CHECK(rp.rep.sym_constrained == 0 && strncmp(rp.rep.sym_constraint, "unconstrained: --symmetry report", 32) == 0,
          "%s: the run with --symmetry report must say that it was not constrained: '%s'", name, rp.rep.sym_constraint);
    if (m.same_path) {
        CHECK(de <= m.e_tol, "%s: the energies differ by %.2e", name, de);
        /* the noise of a seed that the C1 run keeps grows tenfold per macro-iteration in the directions the group does not allow */
        const double d_tol = m.seed_noise > 0.0 ? 1e-6 : 1e-8;
        CHECK(dn <= d_tol, "%s: the natural occupations differ by %.2e", name, dn);
        CHECK(dd <= d_tol, "%s: the AO density matrices differ by %.2e", name, dd);
        CHECK(fabs(on.rep.s2_expectation - off.rep.s2_expectation) <= 1e-9, "%s: <S^2> %.12f against %.12f", name,
              on.rep.s2_expectation, off.rep.s2_expectation);
        CHECK(on.rep.iterations == off.rep.iterations && on.rep.n_det == off.rep.n_det,
              "%s: the runs took %d and %d macro-iterations", name, (int)on.rep.iterations, (int)off.rep.iterations);
        double d1 = 0.0, d2 = 0.0, vdev = 0.0;
        if (check_rdm(&m, on.w, off.w, &d1, &d2, &vdev)) return 1;
        printf("    active 1-RDM and 2-RDM against the C1 run, rotated by V (unitary to %.1e): %.1e and %.1e\n", vdev, d1, d2);
        CHECK(vdev <= 1e-6 && d1 <= d_tol && d2 <= d_tol, "%s: the active space of the runs differs (V deviates from unitary by %.1e) or their density matrices do: "
              "1-RDM %.2e, 2-RDM %.2e", name, vdev, d1, d2);
    }
    CHECK(on.rep.spin_contamination <= 1e-9, "%s: spin contamination %.2e", name, on.rep.spin_contamination);
    CHECK(strcmp(a->label, m.label) == 0 && a->n_verified == m.order,
          "%s: the integrals have group %s of %d operations, expected %s of %d (%d found, %d map the basis)", name, a->label,
          (int)a->n_verified, m.label, (int)m.order, (int)a->n_found, (int)a->n_basis);
    if (!m.expect_reduction) {
        CHECK(a->fock_reduced == 0 && a->pair_reduced == 0 && a->fock_computed == a->fock_equivalent && a->pair_computed == a->pair_equivalent,
              "%s: the passes were reduced although the only operations that remain move no shell (%d, %d)", name, (int)a->fock_reduced, (int)a->pair_reduced);
    }
    CHECK(!m.expect_reduction || (a->block_check == 1 && a->block_error < 1e-8 && a->fock_reduced > 0),
          "%s: the first reduced pass was not checked against explicit integrals (check %d, error %.2e, %d reduced passes)",
          name, (int)a->block_check, a->block_error, (int)a->fock_reduced);
    CHECK(!m.expect_reduction || red >= m.min_reduction, "%s: the Fock passes evaluated %lld quartets for %lld (x%.2f, expected at least x%.2f)",
          name, (long long)a->fock_computed, (long long)a->fock_equivalent, red, m.min_reduction);
    /* the labels */
    CHECK(a->blocks == 1 && strcmp(a->abelian, m.abelian) == 0 && a->order_abelian == m.order_abelian,
          "%s: the orbitals are labelled by %s of order %d (blocks %d), expected %s of %d: %s", name, a->abelian, (int)a->order_abelian,
          (int)a->blocks, m.abelian, (int)m.order_abelian, a->note);
    CHECK(m.has_labels == NULL || has_labels(a, on.rep.n_active_orb, m.has_labels), "%s: the active orbitals lack a label of '%s'", name,
          m.has_labels ? m.has_labels : "");
    if (m.seed_noise > 0.0) {
        /* a coefficient of a contracted function is much larger than its orbital's norm in the S metric: the change of a coefficient is
         * a few hundred times the noise */
        CHECK(a->n_adapted > 0 && a->adapt_change >= 0.3 * m.seed_noise && a->adapt_change <= 1e-4,
              "%s: the adaptation changed %d orbitals by %.1e against a noise of %.1e", name, (int)a->n_adapted, a->adapt_change, m.seed_noise);
        printf("    seed noise %.0e: %d orbitals replaced by their projections, the largest change of a coefficient %.1e\n", m.seed_noise,
               (int)a->n_adapted, a->adapt_change);
    }
    CHECK(a->u_residual <= 1e-10 && a->orth_residual <= 1e-10, "%s: U of the adapted orbitals is diagonal to %.1e, the orbitals orthonormal to %.1e",
          name, a->u_residual, a->orth_residual);
    CHECK(a->u_residual_final <= 1e-11 && a->orth_residual_final <= 1e-12, "%s: at the end U is diagonal to %.1e, the orbitals orthonormal to %.1e",
          name, a->u_residual_final, a->orth_residual_final);
    CHECK(a->rot_restricted > 0 && a->rot_dropped == 0 && a->rot_forbidden_max <= 1e-9 && a->rot_pairs > 0,
          "%s: the rotations were restricted in %d macro-iterations, %lld pairs left out, their gradient %.1e, dropped %d", name,
          (int)a->rot_restricted, (long long)a->rot_pairs, a->rot_forbidden_max, (int)a->rot_dropped);
    CHECK(o->rot_restricted == 0 && r->rot_restricted == 0, "%s: report and off take the C1 step", name);
    if (m.expect_reduction) {
        CHECK(a->fock_reduced + m.plain_passes >= a->fock_builds && a->pair_reduced == a->pair_builds && a->pair_rejected == 0,
              "%s: %d of %d Fock passes and %d of %d pair passes used the group (%d rejected)", name, (int)a->fock_reduced, (int)a->fock_builds,
              (int)a->pair_reduced, (int)a->pair_builds, (int)a->pair_rejected);
    }
    CHECK(strcmp(r->abelian, "") == 0 && r->blocks == 0 && strcmp(o->abelian, "") == 0 && o->blocks == 0,
          "%s: report and off do not label the orbitals", name);
    printf("    Abelian subgroup %s (order %d, %d operations leave the spaces closed), irreps of the active orbitals:", a->abelian,
           (int)a->order_abelian, (int)a->n_closed);
    for (int32_t t = 0; t < on.rep.n_active_orb && t < AIM_GASSCF_MAX_ACT_ORBITALS; ++t) printf(" %s", a->active_label[t]);
    printf("\n    adapted %d orbitals (largest change %.1e), U diagonal to %.1e, at the end %.1e; (tu|vw) allowed %lld of %lld; explicit "
           "evaluation of the forbidden ones: %.1e; dropped by the passes: %.1e\n", (int)a->n_adapted, a->adapt_change, a->u_residual,
           a->u_residual_final, (long long)a->eri_allowed, (long long)a->eri_total, a->eri_forbidden_explicit, a->eri_forbidden_max);
    {
        int64_t n_ok = 0;
        const size_t na = (size_t)on.rep.n_active_orb;
        for (size_t t = 0; t < na; ++t) for (size_t u = 0; u < na; ++u) for (size_t v = 0; v < na; ++v) for (size_t x = 0; x < na; ++x) {
            n_ok += (a->active_irrep[t] ^ a->active_irrep[u] ^ a->active_irrep[v] ^ a->active_irrep[x]) == 0;
        }
        CHECK(a->eri_allowed == n_ok && a->eri_total == (int64_t)(na * na * na * na) && n_ok < a->eri_total,
              "%s: %lld of %lld active integrals allowed, the labels say %lld", name, (long long)a->eri_allowed, (long long)a->eri_total,
              (long long)n_ok);
    }
    CHECK(!m.expect_reduction || (a->pair_sampled == 1 && a->pair_check_error < 1e-10 && a->eri_forbidden_explicit < 1e-9),
          "%s: the explicit evaluation of the sampled pair densities: matrices %.1e, forbidden integrals %.1e (sampled %d)", name,
          a->pair_check_error, a->eri_forbidden_explicit, (int)a->pair_sampled);
    double wa = 0.0, wf = 0.0, perr = 0.0, pred = 0.0;
    if (check_active_ints(&m, on.w, &wa, &wf)) return 1;
    CHECK(wa < 1e-11 && wf < 1e-11, "%s: the active integrals differ from the explicit evaluation by %.1e, the forbidden ones are %.1e", name, wa, wf);
    if (m.expect_reduction && check_pairs(&m, on.w, &perr, &pred)) return 1;
    if (check_certificate(&m, on.w, a->order_abelian)) return 1;
    printf("    active integrals against an explicit C1 evaluation at the final orbitals: allowed %.1e, forbidden zero in the state "
           "(%.1e explicitly); pair Coulomb matrices of all classes against the plain pass %.1e, x%.2f fewer quartets\n", wa, wf, perr, pred);
    /* the CI by irrep */
    {
        int64_t sum = 0;
        for (int32_t g = 0; g < a->n_irrep; ++g) sum += a->sector_dim[g];
        CHECK(a->n_det_full == on.rep.n_det && sum == a->n_det_full && a->n_sector >= 2, "%s: sectors %lld of %d determinants in %d irreps", name,
              (long long)sum, (int)a->n_det_full, (int)a->n_sector);
        CHECK(o->ci_blocked == 0 && o->n_det_ci == o->n_det_full && r->ci_blocked == 0 && r->n_det_ci == r->n_det_full,
              "%s: report and off must solve the CI in the full space", name);
        printf("    CI: %d determinants in the GAS space, sectors", (int)a->n_det_full);
        for (int32_t g = 0; g < a->n_irrep; ++g) if (a->sector_dim[g] > 0) printf(" %s %d", a->irrep_name[g], (int)a->sector_dim[g]);
        printf("; %s; %d solves, %d changes of the sector, %d ties\n", a->ci_dense ? "every sector solved, the lowest root is the state" : "the irrep of the lowest-diagonal determinant is followed",
               (int)a->ci_solves, (int)a->ci_changes, (int)a->ci_ties);
        if (m.expect_blocked) {
            CHECK(a->ci_blocked == 1 && a->ci_ties == 0 && a->ci_irrep >= 0 && a->n_det_ci < a->n_det_full &&
                      strcmp(a->ci_irrep_name, a->irrep_name[a->ci_irrep]) == 0,
                  "%s: the CI was not blocked (blocked %d, %d ties, %d of %d determinants)", name, (int)a->ci_blocked, (int)a->ci_ties,
                  (int)a->n_det_ci, (int)a->n_det_full);
            CHECK(a->n_det_ci * 3 <= a->n_det_full * 2, "%s: the CI of %d determinants is the full %d divided by too little", name,
                  (int)a->n_det_ci, (int)a->n_det_full);
            CHECK(a->ci_lowest_irrep >= 0 && (!a->ci_dense || a->ci_lowest_irrep == a->ci_irrep),
                  "%s: the dense solver takes the lowest root, which is in irrep %d, not %d", name, (int)a->ci_lowest_irrep, (int)a->ci_irrep);
            printf("    the state is of irrep %s: %d of %d determinants (x%.2f fewer); lowest root of each irrep:", a->ci_irrep_name, (int)a->n_det_ci,
                   (int)a->n_det_full, (double)a->n_det_full / (double)a->n_det_ci);
            for (int32_t g = 0; g < a->n_irrep; ++g) if (a->sector_dim[g] > 0) printf(" %s %.8f", a->irrep_name[g], a->sector_energy[g]);
            printf("\n");
            if (a->declared[0]) printf("    the seed declares the symmetry '%s' (an irrep of A: %d, the irrep of the state: %d)\n", a->declared,
                                    (int)a->declared_is_irrep, (int)a->declared_is_state);
        } else {
            CHECK(a->ci_blocked == 0 && a->ci_ties >= 1 && a->ci_tie_gap <= 1e-9 && a->n_det_ci == a->n_det_full,
                  "%s: a degenerate state must end the blocking (blocked %d, %d ties, gap %.1e)", name, (int)a->ci_blocked, (int)a->ci_ties, a->ci_tie_gap);
            printf("    the two lowest sectors are degenerate (gap %.1e): the full-space CI, as in C1\n", a->ci_tie_gap);
        }
        double dci = 0.0, ovci = 0.0;
        if (check_ci(&m, on.w, &dci, &ovci)) return 1;
        printf("    the CI of the state against the full-space ground state at its integrals: energy %.1e, overlap %.12f\n", dci, ovci);
    }
    double err = 0.0, build_red = 0.0;
    if (!m.expect_reduction) {
        aim_wfn_destroy(on.w); aim_wfn_destroy(off.w); aim_wfn_destroy(rp.w); aim_wfn_destroy(seed);
        return 0;
    }
    if (check_pass(&m, on.w, &err, &build_red)) return 1;
    printf("    a pass of the converged densities: x%.2f fewer quartets, J and K against the plain build %.1e (relative), the "
           "same bits at 1 and %d threads; a density that is not invariant is built in C1\n", build_red, err,
           (int)AIM_TEST_THREAD_COUNT);
    aim_wfn_destroy(on.w);
    aim_wfn_destroy(off.w);
    aim_wfn_destroy(rp.w);
    aim_wfn_destroy(seed);
    return 0;
}

/* The default CH3 run to its gradient with the group: converged, the rotations projected on the whole of D3h (the three protons are
 * equivalent in the result: the Abelian subgroup alone would leave C2v), and the invariants of the projection hold to the end. */
static int run_converged(void)
{
    mol m;
    CHECK(build_mol(&m, "ch3_default"), "case");
    m.iterations = 0;
    memset(&m.spec, 0, sizeof(m.spec));
    m.spec.n_inactive = -1;
    m.spec.multiplicity = 2;
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "ch3: the seed SCF did not converge");
    run on = gasscf(&m, seed, "auto");
    CHECK(on.w != NULL, "ch3: the default GASSCF returned no wavefunction: %s", on.rep.detail);
    const aim_gasscf_sym_report *a = &on.w->gasscf_state->sym;
    printf("GASSCF ch3_converged  %d macro-iterations to gmax %.2e, E %.10f, group %s, projected on %d operations in %d iterations "
           "(defect %.1e, skipped %d), %lld of %lld quartets, t %.1f s\n",
           (int)on.rep.iterations, on.rep.orbital_grad_max, on.rep.total_energy_ha, a->label, (int)a->rot_full_ops, (int)a->rot_full_iters,
           a->rot_full_defect, (int)a->rot_full_skipped, (long long)a->fock_computed, (long long)a->fock_equivalent, on.t);
    CHECK(on.rep.converged == 1 && on.rep.status == AIM_OK && on.rep.orbital_grad_max < 1e-5 && on.rep.detail[0] == '\0',
          "ch3: not converged (status %d: %s)", (int)on.rep.status, on.rep.detail);
    CHECK(on.rep.two_spin_S == 1 && on.rep.spin_contamination < 1e-10, "ch3: spin");
    CHECK(strcmp(a->label, "D3h") == 0 && a->rot_full_ops == 12 && a->rot_full_iters >= on.rep.iterations - 1 && a->rot_full_skipped == 0,
          "ch3: the rotations were projected on %d operations in %d of %d iterations", (int)a->rot_full_ops, (int)a->rot_full_iters, (int)on.rep.iterations);
    CHECK(a->rot_full_defect <= 1e-6 && a->rot_dropped == 0, "ch3: the invariants of the projection: %.1e (dropped %d)", a->rot_full_defect, (int)a->rot_dropped);
    printf("    %s\n", on.rep.sym_constraint);
    CHECK(strstr(on.rep.sym_constraint, "constrained to D3h (full group projection of the orbital step on 12 operations") == on.rep.sym_constraint &&
          on.rep.sym_ops_projected == 12 &&
          strcmp(on.rep.sym_subgroup, "C2v") == 0 && on.rep.sym_ci_dim < on.rep.n_det, "ch3: the report says '%s'", on.rep.sym_constraint);
    CHECK(a->fock_reduced >= a->fock_builds - 2, "ch3: %d of %d Fock passes used the group", (int)a->fock_reduced, (int)a->fock_builds);
    aim_wfn_destroy(on.w);
    aim_wfn_destroy(seed);
    return 0;
}

/* A GASSCF that does not converge says so: NULL, the status and the words in the report and in aim_last_error_detail(), and the last
 * state only if the specification accepts it. The H2 default converges in a few iterations; two are not enough. */
static int run_honest(void)
{
    mol m;
    memset(&m, 0, sizeof(m));
    m.mult = 1;
    add_atom(&m, 1.0, 0.0, 0.0, -0.7);
    add_atom(&m, 1.0, 0.0, 0.0, 0.7);
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "h2: the seed SCF did not converge");
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    aim_gasscf_spec spec;
    aim_gasscf_solve_report rep;

    memset(&spec, 0, sizeof(spec));
    spec.n_inactive = -1;
    spec.max_iterations = 2;
    aim_wfn *w = aim_wfn_run_gasscf(ctx, seed, &spec, &rep);
    printf("h2, 2 iterations: wavefunction %p, status %d, converged %d, gmax %.2e: %s\n", (void *)w, (int)rep.status, (int)rep.converged,
           rep.orbital_grad_max, rep.detail);
    CHECK(w == NULL && rep.status == AIM_ERR_CONVERGE && rep.converged == 0 && rep.iterations == 2 && rep.orbital_grad_max > 1e-5 &&
          rep.detail[0] != '\0' && strstr(rep.detail, "did not converge") != NULL, "an unconverged GASSCF must return NULL and say why");
    CHECK(strcmp(aim_last_error_detail(), rep.detail) == 0, "aim_last_error_detail() is the detail of the report");

    spec.accept_unconverged = 1;
    w = aim_wfn_run_gasscf(ctx, seed, &spec, &rep);
    CHECK(w != NULL && rep.status == AIM_ERR_CONVERGE && rep.converged == 0 && rep.detail[0] != '\0',
          "an accepted unconverged GASSCF returns the state, with the status that says it is not converged");
    aim_wfn_destroy(w);

    spec.max_iterations = 0;
    spec.accept_unconverged = 0;
    w = aim_wfn_run_gasscf(ctx, seed, &spec, &rep);
    CHECK(w != NULL && rep.status == AIM_OK && rep.converged == 1 && rep.detail[0] == '\0' && aim_last_error_detail()[0] == '\0',
          "the default H2 GASSCF converges and reports it (status %d, %s)", (int)rep.status, rep.detail);
    aim_wfn_destroy(w);

    /* a run that is refused before it starts has a status too */
    spec.n_gas = AIM_GASSCF_MAX_SPACES + 1;
    w = aim_wfn_run_gasscf(ctx, seed, &spec, &rep);
    CHECK(w == NULL && rep.status != AIM_OK && rep.detail[0] != '\0', "a refused specification says why");
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(seed);
    return 0;
}

/* The constraint travels with the state: the WFX that aim writes (<AIM GASSCF Constraint>), the AIM-H5 file made from it
 * (/system/gasscf_constraint), the JSON container (structured key and the image of the native file), and back. */
static int read_file_text(const char *path, char **out)
{
    FILE *f = fopen(path, "rb");
    CHECK(f != NULL, "cannot read %s", path);
    CHECK(fseek(f, 0, SEEK_END) == 0, "seek");
    const long n = ftell(f);
    CHECK(n >= 0 && fseek(f, 0, SEEK_SET) == 0, "size");
    *out = (char *)malloc((size_t)n + 1u);
    CHECK(*out != NULL && fread(*out, 1, (size_t)n, f) == (size_t)n, "read");
    (*out)[n] = '\0';
    fclose(f);
    return 0;
}

static int check_constraint_of(const char *path, const char *want, const char *what)
{
    int32_t fmt = 0, perm = 0, st = 0;
    double ortho = 0.0;
    aim_wfn *w = aim_wfn_load_file(path, &fmt, &ortho, &perm, &st);
    CHECK(w != NULL, "%s: %s did not load (status %d)", what, path, (int)st);
    const int same = strcmp(w->gasscf_constraint, want) == 0;
    if (!same) fprintf(stderr, "%s: '%s' instead of '%s'\n", what, w->gasscf_constraint, want);
    aim_wfn_destroy(w);
    CHECK(same, "%s: the constraint did not survive", what);
    return 0;
}

static int run_constraint_io(void)
{
    mol m;
    memset(&m, 0, sizeof(m));
    m.mult = 1;
    add_atom(&m, 1.0, 0.0, 0.0, -0.7);
    add_atom(&m, 1.0, 0.0, 0.0, 0.7);
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "h2: the seed SCF did not converge");
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    aim_gasscf_spec spec;
    memset(&spec, 0, sizeof(spec));
    spec.n_inactive = -1;
    aim_gasscf_solve_report rep;
    aim_wfn *w = aim_wfn_run_gasscf(ctx, seed, &spec, &rep);
    CHECK(w != NULL, "h2: GASSCF returned nothing: %s", rep.detail);
    printf("H2 GASSCF: %s\n", rep.sym_constraint);
    CHECK(rep.sym_constrained == 1 && strncmp(rep.sym_constraint, "constrained to ", 15) == 0 && strcmp(w->gasscf_constraint, rep.sym_constraint) == 0,
          "h2: the result does not say what it was constrained to: '%s'", rep.sym_constraint);
    const char *want = rep.sym_constraint;

    const char *wfx = "k_constraint_io.wfx", *h5 = "k_constraint_io.aimh5", *js = "k_constraint_io.json", *h5b = "k_constraint_io_json.aimh5",
               *wfx2 = "k_constraint_io_back.wfx";
    CHECK(aim_wfn_write_wfx3(w, wfx) == AIM_OK, "write the WFX");
    char *txt = NULL;
    if (read_file_text(wfx, &txt)) return 1;
    CHECK(strstr(txt, "<AIM GASSCF Constraint>") != NULL && strstr(txt, want) != NULL, "the WFX does not carry the constraint");
    free(txt);
    if (check_constraint_of(wfx, want, "WFX")) return 1;
    if (aim_has_hdf5()) {
        CHECK(aim_wfx_to_h5(wfx, h5) == AIM_OK, "WFX to AIM-H5");
        if (check_constraint_of(h5, want, "AIM-H5")) return 1;
        CHECK(aim_h5_to_wfx(h5, wfx2) == AIM_OK, "AIM-H5 to WFX");
        if (check_constraint_of(wfx2, want, "AIM-H5 written back to WFX")) return 1;
        CHECK(aim_convert_container(h5, js) == AIM_OK, "AIM-H5 to JSON");
        if (read_file_text(js, &txt)) return 1;
        CHECK(strstr(txt, "\"gasscf_constraint\"") != NULL && strstr(txt, want) != NULL, "the JSON container does not carry the constraint");
        free(txt);
        CHECK(aim_json_import_to_h5(js, h5b) == AIM_OK, "JSON to AIM-H5");
        if (check_constraint_of(h5b, want, "JSON imported to AIM-H5")) return 1;
    }
    (void)remove(wfx); (void)remove(h5); (void)remove(js); (void)remove(h5b); (void)remove(wfx2);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(seed);
    return 0;
}

static int run_projection_error(void)
{
    double matrix = 0.0;
    CHECK(aim_gas_sym_proj_apply(NULL, &matrix) == AIM_ERR_ARG,
          "a null symmetry state must return an error instead of silently skipping projection");
    CHECK(aim_gas_sym_proj_apply(NULL, NULL) == AIM_ERR_ARG,
          "a null matrix must return an error instead of silently skipping projection");
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s water|ethylene|ethylene_noisy|n2|n2_66|o2|ch2|oh_pi|methane_ras|ch3_default|ci_model|ch3_converged|honest|constraint_io|projection_error\n", argv[0]);
        return 2;
    }
    if (strcmp(argv[1], "ci_model") == 0) return run_ci_model();
    if (strcmp(argv[1], "ch3_converged") == 0) return run_converged();
    if (strcmp(argv[1], "honest") == 0) return run_honest();
    if (strcmp(argv[1], "constraint_io") == 0) return run_constraint_io();
    if (strcmp(argv[1], "projection_error") == 0) return run_projection_error();
    return run_case(argv[1]);
}
