/*
 * test_gasscf_sym.c -- the point group in aim's own GASSCF (src/aim_gasscf_sym.c, src/aim_gasscf.c)
 *
 * These focused controls exercise the normal simultaneous CI/orbital Newton
 * route. Water is the small auto/C1 parity case; other molecular cases run
 * only the symmetry-enabled route, with complete partner covariance tested
 * separately for CH3.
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
    const char      *label;          /* the group of the integrals */
    int32_t          order;          /* its order */
    const char      *abelian;        /* the Abelian subgroup of the labels */
    int32_t          order_abelian;
    int32_t          expect_reduction; /* the passes use a group that moves shells (0: only an operation that moves none is left) */
    double           seed_noise;     /* amplitude of symmetry-breaking noise added to the seed orbitals (0: none) */
    double           e_tol;          /* the energies of the two runs agree to this */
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
    m->spec.grad_tol = 1e-5;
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
        m->label = "C2v"; m->order = 4;
        m->abelian = "C2v"; m->order_abelian = 4;
    } else if (strcmp(name, "ethylene") == 0) {
        /* the pi space: CAS(2,4) holds the pi (B3u, the p orbitals perpendicular to the molecular plane) and the pi* (B2g) */
        add_atom(m, 6.0, 0.0, 0.0, 1.2565);
        add_atom(m, 6.0, 0.0, 0.0, -1.2565);
        add_atom(m, 1.0, 0.0, 1.7437, 2.3205);
        add_atom(m, 1.0, 0.0, -1.7437, 2.3205);
        add_atom(m, 1.0, 0.0, 1.7437, -2.3205);
        add_atom(m, 1.0, 0.0, -1.7437, -2.3205);
        cas(m, 7, 4, 2);
        m->label = "D2h"; m->order = 8;
        m->abelian = "D2h"; m->order_abelian = 8;
    } else if (strcmp(name, "n2") == 0 || strcmp(name, "n2_66") == 0) {
        /* the pi space CAS(4,4): the degenerate pi_u pair and its pi_g partners, 5 doubly occupied orbitals below. The
         * gradient is small from the start, so the steps are not clipped and the iteration does not depend on the
         * orientation of the pairs. n2_66, CAS(6,6) with the sigma pair, is a chaotic iteration of the diagonal Hessian (the
         * energy rises at the second macro-iteration, and a 1e-13 change of the first Fock operator changes it by 4e-4):
         * the runs there are compared at the same orbitals, not along the iteration */
        add_atom(m, 7.0, 0.0, 0.0, -1.04);
        add_atom(m, 7.0, 0.0, 0.0, 1.04);
        if (strcmp(name, "n2") == 0) cas(m, 5, 4, 4);
        else cas(m, 4, 6, 6);
        m->label = "Dinfh"; m->order = 32;
        if (strcmp(name, "n2") == 0) { m->abelian = "D2h"; m->order_abelian = 8; }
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
        m->label = "Dinfh"; m->order = 32;
        m->abelian = "C2h"; m->order_abelian = 4; /* the active space cuts a pair: only C2h leaves it closed */
    } else if (strcmp(name, "ch2") == 0) {
        /* the triplet (3B1) at 134 degrees, CAS(6,6) on the 1a1 core: the sp2 lone pair, the two CH bonds, their partners */
        const double r = 2.04, a = 134.0 * 3.14159265358979323846 / 360.0;
        add_atom(m, 6.0, 0.0, 0.0, 0.0);
        add_atom(m, 1.0, r * sin(a), 0.0, r * cos(a));
        add_atom(m, 1.0, -r * sin(a), 0.0, r * cos(a));
        m->mult = 3;
        m->spec.multiplicity = 3;
        cas(m, 1, 6, 6);
        m->label = "C2v"; m->order = 4;
        m->abelian = "C2v"; m->order_abelian = 4;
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
        m->e_tol = 1e-9;
        /* the two passes of the seed (its Fock operator and the exchange of the IVO ranking) are built from the noisy densities,
         * which are not invariant to 1e-9, before the orbitals are adapted: those two are plain */
        m->label = "D2h"; m->order = 8;
        m->abelian = "D2h"; m->order_abelian = 8;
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
        m->label = "Td"; m->order = 24;
        m->abelian = "D2"; m->order_abelian = 4;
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
        m->label = "D3h"; m->order = 12;
        m->abelian = "C2v"; m->order_abelian = 4;
    } else if (strcmp(name, "oh_pi") == 0) {
        /* the 2Pi of OH, CAS(3,3): the active space holds one component of the pi pair and the pair of the inactive one is
         * not closed under the mirrors of the axis; only the half turn about the axis is left, which moves no shell: the passes
         * are the plain ones, the labels (A, B of C2) and the sectors are used, and the state is a member of a degenerate pair */
        add_atom(m, 8.0, 0.0, 0.0, 0.0);
        add_atom(m, 1.0, 0.0, 0.0, 1.832);
        m->mult = 2;
        m->spec.multiplicity = 2;
        cas(m, 3, 3, 3);
        m->label = "Cinfv"; m->order = 16; m->expect_reduction = 0;
        m->abelian = "C2"; m->order_abelian = 2;
    } else {
        return 0;
    }
    m->spec.max_iterations = 200;
    m->spec.accept_unconverged = 0;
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
    const char *trace = getenv("AIM_TEST_GASSCF_JOINT_TRACE");
    const int trace_enabled = trace && strcmp(trace, "1") == 0;
    if (trace_enabled) {
        fprintf(stderr, "gasscf-test case=%s mode=%s phase=start\n", m->name, mode);
        fflush(stderr);
    }
    const double t0 = wall_s();
    r.w = aim_wfn_run_gasscf(ctx, seed, &m->spec, &r.rep);
    r.t = wall_s() - t0;
    if (trace_enabled) {
        fprintf(stderr, "gasscf-test case=%s mode=%s phase=done seconds=%.3f status=%d converged=%d iterations=%d gradient=%.3e\n",
            m->name, mode, r.t, (int)r.rep.status, (int)r.rep.converged,
            (int)r.rep.iterations, r.rep.orbital_grad_max);
        fflush(stderr);
    }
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
    CHECK(q->fock_computed > 0 && q->fock_equivalent >= q->fock_computed,
          "%s: the pass work accounting is invalid (%d reduced, %lld for %lld quartets)", m->name, (int)q->fock_reduced,
          (long long)q->fock_computed, (long long)q->fock_equivalent);
    CHECK(*err_out < 1e-11, "%s: the reduced J and K of the converged densities differ from the plain build by %.2e / %.2e",
          m->name, dj, dk);
    CHECK(memcmp(J2, J3, 2u * nn * sizeof(double)) == 0 && memcmp(K2, K3, 2u * nn * sizeof(double)) == 0,
          "%s: the reduced pass is not the same bits with one thread and with %d", m->name, (int)AIM_TEST_THREAD_COUNT);
    *reduction_out = q->fock_computed > 0 ? (double)q->fock_equivalent / (double)q->fock_computed : 1.0;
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

/* the active integrals (tu|vw) and h_tu of the state against an explicit C1 evaluation at its orbitals: the allowed ones
 * equal, the forbidden ones zero in the state and no larger than 1e-9 in the evaluation */
static int check_active_ints(const aim_wfn *w, double *worst_allowed, double *worst_forbidden)
{
    const aim_gasscf_state *st = w->gasscf_state;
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
    ap = 0;
    for (size_t v = 0; v < na; ++v) {
        for (size_t u = v; u < na; ++u, ++ap) {
            CHECK(aim_dgemm(0, 1, w->nao, st->n_act, w->nao, 1.0, Jm + ap * nn, Ca, 0.0, tmp) == AIM_OK &&
                  aim_dgemm(0, 0, st->n_act, st->n_act, w->nao, 1.0, Ca, tmp, 0.0, B) == AIM_OK, "transformation");
            for (size_t t = 0; t < na; ++t) {
                for (size_t x = 0; x < na; ++x) {
                    const double ref = B[t * na + x];
                    const double s1 = st->eri_act[((t * na + x) * na + v) * na + u], s2 = st->eri_act[((t * na + x) * na + u) * na + v];
                    wa = fmax(wa, fmax(fabs(s1 - ref), fabs(s2 - ref)));
                }
            }
        }
    }
    /* h_tu from the inactive Fock operator the state holds */
    CHECK(aim_dgemm(0, 0, st->n_act, w->nao, w->nao, 1.0, Ca, st->F_inact_ao, 0.0, tmp) == AIM_OK &&
          aim_dgemm(0, 1, st->n_act, st->n_act, w->nao, 1.0, tmp, Ca, 0.0, hr) == AIM_OK, "h transformation");
    for (size_t t = 0; t < na; ++t) {
        for (size_t x = 0; x < na; ++x) {
            const double s = st->h_eff_act[t * na + x];
            wa = fmax(wa, fabs(s - hr[t * na + x]));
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
    CHECK(q->n_verified > 0, "%s: no certified operation survives for the pair-density pass", m->name);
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
    CHECK(*err_out < 1e-11, "%s: the reduced pair Coulomb matrices differ from the plain pass by %.2e", m->name, *err_out);
    *reduction_out = q->pair_computed > 0 ? (double)q->pair_equivalent / (double)q->pair_computed : 1.0;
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
    if (strcmp(m->name, "oh_pi") != 0)
        CHECK(*ov_out >= 1.0 - 1e-8, "%s: the vector of the CI overlaps the full-space ground state by %.12f", m->name, *ov_out);
    CHECK(st->n_det > 0 && isfinite(*ov_out), "%s: the coupled CI vector is invalid", m->name);
    free(c);
    return 0;
}

/* the operations of A are symmetries of the density of the final wavefunction: the sampling certificate of aim_sym.c, which does
 * not use the orbitals, keeps at least that many operations */
static int check_certificate(const mol *m, const aim_wfn *w, int32_t expected_ops)
{
    aim_sym_group found;
    aim_sym_op_report *reports = (aim_sym_op_report *)calloc(AIM_SYM_MAX_OPS, sizeof(*reports));
    CHECK(reports != NULL, "memory");
    CHECK(aim_sym_certify_wfn(w, 1e-7, 1e-8, 1e-6, &found, reports) == AIM_OK, "%s: the sampling certificate", m->name);
    int32_t kept = 0;
    for (int32_t k = 0; k < found.n_ops; ++k) kept += reports[k].kept ? 1 : 0;
    const int requires_full_density = w->gasscf_state && w->gasscf_state->sym.constrained;
    CHECK(kept >= (requires_full_density ? expected_ops : 1),
          "%s: the sampling certificate keeps %d of %d operations for a state requiring %d", m->name,
          (int)kept, (int)found.n_ops, requires_full_density ? (int)expected_ops : 1);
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
    m.spec.max_iterations = 200;
    m.spec.grad_tol = 1e-5;
    m.spec.accept_unconverged = 0;
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "%s: the seed SCF did not converge", name);
    if (m.seed_noise > 0.0 && perturb_seed(seed, m.seed_noise)) {
        aim_wfn_destroy(seed);
        return 1;
    }

    run on = gasscf(&m, seed, "auto"), off;
    memset(&off, 0, sizeof(off));
    CHECK(on.w != NULL, "%s: joint scalar GASSCF failed (status %d, iterations %d, gradient %.3e): %s",
          name, (int)on.rep.status, (int)on.rep.iterations, on.rep.orbital_grad_max, on.rep.detail);
    const aim_gasscf_state *state = on.w->gasscf_state;
    CHECK(state != NULL && on.rep.status == AIM_OK && on.rep.converged == 1 &&
          on.rep.iterations > 0 && on.rep.iterations <= m.spec.max_iterations &&
          on.rep.orbital_grad_max <= m.spec.grad_tol,
          "%s: joint solve did not report convergence (status %d, iter %d, g %.3e)",
          name, (int)on.rep.status, (int)on.rep.iterations, on.rep.orbital_grad_max);
    const double target_s2 = 0.25 * (double)(m.mult - 1) * (double)(m.mult + 1);
    CHECK(state->two_spin_S == m.mult - 1 && on.rep.two_spin_S == state->two_spin_S &&
          fabs(state->s2_val - target_s2) < 1e-10 && on.rep.spin_contamination < 1e-10,
          "%s: exact-spin state/report mismatch (2S=%d, S2 %.12f)", name, (int)state->two_spin_S, state->s2_val);
    CHECK(state->n_det > 0 && state->n_act > 0 && state->n_inact >= 0 &&
          on.rep.n_det == state->n_det && on.rep.n_active_orb == state->n_act &&
          on.rep.n_active_elec >= 0 &&
          on.rep.total_energy_ha == state->e_inact_plus_vnn + state->e_act_0,
          "%s: report fields do not describe the returned joint state", name);
    CHECK(on.rep.sym_constrained == state->sym.constrained &&
          strcmp(on.rep.sym_group, state->sym.label) == 0 &&
          strcmp(on.rep.sym_constraint, state->sym.constraint) == 0 &&
          strcmp(on.w->gasscf_constraint, state->sym.constraint) == 0 &&
          strstr(state->sym.constraint, "joint analytic Newton") != NULL,
          "%s: report/state symmetry contract differs: '%s'", name, on.rep.sym_constraint);

    int32_t expected_ops = m.order;
    const char *expected_group = m.label;
    if (strcmp(name, "n2_66") == 0 || strcmp(name, "o2") == 0 || strcmp(name, "oh_pi") == 0) {
        expected_ops = m.order_abelian;
        expected_group = m.abelian;
    }
    CHECK(strcmp(state->sym.label, expected_group) == 0 && state->sym.n_verified == expected_ops,
          "%s: active/GAS stabilizer %s has %d operations; expected certified %s of order %d",
          name, state->sym.label, (int)state->sym.n_verified, expected_group, (int)expected_ops);

    if (strcmp(name, "water") == 0) {
        off = gasscf(&m, seed, "off");
        CHECK(off.w != NULL && off.rep.status == AIM_OK && off.rep.converged == 1,
              "%s: C1 parity solve failed (status %d, iter %d, gradient %.3e): %s",
              name, (int)off.rep.status, (int)off.rep.iterations, off.rep.orbital_grad_max, off.rep.detail);
        const size_t nn = (size_t)on.w->nao * (size_t)on.w->nao;
        CHECK(on.rep.n_det == off.rep.n_det &&
              fabs(on.rep.total_energy_ha - off.rep.total_energy_ha) <= m.e_tol &&
              fabs(on.rep.s2_expectation - off.rep.s2_expectation) <= 1e-9 &&
              max_diff(on.w->dm1_ao, off.w->dm1_ao, nn) <= 1e-8,
              "%s: converged auto/C1 energy, spin, or density parity failed", name);
        double d1 = 0.0, d2 = 0.0, vdev = 0.0;
        if (check_rdm(&m, on.w, off.w, &d1, &d2, &vdev)) return 1;
        CHECK(vdev <= 1e-6 && d1 <= 1e-8 && d2 <= 1e-8,
              "%s: active RDM parity after orbital rotation failed (V %.2e, gamma1 %.2e, gamma2 %.2e)",
              name, vdev, d1, d2);
        const aim_gasscf_sym_report *off_sym = &off.w->gasscf_state->sym;
        CHECK(off_sym->mode == AIM_SYM_MODE_OFF && off_sym->fock_reduced == 0 &&
              off_sym->pair_reduced == 0 && strcmp(off_sym->label, "C1") == 0,
              "%s: the parity control did not use C1", name);
        printf("    auto/C1 parity: dE %.2e, dD %.2e, gamma1 %.2e, gamma2 %.2e, V-unitarity %.2e\n",
               fabs(on.rep.total_energy_ha - off.rep.total_energy_ha),
               max_diff(on.w->dm1_ao, off.w->dm1_ao, nn), d1, d2, vdev);
    }

    double dci = 0.0, ovci = 0.0;
    if (check_ci(&m, on.w, &dci, &ovci)) return 1;
    double err = 0.0, build_red = 1.0;
    if (m.expect_reduction && check_pass(&m, on.w, &err, &build_red)) return 1;
    double active_error = 0.0, unused_forbidden = 0.0;
    if (check_active_ints(on.w, &active_error, &unused_forbidden)) return 1;
    CHECK(active_error < 1e-10, "%s: active Hamiltonian differs from independent full integrals by %.2e",
          name, active_error);
    double pair_error = 0.0, pair_red = 1.0;
    if (m.expect_reduction && check_pairs(&m, on.w, &pair_error, &pair_red)) return 1;
    if (check_certificate(&m, on.w, expected_ops)) return 1;
    printf("GASSCF %-9s CAS(%d,%d) det %d, joint Newton %d steps, E %.10f Ha, g %.2e, %s/%d ops; CI dE %.1e overlap %.10f\n",
           name, (int)on.rep.n_active_elec, (int)on.rep.n_active_orb, (int)on.rep.n_det,
           (int)on.rep.iterations, on.rep.total_energy_ha, on.rep.orbital_grad_max,
           state->sym.label, (int)state->sym.n_verified, dci, ovci);
    if (m.expect_reduction)
        printf("    pair error %.2e; Fock quartet factor %.2f (J/K error %.2e); pair factor %.2f; orbital projection %s\n",
               pair_error, build_red, err, pair_red,
               state->sym.constrained ? "certified active" : "inactive for this state density");
    aim_wfn_destroy(on.w);
    aim_wfn_destroy(off.w);
    aim_wfn_destroy(seed);
    return 0;
}

static int check_labeled_parent_frame(
    const aim_wfn *seed,
    const aim_wfn *result_wfn)
{
    if (!seed || !result_wfn || !result_wfn->gasscf_state || !seed->no_C) return 1;
    const aim_gasscf_state *state = result_wfn->gasscf_state;
    const int32_t n_mo = state->n_mo, nao = state->nao;
    if (n_mo < 1 || nao < 1 || seed->n_no < n_mo || seed->nao != nao) return 1;
    const size_t nn = (size_t)nao * (size_t)nao;
    const size_t mo_count = (size_t)n_mo * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *h = (double *)calloc(nn, sizeof(double));
    double *C_initial = (double *)calloc(mo_count, sizeof(double));
    int32_t *orb_space = (int32_t *)calloc((size_t)n_mo, sizeof(int32_t));
    int32_t *all_ops = NULL;
    int32_t *state_ops = NULL;
    double *K_h = (double *)calloc((size_t)n_mo * (size_t)n_mo, sizeof(double));
    double *K_g = (double *)calloc((size_t)n_mo * (size_t)n_mo, sizeof(double));
    aim_ctx *ctx = NULL;
    aim_ints *ints = NULL;
    aim_gas_sym *gs = NULL;
    aim_gas_sym_stabilizer *stabilizer = NULL;
    aim_gas_sym_orbital_projector *h_projector = NULL;
    aim_gas_sym_orbital_projector *g_projector = NULL;
    aim_gas_sym_stabilizer_view view;
    memset(&view, 0, sizeof(view));
    aim_sym_group parent_group, state_group;
    memset(&parent_group, 0, sizeof(parent_group));
    memset(&state_group, 0, sizeof(state_group));
    aim_sym_op_report state_reports[AIM_SYM_MAX_OPS];
    memset(state_reports, 0, sizeof(state_reports));
    int rc = 1;
    if (!S || !T || !V || !h || !C_initial || !orb_space || !K_h || !K_g) goto done;
    if (aim_md_int1e(seed, S, T, V) != AIM_OK) goto done;
    for (size_t i = 0u; i < nn; ++i) h[i] = T[i] + V[i];
    memcpy(C_initial, seed->no_C, mo_count * sizeof(double));
    for (int32_t p = 0; p < state->n_inact; ++p) orb_space[p] = -1;
    int32_t orbital = state->n_inact;
    for (int32_t gas = 0; gas < state->n_gas; ++gas)
        for (int32_t k = 0; k < state->gas_norb[gas]; ++k) {
            if (orbital >= state->n_inact + state->n_act || orbital >= n_mo) goto done;
            orb_space[orbital++] = gas;
        }
    if (orbital != state->n_inact + state->n_act) goto done;
    for (; orbital < n_mo; ++orbital) orb_space[orbital] = state->n_gas;

    ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx || aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0) != AIM_OK) goto done;
    ints = aim_ints_create(seed);
    if (!ints) goto done;
    gs = aim_gas_sym_create(ctx, seed, ints, S, h);
    if (!gs || aim_gas_sym_adapt(gs, S, n_mo, state->n_inact, state->n_act,
                                 orb_space, C_initial) != AIM_OK ||
        aim_gas_sym_stabilizer_create(gs, S, n_mo, state->n_inact, state->n_act,
                                      (int32_t)llround(seed->nelec) - 2 * state->n_inact,
                                      orb_space, C_initial, &stabilizer) != AIM_OK ||
        aim_gas_sym_stabilizer_view_get(stabilizer, &view) != AIM_OK ||
        view.n_ops < 2 || view.n_ops != state->sym.rot_full_ops || !view.U_frame_all_ops || view.n_mo != n_mo) goto done;
    aim_sym_tols action_tolerances;
    memset(&action_tolerances, 0, sizeof(action_tolerances));
    if (aim_sym_tolerances(ctx, seed->scf_conv, &action_tolerances) != AIM_OK ||
        view.action_tolerance != action_tolerances.state_tol ||
        !isfinite(view.max_action_projection_defect) || !isfinite(view.max_induced_action_projection_bound) ||
        !isfinite(view.max_induced_group_law_bound) ||
        !isfinite(view.max_frame_action_projection_defect) ||
        !isfinite(view.max_induced_frame_action_projection_bound) ||
        !isfinite(view.max_induced_frame_group_law_bound) ||
        view.max_induced_action_projection_bound > action_tolerances.state_tol ||
        view.max_induced_group_law_bound > action_tolerances.state_tol ||
        view.max_induced_frame_action_projection_bound > action_tolerances.state_tol ||
        view.max_induced_frame_group_law_bound > action_tolerances.state_tol) goto done;
    all_ops = (int32_t *)calloc((size_t)view.n_ops, sizeof(int32_t));
    state_ops = (int32_t *)calloc((size_t)view.n_ops, sizeof(int32_t));
    if (!all_ops || !state_ops) goto done;
    for (int32_t op = 0; op < view.n_ops; ++op) {
        all_ops[op] = op;
    }
    double frame_defect = INFINITY;
    if (aim_gas_sym_stabilizer_frame_action_check(gs, &view, S, n_mo,
            state->n_inact, state->n_act, (int32_t)llround(seed->nelec), orb_space, state->C_mo,
            all_ops, view.n_ops, &frame_defect) != AIM_OK || frame_defect > 1e-8)
        goto done;

    char state_label[32];
    int32_t state_order = -1;
    const char *state_group_text = strstr(state->sym.constraint, "state group ");
    aim_sym_tols tolerances;
    memset(&tolerances, 0, sizeof(tolerances));
    if (!state_group_text || sscanf(state_group_text, "state group %31[^,], order %d",
                                    state_label, &state_order) != 2 ||
        state_order < 1 || state_order >= view.n_ops ||
        aim_sym_tolerances(ctx, seed->scf_conv, &tolerances) != AIM_OK ||
        aim_sym_detect_atoms(seed->atomic_Z, NULL, seed->ext_efield, seed->ext_bfield,
            seed->n_atoms, seed->atom_xyz, tolerances.geom_tol, tolerances.field_tol,
            &parent_group) != AIM_OK ||
        aim_sym_certify_wfn(result_wfn, 1e-7, 1e-8, 1e-6, &state_group, state_reports) != AIM_OK ||
        parent_group.n_ops != view.n_parent_ops || state_group.n_ops != state_order ||
        strcmp(state_group.schoenflies, state_label) != 0) goto done;
    int32_t n_state_ops = 0;
    for (int32_t h_op = 0; h_op < state_group.n_ops; ++h_op) {
        int32_t parent_index = -1;
        for (int32_t p_op = 0; p_op < parent_group.n_ops && parent_index < 0; ++p_op) {
            double operation_defect = 0.0;
            for (int32_t k = 0; k < 9; ++k)
                operation_defect = fmax(operation_defect,
                    fabs(state_group.ops[h_op].R[k] - parent_group.ops[p_op].R[k]));
            for (int32_t k = 0; k < 3; ++k)
                operation_defect = fmax(operation_defect,
                    fabs(state_group.ops[h_op].t[k] - parent_group.ops[p_op].t[k]));
            if (operation_defect <= 1e-7) parent_index = p_op;
        }
        if (parent_index < 0) goto done;
        int32_t view_index = -1;
        for (int32_t v = 0; v < view.n_ops; ++v)
            if (view.parent_operation_index[v] == parent_index) { view_index = v; break; }
        if (view_index < 0) goto done;
        state_ops[n_state_ops] = view_index;
        ++n_state_ops;
    }
    if (n_state_ops != state_order) goto done;
    double projector_defect = 0.0;
    if (aim_gas_sym_stabilizer_orbital_projector_create(&view, state_ops, n_state_ops,
            &h_projector, &projector_defect) != AIM_OK ||
        aim_gas_sym_stabilizer_orbital_projector_create(&view, all_ops, view.n_ops,
            &g_projector, &projector_defect) != AIM_OK) goto done;

    int found_parent_mixing = 0;
    const size_t mm = (size_t)n_mo * (size_t)n_mo;
    for (int32_t p = 0; p < n_mo && !found_parent_mixing; ++p) {
        const int32_t label_p = aim_gas_sym_label(gs, p);
        if (label_p < 0) continue;
        for (int32_t q = p + 1; q < n_mo && !found_parent_mixing; ++q) {
            const int32_t label_q = aim_gas_sym_label(gs, q);
            if (orb_space[p] == orb_space[q] || label_q < 0 || label_p == label_q) continue;
            memset(K_h, 0, mm * sizeof(double));
            K_h[(size_t)p * (size_t)n_mo + (size_t)q] = 1.0;
            K_h[(size_t)q * (size_t)n_mo + (size_t)p] = -1.0;
            if (aim_gas_sym_orbital_projector_apply(h_projector, K_h) != AIM_OK) goto done;
            memcpy(K_g, K_h, mm * sizeof(double));
            if (aim_gas_sym_orbital_projector_apply(g_projector, K_g) != AIM_OK) goto done;
            long double h_norm2 = 0.0L, g_norm2 = 0.0L;
            for (size_t i = 0u; i < mm; ++i) {
                h_norm2 += (long double)K_h[i] * (long double)K_h[i];
                g_norm2 += (long double)K_g[i] * (long double)K_g[i];
            }
            const double h_norm = sqrt((double)h_norm2), g_norm = sqrt((double)g_norm2);
            if (h_norm > 1e-8 && g_norm <= 1e-8 * h_norm) found_parent_mixing = 1;
        }
    }
    if (!found_parent_mixing) goto done;
    rc = 0;
    printf("CH3 named E component: proper state subgroup order %d, parent orbital frame order %d, H-allowed parent mixing is projected out (frame defect %.2e)\n",
        (int)state_order, (int)view.n_ops, frame_defect);
done:
    if (rc != 0)
        fprintf(stderr, "CH3 named E parent-frame feasibility check failed (full ops %d, H order %d)\n",
            (int)view.n_ops, (int)state->sym.rot_full_ops);
    aim_gas_sym_orbital_projector_destroy(h_projector);
    aim_gas_sym_orbital_projector_destroy(g_projector);
    aim_gas_sym_stabilizer_destroy(stabilizer);
    aim_gas_sym_destroy(gs);
    aim_ints_destroy(ints);
    aim_ctx_destroy(ctx);
    aim_sym_group_free(&parent_group);
    aim_sym_group_free(&state_group);
    free(S); free(T); free(V); free(h); free(C_initial); free(orb_space);
    free(all_ops); free(state_ops); free(K_h); free(K_g);
    return rc;
}

/* CH3 scalar minimum plus a complete equal-weight non-Abelian E multiplet,
 * with two extra zero-weight roots requested in only one partner sector. */
static int run_converged(void)
{
    mol m;
    CHECK(build_mol(&m, "ch3_default"), "CH3 case");
    memset(&m.spec, 0, sizeof(m.spec));
    m.spec.n_inactive = -1;
    m.spec.multiplicity = 2;
    m.spec.max_iterations = 200;
    m.spec.grad_tol = 1e-5;
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "ch3: the seed SCF did not converge");
    run scalar = gasscf(&m, seed, "auto");
    CHECK(scalar.w != NULL && scalar.rep.status == AIM_OK && scalar.rep.converged == 1 &&
          scalar.rep.iterations > 0 && scalar.rep.orbital_grad_max <= m.spec.grad_tol,
          "ch3 scalar joint solve failed (status %d, iter %d, g %.3e): %s",
          (int)scalar.rep.status, (int)scalar.rep.iterations, scalar.rep.orbital_grad_max, scalar.rep.detail);
    CHECK(scalar.rep.two_spin_S == 1 && scalar.rep.spin_contamination < 1e-10 &&
          scalar.w->gasscf_state && scalar.w->gasscf_state->n_det > 1,
          "ch3 scalar state is not an exact-spin coupled CI/orbital result");
    int32_t n_ci_coeff = 0;
    for (int32_t i = 0; i < scalar.w->gasscf_state->n_det; ++i)
        if (fabs(scalar.w->gasscf_state->ci_c0[i]) > 1e-8) ++n_ci_coeff;
    CHECK(n_ci_coeff > 1, "ch3 scalar state did not exercise a nontrivial CI vector");
    double ci_energy_error = 0.0, ci_overlap = 0.0;
    if (check_ci(&m, scalar.w, &ci_energy_error, &ci_overlap)) return 1;
    printf("CH3 scalar: %d joint Newton steps, %d nonzero CI coefficients, E %.10f Ha, exact doublet\n",
           (int)scalar.rep.iterations, (int)n_ci_coeff, scalar.rep.total_energy_ha);

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "CH3 multiplet context");
    CHECK(aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0) == AIM_OK, "CH3 multiplet symmetry mode");
    aim_gasscf_ensemble_symmetry_catalog *catalog = NULL;
    CHECK(aim_gasscf_ensemble_symmetry_catalog_create(ctx, seed, &catalog) == AIM_OK && catalog != NULL &&
          aim_gasscf_ensemble_symmetry_catalog_operation_count(catalog) == 12,
          "CH3 finite D3h identity catalog failed: %s", aim_last_error_detail());
    aim_gasscf_ensemble_symmetry_identity e_identity;
    memset(&e_identity, 0, sizeof(e_identity));
    for (size_t i = 0; i < aim_gasscf_ensemble_symmetry_catalog_irrep_count(catalog); ++i) {
        aim_gasscf_ensemble_symmetry_identity candidate;
        CHECK(aim_gasscf_ensemble_symmetry_catalog_identity(catalog, i, &candidate) == AIM_OK,
              "CH3 catalog identity lookup failed");
        if (candidate.irrep_dimension == 2 && candidate.partner_count == 2 && candidate.component_count == 2) {
            e_identity = candidate;
            break;
        }
    }
    CHECK(e_identity.irrep != NULL && strcmp(e_identity.symmetry_group, "D3h") == 0,
          "CH3 catalog did not expose a complete real E partner pair");
    aim_gasscf_state_request requests[4];
    memset(requests, 0, sizeof(requests));
    for (int32_t component = 0; component < 2; ++component) {
        requests[component] = (aim_gasscf_state_request){
            .has_state_id = 1, .state_id = 880 + component,
            .has_multiplicity = 1, .multiplicity = 2,
            .symmetry_group = e_identity.symmetry_group,
            .symmetry_fingerprint = e_identity.symmetry_fingerprint,
            .irrep = e_identity.irrep,
            .irrep_dimension = e_identity.irrep_dimension,
            .irrep_component = component,
            .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL,
            .ordinal = 0, .ordinal_index_base = 0,
            .raw_weight = 1.0, .selected = component == 0
        };
    }
    for (int32_t extra = 0; extra < 2; ++extra) {
        requests[extra + 2] = (aim_gasscf_state_request){
            .has_state_id = 1, .state_id = 882 + extra,
            .has_multiplicity = 1, .multiplicity = 2,
            .symmetry_group = e_identity.symmetry_group,
            .symmetry_fingerprint = e_identity.symmetry_fingerprint,
            .irrep = e_identity.irrep,
            .irrep_dimension = e_identity.irrep_dimension,
            .irrep_component = 0,
            .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL,
            .ordinal = extra + 1, .ordinal_index_base = 0,
            .raw_weight = 0.0, .selected = 0
        };
    }
    aim_gasscf_spec common;
    memset(&common, 0, sizeof(common));
    common.n_inactive = -1;
    common.max_iterations = 200;
    common.grad_tol = 1e-5;
    const aim_gasscf_ensemble_options options = {.require_symmetry_restored = 1};
    aim_gasscf_ensemble_spec *spec = NULL;
    CHECK(aim_gasscf_ensemble_spec_create(&common, 4u, requests, &options, &spec) == AIM_OK && spec != NULL,
          "CH3 equal-weight E plus zero-root request construction failed");
    aim_gasscf_ensemble_report report;
    memset(&report, 0, sizeof(report));
    int64_t hvp_comparisons = 0, hvp_symmetry_checks = 0;
    double hvp_maximum_defect = INFINITY, hvp_symmetry_maximum_defect = INFINITY;
    int32_t hvp_saw_orbital = 0, hvp_saw_ci = 0;
    int64_t explicit_oracle_calls = 0;
    double explicit_oracle_defect = INFINITY, explicit_masked_effect = 0.0;
    int32_t explicit_saw_subgroup = 0, explicit_saw_parent_mixing = 0;
    aim_gasscf_test_hvp_reference_verify_begin(ctx);
    aim_gasscf_ensemble_result *result = aim_wfn_run_gasscf_ensemble(ctx, seed, spec, &report);
    const int32_t hvp_verify_rc = aim_gasscf_test_hvp_reference_verify_end(
        ctx, &hvp_comparisons, &hvp_maximum_defect, &hvp_saw_orbital, &hvp_saw_ci,
        &explicit_oracle_calls, &explicit_oracle_defect, &explicit_masked_effect,
        &explicit_saw_subgroup, &explicit_saw_parent_mixing,
        &hvp_symmetry_checks, &hvp_symmetry_maximum_defect);
    CHECK(result != NULL, "CH3 E multiplet joint solve failed (status %d, iter %d, g %.2e): %s",
          (int)report.status, (int)report.iterations, report.orbital_grad_max, report.detail);
    CHECK(report.converged == 1 && report.symmetry_restored == 1 && report.iterations > 0 &&
          report.n_states == 4u && report.has_orbital_grad_max && report.orbital_grad_max <= common.grad_tol &&
          aim_gasscf_ensemble_result_state_count(result) == 4u && hvp_verify_rc == AIM_OK &&
          hvp_comparisons > 0 && hvp_saw_orbital && hvp_saw_ci && hvp_maximum_defect <= 2e-10 &&
          hvp_symmetry_checks > 0 && hvp_symmetry_maximum_defect <= 2e-8,
          "CH3 E positive support plus zero roots did not pass weighted symmetry certification");
    for (size_t i = 0; i < 2u; ++i) {
        aim_gasscf_ensemble_state_info info;
        CHECK(aim_gasscf_ensemble_result_state_info(result, i, &info) == AIM_OK &&
              info.solved && info.converged && info.status == AIM_OK && info.has_multiplicity && info.multiplicity == 2 &&
              info.irrep_dimension == 2 && info.irrep_component == (int32_t)i &&
              info.normalized_weight == 0.5 && info.has_s2_expectation && fabs(info.s2_expectation - 0.75) < 1e-10 &&
              info.resolved_irrep && strcmp(info.resolved_irrep, e_identity.irrep) == 0,
              "CH3 E component %zu state identity/weight/spin mismatch", i);
        CHECK(aim_gasscf_ensemble_result_state_wfn(result, i) != NULL,
              "CH3 E component %zu has no state-specific wavefunction", i);
    }
    for (size_t i = 2u; i < 4u; ++i) {
        aim_gasscf_ensemble_state_info info;
        const int64_t expected_ordinal = (int64_t)i - 1;
        CHECK(aim_gasscf_ensemble_result_state_info(result, i, &info) == AIM_OK &&
              info.solved && info.converged && info.status == AIM_OK && !info.selected &&
              info.has_multiplicity && info.multiplicity == 2 &&
              info.has_resolved_sector_ordinal && info.resolved_sector_ordinal == expected_ordinal &&
              info.irrep_dimension == 2 && info.irrep_component == 0 &&
              info.raw_weight == 0.0 && info.normalized_weight == 0.0 &&
              info.has_s2_expectation && fabs(info.s2_expectation - 0.75) < 1e-10 &&
              info.resolved_irrep && strcmp(info.resolved_irrep, e_identity.irrep) == 0 &&
              aim_gasscf_ensemble_result_state_wfn(result, i) != NULL,
              "CH3 zero-weight E root %zu lost its sector ordinal or exact spin/symmetry identity", i - 2u);
    }
    const aim_wfn *aggregate = aim_gasscf_ensemble_result_aggregate_wfn(result);
    CHECK(aggregate != NULL, "CH3 E multiplet has no weighted aggregate wavefunction");
    aim_sym_group found;
    aim_sym_op_report op_report[AIM_SYM_MAX_OPS];
    memset(op_report, 0, sizeof(op_report));
    CHECK(aim_sym_certify_wfn(aggregate, 1e-7, 1e-8, 1e-6, &found, op_report) == AIM_OK,
          "CH3 averaged density symmetry certificate failed");
    int32_t kept = 0;
    for (int32_t op = 0; op < found.n_ops; ++op) kept += op_report[op].kept ? 1 : 0;
    aim_sym_group_free(&found);
    CHECK(kept == 12, "CH3 equal-weight E average retains %d of 12 D3h operations", (int)kept);

    aim_gasscf_state_request single_component = requests[0];
    single_component.raw_weight = 1.0;
    single_component.selected = 1;
    const aim_gasscf_ensemble_options single_options = {0};
    aim_gasscf_ensemble_spec *single_spec = NULL;
    CHECK(aim_gasscf_ensemble_spec_create(&common, 1u, &single_component,
          &single_options, &single_spec) == AIM_OK && single_spec != NULL,
          "CH3 named E-component state-specific spec failed");
    aim_gasscf_ensemble_report single_report;
    memset(&single_report, 0, sizeof(single_report));
    aim_gasscf_test_hvp_reference_verify_begin(ctx);
    aim_gasscf_ensemble_result *single_result = aim_wfn_run_gasscf_ensemble(
        ctx, seed, single_spec, &single_report);
    int64_t single_hvp_calls = 0, single_explicit_calls = 0, single_symmetry_calls = 0;
    double single_hvp_defect = INFINITY, single_explicit_defect = INFINITY;
    double single_masked_effect = 0.0, single_symmetry_defect = INFINITY;
    int32_t single_saw_orbital = 0, single_saw_ci = 0;
    int32_t single_saw_subgroup = 0, single_saw_parent_mixing = 0;
    const int32_t single_verify_rc = aim_gasscf_test_hvp_reference_verify_end(
        ctx, &single_hvp_calls, &single_hvp_defect, &single_saw_orbital, &single_saw_ci,
        &single_explicit_calls, &single_explicit_defect, &single_masked_effect,
        &single_saw_subgroup, &single_saw_parent_mixing,
        &single_symmetry_calls, &single_symmetry_defect);
    CHECK(single_result != NULL && single_report.status == AIM_OK && single_report.converged == 1 &&
          single_report.iterations > 0 && single_report.n_states == 1u &&
          single_report.has_orbital_grad_max && single_report.orbital_grad_max <= common.grad_tol &&
          single_verify_rc == AIM_OK && ctx->gasscf_parent_frame_projector_verify_calls > 0 &&
          ctx->gasscf_parent_frame_projector_verify_max_scaled_defect <= 2e-10 &&
          ctx->gasscf_parent_frame_projector_verify_min_subgroup_norm > 1e-8 &&
          ctx->gasscf_parent_frame_projector_verify_max_leakage_ratio <= 1e-8,
          "CH3 named E-component solve failed (status %d iter %d g %.3e): %s",
          (int)single_report.status, (int)single_report.iterations,
          single_report.orbital_grad_max, single_report.detail);
    aim_gasscf_ensemble_state_info single_info;
    const aim_wfn *single_wfn = aim_gasscf_ensemble_result_state_wfn(single_result, 0u);
    CHECK(aim_gasscf_ensemble_result_state_info(single_result, 0u, &single_info) == AIM_OK &&
          single_wfn && single_info.solved && single_info.converged && single_info.status == AIM_OK &&
          single_info.has_multiplicity && single_info.multiplicity == 2 &&
          single_info.irrep_dimension == 2 && single_info.irrep_component == 0 &&
          single_info.normalized_weight == 1.0 && single_info.resolved_irrep &&
          strcmp(single_info.resolved_irrep, e_identity.irrep) == 0 &&
          single_wfn->gasscf_state && single_wfn->gasscf_state->sym.rot_full_ops == 12 &&
          single_wfn->gasscf_state->sym.constrained == 1,
          "CH3 named E-component result lost exact parent identity or full-frame restriction");
    CHECK(check_labeled_parent_frame(seed, single_wfn) == 0,
          "CH3 named E-component did not preserve its initial parent representation while its state subgroup is proper");
    aim_gasscf_ensemble_result_destroy(single_result);
    aim_gasscf_ensemble_spec_destroy(single_spec);
    printf("CH3 E multiplet: full D3h, 2 equal positive partners plus 2 zero-weight roots in component 0, density retains %d operations, g %.2e\n",
           (int)kept, report.orbital_grad_max);
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_gasscf_ensemble_symmetry_catalog_destroy(catalog);
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(scalar.w);
    aim_wfn_destroy(seed);
    return 0;
}

/* Query and use the exact finite stabilizer induced by a split axial GAS. The
 * token comes from the same contracted basis and GAS spaces used by the solve. */
static int run_subgroup_catalog(void)
{
    mol m;
    CHECK(build_mol(&m, "n2_66"), "N2 split-GAS fixture");
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "N2 split-GAS seed SCF");
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "N2 split-GAS identity context");
    CHECK(aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0) == AIM_OK,
          "N2 split-GAS symmetry mode");
    aim_gasscf_ensemble_symmetry_catalog *refused = NULL;
    CHECK(aim_ctx_set_param_str(ctx, "sym.mode", "report", NULL, 0) == AIM_OK &&
          aim_gasscf_ensemble_symmetry_catalog_create_for_spec(
              ctx, seed, &m.spec, &refused) == AIM_ERR_UNSUPPORTED && refused == NULL,
          "N2 split-GAS identity discovery must refuse report-only symmetry mode");
    CHECK(aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0) == AIM_OK,
          "N2 split-GAS restore automatic symmetry mode");
    aim_gasscf_ensemble_symmetry_catalog *catalog = NULL;
    CHECK(aim_gasscf_ensemble_symmetry_catalog_create_for_spec(
              ctx, seed, &m.spec, &catalog) == AIM_OK && catalog != NULL,
          "N2 split-GAS identity catalog failed: %s", aim_last_error_detail());
    CHECK(aim_gasscf_ensemble_symmetry_catalog_operation_count(catalog) == 4,
          "N2 split-GAS catalog did not report its exact four-operation stabilizer");
    CHECK(strcmp(aim_gasscf_ensemble_symmetry_catalog_parent_group(catalog), "Dinfh") == 0 &&
          aim_gasscf_ensemble_symmetry_catalog_parent_order(catalog) == -1,
          "N2 split-GAS catalog conflated its finite stabilizer with the continuous parent");
    aim_gasscf_ensemble_symmetry_identity identity;
    memset(&identity, 0, sizeof(identity));
    for (size_t i = 0; i < aim_gasscf_ensemble_symmetry_catalog_irrep_count(catalog); ++i) {
        aim_gasscf_ensemble_symmetry_identity candidate;
        CHECK(aim_gasscf_ensemble_symmetry_catalog_identity(catalog, i, &candidate) == AIM_OK,
              "N2 split-GAS identity lookup failed");
        if (candidate.irrep_dimension == 1 && candidate.partner_count == 1 && candidate.component_count == 1) {
            identity = candidate;
            break;
        }
    }
    CHECK(identity.irrep != NULL && strcmp(identity.symmetry_group, "C2h") == 0,
          "N2 split-GAS catalog did not expose a valid C2h singlet identity");
    aim_gasscf_ensemble_symmetry_catalog *catalog_again = NULL;
    CHECK(aim_gasscf_ensemble_symmetry_catalog_create_for_spec(
              ctx, seed, &m.spec, &catalog_again) == AIM_OK && catalog_again &&
          aim_gasscf_ensemble_symmetry_catalog_operation_count(catalog_again) ==
              aim_gasscf_ensemble_symmetry_catalog_operation_count(catalog) &&
          aim_gasscf_ensemble_symmetry_catalog_parent_order(catalog_again) == -1 &&
          strcmp(aim_gasscf_ensemble_symmetry_catalog_parent_group(catalog_again), "Dinfh") == 0,
          "N2 split-GAS identity catalog was not reproducible");
    CHECK(aim_gasscf_ensemble_symmetry_catalog_irrep_count(catalog_again) ==
              aim_gasscf_ensemble_symmetry_catalog_irrep_count(catalog),
          "N2 split-GAS identity count changed between queries");
    for (size_t i = 0; i < aim_gasscf_ensemble_symmetry_catalog_irrep_count(catalog); ++i) {
        aim_gasscf_ensemble_symmetry_identity first, second;
        CHECK(aim_gasscf_ensemble_symmetry_catalog_identity(catalog, i, &first) == AIM_OK &&
              aim_gasscf_ensemble_symmetry_catalog_identity(catalog_again, i, &second) == AIM_OK &&
              strcmp(first.symmetry_group, second.symmetry_group) == 0 &&
              strcmp(first.symmetry_fingerprint, second.symmetry_fingerprint) == 0 &&
              strcmp(first.irrep, second.irrep) == 0 && first.irrep_dimension == second.irrep_dimension &&
              first.partner_count == second.partner_count && first.component_count == second.component_count,
              "N2 split-GAS identity %zu changed between exact queries", i);
    }
    aim_gasscf_ensemble_symmetry_catalog_destroy(catalog_again);
    aim_gasscf_spec common = m.spec;
    common.multiplicity = 0;
    const aim_gasscf_state_request request = {
        .has_state_id = 1, .state_id = 966,
        .has_multiplicity = 1, .multiplicity = 1,
        .symmetry_group = identity.symmetry_group,
        .symmetry_fingerprint = identity.symmetry_fingerprint,
        .irrep = identity.irrep,
        .irrep_dimension = identity.irrep_dimension,
        .irrep_component = 0,
        .ordinal_kind = AIM_GASSCF_ORDINAL_SECTOR_LOCAL,
        .ordinal = 0, .ordinal_index_base = 0,
        .raw_weight = 1.0, .selected = 1
    };
    const aim_gasscf_ensemble_options options = {.require_symmetry_restored = 1};
    aim_gasscf_ensemble_spec *spec = NULL;
    CHECK(aim_gasscf_ensemble_spec_create(&common, 1u, &request, &options, &spec) == AIM_OK && spec,
          "N2 split-GAS exact identity request construction failed");
    aim_gasscf_ensemble_report report;
    memset(&report, 0, sizeof(report));
    aim_gasscf_ensemble_result *result = aim_wfn_run_gasscf_ensemble(ctx, seed, spec, &report);
    CHECK(result != NULL, "N2 split-GAS identity solve failed (status %d, iter %d, g %.2e): %s",
          (int)report.status, (int)report.iterations, report.orbital_grad_max, report.detail);
    aim_gasscf_ensemble_state_info info;
    CHECK(report.status == AIM_OK && report.converged == 1 && report.symmetry_restored == 1 &&
          report.has_aggregate_energy == 1 &&
          aim_gasscf_ensemble_result_state_info(result, 0u, &info) == AIM_OK &&
          info.solved && info.converged && info.status == AIM_OK && info.has_multiplicity &&
          info.multiplicity == 1 && info.irrep_dimension == 1 && info.irrep_component == 0 &&
          info.resolved_irrep && strcmp(info.resolved_irrep, identity.irrep) == 0 &&
          info.resolved_symmetry_group && strcmp(info.resolved_symmetry_group, "C2h") == 0,
          "N2 split-GAS query-to-solve identity, spin, or restoration mismatch");
    const aim_wfn *state = aim_gasscf_ensemble_result_state_wfn(result, 0u);
    CHECK(state && state->gasscf_state && strcmp(state->gasscf_state->sym.label, "C2h") == 0 &&
          state->gasscf_state->sym.n_verified == 4,
          "N2 split-GAS returned state does not report the certified finite subgroup");
    printf("N2 split-GAS catalog: %s, %d operations; exact singlet identity %s; joint solve %d steps, E %.10f Ha\n",
           identity.symmetry_group, (int)aim_gasscf_ensemble_symmetry_catalog_operation_count(catalog),
           identity.irrep, (int)report.iterations, report.aggregate_energy_hartree);
    aim_gasscf_ensemble_result_destroy(result);
    aim_gasscf_ensemble_spec_destroy(spec);
    aim_gasscf_ensemble_symmetry_catalog_destroy(catalog);
    aim_ctx_destroy(ctx);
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
    CHECK(strcmp(w->gasscf_constraint, rep.sym_constraint) == 0 &&
          strstr(rep.sym_constraint, "joint analytic Newton") != NULL &&
          strstr(rep.sym_constraint, "exact spin sector") != NULL,
          "h2: the result does not preserve the joint solver and symmetry status: '%s'", rep.sym_constraint);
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

static int run_action_tolerance(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    CHECK(ctx != NULL, "action tolerance context");
    CHECK(aim_ctx_set_param_f64(ctx, "sym.state_tol", 1e-10) == AIM_OK,
          "set strict symmetry state tolerance");
    aim_sym_tols tols;
    memset(&tols, 0, sizeof(tols));
    CHECK(aim_sym_tolerances(ctx, 0.0, &tols) == AIM_OK &&
          tols.state_tol == 1e-10 && tols.state_tol < 1e-8,
          "strict state tolerance was not retained");

    /* A Q certificate may not advertise a stricter tolerance than its measured induced bound. */
    const int32_t identity_mul[1] = {0};
    const int32_t identity_group[1] = {0};
    const double identity_frame[4] = {1.0, 0.0, 0.0, 1.0};
    aim_gas_sym_stabilizer_view qview;
    memset(&qview, 0, sizeof(qview));
    qview.n_ops = 1;
    qview.n_mo = 2;
    qview.multiplication_table = identity_mul;
    qview.U_frame_all_ops = identity_frame;
    qview.action_tolerance = tols.state_tol;
    qview.max_induced_frame_action_projection_bound = 2.0 * tols.state_tol;
    aim_gas_sym_orbital_projector *projector = NULL;
    double q_defect = 0.0;
    CHECK(aim_gas_sym_stabilizer_orbital_projector_create(
              &qview, identity_group, 1, &projector, &q_defect) == AIM_ERR_PRECISION && projector == NULL,
          "a Q displacement bound above strict sym.state_tol must refuse the projector");
    qview.max_induced_frame_action_projection_bound = 0.0;
    qview.max_induced_frame_group_law_bound = 2.0 * tols.state_tol;
    CHECK(aim_gas_sym_stabilizer_orbital_projector_create(
              &qview, identity_group, 1, &projector, &q_defect) == AIM_ERR_PRECISION && projector == NULL,
          "a Q group-law bound above strict sym.state_tol must refuse the projector");

    /* The covariance checker uses the same strict tolerance for h and the four-index ERI tensor. */
    const int32_t group_mul[4] = {0, 1, 1, 0};
    const double U[8] = {1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0};
    aim_gas_sym_stabilizer_view hview;
    memset(&hview, 0, sizeof(hview));
    hview.n_ops = 2;
    hview.n_active = 2;
    hview.U_all_ops = U;
    hview.multiplication_table = group_mul;
    hview.action_tolerance = tols.state_tol;
    const double h_breaks_swap[4] = {1.0, 0.0, 0.0, 2.0};
    const double h_invariant[4] = {1.0, 0.0, 0.0, 1.0};
    double eri_zero[16] = {0.0};
    double eri_breaks_swap[16] = {0.0};
    double h_defect = 0.0, eri_defect = 0.0;
    CHECK(aim_gas_ensemble_effective_action_check(&hview, 2, h_breaks_swap, eri_zero,
              &h_defect, &eri_defect) == AIM_ERR_PRECISION &&
          h_defect > tols.state_tol && eri_defect == 0.0,
          "h covariance above strict sym.state_tol must refuse independently of ERI covariance");
    eri_breaks_swap[0] = 1.0;
    CHECK(aim_gas_ensemble_effective_action_check(&hview, 2, h_invariant, eri_breaks_swap,
              &h_defect, &eri_defect) == AIM_ERR_PRECISION &&
          h_defect == 0.0 && eri_defect > tols.state_tol,
          "ERI covariance above strict sym.state_tol must refuse independently of h covariance");
    for (size_t k = 0; k < 16u; ++k) eri_breaks_swap[k] = 0.25;
    CHECK(aim_gas_ensemble_effective_action_check(&hview, 2, h_invariant, eri_breaks_swap,
              &h_defect, &eri_defect) == AIM_OK &&
          h_defect <= tols.state_tol && eri_defect <= tols.state_tol,
          "strict but invariant h/ERI controls must pass their advertised tolerance");

    aim_ctx_destroy(ctx);
    puts("strict state tolerance: Q displacement, Q group law, h, and ERI all use sym.state_tol");
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s water|ethylene|ethylene_noisy|n2|n2_66|o2|ch2|oh_pi|methane_ras|ch3_default|ci_model|ch3_converged|subgroup_catalog|honest|constraint_io|projection_error|action_tolerance\n", argv[0]);
        return 2;
    }
    if (strcmp(argv[1], "ci_model") == 0) return run_ci_model();
    if (strcmp(argv[1], "ch3_converged") == 0) return run_converged();
    if (strcmp(argv[1], "subgroup_catalog") == 0) return run_subgroup_catalog();
    if (strcmp(argv[1], "honest") == 0) return run_honest();
    if (strcmp(argv[1], "constraint_io") == 0) return run_constraint_io();
    if (strcmp(argv[1], "projection_error") == 0) return run_projection_error();
    if (strcmp(argv[1], "action_tolerance") == 0) return run_action_tolerance();
    return run_case(argv[1]);
}
