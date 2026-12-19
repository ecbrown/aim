/*
 * test_gasscf_sym.c -- the point group in aim's own GASSCF (src/aim_gasscf_sym.c, src/aim_gasscf.c)
 *
 * Each case runs the GASSCF of aim_wfn_run_gasscf from one seed (the C1 SCF of the molecule) twice, with
 * `sym.mode = auto` and `off`, so that the runs differ in the GASSCF alone, and requires
 *   - the energies to agree to 1e-10, the natural occupations and the AO density matrices to 1e-8, and <S^2> to the
 *     spin purity of the run,
 *   - the run in `off` and in `report` to be the plain build (no reduced pass), and the two to be the same bits,
 *   - the group of the integrals: its label and order, and the first reduced pass to agree with explicit integrals,
 *   - the Fock passes (the core Fock operators and the seed, built from the inactive and the active density) to evaluate
 *     fewer shell quartets, counted by the build against the quartets the same passes evaluate in C1,
 *   - a reduced pass of the density matrices of the converged state to equal the plain build to 1e-11, the same bits at one
 *     thread and at the configured count, and a density that the group does not leave invariant to be built in C1.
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
} mol;

static double wall_s(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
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
    if (strcmp(name, "water") == 0) {
        /* r(OH) = 1.81 bohr, 104.5 degrees; CAS(4,4) on 3 doubly occupied orbitals */
        const double hx = 1.81 * 0.7922, hz = -1.81 * 0.6103;
        add_atom(m, 8.0, 0.0, 0.0, 0.2);
        add_atom(m, 1.0, hx, 0.0, 0.2 + hz);
        add_atom(m, 1.0, -hx, 0.0, 0.2 + hz);
        cas(m, 3, 4, 4);
        m->iterations = 6; m->label = "C2v"; m->order = 4; m->min_reduction = 1.3;
    } else if (strcmp(name, "ethylene") == 0) {
        /* the pi space CAS(2,2) */
        add_atom(m, 6.0, 0.0, 0.0, 1.2565);
        add_atom(m, 6.0, 0.0, 0.0, -1.2565);
        add_atom(m, 1.0, 0.0, 1.7437, 2.3205);
        add_atom(m, 1.0, 0.0, -1.7437, 2.3205);
        add_atom(m, 1.0, 0.0, 1.7437, -2.3205);
        add_atom(m, 1.0, 0.0, -1.7437, -2.3205);
        cas(m, 7, 2, 2);
        m->iterations = 3; m->label = "D2h"; m->order = 8; m->min_reduction = 3.5;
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
    } else if (strcmp(name, "o2") == 0) {
        /* the triplet, CAS(6,6): pi_u^4 pi_g^2; the seed is stationary to the default gradient threshold */
        add_atom(m, 8.0, 0.0, 0.0, -1.14);
        add_atom(m, 8.0, 0.0, 0.0, 1.14);
        m->mult = 3;
        m->spec.multiplicity = 3;
        cas(m, 5, 6, 6);
        m->label = "Dinfh"; m->order = 32; m->min_reduction = 1.5;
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
    } else {
        return 0;
    }
    if (m->iterations > 0) m->spec.max_iterations = m->iterations;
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

static int run_case(const char *name)
{
    mol m;
    CHECK(build_mol(&m, name), "unknown case %s", name);
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "%s: the seed SCF did not converge", name);
    run on = gasscf(&m, seed, "auto"), off = gasscf(&m, seed, "off"), rp = gasscf(&m, seed, "report");
    CHECK(on.w && off.w && rp.w, "%s: the GASSCF returned no wavefunction (auto %s, off %s, report %s)", name,
          on.w ? "ok" : "no", off.w ? "ok" : "no", rp.w ? "ok" : "no");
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
    if (m.same_path) {
        CHECK(de <= 1e-10, "%s: the energies differ by %.2e", name, de);
        CHECK(dn <= 1e-8, "%s: the natural occupations differ by %.2e", name, dn);
        CHECK(dd <= 1e-8, "%s: the AO density matrices differ by %.2e", name, dd);
        CHECK(fabs(on.rep.s2_expectation - off.rep.s2_expectation) <= 1e-9, "%s: <S^2> %.12f against %.12f", name,
              on.rep.s2_expectation, off.rep.s2_expectation);
        CHECK(on.rep.iterations == off.rep.iterations && on.rep.n_det == off.rep.n_det,
              "%s: the runs took %d and %d macro-iterations", name, (int)on.rep.iterations, (int)off.rep.iterations);
    }
    CHECK(on.rep.spin_contamination <= 1e-9, "%s: spin contamination %.2e", name, on.rep.spin_contamination);
    CHECK(strcmp(a->label, m.label) == 0 && a->n_verified == m.order,
          "%s: the integrals have group %s of %d operations, expected %s of %d (%d found, %d map the basis)", name, a->label,
          (int)a->n_verified, m.label, (int)m.order, (int)a->n_found, (int)a->n_basis);
    CHECK(a->block_check == 1 && a->block_error < 1e-8 && a->fock_reduced > 0,
          "%s: the first reduced pass was not checked against explicit integrals (check %d, error %.2e, %d reduced passes)",
          name, (int)a->block_check, a->block_error, (int)a->fock_reduced);
    CHECK(red >= m.min_reduction, "%s: the Fock passes evaluated %lld quartets for %lld (x%.2f, expected at least x%.2f)",
          name, (long long)a->fock_computed, (long long)a->fock_equivalent, red, m.min_reduction);
    double err = 0.0, build_red = 0.0;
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

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s water|ethylene|n2|n2_66|o2|ch2\n", argv[0]);
        return 2;
    }
    return run_case(argv[1]);
}
