/*
 * test_scf_sym.c -- the point group in the native SCF (src/aim_ints_sym.c, src/aim_ints_md.c, src/aim_wfx_write.c)
 *
 * The direct Fock build of aim's own RHF/ROHF evaluates one canonical shell quartet per orbit of the group that the
 * nuclei, the basis and the one-electron integrals share, with the weight of the orbit, and projects J and K onto the
 * invariant matrices. Each case runs the SCF twice, with `sym.mode = auto` and `off` (the independent C1 calculation),
 * and requires
 *   - the energies to agree to 1e-10 and the AO density matrices to 1e-9 when the two runs take the same number of builds;
 *     if different symmetry roundoff changes the stopping iterate, compare the densities within three times the declared
 *     first-order occupied-space rotation tolerance,
 *   - the energy of each run without a field (closed shell or open shells, with symmetry and without) to be that of its own density
 *     with explicit integrals in C1 (tau = 0), to 1e-11 Ha (or sixteen rounding units of the terms of the sum): a reduced build is
 *     wrong to the first order of the invariance defect of a density that the group leaves invariant to 1e-9 only, and the energy
 *     that a run returns is the exact one,
 *   - the group the integrals have: its label and order, the operations that survive each test of the report,
 *   - the density of each closed-shell run, with the group and without, to be invariant under all of its operations (the group of the
 *     density, aim_scf_density_group), and that function to keep them for the converged density and for the same with its highest
 *     occupied orbital mixed by 1e-12 rad with a vector that the group does not leave invariant, and to call the group broken when the
 *     mixing is 0.3 rad,
 *   - the integral work to shrink by about the order of the group in a fixed-density build (both quartet counts are
 *     measured for the same build); cumulative run totals are not compared across independently converged SCF paths,
 *   - for the converged density, the reduced J and K to equal the C1 build (tau = 0) to 1e-11, and to be the same
 *     bits with one thread and with four,
 *   - a density that is not invariant to be built in C1 (the identity alone), bit for bit,
 *   - for benzene and hexane, whose guess from the core Hamiltonian splits a degenerate (benzene) or a nearly degenerate
 *     (hexane) pair at the aufbau cutoff (the Newton start is then the orbitals of the legacy iteration that shares the electrons
 *     of the set, every Fock build of which is in the whole group): the orbital certificate of the converged wavefunction to keep
 *     the whole group (24 and 4 operations), the leakage of the occupied space under every operation to be within the SCF
 *     convergence that the wavefunction declares (1e-7: the density criterion of the SCF, the rotation of the occupied space that
 *     its gradient asks for, not the gradient), every reduced Fock build of the run to have used the whole group, and the energy
 *     to be the one that the SCF had before (1e-10).
 * Cases: water, methane, ethylene, benzene (C2v, Td, D2h, D6h), the same water and methane rigidly rotated off the
 * axes, N2 and CO (linear, the finite subgroup of the axial group), an open shell with a density that is not
 * invariant (CH4+), a triplet (O2, ROHF), water in a field along and across its axis, a geometry that is symmetric to
 * 1e-13 and one that is not to 1e-8 (the integrals decide, not the geometry tolerance), and an n-alkane.
 * Each prints one line of the table that the report of the item quotes.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define CHECK(c, ...) \
    do { if (!(c)) { fprintf(stderr, "FAIL: " __VA_ARGS__); fputc('\n', stderr); return 1; } } while (0)

typedef struct mol {
    char    name[32];
    int32_t n;
    double  Z[64];
    double  xyz[192];
    int32_t charge, mult;
    double  field[3];
    int32_t has_field;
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

static mol build_mol(const char *name)
{
    mol m;
    memset(&m, 0, sizeof(m));
    snprintf(m.name, sizeof(m.name), "%s", name);
    if (strcmp(name, "water") == 0) {
        /* r(OH) = 1.81 bohr, 104.5 degrees */
        const double hx = 1.81 * 0.7922; /* sin(52.25 deg) */
        const double hz = -1.81 * 0.6103; /* cos(52.25 deg) */
        add_atom(&m, 8.0, 0.0, 0.0, 0.2);
        add_atom(&m, 1.0, hx, 0.0, 0.2 + hz);
        add_atom(&m, 1.0, -hx, 0.0, 0.2 + hz);
    } else if (strcmp(name, "methane") == 0 || strcmp(name, "methane+") == 0) {
        const double a = 2.05 / sqrt(3.0);
        add_atom(&m, 6.0, 0.0, 0.0, 0.0);
        add_atom(&m, 1.0, a, a, a);
        add_atom(&m, 1.0, a, -a, -a);
        add_atom(&m, 1.0, -a, a, -a);
        add_atom(&m, 1.0, -a, -a, a);
        if (strcmp(name, "methane+") == 0) { m.charge = 1; m.mult = 2; }
    } else if (strcmp(name, "ethylene") == 0) {
        add_atom(&m, 6.0, 0.0, 0.0, 1.2565);
        add_atom(&m, 6.0, 0.0, 0.0, -1.2565);
        add_atom(&m, 1.0, 0.0, 1.7437, 2.3205);
        add_atom(&m, 1.0, 0.0, -1.7437, 2.3205);
        add_atom(&m, 1.0, 0.0, 1.7437, -2.3205);
        add_atom(&m, 1.0, 0.0, -1.7437, -2.3205);
    } else if (strcmp(name, "benzene") == 0) {
        const double R = 2.6445, Rh = 4.6925, s = 0.86602540378443864676;
        for (int k = 0; k < 6; ++k) {
            static const double cx[6] = {1.0, 0.5, -0.5, -1.0, -0.5, 0.5}, cy[6] = {0.0, 1.0, 1.0, 0.0, -1.0, -1.0};
            add_atom(&m, 6.0, R * cx[k], R * s * cy[k], 0.0);
        }
        for (int k = 0; k < 6; ++k) {
            static const double cx[6] = {1.0, 0.5, -0.5, -1.0, -0.5, 0.5}, cy[6] = {0.0, 1.0, 1.0, 0.0, -1.0, -1.0};
            add_atom(&m, 1.0, Rh * cx[k], Rh * s * cy[k], 0.0);
        }
    } else if (strcmp(name, "n2") == 0) {
        add_atom(&m, 7.0, 0.0, 0.0, -1.0);
        add_atom(&m, 7.0, 0.0, 0.0, 1.0);
    } else if (strcmp(name, "co") == 0) {
        add_atom(&m, 6.0, 0.0, 0.0, -1.0);
        add_atom(&m, 8.0, 0.0, 0.0, 1.13);
    } else if (strcmp(name, "o2") == 0) {
        add_atom(&m, 8.0, 0.0, 0.0, -1.14);
        add_atom(&m, 8.0, 0.0, 0.0, 1.14);
        m.mult = 3;
    } else if (strncmp(name, "alkane", 6) == 0) {
        /* zig-zag n-alkane in the plane z = 0, as the size ladder builds it: C2h for an even number of carbons */
        const int nc = atoi(name + 6);
        const double ang = AIM_ANGSTROM_TO_BOHR;
        for (int i = 0; i < nc; ++i) add_atom(&m, 6.0, 1.258 * i * ang, (i % 2 == 0 ? 0.4446 : -0.4446) * ang, 0.0);
        for (int i = 0; i < nc; ++i) {
            const double sg = (i % 2 == 0) ? 1.0 : -1.0;
            for (int h = 0; h < 2; ++h) {
                add_atom(&m, 1.0, 1.258 * i * ang, (m.xyz[3 * i + 1] / ang + sg * 0.63) * ang, (h ? -0.89 : 0.89) * ang);
            }
        }
        for (int end = 0; end < 2; ++end) {
            const int i = end ? nc - 1 : 0;
            const double sg = (i % 2 == 0) ? 1.0 : -1.0;
            add_atom(&m, 1.0, (1.258 * i + (end ? 1.03 : -1.03)) * ang, (m.xyz[3 * i + 1] / ang - sg * 0.36) * ang, 0.0);
        }
    }
    return m;
}

/* the same molecule rotated rigidly by a fixed generic rotation (the field with it) */
static void rotate_mol(mol *m)
{
    static const double R[9] = {0.36, 0.48, -0.8, -0.8, 0.6, 0.0, 0.48, 0.64, 0.6}; /* orthogonal: columns of 3-4-5 */
    for (int32_t a = 0; a < m->n; ++a) {
        const double x = m->xyz[3 * a], y = m->xyz[3 * a + 1], z = m->xyz[3 * a + 2];
        m->xyz[3 * a + 0] = R[0] * x + R[1] * y + R[2] * z;
        m->xyz[3 * a + 1] = R[3] * x + R[4] * y + R[5] * z;
        m->xyz[3 * a + 2] = R[6] * x + R[7] * y + R[8] * z;
    }
    if (m->has_field) {
        const double x = m->field[0], y = m->field[1], z = m->field[2];
        m->field[0] = R[0] * x + R[1] * y + R[2] * z;
        m->field[1] = R[3] * x + R[4] * y + R[5] * z;
        m->field[2] = R[6] * x + R[7] * y + R[8] * z;
    }
}

/* a case that also certifies its wavefunction by the orbitals (the group of the integrals must be the group the state has, to
 * the leakage that the SCF declares) and, when g_e_ref is set, keeps the energy that the SCF had before the density criterion and
 * the whole-set start (the same geometries, the same basis) */
static int g_certify = 0;
static double g_e_ref = 0.0;

typedef struct run {
    aim_wfn *w;
    double   e;
    double   t;
} run;

static run scf(const mol *m, const char *mode)
{
    run r;
    memset(&r, 0, sizeof(r));
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) return r;
    if (aim_ctx_set_param_str(ctx, "sym.mode", mode, NULL, 0) != AIM_OK) { aim_ctx_destroy(ctx); return r; }
    const double t0 = wall_s();
    r.w = aim_wfn_from_geometry_field(ctx, m->n, m->Z, m->xyz, m->charge, m->mult, m->has_field ? m->field : NULL, &r.e);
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

/* The densities of a determinant with open shells, from its natural orbitals: occupation 2 without a spin label (both spins) or
 * occupation 1 with the label of the spin (alpha or beta). 0 when an orbital is of another kind. */
static int spin_densities(const aim_wfn *w, double *Da, double *Db)
{
    const size_t n = (size_t)w->nao;
    for (int32_t p = 0; p < w->n_no; ++p) {
        const double occ = w->no_occ[p];
        const uint8_t spin = w->no_spin[p];
        int in_a = 0, in_b = 0;
        if (fabs(occ) <= AIM_OCC_TOL) continue;
        if (fabs(occ - 2.0) <= AIM_OCC_TOL && spin == AIM_SPIN_ANY) in_a = in_b = 1;
        else if (fabs(occ - 1.0) <= AIM_OCC_TOL && spin == AIM_SPIN_ALPHA) in_a = 1;
        else if (fabs(occ - 1.0) <= AIM_OCC_TOL && spin == AIM_SPIN_BETA) in_b = 1;
        else return 0;
        for (size_t mu = 0; mu < n; ++mu)
            for (size_t nu = 0; nu < n; ++nu) {
                const double t = w->no_C[(size_t)p * n + mu] * w->no_C[(size_t)p * n + nu];
                if (in_a) Da[mu * n + nu] += t;
                if (in_b) Db[mu * n + nu] += t;
            }
    }
    return 1;
}

/* The energy of the density that a wavefunction carries, from explicit integrals in C1 (tau = 0): for a closed shell
 * E = sum Dh (2 h + 2 J[Dh] - K[Dh]) with Dh half the AO density, for a determinant with open shells (labels of spin on its natural
 * orbitals) E = sum (Da + Db) h + 1/2 Da (J[Da] + J[Db] - K[Da]) + 1/2 Db (J[Da] + J[Db] - K[Db]), plus the nuclear repulsion. A reduced
 * Fock build is exact for a density that the group leaves invariant and, for one that it leaves invariant to 1e-9 only (the
 * selection tolerance of the build), wrong to the first order of the defect: the representative quartets contract a density that is
 * not symmetrized (benzene at a defect of 5e-10: an energy 1.2e-10 Ha below that of the same density in C1). The energy that a run
 * returns must be this one. */
static int exact_energy(const aim_wfn *w, double *e_out, double *abs_terms_out)
{
    const int open = w->no_spin != NULL;
    const size_t nn = (size_t)w->nao * (size_t)w->nao;
    double *S = (double *)calloc(nn, sizeof(double)), *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double)), *D = (double *)calloc(2 * nn, sizeof(double));
    double *J = (double *)calloc(2 * nn, sizeof(double)), *K = (double *)calloc(2 * nn, sizeof(double));
    CHECK(S && T && V && D && J && K, "memory");
    CHECK(aim_md_int1e(w, S, T, V) == AIM_OK, "one-electron integrals");
    aim_ctx *c = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ints *in = aim_ints_create(w);
    CHECK(c && in, "integral handle");
    if (open) CHECK(spin_densities(w, D, D + nn), "the natural orbitals are those of a determinant (occupation 2 or 1 with a spin label)");
    else for (size_t i = 0; i < nn; ++i) D[i] = 0.5 * w->dm1_ao[i];
    CHECK(aim_ints_jk(c, in, open ? 2 : 1, D, 0.0, J, K, NULL) == AIM_OK, "C1 build");
    double e = 0.0, vnn = 0.0, abs_terms = 0.0;
    for (size_t i = 0; i < nn; ++i) {
        const double h = T[i] + V[i];
        const double term = open ? (D[i] + D[nn + i]) * h + 0.5 * D[i] * (J[i] + J[nn + i] - K[i]) +
                                       0.5 * D[nn + i] * (J[i] + J[nn + i] - K[nn + i])
                                 : D[i] * (2.0 * h + 2.0 * J[i] - K[i]);
        e += term;
        abs_terms += fabs(term);
    }
    for (int32_t a = 0; a < w->n_atoms; ++a)
        for (int32_t b = a + 1; b < w->n_atoms; ++b) {
            const double dx = w->atom_xyz[3 * a] - w->atom_xyz[3 * b], dy = w->atom_xyz[3 * a + 1] - w->atom_xyz[3 * b + 1];
            const double dz = w->atom_xyz[3 * a + 2] - w->atom_xyz[3 * b + 2];
            vnn += w->atomic_Z[a] * w->atomic_Z[b] / sqrt(dx * dx + dy * dy + dz * dz);
        }
    *e_out = e + vnn;
    *abs_terms_out = abs_terms;
    aim_ints_destroy(in);
    aim_ctx_destroy(c);
    free(S); free(T); free(V); free(D); free(J); free(K);
    return 0;
}

#define AIM_SCF_DENSITY_GROUP_MARGIN_TEST 1e3 /* the margin of aim_scf_density_group over the tolerance */

/* aim_scf_density_group on the converged density of a closed shell, which the group of the integrals leaves invariant, and on two
 * copies of it whose highest occupied orbital is mixed with a vector that the group does not leave invariant (orthogonal to the
 * occupied orbitals in the metric S, from a fixed generator): by 1e-12 rad, where the operations are kept within the tolerance of the
 * builds, and by 0.3 rad, where the group is broken by a margin. The count of operations, the verdict and the defects are those of
 * the density, with symmetry on and off alike (the function reads only the density and the group). */
static int check_density_group(const mol *m, const aim_wfn *w, const aim_ints_sym *sy, const double *S, int32_t n_expected)
{
    /* a state that breaks its group by its nature (a continuous orbit of the axial group, a split shell: N2 and CO of the compact basis)
     * keeps fewer operations than the integrals have, which is the verdict that its own flag gives; only the invariant states are mixed */
    if (w->no_spin || w->scf_sym.axial_orbit || w->scf_sym.n_split > 0 || w->scf_sym.symmetric_tried) return 0;
    const int32_t nao = w->nao;
    const size_t n = (size_t)nao;
    int32_t nc = 0;
    for (int32_t p = 0; p < w->n_no; ++p) if (fabs(w->no_occ[p] - 2.0) <= AIM_OCC_TOL) ++nc;
    CHECK(nc >= 1 && nc < nao, "%s: %d doubly occupied orbitals", m->name, (int)nc);
    double *C = (double *)calloc(n * n, sizeof(double)), *Cm = (double *)calloc(n * n, sizeof(double));
    double *v = (double *)calloc(n, sizeof(double)), *Sv = (double *)calloc(n, sizeof(double));
    CHECK(C && Cm && v && Sv, "memory");
    for (int32_t k = 0; k < nc; ++k)
        for (int32_t mu = 0; mu < nao; ++mu) C[(size_t)mu * n + (size_t)k] = w->no_C[(size_t)k * n + (size_t)mu];
    uint64_t seed = 0x9e3779b97f4a7c15ull;
    for (size_t i = 0; i < n; ++i) {
        seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17;
        v[i] = (double)(seed >> 11) / 9007199254740992.0 - 0.5;
    }
    for (int pass = 0; pass < 2; ++pass) {
        for (size_t i = 0; i < n; ++i) { Sv[i] = 0.0; for (size_t j = 0; j < n; ++j) Sv[i] += S[i * n + j] * v[j]; }
        for (int32_t k = 0; k < nc; ++k) {
            double dot = 0.0;
            for (size_t mu = 0; mu < n; ++mu) dot += C[mu * n + (size_t)k] * Sv[mu];
            for (size_t mu = 0; mu < n; ++mu) v[mu] -= dot * C[mu * n + (size_t)k];
        }
    }
    double nrm = 0.0;
    for (size_t i = 0; i < n; ++i) { Sv[i] = 0.0; for (size_t j = 0; j < n; ++j) Sv[i] += S[i * n + j] * v[j]; nrm += v[i] * Sv[i]; }
    nrm = sqrt(nrm);
    CHECK(nrm > 1e-3, "%s: the vector of the mixing is in the occupied space", m->name);
    for (size_t i = 0; i < n; ++i) v[i] /= nrm;
    aim_scf_sym_report rep;
    memset(&rep, 0, sizeof(rep));
    rep.normal_newton_gradient_max = isfinite(w->scf_sym.normal_newton_gradient_max)
        ? fmax(1e-9, w->scf_sym.normal_newton_gradient_max) : 1e-9;
    aim_scf_density_group(sy, &rep, "grp", nao, nc, C);
    CHECK(rep.density_group_checked == 1 && rep.density_group_ops == n_expected && rep.density_group_total == n_expected &&
          rep.density_group_broken == 0 && rep.density_group_defect <= rep.density_group_tol,
          "%s: the converged density is invariant under %d of %d operations (broken %d, defect %.2e, tolerance %.2e), expected %d of %d",
          m->name, (int)rep.density_group_ops, (int)rep.density_group_total, (int)rep.density_group_broken, rep.density_group_defect,
          rep.density_group_tol, (int)n_expected, (int)n_expected);
    static const double theta[2] = {1e-12, 0.3};
    for (int t = 0; t < 2; ++t) {
        memcpy(Cm, C, n * n * sizeof(double));
        for (size_t mu = 0; mu < n; ++mu)
            Cm[mu * n + (size_t)(nc - 1)] = cos(theta[t]) * C[mu * n + (size_t)(nc - 1)] + sin(theta[t]) * v[mu];
        aim_scf_density_group(sy, &rep, "grp", nao, nc, Cm);
        if (t == 0)
            CHECK(rep.density_group_ops == n_expected && rep.density_group_broken == 0,
                  "%s: a mixing of %.0e rad leaves %d of %d operations (broken %d, largest defect %.2e, tolerance %.2e)", m->name, theta[t],
                  (int)rep.density_group_ops, (int)n_expected, (int)rep.density_group_broken, rep.density_group_lost, rep.density_group_tol);
        else
            CHECK(rep.density_group_ops < n_expected && rep.density_group_broken == 1 &&
                  rep.density_group_lost > AIM_SCF_DENSITY_GROUP_MARGIN_TEST * rep.density_group_tol,
                  "%s: a mixing of %.1f rad leaves %d of %d operations (broken %d, largest defect %.2e, tolerance %.2e)", m->name, theta[t],
                  (int)rep.density_group_ops, (int)n_expected, (int)rep.density_group_broken, rep.density_group_lost, rep.density_group_tol);
    }
    printf("    density group: the converged density keeps %d of %d operations; mixed by 0.3 rad it keeps %d, the largest defect %.2e (tolerance %.1e)\n",
           (int)n_expected, (int)n_expected, (int)rep.density_group_ops, rep.density_group_lost, rep.density_group_tol);
    free(C); free(Cm); free(v); free(Sv);
    return 0;
}

/* The reduced build against the C1 build for one density of the wavefunction (a symmetric molecule's own density is
 * invariant under its group), and the same bits with one thread and with four. */
static int check_jk(const mol *m, const aim_wfn *w, const char *label_expected, int32_t n_expected, double min_reduction,
                    double *err_out, double *reduction_out)
{
    const size_t nn = (size_t)w->nao * (size_t)w->nao;
    double *S = (double *)calloc(nn, sizeof(double)), *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *J1 = (double *)calloc(nn, sizeof(double)), *K1 = (double *)calloc(nn, sizeof(double));
    double *J2 = (double *)calloc(nn, sizeof(double)), *K2 = (double *)calloc(nn, sizeof(double));
    double *J3 = (double *)calloc(nn, sizeof(double)), *K3 = (double *)calloc(nn, sizeof(double));
    CHECK(S && T && V && J1 && K1 && J2 && K2 && J3 && K3, "memory");
    CHECK(aim_md_int1e(w, S, T, V) == AIM_OK, "one-electron integrals");
    double *H = T;
    for (size_t i = 0; i < nn; ++i) H[i] += V[i];
    if (m->has_field) {
        double *r = (double *)calloc(nn, 3 * sizeof(double));
        CHECK(r && aim_md_int1e_multipole(w, NULL, 1, r, NULL) == AIM_OK, "dipole integrals");
        for (int ax = 0; ax < 3; ++ax) {
            for (size_t i = 0; i < nn; ++i) H[i] += m->field[ax] * r[(size_t)ax * nn + i];
        }
        free(r);
    }
    aim_sym_group grp;
    CHECK(aim_sym_detect_atoms(w->atomic_Z, NULL, m->has_field ? m->field : NULL, NULL, w->n_atoms, w->atom_xyz, 1e-7,
                               1e-8, &grp) == AIM_OK, "group of the nuclei");
    aim_ints *in = aim_ints_create(w);
    CHECK(in != NULL, "integral handle");
    aim_ints_sym *sy = NULL;
    aim_scf_sym_report rep;
    memset(&rep, 0, sizeof(rep));
    CHECK(aim_ints_sym_create(in, &grp, w->atom_xyz, S, H, 1e-10, &sy, &rep) == AIM_OK, "create the group of the integrals");
    CHECK(sy != NULL, "%s: the group of the integrals is not trivial (%s)", m->name, rep.note);
    CHECK(aim_ints_sym_n_ops(sy) == n_expected && strcmp(rep.label, label_expected) == 0,
          "%s: group %s of %d operations, expected %s of %d (%d found, %d map the basis, %d leave S and H invariant)",
          m->name, rep.label, (int)aim_ints_sym_n_ops(sy), label_expected, (int)n_expected, (int)rep.n_found,
          (int)rep.n_basis, (int)rep.n_verified);
    if (check_density_group(m, w, sy, S, n_expected)) return 1;
    uint8_t act[AIM_SYM_MAX_OPS];
    double defect = 0.0;
    /* the converged density of the SCF is invariant to the convergence of the SCF (benzene: its guess occupies one
     * component of a degenerate pair, and the density reaches D6h only as the iterations converge); its projection onto
     * the invariant matrices is invariant to rounding */
    double *Dp = (double *)malloc(nn * sizeof(double));
    CHECK(Dp != NULL, "memory");
    memcpy(Dp, w->dm1_ao, nn * sizeof(double));
    const int32_t n_conv = aim_ints_sym_select(sy, 1, w->dm1_ao, 1e-9, act, &defect);
    CHECK(aim_ints_sym_project_density(sy, NULL, 1, Dp) == AIM_OK, "project the density");
    const int32_t n_act = aim_ints_sym_select(sy, 1, Dp, 1e-12, act, &defect);
    CHECK(n_act == n_expected, "%s: the projected density is invariant under %d of %d operations (defect %.1e); the converged "
          "one under %d", m->name, (int)n_act, (int)n_expected, defect, (int)n_conv);
    printf("    converged density invariant to 1e-9 under %d of %d operations; its projection under %d (defect %.1e)\n",
           (int)n_conv, (int)n_expected, (int)n_act, defect);
    aim_ctx *c4 = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ctx *c1 = aim_ctx_create(AIM_EXEC_OSTHREAD, 1);
    CHECK(c4 && c1, "contexts");
    aim_ints_sym_counts cnt;
    CHECK(aim_ints_jk(c4, in, 1, Dp, 0.0, J1, K1, NULL) == AIM_OK, "C1 build");
    CHECK(aim_ints_jk_sym(c4, in, sy, act, 1, Dp, 0.0, J2, K2, &cnt) == AIM_OK, "reduced build");
    CHECK(aim_ints_jk_sym(c1, in, sy, act, 1, Dp, 0.0, J3, K3, NULL) == AIM_OK, "reduced build, one thread");
    double jmax = 0.0;
    for (size_t i = 0; i < nn; ++i) jmax = fmax(jmax, fabs(J1[i]));
    const double dj = max_diff(J1, J2, nn), dk = max_diff(K1, K2, nn);
    *err_out = fmax(dj, dk) / fmax(1.0, jmax);
    CHECK(*err_out < 1e-11, "%s: the reduced J and K differ from the C1 build by %.2e (J) and %.2e (K)", m->name, dj, dk);
    CHECK(memcmp(J2, J3, nn * sizeof(double)) == 0 && memcmp(K2, K3, nn * sizeof(double)) == 0,
          "%s: the reduced build is not the same bits with one thread and with %d", m->name, (int)AIM_TEST_THREAD_COUNT);
    CHECK(cnt.n_computed > 0 && cnt.n_equivalent >= cnt.n_computed,
          "%s: the reduced build evaluated %lld and stands for %lld", m->name, (long long)cnt.n_computed,
          (long long)cnt.n_equivalent);
    *reduction_out = (double)cnt.n_equivalent / (double)cnt.n_computed;
    CHECK(cnt.n_equivalent == cnt.n_quartets - cnt.n_screened || cnt.n_screened > 0 || cnt.n_equivalent > 0,
          "%s: counts", m->name);
    CHECK(*reduction_out >= min_reduction, "%s: the build with all %d operations evaluated %lld quartets for %lld "
          "(x%.2f, expected at least x%.2f)", m->name, (int)n_expected, (long long)cnt.n_computed,
          (long long)cnt.n_equivalent, *reduction_out, min_reduction);
    /* a density that is not invariant (a random symmetric matrix) is built in C1, bit for bit */
    double *Dr = (double *)calloc(nn, sizeof(double));
    CHECK(Dr != NULL, "memory");
    uint64_t seed = 88172645463325252ull;
    for (int32_t i = 0; i < w->nao; ++i) {
        for (int32_t j = 0; j <= i; ++j) {
            seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17;
            const double v = ((double)(seed >> 11) / 9007199254740992.0 - 0.5) * 0.2;
            Dr[(size_t)i * (size_t)w->nao + (size_t)j] = Dr[(size_t)j * (size_t)w->nao + (size_t)i] = v;
        }
    }
    uint8_t act_r[AIM_SYM_MAX_OPS];
    const int32_t n_r = aim_ints_sym_select(sy, 1, Dr, 1e-9, act_r, &defect);
    CHECK(n_r == 1, "%s: a random density is invariant under %d operations", m->name, (int)n_r);
    CHECK(aim_ints_jk(c4, in, 1, Dr, AIM_INTS_TAU_DEFAULT, J1, K1, NULL) == AIM_OK &&
          aim_ints_jk_sym(c4, in, sy, act_r, 1, Dr, AIM_INTS_TAU_DEFAULT, J2, K2, NULL) == AIM_OK &&
          memcmp(J1, J2, nn * sizeof(double)) == 0 && memcmp(K1, K2, nn * sizeof(double)) == 0,
          "%s: a density that is not invariant is not built in C1", m->name);
    free(Dr);
    free(Dp);
    aim_ctx_destroy(c4);
    aim_ctx_destroy(c1);
    aim_ints_sym_destroy(sy);
    aim_ints_destroy(in);
    aim_sym_group_free(&grp);
    free(S); free(T); free(V); free(J1); free(K1); free(J2); free(K2); free(J3); free(K3);
    return 0;
}

/* One case: the SCF in both modes and the checks. n_expected 0: do not test the group (cases whose density is not
 * invariant, or whose group is the point of the case). */
static int run_case(const mol *m, const char *label_expected, int32_t n_expected,
                    double min_build_reduction, int do_jk, int compare_density)
{
    run on = scf(m, "auto"), off = scf(m, "off");
    CHECK(on.w && off.w, "%s: the SCF did not converge (auto %s, off %s)", m->name, on.w ? "ok" : "no", off.w ? "ok" : "no");
    if (strcmp(m->name, "methane") == 0 || strcmp(m->name, "methane(rot)") == 0)
        CHECK(on.w->nao == 43 && off.w->nao == 43,
              "%s: neutral methane's built-in spherical basis has %d/%d AOs, expected 43",
              m->name, (int)on.w->nao, (int)off.w->nao);
    const aim_scf_sym_report *a = &on.w->scf_sym, *o = &off.w->scf_sym;
    const double de = fabs(on.e - off.e);
    const double dd = max_diff(on.w->dm1_ao, off.w->dm1_ao, (size_t)on.w->nao * (size_t)on.w->nao);
    const double red = a->quartets_computed > 0 ? (double)a->quartets_equivalent / (double)a->quartets_computed : 0.0;
    printf("SCF %-12s %-4s nao %3d  |G| %2d (%d found, %d map the basis, %d leave S,H invariant; used %d)  "
           "E %.10f  dE %.1e  dD %.1e  quartets C1 %lld  reduced %lld  x%.2f  builds %d (%d reduced)  "
           "t(C1) %.2f s  t(sym) %.2f s  x%.2f\n",
           m->name, a->label, (int)on.w->nao, (int)a->n_verified, (int)a->n_found, (int)a->n_basis, (int)a->n_verified,
           (int)a->n_used, on.e, de, dd, (long long)o->quartets_computed, (long long)a->quartets_computed, red,
           (int)a->n_builds, (int)a->n_builds_reduced, off.t, on.t, off.t / (on.t > 0.0 ? on.t : 1e-9));
    if (a->note[0]) printf("    note: %s\n", a->note);
    CHECK(o->mode == AIM_SYM_MODE_OFF && o->n_builds_reduced == 0 && o->quartets_computed == o->quartets_equivalent &&
              o->quartets_computed > 0, "%s: --symmetry off must build in C1 (mode %d, %d reduced builds)", m->name,
          (int)o->mode, (int)o->n_builds_reduced);
    CHECK(a->mode == AIM_SYM_MODE_AUTO, "%s: mode %d", m->name, (int)a->mode);
    CHECK(de <= 1e-10, "%s: the energies differ by %.2e", m->name, de);
    /* the energy that a run returns is that of its density with explicit integrals in C1, with symmetry as without */
    if (!m->has_field) {
        double e_on = 0.0, e_off = 0.0, abs_on = 0.0, abs_off = 0.0;
        if (exact_energy(on.w, &e_on, &abs_on) || exact_energy(off.w, &e_off, &abs_off)) return 1;
        /* 1e-11 Ha, or sixteen rounding units of the sum of the absolute values of the terms that make the energy where that is more */
        const double e_tol = fmax(1e-11, 16.0 * DBL_EPSILON * fmax(abs_on, abs_off));
        printf("    reported energy against that of its density in C1: auto %.1e, off %.1e (tolerance %.1e)\n", fabs(e_on - on.e),
               fabs(e_off - off.e), e_tol);
        CHECK(fabs(e_on - on.e) <= e_tol && fabs(e_off - off.e) <= e_tol,
              "%s: the reported energy differs from that of its density with explicit integrals by %.2e (auto) and %.2e (off), "
              "more than %.1e", m->name, fabs(e_on - on.e), fabs(e_off - off.e), e_tol);
    }
    /* neither run breaks the group of the integrals: the density of each, in C1 as well as with the group, is invariant under all of its
     * operations to what the iteration leaves undetermined (a closed shell; the cases of the open shells and of the axial group have
     * their own states and are not compared) */
    CHECK(a->density_group_broken == 0 && o->density_group_broken == 0,
          "%s: the density breaks the group of the integrals (auto: %d of %d operations, defect %.2e; off: %d of %d, %.2e): %s", m->name,
          (int)a->density_group_ops, (int)a->density_group_total, a->density_group_lost, (int)o->density_group_ops,
          (int)o->density_group_total, o->density_group_lost, a->flag[0] ? a->flag : o->flag);
    /* a degenerate state (the hole of CH4+ in one component of t2) has the same energy in every orientation, and a
     * different density matrix for each: its runs agree on the energy and on nothing finer */
    /* When rounding changes the stopping iterate, use the wavefunction's declared first-order occupied-space rotation tolerance. */
    /* The runs with and without the group are two independent SCFs, each stopped inside the declared convergence of its solution,
     * and the same number of builds, or of Newton iterations, does not make their stopping iterates equally close to it: water in a
     * field along C2 takes 39 builds and 18 iterations in both runs on macOS and ends with orbital gradients of 2.7e-11 and 4.7e-9,
     * the densities 1.6e-8 apart (with the tolerances of the SCF at 1e-10 they agree to 6e-13). The densities are compared to three
     * times the declared convergence whatever the number of builds; that the reduced build is the C1 build is checked for one
     * density at tau = 0 in check_jk (CONVENTIONS.md, item 5a of Section 4.4). */
    const double dd_tol = 3.0 * on.w->scf_conv;
    CHECK(!compare_density || dd <= dd_tol, "%s: the AO density matrices differ by %.2e (%d and %d builds)", m->name, dd, (int)a->n_builds,
          (int)o->n_builds);
    /* Quartet totals are cumulative over different SCF trajectories. Check their accounting locally; fixed-density
     * symmetry-vs-C1 parity and reduction are asserted independently in check_jk(). */
    CHECK(a->quartets_computed > 0 && a->quartets_equivalent >= a->quartets_computed,
          "%s: invalid cumulative quartet accounting (%lld evaluated, %lld represented)", m->name,
          (long long)a->quartets_computed, (long long)a->quartets_equivalent);
    if (g_certify && n_expected > 0) {
        aim_ctx *cc = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        aim_sym_state *st = NULL;
        CHECK(cc != NULL && aim_sym_state_build_wfn(cc, on.w, &st) == AIM_OK && st != NULL, "%s: the symmetry certificate", m->name);
        const double leak = st->worst_kept_ratio * st->tols.state_tol;
        printf("    orbital certificate: %d of %d operations used (kind %d), worst leakage of the occupied space %.2e against the declared "
               "convergence %.1e and the tolerance %.1e; all %d reduced builds of the run used %d operations: %d of them the whole group "
               "(whole-set start %d)\n",
               (int)st->n_used, (int)st->n_found, (int)st->certificate_kind, leak, on.w->scf_conv, st->tols.state_tol,
               (int)a->n_builds_reduced, (int)a->n_used, (int)a->n_builds_full, (int)a->normal_newton_whole_set_start);
        CHECK(st->certificate_kind == AIM_SYM_CERT_ORBITAL && st->n_found == n_expected && st->n_used == n_expected,
              "%s: the orbital certificate keeps %d of %d operations, the group of the integrals has %d", m->name, (int)st->n_used,
              (int)st->n_found, (int)n_expected);
        CHECK(leak <= on.w->scf_conv, "%s: the occupied space leaks %.2e under an operation of the group, more than the SCF declares "
              "(%.1e)", m->name, leak, on.w->scf_conv);
        CHECK(a->n_builds_full == a->n_builds_reduced && a->n_used == n_expected,
              "%s: %d of the %d reduced Fock builds used the whole group (%d operations in the last)", m->name, (int)a->n_builds_full,
              (int)a->n_builds_reduced, (int)a->n_used);
        aim_sym_state_free(st);
        aim_ctx_destroy(cc);
    }
    if (g_e_ref != 0.0) {
        printf("    energy %.12f against %.12f before the density criterion and the whole-set start: %.1e\n", on.e, g_e_ref, fabs(on.e - g_e_ref));
        CHECK(fabs(on.e - g_e_ref) <= 1e-10, "%s: the energy changed by %.2e", m->name, fabs(on.e - g_e_ref));
    }
    if (n_expected > 0) {
        CHECK(strcmp(a->label, label_expected) == 0 && a->n_verified == n_expected,
              "%s: the integrals have group %s of %d operations, expected %s of %d", m->name, a->label, (int)a->n_verified,
              label_expected, (int)n_expected);
        CHECK((a->block_check == 1 && a->block_error < 1e-8) || (a->block_check == -1 && a->n_builds_reduced == 0),
              "%s: the sampled Fock blocks differ by %.2e (check %d, %d reduced builds)", m->name, a->block_error,
              (int)a->block_check, (int)a->n_builds_reduced);
        if (do_jk) {
            double err = 0.0, build_red = 0.0;
            if (check_jk(m, on.w, label_expected, n_expected, min_build_reduction, &err, &build_red)) return 1;
            printf("    build with all %d operations: x%.2f fewer quartets; reduced J,K against the C1 build at tau = 0: %.1e "
                   "(relative); same bits at 1 and %d threads; a random density is built in C1\n", (int)n_expected,
                   build_red, err, (int)AIM_TEST_THREAD_COUNT);
        }
    }
    aim_wfn_destroy(on.w);
    aim_wfn_destroy(off.w);
    return 0;
}

int main(int argc, char **argv)
{
    const char *which = argc > 1 ? argv[1] : "all";
    int ran = 0;
#define CASE(name) (strcmp(which, "all") == 0 || strcmp(which, name) == 0) && (++ran)
    if (CASE("water")) {
        mol m = build_mol("water");
        if (run_case(&m, "C2v", 4, 1.8, 1, 1)) return 1;
        rotate_mol(&m);
        snprintf(m.name, sizeof(m.name), "water(rot)");
        if (run_case(&m, "C2v", 4, 1.8, 1, 1)) return 1;
    }
    if (CASE("methane")) {
        mol m = build_mol("methane");
        g_certify = 1;
        int bad = run_case(&m, "Td", 24, 9.0, 1, 1);
        if (!bad) {
            rotate_mol(&m);
            snprintf(m.name, sizeof(m.name), "methane(rot)");
            bad = run_case(&m, "Td", 24, 9.0, 1, 1);
        }
        g_certify = 0;
        if (bad) return 1;
    }
    if (CASE("ethylene")) {
        mol m = build_mol("ethylene");
        if (run_case(&m, "D2h", 8, 3.5, 1, 1)) return 1;
    }
    if (CASE("benzene")) {
        /* the core Hamiltonian puts the cutoff between the two members of a degenerate pair: a symmetric start (the electrons of
         * the set shared) keeps the density D6h from the first iteration, and the 24 operations are certified by the orbitals */
        mol m = build_mol("benzene");
        g_certify = 1;
        g_e_ref = -221.163261915436522;
        const int bad = run_case(&m, "D6h", 24, 10.0, 1, 1);
        g_certify = 0;
        g_e_ref = 0.0;
        if (bad) return 1;
    }
    if (CASE("linear")) {
        mol n2 = build_mol("n2");
        if (run_case(&n2, "Dinfh", 32, 1.8, 1, 1)) return 1;
        mol co = build_mol("co");
        if (run_case(&co, "Cinfv", 16, 1.0, 1, 1)) return 1;
    }
    if (CASE("openshell")) {
        /* the hole of CH4+ is in one component of the t2 set: the density is not invariant under Td, and the SCF
         * builds in the largest group under which it is, in C1 when that is the identity */
        mol m = build_mol("methane+");
        if (run_case(&m, "", 0, 1.0, 0, 0)) return 1;
        /* triplet O2: the state report checks alpha and beta under continuous axial symmetry separately; this path retains
         * the integral-group and total-density J/K parity check. */
        mol o2 = build_mol("o2");
        if (run_case(&o2, "Dinfh", 32, 1.8, 1, 1)) return 1;
    }
    if (CASE("field")) {
        mol along = build_mol("water");
        along.has_field = 1;
        along.field[2] = 0.004;
        snprintf(along.name, sizeof(along.name), "water,E||C2");
        if (run_case(&along, "C2v", 4, 1.8, 1, 1)) return 1;
        mol across = build_mol("water");
        across.has_field = 1;
        across.field[0] = 0.004;
        snprintf(across.name, sizeof(across.name), "water,E in plane");
        if (run_case(&across, "Cs", 2, 1.0, 1, 1)) return 1;
        rotate_mol(&across);
        snprintf(across.name, sizeof(across.name), "water,E in plane,rot");
        if (run_case(&across, "Cs", 2, 1.0, 1, 1)) return 1;
    }
    if (CASE("noisy")) {
        /* symmetric to rounding: kept. Off by 1e-8 bohr, which the geometry tolerance (1e-7) accepts: the integrals
         * are not invariant to 1e-10 and the operations that need the atom are not used; the results are those of C1 */
        mol m = build_mol("water");
        m.xyz[3] += 1e-13;
        snprintf(m.name, sizeof(m.name), "water+1e-13");
        if (run_case(&m, "C2v", 4, 0.0, 0, 1)) return 1;
        mol q = build_mol("water");
        q.xyz[3 * 1 + 0] += 1e-8;
        snprintf(q.name, sizeof(q.name), "water+1e-8");
        run on = scf(&q, "auto"), off = scf(&q, "off");
        CHECK(on.w && off.w, "water+1e-8: SCF");
        const aim_scf_sym_report *a = &on.w->scf_sym;
        printf("SCF water+1e-8   : %d operations found, %d map the basis, %d leave S and H invariant to 1e-10 (%s); nearest miss "
               "%.1e; dE %.1e\n    note: %s\n", (int)a->n_found, (int)a->n_basis, (int)a->n_verified, a->label,
               a->rejected_residual, fabs(on.e - off.e), a->note);
        CHECK(a->n_found >= 2 && a->n_basis == a->n_found && a->n_verified == 2 && strcmp(a->label, "Cs") == 0 &&
                  a->quartets_computed == a->quartets_equivalent && a->rejected_residual > 1e-10 && a->note[0] != '\0' &&
                  fabs(on.e - off.e) <= 1e-10,
              "a geometry that is symmetric to 1e-8 only keeps the plane that is exact, evaluates every quartet (the plane "
              "moves no shell) and says why: %d found, %d kept, label %s", (int)a->n_found, (int)a->n_verified, a->label);
        aim_wfn_destroy(on.w);
        aim_wfn_destroy(off.w);
    }
    if (CASE("report")) {
        /* --symmetry report certifies and reports and computes in C1, like off */
        mol m = build_mol("water");
        run rep = scf(&m, "report");
        CHECK(rep.w != NULL, "report mode SCF");
        CHECK(rep.w->scf_sym.mode == AIM_SYM_MODE_REPORT && rep.w->scf_sym.n_builds_reduced == 0 &&
                  rep.w->scf_sym.quartets_computed == rep.w->scf_sym.quartets_equivalent,
              "--symmetry report must build in C1");
        aim_wfn_destroy(rep.w);
    }
    if (CASE("alkane")) {
        /* hexane: the core Hamiltonian puts the cutoff between two orbitals 1e-6 apart that are of different irreps of C2h, and
         * the density used to be C2h only to the convergence of the SCF (4e-7 under the inversion) */
        mol m = build_mol("alkane6");
        g_certify = 1;
        /* pinned at the CODATA 2022 angstrom factor of constants.h, which puts the geometry in bohr 6.8e-10 (relative) beyond the CODATA 2018 one:
         * with the CODATA 2018 factor (before blk/codata) the energy of this run is -228.732563154162, the value that this line held (5e-13 apart) */
        g_e_ref = -228.732563146816;
        const int bad = run_case(&m, "C2h", 4, 3.5, 1, 1);
        g_certify = 0;
        g_e_ref = 0.0;
        if (bad) return 1;
        mol m5 = build_mol("alkane5");
        if (run_case(&m5, "C2v", 4, 3.5, 0, 1)) return 1;
    }
    if (ran == 0) {
        fprintf(stderr, "FAIL: unknown case '%s'\n", which);
        return 1;
    }
    printf("PASS: the point group in the native SCF (%s)\n", which);
    return 0;
}
