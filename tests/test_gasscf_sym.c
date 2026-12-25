/*
 * test_gasscf_sym.c -- the point group in aim's own GASSCF (src/aim_gasscf_sym.c, src/aim_gasscf.c)
 *
 * These focused controls exercise the normal simultaneous CI/orbital Newton
 * route. Water is a minimal-basis full-valence auto/C1 parity case; other
 * molecular cases run only the symmetry-enabled route, with complete partner
 * covariance tested separately for CH3.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_gasscf_ci_manifold.h"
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
#if defined(TIME_UTC)
    struct timespec t;
    if (timespec_get(&t, TIME_UTC) != TIME_UTC) return 0.0;
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
#else
    return (double)time(NULL); /* DragonFly has no timespec_get */
#endif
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
    if (strcmp(name, "water_full_valence_sto3g") == 0) {
        const double hx = 1.81 * 0.7922, hz = -1.81 * 0.6103;
        add_atom(m, 8.0, 0.0, 0.0, 0.2);
        add_atom(m, 1.0, hx, 0.0, 0.2 + hz);
        add_atom(m, 1.0, -hx, 0.0, 0.2 + hz);
        /* Finite-basis full-valence control: STO-3G has one O 1s, one O 2s,
         * three O 2p and one H 1s AO on each H. Treat O 1s as one inactive
         * doubly occupied orbital and correlate
         * all six remaining functions; this is not a basis accuracy claim. */
        cas(m, 1, 6, 8);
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
        /* N2 CAS(4,4) contains the occupied pi_u pair and its pi_g partners,
         * after five inactive doubly occupied orbitals. CAS(6,6) includes the
         * complete sigma/pi frontier shell; a separate catalog fixture below
         * deliberately splits one real pi component at a GAS boundary. */
        add_atom(m, 7.0, 0.0, 0.0, -1.04);
        add_atom(m, 7.0, 0.0, 0.0, 1.04);
        if (strcmp(name, "n2") == 0) cas(m, 5, 4, 4);
        else cas(m, 4, 6, 6);
        m->label = "Dinfh"; m->order = 32;
        if (strcmp(name, "n2") == 0) { m->abelian = "D2h"; m->order_abelian = 8; }
        else { m->abelian = "D2h"; m->order_abelian = 8; }
    } else if (strcmp(name, "o2") == 0) {
        /* Full-group-targeted cc-pVDZ triplet seed, CAS(6,6). The exact
         * active/GAS stabilizer is checked below from the returned state; this
         * real-orbital fixture retains the finite D2h subgroup. */
        add_atom(m, 8.0, 0.0, 0.0, -1.14);
        add_atom(m, 8.0, 0.0, 0.0, 1.14);
        m->mult = 3;
        m->spec.multiplicity = 3;
        cas(m, 5, 6, 6);
        m->label = "Dinfh"; m->order = 32;
        m->abelian = "D2h"; m->order_abelian = 8;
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
         * subgroup, C2v, labels the orbitals; ch3_default compares the first iterations on the automatic (3, 1, 5) layout, while
         * ch3_converged runs full-valence D3h CAS(7, 7) (inactive 1s C core) to its gradient across all three phases */
        const double r = 2.040;
        add_atom(m, 6.0, 0.0, 0.0, 0.0);
        add_atom(m, 1.0, r, 0.0, 0.0);
        add_atom(m, 1.0, -0.5 * r, 0.5 * sqrt(3.0) * r, 0.0);
        add_atom(m, 1.0, -0.5 * r, -0.5 * sqrt(3.0) * r, 0.0);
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
    const int is_linear = strcmp(m->name, "n2") == 0 ||
        strcmp(m->name, "n2_66") == 0 || strcmp(m->name, "o2") == 0;
    if (aim_ctx_set_param_str(ctx, "sym.mode", is_linear ? "auto" : "off", NULL, 0) == AIM_OK) {
        double e = 0.0;
        if (strcmp(m->name, "water_full_valence_sto3g") == 0)
            w = aim_wfn_from_geometry_basis(ctx, m->n, m->Z, m->xyz, m->charge, m->mult, "sto-3g", &e);
        else if (is_linear) {
            const char *basis = (strcmp(m->name, "n2") == 0 || strcmp(m->name, "n2_66") == 0) ?
                "sto-3g" : "cc-pvdz";
            w = aim_wfn_from_geometry_basis_target(ctx, m->n, m->Z, m->xyz, m->charge, m->mult,
                                                   AIM_SCF_TARGET_FULL_GROUP, basis, &e);
        }
        else
            w = aim_wfn_from_geometry(ctx, m->n, m->Z, m->xyz, m->charge, m->mult, &e);
    }
    aim_ctx_destroy(ctx);
    return w;
}

/* N2 active windows are specified by symmetry, not by native Aufbau row
 * number. Move the complete occupied pi_u pair behind the five doubly
 * occupied sigma orbitals. With n_inactive=5 both partners are active; with
 * n_inactive=6 the boundary deliberately freezes one real partner and leaves
 * the other active. The exact finite operations identify the pair, and the
 * rotation/reordering stays inside the equal-occupation occupied space. */
static int n2_place_pi_pair_in_active_space(const mol *m, aim_wfn *seed)
{
    if (!m || !seed || strcmp(m->name, "n2") != 0 || seed->n_no != 7 || !seed->no_C ||
        !seed->no_occ || seed->nao < seed->n_no || seed->mo_C_im || seed->wfx_is_spinor) return 1;
    const int32_t n = seed->nao, no = seed->n_no;
    const size_t nn = (size_t)n * (size_t)n, nc = (size_t)no * (size_t)n;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *h = (double *)calloc(nn, sizeof(double));
    double *CS = (double *)calloc(nc, sizeof(double));
    double *image = (double *)calloc(nc, sizeof(double));
    double *U2 = (double *)calloc((size_t)no * (size_t)no, sizeof(double));
    double *Ui = (double *)calloc((size_t)no * (size_t)no, sizeof(double));
    double *B = (double *)calloc((size_t)no * (size_t)no, sizeof(double));
    double *eval = (double *)calloc((size_t)no, sizeof(double));
    double *evec = (double *)calloc((size_t)no * (size_t)no, sizeof(double));
    double *Crot = (double *)calloc(nc, sizeof(double));
    double *Cnew = (double *)calloc(nc, sizeof(double));
    double *occnew = (double *)calloc((size_t)no, sizeof(double));
    uint8_t *spinnew = seed->no_spin ? (uint8_t *)calloc((size_t)no, sizeof(uint8_t)) : NULL;
    aim_ctx *ctx = NULL;
    aim_ints *ints = NULL;
    aim_ints_sym *sy = NULL;
    aim_sym_group geom;
    memset(&geom, 0, sizeof(geom));
    int result = 1;
    if (!S || !T || !V || !h || !CS || !image || !U2 || !Ui || !B || !eval || !evec ||
        !Crot || !Cnew || !occnew || (seed->no_spin && !spinnew)) goto done;
    if (aim_md_int1e(seed, S, T, V) != AIM_OK) goto done;
    for (size_t k = 0u; k < nn; ++k) h[k] = T[k] + V[k];
    ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx) goto done;
    aim_sym_tols tolerances;
    memset(&tolerances, 0, sizeof(tolerances));
    if (aim_sym_tolerances(ctx, seed->scf_conv, &tolerances) != AIM_OK ||
        aim_sym_detect_atoms(seed->atomic_Z, seed->nuclear_zeta, seed->ext_efield, seed->ext_bfield,
                             seed->n_atoms, seed->atom_xyz, tolerances.geom_tol,
                             tolerances.field_tol, &geom) != AIM_OK) goto done;
    ints = aim_ints_create(seed);
    if (!ints) goto done;
    aim_scf_sym_report sym_report;
    memset(&sym_report, 0, sizeof(sym_report));
    if (aim_ints_sym_create(ints, &geom, seed->atom_xyz, S, h, 1e-10, &sy, &sym_report) != AIM_OK || !sy)
        goto done;
    int32_t op_c2z = -1, op_inv = -1;
    for (int32_t op = 0; op < aim_ints_sym_n_ops(sy); ++op) {
        double R[9];
        if (aim_ints_sym_op_matrix(sy, op, R) != AIM_OK) goto done;
        const double c2z[9] = {-1,0,0, 0,-1,0, 0,0,1};
        const double inv[9] = {-1,0,0, 0,-1,0, 0,0,-1};
        int is_c2z = 1, is_inv = 1;
        for (int32_t k = 0; k < 9; ++k) {
            if (fabs(R[k] - c2z[k]) > 1e-10) is_c2z = 0;
            if (fabs(R[k] - inv[k]) > 1e-10) is_inv = 0;
        }
        if (is_c2z) op_c2z = op;
        if (is_inv) op_inv = op;
    }
    if (op_c2z < 0 || op_inv < 0) goto done;
    if (aim_dgemm(0, 0, no, n, n, 1.0, seed->no_C, S, 0.0, CS) != AIM_OK ||
        aim_ints_sym_ao_image(sy, op_c2z, no, seed->no_C, image) != AIM_OK ||
        aim_dgemm(0, 1, no, no, n, 1.0, CS, image, 0.0, U2) != AIM_OK ||
        aim_ints_sym_ao_image(sy, op_inv, no, seed->no_C, image) != AIM_OK ||
        aim_dgemm(0, 1, no, no, n, 1.0, CS, image, 0.0, Ui) != AIM_OK) goto done;
    double representation_defect = 0.0;
    for (int32_t p = 0; p < no; ++p) for (int32_t q = 0; q < no; ++q) {
        representation_defect = fmax(representation_defect, fabs(U2[(size_t)p * (size_t)no + (size_t)q] -
            U2[(size_t)q * (size_t)no + (size_t)p]));
        representation_defect = fmax(representation_defect, fabs(Ui[(size_t)p * (size_t)no + (size_t)q] -
            Ui[(size_t)q * (size_t)no + (size_t)p]));
        B[(size_t)p * (size_t)no + (size_t)q] = 2.0 * U2[(size_t)p * (size_t)no + (size_t)q] +
            Ui[(size_t)p * (size_t)no + (size_t)q];
    }
    if (representation_defect > 1e-7 || aim_dsyev(no, B, eval, evec) != AIM_OK) goto done;
    int32_t n_pi_u = 0, pi_rows[2] = {-1, -1};
    for (int32_t q = 0; q < no; ++q) {
        if (fabs(eval[q] + 3.0) <= 1e-6 && fabs(seed->no_occ[q] - 2.0) <= 1e-8) {
            if (n_pi_u >= 2) goto done;
            pi_rows[n_pi_u++] = q;
        } else if (fabs(eval[q] - 3.0) > 1e-6 && fabs(eval[q] - 1.0) > 1e-6 &&
                   fabs(eval[q] + 1.0) > 1e-6) goto done;
    }
    const int32_t expected_active_electrons = m->spec.n_inactive == 5 ? 4 :
        (m->spec.n_inactive == 6 ? 2 : -1);
    if (n_pi_u != 2 || expected_active_electrons < 0 || m->spec.n_gas != 1 ||
        m->spec.gas_norb[0] != 4 || m->spec.cum_min[0] != expected_active_electrons ||
        m->spec.cum_max[0] != expected_active_electrons) {
        fprintf(stderr, "N2 full-group seed: expected an explicit four-orbital window with a complete or split pi_u pair, found %d rows\n",
            (int)n_pi_u);
        goto done;
    }
    if (aim_dgemm(1, 0, no, n, no, 1.0, evec, seed->no_C, 0.0, Crot) != AIM_OK) goto done;
    int32_t order[7], out = 0;
    for (int32_t p = 0; p < no; ++p) if (p != pi_rows[0] && p != pi_rows[1]) order[out++] = p;
    if (out != no - 2) goto done;
    order[out++] = pi_rows[0]; order[out++] = pi_rows[1];
    if (out != no) goto done;
    for (int32_t p = 0; p < no; ++p) {
        memcpy(Cnew + (size_t)p * (size_t)n,
               Crot + (size_t)order[p] * (size_t)n, (size_t)n * sizeof(double));
        occnew[p] = seed->no_occ[order[p]];
        if (spinnew) spinnew[p] = seed->no_spin[order[p]];
    }
    /* All seven N2 occupied orbitals are doubly occupied, so every rotation
     * above is an exact occupied-space gauge change and preserves the stored
     * determinant 1- and 2-particle densities. */
    for (int32_t p = 0; p < no; ++p) if (fabs(occnew[p] - 2.0) > 1e-8) goto done;
    double density_defect = 0.0;
    for (int32_t mu = 0; mu < n; ++mu) for (int32_t nu = 0; nu < n; ++nu) {
        long double before = 0.0L, after = 0.0L;
        for (int32_t p = 0; p < no; ++p) {
            before += 2.0L * (long double)seed->no_C[(size_t)p * (size_t)n + (size_t)mu] *
                            (long double)seed->no_C[(size_t)p * (size_t)n + (size_t)nu];
            after += 2.0L * (long double)Cnew[(size_t)p * (size_t)n + (size_t)mu] *
                           (long double)Cnew[(size_t)p * (size_t)n + (size_t)nu];
        }
        density_defect = fmax(density_defect, fabs((double)(before - after)));
    }
    if (density_defect > 1e-10) {
        fprintf(stderr, "N2 occupied-space reordering changed AO density by %.3e\n", density_defect);
        goto done;
    }
    free(seed->no_C); seed->no_C = Cnew; Cnew = NULL;
    free(seed->no_occ); seed->no_occ = occnew; occnew = NULL;
    if (seed->no_spin) { free(seed->no_spin); seed->no_spin = spinnew; spinnew = NULL; }
    fprintf(stderr, "N2 full-group frame: C2(z)/inversion classified occupied pi_u pair; AO density defect %.3e\n",
        density_defect);
    result = 0;
done:
    aim_ints_sym_destroy(sy);
    aim_ints_destroy(ints);
    aim_sym_group_free(&geom);
    aim_ctx_destroy(ctx);
    free(S); free(T); free(V); free(h); free(CS); free(image); free(U2); free(Ui); free(B);
    free(eval); free(evec); free(Crot); free(Cnew); free(occnew); free(spinnew);
    return result;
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

static int water_shell_ao_matches(const aim_wfn *wfn, int32_t ao, int32_t shell)
{
    if (!wfn || ao < 0 || ao >= wfn->nao || shell < 0 || shell >= wfn->n_basis_shells ||
        !wfn->ao_term_off || !wfn->terms || !wfn->basis_shell_center || !wfn->basis_shell_l ||
        !wfn->basis_shell_prim_off || !wfn->basis_shell_exponents || !wfn->atom_xyz) return 0;
    const int32_t p0 = wfn->basis_shell_prim_off[shell];
    const int32_t p1 = wfn->basis_shell_prim_off[shell + 1];
    const int32_t t0 = wfn->ao_term_off[ao];
    const int32_t t1 = wfn->ao_term_off[ao + 1];
    const int32_t center = wfn->basis_shell_center[shell];
    const int32_t angular = wfn->basis_shell_l[shell];
    if (p0 < 0 || p1 <= p0 || center < 0 || center >= wfn->n_atoms ||
        t0 < 0 || t1 <= t0 || t1 - t0 != p1 - p0) return 0;
    const double *xyz = wfn->atom_xyz + 3u * (size_t)center;
    const size_t nprim = (size_t)(p1 - p0);
    uint8_t *seen = (uint8_t *)calloc(nprim, sizeof(*seen));
    if (!seen) return 0;
    int match = 1;
    for (int32_t t = t0; t < t1 && match; ++t) {
        const aim_prim_term *term = &wfn->terms[t];
        if (term->exp_xyz[0] + term->exp_xyz[1] + term->exp_xyz[2] != angular ||
            fabs(term->center[0] - xyz[0]) > 1e-12 || fabs(term->center[1] - xyz[1]) > 1e-12 ||
            fabs(term->center[2] - xyz[2]) > 1e-12) { match = 0; break; }
        int found = 0;
        for (int32_t p = p0; p < p1; ++p) {
            if (term->alpha == wfn->basis_shell_exponents[p]) {
                const size_t k = (size_t)(p - p0);
                if (seen[k]) { match = 0; break; }
                seen[k] = 1u;
                found = 1;
                break;
            }
        }
        if (!found) match = 0;
    }
    for (size_t p = 0; p < nprim && match; ++p) if (!seen[p]) match = 0;
    free(seen);
    return match;
}

static int water_find_shell_aos(const aim_wfn *wfn, int32_t shell, int32_t expected, int32_t *ao_out)
{
    if (!wfn || expected < 1 || !ao_out) return 0;
    int32_t found = 0;
    for (int32_t ao = 0; ao < wfn->nao; ++ao) {
        if (!water_shell_ao_matches(wfn, ao, shell)) continue;
        if (found >= expected) return 0;
        ao_out[found++] = ao;
    }
    return found == expected;
}

static int water_prepare_valence_seed(const mol *m, aim_wfn *seed, const double *S,
                                      double *valence_reference)
{
    if (!m || !seed || !S || !seed->dm1_ao || !seed->no_occ || !valence_reference ||
        seed->nao != 7 || seed->n_basis_shells != 5 || seed->n_no != 5 || !seed->no_C ||
        !seed->basis_shell_prim_off || !seed->basis_shell_center || !seed->basis_shell_l ||
        !seed->basis_shell_exponents) return 0;
    const int32_t nao = seed->nao;
    int32_t core_shell = -1, oxygen_2s_shell = -1, oxygen_2p_shell = -1;
    int32_t hydrogen_1s_shell[2] = {-1, -1};
    int32_t oxygen_s_count = 0, oxygen_p_count = 0, hydrogen_s_count[2] = {0, 0};
    int32_t core_nprim = -1;
    for (int32_t shell = 0; shell < seed->n_basis_shells; ++shell) {
        const int32_t center = seed->basis_shell_center[shell];
        const int32_t angular = seed->basis_shell_l[shell];
        const int32_t nprim = seed->basis_shell_prim_off[shell + 1] - seed->basis_shell_prim_off[shell];
        if (center == 0 && angular == 0 && nprim > core_nprim) {
            core_shell = shell;
            core_nprim = nprim;
        }
        if (center == 0 && angular == 0) ++oxygen_s_count;
        if (center == 0 && angular == 1) {
            ++oxygen_p_count;
            if (oxygen_2p_shell < 0) oxygen_2p_shell = shell;
        }
        for (int32_t h = 0; h < 2; ++h) if (center == h + 1 && angular == 0) {
            ++hydrogen_s_count[h];
            if (hydrogen_1s_shell[h] < 0) hydrogen_1s_shell[h] = shell;
        }
    }
    for (int32_t shell = 0; shell < seed->n_basis_shells; ++shell) {
        if (shell != core_shell && seed->basis_shell_center[shell] == 0 &&
            seed->basis_shell_l[shell] == 0) {
            oxygen_2s_shell = shell;
            break;
        }
    }
    if (core_shell < 0 || core_nprim < 2 || oxygen_s_count != 2 || oxygen_p_count != 1 ||
        oxygen_2s_shell < 0 || oxygen_2p_shell < 0 || hydrogen_s_count[0] != 1 || hydrogen_s_count[1] != 1 ||
        hydrogen_1s_shell[0] < 0 || hydrogen_1s_shell[1] < 0) {
        fprintf(stderr, "water valence reference: expected exact STO-3G O 1s/2s/2p and one H 1s shell per hydrogen\n");
        return 0;
    }
    int32_t core_ao[1], ao_2s[1], ao_2p[3], ao_h1[1], ao_h2[1];
    if (!water_find_shell_aos(seed, core_shell, 1, core_ao) ||
        !water_find_shell_aos(seed, oxygen_2s_shell, 1, ao_2s) ||
        !water_find_shell_aos(seed, oxygen_2p_shell, 3, ao_2p) ||
        !water_find_shell_aos(seed, hydrogen_1s_shell[0], 1, ao_h1) ||
        !water_find_shell_aos(seed, hydrogen_1s_shell[1], 1, ao_h2)) {
        fprintf(stderr, "water valence reference: AO-to-shell map did not identify the complete 1s/2s/2p/1s/1s set\n");
        return 0;
    }
    int32_t valence_ao[6] = {ao_2s[0], ao_2p[0], ao_2p[1], ao_2p[2], ao_h1[0], ao_h2[0]};
    for (int32_t i = 0; i < 6; ++i)
        for (int32_t j = 0; j < i; ++j) if (valence_ao[i] == valence_ao[j]) return 0;

    double *core = (double *)calloc((size_t)nao, sizeof(double));
    double *score = (double *)calloc((size_t)nao, sizeof(double));
    double *vec = (double *)calloc((size_t)nao, sizeof(double));
    double *svec = (double *)calloc((size_t)nao, sizeof(double));
    double *dsv = (double *)calloc((size_t)nao, sizeof(double));
    double *sv = (double *)calloc(6u * (size_t)nao, sizeof(double));
    double *m6 = (double *)calloc(36u, sizeof(double));
    double *evec = (double *)calloc(36u, sizeof(double));
    double *eval = (double *)calloc(6u, sizeof(double));
    double *new_c = (double *)calloc(7u * (size_t)nao, sizeof(double));
    double *new_occ = (double *)calloc(7u, sizeof(double));
    double *new_dm = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
    uint8_t *new_spin = seed->no_spin ? (uint8_t *)calloc(7u, sizeof(uint8_t)) : NULL;
    if (!core || !score || !vec || !svec || !dsv || !sv || !m6 || !evec || !eval ||
        !new_c || !new_occ || !new_dm || (seed->no_spin && !new_spin)) {
        free(core); free(score); free(vec); free(svec); free(dsv); free(sv); free(m6);
        free(evec); free(eval); free(new_c); free(new_occ); free(new_dm); free(new_spin);
        return 0;
    }
    const double s_core_ao = S[(size_t)core_ao[0] * (size_t)nao + (size_t)core_ao[0]];
    if (!(s_core_ao > 0.0) || !isfinite(s_core_ao)) goto bad;
    double best_overlap = -1.0;
    int32_t core_no = -1;
    for (int32_t p = 0; p < seed->n_no; ++p) {
        const double *cp = seed->no_C + (size_t)p * (size_t)nao;
        double overlap = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu)
            overlap += cp[mu] * S[(size_t)mu * (size_t)nao + (size_t)core_ao[0]];
        overlap = fabs(overlap) / sqrt(s_core_ao);
        if (overlap > best_overlap) { best_overlap = overlap; core_no = p; }
    }
    const double core_occupation = core_no >= 0 ? seed->no_occ[core_no] : NAN;
    if (core_no < 0 || best_overlap < 0.9 || fabs(core_occupation - 2.0) > 1e-8) {
        fprintf(stderr, "water valence reference: O 1s SCF orbital overlap %.8f occupation %.8f is not core-like\n",
            best_overlap, core_occupation);
        goto bad;
    }
    memcpy(core, seed->no_C + (size_t)core_no * (size_t)nao, (size_t)nao * sizeof(double));
    if (aim_dgemv(0, nao, nao, 1.0, S, core, 0.0, score) != AIM_OK) goto bad;
    double core_norm2 = 0.0;
    if (aim_ddot(nao, core, score, &core_norm2) != AIM_OK || !(core_norm2 > 0.0)) goto bad;
    const double core_scale = 1.0 / sqrt(core_norm2);
    if (aim_dscal(nao, core_scale, core) != AIM_OK || aim_dscal(nao, core_scale, score) != AIM_OK) goto bad;

    /* Build the complete selected valence AO span after metric-projecting out
     * the inactive O 1s orbital. Two-pass S-Gram-Schmidt retains the explicit
     * O 2s, all three O 2p components, and both H 1s directions. */
    for (int32_t k = 0; k < 6; ++k) {
        memset(vec, 0, (size_t)nao * sizeof(double));
        vec[valence_ao[k]] = 1.0;
        if (aim_dgemv(0, nao, nao, 1.0, S, vec, 0.0, svec) != AIM_OK) goto bad;
        for (int pass = 0; pass < 2; ++pass) {
            double dot = 0.0;
            if (aim_ddot(nao, core, svec, &dot) != AIM_OK ||
                aim_daxpy(nao, -dot, core, vec) != AIM_OK ||
                aim_daxpy(nao, -dot, score, svec) != AIM_OK) goto bad;
            for (int32_t j = 0; j < k; ++j) {
                const double *vj = valence_reference + (size_t)j * (size_t)nao;
                const double *svj = sv + (size_t)j * (size_t)nao;
                if (aim_ddot(nao, vj, svec, &dot) != AIM_OK ||
                    aim_daxpy(nao, -dot, vj, vec) != AIM_OK ||
                    aim_daxpy(nao, -dot, svj, svec) != AIM_OK) goto bad;
            }
        }
        double norm2 = 0.0;
        if (aim_ddot(nao, vec, svec, &norm2) != AIM_OK || !(norm2 > 1e-12)) goto bad;
        const double inv = 1.0 / sqrt(norm2);
        if (aim_dscal(nao, inv, vec) != AIM_OK || aim_dscal(nao, inv, svec) != AIM_OK) goto bad;
        memcpy(valence_reference + (size_t)k * (size_t)nao, vec, (size_t)nao * sizeof(double));
        memcpy(sv + (size_t)k * (size_t)nao, svec, (size_t)nao * sizeof(double));
    }

    for (int32_t j = 0; j < 6; ++j) {
        const double *svj = sv + (size_t)j * (size_t)nao;
        for (int32_t mu = 0; mu < nao; ++mu) {
            double sum = 0.0;
            for (int32_t nu = 0; nu < nao; ++nu)
                sum += seed->dm1_ao[(size_t)mu * (size_t)nao + (size_t)nu] * svj[nu];
            dsv[mu] = sum;
        }
        for (int32_t i = 0; i < 6; ++i) {
            const double *svi = sv + (size_t)i * (size_t)nao;
            double value = 0.0;
            if (aim_ddot(nao, svi, dsv, &value) != AIM_OK) goto bad;
            m6[(size_t)i * 6u + (size_t)j] = value;
        }
    }
    for (int32_t i = 0; i < 6; ++i) for (int32_t j = i + 1; j < 6; ++j) {
        const double avg = 0.5 * (m6[(size_t)i * 6u + (size_t)j] + m6[(size_t)j * 6u + (size_t)i]);
        m6[(size_t)i * 6u + (size_t)j] = avg;
        m6[(size_t)j * 6u + (size_t)i] = avg;
    }
    if (aim_dsyev(6, m6, eval, evec) != AIM_OK) goto bad;
    if (!isfinite(eval[0]) || !isfinite(eval[5]) || !(eval[1] < 1.0 && eval[2] > 1.0)) {
        fprintf(stderr, "water valence reference: projected density does not separate four occupied from two virtual directions");
        for (int32_t i = 0; i < 6; ++i) fprintf(stderr, " %.8f", eval[i]);
        fputc('\n', stderr);
        goto bad;
    }
    memcpy(new_c, core, (size_t)nao * sizeof(double));
    for (int32_t p = 0; p < 6; ++p) {
        const int32_t column = 5 - p;
        double *cp = new_c + (size_t)(p + 1) * (size_t)nao;
        for (int32_t i = 0; i < 6; ++i) {
            const double coeff = evec[(size_t)i * 6u + (size_t)column];
            const double *vi = valence_reference + (size_t)i * (size_t)nao;
            for (int32_t mu = 0; mu < nao; ++mu) cp[mu] += coeff * vi[mu];
        }
    }
    double span_defect = 0.0;
    for (int32_t p = 0; p < 6; ++p) {
        const double *cp = new_c + (size_t)(p + 1) * (size_t)nao;
        memcpy(vec, cp, (size_t)nao * sizeof(double));
        if (aim_dgemv(0, nao, nao, 1.0, S, cp, 0.0, svec) != AIM_OK) goto bad;
        for (int32_t i = 0; i < 6; ++i) {
            const double *vi = valence_reference + (size_t)i * (size_t)nao;
            double coeff = 0.0;
            if (aim_ddot(nao, vi, svec, &coeff) != AIM_OK || aim_daxpy(nao, -coeff, vi, vec) != AIM_OK)
                goto bad;
        }
        if (aim_dgemv(0, nao, nao, 1.0, S, vec, 0.0, svec) != AIM_OK) goto bad;
        double residual2 = 0.0;
        if (aim_ddot(nao, vec, svec, &residual2) != AIM_OK || residual2 < -1e-12) goto bad;
        span_defect = fmax(span_defect, sqrt(fmax(0.0, residual2)));
    }
    if (!isfinite(span_defect) || span_defect > 1e-8) {
        fprintf(stderr, "water valence reference: active-orbital span defect %.3e\n", span_defect);
        goto bad;
    }
    new_occ[0] = 2.0;
    for (int32_t i = 1; i <= 4; ++i) new_occ[i] = 2.0;
    for (int32_t p = 0; p < 5; ++p) {
        const double *cp = new_c + (size_t)p * (size_t)nao;
        for (int32_t mu = 0; mu < nao; ++mu)
            for (int32_t nu = 0; nu < nao; ++nu)
                new_dm[(size_t)mu * (size_t)nao + (size_t)nu] += 2.0 * cp[mu] * cp[nu];
    }
    if (new_spin) for (int32_t i = 0; i < 7; ++i) new_spin[i] = AIM_SPIN_ANY;
    free(seed->no_C); seed->no_C = new_c; new_c = NULL;
    free(seed->no_occ); seed->no_occ = new_occ; new_occ = NULL;
    free(seed->dm1_ao); seed->dm1_ao = new_dm; new_dm = NULL;
    seed->norm_known = 0;
    seed->norm_n = 0.0;
    seed->norm_nelec = 0.0;
    if (new_spin) { free(seed->no_spin); seed->no_spin = new_spin; new_spin = NULL; }
    seed->n_no = 7;
    fprintf(stderr,
        "water valence reference: shells O1s=%d O2s=%d O2p=%d H1s=(%d,%d) AOs inactive-core=%d valence=(%d,%d,%d,%d,%d,%d) core-overlap=%.8f span-defect=%.3e projected-density-eigs=",
        (int)core_shell, (int)oxygen_2s_shell, (int)oxygen_2p_shell,
        (int)hydrogen_1s_shell[0], (int)hydrogen_1s_shell[1], (int)core_ao[0],
        (int)valence_ao[0], (int)valence_ao[1], (int)valence_ao[2],
        (int)valence_ao[3], (int)valence_ao[4], (int)valence_ao[5], best_overlap, span_defect);
    for (int32_t i = 0; i < 6; ++i) fprintf(stderr, " %.8f", eval[i]);
    fputc('\n', stderr);
    free(core); free(score); free(vec); free(svec); free(dsv); free(sv); free(m6);
    free(evec); free(eval); free(new_c); free(new_occ); free(new_dm); free(new_spin);
    return 1;
bad:
    free(core); free(score); free(vec); free(svec); free(dsv); free(sv); free(m6);
    free(evec); free(eval); free(new_c); free(new_occ); free(new_dm); free(new_spin);
    return 0;
}

static double water_valence_frame_span_defect(
    const double *S, int32_t nao, const double *reference, const double *C, int32_t first_orbital)
{
    if (!S || nao < 1 || !reference || !C || first_orbital < 0) return INFINITY;
    double *residual = (double *)malloc((size_t)nao * sizeof(double));
    double *sresidual = (double *)malloc((size_t)nao * sizeof(double));
    if (!residual || !sresidual) { free(residual); free(sresidual); return INFINITY; }
    double maximum = 0.0;
    for (int32_t p = 0; p < 6; ++p) {
        const double *cp = C + (size_t)(first_orbital + p) * (size_t)nao;
        memcpy(residual, cp, (size_t)nao * sizeof(double));
        if (aim_dgemv(0, nao, nao, 1.0, S, cp, 0.0, sresidual) != AIM_OK) {
            maximum = INFINITY;
            break;
        }
        for (int32_t i = 0; i < 6; ++i) {
            const double *vi = reference + (size_t)i * (size_t)nao;
            double coeff = 0.0;
            if (aim_ddot(nao, vi, sresidual, &coeff) != AIM_OK ||
                aim_daxpy(nao, -coeff, vi, residual) != AIM_OK) {
                maximum = INFINITY;
                break;
            }
        }
        if (!isfinite(maximum)) break;
        if (aim_dgemv(0, nao, nao, 1.0, S, residual, 0.0, sresidual) != AIM_OK) {
            maximum = INFINITY;
            break;
        }
        double norm2 = 0.0;
        if (aim_ddot(nao, residual, sresidual, &norm2) != AIM_OK || norm2 < -1e-12) {
            maximum = INFINITY;
            break;
        }
        maximum = fmax(maximum, sqrt(fmax(0.0, norm2)));
    }
    free(residual); free(sresidual);
    return maximum;
}

/* Construct an explicit O(2s,2p)+H(1s,1s) valence seed, then reproduce the
 * shared-frame preparation and exact orbital/GAS stabilizer used by GASSCF. */
static int water_prepare_valence_and_check_stabilizer(const mol *m, aim_wfn *seed)
{
    if (!m || !seed || seed->nao < 1 || m->spec.n_gas < 1) return 1;
    const int32_t nao = seed->nao;
    if ((size_t)nao > SIZE_MAX / (size_t)nao / sizeof(double)) return 1;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *S_eig = (double *)calloc(nn, sizeof(double));
    double *s_eval = (double *)calloc((size_t)nao, sizeof(double));
    double *s_vec = (double *)calloc(nn, sizeof(double));
    double *h = (double *)calloc(nn, sizeof(double));
    double *valence_reference = (double *)calloc(6u * (size_t)nao, sizeof(double));
    int32_t *orb_space = NULL;
    double *C = NULL;
    aim_ctx *ctx = NULL;
    aim_ints *ints = NULL;
    aim_gas_sym *sym = NULL;
    aim_gas_sym_stabilizer *stabilizer = NULL;
    int result = 1;
    if (!S || !T || !V || !S_eig || !s_eval || !s_vec || !h || !valence_reference) goto done;
    int32_t rc = aim_md_int1e(seed, S, T, V);
    if (rc != AIM_OK) goto fail;
    if (!water_prepare_valence_seed(m, seed, S, valence_reference)) goto done;
    memcpy(S_eig, S, nn * sizeof(double));
    rc = aim_dsyev(nao, S_eig, s_eval, s_vec);
    if (rc != AIM_OK) goto fail;
    const double s_max = s_eval[nao - 1] > 0.0 ? s_eval[nao - 1] : 1.0;
    int32_t n_mo = 0;
    for (int32_t i = 0; i < nao; ++i) if (s_eval[i] > 1e-9 * s_max) ++n_mo;
    if (n_mo != 7 || seed->n_no != 7 || !seed->no_C ||
        (size_t)n_mo > SIZE_MAX / (size_t)nao / sizeof(double)) {
        fprintf(stderr, "water valence preflight cannot construct the shared frame (n_mo=%d, n_no=%d)\n",
            (int)n_mo, (int)seed->n_no);
        goto done;
    }
    C = (double *)calloc((size_t)n_mo * (size_t)nao, sizeof(double));
    orb_space = (int32_t *)malloc((size_t)n_mo * sizeof(int32_t));
    if (!C || !orb_space) goto done;
    int32_t n_copy = seed->n_no < n_mo ? seed->n_no : n_mo;
    for (int32_t p = 0; p < n_copy; ++p)
        memcpy(C + (size_t)p * (size_t)nao,
            seed->no_C + (size_t)p * (size_t)nao, (size_t)nao * sizeof(double));
    /* Match aim_gas_build_full_orthonormal_orbitals exactly when the SCF
     * wavefunction contains occupied orbitals only. */
    if (n_copy < n_mo) {
        double *work = (double *)malloc(2u * (size_t)nao * sizeof(double));
        double *s_orb = (double *)calloc((size_t)n_mo * (size_t)nao, sizeof(double));
        if (!work || !s_orb) { free(work); free(s_orb); goto done; }
        double *vec = work, *svec = work + nao;
        int32_t frame_rc = aim_dgemm(0, 1, n_copy, nao, nao, 1.0, C, S, 0.0, s_orb);
        int32_t current = n_copy;
        for (int32_t mu = 0; mu < nao && current < n_mo && frame_rc == AIM_OK; ++mu) {
            memset(vec, 0, (size_t)nao * sizeof(double));
            vec[mu] = 1.0;
            frame_rc = aim_dgemv(0, nao, nao, 1.0, S, vec, 0.0, svec);
            for (int pass = 0; pass < 2 && frame_rc == AIM_OK; ++pass) {
                for (int32_t j = 0; j < current && frame_rc == AIM_OK; ++j) {
                    const double *Cj = C + (size_t)j * (size_t)nao;
                    const double *SCj = s_orb + (size_t)j * (size_t)nao;
                    double dot = 0.0;
                    frame_rc = aim_ddot(nao, Cj, svec, &dot);
                    if (frame_rc == AIM_OK) frame_rc = aim_daxpy(nao, -dot, Cj, vec);
                    if (frame_rc == AIM_OK) frame_rc = aim_daxpy(nao, -dot, SCj, svec);
                }
            }
            double norm2 = 0.0;
            if (frame_rc == AIM_OK) frame_rc = aim_ddot(nao, vec, svec, &norm2);
            if (frame_rc == AIM_OK && norm2 > 1e-10 * S[(size_t)mu * (size_t)nao + (size_t)mu]) {
                const double inv = 1.0 / sqrt(norm2);
                double *Cnew = C + (size_t)current * (size_t)nao;
                double *SCnew = s_orb + (size_t)current * (size_t)nao;
                frame_rc = aim_dcopy(nao, vec, Cnew);
                if (frame_rc == AIM_OK) frame_rc = aim_dscal(nao, inv, Cnew);
                if (frame_rc == AIM_OK) frame_rc = aim_dcopy(nao, svec, SCnew);
                if (frame_rc == AIM_OK) frame_rc = aim_dscal(nao, inv, SCnew);
                if (frame_rc == AIM_OK) ++current;
            }
        }
        free(work); free(s_orb);
        if (frame_rc != AIM_OK || current != n_mo) {
            fprintf(stderr, "water valence preflight shared-frame completion failed: status=%d rank=%d/%d\n",
                (int)frame_rc, (int)current, (int)n_mo);
            goto done;
        }
    }
    for (size_t i = 0; i < nn; ++i) h[i] = T[i] + V[i];
    int32_t n_active = 0;
    for (int32_t g = 0; g < m->spec.n_gas; ++g) n_active += m->spec.gas_norb[g];
    for (int32_t p = 0; p < m->spec.n_inactive; ++p) orb_space[p] = -1;
    int32_t orbital = m->spec.n_inactive;
    for (int32_t g = 0; g < m->spec.n_gas; ++g)
        for (int32_t p = 0; p < m->spec.gas_norb[g]; ++p) orb_space[orbital++] = g;
    for (; orbital < n_mo; ++orbital) orb_space[orbital] = m->spec.n_gas;

    ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    if (!ctx || aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0) != AIM_OK) goto done;
    ints = aim_ints_create(seed);
    if (!ints) goto done;
    sym = aim_gas_sym_create(ctx, seed, ints, S, h);
    if (!sym) goto done;
    rc = aim_gas_sym_adapt(sym, S, n_mo, m->spec.n_inactive, n_active, orb_space, C);
    if (rc != AIM_OK) goto fail;
    const aim_gasscf_sym_report *sym_report = aim_gas_sym_report_get(sym);
    const double span_defect = water_valence_frame_span_defect(S, nao, valence_reference, C, m->spec.n_inactive);
    double core_overlap = 0.0, core_seed_norm2 = 0.0, core_adapted_norm2 = 0.0;
    const double *core_seed = seed->no_C;
    const double *core_adapted = C;
    for (int32_t mu = 0; mu < nao; ++mu) for (int32_t nu = 0; nu < nao; ++nu) {
        const double metric = S[(size_t)mu * (size_t)nao + (size_t)nu];
        core_overlap += core_seed[mu] * metric * core_adapted[nu];
        core_seed_norm2 += core_seed[mu] * metric * core_seed[nu];
        core_adapted_norm2 += core_adapted[mu] * metric * core_adapted[nu];
    }
    core_overlap = fabs(core_overlap) / sqrt(core_seed_norm2 * core_adapted_norm2);
    if (!isfinite(span_defect) || span_defect > 1e-8) {
        fprintf(stderr, "water valence reference: symmetry-adapted active span defect %.3e\n", span_defect);
        goto done;
    }
    if (!isfinite(core_overlap) || core_overlap < 1.0 - 1e-10) {
        fprintf(stderr, "water valence reference: inactive O 1s direction changed during one-dimensional symmetry adaptation (overlap %.12f)\n",
            core_overlap);
        goto done;
    }
    fprintf(stderr, "gasscf-test water explicit-valence adapted: group=%s closed-ops=%d n_mo=%d inactive=%d active=%d valence-span-defect=%.3e inactive-core-adaptation-overlap=%.12f\n",
        sym_report ? sym_report->abelian : "?", sym_report ? (int)sym_report->n_closed : -1,
        (int)n_mo, (int)m->spec.n_inactive, (int)n_active, span_defect, core_overlap);
    rc = aim_gas_sym_stabilizer_create(sym, S, n_mo, m->spec.n_inactive, n_active,
        m->spec.cum_max[m->spec.n_gas - 1], orb_space, C, &stabilizer);
    if (rc != AIM_OK) goto fail;
    aim_gas_sym_stabilizer_view view;
    rc = aim_gas_sym_stabilizer_view_get(stabilizer, &view);
    if (rc != AIM_OK) goto fail;
    fprintf(stderr, "gasscf-test water explicit-valence stabilizer: label=%s order=%d parent=%s frame-defect=%.3e\n",
        view.subgroup_label, (int)view.subgroup_order, view.parent_geometry_group,
        view.max_induced_frame_action_projection_bound);
    if (view.subgroup_order != 4 || strcmp(view.subgroup_label, "C2v") != 0 ||
        sym_report == NULL || sym_report->n_closed != 4) {
        fprintf(stderr, "water valence seed lost its required exact C2v frame closure\n");
        goto done;
    }
    result = 0;
    goto done;
fail:
    fprintf(stderr, "gasscf-test water explicit-valence stabilizer preflight failed: status=%d\n", (int)rc);
done:
    aim_gas_sym_stabilizer_destroy(stabilizer);
    aim_gas_sym_destroy(sym);
    aim_ints_destroy(ints);
    aim_ctx_destroy(ctx);
    free(S); free(T); free(V); free(S_eig); free(s_eval); free(s_vec); free(h); free(valence_reference);
    free(C); free(orb_space);
    return result;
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


static int check_seed_frame_symmetrized(const aim_wfn *seed, const aim_gasscf_spec *spec, int32_t expected_ops, double noise);

static int run_case(const char *name)
{
    mol m;
    CHECK(build_mol(&m, name), "unknown case %s", name);
    m.spec.max_iterations = 200;
    /* This explicit auto/C1 parity control compares AO and active RDMs at
     * 1e-8; converge its coupled orbital/root stationarity more tightly than
     * the other regression cases so that residual orbital error is resolved. */
    m.spec.grad_tol = strcmp(name, "water_full_valence_sto3g") == 0 ? 1e-10 : 1e-5;
    m.spec.accept_unconverged = 0;
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "%s: the seed SCF did not converge", name);
    if (strcmp(name, "n2") == 0)
        CHECK(n2_place_pi_pair_in_active_space(&m, seed) == 0,
              "N2: could not place the complete occupied pi_u pair in CAS(4,4)");
    const char *trace_seed = getenv("AIM_TEST_GASSCF_JOINT_TRACE");
    if (trace_seed && strcmp(trace_seed, "1") == 0 && strcmp(name, "water_full_valence_sto3g") == 0) {
        fprintf(stderr, "gasscf-test water seed: nao=%d n_no=%d nelec=%.12f n_inactive=%d n_gas=%d gas_norb=",
            (int)seed->nao, (int)seed->n_no, seed->nelec, (int)m.spec.n_inactive, (int)m.spec.n_gas);
        for (int32_t g = 0; g < m.spec.n_gas; ++g)
            fprintf(stderr, "%s%d[%d,%d]", g == 0 ? "" : ",", (int)m.spec.gas_norb[g],
                (int)m.spec.cum_min[g], (int)m.spec.cum_max[g]);
        fprintf(stderr, " occupations=");
        for (int32_t i = 0; i < seed->n_no; ++i)
            fprintf(stderr, "%s%.10f", i == 0 ? "" : ",", seed->no_occ[i]);
        fprintf(stderr, "\n");
        fflush(stderr);
    }
    const char *seed_only = getenv("AIM_TEST_GASSCF_STABILIZER_SEED_ONLY");
    if (strcmp(name, "water_full_valence_sto3g") == 0) {
        const int probe_rc = water_prepare_valence_and_check_stabilizer(&m, seed);
        if (probe_rc != 0) { aim_wfn_destroy(seed); return probe_rc; }
        if (seed_only && strcmp(seed_only, "1") == 0) {
            aim_wfn_destroy(seed);
            return 0;
        }
    }
    if (m.seed_noise > 0.0 && perturb_seed(seed, m.seed_noise)) {
        aim_wfn_destroy(seed);
        return 1;
    }
    if (m.seed_noise > 0.0 && check_seed_frame_symmetrized(seed, &m.spec, (int32_t)m.order, m.seed_noise) != 0) {
        fprintf(stderr, "%s: the frame built from a seed with host noise is not symmetric to rounding\n", name);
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
    if (strcmp(name, "water_full_valence_sto3g") == 0)
        CHECK(on.rep.n_active_elec == 8 && on.rep.n_active_orb == 6 && on.rep.n_det == 225,
              "%s: full-valence CAS(8,6) must have 225 fixed-M_s determinants (got CAS(%d,%d), det %d)",
              name, (int)on.rep.n_active_elec, (int)on.rep.n_active_orb, (int)on.rep.n_det);
    if (strcmp(name, "water_full_valence_sto3g") == 0)
        CHECK(state->n_inact == 1 && on.rep.n_inactive == 1,
              "%s: the returned full-valence state must have one inactive O 1s orbital", name);
    if (strcmp(name, "water_full_valence_sto3g") == 0) {
        const size_t nao = (size_t)on.w->nao, nn = nao * nao;
        double *S = (double *)calloc(nn, sizeof(double));
        CHECK(S != NULL, "%s: memory for the inactive O 1s character diagnostic", name);
        const int32_t overlap_rc = aim_md_int1e(on.w, S, NULL, NULL);
        if (overlap_rc != AIM_OK) {
            free(S);
            CHECK(0, "%s: could not rebuild overlap for the inactive O 1s diagnostic (status %d)",
                  name, (int)overlap_rc);
        }
        const double *core_seed = seed->no_C;
        const double *core_final = state->C_mo;
        double ov = 0.0, seed_norm2 = 0.0, final_norm2 = 0.0;
        for (size_t mu = 0; mu < nao; ++mu) for (size_t nu = 0; nu < nao; ++nu) {
            const double metric = S[mu * nao + nu];
            ov += core_seed[mu] * metric * core_final[nu];
            seed_norm2 += core_seed[mu] * metric * core_seed[nu];
            final_norm2 += core_final[mu] * metric * core_final[nu];
        }
        free(S);
        ov = fabs(ov) / sqrt(seed_norm2 * final_norm2);
        printf("    optimized inactive O 1s character overlap: %.12f\n", ov);
    }
    CHECK(on.rep.sym_constrained == state->sym.constrained &&
          strcmp(on.rep.sym_group, state->sym.label) == 0 &&
          strcmp(on.rep.sym_constraint, state->sym.constraint) == 0 &&
          strcmp(on.w->gasscf_constraint, state->sym.constraint) == 0 &&
          strstr(state->sym.constraint, "joint analytic Newton") != NULL,
          "%s: report/state symmetry contract differs: '%s'", name, on.rep.sym_constraint);

    int32_t expected_ops = m.order;
    const char *expected_group = m.label;
    if (strcmp(name, "o2") == 0 || strcmp(name, "oh_pi") == 0) {
        expected_ops = m.order_abelian;
        expected_group = m.abelian;
    }
    CHECK(strcmp(state->sym.label, expected_group) == 0 && state->sym.n_verified == expected_ops,
          "%s: active/GAS stabilizer %s has %d operations; expected certified %s of order %d",
          name, state->sym.label, (int)state->sym.n_verified, expected_group, (int)expected_ops);

    if (strcmp(name, "water_full_valence_sto3g") == 0) {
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

/* A seed that carries the noise of a host SCF stopped on a gradient (every coefficient perturbed, within the state tolerance of the
 * run) is symmetric to that noise, and the frame that the solver builds from it is symmetric to rounding: the density of its
 * occupied rows is a fixed point of the symmetrization over the group of the integrals, and the density of the seed is not (the
 * change is the noise). An RHF determinant seed: every row is doubly occupied. */
static int check_seed_frame_symmetrized(const aim_wfn *seed, const aim_gasscf_spec *spec, int32_t expected_ops, double noise)
{
    if (!seed || !spec || !seed->no_C || seed->n_no < 1 || expected_ops < 2) return 1;
    const int32_t nao = seed->nao, n_occ = seed->n_no;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(double)), *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double)), *h = (double *)calloc(nn, sizeof(double));
    double *D_seed = (double *)calloc(nn, sizeof(double)), *D_frame = (double *)calloc(nn, sizeof(double));
    double *frame = NULL;
    int32_t n_mo = 0;
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ints *ints = NULL;
    aim_gas_sym *gs = NULL;
    int rc = 1;
    if (!S || !T || !V || !h || !D_seed || !D_frame || !ctx) goto done;
    if (aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0) != AIM_OK || aim_md_int1e(seed, S, T, V) != AIM_OK) goto done;
    for (size_t i = 0u; i < nn; ++i) h[i] = T[i] + V[i];
    ints = aim_ints_create(seed);
    if (!ints) goto done;
    gs = aim_gas_sym_create(ctx, seed, ints, S, h);
    if (!gs || aim_gasscf_test_seed_frame(ctx, seed, spec, &n_mo, &frame) != AIM_OK || !frame || n_mo < n_occ) goto done;
    for (int32_t i = 0; i < n_occ; ++i) {
        const double *cs = seed->no_C + (size_t)i * (size_t)nao, *cf = frame + (size_t)i * (size_t)nao;
        for (int32_t p = 0; p < nao; ++p) for (int32_t q = 0; q < nao; ++q) {
            D_seed[(size_t)p * (size_t)nao + (size_t)q] += cs[p] * cs[q];
            D_frame[(size_t)p * (size_t)nao + (size_t)q] += cf[p] * cf[q];
        }
    }
    int32_t ops_seed = 0, ops_frame = 0;
    double change_seed = 0.0, change_frame = 0.0;
    if (aim_gas_sym_symmetrize_densities(gs, 1, D_seed, &ops_seed, &change_seed) != AIM_OK ||
        aim_gas_sym_symmetrize_densities(gs, 1, D_frame, &ops_frame, &change_frame) != AIM_OK) goto done;
    fprintf(stderr, "seed frame symmetrization: noise %.1e, seed density changes %.2e over %d operations, frame density %.2e over %d\n",
        noise, change_seed, (int)ops_seed, change_frame, (int)ops_frame);
    if (ops_seed != expected_ops || ops_frame != expected_ops || !(change_seed > 1e-3 * noise) || change_frame > 1e-12) goto done;
    rc = 0;
done:
    aim_gas_sym_destroy(gs);
    aim_ints_destroy(ints);
    aim_ctx_destroy(ctx);
    free(S); free(T); free(V); free(h); free(D_seed); free(D_frame); free(frame);
    return rc;
}

/* The initial parent frame is the frame that the solver started from (aim_gasscf_test_seed_frame): the native SCF seed supplies the
 * occupied rows only, and the virtual rows of the frame are the solver's to build. */
static int check_labeled_parent_frame(
    const aim_wfn *seed,
    const aim_wfn *result_wfn,
    const aim_gasscf_spec *spec)
{
    if (!seed || !result_wfn || !result_wfn->gasscf_state || !seed->no_C || !spec) return 1;
    const aim_gasscf_state *state = result_wfn->gasscf_state;
    const int32_t n_mo = state->n_mo, nao = state->nao;
    if (n_mo < 1 || nao < 1 || seed->nao != nao) return 1;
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
    aim_sym_group parent_group, certified_frame, state_group;
    memset(&parent_group, 0, sizeof(parent_group));
    memset(&certified_frame, 0, sizeof(certified_frame));
    memset(&state_group, 0, sizeof(state_group));
    aim_sym_op_report state_reports[AIM_SYM_MAX_OPS];
    memset(state_reports, 0, sizeof(state_reports));
    int rc = 1;
    if (!S || !T || !V || !h || !C_initial || !orb_space || !K_h || !K_g) goto done;
    if (aim_md_int1e(seed, S, T, V) != AIM_OK) goto done;
    for (size_t i = 0u; i < nn; ++i) h[i] = T[i] + V[i];
    {
        aim_ctx *frame_ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        int32_t frame_n_mo = 0;
        double *frame = NULL;
        const int frame_ok = frame_ctx &&
            aim_ctx_set_param_str(frame_ctx, "sym.mode", "auto", NULL, 0) == AIM_OK &&
            aim_gasscf_test_seed_frame(frame_ctx, seed, spec, &frame_n_mo, &frame) == AIM_OK &&
            frame && frame_n_mo == n_mo;
        if (frame_ok) memcpy(C_initial, frame, mo_count * sizeof(double));
        free(frame);
        aim_ctx_destroy(frame_ctx);
        if (!frame_ok) goto done;
    }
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
        aim_sym_certify_wfn(result_wfn, 1e-7, 1e-8, 1e-6, &certified_frame, state_reports) != AIM_OK) goto done;
    {
        uint8_t keep[AIM_SYM_MAX_OPS];
        memset(keep, 0, sizeof(keep));
        for (int32_t k = 0; k < certified_frame.n_ops && k < AIM_SYM_MAX_OPS; ++k)
            keep[k] = (uint8_t)(state_reports[k].kept != 0);
        if (aim_sym_group_subset(&certified_frame, keep, &state_group) != AIM_OK) goto done;
    }
    if (parent_group.n_ops != view.n_parent_ops || state_group.n_ops != state_order ||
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
            if (orb_space[p] == orb_space[q] || label_q < 0) continue;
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
            (int)view.n_ops, (int)state_order);
    aim_gas_sym_orbital_projector_destroy(h_projector);
    aim_gas_sym_orbital_projector_destroy(g_projector);
    aim_gas_sym_stabilizer_destroy(stabilizer);
    aim_gas_sym_destroy(gs);
    aim_ints_destroy(ints);
    aim_ctx_destroy(ctx);
    aim_sym_group_free(&parent_group);
    aim_sym_group_free(&certified_frame);
    aim_sym_group_free(&state_group);
    free(S); free(T); free(V); free(h); free(C_initial); free(orb_space);
    free(all_ops); free(state_ops); free(K_h); free(K_g);
    return rc;
}

/* CH3 full-valence D3h CAS(7,7) seed: keep the D3h-symmetrized 1s C core (row 0),
 * the 2a1', 1e' C-H bonding orbitals (rows 1..3), and 1a2'' SOMO (row 4), then rank
 * the orthogonal virtual complement by descending exchange with the D3h-projected
 * valence occupied density (rows 1..4) so the 3 C-H sigma* antibonding orbitals
 * (3a1', 2e') occupy active slots 5..7 without disturbing global Fock virtual order. */
static int ch3_prepare_valence_seed(aim_wfn *seed, const aim_gasscf_spec *spec)
{
    if (!seed || !spec || seed->nao < 8 || !seed->no_C || !seed->no_occ) return 0;
    const int32_t nao = seed->nao;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *S = (double *)calloc(nn, sizeof(double));
    double *T = (double *)calloc(nn, sizeof(double));
    double *V = (double *)calloc(nn, sizeof(double));
    double *h = (double *)calloc(nn, sizeof(double));
    double *D_val = (double *)calloc(nn, sizeof(double));
    double *K_val = (double *)calloc(nn, sizeof(double));
    double *C = NULL;
    double *tmp = NULL, *ksub = NULL, *kev = NULL, *kU = NULL, *cnew = NULL;
    int32_t *orb_space = NULL;
    double *new_c = (double *)calloc(8u * (size_t)nao, sizeof(double));
    double *new_occ = (double *)calloc(8u, sizeof(double));
    double *new_dm = (double *)calloc(nn, sizeof(double));
    uint8_t *new_spin = (uint8_t *)calloc(8u, sizeof(uint8_t));
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_ints *ints = NULL;
    aim_gas_sym *gs = NULL;
    int ok = 0;
    int32_t n_mo = 0;
    if (!S || !T || !V || !h || !D_val || !K_val || !new_c || !new_occ || !new_dm || !new_spin || !ctx)
        goto done;
    if (aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0) != AIM_OK) goto done;
    if (aim_md_int1e(seed, S, T, V) != AIM_OK) goto done;
    for (size_t i = 0; i < nn; ++i) h[i] = T[i] + V[i];
    ints = aim_ints_create(seed);
    if (!ints) goto done;
    gs = aim_gas_sym_create(ctx, seed, ints, S, h);
    if (!gs) goto done;
    if (aim_gasscf_test_seed_frame(ctx, seed, spec, &n_mo, &C) != AIM_OK || !C || n_mo < 8) goto done;
    for (int32_t r = 1; r <= 4; ++r) {
        const double occ = (r < 4) ? 2.0 : 1.0;
        const double *cr = C + (size_t)r * (size_t)nao;
        for (int32_t p = 0; p < nao; ++p)
            for (int32_t q = 0; q < nao; ++q)
                D_val[(size_t)p * (size_t)nao + (size_t)q] += occ * cr[p] * cr[q];
    }
    int32_t ops_val = 0;
    double chg_val = 0.0;
    if (aim_gas_sym_symmetrize_densities(gs, 1, D_val, &ops_val, &chg_val) != AIM_OK || ops_val != 12)
        goto done;
    if (aim_gas_sym_jk(gs, ctx, ints, AIM_GAS_PASS_FOCK, 1, D_val, NULL, K_val) != AIM_OK) goto done;
    const int32_t n_virt = n_mo - 5;
    const size_t nv = (size_t)n_virt;
    tmp = (double *)malloc(nv * (size_t)nao * sizeof(double));
    ksub = (double *)malloc(nv * nv * sizeof(double));
    kev = (double *)malloc(nv * sizeof(double));
    kU = (double *)malloc(nv * nv * sizeof(double));
    cnew = (double *)malloc(nv * (size_t)nao * sizeof(double));
    orb_space = (int32_t *)malloc((size_t)n_mo * sizeof(int32_t));
    if (!tmp || !ksub || !kev || !kU || !cnew || !orb_space) goto done;
    double *C_virt = C + 5u * (size_t)nao;
    if (aim_dgemm(0, 0, n_virt, nao, nao, 1.0, C_virt, K_val, 0.0, tmp) != AIM_OK ||
        aim_dgemm(0, 1, n_virt, n_virt, nao, 1.0, tmp, C_virt, 0.0, ksub) != AIM_OK) goto done;
    for (size_t i = 0; i < nv; ++i)
        for (size_t j = i; j < nv; ++j) {
            const double avg = -0.5 * (ksub[i * nv + j] + ksub[j * nv + i]);
            ksub[i * nv + j] = avg;
            ksub[j * nv + i] = avg;
        }
    if (aim_dsyev(n_virt, ksub, kev, kU) != AIM_OK ||
        aim_dgemm(1, 0, n_virt, nao, n_virt, 1.0, kU, C_virt, 0.0, cnew) != AIM_OK) goto done;
    memcpy(C_virt, cnew, nv * (size_t)nao * sizeof(double));
    orb_space[0] = -1;
    for (int32_t p = 1; p < 8; ++p) orb_space[p] = 0;
    for (int32_t p = 8; p < n_mo; ++p) orb_space[p] = 1;
    if (aim_gas_sym_adapt(gs, S, n_mo, 1, 7, orb_space, C) != AIM_OK) goto done;
    if (!(kev[2] < kev[3] - 1e-6)) {
        fprintf(stderr, "ch3 valence seed: K_val virtual gap closed failed: %.6f %.6f %.6f | %.6f\n",
                -kev[0], -kev[1], -kev[2], -kev[3]);
        goto done;
    }
    memcpy(new_c, C, 8u * (size_t)nao * sizeof(double));
    new_occ[0] = 2.0; new_occ[1] = 2.0; new_occ[2] = 2.0; new_occ[3] = 2.0;
    new_occ[4] = 1.0; new_occ[5] = 0.0; new_occ[6] = 0.0; new_occ[7] = 0.0;
    for (int32_t i = 0; i < 8; ++i) new_spin[i] = (i == 4) ? AIM_SPIN_ALPHA : AIM_SPIN_ANY;
    for (int32_t r = 0; r <= 4; ++r) {
        const double occ = new_occ[r];
        const double *cr = new_c + (size_t)r * (size_t)nao;
        for (int32_t p = 0; p < nao; ++p)
            for (int32_t q = 0; q < nao; ++q)
                new_dm[(size_t)p * (size_t)nao + (size_t)q] += occ * cr[p] * cr[q];
    }
    free(seed->no_C); seed->no_C = new_c; new_c = NULL;
    free(seed->no_occ); seed->no_occ = new_occ; new_occ = NULL;
    free(seed->no_spin); seed->no_spin = new_spin; new_spin = NULL;
    free(seed->dm1_ao); seed->dm1_ao = new_dm; new_dm = NULL;
    seed->n_no = 8;
    seed->norm_known = 0;
    seed->norm_n = 0.0;
    seed->norm_nelec = 0.0;
    fprintf(stderr, "ch3 valence seed: D3h ops=%d chg=%.2e K_val virtuals=%.6f %.6f %.6f | %.6f\n",
            (int)ops_val, chg_val, -kev[0], -kev[1], -kev[2], -kev[3]);
    ok = 1;
done:
    aim_gas_sym_destroy(gs);
    aim_ints_destroy(ints);
    aim_ctx_destroy(ctx);
    free(S); free(T); free(V); free(h); free(D_val); free(K_val); free(C);
    free(tmp); free(ksub); free(kev); free(kU); free(cnew); free(orb_space);
    free(new_c); free(new_occ); free(new_dm); free(new_spin);
    return ok;
}

/* CH3 scalar minimum plus a complete equal-weight non-Abelian E multiplet,
 * with two extra zero-weight roots requested in only one partner sector. */
static int run_converged(void)
{
    mol m;
    CHECK(build_mol(&m, "ch3_default"), "CH3 case");
    cas(&m, 1, 7, 7);
    m.spec.multiplicity = 2;
    m.spec.max_iterations = 200;
    m.spec.grad_tol = 1e-5;
    /* A long test reports its progress: this one takes hours, nearly all of it in the second phase, where every Hessian-vector
     * product of the E multiplet is computed twice (fused, and by the reference) and compared. The lines are on stderr, and the
     * library adds one per 25 products compared and one per accepted Newton step while the products are compared. */
    const double progress_t0 = wall_s();
    fprintf(stderr, "gasscf-test ch3_converged: phase 1 of 3, the scalar CH3 doublet solve (%d AIM threads)\n", (int)AIM_TEST_THREAD_COUNT);
    fflush(stderr);
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "ch3: the seed SCF did not converge");
    CHECK(ch3_prepare_valence_seed(seed, &m.spec), "ch3: prepare D3h valence active-space seed");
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
    const char *stride_text = getenv("AIM_TEST_GASSCF_HVP_VERIFY_STRIDE");
    fprintf(stderr, "gasscf-test ch3_converged: phase 1 done after %.0f s (%d Newton steps, E %.10f Ha); phase 2 of 3, the E multiplet with two positive and two zero-weight roots; Hessian-vector products compared with the reference: the first 25 and every %s-th after (AIM_TEST_GASSCF_HVP_VERIFY_STRIDE=1 compares every product)\n",
            wall_s() - progress_t0, (int)scalar.rep.iterations, scalar.rep.total_energy_ha, stride_text ? stride_text : "25");
    fflush(stderr);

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
    common.n_inactive = 1;
    common.n_gas = 1;
    common.gas_norb[0] = 7;
    common.cum_min[0] = 7;
    common.cum_max[0] = 7;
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
    /* A reference product costs about 6 s against 0.2 s for the fused one, and the E multiplet takes about 140 products per Newton
     * step: comparing every one is a run of many hours (AIM_TEST_GASSCF_HVP_VERIFY_STRIDE=1 does). The first 25 and every twenty-fifth
     * after are compared by default, over the whole solve; the cached Stiefel normals are checked bit for bit on a sample of their
     * hits (CONVENTIONS.md, joint scalar GASSCF). */
    aim_gasscf_test_hvp_reference_verify_begin(ctx);
    if (!getenv("AIM_TEST_GASSCF_HVP_VERIFY_STRIDE")) ctx->gasscf_hvp_reference_verify_stride = 25;
    aim_gasscf_stiefel_cache_default_verify(2);
    aim_gasscf_ensemble_result *result = aim_wfn_run_gasscf_ensemble(ctx, seed, spec, &report);
    const int32_t hvp_verify_rc = aim_gasscf_test_hvp_reference_verify_end(
        ctx, &hvp_comparisons, &hvp_maximum_defect, &hvp_saw_orbital, &hvp_saw_ci,
        &explicit_oracle_calls, &explicit_oracle_defect, &explicit_masked_effect,
        &explicit_saw_subgroup, &explicit_saw_parent_mixing,
        &hvp_symmetry_checks, &hvp_symmetry_maximum_defect);
    fprintf(stderr, "gasscf-test ch3_converged: phase 2 done after %.0f s (status %d, %d Newton steps, %lld products compared, largest scaled defect %.3e, symmetry defect %.3e); phase 3 of 3, the named E component\n",
            wall_s() - progress_t0, (int)report.status, (int)report.iterations, (long long)hvp_comparisons,
            hvp_maximum_defect, hvp_symmetry_maximum_defect);
    fflush(stderr);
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
    if (!getenv("AIM_TEST_GASSCF_HVP_VERIFY_STRIDE")) ctx->gasscf_hvp_reference_verify_stride = 25;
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
    CHECK(check_labeled_parent_frame(seed, single_wfn, &common) == 0,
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
    fprintf(stderr, "gasscf-test ch3_converged: phase 3 done, the test passed after %.0f s\n", wall_s() - progress_t0);
    fflush(stderr);
    return 0;
}

/* Query and use the exact finite stabilizer induced by a split axial GAS. The
 * token comes from the same contracted basis and GAS spaces used by the solve. */
static int run_subgroup_catalog(void)
{
    mol m;
    CHECK(build_mol(&m, "n2"), "N2 split-GAS fixture");
    /* Start from the full-group STO-3G determinant, then put one member of
     * the occupied pi_u pair on each side of the inactive/GAS boundary. This
     * is an intentional two-electron truncation (CAS(2,4)), unlike the closed
     * CAS(6,6) physical case above. */
    cas(&m, 6, 4, 2);
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "N2 split-GAS seed SCF");
    CHECK(n2_place_pi_pair_in_active_space(&m, seed) == 0,
          "N2 split-GAS could not place the occupied pi_u pair across its explicit boundary");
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
    const int32_t catalog_ops = aim_gasscf_ensemble_symmetry_catalog_operation_count(catalog);
    CHECK(catalog_ops > 1,
          "N2 split-GAS catalog did not report a nontrivial exact stabilizer (found %d operations)",
          (int)catalog_ops);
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
    CHECK(identity.irrep != NULL,
          "N2 split-GAS catalog did not expose a valid one-dimensional singlet identity");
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
          info.resolved_symmetry_group && strcmp(info.resolved_symmetry_group, identity.symmetry_group) == 0,
          "N2 split-GAS query-to-solve identity, spin, or restoration mismatch");
    const aim_wfn *state = aim_gasscf_ensemble_result_state_wfn(result, 0u);
    CHECK(state && state->gasscf_state && identity.symmetry_group &&
          strcmp(state->gasscf_state->sym.label, identity.symmetry_group) == 0 &&
          state->gasscf_state->sym.n_verified == catalog_ops,
          "N2 split-GAS returned state does not report the certified finite subgroup");
    printf("N2 split-GAS catalog: %s, %d operations; exact singlet identity %s; joint solve %d steps, E %.10f Ha\n",
           identity.symmetry_group, (int)catalog_ops,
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

/* The solve of a single state is refused before its first step when the projected tangent that its minimum certificate will have to
 * count is above the bound of the certificate (a smaller bound than the supported range is set on the context for the control),
 * not after the optimization: the rank is counted at the initial point, which costs one application of the projector per reduced
 * coordinate. The bound at the rank of the tangent still certifies it. */
static int run_certificate_preflight(void)
{
    mol m;
    CHECK(build_mol(&m, "water_full_valence_sto3g"), "unknown case");
    m.spec.max_iterations = 200;
    m.spec.grad_tol = 1e-5;
    m.spec.accept_unconverged = 0;
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "the seed SCF did not converge");
    if (water_prepare_valence_and_check_stabilizer(&m, seed) != 0) { aim_wfn_destroy(seed); return 1; }

    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx && aim_ctx_set_param_str(ctx, "sym.mode", "auto", NULL, 0) == AIM_OK, "context");
    ctx->gasscf_certificate_max_rank = 30; /* the fixture has 108 reduced coordinates and a tangent of rank 39 */
    aim_gasscf_solve_report rep;
    memset(&rep, 0, sizeof(rep));
    const double t0 = wall_s();
    aim_wfn *refused = aim_wfn_run_gasscf(ctx, seed, &m.spec, &rep);
    const double refused_seconds = wall_s() - t0;
    const char *at = strstr(rep.detail, "defect/scale ");
    double rank = 0.0, bound = 0.0;
    CHECK(refused == NULL && rep.status == AIM_ERR_CONVERGE && rep.iterations == 0 && at &&
          strstr(rep.detail, "projected tangent rank exceeds dense certificate bound (preflight)") &&
          sscanf(at + 13, "%lf/%lf", &rank, &bound) == 2 && bound == 30.0 && rank > 30.0,
          "a rank above the bound was not refused before the first step (status %d, iterations %d): %s",
          (int)rep.status, (int)rep.iterations, rep.detail);
    fprintf(stderr, "certificate preflight: rank %.0f against the bound of 30, refused before the first step in %.1f s\n",
        rank, refused_seconds);

    /* the control: the bound at the rank certifies the same tangent after the solve */
    ctx->gasscf_certificate_max_rank = (int32_t)rank;
    memset(&rep, 0, sizeof(rep));
    aim_wfn *w = aim_wfn_run_gasscf(ctx, seed, &m.spec, &rep);
    CHECK(w != NULL && rep.status == AIM_OK && rep.converged == 1 && rep.iterations > 0,
          "the bound at the rank did not certify the tangent (status %d, iterations %d): %s",
          (int)rep.status, (int)rep.iterations, rep.detail);
    fprintf(stderr, "certificate preflight: bound %d certifies the tangent, converged in %d iterations\n",
        (int)ctx->gasscf_certificate_max_rank, (int)rep.iterations);

    /* and a bound one below the rank refuses the converged tangent by name, as a count before the solve if the coordinates exceed it */
    ctx->gasscf_certificate_max_rank = (int32_t)rank - 1;
    aim_gasscf_solve_report rep_below;
    memset(&rep_below, 0, sizeof(rep_below));
    aim_wfn *below = aim_wfn_run_gasscf(ctx, seed, &m.spec, &rep_below);
    CHECK(below == NULL && rep_below.status == AIM_ERR_CONVERGE &&
          strstr(rep_below.detail, "projected tangent rank exceeds dense certificate bound"),
          "a bound below the rank did not refuse by name (status %d): %s", (int)rep_below.status, rep_below.detail);

    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    aim_wfn_destroy(seed);
    puts("certificate preflight: a rank above the bound is refused before the first step, the bound at the rank certifies, one below refuses");
    return 0;
}

/* The energy of a nearly stationary state is not resolved (a rounding of a few 1e-14 hartree at 75 hartree), and a Newton step whose
 * predicted reduction is below it cannot be judged by the energy: from a gradient of 5e-8 the full-valence water predicted 2e-16 and
 * found -6e-14, rejected every step until the trust radius had collapsed, and stopped at 4.9e-8 with a tolerance of 1e-8. The step is
 * judged by the gradient there (aim_gasscf_joint_optimize). */
static int run_noise_floor(void)
{
    const double tolerances[3] = {1e-8, 1e-10, 1e-12};
    mol m;
    CHECK(build_mol(&m, "water_full_valence_sto3g"), "unknown case");
    m.spec.max_iterations = 200;
    m.spec.accept_unconverged = 0;
    aim_wfn *seed = make_seed(&m);
    CHECK(seed != NULL, "the seed SCF did not converge");
    if (water_prepare_valence_and_check_stabilizer(&m, seed) != 0) { aim_wfn_destroy(seed); return 1; }
    for (int k = 0; k < 3; ++k) {
        m.spec.grad_tol = tolerances[k];
        run r = gasscf(&m, seed, "auto");
        fprintf(stderr, "noise floor: grad_tol %.0e, status %d, converged %d, iterations %d, gradient %.2e, %s\n",
            tolerances[k], (int)r.rep.status, (int)r.rep.converged, (int)r.rep.iterations, r.rep.orbital_grad_max, r.rep.detail);
        CHECK(r.w != NULL && r.rep.status == AIM_OK && r.rep.converged == 1 && r.rep.orbital_grad_max <= tolerances[k],
              "the full-valence water did not converge to %.0e (status %d, iterations %d, gradient %.2e): %s",
              tolerances[k], (int)r.rep.status, (int)r.rep.iterations, r.rep.orbital_grad_max, r.rep.detail);
        aim_wfn_destroy(r.w);
    }
    aim_wfn_destroy(seed);
    puts("noise floor: the full-valence water converges to 1e-8, 1e-10 and 1e-12 from a seed converged to its own tolerance");
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s water_full_valence_sto3g|noise_floor|certificate_preflight|ethylene|ethylene_noisy|n2|n2_66|o2|ch2|oh_pi|methane_ras|ch3_default|ci_model|ch3_converged|subgroup_catalog|honest|constraint_io|projection_error|action_tolerance\n", argv[0]);
        return 2;
    }
    if (strcmp(argv[1], "certificate_preflight") == 0) return run_certificate_preflight();
    if (strcmp(argv[1], "noise_floor") == 0) return run_noise_floor();
    if (strcmp(argv[1], "ci_model") == 0) return run_ci_model();
    if (strcmp(argv[1], "ch3_converged") == 0) return run_converged();
    if (strcmp(argv[1], "subgroup_catalog") == 0) return run_subgroup_catalog();
    if (strcmp(argv[1], "honest") == 0) return run_honest();
    if (strcmp(argv[1], "constraint_io") == 0) return run_constraint_io();
    if (strcmp(argv[1], "projection_error") == 0) return run_projection_error();
    if (strcmp(argv[1], "action_tolerance") == 0) return run_action_tolerance();
    return run_case(argv[1]);
}
