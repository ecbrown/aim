/*
 * test_sym_orbital.c -- the representation of the point group on the orbitals, and the certificate it gives
 *
 *   1. the matrix of an operation on the orbitals of a one-centre basis that spans a full set of shells (s to g, spherical
 *      and Cartesian, contracted): orthogonal for every rotation and improper operation, a representation
 *      (U(g1) U(g2) = U(g1 g2)), and the function itself: phi_n(g^-1 r) = sum_m U_mn phi_m(r) at points that are not on
 *      any axis. This tests the Wigner matrices of R on the shells to l = 4 without a molecule.
 *   2. molecules from the native RHF, aligned and rigidly rotated (water, ammonia, methane): every operation of the
 *      certified group has an orthogonal matrix on the occupied orbitals, the matrices multiply as the group does, and
 *      the same identity at points.
 *   3. the certificate of the state: orbital for those, with the residual of every operation; a perturbed density is
 *      rejected at the size of the perturbation, and the sampling certificate agrees on the verdict; a state with complex
 *      orbitals or EDF core densities keeps the sampling certificate and says why.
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

static void rot_axis_angle(const double axis[3], double angle, double R[9])
{
    const double n = sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
    const double x = axis[0] / n, y = axis[1] / n, z = axis[2] / n, c = cos(angle), s = sin(angle), C = 1.0 - c;
    R[0] = c + x * x * C;     R[1] = x * y * C - z * s; R[2] = x * z * C + y * s;
    R[3] = y * x * C + z * s; R[4] = c + y * y * C;     R[5] = y * z * C - x * s;
    R[6] = z * x * C - y * s; R[7] = z * y * C + x * s; R[8] = c + z * z * C;
}

static void mat3_mul(const double A[9], const double B[9], double C[9])
{
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) C[3 * i + j] = A[3 * i] * B[j] + A[3 * i + 1] * B[3 + j] + A[3 * i + 2] * B[6 + j];
}

static double max_abs_diff(const double *a, const double *b, size_t n)
{
    double m = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double d = fabs(a[i] - b[i]);
        if (!(d <= m)) m = d;
    }
    return m;
}

/* the value of orbital n of the wavefunction at x */
static double orbital_at(const aim_wfn *w, int32_t n, const double x[3], double *ao)
{
    (void)aim_eval_ao_jet(w, x, 0, ao);
    double v = 0.0;
    for (int32_t mu = 0; mu < w->nao; ++mu) v += w->no_C[(size_t)n * (size_t)w->nao + (size_t)mu] * ao[mu];
    return v;
}

/* phi_n(g^-1 r) = sum_m U_mn phi_m(r) at a few points; returns the largest difference over the largest value */
static double function_identity(const aim_wfn *w, const aim_sym_group *grp, int32_t op, const double *U)
{
    const int32_t n_no = w->n_no;
    double *ao = (double *)calloc((size_t)w->nao + 8u, sizeof(double));
    double *pm = (double *)calloc((size_t)n_no, sizeof(double));
    double worst = 0.0, scale = 1e-300;
    static const double offs[6][3] = {{0.31, 0.47, 0.23}, {-0.52, 0.18, 0.66}, {0.74, -0.35, -0.41},
                                      {-0.27, -0.58, 0.39}, {1.13, 0.29, -0.62}, {-0.88, 0.71, 0.97}};
    const aim_sym_op *o = &grp->ops[op];
    /* the inverse operation of a point: R^T (r - com) + com (point groups) */
    for (int q = 0; q < 6; ++q) {
        const double r[3] = {grp->com[0] + offs[q][0], grp->com[1] + offs[q][1], grp->com[2] + offs[q][2]};
        const double d[3] = {r[0] - grp->com[0] - o->t[0], r[1] - grp->com[1] - o->t[1], r[2] - grp->com[2] - o->t[2]};
        double gi[3];
        for (int i = 0; i < 3; ++i) gi[i] = grp->com[i] + o->R[i] * d[0] + o->R[3 + i] * d[1] + o->R[6 + i] * d[2];
        for (int32_t m = 0; m < n_no; ++m) pm[m] = orbital_at(w, m, r, ao);
        for (int32_t n = 0; n < n_no; ++n) {
            const double lhs = orbital_at(w, n, gi, ao);
            double rhs = 0.0;
            for (int32_t m = 0; m < n_no; ++m) rhs += U[(size_t)m * (size_t)n_no + (size_t)n] * pm[m];
            if (fabs(lhs - rhs) > worst) worst = fabs(lhs - rhs);
            if (fabs(lhs) > scale) scale = fabs(lhs);
        }
    }
    free(ao); free(pm);
    return worst / scale;
}

/* ------------------------------------------------------------------------------------------------------------------ */

static int test_full_shells(int cart)
{
    /* one atom at the origin, shells s..g with two primitives each; the orbitals are the Loewdin-orthonormal AOs, so the
     * orbital space is the whole basis and every rotation and reflection maps it onto itself. */
    enum { N_SH = 5 };
    const int32_t l[N_SH] = {0, 1, 2, 3, 4};
    const int32_t shell_atom[N_SH] = {0, 0, 0, 0, 0};
    const int32_t nprim[N_SH] = {2, 2, 2, 2, 2};
    double alpha[2 * N_SH], cf[2 * N_SH];
    for (int s = 0; s < N_SH; ++s) {
        alpha[2 * s] = 1.1 + 0.17 * s; alpha[2 * s + 1] = 0.35 + 0.05 * s;
        cf[2 * s] = 0.6; cf[2 * s + 1] = 0.5;
    }
    const double Z = 6.0, xyz[3] = {0.1, -0.2, 0.3};
    int32_t nao = 0;
    for (int s = 0; s < N_SH; ++s) nao += cart ? (l[s] + 1) * (l[s] + 2) / 2 : 2 * l[s] + 1;
    double *occ = (double *)malloc((size_t)nao * sizeof(double));
    double *eye = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
    for (int32_t i = 0; i < nao; ++i) { occ[i] = 1.0; eye[(size_t)i * (size_t)nao + (size_t)i] = 1.0; }
    aim_wfn *w0 = aim_wfn_create_gto(1, &Z, xyz, N_SH, shell_atom, l, nprim, alpha, cf, cart, 0, nao, occ, eye);
    CHECK(w0 != NULL, "one-centre basis (cart %d)", cart);
    CHECK(w0->nao == nao, "nao %d vs %d", (int)w0->nao, (int)nao);
    double *S = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
    double *ev = (double *)malloc((size_t)nao * sizeof(double));
    double *V = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
    CHECK(aim_md_int1e(w0, S, NULL, NULL) == AIM_OK, "overlap");
    CHECK(aim_dsyev(nao, S, ev, V) == AIM_OK, "eigen");
    CHECK(ev[0] > 1e-9 * ev[nao - 1], "the shells are linearly independent (smallest %.2e)", ev[0]);
    double *C = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
    for (int32_t i = 0; i < nao; ++i)
        for (int32_t mu = 0; mu < nao; ++mu) C[(size_t)i * (size_t)nao + (size_t)mu] = V[(size_t)mu * (size_t)nao + (size_t)i] / sqrt(ev[i]);
    aim_wfn *w = aim_wfn_create_gto(1, &Z, xyz, N_SH, shell_atom, l, nprim, alpha, cf, cart, 0, nao, occ, C);
    CHECK(w != NULL, "orthonormal basis");
    aim_sym_orbital *o = NULL;
    char why[200];
    CHECK(aim_sym_orbital_create(w, &o, why, sizeof(why)) == AIM_OK, "orbital context: %s", why);
    CHECK(aim_sym_orbital_baseline(o) < 1e-10, "Loewdin orbitals are orthonormal to %.2e", aim_sym_orbital_baseline(o));

    const double axes[3][3] = {{0.3, 0.5, 0.8}, {-0.6, 0.2, 0.7}, {0.9, -0.4, 0.1}};
    const double angs[3] = {0.7311, 2.1, 4.4};
    double R[3][9];
    for (int k = 0; k < 3; ++k) rot_axis_angle(axes[k], angs[k], R[k]);
    const double com[3] = {xyz[0], xyz[1], xyz[2]}, zero[3] = {0.0, 0.0, 0.0};
    double *U[3], *Ui[3];
    for (int k = 0; k < 3; ++k) {
        U[k] = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
        Ui[k] = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
        aim_sym_orbital_report r;
        CHECK(aim_sym_orbital_matrix(o, R[k], com, zero, 1e-6, U[k], &r, NULL, 0, NULL) == AIM_OK && r.closed, "proper rotation %d", k);
        CHECK(r.res_unitary < 1e-9, "cart %d rotation %d: |U^T U - 1| = %.2e", cart, k, r.res_unitary);
        double neg[9];
        for (int i = 0; i < 9; ++i) neg[i] = -R[k][i];
        CHECK(aim_sym_orbital_matrix(o, neg, com, zero, 1e-6, Ui[k], &r, NULL, 0, NULL) == AIM_OK && r.closed, "improper %d", k);
        CHECK(r.res_unitary < 1e-9, "cart %d improper %d: |U^T U - 1| = %.2e", cart, k, r.res_unitary);
        aim_sym_group g;
        memset(&g, 0, sizeof(g));
        aim_sym_op op;
        memset(&op, 0, sizeof(op));
        memcpy(op.R, R[k], sizeof(op.R));
        g.n_ops = 1; g.ops = &op; memcpy(g.com, com, sizeof(com));
        const double fi = function_identity(w, &g, 0, U[k]);
        CHECK(fi < 1e-9, "cart %d rotation %d: phi_n(g^-1 r) = sum_m U_mn phi_m(r) to %.2e", cart, k, fi);
        memcpy(op.R, neg, sizeof(op.R));
        const double fj = function_identity(w, &g, 0, Ui[k]);
        CHECK(fj < 1e-9, "cart %d improper %d: the function identity to %.2e", cart, k, fj);
    }
    /* U(R1) U(R2) = U(R1 R2) */
    {
        double R12[9];
        mat3_mul(R[0], R[1], R12);
        double *U12 = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
        double *P = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
        CHECK(aim_sym_orbital_matrix(o, R12, com, zero, 1e-6, U12, NULL, NULL, 0, NULL) == AIM_OK, "product");
        CHECK(aim_dgemm(0, 0, nao, nao, nao, 1.0, U[0], U[1], 0.0, P) == AIM_OK, "U1 U2");
        const double d = max_abs_diff(P, U12, (size_t)nao * (size_t)nao);
        CHECK(d < 1e-9, "cart %d: U(R1) U(R2) - U(R1 R2) = %.2e", cart, d);
        free(U12); free(P);
    }
    printf("full shells s..g, %s: U orthogonal and a representation to better than 1e-9, the function identity holds\n",
           cart ? "Cartesian" : "spherical");
    for (int k = 0; k < 3; ++k) { free(U[k]); free(Ui[k]); }
    aim_sym_orbital_destroy(o);
    aim_wfn_destroy(w); aim_wfn_destroy(w0);
    free(occ); free(eye); free(S); free(ev); free(V); free(C);
    return 0;
}

/* ------------------------------------------------------------------------------------------------------------------ */

typedef struct mol {
    const char *name;
    int32_t n;
    double Z[8];
    double xyz[24];
    int32_t n_ops;      /* operations of the point group when the molecule is aligned */
    const char *label;
} mol;

static const mol MOLS[] = {
    {"water", 3, {8, 1, 1}, {0.0, 0.0, 0.22, 1.43, 0.0, -0.89, -1.43, 0.0, -0.89}, 4, "C2v"},
    {"ammonia", 4, {7, 1, 1, 1},
     {0.0, 0.0, 0.2, 1.7, 0.0, -0.5, -0.85, 1.47224318643355, -0.5, -0.85, -1.47224318643355, -0.5}, 6, "C3v"},
    {"methane", 5, {6, 1, 1, 1, 1},
     {0.0, 0.0, 0.0, 1.1836, 1.1836, 1.1836, -1.1836, -1.1836, 1.1836, -1.1836, 1.1836, -1.1836, 1.1836, -1.1836, -1.1836},
     24, "Td"},
};

static void rotate_xyz(int32_t n, const double *in, const double R[9], double *out)
{
    for (int32_t a = 0; a < n; ++a)
        for (int i = 0; i < 3; ++i) out[3 * a + i] = R[3 * i] * in[3 * a] + R[3 * i + 1] * in[3 * a + 1] + R[3 * i + 2] * in[3 * a + 2];
}

static int test_molecule(const mol *m, int rotated)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    double xyz[24];
    if (rotated) {
        const double ax[3] = {0.35, -0.62, 0.7};
        double R[9];
        rot_axis_angle(ax, 0.83, R);
        rotate_xyz(m->n, m->xyz, R, xyz);
    } else {
        memcpy(xyz, m->xyz, sizeof(xyz));
    }
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx, m->n, m->Z, xyz, 0, 1, &e);
    CHECK(w != NULL, "%s: native RHF", m->name);
    aim_sym_state *st = NULL;
    CHECK(aim_sym_state_build_wfn(ctx, w, &st) == AIM_OK && st, "%s: state", m->name);
    printf("%s%s: %s\n", m->name, rotated ? " (rotated)" : "", st->summary);
    CHECK(st->certificate_kind == AIM_SYM_CERT_ORBITAL, "%s: the certificate is orbital (%s)", m->name, st->orbital_why);
    CHECK(st->n_used == m->n_ops && st->n_found == m->n_ops && strcmp(st->used.schoenflies, m->label) == 0,
          "%s: %d of %d operations, %s", m->name, (int)st->n_used, (int)st->n_found, st->used.schoenflies);
    aim_sym_orbital *o = NULL;
    char why[200];
    CHECK(aim_sym_orbital_create(w, &o, why, sizeof(why)) == AIM_OK, "%s: orbital context: %s", m->name, why);
    const int32_t n_no = w->n_no;
    const size_t nn = (size_t)n_no * (size_t)n_no;
    double *U = (double *)malloc((size_t)st->used.n_ops * nn * sizeof(double));
    CHECK(U != NULL, "memory");
    double worst_u = 0.0, worst_fi = 0.0;
    for (int32_t k = 0; k < st->used.n_ops; ++k) {
        aim_sym_orbital_report r;
        CHECK(aim_sym_orbital_op_matrix(o, &st->used, k, U + (size_t)k * nn, &r, NULL, 0, NULL) == AIM_OK && r.closed, "%s: op %d", m->name, (int)k);
        if (r.res_unitary > worst_u) worst_u = r.res_unitary;
        CHECK(r.res_leak < st->tols.state_tol, "%s op %d: leakage %.2e", m->name, (int)k, r.res_leak);
        const double fi = function_identity(w, &st->used, k, U + (size_t)k * nn);
        if (fi > worst_fi) worst_fi = fi;
        CHECK(fi < 1e-5, "%s op %d: the function identity to %.2e", m->name, (int)k, fi);
    }
    /* the matrices multiply as the group does */
    double worst_mul = 0.0;
    double *P = (double *)malloc(nn * sizeof(double));
    for (int32_t i = 0; i < st->used.n_ops; ++i) {
        for (int32_t j = 0; j < st->used.n_ops; ++j) {
            double Rij[9];
            mat3_mul(st->used.ops[i].R, st->used.ops[j].R, Rij);
            int32_t k = -1;
            for (int32_t q = 0; q < st->used.n_ops && k < 0; ++q) if (max_abs_diff(Rij, st->used.ops[q].R, 9) < 1e-6) k = q;
            CHECK(k >= 0, "%s: the group is not closed", m->name);
            CHECK(aim_dgemm(0, 0, n_no, n_no, n_no, 1.0, U + (size_t)i * nn, U + (size_t)j * nn, 0.0, P) == AIM_OK, "gemm");
            const double d = max_abs_diff(P, U + (size_t)k * nn, nn);
            if (d > worst_mul) worst_mul = d;
        }
    }
    free(P);
    CHECK(worst_mul < 10.0 * st->tols.state_tol, "%s: U(g) U(h) - U(gh) = %.2e", m->name, worst_mul);
    printf("  %d operations: |U^T U - 1| %.2e, U(g) U(h) = U(gh) to %.2e, phi_n(g^-1 r) = sum_m U_mn phi_m(r) to %.2e\n",
           (int)st->used.n_ops, worst_u, worst_mul, worst_fi);
    free(U);
    aim_sym_orbital_destroy(o);
    aim_sym_state_free(st);
    aim_wfn_destroy(w);
    aim_ctx_destroy(ctx);
    return 0;
}

/* ------------------------------------------------------------------------------------------------------------------ */

/* The AOM of the atoms that are the image of another from U S U^T against the sum over every grid point, on the same grid
 * (both runs use the representatives to tune the angular rule, so the grids are identical). The work counters prove the
 * saving: the orbitals are evaluated on the grids of the orbit representatives only. */
static int test_aom(const mol *m, int rotated)
{
    double xyz[24];
    if (rotated) {
        const double ax[3] = {-0.4, 0.55, 0.73};
        double R[9];
        rot_axis_angle(ax, 1.17, R);
        rotate_xyz(m->n, m->xyz, R, xyz);
    } else {
        memcpy(xyz, m->xyz, sizeof(xyz));
    }
    aim_ctx *ctx0 = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx0 != NULL, "context");
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx0, m->n, m->Z, xyz, 0, 1, &e);
    CHECK(w != NULL, "%s: native RHF", m->name);
    aim_sym_group grp;
    CHECK(aim_sym_get_wfn(ctx0, w, &grp) == AIM_OK && grp.n_ops == m->n_ops, "%s: group of %d operations", m->name, (int)grp.n_ops);
    aim_sym_orbits orb;
    CHECK(aim_sym_build_orbits(&grp, m->n, xyz, 0.0, &orb) == AIM_OK, "orbits");
    const int32_t n_orbits = orb.n_orbits;
    aim_sym_orbits_free(&orb);
    aim_sym_group_free(&grp);
    aim_ctx_destroy(ctx0);

    const int32_t nat = m->n, nno = w->n_no;
    aim_aom_atom_result res[2][8];
    double *mat[2], *del[2], *vxc[2] = {NULL, NULL};
    int64_t psi[2], owner[2], rotated_blocks[2], vxc_owner[2] = {0, 0};
    const int with_vxc = !rotated; /* the pair term V_xc(A, B) on its own points: the same grid in both runs */
    double secs[2];
    for (int mode = 0; mode < 2; ++mode) { /* 0: from U, 1: the sum over every point */
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx != NULL, "context");
        CHECK(aim_ctx_set_param_f64(ctx, "quad.tol", 1e-4) == AIM_OK, "quad.tol");
        CHECK(aim_ctx_set_param_str(ctx, "obs.partner_rotation", mode == 0 ? "on" : "off", NULL, 0) == AIM_OK, "param");
        mat[mode] = (double *)calloc((size_t)nat * (size_t)nno * (size_t)nno, sizeof(double));
        del[mode] = (double *)calloc((size_t)nat * (size_t)nat, sizeof(double));
        memset(res[mode], 0, sizeof(res[mode]));
        if (with_vxc) vxc[mode] = (double *)calloc((size_t)nat * (size_t)nat, sizeof(double));
        clock_t t0 = clock();
        const int32_t rc = aim_compute_aom_localization(ctx, w, nat, NULL, res[mode], mat[mode], del[mode], vxc[mode]);
        secs[mode] = (double)(clock() - t0) / (double)CLOCKS_PER_SEC;
        CHECK(rc == AIM_OK, "%s: AOM rc %d (mode %d)", m->name, (int)rc, mode);
        psi[mode] = aim_sym_work_count(ctx, AIM_SYM_WORK_AOM_PSI);
        owner[mode] = aim_sym_work_count(ctx, AIM_SYM_WORK_AOM_OWNER);
        rotated_blocks[mode] = aim_sym_work_count(ctx, AIM_SYM_WORK_AOM_ROTATED);
        vxc_owner[mode] = aim_sym_work_count(ctx, AIM_SYM_WORK_VXC_OWNER);
        aim_ctx_destroy(ctx);
    }
    double d_mat = max_abs_diff(mat[0], mat[1], (size_t)nat * (size_t)nno * (size_t)nno);
    double d_del = max_abs_diff(del[0], del[1], (size_t)nat * (size_t)nat);
    double d_res = 0.0;
    for (int a = 0; a < nat; ++a) {
        const double v[3] = {fabs(res[0][a].lambda_loc - res[1][a].lambda_loc), fabs(res[0][a].N - res[1][a].N),
                             max_abs_diff(res[0][a].quadrupole_traceless, res[1][a].quadrupole_traceless, 9)};
        for (int i = 0; i < 3; ++i) if (!(v[i] <= d_res)) d_res = v[i];
    }
    printf("%s%s AOM (%d atoms, %d orbits): from U vs every point: AOM matrices %.2e, delta %.2e, lambda/N/quadrupole %.2e; "
           "orbitals evaluated at %lld vs %lld points, ownership ascents %lld vs %lld, %lld blocks rotated\n",
           m->name, rotated ? " (rotated)" : "", (int)nat, (int)n_orbits, d_mat, d_del, d_res, (long long)psi[0],
           (long long)psi[1], (long long)owner[0], (long long)owner[1], (long long)rotated_blocks[0]);
    CHECK(d_mat < 1e-8 && d_del < 1e-8 && d_res < 1e-8, "%s: AOM from U differs from the sum over every point: %.2e %.2e %.2e",
          m->name, d_mat, d_del, d_res);
    /* the direct sum classifies and evaluates every point of the representatives' grids (and evaluates the images of those);
     * the rotated sum, only one point of each orbit of the stabilizer on the representatives' grids, and a few of the others
     * to verify the reduction */
    const int64_t per_rep = psi[1] / (int64_t)nat, rep_pts = per_rep * (int64_t)n_orbits;
    CHECK(owner[1] == rep_pts && psi[1] == per_rep * (int64_t)nat, "direct: %lld ascents, %lld orbital points", (long long)owner[1],
          (long long)psi[1]);
    CHECK(psi[0] > 0 && psi[0] < rep_pts && owner[0] >= psi[0] && owner[0] - psi[0] <= 12 * (int64_t)n_orbits,
          "rotated: %lld orbital points, %lld ascents (direct: %lld)", (long long)psi[0], (long long)owner[0], (long long)rep_pts);
    CHECK(psi[0] * 10 < rep_pts * (int64_t)(m->n_ops >= 4 ? 7 : 9), "wedge reduction of the representatives' grids: %lld of %lld points",
          (long long)psi[0], (long long)rep_pts);
    CHECK(rotated_blocks[0] > 0 && rotated_blocks[1] == 0, "rotated blocks: %lld, %lld", (long long)rotated_blocks[0],
          (long long)rotated_blocks[1]);
    if (with_vxc) {
        const double d_vxc = max_abs_diff(vxc[0], vxc[1], (size_t)nat * (size_t)nat);
        double vmax = 0.0;
        for (int i = 0; i < nat * nat; ++i) if (fabs(vxc[1][i]) > vmax) vmax = fabs(vxc[1][i]);
        printf("   V_xc(A,B) pair term, points classified on the wedge vs every point: %.2e (largest %.3f); ownership ascents %lld vs %lld\n",
               d_vxc, vmax, (long long)vxc_owner[0], (long long)vxc_owner[1]);
        CHECK(vmax > 1e-3 && d_vxc < 1e-8 * (1.0 + vmax), "%s: the pair term differs: %.2e", m->name, d_vxc);
        CHECK(vxc_owner[0] > 0 && vxc_owner[0] < vxc_owner[1], "pair-term ascents: %lld vs %lld", (long long)vxc_owner[0], (long long)vxc_owner[1]);
    }
    for (int mode = 0; mode < 2; ++mode) { free(mat[mode]); free(del[mode]); free(vxc[mode]); }
    aim_wfn_destroy(w);
    (void)secs;
    return 0;
}

/* ------------------------------------------------------------------------------------------------------------------ */

/* The certificate against the density that it certifies. The occupied space of water is rotated by a small angle toward a
 * vector that no operation leaves alone, keeping the orbitals orthonormal; the leakage that the orbitals report is that
 * angle, to first order, and the sampling stencil of the same state, whose residual is a density difference, rejects at
 * the same order. A state that the orbitals do not describe keeps the sampling certificate and says why. */
static int test_perturbed_and_fallbacks(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    const mol *m = &MOLS[0];
    double e = 0.0;
    aim_wfn *w0 = aim_wfn_from_geometry(ctx, m->n, m->Z, m->xyz, 0, 1, &e);
    CHECK(w0 != NULL, "native RHF water");
    const int32_t nao = w0->nao, nno = w0->n_no;
    double *S = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
    CHECK(aim_md_int1e(w0, S, NULL, NULL) == AIM_OK, "overlap");
    /* v: a fixed vector, orthogonalized (in the S metric) to the occupied orbitals and normalized */
    double *v = (double *)malloc((size_t)nao * sizeof(double));
    double *Sv = (double *)malloc((size_t)nao * sizeof(double));
    for (int32_t mu = 0; mu < nao; ++mu) v[mu] = sin(1.0 + 0.7 * (double)mu) + 0.3 * cos(2.3 * (double)mu * (double)mu);
    for (int pass = 0; pass < 2; ++pass) {
        for (int32_t i = 0; i < nno; ++i) {
            const double *c = w0->no_C + (size_t)i * (size_t)nao;
            double d = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu) {
                double row = 0.0;
                for (int32_t nu = 0; nu < nao; ++nu) row += S[(size_t)mu * (size_t)nao + (size_t)nu] * v[nu];
                d += c[mu] * row;
            }
            for (int32_t mu = 0; mu < nao; ++mu) v[mu] -= d * c[mu];
        }
    }
    double nrm = 0.0;
    for (int32_t mu = 0; mu < nao; ++mu) {
        double row = 0.0;
        for (int32_t nu = 0; nu < nao; ++nu) row += S[(size_t)mu * (size_t)nao + (size_t)nu] * v[nu];
        Sv[mu] = row;
        nrm += v[mu] * row;
    }
    nrm = sqrt(nrm);
    for (int32_t mu = 0; mu < nao; ++mu) v[mu] /= nrm;
    double prev_leak = 0.0;
    static const double alphas[3] = {1e-5, 1e-6, 1e-7};
    for (int ia = 0; ia < 3; ++ia) {
        const double alpha = alphas[ia];
        char path[512];
        snprintf(path, sizeof(path), "%s/test_sym_orbital_perturbed_%d.wfx", AIM_BINARY_DIR, ia);
        aim_wfn *w1 = aim_wfn_from_geometry(ctx, m->n, m->Z, m->xyz, 0, 1, &e);
        CHECK(w1 != NULL, "native RHF water (perturbed)");
        /* orbital 2 rotates toward v, which leaves the span of the others alone and is not symmetric */
        double *c = w1->no_C + (size_t)2 * (size_t)nao;
        for (int32_t mu = 0; mu < nao; ++mu) c[mu] = cos(alpha) * c[mu] + sin(alpha) * v[mu];
        CHECK(aim_wfn_write_wfx3(w1, path) == AIM_OK, "write the perturbed state");
        aim_wfn_destroy(w1);
        int32_t st = 0;
        aim_wfn *w = aim_wfn_load_wfx(path, &st);
        CHECK(w != NULL, "load the perturbed state");
        aim_ctx *c2 = aim_ctx_create(AIM_EXEC_SERIAL, 1);
        CHECK(aim_ctx_set_param_f64(c2, "sym.state_tol", 1e-9) == AIM_OK, "tolerance");
        aim_sym_state *sx = NULL;
        CHECK(aim_sym_state_build_wfn(c2, w, &sx) == AIM_OK && sx, "state of the perturbed wavefunction");
        CHECK(sx->certificate_kind == AIM_SYM_CERT_ORBITAL, "orbital certificate (%s)", sx->orbital_why);
        aim_sym_group found;
        aim_sym_op_report *rs = (aim_sym_op_report *)calloc(AIM_SYM_MAX_OPS, sizeof(*rs));
        CHECK(aim_sym_certify_wfn(w, 1e-7, 1e-9, 1e-9, &found, rs) == AIM_OK && found.n_ops == sx->n_found, "stencil");
        double worst_leak = 0.0, best_leak = 1.0, worst_rho = 0.0;
        for (int32_t k = 1; k < sx->n_found; ++k) {
            if (sx->ops[k].res_leak > worst_leak) worst_leak = sx->ops[k].res_leak;
            if (sx->ops[k].res_leak < best_leak) best_leak = sx->ops[k].res_leak;
            if (rs[k].res_rho > worst_rho) worst_rho = rs[k].res_rho;
        }
        printf("water, an occupied orbital rotated by %.0e: leakage %.3e .. %.3e (the sine of the angle, first order), "
               "max |U^T U - 1| %.1e, stencil density residual %.3e\n", alpha, best_leak, worst_leak,
               sx->ops[1].res_unitary, worst_rho);
        CHECK(worst_leak > 0.2 * alpha && worst_leak < 3.0 * alpha, "the leakage is the rotation angle: %.3e for %.0e", worst_leak, alpha);
        CHECK(ia == 0 || worst_leak < 0.2 * prev_leak, "and falls linearly: %.3e after %.3e", worst_leak, prev_leak);
        prev_leak = worst_leak;
        /* a density residual of the same order: the verdicts of the two certificates agree at 0.5 and 5 times the angle */
        CHECK(worst_rho > 1e-3 * alpha && worst_rho < 100.0 * alpha, "the stencil sees the density change of the rotation: %.3e", worst_rho);
        aim_sym_state_free(sx);
        aim_ctx_destroy(c2);
        for (int tolx = 0; tolx < 2; ++tolx) {
            aim_ctx *c3 = aim_ctx_create(AIM_EXEC_SERIAL, 1);
            CHECK(aim_ctx_set_param_f64(c3, "sym.state_tol", tolx == 0 ? 0.3 * alpha : 5.0 * alpha) == AIM_OK, "tolerance");
            aim_sym_state *sy = NULL;
            CHECK(aim_sym_state_build_wfn(c3, w, &sy) == AIM_OK && sy, "state at a tolerance beside the angle");
            CHECK(tolx == 0 ? sy->n_used < sy->n_found : (sy->n_used == sy->n_found),
                  "tolerance %.0e (angle %.0e): %d of %d operations used", tolx == 0 ? 0.3 * alpha : 5.0 * alpha, alpha,
                  (int)sy->n_used, (int)sy->n_found);
            aim_sym_state_free(sy);
            aim_ctx_destroy(c3);
        }
        aim_sym_group_free(&found);
        free(rs);
        aim_wfn_destroy(w);
    }
    free(S); free(v); free(Sv);

    /* a wavefunction that the orbitals do not describe keeps the sampling certificate, and says why */
    {
        aim_sym_state *sx = NULL;
        double *im = (double *)calloc((size_t)nao * (size_t)nno, sizeof(double));
        CHECK(im != NULL, "memory");
        w0->mo_C_im = im;
        CHECK(aim_sym_state_build_wfn(ctx, w0, &sx) == AIM_OK && sx, "state with complex orbitals");
        printf("complex orbitals: %s\n", sx->summary);
        CHECK(sx->certificate_kind == AIM_SYM_CERT_SAMPLING && sx->sentinel == 1 && strstr(sx->orbital_why, "complex") != NULL &&
                  strstr(sx->summary, "no orbital proof: complex orbitals") != NULL && sx->n_used == 4,
              "complex orbitals: sampling certificate with its sentinel (%s)", sx->orbital_why);
        aim_sym_state_free(sx);
        w0->mo_C_im = NULL;
        free(im);
        const int32_t edf_atom[1] = {0}, edf_type[1] = {1};
        const double edf_exp[1] = {40.0}, edf_c[1] = {0.5};
        CHECK(aim_wfn_set_edf_primitives(w0, 1, edf_atom, edf_type, edf_exp, edf_c) == AIM_OK, "EDF");
        sx = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, w0, &sx) == AIM_OK && sx, "state with an EDF core density");
        CHECK(sx->certificate_kind == AIM_SYM_CERT_SAMPLING && strstr(sx->orbital_why, "EDF") != NULL && sx->n_used == 4,
              "EDF core densities: sampling certificate (%s)", sx->orbital_why);
        aim_sym_state_free(sx);
    }
    printf("perturbed density and the fallbacks: ok\n");
    aim_wfn_destroy(w0);
    aim_ctx_destroy(ctx);
    return 0;
}

/* ------------------------------------------------------------------------------------------------------------------ */

/* Cartesian primitives of a WFX file (the host format), and an open-shell determinant with spin-labelled orbitals. */
static int test_wfx_and_open_shell(void)
{
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    char path[512];
    snprintf(path, sizeof(path), "%s/test_sym_orbital_water.wfx", AIM_BINARY_DIR);
    double e = 0.0;
    aim_wfn *w0 = aim_wfn_from_geometry(ctx, MOLS[0].n, MOLS[0].Z, MOLS[0].xyz, 0, 1, &e);
    CHECK(w0 != NULL && aim_wfn_write_wfx3(w0, path) == AIM_OK, "write water");
    int32_t st = 0;
    aim_wfn *w = aim_wfn_load_wfx(path, &st);
    CHECK(w != NULL, "load water");
    CHECK(w->nao > w0->nao, "the file has primitive functions: %d against %d contracted", (int)w->nao, (int)w0->nao);
    aim_sym_state *sx = NULL;
    CHECK(aim_sym_state_build_wfn(ctx, w, &sx) == AIM_OK && sx, "state of the loaded file");
    printf("water from a WFX file (%d Cartesian primitives): %s\n", (int)w->nao, sx->summary);
    CHECK(sx->certificate_kind == AIM_SYM_CERT_ORBITAL && sx->n_used == 4, "primitive Cartesian shells: orbital certificate, %d operations",
          (int)sx->n_used);
    aim_sym_orbital *o = NULL;
    char why[200];
    CHECK(aim_sym_orbital_create(w, &o, why, sizeof(why)) == AIM_OK, "context: %s", why);
    double *U = (double *)malloc((size_t)w->n_no * (size_t)w->n_no * sizeof(double));
    for (int32_t k = 1; k < sx->used.n_ops; ++k) {
        CHECK(aim_sym_orbital_op_matrix(o, &sx->used, k, U, NULL, NULL, 0, NULL) == AIM_OK, "op %d", (int)k);
        const double fi = function_identity(w, &sx->used, k, U);
        CHECK(fi < 1e-8, "primitives, op %d: phi_n(g^-1 r) = sum_m U_mn phi_m(r) to %.2e", (int)k, fi);
    }
    free(U);
    aim_sym_orbital_destroy(o);
    aim_sym_state_free(sx);
    aim_wfn_destroy(w);
    aim_wfn_destroy(w0);

    /* triplet CH2: ROHF, doubly occupied orbitals without a spin label and two singly occupied ones */
    {
        const double Z[3] = {6.0, 1.0, 1.0}, xyz[9] = {0.0, 0.0, 0.0, 1.93, 0.0, 1.35, -1.93, 0.0, 1.35};
        aim_wfn *wt = aim_wfn_from_geometry(ctx, 3, Z, xyz, 0, 3, &e);
        CHECK(wt != NULL, "native ROHF triplet CH2");
        sx = NULL;
        CHECK(aim_sym_state_build_wfn(ctx, wt, &sx) == AIM_OK && sx, "state of triplet CH2");
        printf("triplet CH2 (ROHF): %s\n", sx->summary);
        CHECK(sx->certificate_kind == AIM_SYM_CERT_ORBITAL && sx->n_used == 4 && sx->n_found == 4,
              "open shell: orbital certificate (%s), %d of %d operations", sx->orbital_why, (int)sx->n_used, (int)sx->n_found);
        aim_sym_state_free(sx);
        aim_wfn_destroy(wt);
    }
    aim_ctx_destroy(ctx);
    return 0;
}

/* The electric response of water with the response orbitals evaluated on the grids of the orbit representatives only: the
 * density of a partner point is that of the representative and the vector of its derivatives with respect to the field
 * is rotated by the operation (rho(r; F) is invariant under (g r, R F)). The basin polarizabilities and charge derivatives
 * equal those of the sum over every point, and the work counter shows the saving. */
static int test_response_rotation(void)
{
    aim_ctx *ctx0 = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx0 != NULL, "context");
    const mol *m = &MOLS[0];
    double e = 0.0;
    aim_wfn *w = aim_wfn_from_geometry(ctx0, m->n, m->Z, m->xyz, 0, 1, &e);
    CHECK(w != NULL, "native RHF water");
    aim_ctx_destroy(ctx0);
    aim_electric_basin_result bas[2][8];
    aim_electric_response_report rep[2];
    int64_t psi[2];
    for (int mode = 0; mode < 2; ++mode) {
        aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
        CHECK(ctx != NULL && aim_ctx_set_param_f64(ctx, "quad.tol", 1e-3) == AIM_OK &&
                  aim_ctx_set_param_str(ctx, "obs.partner_rotation", mode == 0 ? "on" : "off", NULL, 0) == AIM_OK,
              "context and parameters");
        memset(bas[mode], 0, sizeof(bas[mode]));
        const int32_t rc = aim_eval_electric_response(ctx, w, 8, bas[mode], NULL, &rep[mode]);
        CHECK(rc == AIM_OK && rep[mode].n_basins == 3, "electric response (mode %d): rc %d, %d basins", mode, (int)rc,
              (int)rep[mode].n_basins);
        psi[mode] = aim_sym_work_count(ctx, AIM_SYM_WORK_RSP_PSI);
        aim_ctx_destroy(ctx);
    }
    double worst = 0.0;
    for (int b = 0; b < 3; ++b) {
        for (int c = 0; c < 9; ++c) {
            const double d[4] = {fabs(bas[0][b].alpha_total[c] - bas[1][b].alpha_total[c]),
                                 fabs(bas[0][b].alpha_bulk[c] - bas[1][b].alpha_bulk[c]),
                                 fabs(bas[0][b].alpha_ias_surface[c] - bas[1][b].alpha_ias_surface[c]),
                                 fabs(bas[0][b].alpha_ct_flux[c] - bas[1][b].alpha_ct_flux[c])};
            for (int i = 0; i < 4; ++i) if (!(d[i] <= worst)) worst = d[i];
        }
        for (int c = 0; c < 3; ++c) {
            const double d = fabs(bas[0][b].dN_bulk_dE[c] - bas[1][b].dN_bulk_dE[c]);
            if (!(d <= worst)) worst = d;
        }
        CHECK(fabs(bas[0][b].N - bas[1][b].N) < 1e-9, "basin %d population", b);
    }
    printf("water electric response, partner rotation vs every point: %.2e; response orbitals evaluated at %lld vs %lld points\n",
           worst, (long long)psi[0], (long long)psi[1]);
    CHECK(worst < 1e-8, "the response of the partner grids by rotation differs: %.3e", worst);
    CHECK(psi[0] * 3 == psi[1] * 2 && psi[0] > 0, "work: %lld points on the representatives (2 of 3 atoms) vs %lld", (long long)psi[0],
          (long long)psi[1]);
    aim_wfn_destroy(w);
    return 0;
}

int main(void)
{
    if (test_full_shells(0)) return 1;
    if (test_full_shells(1)) return 1;
    for (size_t i = 0; i < sizeof(MOLS) / sizeof(MOLS[0]); ++i) {
        if (test_molecule(&MOLS[i], 0)) return 1;
        if (test_molecule(&MOLS[i], 1)) return 1;
    }
    if (test_perturbed_and_fallbacks()) return 1;
    if (test_wfx_and_open_shell()) return 1;
    if (test_aom(&MOLS[0], 0)) return 1;
    if (test_aom(&MOLS[0], 1)) return 1;
    if (test_aom(&MOLS[1], 0)) return 1;
    if (test_aom(&MOLS[1], 1)) return 1;
    if (test_aom(&MOLS[2], 0)) return 1;
    if (test_response_rotation()) return 1;
    printf("test_sym_orbital: ok\n");
    return 0;
}
