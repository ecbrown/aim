/*
 * test_sym_spinor.c -- the double group, and the representation of the point group on the Kramers spinors of a
 *                      four-component state
 *
 *   1. the SU(2) lift of the operations of C2v, C3v, Td, D3d and Oh in several orientations: the quaternion of the proper part
 *      gives u, u sigma_k u^+ = sum_b R_bk sigma_b (the spin rotates as an axial vector, so the lift is the lift of R and not of
 *      its inverse), the lifts multiply as the operations do up to a sign, and the table of signs is a cocycle (the lifts form
 *      a group of twice the order: the double group).
 *   2. the matrices of the operations on the occupied spinors of a closed-shell Kramers pair on three atoms in the arrangement
 *      of water, aligned and rotated: all four operations map the spinors onto themselves (the small components carry the
 *      parity), U^+ U = 1, and U(g) U(h) = +-U(gh) with the sign of the table. The same pair with one spinor occupied (spin
 *      polarized) keeps the two-fold axis along the spin and loses the mirrors; rotated, the tilted two-fold axis is lost too.
 *   2b. the function identity at points: psi_q(g r) = Lambda(g) sum_p psi_p(r) U(g)^+_pq for the four components of every
 *      occupied spinor, with Lambda = diag(u, det u): the matrix of the operation is the matrix of the operation, and the
 *      overlap matrix of the image of a region is U S U^+ (the partner of an atom in the four-component AOM).
 *   3. the certificate of the state is the orbital one, it agrees with the sampling certificate on these states, and on the
 *      fixture whose spin frame is the laboratory's at every nucleus (the tilted pair) it keeps only the identity where the
 *      sampling certificate of the scalar fields keeps the axial group.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"
#include "aim_test_threads.h"
#include "aim_test_4c_fixture.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef AIM_HAVE_HDF5
int main(void) { printf("test_sym_spinor: skipped (no HDF5: the four-component state is not built)\n"); return 0; }
#else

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

/* 2 x 2 complex matrices, row-major real and imaginary parts */
static void c2_mul(const double ar[4], const double ai[4], const double br[4], const double bi[4], double cr[4], double ci[4])
{
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) {
            double re = 0.0, im = 0.0;
            for (int k = 0; k < 2; ++k) {
                re += ar[2 * i + k] * br[2 * k + j] - ai[2 * i + k] * bi[2 * k + j];
                im += ar[2 * i + k] * bi[2 * k + j] + ai[2 * i + k] * br[2 * k + j];
            }
            cr[2 * i + j] = re; ci[2 * i + j] = im;
        }
}

static void c2_dagger(const double ar[4], const double ai[4], double br[4], double bi[4])
{
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j) { br[2 * i + j] = ar[2 * j + i]; bi[2 * i + j] = -ai[2 * j + i]; }
}

static const double SIG_R[3][4] = {{0, 1, 1, 0}, {0, 0, 0, 0}, {1, 0, 0, -1}};
static const double SIG_I[3][4] = {{0, 0, 0, 0}, {0, -1, 1, 0}, {0, 0, 0, 0}};

/* the lift of every operation of a group of atoms */
static int test_lifts(const char *name, int32_t nat, const double *Z, const double *xyz, int32_t n_ops_expected)
{
    aim_sym_group grp;
    CHECK(aim_sym_detect_atoms(Z, NULL, NULL, NULL, nat, xyz, 1e-7, 1e-7, &grp) == AIM_OK, "%s: group", name);
    CHECK(grp.n_ops == n_ops_expected, "%s: %d operations (expected %d)", name, (int)grp.n_ops, (int)n_ops_expected);
    const int32_t n = grp.n_ops;
    int8_t *sign = (int8_t *)malloc((size_t)n * (size_t)n);
    int32_t *prod = (int32_t *)malloc((size_t)n * (size_t)n * sizeof(int32_t));
    double worst = 0.0;
    CHECK(sign && prod && aim_sym_double_group_signs(&grp, sign, prod, &worst) == AIM_OK && worst < 1e-12,
          "%s: the lifts do not form a double group (worst deviation %.2e)", name, worst);
    double ur[64][4], ui[64][4];
    CHECK(n <= 64, "too many operations");
    double d_vec = 0.0, d_prod = 0.0, d_unit = 0.0;
    for (int32_t k = 0; k < n; ++k) {
        double q[4];
        aim_sym_spinor_quaternion(&grp.ops[k], q);
        aim_sym_spinor_matrix(q, ur[k], ui[k]);
        double dr[4], di[4], tr[4], ti[4], mr[4], mi[4];
        c2_dagger(ur[k], ui[k], dr, di);
        c2_mul(ur[k], ui[k], dr, di, tr, ti);
        for (int i = 0; i < 4; ++i) d_unit = fmax(d_unit, fmax(fabs(tr[i] - (i == 0 || i == 3 ? 1.0 : 0.0)), fabs(ti[i])));
        /* u sigma_k u^+ = sum_b R_p[b][k] sigma_b, R_p the proper part det(R) R */
        const double det = grp.ops[k].det < 0.0 ? -1.0 : 1.0;
        for (int a = 0; a < 3; ++a) {
            c2_mul(ur[k], ui[k], SIG_R[a], SIG_I[a], tr, ti);
            c2_mul(tr, ti, dr, di, mr, mi);
            double er[4] = {0, 0, 0, 0}, ei[4] = {0, 0, 0, 0};
            for (int b = 0; b < 3; ++b)
                for (int i = 0; i < 4; ++i) { er[i] += det * grp.ops[k].R[3 * b + a] * SIG_R[b][i]; ei[i] += det * grp.ops[k].R[3 * b + a] * SIG_I[b][i]; }
            for (int i = 0; i < 4; ++i) d_vec = fmax(d_vec, fmax(fabs(mr[i] - er[i]), fabs(mi[i] - ei[i])));
        }
    }
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j) {
            double pr[4], pi[4];
            c2_mul(ur[i], ui[i], ur[j], ui[j], pr, pi);
            const int32_t k = prod[(size_t)i * (size_t)n + (size_t)j];
            const double s = (double)sign[(size_t)i * (size_t)n + (size_t)j];
            for (int e = 0; e < 4; ++e) d_prod = fmax(d_prod, fmax(fabs(pr[e] - s * ur[k][e]), fabs(pi[e] - s * ui[k][e])));
        }
    int neg = 0;
    for (size_t e = 0; e < (size_t)n * (size_t)n; ++e) if (sign[e] < 0) ++neg;
    printf("%s (%d operations): spin as an axial vector %.1e, u u^+ - 1 %.1e, u_i u_j = +-u_ij %.1e (%d of %d products change sign), "
           "cocycle ok\n", name, (int)n, d_vec, d_unit, d_prod, neg, (int)(n * n));
    CHECK(d_vec < 1e-13 && d_unit < 1e-13 && d_prod < 1e-13, "%s: the SU(2) lifts are wrong: %.2e %.2e %.2e", name, d_vec, d_unit, d_prod);
    CHECK(neg > 0, "%s: the double group has no sign changes (it cannot be the double cover)", name);
    free(sign); free(prod);
    aim_sym_group_free(&grp);
    return 0;
}

static void rotate_atoms(int32_t n, const double *in, const double R[9], double *out)
{
    for (int32_t a = 0; a < n; ++a)
        for (int i = 0; i < 3; ++i) out[3 * a + i] = R[3 * i] * in[3 * a] + R[3 * i + 1] * in[3 * a + 1] + R[3 * i + 2] * in[3 * a + 2];
}

static int test_double_groups(void)
{
    static const double ax[3] = {-0.4, 0.55, 0.73};
    double R[9];
    rot_axis_angle(ax, 1.17, R);
    const double zw[3] = {8, 1, 1}, xw[9] = {0.0, 0.0, 0.22, 1.43, 0.0, -0.89, -1.43, 0.0, -0.89};
    const double zn[4] = {7, 1, 1, 1}, xn[12] = {0.0, 0.0, 0.2, 1.7, 0.0, -0.5, -0.85, 1.47224318643355, -0.5, -0.85, -1.47224318643355, -0.5};
    const double zm[5] = {6, 1, 1, 1, 1},
                 xm[15] = {0, 0, 0, 1.1836, 1.1836, 1.1836, -1.1836, -1.1836, 1.1836, -1.1836, 1.1836, -1.1836, 1.1836, -1.1836, -1.1836};
    /* ethane, staggered (D3d, 12 operations): C-C along z, three H on each carbon staggered by 60 degrees */
    double ze[8] = {6, 6, 1, 1, 1, 1, 1, 1}, xe[24];
    {
        const double rcc = 1.45, rch = 2.06, hz = 0.69, hr = 1.94;
        (void)rch;
        xe[0] = 0; xe[1] = 0; xe[2] = rcc; xe[3] = 0; xe[4] = 0; xe[5] = -rcc;
        for (int k = 0; k < 3; ++k) {
            const double a = 2.0 * 3.14159265358979323846 * (double)k / 3.0, b = a + 3.14159265358979323846 / 3.0;
            xe[6 + 3 * k] = hr * cos(a); xe[7 + 3 * k] = hr * sin(a); xe[8 + 3 * k] = rcc + hz;
            xe[15 + 3 * k] = hr * cos(b); xe[16 + 3 * k] = hr * sin(b); xe[17 + 3 * k] = -rcc - hz;
        }
    }
    /* the octahedron: one atom at the centre and six on the axes (Oh, 48 operations) */
    const double zo[7] = {16, 9, 9, 9, 9, 9, 9},
                 xo[21] = {0, 0, 0, 2.9, 0, 0, -2.9, 0, 0, 0, 2.9, 0, 0, -2.9, 0, 0, 0, 2.9, 0, 0, -2.9};
    double xr[24];
    if (test_lifts("water", 3, zw, xw, 4)) return 1;
    rotate_atoms(3, xw, R, xr);
    if (test_lifts("water, rotated", 3, zw, xr, 4)) return 1;
    if (test_lifts("ammonia", 4, zn, xn, 6)) return 1;
    rotate_atoms(4, xn, R, xr);
    if (test_lifts("ammonia, rotated", 4, zn, xr, 6)) return 1;
    if (test_lifts("methane", 5, zm, xm, 24)) return 1;
    rotate_atoms(5, xm, R, xr);
    if (test_lifts("methane, rotated", 5, zm, xr, 24)) return 1;
    if (test_lifts("ethane, staggered", 8, ze, xe, 12)) return 1;
    rotate_atoms(8, xe, R, xr);
    if (test_lifts("ethane, staggered, rotated", 8, ze, xr, 12)) return 1;
    if (test_lifts("octahedron", 7, zo, xo, 48)) return 1;
    rotate_atoms(7, xo, R, xr);
    if (test_lifts("octahedron, rotated", 7, zo, xr, 48)) return 1;
    return 0;
}

/* complex matrix product C = A B (m x m) */
static void cm_mul(int32_t m, const double *ar, const double *ai, const double *br, const double *bi, double *cr, double *ci)
{
    for (int32_t i = 0; i < m; ++i)
        for (int32_t j = 0; j < m; ++j) {
            double re = 0.0, im = 0.0;
            for (int32_t k = 0; k < m; ++k) {
                re += ar[(size_t)i * (size_t)m + (size_t)k] * br[(size_t)k * (size_t)m + (size_t)j] -
                      ai[(size_t)i * (size_t)m + (size_t)k] * bi[(size_t)k * (size_t)m + (size_t)j];
                im += ar[(size_t)i * (size_t)m + (size_t)k] * bi[(size_t)k * (size_t)m + (size_t)j] +
                      ai[(size_t)i * (size_t)m + (size_t)k] * br[(size_t)k * (size_t)m + (size_t)j];
            }
            cr[(size_t)i * (size_t)m + (size_t)j] = re;
            ci[(size_t)i * (size_t)m + (size_t)j] = im;
        }
}

/* the state of the fixture: its certificate, its matrices, the sampling certificate for comparison */
static int test_fixture(const char *label, int open_shell, const double *rot, int two_comp, int32_t expect_used, int32_t expect_found)
{
    char path[512];
    snprintf(path, sizeof(path), "%s/test_sym_spinor_%d.wfx", AIM_BINARY_DIR, open_shell + (rot ? 2 : 0) + (two_comp ? 4 : 0));
    CHECK((two_comp ? aim_test_write_2c_c2v_rot(path, open_shell, rot) : aim_test_write_4c_c2v_rot(path, open_shell, rot)) == 0,
          "%s: write the fixture", label);
    int32_t st_rc = 0;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st_rc);
    remove(path);
    CHECK(d && st_rc == AIM_OK, "%s: load the fixture (%d)", label, (int)st_rc);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    CHECK(ctx != NULL, "context");
    aim_sym_state *st = NULL;
    CHECK(aim_sym_state_build_4c(ctx, d, &st) == AIM_OK && st, "%s: state", label);
    CHECK(st->certificate_kind == AIM_SYM_CERT_ORBITAL && st->n_found == expect_found && st->n_used == expect_used,
          "%s: %d of %d operations used with certificate %d (expected %d of %d, orbital): %s", label, (int)st->n_used, (int)st->n_found,
          (int)st->certificate_kind, (int)expect_used, (int)expect_found, st->summary);
    /* the sampling certificate of the scalar fields keeps at least the operations of the spinors */
    aim_sym_group cert;
    CHECK(aim_sym_detect_4c(ctx, d, &cert) == AIM_OK, "%s: sampling certificate", label);
    int agree = 1;
    for (int32_t k = 1; k < st->n_found; ++k) {
        if (!st->ops[k].kept) continue;
        int in_cert = 0;
        for (int32_t j = 0; j < cert.n_ops; ++j) {
            double dm = 0.0;
            for (int e = 0; e < 9; ++e) dm = fmax(dm, fabs(cert.ops[j].R[e] - st->found.ops[k].R[e]));
            if (dm < 1e-6) in_cert = 1;
        }
        if (!in_cert) agree = 0;
    }
    printf("%s: %d of %d operations, %s\n", label, (int)st->n_used, (int)st->n_found, st->summary);
    /* the stencil of the scalar fields is run for comparison; on a state without a small component it keeps only the identity (it
     * is built for the four-component fields), where the spinors, and the state, are symmetric: it is not the reference there */
    CHECK(agree || two_comp, "%s: the spinor certificate keeps an operation that the sampling certificate does not", label);
    printf("   sampling certificate of the scalar fields: %d operations\n", (int)cert.n_ops);
    aim_sym_group_free(&cert);
    /* matrices: the identity is orthonormal, the kept operations are unitary and multiply with the signs of the double group */
    aim_sym_spinor *sp = NULL;
    char why[160];
    CHECK(aim_sym_spinor_create(d, &sp, why, sizeof(why)) == AIM_OK && sp, "%s: spinors (%s)", label, why);
    const int32_t m = aim_sym_spinor_count(sp), n = st->n_found;
    CHECK(aim_sym_spinor_baseline(sp) < 1e-9, "%s: the spinors are orthonormal to %.1e", label, aim_sym_spinor_baseline(sp));
    int8_t *sign = (int8_t *)malloc((size_t)n * (size_t)n);
    int32_t *prod = (int32_t *)malloc((size_t)n * (size_t)n * sizeof(int32_t));
    double wd = 0.0;
    CHECK(sign && prod && aim_sym_double_group_signs(&st->found, sign, prod, &wd) == AIM_OK, "%s: signs", label);
    const size_t mm = (size_t)m * (size_t)m;
    double *Ur = (double *)malloc((size_t)n * mm * sizeof(double)), *Ui = (double *)malloc((size_t)n * mm * sizeof(double));
    double *Pr = (double *)malloc(mm * sizeof(double)), *Pi = (double *)malloc(mm * sizeof(double));
    CHECK(Ur && Ui && Pr && Pi, "memory");
    double d_unit = 0.0, d_prod = 0.0, worst_kept_leak = 0.0, min_rejected_leak = 1e300;
    for (int32_t k = 0; k < n; ++k) {
        aim_sym_spinor_report r;
        CHECK(aim_sym_spinor_op_matrix(sp, &st->found, k, Ur + (size_t)k * mm, Ui + (size_t)k * mm, &r) == AIM_OK, "%s: matrix %d", label, (int)k);
        if (st->ops[k].kept) { worst_kept_leak = fmax(worst_kept_leak, r.res_leak); d_unit = fmax(d_unit, r.res_unitary); }
        else min_rejected_leak = fmin(min_rejected_leak, r.res_leak);
    }
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j) {
            const int32_t k = prod[(size_t)i * (size_t)n + (size_t)j];
            if (!st->ops[i].kept || !st->ops[j].kept || !st->ops[k].kept) continue;
            cm_mul(m, Ur + (size_t)i * mm, Ui + (size_t)i * mm, Ur + (size_t)j * mm, Ui + (size_t)j * mm, Pr, Pi);
            const double s = (double)sign[(size_t)i * (size_t)n + (size_t)j];
            for (size_t e = 0; e < mm; ++e)
                d_prod = fmax(d_prod, fmax(fabs(Pr[e] - s * Ur[(size_t)k * mm + e]), fabs(Pi[e] - s * Ui[(size_t)k * mm + e])));
        }
    printf("   kept operations: leakage %.1e, U^+ U - 1 %.1e, U(g) U(h) = +-U(gh) %.1e; smallest leakage of a rejected one %.2f\n",
           worst_kept_leak, d_unit, d_prod, st->n_rejected > 0 ? min_rejected_leak : 0.0);
    CHECK(worst_kept_leak < 1e-10 && d_unit < 1e-10 && d_prod < 1e-9, "%s: the kept operations are not a unitary representation: %.2e %.2e %.2e",
          label, worst_kept_leak, d_unit, d_prod);
    CHECK(st->n_rejected == 0 || min_rejected_leak > 1e-3, "%s: a rejected operation leaks by %.2e only", label, min_rejected_leak);
    free(Ur); free(Ui); free(Pr); free(Pi); free(sign); free(prod);
    aim_sym_spinor_destroy(sp);
    aim_sym_state_free(st);
    aim_wfx_4c_density_destroy(d);
    aim_ctx_destroy(ctx);
    return 0;
}

/* the four components (large alpha, large beta, small alpha, small beta) of the active spinors at r, out[p * 8 + 2 c + {0,1}] */
static void spinor_values(const aim_wfx_4c_density *d, const double r[3], double *out)
{
    const int32_t m = d->n_active_spinors;
    memset(out, 0, (size_t)m * 8u * sizeof(double));
    for (int32_t mu = 0; mu < d->n_prims; ++mu) {
        const aim_prim_term *t = &d->terms[mu];
        const double dx = r[0] - t->center[0], dy = r[1] - t->center[1], dz = r[2] - t->center[2];
        const double g = t->weight * pow(dx, t->exp_xyz[0]) * pow(dy, t->exp_xyz[1]) * pow(dz, t->exp_xyz[2]) *
                         exp(-t->alpha * (dx * dx + dy * dy + dz * dz));
        for (int sg = 0; sg < 2; ++sg) {
            const size_t ch = (size_t)mu * 2u + (size_t)sg;
            const int comp = (d->prim_comp_base[mu] == 2 ? 2 : 0) + sg;
            for (size_t k = d->nz_c_off[ch]; k < d->nz_c_off[ch + 1u]; ++k) {
                double *o = out + (size_t)d->nz_c_ai[k] * 8u + 2u * (size_t)comp;
                o[0] += d->nz_c_re[k] * g;
                o[1] += d->nz_c_im[k] * g;
            }
        }
    }
}

static int test_function_identity(void)
{
    static const double ax[3] = {-0.4, 0.55, 0.73};
    double R[9];
    rot_axis_angle(ax, 1.17, R);
    char path[512];
    snprintf(path, sizeof(path), "%s/test_sym_spinor_identity.wfx", AIM_BINARY_DIR);
    CHECK(aim_test_write_4c_c2v_rot(path, 0, R) == 0, "write the fixture");
    int32_t st_rc = 0;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st_rc);
    remove(path);
    CHECK(d && st_rc == AIM_OK, "load (%d)", (int)st_rc);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_sym_state *st = NULL;
    CHECK(aim_sym_state_build_4c(ctx, d, &st) == AIM_OK && st && st->n_used == 4, "state");
    aim_sym_spinor *sp = NULL;
    CHECK(aim_sym_spinor_create(d, &sp, NULL, 0) == AIM_OK && sp, "spinors");
    const int32_t m = aim_sym_spinor_count(sp);
    double *Ur = (double *)malloc((size_t)m * (size_t)m * sizeof(double)), *Ui = (double *)malloc((size_t)m * (size_t)m * sizeof(double));
    double *P = (double *)malloc((size_t)m * 8u * sizeof(double)), *Q = (double *)malloc((size_t)m * 8u * sizeof(double));
    CHECK(Ur && Ui && P && Q, "memory");
    static const double pts[4][3] = {{0.31, -0.42, 0.57}, {-0.8, 0.25, -0.33}, {1.1, 0.6, 0.2}, {0.05, 0.7, -0.9}};
    double worst = 0.0, scale = 0.0;
    for (int32_t k = 0; k < st->n_found; ++k) {
        const aim_sym_op *op = &st->found.ops[k];
        CHECK(aim_sym_spinor_op_matrix(sp, &st->found, k, Ur, Ui, NULL) == AIM_OK, "matrix");
        double q[4], ur[4], ui[4];
        aim_sym_spinor_quaternion(op, q);
        aim_sym_spinor_matrix(q, ur, ui);
        const double det = op->det < 0.0 ? -1.0 : 1.0;
        for (int ip = 0; ip < 4; ++ip) {
            double gr[3];
            aim_sym_apply_point(op, st->found.com, pts[ip], gr);
            spinor_values(d, pts[ip], P);
            spinor_values(d, gr, Q);
            for (int32_t qq = 0; qq < m; ++qq) {
                /* v = sum_p psi_p(r) conj(U_qp) : (U^+)_pq = conj(U_qp) */
                double vr[4], vi[4];
                for (int c = 0; c < 4; ++c) {
                    double re = 0.0, im = 0.0;
                    for (int32_t p = 0; p < m; ++p) {
                        const double ar = P[(size_t)p * 8u + 2u * (size_t)c], ai = P[(size_t)p * 8u + 2u * (size_t)c + 1u];
                        const double br = Ur[(size_t)qq * (size_t)m + (size_t)p], bi = -Ui[(size_t)qq * (size_t)m + (size_t)p];
                        re += ar * br - ai * bi;
                        im += ar * bi + ai * br;
                    }
                    vr[c] = re; vi[c] = im;
                }
                /* Lambda v: u on (large alpha, large beta), det u on (small alpha, small beta) */
                for (int x = 0; x < 2; ++x) {
                    const double f = x == 0 ? 1.0 : det;
                    for (int i = 0; i < 2; ++i) {
                        double re = 0.0, im = 0.0;
                        for (int j = 0; j < 2; ++j) {
                            re += ur[2 * i + j] * vr[2 * x + j] - ui[2 * i + j] * vi[2 * x + j];
                            im += ur[2 * i + j] * vi[2 * x + j] + ui[2 * i + j] * vr[2 * x + j];
                        }
                        const int c = 2 * x + i;
                        const double dr = fabs(Q[(size_t)qq * 8u + 2u * (size_t)c] - f * re), di = fabs(Q[(size_t)qq * 8u + 2u * (size_t)c + 1u] - f * im);
                        worst = fmax(worst, fmax(dr, di));
                        scale = fmax(scale, fmax(fabs(Q[(size_t)qq * 8u + 2u * (size_t)c]), fabs(Q[(size_t)qq * 8u + 2u * (size_t)c + 1u])));
                    }
                }
            }
        }
    }
    /* the overlap matrix of a set of weighted points and of their images: S(gR) = U S(R) U^+ to rounding */
    double d_s = 0.0, s_scale = 0.0;
    {
        static const double wts[4] = {0.3, 0.5, 0.7, 1.1};
        const size_t mm = (size_t)m * (size_t)m;
        double *S0r = (double *)calloc(mm, sizeof(double)), *S0i = (double *)calloc(mm, sizeof(double));
        double *S1r = (double *)calloc(mm, sizeof(double)), *S1i = (double *)calloc(mm, sizeof(double));
        double *Or = (double *)calloc(mm, sizeof(double)), *Oi = (double *)calloc(mm, sizeof(double));
        double *Vp = (double *)malloc((size_t)m * 8u * sizeof(double)), *Vq = (double *)malloc((size_t)m * 8u * sizeof(double));
        CHECK(S0r && S0i && S1r && S1i && Or && Oi && Vp && Vq, "memory");
        for (int32_t k = 0; k < st->n_found; ++k) {
            const aim_sym_op *op = &st->found.ops[k];
            CHECK(aim_sym_spinor_op_matrix(sp, &st->found, k, Ur, Ui, NULL) == AIM_OK, "matrix");
            memset(S0r, 0, mm * sizeof(double)); memset(S0i, 0, mm * sizeof(double));
            memset(S1r, 0, mm * sizeof(double)); memset(S1i, 0, mm * sizeof(double));
            for (int ip = 0; ip < 4; ++ip) {
                double gr[3];
                aim_sym_apply_point(op, st->found.com, pts[ip], gr);
                spinor_values(d, pts[ip], Vp);
                spinor_values(d, gr, Vq);
                for (int32_t a = 0; a < m; ++a)
                    for (int32_t b = 0; b < m; ++b)
                        for (int c = 0; c < 4; ++c) {
                            const double *pa = Vp + (size_t)a * 8u + 2u * (size_t)c, *pb = Vp + (size_t)b * 8u + 2u * (size_t)c;
                            const double *qa = Vq + (size_t)a * 8u + 2u * (size_t)c, *qb = Vq + (size_t)b * 8u + 2u * (size_t)c;
                            S0r[(size_t)a * (size_t)m + (size_t)b] += wts[ip] * (pa[0] * pb[0] + pa[1] * pb[1]);
                            S0i[(size_t)a * (size_t)m + (size_t)b] += wts[ip] * (pa[0] * pb[1] - pa[1] * pb[0]);
                            S1r[(size_t)a * (size_t)m + (size_t)b] += wts[ip] * (qa[0] * qb[0] + qa[1] * qb[1]);
                            S1i[(size_t)a * (size_t)m + (size_t)b] += wts[ip] * (qa[0] * qb[1] - qa[1] * qb[0]);
                        }
            }
            CHECK(aim_sym_spinor_rotate_overlap(m, Ur, Ui, S0r, S0i, Or, Oi) == AIM_OK, "rotate");
            for (size_t e = 0; e < mm; ++e) {
                d_s = fmax(d_s, fmax(fabs(Or[e] - S1r[e]), fabs(Oi[e] - S1i[e])));
                s_scale = fmax(s_scale, fmax(fabs(S1r[e]), fabs(S1i[e])));
            }
        }
        free(S0r); free(S0i); free(S1r); free(S1i); free(Or); free(Oi); free(Vp); free(Vq);
    }
    printf("overlap matrix of the image of a set of points, S(gR) = U S(R) U^+: largest difference %.2e (largest element %.2e)\n", d_s, s_scale);
    CHECK(s_scale > 1e-4 && d_s < 1e-10 * s_scale, "the overlap matrix of the image is not U S U^+: %.3e (scale %.3e)", d_s, s_scale);
    printf("function identity psi_q(g r) = Lambda sum_p psi_p(r) U^+_pq for the four components of both occupied spinors, four points, "
           "four operations, rotated: largest difference %.2e (largest component %.2e)\n", worst, scale);
    CHECK(scale > 1e-2 && worst < 1e-10 * scale, "the representation matrices do not reproduce the spinors at points: %.3e (scale %.3e)", worst, scale);
    free(Ur); free(Ui); free(P); free(Q);
    aim_sym_spinor_destroy(sp);
    aim_sym_state_free(st);
    aim_wfx_4c_density_destroy(d);
    aim_ctx_destroy(ctx);
    return 0;
}

static int test_tilted(void)
{
    char path[512];
    snprintf(path, sizeof(path), "%s/tests/data/tilted_gaussian_pair_4c.wfx", AIM_SOURCE_DIR);
    int32_t st_rc = 0;
    aim_wfx_4c_density *d = aim_wfx_4c_density_load_state(path, 1, "CI_UNRELAXED", &st_rc);
    CHECK(d && st_rc == AIM_OK, "load the tilted pair (%d)", (int)st_rc);
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_OSTHREAD, AIM_TEST_THREAD_COUNT);
    aim_sym_state *st = NULL;
    CHECK(aim_sym_state_build_4c(ctx, d, &st) == AIM_OK && st, "state");
    aim_sym_group cert;
    CHECK(aim_sym_detect_4c(ctx, d, &cert) == AIM_OK, "sampling certificate");
    printf("tilted pair, spin frame of the laboratory at each nucleus: the spinors keep %d of %d operations, the scalar fields %d\n",
           (int)st->n_used, (int)st->n_found, (int)cert.n_ops);
    CHECK(st->certificate_kind == AIM_SYM_CERT_ORBITAL && st->n_used == 1 && cert.n_ops > 1,
          "the tilted pair: spinors keep %d (orbital %d), scalar fields %d", (int)st->n_used, (int)(st->certificate_kind == AIM_SYM_CERT_ORBITAL),
          (int)cert.n_ops);
    aim_sym_group_free(&cert);
    aim_sym_state_free(st);
    aim_wfx_4c_density_destroy(d);
    aim_ctx_destroy(ctx);
    return 0;
}

int main(void)
{
    if (test_double_groups()) return 1;
    static const double ax[3] = {-0.4, 0.55, 0.73};
    double R[9];
    rot_axis_angle(ax, 1.17, R);
    if (test_fixture("closed shell on three atoms (C2v)", 0, NULL, 0, 4, 4)) return 1;
    if (test_fixture("closed shell, rotated", 0, R, 0, 4, 4)) return 1;
    if (test_fixture("spin-polarized spinor (C2 along the spin)", 1, NULL, 0, 2, 4)) return 1;
    if (test_fixture("spin-polarized spinor, rotated (the spin is not along the axis)", 1, R, 0, 1, 4)) return 1;
    if (test_fixture("two-component closed shell, rotated (no small component)", 0, R, 1, 4, 4)) return 1;
    if (test_fixture("two-component spin-polarized spinor (C2 along the spin)", 1, NULL, 1, 2, 4)) return 1;
    if (test_function_identity()) return 1;
    if (test_tilted()) return 1;
    printf("test_sym_spinor: ok\n");
    return 0;
}

#endif
