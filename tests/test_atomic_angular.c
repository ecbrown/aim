/*
 * test_atomic_angular.c -- coupled shells and exact finite angular sectors
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

static int failed;
#define CHECK(condition) do { if (!(condition)) { \
    fprintf(stderr, "FAIL line %d: %s\n", __LINE__, #condition); failed = 1; \
} } while (0)

static int close_to(double a, double b)
{
    return fabs(a - b) < 2e-12;
}

static void check_shells(void)
{
    /* Omega_(1,1/2) = -(z alpha + (x+i y) beta)/sqrt(3) in the
     * normalized real p shell. The stretched d member fixes both phases. */
    const aim_atomic_orbital p = {0, 1, 1, 1, 0, 1}, d = {0, 2, 5, 5, 0, 1};
    aim_atomic_column col = {0};
    CHECK(aim_atomic_shell_column(&p, &col) == AIM_OK);
    CHECK(col.parity == -1 && col.kappa == 1 && col.time_reverse_phase == -1);
    CHECK(close_to(col.re[4], -1.0 / sqrt(3.0)) && close_to(col.re[1], col.re[4]) &&
          close_to(col.im[3], col.re[4]));
    CHECK(aim_atomic_shell_column(&d, &col) == AIM_OK);
    CHECK(col.parity == 1 && col.kappa == -3 && col.z == 2.5 && col.raise == 0.0);
    CHECK(close_to(col.re[8], 1.0 / sqrt(2.0)) && close_to(col.im[0], col.re[8]));
    CHECK(close_to(col.lower, sqrt(5.0)));
    for (int l = 0; l <= 6; ++l) {
        aim_atomic_column basis[26];
        int n = 0;
        for (int j = (l ? 2 * l - 1 : 1); j <= 2 * l + 1; j += 2) {
            for (int m = -j; m <= j; m += 2) {
                const aim_atomic_orbital a = {0, l, j, m, 0, 1}, b = {0, l, j, -m, 0, 1};
                aim_atomic_column other;
                CHECK(aim_atomic_shell_column(&a, &basis[n]) == AIM_OK);
                CHECK(aim_atomic_shell_column(&b, &other) == AIM_OK);
                if (failed) return;
                const aim_atomic_column *x = &basis[n++];
                const int sign = x->time_reverse_phase;
                CHECK(sign * other.time_reverse_phase == -1);
                CHECK(close_to(x->lower * x->lower - x->raise * x->raise, 2.0 * x->z));
                for (int i = 0; i < 2 * l + 1; ++i) {
                    CHECK(close_to(sign * other.re[2 * i], -x->re[2 * i + 1]));
                    CHECK(close_to(sign * other.im[2 * i], x->im[2 * i + 1]));
                    CHECK(close_to(sign * other.re[2 * i + 1], x->re[2 * i]));
                    CHECK(close_to(sign * other.im[2 * i + 1], -x->im[2 * i]));
                }
            }
        }
        CHECK(n == 2 * (2 * l + 1));
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                double re = 0.0, im = 0.0;
                for (int k = 0; k < n; ++k) {
                    re += basis[i].re[k] * basis[j].re[k] + basis[i].im[k] * basis[j].im[k];
                    im += basis[i].re[k] * basis[j].im[k] - basis[i].im[k] * basis[j].re[k];
                }
                CHECK(close_to(re, i == j ? 1.0 : 0.0) && close_to(im, 0.0));
            }
        }
    }
    const aim_atomic_orbital outside = {0, 1, 3, INT32_MIN, 0, 1};
    CHECK(aim_atomic_shell_column(&outside, &col) == AIM_ERR_ARG);
}

static void add_projector(const aim_atomic_sector *sec, double *p)
{
    const int n = sec->n_det, nc = sec->n_copy;
    for (int m = 0; m < sec->n_member; ++m) {
        const double *b = sec->basis + m * n * nc;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int a = 0; a < nc; ++a) p[i * n + j] += b[i * nc + a] * b[j * nc + a];
    }
}

/* Exact spin-orbit control H = sum_i l_i.s_i with unit coupling. The
 * one-electron p_{1/2},p_{3/2} eigenvalues are -1 and +1/2. */
static void check_spin_orbit(const aim_atomic_space *s, int n, const uint64_t *masks)
{
    double h[225] = {0}, zero[225] = {0};
    for (int i = 0; i < n; ++i) {
        const uint64_t low = masks[i] & 3u;
        h[i * n + i] = low == 3u ? -2.0 : (low ? -0.5 : 1.0);
    }
    aim_atomic_resolution levels = {0};
    CHECK(aim_atomic_resolution_build(s, h, zero, 1e-11, 1e-11, &levels) == AIM_OK);
    CHECK(levels.n_block == (n == 15 ? 3 : 2) && levels.n_det == n);
    int total = 0;
    for (int b = 0; b < levels.n_block; ++b) {
        const aim_atomic_block *block = levels.block + b;
        const aim_atomic_sector *sec = &block->sector;
        const int j = sec->term.two_j / 2;
        CHECK(sec->term.parity == 1 && j >= 0 && j <= 2 && sec->n_member == 2 * j + 1);
        CHECK(close_to(block->energy[0], j == 0 ? -2.0 : -0.5));
        if (sec->n_copy == 2) CHECK(close_to(block->energy[1], 1.0));
        for (int a = 0; a < sec->n_copy; ++a) {
            double w[15], e[15];
            for (int k = 0; k < sec->n_member; ++k) {
                w[k] = 1.0 / sec->n_member;
                e[k] = block->energy[a];
            }
            const int offset = a * n * sec->n_member;
            CHECK(aim_atomic_multiplet_projector(sec, sec->n_member, block->ci_re + offset,
                  block->ci_im + offset, e, w, 1e-11, 1e-11, NULL, NULL) == AIM_OK);
            total += sec->n_member;
        }
    }
    CHECK(total == n && levels.identity_defect < 1e-12 && levels.reconstruction_defect < 1e-12);
    aim_atomic_resolution_free(&levels);
}

/* A complete p^2 configuration has 15 determinants. In LS it gives
 * 1S, 3P and 1D. With spin-orbit coupling J=0,1,2 occur 2,1,2 times.
 * A rotation-closed GAS holding one electron in each j subshell keeps
 * eight determinants. Its J=1 and J=2 projectors agree with the
 * restrictions of the full ones, before any Hamiltonian is solved. */
static void check_p2(void)
{
    const aim_atomic_orbital jj[6] = {
        {0,1,1,-1,0,1}, {0,1,1,1,0,1}, {0,1,3,-3,0,1},
        {0,1,3,-1,0,1}, {0,1,3,1,0,1}, {0,1,3,3,0,1}
    };
    aim_atomic_orbital ls[6];
    uint64_t full[15], gas[8];
    int index[8], nf = 0, ng = 0;
    for (int i = 0; i < 6; ++i) {
        ls[i] = (aim_atomic_orbital){0, 1, -1, 2 * (i % 3 - 1), i < 3 ? 1 : -1, 1};
        for (int j = i + 1; j < 6; ++j) {
            full[nf] = (UINT64_C(1) << i) | (UINT64_C(1) << j);
            if (i < 2 && j >= 2) { index[ng] = nf; gas[ng++] = full[nf]; }
            ++nf;
        }
    }
    aim_atomic_space *sf = NULL, *rel = NULL, *restricted = NULL, *bad = NULL;
    CHECK(aim_atomic_space_create(6, ls, nf, full, &sf) == AIM_OK);
    CHECK(aim_atomic_space_create(6, jj, nf, full, &rel) == AIM_OK);
    CHECK(aim_atomic_space_create(6, jj, ng, gas, &restricted) == AIM_OK);
    CHECK(aim_atomic_space_create(6, jj, ng - 1, gas, &bad) == AIM_ERR_UNSUPPORTED);
    CHECK(aim_atomic_space_create(5, jj, ng, gas, &bad) == AIM_ERR_UNSUPPORTED);
    CHECK(aim_atomic_space_create(6, ls, ng, gas, &bad) == AIM_ERR_UNSUPPORTED);
    if (failed) goto done;
    check_spin_orbit(rel, nf, full);
    check_spin_orbit(restricted, ng, gas);
    double ls_sum[225] = {0}, jj_sum[225] = {0}, gas_sum[64] = {0};
    for (int j = 0; j <= 3; ++j) {
        const aim_atomic_term a = {j, j == 1 ? 2 : 0, -1, 1}, b = {-1, -1, 2 * j, 1};
        const int count[4] = {2, 1, 2, 0};
        aim_atomic_sector x = {0}, y = {0}, z = {0};
        CHECK(aim_atomic_sector_build(sf, &a, &x) == AIM_OK && x.n_copy == (j <= 2));
        CHECK(aim_atomic_sector_build(rel, &b, &y) == AIM_OK && y.n_copy == count[j]);
        CHECK(aim_atomic_sector_build(restricted, &b, &z) == AIM_OK && z.n_copy == (j == 1 || j == 2));
        if (!failed) {
            double p[225] = {0}, q[64] = {0};
            if (x.n_copy) add_projector(&x, ls_sum);
            if (y.n_copy) { add_projector(&y, jj_sum); add_projector(&y, p); }
            if (z.n_copy) { add_projector(&z, gas_sum); add_projector(&z, q); }
            for (int i = 0; i < ng; ++i)
                for (int k = 0; k < ng; ++k) CHECK(close_to(q[i * ng + k], p[index[i] * nf + index[k]]));
            if (j == 0) {
                /* (m=-3/2,+3/2) and (-1/2,+1/2) have opposite CG signs. */
                CHECK(full[11] == 36 && full[12] == 24);
                CHECK(close_to(p[11 * nf + 12], -0.5));
            }
        }
        aim_atomic_sector_free(&x);
        aim_atomic_sector_free(&y);
        aim_atomic_sector_free(&z);
    }
    for (int i = 0; i < nf * nf; ++i) {
        CHECK(close_to(ls_sum[i], i % 16 == 0 ? 1.0 : 0.0));
        CHECK(close_to(jj_sum[i], ls_sum[i]));
    }
    for (int i = 0; i < ng * ng; ++i) CHECK(close_to(gas_sum[i], i % 9 == 0 ? 1.0 : 0.0));
done:
    aim_atomic_space_destroy(sf);
    aim_atomic_space_destroy(rel);
    aim_atomic_space_destroy(restricted);
    aim_atomic_space_destroy(bad);
}

static void check_partners(void)
{
    const aim_atomic_orbital orb[4] = {
        {0,0,1,1,0,1}, {0,0,1,-1,0,1}, {1,0,1,1,0,1}, {1,0,1,-1,0,-1}
    };
    const uint64_t masks[4] = {1, 2, 4, 8};
    const aim_atomic_term term = {-1, -1, 1, 1};
    aim_atomic_space *s = NULL;
    aim_atomic_sector sec = {0};
    CHECK(aim_atomic_space_create(4, orb, 4, masks, &s) == AIM_OK);
    CHECK(aim_atomic_sector_build(s, &term, &sec) == AIM_OK && sec.n_member == 2 && sec.n_copy == 2);
    if (failed) goto done;
    double h[16] = {0}, hi[16] = {0}, defect;
    h[2] = h[8] = 0.5;
    h[7] = h[13] = -0.5;
    CHECK(aim_atomic_scalar_check(s, h, hi, 1e-13, &defect) == AIM_OK && defect == 0.0);
    /* Complex scalar algebra in a radial-copy space, with no assumption
     * about the separate time-reversal certificate. */
    hi[2] = hi[13] = 0.5;
    hi[8] = hi[7] = -0.5;
    aim_atomic_resolution res = {0};
    CHECK(aim_atomic_resolution_build(s, h, hi, 1e-11, 1e-11, &res) == AIM_OK);
    CHECK(res.n_block == 1 && res.block[0].sector.n_copy == 2 &&
          close_to(res.block[0].energy[0], -sqrt(0.5)) && close_to(res.block[0].energy[1], sqrt(0.5)));
    aim_atomic_resolution_free(&res);
    memset(hi, 0, sizeof(hi));
    h[7] = h[13] = 0.5;
    CHECK(aim_atomic_scalar_check(s, h, hi, 1e-13, &defect) == AIM_ERR_UNSUPPORTED && close_to(defect, 1.0));
    CHECK(aim_atomic_resolution_build(s, h, hi, 1e-11, 1e-11, &res) == AIM_ERR_UNSUPPORTED && !res.block);
    memset(h, 0, sizeof(h));
    h[0] = 1e-4;
    CHECK(aim_atomic_scalar_check(s, h, hi, 1e-13, &defect) == AIM_ERR_UNSUPPORTED && close_to(defect, 1e-4));
    /* Two accidentally degenerate radial copies. Common copy vector
     * (1,i)/sqrt(2), with an extra phase i on the lower member. */
    const double a = 1.0 / sqrt(2.0);
    double cr[8] = {0,a, 0,0, 0,0, a,0}, ci[8] = {0,0, a,0, 0,a, 0,0};
    double e[2] = {0,0}, w[2] = {0.5,0.5}, pr[16], pi[16];
    CHECK(aim_atomic_multiplet_projector(&sec, 2, cr, ci, e, w, 1e-10, 1e-10, pr, pi) == AIM_OK);
    if (!failed) {
        CHECK(close_to(pr[0], 0.5) && close_to(pr[15], 0.5));
        CHECK(close_to(pi[2], -0.5) && close_to(pi[7], 0.5));
        CHECK(aim_atomic_scalar_check(s, pr, pi, 1e-12, &defect) == AIM_OK);
    }
    CHECK(aim_atomic_multiplet_projector(&sec, 1, cr, ci, e, w, 1e-10, 1e-10, NULL, NULL) == AIM_ERR_UNSUPPORTED);
    cr[6] = -a;
    CHECK(aim_atomic_multiplet_projector(&sec, 2, cr, ci, e, w, 1e-10, 1e-10, NULL, NULL) == AIM_ERR_UNSUPPORTED);
    cr[6] = a;
    e[0] = 0.002;
    CHECK(aim_atomic_multiplet_projector(&sec, 2, cr, ci, e, w, 1e-10, 1e-10, NULL, NULL) == AIM_ERR_UNSUPPORTED);
    e[0] = 0.0;
    w[0] = 0.6;
    w[1] = 0.4;
    CHECK(aim_atomic_multiplet_projector(&sec, 2, cr, ci, e, w, 1e-10, 1e-10, NULL, NULL) == AIM_ERR_UNSUPPORTED);
done:
    aim_atomic_sector_free(&sec);
    aim_atomic_space_destroy(s);
}

static void check_parity(void)
{
    const aim_atomic_orbital orb[4] = {
        {0,0,1,1,0,1}, {0,0,1,-1,0,1}, {0,1,1,1,0,1}, {0,1,1,-1,0,1}
    };
    const uint64_t masks[4] = {1,2,4,8};
    aim_atomic_space *s = NULL;
    CHECK(aim_atomic_space_create(4, orb, 4, masks, &s) == AIM_OK);
    double h[16] = {0}, hi[16] = {0}, defect = NAN;
    /* A scalar under proper rotations that mixes s and p parity. */
    h[2] = h[8] = h[7] = h[13] = 1.0;
    CHECK(aim_atomic_scalar_check(s, h, hi, 1e-13, &defect) == AIM_ERR_UNSUPPORTED && close_to(defect, 2.0));
    aim_atomic_space_destroy(s);
}

/* The five real d harmonics split under Oh into diagonal traceless
 * quadratics and the off-diagonal xy,yz,zx. Signed permutations preserve
 * each subspace. The projector onto the first is cubic but not spherical. */
static void check_cubic_splitting(void)
{
    const double xyz[3] = {0}, charge = 1.0;
    aim_sym_group group = {0};
    CHECK(aim_sym_detect_atoms(&charge, NULL, NULL, NULL, 1, xyz, 1e-7, 1e-7, &group) == AIM_OK);
    CHECK(group.n_ops == 48);
    for (int k = 0; k < group.n_ops; ++k) {
        const double *r = group.ops[k].R;
        for (int row = 0; row < 3; ++row)
            CHECK(close_to(fabs(r[3 * row]) + fabs(r[3 * row + 1]) + fabs(r[3 * row + 2]), 1.0));
    }
    aim_sym_group_free(&group);
    aim_atomic_orbital orb[10];
    uint64_t masks[10];
    double h[100] = {0}, zero[100] = {0}, defect = NAN;
    for (int i = 0; i < 10; ++i) {
        orb[i] = (aim_atomic_orbital){0, 2, -1, 2 * (i % 5 - 2), i < 5 ? 1 : -1, 1};
        masks[i] = UINT64_C(1) << i;
    }
    for (int a = 0; a < 10; a += 5) {
        h[11 * (a + 2)] = 1.0;
        h[11 * a] = h[11 * (a + 4)] = 0.5;
        h[11 * a + 4] = h[11 * a + 40] = 0.5;
    }
    aim_atomic_space *s = NULL;
    CHECK(aim_atomic_space_create(10, orb, 10, masks, &s) == AIM_OK);
    CHECK(aim_atomic_scalar_check(s, h, zero, 1e-12, &defect) == AIM_ERR_UNSUPPORTED && defect >= 2.0);
    aim_atomic_space_destroy(s);
}

static void check_tensor(void)
{
    double f;
    const aim_atomic_term s = {-1,-1,0,1}, p = {-1,-1,2,-1}, j3 = {-1,-1,6,1};
    for (int q = -1; q <= 1; ++q)
        CHECK(aim_atomic_tensor_factor(&s, 0, &p, 1 + q, 1, q, -1, &f) == AIM_OK && close_to(f, 1.0 / sqrt(3.0)));
    CHECK(aim_atomic_tensor_factor(&s, 0, &s, 0, 1, 0, 1, &f) == AIM_OK && f == 0.0);
    CHECK(aim_atomic_tensor_factor(&s, 0, &p, 1, 1, 0, 1, &f) == AIM_OK && f == 0.0);
    CHECK(aim_atomic_tensor_factor(&j3, 5, &j3, 5, 2, 0, 1, &f) == AIM_OK && f == 0.0);
    const aim_atomic_term ls = {0,1,-1,1}, lp = {1,1,-1,-1}, quartet = {1,3,-1,-1};
    CHECK(aim_atomic_tensor_factor(&ls, 0, &lp, 2, 1, 0, -1, &f) == AIM_OK && close_to(f, 1.0 / sqrt(3.0)));
    CHECK(aim_atomic_tensor_factor(&ls, 0, &lp, 3, 1, 0, -1, &f) == AIM_OK && f == 0.0);
    CHECK(aim_atomic_tensor_factor(&ls, 0, &quartet, 2, 1, 0, -1, &f) == AIM_OK && f == 0.0);
    for (int a = 0; a <= 9; ++a) {
        const aim_atomic_term initial = {-1,-1,a,1};
        for (int b = 0; b <= 9; ++b) {
            const aim_atomic_term target = {-1,-1,b,1};
            for (int k = 0; k <= 2; ++k) {
                double sum = 0.0;
                for (int i = 0; i <= a; ++i)
                    for (int j = 0; j <= b; ++j)
                        for (int q = -k; q <= k; ++q) {
                            CHECK(aim_atomic_tensor_factor(&initial, i, &target, j, k, q, 1, &f) == AIM_OK);
                            sum += f * f;
                            if (a == b && k == 1 && q == 0 && i == j && a > 0) {
                                const double l = 0.5 * a;
                                CHECK(close_to(f, (i - l) / sqrt(l * (l + 1.0) * (a + 1))));
                            }
                        }
                const int allowed = (a + b) % 2 == 0 && abs(a - b) <= 2 * k && a + b >= 2 * k;
                CHECK(close_to(sum, allowed ? 1.0 : 0.0));
            }
        }
    }
}

int main(void)
{
    check_shells();
    check_p2();
    check_partners();
    check_parity();
    check_cubic_splitting();
    check_tensor();
    if (failed) return 1;
    puts("Atomic angular algebra, finite p^2 FCI and rotation-closed GAS projections passed");
    return 0;
}
