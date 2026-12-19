/*
 * Copyright (C) 2026 Eric C. Brown
 */

/* aim_hermitian_eig and aim_quat_eig on matrices with repeated eigenvalues: the status, ascending eigenvalues, the
 * trace, the orthonormality of the eigenvectors and the reconstruction of the matrix from them, each to 1e-12 of the
 * largest entry.
 *
 * The first three matrices are overlap matrices S(k) of the BCC lithium crystal model at single k points (a = 5.7751
 * bohr, nk 7; a = 5.7283121 bohr, automatic grid; a = 5.74 bohr, nk 7). Before 1.7.1 both solvers took, scanning the
 * eigenvectors of a real symmetric embedding, every column whose residual after projecting out the earlier picks
 * exceeded 1e-7. On these matrices a column that the picks already spanned, kept above 1e-7 only by rounding errors,
 * was taken as a further eigenvector, and the largest eigenvalue was lost with AIM_OK, by aim_hermitian_eig and by
 * aim_quat_eig given the same matrices with zero j and k parts. In x86-64 builds of 1.6.0 and 1.7.0 that happened
 * to the first two with gcc and clang at their default flags, and to the third with -march=x86-64-v3
 * -ffp-contract=fast. Since 1.7.1 a column is taken only if its residual is at least 1/sqrt(n + 1) (2n x 2n
 * embedding) or sqrt(2/(3n + 1)) (4n x 4n), which by a count of the residuals still yields n eigenvectors (see
 * src/aim_linalg.c). Matrices built from random unitaries, with repeated and nearly repeated eigenvalues, are checked
 * in both solvers as well; the selection of 1.7.0 decomposed them only to about 1e-9. */
#include "aim.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define NMAX 8
static int failures = 0;
static int verbose = 1;
static double worst[3]; /* trace error, |U^H U - I|, reconstruction, over the quiet checks */
#define CHECK(c, ...)                                                                                                  \
    do {                                                                                                               \
        if (!(c)) {                                                                                                    \
            ++failures;                                                                                                \
            printf("FAIL: ");                                                                                          \
            printf(__VA_ARGS__);                                                                                       \
            printf("\n");                                                                                              \
        }                                                                                                              \
    } while (0)

/* the Hermitian part, as the solver forms it */
static void hermitian_part(int32_t n, const double *re, const double *im, double *hr, double *hi)
{
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            hr[i * n + j] = 0.5 * (re[i * n + j] + re[j * n + i]);
            hi[i * n + j] = 0.5 * (im[i * n + j] - im[j * n + i]);
        }
    }
}

static void check_hermitian(const char *name, int32_t n, const double *re, const double *im)
{
    double e[NMAX], ur[NMAX * NMAX], ui[NMAX * NMAX], hr[NMAX * NMAX], hi[NMAX * NMAX];
    hermitian_part(n, re, im, hr, hi);
    int32_t rc = aim_hermitian_eig(n, re, im, e, ur, ui);
    CHECK(rc == AIM_OK, "%s: status %d", name, (int)rc);
    if (rc != AIM_OK) return;
    double s = 0.0, tr = 0.0, se = 0.0, orth = 0.0, rec = 0.0;
    for (int32_t i = 0; i < n * n; ++i) s = fmax(s, fmax(fabs(hr[i]), fabs(hi[i])));
    for (int32_t i = 0; i < n; ++i) {
        tr += hr[i * n + i];
        se += e[i];
        if (i + 1 < n) CHECK(e[i] <= e[i + 1], "%s: eigenvalues %d and %d not ascending", name, (int)i, (int)i + 1);
    }
    for (int32_t k = 0; k < n; ++k) { /* U^H U = I */
        for (int32_t l = 0; l < n; ++l) {
            double gr = (k == l) ? -1.0 : 0.0, gi = 0.0;
            for (int32_t r = 0; r < n; ++r) {
                gr += ur[r * n + k] * ur[r * n + l] + ui[r * n + k] * ui[r * n + l];
                gi += ur[r * n + k] * ui[r * n + l] - ui[r * n + k] * ur[r * n + l];
            }
            orth = fmax(orth, hypot(gr, gi));
        }
    }
    for (int32_t i = 0; i < n; ++i) { /* H = U diag(e) U^H */
        for (int32_t j = 0; j < n; ++j) {
            double rr = hr[i * n + j], ri = hi[i * n + j];
            for (int32_t k = 0; k < n; ++k) {
                rr -= e[k] * (ur[i * n + k] * ur[j * n + k] + ui[i * n + k] * ui[j * n + k]);
                ri -= e[k] * (ui[i * n + k] * ur[j * n + k] - ur[i * n + k] * ui[j * n + k]);
            }
            rec = fmax(rec, hypot(rr, ri));
        }
    }
    if (verbose) {
        printf("hermitian %s: eigenvalues", name);
        for (int32_t i = 0; i < n; ++i) printf(" %.9g", e[i]);
        printf("; trace error %.1e, |U^H U - I| %.1e, reconstruction %.1e\n", fabs(tr - se) / s, orth, rec / s);
    }
    worst[0] = fmax(worst[0], fabs(tr - se) / s);
    worst[1] = fmax(worst[1], orth);
    worst[2] = fmax(worst[2], rec / s);
    CHECK(fabs(tr - se) <= 1e-12 * s, "%s: trace %.15g, sum of the eigenvalues %.15g", name, tr, se);
    CHECK(orth <= 1e-12, "%s: eigenvectors not orthonormal (%.2e)", name, orth);
    CHECK(rec <= 1e-12 * s, "%s: reconstruction error %.2e", name, rec / s);
}

/* quaternions (w, x, y, z) = w + x i + y j + z k */
typedef struct { double c[4]; } quat;
static quat qmul(quat a, quat b)
{
    quat r = {{a.c[0] * b.c[0] - a.c[1] * b.c[1] - a.c[2] * b.c[2] - a.c[3] * b.c[3],
               a.c[0] * b.c[1] + a.c[1] * b.c[0] + a.c[2] * b.c[3] - a.c[3] * b.c[2],
               a.c[0] * b.c[2] - a.c[1] * b.c[3] + a.c[2] * b.c[0] + a.c[3] * b.c[1],
               a.c[0] * b.c[3] + a.c[1] * b.c[2] - a.c[2] * b.c[1] + a.c[3] * b.c[0]}};
    return r;
}
static quat qconj(quat a)
{
    quat r = {{a.c[0], -a.c[1], -a.c[2], -a.c[3]}};
    return r;
}

/* q: the blocks Q0 (symmetric), Q1, Q2, Q3 (antisymmetric) of Q = Q0 + i Q1 + j Q2 + k Q3 */
static void check_quat(const char *name, int32_t n, const double *q)
{
    double e[NMAX], v[4 * NMAX * NMAX];
    size_t nn = (size_t)n * (size_t)n;
    int32_t rc = aim_quat_eig(n, q, e, v);
    CHECK(rc == AIM_OK, "%s: status %d", name, (int)rc);
    if (rc != AIM_OK) return;
    double s = 0.0, tr = 0.0, se = 0.0, orth = 0.0, rec = 0.0;
    for (size_t i = 0; i < 4 * nn; ++i) s = fmax(s, fabs(q[i]));
    for (int32_t i = 0; i < n; ++i) {
        tr += q[i * n + i];
        se += e[i];
        if (i + 1 < n) CHECK(e[i] <= e[i + 1], "%s: eigenvalues %d and %d not ascending", name, (int)i, (int)i + 1);
    }
    for (int32_t k = 0; k < n; ++k) { /* sum_r conj(u_k[r]) u_l[r] = delta_kl */
        for (int32_t l = 0; l < n; ++l) {
            quat g = {{(k == l) ? -1.0 : 0.0, 0.0, 0.0, 0.0}};
            for (int32_t r = 0; r < n; ++r) {
                quat uk, ul;
                for (int c = 0; c < 4; ++c) {
                    uk.c[c] = v[c * nn + (size_t)r * n + k];
                    ul.c[c] = v[c * nn + (size_t)r * n + l];
                }
                quat p = qmul(qconj(uk), ul);
                for (int c = 0; c < 4; ++c) g.c[c] += p.c[c];
            }
            orth = fmax(orth, sqrt(g.c[0] * g.c[0] + g.c[1] * g.c[1] + g.c[2] * g.c[2] + g.c[3] * g.c[3]));
        }
    }
    for (int32_t i = 0; i < n; ++i) { /* Q_ij = sum_k e_k u_k[i] conj(u_k[j]) */
        for (int32_t j = 0; j < n; ++j) {
            quat d = {{0.5 * (q[i * n + j] + q[j * n + i]), 0.5 * (q[nn + i * n + j] - q[nn + j * n + i]),
                       0.5 * (q[2 * nn + i * n + j] - q[2 * nn + j * n + i]),
                       0.5 * (q[3 * nn + i * n + j] - q[3 * nn + j * n + i])}};
            for (int32_t k = 0; k < n; ++k) {
                quat ui, uj;
                for (int c = 0; c < 4; ++c) {
                    ui.c[c] = v[c * nn + (size_t)i * n + k];
                    uj.c[c] = v[c * nn + (size_t)j * n + k];
                }
                quat p = qmul(ui, qconj(uj));
                for (int c = 0; c < 4; ++c) d.c[c] -= e[k] * p.c[c];
            }
            rec = fmax(rec, sqrt(d.c[0] * d.c[0] + d.c[1] * d.c[1] + d.c[2] * d.c[2] + d.c[3] * d.c[3]));
        }
    }
    if (verbose) {
        printf("quaternion %s: eigenvalues", name);
        for (int32_t i = 0; i < n; ++i) printf(" %.9g", e[i]);
        printf("; trace error %.1e, |U^H U - I| %.1e, reconstruction %.1e\n", fabs(tr - se) / s, orth, rec / s);
    }
    worst[0] = fmax(worst[0], fabs(tr - se) / s);
    worst[1] = fmax(worst[1], orth);
    worst[2] = fmax(worst[2], rec / s);
    CHECK(fabs(tr - se) <= 1e-12 * s, "%s: trace %.15g, sum of the eigenvalues %.15g", name, tr, se);
    CHECK(orth <= 1e-12, "%s: eigenvectors not orthonormal (%.2e)", name, orth);
    CHECK(rec <= 1e-12 * s, "%s: reconstruction error %.2e", name, rec / s);
}

/* deterministic pseudo-random numbers in [-0.5, 0.5) */
static uint64_t rng_state = 88172645463325252ull;
static double uni(void)
{
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return (double)(rng_state >> 11) / 9007199254740992.0 - 0.5;
}

/* H = U diag(ev) U^H with a random unitary U (Gram-Schmidt on random columns) */
static void random_hermitian(int32_t n, const double *ev, double *re, double *im)
{
    double ur[NMAX * NMAX], ui[NMAX * NMAX];
    for (int32_t i = 0; i < n * n; ++i) { ur[i] = uni(); ui[i] = uni(); }
    for (int32_t c = 0; c < n; ++c) {
        for (int pass = 0; pass < 2; ++pass) {
            for (int32_t p = 0; p < c; ++p) { /* column c -= u_p (u_p^H column c) */
                double dr = 0.0, di = 0.0;
                for (int32_t r = 0; r < n; ++r) {
                    dr += ur[r * n + p] * ur[r * n + c] + ui[r * n + p] * ui[r * n + c];
                    di += ur[r * n + p] * ui[r * n + c] - ui[r * n + p] * ur[r * n + c];
                }
                for (int32_t r = 0; r < n; ++r) {
                    double ar = ur[r * n + p], ai = ui[r * n + p];
                    ur[r * n + c] -= dr * ar - di * ai;
                    ui[r * n + c] -= dr * ai + di * ar;
                }
            }
        }
        double m = 0.0;
        for (int32_t r = 0; r < n; ++r) m += ur[r * n + c] * ur[r * n + c] + ui[r * n + c] * ui[r * n + c];
        m = sqrt(m);
        for (int32_t r = 0; r < n; ++r) { ur[r * n + c] /= m; ui[r * n + c] /= m; }
    }
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double xr = 0.0, xi = 0.0;
            for (int32_t k = 0; k < n; ++k) {
                xr += ev[k] * (ur[i * n + k] * ur[j * n + k] + ui[i * n + k] * ui[j * n + k]);
                xi += ev[k] * (ui[i * n + k] * ur[j * n + k] - ur[i * n + k] * ui[j * n + k]);
            }
            re[i * n + j] = xr;
            im[i * n + j] = xi;
        }
    }
    double hr[NMAX * NMAX], hi[NMAX * NMAX];
    hermitian_part(n, re, im, hr, hi); /* exactly Hermitian */
    memcpy(re, hr, (size_t)(n * n) * sizeof(double));
    memcpy(im, hi, (size_t)(n * n) * sizeof(double));
}

/* Q = U diag(ev) U^H with a random quaternion unitary U, as blocks */
static void random_quat(int32_t n, const double *ev, double *q)
{
    quat u[NMAX * NMAX];
    size_t nn = (size_t)n * (size_t)n;
    for (int32_t i = 0; i < n * n; ++i) {
        for (int c = 0; c < 4; ++c) u[i].c[c] = uni();
    }
    for (int32_t c = 0; c < n; ++c) {
        for (int pass = 0; pass < 2; ++pass) {
            for (int32_t p = 0; p < c; ++p) { /* column c -= u_p (u_p^H column c) */
                quat d = {{0.0, 0.0, 0.0, 0.0}};
                for (int32_t r = 0; r < n; ++r) {
                    quat t = qmul(qconj(u[r * n + p]), u[r * n + c]);
                    for (int k = 0; k < 4; ++k) d.c[k] += t.c[k];
                }
                for (int32_t r = 0; r < n; ++r) {
                    quat t = qmul(u[r * n + p], d);
                    for (int k = 0; k < 4; ++k) u[r * n + c].c[k] -= t.c[k];
                }
            }
        }
        double m = 0.0;
        for (int32_t r = 0; r < n; ++r) {
            for (int k = 0; k < 4; ++k) m += u[r * n + c].c[k] * u[r * n + c].c[k];
        }
        m = sqrt(m);
        for (int32_t r = 0; r < n; ++r) {
            for (int k = 0; k < 4; ++k) u[r * n + c].c[k] /= m;
        }
    }
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            quat x = {{0.0, 0.0, 0.0, 0.0}};
            for (int32_t k = 0; k < n; ++k) {
                quat t = qmul(u[i * n + k], qconj(u[j * n + k]));
                for (int c = 0; c < 4; ++c) x.c[c] += ev[k] * t.c[c];
            }
            for (int c = 0; c < 4; ++c) q[c * nn + (size_t)i * n + j] = x.c[c];
        }
    }
    for (int32_t i = 0; i < n; ++i) { /* exactly Hermitian: Q0 symmetric, Q1..Q3 antisymmetric */
        for (int32_t j = 0; j < i; ++j) {
            double a = 0.5 * (q[(size_t)i * n + j] + q[(size_t)j * n + i]);
            q[(size_t)i * n + j] = a;
            q[(size_t)j * n + i] = a;
            for (int c = 1; c < 4; ++c) {
                double b = 0.5 * (q[c * nn + (size_t)i * n + j] - q[c * nn + (size_t)j * n + i]);
                q[c * nn + (size_t)i * n + j] = b;
                q[c * nn + (size_t)j * n + i] = -b;
            }
        }
        for (int c = 1; c < 4; ++c) q[c * nn + (size_t)i * n + i] = 0.0;
    }
}

#define N_HARVESTED 3
static const double harvested_re[N_HARVESTED][16] = {
    /* a = 5.7751 bohr, nk 7: lost in gcc and clang without FMA */
    {2.1501610282959822, -4.7691371435839992e-18, 1.7225379441655817e-17, 4.7520353964805805e-17,
      4.7691371435839992e-18, 0.12242967975589095, 5.8848581257744858e-17, -1.2978536388454608e-16,
      -1.7225379444899613e-17, 5.8848581264200895e-17, 1.5234954706230792, 4.4816153071153547e-17,
      -4.7520353971280776e-17, -1.2978536220432915e-16, 4.4816153084078244e-17, 0.12242967975589046},
    /* a = 5.7283121 bohr, automatic grid: lost in gcc and clang without FMA */
    {2.7645437551753846, 8.1673113656991756e-17, -5.3236971988737084e-17, 1.2877186692232897e-18,
      -8.1673113656991756e-17, 0.066712912635919469, 4.4901189893573378e-17, 2.3717029454219543e-17,
      5.3236971988737084e-17, 4.4901189893573378e-17, 0.60773991816489736, -3.9167885064416281e-16,
      -1.2877220813433165e-18, 2.3717032969838121e-17, -3.916788498169822e-16, 0.066712912635919511},
    /* a = 5.74 bohr, nk 7: lost in clang with FMA (x86-64-v3) */
    {2.1789045515431682, 6.4499412712470973e-18, 2.2908282506200485e-19, 2.2698852419244782e-17,
      -6.4499412712470973e-18, 0.11644178373924682, -1.5303638714280575e-18, 5.8005925643655659e-17,
      -2.2908282506200485e-19, -1.530363044247445e-18, 1.5562749373378322, 1.4916267912444471e-16,
      -2.269885097167871e-17, 5.8005928125222741e-17, 1.4916267581572226e-16, 0.11644178373924598}
};
static const double harvested_im[N_HARVESTED][16] = {
    /* a = 5.7751 bohr, nk 7: lost in gcc and clang without FMA */
    {4.4655384354384267e-18, -5.5435523088389248e-17, 1.6846178611664631, 6.6487436605332425e-17,
      5.5435523088389248e-17, -5.4489686875061513e-18, -2.1909467111317279e-17, 3.1844022259834262e-18,
      -1.6846178611664631, -2.1909467137166673e-17, -3.7839449290793477e-17, -8.0746395666783338e-17,
      -6.6487436608513112e-17, 3.1844030660382487e-18, -8.0746395640933944e-17, 1.234069671523012e-17},
    /* a = 5.7283121 bohr, automatic grid: lost in gcc and clang without FMA */
    {-1.0528918427069724e-17, 1.6580564188993267e-19, 1.1990025593215128, -6.6238093180829575e-17,
      -1.6580564188993267e-19, -7.1964329472092408e-18, 2.4230858637543978e-17, 2.7995539733370216e-18,
      -1.1990025593215128, 2.4230858637543978e-17, 3.8683295167778357e-18, -7.1274251402754923e-18,
      6.6238094008111162e-17, 2.7995490103543205e-18, -7.1274284489979425e-18, 8.4450458141009772e-18},
    /* a = 5.74 bohr, nk 7: lost in clang with FMA (x86-64-v3) */
    {-4.1725436231201549e-18, 2.2936184155410934e-17, 1.7224580865859844, -3.6746709851287641e-16,
      -2.2936184155410934e-17, -2.4677233536465313e-18, 3.8454343840900062e-17, -4.1005541743491687e-17,
      -1.7224580865859844, 3.8454343840900062e-17, 8.1549846264308142e-17, 8.5054944214707254e-17,
      3.6746710089102067e-16, -4.1005545465905417e-17, 8.5054930153040738e-17, 3.922741265219318e-20}
};

int main(void)
{
    char name[64];
    for (int m = 0; m < N_HARVESTED; ++m) {
        snprintf(name, sizeof(name), "crystal S(k) %d", m + 1);
        check_hermitian(name, 4, harvested_re[m], harvested_im[m]);
        double q[4 * 16];
        memset(q, 0, sizeof(q));
        memcpy(q, harvested_re[m], sizeof(harvested_re[m]));
        memcpy(q + 16, harvested_im[m], sizeof(harvested_im[m]));
        check_quat(name, 4, q);
    }
    verbose = 0;
    worst[0] = worst[1] = worst[2] = 0.0;
    static const double spectra[4][6] = {{0.25, 0.25, 0.25, 1.0, 1.0, 4.0},
                                         {1.0, 1.0, 1.0 + 1e-9, 2.0, 2.0 + 1e-12, 5.0},
                                         {0.5, 0.5, 0.5, 0.5, 0.5, 0.5},
                                         {-3.0, 0.1220, 0.1220, 0.1223, 0.1223, 3.55}};
    for (int s = 0; s < 4; ++s) {
        for (int t = 0; t < 50; ++t) {
            double re[36], im[36], q[4 * 36];
            snprintf(name, sizeof(name), "spectrum %d, unitary %d", s + 1, t + 1);
            random_hermitian(6, spectra[s], re, im);
            check_hermitian(name, 6, re, im);
            random_quat(6, spectra[s], q);
            check_quat(name, 6, q);
        }
    }
    printf("200 random matrices in each solver, worst: trace error %.1e, |U^H U - I| %.1e, reconstruction %.1e\n",
           worst[0], worst[1], worst[2]);
    if (failures) {
        printf("%d failures\n", failures);
        return 1;
    }
    printf("PASS\n");
    return 0;
}
