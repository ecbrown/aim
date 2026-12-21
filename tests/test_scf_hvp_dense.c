/*
 * test_scf_hvp_dense.c -- native RHF/ROHF exponential-chart HVP against an independent AO commutator Hessian
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int failures;

#define CHECK(condition, ...) do { \
    if (!(condition)) { \
        fprintf(stderr, "FAIL line %d: ", __LINE__); \
        fprintf(stderr, __VA_ARGS__); \
        fputc('\n', stderr); \
        ++failures; \
    } \
} while (0)

static size_t ao2_index(int32_t n, int32_t i, int32_t j)
{
    return (size_t)i * (size_t)n + (size_t)j;
}

static size_t eri_index(int32_t n, int32_t i, int32_t j, int32_t k, int32_t l)
{
    return (((size_t)i * (size_t)n + (size_t)j) * (size_t)n + (size_t)k) * (size_t)n + (size_t)l;
}

static double dot_matrix(int32_t n, const double *a, const double *b)
{
    double sum = 0.0;
    for (size_t i = 0; i < (size_t)n * (size_t)n; ++i) sum += a[i] * b[i];
    return sum;
}

static void matmul(int32_t n, const double *a, const double *b, double *c)
{
    for (int32_t i = 0; i < n; ++i) {
        for (int32_t j = 0; j < n; ++j) {
            double sum = 0.0;
            for (int32_t k = 0; k < n; ++k) sum += a[ao2_index(n, i, k)] * b[ao2_index(n, k, j)];
            c[ao2_index(n, i, j)] = sum;
        }
    }
}

static void commutator(int32_t n, const double *a, const double *b, double *out, double *scratch)
{
    matmul(n, a, b, out);
    matmul(n, b, a, scratch);
    for (size_t i = 0; i < (size_t)n * (size_t)n; ++i) out[i] -= scratch[i];
}

static void transform_mo_matrix(int32_t nao, int32_t m, const double *c, const double *mo, double *ao)
{
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t nu = 0; nu < nao; ++nu) {
            double sum = 0.0;
            for (int32_t p = 0; p < m; ++p) {
                const double cp = c[(size_t)mu * (size_t)m + (size_t)p];
                for (int32_t q = 0; q < m; ++q)
                    sum += cp * mo[ao2_index(m, p, q)] * c[(size_t)nu * (size_t)m + (size_t)q];
            }
            ao[ao2_index(nao, mu, nu)] = sum;
        }
    }
}

static void transform_fock_to_mo(int32_t nao, int32_t m, const double *c, const double *ao, double *mo)
{
    for (int32_t p = 0; p < m; ++p) {
        for (int32_t q = 0; q < m; ++q) {
            double sum = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu)
                for (int32_t nu = 0; nu < nao; ++nu)
                    sum += c[(size_t)mu * (size_t)m + (size_t)p] * ao[ao2_index(nao, mu, nu)] *
                           c[(size_t)nu * (size_t)m + (size_t)q];
            mo[ao2_index(m, p, q)] = sum;
        }
    }
}

static void dense_jk(int32_t n, const double *eri, const double *density, double *j, double *k)
{
    for (int32_t mu = 0; mu < n; ++mu) {
        for (int32_t nu = 0; nu < n; ++nu) {
            double coulomb = 0.0, exchange = 0.0;
            for (int32_t la = 0; la < n; ++la) {
                for (int32_t si = 0; si < n; ++si) {
                    const double d = density[ao2_index(n, la, si)];
                    coulomb += eri[eri_index(n, mu, nu, la, si)] * d;
                    exchange += eri[eri_index(n, mu, la, nu, si)] * d;
                }
            }
            j[ao2_index(n, mu, nu)] = coulomb;
            k[ao2_index(n, mu, nu)] = exchange;
        }
    }
}

static void build_spin_densities(
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open, const double *c, double *pa, double *pb)
{
    memset(pa, 0, (size_t)nao * (size_t)nao * sizeof(*pa));
    memset(pb, 0, (size_t)nao * (size_t)nao * sizeof(*pb));
    for (int32_t mu = 0; mu < nao; ++mu) {
        for (int32_t nu = 0; nu < nao; ++nu) {
            for (int32_t p = 0; p < n_closed + n_open; ++p)
                pa[ao2_index(nao, mu, nu)] += c[(size_t)mu * (size_t)m + (size_t)p] *
                                                c[(size_t)nu * (size_t)m + (size_t)p];
            for (int32_t p = 0; p < n_closed; ++p)
                pb[ao2_index(nao, mu, nu)] += c[(size_t)mu * (size_t)m + (size_t)p] *
                                                c[(size_t)nu * (size_t)m + (size_t)p];
        }
    }
}

static int build_fock_mo(
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *c, const double *h, const double *eri, double *fa_mo, double *fb_mo)
{
    const size_t nn = (size_t)nao * (size_t)nao;
    double *work = (double *)calloc(8u * nn, sizeof(double));
    double *fa = work ? work + 6u * nn : NULL;
    double *fb = work ? work + 7u * nn : NULL;
    if (!work) return 0;
    double *pa = work, *pb = work + nn, *ja = work + 2u * nn, *ka = work + 3u * nn;
    double *jb = work + 4u * nn, *kb = work + 5u * nn;
    build_spin_densities(nao, m, n_closed, n_open, c, pa, pb);
    dense_jk(nao, eri, pa, ja, ka);
    dense_jk(nao, eri, pb, jb, kb);
    for (size_t u = 0; u < nn; ++u) {
        fa[u] = h[u] + ja[u] + jb[u] - ka[u];
        fb[u] = h[u] + ja[u] + jb[u] - kb[u];
    }
    transform_fock_to_mo(nao, m, c, fa, fa_mo);
    transform_fock_to_mo(nao, m, c, fb, fb_mo);
    free(work);
    return 1;
}

static int build_fock_ao(
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *c, const double *h, const double *eri, double *fa, double *fb)
{
    const size_t nn = (size_t)nao * (size_t)nao;
    double *work = (double *)calloc(6u * nn, sizeof(double));
    if (!work) return 0;
    double *pa = work, *pb = pa + nn, *ja = pb + nn, *ka = ja + nn;
    double *jb = ka + nn, *kb = jb + nn;
    build_spin_densities(nao, m, n_closed, n_open, c, pa, pb);
    dense_jk(nao, eri, pa, ja, ka);
    dense_jk(nao, eri, pb, jb, kb);
    for (size_t ij = 0; ij < nn; ++ij) {
        fa[ij] = h[ij] + ja[ij] + jb[ij] - ka[ij];
        fb[ij] = h[ij] + ja[ij] + jb[ij] - kb[ij];
    }
    free(work);
    return 1;
}

static void make_cayley_density_delta_mo(
    int32_t m, int32_t n_closed, int32_t n_open, const double *delta_rotation,
    double *delta_pa, double *delta_pb)
{
    const int32_t n_alpha = n_closed + n_open;
    for (int32_t i = 0; i < m; ++i) {
        for (int32_t j = 0; j < m; ++j) {
            double a = (j < n_alpha) ? delta_rotation[ao2_index(m, i, j)] : 0.0;
            if (i < n_alpha) a += delta_rotation[ao2_index(m, j, i)];
            for (int32_t k = 0; k < n_alpha; ++k)
                a += delta_rotation[ao2_index(m, i, k)] * delta_rotation[ao2_index(m, j, k)];
            delta_pa[ao2_index(m, i, j)] = a;
            double b = (j < n_closed) ? delta_rotation[ao2_index(m, i, j)] : 0.0;
            if (i < n_closed) b += delta_rotation[ao2_index(m, j, i)];
            for (int32_t k = 0; k < n_closed; ++k)
                b += delta_rotation[ao2_index(m, i, k)] * delta_rotation[ao2_index(m, j, k)];
            delta_pb[ao2_index(m, i, j)] = b;
        }
    }
}

static long double dense_ao_delta_reference(
    int32_t nao, int32_t n_open, const double *delta_pa, const double *delta_pb,
    const double *fa_base, const double *fb_base, const double *eri)
{
    const size_t nn = (size_t)nao * (size_t)nao;
    double *work = (double *)calloc((n_open > 0 ? 4u : 2u) * nn, sizeof(double));
    if (!work) return NAN;
    double *ja = work, *ka = ja + nn;
    double *jb = (n_open > 0) ? ka + nn : NULL;
    double *kb = (n_open > 0) ? jb + nn : NULL;
    dense_jk(nao, eri, delta_pa, ja, ka);
    if (n_open > 0) dense_jk(nao, eri, delta_pb, jb, kb);
    long double change = 0.0L;
    for (int32_t i = 0; i < nao; ++i) {
        for (int32_t j = 0; j < nao; ++j) {
            const size_t ij = ao2_index(nao, i, j), ji = ao2_index(nao, j, i);
            if (n_open == 0) {
                const double delta_f = 2.0 * ja[ji] - ka[ji];
                change += 2.0L * (long double)delta_pa[ij] * (long double)fa_base[ji] +
                          (long double)delta_pa[ij] * (long double)delta_f;
            } else {
                const double delta_fa = ja[ji] + jb[ji] - ka[ji];
                const double delta_fb = ja[ji] + jb[ji] - kb[ji];
                change += (long double)delta_pa[ij] * (long double)fa_base[ji] +
                          (long double)delta_pb[ij] * (long double)fb_base[ji] +
                          0.5L * (long double)delta_pa[ij] * (long double)delta_fa +
                          0.5L * (long double)delta_pb[ij] * (long double)delta_fb;
            }
        }
    }
    free(work);
    return change;
}

static void transpose_square(int32_t n, const double *a, double *at)
{
    for (int32_t i = 0; i < n; ++i)
        for (int32_t j = 0; j < n; ++j)
            at[ao2_index(n, i, j)] = a[ao2_index(n, j, i)];
}

static void cayley_delta_rotation(int32_t m, int32_t p, int32_t q, double angle,
                                  double *delta, double *rotation)
{
    memset(delta, 0, (size_t)m * (size_t)m * sizeof(*delta));
    memset(rotation, 0, (size_t)m * (size_t)m * sizeof(*rotation));
    for (int32_t i = 0; i < m; ++i) rotation[ao2_index(m, i, i)] = 1.0;
    const double denom = 1.0 + 0.25 * angle * angle;
    delta[ao2_index(m, p, p)] = -0.5 * angle * angle / denom;
    delta[ao2_index(m, q, q)] = -0.5 * angle * angle / denom;
    delta[ao2_index(m, p, q)] = angle / denom;
    delta[ao2_index(m, q, p)] = -angle / denom;
    for (int32_t i = 0; i < m; ++i)
        for (int32_t j = 0; j < m; ++j)
            rotation[ao2_index(m, i, j)] += delta[ao2_index(m, i, j)];
}

static double dense_hf_energy(
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *c, const double *h, const double *eri, double *abs_terms_out)
{
    const size_t nn = (size_t)nao * (size_t)nao;
    double *work = (double *)calloc(8u * nn, sizeof(double));
    if (!work) return NAN;
    double *pa = work, *pb = pa + nn, *ja = pb + nn, *ka = ja + nn;
    double *jb = ka + nn, *kb = jb + nn, *fa = kb + nn, *fb = fa + nn;
    build_spin_densities(nao, m, n_closed, n_open, c, pa, pb);
    dense_jk(nao, eri, pa, ja, ka);
    dense_jk(nao, eri, pb, jb, kb);
    for (size_t u = 0; u < nn; ++u) {
        fa[u] = h[u] + ja[u] + jb[u] - ka[u];
        fb[u] = h[u] + ja[u] + jb[u] - kb[u];
    }
    const double d_h_a = dot_matrix(nao, pa, h);
    const double d_f_a = dot_matrix(nao, pa, fa);
    const double d_h_b = dot_matrix(nao, pb, h);
    const double d_f_b = dot_matrix(nao, pb, fb);
    const double energy = 0.5 * (d_h_a + d_f_a + d_h_b + d_f_b);
    if (abs_terms_out) {
        long double sum = 0.0L;
        for (size_t ij = 0; ij < nn; ++ij)
            sum += 0.5L * (fabsl((long double)pa[ij] * (long double)h[ij]) +
                           fabsl((long double)pa[ij] * (long double)fa[ij]) +
                           fabsl((long double)pb[ij] * (long double)h[ij]) +
                           fabsl((long double)pb[ij] * (long double)fb[ij]));
        const long double neps = (12.0L * (long double)nn + 8.0L) * (long double)LDBL_EPSILON;
        if (!(neps < 0.25L) || !isfinite(sum) || sum > (long double)DBL_MAX) {
            *abs_terms_out = INFINITY;
        } else {
            const long double upper = sum / (1.0L - 2.0L * neps);
            if (upper > (long double)DBL_MAX) {
                *abs_terms_out = INFINITY;
            } else {
                double rounded = (double)upper;
                if ((long double)rounded < upper) rounded = nextafter(rounded, INFINITY);
                *abs_terms_out = rounded;
            }
        }
    }
    free(work);
    return energy;
}

static double dense_energy_roundoff_bound(size_t nn, double abs_terms, double energy)
{
    const double operations = 2.0 * (double)nn + 4.0;
    const double neps = operations * DBL_EPSILON;
    const double gamma = neps < 0.5 ? neps / (1.0 - neps) : INFINITY;
    const double bound = gamma * abs_terms + 4.0 * DBL_EPSILON * (abs_terms + fabs(energy));
    return isfinite(bound) ? nextafter(bound, INFINITY) : INFINITY;
}

static long double stable_delta_reference(
    int32_t m, int32_t n_closed, int32_t n_open, const double *delta_rotation,
    const double *fa_base, const double *fb_base,
    const double *fa_trial, const double *fb_trial)
{
    const size_t mm = (size_t)m * (size_t)m;
    long double *work = (long double *)calloc((n_open > 0 ? 2u : 1u) * mm, sizeof(*work));
    if (!work) return NAN;
    long double *dpa = work, *dpb = (n_open > 0) ? work + mm : NULL;
    const int32_t na = n_closed + n_open;
    for (int32_t i = 0; i < m; ++i) {
        for (int32_t j = 0; j < m; ++j) {
            long double a = (j < na) ? (long double)delta_rotation[ao2_index(m, i, j)] : 0.0L;
            if (i < na) a += (long double)delta_rotation[ao2_index(m, j, i)];
            for (int32_t k = 0; k < na; ++k)
                a += (long double)delta_rotation[ao2_index(m, i, k)] *
                     (long double)delta_rotation[ao2_index(m, j, k)];
            dpa[ao2_index(m, i, j)] = a;
            if (n_open > 0) {
                long double b = (j < n_closed) ? (long double)delta_rotation[ao2_index(m, i, j)] : 0.0L;
                if (i < n_closed) b += (long double)delta_rotation[ao2_index(m, j, i)];
                for (int32_t k = 0; k < n_closed; ++k)
                    b += (long double)delta_rotation[ao2_index(m, i, k)] *
                         (long double)delta_rotation[ao2_index(m, j, k)];
                dpb[ao2_index(m, i, j)] = b;
            }
        }
    }
    long double la = 0.0L, qa = 0.0L, lb = 0.0L, qb = 0.0L;
    for (int32_t i = 0; i < m; ++i) {
        for (int32_t j = 0; j < m; ++j) {
            const size_t ij = ao2_index(m, i, j), ji = ao2_index(m, j, i);
            la += dpa[ij] * (long double)fa_base[ji];
            qa += dpa[ij] * ((long double)fa_trial[ji] - (long double)fa_base[ji]);
            if (n_open > 0) {
                lb += dpb[ij] * (long double)fb_base[ji];
                qb += dpb[ij] * ((long double)fb_trial[ji] - (long double)fb_base[ji]);
            }
        }
    }
    free(work);
    return (n_open == 0) ? (2.0L * la + qa) : (la + lb + 0.5L * (qa + qb));
}

static int check_stable_delta_case(
    aim_ctx *ctx, const aim_ints *ints, const char *label,
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *c, const double *h, const double *eri, int32_t p, int32_t q, double angle)
{
    const size_t mm = (size_t)m * (size_t)m;
    const size_t nm = (size_t)nao * (size_t)m;
    const size_t nn = (size_t)nao * (size_t)nao;
    double *storage = (double *)calloc(10u * mm + nm, sizeof(double));
    if (!storage) {
        CHECK(0, "%s allocates stable HF delta fixture", label);
        return 0;
    }
    double *delta = storage, *rotation = delta + mm, *rt = rotation + mm;
    double *c_trial = rt + mm;
    double *fa_base = c_trial + nm, *fb_base = fa_base + mm;
    double *fa_trial_rot = fb_base + mm, *fb_trial_rot = fa_trial_rot + mm;
    double *fa_trial_base = fb_trial_rot + mm, *fb_trial_base = fa_trial_base + mm;
    double *tmp = fb_trial_base + mm;
    cayley_delta_rotation(m, p, q, angle, delta, rotation);
    for (int32_t mu = 0; mu < nao; ++mu)
        for (int32_t j = 0; j < m; ++j) {
            double value = 0.0;
            for (int32_t k = 0; k < m; ++k)
                value += c[(size_t)mu * (size_t)m + (size_t)k] * rotation[ao2_index(m, k, j)];
            c_trial[(size_t)mu * (size_t)m + (size_t)j] = value;
        }
    int ok = build_fock_mo(nao, m, n_closed, n_open, c, h, eri, fa_base, fb_base) &&
             build_fock_mo(nao, m, n_closed, n_open, c_trial, h, eri, fa_trial_rot, fb_trial_rot);
    if (!ok) {
        CHECK(0, "%s builds exact base and trial Focks", label);
        free(storage);
        return 0;
    }
    transpose_square(m, rotation, rt);
    matmul(m, rotation, fa_trial_rot, tmp);
    matmul(m, tmp, rt, fa_trial_base);
    matmul(m, rotation, fb_trial_rot, tmp);
    matmul(m, tmp, rt, fb_trial_base);
    double stable_change = NAN;
    const int32_t delta_rc = aim_scf_hf_energy_change(
        m, n_closed, n_open, delta, fa_base, fb_base, fa_trial_base, fb_trial_base, &stable_change);
    const long double independent = stable_delta_reference(
        m, n_closed, n_open, delta, fa_base, fb_base, fa_trial_base, fb_trial_base);
    const double independent_double = (double)independent;
    const double reference_tol = 1e-26 + 2e-8 * fabs(independent_double);
    CHECK(delta_rc == AIM_OK && isfinite(independent_double) &&
          fabs(stable_change - independent_double) <= reference_tol,
          "%s stable HF delta matches independent long-double spin contraction (rc=%d got=%.17e ref=%.17e tol=%.3e)",
          label, (int)delta_rc, stable_change, independent_double, reference_tol);

    double *ao_work = (double *)calloc(2u * mm + 8u * nn, sizeof(double));
    if (!ao_work) {
        CHECK(0, "%s allocates independent AO energy-increment storage", label);
        free(storage);
        return 0;
    }
    double *delta_pa_mo = ao_work;
    double *delta_pb_mo = delta_pa_mo + mm;
    double *delta_pa_ao = delta_pb_mo + mm;
    double *delta_pb_ao = delta_pa_ao + nn;
    double *fa_ao = delta_pb_ao + nn;
    double *fb_ao = fa_ao + nn;
    double *pa_base = fb_ao + nn;
    double *pb_base = pa_base + nn;
    double *pa_trial = pb_base + nn;
    double *pb_trial = pa_trial + nn;
    make_cayley_density_delta_mo(m, n_closed, n_open, delta, delta_pa_mo, delta_pb_mo);
    transform_mo_matrix(nao, m, c, delta_pa_mo, delta_pa_ao);
    transform_mo_matrix(nao, m, c, delta_pb_mo, delta_pb_ao);
    build_spin_densities(nao, m, n_closed, n_open, c, pa_base, pb_base);
    build_spin_densities(nao, m, n_closed, n_open, c_trial, pa_trial, pb_trial);
    double chart_defect = 0.0, chart_scale = 1.0;
    for (size_t ij = 0; ij < nn; ++ij) {
        chart_defect = fmax(chart_defect, fabs((pa_trial[ij] - pa_base[ij]) - delta_pa_ao[ij]));
        chart_scale = fmax(chart_scale, fmax(fabs(pa_base[ij]), fabs(pa_trial[ij])));
        if (n_open > 0) {
            chart_defect = fmax(chart_defect, fabs((pb_trial[ij] - pb_base[ij]) - delta_pb_ao[ij]));
            chart_scale = fmax(chart_scale, fmax(fabs(pb_base[ij]), fabs(pb_trial[ij])));
        }
    }
    const double chart_tol = 64.0 * DBL_EPSILON * chart_scale;
    CHECK(chart_defect <= chart_tol,
          "%s exact Cayley AO density increment matches explicit trial projector (defect=%.3e tol=%.3e)",
          label, chart_defect, chart_tol);
    const int ao_fock_ok = build_fock_ao(nao, m, n_closed, n_open, c, h, eri, fa_ao, fb_ao);
    double ao_provider_change = NAN;
    const int32_t ao_provider_rc = ao_fock_ok ? aim_scf_hf_energy_change_ao(
        ctx, ints, nao, n_closed, n_open, delta_pa_ao, delta_pb_ao, fa_ao, fb_ao,
        &ao_provider_change) : AIM_ERR_NOMEM;
    const long double ao_dense_change = ao_fock_ok ? dense_ao_delta_reference(
        nao, n_open, delta_pa_ao, delta_pb_ao, fa_ao, fb_ao, eri) : NAN;
    const double ao_dense_double = (double)ao_dense_change;
    const double ao_tol = 1e-22 + 2e-9 * fmax(fabs(ao_provider_change), fabs(ao_dense_double));
    CHECK(ao_fock_ok && ao_provider_rc == AIM_OK && isfinite(ao_dense_double) &&
          fabs(ao_provider_change - ao_dense_double) <= ao_tol,
          "%s provider J/K AO increment matches independent dense ERI contraction (rc=%d provider=%.17e dense=%.17e tol=%.3e)",
          label, (int)ao_provider_rc, ao_provider_change, ao_dense_double, ao_tol);
    const double mo_ao_tol = 2e-22 + 2e-8 * fmax(fabs(stable_change), fabs(ao_dense_double));
    CHECK(delta_rc == AIM_OK && ao_provider_rc == AIM_OK && isfinite(ao_dense_double) &&
          fabs(stable_change - ao_dense_double) <= mo_ao_tol,
          "%s MO Cayley delta matches independent AO/provider increment (mo=%.17e ao=%.17e tol=%.3e)",
          label, stable_change, ao_dense_double, mo_ao_tol);
    printf("AO stable delta %-22s angle=%.1e chart=%.3e mo=%.17e provider=%.17e dense=%.17e\n",
           label, angle, chart_defect, stable_change, ao_provider_change, ao_dense_double);
    free(ao_work);

    double e_base_abs_terms = NAN, e_trial_abs_terms = NAN;
    const double e_base = dense_hf_energy(nao, m, n_closed, n_open, c, h, eri, &e_base_abs_terms);
    const double e_trial = dense_hf_energy(nao, m, n_closed, n_open, c_trial, h, eri, &e_trial_abs_terms);
    const double direct = e_trial - e_base;
    if (fabs(angle) > 1e-4) {
        const double direct_tol = 1e-12 * fmax(1.0, fabs(stable_change));
        CHECK(isfinite(e_base) && isfinite(e_trial) && fabs(direct - stable_change) <= direct_tol,
              "%s resolved direct HF energy difference agrees (direct=%.17e stable=%.17e tol=%.3e)",
              label, direct, stable_change, direct_tol);
    } else {
        const double direct_roundoff =
            dense_energy_roundoff_bound(nn, e_base_abs_terms, e_base) +
            dense_energy_roundoff_bound(nn, e_trial_abs_terms, e_trial);
        const int direct_conflict =
            (direct > 0.0 && stable_change < 0.0) || (direct < 0.0 && stable_change > 0.0);
        CHECK(isfinite(e_base) && isfinite(e_trial) &&
              (!direct_conflict || fabs(direct - stable_change) <= direct_roundoff),
              "%s tiny-step total-energy sign conflict is below the termwise arithmetic envelope (direct=%.17e stable=%.17e bound=%.3e)",
              label, direct, stable_change, direct_roundoff);
    }
    printf("stable HF delta %-25s angle=%.1e exact=%.17e direct=%.17e\n", label, angle, stable_change, direct);
    free(storage);
    return delta_rc == AIM_OK && ao_provider_rc == AIM_OK && chart_defect <= chart_tol &&
           isfinite(independent_double) && isfinite(ao_dense_double);
}

static int build_pairs(int32_t m, int32_t n_closed, int32_t n_open, int32_t *pair_p, int32_t *pair_q)
{
    int32_t count = 0;
    for (int32_t p = 0; p < m; ++p) {
        const double pa = p < n_closed + n_open ? 1.0 : 0.0;
        const double pb = p < n_closed ? 1.0 : 0.0;
        for (int32_t q = p + 1; q < m; ++q) {
            const double da = pa - (q < n_closed + n_open ? 1.0 : 0.0);
            const double db = pb - (q < n_closed ? 1.0 : 0.0);
            if (da != 0.0 || db != 0.0) {
                pair_p[count] = p;
                pair_q[count] = q;
                ++count;
            }
        }
    }
    return count;
}

static int build_full_orbitals(
    const aim_wfn *wfn, int32_t n_closed, int32_t n_open, const double *s, double *c)
{
    const int32_t nao = wfn->nao, m = nao, n_occ = n_closed + n_open;
    if (!wfn->no_C || wfn->n_no < n_occ || n_occ < 1 || n_occ > m) return 0;
    memset(c, 0, (size_t)nao * (size_t)m * sizeof(*c));
    for (int32_t p = 0; p < n_occ; ++p)
        for (int32_t mu = 0; mu < nao; ++mu)
            c[(size_t)mu * (size_t)m + (size_t)p] = wfn->no_C[(size_t)p * (size_t)nao + (size_t)mu];

    int32_t filled = n_occ;
    double *v = (double *)calloc((size_t)nao, sizeof(double));
    if (!v) return 0;
    for (int32_t seed = 0; seed < nao && filled < m; ++seed) {
        memset(v, 0, (size_t)nao * sizeof(*v));
        v[seed] = 1.0;
        for (int32_t p = 0; p < filled; ++p) {
            double projection = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu)
                for (int32_t nu = 0; nu < nao; ++nu)
                    projection += c[(size_t)mu * (size_t)m + (size_t)p] *
                                  s[ao2_index(nao, mu, nu)] * v[nu];
            for (int32_t mu = 0; mu < nao; ++mu)
                v[mu] -= projection * c[(size_t)mu * (size_t)m + (size_t)p];
        }
        double norm2 = 0.0;
        for (int32_t mu = 0; mu < nao; ++mu)
            for (int32_t nu = 0; nu < nao; ++nu)
                norm2 += v[mu] * s[ao2_index(nao, mu, nu)] * v[nu];
        if (norm2 > 1e-12) {
            const double inv = 1.0 / sqrt(norm2);
            for (int32_t mu = 0; mu < nao; ++mu) c[(size_t)mu * (size_t)m + (size_t)filled] = inv * v[mu];
            ++filled;
        }
    }
    free(v);
    if (filled != m) return 0;
    double defect = 0.0;
    for (int32_t p = 0; p < m; ++p) {
        for (int32_t q = 0; q < m; ++q) {
            double overlap = 0.0;
            for (int32_t mu = 0; mu < nao; ++mu)
                for (int32_t nu = 0; nu < nao; ++nu)
                    overlap += c[(size_t)mu * (size_t)m + (size_t)p] * s[ao2_index(nao, mu, nu)] *
                               c[(size_t)nu * (size_t)m + (size_t)q];
            defect = fmax(defect, fabs(overlap - (p == q ? 1.0 : 0.0)));
        }
    }
    return defect <= 2e-8;
}

static int chart_coefficients(
    int32_t m, int32_t nrot, const int32_t *pair_p, const int32_t *pair_q,
    const double *coordinates, const double *c, double *out)
{
    const size_t mm = (size_t)m * (size_t)m;
    double *work = (double *)calloc(3u * mm, sizeof(double));
    if (!work) return 0;
    double *generator = work, *term = work + mm, *next = work + 2u * mm;
    for (int32_t k = 0; k < nrot; ++k) {
        const int32_t p = pair_p[k], q = pair_q[k];
        generator[ao2_index(m, p, q)] = coordinates[k];
        generator[ao2_index(m, q, p)] = -coordinates[k];
    }
    for (int32_t p = 0; p < m; ++p) term[ao2_index(m, p, p)] = 1.0;
    double *rotation = (double *)calloc(mm, sizeof(double));
    if (!rotation) { free(work); return 0; }
    for (int32_t p = 0; p < m; ++p) rotation[ao2_index(m, p, p)] = 1.0;
    for (int32_t order = 1; order <= 24; ++order) {
        matmul(m, term, generator, next);
        const double inv = 1.0 / (double)order;
        for (size_t u = 0; u < mm; ++u) {
            term[u] = next[u] * inv;
            rotation[u] += term[u];
        }
    }
    for (int32_t mu = 0; mu < m; ++mu)
        for (int32_t q = 0; q < m; ++q) {
            double sum = 0.0;
            for (int32_t p = 0; p < m; ++p)
                sum += c[(size_t)mu * (size_t)m + (size_t)p] * rotation[ao2_index(m, p, q)];
            out[(size_t)mu * (size_t)m + (size_t)q] = sum;
        }
    free(rotation);
    free(work);
    return 1;
}

static void make_generator(int32_t m, int32_t p, int32_t q, double *g)
{
    memset(g, 0, (size_t)m * (size_t)m * sizeof(*g));
    g[ao2_index(m, p, q)] = 1.0;
    g[ao2_index(m, q, p)] = -1.0;
}

static void make_first_density_mo(
    int32_t m, const double *generator, int32_t n_occupied, double *out, double *scratch)
{
    for (int32_t p = 0; p < m; ++p)
        for (int32_t q = 0; q < m; ++q)
            out[ao2_index(m, p, q)] = (q < n_occupied ? generator[ao2_index(m, p, q)] : 0.0) -
                                      (p < n_occupied ? generator[ao2_index(m, p, q)] : 0.0);
    (void)scratch;
}

static double dense_reference_hessian(
    int32_t nao, int32_t m, int32_t n_closed, int32_t n_open,
    const double *c, const double *h, const double *eri,
    const int32_t *pair_p, const int32_t *pair_q, int32_t nrot, double *href)
{
    const size_t ao2 = (size_t)nao * (size_t)nao;
    const size_t mo2 = (size_t)m * (size_t)m;
    const size_t nrot_ao2 = (size_t)nrot * ao2;
    const size_t nrot_mo2 = (size_t)nrot * mo2;
    double *storage = (double *)calloc(10u * ao2 + 6u * nrot_ao2 + 5u * mo2 + nrot_mo2, sizeof(double));
    if (!storage) return NAN;
    double *pa = storage;
    double *pb = pa + ao2;
    double *ja = pb + ao2;
    double *ka = ja + ao2;
    double *jb = ka + ao2;
    double *kb = jb + ao2;
    double *fa = kb + ao2;
    double *fb = fa + ao2;
    double *generators = fb + ao2;
    double *p1a_mo = generators + nrot_mo2;
    double *p1b_mo = p1a_mo + mo2;
    double *p2_mo_a = p1b_mo + mo2;
    double *p2_mo_b = p2_mo_a + mo2;
    double *comm_work = p2_mo_b + mo2;
    double *p1a = comm_work + mo2;
    double *p1b = p1a + nrot_ao2;
    double *p1tot = p1b + nrot_ao2;
    double *j1 = p1tot + nrot_ao2;
    double *ka1 = j1 + nrot_ao2;
    double *kb1 = ka1 + nrot_ao2;
    double *p2a = kb1 + nrot_ao2;
    double *p2b = p2a + ao2;

    build_spin_densities(nao, m, n_closed, n_open, c, pa, pb);
    dense_jk(nao, eri, pa, ja, ka);
    dense_jk(nao, eri, pb, jb, kb);
    for (size_t u = 0; u < ao2; ++u) {
        fa[u] = h[u] + ja[u] + jb[u] - ka[u];
        fb[u] = h[u] + ja[u] + jb[u] - kb[u];
    }
    for (int32_t k = 0; k < nrot; ++k)
        make_generator(m, pair_p[k], pair_q[k], generators + (size_t)k * mo2);

    for (int32_t i = 0; i < nrot; ++i) {
        const double *gi = generators + (size_t)i * mo2;
        make_first_density_mo(m, gi, n_closed + n_open, p1a_mo, comm_work);
        make_first_density_mo(m, gi, n_closed, p1b_mo, comm_work);
        transform_mo_matrix(nao, m, c, p1a_mo, p1a + (size_t)i * ao2);
        transform_mo_matrix(nao, m, c, p1b_mo, p1b + (size_t)i * ao2);
        for (size_t u = 0; u < ao2; ++u)
            p1tot[(size_t)i * ao2 + u] = p1a[(size_t)i * ao2 + u] + p1b[(size_t)i * ao2 + u];
        dense_jk(nao, eri, p1tot + (size_t)i * ao2, j1 + (size_t)i * ao2, comm_work);
        dense_jk(nao, eri, p1a + (size_t)i * ao2, comm_work, ka1 + (size_t)i * ao2);
        dense_jk(nao, eri, p1b + (size_t)i * ao2, comm_work, kb1 + (size_t)i * ao2);
    }

    double scale = 1.0;
    for (int32_t i = 0; i < nrot; ++i) {
        const double *gi = generators + (size_t)i * mo2;
        for (int32_t j = 0; j < nrot; ++j) {
            const double *gj = generators + (size_t)j * mo2;
            make_first_density_mo(m, gi, n_closed + n_open, p1a_mo, comm_work);
            make_first_density_mo(m, gj, n_closed + n_open, p1b_mo, comm_work);
            commutator(m, gi, p1b_mo, p2_mo_a, comm_work);
            commutator(m, gj, p1a_mo, p2_mo_b, comm_work);
            for (size_t u = 0; u < mo2; ++u) p2_mo_a[u] = 0.5 * (p2_mo_a[u] + p2_mo_b[u]);
            transform_mo_matrix(nao, m, c, p2_mo_a, p2a);

            make_first_density_mo(m, gi, n_closed, p1a_mo, comm_work);
            make_first_density_mo(m, gj, n_closed, p1b_mo, comm_work);
            commutator(m, gi, p1b_mo, p2_mo_a, comm_work);
            commutator(m, gj, p1a_mo, p2_mo_b, comm_work);
            for (size_t u = 0; u < mo2; ++u) p2_mo_b[u] = 0.5 * (p2_mo_a[u] + p2_mo_b[u]);
            transform_mo_matrix(nao, m, c, p2_mo_b, p2b);

            const double *p1ai = p1a + (size_t)i * ao2;
            const double *p1bi = p1b + (size_t)i * ao2;
            const double *p1ti = p1tot + (size_t)i * ao2;
            double value = dot_matrix(nao, fa, p2a) + dot_matrix(nao, fb, p2b);
            value += dot_matrix(nao, p1ti, j1 + (size_t)j * ao2);
            value -= dot_matrix(nao, p1ai, ka1 + (size_t)j * ao2);
            value -= dot_matrix(nao, p1bi, kb1 + (size_t)j * ao2);
            href[(size_t)i * (size_t)nrot + (size_t)j] = value;
            scale = fmax(scale, fabs(value));
        }
    }
    double asym = 0.0;
    for (int32_t i = 0; i < nrot; ++i)
        for (int32_t j = i + 1; j < nrot; ++j)
            asym = fmax(asym, fabs(href[(size_t)i * (size_t)nrot + (size_t)j] -
                                   href[(size_t)j * (size_t)nrot + (size_t)i]));
    free(storage);
    return asym / scale;
}

static int compare_chart(
    aim_ctx *ctx, const aim_ints *ints, const char *label, int32_t nao, int32_t m,
    int32_t n_closed, int32_t n_open,
    const double *c, const double *h, const double *eri,
    const int32_t *pair_p, const int32_t *pair_q, int32_t nrot, int expect_stationary)
{
    const size_t mo2 = (size_t)m * (size_t)m;
    double *storage = (double *)calloc(2u * mo2 + 2u * (size_t)nrot * (size_t)nrot + 2u * (size_t)nrot, sizeof(double));
    if (!storage) return 0;
    double *fa_mo = storage, *fb_mo = fa_mo + mo2;
    double *hprod = fb_mo + mo2, *href = hprod + (size_t)nrot * (size_t)nrot;
    double *unit = href + (size_t)nrot * (size_t)nrot, *hv = unit + nrot;
    int ok = build_fock_mo(nao, m, n_closed, n_open, c, h, eri, fa_mo, fb_mo);
    if (!ok) { free(storage); return 0; }

    double gradient_max = 0.0;
    for (int32_t k = 0; k < nrot; ++k) {
        const int32_t p = pair_p[k], q = pair_q[k];
        const double da = (p < n_closed + n_open ? 1.0 : 0.0) - (q < n_closed + n_open ? 1.0 : 0.0);
        const double db = (p < n_closed ? 1.0 : 0.0) - (q < n_closed ? 1.0 : 0.0);
        gradient_max = fmax(gradient_max, fabs(-2.0 * (da * fa_mo[ao2_index(m, p, q)] +
                                                       db * fb_mo[ao2_index(m, p, q)])));
    }
    if (expect_stationary) CHECK(gradient_max < 2e-6, "%s stationary chart gradient %.3e", label, gradient_max);
    else CHECK(gradient_max > 1e-4, "%s displaced chart is nonstationary (gradient %.3e)", label, gradient_max);

    for (int32_t j = 0; j < nrot; ++j) {
        memset(unit, 0, (size_t)nrot * sizeof(*unit));
        unit[j] = 1.0;
        const int32_t rc = aim_scf_hessian_apply(ctx, ints, nao, m, n_closed, n_open,
                                                 c, fa_mo, fb_mo, pair_p, pair_q, nrot, unit, hv);
        if (rc != AIM_OK) {
            CHECK(0, "%s HVP column %d returned %d", label, j, (int)rc);
            free(storage);
            return 0;
        }
        for (int32_t i = 0; i < nrot; ++i) hprod[(size_t)i * (size_t)nrot + (size_t)j] = hv[i];
    }
    const double ref_asym = dense_reference_hessian(nao, m, n_closed, n_open, c, h, eri,
                                                    pair_p, pair_q, nrot, href);
    double prod_asym = 0.0, difference = 0.0, scale = 1.0;
    for (int32_t i = 0; i < nrot; ++i) {
        for (int32_t j = 0; j < nrot; ++j) {
            const double a = hprod[(size_t)i * (size_t)nrot + (size_t)j];
            const double b = href[(size_t)i * (size_t)nrot + (size_t)j];
            scale = fmax(scale, fabs(b));
            difference = fmax(difference, fabs(a - b));
            if (i < j) prod_asym = fmax(prod_asym,
                fabs(a - hprod[(size_t)j * (size_t)nrot + (size_t)i]));
        }
    }
    CHECK(isfinite(ref_asym) && ref_asym <= 2e-10, "%s independent AO Hessian symmetry %.3e", label, ref_asym);
    CHECK(prod_asym / scale <= 2e-8, "%s production HVP symmetry %.3e", label, prod_asym / scale);
    CHECK(difference / scale <= 2e-8,
          "%s production HVP matches independent dense AO commutator Hessian (relative max %.3e)",
          label, difference / scale);
    free(storage);
    return 1;
}

static int test_case(
    aim_ctx *ctx, const char *label, int32_t n_atoms, const double *z, const double *xyz,
    int32_t multiplicity, int32_t n_closed, int32_t n_open)
{
    double energy = 0.0;
    aim_wfn *wfn = aim_wfn_from_geometry(ctx, n_atoms, z, xyz, 0, multiplicity, &energy);
    if (!wfn) {
        CHECK(0, "%s point-nucleus Gaussian SCF seed is available", label);
        return 0;
    }
    const int32_t nao = wfn->nao, m = nao, n_occ = n_closed + n_open;
    CHECK(isfinite(energy), "%s native point-nucleus Gaussian reference energy is finite", label);
    CHECK(nao <= 32, "%s uses a small AO basis (%d functions)", label, nao);
    CHECK(wfn->nao > n_occ && wfn->nelec == (double)(2 * n_closed + n_open),
          "%s has occupied and virtual orbitals in the requested spin sector", label);
    int point_nuclei = 1;
    for (int32_t a = 0; wfn->nuclear_zeta && a < n_atoms; ++a)
        if (wfn->nuclear_zeta[a] != 0.0) point_nuclei = 0;
    CHECK(point_nuclei, "%s uses point nuclei", label);
    if (nao > 32) { aim_wfn_destroy(wfn); return 0; }
    aim_ints *ints = aim_ints_create(wfn);
    if (!ints) {
        CHECK(0, "%s native Gaussian integral handle is available", label);
        aim_wfn_destroy(wfn);
        return 0;
    }
    const size_t ao2 = (size_t)nao * (size_t)nao;
    const size_t eri_count = ao2 * ao2;
    double *one = (double *)calloc(3u * ao2, sizeof(double));
    double *eri = (double *)calloc(eri_count, sizeof(double));
    int32_t *pair_p = (int32_t *)calloc((size_t)m * (size_t)m, sizeof(int32_t));
    int32_t *pair_q = (int32_t *)calloc((size_t)m * (size_t)m, sizeof(int32_t));
    double *cstat = (double *)calloc((size_t)nao * (size_t)m, sizeof(double));
    double *cdisplaced = (double *)calloc((size_t)nao * (size_t)m, sizeof(double));
    double *offset = (double *)calloc((size_t)m * (size_t)m, sizeof(double));
    int ok = one && eri && pair_p && pair_q && cstat && cdisplaced && offset;
    double *s = one, *t = one ? one + ao2 : NULL, *v = one ? one + 2u * ao2 : NULL;
    if (ok) ok = aim_ints_int1e(ints, s, t, v) == AIM_OK;
    if (ok) {
        for (size_t u = 0; u < ao2; ++u) t[u] += v[u];
    }
    if (ok) ok = aim_ints_eri_dense(ctx, ints, 0.0, eri, NULL) == AIM_OK;
    if (ok) ok = build_full_orbitals(wfn, n_closed, n_open, s, cstat);
    const int32_t nrot = ok ? build_pairs(m, n_closed, n_open, pair_p, pair_q) : 0;
    if (!ok || nrot <= 0) {
        CHECK(0, "%s assembles the full orthonormal MO chart and exact ERIs", label);
        ok = 0;
        goto done;
    }
    if (n_closed > 0 && n_occ < m) {
        ok = check_stable_delta_case(ctx, ints, label, nao, m, n_closed, n_open, cstat, t, eri,
                                     n_closed - 1, n_occ, 1e-2) && ok;
        ok = check_stable_delta_case(ctx, ints, label, nao, m, n_closed, n_open, cstat, t, eri,
                                     n_closed - 1, n_occ, 1e-10) && ok;
        ok = check_stable_delta_case(ctx, ints, label, nao, m, n_closed, n_open, cstat, t, eri,
                                     n_closed - 1, n_occ, 2.76e-6) && ok;
    }
    if (n_open > 0 && n_occ < m) {
        ok = check_stable_delta_case(ctx, ints, label, nao, m, n_closed, n_open, cstat, t, eri,
                                     n_closed, n_occ, 1e-2) && ok;
        ok = check_stable_delta_case(ctx, ints, label, nao, m, n_closed, n_open, cstat, t, eri,
                                     n_closed, n_occ, 1e-10) && ok;
        ok = check_stable_delta_case(ctx, ints, label, nao, m, n_closed, n_open, cstat, t, eri,
                                     n_closed, n_occ, 2.76e-6) && ok;
    }
    if (n_open > 0) {
        int32_t c_o = 0, c_v = 0, o_v = 0;
        for (int32_t k = 0; k < nrot; ++k) {
            const int32_t p = pair_p[k], q = pair_q[k];
            if (p < n_closed && q >= n_closed && q < n_closed + n_open) ++c_o;
            if (p < n_closed && q >= n_closed + n_open) ++c_v;
            if (p >= n_closed && p < n_closed + n_open && q >= n_closed + n_open) ++o_v;
        }
        CHECK(c_o > 0 && c_v > 0 && o_v > 0,
              "%s includes closed/open, closed/virtual and open/virtual rotations (%d,%d,%d)", label, c_o, c_v, o_v);
    }

    ok = compare_chart(ctx, ints, label, nao, m, n_closed, n_open, cstat, t, eri,
                       pair_p, pair_q, nrot, 1) && ok;
    for (int32_t k = 0; k < nrot; ++k)
        offset[k] = 0.047 * sin(0.613 * (double)(k + 1));
    if (ok && !chart_coefficients(m, nrot, pair_p, pair_q, offset, cstat, cdisplaced)) {
        CHECK(0, "%s forms a nonstationary exponential-chart displacement", label);
        ok = 0;
    }
    if (ok) ok = compare_chart(ctx, ints, label, nao, m, n_closed, n_open, cdisplaced, t, eri,
                               pair_p, pair_q, nrot, 0) && ok;

done:
    free(one); free(eri); free(pair_p); free(pair_q); free(cstat); free(cdisplaced); free(offset);
    aim_ints_destroy(ints);
    aim_wfn_destroy(wfn);
    return ok;
}

static int check_trial_delta_resolution_policy(void)
{
    const int failures_before = failures;
    /* Values retained from the Li2 R=20 iteration-6 diagnostic: the subgroup changed,
     * total-energy subtraction says +1.27e-12 Ha, while the exact chart increment says
     * about -1.91e-12 Ha. The termwise envelope is about 2.37e-11 Ha after
     * counting rounded products as well as accumulation and final additions. */
    const size_t nn = 900u;
    const double base_energy = -1.46832799895220045e+01;
    const double trial_energy = -1.46832799895207380e+01;
    const double abs_base = 2.941565e+01;
    const double abs_trial = 2.941565e+01;
    const double mo_delta = -1.90974244076783486e-12;
    const double ao_c1_delta = -1.90974314097365178e-12;
    const double predicted_reduction = 1.909742e-12;
    int32_t accepted = -1;
    double bound = NAN, ratio = NAN;
    int32_t rc = aim_scf_hf_trial_delta_accept(
        nn, base_energy, trial_energy, abs_base, abs_trial, ao_c1_delta,
        predicted_reduction, 0, &accepted, &bound, &ratio);
    CHECK(rc == AIM_OK && accepted == 1 && isfinite(bound) && ratio > 0.1,
          "changed-subgroup Li2 diagnostic uses the stable C1 chart increment (rc=%d accepted=%d bound=%.3e ratio=%.6f)",
          (int)rc, (int)accepted, bound, ratio);
    rc = aim_scf_hf_trial_delta_accept(
        nn, base_energy, trial_energy, abs_base, abs_trial, mo_delta,
        predicted_reduction, 1, &accepted, &bound, &ratio);
    const double observed_disagreement = fabs((base_energy - trial_energy) + mo_delta);
    CHECK(rc == AIM_OK && accepted == 1 && observed_disagreement < bound,
          "same-subgroup small-step sign conflict is unresolved by the actual contraction envelope (rc=%d accepted=%d diff=%.3e bound=%.3e)",
          (int)rc, (int)accepted, observed_disagreement, bound);
    const double resolved_trial_energy = base_energy + 4.0 * bound;
    rc = aim_scf_hf_trial_delta_accept(
        nn, base_energy, resolved_trial_energy, abs_base, abs_trial, mo_delta,
        predicted_reduction, 1, &accepted, &bound, &ratio);
    CHECK(rc == AIM_OK && accepted == 0 && ratio > 0.1,
          "resolved same-subgroup sign conflict rejects the trial despite a favorable analytic ratio (rc=%d accepted=%d diff=%.3e bound=%.3e)",
          (int)rc, (int)accepted,
          fabs((base_energy - resolved_trial_energy) + mo_delta), bound);
    return failures == failures_before;
}

int main(void)
{
    (void)check_trial_delta_resolution_policy();
    aim_ctx *ctx = aim_ctx_create(AIM_EXEC_SERIAL, 1);
    if (!ctx) {
        fprintf(stderr, "FAIL: create serial context\n");
        return 1;
    }
    const double z_h2[2] = {1.0, 1.0};
    const double xyz_h2[6] = {0.0, 0.0, -0.7, 0.0, 0.0, 0.7};
    const double z_li = 3.0;
    const double xyz_li[3] = {0.0, 0.0, 0.0};
    (void)test_case(ctx, "H2 RHF", 2, z_h2, xyz_h2, 1, 1, 0);
    (void)test_case(ctx, "Li high-spin ROHF", 1, &z_li, xyz_li, 2, 1, 1);
    aim_ctx_destroy(ctx);
    if (failures) return 1;
    puts("PASS: exact RHF/ROHF HVP and stable HF increments match independent dense AO references");
    return 0;
}
