/*
 * aim_h4_scale_fedvr.c — bounded scaled-coordinate nuclear FE-DVR kernel
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_h4_scale_fedvr_internal.h"

#include "aim_internal.h"
#include "aim/constants.h"
#include "aim/export.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define AIM_H4_SCALE_MAX_ORDER 16
#define AIM_H4_SCALE_MAX_CHANNELS 64
#define AIM_H4_SCALE_MAX_DIMENSION 512
#define AIM_H4_SCALE_MAX_ELEMENTS 4096

struct aim_h4_scale_mesh {
    size_t n_elements;
    size_t n_full_nodes;
    size_t n_dof;
    double *edges;
    int32_t *orders;
    size_t *element_start;
    size_t *full_to_active;
    int32_t boundary;
};

struct aim_h4_scale_operator {
    aim_h4_scale_mesh *mesh;
    size_t n_channel;
    size_t dimension;
    double nuclear_mass_me;
    double electronic_mass_me;
    double nuclear_charge_coefficient;
    double quadrature_error;
    double *channel_s;
    double *channel_t;
    double *channel_v;
    double *channel_d;
    double *channel_q;
    double *channel_s_inverse;
    double *scale_mass;
    double *metric;
    double *hamiltonian;
};

static int finite_array(const double *a, size_t n)
{
    if (!a) return 0;
    for (size_t i = 0; i < n; ++i)
        if (!isfinite(a[i])) return 0;
    return 1;
}

static int checked_product(size_t a, size_t b, size_t *out)
{
    if (!out || (b && a > SIZE_MAX / b)) return 0;
    *out = a * b;
    return 1;
}

static double matrix_symmetry_error(const double *a, size_t n, int antisymmetric)
{
    double err = 0.0, scale = 1.0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            const double v = antisymmetric ? a[i * n + j] + a[j * n + i]
                                           : a[i * n + j] - a[j * n + i];
            err = fmax(err, fabs(v));
            scale = fmax(scale, fabs(a[i * n + j]));
        }
    return err / scale;
}

static int cholesky_factor(const double *a, size_t n, double *l, double *min_pivot)
{
    double minv = DBL_MAX, maxv = 1.0;
    memset(l, 0, n * n * sizeof(*l));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j <= i; ++j) {
            double s = 0.5 * (a[i * n + j] + a[j * n + i]);
            for (size_t k = 0; k < j; ++k) s -= l[i * n + k] * l[j * n + k];
            if (i == j) {
                if (!(s > 64.0 * DBL_EPSILON * maxv) || !isfinite(s)) return 0;
                l[i * n + j] = sqrt(s);
                minv = fmin(minv, s);
                maxv = fmax(maxv, s);
            } else {
                if (!(l[j * n + j] > 0.0)) return 0;
                l[i * n + j] = s / l[j * n + j];
            }
        }
    if (min_pivot) *min_pivot = minv;
    return 1;
}

static void cholesky_solve_factored(const double *l, size_t n, double *x)
{
    for (size_t i = 0; i < n; ++i) {
        for (size_t k = 0; k < i; ++k) x[i] -= l[i * n + k] * x[k];
        x[i] /= l[i * n + i];
    }
    for (size_t ii = n; ii-- > 0;) {
        for (size_t k = ii + 1; k < n; ++k) x[ii] -= l[k * n + ii] * x[k];
        x[ii] /= l[ii * n + ii];
    }
}

static int solve_spd(const double *a, size_t n, double *rhs)
{
    size_t nn = 0;
    if (!checked_product(n, n, &nn)) return 0;
    double *l = (double *)malloc(nn * sizeof(*l));
    if (!l) return 0;
    int ok = cholesky_factor(a, n, l, NULL);
    if (ok) cholesky_solve_factored(l, n, rhs);
    free(l);
    return ok;
}

static double cheb_node(size_t j, size_t p)
{
    return -cos(acos(-1.0) * (double)j / (double)p);
}

static double bary_weight(size_t j, size_t p)
{
    double v = (j & 1u) ? -1.0 : 1.0;
    if (j == 0 || j == p) v *= 0.5;
    return v;
}

static void basis_at_x(size_t p, double x, double *value, double *d1, double *d2)
{
    double s0 = 0.0, s1 = 0.0, s2 = 0.0;
    for (size_t j = 0; j <= p; ++j) {
        const double d = x - cheb_node(j, p);
        const double b = bary_weight(j, p);
        s0 += b / d;
        s1 += b / (d * d);
        s2 += b / (d * d * d);
    }
    const double a = s1 / s0;
    const double aprime = -2.0 * s2 / s0 + a * a;
    for (size_t j = 0; j <= p; ++j) {
        const double d = x - cheb_node(j, p);
        const double inv = 1.0 / d;
        const double l = (bary_weight(j, p) * inv) / s0;
        const double b = a - inv;
        value[j] = l;
        d1[j] = l * b;
        d2[j] = l * (b * b + aprime + inv * inv);
    }
}

static void basis_derivative_at_node(size_t p, size_t at, double *d1)
{
    double sum = 0.0;
    for (size_t j = 0; j <= p; ++j) {
        if (j == at) continue;
        d1[j] = bary_weight(j, p) / (bary_weight(at, p) * (cheb_node(at, p) - cheb_node(j, p)));
        sum += d1[j];
    }
    d1[at] = -sum;
}

static double unit_interval_moment(size_t k)
{
    return (k & 1u) ? 0.0 : 2.0 / ((double)k + 1.0);
}

static double integer_power(double x, size_t p)
{
    double v = 1.0;
    for (size_t i = 0; i < p; ++i) v *= x;
    return v;
}

static void lagrange_polynomial(size_t p, size_t at, double *coef)
{
    for (size_t k = 0; k <= p; ++k) coef[k] = 0.0;
    coef[0] = 1.0;
    size_t degree = 0;
    double denominator = 1.0;
    const double xat = cheb_node(at, p);
    for (size_t j = 0; j <= p; ++j) {
        if (j == at) continue;
        const double xj = cheb_node(j, p);
        for (size_t kk = degree + 1u; kk > 0; --kk)
            coef[kk] = coef[kk - 1u] - xj * coef[kk];
        coef[0] *= -xj;
        denominator *= xat - xj;
        ++degree;
    }
    for (size_t k = 0; k <= p; ++k) coef[k] /= denominator;
}

static int rational_moments(size_t kmax, int power, double center, double half, double *moment)
{
    if (!moment || (power != 1 && power != 2) || !(center > half) || !(half > 0.0)) return 0;
    const double t = half / center;
    if (t < 0.8) {
        const double cscale = power == 1 ? 1.0 / center : 1.0 / (center * center);
        for (size_t k = 0; k <= kmax; ++k) {
            double sum = 0.0, term_power = 1.0;
            size_t small = 0;
            for (size_t m = 0; m < 512u; ++m) {
                const double binom = power == 1 ? 1.0 : (double)m + 1.0;
                const double sign = (m & 1u) ? -1.0 : 1.0;
                const double term = sign * binom * term_power * unit_interval_moment(k + m);
                sum += term;
                if (fabs(term) <= 4.0 * DBL_EPSILON * fmax(1.0, fabs(sum))) ++small;
                else small = 0;
                if (small >= 12u) break;
                term_power *= t;
            }
            moment[k] = cscale * sum;
            if (!isfinite(moment[k])) return 0;
        }
        return 1;
    }
    double m1[2 * AIM_H4_SCALE_MAX_ORDER + 1], m2[2 * AIM_H4_SCALE_MAX_ORDER + 1];
    m1[0] = (log1p(t) - log1p(-t)) / half;
    m2[0] = 2.0 / ((center - half) * (center + half));
    for (size_t k = 1; k <= kmax; ++k) {
        m1[k] = unit_interval_moment(k - 1u) / half - (center / half) * m1[k - 1u];
        m2[k] = m1[k - 1u] / half - (center / half) * m2[k - 1u];
        if (!isfinite(m1[k]) || !isfinite(m2[k])) return 0;
    }
    memcpy(moment, power == 1 ? m1 : m2, (kmax + 1u) * sizeof(*moment));
    return 1;
}

static int integrate_element(const double left, const double right, size_t p,
                             double *m, double *k, double *a1, double *a2, double *c)
{
    const size_t nloc = p + 1u;
    const double h = right - left;
    const double half = 0.5 * h;
    const double center = 0.5 * (left + right);
    size_t nmat = 0;
    if (!checked_product(nloc, nloc, &nmat)) return 0;
    memset(m, 0, nmat * sizeof(*m));
    memset(k, 0, nmat * sizeof(*k));
    memset(a1, 0, nmat * sizeof(*a1));
    memset(a2, 0, nmat * sizeof(*a2));
    memset(c, 0, nmat * sizeof(*c));
    double poly[AIM_H4_SCALE_MAX_ORDER + 1][AIM_H4_SCALE_MAX_ORDER + 1];
    double deriv[AIM_H4_SCALE_MAX_ORDER + 1][AIM_H4_SCALE_MAX_ORDER];
    double j1[2 * AIM_H4_SCALE_MAX_ORDER + 1], j2[2 * AIM_H4_SCALE_MAX_ORDER + 1];
    for (size_t i = 0; i < nloc; ++i) {
        lagrange_polynomial(p, i, poly[i]);
        for (size_t k0 = 0; k0 < p; ++k0) deriv[i][k0] = (double)(k0 + 1u) * poly[i][k0 + 1u];
    }
    if (!rational_moments(2u * p, 1, center, half, j1) ||
        !rational_moments(2u * p, 2, center, half, j2)) return 0;
    for (size_t i = 0; i < nloc; ++i)
        for (size_t j = 0; j < nloc; ++j) {
            double msum = 0.0, ksum = 0.0, x1 = 0.0, x2 = 0.0, csum = 0.0;
            for (size_t a = 0; a <= p; ++a)
                for (size_t b = 0; b <= p; ++b) {
                    const double prod = poly[i][a] * poly[j][b];
                    const size_t degree = a + b;
                    msum += prod * unit_interval_moment(degree);
                    x1 += prod * j1[degree];
                    x2 += prod * j2[degree];
                    if (a < p && b <= p) {
                        const double dprod = deriv[i][a] * poly[j][b];
                        csum += dprod * j1[a + b];
                    }
                    if (a < p && b < p)
                        ksum += deriv[i][a] * deriv[j][b] * unit_interval_moment(a + b);
                }
            const size_t ij = i * nloc + j;
            m[ij] = half * msum;
            k[ij] = ksum / half;
            a1[ij] = half * x1;
            a2[ij] = half * x2;
            c[ij] = csum;
        }
    return 1;
}

int32_t aim_h4_scale_mesh_create(const double *edges, const int32_t *orders, size_t n_elements,
                                 int32_t boundary, aim_h4_scale_mesh **mesh_out)
{
    if (mesh_out) *mesh_out = NULL;
    if (!mesh_out || !edges || !orders || n_elements < 1 || n_elements > AIM_H4_SCALE_MAX_ELEMENTS ||
        (boundary != AIM_H4_SCALE_DIRICHLET_BOX && boundary != AIM_H4_SCALE_CONTINUUM_LIMIT))
        return AIM_ERR_ARG;
    size_t nfull = 1;
    for (size_t e = 0; e < n_elements; ++e) {
        if (!isfinite(edges[e]) || !(edges[e] > 0.0) || !isfinite(edges[e + 1u]) ||
            !(edges[e + 1u] > edges[e]) || orders[e] < 1 || orders[e] > AIM_H4_SCALE_MAX_ORDER)
            return AIM_ERR_ARG;
        if (nfull > SIZE_MAX - (size_t)orders[e]) return AIM_ERR_RANGE;
        nfull += (size_t)orders[e];
    }
    if (nfull < 3) return AIM_ERR_RANGE;
    aim_h4_scale_mesh *m = (aim_h4_scale_mesh *)calloc(1, sizeof(*m));
    if (!m) return AIM_ERR_NOMEM;
    m->n_elements = n_elements;
    m->n_full_nodes = nfull;
    m->n_dof = nfull - 2u;
    m->boundary = boundary;
    m->edges = (double *)malloc((n_elements + 1u) * sizeof(*m->edges));
    m->orders = (int32_t *)malloc(n_elements * sizeof(*m->orders));
    m->element_start = (size_t *)malloc(n_elements * sizeof(*m->element_start));
    m->full_to_active = (size_t *)malloc(nfull * sizeof(*m->full_to_active));
    if (!m->edges || !m->orders || !m->element_start || !m->full_to_active) {
        aim_h4_scale_mesh_free(m);
        return AIM_ERR_NOMEM;
    }
    memcpy(m->edges, edges, (n_elements + 1u) * sizeof(*edges));
    memcpy(m->orders, orders, n_elements * sizeof(*orders));
    size_t start = 0;
    for (size_t e = 0; e < n_elements; ++e) {
        m->element_start[e] = start;
        start += (size_t)orders[e];
    }
    for (size_t g = 0; g < nfull; ++g)
        m->full_to_active[g] = (g == 0 || g + 1u == nfull) ? SIZE_MAX : g - 1u;
    *mesh_out = m;
    return AIM_OK;
}

aim_h4_scale_mesh *aim_h4_scale_mesh_clone(const aim_h4_scale_mesh *mesh)
{
    if (!mesh) return NULL;
    aim_h4_scale_mesh *copy = NULL;
    if (aim_h4_scale_mesh_create(mesh->edges, mesh->orders, mesh->n_elements, mesh->boundary, &copy) != AIM_OK)
        return NULL;
    return copy;
}

void aim_h4_scale_mesh_free(aim_h4_scale_mesh *mesh)
{
    if (!mesh) return;
    free(mesh->edges);
    free(mesh->orders);
    free(mesh->element_start);
    free(mesh->full_to_active);
    free(mesh);
}

size_t aim_h4_scale_mesh_n_elements(const aim_h4_scale_mesh *mesh) { return mesh ? mesh->n_elements : 0; }
size_t aim_h4_scale_mesh_n_dof(const aim_h4_scale_mesh *mesh) { return mesh ? mesh->n_dof : 0; }
int32_t aim_h4_scale_mesh_boundary(const aim_h4_scale_mesh *mesh) { return mesh ? mesh->boundary : 0; }
const double *aim_h4_scale_mesh_edges(const aim_h4_scale_mesh *mesh) { return mesh ? mesh->edges : NULL; }
const int32_t *aim_h4_scale_mesh_orders(const aim_h4_scale_mesh *mesh) { return mesh ? mesh->orders : NULL; }

int32_t aim_h4_scale_operator_create(const aim_h4_scale_mesh *mesh, size_t n_channel,
                                     const double *S, const double *T_y, const double *V_y,
                                     const double *D, const double *Q,
                                     double nuclear_mass_me, int32_t electronic_model,
                                     aim_h4_scale_operator **operator_out,
                                     aim_h4_scale_assembly_report *report_out)
{
    if (operator_out) *operator_out = NULL;
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (!mesh || !operator_out || !S || !T_y || !V_y || !D || !Q || n_channel < 1 ||
        n_channel > AIM_H4_SCALE_MAX_CHANNELS || electronic_model != AIM_H4_SCALE_BO_BORN_HUANG ||
        !(nuclear_mass_me > 0.0) || !isfinite(nuclear_mass_me))
        return AIM_ERR_ARG;
    size_t nch2 = 0, dim = 0, dim2 = 0;
    if (!checked_product(n_channel, n_channel, &nch2) || !checked_product(mesh->n_dof, n_channel, &dim) ||
        !checked_product(dim, dim, &dim2) || dim == 0 || dim > AIM_H4_SCALE_MAX_DIMENSION)
        return AIM_ERR_RANGE;
    if (!finite_array(S, nch2) || !finite_array(T_y, nch2) || !finite_array(V_y, nch2) ||
        !finite_array(D, nch2) || !finite_array(Q, nch2))
        return AIM_ERR_ARG;
    const double channel_sym = fmax(fmax(matrix_symmetry_error(S, n_channel, 0),
                                           matrix_symmetry_error(T_y, n_channel, 0)),
                                    fmax(matrix_symmetry_error(V_y, n_channel, 0),
                                         matrix_symmetry_error(Q, n_channel, 0)));
    const double dilation_skew = matrix_symmetry_error(D, n_channel, 1);
    if (channel_sym > 2e-11 || dilation_skew > 2e-10) return AIM_ERR_ARG;
    aim_h4_scale_operator *op = (aim_h4_scale_operator *)calloc(1, sizeof(*op));
    if (!op) return AIM_ERR_NOMEM;
    op->mesh = aim_h4_scale_mesh_clone(mesh);
    op->n_channel = n_channel;
    op->dimension = dim;
    op->nuclear_mass_me = nuclear_mass_me;
    op->electronic_mass_me = 1.0;
    op->nuclear_charge_coefficient = 6.0;
    op->channel_s = (double *)malloc(nch2 * sizeof(double));
    op->channel_t = (double *)malloc(nch2 * sizeof(double));
    op->channel_v = (double *)malloc(nch2 * sizeof(double));
    op->channel_d = (double *)malloc(nch2 * sizeof(double));
    op->channel_q = (double *)malloc(nch2 * sizeof(double));
    op->channel_s_inverse = (double *)malloc(nch2 * sizeof(double));
    op->scale_mass = (double *)calloc(mesh->n_dof * mesh->n_dof, sizeof(double));
    op->metric = (double *)calloc(dim2, sizeof(double));
    op->hamiltonian = (double *)calloc(dim2, sizeof(double));
    if (!op->mesh || !op->channel_s || !op->channel_t || !op->channel_v || !op->channel_d || !op->channel_q ||
        !op->channel_s_inverse || !op->scale_mass || !op->metric || !op->hamiltonian) {
        aim_h4_scale_operator_free(op);
        return AIM_ERR_NOMEM;
    }
    memcpy(op->channel_s, S, nch2 * sizeof(double));
    memcpy(op->channel_t, T_y, nch2 * sizeof(double));
    memcpy(op->channel_v, V_y, nch2 * sizeof(double));
    memcpy(op->channel_d, D, nch2 * sizeof(double));
    memcpy(op->channel_q, Q, nch2 * sizeof(double));
    double *schol = (double *)malloc(nch2 * sizeof(double));
    const int schol_allocated = schol != NULL;
    if (!schol || !cholesky_factor(S, n_channel, schol, NULL)) {
        free(schol);
        aim_h4_scale_operator_free(op);
        return schol_allocated ? AIM_ERR_RANGE : AIM_ERR_NOMEM;
    }
    for (size_t col = 0; col < n_channel; ++col) {
        double *v = op->channel_s_inverse + col;
        double tmp[AIM_H4_SCALE_MAX_CHANNELS];
        for (size_t i = 0; i < n_channel; ++i) tmp[i] = i == col ? 1.0 : 0.0;
        cholesky_solve_factored(schol, n_channel, tmp);
        for (size_t row = 0; row < n_channel; ++row) v[row * n_channel] = tmp[row];
    }
    /* The loop above writes columns through a strided pointer. */
    free(schol);

    const size_t ns = mesh->n_dof;
    for (size_t e = 0; e < mesh->n_elements; ++e) {
        const size_t p = (size_t)mesh->orders[e], nl = p + 1u, nl2 = nl * nl;
        double *storage = (double *)calloc(5u * nl2, sizeof(double));
        if (!storage) { aim_h4_scale_operator_free(op); return AIM_ERR_NOMEM; }
        double *mh = storage, *kh = mh + nl2, *a1h = kh + nl2, *a2h = a1h + nl2, *ch = a2h + nl2;
        const double left = mesh->edges[e], right = mesh->edges[e + 1u];
        if (!integrate_element(left, right, p, mh, kh, a1h, a2h, ch)) {
            free(storage); aim_h4_scale_operator_free(op); return AIM_ERR_CONVERGE;
        }
        const size_t base = mesh->element_start[e];
        for (size_t i = 0; i < nl; ++i) {
            const size_t gi = base + i;
            const size_t ai = mesh->full_to_active[gi];
            if (ai == SIZE_MAX) continue;
            for (size_t j = 0; j < nl; ++j) {
                const size_t gj = base + j;
                const size_t aj = mesh->full_to_active[gj];
                if (aj == SIZE_MAX) continue;
                const size_t ij = i * nl + j;
                op->scale_mass[ai * ns + aj] += mh[ij];
                for (size_t a = 0; a < n_channel; ++a)
                    for (size_t b = 0; b < n_channel; ++b) {
                        const size_t row = ai * n_channel + a, col = aj * n_channel + b;
                        const size_t ab = a * n_channel + b, ba = b * n_channel + a;
                        op->metric[row * dim + col] += mh[ij] * S[ab];
                        double hv = kh[ij] * S[ab] / (2.0 * nuclear_mass_me);
                        hv -= ch[ij] * D[ab] / (2.0 * nuclear_mass_me);
                        hv -= ch[j * nl + i] * D[ba] / (2.0 * nuclear_mass_me);
                        hv += a2h[ij] * Q[ab] / (2.0 * nuclear_mass_me);
                        hv += a2h[ij] * T_y[ab];
                        hv += a1h[ij] * (V_y[ab] + 6.0 * S[ab]);
                        op->hamiltonian[row * dim + col] += hv;
                    }
            }
        }
        free(storage);
    }
    op->quadrature_error = 0.0; /* polynomial and rational FE moments are evaluated analytically */
    double hsym = matrix_symmetry_error(op->hamiltonian, dim, 0);
    double msym = matrix_symmetry_error(op->metric, dim, 0);
    if (hsym > 5e-11 || msym > 5e-12) {
        aim_h4_scale_operator_free(op);
        return AIM_ERR_CONVERGE;
    }
    double *sl = (double *)malloc(ns * ns * sizeof(*sl));
    const int sl_allocated = sl != NULL;
    double min_pivot = 0.0;
    if (!sl || !cholesky_factor(op->scale_mass, ns, sl, &min_pivot)) {
        free(sl); aim_h4_scale_operator_free(op); return sl_allocated ? AIM_ERR_RANGE : AIM_ERR_NOMEM;
    }
    free(sl);
    if (report_out) {
        report_out->n_scale_dof = ns;
        report_out->n_channel = n_channel;
        report_out->dimension = dim;
        report_out->quadrature_error = op->quadrature_error;
        report_out->symmetry_error = fmax(hsym, msym);
        report_out->metric_cholesky_min_pivot = min_pivot;
        report_out->nuclear_mass_me = nuclear_mass_me;
        report_out->electronic_mass_me = 1.0;
        report_out->nuclear_charge_coefficient = 6.0;
        report_out->boundary = mesh->boundary;
        report_out->electronic_model = electronic_model;
    }
    *operator_out = op;
    return AIM_OK;
}

void aim_h4_scale_operator_free(aim_h4_scale_operator *op)
{
    if (!op) return;
    aim_h4_scale_mesh_free(op->mesh);
    free(op->channel_s); free(op->channel_t); free(op->channel_v); free(op->channel_d); free(op->channel_q);
    free(op->channel_s_inverse); free(op->scale_mass); free(op->metric); free(op->hamiltonian);
    free(op);
}

const aim_h4_scale_mesh *aim_h4_scale_operator_mesh(const aim_h4_scale_operator *op) { return op ? op->mesh : NULL; }
size_t aim_h4_scale_operator_dimension(const aim_h4_scale_operator *op) { return op ? op->dimension : 0; }
size_t aim_h4_scale_operator_n_channel(const aim_h4_scale_operator *op) { return op ? op->n_channel : 0; }
const double *aim_h4_scale_operator_metric(const aim_h4_scale_operator *op) { return op ? op->metric : NULL; }
const double *aim_h4_scale_operator_hamiltonian(const aim_h4_scale_operator *op) { return op ? op->hamiltonian : NULL; }

static double bilinear_real(const double *a, const double *x, size_t n)
{
    double v = 0.0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) v += x[i] * a[i * n + j] * x[j];
    return v;
}

static double complex_norm(const double *m, const double *xr, const double *xi, size_t n)
{
    double v = 0.0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            v += m[i * n + j] * (xr[i] * xr[j] + xi[i] * xi[j]);
    return v;
}

static void complex_matvec_real(const double *a, const double *xr, const double *xi,
                                size_t n, double *yr, double *yi)
{
    for (size_t i = 0; i < n; ++i) {
        double r = 0.0, im = 0.0;
        for (size_t j = 0; j < n; ++j) {
            r += a[i * n + j] * xr[j];
            im += a[i * n + j] * xi[j];
        }
        yr[i] = r;
        yi[i] = im;
    }
}

int32_t aim_h4_scale_state_metrics(const aim_h4_scale_operator *op, const double *state_re,
                                   const double *state_im, double *norm_out, double *energy_ha_out)
{
    if (norm_out) *norm_out = NAN;
    if (energy_ha_out) *energy_ha_out = NAN;
    if (!op || !state_re || !state_im || !finite_array(state_re, op->dimension) ||
        !finite_array(state_im, op->dimension)) return AIM_ERR_ARG;
    const double norm2 = complex_norm(op->metric, state_re, state_im, op->dimension);
    if (!(norm2 > 0.0) || !isfinite(norm2)) return AIM_ERR_RANGE;
    double er = 0.0;
    for (size_t i = 0; i < op->dimension; ++i)
        for (size_t j = 0; j < op->dimension; ++j)
            er += op->hamiltonian[i * op->dimension + j] *
                  (state_re[i] * state_re[j] + state_im[i] * state_im[j]);
    if (!isfinite(er)) return AIM_ERR_RANGE;
    if (norm_out) *norm_out = sqrt(norm2);
    if (energy_ha_out) *energy_ha_out = er / norm2;
    return AIM_OK;
}

static void complex_divide(double ar, double ai, double br, double bi, double *cr, double *ci)
{
    if (fabs(br) >= fabs(bi)) {
        const double r = bi / br;
        const double den = br + bi * r;
        *cr = (ar + ai * r) / den;
        *ci = (ai - ar * r) / den;
    } else {
        const double r = br / bi;
        const double den = bi + br * r;
        *cr = (ar * r + ai) / den;
        *ci = (ai * r - ar) / den;
    }
}

static int complex_lu_solve(double *ar, double *ai, double *br, double *bi, size_t n)
{
    for (size_t k = 0; k < n; ++k) {
        size_t pivot = k;
        double best = hypot(ar[k * n + k], ai[k * n + k]);
        for (size_t i = k + 1u; i < n; ++i) {
            const double v = hypot(ar[i * n + k], ai[i * n + k]);
            if (v > best) { best = v; pivot = i; }
        }
        if (!(best > DBL_MIN) || !isfinite(best)) return 0;
        if (pivot != k) {
            for (size_t j = 0; j < n; ++j) {
                double t = ar[k * n + j]; ar[k * n + j] = ar[pivot * n + j]; ar[pivot * n + j] = t;
                t = ai[k * n + j]; ai[k * n + j] = ai[pivot * n + j]; ai[pivot * n + j] = t;
            }
            double t = br[k]; br[k] = br[pivot]; br[pivot] = t;
            t = bi[k]; bi[k] = bi[pivot]; bi[pivot] = t;
        }
        const double d = hypot(ar[k * n + k], ai[k * n + k]);
        if (!(d > DBL_MIN)) return 0;
        for (size_t i = k + 1u; i < n; ++i) {
            double fr = 0.0, fi = 0.0;
            complex_divide(ar[i * n + k], ai[i * n + k], ar[k * n + k], ai[k * n + k], &fr, &fi);
            ar[i * n + k] = 0.0;
            ai[i * n + k] = 0.0;
            for (size_t j = k + 1u; j < n; ++j) {
                const double xr = fr * ar[k * n + j] - fi * ai[k * n + j];
                const double xi = fr * ai[k * n + j] + fi * ar[k * n + j];
                ar[i * n + j] -= xr;
                ai[i * n + j] -= xi;
            }
            const double xr = fr * br[k] - fi * bi[k];
            const double xi = fr * bi[k] + fi * br[k];
            br[i] -= xr;
            bi[i] -= xi;
        }
    }
    for (size_t ii = n; ii-- > 0;) {
        double sr = br[ii], si = bi[ii];
        for (size_t j = ii + 1u; j < n; ++j) {
            sr -= ar[ii * n + j] * br[j] - ai[ii * n + j] * bi[j];
            si -= ar[ii * n + j] * bi[j] + ai[ii * n + j] * br[j];
        }
        complex_divide(sr, si, ar[ii * n + ii], ai[ii * n + ii], &br[ii], &bi[ii]);
        if (!isfinite(br[ii]) || !isfinite(bi[ii])) return 0;
    }
    return 1;
}

int32_t aim_h4_scale_cayley_step(const aim_h4_scale_operator *op, int32_t mode,
                                 double step_au, double energy_shift_ha,
                                 const double *state_re, const double *state_im,
                                 double *next_re, double *next_im)
{
    if (!op || !state_re || !state_im || !next_re || !next_im || !(step_au > 0.0) || !isfinite(step_au) ||
        (mode != AIM_H4_SCALE_REAL_TIME && mode != AIM_H4_SCALE_IMAGINARY_TIME) ||
        !finite_array(state_re, op->dimension) || !finite_array(state_im, op->dimension)) return AIM_ERR_ARG;
    const size_t n = op->dimension;
    size_t nn = 0;
    if (!checked_product(n, n, &nn)) return AIM_ERR_RANGE;
    double *ar = (double *)malloc(nn * sizeof(*ar)), *ai = (double *)calloc(nn, sizeof(*ai));
    double *br = (double *)malloc(n * sizeof(*br)), *bi = (double *)malloc(n * sizeof(*bi));
    double *mr = (double *)malloc(n * sizeof(*mr)), *mi = (double *)malloc(n * sizeof(*mi));
    double *hr = (double *)malloc(n * sizeof(*hr)), *hi = (double *)malloc(n * sizeof(*hi));
    if (!ar || !ai || !br || !bi || !mr || !mi || !hr || !hi) {
        free(ar); free(ai); free(br); free(bi); free(mr); free(mi); free(hr); free(hi);
        return AIM_ERR_NOMEM;
    }
    double shift = energy_shift_ha;
    if (mode == AIM_H4_SCALE_IMAGINARY_TIME && !isfinite(shift)) {
        const int32_t rc = aim_h4_scale_state_metrics(op, state_re, state_im, NULL, &shift);
        if (rc != AIM_OK) { free(ar); free(ai); free(br); free(bi); free(mr); free(mi); free(hr); free(hi); return rc; }
    }
    complex_matvec_real(op->metric, state_re, state_im, n, mr, mi);
    complex_matvec_real(op->hamiltonian, state_re, state_im, n, hr, hi);
    if (mode == AIM_H4_SCALE_REAL_TIME) {
        const double half = 0.5 * step_au;
        for (size_t i = 0; i < n; ++i) {
            br[i] = mr[i] + half * hi[i];
            bi[i] = mi[i] - half * hr[i];
        }
        for (size_t i = 0; i < nn; ++i) {
            ar[i] = op->metric[i];
            ai[i] = half * op->hamiltonian[i];
        }
    } else {
        const double half = 0.5 * step_au;
        for (size_t i = 0; i < n; ++i) {
            const double sr = hr[i] - shift * mr[i], si = hi[i] - shift * mi[i];
            br[i] = mr[i] - half * sr;
            bi[i] = mi[i] - half * si;
        }
        for (size_t i = 0; i < nn; ++i) ar[i] = op->metric[i] + half * (op->hamiltonian[i] - shift * op->metric[i]);
    }
    const int ok = complex_lu_solve(ar, ai, br, bi, n);
    if (ok) {
        memcpy(next_re, br, n * sizeof(*br));
        memcpy(next_im, bi, n * sizeof(*bi));
    }
    free(ar); free(ai); free(br); free(bi); free(mr); free(mi); free(hr); free(hi);
    return ok ? AIM_OK : AIM_ERR_CONVERGE;
}

int32_t aim_h4_scale_time_derivative(const aim_h4_scale_operator *op, int32_t mode,
                                     double energy_shift_ha, const double *state_re,
                                     const double *state_im, double *derivative_re,
                                     double *derivative_im)
{
    if (!op || !state_re || !state_im || !derivative_re || !derivative_im ||
        (mode != AIM_H4_SCALE_REAL_TIME && mode != AIM_H4_SCALE_IMAGINARY_TIME) ||
        (mode == AIM_H4_SCALE_IMAGINARY_TIME && !isfinite(energy_shift_ha)) ||
        !finite_array(state_re, op->dimension) || !finite_array(state_im, op->dimension)) return AIM_ERR_ARG;
    const size_t n = op->dimension;
    double *work = (double *)malloc(6u * n * sizeof(*work));
    if (!work) return AIM_ERR_NOMEM;
    double *hr = work, *hi = hr + n, *mr = hi + n, *mi = mr + n, *rr = mi + n, *ri = rr + n;
    complex_matvec_real(op->hamiltonian, state_re, state_im, n, hr, hi);
    if (mode == AIM_H4_SCALE_REAL_TIME) {
        for (size_t i = 0; i < n; ++i) { rr[i] = hi[i]; ri[i] = -hr[i]; }
    } else {
        complex_matvec_real(op->metric, state_re, state_im, n, mr, mi);
        for (size_t i = 0; i < n; ++i) {
            rr[i] = -hr[i] + energy_shift_ha * mr[i];
            ri[i] = -hi[i] + energy_shift_ha * mi[i];
        }
    }
    const int okr = solve_spd(op->metric, n, rr);
    const int oki = solve_spd(op->metric, n, ri);
    if (okr && oki) {
        memcpy(derivative_re, rr, n * sizeof(*rr));
        memcpy(derivative_im, ri, n * sizeof(*ri));
    }
    free(work);
    return okr && oki ? AIM_OK : AIM_ERR_RANGE;
}

static void scale_complex_state(double *r, double *i, size_t n, double target_norm, const double *metric)
{
    const double norm = sqrt(complex_norm(metric, r, i, n));
    if (norm > 0.0) {
        const double fac = target_norm / norm;
        for (size_t k = 0; k < n; ++k) { r[k] *= fac; i[k] *= fac; }
    }
}

static double difference_metric_norm(const double *metric, const double *ar, const double *ai,
                                     const double *br, const double *bi, size_t n)
{
    double v = 0.0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            v += metric[i * n + j] * ((ar[i] - br[i]) * (ar[j] - br[j]) + (ai[i] - bi[i]) * (ai[j] - bi[j]));
    return sqrt(fmax(0.0, v));
}

int32_t aim_h4_scale_propagate(const aim_h4_scale_operator *op,
                               const aim_h4_scale_propagation_options *options,
                               double *state_re, double *state_im,
                               aim_h4_scale_propagation_report *report_out)
{
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (!op || !options || !state_re || !state_im ||
        (options->mode != AIM_H4_SCALE_REAL_TIME && options->mode != AIM_H4_SCALE_IMAGINARY_TIME) ||
        !(options->final_time_au >= 0.0) || !(options->initial_step_au > 0.0) ||
        !(options->min_step_au > 0.0) || !(options->max_step_au >= options->initial_step_au) ||
        options->min_step_au > options->initial_step_au || options->absolute_state_tolerance < 0.0 ||
        options->relative_state_tolerance <= 0.0 || options->max_accepted_steps < 1 ||
        options->max_rejected_steps < 0) return AIM_ERR_ARG;
    const size_t n = op->dimension;
    size_t bytes = 0;
    if (!checked_product(6u * n, sizeof(double), &bytes)) return AIM_ERR_RANGE;
    double *work = (double *)malloc(bytes);
    if (!work) return AIM_ERR_NOMEM;
    double *fr = work, *fi = fr + n, *h1r = fi + n, *h1i = h1r + n, *h2r = h1i + n, *h2i = h2r + n;
    double initial_norm = 0.0, initial_energy = 0.0;
    int32_t rc = aim_h4_scale_state_metrics(op, state_re, state_im, &initial_norm, &initial_energy);
    if (rc != AIM_OK) { free(work); return rc; }
    double shift = options->imaginary_energy_shift_ha;
    if (options->mode == AIM_H4_SCALE_IMAGINARY_TIME && !isfinite(shift)) shift = initial_energy;
    double t = 0.0, dt = fmin(options->initial_step_au, options->max_step_au);
    double maxerr = 0.0, maxdrift = 0.0;
    int32_t accepted = 0, rejected = 0;
    while (t < options->final_time_au) {
        if (accepted >= options->max_accepted_steps || rejected > options->max_rejected_steps) {
            free(work); return AIM_ERR_CONVERGE;
        }
        dt = fmin(dt, options->final_time_au - t);
        const double norm_before = sqrt(complex_norm(op->metric, state_re, state_im, n));
        double energy_before = 0.0;
        (void)aim_h4_scale_state_metrics(op, state_re, state_im, NULL, &energy_before);
        rc = aim_h4_scale_cayley_step(op, options->mode, dt, shift, state_re, state_im, fr, fi);
        if (rc != AIM_OK) { free(work); return rc; }
        rc = aim_h4_scale_cayley_step(op, options->mode, 0.5 * dt, shift, state_re, state_im, h1r, h1i);
        if (rc != AIM_OK) { free(work); return rc; }
        if (options->mode == AIM_H4_SCALE_IMAGINARY_TIME) scale_complex_state(h1r, h1i, n, initial_norm, op->metric);
        rc = aim_h4_scale_cayley_step(op, options->mode, 0.5 * dt, shift, h1r, h1i, h2r, h2i);
        if (rc != AIM_OK) { free(work); return rc; }
        if (options->mode == AIM_H4_SCALE_IMAGINARY_TIME) {
            scale_complex_state(fr, fi, n, initial_norm, op->metric);
            scale_complex_state(h2r, h2i, n, initial_norm, op->metric);
        }
        const double err = difference_metric_norm(op->metric, fr, fi, h2r, h2i, n) / fmax(initial_norm, DBL_MIN);
        double energy_after = 0.0;
        (void)aim_h4_scale_state_metrics(op, h2r, h2i, NULL, &energy_after);
        const double tol = options->absolute_state_tolerance + options->relative_state_tolerance;
        const double imag_rise = options->mode == AIM_H4_SCALE_IMAGINARY_TIME
                                     ? energy_after - energy_before - 128.0 * DBL_EPSILON * fmax(1.0, fabs(energy_before))
                                     : -1.0;
        maxerr = fmax(maxerr, err);
        if (err <= tol && imag_rise <= 0.0) {
            memcpy(state_re, h2r, n * sizeof(*state_re));
            memcpy(state_im, h2i, n * sizeof(*state_im));
            ++accepted;
            t += dt;
            if (options->mode == AIM_H4_SCALE_REAL_TIME) maxdrift = fmax(maxdrift, fabs(energy_after - initial_energy));
            const double factor = err > DBL_MIN ? fmin(2.0, fmax(0.2, 0.9 * cbrt(tol / err))) : 2.0;
            dt = fmin(options->max_step_au, fmax(options->min_step_au, dt * factor));
        } else {
            ++rejected;
            const double factor = err > tol && err > 0.0 ? fmin(0.8, fmax(0.2, 0.8 * cbrt(tol / err))) : 0.5;
            dt *= factor;
            if (dt < options->min_step_au * (1.0 - 8.0 * DBL_EPSILON)) { free(work); return AIM_ERR_CONVERGE; }
        }
        (void)norm_before;
    }
    double final_norm = 0.0, final_energy = 0.0;
    rc = aim_h4_scale_state_metrics(op, state_re, state_im, &final_norm, &final_energy);
    if (report_out) {
        report_out->accepted_steps = accepted;
        report_out->rejected_steps = rejected;
        report_out->reached_time_au = t;
        report_out->max_step_error = maxerr;
        report_out->initial_norm = initial_norm;
        report_out->final_norm = final_norm;
        report_out->initial_energy_ha = initial_energy;
        report_out->final_energy_ha = final_energy;
        report_out->max_real_time_energy_drift_ha = maxdrift;
    }
    free(work);
    return rc;
}

static size_t active_local_index(const aim_h4_scale_mesh *mesh, size_t e, size_t local)
{
    return mesh->full_to_active[mesh->element_start[e] + local];
}

static void local_value(const aim_h4_scale_operator *op, size_t e, const double *state_re,
                        const double *state_im, double x, double *f_re, double *f_im,
                        double *d_re, double *d_im, double *dd_re, double *dd_im)
{
    const size_t p = (size_t)op->mesh->orders[e], nl = p + 1u, nc = op->n_channel;
    double n[AIM_H4_SCALE_MAX_ORDER + 1], d[AIM_H4_SCALE_MAX_ORDER + 1], dd[AIM_H4_SCALE_MAX_ORDER + 1];
    basis_at_x(p, x, n, d, dd);
    const double fac = 2.0 / (op->mesh->edges[e + 1u] - op->mesh->edges[e]);
    for (size_t a = 0; a < nc; ++a) {
        double vr = 0.0, vi = 0.0, dr = 0.0, di = 0.0, ddr = 0.0, ddi = 0.0;
        for (size_t j = 0; j < nl; ++j) {
            const size_t si = active_local_index(op->mesh, e, j);
            if (si == SIZE_MAX) continue;
            const size_t k = si * nc + a;
            vr += n[j] * state_re[k];
            vi += n[j] * state_im[k];
            dr += fac * d[j] * state_re[k];
            di += fac * d[j] * state_im[k];
            ddr += fac * fac * dd[j] * state_re[k];
            ddi += fac * fac * dd[j] * state_im[k];
        }
        f_re[a] = vr; f_im[a] = vi; d_re[a] = dr; d_im[a] = di; dd_re[a] = ddr; dd_im[a] = ddi;
    }
}

static void local_derivative_endpoint(const aim_h4_scale_operator *op, size_t e, int right,
                                      const double *state_re, const double *state_im,
                                      double *d_re, double *d_im)
{
    const size_t p = (size_t)op->mesh->orders[e], nl = p + 1u, nc = op->n_channel;
    const size_t at = right ? p : 0u;
    double d[AIM_H4_SCALE_MAX_ORDER + 1];
    basis_derivative_at_node(p, at, d);
    const double fac = 2.0 / (op->mesh->edges[e + 1u] - op->mesh->edges[e]);
    for (size_t a = 0; a < nc; ++a) {
        double vr = 0.0, vi = 0.0;
        for (size_t j = 0; j < nl; ++j) {
            const size_t si = active_local_index(op->mesh, e, j);
            if (si == SIZE_MAX) continue;
            const size_t k = si * nc + a;
            vr += fac * d[j] * state_re[k];
            vi += fac * d[j] * state_im[k];
        }
        d_re[a] = vr;
        d_im[a] = vi;
    }
}

static double channel_metric_squared(const double *s, const double *x, const double *inv_s, size_t n)
{
    double v = 0.0;
    (void)s;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) v += x[i] * inv_s[i * n + j] * x[j];
    return v;
}

static void channel_flux(const aim_h4_scale_operator *op, double a,
                         const double *f_re, const double *f_im,
                         const double *d_re, const double *d_im,
                         double *flux_re, double *flux_im)
{
    const size_t n = op->n_channel;
    for (size_t i = 0; i < n; ++i) {
        double sr = 0.0, si = 0.0, dr = 0.0, di = 0.0;
        for (size_t j = 0; j < n; ++j) {
            sr += op->channel_s[i * n + j] * d_re[j];
            si += op->channel_s[i * n + j] * d_im[j];
            dr += op->channel_d[i * n + j] * f_re[j];
            di += op->channel_d[i * n + j] * f_im[j];
        }
        flux_re[i] = sr - dr / a;
        flux_im[i] = si - di / a;
    }
}

typedef struct aim_h4_scale_integrand_context {
    const aim_h4_scale_operator *op;
    size_t element;
    int32_t mode;
    double energy_shift;
    const double *state_re;
    const double *state_im;
    const double *derivative_re;
    const double *derivative_im;
} aim_h4_scale_integrand_context;

static int32_t scale_residual_integrand(double a, double *out, void *user)
{
    const aim_h4_scale_integrand_context *ctx = (const aim_h4_scale_integrand_context *)user;
    const aim_h4_scale_operator *op = ctx->op;
    const size_t nc = op->n_channel, e = ctx->element;
    const double left = op->mesh->edges[e], right = op->mesh->edges[e + 1u];
    const double x = 2.0 * (a - 0.5 * (left + right)) / (right - left);
    double fr[AIM_H4_SCALE_MAX_CHANNELS], fi[AIM_H4_SCALE_MAX_CHANNELS];
    double dfr[AIM_H4_SCALE_MAX_CHANNELS], dfi[AIM_H4_SCALE_MAX_CHANNELS];
    double ddfr[AIM_H4_SCALE_MAX_CHANNELS], ddfi[AIM_H4_SCALE_MAX_CHANNELS];
    double tr[AIM_H4_SCALE_MAX_CHANNELS], ti[AIM_H4_SCALE_MAX_CHANNELS];
    double dtr[AIM_H4_SCALE_MAX_CHANNELS], dti[AIM_H4_SCALE_MAX_CHANNELS];
    double ddtr[AIM_H4_SCALE_MAX_CHANNELS], ddti[AIM_H4_SCALE_MAX_CHANNELS];
    local_value(op, e, ctx->state_re, ctx->state_im, x, fr, fi, dfr, dfi, ddfr, ddfi);
    local_value(op, e, ctx->derivative_re, ctx->derivative_im, x, tr, ti, dtr, dti, ddtr, ddti);
    double residual_re[AIM_H4_SCALE_MAX_CHANNELS], residual_im[AIM_H4_SCALE_MAX_CHANNELS];
    for (size_t i = 0; i < nc; ++i) {
        double sddr = 0.0, sddi = 0.0, dmr = 0.0, dmi = 0.0, qmr = 0.0, qmi = 0.0;
        double tmr = 0.0, tmi = 0.0, vmr = 0.0, vmi = 0.0, drr = 0.0, dri = 0.0;
        double sfr = 0.0, sfi = 0.0;
        for (size_t j = 0; j < nc; ++j) {
            const size_t ij = i * nc + j, ji = j * nc + i;
            sddr += op->channel_s[ij] * ddfr[j];
            sddi += op->channel_s[ij] * ddfi[j];
            dmr += (op->channel_d[ij] - op->channel_d[ji]) * dfr[j];
            dmi += (op->channel_d[ij] - op->channel_d[ji]) * dfi[j];
            qmr += (op->channel_q[ij] - op->channel_d[ij]) * fr[j];
            qmi += (op->channel_q[ij] - op->channel_d[ij]) * fi[j];
            tmr += op->channel_t[ij] * fr[j];
            tmi += op->channel_t[ij] * fi[j];
            vmr += (op->channel_v[ij] + 6.0 * op->channel_s[ij]) * fr[j];
            vmi += (op->channel_v[ij] + 6.0 * op->channel_s[ij]) * fi[j];
            drr += op->channel_s[ij] * tr[j];
            dri += op->channel_s[ij] * ti[j];
            sfr += op->channel_s[ij] * fr[j];
            sfi += op->channel_s[ij] * fi[j];
        }
        const double fac = 1.0 / (2.0 * op->nuclear_mass_me);
        const double lr = fac * (-sddr + dmr / a + qmr / (a * a)) + tmr / (a * a) + vmr / a;
        const double li = fac * (-sddi + dmi / a + qmi / (a * a)) + tmi / (a * a) + vmi / a;
        if (ctx->mode == AIM_H4_SCALE_REAL_TIME) {
            residual_re[i] = lr + dri;
            residual_im[i] = li - drr;
        } else {
            residual_re[i] = lr + drr - ctx->energy_shift * sfr;
            residual_im[i] = li + dri - ctx->energy_shift * sfi;
        }
    }
    double residual = 0.0, population = 0.0;
    for (size_t i = 0; i < nc; ++i)
        for (size_t j = 0; j < nc; ++j) {
            const double sij = op->channel_s[i * nc + j];
            residual += residual_re[i] * op->channel_s_inverse[i * nc + j] * residual_re[j] +
                        residual_im[i] * op->channel_s_inverse[i * nc + j] * residual_im[j];
            population += sij * (fr[i] * fr[j] + fi[i] * fi[j]);
        }
    if (!isfinite(residual) || !isfinite(population)) return AIM_ERR_RANGE;
    out[0] = fmax(0.0, residual);
    out[1] = fmax(0.0, population);
    return AIM_OK;
}

static double modal_tail_ratio(const aim_h4_scale_operator *op, size_t e,
                               const double *state_re, const double *state_im)
{
    const size_t p = (size_t)op->mesh->orders[e], nc = op->n_channel, nl = p + 1u;
    if (p < 2) return 0.0;
    double cre[(AIM_H4_SCALE_MAX_ORDER + 1) * AIM_H4_SCALE_MAX_CHANNELS];
    double cim[(AIM_H4_SCALE_MAX_ORDER + 1) * AIM_H4_SCALE_MAX_CHANNELS];
    memset(cre, 0, sizeof(cre));
    memset(cim, 0, sizeof(cim));
    const double pi = acos(-1.0);
    for (size_t k = 0; k <= p; ++k)
        for (size_t a = 0; a < nc; ++a) {
            double sr = 0.0, si = 0.0;
            for (size_t j = 0; j <= p; ++j) {
                const size_t si0 = active_local_index(op->mesh, e, j);
                if (si0 == SIZE_MAX) continue;
                const size_t index = si0 * nc + a;
                double endpoint = (j == 0 || j == p) ? 0.5 : 1.0;
                const double c = cos(pi * (double)(j * k) / (double)p);
                sr += endpoint * state_re[index] * c;
                si += endpoint * state_im[index] * c;
            }
            const double fac = 2.0 / (double)p;
            const double endpoint_scale = (k == 0 || k == p) ? 0.5 : 1.0;
            cre[k * nc + a] = endpoint_scale * fac * sr;
            cim[k * nc + a] = endpoint_scale * fac * si;
        }
    double total = 0.0, tail = 0.0;
    for (size_t k = 0; k <= p; ++k) {
        const double er = bilinear_real(op->channel_s, cre + k * nc, nc);
        const double ei = bilinear_real(op->channel_s, cim + k * nc, nc);
        const double v = fmax(0.0, er + ei);
        total += v;
        if (k + 2u >= nl) tail += v;
    }
    return sqrt(tail / fmax(total, DBL_MIN));
}

int32_t aim_h4_scale_estimate_error(const aim_h4_scale_operator *op, int32_t mode,
                                    double energy_shift_ha, const double *state_re,
                                    const double *state_im, const double *time_derivative_re,
                                    const double *time_derivative_im,
                                    double *element_error, double *modal_tail,
                                    aim_h4_scale_error_report *report_out)
{
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (!op || !state_re || !state_im || !time_derivative_re || !time_derivative_im ||
        !element_error || !modal_tail || (mode != AIM_H4_SCALE_REAL_TIME && mode != AIM_H4_SCALE_IMAGINARY_TIME) ||
        !finite_array(state_re, op->dimension) || !finite_array(state_im, op->dimension) ||
        !finite_array(time_derivative_re, op->dimension) || !finite_array(time_derivative_im, op->dimension) ||
        (mode == AIM_H4_SCALE_IMAGINARY_TIME && !isfinite(energy_shift_ha))) return AIM_ERR_ARG;
    const size_t ne = op->mesh->n_elements, nc = op->n_channel;
    double total_norm = 0.0, energy = 0.0;
    if (aim_h4_scale_state_metrics(op, state_re, state_im, &total_norm, &energy) != AIM_OK) return AIM_ERR_RANGE;
    memset(element_error, 0, ne * sizeof(*element_error));
    for (size_t e = 0; e < ne; ++e) modal_tail[e] = modal_tail_ratio(op, e, state_re, state_im);
    double *work = (double *)calloc(12u * nc, sizeof(double));
    if (!work) return AIM_ERR_NOMEM;
    double *fLr = work, *fLi = fLr + nc, *dLr = fLi + nc, *dLi = dLr + nc;
    double *fRr = dLi + nc, *fRi = fRr + nc, *dRr = fRi + nc, *dRi = dRr + nc;
    double *fluxLr = dRi + nc, *fluxLi = fluxLr + nc, *fluxRr = fluxLi + nc, *fluxRi = fluxRr + nc;
    double maxerr = 0.0, quaderr = 0.0;
    for (size_t e = 0; e < ne; ++e) {
        const size_t p = (size_t)op->mesh->orders[e];
        double splits[AIM_H4_SCALE_MAX_ORDER];
        const double left = op->mesh->edges[e], right = op->mesh->edges[e + 1u];
        const double half = 0.5 * (right - left), center = 0.5 * (right + left);
        for (size_t j = 1; j < p; ++j) splits[j - 1u] = center + half * cheb_node(j, p);
        aim_h4_scale_integrand_context ictx = {op, e, mode, energy_shift_ha, state_re, state_im,
                                               time_derivative_re, time_derivative_im};
        const aim_quad_1d_opts qopts = {1e-13 * total_norm * total_norm, 1e-9, 512, 20,
                                         1, (int32_t)(p - 1u), splits};
        double integral[2] = {0.0, 0.0};
        aim_quad_1d_report qreport = {0};
        const int32_t qrc = aim_quad_1d_vec(NULL, op->mesh->edges[e], op->mesh->edges[e + 1u], 2,
                                             scale_residual_integrand, &ictx, &qopts, integral, &qreport);
        if (qrc != AIM_OK || qreport.unconverged) {
            aim_error_detail_set("scaled H4 residual quadrature failed on element %d (status %d, unconverged %d, panels %d, error %.9g, residual integral %.9g)",
                                 (int)e, (int)qrc, (int)qreport.unconverged, (int)qreport.n_panels,
                                 qreport.err_est, integral[0]);
            free(work);
            return qrc == AIM_OK ? AIM_ERR_CONVERGE : qrc;
        }
        quaderr += qreport.err_est / fmax(1.0, fmax(fabs(integral[0]), fabs(integral[1])));
        const double h = op->mesh->edges[e + 1u] - op->mesh->edges[e];
        const double scale = h / (double)(p + 1u);
        element_error[e] = scale * sqrt(fmax(0.0, integral[0]));
    }
    /* Endpoint flux jumps are the interface part of the residual estimator. */
    for (size_t e = 0; e + 1u < ne; ++e) {
        const size_t left_node = active_local_index(op->mesh, e, (size_t)op->mesh->orders[e]);
        const size_t right_node = active_local_index(op->mesh, e + 1u, 0u);
        if (left_node == SIZE_MAX || right_node == SIZE_MAX) continue;
        for (size_t c = 0; c < nc; ++c) {
            fLr[c] = state_re[left_node * nc + c]; fLi[c] = state_im[left_node * nc + c];
            fRr[c] = state_re[right_node * nc + c]; fRi[c] = state_im[right_node * nc + c];
        }
        local_derivative_endpoint(op, e, 1, state_re, state_im, dLr, dLi);
        local_derivative_endpoint(op, e + 1u, 0, state_re, state_im, dRr, dRi);
        const double a = op->mesh->edges[e + 1u];
        channel_flux(op, a, fLr, fLi, dLr, dLi, fluxLr, fluxLi);
        channel_flux(op, a, fRr, fRi, dRr, dRi, fluxRr, fluxRi);
        for (size_t i = 0; i < nc; ++i) { fluxLr[i] -= fluxRr[i]; fluxLi[i] -= fluxRi[i]; }
        const double jump2 = channel_metric_squared(op->channel_s, fluxLr, op->channel_s_inverse, nc) +
                             channel_metric_squared(op->channel_s, fluxLi, op->channel_s_inverse, nc);
        const double hbar = 0.5 * ((op->mesh->edges[e + 1u] - op->mesh->edges[e]) +
                                   (op->mesh->edges[e + 2u] - op->mesh->edges[e + 1u]));
        const double add = sqrt(fmax(0.0, hbar * jump2));
        element_error[e] = hypot(element_error[e], add);
        element_error[e + 1u] = hypot(element_error[e + 1u], add);
    }
    /* Integrate the two edge-element populations with a separate polynomial-exact rule. */
    double left_pop = 0.0, right_pop = 0.0;
    for (size_t edge = 0; edge < 2u; ++edge) {
        const size_t e = edge == 0 ? 0 : ne - 1u;
        const size_t p = (size_t)op->mesh->orders[e];
        double splits[AIM_H4_SCALE_MAX_ORDER];
        const double left = op->mesh->edges[e], right = op->mesh->edges[e + 1u];
        const double half = 0.5 * (right - left), center = 0.5 * (right + left);
        for (size_t j = 1; j < p; ++j) splits[j - 1u] = center + half * cheb_node(j, p);
        aim_h4_scale_integrand_context ictx = {op, e, mode, energy_shift_ha, state_re, state_im,
                                               time_derivative_re, time_derivative_im};
        const aim_quad_1d_opts qopts = {1e-13 * total_norm * total_norm, 1e-9, 512, 20,
                                         1, (int32_t)(p - 1u), splits};
        double integral[2] = {0.0, 0.0};
        aim_quad_1d_report qreport = {0};
        const int32_t qrc = aim_quad_1d_vec(NULL, op->mesh->edges[e], op->mesh->edges[e + 1u], 2,
                                             scale_residual_integrand, &ictx, &qopts, integral, &qreport);
        if (qrc != AIM_OK || qreport.unconverged) {
            aim_error_detail_set("scaled H4 edge-population quadrature failed on element %d (status %d, unconverged %d, panels %d, error %.9g, population integral %.9g)",
                                 (int)e, (int)qrc, (int)qreport.unconverged, (int)qreport.n_panels,
                                 qreport.err_est, integral[1]);
            free(work);
            return qrc == AIM_OK ? AIM_ERR_CONVERGE : qrc;
        }
        quaderr += qreport.err_est / fmax(1.0, fmax(fabs(integral[0]), fabs(integral[1])));
        if (edge == 0) left_pop = integral[1];
        else right_pop = integral[1];
    }
    for (size_t e = 0; e < ne; ++e) maxerr = fmax(maxerr, element_error[e]);
    if (report_out) {
        report_out->n_elements = ne;
        report_out->element_error = element_error;
        report_out->modal_tail_ratio = modal_tail;
        report_out->left_boundary_population = left_pop / fmax(total_norm * total_norm, DBL_MIN);
        report_out->right_boundary_population = right_pop / fmax(total_norm * total_norm, DBL_MIN);
        report_out->total_norm = total_norm;
        report_out->energy_ha = energy;
        report_out->max_residual = maxerr;
        report_out->quadrature_error_estimate = quaderr;
    }
    free(work);
    return AIM_OK;
}

int32_t aim_h4_scale_refine_mesh(const aim_h4_scale_mesh *mesh,
                                 const aim_h4_scale_error_report *error,
                                 const aim_h4_scale_refine_options *options,
                                 aim_h4_scale_mesh **refined_out,
                                 aim_h4_scale_refine_report *report_out)
{
    if (refined_out) *refined_out = NULL;
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (!mesh || !error || !options || !refined_out || !report_out || error->n_elements != mesh->n_elements ||
        !error->element_error || !error->modal_tail_ratio || !(options->element_error_tolerance > 0.0) ||
        !(options->boundary_population_tolerance > 0.0) || !(options->smooth_modal_tail_threshold >= 0.0) ||
        !(options->domain_extension_factor > 0.0) || options->max_order < 1 ||
        options->max_order > AIM_H4_SCALE_MAX_ORDER || options->max_elements < mesh->n_elements ||
        options->max_scale_dof < mesh->n_dof) return AIM_ERR_ARG;
    const int extend_left = error->left_boundary_population > options->boundary_population_tolerance;
    const int extend_right = error->right_boundary_population > options->boundary_population_tolerance;
    size_t split_count = 0, p_count = 0;
    int *action = (int *)calloc(mesh->n_elements, sizeof(*action));
    if (!action) return AIM_ERR_NOMEM;
    for (size_t e = 0; e < mesh->n_elements; ++e) {
        if (!(error->element_error[e] >= 0.0) || !isfinite(error->element_error[e]) ||
            !(error->modal_tail_ratio[e] >= 0.0) || !isfinite(error->modal_tail_ratio[e])) {
            free(action); return AIM_ERR_ARG;
        }
        if (error->element_error[e] <= options->element_error_tolerance) continue;
        if (error->modal_tail_ratio[e] <= options->smooth_modal_tail_threshold && mesh->orders[e] < options->max_order) {
            action[e] = 1;
            ++p_count;
        } else {
            action[e] = 2;
            ++split_count;
        }
    }
    size_t new_ne = mesh->n_elements + split_count + (size_t)extend_left + (size_t)extend_right;
    if (new_ne > options->max_elements || new_ne > AIM_H4_SCALE_MAX_ELEMENTS) { free(action); return AIM_ERR_RANGE; }
    if (!split_count && !p_count && !extend_left && !extend_right) {
        *refined_out = aim_h4_scale_mesh_clone(mesh);
        if (!*refined_out) { free(action); return AIM_ERR_NOMEM; }
        free(action);
        return AIM_OK;
    }
    double *edges = (double *)malloc((new_ne + 1u) * sizeof(*edges));
    int32_t *orders = (int32_t *)malloc(new_ne * sizeof(*orders));
    if (!edges || !orders) { free(edges); free(orders); free(action); return AIM_ERR_NOMEM; }
    size_t pos = 0, eout = 0;
    if (extend_left) {
        const double h0 = mesh->edges[1] - mesh->edges[0];
        const double ext = fmin(options->domain_extension_factor * h0, 0.5 * mesh->edges[0]);
        if (!(ext > 0.0)) { free(edges); free(orders); free(action); return AIM_ERR_RANGE; }
        edges[pos++] = mesh->edges[0] - ext;
        orders[eout++] = mesh->orders[0];
    }
    if (pos == 0) edges[pos++] = mesh->edges[0];
    for (size_t e = 0; e < mesh->n_elements; ++e) {
        const double l = mesh->edges[e], r = mesh->edges[e + 1u];
        const int32_t p = mesh->orders[e] + (action[e] == 1 ? 1 : 0);
        if (action[e] == 2) {
            const double mid = 0.5 * (l + r);
            edges[pos++] = mid; orders[eout++] = p;
            edges[pos++] = r; orders[eout++] = p;
        } else {
            edges[pos++] = r; orders[eout++] = p;
        }
    }
    if (extend_right) {
        const double hlast = mesh->edges[mesh->n_elements] - mesh->edges[mesh->n_elements - 1u];
        edges[pos++] = mesh->edges[mesh->n_elements] + options->domain_extension_factor * hlast;
        orders[eout++] = mesh->orders[mesh->n_elements - 1u];
    }
    free(action);
    if (pos != new_ne + 1u || eout != new_ne) { free(edges); free(orders); return AIM_ERR_RANGE; }
    int32_t rc = aim_h4_scale_mesh_create(edges, orders, new_ne, mesh->boundary, refined_out);
    free(edges); free(orders);
    if (rc != AIM_OK) return rc;
    if ((*refined_out)->n_dof > options->max_scale_dof) {
        aim_h4_scale_mesh_free(*refined_out); *refined_out = NULL; return AIM_ERR_RANGE;
    }
    report_out->h_refinements = split_count;
    report_out->p_refinements = p_count;
    report_out->extended_left = extend_left;
    report_out->extended_right = extend_right;
    report_out->changed = 1;
    return AIM_OK;
}

int32_t aim_h4_scale_initial_gaussian(const aim_h4_scale_operator *op, double a0, double sigma,
                                      const double *channel_re, const double *channel_im,
                                      double *state_re, double *state_im, double *norm_out)
{
    if (norm_out) *norm_out = NAN;
    if (!op || !channel_re || !channel_im || !state_re || !state_im || !(a0 > 0.0) ||
        !(sigma > 0.0) || !isfinite(a0) || !isfinite(sigma) ||
        !finite_array(channel_re, op->n_channel) || !finite_array(channel_im, op->n_channel)) return AIM_ERR_ARG;
    const size_t nc = op->n_channel;
    for (size_t e = 0; e < op->mesh->n_elements; ++e) {
        const size_t p = (size_t)op->mesh->orders[e];
        const double left = op->mesh->edges[e], right = op->mesh->edges[e + 1u];
        const double half = 0.5 * (right - left);
        const size_t base = op->mesh->element_start[e];
        for (size_t j = 0; j <= p; ++j) {
            const size_t full = base + j, active = op->mesh->full_to_active[full];
            if (active == SIZE_MAX) continue;
            const double a = left + half * (cheb_node(j, p) + 1.0);
            const double x = (a - a0) / sigma;
            const double envelope = exp(-0.5 * x * x);
            for (size_t c = 0; c < nc; ++c) {
                state_re[active * nc + c] = envelope * channel_re[c];
                state_im[active * nc + c] = envelope * channel_im[c];
            }
        }
    }
    double norm = 0.0;
    if (aim_h4_scale_state_metrics(op, state_re, state_im, &norm, NULL) != AIM_OK) return AIM_ERR_RANGE;
    for (size_t i = 0; i < op->dimension; ++i) { state_re[i] /= norm; state_im[i] /= norm; }
    if (norm_out) *norm_out = 1.0;
    return AIM_OK;
}

static double binomial_small(size_t n, size_t k)
{
    if (k > n) return 0.0;
    if (k > n - k) k = n - k;
    double v = 1.0;
    for (size_t i = 1; i <= k; ++i) v *= (double)(n - k + i) / (double)i;
    return v;
}

static void polynomial_affine_compose(const double *source, size_t degree,
                                      double alpha, double beta, double *out)
{
    for (size_t k = 0; k <= degree; ++k) out[k] = 0.0;
    for (size_t j = 0; j <= degree; ++j)
        for (size_t k = 0; k <= j; ++k)
            out[k] += source[j] * binomial_small(j, k) * integer_power(alpha, j - k) * integer_power(beta, k);
}

static double polynomial_product_integral(const double *a, size_t pa, const double *b, size_t pb)
{
    double v = 0.0;
    for (size_t i = 0; i <= pa; ++i)
        for (size_t j = 0; j <= pb; ++j) v += a[i] * b[j] * unit_interval_moment(i + j);
    return v;
}

static int channel_overlap_equal(const aim_h4_scale_operator *a, const aim_h4_scale_operator *b)
{
    if (!a || !b || a->n_channel != b->n_channel) return 0;
    const size_t nn = a->n_channel * a->n_channel;
    for (size_t i = 0; i < nn; ++i)
        if (fabs(a->channel_s[i] - b->channel_s[i]) > 2e-12 * fmax(1.0, fmax(fabs(a->channel_s[i]), fabs(b->channel_s[i]))))
            return 0;
    return 1;
}

static int same_channel_hamiltonian(const aim_h4_scale_operator *a, const aim_h4_scale_operator *b)
{
    if (!channel_overlap_equal(a, b) || a->nuclear_mass_me != b->nuclear_mass_me ||
        a->electronic_mass_me != b->electronic_mass_me ||
        a->nuclear_charge_coefficient != b->nuclear_charge_coefficient) return 0;
    const size_t nn = a->n_channel * a->n_channel;
    const double *aa[4] = {a->channel_t, a->channel_v, a->channel_d, a->channel_q};
    const double *bb[4] = {b->channel_t, b->channel_v, b->channel_d, b->channel_q};
    for (size_t m = 0; m < 4; ++m)
        for (size_t i = 0; i < nn; ++i)
            if (fabs(aa[m][i] - bb[m][i]) > 2e-12 * fmax(1.0, fmax(fabs(aa[m][i]), fabs(bb[m][i]))))
                return 0;
    return 1;
}

int32_t aim_h4_scale_project_state(const aim_h4_scale_operator *old_op,
                                   const double *old_re, const double *old_im,
                                   const aim_h4_scale_operator *new_op,
                                   double *new_re, double *new_im,
                                   aim_h4_scale_projection_report *report_out)
{
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (!old_op || !new_op || !old_re || !old_im || !new_re || !new_im || !channel_overlap_equal(old_op, new_op) ||
        !finite_array(old_re, old_op->dimension) || !finite_array(old_im, old_op->dimension)) return AIM_ERR_ARG;
    const size_t ns0 = old_op->mesh->n_dof, ns1 = new_op->mesh->n_dof, nc = old_op->n_channel;
    size_t ncross = 0;
    if (!checked_product(ns0, ns1, &ncross)) return AIM_ERR_RANGE;
    double *cross = (double *)calloc(ncross, sizeof(*cross));
    if (!cross) return AIM_ERR_NOMEM;
    for (size_t e1 = 0; e1 < new_op->mesh->n_elements; ++e1)
        for (size_t e0 = 0; e0 < old_op->mesh->n_elements; ++e0) {
            const double left = fmax(new_op->mesh->edges[e1], old_op->mesh->edges[e0]);
            const double right = fmin(new_op->mesh->edges[e1 + 1u], old_op->mesh->edges[e0 + 1u]);
            if (!(right > left)) continue;
            const size_t p0 = (size_t)old_op->mesh->orders[e0], p1 = (size_t)new_op->mesh->orders[e1];
            const double overlap_center = 0.5 * (left + right), overlap_half = 0.5 * (right - left);
            const double old_center = 0.5 * (old_op->mesh->edges[e0] + old_op->mesh->edges[e0 + 1u]);
            const double old_half = 0.5 * (old_op->mesh->edges[e0 + 1u] - old_op->mesh->edges[e0]);
            const double new_center = 0.5 * (new_op->mesh->edges[e1] + new_op->mesh->edges[e1 + 1u]);
            const double new_half = 0.5 * (new_op->mesh->edges[e1 + 1u] - new_op->mesh->edges[e1]);
            const double alpha0 = (overlap_center - old_center) / old_half, beta0 = overlap_half / old_half;
            const double alpha1 = (overlap_center - new_center) / new_half, beta1 = overlap_half / new_half;
            for (size_t i = 0; i <= p1; ++i) {
                const size_t si = active_local_index(new_op->mesh, e1, i);
                if (si == SIZE_MAX) continue;
                double source1[AIM_H4_SCALE_MAX_ORDER + 1], poly1[AIM_H4_SCALE_MAX_ORDER + 1];
                lagrange_polynomial(p1, i, source1);
                polynomial_affine_compose(source1, p1, alpha1, beta1, poly1);
                for (size_t j = 0; j <= p0; ++j) {
                    const size_t sj = active_local_index(old_op->mesh, e0, j);
                    if (sj == SIZE_MAX) continue;
                    double source0[AIM_H4_SCALE_MAX_ORDER + 1], poly0[AIM_H4_SCALE_MAX_ORDER + 1];
                    lagrange_polynomial(p0, j, source0);
                    polynomial_affine_compose(source0, p0, alpha0, beta0, poly0);
                    cross[si * ns0 + sj] += overlap_half * polynomial_product_integral(poly1, p1, poly0, p0);
                }
            }
        }
    double *rhs = (double *)malloc(ns1 * sizeof(*rhs));
    if (!rhs) { free(cross); return AIM_ERR_NOMEM; }
    for (size_t c = 0; c < nc; ++c) {
        for (size_t i = 0; i < ns1; ++i) {
            double sr = 0.0, si = 0.0;
            for (size_t j = 0; j < ns0; ++j) {
                sr += cross[i * ns0 + j] * old_re[j * nc + c];
                si += cross[i * ns0 + j] * old_im[j * nc + c];
            }
            new_re[i * nc + c] = sr;
            new_im[i * nc + c] = si;
        }
        for (size_t i = 0; i < ns1; ++i) rhs[i] = new_re[i * nc + c];
        if (!solve_spd(new_op->scale_mass, ns1, rhs)) { free(rhs); free(cross); return AIM_ERR_RANGE; }
        for (size_t i = 0; i < ns1; ++i) new_re[i * nc + c] = rhs[i];
        for (size_t i = 0; i < ns1; ++i) rhs[i] = new_im[i * nc + c];
        if (!solve_spd(new_op->scale_mass, ns1, rhs)) { free(rhs); free(cross); return AIM_ERR_RANGE; }
        for (size_t i = 0; i < ns1; ++i) new_im[i * nc + c] = rhs[i];
    }
    free(rhs); free(cross);
    double n0 = 0.0, n1 = 0.0;
    int32_t rc = aim_h4_scale_state_metrics(old_op, old_re, old_im, &n0, NULL);
    if (rc != AIM_OK || aim_h4_scale_state_metrics(new_op, new_re, new_im, &n1, NULL) != AIM_OK || !(n1 > DBL_MIN))
        return AIM_ERR_RANGE;
    const double lost2 = fmax(0.0, n0 * n0 - n1 * n1);
    const double factor = n0 / n1;
    for (size_t i = 0; i < new_op->dimension; ++i) { new_re[i] *= factor; new_im[i] *= factor; }
    double n_after = 0.0;
    rc = aim_h4_scale_state_metrics(new_op, new_re, new_im, &n_after, NULL);
    if (report_out) {
        report_out->norm_before = n0;
        report_out->projected_norm_before_rescale = n1;
        report_out->norm_after = n_after;
        report_out->rescale_factor = factor;
        report_out->orthogonal_projection_error = sqrt(lost2);
        report_out->norm_correction = fabs(n0 - n1);
    }
    return rc;
}

static void metric_overlap_complex(const double *m, const double *ar, const double *ai,
                                   const double *br, const double *bi, size_t n,
                                   double *out_re, double *out_im)
{
    double rr = 0.0, ri = 0.0;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            const double w = m[i * n + j];
            rr += w * (ar[i] * br[j] + ai[i] * bi[j]);
            ri += w * (ar[i] * bi[j] - ai[i] * br[j]);
        }
    *out_re = rr;
    *out_im = ri;
}

int32_t aim_h4_scale_compare(const aim_h4_scale_operator *old_op,
                             const double *old_re, const double *old_im,
                             const double *old_observables, const aim_h4_scale_operator *new_op,
                             const double *new_re, const double *new_im,
                             const double *new_observables, size_t n_observables,
                             const aim_h4_scale_convergence_options *options,
                             aim_h4_scale_convergence_report *report_out)
{
    if (report_out) memset(report_out, 0, sizeof(*report_out));
    if (!old_op || !new_op || !old_re || !old_im || !new_re || !new_im || !options || !report_out ||
        (n_observables && (!old_observables || !new_observables)) ||
        !(options->norm_tolerance > 0.0) || !(options->energy_tolerance_ha > 0.0) ||
        !(options->observable_tolerance > 0.0) || !(options->phase_tolerance_rad > 0.0) ||
        !(options->state_tolerance > 0.0) || !same_channel_hamiltonian(old_op, new_op)) return AIM_ERR_ARG;
    double *pr = (double *)malloc(new_op->dimension * sizeof(*pr));
    double *pi = (double *)malloc(new_op->dimension * sizeof(*pi));
    if (!pr || !pi) { free(pr); free(pi); return AIM_ERR_NOMEM; }
    aim_h4_scale_projection_report projection;
    int32_t rc = aim_h4_scale_project_state(old_op, old_re, old_im, new_op, pr, pi, &projection);
    if (rc != AIM_OK) { free(pr); free(pi); return rc; }
    double n0 = 0.0, e0 = 0.0, n1 = 0.0, e1 = 0.0;
    (void)aim_h4_scale_state_metrics(old_op, old_re, old_im, &n0, &e0);
    (void)aim_h4_scale_state_metrics(new_op, new_re, new_im, &n1, &e1);
    double ov_re = 0.0, ov_im = 0.0;
    metric_overlap_complex(new_op->metric, pr, pi, new_re, new_im, new_op->dimension, &ov_re, &ov_im);
    const double denom = fmax(n0 * n1, DBL_MIN);
    const double ov_abs = hypot(ov_re, ov_im) / denom;
    report_out->norm_error = fabs(n0 - n1);
    report_out->energy_error_ha = fabs(e0 - e1);
    report_out->phase_error_rad = fabs(atan2(ov_im, ov_re));
    report_out->state_error = sqrt(fmax(0.0, 2.0 - 2.0 * fmin(1.0, ov_abs)));
    report_out->remesh_projection_error = projection.orthogonal_projection_error;
    for (size_t i = 0; i < n_observables; ++i) {
        if (!isfinite(old_observables[i]) || !isfinite(new_observables[i])) { free(pr); free(pi); return AIM_ERR_ARG; }
        const double er = fabs(old_observables[i] - new_observables[i]) /
                          fmax(1.0, fmax(fabs(old_observables[i]), fabs(new_observables[i])));
        report_out->observable_max_error = fmax(report_out->observable_max_error, er);
    }
    report_out->converged = report_out->norm_error <= options->norm_tolerance &&
                            report_out->energy_error_ha <= options->energy_tolerance_ha &&
                            report_out->observable_max_error <= options->observable_tolerance &&
                            report_out->phase_error_rad <= options->phase_tolerance_rad &&
                            report_out->state_error <= options->state_tolerance;
    free(pr); free(pi);
    return AIM_OK;
}

static int adaptive_options_valid(const aim_h4_scale_adaptive_options *o)
{
    if (!o || !o->initial_mesh || !o->n_channel || o->n_channel > AIM_H4_SCALE_MAX_CHANNELS ||
        !o->channel_s || !o->channel_t_y || !o->channel_v_y || !o->channel_d || !o->channel_q ||
        !o->initial_state_re || !o->initial_state_im || !o->observable || !o->n_observables ||
        o->n_observables > 256u || o->max_mesh_levels < 2 || o->max_mesh_levels > 32 ||
        o->max_time_refinements < 1 || o->max_time_refinements > 12 ||
        !(o->nuclear_mass_me > 0.0) || !isfinite(o->nuclear_mass_me) ||
        o->electronic_model != AIM_H4_SCALE_BO_BORN_HUANG ||
        (o->propagation.mode != AIM_H4_SCALE_REAL_TIME &&
         o->propagation.mode != AIM_H4_SCALE_IMAGINARY_TIME) ||
        !(o->propagation.final_time_au >= 0.0) || !isfinite(o->propagation.final_time_au) ||
        !(o->propagation.initial_step_au > 0.0) || !isfinite(o->propagation.initial_step_au) ||
        !(o->propagation.min_step_au > 0.0) || !isfinite(o->propagation.min_step_au) ||
        !(o->propagation.max_step_au >= o->propagation.initial_step_au) ||
        !isfinite(o->propagation.max_step_au) || o->propagation.min_step_au > o->propagation.initial_step_au ||
        !(o->propagation.absolute_state_tolerance >= 0.0) ||
        !isfinite(o->propagation.absolute_state_tolerance) ||
        !(o->propagation.relative_state_tolerance > 0.0) ||
        !isfinite(o->propagation.relative_state_tolerance) ||
        (isinf(o->propagation.imaginary_energy_shift_ha)) ||
        o->propagation.max_accepted_steps < 1 || o->propagation.max_rejected_steps < 0 ||
        !(o->refinement.element_error_tolerance > 0.0) ||
        !isfinite(o->refinement.element_error_tolerance) ||
        !(o->refinement.boundary_population_tolerance > 0.0) ||
        !isfinite(o->refinement.boundary_population_tolerance) ||
        !(o->refinement.smooth_modal_tail_threshold >= 0.0) ||
        !isfinite(o->refinement.smooth_modal_tail_threshold) ||
        !(o->refinement.domain_extension_factor > 0.0) ||
        !isfinite(o->refinement.domain_extension_factor) || o->refinement.max_order < 1 ||
        o->refinement.max_order > AIM_H4_SCALE_MAX_ORDER ||
        o->refinement.max_elements < aim_h4_scale_mesh_n_elements(o->initial_mesh) ||
        o->refinement.max_scale_dof < aim_h4_scale_mesh_n_dof(o->initial_mesh) ||
        !(o->convergence.norm_tolerance > 0.0) || !isfinite(o->convergence.norm_tolerance) ||
        !(o->convergence.energy_tolerance_ha > 0.0) || !isfinite(o->convergence.energy_tolerance_ha) ||
        !(o->convergence.observable_tolerance > 0.0) || !isfinite(o->convergence.observable_tolerance) ||
        !(o->convergence.phase_tolerance_rad > 0.0) || !isfinite(o->convergence.phase_tolerance_rad) ||
        !(o->convergence.state_tolerance > 0.0) || !isfinite(o->convergence.state_tolerance) ||
        !(o->quadrature_error_tolerance > 0.0) || !isfinite(o->quadrature_error_tolerance)) return 0;
    size_t nch2 = 0, initial_dim = 0;
    if (!checked_product(o->n_channel, o->n_channel, &nch2) ||
        !checked_product(aim_h4_scale_mesh_n_dof(o->initial_mesh), o->n_channel, &initial_dim)) return 0;
    return finite_array(o->channel_s, nch2) && finite_array(o->channel_t_y, nch2) &&
           finite_array(o->channel_v_y, nch2) && finite_array(o->channel_d, nch2) &&
           finite_array(o->channel_q, nch2) && finite_array(o->initial_state_re, initial_dim) &&
           finite_array(o->initial_state_im, initial_dim);
}

static int32_t make_time_level_options(const aim_h4_scale_propagation_options *base,
                                       int32_t level, aim_h4_scale_propagation_options *out)
{
    if (!base || !out || level < 0 || level > 12) return AIM_ERR_ARG;
    const double scale = ldexp(1.0, -level);
    const double tol_scale = scale * scale;
    *out = *base;
    out->initial_step_au *= scale;
    out->min_step_au *= scale;
    out->max_step_au *= scale;
    out->absolute_state_tolerance *= tol_scale;
    out->relative_state_tolerance *= tol_scale;
    if (!(out->initial_step_au > 0.0) || !(out->min_step_au > 0.0) ||
        !(out->max_step_au >= out->initial_step_au) ||
        !(out->relative_state_tolerance > 0.0) ||
        !isfinite(out->initial_step_au) || !isfinite(out->min_step_au) ||
        !isfinite(out->max_step_au) || !isfinite(out->absolute_state_tolerance) ||
        !isfinite(out->relative_state_tolerance)) return AIM_ERR_RANGE;
    return AIM_OK;
}

static int32_t evaluate_adaptive_observables(const aim_h4_scale_adaptive_options *options,
                                             const aim_h4_scale_operator *op,
                                             const double *state_re, const double *state_im,
                                             double *values)
{
    const int32_t rc = options->observable(op, state_re, state_im, options->n_observables,
                                           values, options->observable_user_data);
    if (rc != AIM_OK) return rc;
    return finite_array(values, options->n_observables) ? AIM_OK : AIM_ERR_RANGE;
}

static int32_t converge_time_levels(const aim_h4_scale_adaptive_options *options,
                                    const aim_h4_scale_operator *op,
                                    const double *initial_re, const double *initial_im,
                                    double *final_re, double *final_im, double *final_observables,
                                    aim_h4_scale_propagation_report *propagation_out,
                                    aim_h4_scale_convergence_report *convergence_out,
                                    int32_t *levels_out)
{
    if (levels_out) *levels_out = 0;
    if (!options || !op || !initial_re || !initial_im || !final_re || !final_im ||
        !final_observables || !propagation_out || !convergence_out || !levels_out) return AIM_ERR_ARG;
    memset(convergence_out, 0, sizeof(*convergence_out));
    const size_t n = op->dimension, no = options->n_observables;
    double *work = (double *)malloc(2u * n * sizeof(*work));
    double *previous_re = (double *)malloc(n * sizeof(*previous_re));
    double *previous_im = (double *)malloc(n * sizeof(*previous_im));
    double *previous_observables = (double *)malloc(no * sizeof(*previous_observables));
    double *current_observables = (double *)malloc(no * sizeof(*current_observables));
    if (!work || !previous_re || !previous_im || !previous_observables || !current_observables) {
        free(work); free(previous_re); free(previous_im); free(previous_observables); free(current_observables);
        return AIM_ERR_NOMEM;
    }
    double *current_re = work, *current_im = work + n;
    int have_previous = 0;
    int32_t rc = AIM_ERR_CONVERGE;
    for (int32_t level = 0; level <= options->max_time_refinements; ++level) {
        aim_h4_scale_propagation_options time_options;
        rc = make_time_level_options(&options->propagation, level, &time_options);
        if (rc != AIM_OK) break;
        memcpy(current_re, initial_re, n * sizeof(*current_re));
        memcpy(current_im, initial_im, n * sizeof(*current_im));
        aim_h4_scale_propagation_report propagation;
        rc = aim_h4_scale_propagate(op, &time_options, current_re, current_im, &propagation);
        if (rc != AIM_OK) {
            aim_error_detail_set("scaled H4 adaptive time level %d propagation failed with status %d",
                                 (int)level, (int)rc);
            break;
        }
        rc = evaluate_adaptive_observables(options, op, current_re, current_im, current_observables);
        if (rc != AIM_OK) {
            aim_error_detail_set("scaled H4 adaptive time level %d observable callback failed with status %d",
                                 (int)level, (int)rc);
            break;
        }
        *levels_out = level + 1;
        if (options->propagation.final_time_au == 0.0) {
            memcpy(final_re, current_re, n * sizeof(*final_re));
            memcpy(final_im, current_im, n * sizeof(*final_im));
            memcpy(final_observables, current_observables, no * sizeof(*final_observables));
            *propagation_out = propagation;
            convergence_out->converged = 1;
            rc = AIM_OK;
            break;
        }
        if (have_previous) {
            aim_h4_scale_convergence_report comparison;
            rc = aim_h4_scale_compare(op, previous_re, previous_im, previous_observables,
                                      op, current_re, current_im, current_observables, no,
                                      &options->convergence, &comparison);
            if (rc != AIM_OK) {
                aim_error_detail_set("scaled H4 adaptive time level %d comparison failed with status %d",
                                     (int)level, (int)rc);
                break;
            }
            if (comparison.converged) {
                memcpy(final_re, current_re, n * sizeof(*final_re));
                memcpy(final_im, current_im, n * sizeof(*final_im));
                memcpy(final_observables, current_observables, no * sizeof(*final_observables));
                *propagation_out = propagation;
                *convergence_out = comparison;
                rc = AIM_OK;
                break;
            }
        }
        memcpy(previous_re, current_re, n * sizeof(*previous_re));
        memcpy(previous_im, current_im, n * sizeof(*previous_im));
        memcpy(previous_observables, current_observables, no * sizeof(*previous_observables));
        have_previous = 1;
        rc = AIM_ERR_CONVERGE;
    }
    if (rc == AIM_ERR_CONVERGE && have_previous && options->propagation.final_time_au > 0.0)
        aim_error_detail_set("scaled H4 time solution did not converge across %d bounded levels",
                             (int)(*levels_out));
    free(work); free(previous_re); free(previous_im); free(previous_observables); free(current_observables);
    return rc;
}

static int32_t forced_mesh_refinement(const aim_h4_scale_mesh *mesh,
                                      const aim_h4_scale_refine_options *options,
                                      aim_h4_scale_mesh **mesh_out)
{
    if (mesh_out) *mesh_out = NULL;
    if (!mesh || !options || !mesh_out) return AIM_ERR_ARG;
    const size_t ne = mesh->n_elements;
    if (ne == 0u) return AIM_ERR_RANGE;
    const double *old_edges = mesh->edges;
    const int32_t *old_orders = mesh->orders;
    size_t widest = 0u;
    for (size_t e = 1; e < ne; ++e)
        if (old_edges[e + 1u] - old_edges[e] > old_edges[widest + 1u] - old_edges[widest]) widest = e;
    if (old_orders[widest] < options->max_order) {
        int32_t *orders = (int32_t *)malloc(ne * sizeof(*orders));
        if (!orders) return AIM_ERR_NOMEM;
        memcpy(orders, old_orders, ne * sizeof(*orders));
        ++orders[widest];
        int32_t rc = aim_h4_scale_mesh_create(old_edges, orders, ne, mesh->boundary, mesh_out);
        free(orders);
        if (rc == AIM_OK && aim_h4_scale_mesh_n_dof(*mesh_out) <= options->max_scale_dof) return AIM_OK;
        aim_h4_scale_mesh_free(*mesh_out);
        *mesh_out = NULL;
        if (rc != AIM_OK && rc != AIM_ERR_RANGE) return rc;
    }
    if (ne >= options->max_elements || ne >= AIM_H4_SCALE_MAX_ELEMENTS) return AIM_ERR_RANGE;
    size_t new_ne = ne + 1u;
    double *edges = (double *)malloc((new_ne + 1u) * sizeof(*edges));
    int32_t *orders = (int32_t *)malloc(new_ne * sizeof(*orders));
    if (!edges || !orders) { free(edges); free(orders); return AIM_ERR_NOMEM; }
    size_t ep = 0u, op = 0u;
    for (size_t e = 0; e < ne; ++e) {
        edges[ep++] = old_edges[e];
        if (e == widest) {
            edges[ep++] = 0.5 * (old_edges[e] + old_edges[e + 1u]);
            orders[op++] = old_orders[e];
            orders[op++] = old_orders[e];
        } else {
            orders[op++] = old_orders[e];
        }
    }
    edges[ep++] = old_edges[ne];
    int32_t rc = AIM_ERR_RANGE;
    if (ep == new_ne + 1u && op == new_ne) {
        rc = aim_h4_scale_mesh_create(edges, orders, new_ne, mesh->boundary, mesh_out);
        if (rc == AIM_OK && aim_h4_scale_mesh_n_dof(*mesh_out) > options->max_scale_dof) {
            aim_h4_scale_mesh_free(*mesh_out);
            *mesh_out = NULL;
            rc = AIM_ERR_RANGE;
        }
    }
    free(edges); free(orders);
    return rc;
}

void aim_h4_scale_adaptive_result_free(aim_h4_scale_adaptive_result *result)
{
    if (!result) return;
    aim_h4_scale_operator_free(result->op);
    free(result->state_re); free(result->state_im); free(result->observables);
    free(result->element_error); free(result->modal_tail_ratio);
    memset(result, 0, sizeof(*result));
}

int32_t aim_h4_scale_adaptive_solve(const aim_h4_scale_adaptive_options *options,
                                    aim_h4_scale_adaptive_result *result_out)
{
    if (result_out) memset(result_out, 0, sizeof(*result_out));
    if (!result_out || !adaptive_options_valid(options)) return AIM_ERR_ARG;
    aim_h4_scale_mesh *working_mesh = aim_h4_scale_mesh_clone(options->initial_mesh);
    aim_h4_scale_mesh *next_mesh = NULL;
    aim_h4_scale_operator *base_op = NULL, *previous_op = NULL, *op = NULL;
    double *base_re = NULL, *base_im = NULL, *previous_re = NULL, *previous_im = NULL;
    double *previous_observables = NULL;
    double *initial_re = NULL, *initial_im = NULL, *final_re = NULL, *final_im = NULL;
    double *observables = NULL, *element_error = NULL, *modal_tail = NULL;
    double *derivative_re = NULL, *derivative_im = NULL;
    int32_t rc = working_mesh ? AIM_OK : AIM_ERR_NOMEM;
    if (rc != AIM_OK) goto fail;
    rc = aim_h4_scale_operator_create(options->initial_mesh, options->n_channel,
                                      options->channel_s, options->channel_t_y,
                                      options->channel_v_y, options->channel_d,
                                      options->channel_q, options->nuclear_mass_me,
                                      options->electronic_model, &base_op, NULL);
    if (rc != AIM_OK) goto fail;
    const size_t base_dim = base_op->dimension;
    size_t matrix_bytes = 0;
    if (!checked_product(base_dim, sizeof(double), &matrix_bytes)) { rc = AIM_ERR_RANGE; goto fail; }
    base_re = (double *)malloc(matrix_bytes);
    base_im = (double *)malloc(matrix_bytes);
    if (!base_re || !base_im) { rc = AIM_ERR_NOMEM; goto fail; }
    memcpy(base_re, options->initial_state_re, matrix_bytes);
    memcpy(base_im, options->initial_state_im, matrix_bytes);
    if (aim_h4_scale_state_metrics(base_op, base_re, base_im, NULL, NULL) != AIM_OK) {
        rc = AIM_ERR_RANGE;
        goto fail;
    }
    for (int32_t mesh_level = 0; mesh_level < options->max_mesh_levels; ++mesh_level) {
        rc = aim_h4_scale_operator_create(working_mesh, options->n_channel,
                                          options->channel_s, options->channel_t_y,
                                          options->channel_v_y, options->channel_d,
                                          options->channel_q, options->nuclear_mass_me,
                                          options->electronic_model, &op, NULL);
        aim_h4_scale_mesh_free(working_mesh);
        working_mesh = NULL;
        if (rc != AIM_OK) goto fail;
        const size_t dim = op->dimension, ne = op->mesh->n_elements, no = options->n_observables;
        initial_re = (double *)malloc(dim * sizeof(*initial_re));
        initial_im = (double *)malloc(dim * sizeof(*initial_im));
        final_re = (double *)malloc(dim * sizeof(*final_re));
        final_im = (double *)malloc(dim * sizeof(*final_im));
        observables = (double *)malloc(no * sizeof(*observables));
        element_error = (double *)malloc(ne * sizeof(*element_error));
        modal_tail = (double *)malloc(ne * sizeof(*modal_tail));
        derivative_re = (double *)malloc(dim * sizeof(*derivative_re));
        derivative_im = (double *)malloc(dim * sizeof(*derivative_im));
        if (!initial_re || !initial_im || !final_re || !final_im || !observables ||
            !element_error || !modal_tail || !derivative_re || !derivative_im) {
            rc = AIM_ERR_NOMEM;
            goto fail;
        }
        aim_h4_scale_projection_report initial_projection;
        rc = aim_h4_scale_project_state(base_op, base_re, base_im, op, initial_re, initial_im,
                                        &initial_projection);
        if (rc != AIM_OK) goto fail;
        if (initial_projection.orthogonal_projection_error > options->convergence.state_tolerance) {
            rc = AIM_ERR_CONVERGE;
            goto fail;
        }
        aim_h4_scale_propagation_report propagation;
        aim_h4_scale_convergence_report time_convergence;
        int32_t time_levels = 0;
        rc = converge_time_levels(options, op, initial_re, initial_im, final_re, final_im,
                                  observables, &propagation, &time_convergence, &time_levels);
        if (rc != AIM_OK) goto fail;
        double energy_shift = options->propagation.imaginary_energy_shift_ha;
        if (options->propagation.mode == AIM_H4_SCALE_IMAGINARY_TIME && !isfinite(energy_shift)) {
            rc = aim_h4_scale_state_metrics(op, initial_re, initial_im, NULL, &energy_shift);
            if (rc != AIM_OK) goto fail;
        }
        rc = aim_h4_scale_time_derivative(op, options->propagation.mode, energy_shift,
                                          final_re, final_im, derivative_re, derivative_im);
        if (rc != AIM_OK) goto fail;
        aim_h4_scale_error_report error;
        rc = aim_h4_scale_estimate_error(op, options->propagation.mode, energy_shift,
                                         final_re, final_im, derivative_re, derivative_im,
                                         element_error, modal_tail, &error);
        if (rc != AIM_OK) goto fail;
        aim_h4_scale_convergence_report mesh_convergence;
        memset(&mesh_convergence, 0, sizeof(mesh_convergence));
        if (previous_op) {
            rc = aim_h4_scale_compare(previous_op, previous_re, previous_im,
                                      previous_observables, op, final_re, final_im,
                                      observables, options->n_observables,
                                      &options->convergence, &mesh_convergence);
            if (rc != AIM_OK) goto fail;
        }
        const int indicators_converged = error.max_residual <= options->refinement.element_error_tolerance &&
            error.left_boundary_population <= options->refinement.boundary_population_tolerance &&
            error.right_boundary_population <= options->refinement.boundary_population_tolerance &&
            error.quadrature_error_estimate <= options->quadrature_error_tolerance;
        if (previous_op && mesh_convergence.converged && indicators_converged) {
            result_out->op = op; op = NULL;
            result_out->state_re = final_re; final_re = NULL;
            result_out->state_im = final_im; final_im = NULL;
            result_out->observables = observables; observables = NULL;
            result_out->element_error = element_error; element_error = NULL;
            result_out->modal_tail_ratio = modal_tail; modal_tail = NULL;
            result_out->n_observables = options->n_observables;
            result_out->mesh_levels = mesh_level + 1;
            result_out->time_levels = time_levels;
            result_out->propagation = propagation;
            result_out->error = error;
            result_out->error.element_error = result_out->element_error;
            result_out->error.modal_tail_ratio = result_out->modal_tail_ratio;
            result_out->initial_projection = initial_projection;
            result_out->time_convergence = time_convergence;
            result_out->mesh_convergence = mesh_convergence;
            result_out->time_converged = time_convergence.converged;
            result_out->mesh_converged = 1;
            result_out->converged = 1;
            rc = AIM_OK;
            goto success;
        }
        if (mesh_level + 1 >= options->max_mesh_levels) { rc = AIM_ERR_CONVERGE; goto fail; }
        aim_h4_scale_refine_report refine_report;
        rc = aim_h4_scale_refine_mesh(op->mesh, &error, &options->refinement,
                                      &next_mesh, &refine_report);
        if (rc != AIM_OK) goto fail;
        if (!refine_report.changed) {
            aim_h4_scale_mesh_free(next_mesh);
            next_mesh = NULL;
            rc = forced_mesh_refinement(op->mesh, &options->refinement, &next_mesh);
            if (rc != AIM_OK) goto fail;
        }
        aim_h4_scale_operator_free(previous_op);
        previous_op = op;
        op = NULL;
        free(previous_re); previous_re = final_re; final_re = NULL;
        free(previous_im); previous_im = final_im; final_im = NULL;
        free(previous_observables); previous_observables = observables; observables = NULL;
        working_mesh = next_mesh;
        next_mesh = NULL;
        free(initial_re); initial_re = NULL;
        free(initial_im); initial_im = NULL;
        free(element_error); element_error = NULL;
        free(modal_tail); modal_tail = NULL;
        free(derivative_re); derivative_re = NULL;
        free(derivative_im); derivative_im = NULL;
    }
    rc = AIM_ERR_CONVERGE;
fail:
    aim_h4_scale_mesh_free(working_mesh);
    aim_h4_scale_mesh_free(next_mesh);
    aim_h4_scale_operator_free(base_op);
    aim_h4_scale_operator_free(previous_op);
    aim_h4_scale_operator_free(op);
    free(base_re); free(base_im); free(previous_re); free(previous_im); free(previous_observables);
    free(initial_re); free(initial_im); free(final_re); free(final_im); free(observables);
    free(element_error); free(modal_tail); free(derivative_re); free(derivative_im);
    aim_h4_scale_adaptive_result_free(result_out);
    return rc;
success:
    aim_h4_scale_mesh_free(working_mesh);
    aim_h4_scale_operator_free(base_op);
    aim_h4_scale_operator_free(previous_op);
    free(base_re); free(base_im); free(previous_re); free(previous_im); free(previous_observables);
    free(initial_re); free(initial_im); free(final_re); free(final_im); free(observables);
    free(element_error); free(modal_tail); free(derivative_re); free(derivative_im);
    return AIM_OK;
}

int32_t aim_h4_scale_adaptive_solve_td_a1(const struct aim_h4_fedvr_space *space,
                                          const aim_h4_scale_td_a1_options *options,
                                          aim_h4_scale_adaptive_result *result_out)
{
    if (result_out) memset(result_out, 0, sizeof(*result_out));
    if (!space || !options || !result_out) return AIM_ERR_ARG;
    if (!options->initial_mesh ||
        space->n_basis <= 0 || space->report.n_basis != space->n_basis ||
        !space->S || !space->T_y || !space->V_y || !space->D_y || !space->Q_y ||
        space->report.n_td_operations != 24 || space->report.dirichlet_boundary != 1 ||
        space->report.potential_unconverged != 0 ||
        !isfinite(space->report.td_geometry_residual) || space->report.td_geometry_residual > 1e-12 ||
        !isfinite(space->report.td_mesh_residual) || space->report.td_mesh_residual > 1e-12 ||
        !isfinite(space->report.td_projector_residual) || space->report.td_projector_residual > 1e-12 ||
        !isfinite(space->report.potential_error_estimate) || space->report.potential_error_estimate < 0.0 ||
        !isfinite(space->report.dilation_antisymmetry_defect) ||
        space->report.dilation_antisymmetry_defect > 5e-9 ||
        !isfinite(space->report.potential_symmetry_defect) || space->report.potential_symmetry_defect > 5e-9 ||
        !isfinite(space->report.q_symmetry_defect) || space->report.q_symmetry_defect > 5e-9) {
        aim_error_detail_set("scaled H4 Td A1 adapter refused an absent, unconverged, or uncertified spatial Galerkin result");
        return AIM_ERR_UNSUPPORTED;
    }
    aim_h4_scale_operator *initial_op = NULL;
    int32_t rc = aim_h4_scale_operator_create(options->initial_mesh, (size_t)space->n_basis,
                                              space->S, space->T_y, space->V_y, space->D_y,
                                              space->Q_y, options->nuclear_mass_me,
                                              AIM_H4_SCALE_BO_BORN_HUANG, &initial_op, NULL);
    if (rc != AIM_OK) {
        aim_error_detail_set("scaled H4 Td A1 operator assembly failed with status %d", (int)rc);
        return rc;
    }
    const size_t dim = initial_op->dimension;
    double *state = (double *)malloc(2u * dim * sizeof(*state));
    if (!state) {
        aim_h4_scale_operator_free(initial_op);
        return AIM_ERR_NOMEM;
    }
    double *state_re = state, *state_im = state + dim;
    rc = aim_h4_scale_initial_gaussian(initial_op, options->initial_scale_bohr,
                                       options->initial_sigma_bohr,
                                       options->initial_channel_re, options->initial_channel_im,
                                       state_re, state_im, NULL);
    if (rc != AIM_OK) {
        aim_error_detail_set("scaled H4 Td A1 initial packet construction failed with status %d", (int)rc);
        free(state);
        aim_h4_scale_operator_free(initial_op);
        return rc;
    }
    aim_h4_scale_adaptive_options adaptive;
    memset(&adaptive, 0, sizeof(adaptive));
    adaptive.initial_mesh = options->initial_mesh;
    adaptive.n_channel = (size_t)space->n_basis;
    adaptive.channel_s = space->S;
    adaptive.channel_t_y = space->T_y;
    adaptive.channel_v_y = space->V_y;
    adaptive.channel_d = space->D_y;
    adaptive.channel_q = space->Q_y;
    adaptive.nuclear_mass_me = options->nuclear_mass_me;
    adaptive.electronic_model = AIM_H4_SCALE_BO_BORN_HUANG;
    adaptive.initial_state_re = state_re;
    adaptive.initial_state_im = state_im;
    adaptive.propagation = options->propagation;
    adaptive.refinement = options->refinement;
    adaptive.convergence = options->convergence;
    adaptive.quadrature_error_tolerance = options->quadrature_error_tolerance;
    adaptive.max_mesh_levels = options->max_mesh_levels;
    adaptive.max_time_refinements = options->max_time_refinements;
    adaptive.n_observables = options->n_observables;
    adaptive.observable = options->observable;
    adaptive.observable_user_data = options->observable_user_data;
    rc = aim_h4_scale_adaptive_solve(&adaptive, result_out);
    free(state);
    aim_h4_scale_operator_free(initial_op);
    return rc;
}
