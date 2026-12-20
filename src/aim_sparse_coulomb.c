/*
 * aim_sparse_coulomb.c — Symmetric Coulomb action on a sparse real AO pair mask
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */
#include "aim_internal.h"

enum { AIM_SCO_L = 4*AIM_MAX_PRIM_L, AIM_SCO_P = 16, AIM_SCO_LEAF = 8 };
enum { AIM_SCO_E = 0, AIM_SCO_N = 1 };

/* Each primitive product is a sum of q_h d_P^h g_p(r-P), with g_p a
 * unit-integral Gaussian. Point nuclei are unit monopoles with width 0.
 * The signed source multiplying this distribution is m_i D_i or -Z. */
typedef struct aim_sco_term {
    double q;
    int x, y, z, l;
} aim_sco_term;

typedef struct aim_sco_source {
    uint64_t key;
    size_t row, first, count;
    int degree;
    double x[3], width, mass; /* width = 1/p, mass = sum_h |q_h| in bohr units */
} aim_sco_source;

typedef struct aim_sco_node {
    size_t head, end, child[8];
    int children, degree;
    double c[3], radius, width;
} aim_sco_node;

typedef struct aim_sco_shift {
    int a, b, sum, sign;
} aim_sco_shift;

struct aim_sparse_coulomb_plan {
    size_t pairs, rows, sources, n_terms, capacity, n_nodes;
    int order, degree, nh, n_shift;
    double tol, max_p;
    double *factor, *mass, *lost;
    aim_sco_source *source;
    aim_sco_term *term, *index;
    aim_sco_shift *shift;
    aim_sco_node *node;
};

typedef struct aim_sco_row {
    double weight, near_value[2], far_value[2], error[2];
} aim_sco_row;

typedef struct aim_sco_local {
    double *moment, *field, mass[2], error[2];
} aim_sco_local;

typedef struct aim_sco_work {
    const aim_sparse_coulomb_plan *p;
    aim_sco_row *row;
    aim_sco_local *local;
    double *R, *translation;
    aim_sparse_coulomb_report report;
} aim_sco_work;

static int aim_sco_nh(int l)
{
    return (l+1)*(l+2)*(l+3)/6;
}

static double aim_sco_norm(const double x[3])
{
    return hypot(hypot(x[0], x[1]), x[2]);
}

AIM_INTERNAL void aim_sparse_coulomb_destroy(aim_sparse_coulomb_plan *p)
{
    if (!p) return;
    free(p->factor);
    free(p->mass);
    free(p->lost);
    free(p->source);
    free(p->term);
    free(p->index);
    free(p->shift);
    free(p->node);
    free(p);
}

static int32_t aim_sco_append(aim_sparse_coulomb_plan *p, aim_sco_source *s, aim_sco_term t)
{
    if (p->n_terms == p->capacity) {
        if (p->capacity > SIZE_MAX / 2u / sizeof(*p->term)) return AIM_ERR_RANGE;
        const size_t n = p->capacity ? p->capacity * 2u : 64u;
        aim_sco_term *a = (aim_sco_term *)realloc(p->term, n*sizeof(*a));
        if (!a) return AIM_ERR_NOMEM;
        p->term = a;
        p->capacity = n;
    }
    p->term[p->n_terms++] = t;
    ++s->count;
    s->mass += fabs(t.q);
    if (t.l > s->degree) s->degree = t.l;
    return isfinite(s->mass) ? AIM_OK : AIM_ERR_RANGE;
}

static int aim_sco_primitive_ok(const aim_prim_term *a)
{
    if (!aim_alpha_ok(a->alpha) || !aim_coords_ok(a->center, 3) || !isfinite(a->weight)) return 0;
    int l = 0;
    for (int d = 0; d < 3; ++d) {
        if (a->exp_xyz[d] < 0 || a->exp_xyz[d] > AIM_MAX_PRIM_L) return 0;
        l += a->exp_xyz[d];
    }
    return l <= AIM_MAX_PRIM_L;
}

static int32_t aim_sco_product(aim_sparse_coulomb_plan *p, size_t row,
                               const aim_prim_term *a, const aim_prim_term *b, double *work)
{
    if (!aim_sco_primitive_ok(a) || !aim_sco_primitive_ok(b)) return AIM_ERR_ARG;
    if (a->weight == 0.0 || b->weight == 0.0) return AIM_OK;
    const double z = a->alpha + b->alpha;
    if (!isfinite(z) || !isfinite(1.0/z)) return AIM_ERR_RANGE;
    aim_sco_source s = {.row = row, .first = p->n_terms, .width = 1.0/z};
    double *e[3], r2 = 0.0;
    int m[3];
    for (int d = 0; d < 3; ++d) {
        const double dx = b->center[d] - a->center[d];
        r2 += dx*dx;
        const double pa = (b->alpha/z)*dx, pb = -(a->alpha/z)*dx;
        s.x[d] = a->center[d] + pa;
        const int i = a->exp_xyz[d], j = b->exp_xyz[d];
        m[d] = i+j;
        aim_md_1d_gen_dyn(i, j, z, pa, pb, 1.0, work);
        e[d] = work + (i*(j+1)+j)*(i+j+2);
        work += (i+1)*(j+1)*(i+j+2);
    }
    const double arg = (a->alpha/z)*b->alpha*r2;
    if (!isfinite(arg) || !aim_all_finite(s.x, 3)) return AIM_ERR_RANGE;
    const double radial = a->weight*b->weight*pow(AIM_PI/z, 1.5)*exp(-arg);
    p->max_p = fmax(p->max_p, z);
    for (int x = 0; x <= m[0]; ++x)
        for (int y = 0; y <= m[1]; ++y)
            for (int k = 0; k <= m[2]; ++k) {
                const double u = e[0][x], v = e[1][y], w = e[2][k];
                if (!isfinite(u) || !isfinite(v) || !isfinite(w)) return AIM_ERR_RANGE;
                if (u == 0.0 || v == 0.0 || w == 0.0) continue;
                double q = radial*u*v*w;
                const int l = x+y+k;
                if (l > p->degree) p->degree = l;
                /* No distance or overlap cutoff. Recover products with
                 * underflowing prefactors in log space. Each unrepresentable
                 * coefficient contributes a positive envelope to the ledger. */
                if (arg > 680.0 || !isfinite(q) || fabs(q) < DBL_MIN || fabs(radial) < DBL_MIN) {
                    const double logq = log(fabs(a->weight)) + log(fabs(b->weight))
                        + 1.5*(log(AIM_PI) - log(z)) + log(fabs(u)) + log(fabs(v)) + log(fabs(w)) - arg;
                    if (logq < log(DBL_MIN)) {
                        p->lost[row] += DBL_MIN;
                        continue;
                    }
                    const int neg = (a->weight < 0) ^ (b->weight < 0) ^ (u < 0) ^ (v < 0) ^ (w < 0);
                    q = (neg ? -1.0 : 1.0)*exp(logq);
                    if (!isfinite(q)) return AIM_ERR_RANGE;
                }
                const int32_t rc = aim_sco_append(p, &s, (aim_sco_term){q, x, y, k, l});
                if (rc != AIM_OK) return rc;
            }
    if (s.count) {
        p->source[p->sources++] = s;
        p->mass[row] += s.mass;
        if (!isfinite(p->mass[row])) return AIM_ERR_RANGE;
    }
    return AIM_OK;
}

static int32_t aim_sco_sources(aim_sparse_coulomb_plan *p, const aim_sparse_coulomb_basis *b,
                              const int32_t *mu, const int32_t *nu)
{
    if (b->ao_term_off[0] != 0) return AIM_ERR_ARG;
    for (int32_t i = 0; i < b->nao; ++i)
        if (b->ao_term_off[i+1] <= b->ao_term_off[i]) return AIM_ERR_ARG;
    size_t cap = (size_t)b->n_atoms;
    for (size_t i = 0; i < p->pairs; ++i) {
        const int a = mu[i], c = nu[i];
        if (c < 0 || a < c || a >= b->nao ||
            (i && (a < mu[i-1] || (a == mu[i-1] && c <= nu[i-1])))) return AIM_ERR_ARG;
        const size_t na = (size_t)(b->ao_term_off[a+1] - b->ao_term_off[a]);
        const size_t nc = (size_t)(b->ao_term_off[c+1] - b->ao_term_off[c]);
        if (na > (SIZE_MAX-cap)/nc) return AIM_ERR_RANGE;
        cap += na*nc;
        p->factor[i] = a == c ? 1.0 : 2.0;
    }
    if (cap > SIZE_MAX/sizeof(*p->source)) return AIM_ERR_RANGE;
    p->source = (aim_sco_source *)calloc(cap, sizeof(*p->source));
    const int side = AIM_MAX_PRIM_L+1;
    double *work = (double *)malloc(6u*(size_t)side*side*side*sizeof(double));
    if (!p->source || !work) { free(work); return AIM_ERR_NOMEM; }
    int32_t rc = AIM_OK;
    for (size_t i = 0; i < p->pairs && rc == AIM_OK; ++i)
        for (int32_t a = b->ao_term_off[mu[i]]; a < b->ao_term_off[mu[i]+1] && rc == AIM_OK; ++a)
            for (int32_t c = b->ao_term_off[nu[i]]; c < b->ao_term_off[nu[i]+1] && rc == AIM_OK; ++c)
                rc = aim_sco_product(p, i, b->terms + a, b->terms + c, work);
    free(work);
    if (rc != AIM_OK) return rc;
    for (int32_t i = 0; i < b->n_atoms; ++i) {
        const double z = b->zeta ? b->zeta[i] : 0.0;
        if (!isfinite(b->Z[i]) || !aim_coords_ok(b->xyz + 3u*(size_t)i, 3) ||
            !isfinite(z) || z < 0 || (z && !isfinite(1.0/z))) return AIM_ERR_ARG;
        if (b->Z[i] == 0.0) continue;
        const size_t row = p->pairs + (size_t)i;
        aim_sco_source s = {.row = row, .first = p->n_terms, .width = z ? 1.0/z : 0.0};
        memcpy(s.x, b->xyz + 3u*(size_t)i, sizeof(s.x));
        rc = aim_sco_append(p, &s, (aim_sco_term){1.0, 0, 0, 0, 0});
        if (rc != AIM_OK) return rc;
        p->source[p->sources++] = s;
        p->factor[row] = -b->Z[i];
        p->mass[row] = 1.0;
    }
    return AIM_OK;
}

/* Stable eight-pass radix sort of 21 bits per coordinate. Keys determine
 * topology only. All displacements and separation tests use unquantized
 * coordinates. Unresolved or coincident points stay together in a leaf. */
static int32_t aim_sco_order(aim_sparse_coulomb_plan *p)
{
    double lo[3], hi[3];
    memcpy(lo, p->source[0].x, sizeof(lo));
    memcpy(hi, lo, sizeof(hi));
    for (size_t i = 1; i < p->sources; ++i)
        for (int d = 0; d < 3; ++d) {
            lo[d] = fmin(lo[d], p->source[i].x[d]);
            hi[d] = fmax(hi[d], p->source[i].x[d]);
        }
    double width = 0.0;
    for (int d = 0; d < 3; ++d) width = fmax(width, hi[d] - lo[d]);
    if (!isfinite(width)) return AIM_ERR_RANGE;
    if (width == 0.0) return AIM_OK;
    for (size_t i = 0; i < p->sources; ++i) {
        uint64_t key = 0;
        for (int d = 0; d < 3; ++d) {
            const double t = (p->source[i].x[d] - lo[d])/width;
            const uint64_t a = (uint64_t)fmin(t*2097152.0, 2097151.0);
            for (int k = 0; k < 21; ++k) key |= ((a >> k) & 1u) << (3*k+d);
        }
        p->source[i].key = key;
    }
    aim_sco_source *tmp = (aim_sco_source *)malloc(p->sources*sizeof(*tmp));
    if (!tmp) return AIM_ERR_NOMEM;
    for (int k = 0; k < 8; ++k) {
        aim_sco_source *in = k % 2 ? tmp : p->source, *out = k % 2 ? p->source : tmp;
        size_t off[257] = {0};
        for (size_t i = 0; i < p->sources; ++i) ++off[((in[i].key >> (8*k)) & 255u) + 1u];
        for (int j = 1; j <= 256; ++j) off[j] += off[j-1];
        for (size_t i = 0; i < p->sources; ++i) out[off[(in[i].key >> (8*k)) & 255u]++] = in[i];
    }
    free(tmp);
    return AIM_OK;
}

static size_t aim_sco_tree(aim_sparse_coulomb_plan *p, size_t head, size_t end, int bit)
{
    const size_t id = p->n_nodes++;
    aim_sco_node *a = p->node + id;
    a->head = head;
    a->end = end;
    const aim_sco_source *s = p->source;
    double lo[3], hi[3];
    memcpy(lo, s[head].x, sizeof(lo));
    memcpy(hi, lo, sizeof(hi));
    for (size_t i = head; i < end; ++i) {
        if (s[i].degree > a->degree) a->degree = s[i].degree;
        a->width = fmax(a->width, s[i].width);
        for (int d = 0; d < 3; ++d) {
            lo[d] = fmin(lo[d], s[i].x[d]);
            hi[d] = fmax(hi[d], s[i].x[d]);
        }
    }
    double half[3];
    for (int d = 0; d < 3; ++d) {
        a->c[d] = lo[d] + 0.5*(hi[d]-lo[d]);
        half[d] = fmax(a->c[d] - lo[d], hi[d] - a->c[d]);
    }
    a->radius = aim_sco_norm(half);
    if (end-head <= AIM_SCO_LEAF) return id;
    while (bit >= 0 && (s[head].key >> bit) == (s[end-1].key >> bit)) bit -= 3;
    if (bit < 0) return id;
    for (size_t i = head; i < end;) {
        size_t j = i+1;
        while (j < end && (s[j].key >> bit) == (s[i].key >> bit)) ++j;
        a->child[a->children++] = aim_sco_tree(p, i, j, bit-3);
        i = j;
    }
    return id;
}

static int32_t aim_sco_translations(aim_sparse_coulomb_plan *p)
{
    const int m = p->order;
    p->nh = aim_sco_nh(m);
    p->index = (aim_sco_term *)calloc((size_t)p->nh, sizeof(*p->index));
    if (!p->index) return AIM_ERR_NOMEM;
    int n = 0;
    for (int x = 0; x <= m; ++x)
        for (int y = 0; y <= m-x; ++y)
            for (int z = 0; z <= m-x-y; ++z) {
                p->index[aim_tuv_idx(x,y,z)] = (aim_sco_term){0.0, x, y, z, x+y+z};
                n += aim_sco_nh(m-x-y-z);
            }
    p->shift = (aim_sco_shift *)malloc((size_t)n*sizeof(*p->shift));
    if (!p->shift) return AIM_ERR_NOMEM;
    for (int i = 0; i < p->nh; ++i) {
        const aim_sco_term a = p->index[i];
        const int nb = aim_sco_nh(m - a.l);
        for (int j = 0; j < nb; ++j) {
            const aim_sco_term b = p->index[j];
            const int k = aim_tuv_idx(a.x+b.x, a.y+b.y, a.z+b.z);
            p->shift[p->n_shift++] = (aim_sco_shift){i, j, k, b.l % 2 ? -1 : 1};
        }
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sparse_coulomb_build(
    const aim_sparse_coulomb_basis *b, int64_t n_pair, const int32_t *mu, const int32_t *nu,
    int32_t order, double kernel_tol, aim_sparse_coulomb_plan **out)
{
    if (!b || !out || !mu || !nu || n_pair < 1 || b->nao < 1 || !b->ao_term_off || !b->terms ||
        b->n_atoms < 0 || (b->n_atoms && (!b->Z || !b->xyz)) ||
        order < 0 || order > AIM_SCO_P || !isfinite(kernel_tol) || kernel_tol < 0.0 || kernel_tol >= 1.0)
        return AIM_ERR_ARG;
    if ((uint64_t)n_pair + (uint64_t)b->n_atoms > SIZE_MAX/sizeof(aim_sco_row)) return AIM_ERR_RANGE;
    aim_sparse_coulomb_plan *p = (aim_sparse_coulomb_plan *)calloc(1, sizeof(*p));
    if (!p) return AIM_ERR_NOMEM;
    p->pairs = (size_t)n_pair;
    p->rows = p->pairs + (size_t)b->n_atoms;
    p->order = order;
    p->tol = kernel_tol;
    p->factor = (double *)calloc(p->rows, sizeof(double));
    p->mass = (double *)calloc(p->rows, sizeof(double));
    p->lost = (double *)calloc(p->rows, sizeof(double));
    int32_t rc = p->factor && p->mass && p->lost ? aim_sco_sources(p, b, mu, nu) : AIM_ERR_NOMEM;
    if (rc == AIM_OK && p->sources) {
        if (p->sources > SIZE_MAX/2u/sizeof(*p->node)) rc = AIM_ERR_RANGE;
        if (rc == AIM_OK) rc = aim_sco_order(p);
        if (rc == AIM_OK) {
            p->node = (aim_sco_node *)calloc(2u*p->sources, sizeof(*p->node));
            if (!p->node) rc = AIM_ERR_NOMEM;
            else (void)aim_sco_tree(p, 0, p->sources, 60);
        }
    }
    if (rc == AIM_OK) rc = aim_sco_translations(p);
    if (rc == AIM_OK) *out = p;
    else aim_sparse_coulomb_destroy(p);
    return rc;
}

/* T_a(d) = d^a/a!. The same coefficients implement every upward shift
 * and its adjoint downward shift, even for nonzero Hermite derivatives. */
static void aim_sco_translate(aim_sco_work *w, const double from[3], const double to[3])
{
    const aim_sparse_coulomb_plan *p = w->p;
    double power[3][AIM_SCO_P+1];
    for (int d = 0; d < 3; ++d) {
        power[d][0] = 1.0;
        for (int i = 1; i <= p->order; ++i)
            power[d][i] = power[d][i-1]*(from[d]-to[d])/i;
    }
    for (int i = 0; i < p->nh; ++i) {
        const aim_sco_term a = p->index[i];
        w->translation[i] = power[0][a.x]*power[1][a.y]*power[2][a.z];
    }
}

static void aim_sco_leaf_shift(aim_sco_work *w, size_t id, int down)
{
    const aim_sparse_coulomb_plan *p = w->p;
    const aim_sco_node *a = p->node + id;
    aim_sco_local *local = w->local + id;
    for (size_t j = a->head; j < a->end; ++j) {
        const aim_sco_source *s = p->source + j;
        const int kind = s->row >= p->pairs;
        aim_sco_row *row = w->row + s->row;
        aim_sco_translate(w, s->x, a->c);
        if (down) {
            for (int t = 0; t < 2; ++t) row->error[t] += s->mass*local->error[t];
        } else local->mass[kind] += s->mass*fabs(row->weight);
        for (size_t k = s->first; k < s->first+s->count; ++k) {
            const aim_sco_term h = p->term[k];
            if (h.l > p->order) continue;
            const int count = aim_sco_nh(p->order - h.l);
            for (int b = 0; b < count; ++b) {
                const aim_sco_term t = p->index[b];
                const int u = 2*aim_tuv_idx(h.x+t.x, h.y+t.y, h.z+t.z);
                const double value = h.q*w->translation[b];
                if (down) {
                    row->far_value[0] += value*local->field[u];
                    row->far_value[1] += value*local->field[u+1];
                } else local->moment[u+kind] += value*row->weight;
            }
        }
    }
}

static void aim_sco_pass(aim_sco_work *w, int down)
{
    const aim_sparse_coulomb_plan *p = w->p;
    for (size_t i = 0; i < p->n_nodes; ++i) {
        const size_t id = down ? i : p->n_nodes-1-i;
        const aim_sco_node *a = p->node + id;
        aim_sco_local *parent = w->local + id;
        if (!a->children) aim_sco_leaf_shift(w, id, down);
        for (int c = 0; c < a->children; ++c) {
            const size_t branch = a->child[c];
            aim_sco_local *child = w->local + branch;
            aim_sco_translate(w, p->node[branch].c, a->c);
            for (int t = 0; t < 2; ++t) {
                if (down) child->error[t] += parent->error[t];
                else parent->mass[t] += child->mass[t];
            }
            for (int j = 0; j < p->n_shift; ++j) {
                const aim_sco_shift k = p->shift[j];
                const double v = w->translation[k.b];
                for (int t = 0; t < 2; ++t) {
                    if (down) child->field[2*k.a+t] += v*parent->field[2*k.sum+t];
                    else parent->moment[2*k.sum+t] += v*child->moment[2*k.a+t];
                }
            }
        }
    }
}

/* For separation R, |u| <= a+b, the azimuthal mean of
 * 1 / (R + (e_R+i e_perp).u) equals 1/|R e_R + u|. Each linear
 * factor has modulus at most |u|. Differentiating the geometric series
 * l times bounds the omitted total-degree tail by
 *   l! choose(P+1,l) eta^(P+1-l) / d^(l+1),  eta=(a+b)/R, d=R-a-b.
 * For l>P use the entire point derivative bound l!/d^(l+1).
 *
 * Penetration is the derivative of erfc(sqrt(lambda)r)/r. Use its
 * integral of exp(-t^2 r^2) from sqrt(lambda) to infinity. Pairing j
 * derivatives in the Gaussian polynomial gives the absolute majorant
 *   sum_j [l! 2^(l-2j) / (j! (l-2j)!)] E_(l-j)(x) / d^(l+1),
 * E_n = 2/sqrt(pi) int_x^infty t^(2n) exp(-t^2) dt.
 * Taking x=min(24,d/sqrt(max widths sum)) only increases that tail.
 * Exact-arithmetic bounds, evaluated here as floating point estimates.
 * All degrees use bohr as unit length. */
static int aim_sco_far_bound(const aim_sparse_coulomb_plan *p, const aim_sco_node *a,
                             const aim_sco_node *b, double R, double *taylor, double *penetration)
{
    const double radius = a->radius+b->radius, d = R-radius;
    if (!(d > 0.0) || !isfinite(R) || p->tol == 0.0) return 0;
    const double eta = radius/R;
    if (pow(eta, p->order+1) > p->tol) return 0;
    const int L = a->degree + b->degree;
    const double width = a->width+b->width;
    double tail[AIM_SCO_L+1] = {0};
    if (width > 0.0) {
        const double x = fmin(24.0, d/sqrt(width));
        tail[0] = erfc(x);
        if (tail[0] > p->tol) return 0;
        double v = x*exp(-x*x)/AIM_SQRT_PI;
        for (int l = 1; l <= L; ++l) {
            tail[l] = (l-0.5)*tail[l-1] + v;
            v *= x*x;
        }
    }
    double geom = 0.0, gaussian = 0.0, scale = 1.0, fact = 1.0, choose = 1.0;
    for (int l = 0; l <= L; ++l) {
        if (l) {
            scale /= d;
            fact *= l;
            if (l <= p->order) choose *= (double)(p->order+2-l)/l;
        }
        const double series = l > p->order ? 1.0 : choose*pow(eta, p->order+1-l);
        const double t = fact*scale*series;
        double c = ldexp(1.0, l), g = 0.0;
        for (int j = 0; j <= l/2; ++j) {
            g += c*tail[l-j];
            c *= (double)((l-2*j)*(l-2*j-1))/(4.0*(j+1));
        }
        g *= scale;
        if (!isfinite(t) || !isfinite(g)) return 0;
        geom = fmax(geom, t);
        gaussian = fmax(gaussian, g);
        if (geom+gaussian > p->tol) return 0;
    }
    *taylor = geom/d;
    *penetration = gaussian/d;
    return isfinite(*taylor + *penetration);
}

/* A single mutual cell contraction. Moments use derivatives with respect
 * to the source centre, giving (-1)^|b| on the second cell. The second
 * update is exactly the transpose of the first truncated operator. */
static int aim_sco_far(aim_sco_work *w, size_t ia, size_t ib)
{
    const aim_sparse_coulomb_plan *p = w->p;
    const aim_sco_node *a = p->node + ia, *b = p->node + ib;
    double x[3], t, g;
    for (int d = 0; d < 3; ++d) x[d] = a->c[d] - b->c[d];
    const double r = aim_sco_norm(x);
    if (!aim_sco_far_bound(p, a, b, r, &t, &g)) return 0;
    double seed[AIM_SCO_P+1];
    seed[0] = 1.0/r;
    for (int n = 1; n <= p->order; ++n) seed[n] = -(2*n-1)*seed[n-1]/r/r;
    aim_hermite_seeded_R(p->order, x[0], x[1], x[2], seed, w->R);
    if (!aim_all_finite(w->R, (size_t)p->nh)) return 0;
    aim_sco_local *u = w->local + ia, *v = w->local + ib;
    for (int i = 0; i < p->n_shift; ++i) {
        const aim_sco_shift m = p->shift[i];
        const double f = m.sign*w->R[m.sum];
        for (int k = 0; k < 2; ++k) {
            u->field[2*m.a+k] += f*v->moment[2*m.b+k];
            v->field[2*m.b+k] += f*u->moment[2*m.a+k];
        }
    }
    for (int k = 0; k < 2; ++k) {
        u->error[k] += (t+g)*v->mass[k];
        v->error[k] += (t+g)*u->mass[k];
    }
    ++w->report.n_far;
    w->report.max_taylor = fmax(w->report.max_taylor, t);
    w->report.max_penetration = fmax(w->report.max_penetration, g);
    return 1;
}

static int32_t aim_sco_near(aim_sco_work *w, size_t i, size_t j)
{
    const aim_sparse_coulomb_plan *p = w->p;
    const aim_sco_source *a = p->source+i, *b = p->source+j;
    const int ka = a->row >= p->pairs, kb = b->row >= p->pairs;
    if (i == j && ka) return AIM_OK;
    double x[3], value = 0.0;
    for (int d = 0; d < 3; ++d) x[d] = a->x[d] - b->x[d];
    const double r = aim_sco_norm(x);
    if (!isfinite(r)) return AIM_ERR_RANGE;
    if (ka && kb) {
        if (r == 0.0) return AIM_ERR_RANGE;
        value = 1.0/r;
    } else {
        const double z = 1.0/(a->width+b->width);
        if (!(z > 0.0) || !isfinite(z) || !isfinite(z*r*r)) return AIM_ERR_RANGE;
        const int L = a->degree + b->degree;
        double seed[AIM_SCO_L+1];
        aim_boys_vec(L, z*r*r, seed);
        double factor = 2.0*sqrt(z)/AIM_SQRT_PI;
        for (int l = 0; l <= L; ++l) {
            seed[l] *= factor;
            factor *= -2.0*z;
        }
        aim_hermite_seeded_quartet_R(L, x[0], x[1], x[2], seed, w->R);
        for (size_t m = a->first; m < a->first+a->count; ++m) {
            const aim_sco_term u = p->term[m];
            for (size_t n = b->first; n < b->first+b->count; ++n) {
                const aim_sco_term v = p->term[n];
                const int h = aim_tuv_idx(u.x+v.x, u.y+v.y, u.z+v.z);
                value += u.q*(v.l % 2 ? -v.q : v.q)*w->R[h];
            }
        }
    }
    if (!isfinite(value)) return AIM_ERR_RANGE;
    aim_sco_row *u = w->row+a->row, *v = w->row+b->row;
    u->near_value[kb] += value*v->weight;
    if (i != j) v->near_value[ka] += value*u->weight;
    ++w->report.n_near;
    return AIM_OK;
}

static int32_t aim_sco_visit(aim_sco_work *w, size_t ia, size_t ib)
{
    const aim_sco_node *a = w->p->node+ia, *b = w->p->node+ib;
    ++w->report.n_visits;
    if (ia != ib && aim_sco_far(w, ia, ib)) return AIM_OK;
    if (!a->children && !b->children) {
        for (size_t i = a->head; i < a->end; ++i)
            for (size_t j = ia == ib ? i : b->head; j < b->end; ++j) {
                const int32_t rc = aim_sco_near(w, i, j);
                if (rc != AIM_OK) return rc;
            }
    } else if (ia == ib) {
        for (int i = 0; i < a->children; ++i)
            for (int j = i; j < a->children; ++j) {
                const int32_t rc = aim_sco_visit(w, a->child[i], a->child[j]);
                if (rc != AIM_OK) return rc;
            }
    } else {
        const int split_a = !b->children || (a->children && a->radius >= b->radius);
        const aim_sco_node *branch = split_a ? a : b;
        for (int i = 0; i < branch->children; ++i) {
            const int32_t rc = aim_sco_visit(w, split_a ? branch->child[i] : ia,
                                             split_a ? ib : branch->child[i]);
            if (rc != AIM_OK) return rc;
        }
    }
    return AIM_OK;
}

/* If a Hermite coefficient underflows, the Fourier integral of 4*pi/k^2
 * times exp(-k^2/(4 lambda)) times |k|^l bounds the omitted derivative
 * at ANY separation, including coincidence. lambda <= max electronic p.
 * K_l = 2^(l+1) Gamma((l+1)/2) p^((l+1)/2)/pi. */
static int32_t aim_sco_loss(aim_sco_work *w)
{
    const aim_sparse_coulomb_plan *p = w->p;
    double loss = 0.0, mass[2] = {0};
    int any = 0;
    for (size_t i = 0; i < p->rows; ++i) {
        if (p->lost[i] > 0.0) any = 1;
        const double wt = fabs(w->row[i].weight);
        loss += wt*p->lost[i];
        mass[i >= p->pairs] += wt*p->mass[i];
    }
    if (!any) return AIM_OK;
    double k[AIM_SCO_L+1];
    k[0] = 2.0*sqrt(p->max_p)/AIM_SQRT_PI;
    k[1] = 4.0*p->max_p/AIM_PI;
    double bound = k[0];
    for (int l = 1; l <= 2*p->degree; ++l) {
        if (l >= 2) k[l] = 2.0*(l-1)*p->max_p*k[l-2];
        bound = fmax(bound, k[l]);
    }
    if (!isfinite(bound)) return AIM_ERR_PRECISION;
    for (size_t i = 0; i < p->rows; ++i) {
        const double je = bound*p->lost[i]*(mass[0]+loss) + (bound*loss)*p->mass[i];
        const double ve = bound*p->lost[i]*mass[1];
        w->row[i].error[0] += je;
        w->row[i].error[1] += ve;
        w->report.max_primitive_loss = fmax(w->report.max_primitive_loss, fmax(je, ve));
    }
    return AIM_OK;
}

static int32_t aim_sco_finish(aim_sco_work *w)
{
    const aim_sparse_coulomb_plan *p = w->p;
    aim_sparse_coulomb_report *r = &w->report;
    r->n_nodes = p->n_nodes;
    r->n_sources = p->sources;
    for (size_t i = 0; i < p->rows; ++i) {
        const aim_sco_row *a = w->row + i;
        const double x = a->weight;
        for (int t = 0; t < 2; ++t)
            if (!isfinite(a->near_value[t]+a->far_value[t]) || !isfinite(a->error[t])) return AIM_ERR_RANGE;
        if (i < p->pairs) {
            r->near_ee += 0.5*x*a->near_value[AIM_SCO_E];
            r->far_ee += 0.5*x*a->far_value[AIM_SCO_E];
            r->near_en += x*a->near_value[AIM_SCO_N];
            r->far_en += x*a->far_value[AIM_SCO_N];
            r->ee_error += 0.5*fabs(x)*a->error[AIM_SCO_E];
            r->en_error += fabs(x)*a->error[AIM_SCO_N];
            r->max_j_error = fmax(r->max_j_error, a->error[AIM_SCO_E]);
            r->max_vne_error = fmax(r->max_vne_error, a->error[AIM_SCO_N]);
        } else {
            r->near_nn += 0.5*x*a->near_value[AIM_SCO_N];
            r->far_nn += 0.5*x*a->far_value[AIM_SCO_N];
            r->en_reciprocal += x*(a->near_value[AIM_SCO_E] + a->far_value[AIM_SCO_E]);
            r->nn_error += 0.5*fabs(x)*a->error[AIM_SCO_N];
        }
    }
    r->ee = r->near_ee+r->far_ee;
    r->en = r->near_en+r->far_en;
    r->nn = r->near_nn+r->far_nn;
    if (!isfinite(r->ee) || !isfinite(r->en) || !isfinite(r->nn) || !isfinite(r->en_reciprocal) ||
        !isfinite(r->ee_error) || !isfinite(r->en_error) || !isfinite(r->nn_error)) return AIM_ERR_RANGE;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_sparse_coulomb_apply(
    const aim_sparse_coulomb_plan *p, const double *D, double *J, double *Vne,
    double *J_error, double *Vne_error, aim_sparse_coulomb_report *report)
{
    if (!p || !D || !J || !report || !aim_all_finite(D, p->pairs)) return AIM_ERR_ARG;
    const size_t nodes = p->n_nodes ? p->n_nodes : 1u;
    const size_t stride = 4u*(size_t)p->nh;
    if (nodes > SIZE_MAX/stride/sizeof(double) || nodes > SIZE_MAX/sizeof(aim_sco_local))
        return AIM_ERR_RANGE;
    aim_sco_work w = {.p = p};
    w.row = (aim_sco_row *)calloc(p->rows, sizeof(*w.row));
    w.local = (aim_sco_local *)calloc(nodes, sizeof(*w.local));
    double *buf = (double *)calloc(nodes*stride, sizeof(*buf));
    const int L = 2*p->degree > p->order ? 2*p->degree : p->order;
    w.R = (double *)malloc((size_t)aim_sco_nh(L)*sizeof(double));
    w.translation = (double *)malloc((size_t)p->nh*sizeof(double));
    int32_t rc = AIM_ERR_NOMEM;
    if (!w.row || !w.local || !buf || !w.R || !w.translation) goto done;
    for (size_t i = 0; i < p->rows; ++i) {
        w.row[i].weight = p->factor[i]*(i < p->pairs ? D[i] : 1.0);
        if (!isfinite(w.row[i].weight)) { rc = AIM_ERR_RANGE; goto done; }
    }
    for (size_t i = 0; i < nodes; ++i) {
        w.local[i].moment = buf + i*stride;
        w.local[i].field = buf + i*stride + stride/2u;
    }
    if (p->sources) {
        if (p->tol > 0.0) aim_sco_pass(&w, 0);
        rc = aim_sco_visit(&w, 0, 0);
        if (rc != AIM_OK) goto done;
        if (p->tol > 0.0) aim_sco_pass(&w, 1);
    }
    rc = aim_sco_loss(&w);
    if (rc == AIM_OK) rc = aim_sco_finish(&w);
    if (rc == AIM_OK) {
        for (size_t i = 0; i < p->pairs; ++i) {
            J[i] = w.row[i].near_value[AIM_SCO_E]+w.row[i].far_value[AIM_SCO_E];
            if (Vne) Vne[i] = w.row[i].near_value[AIM_SCO_N]+w.row[i].far_value[AIM_SCO_N];
            if (J_error) J_error[i] = w.row[i].error[AIM_SCO_E];
            if (Vne_error) Vne_error[i] = w.row[i].error[AIM_SCO_N];
        }
        *report = w.report;
    }
done:
    free(w.row);
    free(w.local);
    free(buf);
    free(w.R);
    free(w.translation);
    return rc;
}

AIM_INTERNAL int32_t aim_sparse_coulomb_response(
    const aim_sparse_coulomb_plan *p, const double *D, const double *Dx, const double *Dy,
    const double *Dxy, double *Jy, aim_sparse_coulomb_variation *out)
{
    if (!p || !D || !Dx || !Dy || !Dxy || !out || !aim_all_finite(Dx, p->pairs) ||
        !aim_all_finite(Dxy, p->pairs)) return AIM_ERR_ARG;
    const size_t n = p->pairs;
    if (n > SIZE_MAX/6u/sizeof(double)) return AIM_ERR_RANGE;
    double *J = (double *)malloc(6u*n*sizeof(double));
    if (!J) return AIM_ERR_NOMEM;
    double *V = J+n, *jerr = V+n, *verr = jerr+n, *action = verr+n, *aerr = action+n;
    aim_sparse_coulomb_report r;
    int32_t rc = aim_sparse_coulomb_apply(p, D, J, V, jerr, verr, &r);
    if (rc == AIM_OK) rc = aim_sparse_coulomb_apply(p, Dy, action, NULL, aerr, NULL, &r);
    if (rc == AIM_OK) {
        aim_sparse_coulomb_variation v = {0};
        for (size_t i = 0; i < n; ++i) {
            const double x = p->factor[i]*Dx[i], xy = p->factor[i]*Dxy[i];
            v.d_ee += x*J[i];
            v.d_en += x*V[i];
            v.d2_ee += x*action[i] + xy*J[i];
            v.d2_en += xy*V[i];
            v.d_error += fabs(x)*(jerr[i]+verr[i]);
            v.d2_error += fabs(x)*aerr[i] + fabs(xy)*(jerr[i]+verr[i]);
        }
        if (!isfinite(v.d_ee) || !isfinite(v.d_en) || !isfinite(v.d2_ee) ||
            !isfinite(v.d2_en) || !isfinite(v.d_error) || !isfinite(v.d2_error)) rc = AIM_ERR_RANGE;
        else {
            if (Jy) memcpy(Jy, action, n*sizeof(double));
            *out = v;
        }
    }
    free(J);
    return rc;
}
