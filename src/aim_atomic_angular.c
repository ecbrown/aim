/*
 * aim_atomic_angular.c -- field-free atomic LS and J-parity representations
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

/* hbar = 1. The site group's finite rotations alone do not imply these
 * symmetries. The determinant space and the actual scalar Hamiltonian
 * have separate closure tests. */
static int aim_atomic_valid_m(int j2, int m2)
{
    return m2 >= -j2 && m2 <= j2 && (j2 - m2) % 2 == 0;
}

static double aim_atomic_up(int j2, int m2)
{
    return 0.5 * sqrt((double)(j2 - m2) * (j2 + m2 + 2));
}

/* In the real shell of aim_wfn_core.c the positive index is cosine,
 * negative sine, neither with a Condon-Shortley sign. */
static void aim_atomic_harmonic(int l, int m, int spin, double amplitude, aim_atomic_column *col)
{
    if (amplitude == 0.0) return;
    if (m == 0) {
        col->re[2 * (l == 1 ? 2 : l) + spin] = amplitude;
        return;
    }
    const int a = abs(m);
    const int cosine = l == 1 ? 0 : l + a;
    const int sine = l == 1 ? 1 : l - a;
    const double w = (m > 0 && a % 2 ? -amplitude : amplitude) / sqrt(2.0);
    col->re[2 * cosine + spin] = w;
    col->im[2 * sine + spin] = m < 0 ? -w : w;
}

AIM_INTERNAL int32_t aim_atomic_shell_column(const aim_atomic_orbital *o, aim_atomic_column *out)
{
    if (!o || !out || o->l < 0 || o->radial < 0 || (o->phase != 1 && o->phase != -1))
        return AIM_ERR_ARG;
    if (o->l > AIM_MAX_ANGULAR_MOMENTUM) return AIM_ERR_UNSUPPORTED;
    const int l = o->l, m = o->two_m, ls = o->two_j == -1;
    const int j = ls ? 2 * l : o->two_j;
    if (ls ? (o->two_ms != -1 && o->two_ms != 1) :
        (o->two_ms != 0 || j < 1 || (j != 2 * l - 1 && j != 2 * l + 1))) return AIM_ERR_ARG;
    if (!aim_atomic_valid_m(j, m)) return AIM_ERR_ARG;
    aim_atomic_column col = {0};
    col.parity = l % 2 ? -1 : 1;
    col.z = 0.5 * m;
    col.raise = aim_atomic_up(j, m);
    col.lower = aim_atomic_up(j, -m);
    if (ls) {
        const int spin = o->two_ms < 0;
        aim_atomic_harmonic(l, m / 2, spin, o->phase, &col);
        col.time_reverse_phase = (m / 2 + spin) % 2 ? -o->phase : o->phase;
    } else {
        const double a = sqrt((double)(2 * l + 1 + m) / (4 * l + 2));
        const double b = sqrt((double)(2 * l + 1 - m) / (4 * l + 2));
        const int upper = j == 2 * l + 1;
        col.kappa = upper ? -l - 1 : l;
        aim_atomic_harmonic(l, (m - 1) / 2, 0, o->phase * (upper ? a : -b), &col);
        aim_atomic_harmonic(l, (m + 1) / 2, 1, o->phase * (upper ? b : a), &col);
        /* T(a,b)=(-b*,a*). The small component i Omega_{-kappa,m}
         * acquires two additional minus signs, from conjugation and l'. */
        col.time_reverse_phase = (l + (j - m) / 2) % 2 ? -o->phase : o->phase;
    }
    *out = col;
    return AIM_OK;
}

typedef struct aim_atomic_det {
    int32_t m, ms, parity;
    size_t head;
} aim_atomic_det;

typedef struct aim_atomic_move {
    int32_t from, to, spin;
    double value;
    size_t next;
} aim_atomic_move;

struct aim_atomic_space {
    int32_t n_det, ls;
    size_t n_move;
    aim_atomic_det *det;
    aim_atomic_move *move;
};

typedef struct aim_atomic_key {
    uint64_t mask;
    int32_t index;
} aim_atomic_key;

static int aim_atomic_key_cmp(const void *left, const void *right)
{
    const aim_atomic_key *a = (const aim_atomic_key *)left;
    const aim_atomic_key *b = (const aim_atomic_key *)right;
    return (a->mask > b->mask) - (a->mask < b->mask);
}

static int aim_atomic_count(uint64_t x)
{
    int n = 0;
    while (x) { x &= x - 1u; ++n; }
    return n;
}

AIM_INTERNAL void aim_atomic_space_destroy(aim_atomic_space *s)
{
    if (s) {
        free(s->move);
        free(s->det);
        free(s);
    }
}

/* An entire angular shell per radial function. Arbitrary orbital order,
 * including adjacent (u,Tu) pairs. Both raising and lowering must exist. */
static int32_t aim_atomic_neighbours(int n, const aim_atomic_orbital *orb, int neighbours[64][4])
{
    const int ls = orb[0].two_j == -1;
    for (int p = 0; p < n; ++p) {
        const aim_atomic_orbital *a = orb + p;
        aim_atomic_column col;
        int32_t rc = aim_atomic_shell_column(a, &col);
        if (rc != AIM_OK) return rc;
        if (ls != (a->two_j == -1)) return AIM_ERR_ARG;
        for (int t = 0; t < 4; ++t) neighbours[p][t] = -1;
        for (int q = 0; q < n; ++q) {
            const aim_atomic_orbital *b = orb + q;
            if (a->radial != b->radial || a->l != b->l || a->two_j != b->two_j) continue;
            for (int t = 0; t < (ls ? 4 : 2); ++t) {
                const int step = t % 2 ? -2 : 2;
                if (b->two_m == a->two_m + (t < 2 ? step : 0) &&
                    b->two_ms == a->two_ms + (t >= 2 ? step : 0)) neighbours[p][t] = q;
            }
            if (p != q && a->two_m == b->two_m && a->two_ms == b->two_ms) return AIM_ERR_ARG;
        }
        if ((col.raise > 0.0 && neighbours[p][0] < 0) || (col.lower > 0.0 && neighbours[p][1] < 0) ||
            (ls && neighbours[p][a->two_ms == -1 ? 2 : 3] < 0)) return AIM_ERR_UNSUPPORTED;
    }
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_atomic_space_create(
    int32_t n_orb, const aim_atomic_orbital *orb, int32_t n_det, const uint64_t *mask, aim_atomic_space **out)
{
    if (!out || !orb || !mask || n_orb < 1 || n_det < 1) return AIM_ERR_ARG;
    if (n_orb > 64) return AIM_ERR_UNSUPPORTED;
    int neighbours[64][4];
    int32_t rc = aim_atomic_neighbours(n_orb, orb, neighbours);
    if (rc != AIM_OK) return rc;
    const int ne = aim_atomic_count(mask[0]), ls = orb[0].two_j == -1;
    const size_t n = (size_t)n_det, per_det = (size_t)(ls + 1) * (size_t)ne;
    if (n > SIZE_MAX / sizeof(aim_atomic_key) || n > SIZE_MAX / sizeof(aim_atomic_det) ||
        (per_det && n > SIZE_MAX / sizeof(aim_atomic_move) / per_det)) return AIM_ERR_RANGE;
    aim_atomic_space *s = (aim_atomic_space *)calloc(1, sizeof(*s));
    if (!s) return AIM_ERR_NOMEM;
    s->ls = ls;
    s->n_det = n_det;
    aim_atomic_key *keys = (aim_atomic_key *)malloc(n * sizeof(*keys));
    s->det = (aim_atomic_det *)calloc(n, sizeof(*s->det));
    if (per_det) s->move = (aim_atomic_move *)malloc(n * per_det * sizeof(*s->move));
    if (!keys || !s->det || (per_det && !s->move)) { rc = AIM_ERR_NOMEM; goto done; }
    for (int i = 0; i < n_det; ++i) {
        if ((n_orb < 64 && (mask[i] >> n_orb)) || aim_atomic_count(mask[i]) != ne) {
            rc = AIM_ERR_ARG;
            goto done;
        }
        keys[i] = (aim_atomic_key){mask[i], i};
        s->det[i].head = SIZE_MAX;
        s->det[i].parity = 1;
    }
    qsort(keys, n, sizeof(*keys), aim_atomic_key_cmp);
    for (int i = 1; i < n_det; ++i)
        if (keys[i].mask == keys[i - 1].mask) { rc = AIM_ERR_ARG; goto done; }
    for (int i = 0; i < n_det; ++i) {
        for (int p = 0; p < n_orb; ++p) {
            const uint64_t bp = UINT64_C(1) << p;
            if (!(mask[i] & bp)) continue;
            const aim_atomic_orbital *a = orb + p;
            s->det[i].m += a->two_m;
            s->det[i].ms += a->two_ms;
            if (a->l % 2) s->det[i].parity *= -1;
            for (int t = 0; t < (ls ? 4 : 2); ++t) {
                const int q = neighbours[p][t];
                if (q < 0) continue;
                const uint64_t bq = UINT64_C(1) << q;
                if (mask[i] & bq) continue;
                const aim_atomic_key key = {mask[i] ^ bp ^ bq, 0};
                const aim_atomic_key *dest = (const aim_atomic_key *)bsearch(
                    &key, keys, n, sizeof(*keys), aim_atomic_key_cmp);
                /* A GAS truncation must commute with both ladder directions.
                 * Dropping the escaping move would alter the Casimir. */
                if (!dest) { rc = AIM_ERR_UNSUPPORTED; goto done; }
                if (t % 2) continue;
                const uint64_t between = ((bp - 1u) ^ (bq - 1u)) & ~(bp | bq);
                const int sign = (aim_atomic_count(mask[i] & between) % 2 ? -1 : 1) * a->phase * orb[q].phase;
                const double w = t == 2 ? 1.0 : aim_atomic_up(ls ? 2 * a->l : a->two_j, a->two_m);
                const int j = dest->index;
                s->move[s->n_move] = (aim_atomic_move){i, j, t == 2, sign * w, s->det[j].head};
                s->det[j].head = s->n_move++;
            }
        }
    }
    *out = s;
done:
    free(keys);
    if (rc != AIM_OK) aim_atomic_space_destroy(s);
    return rc;
}

AIM_INTERNAL int32_t aim_atomic_scalar_check(
    const aim_atomic_space *s, const double *h_re, const double *h_im, double tol, double *defect)
{
    if (!s || !h_re || !h_im || !defect || !isfinite(tol) || tol < 0.0) return AIM_ERR_ARG;
    const size_t n = (size_t)s->n_det;
    if (n > SIZE_MAX / sizeof(double) / n) return AIM_ERR_RANGE;
    if (!aim_all_finite(h_re, n * n) || !aim_all_finite(h_im, n * n)) return AIM_ERR_RANGE;
    double *dr = (double *)calloc(2u * n, sizeof(double));
    if (!dr) return AIM_ERR_NOMEM;
    double *di = dr + n, worst = 0.0;
    for (size_t j = 0; j < n; ++j) {
        for (size_t i = 0; i < n; ++i) {
            const size_t ij = i * n + j, ji = j * n + i;
            worst = fmax(worst, hypot(h_re[ij] - h_re[ji], h_im[ij] + h_im[ji]));
            const double m = 0.5 * (s->det[i].m - s->det[j].m);
            const double ms = 0.5 * (s->det[i].ms - s->det[j].ms);
            const double p = s->det[i].parity - s->det[j].parity;
            const double dz = fmax(fabs(p), fmax(fabs(m), fabs(ms)));
            if (dz > 0.0) worst = fmax(worst, dz * hypot(h_re[ij], h_im[ij]));
        }
        /* [A+,H][:,j] for each generator family. Hermiticity supplies A-. */
        for (int t = 0; t <= s->ls; ++t) {
            memset(dr, 0, 2u * n * sizeof(double));
            for (size_t k = 0; k < s->n_move; ++k) {
                const aim_atomic_move *e = &s->move[k];
                if (e->spin != t) continue;
                const size_t from = (size_t)e->from, to = (size_t)e->to;
                dr[to] += e->value * h_re[from * n + j];
                di[to] += e->value * h_im[from * n + j];
                if (from == j) {
                    for (size_t i = 0; i < n; ++i) {
                        dr[i] -= e->value * h_re[i * n + to];
                        di[i] -= e->value * h_im[i * n + to];
                    }
                }
            }
            for (size_t i = 0; i < n; ++i) {
                if (!isfinite(dr[i]) || !isfinite(di[i])) { free(dr); return AIM_ERR_RANGE; }
                worst = fmax(worst, hypot(dr[i], di[i]));
            }
        }
    }
    free(dr);
    if (!isfinite(worst)) return AIM_ERR_RANGE;
    *defect = worst;
    return worst <= tol ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

static int aim_atomic_dimension(const aim_atomic_term *t)
{
    if (!t || (t->parity != -1 && t->parity != 1)) return 0;
    if (t->two_j == -1) {
        if (t->l < 0 || t->l > 64 * AIM_MAX_ANGULAR_MOMENTUM || t->two_s < 0 || t->two_s > 64) return 0;
        return (2 * t->l + 1) * (t->two_s + 1);
    }
    if (t->two_j < 0 || t->two_j > 64 * (2 * AIM_MAX_ANGULAR_MOMENTUM + 1) ||
        t->l != -1 || t->two_s != -1) return 0;
    return t->two_j + 1;
}

AIM_INTERNAL void aim_atomic_sector_free(aim_atomic_sector *sector)
{
    if (!sector) return;
    free(sector->basis);
    memset(sector, 0, sizeof(*sector));
}

/* Check the full ladder identities, including the top and bottom kernels.
 * Different M (or ML,MS) have disjoint support. For a fixed member the
 * different radial copies must be orthonormal. */
static int32_t aim_atomic_ladder_check(const aim_atomic_space *s, const aim_atomic_sector *sec)
{
    const int ns = s->ls ? sec->term.two_s + 1 : 1;
    const int nx = sec->n_member / ns;
    const size_t nc = (size_t)sec->n_copy, n = (size_t)s->n_det;
    const double tol = 1e-9;
    double *scratch = (double *)malloc(2u * n * sizeof(*scratch));
    if (!scratch) return AIM_ERR_NOMEM;
    double *up = scratch, *down = scratch + n;
    int32_t rc = AIM_OK;
    for (int k = 0; k < sec->n_member && rc == AIM_OK; ++k) {
        const double *b = sec->basis + (size_t)k * n * nc;
        for (size_t a = 0; a < nc && rc == AIM_OK; ++a) {
            for (size_t c = 0; c <= a; ++c) {
                double overlap = 0.0;
                for (size_t i = 0; i < n; ++i) overlap += b[i * nc + a] * b[i * nc + c];
                if (!(fabs(overlap - (a == c ? 1.0 : 0.0)) <= tol)) rc = AIM_ERR_CONVERGE;
            }
            for (int t = 0; t <= s->ls; ++t) {
                const int stride = t ? 1 : ns;
                const int j = (t ? ns : nx) - 1, m = 2 * (t ? k % ns : k / ns) - j;
                memset(scratch, 0, 2u * n * sizeof(double));
                for (size_t p = 0; p < s->n_move; ++p) {
                    const aim_atomic_move *e = &s->move[p];
                    if (e->spin != t) continue;
                    up[e->to] += e->value * b[(size_t)e->from * nc + a];
                    down[e->from] += e->value * b[(size_t)e->to * nc + a];
                }
                const double u = aim_atomic_up(j, m), d = aim_atomic_up(j, -m);
                const size_t step = (size_t)stride * n * nc;
                double residual = 0.0;
                for (size_t i = 0; i < n; ++i) {
                    const double *x = b + i * nc + a;
                    if (u) up[i] -= u * *(x + step);
                    if (d) down[i] -= d * *(x - step);
                    residual += up[i] * up[i] + down[i] * down[i];
                }
                if (!(residual <= tol * tol)) rc = AIM_ERR_CONVERGE;
            }
        }
    }
    free(scratch);
    return rc;
}

/* At M=J, J-J+ = J^2 - J(J+1). Its kernel consists of all highest
 * weights of the requested J. For LS use L-L+ + S-S+ at (L,S).
 * Both terms are positive semidefinite, so this selects their joint
 * kernel with no polynomial filter or arbitrary splitting of copies. */
AIM_INTERNAL int32_t aim_atomic_sector_build(
    const aim_atomic_space *s, const aim_atomic_term *term, aim_atomic_sector *out)
{
    const int dim = aim_atomic_dimension(term);
    if (!s || !out || out->basis || !dim || s->ls != (term->two_j == -1)) return AIM_ERR_ARG;
    const int j = s->ls ? 2 * term->l : term->two_j, spin = s->ls ? term->two_s : 0;
    const size_t n = (size_t)s->n_det;
    int32_t *idx = (int32_t *)malloc(n * sizeof(*idx));
    if (!idx) return AIM_ERR_NOMEM;
    int32_t rc = AIM_OK, nh = 0, copies = 0;
    double *g = NULL, *eval = NULL, *v = NULL;
    aim_atomic_sector sec = {*term, s->n_det, dim, 0, NULL};
    for (size_t i = 0; i < n; ++i) {
        const aim_atomic_det *a = s->det + i;
        idx[i] = -1;
        if (a->parity != term->parity) continue;
        /* Highest-weight multiplicity by differences of fixed-M counts. */
        if (a->m == j && a->ms == spin) { idx[i] = nh++; ++copies; }
        if (a->m == j + 2 && a->ms == spin) --copies;
        if (s->ls && a->ms == spin + 2) {
            if (a->m == j) --copies;
            if (a->m == j + 2) ++copies;
        }
    }
    if (copies < 0 || copies > nh || copies > s->n_det / dim) { rc = AIM_ERR_CONVERGE; goto done; }
    if (!copies) goto done;
    const size_t h = (size_t)nh, nc = (size_t)copies;
    if (h > SIZE_MAX / sizeof(double) / h || n > SIZE_MAX / sizeof(double) / nc / (size_t)dim) {
        rc = AIM_ERR_RANGE;
        goto done;
    }
    g = (double *)calloc(h * h, sizeof(*g));
    v = (double *)malloc(h * h * sizeof(*v));
    eval = (double *)malloc(h * sizeof(*eval));
    if (!g || !v || !eval) { rc = AIM_ERR_NOMEM; goto done; }
    for (size_t i = 0; i < n; ++i) {
        for (size_t p = s->det[i].head; p != SIZE_MAX; p = s->move[p].next) {
            const aim_atomic_move *a = s->move + p;
            const int32_t row = idx[a->from];
            if (row < 0) continue;
            for (size_t q = s->det[i].head; q != SIZE_MAX; q = s->move[q].next) {
                const aim_atomic_move *b = s->move + q;
                const int32_t col = idx[b->from];
                if (col >= 0 && a->spin == b->spin)
                    g[(size_t)row * h + (size_t)col] += a->value * b->value;
            }
        }
    }
    rc = aim_dsyev(nh, g, eval, v);
    if (rc != AIM_OK) goto done;
    /* The first nonzero Casimir difference is at least 2 in hbar^2. */
    if (!aim_all_finite(eval, h) || fabs(eval[0]) > 1e-9 || fabs(eval[copies - 1]) > 1e-9 ||
        (copies < nh && eval[copies] < 1.0)) { rc = AIM_ERR_CONVERGE; goto done; }
    sec.n_copy = copies;
    sec.basis = (double *)calloc(n * nc * (size_t)dim, sizeof(double));
    if (!sec.basis) { rc = AIM_ERR_NOMEM; goto done; }
    double *highest = sec.basis + (size_t)(dim - 1) * n * nc;
    for (size_t i = 0; i < n; ++i)
        if (idx[i] >= 0) memcpy(highest + i * nc, v + (size_t)idx[i] * h, nc * sizeof(double));
    for (int k = dim - 2; k >= 0; --k) {
        const int ns = spin + 1;
        const int t = k % ns < spin;
        const int m = 2 * (t ? k % ns : k / ns) - (t ? spin : j);
        const double denom = aim_atomic_up(t ? spin : j, m);
        const double *src = sec.basis + (size_t)(k + (t ? 1 : ns)) * n * nc;
        double *dst = sec.basis + (size_t)k * n * nc;
        for (size_t p = 0; p < s->n_move; ++p) {
            const aim_atomic_move *e = &s->move[p];
            if (e->spin != t) continue;
            for (size_t a = 0; a < nc; ++a)
                dst[(size_t)e->from * nc + a] += e->value * src[(size_t)e->to * nc + a] / denom;
        }
    }
    rc = aim_atomic_ladder_check(s, &sec);
done:
    free(idx);
    free(g);
    free(v);
    free(eval);
    if (rc != AIM_OK) aim_atomic_sector_free(&sec);
    else *out = sec;
    return rc;
}

/* A complete multiplet is one common vector in the copy space tensor the
 * whole angular representation. Equal energies and a count of labels alone
 * would also admit roots spliced from two accidentally degenerate terms. */
AIM_INTERNAL int32_t aim_atomic_multiplet_projector(
    const aim_atomic_sector *sec, int32_t n_states, const double *cr, const double *ci,
    const double *energies, const double *weights, double energy_tol, double state_tol,
    double *pr, double *pi)
{
    if (!sec || !cr || !ci || !weights || !energies || (pr == NULL) != (pi == NULL) ||
        (pr && pr == pi) || !isfinite(energy_tol) || energy_tol < 0.0 ||
        !isfinite(state_tol) || state_tol <= 0.0 || state_tol >= 1.0 ||
        sec->n_det < 1 || sec->n_member != aim_atomic_dimension(&sec->term)) return AIM_ERR_ARG;
    if (n_states < 1 || sec->n_member != n_states || !sec->basis ||
        sec->n_copy < 1 || sec->n_copy > sec->n_det / n_states) return AIM_ERR_UNSUPPORTED;
    const size_t n = (size_t)sec->n_det, m = (size_t)n_states, nc = (size_t)sec->n_copy;
    if (n > SIZE_MAX / sizeof(double) / m / nc || (pr && n > SIZE_MAX / sizeof(double) / n) ||
        n > SIZE_MAX / sizeof(double) / 4u) return AIM_ERR_RANGE;
    if (!aim_all_finite(cr, n * m) || !aim_all_finite(ci, n * m) ||
        !aim_all_finite(energies, m) || !aim_all_finite(weights, m)) return AIM_ERR_RANGE;
    double lo = energies[0], hi = energies[0];
    for (size_t k = 0; k < m; ++k) {
        if (!(weights[k] > 0.0) || fabs(weights[k] * (double)m - 1.0) > state_tol)
            return AIM_ERR_UNSUPPORTED;
        lo = fmin(lo, energies[k]);
        hi = fmax(hi, energies[k]);
    }
    if (hi - lo > energy_tol) return AIM_ERR_UNSUPPORTED;
    double *ar = (double *)calloc(2u * (n + nc), sizeof(double));
    if (!ar) return AIM_ERR_NOMEM;
    double *ai = ar + nc, *vr = ai + nc, *vi = vr + n;
    const double *high = sec->basis + (m - 1u) * n * nc;
    for (size_t i = 0; i < n; ++i) {
        for (size_t a = 0; a < nc; ++a) {
            ar[a] += high[i * nc + a] * cr[i * m + m - 1u];
            ai[a] += high[i * nc + a] * ci[i * m + m - 1u];
        }
    }
    int32_t rc = AIM_OK;
    for (size_t k = 0; k < m; ++k) {
        const double *b = sec->basis + k * n * nc;
        double norm = 0.0, re = 0.0, im = 0.0;
        for (size_t i = 0; i < n; ++i) {
            vr[i] = vi[i] = 0.0;
            for (size_t a = 0; a < nc; ++a) {
                vr[i] += b[i * nc + a] * ar[a];
                vi[i] += b[i * nc + a] * ai[a];
            }
            const double x = cr[i * m + k], y = ci[i * m + k];
            norm += x * x + y * y;
            re += vr[i] * x + vi[i] * y;
            im += vr[i] * y - vi[i] * x;
        }
        const double magnitude = hypot(re, im);
        if (!(fabs(norm - 1.0) <= state_tol) || !(fabs(magnitude - 1.0) <= state_tol)) {
            rc = AIM_ERR_UNSUPPORTED;
            break;
        }
        re /= magnitude;
        im /= magnitude;
        double residual = 0.0;
        for (size_t i = 0; i < n; ++i) {
            const double x = cr[i * m + k] - (re * vr[i] - im * vi[i]);
            const double y = ci[i * m + k] - (re * vi[i] + im * vr[i]);
            residual += x * x + y * y;
        }
        if (!(sqrt(residual) <= state_tol)) { rc = AIM_ERR_UNSUPPORTED; break; }
    }
    free(ar);
    if (rc != AIM_OK || !pr) return rc;
    return aim_zgemm(0, 2, sec->n_det, sec->n_det, n_states, 1.0, cr, ci, cr, ci, 0.0, pr, pi);
}

static double aim_atomic_factorial_ratio(int a, int b)
{
    double f = 1.0;
    for (int i = b + 1; i <= a; ++i) f *= i;
    for (int i = a + 1; i <= b; ++i) f /= i;
    return f;
}

/* Wigner-Eckart convention (-1)^(Jf-Mf) (Jf K Ji; -Mf q Mi).
 * NIST DLMF 34.2.4. Use short factorial ratios even at high J. K<=2
 * gives at most three terms. Their relative sum uses exact small integers,
 * including zeros such as the diagonal rank-two factor at J=3, M=2. */
static double aim_atomic_wigner_factor(int jf, int mf, int ji, int mi, int k, int q)
{
    if (mf != mi + 2 * q || abs(jf - ji) > 2 * k || jf + ji < 2 * k) return 0.0;
    const int a = (jf - ji) / 2 + k, b = (jf + mf) / 2, c = k + q;
    const int d = (ji - mf) / 2 - k, e = (ji - jf) / 2 - q;
    int lo = 0, hi = a;
    if (lo < -d) lo = -d;
    if (lo < -e) lo = -e;
    if (hi > b) hi = b;
    if (hi > c) hi = c;
    if (lo > hi) return 0.0;
    double sum = 1.0, numerator = 1.0, denominator = 1.0;
    for (int z = lo; z < hi; ++z) {
        const double next = (double)(z + 1) * (d + z + 1) * (e + z + 1);
        numerator *= -(double)(a - z) * (b - z) * (c - z);
        denominator *= next;
        sum = sum * next + numerator;
    }
    if (sum == 0.0) return 0.0;
    const int j_sum = (jf + ji) / 2;
    const double delta = aim_atomic_factorial_ratio(a, 0) * aim_atomic_factorial_ratio(2 * k - a, 0) *
                         aim_atomic_factorial_ratio(j_sum - k, j_sum + k + 1);
    const double moments =
        aim_atomic_factorial_ratio(b, b - lo) * aim_atomic_factorial_ratio((ji + mi) / 2, b - lo) *
        aim_atomic_factorial_ratio((jf - mf) / 2, d + lo) * aim_atomic_factorial_ratio((ji - mi) / 2, d + lo) *
        aim_atomic_factorial_ratio(k + q, 0) * aim_atomic_factorial_ratio(k - q, 0);
    const double small = aim_atomic_factorial_ratio(lo, 0) * aim_atomic_factorial_ratio(a - lo, 0) *
                         aim_atomic_factorial_ratio(c - lo, 0) * aim_atomic_factorial_ratio(e + lo, 0);
    const int sign = ((jf - mf) / 2 + (jf - mi) / 2 - k + lo) % 2 ? -1 : 1;
    return sign * sqrt(delta * moments) * (sum / denominator) / small;
}

AIM_INTERNAL int32_t aim_atomic_tensor_factor(
    const aim_atomic_term *initial, int32_t initial_member, const aim_atomic_term *final_term,
    int32_t final_member, int32_t rank, int32_t q, int32_t parity, double *factor)
{
    if (!factor || initial_member < 0 || final_member < 0 ||
        initial_member >= aim_atomic_dimension(initial) || final_member >= aim_atomic_dimension(final_term) ||
        rank < 0 || (parity != -1 && parity != 1)) return AIM_ERR_ARG;
    if (rank > 2) return AIM_ERR_UNSUPPORTED;
    if (q < -rank || q > rank) return AIM_ERR_ARG;
    const int ls = initial->two_j == -1;
    if (ls != (final_term->two_j == -1)) return AIM_ERR_UNSUPPORTED;
    const int ns = ls ? initial->two_s + 1 : 1;
    const int ji = ls ? 2 * initial->l : initial->two_j;
    const int jf = ls ? 2 * final_term->l : final_term->two_j;
    *factor = 0.0;
    if (initial->parity * parity != final_term->parity || initial->two_s != final_term->two_s ||
        initial_member % ns != final_member % ns) return AIM_OK;
    const int mi = 2 * (initial_member / ns) - ji;
    const int mf = 2 * (final_member / ns) - jf;
    *factor = aim_atomic_wigner_factor(jf, mf, ji, mi, rank, q);
    return AIM_OK;
}

AIM_INTERNAL void aim_atomic_resolution_free(aim_atomic_resolution *res)
{
    if (!res) return;
    for (int32_t b = 0; b < res->n_block; ++b) {
        aim_atomic_block *block = res->block + b;
        aim_atomic_sector_free(&block->sector);
        free(block->h_re);
        free(block->h_im);
        free(block->energy);
        free(block->ci_re);
        free(block->ci_im);
    }
    free(res->block);
    memset(res, 0, sizeof(*res));
}

/* If U_M are the real [det,copy] intertwiners, scalar covariance gives
 * U_M^T H U_M' = delta(M,M') h. Contract h once at the highest member.
 * The same copy eigenvectors lift to every M, including accidental ties. */
static int32_t aim_atomic_block_solve(aim_atomic_block *block, const double *hr, const double *hi)
{
    const aim_atomic_sector *s = &block->sector;
    const int32_t nd = s->n_det, nc = s->n_copy;
    const size_t n = (size_t)nd, m = (size_t)s->n_member, c = (size_t)nc;
    const size_t columns = n * c, square = c * c;
    const double *top = s->basis + (m - 1u) * columns;
    /* sector_build already checked n*m*c doubles and c*m <= n. */
    block->energy = (double *)malloc(c * sizeof(double));
    block->h_re = (double *)malloc(square * sizeof(double));
    block->h_im = (double *)malloc(square * sizeof(double));
    block->ci_re = (double *)malloc(columns * m * sizeof(double));
    block->ci_im = (double *)malloc(columns * m * sizeof(double));
    double *work = (double *)malloc(columns * sizeof(double));
    double *vr = (double *)malloc(square * sizeof(double));
    double *vi = (double *)malloc(square * sizeof(double));
    int32_t rc = AIM_ERR_NOMEM;
    if (!block->energy || !block->h_re || !block->h_im || !block->ci_re || !block->ci_im ||
        !work || !vr || !vi) goto done;
    rc = aim_dgemm(0, 0, nd, nc, nd, 1.0, hr, top, 0.0, work);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nc, nc, nd, 1.0, top, work, 0.0, block->h_re);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, nd, nc, nd, 1.0, hi, top, 0.0, work);
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nc, nc, nd, 1.0, top, work, 0.0, block->h_im);
    if (rc != AIM_OK) goto done;
    if (!aim_all_finite(block->h_re, square) || !aim_all_finite(block->h_im, square)) {
        rc = AIM_ERR_RANGE;
        goto done;
    }
    rc = aim_hermitian_eig(nc, block->h_re, block->h_im, block->energy, vr, vi);
    if (rc != AIM_OK) goto done;
    for (size_t k = 0; k < m; ++k) {
        for (int part = 0; part < 2; ++part) {
            double *ci = part ? block->ci_im : block->ci_re;
            rc = aim_dgemm(0, 0, nd, nc, nc, 1.0, s->basis + k * columns, part ? vi : vr, 0.0, work);
            if (rc != AIM_OK) goto done;
            for (size_t i = 0; i < n; ++i)
                for (size_t a = 0; a < c; ++a) ci[(a * n + i) * m + k] = work[i * c + a];
        }
    }
done:
    free(work);
    free(vr);
    free(vi);
    return rc;
}

/* Direct spectral reconstruction in the original determinant order.
 * One scratch row for each real and imaginary part. Magnetic support
 * is disjoint, so skip every exact zero rather than form dense outer
 * products between different M blocks. */
static int32_t aim_atomic_reconstruct(
    aim_atomic_resolution *res, const double *hr, const double *hi, double etol, double stol)
{
    const size_t n = (size_t)res->n_det;
    double *ir = (double *)malloc(4u * n * sizeof(*ir));
    if (!ir) return AIM_ERR_NOMEM;
    double *ii = ir + n, *ar = ii + n, *ai = ar + n;
    for (size_t i = 0; i < n; ++i) {
        memset(ir, 0, 4u * n * sizeof(*ir));
        for (int32_t b = 0; b < res->n_block; ++b) {
            const aim_atomic_block *block = res->block + b;
            const size_t m = (size_t)block->sector.n_member;
            for (int32_t root = 0; root < block->sector.n_copy; ++root) {
                const double *cr = block->ci_re + (size_t)root * n * m;
                const double *ci = block->ci_im + (size_t)root * n * m;
                for (size_t k = 0; k < m; ++k) {
                    const double x = cr[i * m + k], y = ci[i * m + k];
                    if (x == 0.0 && y == 0.0) continue;
                    for (size_t j = i; j < n; ++j) {
                        const double u = cr[j * m + k], v = ci[j * m + k];
                        if (u == 0.0 && v == 0.0) continue;
                        const double re = x * u + y * v, im = y * u - x * v;
                        ir[j] += re;
                        ii[j] += im;
                        ar[j] += block->energy[root] * re;
                        ai[j] += block->energy[root] * im;
                    }
                }
            }
        }
        for (size_t j = i; j < n; ++j) {
            const double id = hypot(ir[j] - (i == j ? 1.0 : 0.0), ii[j]);
            const double a = hypot(hr[i * n + j] - ar[j], hi[i * n + j] - ai[j]);
            const double b = hypot(hr[j * n + i] - ar[j], hi[j * n + i] + ai[j]);
            if (!isfinite(id) || !isfinite(a) || !isfinite(b)) { free(ir); return AIM_ERR_RANGE; }
            res->identity_defect = fmax(res->identity_defect, id);
            res->reconstruction_defect = fmax(res->reconstruction_defect, fmax(a, b));
        }
    }
    free(ir);
    return res->identity_defect <= stol && res->reconstruction_defect <= etol ? AIM_OK : AIM_ERR_CONVERGE;
}

AIM_INTERNAL int32_t aim_atomic_resolution_build(
    const aim_atomic_space *s, const double *hr, const double *hi,
    double energy_tol, double state_tol, aim_atomic_resolution *out)
{
    if (!s || !out || out->block || !isfinite(state_tol) || state_tol <= 0.0 || state_tol >= 1.0)
        return AIM_ERR_ARG;
    aim_atomic_resolution res = {0};
    int32_t rc = aim_atomic_scalar_check(s, hr, hi, energy_tol, &res.scalar_defect);
    if (rc != AIM_OK) return rc;
    res.n_det = s->n_det;
    const size_t n = (size_t)s->n_det;
    if (n > SIZE_MAX / sizeof(*res.block) || n > SIZE_MAX / sizeof(double) / 4u) return AIM_ERR_RANGE;
    res.block = (aim_atomic_block *)calloc(n, sizeof(*res.block));
    if (!res.block) return AIM_ERR_NOMEM;
    int32_t remaining = s->n_det;
    for (int32_t i = 0; i < s->n_det; ++i) {
        const aim_atomic_det *a = s->det + i;
        if (a->m < 0 || a->ms < 0) continue;
        int seen = 0;
        for (int32_t j = 0; j < i; ++j) {
            const aim_atomic_det *b = s->det + j;
            if (a->m == b->m && a->ms == b->ms && a->parity == b->parity) { seen = 1; break; }
        }
        if (seen) continue;
        const aim_atomic_term term = {s->ls ? a->m / 2 : -1, s->ls ? a->ms : -1,
                                      s->ls ? -1 : a->m, a->parity};
        aim_atomic_block *block = res.block + res.n_block;
        rc = aim_atomic_sector_build(s, &term, &block->sector);
        if (rc != AIM_OK) goto done;
        if (block->sector.n_copy == 0) continue;
        ++res.n_block;
        const int32_t count = block->sector.n_copy * block->sector.n_member;
        if (count > remaining) { rc = AIM_ERR_CONVERGE; goto done; }
        remaining -= count;
        rc = aim_atomic_block_solve(block, hr, hi);
        if (rc != AIM_OK) goto done;
    }
    rc = remaining ? AIM_ERR_CONVERGE : aim_atomic_reconstruct(&res, hr, hi, energy_tol, state_tol);
done:
    if (rc == AIM_OK) *out = res;
    else aim_atomic_resolution_free(&res);
    return rc;
}
