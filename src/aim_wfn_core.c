/*
 * aim_wfn_core.c — Solid Harmonics (s..i), GTO / Raw-Primitive Constructors & Cumulant States
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_internal.h"

/* -------------------------------------------------------------------------
 * 3. General Solid-Harmonic / Cartesian Polynomial Builder (l = 0..16, s..q)
 * ------------------------------------------------------------------------- */

typedef struct aim_sh_poly {
    int32_t  n_terms;
    double  *c;
    int32_t *lx;
    int32_t *ly;
    int32_t *lz;
} aim_sh_poly;

typedef struct aim_sh_poly_set {
    int32_t      n_polys;
    int32_t      cap_polys;
    int32_t      cap_terms;
    aim_sh_poly *polys;
    double      *c_pool;
    int32_t     *l_pool;
} aim_sh_poly_set;

static void aim_sh_poly_set_free(aim_sh_poly_set *ps)
{
    if (!ps) return;
    free(ps->polys);
    free(ps->c_pool);
    free(ps->l_pool);
    memset(ps, 0, sizeof(*ps));
}

static int aim_sh_poly_set_ensure(aim_sh_poly_set *ps, int32_t n_polys, int32_t terms_per_poly)
{
    if (n_polys <= ps->cap_polys && terms_per_poly <= ps->cap_terms) {
        ps->n_polys = n_polys;
        for (int32_t i = 0; i < n_polys; ++i) ps->polys[i].n_terms = 0;
        return 1;
    }
    int32_t np_new = n_polys > ps->cap_polys ? n_polys : ps->cap_polys;
    int32_t nt_new = terms_per_poly > ps->cap_terms ? terms_per_poly : ps->cap_terms;
    size_t tot_terms = (size_t)np_new * (size_t)nt_new;
    aim_sh_poly *polys = (aim_sh_poly *)calloc((size_t)np_new, sizeof(aim_sh_poly));
    double *cpool = (double *)calloc(tot_terms, sizeof(double));
    int32_t *lpool = (int32_t *)calloc(3u * tot_terms, sizeof(int32_t));
    if (!polys || !cpool || !lpool) {
        free(polys); free(cpool); free(lpool);
        return 0;
    }
    free(ps->polys);
    free(ps->c_pool);
    free(ps->l_pool);
    ps->polys = polys;
    ps->c_pool = cpool;
    ps->l_pool = lpool;
    ps->cap_polys = np_new;
    ps->cap_terms = nt_new;
    ps->n_polys = n_polys;
    for (int32_t i = 0; i < np_new; ++i) {
        size_t off = (size_t)i * (size_t)nt_new;
        ps->polys[i].n_terms = 0;
        ps->polys[i].c = cpool + off;
        ps->polys[i].lx = lpool + 3u * off;
        ps->polys[i].ly = lpool + 3u * off + (size_t)nt_new;
        ps->polys[i].lz = lpool + 3u * off + 2u * (size_t)nt_new;
    }
    return 1;
}

static inline size_t aim_sh_pidx(int exps, int a, int b, int c)
{
    return ((size_t)a * (size_t)exps + (size_t)b) * (size_t)exps + (size_t)c;
}

/* Overflow-free Maxwell-Hobson / Helgaker real solid harmonics for l = 0..AIM_MAX_ANGULAR_MOMENTUM */
static int aim_build_shell_polys(int32_t l, int32_t cart, aim_sh_poly_set *ps)
{
    if (l < 0 || l > AIM_MAX_ANGULAR_MOMENTUM || !ps) return -1;
    int32_t n_cart = (l + 1) * (l + 2) / 2;
    int32_t n_comp = cart ? n_cart : (2 * l + 1);
    if (!aim_sh_poly_set_ensure(ps, n_comp, cart ? 1 : n_cart)) return -1;
    aim_sh_poly *out_polys = ps->polys;

    double df_l = aim_dfact_odd(2 * l - 1);
    if (cart == 1) {
        int idx = 0;
        for (int ix = l; ix >= 0; --ix) {
            for (int iy = l - ix; iy >= 0; --iy) {
                int iz = l - ix - iy;
                double denom = aim_dfact_odd(2 * ix - 1)
                             * aim_dfact_odd(2 * iy - 1)
                             * aim_dfact_odd(2 * iz - 1);
                out_polys[idx].n_terms = 1;
                out_polys[idx].c[0] = sqrt(df_l / denom);
                out_polys[idx].lx[0] = ix;
                out_polys[idx].ly[0] = iy;
                out_polys[idx].lz[0] = iz;
                ++idx;
            }
        }
        return idx;
    }

    if (l == 1) {
        /* Standard QC / PySCF p-shell order: (x, y, z) */
        out_polys[0].n_terms = 1; out_polys[0].c[0] = 1.0; out_polys[0].lx[0] = 1; out_polys[0].ly[0] = 0; out_polys[0].lz[0] = 0;
        out_polys[1].n_terms = 1; out_polys[1].c[0] = 1.0; out_polys[1].lx[0] = 0; out_polys[1].ly[0] = 1; out_polys[1].lz[0] = 0;
        out_polys[2].n_terms = 1; out_polys[2].c[0] = 1.0; out_polys[2].lx[0] = 0; out_polys[2].ly[0] = 0; out_polys[2].lz[0] = 1;
        return 3;
    }

    int exps = l + 1;
    size_t np = (size_t)exps * (size_t)exps * (size_t)exps;
    double *pool = (double *)calloc((size_t)(2 * (l + 1) + 4) * np, sizeof(double));
    if (!pool) return -1;
    double *re = pool;
    double *im = pool + (size_t)(l + 1) * np;
    double *qb[3] = {
        pool + (size_t)(2 * (l + 1) + 0) * np,
        pool + (size_t)(2 * (l + 1) + 1) * np,
        pool + (size_t)(2 * (l + 1) + 2) * np
    };
    double *prod = pool + (size_t)(2 * (l + 1) + 3) * np;

    re[aim_sh_pidx(exps, 0, 0, 0)] = 1.0;
    for (int m = 1; m <= l; ++m) {
        double *rn = re + (size_t)m * np, *in = im + (size_t)m * np;
        const double *r0 = re + (size_t)(m - 1) * np, *i0 = im + (size_t)(m - 1) * np;
        for (int a = 0; a < exps; ++a) {
            for (int b = 0; b < exps; ++b) {
                for (int c = 0; c < exps; ++c) {
                    size_t src = aim_sh_pidx(exps, a, b, c);
                    double rv = r0[src], iv = i0[src];
                    if (rv != 0.0) {
                        if (a + 1 < exps) rn[aim_sh_pidx(exps, a + 1, b, c)] += rv;
                        if (b + 1 < exps) in[aim_sh_pidx(exps, a, b + 1, c)] += rv;
                    }
                    if (iv != 0.0) {
                        if (b + 1 < exps) rn[aim_sh_pidx(exps, a, b + 1, c)] -= iv;
                        if (a + 1 < exps) in[aim_sh_pidx(exps, a + 1, b, c)] += iv;
                    }
                }
            }
        }
    }

    int n_out = 0;
    for (int m = -l; m <= l; ++m) {
        int ma = (m < 0) ? -m : m;
        memset(qb[0], 0, np * sizeof(double));
        qb[0][aim_sh_pidx(exps, 0, 0, 0)] = 1.0;
        if (l > ma) {
            memset(qb[1], 0, np * sizeof(double));
            qb[1][aim_sh_pidx(exps, 0, 0, 1)] = (double)(2 * ma + 1);
        }
        for (int ll = ma + 2; ll <= l; ++ll) {
            double *dst = qb[(ll - ma) % 3];
            const double *b1 = qb[(ll - 1 - ma) % 3];
            const double *a1 = qb[(ll - 2 - ma) % 3];
            double c1 = (double)(2 * ll - 1) / (double)(ll - ma);
            double c2 = -(double)(ll + ma - 1) / (double)(ll - ma);
            memset(dst, 0, np * sizeof(double));
            for (int a = 0; a < exps; ++a) {
                for (int b = 0; b < exps; ++b) {
                    for (int c = 0; c < exps; ++c) {
                        size_t idx = aim_sh_pidx(exps, a, b, c);
                        double vb = b1[idx];
                        if (vb != 0.0 && c + 1 < exps) dst[aim_sh_pidx(exps, a, b, c + 1)] += c1 * vb;
                        double va = a1[idx];
                        if (va != 0.0) {
                            if (a + 2 < exps) dst[aim_sh_pidx(exps, a + 2, b, c)] += c2 * va;
                            if (b + 2 < exps) dst[aim_sh_pidx(exps, a, b + 2, c)] += c2 * va;
                            if (c + 2 < exps) dst[aim_sh_pidx(exps, a, b, c + 2)] += c2 * va;
                        }
                    }
                }
            }
        }
        const double *qpoly = qb[(l - ma) % 3];
        const double *ang = ((m >= 0) ? re : im) + (size_t)ma * np;
        memset(prod, 0, np * sizeof(double));
        for (int a = 0; a <= l; ++a) {
            for (int b = 0; b <= l - a; ++b) {
                for (int c = 0; c <= l - a - b; ++c) {
                    double v = qpoly[aim_sh_pidx(exps, a, b, c)];
                    if (v == 0.0) continue;
                    for (int d = 0; d + a <= l; ++d) {
                        for (int e = 0; e + b <= l; ++e) {
                            double w = ang[aim_sh_pidx(exps, d, e, 0)];
                            if (w != 0.0 && a + d + b + e + c <= l) {
                                prod[aim_sh_pidx(exps, a + d, b + e, c)] += v * w;
                            }
                        }
                    }
                }
            }
        }

        double max_abs = 0.0;
        for (int a = 0; a <= l; ++a) {
            for (int b = 0; b <= l - a; ++b) {
                int c = l - a - b;
                double av = fabs(prod[aim_sh_pidx(exps, a, b, c)]);
                if (av > max_abs) max_abs = av;
            }
        }
        double cut = 1e-14 * (max_abs > 1.0 ? max_abs : 1.0);
        aim_sh_poly *clean = &out_polys[n_out];
        clean->n_terms = 0;
        for (int a = l; a >= 0; --a) {
            for (int b = l - a; b >= 0; --b) {
                int c = l - a - b;
                double v = prod[aim_sh_pidx(exps, a, b, c)];
                if (fabs(v) > cut && clean->n_terms < ps->cap_terms) {
                    int id = clean->n_terms++;
                    clean->c[id] = v;
                    clean->lx[id] = a;
                    clean->ly[id] = b;
                    clean->lz[id] = c;
                }
            }
        }
        double norm2 = 0.0;
        for (int i = 0; i < clean->n_terms; ++i) {
            for (int j = 0; j < clean->n_terms; ++j) {
                int sx = clean->lx[i] + clean->lx[j];
                int sy = clean->ly[i] + clean->ly[j];
                int sz = clean->lz[i] + clean->lz[j];
                if (((sx & 1) == 0) && ((sy & 1) == 0) && ((sz & 1) == 0)) {
                    norm2 += clean->c[i] * clean->c[j]
                           * (aim_dfact_odd(sx - 1) * aim_dfact_odd(sy - 1) * aim_dfact_odd(sz - 1))
                           / df_l;
                }
            }
        }
        double inv_norm = (norm2 > 0.0) ? (1.0 / sqrt(norm2)) : 1.0;
        for (int i = 0; i < clean->n_terms; ++i) {
            clean->c[i] *= inv_norm;
        }
        ++n_out;
    }
    free(pool);
    return n_out;
}

/* The combination of a shell's components into the lexicographic Cartesian monomials (see aim_internal.h). The Molden reader
 * (aim_molden.c) and aim_wfn_create_gto expand a contracted function with the same polynomials. */
int32_t aim_wfn_shell_expansion(int32_t l, int32_t cart, double *out, size_t cap)
{
    if (l < 0 || l > AIM_MAX_ANGULAR_MOMENTUM || (cart != 0 && cart != 1) || !out) return AIM_ERR_ARG;
    const int32_t n_cart = (l + 1) * (l + 2) / 2;
    const int32_t n_comp = cart ? n_cart : 2 * l + 1;
    if ((size_t)n_comp * (size_t)n_cart > cap) return AIM_ERR_RANGE;
    aim_sh_poly_set ps;
    memset(&ps, 0, sizeof(ps));
    if (aim_build_shell_polys(l, cart, &ps) != n_comp) {
        aim_sh_poly_set_free(&ps);
        return AIM_ERR_NOMEM;
    }
    memset(out, 0, (size_t)n_comp * (size_t)n_cart * sizeof(double));
    for (int32_t k = 0; k < n_comp; ++k) {
        const aim_sh_poly *pk = &ps.polys[k];
        for (int32_t t = 0; t < pk->n_terms; ++t) {
            const int32_t lx = pk->lx[t], ly = pk->ly[t];
            const int32_t idx = (l - lx) * (l - lx + 1) / 2 + (l - lx - ly);
            out[(size_t)k * (size_t)n_cart + (size_t)idx] += pk->c[t];
        }
    }
    aim_sh_poly_set_free(&ps);
    return n_comp;
}

static void aim_wfn_clear_basis_shells(aim_wfn *wfn)
{
    free(wfn->basis_shell_center);
    free(wfn->basis_shell_l);
    free(wfn->basis_shell_cart);
    free(wfn->basis_shell_group);
    free(wfn->basis_shell_coeffs_normalized);
    free(wfn->basis_shell_prim_off);
    free(wfn->basis_shell_exponents);
    free(wfn->basis_shell_coefficients);
    wfn->n_basis_shells = 0;
    wfn->n_basis_shell_primitives = 0;
    wfn->basis_shell_center = NULL;
    wfn->basis_shell_l = NULL;
    wfn->basis_shell_cart = NULL;
    wfn->basis_shell_group = NULL;
    wfn->basis_shell_coeffs_normalized = NULL;
    wfn->basis_shell_prim_off = NULL;
    wfn->basis_shell_exponents = NULL;
    wfn->basis_shell_coefficients = NULL;
}

static int aim_jet_double_key_compare(double a, double b)
{
    if (a < b) return -1;
    if (a > b) return 1;
    int c = memcmp(&a, &b, sizeof(a));
    return (c > 0) - (c < 0);
}

static int aim_jet_term_key_compare(const aim_prim_term *terms, int32_t ia, int32_t ib)
{
    const aim_prim_term *a = &terms[ia], *b = &terms[ib];
    for (int d = 0; d < 3; ++d) {
        int c = aim_jet_double_key_compare(a->center[d], b->center[d]);
        if (c) return c;
    }
    int c = aim_jet_double_key_compare(a->alpha, b->alpha);
    if (c) return c;
    for (int d = 0; d < 3; ++d) {
        if (a->exp_xyz[d] < b->exp_xyz[d]) return -1;
        if (a->exp_xyz[d] > b->exp_xyz[d]) return 1;
    }
    return (ia > ib) - (ia < ib);
}

static int aim_jet_term_same_gaussian(const aim_prim_term *a, const aim_prim_term *b)
{
    return memcmp(&a->alpha, &b->alpha, sizeof(a->alpha)) == 0 &&
           memcmp(a->center, b->center, sizeof(a->center)) == 0;
}

static uint64_t aim_jet_gaussian_hash(const double center[3], double alpha)
{
    uint64_t hash = UINT64_C(1469598103934665603);
    for (int axis = 0; axis < 4; ++axis) {
        double value = axis < 3 ? center[axis] : alpha;
        uint64_t bits = 0;
        memcpy(&bits, &value, sizeof(bits));
        hash ^= bits;
        hash *= UINT64_C(1099511628211);
        hash ^= hash >> 32;
    }
    return hash;
}

static int aim_jet_shell_key_matches(
    const aim_wfn *wfn, const int32_t *primitive_center, int32_t primitive, const aim_prim_term *term)
{
    const double *center = wfn->atom_xyz + 3u * (size_t)primitive_center[primitive];
    return memcmp(center, term->center, 3u * sizeof(double)) == 0 &&
           memcmp(&wfn->basis_shell_exponents[primitive], &term->alpha, sizeof(double)) == 0;
}

/* When the source-shell archive is much smaller than its unrolled angular
 * terms, seed the Gaussian cache from shell primitives and map each term with
 * an exact-key hash lookup. This avoids heapsorting every Cartesian/spherical
 * component just to rediscover shared center/exponent factors. */
static int32_t aim_wfn_build_jet_plan_from_shells(aim_wfn *wfn, int32_t n_terms)
{
    if (!wfn || wfn->n_basis_shells <= 0 || wfn->n_basis_shell_primitives <= 0 ||
        !wfn->basis_shell_center || !wfn->basis_shell_prim_off || !wfn->basis_shell_exponents ||
        !wfn->atom_xyz || n_terms <= 0) return AIM_ERR_UNSUPPORTED;

    size_t n_archive = (size_t)wfn->n_basis_shell_primitives;
    if (n_archive > SIZE_MAX / 2u || n_archive > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    /* Avoid the extra hash storage when it cannot reduce the old term sort. */
    if ((uint64_t)(uint32_t)n_terms <= 2u * (uint64_t)n_archive) return AIM_ERR_UNSUPPORTED;

    size_t target = 2u * n_archive, capacity = 8u;
    while (capacity < target) {
        if (capacity > SIZE_MAX / 2u) return AIM_ERR_RANGE;
        capacity *= 2u;
    }
    if (capacity > SIZE_MAX / sizeof(int32_t) || (size_t)n_terms > SIZE_MAX / sizeof(int32_t))
        return AIM_ERR_RANGE;

    int32_t *hash_primitive = (int32_t *)calloc(capacity, sizeof(*hash_primitive));
    int32_t *hash_group = (int32_t *)malloc(capacity * sizeof(*hash_group));
    int32_t *primitive_center = (int32_t *)malloc(n_archive * sizeof(*primitive_center));
    int32_t *group_remap = (int32_t *)malloc(n_archive * sizeof(*group_remap));
    int32_t *term_group = (int32_t *)malloc((size_t)n_terms * sizeof(*term_group));
    int32_t *group_rep = (int32_t *)malloc((size_t)n_terms * sizeof(*group_rep));
    if (!hash_primitive || !hash_group || !primitive_center || !group_remap || !term_group || !group_rep) {
        free(hash_primitive); free(hash_group); free(primitive_center); free(group_remap);
        free(term_group); free(group_rep);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = AIM_ERR_UNSUPPORTED;
    int32_t archive_groups = 0;
    for (int32_t shell = 0; shell < wfn->n_basis_shells && rc == AIM_ERR_UNSUPPORTED; ++shell) {
        int32_t p0 = wfn->basis_shell_prim_off[shell];
        int32_t p1 = wfn->basis_shell_prim_off[shell + 1];
        int32_t center_index = wfn->basis_shell_center[shell];
        if (p0 < 0 || p1 <= p0 || (size_t)p1 > n_archive ||
            center_index < 0 || center_index >= wfn->n_atoms) break;
        const double *center = wfn->atom_xyz + 3u * (size_t)center_index;
        for (int32_t primitive = p0; primitive < p1; ++primitive) {
            double alpha = wfn->basis_shell_exponents[primitive];
            if (!isfinite(alpha) || alpha <= 0.0) break;
            primitive_center[primitive] = center_index;
            size_t slot = (size_t)(aim_jet_gaussian_hash(center, alpha) & (uint64_t)(capacity - 1u));
            while (hash_primitive[slot] != 0) {
                int32_t prior = hash_primitive[slot] - 1;
                if (aim_jet_shell_key_matches(wfn, primitive_center, prior,
                                              &(aim_prim_term){.alpha = alpha,
                                                               .center = {center[0], center[1], center[2]}}))
                    break;
                slot = (slot + 1u) & (capacity - 1u);
            }
            if (hash_primitive[slot] == 0) {
                if (archive_groups >= wfn->n_basis_shell_primitives) { rc = AIM_ERR_RANGE; break; }
                hash_primitive[slot] = primitive + 1;
                hash_group[slot] = archive_groups++;
            }
        }
    }
    if (rc == AIM_ERR_RANGE) goto done;
    if (rc != AIM_ERR_UNSUPPORTED) goto done;
    for (size_t i = 0; i < n_archive; ++i) group_remap[i] = -1;

    int32_t active_groups = 0;
    rc = AIM_OK;
    for (int32_t term_index = 0; term_index < n_terms; ++term_index) {
        const aim_prim_term *term = &wfn->terms[term_index];
        size_t slot = (size_t)(aim_jet_gaussian_hash(term->center, term->alpha) & (uint64_t)(capacity - 1u));
        size_t probes = 0;
        while (hash_primitive[slot] != 0) {
            int32_t primitive = hash_primitive[slot] - 1;
            if (aim_jet_shell_key_matches(wfn, primitive_center, primitive, term)) break;
            slot = (slot + 1u) & (capacity - 1u);
            if (++probes == capacity) break;
        }
        if (hash_primitive[slot] == 0 || probes == capacity) {
            rc = AIM_ERR_UNSUPPORTED;
            goto done;
        }
        int32_t archive_group = hash_group[slot];
        if (archive_group < 0 || archive_group >= archive_groups) {
            rc = AIM_ERR_UNSUPPORTED;
            goto done;
        }
        if (group_remap[archive_group] < 0) {
            group_remap[archive_group] = active_groups;
            group_rep[active_groups++] = term_index;
        }
        term_group[term_index] = group_remap[archive_group];
    }

    if (active_groups == n_terms) {
        rc = AIM_OK;
        goto done;
    }
    {
        int32_t *compact_rep = (int32_t *)realloc(group_rep, (size_t)active_groups * sizeof(*group_rep));
        if (compact_rep) group_rep = compact_rep;
    }
    wfn->jet_group_rep = group_rep;
    wfn->jet_term_group = term_group;
    wfn->jet_group_count = active_groups;
    group_rep = NULL;
    term_group = NULL;
done:
    free(hash_primitive); free(hash_group); free(primitive_center); free(group_remap);
    free(term_group); free(group_rep);
    return rc;
}

static void aim_jet_heap_sift(int32_t *order, int32_t root, int32_t end, const aim_prim_term *terms)
{
    while (root < end / 2) {
        int32_t child = 2 * root + 1;
        if (child + 1 < end && aim_jet_term_key_compare(terms, order[child], order[child + 1]) < 0) ++child;
        if (aim_jet_term_key_compare(terms, order[root], order[child]) >= 0) return;
        int32_t tmp = order[root];
        order[root] = order[child];
        order[child] = tmp;
        root = child;
    }
}

/* Build an immutable term-to-Gaussian map once per wavefunction. The ordinary
 * AO term slices remain canonical, so evaluation can reuse Gaussian jets
 * without changing the order in which each AO's terms are accumulated.
 * Heapsort keeps construction bounded for large unrolled WFX files. */
int32_t aim_wfn_build_jet_plan(aim_wfn *wfn)
{
    if (!wfn || wfn->nao <= 0 || !wfn->ao_term_off || !wfn->terms) return AIM_ERR_ARG;
    if (wfn->jet_group_rep && wfn->jet_term_group && wfn->jet_group_count > 0) return AIM_OK;
    free(wfn->jet_group_rep);
    free(wfn->jet_term_group);
    wfn->jet_group_rep = NULL;
    wfn->jet_term_group = NULL;
    wfn->jet_group_count = 0;
    int32_t n_terms = wfn->ao_term_off[wfn->nao];
    if (n_terms <= 0) return AIM_ERR_ARG;
    if (n_terms < 2) return AIM_OK;
    if ((size_t)n_terms > SIZE_MAX / sizeof(int32_t)) return AIM_ERR_RANGE;
    if (wfn->ao_term_off[0] != 0) return AIM_ERR_ARG;
    for (int32_t mu = 0; mu < wfn->nao; ++mu) {
        if (wfn->ao_term_off[mu] < 0 || wfn->ao_term_off[mu + 1] < wfn->ao_term_off[mu] ||
            wfn->ao_term_off[mu + 1] > n_terms) return AIM_ERR_ARG;
    }
    for (int32_t it = 0; it < n_terms; ++it) {
        const aim_prim_term *term = &wfn->terms[it];
        if (!isfinite(term->alpha) || term->alpha <= 0.0 ||
            !isfinite(term->center[0]) || !isfinite(term->center[1]) || !isfinite(term->center[2]) ||
            term->exp_xyz[0] < 0 || term->exp_xyz[1] < 0 || term->exp_xyz[2] < 0) return AIM_ERR_ARG;
    }
    int32_t shell_rc = aim_wfn_build_jet_plan_from_shells(wfn, n_terms);
    if (shell_rc != AIM_ERR_UNSUPPORTED) return shell_rc;

    int32_t *order = (int32_t *)malloc((size_t)n_terms * sizeof(*order));
    int32_t *term_group = (int32_t *)malloc((size_t)n_terms * sizeof(*term_group));
    int32_t *group_rep = (int32_t *)malloc((size_t)n_terms * sizeof(*group_rep));
    if (!order || !term_group || !group_rep) {
        free(order);
        free(term_group);
        free(group_rep);
        return AIM_ERR_NOMEM;
    }
    for (int32_t it = 0; it < n_terms; ++it) {
        order[it] = it;
    }

    for (int32_t start = n_terms / 2; start > 0; --start)
        aim_jet_heap_sift(order, start - 1, n_terms, wfn->terms);
    for (int32_t end = n_terms; end > 1; --end) {
        int32_t tmp = order[0];
        order[0] = order[end - 1];
        order[end - 1] = tmp;
        aim_jet_heap_sift(order, 0, end - 1, wfn->terms);
    }

    int32_t groups = 1;
    for (int32_t k = 1; k < n_terms; ++k) {
        if (!aim_jet_term_same_gaussian(&wfn->terms[order[k - 1]], &wfn->terms[order[k]])) ++groups;
    }
    /* If no exponentials are shared, keep the object lean and use its direct
     * AO traversal. */
    if (groups == n_terms) {
        free(order);
        free(term_group);
        free(group_rep);
        return AIM_OK;
    }
    int32_t group = -1;
    for (int32_t k = 0; k < n_terms; ++k) {
        int32_t it = order[k];
        if (k == 0 || !aim_jet_term_same_gaussian(&wfn->terms[order[k - 1]], &wfn->terms[it])) {
            ++group;
            group_rep[group] = it;
        }
        term_group[it] = group;
    }
    int32_t *compact_rep = (int32_t *)realloc(group_rep, (size_t)groups * sizeof(*group_rep));
    if (compact_rep) group_rep = compact_rep;
    free(order);
    wfn->jet_group_rep = group_rep;
    wfn->jet_term_group = term_group;
    wfn->jet_group_count = groups;
    return AIM_OK;
}

int32_t aim_wfn_get_basis_shells(const aim_wfn *wfn, aim_wfn_basis_shells *view_out)
{
    if (!wfn || !view_out) return AIM_ERR_ARG;
    view_out->n_shells = wfn->n_basis_shells;
    view_out->n_primitives = wfn->n_basis_shell_primitives;
    view_out->center_index = wfn->basis_shell_center;
    view_out->angular_momentum = wfn->basis_shell_l;
    view_out->is_cartesian = wfn->basis_shell_cart;
    view_out->group_index = wfn->basis_shell_group;
    view_out->coefficients_are_normalized = wfn->basis_shell_coeffs_normalized;
    view_out->primitive_offsets = wfn->basis_shell_prim_off;
    view_out->exponents = wfn->basis_shell_exponents;
    view_out->contraction_coefficients = wfn->basis_shell_coefficients;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfn_basis_constructor_convention(const aim_wfn_basis_shells *shells,
    int32_t *cartesian_out, int32_t *normalized_out, int32_t *nao_out)
{
    if (!shells || shells->n_shells <= 0 || !shells->angular_momentum || !shells->is_cartesian ||
        !shells->coefficients_are_normalized || !cartesian_out || !normalized_out || !nao_out)
        return AIM_ERR_ARG;

    /* The constructor generates identical normalized Cartesian polynomials
     * for spherical and Cartesian s/p shells, in the same component order.
     * Only l >= 2 constrains the shared angular convention. */
    int32_t cartesian = -1;
    const int32_t normalized = shells->coefficients_are_normalized[0];
    int64_t nao = 0;
    if (normalized != 0 && normalized != 1) return AIM_ERR_ARG;
    for (int32_t i = 0; i < shells->n_shells; ++i) {
        const int32_t l = shells->angular_momentum[i];
        const int32_t cart = shells->is_cartesian[i];
        if (l < 0 || l > AIM_MAX_ANGULAR_MOMENTUM || (cart != 0 && cart != 1)) return AIM_ERR_ARG;
        if (shells->coefficients_are_normalized[i] != normalized) return AIM_ERR_UNSUPPORTED;
        if (l >= 2) {
            if (cartesian >= 0 && cartesian != cart) return AIM_ERR_UNSUPPORTED;
            cartesian = cart;
        }
        nao += cart ? ((int64_t)(l + 1) * (l + 2)) / 2 : 2 * (int64_t)l + 1;
        if (nao > AIM_MAX_SQUARE) return AIM_ERR_RANGE;
    }
    *cartesian_out = cartesian < 0 ? shells->is_cartesian[0] : cartesian;
    *normalized_out = normalized;
    *nao_out = (int32_t)nao;
    return AIM_OK;
}

int32_t aim_wfn_set_basis_shells(aim_wfn *wfn, const aim_wfn_basis_shells *basis)
{
    if (!wfn || !basis || basis->n_shells < 0 || basis->n_primitives < 0) return AIM_ERR_ARG;
    if (basis->n_shells == 0) {
        if (basis->n_primitives != 0) return AIM_ERR_ARG;
        aim_wfn_clear_basis_shells(wfn);
        return AIM_OK;
    }
    if (basis->n_shells > AIM_MAX_SQUARE) return AIM_ERR_RANGE;
    if (basis->n_primitives <= 0 || !basis->center_index || !basis->angular_momentum ||
        !basis->is_cartesian || !basis->group_index || !basis->coefficients_are_normalized ||
        !basis->primitive_offsets || !basis->exponents || !basis->contraction_coefficients) return AIM_ERR_ARG;
    if ((size_t)basis->n_shells + 1u > SIZE_MAX / sizeof(int32_t) ||
        (size_t)basis->n_primitives > SIZE_MAX / sizeof(double)) return AIM_ERR_RANGE;
    if (basis->primitive_offsets[0] != 0 || basis->primitive_offsets[basis->n_shells] != basis->n_primitives ||
        !aim_alphas_ok(basis->exponents, (size_t)basis->n_primitives) ||
        !aim_all_finite(basis->contraction_coefficients, (size_t)basis->n_primitives)) return AIM_ERR_ARG;

    /* Group IDs encode native multi-contraction shells. Validate each group in
     * O(n log n) expected time rather than comparing every shell pair. */
    size_t group_cap = 8u;
    while (group_cap < 2u * (size_t)basis->n_shells) {
        if (group_cap > SIZE_MAX / 2u) return AIM_ERR_RANGE;
        group_cap *= 2u;
    }
    int32_t *group_first = (int32_t *)malloc(group_cap * sizeof(*group_first));
    uint8_t *group_used = (uint8_t *)calloc(group_cap, sizeof(*group_used));
    if (!group_first || !group_used) { free(group_first); free(group_used); return AIM_ERR_NOMEM; }
    int32_t rc = AIM_OK;
    for (int32_t i = 0; i < basis->n_shells && rc == AIM_OK; ++i) {
        int32_t p0 = basis->primitive_offsets[i], p1 = basis->primitive_offsets[i + 1];
        if (p0 < 0 || p1 <= p0 || p1 > basis->n_primitives ||
            basis->center_index[i] < 0 || basis->center_index[i] >= wfn->n_atoms ||
            basis->angular_momentum[i] < 0 || basis->angular_momentum[i] > AIM_MAX_ANGULAR_MOMENTUM ||
            (basis->is_cartesian[i] != 0 && basis->is_cartesian[i] != 1) ||
            basis->group_index[i] < 0 ||
            (basis->coefficients_are_normalized[i] != 0 && basis->coefficients_are_normalized[i] != 1)) {
            rc = AIM_ERR_ARG;
            break;
        }
        size_t slot = ((uint32_t)basis->group_index[i] * UINT32_C(2654435761)) & (group_cap - 1u);
        while (group_used[slot]) {
            int32_t j = group_first[slot];
            if (basis->group_index[j] == basis->group_index[i]) {
                int32_t q0 = basis->primitive_offsets[j], q1 = basis->primitive_offsets[j + 1];
                if (basis->center_index[j] != basis->center_index[i] ||
                    basis->angular_momentum[j] != basis->angular_momentum[i] ||
                    basis->is_cartesian[j] != basis->is_cartesian[i] ||
                    basis->coefficients_are_normalized[j] != basis->coefficients_are_normalized[i] ||
                    p1 - p0 != q1 - q0) {
                    rc = AIM_ERR_ARG;
                    break;
                }
                for (int32_t p = 0; p < p1 - p0; ++p) {
                    if (basis->exponents[p0 + p] != basis->exponents[q0 + p]) {
                        rc = AIM_ERR_ARG;
                        break;
                    }
                }
                break;
            }
            slot = (slot + 1u) & (group_cap - 1u);
        }
        if (!group_used[slot]) {
            group_used[slot] = 1;
            group_first[slot] = i;
        }
    }
    free(group_first);
    free(group_used);
    if (rc != AIM_OK) return rc;

    size_t ns = (size_t)basis->n_shells, np = (size_t)basis->n_primitives;
    int32_t *center = (int32_t *)malloc(ns * sizeof(*center));
    int32_t *l = (int32_t *)malloc(ns * sizeof(*l));
    int32_t *cart = (int32_t *)malloc(ns * sizeof(*cart));
    int32_t *group = (int32_t *)malloc(ns * sizeof(*group));
    int32_t *norm = (int32_t *)malloc(ns * sizeof(*norm));
    int32_t *offsets = (int32_t *)malloc((ns + 1u) * sizeof(*offsets));
    double *exponents = (double *)malloc(np * sizeof(*exponents));
    double *coefficients = (double *)malloc(np * sizeof(*coefficients));
    if (!center || !l || !cart || !group || !norm || !offsets || !exponents || !coefficients) {
        free(center); free(l); free(cart); free(group); free(norm); free(offsets); free(exponents); free(coefficients);
        return AIM_ERR_NOMEM;
    }
    memcpy(center, basis->center_index, ns * sizeof(*center));
    memcpy(l, basis->angular_momentum, ns * sizeof(*l));
    memcpy(cart, basis->is_cartesian, ns * sizeof(*cart));
    memcpy(group, basis->group_index, ns * sizeof(*group));
    memcpy(norm, basis->coefficients_are_normalized, ns * sizeof(*norm));
    memcpy(offsets, basis->primitive_offsets, (ns + 1u) * sizeof(*offsets));
    memcpy(exponents, basis->exponents, np * sizeof(*exponents));
    memcpy(coefficients, basis->contraction_coefficients, np * sizeof(*coefficients));

    aim_wfn_clear_basis_shells(wfn);
    wfn->n_basis_shells = basis->n_shells;
    wfn->n_basis_shell_primitives = basis->n_primitives;
    wfn->basis_shell_center = center;
    wfn->basis_shell_l = l;
    wfn->basis_shell_cart = cart;
    wfn->basis_shell_group = group;
    wfn->basis_shell_coeffs_normalized = norm;
    wfn->basis_shell_prim_off = offsets;
    wfn->basis_shell_exponents = exponents;
    wfn->basis_shell_coefficients = coefficients;
    return AIM_OK;
}

/* Hermite product centres are keyed by the exact bits of the exponent sum p and the centre P quantised to 1e-11
 * bohr (the tolerance of the former linear search), so both passes find a centre in constant expected time. */
static uint64_t aim_hctr_mix(uint64_t x)
{
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

AIM_INTERNAL int aim_hctr_key(double p, double Px, double Py, double Pz, uint64_t *kp, int64_t q[3])
{
    const double P[3] = {Px, Py, Pz};
    memcpy(kp, &p, sizeof(*kp));
    for (int c = 0; c < 3; ++c) {
        double s = P[c] * 1e11;
        if (!isfinite(s) || fabs(s) > 9.0e18) return 0;
        q[c] = (int64_t)llround(s);
    }
    return 1;
}

static size_t aim_hctr_home(const aim_hctr_map *m, uint64_t kp, const int64_t q[3])
{
    uint64_t h = aim_hctr_mix(kp);
    for (int c = 0; c < 3; ++c) h = aim_hctr_mix(h ^ (uint64_t)q[c]);
    return (size_t)h & (m->cap - 1u);
}

AIM_INTERNAL int32_t aim_hctr_find(const aim_hctr_map *m, uint64_t kp, const int64_t q[3])
{
    if (!m->slots) return -1;
    size_t i = aim_hctr_home(m, kp, q);
    for (;;) {
        const aim_hctr_slot *s = &m->slots[i];
        if (s->idx < 0) return -1;
        if (s->kp == kp && s->q[0] == q[0] && s->q[1] == q[1] && s->q[2] == q[2]) return s->idx;
        i = (i + 1u) & (m->cap - 1u);
    }
}

AIM_INTERNAL int32_t aim_hctr_insert(aim_hctr_map *m, uint64_t kp, const int64_t q[3], int32_t idx)
{
    if (!m->slots || 2u * (m->n + 1u) > m->cap) {
        size_t ncap = m->cap ? 2u * m->cap : 1024u;
        if (ncap > SIZE_MAX / sizeof(aim_hctr_slot)) return AIM_ERR_RANGE;
        aim_hctr_slot *ns = (aim_hctr_slot *)malloc(ncap * sizeof(aim_hctr_slot));
        if (!ns) return AIM_ERR_NOMEM;
        for (size_t i = 0; i < ncap; ++i) ns[i].idx = -1;
        aim_hctr_map grown = {ns, ncap, 0};
        for (size_t i = 0; i < m->cap; ++i) {
            const aim_hctr_slot *s = &m->slots[i];
            if (s->idx < 0) continue;
            size_t j = aim_hctr_home(&grown, s->kp, s->q);
            while (ns[j].idx >= 0) j = (j + 1u) & (ncap - 1u);
            ns[j] = *s;
            ++grown.n;
        }
        free(m->slots);
        *m = grown;
    }
    size_t i = aim_hctr_home(m, kp, q);
    while (m->slots[i].idx >= 0) i = (i + 1u) & (m->cap - 1u);
    m->slots[i].kp = kp;
    m->slots[i].q[0] = q[0]; m->slots[i].q[1] = q[1]; m->slots[i].q[2] = q[2];
    m->slots[i].idx = idx;
    ++m->n;
    return AIM_OK;
}

AIM_INTERNAL int aim_wfn_xc_mode_r1(const aim_wfn *wfn, int32_t m, const double **va, const double **vb, double *fac)
{
    if (!wfn || m < 0 || m >= wfn->n_xc_modes || wfn->n_xc_r1_vecs <= 0 || !wfn->xc_r1_vecs ||
        !wfn->xc_r1_mode_a || !wfn->xc_r1_mode_b) return 0;
    int32_t a = wfn->xc_r1_mode_a[m], b = wfn->xc_r1_mode_b[m];
    if (a < 0 || b < 0 || a >= wfn->n_xc_r1_vecs || b >= wfn->n_xc_r1_vecs) return 0;
    if (va) *va = wfn->xc_r1_vecs + (size_t)a * (size_t)wfn->nao;
    if (vb) *vb = wfn->xc_r1_vecs + (size_t)b * (size_t)wfn->nao;
    if (fac) *fac = (a == b) ? 1.0 : 1.41421356237309504880;
    return 1;
}

AIM_INTERNAL const double *aim_wfn_xc_mode_dense(const aim_wfn *wfn, int32_t m, double *scratch)
{
    if (!wfn || m < 0 || m >= wfn->n_xc_modes) return NULL;
    size_t nao = (size_t)wfn->nao;
    if (wfn->xc_ao_mats) return wfn->xc_ao_mats + (size_t)m * nao * nao;
    const double *va = NULL, *vb = NULL;
    double fac = 0.0;
    if (!scratch || !aim_wfn_xc_mode_r1(wfn, m, &va, &vb, &fac)) return NULL;
    const double hf = 0.5 * fac;
    for (size_t i = 0; i < nao; ++i) {
        for (size_t j = 0; j < nao; ++j) scratch[i * nao + j] = hf * (va[i] * vb[j] + vb[i] * va[j]);
    }
    return scratch;
}

AIM_INTERNAL int32_t aim_wfn_rebuild_hermite(aim_wfn *wfn)
{
    free(wfn->hcenters);
    free(wfn->herm_coeffs);
    wfn->hcenters = NULL;
    wfn->herm_coeffs = NULL;
    wfn->n_hcenters = 0;

    int32_t n_tot_modes = 1 + wfn->n_xc_modes;
    int32_t nao = wfn->nao;
    /* the constructors and setters refuse density on functions above the bound; this keeps the tables in range */
    if (wfn->dm1_ao && aim_matrix_above_density_l(wfn, wfn->dm1_ao)) return AIM_ERR_UNSUPPORTED;
    for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
        if (!wfn->xc_ao_mats) {
            if (aim_wfn_xc_mode_r1(wfn, im, NULL, NULL, NULL)) continue; /* vectors were checked when set */
            return AIM_ERR_ARG;
        }
        if (aim_matrix_above_density_l(wfn, wfn->xc_ao_mats + (size_t)im * (size_t)nao * (size_t)nao)) {
            return AIM_ERR_UNSUPPORTED;
        }
    }
    aim_hctr_map cmap = {NULL, 0u, 0u};
    int32_t cap = 64;
    aim_hermite_ctr *ctrs = (aim_hermite_ctr *)calloc((size_t)cap, sizeof(aim_hermite_ctr));
    if (!ctrs) return AIM_ERR_NOMEM;
    int32_t n_ctrs = 0;

    int32_t n_terms_all = wfn->ao_term_off[nao];
    for (int32_t ia = 0; ia < n_terms_all; ++ia) {
        const aim_prim_term *ta = &wfn->terms[ia];
        int la_tot = ta->exp_xyz[0] + ta->exp_xyz[1] + ta->exp_xyz[2];
        if (la_tot > AIM_MAX_ANGULAR_MOMENTUM) continue; /* carries no density: only the integral engine sees it */
        for (int32_t ib = ia; ib < n_terms_all; ++ib) {
            const aim_prim_term *tb = &wfn->terms[ib];
            if (tb->exp_xyz[0] + tb->exp_xyz[1] + tb->exp_xyz[2] > AIM_MAX_ANGULAR_MOMENTUM) continue;
            double p = ta->alpha + tb->alpha;
            double mu = (ta->alpha * tb->alpha) / p;
            double dx = ta->center[0] - tb->center[0];
            double dy = ta->center[1] - tb->center[1];
            double dz = ta->center[2] - tb->center[2];
            double kab = exp(-mu * (dx * dx + dy * dy + dz * dz));
            if (kab < 1e-16) continue;
            double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
            double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
            double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;
            int l_pair = la_tot + tb->exp_xyz[0] + tb->exp_xyz[1] + tb->exp_xyz[2];

            uint64_t kp;
            int64_t kq[3];
            if (!aim_hctr_key(p, Px, Py, Pz, &kp, kq)) { free(ctrs); free(cmap.slots); return AIM_ERR_RANGE; }
            int32_t found = aim_hctr_find(&cmap, kp, kq);
            if (found >= 0) {
                if (l_pair > ctrs[found].L_max) ctrs[found].L_max = l_pair;
            } else {
                if (n_ctrs == cap) {
                    if (cap > INT32_MAX / 2 || (uint64_t)cap * 2 > SIZE_MAX / sizeof(*ctrs)) {
                        free(ctrs); free(cmap.slots);
                        return AIM_ERR_RANGE;
                    }
                    cap *= 2;
                    aim_hermite_ctr *nc = (aim_hermite_ctr *)realloc(ctrs, (size_t)cap * sizeof(aim_hermite_ctr));
                    if (!nc) { free(ctrs); free(cmap.slots); return AIM_ERR_NOMEM; }
                    ctrs = nc;
                }
                int32_t ins_rc = aim_hctr_insert(&cmap, kp, kq, n_ctrs);
                if (ins_rc != AIM_OK) { free(ctrs); free(cmap.slots); return ins_rc; }
                ctrs[n_ctrs].P[0] = Px;
                ctrs[n_ctrs].P[1] = Py;
                ctrs[n_ctrs].P[2] = Pz;
                ctrs[n_ctrs].p = p;
                ctrs[n_ctrs].L_max = l_pair;
                ++n_ctrs;
            }
        }
    }

    aim_int total_tuv = 0;
    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
        int Lc = ctrs[ic].L_max;
        ctrs[ic].n_tuv = ((Lc + 1) * (Lc + 2) * (Lc + 3)) / 6;
        if ((uint64_t)(total_tuv + ctrs[ic].n_tuv) > (SIZE_MAX / sizeof(double) - 1) / (uint64_t)n_tot_modes) {
            free(ctrs); free(cmap.slots);
            return AIM_ERR_RANGE;
        }
        ctrs[ic].coeff_off = total_tuv * (aim_int)n_tot_modes;
        total_tuv += ctrs[ic].n_tuv;
    }

    {
        uint64_t need = ((uint64_t)total_tuv * (uint64_t)n_tot_modes + 1u) * (uint64_t)sizeof(double);
        if (wfn->n_xc_modes > 0 && need > AIM_XC_HERM_MODE_BUDGET_BYTES) {
            free(ctrs); free(cmap.slots);
            wfn->xc_herm_bytes_refused = need;
            return AIM_ERR_NOMEM;
        }
    }
    double *hcoeffs = (double *)calloc((size_t)(total_tuv * (aim_int)n_tot_modes + 1), sizeof(double));
    double *mvals = (double *)calloc((size_t)n_tot_modes, sizeof(double));
    if (!hcoeffs || !mvals) {
        free(ctrs); free(hcoeffs); free(mvals); free(cmap.slots);
        return AIM_ERR_NOMEM;
    }

    int32_t max_prim_l = 0;
    for (int32_t it = 0; it < n_terms_all; ++it) {
        const aim_prim_term *t = &wfn->terms[it];
        int l_tot = t->exp_xyz[0] + t->exp_xyz[1] + t->exp_xyz[2];
        if (l_tot <= AIM_MAX_ANGULAR_MOMENTUM && l_tot > max_prim_l) max_prim_l = l_tot;
    }
    size_t e1d_stride = (size_t)(max_prim_l + 1) * (size_t)(max_prim_l + 1) * (size_t)(2 * max_prim_l + 2);
    double *Ex = (double *)malloc(3u * e1d_stride * sizeof(double));
    if (!Ex) {
        free(mvals); free(ctrs); free(hcoeffs); free(cmap.slots);
        return AIM_ERR_NOMEM;
    }
    double *Ey = Ex + e1d_stride;
    double *Ez = Ex + 2u * e1d_stride;

    int32_t rc = AIM_OK;
    for (int32_t mu_ao = 0; mu_ao < nao && rc == AIM_OK; ++mu_ao) {
        for (int32_t nu_ao = mu_ao; nu_ao < nao && rc == AIM_OK; ++nu_ao) {
            double sym = (mu_ao == nu_ao) ? 1.0 : 2.0;
            mvals[0] = sym * 0.5 * (wfn->dm1_ao[mu_ao * nao + nu_ao] + wfn->dm1_ao[nu_ao * nao + mu_ao]);
            int any_nz = (fabs(mvals[0]) > 1e-16);
            for (int32_t im = 0; im < wfn->n_xc_modes; ++im) {
                const double *va, *vb;
                double fac;
                if (!wfn->xc_ao_mats && aim_wfn_xc_mode_r1(wfn, im, &va, &vb, &fac)) {
                    mvals[1 + im] = sym * 0.5 * fac * (va[mu_ao] * vb[nu_ao] + vb[mu_ao] * va[nu_ao]);
                } else {
                    const double *M = wfn->xc_ao_mats + (size_t)im * (size_t)(nao * nao);
                    mvals[1 + im] = sym * 0.5 * (M[mu_ao * nao + nu_ao] + M[nu_ao * nao + mu_ao]);
                }
                if (fabs(mvals[1 + im]) > 1e-16) any_nz = 1;
            }
            if (!any_nz) continue;

            for (int32_t ia = wfn->ao_term_off[mu_ao]; ia < wfn->ao_term_off[mu_ao + 1] && rc == AIM_OK; ++ia) {
                const aim_prim_term *ta = &wfn->terms[ia];
                for (int32_t ib = wfn->ao_term_off[nu_ao]; ib < wfn->ao_term_off[nu_ao + 1] && rc == AIM_OK; ++ib) {
                    const aim_prim_term *tb = &wfn->terms[ib];
                    double p = ta->alpha + tb->alpha;
                    double mu_red = (ta->alpha * tb->alpha) / p;
                    double dx = ta->center[0] - tb->center[0];
                    double dy = ta->center[1] - tb->center[1];
                    double dz = ta->center[2] - tb->center[2];
                    double kab = exp(-mu_red * (dx * dx + dy * dy + dz * dz));
                    if (kab < 1e-16) continue;
                    double Px = (ta->alpha * ta->center[0] + tb->alpha * tb->center[0]) / p;
                    double Py = (ta->alpha * ta->center[1] + tb->alpha * tb->center[1]) / p;
                    double Pz = (ta->alpha * ta->center[2] + tb->alpha * tb->center[2]) / p;

                    uint64_t kp;
                    int64_t kq[3];
                    int32_t ic_match = aim_hctr_key(p, Px, Py, Pz, &kp, kq) ? aim_hctr_find(&cmap, kp, kq) : -1;
                    if (ic_match < 0) continue;

                    int lxa = ta->exp_xyz[0], lya = ta->exp_xyz[1], lza = ta->exp_xyz[2];
                    int lxb = tb->exp_xyz[0], lyb = tb->exp_xyz[1], lzb = tb->exp_xyz[2];
                    if (lxa + lya + lza > AIM_MAX_ANGULAR_MOMENTUM || lxb + lyb + lzb > AIM_MAX_ANGULAR_MOMENTUM) {
                        continue;
                    }
                    aim_md_1d_gen_dyn(lxa, lxb, p, Px - ta->center[0], Px - tb->center[0], 1.0, Ex);
                    aim_md_1d_gen_dyn(lya, lyb, p, Py - ta->center[1], Py - tb->center[1], 1.0, Ey);
                    aim_md_1d_gen_dyn(lza, lzb, p, Pz - ta->center[2], Pz - tb->center[2], kab, Ez);

                    int ntx = lxa + lxb + 2, nty = lya + lyb + 2, ntz = lza + lzb + 2;
                    double w_ab = ta->weight * tb->weight;
                    double *dst_base = hcoeffs + ctrs[ic_match].coeff_off;
                    for (int t = 0; t <= lxa + lxb && rc == AIM_OK; ++t) {
                        double vx = aim_md_1d_val(Ex, lxb, ntx, lxa, lxb, t);
                        if (vx == 0.0) continue;
                        for (int u = 0; u <= lya + lyb && rc == AIM_OK; ++u) {
                            double vxy = vx * aim_md_1d_val(Ey, lyb, nty, lya, lyb, u);
                            if (vxy == 0.0) continue;
                            for (int v = 0; v <= lza + lzb && rc == AIM_OK; ++v) {
                                double prod = w_ab * vxy * aim_md_1d_val(Ez, lzb, ntz, lza, lzb, v);
                                if (prod == 0.0) continue;
                                int id0 = aim_tuv_idx(t, u, v);
                                double *row = dst_base + (aim_int)id0 * n_tot_modes;
                                rc = aim_daxpy(n_tot_modes, prod, mvals, row);
                            }
                        }
                    }
                }
            }
        }
    }

    free(Ex);
    free(mvals);
    free(cmap.slots);
    if (rc != AIM_OK) {
        free(ctrs);
        free(hcoeffs);
        return rc;
    }

    /* Prune empty Hermite centers and trim each L_max to its actual populated shell. */
    int32_t dst_ctr = 0;
    aim_int kept_tuv = 0;
    for (int32_t ic = 0; ic < n_ctrs; ++ic) {
        const double *hc = hcoeffs + ctrs[ic].coeff_off;
        int best_L = -1;
        for (int L = ctrs[ic].L_max; L >= 0; --L) {
            int i0 = (L * (L + 1) * (L + 2)) / 6;
            int i1 = ((L + 1) * (L + 2) * (L + 3)) / 6;
            int nz = 0;
            for (int id0 = i0; id0 < i1 && !nz; ++id0) {
                const double *row = hc + (aim_int)id0 * n_tot_modes;
                for (int32_t im = 0; im < n_tot_modes; ++im) {
                    if (fabs(row[im]) > 1e-18) { nz = 1; break; }
                }
            }
            if (nz) { best_L = L; break; }
        }
        if (best_L < 0) continue;
        int32_t ntuv = ((best_L + 1) * (best_L + 2) * (best_L + 3)) / 6;
        aim_int new_off = kept_tuv * (aim_int)n_tot_modes;
        if (new_off != ctrs[ic].coeff_off) {
            memmove(hcoeffs + new_off, hc, (size_t)ntuv * (size_t)n_tot_modes * sizeof(double));
        }
        ctrs[dst_ctr] = ctrs[ic];
        ctrs[dst_ctr].L_max = best_L;
        ctrs[dst_ctr].n_tuv = ntuv;
        ctrs[dst_ctr].coeff_off = new_off;
        kept_tuv += ntuv;
        ++dst_ctr;
    }
    if (dst_ctr > 0 && dst_ctr < n_ctrs) {
        aim_hermite_ctr *shrunk = (aim_hermite_ctr *)realloc(ctrs, (size_t)dst_ctr * sizeof(aim_hermite_ctr));
        if (shrunk) ctrs = shrunk;
    }
    if (kept_tuv < total_tuv) {
        double *hc_shrunk = (double *)realloc(hcoeffs, (size_t)(kept_tuv * (aim_int)n_tot_modes + 1) * sizeof(double));
        if (hc_shrunk) hcoeffs = hc_shrunk;
    }

    wfn->n_hcenters = dst_ctr;
    wfn->hcenters = ctrs;
    wfn->herm_coeffs = hcoeffs;
    wfn->herm_dirty = 0;
    aim_wfn_detect_mirror_planes(wfn);
    return AIM_OK;
}

aim_wfn *aim_wfn_create_gto(
    int32_t n_atoms,
    const double *atomic_Z,
    const double *atom_xyz,
    int32_t n_shells,
    const int32_t *shell_atom,
    const int32_t *shell_l,
    const int32_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int32_t cart,
    int32_t coeffs_are_norm,
    int32_t n_no,
    const double *no_occ,
    const double *no_C)
{
    if (n_atoms <= 0 || !atomic_Z || !atom_xyz || n_shells <= 0 || !shell_atom ||
        !shell_l || !shell_nprim || !prim_exponents || !prim_coeffs ||
        (cart != 0 && cart != 1) || (coeffs_are_norm != 0 && coeffs_are_norm != 1) ||
        n_no <= 0 || !no_occ || !no_C) {
        return NULL;
    }
    if (n_atoms > (INT32_MAX - 1) / 3 || (uint64_t)n_atoms * 3 > SIZE_MAX / sizeof(double) ||
        n_no > AIM_MAX_SQUARE || n_shells > AIM_MAX_SQUARE) return NULL;
    if (!aim_all_finite(atomic_Z, (size_t)n_atoms) || !aim_coords_ok(atom_xyz, 3 * (size_t)n_atoms) ||
        !aim_all_finite(no_occ, (size_t)n_no)) {
        return NULL;
    }

    int32_t nao = 0;
    int32_t total_terms = 0;
    size_t n_prim_all = 0;
    aim_sh_poly_set pset;
    memset(&pset, 0, sizeof(pset));
    for (int32_t is = 0; is < n_shells; ++is) {
        int32_t l = shell_l[is];
        int32_t np = shell_nprim[is];
        if (l < 0 || l > AIM_MAX_ANGULAR_MOMENTUM || np <= 0 ||
            shell_atom[is] < 0 || shell_atom[is] >= n_atoms) {
            aim_sh_poly_set_free(&pset);
            return NULL;
        }
        int nc = aim_build_shell_polys(l, cart, &pset);
        if (nc <= 0) {
            aim_sh_poly_set_free(&pset);
            return NULL;
        }
        nao += nc;
        if (nao > AIM_MAX_SQUARE) {
            aim_sh_poly_set_free(&pset);
            return NULL;
        }
        int64_t shell_terms = 0;
        for (int k = 0; k < nc; ++k) {
            shell_terms += (int64_t)np * pset.polys[k].n_terms;
        }
        if (shell_terms > INT32_MAX - (int64_t)total_terms ||
            (uint64_t)total_terms + (uint64_t)shell_terms > SIZE_MAX / sizeof(aim_prim_term)) {
            aim_sh_poly_set_free(&pset);
            return NULL;
        }
        total_terms += (int32_t)shell_terms;
        if (!aim_alphas_ok(prim_exponents + n_prim_all, (size_t)np) ||
            !aim_all_finite(prim_coeffs + n_prim_all, (size_t)np)) {
            aim_sh_poly_set_free(&pset);
            return NULL;
        }
        n_prim_all += (size_t)np;
    }
    uint64_t dm_count64 = (uint64_t)nao * (uint64_t)nao;
    uint64_t coeff_count64 = (uint64_t)n_no * (uint64_t)nao;
    if (dm_count64 > SIZE_MAX / sizeof(double) ||
        coeff_count64 > SIZE_MAX / sizeof(double) ||
        !aim_all_finite(no_C, (size_t)n_no * (size_t)nao)) {
        aim_sh_poly_set_free(&pset);
        return NULL;
    }
    size_t dm_count = (size_t)dm_count64, coeff_count = (size_t)coeff_count64;

    aim_wfn *wfn = (aim_wfn *)calloc(1, sizeof(aim_wfn));
    if (!wfn) {
        aim_sh_poly_set_free(&pset);
        return NULL;
    }
    wfn->n_atoms = n_atoms;
    wfn->cart = cart;
    wfn->nao = nao;
    wfn->n_no = n_no;
    wfn->c_light = AIM_C_AU;
    wfn->atomic_Z = (double *)malloc((size_t)n_atoms * sizeof(double));
    wfn->atom_xyz = (double *)malloc((size_t)(n_atoms * 3) * sizeof(double));
    wfn->ao_term_off = (int32_t *)malloc((size_t)(nao + 1) * sizeof(int32_t));
    wfn->terms = (aim_prim_term *)malloc((size_t)total_terms * sizeof(aim_prim_term));
    wfn->no_occ = (double *)malloc((size_t)n_no * sizeof(double));
    wfn->no_C = (double *)malloc(coeff_count * sizeof(double));
    wfn->dm1_ao = (double *)calloc(dm_count, sizeof(double));

    if (!wfn->atomic_Z || !wfn->atom_xyz || !wfn->ao_term_off || !wfn->terms ||
        !wfn->no_occ || !wfn->no_C || !wfn->dm1_ao) {
        aim_sh_poly_set_free(&pset);
        aim_wfn_destroy(wfn);
        return NULL;
    }

    memcpy(wfn->atomic_Z, atomic_Z, (size_t)n_atoms * sizeof(double));
    memcpy(wfn->atom_xyz, atom_xyz, (size_t)(n_atoms * 3) * sizeof(double));
    memcpy(wfn->no_occ, no_occ, (size_t)n_no * sizeof(double));
    memcpy(wfn->no_C, no_C, coeff_count * sizeof(double));

    double nelec = 0.0;
    for (int32_t i = 0; i < n_no; ++i) nelec += no_occ[i];
    wfn->nelec = nelec;

    int32_t ao_cur = 0, term_cur = 0, prim_cur = 0;
    for (int32_t is = 0; is < n_shells; ++is) {
        int32_t a_idx = shell_atom[is];
        int32_t l = shell_l[is];
        int32_t np = shell_nprim[is];
        int nc = aim_build_shell_polys(l, cart, &pset);
        if (nc <= 0) {
            aim_sh_poly_set_free(&pset);
            aim_wfn_destroy(wfn);
            return NULL;
        }
        double df_l = aim_dfact_odd(2 * l - 1);

        for (int k = 0; k < nc; ++k) {
            const aim_sh_poly *pk = &pset.polys[k];
            wfn->ao_term_off[ao_cur] = term_cur;
            for (int32_t ip = 0; ip < np; ++ip) {
                double al = prim_exponents[prim_cur + ip];
                double cf = prim_coeffs[prim_cur + ip];
                double rad_norm = coeffs_are_norm
                    ? pow(2.0 * al / AIM_PI, 0.75) * sqrt(pow(4.0 * al, (double)l) / df_l)
                    : 1.0;
                for (int it = 0; it < pk->n_terms; ++it) {
                    aim_prim_term *trm = &wfn->terms[term_cur++];
                    trm->center[0] = atom_xyz[3 * a_idx + 0];
                    trm->center[1] = atom_xyz[3 * a_idx + 1];
                    trm->center[2] = atom_xyz[3 * a_idx + 2];
                    trm->alpha = al;
                    trm->weight = cf * rad_norm * pk->c[it];
                    trm->exp_xyz[0] = pk->lx[it];
                    trm->exp_xyz[1] = pk->ly[it];
                    trm->exp_xyz[2] = pk->lz[it];
                }
            }
            ++ao_cur;
        }
        prim_cur += np;
    }
    aim_sh_poly_set_free(&pset);
    wfn->ao_term_off[nao] = term_cur;

    /* Retain the input shell scheme alongside the flattened AO terms. This is
     * an archive of the source representation; the existing density kernels
     * continue to consume wfn->terms and wfn->ao_term_off. */
    if (n_prim_all > INT32_MAX) {
        aim_wfn_destroy(wfn);
        return NULL;
    }
    int32_t *shell_offsets = (int32_t *)malloc(((size_t)n_shells + 1u) * sizeof(*shell_offsets));
    int32_t *shell_cart = (int32_t *)malloc((size_t)n_shells * sizeof(*shell_cart));
    int32_t *shell_group = (int32_t *)malloc((size_t)n_shells * sizeof(*shell_group));
    int32_t *shell_norm = (int32_t *)malloc((size_t)n_shells * sizeof(*shell_norm));
    if (!shell_offsets || !shell_cart || !shell_group || !shell_norm) {
        free(shell_offsets); free(shell_cart); free(shell_group); free(shell_norm);
        aim_wfn_destroy(wfn);
        return NULL;
    }
    size_t primitive_offset = 0;
    shell_offsets[0] = 0;
    for (int32_t is = 0; is < n_shells; ++is) {
        primitive_offset += (size_t)shell_nprim[is];
        shell_offsets[is + 1] = (int32_t)primitive_offset;
        shell_cart[is] = cart;
        shell_group[is] = is;
        shell_norm[is] = coeffs_are_norm;
    }
    aim_wfn_basis_shells shell_view = {
        n_shells, (int32_t)n_prim_all, shell_atom, shell_l, shell_cart, shell_group,
        shell_norm, shell_offsets, prim_exponents, prim_coeffs
    };
    int32_t shell_rc = aim_wfn_set_basis_shells(wfn, &shell_view);
    free(shell_offsets); free(shell_cart); free(shell_group); free(shell_norm);
    if (shell_rc != AIM_OK) {
        aim_wfn_destroy(wfn);
        return NULL;
    }

    double *weighted_C = (double *)malloc(coeff_count * sizeof(double));
    if (!weighted_C) {
        aim_wfn_destroy(wfn);
        return NULL;
    }
    int32_t rc = AIM_OK;
    for (int32_t i = 0; i < n_no && rc == AIM_OK; ++i) {
        rc = aim_dcopy(nao, wfn->no_C + (size_t)i * (size_t)nao,
                       weighted_C + (size_t)i * (size_t)nao);
        if (rc == AIM_OK) rc = aim_dscal(nao, no_occ[i], weighted_C + (size_t)i * (size_t)nao);
    }
    if (rc == AIM_OK) rc = aim_dgemm(1, 0, nao, nao, n_no, 1.0, wfn->no_C, weighted_C, 0.0, wfn->dm1_ao);
    free(weighted_C);
    if (rc == AIM_OK) rc = fabs(nelec - 1.0) < 1e-12
               ? aim_wfn_set_1e_exact_cumulant(wfn) : aim_wfn_rebuild_hermite(wfn);
    if (rc == AIM_OK) (void)aim_wfn_build_jet_plan(wfn);
    if (rc == AIM_OK) rc = aim_wfn_assign_center_roles(wfn);
    if (rc != AIM_OK) {
        aim_wfn_destroy(wfn);
        return NULL;
    }
    return wfn;
}

aim_wfn *aim_wfn_create_gto_i64(
    int64_t n_atoms,
    const double *nuclear_charges,
    const double *atom_xyz,
    int64_t n_shells,
    const int64_t *shell_atom,
    const int64_t *shell_l,
    const int64_t *shell_nprim,
    const double *prim_exponents,
    const double *prim_coeffs,
    int64_t is_cartesian,
    int64_t coeffs_are_norm,
    int64_t n_orbitals,
    const double *orbital_occupations,
    const double *orbital_coeffs)
{
    if (n_atoms <= 0 || n_atoms > (INT32_MAX - 1) / 3 || (uint64_t)n_atoms * 3 > SIZE_MAX / sizeof(double) ||
        n_shells <= 0 || n_shells > AIM_MAX_SQUARE || !nuclear_charges || !atom_xyz ||
        !orbital_occupations || !orbital_coeffs || !prim_exponents || !prim_coeffs ||
        n_orbitals <= 0 || n_orbitals > AIM_MAX_SQUARE || !shell_atom || !shell_l || !shell_nprim ||
        (is_cartesian != 0 && is_cartesian != 1) || (coeffs_are_norm != 0 && coeffs_are_norm != 1)) {
        return NULL;
    }
    int32_t *sa = (int32_t *)malloc((size_t)n_shells * sizeof(int32_t));
    int32_t *sl = (int32_t *)malloc((size_t)n_shells * sizeof(int32_t));
    int32_t *snp = (int32_t *)malloc((size_t)n_shells * sizeof(int32_t));
    if (!sa || !sl || !snp) {
        free(sa); free(sl); free(snp);
        return NULL;
    }
    for (int64_t i = 0; i < n_shells; ++i) {
        if (shell_atom[i] < 0 || shell_atom[i] >= n_atoms || shell_l[i] < 0 || shell_l[i] > AIM_MAX_ANGULAR_MOMENTUM ||
            shell_nprim[i] <= 0 || shell_nprim[i] > INT32_MAX) {
            free(sa); free(sl); free(snp);
            return NULL;
        }
        sa[i] = (int32_t)shell_atom[i];
        sl[i] = (int32_t)shell_l[i];
        snp[i] = (int32_t)shell_nprim[i];
    }
    aim_wfn *wfn = aim_wfn_create_gto(
        (int32_t)n_atoms, nuclear_charges, atom_xyz, (int32_t)n_shells, sa, sl, snp,
        prim_exponents, prim_coeffs, (int32_t)is_cartesian, (int32_t)coeffs_are_norm,
        (int32_t)n_orbitals, orbital_occupations, orbital_coeffs);
    free(sa);
    free(sl);
    free(snp);
    return wfn;
}

static void aim_wfn_clear_det_exchange(aim_wfn *wfn)
{
    if (!wfn) return;
    free(wfn->xc_det_mode_a);
    free(wfn->xc_det_mode_b);
    free(wfn->xc_r1_vecs);
    free(wfn->xc_r1_mode_a);
    free(wfn->xc_r1_mode_b);
    wfn->xc_det_mode_a = NULL;
    wfn->xc_det_mode_b = NULL;
    wfn->xc_is_det_exchange = 0;
    wfn->n_xc_r1_vecs = 0;
    wfn->xc_r1_vecs = NULL;
    wfn->xc_r1_mode_a = NULL;
    wfn->xc_r1_mode_b = NULL;
}

int32_t aim_wfn_set_cumulant_modes(
    aim_wfn *wfn, int32_t n_modes, const double *mode_lambdas, const double *mode_ao_mats)
{
    if (!wfn || n_modes < 0 || (n_modes > 0 && (!mode_lambdas || !mode_ao_mats))) {
        return AIM_ERR_ARG;
    }
    if (n_modes == INT32_MAX ||
        (uint64_t)n_modes > SIZE_MAX / sizeof(double) / (size_t)wfn->nao / (size_t)wfn->nao) return AIM_ERR_RANGE;
    if (n_modes > 0 && (!aim_all_finite(mode_lambdas, (size_t)n_modes) ||
                        !aim_all_finite(mode_ao_mats, (size_t)n_modes * (size_t)wfn->nao * (size_t)wfn->nao))) {
        return AIM_ERR_ARG;
    }
    for (int32_t im = 0; im < n_modes; ++im) { /* refused before anything changes */
        if (aim_matrix_above_density_l(wfn, mode_ao_mats + (size_t)im * (size_t)wfn->nao * (size_t)wfn->nao)) {
            return AIM_ERR_UNSUPPORTED;
        }
    }
    aim_wfn_clear_det_exchange(wfn);
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    wfn->xc_lambdas = NULL;
    wfn->xc_ao_mats = NULL;
    wfn->xc_herm_bytes_refused = 0;
    wfn->n_xc_modes = n_modes;
    if (n_modes > 0) {
        size_t n2 = (size_t)wfn->nao * (size_t)wfn->nao;
        wfn->xc_lambdas = (double *)malloc((size_t)n_modes * sizeof(double));
        wfn->xc_ao_mats = (double *)malloc((size_t)n_modes * n2 * sizeof(double));
        if (!wfn->xc_lambdas || !wfn->xc_ao_mats) {
            wfn->n_xc_modes = 0;
            aim_wfn_mark_pair_unavailable(wfn);
            return AIM_ERR_NOMEM;
        }
        memcpy(wfn->xc_lambdas, mode_lambdas, (size_t)n_modes * sizeof(double));
        memcpy(wfn->xc_ao_mats, mode_ao_mats, (size_t)n_modes * n2 * sizeof(double));
    }
    int32_t rc = aim_wfn_rebuild_hermite(wfn);
    wfn->pair_unavailable = (rc != AIM_OK);
    if (rc != AIM_OK && wfn->xc_herm_bytes_refused) {
        /* the modes alone exceed the budget: keep the density tables, withhold the pair density */
        uint64_t refused = wfn->xc_herm_bytes_refused;
        aim_wfn_mark_pair_unavailable(wfn);
        wfn->xc_herm_bytes_refused = refused;
    }
    return rc;
}

AIM_INTERNAL void aim_wfn_mark_pair_unavailable(aim_wfn *wfn)
{
    aim_wfn_clear_det_exchange(wfn);
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    wfn->xc_lambdas = NULL;
    wfn->xc_ao_mats = NULL;
    wfn->n_xc_modes = 0;
    wfn->xc_tier = AIM_XC_NONE;
    wfn->xc_trunc_residual = 0.0;
    (void)aim_wfn_rebuild_hermite(wfn);
    wfn->pair_unavailable = 1;
}

AIM_INTERNAL void aim_wfn_mark_pair_unavailable_reason(aim_wfn *wfn, const char *reason)
{
    aim_wfn_mark_pair_unavailable(wfn);
    if (reason && *reason && !wfn->pair_unavailable_reason[0]) {
        (void)snprintf(wfn->pair_unavailable_reason, sizeof(wfn->pair_unavailable_reason), "%s", reason);
    }
}

int32_t aim_wfn_pair_density_unavailable(const aim_wfn *wfn, char *reason_out, size_t cap)
{
    if (!wfn) return AIM_ERR_ARG;
    if (reason_out && cap > 0) {
        (void)snprintf(reason_out, cap, "%s", wfn->pair_unavailable ? wfn->pair_unavailable_reason : "");
    }
    return wfn->pair_unavailable ? 1 : 0;
}

/* A setter that cannot deliver leaves a handle with an exact 2-RDM as it was, and any other one unavailable */
static int32_t aim_setter_failed(aim_wfn *wfn, int32_t rc)
{
    if (!(wfn->xc_tier == AIM_XC_EXACT_2RDM && !wfn->pair_unavailable)) aim_wfn_mark_pair_unavailable(wfn);
    return rc;
}

/* Alpha and beta occupations of orbital i in the determinant: returns 0 if the occupation is not that of one */
AIM_INTERNAL int aim_det_spin_occ(const aim_wfn *wfn, int32_t i, int *na, int *nb)
{
    double occ = wfn->no_occ[i];
    int spin = wfn->no_spin ? wfn->no_spin[i] : AIM_SPIN_ANY;
    *na = 0;
    *nb = 0;
    if (fabs(occ) <= AIM_OCC_TOL) return 1;
    if (fabs(occ - 2.0) <= AIM_OCC_TOL && spin == AIM_SPIN_ANY) {
        *na = *nb = 1;
        return 1;
    }
    if (fabs(occ - 1.0) <= AIM_OCC_TOL) {
        if (spin == AIM_SPIN_BETA) *nb = 1;
        else *na = 1;
        return 1;
    }
    return 0;
}

int32_t aim_wfn_set_1e_exact_cumulant(aim_wfn *wfn)
{
    if (!wfn) return AIM_ERR_ARG;
    if (!(wfn->nelec <= 1.0 + 1e-6)) return AIM_ERR_UNSUPPORTED; /* it would cancel all electron repulsion */
    wfn->xc_tier = AIM_XC_NONE;
    wfn->xc_trunc_residual = 0.0;
    double lam = -1.0;
    return aim_wfn_set_cumulant_modes(wfn, 1, &lam, wfn->dm1_ao);
}

/* Installs factorized cumulant modes (ownership of all arrays passes to the handle, also on failure). */
static int32_t aim_wfn_install_r1_modes(aim_wfn *wfn, int32_t n_modes, double *lams, int32_t n_r1,
                                       double *r1v, int32_t *r1a, int32_t *r1b)
{
    for (int32_t k = 0; k < n_r1; ++k) {
        if (aim_vector_above_density_l(wfn, r1v + (size_t)k * (size_t)wfn->nao)) {
            free(lams); free(r1v); free(r1a); free(r1b);
            return AIM_ERR_UNSUPPORTED;
        }
    }
    aim_wfn_clear_det_exchange(wfn);
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    wfn->xc_ao_mats = NULL;
    wfn->xc_lambdas = lams;
    wfn->n_xc_modes = n_modes;
    wfn->n_xc_r1_vecs = n_r1;
    wfn->xc_r1_vecs = r1v;
    wfn->xc_r1_mode_a = r1a;
    wfn->xc_r1_mode_b = r1b;
    wfn->xc_herm_bytes_refused = 0;
    int32_t rc = aim_wfn_rebuild_hermite(wfn);
    wfn->pair_unavailable = (rc != AIM_OK);
    return rc;
}

int32_t aim_wfn_set_rhf_exchange_cumulant(aim_wfn *wfn)
{
    if (!wfn) return AIM_ERR_ARG;
    if (wfn->no_exchange) return aim_setter_failed(wfn, AIM_ERR_UNSUPPORTED);
    /* a determinant needs integer occupations and known relative spins of its singly occupied orbitals */
    int32_t n_occ = 0, n_single_any = 0, n_labelled = 0;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        int na, nb;
        if (!aim_det_spin_occ(wfn, i, &na, &nb)) {
            return aim_setter_failed(wfn, AIM_ERR_UNSUPPORTED);
        }
        if (na + nb == 0) continue;
        ++n_occ;
        if (wfn->no_spin && wfn->no_spin[i] != AIM_SPIN_ANY) ++n_labelled;
        else if (na + nb == 1) ++n_single_any;
    }
    if (n_single_any > 1 || (n_single_any == 1 && n_labelled > 0)) {
        return aim_setter_failed(wfn, AIM_ERR_UNSUPPORTED);
    }
    if (n_occ <= 0) {
        wfn->xc_tier = AIM_XC_HF_EXCHANGE;
        wfn->xc_trunc_residual = 0.0;
        return aim_wfn_set_cumulant_modes(wfn, 0, NULL, NULL);
    }
    size_t max_modes = wfn->mo_C_im ? ((size_t)n_occ * (size_t)n_occ) : ((size_t)n_occ * ((size_t)n_occ + 1) / 2);
    size_t nao = (size_t)wfn->nao;
    if (!wfn->mo_C_im) {
        /* Real orbitals: each mode is the rank-2 pair of two occupied orbitals, so store the occupied coefficient
         * vectors once (n_occ * nao) and index them; no dense nao * nao matrix per orbital pair. */
        if (max_modes > (size_t)INT32_MAX || (size_t)n_occ > SIZE_MAX / sizeof(double) / nao)
            return aim_setter_failed(wfn, AIM_ERR_RANGE);
        double *rl = (double *)calloc(max_modes, sizeof(double));
        double *rv = (double *)malloc((size_t)n_occ * nao * sizeof(double));
        int32_t *ra = (int32_t *)malloc(max_modes * sizeof(int32_t));
        int32_t *rb = (int32_t *)malloc(max_modes * sizeof(int32_t));
        int32_t *da = (int32_t *)malloc(max_modes * sizeof(int32_t));
        int32_t *db = (int32_t *)malloc(max_modes * sizeof(int32_t));
        int32_t *oid = (int32_t *)malloc((size_t)n_occ * sizeof(int32_t));
        if (!rl || !rv || !ra || !rb || !da || !db || !oid) {
            free(rl); free(rv); free(ra); free(rb); free(da); free(db); free(oid);
            return aim_setter_failed(wfn, AIM_ERR_NOMEM);
        }
        int32_t k_occ = 0;
        for (int32_t i = 0; i < wfn->n_no; ++i) {
            int na, nb;
            aim_det_spin_occ(wfn, i, &na, &nb);
            if (na + nb > 0) {
                memcpy(rv + (size_t)k_occ * nao, wfn->no_C + (size_t)i * nao, nao * sizeof(double));
                oid[k_occ++] = i;
            }
        }
        int32_t nm = 0;
        for (int32_t a = 0; a < n_occ; ++a) {
            int na_a, nb_a;
            aim_det_spin_occ(wfn, oid[a], &na_a, &nb_a);
            for (int32_t b = a; b < n_occ; ++b) {
                int na_b, nb_b;
                aim_det_spin_occ(wfn, oid[b], &na_b, &nb_b);
                int shared = na_a * na_b + nb_a * nb_b; /* spin channels holding both orbitals */
                if (shared == 0) continue;
                da[nm] = oid[a];
                db[nm] = oid[b];
                ra[nm] = a;
                rb[nm] = b;
                rl[nm] = -(double)shared;
                ++nm;
            }
        }
        free(oid);
        wfn->xc_tier = AIM_XC_HF_EXCHANGE;
        wfn->xc_trunc_residual = 0.0;
        int32_t irc = aim_wfn_install_r1_modes(wfn, nm, rl, n_occ, rv, ra, rb);
        if (irc == AIM_OK && nm > 0) {
            wfn->xc_is_det_exchange = 1;
            wfn->xc_det_mode_a = da;
            wfn->xc_det_mode_b = db;
            return AIM_OK;
        }
        free(da); free(db);
        if (irc != AIM_OK) {
            uint64_t refused = wfn->xc_herm_bytes_refused;
            aim_wfn_mark_pair_unavailable(wfn);
            wfn->xc_herm_bytes_refused = refused;
        }
        return irc;
    }
    if (max_modes > SIZE_MAX / sizeof(double) / nao / nao)
        return aim_setter_failed(wfn, AIM_ERR_RANGE);
    double *lams = (double *)calloc(max_modes, sizeof(double));
    double *mats = (double *)calloc(max_modes * nao * nao, sizeof(double));
    int32_t *occ_ids = (int32_t *)malloc((size_t)n_occ * sizeof(int32_t));
    int32_t *mode_a = (int32_t *)malloc(max_modes * sizeof(int32_t));
    int32_t *mode_b = (int32_t *)malloc(max_modes * sizeof(int32_t));
    if (!lams || !mats || !occ_ids || !mode_a || !mode_b) {
        free(lams); free(mats); free(occ_ids); free(mode_a); free(mode_b);
        return aim_setter_failed(wfn, AIM_ERR_NOMEM);
    }
    int32_t k = 0, m_idx = 0, rc = AIM_OK;
    for (int32_t i = 0; i < wfn->n_no; ++i) {
        int na, nb;
        aim_det_spin_occ(wfn, i, &na, &nb);
        if (na + nb > 0) occ_ids[k++] = i;
    }
    for (int32_t a = 0; a < n_occ && rc == AIM_OK; ++a) {
        int32_t ia = occ_ids[a];
        int na_a, nb_a;
        aim_det_spin_occ(wfn, ia, &na_a, &nb_a);
        for (int32_t b = a; b < n_occ; ++b) {
            int32_t ib = occ_ids[b];
            int na_b, nb_b;
            aim_det_spin_occ(wfn, ib, &na_b, &nb_b);
            int shared = na_a * na_b + nb_a * nb_b; /* spin channels holding both orbitals */
            if (shared == 0) continue;
            double fac = (a == b) ? 1.0 : sqrt(2.0);
            const double *cr_a = wfn->no_C + (size_t)ia * nao;
            const double *cr_b = wfn->no_C + (size_t)ib * nao;
            const double *ci_a = wfn->mo_C_im ? wfn->mo_C_im + (size_t)ia * nao : NULL;
            const double *ci_b = wfn->mo_C_im ? wfn->mo_C_im + (size_t)ib * nao : NULL;
            mode_a[m_idx] = ia;
            mode_b[m_idx] = ib;
            lams[m_idx] = -(double)shared;
            double *M = mats + (size_t)m_idx * nao * nao;
            rc = aim_dger(wfn->nao, wfn->nao, 0.5 * fac, cr_a, cr_b, M, wfn->nao);
            if (rc == AIM_OK) rc = aim_dger(wfn->nao, wfn->nao, 0.5 * fac, cr_b, cr_a, M, wfn->nao);
            if (rc == AIM_OK && ci_a && ci_b)
                rc = aim_dger(wfn->nao, wfn->nao, 0.5 * fac, ci_a, ci_b, M, wfn->nao);
            if (rc == AIM_OK && ci_a && ci_b)
                rc = aim_dger(wfn->nao, wfn->nao, 0.5 * fac, ci_b, ci_a, M, wfn->nao);
            if (rc != AIM_OK) break;
            ++m_idx;
            if (ci_a && ci_b && a < b) {
                mode_a[m_idx] = -1;
                mode_b[m_idx] = -1;
                lams[m_idx] = -(double)shared;
                double *Mim = mats + (size_t)m_idx * nao * nao;
                rc = aim_dger(wfn->nao, wfn->nao, 0.5 * fac, cr_a, ci_b, Mim, wfn->nao);
                if (rc == AIM_OK) rc = aim_dger(wfn->nao, wfn->nao, 0.5 * fac, ci_b, cr_a, Mim, wfn->nao);
                if (rc == AIM_OK) rc = aim_dger(wfn->nao, wfn->nao, -0.5 * fac, ci_a, cr_b, Mim, wfn->nao);
                if (rc == AIM_OK) rc = aim_dger(wfn->nao, wfn->nao, -0.5 * fac, cr_b, ci_a, Mim, wfn->nao);
                if (rc != AIM_OK) break;
                ++m_idx;
            }
        }
    }
    free(occ_ids);
    if (rc != AIM_OK) {
        free(lams); free(mats); free(mode_a); free(mode_b);
        return aim_setter_failed(wfn, rc);
    }
    wfn->xc_tier = AIM_XC_HF_EXCHANGE;
    wfn->xc_trunc_residual = 0.0;
    rc = aim_wfn_set_cumulant_modes(wfn, m_idx, lams, mats);
    if (rc == AIM_OK && m_idx > 0) {
        wfn->xc_is_det_exchange = 1;
        wfn->xc_det_mode_a = mode_a;
        wfn->xc_det_mode_b = mode_b;
    } else {
        free(mode_a);
        free(mode_b);
        if (rc != AIM_OK) aim_wfn_mark_pair_unavailable(wfn);
    }
    free(lams);
    free(mats);
    return rc;
}

/* Check the particle traces and the contraction in the shared orthonormal MO basis. */
static int32_t aim_check_active_2rdm(const aim_wfn *wfn, int32_t n_inact, const int32_t *inact_mo_idx,
                                       int32_t n_act, const int32_t *act_mo_idx, int has_ref,
                                       const double *rdm1_act, const double *rdm2_act_chem, double *p2_scale)
{
    int64_t count = (int64_t)n_inact + n_act;
    if (count > AIM_MAX_SQUARE) return AIM_ERR_RANGE;
    uint64_t n2 = (uint64_t)n_act * n_act;
    uint64_t modes = (uint64_t)count * (count + 1) / 2;
    if ((n2 && n2 > SIZE_MAX / sizeof(double) / n2) ||
        modes > SIZE_MAX / sizeof(double) / (size_t)wfn->nao / (size_t)wfn->nao) return AIM_ERR_RANGE;
    for (int32_t k = 0; k < n_inact + n_act; ++k) {
        int32_t p = k < n_inact ? (inact_mo_idx ? inact_mo_idx[k] : k)
                                : (act_mo_idx ? act_mo_idx[k - n_inact] : k);
        if (p < 0 || (!has_ref && p >= wfn->n_no) ||
            (uint64_t)(p + INT64_C(1)) > SIZE_MAX / sizeof(double) / (size_t)wfn->nao) return AIM_ERR_RANGE;
        for (int32_t j = 0; j < k; ++j) {
            int32_t q = j < n_inact ? (inact_mo_idx ? inact_mo_idx[j] : j)
                                    : (act_mo_idx ? act_mo_idx[j - n_inact] : j);
            if (p == q) return AIM_ERR_UNSUPPORTED;
        }
    }
    size_t na = (size_t)n_act, n4 = na * na * na * na;
    double n_e = 0.0, tr2 = 0.0;
    for (size_t k = 0; k < na * na; ++k) {
        if (!isfinite(rdm1_act[k])) return AIM_ERR_UNSUPPORTED;
    }
    for (size_t k = 0; k < n4; ++k) {
        if (!isfinite(rdm2_act_chem[k])) return AIM_ERR_UNSUPPORTED;
    }
    for (size_t u = 0; u < na; ++u) {
        n_e += rdm1_act[u * na + u];
        for (size_t x = 0; x < na; ++x) tr2 += rdm2_act_chem[((u * na + u) * na + x) * na + x];
    }
    if (n_act > 0) {
        double particles = round(n_e);
        if (!isfinite(n_e) || fabs(n_e - particles) > AIM_RDM2_TRACE_TOL ||
            particles < 0.0 || particles > 2.0 * n_act) return AIM_ERR_UNSUPPORTED;
        double target = particles * (particles - 1.0), tol = AIM_RDM2_TRACE_TOL * fmax(1.0, fabs(target));
        *p2_scale = fabs(tr2 - target) <= fabs(2.0 * tr2 - target) ? 1.0 : 2.0;
        if (!(fabs(*p2_scale * tr2 - target) <= tol)) return AIM_ERR_UNSUPPORTED;
        if (particles < 2.0) {
            for (size_t k = 0; k < n4; ++k)
                if (fabs(rdm2_act_chem[k]) > AIM_RDM2_TRACE_TOL) return AIM_ERR_UNSUPPORTED;
        }
        for (size_t u = 0; u < na; ++u) {
            for (size_t v = 0; v < na; ++v) {
                double d = rdm1_act[u * na + v];
                double dt = rdm1_act[v * na + u];
                if (fabs(d - dt) > AIM_RDM2_TRACE_TOL * fmax(1.0, fabs(d))) return AIM_ERR_UNSUPPORTED;
                double sum = 0.0;
                for (size_t x = 0; x < na; ++x) {
                    sum += rdm2_act_chem[((u * na + v) * na + x) * na + x];
                    for (size_t y = 0; y < na; ++y) {
                        double p = rdm2_act_chem[((u * na + v) * na + x) * na + y];
                        double exchange = rdm2_act_chem[((x * na + y) * na + u) * na + v];
                        double adjoint = rdm2_act_chem[((v * na + u) * na + y) * na + x];
                        double elem_tol = AIM_RDM2_TRACE_TOL * fmax(1.0, fabs(p));
                        if (fabs(p - exchange) > elem_tol || fabs(p - adjoint) > elem_tol)
                            return AIM_ERR_UNSUPPORTED;
                    }
                }
                double expected = (particles - 1.0) * d;
                if (!(fabs(*p2_scale * sum - expected) <= AIM_RDM2_TRACE_TOL * fmax(1.0, fabs(expected))))
                    return AIM_ERR_UNSUPPORTED;
            }
        }
    }
    if (!(fabs(2.0 * (double)n_inact + n_e - wfn->nelec) <= AIM_NELEC_TOL)) return AIM_ERR_UNSUPPORTED;
    return AIM_OK;
}

/* The partial trace assumes an orthonormal basis. Check the complete
 * inactive + active subspace in the overlap metric used by AIM. */
static int32_t aim_check_active_reference(const aim_wfn *wfn, int32_t n_mo, const double *C)
{
    if (n_mo == 0) return AIM_OK;
    size_t nao = (size_t)wfn->nao, n = (size_t)n_mo;
    double *S = (double *)malloc(nao * nao * sizeof(double));
    double *CS = (double *)malloc(n * nao * sizeof(double));
    double *gram = (double *)malloc(n * n * sizeof(double));
    if (!S || !CS || !gram) {
        free(S); free(CS); free(gram);
        return AIM_ERR_NOMEM;
    }

    int32_t rc = aim_md_int1e(wfn, S, NULL, NULL);
    if (rc == AIM_OK) rc = aim_dgemm(0, 0, n_mo, wfn->nao, wfn->nao, 1.0, C, S, 0.0, CS);
    if (rc == AIM_OK) rc = aim_dgemm(0, 1, n_mo, n_mo, wfn->nao, 1.0, CS, C, 0.0, gram);
    if (rc == AIM_OK) {
        for (size_t p = 0; p < n && rc == AIM_OK; ++p) {
            for (size_t q = 0; q < n; ++q) {
                double target = (p == q) ? 1.0 : 0.0;
                if (!(fabs(gram[p * n + q] - target) <= AIM_RDM2_TRACE_TOL)) {
                    rc = AIM_ERR_UNSUPPORTED;
                    break;
                }
            }
        }
    }
    free(S); free(CS); free(gram);
    return rc;
}

int32_t aim_wfn_set_active_2rdm(
    aim_wfn *wfn,
    int32_t n_inact,
    const int32_t *inact_mo_idx,
    int32_t n_act,
    const int32_t *act_mo_idx,
    const double *ref_mo_C,
    const double *rdm1_act,
    const double *rdm2_act_chem)
{
    if (!wfn || n_inact < 0 || n_act < 0 || (n_act > 0 && (!rdm1_act || !rdm2_act_chem))) {
        return AIM_ERR_ARG;
    }
    double p2_scale = 1.0;
    int32_t bad = aim_check_active_2rdm(wfn, n_inact, inact_mo_idx, n_act, act_mo_idx, ref_mo_C != NULL,
                                          rdm1_act, rdm2_act_chem, &p2_scale);
    if (bad != AIM_OK) return aim_setter_failed(wfn, bad);
    const double *C_mo = ref_mo_C ? ref_mo_C : wfn->no_C;
    size_t nao = (size_t)wfn->nao;
    for (int32_t k = 0; k < n_inact + n_act; ++k) {
        int32_t p = k < n_inact ? (inact_mo_idx ? inact_mo_idx[k] : k)
                                : (act_mo_idx ? act_mo_idx[k - n_inact] : k);
        if (!aim_all_finite(C_mo + (size_t)p * nao, nao) || aim_vector_above_density_l(wfn, C_mo + (size_t)p * nao)) {
            return aim_setter_failed(wfn, AIM_ERR_UNSUPPORTED);
        }
    }
    /* Also refresh wfn->dm1_ao from inactive (occ = 2) + rdm1_act so 1-RDM & 2-RDM use identical orbitals */
    size_t n_inact_rows = (size_t)n_inact, n_act_size = (size_t)n_act;
    size_t n_ref = n_inact_rows + n_act_size;
    if (n_ref > SIZE_MAX / sizeof(double) / nao ||
        (n_ref && n_ref > SIZE_MAX / sizeof(double) / n_ref))
        return aim_setter_failed(wfn, AIM_ERR_RANGE);
    size_t inact_count = n_inact_rows * nao, act_count = n_act_size * nao, act_rdm_count = n_act_size * n_act_size;
    size_t ref_count = inact_count + act_count;
    double *C_ref = ref_count ? (double *)malloc(ref_count * sizeof(double)) : NULL;
    double *C_inact = C_ref;
    double *C_act = C_ref ? C_ref + inact_count : NULL;
    double *rdm1_sym = act_rdm_count ? (double *)malloc(act_rdm_count * sizeof(double)) : NULL;
    double *rdm1_work = act_count ? (double *)malloc(act_count * sizeof(double)) : NULL;
    if ((ref_count && !C_ref) || (act_count && !rdm1_work) || (act_rdm_count && !rdm1_sym)) {
        free(C_ref); free(rdm1_sym); free(rdm1_work);
        return aim_setter_failed(wfn, AIM_ERR_NOMEM);
    }
    for (int32_t ii = 0; ii < n_inact; ++ii) {
        int32_t p = inact_mo_idx ? inact_mo_idx[ii] : ii;
        memcpy(C_inact + (size_t)ii * nao, C_mo + (size_t)p * nao, nao * sizeof(double));
    }
    for (int32_t u = 0; u < n_act; ++u) {
        int32_t p = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
        memcpy(C_act + (size_t)u * nao, C_mo + (size_t)p * nao, nao * sizeof(double));
        for (int32_t v = 0; v < n_act; ++v) {
            double duv = 0.5 * (rdm1_act[(size_t)u * n_act_size + (size_t)v] +
                                rdm1_act[(size_t)v * n_act_size + (size_t)u]);
            rdm1_sym[(size_t)u * n_act_size + (size_t)v] = (fabs(duv) < 1e-15) ? 0.0 : duv;
        }
    }
    int32_t rc = aim_check_active_reference(wfn, n_inact + n_act, C_ref);
    if (rc != AIM_OK) {
        free(C_ref); free(rdm1_sym); free(rdm1_work);
        return aim_setter_failed(wfn, rc);
    }

    double *dm1 = (double *)calloc(nao * nao, sizeof(double));
    if (!dm1) {
        free(C_ref); free(rdm1_sym); free(rdm1_work);
        return aim_setter_failed(wfn, AIM_ERR_NOMEM);
    }
    double ne_tot = 2.0 * (double)n_inact;
    if (n_inact > 0)
        rc = aim_dgemm(1, 0, wfn->nao, wfn->nao, n_inact, 2.0, C_inact, C_inact, 0.0, dm1);
    double n_act_e = 0.0;
    for (int32_t u = 0; u < n_act; ++u) n_act_e += rdm1_act[(size_t)u * n_act_size + (size_t)u];
    if (rc == AIM_OK && n_act > 0) {
        rc = aim_dgemm(0, 0, n_act, wfn->nao, n_act, 1.0, rdm1_sym, C_act, 0.0, rdm1_work);
        if (rc == AIM_OK)
            rc = aim_dgemm(1, 0, wfn->nao, wfn->nao, n_act, 1.0, C_act, rdm1_work, 1.0, dm1);
    }
    free(C_ref); free(rdm1_sym); free(rdm1_work);
    if (rc != AIM_OK) {
        free(dm1);
        return aim_setter_failed(wfn, rc);
    }

    int32_t n_ii = (n_inact * (n_inact + 1)) / 2;
    int32_t n_ia = n_inact * n_act;
    int32_t n_ap = (n_act * (n_act + 1)) / 2;
    int32_t max_modes = n_ii + n_ia + n_ap;
    int32_t max_r1_vecs = n_inact + ((n_inact > 0 && n_act > 0) ? n_act : 0);
    double *lams = max_modes > 0 ? (double *)calloc((size_t)max_modes, sizeof(double)) : NULL;
    double *mats = max_modes > 0 ? (double *)calloc((size_t)max_modes * nao * nao, sizeof(double)) : NULL;
    double *r1_vecs = max_r1_vecs > 0 ? (double *)calloc((size_t)max_r1_vecs * nao, sizeof(double)) : NULL;
    int32_t *r1_a = max_modes > 0 ? (int32_t *)malloc((size_t)max_modes * sizeof(int32_t)) : NULL;
    int32_t *r1_b = max_modes > 0 ? (int32_t *)malloc((size_t)max_modes * sizeof(int32_t)) : NULL;
    if ((max_modes > 0 && (!lams || !mats || !r1_a || !r1_b)) || (max_r1_vecs > 0 && !r1_vecs)) {
        free(dm1); free(lams); free(mats); free(r1_vecs); free(r1_a); free(r1_b);
        return aim_setter_failed(wfn, AIM_ERR_NOMEM);
    }
    for (int32_t m = 0; m < max_modes; ++m) {
        r1_a[m] = -1;
        r1_b[m] = -1;
    }
    int32_t n_r1 = n_inact;
    int32_t m_cur = 0;
    int32_t part_rc = AIM_OK; /* a missing block of modes is a failure, not a smaller cumulant */
    for (int32_t a = 0; a < n_inact; ++a) {
        int32_t pa = inact_mo_idx ? inact_mo_idx[a] : a;
        memcpy(r1_vecs + (size_t)a * nao, C_mo + (size_t)pa * nao, nao * sizeof(double));
    }

    /* 1. Closed-shell inactive-inactive exchange modes: lambda = -2.0 */
    for (int32_t a = 0; a < n_inact && part_rc == AIM_OK; ++a) {
        int32_t pa = inact_mo_idx ? inact_mo_idx[a] : a;
        const double *ca = C_mo + (size_t)pa * nao;
        for (int32_t b = a; b < n_inact && part_rc == AIM_OK; ++b) {
            int32_t pb = inact_mo_idx ? inact_mo_idx[b] : b;
            const double *cb = C_mo + (size_t)pb * nao;
            double fac = (a == b) ? 1.0 : sqrt(2.0);
            lams[m_cur] = -2.0;
            r1_a[m_cur] = a;
            r1_b[m_cur] = b;
            double *M = mats + (size_t)m_cur * nao * nao;
            part_rc = aim_dger(wfn->nao, wfn->nao, 0.5 * fac, ca, cb, M, wfn->nao);
            if (part_rc == AIM_OK) part_rc = aim_dger(wfn->nao, wfn->nao, 0.5 * fac, cb, ca, M, wfn->nao);
            if (part_rc != AIM_OK) break;
            ++m_cur;
        }
    }

    /* 2. Inactive-active exchange modes via diagonalized active 1-RDM natural orbitals: lambda = -n_k */
    if (n_inact > 0 && n_act > 0) {
        double *ev1 = (double *)calloc((size_t)n_act, sizeof(double));
        double *U1  = (double *)calloc((size_t)(n_act * n_act), sizeof(double));
        double *c_no = (double *)calloc(nao, sizeof(double));
        if (ev1 && U1 && c_no && (part_rc = aim_dsyev(n_act, rdm1_act, ev1, U1)) == AIM_OK) {
            for (int32_t k = 0; k < n_act && part_rc == AIM_OK; ++k) {
                if (ev1[k] <= 1e-12) continue;
                memset(c_no, 0, nao * sizeof(double));
                for (int32_t u = 0; u < n_act; ++u) {
                    int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
                    double u_uk = U1[u * n_act + k];
                    const double *cu = C_mo + (size_t)pu * nao;
                    part_rc = aim_daxpy(wfn->nao, u_uk, cu, c_no);
                    if (part_rc != AIM_OK) break;
                }
                if (part_rc != AIM_OK) break;
                int32_t vk = n_r1++;
                memcpy(r1_vecs + (size_t)vk * nao, c_no, nao * sizeof(double));
                for (int32_t a = 0; a < n_inact && part_rc == AIM_OK; ++a) {
                    int32_t pa = inact_mo_idx ? inact_mo_idx[a] : a;
                    const double *ca = C_mo + (size_t)pa * nao;
                    lams[m_cur] = -ev1[k];
                    r1_a[m_cur] = a;
                    r1_b[m_cur] = vk;
                    double *M = mats + (size_t)m_cur * nao * nao;
                    double s2_half = 0.5 * sqrt(2.0);
                    part_rc = aim_dger(wfn->nao, wfn->nao, s2_half, ca, c_no, M, wfn->nao);
                    if (part_rc == AIM_OK) part_rc = aim_dger(wfn->nao, wfn->nao, s2_half, c_no, ca, M, wfn->nao);
                    if (part_rc != AIM_OK) break;
                    ++m_cur;
                }
            }
        } else {
            if (part_rc == AIM_OK) part_rc = (ev1 && U1 && c_no) ? AIM_ERR_CONVERGE : AIM_ERR_NOMEM;
        }
        free(ev1); free(U1); free(c_no);
    }

    /* 3. Exact active-active 2-RDM cumulant spectral modes K^xc_{(uv),(xy)} */
    if (n_ap > 0 && part_rc == AIM_OK) {
        size_t na = (size_t)n_act;
        size_t np = (size_t)n_ap;
        double *Kxc = (double *)calloc(np * np, sizeof(double));
        double *ev2 = (double *)calloc(np, sizeof(double));
        double *U2  = (double *)calloc(np * np, sizeof(double));
        int32_t *pu_arr = (int32_t *)malloc(np * sizeof(int32_t));
        int32_t *pv_arr = (int32_t *)malloc(np * sizeof(int32_t));
        if (Kxc && ev2 && U2 && pu_arr && pv_arr) {
            int32_t idx = 0;
            for (int32_t u = 0; u < n_act; ++u) {
                for (int32_t v = u; v < n_act; ++v) {
                    pu_arr[idx] = u;
                    pv_arr[idx] = v;
                    ++idx;
                }
            }
            for (size_t I = 0; I < np; ++I) {
                size_t u = (size_t)pu_arr[I], v = (size_t)pv_arr[I];
                double wI = (u == v) ? 1.0 : sqrt(2.0);
                double d_uv = 0.5 * (rdm1_act[u * na + v] + rdm1_act[v * na + u]);
                for (size_t J = I; J < np; ++J) {
                    size_t x = (size_t)pu_arr[J], y = (size_t)pv_arr[J];
                    double wJ = (x == y) ? 1.0 : sqrt(2.0);
                    double d_xy = 0.5 * (rdm1_act[x * na + y] + rdm1_act[y * na + x]);
                    double p_sym = 0.25 * p2_scale * (
                        rdm2_act_chem[((u * na + v) * na + x) * na + y] +
                        rdm2_act_chem[((v * na + u) * na + x) * na + y] +
                        rdm2_act_chem[((u * na + v) * na + y) * na + x] +
                        rdm2_act_chem[((v * na + u) * na + y) * na + x]);
                    double val = wI * wJ * (p_sym - d_uv * d_xy);
                    Kxc[I * np + J] = val;
                    Kxc[J * np + I] = val;
                }
            }
            part_rc = aim_dsyev(n_ap, Kxc, ev2, U2);
            if (part_rc == AIM_OK) {
                for (size_t col = 0; col < np && part_rc == AIM_OK; ++col) {
                    if (fabs(ev2[col]) <= 1e-12) continue;
                    lams[m_cur] = ev2[col];
                    double *M = mats + (size_t)m_cur * nao * nao;
                    for (size_t I = 0; I < np && part_rc == AIM_OK; ++I) {
                        double u_ic = U2[I * np + col];
                        if (fabs(u_ic) <= 1e-15) continue;
                        int32_t u = pu_arr[I], v = pv_arr[I];
                        int32_t pu = act_mo_idx ? act_mo_idx[u] : (n_inact + u);
                        int32_t pv = act_mo_idx ? act_mo_idx[v] : (n_inact + v);
                        const double *cu = C_mo + (size_t)pu * nao;
                        const double *cv = C_mo + (size_t)pv * nao;
                        double pref = 0.5 * ((u == v) ? 1.0 : sqrt(2.0)) * u_ic;
                        part_rc = aim_dger(wfn->nao, wfn->nao, pref, cu, cv, M, wfn->nao);
                        if (part_rc == AIM_OK) part_rc = aim_dger(wfn->nao, wfn->nao, pref, cv, cu, M, wfn->nao);
                        if (part_rc != AIM_OK) break;
                    }
                    if (part_rc != AIM_OK) break;
                    ++m_cur;
                }
            } else {
                part_rc = (part_rc == AIM_OK) ? AIM_ERR_CONVERGE : part_rc;
            }
        } else {
            part_rc = AIM_ERR_NOMEM;
        }
        free(Kxc); free(ev2); free(U2); free(pu_arr); free(pv_arr);
    }

    if (m_cur == 0) {
        free(lams); free(mats);
        lams = NULL; mats = NULL;
    }
    if (m_cur == 0 || n_r1 == 0) {
        free(r1_vecs); free(r1_a); free(r1_b);
        r1_vecs = NULL; r1_a = NULL; r1_b = NULL; n_r1 = 0;
    }

    /* Build all derived fields before replacing the density and its modes.
     * The staged handle borrows unchanged metadata and owns only new arrays. */
    aim_wfn candidate = *wfn;
    candidate.dm1_ao = dm1;
    candidate.nelec = ne_tot + n_act_e;
    /* An exact supplied 2-RDM resolves occupation-only spin ambiguity. Keep explicit WFX unavailable declarations
     * outside this setter, before it is called. */
    candidate.no_exchange = 0;
    candidate.xc_tier = AIM_XC_EXACT_2RDM;
    candidate.xc_trunc_residual = 0.0;
    candidate.pair_unavailable = 0;
    candidate.n_xc_modes = m_cur;
    candidate.xc_lambdas = lams;
    candidate.xc_ao_mats = mats;
    candidate.xc_is_det_exchange = 0;
    candidate.xc_det_mode_a = NULL;
    candidate.xc_det_mode_b = NULL;
    candidate.n_xc_r1_vecs = n_r1;
    candidate.xc_r1_vecs = r1_vecs;
    candidate.xc_r1_mode_a = r1_a;
    candidate.xc_r1_mode_b = r1_b;
    candidate.hcenters = NULL;
    candidate.herm_coeffs = NULL;
    rc = part_rc == AIM_OK ? aim_wfn_rebuild_hermite(&candidate) : part_rc;
    if (rc != AIM_OK) {
        free(dm1); free(lams); free(mats); free(r1_vecs); free(r1_a); free(r1_b);
        return aim_setter_failed(wfn, rc);
    }

    aim_wfn_clear_det_exchange(wfn);
    free(wfn->dm1_ao); free(wfn->xc_lambdas); free(wfn->xc_ao_mats);
    free(wfn->hcenters); free(wfn->herm_coeffs);
    *wfn = candidate;
    return AIM_OK;
}

int32_t aim_wfn_nao(const aim_wfn *wfn)    { return wfn ? wfn->nao : AIM_ERR_ARG; }
int32_t aim_wfn_natoms(const aim_wfn *wfn) { return wfn ? wfn->n_atoms : AIM_ERR_ARG; }
double  aim_wfn_nelec(const aim_wfn *wfn)  { return wfn ? wfn->nelec : 0.0; }

/* Roles of the centres: no charge, ghost; charge with no function centred on it, external point charge; else nucleus.
 * A function sits on a centre when a basis term or an <EDF> primitive has exactly the coordinates of the centre (every
 * term of a shell is built from the coordinates of its centre). */
AIM_INTERNAL int32_t aim_center_roles_from_terms(
    int32_t n_atoms, const double *Z, const double *xyz,
    size_t n_terms, const aim_prim_term *terms, int32_t n_edf, const aim_edf_term *edf, uint8_t *roles_out)
{
    if (n_atoms < 1 || !Z || !xyz || !roles_out || (n_terms > 0 && !terms) || (n_edf > 0 && !edf)) return AIM_ERR_ARG;
    uint8_t *has_function = (uint8_t *)calloc((size_t)n_atoms, sizeof(uint8_t));
    if (!has_function) return AIM_ERR_NOMEM;
    int32_t last = 0;
    for (size_t k = 0; k < n_terms + (size_t)(n_edf > 0 ? n_edf : 0); ++k) {
        const double *c = k < n_terms ? terms[k].center : edf[k - n_terms].center;
        int32_t hit = -1;
        for (int32_t probe = 0; probe < n_atoms && hit < 0; ++probe) {
            const int32_t a = (last + probe) % n_atoms;
            if (c[0] == xyz[3 * (size_t)a] && c[1] == xyz[3 * (size_t)a + 1] && c[2] == xyz[3 * (size_t)a + 2]) hit = a;
        }
        if (hit >= 0) {
            has_function[hit] = 1;
            last = hit;
        }
    }
    for (int32_t a = 0; a < n_atoms; ++a) {
        roles_out[a] = Z[a] == 0.0 ? (uint8_t)AIM_CENTER_GHOST
                                   : (has_function[a] ? (uint8_t)AIM_CENTER_NUCLEUS
                                                      : (uint8_t)AIM_CENTER_EXTERNAL_CHARGE);
    }
    free(has_function);
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_wfn_assign_center_roles(aim_wfn *wfn)
{
    if (!wfn || wfn->n_atoms < 1 || !wfn->atomic_Z || !wfn->atom_xyz) return AIM_ERR_ARG;
    uint8_t *roles = (uint8_t *)malloc((size_t)wfn->n_atoms * sizeof(uint8_t));
    if (!roles) return AIM_ERR_NOMEM;
    size_t n_terms = (wfn->ao_term_off && wfn->nao > 0 && wfn->terms) ? (size_t)wfn->ao_term_off[wfn->nao] : 0u;
    int32_t rc = aim_center_roles_from_terms(wfn->n_atoms, wfn->atomic_Z, wfn->atom_xyz, n_terms, wfn->terms,
                                             wfn->n_edf, wfn->edf_terms, roles);
    if (rc != AIM_OK) {
        free(roles);
        return rc;
    }
    free(wfn->center_role);
    wfn->center_role = roles;
    return AIM_OK;
}

AIM_INTERNAL int32_t aim_center_repulsion(
    int32_t n_atoms, const double *Z, const double *xyz, const uint8_t *role,
    double *e_kept, double *e_external_self, int32_t *n_external)
{
    if (n_atoms < 0 || (n_atoms > 0 && (!Z || !xyz)) || !e_kept || !e_external_self) return AIM_ERR_ARG;
    double kept = 0.0, external = 0.0;
    int32_t n_ext = 0;
    int32_t rc = AIM_OK;
    for (int32_t a = 0; a < n_atoms; ++a) {
        if (role && role[a] == AIM_CENTER_EXTERNAL_CHARGE) ++n_ext;
        for (int32_t b = a + 1; b < n_atoms; ++b) {
            const double zz = Z[a] * Z[b];
            if (zz == 0.0) continue;
            const double dx = xyz[3 * (size_t)a + 0] - xyz[3 * (size_t)b + 0];
            const double dy = xyz[3 * (size_t)a + 1] - xyz[3 * (size_t)b + 1];
            const double dz = xyz[3 * (size_t)a + 2] - xyz[3 * (size_t)b + 2];
            const double r = sqrt(dx * dx + dy * dy + dz * dz);
            if (r == 0.0) {
                rc = AIM_ERR_RANGE;
                continue;
            }
            if (role && role[a] == AIM_CENTER_EXTERNAL_CHARGE && role[b] == AIM_CENTER_EXTERNAL_CHARGE) external += zz / r;
            else kept += zz / r;
        }
    }
    *e_kept = kept;
    *e_external_self = external;
    if (n_external) *n_external = n_ext;
    return rc;
}

int32_t aim_wfn_center_role(const aim_wfn *wfn, int32_t atom)
{
    if (!wfn || atom < 0 || atom >= wfn->n_atoms) return AIM_ERR_ARG;
    if (wfn->center_role) return (int32_t)wfn->center_role[atom];
    return wfn->atomic_Z[atom] == 0.0 ? AIM_CENTER_GHOST : AIM_CENTER_NUCLEUS;
}

int32_t aim_wfn_external_charge_self_energy(const aim_wfn *wfn, double *energy_out, int32_t *n_external_out)
{
    if (!wfn || !energy_out) return AIM_ERR_ARG;
    double kept = 0.0;
    return aim_center_repulsion(wfn->n_atoms, wfn->atomic_Z, wfn->atom_xyz, wfn->center_role, &kept, energy_out,
                                n_external_out);
}

void aim_wfn_destroy(aim_wfn *wfn)
{
    if (!wfn) return;
    aim_rdm_archive_destroy(wfn->rdm_archive);
    free(wfn->atomic_Z);
    free(wfn->nuclear_zeta);
    free(wfn->center_role);
    free(wfn->atom_xyz);
    free(wfn->ao_term_off);
    free(wfn->terms);
    aim_wfn_clear_basis_shells(wfn);
    free(wfn->jet_group_rep);
    free(wfn->jet_term_group);
    free(wfn->no_occ);
    free(wfn->no_C);
    free(wfn->dm1_ao);
    aim_mag_response_destroy(wfn->mag_response);
    free(wfn->edf_terms);
    free(wfn->xc_lambdas);
    free(wfn->xc_ao_mats);
    aim_wfn_clear_det_exchange(wfn);
    free(wfn->no_spin);
    free(wfn->hcenters);
    free(wfn->herm_coeffs);
    free(wfn->mo_C_im);
    free(wfn->nuclear_vel);
    free(wfn->em_pulse_modes);
    aim_freq_rdm_blocks_free(wfn->freq1_blocks, wfn->n_freq1);
    aim_freq_rdm_blocks_free(wfn->freq2_blocks, wfn->n_freq2);
    free(wfn->dm_spin_ao);
    aim_gasscf_state_destroy(wfn->gasscf_state);
    free(wfn);
}

int32_t aim_wfn_set_spin_1rdm(
    aim_wfn *wfn,
    int32_t two_spin_S,
    double s2_expectation,
    const double *dm_spin_ao)
{
    if (!wfn || two_spin_S < 0 || !isfinite(s2_expectation) || !dm_spin_ao ||
        wfn->nao <= 0 || !wfn->ao_term_off || !wfn->terms) {
        return AIM_ERR_ARG;
    }
    int32_t nao = wfn->nao;
    if ((uint64_t)nao > SIZE_MAX / (size_t)nao / sizeof(double)) return AIM_ERR_RANGE;
    size_t nn = (size_t)nao * (size_t)nao;
    if (!aim_all_finite(dm_spin_ao, nn)) return AIM_ERR_ARG;

    double max_abs = 0.0;
    for (size_t i = 0; i < nn; ++i) {
        double v = fabs(dm_spin_ao[i]);
        if (v > max_abs) max_abs = v;
    }
    for (int32_t i = 0; i < nao; ++i) {
        for (int32_t j = i + 1; j < nao; ++j) {
            double dij = dm_spin_ao[(size_t)i * (size_t)nao + (size_t)j];
            double dji = dm_spin_ao[(size_t)j * (size_t)nao + (size_t)i];
            if (fabs(dij - dji) > 1e-8 * fmax(1.0, max_abs)) return AIM_ERR_ARG;
        }
    }

    double *S = (double *)calloc(nn, sizeof(double));
    double *copy = (double *)calloc(nn, sizeof(double));
    if (!S || !copy) { free(S); free(copy); return AIM_ERR_NOMEM; }
    int32_t rc = aim_md_int1e(wfn, S, NULL, NULL);
    if (rc == AIM_OK) {
        double tr = 0.0;
        for (size_t i = 0; i < nn; ++i) tr += S[i] * dm_spin_ao[i];
        if (!isfinite(tr) || fabs(tr - (double)two_spin_S) > 1e-4 * fmax(1.0, (double)two_spin_S)) {
            rc = AIM_ERR_ARG;
        }
    }
    free(S);
    if (rc != AIM_OK) { free(copy); return rc; }

    for (int32_t i = 0; i < nao; ++i) {
        copy[(size_t)i * (size_t)nao + (size_t)i] = dm_spin_ao[(size_t)i * (size_t)nao + (size_t)i];
        for (int32_t j = i + 1; j < nao; ++j) {
            double v = 0.5 * (dm_spin_ao[(size_t)i * (size_t)nao + (size_t)j] +
                              dm_spin_ao[(size_t)j * (size_t)nao + (size_t)i]);
            copy[(size_t)i * (size_t)nao + (size_t)j] = v;
            copy[(size_t)j * (size_t)nao + (size_t)i] = v;
        }
    }
    free(wfn->dm_spin_ao);
    wfn->dm_spin_ao = copy;
    wfn->has_spin_1rdm = 1;
    wfn->spin_two_S = two_spin_S;
    wfn->spin_s2 = s2_expectation;
    return AIM_OK;
}

int32_t aim_wfn_get_spin_1rdm(
    const aim_wfn *wfn,
    int32_t *two_spin_S_out,
    double *s2_expectation_out,
    int32_t capacity,
    double *dm_spin_ao_out)
{
    if (!wfn || capacity < 0 || (capacity > 0 && !dm_spin_ao_out)) return AIM_ERR_ARG;
    if (!wfn->has_spin_1rdm || !wfn->dm_spin_ao) return AIM_ERR_UNSUPPORTED;
    int32_t nao = wfn->nao;
    if (nao <= 0 || (uint64_t)nao * (uint64_t)nao > (uint64_t)INT32_MAX) return AIM_ERR_RANGE;
    int32_t need = nao * nao;
    if (two_spin_S_out) *two_spin_S_out = wfn->spin_two_S;
    if (s2_expectation_out) *s2_expectation_out = wfn->spin_s2;
    if (dm_spin_ao_out) {
        if (capacity < need) return AIM_ERR_RANGE;
        memcpy(dm_spin_ao_out, wfn->dm_spin_ao, (size_t)need * sizeof(double));
    }
    return AIM_OK;
}

int32_t aim_wfn_rdm_archive_copy(const aim_wfn *wfn, aim_rdm_archive **out)
{
    if (out == NULL) return AIM_ERR_ARG;
    *out = NULL;
    if (wfn == NULL) return AIM_ERR_ARG;
    if (wfn->rdm_archive == NULL) return AIM_ERR_UNSUPPORTED;
    return aim_rdm_archive_clone(wfn->rdm_archive, out);
}

