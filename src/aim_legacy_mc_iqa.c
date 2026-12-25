/*
 * aim_legacy_mc_iqa.c — Shahbazian's MC-IQA as a walled-off literature comparator
 *
 * S. Shahbazian, arXiv:2611.23159 (2026, preprint, on the multicomponent theory of atoms in molecules), Section 3.3, Eqs. 13-18: the real-space
 * dissection of the one- and two-particle terms of the nonrelativistic multicomponent Coulomb Hamiltonian over the zero-flux basins
 * of Gamma_MC = sum_s (m_e / m_s) rho_s. See include/aim/legacy.h for the definitions and for what the comparator refuses.
 *
 * The one-body integrals (populations, both forms of the kinetic energy, the external potential of the classical charges) are
 * accumulated on the Biegler-Koenig quadrature of the basins as the flow produces it, without storing it. The six-dimensional
 * Coulomb integrals are summed on a second, coarser quadrature of the same basins that is kept (src/aim_mc_iqa_engine.c); the
 * attractors of the two runs are compared, and a difference is a refusal. Every sum is raw: the closure residuals against the
 * independent total energy are reported and never rescaled away.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim_h5_internal.h"

#ifdef AIM_ENABLE_LEGACY_LITERATURE

#include <stdarg.h>

#define AIM_MCIQA_MAXC AIM_LEGACY_MC_IQA_MAX_COMPONENTS
#define AIM_MCIQA_MAXB AIM_LEGACY_MC_IQA_MAX_BASINS
#define AIM_MCIQA_MAXS AIM_LEGACY_MC_IQA_MAX_SECTORS

/* ------------------------------------------------------------------------------------------------------------------ *
 * Components
 * ------------------------------------------------------------------------------------------------------------------ */

typedef struct aim_mciqa_comp {
    int32_t              is_electron;
    const aim_wfn       *ew;      /* electrons */
    aim_mc_species_view  sv;      /* quantum species */
    int32_t              n_orb;
    const double        *occ;     /* [n_orb] */
    double               mass, charge, n_part;
    int32_t              stat;
    char                 symbol[32];
    int32_t              species_index; /* among the quantum species; -1 for the electrons */
    const double        *no_c;    /* [n_orb * n_ao] natural-orbital coefficients on the basis functions of the component */
    double              *own_c, *own_occ; /* natural orbitals this file made of a species that has a primitive 1-RDM only */
    double              *phi;     /* [n_cloud * n_orb] orbital values on the pair cloud */
} aim_mciqa_comp;

static void aim_mciqa_comps_free(aim_mciqa_comp *comps, int32_t nc)
{
    for (int32_t i = 0; i < nc; ++i) {
        free(comps[i].own_c);
        free(comps[i].own_occ);
        free(comps[i].phi);
        comps[i].own_c = comps[i].own_occ = comps[i].phi = NULL;
    }
}

static void aim_mciqa_refuse(aim_legacy_mc_iqa_result *r, int32_t status, const char *code, const char *fmt, ...)
{
    r->status = status;
    snprintf(r->refusal_code, sizeof(r->refusal_code), "%s", code);
    if (fmt) {
        va_list ap;
        va_start(ap, fmt);
        vsnprintf(r->refusal_reason, sizeof(r->refusal_reason), fmt, ap);
        va_end(ap);
    } else {
        r->refusal_reason[0] = '\0';
    }
}

static int aim_mciqa_is_integer(double n)
{
    return isfinite(n) && n >= 0.0 && fabs(n - floor(n + 0.5)) <= 1e-9;
}

static size_t aim_mciqa_orbital_scratch(const aim_mciqa_comp *c)
{
    if (c->is_electron) return (size_t)c->ew->nao;
    return (size_t)c->sv.n_prims;
}

/* The natural orbitals of one component at a point. scratch has aim_mciqa_orbital_scratch doubles. */
static void aim_mciqa_eval_orbitals(const aim_mciqa_comp *c, const double x[3], double *scratch, double *phi)
{
    if (c->is_electron) {
        const aim_wfn *ew = c->ew;
        const size_t nao = (size_t)ew->nao;
        if (aim_eval_ao_jet_raw(ew, x, 0, scratch) != AIM_OK) {
            for (int32_t i = 0; i < c->n_orb; ++i) phi[i] = 0.0;
            return;
        }
        for (int32_t i = 0; i < c->n_orb; ++i) {
            const double *C = c->no_c + (size_t)i * nao;
            double v = 0.0;
            for (size_t mu = 0; mu < nao; ++mu) v += C[mu] * scratch[mu];
            phi[i] = v;
        }
        return;
    }
    const size_t np = (size_t)c->sv.n_prims;
    for (size_t mu = 0; mu < np; ++mu) {
        const double *ctr = c->sv.center_xyz + 3u * mu;
        const int32_t *l = c->sv.prim_lxyz + 3u * mu;
        const double dx = x[0] - ctr[0], dy = x[1] - ctr[1], dz = x[2] - ctr[2];
        double v = exp(-c->sv.prim_exp[mu] * (dx * dx + dy * dy + dz * dz));
        for (int32_t k = 0; k < l[0]; ++k) v *= dx;
        for (int32_t k = 0; k < l[1]; ++k) v *= dy;
        for (int32_t k = 0; k < l[2]; ++k) v *= dz;
        scratch[mu] = v;
    }
    for (int32_t i = 0; i < c->n_orb; ++i) {
        const double *C = c->no_c + (size_t)i * np;
        double v = 0.0;
        for (size_t mu = 0; mu < np; ++mu) v += C[mu] * scratch[mu];
        phi[i] = v;
    }
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * The one-body pass: the flow's quadrature, streamed
 * ------------------------------------------------------------------------------------------------------------------ */

typedef struct aim_mciqa_onebody {
    const aim_mc_state *mc;
    int32_t  nc, nb_cap, n_threads, n_cl;
    const double *cl_xyz, *cl_z;
    size_t   per_basin;   /* doubles per basin: nc * (3 + n_cl) */
    double  *acc;         /* [n_threads][nb_cap][nc][3 + n_cl]: N, G, K, and the 1/|r - R_C| moments */
    int32_t *err;
} aim_mciqa_onebody;

static int32_t aim_mciqa_onebody_sink(int32_t basin_idx, int32_t atom_idx, int32_t tid, aim_int n_pts, const double *xyz,
                                      const double *w, void *user)
{
    (void)atom_idx;
    aim_mciqa_onebody *ob = (aim_mciqa_onebody *)user;
    if (!ob || basin_idx < 0 || basin_idx >= ob->nb_cap || tid < 0 || tid >= ob->n_threads) return AIM_ERR_ARG;
    double *row = ob->acc + ((size_t)tid * (size_t)ob->nb_cap + (size_t)basin_idx) * ob->per_basin;
    const size_t stride = (size_t)(3 + ob->n_cl);
    double rho[AIM_MCIQA_MAXC], G[AIM_MCIQA_MAXC], K[AIM_MCIQA_MAXC];
    for (aim_int i = 0; i < n_pts; ++i) {
        const double *x = xyz + 3 * (size_t)i;
        const double wi = w[i];
        if (!isfinite(wi) || wi == 0.0) continue;
        double g = 0.0;
        int32_t rc = aim_mc_state_eval_point(ob->mc, x, &g, NULL, NULL, rho, G, K);
        if (rc != AIM_OK) {
            ob->err[tid] = rc;
            return rc;
        }
        for (int32_t c = 0; c < ob->nc; ++c) {
            double *a = row + (size_t)c * stride;
            a[0] += wi * rho[c];
            a[1] += wi * G[c];
            a[2] += wi * K[c];
            for (int32_t k = 0; k < ob->n_cl; ++k) {
                const double dx = x[0] - ob->cl_xyz[3 * (size_t)k], dy = x[1] - ob->cl_xyz[3 * (size_t)k + 1],
                             dz = x[2] - ob->cl_xyz[3 * (size_t)k + 2];
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 > 1e-40) a[3 + k] += wi * rho[c] / sqrt(r2);
            }
        }
    }
    return AIM_OK;
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * The stored cloud of the pair sums
 * ------------------------------------------------------------------------------------------------------------------ */

typedef struct aim_mciqa_bucket {
    double  *xyz, *w;
    int32_t *basin;
    size_t   len, cap;
} aim_mciqa_bucket;

typedef struct aim_mciqa_store {
    int32_t           n_threads;
    int32_t           nb_cap;
    int64_t           cap_points; /* stop collecting beyond this */
    int64_t           total;
    aim_mciqa_bucket *b;
    int32_t           overflow;
} aim_mciqa_store;

static int32_t aim_mciqa_store_sink(int32_t basin_idx, int32_t atom_idx, int32_t tid, aim_int n_pts, const double *xyz,
                                    const double *w, void *user)
{
    (void)atom_idx;
    aim_mciqa_store *st = (aim_mciqa_store *)user;
    if (!st || basin_idx < 0 || basin_idx >= st->nb_cap || tid < 0 || tid >= st->n_threads || n_pts < 0) return AIM_ERR_ARG;
    if (n_pts == 0) return AIM_OK;
    aim_mciqa_bucket *bk = &st->b[tid];
    const size_t add = (size_t)n_pts;
    if (bk->len + add > bk->cap) {
        size_t ncap = bk->cap ? bk->cap : 4096u;
        while (ncap < bk->len + add) ncap *= 2u;
        double *nx = (double *)realloc(bk->xyz, ncap * 3u * sizeof(double));
        if (!nx) return AIM_ERR_NOMEM;
        bk->xyz = nx;
        double *nw = (double *)realloc(bk->w, ncap * sizeof(double));
        if (!nw) return AIM_ERR_NOMEM;
        bk->w = nw;
        int32_t *nb = (int32_t *)realloc(bk->basin, ncap * sizeof(int32_t));
        if (!nb) return AIM_ERR_NOMEM;
        bk->basin = nb;
        bk->cap = ncap;
    }
    memcpy(bk->xyz + bk->len * 3u, xyz, add * 3u * sizeof(double));
    memcpy(bk->w + bk->len, w, add * sizeof(double));
    for (size_t i = 0; i < add; ++i) bk->basin[bk->len + i] = basin_idx;
    bk->len += add;
    return AIM_OK;
}

static void aim_mciqa_store_free(aim_mciqa_store *st)
{
    if (!st || !st->b) return;
    for (int32_t t = 0; t < st->n_threads; ++t) {
        free(st->b[t].xyz);
        free(st->b[t].w);
        free(st->b[t].basin);
    }
    free(st->b);
    st->b = NULL;
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * Orbitals on the cloud
 * ------------------------------------------------------------------------------------------------------------------ */

typedef struct aim_mciqa_phi_job {
    aim_mciqa_comp *comps;
    int32_t         nc;
    const double   *xyz;
    int32_t        *err;
    int32_t         n_threads;
    size_t          max_scratch;
} aim_mciqa_phi_job;

static void aim_mciqa_phi_worker(aim_int begin, aim_int end, int32_t tid, void *arg)
{
    aim_mciqa_phi_job *jb = (aim_mciqa_phi_job *)arg;
    double *scratch = (double *)malloc((jb->max_scratch + 1u) * sizeof(double));
    if (!scratch) {
        jb->err[(tid >= 0 && tid < jb->n_threads) ? tid : 0] = AIM_ERR_NOMEM;
        return;
    }
    for (aim_int i = begin; i < end; ++i) {
        for (int32_t c = 0; c < jb->nc; ++c) {
            aim_mciqa_comp *cm = &jb->comps[c];
            aim_mciqa_eval_orbitals(cm, jb->xyz + 3 * (size_t)i, scratch, cm->phi + (size_t)i * (size_t)cm->n_orb);
        }
    }
    free(scratch);
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * Sectors and modes
 * ------------------------------------------------------------------------------------------------------------------ */

typedef struct aim_mciqa_sector {
    int32_t   k, l, source;
    char      label[96];
    int32_t   n_cl;   /* modes of the classical part (1) */
    int32_t   n_mode; /* modes of the full pair density, 0 when it is the Hartree product or zero by count */
    double   *u_cl, *v_cl;     /* [n_k^2], [n_l^2] */
    double   *u, *v;           /* [n_mode * n_k^2], [n_mode * n_l^2] */
    double    coeff;           /* q_k q_l, or q_k^2 / 2 */
    int32_t   xc_kind;         /* 0 none (Hartree product), 1 full pair density minus the product, 2 the xc modes themselves (determinant),
                                  3 minus the classical part (one particle: rho_xc = -rho rho) */
} aim_mciqa_sector;

static void aim_mciqa_sector_free(aim_mciqa_sector *s)
{
    free(s->u_cl); free(s->v_cl); free(s->u); free(s->v);
    memset(s, 0, sizeof(*s));
}

/* Factor a pair matrix M[(i j), (a b)] = sum_m u_m[(i j)] v_m[(a b)] with orthonormal v_m (or u_m) from the eigenvectors of the
 * smaller Gram matrix. Returns the number of modes; u and v are allocated [n_mode * dk], [n_mode * dl]. */
static int32_t aim_mciqa_factor_pair(const double *M, size_t dk, size_t dl, double **u_out, double **v_out)
{
    const int by_l = dl <= dk;
    const size_t g = by_l ? dl : dk;
    if (g > 4096u) return -1;
    double *K = (double *)calloc(g * g, sizeof(double));
    double *ev = (double *)calloc(g, sizeof(double));
    double *V = (double *)calloc(g * g, sizeof(double));
    if (!K || !ev || !V) {
        free(K); free(ev); free(V);
        return -1;
    }
    if (by_l) {
        for (size_t a = 0; a < dl; ++a)
            for (size_t b = a; b < dl; ++b) {
                double s = 0.0;
                for (size_t r = 0; r < dk; ++r) s += M[r * dl + a] * M[r * dl + b];
                K[a * dl + b] = K[b * dl + a] = s;
            }
    } else {
        for (size_t a = 0; a < dk; ++a)
            for (size_t b = a; b < dk; ++b) {
                double s = 0.0;
                for (size_t c = 0; c < dl; ++c) s += M[a * dl + c] * M[b * dl + c];
                K[a * dk + b] = K[b * dk + a] = s;
            }
    }
    if (aim_dsyev((int32_t)g, K, ev, V) != AIM_OK) {
        free(K); free(ev); free(V);
        return -1;
    }
    const double emax = ev[g - 1];
    int32_t nm = 0;
    for (size_t m = 0; m < g; ++m)
        if (ev[m] > 1e-24 * (emax > 0.0 ? emax : 1.0) && ev[m] > 0.0) ++nm;
    double *u = (double *)calloc((size_t)(nm > 0 ? nm : 1) * dk, sizeof(double));
    double *v = (double *)calloc((size_t)(nm > 0 ? nm : 1) * dl, sizeof(double));
    if (!u || !v) {
        free(K); free(ev); free(V); free(u); free(v);
        return -1;
    }
    int32_t mm = 0;
    for (size_t m = g; m-- > 0;) {
        if (!(ev[m] > 1e-24 * (emax > 0.0 ? emax : 1.0) && ev[m] > 0.0)) continue;
        if (by_l) {
            for (size_t a = 0; a < dl; ++a) v[(size_t)mm * dl + a] = V[a * g + m];
            for (size_t r = 0; r < dk; ++r) {
                double s = 0.0;
                for (size_t a = 0; a < dl; ++a) s += M[r * dl + a] * V[a * g + m];
                u[(size_t)mm * dk + r] = s;
            }
        } else {
            for (size_t a = 0; a < dk; ++a) u[(size_t)mm * dk + a] = V[a * g + m];
            for (size_t c = 0; c < dl; ++c) {
                double s = 0.0;
                for (size_t a = 0; a < dk; ++a) s += M[a * dl + c] * V[a * g + m];
                v[(size_t)mm * dl + c] = s;
            }
        }
        ++mm;
    }
    free(K); free(ev); free(V);
    *u_out = u;
    *v_out = v;
    return nm;
}

/* Factor vector of one mode on the cloud: out[i] = w_i * sum_{ab} f[(a b)] phi_a(x_i) phi_b(x_i). */
static void aim_mciqa_factor_on_cloud(const aim_mciqa_comp *c, aim_int n, const double *w, const double *f, double scale, double *out)
{
    const int32_t no = c->n_orb;
    for (aim_int i = 0; i < n; ++i) {
        const double *ph = c->phi + (size_t)i * (size_t)no;
        double s = 0.0;
        for (int32_t a = 0; a < no; ++a) {
            double t = 0.0;
            for (int32_t b = 0; b < no; ++b) t += f[(size_t)a * (size_t)no + (size_t)b] * ph[b];
            s += t * ph[a];
        }
        out[i] = scale * w[i] * s;
    }
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * Reference energies of the state by integrals that need no quadrature of the basins
 * ------------------------------------------------------------------------------------------------------------------ */

/* The number of AO functions and terms of a component's basis, and a view of them as the AO block of a composite basis. */
static int32_t aim_mciqa_basis_terms(const aim_mciqa_comp *c, int32_t *n_ao, int32_t *n_terms)
{
    if (c->is_electron) {
        const aim_wfn *ew = c->ew;
        if (ew->nao <= 0 || !ew->ao_term_off || !ew->terms) return AIM_ERR_UNSUPPORTED;
        *n_ao = ew->nao;
        *n_terms = ew->ao_term_off[ew->nao];
    } else {
        *n_ao = c->sv.n_prims;
        *n_terms = c->sv.n_prims;
    }
    return *n_ao > 0 && *n_terms > 0 ? AIM_OK : AIM_ERR_UNSUPPORTED;
}

/* A fake wavefunction that holds the AO functions of the listed components, in order, so that the integral engine can run on
 * them. The arrays belong to the caller of aim_mciqa_composite_free. orb_off[i] is the first AO of component list[i]. */
typedef struct aim_mciqa_composite {
    aim_wfn       basis;
    int32_t      *offsets;
    aim_prim_term *terms;
    double       *Z;
    double       *xyz;
    int32_t       orb_off[AIM_MCIQA_MAXC];
    int32_t       n_ao;
} aim_mciqa_composite;

static void aim_mciqa_composite_free(aim_mciqa_composite *cp)
{
    free(cp->offsets);
    free(cp->terms);
    free(cp->Z);
    free(cp->xyz);
    memset(cp, 0, sizeof(*cp));
}

static int32_t aim_mciqa_composite_build(aim_mciqa_composite *cp, const aim_mciqa_comp *const *list, int32_t n_list,
                                         int32_t n_nuc, const double *nuc_z, const double *nuc_xyz)
{
    memset(cp, 0, sizeof(*cp));
    size_t n_ao = 0, n_terms = 0;
    for (int32_t i = 0; i < n_list; ++i) {
        int32_t a = 0, t = 0;
        int32_t rc = aim_mciqa_basis_terms(list[i], &a, &t);
        if (rc != AIM_OK) return rc;
        cp->orb_off[i] = (int32_t)n_ao;
        n_ao += (size_t)a;
        n_terms += (size_t)t;
    }
    if (n_ao > (size_t)AIM_MAX_SQUARE || n_terms > (size_t)INT32_MAX) return AIM_ERR_RANGE;
    cp->offsets = (int32_t *)malloc((n_ao + 1u) * sizeof(int32_t));
    cp->terms = (aim_prim_term *)malloc(n_terms * sizeof(aim_prim_term));
    cp->Z = (double *)calloc((size_t)(n_nuc > 0 ? n_nuc : 1), sizeof(double));
    cp->xyz = (double *)calloc(3u * (size_t)(n_nuc > 0 ? n_nuc : 1), sizeof(double));
    if (!cp->offsets || !cp->terms || !cp->Z || !cp->xyz) {
        aim_mciqa_composite_free(cp);
        return AIM_ERR_NOMEM;
    }
    size_t ao = 0, tm = 0;
    for (int32_t i = 0; i < n_list; ++i) {
        const aim_mciqa_comp *c = list[i];
        if (c->is_electron) {
            const aim_wfn *ew = c->ew;
            for (int32_t mu = 0; mu < ew->nao; ++mu) {
                cp->offsets[ao++] = (int32_t)tm;
                for (int32_t t = ew->ao_term_off[mu]; t < ew->ao_term_off[mu + 1]; ++t) cp->terms[tm++] = ew->terms[t];
            }
        } else {
            for (int32_t mu = 0; mu < c->sv.n_prims; ++mu) {
                cp->offsets[ao++] = (int32_t)tm;
                aim_prim_term *t = &cp->terms[tm++];
                memset(t, 0, sizeof(*t));
                t->center[0] = c->sv.center_xyz[3 * (size_t)mu];
                t->center[1] = c->sv.center_xyz[3 * (size_t)mu + 1];
                t->center[2] = c->sv.center_xyz[3 * (size_t)mu + 2];
                t->alpha = c->sv.prim_exp[mu];
                t->weight = 1.0;
                t->exp_xyz[0] = c->sv.prim_lxyz[3 * (size_t)mu];
                t->exp_xyz[1] = c->sv.prim_lxyz[3 * (size_t)mu + 1];
                t->exp_xyz[2] = c->sv.prim_lxyz[3 * (size_t)mu + 2];
            }
        }
    }
    cp->offsets[ao] = (int32_t)tm;
    for (int32_t k = 0; k < n_nuc; ++k) {
        cp->Z[k] = nuc_z[k];
        for (int d = 0; d < 3; ++d) cp->xyz[3 * (size_t)k + d] = nuc_xyz[3 * (size_t)k + d];
    }
    cp->n_ao = (int32_t)n_ao;
    memset(&cp->basis, 0, sizeof(cp->basis));
    cp->basis.n_atoms = n_nuc > 0 ? n_nuc : 1; /* one ghost centre at the origin when there is no charge: the engine wants a centre */
    cp->basis.atomic_Z = cp->Z;
    cp->basis.atom_xyz = cp->xyz;
    cp->basis.nao = (int32_t)n_ao;
    cp->basis.ao_term_off = cp->offsets;
    cp->basis.terms = cp->terms;
    return AIM_OK;
}

/* The natural-orbital coefficients of a component on its own AOs: C[i * n_ao + mu]. */
static const double *aim_mciqa_no_coefficients(const aim_mciqa_comp *c)
{
    return c->no_c;
}

/* The natural orbitals of a species that the state gives as a 1-RDM on its primitives only, D = sum_i n_i c_i c_i^T with c_i = S^(-1/2) u_i
 * and S^(1/2) D S^(1/2) u_i = n_i u_i (the primitives are not orthogonal; S is their overlap). */
static int32_t aim_mciqa_species_natural_orbitals(aim_mciqa_comp *c)
{
    const size_t np = (size_t)c->sv.n_prims;
    if (np == 0 || np > 512u || !c->sv.gamma_prim) return AIM_ERR_UNSUPPORTED;
    aim_mciqa_composite cp;
    const aim_mciqa_comp *list[1] = {c};
    int32_t rc = aim_mciqa_composite_build(&cp, list, 1, 0, NULL, NULL);
    if (rc != AIM_OK) return rc;
    double *S = (double *)calloc(np * np, sizeof(double));
    double *sv = (double *)calloc(np, sizeof(double));
    double *V = (double *)calloc(np * np, sizeof(double));
    double *Sh = (double *)calloc(np * np, sizeof(double));
    double *Si = (double *)calloc(np * np, sizeof(double));
    double *A = (double *)calloc(np * np, sizeof(double));
    double *T = (double *)calloc(np * np, sizeof(double));
    double *ev = (double *)calloc(np, sizeof(double));
    double *U = (double *)calloc(np * np, sizeof(double));
    if (!S || !sv || !V || !Sh || !Si || !A || !T || !ev || !U) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_md_int1e(&cp.basis, S, NULL, NULL);
    if (rc == AIM_OK) {
        for (size_t i = 0; i < np; ++i)
            for (size_t j = 0; j < np; ++j) T[i * np + j] = 0.5 * (S[i * np + j] + S[j * np + i]);
        rc = aim_dsyev((int32_t)np, T, sv, V);
    }
    if (rc == AIM_OK) {
        if (!(sv[0] > 1e-12 * sv[np - 1])) rc = AIM_ERR_UNSUPPORTED;
        for (size_t i = 0; rc == AIM_OK && i < np; ++i)
            for (size_t j = 0; j < np; ++j) {
                double h = 0.0, ih = 0.0;
                for (size_t m = 0; m < np; ++m) {
                    h += V[i * np + m] * sqrt(sv[m]) * V[j * np + m];
                    ih += V[i * np + m] / sqrt(sv[m]) * V[j * np + m];
                }
                Sh[i * np + j] = h;
                Si[i * np + j] = ih;
            }
    }
    if (rc == AIM_OK) {
        /* A = S^(1/2) D S^(1/2) */
        for (size_t i = 0; i < np; ++i)
            for (size_t j = 0; j < np; ++j) {
                double s2 = 0.0;
                for (size_t m = 0; m < np; ++m) s2 += c->sv.gamma_prim[i * np + m] * Sh[m * np + j];
                T[i * np + j] = s2;
            }
        for (size_t i = 0; i < np; ++i)
            for (size_t j = 0; j < np; ++j) {
                double s2 = 0.0;
                for (size_t m = 0; m < np; ++m) s2 += Sh[i * np + m] * T[m * np + j];
                A[i * np + j] = 0.5 * s2;
            }
        for (size_t i = 0; i < np; ++i)
            for (size_t j = 0; j < i; ++j) {
                const double a = A[i * np + j] + A[j * np + i];
                A[i * np + j] = a;
                A[j * np + i] = a;
            }
        for (size_t i = 0; i < np; ++i) A[i * np + i] *= 2.0;
        rc = aim_dsyev((int32_t)np, A, ev, U);
    }
    if (rc == AIM_OK) {
        const double emax = ev[np - 1];
        size_t nn = 0;
        for (size_t m = 0; m < np; ++m)
            if (ev[m] > 1e-14 * (emax > 0.0 ? emax : 1.0) && ev[m] > 0.0) ++nn;
        c->own_c = (double *)calloc((nn > 0 ? nn : 1) * np, sizeof(double));
        c->own_occ = (double *)calloc(nn > 0 ? nn : 1, sizeof(double));
        if (!c->own_c || !c->own_occ || nn == 0) rc = AIM_ERR_UNSUPPORTED;
        size_t k = 0;
        for (size_t m = np; rc == AIM_OK && m-- > 0;) {
            if (!(ev[m] > 1e-14 * (emax > 0.0 ? emax : 1.0) && ev[m] > 0.0)) continue;
            c->own_occ[k] = ev[m];
            for (size_t i = 0; i < np; ++i) {
                double v = 0.0;
                for (size_t j = 0; j < np; ++j) v += Si[i * np + j] * U[j * np + m];
                c->own_c[k * np + i] = v;
            }
            ++k;
        }
        if (rc == AIM_OK) {
            c->n_orb = (int32_t)nn;
            c->occ = c->own_occ;
            c->no_c = c->own_c;
        }
    }
    free(S); free(sv); free(V); free(Sh); free(Si); free(A); free(T); free(ev); free(U);
    aim_mciqa_composite_free(&cp);
    return rc;
}

/* Analytic molecular kinetic energy of one component: sum_i n_i <phi_i| -nabla^2/2 |phi_i> / m. */
static double aim_mciqa_reference_kinetic(aim_ctx *ctx, const aim_mciqa_comp *c)
{
    (void)ctx;
    aim_mciqa_composite cp;
    const aim_mciqa_comp *list[1] = {c};
    if (aim_mciqa_composite_build(&cp, list, 1, 0, NULL, NULL) != AIM_OK) return NAN;
    const size_t n = (size_t)cp.n_ao;
    double *S = (double *)calloc(n * n, sizeof(double));
    double *T = (double *)calloc(n * n, sizeof(double));
    double result = NAN;
    if (S && T && aim_md_int1e(&cp.basis, S, T, NULL) == AIM_OK) {
        const double *C = aim_mciqa_no_coefficients(c);
        double sum = 0.0;
        for (int32_t i = 0; i < c->n_orb; ++i) {
            double t = 0.0;
            for (size_t mu = 0; mu < n; ++mu)
                for (size_t nu = 0; nu < n; ++nu) t += C[(size_t)i * n + mu] * T[mu * n + nu] * C[(size_t)i * n + nu];
            sum += c->occ[i] * t;
        }
        result = sum / c->mass;
    }
    free(S);
    free(T);
    aim_mciqa_composite_free(&cp);
    return result;
}

/* Analytic molecular value of the classical charges' attraction of one component: q_k sum_C Z_C <1/|r - R_C|>. */
static double aim_mciqa_reference_external(const aim_mciqa_comp *c, int32_t n_cl, const double *cl_z, const double *cl_xyz)
{
    if (n_cl <= 0) return 0.0;
    aim_mciqa_composite cp;
    const aim_mciqa_comp *list[1] = {c};
    if (aim_mciqa_composite_build(&cp, list, 1, n_cl, cl_z, cl_xyz) != AIM_OK) return NAN;
    const size_t n = (size_t)cp.n_ao;
    double *S = (double *)calloc(n * n, sizeof(double));
    double *V = (double *)calloc(n * n, sizeof(double));
    double result = NAN;
    if (S && V && aim_md_int1e(&cp.basis, S, NULL, V) == AIM_OK) {
        /* V holds the attraction of a unit negative charge: -sum_C Z_C <mu| 1/|r - R_C| |nu> */
        const double *C = aim_mciqa_no_coefficients(c);
        double sum = 0.0;
        for (int32_t i = 0; i < c->n_orb; ++i) {
            double t = 0.0;
            for (size_t mu = 0; mu < n; ++mu)
                for (size_t nu = 0; nu < n; ++nu) t += C[(size_t)i * n + mu] * V[mu * n + nu] * C[(size_t)i * n + nu];
            sum += c->occ[i] * t;
        }
        result = c->charge * (-sum); /* V is the attraction of a unit negative charge: -sum_C Z_C <1/|r - R_C|> */
    }
    free(S);
    free(V);
    aim_mciqa_composite_free(&cp);
    return result;
}


/* coeff * sum_m sum_{(i j), (a b)} u_m[(i j)] v_m[(a b)] (i j | a b) in the natural orbitals of ck (indices i, j) and cl (a, b); the
 * integrals of the pair of bases, nothing of the basins. NaN when the composite basis is beyond the dense limit. */
static double aim_mciqa_reference_pair(aim_ctx *ctx, const aim_mciqa_comp *ck, const aim_mciqa_comp *cl, int32_t n_mode,
                                       const double *u, const double *v)
{
    const int same = (ck == cl);
    const aim_mciqa_comp *list[2] = {ck, cl};
    aim_mciqa_composite cp;
    if (aim_mciqa_composite_build(&cp, list, same ? 1 : 2, 0, NULL, NULL) != AIM_OK) return NAN;
    const size_t n = (size_t)cp.n_ao;
    if (n > 64u) {
        aim_mciqa_composite_free(&cp);
        return NAN;
    }
    double result = NAN;
    aim_ints *ints = aim_ints_create(&cp.basis);
    double *eri = (double *)malloc(n * n * n * n * sizeof(double));
    const size_t nk = (size_t)(ck->is_electron ? ck->ew->nao : ck->sv.n_prims);
    const size_t nl = (size_t)(cl->is_electron ? cl->ew->nao : cl->sv.n_prims);
    const size_t off_l = same ? 0u : nk;
    const double *Ck = aim_mciqa_no_coefficients(ck), *Cl = aim_mciqa_no_coefficients(cl);
    double *A = (double *)malloc(nk * nk * sizeof(double));
    double *B = (double *)malloc(nl * nl * sizeof(double));
    if (ints && eri && A && B && aim_ints_eri_dense(ctx, ints, AIM_INTS_TAU_DEFAULT, eri, NULL) == AIM_OK) {
        const size_t dk = (size_t)ck->n_orb * (size_t)ck->n_orb, dl = (size_t)cl->n_orb * (size_t)cl->n_orb;
        double total = 0.0;
        for (int32_t m = 0; m < n_mode; ++m) {
            for (size_t mu = 0; mu < nk; ++mu)
                for (size_t nu = 0; nu < nk; ++nu) {
                    double s = 0.0;
                    for (int32_t i = 0; i < ck->n_orb; ++i)
                        for (int32_t j = 0; j < ck->n_orb; ++j)
                            s += u[(size_t)m * dk + (size_t)i * (size_t)ck->n_orb + (size_t)j] * Ck[(size_t)i * nk + mu] * Ck[(size_t)j * nk + nu];
                    A[mu * nk + nu] = s;
                }
            for (size_t al = 0; al < nl; ++al)
                for (size_t be = 0; be < nl; ++be) {
                    double s = 0.0;
                    for (int32_t a = 0; a < cl->n_orb; ++a)
                        for (int32_t b = 0; b < cl->n_orb; ++b)
                            s += v[(size_t)m * dl + (size_t)a * (size_t)cl->n_orb + (size_t)b] * Cl[(size_t)a * nl + al] * Cl[(size_t)b * nl + be];
                    B[al * nl + be] = s;
                }
            double e = 0.0;
            for (size_t mu = 0; mu < nk; ++mu)
                for (size_t nu = 0; nu < nk; ++nu) {
                    const double a_mn = A[mu * nk + nu];
                    if (a_mn == 0.0) continue;
                    for (size_t al = 0; al < nl; ++al)
                        for (size_t be = 0; be < nl; ++be)
                            e += a_mn * B[al * nl + be] * eri[((mu * n + nu) * n + (off_l + al)) * n + (off_l + be)];
                }
            total += e;
        }
        result = total;
    }
    free(A);
    free(B);
    free(eri);
    aim_ints_destroy(ints);
    aim_mciqa_composite_free(&cp);
    return result;
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * Components, classical charges, sectors
 * ------------------------------------------------------------------------------------------------------------------ */

static const char *aim_mciqa_stat_name(int32_t s)
{
    return s == AIM_MC_FERMION ? "FERMION" : s == AIM_MC_BOSON ? "BOSON" : s == AIM_MC_DISTINGUISHABLE ? "DISTINGUISHABLE" : "UNKNOWN";
}

static int aim_mciqa_hamiltonian_is_relativistic(const char *h)
{
    if (!h || !h[0]) return 0;
    static const char *const nr[] = {"NR", "NONRELATIVISTIC", "NON-RELATIVISTIC", "SCHRODINGER", "COULOMB", "NONREL", "LEVY-LEBLOND", "LEVY_LEBLOND"};
    for (size_t i = 0; i < sizeof(nr) / sizeof(nr[0]); ++i)
        if (strcmp(h, nr[i]) == 0) return 0;
    return 1;
}

static void aim_mciqa_label(const aim_mciqa_comp *comps, int32_t nc, int32_t i, char *out, size_t cap)
{
    int dup = 0;
    for (int32_t j = 0; j < nc; ++j)
        if (j != i && strcmp(comps[j].symbol, comps[i].symbol) == 0) dup = 1;
    if (dup) snprintf(out, cap, "%s#%d", comps[i].symbol, (int)i);
    else snprintf(out, cap, "%s", comps[i].symbol);
}

static int aim_mciqa_wfn_has_external_field(const aim_wfn *w)
{
    if (w->mo_C_im || aim_wfn_london_active(w) || w->em_london_giao || w->em_n_pulse_modes || w->n_freq1 || w->n_freq2 ||
        w->em_time_au != 0.0 || w->em_time_step_index != 0 || w->em_frame_index != 0) return 1;
    for (int k = 0; k < 3; ++k)
        if (w->ext_efield[k] != 0.0 || w->ext_bfield[k] != 0.0 || w->em_vec_potential[k] != 0.0 || w->em_gauge_origin[k] != 0.0) return 1;
    if (w->nuclear_vel)
        for (int32_t k = 0; k < 3 * w->n_atoms; ++k)
            if (w->nuclear_vel[k] != 0.0) return 1;
    return 0;
}

static int aim_mciqa_match_bijective(int32_t nb, const double *a_xyz, const double *b_xyz, double tol2, int32_t *match_out)
{
    if (nb < 0 || nb > AIM_LEGACY_MC_IQA_MAX_BASINS) return 0;
    for (int32_t p = 0; p < nb; ++p) {
        int32_t hits = 0, best_q = -1;
        double best_d2 = INFINITY;
        for (int32_t q = 0; q < nb; ++q) {
            const double dx = a_xyz[3 * p] - b_xyz[3 * q];
            const double dy = a_xyz[3 * p + 1] - b_xyz[3 * q + 1];
            const double dz = a_xyz[3 * p + 2] - b_xyz[3 * q + 2];
            const double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < tol2) {
                ++hits;
                if (d2 < best_d2) { best_d2 = d2; best_q = q; }
            }
        }
        if (hits != 1 || best_q < 0) return 0;
        for (int32_t t = 0; t < p; ++t)
            if (match_out[t] == best_q) return 0;
        match_out[p] = best_q;
    }
    return 1;
}

static int32_t aim_mciqa_classical_owner(const aim_mc_state *mc, int32_t nb, const aim_basin_flow_result *bk, const double start_xyz[3])
{
    double x[3] = {start_xyz[0], start_xyz[1], start_xyz[2]};
    for (int32_t b = 0; b < nb; ++b) {
        const double d = aim_hypot3(x[0] - bk[b].attractor_xyz[0], x[1] - bk[b].attractor_xyz[1], x[2] - bk[b].attractor_xyz[2]);
        if (d <= 1e-3) {
            for (int32_t t = b + 1; t < nb; ++t) {
                if (aim_hypot3(x[0] - bk[t].attractor_xyz[0], x[1] - bk[t].attractor_xyz[1], x[2] - bk[t].attractor_xyz[2]) <= 1e-3)
                    return -1;
            }
            return b;
        }
    }
    for (int32_t step = 0; step < 4000; ++step) {
        double g = 0.0, grad[3] = {0.0, 0.0, 0.0};
        if (aim_mc_state_eval_point(mc, x, &g, grad, NULL, NULL, NULL, NULL) != AIM_OK ||
            !isfinite(g) || !isfinite(grad[0]) || !isfinite(grad[1]) || !isfinite(grad[2]))
            return -1;
        int32_t best_b = -1;
        double best_d = INFINITY, second_d = INFINITY;
        for (int32_t b = 0; b < nb; ++b) {
            const double d = aim_hypot3(x[0] - bk[b].attractor_xyz[0], x[1] - bk[b].attractor_xyz[1], x[2] - bk[b].attractor_xyz[2]);
            if (d < best_d) { second_d = best_d; best_d = d; best_b = b; }
            else if (d < second_d) { second_d = d; }
        }
        if (best_b >= 0 && best_d <= 0.02 && best_d < 0.25 * second_d) return best_b;
        const double gn = aim_hypot3(grad[0], grad[1], grad[2]);
        if (gn < 1e-12) return (best_b >= 0 && best_d <= 0.05 && best_d < 0.25 * second_d) ? best_b : -1;
        double h = fmin(0.05, fmax(1e-4, 0.25 * best_d));
        const double u[3] = {grad[0] / gn, grad[1] / gn, grad[2] / gn};
        int accepted = 0;
        for (int retry = 0; retry < 20; ++retry) {
            double dir[3] = {u[0], u[1], u[2]};
            double xm[3] = {x[0] + 0.5 * h * u[0], x[1] + 0.5 * h * u[1], x[2] + 0.5 * h * u[2]};
            double gm = 0.0, gradm[3] = {0.0, 0.0, 0.0};
            if (aim_mc_state_eval_point(mc, xm, &gm, gradm, NULL, NULL, NULL, NULL) == AIM_OK &&
                isfinite(gm) && isfinite(gradm[0]) && isfinite(gradm[1]) && isfinite(gradm[2])) {
                const double gnm = aim_hypot3(gradm[0], gradm[1], gradm[2]);
                if (gnm >= 1e-12) { dir[0] = gradm[0] / gnm; dir[1] = gradm[1] / gnm; dir[2] = gradm[2] / gnm; }
            }
            double xn[3] = {x[0] + h * dir[0], x[1] + h * dir[1], x[2] + h * dir[2]};
            double gn_val = 0.0;
            if (aim_mc_state_eval_point(mc, xn, &gn_val, NULL, NULL, NULL, NULL, NULL) == AIM_OK && isfinite(gn_val) && gn_val >= g) {
                memcpy(x, xn, sizeof(x));
                accepted = 1;
                break;
            }
            h *= 0.5;
        }
        if (!accepted) return (best_b >= 0 && best_d <= 0.05 && best_d < 0.25 * second_d) ? best_b : -1;
    }
    return -1;
}

static int32_t aim_mciqa_collect(const aim_mc_state *mc, aim_legacy_mc_iqa_result *r, aim_mciqa_comp *comps, int32_t *nc_out)
{
    *nc_out = 0;
    aim_mc_state_info info;
    int32_t rc = aim_mc_state_get_info(mc, &info);
    if (rc != AIM_OK) {
        aim_mciqa_refuse(r, rc, "mc_iqa_state_unreadable", "the multicomponent state could not be read");
        return rc;
    }
    if (info.total_species < 1 || info.total_species > AIM_MCIQA_MAXC) {
        aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_component_count", "%d components; the comparator takes 1 to %d",
                         (int)info.total_species, AIM_MCIQA_MAXC);
        return AIM_ERR_UNSUPPORTED;
    }
    snprintf(r->frame, sizeof(r->frame), "%s", info.coordinate_frame);
    if (aim_mc_state_electron_4c(mc) != NULL || aim_mc_state_species_dirac(mc)) {
        aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_relativistic_state",
                         "the state carries four-component Dirac spinor densities: MC-IQA has no Gaunt or Breit channel and does not dissect a Dirac state");
        return AIM_ERR_UNSUPPORTED;
    }
    if (info.electron_field == AIM_MC_ELECTRON_FIELD_2C_PICTURE) {
        aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_two_component_picture",
                         "the electrons are the density of an effective two-component relativistic picture");
        return AIM_ERR_UNSUPPORTED;
    }
    if (info.electron_field == AIM_MC_ELECTRON_FIELD_J0) {
        aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_relativistic_j0",
                         "the electronic state is declared as the relativistic Dirac density J^0");
        return AIM_ERR_UNSUPPORTED;
    }
    int32_t nc = 0;
    if (info.has_electrons) {
        const aim_wfn *ew = aim_mc_state_electron_wfn(mc);
        if (!ew) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_electron_callback_density",
                             "the electrons are supplied by a density callback without orbitals, 1-RDM, or 2-RDM");
            return AIM_ERR_UNSUPPORTED;
        }
        if (ew->wfx_is_spinor || aim_mciqa_hamiltonian_is_relativistic(ew->hamiltonian)) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_relativistic_state",
                             "the electronic state is %s (Hamiltonian '%s'): MC-IQA has no Gaunt or Breit channel, and its source does not "
                             "define a Coulomb dissection of a Dirac state",
                             ew->wfx_is_spinor ? "a spinor state" : "relativistic", ew->hamiltonian);
            return AIM_ERR_UNSUPPORTED;
        }
        if (ew->ks_defined || (ew->pair_unavailable && strstr(ew->pair_unavailable_reason, "ks_") != NULL)) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_ks_multicomponent",
                             "a Kohn-Sham multicomponent state carries functional terms outside the Coulomb MC-IQA dissection");
            return AIM_ERR_UNSUPPORTED;
        }
        if (ew->n_edf > 0) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_effective_core",
                             "an effective core potential is outside the MC-IQA Coulomb dissection");
            return AIM_ERR_UNSUPPORTED;
        }
        if (aim_mciqa_wfn_has_external_field(ew)) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_external_field",
                             "complex or London orbitals, an electromagnetic field, a gauge, a pulse, a time, or moving nuclei are outside static field-free MC-IQA");
            return AIM_ERR_UNSUPPORTED;
        }
        for (int32_t a = 0; a < ew->n_atoms; ++a) {
            if (aim_wfn_is_external_charge(ew, a)) {
                aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_external_charges",
                                 "centre %d is an external point charge without basis functions", (int)a);
                return AIM_ERR_UNSUPPORTED;
            }
        }
        if (ew->n_no <= 0 || !ew->no_C || !ew->no_occ || ew->nao <= 0) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_electron_orbitals_unavailable",
                             "the electrons need real natural orbitals without London phases");
            return AIM_ERR_UNSUPPORTED;
        }
        aim_mc_species_info si;
        aim_mc_state_get_species_info(mc, 0, &si);
        aim_mciqa_comp *c = &comps[nc];
        memset(c, 0, sizeof(*c));
        c->is_electron = 1;
        c->ew = ew;
        c->n_orb = ew->n_no;
        c->occ = ew->no_occ;
        c->no_c = ew->no_C;
        c->mass = 1.0;
        c->charge = -1.0;
        c->n_part = aim_mc_state_electron_count(mc);
        c->stat = AIM_MC_FERMION;
        c->species_index = -1;
        snprintf(c->symbol, sizeof(c->symbol), "e");
        ++nc;
        *nc_out = nc;
    }
    for (int32_t s = 0; s < info.n_quantum_species; ++s) {
        aim_mciqa_comp *c = &comps[nc];
        memset(c, 0, sizeof(*c));
        rc = aim_mc_state_species_view(mc, s, &c->sv);
        if (rc != AIM_OK) {
            aim_mciqa_refuse(r, rc, "mc_iqa_state_unreadable", "quantum species %d could not be read", (int)s);
            return rc;
        }
        if (c->sv.is_callback || c->sv.n_prims <= 0) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_species_without_natural_orbitals",
                             "quantum species %s is a callback density: it has no orbitals to take pair densities from", c->sv.symbol);
            return AIM_ERR_UNSUPPORTED;
        }
        c->n_orb = c->sv.n_orb;
        c->occ = c->sv.mo_occ;
        c->no_c = c->sv.mo_C;
        c->mass = c->sv.mass_me;
        c->charge = c->sv.charge;
        c->n_part = c->sv.n_particles;
        c->stat = c->sv.statistics;
        c->species_index = s;
        snprintf(c->symbol, sizeof(c->symbol), "%s", c->sv.symbol);
        if (!c->sv.mo_C || !c->sv.mo_occ || c->sv.n_orb <= 0) {
            /* the state gives this species as a 1-RDM on its primitives: its natural orbitals are made here, the same density */
            rc = aim_mciqa_species_natural_orbitals(c);
            if (rc != AIM_OK) {
                aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_species_without_natural_orbitals",
                                 "quantum species %s has no natural orbitals and its primitive 1-RDM could not be diagonalized", c->sv.symbol);
                return AIM_ERR_UNSUPPORTED;
            }
        }
        ++nc;
        *nc_out = nc;
    }
    for (int32_t i = 0; i < nc; ++i) {
        if (!aim_mciqa_is_integer(comps[i].n_part) || comps[i].n_part < 1.0 - 1e-9) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_noninteger_particle_count",
                             "component %s has %.12g particles; the pair densities need an integer count >= 1", comps[i].symbol, comps[i].n_part);
            return AIM_ERR_UNSUPPORTED;
        }
    }
    *nc_out = nc;
    return AIM_OK;
}

/* The exchange of the occupied orbitals of one determinant of electrons: rho_xc(r1, r2) = - sum_{a <= b} shared_ab f_ab phi_a phi_b (r1)
 * phi_a phi_b (r2), f = 1 for a = b and 2 for a < b, shared = the number of spin channels that hold both orbitals. */
static int32_t aim_mciqa_det_modes(const aim_wfn *ew, int32_t *n_mode, double **u, double **v)
{
    const int32_t no = ew->n_no;
    int *na = (int *)calloc((size_t)no, sizeof(int)), *nb = (int *)calloc((size_t)no, sizeof(int));
    if (!na || !nb) {
        free(na); free(nb);
        return AIM_ERR_NOMEM;
    }
    int32_t count = 0;
    for (int32_t i = 0; i < no; ++i) {
        const double occ = ew->no_occ[i];
        const int spin = ew->no_spin ? ew->no_spin[i] : AIM_SPIN_ANY;
        if (fabs(occ) <= AIM_OCC_TOL) continue;
        if (fabs(occ - 2.0) <= AIM_OCC_TOL && spin == AIM_SPIN_ANY) { na[i] = nb[i] = 1; }
        else if (fabs(occ - 1.0) <= AIM_OCC_TOL) { if (spin == AIM_SPIN_BETA) nb[i] = 1; else na[i] = 1; }
        else {
            free(na); free(nb);
            return AIM_ERR_UNSUPPORTED;
        }
        ++count;
    }
    const size_t dim = (size_t)no * (size_t)no;
    double *U = (double *)calloc((size_t)(count * (count + 1) / 2 + 1) * dim, sizeof(double));
    double *V = (double *)calloc((size_t)(count * (count + 1) / 2 + 1) * dim, sizeof(double));
    if (!U || !V) {
        free(na); free(nb); free(U); free(V);
        return AIM_ERR_NOMEM;
    }
    int32_t m = 0;
    for (int32_t a = 0; a < no; ++a) {
        if (na[a] + nb[a] == 0) continue;
        for (int32_t b = a; b < no; ++b) {
            if (na[b] + nb[b] == 0) continue;
            const int shared = na[a] * na[b] + nb[a] * nb[b];
            if (shared == 0) continue;
            const double coef = -(double)shared * (a == b ? 1.0 : 2.0);
            /* phi_a phi_b is symmetric in its two orbitals: place half of it on each ordering of the pair index */
            if (a == b) {
                U[(size_t)m * dim + (size_t)a * (size_t)no + (size_t)a] = coef;
                V[(size_t)m * dim + (size_t)a * (size_t)no + (size_t)a] = 1.0;
            } else {
                U[(size_t)m * dim + (size_t)a * (size_t)no + (size_t)b] = 0.5 * coef;
                U[(size_t)m * dim + (size_t)b * (size_t)no + (size_t)a] = 0.5 * coef;
                V[(size_t)m * dim + (size_t)a * (size_t)no + (size_t)b] = 0.5;
                V[(size_t)m * dim + (size_t)b * (size_t)no + (size_t)a] = 0.5;
            }
            ++m;
        }
    }
    free(na); free(nb);
    *n_mode = m;
    *u = U;
    *v = V;
    return AIM_OK;
}

static int aim_mciqa_electron_is_determinant(const aim_wfn *ew)
{
    if (ew->no_exchange || ew->pair_unavailable) return 0;
    return ew->xc_is_det_exchange || ew->xc_tier == AIM_XC_HF_EXCHANGE;
}

/* Build the sector of the components k <= l. Returns AIM_OK, or a refusal (r filled). */
static int32_t aim_mciqa_build_sector(const aim_mc_state *mc, const aim_legacy_mc_iqa_options *o, const aim_mciqa_comp *comps,
                                      int32_t nc, int32_t k, int32_t l, aim_legacy_mc_iqa_result *r, aim_mciqa_sector *S)
{
    memset(S, 0, sizeof(*S));
    S->k = k;
    S->l = l;
    const aim_mciqa_comp *ck = &comps[k], *cl = &comps[l];
    char lk[48], ll[48];
    aim_mciqa_label(comps, nc, k, lk, sizeof(lk));
    aim_mciqa_label(comps, nc, l, ll, sizeof(ll));
    snprintf(S->label, sizeof(S->label), "%s.%s", lk, ll);
    const size_t dk = (size_t)ck->n_orb * (size_t)ck->n_orb, dl = (size_t)cl->n_orb * (size_t)cl->n_orb;
    /* the classical part: the product of the two densities, one mode */
    S->n_cl = 1;
    S->u_cl = (double *)calloc(dk, sizeof(double));
    S->v_cl = (double *)calloc(dl, sizeof(double));
    if (!S->u_cl || !S->v_cl) return AIM_ERR_NOMEM;
    for (int32_t i = 0; i < ck->n_orb; ++i) S->u_cl[(size_t)i * (size_t)ck->n_orb + (size_t)i] = ck->occ[i];
    for (int32_t a = 0; a < cl->n_orb; ++a) S->v_cl[(size_t)a * (size_t)cl->n_orb + (size_t)a] = cl->occ[a];
    if (k == l) {
        S->coeff = 0.5 * ck->charge * ck->charge;
        if (ck->n_part <= 1.0 + 1e-9) {
            S->source = AIM_LEGACY_MC_IQA_PAIR_ZERO_BY_COUNT;
            S->xc_kind = 3;
            return AIM_OK;
        }
        if (ck->is_electron && aim_mciqa_electron_is_determinant(ck->ew)) {
            int32_t nm = 0;
            double *u = NULL, *v = NULL;
            const int32_t drc = aim_mciqa_det_modes(ck->ew, &nm, &u, &v);
            if (drc == AIM_ERR_NOMEM) return AIM_ERR_NOMEM;
            if (drc != AIM_OK) {
                aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_electron_pair_density_not_a_determinant",
                                 "the occupations of the electrons are not those of one determinant");
                return AIM_ERR_UNSUPPORTED;
            }
            S->source = AIM_LEGACY_MC_IQA_PAIR_DETERMINANT;
            S->xc_kind = 2;
            S->n_mode = nm;
            S->u = u;
            S->v = v;
            return AIM_OK;
        }
        aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_same_component_pair_sector_absent",
                         "component %s has %.0f particles of %s statistics and the state carries no same-component pair density (%s)", ck->symbol,
                         ck->n_part, aim_mciqa_stat_name(ck->stat),
                         ck->is_electron ? "the electrons are not one determinant with its exchange cumulant" : "no species-species pair tensor of one species");
        return AIM_ERR_UNSUPPORTED;
    }
    S->coeff = ck->charge * cl->charge;
    /* the exact pair tensor of the state, as the matrix M[(i j), (a b)] of the pair density sum M phi_i phi_j (r1) phi_a phi_b (r2) */
    double *M = NULL;
    size_t nvals = 0;
    int32_t trc = AIM_ERR_UNSUPPORTED;
    if (ck->is_electron && !cl->is_electron) {
        aim_mc_species_info si;
        trc = aim_mc_state_get_species_ea_2rdm(mc, cl->species_index, &si, 0u, NULL, &nvals);
        if (trc == AIM_OK && nvals > 0) {
            double *g = (double *)malloc(nvals * sizeof(double));
            M = (double *)calloc(dk * dl, sizeof(double));
            if (!g || !M) {
                free(g); free(M);
                return AIM_ERR_NOMEM;
            }
            if (aim_mc_state_get_species_ea_2rdm(mc, cl->species_index, &si, nvals, g, &nvals) != AIM_OK || si.ea_n_e_orb != ck->n_orb ||
                si.ea_n_sp_orb != cl->n_orb) {
                free(g); free(M);
                aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_pair_tensor_basis_mismatch", "the electron-species tensor of %s", S->label);
                return AIM_ERR_UNSUPPORTED;
            }
            const size_t pd = (size_t)ck->n_orb * (size_t)cl->n_orb;
            for (int32_t i = 0; i < ck->n_orb; ++i)
                for (int32_t a = 0; a < cl->n_orb; ++a)
                    for (int32_t j = 0; j < ck->n_orb; ++j)
                        for (int32_t b = 0; b < cl->n_orb; ++b)
                            M[((size_t)i * (size_t)ck->n_orb + (size_t)j) * dl + (size_t)a * (size_t)cl->n_orb + (size_t)b] =
                                g[((size_t)i * (size_t)cl->n_orb + (size_t)a) * pd + (size_t)j * (size_t)cl->n_orb + (size_t)b];
            free(g);
        }
    } else if (!ck->is_electron && !cl->is_electron) {
        int32_t na = 0, nb = 0;
        trc = aim_mc_state_get_species_pair_2rdm(mc, ck->species_index, cl->species_index, &na, &nb, 0u, NULL, &nvals);
        if (trc == AIM_OK && nvals > 0) {
            double *g = (double *)malloc(nvals * sizeof(double));
            M = (double *)calloc(dk * dl, sizeof(double));
            if (!g || !M) {
                free(g); free(M);
                return AIM_ERR_NOMEM;
            }
            if (aim_mc_state_get_species_pair_2rdm(mc, ck->species_index, cl->species_index, &na, &nb, nvals, g, &nvals) != AIM_OK ||
                na != ck->n_orb || nb != cl->n_orb) {
                free(g); free(M);
                aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_pair_tensor_basis_mismatch", "the species-species tensor of %s", S->label);
                return AIM_ERR_UNSUPPORTED;
            }
            const size_t pd = (size_t)ck->n_orb * (size_t)cl->n_orb;
            for (int32_t a1 = 0; a1 < ck->n_orb; ++a1)
                for (int32_t b1 = 0; b1 < cl->n_orb; ++b1)
                    for (int32_t a2 = 0; a2 < ck->n_orb; ++a2)
                        for (int32_t b2 = 0; b2 < cl->n_orb; ++b2)
                            M[((size_t)a1 * (size_t)ck->n_orb + (size_t)a2) * dl + (size_t)b1 * (size_t)cl->n_orb + (size_t)b2] =
                                g[((size_t)a1 * (size_t)cl->n_orb + (size_t)b1) * pd + (size_t)a2 * (size_t)cl->n_orb + (size_t)b2];
            free(g);
        }
    }
    if (M) {
        double *u = NULL, *v = NULL;
        const int32_t nm = aim_mciqa_factor_pair(M, dk, dl, &u, &v);
        free(M);
        if (nm < 0) return AIM_ERR_NOMEM;
        S->source = AIM_LEGACY_MC_IQA_PAIR_EXACT_TENSOR;
        S->xc_kind = 1;
        S->n_mode = nm;
        S->u = u;
        S->v = v;
        return AIM_OK;
    }
    if (o->declare_hartree_product || aim_mc_state_product_declared(mc)) { /* the caller, or the state (<Model> NEO-HF, aim_mc_state_declare_hartree_product) */
        S->source = AIM_LEGACY_MC_IQA_PAIR_HARTREE_PRODUCT;
        S->xc_kind = 0;
        return AIM_OK;
    }
    aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_pair_sector_absent",
                     "the state has no pair tensor for %s, and a pair density is data, never inferred from a product of the 1-RDMs; "
                     "declare a Hartree product (declare_hartree_product) only for a state that is one", S->label);
    return AIM_ERR_UNSUPPORTED;
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * The comparator
 * ------------------------------------------------------------------------------------------------------------------ */

void aim_legacy_mc_iqa_result_free(aim_legacy_mc_iqa_result *r)
{
    if (!r) return;
    free(r->basins);
    free(r->pairs);
    free(r->sector_V_cl_ha);
    free(r->sector_V_xc_ha);
    memset(r, 0, sizeof(*r));
}

static void aim_mciqa_set_nan(aim_legacy_mc_iqa_result *r)
{
    r->E_total_ha = r->E_total_effective_ha = r->E_reference_ha = r->E_reference_analytic_ha = r->closure_residual_ha = NAN;
    r->E_bie_total_ha = r->bie_sum_difference_ha = r->T_sum_rule_max_abs_residual_ha = NAN;
    r->bie_reference_ha = r->bie_closure_residual_ha = r->bie_estimate_ha = NAN;
    r->one_body_closure_residual_ha = r->pair_closure_residual_ha = NAN;
    for (int c = 0; c < AIM_MCIQA_MAXC; ++c) r->population_residual[c] = r->pair_cloud_population_residual[c] = NAN;
    r->pair_opening_angle = NAN;
    r->pair_flow_population_tolerance = NAN;
}

static void aim_mciqa_copy_text(char *dst, size_t cap, const char *src)
{
    if (!dst || cap == 0) return;
    if (!src) { dst[0] = '\0'; return; }
    snprintf(dst, cap, "%s", src);
}

typedef struct aim_mciqa_classical {
    int32_t n;
    double *z, *xyz;
    int32_t *owner;
} aim_mciqa_classical;

/* The canonical basin interaction energies of the same state, on the same attractors, set beside the effective energies of the basins.
 * Nothing is substituted: when the canonical route refuses the state or its basins are not these, its columns stay NaN and bie_status_code
 * holds why. */
static void aim_mciqa_canonical_bie(aim_ctx *ctx, const aim_mc_state *mc, const aim_legacy_mc_iqa_options *o, aim_legacy_mc_iqa_result *r, int32_t nb,
                                    const aim_basin_flow_result *flow, int classical_supplied)
{
    if (o->skip_bie) {
        snprintf(r->bie_status_code, sizeof(r->bie_status_code), "skipped_by_caller");
        return;
    }
    if (classical_supplied) {
        /* the canonical route takes the classical charges of the state: charges that the caller gives are not its charges */
        snprintf(r->bie_status_code, sizeof(r->bie_status_code), "mc_iqa_bie_classical_charges_supplied");
        return;
    }
    aim_mc_bie_basin *bb = (aim_mc_bie_basin *)calloc((size_t)AIM_MC_BIE_MAX_BASINS, sizeof(*bb));
    aim_mc_bie_report *rep = (aim_mc_bie_report *)calloc(1, sizeof(*rep));
    if (!bb || !rep) {
        free(bb);
        free(rep);
        snprintf(r->bie_status_code, sizeof(r->bie_status_code), "mc_iqa_bie_out_of_memory");
        return;
    }
    aim_mc_bie_options bo;
    if (o->bie_options) {
        bo = *o->bie_options;
    } else {
        aim_mc_bie_options_default(&bo);
        bo.energy_tolerance = 1e-2;
        bo.population_tolerance = 1e-3;
    }
    if (o->declare_hartree_product) bo.declare_hartree_product = 1;
    const int32_t brc = aim_mc_integrate_bie(ctx, mc, &bo, AIM_MC_BIE_MAX_BASINS, bb, rep);
    if (brc == AIM_ERR_UNSUPPORTED && rep->refusal_code[0]) {
        snprintf(r->bie_status_code, sizeof(r->bie_status_code), "%s", rep->refusal_code);
    } else if (brc != AIM_OK && brc != AIM_ERR_CONVERGE) {
        snprintf(r->bie_status_code, sizeof(r->bie_status_code), "mc_iqa_bie_failed");
    } else if (rep->n_basins != nb) {
        snprintf(r->bie_status_code, sizeof(r->bie_status_code), "mc_iqa_bie_basins_differ");
    } else {
        /* the basin of the canonical route that each attractor of this comparator belongs to: bijective nearest match to 1e-4 bohr */
        double ax[3 * AIM_LEGACY_MC_IQA_MAX_BASINS], bx[3 * AIM_LEGACY_MC_IQA_MAX_BASINS];
        int32_t match[AIM_LEGACY_MC_IQA_MAX_BASINS];
        int ok = (nb <= AIM_LEGACY_MC_IQA_MAX_BASINS);
        if (ok) {
            for (int32_t p = 0; p < nb; ++p) {
                memcpy(ax + 3 * (size_t)p, flow[p].attractor_xyz, 3u * sizeof(double));
                memcpy(bx + 3 * (size_t)p, bb[p].attractor_xyz, 3u * sizeof(double));
            }
            ok = aim_mciqa_match_bijective(nb, ax, bx, 1e-8, match);
        }
        if (!ok) {
            snprintf(r->bie_status_code, sizeof(r->bie_status_code), "mc_iqa_bie_basins_differ");
        } else if (brc == AIM_ERR_CONVERGE || rep->n_unconverged_basins > 0) {
            r->bie_n_unconverged = rep->n_unconverged_basins;
            snprintf(r->bie_status_code, sizeof(r->bie_status_code), "mc_iqa_bie_unconverged");
        } else {
            r->E_bie_total_ha = rep->sum_E_BIE;
            r->bie_reference_ha = rep->ref_E_total;
            r->bie_closure_residual_ha = rep->closure_residual_E;
            r->bie_estimate_ha = rep->sum_error_E;
            r->bie_n_unconverged = 0;
            for (int32_t p = 0; p < nb; ++p) {
                aim_legacy_mc_iqa_basin *B = &r->basins[p];
                B->bie_basin_index = match[p];
                B->E_bie_ha = bb[match[p]].E_BIE;
                B->E_bie_error_ha = bb[match[p]].error_E;
                B->E_effective_minus_bie_ha = B->E_effective_ha - B->E_bie_ha;
            }
            r->bie_sum_difference_ha = r->E_total_effective_ha - r->E_bie_total_ha;
            r->bie_status_code[0] = '\0';
        }
    }
    free(bb);
    free(rep);
}

int32_t aim_legacy_reconcile_mc_iqa(
    int32_t legacy_opt_in, aim_ctx *ctx, const aim_mc_state *mc, const aim_legacy_mc_iqa_options *options,
    aim_legacy_mc_iqa_result *result)
{
    if (result) {
        memset(result, 0, sizeof(*result));
        aim_mciqa_set_nan(result);
    }
    if (!legacy_opt_in) {
        if (result) result->status = AIM_ERR_LEGACY_WALLED;
        return AIM_ERR_LEGACY_WALLED;
    }
    if (!mc || !result) {
        if (result) result->status = AIM_ERR_ARG;
        return AIM_ERR_ARG;
    }
    aim_legacy_mc_iqa_result *r = result;
    aim_legacy_mc_iqa_options o;
    memset(&o, 0, sizeof(o));
    if (options) o = *options;
    snprintf(r->selector, sizeof(r->selector), "gamma_MC");
    snprintf(r->partition_space, sizeof(r->partition_space), "gamma_MC_3d_marginal");
    snprintf(r->bie_partition, sizeof(r->bie_partition), "punctured_maxwell_mc_field");
    snprintf(r->bie_source, sizeof(r->bie_source),
             "aim_mc_integrate_bie on the same attractors: exact ascents of Gamma_MC, adaptive rays with the exterior to infinity, "
             "gradient-form kinetic energy, field energy located by the punctured-Maxwell density of every pair sector");
    snprintf(r->bie_status_code, sizeof(r->bie_status_code), "not_run");
    r->field = o.field;
    aim_mciqa_copy_text(r->provenance_program, sizeof(r->provenance_program), o.provenance_program);
    aim_mciqa_copy_text(r->provenance_method, sizeof(r->provenance_method), o.provenance_method);
    aim_mciqa_copy_text(r->provenance_file, sizeof(r->provenance_file), o.provenance_file);
    aim_mciqa_copy_text(r->provenance_sha256, sizeof(r->provenance_sha256), o.provenance_sha256);

    if (o.field == AIM_LEGACY_MC_IQA_FIELD_J0) {
        aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_relativistic_j0",
                         "the field is the Dirac density J^0: MC-IQA has the Coulomb interaction of the nonrelativistic Hamiltonian only, no Gaunt "
                         "or Breit channel, and its source does not define a Coulomb dissection of a Dirac state");
        return AIM_ERR_UNSUPPORTED;
    }
    if (o.field == AIM_LEGACY_MC_IQA_FIELD_GAMMA_MC_REL) {
        aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_refused_relativistic_gamma_mc_rel",
                         "the field is Gamma_MC^rel = sum_s (m_e / m_s) J_s^0: MC-IQA has no Gaunt or Breit channel, and its source does not "
                         "define a Coulomb dissection of a Dirac state");
        return AIM_ERR_UNSUPPORTED;
    }
    if (o.field != AIM_LEGACY_MC_IQA_FIELD_GAMMA_MC) return AIM_ERR_ARG;

    aim_mciqa_comp comps[AIM_MCIQA_MAXC];
    int32_t nc = 0;
    int32_t rc = aim_mciqa_collect(mc, r, comps, &nc);
    if (rc != AIM_OK) {
        aim_mciqa_comps_free(comps, nc);
        return rc;
    }
    r->n_components = nc;

    const int32_t nb_cap = (o.max_basins > 0 && o.max_basins <= AIM_MCIQA_MAXB) ? o.max_basins : (o.max_basins > AIM_MCIQA_MAXB ? AIM_MCIQA_MAXB : 8);

    /* the sectors first: a refusal costs nothing */
    aim_mciqa_sector *sectors = (aim_mciqa_sector *)calloc((size_t)AIM_MCIQA_MAXS, sizeof(*sectors));
    if (!sectors) return AIM_ERR_NOMEM;
    int32_t ns = 0;
    for (int32_t k = 0; k < nc && rc == AIM_OK; ++k) {
        for (int32_t l = k; l < nc && rc == AIM_OK; ++l) {
            if (k == l && comps[k].n_part < 0.5) continue;
            if (k != l && (comps[k].n_part < 0.5 || comps[l].n_part < 0.5)) continue;
            rc = aim_mciqa_build_sector(mc, &o, comps, nc, k, l, r, &sectors[ns]);
            if (rc == AIM_OK) ++ns;
            else aim_mciqa_sector_free(&sectors[ns]);
        }
    }
    if (rc != AIM_OK) {
        for (int32_t s = 0; s < ns; ++s) aim_mciqa_sector_free(&sectors[s]);
        free(sectors);
        aim_mciqa_comps_free(comps, nc);
        if (r->refusal_code[0] == '\0') aim_mciqa_refuse(r, rc, "mc_iqa_sector_construction_failed", "a pair sector could not be built (status %d)", (int)rc);
        return rc;
    }
    r->n_sectors = ns;

    /* classical point charges: those the caller gives, else the nuclei of the electron wavefunction that no quantum species replaces */
    aim_mciqa_classical cl;
    memset(&cl, 0, sizeof(cl));
    if (o.n_classical < 0 || (o.n_classical > 0 && (!o.classical_charge || !o.classical_xyz))) {
        for (int32_t s = 0; s < ns; ++s) aim_mciqa_sector_free(&sectors[s]);
        free(sectors);
        aim_mciqa_comps_free(comps, nc);
        r->status = AIM_ERR_ARG;
        return AIM_ERR_ARG;
    }
    if (o.n_classical > 0) {
        cl.n = o.n_classical;
        cl.z = (double *)malloc((size_t)cl.n * sizeof(double));
        cl.xyz = (double *)malloc(3u * (size_t)cl.n * sizeof(double));
        if (cl.z && cl.xyz) {
            memcpy(cl.z, o.classical_charge, (size_t)cl.n * sizeof(double));
            memcpy(cl.xyz, o.classical_xyz, 3u * (size_t)cl.n * sizeof(double));
        }
    } else if (comps[0].is_electron) {
        /* the nuclei of the electron wavefunction that no quantum species replaces: the assignment of the canonical route, which refuses the
         * ambiguous ones (a species near a nucleus it is not centred on) */
        int32_t n = 0;
        double *cz = NULL, *cxyz = NULL;
        const int32_t crc = aim_mc_bie_classical_charges(mc, &n, &cz, &cxyz);
        if (crc == AIM_ERR_NOMEM) rc = AIM_ERR_NOMEM;
        else if (crc != AIM_OK) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_classical_assignment_ambiguous",
                             "the classical charges of the state cannot be assigned (status %d): a nucleus would be counted twice, or the charges do not add up to the "
                             "net charge the file declares; give them in the options", (int)crc);
            rc = AIM_ERR_UNSUPPORTED;
        } else {
            cl.n = n;
            cl.z = cz;
            cl.xyz = cxyz;
        }
    }
    if (rc == AIM_OK && cl.n > 0 && (!cl.z || !cl.xyz)) {
        for (int32_t s = 0; s < ns; ++s) aim_mciqa_sector_free(&sectors[s]);
        free(sectors); free(cl.z); free(cl.xyz);
        aim_mciqa_comps_free(comps, nc);
        r->status = AIM_ERR_NOMEM;
        return AIM_ERR_NOMEM;
    }
    for (int32_t k = 0; rc == AIM_OK && k < cl.n; ++k) {
        if (!isfinite(cl.z[k]) || !isfinite(cl.xyz[3 * (size_t)k]) || !isfinite(cl.xyz[3 * (size_t)k + 1]) || !isfinite(cl.xyz[3 * (size_t)k + 2])) {
            aim_mciqa_refuse(r, AIM_ERR_ARG, "mc_iqa_invalid_classical_charges", "classical charge %d has nonfinite charge or coordinate", (int)k);
            rc = AIM_ERR_ARG;
            break;
        }
        for (int32_t m = k + 1; m < cl.n; ++m) {
            if (cl.z[k] == 0.0 || cl.z[m] == 0.0) continue;
            const double d = aim_hypot3(cl.xyz[3 * (size_t)k] - cl.xyz[3 * (size_t)m],
                                        cl.xyz[3 * (size_t)k + 1] - cl.xyz[3 * (size_t)m + 1],
                                        cl.xyz[3 * (size_t)k + 2] - cl.xyz[3 * (size_t)m + 2]);
            if (!(d > 1e-6)) {
                aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_classical_charges_coincident",
                                 "nonzero classical charges %d and %d coincide (distance %.3e bohr)", (int)k, (int)m, d);
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
        }
    }
    cl.owner = (int32_t *)calloc((size_t)(cl.n > 0 ? cl.n : 1), sizeof(int32_t));
    r->n_classical = cl.n;

    aim_ctx *own_ctx = NULL;
    aim_ctx *use_ctx = ctx;
    if (!use_ctx) {
        own_ctx = aim_ctx_create(AIM_EXEC_OPENMP, 0);
        if (!own_ctx) rc = AIM_ERR_NOMEM;
        use_ctx = own_ctx;
    }
    int32_t n_threads = (rc == AIM_OK) ? aim_ctx_num_threads(use_ctx) : 1;
    if (n_threads < 1) n_threads = 1;

    /* ---- the one-body pass ------------------------------------------------------------------------------------ */
    aim_basin_flow_result bk1[AIM_MCIQA_MAXB], bk2[AIM_MCIQA_MAXB];
    aim_density_basins_report rep1, rep2;
    memset(bk1, 0, sizeof(bk1));
    memset(bk2, 0, sizeof(bk2));
    memset(&rep1, 0, sizeof(rep1));
    memset(&rep2, 0, sizeof(rep2));
    aim_mciqa_onebody ob;
    memset(&ob, 0, sizeof(ob));
    ob.mc = mc;
    ob.nc = nc;
    ob.nb_cap = nb_cap;
    ob.n_threads = n_threads;
    ob.n_cl = cl.n;
    ob.cl_xyz = cl.xyz;
    ob.cl_z = cl.z;
    ob.per_basin = (size_t)nc * (size_t)(3 + cl.n);
    ob.acc = (double *)calloc((size_t)n_threads * (size_t)nb_cap * ob.per_basin, sizeof(double));
    ob.err = (int32_t *)calloc((size_t)n_threads, sizeof(int32_t));
    int32_t flow_rc = AIM_OK, pair_flow_rc = AIM_OK;
    int32_t bk2_match[AIM_MCIQA_MAXB];
    for (int32_t b = 0; b < AIM_MCIQA_MAXB; ++b) bk2_match[b] = b;
    int32_t nb = 0;
    aim_density_source src;
    if (rc == AIM_OK && (!ob.acc || !ob.err || !cl.owner)) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) rc = aim_mc_state_as_density_source(mc, &src);
    if (rc == AIM_OK) {
        flow_rc = aim_integrate_density_basins_flow_sampled_sym(use_ctx, &src, o.cp_options, o.flow_options, AIM_SYM_C1, nb_cap, bk1, &rep1,
                                                                aim_mciqa_onebody_sink, &ob);
        if (flow_rc != AIM_OK && flow_rc != AIM_ERR_CONVERGE) rc = flow_rc;
        for (int32_t t = 0; t < n_threads && rc == AIM_OK; ++t)
            if (ob.err[t] != AIM_OK) rc = ob.err[t];
        nb = rep1.n_basins;
        if (rc == AIM_OK && (nb < 1 || nb > nb_cap)) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_basin_count", "%d basins found; the comparator takes 1 to %d", (int)nb, (int)nb_cap);
            rc = AIM_ERR_UNSUPPORTED;
        }
    }

    /* ---- the stored cloud of the six-dimensional sums ---------------------------------------------------------- */
    aim_mciqa_store st;
    memset(&st, 0, sizeof(st));
    st.n_threads = n_threads;
    st.nb_cap = nb_cap;
    st.b = (aim_mciqa_bucket *)calloc((size_t)n_threads, sizeof(aim_mciqa_bucket));
    double *cx = NULL, *cw = NULL;
    int32_t *cb = NULL;
    int64_t npts = 0;
    if (rc == AIM_OK && !st.b) rc = AIM_ERR_NOMEM;
    if (rc == AIM_OK) {
        aim_basin_flow_options pf = {0.0, 0.0, 1e-4, 0, 0};
        if (o.pair_flow_options) pf = *o.pair_flow_options;
        r->pair_flow_population_tolerance = pf.population_tolerance > 0.0 ? pf.population_tolerance : 5e-5;
        const int32_t rc2 = aim_integrate_density_basins_flow_sampled_sym(use_ctx, &src, o.cp_options, &pf, AIM_SYM_C1, nb_cap, bk2, &rep2,
                                                                          aim_mciqa_store_sink, &st);
        pair_flow_rc = rc2;
        if (rc2 != AIM_OK && rc2 != AIM_ERR_CONVERGE) rc = rc2;
        if (rc == AIM_OK && rep2.n_basins != nb) {
            aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_pair_cloud_basins_differ", "the pair cloud found %d basins, the one-body pass %d",
                             (int)rep2.n_basins, (int)nb);
            rc = AIM_ERR_UNSUPPORTED;
        }
        if (rc == AIM_OK) {
            double xyz1[3 * AIM_MCIQA_MAXB], xyz2[3 * AIM_MCIQA_MAXB];
            for (int32_t b = 0; b < nb; ++b) {
                memcpy(xyz1 + 3 * (size_t)b, bk1[b].attractor_xyz, 3u * sizeof(double));
                memcpy(xyz2 + 3 * (size_t)b, bk2[b].attractor_xyz, 3u * sizeof(double));
            }
            if (!aim_mciqa_match_bijective(nb, xyz1, xyz2, 1e-12, bk2_match)) {
                aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_pair_cloud_basins_differ",
                                 "the attractors of the %d basins do not match bijectively between the passes to 1e-6 bohr", (int)nb);
                rc = AIM_ERR_UNSUPPORTED;
            }
        }
        if (rc == AIM_OK) snprintf(r->same_basins_check, sizeof(r->same_basins_check), "the attractors of the %d basins agree between the passes to 1e-6 bohr", (int)nb);
    }
    if (rc == AIM_OK) {
        for (int32_t t = 0; t < n_threads; ++t) npts += (int64_t)st.b[t].len;
        const int64_t cap = o.max_pair_points > 0 ? o.max_pair_points : INT64_C(4000000);
        if (npts < 1) {
            aim_mciqa_refuse(r, AIM_ERR_RANGE, "mc_iqa_pair_cloud_empty", "the pair cloud has 0 points");
            rc = AIM_ERR_RANGE;
        } else if (npts > cap) {
            aim_mciqa_refuse(r, AIM_ERR_RANGE, "mc_iqa_pair_cloud_exceeds_cap", "the pair cloud has %lld points; the cap is %lld (loosen pair_flow_options)",
                             (long long)npts, (long long)cap);
            rc = AIM_ERR_RANGE;
        }
    }
    if (rc == AIM_OK) {
        cx = (double *)malloc((size_t)npts * 3u * sizeof(double));
        cw = (double *)malloc((size_t)npts * sizeof(double));
        cb = (int32_t *)malloc((size_t)npts * sizeof(int32_t));
        if (!cx || !cw || !cb) rc = AIM_ERR_NOMEM;
    }
    if (rc == AIM_OK) {
        int32_t inv_bk2[AIM_MCIQA_MAXB];
        for (int32_t b = 0; b < nb; ++b) inv_bk2[bk2_match[b]] = b;
        size_t pos = 0;
        for (int32_t t = 0; t < n_threads; ++t) {
            const size_t len = st.b[t].len;
            if (len == 0) continue;
            memcpy(cx + pos * 3u, st.b[t].xyz, len * 3u * sizeof(double));
            memcpy(cw + pos, st.b[t].w, len * sizeof(double));
            for (size_t i = 0; i < len; ++i) {
                const int32_t b2 = st.b[t].basin[i];
                cb[pos + i] = (b2 >= 0 && b2 < nb) ? inv_bk2[b2] : b2;
            }
            pos += len;
        }
        r->pair_cloud_points = npts;
    }
    aim_mciqa_store_free(&st);

    /* orbitals on the cloud */
    if (rc == AIM_OK) {
        size_t total = 0, max_scratch = 1;
        for (int32_t c = 0; c < nc; ++c) {
            total += (size_t)npts * (size_t)comps[c].n_orb;
            const size_t sc = aim_mciqa_orbital_scratch(&comps[c]);
            if (sc > max_scratch) max_scratch = sc;
        }
        if (total > (size_t)250000000u) {
            aim_mciqa_refuse(r, AIM_ERR_RANGE, "mc_iqa_pair_cloud_memory", "the orbital values of the pair cloud would take %zu doubles", total);
            rc = AIM_ERR_RANGE;
        }
        for (int32_t c = 0; c < nc && rc == AIM_OK; ++c) {
            comps[c].phi = (double *)malloc((size_t)npts * (size_t)comps[c].n_orb * sizeof(double));
            if (!comps[c].phi) rc = AIM_ERR_NOMEM;
        }
        if (rc == AIM_OK) {
            int32_t *perr = (int32_t *)calloc((size_t)n_threads, sizeof(int32_t));
            aim_mciqa_phi_job pj = {comps, nc, cx, perr, n_threads, max_scratch};
            if (perr) {
                aim_parallel_for(use_ctx, (aim_int)npts, aim_mciqa_phi_worker, &pj);
                for (int32_t t = 0; t < n_threads; ++t)
                    if (perr[t] != AIM_OK) rc = perr[t];
            } else rc = AIM_ERR_NOMEM;
            free(perr);
        }
    }
    /* the quadrature of the pair cloud against the particle counts: the scale of the error of every pair sum */
    if (rc == AIM_OK) {
        for (int32_t c = 0; c < nc; ++c) {
            double sum = 0.0, comp = 0.0;
            for (int64_t i = 0; i < npts; ++i) {
                const double *ph = comps[c].phi + (size_t)i * (size_t)comps[c].n_orb;
                double rho = 0.0;
                for (int32_t a = 0; a < comps[c].n_orb; ++a) rho += comps[c].occ[a] * ph[a] * ph[a];
                const double y = cw[i] * rho - comp;
                const double t = sum + y;
                comp = (t - sum) - y;
                sum = t;
            }
            r->pair_cloud_population_residual[c] = sum - comps[c].n_part;
        }
    }
    /* the basin of each classical charge: gradient ascent on Gamma_MC from the charge position */
    if (rc == AIM_OK) {
        for (int32_t k = 0; k < cl.n; ++k) {
            const int32_t who = aim_mciqa_classical_owner(mc, nb, bk1, cl.xyz + 3 * (size_t)k);
            if (who < 0 || who >= nb) {
                aim_mciqa_refuse(r, AIM_ERR_UNSUPPORTED, "mc_iqa_classical_basin_ambiguous",
                                 "classical charge %d does not ascend unambiguously to a Gamma_MC attractor", (int)k);
                rc = AIM_ERR_UNSUPPORTED;
                break;
            }
            cl.owner[k] = who;
        }
    }

    /* ---- the six-dimensional sums ---------------------------------------------------------------------------------- */
    const size_t nbb = (size_t)nb * (size_t)nb;
    if (rc == AIM_OK) {
        r->n_basins = nb;
        r->basins = (aim_legacy_mc_iqa_basin *)calloc((size_t)nb, sizeof(*r->basins));
        r->pairs = (aim_legacy_mc_iqa_pair *)calloc(nbb, sizeof(*r->pairs));
        r->sector_V_cl_ha = (double *)calloc((size_t)(ns > 0 ? ns : 1) * nbb, sizeof(double));
        r->sector_V_xc_ha = (double *)calloc((size_t)(ns > 0 ? ns : 1) * nbb, sizeof(double));
        if (!r->basins || !r->pairs || !r->sector_V_cl_ha || !r->sector_V_xc_ha) rc = AIM_ERR_NOMEM;
    }
    aim_mciqa_engine_opts eo;
    eo.order = o.multipole_order > 0 ? o.multipole_order : 5;
    eo.theta = o.opening_angle > 0.0 ? o.opening_angle : 0.6;
    eo.leaf = 48;
    eo.prune = 1e-11;
    r->pair_multipole_order = eo.order;
    r->pair_opening_angle = eo.theta;
    aim_mciqa_cloud cloud = {(aim_int)npts, nb, cx, cw, cb};
    for (int32_t s = 0; s < ns && rc == AIM_OK; ++s) {
        aim_mciqa_sector *S = &sectors[s];
        const aim_mciqa_comp *ck = &comps[S->k], *cm = &comps[S->l];
        const int32_t extra = (S->xc_kind == 1 || S->xc_kind == 2) ? S->n_mode : 0;
        const int32_t nm = 1 + extra;
        double **tg = (double **)calloc((size_t)nm, sizeof(double *));
        double **sr = (double **)calloc((size_t)nm, sizeof(double *));
        double *B = (double *)calloc((size_t)nm * nbb, sizeof(double));
        if (!tg || !sr || !B) rc = AIM_ERR_NOMEM;
        const size_t dk = (size_t)ck->n_orb * (size_t)ck->n_orb, dl = (size_t)cm->n_orb * (size_t)cm->n_orb;
        for (int32_t m = 0; m < nm && rc == AIM_OK; ++m) {
            tg[m] = (double *)malloc((size_t)npts * sizeof(double));
            sr[m] = (double *)malloc((size_t)npts * sizeof(double));
            if (!tg[m] || !sr[m]) { rc = AIM_ERR_NOMEM; break; }
            aim_mciqa_factor_on_cloud(ck, (aim_int)npts, cw, m == 0 ? S->u_cl : S->u + (size_t)(m - 1) * dk, 1.0, tg[m]);
            aim_mciqa_factor_on_cloud(cm, (aim_int)npts, cw, m == 0 ? S->v_cl : S->v + (size_t)(m - 1) * dl, 1.0, sr[m]);
        }
        if (rc == AIM_OK) {
            aim_mciqa_engine_stats es;
            rc = aim_mciqa_pair_sums(use_ctx, &cloud, nm, (const double *const *)tg, (const double *const *)sr, &eo, B, &es);
        }
        if (rc == AIM_OK) {
            double *Vc = r->sector_V_cl_ha + (size_t)s * nbb, *Vx = r->sector_V_xc_ha + (size_t)s * nbb;
            for (size_t z = 0; z < nbb; ++z) {
                double bx = 0.0;
                for (int32_t m = 1; m < nm; ++m) bx += B[(size_t)m * nbb + z];
                Vc[z] = S->coeff * B[z];
                switch (S->xc_kind) {
                case 1: Vx[z] = S->coeff * (bx - B[z]); break;
                case 2: Vx[z] = S->coeff * bx; break;
                case 3: Vx[z] = -S->coeff * B[z]; break;
                default: Vx[z] = 0.0; break;
                }
            }
        }
        if (tg) for (int32_t m = 0; m < nm; ++m) free(tg[m]);
        if (sr) for (int32_t m = 0; m < nm; ++m) free(sr[m]);
        free(tg); free(sr); free(B);
    }
    for (int32_t c = 0; c < nc; ++c) { free(comps[c].phi); comps[c].phi = NULL; }

    /* ---- assembly ---------------------------------------------------------------------------------------------------- */
    if (rc == AIM_OK) {
        const size_t stride = (size_t)(3 + cl.n);
        double *tot = (double *)calloc(ob.per_basin * (size_t)nb, sizeof(double));
        if (!tot) rc = AIM_ERR_NOMEM;
        for (int32_t t = 0; t < n_threads && rc == AIM_OK; ++t)
            for (int32_t b = 0; b < nb; ++b)
                for (size_t z = 0; z < ob.per_basin; ++z) tot[(size_t)b * ob.per_basin + z] += ob.acc[((size_t)t * (size_t)nb_cap + (size_t)b) * ob.per_basin + z];
        for (int32_t b = 0; rc == AIM_OK && b < nb; ++b) {
            aim_legacy_mc_iqa_basin *B = &r->basins[b];
            B->basin_index = b;
            B->atom_index = bk1[b].atom_index;
            B->converged = (bk1[b].converged && bk2[bk2_match[b]].converged) ? 1 : 0;
            memcpy(B->attractor_xyz, bk1[b].attractor_xyz, sizeof(B->attractor_xyz));
            B->E_bie_supplied_ha = NAN;
            for (int32_t c = 0; c < nc; ++c) {
                const double *a = tot + (size_t)b * ob.per_basin + (size_t)c * stride;
                B->N[c] = a[0];
                B->T_gradient[c] = a[1];
                B->T_laplacian[c] = a[2];
                B->T_form_difference[c] = a[1] - a[2];
                B->T_laplacian_sum_ha += a[2];
                B->T_gradient_sum_ha += a[1];
            }
            B->T_sum_rule_residual_ha = B->T_gradient_sum_ha - B->T_laplacian_sum_ha;
            if (!(fabs(B->T_sum_rule_residual_ha) <= r->T_sum_rule_max_abs_residual_ha)) r->T_sum_rule_max_abs_residual_ha = fabs(B->T_sum_rule_residual_ha);
            if (b == 0) r->T_sum_rule_max_abs_residual_ha = fabs(B->T_sum_rule_residual_ha);
        }
        for (int32_t p = 0; rc == AIM_OK && p < nb; ++p) {
            for (int32_t q = 0; q < nb; ++q) {
                aim_legacy_mc_iqa_pair *P = &r->pairs[(size_t)p * (size_t)nb + (size_t)q];
                P->p = p;
                P->q = q;
                double vext = 0.0, vnn = 0.0;
                for (int32_t k = 0; k < cl.n; ++k) {
                    if (cl.owner[k] == q) {
                        for (int32_t c = 0; c < nc; ++c)
                            vext += comps[c].charge * cl.z[k] * tot[(size_t)p * ob.per_basin + (size_t)c * stride + 3u + (size_t)k];
                    }
                    if (cl.owner[k] != p) continue;
                    for (int32_t m = 0; m < cl.n; ++m) {
                        if (m == k || cl.owner[m] != q) continue;
                        const double dx = cl.xyz[3 * (size_t)k] - cl.xyz[3 * (size_t)m], dy = cl.xyz[3 * (size_t)k + 1] - cl.xyz[3 * (size_t)m + 1],
                                     dz = cl.xyz[3 * (size_t)k + 2] - cl.xyz[3 * (size_t)m + 2];
                        vnn += 0.5 * cl.z[k] * cl.z[m] / sqrt(dx * dx + dy * dy + dz * dz);
                    }
                }
                P->V_ext_ha = vext;
                P->V_nuclear_ha = vnn;
                for (int32_t s = 0; s < ns; ++s) {
                    const double vc_pq = r->sector_V_cl_ha[(size_t)s * nbb + (size_t)p * (size_t)nb + (size_t)q];
                    const double vx_pq = r->sector_V_xc_ha[(size_t)s * nbb + (size_t)p * (size_t)nb + (size_t)q];
                    if (sectors[s].k == sectors[s].l) {
                        P->V_cl_intra_component_ha += vc_pq;
                        P->V_xc_intra_component_ha += vx_pq;
                    } else {
                        const double vc_qp = r->sector_V_cl_ha[(size_t)s * nbb + (size_t)q * (size_t)nb + (size_t)p];
                        const double vx_qp = r->sector_V_xc_ha[(size_t)s * nbb + (size_t)q * (size_t)nb + (size_t)p];
                        P->V_cl_inter_component_ha += 0.5 * (vc_pq + vc_qp);
                        P->V_xc_inter_component_ha += 0.5 * (vx_pq + vx_qp);
                    }
                }
                P->V_elec_ha = P->V_ext_ha + P->V_nuclear_ha + P->V_cl_intra_component_ha + P->V_cl_inter_component_ha;
                P->V_xc_ha = P->V_xc_intra_component_ha + P->V_xc_inter_component_ha;
                P->E_inter_ha = P->V_elec_ha + P->V_xc_ha;
                P->E_inter_symmetric_ha = NAN;
            }
        }
        double e_intra_sum = 0.0, e_inter_sum = 0.0;
        for (int32_t p = 0; rc == AIM_OK && p < nb; ++p) {
            aim_legacy_mc_iqa_basin *B = &r->basins[p];
            const aim_legacy_mc_iqa_pair *D = &r->pairs[(size_t)p * (size_t)nb + (size_t)p];
            B->V_ext_intra_ha = D->V_ext_ha;
            B->V_nuclear_intra_ha = D->V_nuclear_ha;
            B->V_cl_intra_component_ha = D->V_cl_intra_component_ha;
            B->V_cl_inter_component_ha = D->V_cl_inter_component_ha;
            B->V_xc_intra_component_ha = D->V_xc_intra_component_ha;
            B->V_xc_inter_component_ha = D->V_xc_inter_component_ha;
            B->E_intra_ha = B->T_laplacian_sum_ha + D->E_inter_ha;
            B->E_intra_gradient_form_ha = B->T_gradient_sum_ha + D->E_inter_ha;
            double row = 0.0, half = 0.0;
            for (int32_t q = 0; q < nb; ++q) {
                if (q == p) continue;
                const aim_legacy_mc_iqa_pair *pq = &r->pairs[(size_t)p * (size_t)nb + (size_t)q];
                aim_legacy_mc_iqa_pair *pqw = &r->pairs[(size_t)p * (size_t)nb + (size_t)q];
                const aim_legacy_mc_iqa_pair *qp = &r->pairs[(size_t)q * (size_t)nb + (size_t)p];
                pqw->E_inter_symmetric_ha = pq->E_inter_ha + qp->E_inter_ha;
                row += pq->E_inter_ha;
                half += 0.5 * (pq->E_inter_ha + qp->E_inter_ha);
            }
            B->E_inter_row_ha = row;
            B->E_effective_ha = B->E_intra_ha + half;
            e_intra_sum += B->E_intra_ha;
            e_inter_sum += row;
        }
        if (rc == AIM_OK) {
            r->E_total_ha = e_intra_sum + e_inter_sum;
            r->E_total_effective_ha = 0.0;
            for (int32_t p = 0; p < nb; ++p) {
                aim_legacy_mc_iqa_basin *B = &r->basins[p];
                B->E_bie_ha = B->E_bie_error_ha = B->E_effective_minus_bie_ha = NAN;
                B->bie_basin_index = -1;
                B->E_effective_minus_bie_supplied_ha = NAN;
                if (o.n_bie == nb && o.bie_energy_ha) {
                    B->E_bie_supplied_ha = o.bie_energy_ha[p];
                    B->E_effective_minus_bie_supplied_ha = B->E_effective_ha - o.bie_energy_ha[p];
                    snprintf(r->bie_supplied_source, sizeof(r->bie_supplied_source), "canonical basin interaction energies of the same basins, supplied by the caller");
                }
                r->E_total_effective_ha += B->E_effective_ha;
            }
        }
        free(tot);
    }

    /* ---- the canonical basin interaction energies of the same basins ------------------------------------------------ */
    if (rc == AIM_OK) aim_mciqa_canonical_bie(use_ctx, mc, &o, r, nb, bk1, o.n_classical > 0 && o.classical_charge && o.classical_xyz);

    /* ---- components, sectors and the analytic references ---------------------------------------------------------- */
    if (rc == AIM_OK) {
        double ref_one_body = 0.0, cloud_one_body = 0.0;
        int ref_ok = 1;
        for (int32_t c = 0; c < nc; ++c) {
            aim_legacy_mc_iqa_component *C = &r->components[c];
            aim_mciqa_copy_text(C->symbol, sizeof(C->symbol), comps[c].symbol);
            aim_mciqa_copy_text(C->role, sizeof(C->role), comps[c].is_electron ? "electron" : "quantum_species");
            C->mass_me = comps[c].mass;
            C->charge = comps[c].charge;
            C->n_particles = comps[c].n_part;
            C->statistics_declared = comps[c].stat;
            for (int32_t b = 0; b < nb; ++b) {
                C->N_sum += r->basins[b].N[c];
                C->T_laplacian_sum_ha += r->basins[b].T_laplacian[c];
                C->T_gradient_sum_ha += r->basins[b].T_gradient[c];
            }
            r->population_residual[c] = C->N_sum - comps[c].n_part;
            if (comps[c].n_part <= 1.0 + 1e-9) {
                snprintf(C->statistics_used, sizeof(C->statistics_used),
                         "%s as declared; one particle: no same-component pair, rho_xc = -rho rho", aim_mciqa_stat_name(comps[c].stat));
            } else if (comps[c].is_electron && aim_mciqa_electron_is_determinant(comps[c].ew)) {
                snprintf(C->statistics_used, sizeof(C->statistics_used),
                         "FERMION as declared; exchange of the occupied orbitals of one determinant (spin from the orbital labels)");
            } else {
                snprintf(C->statistics_used, sizeof(C->statistics_used), "%s as declared", aim_mciqa_stat_name(comps[c].stat));
            }
            C->T_reference_ha = aim_mciqa_reference_kinetic(use_ctx, &comps[c]);
            const double vref = aim_mciqa_reference_external(&comps[c], cl.n, cl.z, cl.xyz);
            if (!isfinite(C->T_reference_ha) || !isfinite(vref)) ref_ok = 0;
            else ref_one_body += C->T_reference_ha + vref;
        }
        for (int32_t p = 0; p < nb; ++p)
            for (int32_t q = 0; q < nb; ++q) {
                const aim_legacy_mc_iqa_pair *P = &r->pairs[(size_t)p * (size_t)nb + (size_t)q];
                cloud_one_body += P->V_ext_ha;
            }
        for (int32_t b = 0; b < nb; ++b) cloud_one_body += r->basins[b].T_laplacian_sum_ha;
        double vnn_ref = 0.0;
        for (int32_t k = 0; k < cl.n; ++k)
            for (int32_t m = k + 1; m < cl.n; ++m) {
                const double dx = cl.xyz[3 * (size_t)k] - cl.xyz[3 * (size_t)m], dy = cl.xyz[3 * (size_t)k + 1] - cl.xyz[3 * (size_t)m + 1],
                             dz = cl.xyz[3 * (size_t)k + 2] - cl.xyz[3 * (size_t)m + 2];
                vnn_ref += cl.z[k] * cl.z[m] / sqrt(dx * dx + dy * dy + dz * dz);
            }
        double pair_ref = 0.0, pair_cloud = 0.0;
        for (int32_t s = 0; s < ns; ++s) {
            aim_legacy_mc_iqa_sector *Sr = &r->sectors[s];
            aim_mciqa_sector *S = &sectors[s];
            Sr->k = S->k;
            Sr->l = S->l;
            Sr->pair_source = S->source;
            aim_mciqa_copy_text(Sr->label, sizeof(Sr->label), S->label);
            for (size_t z = 0; z < nbb; ++z) {
                Sr->V_cl_ha += r->sector_V_cl_ha[(size_t)s * nbb + z];
                Sr->V_xc_ha += r->sector_V_xc_ha[(size_t)s * nbb + z];
            }
            double ref = NAN;
            const aim_mciqa_comp *ck = &comps[S->k], *cm = &comps[S->l];
            if (S->source == AIM_LEGACY_MC_IQA_PAIR_ZERO_BY_COUNT) ref = 0.0;
            else if (S->source == AIM_LEGACY_MC_IQA_PAIR_EXACT_TENSOR) ref = S->coeff * aim_mciqa_reference_pair(use_ctx, ck, cm, S->n_mode, S->u, S->v);
            else if (S->source == AIM_LEGACY_MC_IQA_PAIR_HARTREE_PRODUCT) ref = S->coeff * aim_mciqa_reference_pair(use_ctx, ck, cm, 1, S->u_cl, S->v_cl);
            else if (S->source == AIM_LEGACY_MC_IQA_PAIR_DETERMINANT)
                ref = S->coeff * (aim_mciqa_reference_pair(use_ctx, ck, cm, 1, S->u_cl, S->v_cl) + aim_mciqa_reference_pair(use_ctx, ck, cm, S->n_mode, S->u, S->v));
            Sr->V_reference_ha = ref;
            if (!isfinite(ref)) ref_ok = 0;
            else pair_ref += ref;
            pair_cloud += Sr->V_cl_ha + Sr->V_xc_ha;
        }
        if (ref_ok) {
            r->one_body_closure_residual_ha = cloud_one_body - ref_one_body;
            r->pair_closure_residual_ha = pair_cloud - pair_ref;
            r->E_reference_analytic_ha = ref_one_body + vnn_ref + pair_ref;
        }
        if (o.has_reference_energy) {
            r->E_reference_ha = o.reference_energy_ha;
            snprintf(r->reference_source, sizeof(r->reference_source), "supplied by the caller (the energy of the state in the host's or the caller's own evaluation)");
        } else if (isfinite(r->E_reference_analytic_ha)) {
            r->E_reference_ha = r->E_reference_analytic_ha;
            snprintf(r->reference_source, sizeof(r->reference_source), "analytic molecular sum of the one-body and pair integrals of the state (no basins)");
        } else {
            snprintf(r->reference_source, sizeof(r->reference_source), "unavailable");
        }
        r->closure_residual_ha = r->E_total_ha - r->E_reference_ha;
    }

    for (int32_t s = 0; s < ns; ++s) aim_mciqa_sector_free(&sectors[s]);
    free(sectors);
    aim_mciqa_comps_free(comps, nc);
    free(ob.acc);
    free(ob.err);
    free(cx); free(cw); free(cb);
    free(cl.z); free(cl.xyz); free(cl.owner);
    if (own_ctx) aim_ctx_destroy(own_ctx);
    if (rc != AIM_OK) {
        if (r->refusal_code[0] == '\0') aim_mciqa_refuse(r, rc, "mc_iqa_failed", "the comparator failed with status %d", (int)rc);
        return rc;
    }
    int32_t any_unconverged = (flow_rc == AIM_ERR_CONVERGE || pair_flow_rc == AIM_ERR_CONVERGE);
    if (r->basins) {
        for (int32_t b = 0; b < r->n_basins; ++b)
            if (!r->basins[b].converged) any_unconverged = 1;
    }
    if (any_unconverged) {
        r->closure_residual_ha = NAN;
        r->one_body_closure_residual_ha = NAN;
        r->pair_closure_residual_ha = NAN;
        r->status = AIM_ERR_CONVERGE;
    } else {
        r->status = AIM_OK;
    }
    return r->status;
}

/* ------------------------------------------------------------------------------------------------------------------ *
 * JSON and AIM-H5 tables
 * ------------------------------------------------------------------------------------------------------------------ */

static void aim_mciqa_json_str(FILE *fp, const char *s)
{
    fputc('"', fp);
    for (const unsigned char *p = (const unsigned char *)(s ? s : ""); *p; ++p) {
        if (*p == '"' || *p == '\\') { fputc('\\', fp); fputc((int)*p, fp); }
        else if (*p == '\n') fputs("\\n", fp);
        else if (*p == '\t') fputs("\\t", fp);
        else if (*p < 0x20) fprintf(fp, "\\u%04x", (unsigned)*p);
        else fputc((int)*p, fp);
    }
    fputc('"', fp);
}

static void aim_mciqa_json_num(FILE *fp, double v)
{
    if (isfinite(v)) fprintf(fp, "%.17g", v);
    else fputs("null", fp);
}

static void aim_mciqa_json_field(FILE *fp, const char *name, double v, int last)
{
    fprintf(fp, "\"%s\": ", name);
    aim_mciqa_json_num(fp, v);
    fputs(last ? "" : ", ", fp);
}

static void aim_mciqa_json_array(FILE *fp, const char *name, const double *v, int32_t n, int last)
{
    fprintf(fp, "\"%s\": [", name);
    for (int32_t i = 0; i < n; ++i) {
        if (i) fputs(", ", fp);
        aim_mciqa_json_num(fp, v[i]);
    }
    fputs(last ? "]" : "], ", fp);
}

int32_t aim_legacy_mc_iqa_write_json(int32_t legacy_opt_in, const char *json_path, const aim_legacy_mc_iqa_result *r)
{
    if (!legacy_opt_in) return AIM_ERR_LEGACY_WALLED;
    if (!json_path || !*json_path || !r) return AIM_ERR_ARG;
    FILE *fp = fopen(json_path, "wb");
    if (!fp) return AIM_ERR_IO;
    const int32_t nb = r->n_basins, nc = r->n_components, ns = r->n_sectors;
    const size_t nbb = (size_t)(nb > 0 ? nb : 0) * (size_t)(nb > 0 ? nb : 0);
    fputs("{\n  \"schema\": \"aim.legacy.shahbazian_mc_iqa.v1\",\n", fp);
    fputs("  \"comparator\": \"Shahbazian MC-IQA, walled-off literature comparator (AIM_ENABLE_LEGACY_LITERATURE)\",\n", fp);
    fputs("  \"citation\": \"S. Shahbazian, arXiv:2611.23159 (2026, preprint), Section 3.3, Eqs. 13-18 (the multicomponent topological analysis, its energy partition MC-IQA)\",\n", fp);
    fputs("  \"units\": \"hartree and bohr; Gaussian atomic units\",\n", fp);
    fprintf(fp, "  \"status\": %d,\n  \"refusal_code\": ", (int)r->status);
    aim_mciqa_json_str(fp, r->refusal_code);
    fputs(",\n  \"refusal_reason\": ", fp);
    aim_mciqa_json_str(fp, r->refusal_reason);
    fputs(",\n  \"provenance\": {\"source_program\": ", fp);
    aim_mciqa_json_str(fp, r->provenance_program);
    fputs(", \"method\": ", fp);
    aim_mciqa_json_str(fp, r->provenance_method);
    fputs(", \"state_file\": ", fp);
    aim_mciqa_json_str(fp, r->provenance_file);
    fputs(", \"file_sha256\": ", fp);
    aim_mciqa_json_str(fp, r->provenance_sha256);
    fputs("},\n  \"state\": {\"selector\": ", fp);
    aim_mciqa_json_str(fp, r->selector);
    fputs(", \"frame\": ", fp);
    aim_mciqa_json_str(fp, r->frame);
    fputs(", \"partition_space\": ", fp);
    aim_mciqa_json_str(fp, r->partition_space);
    fputs(", \"bie_partition\": ", fp);
    aim_mciqa_json_str(fp, r->bie_partition);
    fputs(", \"bie_source\": ", fp);
    aim_mciqa_json_str(fp, r->bie_source);
    fputs(", \"bie_status_code\": ", fp);
    aim_mciqa_json_str(fp, r->bie_status_code);
    fputs(", \"bie_supplied_source\": ", fp);
    aim_mciqa_json_str(fp, r->bie_supplied_source);
    fputs(", \"same_basins_check\": ", fp);
    aim_mciqa_json_str(fp, r->same_basins_check);
    fprintf(fp, ", \"n_basins\": %d, \"n_components\": %d, \"n_sectors\": %d, \"n_classical_charges\": %d", (int)nb, (int)nc, (int)ns, (int)r->n_classical);
    fprintf(fp, ", \"pair_cloud_points\": %lld, \"pair_multipole_order\": %d, ", (long long)r->pair_cloud_points, (int)r->pair_multipole_order);
    aim_mciqa_json_field(fp, "pair_opening_angle", r->pair_opening_angle, 0);
    aim_mciqa_json_field(fp, "pair_flow_population_tolerance", r->pair_flow_population_tolerance, 1);
    fputs("},\n  \"components\": [\n", fp);
    for (int32_t c = 0; c < nc; ++c) {
        const aim_legacy_mc_iqa_component *C = &r->components[c];
        fputs("    {\"symbol\": ", fp);
        aim_mciqa_json_str(fp, C->symbol);
        fputs(", \"role\": ", fp);
        aim_mciqa_json_str(fp, C->role);
        fputs(", ", fp);
        aim_mciqa_json_field(fp, "mass_me", C->mass_me, 0);
        aim_mciqa_json_field(fp, "charge", C->charge, 0);
        aim_mciqa_json_field(fp, "n_particles", C->n_particles, 0);
        fputs("\"statistics_declared\": ", fp);
        aim_mciqa_json_str(fp, aim_mciqa_stat_name(C->statistics_declared));
        fputs(", \"statistics_used\": ", fp);
        aim_mciqa_json_str(fp, C->statistics_used);
        fputs(", ", fp);
        aim_mciqa_json_field(fp, "N_sum", C->N_sum, 0);
        aim_mciqa_json_field(fp, "population_residual", r->population_residual[c], 0);
        aim_mciqa_json_field(fp, "pair_cloud_population_residual", r->pair_cloud_population_residual[c], 0);
        aim_mciqa_json_field(fp, "T_laplacian_sum_ha", C->T_laplacian_sum_ha, 0);
        aim_mciqa_json_field(fp, "T_gradient_sum_ha", C->T_gradient_sum_ha, 0);
        aim_mciqa_json_field(fp, "T_reference_ha", C->T_reference_ha, 1);
        fputs(c + 1 < nc ? "},\n" : "}\n", fp);
    }
    fputs("  ],\n  \"sectors\": [\n", fp);
    for (int32_t s = 0; s < ns; ++s) {
        const aim_legacy_mc_iqa_sector *S = &r->sectors[s];
        static const char *const src[] = {"none", "zero_by_count", "exact_tensor", "declared_hartree_product", "determinant_exchange"};
        fprintf(fp, "    {\"label\": ");
        aim_mciqa_json_str(fp, S->label);
        fprintf(fp, ", \"component_k\": %d, \"component_l\": %d, \"kind\": \"%s\", \"pair_source\": \"%s\", ", (int)S->k, (int)S->l,
                S->k == S->l ? "intra_component" : "inter_component", (S->pair_source >= 0 && S->pair_source <= 4) ? src[S->pair_source] : "unknown");
        aim_mciqa_json_field(fp, "V_cl_ha", S->V_cl_ha, 0);
        aim_mciqa_json_field(fp, "V_xc_ha", S->V_xc_ha, 0);
        aim_mciqa_json_field(fp, "V_reference_ha", S->V_reference_ha, 1);
        fputs(s + 1 < ns ? "},\n" : "}\n", fp);
    }
    fputs("  ],\n  \"basins\": [\n", fp);
    for (int32_t b = 0; b < nb; ++b) {
        const aim_legacy_mc_iqa_basin *B = &r->basins[b];
        fprintf(fp, "    {\"basin_index\": %d, \"atom_index\": %d, \"converged\": %d, ", (int)B->basin_index, (int)B->atom_index, (int)B->converged);
        aim_mciqa_json_array(fp, "attractor_xyz_bohr", B->attractor_xyz, 3, 0);
        aim_mciqa_json_array(fp, "N", B->N, nc, 0);
        aim_mciqa_json_array(fp, "T_laplacian_ha", B->T_laplacian, nc, 0);
        aim_mciqa_json_array(fp, "T_gradient_ha", B->T_gradient, nc, 0);
        aim_mciqa_json_array(fp, "T_form_difference_ha", B->T_form_difference, nc, 0);
        aim_mciqa_json_field(fp, "T_laplacian_sum_ha", B->T_laplacian_sum_ha, 0);
        aim_mciqa_json_field(fp, "T_gradient_sum_ha", B->T_gradient_sum_ha, 0);
        aim_mciqa_json_field(fp, "T_sum_rule_residual_ha", B->T_sum_rule_residual_ha, 0);
        aim_mciqa_json_field(fp, "V_ext_intra_ha", B->V_ext_intra_ha, 0);
        aim_mciqa_json_field(fp, "V_nuclear_intra_ha", B->V_nuclear_intra_ha, 0);
        aim_mciqa_json_field(fp, "V_cl_intra_component_ha", B->V_cl_intra_component_ha, 0);
        aim_mciqa_json_field(fp, "V_cl_inter_component_ha", B->V_cl_inter_component_ha, 0);
        aim_mciqa_json_field(fp, "V_xc_intra_component_ha", B->V_xc_intra_component_ha, 0);
        aim_mciqa_json_field(fp, "V_xc_inter_component_ha", B->V_xc_inter_component_ha, 0);
        aim_mciqa_json_field(fp, "E_intra_ha", B->E_intra_ha, 0);
        aim_mciqa_json_field(fp, "E_intra_gradient_form_ha", B->E_intra_gradient_form_ha, 0);
        aim_mciqa_json_field(fp, "E_inter_row_ha", B->E_inter_row_ha, 0);
        aim_mciqa_json_field(fp, "E_effective_ha", B->E_effective_ha, 0);
        aim_mciqa_json_field(fp, "E_bie_ha", B->E_bie_ha, 0);
        aim_mciqa_json_field(fp, "E_bie_error_ha", B->E_bie_error_ha, 0);
        aim_mciqa_json_field(fp, "bie_basin_index", (double)B->bie_basin_index, 0);
        aim_mciqa_json_field(fp, "E_effective_minus_bie_ha", B->E_effective_minus_bie_ha, 0);
        aim_mciqa_json_field(fp, "E_bie_supplied_ha", B->E_bie_supplied_ha, 0);
        aim_mciqa_json_field(fp, "E_effective_minus_bie_supplied_ha", B->E_effective_minus_bie_supplied_ha, 1);
        fputs(b + 1 < nb ? "},\n" : "}\n", fp);
    }
    fputs("  ],\n  \"basin_pairs\": [\n", fp);
    for (int32_t p = 0; p < nb; ++p) {
        for (int32_t q = 0; q < nb; ++q) {
            const aim_legacy_mc_iqa_pair *P = &r->pairs[(size_t)p * (size_t)nb + (size_t)q];
            fprintf(fp, "    {\"p\": %d, \"q\": %d, \"same_basin\": %s, ", (int)p, (int)q, p == q ? "true" : "false");
            aim_mciqa_json_field(fp, "V_ext_ha", P->V_ext_ha, 0);
            aim_mciqa_json_field(fp, "V_nuclear_ha", P->V_nuclear_ha, 0);
            aim_mciqa_json_field(fp, "V_cl_intra_component_ha", P->V_cl_intra_component_ha, 0);
            aim_mciqa_json_field(fp, "V_cl_inter_component_ha", P->V_cl_inter_component_ha, 0);
            aim_mciqa_json_field(fp, "V_xc_intra_component_ha", P->V_xc_intra_component_ha, 0);
            aim_mciqa_json_field(fp, "V_xc_inter_component_ha", P->V_xc_inter_component_ha, 0);
            aim_mciqa_json_field(fp, "V_elec_ha", P->V_elec_ha, 0);
            aim_mciqa_json_field(fp, "V_xc_ha", P->V_xc_ha, 0);
            aim_mciqa_json_field(fp, "E_inter_ha", P->E_inter_ha, 0);
            aim_mciqa_json_field(fp, "E_inter_symmetric_ha", P->E_inter_symmetric_ha, 0);
            fputs("\"sector_V_cl_ha\": [", fp);
            for (int32_t s = 0; s < ns; ++s) {
                if (s) fputs(", ", fp);
                aim_mciqa_json_num(fp, r->sector_V_cl_ha[(size_t)s * nbb + (size_t)p * (size_t)nb + (size_t)q]);
            }
            fputs("], \"sector_V_xc_ha\": [", fp);
            for (int32_t s = 0; s < ns; ++s) {
                if (s) fputs(", ", fp);
                aim_mciqa_json_num(fp, r->sector_V_xc_ha[(size_t)s * nbb + (size_t)p * (size_t)nb + (size_t)q]);
            }
            fputs((p + 1 == nb && q + 1 == nb) ? "]}\n" : "]},\n", fp);
        }
    }
    fputs("  ],\n  \"closure\": {", fp);
    aim_mciqa_json_field(fp, "E_total_ha", r->E_total_ha, 0);
    aim_mciqa_json_field(fp, "E_total_effective_ha", r->E_total_effective_ha, 0);
    aim_mciqa_json_field(fp, "E_reference_ha", r->E_reference_ha, 0);
    aim_mciqa_json_field(fp, "E_reference_analytic_ha", r->E_reference_analytic_ha, 0);
    fputs("\"reference_source\": ", fp);
    aim_mciqa_json_str(fp, r->reference_source);
    fputs(", ", fp);
    aim_mciqa_json_field(fp, "closure_residual_ha", r->closure_residual_ha, 0);
    aim_mciqa_json_field(fp, "one_body_closure_residual_ha", r->one_body_closure_residual_ha, 0);
    aim_mciqa_json_field(fp, "pair_closure_residual_ha", r->pair_closure_residual_ha, 0);
    aim_mciqa_json_field(fp, "E_bie_total_ha", r->E_bie_total_ha, 0);
    aim_mciqa_json_field(fp, "bie_reference_ha", r->bie_reference_ha, 0);
    aim_mciqa_json_field(fp, "bie_closure_residual_ha", r->bie_closure_residual_ha, 0);
    aim_mciqa_json_field(fp, "bie_estimate_ha", r->bie_estimate_ha, 0);
    aim_mciqa_json_field(fp, "bie_n_unconverged", (double)r->bie_n_unconverged, 0);
    aim_mciqa_json_field(fp, "bie_sum_difference_ha", r->bie_sum_difference_ha, 0);
    aim_mciqa_json_field(fp, "T_sum_rule_max_abs_residual_ha", r->T_sum_rule_max_abs_residual_ha, 1);
    fputs("}\n}\n", fp);
    const int bad = ferror(fp);
    if (fclose(fp) != 0 || bad) return AIM_ERR_IO;
    return AIM_OK;
}

#ifdef AIM_HAVE_HDF5
static int aim_mciqa_h5_arr(hid_t g, const char *name, int rank, hsize_t d0, hsize_t d1, hsize_t d2, const double *buf)
{
    hsize_t dims[3] = {d0, d1, d2};
    if (d0 == 0 || (rank > 1 && d1 == 0) || (rank > 2 && d2 == 0)) return 1;
    return aim_h5_h5_replace_f64_arr(g, name, rank, dims, buf);
}
#endif

int32_t aim_legacy_write_mc_iqa_h5(int32_t legacy_opt_in, const char *h5_path, const aim_legacy_mc_iqa_result *r)
{
    if (!legacy_opt_in) return AIM_ERR_LEGACY_WALLED;
    if (!h5_path || !*h5_path || !r || r->n_basins <= 0 || !r->basins || !r->pairs) return AIM_ERR_ARG;
#ifndef AIM_HAVE_HDF5
    return AIM_ERR_UNSUPPORTED;
#else
    const int32_t nb = r->n_basins, nc = r->n_components, ns = r->n_sectors;
    const size_t n = (size_t)nb, nbb = n * n;
    aim_h5_io_lock();
    H5E_auto2_t old_func = NULL;
    void *old_client = NULL;
    aim_h5_silence_h5_errors_begin(&old_func, &old_client);
    hid_t fid = -1, mol = -1;
    int close_mol = 0;
    int32_t wrc = AIM_OK;
    hid_t g_aim = aim_h5_open_mol_subgroup_rw_locked(h5_path, "aim", &fid, &mol, &close_mol, &wrc);
    if (g_aim < 0) {
        aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
        aim_h5_silence_h5_errors_end(old_func, old_client);
        aim_h5_io_unlock();
        return (wrc != AIM_OK) ? wrc : AIM_ERR_IO;
    }
    int ok = 1;
    hid_t g_leg = aim_h5_h5_ensure_group(g_aim, "legacy_literature");
    hid_t g = g_leg >= 0 ? aim_h5_h5_ensure_group(g_leg, "shahbazian_mc_iqa") : -1;
    if (g < 0) ok = 0;
    if (ok) {
        aim_h5_h5_replace_str_attr(g, "schema", "aim.legacy.shahbazian_mc_iqa.v1");
        aim_h5_h5_replace_str_attr(g, "citation", "S. Shahbazian, arXiv:2611.23159 (2026, preprint), Section 3.3, Eqs. 13-18");
        aim_h5_h5_replace_str_attr(g, "selector", r->selector);
        aim_h5_h5_replace_str_attr(g, "frame", r->frame);
        aim_h5_h5_replace_str_attr(g, "partition_space", r->partition_space);
        aim_h5_h5_replace_str_attr(g, "bie_partition", r->bie_partition);
        aim_h5_h5_replace_str_attr(g, "bie_source", r->bie_source);
        aim_h5_h5_replace_str_attr(g, "bie_status_code", r->bie_status_code);
        aim_h5_h5_replace_str_attr(g, "bie_supplied_source", r->bie_supplied_source);
        aim_h5_h5_replace_str_attr(g, "reference_source", r->reference_source);
        aim_h5_h5_replace_str_attr(g, "same_basins_check", r->same_basins_check);
        aim_h5_h5_replace_str_attr(g, "provenance_source_program", r->provenance_program);
        aim_h5_h5_replace_str_attr(g, "provenance_method", r->provenance_method);
        aim_h5_h5_replace_str_attr(g, "provenance_state_file", r->provenance_file);
        aim_h5_h5_replace_str_attr(g, "provenance_file_sha256", r->provenance_sha256);
        aim_h5_h5_replace_i32_scalar(g, "n_basins", nb);
        aim_h5_h5_replace_i32_scalar(g, "n_components", nc);
        aim_h5_h5_replace_i32_scalar(g, "n_sectors", ns);
        aim_h5_h5_replace_i32_scalar(g, "n_classical_charges", r->n_classical);
        aim_h5_h5_replace_i64_scalar(g, "pair_cloud_points", r->pair_cloud_points);
        aim_h5_h5_replace_f64_scalar(g, "E_total_ha", r->E_total_ha);
        aim_h5_h5_replace_f64_scalar(g, "E_total_effective_ha", r->E_total_effective_ha);
        aim_h5_h5_replace_f64_scalar(g, "E_reference_ha", r->E_reference_ha);
        aim_h5_h5_replace_f64_scalar(g, "E_reference_analytic_ha", r->E_reference_analytic_ha);
        aim_h5_h5_replace_f64_scalar(g, "closure_residual_ha", r->closure_residual_ha);
        aim_h5_h5_replace_f64_scalar(g, "one_body_closure_residual_ha", r->one_body_closure_residual_ha);
        aim_h5_h5_replace_f64_scalar(g, "pair_closure_residual_ha", r->pair_closure_residual_ha);
        aim_h5_h5_replace_f64_scalar(g, "E_bie_total_ha", r->E_bie_total_ha);
        aim_h5_h5_replace_f64_scalar(g, "bie_reference_ha", r->bie_reference_ha);
        aim_h5_h5_replace_f64_scalar(g, "bie_closure_residual_ha", r->bie_closure_residual_ha);
        aim_h5_h5_replace_f64_scalar(g, "bie_estimate_ha", r->bie_estimate_ha);
        aim_h5_h5_replace_f64_scalar(g, "bie_sum_difference_ha", r->bie_sum_difference_ha);
        aim_h5_h5_replace_f64_scalar(g, "T_sum_rule_max_abs_residual_ha", r->T_sum_rule_max_abs_residual_ha);
        /* per component */
        char *sym = (char *)calloc((size_t)(nc > 0 ? nc : 1), 32u);
        double *cm = (double *)calloc((size_t)(nc > 0 ? nc : 1) * 8u, sizeof(double));
        int32_t *cst = (int32_t *)calloc((size_t)(nc > 0 ? nc : 1), sizeof(int32_t));
        if (!sym || !cm || !cst) ok = 0;
        for (int32_t c = 0; ok && c < nc; ++c) {
            memcpy(sym + (size_t)c * 32u, r->components[c].symbol, 32u);
            cm[(size_t)c * 8u + 0] = r->components[c].mass_me;
            cm[(size_t)c * 8u + 1] = r->components[c].charge;
            cm[(size_t)c * 8u + 2] = r->components[c].n_particles;
            cm[(size_t)c * 8u + 3] = r->components[c].N_sum;
            cm[(size_t)c * 8u + 4] = r->components[c].T_laplacian_sum_ha;
            cm[(size_t)c * 8u + 5] = r->components[c].T_gradient_sum_ha;
            cm[(size_t)c * 8u + 6] = r->components[c].T_reference_ha;
            cm[(size_t)c * 8u + 7] = r->population_residual[c];
            cst[c] = r->components[c].statistics_declared;
        }
        if (ok && nc > 0) {
            aim_h5_h5_delete_if_exists(g, "component_symbol");
            ok = aim_h5_h5_replace_f64_arr(g, "component_numbers", 2, (hsize_t[2]){(hsize_t)nc, 8}, cm) &&
                 aim_h5_h5_put_str_arr(g, "component_symbol", (size_t)nc, 32u, sym) &&
                 aim_h5_h5_replace_i32_arr(g, "component_statistics_declared", 1, (hsize_t[1]){(hsize_t)nc}, cst);
            aim_h5_h5_replace_str_attr(g, "component_numbers_columns",
                                       "mass_me,charge,n_particles,N_sum,T_laplacian_sum_ha,T_gradient_sum_ha,T_reference_ha,population_residual");
        }
        free(sym); free(cm); free(cst);
        /* per basin */
        double *v = (double *)calloc(n * (size_t)(nc > 0 ? nc : 1), sizeof(double));
        double *a = (double *)calloc(n * 3u, sizeof(double));
        double *e[10];
        for (int k = 0; k < 10; ++k) e[k] = (double *)calloc(n, sizeof(double));
        if (!v || !a) ok = 0;
        for (int k = 0; k < 10; ++k) if (!e[k]) ok = 0;
        if (ok) {
            for (int32_t b = 0; b < nb; ++b) {
                const aim_legacy_mc_iqa_basin *B = &r->basins[b];
                for (int d = 0; d < 3; ++d) a[(size_t)b * 3u + (size_t)d] = B->attractor_xyz[d];
                e[0][b] = B->E_intra_ha; e[1][b] = B->E_effective_ha; e[2][b] = B->E_bie_ha; e[3][b] = B->E_effective_minus_bie_ha;
                e[4][b] = B->E_intra_gradient_form_ha; e[5][b] = B->E_inter_row_ha; e[6][b] = B->T_sum_rule_residual_ha; e[7][b] = B->E_bie_supplied_ha;
                e[8][b] = B->E_effective_minus_bie_supplied_ha; e[9][b] = B->E_bie_error_ha;
            }
            ok = aim_mciqa_h5_arr(g, "attractor_xyz_bohr", 2, (hsize_t)nb, 3, 0, a) && aim_mciqa_h5_arr(g, "E_intra_ha", 1, (hsize_t)nb, 0, 0, e[0]) &&
                 aim_mciqa_h5_arr(g, "E_effective_ha", 1, (hsize_t)nb, 0, 0, e[1]) && aim_mciqa_h5_arr(g, "E_bie_ha", 1, (hsize_t)nb, 0, 0, e[2]) &&
                 aim_mciqa_h5_arr(g, "E_effective_minus_bie_ha", 1, (hsize_t)nb, 0, 0, e[3]) &&
                 aim_mciqa_h5_arr(g, "E_intra_gradient_form_ha", 1, (hsize_t)nb, 0, 0, e[4]) &&
                 aim_mciqa_h5_arr(g, "E_inter_row_ha", 1, (hsize_t)nb, 0, 0, e[5]) &&
                 aim_mciqa_h5_arr(g, "T_sum_rule_residual_ha", 1, (hsize_t)nb, 0, 0, e[6]) &&
                 aim_mciqa_h5_arr(g, "E_bie_supplied_ha", 1, (hsize_t)nb, 0, 0, e[7]) &&
                 aim_mciqa_h5_arr(g, "E_effective_minus_bie_supplied_ha", 1, (hsize_t)nb, 0, 0, e[8]) &&
                 aim_mciqa_h5_arr(g, "E_bie_error_ha", 1, (hsize_t)nb, 0, 0, e[9]);
            const char *names[4] = {"N", "T_laplacian_ha", "T_gradient_ha", "T_form_difference_ha"};
            for (int w = 0; ok && w < 4; ++w) {
                for (int32_t b = 0; b < nb; ++b)
                    for (int32_t c = 0; c < nc; ++c) {
                        const aim_legacy_mc_iqa_basin *B = &r->basins[b];
                        v[(size_t)b * (size_t)nc + (size_t)c] = w == 0 ? B->N[c] : w == 1 ? B->T_laplacian[c] : w == 2 ? B->T_gradient[c] : B->T_form_difference[c];
                    }
                ok = aim_mciqa_h5_arr(g, names[w], 2, (hsize_t)nb, (hsize_t)nc, 0, v);
            }
            /* the same-basin sums by name, for the cards */
            double *s0 = e[0], *s1 = e[1], *s2 = e[2], *s3 = e[3], *s4 = e[4], *s5 = e[5];
            for (int32_t b = 0; b < nb; ++b) {
                const aim_legacy_mc_iqa_basin *B = &r->basins[b];
                s0[b] = B->V_ext_intra_ha; s1[b] = B->V_nuclear_intra_ha; s2[b] = B->V_cl_intra_component_ha; s3[b] = B->V_cl_inter_component_ha;
                s4[b] = B->V_xc_intra_component_ha; s5[b] = B->V_xc_inter_component_ha;
            }
            ok = ok && aim_mciqa_h5_arr(g, "V_ext_intra_ha", 1, (hsize_t)nb, 0, 0, s0) && aim_mciqa_h5_arr(g, "V_nuclear_intra_ha", 1, (hsize_t)nb, 0, 0, s1) &&
                 aim_mciqa_h5_arr(g, "V_cl_intra_component_ha", 1, (hsize_t)nb, 0, 0, s2) && aim_mciqa_h5_arr(g, "V_cl_inter_component_ha", 1, (hsize_t)nb, 0, 0, s3) &&
                 aim_mciqa_h5_arr(g, "V_xc_intra_component_ha", 1, (hsize_t)nb, 0, 0, s4) && aim_mciqa_h5_arr(g, "V_xc_inter_component_ha", 1, (hsize_t)nb, 0, 0, s5);
        }
        free(v); free(a);
        for (int k = 0; k < 10; ++k) free(e[k]);
        /* per ordered basin pair: matrices [nb][nb] */
        double *mat = (double *)calloc(nbb, sizeof(double));
        if (!mat) ok = 0;
        const char *mnames[10] = {"pair_V_ext_ha", "pair_V_nuclear_ha", "pair_V_cl_intra_component_ha", "pair_V_cl_inter_component_ha",
                                  "pair_V_xc_intra_component_ha", "pair_V_xc_inter_component_ha", "pair_V_elec_ha", "pair_V_xc_ha",
                                  "pair_E_inter_ha", "pair_E_inter_symmetric_ha"};
        for (int w = 0; ok && w < 10; ++w) {
            for (size_t z = 0; z < nbb; ++z) {
                const aim_legacy_mc_iqa_pair *P = &r->pairs[z];
                mat[z] = w == 0 ? P->V_ext_ha : w == 1 ? P->V_nuclear_ha : w == 2 ? P->V_cl_intra_component_ha : w == 3 ? P->V_cl_inter_component_ha :
                         w == 4 ? P->V_xc_intra_component_ha : w == 5 ? P->V_xc_inter_component_ha : w == 6 ? P->V_elec_ha : w == 7 ? P->V_xc_ha :
                         w == 8 ? P->E_inter_ha : P->E_inter_symmetric_ha;
            }
            ok = aim_mciqa_h5_arr(g, mnames[w], 2, (hsize_t)nb, (hsize_t)nb, 0, mat);
        }
        free(mat);
        /* per sector */
        if (ok && ns > 0) {
            ok = aim_mciqa_h5_arr(g, "sector_V_cl_ha", 3, (hsize_t)ns, (hsize_t)nb, (hsize_t)nb, r->sector_V_cl_ha) &&
                 aim_mciqa_h5_arr(g, "sector_V_xc_ha", 3, (hsize_t)ns, (hsize_t)nb, (hsize_t)nb, r->sector_V_xc_ha);
            char *lab = (char *)calloc((size_t)ns, 96u);
            int32_t *kl = (int32_t *)calloc((size_t)ns * 3u, sizeof(int32_t));
            double *sv = (double *)calloc((size_t)ns * 3u, sizeof(double));
            if (!lab || !kl || !sv) ok = 0;
            for (int32_t s = 0; ok && s < ns; ++s) {
                memcpy(lab + (size_t)s * 96u, r->sectors[s].label, 96u);
                kl[3 * (size_t)s] = r->sectors[s].k; kl[3 * (size_t)s + 1] = r->sectors[s].l; kl[3 * (size_t)s + 2] = r->sectors[s].pair_source;
                sv[3 * (size_t)s] = r->sectors[s].V_cl_ha; sv[3 * (size_t)s + 1] = r->sectors[s].V_xc_ha; sv[3 * (size_t)s + 2] = r->sectors[s].V_reference_ha;
            }
            if (ok) {
                aim_h5_h5_delete_if_exists(g, "sector_label");
                ok = aim_h5_h5_put_str_arr(g, "sector_label", (size_t)ns, 96u, lab) &&
                     aim_h5_h5_replace_i32_arr(g, "sector_k_l_pair_source", 2, (hsize_t[2]){(hsize_t)ns, 3}, kl) &&
                     aim_h5_h5_replace_f64_arr(g, "sector_V_cl_V_xc_V_reference_ha", 2, (hsize_t[2]){(hsize_t)ns, 3}, sv);
            }
            free(lab); free(kl); free(sv);
        }
    }
    if (g >= 0) H5Gclose(g);
    if (g_leg >= 0) H5Gclose(g_leg);
    aim_h5_close_mol_handles(fid, mol, close_mol, g_aim);
    aim_h5_silence_h5_errors_end(old_func, old_client);
    aim_h5_io_unlock();
    return ok ? AIM_OK : AIM_ERR_IO;
#endif
}

#else

typedef int aim_legacy_mc_iqa_disabled_tu_anchor;

#endif /* AIM_ENABLE_LEGACY_LITERATURE */
