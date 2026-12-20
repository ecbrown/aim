/*
 * aim_provider_libcint.c — optional external integral provider backed by libcint (Apache-2.0, not part of this
 * repository and never linked into libaim). Built only with -DAIM_ENABLE_LIBCINT_PROVIDER=ON, as a shared library
 * that a caller loads explicitly with aim_ints_provider_load.
 *
 * libcint is asked for contracted Cartesian shells only; the solid-harmonic or other combination of each function is
 * taken from the weights of the AIM.h contract, so ordering and normalisation are those of the internal engine.
 *
 * Copyright (C) 2026 Eric C. Brown
 * SPDX-License-Identifier: MIT
 */

#include "aim.h"

#include <cint.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* This helper is not declared consistently by installed libcint headers. */
extern double CINTcommon_fac_sp(FINT l);
extern CACHE_SIZE_T int1e_ovlp_cart(double *, FINT *, FINT *, FINT *, FINT, FINT *, FINT, double *, CINTOpt *, double *);
extern CACHE_SIZE_T int1e_kin_cart(double *, FINT *, FINT *, FINT *, FINT, FINT *, FINT, double *, CINTOpt *, double *);
extern CACHE_SIZE_T int1e_nuc_cart(double *, FINT *, FINT *, FINT *, FINT, FINT *, FINT, double *, CINTOpt *, double *);
extern CACHE_SIZE_T int2e_cart(double *, FINT *, FINT *, FINT *, FINT, FINT *, FINT, double *, CINTOpt *, double *);
extern void int2e_optimizer(CINTOpt **, FINT *, FINT, FINT *, FINT, double *);

#define PC_MAXFUNC 64
#define PC_MAXCART 45 /* l = 8 */

/* One of our shells: functions that share a contraction vector (up to scale) form one libcint shell */
typedef struct pc_shell {
    int32_t l, nfunc, ncart, nsub;
    int32_t first;               /* first libcint shell */
    int32_t sub[PC_MAXFUNC];     /* libcint shell (relative) of each function */
    double *m;                   /* [nfunc * ncart] Cartesian combination of each function */
} pc_shell;

typedef struct pc_state {
    int32_t  nsh;
    FINT     natm, nbas;
    FINT    *atm, *bas;
    double  *env;
    CINTOpt *opt;
    pc_shell *sh;
} pc_state;

static void pc_destroy(void *state)
{
    pc_state *st = (pc_state *)state;
    if (!st) return;
    if (st->sh) {
        for (int32_t i = 0; i < st->nsh; ++i) free(st->sh[i].m);
    }
    if (st->opt) CINTdel_optimizer(&st->opt);
    free(st->sh);
    free(st->atm);
    free(st->bas);
    free(st->env);
    free(st);
}

static void *pc_create(int32_t n_shells, const aim_ints_shell_view *view, int32_t n_atoms, const double *Z,
                       const double *xyz, int32_t *status)
{
    pc_state *st = (pc_state *)calloc(1, sizeof(pc_state));
    int32_t rc = AIM_ERR_NOMEM;
    size_t max_sub = 0, max_env = PTR_ENV_START + 4 * (size_t)n_atoms;
    if (!st) goto fail;
    st->nsh = n_shells;
    for (int32_t i = 0; i < n_shells; ++i) {
        if (view[i].nfunc < 1 || view[i].nfunc > PC_MAXFUNC || view[i].l < 0 || view[i].l > 8 ||
            view[i].nprim < 1 || view[i].nprim > NPRIM_MAX) {
            rc = AIM_ERR_RANGE;
            goto fail;
        }
        max_sub += (size_t)view[i].nfunc;
        max_env += 3 + (size_t)view[i].nprim * (size_t)(view[i].nfunc + 1);
    }
    st->sh = (pc_shell *)calloc((size_t)n_shells, sizeof(pc_shell));
    st->atm = (FINT *)calloc(((size_t)n_atoms + (size_t)n_shells) * ATM_SLOTS, sizeof(FINT));
    st->bas = (FINT *)calloc(max_sub * BAS_SLOTS, sizeof(FINT));
    st->env = (double *)calloc(max_env + 3 * (size_t)n_shells, sizeof(double));
    if (!st->sh || !st->atm || !st->bas || !st->env) goto fail;
    size_t ne = PTR_ENV_START;
    for (int32_t a = 0; a < n_atoms; ++a) {
        FINT *atm = st->atm + a * ATM_SLOTS;
        atm[PTR_COORD] = (FINT)ne;
        memcpy(st->env + ne, xyz + 3 * a, 3 * sizeof(double));
        ne += 3;
        if (Z[a] == floor(Z[a])) {
            atm[CHARGE_OF] = (FINT)Z[a];
            atm[NUC_MOD_OF] = POINT_NUC;
        } else {
            atm[NUC_MOD_OF] = FRAC_CHARGE_NUC;
            atm[PTR_FRAC_CHARGE] = (FINT)ne;
            st->env[ne++] = Z[a];
        }
    }
    st->natm = n_atoms;
    for (int32_t i = 0; i < n_shells; ++i) {
        const aim_ints_shell_view *v = &view[i];
        pc_shell *sh = &st->sh[i];
        sh->l = v->l;
        sh->nfunc = v->nfunc;
        sh->ncart = (v->l + 1) * (v->l + 2) / 2;
        sh->first = (int32_t)st->nbas;
        sh->m = (double *)calloc((size_t)v->nfunc * (size_t)sh->ncart, sizeof(double));
        if (!sh->m) goto fail;
        /* the libcint atom carrying this shell: a nucleus at the same point, else a chargeless centre */
        FINT at = -1;
        for (int32_t a = 0; a < n_atoms && at < 0; ++a) {
            if (!memcmp(xyz + 3 * a, v->center, 3 * sizeof(double))) at = a;
        }
        if (at < 0) {
            at = st->natm++;
            st->atm[at * ATM_SLOTS + PTR_COORD] = (FINT)ne;
            st->atm[at * ATM_SLOTS + NUC_MOD_OF] = POINT_NUC;
            memcpy(st->env + ne, v->center, 3 * sizeof(double));
            ne += 3;
        }
        size_t ptr_exp = ne;
        memcpy(st->env + ne, v->exponents, (size_t)v->nprim * sizeof(double));
        ne += (size_t)v->nprim;
        /* split weights[k][f][c] = a_f[k] m[f][c] */
        size_t sub_coef[PC_MAXFUNC];
        for (int32_t f = 0; f < v->nfunc; ++f) {
            int32_t kp = 0, cp = 0;
            double big = 0.0;
            for (int32_t k = 0; k < v->nprim; ++k) {
                for (int32_t c = 0; c < sh->ncart; ++c) {
                    double w = fabs(v->weights[((size_t)k * v->nfunc + f) * sh->ncart + c]);
                    if (w > big) {
                        big = w;
                        kp = k;
                        cp = c;
                    }
                }
            }
            double *a = st->env + ne;
            double wp = v->weights[((size_t)kp * v->nfunc + f) * sh->ncart + cp];
            for (int32_t c = 0; c < sh->ncart; ++c) {
                sh->m[f * sh->ncart + c] = v->weights[((size_t)kp * v->nfunc + f) * sh->ncart + c];
            }
            for (int32_t k = 0; k < v->nprim; ++k) {
                a[k] = (wp != 0.0) ? v->weights[((size_t)k * v->nfunc + f) * sh->ncart + cp] / wp : 0.0;
                for (int32_t c = 0; c < sh->ncart; ++c) {
                    double w = v->weights[((size_t)k * v->nfunc + f) * sh->ncart + c];
                    if (fabs(w - a[k] * sh->m[f * sh->ncart + c]) > 1e-14 * big) {
                        rc = AIM_ERR_RANGE; /* the function is not (one contraction) x (one angular part) */
                        goto fail;
                    }
                }
                a[k] /= CINTcommon_fac_sp(v->l);
            }
            int32_t found = -1;
            for (int32_t s = 0; s < sh->nsub && found < 0; ++s) {
                int same = 1;
                for (int32_t k = 0; k < v->nprim; ++k) {
                    same &= fabs(a[k] - st->env[sub_coef[s] + k]) <= 1e-15 * fabs(a[k]);
                }
                if (same) found = s;
            }
            if (found < 0) {
                found = sh->nsub++;
                sub_coef[found] = ne;
                ne += (size_t)v->nprim;
                FINT *bas = st->bas + (size_t)st->nbas * BAS_SLOTS;
                bas[ATOM_OF] = at;
                bas[ANG_OF] = v->l;
                bas[NPRIM_OF] = v->nprim;
                bas[NCTR_OF] = 1;
                bas[PTR_EXP] = (FINT)ptr_exp;
                bas[PTR_COEFF] = (FINT)sub_coef[found];
                ++st->nbas;
            }
            sh->sub[f] = found;
        }
    }
    int2e_optimizer(&st->opt, st->atm, st->natm, st->bas, st->nbas, st->env);
    *status = AIM_OK;
    return st;
fail:
    pc_destroy(st);
    *status = rc;
    return NULL;
}

static int32_t pc_pair_1e(const void *state, int32_t a, int32_t b, double *S, double *T, double *V)
{
    const pc_state *st = (const pc_state *)state;
    const pc_shell *sa = &st->sh[a], *sb = &st->sh[b];
    double *buf = (double *)malloc((size_t)sa->ncart * (size_t)sb->ncart * sizeof(double));
    if (!buf) return AIM_ERR_NOMEM;
    double *out[3] = {S, T, V};
    for (int m = 0; m < 3; ++m) {
        if (!out[m]) continue;
        for (int32_t u = 0; u < sa->nsub; ++u) {
            for (int32_t v = 0; v < sb->nsub; ++v) {
                FINT shls[2] = {sa->first + u, sb->first + v};
                if (m == 0) int1e_ovlp_cart(buf, NULL, shls, st->atm, st->natm, st->bas, st->nbas, st->env, NULL, NULL);
                if (m == 1) int1e_kin_cart(buf, NULL, shls, st->atm, st->natm, st->bas, st->nbas, st->env, NULL, NULL);
                if (m == 2) int1e_nuc_cart(buf, NULL, shls, st->atm, st->natm, st->bas, st->nbas, st->env, NULL, NULL);
                for (int32_t i = 0; i < sa->nfunc; ++i) {
                    if (sa->sub[i] != u) continue;
                    for (int32_t j = 0; j < sb->nfunc; ++j) {
                        if (sb->sub[j] != v) continue;
                        double sum = 0.0;
                        for (int32_t cb = 0; cb < sb->ncart; ++cb) {
                            for (int32_t ca = 0; ca < sa->ncart; ++ca) {
                                /* libcint blocks are column-major */
                                sum += sa->m[i * sa->ncart + ca] * sb->m[j * sb->ncart + cb] * buf[ca + sa->ncart * cb];
                            }
                        }
                        out[m][i * sb->nfunc + j] = sum;
                    }
                }
            }
        }
    }
    free(buf);
    return AIM_OK;
}

/* contracts the fastest index of in (nc values) with m[nf][nc] over the functions of one libcint sub-shell, writing
 * that index slowest: out[f][rest]; rows of other sub-shells are left untouched */
static void pc_transform(const pc_shell *sh, int32_t sub, size_t rest, const double *in, double *out)
{
    for (int32_t f = 0; f < sh->nfunc; ++f) {
        if (sh->sub[f] != sub) continue;
        const double *m = sh->m + (size_t)f * sh->ncart;
        double *o = out + (size_t)f * rest;
        for (size_t r = 0; r < rest; ++r) {
            double sum = 0.0;
            for (int32_t c = 0; c < sh->ncart; ++c) sum += m[c] * in[r * sh->ncart + c];
            o[r] = sum;
        }
    }
}

static int32_t pc_eri_shells(const void *state, int32_t a, int32_t b, int32_t c, int32_t d, double *out)
{
    const pc_state *st = (const pc_state *)state;
    const pc_shell *s[4] = {&st->sh[a], &st->sh[b], &st->sh[c], &st->sh[d]};
    size_t cart = (size_t)s[0]->ncart * s[1]->ncart * s[2]->ncart * s[3]->ncart;
    size_t full = 1;
    for (int k = 0; k < 4; ++k) full *= (size_t)(s[k]->ncart > s[k]->nfunc ? s[k]->ncart : s[k]->nfunc);
    double *buf = (double *)calloc(cart + 2 * full, sizeof(double));
    if (!buf) return AIM_ERR_NOMEM;
    double *t1 = buf + cart, *t2 = t1 + full;
    for (int32_t u = 0; u < s[0]->nsub; ++u) {
        for (int32_t v = 0; v < s[1]->nsub; ++v) {
            for (int32_t x = 0; x < s[2]->nsub; ++x) {
                for (int32_t y = 0; y < s[3]->nsub; ++y) {
                    FINT shls[4] = {s[0]->first + u, s[1]->first + v, s[2]->first + x, s[3]->first + y};
                    int2e_cart(buf, NULL, shls, st->atm, st->natm, st->bas, st->nbas, st->env, st->opt, NULL);
                    /* libcint: first index fastest. Four rounds, each moving the transformed index to the slowest
                     * place, turn it into row-major (ab|cd) */
                    size_t n0 = s[0]->ncart, n1 = s[1]->ncart, n2 = s[2]->ncart, n3 = s[3]->ncart;
                    size_t f0 = s[0]->nfunc, f1 = s[1]->nfunc, f2 = s[2]->nfunc, f3 = s[3]->nfunc;
                    /* index d first: it is slowest in buf, so transpose to make it fastest */
                    for (size_t r = 0; r < cart / n3; ++r) {
                        for (size_t q = 0; q < n3; ++q) t1[r * n3 + q] = buf[q * (cart / n3) + r];
                    }
                    pc_transform(s[3], y, cart / n3, t1, t2);          /* t2[l][a + n0(b + n1 c)] */
                    /* make c fastest */
                    for (size_t l = 0; l < f3; ++l) {
                        for (size_t r = 0; r < n0 * n1; ++r) {
                            for (size_t q = 0; q < n2; ++q) t1[(l * n0 * n1 + r) * n2 + q] = t2[l * (cart / n3) + q * n0 * n1 + r];
                        }
                    }
                    pc_transform(s[2], x, f3 * n0 * n1, t1, t2);        /* t2[k][l][a + n0 b] */
                    for (size_t kl = 0; kl < f2 * f3; ++kl) {
                        for (size_t r = 0; r < n0; ++r) {
                            for (size_t q = 0; q < n1; ++q) t1[(kl * n0 + r) * n1 + q] = t2[kl * n0 * n1 + q * n0 + r];
                        }
                    }
                    pc_transform(s[1], v, f2 * f3 * n0, t1, t2);        /* t2[j][k][l][a] */
                    for (size_t i = 0; i < f0; ++i) {
                        if (s[0]->sub[i] != u) continue;
                        const double *m = s[0]->m + i * s[0]->ncart;
                        for (size_t j = 0; j < f1; ++j) {
                            if (s[1]->sub[j] != v) continue;
                            for (size_t k = 0; k < f2; ++k) {
                                if (s[2]->sub[k] != x) continue;
                                for (size_t l = 0; l < f3; ++l) {
                                    if (s[3]->sub[l] != y) continue;
                                    const double *row = t2 + ((j * f2 + k) * f3 + l) * n0;
                                    double sum = 0.0;
                                    for (int32_t q = 0; q < s[0]->ncart; ++q) sum += m[q] * row[q];
                                    out[((i * f1 + j) * f2 + k) * f3 + l] = sum;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    free(buf);
    return AIM_OK;
}

AIM_API int32_t aim_ints_provider_init(aim_ints_provider *p);

int32_t aim_ints_provider_init(aim_ints_provider *p)
{
    if (!p) return AIM_ERR_ARG;
    memset(p, 0, sizeof(*p));
    p->abi_version = AIM_INTS_PROVIDER_ABI;
    p->name = "libcint";
    p->version = CINT_VERSION;
    p->create = pc_create;
    p->destroy = pc_destroy;
    p->pair_1e = pc_pair_1e;
    p->eri_shells = pc_eri_shells;
    return AIM_OK;
}
