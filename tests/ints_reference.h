/*
 * Copyright (C) 2026 Eric C. Brown
 */

/* Reader of tests/data/ints_reference.txt (libcint reference data; see tools/gen_ints_reference.py). */
#ifndef AIM_TEST_INTS_REFERENCE_H
#define AIM_TEST_INTS_REFERENCE_H

#include "aim.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define REF_MAX_ATOMS 8
#define REF_MAX_SHELLS 32
#define REF_MAX_PRIMS 128
#define REF_MAX_SAMPLES 256

typedef struct ref_case {
    char    name[64];
    int     cart, natom, nshell, nao;
    double  Z[REF_MAX_ATOMS], xyz[3 * REF_MAX_ATOMS];
    int32_t sh_atom[REF_MAX_SHELLS], sh_l[REF_MAX_SHELLS], sh_np[REF_MAX_SHELLS];
    double  exps[REF_MAX_PRIMS], cfs[REF_MAX_PRIMS];
    double *S, *T, *V;     /* packed upper triangles */
    int     nquartet;
} ref_case;

typedef struct ref_quartet {
    int    sh[4];
    long   size;
    int    nsample;
    long   idx[REF_MAX_SAMPLES];
    double val[REF_MAX_SAMPLES];
} ref_quartet;

static int ref_word(FILE *fh, char *w)
{
    for (;;) {
        if (fscanf(fh, "%63s", w) != 1) return 0;
        if (w[0] != '#') return 1;
        int c;
        while ((c = fgetc(fh)) != EOF && c != '\n') {}
    }
}

static double ref_num(FILE *fh)
{
    char w[64];
    if (!ref_word(fh, w)) { fprintf(stderr, "FAIL: truncated reference file\n"); exit(2); }
    return strtod(w, NULL);
}

static double *ref_block(FILE *fh, const char *tag, int n)
{
    char w[64];
    if (!ref_word(fh, w) || strcmp(w, tag) != 0 || (int)ref_num(fh) != n) {
        fprintf(stderr, "FAIL: reference block %s\n", tag);
        exit(2);
    }
    double *v = (double *)malloc((size_t)n * sizeof(double));
    for (int i = 0; i < n; ++i) v[i] = ref_num(fh);
    return v;
}

/* returns 0 at "end" */
static int ref_read_case(FILE *fh, ref_case *c)
{
    char w[64];
    if (!ref_word(fh, w) || strcmp(w, "case") != 0) return 0;
    if (!ref_word(fh, c->name)) return 0;
    c->cart = (int)ref_num(fh);
    c->natom = (int)ref_num(fh);
    c->nshell = (int)ref_num(fh);
    c->nao = (int)ref_num(fh);
    for (int a = 0; a < c->natom; ++a) {
        ref_word(fh, w);
        c->Z[a] = ref_num(fh);
        for (int k = 0; k < 3; ++k) c->xyz[3 * a + k] = ref_num(fh);
    }
    int ip = 0;
    for (int s = 0; s < c->nshell; ++s) {
        ref_word(fh, w);
        c->sh_atom[s] = (int32_t)ref_num(fh);
        c->sh_l[s] = (int32_t)ref_num(fh);
        c->sh_np[s] = (int32_t)ref_num(fh);
        for (int p = 0; p < c->sh_np[s]; ++p, ++ip) {
            c->exps[ip] = ref_num(fh);
            c->cfs[ip] = ref_num(fh);
        }
    }
    int ntri = c->nao * (c->nao + 1) / 2;
    c->S = ref_block(fh, "S", ntri);
    c->T = ref_block(fh, "T", ntri);
    c->V = ref_block(fh, "V", ntri);
    ref_word(fh, w);
    c->nquartet = (int)ref_num(fh);
    return 1;
}

static void ref_read_quartet(FILE *fh, ref_quartet *q)
{
    char w[64];
    ref_word(fh, w);
    for (int k = 0; k < 4; ++k) q->sh[k] = (int)ref_num(fh);
    q->size = (long)ref_num(fh);
    q->nsample = (int)ref_num(fh);
    for (int i = 0; i < q->nsample; ++i) {
        q->idx[i] = (long)ref_num(fh);
        q->val[i] = ref_num(fh);
    }
}

static aim_wfn *ref_wfn(const ref_case *c)
{
    double occ[1] = {2.0};
    double *C = (double *)calloc((size_t)c->nao, sizeof(double));
    C[0] = 1.0;
    aim_wfn *w = aim_wfn_create_gto(c->natom, c->Z, c->xyz, c->nshell, c->sh_atom, c->sh_l, c->sh_np,
                                        c->exps, c->cfs, c->cart, 1, 1, occ, C);
    free(C);
    return w;
}

static int ref_shell_nfunc(const ref_case *c, int s)
{
    int l = c->sh_l[s];
    return c->cart ? (l + 1) * (l + 2) / 2 : 2 * l + 1;
}

/* relative-or-absolute error of the gate */
static double ref_err(double got, double want)
{
    return fabs(got - want) / fmax(1.0, fabs(want));
}

/* water-like test molecule with contracted s, p, d, f shells and a stretched H to make screening act */
static aim_wfn *test_molecule(int cart, int n_h)
{
    double Z[10] = {8}, X[30] = {0.0, 0.0, 0.0};
    int32_t sa[64], sl[64], sn[64];
    double e[128], cf[128];
    int ns = 0, ip = 0;
    static const double o_s[3] = {130.7, 23.81, 6.444}, o_sc[3] = {0.154, 0.535, 0.445};
    sa[ns] = 0; sl[ns] = 0; sn[ns] = 3;
    for (int k = 0; k < 3; ++k, ++ip) { e[ip] = o_s[k]; cf[ip] = o_sc[k]; }
    ++ns;
    static const double o_e[5] = {5.033, 1.17, 0.38, 1.2, 1.4};
    static const int o_l[5] = {0, 1, 1, 2, 3};
    for (int k = 0; k < 5; ++k, ++ns, ++ip) { sa[ns] = 0; sl[ns] = o_l[k]; sn[ns] = 1; e[ip] = o_e[k]; cf[ip] = 1.0; }
    for (int h = 1; h <= n_h; ++h) {
        Z[h] = 1;
        X[3 * h] = ((h & 1) ? 1.43 : -1.43) * (1 + 3 * ((h - 1) / 2));
        X[3 * h + 1] = 1.1 + 0.37 * (h > 2);
        X[3 * h + 2] = 0.2 * (h - 1);
        static const double h_e[3] = {3.425, 0.6239, 0.1689}, h_c[3] = {0.154, 0.535, 0.445};
        sa[ns] = h; sl[ns] = 0; sn[ns] = 3;
        for (int k = 0; k < 3; ++k, ++ip) { e[ip] = h_e[k]; cf[ip] = h_c[k]; }
        ++ns;
        sa[ns] = h; sl[ns] = 1; sn[ns] = 1; e[ip] = 1.1; cf[ip] = 1.0; ++ns; ++ip;
    }
    int nao = 0;
    for (int s = 0; s < ns; ++s) nao += cart ? (sl[s] + 1) * (sl[s] + 2) / 2 : 2 * sl[s] + 1;
    double occ[1] = {2.0};
    double *C = (double *)calloc((size_t)nao, sizeof(double));
    C[0] = 1.0;
    aim_wfn *w = aim_wfn_create_gto(n_h + 1, Z, X, ns, sa, sl, sn, e, cf, cart, 1, 1, occ, C);
    free(C);
    return w;
}

static inline double max_abs_diff(const double *a, const double *b, size_t n)
{
    double m = 0.0;
    for (size_t i = 0; i < n; ++i) m = fmax(m, fabs(a[i] - b[i]));
    return m;
}

#endif
